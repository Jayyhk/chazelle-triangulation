#include "support/assertions.h"
#include "support/cases.h"
#include "support/curves.h"
#include "support/pipeline_fixtures.h"
#include "support/triangulation_geometry.h"
#include "support/unimonotone_fixture.h"
#include "triangulation/unimonotone.h"
#include "visibility/naive_visibility.h"

#include <algorithm>
#include <cassert>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <utility>
#include <vector>

using namespace chazelle;

namespace {

using test::triangle_height;
using test::triangle_orientation;

bool on_segment(const Point& a, const Point& b, const Point& point) {
    return triangle_orientation(a, b, point) == 0 && std::min(a.x, b.x) <= point.x &&
           point.x <= std::max(a.x, b.x) &&
           std::min(triangle_height(a), triangle_height(b)) <= triangle_height(point) &&
           triangle_height(point) <= std::max(triangle_height(a), triangle_height(b));
}

bool intersects(const Point& a, const Point& b, const Point& c, const Point& d) {
    const Exact abc = triangle_orientation(a, b, c);
    const Exact abd = triangle_orientation(a, b, d);
    const Exact cda = triangle_orientation(c, d, a);
    const Exact cdb = triangle_orientation(c, d, b);
    return (((abc > 0 && abd < 0) || (abc < 0 && abd > 0)) &&
            ((cda > 0 && cdb < 0) || (cda < 0 && cdb > 0))) ||
           on_segment(a, b, c) || on_segment(a, b, d) || on_segment(c, d, a) || on_segment(c, d, b);
}

bool midpoint_inside(std::span<const Point> vertices, std::size_t a, std::size_t b) {
    return test::inside_polygon(vertices, (vertices[a].x + vertices[b].x) / 2,
                                (triangle_height(vertices[a]) + triangle_height(vertices[b])) / 2);
}

TrapezoidDecomposition extract(std::span<const Point> vertices) {
    const Polygon curve(std::vector<Point>(vertices.begin(), vertices.end()));
    std::vector<std::size_t> identity(vertices.size());
    std::iota(identity.begin(), identity.end(), 0);
    return extract_trapezoids(curve, build_full_visibility_map(curve), identity);
}

void check_partition(std::span<const Point> points, const TrapezoidDecomposition& trapezoids,
                     const UnimonotoneDecomposition& result) {
    const std::size_t count = points.size();
    assert(count >= 3 && "fixture: a polygon has at least three vertices");
    Exact original_area = 0;
    Exact original_symbolic_area = 0;
    for (std::size_t vertex = 0; vertex < count; ++vertex) {
        const Point& a = points[vertex];
        const Point& b = points[(vertex + 1) % count];
        original_area += a.x * b.y - b.x * a.y;
        original_symbolic_area += a.x * triangle_height(b) - b.x * triangle_height(a);
    }
    std::vector<bool> chosen(trapezoids.trapezoids.size(), false);
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> expected_edges;
    for (std::size_t vertex = 0; vertex < count; ++vertex) {
        const std::size_t next = (vertex + 1) % count;
        ++expected_edges[original_area < 0 ? std::pair{vertex, next} : std::pair{next, vertex}];
    }
    for (const TrapezoidDiagonal& diagonal : result.diagonals) {
        assert(diagonal.trapezoid < trapezoids.trapezoids.size() &&
               "[FM84 tex 382-386]: each diagonal comes from a trapezoid of the "
               "decomposition");
        assert(!chosen[diagonal.trapezoid] &&
               "[FM84 tex 382-386]: diagonal() removes the trapezoid, so each trapezoid "
               "supplies at most one diagonal");
        chosen[diagonal.trapezoid] = true;
        const Trapezoid& trapezoid = trapezoids.trapezoids[diagonal.trapezoid];
        const std::size_t top = diagonal.top_vertex;
        const std::size_t bottom = diagonal.bottom_vertex;
        assert(top == trapezoid.top_vertex && bottom == trapezoid.bottom_vertex &&
               "[FM84 tex 382-384]: the diagonal joins the trapezoid's two vertices");
        assert((top + 1) % count != bottom && (bottom + 1) % count != top &&
               "[FM84 tex 327-329]: the two vertices of a class-B trapezoid do not share "
               "a polygon edge");
        ++expected_edges[{top, bottom}];
        ++expected_edges[{bottom, top}];
        assert(midpoint_inside(points, top, bottom) &&
               "[FM84 tex 328-332]: a class-B diagonal lies inside the polygon");
        for (std::size_t edge = 0; edge < count; ++edge) {
            const std::size_t next = (edge + 1) % count;
            if (edge == top || edge == bottom || next == top || next == bottom)
                continue;
            assert(!intersects(points[top], points[bottom], points[edge], points[next]) &&
                   "[FM84 tex 328-332]: a diagonal does not cross the boundary");
        }
    }
    for (std::size_t index = 0; index < trapezoids.trapezoids.size(); ++index) {
        const Trapezoid& trapezoid = trapezoids.trapezoids[index];
        const bool class_b = (trapezoid.top_vertex + 1) % count != trapezoid.bottom_vertex &&
                             (trapezoid.bottom_vertex + 1) % count != trapezoid.top_vertex;
        assert(chosen[index] == class_b &&
               "[FM84 tex 328-339]: all and only class-B trapezoids supply diagonals");
    }
    for (std::size_t i = 0; i < result.diagonals.size(); ++i) {
        const auto& a = result.diagonals[i];
        for (std::size_t j = 0; j < i; ++j) {
            const auto& b = result.diagonals[j];
            if (a.top_vertex == b.top_vertex || a.top_vertex == b.bottom_vertex ||
                a.bottom_vertex == b.top_vertex || a.bottom_vertex == b.bottom_vertex)
                continue;
            assert(!intersects(points[a.top_vertex], points[a.bottom_vertex], points[b.top_vertex],
                               points[b.bottom_vertex]) &&
                   "[FM84 tex 328-339]: class-B diagonals do not cross one another");
        }
    }
    Exact area = 0;
    Exact symbolic_area = 0;
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> actual_edges;
    std::size_t emitted = 0;
    for (const auto& polygon : result.polygons) {
        const auto& boundary = polygon.vertices;
        assert(boundary.size() >= 3 && boundary.size() <= count &&
               "[FM84 tex 330-332]: each unimonotone piece is a subpolygon with at least "
               "three vertices");
        assert(std::set<std::size_t>(boundary.begin(), boundary.end()).size() == boundary.size() &&
               "[FM84 tex 330-332]: a piece visits each polygon vertex at most once");
        emitted += boundary.size();
        Exact piece_area = 0;
        Exact piece_symbolic_area = 0;
        std::size_t top = 0;
        std::size_t bottom = 0;
        for (std::size_t position = 0; position < boundary.size(); ++position) {
            const std::size_t next = (position + 1) % boundary.size();
            assert(boundary[position] < count &&
                   "[FM84 tex 330-332]: pieces use polygon vertices only");
            const Point& a = points[boundary[position]];
            const Point& b = points[boundary[next]];
            piece_area += a.x * b.y - b.x * a.y;
            piece_symbolic_area += a.x * triangle_height(b) - b.x * triangle_height(a);
            ++actual_edges[{boundary[position], boundary[next]}];
            if (triangle_height(a) > triangle_height(points[boundary[top]]))
                top = position;
            if (triangle_height(a) < triangle_height(points[boundary[bottom]]))
                bottom = position;
        }
        assert(piece_area <= 0 && piece_symbolic_area < 0 &&
               "[FM84 Algorithm 1 input tex 182-183]: every piece keeps the clockwise "
               "orientation of the polygon");
        assert(polygon.top_vertex == boundary[top] && polygon.bottom_vertex == boundary[bottom] &&
               "[FM84 tex 334-337]: each piece records its highest and lowest vertices");
        assert(((top + 1) % boundary.size() == bottom || (bottom + 1) % boundary.size() == top) &&
               "[FM84 tex 334-335]: the extrema of a unimonotone piece are adjacent");
        const bool increasing = (top + 1) % boundary.size() == bottom;
        const std::size_t end = increasing ? top : bottom;
        std::size_t position = increasing ? bottom : top;
        while (position != end) {
            const std::size_t next = (position + 1) % boundary.size();
            assert((increasing ? triangle_height(points[boundary[position]]) <
                                     triangle_height(points[boundary[next]])
                               : triangle_height(points[boundary[position]]) >
                                     triangle_height(points[boundary[next]])) &&
                   "[FM84 tex 335-337]: the other chain of a unimonotone piece is monotone "
                   "in height");
            position = next;
        }
        area += piece_area;
        symbolic_area += piece_symbolic_area;
    }
    assert(area == (original_area < 0 ? original_area : -original_area) &&
           "[FM84 tex 330-332]: the pieces tile the polygon, so their areas sum to "
           "its area");
    assert(symbolic_area ==
               (original_area < 0 ? original_symbolic_area : -original_symbolic_area) &&
           "[FM84 tex 330-332]: the pieces tile the polygon, so their symbolic areas "
           "sum to its symbolic area");
    assert(actual_edges == expected_edges &&
           "[FM84 tex 329-332]: the piece boundaries use every polygon edge once and "
           "every diagonal once in each direction");
    const std::size_t diagonals = result.diagonals.size();
    assert(diagonals <= count - 3 && result.polygons.size() == diagonals + 1 &&
           "[FM84 tex 329-332]: noncrossing diagonals number at most n-3 and each "
           "splits one piece in two");
    assert(emitted == count + 2 * diagonals && result.work.emitted_vertices == emitted &&
           "[FM84 tex 329-332]: every diagonal adds its two ends to one more piece");
    assert(result.work.vertices_initialized == count &&
           "[FM84 Theorem 3 tex 467-472]: the split into unimonotone pieces is "
           "linear: each vertex is initialized once");
    assert(result.work.vertex_visits <= count + 2 * diagonals &&
           "[FM84 Theorem 3 tex 467-472]: the split into unimonotone pieces is "
           "linear: each emitted vertex is visited at most once");
    assert(result.work.trapezoids_examined == trapezoids.trapezoids.size() &&
           "[FM84 Theorem 3 tex 467-472]: the split into unimonotone pieces is "
           "linear: each trapezoid is examined once");
    assert(result.work.maximum_stack_size <= diagonals &&
           "[FM84 Algorithm 2 tex 367-374]: the recursion nests at most once per "
           "diagonal");
}

std::vector<Point> two_trapezoids_at_one_vertex() {
    return test::polygon_fixtures()[4];
}

void check_both_trapezoids() {
    const auto points = two_trapezoids_at_one_vertex();
    const auto trapezoids = extract(points);
    const auto& entry = trapezoids.vertex_trapezoids[7];
    assert(entry.count == 2 &&
           "[FM84 Algorithm 1 output tex 193-194]: fixture vertex 7 is a type-2 "
           "vertex pointing to two trapezoids");
    assert(trapezoids.trapezoids[entry.trapezoids[0]].bottom_vertex == 1 &&
           "[FM84 Algorithm 1 output tex 193-194]: the first trapezoid at vertex 7 "
           "is the leftmost one, ending at vertex 1");
    assert(trapezoids.trapezoids[entry.trapezoids[1]].bottom_vertex == 4 &&
           "[FM84 Algorithm 1 output tex 193-194]: the second trapezoid at vertex 7 "
           "ends at vertex 4");
    const auto result = decompose_unimonotone(points, trapezoids);
    check_partition(points, trapezoids, result);
    std::vector<std::size_t> bottoms;
    for (const auto& diagonal : result.diagonals)
        if (diagonal.top_vertex == 7)
            bottoms.push_back(diagonal.bottom_vertex);
    assert((bottoms == std::vector<std::size_t>{4, 1}) &&
           "[FM84 Algorithm 2]: clockwise splitting consumes the rightmost trapezoid first");
}

void check_orders_and_degeneracies() {
    const auto polygons = test::polygon_fixtures();
    const std::vector<std::vector<Point>> fixtures{polygons[0], polygons[2], polygons[3],
                                                   polygons[4]};
    for (const auto& fixture : fixtures) {
        for (bool reverse : {false, true}) {
            for (std::size_t first = 0; first < fixture.size(); ++first) {
                auto points = clockwise_vertices(
                    test::boundary_order(fixture, reverse, first, SOS_NONE - 127));
                const auto trapezoids = extract(points);
                check_partition(points, trapezoids, decompose_unimonotone(points, trapezoids));
            }
        }
    }
    for (auto points : fixtures) {
        for (auto& point : points) {
            point.x *= Exact(0x1p-400);
            point.y *= Exact(0x1p400);
        }
        points = clockwise_vertices(points);
        const auto trapezoids = extract(points);
        check_partition(points, trapezoids, decompose_unimonotone(points, trapezoids));
    }
}

void check_random_polygons() {
    std::mt19937 random(9837);
    for (std::size_t test = 0; test < 200; ++test) {
        const std::size_t count = 3 + random() % 30;
        std::vector<Point> points{{-1, -3, 0}};
        for (std::size_t vertex = 1; vertex + 1 < count; ++vertex)
            points.push_back({Exact(vertex) / 7, Exact(random() % 10) / 3, vertex});
        points.push_back({Exact(count), -3, count - 1});
        points =
            test::boundary_order(test::quarter_turns(std::move(points), test % 3 == 0 ? 1U : 0U),
                                 test % 2 == 0, random() % count, 19);
        points = clockwise_vertices(points);
        const auto trapezoids = extract(points);
        check_partition(points, trapezoids, decompose_unimonotone(points, trapezoids));
    }
}

void check_analytic_fixture() {
    for (std::size_t size : {1U, 2U, 3U, 5U, 17U, 31U}) {
        const auto polygon = test::alternating_chains(size);
        const auto expected = extract(polygon.vertices);
        assert(expected.trapezoids.size() == polygon.trapezoids.trapezoids.size() &&
               "[FM84 Theorem 5 tex 616-617]: the analytic trapezoids match extraction "
               "from V(C) in number");
        std::set<std::vector<std::size_t>> actual_keys;
        std::set<std::vector<std::size_t>> expected_keys;
        for (const auto& t : polygon.trapezoids.trapezoids)
            actual_keys.insert({t.top_vertex, t.bottom_vertex, t.left_edge, t.right_edge});
        for (const auto& t : expected.trapezoids)
            expected_keys.insert({t.top_vertex, t.bottom_vertex, t.left_edge, t.right_edge});
        assert(actual_keys == expected_keys &&
               "[FM84 Theorem 5 tex 616-617]: the analytic trapezoids match extraction "
               "from V(C) exactly");
        const auto result = decompose_unimonotone(polygon.vertices, polygon.trapezoids);
        check_partition(polygon.vertices, polygon.trapezoids, result);
        assert(result.diagonals.size() == polygon.vertices.size() - 3 &&
               "[FM84 tex 327-331]: every trapezoid of the alternating chains is class "
               "B, so there are n-3 diagonals");
        assert(std::all_of(result.polygons.begin(), result.polygons.end(),
                           [](const auto& piece) { return piece.vertices.size() == 3; }) &&
               "[FM84 tex 329-332]: with n-3 diagonals every unimonotone piece is a "
               "triangle");
    }
}

void check_pipeline() {
    const auto points = two_trapezoids_at_one_vertex();
    const auto trapezoids = compute_trapezoid_decomposition(points);
    check_partition(points, trapezoids, compute_unimonotone_decomposition(points));
}

void check_premises() {
    const auto points = two_trapezoids_at_one_vertex();
    const auto valid = extract(points);
    test::require_assertion_abort([&] {
        auto invalid = valid;
        invalid.vertex_trapezoids.pop_back();
        decompose_unimonotone(points, invalid);
    });
    test::require_assertion_abort([&] {
        auto invalid = valid;
        invalid.vertex_trapezoids[7].count = 3;
        decompose_unimonotone(points, invalid);
    });
    test::require_assertion_abort([&] {
        auto invalid = valid;
        invalid.vertex_trapezoids[7].trapezoids[1] = invalid.vertex_trapezoids[7].trapezoids[0];
        decompose_unimonotone(points, invalid);
    });
    test::require_assertion_abort([&] {
        auto invalid = valid;
        invalid.trapezoids[0].bottom_vertex = points.size();
        decompose_unimonotone(points, invalid);
    });
    test::require_assertion_abort([&] {
        auto invalid = valid;
        invalid.vertex_trapezoids[7].count = 0;
        decompose_unimonotone(points, invalid);
    });
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(argc, argv,
                                     {{"both-trapezoids", check_both_trapezoids},
                                      {"orders-and-degeneracies", check_orders_and_degeneracies},
                                      {"random-polygons", check_random_polygons},
                                      {"analytic-fixture", check_analytic_fixture},
                                      {"pipeline", check_pipeline},
                                      {"premises", check_premises}});
}
