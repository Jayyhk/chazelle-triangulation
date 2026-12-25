#include "support/cases.h"
#include "support/curves.h"
#include "support/pipeline_fixtures.h"
#include "support/triangulation_checks.h"
#include "triangulation/trapezoids.h"
#include "visibility/naive_visibility.h"
#include "visibility/up_phase.h"

#include <algorithm>
#include <cassert>
#include <cstdio>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace chazelle;

namespace {

using TrapezoidKey = std::tuple<std::size_t, std::size_t, std::size_t, std::size_t>;

std::vector<TrapezoidKey> keys(const std::vector<Trapezoid>& trapezoids) {
    std::vector<TrapezoidKey> result;
    result.reserve(trapezoids.size());
    for (const Trapezoid& trapezoid : trapezoids)
        result.emplace_back(trapezoid.top_vertex, trapezoid.bottom_vertex, trapezoid.left_edge,
                            trapezoid.right_edge);
    std::sort(result.begin(), result.end());
    return result;
}

using test::triangle_height;

Exact side_x(const Polygon& curve, std::span<const std::size_t> original_positions,
             std::size_t edge, const Exact& y, bool perturbed) {
    const Point& a = curve.vertex(original_positions[edge]);
    const Point& b = curve.vertex(original_positions[(edge + 1) % original_positions.size()]);
    const Exact ay = perturbed ? triangle_height(a) : a.y;
    const Exact by = perturbed ? triangle_height(b) : b.y;
    assert(ay != by && "[FM84 tex 144-146]: trapezoid sides are polygon edges, which are not "
                       "horizontal over the heights they bound");
    return a.x + (y - ay) * (b.x - a.x) / (by - ay);
}

std::vector<Trapezoid> reference_trapezoids(const Polygon& curve,
                                            std::span<const std::size_t> original_positions) {
    const std::size_t count = original_positions.size();
    std::vector<std::size_t> order(count);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return triangle_height(curve.vertex(original_positions[a])) >
               triangle_height(curve.vertex(original_positions[b]));
    });
    std::vector<Trapezoid> result;
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> previous;
    for (std::size_t band = 0; band + 1 < count; ++band) {
        const std::size_t top = order[band];
        const std::size_t bottom = order[band + 1];
        const Exact y = (triangle_height(curve.vertex(original_positions[top])) +
                         triangle_height(curve.vertex(original_positions[bottom]))) /
                        2;
        std::vector<std::pair<Exact, std::size_t>> crossings;
        crossings.reserve(count);
        for (std::size_t edge = 0; edge < count; ++edge) {
            const Point& a = curve.vertex(original_positions[edge]);
            const Point& b = curve.vertex(original_positions[(edge + 1) % count]);
            const Exact ay = triangle_height(a);
            const Exact by = triangle_height(b);
            if ((ay < y && y < by) || (by < y && y < ay))
                crossings.emplace_back(a.x + (y - ay) * (b.x - a.x) / (by - ay), edge);
        }
        std::sort(crossings.begin(), crossings.end());
        assert(crossings.size() % 2 == 0 &&
               "[FM84 tex 144-148]: between consecutive vertex heights the boundary "
               "crossings pair up into trapezoid sides");
        std::map<std::pair<std::size_t, std::size_t>, std::size_t> current;
        for (std::size_t crossing = 0; crossing < crossings.size(); crossing += 2) {
            const auto sides =
                std::pair{crossings[crossing].second, crossings[crossing + 1].second};
            assert(crossings[crossing].first < crossings[crossing + 1].first &&
                   "[FM84 tex 144-148]: the polygon is simple, so each pair of crossings "
                   "bounds a band of positive width");
            const auto old = previous.find(sides);
            if (old == previous.end()) {
                current[sides] = result.size();
                result.push_back({top, bottom, sides.first, sides.second});
            } else {
                current[sides] = old->second;
                result[old->second].bottom_vertex = bottom;
            }
        }
        previous = std::move(current);
    }
    return result;
}

void check_result(const Polygon& curve, std::span<const std::size_t> original_positions,
                  const Submap& map, const TrapezoidDecomposition& result) {
    const auto expected = reference_trapezoids(curve, original_positions);
    if (keys(result.trapezoids) != keys(expected)) {
        std::fprintf(stderr, "Mismatch for %zu original vertices (%zu padded):\n",
                     original_positions.size(), curve.num_vertices());
        for (const auto& [top, bottom, left, right] : keys(result.trapezoids))
            std::fprintf(stderr, "actual %zu %zu %zu %zu\n", top, bottom, left, right);
        for (const auto& [top, bottom, left, right] : keys(expected))
            std::fprintf(stderr, "expect %zu %zu %zu %zu\n", top, bottom, left, right);
        assert(false &&
               "[FM84 Theorem 5]: visibility extraction equals exact polygon decomposition");
    }
    assert(result.vertex_trapezoids.size() == original_positions.size() &&
           "[FM84 Algorithm 1 output tex 188-195]: every polygon vertex has its own "
           "trapezoid entry");
    std::vector<bool> seen(result.trapezoids.size(), false);
    Exact trapezoid_area = 0;
    Exact polygon_twice_area = 0;
    for (std::size_t vertex = 0; vertex < original_positions.size(); ++vertex) {
        const Point& a = curve.vertex(original_positions[vertex]);
        const Point& b = curve.vertex(original_positions[(vertex + 1) % original_positions.size()]);
        polygon_twice_area += a.x * b.y - a.y * b.x;
        const auto& entry = result.vertex_trapezoids[vertex];
        assert(entry.count <= 2 &&
               "[FM84 Algorithm 1 output tex 193-195]: a vertex points to at most two "
               "trapezoids");
        for (std::size_t slot = 0; slot < entry.count; ++slot) {
            const std::size_t index = entry.trapezoids[slot];
            assert(index < result.trapezoids.size() && !seen[index] &&
                   "[FM84 Algorithm 1 output tex 192-193]: each trapezoid appears only once");
            seen[index] = true;
            const auto& trapezoid = result.trapezoids[index];
            assert(trapezoid.top_vertex == vertex &&
                   trapezoid.bottom_vertex < original_positions.size() &&
                   trapezoid.left_edge < original_positions.size() &&
                   trapezoid.right_edge < original_positions.size() &&
                   "[FM84 Algorithm 1 output tex 188-193]: a trapezoid is stored with its "
                   "highest vertex and names a second vertex and two polygon edges");
            assert(point_y_above(curve.vertex(original_positions[trapezoid.top_vertex]),
                                 curve.vertex(original_positions[trapezoid.bottom_vertex])) &&
                   "[FM84 Algorithm 1 output tex 192-193]: the storing vertex is the highest "
                   "vertex of the trapezoid");
            const Exact top_y = curve.vertex(original_positions[trapezoid.top_vertex]).y;
            const Exact bottom_y = curve.vertex(original_positions[trapezoid.bottom_vertex]).y;
            if (top_y > bottom_y) {
                const Exact top_width =
                    side_x(curve, original_positions, trapezoid.right_edge, top_y, false) -
                    side_x(curve, original_positions, trapezoid.left_edge, top_y, false);
                const Exact bottom_width =
                    side_x(curve, original_positions, trapezoid.right_edge, bottom_y, false) -
                    side_x(curve, original_positions, trapezoid.left_edge, bottom_y, false);
                assert(top_width >= 0 && bottom_width >= 0 &&
                       "[FM84 tex 144-146]: the left side lies left of the right side at both "
                       "horizontal edges");
                trapezoid_area += (top_y - bottom_y) * (top_width + bottom_width) / 2;
            }
        }
        if (entry.count == 2) {
            const Exact y = triangle_height(a) - Exact::infinitesimal(2);
            const Trapezoid& left = result.trapezoids[entry.trapezoids[0]];
            const Trapezoid& right = result.trapezoids[entry.trapezoids[1]];
            assert(side_x(curve, original_positions, left.left_edge, y, true) <
                       side_x(curve, original_positions, right.left_edge, y, true) &&
                   "[FM84 Algorithm 1 output tex 193-194]: of two trapezoids at a vertex the "
                   "first is the leftmost");
        }
    }
    assert(2 * trapezoid_area ==
               (polygon_twice_area < 0 ? -polygon_twice_area : polygon_twice_area) &&
           "[FM84 tex 140-142]: the trapezoids are disjoint and cover the polygon, "
           "so their areas sum to the polygon area");
    assert(std::all_of(seen.begin(), seen.end(), [](bool present) { return present; }) &&
           "[FM84 Algorithm 1 output tex 192-193]: every trapezoid is pointed at by "
           "its highest vertex");
    assert(result.work.boundary_edges == curve.num_edges() &&
           "[FM84 Theorem 5 tex 616-617]: linear-time extraction visits each "
           "boundary edge once");
    assert(result.work.regions == map.num_live_nodes() &&
           "[FM84 Theorem 5 tex 616-617]: linear-time extraction visits each region "
           "of V(C) once");
    assert(result.work.arcs <= map.num_live_arcs() &&
           "[FM84 Theorem 5 tex 616-617]: linear-time extraction visits each arc of "
           "V(C) at most once");
    assert(result.work.arc_edges <= 4 * map.num_live_arcs() &&
           "[C91 §2.1 tex 70-72, FM84 Theorem 5 tex 616-617]: an arc of the full map "
           "spans a constant number of edges, so extraction scans O(1) edges per arc");
    assert(result.work.chords <= map.num_live_chords() &&
           "[FM84 Theorem 5 tex 616-617]: linear-time extraction visits each chord "
           "of V(C) at most once");
    assert(result.work.joined_regions <= map.num_live_nodes() &&
           "[FM84 Theorem 5 tex 616-617]: joining trapezoid pieces visits each "
           "region of V(C) at most once");
}

void check_polygon(const std::vector<Point>& input, bool check_pipeline) {
    const std::vector<Point> vertices = clockwise_vertices(input);
    const Polygon curve(pad_curve(vertices));
    const std::size_t subdivisions = curve.num_vertices() - vertices.size();
    std::vector<std::size_t> original_positions;
    original_positions.reserve(vertices.size());
    for (std::size_t vertex = 0; vertex < vertices.size(); ++vertex)
        original_positions.push_back(vertex + std::min(vertex, subdivisions));
    const Submap map = build_full_visibility_map(curve);
    const auto result = extract_trapezoids(curve, map, original_positions);
    check_result(curve, original_positions, map, result);
    test::check_triangulation(vertices, triangulate_trapezoids(vertices, result), false);
    const Polygon unpadded(vertices);
    std::vector<std::size_t> identity(vertices.size());
    std::iota(identity.begin(), identity.end(), 0);
    const Submap unpadded_map = build_full_visibility_map(unpadded);
    check_result(unpadded, identity, unpadded_map,
                 extract_trapezoids(unpadded, unpadded_map, identity));
    if (check_pipeline) {
        const auto pipeline = compute_trapezoid_decomposition(vertices);
        assert(keys(pipeline.trapezoids) == keys(result.trapezoids) &&
               "[C91 Theorem 4.3 tex 390, FM84 Theorem 5 tex 616-617]: the linear-time "
               "pipeline yields the trapezoids extracted from the naive V(C)");
        const GradedCurve graded(vertices);
        assert(std::equal(original_positions.begin(), original_positions.end(),
                          graded.original_vertex_positions().begin(),
                          graded.original_vertex_positions().end()) &&
               "[C91 §4 tex 316]: the pipeline pads the polygon exactly as this test "
               "does");
        test::check_triangulation(vertices, triangulate_trapezoids(vertices, pipeline), false);
    }
}

std::vector<std::vector<Point>> fixtures() {
    const auto polygons = test::polygon_fixtures();
    return {
        polygons[0],
        polygons[1],
        polygons[2],
        polygons[3],
        {{0, 0, 0},
         {8, 0, 1},
         {8, 8, 2},
         {6, 8, 3},
         {6, 2, 4},
         {2, 2, 5},
         {2, 6, 6},
         {4, 6, 7},
         {4, 8, 8},
         {0, 8, 9}},
        {{0, 0, 0}, {6, 1, 1}, {4, 5, 2}, {3, 2, 3}, {1, 6, 4}, {-1, 3, 5}},
        {{0, 0, 0}, {5, 1, 1}, {4, 5, 2}, {-1, 3, 3}},
    };
}

void check_fixture_orders(const std::vector<Point>& fixture) {
    for (bool reverse : {false, true}) {
        for (std::size_t first = 0; first < fixture.size(); ++first) {
            check_polygon(test::boundary_order(fixture, reverse, first, 71), first == 0);
        }
    }
}

void check_random_polygons(std::size_t block) {
    std::mt19937 random(337);
    for (std::size_t test = 0; test < 120; ++test) {
        const std::size_t count = 3 + random() % 25;
        std::vector<Point> vertices;
        vertices.reserve(count);
        vertices.push_back({-1, -3, 0});
        for (std::size_t vertex = 1; vertex + 1 < count; ++vertex)
            vertices.push_back({Exact(vertex) / 3, Exact(random() % 17) / 5, vertex});
        vertices.push_back({Exact(count), -3, count - 1});
        vertices =
            test::boundary_order(test::quarter_turns(std::move(vertices), test % 3 == 0 ? 1U : 0U),
                                 test % 2 == 0, random() % count, 103);
        if (test / 10 == block)
            check_polygon(vertices, test < 8);
    }
}

void check_radial_polygons(std::size_t block) {
    std::mt19937 random(7349);
    for (std::size_t test = 0; test < 120; ++test) {
        const std::size_t side_count = 2 + random() % 7;
        std::vector<Point> vertices;
        vertices.reserve(4 * side_count);
        for (std::size_t quadrant = 0; quadrant < 4; ++quadrant) {
            for (std::size_t step = 0; step < side_count; ++step) {
                const Exact scale = Exact(1 + random() % 20) / 7;
                Exact x = Exact(side_count - step) * scale;
                Exact y = Exact(step) * scale;
                for (std::size_t turn = 0; turn < quadrant; ++turn) {
                    const Exact old_x = x;
                    x = -y;
                    y = old_x;
                }
                vertices.push_back({x, y, vertices.size()});
            }
        }
        const std::size_t first = random() % vertices.size();
        if (test / 10 == block)
            check_polygon(test::boundary_order(vertices, test % 2 == 0, first, 233), test < 8);
    }
}

void check_exhaustive_heights() {
    for (std::size_t sequence = 0; sequence < 81; ++sequence) {
        std::vector<Point> vertices{{-1, -3, 0}};
        vertices.reserve(6);
        for (const Point& vertex : test::ternary_height_vertices(sequence, 4, 1, 1))
            vertices.push_back(vertex);
        vertices.push_back({4, -3, 5});
        check_polygon(vertices, false);
    }
}

void check_extreme_coordinates() {
    for (const auto& fixture : fixtures()) {
        for (bool transpose : {false, true}) {
            auto vertices = fixture;
            for (Point& point : vertices) {
                point.x *= Exact(0x1p-400);
                point.y *= Exact(0x1p400);
                if (transpose)
                    std::swap(point.x, point.y);
            }
            check_polygon(vertices, true);
        }
    }
}

void check_multiple_subdivisions() {
    for (const auto& input : fixtures()) {
        const std::vector<Point> fixture = clockwise_vertices(input);
        std::vector<Point> vertices;
        vertices.reserve(5 * fixture.size());
        std::vector<std::size_t> original_positions;
        original_positions.reserve(fixture.size());
        for (std::size_t edge = 0; edge + 1 < fixture.size(); ++edge) {
            original_positions.push_back(vertices.size());
            const std::size_t pieces = 3 + edge % 3;
            const Point& a = fixture[edge];
            const Point& b = fixture[edge + 1];
            for (std::size_t piece = 0; piece < pieces; ++piece) {
                const Exact t = Exact(piece) / Exact(pieces);
                vertices.push_back({a.x + t * (b.x - a.x), a.y + t * (b.y - a.y),
                                    SOS_NONE - 257 + vertices.size()});
            }
        }
        original_positions.push_back(vertices.size());
        const Point& last = fixture.back();
        vertices.push_back({last.x, last.y, SOS_NONE - 257 + vertices.size()});
        const Polygon curve(std::move(vertices));
        const Submap map = build_full_visibility_map(curve);
        check_result(curve, original_positions, map,
                     extract_trapezoids(curve, map, original_positions));
    }
}

}

int main(int argc, char** argv) {
    const std::vector<std::vector<Point>> polygons = fixtures();
    std::vector<chazelle::test::TestCase> cases;
    for (std::size_t f = 0; f < polygons.size(); ++f)
        cases.push_back({"fixture-orders-" + std::to_string(f),
                         [&polygons, f] { check_fixture_orders(polygons[f]); }});
    for (std::size_t block = 0; block < 12; ++block) {
        cases.push_back(
            {"random-polygons-" + std::to_string(block), [=] { check_random_polygons(block); }});
        cases.push_back(
            {"radial-polygons-" + std::to_string(block), [=] { check_radial_polygons(block); }});
    }
    cases.push_back({"exhaustive-heights", check_exhaustive_heights});
    cases.push_back({"extreme-coordinates", check_extreme_coordinates});
    cases.push_back({"multiple-subdivisions", check_multiple_subdivisions});
    return chazelle::test::run_cases(argc, argv, cases);
}
