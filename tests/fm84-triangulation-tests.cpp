#include "support/assertions.h"
#include "support/cases.h"
#include "support/pipeline_fixtures.h"
#include "support/triangulation_checks.h"
#include "support/unimonotone_fixture.h"
#include "visibility/naive_visibility.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <initializer_list>
#include <numeric>
#include <random>
#include <span>
#include <utility>
#include <vector>

using namespace chazelle;

namespace {

UnimonotoneDecomposition one_polygon(std::span<const Point> points) {
    UnimonotoneDecomposition result;
    UnimonotonePolygon polygon;
    polygon.vertices.resize(points.size());
    std::iota(polygon.vertices.begin(), polygon.vertices.end(), 0);
    Exact area = 0;
    polygon.top_vertex = 0;
    polygon.bottom_vertex = 0;
    for (std::size_t vertex = 0; vertex < points.size(); ++vertex) {
        const Point& a = points[vertex];
        const Point& b = points[(vertex + 1) % points.size()];
        area += a.x * b.y - a.y * b.x;
        if (test::triangle_height(a) > test::triangle_height(points[polygon.top_vertex]))
            polygon.top_vertex = vertex;
        if (test::triangle_height(a) < test::triangle_height(points[polygon.bottom_vertex]))
            polygon.bottom_vertex = vertex;
    }
    if (area > 0)
        std::reverse(polygon.vertices.begin(), polygon.vertices.end());
    result.polygons.push_back(std::move(polygon));
    return result;
}

Exact raw_orientation(const Point& a, const Point& b, const Point& c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

using Corners = std::array<std::size_t, 3>;

struct PrintedRun {
    std::vector<Corners> triangles;
    std::size_t remaining = 0;
    Corners cycle{};
};

PrintedRun run_printed_algorithm(std::span<const Point> points, std::size_t cap) {
    const std::size_t count = points.size();
    std::vector<std::size_t> next(count);
    std::vector<std::size_t> previous(count);
    std::size_t top = 0;
    std::size_t bottom = 0;
    for (std::size_t vertex = 0; vertex < count; ++vertex) {
        next[vertex] = (vertex + 1) % count;
        previous[vertex] = vertex == 0 ? count - 1 : vertex - 1;
        if (points[vertex].y > points[top].y)
            top = vertex;
        if (points[vertex].y < points[bottom].y)
            bottom = vertex;
    }
    const std::size_t first = 0;
    const std::size_t start = next[top] == bottom ? bottom : top;
    PrintedRun run;
    run.remaining = count;
    std::size_t current = next[start];
    for (std::size_t tests = 0; run.remaining >= 3 && tests < cap; ++tests) {
        const std::size_t before = previous[current];
        const std::size_t after = next[current];
        if (raw_orientation(points[before], points[current], points[after]) <= 0) {
            run.triangles.push_back({before, current, after});
            const std::size_t save = previous[current];
            next[before] = after;
            previous[after] = before;
            current = current == first ? next[first] : save;
            --run.remaining;
        } else {
            current = next[current];
        }
    }
    run.cycle = {current, next[current], next[next[current]]};
    return run;
}

struct PrintedFailure {
    std::vector<Corners> triangles;
    Corners enclosing;
    std::size_t enclosed;
    std::array<Exact, 3> sides;
    Exact cycle_orientation;
    Exact triangle_area;
    Exact polygon_area;
};

void check_printed_failure(std::span<const Point> points, const PrintedFailure& expected) {
    const PrintedRun run = run_printed_algorithm(points, 8 * points.size());
    assert(run.triangles == expected.triangles &&
           std::find(run.triangles.begin(), run.triangles.end(), expected.enclosing) !=
               run.triangles.end() &&
           "[FM84 Algorithm 3 tex 432-435]: the printed step emits exactly the "
           "expected triangles, including the ear that encloses a vertex");
    const auto& [a, b, c] = expected.enclosing;
    const Point& p = points[expected.enclosed];
    assert(raw_orientation(points[a], points[b], p) == expected.sides[0] &&
           raw_orientation(points[b], points[c], p) == expected.sides[1] &&
           raw_orientation(points[c], points[a], p) == expected.sides[2] &&
           expected.sides[0] < 0 && expected.sides[1] < 0 && expected.sides[2] < 0 &&
           test::triangle_orientation(points[a], points[b], p) < 0 &&
           test::triangle_orientation(points[b], points[c], p) < 0 &&
           test::triangle_orientation(points[c], points[a], p) < 0 &&
           "[FM84 Algorithm 3 tex 448-453]: the printed step emits an ear around a vertex");
    Exact polygon_area = 0;
    for (std::size_t vertex = 0; vertex < points.size(); ++vertex) {
        const Point& u = points[vertex];
        const Point& v = points[(vertex + 1) % points.size()];
        polygon_area -= u.x * v.y - u.y * v.x;
    }
    Exact triangle_area = 0;
    for (const auto& [u, v, w] : run.triangles)
        triangle_area -= raw_orientation(points[u], points[v], points[w]);
    assert(polygon_area == expected.polygon_area && triangle_area == expected.triangle_area &&
           triangle_area > polygon_area &&
           "[FM84 Algorithm 3 tex 448-457]: the emitted triangles overlap or extend outside "
           "the polygon");
    const auto& [u, v, w] = run.cycle;
    assert(run.remaining == 3 &&
           raw_orientation(points[u], points[v], points[w]) == expected.cycle_orientation &&
           expected.cycle_orientation > 0 &&
           "[FM84 Algorithm 3 tex 424, 447, 456-457]: the remaining triangle turns "
           "counterclockwise, so each of its three angles tests reflex and the printed loop "
           "never terminates");
}

std::vector<Point> labelled(std::initializer_list<std::pair<Exact, Exact>> coordinates) {
    std::vector<Point> points;
    for (const auto& [x, y] : coordinates)
        points.push_back({x, y, points.size()});
    return points;
}

void check_endpoint_backtracking() {
    const std::vector<Point> points = test::polygon_fixtures()[5];
    const auto result = triangulate_unimonotone(points, one_polygon(points));
    test::check_triangulation(points, result);
    assert((result.triangles[0].vertices == std::array<std::size_t, 3>{0, 1, 2}) &&
           "[FM84 Algorithm 3 tex 432-435, tex 453-455]: the first ear is 012; "
           "pinned because the printed backtrack later removes the start extremum 0 "
           "here");
    assert((result.triangles[1].vertices == std::array<std::size_t, 3>{0, 2, 3}) &&
           "[FM84 Algorithm 3 tex 432-435, tex 453-455]: the step moves forward instead of "
           "backtracking onto the start extremum 0, so the second ear is 023");
    assert((result.triangles[2].vertices == std::array<std::size_t, 3>{0, 3, 4}) &&
           "[FM84 Algorithm 3 tex 432-435, tex 453-455]: the third ear is 034, "
           "keeping both extrema 0 and 4");
    assert(test::triangle_orientation(points[4], points[0], points[3]) < 0 &&
           test::triangle_orientation(points[0], points[2], points[3]) < 0 &&
           test::triangle_orientation(points[2], points[4], points[3]) < 0 &&
           "[FM84 Algorithm 3 printed backtrack]: removing vertex 0 would enclose vertex 3");
    check_printed_failure(points, {{{0, 1, 2}, {4, 0, 2}}, {4, 0, 2}, 3, {-8, -20, -4}, 4, 48, 44});
}

void check_forward_jump_to_extremum() {
    const auto points = labelled({{3, 3}, {2, 0}, {-2, 8}, {0, 5}, {1, 4}});
    const auto result = triangulate_unimonotone(points, one_polygon(points));
    test::check_triangulation(points, result);
    assert((result.triangles[0].vertices == std::array<std::size_t, 3>{4, 0, 1}) &&
           "[FM84 Algorithm 3 tex 432-435, tex 453-455]: the first ear is 401; "
           "pinned because the printed jump to next(first) emits a different, "
           "invalid sequence here");
    assert((result.triangles[1].vertices == std::array<std::size_t, 3>{3, 4, 1}) &&
           "[FM84 Algorithm 3 tex 432-435, tex 453-455]: the second ear is 341");
    assert((result.triangles[2].vertices == std::array<std::size_t, 3>{2, 3, 1}) &&
           "[FM84 Algorithm 3 tex 432-435, tex 453-455]: the last ear is 231");
    check_printed_failure(points, {{{4, 0, 1}, {4, 1, 2}}, {4, 1, 2}, 3, {-3, -4, -1}, 1, 15, 14});
}

void check_every_list_head() {
    const std::array<std::pair<Exact, Exact>, 6> hexagon{
        {{-2, 1}, {-9, 5}, {-10, 6}, {-1, 9}, {0, 10}, {2, 0}}};
    const std::vector<Corners> corrected{{5, 0, 1}, {5, 1, 2}, {5, 2, 3}, {5, 3, 4}};
    for (std::size_t head = 0; head < hexagon.size(); ++head) {
        std::vector<Point> points;
        for (std::size_t vertex = 0; vertex < hexagon.size(); ++vertex) {
            const auto& [x, y] = hexagon[(vertex + head) % hexagon.size()];
            points.push_back({x, y, vertex});
        }
        const auto label = [&](std::size_t original) {
            return (original + hexagon.size() - head) % hexagon.size();
        };
        const auto relabel = [&](const Corners& corners) {
            return Corners{label(corners[0]), label(corners[1]), label(corners[2])};
        };
        const auto result = triangulate_unimonotone(points, one_polygon(points));
        test::check_triangulation(points, result);
        assert(result.triangles.size() == corrected.size() &&
               "[FM84 Algorithm 3 tex 456-457]: the hexagon yields four triangles");
        for (std::size_t index = 0; index < corrected.size(); ++index)
            assert(result.triangles[index].vertices == relabel(corrected[index]) &&
                   "[FM84 Algorithm 3 tex 432-435, tex 453-455]: for every list head the "
                   "ears are 501, 512, 523, 534 relabelled; pinned because the printed step "
                   "emits an invalid sequence here");
        PrintedFailure expected =
            head == 0 ? PrintedFailure{{{5, 0, 1}, {5, 1, 2}, {4, 5, 2}}, {4, 5, 2}, 3,
                                       {-12, -90, -6}, 6, 123, 117}
                      : PrintedFailure{{{5, 0, 1}, {4, 5, 1}, {4, 1, 2}}, {4, 5, 1}, 3,
                                       {-12, -84, -4}, 6, 123, 117};
        for (auto& triangle : expected.triangles)
            triangle = relabel(triangle);
        expected.enclosing = relabel(expected.enclosing);
        expected.enclosed = label(expected.enclosed);
        check_printed_failure(points, expected);
    }
}

void check_chain_orders() {
    const std::vector<std::vector<Point>> fixtures{
        {{0, 0, 0}, {4, 2, 1}, {0, 4, 2}},
        {{0, 0, 0}, {3, 1, 1}, {1, 2, 2}, {5, 3, 3}, {1, 4, 4}, {6, 5, 5}, {0, 6, 6}},
        {{0, 0, 0}, {1, 1, 1}, {2, 2, 2}, {3, 3, 3}, {0, 5, 4}},
        {{0, 0, 0}, {3, 1, 1}, {3, 2, 2}, {3, 3, 3}, {2, 4, 4}, {0, 5, 5}}};
    for (const auto& fixture : fixtures) {
        for (bool reverse : {false, true}) {
            for (bool reflect : {false, true}) {
                for (std::size_t first = 0; first < fixture.size(); ++first) {
                    auto points = test::boundary_order(fixture, reverse, first, SOS_NONE - 97);
                    if (reflect)
                        for (Point& point : points)
                            point.x = -point.x;
                    const auto partition = one_polygon(points);
                    const auto result = triangulate_unimonotone(points, partition);
                    test::check_triangulation(points, result);
                    auto rotated = partition;
                    auto& boundary = rotated.polygons[0].vertices;
                    std::rotate(boundary.begin(), boundary.begin() + 1, boundary.end());
                    const auto other = triangulate_unimonotone(points, rotated);
                    assert(other.triangles.size() == result.triangles.size() &&
                           "[FM84 Algorithm 3 tex 420-423]: the start vertex is fixed by the "
                           "extrema, not by the list head, so rotating the boundary list gives as "
                           "many triangles");
                    for (std::size_t index = 0; index < result.triangles.size(); ++index)
                        assert(other.triangles[index].vertices ==
                                   result.triangles[index].vertices &&
                               "[FM84 Algorithm 3 tex 420-423]: the start vertex is fixed by the "
                               "extrema, not by the list head, so rotating the boundary list "
                               "gives the same triangles");
                }
            }
        }
    }
    std::mt19937 random(1601984);
    std::size_t forward = 0;
    for (std::size_t sample = 0; sample < 250; ++sample) {
        const std::size_t count = 3 + random() % 25;
        std::vector<Point> points{{0, 0, 0}};
        for (std::size_t vertex = 1; vertex + 1 < count; ++vertex)
            points.push_back({Exact(1 + random() % 40) / 7, Exact(vertex), vertex});
        points.push_back({0, Exact(count), count - 1});
        points = test::boundary_order(points, sample % 2 == 0, 0, 71);
        const auto result = triangulate_unimonotone(points, one_polygon(points));
        forward += result.work.forward_steps;
        test::check_triangulation(points, result);
    }
    assert(forward > 0 && "[FM84 Algorithm 3 tex 438]: coverage: some random unimonotone polygons "
                          "take a forward step past a reflex vertex");
}

void check_counterclockwise_reversal() {
    const std::vector<Point> counterclockwise{{0, 0, 5}, {4, 0, 6}, {4, 4, 7}, {0, 4, 8}};
    assert(!is_clockwise(counterclockwise) &&
           "[FM84 Algorithm 1 input tex 182-183]: a counterclockwise square is not "
           "clockwise");
    const std::vector<Point> clockwise = clockwise_vertices(counterclockwise);
    assert(is_clockwise(clockwise) &&
           "[FM84 Algorithm 1 input tex 182-183]: clockwise_vertices returns "
           "clockwise order");
    for (std::size_t position = 0; position < clockwise.size(); ++position) {
        const Point& input = counterclockwise[clockwise.size() - 1 - position];
        assert(clockwise[position].x == input.x && clockwise[position].y == input.y &&
               clockwise[position].index == counterclockwise[position].index &&
               "working position j holds input vertex n-1-j, with tags in position order");
    }
    const std::vector<Point> unchanged = clockwise_vertices(clockwise);
    assert(std::equal(unchanged.begin(), unchanged.end(), clockwise.begin(),
                      [](const Point& a, const Point& b) {
                          return a.x == b.x && a.y == b.y && a.index == b.index;
                      }) &&
           "[FM84 Algorithm 1 input tex 182-183]: a clockwise input is kept "
           "unchanged");
    const Triangulation input_order = triangulate_polygon(counterclockwise);
    const Triangulation working_order = triangulate_polygon(clockwise);
    assert(input_order.triangles.size() == working_order.triangles.size() &&
           "[FM84 Algorithm 1 input tex 182-183]: a counterclockwise input is "
           "triangulated through its clockwise working order");
    for (std::size_t triangle = 0; triangle < input_order.triangles.size(); ++triangle)
        for (std::size_t corner = 0; corner < 3; ++corner)
            assert(input_order.triangles[triangle].vertices[corner] ==
                       clockwise.size() - 1 - working_order.triangles[triangle].vertices[corner] &&
                   "[FM84 Algorithm 1 input tex 182-183]: triangles of the clockwise working "
                   "order are reported in input labels, position j being input vertex n-1-j");
    test::check_triangulation(test::triangulated_heights(counterclockwise), input_order);
}

void check_trapezoid_pipeline() {
    const auto polygons = test::polygon_fixtures();
    const std::vector<std::vector<Point>> fixtures(polygons.begin() + 1, polygons.begin() + 5);
    for (const auto& fixture : fixtures) {
        for (bool reverse : {false, true}) {
            for (std::size_t first = 0; first < fixture.size(); ++first) {
                const auto points = test::boundary_order(fixture, reverse, first, 113);
                const std::vector<Point> clockwise = clockwise_vertices(points);
                const Polygon curve(clockwise);
                std::vector<std::size_t> identity(clockwise.size());
                std::iota(identity.begin(), identity.end(), 0);
                const auto trapezoids =
                    extract_trapezoids(curve, build_full_visibility_map(curve), identity);
                test::check_triangulation(clockwise, triangulate_trapezoids(clockwise, trapezoids));
                if (first == 0)
                    test::check_triangulation(test::triangulated_heights(points),
                                              triangulate_polygon(points));
            }
        }
    }
    auto points = fixtures.back();
    for (auto& point : points) {
        point.x *= Exact(0x1p-400);
        point.y *= Exact(0x1p400);
    }
    test::check_triangulation(test::triangulated_heights(points), triangulate_polygon(points));
    for (std::size_t size : {1U, 2U, 3U, 5U, 17U, 31U}) {
        const auto input = test::alternating_chains(size);
        test::check_triangulation(input.vertices,
                                  triangulate_trapezoids(input.vertices, input.trapezoids), false);
    }
}

void check_premises() {
    const std::vector<Point> points = test::polygon_fixtures()[5];
    const auto valid = one_polygon(points);
    test::require_assertion_abort([&] {
        auto invalid = valid;
        invalid.polygons.clear();
        triangulate_unimonotone(points, invalid);
    });
    test::require_assertion_abort([&] {
        auto invalid = valid;
        invalid.polygons[0].vertices[1] = points.size();
        triangulate_unimonotone(points, invalid);
    });
    test::require_assertion_abort([&] {
        auto invalid = valid;
        invalid.polygons[0].vertices[1] = 0;
        triangulate_unimonotone(points, invalid);
    });
    test::require_assertion_abort([&] {
        auto invalid = valid;
        invalid.polygons[0].top_vertex = 1;
        triangulate_unimonotone(points, invalid);
    });
    test::require_assertion_abort([&] {
        auto invalid = valid;
        std::reverse(invalid.polygons[0].vertices.begin(), invalid.polygons[0].vertices.end());
        triangulate_unimonotone(points, invalid);
    });
    test::require_assertion_abort([&] {
        auto invalid = valid;
        std::swap(invalid.polygons[0].vertices[1], invalid.polygons[0].vertices[2]);
        triangulate_unimonotone(points, invalid);
    });
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(
        argc, argv,
        {{"endpoint-backtracking", check_endpoint_backtracking},
         {"forward-jump-to-extremum", check_forward_jump_to_extremum},
         {"every-list-head", check_every_list_head},
         {"chain-orders", check_chain_orders},
         {"counterclockwise-reversal", check_counterclockwise_reversal},
         {"trapezoid-pipeline", check_trapezoid_pipeline},
         {"premises", check_premises}});
}
