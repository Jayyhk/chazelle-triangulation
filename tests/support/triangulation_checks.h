#pragma once

#include "triangulation/triangulation.h"
#include "triangulation_geometry.h"

#include <algorithm>
#include <cassert>
#include <map>
#include <utility>
#include <vector>

namespace chazelle::test {

inline std::vector<Point> triangulated_heights(std::span<const Point> points) {
    std::vector<Point> result(points.begin(), points.end());
    if (is_clockwise(points))
        return result;
    for (std::size_t vertex = 0; vertex < result.size(); ++vertex)
        result[vertex].index = points[points.size() - 1 - vertex].index;
    return result;
}

inline void check_triangulation(std::span<const Point> points, const Triangulation& result,
                                bool check_geometry = true) {
    const std::size_t count = points.size();
    assert(count >= 3 && "fixture: a polygon has at least three vertices");
    assert(result.triangles.size() == count - 2 && result.vertex_triangles.size() == count &&
           "[FM84 Algorithm 2 output tex 350-351]: a triangulation of n vertices has "
           "n - 2 triangles and a triangle list at every vertex");
    Exact area = 0;
    Exact symbolic_area = 0;
    for (std::size_t vertex = 0; vertex < count; ++vertex) {
        const Point& a = points[vertex];
        const Point& b = points[(vertex + 1) % count];
        area += a.x * b.y - a.y * b.x;
        symbolic_area += a.x * triangle_height(b) - triangle_height(a) * b.x;
    }
    assert(area != 0 && "fixture: the polygon has nonzero area");
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> edges;
    std::vector<std::size_t> incidents(result.triangles.size(), 0);
    Exact triangle_area = 0;
    Exact triangle_symbolic_area = 0;
    for (const Triangle& triangle : result.triangles) {
        const auto& vertices = triangle.vertices;
        assert(vertices[0] < count && vertices[1] < count && vertices[2] < count &&
               "[FM84 Algorithm 3 tex 430]: triangle corners are polygon vertices");
        assert(vertices[0] != vertices[1] && vertices[1] != vertices[2] &&
               vertices[2] != vertices[0] &&
               "[FM84 Algorithm 3 tex 430]: the three corners of a triangle are distinct");
        const Point& a = points[vertices[0]];
        const Point& b = points[vertices[1]];
        const Point& c = points[vertices[2]];
        const Exact raw = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
        const Exact symbolic = triangle_orientation(a, b, c);
        assert(raw <= 0 && symbolic <= 0 &&
               "[FM84 Algorithm 1 input tex 182-183]: every triangle has the clockwise "
               "orientation of the polygon");
        triangle_area += raw;
        triangle_symbolic_area += symbolic;
        for (std::size_t side = 0; side < 3; ++side)
            ++edges[{vertices[side], vertices[(side + 1) % 3]}];
        if (check_geometry) {
            for (std::size_t vertex = 0; vertex < count; ++vertex) {
                if (std::find(vertices.begin(), vertices.end(), vertex) != vertices.end())
                    continue;
                const Point& point = points[vertex];
                assert(!(triangle_orientation(a, b, point) < 0 &&
                         triangle_orientation(b, c, point) < 0 &&
                         triangle_orientation(c, a, point) < 0) &&
                       "[FM84 Algorithm 3 tex 448-452]: no polygon vertex lies strictly inside a "
                       "triangle");
            }
            if (symbolic < 0) {
                [[maybe_unused]] const Exact x = (a.x + b.x + c.x) / 3;
                [[maybe_unused]] const Exact y =
                    (triangle_height(a) + triangle_height(b) + triangle_height(c)) / 3;
                assert(inside_polygon(points, x, y) &&
                       "[FM84 Theorem 3 tex 472]: each nondegenerate triangle lies inside the "
                       "polygon");
            }
        }
    }
    assert(triangle_area == (area < 0 ? area : -area) &&
           "[FM84 Theorem 3 tex 472]: the triangles tile the polygon, so their areas "
           "sum to its area");
    assert(triangle_symbolic_area == (area < 0 ? symbolic_area : -symbolic_area) &&
           "[FM84 Theorem 3 tex 472]: the triangles tile the polygon, so their "
           "symbolic areas sum to its symbolic area");
    for (std::size_t vertex = 0; vertex < count; ++vertex) {
        std::size_t previous = NONE;
        assert(!result.vertex_triangles[vertex].empty() &&
               "[FM84 Algorithm 2 output tex 350-351]: every vertex points to its list "
               "of adjacent triangles");
        for (const std::size_t triangle : result.vertex_triangles[vertex]) {
            assert(triangle < result.triangles.size() &&
                   (previous == NONE || previous < triangle) &&
                   "[FM84 Algorithm 2 output tex 350-351]: each vertex lists valid triangles "
                   "in increasing order");
            const auto& corners = result.triangles[triangle].vertices;
            assert(std::count(corners.begin(), corners.end(), vertex) == 1 &&
                   "[FM84 Algorithm 2 output tex 350-351]: a listed triangle has the vertex "
                   "as exactly one corner");
            ++incidents[triangle];
            previous = triangle;
        }
        const std::size_t next = (vertex + 1) % count;
        const auto edge = area < 0 ? std::pair{vertex, next} : std::pair{next, vertex};
        assert((edges[edge] == 1 && edges[std::pair{edge.second, edge.first}] == 0) &&
               "[FM84 Theorem 3 tex 472]: each polygon edge bounds exactly one triangle, "
               "on the interior side");
        edges.erase(edge);
        edges.erase({edge.second, edge.first});
    }
    assert(std::all_of(incidents.begin(), incidents.end(),
                       [](std::size_t value) { return value == 3; }) &&
           "[FM84 Algorithm 2 output tex 350-351]: every triangle is listed at its "
           "three corners");
    assert(edges.size() == 2 * (count - 3) &&
           "[FM84 Theorem 3 tex 472]: a triangulation of n vertices has n - 3 "
           "diagonals, each bounding triangles in both directions");
    for (const auto& [edge, occurrences] : edges) {
        assert(occurrences == 1 && edges.at({edge.second, edge.first}) == 1 &&
               "[FM84 Theorem 3 tex 472]: each diagonal bounds one triangle on each side");
        if (check_geometry) {
            for (const auto& entry : edges) {
                const auto& other = entry.first;
                assert(!proper_triangle_crossing(points[edge.first], points[edge.second],
                                                 points[other.first], points[other.second]) &&
                       "[FM84 Theorem 3 tex 472]: diagonals do not cross one another");
            }
            for (std::size_t vertex = 0; vertex < count; ++vertex)
                assert(!proper_triangle_crossing(points[edge.first], points[edge.second],
                                                 points[vertex], points[(vertex + 1) % count]) &&
                       "[FM84 Theorem 3 tex 472]: diagonals do not cross the polygon boundary");
        }
    }
    assert(result.work.polygon_vertices <= 3 * count - 6 &&
           "[FM84 tex 329-332]: at most n - 3 diagonals each add two vertices to the "
           "pieces, so the pieces hold at most 3n - 6 vertices");
    assert(result.work.removed_vertices == result.triangles.size() &&
           "[FM84 Algorithm 3 tex 430-436]: each emitted triangle removes one vertex");
    assert(result.work.forward_steps == result.work.backward_steps &&
           "[FM84 Algorithm 3 analysis tex 457-459]: backward steps balance forward "
           "steps");
    assert(result.work.backward_steps <= count - 3 &&
           "[FM84 Algorithm 3 analysis tex 457-459]: the step backtracks only after "
           "removing a vertex, at most n - 3 times");
    assert(result.work.convexity_tests == count - 2 + result.work.forward_steps &&
           "[FM84 Algorithm 3 tex 426, tex 438]: every convexity test either emits "
           "one of the n - 2 triangles or steps forward");
    assert(result.work.convexity_tests <= 2 * (count - 2) &&
           "[FM84 Theorem 2 tex 464]: unimonotone triangulation takes Theta(n) "
           "steps, here at most 2(n - 2) convexity tests");
    assert(result.work.triangle_incidents == 3 * (count - 2) &&
           "[FM84 Algorithm 2 output tex 350-351]: each of the n - 2 triangles is "
           "listed at its three corners");
}

}
