#pragma once

#include "polygon/point.h"
#include "random.h"

#include <cstdint>
#include <vector>

namespace chazelle::test {

inline std::vector<Point> square_vertices() {
    return {{0, 0, 0}, {12, 0, 1}, {12, 12, 2}, {0, 12, 3}};
}

inline std::vector<Point> spiral_vertices() {
    return {{0, 0, 0},   {12, 0, 1}, {12, 12, 2}, {0, 12, 3}, {0, 2, 4},  {10, 2, 5},
            {10, 10, 6}, {2, 10, 7}, {2, 4, 8},   {8, 4, 9},  {8, 8, 10}, {4, 8, 11}};
}

inline std::vector<Point> zigzag18_vertices() {
    return {{0.0, 14.35, 0},   {1.1, 12.28, 1},   {2.4, 11.46, 2},   {3.6, 22.60, 3},
            {5.1, 37.35, 4},   {6.3, 6.76, 5},    {7.6, 38.54, 6},   {8.5, 9.75, 7},
            {10.2, 23.86, 8},  {11.4, 29.38, 9},  {12.9, 34.53, 10}, {14.1, 3.11, 11},
            {15.5, 18.42, 12}, {16.8, 27.90, 13}, {18.0, 8.02, 14},  {19.3, 31.77, 15},
            {20.7, 16.09, 16}, {22.0, 24.71, 17}};
}

inline std::vector<Point> quarter_turns(std::vector<Point> vertices, std::size_t turns) {
    for (Point& vertex : vertices)
        for (std::size_t turn = 0; turn < turns; ++turn) {
            const Exact x = vertex.x;
            vertex.x = -vertex.y;
            vertex.y = x;
        }
    return vertices;
}

inline std::vector<Point> ternary_height_vertices(std::size_t sequence, std::size_t count,
                                                  const Exact& x_scale = 1,
                                                  std::size_t first_tag = 0) {
    std::vector<Point> vertices;
    vertices.reserve(count);
    for (std::size_t vertex = 0; vertex < count; ++vertex) {
        vertices.push_back({Exact(vertex) * x_scale, Exact(sequence % 3), first_tag + vertex});
        sequence /= 3;
    }
    return vertices;
}

inline std::vector<Point> random_height_vertices(DeterministicRandomGenerator& random,
                                                 std::size_t count, std::size_t heights,
                                                 const Exact& x_scale = 1,
                                                 const Exact& y_scale = 1) {
    std::vector<Point> vertices;
    vertices.reserve(count);
    for (std::size_t vertex = 0; vertex < count; ++vertex)
        vertices.push_back(
            {Exact(vertex) * x_scale, Exact(random.next() % heights) * y_scale, vertex});
    return vertices;
}

enum class CurveTransform : std::uint8_t { none, swap_axes, rotate, half_turn, mirror };

inline std::vector<Point> random_walk_vertices(DeterministicRandomGenerator& random,
                                               std::size_t count, bool duplicate_heights = false,
                                               CurveTransform transform = CurveTransform::none) {
    std::vector<Point> vertices;
    vertices.reserve(count);
    Exact x = 0.0;
    for (std::size_t vertex = 0; vertex < count; ++vertex) {
        x += random.uniform(0.5, 2.0);
        const Exact y =
            duplicate_heights ? Exact(random.next() % 8) : Exact(random.uniform(0.0, 40.0));
        Point point{x, y, vertex};
        switch (transform) {
        case CurveTransform::none:
            break;
        case CurveTransform::swap_axes:
            point.x = y;
            point.y = x;
            break;
        case CurveTransform::rotate:
            point.x = x + y;
            point.y = y - x;
            break;
        case CurveTransform::half_turn:
            point.x = -x;
            point.y = -y;
            break;
        case CurveTransform::mirror:
            point.x = -x;
            break;
        }
        vertices.push_back(point);
    }
    return vertices;
}

}
