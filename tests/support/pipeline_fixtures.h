#pragma once

#include "polygon/polygon.h"
#include "submap/boundary_geometry.h"
#include "submap/submap.h"
#include "visibility/naive_visibility.h"

#include <algorithm>
#include <cassert>
#include <vector>

namespace chazelle::test {

template <class Vertex = Point> inline std::vector<std::vector<Vertex>> polygon_fixtures() {
    return {
        {{0, 0, 0}, {4, 0, 1}, {2, 3, 2}},
        {{0, 0, 0}, {4, 0, 1}, {4, 4, 2}, {0, 4, 3}},
        {{0, 0, 0}, {2, 0, 1}, {4, 0, 2}, {4, 2, 3}, {4, 4, 4}, {0, 4, 5}},
        {{0, 0, 0}, {6, 0, 1}, {6, 6, 2}, {4, 6, 3}, {4, 2, 4}, {2, 2, 5}, {2, 6, 6}, {0, 6, 7}},
        {{0, -3, 0},
         {0, 2, 1},
         {1, 8, 2},
         {9, 9, 3},
         {8, 3, 4},
         {8, -2, 5},
         {6, 0, 6},
         {4, 4, 7},
         {2, 1, 8}},
        {{0, 8, 0}, {6, 6, 1}, {4, 4, 2}, {1, 2, 3}, {0, 0, 4}},
        {{0, 0, 0}, {6, 0, 1}, {6, 1, 2}, {5, 1, 3}, {5, 2, 4}, {4, 2, 5}, {4, 3, 6}, {0, 3, 7}}};
}

template <class Vertex>
inline std::vector<Vertex> boundary_order(std::vector<Vertex> vertices, bool reverse,
                                          std::size_t first, std::size_t first_tag = 41) {
    assert(first < vertices.size() && vertices.size() < SOS_NONE - first_tag &&
           "fixture: the rotation starts at a vertex and every vertex tag stays "
           "below SOS_NONE");
    if (reverse)
        std::reverse(vertices.begin(), vertices.end());
    std::rotate(vertices.begin(), vertices.begin() + static_cast<std::ptrdiff_t>(first),
                vertices.end());
    for (std::size_t vertex = 0; vertex < vertices.size(); ++vertex)
        vertices[vertex].index = first_tag + vertex;
    return vertices;
}

template <class Keep> inline Submap visibility_submap(const Polygon& curve, Keep keep) {
    Submap submap = build_full_visibility_map(curve);
    for (std::size_t chord = 0; chord < submap.num_chords(); ++chord)
        if (!submap.chord(chord).dead && !keep(submap.chord(chord)))
            submap.remove_chord(chord, curve);
    submap.compact();
    return submap;
}

inline bool same_end(const Polygon& curve, const SymbolicY& y, std::size_t first_edge,
                     Side first_side, std::size_t second_edge, Side second_side) {
    if (first_side != second_side)
        return false;
    if (first_edge == second_edge)
        return true;
    const std::size_t vertex = std::max(first_edge, second_edge);
    return (first_edge + 1 == second_edge || second_edge + 1 == first_edge) &&
           symbolic_y_equal(y, symbolic_y_of(curve.vertex(vertex))) && !curve.is_y_extremum(vertex);
}

inline RayHit first_contact(const Polygon& curve, const SymbolicY& y, std::size_t edge, Side side) {
    const Point from{edge_x_at_y(curve, edge, y), y.y, y.tag};
    return naive_first_contact(curve, from, y, shooting_direction(edge, side, curve), edge);
}

inline bool sees(const Polygon& curve, const SymbolicY& y, std::size_t from_edge, Side from_side,
                 std::size_t to_edge, Side to_side) {
    const RayHit hit = first_contact(curve, y, from_edge, from_side);
    return hit.hit && hit.x == edge_x_at_y(curve, to_edge, y) &&
           same_end(curve, y, hit.edge, hit.side, to_edge, to_side);
}

inline void assert_chords_are_visible_pairs(const Submap& submap, const Polygon& curve) {
    for (std::size_t ci = 0; ci < submap.num_chords(); ++ci) {
        const Chord& ch = submap.chord(ci);
        if (ch.dead || ch.is_null_length)
            continue;
        assert(sees(curve, ch.symbolic_y(), ch.left_edge, ch.left_side, ch.right_edge,
                    ch.right_side) &&
               sees(curve, ch.symbolic_y(), ch.right_edge, ch.right_side, ch.left_edge,
                    ch.left_side) &&
               "[C91 §2.1 tex 70]: the two ends of a chord see each other with respect to C");
    }
}

inline void assert_geometric_submap(const Submap& submap, const Polygon& curve) {
    assert(simple_open_curve(curve) && "[C91 §2.1 tex 70]: the curve is a simple polygonal curve");
    submap.check_invariants(curve);
    assert_chords_are_visible_pairs(submap, curve);
}
}
