#pragma once

#include "cases.h"
#include "merge/oracle.h"
#include "polygon/polygon.h"
#include "submap/chord_inventory.h"
#include "submap/submap.h"
#include "submap/tree_decomposition.h"
#include "visibility/bounded_regions.h"

#include <algorithm>
#include <cassert>
#include <tuple>
#include <utility>
#include <vector>

namespace chazelle::test {

using ChordKey = std::tuple<std::size_t, std::size_t, Side, std::size_t, Side, bool>;

inline ChordKey chord_key(const Chord& chord) {
    return {chord.y_tag,      chord.left_edge,  chord.left_side,
            chord.right_edge, chord.right_side, chord.is_null_length};
}

inline std::vector<ChordKey> live_chord_keys(const Submap& submap) {
    std::vector<ChordKey> keys;
    keys.reserve(submap.num_live_chords());
    for (std::size_t index = 0; index < submap.num_chords(); ++index)
        if (!submap.chord(index).dead)
            keys.push_back(chord_key(submap.chord(index)));
    std::sort(keys.begin(), keys.end());
    return keys;
}

inline std::size_t find_chord(const Submap& submap, const ChordKey& key) {
    std::size_t found = NONE;
    for (std::size_t index = 0; index < submap.num_chords(); ++index) {
        if (submap.chord(index).dead || chord_key(submap.chord(index)) != key)
            continue;
        assert(found == NONE && "[C91 §2.1 tex 72]: a chord of V(C) is determined by its y and "
                                "its two endpoint edges and sides");
        found = index;
    }
    return found;
}

inline PendingChord canonical_chord(const Chord& chord, const Polygon& curve) {
    PendingChord value{chord.symbolic_y(), chord.left_edge,  chord.left_side,
                       chord.right_edge,   chord.right_side, chord.is_null_length};
    canonicalize_chord(value, curve);
    return value;
}

inline ChordKey canonical_chord_key(const PendingChord& value) {
    return {value.y.tag,        value.left_edge_c, value.left_side,
            value.right_edge_c, value.right_side,  value.is_null_length};
}

inline std::vector<ChordKey> canonical_chord_keys(const Submap& submap, const Polygon& curve,
                                                  bool vertex_chords_only = false) {
    std::vector<ChordKey> keys;
    keys.reserve(submap.num_chords());
    for (std::size_t index = 0; index < submap.num_chords(); ++index) {
        assert(!submap.chord(index).dead && "the compared maps are compact");
        const PendingChord value = canonical_chord(submap.chord(index), curve);
        [[maybe_unused]] const std::size_t source = curve.local_index_of_tag(value.y.tag);
        assert(source != NONE && symbolic_y_equal(value.y, symbolic_y_of(curve.vertex(source))) &&
               "[C91 §2.1 tex 72]: every chord lies at the height of the vertex it comes from");
        if (vertex_chords_only && value.left_edge_c != source && value.left_edge_c + 1 != source &&
            value.right_edge_c != source && value.right_edge_c + 1 != source)
            continue;
        keys.push_back(canonical_chord_key(value));
    }
    std::sort(keys.begin(), keys.end());
    return keys;
}

inline std::vector<PendingChord> pending_chords(const Submap& submap) {
    std::vector<PendingChord> chords;
    chords.reserve(submap.num_chords());
    for (std::size_t index = 0; index < submap.num_chords(); ++index) {
        const Chord& chord = submap.chord(index);
        assert(!chord.dead && "[C91 §2.4 tex 138]: a map in normal form has no removed chords");
        chords.push_back({chord.symbolic_y(), chord.left_edge, chord.left_side, chord.right_edge,
                          chord.right_side, chord.is_null_length});
    }
    return chords;
}

inline std::size_t assert_normal_form_numbering(const Polygon& curve,
                                                const std::vector<PendingChord>& chords) {
    [[maybe_unused]] auto first_end = [&](std::size_t index) {
        const ChordEndpoint left{chords[index].left_edge_c, chords[index].left_side,
                                 chords[index].y, index, true};
        const ChordEndpoint right{chords[index].right_edge_c, chords[index].right_side,
                                  chords[index].y, index, false};
        return chord_endpoint_precedes(curve, chords, right, left) ? right : left;
    };
    std::size_t nulls = 0;
    for (std::size_t index = 0; index < chords.size(); ++index) {
        nulls += chords[index].is_null_length;
        if (index == 0)
            continue;
        assert((!chords[index - 1].is_null_length || chords[index].is_null_length) &&
               "[C91 §2.4 tex 138]: zero-length chords are numbered last, as a group");
        assert((chords[index - 1].is_null_length != chords[index].is_null_length ||
                chord_endpoint_precedes(curve, chords, first_end(index - 1), first_end(index))) &&
               "[C91 §2.4 tex 138]: inside each group chords are numbered by the first endpoint "
               "met along the canonical traversal");
    }
    return nulls;
}

inline std::vector<std::size_t> live_region_arcs(const Submap& submap, std::size_t region) {
    std::vector<std::size_t> arcs;
    for (std::size_t arc = 0; arc < submap.num_arcs(); ++arc)
        if (!submap.arc(arc).dead && submap.arc(arc).region_node == region)
            arcs.push_back(arc);
    return arcs;
}

inline std::size_t max_region_weight(const Submap& submap) {
    std::size_t weight = 0;
    for (std::size_t region = 0; region < submap.num_nodes(); ++region)
        if (!submap.node(region).dead)
            weight = std::max(weight, submap.region_weight(region));
    return weight;
}

inline std::size_t brute_arc_weight(const Submap& submap, const Polygon& curve, std::size_t arc) {
    const Arc& a = submap.arc(arc);
    const std::size_t edges = curve.num_edges();
    std::vector<std::pair<std::size_t, Side>> pieces;
    std::size_t edge = a.first_edge;
    Side side = a.first_side;
    for (;;) {
        pieces.emplace_back(edge, side);
        assert(pieces.size() <= 2 * edges + 1 &&
               "[C91 §2.1 tex 72]: an arc walk along the double boundary of m edges "
               "visits at most 2m + 1 edge sides");
        if (edge == a.last_edge && side == a.last_side)
            break;
        if (side == LEFT) {
            if (edge + 1 < edges)
                ++edge;
            else
                side = RIGHT;
        } else {
            if (edge > 0)
                --edge;
            else
                side = LEFT;
        }
    }
    const SymbolicY start_y = submap.arc_start_symbolic_y(arc, curve);
    const SymbolicY end_y = submap.arc_end_symbolic_y(arc, curve);
    if (pieces.size() == 1)
        return symbolic_y_equal(start_y, end_y) ? 0 : 1;
    auto exit_vertex = [&](std::size_t piece_edge, Side piece_side) {
        const Edge& e = curve.edge(piece_edge);
        return symbolic_y_of(curve.vertex(piece_side == LEFT ? e.end_idx : e.start_idx));
    };
    auto entry_vertex = [&](std::size_t piece_edge, Side piece_side) {
        const Edge& e = curve.edge(piece_edge);
        return symbolic_y_of(curve.vertex(piece_side == LEFT ? e.start_idx : e.end_idx));
    };
    std::size_t count = pieces.size();
    if (symbolic_y_equal(start_y, exit_vertex(pieces.front().first, pieces.front().second)))
        --count;
    if (symbolic_y_equal(end_y, entry_vertex(pieces.back().first, pieces.back().second)))
        --count;
    return count;
}

inline std::size_t brute_region_weight(const Submap& submap, const Polygon& curve,
                                       std::size_t region) {
    std::size_t weight = 0;
    for (const std::size_t arc : live_region_arcs(submap, region))
        weight = std::max(weight, brute_arc_weight(submap, curve, arc));
    return weight;
}

inline void assert_tree_decomposition(const Submap& submap) {
    const TreeDecomposition& tree = submap.tree_decomposition();
    assert(!tree.empty() &&
           "[C91 §2.4(iv) tex 139]: a conformal submap carries its tree decomposition");
    const std::size_t regions = submap.num_live_nodes();
    const std::size_t chords = submap.num_live_chords();
    assert(tree.size() == regions + chords && tree.node(tree.root()).parent == NONE &&
           "[C91 §2.3 tex 114]: internal nodes are the exit chords and leaves the regions");
    std::vector<std::size_t> first(tree.size());
    std::vector<std::size_t> last(tree.size());
    std::vector<std::size_t> leaf(submap.num_nodes(), NONE);
    std::vector<bool> chord_seen(submap.num_chords(), false);
    std::size_t clock = 0;
    std::size_t depth = 0;
    auto visit = [&](auto&& self, std::size_t index, std::size_t level) -> std::size_t {
        first[index] = clock++;
        depth = std::max(depth, level);
        const TreeDecompositionNode& node = tree.node(index);
        std::size_t edges = 0;
        if (node.is_leaf()) {
            assert(node.left_child == NONE && node.right_child == NONE &&
                   node.region_idx < submap.num_nodes() && !submap.node(node.region_idx).dead &&
                   leaf[node.region_idx] == NONE &&
                   "[C91 §2.3 tex 114]: leaves biject with regions");
            leaf[node.region_idx] = index;
        } else {
            assert(node.left_child != NONE && node.right_child != NONE &&
                   tree.node(node.left_child).parent == index &&
                   tree.node(node.right_child).parent == index &&
                   "[C91 §2.3 tex 114]: an internal node is a removed edge with two child "
                   "subtrees");
            assert(node.chord_idx < submap.num_chords() && !submap.chord(node.chord_idx).dead &&
                   !chord_seen[node.chord_idx] &&
                   "[C91 §2.3 tex 114]: internal nodes biject with exit chords");
            chord_seen[node.chord_idx] = true;
            const std::size_t left = self(self, node.left_child, level + 1);
            const std::size_t right = self(self, node.right_child, level + 1);
            edges = left + right + 1;
            assert(4 * left <= 3 * edges && 4 * right <= 3 * edges &&
                   "[C91 §2.3 tex 114]: each subtree keeps at most three quarters of the edges");
        }
        last[index] = clock;
        return edges;
    };
    [[maybe_unused]] const std::size_t edges = visit(visit, tree.root(), 0);
    assert(edges == chords && "[C91 §2.3 tex 114]: a tree of k regions has k - 1 edges");
    std::size_t depth_bound = 0;
    for (std::size_t remaining = chords; remaining > 0; ++depth_bound)
        remaining = remaining * 3 / 4;
    assert(depth <= depth_bound &&
           "[C91 §2.3 tex 114]: each split leaves at most three quarters of the edges on either "
           "side, so the depth is logarithmic");
    for (std::size_t index = 0; index < tree.size(); ++index) {
        const TreeDecompositionNode& node = tree.node(index);
        if (node.is_leaf())
            continue;
        const Chord& chord = submap.chord(node.chord_idx);
        for (std::size_t side = 0; side < 2; ++side) {
            [[maybe_unused]] const std::size_t child =
                side == 0 ? node.left_child : node.right_child;
            [[maybe_unused]] const std::size_t region_leaf = leaf[chord.region[side]];
            assert(region_leaf != NONE && first[child] <= first[region_leaf] &&
                   first[region_leaf] < last[child] &&
                   "[C91 §2.3 tex 114]: removing the root edge splits its two regions apart, and "
                   "each child is the decomposition of one subtree");
        }
    }
}

inline void assert_double_identify_exhaustive(const Submap& submap, const Polygon& curve) {
    const std::size_t end = curve.num_vertices() - 1;
    for (std::size_t edge = 0; edge < curve.num_edges(); ++edge) {
        for (std::size_t vertex = 0; vertex < curve.num_vertices(); ++vertex) {
            const SymbolicY query_y = symbolic_y_of(curve.vertex(vertex));
            Exact query_x;
            if (!edge_crossing_x(curve, edge, query_y, &query_x))
                continue;
            std::vector<std::size_t> expected;
            for (std::size_t arc = 0; arc < submap.num_arcs(); ++arc) {
                const Arc& a = submap.arc(arc);
                if (a.dead)
                    continue;
                const Subarc boundary{a.first_edge,
                                      a.first_side,
                                      a.last_edge,
                                      a.last_side,
                                      submap.arc_start_symbolic_y(arc, curve),
                                      submap.arc_end_symbolic_y(arc, curve)};
                if (subarc_contains_point(boundary, curve, edge, LEFT, query_y, 0, end) ||
                    subarc_contains_point(boundary, curve, edge, RIGHT, query_y, 0, end))
                    expected.push_back(arc);
            }
            [[maybe_unused]] const auto actual = submap.double_identify(edge, query_y, curve);
            assert(actual.count <= 6 && !expected.empty() &&
                   "[C91 §2.4 tex 144]: a point of an edge lies on between one and six arcs");
            assert(actual.count == expected.size() &&
                   "[C91 §2.4 tex 144]: double identification finds exactly the arcs passing "
                   "through q");
            for ([[maybe_unused]] const std::size_t arc : expected)
                assert(std::find(actual.begin(), actual.end(), arc) != actual.end() &&
                       "[C91 §2.4 tex 144]: double identification finds every arc passing "
                       "through q");
        }
    }
}

inline constexpr std::size_t REGION_HEIGHT_RUNS = 4 * (2 * REGION_COMPLETION_GRANULARITY + 9);

inline void require_linear_completion_work(const RegionCompletionWork& work, std::size_t vertices) {
    require(work.vertex_occurrences <= 64 * vertices &&
                work.height_comparisons <= REGION_HEIGHT_RUNS * work.vertex_occurrences &&
                work.ray_edge_tests <= 2048 * vertices && work.endpoint_visits <= 64 * vertices,
            "[C91 §4.2 tex 367, Lemma 2.3 tex 126]: the regions left for completion have a "
            "constant number of edges, so completing them costs constant time per region and "
            "every work counter is linear in the curve size");
}
}
