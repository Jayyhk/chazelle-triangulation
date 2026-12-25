#include "../polygon/polygon.h"
#include "submap.h"

#include <algorithm>
#include <utility>

namespace chazelle {

namespace {

struct ArcOrderKey {
    std::size_t trav;
    SymbolicY y;
    bool asc;
    bool zero;
    std::size_t idx;
};

std::vector<ArcOrderKey> arc_order_keys(const Submap& submap, const Polygon& polygon) {
    const std::size_t n_edges = polygon.num_edges();
    auto edge_ascends = [&](std::size_t e) -> bool {
        const auto& ed = polygon.edge(e);
        return symbolic_y_less(symbolic_y_of(polygon.vertex(ed.start_idx)),
                               symbolic_y_of(polygon.vertex(ed.end_idx)));
    };
    std::vector<ArcOrderKey> keys(submap.num_arcs());
    for (std::size_t i = 0; i < submap.num_arcs(); ++i) {
        const Arc& a = submap.arc(i);
        assert(!a.dead && "compact() leaves no dead arcs");
        std::size_t trav = (a.first_side == LEFT) ? a.first_edge : 2 * n_edges - 1 - a.first_edge;
        bool asc = (a.first_side == LEFT) == edge_ascends(a.first_edge);
        keys[i] =
            ArcOrderKey{trav, submap.arc_start_symbolic_y(i, polygon), asc, a.edge_count == 0, i};
    }
    return keys;
}

bool arc_order_precedes(const ArcOrderKey& a, const ArcOrderKey& b) {
    if (a.trav != b.trav)
        return a.trav < b.trav;
    if (!symbolic_y_equal(a.y, b.y))
        return a.asc ? symbolic_y_less(a.y, b.y) : symbolic_y_greater(a.y, b.y);
    return a.zero && !b.zero;
}

}

void Submap::compact() {
    for (const auto& a : arc_sequence_) {
        if (a.dead)
            continue;
        assert(a.region_node < nodes_.size() && !nodes_[a.region_node].dead &&
               "[C91 §2.2 tex 96]: live arc must point to a live region "
               "(remove_chord's slot walk is exhaustive)");
    }

    std::vector<std::size_t> region_remap(nodes_.size(), NONE);
    {
        std::size_t j = 0;
        for (std::size_t i = 0; i < nodes_.size(); ++i) {
            if (!nodes_[i].dead) {
                region_remap[i] = j;
                if (j != i)
                    nodes_[j] = std::move(nodes_[i]);
                ++j;
            }
        }
        nodes_.resize(j);
    }

    std::vector<std::size_t> chord_remap(chords_.size(), NONE);
    {
        std::vector<Chord> kept;
        kept.reserve(live_chords_);
        for (const bool null_group : {false, true})
            for (std::size_t i = 0; i < chords_.size(); ++i)
                if (!chords_[i].dead && chords_[i].is_null_length == null_group) {
                    chord_remap[i] = kept.size();
                    kept.push_back(std::move(chords_[i]));
                }
        assert(kept.size() == live_chords_ &&
               "[C91 §3.3 tex 276]: putting S in normal form keeps every live chord, null-length "
               "chords last");
        chords_ = std::move(kept);
    }

    std::vector<std::size_t> arc_remap(arc_sequence_.size(), NONE);
    {
        std::size_t j = 0;
        for (std::size_t i = 0; i < arc_sequence_.size(); ++i) {
            if (!arc_sequence_[i].dead) {
                arc_remap[i] = j;
                if (j != i)
                    arc_sequence_[j] = arc_sequence_[i];
                ++j;
            }
        }
        arc_sequence_.resize(j);
    }

    for (auto& a : arc_sequence_) {
        assert(a.region_node != NONE && region_remap[a.region_node] != NONE);
        a.region_node = region_remap[a.region_node];
    }

    auto remap_adjacent_arcs = [&](Chord::AdjArcs& adj) {
        for (std::size_t k = 0; k < adj.count; ++k) {
            if (adj.arcs[k] != NONE) {
                assert(arc_remap[adj.arcs[k]] != NONE);
                adj.arcs[k] = arc_remap[adj.arcs[k]];
            }
        }
    };
    for (auto& ch : chords_) {
        for (auto& r : ch.region) {
            assert(r != NONE && region_remap[r] != NONE);
            r = region_remap[r];
        }
        remap_adjacent_arcs(ch.left_adj);
        remap_adjacent_arcs(ch.right_adj);
    }

    for (auto& nd : nodes_) {
        std::size_t retained_chord_count = 0;
        for (std::size_t ci : nd.incident_chords) {
            if (chord_remap[ci] != NONE)
                nd.incident_chords[retained_chord_count++] = chord_remap[ci];
        }
        nd.incident_chords.resize(retained_chord_count);
    }

    if (start_arc != NONE) {
        assert(arc_remap[start_arc] != NONE);
        start_arc = arc_remap[start_arc];
    }
    if (end_arc != NONE) {
        assert(arc_remap[end_arc] != NONE);
        end_arc = arc_remap[end_arc];
    }

    left_right_boundary_ = 0;
    for (std::size_t i = 0; i < arc_sequence_.size(); ++i) {
        if (arc_sequence_[i].first_side == LEFT)
            left_right_boundary_ = i + 1;
    }

    compacted_ = true;
    tree_decomp_dirty_ = true;

    number_regions_by_parent_chord();
}

void Submap::number_regions_by_parent_chord() {
    assert(compacted_ && "[C91 §2.4]: regions are numbered on a compacted submap");
    const std::size_t region_count = nodes_.size();
    const std::size_t chord_count = chords_.size();
    if (start_arc == NONE) {
        assert(chord_count == 0 && region_count <= 1);
        return;
    }
    assert(region_count == chord_count + 1 &&
           "[C91 §2.2 tex 110]: the dual graph is a tree with one edge per chord");
    const std::size_t root = arc_sequence_[start_arc].region_node;

    std::vector<std::size_t> region_remap(region_count, NONE);
    region_remap[root] = 0;
    std::vector<std::size_t> pending{root};
    std::size_t visited = 0;
    while (!pending.empty()) {
        const std::size_t region = pending.back();
        pending.pop_back();
        ++visited;
        for (std::size_t chord_index : nodes_[region].incident_chords) {
            Chord& chord = chords_[chord_index];
            const std::size_t neighbor =
                chord.region[0] == region ? chord.region[1] : chord.region[0];
            if (region_remap[neighbor] != NONE)
                continue;
            region_remap[neighbor] = chord_index + 1;
            chord.region[0] = region;
            chord.region[1] = neighbor;
            pending.push_back(neighbor);
        }
    }
    assert(visited == region_count && "[C91 §2.2 tex 110]: the dual graph is connected");

    std::vector<SubmapNode> numbered(region_count);
    for (std::size_t r = 0; r < region_count; ++r)
        numbered[region_remap[r]] = std::move(nodes_[r]);
    nodes_ = std::move(numbered);
    for (Arc& arc : arc_sequence_)
        arc.region_node = region_remap[arc.region_node];
    for (Chord& chord : chords_)
        for (std::size_t& region : chord.region)
            region = region_remap[region];
    tree_decomp_dirty_ = true;
}

std::size_t Submap::arrival_arc(std::size_t chord_idx, std::size_t region,
                                const Polygon& polygon) const {
    const Chord& c = chords_[chord_idx];
    assert(!c.dead && (c.region[0] == region || c.region[1] == region));
    if (c.is_null_length) {
        const std::size_t sl = c.left_adj.arcs[0];
        const std::size_t sr = c.right_adj.arcs[0];
        const bool sl_in_region = arc_sequence_[sl].region_node == region;
        assert(sl_in_region != (arc_sequence_[sr].region_node == region) &&
               "[C91 §2.1 tex 72]: one slot of a null-length chord lies on each side");
        const std::size_t slot_arc = sl_in_region ? sl : sr;
        if (region == c.region[1])
            return slot_arc;
        const Arc& oa = arc_sequence_[slot_arc];
        const bool slot_is_before =
            oa.last_side == c.left_side &&
            (oa.last_edge == c.left_edge || oa.last_edge + 1 == c.left_edge ||
             oa.last_edge == c.left_edge + 1) &&
            symbolic_y_equal(arc_end_symbolic_y(slot_arc, polygon), c.symbolic_y());
        if (slot_is_before)
            return slot_arc;
        const auto& e = polygon.edge(c.left_edge);
        const std::size_t vertex =
            symbolic_y_equal(c.symbolic_y(), symbolic_y_of(polygon.vertex(e.start_idx)))
                ? e.start_idx
                : e.end_idx;
        return find_junction_arc(c, true, c.left_edge, c.left_side, vertex, false, slot_arc,
                                 sl_in_region ? sr : sl, polygon);
    }
    auto before_arc = [&](const Chord::AdjArcs& adj, std::size_t edge, Side side) {
        if (adj.count == 1)
            return adj.arcs[0];
        const Arc& a = arc_sequence_[adj.arcs[0]];
        const bool first_starts_here =
            a.first_edge == edge && a.first_side == side &&
            symbolic_y_equal(arc_start_symbolic_y(adj.arcs[0], polygon), c.symbolic_y());
        return first_starts_here ? adj.arcs[1] : adj.arcs[0];
    };
    const std::size_t left_before = before_arc(c.left_adj, c.left_edge, c.left_side);
    const std::size_t right_before = before_arc(c.right_adj, c.right_edge, c.right_side);
    const bool left_arrives = arc_sequence_[left_before].region_node == region;
    assert(left_arrives != (arc_sequence_[right_before].region_node == region) &&
           "[C91 §2.2 tex 96]: a region's boundary reaches each of its chords through exactly "
           "one endpoint");
    return left_arrives ? left_before : right_before;
}

std::vector<std::size_t> Submap::chords_in_boundary_order(std::size_t region,
                                                          const Polygon& polygon) const {
    assert(region < nodes_.size() && !nodes_[region].dead);
    struct Entry {
        ArcOrderKey key;
        std::size_t chord;
    };
    const std::size_t n_edges = polygon.num_edges();
    std::vector<Entry> entries;
    entries.reserve(nodes_[region].incident_chords.size());
    for (std::size_t chord_index : nodes_[region].incident_chords) {
        const std::size_t ai = arrival_arc(chord_index, region, polygon);
        const Arc& a = arc_sequence_[ai];
        assert(!a.dead && a.region_node == region);
        const auto& ed = polygon.edge(a.first_edge);
        const bool ascends = symbolic_y_less(symbolic_y_of(polygon.vertex(ed.start_idx)),
                                             symbolic_y_of(polygon.vertex(ed.end_idx)));
        const std::size_t trav =
            (a.first_side == LEFT) ? a.first_edge : 2 * n_edges - 1 - a.first_edge;
        entries.push_back({ArcOrderKey{trav, arc_start_symbolic_y(ai, polygon),
                                       (a.first_side == LEFT) == ascends, a.edge_count == 0, ai},
                           chord_index});
    }
    std::sort(entries.begin(), entries.end(),
              [](const Entry& a, const Entry& b) { return arc_order_precedes(a.key, b.key); });
    std::vector<std::size_t> chords;
    chords.reserve(entries.size());
    for (std::size_t i = 0; i < entries.size(); ++i) {
        assert((i == 0 || entries[i - 1].key.idx != entries[i].key.idx) &&
               "[C91 §2.2 tex 96]: each arc of a region ends at exactly one of its chords");
        chords.push_back(entries[i].chord);
    }
    return chords;
}

void Submap::normalize(const Polygon& polygon) {
    assert(is_conformal() && "[C91 §2.4(iv)]: normal form requires a conformal submap");

    compact();

    const std::size_t M = arc_sequence_.size();
    if (M > 0) {
        std::vector<ArcOrderKey> keys = arc_order_keys(*this, polygon);
        std::sort(keys.begin(), keys.end(), arc_order_precedes);

        for (std::size_t i = 0; i + 1 < M; ++i) {
            assert((keys[i].trav != keys[i + 1].trav ||
                    !symbolic_y_equal(keys[i].y, keys[i + 1].y) ||
                    (keys[i].zero && !keys[i + 1].zero)) &&
                   "[C91 §2.4(iii)]: distinct arcs cannot share a ∂C "
                   "start point and length class");
            if (keys[i].trav != keys[i + 1].trav || !symbolic_y_equal(keys[i].y, keys[i + 1].y))
                continue;
            [[maybe_unused]] const std::size_t edge =
                keys[i].trav < polygon.num_edges() ? keys[i].trav
                                                   : 2 * polygon.num_edges() - 1 - keys[i].trav;
            [[maybe_unused]] const std::size_t vertex = polygon.local_index_of_tag(keys[i].y.tag);
            assert(vertex != NONE &&
                   symbolic_y_equal(keys[i].y, symbolic_y_of(polygon.vertex(vertex))) &&
                   (edge == vertex || edge + 1 == vertex) &&
                   "[C91 §2.1 tex 72, §2.4 tex 133]: two arcs start at one ∂C point only at a "
                   "vertex of ∂C, a zero-length arc then its positive neighbour");
        }

        std::vector<std::size_t> arc_remap(M, NONE);
        {
            std::vector<Arc> sorted;
            sorted.reserve(M);
            for (std::size_t p = 0; p < M; ++p) {
                arc_remap[keys[p].idx] = p;
                sorted.push_back(arc_sequence_[keys[p].idx]);
            }
            arc_sequence_ = std::move(sorted);
        }
        auto remap_adjacent_arcs = [&](Chord::AdjArcs& adj) {
            for (std::size_t k = 0; k < adj.count; ++k) {
                assert(adj.arcs[k] != NONE && arc_remap[adj.arcs[k]] != NONE);
                adj.arcs[k] = arc_remap[adj.arcs[k]];
            }
        };
        for (auto& ch : chords_) {
            remap_adjacent_arcs(ch.left_adj);
            remap_adjacent_arcs(ch.right_adj);
        }
        if (start_arc != NONE)
            start_arc = arc_remap[start_arc];
        if (end_arc != NONE)
            end_arc = arc_remap[end_arc];

        left_right_boundary_ = 0;
        for (std::size_t i = 0; i < M; ++i)
            if (arc_sequence_[i].first_side == LEFT)
                left_right_boundary_ = i + 1;
        assert((M == 0 ||
                (start_arc == M - 1 &&
                 end_arc == (left_right_boundary_ == 0 ? M - 1 : left_right_boundary_ - 1))) &&
               "[C91 §2.4 tex 138, 142-144]: the stored start and end arcs are the arcs holding "
               "the two turnarounds of the curve");
    }

    check_invariants(polygon);

    build_tree_decomposition();
}

void Submap::normalize_after_contraction(const Polygon& polygon) {
    assert(is_conformal() && "[C91 §2.4(iv)]: normal form requires a conformal submap");

    compact();

    check_invariants(polygon);

    build_tree_decomposition();

    assert(is_normal_form(polygon) &&
           "[C91 §2.2 tex 94-96, §4.1 tex 339]: each glue keeps the arc that comes first along "
           "the double boundary, so compacting a contracted normal-form submap keeps the "
           "canonical arc order without sorting");
}

bool Submap::is_normal_form(const Polygon& polygon) const {
    if (!compacted_ || tree_decomp_dirty_ || tree_decomp_.empty())
        return false;
    for (const Arc& arc : arc_sequence_)
        if (arc.dead)
            return false;
    const std::vector<ArcOrderKey> keys = arc_order_keys(*this, polygon);
    for (std::size_t i = 0; i + 1 < keys.size(); ++i)
        if (!arc_order_precedes(keys[i], keys[i + 1]))
            return false;
    std::size_t boundary = 0;
    for (std::size_t i = 0; i < arc_sequence_.size(); ++i)
        if (arc_sequence_[i].first_side == LEFT)
            boundary = i + 1;
    if (boundary != left_right_boundary_)
        return false;
    if (start_arc != NONE && arc_sequence_[start_arc].region_node != 0)
        return false;
    for (std::size_t c = 0; c < chords_.size(); ++c)
        if (chords_[c].region[1] != c + 1)
            return false;
    return true;
}

}
