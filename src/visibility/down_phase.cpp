#include "down_phase.h"
#include "../merge/conformality.h"
#include "../merge/granularity.h"
#include "../submap/boundary_geometry.h"
#include "../submap/chord_inventory.h"
#include "naive_visibility.h"
#include "region_oracles.h"

#include <algorithm>
#include <array>
#include <iterator>
#include <bit>
#include <cassert>
#include <memory>
#include <utility>
#include <vector>

namespace chazelle {

namespace {

Subarc whole_arc(const Polygon& curve, const Submap& submap, std::size_t arc) {
    const Arc& a = submap.arc(arc);
    return {a.first_edge,
            a.first_side,
            a.last_edge,
            a.last_side,
            submap.arc_start_symbolic_y(arc, curve),
            submap.arc_end_symbolic_y(arc, curve)};
}

bool contains(const Polygon& curve, const Submap& submap, std::size_t arc,
              const ChordEndpoint& endpoint, bool include_companion = true) {
    const Subarc boundary = whole_arc(curve, submap, arc);
    if (subarc_contains_point(boundary, curve, endpoint.edge_c, endpoint.side, endpoint.y, 0,
                              curve.num_vertices() - 1))
        return true;
    if (!include_companion)
        return false;
    const std::size_t vertex = curve.local_index_of_tag(endpoint.y.tag);
    if (vertex == NONE || !symbolic_y_equal(endpoint.y, symbolic_y_of(curve.vertex(vertex))) ||
        (endpoint.edge_c != vertex && endpoint.edge_c + 1 != vertex))
        return false;
    auto same_companion = [&](std::size_t edge, Side side, const SymbolicY& level) {
        if (!symbolic_y_equal(level, endpoint.y) || (edge != vertex && edge + 1 != vertex))
            return false;
        if (!curve.is_y_extremum(vertex))
            return side == endpoint.side;
        return is_inside_companion(curve, edge, side, vertex) &&
               is_inside_companion(curve, endpoint.edge_c, endpoint.side, vertex);
    };
    return same_companion(boundary.first_edge, boundary.first_side, boundary.first_y) ||
           same_companion(boundary.last_edge, boundary.last_side, boundary.last_y);
}

std::size_t endpoint_owner(const Polygon& curve, const Submap& submap, std::size_t original_arc,
                           const ChordEndpoint& endpoint) {
    const std::size_t region = submap.arc(original_arc).region_node;
    for (bool include_companion : {false, true}) {
        if (contains(curve, submap, original_arc, endpoint, include_companion))
            return original_arc;
        for (std::size_t arc : collect_region_arcs(submap, region))
            if (contains(curve, submap, arc, endpoint, include_companion))
                return arc;
        for (std::size_t chord_index : submap.node(region).incident_chords) {
            const Chord& chord = submap.chord(chord_index);
            for (const Chord::AdjArcs* adjacent : {&chord.left_adj, &chord.right_adj})
                for (std::size_t i = 0; i < adjacent->count; ++i)
                    if (contains(curve, submap, adjacent->arcs[i], endpoint, include_companion))
                        return adjacent->arcs[i];
        }
    }
    assert(false && "[C91 §4.2 tex 377]: extracted endpoints lie on the previous boundary arcs");
    return NONE;
}

bool equal_chord(const PendingChord& first, const PendingChord& second) {
    return symbolic_y_equal(first.y, second.y) && first.left_edge_c == second.left_edge_c &&
           first.left_side == second.left_side && first.right_edge_c == second.right_edge_c &&
           first.right_side == second.right_side && first.is_null_length == second.is_null_length;
}

bool position_precedes(const Polygon& curve, const ChordEndpoint& first,
                       const ChordEndpoint& second) {
    const std::size_t n_edges = curve.num_edges();
    auto position = [&](const ChordEndpoint& endpoint) {
        return endpoint.side == LEFT ? endpoint.edge_c : 2 * n_edges - 1 - endpoint.edge_c;
    };
    const std::size_t a = position(first);
    const std::size_t b = position(second);
    if (a != b)
        return a < b;
    if (symbolic_y_equal(first.y, second.y))
        return false;
    const bool increasing =
        (first.side == LEFT) ==
        point_y_below(curve.vertex(first.edge_c), curve.vertex(first.edge_c + 1));
    return increasing ? symbolic_y_less(first.y, second.y)
                      : symbolic_y_greater(first.y, second.y);
}

constexpr std::size_t MAXIMUM_ARC_EXTRAS = 256;

class RefinementInventory {
public:
    struct PlacedEndpoint {
        std::size_t arc;
        ChordEndpoint endpoint;
    };

    RefinementInventory(const Polygon& curve, const Submap& coarse)
        : curve_(curve), coarse_(coarse), ordered_(coarse.num_arcs()), extras_(coarse.num_arcs()) {}

    std::size_t num_chords() const noexcept { return chords_.size(); }

    std::array<PlacedEndpoint, 2> add(PendingChord chord, std::size_t first_arc,
                                      std::size_t second_arc, bool inherited,
                                      bool along_boundary = false) {
        const PendingChord input = chord;
        canonicalize_chord(chord, curve_);
        assert((!input.is_null_length || input.left_edge_c != input.right_edge_c) &&
               "[C91 §2.1 tex 72]: a null-length chord's ends are the two duplicates at the turn");
        auto relabels = [&](std::size_t canonical_edge, Side canonical_side, std::size_t input_edge,
                            Side input_side) {
            return canonical_side == input_side &&
                   canonical_edge ==
                       (input.is_null_length
                            ? input_edge
                            : canonical_end_edge(curve_, input_edge, input_side, input.y));
        };
        const bool input_swapped =
            !(relabels(chord.left_edge_c, chord.left_side, input.left_edge_c, input.left_side) &&
              relabels(chord.right_edge_c, chord.right_side, input.right_edge_c, input.right_side));
        assert((!input_swapped || (relabels(chord.left_edge_c, chord.left_side, input.right_edge_c,
                                            input.right_side) &&
                                   relabels(chord.right_edge_c, chord.right_side, input.left_edge_c,
                                            input.left_side))) &&
               "[C91 §2.4 tex 133-135]: canonical labels keep or swap the two input ends");
        const std::size_t index = chords_.size();
        assert((!inherited || inherited_chords_ == index) &&
               "[C91 §4.2 tex 377]: the chords of S come first");
        if (inherited)
            ++inherited_chords_;
        chords_.push_back(std::move(chord));
        const PendingChord& stored = chords_.back();
        ChordEndpoint first{stored.left_edge_c, stored.left_side, stored.y, index, true};
        ChordEndpoint second{stored.right_edge_c, stored.right_side, stored.y, index, false};
        if (!inherited) {
            const bool first_matches = contains(curve_, coarse_, first_arc, first);
            const bool second_matches = contains(curve_, coarse_, second_arc, second);
            if (!first_matches && !second_matches && contains(curve_, coarse_, second_arc, first) &&
                contains(curve_, coarse_, first_arc, second))
                std::swap(first_arc, second_arc);
            first_arc = endpoint_owner(curve_, coarse_, first_arc, first);
            second_arc = endpoint_owner(curve_, coarse_, second_arc, second);
        }
        if (!along_boundary) {
            extras_[first_arc].push_back(first);
            extras_[second_arc].push_back(second);
            assert(extras_[first_arc].size() <= MAXIMUM_ARC_EXTRAS &&
                   extras_[second_arc].size() <= MAXIMUM_ARC_EXTRAS &&
                   "[C91 §4.2 tex 369-372]: a region contributes a constant number of chords "
                   "outside the R* merges");
        }
        if (input_swapped)
            return {PlacedEndpoint{second_arc, second}, PlacedEndpoint{first_arc, first}};
        return {PlacedEndpoint{first_arc, first}, PlacedEndpoint{second_arc, second}};
    }

    void append_along_boundary(const PlacedEndpoint& placed) {
        ordered_[placed.arc].push_back(placed.endpoint);
    }

    Submap build() const {
        auto precedes = [&](const auto& a, const auto& b) {
            return chord_endpoint_precedes(curve_, chords_, a, b);
        };
        auto position_less = [&](const auto& a, const auto& b) {
            return position_precedes(curve_, a, b);
        };
        const Arc& start = coarse_.arc(coarse_.start_arc);
        const SymbolicY start_y = coarse_.arc_start_symbolic_y(coarse_.start_arc, curve_);
        auto position = [&](std::size_t edge, Side side) {
            return side == LEFT ? edge : 2 * curve_.num_edges() - 1 - edge;
        };
        const std::size_t start_key = position(start.first_edge, start.first_side);
        auto head = [&](const ChordEndpoint& endpoint) {
            const std::size_t key = position(endpoint.edge_c, endpoint.side);
            if (key != start_key)
                return key < start_key;
            const bool increasing =
                (endpoint.side == LEFT) ==
                point_y_below(curve_.vertex(endpoint.edge_c), curve_.vertex(endpoint.edge_c + 1));
            return increasing ? symbolic_y_less(endpoint.y, start_y)
                              : symbolic_y_greater(endpoint.y, start_y);
        };
        auto traversal_less = [&](const ChordEndpoint& a, const ChordEndpoint& b) {
            return position_less(a, b);
        };
        auto start_arc_traversal_less = [&](const ChordEndpoint& a, const ChordEndpoint& b) {
            const bool a_head = head(a);
            const bool b_head = head(b);
            if (a_head != b_head)
                return b_head;
            return position_less(a, b);
        };
        const std::size_t arc_count = coarse_.num_arcs();
        std::vector<std::vector<ChordEndpoint>> endpoints(arc_count);
        auto merge_arc = [&](std::size_t arc, const auto& less) {
            const std::vector<ChordEndpoint>& along = ordered_[arc];
            assert(std::is_sorted(along.begin(), along.end(), less) &&
                   "[C91 §4.2 tex 369, tex 377]: the R* merges deliver each arc's chord "
                   "endpoints in boundary order");
            std::vector<ChordEndpoint> extras = extras_[arc];
            std::sort(extras.begin(), extras.end(), less);
            endpoints[arc].reserve(along.size() + extras.size());
            std::merge(along.begin(), along.end(), extras.begin(), extras.end(),
                       std::back_inserter(endpoints[arc]), less);
        };
        for (std::size_t arc = 0; arc < arc_count; ++arc) {
            if (arc == coarse_.start_arc)
                merge_arc(arc, start_arc_traversal_less);
            else
                merge_arc(arc, traversal_less);
        }
        std::vector<ChordEndpoint> ordered;
        ordered.reserve(2 * chords_.size());
        auto append = [&](std::size_t arc, bool beginning) {
            for (const auto& endpoint : endpoints[arc])
                if (arc != coarse_.start_arc || head(endpoint) == beginning)
                    ordered.push_back(endpoint);
        };
        if (coarse_.start_arc < arc_count)
            append(coarse_.start_arc, true);
        for (std::size_t arc = 0; arc < arc_count; ++arc)
            append(arc, false);
        assert(ordered.size() == 2 * chords_.size());
        std::vector<bool> duplicate(chords_.size(), false);
        for (std::size_t first = 0; first < ordered.size();) {
            std::size_t last = first + 1;
            while (last < ordered.size() && ordered[last].edge_c == ordered[first].edge_c &&
                   ordered[last].side == ordered[first].side &&
                   symbolic_y_equal(ordered[last].y, ordered[first].y))
                ++last;
            assert(
                last - first <= 128 &&
                "[C91 §4.2 tex 372]: a boundary junction creates only a constant number of incidences");
            std::sort(ordered.begin() + static_cast<std::ptrdiff_t>(first),
                      ordered.begin() + static_cast<std::ptrdiff_t>(last), precedes);
            for (std::size_t i = first; i < last; ++i) {
                const ChordEndpoint& endpoint = ordered[i];
                if (!endpoint.is_left_slot)
                    continue;
                for (std::size_t j = first; j < i; ++j) {
                    const ChordEndpoint& other = ordered[j];
                    if (other.is_left_slot &&
                        equal_chord(chords_[other.pending_idx], chords_[endpoint.pending_idx]))
                        duplicate[std::max(other.pending_idx, endpoint.pending_idx)] = true;
                }
            }
            first = last;
        }
        std::vector<std::size_t> remap(chords_.size(), NONE);
        std::vector<PendingChord> unique;
        unique.reserve(chords_.size());
        for (std::size_t i = 0; i < chords_.size(); ++i) {
            if (duplicate[i])
                continue;
            remap[i] = unique.size();
            unique.push_back(chords_[i]);
        }
        std::size_t retained = 0;
        for (ChordEndpoint endpoint : ordered) {
            if (duplicate[endpoint.pending_idx])
                continue;
            endpoint.pending_idx = remap[endpoint.pending_idx];
            ordered[retained++] = std::move(endpoint);
        }
        ordered.resize(retained);
        assert(inherited_chords_ <= unique.size());
        std::vector<std::size_t> number(unique.size(), NONE);
        std::size_t next_number = 0;
        for (std::size_t i = 0; i < inherited_chords_ && !unique[i].is_null_length; ++i)
            number[i] = next_number++;
        for (std::size_t i = next_number; i < inherited_chords_; ++i)
            assert(unique[i].is_null_length &&
                   "[C91 §2.4 tex 138, §3.3 tex 276]: S is in normal form, so its null-length "
                   "chords come last");
        for (const ChordEndpoint& endpoint : ordered)
            if (!unique[endpoint.pending_idx].is_null_length &&
                number[endpoint.pending_idx] == NONE)
                number[endpoint.pending_idx] = next_number++;
        for (const bool inherited : {true, false})
            for (const ChordEndpoint& endpoint : ordered)
                if (unique[endpoint.pending_idx].is_null_length &&
                    (endpoint.pending_idx < inherited_chords_) == inherited &&
                    number[endpoint.pending_idx] == NONE)
                    number[endpoint.pending_idx] = next_number++;
        assert(next_number == unique.size() &&
               "[C91 §4.2 tex 377]: S* refines S, so S's chords keep their numbers, new chords "
               "follow by first endpoint, and null-length chords come last");
        std::vector<PendingChord> numbered(unique.size());
        for (std::size_t i = 0; i < unique.size(); ++i)
            numbered[number[i]] = std::move(unique[i]);
        unique = std::move(numbered);
        for (ChordEndpoint& endpoint : ordered)
            endpoint.pending_idx = number[endpoint.pending_idx];
        Submap result;
        build_submap_from_ordered_chords(result, curve_, unique, ordered);
        return result;
    }

private:
    const Polygon& curve_;
    const Submap& coarse_;
    std::vector<PendingChord> chords_;
    std::size_t inherited_chords_ = 0;
    std::vector<std::vector<ChordEndpoint>> ordered_;
    std::vector<std::vector<ChordEndpoint>> extras_;
};

void inherit(RefinementInventory& inventory, const Submap& original) {
    for (std::size_t i = 0; i < original.num_chords(); ++i) {
        const Chord& chord = original.chord(i);
        inventory.add({chord.symbolic_y(), chord.left_edge, chord.left_side, chord.right_edge,
                       chord.right_side, chord.is_null_length},
                      chord.left_adj.arcs[0], chord.right_adj.arcs[0], true);
    }
}

void add_region_chords(RefinementInventory& inventory, const std::vector<RegionChord>& chords,
                       std::size_t rank_count) {
    std::vector<std::vector<RefinementInventory::PlacedEndpoint>> along_boundary(rank_count);
    for (const RegionChord& entry : chords) {
        const bool ranked = entry.first_rank != NONE;
        assert(ranked == (entry.second_rank != NONE));
        const auto placed =
            inventory.add(entry.chord, entry.first_arc, entry.second_arc, false, ranked);
        if (!ranked)
            continue;
        along_boundary[entry.first_rank].push_back(placed[0]);
        along_boundary[entry.second_rank].push_back(placed[1]);
    }
    for (const auto& bucket : along_boundary)
        for (const auto& placed : bucket)
            inventory.append_along_boundary(placed);
}

Submap extract_visibility_map(const Polygon& curve, const Submap& augmented) {
    {
        [[maybe_unused]] std::size_t extra = 0;
        for (std::size_t i = 0; i < augmented.num_chords(); ++i) {
            const Chord& chord = augmented.chord(i);
            if (chord.dead || chord.is_null_length)
                continue;
            const std::size_t vertex = curve.local_index_of_tag(chord.y_tag);
            extra += vertex == NONE ||
                     !symbolic_y_equal(chord.symbolic_y(), symbolic_y_of(curve.vertex(vertex))) ||
                     (chord.left_edge != vertex && chord.left_edge + 1 != vertex &&
                      chord.right_edge != vertex && chord.right_edge + 1 != vertex);
        }
        [[maybe_unused]] const std::size_t n = curve.num_edges();
        assert(extra <= 32 * n + 15 && augmented.num_live_chords() <= 35 * (n + 1) &&
               "[C91 §2.1 tex 70-72, Lemma 2.3 tex 126]: the augmented map keeps at most 32n + 15 "
               "chords with no vertex end and at most 35(n + 1) chords in all");
    }
    RefinementInventory inventory(curve, augmented);
    for (std::size_t i = 0; i < augmented.num_chords(); ++i) {
        const Chord& chord = augmented.chord(i);
        const std::size_t vertex = curve.local_index_of_tag(chord.y_tag);
        if (vertex == NONE ||
            !symbolic_y_equal(chord.symbolic_y(), symbolic_y_of(curve.vertex(vertex))))
            continue;
        if (chord.left_edge != vertex && chord.left_edge + 1 != vertex &&
            chord.right_edge != vertex && chord.right_edge + 1 != vertex)
            continue;
        inventory.add({chord.symbolic_y(), chord.left_edge, chord.left_side, chord.right_edge,
                       chord.right_side, chord.is_null_length},
                      chord.left_adj.arcs[0], chord.right_adj.arcs[0], true);
    }
    Submap result = inventory.build();
    result.build_tree_decomposition();
    assert(result.is_conformal() && result.is_semigranular(1) &&
           "[C91 §2.1 tex 70-72]: V(C) contains exactly the original vertex chords");
    return result;
}

std::size_t boundary_rank(const Submap& submap, const Polygon& curve, const Chord& chord,
                          bool left) {
    const Chord::AdjArcs& adjacent = left ? chord.left_adj : chord.right_adj;
    const std::size_t edge = left ? chord.left_edge : chord.right_edge;
    const Side side = left ? chord.left_side : chord.right_side;
    const SymbolicY y = chord.symbolic_y();
    auto at_endpoint = [&](std::size_t arc_edge, Side arc_side, const SymbolicY& arc_y) {
        return arc_side == side &&
               (arc_edge == edge || arc_edge + 1 == edge || arc_edge == edge + 1) &&
               symbolic_y_equal(arc_y, y);
    };
    for (std::size_t k = 0; k < adjacent.count; ++k) {
        const std::size_t index = adjacent.arcs[k];
        const Arc& arc = submap.arc(index);
        if (at_endpoint(arc.last_edge, arc.last_side, submap.arc_end_symbolic_y(index, curve)))
            return arc.wraps_start() ? 0 : index + 1;
    }
    for (std::size_t k = 0; k < adjacent.count; ++k) {
        const std::size_t index = adjacent.arcs[k];
        const Arc& arc = submap.arc(index);
        if (at_endpoint(arc.first_edge, arc.first_side, submap.arc_start_symbolic_y(index, curve)))
            return index;
    }
    assert(false && "[C91 §2.2 tex 96]: every chord endpoint ends or starts an adjacent arc");
    return NONE;
}

}

std::vector<RegionChord> extract_region_chords(const UpPhase& up_phase, const Polygon& curve,
                                               const Submap& submap, std::size_t region,
                                               const RegionBoundary& boundary,
                                               const Polygon& canonical_curve,
                                               const Submap& canonical_submap) {
    std::vector<RegionChord> region_chords;
    for (std::size_t i = 0; i < canonical_submap.num_chords(); ++i) {
        const Chord& chord = canonical_submap.chord(i);
        if (chord.y_tag == boundary.opening_tag)
            continue;
        if (chord.is_null_length) {
            const std::size_t corner = canonical_curve.local_index_of_tag(chord.y_tag);
            assert(corner != NONE && !canonical_curve.is_endpoint(corner) &&
                   "[C91 §2.1 tex 72]: a null chord sits at a turn of R*");
            if (boundary.original_location(corner - 1, chord.left_side).arc == NONE ||
                boundary.original_location(corner, chord.left_side).arc == NONE)
                continue;
        }
        auto locate = [&](std::size_t edge, Side side, std::size_t other_edge, Side other_side) {
            OriginalBoundaryLocation location = boundary.original_location(edge, side);
            if (!location.turn)
                return location;
            [[maybe_unused]] const std::size_t source =
                canonical_curve.local_index_of_tag(chord.y_tag);
            assert((source == edge || source == edge + 1) &&
                   !boundary.original_location(other_edge, other_side).turn &&
                   "[C91 §4.2 tex 377]: a chord meets the turn of an arc around a free end "
                   "only at a copy of that end");
            const Side leaving =
                shooting_direction(other_edge, other_side, canonical_curve) == LEFT ? RIGHT : LEFT;
            location.side =
                shooting_direction(location.edge, LEFT, curve) == leaving ? LEFT : RIGHT;
            location.turn = false;
            return location;
        };
        auto first = locate(chord.left_edge, chord.left_side, chord.right_edge, chord.right_side);
        auto second = locate(chord.right_edge, chord.right_side, chord.left_edge, chord.left_side);
        if (first.arc == NONE || second.arc == NONE)
            continue;
        const SymbolicY level = boundary.original_level(chord.y_tag, up_phase.graded().curve());
        if (!contains(curve, submap, first.arc, {first.edge, first.side, level, 0, true}) ||
            !contains(curve, submap, second.arc, {second.edge, second.side, level, 0, true}))
            continue;
        const std::size_t vertex = curve.local_index_of_tag(level.tag);
        if (chord.is_null_length &&
            !(vertex != NONE && symbolic_y_equal(level, symbolic_y_of(curve.vertex(vertex))) &&
              (first.edge == vertex || first.edge + 1 == vertex)))
            continue;
        auto same_point = [&](std::size_t edge, Side side, std::size_t other_edge,
                              Side other_side) {
            if (side != other_side)
                return false;
            if (edge == other_edge)
                return true;
            return vertex != NONE && symbolic_y_equal(level, symbolic_y_of(curve.vertex(vertex))) &&
                   (edge == vertex || edge + 1 == vertex) &&
                   (other_edge == vertex || other_edge + 1 == vertex);
        };
        bool in_s = false;
        for (const std::size_t index : submap.node(region).incident_chords) {
            const Chord& existing = submap.chord(index);
            if (!symbolic_y_equal(existing.symbolic_y(), level))
                continue;
            in_s =
                in_s ||
                (same_point(first.edge, first.side, existing.left_edge, existing.left_side) &&
                 same_point(second.edge, second.side, existing.right_edge, existing.right_side)) ||
                (same_point(first.edge, first.side, existing.right_edge, existing.right_side) &&
                 same_point(second.edge, second.side, existing.left_edge, existing.left_side));
        }
        if (in_s)
            continue;
        const bool null = vertex != NONE &&
                          symbolic_y_equal(level, symbolic_y_of(curve.vertex(vertex))) &&
                          (first.edge == vertex || first.edge + 1 == vertex) &&
                          (second.edge == vertex || second.edge + 1 == vertex) &&
                          is_inside_companion(curve, first.edge, first.side, vertex) &&
                          is_inside_companion(curve, second.edge, second.side, vertex);
#ifdef CHAZELLE_EXPENSIVE_ASSERTS
        if (!null) {
            const Point from{edge_x_at_y(curve, first.edge, level), level.y, level.tag};
            const RayHit seen = naive_first_contact(
                curve, from, level, shooting_direction(first.edge, first.side, curve), first.edge);
            assert(seen.hit && seen.side == second.side &&
                   canonical_end_edge(curve, seen.edge, seen.side, level) ==
                       canonical_end_edge(curve, second.edge, second.side, level) &&
                   "[C91 §4.2 tex 377]: an exit chord of V(R*) kept for R is a chord of V(C): "
                   "the ray from one end meets C first at the other end");
        }
#endif
        PendingChord extracted{level, first.edge, first.side, second.edge, second.side, null};
        region_chords.push_back({std::move(extracted), first.arc, second.arc,
                                 boundary_rank(canonical_submap, canonical_curve, chord, true),
                                 boundary_rank(canonical_submap, canonical_curve, chord, false)});
    }
    return region_chords;
}

namespace {

Submap refine(const UpPhase& up_phase, const Polygon& curve, const Submap& submap,
              std::size_t grade, std::unique_ptr<RegionBoundaryGeometry>& geometry,
              std::size_t& boundary_count, RestorationWork& restoration_work) {
    const std::size_t next_grade = ceil_beta(grade);
    const std::size_t granularity = UpPhase::grade_granularity(next_grade);
    RefinementInventory inventory(curve, submap);
    inherit(inventory, submap);
    for (std::size_t region = 0; region < submap.num_nodes(); ++region) {
        if (submap.region_weight(region) == 0)
            continue;
        if (!geometry)
            geometry = std::make_unique<RegionBoundaryGeometry>(up_phase, curve);
        const RegionBoundary boundary = geometry->boundary(curve, submap, region);
        auto canonical = canonical_region_boundary(*geometry, boundary, next_grade);
        ++boundary_count;
        {
            std::vector<std::size_t> exit_edges;
            std::size_t offset = 0;
            for (const RegionBoundaryPiece& piece : boundary.pieces) {
                if (piece.first_original_vertex == NONE)
                    for (std::size_t edge = 0; edge < piece.curve.num_edges(); ++edge)
                        if (piece.edge_locations[edge].arc == NONE)
                            exit_edges.push_back(offset + edge);
                offset += piece.curve.num_edges();
            }
            assert(offset == canonical.curve.num_edges() &&
                   "[C91 §4.2 tex 369]: the merged R* is the concatenation of its pieces");
            assert(exit_edges.size() <= 4 &&
                   "[C91 §2.3 tex 114, §4.2 tex 371]: R* adds one edge per exit chord of the "
                   "conformal region R");
            for (std::size_t i = 0; i < canonical.submap.num_chords(); ++i) {
                const Chord& chord = canonical.submap.chord(i);
                if (chord.dead || chord.is_null_length)
                    continue;
                for (const std::size_t edge : {chord.left_edge, chord.right_edge}) {
                    if (std::find(exit_edges.begin(), exit_edges.end(), edge) == exit_edges.end())
                        continue;
                    const auto& e = canonical.curve.edge(edge);
                    if (!symbolic_y_equal(chord.symbolic_y(),
                                          symbolic_y_of(canonical.curve.vertex(e.start_idx))) &&
                        !symbolic_y_equal(chord.symbolic_y(),
                                          symbolic_y_of(canonical.curve.vertex(e.end_idx))))
                        ++restoration_work.connector_interior_ends;
                }
            }
            {
                std::size_t flat = 0;
                for (const std::size_t edge : exit_edges)
                    if (canonical.curve.vertex(edge).y == canonical.curve.vertex(edge + 1).y)
                        ++flat;
                [[maybe_unused]] std::size_t self = 0;
                for (const std::size_t index : submap.node(region).incident_chords) {
                    const Chord& chord = submap.chord(index);
                    if (chord.dead || chord.is_null_length)
                        continue;
                    const std::size_t v = curve.local_index_of_tag(chord.y_tag);
                    if (v != NONE &&
                        symbolic_y_equal(chord.symbolic_y(), symbolic_y_of(curve.vertex(v))) &&
                        (chord.left_edge == v || chord.left_edge + 1 == v) &&
                        (chord.right_edge == v || chord.right_edge + 1 == v))
                        ++self;
                }
                assert(
                    flat == self &&
                    "[C91 §2 tex 47, §4.2 tex 371]: an exit edge of R* is level at every order "
                    "exactly when its chord has both ends at one vertex, where both ends slide "
                    "into R's arcs along the same edge; the symbolic tilt is then the tag order");
                restoration_work.flat_exit_edges += flat;
            }
            std::vector<NullExitPosition> null_exits;
            {
                const Polygon& original = up_phase.graded().curve();
                const std::size_t last = canonical.curve.num_edges() - 1;
                for (const std::size_t index : submap.node(region).incident_chords) {
                    const Chord& chord = submap.chord(index);
                    if (chord.dead || !chord.is_null_length)
                        continue;
                    auto on_null = [&](std::size_t edge) {
                        const OriginalBoundaryLocation at = boundary.original_location(edge, LEFT);
                        return at.arc != NONE && !at.turn && at.side == chord.left_side &&
                               (at.edge == chord.left_edge || at.edge == chord.right_edge);
                    };
                    auto at_null = [&](std::size_t vertex) {
                        return symbolic_y_equal(
                            boundary.original_level(canonical.curve.vertex(vertex).index, original),
                            chord.symbolic_y());
                    };
                    std::size_t found = 0;
                    for (std::size_t w = 1; w <= last; ++w)
                        if (on_null(w - 1) && on_null(w) && at_null(w) &&
                            boundary.original_location(w - 1, LEFT).edge !=
                                boundary.original_location(w, LEFT).edge) {
                            assert(canonical.curve.is_y_extremum(w) &&
                                   is_inside_companion(canonical.curve, w - 1, LEFT, w) &&
                                   is_inside_companion(canonical.curve, w, LEFT, w) &&
                                   "[C91 §2.1 tex 72, §4.2 tex 369-373]: the corner of a null "
                                   "exit chord of R is a turn of R* with R on its inside, so the "
                                   "full V(R*) has its own null chord there");
                            const SymbolicY y = symbolic_y_of(canonical.curve.vertex(w));
                            null_exits.push_back({w - 1, y, w, y});
                            ++found;
                        }
                    if (found == 0 && on_null(last) && on_null(0) && at_null(last + 1) &&
                        at_null(0) &&
                        boundary.original_location(last, LEFT).edge !=
                            boundary.original_location(0, LEFT).edge) {
                        null_exits.push_back({last, symbolic_y_of(canonical.curve.vertex(last + 1)),
                                              0, symbolic_y_of(canonical.curve.vertex(0))});
                        ++restoration_work.null_exits_at_opening;
                        ++found;
                    }
                    assert(found == 1 &&
                           "[C91 §2.1 tex 72, §2.2 tex 96, §4.2 tex 369-371]: a null exit chord of "
                           "R joins two consecutive arcs of R at its vertex, so R* passes that "
                           "vertex once on R's side, at an interior corner or at the removed "
                           "vertex where R* is opened");
                }
            }
            RegionBoundaryOracles oracles(*geometry, boundary, canonical.curve, 0, next_grade);
            restore_conformality(canonical.submap, canonical.curve, oracles, oracles,
                                 RegionBoundaryOracles::piece_count_bound(next_grade),
                                 UpPhaseArcCutter::piece_granularity(next_grade), exit_edges,
                                 &restoration_work, null_exits);
#ifndef NDEBUG
            for (std::size_t i = 0; i < canonical.submap.num_chords(); ++i) {
                const Chord& chord = canonical.submap.chord(i);
                if (chord.dead || chord.is_null_length)
                    continue;
                for (const bool at_left : {true, false}) {
                    const std::size_t edge = at_left ? chord.left_edge : chord.right_edge;
                    [[maybe_unused]] const Side other_side =
                        at_left ? chord.right_side : chord.left_side;
                    if (std::find(exit_edges.begin(), exit_edges.end(), edge) == exit_edges.end())
                        continue;
                    const SymbolicY low = symbolic_y_of(canonical.curve.vertex(edge));
                    const SymbolicY high = symbolic_y_of(canonical.curve.vertex(edge + 1));
                    const SymbolicY level = chord.symbolic_y();
                    if (!(symbolic_y_less(low, level) && symbolic_y_less(level, high)) &&
                        !(symbolic_y_less(high, level) && symbolic_y_less(level, low)))
                        continue;
                    const Polygon& original = up_phase.graded().curve();
                    [[maybe_unused]] const std::size_t source =
                        boundary.original_level(chord.y_tag, original).tag;
                    assert(
                        (source ==
                             boundary.original_level(canonical.curve.vertex(edge).index, original)
                                 .tag ||
                         source ==
                             boundary
                                 .original_level(canonical.curve.vertex(edge + 1).index, original)
                                 .tag) &&
                        "[C91 §4.2 tex 369-371]: a chord of V(R*) ends inside a tilted exit "
                        "edge only from another copy of that edge's own end vertex; no other "
                        "vertex of C lies strictly between the two ends' heights");
                    assert(other_side == RIGHT &&
                           "[C91 §4.2 tex 369-371, tex 377]: such a chord leaves its source on the "
                           "far side of R*, in the strip between the two pushed copies, so it "
                           "never splits an arc of R");
                }
            }
#endif
            canonical.submap.normalize(canonical.curve);
            assert(canonical.submap.is_normal_form(canonical.curve) &&
                   "[C91 §2.4 tex 138, §3.3 tex 276]: the restored map of R* is put back in normal "
                   "form, so its arc table follows the canonical traversal that the tex 377 "
                   "filter ranks chord ends by");
            assert((canonical.submap.num_live_chords() > 0 ||
                    2 * canonical.curve.num_edges() <= granularity) &&
                   "[C91 §2.3 tex 114, §4.2 tex 369, tex 377]: a restored V(R*) is chordless only "
                   "if its one region of 2|R*| >= 4 edge sides fits the next granularity, which "
                   "needs lambda >= 26; the tex 377 filter then reports nothing and R passes into "
                   "S* unchanged");
        }
        const std::vector<RegionChord> region_chords = extract_region_chords(
            up_phase, curve, submap, region, boundary, canonical.curve, canonical.submap);
        {
            auto monotone_self = [](const Polygon& c, const SymbolicY& y, std::size_t left_edge,
                                    Side left_side, std::size_t right_edge, Side right_side) {
                const std::size_t v = c.local_index_of_tag(y.tag);
                return v != NONE && v > 0 && v + 1 < c.num_vertices() && !c.is_y_extremum(v) &&
                       symbolic_y_equal(y, symbolic_y_of(c.vertex(v))) &&
                       (left_edge == v - 1 || left_edge == v) &&
                       (right_edge == v - 1 || right_edge == v) && left_side != right_side;
            };
            for (const std::size_t index : submap.node(region).incident_chords) {
                const Chord& chord = submap.chord(index);
                if (!chord.dead && !chord.is_null_length &&
                    monotone_self(curve, chord.symbolic_y(), chord.left_edge, chord.left_side,
                                  chord.right_edge, chord.right_side))
                    ++restoration_work.self_exit_chords;
            }
            for (std::size_t index = 0; index < canonical.submap.num_chords(); ++index) {
                const Chord& chord = canonical.submap.chord(index);
                if (!chord.dead && !chord.is_null_length &&
                    monotone_self(canonical.curve, chord.symbolic_y(), chord.left_edge,
                                  chord.left_side, chord.right_edge, chord.right_side))
                    ++restoration_work.self_chords_in_rstar_map;
            }
            for (const RegionChord& kept : region_chords)
                if (!kept.chord.is_null_length &&
                    monotone_self(curve, kept.chord.y, kept.chord.left_edge_c, kept.chord.left_side,
                                  kept.chord.right_edge_c, kept.chord.right_side))
                    ++restoration_work.self_chords_kept;
        }
        const std::size_t rank_count = canonical.submap.num_arcs() + 1;
        add_region_chords(inventory, region_chords, rank_count);
    }
    Submap result = inventory.build();
    assert(result.is_conformal() && result.is_semigranular(granularity) &&
           "[C91 §4.2 tex 377]: S* is a semigranular conformal refinement of S");
    enforce_granularity(result, curve, granularity);
    result.normalize_after_contraction(curve);
    assert(result.is_granular(granularity, curve) &&
           "[C91 §3.3 tex 276, §4.2 tex 377]: checking each exit chord directly restores "
           "granularity in linear time");
    return result;
}
}

Submap refine_visibility_submap(const UpPhase& up_phase, const Polygon& curve, const Submap& submap,
                                std::size_t grade, RestorationWork* restoration_work) {
    assert(std::has_single_bit(curve.num_edges()) &&
           curve.table_offset() % curve.num_edges() == 0 &&
           grade < static_cast<std::size_t>(std::bit_width(curve.num_edges())) &&
           "[C91 Lemma 4.2 tex 364]: C is a chain in grade l >= lambda");
    assert(grade >= 2 && submap.is_conformal() &&
           submap.is_granular(UpPhase::grade_granularity(grade), curve) &&
           !submap.tree_decomposition().empty() &&
           "[C91 Lemma 4.2 tex 364]: refinement starts with a normal-form granular submap");
    std::unique_ptr<RegionBoundaryGeometry> geometry;
    std::size_t boundary_count = 0;
    RestorationWork local_work;
    return refine(up_phase, curve, submap, grade, geometry, boundary_count,
                  restoration_work ? *restoration_work : local_work);
}

DownPhaseResult compute_visibility_map(const UpPhase& up_phase, std::size_t grade,
                                       std::size_t chain_index) {
    const Polygon& curve = up_phase.graded().chain(grade, chain_index);
    Submap submap = up_phase.chain_submap(grade, chain_index);
    assert(submap.is_conformal() && submap.is_granular(UpPhase::grade_granularity(grade), curve) &&
           submap.is_normal_form(curve) &&
           "[C91 Lemma 4.2 tex 364, tex 387]: the up phase leaves a normal-form "
           "2^ceil(beta l)-granular conformal submap of the chain");
    std::size_t parameter = grade;
    std::unique_ptr<RegionBoundaryGeometry> geometry;
    DownPhaseResult result;
    RestorationWork restoration_work;
    while (UpPhase::grade_granularity(parameter) > REGION_COMPLETION_GRANULARITY) {
        submap = refine(up_phase, curve, submap, parameter, geometry, result.region_boundaries,
                        restoration_work);
        const std::size_t next = ceil_beta(parameter);
        assert(next < parameter &&
               "[C91 §4.2 tex 379]: the inductive parameter strictly decreases");
        parameter = next;
        ++result.refinement_rounds;
    }
    RegionCompletion completion =
        complete_bounded_regions(curve, submap, UpPhase::grade_granularity(parameter));
    result.completion_work = completion.work;
    result.visibility_map = extract_visibility_map(curve, completion.visibility_map);
    return result;
}

DownPhaseResult compute_visibility_map(const UpPhase& up_phase) {
    return compute_visibility_map(up_phase, up_phase.graded().maximum_grade(), 0);
}

}
