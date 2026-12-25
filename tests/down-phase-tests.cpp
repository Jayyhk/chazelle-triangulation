#include "merge/conformality.h"
#include "merge/granularity.h"
#include "merge/oracle.h"
#include "submap/boundary_geometry.h"
#include "submap/chord_inventory.h"
#include "support/assertions.h"
#include "support/cases.h"
#include "support/random.h"
#include "visibility/down_phase.h"
#include "visibility/naive_visibility.h"
#include "visibility/region_oracles.h"

#include <algorithm>
#include <cassert>
#include <cstdio>
#include <string>
#include <tuple>

using namespace chazelle;

namespace {

using ChordKey = std::tuple<std::size_t, std::size_t, Side, std::size_t, Side, bool>;

std::vector<ChordKey> keys(const Submap& map, const Polygon& curve) {
    std::vector<ChordKey> result;
    for (std::size_t i = 0; i < map.num_chords(); ++i) {
        const Chord& chord = map.chord(i);
        PendingChord value{chord.symbolic_y(), chord.left_edge,  chord.left_side,
                           chord.right_edge,   chord.right_side, chord.is_null_length};
        canonicalize_chord(value, curve);
        result.emplace_back(value.y.tag, value.left_edge_c, value.left_side, value.right_edge_c,
                            value.right_side, value.is_null_length);
    }
    std::sort(result.begin(), result.end());
    return result;
}

void check_map(const Polygon& curve, const Submap& result, bool augmented = false) {
    result.check_invariants(curve);
    assert(result.is_conformal() && result.is_semigranular(1));
    assert(!result.tree_decomposition().empty());
    const auto reference = build_full_visibility_map(curve);
    const auto actual = keys(result, curve);
    const auto expected = keys(reference, curve);
    assert((augmented
                ? std::includes(actual.begin(), actual.end(), expected.begin(), expected.end())
                : actual == expected) &&
           "[C91 Lemma 4.2 tex 364-381]: the down-phase recovers exactly V(C)");
}

void check_visibility(std::vector<Point> vertices) {
    const UpPhase up(std::move(vertices));
    const Polygon& curve = up.graded().curve();
    const auto result = compute_visibility_map(up);
    check_map(curve, result.visibility_map);
}

std::size_t endpoint_rank(const Submap& submap, const Polygon& curve, const Chord& chord,
                          bool left) {
    const Chord::AdjArcs& adjacent = left ? chord.left_adj : chord.right_adj;
    const std::size_t edge = left ? chord.left_edge : chord.right_edge;
    const Side side = left ? chord.left_side : chord.right_side;
    auto at_endpoint = [&](std::size_t arc_edge, Side arc_side, const SymbolicY& arc_y) {
        return arc_side == side &&
               (arc_edge == edge || arc_edge + 1 == edge || arc_edge == edge + 1) &&
               symbolic_y_equal(arc_y, chord.symbolic_y());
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
    assert(false);
    return NONE;
}

void check_completion_numbering(const Polygon& curve, const Submap& stored, const Submap& full) {
    const auto end = [](const Chord& c, bool left) {
        return left ? std::pair{c.left_edge, c.left_side} : std::pair{c.right_edge, c.right_side};
    };
    const auto same_chord = [&](const Chord& a, const Chord& b) {
        return a.y_tag == b.y_tag &&
               ((end(a, true) == end(b, true) && end(a, false) == end(b, false)) ||
                (end(a, true) == end(b, false) && end(a, false) == end(b, true)));
    };
    const auto first_rank = [&](const Chord& chord) {
        return std::min(endpoint_rank(full, curve, chord, true),
                        endpoint_rank(full, curve, chord, false));
    };
    std::size_t stored_real = 0;
    while (stored_real < stored.num_chords() && !stored.chord(stored_real).is_null_length)
        ++stored_real;
    for (std::size_t i = stored_real; i < stored.num_chords(); ++i)
        assert(stored.chord(i).is_null_length &&
               "[C91 §2.4 tex 138, §3.3 tex 276]: the stored map is in normal form, so its "
               "null-length chords come last");
    for (std::size_t i = 0; i < stored_real; ++i)
        assert(same_chord(stored.chord(i), full.chord(i)) &&
               "[C91 §4.2 tex 367]: the base case keeps the numbers of the stored chords");
    std::size_t next = stored_real;
    std::size_t previous = 0;
    for (; next < full.num_chords() && !full.chord(next).is_null_length; ++next) {
        const std::size_t first = first_rank(full.chord(next));
        assert(first >= previous &&
               "[C91 §4.2 tex 367]: the base case numbers new chords by first endpoint, as in S*");
        previous = first;
    }
    const std::size_t stored_null = stored.num_chords() - stored_real;
    assert(next + stored_null <= full.num_chords() &&
           "[C91 §4.2 tex 367]: the stored null-length chords follow the new chords");
    previous = 0;
    for (std::size_t k = 0; k < stored_null; ++k, ++next) {
        const Chord& chord = full.chord(next);
        bool stored_match = false;
        for (std::size_t i = stored_real; i < stored.num_chords(); ++i)
            stored_match = stored_match || same_chord(stored.chord(i), chord);
        const std::size_t first = first_rank(chord);
        assert(chord.is_null_length && stored_match && first >= previous &&
               "[C91 §4.2 tex 367]: the stored null-length chords come next, by first endpoint");
        previous = first;
    }
    previous = 0;
    for (; next < full.num_chords(); ++next) {
        const Chord& chord = full.chord(next);
        const std::size_t first = first_rank(chord);
        assert(chord.is_null_length && first >= previous &&
               "[C91 §4.2 tex 367]: new null-length chords come last, by first endpoint");
        previous = first;
    }
}

std::size_t check_extra_pair_contacts(const Polygon& curve, const Submap& stored,
                                      const Submap& full) {
    auto at_vertex = [&](const Chord& c, std::size_t edge) {
        const std::size_t vertex = curve.local_index_of_tag(c.y_tag);
        return vertex != NONE &&
               symbolic_y_equal(c.symbolic_y(), symbolic_y_of(curve.vertex(vertex))) &&
               (edge == vertex || edge + 1 == vertex);
    };
    auto key = [&](const Chord& c, bool left) {
        const std::size_t edge = left ? c.left_edge : c.right_edge;
        const Side side = left ? c.left_side : c.right_side;
        return std::tuple{canonical_end_edge(curve, edge, side, c.symbolic_y()), side,
                          c.symbolic_y().y, c.y_tag};
    };
    std::size_t shared_cells = 0;
    for (std::size_t pi = 0; pi < stored.num_chords(); ++pi) {
        const Chord& pair = stored.chord(pi);
        if (pair.dead || pair.is_null_length || at_vertex(pair, pair.left_edge) ||
            at_vertex(pair, pair.right_edge))
            continue;
        std::size_t kept = 0;
        std::size_t kept_index = NONE;
        for (std::size_t fi = 0; fi < full.num_chords(); ++fi) {
            const Chord& f = full.chord(fi);
            if (f.dead || f.is_null_length || f.y_tag != pair.y_tag)
                continue;
            if ((key(f, true) == key(pair, true) && key(f, false) == key(pair, false)) ||
                (key(f, true) == key(pair, false) && key(f, false) == key(pair, true))) {
                ++kept;
                kept_index = fi;
            }
        }
        assert(kept == 1 && "[C91 §2.1 tex 72, §4.2 tex 367]: an extra pair of the stored map "
                            "survives completion as one chord");
        for (const bool pair_left : {true, false}) {
            const auto pair_end = key(pair, pair_left);
            for (std::size_t fi = 0; fi < full.num_chords(); ++fi) {
                const Chord& f = full.chord(fi);
                if (f.dead || f.is_null_length || fi == kept_index)
                    continue;
                for (const bool left : {true, false}) {
                    const auto end = key(f, left);
                    if (std::get<0>(end) != std::get<0>(pair_end) ||
                        std::get<1>(end) != std::get<1>(pair_end))
                        continue;
                    assert(end != pair_end &&
                           "[C91 §2.1 tex 72, §4.2 tex 367]: an extra pair and another chord on "
                           "the same edge side have different contacts");
                    if (at_vertex(f, f.left_edge) || at_vertex(f, f.right_edge))
                        ++shared_cells;
                }
            }
        }
    }
    return shared_cells;
}

RestorationWork check_refinement(std::vector<Point> vertices) {
    const UpPhase up(std::move(vertices));
    const Polygon& curve = up.graded().curve();
    assert(up.graded().maximum_grade() >= 6);
    Submap coarse = up.chain_submap(up.graded().maximum_grade(), 0);
    enforce_granularity(coarse, curve, 4);
    coarse.normalize(curve);
    RestorationWork work;
    Submap refined = refine_visibility_submap(up, curve, coarse, 6, &work);
    assert(refined.is_conformal() && refined.is_granular(2, curve));
    auto full = complete_bounded_regions(curve, refined, 2).visibility_map;
    check_completion_numbering(curve, refined, full);
    check_extra_pair_contacts(curve, refined, full);
    full.build_tree_decomposition();
    check_map(curve, full, true);
    return work;
}

std::vector<Point> subdivide_curve(const std::vector<Point>& vertices, std::size_t edge_count) {
    const std::size_t original_edges = vertices.size() - 1;
    assert(edge_count >= original_edges);
    std::vector<Point> subdivided;
    subdivided.reserve(edge_count + 1);
    for (std::size_t edge = 0; edge < original_edges; ++edge) {
        const Point& first = vertices[edge];
        const Point& last = vertices[edge + 1];
        const std::size_t count =
            edge_count / original_edges + (edge < edge_count % original_edges);
        for (std::size_t part = 0; part < count; ++part) {
            const Exact position = Exact{part} / count;
            subdivided.push_back({first.x + position * (last.x - first.x),
                                  first.y + position * (last.y - first.y),
                                  vertices.front().index + subdivided.size()});
        }
    }
    Point last = vertices.back();
    last.index = vertices.front().index + subdivided.size();
    subdivided.push_back(std::move(last));
    return subdivided;
}

void check_infinitesimals() {
    const Exact first = Exact::infinitesimal(3);
    const Exact second = Exact::infinitesimal(2);
    const Exact third = Exact::infinitesimal(1);
    const Exact fourth = Exact::infinitesimal(0);
    assert(first > 0 && first < Exact{1} / Exact{2});
    assert(second < first * first && third < second * second && fourth < third * third);
    assert(1 / first > Exact{std::numeric_limits<std::uint64_t>::max()});
    assert((1 + first) / (1 - first) > 1 && (1 + first) * (1 - first) == 1 - first * first);
    Exact value = (first + second) / (first - second);
    value += value;
    assert(value > 2 && value < 3);
    value /= value;
    assert(value == 1);
    const Exact quotient = (first * second + third) / (first * second);
    assert(quotient > 1 && quotient < 1 + second);
    const Exact finite = (2 + first) / (1 - second);
    assert(finite > 1 && finite < 3 && -finite < -1 && -finite > -3);
    assert(finite * first > 0 && finite * first < 1 && finite / first > 100);
    assert((1 + second) / (1 - first) > 1 + first);
}

void check_boundary_views() {
    const Exact period = 4 / Exact::infinitesimal(3);
    const Polygon west = Polygon::symbolic_curve({{2, 0, 71}, {1, 1, 73}}, -period);
    const Polygon east = Polygon::symbolic_curve({{1, 1, 73}, {3, 0, 75}}, period);
    const Polygon joined(west, east);
    assert(joined.num_edges() == 2 && joined.vertex(1).index == 73);
    assert(&joined.vertex(0) == &west.vertex(0) && &joined.vertex(2) == &east.vertex(1));
    assert(joined.edge_horizontal_delta(0) == -1 - period &&
           joined.edge_horizontal_delta(1) == 2 + period);
    const SymbolicY low{Exact{1} / 4, 79};
    const SymbolicY high{Exact{3} / 4, 81};
    const Exact west_x = edge_x_at_y(joined, 0, low);
    const Exact east_x = edge_x_at_y(joined, 1, high);
    assert(west_x == Exact{7} / 4 - period / 4);
    assert(east_x == Exact{3} / 2 + period / 4);
    const Polygon reversed = joined.reversed();
    assert(edge_x_at_y(reversed, 1, low) == west_x && edge_x_at_y(reversed, 0, high) == east_x);
    assert(reversed.local_index_of_tag(71) == 2 && reversed.local_index_of_tag(75) == 0);
    assert(reversed.subchain(0, 2).edge_horizontal_shift(0) == -period);
    assert(joined.previous_branch_left(1) && !reversed.previous_branch_left(1));
    const Polygon equal_x = Polygon::symbolic_curve({{1, 0, 71}, {1, 1, 73}}, period);
    const SymbolicY below_end{1, 75};
    const SymbolicY above_start{0, 69};
    assert(perturbed_x_offset(equal_x, below_end, 0) == -period &&
           perturbed_x_offset(equal_x, above_start, 0) == period);
    assert(perturbed_x_offset(equal_x.reversed(), below_end, 0) == -period);
    assert(perturbed_hit_forward(equal_x, below_end, LEFT, Exact{0}, 0) &&
           !perturbed_hit_forward(equal_x, below_end, RIGHT, Exact{0}, 0));
}

void check_random_refinements(std::size_t selected) {
    chazelle::test::DeterministicRandomGenerator random(83);
    for (std::size_t sample = 0; sample < 24; ++sample) {
        std::vector<Point> vertices;
        const std::size_t count = 9 + random.next() % 20;
        vertices.reserve(count);
        for (std::size_t i = 0; i < count; ++i)
            vertices.push_back({Exact{i}, Exact{random.next() % 7}, i});
        if (sample != selected)
            continue;
        if (sample % 2 == 0)
            std::reverse(vertices.begin(), vertices.end());
        for (std::size_t i = 0; i < count; ++i) {
            if (sample % 3 == 0) {
                const Exact x = vertices[i].x;
                vertices[i].x = -vertices[i].y;
                vertices[i].y = x;
            }
            vertices[i].index = i + 17;
        }
        check_visibility(std::move(vertices));
    }
}

std::vector<Point> valid_refinement_curve(std::size_t sample) {
    chazelle::test::DeterministicRandomGenerator random(337);
    std::vector<Point> vertices;
    for (std::size_t current = 0; current <= sample; ++current) {
        const std::size_t count = 65 + random.next() % 16;
        vertices.clear();
        vertices.reserve(count);
        for (std::size_t i = 0; i < count; ++i)
            vertices.push_back({Exact{i} / 3, Exact{random.next() % 17} / 5, i});
    }
    if (sample % 2 == 0)
        std::reverse(vertices.begin(), vertices.end());
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        if (sample % 4 == 0) {
            const Exact x = vertices[i].x;
            vertices[i].x = -vertices[i].y;
            vertices[i].y = x;
        } else if (sample % 4 == 1) {
            vertices[i].x = -vertices[i].x;
        } else if (sample % 4 == 2) {
            vertices[i].y = -vertices[i].y;
        }
        vertices[i].index = i + 101;
    }
    return vertices;
}

void check_valid_refinement(std::size_t sample) {
    [[maybe_unused]] const RestorationWork work = check_refinement(valid_refinement_curve(sample));
    if (sample == 347)
        assert(work.null_exit_splits > 0 &&
               "[C91 §2.2 tex 96, §4.2 tex 371-377]: here a region of the restored V(R*) has four "
               "chords and an arc through the vertex of a null exit chord of R that V(R*) does not "
               "keep; counting that null as a chord makes restoration split the region, so S* "
               "stays conformal");
    if (sample != 6)
        return;
    assert(work.null_exit_splits > 0 &&
           "[C91 §2.2 tex 96, §4.2 tex 371-373]: a null exit chord of R that V(R*) does not keep "
           "splits an arc of the restored map, and the conformality count includes it");
    assert(work.null_exits_at_opening > 0 &&
           "[C91 §4.2 tex 369-373]: R* can be opened at the vertex of a null exit chord of R, "
           "which then lies between R*'s two ends");
}

void check_region_chord_extraction() {
    chazelle::test::DeterministicRandomGenerator random(1);
    std::vector<Point> vertices;
    const std::size_t count = 65 + random.next() % 60;
    for (std::size_t i = 0; i < count; ++i)
        vertices.push_back({Exact{i} / 3, Exact{random.next() % 2} / 5, i});
    const UpPhase up(std::move(vertices));
    const Polygon& curve = up.graded().curve();
    Submap coarse = up.chain_submap(up.graded().maximum_grade(), 0);
    enforce_granularity(coarse, curve, 4);
    coarse.normalize(curve);
    RegionBoundaryGeometry geometry(up, curve);
    std::size_t regions = 0;
    std::size_t kept = 0;
    std::size_t dropped_outside = 0;
    std::size_t kept_at_corner = 0;
    for (std::size_t region = 0; region < coarse.num_nodes(); ++region) {
        if (coarse.node(region).dead || coarse.region_weight(region) == 0)
            continue;
        const RegionBoundary boundary = geometry.boundary(curve, coarse, region);
        const auto canonical = canonical_region_boundary(geometry, boundary, 2);
        std::vector<std::size_t> exit_edges;
        std::size_t offset = 0;
        for (const RegionBoundaryPiece& piece : boundary.pieces) {
            if (piece.first_original_vertex == NONE)
                for (std::size_t edge = 0; edge < piece.curve.num_edges(); ++edge)
                    if (piece.edge_locations[edge].arc == NONE)
                        exit_edges.push_back(offset + edge);
            offset += piece.curve.num_edges();
        }
        Submap chordless;
        build_submap_from_chords(chordless, canonical.curve, {});
        chordless.normalize(canonical.curve);
        assert(
            extract_region_chords(up, curve, coarse, region, boundary, canonical.curve, chordless)
                .empty() &&
            "[C91 §4.2 tex 377]: from a chordless V(R*) the filter reports nothing, so R passes "
            "into S* unchanged");
        ++regions;
        const Submap full = build_full_visibility_map(canonical.curve);
        for (std::size_t ci = 0; ci < full.num_chords(); ++ci) {
            const Chord& c = full.chord(ci);
            if (c.dead || c.is_null_length || c.y_tag == boundary.opening_tag)
                continue;
            bool outside = false;
            bool at_corner = false;
            for (const std::size_t edge : {c.left_edge, c.right_edge}) {
                if (std::find(exit_edges.begin(), exit_edges.end(), edge) == exit_edges.end())
                    continue;
                const auto& e = canonical.curve.edge(edge);
                const bool interior =
                    !symbolic_y_equal(c.symbolic_y(),
                                      symbolic_y_of(canonical.curve.vertex(e.start_idx))) &&
                    !symbolic_y_equal(c.symbolic_y(),
                                      symbolic_y_of(canonical.curve.vertex(e.end_idx)));
                outside = outside || interior;
            }
            const std::size_t source = canonical.curve.local_index_of_tag(c.y_tag);
            for (const std::size_t edge : exit_edges)
                at_corner =
                    at_corner || (source != NONE &&
                                  symbolic_y_equal(c.symbolic_y(),
                                                   symbolic_y_of(canonical.curve.vertex(source))) &&
                                  (edge == source || edge + 1 == source));
            Submap single;
            build_submap_from_chords(
                single, canonical.curve,
                {{c.symbolic_y(), c.left_edge, c.left_side, c.right_edge, c.right_side, false}});
            single.normalize(canonical.curve);
            const std::vector<RegionChord> reported =
                extract_region_chords(up, curve, coarse, region, boundary, canonical.curve, single);
            assert(reported.size() <= 1 &&
                   "[C91 §4.2 tex 377]: one chord of V(R*) gives at most one chord of R");
            assert((!outside || reported.empty()) &&
                   "[C91 §4.2 tex 371, tex 377]: a chord of V(R*) with an end strictly inside an "
                   "exit edge ends on an exit chord of R, not on dC, and is not kept");
            if (outside)
                ++dropped_outside;
            else if (!reported.empty()) {
                ++kept;
                if (at_corner)
                    ++kept_at_corner;
            }
        }
    }
    std::printf("  extraction: %zu regions, %zu single chords kept (%zu with an end at a "
                "connector corner), %zu dropped for an end inside an exit edge\n",
                regions, kept, kept_at_corner, dropped_outside);
    assert(regions > 0 && kept > 0 && dropped_outside > 0 &&
           "[C91 §4.2 tex 377]: chords with both ends on R are kept and chords leaving through an "
           "exit edge are dropped");
}

void check_monotone_vertex_free_arm() {
    const std::vector<Point> corners{{10, 3, 0},
                                     {10, -4, 1},
                                     {-10, Exact{-17} / 4, 2},
                                     {-10, Exact{13} / 4, 3},
                                     {-9, Exact{7} / 2, 4},
                                     {-9, -3, 5},
                                     {0, Exact{-7} / 2, 6},
                                     {0, 0, 7},
                                     {0, 10, 8}};
    const UpPhase up(subdivide_curve(corners, 64));
    const Polygon& curve = up.graded().curve();
    std::size_t shared_regions[2] = {0, 0};
    for (const std::size_t granularity : {std::size_t{4}, std::size_t{8}}) {
        Submap coarse = up.chain_submap(up.graded().maximum_grade(), 0);
        enforce_granularity(coarse, curve, granularity);
        coarse.normalize(curve);
        for (std::size_t v = 1; v + 1 < curve.num_vertices(); ++v) {
            if (curve.is_y_extremum(v))
                continue;
            const SymbolicY level = symbolic_y_of(curve.vertex(v));
            std::vector<std::size_t> at_v;
            for (std::size_t ci = 0; ci < coarse.num_chords(); ++ci) {
                const Chord& c = coarse.chord(ci);
                if (!c.dead && !c.is_null_length && symbolic_y_equal(c.symbolic_y(), level))
                    at_v.push_back(ci);
            }
            if (at_v.size() != 2)
                continue;
            const Chord& first = coarse.chord(at_v[0]);
            const Chord& second = coarse.chord(at_v[1]);
            for (const std::size_t r : first.region)
                if (r == second.region[0] || r == second.region[1])
                    ++shared_regions[granularity == 4 ? 0 : 1];
        }
    }
    std::printf("  regions holding both chords of one monotone vertex in the polygon: %zu in the "
                "4-granular map, %zu in the 8-granular map\n",
                shared_regions[0], shared_regions[1]);
    const std::size_t polygon_self_chords_kept =
        check_refinement(subdivide_curve(corners, 64)).self_chords_kept;

    chazelle::test::DeterministicRandomGenerator random(5);
    const std::size_t count = 65 + random.next() % 60;
    const std::size_t height = 2 + random.next() % 30;
    std::vector<Point> vertices;
    for (std::size_t i = 0; i < count; ++i)
        vertices.push_back({Exact{i} / 3, Exact{random.next() % height} / 5, i});
    const UpPhase random_up(vertices);
    const Polygon& random_curve = random_up.graded().curve();
    Submap coarse = random_up.chain_submap(random_up.graded().maximum_grade(), 0);
    enforce_granularity(coarse, random_curve, 4);
    coarse.normalize(random_curve);
    std::size_t found = 0;
    for (std::size_t v = 1; v + 1 < random_curve.num_vertices(); ++v) {
        if (random_curve.is_y_extremum(v))
            continue;
        const SymbolicY level = symbolic_y_of(random_curve.vertex(v));
        std::vector<std::size_t> at_v;
        for (std::size_t ci = 0; ci < coarse.num_chords(); ++ci) {
            const Chord& c = coarse.chord(ci);
            if (!c.dead && !c.is_null_length && symbolic_y_equal(c.symbolic_y(), level))
                at_v.push_back(ci);
        }
        if (at_v.size() != 2)
            continue;
        std::size_t shared = NONE;
        for (const std::size_t r : coarse.chord(at_v[0]).region)
            if (r == coarse.chord(at_v[1]).region[0] || r == coarse.chord(at_v[1]).region[1])
                shared = r;
        if (shared == NONE)
            continue;
        [[maybe_unused]] bool copy_seen[2] = {false, false};
        for (std::size_t a = 0; a < coarse.num_arcs(); ++a) {
            const Arc& arc = coarse.arc(a);
            if (arc.region_node != shared)
                continue;
            if ((arc.first_edge == v - 1 || arc.first_edge == v) &&
                symbolic_y_equal(coarse.arc_start_symbolic_y(a, random_curve), level))
                copy_seen[arc.first_side == LEFT ? 0 : 1] = true;
            if ((arc.last_edge == v - 1 || arc.last_edge == v) &&
                symbolic_y_equal(coarse.arc_end_symbolic_y(a, random_curve), level))
                copy_seen[arc.last_side == LEFT ? 0 : 1] = true;
        }
        assert(copy_seen[0] && copy_seen[1] &&
               "[C91 §2.2 tex 106]: a region bounded by both chords of a monotone vertex visits "
               "the vertex twice, once on each copy");
        ++found;
    }
    assert(found > 0 && "[C91 §2.2 tex 106, §4.2 tex 369]: the 4-granular map holds a region "
                        "bounded by both chords of a monotone vertex, so refine builds R* on it");
    const std::size_t random_self_chords_kept =
        check_refinement(std::move(vertices)).self_chords_kept;
    std::printf("  self chords of a monotone vertex kept for a region: %zu in the polygon, %zu in "
                "the random curve\n",
                polygon_self_chords_kept, random_self_chords_kept);
    assert(polygon_self_chords_kept + random_self_chords_kept > 0 &&
           "[C91 §2.1 tex 60, tex 72, §4.2 tex 377]: a chord from one companion of a monotone "
           "vertex through infinity to the other companion is kept for its region");
}

void check_connector_interior_end() {
    chazelle::test::DeterministicRandomGenerator random(1);
    std::vector<Point> vertices;
    for (std::size_t sample = 0; sample <= 4; ++sample) {
        const std::size_t count = 65 + random.next() % 60;
        vertices.clear();
        for (std::size_t i = 0; i < count; ++i)
            vertices.push_back({Exact{i} / 3, Exact{random.next() % 2} / 5, i});
    }
    const UpPhase up(std::move(vertices));
    const Polygon& curve = up.graded().curve();
    Submap coarse = up.chain_submap(up.graded().maximum_grade(), 0);
    enforce_granularity(coarse, curve, 4);
    coarse.normalize(curve);
    RestorationWork work;
    Submap refined = refine_visibility_submap(up, curve, coarse, 6, &work);
    assert(refined.is_conformal() && refined.is_granular(2, curve));
    assert(work.connector_interior_ends > 0 &&
           "[C91 §4.2 tex 371-373]: a chord of V(R*) ends strictly inside an exit edge of R*, "
           "whose two ends carry non-consecutive tags");
    auto full = complete_bounded_regions(curve, refined, 2).visibility_map;
    check_completion_numbering(curve, refined, full);
    std::printf("  extra pair ends sharing an edge side with a vertex chord: %zu\n",
                check_extra_pair_contacts(curve, refined, full));
    full.build_tree_decomposition();
    check_map(curve, full, true);
}

int orientation(const Exact& ax, const Exact& ay, const Exact& bx, const Exact& by, const Exact& cx,
                const Exact& cy) {
    const Exact value = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
    return value > 0.0 ? 1 : (value < 0.0 ? -1 : 0);
}

void check_refinement_free_end_cap() {
    std::vector<Point> corners{{0, 0, 0}, {12, 0, 1}, {12, 12, 2}, {0, 12, 3},
                               {0, 2, 4}, {10, 2, 5}, {10, 10, 6}, {2, 10, 7},
                               {2, 4, 8}, {8, 4, 9},  {8, 8, 10},  {4, 8, 11}};
    std::reverse(corners.begin(), corners.end());
    for (std::size_t i = 0; i < corners.size(); ++i) {
        const Exact x = corners[i].x;
        corners[i].x = -corners[i].y;
        corners[i].y = x;
        corners[i].index = i;
    }
    check_refinement(subdivide_curve(corners, 64));
}

void check_region_boundary_wrapping_exit() {
    const std::vector<Point> zigzag{{0, 0, 0}, {1, 2, 1},  {2, 1, 2}, {3, 3, 3}, {4, 0, 4},
                                    {5, 2, 5}, {6, -1, 6}, {7, 3, 7}, {8, 0, 8}};
    const UpPhase up(subdivide_curve(zigzag, 64));
    const Polygon& curve = up.graded().curve();
    Submap coarse = up.chain_submap(up.graded().maximum_grade(), 0);
    enforce_granularity(coarse, curve, 4);
    coarse.normalize(curve);
    RegionBoundaryGeometry geometry(up, curve);
    const Exact period = 4 / Exact::infinitesimal(3);
    std::size_t regions = 0;
    std::size_t total = 0;
    for (std::size_t region = 0; region < coarse.num_nodes(); ++region) {
        if (coarse.node(region).dead || coarse.region_weight(region) == 0)
            continue;
        const RegionBoundary boundary = geometry.boundary(curve, coarse, region);
        std::size_t wrapping = 0;
        for (const RegionBoundaryPiece& piece : boundary.pieces) {
            if (piece.curve.num_edges() != 1 || piece.curve.edge_horizontal_shift(0) == 0)
                continue;
            ++wrapping;
            const Exact shift = piece.curve.edge_horizontal_shift(0);
            const Exact delta = piece.curve.edge_horizontal_delta(0);
            assert((shift == period || shift == -period) && (delta < 0.0) == (shift < 0.0) &&
                   (delta < 0.0 ? -delta : delta) > period / 2 &&
                   "[C91 §2 tex 59, §4.2 tex 371]: a wrapping exit chord becomes an edge of R* "
                   "that goes once around through infinity");
            bool exit_wraps = false;
            for (const std::size_t index : coarse.node(region).incident_chords) {
                const Chord& chord = coarse.chord(index);
                exit_wraps = exit_wraps ||
                             (symbolic_y_equal(chord.symbolic_y(), piece.vertex_levels[0]) &&
                              !chord.is_null_length && chord_runs_through_infinity(curve, chord));
            }
            assert(exit_wraps && "[C91 §4.2 tex 370]: the wrapping R* edge comes from an exit "
                                 "chord of R that runs through infinity");
        }
        std::size_t wrapping_exits = 0;
        for (const std::size_t index : coarse.node(region).incident_chords) {
            const Chord& chord = coarse.chord(index);
            wrapping_exits +=
                !chord.dead && !chord.is_null_length && chord_runs_through_infinity(curve, chord);
        }
        assert(wrapping == wrapping_exits &&
               "[C91 §4.2 tex 370-371]: each exit chord of R through infinity gives one wrapping "
               "edge of R*");
        if (wrapping == 0)
            continue;
        assert(simple_open_curve(boundary.curve) &&
               "[C91 §4.2 tex 369]: R* stays simple with edges through infinity");
        ++regions;
        total += wrapping;
    }
    assert(regions > 0 && total > regions &&
           "fixture: regions of the zigzag have wrapping exit chords, some region more than one");
}

void check_region_boundary_tip_exit() {
    struct Case {
        std::vector<Point> corners;
        bool reverse;
        bool rotate;
        bool ascending;
    };
    const std::vector<Point> flat{{0, 0, 0}, {1, 0, 1},  {3, 0, 2},  {4, 0, 3}, {7, 0, 4},
                                  {8, 0, 5}, {10, 0, 6}, {11, 0, 7}, {14, 0, 8}};
    const std::vector<Point> zigzag{{0, 0, 0}, {1, 2, 1},  {2, 1, 2}, {3, 3, 3}, {4, 0, 4},
                                    {5, 2, 5}, {6, -1, 6}, {7, 3, 7}, {8, 0, 8}};
    for (const Case& test : {Case{flat, false, false, false}, Case{flat, true, false, false},
                             Case{zigzag, false, true, true}}) {
        std::vector<Point> corners = test.corners;
        if (test.reverse)
            std::reverse(corners.begin(), corners.end());
        for (std::size_t i = 0; i < corners.size(); ++i) {
            if (test.rotate) {
                const Exact x = corners[i].x;
                corners[i].x = -corners[i].y;
                corners[i].y = x;
            }
            corners[i].index = i;
        }
        const UpPhase up(subdivide_curve(corners, 64));
        const Polygon& curve = up.graded().curve();
        Submap coarse = up.chain_submap(up.graded().maximum_grade(), 0);
        enforce_granularity(coarse, curve, 16);
        coarse.normalize(curve);
        const std::size_t region = 0;
        RegionBoundaryGeometry geometry(up, curve);
        const RegionBoundary boundary = geometry.boundary(curve, coarse, region);
        const Exact period = 4 / Exact::infinitesimal(3);
        std::size_t wrapping = 0;
        for (const RegionBoundaryPiece& piece : boundary.pieces) {
            if (piece.curve.num_edges() != 1 || piece.curve.edge_horizontal_shift(0) == 0)
                continue;
            ++wrapping;
            const Exact shift = piece.curve.edge_horizontal_shift(0);
            const Exact delta = piece.curve.edge_horizontal_delta(0);
            assert((delta < 0.0) == (shift < 0.0) && (delta < 0.0 ? -delta : delta) < period &&
                   (delta < 0.0 ? -delta : delta) > period / 2 &&
                   "[C91 §2 tex 59, §4.2 tex 371]: an exit chord from one face of an edge to the "
                   "other runs once around through infinity in the direction its first face looks");
            std::size_t same_edge_exits = 0;
            for (const std::size_t index : coarse.node(region).incident_chords) {
                const Chord& chord = coarse.chord(index);
                const std::size_t vertex = curve.local_index_of_tag(chord.y_tag);
                auto at_vertex = [&](std::size_t edge) {
                    return edge == vertex || edge + 1 == vertex;
                };
                if (!symbolic_y_equal(chord.symbolic_y(), piece.vertex_levels[0]) ||
                    chord.is_null_length || vertex == NONE || !at_vertex(chord.left_edge) ||
                    !at_vertex(chord.right_edge) || chord.left_side == chord.right_side ||
                    !chord_runs_through_infinity(curve, chord))
                    continue;
                ++same_edge_exits;
                const bool ascending =
                    point_y_below(curve.vertex(chord.left_edge), curve.vertex(chord.left_edge + 1));
                assert(ascending == test.ascending && (shift > 0.0) == !ascending &&
                       "[C91 §2 tex 59, §4.2 tex 371]: around a free end the exit runs right "
                       "from a descending edge and left from an ascending one");
            }
            assert(same_edge_exits == 1 &&
                   "[C91 §2.2 tex 96, §2.4 tex 133-135]: the exit chord joins the two faces of one "
                   "vertex around the free end");
        }
        assert(wrapping == 1 && simple_open_curve(boundary.curve) &&
               "[C91 §4.2 tex 369]: R* over a free end stays simple with an edge through infinity");
    }
}

void check_region_boundary_extremum_outer_copy() {
    for (const bool mirror : {false, true}) {
        std::vector<Point> corners{{1, 1, 0}, {0, 0, 1}, {0, 2, 2}, {3, 2, 3}, {3, -1, 4}};
        if (mirror)
            for (Point& corner : corners)
                corner.x = -corner.x;
        const UpPhase up(corners);
        const Polygon& curve = up.graded().curve();
        assert(curve.num_vertices() == 5 && curve.is_y_extremum(1));
        const Submap full = build_full_visibility_map(curve);
        std::vector<PendingChord> kept;
        for (std::size_t i = 0; i < full.num_chords(); ++i) {
            const Chord& chord = full.chord(i);
            if (chord.y_tag == 1 && !chord.is_null_length &&
                !chord_runs_through_infinity(curve, chord))
                kept.push_back({chord.symbolic_y(), chord.left_edge, chord.left_side,
                                chord.right_edge, chord.right_side, false});
        }
        assert(kept.size() == 1);
        Submap submap;
        build_submap_from_chords(submap, curve, kept);
        submap.normalize(curve);
        RegionBoundaryGeometry geometry(up, curve);
        for (std::size_t region = 0; region < submap.num_nodes(); ++region) {
            if (submap.node(region).dead)
                continue;
            const RegionBoundary boundary = geometry.boundary(curve, submap, region);
            assert(simple_open_curve(boundary.curve) &&
                   "[C91 §4.2 tex 369]: R* is the boundary of R minus a vertex");
        }
    }
}

void check_region_boundary_extremum_loop_chord() {
    for (const bool legs : {false, true}) {
        const UpPhase up(
            std::vector<Point>{{-4, -4, 0}, {-2, -2, 1}, {0, 0, 2}, {2, -2, 3}, {4, -4, 4}});
        const Polygon& curve = up.graded().curve();
        assert(curve.num_vertices() == 5 && curve.is_y_extremum(2));
        const Submap full = build_full_visibility_map(curve);
        std::vector<PendingChord> kept;
        for (std::size_t i = 0; i < full.num_chords(); ++i) {
            const Chord& chord = full.chord(i);
            if (chord.is_null_length || !chord_runs_through_infinity(curve, chord))
                continue;
            if (chord.y_tag == 2 || (legs && (chord.y_tag == 1 || chord.y_tag == 3)))
                kept.push_back({chord.symbolic_y(), chord.left_edge, chord.left_side,
                                chord.right_edge, chord.right_side, false});
        }
        assert(kept.size() == (legs ? 3u : 1u));
        Submap submap;
        build_submap_from_chords(submap, curve, kept);
        submap.normalize(curve);
        RegionBoundaryGeometry geometry(up, curve);
        std::size_t built = 0;
        for (std::size_t region = 0; region < submap.num_nodes(); ++region) {
            if (submap.node(region).dead)
                continue;
            bool has_length = false;
            for (const std::size_t arc : collect_region_arcs(submap, region))
                has_length = has_length || submap.arc(arc).edge_count > 0;
            if (!has_length)
                continue;
            const RegionBoundary boundary = geometry.boundary(curve, submap, region);
            assert(simple_open_curve(boundary.curve) &&
                   "[C91 §4.2 tex 369]: R* is the boundary of R minus a vertex");
            ++built;
        }
        assert(built == (legs ? 3u : 1u));
    }
}

void check_region_boundary_mixed_exits() {
    const UpPhase up(
        std::vector<Point>{{-4, -4, 0}, {-2, -2, 1}, {0, 0, 2}, {2, -2, 3}, {4, -4, 4}});
    const Polygon& curve = up.graded().curve();
    assert(curve.num_vertices() == 5 && curve.is_endpoint(0) && !curve.is_y_extremum(1));
    const Submap full = build_full_visibility_map(curve);
    for (const std::vector<std::size_t>& tags :
         {std::vector<std::size_t>{1}, std::vector<std::size_t>{0},
          std::vector<std::size_t>{0, 1}}) {
        std::vector<PendingChord> kept;
        std::size_t straight = 0;
        std::size_t wrapping = 0;
        for (std::size_t i = 0; i < full.num_chords(); ++i) {
            const Chord& chord = full.chord(i);
            if (chord.is_null_length ||
                std::find(tags.begin(), tags.end(), chord.y_tag) == tags.end())
                continue;
            (chord_runs_through_infinity(curve, chord) ? wrapping : straight)++;
            kept.push_back({chord.symbolic_y(), chord.left_edge, chord.left_side, chord.right_edge,
                            chord.right_side, false});
        }
        assert(straight == tags.size() && wrapping == tags.size() &&
               "each kept vertex leaves one straight and one wrapping chord, one per face");
        Submap submap;
        build_submap_from_chords(submap, curve, kept);
        submap.normalize(curve);
        RegionBoundaryGeometry geometry(up, curve);
        std::size_t built = 0;
        for (std::size_t region = 0; region < submap.num_nodes(); ++region) {
            if (submap.node(region).dead)
                continue;
            const RegionBoundary boundary = geometry.boundary(curve, submap, region);
            assert(simple_open_curve(boundary.curve) &&
                   "[C91 §4.2 tex 369]: R* is the boundary of R minus a vertex");
            ++built;
        }
        assert(built == kept.size() + 1);
    }
}

std::size_t fixture_vertex(const Polygon& curve, const Exact& x, const Exact& y) {
    for (std::size_t i = 0; i < curve.num_vertices(); ++i)
        if (curve.vertex(i).x == x && curve.vertex(i).y == y)
            return i;
    assert(false && "the fixture vertex is a vertex of the curve");
    return NONE;
}

void check_pushed_vertex(const UpPhase& up, std::size_t vertex, const Exact& offset_x,
                         const Exact& offset_y) {
    const Polygon& curve = up.graded().curve();
    RegionBoundaryGeometry geometry(up, curve);
    const Point& original = curve.vertex(vertex);
    const Exact width = Exact::infinitesimal(1);
    for (const Side side : {LEFT, RIGHT}) {
        const Exact sign = side == LEFT ? 1 : -1;
        const std::size_t tag = 2 * vertex + static_cast<std::size_t>(side);
        const Point& pushed = geometry.canonical_chain(0, vertex, side, false).curve.vertex(0);
        assert(pushed.index == tag && pushed.x == original.x + sign * offset_x * width &&
               pushed.y == original.y - Exact{original.index} * Exact::infinitesimal(3) +
                               sign * offset_y * width -
                               Exact{tag} * Exact::infinitesimal(0) * Exact::infinitesimal(0) &&
               "[C91 §4.2 tex 369]: each copy of a vertex of C is pushed off C by the L1 miter "
               "offset, to the left for the left copy and to the right for the right copy");
    }
}

std::size_t check_level_boundaries(const UpPhase& up, std::size_t vertex) {
    const Polygon& curve = up.graded().curve();
    const Submap full = build_full_visibility_map(curve);
    std::vector<PendingChord> kept;
    for (std::size_t i = 0; i < full.num_chords(); ++i) {
        const Chord& chord = full.chord(i);
        if (chord.y_tag != curve.vertex(vertex).index || chord.is_null_length)
            continue;
        kept.push_back({chord.symbolic_y(), chord.left_edge, chord.left_side, chord.right_edge,
                        chord.right_side, false});
    }
    assert(!kept.empty() && "the fixture vertex leaves a chord at its own height");
    Submap submap;
    build_submap_from_chords(submap, curve, kept);
    submap.normalize(curve);
    RegionBoundaryGeometry geometry(up, curve);
    std::size_t built = 0;
    for (std::size_t region = 0; region < submap.num_nodes(); ++region) {
        if (submap.node(region).dead)
            continue;
        bool has_length = false;
        for (const std::size_t arc : collect_region_arcs(submap, region))
            has_length = has_length || submap.arc(arc).edge_count > 0;
        if (!has_length)
            continue;
        const RegionBoundary boundary = geometry.boundary(curve, submap, region);
        assert(simple_open_curve(boundary.curve) &&
               "[C91 §4.2 tex 369]: R* is the boundary of R minus a vertex, a simple curve, "
               "even where the pushed copies of C meet at a sharp corner");
        ++built;
    }
    assert(built == kept.size() + 1);
    return kept.size();
}

std::vector<Point> indexed(std::vector<Point> corners) {
    for (std::size_t i = 0; i < corners.size(); ++i)
        corners[i].index = i;
    return corners;
}

void check_region_boundary_spike() {
    const std::vector<Point> corners = indexed(
        {{-8, -12, 0}, {-6, 4, 0}, {-1, -10, 0}, {0, 0, 0}, {1, -10, 0}, {6, 4, 0}, {8, -12, 0}});
    const UpPhase up(subdivide_curve(corners, 64));
    const Polygon& curve = up.graded().curve();
    const std::size_t apex = fixture_vertex(curve, 0, 0);
    assert(curve.is_y_extremum(apex));
    check_pushed_vertex(up, apex, 0, 11);
    const Submap full = build_full_visibility_map(curve);
    std::size_t outer = 0;
    for (std::size_t i = 0; i < full.num_chords(); ++i) {
        const Chord& chord = full.chord(i);
        if (chord.y_tag != curve.vertex(apex).index || chord.is_null_length)
            continue;
        for (const bool left : {true, false}) {
            const std::size_t edge = left ? chord.left_edge : chord.right_edge;
            const Side side = left ? chord.left_side : chord.right_side;
            if (edge + 1 != apex && edge != apex)
                continue;
            assert(!is_inside_companion(curve, edge, side, apex) &&
                   "[C91 §2.1 tex 72]: both rays from a height extremum leave into the reflex "
                   "side, so no chord of nonnull length ends on the sharp convex side");
            ++outer;
        }
    }
    assert(outer == 2 && check_level_boundaries(up, apex) == 2);
    check_refinement(subdivide_curve(corners, 64));
}

void check_region_boundary_straight_corner() {
    const std::vector<Point> corners =
        indexed({{0, 0, 0}, {24, 10, 0}, {30, 0, 0}, {36, 10, 0}, {42, 0, 0}});
    const UpPhase up(subdivide_curve(corners, 64));
    const Polygon& curve = up.graded().curve();
    const std::size_t straight = fixture_vertex(curve, 12, 5);
    assert(!curve.is_y_extremum(straight));
    const Exact offset_y = Exact{204} / Exact{169};
    assert(offset_y > 1 && "a shallow straight vertex is pushed farther than one width in y");
    check_pushed_vertex(up, straight, Exact{-85} / Exact{169}, offset_y);
    assert(check_level_boundaries(up, straight) == 2);
    check_refinement(subdivide_curve(corners, 64));
}

void check_region_boundary_monotone_corner() {
    const std::vector<Point> corners =
        indexed({{0, 0, 0}, {4, 2, 0}, {6, 8, 0}, {12, 0, 0}, {14, 9, 0}});
    const UpPhase up(subdivide_curve(corners, 64));
    const Polygon& curve = up.graded().curve();
    const std::size_t corner = fixture_vertex(curve, 4, 2);
    assert(!curve.is_y_extremum(corner));
    check_pushed_vertex(up, corner, -1, 1);
    assert(check_level_boundaries(up, corner) == 2);
    [[maybe_unused]] const RestorationWork work = check_refinement(subdivide_curve(corners, 64));
    std::printf("  self chords of a monotone vertex: %zu exit chords of R, %zu in V(R*); level "
                "exit edges of R* %zu\n",
                work.self_exit_chords, work.self_chords_in_rstar_map, work.flat_exit_edges);
    assert(
        work.flat_exit_edges > 0 &&
        "[C91 §2 tex 47, §4.2 tex 371]: a self exit chord gives an exit edge of R* that is level "
        "at every order, tilted only by the tag order");
    assert(work.self_exit_chords > 0 && work.self_chords_in_rstar_map > 0 &&
           "[C91 §2.1 tex 60, tex 72, §4.2 tex 371]: an exit chord of R can be the self chord of a "
           "monotone vertex, whose two companions see each other through infinity, and V(R*) "
           "holds such chords too");
}

void check_region_boundary_hit_ends() {
    const std::vector<Point> corners =
        indexed({{-6, 0, 0}, {-4, 8, 0}, {-1, 1, 0}, {1, 3, 0}, {4, 8, 0}, {6, 0, 0}});
    const UpPhase up(subdivide_curve(corners, 64));
    const Polygon& curve = up.graded().curve();
    const std::size_t source = fixture_vertex(curve, 1, 3);
    assert(!curve.is_y_extremum(source));
    const Submap full = build_full_visibility_map(curve);
    std::size_t shot_left = 0;
    std::size_t shot_right = 0;
    for (std::size_t i = 0; i < full.num_chords(); ++i) {
        const Chord& chord = full.chord(i);
        if (chord.y_tag != curve.vertex(source).index || chord.is_null_length)
            continue;
        assert(!chord_runs_through_infinity(curve, chord) &&
               "the fixture's chords at the source height stay between the pockets");
        const bool source_left = chord.left_edge + 1 == source || chord.left_edge == source;
        const bool source_right = chord.right_edge + 1 == source || chord.right_edge == source;
        assert(source_left != source_right);
        (source_left ? shot_right : shot_left)++;
    }
    assert(shot_left == 1 && shot_right == 1 &&
           "the source vertex shoots one chord to each side, ending mid-edge at the hit end");
    assert(check_level_boundaries(up, source) == 2);
    check_refinement(subdivide_curve(corners, 64));
}

void check_augmented_cut() {
    const std::vector<Point> spiral{{0, 0, 0}, {12, 0, 1}, {12, 12, 2}, {0, 12, 3},
                                    {0, 2, 4}, {10, 2, 5}, {10, 10, 6}, {2, 10, 7},
                                    {2, 4, 8}, {8, 4, 9},  {8, 8, 10},  {4, 8, 11}};
    const UpPhase up(subdivide_curve(spiral, 64));
    const Polygon& curve = up.graded().curve();
    Submap coarse = up.chain_submap(up.graded().maximum_grade(), 0);
    enforce_granularity(coarse, curve, 4);
    coarse.normalize(curve);
    const Submap refined = refine_visibility_submap(up, curve, coarse, 6);
    const Submap augmented = complete_bounded_regions(curve, refined, 2).visibility_map;
    auto has_vertex_end = [&](const Chord& chord) {
        const std::size_t vertex = curve.local_index_of_tag(chord.y_tag);
        if (vertex == NONE ||
            !symbolic_y_equal(chord.symbolic_y(), symbolic_y_of(curve.vertex(vertex))))
            return false;
        for (const std::size_t edge : {chord.left_edge, chord.right_edge})
            if (edge == vertex || edge + 1 == vertex)
                return true;
        return false;
    };
    Submap kept = augmented;
    std::size_t without = 0;
    for (std::size_t i = 0; i < kept.num_chords(); ++i)
        if (!kept.chord(i).dead && !has_vertex_end(kept.chord(i))) {
            kept.chord(i).dead = true;
            ++without;
        }
    std::vector<ChordKey> live_keys;
    for (std::size_t i = 0; i < kept.num_chords(); ++i)
        if (!kept.chord(i).dead) {
            const Chord& chord = kept.chord(i);
            PendingChord value{chord.symbolic_y(), chord.left_edge,  chord.left_side,
                               chord.right_edge,   chord.right_side, chord.is_null_length};
            canonicalize_chord(value, curve);
            live_keys.emplace_back(value.y.tag, value.left_edge_c, value.left_side,
                                   value.right_edge_c, value.right_side, value.is_null_length);
        }
    std::sort(live_keys.begin(), live_keys.end());
    const auto expected = keys(build_full_visibility_map(curve), curve);
    assert(without > 0 &&
           "[C91 §4.2 tex 377]: the augmented map keeps chords with no vertex end until "
           "extraction");
    assert(live_keys == expected &&
           "[C91 §2.1 tex 72, §4.2 tex 377]: keeping exactly the chords at a vertex's level with "
           "an end edge at that vertex gives V(C)");
    const auto extracted = compute_visibility_map(up).visibility_map;
    for (std::size_t i = 0; i < extracted.num_chords(); ++i)
        assert((extracted.chord(i).dead || has_vertex_end(extracted.chord(i))) &&
               "[C91 Theorem 4.3 tex 390]: extraction leaves no chord without a vertex end");
    assert(keys(extracted, curve) == expected);
}

void check_base_numbering(const Polygon& curve, std::size_t expected_nulls) {
    const Submap map = build_full_visibility_map(curve);
    std::vector<PendingChord> chords;
    for (std::size_t i = 0; i < map.num_chords(); ++i) {
        const Chord& chord = map.chord(i);
        assert(!chord.dead);
        PendingChord value{chord.symbolic_y(), chord.left_edge,  chord.left_side,
                           chord.right_edge,   chord.right_side, chord.is_null_length};
        canonicalize_chord(value, curve);
        chords.push_back(value);
    }
    [[maybe_unused]] auto first_end = [&](std::size_t i) {
        const ChordEndpoint left{chords[i].left_edge_c, chords[i].left_side, chords[i].y, i, true};
        const ChordEndpoint right{chords[i].right_edge_c, chords[i].right_side, chords[i].y, i,
                                  false};
        return chord_endpoint_precedes(curve, chords, right, left) ? right : left;
    };
    std::size_t nulls = 0;
    for (std::size_t i = 0; i < chords.size(); ++i) {
        nulls += chords[i].is_null_length;
        if (i == 0)
            continue;
        assert((!chords[i - 1].is_null_length || chords[i].is_null_length) &&
               "[C91 §2.4 tex 138]: zero-length chords are numbered last, as a "
               "group");
        assert((chords[i - 1].is_null_length != chords[i].is_null_length ||
                chord_endpoint_precedes(curve, chords, first_end(i - 1), first_end(i))) &&
               "[C91 §2.4 tex 138]: inside each group chords are numbered by the first endpoint "
               "met along the canonical traversal");
    }
    assert(nulls == expected_nulls && chords.size() > nulls &&
           "[C91 §2.1 tex 72]: each peak and valley carries a zero-length chord");
}

void check_full_map_numbering() {
    check_base_numbering(Polygon({{0, 0, 0}, {1, 2, 1}, {2, 0, 2}, {3, 1, 3}}), 2);
    const Polygon tied({{0, 0, 0}, {1, 2, 1}, {3, 0, 2}});
    assert(point_y_below(tied.vertex(2), tied.vertex(0)) &&
           "[C91 tex 47]: y' = y - eps * tag, so at equal raw y the larger tag is lower");
    check_base_numbering(tied, 1);
}

void check_region_boundary_opposite_vertex_copies() {
    const std::vector<Point> spiral{{0, 0, 0}, {12, 0, 1}, {12, 12, 2}, {0, 12, 3},
                                    {0, 2, 4}, {10, 2, 5}, {10, 10, 6}, {2, 10, 7},
                                    {2, 4, 8}, {8, 4, 9},  {8, 8, 10},  {4, 8, 11}};
    struct Case {
        std::vector<Point> vertices;
        std::size_t granularity;
        bool vertical_edge;
    };
    std::vector<Point> corners = spiral;
    for (std::size_t i = 0; i < corners.size(); ++i) {
        const Exact x = corners[i].x;
        corners[i].x = -corners[i].y;
        corners[i].y = x;
    }
    std::vector<Case> fixtures{Case{subdivide_curve(corners, 64), 8, true}};
    chazelle::test::DeterministicRandomGenerator random(7);
    for (std::size_t sample = 0; sample < 40; ++sample) {
        const std::size_t count = 65 + random.next() % 60;
        const std::size_t height = 2 + random.next() % 30;
        std::vector<Point> sampled;
        for (std::size_t i = 0; i < count; ++i)
            sampled.push_back({Exact{i} / 3, Exact{random.next() % height} / 5, i});
        fixtures.push_back(Case{std::move(sampled), 4, false});
    }
    std::size_t found[2] = {0, 0};
    for (const Case& fixture : fixtures) {
        const UpPhase up(fixture.vertices);
        const Polygon& curve = up.graded().curve();
        Submap coarse = up.chain_submap(up.graded().maximum_grade(), 0);
        enforce_granularity(coarse, curve, fixture.granularity);
        coarse.normalize(curve);
        std::size_t v = NONE;
        std::size_t region = NONE;
        [[maybe_unused]] std::size_t sides[2] = {0, 0};
        for (std::size_t u = 1; u + 1 < curve.num_vertices() && v == NONE; ++u) {
            if (curve.is_y_extremum(u) ||
                (curve.vertex(u).x == curve.vertex(u - 1).x) != fixture.vertical_edge)
                continue;
            const SymbolicY at = symbolic_y_of(curve.vertex(u));
            for (std::size_t r = 0; r < coarse.num_nodes() && v == NONE; ++r) {
                if (coarse.node(r).dead)
                    continue;
                std::size_t count[2] = {0, 0};
                std::size_t chord_at[2] = {NONE, NONE};
                for (const std::size_t index : coarse.node(r).incident_chords) {
                    const Chord& chord = coarse.chord(index);
                    if (chord.dead || chord.is_null_length ||
                        !symbolic_y_equal(chord.symbolic_y(), at))
                        continue;
                    for (const auto& [end_edge, end_side] :
                         {std::pair{chord.left_edge, chord.left_side},
                          std::pair{chord.right_edge, chord.right_side}})
                        if (end_edge == (end_side == LEFT ? u - 1 : u)) {
                            ++count[static_cast<std::size_t>(end_side)];
                            chord_at[static_cast<std::size_t>(end_side)] = index;
                        }
                }
                if (count[0] > 0 && count[1] > 0 && chord_at[0] != chord_at[1]) {
                    v = u;
                    region = r;
                    sides[0] = count[0];
                    sides[1] = count[1];
                }
            }
        }
        if (v == NONE)
            continue;
        ++found[fixture.vertical_edge ? 1 : 0];
        const SymbolicY level = symbolic_y_of(curve.vertex(v));
        const std::size_t edge = v - 1;
        assert(region != NONE && sides[0] == 1 && sides[1] == 1 &&
               "[C91 §4.2 tex 369, §2.4 tex 133-135]: two exit chords of R end at the two copies "
               "of one vertex, one from each side, each labelled by its arriving cell");

        auto primary = [](const Point& p) {
            return Point{p.x, p.y - Exact{p.index} * Exact::infinitesimal(3), p.index};
        };
        const Point tail = primary(curve.vertex(edge));
        const Point head = primary(curve.vertex(v));
        RegionBoundaryGeometry geometry(up, curve);
        const RegionBoundary boundary = geometry.boundary(curve, coarse, region);
        std::vector<Point> ends;
        for (const RegionBoundaryPiece& piece : boundary.pieces) {
            if (piece.first_original_vertex != NONE || piece.edge_locations.size() != 1 ||
                piece.edge_locations[0].arc != NONE ||
                !symbolic_y_equal(piece.vertex_levels[0], level))
                continue;
            const Point& a = piece.curve.vertex(0);
            const Point& b = piece.curve.vertex(1);
            auto distance = [&](const Point& p) {
                const Exact dx = p.x - head.x;
                const Exact dy = p.y - head.y;
                return (dx < 0.0 ? -dx : dx) + (dy < 0.0 ? -dy : dy);
            };
            ends.push_back(distance(a) < distance(b) ? a : b);
        }
        assert(ends.size() == 2 && "[C91 §4.2 tex 369]: both exit chords become edges of R*");
        assert(ends[0].y == ends[1].y &&
               orientation(tail.x, tail.y, head.x, head.y, ends[0].x, ends[0].y) *
                       orientation(tail.x, tail.y, head.x, head.y, ends[1].x, ends[1].y) ==
                   -1 &&
               "[C91 §4.2 tex 369]: the two chord ends sit at one height on the two pushed "
               "copies of the shared edge, separated by its line");
        assert(simple_open_curve(boundary.curve) &&
               "[C91 §4.2 tex 369]: R* is simple where two pushed exit chords meet the two "
               "copies of one vertex");
    }
    std::printf("  two exit chords at the two copies of one vertex: %zu with a vertical edge, %zu "
                "without in 40 random curves\n",
                found[1], found[0]);
    assert(found[0] > 0 && found[1] > 0 &&
           "fixture: two exit chords of one region end at the two copies of one vertex, with and "
           "without a vertical incident edge");
}

void check_region_boundary_opening() {
    const std::vector<Point> spiral{{0, 0, 0}, {12, 0, 1}, {12, 12, 2}, {0, 12, 3},
                                    {0, 2, 4}, {10, 2, 5}, {10, 10, 6}, {2, 10, 7},
                                    {2, 4, 8}, {8, 4, 9},  {8, 8, 10},  {4, 8, 11}};
    const std::vector<Point> zigzag{{0, 0, 0}, {1, 2, 1},  {2, 1, 2}, {3, 3, 3}, {4, 0, 4},
                                    {5, 2, 5}, {6, -1, 6}, {7, 3, 7}, {8, 0, 8}};
    std::vector<std::vector<Point>> curves{subdivide_curve(spiral, 64),
                                           subdivide_curve(zigzag, 64)};
    for (std::size_t sample = 0; sample < 8; ++sample)
        curves.push_back(valid_refinement_curve(sample));
    std::size_t child_real_first = 0, child_null_first = 0, root_real_first = 0,
                root_null_first_many = 0, root_null_first_single = 0;
    for (const std::vector<Point>& vertices : curves)
        for (const std::size_t granularity : {std::size_t{4}, std::size_t{8}}) {
            const UpPhase up(vertices);
            const Polygon& curve = up.graded().curve();
            Submap coarse = up.chain_submap(up.graded().maximum_grade(), 0);
            enforce_granularity(coarse, curve, granularity);
            coarse.normalize(curve);
            RegionBoundaryGeometry geometry(up, curve);
            for (std::size_t region = 0; region < coarse.num_nodes(); ++region) {
                if (coarse.node(region).dead || coarse.node(region).incident_chords.empty() ||
                    coarse.region_weight(region) == 0)
                    continue;
                RegionArcs arcs = collect_region_arcs(coarse, region);
                std::size_t first_arc = arcs.arcs[0];
                for (std::size_t k = 1; k < arcs.count; ++k)
                    first_arc = std::min(first_arc, arcs.arcs[k]);
                const RegionBoundary boundary = geometry.boundary(curve, coarse, region);
                const RegionBoundaryPiece& opening = boundary.pieces.front();
                const std::size_t opening_arc =
                    opening.original_arc != NONE
                        ? opening.original_arc
                        : (opening.edge_locations.empty() ? NONE : opening.edge_locations[0].arc);
                assert(opening_arc == first_arc &&
                       "[C91 §4.2 tex 369]: R* opens at the start of the region's arc that "
                       "starts earliest in boundary order, the same rule for every region");

                const Chord* first_chord = nullptr;
                std::size_t first_rank = NONE, real = 0;
                for (std::size_t index : coarse.node(region).incident_chords) {
                    const Chord& chord = coarse.chord(index);
                    real += chord.is_null_length ? 0 : 1;
                    const std::size_t rank = std::min(endpoint_rank(coarse, curve, chord, true),
                                                      endpoint_rank(coarse, curve, chord, false));
                    if (rank < first_rank) {
                        first_rank = rank;
                        first_chord = &chord;
                    }
                }
                const bool root = first_arc == 0;
                if (!root && !first_chord->is_null_length)
                    ++child_real_first;
                if (!root && first_chord->is_null_length)
                    ++child_null_first;
                if (root && !first_chord->is_null_length)
                    ++root_real_first;
                if (root && first_chord->is_null_length)
                    ++(real == 1 ? root_null_first_single : root_null_first_many);
            }
        }
    std::printf("  region-boundary-opening: child/real-first %zu, child/null-first %zu, "
                "root/real-first %zu, root/null-first many %zu, root/null-first single %zu\n",
                child_real_first, child_null_first, root_real_first, root_null_first_many,
                root_null_first_single);
    std::fflush(stdout);
    assert(child_real_first > 0 && child_null_first > 0 && root_real_first > 0 &&
           "fixture: the family reaches regions away from C's start with a real and with a null "
           "first chord, and the region at C's start");
}

void check_region_boundary_unexempted_piece_conformance() {
    const UpPhase up(valid_refinement_curve(3));
    const Polygon& curve = up.graded().curve();
    assert(up.graded().maximum_grade() == 7 && curve.num_vertices() == 129);
    const std::size_t parameter = 26;
    const std::size_t grade = ceil_beta(parameter);
    const std::size_t coarse_granularity = UpPhase::grade_granularity(parameter);
    const std::size_t gamma = UpPhase::grade_granularity(grade);
    const std::size_t h = UpPhaseArcCutter::piece_granularity(grade);
    assert(grade == 6 && ceil_beta(30) == 6 && coarse_granularity == 64 && gamma == 4 && h == 2 &&
           "[C91 §4.2 tex 364/369, §4.1 tex 346]: lambda = 26 refines a 64-granular map by "
           "gamma = 4 merges whose oracle pieces have h = 2");

    Submap coarse = up.chain_submap(7, 0);
    enforce_granularity(coarse, curve, coarse_granularity);
    coarse.normalize(curve);
    assert(coarse.is_conformal() && coarse.is_granular(coarse_granularity, curve));
    RegionBoundaryGeometry geometry(up, curve);
    auto stored_chain = [&](const ArcPiece& piece, std::size_t chain_grade) {
        const CanonicalBoundaryChain* found = nullptr;
        for (const Side side : {LEFT, RIGHT})
            for (const bool reversed : {false, true})
                for (std::size_t index = 0; index < (curve.num_edges() >> chain_grade); ++index) {
                    const CanonicalBoundaryChain& chain =
                        geometry.canonical_chain(chain_grade, index, side, reversed);
                    if (&chain.curve == piece.curve)
                        found = &chain;
                }
        return found;
    };
    std::size_t configurations = 0;
    for (std::size_t region = 0; region < coarse.num_nodes(); ++region) {
        if (coarse.node(region).dead)
            continue;
        bool refined = false;
        for (std::size_t arc : collect_region_arcs(coarse, region))
            refined = refined || coarse.arc(arc).edge_count > gamma;
        if (!refined)
            continue;
        const RegionBoundary boundary = geometry.boundary(curve, coarse, region);
        if (boundary.pieces.size() < 2)
            continue;
        const auto canonical = canonical_region_boundary(geometry, boundary, grade);
        assert(canonical.submap.is_conformal() &&
               canonical.submap.is_granular(gamma, canonical.curve) &&
               "[C91 §4.2 tex 369]: the R* merges complete under the tex 170(3) cutter contract");
        const Polygon first(boundary.pieces[0].curve, boundary.pieces[1].curve);
        const RegionBoundaryOracles oracles(geometry, boundary, first, 0, grade);
        for (std::size_t e = 3; e < first.num_edges(); ++e) {
            const SymbolicY low = symbolic_y_of(first.vertex(e));
            const SymbolicY high = symbolic_y_of(first.vertex(e + 1));
            std::size_t start = NONE;
            for (std::size_t w = 0; w < boundary.curve.num_vertices() && start == NONE; ++w) {
                const SymbolicY y = symbolic_y_of(boundary.curve.vertex(w));
                if (!symbolic_y_equal(y, low) && !symbolic_y_equal(y, high) &&
                    ((symbolic_y_leq(low, y) && symbolic_y_leq(y, high)) ||
                     (symbolic_y_leq(high, y) && symbolic_y_leq(y, low))))
                    start = w;
            }
            if (start == NONE)
                continue;
            const Subarc target{e,
                                RIGHT,
                                e - 3,
                                RIGHT,
                                symbolic_y_of(boundary.curve.vertex(start)),
                                symbolic_y_of(first.vertex(e - 3))};
            const std::vector<ArcPiece> pieces = oracles.cut(NONE, target);
            assert_cut_postconditions(first, target, pieces.data(), pieces.size(),
                                      RegionBoundaryOracles::piece_count_bound(grade), h);
            if (pieces.size() != 3 || !pieces[0].is_boundary_piece || pieces[1].is_boundary_piece ||
                pieces[2].is_boundary_piece || pieces[1].curve->num_edges() != 1 ||
                pieces[2].curve->num_edges() != 2)
                continue;
            [[maybe_unused]] const ArcPiece& partial = pieces[0];
            const ArcPiece& single_edge = pieces[1];
            const ArcPiece& two_edges = pieces[2];
            assert(partial.subarc.first_edge == e && partial.subarc.last_edge == e &&
                   partial.subarc.first_side == RIGHT &&
                   "[C91 §3.0(ii) tex 170]: alpha' starts strictly inside an edge, which is its "
                   "boundary piece");
            assert(single_edge.subarc.first_edge == e - 1 &&
                   single_edge.subarc.last_edge == e - 1 &&
                   single_edge.curve->vertex(0).index == first.vertex(e - 1).index &&
                   single_edge.curve->vertex(1).index == first.vertex(e).index &&
                   two_edges.subarc.first_edge == e - 2 && two_edges.subarc.last_edge == e - 3);
            assert(first.vertex(e - 1).index != first.vertex(e - 3).index &&
                   first.vertex(e).index != first.vertex(e - 3).index &&
                   "[C91 §3.0(ii)(3) tex 170]: the single-edge piece is not attached to an "
                   "endpoint of alpha'");
            const CanonicalBoundaryChain* chain_one = stored_chain(single_edge, 0);
            [[maybe_unused]] const CanonicalBoundaryChain* chain_two = stored_chain(two_edges, 1);
            assert(chain_one && chain_two && single_edge.submap == &chain_one->submap &&
                   two_edges.submap == &chain_two->submap &&
                   "[C91 §4.1 tex 343-346, §4.2 tex 372]: the cutter hands out the stored "
                   "canonical maps");
            const Submap& single = chain_one->submap;
            const Polygon& single_curve = chain_one->curve;
            for (std::size_t chord = 0; chord < single.num_chords(); ++chord) {
                [[maybe_unused]] const Chord& c = single.chord(chord);
                assert(chord_runs_through_infinity(single_curve, c) &&
                       std::min(single.node(c.region[0]).degree(),
                                single.node(c.region[1]).degree()) < 3 &&
                       single.simulated_contraction_weight(chord, single_curve) == 2 &&
                       "[C91 tex 121]: each chord of a canonical single-edge map contracts to "
                       "weight 2");
            }
            assert(single.is_granular(1, single_curve) && !single.is_granular(2, single_curve) &&
                   single.is_semigranular(2) &&
                   "[C91 tex 121/123]: the canonical single-edge map is 1-granular, not "
                   "2-granular");
            assert(chain_two->submap.is_granular(2, chain_two->curve) &&
                   !chain_two->submap.is_semigranular(1) &&
                   "[C91 tex 123/327]: the canonical grade-1 map is 2-granular and not "
                   "1-semigranular");
            for (std::size_t candidate = 1; candidate <= gamma; ++candidate)
                assert(!(single.is_granular(candidate, single_curve) &&
                         chain_two->submap.is_granular(candidate, chain_two->curve)) &&
                       "[C91 tex 121/123, tex 170 vs tex 343-346]: no single h makes both stored "
                       "canonical maps h-granular, so the maps tex 346 supplies cannot all meet "
                       "tex 170's literal h(γ)-granularity");
            for (const ArcPiece& piece : pieces) {
                if (piece.is_boundary_piece)
                    continue;
                assert(piece.submap->is_conformal() && piece.submap->is_semigranular(h) &&
                       !piece.submap->tree_decomposition().empty() &&
                       "[C91 §3.0(ii)(3) tex 170 read per tex 346, §3.2 tex 246]: every "
                       "non-exempt piece carries a normal-form conformal submap of granularity "
                       "at most h(γ)");
            }
            ++configurations;
        }
    }
    std::printf("  cuts with a boundary piece, a single-edge piece and a two-edge piece: %zu\n",
                configurations);
    assert(configurations > 0 &&
           "fixture: lambda = 26 on valid_refinement_curve(3) has a cut of alpha' into a boundary "
           "piece, a stored single-edge map and a stored grade-1 map");
}

void check_exhaustive_small_curves(std::size_t count) {
    std::size_t cases = 1;
    for (std::size_t i = 0; i < count; ++i)
        cases *= 3;
    for (std::size_t sample = 0; sample < cases; ++sample) {
        std::vector<Point> vertices;
        std::size_t heights = sample;
        for (std::size_t i = 0; i < count; ++i) {
            vertices.push_back({Exact{i}, Exact{heights % 3}, i});
            heights /= 3;
        }
        check_visibility(std::move(vertices));
    }
}

void check_refinement_grade_contract() {
    const UpPhase up({{0, 0, 0}, {1, 1, 1}, {2, 0, 2}, {3, 1, 3}, {4, 0, 4}});
    const Polygon& curve = up.graded().curve();
    Submap coarse = up.chain_submap(2, 0);
    enforce_granularity(coarse, curve, 8);
    coarse.normalize(curve);
    chazelle::test::require_assertion_abort(
        [&] { (void)refine_visibility_submap(up, curve, coarse, 11); });
}

void check_exact_height_perturbation() {
    std::vector<Point> vertices;
    vertices.reserve(65);
    for (std::size_t i = 0; i < 65; ++i)
        vertices.push_back({Exact{i} / 3, Exact{(13 * i) % 17} / 5, i + 101});
    const UpPhase up(std::move(vertices));
    const Polygon& curve = up.graded().curve();
    vertices.clear();
    const Exact epsilon = Exact{1} / (Exact{1000000} * curve.num_vertices() * curve.num_vertices());
    for (std::size_t i = 0; i < curve.num_vertices(); ++i) {
        Point point = curve.vertex(i);
        point.y -= Exact{point.index} * epsilon;
        vertices.push_back(std::move(point));
    }
    const UpPhase perturbed(std::move(vertices));
    const Polygon& perturbed_curve = perturbed.graded().curve();
    for (std::size_t first = 0; first < curve.num_vertices(); ++first)
        for (std::size_t second = 0; second < curve.num_vertices(); ++second)
            assert(point_y_below(curve.vertex(first), curve.vertex(second)) ==
                   (perturbed_curve.vertex(first).y < perturbed_curve.vertex(second).y));
    const auto original = compute_visibility_map(up);
    const auto explicit_perturbation = compute_visibility_map(perturbed);
    check_map(curve, original.visibility_map);
    check_map(perturbed_curve, explicit_perturbation.visibility_map);
    assert(keys(original.visibility_map, curve) ==
               keys(explicit_perturbation.visibility_map, perturbed_curve) &&
           "[C91 §2 tex 47]: exact height perturbation agrees with the symbolic visibility map");
}

void check_tree(std::size_t count, std::size_t shape) {
    Submap map;
    for (std::size_t i = 0; i < count; ++i) {
        map.add_node();
        Arc arc;
        arc.region_node = i;
        arc.edge_count = 1;
        map.add_arc(arc);
    }
    std::vector<std::size_t> available{0};
    chazelle::test::DeterministicRandomGenerator random(47);
    for (std::size_t i = 1; i < count; ++i) {
        const std::size_t candidate = random.next() % available.size();
        const std::size_t parent = shape == 0   ? i - 1
                                   : shape == 1 ? (i - 1) / 3
                                                : available[candidate];
        Chord chord;
        chord.y_tag = i;
        chord.region[0] = i % 2 == 0 ? parent : i;
        chord.region[1] = i % 2 == 0 ? i : parent;
        chord.left_adj = {{chord.region[0]}, 1};
        chord.right_adj = {{chord.region[1]}, 1};
        map.add_chord(chord);
        if (shape == 2) {
            if (map.node(parent).degree() == 4) {
                available[candidate] = available.back();
                available.pop_back();
            }
            available.push_back(i);
        }
    }
    map.build_tree_decomposition();
    const auto& tree = map.tree_decomposition();
    assert(tree.size() == 2 * count - 1);
    std::vector<std::size_t> first(tree.size());
    std::vector<std::size_t> last(tree.size());
    std::vector<std::size_t> leaves(count, NONE);
    std::size_t clock = 0;
    auto visit = [&](auto&& self, std::size_t node) -> std::size_t {
        first[node] = clock++;
        const auto& current = tree.node(node);
        std::size_t chords = 0;
        if (current.is_leaf()) {
            assert(leaves[current.region_idx] == NONE);
            leaves[current.region_idx] = node;
        } else {
            assert(tree.node(current.left_child).parent == node &&
                   tree.node(current.right_child).parent == node);
            const std::size_t left = self(self, current.left_child);
            const std::size_t right = self(self, current.right_child);
            chords = left + right + 1;
            const std::size_t bound = chords - (chords + 3) / 4;
            assert(left <= bound && right <= bound);
        }
        last[node] = clock;
        return chords;
    };
    assert(visit(visit, tree.root()) == count - 1);
    for (std::size_t i = 0; i < tree.size(); ++i) {
        const auto& node = tree.node(i);
        if (node.is_leaf())
            continue;
        const auto& chord = map.chord(node.chord_idx);
        for (std::size_t side = 0; side < 2; ++side) {
            const std::size_t child = side == 0 ? node.left_child : node.right_child;
            const std::size_t leaf = leaves[chord.region[side]];
            assert(first[child] <= first[leaf] && first[leaf] < last[child]);
        }
    }
}

void check_large_grade() {
    std::vector<Point> vertices;
    vertices.reserve(2049);
    for (std::size_t i = 0; i < 2049; ++i)
        vertices.push_back({0, Exact{i}, i + 23});
    std::puts("Preparing grade-11 up-phase");
    const UpPhase up(std::move(vertices));
    std::puts("Refining grade-11 submap");
    const auto result = compute_visibility_map(up);
    std::puts("Checking grade-11 result");
    assert(result.refinement_rounds == 1 && result.region_boundaries > 0);
    check_map(up.graded().curve(), result.visibility_map);
}

void check_nonroot_chains() {
    std::vector<Point> vertices;
    vertices.reserve(17);
    for (std::size_t i = 0; i < 17; ++i)
        vertices.push_back({Exact{i}, Exact{(13 * i) % 7}, i + 41});
    const UpPhase up(std::move(vertices));
    for (std::size_t grade = 0; grade < up.graded().maximum_grade(); ++grade)
        for (std::size_t index = 0; index < up.graded().num_chains(grade); ++index) {
            const auto result = compute_visibility_map(up, grade, index);
            check_map(up.graded().chain(grade, index), result.visibility_map);
        }
    vertices.clear();
    for (std::size_t i = 0; i < 129; ++i)
        vertices.push_back({Exact{i}, Exact{(13 * i) % 7}, i + 41});
    const UpPhase larger_up(std::move(vertices));
    const Polygon& curve = larger_up.graded().chain(6, 1);
    Submap coarse = larger_up.chain_submap(6, 1);
    enforce_granularity(coarse, curve, 4);
    coarse.normalize(curve);
    Submap refined = refine_visibility_submap(larger_up, curve, coarse, 6);
    assert(refined.is_conformal() && refined.is_granular(2, curve));
    auto full = complete_bounded_regions(curve, refined, 2).visibility_map;
    check_completion_numbering(curve, refined, full);
    full.build_tree_decomposition();
    check_map(curve, full, true);
}

}

std::vector<Point> transformed_fixture(std::vector<Point> vertices, std::size_t rotation,
                                       bool reverse) {
    if (reverse)
        std::reverse(vertices.begin(), vertices.end());
    for (std::size_t i = 0; i < vertices.size(); ++i) {
        for (std::size_t turn = 0; turn < rotation; ++turn) {
            const Exact x = vertices[i].x;
            vertices[i].x = -vertices[i].y;
            vertices[i].y = x;
        }
        vertices[i].index = i + 31;
    }
    return vertices;
}

int main(int argc, char** argv) {
    const std::vector<std::vector<Point>> fixtures{
        {{0, 0, 0},
         {1, 2, 1},
         {2, 1, 2},
         {3, 3, 3},
         {4, 0, 4},
         {5, 2, 5},
         {6, -1, 6},
         {7, 3, 7},
         {8, 0, 8}},
        {{0, 0, 0},
         {1, 0, 1},
         {3, 0, 2},
         {4, 0, 3},
         {7, 0, 4},
         {8, 0, 5},
         {10, 0, 6},
         {11, 0, 7},
         {14, 0, 8}},
        {{0, 0, 0},
         {12, 0, 1},
         {12, 12, 2},
         {0, 12, 3},
         {0, 2, 4},
         {10, 2, 5},
         {10, 10, 6},
         {2, 10, 7},
         {2, 4, 8},
         {8, 4, 9},
         {8, 8, 10},
         {4, 8, 11}},
    };
    std::vector<chazelle::test::TestCase> cases{{"infinitesimals", check_infinitesimals},
                                                {"boundary-views", check_boundary_views}};
    for (std::size_t count : {std::size_t{1}, std::size_t{2}, std::size_t{5}, std::size_t{31},
                              std::size_t{2049}, std::size_t{32769}})
        for (std::size_t shape = 0; shape < 3; ++shape)
            cases.push_back({"tree-" + std::to_string(count) + "-" + std::to_string(shape),
                             [=] { check_tree(count, shape); }});
    for (std::size_t f = 0; f < fixtures.size(); ++f) {
        cases.push_back({"refinement-fixture-" + std::to_string(f),
                         [&fixtures, f] { check_refinement(subdivide_curve(fixtures[f], 64)); }});
        for (std::size_t rotation = 0; rotation < 4; ++rotation)
            for (bool reverse : {false, true})
                cases.push_back({"fixture-" + std::to_string(f) + "-rotation-" +
                                     std::to_string(rotation) + (reverse ? "-reversed" : ""),
                                 [&fixtures, f, rotation, reverse] {
                                     check_visibility(
                                         transformed_fixture(fixtures[f], rotation, reverse));
                                 }});
    }
    for (std::size_t sample = 0; sample < 24; ++sample)
        cases.push_back({"random-refinement-" + std::to_string(sample),
                         [=] { check_random_refinements(sample); }});
    for (std::size_t sample = 0; sample < 8; ++sample)
        cases.push_back({"valid-refinement-" + std::to_string(sample),
                         [=] { check_valid_refinement(sample); }});
    cases.push_back({"valid-refinement-347", [] { check_valid_refinement(347); }});
    for (auto& [name, run] : std::vector<chazelle::test::TestCase>{
             {"region-boundary-unexempted-piece-conformance",
              check_region_boundary_unexempted_piece_conformance},
             {"region-boundary-opposite-vertex-copies",
              check_region_boundary_opposite_vertex_copies},
             {"region-boundary-opening", check_region_boundary_opening},
             {"full-map-numbering", check_full_map_numbering},
             {"augmented-cut", check_augmented_cut},
             {"region-boundary-wrapping-exit", check_region_boundary_wrapping_exit},
             {"region-boundary-tip-exit", check_region_boundary_tip_exit},
             {"region-boundary-extremum-outer-copy", check_region_boundary_extremum_outer_copy},
             {"region-boundary-extremum-loop-chord", check_region_boundary_extremum_loop_chord},
             {"region-boundary-mixed-exits", check_region_boundary_mixed_exits},
             {"refinement-free-end-cap", check_refinement_free_end_cap},
             {"region-boundary-spike", check_region_boundary_spike},
             {"region-boundary-straight-corner", check_region_boundary_straight_corner},
             {"region-boundary-monotone-corner", check_region_boundary_monotone_corner},
             {"region-boundary-hit-ends", check_region_boundary_hit_ends}})
        cases.push_back({name, run});
    for (std::size_t count = 2; count <= 6; ++count)
        cases.push_back({"exhaustive-small-curves-" + std::to_string(count),
                         [=] { check_exhaustive_small_curves(count); }});
    cases.push_back({"refinement-grade-contract", check_refinement_grade_contract});
    cases.push_back({"connector-interior-end", check_connector_interior_end});
    cases.push_back({"region-chord-extraction", check_region_chord_extraction});
    cases.push_back({"monotone-vertex-free-arm", check_monotone_vertex_free_arm});
    cases.push_back({"exact-height-perturbation", check_exact_height_perturbation});
    cases.push_back({"nonroot-chains", check_nonroot_chains});
    cases.push_back({"large-grade", check_large_grade});
    return chazelle::test::run_cases(argc, argv, cases);
}
