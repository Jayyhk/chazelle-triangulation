#include "merge/fusion.h"
#include "merge/granularity.h"
#include "polygon/polygon.h"
#include "submap/chord_inventory.h"
#include "submap/submap.h"
#include "support/assertions.h"
#include "support/cases.h"
#include "support/comb_fixture.h"
#include "support/curves.h"
#include "support/oracles.h"
#include "support/pipeline_fixtures.h"
#include "visibility/naive_visibility.h"
#include "visibility/up_phase.h"

#include <algorithm>
#include <cassert>
#include <utility>
#include <vector>

using namespace chazelle;

using chazelle::test::require_assertion_abort;

namespace {

template <class Keep> Submap real_submap(const Polygon& curve, Keep keep) {
    Submap s = test::visibility_submap(curve, keep);
    test::assert_geometric_submap(s, curve);
    return s;
}

Submap make_chordless(const Polygon& poly) {
    Submap s = real_submap(poly, [](const Chord&) { return false; });
    assert(s.num_chords() == 0 && s.num_nodes() == 1 && s.start_arc == s.end_arc &&
           "[C91 §2.2 tex 110]: removing every chord of V(C) leaves one region");
    return s;
}

Polygon make_C1() {
    return Polygon({{0, 0, 0}, {1, 2, 1}, {2, 4, 2}, {3, 1, 3}, {4, 3, 4}});
}

Submap make_S1(const Polygon& curve) {
    const std::size_t apex = curve.vertex(2).index;
    Submap s =
        real_submap(curve, [&](const Chord& c) { return c.y_tag == apex && !c.is_null_length; });
    assert(s.num_chords() == 1 && s.chord(0).left_edge == 1 && s.chord(0).left_side == LEFT &&
           s.chord(0).right_edge == 2 && s.chord(0).right_side == LEFT &&
           "[C91 §2.1 tex 72]: at the maximum v2 the outer pair's chord runs through infinity, "
           "the inside pair carries the null chord");
    return s;
}

Submap make_S1_pocket(const Polygon& curve) {
    const std::size_t apex = curve.vertex(2).index;
    const std::size_t valley = curve.vertex(3).index;
    Submap s = real_submap(curve, [&](const Chord& c) {
        return !c.is_null_length &&
               (c.y_tag == apex || (c.y_tag == valley && c.left_edge == 0 && c.left_side == RIGHT));
    });
    assert(s.num_chords() == 2 && s.num_nodes() == 3 &&
           "[C91 §2.1 tex 72]: the apex chord through infinity and the chord from the minimum v3 "
           "to edge 0 cut off the region above v2 and the pocket under v2");
    return s;
}

Polygon merged_curve(const Polygon& first, const Polygon& second, bool junction_at_end) {
    return junction_at_end ? Polygon(first, second) : Polygon(second, first);
}

using test::first_contact;
using test::same_end;
using test::sees;

struct End {
    std::size_t edge;
    Side side;
};

End merged_end(const FusionState& state, const Polygon& first, const Polygon& second, bool on_first,
               std::size_t edge, Side side) {
    const std::size_t first_offset = state.junction_at_end ? 0 : second.num_edges();
    const std::size_t second_offset = state.junction_at_end ? first.num_edges() : 0;
    return {edge + (on_first ? first_offset : second_offset), side};
}

bool merged_edge_on_first(const FusionState& state, const Polygon& first, const Polygon& second,
                          std::size_t edge) {
    return state.junction_at_end ? edge < first.num_edges() : edge >= second.num_edges();
}

End record_left(const FusionState& state, const Polygon& first, const Polygon& second,
                const FusionState::DiscoveredChord& dc) {
    return merged_end(state, first, second, dc.left_on_first_curve, dc.left_edge, dc.left_side);
}

End record_right(const FusionState& state, const Polygon& first, const Polygon& second,
                 const FusionState::DiscoveredChord& dc) {
    return merged_end(state, first, second, dc.right_on_first_curve, dc.right_edge, dc.right_side);
}

bool recorded(const FusionState& state, const Polygon& first, const Polygon& second,
              const SymbolicY& y, End a, End b) {
    const Polygon curve = merged_curve(first, second, state.junction_at_end);
    for (const auto& dc : state.chords) {
        if (!symbolic_y_equal(dc.y, y))
            continue;
        const End l = record_left(state, first, second, dc);
        const End r = record_right(state, first, second, dc);
        if ((same_end(curve, y, l.edge, l.side, a.edge, a.side) &&
             same_end(curve, y, r.edge, r.side, b.edge, b.side)) ||
            (same_end(curve, y, l.edge, l.side, b.edge, b.side) &&
             same_end(curve, y, r.edge, r.side, a.edge, a.side)))
            return true;
    }
    return false;
}

void assert_records_sound(const FusionState& state, const Polygon& first, const Polygon& second) {
    const Polygon curve = merged_curve(first, second, state.junction_at_end);
    for (const auto& dc : state.chords) {
        const End l = record_left(state, first, second, dc);
        const End r = record_right(state, first, second, dc);
        assert(sees(curve, dc.y, l.edge, l.side, r.edge, r.side) &&
               sees(curve, dc.y, r.edge, r.side, l.edge, l.side) &&
               "[C91 §2.1 tex 70, §3.1 tex 179]: every chord fusion records joins two points of "
               "dC that see each other with respect to C");
    }
}

std::size_t assert_fusion_pass(const FusionState& state, const Polygon& first,
                               const Polygon& second) {
    assert_records_sound(state, first, second);
    const Polygon curve = merged_curve(first, second, state.junction_at_end);
    const std::size_t junction =
        state.junction_at_end ? first.num_vertices() - 1 : second.num_vertices() - 1;
    const SymbolicY junction_y = symbolic_y_of(curve.vertex(junction));
    std::size_t seeing_second = 0;
    for (const FusionVertex& v : state.sequence) {
        const End a = merged_end(state, first, second, true, v.edge, v.side);
        bool inside_pair = false;
        for (std::size_t w : {a.edge, a.edge + 1})
            inside_pair = inside_pair ||
                          (symbolic_y_equal(v.y, symbolic_y_of(curve.vertex(w))) &&
                           curve.is_y_extremum(w) && is_inside_companion(curve, a.edge, a.side, w));
        if (inside_pair)
            continue;
        const RayHit h = first_contact(curve, v.y, a.edge, a.side);
        assert(h.hit && "[C91 §2.1 tex 70]: a chord ray always hits C again");
        const bool at_junction = symbolic_y_equal(v.y, junction_y) &&
                                 h.x == curve.vertex(junction).x &&
                                 (h.edge == junction || h.edge + 1 == junction);
        if (at_junction || merged_edge_on_first(state, first, second, h.edge))
            continue;
        ++seeing_second;
        assert(recorded(state, first, second, v.y, a, {h.edge, h.side}) &&
               "[C91 §3.1 tex 179, tex 199]: fusing S1 into S2 determines the point of dC2 seen "
               "by every a_i that sees dC2 with respect to C");
    }
    return seeing_second;
}

std::size_t find_chord_by_ends(const Submap& s, const Polygon& curve, const SymbolicY& y, End a,
                               End b) {
    for (std::size_t ci = 0; ci < s.num_chords(); ++ci) {
        const Chord& c = s.chord(ci);
        if (c.dead || c.is_null_length || !symbolic_y_equal(c.symbolic_y(), y))
            continue;
        if ((same_end(curve, y, c.left_edge, c.left_side, a.edge, a.side) &&
             same_end(curve, y, c.right_edge, c.right_side, b.edge, b.side)) ||
            (same_end(curve, y, c.left_edge, c.left_side, b.edge, b.side) &&
             same_end(curve, y, c.right_edge, c.right_side, a.edge, a.side)))
            return ci;
    }
    return NONE;
}

struct Anchor {
    SymbolicY y;
    End at;
};

bool sees_only_null_partner(const Polygon& curve, const Anchor& p) {
    for (std::size_t w : {p.at.edge, p.at.edge + 1})
        if (symbolic_y_equal(p.y, symbolic_y_of(curve.vertex(w))) && curve.is_y_extremum(w) &&
            is_inside_companion(curve, p.at.edge, p.at.side, w))
            return true;
    return false;
}

void add_null_levels(std::vector<SymbolicY>& levels, const Submap& s) {
    for (std::size_t ci = 0; ci < s.num_chords(); ++ci)
        if (!s.chord(ci).dead && s.chord(ci).is_null_length)
            levels.push_back(s.chord(ci).symbolic_y());
}

bool has_level(const std::vector<SymbolicY>& levels, const SymbolicY& y) {
    return std::any_of(levels.begin(), levels.end(),
                       [&](const SymbolicY& level) { return symbolic_y_equal(level, y); });
}

void assert_fusion_chords_match_sight(const Submap& fused, const Polygon& curve,
                                      const Polygon& first_curve, const Submap& first_submap,
                                      const Submap& second_submap) {
    std::vector<Anchor> anchors;
    auto add_ends = [&](const Submap& s, std::size_t offset) {
        for (std::size_t ci = 0; ci < s.num_chords(); ++ci) {
            const Chord& c = s.chord(ci);
            if (c.dead || c.is_null_length)
                continue;
            anchors.push_back({c.symbolic_y(), {c.left_edge + offset, c.left_side}});
            anchors.push_back({c.symbolic_y(), {c.right_edge + offset, c.right_side}});
        }
    };
    add_ends(first_submap, 0);
    add_ends(second_submap, first_curve.num_edges());
    const std::size_t junction = first_curve.num_vertices() - 1;
    const SymbolicY junction_y = symbolic_y_of(curve.vertex(junction));
    for (std::size_t edge : {junction - 1, junction})
        for (Side side : {LEFT, RIGHT})
            anchors.push_back({junction_y, {edge, side}});

    for (const Anchor& p : anchors) {
        if (sees_only_null_partner(curve, p))
            continue;
        const RayHit seen = first_contact(curve, p.y, p.at.edge, p.at.side);
        assert(seen.hit &&
               find_chord_by_ends(fused, curve, p.y, p.at, {seen.edge, seen.side}) != NONE &&
               "[C91 §3.1 tex 179, tex 224]: S joins every exit chord endpoint of S1 and S2 and "
               "every junction duplicate to the point of dC it sees with respect to C");
    }

    std::vector<SymbolicY> input_null_levels;
    add_null_levels(input_null_levels, first_submap);
    add_null_levels(input_null_levels, second_submap);
    std::vector<SymbolicY> fused_null_levels;
    add_null_levels(fused_null_levels, fused);
    for (const SymbolicY& y : input_null_levels)
        assert(has_level(fused_null_levels, y) &&
               "[C91 §3.1 tex 224]: S keeps every null-length chord of S1 and S2");
    for (std::size_t ci = 0; ci < fused.num_chords(); ++ci) {
        const Chord& c = fused.chord(ci);
        if (c.dead)
            continue;
        const SymbolicY y = c.symbolic_y();
        if (c.is_null_length) {
            assert((symbolic_y_equal(y, junction_y) || has_level(input_null_levels, y)) &&
                   "[C91 §3.1 tex 224]: a null-length chord of S comes from S1, S2 or the "
                   "duplication of the junction");
            continue;
        }
        const bool anchored = std::any_of(anchors.begin(), anchors.end(), [&](const Anchor& p) {
            return symbolic_y_equal(p.y, y) &&
                   (same_end(curve, y, c.left_edge, c.left_side, p.at.edge, p.at.side) ||
                    same_end(curve, y, c.right_edge, c.right_side, p.at.edge, p.at.side));
        });
        assert(anchored && "[C91 §3.1 tex 224]: every chord of S has an end at an exit chord "
                           "endpoint of S1 or S2 or at a duplicate of the junction");
    }
}

struct Fused {
    Polygon curve;
    FusionState first_pass;
    FusionState second_pass;
    Submap submap;
};

Fused fuse_and_rebuild(const Polygon& first_curve, const Submap& first_submap,
                       const Polygon& second_curve, const Submap& second_submap,
                       const RayShootingOracle& o1, const RayShootingOracle& o2) {
    Fused f{Polygon(first_curve, second_curve), {}, {}, {}};
    assert(simple_open_curve(f.curve) && "[C91 §3 tex 160]: C = C1 C2 is a simple curve");
    f.first_pass.junction_at_end = true;
    fuse_submaps(f.first_pass, first_submap, first_curve, second_submap, second_curve, o1, o2);
    f.second_pass.junction_at_end = false;
    fuse_submaps(f.second_pass, second_submap, second_curve, first_submap, first_curve, o2, o1);
    assert_fusion_pass(f.first_pass, first_curve, second_curve);
    assert_fusion_pass(f.second_pass, second_curve, first_curve);
    rebuild_submap(f.submap, f.curve, first_submap, first_curve, second_submap, second_curve,
                   f.first_pass, f.second_pass);
    test::assert_geometric_submap(f.submap, f.curve);
    f.submap.assert_tree_property();
    assert_fusion_chords_match_sight(f.submap, f.curve, first_curve, first_submap, second_submap);
    assert(fused_map_holds_junction_chords(f.submap, f.curve, first_curve.num_vertices() - 1) &&
           "[C91 §3.1 tex 224]: S holds the chords of the vertices of dC resulting from the "
           "duplication of C1 n C2");
    return f;
}

Fused fuse_and_rebuild(const Polygon& first_curve, const Submap& first_submap,
                       const Polygon& second_curve, const Submap& second_submap) {
    const test::ArcRayShooter o1(&first_curve);
    const test::ArcRayShooter o2(&second_curve);
    return fuse_and_rebuild(first_curve, first_submap, second_curve, second_submap, o1, o2);
}

struct Shot {
    Point from;
    Side direction;
    RayHit hit;
};

struct RecordingShooter : RayShootingOracle {
    test::ArcRayShooter geometry;
    mutable std::vector<Shot> shots;
    explicit RecordingShooter(const Polygon* curve) : geometry(curve) {}
    RayHit shoot(Point p, Side direction, std::size_t arc_idx, const Subarc& target,
                 SourceOffset offset = SOURCE_OFFSET_NONE) const override {
        const RayHit h = geometry.shoot(p, direction, arc_idx, target, offset);
        shots.push_back({p, direction, h});
        return h;
    }
};

Subarc arc_subarc(const Submap& s, std::size_t ai, const Polygon& curve) {
    const Arc& a = s.arc(ai);
    return Subarc{a.first_edge,
                  a.first_side,
                  a.last_edge,
                  a.last_side,
                  s.arc_start_symbolic_y(ai, curve),
                  s.arc_end_symbolic_y(ai, curve)};
}

std::size_t region_of_boundary_point(const Submap& s, const Polygon& curve, std::size_t edge,
                                     Side side, const SymbolicY& y) {
    std::size_t region = NONE;
    std::size_t holders = 0;
    for (std::size_t ai = 0; ai < s.num_arcs(); ++ai) {
        if (s.arc(ai).dead || !subarc_contains_point(arc_subarc(s, ai, curve), curve, edge, side, y,
                                                     s.start_vertex, s.end_vertex))
            continue;
        ++holders;
        region = s.arc(ai).region_node;
    }
    return holders == 1 ? region : NONE;
}

void check_fusion_sequence_basic() {
    auto first_curve = make_C1();
    auto first_submap = make_S1(first_curve);

    FusionState state;
    build_fusion_sequence(state, first_submap, first_curve);
    const auto& seq = state.sequence;

    assert(seq.size() == 4 &&
           "[C91 §3.1 tex 179]: the tour is a0, the two ends of the apex chord, then a_{m+1}");

    assert(seq.front().is_companion && seq.front().side == RIGHT && seq.front().edge == 3 &&
           seq.back().is_companion && seq.back().side == LEFT && seq.back().edge == 3 &&
           "[C91 §3.1 tex 179]: a0 and a_{m+1} are the companions of the junction v4 on the last "
           "edge, a0 on its RIGHT side and a_{m+1} on its LEFT side");

    assert(symbolic_y_equal(seq.front().y, symbolic_y_of(first_curve.vertex(4))) &&
           symbolic_y_equal(seq.back().y, symbolic_y_of(first_curve.vertex(4))) &&
           "[C91 §3.1 tex 179]: a0 and a_{m+1} duplicate the junction, so both lie at its level");

    assert(!seq[1].is_companion && !seq[2].is_companion && seq[1].chord_idx == 0 &&
           seq[2].chord_idx == 0 &&
           "[C91 §3.1 tex 179]: a1 and a2 are the two ends of the single exit chord of S1");
}

void check_fusion_sequence_no_chords() {
    Polygon curve({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}});
    Submap s = make_chordless(curve);

    FusionState state;
    build_fusion_sequence(state, s, curve);
    const auto& seq = state.sequence;

    assert(seq.size() == 2 && seq[0].is_companion && seq[0].side == RIGHT && seq[1].is_companion &&
           seq[1].side == LEFT &&
           "[C91 §3.1 tex 179]: with no exit chords the tour is a0 on the RIGHT side, then "
           "a_{m+1} on the LEFT side");
}

void check_fusion_sequence_ordering() {
    auto first_curve = make_C1();
    auto first_submap = make_S1_pocket(first_curve);

    FusionState state;
    build_fusion_sequence(state, first_submap, first_curve);
    const auto& seq = state.sequence;

    assert(
        seq.size() == 6 &&
        "[C91 §3.1 tex 179]: the tour is a0, the four ends of the two exit chords, then a_{m+1}");
    assert(seq[1].edge == 2 && seq[1].side == RIGHT && seq[2].edge == 0 && seq[2].side == RIGHT &&
           seq[3].edge == 1 && seq[3].side == LEFT && seq[4].edge == 2 && seq[4].side == LEFT &&
           "[C91 §2.2 tex 92, §3.1 tex 179]: clockwise from a0 the tour runs down the RIGHT side "
           "by decreasing edge, turns at v0, and runs up the LEFT side by increasing edge");
    assert(symbolic_y_equal(seq[1].y, symbolic_y_of(first_curve.vertex(3))) &&
           symbolic_y_equal(seq[3].y, symbolic_y_of(first_curve.vertex(2))) &&
           "[C91 §3.1 tex 179]: the tour meets the pocket chord at the level of v3 before the "
           "turn at v0, and the apex chord at the level of v2 after it");
}

void check_companion_identity() {
    auto first_curve = make_C1();
    auto first_submap = make_S1(first_curve);

    FusionState state;
    build_fusion_sequence(state, first_submap, first_curve);
    const auto& seq = state.sequence;

    SymbolicY junction_y = symbolic_y_of(first_curve.vertex(4));
    assert(symbolic_y_equal(seq.front().y, junction_y) &&
           symbolic_y_equal(seq.back().y, junction_y) &&
           seq.front().edge == first_curve.num_edges() - 1 &&
           seq.back().edge == first_curve.num_edges() - 1 &&
           "[C91 §3.1 tex 179]: a0 and a_{m+1} duplicate the junction C1 n C2, the last vertex of "
           "C1, so both lie at its level on the last edge");
}

void assert_collects_region_arcs(const Submap& submap, std::size_t region) {
    const RegionArcs got = collect_region_arcs(submap, region);
    std::vector<std::size_t> collected(got.arcs.begin(), got.arcs.begin() + got.count);
    std::sort(collected.begin(), collected.end());
    assert(collected == test::live_region_arcs(submap, region) &&
           "[C91 §2.4(ii) tex 137, §3.1 tex 181]: the chord records' arc pointers reach exactly "
           "the live arcs whose node pointer names the region, each once");
}

void check_collect_region_arcs() {
    auto first_curve = make_C1();
    for (const Submap& first_submap :
         {make_chordless(first_curve), make_S1(first_curve), make_S1_pocket(first_curve)})
        for (std::size_t r = 0; r < first_submap.num_nodes(); ++r)
            assert_collects_region_arcs(first_submap, r);
    auto pocket = make_S1_pocket(first_curve);
    assert(collect_region_arcs(pocket, pocket.arc(pocket.start_arc).region_node).count == 2 &&
           "[C91 §2.2 tex 96]: the region below the apex chord is bounded by two arcs, split "
           "by the pocket chord");
}

bool edge_reaches_level(const Polygon& curve, std::size_t edge, const SymbolicY& y) {
    const SymbolicY a = symbolic_y_of(curve.vertex(edge));
    const SymbolicY b = symbolic_y_of(curve.vertex(edge + 1));
    return symbolic_y_leq(symbolic_y_less(a, b) ? a : b, y) &&
           symbolic_y_leq(y, symbolic_y_less(a, b) ? b : a);
}

void check_local_shoot() {
    auto first_curve = make_C1();
    const test::ArcRayShooter oracle(&first_curve);
    bool saw_wrapped = false;
    bool saw_direct = false;
    for (const Submap& first_submap :
         {make_chordless(first_curve), make_S1(first_curve), make_S1_pocket(first_curve)}) {
        std::vector<bool> region_shot(first_submap.num_nodes(), false);
        for (std::size_t v = 0; v < first_curve.num_vertices(); ++v) {
            const SymbolicY y = symbolic_y_of(first_curve.vertex(v));
            for (std::size_t e = 0; e < first_curve.num_edges(); ++e) {
                if (!edge_reaches_level(first_curve, e, y))
                    continue;
                for (Side side : {LEFT, RIGHT}) {
                    if (sees_only_null_partner(first_curve, {y, {e, side}}))
                        continue;
                    const std::size_t region =
                        region_of_boundary_point(first_submap, first_curve, e, side, y);
                    if (region == NONE)
                        continue;
                    const RayHit truth = first_contact(first_curve, y, e, side);
                    const Point from{edge_x_at_y(first_curve, e, y), y.y, y.tag};
                    const RayHit hit =
                        local_shoot(from, shooting_direction(e, side, first_curve), region,
                                    first_submap, first_curve, oracle, true,
                                    SourceOffset{perturbed_x_offset(first_curve, y, e)});
                    assert(hit.hit && hit.x == truth.x && hit.side == truth.side &&
                           same_end(first_curve, y, hit.edge, hit.side, truth.edge, truth.side) &&
                           "[C91 §3.1 tex 181]: local shooting from a point of dC1 in its region "
                           "finds the point of dC1 it sees");
                    region_shot[region] = true;
                    (truth.wrapped ? saw_wrapped : saw_direct) = true;
                }
            }
        }
        for (std::size_t r = 0; r < first_submap.num_nodes(); ++r)
            assert((region_shot[r] || first_submap.region_weight(r) == 0) &&
                   "fixture: every region of nonzero weight [C91 §2.2 tex 106] holds a point at a "
                   "vertex level on a single arc, so local shooting runs in every such region");
    }
    assert(saw_wrapped && saw_direct &&
           "fixture: the shots include rays that wrap through infinity and rays that do not "
           "[C91 §2.1 tex 70]");
}

void check_local_shoot_nearest() {
    auto first_curve = make_C1();
    auto first_submap = make_S1_pocket(first_curve);
    const test::ArcRayShooter oracle(&first_curve);

    const std::size_t v = 1;
    const std::size_t e = 0;
    const Side side = LEFT;
    const SymbolicY y = symbolic_y_of(first_curve.vertex(v));
    const Side dir = shooting_direction(e, side, first_curve);
    const SourceOffset offset{perturbed_x_offset(first_curve, y, e)};
    const std::size_t region = region_of_boundary_point(first_submap, first_curve, e, side, y);
    assert(region != NONE &&
           "fixture: v1's companion on the LEFT side of edge 0 lies on a single arc of S1");

    const RegionArcs arcs = collect_region_arcs(first_submap, region);
    std::vector<RayHit> hits;
    for (std::size_t k = 0; k < arcs.count; ++k) {
        const RayHit h = oracle.shoot(first_curve.vertex(v), dir, arcs.arcs[k],
                                      arc_subarc(first_submap, arcs.arcs[k], first_curve), offset);
        if (h.hit)
            hits.push_back(h);
    }
    assert(hits.size() == 2 && hits[0].wrapped && hits[1].wrapped && hits[0].x != hits[1].x &&
           "[C91 §3.1 tex 181]: the ray from v1 wraps and meets both arcs of its region, at "
           "different points");
    const Exact nearest_x = ((dir == LEFT) == (hits[1].x < hits[0].x)) ? hits[0].x : hits[1].x;

    const RayHit truth = first_contact(first_curve, y, e, side);
    const RayHit hit = local_shoot(first_curve.vertex(v), dir, region, first_submap, first_curve,
                                   oracle, true, offset);
    assert(hit.hit && hit.x == nearest_x && hit.x == truth.x && hit.side == truth.side &&
           "[C91 §3.1 tex 181]: local shooting keeps the nearest hit over the region's arcs");
}

std::size_t run_startup(FusionState& state, const Polygon& first_curve, const Submap& first_submap,
                        const Polygon& second_curve, const Submap& second_submap) {
    const test::ArcRayShooter oracle1(&first_curve);
    const test::ArcRayShooter oracle2(&second_curve);
    build_fusion_sequence(state, first_submap, first_curve);
    return fusion_startup(state, first_submap, first_curve, second_submap, second_curve, oracle1,
                          oracle2);
}

RayHit assert_startup_chord(const FusionState& state, const Polygon& first_curve,
                            const Polygon& second_curve) {
    const Polygon curve = merged_curve(first_curve, second_curve, state.junction_at_end);
    const FusionVertex& a0 = state.sequence.front();
    const End a = merged_end(state, first_curve, second_curve, true, a0.edge, a0.side);
    const RayHit truth = first_contact(curve, a0.y, a.edge, a.side);
    assert(state.chords.size() == 1 &&
           recorded(state, first_curve, second_curve, a0.y, a, {truth.edge, truth.side}) &&
           "[C91 §3.1 tex 185]: start-up records the chord from a0 to the point c0 of dC it sees");
    assert_records_sound(state, first_curve, second_curve);
    return truth;
}

void check_startup_case1() {
    Polygon first_curve = make_C1();
    Polygon second_curve({{4, 3, 4}, {5, 5, 5}, {6, 1, 6}});
    auto first_submap = make_S1(first_curve);
    auto second_submap = make_chordless(second_curve);

    FusionState state;
    std::size_t start = run_startup(state, first_curve, first_submap, second_curve, second_submap);
    const RayHit c0 = assert_startup_chord(state, first_curve, second_curve);

    assert(!merged_edge_on_first(state, first_curve, second_curve, c0.edge) && !c0.wrapped &&
           "[C91 §3.1 tex 187]: a0 sees the descending edge of C2 first");
    assert(start == 1 && state.p.x == first_curve.vertex(4).x && state.p_edge == 3 &&
           state.p_side == RIGHT && "[C91 §3.1 tex 187]: case 1 sets p = a0");
    assert(state.current_region == second_submap.arc(second_submap.start_arc).region_node &&
           "[C91 §3.1 tex 187]: case 1 makes current the region of S2 crossed by a0c0, the only "
           "region of the chordless S2");
}

Polygon make_case2_C1() {
    return Polygon({{0, 0, 0}, {1, 5, 1}, {3, 4.5, 2}, {4, 3, 3}});
}

Polygon make_case2_C2() {
    return Polygon({{4, 3, 3}, {5, 1, 4}, {6, 4, 5}});
}

Submap make_case2_S1(const Polygon& curve) {
    return real_submap(curve, [](const Chord& c) { return c.y_tag == 2 && !c.is_null_length; });
}

void check_startup_case2() {
    Polygon first_curve = make_case2_C1();
    Polygon second_curve = make_case2_C2();
    auto first_submap = make_case2_S1(first_curve);
    auto second_submap = make_chordless(second_curve);

    FusionState state;
    std::size_t start = run_startup(state, first_curve, first_submap, second_curve, second_submap);
    const RayHit c0 = assert_startup_chord(state, first_curve, second_curve);

    assert(merged_edge_on_first(state, first_curve, second_curve, c0.edge) && c0.edge == 0 &&
           c0.side == RIGHT && "[C91 §3.1 tex 188]: a0 sees edge 0 of C1 before any point of C2");
    assert(state.p.x == c0.x && state.p_edge == 0 && state.p_side == RIGHT &&
           "[C91 §3.1 tex 188]: case 2 sets p = c0");
    assert(start == 3 && "[C91 §3.1 tex 188]: the two S1 chord ends between a0 and c0 are skipped");
    const Polygon curve = merged_curve(first_curve, second_curve, true);
    for (std::size_t i = 1; i < start; ++i) {
        const FusionVertex& v = state.sequence[i];
        const RayHit seen = first_contact(curve, v.y, v.edge, v.side);
        assert(merged_edge_on_first(state, first_curve, second_curve, seen.edge) &&
               "[C91 §3.1 tex 188]: the points skipped between a0 and c0 see dC1");
    }
    assert(state.current_region == second_submap.arc(second_submap.start_arc).region_node &&
           "[C91 §3.1 tex 188]: case 2 makes current the region of S2 containing a0, the only "
           "region of the chordless S2");
}

Polygon make_tie_C1() {
    return Polygon({{0, 0, 0}, {1, 2, 1}, {2, 1, 2}, {3, 3, 3}});
}

Polygon make_tie_C2() {
    return Polygon({{3, 3, 3}, {4, 5, 4}, {5, 4, 5}});
}

Submap make_tie_S1(const Polygon& curve) {
    return real_submap(curve, [](const Chord& c) { return c.y_tag == 1 && !c.is_null_length; });
}

void check_startup_d1_eq_d2_defaults_to_case1() {
    Polygon first_curve = make_tie_C1();
    Polygon second_curve = make_tie_C2();
    auto first_submap = make_tie_S1(first_curve);
    auto second_submap = make_chordless(second_curve);

    const Point junction = first_curve.vertex(3);
    const SymbolicY level = symbolic_y_of(junction);
    const RayHit in_c1 = first_contact(first_curve, level, 2, RIGHT);
    const RayHit in_c2 = naive_first_contact(second_curve, junction, level,
                                             shooting_direction(2, RIGHT, first_curve), 0);
    assert(in_c1.hit && in_c2.hit && in_c1.wrapped && in_c2.wrapped && in_c1.x == junction.x &&
           in_c2.x == junction.x &&
           "[C91 §3.1 tex 185]: C1 lies below the junction and C2 above it, so in each curve the "
           "ray from a0 wraps back to the junction: d1 = d2");

    FusionState state;
    std::size_t start = run_startup(state, first_curve, first_submap, second_curve, second_submap);
    assert_startup_chord(state, first_curve, second_curve);

    assert(start == 1 && state.p.x == junction.x && state.p_edge == 2 && state.p_side == RIGHT &&
           "[C91 §3.1 tex 187]: on d1 = d2 the start-up takes case 1 and sets p = a0");
    const auto& dc = state.chords.front();
    assert(dc.left_on_first_curve != dc.right_on_first_curve &&
           "[C91 §3.1 tex 187]: on d1 = d2, c0 is taken on dC2");
}

void check_build_fusion_sequence_skips_null_length_chords() {
    auto curve = make_C1();
    Submap s = real_submap(curve, [](const Chord& c) { return c.y_tag == 2; });

    std::size_t null_chord_idx = NONE;
    for (std::size_t ci = 0; ci < s.num_chords(); ++ci)
        if (s.chord(ci).is_null_length)
            null_chord_idx = ci;
    assert(s.num_chords() == 2 && null_chord_idx != NONE &&
           "[C91 §2.1 tex 72]: the maximum v2 carries the outer chord and the null chord");

    FusionState state;
    build_fusion_sequence(state, s, curve);

    assert(state.sequence.size() == 4 &&
           "[C91 §3.1 tex 179]: null-length chords must not appear in the "
           "canonical vertex enumeration (paper distinguishes 'exit chord "
           "endpoints' from null-length chords per [C91 §2.2 tex 96])");

    for (std::size_t i = 0; i < state.sequence.size(); ++i) {
        const auto& v = state.sequence[i];
        if (v.is_companion)
            continue;
        assert(v.chord_idx != null_chord_idx &&
               "[C91 §3.1 tex 179]: the canonical vertex enumeration never lists an end of the "
               "null-length chord");
    }
}

std::size_t chord_along_junction_ray(const Submap& second_submap, const Polygon& second_curve,
                                     Side direction) {
    std::size_t found = NONE;
    const SymbolicY level = symbolic_y_of(second_curve.vertex(0));
    for (std::size_t ci = 0; ci < second_submap.num_chords(); ++ci) {
        const Chord& c = second_submap.chord(ci);
        if (c.dead || c.is_null_length || !symbolic_y_equal(c.symbolic_y(), level))
            continue;
        if ((c.left_edge == 0 && shooting_direction(0, c.left_side, second_curve) == direction) ||
            (c.right_edge == 0 && shooting_direction(0, c.right_side, second_curve) == direction)) {
            assert(found == NONE &&
                   "[C91 §2.1 tex 72]: each companion of the junction is incident upon exactly "
                   "one chord, so one chord leaves the junction in each direction");
            found = ci;
        }
    }
    assert(found != NONE &&
           "[C91 §3.1 tex 191]: a0c0 lies on the exit chord of S2 shot from the junction");
    return found;
}

void check_startup_vertex_to_vertex_tie_break() {
    Polygon first_curve = make_tie_C1();
    Polygon second_curve = make_tie_C2();
    auto first_submap = make_tie_S1(first_curve);
    auto second_submap = real_submap(second_curve, [](const Chord& c) { return c.y_tag == 3; });

    const std::size_t ci = chord_along_junction_ray(second_submap, second_curve, RIGHT);
    const Chord& c = second_submap.chord(ci);
    assert(c.left_adj.count == 1 && c.right_adj.count == 1 && c.left_edge == 0 &&
           c.right_edge == 0 &&
           "[C91 §2.1 tex 72]: C2 lies above its first vertex, so the chord at the junction joins "
           "the junction's two companions through infinity: both ends are vertices");
    std::size_t below = NONE, above = NONE;
    second_submap.chord_regions_below_above(ci, second_curve, &below, &above);

    FusionState state;
    std::size_t start = run_startup(state, first_curve, first_submap, second_curve, second_submap);
    assert_startup_chord(state, first_curve, second_curve);

    assert(start == 1 &&
           "[C91 §3.1 tex 187]: the start-up takes case 1, so p = a0 and the loop resumes at a1");
    assert(point_y_below(first_curve.vertex(2), first_curve.vertex(3)) &&
           state.current_region == below &&
           "[C91 §3.1 tex 191]: a0c0 lies on S2's chord; leaving a0 clockwise along dC1 goes "
           "down, so the region below the chord is elected");

    Polygon peak_curve({{3, 3, 3}, {4, 1, 4}, {5, 2, 5}});
    assert(simple_open_curve(Polygon(first_curve, peak_curve)) &&
           "fixture: C1 followed by the peak curve is simple, as the merge requires [C91 §3 tex "
           "160]");
    auto peak_submap = real_submap(peak_curve, [](const Chord& c) { return c.y_tag == 3; });
    const std::size_t pi = chord_along_junction_ray(peak_submap, peak_curve, RIGHT);
    assert(peak_submap.chord(pi).left_adj.count == 1 &&
           peak_submap.chord(pi).right_adj.count == 1 &&
           "[C91 §2.1 tex 72]: C2 lies below its first vertex, so the chord at the junction joins "
           "the junction's two companions through infinity");
    std::size_t peak_below = NONE, peak_above = NONE;
    peak_submap.chord_regions_below_above(pi, peak_curve, &peak_below, &peak_above);
    assert(peak_submap.arc(peak_submap.start_arc).region_node == peak_above &&
           "[C91 §2.4(iii) tex 138]: the junction arc of S2 lies above the chord");

    FusionState at_peak;
    start = run_startup(at_peak, first_curve, first_submap, peak_curve, peak_submap);
    const Polygon peak = merged_curve(first_curve, peak_curve, true);
    assert(peak.is_y_extremum(3) && is_inside_companion(peak, 2, RIGHT, 3) &&
           at_peak.chords.empty() &&
           "[C91 §2.1 tex 72, §3.1 tex 191]: the junction is a maximum of C and a0 is the inside "
           "duplicate, which sees only its null-length partner");
    assert(start == 1 && at_peak.current_region == peak_below &&
           "[C91 §3.1 tex 191]: a0 lies on S2's chord through the junction; leaving a0 clockwise "
           "along dC1 goes down, so the region below the chord is elected over the junction "
           "arc's region");
}

void check_startup_case2_chord_tie() {
    Polygon first_curve = make_case2_C1();
    Polygon second_curve = make_case2_C2();
    auto first_submap = make_case2_S1(first_curve);
    auto second_submap =
        real_submap(second_curve, [](const Chord& c) { return c.y_tag == 3 && !c.is_null_length; });

    const Side a0_dir = shooting_direction(2, RIGHT, first_curve);
    const std::size_t ci = chord_along_junction_ray(second_submap, second_curve, a0_dir);
    const Chord& c = second_submap.chord(ci);
    std::size_t below = NONE, above = NONE;
    second_submap.chord_regions_below_above(ci, second_curve, &below, &above);
    assert(second_submap.arc(second_submap.start_arc).region_node == above &&
           "[C91 §2.4(iii) tex 138]: the junction arc of S2 lies above the chord");

    FusionState state;
    std::size_t start = run_startup(state, first_curve, first_submap, second_curve, second_submap);
    const RayHit c0 = assert_startup_chord(state, first_curve, second_curve);
    assert(start > 1 && state.p.x == c0.x && state.p_edge == 0 && state.p_side == RIGHT &&
           "[C91 §3.1 tex 191]: case 2, C1's hit is nearer, so p = c0 on C1");
    assert(state.current_region == below &&
           "[C91 §3.1 tex 191]: case 2 on S2's chord: c0 leaves downward on the ascending "
           "edge's RIGHT face, so the region below the chord is elected");

    const test::ArcRayShooter geometry(&second_curve);
    const Point junction = second_curve.vertex(0);
    const SymbolicY level = symbolic_y_of(junction);
    const SourceOffset offset{perturbed_x_offset(second_curve, level, 0)};
    const RayHit below_hit =
        local_shoot(junction, a0_dir, below, second_submap, second_curve, geometry, true, offset);
    const RayHit above_hit =
        local_shoot(junction, a0_dir, above, second_submap, second_curve, geometry, true, offset);
    const std::size_t far_edge = c.left_edge == 0 ? c.right_edge : c.left_edge;
    const Side far_side = c.left_edge == 0 ? c.right_side : c.left_side;
    assert(below_hit.hit && above_hit.hit && below_hit.x == above_hit.x &&
           below_hit.edge == above_hit.edge && below_hit.side == above_hit.side &&
           below_hit.edge == far_edge && below_hit.side == far_side &&
           "[C91 §3.1 tex 191]: a ray along S2's chord from the junction meets the chord's far "
           "end first, so both regions beside the chord report the same hit");
}

void check_startup_mid_edge_tie_break() {
    auto first_curve = make_C1();
    auto first_submap = make_S1(first_curve);
    Polygon second_curve({{4, 3, 4}, {5, 5, 5}, {6, 1, 6}});
    auto second_submap =
        real_submap(second_curve, [](const Chord& c) { return c.y_tag == 4 && !c.is_null_length; });

    const std::size_t ci = chord_along_junction_ray(second_submap, second_curve,
                                                    shooting_direction(3, RIGHT, first_curve));
    const Chord& c = second_submap.chord(ci);
    assert(((c.left_edge == 0 && c.right_adj.count == 2) ||
            (c.right_edge == 0 && c.left_adj.count == 2)) &&
           "[C91 §2.4 tex 142]: the chord from the junction ends in the middle of edge 1");
    std::size_t below = NONE, above = NONE;
    second_submap.chord_regions_below_above(ci, second_curve, &below, &above);

    FusionState state;
    std::size_t start = run_startup(state, first_curve, first_submap, second_curve, second_submap);
    const RayHit c0 = assert_startup_chord(state, first_curve, second_curve);

    assert(start == 1 && !merged_edge_on_first(state, first_curve, second_curve, c0.edge) &&
           "[C91 §3.1 tex 187]: c0 lies on dC2, so case 1 sets p = a0 and the loop resumes at a1");
    assert(state.current_region == below &&
           "[C91 §3.1 tex 191]: a0c0 lies on S2's chord; leaving a0 clockwise along dC1 goes "
           "down, so the region below the chord is elected");
}

void check_fuse_main_loop_smoke() {
    Polygon first_curve = make_C1();
    auto first_submap = make_S1(first_curve);
    Polygon second_curve({{4, 3, 4}, {5, 5, 5}, {6, 1, 6}});
    auto second_submap = make_chordless(second_curve);

    const Fused f = fuse_and_rebuild(first_curve, first_submap, second_curve, second_submap);
    const std::size_t seeing = assert_fusion_pass(f.first_pass, first_curve, second_curve);
    assert(seeing == 3 && "[C91 §3.1 tex 179]: a0 and both ends of the apex chord see dC2");
}

Polygon make_cup_C2() {
    return Polygon({{0, 5, 2}, {1, 1, 3}, {5, 0.5, 4}, {6, 4, 5}, {6.5, 7, 6}});
}

Submap make_cup_S2(const Polygon& curve) {
    Submap s = real_submap(curve, [](const Chord& c) { return c.y_tag == 5 && !c.is_null_length; });
    assert(s.num_chords() == 2 && "[C91 §2.1 tex 70]: v3 of C2 carries two chords");
    return s;
}

const Chord& cup_ab(const Submap& s) {
    for (std::size_t ci = 0; ci < s.num_chords(); ++ci)
        if (s.chord(ci).left_edge == 0 && s.chord(ci).left_side == LEFT &&
            s.chord(ci).right_edge == 2 && s.chord(ci).right_side == LEFT)
            return s.chord(ci);
    assert(false && "[C91 §2.1 tex 70]: the chord from v3 of C2 spans the cup from edge 0 to v3");
    return s.chord(0);
}

Polygon make_cup_C1_inside() {
    return Polygon({{3, 2, 0}, {3.5, 6, 1}, {0, 5, 2}});
}

Polygon make_cup_C1_beyond() {
    return Polygon({{8, 3, 0}, {7.5, 8, 1}, {0, 5, 2}});
}

void check_fuse_main_loop_case_ii_smoke() {
    Polygon first_curve = make_cup_C1_inside();
    auto first_submap = make_chordless(first_curve);
    Polygon second_curve = make_cup_C2();
    Submap second_submap = make_cup_S2(second_curve);

    const Fused f = fuse_and_rebuild(first_curve, first_submap, second_curve, second_submap);

    const Chord& ab = cup_ab(second_submap);
    const SymbolicY y = ab.symbolic_y();
    const End a{first_curve.num_edges() + ab.left_edge, ab.left_side};
    const RayHit seen = first_contact(f.curve, y, a.edge, a.side);
    assert(seen.edge < first_curve.num_edges() &&
           find_chord_by_ends(f.submap, f.curve, y, a, {seen.edge, seen.side}) != NONE &&
           "[C91 §3.1 tex 199, tex 224]: C1 cuts the exit chord ab, so S joins a to the point of "
           "dC1 it sees");
}

void check_rebuild_no_chords() {
    Polygon Pfx({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}});
    Polygon first_curve = Pfx.subchain(0, 2);
    Polygon second_curve = Pfx.subchain(1, 2);
    Submap first_submap = make_chordless(first_curve);
    Submap second_submap = make_chordless(second_curve);

    const Fused f = fuse_and_rebuild(first_curve, first_submap, second_curve, second_submap);
    const Submap& out = f.submap;

    assert(out.num_nodes() == 2 && out.num_chords() == 1 &&
           "[C91 §3.1 tex 224]: chordless S1 and S2 fuse to the single chord at the junction");
    const Chord& c = out.chord(0);
    assert(!c.is_null_length && c.y_tag == 1 && c.left_edge == 0 && c.left_side == LEFT &&
           c.right_edge == 1 && c.right_side == RIGHT &&
           "[C91 §2.1 tex 72]: C is monotone, so the junction's two companions see each other "
           "through infinity");
    assert(out.start_arc != NONE && out.end_arc != NONE &&
           "[C91 §2.4(iii) tex 138]: the endpoints of C point to the arc-structures through them");
}

void check_rebuild_junction_extremum_inside_right() {
    Polygon Pfx({{-1, 0, 0}, {0, 1, 1}, {1, 0, 2}});
    Polygon first_curve = Pfx.subchain(0, 2);
    Polygon second_curve = Pfx.subchain(1, 2);
    Submap first_submap = make_chordless(first_curve);
    Submap second_submap = make_chordless(second_curve);

    const Fused f = fuse_and_rebuild(first_curve, first_submap, second_curve, second_submap);
    const Submap& out = f.submap;

    assert(out.num_nodes() == 3 && out.num_chords() == 2 &&
           "[C91 §2.1 tex 72, §2.2 tex 110]: the junction is a maximum, so S holds its outer and "
           "null-length chords, and its tree has three nodes");
    std::size_t null_c = NONE, outer = NONE;
    for (std::size_t ci = 0; ci < out.num_chords(); ++ci)
        (out.chord(ci).is_null_length ? null_c : outer) = ci;
    assert(null_c != NONE && outer != NONE &&
           "[C91 §2.1 tex 72]: one junction chord has null length, the other does not");
    const Chord& nc = out.chord(null_c);
    assert(nc.y_tag == 1 && "[C91 §2 tex 47]: inside pair duplicates the junction vertex - "
                            "its symbolic y IS the vertex's (y, index)");
    assert(nc.left_edge == 1 && nc.right_edge == 0 &&
           "[C91 §2.1 tex 72]: the null-length chord joins the inside duplicates on the two edges "
           "at the junction");
    assert(nc.left_side == RIGHT && nc.right_side == RIGHT &&
           "[C91 §2.1 tex 72]: inside of the turn is the RIGHT face here");
    assert(out.region_weight(nc.region[1]) == 0 &&
           "[C91 §2.2 tex 106]: null-length chord's inner region is empty");
    const Chord& oc = out.chord(outer);
    assert(oc.y_tag == 1 && oc.left_side == LEFT && oc.right_side == LEFT &&
           "[C91 §2.1 tex 72]: the outer pair of the maximum sees itself through infinity");
}

void check_rebuild_junction_extremum_inside_left() {
    Polygon Pfx({{1, 0, 0}, {0, 1, 1}, {-1, 0, 2}});
    Polygon first_curve = Pfx.subchain(0, 2);
    Polygon second_curve = Pfx.subchain(1, 2);
    Submap first_submap = make_chordless(first_curve);
    Submap second_submap = make_chordless(second_curve);

    const Fused f = fuse_and_rebuild(first_curve, first_submap, second_curve, second_submap);
    const Submap& out = f.submap;

    assert(out.num_nodes() == 3 && out.num_chords() == 2 &&
           "[C91 §2.1 tex 72, §2.2 tex 110]: the junction is a maximum, so S holds its outer and "
           "null-length chords, and its tree has three nodes");
    std::size_t null_c = NONE, outer = NONE;
    for (std::size_t ci = 0; ci < out.num_chords(); ++ci)
        (out.chord(ci).is_null_length ? null_c : outer) = ci;
    assert(null_c != NONE && outer != NONE &&
           "[C91 §2.1 tex 72]: one junction chord has null length, the other does not");
    const Chord& nc = out.chord(null_c);
    assert(nc.y_tag == 1 && "[C91 §2 tex 47]: the inside pair duplicates the junction vertex, "
                            "so the null chord carries the vertex's SoS tag");
    assert(nc.left_edge == 0 && nc.right_edge == 1 &&
           "[C91 §2.1 tex 72]: the null-length chord joins the inside duplicates on the two edges "
           "at the junction");
    assert(nc.left_side == LEFT && nc.right_side == LEFT &&
           "[C91 §2.1 tex 72]: inside of the turn is the LEFT face here");
    assert(out.region_weight(nc.region[1]) == 0 &&
           "[C91 §2.2 tex 106]: the null-length chord's inner region is empty, of weight 0");
    const Chord& oc = out.chord(outer);
    assert(oc.y_tag == 1 && oc.left_side == RIGHT && oc.right_side == RIGHT &&
           "[C91 §2.1 tex 72]: the outer pair of the maximum sees itself through infinity");
}

void check_rebuild_discovered_chord_frames() {
    Polygon Pfx({{0, 0, 0}, {1, 2, 1}, {2, 1, 2}, {3, 3, 3}});
    Polygon first_curve = Pfx.subchain(0, 3);
    Polygon second_curve = Pfx.subchain(2, 2);
    Submap first_submap = make_tie_S1(first_curve);
    Submap second_submap = make_chordless(second_curve);

    const Fused f = fuse_and_rebuild(first_curve, first_submap, second_curve, second_submap);
    const Submap& out = f.submap;

    const SymbolicY apex = symbolic_y_of(Pfx.vertex(1));
    bool in_first_pass = false;
    for (const auto& dc : f.first_pass.chords)
        in_first_pass = in_first_pass ||
                        (symbolic_y_equal(dc.y, apex) && dc.left_on_first_curve &&
                         dc.left_edge == 0 && dc.left_side == LEFT && !dc.right_on_first_curve &&
                         dc.right_edge == 0 && dc.right_side == RIGHT);
    assert(in_first_pass && "[C91 §3.1 tex 199]: v1's LEFT companion sees C2 through infinity; "
                            "the first pass records it with C2's own edge index");
    const SymbolicY junction_y = symbolic_y_of(Pfx.vertex(2));
    bool in_second_pass = false;
    for (const auto& dc : f.second_pass.chords)
        in_second_pass = in_second_pass || (symbolic_y_equal(dc.y, junction_y) &&
                                            !dc.left_on_first_curve && dc.right_on_first_curve);
    assert(in_second_pass && "[C91 §3.1 tex 179]: the second pass walks C2 and records the "
                             "junction chord from C1 to C2 in its own frame");

    const std::size_t discovered = find_chord_by_ends(out, f.curve, apex, {0, LEFT}, {2, RIGHT});
    assert(discovered != NONE && "input-curve edge translation: C2's edge 0 is C's edge 2");
    const Chord& c = out.chord(discovered);
    assert(c.left_edge == 0 && c.right_edge == 2 && c.y_tag == 1 &&
           "[C91 §3.1 tex 224]: S keeps the chord from v1 on edge 0 to edge 2");
    assert(c.left_adj.count == 1 && c.right_adj.count == 2 &&
           "[C91 §2.4(ii) tex 137]: the chord has one adjacent arc at its vertex end v1 and two at "
           "its mid-edge end");
    assert(find_chord_by_ends(out, f.curve, junction_y, {0, LEFT}, {2, RIGHT}) != NONE &&
           "input-curve edge translation: the second pass's C1 end stays on C's edge 0");

    std::size_t null_c = NONE;
    for (std::size_t ci = 0; ci < out.num_chords(); ++ci)
        if (out.chord(ci).is_null_length)
            null_c = ci;
    assert(null_c != NONE && "[C91 §2.1 tex 72, §3.1 tex 224]: the junction is a minimum, so S "
                             "holds the null-length chord of its inside pair");
    const Chord& nc = out.chord(null_c);
    assert(nc.y_tag == 2 && "[C91 §2 tex 47]: junction null chord carries the junction "
                            "vertex's own SoS tag");
    assert(nc.left_edge == 1 && nc.right_edge == 2 && nc.left_side == LEFT &&
           "[C91 §2.1 tex 72]: inside of the min turn is the LEFT "
           "face here (previous branch to the left)");
    assert(out.region_weight(nc.region[1]) == 0 &&
           "[C91 §2.2 tex 106]: the null-length chord's inner region is empty, of weight 0");

    require_assertion_abort([&] {
        FusionState wrong_wall = f.first_pass;
        for (auto& dc : wrong_wall.chords)
            if (symbolic_y_equal(dc.y, apex) && !dc.right_on_first_curve)
                dc.right_side = dc.right_side == LEFT ? RIGHT : LEFT;
        Submap broken;
        rebuild_submap(broken, f.curve, first_submap, first_curve, second_submap, second_curve,
                       wrong_wall, f.second_pass);
    });
}

void check_rebuild_junction_null_in_input_fires() {
    require_assertion_abort([] {
        Polygon Pfx({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}});
        Polygon first_curve = Pfx.subchain(0, 2);
        Polygon second_curve = Pfx.subchain(1, 2);
        Polygon curve({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}});
        Submap first_submap = make_chordless(first_curve);

        Submap second_submap;
        std::size_t r0 = second_submap.add_node();
        std::size_t r1 = second_submap.add_node();
        second_submap.start_vertex = 0;
        second_submap.end_vertex = 1;
        Arc a{};

        a.first_edge = 0;
        a.last_edge = 0;
        a.first_side = LEFT;
        a.last_side = RIGHT;
        a.region_node = r0;
        a.edge_count = 1;
        std::size_t a0 = second_submap.add_arc(a);
        a = {};
        a.first_edge = 0;
        a.last_edge = 0;
        a.first_side = RIGHT;
        a.last_side = LEFT;
        a.region_node = r1;
        a.edge_count = 0;
        std::size_t a_null = second_submap.add_arc(a);
        Chord nc{};
        nc.region[0] = r0;
        nc.region[1] = r1;
        nc.left_edge = 0;
        nc.right_edge = 0;
        nc.left_side = LEFT;
        nc.right_side = LEFT;
        nc.is_null_length = true;
        nc.y = 1.0;
        nc.y_tag = 1;
        nc.left_adj = {{a0}, 1};
        nc.right_adj = {{a_null}, 1};
        second_submap.add_chord(nc);

        FusionState st1, st2;
        st1.invalidated_first_chords.assign(first_submap.num_chords(), false);
        st1.invalidated_second_chords.assign(second_submap.num_chords(), false);
        st2.invalidated_first_chords.assign(second_submap.num_chords(), false);
        st2.invalidated_second_chords.assign(first_submap.num_chords(), false);
        Submap out;
        rebuild_submap(out, curve, first_submap, first_curve, second_submap, second_curve, st1,
                       st2);
    });
}

void check_case_ii_hit_beyond_ab_disqualified() {
    Polygon first_curve = make_cup_C1_beyond();
    auto first_submap = real_submap(first_curve, [](const Chord& c) { return !c.is_null_length; });
    Polygon second_curve = make_cup_C2();
    Submap second_submap = make_cup_S2(second_curve);
    const Polygon curve(first_curve, second_curve);
    assert(simple_open_curve(curve) &&
           "fixture: C = C1 C2 is simple, as the merge requires [C91 §3 tex 160]");

    const Chord& ab = cup_ab(second_submap);
    const SymbolicY y = ab.symbolic_y();
    const Exact a_x = edge_x_at_y(second_curve, ab.left_edge, y);
    const Exact b_x = edge_x_at_y(second_curve, ab.right_edge, y);
    const Side toward_b = shooting_direction(ab.left_edge, ab.left_side, second_curve);
    assert(
        toward_b == RIGHT && a_x < b_x &&
        "fixture: a is the left end of the exit chord ab, so the ray from a toward b runs right");

    RecordingShooter oracle1(&first_curve);
    test::ArcRayShooter oracle2(&second_curve);
    FusionState state;
    fuse_submaps(state, first_submap, first_curve, second_submap, second_curve, oracle1, oracle2);

    bool shot_beyond_b = false;
    for (const Shot& s : oracle1.shots)
        shot_beyond_b =
            shot_beyond_b ||
            (s.from.x == a_x && symbolic_y_equal(SymbolicY{s.from.y, s.from.index}, y) &&
             s.direction == toward_b && s.hit.hit && !s.hit.wrapped && s.hit.x > b_x);
    assert(shot_beyond_b && "[C91 §3.1 tex 222]: the candidate test from a toward A_j hits C1 "
                            "beyond b, off the exit chord ab");

    const End a{first_curve.num_edges() + ab.left_edge, ab.left_side};
    const End b{first_curve.num_edges() + ab.right_edge, ab.right_side};
    for (const auto& dc : state.chords) {
        if (!symbolic_y_equal(dc.y, y))
            continue;
        const End l = record_left(state, first_curve, second_curve, dc);
        const End r = record_right(state, first_curve, second_curve, dc);
        assert(!same_end(curve, y, l.edge, l.side, a.edge, a.side) &&
               !same_end(curve, y, r.edge, r.side, a.edge, a.side) &&
               "[C91 §3.1 tex 222]: a hit beyond ab is disqualified, so nothing is recorded at a");
    }
    assert(sees(curve, y, a.edge, a.side, b.edge, b.side) &&
           "[C91 §2.1 tex 70]: a still sees b with respect to C");
    assert_fusion_pass(state, first_curve, second_curve);
}

void check_case_ii_fires() {
    Polygon first_curve = make_cup_C1_inside();
    auto first_submap = make_chordless(first_curve);
    Polygon second_curve = make_cup_C2();
    Submap second_submap = make_cup_S2(second_curve);
    const Polygon curve(first_curve, second_curve);
    assert(simple_open_curve(curve) &&
           "fixture: C = C1 C2 is simple, as the merge requires [C91 §3 tex 160]");

    test::ArcRayShooter oracle1(&first_curve);
    test::ArcRayShooter oracle2(&second_curve);
    FusionState state;
    fuse_submaps(state, first_submap, first_curve, second_submap, second_curve, oracle1, oracle2);
    assert_fusion_pass(state, first_curve, second_curve);

    const Chord& ab = cup_ab(second_submap);
    const SymbolicY y = ab.symbolic_y();
    const End a{first_curve.num_edges() + ab.left_edge, ab.left_side};
    const RayHit p_prime = first_contact(curve, y, a.edge, a.side);
    assert(p_prime.edge < first_curve.num_edges() &&
           "[C91 §3.1 tex 202]: C1 cuts ab, so a sees a point p' of dC1");
    for (const FusionVertex& v : state.sequence)
        assert(!symbolic_y_equal(v.y, y) &&
               "[C91 §3.1 tex 202]: p' is not one of a_0, ..., a_{m+1}");
    assert(recorded(state, first_curve, second_curve, y, a, {p_prime.edge, p_prime.side}) &&
           "[C91 §3.1 tex 202/206]: an on-ab, after-p, back-shot-confirmed candidate must fire "
           "case (ii) and record the exit-chord-endpoint to p' chord");
}

void check_fusion_sequence_junction_at_start() {
    auto first_curve = make_C1();
    auto first_submap = make_S1_pocket(first_curve);

    FusionState state;
    state.junction_at_end = false;
    build_fusion_sequence(state, first_submap, first_curve);
    const auto& seq = state.sequence;

    assert(
        seq.size() == 6 &&
        "[C91 §3.1 tex 179]: the tour is a0, the four ends of the two exit chords, then a_{m+1}");
    assert(seq.front().is_companion && seq.front().side == LEFT &&
           "[C91 §3.1 tex 179]: junction-at-start tour begins at the "
           "LEFT companion");
    assert(seq.back().is_companion && seq.back().side == RIGHT &&
           "[C91 §3.1 tex 179]: junction-at-start tour ends at the "
           "RIGHT companion");

    SymbolicY jy = symbolic_y_of(first_curve.vertex(0));
    assert(seq.front().edge == 0 && seq.back().edge == 0 && symbolic_y_equal(seq.front().y, jy) &&
           symbolic_y_equal(seq.back().y, jy) &&
           "[C91 §3.1 tex 179]: a0 and a_{m+1} duplicate the junction v0, so both lie on edge 0 at "
           "its level");

    assert(seq[1].edge == 1 && seq[1].side == LEFT && seq[2].edge == 2 && seq[2].side == LEFT &&
           seq[3].edge == 2 && seq[3].side == RIGHT && seq[4].edge == 0 && seq[4].side == RIGHT &&
           "[C91 §3.1 tex 179]: clockwise from v0 the tour runs up the LEFT side, turns at v4, "
           "and runs down the RIGHT side");
}

void check_startup_case1_junction_at_start() {
    Polygon W({{4, 3, 4}, {5, 5, 5}, {6, 1, 6}});
    auto T = make_C1();
    auto S_T = make_S1(T);
    auto S_W = make_chordless(W);

    FusionState state;
    state.junction_at_end = false;
    std::size_t start = run_startup(state, W, S_W, T, S_T);
    const RayHit c0 = assert_startup_chord(state, W, T);

    assert(start == 1 && !merged_edge_on_first(state, W, T, c0.edge) &&
           "[C91 §3.1 tex 187]: W's a0 sees T first, case 1");

    assert(state.current_region == S_T.arc(S_T.end_arc).region_node &&
           "[C91 §3.1 tex 187]: case 1 makes current the region of T crossed by a0c0, the region "
           "of T's arc through the junction");

    const auto& dc = state.chords[0];
    assert(dc.left_on_first_curve != dc.right_on_first_curve &&
           "[C91 §3.1 tex 187]: in case 1, c0 lies on dC2, so the start-up chord joins W and T");
}

void check_fuse_main_loop_smoke_junction_at_start() {
    Polygon Pfx(
        {{-2, 5, 8}, {-1, 1, 9}, {0, 0, 10}, {1, 2, 11}, {2, 4, 12}, {3, 1, 13}, {4, 3, 14}});
    Polygon T = Pfx.subchain(0, 3);
    Polygon W = Pfx.subchain(2, 5);
    Submap S_W = make_S1(W);
    Submap S_T = make_chordless(T);

    const Fused f = fuse_and_rebuild(T, S_T, W, S_W);
    const std::size_t seeing = assert_fusion_pass(f.second_pass, W, T);
    assert(seeing >= 1 && "[C91 §3.1 tex 179]: some a_i of W sees dT");
}

void check_rebuild_dedup() {
    Polygon first_curve = make_cup_C1_inside();
    auto first_submap = make_chordless(first_curve);
    Polygon second_curve = make_cup_C2();
    Submap second_submap = make_cup_S2(second_curve);

    const Fused f = fuse_and_rebuild(first_curve, first_submap, second_curve, second_submap);
    const Submap& out = f.submap;
    const SymbolicY junction_y = symbolic_y_of(first_curve.vertex(first_curve.num_vertices() - 1));

    std::size_t shared = 0;
    for (const auto& dc : f.first_pass.chords) {
        const End l = record_left(f.first_pass, first_curve, second_curve, dc);
        const End r = record_right(f.first_pass, first_curve, second_curve, dc);
        assert(find_chord_by_ends(out, f.curve, dc.y, l, r) != NONE &&
               "[C91 §3.1 tex 224]: every recorded chord is a chord of S");
        if (dc.left_on_first_curve != dc.right_on_first_curve &&
            !symbolic_y_equal(dc.y, junction_y) &&
            recorded(f.second_pass, second_curve, first_curve, dc.y, l, r))
            ++shared;
    }
    for (const auto& dc : f.second_pass.chords)
        assert(find_chord_by_ends(
                   out, f.curve, dc.y, record_left(f.second_pass, second_curve, first_curve, dc),
                   record_right(f.second_pass, second_curve, first_curve, dc)) != NONE &&
               "[C91 §3.1 tex 224]: every recorded chord is a chord of S");
    assert(shared >= 1 && "[C91 §3.1 tex 199, tex 202]: a chord off the junction level is "
                          "recorded by both passes");

    for (std::size_t i = 0; i < out.num_chords(); ++i)
        for (std::size_t j = i + 1; j < out.num_chords(); ++j) {
            const Chord& ci = out.chord(i);
            const Chord& cj = out.chord(j);
            if (ci.is_null_length || cj.is_null_length ||
                !symbolic_y_equal(ci.symbolic_y(), cj.symbolic_y()))
                continue;
            assert(find_chord_by_ends(out, f.curve, ci.symbolic_y(), {cj.left_edge, cj.left_side},
                                      {cj.right_edge, cj.right_side}) == j &&
                   "[C91 §3.1 tex 224]: duplicate chords must be deduplicated");
        }
}

void check_rebuild_dedup_junction_cross_edge_labels() {
    Polygon input_curve({{0, 0, 0}, {2, 2, 1}, {4, 4, 2}, {0, 5, 3}, {-1, 1, 4}});
    Polygon first_curve = input_curve.subchain(0, 2);
    Polygon second_curve = input_curve.subchain(1, 4);
    Submap first_submap = make_chordless(first_curve);
    Submap second_submap = make_chordless(second_curve);

    const Fused f = fuse_and_rebuild(first_curve, first_submap, second_curve, second_submap);
    const Submap& out = f.submap;

    assert(out.num_chords() == 2 && "[C91 §3.1 tex 224]: cross-pass junction records must dedup "
                                    "(same ∂C point, different incident-edge labels)");
    assert(out.num_nodes() == 3 &&
           "[C91 §2.2 tex 110]: the tree of S has one more node than its two chords");
}

void check_collect_region_arcs_wrap_straddle() {
    test::GranularComb cc;
    const Submap& submap = cc.fx.submap;

    bool saw_wrap_region = false;
    for (std::size_t r = 0; r < submap.num_nodes(); ++r) {
        if (submap.node(r).dead)
            continue;
        auto want = test::live_region_arcs(submap, r);
        if (want.empty())
            continue;

        assert(want.size() <= 4 && "[C91 §2.3 tex 114]: conformal region has ≤ 4 "
                                   "arc-structures - wrap-spanning arcs are never split");
        for (std::size_t ai : want)
            if (submap.arc(ai).wraps())
                saw_wrap_region = true;

        RegionArcs got = collect_region_arcs(submap, r);
        assert(got.count == want.size() && "[C91 §3.1 tex 181]: collect_region_arcs must gather "
                                           "every arc-structure of the region");
        for (std::size_t ai : want) {
            bool found = false;
            for (std::size_t g : got)
                if (g == ai) {
                    found = true;
                    break;
                }
            assert(found && "[C91 §3.1 tex 181]: collect_region_arcs reaches "
                            "every arc-structure through chord adjacency");
        }
    }
    assert(saw_wrap_region && "[C91 §2.4 tex 142]: the conformal comb must contain a "
                              "region with a double-backing arc (else this test proves "
                              "nothing about the single-structure representation)");
}

void check_fusion_wrapped_junction(bool mirror) {
    Polygon first_curve = test::comb_first_curve(), second_curve = test::comb_second_curve();
    if (mirror) {
        std::vector<Point> vertices;
        for (std::size_t v = 0; v < test::comb_curve().num_vertices(); ++v) {
            Point p = test::comb_curve().vertex(v);
            p.x = -p.x;
            vertices.push_back(p);
        }
        const Polygon reflected(std::move(vertices));
        first_curve = reflected.subchain(0, 8);
        second_curve = reflected.subchain(7, 6);
    }
    assert(Polygon(first_curve, second_curve).previous_branch_left(7) == !mirror &&
           "[C91 §3.1 tex 191]: the junction is a maximum whose previous branch lies on the "
           "left, or on the right when mirrored");
    Submap first_submap = test::chordless_submap(first_curve);
    Submap second_submap = test::chordless_submap(second_curve);

    test::ArcRayShooter first_ray_shooter(first_submap, first_curve, 14),
        second_ray_shooter(second_submap, second_curve, 10);

    FusionState st2;
    st2.junction_at_end = false;
    fuse_submaps(st2, second_submap, second_curve, first_submap, first_curve, second_ray_shooter,
                 first_ray_shooter);
    bool found_apex = false;
    for (const auto& dc : st2.chords) {
        if (!symbolic_y_equal(dc.y, SymbolicY{26.0, 7}))
            continue;

        std::size_t le = dc.left_on_first_curve ? dc.left_edge + 7 : dc.left_edge;
        std::size_t re = dc.right_on_first_curve ? dc.right_edge + 7 : dc.right_edge;
        if ((le == 6 && re == 7) || (le == 7 && re == 6))
            found_apex = true;
    }
    assert(found_apex && "[C91 §2.1 tex 70] + [C91 §3.1 tex 191]: the wrapped startup "
                         "discovers the apex outside-pair chord");
}

struct RecordedShot {
    Point from;
    Side direction;
    std::size_t arc;
    Subarc target;
    SourceOffset offset;
    RayHit hit;
};

struct RecordingOracle final : RayShootingOracle {
    const RayShootingOracle& base;
    mutable std::vector<RecordedShot> shots;
    explicit RecordingOracle(const RayShootingOracle& oracle) : base(oracle) {}
    RayHit shoot(Point p, Side direction, std::size_t arc_idx, const Subarc& target,
                 SourceOffset offset = SOURCE_OFFSET_NONE) const override {
        const RayHit h = base.shoot(p, direction, arc_idx, target, offset);
        shots.push_back({p, direction, arc_idx, target, offset, h});
        return h;
    }
};

bool same_reply(const Polygon& curve, const SymbolicY& level, const RayHit& got,
                const RayHit& want) {
    if (got.hit != want.hit)
        return false;
    return !got.hit || (got.x == want.x && got.wrapped == want.wrapped && got.side == want.side &&
                        canonical_end_edge(curve, got.edge, got.side, level) ==
                            canonical_end_edge(curve, want.edge, want.side, level));
}

Side facing_side(const Polygon& curve, std::size_t edge, Side direction) {
    const auto& ed = curve.edge(edge);
    const Side west = symbolic_y_less(symbolic_y_of(curve.vertex(ed.start_idx)),
                                      symbolic_y_of(curve.vertex(ed.end_idx)))
                          ? LEFT
                          : RIGHT;
    return direction == RIGHT ? west : (west == LEFT ? RIGHT : LEFT);
}

Submap merge_input_map(const UpPhase& up, std::size_t grade, std::size_t index,
                       std::size_t granularity) {
    const Polygon& curve = up.graded().chain(grade, index);
    Submap submap = up.chain_submap(grade, index);
    if (enforce_granularity(submap, curve, granularity) > 0)
        submap.normalize_after_contraction(curve);
    test::assert_geometric_submap(submap, curve);
    assert(submap.is_conformal() && submap.is_granular(granularity, curve) &&
           "[C91 §4.1 tex 339, §3.3 tex 276]: the merge input is the chain's canonical map "
           "reset to the merge granularity, conformal and granular");
    return submap;
}

void check_second_pass_junction_copy() {
    UpPhase up(test::zigzag18_vertices());
    assert(up.graded().maximum_grade() == 5 &&
           "fixture: the 18-vertex zigzag pads to 2^5 + 1 = 33 vertices (tex 316), so p = 5");
    std::size_t ordinary = 0;
    std::size_t junction_shots = 0;
    std::size_t junction_copy_replies[2] = {};
    std::size_t startup_junction_copy = 0;
    for (std::size_t lam = 2; lam <= up.graded().maximum_grade(); ++lam) {
        const std::size_t granularity = UpPhase::grade_granularity(lam);
        for (std::size_t index = 0; index < up.graded().num_chains(lam); ++index) {
            const Polygon& first_curve = up.graded().chain(lam - 1, 2 * index);
            const Polygon& second_curve = up.graded().chain(lam - 1, 2 * index + 1);
            const Submap first_submap = merge_input_map(up, lam - 1, 2 * index, granularity);
            const Submap second_submap = merge_input_map(up, lam - 1, 2 * index + 1, granularity);
            const Polygon curve(first_curve, second_curve);
            const std::size_t junction = first_curve.num_vertices() - 1;
            if (curve.is_y_extremum(junction))
                continue;
            ++ordinary;
            const Point& j = first_curve.vertex(junction);
            const SymbolicY jy = symbolic_y_of(j);
            const std::size_t last = first_curve.num_edges() - 1;

            const UpPhaseRayShooter first_shooter(up, first_submap, first_curve, lam);
            const UpPhaseRayShooter second_shooter(up, second_submap, second_curve, lam);
            const RecordingOracle first_recorded(first_shooter);
            const RecordingOracle second_recorded(second_shooter);
            FusionState second_pass;
            second_pass.junction_at_end = false;
            fuse_submaps(second_pass, second_submap, second_curve, first_submap, first_curve,
                         second_recorded, first_recorded);
            assert_fusion_pass(second_pass, second_curve, first_curve);

            const test::ArcRayShooter brute(&first_curve);
            for (const RecordedShot& shot : first_recorded.shots) {
                if (shot.from.index != j.index || shot.from.x != j.x)
                    continue;
                ++junction_shots;
                assert(same_reply(first_curve, jy, shot.hit,
                                  brute.shoot(shot.from, shot.direction, shot.arc, shot.target,
                                              shot.offset)) &&
                       "[C91 §3.0(i) tex 169, §4.1 tex 343-346]: the ray-shooter of S1 reports "
                       "the first point of the subarc hit from a duplicate of the junction");
                if (shot.hit.hit && shot.hit.x == j.x &&
                    canonical_end_edge(first_curve, shot.hit.edge, shot.hit.side, jy) == last) {
                    assert(shot.hit.wrapped &&
                           shot.hit.side == facing_side(first_curve, last, shot.direction) &&
                           "[C91 §2.1 tex 70-72, §2 tex 47]: the junction copy of C1 is met at "
                           "signed distance 0 after the wrap, on the side facing the ray");
                    ++junction_copy_replies[shot.direction !=
                                            shooting_direction(0, LEFT, second_curve)];
                }
            }

            const std::size_t region = first_submap.arc(first_submap.end_arc).region_node;
            for (const Side side : {LEFT, RIGHT}) {
                const Side dir = shooting_direction(0, side, second_curve);
                const RayHit got =
                    local_shoot(j, dir, region, first_submap, first_curve, first_shooter, true,
                                perturbed_x_offset(second_curve, jy, 0));
                assert(same_reply(first_curve, jy, got,
                                  naive_first_contact(first_curve, j, jy, dir, last)) &&
                       "[C91 §3.1 tex 179-181, §2.2 Lemma 2.1]: a duplicate of the junction on "
                       "C2's first edge, shot at the region of S1 around C1's end, sees the "
                       "first contact on C1");
                if (got.x == j.x && canonical_end_edge(first_curve, got.edge, got.side, jy) == last)
                    ++startup_junction_copy;
            }

            fuse_and_rebuild(first_curve, first_submap, second_curve, second_submap, first_shooter,
                             second_shooter);
        }
    }
    assert(ordinary > 0 && junction_shots > 0 &&
           "fixture: some merge of the up phase has an ordinary junction, and the second pass "
           "shoots from its duplicates on C2's first edge at S1");
    assert(junction_copy_replies[0] > 0 && junction_copy_replies[1] > 0 &&
           "[C91 §3.1 tex 179]: from both duplicates of the junction on C2's first edge, the "
           "copies of a_0 and a_{m+1} when S2 is fused into S1, the reply of S1's ray-shooter is "
           "the junction copy of C1");
    assert(startup_junction_copy > 0 &&
           "[C91 §3.1 tex 179-181]: some in-region shot from a duplicate of the junction sees "
           "the junction copy of C1 first");
}
}

std::size_t count_caps_at(const Submap& submap, const Polygon& curve, std::size_t vertex) {
    std::size_t caps = 0;
    for (std::size_t region = 0; region < submap.num_nodes(); ++region) {
        const RegionArcs arcs = collect_region_arcs(submap, region);
        const auto& incident = submap.node(region).incident_chords;
        const bool null_bounded =
            std::any_of(incident.begin(), incident.end(),
                        [&](std::size_t ci) { return submap.chord(ci).is_null_length; });
        caps += !null_bounded && arcs.count == 1 && submap.arc(arcs.arcs[0]).edge_count == 0 &&
                symbolic_y_equal(submap.arc_start_symbolic_y(arcs.arcs[0], curve),
                                 symbolic_y_of(curve.vertex(vertex)));
    }
    return caps;
}

void check_curve_below_other_minimum_case(const Polygon& first_curve, const Polygon& second_curve,
                                          bool cap_in_second) {
    const Submap first_submap = real_submap(first_curve, [](const Chord&) { return true; });
    const Submap second_submap = real_submap(second_curve, [](const Chord&) { return true; });
    test::assert_geometric_submap(first_submap, first_curve);
    test::assert_geometric_submap(second_submap, second_curve);
    const Polygon& cap_curve = cap_in_second ? second_curve : first_curve;
    const Polygon& walk_curve = cap_in_second ? first_curve : second_curve;
    const Submap& cap_submap = cap_in_second ? second_submap : first_submap;
    const std::size_t lowest = cap_curve.min_y_vertex();
    std::size_t below = 0;
    std::size_t raw_ties = 0;
    for (std::size_t v = 0; v < walk_curve.num_vertices(); ++v) {
        below += walk_curve.vertex(v).y < cap_curve.vertex(lowest).y;
        raw_ties += walk_curve.vertex(v).y == cap_curve.vertex(lowest).y;
    }
    assert(cap_curve.is_y_extremum(lowest) && below >= 2 && raw_ties == 1 &&
           "fixture: the walked curve dips below the lowest vertex of the other curve, and one of "
           "its vertices has the same raw height as it");
    assert(
        count_caps_at(cap_submap, cap_curve, lowest) == 1 &&
        "[C91 §2.1 tex 70, tex 72]: below the chord of a curve's lowest vertex, which runs "
        "through infinity, its map has a region whose only arc is that vertex's zero-length arc");
    const Fused f = fuse_and_rebuild(first_curve, first_submap, second_curve, second_submap);
    const std::size_t seeing = cap_in_second
                                   ? assert_fusion_pass(f.first_pass, first_curve, second_curve)
                                   : assert_fusion_pass(f.second_pass, second_curve, first_curve);
    assert(seeing > 0 &&
           "[C91 §3.1 tex 179, tex 181, tex 185]: the fusion walks points of one curve through the "
           "cap below the other curve's lowest vertex and at its raw height, and the fused chords "
           "match brute-force sight");
}

void check_curve_below_other_minimum() {
    check_curve_below_other_minimum_case(
        Polygon({{0, 6, 0}, {2, 0, 1}, {4, 2, 2}, {6, 1, 3}, {8, 5, 4}}),
        Polygon({{8, 5, 4}, {9, 2, 5}, {11, 6, 6}}), true);
    check_curve_below_other_minimum_case(
        Polygon({{0, 5, 0}, {1, 2, 1}, {3, 6, 2}}),
        Polygon({{3, 6, 2}, {5, 0, 3}, {7, 2, 4}, {9, 1, 5}, {11, 5, 6}}), false);
}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(
        argc, argv,
        {{"fusion-sequence-basic", check_fusion_sequence_basic},
         {"fusion-sequence-no-chords", check_fusion_sequence_no_chords},
         {"fusion-sequence-ordering", check_fusion_sequence_ordering},
         {"companion-identity", check_companion_identity},
         {"collect-region-arcs", check_collect_region_arcs},
         {"local-shoot", check_local_shoot},
         {"local-shoot-nearest", check_local_shoot_nearest},
         {"startup-case1", check_startup_case1},
         {"startup-case2", check_startup_case2},
         {"startup-d1-eq-d2-defaults-to-case1", check_startup_d1_eq_d2_defaults_to_case1},
         {"build-fusion-sequence-skips-null-length-chords",
          check_build_fusion_sequence_skips_null_length_chords},
         {"startup-vertex-to-vertex-tie-break", check_startup_vertex_to_vertex_tie_break},
         {"startup-mid-edge-tie-break", check_startup_mid_edge_tie_break},
         {"startup-case2-chord-tie", check_startup_case2_chord_tie},
         {"fuse-main-loop-smoke", check_fuse_main_loop_smoke},
         {"curve-below-other-minimum", check_curve_below_other_minimum},
         {"fuse-main-loop-case-ii-smoke", check_fuse_main_loop_case_ii_smoke},
         {"rebuild-no-chords", check_rebuild_no_chords},
         {"rebuild-junction-extremum-inside-right", check_rebuild_junction_extremum_inside_right},
         {"rebuild-junction-extremum-inside-left", check_rebuild_junction_extremum_inside_left},
         {"rebuild-discovered-chord-frames", check_rebuild_discovered_chord_frames},
         {"rebuild-junction-null-in-input-fires", check_rebuild_junction_null_in_input_fires},
         {"case-ii-hit-beyond-ab-disqualified", check_case_ii_hit_beyond_ab_disqualified},
         {"case-ii-fires", check_case_ii_fires},
         {"fusion-sequence-junction-at-start", check_fusion_sequence_junction_at_start},
         {"startup-case1-junction-at-start", check_startup_case1_junction_at_start},
         {"fuse-main-loop-smoke-junction-at-start", check_fuse_main_loop_smoke_junction_at_start},
         {"rebuild-dedup", check_rebuild_dedup},
         {"rebuild-dedup-junction-cross-edge-labels",
          check_rebuild_dedup_junction_cross_edge_labels},
         {"collect-region-arcs-wrap-straddle", check_collect_region_arcs_wrap_straddle},
         {"fusion-wrapped-junction", [] { check_fusion_wrapped_junction(false); }},
         {"fusion-wrapped-junction-mirrored", [] { check_fusion_wrapped_junction(true); }},
         {"second-pass-junction-copy", check_second_pass_junction_copy}});
}
