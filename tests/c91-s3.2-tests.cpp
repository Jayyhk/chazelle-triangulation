#include "merge/conformality.h"
#include "merge/fusion.h"
#include "merge/granularity.h"
#include "polygon/polygon.h"
#include "submap/boundary_geometry.h"
#include "submap/chord_inventory.h"
#include "submap/submap.h"
#include "support/assertions.h"
#include "support/cases.h"
#include "support/comb_fixture.h"
#include "support/curves.h"
#include "support/map_checks.h"
#include "support/oracles.h"
#include "support/pipeline_fixtures.h"
#include "visibility/naive_visibility.h"

#include <algorithm>
#include <cassert>
#include <initializer_list>
#include <memory>

using namespace chazelle;

using chazelle::test::require_assertion_abort;

namespace {

void check_cutter_wrapped_partial_endpoints() {
    Polygon c({{0, 0, 0}, {1, 2, 1}, {2, 4, 2}});
    test::GeomArcCutter cutter(&c, 2);
    const Subarc targets[] = {{0, LEFT, 1, RIGHT, {1, 42}, {3, 43}},
                              {1, RIGHT, 0, LEFT, {3, 42}, {1, 43}},
                              {1, LEFT, 0, LEFT, {3, 42}, {1, 43}}};
    for (const Subarc& target : targets) {
        const auto pieces = cutter.cut(0, target);
        assert_cut_postconditions(c, target, pieces.data(), pieces.size(), 6, 4);
        assert(pieces.size() == 3 && pieces.front().is_boundary_piece &&
               pieces.back().is_boundary_piece && !pieces[1].is_boundary_piece &&
               "[C91 §3 tex 170]: a subarc ending mid-edge at both ends is cut into single-edge "
               "pieces at its two ends and a vertex-to-vertex piece between them");
    }
}

void assert_chord_geometrically_valid(const Polygon& curve, const Chord& c) {
    SymbolicY y = c.symbolic_y();
    Exact x1 = edge_x_at_y(curve, c.left_edge, y);
    Exact x2 = edge_x_at_y(curve, c.right_edge, y);
    const bool wraps = chord_runs_through_infinity(curve, c);
    if (x1 == x2 && !wraps)
        return;
    Exact lo = std::min(x1, x2);
    Exact hi = std::max(x1, x2);
    for (std::size_t e = 0; e < curve.num_edges(); ++e) {
        Exact x;
        if (!test::ArcRayShooter::crossing_x(curve, e, y, &x))
            continue;
        if (wraps)
            assert(!(x < lo || x > hi) && "[C91 §2.1 tex 74]: a wrapping chord's through-infinity "
                                          "segment must not cross C (mutual visibility)");
        else
            assert(!(x > lo && x < hi) && "[C91 §2.1 tex 74]: a direct chord's open interior must "
                                          "not cross C (mutual visibility)");
    }
}

void assert_first_contact(const Polygon& curve, const Point& p, Side direction, const RayHit& got) {
    const SymbolicY level{p.y, p.index};
    const RayHit want = naive_first_contact(curve, p, level, direction);
    assert(got.hit && want.hit && got.wrapped == want.wrapped && got.x == want.x &&
           got.side == want.side &&
           canonical_end_edge(curve, got.edge, got.side, level) ==
               canonical_end_edge(curve, want.edge, want.side, level) &&
           "[C91 §3.2 tex 244]: local shooting within a region of S reports the point of C that "
           "the source sees, as brute force finds it");
}

void assert_visible_pair(const Polygon& curve, const VisiblePoint& vp) {
    const Point p{vp.p_x, vp.y.y, vp.y.tag};
    const RayHit want = naive_first_contact(curve, p, vp.y, vp.q_x < vp.p_x ? LEFT : RIGHT);
    assert(want.hit && !want.wrapped && want.x == vp.q_x && want.side == vp.q_side &&
           canonical_end_edge(curve, want.edge, want.side, vp.y) ==
               canonical_end_edge(curve, vp.q_edge, vp.q_side, vp.y) &&
           "[C91 §2.1 tex 74, §3.2 Lemma 3.2 tex 241]: the found point sees the reported point of "
           "A2, as brute force finds it");
}

bool has_full_map_chord(const Polygon& curve, const Chord& chord) {
    const Submap full = build_full_visibility_map(curve);
    const std::size_t found = test::find_chord(full, test::chord_key(chord));
    return found != NONE && symbolic_y_equal(full.chord(found).symbolic_y(), chord.symbolic_y());
}

void check_fixture_and_arc_end_y() {
    test::CombFixture fx;
    fx.submap.check_invariants(fx.curve);
    fx.submap.assert_tree_property();
    assert(!fx.submap.is_conformal() &&
           "[C91 §3.2 tex 238]: the fused region below the comb has 7 arcs, so the fusion is not "
           "conformal");

    SymbolicY e5 = fx.submap.arc_end_symbolic_y(5, fx.curve);
    assert(symbolic_y_equal(e5, SymbolicY{26.0, 7}) &&
           "[C91 §2.2 tex 96]: arc 5 ends at the chord of the junction maximum v7 it abuts");

    SymbolicY s7 = fx.submap.arc_start_symbolic_y(7, fx.curve);
    assert(symbolic_y_equal(s7, SymbolicY{26.0, 7}) &&
           "[C91 §2.2 tex 96]: arc 7 starts at the chord of the junction maximum v7");
    SymbolicY e7 = fx.submap.arc_end_symbolic_y(7, fx.curve);
    assert(symbolic_y_equal(e7, SymbolicY{5.0, 6}) &&
           "[C91 §2.2 tex 96]: arc 7 ends at the chord of the minimum v6");

    SymbolicY e13 = fx.submap.arc_end_symbolic_y(13, fx.curve);
    assert(symbolic_y_equal(e13, SymbolicY{26.0, 7}) &&
           "[C91 §2.2 tex 96]: arc 13 ends at the chord of the junction maximum v7");

    SymbolicY s13 = fx.submap.arc_start_symbolic_y(13, fx.curve);
    assert(symbolic_y_equal(s13, SymbolicY{6.0, 2}) &&
           "[C91 §2.2 tex 96]: arc 13 starts at the chord of the minimum v2");

    SymbolicY e6 = fx.submap.arc_end_symbolic_y(6, fx.curve);
    assert(symbolic_y_equal(e6, SymbolicY{26.0, 7}) &&
           "[C91 §2.2 tex 96]: arc 6 ends at the chord of the junction maximum v7");
}

void check_arc_sources() {
    test::CombFixture fx;
    auto prov = identify_arc_sources(fx.submap, fx.curve, fx.first_submap, fx.first_curve,
                                     fx.second_submap, fx.second_curve);
    assert(prov.size() == 14 && "fixture: the fused comb map has 14 arcs, one source each");

    const bool on_first[14] = {false, false, false, false, false, false, true,
                               true,  true,  true,  true,  true,  true,  true};
    const std::size_t input_arc[14] = {3, 3, 0, 2, 2, 3, 5, 5, 0, 1, 2, 4, 4, 5};
    for (std::size_t ai = 0; ai < 14; ++ai)
        assert(prov[ai].on_first_curve == on_first[ai] && prov[ai].input_arc == input_arc[ai] &&
               "[C91 §3.2 tex 238]: each fused arc lies in one arc of S1 or S2");
}

void check_fused_region_cycle() {
    test::CombFixture fx;

    auto cycle = fused_region_cycle(fx.submap, fx.curve, 0, test::live_region_arcs(fx.submap, 0));
    assert(cycle.count == 7 && "[C91 §3.2 tex 238]: the fused big region has 7 arcs");

    assert(cycle.arcs[0].arc == 1 && !cycle.arcs[0].is_zero_length &&
           "[C91 §2.2 tex 99]: the big region's arcs occur clockwise around C, from arc 1");
    assert(cycle.arcs[1].arc == 3 && cycle.arcs[1].is_zero_length &&
           "[C91 §2.2 tex 96, tex 99]: next comes arc 3, of zero length");
    assert(cycle.arcs[2].arc == 5 && !cycle.arcs[2].is_zero_length &&
           "[C91 §2.2 tex 99]: arc 5 follows arc 3 clockwise around C");
    assert(cycle.arcs[3].arc == 7 && !cycle.arcs[3].is_zero_length &&
           "[C91 §2.2 tex 99]: arc 7 follows arc 5 clockwise around C");
    assert(cycle.arcs[4].arc == 9 && !cycle.arcs[4].is_zero_length &&
           "[C91 §2.2 tex 99]: arc 9 follows arc 7 clockwise around C");
    assert(cycle.arcs[5].arc == 11 && cycle.arcs[5].is_zero_length &&
           "[C91 §2.2 tex 96, tex 99]: next comes arc 11, of zero length");
    assert(cycle.arcs[6].arc == 13 && !cycle.arcs[6].is_zero_length &&
           "[C91 §2.2 tex 99]: arc 13 closes the clockwise cycle of the big region");

    auto tooth = fused_region_cycle(fx.submap, fx.curve, 2, test::live_region_arcs(fx.submap, 2));
    assert(tooth.count == 1 && tooth.arcs[0].arc == 2 && !tooth.arcs[0].is_zero_length &&
           "[C91 §2.2 tex 96]: region 2 has one exit chord, so its boundary has the single "
           "nonnull arc 2");

    auto cap = fused_region_cycle(fx.submap, fx.curve, 1, test::live_region_arcs(fx.submap, 1));
    assert(cap.count == 1 && cap.arcs[0].is_zero_length &&
           "[C91 §2.2 tex 96]: region 1 is bounded by a single zero-length arc");

    auto pocket = fused_region_cycle(fx.submap, fx.curve, 7, test::live_region_arcs(fx.submap, 7));
    assert(pocket.count == 1 && pocket.arcs[0].is_zero_length &&
           "[C91 §2.1 tex 72]: the null chord of the junction maximum bounds an empty region");
}

void check_local_shoot_fused() {
    test::CombRig rig;
    auto& fx = rig.fx;
    auto prov = identify_arc_sources(fx.submap, fx.curve, fx.first_submap, fx.first_curve,
                                     fx.second_submap, fx.second_curve);
    auto cycle = fused_region_cycle(fx.submap, fx.curve, 0, test::live_region_arcs(fx.submap, 0));

    FusedShootContext ctx;
    ctx.submap = &fx.submap;
    ctx.curve = &fx.curve;
    ctx.first_curve = &fx.first_curve;
    ctx.second_curve = &fx.second_curve;
    ctx.first_ray_shooter = &rig.first_ray_shooter;
    ctx.second_ray_shooter = &rig.second_ray_shooter;
    ctx.arc_sources = &prov;

    RayHit h = local_shoot_fused(Point{8, 4, 4}, SymbolicY{4.0, 4}, LEFT, cycle, ctx);
    assert_first_contact(fx.curve, Point{8, 4, 4}, LEFT, h);
    assert(h.hit && !h.wrapped && h.hit_arc_idx == 13 && h.edge == 0 && h.side == RIGHT &&
           h.x == Exact{2} / 5 &&
           "[C91 §2.1 tex 70]: the minimum v4 sees the right side of edge 0 on arc 13");

    h = local_shoot_fused(Point{16, 2, 8}, SymbolicY{2.0, 8}, RIGHT, cycle, ctx);
    assert_first_contact(fx.curve, Point{16, 2, 8}, RIGHT, h);
    assert(h.hit && !h.wrapped && h.hit_arc_idx == 1 && h.edge == 11 && h.side == RIGHT &&
           "[C91 §2.1 tex 70]: the minimum v8 sees the right side of edge 11 on arc 1");

    h = local_shoot_fused(Point{2, 20, 1}, SymbolicY{20.0, 1}, LEFT, cycle, ctx);
    assert_first_contact(fx.curve, Point{2, 20, 1}, LEFT, h);
    assert(h.hit && h.wrapped && h.hit_arc_idx == 1 && h.edge == 11 && h.side == LEFT &&
           "[C91 §2.1 tex 70]: the leftward ray of the peak v1 wraps through infinity to the left "
           "side of edge 11 on arc 1");
}

void check_insert_chord() {
    test::CombFixture fx;

    std::size_t flat[] = {1, 3, 5, 7, 9, 11, 13};
    Submap::ChordPointSpec p{9, 3, RIGHT, 8.0};
    Submap::ChordPointSpec q{13, 0, RIGHT, Exact{2} / 5};
    auto res = fx.submap.insert_chord(p, q, SymbolicY{4.0, 4}, 0, flat, 7, fx.curve);

    assert(res.chord_idx == 7 && "[C91 §2.4 tex 137]: the new chord gets the next chord record");
    assert(res.new_region == 8 && "[C91 §2.3 tex 114]: the new chord splits off the next region");
    assert(fx.submap.num_nodes() == 9 && fx.submap.num_chords() == 8 &&
           "[C91 §2.3 tex 114]: the regions number the chords plus one");
    assert(fx.submap.num_arcs() == 16 &&
           "[C91 §2.2 tex 96]: each end of the new chord splits the arc it lands on, adding two "
           "arcs");
    fx.submap.assert_tree_property();
    chazelle::test::assert_chords_are_visible_pairs(fx.submap, fx.curve);

    const Chord& nc = fx.submap.chord(7);

    assert(nc.left_edge == 0 && nc.left_side == RIGHT &&
           "[C91 §2.1 tex 70]: the chord of v4 ends on the right side of edge 0");
    assert(nc.left_adj.count == 2 &&
           "[C91 §2.4 tex 137]: the mid-edge end on edge 0 has an arc on each side");
    assert(nc.left_adj.arcs[0] == 13 && nc.left_adj.arcs[1] == res.q_after_arc &&
           "[C91 §2.4 tex 137]: the two arcs at the mid-edge end are the two halves of arc 13");
    assert(nc.right_edge == 3 && nc.right_side == RIGHT &&
           "[C91 §2.1 tex 70]: the chord starts at the vertex v4 at the end of edge 3");
    assert(nc.right_adj.count == 1 && nc.right_adj.arcs[0] == 9 &&
           "[C91 §2.4 tex 137]: the end at the vertex v4 has the single adjacent arc 9");
    assert(nc.region[0] == 0 && nc.region[1] == 8 &&
           "[C91 §2.4 tex 136]: the chord is the tree edge between regions 0 and 8");
    assert(has_full_map_chord(fx.curve, nc) &&
           "[C91 §2.1 tex 70]: the inserted chord is the chord of V(C) from the minimum v4");

    assert(fx.submap.arc(res.p_after_arc).region_node == 8 && fx.submap.arc(11).region_node == 8 &&
           fx.submap.arc(13).region_node == 8 &&
           "[C91 §2.4 tex 137]: the arcs on the new region's side of the chord point to region 8");
    assert(fx.submap.arc(res.q_after_arc).region_node == 0 && fx.submap.arc(9).region_node == 0 &&
           "[C91 §2.4 tex 137]: the arcs on the other side still point to region 0");

    assert(fx.submap.arc(9).last_edge == 4 && fx.submap.arc(9).first_edge == 4 &&
           fx.submap.arc(9).edge_count == 1 &&
           "[C91 §2.4 tex 133]: split at v4, arc 9 keeps the single edge 4");
    assert(fx.submap.arc(res.p_after_arc).first_edge == 3 &&
           fx.submap.arc(res.p_after_arc).last_edge == 3 &&
           fx.submap.arc(res.p_after_arc).edge_count == 1 &&
           "[C91 §2.4 tex 133]: the arc split off at v4 is the single edge 3");

    assert(fx.submap.arc(13).first_side == RIGHT && fx.submap.arc(13).last_side == RIGHT &&
           fx.submap.arc(13).edge_count == 1 &&
           "[C91 §2.4 tex 133]: split mid-edge on edge 0, arc 13 keeps one edge on the right side");
    assert(fx.submap.arc(res.q_after_arc).first_side == RIGHT &&
           fx.submap.arc(res.q_after_arc).last_side == LEFT &&
           fx.submap.arc(res.q_after_arc).edge_count == 8 &&
           "[C91 §2.4 tex 133, tex 142]: the other half of arc 13 double-backs around v0 from the "
           "right side to the left side");
    assert(fx.submap.start_arc == res.q_after_arc &&
           "[C91 §2.4 tex 138]: the start of C is reached through the arc that passes through it");

    assert(fx.submap.chord(4).right_adj.arcs[0] == res.p_after_arc &&
           fx.submap.chord(4).region[0] == 8 &&
           "[C91 §2.4 tex 137]: chord 4 now abuts the split-off arc and region 8");

    assert(fx.submap.chord(3).left_adj.arcs[1] == 9 &&
           "[C91 §2.4 tex 137]: chord 3 still abuts arc 9");

    assert(fx.submap.chord(5).region[0] == 8 && "[C91 §2.4 tex 136]: chord 5 now borders region 8");

    auto c8 = fused_region_cycle(fx.submap, fx.curve, 8, test::live_region_arcs(fx.submap, 8));
    assert(c8.count == 3 && "[C91 §3.2 tex 267]: the new region has 3 arcs");
    auto c0 = fused_region_cycle(fx.submap, fx.curve, 0, test::live_region_arcs(fx.submap, 0));
    assert(c0.count == 6 &&
           "[C91 §3.2 tex 267]: the 7-arc region keeps 6 arcs, the 9 arcs after the two splits "
           "minus the 3 of the new region");
}

void check_insert_chord_equal_x_wrap() {
    Polygon curve({{0, 0, 0}, {4, 10, 1}, {2, 20, 2}, {6, 30, 3}});
    Submap submap = chazelle::test::visibility_submap(
        curve, [](const Chord& c) { return c.y_tag == 1 || c.y_tag == 3; });
    assert(submap.num_chords() == 2 && submap.num_arcs() == 4 && submap.start_arc == 3 &&
           submap.end_arc == 1 && submap.arc(0).region_node == 1 &&
           submap.arc(2).region_node == 1 && submap.chord(0).y_tag == 1 &&
           submap.chord(1).y_tag == 3 &&
           "[C91 §2.2 tex 106]: keeping the chords of v1 and of the top endpoint v3 leaves one "
           "region between them bounded by edges 1 and 2 on both sides");

    std::size_t cyc[] = {0, 2};
    Submap::ChordPointSpec p{0, 1, LEFT, 2.0};
    Submap::ChordPointSpec q{2, 1, RIGHT, 2.0};
    auto res = submap.insert_chord(p, q, SymbolicY{20.0, 2}, 1, cyc, 2, curve);

    assert(submap.num_chords() == 3 && "[C91 §3.2 tex 267]: the chord is added to the map");
    submap.assert_tree_property();
    chazelle::test::assert_chords_are_visible_pairs(submap, curve);

    const Chord& nc = submap.chord(res.chord_idx);

    assert(
        nc.left_edge == 1 && nc.left_side == LEFT && nc.right_edge == 2 && nc.right_side == RIGHT &&
        "[C91 §2.1 tex 72]: the chord joins the left side of edge 1 to the right side of edge 2");
    assert(has_full_map_chord(curve, nc) &&
           "[C91 §2.1 tex 70]: the inserted chord is the chord of V(C) that wraps from v2 back to "
           "v2");

    assert(nc.left_adj.count == 1 && nc.left_adj.arcs[0] == 0 && nc.right_adj.count == 1 &&
           nc.right_adj.arcs[0] == 2 &&
           "[C91 §2.4 tex 137]: both ends sit at the vertex v2, so each has a single adjacent arc");

    assert(chord_runs_through_infinity(curve, nc) &&
           "[C91 §2.1 tex 70]: both ends have the same x, so the chord goes around through "
           "infinity");

    assert(submap.arc(0).first_edge == 1 && submap.arc(0).last_edge == 1 &&
           submap.arc(0).edge_count == 1 &&
           "[C91 §2.4 tex 133]: split at v2, arc 0 keeps the single edge 1");
    assert(submap.arc(res.p_after_arc).first_edge == 2 &&
           submap.arc(res.p_after_arc).last_edge == 2 &&
           submap.arc(res.p_after_arc).edge_count == 1 &&
           "[C91 §2.4 tex 133]: the arc split off arc 0 at v2 is the single edge 2");
    assert(submap.arc(2).first_edge == 2 && submap.arc(2).last_edge == 2 &&
           submap.arc(2).edge_count == 1 &&
           "[C91 §2.4 tex 133]: split at v2, arc 2 keeps the single edge 2");
    assert(submap.arc(res.q_after_arc).first_edge == 1 &&
           submap.arc(res.q_after_arc).last_edge == 1 &&
           submap.arc(res.q_after_arc).edge_count == 1 &&
           "[C91 §2.4 tex 133]: the arc split off arc 2 at v2 is the single edge 1");

    assert(submap.arc(res.p_after_arc).region_node == res.new_region &&
           submap.arc(2).region_node == res.new_region &&
           "[C91 §2.4 tex 137]: the two edge-2 arcs bound the new region");
    assert(submap.arc(0).region_node == 1 && submap.arc(res.q_after_arc).region_node == 1 &&
           "[C91 §2.4 tex 137]: the two edge-1 arcs still bound region 1");

    assert(submap.chord(1).region[0] == res.new_region && submap.chord(1).region[1] == 2 &&
           submap.chord(1).left_adj.arcs[0] == res.p_after_arc &&
           submap.chord(1).right_adj.arcs[0] == 1 &&
           "[C91 §2.4 tex 136-137]: the chord of v3 now borders the new region and abuts the arc "
           "split off at v2");

    assert(submap.chord(0).right_adj.arcs[0] == res.q_after_arc && submap.chord(0).region[0] == 0 &&
           submap.chord(0).region[1] == 1 &&
           "[C91 §2.4 tex 136-137]: the chord of v1 still borders region 1 and abuts the arc split "
           "off at v2");
}

void check_find_visible_point() {
    test::CombRig rig;
    auto& fx = rig.fx;
    auto prov = identify_arc_sources(fx.submap, fx.curve, fx.first_submap, fx.first_curve,
                                     fx.second_submap, fx.second_curve);
    auto cycle = fused_region_cycle(fx.submap, fx.curve, 0, test::live_region_arcs(fx.submap, 0));

    VisiblePoint vp = find_visible_point(fx.submap, fx.curve, 0, cycle.arcs[2].arc,
                                         cycle.arcs[0].arc, cycle, prov, rig.oracles);
    assert(vp.found &&
           "[C91 §3.2 Lemma 3.2 tex 241]: the minimum v8 on arc 5 sees arc 1, so a point is found");
    assert_visible_pair(fx.curve, vp);
    assert(symbolic_y_equal(vp.y, SymbolicY{2.0, 8}) && vp.p_table_arc == 5 && vp.p_edge == 8 &&
           vp.p_side == RIGHT && vp.q_table_arc == 1 && vp.q_edge == 11 && vp.q_side == RIGHT &&
           "[C91 §2.1 tex 70]: the found pair is the minimum v8 and the right side of edge 11");

    vp = find_visible_point(fx.submap, fx.curve, 0, cycle.arcs[4].arc, cycle.arcs[6].arc, cycle,
                            prov, rig.oracles);
    assert(
        vp.found &&
        "[C91 §3.2 Lemma 3.2 tex 241]: the minimum v4 on arc 9 sees arc 13, so a point is found");
    assert_visible_pair(fx.curve, vp);
    assert(symbolic_y_equal(vp.y, SymbolicY{4.0, 4}) && vp.q_table_arc == 13 &&
           vp.q_x == Exact{2} / 5 &&
           "[C91 §2.1 tex 70]: the found pair is the minimum v4 and the point of edge 0 at x 2/5");

    vp = find_visible_point(fx.submap, fx.curve, 0, cycle.arcs[6].arc, cycle.arcs[2].arc, cycle,
                            prov, rig.oracles);
    assert(!vp.found &&
           "[C91 §3.2 Lemma 3.2 tex 241]: no vertex of arc 13 sees arc 5, so no point is found");

    require_assertion_abort([&] {
        find_visible_point(fx.submap, fx.curve, 0, cycle.arcs[1].arc, cycle.arcs[4].arc, cycle,
                           prov, rig.oracles);
    });
}

struct DescentCutter : ArcCuttingOracle {
    const Polygon* first_curve;
    mutable std::vector<std::unique_ptr<Polygon>> curves;
    mutable std::vector<std::unique_ptr<Submap>> submaps;
    explicit DescentCutter(const Polygon* c1) : first_curve(c1) {}

    std::vector<ArcPiece> cut(std::size_t, const Subarc& target) const override {
        std::vector<ArcPiece> out;
        assert(target.first_edge == 0 && target.first_side == RIGHT && target.last_edge == 6 &&
               target.last_side == LEFT && "descent test cuts the wrap-spanning S*");

        {
            ArcPiece p;
            p.subarc = Subarc{0, RIGHT, 0, RIGHT};
            p.is_boundary_piece = true;
            out.push_back(p);
        }

        std::vector<Point> vs;
        for (std::size_t v = 0; v <= 7; ++v)
            vs.push_back(first_curve->vertex(v));
        curves.push_back(std::make_unique<Polygon>(std::move(vs)));

        auto sm = std::make_unique<Submap>();
        std::size_t r_out = sm->add_node();
        std::size_t r_pocket = sm->add_node();
        sm->start_vertex = 0;
        sm->end_vertex = 7;

        Arc a{};
        a.first_edge = 3;
        a.last_edge = 6;
        a.first_side = LEFT;
        a.last_side = LEFT;
        a.region_node = r_pocket;
        a.edge_count = 4;
        std::size_t l_pocket = sm->add_arc(a);
        a = {};
        a.first_edge = 6;
        a.last_edge = 2;
        a.first_side = LEFT;
        a.last_side = LEFT;

        a.region_node = r_out;
        a.edge_count = 11;
        std::size_t w_out = sm->add_arc(a);

        Chord c{};
        c.region[0] = r_out;
        c.region[1] = r_pocket;
        c.left_edge = 3;
        c.left_side = LEFT;
        c.right_edge = 6;
        c.right_side = LEFT;
        c.y = 24.0;
        c.y_tag = 3;
        c.left_adj = {{w_out}, 1};
        c.right_adj = {{l_pocket, w_out}, 2};
        sm->add_chord(c);
        assert(sm->start_arc == w_out && sm->end_arc == w_out &&
               "[C91 §2.4 tex 142]: the double-wrap arc is both "
               "endpoint arcs");
        sm->build_tree_decomposition();
        chazelle::test::assert_geometric_submap(*sm, *curves.back());
        submaps.push_back(std::move(sm));

        ArcPiece p;
        p.subarc = Subarc{0, LEFT, 6, LEFT};
        p.curve = curves.back().get();
        p.submap = submaps.back().get();
        out.push_back(p);
        test::set_cut_endpoints(*first_curve, target, out);
        return out;
    }
};

void check_descent() {
    test::CombRig rig;
    auto& fx = rig.fx;
    DescentCutter dcut(&fx.first_curve);
    ConformalityOracles oracles = rig.oracles;
    oracles.first_arc_cutter = &dcut;
    oracles.first_piece_count_bound = 4;

    oracles.first_piece_granularity = 11;

    auto prov = identify_arc_sources(fx.submap, fx.curve, fx.first_submap, fx.first_curve,
                                     fx.second_submap, fx.second_curve);
    auto cycle = fused_region_cycle(fx.submap, fx.curve, 0, test::live_region_arcs(fx.submap, 0));

    VisiblePoint vp = find_visible_point(fx.submap, fx.curve, 0, cycle.arcs[6].arc,
                                         cycle.arcs[2].arc, cycle, prov, oracles);
    assert(!vp.found &&
           "[C91 §3.2 Lemma 3.2 tex 248-250]: descending the piece's tree decomposition finds no "
           "vertex of arc 13 that sees arc 5");

    vp = find_visible_point(fx.submap, fx.curve, 0, cycle.arcs[6].arc, cycle.arcs[4].arc, cycle,
                            prov, oracles);
    assert(!vp.found &&
           "[C91 §3.2 Lemma 3.2 tex 248-250]: descending the piece's tree decomposition finds no "
           "vertex of arc 13 that sees arc 9");
}

void run_restore_and_check(std::size_t piece_len) {
    test::CombRig rig(piece_len);
    auto& fx = rig.fx;
    const std::size_t chords_before = fx.submap.num_chords();
    const std::size_t nodes_before = fx.submap.num_nodes();

    restore_conformality(fx.submap, fx.curve, rig.oracles);

    assert(fx.submap.is_conformal() &&
           "[C91 §3.2 Lemma 3.4 tex 270]: restoration makes the fused comb map conformal");
    fx.submap.assert_tree_property();

    for (std::size_t r = 0; r < fx.submap.num_nodes(); ++r) {
        if (fx.submap.node(r).dead)
            continue;
        auto inv = test::live_region_arcs(fx.submap, r);
        if (inv.empty())
            continue;
        auto cyc = fused_region_cycle(fx.submap, fx.curve, r, inv);
        assert(cyc.count <= 4 && "[C91 §3.2 tex 267]: no region keeps more than four arcs");
    }

    Submap normal = fx.submap;
    normal.normalize(fx.curve);
    chazelle::test::assert_geometric_submap(normal, fx.curve);
    std::size_t added = fx.submap.num_chords() - chords_before;
    assert(added >= 2 && added <= 3 &&
           "[C91 §3.2 tex 267]: a chord turns a k-arc region into two regions with k + 2 arcs in "
           "all, so the 7-arc region needs at least two chords; this fixture takes at most three");
    assert(fx.submap.num_nodes() - nodes_before == added &&
           "[C91 §2.3 tex 114]: each added chord adds one region");

    for (std::size_t ci = chords_before; ci < fx.submap.num_chords(); ++ci) {
        const Chord& c = fx.submap.chord(ci);
        assert(!c.dead && !c.is_null_length &&
               "[C91 §3.2 Lemma 3.3 tex 257-260]: an added chord joins two nonconsecutive arcs, "
               "so it is live and of nonzero length");
        assert_chord_geometrically_valid(fx.curve, c);

        assert(c.y_tag < fx.curve.num_vertices() &&
               "[C91 §3.2 Lemma 3.2 tex 248]: the found point is a chord end or a leaf vertex of a "
               "piece map, so the added chord sits at the height of a vertex of C");
    }

    for (std::size_t ci = 0; ci < chords_before; ++ci)
        assert(!fx.submap.chord(ci).dead &&
               "[C91 §3.3 tex 276]: making S conformal removes no exit chord");
}

void check_restore_conformality_e2e() {
    run_restore_and_check(1);
    run_restore_and_check(64);
}

void check_insert_chord_asserts() {
    require_assertion_abort([] {
        test::CombFixture fx;
        std::size_t flat[] = {1, 3, 5, 7, 9, 11, 13};

        Submap::ChordPointSpec p{13, 0, RIGHT, Exact{3} / 5};
        Submap::ChordPointSpec q{9, 3, RIGHT, 7.0};
        fx.submap.insert_chord(p, q, SymbolicY{6.0, 2}, 0, flat, 7, fx.curve);
    });
}

void check_shooting_direction_all_cases() {
    Polygon up({{0, 0, 0}, {1, 2, 1}});
    Polygon down({{0, 2, 0}, {1, 0, 1}});

    assert(shooting_direction(0, LEFT, up) == LEFT &&
           "[C91 §3.1 tex 181]: the left side of an upward edge shoots left");

    assert(shooting_direction(0, LEFT, down) == RIGHT &&
           "[C91 §3.1 tex 181]: the left side of a downward edge shoots right");

    assert(shooting_direction(0, RIGHT, up) == RIGHT &&
           "[C91 §3.1 tex 181]: the right side of an upward edge shoots right");

    assert(shooting_direction(0, RIGHT, down) == LEFT &&
           "[C91 §3.1 tex 181]: the right side of a downward edge shoots left");
}

void check_same_arc_restoration() {
    chazelle::test::DeterministicRandomGenerator random(29);
    std::size_t same_arc = 0;
    std::size_t start_turnaround = 0;
    std::size_t end_turnaround = 0;
    for (std::size_t sample = 0; sample < 24; ++sample) {
        const std::size_t count = 24 + random.next() % 24;
        const Polygon curve(
            test::random_height_vertices(random, count, 3, sample % 2 == 0 ? 1 : -1));
        test::ArcRayShooter shooter(&curve);
        test::SafeArcCutter cutter(&curve, 64);
        for (const std::size_t gamma : {std::size_t{8}, std::size_t{16}}) {
            Submap base = build_full_visibility_map(curve);
            enforce_granularity(base, curve, gamma);
            base.normalize(curve);
            for (std::size_t first = 0; first < curve.num_edges(); ++first) {
                for (std::size_t notch = 1; notch <= 3; ++notch) {
                    const std::size_t second = first + notch + 1;
                    if (second >= curve.num_edges())
                        continue;
                    auto flat = [&](std::size_t e) {
                        return curve.vertex(e).y == curve.vertex(e + 1).y;
                    };
                    if (!flat(first) || !flat(second))
                        continue;
                    Submap submap = base;
                    RestorationWork work;
                    work.brute_force_pieces = true;
                    restore_conformality(submap, curve, shooter, cutter, 64, 64, {first, second},
                                         &work);
                    submap.normalize(curve);
                    submap.check_invariants(curve);
                    assert(submap.is_conformal() &&
                           "[C91 §2.3 tex 114, §4.2 tex 373]: restoration leaves a conformal map");
                    same_arc += work.same_arc_insertions;
                    start_turnaround += work.same_arc_start_turnaround;
                    end_turnaround += work.same_arc_end_turnaround;
                }
            }
        }
    }
    assert(same_arc > 0 &&
           "[C91 §3.2 Lemma 3.3, §4.2 tex 373]: a restoration chord joins two sub-arcs of one "
           "table arc split by horizontal exit edges; this needs gamma >= 8, which refine "
           "reaches only for lambda >= 51");
    assert(start_turnaround > 0 && end_turnaround > 0 &&
           "[C91 §2.4 tex 142-144, §4.2 tex 373]: same-arc restorations on the arcs holding the "
           "start and the end turnaround are both exercised");
}

void check_piece_tip_shapes() {
    RestorationWork total;
    for (const bool flip : {false, true}) {
        chazelle::test::DeterministicRandomGenerator random(31);
        for (std::size_t sample = 0; sample < 24; ++sample) {
            const std::size_t count = 24 + random.next() % 24;
            const Polygon curve(test::random_height_vertices(
                random, count, 3, sample % 2 == 0 ? 1 : -1, flip ? -1 : 1));
            test::ArcRayShooter shooter(&curve);
            test::SafeArcCutter cutter(&curve, 3, true);
            Submap base = build_full_visibility_map(curve);
            enforce_granularity(base, curve, 16);
            base.normalize(curve);
            for (std::size_t first = 0; first < curve.num_edges(); ++first) {
                for (std::size_t notch = 1; notch <= 3; ++notch) {
                    const std::size_t second = first + notch + 1;
                    if (second >= curve.num_edges())
                        continue;
                    auto flat = [&](std::size_t e) {
                        return curve.vertex(e).y == curve.vertex(e + 1).y;
                    };
                    if (!flat(first) || !flat(second))
                        continue;
                    Submap submap = base;
                    RestorationWork work;
                    work.brute_force_pieces = true;
                    restore_conformality(submap, curve, shooter, cutter, 64, 64, {first, second},
                                         &work);
                    submap.normalize(curve);
                    submap.check_invariants(curve);
                    total.valley_start_tip_with_b += work.valley_start_tip_with_b;
                    total.valley_start_tip_without_b += work.valley_start_tip_without_b;
                    total.valley_end_tip += work.valley_end_tip;
                    total.peak_tip += work.peak_tip;
                    total.plain_tip_ends[0] += work.plain_tip_ends[0];
                    total.plain_tip_ends[1] += work.plain_tip_ends[1];
                    total.shots_at_peak_tip_outer_copy += work.shots_at_peak_tip_outer_copy;
                    total.shots_at_peak_tip_outer_copy_other_end_out +=
                        work.shots_at_peak_tip_outer_copy_other_end_out;
                    total.tip_partner_ends_other_in += work.tip_partner_ends_other_in;
                    total.tip_partner_piece_choices += work.tip_partner_piece_choices;
                    total.brute_force_span_pairs += work.brute_force_span_pairs;
                }
            }
        }
    }
    assert(total.valley_start_tip_with_b > 0 && total.valley_start_tip_without_b > 0 &&
           total.valley_end_tip > 0 && total.peak_tip > 0 && total.plain_tip_ends[0] > 0 &&
           total.plain_tip_ends[1] > 0 &&
           "[C91 §2.1 tex 72, §2.5 Lemma 2.4, §3.2 tex 246]: with full piece maps the tip chord "
           "of a piece is a ray in the piece alone, so every kind of tip end is read: plain tips "
           "on both sides, a valley starting a piece with the other end in and out of it, a "
           "valley ending a piece, and a peak");
    assert(total.tip_partner_ends_other_in > 0 && total.tip_partner_piece_choices > 0 &&
           "[C91 §2.1 tex 72, §3.2 tex 252-254]: a tested end at the inside copy of the piece's "
           "tip, with the chord's other end in the piece, takes its partner as a' and picks the "
           "same piece as a point just past d");
    assert(total.shots_at_peak_tip_outer_copy_other_end_out > 0 &&
           "[C91 §2.1 tex 72, §3.2 Lemma 3.2 tex 246]: a shot rejected at a peak tip's outer copy "
           "where the chord's other end lies outside the piece is checked against brute force");
    assert(total.shots_at_peak_tip_outer_copy > 0 &&
           "[C91 §2.1 tex 72, §3.2 Lemma 3.2 tex 246]: a stored end whose shot lands on the outer "
           "copy of a peak tip of the piece is rejected, and brute force agrees");
    assert(total.brute_force_span_pairs > 0 &&
           "[C91 §3.2 Lemma 3.2 tex 246]: span pairs with no visible point are checked against "
           "brute force");
}

void check_single_connector_arc() {
    chazelle::test::DeterministicRandomGenerator random(37);
    std::size_t single = 0;
    for (std::size_t sample = 0; sample < 24; ++sample) {
        const std::size_t count = 16 + random.next() % 16;
        const Polygon curve(
            test::random_height_vertices(random, count, 3, sample % 2 == 0 ? 1 : -1));
        test::ArcRayShooter shooter(&curve);
        test::SafeArcCutter cutter(&curve, 64);
        Submap base = build_full_visibility_map(curve);
        base.normalize(curve);
        for (std::size_t first = 0; first < curve.num_edges(); ++first) {
            if (curve.vertex(first).y != curve.vertex(first + 1).y)
                continue;
            Submap submap = base;
            RestorationWork work;
            work.brute_force_pieces = true;
            restore_conformality(submap, curve, shooter, cutter, 64, 64, {first}, &work);
            submap.normalize(curve);
            submap.check_invariants(curve);
            assert(submap.is_conformal() &&
                   "[C91 §2.3 tex 114, §4.2 tex 373]: restoration leaves a conformal map");
            single += work.single_connector_arcs;
        }
    }
    assert(single > 0 &&
           "[C91 §4.2 tex 373]: an arc that is exactly one whole exit edge is cut at it, so it "
           "counts that edge once");
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(
        argc, argv,
        {{"fixture-and-arc-end-y", check_fixture_and_arc_end_y},
         {"cutter-wrapped-partial-endpoints", check_cutter_wrapped_partial_endpoints},
         {"arc-sources", check_arc_sources},
         {"fused-region-cycle", check_fused_region_cycle},
         {"local-shoot-fused", check_local_shoot_fused},
         {"insert-chord", check_insert_chord},
         {"insert-chord-equal-x-wrap", check_insert_chord_equal_x_wrap},
         {"find-visible-point", check_find_visible_point},
         {"descent", check_descent},
         {"restore-conformality-e2e", check_restore_conformality_e2e},
         {"insert-chord-asserts", check_insert_chord_asserts},
         {"shooting-direction-all-cases", check_shooting_direction_all_cases},
         {"same-arc-restoration", check_same_arc_restoration},
         {"piece-tip-shapes", check_piece_tip_shapes},
         {"single-connector-arc", check_single_connector_arc}});
}
