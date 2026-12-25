#include "merge/granularity.h"
#include "merge/merge.h"
#include "merge/ray_shooting.h"
#include "polygon/polygon.h"
#include "submap/chord_inventory.h"
#include "submap/submap.h"
#include "support/assertions.h"
#include "support/cases.h"
#include "support/comb_fixture.h"
#include "support/map_checks.h"
#include "support/oracles.h"
#include "support/pipeline_fixtures.h"
#include "support/random.h"
#include "visibility/naive_visibility.h"
#include "visibility/up_phase.h"

#include <algorithm>
#include <cassert>
#include <initializer_list>
#include <vector>

using namespace chazelle;
using chazelle::test::DeterministicRandomGenerator;
using chazelle::test::require_assertion_abort;

namespace {

Point vertex_level_point(const Polygon& curve, DeterministicRandomGenerator& rng, double x_lo,
                         double x_hi) {
    const Point& level = curve.vertex(static_cast<std::size_t>(rng.next() % curve.num_vertices()));
    return Point{rng.uniform(x_lo, x_hi), level.y, level.index};
}

void check_against_brute(const RayShootingStructure& rs, const Polygon& curve, const Point& p,
                         Side dir) {
    RayHit got = rs.shoot_toward_boundary(p, dir);
    RayHit want = naive_first_contact(curve, p, SymbolicY{p.y, p.index}, dir);
    assert(got.hit == want.hit && "[C91 Lemma 3.6 tex 310-312]: structure and brute force must "
                                  "agree on hit existence");
    if (!got.hit)
        return;
    assert(got.wrapped == want.wrapped && got.x == want.x &&
           "[C91 Lemma 3.6 tex 310-312]: structure must report the first "
           "contact in the wrap metric");

    const SymbolicY level{p.y, p.index};
    assert(got.side == want.side &&
           canonical_end_edge(curve, got.edge, got.side, level) ==
               canonical_end_edge(curve, want.edge, want.side, level) &&
           "[C91 §2 tex 47, Lemma 3.6 tex 306]: the structure reports the same first contact as "
           "brute force, up to the two names of one vertex copy");
}

struct RecursiveFixture {
    static std::vector<Point> vertices() {
        std::vector<Point> v;
        v.reserve(129);
        for (std::size_t i = 0; i < 129; ++i)
            v.push_back({Exact(i), (i % 2 ? 20.0 : 0.0) + Exact(i) / 1024.0, i});
        return v;
    }
    UpPhase up{vertices()};
    const Polygon& curve = up.graded().curve();
    const Submap& submap = up.chain_submap(up.graded().maximum_grade(), 0);
    std::size_t granularity = UpPhase::grade_granularity(up.graded().maximum_grade());
};

void check_structure_trivial_mu1() {
    Polygon curve = test::comb_curve();
    Submap submap = test::chordless_submap(curve);

    RayShootingStructure rs(submap, curve, 2 * curve.num_edges());
    assert(rs.num_faces() == 1 && "[C91 §3.4 tex 297]: the chordless submap has one face");

    DeterministicRandomGenerator rng;
    for (std::size_t v = 0; v < curve.num_vertices(); ++v) {
        check_against_brute(rs, curve, curve.vertex(v), LEFT);
        check_against_brute(rs, curve, curve.vertex(v), RIGHT);
    }
    for (int i = 0; i < 200; ++i) {
        Point p = vertex_level_point(curve, rng, -3.0, 27.0);
        check_against_brute(rs, curve, p, (i & 1) ? LEFT : RIGHT);
    }

    const Point above{5, 100, curve.vertex(curve.num_vertices() - 1).index + 1};
    RayHit h = rs.shoot_toward_boundary(above, LEFT);
    assert(!h.hit && "[C91 §2.1 tex 70]: no contact above C's y-range, here from the next vertex "
                     "of a curve continuing C");
}

void check_structure_comb() {
    test::GranularComb gc;
    const Submap& submap = gc.fx.submap;
    const Polygon& curve = gc.fx.curve;

    RayShootingStructure rs(submap, curve, gc.granularity);

    std::size_t live = submap.num_live_nodes();
    std::size_t nulls = 0;
    for (std::size_t ci = 0; ci < submap.num_chords(); ++ci)
        if (!submap.chord(ci).dead && submap.chord(ci).is_null_length)
            ++nulls;
    assert(rs.num_faces() == live - nulls &&
           "[C91 §3.4 tex 286]: empty regions have no associated faces");
    assert(rs.num_faces() > 1 && "the granular comb retains structure");

    assert(rs.vertical_line().size() == 1 &&
           "[C91 §3.4 tex 306]: exactly the apex outside-pair chord "
           "crosses the vertical line");
    {
        const auto& lc = rs.vertical_line()[0];
        assert(symbolic_y_equal(lc.y, SymbolicY{26.0, 7}) &&
               "[C91 §3.4 tex 306]: the crossing chord is at the height of the apex v7");
        assert(submap.region_weight(lc.region_above) == 0 &&
               "the region above the topmost crossing is the polar cap");
    }

    DeterministicRandomGenerator rng;
    for (std::size_t v = 0; v < curve.num_vertices(); ++v) {
        check_against_brute(rs, curve, curve.vertex(v), LEFT);
        check_against_brute(rs, curve, curve.vertex(v), RIGHT);
    }
    for (int i = 0; i < 500; ++i) {
        Point p = vertex_level_point(curve, rng, -3.0, 27.0);
        check_against_brute(rs, curve, p, (i & 1) ? LEFT : RIGHT);
    }
}

void check_structure_separator_recursion() {
    RecursiveFixture cc;
    const Submap& submap = cc.submap;
    const Polygon& curve = cc.curve;

    submap.check_invariants(curve);
    assert(submap.is_conformal() &&
           "[C91 §4.1 tex 327]: the top-grade chain submap is canonical, hence conformal");
    assert(submap.is_granular(cc.granularity, curve) &&
           "[C91 §4.1 tex 327]: the top-grade chain submap is canonical, hence granular at its "
           "grade's granularity");

    RayShootingStructure rs(submap, curve, cc.granularity);

    assert(rs.num_faces() > 4 && "the conformal comb keeps many regions (μ > μ^{2/3} leaf "
                                 "threshold)");
    assert(rs.decomposition().dstar_size >= 1 &&
           "[C91 §3.4 tex 304]: a non-leaf μ forces a nonempty D*");
    assert(rs.decomposition().num_subsets >= 2 &&
           "[C91 §3.4 tex 304]: the separator partitions G into ≥ 2 D_i");

    DeterministicRandomGenerator rng(0xC0FFEEu);
    for (std::size_t v = 0; v < curve.num_vertices(); ++v) {
        check_against_brute(rs, curve, curve.vertex(v), LEFT);
        check_against_brute(rs, curve, curve.vertex(v), RIGHT);
    }
    for (int i = 0; i < 3000; ++i) {
        Point p = vertex_level_point(curve, rng, -3.0, 131.0);
        check_against_brute(rs, curve, p, (i & 1) ? LEFT : RIGHT);
    }
}

void check_structure_no_wrapped_chords() {
    Polygon input_curve({{0, 0, 0}, {2, 3, 1}, {4, 5, 2}, {6, 2, 3}, {8, 9, 4}});
    const test::ChordlessMerge chordless(input_curve.subchain(0, 3), input_curve.subchain(2, 3));
    MergeResult res = chordless.run(chordless.input_granularity);
    chazelle::test::assert_geometric_submap(res.submap, res.curve);

    const std::size_t granularity = test::max_region_weight(res.submap);

    RayShootingStructure rs(res.submap, res.curve, granularity);
    assert(rs.num_faces() > 1 && "the merge must retain structure");
    assert(rs.vertical_line().empty() && "[C91 §2.1 tex 70]: no chord wraps ⟹ empty vertical line");
    assert(rs.region_at_infinity() != NONE && rs.region_at_infinity() < res.submap.num_nodes() &&
           !res.submap.node(rs.region_at_infinity()).dead &&
           "[C91 §3.4 tex 306]: a live polar region is elected when no "
           "chord crosses the vertical line");

    DeterministicRandomGenerator rng(0x5EEDu);
    for (std::size_t v = 0; v < res.curve.num_vertices(); ++v) {
        check_against_brute(rs, res.curve, res.curve.vertex(v), LEFT);
        check_against_brute(rs, res.curve, res.curve.vertex(v), RIGHT);
    }
    for (int i = 0; i < 2000; ++i) {
        Point p = vertex_level_point(res.curve, rng, -2.0, 10.0);
        check_against_brute(rs, res.curve, p, (i & 1) ? LEFT : RIGHT);
    }
}

void check_local_min_junction(bool mirror) {
    const Exact sign = mirror ? -1 : 1;
    Polygon input_curve(
        {{sign * 0, 1, 0}, {sign * 2, 3, 1}, {sign * 4, 2, 2}, {sign * 6, 4, 3}, {sign * 8, 7, 4}});
    assert(input_curve.is_y_extremum(2) && input_curve.previous_branch_left(2) == !mirror &&
           "[C91 §3.1 tex 191]: the junction is a minimum whose previous branch lies on the "
           "left, or on the right when mirrored");
    const test::ChordlessMerge chordless(input_curve.subchain(0, 3), input_curve.subchain(2, 3));
    MergeResult res = chordless.run(chordless.input_granularity);
    chazelle::test::assert_geometric_submap(res.submap, res.curve);

    res.submap.check_invariants(res.curve);
    assert(res.submap.is_conformal() &&
           "[C91 §3 tex 160]: the merge returns a conformal submap of V(C)");
    assert(res.submap.is_granular(chordless.input_granularity, res.curve) &&
           "[C91 §3 tex 160]: the merge returns a submap of V(C) at the requested granularity");

    const std::size_t granularity = test::max_region_weight(res.submap);
    RayShootingStructure rs(res.submap, res.curve, granularity);

    DeterministicRandomGenerator rng(0xA11CEu);
    for (std::size_t v = 0; v < res.curve.num_vertices(); ++v) {
        check_against_brute(rs, res.curve, res.curve.vertex(v), LEFT);
        check_against_brute(rs, res.curve, res.curve.vertex(v), RIGHT);
    }
    for (int i = 0; i < 2000; ++i) {
        Point p = vertex_level_point(res.curve, rng, -2.0, 10.0);
        p.x *= sign;
        check_against_brute(rs, res.curve, p, (i & 1) ? LEFT : RIGHT);
    }
}

bool same_contact(const RayHit& a, const RayHit& b) {
    return a.hit && b.hit && a.wrapped == b.wrapped && a.x == b.x && a.edge == b.edge &&
           a.side == b.side;
}

void check_target_only_oracle() {
    Polygon first_curve = test::comb_first_curve();
    Submap first_submap = test::chordless_submap(first_curve);
    test::ArcRayShooter shooter(first_submap, first_curve, 2 * first_curve.num_edges());

    const Point& p = first_curve.vertex(4);
    Subarc right_whole{6,
                       RIGHT,
                       0,
                       RIGHT,
                       symbolic_y_of(first_curve.vertex(7)),
                       symbolic_y_of(first_curve.vertex(0))};
    RayHit h = shooter.shoot(p, LEFT, 0, right_whole);
    assert(h.hit && !h.wrapped && h.edge == 0 && h.side == RIGHT && h.x == Exact{2} / 5 &&
           "[C91 §2.1 tex 70]: the minimum v4 sees the right side of edge 0 at x 2/5");

    assert(same_contact(h, naive_first_contact(first_curve, p, symbolic_y_of(p), LEFT)) &&
           "[C91 §3 tex 169]: shooting at the whole right side reports the brute-force first "
           "contact");

    Subarc left_whole{0,
                      LEFT,
                      6,
                      LEFT,
                      symbolic_y_of(first_curve.vertex(0)),
                      symbolic_y_of(first_curve.vertex(7))};
    const Point& apex_w = first_curve.vertex(1);
    h = shooter.shoot(apex_w, RIGHT, 0, left_whole);
    assert(
        h.hit && !h.wrapped && h.edge == 2 && h.side == LEFT && h.x == Exact{50} / 9 &&
        same_contact(h, naive_first_contact(first_curve, apex_w, symbolic_y_of(apex_w), RIGHT)) &&
        "[C91 §2.1 tex 70]: the outer copy of the peak v1 sees the left side of edge 2");

    Polygon curve({{0, 0, 0}, {2, 4, 1}, {4, 1, 2}, {6, 5, 3}});
    test::ArcRayShooter target_shooter(&curve);
    Subarc target{2, LEFT, 2, LEFT, symbolic_y_of(curve.vertex(2)), symbolic_y_of(curve.vertex(3))};
    const Point& peak = curve.vertex(1);
    h = target_shooter.shoot(peak, RIGHT, 0, target);
    assert(h.hit && !h.wrapped && h.edge == 2 && h.side == LEFT && h.x == Exact{11} / 2 &&
           same_contact(h, naive_first_contact(curve, peak, symbolic_y_of(peak), RIGHT)) &&
           "[C91 §2.1 tex 70]: the peak v1 sees the left side of edge 2");

    h = shooter.shoot(apex_w, LEFT, 0, right_whole);
    assert(h.hit && h.wrapped && h.edge == 6 && h.side == RIGHT &&
           same_contact(h, naive_first_contact(first_curve, apex_w, symbolic_y_of(apex_w), LEFT)) &&
           "[C91 §2.1 tex 70]: the leftward ray of the peak v1 wraps through infinity to edge 6");
}

void check_structure_preconditions() {
    require_assertion_abort([] {
        test::CombFixture fx;
        RayShootingStructure rs(fx.submap, fx.curve, 100);
    });

    require_assertion_abort([] {
        Polygon curve({{0, 0, 0}, {0, 4, 1}, {4, 5, 2}, {4, -1, 3}});
        PendingChord ch{{2.0, 42}, 0, RIGHT, 2, RIGHT, false};
        Submap submap;
        build_submap_from_chords(submap, curve, {ch});
        RayShootingStructure rs(submap, curve, 100);
    });

    require_assertion_abort([] {
        Polygon curve = test::comb_curve();
        Submap submap = test::chordless_submap(curve);
        RayShootingStructure rs(submap, curve, 1);
    });
}

Submap rebuild_in_order(const Submap& submap, const Polygon& curve, bool reversed) {
    std::vector<PendingChord> pending;
    for (std::size_t ci = 0; ci < submap.num_chords(); ++ci) {
        const Chord& c = submap.chord(ci);
        if (!c.dead)
            pending.push_back({c.symbolic_y(), c.left_edge, c.left_side, c.right_edge, c.right_side,
                               c.is_null_length});
    }
    if (reversed)
        std::reverse(pending.begin(), pending.end());
    std::vector<ChordEndpoint> endpoints;
    for (std::size_t i = 0; i < pending.size(); ++i) {
        endpoints.push_back({pending[i].left_edge_c, pending[i].left_side, pending[i].y, i, true});
        endpoints.push_back(
            {pending[i].right_edge_c, pending[i].right_side, pending[i].y, i, false});
    }
    std::sort(endpoints.begin(), endpoints.end(), [&](const auto& a, const auto& b) {
        return chord_endpoint_precedes(curve, pending, a, b);
    });
    Submap out;
    build_submap_from_ordered_chords(out, curve, pending, endpoints);
    out.normalize(curve);
    chazelle::test::assert_geometric_submap(out, curve);
    return out;
}

void assert_renumbering_invariance(const Submap& submap, const Polygon& curve,
                                   std::size_t granularity) {
    const Submap forward = rebuild_in_order(submap, curve, false);
    const Submap backward = rebuild_in_order(submap, curve, true);
    assert(forward.num_chords() == backward.num_chords() && forward.num_chords() >= 2 &&
           "fixture: both rebuilds keep every chord, at least two, so the numbering can differ");
    const Chord& a = forward.chord(0);
    const Chord& b = backward.chord(0);
    assert(!(symbolic_y_equal(a.symbolic_y(), b.symbolic_y()) && a.left_edge == b.left_edge &&
             a.left_side == b.left_side) &&
           "the two rebuilds number the chords differently");
    const RayShootingStructure first(forward, curve, granularity);
    const RayShootingStructure second(backward, curve, granularity);
    assert(first.num_faces() == second.num_faces() &&
           "[C91 §3.4 tex 286]: the faces are the nonempty regions, whatever the chord numbering");
    auto same_reply = [&](const Point& p, Side dir) {
        const RayHit x = first.shoot_toward_boundary(p, dir);
        const RayHit y = second.shoot_toward_boundary(p, dir);
        assert(x.hit == y.hit && "[C91 §3.4 tex 286-312]: ray-shooting replies do not depend on "
                                 "the chord numbering");
        if (x.hit)
            assert(x.wrapped == y.wrapped && x.x == y.x && x.edge == y.edge && x.side == y.side &&
                   "[C91 §3.4 tex 286-312]: ray-shooting replies do not depend on the chord "
                   "numbering");
        check_against_brute(second, curve, p, dir);
    };
    DeterministicRandomGenerator rng;
    for (std::size_t v = 0; v < curve.num_vertices(); ++v) {
        same_reply(curve.vertex(v), LEFT);
        same_reply(curve.vertex(v), RIGHT);
    }
    for (int i = 0; i < 300; ++i) {
        Point p = vertex_level_point(curve, rng, -3.0, 130.0);
        same_reply(p, (i & 1) ? LEFT : RIGHT);
    }
}

void check_renumbering_invariance_comb() {
    test::GranularComb gc;
    assert_renumbering_invariance(gc.fx.submap, gc.fx.curve, gc.granularity);
}

void check_renumbering_invariance_recursive() {
    RecursiveFixture cc;
    assert_renumbering_invariance(cc.submap, cc.curve, cc.granularity);
}

void check_monotone_vertex_free_arm() {
    const Polygon curve({{10, 3, 0},
                         {10, -4, 1},
                         {-10, Exact{-17} / 4, 2},
                         {-10, Exact{13} / 4, 3},
                         {-9, Exact{7} / 2, 4},
                         {-9, -3, 5},
                         {0, Exact{-7} / 2, 6},
                         {0, 0, 7},
                         {0, 2, 8},
                         {0, 5, 9},
                         {0, 10, 10}});
    const std::size_t v = 7;
    assert(!curve.is_y_extremum(v) && "fixture: v7 is a monotone vertex");
    const Submap full = build_full_visibility_map(curve);
    const SymbolicY level = symbolic_y_of(curve.vertex(v));
    std::vector<PendingChord> chords;
    for (std::size_t ci = 0; ci < full.num_chords(); ++ci) {
        const Chord& c = full.chord(ci);
        if (!c.dead && !c.is_null_length && symbolic_y_equal(c.symbolic_y(), level))
            chords.push_back(
                {c.symbolic_y(), c.left_edge, c.left_side, c.right_edge, c.right_side, false});
    }
    assert(chords.size() == 2 && "[C91 §2.1 tex 70]: the monotone vertex sends one chord each way");
    Submap submap;
    build_submap_from_chords(submap, curve, chords);
    submap.normalize(curve);
    chazelle::test::assert_geometric_submap(submap, curve);
    assert(submap.is_conformal() &&
           "[C91 §2.3 tex 114]: the submap keeping only the vertex's two chords is conformal");
    const Chord& first = submap.chord(0);
    const Chord& second = submap.chord(1);
    std::size_t shared = NONE;
    for (const std::size_t r : first.region)
        if (r == second.region[0] || r == second.region[1])
            shared = r;
    assert(shared != NONE &&
           "[C91 §2.2 tex 106]: without the arm's chords both chords of the vertex bound one "
           "region, which wraps around the free arm");
    [[maybe_unused]] bool copy_seen[2] = {false, false};
    for (std::size_t a = 0; a < submap.num_arcs(); ++a) {
        const Arc& arc = submap.arc(a);
        if (arc.region_node != shared)
            continue;
        if ((arc.first_edge == v - 1 || arc.first_edge == v) &&
            symbolic_y_equal(submap.arc_start_symbolic_y(a, curve), level))
            copy_seen[arc.first_side == LEFT ? 0 : 1] = true;
        if ((arc.last_edge == v - 1 || arc.last_edge == v) &&
            symbolic_y_equal(submap.arc_end_symbolic_y(a, curve), level))
            copy_seen[arc.last_side == LEFT ? 0 : 1] = true;
    }
    assert(copy_seen[0] && copy_seen[1] &&
           "[C91 §2.2 tex 106]: the boundary of that region visits the vertex twice, once on "
           "each copy");
    const std::size_t granularity = test::max_region_weight(submap);
    RayShootingStructure rs(submap, curve, granularity);
    for (std::size_t u = v + 1; u < curve.num_vertices(); ++u)
        for (const Side direction : {LEFT, RIGHT})
            check_against_brute(rs, curve, curve.vertex(u), direction);
    for (std::size_t u = 0; u < curve.num_vertices(); ++u)
        for (const Side direction : {LEFT, RIGHT})
            check_against_brute(rs, curve,
                                Point{Exact{1} / 2, curve.vertex(u).y, curve.vertex(u).index},
                                direction);
}

void check_extremum_tie_case(const Polygon& curve, std::size_t source, Side dir,
                             std::size_t first_arm, const Exact& pushed_y) {
    const std::size_t extremum = 2;
    const Point& p = curve.vertex(source);
    const SymbolicY level{p.y, p.index};
    assert(curve.is_y_extremum(extremum) && curve.vertex(extremum).y == p.y &&
           "fixture: the source shares the raw height of the extremum z under another tag");
    const std::size_t source_edge = source == 0 ? 0 : source - 1;
    const SymbolicY pushed{pushed_y, p.index};
    const Point moved{edge_x_at_y(curve, source_edge, pushed), pushed_y, p.index};
    const RayHit truth = naive_first_contact(curve, moved, pushed, dir, source_edge);
    assert(truth.hit && !truth.wrapped && truth.edge == first_arm &&
           "[C91 §2 tex 47]: moved off z's height to the side the tags put it, the ray meets "
           "first the arm of z on the source's side");

    const Submap submap = test::chordless_submap(curve);
    const RayShootingStructure rs(submap, curve, submap.region_weight(0));
    const RayHit got = rs.shoot_toward_boundary(p, dir);
    const RayHit naive = naive_first_contact(curve, p, level, dir, source_edge);
    for (const RayHit& hit : {got, naive})
        assert(hit.hit && !hit.wrapped && hit.x == curve.vertex(extremum).x &&
               hit.edge == truth.edge && hit.side == truth.side &&
               "[C91 §2 tex 47, Lemma 3.6 tex 306]: at z's raw height both arms of z cross at "
               "z, and the first hit is the arm the perturbed ray meets first, whatever order "
               "the region's edges are scanned in");
}

void check_own_crossing_case(const RayShootingStructure& rs, const Polygon& curve, const Point& p,
                             const SymbolicY& level, std::size_t source_edge, Side source_side,
                             bool only_own_edges) {
    const Side dir = shooting_direction(source_edge, source_side, curve);
    const RayHit got =
        rs.shoot_toward_boundary(p, dir, perturbed_x_offset(curve, level, source_edge));
    const RayHit want = naive_first_contact(curve, p, level, dir, source_edge);
    assert(got.hit && want.hit && got.x == want.x && got.wrapped == want.wrapped &&
           got.side == want.side &&
           canonical_end_edge(curve, got.edge, got.side, level) ==
               canonical_end_edge(curve, want.edge, want.side, level) &&
           "[C91 Lemma 3.6 tex 306, tex 310-312]: the structure reports the brute-force first "
           "contact from a source on the curve");
    if (!only_own_edges) {
        assert(want.edge != source_edge && want.x != p.x &&
               "[C91 §2.1 tex 70]: with other edges across the source's height, the first "
               "contact is another point of C, directly or after wrapping around");
        return;
    }
    assert(want.x == p.x &&
           "[C91 §2.1 tex 70]: no other edge reaches the source's height, so the ray returns "
           "through infinity to the source's own point");
    if (want.edge == source_edge)
        assert(want.side != source_side && want.wrapped &&
               "[C91 §2.1 tex 70, Lemma 3.6 tex 306]: the shooter's own crossing is never a hit "
               "on its own side; only the other side of the same point, reached last after the "
               "wrap, is one");
}

void check_shooter_own_crossing() {
    const Polygon curve(
        {{0, 10, 0}, {1, 9, 1}, {2, 0, 2}, {3, 5, 3}, {4, 1, 4}, {5, 6, 5}, {6, 2, 6}});
    assert(simple_open_curve(curve) && !curve.is_y_extremum(1) &&
           "fixture: the curve is simple and v1 is a monotone vertex");
    const std::size_t granularity = 2;
    Submap granular = build_full_visibility_map(curve);
    enforce_granularity(granular, curve, granularity);
    granular.normalize(curve);
    test::assert_geometric_submap(granular, curve);
    assert(granular.is_conformal() && granular.is_granular(granularity, curve) &&
           "[C91 §3.3 tex 276]: enforcing granularity on V(C) keeps it conformal and makes it "
           "granular");
    const Submap chordless = test::chordless_submap(curve);
    const RayShootingStructure with_chords(granular, curve, granularity);
    const RayShootingStructure without_chords(chordless, curve, chordless.region_weight(0));
    assert(with_chords.num_faces() > 1 && without_chords.num_faces() == 1 &&
           "[C91 §3.4 tex 286, tex 297]: the granular map has several faces, the chordless map the "
           "single face of the trivial case mu = 1");
    std::size_t own_side_reports = 0;
    for (const RayShootingStructure* rs : {&with_chords, &without_chords})
        for (const Side side : {LEFT, RIGHT}) {
            const SymbolicY mid{Exact{19} / 2, SOS_NONE};
            check_own_crossing_case(*rs, curve, Point{edge_x_at_y(curve, 0, mid), mid.y, mid.tag},
                                    mid, 0, side, true);
            const SymbolicY low{Exact{4}, SOS_NONE};
            check_own_crossing_case(*rs, curve, Point{edge_x_at_y(curve, 1, low), low.y, low.tag},
                                    low, 1, side, false);
            for (const std::size_t vertex : {std::size_t{0}, std::size_t{1}}) {
                const SymbolicY level = symbolic_y_of(curve.vertex(vertex));
                for (const std::size_t edge : {vertex == 0 ? NONE : vertex - 1, vertex})
                    if (edge != NONE)
                        check_own_crossing_case(*rs, curve, curve.vertex(vertex), level, edge, side,
                                                true);
            }
            const RayHit own =
                naive_first_contact(curve, Point{edge_x_at_y(curve, 0, mid), mid.y, mid.tag}, mid,
                                    shooting_direction(0, side, curve), 0);
            own_side_reports += own.edge == 0 && own.side == side;
        }
    assert(own_side_reports == 0 &&
           "[C91 §2.1 tex 70]: a chord is extended until it meets another point of C, so the "
           "source's own side is never reported");
}

void check_extremum_tie_scan_order() {
    const Exact delta = Exact{1} / 1024;
    for (const Exact& sign : {Exact{1}, Exact{-1}}) {
        const Polygon below_max(
            {{6 * sign, -2, 0}, {4 * sign, 0, 1}, {3 * sign, 5, 2}, {2 * sign, 0, 3}, {0, 5, 4}});
        const Polygon above_min(
            {{0, -5, 0}, {2 * sign, 0, 1}, {3 * sign, -5, 2}, {4 * sign, 0, 3}, {6 * sign, 2, 4}});
        assert(simple_open_curve(below_max) && simple_open_curve(above_min) &&
               "fixture: both curves are simple");
        const Side toward_z = sign > 0 ? RIGHT : LEFT;
        check_extremum_tie_case(below_max, 4, toward_z, 2, Exact{5} - delta);
        check_extremum_tie_case(above_min, 0, toward_z, 1, Exact{-5} + delta);
    }
}

void check_free_source_at_tied_level() {
    for (const bool mirror : {false, true}) {
        const Exact sign = mirror ? -1 : 1;
        Polygon c({{0, 0, 0}, {sign, 1, 1}, {sign * 2, 0, 2}, {sign * 4, 1, 3}});
        Submap s = build_canonical_submap_naive(c);
        chazelle::test::assert_geometric_submap(s, c);
        RayShootingStructure structure(s, c, canonical_granularity(c.num_edges()));
        test::ArcRayShooter arc_shooter(&c);
        const Point& p = c.vertex(3);
        assert(p.y == c.vertex(1).y && point_y_below(p, c.vertex(1)) &&
               "[C91 §2 tex 47]: the endpoint v3 ties the apex v1 in raw height and lies just "
               "below it under the symbolic perturbation");
        const Side direction = mirror ? RIGHT : LEFT;
        const RayHit expected = naive_first_contact(c, p, symbolic_y_of(p), direction, 2);
        assert(expected.hit && !expected.wrapped && expected.x == sign && expected.edge == 1 &&
               "[C91 §2.1 tex 70]: the chord of v3 toward the apex meets edge 1 at the apex's x, "
               "just below the apex");
        const Subarc target{1,
                            expected.side,
                            1,
                            expected.side,
                            symbolic_y_of(c.vertex(expected.side == LEFT ? 1 : 2)),
                            symbolic_y_of(c.vertex(expected.side == LEFT ? 2 : 1))};
        const RayHit hits[] = {structure.shoot_toward_boundary(p, direction),
                               arc_shooter.shoot(p, direction, 0, target)};
        for (const RayHit& hit : hits)
            assert(hit.hit && !hit.wrapped && hit.x == expected.x && hit.edge == expected.edge &&
                   hit.side == expected.side &&
                   "[C91 §3.4 tex 310-312]: the oracles agree with the first contact at a raw "
                   "height tie");
    }
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(
        argc, argv,
        {{"structure-trivial-mu1", check_structure_trivial_mu1},
         {"structure-comb", check_structure_comb},
         {"structure-separator-recursion", check_structure_separator_recursion},
         {"structure-no-wrapped-chords", check_structure_no_wrapped_chords},
         {"local-min-junction", [] { check_local_min_junction(false); }},
         {"local-min-junction-mirrored", [] { check_local_min_junction(true); }},
         {"target-only-oracle", check_target_only_oracle},
         {"renumbering-invariance-comb", check_renumbering_invariance_comb},
         {"renumbering-invariance-recursive", check_renumbering_invariance_recursive},
         {"structure-preconditions", check_structure_preconditions},
         {"monotone-vertex-free-arm", check_monotone_vertex_free_arm},
         {"extremum-tie-scan-order", check_extremum_tie_scan_order},
         {"shooter-own-crossing", check_shooter_own_crossing},
         {"free-source-at-tied-level", check_free_source_at_tied_level}});
}
