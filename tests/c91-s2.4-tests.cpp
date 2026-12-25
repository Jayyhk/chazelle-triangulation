#include "polygon/polygon.h"
#include "submap/boundary_geometry.h"
#include "submap/chord_inventory.h"
#include "submap/submap.h"
#include "support/assertions.h"
#include "support/cases.h"
#include "support/comb_fixture.h"
#include "support/curves.h"
#include "support/map_checks.h"
#include "support/pipeline_fixtures.h"
#include "visibility/naive_visibility.h"
#include "visibility/up_phase.h"

#include <algorithm>
#include <cassert>
#include <vector>

using chazelle::test::require_assertion_abort;

using namespace chazelle;

namespace {

Polygon test_polygon() {
    return Polygon({{0, 0, 0}, {1, 3, 1}, {2, 1, 2}, {3, 4, 3}, {4, 2, 4}});
}

Polygon mirrored_prefix() {
    return Polygon({{0, 0, 0}, {-1, 3, 1}, {-2, 1, 2}});
}

std::size_t find_arc(const Submap& s, std::size_t first_edge, Side first_side,
                     std::size_t last_edge, Side last_side, std::size_t edge_count) {
    std::size_t found = NONE;
    for (std::size_t i = 0; i < s.num_arcs(); ++i) {
        const Arc& a = s.arc(i);
        if (a.dead || a.first_edge != first_edge || a.first_side != first_side ||
            a.last_edge != last_edge || a.last_side != last_side || a.edge_count != edge_count)
            continue;
        assert(found == NONE && "[C91 §2.4 tex 133]: the arc-structure is unique in this submap");
        found = i;
    }
    assert(found != NONE && "[C91 §2.4 tex 133]: the expected arc-structure exists");
    return found;
}

std::vector<std::size_t> sorted_arcs(const Submap::DoubleIdentifyResult& r) {
    std::vector<std::size_t> v(r.begin(), r.end());
    std::sort(v.begin(), v.end());
    return v;
}

std::vector<std::size_t> arcs_with_end_at_vertex_on_edge(const Submap& s, const Polygon& curve,
                                                         std::size_t vertex, std::size_t edge) {
    const SymbolicY y = symbolic_y_of(curve.vertex(vertex));
    std::vector<std::size_t> v;
    for (std::size_t i = 0; i < s.num_arcs(); ++i) {
        const Arc& a = s.arc(i);
        if ((a.first_edge == edge && symbolic_y_equal(s.arc_start_symbolic_y(i, curve), y)) ||
            (a.last_edge == edge && symbolic_y_equal(s.arc_end_symbolic_y(i, curve), y)))
            v.push_back(i);
    }
    return v;
}

std::size_t count_zero_length(const Submap& s, const Polygon& curve,
                              const std::vector<std::size_t>& arcs) {
    std::size_t n = 0;
    for (std::size_t ai : arcs)
        if (s.arc(ai).edge_count == 0 && !s.arc(ai).wraps() &&
            symbolic_y_equal(s.arc_start_symbolic_y(ai, curve), s.arc_end_symbolic_y(ai, curve)))
            ++n;
    return n;
}

Submap make_chordless(const Polygon& poly, std::size_t end_vertex) {
    Submap s;
    s.add_node();
    s.start_vertex = 0;
    s.end_vertex = end_vertex;
    Arc a;
    a.first_edge = 0;
    a.last_edge = 0;
    a.first_side = LEFT;
    a.last_side = RIGHT;
    a.region_node = 0;
    a.edge_count = 2 * end_vertex;
    std::size_t ai = s.add_arc(a);
    assert(s.start_arc == ai && s.end_arc == ai &&
           "[C91 §2.4(iii) tex 138]: the closed arc is both endpoint arcs");
    test::assert_geometric_submap(s, poly);
    return s;
}

void check_double_identify_simple() {
    auto poly = test_polygon();
    Submap s = make_chordless(poly, 1);

    auto result = s.double_identify(0, {0.0, 0}, poly);
    assert(result.count == 1 && result.arcs[0] == 0 &&
           "[C91 §2.4 tex 144]: with no chord the single closed arc passes through q");
}

void check_double_identify_multi_edge() {
    auto poly = test_polygon();
    Submap s = make_chordless(poly, 4);

    auto r = s.double_identify(2, {1.5, 0}, poly);
    assert(r.count == 1 && r.arcs[0] == 0 &&
           "[C91 §2.4 tex 144]: with no chord the single closed arc passes through q");

    r = s.double_identify(0, {0.0, 0}, poly);
    assert(r.count == 1 && r.arcs[0] == 0 &&
           "[C91 §2.4 tex 144]: with no chord the single closed arc passes through q");

    require_assertion_abort([&] { (void)s.double_identify(5, {0.0, 0}, poly); });
}

void check_double_identify_same_edge() {
    const Polygon poly = mirrored_prefix();
    Submap s = test::visibility_submap(poly, [](const Chord& c) { return c.is_null_length; });
    test::assert_geometric_submap(s, poly);
    assert(s.num_chords() == 1 && s.chord(0).y_tag == 1 && s.chord(0).left_edge == 0 &&
           s.chord(0).left_side == LEFT && s.chord(0).right_edge == 1 &&
           s.chord(0).right_side == LEFT &&
           "[C91 §2.1 tex 72]: the only null-length chord of V(C) joins the two left copies of "
           "the maximum v1");

    const std::size_t N = find_arc(s, 1, LEFT, 1, LEFT, 0);
    const std::size_t W = find_arc(s, 1, LEFT, 0, LEFT, 2 * 2);
    assert(s.arc(N).region_node != s.arc(W).region_node &&
           "[C91 §2.1 tex 84]: the null-length chord isolates an empty region");
    assert(s.start_arc == W && s.end_arc == W &&
           "[C91 §2.4 tex 142]: the double-wrap arc is both endpoint arcs");

    auto r = s.double_identify(1, {poly.vertex(1).y, 1}, poly);
    assert(r.count == 2 && sorted_arcs(r) == arcs_with_end_at_vertex_on_edge(s, poly, 1, 1) &&
           sorted_arcs(r) == std::vector<std::size_t>({std::min(N, W), std::max(N, W)}) &&
           "[C91 §2.4 tex 144]: on e1 the zero-length arc and the double-wrap arc pass through v1");
}

void check_endpoint_pointers() {
    auto poly = test_polygon();
    Submap s = make_chordless(poly, 2);

    assert(s.start_arc == 0 && s.end_arc == 0 && s.start_vertex == 0 && s.end_vertex == 2 &&
           "[C91 §2.4(iii) tex 138]: the endpoints of C are identified in the input table and by "
           "the arcs passing through them");

    s.check_invariants();
    test::assert_geometric_submap(s, poly);
}

void check_arc_sequence_ordering() {
    const Polygon poly = test_polygon();
    Submap s = test::visibility_submap(poly, [](const Chord& c) {
        return (c.y_tag == 1 && c.left_edge == 1 && c.left_side == LEFT && c.right_edge == 2 &&
                c.right_side == LEFT && !c.is_null_length) ||
               (c.y_tag == 2 && c.left_edge == 0 && c.left_side == RIGHT && c.right_edge == 1 &&
                c.right_side == RIGHT && !c.is_null_length);
    });
    test::assert_geometric_submap(s, poly);
    assert(s.num_chords() == 2 && s.num_arcs() == 4 &&
           "[C91 §2.2 tex 96]: the chords from v1 to e2 and from v2 to e0 split C into 3 regions");

    struct ExpectedArc {
        std::size_t first_edge;
        Side first_side;
        std::size_t last_edge;
        Side last_side;
        std::size_t edge_count;
    };
    const ExpectedArc expected[4] = {{1, LEFT, 2, LEFT, 2},
                                     {2, LEFT, 2, RIGHT, 4},
                                     {1, RIGHT, 0, RIGHT, 2},
                                     {0, RIGHT, 0, LEFT, 2}};
    auto check_table = [&](const Submap& m) {
        for (std::size_t i = 0; i < 4; ++i) {
            const Arc& a = m.arc(i);
            assert(a.first_edge == expected[i].first_edge &&
                   a.first_side == expected[i].first_side && a.last_edge == expected[i].last_edge &&
                   a.last_side == expected[i].last_side && a.edge_count == expected[i].edge_count &&
                   "[C91 §2.4(iii) tex 138]: the arc-sequence table follows the clockwise "
                   "traversal of the double boundary: v1 to e2, e2 around v4 to v2, v2 to e0, e0 "
                   "around v0 to v1");
        }
        assert(m.start_arc == 3 && m.end_arc == 1 && m.arc(3).wraps_start() &&
               m.arc(1).wraps_end() &&
               "[C91 §2.4(iii) tex 138]: the endpoint pointers name the arcs through v0 and v4");
        assert(m.arc(1).region_node == m.arc(3).region_node &&
               m.arc(0).region_node != m.arc(1).region_node &&
               m.arc(2).region_node != m.arc(1).region_node &&
               m.arc(0).region_node != m.arc(2).region_node &&
               "[C91 §2.2 tex 96]: the two pockets and the region through both endpoints");
    };
    check_table(s);

    s.normalize(poly);
    assert(s.is_normal_form(poly) &&
           "[C91 §2.4 tex 133-139]: the conformal submap is in normal form");
    check_table(s);
}

void check_double_identify_extremum() {
    {
        const Polygon poly({{0, 0, 0}, {1, 1, 1}, {2, 0.5, 2}, {3, 1.5, 3}});
        Submap s = build_full_visibility_map(poly);
        test::assert_geometric_submap(s, poly);
        const SymbolicY q = symbolic_y_of(poly.vertex(1));
        const auto on_e0 = sorted_arcs(s.double_identify(0, q, poly));
        const auto on_e1 = sorted_arcs(s.double_identify(1, q, poly));
        assert(on_e0 == arcs_with_end_at_vertex_on_edge(s, poly, 1, 0) &&
               on_e1 == arcs_with_end_at_vertex_on_edge(s, poly, 1, 1) && on_e0.size() == 3 &&
               on_e1.size() == 3 &&
               "[C91 §2.4 tex 144]: each edge at the local maximum v1 carries three of the arcs "
               "through v1");
        std::vector<std::size_t> all = on_e0;
        all.insert(all.end(), on_e1.begin(), on_e1.end());
        std::sort(all.begin(), all.end());
        assert(std::adjacent_find(all.begin(), all.end()) == all.end() &&
               all.size() == Submap::DoubleIdentifyResult::MAX &&
               count_zero_length(s, poly, all) == 2 &&
               "[C91 §2.4 tex 144]: six arcs pass through a local extremum of C, two of which "
               "are of zero length");
    }
    {
        const Polygon poly = mirrored_prefix();
        Submap s = test::visibility_submap(poly, [](const Chord& c) { return c.y_tag == 1; });
        test::assert_geometric_submap(s, poly);
        assert(s.num_chords() == 2 &&
               "[C91 §2.1 tex 72]: the maximum v1 has a chord of nonzero length and a null-length "
               "chord");

        const std::size_t N = find_arc(s, 1, LEFT, 1, LEFT, 0);
        const std::size_t arc2 = find_arc(s, 1, LEFT, 1, RIGHT, 2 * 1);
        const std::size_t Z = find_arc(s, 0, RIGHT, 0, RIGHT, 0);
        const std::size_t arc1 = find_arc(s, 0, RIGHT, 0, LEFT, 2 * 1);
        assert(s.start_arc == arc1 && s.end_arc == arc2 &&
               "[C91 §2.4(iii) tex 138]: the endpoint pointers name the arcs through v0 and v2");

        const SymbolicY q = symbolic_y_of(poly.vertex(1));
        auto rl = s.double_identify(1, q, poly);
        assert(
            sorted_arcs(rl) == std::vector<std::size_t>({std::min(N, arc2), std::max(N, arc2)}) &&
            sorted_arcs(rl) == arcs_with_end_at_vertex_on_edge(s, poly, 1, 1) &&
            "[C91 §2.4 tex 144]: on e1 the zero-length arc and the arc around v2 pass through v1");
        auto rr = s.double_identify(0, q, poly);
        assert(
            sorted_arcs(rr) == std::vector<std::size_t>({std::min(Z, arc1), std::max(Z, arc1)}) &&
            sorted_arcs(rr) == arcs_with_end_at_vertex_on_edge(s, poly, 1, 0) &&
            "[C91 §2.4 tex 144]: on e0 the zero-length arc and the arc around v0 pass through v1");
        assert(rl.count + rr.count <= Submap::DoubleIdentifyResult::MAX &&
               "[C91 §2.4 tex 144]: at most six arcs pass through a point");
    }
}

void check_double_identify_miss() {
    auto poly = test_polygon();
    Submap s = make_chordless(poly, 1);

    require_assertion_abort([&] { (void)s.double_identify(5, {0.0, 0}, poly); });
}

void check_check_invariants_polygon_positive() {
    auto poly = test_polygon();
    Submap s = make_chordless(poly, 4);
    s.check_invariants(poly);
    test::assert_geometric_submap(s, poly);
}

Polygon run_polygon() {
    return Polygon({{0, 0, 0}, {1, 10, 1}, {2, 1, 2}, {3, 8, 3}, {4, 4, 4}, {5, 2, 5}});
}

Submap build_run_submap(bool swap_p2_p3) {
    Submap s;
    std::size_t r0 = s.add_node();
    std::size_t r1 = s.add_node();
    std::size_t r2 = s.add_node();
    std::size_t r3 = s.add_node();
    s.start_vertex = 0;
    s.end_vertex = 5;

    Arc a;
    auto mk = [&](std::size_t fe, Side fs, std::size_t le, Side ls, std::size_t region,
                  std::size_t ec) {
        a = {};
        a.first_edge = fe;
        a.first_side = fs;
        a.last_edge = le;
        a.last_side = ls;
        a.region_node = region;
        a.edge_count = ec;
        return s.add_arc(a);
    };

    std::size_t P1 = mk(1, LEFT, 1, LEFT, r1, 1);
    std::size_t P2 = NONE, P3 = NONE;
    if (swap_p2_p3) {
        P3 = mk(1, LEFT, 2, LEFT, r3, 2);
        P2 = mk(1, LEFT, 1, LEFT, r2, 1);
    } else {
        P2 = mk(1, LEFT, 1, LEFT, r2, 1);
        P3 = mk(1, LEFT, 2, LEFT, r3, 2);
    }
    std::size_t P2b = mk(2, LEFT, 2, LEFT, r2, 1);
    std::size_t P1b = mk(2, LEFT, 2, LEFT, r1, 1);

    std::size_t W = mk(3, LEFT, 1, LEFT, r0, 2 + 5 + 2);

    Chord c;

    c = {};
    c.region[0] = r0;
    c.region[1] = r1;
    c.left_edge = 1;
    c.left_side = LEFT;
    c.left_adj = {{W, P1}, 2};
    c.right_edge = 2;
    c.right_side = LEFT;
    c.right_adj = {{P1b}, 1};
    c.y = 8.0;
    c.y_tag = 3;
    s.add_chord(c);

    c = {};
    c.region[0] = r1;
    c.region[1] = r2;
    c.left_edge = 1;
    c.left_side = LEFT;
    c.left_adj = {{P1, P2}, 2};
    c.right_edge = 2;
    c.right_side = LEFT;
    c.right_adj = {{P2b, P1b}, 2};
    c.y = 4.0;
    c.y_tag = 4;
    s.add_chord(c);

    c = {};
    c.region[0] = r2;
    c.region[1] = r3;
    c.left_edge = 1;
    c.left_side = LEFT;
    c.left_adj = {{P2, P3}, 2};
    c.right_edge = 2;
    c.right_side = LEFT;
    c.right_adj = {{P3, P2b}, 2};
    c.y = 2.0;
    c.y_tag = 5;
    s.add_chord(c);

    assert(s.start_arc == W && s.end_arc == W &&
           "[C91 §2.4 tex 142]: the double-wrap arc is both endpoint arcs");
    return s;
}

void check_check_invariants_polygon_size_3_run() {
    auto poly = run_polygon();
    Submap s = build_run_submap(false);
    s.check_invariants(poly);
    test::assert_geometric_submap(s, poly);
}

void check_check_invariants_polygon_wrapped_arc() {
    Polygon poly({{0, 0, 0}, {1, 1, 1}, {2, 0, 2}});

    Submap s;
    s.add_node();
    s.start_vertex = 0;
    s.end_vertex = 2;

    Arc a;
    a.first_edge = 0;
    a.last_edge = 0;
    a.first_side = LEFT;
    a.last_side = RIGHT;
    a.region_node = 0;
    a.edge_count = 2 * 2;
    std::size_t ai0 = s.add_arc(a);
    assert(s.start_arc == ai0 && s.end_arc == ai0 &&
           "[C91 §2.4(iii) tex 138]: the closed arc is both endpoint arcs");

    s.check_invariants(poly);
    test::assert_geometric_submap(s, poly);
}

void check_non_monotonic_run_fires() {
    require_assertion_abort([] {
        auto poly = run_polygon();
        Submap s = build_run_submap(true);
        s.check_invariants(poly);
    });
}

void check_base_numbering(const Polygon& curve, std::size_t expected_nulls) {
    std::vector<PendingChord> chords = test::pending_chords(build_full_visibility_map(curve));
    for (PendingChord& chord : chords)
        canonicalize_chord(chord, curve);
    [[maybe_unused]] const std::size_t nulls = test::assert_normal_form_numbering(curve, chords);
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

void check_double_identify_on_merged(bool dup_ys) {
    test::DeterministicRandomGenerator rng(17);
    UpPhase up(test::random_walk_vertices(rng, 50, dup_ys));

    const Polygon& c = up.graded().chain(up.graded().maximum_grade(), 0);
    Submap s = up.chain_submap(up.graded().maximum_grade(), 0);
    s.compact();

    test::assert_double_identify_exhaustive(s, c);
}

void check_normalize_repairs_table() {
    test::CombRig rig;
    auto& fx = rig.fx;
    std::size_t arcs_before = fx.submap.num_arcs();

    restore_conformality(fx.submap, fx.curve, rig.oracles);
    assert(fx.submap.num_arcs() > arcs_before && "§3.2 appends split arc halves");

    {
        require_assertion_abort([] {
            test::CombRig r2;
            restore_conformality(r2.fx.submap, r2.fx.curve, r2.oracles);
            (void)r2.fx.submap.double_identify(3, SymbolicY{6.0, 2}, r2.fx.curve);
        });
    }

    fx.submap.normalize(fx.curve);
    chazelle::test::assert_geometric_submap(fx.submap, fx.curve);
    test::assert_double_identify_exhaustive(fx.submap, fx.curve);

    fx.submap.normalize(fx.curve);
    fx.submap.check_invariants(fx.curve);
}

void check_double_identify_exhaustive() {
    Polygon curve(test::zigzag18_vertices());
    Submap submap = build_full_visibility_map(curve);
    submap.compact();
    submap.check_invariants(curve);
    test::assert_double_identify_exhaustive(submap, curve);
}

void check_full_map_chord_end_labels() {
    Polygon curve({{0, 0, 0}, {1, 2, 1}, {2, 4, 2}, {3, 1, 3}});
    assert(!curve.is_y_extremum(1) && curve.is_y_extremum(2) &&
           "fixture: v1 is a monotone vertex and v2 a local maximum");
    assert(is_inside_companion(curve, 1, RIGHT, 2) && is_inside_companion(curve, 2, RIGHT, 2) &&
           "fixture: the inside of the turn at the maximum v2 is on the right sides of e1 and e2");
    Submap submap = build_full_visibility_map(curve);
    submap.check_invariants(curve);
    test::assert_geometric_submap(submap, curve);

    std::size_t left_chord = NONE, right_chord = NONE, null_chord = NONE, outer_chord = NONE;
    for (std::size_t ci = 0; ci < submap.num_chords(); ++ci) {
        const Chord& c = submap.chord(ci);
        if (c.y_tag == 1)
            (c.left_side == LEFT ? left_chord : right_chord) = ci;
        if (c.y_tag == 2)
            (c.is_null_length ? null_chord : outer_chord) = ci;
    }
    assert(left_chord != NONE && right_chord != NONE && null_chord != NONE && outer_chord != NONE &&
           "[C91 §2.1 tex 72]: the monotone v1 has a chord at each companion, and the maximum v2 a "
           "null chord on the inside of the turn and a chord from the outside pair");

    const Chord& l = submap.chord(left_chord);
    assert(l.left_edge == 0 && l.left_side == LEFT && l.right_edge == 2 && l.right_side == LEFT &&
           "[C91 §2.4 tex 133-135]: the LEFT end at non-extremum vertex 1 is on (v-1, LEFT)");

    const Chord& r = submap.chord(right_chord);
    assert(r.left_edge == 1 && r.left_side == RIGHT && r.right_edge == 2 && r.right_side == RIGHT &&
           "[C91 §2.4 tex 133-135]: the RIGHT end at non-extremum vertex 1 is on (v, RIGHT)");

    const Chord& n = submap.chord(null_chord);
    assert(n.left_edge == 2 && n.right_edge == 1 && n.left_side == RIGHT && n.right_side == RIGHT &&
           "[C91 §2.1 tex 72]: the null chord at the maximum joins (v, RIGHT) and (v-1, RIGHT)");
    assert(submap.region_weight(n.region[1]) == 0 &&
           submap.arc(n.right_adj.arcs[0]).edge_count == 0 &&
           "[C91 §2.1 tex 72]: the lens arc of a null chord covers no edge");

    const Chord& o = submap.chord(outer_chord);
    assert(o.left_edge == 1 && o.left_side == LEFT && o.right_edge == 2 && o.right_side == LEFT &&
           shooting_direction(o.left_edge, o.left_side, curve) == LEFT &&
           shooting_direction(o.right_edge, o.right_side, curve) == RIGHT &&
           "[C91 §2.1 tex 72]: at the maximum the westward departure is on the arriving cell");
    assert(submap.arc(o.right_adj.arcs[0]).edge_count == 0 &&
           "[C91 §2.1 tex 72]: the arc between the two outer departures covers no edge");
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(
        argc, argv,
        {{"double-identify-simple", check_double_identify_simple},
         {"double-identify-multi-edge", check_double_identify_multi_edge},
         {"double-identify-same-edge", check_double_identify_same_edge},
         {"endpoint-pointers", check_endpoint_pointers},
         {"arc-sequence-ordering", check_arc_sequence_ordering},
         {"double-identify-extremum", check_double_identify_extremum},
         {"double-identify-miss", check_double_identify_miss},
         {"check-invariants-polygon-positive", check_check_invariants_polygon_positive},
         {"check-invariants-polygon-size-3-run", check_check_invariants_polygon_size_3_run},
         {"check-invariants-polygon-wrapped-arc", check_check_invariants_polygon_wrapped_arc},
         {"non-monotonic-run-fires", check_non_monotonic_run_fires},
         {"full-map-numbering", check_full_map_numbering},
         {"double-identify-on-merged", [] { check_double_identify_on_merged(false); }},
         {"double-identify-on-merged-dup-ys", [] { check_double_identify_on_merged(true); }},
         {"normalize-repairs-table", check_normalize_repairs_table},
         {"double-identify-exhaustive", check_double_identify_exhaustive},
         {"full-map-chord-end-labels", check_full_map_chord_end_labels}});
}
