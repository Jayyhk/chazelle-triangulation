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
#include "support/pipeline_fixtures.h"
#include "visibility/naive_visibility.h"

#include <cassert>
#include <vector>

using namespace chazelle;

using chazelle::test::require_assertion_abort;

namespace {

Polygon test_polygon() {
    return Polygon({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}, {3, 3, 3}, {4, 4, 4}});
}

Polygon bend_polygon() {
    return Polygon({{0, 0, 0}, {0, 4, 1}, {4, 5, 2}, {4, -1, 3}, {8, 2, 4}});
}

Polygon mirrored_bend_polygon() {
    return Polygon({{0, 0, 0}, {0, 4, 1}, {-4, 5, 2}, {-4, -1, 3}, {-8, 2, 4}});
}

Polygon spiral_polygon() {
    return Polygon(
        {{0, 0, 0}, {0, 4, 1}, {-2, 6, 2}, {-2, -3, 3}, {4, -2, 4}, {4, 4, 5}, {6, 2, 6}});
}

bool keep_none(const Chord&) {
    return false;
}

std::size_t live_chord_at(const Submap& s, std::size_t tag, bool is_null) {
    std::size_t found = NONE;
    for (std::size_t ci = 0; ci < s.num_chords(); ++ci) {
        const Chord& c = s.chord(ci);
        if (c.dead || c.y_tag != tag || c.is_null_length != is_null)
            continue;
        assert(found == NONE && "fixture: one live chord per level and length class");
        found = ci;
    }
    assert(found != NONE && "fixture: the requested chord is live");
    return found;
}

PendingChord pending_chord(const Polygon& curve, std::size_t level_vertex, std::size_t left_edge,
                           Side left_side, std::size_t right_edge, Side right_side) {
    PendingChord p;
    p.y = symbolic_y_of(curve.vertex(level_vertex));
    p.left_edge_c = left_edge;
    p.left_side = left_side;
    p.right_edge_c = right_edge;
    p.right_side = right_side;
    return p;
}

Submap augmented_submap(const Polygon& curve, std::vector<PendingChord> chords) {
    Submap s;
    build_submap_from_chords(s, curve, std::move(chords));
    test::assert_geometric_submap(s, curve);
    return s;
}

void assert_cut_chord_end(const Polygon& curve, std::size_t junction, Side direction,
                          std::size_t edge, Side side) {
    const Polygon second = curve.subchain(junction, curve.num_vertices() - junction);
    const std::size_t last_edge = second.num_edges() - 1;
    const Point& end = second.vertex(second.num_vertices() - 1);
    const SymbolicY level = symbolic_y_of(end);
    const Point source{end.x, level.y, level.tag};
    [[maybe_unused]] const RayHit in_second =
        naive_first_contact(second, source, level, direction, last_edge);
    assert(in_second.hit && in_second.edge + junction == edge && in_second.side == side &&
           "[C91 §2.1 tex 70, §3.1 tex 233]: the end of the augmented chord is the far end of a "
           "chord of V(C2) from the end of C2");
    [[maybe_unused]] const RayHit in_curve =
        naive_first_contact(curve, source, level, direction, last_edge + junction);
    assert(in_curve.hit && in_curve.edge < junction &&
           "[C91 §3.1 tex 233]: in C that chord is cut by C1, so the fused map joins its old far "
           "end to C1 by a chord incident upon no vertex of dC");
}

void assert_same_submap(const Submap& actual, const Submap& expected) {
    assert(actual.num_live_nodes() == expected.num_live_nodes() &&
           actual.num_live_chords() == expected.num_live_chords() &&
           actual.num_arcs() == expected.num_arcs() &&
           actual.num_live_arcs() == actual.num_arcs() &&
           expected.num_live_arcs() == expected.num_arcs() &&
           "[C91 §2.2 tex 96]: the submap has the regions, chords and arcs of the expected one");
    assert(actual.start_arc == expected.start_arc && actual.end_arc == expected.end_arc &&
           "[C91 §2.4(iii) tex 138]: the same arcs pass through the endpoints of C");
    std::vector<std::size_t> region_map(actual.num_nodes(), NONE);
    std::vector<bool> region_hit(expected.num_nodes(), false);
    for (std::size_t i = 0; i < actual.num_arcs(); ++i) {
        const Arc& a = actual.arc(i);
        const Arc& b = expected.arc(i);
        assert(a.first_edge == b.first_edge && a.first_side == b.first_side &&
               a.last_edge == b.last_edge && a.last_side == b.last_side &&
               a.edge_count == b.edge_count &&
               "[C91 §2.4(iii) tex 138]: the arc-sequence tables agree entry by entry");
        if (region_map[a.region_node] == NONE) {
            assert(!region_hit[b.region_node] && "[C91 §2.2 tex 96]: regions correspond 1-1");
            region_map[a.region_node] = b.region_node;
            region_hit[b.region_node] = true;
        }
        assert(region_map[a.region_node] == b.region_node &&
               "[C91 §2.4(ii) tex 137]: every arc points to the corresponding region");
    }
    for (std::size_t n = 0; n < actual.num_nodes(); ++n) {
        if (actual.node(n).dead)
            continue;
        assert(region_map[n] != NONE &&
               actual.region_weight(n) == expected.region_weight(region_map[n]) &&
               "[C91 §2.2 tex 106]: corresponding regions have equal weights");
    }
    for (std::size_t ci = 0; ci < actual.num_chords(); ++ci) {
        const Chord& c = actual.chord(ci);
        if (c.dead)
            continue;
        bool matched = false;
        for (std::size_t cj = 0; cj < expected.num_chords() && !matched; ++cj) {
            const Chord& d = expected.chord(cj);
            if (d.dead || d.y_tag != c.y_tag || d.is_null_length != c.is_null_length ||
                d.left_edge != c.left_edge || d.left_side != c.left_side ||
                d.right_edge != c.right_edge || d.right_side != c.right_side)
                continue;
            matched = true;
            assert(((region_map[c.region[0]] == d.region[0] &&
                     region_map[c.region[1]] == d.region[1]) ||
                    (region_map[c.region[0]] == d.region[1] &&
                     region_map[c.region[1]] == d.region[0])) &&
                   c.left_adj.count == d.left_adj.count && c.right_adj.count == d.right_adj.count &&
                   "[C91 §2.4(ii) tex 137]: corresponding chords separate corresponding regions "
                   "and have the same number of adjacent arcs");
            for (std::size_t k = 0; k < c.left_adj.count; ++k)
                assert(c.left_adj.arcs[k] == d.left_adj.arcs[k] &&
                       "[C91 §2.4(ii) tex 137]: same arcs adjacent to the left end");
            for (std::size_t k = 0; k < c.right_adj.count; ++k)
                assert(c.right_adj.arcs[k] == d.right_adj.arcs[k] &&
                       "[C91 §2.4(ii) tex 137]: same arcs adjacent to the right end");
        }
        assert(matched && "[C91 §2.2 tex 96]: every chord of the submap is a chord of the "
                          "expected one");
    }
}

void assert_closed_arc(const Submap& s, std::size_t edge_count) {
    assert(s.num_live_nodes() == 1 && s.num_live_chords() == 0 && s.num_live_arcs() == 1 &&
           "[C91 §2.2 tex 96]: removing the last chord leaves one region bounded by dC");
    for (std::size_t i = 0; i < s.num_arcs(); ++i) {
        if (s.arc(i).dead)
            continue;
        assert(s.arc(i).first_side == LEFT && s.arc(i).last_side == RIGHT &&
               s.arc(i).first_edge == s.start_vertex && s.arc(i).last_edge == s.start_vertex &&
               s.arc(i).edge_count == edge_count &&
               "[C91 §2.4(iii) tex 138, §2.4 tex 142]: the closed arc is cut at the start "
               "turnaround and covers every edge of dC");
    }
}

struct ThreeRegions {
    std::size_t low;
    std::size_t middle;
    std::size_t high;
};

Submap build_3region_submap() {
    const Submap s = test::visibility_submap(
        test_polygon(), [](const Chord& c) { return c.y_tag == 1 || c.y_tag == 2; });
    test::assert_geometric_submap(s, test_polygon());
    return s;
}

ThreeRegions three_regions(const Submap& s) {
    const Chord& lower = s.chord(live_chord_at(s, 1, false));
    const Chord& upper = s.chord(live_chord_at(s, 2, false));
    assert(lower.left_edge == 0 && lower.left_side == LEFT && lower.right_edge == 1 &&
           lower.right_side == RIGHT && upper.left_edge == 1 && upper.left_side == LEFT &&
           upper.right_edge == 2 && upper.right_side == RIGHT &&
           "[C91 §2.1 tex 70, §2.4 tex 133-135]: on a y-monotone line the chords of v1 and v2 "
           "join their two companions through infinity, labelled v-1 on the LEFT and v on the "
           "RIGHT");
    const std::size_t middle =
        (lower.region[0] == upper.region[0] || lower.region[0] == upper.region[1])
            ? lower.region[0]
            : lower.region[1];
    return {lower.region[0] == middle ? lower.region[1] : lower.region[0], middle,
            upper.region[0] == middle ? upper.region[1] : upper.region[0]};
}

void check_submap_construction() {
    Submap s = build_3region_submap();

    assert(s.num_nodes() == 3 && s.num_chords() == 2 && s.num_arcs() == 4 &&
           "[C91 §2.2 tex 96]: the chords of v1 and v2 split the plane into three regions "
           "bounded by four arcs");

    s.assert_tree_property();

    const ThreeRegions r = three_regions(s);
    assert(s.node(r.low).degree() == 1 && s.node(r.middle).degree() == 2 &&
           s.node(r.high).degree() == 1 &&
           "[C91 §2.2 tex 110]: the tree of the submap is the path low, middle, high");
}

void check_check_invariants() {
    Submap s = build_3region_submap();
    s.check_invariants();
    s.check_invariants(test_polygon());
}

void check_region_weight() {
    Submap s = build_3region_submap();
    const ThreeRegions r = three_regions(s);

    assert(s.region_weight(r.low) == 2 &&
           "[C91 §2.2 tex 106]: the arc around v0 covers e0 on both sides");
    assert(s.region_weight(r.middle) == 1 &&
           "[C91 §2.2 tex 106]: each arc of the middle region covers e1 on one side");
    assert(s.region_weight(r.high) == 4 &&
           "[C91 §2.2 tex 106]: the arc around v4 covers e2 and e3 on both sides");
}

void check_remove_chord() {
    Submap s = build_3region_submap();

    auto poly = test_polygon();
    const std::size_t upper = live_chord_at(s, 2, false);
    const std::size_t weight = s.simulated_contraction_weight(upper, poly);
    const std::size_t survivor = s.remove_chord(upper, poly);

    assert(s.num_live_nodes() == 2 && s.num_live_chords() == 1 &&
           "[C91 §2.2 tex 110]: removing a chord contracts its tree edge, merging two regions");
    assert(weight == 6 && s.region_weight(survivor) == weight &&
           "[C91 §2.2 tex 96, tex 106]: both companion ends of v2 are glued, so the merged "
           "region has one six-edge arc");
    s.assert_tree_property();
    s.compact();
    s.check_invariants(poly);
    assert_same_submap(s,
                       test::visibility_submap(poly, [](const Chord& c) { return c.y_tag == 1; }));
}

void check_remove_all_chords() {
    Submap s = build_3region_submap();

    auto poly = test_polygon();
    s.remove_chord(live_chord_at(s, 1, false), poly);
    s.remove_chord(live_chord_at(s, 2, false), poly);

    s.assert_tree_property();

    assert(s.num_live_nodes() == 1 && s.num_live_chords() == 0 &&
           "[C91 §2.2 tex 110]: removing both chords contracts the tree to one node");

    s.compact();
    assert(s.num_nodes() == 1 && s.num_chords() == 0 &&
           "[C91 §2.4 tex 142]: the representation stores only the remaining region");
    assert_closed_arc(s, 8);
    assert_same_submap(s, test::visibility_submap(poly, keep_none));
}

void check_chordless_region_weight() {
    auto poly = test_polygon();
    Submap s;
    std::size_t r0 = s.add_node();
    s.start_vertex = 0;
    s.end_vertex = 4;

    Arc a;
    a.first_edge = 0;
    a.last_edge = 0;
    a.first_side = LEFT;
    a.last_side = RIGHT;
    a.region_node = r0;
    a.edge_count = 2 * 4;
    std::size_t ai = s.add_arc(a);
    assert(s.start_arc == ai && s.end_arc == ai &&
           "[C91 §2.4(iii) tex 138]: the closed arc is both endpoint arcs");
    test::assert_geometric_submap(s, poly);

    assert(s.region_weight(r0) == 8 &&
           "[C91 §2.2 tex 106]: the closed arc covers the 4 edges on both sides");
    s.check_invariants(poly);
    assert_same_submap(s, test::visibility_submap(poly, keep_none));
}

void check_remove_chord_4_adj_arcs() {
    const Polygon curve = bend_polygon();
    assert_cut_chord_end(curve, 2, RIGHT, 2, RIGHT);
    Submap s = augmented_submap(curve, {pending_chord(curve, 4, 0, RIGHT, 2, RIGHT),
                                        pending_chord(curve, 1, 1, RIGHT, 2, RIGHT),
                                        pending_chord(curve, 3, 3, RIGHT, 2, RIGHT)});
    assert(s.num_live_nodes() == 4 && s.num_arcs() == 6 &&
           "[C91 §2.2 tex 96]: three chords split the plane into four regions bounded by six "
           "arcs");

    const std::size_t augmented = live_chord_at(s, 4, false);
    const Chord& c = s.chord(augmented);
    assert(c.left_adj.count == 2 && c.right_adj.count == 2 &&
           "[C91 §2.4(ii) tex 137]: a chord incident upon no vertex of dC has four adjacent "
           "arcs");
    assert(c.left_adj.arcs[0] != c.left_adj.arcs[1] && c.left_adj.arcs[0] != c.right_adj.arcs[0] &&
           c.left_adj.arcs[0] != c.right_adj.arcs[1] && c.left_adj.arcs[1] != c.right_adj.arcs[0] &&
           c.left_adj.arcs[1] != c.right_adj.arcs[1] &&
           c.right_adj.arcs[0] != c.right_adj.arcs[1] &&
           "[C91 §2.2 tex 96]: both regions of the chord have two arcs, so the four adjacent "
           "arcs are distinct");
    const std::size_t weight = s.simulated_contraction_weight(augmented, curve);

    const std::size_t survivor = s.remove_chord(augmented, curve);

    assert(s.num_live_arcs() == 4 &&
           "[C91 §2.2 tex 94]: both mid-edge ends disappear, each glueing two arcs into one");
    assert(s.region_weight(survivor) == weight &&
           "[C91 §2.3 tex 121]: the simulated contraction weight is the weight of the region "
           "that removing the chord creates");
    s.assert_tree_property();

    s.compact();
    s.check_invariants(curve);
    assert_same_submap(s, test::visibility_submap(curve, [](const Chord& k) {
                           return !k.is_null_length &&
                                  ((k.y_tag == 1 && k.left_side == RIGHT) || k.y_tag == 3);
                       }));
}

void check_remove_chord_merge_at_vertex() {
    Submap s;
    std::size_t r0 = s.add_node();
    std::size_t r1 = s.add_node();
    s.start_vertex = 0;
    s.end_vertex = 2;

    Arc a;
    a = {};
    a.first_edge = 1;
    a.last_edge = 1;
    a.first_side = LEFT;
    a.last_side = RIGHT;
    a.region_node = r1;
    a.edge_count = 2;
    std::size_t E = s.add_arc(a);
    a = {};
    a.first_edge = 0;
    a.last_edge = 0;
    a.first_side = RIGHT;
    a.last_side = LEFT;
    a.region_node = r0;
    a.edge_count = 2;
    std::size_t start_wrap = s.add_arc(a);

    Chord c;
    c.region[0] = r0;
    c.region[1] = r1;

    c.left_adj = {{start_wrap}, 1};
    c.right_adj = {{E}, 1};

    c.left_edge = 0;
    c.right_edge = 1;
    c.left_side = LEFT;
    c.right_side = RIGHT;
    c.y = 1.0;
    c.y_tag = 1;
    s.add_chord(c);

    const Polygon poly({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}});

    s.check_invariants(poly);
    test::assert_geometric_submap(s, poly);
    assert_same_submap(s,
                       test::visibility_submap(poly, [](const Chord& k) { return k.y_tag == 1; }));

    s.remove_chord(0, poly);

    assert(s.num_live_arcs() == 1 && "[C91 §2.2 tex 96]: vertex endpoints must glue their arcs");
    assert_closed_arc(s, 4);

    s.compact();
    s.check_invariants(poly);
    assert_same_submap(s, test::visibility_submap(poly, keep_none));
}

void check_check_invariants_offset_subchain() {
    Submap s;
    std::size_t r0 = s.add_node();
    std::size_t r1 = s.add_node();
    s.start_vertex = 0;
    s.end_vertex = 2;

    Arc a;
    a = {};
    a.first_edge = 1;
    a.last_edge = 1;
    a.first_side = LEFT;
    a.last_side = RIGHT;
    a.region_node = r1;
    a.edge_count = 2;
    std::size_t E = s.add_arc(a);
    a = {};
    a.first_edge = 0;
    a.last_edge = 0;
    a.first_side = RIGHT;
    a.last_side = LEFT;
    a.region_node = r0;
    a.edge_count = 2;
    std::size_t start_wrap = s.add_arc(a);

    Chord c;
    c.region[0] = r0;
    c.region[1] = r1;
    c.left_adj = {{start_wrap}, 1};
    c.right_adj = {{E}, 1};
    c.left_edge = 0;
    c.right_edge = 1;
    c.left_side = LEFT;
    c.right_side = RIGHT;

    c.y = 2.0;
    c.y_tag = 2;
    s.add_chord(c);

    auto poly = test_polygon().subchain(1, 3);
    s.check_invariants(poly);
    test::assert_geometric_submap(s, poly);
    assert_same_submap(s,
                       test::visibility_submap(poly, [](const Chord& k) { return k.y_tag == 2; }));

    s.remove_chord(0, poly);
    assert(s.num_live_arcs() == 1 && "[C91 §2.2 tex 96]: vertex endpoints must glue their arcs");
    s.compact();
    s.check_invariants(poly);
    assert_same_submap(s, test::visibility_submap(poly, keep_none));
}

void check_remove_chord_2_adj_arcs() {
    Submap s;
    std::size_t r_main = s.add_node();
    std::size_t r_cap = s.add_node();
    s.start_vertex = 0;
    s.end_vertex = 4;

    Arc a;

    a = {};
    a.first_edge = 0;
    a.last_edge = 0;
    a.first_side = LEFT;
    a.last_side = RIGHT;
    a.region_node = r_main;
    a.edge_count = 8;
    std::size_t M = s.add_arc(a);

    a = {};
    a.first_edge = 0;
    a.last_edge = 0;
    a.first_side = RIGHT;
    a.last_side = LEFT;
    a.region_node = r_cap;
    a.edge_count = 0;
    std::size_t Z = s.add_arc(a);

    Chord c;
    c.region[0] = r_main;
    c.region[1] = r_cap;
    c.left_adj = {{Z}, 1};
    c.right_adj = {{M}, 1};
    c.left_edge = 0;
    c.right_edge = 0;
    c.left_side = LEFT;
    c.right_side = RIGHT;
    c.y = 0.0;
    c.y_tag = 0;
    s.add_chord(c);

    assert(s.start_arc == Z && s.end_arc == M &&
           "[C91 §2.4(iii) tex 138]: endpoint arcs auto-registered");

    auto poly = test_polygon();
    test::assert_geometric_submap(s, poly);
    assert_same_submap(s,
                       test::visibility_submap(poly, [](const Chord& k) { return k.y_tag == 0; }));
    s.remove_chord(0, poly);

    assert_closed_arc(s, 8);
    s.assert_tree_property();

    s.compact();
    s.check_invariants(poly);
    assert_same_submap(s, test::visibility_submap(poly, keep_none));
}

Polygon non_monotone_polygon() {
    return Polygon({{0, 0, 0}, {10, 10, 1}, {20, -5, 2}, {30, 5, 3}, {40, 15, 4}});
}

void check_remove_chord_3_adj_arcs() {
    auto poly = non_monotone_polygon();
    Submap s = test::visibility_submap(poly, [](const Chord& k) {
        return k.y_tag == 0 && k.left_side == LEFT && k.right_edge == 2;
    });
    test::assert_geometric_submap(s, poly);

    const std::size_t ci = live_chord_at(s, 0, false);
    const Chord& c = s.chord(ci);
    assert(c.left_edge == 0 && c.left_side == LEFT && c.right_edge == 2 && c.right_side == RIGHT &&
           "[C91 §2.1 tex 70]: the westward ray from the start of C wraps through infinity and "
           "hits edge 2 from the east");
    assert(c.left_adj.count == 1 && c.right_adj.count == 2 &&
           "[C91 §2.4(ii) tex 137]: a chord with one end at a vertex of dC has three adjacent "
           "arcs");
    const std::size_t start_wrap = c.left_adj.arcs[0];
    const std::size_t end_wrap = c.right_adj.arcs[0];
    assert(c.right_adj.arcs[1] == start_wrap && s.start_arc == start_wrap &&
           s.end_arc == end_wrap && s.num_arcs() == 2 &&
           "[C91 §2.4(iii) tex 138]: one arc runs from the mid-edge end around the start of C to "
           "the vertex end, the other around the end of C");

    s.remove_chord(ci, poly);

    assert_closed_arc(s, 8);
    s.assert_tree_property();
    s.compact();
    s.check_invariants(poly);
    assert_same_submap(s, test::visibility_submap(poly, keep_none));
}

void assert_single_chord_shares_arcs(const Submap& s, std::size_t ci) {
    const Chord& c = s.chord(ci);
    assert(s.num_arcs() == 2 && c.left_adj.count == 2 && c.right_adj.count == 2 &&
           c.left_adj.arcs[0] == c.right_adj.arcs[1] && c.left_adj.arcs[1] == c.right_adj.arcs[0] &&
           c.left_adj.arcs[0] != c.left_adj.arcs[1] &&
           "[C91 §2.2 tex 96, §2.4(ii) tex 137]: with one chord through no vertex of dC each "
           "region has one arc, adjacent to both ends");
}

void check_remove_chord_shared_arc_left() {
    const Polygon poly = mirrored_bend_polygon();
    assert_cut_chord_end(poly, 2, LEFT, 2, LEFT);
    Submap s = augmented_submap(poly, {pending_chord(poly, 4, 2, LEFT, 0, LEFT)});
    const std::size_t ci = live_chord_at(s, 4, false);
    assert_single_chord_shares_arcs(s, ci);
    const Arc& wrap = s.arc(s.start_arc);
    assert(s.start_arc == s.end_arc && wrap.first_side == LEFT && wrap.last_side == LEFT &&
           wrap.first_edge == 2 && wrap.last_edge == 0 &&
           "[C91 §2.4 tex 142]: the arc from edge 2 around both ends of C back to edge 0 is "
           "double-backing");

    assert(s.simulated_contraction_weight(ci, poly) == 8 &&
           "[C91 §2.3 tex 121, §2.2 tex 106]: removing the only chord leaves the closed arc over "
           "the 4 edges on both sides");

    s.remove_chord(ci, poly);
    s.assert_tree_property();
    assert_closed_arc(s, 8);

    s.compact();
    s.check_invariants(poly);
    assert_same_submap(s, test::visibility_submap(poly, keep_none));
}

void check_remove_chord_shared_arc_right() {
    const Polygon poly = bend_polygon();
    assert_cut_chord_end(poly, 2, RIGHT, 2, RIGHT);
    Submap s = augmented_submap(poly, {pending_chord(poly, 4, 0, RIGHT, 2, RIGHT)});
    const std::size_t ci = live_chord_at(s, 4, false);
    assert_single_chord_shares_arcs(s, ci);
    const Arc& wrap = s.arc(s.start_arc);
    assert(s.start_arc == s.end_arc && wrap.first_side == RIGHT && wrap.last_side == RIGHT &&
           wrap.first_edge == 0 && wrap.last_edge == 2 &&
           "[C91 §2.4 tex 142]: the double-wrap arc is both endpoint arcs");

    assert(s.simulated_contraction_weight(ci, poly) == 8 &&
           "[C91 §2.3 tex 121, §2.2 tex 106]: removing the only chord leaves the closed arc over "
           "the 4 edges on both sides");

    s.remove_chord(ci, poly);
    s.assert_tree_property();
    assert_closed_arc(s, 8);

    s.compact();
    s.check_invariants(poly);
    assert_same_submap(s, test::visibility_submap(poly, keep_none));
}

void check_remove_chord_fully_wrapped_closes() {
    const Polygon poly = spiral_polygon();
    assert_cut_chord_end(poly, 3, RIGHT, 4, LEFT);
    Submap s = augmented_submap(poly, {pending_chord(poly, 6, 0, RIGHT, 4, LEFT)});
    const std::size_t ci = live_chord_at(s, 6, false);
    assert_single_chord_shares_arcs(s, ci);
    const Arc& start_wrap = s.arc(s.start_arc);
    const Arc& end_wrap = s.arc(s.end_arc);
    assert(s.start_arc != s.end_arc && start_wrap.first_side == RIGHT &&
           start_wrap.first_edge == 0 && start_wrap.last_side == LEFT &&
           start_wrap.last_edge == 4 && end_wrap.first_side == LEFT && end_wrap.first_edge == 4 &&
           end_wrap.last_side == RIGHT && end_wrap.last_edge == 0 &&
           "[C91 §2.4(iii) tex 138]: a chord joining the two sides of C leaves one arc around "
           "each end of C");

    s.remove_chord(ci, poly);

    assert(s.num_live_nodes() == 1 && s.num_live_chords() == 0 &&
           "[C91 §2.2 tex 110]: removing the only chord leaves one region");
    assert_closed_arc(s, 12);
    s.compact();
    s.check_invariants(poly);
    assert_same_submap(s, test::visibility_submap(poly, keep_none));
}

void check_null_length_chord() {
    const Polygon poly({{0, 2, 0}, {1, 0, 1}, {2, 1, 2}});
    assert(poly.is_y_extremum(1) && "fixture: v1 is a local minimum");
    Submap s = test::visibility_submap(
        poly, [](const Chord& k) { return k.is_null_length && k.y_tag == 1; });
    test::assert_geometric_submap(s, poly);

    const Chord& c = s.chord(live_chord_at(s, 1, true));
    assert(c.left_edge == 0 && c.right_edge == 1 && c.left_side == LEFT && c.right_side == LEFT &&
           "[C91 §2.1 tex 72]: at the minimum v1 the inside copies are on the LEFT");
    const std::size_t lens = s.arc(c.right_adj.arcs[0]).region_node;
    const std::size_t W = c.left_adj.arcs[0];
    assert(s.start_arc == W && s.end_arc == W &&
           "[C91 §2.4 tex 142]: the double-wrap arc is both endpoint arcs");

    assert(s.node(lens).degree() == 1 &&
           "[C91 §2.1 tex 88]: removing the null chord would isolate its empty region, a leaf "
           "of the tree");

    assert(s.region_weight(lens) == 0 && s.arc(c.right_adj.arcs[0]).edge_count == 0 &&
           "[C91 §2.1 tex 72, §2.2 tex 106]: the null chord isolates an empty region");

    s.assert_tree_property();

    SymbolicY sy = c.symbolic_y();
    assert(sy.y == 0.0 && sy.tag == 1 &&
           "[C91 §2.1 tex 70]: the chord of v1 lies at the perturbed height of v1");

    s.remove_chord(live_chord_at(s, 1, true), poly);
    assert_closed_arc(s, 4);
    s.compact();
    s.check_invariants(poly);
    assert_same_submap(s, test::visibility_submap(poly, keep_none));
}

void check_null_length_chord_right_side() {
    const Polygon poly({{0, 0, 0}, {1, 2, 1}, {2, 1, 2}});
    assert(poly.is_y_extremum(1) && "fixture: v1 is a local maximum");
    Submap s = test::visibility_submap(
        poly, [](const Chord& k) { return k.is_null_length && k.y_tag == 1; });
    test::assert_geometric_submap(s, poly);

    const Chord& c = s.chord(live_chord_at(s, 1, true));
    assert(c.left_edge == 1 && c.right_edge == 0 && c.left_side == RIGHT && c.right_side == RIGHT &&
           "[C91 §2.1 tex 72]: at the maximum v1 the inside copies are on the RIGHT");
    const std::size_t lens = s.arc(c.right_adj.arcs[0]).region_node;
    const std::size_t W = c.left_adj.arcs[0];
    assert(s.start_arc == W && s.end_arc == W &&
           "[C91 §2.4 tex 142]: the double-wrap arc is both endpoint arcs");
    assert(s.node(lens).degree() == 1 &&
           "[C91 §2.1 tex 88]: removing the null chord would isolate its empty region, a leaf "
           "of the tree");
    assert(s.region_weight(lens) == 0 && "[C91 §2.2 tex 106]: an empty region has weight 0");
    s.assert_tree_property();

    s.remove_chord(live_chord_at(s, 1, true), poly);
    assert_closed_arc(s, 4);
    s.compact();
    s.check_invariants(poly);
    assert_same_submap(s, test::visibility_submap(poly, keep_none));
}

void check_empty_submap_fires() {
    require_assertion_abort([] {
        Submap s;
        s.assert_tree_property();
    });
}

void check_null_length_chord_mismatched_edges_fires() {
    require_assertion_abort([] {
        Submap s;
        std::size_t r0 = s.add_node();
        std::size_t r1 = s.add_node();

        Arc a;
        a = {};
        a.first_edge = 0;
        a.last_edge = 0;
        a.first_side = LEFT;
        a.last_side = LEFT;
        a.region_node = r0;
        a.edge_count = 1;
        std::size_t ai0 = s.add_arc(a);

        a = {};
        a.first_edge = 1;
        a.last_edge = 1;
        a.first_side = LEFT;
        a.last_side = LEFT;
        a.region_node = r1;
        a.edge_count = 0;
        std::size_t ai1 = s.add_arc(a);

        Chord c;
        c.region[0] = r0;
        c.region[1] = r1;
        c.left_edge = 0;
        c.right_edge = 2;
        c.left_side = LEFT;
        c.right_side = LEFT;
        c.is_null_length = true;
        c.y = 1.0;
        c.y_tag = 1;
        c.left_adj = {{ai0}, 1};
        c.right_adj = {{ai1}, 1};
        s.add_chord(c);
    });
}

void check_null_length_chord_mismatched_sides_fires() {
    require_assertion_abort([] {
        Submap s;
        std::size_t r0 = s.add_node();
        std::size_t r1 = s.add_node();

        Arc a;
        a = {};
        a.first_edge = 1;
        a.last_edge = 1;
        a.first_side = LEFT;
        a.last_side = LEFT;
        a.region_node = r0;
        a.edge_count = 1;
        std::size_t ai0 = s.add_arc(a);

        a = {};
        a.first_edge = 1;
        a.last_edge = 1;
        a.first_side = LEFT;
        a.last_side = LEFT;
        a.region_node = r1;
        a.edge_count = 0;
        std::size_t ai1 = s.add_arc(a);

        Chord c;
        c.region[0] = r0;
        c.region[1] = r1;
        c.left_edge = 0;
        c.right_edge = 1;
        c.left_side = LEFT;
        c.right_side = RIGHT;
        c.is_null_length = true;
        c.y = 1.0;
        c.y_tag = 1;
        c.left_adj = {{ai0}, 1};
        c.right_adj = {{ai1}, 1};
        s.add_chord(c);
    });
}

void check_null_length_chord_missing_y_tag_fires() {
    require_assertion_abort([] {
        Submap s;
        std::size_t r0 = s.add_node();
        std::size_t r1 = s.add_node();

        Arc a;
        a = {};
        a.first_edge = 1;
        a.last_edge = 1;
        a.first_side = LEFT;
        a.last_side = LEFT;
        a.region_node = r0;
        a.edge_count = 1;
        std::size_t ai0 = s.add_arc(a);

        a = {};
        a.first_edge = 1;
        a.last_edge = 1;
        a.first_side = LEFT;
        a.last_side = LEFT;
        a.region_node = r1;
        a.edge_count = 0;
        std::size_t ai1 = s.add_arc(a);

        Chord c;
        c.region[0] = r0;
        c.region[1] = r1;
        c.left_edge = 0;
        c.right_edge = 1;
        c.left_side = LEFT;
        c.right_side = LEFT;
        c.is_null_length = true;
        c.y = 1.0;

        c.left_adj = {{ai0}, 1};
        c.right_adj = {{ai1}, 1};
        s.add_chord(c);
    });
}

void check_null_length_chord_wrong_adj_count_fires() {
    require_assertion_abort([] {
        Submap s;
        std::size_t r0 = s.add_node();
        std::size_t r1 = s.add_node();

        Arc a;
        a = {};
        a.first_edge = 1;
        a.last_edge = 1;
        a.first_side = LEFT;
        a.last_side = LEFT;
        a.region_node = r0;
        a.edge_count = 1;
        std::size_t ai0 = s.add_arc(a);

        a = {};
        a.first_edge = 1;
        a.last_edge = 1;
        a.first_side = LEFT;
        a.last_side = LEFT;
        a.region_node = r0;
        a.edge_count = 1;
        std::size_t ai0b = s.add_arc(a);

        a = {};
        a.first_edge = 1;
        a.last_edge = 1;
        a.first_side = LEFT;
        a.last_side = LEFT;
        a.region_node = r1;
        a.edge_count = 0;
        std::size_t ai1 = s.add_arc(a);

        Chord c;
        c.region[0] = r0;
        c.region[1] = r1;
        c.left_edge = 0;
        c.right_edge = 1;
        c.left_side = LEFT;
        c.right_side = LEFT;
        c.is_null_length = true;
        c.y = 1.0;
        c.y_tag = 1;
        c.left_adj = {{ai0, ai0b}, 2};
        c.right_adj = {{ai1}, 1};
        s.add_chord(c);
    });
}

void check_wrong_edge_count_fires() {
    require_assertion_abort([] {
        Polygon poly({{0, 0, 0}, {1, 3, 1}, {2, 1, 2}, {3, 4, 3}, {4, 2, 4}});
        Submap s;
        s.add_node();
        s.start_vertex = 0;
        s.end_vertex = 4;

        Arc a;
        a = {};
        a.first_edge = 0;
        a.last_edge = 0;
        a.first_side = LEFT;
        a.last_side = RIGHT;
        a.region_node = 0;
        a.edge_count = 99;
        s.add_arc(a);

        s.check_invariants(poly);
    });
}

void check_augmented_nonvertex_level() {
    Polygon curve({{0, 0, 0}, {0, 4, 1}, {4, 5, 2}, {4, -1, 3}, {8, 2, 4}});
    PendingChord p;
    p.y = {2.0, 4};
    p.left_edge_c = 0;
    p.left_side = RIGHT;
    p.right_edge_c = 2;
    p.right_side = RIGHT;
    Submap submap;
    build_submap_from_chords(submap, curve, {p});
    submap.check_invariants(curve);
    test::assert_geometric_submap(submap, curve);
    assert(submap.num_chords() == 1 && submap.num_nodes() == 2 &&
           "[C91 §2.2 tex 92]: the augmented chord splits the plane into two regions");
    assert(submap.chord(0).left_adj.count == 2 && submap.chord(0).right_adj.count == 2 &&
           "[C91 §2.4(ii) tex 137]: a chord incident upon no vertex of dC has four adjacent "
           "arcs");
    auto ids = submap.double_identify(0, p.y, curve);
    assert(ids.count >= 2 && "[C91 §2.4 tex 144]: identify augmented endpoints");
    const std::size_t weight = submap.simulated_contraction_weight(0, curve);
    const std::size_t survivor = submap.remove_chord(0, curve);
    assert(submap.region_weight(survivor) == weight &&
           "[C91 §2.3 tex 121]: the simulated contraction weight is the weight of the region "
           "that removing the chord creates");
    submap.normalize(curve);
    submap.check_invariants(curve);
    assert(submap.num_nodes() == 1 && submap.num_chords() == 0 &&
           "[C91 §2.2 tex 110]: removing the only chord leaves one region");
}

void check_region_weight_wrap_straddle() {
    test::GranularComb cc;
    const Submap& submap = cc.fx.submap;

    bool saw_wrap = false;
    for (std::size_t r = 0; r < submap.num_nodes(); ++r) {
        if (submap.node(r).dead)
            continue;
        auto arcs = test::live_region_arcs(submap, r);
        std::size_t truth = 0;
        for (std::size_t ai : arcs) {
            truth = std::max(truth, submap.arc(ai).edge_count);
            if (submap.arc(ai).wraps())
                saw_wrap = true;
        }
        assert(submap.region_weight(r) == truth &&
               "[C91 §2.2 tex 106]: region_weight must equal the max "
               "edge_count over ALL the region's arc-structures - "
               "including double-backing ones");
    }
    assert(saw_wrap && "the conformal comb must contain a double-backing arc");
}

void check_top_vertex_wrapping_self_chord() {
    std::size_t checked = 0;
    for (const bool mirror : {false, true})
        for (std::size_t top = 1; top <= 4; ++top) {
            std::vector<Point> vertices;
            for (std::size_t i = 0; i < 6; ++i) {
                const long height = i == top ? 9 : static_cast<long>((i * 5 + 2) % 7);
                vertices.push_back({Exact{mirror ? -static_cast<long>(i) : static_cast<long>(i)},
                                    Exact{height}, i});
            }
            const Polygon curve(vertices);
            const Submap full = build_full_visibility_map(curve);
            const SymbolicY level = symbolic_y_of(curve.vertex(top));
            std::vector<PendingChord> self_chord;
            for (std::size_t ci = 0; ci < full.num_chords(); ++ci) {
                const Chord& c = full.chord(ci);
                if (c.dead || c.is_null_length || !symbolic_y_equal(c.symbolic_y(), level))
                    continue;
                assert((c.left_edge == top - 1 || c.left_edge == top) &&
                       (c.right_edge == top - 1 || c.right_edge == top) &&
                       "[C91 §2.1 tex 70]: both rays of the unique top vertex wrap through "
                       "infinity back to it");
                self_chord.push_back(
                    {c.symbolic_y(), c.left_edge, c.left_side, c.right_edge, c.right_side, false});
            }
            assert(self_chord.size() == 1 &&
                   "[C91 §2.1 tex 70]: the unique top vertex has one chord, its self-chord");
            Submap submap;
            build_submap_from_chords(submap, curve, self_chord);
            submap.normalize(curve);
            chazelle::test::assert_geometric_submap(submap, curve);
            assert(submap.num_live_chords() == 1 && submap.is_conformal() &&
                   "[C91 §2.2 tex 106]: the self-chord alone splits C's double boundary in two");
            std::size_t whole = 0;
            for (std::size_t a = 0; a < submap.num_arcs(); ++a)
                if (submap.arc(a).edge_count == 2 * curve.num_edges())
                    ++whole;
            [[maybe_unused]] const std::size_t heaviest = test::max_region_weight(submap);
            assert(whole == 1 && heaviest == 2 * curve.num_edges() &&
                   "[C91 §2.2 tex 106, §2.4 tex 142]: the arc that wraps from the top vertex "
                   "around both ends of C back to it covers all 2l edge sides of the double "
                   "boundary");
            assert(!submap.is_granular(2 * curve.num_edges(), curve) &&
                   !submap.is_semigranular(2 * curve.num_edges() - 1) &&
                   "[C91 §2.3 tex 114]: removing the self-chord leaves weight 2l, so the map is "
                   "granular at no granularity and merges never receive it");
            ++checked;
        }
}

void check_valley_empty_arc() {
    chazelle::test::DeterministicRandomGenerator random(41);
    std::size_t checked[2] = {0, 0};
    for (std::size_t sample = 0; sample < 24; ++sample) {
        const std::size_t count = 12 + random.next() % 20;
        const Polygon curve(
            test::random_height_vertices(random, count, 4, sample % 2 == 0 ? 1 : -1));
        for (const std::size_t granularity : {std::size_t{0}, std::size_t{2}}) {
            Submap submap = build_full_visibility_map(curve);
            if (granularity != 0)
                enforce_granularity(submap, curve, granularity);
            submap.normalize(curve);
            for (std::size_t v = 1; v + 1 < curve.num_vertices(); ++v) {
                const SymbolicY level = symbolic_y_of(curve.vertex(v));
                if (!curve.is_y_extremum(v) ||
                    !symbolic_y_less(level, symbolic_y_of(curve.vertex(v - 1))))
                    continue;
                std::size_t departures = 0;
                for (std::size_t ci = 0; ci < submap.num_chords(); ++ci) {
                    const Chord& c = submap.chord(ci);
                    if (c.dead || c.is_null_length || !symbolic_y_equal(c.symbolic_y(), level))
                        continue;
                    for (const std::size_t edge : {c.left_edge, c.right_edge})
                        if (edge == v - 1 || edge == v)
                            ++departures;
                }
                if (departures < 2)
                    continue;
                bool empty_arc = false;
                for (std::size_t a = 0; a < submap.num_arcs(); ++a) {
                    const Arc& arc = submap.arc(a);
                    empty_arc =
                        empty_arc ||
                        (arc.edge_count == 0 && (arc.first_edge == v - 1 || arc.first_edge == v) &&
                         symbolic_y_equal(submap.arc_start_symbolic_y(a, curve), level) &&
                         symbolic_y_equal(submap.arc_end_symbolic_y(a, curve), level));
                }
                assert(empty_arc &&
                       "[C91 §2.1 tex 72, §2.2 tex 106]: the region just below a local minimum "
                       "whose two chords are both kept has an empty arc at the vertex");
                ++checked[granularity == 0 ? 0 : 1];
            }
        }
    }
    assert(checked[0] > 0 && checked[1] > 0 &&
           "[C91 §2.1 tex 72]: minima with both chords are checked in full and 2-granular maps");
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(
        argc, argv,
        {{"submap-construction", check_submap_construction},
         {"check-invariants", check_check_invariants},
         {"region-weight", check_region_weight},
         {"remove-chord", check_remove_chord},
         {"remove-all-chords", check_remove_all_chords},
         {"chordless-region-weight", check_chordless_region_weight},
         {"remove-chord-4-adj-arcs", check_remove_chord_4_adj_arcs},
         {"remove-chord-merge-at-vertex", check_remove_chord_merge_at_vertex},
         {"check-invariants-offset-subchain", check_check_invariants_offset_subchain},
         {"remove-chord-2-adj-arcs", check_remove_chord_2_adj_arcs},
         {"remove-chord-3-adj-arcs", check_remove_chord_3_adj_arcs},
         {"remove-chord-shared-arc-left", check_remove_chord_shared_arc_left},
         {"remove-chord-shared-arc-right", check_remove_chord_shared_arc_right},
         {"remove-chord-fully-wrapped-closes", check_remove_chord_fully_wrapped_closes},
         {"null-length-chord", check_null_length_chord},
         {"null-length-chord-right-side", check_null_length_chord_right_side},
         {"empty-submap-fires", check_empty_submap_fires},
         {"null-length-chord-mismatched-edges-fires",
          check_null_length_chord_mismatched_edges_fires},
         {"null-length-chord-mismatched-sides-fires",
          check_null_length_chord_mismatched_sides_fires},
         {"null-length-chord-missing-y-tag-fires", check_null_length_chord_missing_y_tag_fires},
         {"null-length-chord-wrong-adj-count-fires", check_null_length_chord_wrong_adj_count_fires},
         {"wrong-edge-count-fires", check_wrong_edge_count_fires},
         {"augmented-nonvertex-level", check_augmented_nonvertex_level},
         {"region-weight-wrap-straddle", check_region_weight_wrap_straddle},
         {"top-vertex-wrapping-self-chord", check_top_vertex_wrapping_self_chord},
         {"valley-empty-arc", check_valley_empty_arc}});
}
