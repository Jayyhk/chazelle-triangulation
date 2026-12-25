#include "merge/granularity.h"
#include "merge/oracle.h"
#include "polygon/polygon.h"
#include "submap/boundary_geometry.h"
#include "submap/submap.h"
#include "support/arc_ray_shooter.h"
#include "support/assertions.h"
#include "support/random.h"
#include "visibility/chain.h"
#include "visibility/naive_visibility.h"
#include "visibility/up_phase.h"

#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdio>
#include <vector>

using namespace chazelle;
using chazelle::test::DeterministicRandomGenerator;

namespace {

std::vector<Point> comb() {
    return {{0, 0, 0},     {2, 20, 1},   {4, 6, 2},   {6, 24, 3}, {8, 4, 4},
            {10, 22, 5},   {12, 5, 6},   {14, 26, 7}, {16, 2, 8}, {18, 23, 9},
            {20, 4.5, 10}, {22, 25, 11}, {24, 1, 12}};
}

std::vector<Point> zigzag18() {
    return {{0.0, 14.35, 0},   {1.1, 12.28, 1},   {2.4, 11.46, 2},   {3.6, 22.60, 3},
            {5.1, 37.35, 4},   {6.3, 6.76, 5},    {7.6, 38.54, 6},   {8.5, 9.75, 7},
            {10.2, 23.86, 8},  {11.4, 29.38, 9},  {12.9, 34.53, 10}, {14.1, 3.11, 11},
            {15.5, 18.42, 12}, {16.8, 27.90, 13}, {18.0, 8.02, 14},  {19.3, 31.77, 15},
            {20.7, 16.09, 16}, {22.0, 24.71, 17}};
}

void check_all_grades(const UpPhase& up) {
    for (std::size_t lam = 0; lam <= up.graded().maximum_grade(); ++lam) {
        for (std::size_t i = 0; i < up.graded().num_chains(lam); ++i) {
            const Polygon& c = up.graded().chain(lam, i);
            const Submap& s = up.chain_submap(lam, i);
            s.check_invariants(c);
            assert(s.is_conformal() && "[C91 §4.1 tex 327]: canonical ⟹ conformal");
            assert(s.is_granular(UpPhase::grade_granularity(lam), c) &&
                   "[C91 §4.1 tex 327/330]: canonical ⟹ "
                   "2^{⌈βλ⌉}-granular");
        }
    }
}

}

static void test_grade_gamma() {
    assert(UpPhase::grade_granularity(0) == 1);
    assert(UpPhase::grade_granularity(1) == 2);
    assert(UpPhase::grade_granularity(5) == 2);
    assert(UpPhase::grade_granularity(6) == 4);
    assert(UpPhase::grade_granularity(10) == 4);
    assert(UpPhase::grade_granularity(11) == 8);

    assert(UpPhase::NAIVE_MAX_GRADE == 1);
    assert(!(ceil_beta(1) < 1) && (ceil_beta(2) < 2));

    assert(canonical_granularity(1) == 1);
    assert(canonical_granularity(2) == 2);
    assert(canonical_granularity(32) == 2);
    assert(canonical_granularity(33) == 4);

    std::printf("  [PASS] grade_gamma\n");
}

static void test_naive_single_edge_vc() {
    Polygon curve({{0, 0, 0}, {1, 5, 1}});
    Submap submap = build_full_visibility_map(curve);
    submap.check_invariants(curve);
    assert(submap.is_conformal());

    std::size_t live_chords = 0;
    for (std::size_t ci = 0; ci < submap.num_chords(); ++ci) {
        const Chord& ch = submap.chord(ci);
        if (ch.dead)
            continue;
        ++live_chords;

        assert(ch.left_edge == 0 && ch.right_edge == 0);
        assert(ch.left_side != ch.right_side);
        assert(!ch.is_null_length);
        assert(ch.y_tag == 0 || ch.y_tag == 1);
    }
    assert(live_chords == 2 && "[C91 §2.1 tex 72] case 3: one chord per endpoint duplicate "
                               "pair of a single-edge curve");
    assert(submap.num_nodes() == 3 && "two wrap chords at distinct levels split the sphere into "
                                      "3 regions");

    std::printf("  [PASS] naive_single_edge_vc\n");
}

static void test_naive_small_chains() {
    Polygon curve({{0, 1, 0}, {1, 6, 1}, {2, 2, 2}});
    Submap submap = build_full_visibility_map(curve);
    submap.check_invariants(curve);
    assert(submap.is_conformal());
    assert(submap.is_semigranular(1) && "[C91 §2.3]: the full V(C) is 1-semigranular");

    bool has_null = false;
    for (std::size_t ci = 0; ci < submap.num_chords(); ++ci)
        if (!submap.chord(ci).dead && submap.chord(ci).is_null_length) {
            assert(submap.chord(ci).y_tag == 1 &&
                   "[C91 §2.1 tex 70/72]: the null chord sits at the "
                   "interior extremum's inside pair");
            has_null = true;
        }
    assert(has_null);

    Submap Sc = build_canonical_submap_naive(curve);
    Sc.check_invariants(curve);
    assert(Sc.is_conformal());
    assert(Sc.is_granular(2, curve));

    std::printf("  [PASS] naive_small_chains\n");
}

static void test_chain_grid() {
    std::vector<Point> in;
    in.reserve(7);
    for (std::size_t i = 0; i < 7; ++i)
        in.push_back({Exact(i), Exact((i * 3) % 7), i});
    GradedCurve g(in);
    assert(g.maximum_grade() == 3);
    assert(g.curve().num_vertices() == 9);
    assert(g.curve().vertex(8).x == in.back().x && g.curve().vertex(8).y == in.back().y);

    for (std::size_t lam = 0; lam <= 3; ++lam) {
        assert(g.num_chains(lam) == (std::size_t{1} << (3 - lam)));
        for (std::size_t i = 0; i < g.num_chains(lam); ++i) {
            const Polygon& c = g.chain(lam, i);
            assert(c.num_vertices() == (std::size_t{1} << lam) + 1);
            assert(c.table_offset() == i * (std::size_t{1} << lam));
        }
    }
    assert(&g.chain(3, 0) == &g.curve());

    std::printf("  [PASS] chain_grid\n");
}

static void test_up_phase_comb() {
    UpPhase up(comb());
    assert(up.graded().maximum_grade() == 4);
    check_all_grades(up);
    std::printf("  [PASS] up_phase_comb (p=%zu)\n", up.graded().maximum_grade());
}

static void test_up_phase_zigzag() {
    UpPhase up(zigzag18());
    assert(up.graded().maximum_grade() == 5);
    check_all_grades(up);
    std::printf("  [PASS] up_phase_zigzag (p=%zu)\n", up.graded().maximum_grade());
}

static void test_canonical_portion() {
    UpPhase up(zigzag18());
    const std::size_t np = up.graded().curve().num_vertices();

    struct Range {
        std::size_t a, b;
    };
    const Range ranges[] = {{3, 9}, {4, 8}, {0, 5}, {1, 16}, {5, 21}, {13, 29}, {2, 32}, {20, 32}};
    for (const Range& r : ranges) {
        assert(r.b < np);
        auto pr = up.compute_canonical_portion(r.a, r.b);
        pr.submap.check_invariants(pr.curve);
        assert(pr.submap.is_conformal() && "[C91 Lemma 4.1 tex 347]: the portion's submap is "
                                           "canonical ⟹ conformal");
        assert(pr.curve.num_vertices() == r.b - r.a + 1);
        assert(pr.curve.table_offset() == r.a);

        assert(pr.submap.is_granular(canonical_granularity(r.b - r.a), pr.curve) &&
               "[C91 §4.1 tex 327]: canonical granularity of the "
               "portion");
    }

    std::printf("  [PASS] canonical_portion\n");
}

static void test_up_phase_cutter_full_granularity_arc() {
    UpPhase up(zigzag18());
    bool saw_full_arc = false;
    for (std::size_t lam = 1; lam <= up.graded().maximum_grade(); ++lam) {
        if (ceil_beta(lam) >= lam)
            continue;
        const std::size_t gamma = UpPhase::grade_granularity(lam);
        for (std::size_t index = 0; index < up.graded().num_chains(lam); ++index) {
            const Polygon& curve = up.graded().chain(lam, index);
            const Submap& submap = up.chain_submap(lam, index);
            UpPhaseArcCutter cutter(up, submap, curve, lam);
            for (std::size_t ai = 0; ai < submap.num_arcs(); ++ai) {
                const Arc& a = submap.arc(ai);
                if (a.dead || a.edge_count != gamma || a.first_side != a.last_side)
                    continue;
                const Subarc vertex_ends =
                    test_full_subarc(curve, a.first_edge, a.first_side, a.last_edge);
                const Subarc full{a.first_edge,
                                  a.first_side,
                                  a.last_edge,
                                  a.last_side,
                                  submap.arc_start_symbolic_y(ai, curve),
                                  submap.arc_end_symbolic_y(ai, curve)};
                if (!symbolic_y_equal(full.first_y, vertex_ends.first_y) ||
                    !symbolic_y_equal(full.last_y, vertex_ends.last_y))
                    continue;
                const auto pieces = cutter.cut(ai, full);
                assert_cut_postconditions(curve, full, pieces.data(), pieces.size(),
                                          UpPhaseArcCutter::piece_count_bound(lam),
                                          UpPhaseArcCutter::piece_granularity(lam));
                std::size_t covered = 0;
                for (const ArcPiece& piece : pieces) {
                    assert(!piece.is_boundary_piece &&
                           "[C91 §4.1 tex 341]: an arc with vertex ends has no partial edge");
                    covered += piece.curve->num_edges();
                }
                assert(covered == gamma &&
                       "[C91 §4.1 tex 341]: an arc of exactly gamma edges is cut whole, its "
                       "pieces covering all gamma edges");
                saw_full_arc = true;
            }
        }
    }
    assert(saw_full_arc &&
           "[C91 §4.1 tex 341]: fixture must witness an arc of exactly gamma edges with vertex "
           "ends");

    std::printf("  [PASS] up_phase_cutter_full_granularity_arc\n");
}

static void test_up_phase_cutter() {
    UpPhase up(zigzag18());
    const std::size_t lam = 3;
    const std::size_t h = UpPhaseArcCutter::piece_granularity(lam);
    assert(h == 2 && "[C91 §4.1 tex 346]: h(γ) = 2^{⌈β⌈βλ⌉⌉} = 2 at λ = 3");
    const Polygon& curve = up.graded().chain(lam, 0);
    const Submap& submap = up.chain_submap(lam, 0);

    UpPhaseArcCutter cutter(up, submap, curve, lam);
    bool saw_semigranular_piece = false;
    for (std::size_t ai = 0; ai < submap.num_arcs(); ++ai) {
        if (submap.arc(ai).dead)
            continue;
        const Arc& a = submap.arc(ai);
        Subarc full;
        full.first_edge = a.first_edge;
        full.first_side = a.first_side;
        full.last_edge = a.last_edge;
        full.last_side = a.last_side;
        full.first_y = submap.arc_start_symbolic_y(ai, curve);
        full.last_y = submap.arc_end_symbolic_y(ai, curve);

        auto pieces = cutter.cut(ai, full);

        assert_cut_postconditions(curve, full, pieces.data(), pieces.size(),
                                  UpPhaseArcCutter::piece_count_bound(lam), h);
        assert(pieces.size() <= UpPhaseArcCutter::piece_count_bound(lam) &&
               "[C91 §4.1 tex 343-346]: at most g(γ) = O(λ) pieces");
        for (const ArcPiece& p : pieces) {
            if (p.is_boundary_piece)
                continue;
            const std::size_t grade =
                static_cast<std::size_t>(std::bit_width(p.curve->num_edges())) - 1;
            const std::size_t index = p.curve->table_offset() >> grade;
            assert(p.submap == &up.chain_submap(grade, index) &&
                   "[C91 §4.1 tex 343-346]: the cutter hands out the stored canonical map");
            assert(p.submap->is_conformal() && p.submap->is_semigranular(h) &&
                   !p.submap->tree_decomposition().empty() &&
                   "[C91 §3.0(ii)(3) tex 170 read per tex 346, §3.2 tex 246]: every non-exempt "
                   "piece carries a normal-form conformal submap of granularity at most h(γ)");
            if (grade == 0) {
                assert(p.submap->num_live_chords() == 2 && p.submap->is_granular(1, *p.curve) &&
                       !p.submap->is_granular(h, *p.curve) &&
                       "[C91 tex 121]: the canonical grade-0 map is 1-granular, so it is "
                       "h-semigranular but not h-granular");
                saw_semigranular_piece = true;
            }
        }
    }
    assert(saw_semigranular_piece &&
           "[C91 tex 121]: fixture must witness a piece whose canonical map is h-semigranular "
           "but not h-granular");

    std::printf("  [PASS] up_phase_cutter\n");
}

static void test_cut_contract_requires_semigranular_maps() {
    DeterministicRandomGenerator rng(1);
    const std::size_t n = 60 + rng.next() % 200;
    assert(n == 248);
    std::vector<Point> v;
    Exact x = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        x += rng.uniform(0.5, 2.0);
        v.push_back({x, rng.uniform(0.0, 40.0), i});
    }
    UpPhase up(v);
    assert(up.graded().maximum_grade() == 8 && up.graded().curve().num_vertices() == 257);

    const std::size_t lam = 6;
    const std::size_t h = UpPhaseArcCutter::piece_granularity(lam);
    assert(h == 2 && "[C91 §4.1 tex 346]: h(γ) = 2^{⌈β⌈βλ⌉⌉} = 2 at λ = 6");
    const Polygon& curve = up.graded().chain(2, 48);
    assert(curve.table_offset() == 192 && curve.num_edges() == 4);
    const Polygon& edge_193 = up.graded().chain(0, 193);
    const Polygon& edges_194_195 = up.graded().chain(1, 97);
    const Submap& canonical_193 = up.chain_submap(0, 193);
    const Submap& canonical_97 = up.chain_submap(1, 97);
    assert(!canonical_193.is_granular(h, edge_193) && canonical_193.is_semigranular(h) &&
           canonical_97.is_semigranular(h) &&
           "[C91 tex 121]: the canonical grade-0 map is 2-semigranular but not 2-granular");
    Submap coarse_97 = canonical_97;
    assert(enforce_granularity(coarse_97, edges_194_195, 4) > 0);
    coarse_97.normalize_after_contraction(edges_194_195);
    assert(coarse_97.is_conformal() && !coarse_97.tree_decomposition().empty() &&
           coarse_97.is_granular(4, edges_194_195) && !coarse_97.is_semigranular(h) &&
           "[C91 tex 121]: the 4-granular reset of chain(1,97) has a region heavier than h");

    const SymbolicY start = symbolic_y_of(up.graded().curve().vertex(236));
    const SymbolicY low = symbolic_y_of(curve.vertex(0));
    const SymbolicY high = symbolic_y_of(curve.vertex(1));
    assert(!symbolic_y_equal(start, low) && !symbolic_y_equal(start, high) &&
           ((symbolic_y_leq(low, start) && symbolic_y_leq(start, high)) ||
            (symbolic_y_leq(high, start) && symbolic_y_leq(start, low))) &&
           "[C91 §3.0(ii) tex 170]: alpha' starts strictly inside edge 192");
    const Subarc target{0, LEFT, 3, LEFT, start, symbolic_y_of(curve.vertex(4))};

    auto pieces_with = [&](const Submap& edges_194_195_map) {
        std::vector<ArcPiece> pieces(3);
        pieces[0].subarc = {0, LEFT, 0, LEFT, start, high};
        pieces[0].is_boundary_piece = true;
        pieces[1].subarc = {1, LEFT, 1, LEFT, high, symbolic_y_of(curve.vertex(2))};
        pieces[1].curve = &edge_193;
        pieces[1].submap = &canonical_193;
        pieces[2].subarc = {2, LEFT, 3, LEFT, symbolic_y_of(curve.vertex(2)),
                            symbolic_y_of(curve.vertex(4))};
        pieces[2].curve = &edges_194_195;
        pieces[2].submap = &edges_194_195_map;
        return pieces;
    };

    const std::vector<ArcPiece> conforming = pieces_with(canonical_97);
    assert_cut_postconditions(curve, target, conforming.data(), conforming.size(),
                              UpPhaseArcCutter::piece_count_bound(lam), h);

    const std::vector<ArcPiece> violating = pieces_with(coarse_97);
    chazelle::test::require_assertion_abort([&] {
        assert_cut_postconditions(curve, target, violating.data(), violating.size(),
                                  UpPhaseArcCutter::piece_count_bound(lam), h);
    });

    std::printf("  [PASS] cut_contract_requires_semigranular_maps\n");
}

static void assert_same_tables(const Submap& a, const Submap& b) {
    assert(a.num_arcs() == b.num_arcs() && a.num_chords() == b.num_chords() &&
           a.num_nodes() == b.num_nodes() && a.start_arc == b.start_arc &&
           a.end_arc == b.end_arc);
    for (std::size_t i = 0; i < a.num_arcs(); ++i) {
        const Arc& x = a.arc(i);
        const Arc& y = b.arc(i);
        assert(x.first_edge == y.first_edge && x.first_side == y.first_side &&
               x.last_edge == y.last_edge && x.last_side == y.last_side &&
               x.region_node == y.region_node && x.edge_count == y.edge_count &&
               x.dead == y.dead);
    }
    for (std::size_t i = 0; i < a.num_chords(); ++i) {
        const Chord& x = a.chord(i);
        const Chord& y = b.chord(i);
        assert(x.region[0] == y.region[0] && x.region[1] == y.region[1] &&
               x.left_adj.count == y.left_adj.count && x.right_adj.count == y.right_adj.count);
        for (std::size_t k = 0; k < x.left_adj.count; ++k)
            assert(x.left_adj.arcs[k] == y.left_adj.arcs[k]);
        for (std::size_t k = 0; k < x.right_adj.count; ++k)
            assert(x.right_adj.arcs[k] == y.right_adj.arcs[k]);
    }
    for (std::size_t i = 0; i < a.num_nodes(); ++i)
        assert(a.node(i).incident_chords == b.node(i).incident_chords);
}

static void test_order_preserving_reset_matches_normalize() {
    DeterministicRandomGenerator rng(1);
    const std::size_t n = 60 + rng.next() % 200;
    assert(n == 248);
    std::vector<Point> v;
    Exact x = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        x += rng.uniform(0.5, 2.0);
        v.push_back({x, rng.uniform(0.0, 40.0), i});
    }
    UpPhase up(v);
    assert(up.graded().maximum_grade() == 8 && up.graded().curve().num_vertices() == 257);

    std::size_t reset_count = 0;
    std::size_t closed_count = 0;
    for (std::size_t grade = 0; grade <= up.graded().maximum_grade(); ++grade) {
        for (std::size_t i = 0; i < up.graded().num_chains(grade); ++i) {
            const Polygon& c = up.graded().chain(grade, i);
            for (std::size_t exponent = ceil_beta(grade) + 1; exponent <= grade + 1; ++exponent) {
                Submap contracted = up.chain_submap(grade, i);
                if (enforce_granularity(contracted, c, std::size_t{1} << exponent) == 0)
                    continue;
                Submap preserved = contracted;
                preserved.normalize_after_contraction(c);
                Submap sorted = contracted;
                sorted.normalize(c);
                assert(preserved.is_normal_form(c) && sorted.is_normal_form(c) &&
                       "[C91 §2.4(iii)-(iv) tex 138-139]: both paths restore normal form");
                assert_same_tables(preserved, sorted);
                ++reset_count;
                if (preserved.num_live_chords() == 0)
                    ++closed_count;
            }
        }
    }
    assert(reset_count == 747 && closed_count == 511 &&
           "fixture covers resets that keep chords and resets that close the map");

    std::printf("  [PASS] order_preserving_reset_matches_normalize (%zu resets, %zu closed)\n",
                reset_count, closed_count);
}

static void test_up_phase_unexempted_piece_conformance() {
    DeterministicRandomGenerator rng(1);
    const std::size_t n = 60 + rng.next() % 200;
    assert(n == 248);
    std::vector<Point> v;
    Exact x = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        x += rng.uniform(0.5, 2.0);
        v.push_back({x, rng.uniform(0.0, 40.0), i});
    }
    UpPhase up(v);
    assert(up.graded().maximum_grade() == 8 && up.graded().curve().num_vertices() == 257);

    for (std::size_t i = 0; i < up.graded().num_chains(0); ++i) {
        const Polygon& c = up.graded().chain(0, i);
        const Submap& s = up.chain_submap(0, i);
        assert(s.num_live_chords() == 2 && s.is_granular(1, c) && !s.is_granular(2, c) &&
               "[C91 tex 121]: a grade-0 map is 1-granular, not 2-granular");
    }
    for (std::size_t grade = 1; grade <= 2; ++grade)
        for (std::size_t i = 0; i < up.graded().num_chains(grade); ++i) {
            const Polygon& c = up.graded().chain(grade, i);
            const Submap& s = up.chain_submap(grade, i);
            assert(s.is_granular(2, c) && !s.is_semigranular(1) &&
                   "[C91 tex 123/327]: a grade-1/2 map is 2-granular, not "
                   "1-semigranular");
        }

    const std::size_t lam = 6;
    const std::size_t gamma = UpPhase::grade_granularity(lam);
    const std::size_t h = UpPhaseArcCutter::piece_granularity(lam);
    assert(gamma == 4 && h == 2 && "[C91 §4.1 tex 341/346]: γ = 4, h(γ) = 2^{⌈β⌈βλ⌉⌉} = 2");
    const Polygon& curve = up.graded().chain(5, 2);
    assert(curve.table_offset() == 64 && curve.num_edges() == 32);
    Submap submap = up.chain_submap(5, 2);
    assert(enforce_granularity(submap, curve, gamma) > 0);
    submap.normalize_after_contraction(curve);
    submap.check_invariants(curve);
    assert(submap.is_conformal() && submap.is_granular(gamma, curve) &&
           submap.num_live_chords() == 18);

    std::size_t arc_idx = NONE;
    for (std::size_t ai = 0; ai < submap.num_arcs(); ++ai) {
        const Arc& a = submap.arc(ai);
        if (!a.dead && a.first_edge == 0 && a.first_side == LEFT && a.last_edge == 3 &&
            a.last_side == LEFT)
            arc_idx = ai;
    }
    assert(arc_idx != NONE && "[C91 §3.0 tex 166]: the input arc over local edges 0..3");

    const Polygon& whole = up.graded().curve();
    Subarc target;
    target.first_edge = 0;
    target.first_side = LEFT;
    target.last_edge = 3;
    target.last_side = LEFT;
    target.first_y = symbolic_y_of(whole.vertex(6));
    target.last_y = symbolic_y_of(curve.vertex(4));
    assert(curve.vertex(4).index == 68);
    assert(!symbolic_y_equal(target.first_y, symbolic_y_of(curve.vertex(0))) &&
           !symbolic_y_equal(target.first_y, symbolic_y_of(curve.vertex(1))) &&
           "α′ starts strictly inside edge 64");

    UpPhaseArcCutter cutter(up, submap, curve, lam);
    std::vector<ArcPiece> pieces = cutter.cut(arc_idx, target);
    assert_cut_postconditions(curve, target, pieces.data(), pieces.size(),
                              UpPhaseArcCutter::piece_count_bound(lam), h);

    assert(pieces.size() == 3);
    const ArcPiece& partial = pieces[0];
    const ArcPiece& edge_65 = pieces[1];
    const ArcPiece& edges_66_67 = pieces[2];
    assert(partial.is_boundary_piece && partial.submap == nullptr &&
           partial.subarc.first_edge == 0 && partial.subarc.last_edge == 0 &&
           symbolic_y_equal(partial.subarc.first_y, target.first_y) &&
           symbolic_y_equal(partial.subarc.last_y, symbolic_y_of(curve.vertex(1))));
    assert(!edge_65.is_boundary_piece && edge_65.subarc.first_edge == 1 &&
           edge_65.subarc.last_edge == 1 && edge_65.curve == &up.graded().chain(0, 65) &&
           edge_65.submap == &up.chain_submap(0, 65));
    assert(!edges_66_67.is_boundary_piece && edges_66_67.subarc.first_edge == 2 &&
           edges_66_67.subarc.last_edge == 3 && edges_66_67.curve == &up.graded().chain(1, 33) &&
           edges_66_67.submap == &up.chain_submap(1, 33));

    assert(!symbolic_y_equal(edge_65.subarc.first_y, target.first_y) &&
           !symbolic_y_equal(edge_65.subarc.last_y, target.last_y) &&
           "[C91 §3.0(ii)(3) tex 170]: edge 65 is not attached to an endpoint "
           "of α′");

    const Submap& s65 = up.chain_submap(0, 65);
    const Polygon& c65 = *edge_65.curve;
    assert(s65.num_live_chords() == 2 && s65.num_live_nodes() == 3);
    for (std::size_t ci = 0; ci < s65.num_chords(); ++ci) {
        if (s65.chord(ci).dead)
            continue;
        assert(chord_runs_through_infinity(c65, s65.chord(ci)) &&
               s65.simulated_contraction_weight(ci, c65) == 2);
    }
    assert(s65.is_granular(1, c65) && !s65.is_granular(2, c65) && s65.is_semigranular(2) &&
           "[C91 tex 121]: edge 65's canonical map is 1-granular, not 2-granular");

    const Submap& s33 = up.chain_submap(1, 33);
    assert(s33.is_granular(2, *edges_66_67.curve) && !s33.is_semigranular(1) &&
           "[C91 tex 123]: chain(1,33)'s canonical map is 2-granular, not 1-semigranular");

    for (std::size_t candidate = 1; candidate <= gamma; ++candidate)
        assert(
            !(s65.is_granular(candidate, c65) && s33.is_granular(candidate, *edges_66_67.curve)) &&
            "[C91 tex 121/123, tex 170 vs tex 343-346]: no single h makes both stored "
            "canonical maps h-granular, so the maps tex 346 supplies cannot all meet tex "
            "170's literal h(γ)-granularity");

    for (const ArcPiece& piece : pieces) {
        if (piece.is_boundary_piece)
            continue;
        assert(piece.submap->is_conformal() && piece.submap->is_semigranular(h) &&
               !piece.submap->tree_decomposition().empty() &&
               "[C91 §3.0(ii)(3) tex 170 read per tex 346, §3.2 tex 246]: every non-exempt "
               "piece carries a normal-form conformal submap of granularity at most h(γ)");
    }

    std::printf("  [PASS] up_phase_unexempted_piece_conformance\n");
}

static void test_double_identify_exhaustive() {
    Polygon curve(zigzag18());
    Submap submap = build_full_visibility_map(curve);
    submap.compact();
    submap.check_invariants(curve);

    auto reference = [&](std::size_t e, const SymbolicY& qy) {
        std::vector<std::size_t> out;
        for (std::size_t ai = 0; ai < submap.num_arcs(); ++ai) {
            if (submap.arc(ai).dead)
                continue;
            const Arc& a = submap.arc(ai);
            Subarc full;
            full.first_edge = a.first_edge;
            full.first_side = a.first_side;
            full.last_edge = a.last_edge;
            full.last_side = a.last_side;
            full.first_y = submap.arc_start_symbolic_y(ai, curve);
            full.last_y = submap.arc_end_symbolic_y(ai, curve);
            if (subarc_contains_point(full, curve, e, LEFT, qy, 0, curve.num_vertices() - 1) ||
                subarc_contains_point(full, curve, e, RIGHT, qy, 0, curve.num_vertices() - 1))
                out.push_back(ai);
        }
        return out;
    };

    for (std::size_t e = 0; e < curve.num_edges(); ++e) {
        SymbolicY lo = symbolic_y_of(curve.vertex(curve.edge(e).start_idx));
        SymbolicY hi = symbolic_y_of(curve.vertex(curve.edge(e).end_idx));
        if (symbolic_y_greater(lo, hi))
            std::swap(lo, hi);
        for (std::size_t v = 0; v < curve.num_vertices(); ++v) {
            SymbolicY qy = symbolic_y_of(curve.vertex(v));
            if (symbolic_y_less(qy, lo) || symbolic_y_greater(qy, hi))
                continue;

            auto res = submap.double_identify(e, qy, curve);
            auto ref = reference(e, qy);
            assert(res.count <= 6 && "[C91 §2.4 tex 144]: at most six arcs contain an edge");
            assert(res.count == ref.size() &&
                   "[C91 §2.4 tex 144]: double_identify must return EVERY "
                   "arc containing the queried edge (exhaustiveness vs the "
                   "full V(C))");
            for (std::size_t ai : ref) {
                bool found = false;
                for (std::size_t k = 0; k < res.count; ++k)
                    found = found || res.arcs[k] == ai;
                assert(found && "[C91 §2.4 tex 144]: reference arc missing from "
                                "double_identify's result");
            }
        }
    }

    std::printf("  [PASS] double_identify_exhaustive\n");
}

static void test_duplicate_raw_ys() {
    std::vector<Point> v;
    const Exact ys[] = {4, 6, 0, 7, 0, 1, 3, 7, 1, 7, 2, 5, 4, 5, 3, 2, 2, 2, 0, 7};
    Exact x = 0.0;
    for (std::size_t i = 0; i < 20; ++i) {
        x += 1.0 + 0.1 * Exact(i % 3);
        v.push_back({x, ys[i], i});
    }
    UpPhase up(v);
    assert(up.graded().maximum_grade() == 5);
    check_all_grades(up);

    const std::size_t np = up.graded().curve().num_vertices();
    struct Range {
        std::size_t a, b;
    };
    const Range ranges[] = {{0, 8}, {3, 9}, {5, 15}, {8, 16}, {2, 18}, {17, 32}, {24, 32}};
    for (const Range& r : ranges) {
        assert(r.b < np);
        auto pr = up.compute_canonical_portion(r.a, r.b);
        pr.submap.check_invariants(pr.curve);
        assert(pr.submap.is_conformal());
        assert(pr.submap.is_granular(canonical_granularity(r.b - r.a), pr.curve));
    }

    std::printf("  [PASS] duplicate_raw_ys (p=%zu)\n", up.graded().maximum_grade());
}

static void test_deep_grades_invariant_b() {
    DeterministicRandomGenerator rng(1);
    const std::size_t n = 60 + rng.next() % 200;
    assert(n == 248);
    std::vector<Point> v;
    Exact x = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        x += rng.uniform(0.5, 2.0);
        v.push_back({x, rng.uniform(0.0, 40.0), i});
    }
    UpPhase up(v);
    assert(up.graded().maximum_grade() == 8);
    check_all_grades(up);

    auto pr = up.compute_canonical_portion(208, 224);
    pr.submap.check_invariants(pr.curve);
    assert(pr.submap.is_conformal() && pr.submap.is_granular(canonical_granularity(16), pr.curve));
    auto pr2 = up.compute_canonical_portion(3, 200);
    pr2.submap.check_invariants(pr2.curve);
    assert(pr2.submap.is_conformal() &&
           pr2.submap.is_granular(canonical_granularity(197), pr2.curve));

    while (v.size() < 257) {
        x += 1.0;
        v.push_back({x, rng.uniform(0.0, 40.0), v.size()});
    }
    UpPhase historical(v);
    check_all_grades(historical);
    auto pinned = historical.compute_canonical_portion(208, 224);
    pinned.submap.check_invariants(pinned.curve);
    assert(pinned.submap.is_conformal() &&
           pinned.submap.is_granular(canonical_granularity(16), pinned.curve));

    std::printf("  [PASS] deep_grades_invariant_b (p=%zu)\n", up.graded().maximum_grade());
}

int main() {
    std::printf("[C91 §4.1 tests]:\n");

    UpPhase vertical_tail({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}, {2, 3, 3}});
    check_all_grades(vertical_tail);
    test_grade_gamma();
    test_naive_single_edge_vc();
    test_naive_small_chains();
    test_chain_grid();
    test_up_phase_comb();
    test_up_phase_zigzag();
    test_canonical_portion();
    test_up_phase_cutter();
    test_up_phase_cutter_full_granularity_arc();
    test_up_phase_unexempted_piece_conformance();
    test_order_preserving_reset_matches_normalize();
    test_cut_contract_requires_semigranular_maps();
    test_double_identify_exhaustive();
    test_duplicate_raw_ys();
    test_deep_grades_invariant_b();
    std::printf("[C91 §4.1 tests]: all passed\n");
    return 0;
}
