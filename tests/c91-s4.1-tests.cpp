#include "merge/fusion.h"
#include "merge/granularity.h"
#include "merge/oracle.h"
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
#include "visibility/chain.h"
#include "visibility/naive_visibility.h"
#include "visibility/up_phase.h"

#include <algorithm>
#include <bit>
#include <cassert>
#include <vector>

using namespace chazelle;
using chazelle::test::DeterministicRandomGenerator;

namespace {

std::vector<Point> random_248_vertices(DeterministicRandomGenerator& rng) {
    const std::size_t n = 60 + rng.next() % 200;
    assert(n == 248 && "fixture: seed 1 draws n = 60 + next() % 200 = 248, which tex 316 pads to "
                       "2^8 + 1 = 257 vertices");
    return test::random_walk_vertices(rng, n);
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

void check_grade_gamma() {
    assert(UpPhase::grade_granularity(0) == 1 &&
           "[C91 §4.1 tex 327]: a grade-lambda canonical map is 2^ceil(lambda/5)-granular");
    assert(UpPhase::grade_granularity(1) == 2 &&
           "[C91 §4.1 tex 327]: a grade-lambda canonical map is 2^ceil(lambda/5)-granular");
    assert(UpPhase::grade_granularity(5) == 2 &&
           "[C91 §4.1 tex 327]: a grade-lambda canonical map is 2^ceil(lambda/5)-granular");
    assert(UpPhase::grade_granularity(6) == 4 &&
           "[C91 §4.1 tex 327]: a grade-lambda canonical map is 2^ceil(lambda/5)-granular");
    assert(UpPhase::grade_granularity(10) == 4 &&
           "[C91 §4.1 tex 327]: a grade-lambda canonical map is 2^ceil(lambda/5)-granular");
    assert(UpPhase::grade_granularity(11) == 8 &&
           "[C91 §4.1 tex 327]: a grade-lambda canonical map is 2^ceil(lambda/5)-granular");

    assert(UpPhase::NAIVE_MAX_GRADE == 1 &&
           "[C91 §4.1 tex 333]: only the early grades 0 and 1 are processed naively");
    assert(!(ceil_beta(1) < 1) && (ceil_beta(2) < 2) &&
           "[C91 §4.1 tex 341]: Lemma 4.1 needs ceil(beta lambda) < lambda, which fails at grade 1 "
           "and holds from grade 2");

    assert(canonical_granularity(1) == 1 &&
           "[C91 §4.1 tex 327]: a canonical map of m edges is 2^ceil(beta ceil(log m))-granular");
    assert(canonical_granularity(2) == 2 &&
           "[C91 §4.1 tex 327]: a canonical map of m edges is 2^ceil(beta ceil(log m))-granular");
    assert(canonical_granularity(32) == 2 &&
           "[C91 §4.1 tex 327]: a canonical map of m edges is 2^ceil(beta ceil(log m))-granular");
    assert(canonical_granularity(33) == 4 &&
           "[C91 §4.1 tex 327]: a canonical map of m edges is 2^ceil(beta ceil(log m))-granular");
}

void check_naive_small_chains() {
    Polygon curve({{0, 1, 0}, {1, 6, 1}, {2, 2, 2}});
    Submap submap = build_full_visibility_map(curve);
    submap.check_invariants(curve);
    assert(submap.is_conformal() &&
           "[C91 §2.3 tex 114]: no node of a visibility tree has degree above 4, so V(C) is "
           "conformal");
    assert(submap.is_semigranular(1) && "[C91 §2.3]: the full V(C) is 1-semigranular");

    bool has_null = false;
    for (std::size_t ci = 0; ci < submap.num_chords(); ++ci)
        if (!submap.chord(ci).dead && submap.chord(ci).is_null_length) {
            assert(submap.chord(ci).y_tag == 1 &&
                   "[C91 §2.1 tex 70/72]: the null chord sits at the "
                   "interior extremum's inside pair");
            has_null = true;
        }
    assert(has_null &&
           "[C91 §2.1 tex 72]: the interior extremum v1 gives V(C) a null-length chord");

    Submap Sc = build_canonical_submap_naive(curve);
    Sc.check_invariants(curve);
    assert(Sc.is_conformal() && "[C91 §4.1 tex 327]: the naive canonical map is conformal");
    assert(Sc.is_granular(2, curve) &&
           "[C91 §4.1 tex 327]: the naive canonical map of 2 edges is 2^ceil(beta ceil(log 2)) = "
           "2-granular");
}

void check_up_phase_comb() {
    UpPhase up(test::comb_vertices());
    assert(up.graded().maximum_grade() == 4 &&
           "fixture: the 13-vertex comb pads to 2^4 + 1 = 17 vertices (tex 316), so p = 4");
    check_all_grades(up);
}

void check_up_phase_zigzag() {
    UpPhase up(test::zigzag18_vertices());
    assert(up.graded().maximum_grade() == 5 &&
           "fixture: the 18-vertex zigzag pads to 2^5 + 1 = 33 vertices (tex 316), so p = 5");
    check_all_grades(up);
}

void check_canonical_portion() {
    UpPhase up(test::zigzag18_vertices());
    const std::size_t np = up.graded().curve().num_vertices();

    struct Range {
        std::size_t a, b;
    };
    const Range ranges[] = {{3, 9}, {4, 8}, {0, 5}, {1, 16}, {5, 21}, {13, 29}, {2, 32}, {20, 32}};
    for (const Range& r : ranges) {
        assert(r.b < np && "fixture: every portion lies within the padded curve");
        auto pr = up.compute_canonical_portion(r.a, r.b);
        pr.submap.check_invariants(pr.curve);
        assert(pr.submap.is_conformal() && "[C91 Lemma 4.1 tex 347]: the portion's submap is "
                                           "canonical ⟹ conformal");
        assert(pr.curve.num_vertices() == r.b - r.a + 1 &&
               "[C91 Lemma 4.1 tex 336]: the portion D is v_a, ..., v_b");
        assert(pr.curve.table_offset() == r.a &&
               "[C91 Lemma 4.1 tex 336]: the portion D starts at v_a of the input table");

        assert(pr.submap.is_granular(canonical_granularity(r.b - r.a), pr.curve) &&
               "[C91 §4.1 tex 327]: canonical granularity of the "
               "portion");
    }
    assert(up.chordless_merge_inputs() > 0 &&
           "[C91 §2.2 tex 119-120, §3.1 tex 179-199]: a short portion is granular with no chord, "
           "and the merges that build canonical portions take such a chordless map as input");
}

void check_up_phase_cutter_full_granularity_arc() {
    UpPhase up(test::zigzag18_vertices());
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
                    test::full_subarc(curve, a.first_edge, a.first_side, a.last_edge);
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
}

void check_up_phase_cutter() {
    UpPhase up(test::zigzag18_vertices());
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
}

void check_cut_contract_requires_semigranular_maps() {
    DeterministicRandomGenerator rng(1);
    std::vector<Point> v = random_248_vertices(rng);
    UpPhase up(v);
    assert(up.graded().maximum_grade() == 8 && up.graded().curve().num_vertices() == 257 &&
           "fixture: the 248-vertex curve pads to 2^8 + 1 = 257 vertices (tex 316), so p = 8");

    const std::size_t lam = 6;
    const std::size_t h = UpPhaseArcCutter::piece_granularity(lam);
    assert(h == 2 && "[C91 §4.1 tex 346]: h(γ) = 2^{⌈β⌈βλ⌉⌉} = 2 at λ = 6");
    const Polygon& curve = up.graded().chain(2, 48);
    assert(curve.table_offset() == 192 && curve.num_edges() == 4 &&
           "fixture: grade-2 chain 48 spans edges 192 to 195");
    const Polygon& edge_193 = up.graded().chain(0, 193);
    const Polygon& edges_194_195 = up.graded().chain(1, 97);
    const Submap& canonical_193 = up.chain_submap(0, 193);
    const Submap& canonical_97 = up.chain_submap(1, 97);
    assert(!canonical_193.is_granular(h, edge_193) && canonical_193.is_semigranular(h) &&
           canonical_97.is_semigranular(h) &&
           "[C91 tex 121]: the canonical grade-0 map is 2-semigranular but not 2-granular");
    Submap coarse_97 = canonical_97;
    assert(enforce_granularity(coarse_97, edges_194_195, 4) > 0 &&
           "fixture: resetting chain(1, 97) to granularity 4 removes at least one chord");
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
}

void assert_same_tables(const Submap& a, const Submap& b) {
    assert(a.num_arcs() == b.num_arcs() && a.num_chords() == b.num_chords() &&
           a.num_nodes() == b.num_nodes() && a.start_arc == b.start_arc && a.end_arc == b.end_arc &&
           "[C91 §2.4(i)-(iii) tex 136-138]: both normalizations give tables of the same size and "
           "the same curve-endpoint arcs");
    for (std::size_t i = 0; i < a.num_arcs(); ++i) {
        const Arc& x = a.arc(i);
        const Arc& y = b.arc(i);
        assert(x.first_edge == y.first_edge && x.first_side == y.first_side &&
               x.last_edge == y.last_edge && x.last_side == y.last_side &&
               x.region_node == y.region_node && x.edge_count == y.edge_count && x.dead == y.dead &&
               "[C91 §2.4(iii) tex 138]: both normalizations store the same arc-sequence table");
    }
    for (std::size_t i = 0; i < a.num_chords(); ++i) {
        const Chord& x = a.chord(i);
        const Chord& y = b.chord(i);
        assert(x.region[0] == y.region[0] && x.region[1] == y.region[1] &&
               x.left_adj.count == y.left_adj.count && x.right_adj.count == y.right_adj.count &&
               "[C91 §2.4(ii) tex 137]: both normalizations give each chord the same regions and "
               "adjacent arcs");
        for (std::size_t k = 0; k < x.left_adj.count; ++k)
            assert(x.left_adj.arcs[k] == y.left_adj.arcs[k] &&
                   "[C91 §2.4(ii) tex 137]: both normalizations give each chord the same regions "
                   "and adjacent arcs");
        for (std::size_t k = 0; k < x.right_adj.count; ++k)
            assert(x.right_adj.arcs[k] == y.right_adj.arcs[k] &&
                   "[C91 §2.4(ii) tex 137]: both normalizations give each chord the same regions "
                   "and adjacent arcs");
    }
    for (std::size_t i = 0; i < a.num_nodes(); ++i)
        assert(a.node(i).incident_chords == b.node(i).incident_chords &&
               "[C91 §2.4(i) tex 136]: both normalizations give the same tree adjacency");
}

void check_order_preserving_reset_matches_normalize() {
    DeterministicRandomGenerator rng(1);
    std::vector<Point> v = random_248_vertices(rng);
    UpPhase up(v);
    assert(up.graded().maximum_grade() == 8 && up.graded().curve().num_vertices() == 257 &&
           "fixture: the 248-vertex curve pads to 2^8 + 1 = 257 vertices (tex 316), so p = 8");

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
    assert(closed_count > 0 && closed_count < reset_count &&
           "fixture covers resets that keep chords and resets that close the map");
}

void check_up_phase_unexempted_piece_conformance() {
    DeterministicRandomGenerator rng(1);
    std::vector<Point> v = random_248_vertices(rng);
    UpPhase up(v);
    assert(up.graded().maximum_grade() == 8 && up.graded().curve().num_vertices() == 257 &&
           "fixture: the 248-vertex curve pads to 2^8 + 1 = 257 vertices (tex 316), so p = 8");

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
    assert(curve.table_offset() == 64 && curve.num_edges() == 32 &&
           "fixture: grade-5 chain 2 spans edges 64 to 95");
    Submap submap = up.chain_submap(5, 2);
    assert(enforce_granularity(submap, curve, gamma) > 0 &&
           "fixture: resetting chain(5, 2) to granularity gamma = 4 removes at least one chord");
    submap.normalize_after_contraction(curve);
    submap.check_invariants(curve);
    assert(submap.is_conformal() && submap.is_granular(gamma, curve) &&
           "[C91 §4.1 tex 339, §3.3 tex 276]: resetting a canonical map to gamma keeps it "
           "conformal and makes it gamma-granular");
    assert(submap.num_live_chords() > 0 &&
           "fixture: the reset map keeps exit chords, so its arcs are proper pieces of the chain");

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
    assert(curve.vertex(4).index == 68 && "fixture: local vertex 4 of chain(5, 2) is v_68");
    assert(!symbolic_y_equal(target.first_y, symbolic_y_of(curve.vertex(0))) &&
           !symbolic_y_equal(target.first_y, symbolic_y_of(curve.vertex(1))) &&
           "α′ starts strictly inside edge 64");

    UpPhaseArcCutter cutter(up, submap, curve, lam);
    std::vector<ArcPiece> pieces = cutter.cut(arc_idx, target);
    assert_cut_postconditions(curve, target, pieces.data(), pieces.size(),
                              UpPhaseArcCutter::piece_count_bound(lam), h);

    assert(
        pieces.size() == 3 &&
        "[C91 §4.1 tex 341]: alpha' over edges 64 to 67, starting inside edge 64, splits into "
        "the partial edge 64, the grade-0 chain of edge 65 and the grade-1 chain of edges 66-67");
    const ArcPiece& partial = pieces[0];
    const ArcPiece& edge_65 = pieces[1];
    const ArcPiece& edges_66_67 = pieces[2];
    assert(
        partial.is_boundary_piece && partial.submap == nullptr && partial.subarc.first_edge == 0 &&
        partial.subarc.last_edge == 0 && symbolic_y_equal(partial.subarc.first_y, target.first_y) &&
        symbolic_y_equal(partial.subarc.last_y, symbolic_y_of(curve.vertex(1))) &&
        "[C91 §4.1 tex 343]: the partial edge 64 is a single-edge piece with no submap, from the "
        "start of alpha' to v_65");
    assert(!edge_65.is_boundary_piece && edge_65.subarc.first_edge == 1 &&
           edge_65.subarc.last_edge == 1 && edge_65.curve == &up.graded().chain(0, 65) &&
           edge_65.submap == &up.chain_submap(0, 65) &&
           "[C91 §4.1 tex 341]: edge 65 is the grade-0 chain 65 with its stored canonical map");
    assert(
        !edges_66_67.is_boundary_piece && edges_66_67.subarc.first_edge == 2 &&
        edges_66_67.subarc.last_edge == 3 && edges_66_67.curve == &up.graded().chain(1, 33) &&
        edges_66_67.submap == &up.chain_submap(1, 33) &&
        "[C91 §4.1 tex 341]: edges 66-67 are the grade-1 chain 33 with its stored canonical map");

    assert(!symbolic_y_equal(edge_65.subarc.first_y, target.first_y) &&
           !symbolic_y_equal(edge_65.subarc.last_y, target.last_y) &&
           "[C91 §3.0(ii)(3) tex 170]: edge 65 is not attached to an endpoint "
           "of α′");

    const Submap& s65 = up.chain_submap(0, 65);
    const Polygon& c65 = *edge_65.curve;
    assert(s65.num_live_chords() == 2 && s65.num_live_nodes() == 3 &&
           "[C91 §2.1 tex 70]: the visibility map of one edge has one wrapping chord per endpoint, "
           "so 2 chords and 3 regions");
    for (std::size_t ci = 0; ci < s65.num_chords(); ++ci) {
        if (s65.chord(ci).dead)
            continue;
        assert(chord_runs_through_infinity(c65, s65.chord(ci)) &&
               s65.simulated_contraction_weight(ci, c65) == 2 &&
               "[C91 §2.1 tex 70, §2.3 tex 121]: each chord of the one-edge map wraps through "
               "infinity, and contracting it gives a region of weight 2");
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
}

void check_duplicate_raw_ys() {
    std::vector<Point> v;
    const Exact ys[] = {4, 6, 0, 7, 0, 1, 3, 7, 1, 7, 2, 5, 4, 5, 3, 2, 2, 2, 0, 7};
    Exact x = 0.0;
    for (std::size_t i = 0; i < 20; ++i) {
        x += 1.0 + 0.1 * Exact(i % 3);
        v.push_back({x, ys[i], i});
    }
    UpPhase up(v);
    assert(up.graded().maximum_grade() == 5 &&
           "fixture: 20 vertices pad to 2^5 + 1 = 33 vertices (tex 316), so p = 5");
    check_all_grades(up);

    const std::size_t np = up.graded().curve().num_vertices();
    struct Range {
        std::size_t a, b;
    };
    const Range ranges[] = {{0, 8}, {3, 9}, {5, 15}, {8, 16}, {2, 18}, {17, 32}, {24, 32}};
    for (const Range& r : ranges) {
        assert(r.b < np && "fixture: every portion lies within the padded curve");
        auto pr = up.compute_canonical_portion(r.a, r.b);
        pr.submap.check_invariants(pr.curve);
        assert(pr.submap.is_conformal() &&
               "[C91 Lemma 4.1 tex 336]: the portion's submap is canonical, hence conformal");
        assert(pr.submap.is_granular(canonical_granularity(r.b - r.a), pr.curve) &&
               "[C91 §4.1 tex 327]: canonical granularity of the portion");
    }
}

void check_deep_grades_invariant_b() {
    DeterministicRandomGenerator rng(1);
    std::vector<Point> v = random_248_vertices(rng);
    UpPhase up(v);
    assert(up.graded().maximum_grade() == 8 &&
           "fixture: the 248-vertex curve pads to 2^8 + 1 = 257 vertices (tex 316), so p = 8");
    check_all_grades(up);

    auto pr = up.compute_canonical_portion(208, 224);
    pr.submap.check_invariants(pr.curve);
    assert(
        pr.submap.is_conformal() && pr.submap.is_granular(canonical_granularity(16), pr.curve) &&
        "[C91 Lemma 4.1 tex 336, §4.1 tex 327]: the portion's submap is canonical: conformal and "
        "2^ceil(beta ceil(log m))-granular");
    auto pr2 = up.compute_canonical_portion(3, 200);
    pr2.submap.check_invariants(pr2.curve);
    assert(
        pr2.submap.is_conformal() &&
        pr2.submap.is_granular(canonical_granularity(197), pr2.curve) &&
        "[C91 Lemma 4.1 tex 336, §4.1 tex 327]: the portion's submap is canonical: conformal and "
        "2^ceil(beta ceil(log m))-granular");

    Exact x = v.back().x;
    while (v.size() < 257) {
        x += 1.0;
        v.push_back({x, rng.uniform(0.0, 40.0), v.size()});
    }
    UpPhase unpadded(v);
    check_all_grades(unpadded);
    auto unpadded_portion = unpadded.compute_canonical_portion(208, 224);
    unpadded_portion.submap.check_invariants(unpadded_portion.curve);
    assert(
        unpadded_portion.submap.is_conformal() &&
        unpadded_portion.submap.is_granular(canonical_granularity(16), unpadded_portion.curve) &&
        "[C91 Lemma 4.1 tex 336, §4.1 tex 327]: the portion's submap is canonical: conformal and "
        "2^ceil(beta ceil(log m))-granular");
}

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

struct Copy {
    std::size_t edge;
    Side side;
};

std::vector<Copy> departure_copies(const Polygon& curve, std::size_t vertex) {
    std::vector<Copy> copies;
    for (const std::size_t edge :
         {vertex == 0 ? NONE : vertex - 1, vertex == curve.num_edges() ? NONE : vertex})
        if (edge != NONE)
            for (const Side side : {LEFT, RIGHT})
                if (!is_inside_companion(curve, edge, side, vertex))
                    copies.push_back({edge, side});
    return copies;
}

Subarc arc_subarc(const Submap& submap, std::size_t arc, const Polygon& curve) {
    const Arc& a = submap.arc(arc);
    return Subarc{a.first_edge,
                  a.first_side,
                  a.last_edge,
                  a.last_side,
                  submap.arc_start_symbolic_y(arc, curve),
                  submap.arc_end_symbolic_y(arc, curve)};
}

std::vector<std::size_t> regions_holding(const Submap& submap, const Polygon& curve,
                                         std::size_t edge, Side side, const SymbolicY& level) {
    std::vector<std::size_t> regions;
    for (std::size_t arc = 0; arc < submap.num_arcs(); ++arc) {
        const std::size_t region = submap.arc(arc).region_node;
        if (!submap.arc(arc).dead && submap.arc(arc).edge_count > 0 &&
            subarc_contains_point(arc_subarc(submap, arc, curve), curve, edge, side, level,
                                  submap.start_vertex, submap.end_vertex) &&
            std::find(regions.begin(), regions.end(), region) == regions.end())
            regions.push_back(region);
    }
    return regions;
}

void check_up_phase_tip_facing_copy() {
    UpPhase up(test::zigzag18_vertices());
    assert(up.graded().maximum_grade() == 5 &&
           "fixture: the 18-vertex zigzag pads to 2^5 + 1 = 33 vertices (tex 316), so p = 5");
    std::size_t structure_replies = 0;
    std::size_t oracle_replies[2][2][2] = {};
    std::size_t region_replies[2] = {};
    for (std::size_t lam = 2; lam <= up.graded().maximum_grade(); ++lam) {
        assert(ceil_beta(lam) < lam && "[C91 §4.1 tex 341]: Lemma 4.1 merges from grade 2 on");
        for (std::size_t index = 0; index < up.graded().num_chains(lam - 1); ++index) {
            const Polygon& curve = up.graded().chain(lam - 1, index);
            const Submap& submap = up.chain_submap(lam - 1, index);
            const UpPhaseRayShooter shooter(up, submap, curve, lam);
            const UpPhaseArcCutter cutter(up, submap, curve, lam);
            const test::ArcRayShooter brute(&curve);
            for (std::size_t ai = 0; ai < submap.num_arcs(); ++ai) {
                if (submap.arc(ai).dead)
                    continue;
                const Subarc target = arc_subarc(submap, ai, curve);
                const std::vector<ArcPiece> pieces = cutter.cut(ai, target);
                assert_cut_postconditions(curve, target, pieces.data(), pieces.size(),
                                          UpPhaseArcCutter::piece_count_bound(lam),
                                          UpPhaseArcCutter::piece_granularity(lam));
                for (const ArcPiece& piece : pieces) {
                    if (piece.is_boundary_piece || piece.curve->num_edges() != 1)
                        continue;
                    const std::size_t edge = piece.subarc.first_edge;
                    const Side side = piece.subarc.first_side;
                    const std::size_t global_edge = curve.table_offset() + edge;
                    assert(piece.curve == &up.graded().chain(0, global_edge) &&
                           piece.submap == &up.chain_submap(0, global_edge) &&
                           "[C91 §4.1 tex 341]: a one-edge piece is the grade-0 chain of its "
                           "edge with its stored canonical map");
                    const RayShootingStructure& structure = up.chain_structure(0, global_edge);
                    for (const std::size_t tip : {edge, edge + 1}) {
                        const bool curve_end = curve.is_endpoint(tip);
                        if (!curve_end && !curve.is_y_extremum(tip))
                            continue;
                        const bool traversal_end = (side == LEFT) == (tip == edge + 1);
                        const Point& p = curve.vertex(tip);
                        const SymbolicY level = symbolic_y_of(p);
                        for (const Copy& source : departure_copies(curve, tip)) {
                            const Side dir = shooting_direction(source.edge, source.side, curve);
                            const SourceOffset offset =
                                perturbed_x_offset(curve, level, source.edge);
                            const Side facing = facing_side(curve, edge, dir);

                            const RayHit on_chain = structure.shoot_toward_boundary(p, dir, offset);
                            assert(same_reply(*piece.curve, level, on_chain,
                                              naive_first_contact(*piece.curve, p, level, dir)) &&
                                   "[C91 Lemma 3.6 tex 306-312]: the piece's structure reports "
                                   "the brute-force first contact on the piece");
                            assert(on_chain.hit && on_chain.wrapped && on_chain.x == p.x &&
                                   on_chain.edge == 0 && on_chain.side == facing &&
                                   "[C91 §2.1 tex 70-72, §2 tex 47]: the piece meets the ray only "
                                   "at its tip, where the copy facing the ray is hit after the "
                                   "wrap, at signed distance 0 with equal perturbed offsets");
                            ++structure_replies;

                            const RayHit on_arc = shooter.shoot(p, dir, ai, target, offset);
                            const RayHit on_arc_brute = brute.shoot(p, dir, ai, target, offset);
                            assert(same_reply(curve, level, on_arc, on_arc_brute) &&
                                   "[C91 §3.0(i) tex 169, §4.1 tex 343-346]: the ray-shooter "
                                   "reports the first point of the subarc that the ray hits");
                            const bool tip_reply =
                                on_arc_brute.hit && on_arc_brute.x == p.x &&
                                on_arc_brute.side == facing &&
                                canonical_end_edge(curve, on_arc_brute.edge, on_arc_brute.side,
                                                   level) == edge;
                            if (tip_reply) {
                                assert(on_arc.hit && on_arc.wrapped && on_arc.x == p.x &&
                                       on_arc.side == facing &&
                                       canonical_end_edge(curve, on_arc.edge, on_arc.side, level) ==
                                           edge &&
                                       "[C91 §2.1 tex 70-72, §2 tex 47, §4.1 tex 343-346]: when "
                                       "the first point of the subarc is the piece's tip, the "
                                       "ray-shooter reports the copy facing the ray, reached at "
                                       "signed distance 0 after the wrap, and does not skip it");
                                ++oracle_replies[side == RIGHT][traversal_end][curve_end];
                            }

                            for (const std::size_t region :
                                 regions_holding(submap, curve, source.edge, source.side, level)) {
                                const RayHit local = local_shoot(p, dir, region, submap, curve,
                                                                 shooter, true, offset);
                                assert(same_reply(curve, level, local,
                                                  naive_first_contact(curve, p, level, dir,
                                                                      source.edge)) &&
                                       "[C91 Lemma 2.1 tex 77, §3.1 tex 181]: shooting at the "
                                       "arcs of a region holding the source on a positive-length "
                                       "arc reports the point of the double boundary the source "
                                       "sees");
                                if (tip_reply && local.x == p.x && local.side == facing &&
                                    canonical_end_edge(curve, local.edge, local.side, level) ==
                                        edge)
                                    ++region_replies[curve_end];
                            }
                        }
                    }
                }
            }
        }
    }
    assert(structure_replies > 0 &&
           "fixture: the stored structures of one-edge pieces are shot from their tips");
    for (const auto& on_side : oracle_replies)
        for (const auto& at_tip : on_side)
            for (const std::size_t replies : at_tip)
                assert(replies > 0 &&
                       "[C91 §4.1 tex 341-346]: the fixture reaches the facing copy at the start "
                       "and end tips of one-edge pieces of forward and backward walks, at "
                       "bounces and at curve ends");
    assert(region_replies[0] > 0 && region_replies[1] > 0 &&
           "[C91 Lemma 2.1 tex 77, §3.1 tex 181]: the facing copy at a one-edge piece's tip is "
           "also the first contact of in-region shots, at a bounce and at a curve end");
}

void check_vertical_tail() {
    UpPhase vertical_tail({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}, {2, 3, 3}});
    check_all_grades(vertical_tail);
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(
        argc, argv,
        {{"vertical-tail", check_vertical_tail},
         {"grade-gamma", check_grade_gamma},
         {"naive-small-chains", check_naive_small_chains},
         {"up-phase-comb", check_up_phase_comb},
         {"up-phase-zigzag", check_up_phase_zigzag},
         {"canonical-portion", check_canonical_portion},
         {"up-phase-cutter", check_up_phase_cutter},
         {"up-phase-cutter-full-granularity-arc", check_up_phase_cutter_full_granularity_arc},
         {"up-phase-unexempted-piece-conformance", check_up_phase_unexempted_piece_conformance},
         {"order-preserving-reset-matches-normalize",
          check_order_preserving_reset_matches_normalize},
         {"cut-contract-requires-semigranular-maps", check_cut_contract_requires_semigranular_maps},
         {"duplicate-raw-ys", check_duplicate_raw_ys},
         {"deep-grades-invariant-b", check_deep_grades_invariant_b},
         {"up-phase-tip-facing-copy", check_up_phase_tip_facing_copy}});
}
