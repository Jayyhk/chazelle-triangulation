#include "merge/conformality.h"
#include "merge/fusion.h"
#include "merge/granularity.h"
#include "polygon/polygon.h"
#include "submap/submap.h"
#include "support/assertions.h"
#include "support/cases.h"
#include "support/comb_fixture.h"
#include "support/map_checks.h"
#include "support/oracles.h"
#include "support/pipeline_fixtures.h"

#include <algorithm>
#include <cassert>
#include <initializer_list>
#include <memory>
#include <vector>

using namespace chazelle;

using chazelle::test::require_assertion_abort;

namespace {

Polygon chain_polygon() {
    return Polygon({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}, {3, 3, 3}, {4, 4, 4}});
}

Submap build_3region_submap() {
    Submap s;
    std::size_t r0 = s.add_node();
    std::size_t r1 = s.add_node();
    std::size_t r2 = s.add_node();
    s.start_vertex = 0;
    s.end_vertex = 4;

    Arc a{};
    auto add = [&](std::size_t fe, Side fs, std::size_t le, Side ls, std::size_t region,
                   std::size_t count) {
        a = {};
        a.first_edge = fe;
        a.last_edge = le;
        a.first_side = fs;
        a.last_side = ls;
        a.region_node = region;
        a.edge_count = count;
        return s.add_arc(a);
    };
    std::size_t a1 = add(1, LEFT, 1, LEFT, r1, 1);
    std::size_t aE = add(2, LEFT, 2, RIGHT, r2, 4);
    std::size_t a4 = add(1, RIGHT, 1, RIGHT, r1, 1);
    std::size_t aS = add(0, RIGHT, 0, LEFT, r0, 2);

    Chord c0{};
    c0.region[0] = r0;
    c0.region[1] = r1;
    c0.left_adj = {{aS}, 1};
    c0.right_adj = {{a4}, 1};
    c0.left_edge = 0;
    c0.right_edge = 1;
    c0.y = 1.0;
    c0.y_tag = 1;
    s.add_chord(c0);

    Chord c1{};
    c1.region[0] = r1;
    c1.region[1] = r2;
    c1.left_adj = {{a1}, 1};
    c1.right_adj = {{aE}, 1};
    c1.left_edge = 1;
    c1.right_edge = 2;
    c1.y = 2.0;
    c1.y_tag = 2;
    s.add_chord(c1);

    assert(s.start_arc == aS && s.end_arc == aE &&
           "[C91 §2.4(iii) tex 138]: endpoint arcs auto-registered");
    return s;
}

void check_enforce_3region_partial() {
    Submap s = build_3region_submap();
    Polygon poly = chain_polygon();
    chazelle::test::assert_geometric_submap(s, poly);

    enforce_granularity(s, poly, 4);

    assert(s.num_live_nodes() == 2 && s.num_live_chords() == 1 &&
           "[C91 §3.3 tex 276]: c0 fails criterion (ii) at gamma 4 and is removed");
    assert(!s.chord(1).dead && "c1's contraction weight 8 > γ = 4: kept");

    assert(s.num_live_arcs() == 2 &&
           "[C91 §2.2 tex 94]: removing c0 glues the boundary back at its endpoints, merging "
           "three arcs into one");
    std::size_t four_edge = 0;
    for (std::size_t ai = 0; ai < s.num_arcs(); ++ai)
        if (!s.arc(ai).dead && s.arc(ai).edge_count == 4)
            ++four_edge;
    assert(four_edge == 2 && "S+a1+a4 glued into one wrap arc; E untouched");

    s.normalize(poly);
    chazelle::test::assert_geometric_submap(s, poly);
    assert(!s.tree_decomposition().empty() &&
           "[C91 §2.4(iv) tex 139]: the normal form of a conformal submap carries its tree "
           "decomposition");
    assert(s.is_conformal() && "[C91 §3.3 tex 276]: the removals keep the submap conformal");
    assert(s.is_granular(4, poly) && "[C91 Lemma 3.5]: output must be γ-granular");

    for (std::size_t r = 0; r < s.num_nodes(); ++r) {
        if (s.node(r).dead)
            continue;
        assert(s.region_weight(r) == test::brute_region_weight(s, poly, r) &&
               "[C91 §2.2 tex 106]: the stored region weight is the maximum number of nonnull "
               "edges in any arc of the region");
    }

    auto res = s.double_identify(1, SymbolicY{2.0, 2}, poly);
    assert(res.count >= 1 && res.count <= 6 &&
           "[C91 §2.4 tex 144]: double identification finds between one and six arcs through a "
           "point of the curve");
}

void check_enforce_3region_full() {
    Submap s = build_3region_submap();
    Polygon poly = chain_polygon();
    chazelle::test::assert_geometric_submap(s, poly);

    enforce_granularity(s, poly, 8);

    assert(s.num_live_nodes() == 1 && s.num_live_chords() == 0 &&
           "[C91 §3.3 tex 276]: at gamma 8 both chords fail criterion (ii) and are removed");

    assert(s.num_live_arcs() == 1 && "full contraction leaves the single closed arc");
    for (std::size_t ai = 0; ai < s.num_arcs(); ++ai)
        if (!s.arc(ai).dead) {
            assert(s.arc(ai).first_side == LEFT && s.arc(ai).last_side == RIGHT &&
                   s.arc(ai).first_edge == 0 && s.arc(ai).last_edge == 0 &&
                   "[C91 §2.4(iii) tex 138]: the single arc starts at the curve's first vertex "
                   "on the left side and runs around the double boundary back to it");
            assert(s.arc(ai).edge_count == 8 &&
                   "[C91 §2.2 tex 106]: the single arc holds the 4 edges on each side of the "
                   "double boundary");
        }

    s.normalize(poly);
    chazelle::test::assert_geometric_submap(s, poly);

    assert(s.is_granular(8, poly) &&
           "[C91 §2.3 tex 123]: a submap of weight at most 8 with no exit chord is 8-granular");
    assert(s.region_weight(0) == 8 && s.region_weight(0) == test::brute_region_weight(s, poly, 0) &&
           "[C91 §2.2 tex 106]: the one region's weight is its arc's 8 nonnull edges");
}

void check_comb_glue_chains() {
    test::CombFixture fx;
    fx.submap.check_invariants(fx.curve);

    fx.submap.remove_chord(2, fx.curve);
    fx.submap.assert_tree_property();
    assert(fx.submap.node(3).dead && "the tooth region below v10's left chord merges into the "
                                     "region below the comb");
    assert(
        !fx.submap.arc(3).dead && fx.submap.arc(3).first_edge == 9 &&
        fx.submap.arc(3).first_side == RIGHT && fx.submap.arc(3).last_edge == 7 &&
        fx.submap.arc(3).last_side == RIGHT && fx.submap.arc(3).edge_count == 3 &&
        "[C91 §2.2 tex 108]: the zero-length arc at v10 glues to the tooth arc at the vertex "
        "end and to the next arc at the mid-edge end, where the two halves of edge 8 count once");
    assert(fx.submap.arc(4).dead && fx.submap.arc(5).dead &&
           "the tooth arc and the next arc are marked as removed by the two glues");

    fx.submap.remove_chord(6, fx.curve);
    fx.submap.assert_tree_property();
    assert(fx.submap.node(7).dead && "the empty region of the junction's null chord merged");
    assert(!fx.submap.arc(3).dead && fx.submap.arc(3).last_edge == 6 &&
           fx.submap.arc(3).edge_count == 4 &&
           "[C91 §2.2 tex 108]: null chord removal fuses "
           "before + null + after into one arc");
    assert(fx.submap.arc(6).dead && fx.submap.arc(7).dead &&
           "[C91 §2.2 tex 108]: the null chord no longer separates arcs, so the arcs on its two "
           "sides are marked as removed by the glue");

    assert(fx.submap.region_weight(0) == test::brute_region_weight(fx.submap, fx.curve, 0) &&
           "[C91 §2.2 tex 106]: the stored region weight is the maximum number of nonnull edges "
           "in any arc of the region");
}

void check_precondition_asserts() {
    require_assertion_abort([] {
        test::CombFixture fx;
        enforce_granularity(fx.submap, fx.curve, 100);
    });

    require_assertion_abort([] {
        Submap s = build_3region_submap();
        Polygon poly = chain_polygon();
        enforce_granularity(s, poly, 1);
    });

    require_assertion_abort([] {
        test::CombFixture fx;
        fx.submap.normalize(fx.curve);
    });
}

void run_pipeline_and_check(std::size_t granularity, bool expect_full_contraction) {
    test::CombRig rig;
    auto& fx = rig.fx;

    restore_conformality(fx.submap, fx.curve, rig.oracles);
    assert(fx.submap.is_conformal() &&
           "[C91 §3.2 tex 267]: chords are added until no region has more than four arcs");

    enforce_granularity(fx.submap, fx.curve, granularity);
    fx.submap.normalize(fx.curve);

    chazelle::test::assert_geometric_submap(fx.submap, fx.curve);
    assert(fx.submap.is_conformal() &&
           "[C91 §3.3 tex 276]: the removals keep the submap conformal");
    assert(fx.submap.is_granular(granularity, fx.curve) &&
           "[C91 §3.3 tex 276]: removing every chord that fails criterion (ii) enforces "
           "gamma-granularity");
    assert(!fx.submap.tree_decomposition().empty() &&
           "[C91 §2.4(iv) tex 139]: the normal form of a conformal submap carries its tree "
           "decomposition");

    if (expect_full_contraction) {
        assert(fx.submap.num_live_chords() == 0 && fx.submap.num_live_nodes() == 1 &&
               "γ ≥ total weight forces full contraction");
    }

    for (std::size_t r = 0; r < fx.submap.num_nodes(); ++r) {
        if (fx.submap.node(r).dead)
            continue;
        assert(fx.submap.region_weight(r) == test::brute_region_weight(fx.submap, fx.curve, r) &&
               "[C91 §2.2 tex 106]: the stored region weight is the maximum number of nonnull "
               "edges in any arc of the region");
        assert(fx.submap.region_weight(r) <= granularity &&
               "[C91 §2.3 tex 120]: criterion (i) after §3.3");
    }

    auto res = fx.submap.double_identify(3, SymbolicY{6.0, 2}, fx.curve);
    assert(res.count >= 1 && res.count <= 6 &&
           "[C91 §2.4 tex 144]: double identification finds between one and six arcs through a "
           "point of the curve");
    for (std::size_t ai : res) {
        const Arc& a = fx.submap.arc(ai);
        auto [lo, hi] = a.underlying_edge_range(0, 12);
        assert(lo <= 3 && 3 <= hi && "double_identify result must contain the query edge");
    }
}

void check_pipeline_gammas() {
    run_pipeline_and_check(8, false);
    run_pipeline_and_check(10, false);
    run_pipeline_and_check(100, true);
}

Submap clone_with_reversed_chords(const Submap& source, const Polygon& curve) {
    Submap clone;
    for (std::size_t r = 0; r < source.num_nodes(); ++r) {
        clone.add_node();
        clone.node(r).dead = source.node(r).dead;
    }
    clone.start_vertex = source.start_vertex;
    clone.end_vertex = source.end_vertex;
    for (std::size_t ai = 0; ai < source.num_arcs(); ++ai)
        clone.add_arc(source.arc(ai));
    for (const bool null_group : {false, true}) {
        for (std::size_t ci = source.num_chords(); ci-- > 0;) {
            if (source.chord(ci).is_null_length != null_group)
                continue;
            Chord c = source.chord(ci);
            clone.add_chord(c);
        }
    }
    clone.start_arc = source.start_arc;
    clone.end_arc = source.end_arc;
    clone.start_vertex = source.start_vertex;
    clone.end_vertex = source.end_vertex;
    chazelle::test::assert_geometric_submap(clone, curve);
    return clone;
}

bool criterion_ii_applies(const Submap& s, std::size_t chord_index) {
    const Chord& c = s.chord(chord_index);
    return s.node(c.region[0]).degree() < 3 || s.node(c.region[1]).degree() < 3;
}

void check_degree_drop_recheck() {
    constexpr std::size_t gamma = 100;
    test::CombRig rig;
    auto& fx = rig.fx;
    restore_conformality(fx.submap, fx.curve, rig.oracles);
    fx.submap.normalize(fx.curve);

    std::size_t nch = fx.submap.num_chords();
    assert(nch == 10 && "[C91 §3.2 tex 267]: the 7 fused chords and the 3 chords that cut the "
                        "7-arc fused region");
    assert(2 * fx.curve.num_edges() < gamma && "γ exceeds the whole doubled-boundary weight");

    {
        Submap once_only = clone_with_reversed_chords(fx.submap, fx.curve);
        assert(once_only.is_conformal() && "[C91 §2.3 tex 114]: node degree at most 4");
        assert(once_only.num_live_chords() == nch && "fixture: the clone keeps every chord");

        for (std::size_t ci = 0; ci < 3; ++ci) {
            assert(!once_only.chord(ci).dead && "fixture: the clone keeps every chord");
            assert(!criterion_ii_applies(once_only, ci) &&
                   "chords tested first join two nodes of degree ≥ 3 (tex 121 ineligible)");
        }

        for (std::size_t ci = 0; ci < once_only.num_chords(); ++ci) {
            if (once_only.chord(ci).dead)
                continue;
            if (!criterion_ii_applies(once_only, ci))
                continue;
            if (once_only.simulated_contraction_weight(ci, fx.curve) > gamma)
                continue;
            once_only.remove_chord(ci, fx.curve);
        }

        assert(once_only.num_live_chords() == 3 &&
               "once-only processing leaves exactly the three hub chords");
        for (std::size_t ci = 0; ci < 3; ++ci) {
            assert(!once_only.chord(ci).dead &&
                   "fixture: once-only processing leaves the three hub chords");
            assert(criterion_ii_applies(once_only, ci) &&
                   "[C91 §2.3 tex 121, §3.3 tex 276]: earlier contractions dropped an endpoint "
                   "below degree 3, so a chord not removable when tested became removable");
            Submap contracted = once_only;
            const std::size_t survivor = contracted.remove_chord(ci, fx.curve);
            const std::size_t weight = once_only.simulated_contraction_weight(ci, fx.curve);
            const std::size_t counterexample_weight[3] = {8, 17, 17};
            assert(weight == counterexample_weight[ci] &&
                   weight == test::brute_region_weight(contracted, fx.curve, survivor) &&
                   weight <= gamma &&
                   "[C91 §2.3 tex 121]: contracting the chord yields a region of weight at most "
                   "gamma, so the chord fails criterion (ii)");
        }
        assert(!once_only.is_granular(gamma, fx.curve) &&
               "[C91 §2.3 tex 121]: once-only processing violates criterion (ii)");
    }

    Submap clone = clone_with_reversed_chords(fx.submap, fx.curve);
    enforce_granularity(clone, fx.curve, gamma);
    assert(clone.num_live_chords() == 0 && clone.num_live_nodes() == 1 &&
           "[C91 Lemma 3.5]: γ ≥ total weight must fully contract");

    clone.normalize(fx.curve);
    assert(clone.is_granular(gamma, fx.curve) &&
           "[C91 Lemma 3.5 tex 279]: the normal-form result is gamma-granular");
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(argc, argv,
                                     {{"enforce-3region-partial", check_enforce_3region_partial},
                                      {"enforce-3region-full", check_enforce_3region_full},
                                      {"comb-glue-chains", check_comb_glue_chains},
                                      {"precondition-asserts", check_precondition_asserts},
                                      {"pipeline-gammas", check_pipeline_gammas},
                                      {"degree-drop-recheck", check_degree_drop_recheck}});
}
