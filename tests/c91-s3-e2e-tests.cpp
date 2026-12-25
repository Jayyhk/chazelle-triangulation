#include "merge/conformality.h"
#include "merge/fusion.h"
#include "merge/granularity.h"
#include "merge/merge.h"
#include "merge/ray_shooting.h"
#include "polygon/polygon.h"
#include "submap/boundary_geometry.h"
#include "submap/chord_inventory.h"
#include "submap/submap.h"
#include "support/cases.h"
#include "support/comb_fixture.h"
#include "support/curves.h"
#include "support/map_checks.h"
#include "support/oracles.h"
#include "support/pipeline_fixtures.h"
#include "triangulation/triangulation.h"
#include "visibility/naive_visibility.h"
#include "visibility/up_phase.h"

#include <cassert>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

using namespace chazelle;
using chazelle::test::DeterministicRandomGenerator;

namespace {

using test::CurveTransform;

Submap coarsened(Submap submap, const Polygon& curve, std::size_t granularity) {
    enforce_granularity(submap, curve, granularity);
    submap.normalize(curve);
    return submap;
}

struct ChildMerge {
    std::size_t lambda;
    std::size_t granularity;
    Polygon first_curve;
    Polygon second_curve;
    Submap first_submap;
    Submap second_submap;
    UpPhaseRayShooter first_ray_shooter;
    UpPhaseRayShooter second_ray_shooter;
    UpPhaseArcCutter first_arc_cutter;
    UpPhaseArcCutter second_arc_cutter;

    ChildMerge(const UpPhase& up, std::size_t merge_grade, std::size_t index)
        : lambda(merge_grade), granularity(UpPhase::grade_granularity(merge_grade)),
          first_curve(up.graded().chain(merge_grade - 1, 2 * index)),
          second_curve(up.graded().chain(merge_grade - 1, 2 * index + 1)),
          first_submap(
              coarsened(up.chain_submap(merge_grade - 1, 2 * index), first_curve, granularity)),
          second_submap(coarsened(up.chain_submap(merge_grade - 1, 2 * index + 1), second_curve,
                                  granularity)),
          first_ray_shooter(up, first_submap, first_curve, merge_grade),
          second_ray_shooter(up, second_submap, second_curve, merge_grade),
          first_arc_cutter(up, first_submap, first_curve, merge_grade),
          second_arc_cutter(up, second_submap, second_curve, merge_grade) {}

    MergeResult run(RestorationWork* work = nullptr) const {
        MergeInput input = test::merge_input(
            first_curve, second_curve, first_submap, second_submap, granularity, granularity,
            granularity, first_ray_shooter, second_ray_shooter, first_arc_cutter, second_arc_cutter,
            UpPhaseArcCutter::piece_count_bound(lambda),
            UpPhaseArcCutter::piece_granularity(lambda));
        input.restoration_work = work;
        return merge(input);
    }
};

void assert_canonical(const Submap& submap, const Polygon& curve, std::size_t granularity) {
    submap.check_invariants(curve);
    assert(submap.is_conformal() && "[C91 §3.2 Lemma 3.4]: merge output is conformal");
    assert(submap.is_granular(granularity, curve) &&
           "[C91 §3.3 Lemma 3.5]: merge output is γ-granular");
    assert(!submap.tree_decomposition().empty() &&
           "[C91 §2.4(iv)]: normal form carries the tree decomposition");
}

void check_merged_portions_vs_naive(bool dup_ys, CurveTransform transform, unsigned seed) {
    DeterministicRandomGenerator rng(seed);
    const std::size_t n = 20 + rng.next() % 60;
    UpPhase up(test::random_walk_vertices(rng, n, dup_ys, transform));
    const Polygon& input_curve = up.graded().curve();

    for (std::size_t lam = 0; lam <= up.graded().maximum_grade(); ++lam)
        for (std::size_t i = 0; i < up.graded().num_chains(lam); ++i) {
            const Polygon& c = up.graded().chain(lam, i);
            const Submap& s = up.chain_submap(lam, i);
            assert_canonical(s, c, UpPhase::grade_granularity(lam));
            test::assert_chords_are_visible_pairs(s, c);
        }

    const std::size_t np = input_curve.num_vertices();
    for (int t = 0; t < 3; ++t) {
        std::size_t a = rng.next() % (np - 4);
        std::size_t len = 4 + rng.next() % (np - a - 4);
        if (len < 3)
            continue;
        auto pr = up.compute_canonical_portion(a, a + len);
        std::size_t lam = 0;
        while ((std::size_t{1} << lam) < len)
            ++lam;
        assert_canonical(pr.submap, pr.curve, UpPhase::grade_granularity(lam));
        test::assert_chords_are_visible_pairs(pr.submap, pr.curve);
    }
}

void check_renamed_region_chord_query() {
    DeterministicRandomGenerator rng(7);
    UpPhase up(test::random_walk_vertices(rng, 40, true));
    RestorationWork work;
    for (std::size_t lambda = 2; lambda <= up.graded().maximum_grade(); ++lambda) {
        for (std::size_t i = 0; 2 * i + 1 < up.graded().num_chains(lambda - 1); ++i) {
            const MergeResult res = ChildMerge(up, lambda, i).run(&work);
            test::assert_chords_are_visible_pairs(res.submap, res.curve);
        }
    }
    assert(work.renamed_region_chord_queries > 0 &&
           "[C91 §2.1 tex 72-74, §3.2 tex 241]: restoration finds a region's stored chord at an "
           "interior vertex candidate named by its other edge, after renaming it canonically in C");
}

void assert_junction_inside_copies_keep_null_chords(const MergeResult& res, std::size_t junction) {
    const Polygon& curve = res.curve;
    const Submap& submap = res.submap;
    if (!curve.is_y_extremum(junction))
        return;
    const SymbolicY level = symbolic_y_of(curve.vertex(junction));
    for (std::size_t ci = 0; ci < submap.num_chords(); ++ci) {
        const Chord& chord = submap.chord(ci);
        if (chord.dead || chord.is_null_length || !symbolic_y_equal(chord.symbolic_y(), level))
            continue;
        for ([[maybe_unused]] const bool left : {true, false})
            assert(!(((left ? chord.left_edge : chord.right_edge) == junction - 1 ||
                      (left ? chord.left_edge : chord.right_edge) == junction) &&
                     is_inside_companion(curve, left ? chord.left_edge : chord.right_edge,
                                         left ? chord.left_side : chord.right_side, junction)) &&
                   "[C91 §2.1 tex 72, §3.2 tex 244]: a junction copy keeps only its null chord");
    }
}

struct LoopKey {
    std::size_t k;
    SymbolicY y;
};

LoopKey loop_key(const Polygon& on, std::size_t edge, Side side, const SymbolicY& y) {
    const std::size_t n = on.num_edges();
    const std::size_t vertex = on.local_index_of_tag(y.tag);
    if (vertex != NONE && (edge == vertex || edge + 1 == vertex) &&
        symbolic_y_equal(y, symbolic_y_of(on.vertex(vertex))))
        return {side == LEFT ? 2 * vertex : 4 * n - 2 * vertex, y};
    return {side == LEFT ? 2 * edge + 1 : 4 * n - 2 * edge - 1, y};
}

struct TransportCoverage {
    std::size_t junction_plain_ends[2] = {0, 0};
    std::size_t junction_turn_ends[2] = {0, 0};
    std::size_t start_right_ends = 0;
    std::size_t null_chords = 0;
    std::size_t junction_extremum_nulls = 0;
    std::size_t junction_null_before_later_nulls = 0;
    std::size_t input_arcs_at_null_chords = 0;
};

void assert_rebuild_keeps_input_order(const Submap& fused, const Polygon& curve,
                                      const Submap& input, const Polygon& on, bool first,
                                      const FusionState& own, const FusionState& other,
                                      TransportCoverage& coverage) {
    const std::size_t n1 = first ? on.num_edges() : curve.num_edges() - on.num_edges();
    const std::size_t junction = n1;
    const std::size_t offset = first ? 0 : n1;
    for (std::size_t ci = 0; ci < input.num_chords(); ++ci) {
        const Chord& c = input.chord(ci);
        if (c.dead || own.invalidated_first_chords[ci] || other.invalidated_second_chords[ci])
            continue;
        const LoopKey a = loop_key(curve, c.left_edge + offset, c.left_side, c.symbolic_y());
        const LoopKey b = loop_key(curve, c.right_edge + offset, c.right_side, c.symbolic_y());
        const LoopKey on_a = loop_key(on, c.left_edge, c.left_side, c.symbolic_y());
        const LoopKey on_b = loop_key(on, c.right_edge, c.right_side, c.symbolic_y());
        assert((on_a.k < on_b.k) == (a.k < b.k) && (on_a.k == on_b.k) == (a.k == b.k) &&
               "[C91 §3.1 tex 226]: the two ends of a chord of S_i keep their clockwise order");
        bool found = false;
        for (std::size_t fi = 0; fi < fused.num_chords() && !found; ++fi) {
            const Chord& f = fused.chord(fi);
            if (f.dead || f.is_null_length != c.is_null_length ||
                !symbolic_y_equal(f.symbolic_y(), c.symbolic_y()))
                continue;
            const LoopKey fa = loop_key(curve, f.left_edge, f.left_side, f.symbolic_y());
            const LoopKey fb = loop_key(curve, f.right_edge, f.right_side, f.symbolic_y());
            found = (fa.k == a.k && fb.k == b.k) || (fa.k == b.k && fb.k == a.k);
        }
        assert(found && "[C91 §3.1 tex 224, tex 226]: an uninvalidated chord of S_i keeps both of "
                        "its ends at the same places of the double boundary, so its clockwise "
                        "order among the chords of S_i is unchanged on C");
        if (!c.is_null_length && c.y_tag == on.vertex(first ? on.num_vertices() - 1 : 0).index)
            for (const bool left : {true, false}) {
                const std::size_t edge = (left ? c.left_edge : c.right_edge) + offset;
                const Side side = left ? c.left_side : c.right_side;
                if (edge != junction - 1 && edge != junction)
                    continue;
                const RayHit hit =
                    naive_first_contact(curve, curve.vertex(junction), c.symbolic_y(),
                                        shooting_direction(edge, side, curve), edge);
                const LoopKey seen = loop_key(curve, hit.edge, hit.side, c.symbolic_y());
                assert(hit.hit && seen.k == (left ? b : a).k &&
                       "[C91 §2.1 tex 72, §3.1 tex 226]: an end of S_i at the junction sits on "
                       "the copy of the junction whose ray reaches the other end on C");
            }
        if (c.is_null_length)
            ++coverage.null_chords;
        for (const LoopKey& key : {a, b}) {
            const std::size_t side = key.k <= 2 * curve.num_edges() ? 0 : 1;
            if (key.k == 2 * junction || key.k == 4 * curve.num_edges() - 2 * junction) {
                if (!curve.is_y_extremum(junction))
                    ++coverage.junction_plain_ends[side];
                else {
                    const bool is_max =
                        point_y_above(curve.vertex(junction), curve.vertex(junction - 1));
                    const bool outer_left = curve.previous_branch_left(junction) ? is_max : !is_max;
                    assert(side == (outer_left ? 0u : 1u) &&
                           "[C91 §2.1 tex 72, §3.1 tex 179]: at a junction that is an extremum "
                           "of C both departures of S_i sit on the outer copy");
                    ++coverage.junction_turn_ends[side];
                }
            }
            if (first && key.k == 4 * curve.num_edges())
                ++coverage.start_right_ends;
        }
    }
}

void assert_rebuild_numbering(const Submap& fused, const Polygon& curve, std::size_t junction,
                              TransportCoverage& coverage) {
    const std::vector<PendingChord> chords = test::pending_chords(fused);
    test::assert_normal_form_numbering(curve, chords);
    std::size_t junction_null = NONE;
    for (std::size_t i = 0; i < chords.size(); ++i)
        if (chords[i].is_null_length && chords[i].y.tag == curve.vertex(junction).index)
            junction_null = i;
    if (junction_null != NONE && junction_null + 1 < chords.size())
        ++coverage.junction_null_before_later_nulls;
}

void assert_restoration_arcs_lie_in_one_input_arc(const Submap& fused, const Polygon& curve,
                                                  const Submap& s1, const Polygon& c1,
                                                  const Submap& s2, const Polygon& c2,
                                                  [[maybe_unused]] std::size_t granularity,
                                                  TransportCoverage& coverage) {
    const std::vector<ArcSource> sources = identify_arc_sources(fused, curve, s1, c1, s2, c2);
    for (std::size_t ai = 0; ai < fused.num_arcs(); ++ai) {
        const Arc& a = fused.arc(ai);
        const Submap& input = sources[ai].on_first_curve ? s1 : s2;
        const std::size_t offset = sources[ai].on_first_curve ? 0 : c1.num_edges();
        const Arc& source = input.arc(sources[ai].input_arc);
        assert(source.covers(a.first_edge - offset, a.first_side, input.start_vertex,
                             input.end_vertex) &&
               source.covers(a.last_edge - offset, a.last_side, input.start_vertex,
                             input.end_vertex) &&
               "[C91 §3.2 tex 244]: a fused arc lies in one arc of S1 or S2, which ends at every "
               "chord end of S_i, null chords included (tex 108)");
        assert(source.edge_count <= granularity &&
               "[C91 §2.3 tex 120, §3.2 tex 244]: the S_i arc handed to the arc-cutter has at "
               "most gamma_i edges");
        bool at_null = false;
        for (std::size_t ci = 0; ci < input.num_chords(); ++ci) {
            const Chord& c = input.chord(ci);
            if (c.dead || !c.is_null_length)
                continue;
            for (const Chord::AdjArcs* adj : {&c.left_adj, &c.right_adj})
                for (std::size_t k = 0; k < adj->count; ++k)
                    at_null = at_null || adj->arcs[k] == sources[ai].input_arc;
        }
        if (at_null)
            ++coverage.input_arcs_at_null_chords;
    }
}

void check_rebuild_transport_order() {
    TransportCoverage coverage;
    for (unsigned seed = 1; seed <= 6; ++seed)
        for (bool dup_ys : {false, true})
            for (CurveTransform transform :
                 {CurveTransform::none, CurveTransform::swap_axes, CurveTransform::rotate,
                  CurveTransform::half_turn, CurveTransform::mirror}) {
                DeterministicRandomGenerator rng(seed);
                UpPhase up(
                    test::random_walk_vertices(rng, 30 + rng.next() % 30, dup_ys, transform));
                for (std::size_t lambda = 2; lambda <= up.graded().maximum_grade(); ++lambda) {
                    for (std::size_t i = 0; 2 * i + 1 < up.graded().num_chains(lambda - 1); ++i) {
                        const ChildMerge child(up, lambda, i);
                        const std::size_t granularity = child.granularity;
                        const Polygon& c1 = child.first_curve;
                        const Polygon& c2 = child.second_curve;
                        const Submap& s1 = child.first_submap;
                        const Submap& s2 = child.second_submap;
                        const Polygon curve = up.graded().chain(lambda, i);
                        FusionState first_pass;
                        first_pass.junction_at_end = true;
                        fuse_submaps(first_pass, s1, c1, s2, c2, child.first_ray_shooter,
                                     child.second_ray_shooter);
                        FusionState second_pass;
                        second_pass.junction_at_end = false;
                        fuse_submaps(second_pass, s2, c2, s1, c1, child.second_ray_shooter,
                                     child.first_ray_shooter);
                        Submap fused;
                        rebuild_submap(fused, curve, s1, c1, s2, c2, first_pass, second_pass);
                        const std::size_t junction = c1.num_vertices() - 1;
                        assert_rebuild_numbering(fused, curve, junction, coverage);
                        assert_restoration_arcs_lie_in_one_input_arc(fused, curve, s1, c1, s2, c2,
                                                                     granularity, coverage);
                        if (curve.is_y_extremum(junction)) {
                            bool null_kept = false;
                            for (std::size_t ci = 0; ci < fused.num_chords(); ++ci)
                                null_kept =
                                    null_kept ||
                                    (!fused.chord(ci).dead && fused.chord(ci).is_null_length &&
                                     fused.chord(ci).y_tag == curve.vertex(junction).index);
                            assert(null_kept &&
                                   "[C91 §2.1 tex 72 case 3, §3.1 tex 226]: at a junction that "
                                   "is a strict extremum of C the rebuilt map keeps its null "
                                   "chord");
                            ++coverage.junction_extremum_nulls;
                        }
                        assert_rebuild_keeps_input_order(fused, curve, s1, c1, true, first_pass,
                                                         second_pass, coverage);
                        assert_rebuild_keeps_input_order(fused, curve, s2, c2, false, second_pass,
                                                         first_pass, coverage);
                    }
                }
            }
    assert(coverage.junction_plain_ends[0] > 0 && coverage.junction_plain_ends[1] > 0 &&
           coverage.junction_turn_ends[0] > 0 && coverage.junction_turn_ends[1] > 0 &&
           "[C91 §3.1 tex 226]: chords of S_i end at the junction on both of its copies when it is "
           "no extremum of C, and on the outer copy for both turn directions when it is one");
    assert(coverage.input_arcs_at_null_chords > 0 &&
           "[C91 §2.2 tex 108, §3.2 tex 244]: fused arcs whose S_i arc ends at a null chord are "
           "checked");
    assert(coverage.junction_null_before_later_nulls > 0 &&
           "[C91 §3.1 tex 226]: the junction's null chord, added last, is renumbered ahead of "
           "null chords of S2 it precedes along the traversal");
    assert(coverage.junction_extremum_nulls > 0 &&
           "[C91 §2.1 tex 72 case 3]: merges whose junction is a strict extremum are checked");
    assert(coverage.start_right_ends > 0 && coverage.null_chords > 0 &&
           "[C91 §2.4 tex 138, §3.1 tex 226]: chords of S1 end at the right copy of the start "
           "vertex, the end of the clockwise order, and null chords are transported too");
}

void check_piece_tip_ends() {
    RestorationWork work;
    work.brute_force_pieces = true;
    for (unsigned seed = 1; seed <= 6; ++seed)
        for (bool dup_ys : {false, true})
            for (CurveTransform transform : {CurveTransform::none, CurveTransform::half_turn}) {
                DeterministicRandomGenerator rng(seed);
                UpPhase up(
                    test::random_walk_vertices(rng, 30 + rng.next() % 30, dup_ys, transform));
                for (std::size_t lambda = 2; lambda <= up.graded().maximum_grade(); ++lambda) {
                    for (std::size_t i = 0; 2 * i + 1 < up.graded().num_chains(lambda - 1); ++i) {
                        const ChildMerge child(up, lambda, i);
                        const MergeResult res = child.run(&work);
                        test::assert_chords_are_visible_pairs(res.submap, res.curve);
                        assert_junction_inside_copies_keep_null_chords(
                            res, child.first_curve.num_vertices() - 1);
                    }
                }
            }
    assert(work.plain_tip_ends[0] > 0 && work.plain_tip_ends[1] > 0 &&
           "[C91 §3.0 tex 170, §3.2 tex 246]: a chord end at a piece tip that is no extremum of C "
           "is read on ∂ᾱ as a point of the piece, on the left and on the right side");
    assert(work.junction_start_ends > 0 &&
           "[C91 §3.2 tex 246]: a chord end at the junction vertex starting a C2 piece is read on "
           "the piece");
    assert(work.valley_start_tip_without_b > 0 &&
           "[C91 §2.1 tex 72, §2.5 Lemma 2.4, §3.2 tex 246]: at a valley starting a piece the end "
           "is the inside companion, which sees only its sibling and feeds the rejection with "
           "the other end outside the piece");
    assert(work.peak_tip > 0 &&
           "[C91 §2.1 tex 72, §3.2 tex 246]: at a peak tip the end is the inside companion and "
           "is never shot from");
    assert(work.found_at_shared_piece_start > 0 &&
           "[C91 §3.0(ii) tex 170, §3.2 tex 246]: consecutive subarcs share their endpoint and "
           "each is searched whole, so a vertex the earlier piece does not report is found at the "
           "start of the next one");
    assert(work.fusion_endpoint_turns_at_companion > 0 &&
           work.fusion_endpoint_turns_at_chord_end > 0 &&
           "[C91 §2.1 tex 72, §3.1 tex 179-181]: at C1's end the clockwise walk turns from one "
           "side of the junction edge to its duplicate on the other side, so a case (i) region "
           "update at a_{m+1}, or at a chord end on that duplicate pair, reads its orientation "
           "across the turn");
    assert(work.spans_ending_at_junction > 0 && work.brute_force_span_pairs > 0 &&
           "[C91 §3.2 tex 244-246]: arcs ending at a copy of C1 ∩ C2 are searched through their "
           "last piece and checked against brute force");
    assert(work.tip_partner_ends > 0 &&
           "[C91 §2.1 tex 72, §3.0(ii) tex 170]: at the tip of a piece the tested end is the "
           "piece's own copy d, and its partner is the other copy, outside the piece");
}

void check_direct_merge(bool dup_ys) {
    DeterministicRandomGenerator rng(7);
    UpPhase up(test::random_walk_vertices(rng, 40, dup_ys));
    assert(up.graded().maximum_grade() == 6 &&
           "fixture: 40 vertices pad to 65 = 2^6 + 1, a grade-6 curve [C91 §4 tex 316]");

    const ChildMerge child(up, 3, 1);
    const std::size_t granularity = child.granularity;
    const Polygon& c1 = child.first_curve;
    const Polygon& c2 = child.second_curve;
    MergeResult res = child.run();
    assert(res.curve.num_vertices() == c1.num_vertices() + c2.num_vertices() - 1 &&
           res.curve.table_offset() == c1.table_offset() &&
           "[C91 §3 tex 160]: C = C₁ ∪ C₂ sharing the junction vertex");
    assert_canonical(res.submap, res.curve, granularity);
    test::assert_chords_are_visible_pairs(res.submap, res.curve);
}

void check_ray_shooting_vs_naive(bool dup_ys, CurveTransform transform, unsigned seed) {
    DeterministicRandomGenerator rng(seed);
    const std::size_t n = 20 + rng.next() % 40;
    UpPhase up(test::random_walk_vertices(rng, n, dup_ys, transform));

    for (std::size_t lam = 2; lam <= up.graded().maximum_grade(); ++lam) {
        const std::size_t i = rng.next() % up.graded().num_chains(lam);
        const Polygon& c = up.graded().chain(lam, i);
        const RayShootingStructure& rs = up.chain_structure(lam, i);

        auto compare = [&](const Point& p, const SymbolicY& sy, Side dir, std::size_t src_edge) {
            const Exact off = perturbed_x_offset(c, sy, src_edge);
            RayHit a = rs.shoot_toward_boundary(p, dir, off);
            RayHit b = naive_first_contact(c, p, sy, dir, src_edge);
            assert(a.hit == b.hit && "[C91 §3.4 Lemma 3.6]: structure and naive "
                                     "shooter must agree on hit existence");
            if (a.hit) {
                bool same_label = (a.edge == b.edge);
                if (!same_label && a.x == b.x) {
                    const std::size_t v = std::max(a.edge, b.edge);
                    same_label =
                        (a.edge + 1 == b.edge || b.edge + 1 == a.edge) && v < c.num_vertices() &&
                        symbolic_y_equal(sy, symbolic_y_of(c.vertex(v))) && !c.is_y_extremum(v);
                }
                assert(a.x == b.x && same_label && a.side == b.side && a.wrapped == b.wrapped &&
                       "[C91 §3.4 Lemma 3.6]: structure and naive "
                       "shooter must report the same first contact");
            }
        };

        for (std::size_t e = 0; e < c.num_edges(); ++e) {
            const auto& ed = c.edge(e);
            const Exact y0 = c.vertex(ed.start_idx).y;
            const Exact y1 = c.vertex(ed.end_idx).y;
            SymbolicY mid{(y0 + y1) / 2.0, SOS_NONE};
            Exact x;
            if (!edge_crossing_x(c, e, mid, &x))
                continue;
            for (Side s : {LEFT, RIGHT}) {
                Point p{x, mid.y, mid.tag};
                compare(p, mid, shooting_direction(e, s, c), e);
            }
        }
        for (std::size_t v = 0; v < c.num_vertices(); ++v) {
            SymbolicY vy = symbolic_y_of(c.vertex(v));
            for (std::size_t e : {v > 0 ? v - 1 : NONE, v < c.num_edges() ? v : NONE}) {
                if (e == NONE)
                    continue;
                for (Side s : {LEFT, RIGHT}) {
                    if (is_inside_companion(c, e, s, v))
                        continue;
                    Point p{c.vertex(v).x, vy.y, vy.tag};
                    compare(p, vy, shooting_direction(e, s, c), e);
                }
            }
        }
    }
}

void check_restoration_face_tie() {
    const std::vector<std::vector<std::pair<long, long>>> fixtures{{{2, 28},
                                                                    {4, 1},
                                                                    {4, 32},
                                                                    {6, 6},
                                                                    {7, 16},
                                                                    {9, 38},
                                                                    {10, 17},
                                                                    {12, 25},
                                                                    {14, 25},
                                                                    {15, 37},
                                                                    {17, 15},
                                                                    {18, 4},
                                                                    {19, 28},
                                                                    {20, 3},
                                                                    {21, 6},
                                                                    {22, 37}},
                                                                   {{4, 36},
                                                                    {8, 148},
                                                                    {12, 118},
                                                                    {20, 15},
                                                                    {28, 96},
                                                                    {35, 54},
                                                                    {39, 31},
                                                                    {44, 14},
                                                                    {50, 87},
                                                                    {56, 35},
                                                                    {58, 143},
                                                                    {64, 21},
                                                                    {66, 5},
                                                                    {73, 4},
                                                                    {81, 88},
                                                                    {88, 12},
                                                                    {94, 83}}};
    const long denominators[] = {1, 4};
    for (std::size_t f = 0; f < fixtures.size(); ++f) {
        std::vector<Point> vertices;
        for (std::size_t i = 0; i < fixtures[f].size(); ++i)
            vertices.push_back({Exact{fixtures[f][i].first} / denominators[f],
                                Exact{fixtures[f][i].second} / denominators[f], i});
        const UpPhase up(std::move(vertices));
        for (std::size_t lam = 0; lam <= up.graded().maximum_grade(); ++lam)
            for (std::size_t i = 0; i < up.graded().num_chains(lam); ++i) {
                const Polygon& c = up.graded().chain(lam, i);
                const Submap& s = up.chain_submap(lam, i);
                assert_canonical(s, c, UpPhase::grade_granularity(lam));
                test::assert_chords_are_visible_pairs(s, c);
            }
    }
}

void check_merge_comb_e2e() {
    {
        const test::ChordlessMerge comb(test::comb_first_curve(), test::comb_second_curve(), 14);
        MergeResult r = comb.run(24);
        r.submap.check_invariants(r.curve);
        assert(r.submap.is_conformal() && "[C91 Lemma 3.5 tex 279]: merge output is conformal");
        assert(r.submap.is_granular(24, r.curve) &&
               "[C91 Lemma 3.5 tex 279]: merge output is gamma-granular");
        assert(r.submap.num_live_chords() == 0 && "γ ≥ total weight ⟹ γ-granular ⟺ chordless");
        assert(r.submap.num_live_nodes() == 1 &&
               "[C91 §2.3 tex 114]: a chordless map has a single region");
    }

    {
        const test::ChordlessMerge comb(test::comb_first_curve(), test::comb_second_curve(), 14);
        MergeResult r = comb.run(14);
        r.submap.check_invariants(r.curve);
        assert(r.submap.is_conformal() && "[C91 Lemma 3.5 tex 279]: merge output is conformal");
        assert(r.submap.is_granular(14, r.curve) &&
               "[C91 Lemma 3.5 tex 279]: merge output is γ-granular");
        assert(!r.submap.tree_decomposition().empty() &&
               "[C91 §2.4(iv)]: normal form includes the tree "
               "decomposition");
        assert(r.submap.num_live_chords() >= 1 &&
               "γ = 14 < total weight forces surviving exit chords");

        for (std::size_t rg = 0; rg < r.submap.num_nodes(); ++rg)
            if (!r.submap.node(rg).dead)
                assert(r.submap.region_weight(rg) <= 14 &&
                       "[C91 §2.3 tex 120 (i)]: every region of a 14-granular map has weight at "
                       "most 14");
    }
}

void check_end_piece_vertex_sees_across() {
    const std::vector<Point> points{{5, 4, 0}, {6, 1, 1}, {3, 3, 2},
                                    {0, 0, 3}, {2, 6, 4}, {4, 5, 5}};
    const Triangulation result = triangulate_polygon(points);
    assert(result.triangles.size() == 4 &&
           "[C91 §3.2 tex 246, tex 257-267]: the one vertex that sees across the fused region lies "
           "only on the two end pieces of A1, so Lemma 3.3's pair is found only by testing "
           "end-piece vertices");
}
}

int main(int argc, char** argv) {
    std::vector<chazelle::test::TestCase> cases{
        {"rebuild-transport-order", check_rebuild_transport_order},
        {"restoration-face-tie", check_restoration_face_tie},
        {"renamed-region-chord-query", check_renamed_region_chord_query},
        {"piece-tip-ends", check_piece_tip_ends},
        {"merge-comb-e2e", check_merge_comb_e2e},
        {"end-piece-vertex-sees-across", check_end_piece_vertex_sees_across}};
    const std::pair<CurveTransform, const char*> transforms[] = {
        {CurveTransform::none, "none"},
        {CurveTransform::swap_axes, "swap-axes"},
        {CurveTransform::rotate, "rotate"},
        {CurveTransform::half_turn, "half-turn"}};
    for (bool dup : {false, true}) {
        const std::string suffix = dup ? "-dup-ys" : "";
        for (const auto& [transform, name] : transforms) {
            for (unsigned seed = 1; seed <= 4; ++seed)
                cases.push_back({"merged-portions-vs-naive-" + std::string(name) + "-seed-" +
                                     std::to_string(seed) + suffix,
                                 [=] { check_merged_portions_vs_naive(dup, transform, seed); }});
            for (unsigned seed = 11; seed <= 13; ++seed)
                cases.push_back({"ray-shooting-vs-naive-" + std::string(name) + "-seed-" +
                                     std::to_string(seed) + suffix,
                                 [=] { check_ray_shooting_vs_naive(dup, transform, seed); }});
        }
        cases.push_back({"direct-merge" + suffix, [=] { check_direct_merge(dup); }});
    }
    return chazelle::test::run_cases(argc, argv, cases);
}
