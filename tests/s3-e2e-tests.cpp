#include "merge/conformality.h"
#include "merge/fusion.h"
#include "merge/granularity.h"
#include "merge/merge.h"
#include "merge/ray_shooting.h"
#include "polygon/polygon.h"
#include "submap/chord_inventory.h"
#include "submap/submap.h"
#include "support/random.h"
#include "visibility/naive_visibility.h"
#include "visibility/up_phase.h"

#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>

using namespace chazelle;
using chazelle::test::DeterministicRandomGenerator;

namespace {

enum class CurveTransform : std::uint8_t { none, swap_axes, rotate, half_turn, mirror };

std::vector<Point> random_curve(DeterministicRandomGenerator& rng, std::size_t n, bool dup_ys,
                                CurveTransform transform = CurveTransform::none) {
    std::vector<Point> v;
    Exact x = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        x += rng.uniform(0.5, 2.0);
        Exact y = dup_ys ? Exact(rng.next() % 8) : rng.uniform(0.0, 40.0);
        Point p{x, y, i};
        switch (transform) {
        case CurveTransform::none:
            break;
        case CurveTransform::swap_axes:
            p.x = y;
            p.y = x;
            break;
        case CurveTransform::rotate:
            p.x = x + y;
            p.y = y - x;
            break;
        case CurveTransform::half_turn:
            p.x = -x;
            p.y = -y;
            break;
        case CurveTransform::mirror:
            p.x = -x;
            break;
        }
        v.push_back(p);
    }
    return v;
}

void assert_chords_are_visible_pairs(const Submap& submap, const Polygon& curve) {
    for (std::size_t ci = 0; ci < submap.num_chords(); ++ci) {
        const Chord& ch = submap.chord(ci);
        if (ch.dead || ch.is_null_length)
            continue;
        struct End {
            std::size_t e;
            Side s;
        };
        const End ends[2] = {{ch.left_edge, ch.left_side}, {ch.right_edge, ch.right_side}};
        for (int k = 0; k < 2; ++k) {
            const End& a = ends[k];
            const End& b = ends[1 - k];
            const Exact xa = edge_x_at_y(curve, a.e, ch.symbolic_y());
            const Exact xb = edge_x_at_y(curve, b.e, ch.symbolic_y());
            Point p{xa, ch.symbolic_y().y, ch.symbolic_y().tag};
            RayHit h = naive_first_contact(curve, p, ch.symbolic_y(),
                                           shooting_direction(a.e, a.s, curve), a.e);

            [[maybe_unused]] const bool label_ok =
                h.edge == b.e ||
                (symbolic_y_equal(ch.symbolic_y(),
                                  symbolic_y_of(curve.vertex(std::max(h.edge, b.e)))) &&
                 !curve.is_y_extremum(std::max(h.edge, b.e)) &&
                 (h.edge + 1 == b.e || b.e + 1 == h.edge));
            assert(h.hit && h.x == xb && h.side == b.s && label_ok &&
                   "[C91 §2.2 tex 90]: merged-submap chord endpoints "
                   "must see each other with respect to C");
        }
    }
}

void assert_canonical(const Submap& submap, const Polygon& curve, std::size_t granularity) {
    submap.check_invariants(curve);
    assert(submap.is_conformal() && "[C91 §3.2 Lemma 3.4]: merge output is conformal");
    assert(submap.is_granular(granularity, curve) &&
           "[C91 §3.3 Lemma 3.5]: merge output is γ-granular");
    assert(!submap.tree_decomposition().empty() &&
           "[C91 §2.4(iv)]: normal form carries the tree decomposition");
}

}

static void test_merged_portions_vs_naive(bool dup_ys,
                                          CurveTransform transform = CurveTransform::none) {
    for (unsigned seed = 1; seed <= 4; ++seed) {
        DeterministicRandomGenerator rng(seed);
        const std::size_t n = 20 + rng.next() % 60;
        UpPhase up(random_curve(rng, n, dup_ys, transform));
        const Polygon& input_curve = up.graded().curve();

        for (std::size_t lam = 0; lam <= up.graded().maximum_grade(); ++lam)
            for (std::size_t i = 0; i < up.graded().num_chains(lam); ++i) {
                const Polygon& c = up.graded().chain(lam, i);
                const Submap& s = up.chain_submap(lam, i);
                assert_canonical(s, c, UpPhase::grade_granularity(lam));
                assert_chords_are_visible_pairs(s, c);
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
            assert_chords_are_visible_pairs(pr.submap, pr.curve);
        }
    }
    std::printf("  [PASS] merged_portions_vs_naive (dup_ys=%d)\n", (int)dup_ys);
}

static void test_renamed_region_chord_query() {
    DeterministicRandomGenerator rng(7);
    UpPhase up(random_curve(rng, 40, true));
    RestorationWork work;
    std::size_t merges = 0;
    for (std::size_t lambda = 2; lambda <= up.graded().maximum_grade(); ++lambda) {
        const std::size_t granularity = UpPhase::grade_granularity(lambda);
        for (std::size_t i = 0; 2 * i + 1 < up.graded().num_chains(lambda - 1); ++i) {
            Polygon c1 = up.graded().chain(lambda - 1, 2 * i);
            Polygon c2 = up.graded().chain(lambda - 1, 2 * i + 1);
            Submap s1 = up.chain_submap(lambda - 1, 2 * i);
            Submap s2 = up.chain_submap(lambda - 1, 2 * i + 1);
            enforce_granularity(s1, c1, granularity);
            s1.normalize(c1);
            enforce_granularity(s2, c2, granularity);
            s2.normalize(c2);
            UpPhaseRayShooter first_ray_shooter(up, s1, c1, lambda);
            UpPhaseRayShooter second_ray_shooter(up, s2, c2, lambda);
            UpPhaseArcCutter first_arc_cutter(up, s1, c1, lambda);
            UpPhaseArcCutter second_arc_cutter(up, s2, c2, lambda);
            MergeInput in;
            in.first_curve = &c1;
            in.second_curve = &c2;
            in.first_submap = &s1;
            in.second_submap = &s2;
            in.first_granularity = in.second_granularity = in.granularity = granularity;
            in.first_ray_shooter = &first_ray_shooter;
            in.second_ray_shooter = &second_ray_shooter;
            in.first_arc_cutter = &first_arc_cutter;
            in.second_arc_cutter = &second_arc_cutter;
            in.first_piece_count_bound = in.second_piece_count_bound =
                UpPhaseArcCutter::piece_count_bound(lambda);
            in.first_piece_granularity = in.second_piece_granularity =
                UpPhaseArcCutter::piece_granularity(lambda);
            in.restoration_work = &work;
            const MergeResult res = merge(in);
            assert_chords_are_visible_pairs(res.submap, res.curve);
            ++merges;
        }
    }
    assert(work.renamed_region_chord_queries > 0 &&
           "[C91 §2.1 tex 72-74, §3.2 tex 240]: restoration finds a region's stored chord at an "
           "interior vertex candidate named by its other edge, after renaming it canonically in C");
    std::printf("  [PASS] renamed_region_chord_query (%zu merges, %zu renamed lookups found a "
                "chord)\n",
                merges, work.renamed_region_chord_queries);
}

static void assert_junction_inside_copies_keep_null_chords(const MergeResult& res,
                                                           std::size_t junction) {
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
                   "[C91 §2.1 tex 72, §3.2 tex 240]: a junction copy keeps only its null chord");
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
    std::size_t junction_turn_ends[2][2] = {{0, 0}, {0, 0}};
    std::size_t start_right_ends = 0;
    std::size_t null_chords = 0;
    std::size_t checked_chords = 0;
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
        ++coverage.checked_chords;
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
                    ++coverage.junction_turn_ends[outer_left ? 0 : 1][side];
                }
            }
            if (first && key.k == 4 * curve.num_edges())
                ++coverage.start_right_ends;
        }
    }
}

void assert_rebuild_numbering(const Submap& fused, const Polygon& curve, std::size_t junction,
                              TransportCoverage& coverage) {
    std::vector<PendingChord> chords;
    for (std::size_t ci = 0; ci < fused.num_chords(); ++ci) {
        const Chord& c = fused.chord(ci);
        assert(!c.dead && "[C91 §3.1 tex 226]: the rebuilt map has no dead chords");
        chords.push_back({c.symbolic_y(), c.left_edge, c.left_side, c.right_edge, c.right_side,
                          c.is_null_length});
    }
    [[maybe_unused]] auto first_end = [&](std::size_t i) {
        const ChordEndpoint left{chords[i].left_edge_c, chords[i].left_side, chords[i].y, i, true};
        const ChordEndpoint right{chords[i].right_edge_c, chords[i].right_side, chords[i].y, i,
                                  false};
        return chord_endpoint_precedes(curve, chords, right, left) ? right : left;
    };
    std::size_t junction_null = NONE;
    for (std::size_t i = 0; i < chords.size(); ++i) {
        if (i + 1 < chords.size()) {
            assert((!chords[i].is_null_length || chords[i + 1].is_null_length) &&
                   "[C91 §2.4 tex 138, §3.1 tex 226]: null-length chords are numbered after all "
                   "fused and kept chords");
            assert((chords[i].is_null_length != chords[i + 1].is_null_length ||
                    !chord_endpoint_precedes(curve, chords, first_end(i + 1), first_end(i))) &&
                   "[C91 §2.4 tex 138, §3.1 tex 226]: within each group chords are numbered by "
                   "the first endpoint met along the canonical traversal");
        }
        if (chords[i].is_null_length && chords[i].y.tag == curve.vertex(junction).index)
            junction_null = i;
    }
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

struct VisitCoverage {
    std::size_t visits = 0;
    std::size_t inside_turns = 0;
    std::size_t horizontal_edge_ends = 0;
    std::size_t collinear_runs = 0;
    std::size_t flat_extrema = 0;
    std::size_t monotone_self_chords = 0;
    std::size_t extremum_self_chords = 0;
};

void assert_every_visit_departs(const Polygon& curve, VisitCoverage& coverage) {
    const Submap full = build_full_visibility_map(curve);
    for (std::size_t index = 0; index < full.num_chords(); ++index) {
        const Chord& chord = full.chord(index);
        if (chord.dead || chord.is_null_length)
            continue;
        const std::size_t v = curve.local_index_of_tag(chord.y_tag);
        if (v == NONE || v == 0 || v + 1 >= curve.num_vertices() ||
            !symbolic_y_equal(chord.symbolic_y(), symbolic_y_of(curve.vertex(v))) ||
            !(chord.left_edge == v - 1 || chord.left_edge == v) ||
            !(chord.right_edge == v - 1 || chord.right_edge == v))
            continue;
        assert(chord_runs_through_infinity(curve, chord) &&
               (curve.is_y_extremum(v) == (chord.left_side == chord.right_side)) &&
               "[C91 §2.1 tex 60, tex 70-72]: a chord with both ends at v runs through infinity; "
               "at a monotone vertex it joins the two companions, at an extremum the outer copy "
               "to itself");
        ++(curve.is_y_extremum(v) ? coverage.extremum_self_chords : coverage.monotone_self_chords);
    }
    for (std::size_t v = 1; v + 1 < curve.num_vertices(); ++v) {
        const SymbolicY level = symbolic_y_of(curve.vertex(v));
        const Point& before = curve.vertex(v - 1);
        const Point& at = curve.vertex(v);
        const Point& after = curve.vertex(v + 1);
        const bool horizontal = before.y == at.y || after.y == at.y;
        const bool collinear =
            (at.x - before.x) * (after.y - before.y) == (at.y - before.y) * (after.x - before.x);
        const bool flat = curve.is_y_extremum(v) && horizontal;
        for (const Side side : {LEFT, RIGHT}) {
            bool real = false;
            bool null = false;
            for (std::size_t ci = 0; ci < full.num_chords(); ++ci) {
                const Chord& c = full.chord(ci);
                if (c.dead || !symbolic_y_equal(c.symbolic_y(), level))
                    continue;
                for (const auto& [edge, end_side] :
                     {std::pair{c.left_edge, c.left_side}, std::pair{c.right_edge, c.right_side}})
                    if ((edge == v - 1 || edge == v) && end_side == side)
                        (c.is_null_length ? null : real) = true;
            }
            assert((real ||
                    (null && curve.is_y_extremum(v) && is_inside_companion(curve, v, side, v))) &&
                   "[C91 §2.1 tex 70-72]: in V(C) every visit of a vertex on the double boundary "
                   "is where one of its horizontal rays leaves, or the inside copy of an extremum "
                   "carrying the zero-length chord");
            ++coverage.visits;
            coverage.inside_turns += !real;
            coverage.horizontal_edge_ends += horizontal;
            coverage.collinear_runs += collinear;
            coverage.flat_extrema += flat;
        }
    }
}

static void test_rebuild_transport_order() {
    TransportCoverage coverage;
    VisitCoverage visits;
    for (unsigned seed = 1; seed <= 6; ++seed)
        for (bool dup_ys : {false, true})
            for (CurveTransform transform :
                 {CurveTransform::none, CurveTransform::swap_axes, CurveTransform::rotate,
                  CurveTransform::half_turn, CurveTransform::mirror}) {
                DeterministicRandomGenerator rng(seed);
                UpPhase up(random_curve(rng, 30 + rng.next() % 30, dup_ys, transform));
                for (std::size_t lambda = 2; lambda <= up.graded().maximum_grade(); ++lambda) {
                    const std::size_t granularity = UpPhase::grade_granularity(lambda);
                    for (std::size_t i = 0; 2 * i + 1 < up.graded().num_chains(lambda - 1); ++i) {
                        Polygon c1 = up.graded().chain(lambda - 1, 2 * i);
                        Polygon c2 = up.graded().chain(lambda - 1, 2 * i + 1);
                        Submap s1 = up.chain_submap(lambda - 1, 2 * i);
                        Submap s2 = up.chain_submap(lambda - 1, 2 * i + 1);
                        enforce_granularity(s1, c1, granularity);
                        s1.normalize(c1);
                        enforce_granularity(s2, c2, granularity);
                        s2.normalize(c2);
                        UpPhaseRayShooter first_ray_shooter(up, s1, c1, lambda);
                        UpPhaseRayShooter second_ray_shooter(up, s2, c2, lambda);
                        const Polygon curve = up.graded().chain(lambda, i);
                        FusionState first_pass;
                        first_pass.junction_at_end = true;
                        fuse_submaps(first_pass, s1, c1, s2, c2, first_ray_shooter,
                                     second_ray_shooter);
                        FusionState second_pass;
                        second_pass.junction_at_end = false;
                        fuse_submaps(second_pass, s2, c2, s1, c1, second_ray_shooter,
                                     first_ray_shooter);
                        Submap fused;
                        rebuild_submap(fused, curve, s1, c1, s2, c2, first_pass, second_pass);
                        const std::size_t junction = c1.num_vertices() - 1;
                        assert_rebuild_numbering(fused, curve, junction, coverage);
                        assert_every_visit_departs(curve, visits);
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
    std::printf(
        "  rebuild transport: %zu chords (%zu null); junction ends left/right: plain "
        "%zu/%zu, outer copy left %zu/%zu, outer copy right "
        "%zu/%zu; start vertex right side %zu; extremum junction nulls kept %zu, numbered ahead of later nulls %zu; arcs whose S_i arc ends at a null chord %zu\n",
        coverage.checked_chords, coverage.null_chords, coverage.junction_plain_ends[0],
        coverage.junction_plain_ends[1], coverage.junction_turn_ends[0][0],
        coverage.junction_turn_ends[0][1], coverage.junction_turn_ends[1][0],
        coverage.junction_turn_ends[1][1], coverage.start_right_ends,
        coverage.junction_extremum_nulls, coverage.junction_null_before_later_nulls,
        coverage.input_arcs_at_null_chords);
    assert(coverage.junction_plain_ends[0] > 0 && coverage.junction_plain_ends[1] > 0 &&
           coverage.junction_turn_ends[0][0] > 0 && coverage.junction_turn_ends[1][1] > 0 &&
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
    std::printf("  vertex visits on merged curves: %zu (%zu inside turns); at a horizontal edge "
                "%zu, in a collinear run %zu, at a flat top or bottom %zu\n",
                visits.visits, visits.inside_turns, visits.horizontal_edge_ends,
                visits.collinear_runs, visits.flat_extrema);
    std::printf(
        "  self chords through infinity in V(C): %zu at monotone vertices, %zu at extrema\n",
        visits.monotone_self_chords, visits.extremum_self_chords);
    assert(
        visits.monotone_self_chords > 0 && visits.extremum_self_chords > 0 &&
        "[C91 §2.1 tex 60, tex 72]: self chords at monotone vertices and at extrema are checked");
    assert(visits.horizontal_edge_ends > 0 && visits.collinear_runs > 0 &&
           visits.flat_extrema > 0 &&
           "[C91 tex 47]: visits at horizontal edges, collinear runs and flat extrema are checked");
    std::printf("  [PASS] rebuild_transport_order\n");
}

static void test_piece_tip_ends() {
    RestorationWork work;
    work.brute_force_pieces = true;
    std::size_t merges = 0;
    for (unsigned seed = 1; seed <= 6; ++seed)
        for (bool dup_ys : {false, true})
            for (CurveTransform transform : {CurveTransform::none, CurveTransform::half_turn}) {
                DeterministicRandomGenerator rng(seed);
                UpPhase up(random_curve(rng, 30 + rng.next() % 30, dup_ys, transform));
                for (std::size_t lambda = 2; lambda <= up.graded().maximum_grade(); ++lambda) {
                    const std::size_t granularity = UpPhase::grade_granularity(lambda);
                    for (std::size_t i = 0; 2 * i + 1 < up.graded().num_chains(lambda - 1); ++i) {
                        Polygon c1 = up.graded().chain(lambda - 1, 2 * i);
                        Polygon c2 = up.graded().chain(lambda - 1, 2 * i + 1);
                        Submap s1 = up.chain_submap(lambda - 1, 2 * i);
                        Submap s2 = up.chain_submap(lambda - 1, 2 * i + 1);
                        enforce_granularity(s1, c1, granularity);
                        s1.normalize(c1);
                        enforce_granularity(s2, c2, granularity);
                        s2.normalize(c2);
                        UpPhaseRayShooter first_ray_shooter(up, s1, c1, lambda);
                        UpPhaseRayShooter second_ray_shooter(up, s2, c2, lambda);
                        UpPhaseArcCutter first_arc_cutter(up, s1, c1, lambda);
                        UpPhaseArcCutter second_arc_cutter(up, s2, c2, lambda);
                        MergeInput in;
                        in.first_curve = &c1;
                        in.second_curve = &c2;
                        in.first_submap = &s1;
                        in.second_submap = &s2;
                        in.first_granularity = in.second_granularity = in.granularity = granularity;
                        in.first_ray_shooter = &first_ray_shooter;
                        in.second_ray_shooter = &second_ray_shooter;
                        in.first_arc_cutter = &first_arc_cutter;
                        in.second_arc_cutter = &second_arc_cutter;
                        in.first_piece_count_bound = in.second_piece_count_bound =
                            UpPhaseArcCutter::piece_count_bound(lambda);
                        in.first_piece_granularity = in.second_piece_granularity =
                            UpPhaseArcCutter::piece_granularity(lambda);
                        in.restoration_work = &work;
                        const MergeResult res = merge(in);
                        assert_chords_are_visible_pairs(res.submap, res.curve);
                        assert_junction_inside_copies_keep_null_chords(res, c1.num_vertices() - 1);
                        ++merges;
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
    std::printf("  fusion region updates turning around a curve end: %zu at a_{m+1}, %zu at a "
                "chord end\n",
                work.fusion_endpoint_turns_at_companion, work.fusion_endpoint_turns_at_chord_end);
    assert(work.fusion_endpoint_turns_at_companion > 0 &&
           work.fusion_endpoint_turns_at_chord_end > 0 &&
           "[C91 §2.1 tex 72, §3.1 tex 179-181]: at C1's end the clockwise walk turns from one "
           "side of the junction edge to its duplicate on the other side, so a case (i) region "
           "update at a_{m+1}, or at a chord end on that duplicate pair, reads its orientation "
           "across the turn");
    assert(work.spans_ending_at_junction > 0 && work.brute_force_span_pairs > 0 &&
           "[C91 §3.2 tex 244-246]: arcs ending at a copy of C1 ∩ C2 are searched through their "
           "last piece and checked against brute force");
    std::printf("  tip partner ends %zu (%zu with the other end in the piece); piece "
                "choices with a partner prime %zu\n",
                work.tip_partner_ends, work.tip_partner_ends_other_in,
                work.tip_partner_piece_choices);
    std::printf("  shared piece vertices %zu, found at a later piece's shared start %zu; spans "
                "ending at the junction %zu; brute-forced span pairs %zu\n",
                work.shared_piece_vertices, work.found_at_shared_piece_start,
                work.spans_ending_at_junction, work.brute_force_span_pairs);
    std::printf("  [PASS] piece_tip_ends (%zu merges; tip ends %zu left, %zu right; junction %zu; "
                "valley start %zu with b, %zu without; valley end %zu; peak %zu)\n",
                merges, work.plain_tip_ends[0], work.plain_tip_ends[1], work.junction_start_ends,
                work.valley_start_tip_with_b, work.valley_start_tip_without_b, work.valley_end_tip,
                work.peak_tip);
}

static void test_direct_merge(bool dup_ys) {
    DeterministicRandomGenerator rng(7);
    UpPhase up(random_curve(rng, 40, dup_ys));
    assert(up.graded().maximum_grade() == 6);

    const std::size_t lambda = 3;
    const std::size_t granularity = UpPhase::grade_granularity(lambda);
    Polygon c1 = up.graded().chain(2, 2);
    Polygon c2 = up.graded().chain(2, 3);
    Submap s1 = up.chain_submap(2, 2);
    Submap s2 = up.chain_submap(2, 3);

    enforce_granularity(s1, c1, granularity);
    s1.normalize(c1);
    enforce_granularity(s2, c2, granularity);
    s2.normalize(c2);

    UpPhaseRayShooter first_ray_shooter(up, s1, c1, lambda);
    UpPhaseRayShooter second_ray_shooter(up, s2, c2, lambda);
    UpPhaseArcCutter first_arc_cutter(up, s1, c1, lambda);
    UpPhaseArcCutter second_arc_cutter(up, s2, c2, lambda);

    MergeInput in;
    in.first_curve = &c1;
    in.second_curve = &c2;
    in.first_submap = &s1;
    in.second_submap = &s2;
    in.first_granularity = in.second_granularity = in.granularity = granularity;
    in.first_ray_shooter = &first_ray_shooter;
    in.second_ray_shooter = &second_ray_shooter;
    in.first_arc_cutter = &first_arc_cutter;
    in.second_arc_cutter = &second_arc_cutter;
    in.first_piece_count_bound = in.second_piece_count_bound =
        UpPhaseArcCutter::piece_count_bound(lambda);
    in.first_piece_granularity = in.second_piece_granularity =
        UpPhaseArcCutter::piece_granularity(lambda);

    MergeResult res = merge(in);
    assert(res.curve.num_vertices() == c1.num_vertices() + c2.num_vertices() - 1 &&
           res.curve.table_offset() == c1.table_offset() &&
           "[C91 §3 tex 160]: C = C₁ ∪ C₂ sharing the junction vertex");
    assert_canonical(res.submap, res.curve, granularity);
    assert_chords_are_visible_pairs(res.submap, res.curve);

    std::printf("  [PASS] direct_merge (dup_ys=%d, chords=%zu)\n", (int)dup_ys,
                res.submap.num_live_chords());
}

static void test_ray_shooting_vs_naive(bool dup_ys,
                                       CurveTransform transform = CurveTransform::none) {
    for (unsigned seed = 11; seed <= 13; ++seed) {
        DeterministicRandomGenerator rng(seed);
        const std::size_t n = 20 + rng.next() % 40;
        UpPhase up(random_curve(rng, n, dup_ys, transform));

        for (std::size_t lam = 2; lam <= up.graded().maximum_grade(); ++lam) {
            const std::size_t i = rng.next() % up.graded().num_chains(lam);
            const Polygon& c = up.graded().chain(lam, i);
            const RayShootingStructure& rs = up.chain_structure(lam, i);

            auto compare = [&](const Point& p, const SymbolicY& sy, Side dir,
                               std::size_t src_edge) {
                const Exact off = perturbed_x_offset(c, sy, src_edge);
                RayHit a = rs.shoot_toward_boundary(p, dir, off);
                RayHit b = naive_first_contact(c, p, sy, dir, src_edge);
                assert(a.hit == b.hit && "[C91 §3.4 Lemma 3.6]: structure and naive "
                                         "shooter must agree on hit existence");
                if (a.hit) {
                    bool same_label = (a.edge == b.edge);
                    if (!same_label && a.x == b.x) {
                        const std::size_t v = std::max(a.edge, b.edge);
                        same_label = (a.edge + 1 == b.edge || b.edge + 1 == a.edge) &&
                                     v < c.num_vertices() &&
                                     symbolic_y_equal(sy, symbolic_y_of(c.vertex(v))) &&
                                     !c.is_y_extremum(v);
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
    std::printf("  [PASS] ray_shooting_vs_naive (dup_ys=%d)\n", (int)dup_ys);
}

static void test_restoration_face_tie() {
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
                assert_chords_are_visible_pairs(s, c);
            }
    }
    std::printf("  [PASS] restoration_face_tie\n");
}

static void test_double_identify_on_merged(bool dup_ys) {
    DeterministicRandomGenerator rng(17);
    UpPhase up(random_curve(rng, 50, dup_ys));

    const Polygon& c = up.graded().chain(up.graded().maximum_grade(), 0);
    Submap s = up.chain_submap(up.graded().maximum_grade(), 0);
    s.compact();

    auto reference = [&](std::size_t e, const SymbolicY& qy) {
        std::vector<std::size_t> out;
        for (std::size_t ai = 0; ai < s.num_arcs(); ++ai) {
            if (s.arc(ai).dead)
                continue;
            const Arc& a = s.arc(ai);
            Subarc full;
            full.first_edge = a.first_edge;
            full.first_side = a.first_side;
            full.last_edge = a.last_edge;
            full.last_side = a.last_side;
            full.first_y = s.arc_start_symbolic_y(ai, c);
            full.last_y = s.arc_end_symbolic_y(ai, c);
            if (subarc_contains_point(full, c, e, LEFT, qy, 0, c.num_vertices() - 1) ||
                subarc_contains_point(full, c, e, RIGHT, qy, 0, c.num_vertices() - 1))
                out.push_back(ai);
        }
        return out;
    };

    for (std::size_t e = 0; e < c.num_edges(); ++e) {
        const auto& ed = c.edge(e);

        SymbolicY sy0 = symbolic_y_of(c.vertex(ed.start_idx));
        SymbolicY sy1 = symbolic_y_of(c.vertex(ed.end_idx));
        if (symbolic_y_greater(sy0, sy1))
            std::swap(sy0, sy1);
        for (std::size_t v = 0; v < c.num_vertices(); ++v) {
            SymbolicY qy = symbolic_y_of(c.vertex(v));
            if (symbolic_y_less(qy, sy0) || symbolic_y_greater(qy, sy1))
                continue;
            auto res = s.double_identify(e, qy, c);
            auto ref = reference(e, qy);
            assert(res.count == ref.size() && "[C91 §2.4 tex 144]: double_identify must return "
                                              "EXACTLY the arcs containing the queried edge");
            for (std::size_t ai : ref) {
                bool found = false;
                for (std::size_t k = 0; k < res.count; ++k)
                    found = found || res.arcs[k] == ai;
                assert(found);
            }
        }
    }
    std::printf("  [PASS] double_identify_on_merged (dup_ys=%d)\n", (int)dup_ys);
}

int main() {
    test_rebuild_transport_order();
    std::printf("[C91 §3 e2e tests]:\n");
    test_restoration_face_tie();
    test_renamed_region_chord_query();
    test_piece_tip_ends();
    for (bool dup : {false, true}) {
        for (CurveTransform transform : {CurveTransform::none, CurveTransform::swap_axes,
                                         CurveTransform::rotate, CurveTransform::half_turn}) {
            test_merged_portions_vs_naive(dup, transform);
            test_ray_shooting_vs_naive(dup, transform);
        }
        test_direct_merge(dup);
        test_double_identify_on_merged(dup);
    }
    std::printf("[C91 §3 e2e tests]: all passed\n");
    return 0;
}
