#include "merge/merge.h"
#include "merge/ray_shooting.h"
#include "support/assertions.h"
#include "support/cases.h"
#include "support/oracles.h"
#include "support/pipeline_fixtures.h"

#include <cassert>

using namespace chazelle;

using chazelle::test::require_assertion_abort;

namespace {

struct StubRayShooter : RayShootingOracle {
    RayHit shoot(Point, Side, std::size_t, const Subarc&,
                 SourceOffset = SOURCE_OFFSET_NONE) const override {
        assert(false && "[C91 §3.0 tex 169]: only the merge precondition checks see this oracle, "
                        "and they never shoot");
        return {};
    }
};

struct StubArcCutter : ArcCuttingOracle {
    std::vector<ArcPiece> cut(std::size_t, const Subarc&) const override {
        assert(false && "[C91 §3.1 tex 238, §3.2 tex 267]: chordless inputs fuse into a map whose "
                        "only chords are those of the junction, which is conformal, so no arc "
                        "is ever cut");
        return {};
    }
};

const StubRayShooter STUB_RAY;
const StubArcCutter STUB_ARC;

struct OracleRig {
    test::ArcRayShooter first_ray_shooter, second_ray_shooter;
    OracleRig(const Submap& first_submap, const Polygon& first_curve, std::size_t g1,
              const Submap& second_submap, const Polygon& second_curve, std::size_t g2)
        : first_ray_shooter(first_submap, first_curve, g1),
          second_ray_shooter(second_submap, second_curve, g2) {}
};

MergeInput make_input(const Polygon& first_curve, const Polygon& second_curve,
                      const Submap& first_submap, const Submap& second_submap, std::size_t g1,
                      std::size_t g2, std::size_t g) {
    return test::merge_input(first_curve, second_curve, first_submap, second_submap, g1, g2, g,
                             STUB_RAY, STUB_RAY, STUB_ARC, STUB_ARC, 1, 1);
}

const Polygon& input_P() {
    static Polygon input_curve({{0, 0, 0}, {3, 3, 1}, {5, 5, 2}, {7, 2, 3}, {10, 8, 4}});
    return input_curve;
}
Polygon make_C1() {
    return input_P().subchain(0, 3);
}
Polygon make_C2() {
    return input_P().subchain(2, 3);
}

void check_valid_preconditions() {
    auto first_curve = make_C1();
    auto second_curve = make_C2();
    auto first_submap = test::chordless_submap(first_curve);
    auto second_submap = test::chordless_submap(second_curve);

    auto in = make_input(first_curve, second_curve, first_submap, second_submap, 4, 4, 4);
    assert_merge_preconditions(in);
}

void check_merged_curve() {
    auto first_curve = make_C1();
    auto second_curve = make_C2();
    auto first_submap = test::chordless_submap(first_curve);
    auto second_submap = test::chordless_submap(second_curve);

    OracleRig rig(first_submap, first_curve, 4, second_submap, second_curve, 4);
    auto in = make_input(first_curve, second_curve, first_submap, second_submap, 4, 4, 4);
    in.first_ray_shooter = &rig.first_ray_shooter;
    in.second_ray_shooter = &rig.second_ray_shooter;
    auto result = merge(in);
    chazelle::test::assert_geometric_submap(result.submap, result.curve);

    assert(result.curve.num_vertices() == 5 && result.curve.num_edges() == 4 &&
           "[C91 §3 tex 160]: the merged curve is C1 u C2, the 4-edge chain P with the shared "
           "vertex v2 counted once");
    for (std::size_t v = 0; v < 5; ++v)
        assert(result.curve.vertex(v).index == v &&
               "[C91 §3 tex 160]: the merged curve lists the vertices of P in input order");

    assert(result.curve.vertex(0).x == 0.0 && result.curve.vertex(0).y == 0.0 &&
           result.curve.vertex(2).x == 5.0 && result.curve.vertex(2).y == 5.0 &&
           result.curve.vertex(4).x == 10.0 && result.curve.vertex(4).y == 8.0 &&
           "[C91 §3 tex 160]: the merged curve keeps the coordinates of P at its first vertex, "
           "the junction C1 n C2 and its last vertex");
}

void check_gamma_ordering() {
    auto first_curve = make_C1();
    auto second_curve = make_C2();
    auto first_submap = test::chordless_submap(first_curve);
    auto second_submap = test::chordless_submap(second_curve);

    assert_merge_preconditions(
        make_input(first_curve, second_curve, first_submap, second_submap, 5, 5, 5));

    assert_merge_preconditions(
        make_input(first_curve, second_curve, first_submap, second_submap, 4, 5, 10));

    assert_merge_preconditions(
        make_input(first_curve, second_curve, first_submap, second_submap, 4, 5, 5));
}

void check_shared_vertex() {
    Polygon input_curve({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}});
    Polygon first_curve = input_curve.subchain(0, 2);
    Polygon second_curve = input_curve.subchain(1, 2);
    auto first_submap = test::chordless_submap(first_curve);
    auto second_submap = test::chordless_submap(second_curve);

    OracleRig rig(first_submap, first_curve, 2, second_submap, second_curve, 2);
    auto in = make_input(first_curve, second_curve, first_submap, second_submap, 2, 2, 2);
    in.first_ray_shooter = &rig.first_ray_shooter;
    in.second_ray_shooter = &rig.second_ray_shooter;
    auto result = merge(in);
    chazelle::test::assert_geometric_submap(result.submap, result.curve);

    assert(result.curve.num_vertices() == 3 && result.curve.num_edges() == 2 &&
           "[C91 §3 tex 160]: two one-edge curves sharing a vertex merge into a 2-edge chain");

    assert(result.curve.vertex(1).x == 1.0 && result.curve.vertex(1).y == 1.0 &&
           result.curve.vertex(1).index == 1 &&
           "[C91 §3 tex 160]: the shared vertex C1 n C2 is the middle vertex of the merged "
           "curve");
}

void check_merged_edges() {
    Polygon input_curve({{0, 0, 0}, {2, 3, 1}, {4, 1, 2}, {5, 5, 3}, {7, 2, 4}, {9, 6, 5}});
    Polygon first_curve = input_curve.subchain(0, 4);
    Polygon second_curve = input_curve.subchain(3, 3);
    auto first_submap = test::chordless_submap(first_curve);
    auto second_submap = test::chordless_submap(second_curve);

    OracleRig rig(first_submap, first_curve, 6, second_submap, second_curve, 6);
    auto in = make_input(first_curve, second_curve, first_submap, second_submap, 6, 6, 6);
    in.first_ray_shooter = &rig.first_ray_shooter;
    in.second_ray_shooter = &rig.second_ray_shooter;
    auto result = merge(in);
    chazelle::test::assert_geometric_submap(result.submap, result.curve);

    assert(result.curve.num_vertices() == 6 && result.curve.num_edges() == 5 &&
           "[C91 §3 tex 160]: a 3-edge and a 2-edge curve sharing v3 merge into the 5-edge "
           "chain P");
}

void check_conformality_required() {
    auto first_curve = make_C1();
    auto second_curve = make_C2();
    auto first_submap = test::chordless_submap(first_curve);
    auto second_submap = test::chordless_submap(second_curve);

    assert(first_submap.is_conformal() && second_submap.is_conformal() &&
           "fixture: a chordless submap is one region of degree 0, so it is conformal");

    assert_merge_preconditions(
        make_input(first_curve, second_curve, first_submap, second_submap, 4, 4, 4));
}

Polygon make_segment_curve() {
    return Polygon({{0, 0, 100}, {1, 1, 101}});
}
Submap make_segment_submap(const Polygon& curve) {
    Submap s;
    s.add_node();
    s.start_vertex = 0;
    s.end_vertex = 1;

    Arc a{};
    a.first_edge = 0;
    a.last_edge = 0;
    a.first_side = LEFT;
    a.last_side = RIGHT;
    a.region_node = 0;
    a.edge_count = 2 * 1;
    std::size_t ai0 = s.add_arc(a);
    assert(s.start_arc == ai0 && s.end_arc == ai0 &&
           "fixture: the single arc passes through both endpoints of the segment");
    s.build_tree_decomposition();
    chazelle::test::assert_geometric_submap(s, curve);
    return s;
}

void check_cut_postconditions_valid() {
    Polygon curve = make_segment_curve();
    Subarc target = test::full_subarc(curve, 0, LEFT, 0);
    Submap submap = make_segment_submap(curve);

    ArcPiece p;
    p.subarc = target;
    p.submap = &submap;
    p.curve = &curve;
    p.is_boundary_piece = false;
    assert_cut_postconditions(curve, target, &p, 1, 4, 2);
}

void check_cut_count_zero_fires() {
    require_assertion_abort([] {
        Subarc t{0, LEFT, 0, LEFT};
        Polygon curve = make_segment_curve();
        ArcPiece p{};
        assert_cut_postconditions(curve, t, &p, 0, 4, 1);
    });
}

void check_cut_count_exceeds_bound_fires() {
    require_assertion_abort([] {
        Subarc t{0, LEFT, 0, LEFT};
        Polygon curve = make_segment_curve();
        Submap submap = make_segment_submap(curve);
        ArcPiece pieces[5];
        for (auto& p : pieces) {
            p.subarc = {0, LEFT, 0, LEFT};
            p.submap = &submap;
            p.curve = &curve;
            p.is_boundary_piece = false;
        }
        assert_cut_postconditions(curve, t, pieces, 5, 4, 1);
    });
}

void check_cut_first_endpoint_mismatch_fires() {
    require_assertion_abort([] {
        Subarc target{0, LEFT, 1, LEFT};
        Polygon curve = make_segment_curve();
        Submap submap = make_segment_submap(curve);
        ArcPiece p;
        p.subarc = {1, LEFT, 1, LEFT};
        p.submap = &submap;
        p.curve = &curve;
        p.is_boundary_piece = false;
        assert_cut_postconditions(curve, target, &p, 1, 4, 1);
    });
}

void check_cut_last_endpoint_mismatch_fires() {
    require_assertion_abort([] {
        Subarc target{0, LEFT, 1, LEFT};
        Polygon curve = make_segment_curve();
        Submap submap = make_segment_submap(curve);
        ArcPiece p;
        p.subarc = {0, LEFT, 0, LEFT};
        p.submap = &submap;
        p.curve = &curve;
        p.is_boundary_piece = false;
        assert_cut_postconditions(curve, target, &p, 1, 4, 1);
    });
}

void check_cut_double_back_fires() {
    require_assertion_abort([] {
        Subarc target{0, LEFT, 0, RIGHT};
        Polygon curve = make_segment_curve();
        Submap submap = make_segment_submap(curve);
        ArcPiece p;
        p.subarc = {0, LEFT, 0, RIGHT};
        p.submap = &submap;
        p.curve = &curve;
        p.is_boundary_piece = false;
        assert_cut_postconditions(curve, target, &p, 1, 4, 1);
    });
}

void check_cut_non_clockwise_left_fires() {
    require_assertion_abort([] {
        Subarc target{1, LEFT, 0, LEFT};
        Polygon curve = make_segment_curve();
        Submap submap = make_segment_submap(curve);
        ArcPiece p;
        p.subarc = {1, LEFT, 0, LEFT};
        p.submap = &submap;
        p.curve = &curve;
        p.is_boundary_piece = false;
        assert_cut_postconditions(curve, target, &p, 1, 4, 1);
    });
}

void check_cut_interior_boundary_piece_fires() {
    require_assertion_abort([] {
        Subarc target{0, LEFT, 0, LEFT};
        Polygon curve = make_segment_curve();
        Submap submap = make_segment_submap(curve);
        ArcPiece pieces[3];
        for (auto& p : pieces) {
            p.subarc = {0, LEFT, 0, LEFT};
            p.submap = &submap;
            p.curve = &curve;
            p.is_boundary_piece = false;
        }
        pieces[1].is_boundary_piece = true;
        pieces[1].submap = nullptr;
        pieces[1].curve = nullptr;
        assert_cut_postconditions(curve, target, pieces, 3, 4, 1);
    });
}

void check_cut_non_boundary_null_submap_fires() {
    require_assertion_abort([] {
        Subarc target{0, LEFT, 0, LEFT};
        Polygon curve = make_segment_curve();
        ArcPiece p;
        p.subarc = {0, LEFT, 0, LEFT};
        p.submap = nullptr;
        p.curve = nullptr;
        p.is_boundary_piece = false;
        assert_cut_postconditions(curve, target, &p, 1, 4, 1);
    });
}

void check_cut_boundary_multi_edge_fires() {
    require_assertion_abort([] {
        Subarc target{0, LEFT, 1, LEFT};
        Polygon curve = make_segment_curve();
        ArcPiece pieces[2];
        pieces[0].subarc = {0, LEFT, 1, LEFT};
        pieces[0].is_boundary_piece = true;
        pieces[0].submap = nullptr;
        pieces[0].curve = nullptr;
        pieces[1].subarc = {1, LEFT, 1, LEFT};
        pieces[1].is_boundary_piece = true;
        pieces[1].submap = nullptr;
        pieces[1].curve = nullptr;
        assert_cut_postconditions(curve, target, pieces, 2, 4, 1);
    });
}

void check_cut_exact_endpoint_asserts() {
    require_assertion_abort([] {
        Polygon curve({{0, 0, 0}, {4, 4, 1}});
        Subarc target = test::full_subarc(curve, 0, LEFT, 0);
        ArcPiece p;
        p.is_boundary_piece = true;
        p.subarc = target;
        p.subarc.last_y = {3.0, 42};
        assert_cut_postconditions(curve, target, &p, 1, 2, 2);
    });
    require_assertion_abort([] {
        Polygon curve({{0, 0, 0}, {4, 4, 1}});
        Subarc target = test::full_subarc(curve, 0, LEFT, 0);
        ArcPiece p[2];
        for (auto& x : p) {
            x.is_boundary_piece = true;
            x.subarc = target;
        }
        p[0].subarc.last_y = {1.0, 42};
        p[1].subarc.first_y = {2.0, 43};
        assert_cut_postconditions(curve, target, p, 2, 2, 2);
    });
}

void check_merge_preconds_null_curve_fires() {
    require_assertion_abort([] {
        auto second_curve = make_C2();
        auto second_submap = test::chordless_submap(second_curve);
        Polygon C1stub({{0, 0, 0}, {1, 1, 1}});
        auto first_submap = test::chordless_submap(C1stub);
        MergeInput in;
        in.first_curve = nullptr;
        in.second_curve = &second_curve;
        in.first_submap = &first_submap;
        in.second_submap = &second_submap;
        in.first_granularity = 1;
        in.second_granularity = 1;
        in.granularity = 1;
        in.first_ray_shooter = &STUB_RAY;
        in.second_ray_shooter = &STUB_RAY;
        in.first_arc_cutter = &STUB_ARC;
        in.second_arc_cutter = &STUB_ARC;
        assert_merge_preconditions(in);
    });
}

void check_merge_preconds_unshared_junction_fires() {
    require_assertion_abort([] {
        Polygon first_curve({{0, 0, 0}, {1, 1, 1}});
        Polygon second_curve({{2, 2, 2}, {3, 3, 3}});
        auto first_submap = test::chordless_submap(first_curve);
        auto second_submap = test::chordless_submap(second_curve);
        assert_merge_preconditions(
            make_input(first_curve, second_curve, first_submap, second_submap, 1, 1, 1));
    });
}

void check_merge_preconds_gamma_order_fires() {
    require_assertion_abort([] {
        auto first_curve = make_C1();
        auto second_curve = make_C2();
        auto first_submap = test::chordless_submap(first_curve);
        auto second_submap = test::chordless_submap(second_curve);
        assert_merge_preconditions(
            make_input(first_curve, second_curve, first_submap, second_submap, 5, 3, 5));
    });
}

void check_merge_preconds_gamma_target_low_fires() {
    require_assertion_abort([] {
        auto first_curve = make_C1();
        auto second_curve = make_C2();
        auto first_submap = test::chordless_submap(first_curve);
        auto second_submap = test::chordless_submap(second_curve);
        assert_merge_preconditions(
            make_input(first_curve, second_curve, first_submap, second_submap, 2, 5, 3));
    });
}

void check_merge_preconds_null_oracle_fires() {
    require_assertion_abort([] {
        auto first_curve = make_C1();
        auto second_curve = make_C2();
        auto first_submap = test::chordless_submap(first_curve);
        auto second_submap = test::chordless_submap(second_curve);
        auto in = make_input(first_curve, second_curve, first_submap, second_submap, 2, 2, 2);
        in.first_ray_shooter = nullptr;
        assert_merge_preconditions(in);
    });
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(
        argc, argv,
        {{"valid-preconditions", check_valid_preconditions},
         {"merged-curve", check_merged_curve},
         {"gamma-ordering", check_gamma_ordering},
         {"shared-vertex", check_shared_vertex},
         {"merged-edges", check_merged_edges},
         {"conformality-required", check_conformality_required},
         {"cut-postconditions-valid", check_cut_postconditions_valid},
         {"cut-exact-endpoint-asserts", check_cut_exact_endpoint_asserts},
         {"cut-count-zero-fires", check_cut_count_zero_fires},
         {"cut-count-exceeds-bound-fires", check_cut_count_exceeds_bound_fires},
         {"cut-first-endpoint-mismatch-fires", check_cut_first_endpoint_mismatch_fires},
         {"cut-last-endpoint-mismatch-fires", check_cut_last_endpoint_mismatch_fires},
         {"cut-double-back-fires", check_cut_double_back_fires},
         {"cut-non-clockwise-left-fires", check_cut_non_clockwise_left_fires},
         {"cut-interior-boundary-piece-fires", check_cut_interior_boundary_piece_fires},
         {"cut-non-boundary-null-submap-fires", check_cut_non_boundary_null_submap_fires},
         {"cut-boundary-multi-edge-fires", check_cut_boundary_multi_edge_fires},
         {"merge-preconds-null-curve-fires", check_merge_preconds_null_curve_fires},
         {"merge-preconds-unshared-junction-fires", check_merge_preconds_unshared_junction_fires},
         {"merge-preconds-gamma-order-fires", check_merge_preconds_gamma_order_fires},
         {"merge-preconds-gamma-target-low-fires", check_merge_preconds_gamma_target_low_fires},
         {"merge-preconds-null-oracle-fires", check_merge_preconds_null_oracle_fires}});
}
