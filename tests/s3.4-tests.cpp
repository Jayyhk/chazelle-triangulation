#include "merge/conformality.h"
#include "merge/fusion.h"
#include "merge/granularity.h"
#include "merge/merge.h"
#include "merge/ray_shooting.h"
#include "polygon/polygon.h"
#include "submap/chord_inventory.h"
#include "submap/submap.h"
#include "support/arc_ray_shooter.h"
#include "support/assertions.h"
#include "support/random.h"
#include "visibility/naive_visibility.h"
#include "visibility/up_phase.h"

#include <algorithm>
#include <cassert>
#include <cstdio>
#include <memory>
#include <vector>

using namespace chazelle;
using chazelle::test::DeterministicRandomGenerator;
using chazelle::test::require_assertion_abort;

static const Polygon& input_P() {
    static Polygon input_curve({{0, 0, 0},
                                {2, 20, 1},
                                {4, 6, 2},
                                {6, 24, 3},
                                {8, 4, 4},
                                {10, 22, 5},
                                {12, 5, 6},
                                {14, 26, 7},
                                {16, 2, 8},
                                {18, 23, 9},
                                {20, 4.5, 10},
                                {22, 25, 11},
                                {24, 1, 12}});
    return input_curve;
}
static Polygon make_C() {
    return input_P().subchain(0, 13);
}
static Polygon make_C1() {
    return input_P().subchain(0, 8);
}
static Polygon make_C2() {
    return input_P().subchain(7, 6);
}

static Submap make_chordless_normal(const Polygon& poly) {
    Submap s;
    s.add_node();
    s.start_vertex = 0;
    s.end_vertex = poly.num_vertices() - 1;
    Arc a{};
    a.first_edge = 0;
    a.last_edge = 0;
    a.first_side = LEFT;
    a.last_side = RIGHT;
    a.region_node = 0;
    a.edge_count = 2 * poly.num_edges();
    std::size_t ai0 = s.add_arc(a);
    assert(s.start_arc == ai0 && s.end_arc == ai0);
    s.build_tree_decomposition();
    return s;
}

struct CombFixture {
    Polygon curve, first_curve, second_curve;
    Submap first_submap, second_submap;
    Submap submap;
    CombFixture()
        : curve(make_C()), first_curve(make_C1()), second_curve(make_C2()),
          first_submap(make_chordless_normal(first_curve)),
          second_submap(make_chordless_normal(second_curve)) {
        build();
    }
    void build() {
        for (int i = 0; i < 9; ++i)
            submap.add_node();
        auto add = [&](std::size_t fe, Side fs, std::size_t le, Side ls, std::size_t region,
                       std::size_t count) -> std::size_t {
            Arc a{};
            a.first_edge = fe;
            a.first_side = fs;
            a.last_edge = le;
            a.last_side = ls;
            a.region_node = region;
            a.edge_count = count;
            return submap.add_arc(a);
        };
        submap.start_vertex = 0;
        submap.end_vertex = 12;

        add(7, LEFT, 7, LEFT, 7, 0);
        add(7, LEFT, 11, RIGHT, 0, 6);
        add(11, RIGHT, 10, RIGHT, 6, 2);
        add(9, RIGHT, 9, RIGHT, 0, 0);
        add(9, RIGHT, 8, RIGHT, 5, 2);
        add(8, RIGHT, 7, RIGHT, 0, 2);
        add(7, RIGHT, 7, RIGHT, 4, 1);
        add(6, RIGHT, 6, RIGHT, 8, 0);
        add(6, RIGHT, 6, RIGHT, 4, 1);
        add(5, RIGHT, 5, RIGHT, 0, 0);
        add(5, RIGHT, 4, RIGHT, 3, 2);
        add(4, RIGHT, 3, RIGHT, 0, 2);
        add(3, RIGHT, 2, RIGHT, 2, 2);
        add(1, RIGHT, 1, RIGHT, 0, 0);
        add(1, RIGHT, 0, RIGHT, 1, 2);
        add(0, RIGHT, 6, LEFT, 0, 8);
        auto chord = [&](std::size_t le, Side lsd, Chord::AdjArcs ladj, std::size_t re, Side rsd,
                         Chord::AdjArcs radj, const Exact& y, std::size_t tag, std::size_t r0,
                         std::size_t r1, bool null_len = false) {
            Chord c{};
            c.left_edge = le;
            c.left_side = lsd;
            c.left_adj = ladj;
            c.right_edge = re;
            c.right_side = rsd;
            c.right_adj = radj;
            c.y = y;
            c.y_tag = tag;
            c.region[0] = r0;
            c.region[1] = r1;
            c.is_null_length = null_len;
            submap.add_chord(c);
        };
        chord(0, RIGHT, {{14, 15}, 2}, 1, RIGHT, {{13}, 1}, 6.0, 2, 0, 1);
        chord(2, RIGHT, {{12}, 1}, 3, RIGHT, {{11, 12}, 2}, 6.0, 2, 0, 2);
        chord(4, RIGHT, {{10, 11}, 2}, 5, RIGHT, {{9}, 1}, 5.0, 6, 0, 3);
        chord(6, RIGHT, {{8}, 1}, 7, RIGHT, {{5, 6}, 2}, 5.0, 6, 0, 4);
        chord(8, RIGHT, {{4, 5}, 2}, 9, RIGHT, {{3}, 1}, 4.5, 10, 0, 5);
        chord(10, RIGHT, {{2}, 1}, 11, RIGHT, {{1, 2}, 2}, 4.5, 10, 0, 6);
        chord(6, LEFT, {{15}, 1}, 7, LEFT, {{0}, 1}, 26.0, 7, 0, 7);
        chord(7, RIGHT, {{6}, 1}, 6, RIGHT, {{7}, 1}, 26.0, 7, 4, 8, true);

        assert(submap.start_arc == 15 && submap.end_arc == 1);
    }
};

struct SafeArcCutter : ArcCuttingOracle {
    const Polygon* input_curve;
    std::size_t piece_len;
    mutable std::vector<std::unique_ptr<Polygon>> curves;
    mutable std::vector<std::unique_ptr<Submap>> submaps;
    bool full_maps = false;

    SafeArcCutter(const Polygon* ci, std::size_t pl, bool full = false)
        : input_curve(ci), piece_len(pl), full_maps(full) {}

    std::vector<ArcPiece> cut_side_range(const Subarc& leg, bool target_first,
                                         bool target_last) const {
        const Side s = leg.first_side;
        const std::size_t lo = std::min(leg.first_edge, leg.last_edge);
        const std::size_t hi = std::max(leg.first_edge, leg.last_edge);
        const bool blo = (s == LEFT) ? target_first : target_last;
        const bool bhi = (s == LEFT) ? target_last : target_first;

        auto boundary_piece = [&](std::size_t e) {
            ArcPiece p;
            p.subarc = Subarc{e, s, e, s};
            p.is_boundary_piece = true;
            return p;
        };
        auto middle_piece = [&](std::size_t a, std::size_t b) {
            std::vector<Point> vs;
            for (std::size_t v = a; v <= b + 1; ++v)
                vs.push_back(input_curve->vertex(v));
            curves.push_back(std::make_unique<Polygon>(std::move(vs)));
            if (full_maps) {
                Submap full = build_full_visibility_map(*curves.back());
                full.normalize(*curves.back());
                submaps.push_back(std::make_unique<Submap>(std::move(full)));
            } else {
                submaps.push_back(std::make_unique<Submap>(make_chordless_normal(*curves.back())));
            }
            ArcPiece p;
            p.subarc = (s == LEFT) ? Subarc{a, s, b, s} : Subarc{b, s, a, s};
            p.curve = curves.back().get();
            p.submap = submaps.back().get();
            return p;
        };

        std::vector<ArcPiece> out;
        if (lo == hi && (blo || bhi)) {
            out.push_back(boundary_piece(lo));
            return out;
        }
        std::size_t mlo = lo + (blo ? 1 : 0);
        std::size_t mhi = hi - (bhi ? 1 : 0);
        std::vector<std::size_t> chunk_lo, chunk_hi;
        for (std::size_t a = mlo; a <= mhi; a += piece_len) {
            chunk_lo.push_back(a);
            chunk_hi.push_back(std::min(a + piece_len - 1, mhi));
        }
        if (s == LEFT) {
            if (blo)
                out.push_back(boundary_piece(lo));
            for (std::size_t k = 0; k < chunk_lo.size(); ++k)
                out.push_back(middle_piece(chunk_lo[k], chunk_hi[k]));
            if (bhi)
                out.push_back(boundary_piece(hi));
        } else {
            if (bhi)
                out.push_back(boundary_piece(hi));
            for (std::size_t k = chunk_lo.size(); k-- > 0;)
                out.push_back(middle_piece(chunk_lo[k], chunk_hi[k]));
            if (blo)
                out.push_back(boundary_piece(lo));
        }
        return out;
    }

    std::vector<ArcPiece> cut(std::size_t, const Subarc& target) const override {
        ArcSideRange ranges[3];
        std::size_t nl = subarc_side_ranges(target, 0, input_curve->num_vertices() - 1, ranges);
        std::vector<ArcPiece> out;
        for (std::size_t g = 0; g < nl; ++g) {
            Subarc subarc_on_side =
                (ranges[g].side == LEFT)
                    ? Subarc{ranges[g].first_edge, LEFT, ranges[g].last_edge, LEFT}
                    : Subarc{ranges[g].last_edge, RIGHT, ranges[g].first_edge, RIGHT};
            auto pieces = cut_side_range(subarc_on_side, g == 0, g + 1 == nl);
            out.insert(out.end(), pieces.begin(), pieces.end());
        }
        test_set_cut_endpoints(*input_curve, target, out);
        return out;
    }
};

static RayHit brute_shoot(const Polygon& curve, const Point& p, Side dir) {
    SymbolicY sy{p.y, p.index};
    RayHit best;
    Exact best_d = 0.0;
    for (std::size_t e = 0; e < curve.num_edges(); ++e) {
        Exact x;
        if (!TestArcRayShooter::crossing_x(curve, e, sy, &x))
            continue;
        const auto& ed = curve.edge(e);
        bool asc = symbolic_y_less(symbolic_y_of(curve.vertex(ed.start_idx)),
                                   symbolic_y_of(curve.vertex(ed.end_idx)));
        Side minus_x = asc ? LEFT : RIGHT;
        Side struck = (dir == RIGHT) ? minus_x : (minus_x == LEFT ? RIGHT : LEFT);
        Exact d = (dir == RIGHT) ? (x - p.x) : (p.x - x);
        bool wrapped = (d <= 0.0);
        bool better;
        if (!best.hit)
            better = true;
        else if (wrapped != best.wrapped)
            better = !wrapped;
        else
            better = d < best_d;
        if (better) {
            best.hit = true;
            best.x = x;
            best.y = p.y;
            best.edge = e;
            best.side = struck;
            best.wrapped = wrapped;
            best_d = d;
        }
    }
    return best;
}

static void check_against_brute(const RayShootingStructure& rs, const Polygon& curve,
                                const Point& p, Side dir) {
    RayHit got = rs.shoot_toward_boundary(p, dir);
    RayHit want = brute_shoot(curve, p, dir);
    assert(got.hit == want.hit && "[C91 Lemma 3.6 tex 310-312]: structure and brute force must "
                                  "agree on hit existence");
    if (!got.hit)
        return;
    assert(got.wrapped == want.wrapped && got.x == want.x &&
           "[C91 Lemma 3.6 tex 310-312]: structure must report the first "
           "contact in the wrap metric");

    if (got.edge != want.edge) {
        Exact xa, xb;
        assert(TestArcRayShooter::crossing_x(curve, got.edge, SymbolicY{p.y, p.index}, &xa) &&
               TestArcRayShooter::crossing_x(curve, want.edge, SymbolicY{p.y, p.index}, &xb) &&
               xa == xb && "differing edges only at a coincident contact");
    } else {
        assert(got.side == want.side);
    }
}

struct GranularComb {
    CombFixture fx;
    TestArcRayShooter first_ray_shooter, second_ray_shooter;
    SafeArcCutter first_arc_cutter, second_arc_cutter;
    std::size_t granularity = 0;

    GranularComb()
        : first_ray_shooter(&fx.first_curve), second_ray_shooter(&fx.second_curve),
          first_arc_cutter(&fx.first_curve, 64), second_arc_cutter(&fx.second_curve, 64) {
        ConformalityOracles o;
        o.first_submap = &fx.first_submap;
        o.second_submap = &fx.second_submap;
        o.first_curve = &fx.first_curve;
        o.second_curve = &fx.second_curve;
        o.first_ray_shooter = &first_ray_shooter;
        o.second_ray_shooter = &second_ray_shooter;
        o.first_arc_cutter = &first_arc_cutter;
        o.second_arc_cutter = &second_arc_cutter;
        o.first_piece_count_bound = 64;
        o.second_piece_count_bound = 64;
        o.first_piece_granularity = 64;
        o.second_piece_granularity = 64;
        restore_conformality(fx.submap, fx.curve, o);

        for (std::size_t r = 0; r < fx.submap.num_nodes(); ++r)
            if (!fx.submap.node(r).dead)
                granularity = std::max(granularity, fx.submap.region_weight(r));
        enforce_granularity(fx.submap, fx.curve, granularity);
        fx.submap.normalize(fx.curve);
    }
};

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

static void test_structure_trivial_mu1() {
    Polygon curve = make_C();
    Submap submap = make_chordless_normal(curve);

    RayShootingStructure rs(submap, curve, 2 * curve.num_edges());
    assert(rs.num_faces() == 1 && "[C91 §3.4 tex 297]: the chordless submap has one face");

    DeterministicRandomGenerator rng;
    for (std::size_t v = 0; v < curve.num_vertices(); ++v) {
        check_against_brute(rs, curve, curve.vertex(v), LEFT);
        check_against_brute(rs, curve, curve.vertex(v), RIGHT);
    }
    for (int i = 0; i < 200; ++i) {
        Point p{rng.uniform(-3.0, 27.0), rng.uniform(-2.0, 28.0), SOS_NONE};
        check_against_brute(rs, curve, p, (i & 1) ? LEFT : RIGHT);
    }

    RayHit h = rs.shoot_toward_boundary(Point{5, 100, SOS_NONE}, LEFT);
    assert(!h.hit && "[C91 §2.1 tex 70]: no contact above C's y-range");

    std::printf("  [PASS] structure_trivial_mu1\n");
}

static void test_structure_comb() {
    GranularComb gc;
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
        assert(symbolic_y_equal(lc.y, SymbolicY{26.0, 7}));
        assert(submap.region_weight(lc.region_above) == 0 &&
               "the region above the topmost crossing is the polar cap");
    }

    DeterministicRandomGenerator rng;
    for (std::size_t v = 0; v < curve.num_vertices(); ++v) {
        check_against_brute(rs, curve, curve.vertex(v), LEFT);
        check_against_brute(rs, curve, curve.vertex(v), RIGHT);
    }
    for (int i = 0; i < 500; ++i) {
        Point p{rng.uniform(-3.0, 27.0), rng.uniform(-2.0, 28.0), SOS_NONE};
        check_against_brute(rs, curve, p, (i & 1) ? LEFT : RIGHT);
    }

    std::printf("  [PASS] structure_comb (mu=%zu, gamma=%zu)\n", rs.num_faces(), gc.granularity);
}

static void test_structure_separator_recursion() {
    RecursiveFixture cc;
    const Submap& submap = cc.submap;
    const Polygon& curve = cc.curve;

    submap.check_invariants(curve);
    assert(submap.is_conformal());
    assert(submap.is_granular(cc.granularity, curve));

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
        Point p{rng.uniform(-3.0, 131.0), rng.uniform(-2.0, 23.0), SOS_NONE};
        check_against_brute(rs, curve, p, (i & 1) ? LEFT : RIGHT);
    }

    std::printf("  [PASS] structure_separator_recursion "
                "(mu=%zu, |D*|=%zu, subsets=%zu)\n",
                rs.num_faces(), rs.decomposition().dstar_size, rs.decomposition().num_subsets);
}

static std::vector<std::size_t> region_table_arcs(const Submap& submap, std::size_t r) {
    std::vector<std::size_t> out;
    for (std::size_t ai = 0; ai < submap.num_arcs(); ++ai)
        if (!submap.arc(ai).dead && submap.arc(ai).region_node == r)
            out.push_back(ai);
    return out;
}

static void test_collect_region_arcs_wrap_straddle() {
    GranularComb cc;
    const Submap& submap = cc.fx.submap;

    bool saw_wrap_region = false;
    for (std::size_t r = 0; r < submap.num_nodes(); ++r) {
        if (submap.node(r).dead)
            continue;
        auto want = region_table_arcs(submap, r);
        if (want.empty())
            continue;

        assert(want.size() <= 4 && "[C91 §2.3 tex 114]: conformal region has ≤ 4 "
                                   "arc-structures - wrap-spanning arcs are never split");
        for (std::size_t ai : want)
            if (submap.arc(ai).wraps())
                saw_wrap_region = true;

        RegionArcs got = collect_region_arcs(submap, r);
        assert(got.count == want.size() && "[C91 §3.1 tex 181]: collect_region_arcs must gather "
                                           "every arc-structure of the region");
        for (std::size_t ai : want) {
            bool found = false;
            for (std::size_t g : got)
                if (g == ai) {
                    found = true;
                    break;
                }
            assert(found && "[C91 §3.1 tex 181]: collect_region_arcs reaches "
                            "every arc-structure through chord adjacency");
        }
    }
    assert(saw_wrap_region && "[C91 §2.4 tex 142]: the conformal comb must contain a "
                              "region with a double-backing arc (else this test proves "
                              "nothing about the single-structure representation)");

    std::printf("  [PASS] collect_region_arcs_wrap_straddle\n");
}

static void test_region_weight_wrap_straddle() {
    GranularComb cc;
    const Submap& submap = cc.fx.submap;

    bool saw_wrap = false;
    for (std::size_t r = 0; r < submap.num_nodes(); ++r) {
        if (submap.node(r).dead)
            continue;
        auto arcs = region_table_arcs(submap, r);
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

    std::printf("  [PASS] region_weight_wrap_straddle\n");
}

static void test_structure_no_wrapped_chords() {
    Polygon input_curve({{0, 0, 0}, {2, 3, 1}, {4, 5, 2}, {6, 2, 3}, {8, 9, 4}});
    Polygon first_curve = input_curve.subchain(0, 3);
    Polygon second_curve = input_curve.subchain(2, 3);
    Submap first_submap = make_chordless_normal(first_curve);
    Submap second_submap = make_chordless_normal(second_curve);

    const std::size_t g = 2 * std::max(first_curve.num_edges(), second_curve.num_edges());
    TestArcRayShooter r1(first_submap, first_curve, g), r2(second_submap, second_curve, g);
    SafeArcCutter c1(&first_curve, 64), c2(&second_curve, 64);

    MergeInput in;
    in.first_curve = &first_curve;
    in.second_curve = &second_curve;
    in.first_submap = &first_submap;
    in.second_submap = &second_submap;
    in.first_granularity = g;
    in.second_granularity = g;
    in.granularity = g;
    in.first_ray_shooter = &r1;
    in.second_ray_shooter = &r2;
    in.first_arc_cutter = &c1;
    in.second_arc_cutter = &c2;
    in.first_piece_count_bound = 64;
    in.second_piece_count_bound = 64;
    in.first_piece_granularity = 64;
    in.second_piece_granularity = 64;
    MergeResult res = merge(in);

    std::size_t granularity = 0;
    for (std::size_t r = 0; r < res.submap.num_nodes(); ++r)
        if (!res.submap.node(r).dead)
            granularity = std::max(granularity, res.submap.region_weight(r));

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
        Point p{rng.uniform(-2.0, 10.0), rng.uniform(-2.0, 11.0), SOS_NONE};
        check_against_brute(rs, res.curve, p, (i & 1) ? LEFT : RIGHT);
    }

    std::printf("  [PASS] structure_no_wrapped_chords (mu=%zu, "
                "region_infinity path)\n",
                rs.num_faces());
}

static void test_local_min_junction(bool mirror) {
    const Exact sign = mirror ? -1 : 1;
    Polygon input_curve(
        {{sign * 0, 1, 0}, {sign * 2, 3, 1}, {sign * 4, 2, 2}, {sign * 6, 4, 3}, {sign * 8, 7, 4}});
    Polygon first_curve = input_curve.subchain(0, 3);
    Polygon second_curve = input_curve.subchain(2, 3);
    assert(input_curve.is_y_extremum(2) && input_curve.previous_branch_left(2) == !mirror &&
           "[C91 §3.1 tex 191]: the junction is a minimum whose previous branch lies on the "
           "left, or on the right when mirrored");
    Submap first_submap = make_chordless_normal(first_curve);
    Submap second_submap = make_chordless_normal(second_curve);

    const std::size_t g = 2 * std::max(first_curve.num_edges(), second_curve.num_edges());
    TestArcRayShooter r1(first_submap, first_curve, g), r2(second_submap, second_curve, g);
    SafeArcCutter c1(&first_curve, 64), c2(&second_curve, 64);

    MergeInput in;
    in.first_curve = &first_curve;
    in.second_curve = &second_curve;
    in.first_submap = &first_submap;
    in.second_submap = &second_submap;
    in.first_granularity = g;
    in.second_granularity = g;
    in.granularity = g;
    in.first_ray_shooter = &r1;
    in.second_ray_shooter = &r2;
    in.first_arc_cutter = &c1;
    in.second_arc_cutter = &c2;
    in.first_piece_count_bound = 64;
    in.second_piece_count_bound = 64;
    in.first_piece_granularity = 64;
    in.second_piece_granularity = 64;
    MergeResult res = merge(in);

    res.submap.check_invariants(res.curve);
    assert(res.submap.is_conformal());
    assert(res.submap.is_granular(g, res.curve));

    std::size_t granularity = 0;
    for (std::size_t r = 0; r < res.submap.num_nodes(); ++r)
        if (!res.submap.node(r).dead)
            granularity = std::max(granularity, res.submap.region_weight(r));
    RayShootingStructure rs(res.submap, res.curve, granularity);

    DeterministicRandomGenerator rng(0xA11CEu);
    for (std::size_t v = 0; v < res.curve.num_vertices(); ++v) {
        check_against_brute(rs, res.curve, res.curve.vertex(v), LEFT);
        check_against_brute(rs, res.curve, res.curve.vertex(v), RIGHT);
    }
    for (int i = 0; i < 2000; ++i) {
        Point p{sign * rng.uniform(-2.0, 10.0), rng.uniform(-1.0, 9.0), SOS_NONE};
        check_against_brute(rs, res.curve, p, (i & 1) ? LEFT : RIGHT);
    }

    std::printf("  [PASS] local_min_junction%s\n", mirror ? " (mirrored)" : "");
}

static void test_target_only_oracle() {
    Polygon first_curve = make_C1();
    Submap first_submap = make_chordless_normal(first_curve);
    TestArcRayShooter shooter(first_submap, first_curve, 2 * first_curve.num_edges());

    const Point& p = first_curve.vertex(4);
    Subarc right_whole{6,
                       RIGHT,
                       0,
                       RIGHT,
                       symbolic_y_of(first_curve.vertex(7)),
                       symbolic_y_of(first_curve.vertex(0))};
    RayHit h = shooter.shoot(p, LEFT, 0, right_whole);
    assert(h.hit && !h.wrapped && h.edge == 0 && h.side == RIGHT && h.x == Exact{2} / 5);

    Subarc left_whole{0,
                      LEFT,
                      6,
                      LEFT,
                      symbolic_y_of(first_curve.vertex(0)),
                      symbolic_y_of(first_curve.vertex(7))};
    h = shooter.shoot(p, LEFT, 0, left_whole);
    assert(h.hit && !h.wrapped && h.edge == 0 && h.side == RIGHT && h.x == Exact{2} / 5);

    Polygon curve({{0, 0, 0}, {2, 4, 1}, {4, 1, 2}, {6, 5, 3}});
    TestArcRayShooter target_shooter(&curve);
    Subarc target{2, LEFT, 2, LEFT, symbolic_y_of(curve.vertex(2)), symbolic_y_of(curve.vertex(3))};
    h = target_shooter.shoot(Point{-1, 2, SOS_NONE}, RIGHT, 0, target);
    assert(h.hit && !h.wrapped && h.edge == 2 && h.side == LEFT && h.x == 4.5);

    const Point& apex_w = first_curve.vertex(1);
    h = shooter.shoot(apex_w, LEFT, 0, right_whole);
    assert(h.hit && h.wrapped && h.edge == 6 && h.side == RIGHT);

    std::printf("  [PASS] target_only_oracle\n");
}

static void test_fusion_wrapped_junction(bool mirror) {
    Polygon first_curve = make_C1(), second_curve = make_C2();
    if (mirror) {
        std::vector<Point> vertices;
        for (std::size_t v = 0; v < make_C().num_vertices(); ++v) {
            Point p = make_C().vertex(v);
            p.x = -p.x;
            vertices.push_back(p);
        }
        const Polygon reflected(std::move(vertices));
        first_curve = reflected.subchain(0, 8);
        second_curve = reflected.subchain(7, 6);
    }
    assert(Polygon(first_curve, second_curve).previous_branch_left(7) == !mirror &&
           "[C91 §3.1 tex 191]: the junction is a maximum whose previous branch lies on the "
           "left, or on the right when mirrored");
    Submap first_submap = make_chordless_normal(first_curve);
    Submap second_submap = make_chordless_normal(second_curve);

    TestArcRayShooter first_ray_shooter(first_submap, first_curve, 14),
        second_ray_shooter(second_submap, second_curve, 10);

    FusionState st2;
    st2.junction_at_end = false;
    fuse_submaps(st2, second_submap, second_curve, first_submap, first_curve, second_ray_shooter,
                 first_ray_shooter);
    bool found_apex = false;
    for (const auto& dc : st2.chords) {
        if (!symbolic_y_equal(dc.y, SymbolicY{26.0, 7}))
            continue;

        std::size_t le = dc.left_on_first_curve ? dc.left_edge + 7 : dc.left_edge;
        std::size_t re = dc.right_on_first_curve ? dc.right_edge + 7 : dc.right_edge;
        if ((le == 6 && re == 7) || (le == 7 && re == 6))
            found_apex = true;
    }
    assert(found_apex && "[C91 §2.1 tex 70] + [C91 §3.1 tex 191]: the wrapped startup "
                         "discovers the apex outside-pair chord");

    std::printf("  [PASS] fusion_wrapped_junction%s\n", mirror ? " (mirrored)" : "");
}

static MergeResult run_comb_merge(std::size_t granularity) {
    Polygon first_curve = make_C1(), second_curve = make_C2();
    static std::vector<std::unique_ptr<Polygon>> keep_p;
    static std::vector<std::unique_ptr<Submap>> keep_s;
    keep_p.push_back(std::make_unique<Polygon>(first_curve));
    keep_p.push_back(std::make_unique<Polygon>(second_curve));
    keep_s.push_back(std::make_unique<Submap>(make_chordless_normal(*keep_p[keep_p.size() - 2])));
    keep_s.push_back(std::make_unique<Submap>(make_chordless_normal(*keep_p[keep_p.size() - 1])));
    const Polygon& c1 = *keep_p[keep_p.size() - 2];
    const Polygon& c2 = *keep_p[keep_p.size() - 1];
    Submap& s1 = *keep_s[keep_s.size() - 2];
    Submap& s2 = *keep_s[keep_s.size() - 1];

    static std::vector<std::unique_ptr<TestArcRayShooter>> keep_r;
    static std::vector<std::unique_ptr<SafeArcCutter>> keep_c;

    keep_r.push_back(std::make_unique<TestArcRayShooter>(s1, c1, 14));
    keep_r.push_back(std::make_unique<TestArcRayShooter>(s2, c2, 14));
    keep_c.push_back(std::make_unique<SafeArcCutter>(&c1, 64));
    keep_c.push_back(std::make_unique<SafeArcCutter>(&c2, 64));

    MergeInput in;
    in.first_curve = &c1;
    in.second_curve = &c2;
    in.first_submap = &s1;
    in.second_submap = &s2;
    in.first_granularity = 14;
    in.second_granularity = 14;
    in.granularity = granularity;
    in.first_ray_shooter = keep_r[keep_r.size() - 2].get();
    in.second_ray_shooter = keep_r[keep_r.size() - 1].get();
    in.first_arc_cutter = keep_c[keep_c.size() - 2].get();
    in.second_arc_cutter = keep_c[keep_c.size() - 1].get();
    in.first_piece_count_bound = 64;
    in.second_piece_count_bound = 64;
    in.first_piece_granularity = 64;
    in.second_piece_granularity = 64;
    return merge(in);
}

static void test_merge_comb_e2e() {
    {
        MergeResult r = run_comb_merge(24);
        r.submap.check_invariants(r.curve);
        assert(r.submap.is_conformal());
        assert(r.submap.is_granular(24, r.curve));
        assert(r.submap.num_live_chords() == 0 && "γ ≥ total weight ⟹ γ-granular ⟺ chordless");
        assert(r.submap.num_live_nodes() == 1);
    }

    {
        MergeResult r = run_comb_merge(14);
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
                assert(r.submap.region_weight(rg) <= 14);
    }

    std::printf("  [PASS] merge_comb_e2e\n");
}

static void test_structure_preconditions() {
    require_assertion_abort([] {
        CombFixture fx;
        RayShootingStructure rs(fx.submap, fx.curve, 100);
        (void)rs;
    });

    require_assertion_abort([] {
        Polygon curve({{0, 0, 0}, {0, 4, 1}, {4, 5, 2}, {4, -1, 3}});
        PendingChord ch{{2.0, 42}, 0, RIGHT, 2, RIGHT, false};
        Submap submap;
        build_submap_from_chords(submap, curve, {ch});
        RayShootingStructure rs(submap, curve, 100);
        (void)rs;
    });

    require_assertion_abort([] {
        Polygon curve = make_C();
        Submap submap = make_chordless_normal(curve);
        RayShootingStructure rs(submap, curve, 1);
        (void)rs;
    });
    std::printf("  [PASS] structure_preconditions\n");
}

static Submap rebuild_in_order(const Submap& submap, const Polygon& curve, bool reversed) {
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
    out.check_invariants(curve);
    return out;
}

static void check_renumbering_invariance(const Submap& submap, const Polygon& curve,
                                         std::size_t granularity, const char* name) {
    const Submap forward = rebuild_in_order(submap, curve, false);
    const Submap backward = rebuild_in_order(submap, curve, true);
    assert(forward.num_chords() == backward.num_chords() && forward.num_chords() >= 2);
    const Chord& a = forward.chord(0);
    const Chord& b = backward.chord(0);
    assert(!(symbolic_y_equal(a.symbolic_y(), b.symbolic_y()) && a.left_edge == b.left_edge &&
             a.left_side == b.left_side) &&
           "the two rebuilds number the chords differently");
    const RayShootingStructure first(forward, curve, granularity);
    const RayShootingStructure second(backward, curve, granularity);
    assert(first.num_faces() == second.num_faces());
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
        Point p{rng.uniform(-3.0, 130.0), rng.uniform(-2.0, 28.0), SOS_NONE};
        same_reply(p, (i & 1) ? LEFT : RIGHT);
    }
    std::printf("  [PASS] renumbering_invariance (%s, %zu chords)\n", name, forward.num_chords());
}

static void test_renumbering_invariance() {
    {
        GranularComb gc;
        check_renumbering_invariance(gc.fx.submap, gc.fx.curve, gc.granularity, "comb");
    }
    {
        RecursiveFixture cc;
        check_renumbering_invariance(cc.submap, cc.curve, cc.granularity, "recursive");
    }
}

static void test_same_arc_restoration() {
    chazelle::test::DeterministicRandomGenerator random(29);
    std::size_t same_arc[2] = {0, 0};
    std::size_t start_turnaround = 0;
    std::size_t end_turnaround = 0;
    for (std::size_t sample = 0; sample < 24; ++sample) {
        const std::size_t count = 24 + random.next() % 24;
        std::vector<Point> vertices;
        vertices.reserve(count);
        for (std::size_t i = 0; i < count; ++i)
            vertices.push_back(
                {Exact{sample % 2 == 0 ? static_cast<long>(i) : -static_cast<long>(i)},
                 Exact{random.next() % 3}, i});
        const Polygon curve(vertices);
        TestArcRayShooter shooter(&curve);
        SafeArcCutter cutter(&curve, 64);
        for (std::size_t g = 0; g < 2; ++g) {
            const std::size_t gamma = g == 0 ? 8 : 16;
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
                    same_arc[g] += work.same_arc_insertions;
                    start_turnaround += work.same_arc_start_turnaround;
                    end_turnaround += work.same_arc_end_turnaround;
                }
            }
        }
    }
    std::printf("  same-arc restorations at gamma 8: %zu, gamma 16: %zu; holding the start "
                "turnaround: %zu, the end turnaround: %zu\n",
                same_arc[0], same_arc[1], start_turnaround, end_turnaround);
    assert(same_arc[0] + same_arc[1] > 0 &&
           "[C91 §3.2 Lemma 3.3, §4.2 tex 373]: a restoration chord joins two sub-arcs of one "
           "table arc split by horizontal exit edges; this needs gamma >= 8, which refine "
           "reaches only for lambda >= 51");
    assert(start_turnaround > 0 && end_turnaround > 0 &&
           "[C91 §2.4 tex 142-144, §4.2 tex 373]: same-arc restorations on the arcs holding the "
           "start and the end turnaround are both exercised");
    std::printf("  [PASS] same_arc_restoration\n");
}

static void test_piece_tip_shapes() {
    RestorationWork total;
    for (const bool flip : {false, true}) {
        chazelle::test::DeterministicRandomGenerator random(31);
        for (std::size_t sample = 0; sample < 24; ++sample) {
            const std::size_t count = 24 + random.next() % 24;
            std::vector<Point> vertices;
            vertices.reserve(count);
            for (std::size_t i = 0; i < count; ++i) {
                const long height = static_cast<long>(random.next() % 3);
                vertices.push_back(
                    {Exact{sample % 2 == 0 ? static_cast<long>(i) : -static_cast<long>(i)},
                     Exact{flip ? -height : height}, i});
            }
            const Polygon curve(vertices);
            TestArcRayShooter shooter(&curve);
            SafeArcCutter cutter(&curve, 3, true);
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
                    total.piece_misses_at_tip_outer_copy += work.piece_misses_at_tip_outer_copy;
                    total.points_seen_only_from_a2 += work.points_seen_only_from_a2;
                    total.shots_at_peak_tip_outer_copy += work.shots_at_peak_tip_outer_copy;
                    total.shots_at_peak_tip_outer_copy_other_end_out +=
                        work.shots_at_peak_tip_outer_copy_other_end_out;
                    total.tip_partner_ends += work.tip_partner_ends;
                    total.tip_partner_ends_other_in += work.tip_partner_ends_other_in;
                    total.tip_partner_piece_choices += work.tip_partner_piece_choices;
                    total.brute_force_span_pairs += work.brute_force_span_pairs;
                }
            }
        }
    }
    std::printf(
        "  piece tips: valley start %zu with b, %zu without; valley end %zu; peak %zu; "
        "plain %zu left, %zu right; brute-forced span pairs %zu; piece misses at a tip's "
        "outer copy %zu; points seen only from A2 %zu; shots rejected at a peak tip's outer copy "
        "%zu (%zu with the chord's other end outside the piece)\n",
        total.valley_start_tip_with_b, total.valley_start_tip_without_b, total.valley_end_tip,
        total.peak_tip, total.plain_tip_ends[0], total.plain_tip_ends[1],
        total.brute_force_span_pairs, total.piece_misses_at_tip_outer_copy,
        total.points_seen_only_from_a2, total.shots_at_peak_tip_outer_copy,
        total.shots_at_peak_tip_outer_copy_other_end_out);
    assert(total.valley_start_tip_with_b > 0 && total.valley_start_tip_without_b > 0 &&
           total.valley_end_tip > 0 && total.peak_tip > 0 && total.plain_tip_ends[0] > 0 &&
           total.plain_tip_ends[1] > 0 &&
           "[C91 §2.1 tex 72, §2.5 Lemma 2.4, §3.2 tex 246]: with full piece maps the tip chord "
           "of a piece is a ray in the piece alone, so every kind of tip end is read: plain tips "
           "on both sides, a valley starting a piece with the other end in and out of it, a "
           "valley ending a piece, and a peak");
    std::printf("  tip partner ends %zu (%zu with the other end in the piece); piece "
                "choices with a partner prime %zu\n",
                total.tip_partner_ends, total.tip_partner_ends_other_in,
                total.tip_partner_piece_choices);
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
    std::printf("  [PASS] piece_tip_shapes\n");
}

static void test_single_connector_arc() {
    chazelle::test::DeterministicRandomGenerator random(37);
    std::size_t single = 0;
    for (std::size_t sample = 0; sample < 24; ++sample) {
        const std::size_t count = 16 + random.next() % 16;
        std::vector<Point> vertices;
        vertices.reserve(count);
        for (std::size_t i = 0; i < count; ++i)
            vertices.push_back(
                {Exact{sample % 2 == 0 ? static_cast<long>(i) : -static_cast<long>(i)},
                 Exact{random.next() % 3}, i});
        const Polygon curve(vertices);
        TestArcRayShooter shooter(&curve);
        SafeArcCutter cutter(&curve, 64);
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
    std::printf("  arcs that are exactly one exit edge: %zu\n", single);
    assert(single > 0 &&
           "[C91 §4.2 tex 373]: an arc that is exactly one whole exit edge is cut at it, so it "
           "counts that edge once");
    std::printf("  [PASS] single_connector_arc\n");
}

static void test_top_vertex_wrapping_self_chord() {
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
            submap.check_invariants(curve);
            assert(submap.num_live_chords() == 1 && submap.is_conformal() &&
                   "[C91 §2.2 tex 106]: the self-chord alone splits C's double boundary in two");
            std::size_t whole = 0;
            for (std::size_t a = 0; a < submap.num_arcs(); ++a)
                if (submap.arc(a).edge_count == 2 * curve.num_edges())
                    ++whole;
            std::size_t heaviest = 0;
            for (std::size_t r = 0; r < submap.num_nodes(); ++r)
                if (!submap.node(r).dead)
                    heaviest = std::max(heaviest, submap.region_weight(r));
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
    std::printf("  [PASS] top_vertex_wrapping_self_chord (%zu curves)\n", checked);
}

static void test_valley_empty_arc() {
    chazelle::test::DeterministicRandomGenerator random(41);
    std::size_t checked[2] = {0, 0};
    for (std::size_t sample = 0; sample < 24; ++sample) {
        const std::size_t count = 12 + random.next() % 20;
        std::vector<Point> vertices;
        for (std::size_t i = 0; i < count; ++i)
            vertices.push_back(
                {Exact{sample % 2 == 0 ? static_cast<long>(i) : -static_cast<long>(i)},
                 Exact{random.next() % 4}, i});
        const Polygon curve(vertices);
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
    std::printf("  [PASS] valley_empty_arc (%zu in full maps, %zu in 2-granular maps)\n",
                checked[0], checked[1]);
}

static void test_monotone_vertex_free_arm() {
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
    assert(!curve.is_y_extremum(v));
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
    submap.check_invariants(curve);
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
    std::size_t granularity = 0;
    for (std::size_t r = 0; r < submap.num_nodes(); ++r)
        if (!submap.node(r).dead)
            granularity = std::max(granularity, submap.region_weight(r));
    RayShootingStructure rs(submap, curve, granularity);
    for (std::size_t u = v + 1; u < curve.num_vertices(); ++u)
        for (const Side direction : {LEFT, RIGHT})
            check_against_brute(rs, curve, curve.vertex(u), direction);
    for (const Exact y : {Exact{1}, Exact{3}, Exact{-1}})
        for (const Side direction : {LEFT, RIGHT})
            check_against_brute(rs, curve, Point{Exact{1} / 2, y, SOS_NONE}, direction);
    std::printf("  [PASS] monotone_vertex_free_arm\n");
}

int main() {
    std::setbuf(stdout, nullptr);
    std::printf("[C91 §3.4 tests]:\n");
    test_structure_trivial_mu1();
    test_structure_comb();
    test_structure_separator_recursion();
    test_collect_region_arcs_wrap_straddle();
    test_region_weight_wrap_straddle();
    test_structure_no_wrapped_chords();
    test_local_min_junction(false);
    test_local_min_junction(true);
    test_target_only_oracle();
    test_fusion_wrapped_junction(false);
    test_fusion_wrapped_junction(true);
    test_merge_comb_e2e();
    test_renumbering_invariance();
    test_structure_preconditions();
    test_same_arc_restoration();
    test_piece_tip_shapes();
    test_single_connector_arc();
    test_top_vertex_wrapping_self_chord();
    test_valley_empty_arc();
    test_monotone_vertex_free_arm();
    std::printf("All §3.4 tests passed.\n");
    return 0;
}
