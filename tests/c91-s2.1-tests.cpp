#include "polygon/perturbation.h"
#include "polygon/polygon.h"
#include "submap/boundary_geometry.h"
#include "support/cases.h"
#include "support/curves.h"
#include "visibility/chain.h"
#include "visibility/naive_visibility.h"

#include <cassert>
#include <utility>

using namespace chazelle;

namespace {

void check_is_endpoint() {
    Polygon tri({{0.0, 0.0, 0}, {4.0, 1.0, 1}, {2.0, 3.0, 2}});
    assert(tri.is_endpoint(0) && !tri.is_endpoint(1) && tri.is_endpoint(2) &&
           "[C91 §2.1 tex 70]: v_1 and v_n are the endpoints of the nonclosed curve");

    Polygon curve({{0, 0, 0}, {1, 2, 1}, {3, 1, 2}, {5, 4, 3}, {6, 0, 4}});
    assert(curve.is_endpoint(0) && !curve.is_endpoint(1) && !curve.is_endpoint(2) &&
           !curve.is_endpoint(3) && curve.is_endpoint(4) &&
           "[C91 §2.1 tex 70]: only v_1 and v_n are endpoints of the curve");
}

void check_local_extremum_fns() {
    Point a{0, 5, 0}, b{2, 1, 1}, c{4, 5, 2};
    assert(is_local_y_minimum(a, b, c) && !is_local_y_maximum(a, b, c) &&
           is_local_y_extremum(a, b, c) &&
           "[C91 §2.1 tex 72]: a vertex below both neighbours is a local y-minimum");

    Point d{0, 1, 0}, e{2, 5, 1}, f{4, 1, 2};
    assert(!is_local_y_minimum(d, e, f) && is_local_y_maximum(d, e, f) &&
           is_local_y_extremum(d, e, f) &&
           "[C91 §2.1 tex 72]: a vertex above both neighbours is a local y-maximum");

    Point g{0, 0, 0}, h{1, 1, 1}, i{2, 2, 2};
    assert(!is_local_y_minimum(g, h, i) && !is_local_y_maximum(g, h, i) &&
           !is_local_y_extremum(g, h, i) &&
           "[C91 §2.1 tex 72]: a vertex on an ascending run is not a local extremum");

    Point j{0, 2, 0}, k{1, 1, 1}, l{2, 0, 2};
    assert(!is_local_y_minimum(j, k, l) && !is_local_y_maximum(j, k, l) &&
           !is_local_y_extremum(j, k, l) &&
           "[C91 §2.1 tex 72]: a vertex on a descending run is not a local extremum");
}

void check_sos_extremum() {
    Point a{0, 0, 0}, b{1, 0, 1}, c{2, 0, 2};
    assert(!is_local_y_extremum(a, b, c) &&
           "[C91 §2 tex 47, §2.1 tex 72]: on a horizontal run the middle tag lies strictly between "
           "its neighbours, so it is no extremum");

    assert(is_local_y_maximum(c, a, b) &&
           "[C91 §2 tex 47, §2.1 tex 72]: the smallest tag of a horizontal run is perturbed above "
           "both neighbours");

    assert(is_local_y_minimum(a, c, b) &&
           "[C91 §2 tex 47, §2.1 tex 72]: the largest tag of a horizontal run is perturbed below "
           "both neighbours");

    Point d{0, 5, 0}, e{1, 5, 1}, f{2, 0, 2};
    assert(!is_local_y_extremum(d, e, f) &&
           "[C91 §2 tex 47, §2.1 tex 72]: a vertex between a tied higher-ranked neighbour and a "
           "lower one is monotone");

    assert(is_local_y_maximum(e, d, f) &&
           "[C91 §2 tex 47, §2.1 tex 72]: a tag ranked above its tied neighbour and above the "
           "lower one is a local maximum");
}

void check_polygon_is_y_extremum() {
    Polygon v_shape({{0, 0, 0}, {2, 3, 1}, {4, 0, 2}});
    assert(!v_shape.is_y_extremum(0) && v_shape.is_y_extremum(1) && !v_shape.is_y_extremum(2) &&
           "[C91 §2.1 tex 72]: the apex is a local extremum and the endpoints are not");

    Polygon w_shape({{0, 4, 0}, {1, 0, 1}, {2, 3, 2}, {3, 0, 3}, {4, 4, 4}});
    assert(!w_shape.is_y_extremum(0) && w_shape.is_y_extremum(1) && w_shape.is_y_extremum(2) &&
           w_shape.is_y_extremum(3) && !w_shape.is_y_extremum(4) &&
           "[C91 §2.1 tex 72]: every interior turn of the W is a local extremum, the endpoints "
           "are not");

    Polygon mono({{0, 0, 0}, {1, 1, 1}, {2, 2, 2}, {3, 3, 3}});
    assert(!mono.is_y_extremum(0) && !mono.is_y_extremum(1) && !mono.is_y_extremum(2) &&
           !mono.is_y_extremum(3) && "[C91 §2.1 tex 72]: a y-monotone curve has no local extremum");
}

void check_fig22_cases() {
    Polygon curve({{0, 0, 0}, {1, 2, 1}, {2, 5, 2}, {3, 3, 3}, {4, 1, 4}});

    assert(curve.is_endpoint(0) && !curve.is_y_extremum(0) && curve.is_endpoint(4) &&
           !curve.is_y_extremum(4) &&
           "[C91 §2.1 tex 72, Fig. 2.2.3]: v_1 and v_n are endpoints, each with one duplicate "
           "pair");

    assert(!curve.is_endpoint(2) && curve.is_y_extremum(2) &&
           "[C91 §2.1 tex 72, Fig. 2.2.2]: the interior peak is a local extremum with two "
           "companion pairs");

    assert(!curve.is_endpoint(1) && !curve.is_y_extremum(1) && !curve.is_endpoint(3) &&
           !curve.is_y_extremum(3) &&
           "[C91 §2.1 tex 72, Fig. 2.2.1]: the remaining interior vertices are monotone, with two "
           "companions");
}

void check_side_enum() {
    assert(LEFT == 0 && RIGHT == 1 && LEFT != RIGHT &&
           "[C91 §2.1 tex 72]: the two sides of the double boundary index two-slot tables");

    Side s = LEFT;
    assert(s == LEFT && "[C91 §2.1 tex 72]: a side value holds the left side");
    s = RIGHT;
    assert(s == RIGHT && "[C91 §2.1 tex 72]: a side value holds the right side");
}

void check_polygon_construction() {
    Polygon p({{0, 0, 0}, {4, 0, 1}, {4, 4, 2}, {0, 4, 3}});
    assert(p.num_vertices() == 4 && p.num_edges() == 3 &&
           "[C91 §2.1 tex 70]: a nonclosed curve of n vertices has n - 1 edges");

    assert(p.edge(0).start_idx == 0 && p.edge(0).end_idx == 1 && p.edge(1).start_idx == 1 &&
           p.edge(1).end_idx == 2 && p.edge(2).start_idx == 2 && p.edge(2).end_idx == 3 &&
           "[C91 §2.4 tex 133]: edges are stored in the order they occur along the curve");

    assert(p.vertex(0).x == 0.0 && p.vertex(0).y == 0.0 && p.vertex(2).x == 4.0 &&
           p.vertex(2).y == 4.0 && "[C91 §2.4 tex 133]: the input table keeps the given vertices");
}

void check_endpoint_crossing_coordinates() {
    for (bool descending : {false, true}) {
        Polygon c({{32.0, descending ? 1.0 : 0.0, 0}, {1.1, descending ? 0.0 : 1.0, 1}});
        for (std::size_t v : {std::size_t{0}, std::size_t{1}}) {
            const SymbolicY sy = symbolic_y_of(c.vertex(v));
            Exact x = 0.0;
            assert(edge_x_at_y(c, 0, sy) == c.vertex(v).x &&
                   "[C91 §2.1 tex 70]: the line at an endpoint's own height meets the edge at "
                   "that endpoint");
            assert(edge_crossing_x(c, 0, sy, &x) && x == c.vertex(v).x &&
                   "[C91 §2.1 tex 70]: the crossing at an endpoint's own height is that endpoint");
        }
        const SymbolicY tied{c.vertex(1).y, descending ? std::size_t{0} : std::size_t{2}};
        Exact x = 0.0;
        assert(edge_x_at_y(c, 0, tied) == c.vertex(1).x &&
               "[C91 §2 tex 47]: a level tied with an endpoint's height but perturbed into the "
               "edge meets it at that endpoint");
        assert(edge_crossing_x(c, 0, tied, &x) && x == c.vertex(1).x &&
               "[C91 §2 tex 47]: a level perturbed into the edge from an endpoint's height "
               "crosses it at that endpoint");
    }
}

void check_boundary_views() {
    const Exact period = horizontal_period();
    const Polygon west = Polygon::symbolic_curve({{2, 0, 71}, {1, 1, 73}}, -period);
    const Polygon east = Polygon::symbolic_curve({{1, 1, 73}, {3, 0, 75}}, period);
    const Polygon joined(west, east);
    assert(joined.num_edges() == 2 && joined.vertex(1).index == 73 &&
           "[C91 §3 tex 160]: two curves meeting at a vertex join with that vertex shared");
    assert(&joined.vertex(0) == &west.vertex(0) && &joined.vertex(2) == &east.vertex(1) &&
           "[C91 §2.4 tex 133]: the joined curve reads its parts' vertices in place, the input "
           "table is never copied");
    assert(joined.edge_horizontal_delta(0) == -1 - period &&
           joined.edge_horizontal_delta(1) == 2 + period &&
           "[C91 §2 tex 60]: an edge through x = +-infinity spans a full period by the "
           "identification (-infinity, y) = (+infinity, y)");
    const SymbolicY low{Exact{1} / 4, 79};
    const SymbolicY high{Exact{3} / 4, 81};
    const Exact west_x = edge_x_at_y(joined, 0, low);
    const Exact east_x = edge_x_at_y(joined, 1, high);
    assert(west_x == Exact{7} / 4 - period / 4 &&
           "[C91 §2 tex 60]: a crossing of the westward wrapping edge is interpolated along its "
           "wrapped span");
    assert(east_x == Exact{3} / 2 + period / 4 &&
           "[C91 §2 tex 60]: a crossing of the eastward wrapping edge is interpolated along its "
           "wrapped span");
    const Polygon reversed = joined.reversed();
    assert(edge_x_at_y(reversed, 1, low) == west_x && edge_x_at_y(reversed, 0, high) == east_x &&
           "[C91 §2 tex 60]: reversing a wrapping curve keeps every crossing point");
    assert(reversed.local_index_of_tag(71) == 2 && reversed.local_index_of_tag(75) == 0 &&
           "[C91 §2.4 tex 133]: tags name the same input-table vertices in the reversed view");
    assert(reversed.subchain(0, 2).edge_horizontal_shift(0) == -period &&
           "[C91 §2 tex 60]: a subchain keeps the wrap of its edges, negated by the reversal");
    assert(joined.previous_branch_left(1) && !reversed.previous_branch_left(1) &&
           "[C91 §2.1 tex 72]: the side of an extremum's previous branch is read through the "
           "wrap, and reversal swaps the branches");
    const Polygon equal_x = Polygon::symbolic_curve({{1, 0, 71}, {1, 1, 73}}, period);
    const SymbolicY below_end{1, 75};
    const SymbolicY above_start{0, 69};
    assert(perturbed_x_offset(equal_x, below_end, 0) == -period &&
           perturbed_x_offset(equal_x, above_start, 0) == period &&
           "[C91 §2 tex 47, tex 60]: a level tied with an endpoint's raw height is perturbed "
           "along the wrapped edge, in opposite directions just below and just above");
    assert(perturbed_x_offset(equal_x.reversed(), below_end, 0) == -period &&
           "[C91 §2 tex 47, tex 60]: the perturbed offset does not depend on the traversal "
           "direction");
    assert(perturbed_hit_forward(equal_x, below_end, LEFT, Exact{0}, 0) &&
           !perturbed_hit_forward(equal_x, below_end, RIGHT, Exact{0}, 0) &&
           "[C91 §2 tex 47]: a hit at a negative perturbed offset lies ahead of a leftward ray "
           "only");
}

void check_ray_contact_tie_break() {
    {
        Polygon curve({{0, 0, 0}, {2, 4, 1}, {4, 0, 2}});
        SymbolicY sy = symbolic_y_of(curve.vertex(1));
        for (Side dir : {LEFT, RIGHT}) {
            auto opposing = [&](std::size_t e) -> Side {
                const auto& ed = curve.edge(e);
                bool asc = symbolic_y_less(symbolic_y_of(curve.vertex(ed.start_idx)),
                                           symbolic_y_of(curve.vertex(ed.end_idx)));
                Side minus_x = asc ? LEFT : RIGHT;
                return (dir == RIGHT) ? minus_x : (minus_x == LEFT ? RIGHT : LEFT);
            };
            Side s0 = opposing(0), s1 = opposing(1);
            bool i0 = is_inside_companion(curve, 0, s0, 1);
            bool i1 = is_inside_companion(curve, 1, s1, 1);
            assert(i0 != i1 && "[C91 §2.1 tex 72]: exactly one apex wall is the "
                               "inside-of-turn duplicate");

            bool new0_wins = ray_contact_precedes(curve, sy, dir, 0, s0, 1, s1);
            bool new1_wins = ray_contact_precedes(curve, sy, dir, 1, s1, 0, s0);
            assert(new0_wins == (i1 && !i0) &&
                   "[C91 §2.1 tex 72]: at the apex the outside wall is hit first, the inside "
                   "duplicates carry the null-length chord");
            assert(new1_wins == (i0 && !i1) &&
                   "[C91 §2.1 tex 72]: at the apex the outside wall is hit first, the inside "
                   "duplicates carry the null-length chord");
            assert(!(new0_wins && new1_wins) && "antisymmetry");
        }
    }
}

void check_naive_single_edge_vc() {
    Polygon curve({{0, 0, 0}, {1, 5, 1}});
    Submap submap = build_full_visibility_map(curve);
    submap.check_invariants(curve);
    assert(submap.is_conformal() &&
           "[C91 §2.3 tex 114]: no two vertices share a height, so V(C) has node degree at most 4");

    std::size_t live_chords = 0;
    for (std::size_t ci = 0; ci < submap.num_chords(); ++ci) {
        const Chord& ch = submap.chord(ci);
        if (ch.dead)
            continue;
        ++live_chords;

        assert(ch.left_edge == 0 && ch.right_edge == 0 && ch.left_side != ch.right_side &&
               "[C91 §2.1 tex 72, Fig. 2.2.3]: each endpoint chord joins the two duplicate "
               "copies on the opposite sides of the single edge");
        assert(!ch.is_null_length &&
               "[C91 §2.1 tex 72]: null-length chords arise only inside interior turns");
        assert((ch.y_tag == 0 || ch.y_tag == 1) &&
               "[C91 §2.1 tex 70]: every chord of V(C) leaves a vertex of C");
    }
    assert(live_chords == 2 && "[C91 §2.1 tex 72] case 3: one chord per endpoint duplicate "
                               "pair of a single-edge curve");
    assert(submap.num_nodes() == 3 && "two wrap chords at distinct levels split the sphere into "
                                      "3 regions");
}

struct VisitCoverage {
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
            coverage.inside_turns += !real;
            coverage.horizontal_edge_ends += horizontal;
            coverage.collinear_runs += collinear;
            coverage.flat_extrema += flat;
        }
    }
}

void check_full_map_visits() {
    VisitCoverage visits;
    for (unsigned seed = 1; seed <= 6; ++seed)
        for (bool dup_ys : {false, true})
            for (test::CurveTransform transform :
                 {test::CurveTransform::none, test::CurveTransform::swap_axes,
                  test::CurveTransform::rotate, test::CurveTransform::half_turn,
                  test::CurveTransform::mirror}) {
                test::DeterministicRandomGenerator rng(seed);
                const GradedCurve graded(
                    test::random_walk_vertices(rng, 30 + rng.next() % 30, dup_ys, transform));
                for (std::size_t lambda = 2; lambda <= graded.maximum_grade(); ++lambda)
                    for (std::size_t i = 0; 2 * i + 1 < graded.num_chains(lambda - 1); ++i)
                        assert_every_visit_departs(graded.chain(lambda, i), visits);
            }
    assert(visits.inside_turns > 0 &&
           "[C91 §2.1 tex 72]: visits at the inside copy of an extremum, which carries the "
           "null-length chord instead of a ray, are reached");
    assert(
        visits.monotone_self_chords > 0 && visits.extremum_self_chords > 0 &&
        "[C91 §2.1 tex 60, tex 72]: self chords at monotone vertices and at extrema are checked");
    assert(visits.horizontal_edge_ends > 0 && visits.collinear_runs > 0 &&
           visits.flat_extrema > 0 &&
           "[C91 tex 47]: visits at horizontal edges, collinear runs and flat extrema are checked");
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(
        argc, argv,
        {{"is-endpoint", check_is_endpoint},
         {"local-extremum-fns", check_local_extremum_fns},
         {"sos-extremum", check_sos_extremum},
         {"polygon-is-y-extremum", check_polygon_is_y_extremum},
         {"fig22-cases", check_fig22_cases},
         {"side-enum", check_side_enum},
         {"polygon-construction", check_polygon_construction},
         {"endpoint-crossing-coordinates", check_endpoint_crossing_coordinates},
         {"boundary-views", check_boundary_views},
         {"ray-contact-tie-break", check_ray_contact_tie_break},
         {"naive-single-edge-vc", check_naive_single_edge_vc},
         {"full-map-visits", check_full_map_visits}});
}
