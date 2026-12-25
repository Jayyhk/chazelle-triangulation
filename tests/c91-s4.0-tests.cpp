#include "polygon/polygon.h"
#include "support/assertions.h"
#include "support/cases.h"
#include "visibility/chain.h"

#include <algorithm>
#include <cassert>
#include <vector>

using namespace chazelle;

using chazelle::test::require_assertion_abort;

namespace {

std::vector<Point> staircase(std::size_t n) {
    std::vector<Point> v;
    v.reserve(n);
    for (std::size_t i = 0; i < n; ++i)
        v.push_back(Point{static_cast<Exact>(i),
                          (i % 2 == 0) ? static_cast<Exact>(i) : -static_cast<Exact>(i), i});
    return v;
}

std::vector<Point> comb() {
    return {{0, 0, 0},     {2, 20, 1},   {4, 6, 2},   {6, 24, 3}, {8, 4, 4},
            {10, 22, 5},   {12, 5, 6},   {14, 26, 7}, {16, 2, 8}, {18, 23, 9},
            {20, 4.5, 10}, {22, 25, 11}, {24, 1, 12}};
}

void check_beta() {
    assert(BETA_NUM == 1 && BETA_DEN == 5 && "[C91 §4 tex 323]: we set beta = 1/5");

    assert(ceil_beta(0) == 0 &&
           "[C91 §4.1 tex 327]: ceil(beta lambda) with beta = 1/5: ceil(0/5) = 0");
    assert(ceil_beta(1) == 1 &&
           "[C91 §4.1 tex 327]: ceil(beta lambda) with beta = 1/5: ceil(1/5) = 1");
    assert(ceil_beta(4) == 1 &&
           "[C91 §4.1 tex 327]: ceil(beta lambda) with beta = 1/5: ceil(4/5) = 1");
    assert(ceil_beta(5) == 1 &&
           "[C91 §4.1 tex 327]: ceil(beta lambda) with beta = 1/5: ceil(5/5) = 1");
    assert(ceil_beta(6) == 2 &&
           "[C91 §4.1 tex 327]: ceil(beta lambda) with beta = 1/5: ceil(6/5) = 2");
    assert(ceil_beta(10) == 2 &&
           "[C91 §4.1 tex 327]: ceil(beta lambda) with beta = 1/5: ceil(10/5) = 2");
    assert(ceil_beta(11) == 3 &&
           "[C91 §4.1 tex 327]: ceil(beta lambda) with beta = 1/5: ceil(11/5) = 3");
    assert(ceil_beta(100) == 20 &&
           "[C91 §4.1 tex 327]: ceil(beta lambda) with beta = 1/5: ceil(100/5) = 20");
}

void check_padding_sizes_and_content() {
    for (std::size_t n = 2; n <= 70; ++n) {
        const std::vector<Point> orig = staircase(n);
        const std::vector<Point> padded = pad_curve(orig);
        const GradedCurve graded(orig);
        const auto original_positions = graded.original_vertex_positions();
        assert(original_positions.size() == n &&
               "[C91 §4 tex 316]: every original vertex keeps a position in the padded curve");

        const std::size_t np = padded.size();
        assert(np >= n && "[C91 §4 tex 316]: padding only adds vertices");
        std::size_t p = 0;
        while ((std::size_t{1} << p) + 1 < np)
            ++p;
        assert((std::size_t{1} << p) + 1 == np && "[C91 §4 tex 316]: padded n must be 2^p + 1");

        assert((p == 0 || (std::size_t{1} << (p - 1)) + 1 < n) &&
               "[C91 §4 tex 316]: padding stops at the least 2^p + 1 that is at least n");

        const std::size_t added = np - n;
        for (std::size_t i = 0; i < n; ++i) {
            const std::size_t j = i + std::min(i, added);
            assert(original_positions[i] == j && graded.curve().vertex(j).x == orig[i].x &&
                   graded.curve().vertex(j).y == orig[i].y &&
                   "[C91 §4 tex 316]: subdivision retains the original vertex positions");
            assert(padded[j].x == orig[i].x && padded[j].y == orig[i].y &&
                   "[C91 §4 tex 316]: padding keeps every original vertex");
            if (i < added) {
                assert(padded[j + 1].x == exact_midpoint(orig[i].x, orig[i + 1].x) &&
                       "[C91 §4 tex 316]: a padding vertex subdivides an original edge at its "
                       "midpoint");
                assert(padded[j + 1].y == exact_midpoint(orig[i].y, orig[i + 1].y) &&
                       "[C91 §4 tex 316]: a padding vertex subdivides an original edge at its "
                       "midpoint");
            }
        }
        for (std::size_t i = 0; i < np; ++i)
            assert(padded[i].index == i &&
                   "[C91 §4 tex 316]: the padded curve is v_1, ..., v_n with consecutive indices");
        assert(padded.front().x == orig.front().x && padded.back().x == orig.back().x &&
               padded.back().y == orig.back().y &&
               "[C91 §4 tex 316]: padding keeps both curve endpoints");
    }
}

void check_padding_no_op() {
    for (std::size_t n : {std::size_t{2}, std::size_t{3}, std::size_t{5}, std::size_t{9},
                          std::size_t{17}, std::size_t{65}}) {
        const std::vector<Point> orig = staircase(n);
        const std::vector<Point> padded = pad_curve(orig);
        assert(padded.size() == n && "[C91 §4 tex 316]: pad only 'if necessary'");
        for (std::size_t i = 0; i < n; ++i)
            assert(padded[i].index == orig[i].index && padded[i].x == orig[i].x &&
                   padded[i].y == orig[i].y &&
                   "[C91 §4 tex 316]: a curve that already has 2^p + 1 vertices is unchanged");
    }
}

void check_padding_nonnull_edges() {
    Polygon input_curve(pad_curve(comb()));
    assert(input_curve.num_vertices() == 17 &&
           "fixture: the 13-vertex comb pads to 2^4 + 1 = 17 vertices");
    for (std::size_t i = 0; i < 4; ++i)
        assert(!input_curve.is_y_extremum(2 * i + 1) &&
               "[C91 §4 tex 316]: a vertex subdividing a nonhorizontal edge is no y-extremum, so "
               "padding adds no extremum");
}

void check_padding_y_extremes() {
    {
        Polygon input_curve(pad_curve(comb()));
        assert(input_curve.vertex(input_curve.max_y_vertex()).x == 14 &&
               input_curve.vertex(input_curve.max_y_vertex()).y == 26 &&
               "[C91 §4 tex 316]: padding keeps the highest comb vertex (14, 26) highest");
        assert(input_curve.vertex(input_curve.min_y_vertex()).index == 0 &&
               "[C91 §4 tex 316]: padding keeps the first comb vertex lowest");
    }

    {
        Polygon input_curve(pad_curve({{0, 5, 0}, {1, 3, 1}, {2, 4, 2}, {3, 0, 3}}));
        assert(input_curve.num_vertices() == 5 &&
               "fixture: 4 vertices pad to 2^2 + 1 = 5 vertices");
        assert(input_curve.vertex(input_curve.max_y_vertex()).index == 0 &&
               "[C91 §4 tex 316]: padding keeps the first vertex highest");
        assert(input_curve.min_y_vertex() == input_curve.num_vertices() - 1 &&
               input_curve.vertex(input_curve.min_y_vertex()).y == 0.0 &&
               "[C91 §4 tex 316]: padding preserves the endpoint");
    }
}

void check_grid_facts() {
    const GradedCurve G(comb());
    assert(G.maximum_grade() == 4 &&
           "fixture: the 13-vertex comb pads to 2^4 + 1 vertices, so p = 4");
    assert(G.curve().num_vertices() == 17 && "[C91 §4 tex 316]: n = 2^p + 1");

    assert(G.num_grades() == 5 && "[C91 §4 tex 319]: there are p + 1 grades");

    for (std::size_t grade = 0; grade <= G.maximum_grade(); ++grade) {
        assert(G.num_chains(grade) == (std::size_t{1} << (G.maximum_grade() - grade)) &&
               "[C91 §4 tex 318]: there are 2^(p - lambda) chains in grade lambda");

        for (std::size_t i = 0; i < G.num_chains(grade); ++i) {
            const Polygon& c = G.chain(grade, i);

            assert(c.num_vertices() == (std::size_t{1} << grade) + 1 &&
                   "[C91 §4 tex 318]: a grade-lambda chain has 2^lambda + 1 vertices");

            assert(c.vertex(0).index == i * (std::size_t{1} << grade) &&
                   "[C91 §4 tex 316]: a - 1 must be a multiple of 2^λ");
        }
    }
}

void check_chains_are_views() {
    const GradedCurve G(comb());
    const Polygon& input_curve = G.curve();
    for (std::size_t grade = 0; grade <= G.maximum_grade(); ++grade) {
        const std::size_t len = std::size_t{1} << grade;
        for (std::size_t i = 0; i < G.num_chains(grade); ++i) {
            const Polygon& c = G.chain(grade, i);
            for (std::size_t k = 0; k <= len; ++k)
                assert(&c.vertex(k) == &input_curve.vertex(i * len + k) &&
                       "[C91 §2.4 tex 133]: the input table is never "
                       "copied");
        }
    }
}

void check_chain_adjacency_and_union() {
    const GradedCurve G(staircase(100));
    assert(G.maximum_grade() == 7 && "fixture: 100 vertices pad to 2^7 + 1 = 129 vertices");

    for (std::size_t grade = 0; grade <= G.maximum_grade(); ++grade) {
        for (std::size_t i = 0; i + 1 < G.num_chains(grade); ++i) {
            const Polygon& a = G.chain(grade, i);
            const Polygon& b = G.chain(grade, i + 1);
            assert(&a.vertex(a.num_vertices() - 1) == &b.vertex(0) &&
                   "[C91 §3 tex 160]: consecutive chains share one "
                   "vertex of P");
        }
    }
    for (std::size_t grade = 1; grade <= G.maximum_grade(); ++grade) {
        const std::size_t half = std::size_t{1} << (grade - 1);
        for (std::size_t i = 0; i < G.num_chains(grade); ++i) {
            const Polygon& c = G.chain(grade, i);
            const Polygon& l = G.chain(grade - 1, 2 * i);
            const Polygon& r = G.chain(grade - 1, 2 * i + 1);
            assert(&c.vertex(0) == &l.vertex(0) &&
                   "[C91 §4 tex 316]: a grade-lambda chain is the union of the two grade-(lambda "
                   "- 1) chains it covers");
            assert(&c.vertex(half) == &r.vertex(0) &&
                   "[C91 §4 tex 316]: a grade-lambda chain is the union of the two grade-(lambda "
                   "- 1) chains it covers");
            assert(&c.vertex(2 * half) == &r.vertex(half) &&
                   "[C91 §4 tex 316]: a grade-lambda chain is the union of the two grade-(lambda "
                   "- 1) chains it covers");
        }
    }
}

void check_grade_p_is_whole_curve() {
    const GradedCurve G(staircase(33));
    assert(G.maximum_grade() == 5 && "fixture: 33 = 2^5 + 1 vertices need no padding");
    assert(G.num_chains(G.maximum_grade()) == 1 &&
           "[C91 §4 tex 318]: there is 2^(p - p) = 1 chain in grade p");
    const Polygon& top = G.chain(G.maximum_grade(), 0);
    assert(top.num_vertices() == G.curve().num_vertices() &&
           "[C91 §4 tex 316]: the grade-p chain is the whole curve P");
    assert(&top.vertex(0) == &G.curve().vertex(0) &&
           "[C91 §4 tex 316]: the grade-p chain is the whole curve P");
}

void check_chain_y_extremes() {
    const GradedCurve G(comb());
    for (std::size_t grade = 0; grade <= G.maximum_grade(); ++grade) {
        for (std::size_t i = 0; i < G.num_chains(grade); ++i) {
            const Polygon& c = G.chain(grade, i);
            std::size_t mx = 0, mn = 0;
            for (std::size_t k = 1; k < c.num_vertices(); ++k) {
                if (point_y_above(c.vertex(k), c.vertex(mx)))
                    mx = k;
                if (point_y_below(c.vertex(k), c.vertex(mn)))
                    mn = k;
            }
            assert(c.max_y_vertex() == mx && "[C91 §2 tex 47]: union-combined max must equal scan");
            assert(c.min_y_vertex() == mn && "[C91 §2 tex 47]: union-combined min must equal scan");
        }
    }
}

void check_large_instance() {
    const std::size_t n = 1000;
    const GradedCurve G(staircase(n));
    assert(G.maximum_grade() == 10 && "fixture: 1000 vertices pad to 2^10 + 1 = 1025 vertices");
    assert(G.curve().num_vertices() == 1025 && "[C91 §4 tex 316]: n = 2^p + 1");
    assert(G.num_grades() == 11 && "[C91 §4 tex 319]: there are p + 1 grades");

    std::size_t total_chains = 0;
    for (std::size_t grade = 0; grade <= G.maximum_grade(); ++grade) {
        assert(G.num_chains(grade) == (std::size_t{1} << (G.maximum_grade() - grade)) &&
               "[C91 §4 tex 318]: there are 2^(p - lambda) chains in grade lambda");
        total_chains += G.num_chains(grade);

        const Polygon& first = G.chain(grade, 0);
        const Polygon& last = G.chain(grade, G.num_chains(grade) - 1);
        assert(first.num_vertices() == (std::size_t{1} << grade) + 1 &&
               "[C91 §4 tex 318]: a grade-lambda chain has 2^lambda + 1 vertices");
        assert(&first.vertex(0) == &G.curve().vertex(0) &&
               "[C91 §4 tex 316]: the first chain of every grade starts at v_1");
        assert(&last.vertex(last.num_vertices() - 1) == &G.curve().vertex(1024) &&
               "[C91 §4 tex 316]: the last chain of every grade ends at v_n");
    }

    assert(total_chains == (std::size_t{1} << (G.maximum_grade() + 1)) - 1 &&
           "[C91 §4 tex 318-319]: summing 2^(p - lambda) over the p + 1 grades gives 2^(p + 1) - "
           "1 chains");
}

void check_tiny_curves() {
    {
        const GradedCurve G(staircase(2));
        assert(G.maximum_grade() == 0 && G.num_grades() == 1 && G.num_chains(0) == 1 &&
               "[C91 §4 tex 316-319]: n = 2 = 2^0 + 1 gives p = 0, one grade and one chain");
        assert(G.chain(0, 0).num_vertices() == 2 &&
               "[C91 §4 tex 318]: a grade-0 chain has 2^0 + 1 vertices");
    }
    {
        const GradedCurve G(staircase(3));
        assert(G.maximum_grade() == 1 && G.num_grades() == 2 &&
               "[C91 §4 tex 316, tex 319]: n = 3 = 2^1 + 1 gives p = 1 and two grades");
        assert(G.num_chains(0) == 2 && G.num_chains(1) == 1 &&
               "[C91 §4 tex 318]: there are 2^(p - lambda) chains in grade lambda");
    }
}

void check_asserts_fire() {
    require_assertion_abort([] {
        const GradedCurve G(staircase(13));
        (void)G.num_chains(G.maximum_grade() + 1);
    });
    require_assertion_abort([] {
        const GradedCurve G(staircase(13));
        (void)G.chain(G.maximum_grade() + 1, 0);
    });

    require_assertion_abort([] {
        const GradedCurve G(staircase(13));
        (void)G.chain(0, G.num_chains(0));
    });

    require_assertion_abort([] { (void)pad_curve(staircase(1)); });
    require_assertion_abort([] { (void)GradedCurve(staircase(1)); });
}

void check_chain_grid() {
    std::vector<Point> in;
    in.reserve(7);
    for (std::size_t i = 0; i < 7; ++i)
        in.push_back({Exact(i), Exact((i * 3) % 7), i});
    GradedCurve g(in);
    assert(g.maximum_grade() == 3 && "fixture: 7 vertices pad to 2^3 + 1 = 9 vertices");
    assert(g.curve().num_vertices() == 9 && "[C91 §4 tex 316]: n = 2^p + 1");
    assert(g.curve().vertex(8).x == in.back().x && g.curve().vertex(8).y == in.back().y &&
           "[C91 §4 tex 316]: padding keeps the last vertex");

    for (std::size_t lam = 0; lam <= 3; ++lam) {
        assert(g.num_chains(lam) == (std::size_t{1} << (3 - lam)) &&
               "[C91 §4 tex 318]: there are 2^(p - lambda) chains in grade lambda");
        for (std::size_t i = 0; i < g.num_chains(lam); ++i) {
            const Polygon& c = g.chain(lam, i);
            assert(c.num_vertices() == (std::size_t{1} << lam) + 1 &&
                   "[C91 §4 tex 318]: a grade-lambda chain has 2^lambda + 1 vertices");
            assert(c.table_offset() == i * (std::size_t{1} << lam) &&
                   "[C91 §4 tex 316]: a grade-lambda chain starts at v_a with a - 1 a multiple of "
                   "2^lambda");
        }
    }
    assert(&g.chain(3, 0) == &g.curve() &&
           "[C91 §4 tex 316]: the grade-p chain is the whole curve P");
}
}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(
        argc, argv,
        {{"beta", check_beta},
         {"padding-sizes-and-content", check_padding_sizes_and_content},
         {"padding-no-op", check_padding_no_op},
         {"padding-nonnull-edges", check_padding_nonnull_edges},
         {"padding-y-extremes", check_padding_y_extremes},
         {"grid-facts", check_grid_facts},
         {"chains-are-views", check_chains_are_views},
         {"chain-adjacency-and-union", check_chain_adjacency_and_union},
         {"grade-p-is-whole-curve", check_grade_p_is_whole_curve},
         {"chain-y-extremes", check_chain_y_extremes},
         {"large-instance", check_large_instance},
         {"tiny-curves", check_tiny_curves},
         {"asserts-fire", check_asserts_fire},
         {"chain-grid", check_chain_grid}});
}
