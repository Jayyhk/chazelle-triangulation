#include "polygon/polygon.h"
#include "support/cases.h"
#include "visibility/chain.h"
#include "visibility/up_phase.h"

#include <cassert>
#include <cmath>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <utility>

using namespace chazelle;

namespace {

static_assert(!std::is_convertible_v<Exact, double>);
static_assert(!std::is_constructible_v<Exact, long double>);

void check_rational_arithmetic() {
    const Exact third = Exact{1} / 3;
    assert(third * 3 == 1 && third + third + third == 1 &&
           "Exact: one third is represented exactly, so three thirds sum to exactly "
           "1");
    const Exact largest_integer{std::numeric_limits<std::uint64_t>::max()};
    assert(largest_integer + 1 == Exact{std::uint64_t{1} << 63} * 2 &&
           "Exact: integer arithmetic does not overflow at 2^64");

    Exact a = third;
    a += a;
    assert(a == third * 2 && "Exact: compound addition doubles exactly");
    a *= a;
    assert(a == Exact{4} / 9 && "Exact: compound multiplication squares exactly");
    Exact b = std::move(a);
    assert(b == Exact{4} / 9 && "Exact: a moved-from value transfers its exact value");
    a = b;
    a /= a;
    assert(a == 1 && b == Exact{4} / 9 &&
           "Exact: self-division gives 1 and leaves the copied value intact");
}

void check_exact_binary64_import() {
    const double adjacent = std::nextafter(1.0, 2.0);
    const Exact ulp = Exact{adjacent} - 1;
    assert(ulp == Exact{1} / (Exact{std::uint64_t{1} << 52}) &&
           "Exact: binary64 import keeps every bit, so the ulp above 1 is exactly "
           "2^-52");
    const Exact halfway = exact_midpoint(1, adjacent);
    assert(halfway > 1 && halfway < adjacent && halfway - 1 == ulp / 2 &&
           "Exact: the midpoint of two adjacent doubles is exact and lies strictly "
           "between them");

    const Exact tiny{std::numeric_limits<double>::denorm_min()};
    assert(tiny > 0 && tiny / 2 > 0 && (tiny / 2) * 2 == tiny &&
           "Exact: subnormal doubles import exactly and halve without underflow");
    const Exact huge{std::numeric_limits<double>::max()};
    assert(huge * 2 > huge && (huge * 2) / 2 == huge &&
           "Exact: the largest double imports exactly and doubles without overflow");
}

void check_exact_subdivision_and_crossing() {
    const double adjacent = std::nextafter(1.0, 2.0);
    const std::vector<Point> input{{1, 0, 0}, {adjacent, 2, 1}, {2, 1, 2}, {3, 3, 3}};
    const auto padded = pad_curve(input);
    const Point& mid = padded[1];
    const Exact determinant = (input[1].x - input[0].x) * (mid.y - input[0].y) -
                              (input[1].y - input[0].y) * (mid.x - input[0].x);
    assert(determinant == 0 && mid.x > input[0].x && mid.x < input[1].x &&
           "[C91 §4 tex 316]: the padding vertex lies exactly on the padded edge, "
           "strictly between its ends");

    Polygon c(input);
    Exact crossing;
    assert(edge_crossing_x(c, 0, {1, 2}, &crossing) &&
           "[C91 §2.1 tex 70]: the chord level y = 1 crosses edge 0");
    assert(crossing == mid.x &&
           "[C91 §2.1 tex 70]: the crossing x is exact and equals the padding vertex "
           "on that level");
    assert(edge_x_at_y(c, 0, {1, 2}) == crossing &&
           "[C91 §2.1 tex 70]: both crossing routines agree exactly");
    UpPhase up(input);
    assert(up.chain_submap(up.graded().maximum_grade(), 0)
               .is_granular(UpPhase::grade_granularity(up.graded().maximum_grade()),
                            up.graded().curve()) &&
           "[C91 §4.1 tex 327]: the up-phase submap of the whole curve is canonical, "
           "hence granular");

    std::vector<Point> diagonal;
    double q = 1.0;
    for (std::size_t i = 0; i < 4; ++i) {
        diagonal.push_back({q, q, i});
        q = std::nextafter(q, 2.0);
    }
    UpPhase diagonal_up(diagonal);
    const Polygon& d = diagonal_up.graded().curve();
    for (std::size_t i = 0; i < d.num_vertices(); ++i)
        assert(d.vertex(i).x == d.vertex(i).y &&
               "fixture: padding a diagonal curve keeps every vertex on the line x = y");
    assert(d.vertex(0).x < d.vertex(1).x && d.vertex(1).x < d.vertex(2).x &&
           "[C91 §4 tex 316]: padding keeps the vertices in curve order along "
           "adjacent doubles");
}

void check_exact_branch_order() {
    const double huge = std::numeric_limits<double>::max();
    const Point u{huge, huge, 0}, v{0, 0, 1};
    const Point w{std::nextafter(huge, 0.0), huge, 2};

    assert(!extremum_prev_branch_left(u, v, w) &&
           "[C91 §2.1 tex 72]: the side of a local extremum is decided exactly at "
           "the largest doubles");
    const double tiny = std::numeric_limits<double>::denorm_min();
    const Point a{tiny, tiny, 0}, b{0, 0, 1}, c{2 * tiny, tiny, 2};
    assert(extremum_prev_branch_left(a, b, c) &&
           "[C91 §2.1 tex 72]: the side of a local extremum is decided exactly at "
           "subnormal doubles");
}

void check_infinitesimals() {
    const Exact first = Exact::infinitesimal(3);
    const Exact second = Exact::infinitesimal(2);
    const Exact third = Exact::infinitesimal(1);
    const Exact fourth = Exact::infinitesimal(0);
    assert(first > 0 && first < Exact{1} / Exact{2} &&
           "[C91 §2 tex 47]: a perturbation infinitesimal is positive and below "
           "every positive rational");
    assert(second < first * first && third < second * second && fourth < third * third &&
           "[C91 §2 tex 47]: each lower infinitesimal level is below the square of "
           "the level above");
    assert(1 / first > Exact{std::numeric_limits<std::uint64_t>::max()} &&
           "[C91 §2 tex 47]: the reciprocal of an infinitesimal exceeds every "
           "rational");
    assert((1 + first) / (1 - first) > 1 && (1 + first) * (1 - first) == 1 - first * first &&
           "[C91 §2 tex 47]: quotients and products with infinitesimals are exact");
    Exact value = (first + second) / (first - second);
    value += value;
    assert(value > 2 && value < 3 &&
           "[C91 §2 tex 47]: (first + second) / (first - second) exceeds 1 by an "
           "infinitesimal, so twice it is between 2 and 3");
    value /= value;
    assert(value == 1 && "[C91 §2 tex 47]: infinitesimal quotients divide to exactly 1");
    const Exact quotient = (first * second + third) / (first * second);
    assert(quotient > 1 && quotient < 1 + second &&
           "[C91 §2 tex 47]: third / (first * second) stays below second, so lower "
           "levels stay negligible after division");
    const Exact finite = (2 + first) / (1 - second);
    assert(finite > 1 && finite < 3 && -finite < -1 && -finite > -3 &&
           "[C91 §2 tex 47]: a finite value perturbed by infinitesimals keeps its "
           "rational sign and range");
    assert(finite * first > 0 && finite * first < 1 && finite / first > 100 &&
           "[C91 §2 tex 47]: a finite value times an infinitesimal is infinitesimal, "
           "divided by one is infinite");
    assert((1 + second) / (1 - first) > 1 + first &&
           "[C91 §2 tex 47]: comparison of perturbed quotients is decided at the "
           "leading infinitesimal");
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(
        argc, argv,
        {{"rational-arithmetic", check_rational_arithmetic},
         {"exact-binary64-import", check_exact_binary64_import},
         {"exact-subdivision-and-crossing", check_exact_subdivision_and_crossing},
         {"exact-branch-order", check_exact_branch_order},
         {"infinitesimals", check_infinitesimals}});
}
