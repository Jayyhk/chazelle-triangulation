#include "polygon/perturbation.h"
#include "polygon/point.h"
#include "support/cases.h"

#include <algorithm>
#include <cassert>
#include <vector>

using namespace chazelle;

namespace {

void check_distinct_y() {
    assert(symbolic_y_less({1.0, 0}, {2.0, 0}) && !symbolic_y_less({2.0, 0}, {1.0, 0}) &&
           !symbolic_y_less({1.0, 0}, {1.0, 0}) &&
           "[C91 §2 tex 47]: the perturbed order keeps the exact order of distinct heights and is "
           "irreflexive");
    assert(symbolic_y_compare({1.0, 0}, {2.0, 0}) == -1 &&
           symbolic_y_compare({2.0, 0}, {1.0, 0}) == +1 &&
           symbolic_y_compare({5.0, 3}, {5.0, 3}) == 0 &&
           "[C91 §2 tex 47]: the three-way comparison agrees with the perturbed order");
}

void check_sos_tiebreak() {
    assert(!symbolic_y_less({4.0, 0}, {4.0, 1}) && symbolic_y_less({4.0, 1}, {4.0, 0}) &&
           "[C91 §2 tex 47]: symbolic perturbation orders equal heights strictly, the larger tag "
           "lower");
    assert(symbolic_y_compare({4.0, 0}, {4.0, 1}) == +1 &&
           symbolic_y_compare({4.0, 1}, {4.0, 0}) == -1 &&
           "[C91 §2 tex 47]: the three-way comparison breaks equal heights by tag");

    std::vector<SymbolicY> v = {{4.0, 0}, {4.0, 2}, {4.0, 1}};
    std::sort(v.begin(), v.end(), symbolic_y_less);
    assert(v[0].tag == 2 && v[1].tag == 1 && v[2].tag == 0 &&
           "[C91 §2 tex 47]: three equal heights sort into a strict order by tag");
}

void check_transitivity() {
    Point a{0.0, 0.0, 0};
    Point b{0.0, 0.0, 1};
    Point c{0.0, 0.0, 2};

    assert(point_y_order(a, b) == +1 && point_y_order(b, c) == +1 && point_y_order(a, c) == +1 &&
           "[C91 §2 tex 47]: the perturbed vertex order is transitive on coincident points");

    std::vector<Point> pts = {a, b, c};
    std::sort(pts.begin(), pts.end(), point_y_below);
    assert(pts[0].index == 2 && pts[1].index == 1 && pts[2].index == 0 &&
           "[C91 §2 tex 47]: no two distinct vertices share a perturbed height, so coincident "
           "points sort strictly");
}

void check_equality() {
    assert(symbolic_y_equal({3.0, 5}, {3.0, 5}) && !symbolic_y_equal({3.0, 5}, {3.0, 6}) &&
           !symbolic_y_equal({3.0, 5}, {3.1, 5}) &&
           "[C91 §2 tex 47]: two symbolic heights are equal only with equal height and tag");
    assert(symbolic_y_compare({3.0, 5}, {3.0, 5}) == 0 &&
           symbolic_y_compare({3.0, 5}, {3.0, 6}) != 0 &&
           "[C91 §2 tex 47]: the three-way comparison is zero exactly on equal symbolic heights");
}

void check_leq() {
    SymbolicY a{1.0, 0};
    SymbolicY b{2.0, 0};

    assert(symbolic_y_leq(a, a) && symbolic_y_leq(a, b) && !symbolic_y_leq(b, a) &&
           "[C91 §2 tex 47]: <= is the reflexive closure of the perturbed order");

    SymbolicY c{1.0, 0};
    SymbolicY d{1.0, 1};
    assert(symbolic_y_leq(d, c) && !symbolic_y_leq(c, d) &&
           "[C91 §2 tex 47]: <= breaks equal heights by tag");

    assert(symbolic_y_geq(a, a) && symbolic_y_geq(b, a) && !symbolic_y_geq(a, b) &&
           symbolic_y_geq(c, d) && !symbolic_y_geq(d, c) &&
           "[C91 §2 tex 47]: >= is the converse of <= in the perturbed order");

    assert(!symbolic_y_greater(a, a) && symbolic_y_greater(b, a) && !symbolic_y_greater(a, b) &&
           symbolic_y_greater(c, d) && !symbolic_y_greater(d, c) &&
           "[C91 §2 tex 47]: > is the strict converse of the perturbed order");
}

void check_point_helpers() {
    Point p{3.0, 5.0, 7};
    SymbolicY sy = symbolic_y_of(p);
    assert(sy.y == 5.0 && sy.tag == 7 &&
           "[C91 §2 tex 47]: a vertex's symbolic height is its y with its tag");

    Point a{0.0, 1.0, 0};
    Point b{0.0, 2.0, 0};
    assert(point_y_below(a, b) && !point_y_below(b, a) && point_y_above(b, a) &&
           !point_y_above(a, b) && !point_y_above(a, a) &&
           "[C91 §2 tex 47]: below and above follow the perturbed order of the vertices");
    assert(point_y_order(a, b) == -1 && point_y_order(b, a) == +1 && point_y_order(a, a) == 0 &&
           "[C91 §2 tex 47]: the three-way vertex comparison agrees with below and above");
}

void check_sos_none() {
    SymbolicY none_tag{0.0, SOS_NONE};
    SymbolicY zero_tag{0.0, 0};

    assert(symbolic_y_less(none_tag, zero_tag) && !symbolic_y_less(zero_tag, none_tag) &&
           "[C91 §2 tex 47]: an untagged height lies below every tagged vertex of the same y");

    SymbolicY none2{0.0, SOS_NONE};
    assert(symbolic_y_equal(none_tag, none2) &&
           "[C91 §2 tex 47]: untagged heights of the same y are equal");
}

void check_square_vertices() {
    Point v0{0.0, 0.0, 0};
    Point v1{4.0, 0.0, 1};
    Point v2{4.0, 4.0, 2};
    Point v3{0.0, 4.0, 3};

    assert(point_y_order(v0, v1) == +1 && point_y_below(v1, v0) &&
           "[C91 §2 tex 47]: the bottom edge of the square is tilted by the perturbation");
    assert(point_y_order(v2, v3) == +1 && point_y_below(v3, v2) &&
           "[C91 §2 tex 47]: the top edge of the square is tilted by the perturbation");
    assert(point_y_order(v2, v0) == +1 && point_y_below(v0, v2) &&
           "[C91 §2 tex 47]: distinct heights keep their exact order");

    std::vector<Point> pts = {v0, v1, v2, v3};
    std::sort(pts.begin(), pts.end(), point_y_below);
    assert(pts[0].index == 1 && pts[1].index == 0 && pts[2].index == 3 && pts[3].index == 2 &&
           "[C91 §2 tex 47]: the four square vertices have pairwise distinct perturbed heights");
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(argc, argv,
                                     {{"distinct-y", check_distinct_y},
                                      {"sos-tiebreak", check_sos_tiebreak},
                                      {"transitivity", check_transitivity},
                                      {"equality", check_equality},
                                      {"leq", check_leq},
                                      {"point-helpers", check_point_helpers},
                                      {"sos-none", check_sos_none},
                                      {"square-vertices", check_square_vertices}});
}
