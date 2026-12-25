#include "merge/granularity.h"
#include "submap/chord_inventory.h"
#include "support/cases.h"
#include "support/curves.h"
#include "support/map_checks.h"
#include "support/pipeline_fixtures.h"
#include "visibility/bounded_regions.h"
#include "visibility/naive_visibility.h"
#include "visibility/up_phase.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdio>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using namespace chazelle;

namespace {

void check_completion(const Polygon& curve, const Submap& coarse, std::size_t granularity) {
    const auto completed = complete_bounded_regions(curve, coarse, granularity);
    const Submap& full = completed.visibility_map;
    full.check_invariants(curve);
    const Submap reference = build_full_visibility_map(curve);
    const auto actual_keys = test::canonical_chord_keys(full, curve);
    auto reference_keys = test::canonical_chord_keys(reference, curve);
    const auto coarse_keys = test::canonical_chord_keys(coarse, curve);
    reference_keys.insert(reference_keys.end(), coarse_keys.begin(), coarse_keys.end());
    std::sort(reference_keys.begin(), reference_keys.end());
    reference_keys.erase(std::unique(reference_keys.begin(), reference_keys.end()),
                         reference_keys.end());
    if (actual_keys != reference_keys) {
        std::fprintf(stderr, "Chord mismatch: %zu vertices, first tag %zu\n", curve.num_vertices(),
                     curve.vertex(0).index);
        std::fprintf(stderr, "Actual %zu, expected %zu\n", actual_keys.size(),
                     reference_keys.size());
        for (const auto& key : reference_keys)
            if (std::find(actual_keys.begin(), actual_keys.end(), key) == actual_keys.end())
                std::fprintf(stderr, "Expected %zu: %zu/%u -- %zu/%u null %u\n", std::get<0>(key),
                             std::get<1>(key), std::get<2>(key), std::get<3>(key), std::get<4>(key),
                             std::get<5>(key));
        for (const auto& key : actual_keys)
            if (std::count(actual_keys.begin(), actual_keys.end(), key) !=
                std::count(reference_keys.begin(), reference_keys.end(), key))
                std::fprintf(stderr, "Extra %zu: %zu/%u -- %zu/%u null %u\n", std::get<0>(key),
                             std::get<1>(key), std::get<2>(key), std::get<3>(key), std::get<4>(key),
                             std::get<5>(key));
    }
    assert(actual_keys == reference_keys &&
           "[C91 Lemma 4.2 tex 367]: bounded-region completion recovers every full-map chord");
    assert(full.is_conformal() && full.is_semigranular(1) &&
           "[C91 Lemma 4.2 tex 367]: the completed map is conformal and every arc has at most one "
           "nonnull edge");
    const std::size_t n = curve.num_vertices();
    const std::size_t m = coarse.num_arcs();
    assert(completed.work.vertex_occurrences <= 4 * n + 8 * m &&
           "[C91 §4.2 tex 367]: completion lists each vertex once per incident edge side, at most "
           "4 times (two edges, two sides), plus at most 8 occurrences per arc at the ends shared "
           "by consecutive arcs");
    assert(completed.work.height_comparisons <=
               test::REGION_HEIGHT_RUNS * completed.work.vertex_occurrences &&
           "[C91 §4.2 tex 367, Lemma 2.3 tex 126]: a region of the coarse map splits into a "
           "constant number of monotone height runs, so each vertex occurrence costs a constant "
           "number of comparisons");
    assert(completed.work.ray_edge_tests <= 64 * n &&
           "[C91 §4.2 tex 367, Lemma 2.3 tex 126]: each missing chord is found by scanning the "
           "edges of one region, a constant number, so the ray-edge tests are linear in n");
    assert(completed.work.endpoint_visits <= 12 * full.num_chords() &&
           "[C91 §3.1 tex 226, §4.2 tex 367]: sorting the chord endpoints along the double "
           "boundary visits each of the two ends of a chord at most 6 times: two passes over its "
           "arc list, two more on the start arc, one bucket pass and one pass over its group of "
           "equal ends");
}

void check_curve(std::vector<Point> vertices) {
    const UpPhase up(std::move(vertices));
    for (std::size_t grade = 0; grade <= up.graded().maximum_grade(); ++grade) {
        assert(UpPhase::grade_granularity(grade) <= REGION_COMPLETION_GRANULARITY &&
               "fixture: these curves are small enough that every grade is a constant-grade base "
               "case of [C91 Lemma 4.2 tex 367]");
        for (std::size_t chain = 0; chain < up.graded().num_chains(grade); ++chain)
            check_completion(up.graded().chain(grade, chain), up.chain_submap(grade, chain),
                             UpPhase::grade_granularity(grade));
    }
    const std::size_t last = up.graded().curve().num_vertices() - 1;
    if (last >= 8) {
        const auto portion = up.compute_canonical_portion(1, last - 1);
        check_completion(portion.curve, portion.submap,
                         canonical_granularity(portion.curve.num_edges()));
    }
}

std::vector<std::vector<Point>> fixtures() {
    std::vector<std::vector<Point>> curves{test::square_vertices(), test::spiral_vertices()};
    for (std::size_t length : {std::size_t{2}, std::size_t{18}, std::size_t{66}}) {
        std::vector<Point> horizontal;
        std::vector<Point> comb;
        for (std::size_t v = 0; v < length; ++v) {
            horizontal.push_back({Exact(v), 0, v});
            comb.push_back({Exact(v), Exact(v % 2 == 0 ? 0 : 9), v});
        }
        curves.push_back(std::move(horizontal));
        curves.push_back(std::move(comb));
    }
    return curves;
}

void check_height_sequences() {
    for (std::size_t sequence = 0; sequence < 243; ++sequence)
        check_curve(test::ternary_height_vertices(sequence, 5, 1, 31));
}

PendingChord full_map_chord(const Polygon& curve, std::size_t tag, bool null_length) {
    const Submap full = build_full_visibility_map(curve);
    std::vector<PendingChord> found;
    for (std::size_t i = 0; i < full.num_chords(); ++i) {
        const Chord& c = full.chord(i);
        if (!c.dead && c.y_tag == tag && c.is_null_length == null_length)
            found.push_back({c.symbolic_y(), c.left_edge, c.left_side, c.right_edge, c.right_side,
                             c.is_null_length});
    }
    assert(found.size() == 1 && "[C91 §2.1 tex 70-72]: the fixture vertex has exactly one such "
                                "chord in V(C)");
    return found[0];
}

void check_endpoint_comparison() {
    const Polygon curve({{0, 0, 7}, {4, 3, 8}});
    std::vector<PendingChord> chords{full_map_chord(curve, 7, false)};
    assert(chords[0].left_edge_c == 0 && chords[0].left_side == LEFT &&
           chords[0].right_edge_c == 0 && chords[0].right_side == RIGHT &&
           "[C91 §2.1 tex 72]: the chord of C's first endpoint joins its two companions");
    const ChordEndpoint left{0, LEFT, chords[0].y, 0, true};
    const ChordEndpoint right{0, RIGHT, chords[0].y, 0, false};
    assert(!chord_endpoint_precedes(curve, chords, left, left) &&
           !chord_endpoint_precedes(curve, chords, right, right) &&
           "[C91 §3.1 tex 226]: the order of chord endpoints along the double boundary is strict");
    assert(chord_endpoint_precedes(curve, chords, left, right) &&
           !chord_endpoint_precedes(curve, chords, right, left) &&
           "[C91 §3.1 tex 226]: along the double boundary the left-side end of the chord comes "
           "before its right-side end");

    const Polygon turn({{0, 0, 7}, {1, 3, 8}, {2, 0, 9}});
    chords = {full_map_chord(turn, 8, true)};
    assert(chords[0].left_edge_c == 1 && chords[0].left_side == RIGHT &&
           chords[0].right_edge_c == 0 && chords[0].right_side == RIGHT &&
           "[C91 §2.1 tex 72]: the null chord of the maximum joins its duplicates on the inside "
           "of the turn");
    const ChordEndpoint null_left{1, RIGHT, chords[0].y, 0, true};
    const ChordEndpoint null_right{0, RIGHT, chords[0].y, 0, false};
    assert(!chord_endpoint_precedes(turn, chords, null_left, null_left) &&
           !chord_endpoint_precedes(turn, chords, null_right, null_right) &&
           "[C91 §3.1 tex 226]: the order of chord endpoints along the double boundary is strict");
    assert(chord_endpoint_precedes(turn, chords, null_left, null_right) &&
           !chord_endpoint_precedes(turn, chords, null_right, null_left) &&
           "[C91 §2.1 tex 72, §3.1 tex 226]: the two duplicates of the null chord are next to "
           "each other along the double boundary, edge 1 before edge 0");
    chords.push_back(full_map_chord(turn, 8, false));
    const std::vector<ChordEndpoint> copies{
        null_left,
        null_right,
        {chords[1].left_edge_c, chords[1].left_side, chords[1].y, 1, true},
        {chords[1].right_edge_c, chords[1].right_side, chords[1].y, 1, false}};
    auto precedes = [&](const auto& a, const auto& b) {
        return chord_endpoint_precedes(turn, chords, a, b);
    };
    auto equivalent = [&](const auto& a, const auto& b) {
        return !precedes(a, b) && !precedes(b, a);
    };
    for (const auto& a : copies)
        for (const auto& b : copies)
            for (const auto& c : copies) {
                assert((!(precedes(a, b) && precedes(b, c)) || precedes(a, c)) &&
                       "[C91 §3.1 tex 226]: the endpoint order used for sorting is transitive");
                assert((!(equivalent(a, b) && equivalent(b, c)) || equivalent(a, c)) &&
                       "[C91 §3.1 tex 226]: ties of the endpoint order used for sorting are "
                       "transitive");
            }
}

void check_chordless_input() {
    for (const auto& vertices : std::vector<std::vector<Point>>{
             {{0, 0, 0}, {3, 5, 1}}, {{0, 0, 0}, {3, 5, 1}, {6, 0, 2}}}) {
        const Polygon curve(vertices);
        Submap coarse = build_full_visibility_map(curve);
        enforce_granularity(coarse, curve, REGION_COMPLETION_GRANULARITY);
        coarse.normalize(curve);
        assert(coarse.num_chords() == 0 &&
               "fixture: a curve of at most two edges forms one region of weight at most the "
               "base case granularity, so enforcing it removes every chord");
        check_completion(curve, coarse, REGION_COMPLETION_GRANULARITY);
    }
}

void check_random_curve(std::size_t selected) {
    chazelle::test::DeterministicRandomGenerator random(42);
    for (std::size_t sample = 0; sample < 30; ++sample) {
        const std::size_t n = 3 + random.next() % 96;
        std::vector<Point> vertices = test::random_height_vertices(random, n, 21, 1, Exact{1} / 3);
        if (sample == selected)
            check_curve(std::move(vertices));
    }
}

void check_grade_ten() {
    std::vector<Point> vertices;
    vertices.reserve(1025);
    for (std::size_t v = 0; v < 1025; ++v)
        vertices.push_back({Exact(v), 0, v});
    const UpPhase up(std::move(vertices));
    assert(up.graded().maximum_grade() == 10 &&
           "fixture: 1025 = 2^10 + 1 vertices need no padding and form one grade-10 chain [C91 "
           "§4 tex 316]");
    check_completion(up.graded().curve(), up.chain_submap(10, 0), UpPhase::grade_granularity(10));
}

}

int main(int argc, char** argv) {
    const std::vector<std::vector<Point>> curves = fixtures();
    std::vector<chazelle::test::TestCase> cases{{"endpoint-comparison", check_endpoint_comparison}};
    for (std::size_t f = 0; f < curves.size(); ++f)
        for (std::size_t rotation = 0; rotation < 4; ++rotation)
            for (const bool reverse : {false, true})
                cases.push_back({"fixture-" + std::to_string(f) + "-rotation-" +
                                     std::to_string(rotation) + (reverse ? "-reversed" : ""),
                                 [&curves, f, rotation, reverse] {
                                     check_curve(test::boundary_order(
                                         test::quarter_turns(curves[f], rotation), reverse, 0, 17));
                                 }});
    cases.push_back({"height-sequences", check_height_sequences});
    cases.push_back({"chordless-input", check_chordless_input});
    for (std::size_t sample = 0; sample < 30; ++sample)
        cases.push_back(
            {"random-curve-" + std::to_string(sample), [=] { check_random_curve(sample); }});
    cases.push_back({"grade-ten", check_grade_ten});
    return chazelle::test::run_cases(argc, argv, cases);
}
