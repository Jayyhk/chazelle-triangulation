#include "support/cases.h"
#include "support/curves.h"
#include "support/map_checks.h"
#include "support/pipeline_fixtures.h"
#include "visibility/down_phase.h"

#include <algorithm>
#include <cassert>
#include <string>

using namespace chazelle;

namespace {

using test::canonical_chord_keys;

struct SubmapState {
    std::vector<std::size_t> fields;
    std::vector<Exact> heights;
    bool operator==(const SubmapState&) const = default;
};

SubmapState submap_state(const Submap& map) {
    SubmapState state;
    const auto append = [&](std::initializer_list<std::size_t> fields) {
        state.fields.insert(state.fields.end(), fields);
    };
    append({map.start_vertex, map.end_vertex, map.start_arc, map.end_arc, map.left_right_boundary(),
            map.num_nodes(), map.num_arcs(), map.num_chords(), map.tree_decomposition().root()});
    for (std::size_t index = 0; index < map.num_nodes(); ++index) {
        const auto& node = map.node(index);
        append({node.dead, node.incident_chords.size()});
        state.fields.insert(state.fields.end(), node.incident_chords.begin(),
                            node.incident_chords.end());
    }
    for (std::size_t index = 0; index < map.num_arcs(); ++index) {
        const auto& arc = map.arc(index);
        append({arc.first_edge, arc.first_side, arc.last_edge, arc.last_side, arc.region_node,
                arc.edge_count, arc.dead});
    }
    for (std::size_t index = 0; index < map.num_chords(); ++index) {
        const auto& chord = map.chord(index);
        append({chord.region[0], chord.region[1], chord.left_adj.count, chord.left_adj.arcs[0],
                chord.left_adj.arcs[1], chord.right_adj.count, chord.right_adj.arcs[0],
                chord.right_adj.arcs[1], chord.left_edge, chord.left_side, chord.right_edge,
                chord.right_side, chord.y_tag, chord.is_null_length, chord.dead});
        state.heights.push_back(chord.y);
    }
    for (std::size_t index = 0; index < map.tree_decomposition().size(); ++index) {
        const auto& node = map.tree_decomposition().node(index);
        append({node.chord_idx, node.region_idx, node.parent, node.left_child, node.right_child});
    }
    return state;
}

std::vector<SubmapState> stored_submaps(const UpPhase& up) {
    std::vector<SubmapState> result;
    for (std::size_t grade = 0; grade < up.graded().num_grades(); ++grade)
        for (std::size_t chain = 0; chain < up.graded().num_chains(grade); ++chain)
            result.push_back(submap_state(up.chain_submap(grade, chain)));
    return result;
}

void check_result(const UpPhase& up, std::size_t grade, std::size_t chain) {
    const Polygon& curve = up.graded().chain(grade, chain);
    const auto& canonical = up.chain_submap(grade, chain);
    canonical.check_invariants(curve);
    assert(canonical.is_conformal() &&
           canonical.is_granular(UpPhase::grade_granularity(grade), curve) &&
           "[C91 §4.1 tex 327]: the stored submap of a grade-lambda chain is canonical, hence "
           "conformal and 2^ceil(beta lambda)-granular");
    const auto result = compute_visibility_map(up, grade, chain);
    const Submap& map = result.visibility_map;
    map.check_invariants(curve);
    assert(map.is_conformal() && map.is_semigranular(1) &&
           "[C91 §2.3 tex 114, §2.2 tex 106]: V(C) has tree degree at most 4 and every arc has at "
           "most one nonnull edge");
    assert(map.num_nodes() == map.num_live_nodes() && map.num_chords() == map.num_live_chords() &&
           map.num_arcs() == map.num_live_arcs() && !map.tree_decomposition().empty() &&
           "[C91 §2.4 tex 135-139]: the refined map is in normal form, with no deleted records "
           "and its tree decomposition available");
    assert(map.num_nodes() == map.num_chords() + 1 &&
           map.tree_decomposition().size() == 2 * map.num_nodes() - 1 &&
           "[C91 §2.3 tex 114]: there is one more region than chords, and the tree decomposition "
           "has one internal node per exit chord and one leaf per region");
    const auto reference = build_full_visibility_map(curve);
    const auto expected = canonical_chord_keys(reference, curve);
    const auto actual = canonical_chord_keys(map, curve);
    assert(actual == expected &&
           "[C91 Theorem 4.3 tex 390]: up-phase followed by down-phase recovers V(C)");
    const auto inherited = canonical_chord_keys(canonical, curve, true);
    assert(std::includes(actual.begin(), actual.end(), inherited.begin(), inherited.end()) &&
           "[C91 §2.1 tex 70, §4.2]: retain vertex chords when discarding augmentation");
    std::size_t parameter = grade;
    std::size_t rounds = 0;
    while (UpPhase::grade_granularity(parameter) > REGION_COMPLETION_GRANULARITY) {
        parameter = ceil_beta(parameter);
        ++rounds;
    }
    assert(result.refinement_rounds == rounds && (rounds == 0 || result.region_boundaries > 0) &&
           "[C91 Lemma 4.2 tex 367-379]: the down-phase refines once per step from lambda to "
           "ceil(beta lambda) until the constant-grade base case, extracting region boundaries in "
           "each refinement");
    test::require_linear_completion_work(result.completion_work, curve.num_vertices());
}

void check_curve(const std::vector<Point>& vertices, bool all_chains) {
    const UpPhase up(vertices);
    const auto& graded = up.graded();
    const auto positions = graded.original_vertex_positions();
    assert(positions.size() == vertices.size() && positions.front() == 0 &&
           positions.back() + 1 == graded.curve().num_vertices() &&
           "[C91 §4 tex 316]: padding keeps every input vertex and the two curve ends");
    assert(graded.curve().num_edges() == (std::size_t{1} << graded.maximum_grade()) &&
           graded.curve().num_vertices() < 2 * vertices.size() &&
           "[C91 §4 tex 316]: the padded curve has 2^p + 1 vertices, fewer than twice the input");
    for (std::size_t vertex = 0; vertex < vertices.size(); ++vertex) {
        const Point& retained = graded.curve().vertex(positions[vertex]);
        assert(retained.x == vertices[vertex].x && retained.y == vertices[vertex].y &&
               "[C91 §4 tex 316]: padding adds vertices without moving the input ones");
    }
    const auto before = stored_submaps(up);
    for (std::size_t grade = 0; grade < graded.num_grades(); ++grade) {
        const std::size_t count = graded.num_chains(grade);
        if (all_chains) {
            for (std::size_t chain = 0; chain < count; ++chain)
                check_result(up, grade, chain);
        } else {
            check_result(up, grade, count - 1);
        }
    }
    assert(stored_submaps(up) == before &&
           "[C91 §4.2 tex 362-367]: refinement preserves the stored up-phase data");
    if (all_chains) {
        const auto first = compute_visibility_map(up);
        const auto second = compute_visibility_map(up);
        assert(canonical_chord_keys(first.visibility_map, graded.curve()) ==
                   canonical_chord_keys(second.visibility_map, graded.curve()) &&
               "[C91 §4.2 tex 362-367]: refinement only reads the stored up-phase data, so a "
               "second run recovers the same V(P)");
    }
    assert(stored_submaps(up) == before &&
           "[C91 §4.2 tex 362-367]: computing V(P) preserves the stored up-phase data");
}

std::vector<Point> random_curve(std::size_t selected) {
    test::DeterministicRandomGenerator random(41991);
    std::vector<Point> vertices;
    for (std::size_t sample = 0; sample <= selected; ++sample) {
        const std::size_t count = 18 + random.next() % 24;
        vertices = test::random_height_vertices(random, count, 7, Exact{1} / 3, Exact{1} / 5);
    }
    for (Point& point : vertices) {
        if (selected % 3 == 0)
            std::swap(point.x, point.y);
        if (selected % 3 == 1)
            point.x = -point.x;
    }
    return test::boundary_order(vertices, selected % 2 == 0, 0, 101);
}

std::vector<Point> vertical_curve(std::size_t count) {
    std::vector<Point> vertices;
    vertices.reserve(count);
    for (std::size_t vertex = 0; vertex < count; ++vertex)
        vertices.push_back({0, Exact(vertex), vertex + 23});
    return vertices;
}

}

int main(int argc, char** argv) {
    std::vector<test::TestCase> cases;
    const auto fixtures = test::polygon_fixtures();
    for (std::size_t f = 0; f < fixtures.size(); ++f)
        for (bool reverse : {false, true})
            cases.push_back(
                {"fixture-" + std::to_string(f) + (reverse ? "-reversed" : ""),
                 [&fixtures, f, reverse] {
                     check_curve(test::boundary_order(fixtures[f], reverse, fixtures[f].size() / 2),
                                 true);
                 }});
    for (std::size_t sample = 0; sample < 12; ++sample)
        cases.push_back(
            {"random-" + std::to_string(sample), [=] { check_curve(random_curve(sample), true); }});
    for (std::size_t count : {2U, 1025U, 1026U, 2050U})
        cases.push_back({"vertical-" + std::to_string(count),
                         [=] { check_curve(vertical_curve(count), false); }});
    return test::run_cases(argc, argv, cases);
}
