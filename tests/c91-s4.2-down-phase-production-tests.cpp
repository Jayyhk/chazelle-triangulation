#include "support/cases.h"
#include "support/curves.h"
#include "support/map_checks.h"
#include "support/pipeline_fixtures.h"
#include "visibility/down_phase.h"

#include <algorithm>
#include <string>
#include <vector>

using namespace chazelle;
using chazelle::test::require;

namespace {

std::vector<test::ChordKey> keys(const Submap& map, const Polygon& curve) {
    for (std::size_t i = 0; i < map.num_chords(); ++i) {
        const Chord& chord = map.chord(i);
        const std::size_t source = curve.local_index_of_tag(chord.y_tag);
        require(source != NONE &&
                    symbolic_y_equal(chord.symbolic_y(), symbolic_y_of(curve.vertex(source))),
                "[C91 §2.1 tex 72]: every full-map chord retains its original source level");
    }
    return test::canonical_chord_keys(map, curve);
}

void check_large_curve(std::vector<Point> vertices) {
    const UpPhase up(std::move(vertices));
    const Polygon& curve = up.graded().curve();
    const auto result = compute_visibility_map(up);
    require(result.refinement_rounds == 1 && result.region_boundaries > 0,
            "[C91 Lemma 4.2 tex 364-381]: grade 11 must exercise inductive refinement");
    require(result.visibility_map.is_conformal() && result.visibility_map.is_semigranular(1) &&
                !result.visibility_map.tree_decomposition().empty(),
            "[C91 §§2.1/2.4]: V(C) is conformal and represented in normal form");
    const Submap reference = build_full_visibility_map(curve);
    require(keys(result.visibility_map, curve) == keys(reference, curve),
            "[C91 Theorem 4.3 tex 390]: the production algorithm must recover exactly V(C)");
    test::require_linear_completion_work(result.completion_work, curve.num_vertices());
}

void check_sample(std::size_t selected) {
    chazelle::test::DeterministicRandomGenerator random(337);
    for (std::size_t sample = 0; sample <= selected; ++sample) {
        std::vector<Point> vertices =
            test::random_height_vertices(random, 2049, 17, Exact{1} / 3, Exact{1} / 5);
        if (sample != selected)
            continue;
        if (sample == 1)
            for (Point& vertex : vertices)
                vertex.x = -vertex.x;
        vertices = test::boundary_order(
            test::quarter_turns(std::move(vertices), sample % 2 == 0 ? 1U : 0U), sample % 2 == 0, 0,
            101);
        check_large_curve(std::move(vertices));
    }
}

}

int main(int argc, char** argv) {
    std::vector<chazelle::test::TestCase> cases;
    for (std::size_t sample = 0; sample < 4; ++sample)
        cases.push_back({"sample-" + std::to_string(sample), [=] { check_sample(sample); }});
    return chazelle::test::run_cases(argc, argv, cases);
}
