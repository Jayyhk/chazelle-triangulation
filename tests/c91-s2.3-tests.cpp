#include "polygon/polygon.h"
#include "submap/submap.h"
#include "support/cases.h"
#include "support/map_checks.h"
#include "support/pipeline_fixtures.h"
#include "support/random.h"
#include "visibility/naive_visibility.h"

#include <algorithm>
#include <cassert>
#include <initializer_list>
#include <string>
#include <vector>

using namespace chazelle;

using test::ChordKey;

namespace {

std::size_t required_chord(const Submap& s, const ChordKey& k) {
    const std::size_t found = test::find_chord(s, k);
    assert(found != NONE && "[C91 §2.1 tex 70]: the requested chord is a chord of V(C)");
    return found;
}

Submap keep_chords(const Polygon& curve, std::initializer_list<ChordKey> keys) {
    std::vector<ChordKey> wanted(keys);
    Submap s = test::visibility_submap(curve, [&](const Chord& c) {
        return std::any_of(wanted.begin(), wanted.end(),
                           [&](const ChordKey& k) { return test::chord_key(c) == k; });
    });
    assert(s.num_chords() == wanted.size() &&
           "[C91 §2.2 tex 96]: a submap of V(C) keeps exactly the chords not removed");
    for (const ChordKey& k : wanted)
        (void)required_chord(s, k);
    test::assert_geometric_submap(s, curve);
    return s;
}

std::size_t other_region(const Submap& s, std::size_t chord, std::size_t region) {
    const Chord& c = s.chord(chord);
    assert((c.region[0] == region || c.region[1] == region) &&
           "[C91 §2.2 tex 110]: a chord is an edge of the tree of the submap");
    return c.region[0] == region ? c.region[1] : c.region[0];
}

std::size_t shared_region(const Submap& s, std::size_t a, std::size_t b) {
    const Chord& ca = s.chord(a);
    const Chord& cb = s.chord(b);
    for (std::size_t r : ca.region)
        if (r == cb.region[0] || r == cb.region[1])
            return r;
    assert(false && "[C91 §2.2 tex 110]: the two chords bound a common region");
    return NONE;
}

std::size_t removal_weight(Submap s, std::size_t chord, const Polygon& curve) {
    const std::size_t merged = s.remove_chord(chord, curve);
    s.check_invariants(curve);
    return s.region_weight(merged);
}

void assert_contraction_weight(const Submap& s, std::size_t chord, const Polygon& curve,
                               std::size_t expected) {
    [[maybe_unused]] const std::size_t simulated = s.simulated_contraction_weight(chord, curve);
    [[maybe_unused]] const std::size_t actual = removal_weight(s, chord, curve);
    assert(actual == expected &&
           "[C91 §2.3 tex 121]: the weight of the node produced by contracting the edge");
    assert(simulated == actual &&
           "[C91 §2.3 tex 121-123]: the simulated contraction weight equals the weight of the "
           "region left after removing the chord");
}

Polygon test_polygon() {
    return Polygon({{0, 0, 0}, {1, 1, 1}, {2, 0.5, 2}, {3, 1.5, 3}});
}

constexpr ChordKey P4_V0{0, 0, LEFT, 0, RIGHT, false};
constexpr ChordKey P4_V2_TO_E0_LEFT{2, 0, LEFT, 2, RIGHT, false};
constexpr ChordKey P4_V2_TO_E0_RIGHT{2, 0, RIGHT, 1, RIGHT, false};
constexpr ChordKey P4_V2_NULL{2, 1, LEFT, 2, LEFT, true};
constexpr ChordKey P4_V1_TO_E2_RIGHT{1, 0, LEFT, 2, RIGHT, false};
constexpr ChordKey P4_V1_TO_E2_LEFT{1, 1, LEFT, 2, LEFT, false};
constexpr ChordKey P4_V1_NULL{1, 1, RIGHT, 0, RIGHT, true};
constexpr ChordKey P4_V3{3, 2, LEFT, 2, RIGHT, false};

Polygon c1_polygon() {
    return Polygon({{0, 0, 0}, {1, 2, 1}, {2, 4, 2}, {3, 1, 3}, {4, 3, 4}});
}

constexpr ChordKey C1_V0{0, 0, LEFT, 0, RIGHT, false};
constexpr ChordKey C1_V3_TO_E0{3, 0, LEFT, 3, RIGHT, false};
constexpr ChordKey C1_V2{2, 1, LEFT, 2, LEFT, false};
constexpr ChordKey C1_V4_TO_E2{4, 2, LEFT, 3, LEFT, false};
constexpr ChordKey C1_V2_NULL{2, 2, RIGHT, 1, RIGHT, true};

Polygon p5_polygon() {
    return Polygon({{0, 0, 0}, {1, 3, 1}, {2, 1, 2}, {3, 4, 3}, {4, 2, 4}});
}

Submap chain_submap() {
    return keep_chords(test_polygon(), {P4_V2_TO_E0_LEFT, P4_V1_TO_E2_LEFT});
}

Submap chordless_submap() {
    Submap s = test::visibility_submap(test_polygon(), [](const Chord&) { return false; });
    test::assert_geometric_submap(s, test_polygon());
    assert(s.num_chords() == 0 && s.num_nodes() == 1 && s.num_arcs() == 1 &&
           s.arc(0).edge_count == 6 &&
           "[C91 §2.2 tex 96, §2.4 tex 133]: removing every chord leaves one region whose "
           "single arc is the whole double boundary, 2 x 3 edges");
    return s;
}

void check_is_conformal() {
    {
        const Polygon curve = test_polygon();
        Submap v = build_full_visibility_map(curve);
        test::assert_geometric_submap(v, curve);
        std::size_t max_degree = 0;
        for (std::size_t r = 0; r < v.num_nodes(); ++r)
            max_degree = std::max(max_degree, v.node(r).degree());
        assert(max_degree == 3 && v.is_conformal() &&
               "[C91 §2.3 tex 114]: the degree of a node of a visibility tree is at most 4");
    }
    {
        Submap s = chain_submap();
        assert(s.is_conformal() && "[C91 §2.3 tex 114]: a 3-region chain is conformal");
    }
    {
        const Polygon curve = p5_polygon();
        Submap v = build_full_visibility_map(curve);
        assert(v.is_conformal() &&
               "[C91 §2.3 tex 114]: the degree of a node of a visibility tree is at most 4");
        std::size_t leaves = 0;
        for (std::size_t r = 0; r < v.num_nodes(); ++r)
            if (v.node(r).degree() == 1)
                ++leaves;
        assert(leaves == 5 && "[C91 §2.1 tex 84-86]: V(C) of this curve has five leaf regions: "
                              "the regions at v0 and v3 and the three empty regions");

        Submap s = test::visibility_submap(curve, [](const Chord& c) {
            return c.is_null_length || c.y_tag == 0 ||
                   test::chord_key(c) == ChordKey{3, 2, LEFT, 3, LEFT, false};
        });
        test::assert_geometric_submap(s, curve);
        assert(s.num_chords() == 5 && s.num_nodes() == 6 &&
               "[C91 §2.2 tex 110]: removing every chord not incident upon a leaf contracts the "
               "inner nodes into one");
        std::size_t hub = NONE;
        for (std::size_t r = 0; r < s.num_nodes(); ++r)
            if (s.node(r).degree() > 1)
                hub = r;
        assert(hub != NONE && s.node(hub).degree() == 5 && !s.is_conformal() &&
               "[C91 §2.3 tex 114]: contracting edges of a visibility tree can raise a node's "
               "degree above 4, so this submap is not conformal");
    }
}

void check_is_semigranular() {
    Submap s = chain_submap();
    const std::size_t from_v2 = required_chord(s, P4_V2_TO_E0_LEFT);
    const std::size_t from_v1 = required_chord(s, P4_V1_TO_E2_LEFT);
    const std::size_t middle = shared_region(s, from_v2, from_v1);
    const std::size_t outer = other_region(s, from_v2, middle);
    const std::size_t pocket = other_region(s, from_v1, middle);

    assert(s.node(outer).degree() == 1 && s.node(middle).degree() == 2 &&
           s.node(pocket).degree() == 1 && "[C91 §2.2 tex 110]: the tree is a path of 3 nodes");
    assert(s.region_weight(outer) == 3 &&
           "[C91 §2.2 tex 106]: the arc from v2 down e1 and e0 (right side) around v0 up to e0 "
           "(left side) at y = 0.5 has three edges");
    assert(s.region_weight(middle) == 2 &&
           "[C91 §2.2 tex 106]: the middle region's arcs are e0 (1 edge) and e2, v3, e2 (2 "
           "edges)");
    assert(s.region_weight(pocket) == 2 &&
           "[C91 §2.2 tex 106]: the pocket's arc runs from v1 down e1 to v2 and up e2: 2 edges");

    assert(s.is_semigranular(3) && s.is_semigranular(4) && s.is_semigranular(6) &&
           "[C91 §2.3 tex 120]: every node weight is at most gamma");
    assert(!s.is_semigranular(2) && !s.is_semigranular(1) &&
           "[C91 §2.3 tex 120]: the outer region has weight 3 > gamma");

    Submap chordless = chordless_submap();
    assert(chordless.region_weight(0) == 6 && chordless.is_semigranular(6) &&
           !chordless.is_semigranular(5) &&
           "[C91 §2.2 tex 106]: the single region's arc has all 6 edges of the double boundary");
}

void check_simulated_contraction_weight() {
    const Polygon curve = test_polygon();
    {
        Submap s = chain_submap();
        assert_contraction_weight(s, required_chord(s, P4_V1_TO_E2_LEFT), curve, 4);
        assert_contraction_weight(s, required_chord(s, P4_V2_TO_E0_LEFT), curve, 5);
    }
    {
        Submap s = keep_chords(curve, {P4_V2_TO_E0_LEFT});
        assert_contraction_weight(s, 0, curve, 6);
    }
    {
        Submap v = build_full_visibility_map(curve);
        assert_contraction_weight(v, required_chord(v, P4_V1_TO_E2_LEFT), curve, 1);
        assert_contraction_weight(v, required_chord(v, P4_V0), curve, 2);
        assert_contraction_weight(v, required_chord(v, P4_V2_NULL), curve, 2);
        assert_contraction_weight(v, required_chord(v, P4_V1_NULL), curve, 2);
        assert_contraction_weight(v, required_chord(v, P4_V3), curve, 2);
        assert_contraction_weight(v, required_chord(v, P4_V2_TO_E0_RIGHT), curve, 1);
        assert_contraction_weight(v, required_chord(v, P4_V1_TO_E2_RIGHT), curve, 1);
        assert_contraction_weight(v, required_chord(v, P4_V2_TO_E0_LEFT), curve, 1);
    }
}

void check_is_granular() {
    const Polygon curve = test_polygon();
    {
        Submap s = chain_submap();
        assert(
            s.is_granular(3, curve) &&
            "[C91 §2.3 tex 120-121]: weights at most 3 and both contractions (4 and 5) exceed 3");
        assert(!s.is_granular(4, curve) &&
               "[C91 §2.3 tex 121]: contracting the chord from v1 gives weight 4, not above 4");
        assert(!s.is_granular(5, curve) && !s.is_granular(6, curve) &&
               "[C91 §2.3 tex 121]: some contraction has weight at most gamma");
        assert(!s.is_granular(2, curve) &&
               "[C91 §2.3 tex 120]: condition (i) fails, the outer region has weight 3");
    }
    {
        Submap s = keep_chords(curve, {P4_V2_TO_E0_LEFT});
        assert(s.is_semigranular(4) && s.is_granular(4, curve) &&
               "[C91 §2.3 tex 120-121]: weights 3 and 4, contracting the last chord gives 6");
        assert(s.is_semigranular(6) && !s.is_granular(6, curve) &&
               "[C91 §2.3 tex 121]: contracting the last chord gives weight 6, not above 6");
        assert(!s.is_granular(3, curve) &&
               "[C91 §2.3 tex 120]: the region with the 4-edge arc exceeds gamma = 3");
    }
    {
        Submap s = chordless_submap();
        assert(s.is_granular(6, curve) && s.is_granular(8, curve) &&
               "[C91 §2.3 tex 123]: with no exit chord, condition (i) alone makes it granular");
        assert(!s.is_granular(5, curve) && "[C91 §2.3 tex 120]: the weight 6 exceeds gamma = 5");
    }
    {
        const Polygon c1 = c1_polygon();
        Submap s = keep_chords(c1, {C1_V0, C1_V3_TO_E0, C1_V2, C1_V4_TO_E2, C1_V2_NULL});
        const std::size_t inner = required_chord(s, C1_V3_TO_E0);
        assert(s.node(s.chord(inner).region[0]).degree() == 3 &&
               s.node(s.chord(inner).region[1]).degree() == 3 &&
               "[C91 §2.2 tex 110]: the chord from v3 joins the two degree-3 nodes");
        for (std::size_t r = 0; r < s.num_nodes(); ++r)
            assert(s.region_weight(r) <= 2 && "[C91 §2.2 tex 106]: every region has weight <= 2");
        assert_contraction_weight(s, inner, c1, 2);
        assert_contraction_weight(s, required_chord(s, C1_V0), c1, 3);
        assert_contraction_weight(s, required_chord(s, C1_V2), c1, 3);
        assert_contraction_weight(s, required_chord(s, C1_V4_TO_E2), c1, 3);
        assert_contraction_weight(s, required_chord(s, C1_V2_NULL), c1, 3);
        assert(s.is_granular(2, c1) &&
               "[C91 §2.3 tex 121]: condition (ii) concerns only edges incident upon a node of "
               "degree less than 3, so the weight-2 contraction between the degree-3 nodes "
               "does not count");
        assert(!s.is_granular(3, c1) &&
               "[C91 §2.3 tex 121]: the contractions at the leaves give weight 3, not above 3");
    }
}

void check_tree_decomposition() {
    {
        Submap s = chain_submap();
        s.build_tree_decomposition();
        test::assert_tree_decomposition(s);
        const TreeDecomposition& td = s.tree_decomposition();
        assert(td.size() == 5 && td.node(td.root()).is_internal() &&
               "[C91 §2.3 tex 114]: 2 chords and 3 regions");
    }
    {
        const Polygon curve = c1_polygon();
        Submap v = build_full_visibility_map(curve);
        test::assert_geometric_submap(v, curve);
        assert(v.num_chords() == 10 && "[C91 §2.1 tex 70]: V(C1) has 10 chords");
        v.build_tree_decomposition();
        test::assert_tree_decomposition(v);
    }
    {
        const Polygon c1 = c1_polygon();
        Submap s = keep_chords(c1, {C1_V0, C1_V3_TO_E0, C1_V2, C1_V4_TO_E2, C1_V2_NULL});
        s.build_tree_decomposition();
        test::assert_tree_decomposition(s);
    }
}

void check_td_single_region() {
    Submap s = chordless_submap();
    s.build_tree_decomposition();
    const auto& td = s.tree_decomposition();

    assert(td.size() == 1 && td.root() == 0 && td.node(0).is_leaf() && td.node(0).region_idx == 0 &&
           "[C91 §2.3 tex 114]: a chordless submap decomposes into its single region");
}

void check_tree(std::size_t count, std::size_t shape) {
    Submap map;
    for (std::size_t i = 0; i < count; ++i) {
        map.add_node();
        Arc arc;
        arc.region_node = i;
        arc.edge_count = 1;
        map.add_arc(arc);
    }
    std::vector<std::size_t> available{0};
    chazelle::test::DeterministicRandomGenerator random(47);
    for (std::size_t i = 1; i < count; ++i) {
        const std::size_t candidate = random.next() % available.size();
        const std::size_t parent = shape == 0   ? i - 1
                                   : shape == 1 ? (i - 1) / 3
                                                : available[candidate];
        Chord chord;
        chord.y_tag = i;
        chord.region[0] = i % 2 == 0 ? parent : i;
        chord.region[1] = i % 2 == 0 ? i : parent;
        chord.left_adj = {{chord.region[0]}, 1};
        chord.right_adj = {{chord.region[1]}, 1};
        map.add_chord(chord);
        if (shape == 2) {
            if (map.node(parent).degree() == 4) {
                available[candidate] = available.back();
                available.pop_back();
            }
            available.push_back(i);
        }
    }
    map.build_tree_decomposition();
    assert(map.tree_decomposition().size() == 2 * count - 1 &&
           "[C91 §2.3 tex 114]: the internal nodes and leaves of the tree decomposition are in "
           "bijection with the count - 1 exit chords and the count regions");
    test::assert_tree_decomposition(map);
}

}

int main(int argc, char** argv) {
    std::vector<chazelle::test::TestCase> cases{
        {"is-conformal", check_is_conformal},
        {"is-semigranular", check_is_semigranular},
        {"simulated-contraction-weight", check_simulated_contraction_weight},
        {"is-granular", check_is_granular},
        {"tree-decomposition", check_tree_decomposition},
        {"td-single-region", check_td_single_region}};
    for (std::size_t count : {std::size_t{1}, std::size_t{2}, std::size_t{5}, std::size_t{31},
                              std::size_t{2049}, std::size_t{32769}})
        for (std::size_t shape = 0; shape < 3; ++shape)
            cases.push_back({"tree-" + std::to_string(count) + "-" + std::to_string(shape),
                             [=] { check_tree(count, shape); }});
    return chazelle::test::run_cases(argc, argv, cases);
}
