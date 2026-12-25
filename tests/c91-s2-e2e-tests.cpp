#include "merge/oracle.h"
#include "polygon/perturbation.h"
#include "polygon/polygon.h"
#include "submap/submap.h"
#include "support/cases.h"
#include "support/map_checks.h"
#include "support/pipeline_fixtures.h"
#include "support/random.h"
#include "visibility/naive_visibility.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <tuple>
#include <utility>
#include <vector>

using namespace chazelle;
using Rng = chazelle::test::DeterministicRandomGenerator;

namespace {

std::size_t pick(Rng& rng, std::size_t lo, std::size_t hi) {
    assert(lo <= hi && "fixture: the range to draw from is nonempty");
    return lo + static_cast<std::size_t>(rng.next() % (hi - lo + 1));
}

bool coin(Rng& rng, unsigned percent) {
    return rng.next() % 100 < percent;
}

template <class T> void shuffle(std::vector<T>& v, Rng& rng) {
    for (std::size_t i = v.size(); i > 1; --i)
        std::swap(v[i - 1], v[static_cast<std::size_t>(rng.next() % i)]);
}

double quantize(double v) {
    return std::round(v * 1024.0) / 1024.0;
}

enum class CurveShape : std::uint8_t { x_monotone, y_monotone, rotated, star };

Polygon random_curve(Rng& rng, std::size_t n, CurveShape shape, bool dup_ys) {
    assert(n >= 4 && "fixture: random curves have at least four vertices");
    std::vector<Point> pts;
    pts.reserve(n);
    double x = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        Point p{0, 0, i};
        if (shape == CurveShape::star) {
            const double t =
                3.6 * (static_cast<double>(i) + rng.uniform(0.1, 0.9)) / static_cast<double>(n);
            const double k = std::floor(t);
            const double f = t - k;
            double dx = 0.0;
            double dy = 0.0;
            switch (static_cast<int>(k)) {
            case 0:
                dx = 1.0;
                dy = -1.0 + 2.0 * f;
                break;
            case 1:
                dx = 1.0 - 2.0 * f;
                dy = 1.0;
                break;
            case 2:
                dx = -1.0;
                dy = 1.0 - 2.0 * f;
                break;
            default:
                dx = -1.0 + 2.0 * f;
                dy = -1.0;
                break;
            }
            const double r =
                dup_ys ? 1.0 + static_cast<double>(rng.next() % 8) : rng.uniform(1.0, 40.0);
            p.x = quantize(r * dx);
            p.y = quantize(r * dy);
        } else {
            x = quantize(x + rng.uniform(0.5, 2.0));
            const double y =
                dup_ys ? static_cast<double>(rng.next() % 8) : quantize(rng.uniform(0.0, 40.0));
            if (shape == CurveShape::x_monotone) {
                p.x = x;
                p.y = y;
            } else if (shape == CurveShape::y_monotone) {
                p.x = y;
                p.y = x;
            } else {
                p.x = x + y;
                p.y = y - x;
            }
        }
        pts.push_back(p);
    }
    Polygon curve(std::move(pts));
    assert(simple_open_curve(curve) && "[C91 §2.1 tex 70]: the curve is a simple polygonal curve");
    return curve;
}

Polygon random_curve(Rng& rng, std::size_t lo, std::size_t hi) {
    const std::size_t n = pick(rng, lo, hi);
    const auto shape = static_cast<CurveShape>(rng.next() % 4);
    const bool dup_ys = coin(rng, 25);
    return random_curve(rng, n, shape, dup_ys);
}

Submap random_submap(const Polygon& curve, Rng& rng, unsigned keep_percent) {
    Submap s =
        test::visibility_submap(curve, [&](const Chord&) { return coin(rng, keep_percent); });
    test::assert_geometric_submap(s, curve);
    return s;
}

bool removal_keeps_conformal(const Submap& s, std::size_t ci) {
    const Chord& c = s.chord(ci);
    return s.node(c.region[0]).degree() + s.node(c.region[1]).degree() - 2 <= 4;
}

void remove_keeping_conformal(Submap& s, const Polygon& curve, Rng& rng, unsigned remove_percent) {
    std::vector<std::size_t> order;
    for (std::size_t ci = 0; ci < s.num_chords(); ++ci)
        if (!s.chord(ci).dead)
            order.push_back(ci);
    shuffle(order, rng);
    for (std::size_t ci : order)
        if (!s.chord(ci).dead && coin(rng, remove_percent) && removal_keeps_conformal(s, ci)) {
            s.remove_chord(ci, curve);
            assert(s.is_conformal() &&
                   "[C91 §2.3 tex 114]: the contracted node has degree deg(A) + deg(B) - 2 <= 4");
        }
}

Submap random_conformal_submap(const Polygon& curve, Rng& rng, unsigned remove_percent) {
    Submap s = build_full_visibility_map(curve);
    s.compact();
    assert(s.is_conformal() &&
           "[C91 §2.3 tex 114]: no node of a visibility tree has degree above 4");
    remove_keeping_conformal(s, curve, rng, remove_percent);
    s.compact();
    test::assert_geometric_submap(s, curve);
    return s;
}

using test::ChordKey;
using ArcKey =
    std::tuple<std::size_t, int, std::size_t, int, std::size_t, std::size_t, std::size_t>;
using RegionKey = std::pair<std::vector<ArcKey>, std::vector<ChordKey>>;

std::vector<RegionKey> submap_signature(const Submap& s, const Polygon& curve) {
    std::vector<RegionKey> regions;
    for (std::size_t r = 0; r < s.num_nodes(); ++r) {
        if (s.node(r).dead)
            continue;
        RegionKey key;
        for (std::size_t ai = 0; ai < s.num_arcs(); ++ai) {
            const Arc& a = s.arc(ai);
            if (a.dead || a.region_node != r)
                continue;
            key.first.emplace_back(a.first_edge, static_cast<int>(a.first_side), a.last_edge,
                                   static_cast<int>(a.last_side), a.edge_count,
                                   s.arc_start_symbolic_y(ai, curve).tag,
                                   s.arc_end_symbolic_y(ai, curve).tag);
        }
        for (std::size_t ci : s.node(r).incident_chords)
            if (!s.chord(ci).dead)
                key.second.push_back(test::chord_key(s.chord(ci)));
        std::sort(key.first.begin(), key.first.end());
        std::sort(key.second.begin(), key.second.end());
        regions.push_back(std::move(key));
    }
    std::sort(regions.begin(), regions.end());
    return regions;
}

void assert_matches_reference(const Submap& s, const Polygon& curve) {
    const std::vector<ChordKey> keys = test::live_chord_keys(s);
    const Submap reference = test::visibility_submap(curve, [&](const Chord& c) {
        return std::binary_search(keys.begin(), keys.end(), test::chord_key(c));
    });
    assert(test::live_chord_keys(reference) == keys &&
           "[C91 §2.2 tex 96]: a submap is V(C) with a subset of its chords removed");
    assert(submap_signature(s, curve) == submap_signature(reference, curve) &&
           "[C91 §2.2 tex 110]: removing chords contracts visibility-tree edges, so the submap "
           "depends only on the surviving chords and not on the removal order");
}

using test::brute_region_weight;

void assert_weights(const Submap& s, const Polygon& curve) {
    for (std::size_t r = 0; r < s.num_nodes(); ++r)
        if (!s.node(r).dead)
            assert(s.region_weight(r) == brute_region_weight(s, curve, r) &&
                   "[C91 §2.2 tex 106]: the weight of a region is the maximum number of nonnull "
                   "length edges in any of its arcs, 0 if the region is empty");
}

bool brute_is_conformal(const Submap& s) {
    for (std::size_t i = 0; i < s.num_nodes(); ++i)
        if (!s.node(i).dead && s.node(i).degree() > 4)
            return false;
    return true;
}

bool brute_is_semigranular(const Submap& s, const Polygon& curve, std::size_t granularity) {
    for (std::size_t i = 0; i < s.num_nodes(); ++i)
        if (!s.node(i).dead && brute_region_weight(s, curve, i) > granularity)
            return false;
    return true;
}

bool brute_condition_ii(const Submap& s, const Polygon& curve, std::size_t granularity) {
    for (std::size_t ci = 0; ci < s.num_chords(); ++ci) {
        if (s.chord(ci).dead)
            continue;
        const Chord& c = s.chord(ci);
        if (s.node(c.region[0]).degree() >= 3 && s.node(c.region[1]).degree() >= 3)
            continue;
        Submap copy = s;
        const std::size_t survivor = copy.remove_chord(ci, curve);
        if (brute_region_weight(copy, curve, survivor) <= granularity)
            return false;
    }
    return true;
}

void assert_simulated_contraction(const Submap& s, const Polygon& curve, std::size_t ci) {
    const std::size_t simulated = s.simulated_contraction_weight(ci, curve);
    Submap copy = s;
    const std::size_t survivor = copy.remove_chord(ci, curve);
    assert(simulated == brute_region_weight(copy, curve, survivor) &&
           "[C91 §2.3 tex 120-123]: the simulated contraction weight is the weight of the merged "
           "node after removing the chord");
}

using test::assert_double_identify_exhaustive;
using test::assert_tree_decomposition;

void check_sos_properties(Rng& rng, int iters) {
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 4, 30);
        const std::size_t n = curve.num_vertices();
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = i + 1; j < n; ++j) {
                const SymbolicY yi = symbolic_y_of(curve.vertex(i));
                const SymbolicY yj = symbolic_y_of(curve.vertex(j));
                assert(
                    !symbolic_y_equal(yi, yj) &&
                    symbolic_y_less(yi, yj) != symbolic_y_less(yj, yi) &&
                    "[C91 §2.1 tex 70]: after perturbation no two vertices share a y-coordinate");
            }
        std::vector<SymbolicY> sorted(n);
        for (std::size_t i = 0; i < n; ++i)
            sorted[i] = symbolic_y_of(curve.vertex(i));
        std::sort(sorted.begin(), sorted.end(), symbolic_y_less);
        for (std::size_t i = 0; i + 1 < n; ++i)
            assert(symbolic_y_less(sorted[i], sorted[i + 1]) &&
                   "[C91 §2.1 tex 70]: the perturbed heights are totally ordered");
        assert(!curve.is_y_extremum(0) && !curve.is_y_extremum(n - 1) &&
               "[C91 §2.1 tex 72]: the endpoints of C are not y-extrema; each gets one pair of "
               "companion vertices");
    }
}

void check_submap_invariants(Rng& rng, int iters) {
    std::size_t non_conformal = 0;
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 4, 24);
        const Submap s = random_submap(curve, rng, static_cast<unsigned>(pick(rng, 0, 100)));
        s.assert_tree_property();
        assert_weights(s, curve);
        assert(s.is_conformal() == brute_is_conformal(s) &&
               "[C91 §2.3 tex 114]: conformal means every node of the tree has degree at most 4");
        non_conformal += !s.is_conformal();
        for (std::size_t g = 0; g <= 2 * curve.num_vertices(); ++g)
            assert(s.is_semigranular(g) == brute_is_semigranular(s, curve, g) &&
                   "[C91 §2.3 tex 120 (i)]: gamma-semigranular means every region weighs at most "
                   "gamma");
    }
    assert(non_conformal > 0 && "coverage: some random submaps of V(C) are not conformal");
}

void check_remove_chord(Rng& rng, int iters) {
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 4, 12);
        Submap s = random_submap(curve, rng, static_cast<unsigned>(pick(rng, 30, 100)));

        std::vector<std::size_t> order;
        for (std::size_t i = 0; i < s.num_chords(); ++i)
            order.push_back(i);
        shuffle(order, rng);

        for (std::size_t ci : order) {
            const std::size_t pre_nodes = s.num_live_nodes();
            const std::size_t pre_chords = s.num_live_chords();
            s.remove_chord(ci, curve);
            s.assert_tree_property();
            assert(s.num_live_nodes() == pre_nodes - 1 && s.num_live_chords() == pre_chords - 1 &&
                   "[C91 §2.2 tex 110]: removing a chord contracts one edge of the tree");
            assert_weights(s, curve);
            assert_matches_reference(s, curve);
        }

        assert(s.num_live_nodes() == 1 && s.num_live_chords() == 0 && s.num_live_arcs() == 1 &&
               "[C91 §2.4 tex 142]: with no chord left, the double boundary is one closed arc");
        s.normalize(curve);
        assert(s.num_nodes() == 1 && s.num_chords() == 0 &&
               "[C91 §2.4 tex 142]: the normal form stores only the remaining region");
        test::assert_geometric_submap(s, curve);
        assert(s.is_normal_form(curve) &&
               "[C91 §2.4 tex 133-139]: normalize puts the submap in normal form");
        assert_weights(s, curve);
        assert(s.tree_decomposition().size() == 1 &&
               "[C91 §2.3 tex 114]: the tree decomposition of a one-region submap is one leaf");
    }
}

void check_single_chord_submaps(Rng& rng, int iters) {
    std::size_t shared_arc[2] = {0, 0};
    std::size_t null_side[2] = {0, 0};
    std::size_t mid_edge_end = 0;
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 4, 10);
        const std::vector<ChordKey> all = test::live_chord_keys(build_full_visibility_map(curve));
        for (const ChordKey& key : all) {
            Submap s = test::visibility_submap(
                curve, [&](const Chord& c) { return test::chord_key(c) == key; });
            test::assert_geometric_submap(s, curve);
            assert(s.num_live_chords() == 1 && s.num_live_nodes() == 2 &&
                   "[C91 §2.2 tex 110]: one chord splits the tree into two nodes");
            const Chord c = s.chord(0);
            assert_weights(s, curve);
            assert(s.is_conformal() &&
                   "[C91 §2.3 tex 114]: two nodes of degree 1 form a conformal tree");

            if (c.is_null_length) {
                ++null_side[c.left_side == LEFT ? 0 : 1];
                const std::size_t empty = s.region_weight(c.region[0]) == 0 ? 0 : 1;
                assert(s.region_weight(c.region[empty]) == 0 &&
                       s.region_weight(c.region[1 - empty]) > 0 &&
                       "[C91 §2.2 tex 106]: the region cut off by a null-length chord is empty and "
                       "weighs 0");
            }
            if (!c.is_null_length && c.left_side == c.right_side) {
                ++shared_arc[c.left_side == LEFT ? 0 : 1];
                assert(s.start_arc == s.end_arc &&
                       "[C91 §2.4 tex 142]: a chord with both ends on one side leaves both "
                       "endpoints of C on the same double-backing arc");
            }
            for (int k = 0; k < 2; ++k) {
                const std::size_t e = k == 0 ? c.left_edge : c.right_edge;
                const SymbolicY lo = symbolic_y_of(curve.vertex(curve.edge(e).start_idx));
                const SymbolicY hi = symbolic_y_of(curve.vertex(curve.edge(e).end_idx));
                if (!symbolic_y_equal(c.symbolic_y(), lo) && !symbolic_y_equal(c.symbolic_y(), hi))
                    ++mid_edge_end;
            }

            assert_simulated_contraction(s, curve, 0);
            assert_double_identify_exhaustive(s, curve);

            s.remove_chord(0, curve);
            s.assert_tree_property();
            assert(s.num_live_nodes() == 1 && s.num_live_chords() == 0 && s.num_live_arcs() == 1 &&
                   "[C91 §2.4 tex 142]: removing the last chord closes the double boundary into "
                   "one arc");
            assert_weights(s, curve);
            s.compact();
            assert(s.num_arcs() == 1 &&
                   "[C91 §2.4 tex 142]: the compacted representation stores only the closed arc");
            test::assert_geometric_submap(s, curve);
            assert_matches_reference(s, curve);
        }
    }
    assert(shared_arc[0] > 0 && shared_arc[1] > 0 && null_side[0] > 0 && null_side[1] > 0 &&
           mid_edge_end > 0 &&
           "coverage: shared double-backing arcs and null chords on both sides, and chord ends in "
           "the middle of an edge");
}

void check_simulated_contraction_weight(Rng& rng, int iters) {
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 4, 20);
        const Submap s = random_submap(curve, rng, static_cast<unsigned>(pick(rng, 20, 100)));
        for (std::size_t ci = 0; ci < s.num_chords(); ++ci)
            assert_simulated_contraction(s, curve, ci);
    }
}

void check_double_identify(Rng& rng, int iters) {
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 4, 16);
        const Submap s = random_submap(curve, rng, static_cast<unsigned>(pick(rng, 0, 100)));
        assert_double_identify_exhaustive(s, curve);
    }
}

void check_compact(Rng& rng, int iters) {
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 4, 20);
        Submap s = random_submap(curve, rng, static_cast<unsigned>(pick(rng, 30, 100)));

        std::vector<std::size_t> removable;
        for (std::size_t ci = 0; ci < s.num_chords(); ++ci)
            removable.push_back(ci);
        shuffle(removable, rng);
        removable.resize(pick(rng, 0, removable.size()));
        for (std::size_t ci : removable)
            s.remove_chord(ci, curve);

        const std::size_t live_nodes = s.num_live_nodes();
        const std::size_t live_chords = s.num_live_chords();
        const std::size_t live_arcs = s.num_live_arcs();
        const std::vector<RegionKey> before = submap_signature(s, curve);

        s.compact();

        assert(s.num_nodes() == live_nodes && s.num_chords() == live_chords &&
               s.num_arcs() == live_arcs && "compact drops exactly the dead entries");
        for (std::size_t i = 0; i < s.num_nodes(); ++i)
            assert(!s.node(i).dead &&
                   "[C91 §2.4 tex 142]: the compacted representation stores only live regions");
        for (std::size_t i = 0; i < s.num_chords(); ++i)
            assert(!s.chord(i).dead &&
                   "[C91 §2.4 tex 142]: the compacted representation stores only live chords");
        for (std::size_t i = 0; i < s.num_arcs(); ++i)
            assert(!s.arc(i).dead && s.arc(i).region_node < s.num_nodes() &&
                   "[C91 §2.4(ii) tex 137]: every stored arc points to a stored region");
        assert(submap_signature(s, curve) == before && "compact preserves the submap");
        test::assert_geometric_submap(s, curve);
        assert_weights(s, curve);
        assert_matches_reference(s, curve);
    }
}

void check_tree_decomposition(Rng& rng, int iters) {
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 4, 30);
        Submap s = random_conformal_submap(curve, rng, static_cast<unsigned>(pick(rng, 0, 100)));
        s.build_tree_decomposition();
        assert_tree_decomposition(s);
    }
}

void check_granularity(Rng& rng, int iters) {
    std::size_t granular_with_chords = 0;
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 4, 16);
        const Submap s =
            random_conformal_submap(curve, rng, static_cast<unsigned>(pick(rng, 0, 100)));
        for (std::size_t g = 0; g <= 2 * curve.num_vertices(); ++g) {
            const bool semi = s.is_semigranular(g);
            const bool gran = s.is_granular(g, curve);
            assert(semi == brute_is_semigranular(s, curve, g) &&
                   "[C91 §2.3 tex 120 (i)]: gamma-semigranular means every region weighs at most "
                   "gamma");
            assert(gran ==
                       (semi && (s.num_live_chords() == 0 || brute_condition_ii(s, curve, g))) &&
                   "[C91 §2.3 tex 120-123]: gamma-granular means (i) and (ii), or (i) with no "
                   "exit chord");
            granular_with_chords += gran && s.num_live_chords() > 0;
        }
    }
    assert(granular_with_chords > 0 && "coverage: granular submaps with exit chords");
}

void check_full_pipeline(Rng& rng, int iters) {
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 5, 24);
        Submap s = random_conformal_submap(curve, rng, static_cast<unsigned>(pick(rng, 0, 60)));
        s.assert_tree_property();

        remove_keeping_conformal(s, curve, rng, static_cast<unsigned>(pick(rng, 0, 60)));
        s.assert_tree_property();
        assert_matches_reference(s, curve);

        s.normalize(curve);
        test::assert_geometric_submap(s, curve);
        assert(s.is_normal_form(curve) &&
               "[C91 §2.4 tex 133-139]: normalize puts the submap in normal form");
        assert_weights(s, curve);
        assert_tree_decomposition(s);
        assert_double_identify_exhaustive(s, curve);

        std::size_t max_w = 0;
        for (std::size_t i = 0; i < s.num_nodes(); ++i)
            max_w = std::max(max_w, brute_region_weight(s, curve, i));
        assert(s.is_semigranular(max_w) && (max_w == 0 || !s.is_semigranular(max_w - 1)) &&
               "[C91 §2.3 tex 120 (i)]: the submap is gamma-semigranular exactly from its largest "
               "region weight on");
    }
}

void check_edge_cases() {
    {
        const Polygon p({{0, 0, 0}, {1, 1, 1}});
        assert(p.num_edges() == 1 && p.is_endpoint(0) && p.is_endpoint(1) &&
               "fixture: a one-edge curve whose vertices are both endpoints");
        Submap s = test::visibility_submap(p, [](const Chord&) { return false; });
        test::assert_geometric_submap(s, p);
        assert(s.num_nodes() == 1 && s.num_arcs() == 1 &&
               "[C91 §2.4 tex 142]: with no chord the double boundary is one closed arc");
        assert(s.region_weight(0) == 2 &&
               "[C91 §2.2 tex 106]: the one arc runs over edge 0 on both sides of the double "
               "boundary");
        assert_weights(s, p);
        assert(s.is_conformal() && s.is_semigranular(2) && !s.is_semigranular(1) &&
               s.is_granular(2, p) &&
               "[C91 §2.3 tex 120-123]: one region of weight 2 with no exit chord is 2-granular "
               "and not 1-semigranular");
        s.normalize(p);
        assert(s.tree_decomposition().size() == 1 &&
               "[C91 §2.3 tex 114]: the tree decomposition of a one-region submap is one leaf");
        assert_double_identify_exhaustive(s, p);
        assert(s.double_identify(0, symbolic_y_of(p.vertex(0)), p).count == 1 &&
               "[C91 §2.4 tex 144]: with no chord exactly one arc passes through a point");
    }
    {
        const Polygon p({{0, 0, 0}, {1, 5, 1}, {2, 2, 2}});
        assert(p.num_edges() == 2 && p.is_y_extremum(1) &&
               "fixture: a two-edge curve whose middle vertex is a local maximum");
        Submap s = test::visibility_submap(p, [](const Chord&) { return false; });
        test::assert_geometric_submap(s, p);
        assert(s.region_weight(0) == 4 &&
               "[C91 §2.2 tex 106]: the one arc runs over both edges on both sides of the double "
               "boundary");
        assert_weights(s, p);
        const Submap full = build_full_visibility_map(p);
        test::assert_geometric_submap(full, p);
        assert_weights(full, p);
        assert_double_identify_exhaustive(full, p);
    }
}

void check_stress(Rng& rng, int iters) {
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 10, 40);
        Submap s = build_full_visibility_map(curve);
        s.compact();
        test::assert_geometric_submap(s, curve);
        s.assert_tree_property();
        assert(s.is_conformal() &&
               "[C91 §2.3 tex 114]: no node of a visibility tree has degree above 4");

        std::vector<std::size_t> all_chords;
        for (std::size_t ci = 0; ci < s.num_chords(); ++ci)
            all_chords.push_back(ci);
        shuffle(all_chords, rng);

        const std::size_t checkpoint = all_chords.size() / 2;
        for (std::size_t k = 0; k < all_chords.size(); ++k) {
            assert_simulated_contraction(s, curve, all_chords[k]);
            s.remove_chord(all_chords[k], curve);
            s.assert_tree_property();
            if (k == checkpoint)
                assert_matches_reference(s, curve);
        }

        assert(s.num_live_nodes() == 1 && s.num_live_chords() == 0 &&
               "[C91 §2.2 tex 110]: removing every chord contracts the tree to one node");
        s.compact();
        test::assert_geometric_submap(s, curve);
        s.build_tree_decomposition();
        assert(s.tree_decomposition().size() == 1 &&
               "[C91 §2.3 tex 114]: the tree decomposition of a one-region submap is one leaf");
    }
}

void check_null_length_chord(Rng& rng, int iters) {
    std::size_t sides[2] = {0, 0};
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 5, 15);
        std::vector<ChordKey> nulls;
        for (const ChordKey& key : test::live_chord_keys(build_full_visibility_map(curve)))
            if (std::get<5>(key))
                nulls.push_back(key);
        if (nulls.empty())
            continue;
        const ChordKey target = nulls[pick(rng, 0, nulls.size() - 1)];
        const unsigned keep_percent = static_cast<unsigned>(pick(rng, 0, 50));
        Submap s = test::visibility_submap(curve, [&](const Chord& c) {
            return test::chord_key(c) == target || coin(rng, keep_percent);
        });
        test::assert_geometric_submap(s, curve);

        const std::size_t ci = test::find_chord(s, target);
        assert(ci != NONE && "fixture: the submap keeps the target null chord");
        const Chord c = s.chord(ci);
        assert(curve.is_y_extremum(c.y_tag) && c.left_side == c.right_side &&
               "[C91 §2.1 tex 72]: a null-length chord sits at a y-extremum, on the inside of the "
               "turn");
        ++sides[c.left_side == LEFT ? 0 : 1];

        s.assert_tree_property();
        const std::size_t empty = s.region_weight(c.region[0]) == 0 ? 0 : 1;
        assert(s.region_weight(c.region[empty]) == 0 && s.node(c.region[empty]).degree() == 1 &&
               "[C91 §2.2 tex 106]: the region cut off by a null-length chord is empty");
        assert(s.region_weight(c.region[1 - empty]) > 0 &&
               "[C91 §2.2 tex 106]: the region on the other side of a null chord has a nonnull "
               "edge");
        assert_weights(s, curve);
        assert(s.is_conformal() == brute_is_conformal(s) &&
               "[C91 §2.3 tex 114]: conformal means every node of the tree has degree at most 4");

        assert_simulated_contraction(s, curve, ci);
        const std::size_t pre_nodes = s.num_live_nodes();
        s.remove_chord(ci, curve);
        s.assert_tree_property();
        assert(s.num_live_nodes() == pre_nodes - 1 &&
               "[C91 §2.2 tex 110]: removing a chord contracts one edge of the tree");
        assert_weights(s, curve);
        s.compact();
        test::assert_geometric_submap(s, curve);
        assert_matches_reference(s, curve);
    }
    assert(sides[0] > 0 && sides[1] > 0 && "coverage: null-length chords on both sides");
}

void check_compact_idempotent(Rng& rng, int iters) {
    for (int iter = 0; iter < iters; ++iter) {
        const Polygon curve = random_curve(rng, 4, 15);
        Submap s = random_submap(curve, rng, static_cast<unsigned>(pick(rng, 30, 100)));
        for (std::size_t ci = 0; ci < s.num_chords(); ++ci)
            if (coin(rng, 50))
                s.remove_chord(ci, curve);

        s.compact();
        const std::size_t n1 = s.num_nodes();
        const std::size_t c1 = s.num_chords();
        const std::size_t a1 = s.num_arcs();
        const std::vector<RegionKey> sig = submap_signature(s, curve);
        test::assert_geometric_submap(s, curve);

        s.compact();
        assert(s.num_nodes() == n1 && s.num_chords() == c1 && s.num_arcs() == a1 &&
               submap_signature(s, curve) == sig && "compact is idempotent");
        test::assert_geometric_submap(s, curve);
    }
}

}

int main(int argc, char** argv) {
    return chazelle::test::run_cases(argc, argv,
                                     {{"edge-cases", check_edge_cases},
                                      {"sos-properties",
                                       [] {
                                           Rng rng(42);
                                           check_sos_properties(rng, 150);
                                       }},
                                      {"submap-invariants",
                                       [] {
                                           Rng rng(42);
                                           check_submap_invariants(rng, 100);
                                       }},
                                      {"remove-chord",
                                       [] {
                                           Rng rng(42);
                                           check_remove_chord(rng, 40);
                                       }},
                                      {"single-chord-submaps",
                                       [] {
                                           Rng rng(42);
                                           check_single_chord_submaps(rng, 20);
                                       }},
                                      {"simulated-contraction-weight",
                                       [] {
                                           Rng rng(42);
                                           check_simulated_contraction_weight(rng, 80);
                                       }},
                                      {"double-identify",
                                       [] {
                                           Rng rng(42);
                                           check_double_identify(rng, 80);
                                       }},
                                      {"compact",
                                       [] {
                                           Rng rng(42);
                                           check_compact(rng, 60);
                                       }},
                                      {"tree-decomposition",
                                       [] {
                                           Rng rng(42);
                                           check_tree_decomposition(rng, 60);
                                       }},
                                      {"granularity",
                                       [] {
                                           Rng rng(42);
                                           check_granularity(rng, 60);
                                       }},
                                      {"null-length-chord",
                                       [] {
                                           Rng rng(42);
                                           check_null_length_chord(rng, 60);
                                       }},
                                      {"compact-idempotent",
                                       [] {
                                           Rng rng(42);
                                           check_compact_idempotent(rng, 50);
                                       }},
                                      {"full-pipeline",
                                       [] {
                                           Rng rng(42);
                                           check_full_pipeline(rng, 50);
                                       }},
                                      {"stress", [] {
                                           Rng rng(42);
                                           check_stress(rng, 10);
                                       }}});
}
