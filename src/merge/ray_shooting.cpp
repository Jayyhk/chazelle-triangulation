#include "ray_shooting.h"
#include "../submap/boundary_geometry.h"
#include "../submap/chord_inventory.h"

#include <algorithm>
#include <array>

namespace chazelle {

namespace {

struct BoundaryPosition {
    std::size_t edge = NONE;
    SymbolicY y{};
};

bool edge_ascends(const Polygon& curve, std::size_t e) {
    const auto& ed = curve.edge(e);
    return symbolic_y_less(symbolic_y_of(curve.vertex(ed.start_idx)),
                           symbolic_y_of(curve.vertex(ed.end_idx)));
}

int compare_boundary_positions(const Polygon& curve, const BoundaryPosition& a,
                               const BoundaryPosition& b) {
    if (a.edge != b.edge)
        return a.edge < b.edge ? -1 : 1;
    if (symbolic_y_equal(a.y, b.y))
        return 0;
    bool asc = edge_ascends(curve, a.edge);
    bool less = asc ? symbolic_y_less(a.y, b.y) : symbolic_y_greater(a.y, b.y);
    return less ? -1 : 1;
}

struct BoundarySideInterval {
    Side side = LEFT;
    std::size_t lo_edge = NONE, hi_edge = NONE;
    BoundaryPosition lower_position, upper_position;
};

std::size_t decompose_arc_boundary(const Submap& submap, const Polygon& curve, std::size_t ai,
                                   BoundarySideInterval out[3]) {
    const Arc& a = submap.arc(ai);
    assert(submap.start_vertex != NONE && submap.end_vertex != NONE &&
           "[C91 §2.4(iii)]: C endpoints must be set");
    ArcSideRange ranges[3];
    std::size_t n = a.side_ranges(submap.start_vertex, submap.end_vertex, ranges);

    SymbolicY sy_start = submap.arc_start_symbolic_y(ai, curve);
    SymbolicY sy_end = submap.arc_end_symbolic_y(ai, curve);
    SymbolicY start_wrap_y = symbolic_y_of(curve.vertex(submap.start_vertex));
    SymbolicY end_wrap_y = symbolic_y_of(curve.vertex(submap.end_vertex));

    for (std::size_t i = 0; i < n; ++i) {
        BoundarySideInterval l;
        l.side = ranges[i].side;
        l.lo_edge = ranges[i].first_edge;
        l.hi_edge = ranges[i].last_edge;

        bool first_interval = (i == 0);
        bool last_interval = (i + 1 == n);
        if (l.side == LEFT) {
            l.lower_position = {l.lo_edge, first_interval ? sy_start : start_wrap_y};
            l.upper_position = {l.hi_edge, last_interval ? sy_end : end_wrap_y};
        } else {
            l.lower_position = {l.lo_edge, last_interval ? sy_end : start_wrap_y};
            l.upper_position = {l.hi_edge, first_interval ? sy_start : end_wrap_y};
        }
        out[i] = l;
    }
    return n;
}

bool arc_covers(const Submap& submap, std::size_t ai, std::size_t edge, Side side) {
    assert(submap.start_vertex != NONE && submap.end_vertex != NONE);
    return submap.arc(ai).covers(edge, side, submap.start_vertex, submap.end_vertex);
}

Side struck_side(const Polygon& curve, std::size_t e, Side dir) {
    Side minus_x = edge_ascends(curve, e) ? LEFT : RIGHT;
    return (dir == RIGHT) ? minus_x : (minus_x == LEFT ? RIGHT : LEFT);
}

struct NearestRayHit {
    bool hit = false;
    Exact x = 0.0;
    std::size_t edge = NONE;
    Side side = LEFT;
    bool wrapped = false;
    Exact signed_distance = 0.0;
    SourceOffset source_x_offset = SOURCE_OFFSET_NONE;

    void offer(const Polygon& curve, const SymbolicY& sy, Side dir, const Exact& candidate_x,
               std::size_t candidate_edge, Side candidate_side, const Exact& candidate_distance) {
        bool candidate_wraps =
            (candidate_distance < 0.0) ||
            (candidate_distance == 0.0 &&
             !perturbed_hit_forward(curve, sy, dir, source_x_offset, candidate_edge));
        bool better;
        if (!hit)
            better = true;
        else if (candidate_wraps != wrapped)
            better = !candidate_wraps;
        else if (candidate_distance != signed_distance)
            better = candidate_distance < signed_distance;
        else
            better =
                ray_contact_precedes(curve, sy, dir, candidate_edge, candidate_side, edge, side);
        if (better) {
            hit = true;
            x = candidate_x;
            edge = candidate_edge;
            side = candidate_side;
            wrapped = candidate_wraps;
            signed_distance = candidate_distance;
        }
    }
};

void scan_edge_range(const Polygon& curve, std::size_t lo, std::size_t hi, const Point& p,
                     const SymbolicY& sy, Side dir, NearestRayHit& best,
                     const BoundarySideInterval* clip = nullptr) {
    for (std::size_t e = lo; e <= hi; ++e) {
        Exact x;
        const BoundaryPosition contact{e, sy};
        if ((!clip || (compare_boundary_positions(curve, clip->lower_position, contact) <= 0 &&
                       compare_boundary_positions(curve, contact, clip->upper_position) <= 0)) &&
            edge_crossing_x(curve, e, sy, &x)) {
            Exact signed_distance = (dir == RIGHT) ? (x - p.x) : (p.x - x);
            best.offer(curve, sy, dir, x, e, struck_side(curve, e, dir), signed_distance);
        }
    }
}

void scan_region(const Submap& submap, const Polygon& curve, const std::vector<std::size_t>& arcs,
                 const Point& p, const SymbolicY& sy, Side dir, NearestRayHit& best) {
    for (std::size_t ai : arcs) {
        BoundarySideInterval ranges[3];
        std::size_t n = decompose_arc_boundary(submap, curve, ai, ranges);
        for (std::size_t i = 0; i < n; ++i)
            scan_edge_range(curve, ranges[i].lo_edge, ranges[i].hi_edge, p, sy, dir, best,
                            &ranges[i]);
    }
}

std::size_t chord_before_arc(const Submap& submap, const Polygon& curve, const Chord& c,
                             bool left_slot) {
    const Chord::AdjArcs& adj = left_slot ? c.left_adj : c.right_adj;
    if (adj.count == 1)
        return adj.arcs[0];
    assert(adj.count == 2);
    bool s0 = arc_starts_at_chord_slot(submap, curve, c, left_slot, adj.arcs[0]);
    assert(s0 != arc_starts_at_chord_slot(submap, curve, c, left_slot, adj.arcs[1]) &&
           "[C91 §2.2 tex 94/96, §2.4(ii)]: exactly one adj arc starts at a "
           "mid-edge chord endpoint");
    return s0 ? adj.arcs[1] : adj.arcs[0];
}
std::size_t chord_after_arc(const Submap& submap, const Polygon& curve, const Chord& c,
                            bool left_slot) {
    const Chord::AdjArcs& adj = left_slot ? c.left_adj : c.right_adj;
    if (adj.count == 1)
        return (adj.arcs[0] + 1) % submap.num_arcs();
    assert(adj.count == 2);
    bool s0 = arc_starts_at_chord_slot(submap, curve, c, left_slot, adj.arcs[0]);
    assert(s0 != arc_starts_at_chord_slot(submap, curve, c, left_slot, adj.arcs[1]) &&
           "[C91 §2.2 tex 94/96, §2.4(ii)]: exactly one adj arc starts at a "
           "mid-edge chord endpoint");
    return s0 ? adj.arcs[0] : adj.arcs[1];
}

}

RayShootingStructure::RayShootingStructure(const Submap& submap, const Polygon& curve,
                                           std::size_t granularity)
    : submap_(&submap), curve_(&curve), granularity_(granularity) {
#ifdef CHAZELLE_EXPENSIVE_ASSERTS
    submap.check_invariants(curve);
    assert(submap.is_granular(granularity, curve) &&
           "[C91 Lemma 3.6 tex 311]: S must be γ-granular");
#endif
    assert(submap.is_conformal() && "[C91 §3.4 tex 286]: S must be conformal");
    assert(submap.is_semigranular(granularity) &&
           "[C91 §3.4 tex 286]: S must be γ-granular - the naive "
           "region scans rely on O(γ) edges per region (tex 306)");

    build_faces();
    if (face_count_ > 1) {
        build_dual_graph_and_decomposition();
        build_vertical_line();
    }
}

void RayShootingStructure::build_faces() {
    const Submap& submap = *submap_;
    const Polygon& curve = *curve_;

    arcs_of_region_.assign(submap.num_nodes(), {});
    for (std::size_t ai = 0; ai < submap.num_arcs(); ++ai) {
        assert(!submap.arc(ai).dead && "[C91 §2.4]: normal form has no dead arcs");
        arcs_of_region_[submap.arc(ai).region_node].push_back(ai);
    }

    face_of_region_.assign(submap.num_nodes(), NONE);
    region_of_face_.clear();
    for (std::size_t r = 0; r < submap.num_nodes(); ++r) {
        if (submap.node(r).dead)
            continue;
        bool nonempty = false;
        for (std::size_t ai : arcs_of_region_[r]) {
            BoundarySideInterval ranges[3];
            std::size_t n = decompose_arc_boundary(submap, curve, ai, ranges);
            for (std::size_t i = 0; i < n && !nonempty; ++i)
                if (compare_boundary_positions(curve, ranges[i].lower_position,
                                               ranges[i].upper_position) != 0)
                    nonempty = true;
        }
        for (std::size_t ci : submap.node(r).incident_chords)
            if (!submap.chord(ci).dead && !submap.chord(ci).is_null_length)
                nonempty = true;
        if (nonempty) {
            face_of_region_[r] = region_of_face_.size();
            region_of_face_.push_back(r);
        }

        assert(arcs_of_region_[r].size() <= 4 &&
               "[C91 §2.3 tex 114]: conformal region has ≤ 4 arc-structures");
    }
    face_count_ = region_of_face_.size();
    assert(face_count_ >= 1 && "V(C) has at least one nonempty region");
}

void RayShootingStructure::build_dual_graph_and_decomposition() {
    const Submap& submap = *submap_;
    const Polygon& curve = *curve_;

    struct DualEdge {
        std::size_t fa, fb;
        bool dead = false;
    };
    std::vector<DualEdge> edges;

    struct Interval {
        BoundaryPosition lo, hi;
        std::size_t arc;
        std::size_t interval;
        std::size_t region;
    };
    std::vector<Interval> left_iv, right_iv;
    for (std::size_t ai = 0; ai < submap.num_arcs(); ++ai) {
        BoundarySideInterval ranges[3];
        std::size_t n = decompose_arc_boundary(submap, curve, ai, ranges);
        for (std::size_t i = 0; i < n; ++i) {
            if (compare_boundary_positions(curve, ranges[i].lower_position,
                                           ranges[i].upper_position) == 0)
                continue;
            Interval iv{ranges[i].lower_position, ranges[i].upper_position, ai, i,
                        submap.arc(ai).region_node};
            (ranges[i].side == LEFT ? left_iv : right_iv).push_back(iv);
        }
    }
    auto by_lo = [&](const Interval& a, const Interval& b) {
        int o = compare_boundary_positions(curve, a.lo, b.lo);
        if (o != 0)
            return o < 0;
        return compare_boundary_positions(curve, a.hi, b.hi) < 0;
    };
    std::sort(left_iv.begin(), left_iv.end(), by_lo);
    std::sort(right_iv.begin(), right_iv.end(), by_lo);

    auto retain = [&](const std::vector<Interval>& src, std::vector<BoundaryInterval>& dst) {
        dst.clear();
        dst.reserve(src.size());
        for (const Interval& iv : src)
            dst.push_back(BoundaryInterval{iv.lo.edge, iv.hi.edge, iv.lo.y, iv.hi.y, iv.region});
    };
    retain(left_iv, left_intervals_);
    retain(right_iv, right_intervals_);

    std::vector<std::array<std::vector<std::size_t>, 3>> interval_events(submap.num_arcs());
    {
        std::size_t i = 0, j = 0;
        while (i < left_iv.size() && j < right_iv.size()) {
            const Interval& a = left_iv[i];
            const Interval& b = right_iv[j];
            const BoundaryPosition& lo =
                (compare_boundary_positions(curve, a.lo, b.lo) >= 0) ? a.lo : b.lo;
            const BoundaryPosition& hi =
                (compare_boundary_positions(curve, a.hi, b.hi) <= 0) ? a.hi : b.hi;
            if (compare_boundary_positions(curve, lo, hi) < 0) {
                std::size_t fa = face_of_region_[a.region];
                std::size_t fb = face_of_region_[b.region];
                assert(fa != NONE && fb != NONE &&
                       "positive-length boundary implies nonempty regions");
                if (fa != fb) {
                    std::size_t id = edges.size();
                    edges.push_back({fa, fb, false});
                    interval_events[a.arc][a.interval].push_back(id);
                    interval_events[b.arc][b.interval].push_back(id);
                }
            }
            if (compare_boundary_positions(curve, a.hi, b.hi) <= 0)
                ++i;
            else
                ++j;
        }
    }

    std::vector<std::size_t> chord_edge(submap.num_chords(), NONE);
    for (std::size_t ci = 0; ci < submap.num_chords(); ++ci) {
        const Chord& c = submap.chord(ci);
        assert(!c.dead && "[C91 §2.4]: normal form has no dead chords");
        if (c.is_null_length)
            continue;
        std::size_t fa = face_of_region_[c.region[0]];
        std::size_t fb = face_of_region_[c.region[1]];
        assert(fa != NONE && fb != NONE && "a positive-length chord bounds two nonempty regions");
        assert(fa != fb && "[C91 §2.2]: a chord separates two regions");
        chord_edge[ci] = edges.size();
        edges.push_back({fa, fb, false});
    }

    std::vector<std::vector<std::size_t>> rot(face_count_);
    for (std::size_t f = 0; f < face_count_; ++f) {
        std::size_t r = region_of_face_[f];
        const auto& arcs = arcs_of_region_[r];
        assert(!arcs.empty() && "a face's region has boundary arcs");
        std::vector<std::size_t> sorted_arcs(arcs);
        std::sort(sorted_arcs.begin(), sorted_arcs.end());

        std::size_t start = sorted_arcs[0];
        std::size_t cur = start;
        std::size_t emitted = 0;
        do {
            ++emitted;
            assert(emitted <= 2 * arcs.size() + 2 && "region boundary cycle must close");

            {
                ArcSideRange ranges[3];
                std::size_t n =
                    submap.arc(cur).side_ranges(submap.start_vertex, submap.end_vertex, ranges);
                for (std::size_t li = 0; li < n; ++li) {
                    const auto& evs = interval_events[cur][li];
                    if (ranges[li].side == LEFT) {
                        for (std::size_t id : evs)
                            rot[f].push_back(id);
                    } else {
                        for (std::size_t k = evs.size(); k-- > 0;)
                            rot[f].push_back(evs[k]);
                    }
                }
            }

            std::size_t via_chord = NONE;
            bool via_left_slot = false;
            for (std::size_t ci : submap.node(r).incident_chords) {
                const Chord& c = submap.chord(ci);
                for (bool left_slot : {true, false}) {
                    if (chord_before_arc(submap, curve, c, left_slot) != cur)
                        continue;

                    assert(via_chord == NONE && "an arc ends at exactly one chord endpoint");
                    via_chord = ci;
                    via_left_slot = left_slot;
                }
            }

            assert(via_chord != NONE && "[C91 §2.2 tex 96]: every arc ends at a chord "
                                        "endpoint of its region");
            if (chord_edge[via_chord] != NONE)
                rot[f].push_back(chord_edge[via_chord]);
            std::size_t next =
                chord_after_arc(submap, curve, submap.chord(via_chord), !via_left_slot);
            assert(submap.arc(next).region_node == r &&
                   "[C91 §2.2 tex 96]: the boundary cycle stays in the "
                   "region");
            cur = next;
        } while (cur != start);
        assert(emitted == arcs.size() && "the boundary cycle visits every arc of the region once");
    }

    {
        std::vector<std::size_t> order(edges.size());
        for (std::size_t i = 0; i < order.size(); ++i)
            order[i] = i;
        auto key = [&](std::size_t e) {
            auto [x, y] = std::minmax(edges[e].fa, edges[e].fb);
            return std::pair<std::size_t, std::size_t>(x, y);
        };
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            return key(a) < key(b) || (key(a) == key(b) && a < b);
        });
        for (std::size_t i = 1; i < order.size(); ++i)
            if (key(order[i]) == key(order[i - 1]))
                edges[order[i]].dead = true;
    }
    std::vector<std::size_t> edge_map(edges.size(), NONE);
    std::vector<std::pair<std::size_t, std::size_t>> live_edges;
    for (std::size_t e = 0; e < edges.size(); ++e) {
        if (edges[e].dead)
            continue;
        edge_map[e] = live_edges.size();
        live_edges.emplace_back(edges[e].fa, edges[e].fb);
        dual_edges_.emplace_back(edges[e].fa, edges[e].fb);
    }
    std::vector<std::vector<std::size_t>> live_rot(face_count_);
    for (std::size_t f = 0; f < face_count_; ++f)
        for (std::size_t id : rot[f])
            if (edge_map[id] != NONE)
                live_rot[f].push_back(edge_map[id]);

    assert((face_count_ < 3 || live_edges.size() <= 3 * face_count_ - 6) &&
           "[C91 §3.4 tex 297]: |E(G)| ≤ 3μ - 6");

    EmbeddedPlanarGraph G(face_count_, live_edges, live_rot);

    {
        std::vector<bool> vis(face_count_, false);
        std::vector<std::size_t> q{0};
        vis[0] = true;
        for (std::size_t qi = 0; qi < q.size(); ++qi)
            for (std::size_t h : G.incident_halves(q[qi])) {
                std::size_t w = G.half_to(h);
                if (!vis[w]) {
                    vis[w] = true;
                    q.push_back(w);
                }
            }
        assert(q.size() == face_count_ && "[C91 §3.4 tex 295]: the dual graph G is connected");
    }

    separator_decomposition_ = build_separator_decomposition(G);

    subset_faces_.assign(separator_decomposition_.num_subsets, {});
    for (std::size_t f = 0; f < face_count_; ++f) {
        if (separator_decomposition_.subset[f] == NONE)
            separator_faces_.push_back(f);
        else
            subset_faces_[separator_decomposition_.subset[f]].push_back(f);
    }
}

void RayShootingStructure::build_vertical_line() {
    const Submap& submap = *submap_;
    const Polygon& curve = *curve_;

    std::vector<std::size_t> wrapped;
    for (std::size_t ci = 0; ci < submap.num_chords(); ++ci) {
        const Chord& c = submap.chord(ci);
        if (c.is_null_length)
            continue;
        if (chord_runs_through_infinity(curve, c))
            wrapped.push_back(ci);
    }

    if (wrapped.empty()) {
        std::size_t vt = curve.max_y_vertex();
        if (curve.is_endpoint(vt)) {
            region_at_infinity_ = (vt == 0) ? submap.arc(submap.start_arc).region_node
                                            : submap.arc(submap.end_arc).region_node;
        } else {
            assert(curve.is_y_extremum(vt) && "the interior global y-max is a local extremum");

            const Point& v = curve.vertex(vt);
            const bool prev_left = curve.previous_branch_left(vt);

            const Side outside_in = prev_left ? LEFT : RIGHT;
            auto ids = submap.double_identify(vt - 1, symbolic_y_of(v), curve);
            std::size_t found = NONE;
            for (std::size_t ai : ids)
                if (arc_covers(submap, ai, vt - 1, outside_in)) {
                    found = ai;
                    break;
                }
            assert(found != NONE && "an arc covers the outside face at the global maximum");
            region_at_infinity_ = submap.arc(found).region_node;
        }
        assert(face_of_region_[region_at_infinity_] != NONE && "the polar region is nonempty");
        return;
    }

    struct Cross {
        std::size_t chord, below, above;
    };
    std::vector<Cross> candidate_x;
    std::vector<std::size_t> at_region(submap_->num_nodes(), 0);
    for (std::size_t ci : wrapped) {
        Cross c{ci, NONE, NONE};
        submap.chord_regions_below_above(ci, curve, &c.below, &c.above);
        candidate_x.push_back(c);
        ++at_region[c.below];
        ++at_region[c.above];
        assert(at_region[c.below] <= 2 && at_region[c.above] <= 2 &&
               "[C91 §3.4 tex 306]: the cut regions lie on a path");
    }

    std::vector<std::size_t> next_by_below(submap_->num_nodes(), NONE);
    for (std::size_t k = 0; k < candidate_x.size(); ++k) {
        assert(next_by_below[candidate_x[k].below] == NONE);
        next_by_below[candidate_x[k].below] = k;
    }
    std::size_t first = NONE;
    for (std::size_t k = 0; k < candidate_x.size(); ++k)
        if (at_region[candidate_x[k].below] == 1) {
            assert(first == NONE && "exactly one south-cap crossing exists");
            first = k;
        }
    assert(first != NONE);
    std::size_t curk = first;
    while (true) {
        const Cross& c = candidate_x[curk];
        LineCrossing lc;
        lc.chord = c.chord;
        lc.y = submap.chord(c.chord).symbolic_y();
        lc.region_below = c.below;
        lc.region_above = c.above;
        if (!vertical_line_crossings_.empty()) {
            assert(vertical_line_crossings_.back().region_above == c.below &&
                   "[C91 §3.4 tex 306]: consecutive segments share their "
                   "crossing chord's region");
            assert(symbolic_y_less(vertical_line_crossings_.back().y, lc.y) &&
                   "[C91 §3.4 tex 306]: sorting the intersections comes "
                   "for free");
        }
        vertical_line_crossings_.push_back(lc);
        std::size_t nk = next_by_below[c.above];
        if (nk == NONE)
            break;
        curk = nk;
    }
    assert(vertical_line_crossings_.size() == candidate_x.size() &&
           "every crossing lies on the single bottom-to-top path");
}

void RayShootingStructure::intervals_at_boundary(std::size_t edge, Side side, const SymbolicY& y,
                                                 std::vector<std::size_t>& out) const {
    const Polygon& curve = *curve_;
    const auto& list = (side == LEFT) ? left_intervals_ : right_intervals_;
    assert(!list.empty());

    auto push = [&](std::size_t i) {
        for (std::size_t x : out)
            if (list[x].region == list[i].region)
                return;
        out.push_back(i);
    };
    [[maybe_unused]] bool at_interval_end = false;
    auto walk = [&](const BoundaryPosition& pos) {
        std::size_t lo = 0, hi = list.size();
        while (lo < hi) {
            std::size_t mid = (lo + hi) / 2;
            BoundaryPosition mlo{list[mid].lo_edge, list[mid].lo_y};
            if (compare_boundary_positions(curve, mlo, pos) <= 0)
                lo = mid + 1;
            else
                hi = mid;
        }
        for (std::size_t i = lo; i-- > 0;) {
            const BoundaryPosition ilo{list[i].lo_edge, list[i].lo_y};
            const BoundaryPosition ihi{list[i].hi_edge, list[i].hi_y};
            if (compare_boundary_positions(curve, ilo, pos) > 0 ||
                compare_boundary_positions(curve, pos, ihi) > 0)
                break;
            for ([[maybe_unused]] std::size_t j = i + 1; j < lo; ++j)
                assert(list[j].region != list[i].region &&
                       "[C91 §2.2 tex 96]: the arcs containing one ∂C point belong to distinct "
                       "regions");
            push(i);
            at_interval_end = at_interval_end || compare_boundary_positions(curve, ilo, pos) == 0 ||
                              compare_boundary_positions(curve, pos, ihi) == 0;
        }
    };

    [[maybe_unused]] const std::size_t before = out.size();
    walk(BoundaryPosition{edge, y});
    const std::size_t vertex = curve.local_index_of_tag(y.tag);
    const bool at_vertex = vertex != NONE &&
                           symbolic_y_equal(y, symbolic_y_of(curve.vertex(vertex))) &&
                           (edge == vertex || edge + 1 == vertex);
    if (at_vertex && vertex > 0 && vertex < curve.num_edges() && !curve.is_y_extremum(vertex))
        walk(BoundaryPosition{edge == vertex ? vertex - 1 : vertex, y});

    assert(out.size() > before && "[C91 §2.4 tex 144]: every ∂C contact identifies a region");
    [[maybe_unused]] const bool at_tip = at_vertex && (vertex == 0 || vertex == curve.num_edges());
    assert((!at_interval_end || out.size() - before >= 2 || at_tip ||
            (at_vertex && curve.is_y_extremum(vertex))) &&
           "[C91 §2.1 tex 72-74, §2.2 tex 94-96, §2.4 tex 144]: away from the duplicates at a "
           "y-extremum, a contact at a chord end lies on positive-length arcs of both regions the "
           "chord separates, under either name of the point");
}

void RayShootingStructure::regions_at_boundary(std::size_t edge, Side side, const SymbolicY& y,
                                               std::vector<std::size_t>& out) const {
    const auto& list = (side == LEFT) ? left_intervals_ : right_intervals_;
    std::vector<std::size_t> intervals;
    intervals_at_boundary(edge, side, y, intervals);
    for (std::size_t i : intervals)
        out.push_back(list[i].region);
}

std::size_t RayShootingStructure::last_region_traversed(std::size_t edge, Side side,
                                                        const SymbolicY& y) const {
    const Polygon& curve = *curve_;
    const auto& list = (side == LEFT) ? left_intervals_ : right_intervals_;
    std::vector<std::size_t> intervals;
    intervals_at_boundary(edge, side, y, intervals);
    if (intervals.size() == 1)
        return list[intervals[0]].region;
    assert(intervals.size() == 2 &&
           "[C91 §2.2 tex 94-96]: a contact lies on the arcs of at most the two regions a chord "
           "separates");
    const std::size_t hit_vertex = curve.local_index_of_tag(y.tag);
    const bool at_hit_vertex = hit_vertex != NONE && hit_vertex > 0 &&
                               hit_vertex < curve.num_edges() && !curve.is_y_extremum(hit_vertex) &&
                               symbolic_y_equal(y, symbolic_y_of(curve.vertex(hit_vertex))) &&
                               (edge == hit_vertex || edge + 1 == hit_vertex);
    const BoundaryPosition pos{edge, y};
    const BoundaryPosition other{
        at_hit_vertex ? (edge == hit_vertex ? hit_vertex - 1 : hit_vertex) : edge, y};
    auto names_hit = [&](const BoundaryPosition& q) {
        return compare_boundary_positions(curve, q, pos) == 0 ||
               compare_boundary_positions(curve, q, other) == 0;
    };
    std::array<bool, 2> above{};
    for (std::size_t k = 0; k < 2; ++k) {
        const BoundaryInterval& iv = list[intervals[k]];
        const bool starts = names_hit(BoundaryPosition{iv.lo_edge, iv.lo_y});
        assert((starts || names_hit(BoundaryPosition{iv.hi_edge, iv.hi_y})) &&
               "[C91 §2.2 tex 94-96]: two regions meet at a contact only at a chord end, where "
               "each region's arc ends or starts");
        const auto& e = curve.edge(starts ? iv.lo_edge : iv.hi_edge);
        above[k] =
            symbolic_y_less(y, symbolic_y_of(curve.vertex(starts ? e.end_idx : e.start_idx)));
    }
    assert(above[0] != above[1] &&
           "[C91 §2.2 tex 94-96]: the two regions at a chord end lie above and below its line");
    const std::size_t v = curve.local_index_of_tag(y.tag);
    if (v == NONE || !symbolic_y_equal(y, symbolic_y_of(curve.vertex(v))))
        return list[intervals[0]].region;
    const auto above_v = [&](std::size_t u) {
        return symbolic_y_less(y, symbolic_y_of(curve.vertex(u)));
    };
    bool rule_above;
    if (v == 0)
        rule_above = above_v(1);
    else if (v == curve.num_edges())
        rule_above = above_v(v - 1);
    else if (!curve.is_y_extremum(v))
        rule_above = above_v(side == LEFT ? v - 1 : v + 1);
    else
        rule_above = is_inside_companion(curve, v - 1, side, v) ? !above_v(v - 1) : above_v(v - 1);
    return list[intervals[above[0] == rule_above ? 0 : 1]].region;
}

RayHit RayShootingStructure::shoot_toward_boundary(const Point& p, Side dir,
                                                   const SourceOffset& source_x_offset) const {
    const Submap& submap = *submap_;
    const Polygon& curve = *curve_;
    SymbolicY sy{p.y, p.index};

    auto to_rayhit = [&](const NearestRayHit& c) {
        RayHit h;
        if (!c.hit)
            return h;
        h.hit = true;
        h.x = c.x;
        h.y = p.y;
        h.edge = c.edge;
        h.side = c.side;
        h.wrapped = c.wrapped;
        return h;
    };

    if (face_count_ <= 1) {
        NearestRayHit best;
        best.source_x_offset = source_x_offset;
        scan_edge_range(curve, 0, curve.num_edges() - 1, p, sy, dir, best);
        return to_rayhit(best);
    }

    std::vector<std::size_t> subsets;
    auto add_subset = [&](std::size_t region) {
        std::size_t f = face_of_region_[region];
        assert(f != NONE);
        std::size_t sub = separator_decomposition_.subset[f];

        if (sub == NONE)
            return;
        for (std::size_t s : subsets)
            if (s == sub)
                return;
        subsets.push_back(sub);
    };

    NearestRayHit dstar_best;
    dstar_best.source_x_offset = source_x_offset;
    for (std::size_t f : separator_faces_)
        scan_region(submap, curve, arcs_of_region_[region_of_face_[f]], p, sy, dir, dstar_best);

    if (dstar_best.hit) {
        const std::size_t last = last_region_traversed(dstar_best.edge, dstar_best.side, sy);
        assert(face_of_region_[last] != NONE && "a struck arc bounds a nonempty region");
        add_subset(last);
    } else {
        if (vertical_line_crossings_.empty()) {
            add_subset(region_at_infinity_);
        } else {
            std::size_t lo = 0, hi = vertical_line_crossings_.size();
            while (lo < hi) {
                std::size_t mid = (lo + hi) / 2;
                if (symbolic_y_less(sy, vertical_line_crossings_[mid].y))
                    hi = mid;
                else
                    lo = mid + 1;
            }

            if (lo > 0 && symbolic_y_equal(sy, vertical_line_crossings_[lo - 1].y)) {
                const std::size_t v = curve.local_index_of_tag(sy.tag);
                assert(v != NONE && symbolic_y_equal(sy, symbolic_y_of(curve.vertex(v))) &&
                       "[C91 §2 tex 47, §3.4 tex 306]: the ray runs at a crossing chord's height "
                       "only from that chord's own vertex");
                const auto above_v = [&](std::size_t u) {
                    return symbolic_y_less(sy, symbolic_y_of(curve.vertex(u)));
                };
                bool push_above;
                if (v == 0)
                    push_above = above_v(1);
                else if (v == curve.num_edges())
                    push_above = above_v(v - 1);
                else if (!curve.is_y_extremum(v)) {
                    const Side departure = struck_side(curve, v, dir == RIGHT ? LEFT : RIGHT);
                    push_above = above_v(departure == LEFT ? v - 1 : v + 1);
                } else
                    push_above = above_v(v - 1);
                const LineCrossing& crossing = vertical_line_crossings_[lo - 1];
                const std::size_t pushed =
                    push_above ? crossing.region_above : crossing.region_below;
                [[maybe_unused]] const std::size_t other =
                    push_above ? crossing.region_below : crossing.region_above;
                assert((separator_decomposition_.subset[face_of_region_[other]] == NONE ||
                        separator_decomposition_.subset[face_of_region_[other]] ==
                            separator_decomposition_.subset[face_of_region_[pushed]]) &&
                       "[C91 §3.4 tex 306-308]: the two regions across a wrapping chord are "
                       "adjacent in G, so off D* they share one block and the segment on the "
                       "ray's push side identifies it");
                add_subset(pushed);
            } else if (lo == 0) {
                add_subset(vertical_line_crossings_[0].region_below);
            } else if (lo == vertical_line_crossings_.size()) {
                add_subset(vertical_line_crossings_.back().region_above);
            } else {
                assert(vertical_line_crossings_[lo - 1].region_above ==
                       vertical_line_crossings_[lo].region_below);
                add_subset(vertical_line_crossings_[lo].region_below);
            }
        }
#ifdef CHAZELLE_EXPENSIVE_ASSERTS
        {
            NearestRayHit naive;
            naive.source_x_offset = source_x_offset;
            scan_edge_range(curve, 0, curve.num_edges() - 1, p, sy, dir, naive);
            if (naive.hit) {
                std::vector<std::size_t> struck;
                regions_at_boundary(naive.edge, naive.side, sy, struck);
                bool reached = false;
                for (std::size_t r : struck) {
                    const std::size_t sub = separator_decomposition_.subset[face_of_region_[r]];
                    for (std::size_t added : subsets)
                        reached = reached || added == sub;
                }
                assert(reached && "[C91 §3.4 tex 306-308]: a ray that meets no D* region stays in "
                                  "the region the vertical line crosses at its height, so the "
                                  "added subsets hold its first contact");
            }
        }
#endif
    }

    NearestRayHit best = dstar_best;
    for (std::size_t sub : subsets) {
        const auto& members = subset_faces_[sub];
#ifndef NDEBUG
        __extension__ typedef unsigned __int128 u128;
        assert((u128)members.size() * members.size() * members.size() <=
               (u128)face_count_ * face_count_);
#endif
        for (std::size_t f : members)
            scan_region(submap, curve, arcs_of_region_[region_of_face_[f]], p, sy, dir, best);
    }

#ifdef CHAZELLE_EXPENSIVE_ASSERTS
    if (dstar_best.hit) {
        std::vector<std::size_t> near;
        regions_at_boundary(dstar_best.edge, dstar_best.side, sy, near);
        NearestRayHit every = dstar_best;
        for (std::size_t r : near) {
            const std::size_t sub = separator_decomposition_.subset[face_of_region_[r]];
            if (sub != NONE)
                for (std::size_t f : subset_faces_[sub])
                    scan_region(submap, curve, arcs_of_region_[region_of_face_[f]], p, sy, dir,
                                every);
        }
        assert(every.hit == best.hit &&
               (!best.hit || (every.x == best.x && every.wrapped == best.wrapped)) &&
               "[C91 §3.4 tex 305]: the last region traversed, on the side toward which v's own "
               "edge on the hit's side extends from v, already holds the first contact found by "
               "searching every region at the hit");
    }
    if (dstar_best.hit) {
        const std::size_t vertex = curve.local_index_of_tag(sy.tag);
        if (vertex != NONE && symbolic_y_equal(sy, symbolic_y_of(curve.vertex(vertex))) &&
            (dstar_best.edge == vertex || dstar_best.edge + 1 == vertex)) {
            NearestRayHit naive;
            naive.source_x_offset = source_x_offset;
            scan_edge_range(curve, 0, curve.num_edges() - 1, p, sy, dir, naive);
            assert(
                naive.hit == best.hit &&
                (!best.hit || (naive.x == best.x && naive.wrapped == best.wrapped)) &&
                "[C91 §3.4 tex 306-308]: a D* contact at a vertex at its own height leads to the "
                "true first contact");
        }
    }
#endif
    if (!best.hit) {
        assert((symbolic_y_greater(sy, symbolic_y_of(curve.vertex(curve.max_y_vertex()))) ||
                symbolic_y_less(sy, symbolic_y_of(curve.vertex(curve.min_y_vertex())))) &&
               "[C91 §2.1 tex 70]: a wrapping ray inside C's y-range "
               "must hit C");
    }
    return to_rayhit(best);
}

}
