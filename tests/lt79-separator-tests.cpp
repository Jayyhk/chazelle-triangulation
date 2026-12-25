#include "separator/planar_separator.h"
#include "support/cases.h"
#include "support/random.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <queue>
#include <string>
#include <vector>

using namespace chazelle;
using chazelle::test::DeterministicRandomGenerator;

namespace {

EmbeddedPlanarGraph grid_graph(std::size_t k) {
    auto id = [&](std::size_t r, std::size_t c) { return r * k + c; };
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    std::vector<std::vector<std::size_t>> he(k, std::vector<std::size_t>(k)),
        ve(k, std::vector<std::size_t>(k));
    for (std::size_t r = 0; r < k; ++r)
        for (std::size_t c = 0; c + 1 < k; ++c) {
            he[r][c] = edges.size();
            edges.push_back({id(r, c), id(r, c + 1)});
        }
    for (std::size_t r = 0; r + 1 < k; ++r)
        for (std::size_t c = 0; c < k; ++c) {
            ve[r][c] = edges.size();
            edges.push_back({id(r, c), id(r + 1, c)});
        }

    std::vector<std::vector<std::size_t>> rot(k * k);
    for (std::size_t r = 0; r < k; ++r)
        for (std::size_t c = 0; c < k; ++c) {
            auto& v = rot[id(r, c)];
            if (c + 1 < k)
                v.push_back(he[r][c]);
            if (r + 1 < k)
                v.push_back(ve[r][c]);
            if (c > 0)
                v.push_back(he[r][c - 1]);
            if (r > 0)
                v.push_back(ve[r - 1][c]);
        }
    return EmbeddedPlanarGraph(k * k, std::move(edges), rot);
}

EmbeddedPlanarGraph path_graph(std::size_t n) {
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    std::vector<std::vector<std::size_t>> rot(n);
    for (std::size_t i = 0; i + 1 < n; ++i) {
        edges.push_back({i, i + 1});
        rot[i].push_back(i);
        rot[i + 1].push_back(i);
    }
    return EmbeddedPlanarGraph(n, std::move(edges), rot);
}

EmbeddedPlanarGraph cycle_graph(std::size_t n) {
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    edges.reserve(n);
    std::vector<std::vector<std::size_t>> rot(n);
    for (std::size_t i = 0; i < n; ++i)
        edges.push_back({i, (i + 1) % n});
    for (std::size_t i = 0; i < n; ++i) {
        rot[i].push_back(i);
        rot[i].push_back((i + n - 1) % n);
    }
    return EmbeddedPlanarGraph(n, std::move(edges), rot);
}

EmbeddedPlanarGraph random_tree(std::size_t n, unsigned seed) {
    DeterministicRandomGenerator rng(seed);
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    std::vector<std::vector<std::size_t>> rot(n);
    for (std::size_t i = 1; i < n; ++i) {
        std::size_t j = rng.next() % i;
        rot[i].push_back(edges.size());
        rot[j].push_back(edges.size());
        edges.push_back({j, i});
    }
    return EmbeddedPlanarGraph(n, std::move(edges), rot);
}

EmbeddedPlanarGraph wheel_graph(std::size_t n) {
    assert(n >= 4 && "fixture: a wheel needs a hub and a rim cycle of at least three vertices");
    std::size_t m = n - 1;
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    edges.reserve(2 * m);
    std::vector<std::vector<std::size_t>> rot(n);
    for (std::size_t i = 0; i < m; ++i)
        edges.push_back({1 + i, 1 + (i + 1) % m});
    for (std::size_t i = 0; i < m; ++i)
        edges.push_back({0, 1 + i});
    for (std::size_t i = 0; i < m; ++i)
        rot[0].push_back(m + i);
    for (std::size_t i = 0; i < m; ++i) {
        rot[1 + i].push_back(i);
        rot[1 + i].push_back(m + i);
        rot[1 + i].push_back((i + m - 1) % m);
    }
    return EmbeddedPlanarGraph(n, std::move(edges), rot);
}

EmbeddedPlanarGraph diag_grid_graph(std::size_t k, unsigned seed) {
    DeterministicRandomGenerator rng(seed);
    auto id = [&](std::size_t r, std::size_t c) { return r * k + c; };
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    std::vector<std::vector<std::pair<double, std::size_t>>> ang(k * k);
    auto add = [&](std::size_t a, std::size_t b, double dxa, double dya) {
        std::size_t e = edges.size();
        edges.push_back({a, b});
        ang[a].push_back({std::atan2(dya, dxa), e});
        ang[b].push_back({std::atan2(-dya, -dxa), e});
    };
    for (std::size_t r = 0; r < k; ++r)
        for (std::size_t c = 0; c < k; ++c) {
            if (c + 1 < k)
                add(id(r, c), id(r, c + 1), 1, 0);
            if (r + 1 < k)
                add(id(r, c), id(r + 1, c), 0, 1);
            if (r + 1 < k && c + 1 < k) {
                if (rng.next() & 1)
                    add(id(r, c), id(r + 1, c + 1), 1, 1);
                else
                    add(id(r, c + 1), id(r + 1, c), -1, 1);
            }
        }
    std::vector<std::vector<std::size_t>> rot(k * k);
    for (std::size_t v = 0; v < k * k; ++v) {
        std::sort(ang[v].begin(), ang[v].end());
        for (auto& p : ang[v])
            rot[v].push_back(p.second);
    }
    return EmbeddedPlanarGraph(k * k, std::move(edges), rot);
}

void verify_partition(const EmbeddedPlanarGraph& g, const std::vector<SepPart>& part) {
    const std::size_t n = g.num_vertices();
    assert(part.size() == n &&
           "[LT79 tex 382-387]: the separator assigns every vertex of G to A, B or C");

    std::size_t na = 0, nb = 0, nd = 0;
    for (SepPart p : part) {
        if (p == SepPart::A)
            ++na;
        else if (p == SepPart::B)
            ++nb;
        else
            ++nd;
    }
    assert(na + nb + nd == n && "[LT79 tex 382-387]: A, B and C partition the vertex set");

    assert(3 * na <= 2 * n && "(ii): |A| ≤ 2n/3");
    assert(3 * nb <= 2 * n && "(ii): |B| ≤ 2n/3");

    assert(nd * nd <= 8 * n && "(iii): |D| ≤ √(8n)");

    for (std::size_t e = 0; e < g.num_edges(); ++e) {
        SepPart pu = part[g.edge_u(e)], pv = part[g.edge_v(e)];
        assert(
            !((pu == SepPart::A && pv == SepPart::B) || (pu == SepPart::B && pv == SepPart::A)) &&
            "(i): no edge joins A and B");
    }
}

void verify_decomposition(const EmbeddedPlanarGraph& g, const SeparatorDecomposition& d) {
    const std::size_t mu = g.num_vertices();
    assert(d.subset.size() == mu &&
           "[C91 §3.4 tex 304]: the decomposition assigns every node to D* or to a "
           "subset D_i");

    std::vector<std::size_t> sizes(d.num_subsets, 0);
    std::size_t dstar = 0;
    for (std::size_t v = 0; v < mu; ++v) {
        if (d.subset[v] == NONE)
            ++dstar;
        else {
            assert(d.subset[v] < d.num_subsets &&
                   "[C91 §3.4 tex 304]: every node outside D* lies in one of the subsets "
                   "D_1, D_2, ...");
            ++sizes[d.subset[v]];
        }
    }
    assert(dstar == d.dstar_size &&
           "[C91 §3.4 tex 304]: the reported size of D* counts exactly the nodes "
           "outside every subset");
    __extension__ typedef unsigned __int128 u128;
    for (std::size_t s : sizes)
        assert((u128)s * s * s <= (u128)mu * mu && "[C91 §3.4 tex 304]: each |D_i| ≤ μ^{2/3}");

    assert((long double)dstar <= 19.0L * powl((long double)mu, 2.0L / 3.0L) + 1.0L &&
           "[C91 §3.4 tex 304]: |D*| = O(μ^{2/3})");

    std::vector<bool> seen(mu, false);
    for (std::size_t v0 = 0; v0 < mu; ++v0) {
        if (d.subset[v0] == NONE || seen[v0])
            continue;
        seen[v0] = true;
        std::queue<std::size_t> q;
        q.push(v0);
        while (!q.empty()) {
            std::size_t v = q.front();
            q.pop();
            for (std::size_t h : g.incident_halves(v)) {
                std::size_t w = g.half_to(h);
                if (d.subset[w] == NONE || seen[w])
                    continue;
                assert(d.subset[w] == d.subset[v0] &&
                       "[C91 §3.4 tex 304]: subsets are separated by D*");
                seen[w] = true;
                q.push(w);
            }
        }
    }
}

void run_family(const EmbeddedPlanarGraph& g) {
    verify_partition(g, planar_separator(g));
    verify_decomposition(g, build_separator_decomposition(g));
}

void check_step8_root_cycle() {
    const std::vector<std::pair<std::size_t, std::size_t>> edges = {
        {0, 12}, {0, 10}, {8, 0}, {6, 0},  {0, 9}, {2, 0},  {5, 0},
        {1, 11}, {12, 1}, {2, 3}, {4, 10}, {6, 7}, {12, 11}};
    const std::vector<std::vector<std::size_t>> rotations = {{0, 1, 2, 3, 4, 5, 6},
                                                             {7, 8},
                                                             {9, 5},
                                                             {9},
                                                             {10},
                                                             {6},
                                                             {11, 3},
                                                             {11},
                                                             {2},
                                                             {4},
                                                             {10, 1},
                                                             {7, 12},
                                                             {0, 12, 8}};
    EmbeddedPlanarGraph g(13, edges, rotations);

    std::vector<std::size_t> parent(13, NONE), order{0};
    std::vector<bool> seen(13, false);
    seen[0] = true;
    for (std::size_t qi = 0; qi < order.size(); ++qi)
        for (std::size_t h : g.incident_halves(order[qi])) {
            std::size_t w = g.half_to(h);
            if (seen[w])
                continue;
            seen[w] = true;
            parent[w] = order[qi];
            order.push_back(w);
        }
    assert(parent[1] == 12 && parent[11] == 12 && parent[12] == 0 &&
           "fixture: the (1, 11) cycle hangs below the root's child 12");
    for (std::size_t v = 0; v < 13; ++v) {
        if (v == 1 || v == 11 || v == 12)
            continue;
        for (std::size_t a = v; a != NONE; a = parent[a])
            assert(a != 12 && "fixture: no inside vertex ascends into the (1, 11) cycle");
    }

    run_family(g);
}

void check_root_leaves_cycle() {
    const std::vector<std::pair<std::size_t, std::size_t>> edges = {
        {0, 1},  {1, 2},  {1, 3},  {1, 4},  {2, 5},  {1, 6},  {2, 7},  {2, 8},
        {1, 9},  {2, 10}, {1, 11}, {2, 12}, {2, 13}, {2, 14}, {0, 15}, {2, 16},
        {1, 17}, {0, 18}, {1, 19}, {2, 20}, {0, 21}, {0, 22}, {2, 23}, {0, 24}};
    std::vector<std::vector<std::size_t>> rotations(25);
    rotations[0] = {14, 23, 21, 20, 17, 0};
    rotations[1] = {5, 8, 1, 3, 16, 10, 0, 2, 18};
    rotations[2] = {9, 12, 11, 19, 6, 4, 7, 15, 1, 13, 22};
    for (std::size_t v = 3; v < 25; ++v) {
        assert(edges[v - 1].second == v && edges[v - 1].first <= 2 &&
               "fixture: every vertex from 3 on is a leaf of hub 0, 1 or 2");
        rotations[v] = {v - 1};
    }
    assert(edges.size() + 1 == rotations.size() && "fixture: the graph is a tree");

    run_family(EmbeddedPlanarGraph(25, edges, rotations));
}

void check_cycle_below_root_children() {
    const std::vector<std::pair<std::size_t, std::size_t>> edges = {
        {0, 1},   {0, 2},   {0, 3},   {0, 4},   {0, 5},   {0, 6},   {0, 7},
        {1, 8},   {1, 9},   {2, 10},  {3, 11},  {3, 12},  {4, 13},  {4, 14},
        {7, 15},  {7, 16},  {10, 17}, {10, 18}, {10, 19}, {10, 20}, {10, 21},
        {10, 22}, {10, 23}, {10, 24}, {10, 25}, {10, 26}, {10, 27}, {10, 16}};
    std::vector<std::vector<std::size_t>> rotations(28);
    rotations[0] = {0, 1, 2, 3, 4, 5, 6};
    rotations[1] = {0, 7, 8};
    rotations[2] = {1, 9};
    rotations[3] = {10, 2, 11};
    rotations[4] = {3, 12, 13};
    rotations[7] = {14, 15, 6};
    rotations[10] = {16, 17, 18, 19, 20, 21, 9, 27, 22, 23, 24, 25, 26};
    rotations[16] = {15, 27};
    for (std::size_t v = 1; v < 28; ++v) {
        assert(edges[v - 1].second == v && edges[v - 1].first < v &&
               "fixture: edge v - 1 joins v to its BFS parent");
        if (rotations[v].empty())
            rotations[v] = {v - 1};
    }
    EmbeddedPlanarGraph g(28, edges, rotations);

    std::vector<std::size_t> depth(28, NONE), order{0};
    depth[0] = 0;
    for (std::size_t qi = 0; qi < order.size(); ++qi)
        for (std::size_t h : g.incident_halves(order[qi])) {
            std::size_t w = g.half_to(h);
            if (depth[w] != NONE)
                continue;
            depth[w] = depth[order[qi]] + 1;
            order.push_back(w);
        }
    std::vector<std::size_t> width(4, 0);
    for (std::size_t v : order)
        ++width[depth[v]];
    assert(order.size() == 28 && width[0] == 1 && width[1] == 7 && width[2] == 9 &&
           width[3] == 11 &&
           "fixture: level sizes 1, 7, 9, 11 give l0 = 0 and l2 = 4 [LT79 tex 331-356]");

    const std::vector<SepPart> part = planar_separator(g);
    verify_partition(g, part);
    for (std::size_t v = 0; v < 28; ++v)
        assert((part[v] == SepPart::D) == (v == 0 || v == 10 || v == 22 || v == 23) &&
               "[LT79 Step 9 tex 616-637]: the final cycle is the triangle (10, 22, 23) "
               "below the root's children, plus the level-l0 root");

    run_family(g);
}

void check_step9_scans_both_cycles() {
    std::vector<EmbeddedPlanarGraph> graphs;
    for (std::size_t k : {4u, 5u, 7u, 10u, 16u, 25u, 31u})
        graphs.push_back(grid_graph(k));
    for (unsigned seed = 0; seed < 30; ++seed)
        graphs.push_back(diag_grid_graph(6 + seed % 20, seed));
    for (std::size_t n : {10u, 100u, 333u})
        graphs.push_back(wheel_graph(n));
    SeparatorWork total;
    std::size_t over_bound = 0;
    for (const EmbeddedPlanarGraph& g : graphs) {
        SeparatorWork work;
        verify_partition(g, planar_separator(g, &work));
        const std::size_t bound = 2 * (3 * g.num_vertices()) + work.cycle_scans;
        assert(work.scanned_edges <= bound &&
               "[LT79 time proof tex 659-666]: every two scanned edges include one that "
               "leaves the cycle for good, so Step 9 scans O(n) edges");
        if (work.larger_side_edges > bound)
            ++over_bound;
        total.cycle_scans += work.cycle_scans;
        total.scanned_edges += work.scanned_edges;
        total.larger_side_edges += work.larger_side_edges;
    }
    assert(total.cycle_scans == 140 && total.scanned_edges == 3 &&
           total.larger_side_edges == 64682 && over_bound == 2 &&
           "[LT79 Step 9 tex 629-631]: the pinned counterexample values: the alternating scan "
           "runs 140 times on these graphs and scans fewer edges than the larger sides hold; "
           "scanning one fixed cycle per iteration would scan the larger side, exceeding the tex "
           "659-666 linear bound on two of these graphs");
}

EmbeddedPlanarGraph graph_from_faces(std::size_t n,
                                     const std::vector<std::array<std::size_t, 3>>& faces) {
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    std::vector<std::vector<std::size_t>> edge_to(n, std::vector<std::size_t>(n, NONE));
    std::vector<std::vector<std::size_t>> after(n, std::vector<std::size_t>(n, NONE));
    for (const auto& f : faces)
        for (std::size_t i = 0; i < 3; ++i) {
            const std::size_t x = f[i], y = f[(i + 1) % 3], z = f[(i + 2) % 3];
            assert(after[y][x] == NONE && "fixture: each directed edge bounds one face");
            after[y][x] = z;
            if (edge_to[x][y] == NONE) {
                edge_to[x][y] = edge_to[y][x] = edges.size();
                edges.push_back({std::min(x, y), std::max(x, y)});
            }
        }
    std::vector<std::vector<std::size_t>> rot(n);
    for (std::size_t v = 0; v < n; ++v) {
        std::size_t first = NONE;
        for (std::size_t w = 0; w < n && first == NONE; ++w)
            if (after[v][w] != NONE)
                first = w;
        assert(first != NONE && "fixture: every vertex lies on a face");
        std::size_t w = first;
        do {
            rot[v].push_back(edge_to[v][w]);
            w = after[v][w];
            assert(w != NONE && "fixture: the faces around each vertex close up");
        } while (w != first);
    }
    return EmbeddedPlanarGraph(n, std::move(edges), rot);
}

void add_fan_group(std::vector<std::array<std::size_t, 3>>& faces, std::size_t t, std::size_t p,
                   std::size_t u, std::size_t first, std::size_t k) {
    faces.push_back({t, p, first});
    for (std::size_t i = first; i + 1 < first + k; ++i) {
        faces.push_back({t, i, i + 1});
        faces.push_back({i, p, i + 1});
    }
    faces.push_back({t, first + k - 1, u});
    faces.push_back({first + k - 1, p, u});
}

void check_step9_cycle(const EmbeddedPlanarGraph& g, const Step9Cycle& r) {
    assert(3 * r.inside_cost <= 2 * r.total &&
           "[LT79 Step 9 tex 616-618, tex 637]: Step 9 exits with inside cost at most 2/3");
    assert(r.cycle.size() >= 3 &&
           "[LT79 Step 9 tex 616-637]: the cycle of a nontree edge in a triangulated "
           "graph has at least three vertices");
    std::vector<bool> seen(g.num_vertices(), false);
    for (std::size_t i = 0; i < r.cycle.size(); ++i) {
        const std::size_t v = r.cycle[i], w = r.cycle[(i + 1) % r.cycle.size()];
        assert(!seen[v] && !r.inside[v] && "[LT79 Step 9 tex 616-637]: the cycle is simple");
        seen[v] = true;
        bool adjacent = false;
        for (std::size_t h : g.incident_halves(v))
            adjacent = adjacent || g.half_to(h) == w;
        assert(adjacent && "[LT79 Step 9 tex 616-637]: consecutive cycle vertices are adjacent");
    }
}

void check_rotation_starts_at_least_dart() {
    const EmbeddedPlanarGraph g(3, {{0, 1}, {1, 2}, {2, 0}}, {{2, 0}, {1, 0}, {1, 2}});
    for (std::size_t v = 0; v < 3; ++v) {
        const std::vector<std::size_t>& rot = g.incident_halves(v);
        assert(rot.front() == *std::min_element(rot.begin(), rot.end()) &&
               "[LT79 tex 527-528]: each vertex's rotation starts at its least-numbered "
               "dart, dart 2e from edges[e].first and 2e+1 from edges[e].second");
        for (std::size_t i = 0; i < rot.size(); ++i)
            assert(g.rot_next(rot[i]) == rot[(i + 1) % rot.size()] &&
                   "[LT79 §3 tex 524-528]: the rotation order around each vertex is unchanged");
    }
    assert(g.incident_halves(0).front() == 0 && g.incident_halves(0).back() == 5 &&
           g.incident_halves(1).front() == 1 && g.incident_halves(2).front() == 3 &&
           "[LT79 §3 tex 524-528]: vertex 0 holds darts 0 and 5, vertex 1 starts at "
           "dart 1 and vertex 2 at dart 3");
}

void check_step9_tree_path_ends_on_current_edge() {
    const std::size_t t = 0, p = 1, q = 2, a = 3, b = 4, o = 5, u = 6, y = 7, k = 10, n = 8 + k;
    std::vector<std::array<std::size_t, 3>> faces = {{a, b, y}, {a, y, u}, {y, b, u}, {b, q, u},
                                                     {q, t, u}, {p, a, u}, {b, a, o}, {q, b, o},
                                                     {t, q, o}, {p, t, o}, {a, p, o}};
    add_fan_group(faces, t, p, u, 8, k);
    const EmbeddedPlanarGraph g = graph_from_faces(n, faces);

    std::vector<std::size_t> parent(n, p);
    parent[t] = NONE;
    parent[p] = t;
    parent[q] = t;
    parent[o] = t;
    parent[a] = p;
    parent[b] = q;
    parent[y] = u;

    std::vector<bool> on_final(n, false);
    for (std::size_t v : {t, p, a, u, y, b, q})
        on_final[v] = true;
    Step9TreePathCounts origin, target;
    for (std::size_t end : {a, b}) {
        parent[u] = end;
        Step9TreePathCounts& counts = end == a ? origin : target;
        const Step9Cycle r = step9_cycle_for_tree(g, t, parent, a, b, &counts);
        check_step9_cycle(g, r);
        assert(counts.tree_path_rounds == 1 && counts.y_on_cycle == 0 &&
               counts.z_is_traversal_origin == (end == a ? 1u : 0u) &&
               counts.z_is_traversal_target == (end == b ? 1u : 0u) &&
               "[LT79 Step 9 tex 626-628]: the parent-pointer walk y, u reaches the cycle at "
               "the end of the current edge (a, b) that u hangs from, the traversal origin a "
               "with u -> a and the traversal target b with u -> b");
        assert(r.cycle.size() == 7 && r.inside_cost == k && r.total == n - 1 &&
               "[LT79 Step 9 tex 633-635]: the final cycle is t, p, a, u, y, b, q with "
               "the k fan vertices inside, and every vertex but the zero-cost root t "
               "counts toward the total");
        for (std::size_t v : r.cycle)
            assert(on_final[v] && "[LT79 Step 9 tex 633-635]: the cycle through the empty "
                                  "triangle (a, y, u) or (y, b, u) is dropped, leaving "
                                  "t, p, a, u, y, b, q around the fan group");
        for (std::size_t v = 8; v < n; ++v)
            assert(r.inside[v] &&
                   "[LT79 Step 9 tex 616-618, tex 637]: every fan vertex lies inside the "
                   "final cycle");
    }
}

void check_step9_walk_stops_above_an_end() {
    const std::size_t t = 0, p = 1, q = 2, a = 3, b = 4, o = 5, u = 6, y = 7, k = 10, n = 8 + k;
    for (const bool b_side : {true, false}) {
        std::vector<std::array<std::size_t, 3>> faces = {{a, b, y}, {a, y, u}, {y, b, u}, {q, t, u},
                                                         {t, p, u}, {b, a, o}, {q, b, o}, {t, q, o},
                                                         {p, t, o}, {a, p, o}};
        if (b_side) {
            faces.push_back({p, a, u});
            add_fan_group(faces, b, q, u, 8, k);
        } else {
            faces.push_back({b, q, u});
            add_fan_group(faces, p, a, u, 8, k);
        }
        const EmbeddedPlanarGraph g = graph_from_faces(n, faces);

        std::vector<std::size_t> parent(n, b_side ? q : p);
        parent[t] = NONE;
        parent[p] = t;
        parent[q] = t;
        parent[o] = t;
        parent[a] = p;
        parent[b] = q;
        parent[y] = u;
        parent[u] = b_side ? q : p;

        Step9TreePathCounts counts;
        const Step9Cycle r = step9_cycle_for_tree(g, t, parent, a, b, &counts);
        check_step9_cycle(g, r);
        assert(counts.tree_path_rounds == 1 && counts.y_on_cycle == 0 &&
               counts.z_is_traversal_origin == 0 && counts.z_is_traversal_target == 0 &&
               "[LT79 Step 9 tex 626-628]: the walk y, u stops at u's parent, strictly between "
               "an end of (a, b) and the top t on that end's side of the cycle");
        std::vector<bool> on_final(n, false);
        for (std::size_t v :
             b_side ? std::vector<std::size_t>{q, u, y, b} : std::vector<std::size_t>{a, y, u, p})
            on_final[v] = true;
        assert(r.cycle.size() == 4 && r.inside_cost == k && r.total == n - 1 &&
               "[LT79 Step 9 tex 629-635]: the final cycle has four vertices with the k "
               "fan vertices inside, and every vertex but the zero-cost root t counts "
               "toward the total");
        for (std::size_t v : r.cycle)
            assert(on_final[v] &&
                   "[LT79 Step 9 tex 629-635]: the heavier side keeps the new edge (y, b) with "
                   "the walk to q, or (a, y) with the walk to p, and drops the rest of the cycle");
        for (std::size_t v = 8; v < n; ++v)
            assert(r.inside[v] &&
                   "[LT79 Step 9 tex 616-618, tex 637]: every fan vertex lies inside the "
                   "final cycle");
    }
}

void check_step9_equal_inside_costs() {
    const std::size_t t = 0, p = 1, q = 2, o = 5, u = 6, y = 7, k = 10, n = 8 + 2 * k;
    bool kept_first_end = false, kept_second_end = false;
    for (const bool swapped : {false, true})
        for (const bool mirrored : {false, true}) {
            const std::size_t a = swapped ? 4 : 3, b = swapped ? 3 : 4;
            std::vector<std::array<std::size_t, 3>> faces = {
                {a, b, y}, {a, y, u}, {y, b, u}, {q, t, u}, {t, p, u},
                {b, a, o}, {q, b, o}, {t, q, o}, {p, t, o}, {a, p, o}};
            add_fan_group(faces, b, q, u, 8, k);
            add_fan_group(faces, p, a, u, 8 + k, k);
            if (mirrored)
                for (auto& f : faces)
                    std::swap(f[1], f[2]);
            const EmbeddedPlanarGraph g = graph_from_faces(n, faces);

            std::vector<std::size_t> parent(n, NONE);
            parent[p] = parent[q] = parent[o] = parent[u] = t;
            parent[a] = p;
            parent[b] = q;
            parent[y] = u;
            for (std::size_t v = 8; v < 8 + k; ++v)
                parent[v] = q;
            for (std::size_t v = 8 + k; v < n; ++v)
                parent[v] = p;

            Step9TreePathCounts counts;
            const Step9Cycle r = step9_cycle_for_tree(g, t, parent, a, b, &counts);
            check_step9_cycle(g, r);
            assert(counts.tree_path_rounds == 1 && counts.equal_inside_rounds == 1 &&
                   ((counts.equal_inside_origin == a && counts.equal_inside_target == b) ||
                    (counts.equal_inside_origin == b && counts.equal_inside_target == a)) &&
                   "[LT79 Step 9 tex 626-635]: the walk y, u, t splits the inside into the two "
                   "fans, k vertices on each side");
            const std::size_t kept = counts.equal_inside_origin;
            std::vector<std::size_t> expected{t, kept == a ? p : q, kept, u, y};
            std::sort(expected.begin(), expected.end());
            std::vector<std::size_t> cycle = r.cycle;
            std::sort(cycle.begin(), cycle.end());
            assert(cycle == expected && r.inside_cost == k && r.total == n - 1 &&
                   "[LT79 Step 9 tex 616-618]: on equal inside costs the (A, y) cycle is kept, A "
                   "the traversal origin of the current edge");
            (kept == a ? kept_first_end : kept_second_end) = true;
        }
    assert(kept_first_end && kept_second_end &&
           "fixture: across the relabelled and mirrored embeddings each end of (a, b) is A");
}

void check_step8_equal_side_costs() {
    const std::size_t t = 0, k = 6, n = 3 + 2 * k;
    bool chose_first_fan = false, chose_second_fan = false;
    for (const bool swapped : {false, true})
        for (const bool mirrored : {false, true}) {
            const std::size_t a = swapped ? 2 : 1, b = swapped ? 1 : 2;
            std::vector<std::array<std::size_t, 3>> faces;
            add_fan_group(faces, t, a, b, 3, k);
            add_fan_group(faces, t, b, a, 3 + k, k);
            if (mirrored)
                for (auto& f : faces)
                    std::swap(f[1], f[2]);
            const EmbeddedPlanarGraph g = graph_from_faces(n, faces);

            std::vector<std::size_t> parent(n, t);
            parent[t] = NONE;
            Step9TreePathCounts counts;
            const Step9Cycle r = step9_cycle_for_tree(g, t, parent, a, b, &counts);
            check_step9_cycle(g, r);

            const std::size_t first = std::min(a, b), second = std::max(a, b);
            std::size_t to_first = NONE, to_second = NONE;
            for (std::size_t h : g.incident_halves(t)) {
                if (g.half_to(h) == first)
                    to_first = h;
                if (g.half_to(h) == second)
                    to_second = h;
            }
            std::vector<bool> alpha(n, false);
            std::size_t alpha_count = 0;
            for (std::size_t h = g.rot_next(to_first); h != to_second; h = g.rot_next(h)) {
                alpha[g.half_to(h)] = true;
                ++alpha_count;
            }
            assert(alpha_count == k && "fixture: one fan lies between t's darts to the cycle");
            assert(counts.tree_path_rounds == 0 && r.cycle.size() == 3 && r.inside_cost == k &&
                   r.total == n - 1 &&
                   "[LT79 Step 8 tex 603-610]: the cycle t, a, b splits the fans k against k, "
                   "and Step 9 has nothing to improve");
            for (std::size_t v = 0; v < n; ++v)
                assert(r.inside[v] == alpha[v] &&
                       "[LT79 Step 8 tex 603-606]: on equal side costs the inside is the alpha "
                       "side, the darts at t after the dart along the cycle's edge 2e and before "
                       "the dart back along it");
            (alpha[3] ? chose_first_fan : chose_second_fan) = true;
        }
    assert(chose_first_fan && chose_second_fan &&
           "fixture: across the relabelled and mirrored embeddings each fan is the alpha side");
}

void assert_step8_edge_and_middle_slab(const EmbeddedPlanarGraph& g, bool& lower_tree_skipped,
                                       bool& at_apex, bool& across_branches, std::size_t& shrunk) {
    const std::size_t n = g.num_vertices();
    SeparatorWork work;
    const std::vector<SepPart> part = planar_separator(g, &work);
    if (work.step8_edge == NONE)
        return;
    ++shrunk;

    std::vector<std::size_t> level(n, NONE), order{0};
    level[0] = 0;
    for (std::size_t qi = 0; qi < order.size(); ++qi)
        for (std::size_t h : g.incident_halves(order[qi]))
            if (level[g.half_to(h)] == NONE) {
                level[g.half_to(h)] = level[order[qi]] + 1;
                order.push_back(g.half_to(h));
            }
    assert(order.size() == n && "fixture: the shrink path runs on connected graphs here");
    std::vector<bool> reduced(n, false);
    for (std::size_t sv = 1; sv < work.reduced_orig.size(); ++sv)
        reduced[work.reduced_orig[sv]] = true;
    std::size_t middle = 0;
    for (std::size_t v = 0; v < n; ++v) {
        const bool on_cut = level[v] == work.level0 || level[v] == work.level2;
        const bool in_middle = level[v] > work.level0 && level[v] < work.level2;
        middle += in_middle ? 1 : 0;
        assert(reduced[v] == in_middle &&
               "[LT79 Step 6 tex 575-585]: the shrunken graph keeps exactly the levels strictly "
               "between l0 and l2, plus the apex");
        assert((!on_cut || part[v] == SepPart::D) &&
               "[LT79 Step 10 tex 643-646]: the vertices on levels l0 and l2 join the separator");
    }
    assert(work.reduced_orig[0] == NONE && work.reduced_vertices == 1 + middle &&
           work.reduced_total == middle &&
           "[LT79 Step 6 tex 575-585]: the shrunken graph's queue is the apex plus the middle "
           "slab, and levels l0 and l2 carry no weight");

    std::vector<std::size_t> branch(work.reduced_vertices, NONE);
    for (std::size_t sv = 1; sv < work.reduced_vertices; ++sv) {
        std::size_t a = sv;
        while (work.reduced_parent[a] != 0)
            a = work.reduced_parent[a];
        branch[sv] = a;
    }
    auto is_tree = [&](std::size_t u, std::size_t w) {
        return work.reduced_parent[u] == w || work.reduced_parent[w] == u;
    };
    std::size_t least = NONE;
    for (std::size_t e = 0; e < work.reduced_edges.size() && least == NONE; ++e) {
        const auto [u, w] = work.reduced_edges[e];
        if (is_tree(u, w)) {
            lower_tree_skipped = lower_tree_skipped || e < work.step8_edge;
            continue;
        }
        if (u == 0 || w == 0 || branch[u] != branch[w])
            least = e;
    }
    assert(least == work.step8_edge &&
           "[LT79 Step 8 tex 603]: the first nontree edge, in edge index order, whose cycle "
           "passes through the root: an end at the apex or ends in different apex branches");
    const auto [u, w] = work.reduced_edges[least];
    (u == 0 || w == 0 ? at_apex : across_branches) = true;
}

void check_step8_edge_and_middle_slab() {
    bool lower_tree_skipped = false, at_apex = false, across_branches = false;
    std::size_t shrunk = 0;
    auto check = [&](const EmbeddedPlanarGraph& g) {
        assert_step8_edge_and_middle_slab(g, lower_tree_skipped, at_apex, across_branches, shrunk);
    };
    for (std::size_t k : {3u, 4u, 5u, 7u, 10u, 16u, 25u})
        check(grid_graph(k));
    for (std::size_t n : {5u, 8u, 20u, 100u})
        check(wheel_graph(n));
    for (unsigned seed = 0; seed < 60; ++seed)
        check(diag_grid_graph(3 + seed % 18, seed));
    for (unsigned seed = 0; seed < 60; ++seed)
        check(random_tree(20 + 7 * seed, seed));
    for (std::size_t n : {6u, 9u, 13u, 30u, 101u})
        check(cycle_graph(n));
    assert(shrunk > 0 && lower_tree_skipped && at_apex && across_branches &&
           "fixture: the families reach the shrink path with lower-index tree edges skipped, "
           "and choose edges both at the apex and across branches");
}

void check_step9_inside_triangle_with_cycle_side() {
    const std::size_t t = 0, o = 4, k = 12, n = 5 + k;
    bool via_second = false, via_third = false;
    for (const bool swapped : {false, true})
        for (const bool mirrored : {false, true}) {
            const std::size_t a = swapped ? 2 : 1, b = swapped ? 1 : 2, y = 3;
            std::vector<std::array<std::size_t, 3>> faces = {
                {a, b, y}, {a, t, o}, {b, a, o}, {y, b, o}, {t, y, o}};
            add_fan_group(faces, t, a, y, 5, k);
            if (mirrored)
                for (auto& f : faces)
                    std::swap(f[1], f[2]);
            const EmbeddedPlanarGraph g = graph_from_faces(n, faces);

            std::vector<std::size_t> parent(n, t);
            parent[t] = NONE;
            parent[b] = y;
            Step9TreePathCounts counts;
            const Step9Cycle r = step9_cycle_for_tree(g, t, parent, a, b, &counts);
            check_step9_cycle(g, r);
            assert(counts.cycle_side_rounds >= 1 && counts.cycle_side_first_drop == b &&
                   counts.cycle_side_first_keep == a &&
                   "[LT79 Step 9 tex 620-624]: the inside triangle (a, b, y) has its side (b, y) "
                   "on the cycle a, b, y, t, so the round replaces (a, b) by its other side "
                   "(a, y) and b leaves the cycle, as in a round whose third vertex is inside");
            for (std::size_t v : r.cycle)
                assert(v != b && "[LT79 Step 9 tex 620-624]: b never rejoins the cycle");
            assert(!r.inside[b] && !r.inside[o] && r.total == n - 1 &&
                   "[LT79 Step 9 tex 620-624]: b and o end outside the final cycle, and "
                   "every vertex but the zero-cost root t counts toward the total");
            (counts.cycle_side_via_second > 0 ? via_second : via_third) = true;
        }
    assert(via_second && via_third &&
           "fixture: across the relabelled and mirrored embeddings the cycle side is either "
           "side of the inside triangle after the nontree edge");
}

void check_step9_y_on_cycle() {
    const std::size_t t = 0, p = 1, q = 2, a = 3, b = 4, o = 5, x1 = 6, x3 = 7, k = 10, n = 8 + k;
    std::vector<std::array<std::size_t, 3>> faces = {{a, b, t},  {p, a, x1}, {a, t, x1}, {b, q, x3},
                                                     {q, t, x3}, {t, b, x3}, {b, a, o},  {q, b, o},
                                                     {t, q, o},  {p, t, o},  {a, p, o}};
    add_fan_group(faces, t, p, x1, 8, k);
    const EmbeddedPlanarGraph g = graph_from_faces(n, faces);

    std::vector<std::size_t> parent(n, p);
    parent[t] = NONE;
    parent[p] = t;
    parent[q] = t;
    parent[o] = t;
    parent[a] = p;
    parent[b] = q;
    parent[x3] = q;

    Step9TreePathCounts counts;
    const Step9Cycle r = step9_cycle_for_tree(g, t, parent, a, b, &counts);
    check_step9_cycle(g, r);
    assert(counts.tree_path_rounds == 1 && counts.y_on_cycle == 1 &&
           counts.z_is_traversal_origin == 0 && counts.z_is_traversal_target == 0 &&
           "[LT79 Step 9 tex 626-628]: with chords (a, t) and (t, b) the inside triangle's "
           "third vertex is the root t on the cycle, so z = y and the tree path is empty");
    const std::vector<std::size_t> expected{t, p, a};
    std::vector<std::size_t> cycle = r.cycle;
    std::sort(cycle.begin(), cycle.end());
    assert(cycle == expected && r.inside_cost == k + 1 && r.total == n - 1 && r.inside[x1] &&
           "[LT79 Step 9 tex 633-635]: the (a, t) cycle t, p, a holds x1 and the fan group, "
           "more than the (t, b) cycle holding x3");
}

void check_light_middle_skips_cycle() {
    const std::vector<std::pair<std::size_t, std::size_t>> root_in_middle_edges = {{0, 1}, {0, 2}};
    const std::vector<std::vector<std::size_t>> root_in_middle_rotations = {{0, 1}, {0}, {1}};
    struct Case {
        EmbeddedPlanarGraph graph;
        std::vector<std::size_t> separator;
    };
    const Case cases[] = {
        {EmbeddedPlanarGraph(3, root_in_middle_edges, root_in_middle_rotations), {1, 2}},
        {path_graph(5), {2, 3}}};
    for (const Case& c : cases) {
        const std::vector<SepPart> part = planar_separator(c.graph);
        verify_partition(c.graph, part);
        std::vector<std::size_t> separator;
        for (std::size_t v = 0; v < c.graph.num_vertices(); ++v)
            if (part[v] == SepPart::D)
                separator.push_back(v);
        assert(separator == c.separator &&
               "[LT79 tex 296-300, tex 575-616]: an empty middle band leaves Step 8 no nontree "
               "edge, so the separator is levels l0 and l2 alone, as in Lemma 3's first case");
    }
}

void check_step6_walks_around_the_tree() {
    const std::vector<std::pair<std::size_t, std::size_t>> edges = {
        {0, 1}, {0, 2}, {0, 3}, {0, 4}, {1, 2}, {3, 4}, {1, 5}, {3, 6}, {2, 7}, {4, 8}};
    const std::vector<std::vector<std::size_t>> rotations = {
        {0, 3, 2, 1}, {0, 6, 4}, {4, 1, 8}, {2, 7, 5}, {9, 5, 3}, {6}, {7}, {8}, {9}};
    const EmbeddedPlanarGraph g(9, edges, rotations);
    std::vector<std::size_t> rotation = shrunken_rotation_at_x(g, 0, 1, 3);
    const std::vector<std::size_t> expected{5, 8, 6, 7};
    assert(rotation.size() == expected.size() &&
           "[LT79 tex 580-584]: Step 6 gives x one edge per vertex reached from the "
           "shrunken tree");
    const auto first = std::find(rotation.begin(), rotation.end(), expected[0]);
    assert(first != rotation.end() &&
           "[LT79 tex 580-584]: the first expected neighbour of x is in its rotation");
    std::rotate(rotation.begin(), first, rotation.end());
    assert(rotation == expected &&
           "[LT79 tex 580-584]: Step 6 scans the edges clockwise around the tree, so the "
           "pockets a-b and c-d keep x, z2, y, z1 in tour order");
}

void check_disconnected() {
    {
        std::vector<std::pair<std::size_t, std::size_t>> edges;
        std::vector<std::vector<std::size_t>> rot(30);
        for (std::size_t c = 0; c < 6; ++c)
            for (std::size_t i = 0; i + 1 < 5; ++i) {
                std::size_t a = 5 * c + i;
                rot[a].push_back(edges.size());
                rot[a + 1].push_back(edges.size());
                edges.push_back({a, a + 1});
            }
        EmbeddedPlanarGraph g(30, std::move(edges), rot);
        auto part = planar_separator(g);
        verify_partition(g, part);
        std::size_t nd = 0;
        for (SepPart p : part)
            if (p == SepPart::D)
                ++nd;
        assert(nd == 0 && "[LT79 tex 360-365]: light components pack with D = ∅");
        verify_decomposition(g, build_separator_decomposition(g));
    }
    {
        std::vector<std::pair<std::size_t, std::size_t>> edges;
        std::vector<std::vector<std::size_t>> rot(60);
        for (std::size_t i = 0; i + 1 < 50; ++i) {
            rot[i].push_back(edges.size());
            rot[i + 1].push_back(edges.size());
            edges.push_back({i, i + 1});
        }
        for (std::size_t i = 50; i + 1 < 60; ++i) {
            rot[i].push_back(edges.size());
            rot[i + 1].push_back(edges.size());
            edges.push_back({i, i + 1});
        }
        EmbeddedPlanarGraph g(60, std::move(edges), rot);
        auto part = planar_separator(g);
        verify_partition(g, part);
        for (std::size_t v = 50; v < 60; ++v)
            assert(part[v] != SepPart::D && "[LT79 tex 378-380]: D lies in one component");
        verify_decomposition(g, build_separator_decomposition(g));
    }
    {
        std::vector<std::pair<std::size_t, std::size_t>> edges;
        std::vector<std::vector<std::size_t>> rot(59);
        auto add = [&](std::size_t a, std::size_t b) {
            rot[a].push_back(edges.size());
            rot[b].push_back(edges.size());
            edges.push_back({a, b});
        };
        std::size_t next = 1;
        std::vector<std::size_t> l1v, l3v;
        for (int i = 0; i < 14; ++i) {
            l1v.push_back(next);
            add(0, next++);
        }
        std::size_t x = next++;
        add(l1v[0], x);
        for (int i = 0; i < 14; ++i) {
            l3v.push_back(next);
            add(x, next++);
        }
        std::size_t y = next++;
        add(l3v[0], y);
        for (int i = 0; i < 13; ++i)
            add(y, next++);
        assert(next == 44 &&
               "fixture: vertex 0, its 14 new neighbours, x, x's 14 new neighbours, y and "
               "y's 13 new neighbours number 1 + 14 + 1 + 14 + 1 + 13 = 44 vertices");
        for (std::size_t c = 0; c < 3; ++c) {
            for (std::size_t i = 0; i + 1 < 5; ++i)
                add(next + i, next + i + 1);
            next += 5;
        }
        assert(next == 59 &&
               "fixture: three 5-vertex paths bring the graph to 44 + 15 = 59 vertices");
        EmbeddedPlanarGraph g(59, std::move(edges), rot);
        auto part = planar_separator(g);
        verify_partition(g, part);
        verify_decomposition(g, build_separator_decomposition(g));
    }
}

void check_induced_subgraph() {
    auto g = grid_graph(4);
    std::vector<std::size_t> nodes = {0, 1, 2, 4, 5, 6, 9, 10};
    std::vector<std::size_t> ids;
    EmbeddedPlanarGraph sub = g.induced(nodes, &ids);
    assert(sub.num_vertices() == nodes.size() &&
           "[C91 §3.4 tex 304]: the induced subgraph keeps exactly the chosen nodes");
    assert(ids == nodes && "[C91 §3.4 tex 304]: the induced subgraph maps its vertices back to the "
                           "chosen nodes in order");

    std::size_t expect = 0;
    for (std::size_t e = 0; e < g.num_edges(); ++e) {
        bool u_in = std::find(nodes.begin(), nodes.end(), g.edge_u(e)) != nodes.end();
        bool v_in = std::find(nodes.begin(), nodes.end(), g.edge_v(e)) != nodes.end();
        if (u_in && v_in)
            ++expect;
    }
    assert(sub.num_edges() == expect &&
           "[C91 §3.4 tex 304]: the induced subgraph keeps exactly the edges joining "
           "two chosen nodes");
    run_family(sub);
}

}

int main(int argc, char** argv) {
    std::vector<chazelle::test::TestCase> cases{
        {"step9-scans-both-cycles", check_step9_scans_both_cycles},
        {"light-middle-skips-cycle", check_light_middle_skips_cycle},
        {"step6-walks-around-the-tree", check_step6_walks_around_the_tree},
        {"disconnected", check_disconnected},
        {"induced-subgraph", check_induced_subgraph},
        {"step8-root-cycle", check_step8_root_cycle},
        {"root-leaves-cycle", check_root_leaves_cycle},
        {"cycle-below-root-children", check_cycle_below_root_children},
        {"rotation-starts-at-least-dart", check_rotation_starts_at_least_dart},
        {"step9-tree-path-ends-on-current-edge", check_step9_tree_path_ends_on_current_edge},
        {"step8-equal-side-costs", check_step8_equal_side_costs},
        {"step8-edge-and-middle-slab", check_step8_edge_and_middle_slab},
        {"step9-inside-triangle-with-cycle-side", check_step9_inside_triangle_with_cycle_side},
        {"step9-y-on-cycle", check_step9_y_on_cycle},
        {"step9-equal-inside-costs", check_step9_equal_inside_costs},
        {"step9-walk-stops-above-an-end", check_step9_walk_stops_above_an_end}};
    for (std::size_t k : {1u, 2u, 3u, 4u, 5u, 7u, 10u, 16u, 25u, 31u})
        cases.push_back({"grid-" + std::to_string(k), [=] { run_family(grid_graph(k)); }});
    for (std::size_t n : {1u, 2u, 3u, 5u, 17u, 100u, 501u})
        cases.push_back({"path-" + std::to_string(n), [=] { run_family(path_graph(n)); }});
    for (std::size_t n : {3u, 4u, 9u, 64u, 200u})
        cases.push_back({"cycle-" + std::to_string(n), [=] { run_family(cycle_graph(n)); }});
    for (unsigned seed = 0; seed < 50; ++seed)
        cases.push_back({"random-tree-" + std::to_string(seed),
                         [=] { run_family(random_tree(200 + 13 * seed, seed)); }});
    for (unsigned seed = 0; seed < 8; ++seed)
        cases.push_back({"large-random-tree-" + std::to_string(seed),
                         [=] { run_family(random_tree(2000 + 313 * seed, seed ^ 0xbeefu)); }});
    for (std::size_t n : {4u, 5u, 10u, 100u, 333u})
        cases.push_back({"wheel-" + std::to_string(n), [=] { run_family(wheel_graph(n)); }});
    for (unsigned seed = 0; seed < 30; ++seed)
        cases.push_back({"diag-grid-" + std::to_string(seed),
                         [=] { run_family(diag_grid_graph(6 + seed % 20, seed)); }});
    return chazelle::test::run_cases(argc, argv, cases);
}
