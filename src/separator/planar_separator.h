#pragma once

#include "../common.h"

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace chazelle {

class EmbeddedPlanarGraph {
public:
    EmbeddedPlanarGraph(std::size_t num_vertices,
                        std::vector<std::pair<std::size_t, std::size_t>> edges,
                        const std::vector<std::vector<std::size_t>>& rotations);

    std::size_t num_vertices() const noexcept {
        return num_vertices_;
    }
    std::size_t num_edges() const noexcept {
        return edges_.size();
    }

    std::size_t edge_u(std::size_t e) const noexcept {
        return edges_[e].first;
    }
    std::size_t edge_v(std::size_t e) const noexcept {
        return edges_[e].second;
    }

    std::size_t half_to(std::size_t h) const noexcept {
        return (h & 1) ? edges_[h >> 1].first : edges_[h >> 1].second;
    }
    std::size_t half_origin(std::size_t h) const noexcept {
        return half_to(h ^ 1);
    }

    std::size_t rot_next(std::size_t h) const noexcept {
        return nxt_[h];
    }
    std::size_t rot_prev(std::size_t h) const noexcept {
        return prv_[h];
    }

    const std::vector<std::size_t>& incident_halves(std::size_t v) const noexcept {
        return rot_[v];
    }

    EmbeddedPlanarGraph induced(const std::vector<std::size_t>& nodes,
                                std::vector<std::size_t>* old_index) const;

private:
    std::size_t num_vertices_ = 0;
    std::vector<std::pair<std::size_t, std::size_t>> edges_;
    std::vector<std::size_t> nxt_, prv_;
    std::vector<std::vector<std::size_t>> rot_;
};

enum class SepPart : std::uint8_t { A = 0, B = 1, D = 2 };

struct SeparatorWork {
    std::size_t cycle_scans = 0;
    std::size_t scanned_edges = 0;
    std::size_t larger_side_edges = 0;
    std::size_t level0 = NONE, level2 = NONE;
    std::size_t reduced_vertices = 0, reduced_total = 0;
    std::vector<std::pair<std::size_t, std::size_t>> reduced_edges;
    std::vector<std::size_t> reduced_orig, reduced_parent;
    std::size_t step8_edge = NONE;
};

std::vector<SepPart> planar_separator(const EmbeddedPlanarGraph& g, SeparatorWork* work = nullptr);

std::vector<std::size_t> shrunken_rotation_at_x(const EmbeddedPlanarGraph& g, std::size_t root,
                                                std::size_t l0, std::size_t l2);

struct Step9TreePathCounts {
    std::size_t tree_path_rounds = 0;
    std::size_t z_is_traversal_origin = 0;
    std::size_t z_is_traversal_target = 0;
    std::size_t y_on_cycle = 0;
    std::size_t equal_inside_rounds = 0;
    std::size_t equal_inside_origin = NONE;
    std::size_t equal_inside_target = NONE;
    std::size_t cycle_side_rounds = 0;
    std::size_t cycle_side_via_second = 0;
    std::size_t cycle_side_first_drop = NONE;
    std::size_t cycle_side_first_keep = NONE;
};

struct Step9Cycle {
    std::vector<std::size_t> cycle;
    std::vector<bool> inside;
    std::size_t inside_cost = 0;
    std::size_t total = 0;
};

Step9Cycle step9_cycle_for_tree(const EmbeddedPlanarGraph& g, std::size_t root,
                                const std::vector<std::size_t>& parent, std::size_t v1,
                                std::size_t w1, Step9TreePathCounts* counts = nullptr);

struct SeparatorDecomposition {
    std::vector<std::size_t> subset;
    std::size_t num_subsets = 0;
    std::size_t dstar_size = 0;
};

SeparatorDecomposition build_separator_decomposition(const EmbeddedPlanarGraph& g);

}
