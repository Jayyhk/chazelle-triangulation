#pragma once

#include "../polygon/perturbation.h"
#include "../polygon/polygon.h"
#include "../submap/submap.h"
#include "oracle.h"

#include <cstddef>
#include <vector>

namespace chazelle {

struct ArcSource {
    bool on_first_curve = true;
    std::size_t input_arc = NONE;
};

std::vector<ArcSource> identify_arc_sources(const Submap& submap, const Polygon& curve,
                                            const Submap& first_submap, const Polygon& first_curve,
                                            const Submap& second_submap,
                                            const Polygon& second_curve);

struct CycleArc {
    std::size_t arc = NONE;

    bool is_zero_length = false;
};

struct FusedRegionCycle {
    static constexpr std::size_t MAX_ARCS = 20;
    CycleArc arcs[MAX_ARCS];
    std::size_t count = 0;
};

FusedRegionCycle fused_region_cycle(const Submap& submap, const Polygon& curve, std::size_t region,
                                    const std::vector<std::size_t>& arcs_of_region);

struct NullExitPosition {
    std::size_t before_edge = NONE;
    SymbolicY before_y{};
    std::size_t after_edge = NONE;
    SymbolicY after_y{};
};

struct RestorationWork {
    std::size_t renamed_region_chord_queries = 0;
    std::size_t plain_tip_ends[2] = {0, 0};
    std::size_t valley_start_tip_with_b = 0;
    std::size_t valley_start_tip_without_b = 0;
    std::size_t valley_end_tip = 0;
    std::size_t peak_tip = 0;
    std::size_t junction_start_ends = 0;
    std::size_t same_arc_insertions = 0;
    std::size_t same_arc_start_turnaround = 0;
    std::size_t same_arc_end_turnaround = 0;
    std::size_t connector_interior_ends = 0;
    std::size_t self_exit_chords = 0;
    std::size_t flat_exit_edges = 0;
    std::size_t self_chords_in_rstar_map = 0;
    std::size_t self_chords_kept = 0;
    bool brute_force_pieces = false;
    std::size_t piece_misses_at_tip_outer_copy = 0;
    std::size_t points_seen_only_from_a2 = 0;
    std::size_t brute_force_span_pairs = 0;
    std::size_t single_connector_arcs = 0;
    std::size_t null_exit_splits = 0;
    std::size_t null_exits_at_opening = 0;
    std::size_t null_exit_splits_at_opening = 0;
    std::size_t fusion_endpoint_turns_at_companion = 0;
    std::size_t fusion_endpoint_turns_at_chord_end = 0;
    std::size_t shots_at_peak_tip_outer_copy = 0;
    std::size_t shots_at_peak_tip_outer_copy_other_end_out = 0;
    std::size_t shared_piece_vertices = 0;
    std::size_t tip_partner_ends = 0;
    std::size_t tip_partner_ends_other_in = 0;
    std::size_t tip_partner_piece_choices = 0;
    std::size_t found_at_shared_piece_start = 0;
    std::size_t spans_ending_at_junction = 0;
};

struct FusedShootContext {
    const Submap* submap = nullptr;
    const Polygon* curve = nullptr;
    const Polygon* first_curve = nullptr;
    const Polygon* second_curve = nullptr;
    const RayShootingOracle* first_ray_shooter = nullptr;
    const RayShootingOracle* second_ray_shooter = nullptr;
    const std::vector<ArcSource>* arc_sources = nullptr;
    RestorationWork* work = nullptr;
};

RayHit local_shoot_fused(Point p, const SymbolicY& p_y, Side direction,
                         const FusedRegionCycle& cycle, const FusedShootContext& ctx,
                         bool require_hit = true, std::size_t source_edge_c = NONE);

struct VisiblePoint {
    bool found = false;

    std::size_t p_table_arc = NONE;
    std::size_t p_edge = NONE;
    Side p_side = LEFT;
    Exact p_x = 0.0;
    SymbolicY y{};

    std::size_t q_table_arc = NONE;
    std::size_t q_edge = NONE;
    Side q_side = LEFT;
    Exact q_x = 0.0;
};

struct ConformalityOracles {
    const Submap* first_submap = nullptr;
    const Submap* second_submap = nullptr;
    const Polygon* first_curve = nullptr;
    const Polygon* second_curve = nullptr;
    const RayShootingOracle* first_ray_shooter = nullptr;
    const RayShootingOracle* second_ray_shooter = nullptr;
    const ArcCuttingOracle* first_arc_cutter = nullptr;
    const ArcCuttingOracle* second_arc_cutter = nullptr;

    std::size_t first_piece_count_bound = 0;
    std::size_t second_piece_count_bound = 0;
    std::size_t first_piece_granularity = 0;
    std::size_t second_piece_granularity = 0;

    RestorationWork* work = nullptr;
};

VisiblePoint find_visible_point(const Submap& submap, const Polygon& curve, std::size_t region,
                                std::size_t A1, std::size_t A2, const FusedRegionCycle& cycle,
                                const std::vector<ArcSource>& arc_sources,
                                const ConformalityOracles& oracles);

void restore_conformality(Submap& submap, const Polygon& curve, const ConformalityOracles& oracles);

void restore_conformality(Submap& submap, const Polygon& curve,
                          const RayShootingOracle& ray_shooter, const ArcCuttingOracle& arc_cutter,
                          std::size_t piece_count_bound, std::size_t piece_granularity);

void restore_conformality(Submap& submap, const Polygon& curve,
                          const RayShootingOracle& ray_shooter, const ArcCuttingOracle& arc_cutter,
                          std::size_t piece_count_bound, std::size_t piece_granularity,
                          const std::vector<std::size_t>& chord_edges,
                          RestorationWork* work = nullptr,
                          const std::vector<NullExitPosition>& null_exits = {});
}
