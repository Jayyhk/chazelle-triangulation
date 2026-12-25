#pragma once

#include "../merge/conformality.h"
#include "../submap/chord_inventory.h"
#include "bounded_regions.h"
#include "region_boundary.h"
#include "up_phase.h"

namespace chazelle {

struct DownPhaseResult {
    Submap visibility_map;
    RegionCompletionWork completion_work;
    std::size_t refinement_rounds = 0;
    std::size_t region_boundaries = 0;
    std::size_t chordless_merge_inputs = 0;
};

struct RegionChord {
    PendingChord chord;
    std::size_t first_arc;
    std::size_t second_arc;
    std::size_t first_rank = NONE;
    std::size_t second_rank = NONE;
};

std::vector<RegionChord> extract_region_chords(const UpPhase& up_phase, const Polygon& curve,
                                               const Submap& submap, std::size_t region,
                                               const RegionBoundary& boundary,
                                               const Polygon& canonical_curve,
                                               const Submap& canonical_submap);

std::vector<NullExitPosition> null_exit_positions(const Submap& coarse, std::size_t region,
                                                  const RegionBoundary& boundary,
                                                  const Polygon& rstar, const Polygon& original,
                                                  std::size_t* at_opening = nullptr);

Submap refine_visibility_submap(const UpPhase& up_phase, const Polygon& curve, const Submap& submap,
                                std::size_t grade, RestorationWork* restoration_work = nullptr);

DownPhaseResult compute_visibility_map(const UpPhase& up_phase, std::size_t grade,
                                       std::size_t chain_index);

DownPhaseResult compute_visibility_map(const UpPhase& up_phase);

}
