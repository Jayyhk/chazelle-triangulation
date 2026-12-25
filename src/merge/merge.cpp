#include "merge.h"
#include "conformality.h"
#include "fusion.h"
#include "granularity.h"

namespace chazelle {

void assert_merge_preconditions([[maybe_unused]] const MergeInput& input) {
#ifndef NDEBUG
    assert(input.first_curve != nullptr && input.second_curve != nullptr &&
           "[C91 §3]: merge requires two polygonal curves");
    assert(input.first_submap != nullptr && input.second_submap != nullptr &&
           "[C91 §3]: merge requires two submaps");

    assert(input.first_curve->num_vertices() >= 2 && "[C91 §3]: C₁ must have ≥ 2 vertices");
    assert(input.second_curve->num_vertices() >= 2 && "[C91 §3]: C₂ must have ≥ 2 vertices");

    {
        const auto& first_curve_end =
            input.first_curve->vertex(input.first_curve->num_vertices() - 1);
        const auto& second_curve_start = input.second_curve->vertex(0);
        assert(first_curve_end.index == second_curve_start.index &&
               "[C91 §3 tex 160]: C₁ ∩ C₂ must be a vertex of P "
               "(last of C₁ = first of C₂ by SoS .index)");
    }

#ifdef CHAZELLE_EXPENSIVE_ASSERTS
    input.first_submap->check_invariants(*input.first_curve);
    input.second_submap->check_invariants(*input.second_curve);
#endif

    assert(input.first_submap->is_conformal() && "[C91 §3]: S₁ must be conformal");
    assert(!input.first_submap->tree_decomposition().empty() &&
           "[C91 §2.4(iv)]: S₁ tree decomposition must be available");
    assert(input.second_submap->is_conformal() && "[C91 §3]: S₂ must be conformal");
    assert(!input.second_submap->tree_decomposition().empty() &&
           "[C91 §2.4(iv)]: S₂ tree decomposition must be available");
#ifdef CHAZELLE_EXPENSIVE_ASSERTS
    assert(input.first_submap->is_granular(input.first_granularity, *input.first_curve) &&
           "[C91 §3]: S₁ must be γ₁-granular");
    assert(input.second_submap->is_granular(input.second_granularity, *input.second_curve) &&
           "[C91 §3]: S₂ must be γ₂-granular");
#endif

    assert(input.first_ray_shooter && input.second_ray_shooter && input.first_arc_cutter &&
           input.second_arc_cutter &&
           "[C91 §3.0 tex 166-170]: all four per-submap oracles required");

    assert(input.first_piece_count_bound >= 1 && input.second_piece_count_bound >= 1 &&
           input.first_piece_granularity >= 1 && input.second_piece_granularity >= 1 &&
           "[C91 §3.0(ii) tex 170]: arc-cutter bounds g(γᵢ), h(γᵢ) required");

    assert(input.first_granularity <= input.second_granularity && "[C91 §3]: γ₁ ≤ γ₂");
    assert(input.granularity >= input.second_granularity && "[C91 §3]: target γ ≥ γ₂");
#endif
}

static void fuse_both_directions(Submap& submap, const MergeInput& input, const Polygon& curve) {
    FusionState first_pass;
    first_pass.junction_at_end = true;
    fuse_submaps(first_pass, *input.first_submap, *input.first_curve, *input.second_submap,
                 *input.second_curve, *input.first_ray_shooter, *input.second_ray_shooter);

    FusionState second_pass;
    second_pass.junction_at_end = false;
    fuse_submaps(second_pass, *input.second_submap, *input.second_curve, *input.first_submap,
                 *input.first_curve, *input.second_ray_shooter, *input.first_ray_shooter);

    rebuild_submap(submap, curve, *input.first_submap, *input.first_curve, *input.second_submap,
                   *input.second_curve, first_pass, second_pass);
    if (input.restoration_work) {
        input.restoration_work->fusion_endpoint_turns_at_companion +=
            first_pass.endpoint_turns_at_companion + second_pass.endpoint_turns_at_companion;
        input.restoration_work->fusion_endpoint_turns_at_chord_end +=
            first_pass.endpoint_turns_at_chord_end + second_pass.endpoint_turns_at_chord_end;
    }
#ifndef NDEBUG
    {
        auto real_chords = [](const Submap& s) {
            std::size_t count = 0;
            for (std::size_t ci = 0; ci < s.num_chords(); ++ci)
                if (!s.chord(ci).dead && !s.chord(ci).is_null_length)
                    ++count;
            return count;
        };
        assert(submap.num_live_nodes() <=
                   4 * (real_chords(*input.first_submap) + real_chords(*input.second_submap)) + 9 &&
               "[C91 §3.1 tex 179, tex 224, tex 267]: each enumerated point a_0..a_{m+1} of S1 "
               "and S2 adds at most two fused chord ends, so the fused map has at most "
               "2((m1+2)+(m2+2))+1 regions, with m_i at most twice S_i's real chords");
    }
#endif
#ifdef CHAZELLE_EXPENSIVE_ASSERTS
    assert(fused_map_holds_junction_chords(submap, curve, input.first_curve->num_vertices() - 1) &&
           "[C91 §3.1 tex 179, tex 224, tex 238]: S holds the chord of every vertex of ∂C "
           "resulting from the duplication of C1 ∩ C2");
#endif
}

static void restore_conformality(Submap& submap, const MergeInput& input, const Polygon& curve) {
    const ConformalityOracles oracles{
        .first_submap = input.first_submap,
        .second_submap = input.second_submap,
        .first_curve = input.first_curve,
        .second_curve = input.second_curve,
        .first_ray_shooter = input.first_ray_shooter,
        .second_ray_shooter = input.second_ray_shooter,
        .first_arc_cutter = input.first_arc_cutter,
        .second_arc_cutter = input.second_arc_cutter,
        .first_piece_count_bound = input.first_piece_count_bound,
        .second_piece_count_bound = input.second_piece_count_bound,
        .first_piece_granularity = input.first_piece_granularity,
        .second_piece_granularity = input.second_piece_granularity,
        .work = input.restoration_work,
    };
    restore_conformality(submap, curve, oracles);
}

static void maintain_granularity(Submap& submap, const MergeInput& input, const Polygon& curve) {
    enforce_granularity(submap, curve, input.granularity);

    submap.normalize(curve);

    assert(submap.is_conformal() && "[C91 Lemma 3.5 tex 279]: merge output must be conformal");
    assert(submap.is_granular(input.granularity, curve) &&
           "[C91 Lemma 3.5 tex 279]: merge output must be γ-granular");
    assert(!submap.tree_decomposition().empty() &&
           "[C91 §2.4(iv) tex 139]: normal form includes the tree "
           "decomposition");
}

MergeResult merge(const MergeInput& input) {
    assert_merge_preconditions(input);

    MergeResult result(Polygon(*input.first_curve, *input.second_curve));

    fuse_both_directions(result.submap, input, result.curve);
    restore_conformality(result.submap, input, result.curve);
#ifdef CHAZELLE_EXPENSIVE_ASSERTS
    assert(fused_map_holds_junction_chords(result.submap, result.curve,
                                           input.first_curve->num_vertices() - 1) &&
           "[C91 §2.1 tex 72, §3.1 tex 224, §3.2 tex 240]: restoration only adds chords, so every "
           "vertex of ∂C at the junction still carries its chord, the inside pair its null chord");
#endif
    assert(result.submap.is_semigranular(input.second_granularity) &&
           "[C91 §3.3 tex 276]: restoration removes no exit chord, so no arc has more than "
           "γ₂ edges and S is γ₂-semigranular");
    maintain_granularity(result.submap, input, result.curve);

    return result;
}

}
