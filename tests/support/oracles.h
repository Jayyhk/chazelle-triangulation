#pragma once

#include "merge/merge.h"
#include "merge/oracle.h"
#include "pipeline_fixtures.h"
#include "polygon/polygon.h"
#include "submap/submap.h"

#include <algorithm>
#include <cassert>
#include <memory>
#include <utility>
#include <vector>

namespace chazelle::test {

inline Submap chordless_submap(const Polygon& curve) {
    Submap submap;
    submap.add_node();
    submap.start_vertex = 0;
    submap.end_vertex = curve.num_vertices() - 1;
    Arc arc{};
    arc.first_edge = 0;
    arc.last_edge = 0;
    arc.first_side = LEFT;
    arc.last_side = RIGHT;
    arc.region_node = 0;
    arc.edge_count = 2 * curve.num_edges();
    [[maybe_unused]] const std::size_t only_arc = submap.add_arc(arc);
    assert(submap.start_arc == only_arc && submap.end_arc == only_arc &&
           "[C91 §2.4(iii) tex 138]: the single arc passes through both endpoints of C");
    submap.build_tree_decomposition();
    assert_geometric_submap(submap, curve);
    return submap;
}

inline Subarc full_subarc(const Polygon& curve, std::size_t first, Side side, std::size_t last) {
    return Subarc{first,
                  side,
                  last,
                  side,
                  symbolic_y_of(curve.vertex(side == LEFT ? first : first + 1)),
                  symbolic_y_of(curve.vertex(side == LEFT ? last + 1 : last))};
}

inline void set_cut_endpoints(const Polygon& curve, const Subarc& target,
                              std::vector<ArcPiece>& pieces) {
    for (auto& p : pieces) {
        auto full =
            full_subarc(curve, p.subarc.first_edge, p.subarc.first_side, p.subarc.last_edge);
        p.subarc.first_y = full.first_y;
        p.subarc.last_y = full.last_y;
    }
    assert(!pieces.empty() &&
           "[C91 §3 tex 170]: the arc-cutter subdivides a subarc into at least one "
           "piece");
    pieces.front().subarc.first_y = target.first_y;
    pieces.back().subarc.last_y = target.last_y;
}

inline MergeInput merge_input(const Polygon& first_curve, const Polygon& second_curve,
                              const Submap& first_submap, const Submap& second_submap,
                              std::size_t first_granularity, std::size_t second_granularity,
                              std::size_t granularity, const RayShootingOracle& first_ray_shooter,
                              const RayShootingOracle& second_ray_shooter,
                              const ArcCuttingOracle& first_arc_cutter,
                              const ArcCuttingOracle& second_arc_cutter,
                              std::size_t piece_count_bound, std::size_t piece_granularity) {
    MergeInput input;
    input.first_curve = &first_curve;
    input.second_curve = &second_curve;
    input.first_submap = &first_submap;
    input.second_submap = &second_submap;
    input.first_granularity = first_granularity;
    input.second_granularity = second_granularity;
    input.granularity = granularity;
    input.first_ray_shooter = &first_ray_shooter;
    input.second_ray_shooter = &second_ray_shooter;
    input.first_arc_cutter = &first_arc_cutter;
    input.second_arc_cutter = &second_arc_cutter;
    input.first_piece_count_bound = piece_count_bound;
    input.second_piece_count_bound = piece_count_bound;
    input.first_piece_granularity = piece_granularity;
    input.second_piece_granularity = piece_granularity;
    return input;
}

struct ArcRayShooter : RayShootingOracle {
    const Polygon* input_curve;
    explicit ArcRayShooter(const Polygon* c) : input_curve(c) {}
    ArcRayShooter(const Submap&, const Polygon& c, std::size_t) : input_curve(&c) {}

    static bool crossing_x(const Polygon& curve, std::size_t e, const SymbolicY& sy, Exact* x) {
        return edge_crossing_x(curve, e, sy, x);
    }

    RayHit shoot(Point p, Side dir, std::size_t, const Subarc& target,
                 SourceOffset source_offset = SOURCE_OFFSET_NONE) const override {
        const SymbolicY sy{p.y, p.index};
        ArcSideRange ranges[3];
        const std::size_t nl =
            subarc_side_ranges(target, 0, input_curve->num_vertices() - 1, ranges);
        RayHit best;
        Exact best_d = 0.0;
        for (std::size_t g = 0; g < nl; ++g) {
            for (std::size_t e = ranges[g].first_edge; e <= ranges[g].last_edge; ++e) {
                Exact x;
                if (!edge_crossing_x(*input_curve, e, sy, &x))
                    continue;

                if (!subarc_contains_point(target, *input_curve, e, ranges[g].side, sy, 0,
                                           input_curve->num_vertices() - 1))
                    continue;
                const auto ed = input_curve->edge(e);
                const bool asc = point_y_below(input_curve->vertex(ed.start_idx),
                                               input_curve->vertex(ed.end_idx));
                const Side minus_x = asc ? LEFT : RIGHT;
                const Side struck = dir == RIGHT ? minus_x : (minus_x == LEFT ? RIGHT : LEFT);
                const Exact d = dir == RIGHT ? x - p.x : p.x - x;
                const bool wrapped =
                    d < 0.0 ||
                    (d == 0.0 && !perturbed_hit_forward(*input_curve, sy, dir, source_offset, e));
                const bool better =
                    !best.hit ||
                    (wrapped != best.wrapped
                         ? !wrapped
                         : (d != best_d ? d < best_d
                                        : ray_contact_precedes(*input_curve, sy, dir, e, struck,
                                                               best.edge, best.side)));
                if (better) {
                    best = RayHit{true, x, p.y, e, struck, wrapped, NONE};
                    best_d = d;
                }
            }
        }
        return best;
    }
};

struct GeomArcCutter : ArcCuttingOracle {
    const Polygon* input_curve;
    std::size_t piece_len;
    mutable std::vector<std::unique_ptr<Polygon>> curves;
    mutable std::vector<std::unique_ptr<Submap>> submaps;

    GeomArcCutter(const Polygon* ci, std::size_t pl) : input_curve(ci), piece_len(pl) {}

    std::vector<ArcPiece> cut(std::size_t arc_idx, const Subarc& target) const override {
        if (target.first_side != target.last_side ||
            (target.first_side == LEFT && target.first_edge > target.last_edge) ||
            (target.first_side == RIGHT && target.first_edge < target.last_edge)) {
            ArcSideRange ranges[3];
            std::size_t nl = subarc_side_ranges(target, 0, input_curve->num_vertices() - 1, ranges);
            std::vector<ArcPiece> out;
            for (std::size_t g = 0; g < nl; ++g) {
                Subarc subarc_on_side =
                    (ranges[g].side == LEFT)
                        ? Subarc{ranges[g].first_edge, LEFT, ranges[g].last_edge, LEFT}
                        : Subarc{ranges[g].last_edge, RIGHT, ranges[g].first_edge, RIGHT};
                subarc_on_side = full_subarc(*input_curve, subarc_on_side.first_edge,
                                             subarc_on_side.first_side, subarc_on_side.last_edge);
                if (g == 0)
                    subarc_on_side.first_y = target.first_y;
                if (g + 1 == nl)
                    subarc_on_side.last_y = target.last_y;
                auto pieces = cut(arc_idx, subarc_on_side);
                out.insert(out.end(), pieces.begin(), pieces.end());
            }
            set_cut_endpoints(*input_curve, target, out);
            return out;
        }
        const Side s = target.first_side;
        const std::size_t lo = std::min(target.first_edge, target.last_edge);
        const std::size_t hi = std::max(target.first_edge, target.last_edge);

        const std::size_t first_e = target.first_edge;
        const std::size_t last_e = target.last_edge;

        const bool first_partial = !symbolic_y_equal(
            target.first_y, symbolic_y_of(input_curve->vertex(first_e + (s == RIGHT))));
        const bool last_partial = !symbolic_y_equal(
            target.last_y, symbolic_y_of(input_curve->vertex(last_e + (s == LEFT))));
        const bool low_partial = (s == LEFT) ? first_partial : last_partial;
        const bool high_partial = (s == LEFT) ? last_partial : first_partial;

        std::size_t mlo = lo + (low_partial ? 1 : 0);
        std::size_t mhi_p1 = hi + 1 - (high_partial ? 1 : 0);

        auto boundary_piece = [&](std::size_t e) {
            ArcPiece p;
            p.subarc = Subarc{e, s, e, s};
            p.is_boundary_piece = true;
            return p;
        };
        auto middle_piece = [&](std::size_t a, std::size_t b) {
            std::vector<Point> vs;
            for (std::size_t v = a; v <= b + 1; ++v)
                vs.push_back(input_curve->vertex(v));
            curves.push_back(std::make_unique<Polygon>(std::move(vs)));
            submaps.push_back(std::make_unique<Submap>(chordless_submap(*curves.back())));
            ArcPiece p;
            p.subarc = (s == LEFT) ? Subarc{a, s, b, s} : Subarc{b, s, a, s};
            p.curve = curves.back().get();
            p.submap = submaps.back().get();
            return p;
        };

        std::vector<std::size_t> chunk_lo, chunk_hi;
        for (std::size_t a = mlo; a < mhi_p1; a += piece_len) {
            chunk_lo.push_back(a);
            chunk_hi.push_back(std::min(a + piece_len - 1, mhi_p1 - 1));
        }

        std::vector<ArcPiece> out;
        if (lo == hi && low_partial && high_partial) {
            out.push_back(boundary_piece(lo));
            set_cut_endpoints(*input_curve, target, out);
            return out;
        }
        if (s == LEFT) {
            if (low_partial)
                out.push_back(boundary_piece(lo));
            for (std::size_t k = 0; k < chunk_lo.size(); ++k)
                out.push_back(middle_piece(chunk_lo[k], chunk_hi[k]));
            if (high_partial)
                out.push_back(boundary_piece(hi));
        } else {
            if (high_partial)
                out.push_back(boundary_piece(hi));
            for (std::size_t k = chunk_lo.size(); k-- > 0;)
                out.push_back(middle_piece(chunk_lo[k], chunk_hi[k]));
            if (low_partial)
                out.push_back(boundary_piece(lo));
        }
        set_cut_endpoints(*input_curve, target, out);
        return out;
    }
};

struct SafeArcCutter : ArcCuttingOracle {
    const Polygon* input_curve;
    std::size_t piece_len;
    mutable std::vector<std::unique_ptr<Polygon>> curves;
    mutable std::vector<std::unique_ptr<Submap>> submaps;
    bool full_maps = false;

    SafeArcCutter(const Polygon* ci, std::size_t pl, bool full = false)
        : input_curve(ci), piece_len(pl), full_maps(full) {}

    std::vector<ArcPiece> cut_side_range(const Subarc& leg, bool target_first,
                                         bool target_last) const {
        const Side s = leg.first_side;
        const std::size_t lo = std::min(leg.first_edge, leg.last_edge);
        const std::size_t hi = std::max(leg.first_edge, leg.last_edge);
        const bool blo = (s == LEFT) ? target_first : target_last;
        const bool bhi = (s == LEFT) ? target_last : target_first;

        auto boundary_piece = [&](std::size_t e) {
            ArcPiece p;
            p.subarc = Subarc{e, s, e, s};
            p.is_boundary_piece = true;
            return p;
        };
        auto middle_piece = [&](std::size_t a, std::size_t b) {
            std::vector<Point> vs;
            for (std::size_t v = a; v <= b + 1; ++v)
                vs.push_back(input_curve->vertex(v));
            curves.push_back(std::make_unique<Polygon>(std::move(vs)));
            if (full_maps) {
                Submap full = build_full_visibility_map(*curves.back());
                full.normalize(*curves.back());
                submaps.push_back(std::make_unique<Submap>(std::move(full)));
            } else {
                submaps.push_back(std::make_unique<Submap>(chordless_submap(*curves.back())));
            }
            ArcPiece p;
            p.subarc = (s == LEFT) ? Subarc{a, s, b, s} : Subarc{b, s, a, s};
            p.curve = curves.back().get();
            p.submap = submaps.back().get();
            return p;
        };

        std::vector<ArcPiece> out;
        if (lo == hi && (blo || bhi)) {
            out.push_back(boundary_piece(lo));
            return out;
        }
        std::size_t mlo = lo + (blo ? 1 : 0);
        std::size_t mhi = hi - (bhi ? 1 : 0);
        std::vector<std::size_t> chunk_lo, chunk_hi;
        for (std::size_t a = mlo; a <= mhi; a += piece_len) {
            chunk_lo.push_back(a);
            chunk_hi.push_back(std::min(a + piece_len - 1, mhi));
        }
        if (s == LEFT) {
            if (blo)
                out.push_back(boundary_piece(lo));
            for (std::size_t k = 0; k < chunk_lo.size(); ++k)
                out.push_back(middle_piece(chunk_lo[k], chunk_hi[k]));
            if (bhi)
                out.push_back(boundary_piece(hi));
        } else {
            if (bhi)
                out.push_back(boundary_piece(hi));
            for (std::size_t k = chunk_lo.size(); k-- > 0;)
                out.push_back(middle_piece(chunk_lo[k], chunk_hi[k]));
            if (blo)
                out.push_back(boundary_piece(lo));
        }
        return out;
    }

    std::vector<ArcPiece> cut(std::size_t, const Subarc& target) const override {
        ArcSideRange ranges[3];
        std::size_t nl = subarc_side_ranges(target, 0, input_curve->num_vertices() - 1, ranges);
        std::vector<ArcPiece> out;
        for (std::size_t g = 0; g < nl; ++g) {
            Subarc subarc_on_side =
                (ranges[g].side == LEFT)
                    ? Subarc{ranges[g].first_edge, LEFT, ranges[g].last_edge, LEFT}
                    : Subarc{ranges[g].last_edge, RIGHT, ranges[g].first_edge, RIGHT};
            auto pieces = cut_side_range(subarc_on_side, g == 0, g + 1 == nl);
            out.insert(out.end(), pieces.begin(), pieces.end());
        }
        set_cut_endpoints(*input_curve, target, out);
        return out;
    }
};

struct ChordlessMerge {
    Polygon first_curve;
    Polygon second_curve;
    std::size_t input_granularity;
    Submap first_submap;
    Submap second_submap;
    ArcRayShooter first_ray_shooter;
    ArcRayShooter second_ray_shooter;
    SafeArcCutter first_arc_cutter;
    SafeArcCutter second_arc_cutter;

    ChordlessMerge(Polygon first, Polygon second, std::size_t granularity = 0)
        : first_curve(std::move(first)), second_curve(std::move(second)),
          input_granularity(granularity != 0
                                ? granularity
                                : 2 * std::max(first_curve.num_edges(), second_curve.num_edges())),
          first_submap(chordless_submap(first_curve)),
          second_submap(chordless_submap(second_curve)), first_ray_shooter(&first_curve),
          second_ray_shooter(&second_curve), first_arc_cutter(&first_curve, 64),
          second_arc_cutter(&second_curve, 64) {}

    MergeResult run(std::size_t granularity) const {
        return merge(merge_input(first_curve, second_curve, first_submap, second_submap,
                                 input_granularity, input_granularity, granularity,
                                 first_ray_shooter, second_ray_shooter, first_arc_cutter,
                                 second_arc_cutter, 64, 64));
    }
};
}
