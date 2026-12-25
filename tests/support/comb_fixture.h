#pragma once

#include "map_checks.h"
#include "merge/conformality.h"
#include "merge/fusion.h"
#include "merge/granularity.h"
#include "oracles.h"
#include "pipeline_fixtures.h"
#include "polygon/polygon.h"
#include "submap/submap.h"

#include <algorithm>
#include <cassert>
#include <initializer_list>
#include <vector>

namespace chazelle::test {

inline std::vector<Point> comb_vertices() {
    return {{0, 0, 0},     {2, 20, 1},   {4, 6, 2},   {6, 24, 3}, {8, 4, 4},
            {10, 22, 5},   {12, 5, 6},   {14, 26, 7}, {16, 2, 8}, {18, 23, 9},
            {20, 4.5, 10}, {22, 25, 11}, {24, 1, 12}};
}

inline Polygon comb_curve() {
    return Polygon(comb_vertices());
}

inline Polygon comb_first_curve() {
    return comb_curve().subchain(0, 8);
}

inline Polygon comb_second_curve() {
    return comb_curve().subchain(7, 6);
}

inline Submap comb_input(const Polygon& poly, std::initializer_list<std::size_t> tags) {
    Submap s = visibility_submap(poly, [&](const Chord& c) {
        return !c.is_null_length && std::find(tags.begin(), tags.end(), c.y_tag) != tags.end() &&
               !chord_runs_through_infinity(poly, c);
    });
    s.normalize(poly);
    assert_geometric_submap(s, poly);
    assert(s.is_conformal() && "[C91 §3 tex 160]: the merge inputs S1 and S2 are conformal");
    return s;
}

struct CombFixture {
    Polygon curve, first_curve, second_curve;
    Submap first_submap, second_submap;
    Submap submap;
    CombFixture()
        : curve(comb_curve()), first_curve(comb_first_curve()), second_curve(comb_second_curve()),
          first_submap(comb_input(first_curve, {2, 6})),
          second_submap(comb_input(second_curve, {10})) {
        const ArcRayShooter first_ray_shooter(&first_curve), second_ray_shooter(&second_curve);
        FusionState into_second;
        into_second.junction_at_end = true;
        fuse_submaps(into_second, first_submap, first_curve, second_submap, second_curve,
                     first_ray_shooter, second_ray_shooter);
        FusionState into_first;
        into_first.junction_at_end = false;
        fuse_submaps(into_first, second_submap, second_curve, first_submap, first_curve,
                     second_ray_shooter, first_ray_shooter);
        rebuild_submap(submap, curve, first_submap, first_curve, second_submap, second_curve,
                       into_second, into_first);
        assert_geometric_submap(submap, curve);
        assert(submap.num_chords() == 7 && submap.num_arcs() == 14 && submap.start_arc == 13 &&
               submap.end_arc == 1 &&
               "[C91 §3.1 tex 224]: the fusion keeps the five chords of the minima v2, v6 and "
               "v10 and adds the two chords of the junction maximum v7");
    }
};

struct CombRig {
    CombFixture fx;
    ArcRayShooter first_ray_shooter, second_ray_shooter;
    GeomArcCutter first_arc_cutter, second_arc_cutter;
    ConformalityOracles oracles;

    explicit CombRig(std::size_t piece_len = 1)
        : first_ray_shooter(&fx.first_curve), second_ray_shooter(&fx.second_curve),
          first_arc_cutter(&fx.first_curve, piece_len),
          second_arc_cutter(&fx.second_curve, piece_len) {
        oracles.first_submap = &fx.first_submap;
        oracles.second_submap = &fx.second_submap;
        oracles.first_curve = &fx.first_curve;
        oracles.second_curve = &fx.second_curve;
        oracles.first_ray_shooter = &first_ray_shooter;
        oracles.second_ray_shooter = &second_ray_shooter;
        oracles.first_arc_cutter = &first_arc_cutter;
        oracles.second_arc_cutter = &second_arc_cutter;
        oracles.first_piece_count_bound = 64;
        oracles.second_piece_count_bound = 64;
        oracles.first_piece_granularity = 64;
        oracles.second_piece_granularity = 64;
    }
};

struct GranularComb {
    CombFixture fx;
    ArcRayShooter first_ray_shooter, second_ray_shooter;
    SafeArcCutter first_arc_cutter, second_arc_cutter;
    std::size_t granularity = 0;

    GranularComb()
        : first_ray_shooter(&fx.first_curve), second_ray_shooter(&fx.second_curve),
          first_arc_cutter(&fx.first_curve, 64), second_arc_cutter(&fx.second_curve, 64) {
        ConformalityOracles o;
        o.first_submap = &fx.first_submap;
        o.second_submap = &fx.second_submap;
        o.first_curve = &fx.first_curve;
        o.second_curve = &fx.second_curve;
        o.first_ray_shooter = &first_ray_shooter;
        o.second_ray_shooter = &second_ray_shooter;
        o.first_arc_cutter = &first_arc_cutter;
        o.second_arc_cutter = &second_arc_cutter;
        o.first_piece_count_bound = 64;
        o.second_piece_count_bound = 64;
        o.first_piece_granularity = 64;
        o.second_piece_granularity = 64;
        restore_conformality(fx.submap, fx.curve, o);

        granularity = max_region_weight(fx.submap);
        enforce_granularity(fx.submap, fx.curve, granularity);
        fx.submap.normalize(fx.curve);
        assert_geometric_submap(fx.submap, fx.curve);
    }
};
}
