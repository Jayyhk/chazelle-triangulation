#include "region_boundary.h"
#include "../submap/boundary_geometry.h"
#include "../submap/chord_inventory.h"

#include <algorithm>
#include <bit>
#include <cassert>
#include <optional>
#include <utility>

namespace chazelle {

namespace {

Exact absolute(const Exact& value) {
    return value < 0 ? -value : value;
}

Point primary_vertex(const Point& vertex) {
    return {vertex.x, vertex.y - Exact{vertex.index} * Exact::infinitesimal(3), vertex.index};
}

Polygon concatenate(const std::vector<RegionBoundaryPiece>& pieces) {
    assert(!pieces.empty());
    Polygon result = pieces[0].curve;
    for (std::size_t i = 1; i < pieces.size(); ++i)
        result = Polygon(result, pieces[i].curve);
    return result;
}

Submap transport(const Polygon& old_curve, const Submap& old_submap, const Polygon& new_curve,
                 bool reversed) {
    std::vector<PendingChord> chords;
    chords.reserve(old_submap.num_chords());
    for (std::size_t i = 0; i < old_submap.num_chords(); ++i) {
        const Chord& old = old_submap.chord(i);
        const std::size_t source = old_curve.local_index_of_tag(old.y_tag);
        assert(source != NONE && "[C91 §4.2 tex 367]: canonical pieces retain their input levels");
        auto edge = [&](std::size_t index) {
            return reversed ? old_curve.num_edges() - 1 - index : index;
        };
        auto side = [&](Side value) { return reversed ? (value == LEFT ? RIGHT : LEFT) : value; };
        const std::size_t new_source = reversed ? old_curve.num_vertices() - 1 - source : source;
        chords.push_back({symbolic_y_of(new_curve.vertex(new_source)), edge(old.left_edge),
                          side(old.left_side), edge(old.right_edge), side(old.right_side),
                          old.is_null_length});
    }
    Submap result;
    build_submap_from_chords(result, new_curve, chords);
    result.build_tree_decomposition();
    return result;
}

}

RegionBoundary::RegionBoundary(std::vector<RegionBoundaryPiece> boundary_pieces, std::size_t offset)
    : pieces(std::move(boundary_pieces)), curve(concatenate(pieces)), original_offset(offset) {
    assert(curve.vertex(0).index != curve.vertex(curve.num_vertices() - 1).index &&
           "[C91 §4.2 tex 367]: R* is punctured to make it nonclosed");
}

OriginalBoundaryLocation RegionBoundary::original_location(std::size_t edge, Side side) const {
    if (side != LEFT)
        return {};
    for (const RegionBoundaryPiece& piece : pieces) {
        if (edge < piece.curve.num_edges()) {
            if (piece.first_original_vertex == NONE)
                return piece.edge_locations[edge];
            return {(piece.reversed ? piece.first_original_vertex - 1 - edge
                                    : piece.first_original_vertex + edge) -
                        original_offset,
                    piece.original_side, piece.original_arc};
        }
        edge -= piece.curve.num_edges();
    }
    assert(false);
    return {};
}

SymbolicY RegionBoundary::original_level(std::size_t tag, const Polygon& original) const {
    for (const RegionBoundaryPiece& piece : pieces) {
        const std::size_t vertex = piece.curve.local_index_of_tag(tag);
        if (vertex == NONE)
            continue;
        if (piece.first_original_vertex == NONE)
            return piece.vertex_levels[vertex];
        const std::size_t index = piece.reversed ? piece.first_original_vertex - vertex
                                                 : piece.first_original_vertex + vertex;
        return symbolic_y_of(original.vertex(index));
    }
    assert(false && "[C91 §4.2 tex 377]: every extracted chord retains its original level");
    return {};
}

RegionBoundaryGeometry::RegionBoundaryGeometry(const UpPhase& up_phase, const Polygon& original)
    : up_phase_(&up_phase), first_original_vertex_(original.table_offset()),
      original_edge_count_(original.num_edges()),
      next_tag_(2 * up_phase.graded().curve().num_vertices()) {
    assert(std::has_single_bit(original_edge_count_) &&
           first_original_vertex_ % original_edge_count_ == 0 &&
           "[C91 Lemma 4.2 tex 364]: C is an aligned graded chain");
    const Exact width = Exact::infinitesimal(1);
    const Exact tilt = Exact::infinitesimal(0) * Exact::infinitesimal(0);
    std::array<std::vector<Point>, 2> sides;
    for (auto& vertices : sides)
        vertices.reserve(original.num_vertices());
    for (std::size_t i = 0; i < original.num_vertices(); ++i) {
        const Point vertex = primary_vertex(original.vertex(i));
        const Point& before = original.vertex(i == 0 ? 0 : i - 1);
        const Point& after = original.vertex(i + 1 == original.num_vertices() ? i : i + 1);
        const Point& unperturbed = original.vertex(i);
        Exact dx = i == 0 ? after.x - unperturbed.x : unperturbed.x - before.x;
        Exact dy = i == 0 ? after.y - unperturbed.y : unperturbed.y - before.y;
        const Exact length = absolute(dx) + absolute(dy);
        const Exact squared_length = dx * dx + dy * dy;
        assert(squared_length > 0 &&
               "[C91 §2.1 tex 68]: the curve has distinct consecutive vertices");
        Exact offset_x = -dy * length / squared_length;
        Exact offset_y = dx * length / squared_length;
        if (i > 0 && i + 1 < original.num_vertices()) {
            const Exact next_dx = after.x - unperturbed.x;
            const Exact next_dy = after.y - unperturbed.y;
            const Exact next_length = absolute(next_dx) + absolute(next_dy);
            const Exact determinant = dx * next_dy - dy * next_dx;
            if (determinant != 0) {
                offset_x = (length * next_dx - next_length * dx) / determinant;
                offset_y = (length * next_dy - next_length * dy) / determinant;
            } else {
                assert(dx * next_dx + dy * next_dy > 0 &&
                       "[C91 §2.1 tex 68]: consecutive collinear edges cannot overlap");
            }
        }
        Exact cap_x = 0;
        Exact cap_y = 0;
        if (i == 0 || i + 1 == original.num_vertices()) {
            const Exact sign = i == 0 ? -1 : 1;
            cap_x = sign * dx * length / squared_length;
            cap_y = sign * dy * length / squared_length;
        }
        for (const Side side : {LEFT, RIGHT}) {
            const Exact sign = side == LEFT ? 1 : -1;
            const std::size_t tag =
                2 * (first_original_vertex_ + i) + static_cast<std::size_t>(side);
            sides[static_cast<std::size_t>(side)].push_back(
                {vertex.x + width * (cap_x + sign * offset_x),
                 vertex.y + width * (cap_y + sign * offset_y) - Exact{tag} * tilt, tag});
        }
    }
    for (const Side side : {LEFT, RIGHT})
        sides_[static_cast<std::size_t>(side)] = std::make_unique<Polygon>(
            Polygon::symbolic_curve(std::move(sides[static_cast<std::size_t>(side)])));
}

CanonicalBoundaryChain& RegionBoundaryGeometry::canonical_chain(std::size_t grade,
                                                                std::size_t index, Side side,
                                                                bool reversed) const {
    auto& variant = chains_[2 * static_cast<std::size_t>(side) + (reversed ? 1 : 0)];
    if (variant.empty()) {
        variant.resize(static_cast<std::size_t>(std::bit_width(original_edge_count_)));
        for (std::size_t k = 0; k < variant.size(); ++k)
            variant[k].resize(original_edge_count_ >> k);
    }
    assert(grade < variant.size() && index >= (first_original_vertex_ >> grade) &&
           index - (first_original_vertex_ >> grade) < variant[grade].size() &&
           "[C91 Lemma 4.2 tex 364]: auxiliary chain preprocessing is confined to C");
    auto& cached = variant[grade][index - (first_original_vertex_ >> grade)];
    if (!cached) {
        const Polygon& original = up_phase_->graded().chain(grade, index);
        Polygon curve =
            (*sides_[static_cast<std::size_t>(side)])
                .subchain((index << grade) - first_original_vertex_, original.num_vertices(),
                          original.min_y_vertex(), original.max_y_vertex());
        if (reversed)
            curve = curve.reversed();
        Submap submap = transport(original, up_phase_->chain_submap(grade, index), curve, reversed);
        cached = std::make_unique<CanonicalBoundaryChain>(
            CanonicalBoundaryChain{std::move(curve), std::move(submap), nullptr});
    }
    return *cached;
}

Point RegionBoundaryGeometry::arc_endpoint(const Polygon& original, std::size_t global_edge,
                                           Side side, const SymbolicY& level, bool first,
                                           bool own_edge_exit) {
    const Point a = primary_vertex(original.vertex(global_edge));
    const Point b = primary_vertex(original.vertex(global_edge + 1));
    const Polygon& displaced = *sides_[static_cast<std::size_t>(side)];
    const Point& start = displaced.vertex(global_edge - first_original_vertex_);
    const Point& end = displaced.vertex(global_edge + 1 - first_original_vertex_);
    const bool at_start = level.tag == a.index && level.y == original.vertex(global_edge).y;
    const bool at_end = level.tag == b.index && level.y == original.vertex(global_edge + 1).y;
    if (at_start || at_end) {
        const std::size_t vertex = global_edge + (at_end ? 1 : 0);
        if (original.is_y_extremum(vertex) &&
            (is_inside_companion(original, global_edge, side, vertex) || !own_edge_exit))
            return {at_start ? start.x : end.x, at_start ? start.y : end.y, next_tag_++};
        const Point& corner = at_start ? a : b;
        const Point& away = at_start ? b : a;
        const Exact into = away.y > corner.y ? Exact::infinitesimal(1) : -Exact::infinitesimal(1);
        const Exact t = (corner.y + into - start.y) / (end.y - start.y);
        assert(next_tag_ < SOS_NONE);
        return {start.x + t * (end.x - start.x), start.y + t * (end.y - start.y), next_tag_++};
    }
    Exact position;
    {
        position = (level.y - Exact{level.tag} * Exact::infinitesimal(3) - a.y) / (b.y - a.y);
        const Exact away = Exact::infinitesimal(2);
        position += ((side == LEFT) == first) ? -away : away;
    }
    assert(next_tag_ < SOS_NONE);
    return {start.x + position * (end.x - start.x), start.y + position * (end.y - start.y),
            next_tag_++};
}

UpPhase::PortionResult RegionBoundaryGeometry::canonical_original_piece(std::size_t first,
                                                                        std::size_t last, Side side,
                                                                        bool reversed) const {
    assert(first_original_vertex_ <= first && first < last &&
           last - first_original_vertex_ <= original_edge_count_);
    UpPhase::PortionResult original =
        last - first <= 2
            ? UpPhase::PortionResult{up_phase_->graded().curve().subchain(first, last - first + 1),
                                     {}}
            : up_phase_->compute_canonical_portion(first, last);
    if (last - first <= 2)
        original.submap = build_canonical_submap_naive(original.curve);
    Polygon curve = (*sides_[static_cast<std::size_t>(side)])
                        .subchain(first - first_original_vertex_, last - first + 1,
                                  original.curve.min_y_vertex(), original.curve.max_y_vertex());
    if (reversed)
        curve = curve.reversed();
    Submap submap = transport(original.curve, original.submap, curve, reversed);
    return {std::move(curve), std::move(submap)};
}

UpPhase::PortionResult
RegionBoundaryGeometry::canonical_piece(const RegionBoundaryPiece& piece) const {
    if (piece.canonical_submap)
        return {piece.curve, *piece.canonical_submap};
    if (piece.first_original_vertex == NONE)
        return {piece.curve, build_canonical_submap_naive(piece.curve)};
    const std::size_t edges = piece.curve.num_edges();
    const std::size_t first =
        piece.reversed ? piece.first_original_vertex - edges : piece.first_original_vertex;
    const std::size_t last = first + edges;
    return canonical_original_piece(first, last, piece.original_side, piece.reversed);
}

RegionBoundary RegionBoundaryGeometry::boundary(const Polygon& curve, const Submap& submap,
                                                std::size_t region) {
    const Polygon& original = up_phase_->graded().curve();
    const std::size_t table_offset = curve.table_offset();
    RegionArcs arcs = collect_region_arcs(submap, region);
    for (std::size_t i = 1; i < arcs.count; ++i)
        for (std::size_t j = i; j > 0 && arcs.arcs[j] < arcs.arcs[j - 1]; --j)
            std::swap(arcs.arcs[j], arcs.arcs[j - 1]);
    assert(!submap.node(region).incident_chords.empty());
    std::vector<RegionBoundaryPiece> pieces;
    struct ArcEnd {
        Point point;
        SymbolicY level;
    };
    std::vector<ArcEnd> starts;
    std::vector<ArcEnd> ends;
    std::vector<std::vector<RegionBoundaryPiece>> arc_pieces;
    auto segment = [&](const Point& a, const Point& b, SymbolicY first_level, SymbolicY last_level,
                       OriginalBoundaryLocation location) {
        return RegionBoundaryPiece{Polygon::symbolic_curve({a, b}),
                                   NONE,
                                   false,
                                   LEFT,
                                   NONE,
                                   {location},
                                   {std::move(first_level), std::move(last_level)}};
    };
    struct JoinExit {
        const Chord* chord = nullptr;
        bool from_left = false;
    };
    auto join_exit = [&](std::size_t i) -> JoinExit {
        const std::size_t next = (i + 1) % arcs.count;
        const SymbolicY end_level = submap.arc_end_symbolic_y(arcs.arcs[i], curve);
        const SymbolicY start_level = submap.arc_start_symbolic_y(arcs.arcs[next], curve);
        for (std::size_t chord_index : submap.node(region).incident_chords) {
            const Chord& chord = submap.chord(chord_index);
            if (!symbolic_y_equal(chord.symbolic_y(), end_level) ||
                !symbolic_y_equal(chord.symbolic_y(), start_level))
                continue;
            const Arc& before = submap.arc(arcs.arcs[i]);
            const Arc& after = submap.arc(arcs.arcs[next]);
            auto matches = [&](std::size_t edge, Side side, std::size_t slot_edge, Side slot_side) {
                if (edge == slot_edge && side == slot_side)
                    return true;
                const std::size_t vertex = curve.local_index_of_tag(chord.y_tag);
                if (vertex == NONE ||
                    !symbolic_y_equal(chord.symbolic_y(), symbolic_y_of(curve.vertex(vertex))))
                    return false;
                if (chord.is_null_length)
                    return is_inside_companion(curve, edge, side, vertex) &&
                           is_inside_companion(curve, slot_edge, slot_side, vertex);
                return side == slot_side && (edge == vertex || edge + 1 == vertex) &&
                       (slot_edge == vertex || slot_edge + 1 == vertex);
            };
            if (matches(before.last_edge, before.last_side, chord.left_edge, chord.left_side) &&
                matches(after.first_edge, after.first_side, chord.right_edge, chord.right_side)) {
                return JoinExit{&chord, true};
            }
            if (matches(before.last_edge, before.last_side, chord.right_edge, chord.right_side) &&
                matches(after.first_edge, after.first_side, chord.left_edge, chord.left_side)) {
                return JoinExit{&chord, false};
            }
        }
        return JoinExit{};
    };
    std::vector<JoinExit> exits(arcs.count);
    for (std::size_t i = 0; i < arcs.count; ++i) {
        exits[i] = join_exit(i);
        assert(exits[i].chord &&
               "[C91 §2.2 tex 96, §4.2 tex 370]: successive arcs are joined by an exit chord");
    }
    for (std::size_t position = 0; position < arcs.count; ++position) {
        const std::size_t arc = arcs.arcs[position];
        ArcSideRange ranges[3];
        const std::size_t count = submap.arc(arc).side_ranges(0, curve.num_vertices() - 1, ranges);
        std::vector<RegionBoundaryPiece> current;
        for (std::size_t r = 0; r < count; ++r) {
            const Side side = ranges[r].side;
            const bool reverse = side == RIGHT;
            std::size_t first_edge = reverse ? ranges[r].last_edge : ranges[r].first_edge;
            std::size_t last_edge = reverse ? ranges[r].first_edge : ranges[r].last_edge;
            const SymbolicY first_level =
                r == 0 ? submap.arc_start_symbolic_y(arc, curve)
                       : symbolic_y_of(curve.vertex(reverse ? first_edge + 1 : first_edge));
            const SymbolicY last_level =
                r + 1 == count ? submap.arc_end_symbolic_y(arc, curve)
                               : symbolic_y_of(curve.vertex(reverse ? last_edge : last_edge + 1));
            if (first_edge != last_edge &&
                symbolic_y_equal(first_level, symbolic_y_of(curve.vertex(
                                                  reverse ? first_edge : first_edge + 1))))
                first_edge = reverse ? first_edge - 1 : first_edge + 1;
            if (first_edge != last_edge &&
                symbolic_y_equal(last_level,
                                 symbolic_y_of(curve.vertex(reverse ? last_edge + 1 : last_edge))))
                last_edge = reverse ? last_edge + 1 : last_edge - 1;
            auto own_edge_exit = [&](bool at_first, std::size_t edge) {
                if (at_first ? r != 0 : r + 1 != count)
                    return true;
                const JoinExit& join =
                    exits[at_first ? (position + arcs.count - 1) % arcs.count : position];
                const bool left_slot = at_first ? !join.from_left : join.from_left;
                const std::size_t slot_edge =
                    left_slot ? join.chord->left_edge : join.chord->right_edge;
                const Side slot_side = left_slot ? join.chord->left_side : join.chord->right_side;
                return slot_edge == edge && slot_side == side;
            };
            const Point first = arc_endpoint(original, table_offset + first_edge, side, first_level,
                                             true, own_edge_exit(true, first_edge));
            Point last = arc_endpoint(original, table_offset + last_edge, side, last_level, false,
                                      own_edge_exit(false, last_edge));
            if (r == 0)
                starts.push_back({first, first_level});
            else {
                const Point previous =
                    current.empty()
                        ? starts.back().point
                        : current.back().curve.vertex(current.back().curve.num_vertices() - 1);
                const std::size_t tip = curve.local_index_of_tag(first_level.tag);
                assert((tip == 0 || tip + 1 == curve.num_vertices()) &&
                       "[C91 §2.2 tex 96]: an arc changes sides only around a free end of C");
                current.push_back(segment(previous, first, first_level, first_level,
                                          {tip == 0 ? 0 : tip - 1, side, arc, true}));
            }
            const OriginalBoundaryLocation first_location{first_edge, side, arc};
            if (first_edge == last_edge && first.x == last.x && first.y == last.y) {
                last = first;
            } else if (first_edge == last_edge) {
                current.push_back(segment(first, last, first_level, last_level, first_location));
            } else {
                const std::size_t first_vertex =
                    table_offset + (reverse ? first_edge : first_edge + 1);
                const std::size_t last_vertex =
                    table_offset + (reverse ? last_edge + 1 : last_edge);
                const Polygon& boundary_side = *sides_[static_cast<std::size_t>(side)];
                current.push_back(segment(
                    first, boundary_side.vertex(first_vertex - first_original_vertex_), first_level,
                    symbolic_y_of(original.vertex(first_vertex)), first_location));
                if (first_vertex != last_vertex) {
                    auto canonical = canonical_original_piece(std::min(first_vertex, last_vertex),
                                                              std::max(first_vertex, last_vertex),
                                                              side, reverse);
                    current.push_back(
                        {std::move(canonical.curve), first_vertex, reverse, side, arc, {}, {}});
                    current.back().canonical_submap =
                        std::make_shared<Submap>(std::move(canonical.submap));
                }
                current.push_back(
                    segment(boundary_side.vertex(last_vertex - first_original_vertex_), last,
                            symbolic_y_of(original.vertex(last_vertex)), last_level,
                            {last_edge, side, arc}));
            }
            if (r + 1 == count)
                ends.push_back({last, last_level});
        }
        arc_pieces.push_back(std::move(current));
    }
    std::vector<std::optional<RegionBoundaryPiece>> connectors;
    for (std::size_t i = 0; i < arcs.count; ++i) {
        const std::size_t next = (i + 1) % arcs.count;
        const Chord* exit = exits[i].chord;
        const bool from_left = exits[i].from_left;

        const Exact period = 4 / Exact::infinitesimal(3);
        const Side leaving_direction =
            from_left ? shooting_direction(exit->left_edge, exit->left_side, curve)
                      : shooting_direction(exit->right_edge, exit->right_side, curve);
        const Exact horizontal_shift =
            !exit->is_null_length && chord_runs_through_infinity(curve, *exit)
                ? (leaving_direction == LEFT ? -period : period)
                : Exact{0};
        const Point& from = ends[i].point;
        const Point& to = starts[next].point;
        if (from.x == to.x && from.y == to.y) {
            assert(exit->is_null_length && horizontal_shift == 0 &&
                   "[C91 §2.1 tex 72, §4.2 tex 369]: only a null exit chord joins two arcs at one "
                   "point");
            connectors.emplace_back();
            continue;
        }
#ifndef NDEBUG
        if (const std::size_t vertex = curve.local_index_of_tag(exit->y_tag);
            vertex != NONE &&
            symbolic_y_equal(exit->symbolic_y(), symbolic_y_of(curve.vertex(vertex)))) {
            for (std::size_t edge = vertex == 0 ? 0 : vertex - 1;
                 edge <= vertex && edge + 1 < curve.num_vertices(); ++edge) {
                const Point a = primary_vertex(original.vertex(table_offset + edge));
                const Point b = primary_vertex(original.vertex(table_offset + edge + 1));
                for (const Exact& turn : {-period, Exact{0}, period})
                    assert(!closed_segments_meet(from.x, from.y, to.x + horizontal_shift, to.y,
                                                 a.x + turn, a.y, b.x + turn, b.y) &&
                           "[C91 §4.2 tex 369]: R* is the boundary of R, so an exit connector "
                           "does not cross C at its vertex");
            }
        }
#endif
        std::vector<Point> points{from, to};
        std::vector<SymbolicY> levels(points.size(), exit->symbolic_y());
        connectors.push_back(RegionBoundaryPiece{
            Polygon::symbolic_curve(std::move(points), horizontal_shift), NONE, false, LEFT, NONE,
            std::vector<OriginalBoundaryLocation>(levels.size() - 1), std::move(levels)});
    }
    const std::size_t last_arc = arcs.count - 1;
    for (std::size_t i = 0; i < arcs.count; ++i) {
        for (auto& piece : arc_pieces[i])
            pieces.push_back(std::move(piece));
        if (i == last_arc)
            break;
        if (connectors[i]) {
            pieces.push_back(std::move(*connectors[i]));
            continue;
        }
        assert(!arc_pieces[i].empty() && !arc_pieces[i + 1].empty() &&
               "[C91 §4.2 tex 369]: an arc of R without length lies between two exit chords of "
               "positive length");
        RegionBoundaryPiece& head = arc_pieces[i + 1].front();
        head.curve = Polygon::symbolic_curve({ends[i].point, head.curve.vertex(1)});
    }
    assert((connectors[last_arc] || !arc_pieces[last_arc].empty()) &&
           "[C91 §4.2 tex 369]: an arc of R without length lies between two exit chords of "
           "positive length");
    if (connectors[last_arc])
        pieces.push_back(std::move(*connectors[last_arc]));
    RegionBoundaryPiece& closing = pieces.back();
    assert(closing.curve.num_vertices() == 2 &&
           "[C91 §4.2 tex 369]: R closes along an exit chord or a single arc edge");
    const Point a = closing.curve.vertex(0);
    const Point b = closing.curve.vertex(1);
    assert(b.x == pieces.front().curve.vertex(0).x && b.y == pieces.front().curve.vertex(0).y &&
           "[C91 §4.2 tex 369]: the boundary of R closes where the first arc starts");
    const Exact pull = Exact::infinitesimal(0);
    const Exact shift = closing.curve.edge_horizontal_shift(0);
    const Exact dx = closing.curve.edge_horizontal_delta(0);
    const Point last{b.x - pull * dx, b.y - pull * (b.y - a.y), next_tag_++};
    closing.curve = Polygon::symbolic_curve({a, last}, shift);
    RegionBoundary result(std::move(pieces), table_offset);
    result.opening_tag = last.index;
#ifdef CHAZELLE_EXPENSIVE_ASSERTS
    assert(simple_open_curve(result.curve) &&
           "[C91 §4.2 tex 369]: R* is the boundary of R minus a vertex, a simple nonclosed curve");
#endif
    return result;
}

}
