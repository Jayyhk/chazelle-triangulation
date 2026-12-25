#pragma once

#include "polygon/perturbation.h"

#include <span>

namespace chazelle::test {

inline Exact triangle_height(const Point& point) {
    return point.y - Exact(point.index) * input_tie_break_level();
}

inline Exact triangle_orientation(const Point& a, const Point& b, const Point& c) {
    return (b.x - a.x) * (triangle_height(c) - triangle_height(a)) -
           (triangle_height(b) - triangle_height(a)) * (c.x - a.x);
}

inline bool inside_polygon(std::span<const Point> vertices, const Exact& x, const Exact& y) {
    bool inside = false;
    for (std::size_t vertex = 0; vertex < vertices.size(); ++vertex) {
        const Point& p = vertices[vertex];
        const Point& q = vertices[(vertex + 1) % vertices.size()];
        const Exact py = triangle_height(p);
        const Exact qy = triangle_height(q);
        if ((py > y) != (qy > y) && x < p.x + (y - py) * (q.x - p.x) / (qy - py))
            inside = !inside;
    }
    return inside;
}

inline bool proper_triangle_crossing(const Point& a, const Point& b, const Point& c,
                                     const Point& d) {
    const Exact abc = triangle_orientation(a, b, c);
    const Exact abd = triangle_orientation(a, b, d);
    const Exact cda = triangle_orientation(c, d, a);
    const Exact cdb = triangle_orientation(c, d, b);
    return ((abc < 0 && abd > 0) || (abc > 0 && abd < 0)) &&
           ((cda < 0 && cdb > 0) || (cda > 0 && cdb < 0));
}

}
