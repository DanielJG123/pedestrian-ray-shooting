// Sweep-line status order shared by the simplicity check and the monotone partition.
//
// The sweep moves downward in the lexicographic order of sweep_before. A segment is
// stored with its earlier endpoint `a` and later endpoint `b`. Two segments compare by
// their left-to-right order on the current sweep line. The order is decided by one
// orientation test against the segment that started earlier, so it is exact and
// needs no sweep coordinate. The segments in the status never cross.
#pragma once

#include "geometry.hpp"

#include <vector>

namespace prs::detail {

struct SweepSegment {
    const Point* a;  // earlier in sweep order
    const Point* b;  // later in sweep order
    int id;
};

inline SweepSegment make_sweep_segment(const Point& p, const Point& q, int id) {
    return sweep_before(p, q) ? SweepSegment{&p, &q, id} : SweepSegment{&q, &p, id};
}

// Sign of the position of point p relative to segment s: negative when p is left of s
// on the sweep line through p, positive when right, zero when on its supporting line.
// "Right" of a segment directed downward is orientation-positive for (a, b, p).
inline int side_of(const SweepSegment& s, const Point& p) { return orient(*s.a, *s.b, p); }

struct SweepLess {
    bool operator()(const SweepSegment& s, const SweepSegment& t) const {
        if (s.id == t.id) return false;
        if (*s.a == *t.a) {
            const int o = side_of(t, *s.b);
            if (o == 0) throw DegenerateInput("overlapping collinear edges");
            return o < 0;
        }
        if (sweep_before(*t.a, *s.a)) {  // s started later: locate s.a against t
            int o = side_of(t, *s.a);
            if (o == 0) o = side_of(t, *s.b);
            if (o == 0) throw DegenerateInput("overlapping collinear edges");
            return o < 0;
        }
        int o = side_of(s, *t.a);  // t started later: locate t.a against s
        if (o == 0) o = side_of(s, *t.b);
        if (o == 0) throw DegenerateInput("overlapping collinear edges");
        return o > 0;
    }
};

}  // namespace prs::detail
