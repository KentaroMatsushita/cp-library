#pragma once
#include "convex.hpp"
#include <deque>
#include <optional>
#include <random>

namespace cp_geometry {
enum class RegionKind { EMPTY, UNBOUNDED, POLYGON, DEGENERATE };
template<class T> struct HalfPlaneRegionT {
    RegionKind kind;
    PointT<T> witness{};
    std::vector<PointT<T>> polygon;
};
using HalfPlaneRegion = HalfPlaneRegionT<Real>;
// Closed inequality a*x+b*y <= c; zero normal is a tautology or contradiction.
template<class T> struct HalfPlaneT { T a=0,b=0,c=0; };
using HalfPlane = HalfPlaneT<Real>;
enum class HalfPlaneFeasibility { EMPTY, DEGENERATE, POSITIVE_AREA };

namespace detail {
template<class T> void normalize_halfplanes(std::vector<LineT<T>>& lines) {
    static_assert(!std::is_integral_v<T>, "Use Rational for integer half-plane constraints");
    if constexpr (is_floating_v<T>) {
        for (auto& line : lines) line.b = line.a+line.direction()/length(line.direction());
    }
}

// Sorting and the deque algorithm are shared by bounded and unbounded APIs.
template<class T> std::vector<LineT<T>> sorted_halfplanes(std::vector<LineT<T>> lines) {
    std::sort(lines.begin(),lines.end(),[](const auto& a,const auto& b) {
        return angle_less(a.direction(),b.direction());
    });
    std::vector<LineT<T>> unique;
    for (const auto& line : lines) {
        if (!unique.empty() && sign(cross(unique.back().direction(),line.direction())) == 0 &&
            dot(unique.back().direction(),line.direction()) > 0) {
            if (cross(unique.back().direction(),line.a-unique.back().a) > 0) unique.back() = line;
        } else unique.push_back(line);
    }
    std::size_t first=0;
    while (unique.size()-first > 1 &&
           sign(cross(unique[first].direction(),unique.back().direction())) == 0 &&
           dot(unique[first].direction(),unique.back().direction()) > 0) {
        if (cross(unique[first].direction(),unique.back().a-unique[first].a) > 0) ++first;
        else unique.pop_back();
    }
    unique.erase(unique.begin(),unique.begin()+first);
    return unique;
}
template<class T> bool outside(const LineT<T>& line,const PointT<T>& p) {
    return sign(cross(line.direction(),p-line.a)) < 0;
}
template<class T> std::vector<PointT<T>> halfplane_polygon(const std::vector<LineT<T>>& lines) {
    std::deque<LineT<T>> q;
    for (const auto& line : lines) {
        while (q.size()>1 && outside(line,line_intersection(q[q.size()-2],q.back()))) q.pop_back();
        while (q.size()>1 && outside(line,line_intersection(q[0],q[1]))) q.pop_front();
        if (!q.empty() && sign(cross(q.back().direction(),line.direction())) == 0) return {};
        q.push_back(line);
    }
    while (q.size()>2 && outside(q.front(),line_intersection(q[q.size()-2],q.back()))) q.pop_back();
    while (q.size()>2 && outside(q.back(),line_intersection(q[0],q[1]))) q.pop_front();
    if (q.size()<3 || sign(cross(q.front().direction(),q.back().direction())) == 0) return {};
    std::vector<PointT<T>> polygon;
    for (std::size_t i=0; i<q.size(); ++i) polygon.push_back(line_intersection(q[i],q[(i+1)%q.size()]));
    if (!(area2(polygon)>0)) return {};
    return polygon;
}

// Randomized incremental 2D feasibility. No artificial bounding box, infinity,
// square root, or floating conversion is used for an exact scalar type.
template<class T> std::optional<PointT<T>> feasible_point(std::vector<LineT<T>> lines) {
    std::mt19937 random(712367);
    std::shuffle(lines.begin(),lines.end(),random);
    PointT<T> feasible{};
    for (std::size_t i=0; i<lines.size(); ++i) {
        const auto& line = lines[i];
        if (!outside(line,feasible)) continue;
        const auto direction = line.direction();
        std::optional<T> lower,upper;
        for (std::size_t j=0; j<i; ++j) {
            const T a = cross(lines[j].direction(),direction);
            const T b = cross(lines[j].direction(),line.a-lines[j].a);
            if (sign(a) == 0) { if (sign(b)<0) return std::nullopt; }
            else if (a>0) { const T bound=-b/a; if (!lower || *lower<bound) lower=bound; }
            else { const T bound=-b/a; if (!upper || bound<*upper) upper=bound; }
        }
        if (lower && upper && sign(T(*lower-*upper))>0) return std::nullopt;
        T parameter = -dot(line.a,direction)/norm2(direction);
        if (lower && parameter<*lower) parameter=*lower;
        if (upper && *upper<parameter) parameter=*upper;
        feasible=line.a+direction*parameter;
    }
    return feasible;
}

// For angle-sorted distinct directions, a gap >= pi means an unbounded
// recession cone. A gap > pi means their strict left sides meet.
template<class T> bool angular_gap(const std::vector<LineT<T>>& lines,bool strict) {
    if (lines.size()<2) return true;
    for (std::size_t i=0; i<lines.size(); ++i) {
        const auto a=lines[i].direction(), b=lines[(i+1)%lines.size()].direction();
        const int turn=sign(cross(a,b));
        if (turn<0 || (!strict && turn==0 && dot(a,b)<0)) return true;
    }
    return false;
}
template<class T> bool coefficient_lines(const std::vector<HalfPlaneT<T>>& constraints,
                                         std::vector<LineT<T>>& lines) {
    static_assert(!std::is_integral_v<T>, "Use Rational or half_plane_feasible_integer");
    lines.reserve(constraints.size());
    bool feasible=true;
    for (const auto& h : constraints) {
        if (!is_finite(h.a) || !is_finite(h.b) || !is_finite(h.c))
            throw std::invalid_argument("half-plane coefficients must be finite");
        if (h.a==0 && h.b==0) { if (h.c<0) feasible=false; continue; }
        if constexpr (is_floating_v<T>) {
            const T scale=std::max(scalar_abs(h.a),scalar_abs(h.b));
            const PointT<T> normal{h.a/scale,h.b/scale};
            const T norm=length(normal), offset=(h.c/scale)/norm;
            if (!is_finite(offset)) throw std::overflow_error("half-plane boundary is out of range");
            const auto unit=normal/norm, anchor=unit*offset;
            lines.emplace_back(anchor,anchor+perpendicular(unit));
        } else {
            const PointT<T> anchor=h.a!=0 ? PointT<T>{h.c/h.a,0} : PointT<T>{0,h.c/h.b};
            lines.emplace_back(anchor,anchor+PointT<T>{-h.b,h.a});
        }
    }
    return feasible;
}
} // namespace detail

// Positive-area intersection with an explicit rectangle, O(N log N).
template<class T = Real> std::vector<PointT<T>> half_plane_intersection(
        std::vector<LineT<T>> lines,PointT<T> lower,PointT<T> upper) {
    if (!(lower.x<upper.x && lower.y<upper.y)) throw std::invalid_argument("invalid bounding box");
    const PointT<T> a=lower,b{upper.x,lower.y},c=upper,d{lower.x,upper.y};
    lines.insert(lines.end(),{LineT<T>(a,b),LineT<T>(b,c),LineT<T>(c,d),LineT<T>(d,a)});
    detail::normalize_halfplanes(lines);
    return detail::halfplane_polygon(detail::sorted_halfplanes(std::move(lines)));
}

// Expected O(N log N), worst O(N^2), counting scalar arithmetic operations.
// DEGENERATE is a bounded point/segment; UNBOUNDED can also be a line or ray.
template<class T = Real> HalfPlaneRegionT<T> half_plane_intersection(std::vector<LineT<T>> lines) {
    detail::normalize_halfplanes(lines);
    const auto witness=detail::feasible_point(lines);
    if (!witness) return {RegionKind::EMPTY,{},{}};
    lines=detail::sorted_halfplanes(std::move(lines));
    if (detail::angular_gap(lines,false)) return {RegionKind::UNBOUNDED,*witness,{}};
    auto polygon=detail::halfplane_polygon(lines);
    const auto kind=polygon.empty() ? RegionKind::DEGENERATE : RegionKind::POLYGON;
    return {kind,*witness,std::move(polygon)};
}
template<class T = Real> HalfPlaneRegionT<T> half_plane_intersection(const std::vector<HalfPlaneT<T>>& constraints) {
    std::vector<LineT<T>> lines;
    if (!detail::coefficient_lines(constraints,lines)) return {RegionKind::EMPTY,{},{}};
    return half_plane_intersection(std::move(lines));
}
template<class T = Real> std::vector<PointT<T>> half_plane_intersection(
        const std::vector<HalfPlaneT<T>>& constraints,PointT<T> lower,PointT<T> upper) {
    if (!(lower.x<upper.x && lower.y<upper.y)) throw std::invalid_argument("invalid bounding box");
    std::vector<LineT<T>> lines;
    if (!detail::coefficient_lines(constraints,lines)) return {};
    return half_plane_intersection(std::move(lines),lower,upper);
}

// Distinguish empty / nonempty area-zero / positive area, including unbounded
// lines, rays, strips and wedges. Rational arithmetic makes the test exact.
template<class T = Real> HalfPlaneFeasibility half_plane_feasible(std::vector<LineT<T>> lines) {
    detail::normalize_halfplanes(lines);
    const auto witness=detail::feasible_point(lines);
    if (!witness) return HalfPlaneFeasibility::EMPTY;
    std::vector<LineT<T>> active;
    for (const auto& line : lines)
        if (sign(cross(line.direction(),*witness-line.a)) == 0) active.push_back(line);
    active=detail::sorted_halfplanes(std::move(active));
    return detail::angular_gap(active,true) ? HalfPlaneFeasibility::POSITIVE_AREA
                                            : HalfPlaneFeasibility::DEGENERATE;
}
template<class T = Real> HalfPlaneFeasibility half_plane_feasible(const std::vector<HalfPlaneT<T>>& constraints) {
    std::vector<LineT<T>> lines;
    if (!detail::coefficient_lines(constraints,lines)) return HalfPlaneFeasibility::EMPTY;
    return half_plane_feasible(std::move(lines));
}
} // namespace cp_geometry
