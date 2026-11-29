#pragma once
#include "scalar.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

namespace cp_geometry {
template<class T = Real> Real approximate(const T& value) { return scalar_cast<Real>(value); }

// Division requires an ordered field. Use Rational for exact constructions.
template<class T = Real> struct PointT {
    using Scalar = T;
    T x = 0, y = 0;
    constexpr PointT() = default;
    constexpr PointT(T x, T y) : x(std::move(x)), y(std::move(y)) {}
    PointT operator+(const PointT& p) const { return {x+p.x, y+p.y}; }
    PointT operator-(const PointT& p) const { return {x-p.x, y-p.y}; }
    PointT operator*(const T& k) const { return {x*k, y*k}; }
    PointT operator/(const T& k) const { require_field<T>(); return {x/k, y/k}; }
    bool operator==(const PointT& p) const { return x == p.x && y == p.y; }
    bool operator!=(const PointT& p) const { return !(*this == p); }
};
using Point = PointT<Real>;

template<class To,class From> PointT<To> point_cast(const PointT<From>& p) {
    return {scalar_cast<To>(p.x),scalar_cast<To>(p.y)};
}
template<class T = Real> Point approximate(const PointT<T>& p) {
    return {approximate(p.x), approximate(p.y)};
}
template<class T = Real> std::vector<Point> approximate(const std::vector<PointT<T>>& points) {
    std::vector<Point> result;
    result.reserve(points.size());
    for (const auto& point : points) result.push_back(approximate(point));
    return result;
}
template<class T = Real> T dot(const PointT<T>& a, const PointT<T>& b) { return a.x*b.x+a.y*b.y; }
template<class T = Real> T cross(const PointT<T>& a, const PointT<T>& b) { return a.x*b.y-a.y*b.x; }
template<class T = Real> T norm2(const PointT<T>& p) { return dot(p,p); }
template<class T = Real> PointT<T> perpendicular(const PointT<T>& p) { return {-p.y,p.x}; }
template<class T = Real> bool near(const PointT<T>& a, const PointT<T>& b) {
    if constexpr (is_floating_v<T>) return norm2(a-b) <= tolerance<T>()*tolerance<T>();
    else return a == b;
}
template<class T = Real> bool on_segment(const PointT<T>& a, const PointT<T>& b, const PointT<T>& p) {
    if (a == b) return near(a,p);
    if constexpr (is_floating_v<T>) {
        const T length = scalar_hypot(b.x-a.x,b.y-a.y);
        return scalar_abs(cross((b-a)/length,p-a)) <= tolerance<T>() && dot(p-a,p-b) <= tolerance<T>()*length;
    } else return cross(b-a,p-a) == 0 && dot(p-a,p-b) <= 0;
}
template<class T = Real> struct LineT {
    PointT<T> a,b;
    LineT(PointT<T> a, PointT<T> b) : a(std::move(a)), b(std::move(b)) {
        if (!is_finite(this->a.x) || !is_finite(this->a.y) ||
            !is_finite(this->b.x) || !is_finite(this->b.y) || near(this->a,this->b))
            throw std::invalid_argument("line needs finite distinct points");
    }
    PointT<T> direction() const { return b-a; }
};
using Line = LineT<Real>;
template<class T = Real> Line approximate(const LineT<T>& line) {
    return {approximate(line.a), approximate(line.b)};
}
template<class T = Real> PointT<T> line_intersection(const LineT<T>& l, const LineT<T>& m) {
    require_field<T>();
    PointT<T> u = l.direction(), v = m.direction();
    if constexpr (is_floating_v<T>) {
        u = u/scalar_hypot(u.x,u.y);
        v = v/scalar_hypot(v.x,v.y);
    }
    const T determinant = cross(u,v);
    if (sign(determinant) == 0) throw std::invalid_argument("parallel lines");
    return l.a+u*(cross(m.a-l.a,v)/determinant);
}
template<class T = Real> PointT<T> projection(const LineT<T>& line, const PointT<T>& p) {
    require_field<T>();
    const auto v = line.direction();
    return line.a+v*(dot(p-line.a,v)/norm2(v));
}
template<class T = Real> T squared_segment_distance(const PointT<T>& a, const PointT<T>& b, const PointT<T>& p) {
    require_field<T>();
    if (near(a,b)) return norm2(p-a);
    const T parameter = std::clamp(T(dot(p-a,b-a)/norm2(b-a)),T(0),T(1));
    return norm2(p-(a+(b-a)*parameter));
}
template<class T = Real> auto segment_distance(const PointT<T>& a, const PointT<T>& b, const PointT<T>& p) {
    if constexpr (is_floating_v<T>) return scalar_sqrt(squared_segment_distance(a,b,p));
    else return scalar_sqrt(approximate(squared_segment_distance(a,b,p)));
}
template<class T = Real> bool segments_intersect(const PointT<T>& a, const PointT<T>& b,
                                         const PointT<T>& c, const PointT<T>& d) {
    if (on_segment(a,b,c) || on_segment(a,b,d) || on_segment(c,d,a) || on_segment(c,d,b)) return true;
    return sign(cross(b-a,c-a))*sign(cross(b-a,d-a)) < 0 &&
           sign(cross(d-c,a-c))*sign(cross(d-c,b-c)) < 0;
}
template<class T = Real> T area2(const std::vector<PointT<T>>& polygon) {
    T sum = 0, correction = 0;
    for (std::size_t i=1; i+1<polygon.size(); ++i) {
        const T contribution = cross(polygon[i]-polygon[0],polygon[i+1]-polygon[0]);
        if constexpr (is_floating_v<T>) {
            const T adjusted = contribution-correction, updated = sum+adjusted;
            correction = (updated-sum)-adjusted;
            sum = updated;
        } else sum += contribution;
    }
    return sum;
}
enum class Location { outside=0, boundary=1, inside=2 };
template<class T = Real> Location contains(const std::vector<PointT<T>>& polygon, const PointT<T>& p) {
    bool inside = false;
    for (std::size_t i=0; i<polygon.size(); ++i) {
        auto a = polygon[i], b = polygon[(i+1)%polygon.size()];
        if (on_segment(a,b,p)) return Location::boundary;
        if (a.y > b.y) std::swap(a,b);
        if (a.y <= p.y && p.y < b.y && cross(b-a,p-a) > 0) inside = !inside;
    }
    return inside ? Location::inside : Location::outside;
}
template<class T = Real> auto length(const PointT<T>& p) {
    if constexpr (is_floating_v<T>) return scalar_hypot(p.x,p.y);
    else return scalar_sqrt(approximate(norm2(p)));
}
template<class T = Real> auto distance(const PointT<T>& a, const PointT<T>& b) { return length(a-b); }
template<class T = Real> PointT<floating_t<T>> rotate(const PointT<T>& p,floating_t<T> radians) {
    const auto point=point_cast<floating_t<T>>(p);
    const auto c=scalar_cos(radians), s=scalar_sin(radians);
    return {point.x*c-point.y*s,point.x*s+point.y*c};
}
template<class T = Real> T polygon_area(const std::vector<PointT<T>>& polygon) {
    require_field<T>();
    return scalar_abs(area2(polygon))/T(2);
}
} // namespace cp_geometry
