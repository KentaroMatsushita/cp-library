#pragma once
// Entry point for floating-point geometry.
#include "base.hpp"
#include "halfplane.hpp"
#include "circle.hpp"
#include "algorithms.hpp"
#include "delaunay.hpp"
#include "voronoi.hpp"
#include "power_diagram.hpp"
#include "minimum_enclosing_circle.hpp"
#include "maximum_inscribed_circle.hpp"
#include "directed_line_enumeration.hpp"

namespace cp_geometry {
template<class T = long double> struct RealGeometry : detail::GeometryTypes<T> {
    static_assert(std::is_same_v<T,double> || std::is_same_v<T,long double>
#if defined(__SIZEOF_FLOAT128__)
                  || std::is_same_v<T,Float128>
#endif
                  , "RealGeometry needs double, long double, or Float128");
    using Point = PointT<T>;
    using Circle = CircleT<T>;
    using HalfPlane = HalfPlaneT<T>;
    using VoronoiDiagram = VoronoiDiagramT<T>;
    using PowerSite = PowerSiteT<T>;

    static T length(const Point& p) { return cp_geometry::length(p); }
    static T distance(const Point& a, const Point& b) { return cp_geometry::distance(a,b); }
    static Point rotate(const Point& p, T radians) { return cp_geometry::rotate(p,radians); }
};
} // namespace cp_geometry
