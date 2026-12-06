#pragma once
#include "../fraction/rational.hpp"
#include "algorithms.hpp"
#include "circle.hpp"
#include "directed_line_enumeration.hpp"
#include "halfplane.hpp"
#include "minimum_enclosing_circle.hpp"
#include "power_diagram.hpp"
#include "voronoi.hpp"

namespace cp_geometry {
using Rational = cp_arithmetic::Rational;
using RationalPoint = PointT<Rational>;
using RationalLine = LineT<Rational>;
using RationalHalfPlane = HalfPlaneT<Rational>;
using RationalConvexPolygon = ConvexPolygonT<Rational>;
using IntegerHalfPlane = HalfPlaneT<long long>;

// Integer coordinates are accepted directly. Division uses exact rationals.
template<class Integer = boost::multiprecision::cpp_int>
struct ExactGeometry : detail::GeometryTypes<cp_arithmetic::RationalT<Integer>> {
    using Rational = cp_arithmetic::RationalT<Integer>;
    using HalfPlane = HalfPlaneT<Rational>;
    using SquaredCircle = SquaredCircleT<Rational>;
    using VoronoiDiagram = VoronoiDiagramT<Rational>;
    using PowerSite = PowerSiteT<Rational>;
};

// Integer input, exact rational intermediates; no fixed-width products or floats.
template<class Integer> HalfPlaneFeasibility half_plane_feasible_integer(
        const std::vector<HalfPlaneT<Integer>>& constraints) {
    static_assert(std::numeric_limits<Integer>::is_integer, "integer coefficients required");
    std::vector<RationalHalfPlane> exact;
    exact.reserve(constraints.size());
    for (const auto& h : constraints) exact.push_back({Rational(h.a),Rational(h.b),Rational(h.c)});
    return half_plane_feasible(exact);
}
} // namespace cp_geometry
