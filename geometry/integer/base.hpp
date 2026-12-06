#pragma once
#include "../../fraction/rational_base.hpp"
#include "../float/base.hpp"

namespace cp_geometry {
using Rational = cp_arithmetic::RationalT<long long>;
using RationalPoint = PointT<Rational>;
using RationalLine = LineT<Rational>;
using RationalHalfPlane = HalfPlaneT<Rational>;
using RationalConvexPolygon = ConvexPolygonT<Rational>;
using IntegerHalfPlane = HalfPlaneT<long long>;

// Integer coordinates are accepted directly. Division uses exact rationals.
template<class Integer = long long>
struct ExactGeometry : detail::GeometryTypes<cp_arithmetic::RationalT<Integer>> {
    using Rational = cp_arithmetic::RationalT<Integer>;
    using SquaredCircle = SquaredCircleT<Rational>;
    using VoronoiDiagram = VoronoiDiagramT<Rational>;
    using PowerSite = PowerSiteT<Rational>;
};

// Integer input with the selected signed storage type for exact intermediates.
template<class Storage = long long, class Integer> HalfPlaneFeasibility half_plane_feasible_integer(
        const std::vector<HalfPlaneT<Integer>>& constraints) {
    static_assert(std::numeric_limits<Integer>::is_integer, "integer coefficients required");
    using Q = cp_arithmetic::RationalT<Storage>;
    std::vector<HalfPlaneT<Q>> exact;
    exact.reserve(constraints.size());
    for (const auto& h : constraints) exact.push_back({Q(h.a),Q(h.b),Q(h.c)});
    return half_plane_feasible(exact);
}
} // namespace cp_geometry
