#include "my_template.hpp"
#include "geometry/integer/base.hpp"
#include "geometry/integer/algorithms.hpp"
#include "geometry/integer/delaunay.hpp"
#include <cassert>
#include <type_traits>

int main() {
    namespace cg=cp_geometry;
    using Q=cg::Rational;
    static_assert(std::is_same_v<Q::IntegerType,long long>);
    using P=cg::PointT<Q>;
    std::vector<P> points{{0,0},{Q(1,3),0},{0,Q(1,7)}};
    assert(cg::polygon_area(cg::convex_hull(points))==Q(1,42));
    cg::VoronoiDiagramT<Q> diagram(points);
    assert(!diagram.edges().empty());
    auto disk=cg::minimum_enclosing_circle_squared(points);
    assert(disk && disk->radius_squared>0);
    assert(cg::half_plane_feasible_integer(std::vector<cg::IntegerHalfPlane>{{1,0,0},{-1,0,0}})
           ==cg::HalfPlaneFeasibility::DEGENERATE);
    using F=__float128;
    const F x=cg::scalar_ldexp(F(1),-90);
    const cg::PointT<F> a{1+x,0}, b{1,0};
    assert(cg::norm2(a-b)==x*x);
    auto rotated=cg::rotate(a,F(0));
    static_assert(std::is_same_v<decltype(rotated),cg::PointT<F>>);
    assert(rotated==a);
    const auto converted=cg::point_cast<F>(P{Q(1,3),Q(1,7)});
    assert(cg::scalar_abs(converted.x-F(1)/3)<cg::scalar_ldexp(F(1),-110));
    using Wide = cg::ExactGeometry<__int128_t>;
    static_assert(std::is_same_v<Wide::Rational::IntegerType,__int128_t>);
    const auto large=__int128_t(1)<<80;
    const Wide::Rational ratio(large+1,large-1);
    assert(cg::scalar_cast<F>(ratio)>1);
}
