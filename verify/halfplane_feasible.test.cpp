#include "geometry/integer/base.hpp"
#include <cassert>
#include <iostream>
#include <random>

using namespace cp_geometry;
using Kind = HalfPlaneFeasibility;

// Independent bounded oracle: intersect every pair of boundaries. Bounding
// constraints ensure a feasible set has vertices, even when it is a segment.
Kind brute(const std::vector<RationalHalfPlane>& constraints) {
    std::vector<RationalPoint> vertices;
    for (std::size_t i=0;i<constraints.size();++i) for (std::size_t j=0;j<i;++j) {
        const auto& a=constraints[i]; const auto& b=constraints[j];
        const Rational determinant=a.a*b.b-a.b*b.a;
        if (determinant==0) continue;
        const RationalPoint p{(a.c*b.b-a.b*b.c)/determinant,
                              (a.a*b.c-a.c*b.a)/determinant};
        bool valid=true;
        for (const auto& h:constraints) if (h.a*p.x+h.b*p.y>h.c) valid=false;
        if (valid) vertices.push_back(p);
    }
    if (vertices.empty()) return Kind::EMPTY;
    return area2(convex_hull(vertices))>0 ? Kind::POSITIVE_AREA : Kind::DEGENERATE;
}
int main() {
    auto check=[](std::vector<RationalHalfPlane> h,Kind expected) {
        assert(half_plane_feasible(h)==expected);
    };
    check({},Kind::POSITIVE_AREA);
    check({{0,0,0},{0,0,1}},Kind::POSITIVE_AREA);
    check({{0,0,-1}},Kind::EMPTY);
    check({{1,0,0}},Kind::POSITIVE_AREA);
    check({{1,0,0},{-1,0,0}},Kind::DEGENERATE); // Infinite line.
    check({{1,0,0},{-1,0,0},{0,-1,0}},Kind::DEGENERATE); // Ray.
    check({{1,0,0},{-1,0,0},{0,1,0},{0,-1,1}},Kind::DEGENERATE); // Segment.
    check({{1,0,0},{0,1,0},{-1,-1,0}},Kind::DEGENERATE); // Point, no opposite pair.
    check({{1,0,0},{-1,0,-1}},Kind::EMPTY);
    check({{1,0,1},{-1,0,0}},Kind::POSITIVE_AREA); // Unbounded strip.
    const Rational tiny=Rational(1)/(boost::multiprecision::cpp_int(1)<<1000);
    check({{1,0,tiny},{-1,0,0},{0,1,tiny},{0,-1,0}},Kind::POSITIVE_AREA);
    check({{1,0,0},{-1,0,-tiny}},Kind::EMPTY);
    const long long large=9223372036854775807LL;
    assert(half_plane_feasible_integer(std::vector<IntegerHalfPlane>{{large,large,large},{-large,-large,-large}})==Kind::DEGENERATE);
    assert(half_plane_feasible_integer(std::vector<IntegerHalfPlane>{{large,large,large},{-large,-large,-large-1}})==Kind::EMPTY);
    std::mt19937 random(982305);
    for (int trial=0;trial<600;++trial) {
        std::vector<RationalHalfPlane> h{{1,0,5},{-1,0,5},{0,1,5},{0,-1,5}};
        for (int i=0;i<8;++i) h.push_back({int(random()%9)-4,int(random()%9)-4,int(random()%15)-7});
        const auto expected=brute(h);
        assert(half_plane_feasible(h)==expected);
        const auto region=half_plane_intersection(h);
        assert((region.kind==RegionKind::EMPTY)==(expected==Kind::EMPTY));
        if (expected!=Kind::EMPTY) for (const auto& c:h)
            assert(c.a*region.witness.x+c.b*region.witness.y<=c.c);
        if (expected==Kind::POSITIVE_AREA) assert(polygon_area(region.polygon)>0);
        std::shuffle(h.begin(),h.end(),random);
        for (auto& c:h) {const Rational factor=Rational(1+random()%8,1+random()%8); c.a*=factor;c.b*=factor;c.c*=factor;}
        assert(half_plane_feasible(h)==expected);
    }
    using Q=__float128;
    const Q thin=scalar_ldexp(Q(1),-80);
    assert(half_plane_feasible(std::vector<HalfPlaneT<Q>>{{1,0,thin},{-1,0,0}})==Kind::POSITIVE_AREA);
    assert(half_plane_feasible(std::vector<HalfPlaneT<Q>>{{1,0,0},{-1,0,0}})==Kind::DEGENERATE);
    std::cout<<"half-plane feasibility: 600 exact bounded oracles, unbounded dimensions, tiny/huge rationals, integer input and binary128 passed\n";
}
