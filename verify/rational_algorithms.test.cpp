#include "geometry/integer/base.hpp"
#include "geometry/integer/algorithms.hpp"
#include "fraction/rational.hpp"
#include "data_structure/kd_tree.hpp"
#include <algorithm>
#include <cassert>
#include <iostream>
#include <optional>
#include <random>
#include <string>
#include <type_traits>
#include <vector>

namespace {
using Q=cp_arithmetic::Rational;
using P=cp_geometry::PointT<Q>;
using L=cp_geometry::LineT<Q>;
using Polygon=cp_geometry::ConvexPolygonT<Q>;
using Tree=cp_spatial::KDTree2DT<Q>;
using Neighbor=cp_spatial::KDNeighbor2DT<Q>;
using cp_geometry::Location;

template<class Geo>
void check_exact_geometry() {
    using Rational = typename Geo::Rational;
    const auto p=Geo::line_intersection({{0,0},{3,1}},{{0,1},{3,0}});
    assert(p.x==Rational(3,2) && p.y==Rational(1,2));
    assert(p.distance2({0,0})==Rational(5,2));
    const auto hull=Geo::convex_hull({{0,0},{1,0},{0,Rational(1,3)}});
    assert(Geo::polygon_area(hull)==Rational(1,6));
    assert(Geo::contains(hull,{Rational(1,3),Rational(1,9)})==Location::inside);
    assert(Geo::orientation({0,0},{1,0},{1,Rational(1,10000000000000LL)})==1);
    const auto region=Geo::half_plane_intersection({{-1,0,0},{0,-1,0},{3,0,1},{0,1,1}});
    assert(region.kind==cp_geometry::RegionKind::POLYGON);
    assert(Geo::polygon_area(region.polygon)==Rational(1,3));
}

Q fraction(long long numerator,long long denominator=1) {
    return Q(numerator)/Q(denominator);
}

Q squared(const P& a,const P& b) {
    const Q dx=a.x-b.x,dy=a.y-b.y;
    return dx*dx+dy*dy;
}

std::vector<Neighbor> brute_neighbors(const std::vector<P>& points,const P& query,
                                    std::optional<std::size_t> excluded={}) {
    std::vector<Neighbor> result;
    for(std::size_t i=0;i<points.size();++i)
        if(!excluded||i!=*excluded) result.push_back({i,squared(points[i],query)});
    std::sort(result.begin(),result.end(),[](const Neighbor& a,const Neighbor& b) {
        return a.squared_distance!=b.squared_distance?a.squared_distance<b.squared_distance:a.id<b.id;
    });
    return result;
}

void compare(const std::vector<Neighbor>& actual,const std::vector<Neighbor>& expected) {
    assert(actual.size()==expected.size());
    for(std::size_t i=0;i<actual.size();++i) {
        assert(actual[i].id==expected[i].id);
        assert(actual[i].squared_distance==expected[i].squared_distance);
    }
}

void exact_degeneracies() {
    const Q denominator(std::string("1")+std::string(180,'0'));
    const Q tiny=Q(1)/denominator;
    const std::vector<P> triangle{{0,0},{tiny,0},{0,tiny}};
    const auto hull=cp_geometry::convex_hull(triangle);
    assert(hull.size()==3);
    assert(cp_geometry::area2(hull)==tiny*tiny);
    assert(cp_geometry::polygon_centroid(triangle)==P(tiny/3,tiny/3));
    assert(cp_geometry::convex_diameter2(hull)==Q(2)*tiny*tiny);
    const Polygon polygon(triangle);
    assert(polygon.contains({tiny/3,tiny/3})==Location::inside);
    assert(polygon.contains({0,tiny/3})==Location::boundary);
    assert(polygon.contains({-tiny,0})==Location::outside);
    const auto intersections=polygon.line_intersections(L({-tiny,tiny/3},{Q(2)*tiny,tiny/3}));
    assert(intersections.size()==2);
    assert(intersections[0]==P(0,tiny/3));
    assert(intersections[1]==P(Q(2)*tiny/3,tiny/3));
    const auto cut=cp_geometry::convex_cut(hull,L({tiny/2,0},{tiny/2,tiny}));
    assert(cp_geometry::polygon_area(cut)==Q(3)*tiny*tiny/8);
    auto reversed=hull;
    std::reverse(reversed.begin(),reversed.end());
    assert(Polygon::from_convex_hull(reversed).contains({tiny/3,tiny/3})==Location::inside);
    const Q huge(std::string("1")+std::string(110,'0'));
    const std::vector<P> shifted{{huge,huge},{huge+tiny,huge},{huge,huge+tiny}};
    assert(cp_geometry::polygon_centroid(shifted)==P(huge+tiny/3,huge+tiny/3));
    assert(cp_geometry::convex_hull(shifted).size()==3);

    const Tree tree(std::vector<P>{{1+tiny,0},{1,0},{1-tiny,0},{1,0}});
    assert(tree.nearest({1,0})->id==1);
    assert(tree.nearest({1,0},1)->id==3);
    const auto nearest=tree.k_nearest({1,0},4);
    assert(nearest[0].id==1&&nearest[1].id==3&&nearest[2].id==0&&nearest[3].id==2);
    assert(nearest[2].squared_distance==tiny*tiny);
    assert(tree.range_count({1,0},{1,0})==2);
    assert(tree.radius_search_squared({1,0},tiny*tiny).size()==4);
    assert(tree.radius_search({1,0},tiny).size()==4);
    assert(cp_geometry::closest_pair(std::vector<P>{{huge,0},{huge+tiny,0},{huge+1,0}})->squared_distance==tiny*tiny);

    const P reflected=cp_geometry::reflection(L({0,0},{1,1}),P(fraction(1,3),fraction(5,7)));
    assert(reflected==P(fraction(5,7),fraction(1,3)));
    const Q separation=cp_geometry::squared_segment_segment_distance(
        P(0,0),P(0,0),P(1,1),P(2,1));
    assert(separation==2);
    assert(cp_geometry::squared_segment_segment_distance(P(0,0),P(1,1),P(0,1),P(1,0))==0);
    assert(!cp_geometry::closest_pair(std::vector<P>{}));
    assert(Polygon({}).contains({0,0})==Location::outside);
    assert(Polygon({{tiny,0}}).contains({0,0})==Location::outside);
    assert(Polygon({{0,0},{tiny,0}}).contains({tiny/2,0})==Location::boundary);
    bool threw=false;
    try { (void)cp_geometry::polygon_centroid(std::vector<P>{{0,0},{1,0},{2,0}}); }
    catch(const std::invalid_argument&) { threw=true; }
    assert(threw);
    threw=false;
    try { (void)tree.radius_search_squared({1,0},Q(-1)); }
    catch(const std::invalid_argument&) { threw=true; }
    assert(threw);
}

void random_fractional_queries() {
    std::mt19937_64 random(892341671);
    auto coordinate=[&] {return fraction(int(random()%51)-25,1+random()%11);};
    auto point=[&] {return P(coordinate(),coordinate());};
    for(int iteration=0;iteration<100;++iteration) {
        std::vector<P> points(2+random()%22);
        for(auto& p:points) p=point();
        const auto pair=cp_geometry::closest_pair(points);
        Q expected=squared(points[0],points[1]);
        for(std::size_t i=0;i<points.size();++i)
            for(std::size_t j=0;j<i;++j) expected=(std::min)(expected,squared(points[i],points[j]));
        assert(pair&&pair->first!=pair->second);
        assert(pair->squared_distance==expected);
        assert(squared(points[pair->first],points[pair->second])==expected);
        const Polygon polygon(points);
        const auto& hull=polygon.vertices();
        Q diameter=0;
        for(const auto& a:hull) for(const auto& b:hull) diameter=(std::max)(diameter,squared(a,b));
        assert(cp_geometry::convex_diameter2(hull)==diameter);
        Tree tree(points);
        for(int query_index=0;query_index<12;++query_index) {
            const P query=point();
            const std::optional<std::size_t> excluded=query_index%2?
                std::optional<std::size_t>(random()%points.size()):std::nullopt;
            auto neighbors=brute_neighbors(points,query,excluded);
            const auto actual=tree.nearest({query.x,query.y},excluded);
            assert(actual->id==neighbors.front().id);
            assert(actual->squared_distance==neighbors.front().squared_distance);
            const std::size_t k=random()%(points.size()+3);
            auto prefix=neighbors;
            prefix.resize((std::min)(k,prefix.size()));
            compare(tree.k_nearest({query.x,query.y},k,excluded),prefix);
            const Q radius=fraction(random()%12,1+random()%5);
            std::vector<Neighbor> disk;
            for(const auto& candidate:neighbors) if(candidate.squared_distance<=radius*radius) disk.push_back(candidate);
            compare(tree.radius_search({query.x,query.y},radius,excluded),disk);
            compare(tree.radius_search_squared({query.x,query.y},radius*radius,excluded),disk);
            P lower=point(),upper=point();
            if(upper.x<lower.x) std::swap(lower.x,upper.x);
            if(upper.y<lower.y) std::swap(lower.y,upper.y);
            std::vector<std::size_t> ids;
            for(std::size_t i=0;i<points.size();++i)
                if(lower.x<=points[i].x&&points[i].x<=upper.x&&lower.y<=points[i].y&&points[i].y<=upper.y) ids.push_back(i);
            auto reported=tree.range_report({lower.x,lower.y},{upper.x,upper.y});
            std::sort(reported.begin(),reported.end());
            assert(reported==ids);
            assert(tree.range_count({lower.x,lower.y},{upper.x,upper.y})==ids.size());
            assert(polygon.contains(query)==cp_geometry::contains(hull,query));
            if(!hull.empty()) {
                const Q support=cp_geometry::dot(query,hull[polygon.support(query)]);
                for(const auto& vertex:hull) assert(cp_geometry::dot(query,vertex)<=support);
            }
        }
        const std::vector<P> other{point(),point(),point(),point()};
        std::vector<P> sums;
        for(const auto& a:points) for(const auto& b:other) sums.push_back(a+b);
        auto expected_hull=cp_geometry::convex_hull(sums);
        auto sum=cp_geometry::minkowski_sum(points,other);
        auto lex=[](const P& a,const P& b) {return a.x!=b.x?a.x<b.x:a.y<b.y;};
        std::sort(expected_hull.begin(),expected_hull.end(),lex);
        std::sort(sum.begin(),sum.end(),lex);
        assert(sum==expected_hull);
    }
}

#if defined(__SIZEOF_FLOAT128__) && __has_include(<quadmath.h>)
void quad_precision() {
    using F=__float128;
    using FP=cp_geometry::PointT<F>;
    F delta=1;
    for(int i=0;i<90;++i) delta/=2;
    const std::vector<FP> points{{1+delta,0},{1,0},{3,0}};
    const cp_spatial::KDTree2DT<F> tree(points);
    assert(tree.nearest({1,0})->id==1);
    assert(tree.k_nearest({1,0},3)[1].squared_distance==delta*delta);
    assert(cp_geometry::closest_pair(points)->squared_distance==delta*delta);
    const auto distance=cp_geometry::segment_segment_distance(FP(0,0),FP(0,0),FP(1+delta,0),FP(1+delta,0));
    static_assert(std::is_same_v<std::decay_t<decltype(distance)>,F>);
    assert(distance==1+delta);
    assert(tree.radius_search_squared({1,0},delta*delta).size()==2);
}
#endif
} // namespace

int main() {
    check_exact_geometry<cp_geometry::ExactGeometry<>>();
    check_exact_geometry<cp_geometry::ExactGeometry<__int128_t>>();
    static_assert(std::is_same_v<cp_geometry::ConvexPolygon,cp_geometry::ConvexPolygonT<long double>>);
    static_assert(std::is_same_v<cp_spatial::KDTree2D,cp_spatial::KDTree2DT<long double>>);
    static_assert(std::is_same_v<decltype(cp_geometry::closest_pair(std::vector<P>{})->squared_distance),Q>);
    const std::vector<cp_geometry::PointT<long long>> integers{{0,0},{2,0},{0,2}};
    assert(cp_geometry::convex_hull(integers).size()==3);
    assert(cp_geometry::convex_diameter2(integers)==8);
    const cp_spatial::KDTree2DT<long long> integer_tree(integers);
    assert(integer_tree.nearest({2,0})->id==1);
    exact_degeneracies();
    random_fractional_queries();
#if defined(__SIZEOF_FLOAT128__) && __has_include(<quadmath.h>)
    quad_precision();
#endif
    std::cout<<"rational algorithms: exact tiny/huge coordinates, 100 closest-pair/Minkowski comparisons, 1200 KD/convex queries and quad precision passed\n";
}
