#include "fraction/rational_base.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#ifndef CP_RATIONAL_FIXED_ONLY
#include "fraction/rational.hpp"
#include "geometry/algorithms.hpp"
#include "geometry/float/base.hpp"
#include "geometry/minimum_enclosing_circle.hpp"
#include "data_structure/kd_tree.hpp"
// Boost rational arithmetic is an independent test oracle, never production code.
#include <boost/multiprecision/cpp_int.hpp>
#endif

namespace {
template<class Exception,class Function> void throws(Function function) {
    bool caught=false;
    try { function(); } catch(const Exception&) { caught=true; }
    assert(caught);
}

template<class Integer> std::string decimal(Integer value) {
    const bool negative=value<0;
    std::string text;
    do {
        Integer digit=value%10;
        if(digit<0) digit=-digit;
        text.push_back(char('0'+int(digit)));
        value/=10;
    } while(value!=0);
    if(negative) text.push_back('-');
    std::reverse(text.begin(),text.end());
    return text;
}

template<class Integer> void fixed_boundaries() {
    using Q=cp_arithmetic::RationalT<Integer>;
    const Integer low=(std::numeric_limits<Integer>::lowest)();
    const Integer high=(std::numeric_limits<Integer>::max)();
    static_assert(std::is_convertible_v<int,Q>);
    static_assert(!std::is_convertible_v<Q,double>);
    static_assert(!std::is_constructible_v<Q,double>);
    static_assert(!std::is_constructible_v<Q,double,int>);
    static_assert(!std::is_constructible_v<Q,int,long double>);
    static_assert(std::is_same_v<decltype(std::declval<const Q&>().numerator()),const Integer&>);
    static_assert(std::is_same_v<decltype(std::declval<const Q&>().denominator()),const Integer&>);
    assert(Q().numerator()==0&&Q().denominator()==1);
    assert(Q(0,low)==0&&Q(0,low).denominator()==1);
    assert(Q(-6,-8)==Q(3,4)&&Q(6,-8)==Q(-3,4));
    assert(Q(low,low)==1&&Q(low,-2)==Q(-(low/2)));
    assert(Q(2,low)==Q(-1,-(low/2)));
    assert(Q(low,3).numerator()==low);
    assert(Q(low)/Q(low)==1&&Q(low,3)/Q(low,3)==1);
    assert(Q(low)+Q(high)==-1);
    assert(Q(high,2)*Q(2,high)==1);
    assert(Q(high-1,high)*Q(high,high-1)==1);
    assert(Q(1,high)+Q(1,high)==Q(2,high));
    assert(Q(high-1,high)+Q(1,high)==1);
    assert(Q(high,high-1)<Q(high-1,high-2));
    assert(-Q(high,high-1)>-Q(high-1,high-2));
    assert(Q(low,high)<Q(low+1,high));
    assert(Q(low)<-1&&Q(high)>1&&0<Q(1,high));
    assert(+Q(-2,3)==Q(-2,3)&&-Q(-2,3)==Q(2,3));
    assert(Q(2,3)+1==Q(5,3)&&1+Q(2,3)==Q(5,3));
    assert(1/Q(2,3)==Q(3,2)&&2*Q(2,3)==Q(4,3));
    throws<std::domain_error>([] { (void)Q(1,0); });
    throws<std::domain_error>([] { (void)(Q(0)/Q(0)); });
    throws<std::overflow_error>([&] { (void)Q(1,low); });
    throws<std::overflow_error>([&] { (void)Q(low,-1); });
    throws<std::overflow_error>([&] { (void)-Q(low); });
    throws<std::overflow_error>([&] { (void)(Q(high)+1); });
    throws<std::overflow_error>([&] { (void)(Q(low)-1); });
    throws<std::overflow_error>([&] { (void)(Q(low)/Q(-1)); });
    throws<std::overflow_error>([&] { (void)(Q(high)*2); });
    // The documented fixed-width contract permits a checked intermediate to
    // overflow even though a final algebraic cancellation could fit.
    try { assert(Q(high,2)+Q(-high,3)==Q(high,6)); }
    catch(const std::overflow_error&) {}

    Q value(high);
    throws<std::overflow_error>([&] { value+=Q(1); }); assert(value==Q(high));
    throws<std::overflow_error>([&] { value*=Q(2); }); assert(value==Q(high));
    value=Q(low);
    throws<std::overflow_error>([&] { value-=Q(1); }); assert(value==Q(low));
    value=Q(3,5);
    throws<std::domain_error>([&] { value/=Q(0); }); assert(value==Q(3,5));
    value=Q(2,3); value+=value; assert(value==Q(4,3));
    value=Q(2,3); value*=value; assert(value==Q(4,9));
    value=Q(2,3); value/=value; assert(value==1);
    value=Q(2,3); value-=value; assert(value==0&&value.denominator()==1);
    assert(static_cast<double>(Q(1,3))==1.0/3);
    assert(static_cast<float>(Q(-2,7))==-2.0F/7);
    assert(static_cast<long double>(Q(high,3))==static_cast<long double>(high)/3);
#if defined(__SIZEOF_FLOAT128__)
    static_assert(!std::is_constructible_v<Q,__float128>);
    const __float128 converted=static_cast<__float128>(Q(1,3));
    assert(converted==__float128(1)/3);
#endif

    assert(Q("+0012/-0018")==Q(-2,3));
    assert(Q("-0/-9")==0&&Q("-0/-9").denominator()==1);
    assert(Q(decimal(low))==Q(low)&&Q(decimal(high))==Q(high));
    assert(Q(std::string("2/")+decimal(low))==Q(2,low));
    for(const char* invalid:{"","+","-","1/","/2","1//2","1/2/3"," 1","1 ",
                             "1 /2","1/ 2","1e3","nan","0x10","++1","--2","1/+"})
        throws<std::invalid_argument>([&] { (void)Q(invalid); });
    throws<std::domain_error>([] { (void)Q("1/0"); });
    throws<std::overflow_error>([&] { (void)Q(decimal(high)+"0"); });

    std::ostringstream printed;
    printed<<Q(-6,8)<<' '<<Q(5)<<' '<<Q(0,-7)<<' '<<Q(low);
    assert(printed.str()=="-3/4 5 0 "+decimal(low));
    std::istringstream parsed("  -6/8 +5 -0/-17");
    Q first,second,third;
    parsed>>first>>second>>third;
    assert(first==Q(-3,4)&&second==5&&third==0&&!parsed.fail());
    for(const std::string& token:{std::string("oops"),std::string("1/0"),std::string("1/2x"),decimal(high)+"0"}) {
        std::istringstream input(token); value=Q(7,9); input>>value;
        assert(input.fail()&&value==Q(7,9));
    }
    std::istringstream absent; value=Q(7,9); absent>>value;
    assert(absent.fail()&&value==Q(7,9));
    std::istringstream masked("invalid"); masked.exceptions(std::ios::failbit);
    throws<std::ios_base::failure>([&] { masked>>value; });
    assert(value==Q(7,9));
}

#ifndef CP_RATIONAL_FIXED_ONLY
using Big=boost::multiprecision::cpp_int;
using Oracle=boost::multiprecision::cpp_rational;

template<class Q> void equal(const Q& actual,const Oracle& expected) {
    assert(Big(actual.numerator())==boost::multiprecision::numerator(expected));
    assert(Big(actual.denominator())==boost::multiprecision::denominator(expected));
}
template<class Q> void order(const Q& a,const Q& b,const Oracle& expected_a,const Oracle& expected_b) {
    assert((a<b)==(expected_a<expected_b));
    assert((a>b)==(expected_a>expected_b));
    assert((a<=b)==(expected_a<=expected_b));
    assert((a>=b)==(expected_a>=expected_b));
    assert((a==b)==(expected_a==expected_b));
    assert((a!=b)==(expected_a!=expected_b));
}
template<class Integer> void differential(std::uint64_t seed,int count,std::uint64_t bound) {
    using Q=cp_arithmetic::RationalT<Integer>;
    std::mt19937_64 random(seed);
    auto number=[&] { return Integer(std::int64_t(random()%(2*bound+1))-std::int64_t(bound)); };
    for(int i=0;i<count;++i) {
        const Integer an=number(),ad=Integer(1+random()%bound),bn=number(),bd=Integer(1+random()%bound);
        const Q a(an,ad),b(bn,bd);
        const Oracle oa{Big(an),Big(ad)},ob{Big(bn),Big(bd)};
        equal(a,oa); equal(b,ob);
        equal(a+b,oa+ob); equal(a-b,oa-ob); equal(a*b,oa*ob);
        if(bn!=0) equal(a/b,oa/ob);
        order(a,b,oa,ob);
        Q changed=a; changed+=b; equal(changed,oa+ob);
        changed=a; changed-=b; equal(changed,oa-ob);
        changed=a; changed*=b; equal(changed,oa*ob);
        if(bn!=0) { changed=a; changed/=b; equal(changed,oa/ob); }
    }
}

void wide_comparisons() {
    using Q=cp_arithmetic::Rational64;
    std::mt19937_64 random(817321);
    for(int i=0;i<6000;++i) {
        auto signed_value=[&] {
            const std::int64_t value=std::int64_t(random()>>1);
            return random()&1?-value:value;
        };
        const auto an=signed_value(),bn=signed_value();
        const std::int64_t ad=std::int64_t((random()>>1)|1),bd=std::int64_t((random()>>1)|1);
        const Q a(an,ad),b(bn,bd);
        order(a,b,Oracle(Big(an),Big(ad)),Oracle(Big(bn),Big(bd)));
    }
    const std::int64_t a=7540113804746346429LL,b=4660046610375530309LL,c=2880067194370816120LL;
    order(Q(a,b),Q(b,c),Oracle(Big(a),Big(b)),Oracle(Big(b),Big(c)));
    order(Q(-a,b),Q(-b,c),Oracle(Big(-a),Big(b)),Oracle(Big(-b),Big(c)));
    throws<std::overflow_error>([] { (void)Q((std::numeric_limits<std::uint64_t>::max)()); });
#if defined(__SIZEOF_INT128__)
    const __int128 beyond=__int128((std::numeric_limits<std::int64_t>::max)())+1;
    throws<std::overflow_error>([&] { (void)Q(beyond); });
    throws<std::overflow_error>([&] { (void)Q(1,beyond); });
#endif
}

void arbitrary_precision() {
    using Q=cp_arithmetic::Rational;
    const Big huge=Big(1)<<20000;
    const Q ratio(huge+1,huge-1),reciprocal(huge-1,huge+1);
    assert(ratio>1&&reciprocal<1&&ratio*reciprocal==1);
    assert(ratio-ratio==0&&ratio/ratio==1);
    assert(static_cast<double>(ratio)==1&&static_cast<long double>(ratio)==1);
#if defined(__SIZEOF_FLOAT128__) && defined(QUADMATH_H) && defined(BOOST_MP_FLOAT128_HPP)
    assert(static_cast<__float128>(ratio)==1);
    assert(static_cast<__float128>(Q(1,3))==__float128(1)/3);
#endif
    const Q parsed(Big(huge+1).str()+"/"+Big(huge-1).str());
    assert(parsed==ratio);
    std::stringstream stream; stream<<ratio; Q read; stream>>read; assert(read==ratio);
    std::mt19937_64 random(9918321);
    for(int i=0;i<160;++i) {
        Big an=(Big(random())<<180)+random(),bn=(Big(random())<<200)+random();
        const Big ad=(Big(random())<<128)+random()+1,bd=(Big(random())<<160)+random()+1;
        if(random()&1) an=-an;
        if(random()&1) bn=-bn;
        const Q a(an,ad),b(bn,bd);
        const Oracle oa(an,ad),ob(bn,bd);
        equal(a+b,oa+ob); equal(a-b,oa-ob); equal(a*b,oa*ob); equal(a/b,oa/ob);
        order(a,b,oa,ob);
    }
}

template<class Q> void geometry() {
    using P=cp_geometry::PointT<Q>;
    const std::vector<P> triangle{{0,0},{Q(1,3),0},{0,Q(1,7)}};
    const auto hull=cp_geometry::convex_hull(triangle);
    assert(hull.size()==3&&cp_geometry::polygon_area(hull)==Q(1,42));
    assert(cp_geometry::polygon_centroid(hull)==P(Q(1,9),Q(1,21)));
    const cp_geometry::ConvexPolygonT<Q> polygon(triangle);
    assert(polygon.contains(P(Q(1,10),Q(1,20)))==cp_geometry::Location::inside);
    const auto nearest=cp_geometry::closest_pair(triangle);
    assert(nearest&&nearest->squared_distance==Q(1,49));
    const std::vector<cp_geometry::HalfPlaneT<Q>> constraints{{1,0,Q(1,3)},{-1,0,0},{0,1,Q(1,7)},{0,-1,0}};
    const auto region=cp_geometry::half_plane_intersection(constraints);
    assert(region.kind==cp_geometry::RegionKind::POLYGON&&cp_geometry::polygon_area(region.polygon)==Q(1,21));
    const auto disk=cp_geometry::minimum_enclosing_circle_squared(triangle);
    assert(disk&&disk->center==P(Q(1,6),Q(1,14))&&disk->radius_squared==Q(29,882));
    const cp_spatial::KDTree2DT<Q> tree(triangle);
    assert(tree.nearest({0,0})->id==0&&tree.radius_search_squared({0,0},Q(1,49)).size()==2);
}
#endif
} // namespace

int main() {
    static_assert(std::is_same_v<cp_arithmetic::Rational64,cp_arithmetic::RationalT<std::int64_t>>);
    fixed_boundaries<std::int64_t>();
#if defined(__SIZEOF_INT128__)
    fixed_boundaries<__int128>();
#endif
#ifndef CP_RATIONAL_FIXED_ONLY
    differential<std::int64_t>(617891,4000,100000);
#if defined(__SIZEOF_INT128__)
    differential<__int128>(771281,1200,1000000000000ULL);
#endif
    wide_comparisons();
    arbitrary_precision();
    geometry<cp_arithmetic::Rational64>();
#if defined(__SIZEOF_INT128__)
    geometry<cp_arithmetic::Rational128>();
#endif
    geometry<cp_arithmetic::Rational>();
    std::cout<<"rational type: 5200 arithmetic oracle cases, 6000 full-width comparisons, 160 big cases, geometry and boundaries passed\n";
#else
    std::cout<<"rational fixed-only: standard headers, int64/int128 boundaries, overflow, streams and floating casts passed\n";
#endif
}
