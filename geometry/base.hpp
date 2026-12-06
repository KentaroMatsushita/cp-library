#pragma once
// Single-file template for basic planar geometry.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <deque>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>
#if defined(__SIZEOF_FLOAT128__) && __has_include(<quadmath.h>)
#include <quadmath.h>
#endif

namespace cp_geometry {
using Real = long double;
inline constexpr Real eps = 1e-12L;
template<class T> inline constexpr bool is_floating_v = std::is_floating_point_v<T>;
#if defined(__SIZEOF_FLOAT128__)
using Float128 = __float128;
template<> inline constexpr bool is_floating_v<Float128> = true;
#endif

namespace scalar_detail {
#if defined(__SIZEOF_FLOAT128__)
inline bool binary128_is_finite(Float128 value) {
    // Inspect IEEE binary128 directly; -ffast-math may fold isfinite to true.
    unsigned __int128 bits;
    __builtin_memcpy(&bits,&value,sizeof(bits));
    return ((bits>>112)&0x7fff)!=0x7fff;
}
#endif
template<class T> T standard_math_input(T value) {
#if defined(__SIZEOF_FLOAT128__) && !defined(QUADMATH_H)
    static_assert(!std::is_same_v<T,Float128>,
        "Include <quadmath.h> before this code to use __float128 math; link with -lquadmath");
#endif
    return value;
}
} // namespace scalar_detail
template<class T> struct ScalarTraits : std::numeric_limits<T> {
    static T tolerance() {
        if constexpr (std::is_floating_point_v<T>) return T(eps);
        else return T(0);
    }
};
template<class T> T tolerance() { return ScalarTraits<T>::tolerance(); }
template<class T> constexpr void require_field() {
    static_assert(!std::numeric_limits<T>::is_integer, "Use Rational for exact division of integer coordinates");
}
template<class T> int sign(const T& value) {
    return (value > tolerance<T>()) - (value < -tolerance<T>());
}
template<class T> T scalar_abs(const T& value) { return value < 0 ? -value : value; }
template<class T> bool is_finite(const T& value) {
    if constexpr (std::is_floating_point_v<T>) return std::isfinite(value);
#if defined(__SIZEOF_FLOAT128__)
    else if constexpr (std::is_same_v<T,Float128>) return scalar_detail::binary128_is_finite(value);
#endif
    else return true;
}
template<class T> T scalar_sqrt(T x) { return std::sqrt(scalar_detail::standard_math_input(x)); }
template<class T> T scalar_hypot(T x,T y) { return std::hypot(scalar_detail::standard_math_input(x),y); }
template<class T> T scalar_acos(T x) { return std::acos(scalar_detail::standard_math_input(x)); }
template<class T> T scalar_atan2(T y,T x) { return std::atan2(scalar_detail::standard_math_input(y),x); }
template<class T> T scalar_sin(T x) { return std::sin(scalar_detail::standard_math_input(x)); }
template<class T> T scalar_cos(T x) { return std::cos(scalar_detail::standard_math_input(x)); }
template<class T> T scalar_fmin(T x,T y) { return std::fmin(scalar_detail::standard_math_input(x),y); }
template<class T> T scalar_fmax(T x,T y) { return std::fmax(scalar_detail::standard_math_input(x),y); }
template<class T> T scalar_frexp(T x,int* exponent) { return std::frexp(scalar_detail::standard_math_input(x),exponent); }
template<class T> T scalar_ldexp(T x,int exponent) { return std::ldexp(scalar_detail::standard_math_input(x),exponent); }
template<class T> T scalar_trunc(T x) { return std::trunc(scalar_detail::standard_math_input(x)); }
template<class T> T scalar_nextafter(T x,T y) { return std::nextafter(scalar_detail::standard_math_input(x),y); }
template<class T> T scalar_fma(T x,T y,T z) {
    if constexpr (is_floating_v<T>) return std::fma(scalar_detail::standard_math_input(x),y,z);
    else return x*y+z;
}

// These exact binary128 constants need neither declarations nor libquadmath.
#if defined(__SIZEOF_FLOAT128__)
namespace scalar_detail {
constexpr Float128 power_of_two(int exponent) {
    Float128 result=1, factor=exponent<0?Float128(0.5):Float128(2);
    unsigned remaining=exponent<0?unsigned(-exponent):unsigned(exponent);
    while (remaining) {
        if (remaining&1) result*=factor;
        remaining>>=1;
        if (remaining) factor*=factor;
    }
    return result;
}
} // namespace scalar_detail
template<> struct ScalarTraits<Float128> {
    static constexpr int radix=2, digits=113, min_exponent=-16381, max_exponent=16384;
    static constexpr Float128 epsilon() { return Float128(0x1p-112L); }
    static constexpr Float128 infinity() { return __builtin_huge_valq(); }
    static constexpr Float128 quiet_NaN() { return __builtin_nanq(""); }
    static constexpr Float128 max() { return (2-epsilon())*scalar_detail::power_of_two(16383); }
    static constexpr Float128 min() { return scalar_detail::power_of_two(-16382); }
    static constexpr Float128 denorm_min() { return scalar_detail::power_of_two(-16494); }
    static constexpr Float128 tolerance() { return Float128(1e-30L); }
};
inline bool is_finite(Float128 x) { return scalar_detail::binary128_is_finite(x); }
#endif

// A header's presence on disk does not mean an include-free paste loaded it.
// Bind quadmath only after its real declarations have been included.
// Programs using these overloads link with -lquadmath.
#if defined(__SIZEOF_FLOAT128__) && defined(QUADMATH_H)
inline Float128 scalar_sqrt(Float128 x) { return sqrtq(x); }
inline Float128 scalar_hypot(Float128 x,Float128 y) { return hypotq(x,y); }
inline Float128 scalar_acos(Float128 x) { return acosq(x); }
inline Float128 scalar_atan2(Float128 y,Float128 x) { return atan2q(y,x); }
inline Float128 scalar_sin(Float128 x) { return sinq(x); }
inline Float128 scalar_cos(Float128 x) { return cosq(x); }
inline Float128 scalar_fmin(Float128 x,Float128 y) { return fminq(x,y); }
inline Float128 scalar_fmax(Float128 x,Float128 y) { return fmaxq(x,y); }
inline Float128 scalar_frexp(Float128 x,int* exponent) { return frexpq(x,exponent); }
inline Float128 scalar_ldexp(Float128 x,int exponent) { return ldexpq(x,exponent); }
inline Float128 scalar_trunc(Float128 x) { return truncq(x); }
inline Float128 scalar_nextafter(Float128 x,Float128 y) { return nextafterq(x,y); }
inline Float128 scalar_fma(Float128 x,Float128 y,Float128 z) { return fmaq(x,y,z); }
#endif
template<class T> using floating_t = std::conditional_t<is_floating_v<T>,T,Real>;
template<class To,class From> struct ScalarCast {
    static To cast(const From& value) { return static_cast<To>(value); }
};
template<class To,class From> To scalar_cast(const From& value) { return ScalarCast<To,From>::cast(value); }
} // namespace cp_geometry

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
    T dot(const PointT& p) const { return x*p.x + y*p.y; }
    T cross(const PointT& p) const { return x*p.y - y*p.x; }
    T norm2() const { return dot(*this); }
    T distance2(const PointT& p) const { return (*this-p).norm2(); }
    PointT perpendicular() const { return {-y,x}; }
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
template<class T = Real> T dot(const PointT<T>& a, const PointT<T>& b) { return a.dot(b); }
template<class T = Real> T cross(const PointT<T>& a, const PointT<T>& b) { return a.cross(b); }
template<class T = Real> T norm2(const PointT<T>& p) { return p.norm2(); }
template<class T = Real> PointT<T> perpendicular(const PointT<T>& p) { return p.perpendicular(); }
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

// Exact lexicographic ordering is intentional: epsilon ordering is not transitive.
template<class T=Real>
std::vector<PointT<T>> convex_hull(std::vector<PointT<T>> p) {
    using Point=PointT<T>;
    std::sort(p.begin(),p.end(),[](const Point& a,const Point& b){return a.x!=b.x?a.x<b.x:a.y<b.y;});
    p.erase(std::unique(p.begin(),p.end(),[](const Point& a,const Point& b){return a.x==b.x&&a.y==b.y;}),p.end());
    if(p.size()<3) return p;
    std::vector<Point> h;
    for(const Point& q:p) {
        while(h.size()>1 && sign(cross(h.back()-h[h.size()-2],q-h.back()))<=0) h.pop_back();
        h.push_back(q);
    }
    std::size_t lower=h.size();
    for(int i=int(p.size())-2;i>=0;--i) {
        while(h.size()>lower && sign(cross(h.back()-h[h.size()-2],p[i]-h.back()))<=0) h.pop_back();
        h.push_back(p[i]);
    }
    h.pop_back(); return h;
}
template<class T=Real>
int angle_half(const PointT<T>& p) { return p.y<0 || (p.y==0&&p.x<0); }
template<class T=Real>
bool angle_less(const PointT<T>& a,const PointT<T>& b) {
    if(angle_half(a)!=angle_half(b)) return angle_half(a)<angle_half(b);
    return cross(a,b)>0;
}

template<class T=Real>
class ConvexPolygonT {
    using Point=PointT<T>;
    using Line=LineT<T>;
    std::vector<Point> p_;
    std::vector<std::pair<Point,int>> edges_;
    void index_edges() {
        edges_.clear();
        if(p_.size()<3) return;
        edges_.reserve(p_.size());
        for(int i=0;i<int(p_.size());++i) edges_.push_back({p_[(i+1)%p_.size()]-p_[i],i});
        auto first=std::min_element(edges_.begin(),edges_.end(),
            [](const auto& a,const auto& b){return angle_less(a.first,b.first);});
        std::rotate(edges_.begin(),first,edges_.end());
    }
public:
    // Arbitrary point cloud: strict CCW hull and index, O(N log N).
    explicit ConvexPolygonT(std::vector<Point> points):p_(convex_hull(std::move(points))) { index_edges(); }
    // O(N) construction from an already strict convex hull, CW or CCW.
    // No repeated closing vertex or intermediate collinear vertices are allowed.
    // The caller must supply a simple convex polygon, not a general point cloud.
    static ConvexPolygonT from_convex_hull(std::vector<Point> hull) {
        ConvexPolygonT result({});
        if(hull.size()>2) {
            if(area2(hull)<0) std::reverse(hull.begin(),hull.end());
            for(std::size_t i=0;i<hull.size();++i)
                if(sign(cross(hull[(i+1)%hull.size()]-hull[i],
                              hull[(i+2)%hull.size()]-hull[(i+1)%hull.size()]))<=0)
                    throw std::invalid_argument("strict convex hull required");
        }
        result.p_=std::move(hull);
        result.index_edges();
        return result;
    }
    const std::vector<Point>& vertices() const { return p_; }
    Location contains(const Point& q) const {
        int n=int(p_.size());
        if(n==0) return Location::outside;
        if(n==1) return near(p_[0],q)?Location::boundary:Location::outside;
        if(n==2) return on_segment(p_[0],p_[1],q)?Location::boundary:Location::outside;
        int a=sign(cross(p_[1]-p_[0],q-p_[0]));
        int b=sign(cross(p_.back()-p_[0],q-p_[0]));
        if(a<0||b>0) return Location::outside;
        if(a==0) return on_segment(p_[0],p_[1],q)?Location::boundary:Location::outside;
        if(b==0) return on_segment(p_[0],p_.back(),q)?Location::boundary:Location::outside;
        int l=1,r=n-1;
        while(r-l>1) {int m=(l+r)/2; if(cross(p_[m]-p_[0],q-p_[0])>=0) l=m; else r=m;}
        int s=sign(cross(p_[r]-p_[l],q-p_[l]));
        return s<0?Location::outside:s==0?Location::boundary:Location::inside;
    }
    // Index maximizing dot(direction,vertex). O(log N), ties arbitrary.
    int support(const Point& direction) const {
        if(p_.empty()) throw std::invalid_argument("empty polygon");
        if(p_.size()<3 || norm2(direction)==0) {
            int k=0; for(int i=1;i<int(p_.size());++i) if(dot(direction,p_[i])>dot(direction,p_[k])) k=i;
            return k;
        }
        Point target=perpendicular(direction);
        auto it=std::lower_bound(edges_.begin(),edges_.end(),target,
            [](const auto& e,const Point& t){return angle_less(e.first,t);});
        return (it==edges_.end()?edges_.front():*it).second;
    }
    // Boundary intersection: zero, one, or two points, ordered along the line.
    // A coinciding polygon edge returns its two endpoints. O(log N).
    std::vector<Point> line_intersections(const Line& line) const {
        static_assert(!std::numeric_limits<T>::is_integer,"intersections require rational or floating-point coordinates");
        std::vector<Point> out;
        int n=int(p_.size()); if(n==0) return out;
        Point v=line.direction();
        auto f=[&](int i){return cross(v,p_[i]-line.a);};
        auto add=[&](const Point& q){for(const Point& r:out) if(near(q,r)) return; out.push_back(q);};
        if(n<3) {
            for(const Point& q:p_) if(sign(cross(v,q-line.a))==0) add(q);
            if(n==2 && sign(f(0))*sign(f(1))<0) add(p_[0]+(p_[1]-p_[0])*(f(0)/(f(0)-f(1))));
        } else {
            int hi=support(perpendicular(v)),lo=support(perpendicular(v)*T(-1));
            if(sign(f(lo))>0||sign(f(hi))<0) return out;
            for(int step:{-1,1}) {
                auto index=[&](int k){return (lo+step*k+n)%n;};
                int len=step==1?(hi-lo+n)%n:(lo-hi+n)%n;
                int l=0,r=len;
                while(r-l>1) {int m=(l+r)/2; if(f(index(m))<0) l=m; else r=m;}
                int a=index(l),b=index(r);
                if(sign(f(a))==0) add(p_[a]);
                if(sign(f(b))==0) add(p_[b]);
                if(sign(f(a))*sign(f(b))<0) add(p_[a]+(p_[b]-p_[a])*(f(a)/(f(a)-f(b))));
            }
            // Support plateaus have at most two vertices in a strict hull.
            for(int k:{lo,hi}) if(sign(f(k))==0) {
                add(p_[k]);
                for(int j:{(k+1)%n,(k+n-1)%n}) if(sign(f(j))==0) add(p_[j]);
            }
        }
        std::sort(out.begin(),out.end(),[&](const Point& a,const Point& b){return dot(v,a)<dot(v,b);});
        return out;
    }
};
using ConvexPolygon=ConvexPolygonT<Real>;

// Rotating calipers on a strict CCW convex hull. O(N).
template<class T=Real>
T convex_diameter2(const std::vector<PointT<T>>& p) {
    int n=int(p.size()); if(n<2) return 0;
    if(n==2) return norm2(p[0]-p[1]);
    T ans=0; int j=1;
    for(int i=0;i<n;++i) {
        PointT<T> e=p[(i+1)%n]-p[i];
        while(cross(e,p[(j+1)%n]-p[i])>cross(e,p[j]-p[i])+tolerance<T>()) j=(j+1)%n;
        ans=std::max({ans,norm2(p[i]-p[j]),norm2(p[(i+1)%n]-p[j])});
    }
    return ans;
}
// Clip a convex polygon by the closed left half-plane of a directed line. O(N).
template<class T=Real>
std::vector<PointT<T>> convex_cut(const std::vector<PointT<T>>& p,const LineT<T>& l) {
    static_assert(!std::numeric_limits<T>::is_integer,"convex_cut requires rational or floating-point coordinates");
    std::vector<PointT<T>> q;
    for(std::size_t i=0;i<p.size();++i) {
        const PointT<T>& a=p[i];
        const PointT<T>& b=p[(i+1)%p.size()];
        T x=cross(l.direction(),a-l.a),y=cross(l.direction(),b-l.a);
        if(sign(x)>=0) q.push_back(a);
        if(sign(x)*sign(y)<0) q.push_back(a+(b-a)*(x/(x-y)));
    }
    return q;
}

} // namespace cp_geometry

namespace cp_geometry {

template<class T = Real> struct CircleT {
    using Scalar = T;
    PointT<T> center;
    T radius;
    CircleT(PointT<T> center, T radius) : center(std::move(center)), radius(std::move(radius)) {
        if (!is_finite(this->center.x) || !is_finite(this->center.y) ||
            !is_finite(this->radius) || this->radius < 0)
            throw std::invalid_argument("circle needs a finite center and nonnegative radius");
    }
};
using Circle = CircleT<Real>;

// Rational centers and squared radii are closed under diameter/circumcircle
// constructions and minimum enclosing disks, even when the radius is irrational.
template<class T = Real> struct SquaredCircleT {
    using Scalar = T;
    PointT<T> center;
    T radius_squared;
    SquaredCircleT(PointT<T> center, T radius_squared)
        : center(std::move(center)), radius_squared(std::move(radius_squared)) {
        if (!is_finite(this->center.x) || !is_finite(this->center.y) ||
            !is_finite(this->radius_squared) || this->radius_squared < 0)
            throw std::invalid_argument("circle needs a finite center and nonnegative squared radius");
    }
};

template<class T = Real> struct CircleIntersectionT {
    bool coincident = false;
    std::vector<PointT<T>> points;
};
using CircleIntersection = CircleIntersectionT<Real>;

template<class T = Real> struct CommonTangentT {
    PointT<T> first_contact, second_contact;
    LineT<T> line;
};
using CommonTangent = CommonTangentT<Real>;

template<class T = Real> struct CircleTangentsT {
    bool coincident = false;
    std::vector<CommonTangentT<T>> tangents;
};
using CircleTangents = CircleTangentsT<Real>;

namespace circle_detail {
template<class T> struct ScalarOf;
template<class T> struct ScalarOf<CircleT<T>> { using Type = T; };
template<class T> struct ScalarOf<SquaredCircleT<T>> { using Type = T; };
template<class C> using scalar_t = typename ScalarOf<std::decay_t<C>>::Type;
template<class... T> using floating_common_t = std::common_type_t<floating_t<T>...>;

template<class To, class From> CircleT<To> cast_circle(const CircleT<From>& circle) {
    return {point_cast<To>(circle.center), scalar_cast<To>(circle.radius)};
}
template<class To, class From> CircleT<To> cast_circle(const SquaredCircleT<From>& circle) {
    const To squared = scalar_cast<To>(circle.radius_squared);
    if (!is_finite(squared)) throw std::overflow_error("squared radius is outside the floating range");
    return {point_cast<To>(circle.center), scalar_sqrt(squared)};
}

namespace floating {
template<class T>
inline T circle_area(const CircleT<T>& circle) {
    return scalar_acos(T(-1)) * circle.radius * circle.radius;
}

template<class T>
inline CircleT<T> circle_from_diameter(PointT<T> first, PointT<T> second) {
    return CircleT<T>((first + second) / 2, scalar_hypot(first.x-second.x, first.y-second.y) / 2);
}

// Three noncollinear points; the computation is translated to the first point.
template<class T>
inline CircleT<T> circumcircle(PointT<T> first, PointT<T> second, PointT<T> third) {
    const PointT<T> second_delta = second-first, third_delta = third-first;
    const T determinant = 2 * cross(second_delta, third_delta);
    if (determinant == 0)
        throw std::invalid_argument("circumcircle needs three noncollinear points");
    const PointT<T> offset = (perpendicular(second_delta)*norm2(third_delta) -
                          perpendicular(third_delta)*norm2(second_delta)) / determinant;
    const PointT<T> center = first + offset;
    return CircleT<T>(center, scalar_hypot(offset.x, offset.y));
}

template<class T>
inline CircleT<T> incircle(PointT<T> first, PointT<T> second, PointT<T> third) {
    const T first_weight = scalar_hypot(second.x-third.x, second.y-third.y);
    const T second_weight = scalar_hypot(first.x-third.x, first.y-third.y);
    const T third_weight = scalar_hypot(first.x-second.x, first.y-second.y);
    const T perimeter = first_weight+second_weight+third_weight;
    const T twice_area = scalar_abs(cross(second-first, third-first));
    if (twice_area == 0 || perimeter == 0)
        throw std::invalid_argument("incircle needs three noncollinear points");
    return CircleT<T>((first*first_weight+second*second_weight+third*third_weight)/perimeter,
                  twice_area/perimeter);
}

// Boundary intersections, ordered along line.direction(); tangent points occur once.
template<class T>
inline std::vector<PointT<T>> line_circle_intersections(const LineT<T>& line, const CircleT<T>& circle) {
    const PointT<T> delta = line.direction();
    const T length = scalar_hypot(delta.x, delta.y);
    const PointT<T> unit = delta/length;
    const PointT<T> center_delta = circle.center-line.a;
    const T signed_distance = cross(unit, center_delta);
    const T distance = scalar_abs(signed_distance);
    if (distance > circle.radius+tolerance<T>()) return {};
    const PointT<T> foot = line.a+unit*dot(center_delta, unit);
    if (scalar_abs(distance-circle.radius) <= tolerance<T>()) return {foot};
    const T offset = scalar_sqrt(scalar_fmax(T(0),
        (circle.radius-distance)*(circle.radius+distance)));
    return {foot-unit*offset, foot+unit*offset};
}

// Segment endpoints may coincide. Points are ordered from first toward second.
template<class T>
inline std::vector<PointT<T>> segment_circle_intersections(PointT<T> first, PointT<T> second,
                                                      const CircleT<T>& circle) {
    const PointT<T> delta = second-first;
    const T length = scalar_hypot(delta.x, delta.y);
    if (length == 0) {
        const T distance = scalar_hypot(first.x-circle.center.x, first.y-circle.center.y);
        return scalar_abs(distance-circle.radius) <= tolerance<T>() ? std::vector<PointT<T>>{first}
                                                     : std::vector<PointT<T>>{};
    }
    const PointT<T> unit = delta/length;
    const PointT<T> center_delta = circle.center-first;
    const T distance = scalar_abs(cross(unit, center_delta));
    if (distance > circle.radius+tolerance<T>()) return {};
    const T along = dot(center_delta, unit);
    const T offset = scalar_abs(distance-circle.radius) <= tolerance<T>() ? 0 :
        scalar_sqrt(scalar_fmax(T(0), (circle.radius-distance)*(circle.radius+distance)));
    std::vector<PointT<T>> result;
    for (T coordinate : {along-offset, along+offset}) {
        if (coordinate < -tolerance<T>() || coordinate > length+tolerance<T>()) continue;
        coordinate = scalar_fmax(T(0), scalar_fmin(length, coordinate));
        const PointT<T> point = first+unit*coordinate;
        if (result.empty() || !near(result.back(), point)) result.push_back(point);
    }
    return result;
}


template<class T>
inline CircleIntersectionT<T> circle_intersections(const CircleT<T>& first, const CircleT<T>& second) {
    const PointT<T> delta = second.center-first.center;
    const T distance = scalar_hypot(delta.x, delta.y);
    if (distance == 0) {
        if (first.radius != second.radius) return {};
        if (first.radius == 0) return {false, {first.center}};
        return {true, {}};
    }
    if (first.radius == 0) {
        return scalar_abs(distance-second.radius) <= tolerance<T>()
            ? CircleIntersectionT<T>{false, {first.center}} : CircleIntersectionT<T>{};
    }
    if (second.radius == 0) {
        return scalar_abs(distance-first.radius) <= tolerance<T>()
            ? CircleIntersectionT<T>{false, {second.center}} : CircleIntersectionT<T>{};
    }
    const T radius_sum = first.radius+second.radius;
    const T radius_difference = first.radius-second.radius;
    if (distance > radius_sum+tolerance<T>() || distance < scalar_abs(radius_difference)-tolerance<T>()) return {};
    const PointT<T> unit = delta/distance;
    const T along = (distance + radius_difference*radius_sum/distance)/2;
    const PointT<T> foot = first.center+unit*along;
    if (scalar_abs(distance-radius_sum) <= tolerance<T>() ||
        scalar_abs(distance-scalar_abs(radius_difference)) <= tolerance<T>()) return {false, {foot}};
    const T height = scalar_sqrt(scalar_fmax(T(0),
        (first.radius-along)*(first.radius+along)));
    const PointT<T> normal = perpendicular(unit)*height;
    return {false, {foot-normal, foot+normal}};
}

// Area of the intersection of the two closed disks. O(1).
template<class T>
inline T circle_overlap_area(const CircleT<T>& first, const CircleT<T>& second) {
    const T radius_min = scalar_fmin(first.radius, second.radius);
    if (radius_min == 0) return 0;
    const T distance = scalar_hypot(second.center.x-first.center.x,
                                   second.center.y-first.center.y);
    const T radius_sum = first.radius+second.radius;
    if (distance >= radius_sum) return 0;
    if (distance <= scalar_abs(first.radius-second.radius))
        return scalar_acos(T(-1))*radius_min*radius_min;
    const T along_first = (distance +
        (first.radius-second.radius)*radius_sum/distance)/2;
    const T along_second = distance-along_first;
    const T height = scalar_sqrt(scalar_fmax(T(0),
        (first.radius-along_first)*(first.radius+along_first)));
    const T first_angle = scalar_atan2(height, along_first);
    const T second_angle = scalar_atan2(height, along_second);
    const T result = first.radius*first.radius*
                            (first_angle-scalar_sin(2*first_angle)/2) +
                        second.radius*second.radius*
                            (second_angle-scalar_sin(2*second_angle)/2);
    return scalar_fmax(T(0), scalar_fmin(result, scalar_acos(T(-1))*radius_min*radius_min));
}

// Signed contribution of a directed polygon edge translated to the circle center.
// Splitting at circle intersections leaves either a triangle or a circular sector.
template<class T>
inline T edge_disk_area(PointT<T> first, PointT<T> second, T radius) {
    const PointT<T> delta = second-first;
    const T length = scalar_hypot(delta.x, delta.y);
    if (length == 0) return 0;
    const PointT<T> unit = delta/length;
    const T along = -dot(first, unit);
    const T distance = scalar_abs(cross(unit, first));
    std::array<T, 4> cuts{0, length, 0, 0};
    std::size_t cut_count = 2;
    if (distance < radius) {
        const T offset = scalar_sqrt((radius-distance)*(radius+distance));
        for (T coordinate : {along-offset, along+offset})
            if (0 < coordinate && coordinate < length) cuts[cut_count++] = coordinate;
    }
    std::sort(cuts.begin(), cuts.begin()+cut_count);
    T result = 0;
    for (std::size_t index = 1; index < cut_count; ++index) {
        const PointT<T> start = first+unit*cuts[index-1];
        const PointT<T> finish = first+unit*cuts[index];
        const PointT<T> middle = first+unit*((cuts[index-1]+cuts[index])/2);
        if (scalar_hypot(middle.x, middle.y) < radius)
            result += cross(start, finish)/2;
        else
            result += radius*radius*scalar_atan2(cross(start, finish), dot(start, finish))/2;
    }
    return result;
}

// A simple polygon, either orientation, including concave polygons. O(N).
// Empty polygons and fewer than three vertices have area zero.
template<class T>
inline T circle_polygon_intersection_area(const CircleT<T>& circle,
                                             const std::vector<PointT<T>>& polygon) {
    if (circle.radius == 0 || polygon.size() < 3) return 0;
    T result = 0, correction = 0;
    for (std::size_t index = 0; index < polygon.size(); ++index) {
        const T contribution = edge_disk_area(
            polygon[index]-circle.center, polygon[(index+1)%polygon.size()]-circle.center,
            circle.radius);
        const T adjusted = contribution-correction;
        const T updated = result+adjusted;
        correction = (updated-result)-adjusted;
        result = updated;
    }
    return scalar_abs(result);
}

// Contact points on a circle of tangent lines through point. O(1).
// For a radius-zero circle, the only contact point is its center.
template<class T>
inline std::vector<PointT<T>> tangent_points(const CircleT<T>& circle, PointT<T> point) {
    if (circle.radius == 0) return {circle.center};
    const PointT<T> delta = point-circle.center;
    const T distance = scalar_hypot(delta.x, delta.y);
    if (distance == 0) return {};
    if (distance < circle.radius-tolerance<T>()) return {};
    const PointT<T> unit = delta/distance;
    if (scalar_abs(distance-circle.radius) <= tolerance<T>()) return {circle.center+unit*circle.radius};
    const T cosine = circle.radius/distance;
    const T sine = scalar_sqrt(scalar_fmax(T(0), (1-cosine)*(1+cosine)));
    const PointT<T> foot = circle.center+unit*(circle.radius*cosine);
    const PointT<T> offset = perpendicular(unit)*(circle.radius*sine);
    return {foot-offset, foot+offset};
}


// All distinct inner and outer common tangents, including touching/point circles. O(1).
template<class T>
inline CircleTangentsT<T> common_tangents(const CircleT<T>& first, const CircleT<T>& second) {
    const PointT<T> delta = second.center-first.center;
    const T distance = scalar_hypot(delta.x, delta.y);
    if (distance == 0) return {first.radius == second.radius, {}};
    const PointT<T> unit = delta/distance;
    CircleTangentsT<T> result;
    for (T second_sign : {T(-1), T(1)}) {
        const T radius_difference = first.radius-second_sign*second.radius;
        if (scalar_abs(radius_difference) > distance+tolerance<T>()) continue;
        const T cosine = scalar_fmax(T(-1), scalar_fmin(T(1), radius_difference/distance));
        const T sine = scalar_sqrt(scalar_fmax(T(0), (1-cosine)*(1+cosine)));
        for (T turn : {T(-1), T(1)}) {
            const PointT<T> normal = unit*cosine+perpendicular(unit)*(sine*turn);
            const PointT<T> first_contact = first.center+normal*first.radius;
            const PointT<T> second_contact = second.center+normal*(second.radius*second_sign);
            const PointT<T> direction = perpendicular(normal);
            bool duplicate = false;
            for (const auto& tangent : result.tangents) {
                if (scalar_abs(cross(direction, tangent.line.direction())) <= tolerance<T>() &&
                    scalar_abs(cross(direction, tangent.line.a-first_contact)) <= tolerance<T>()) {
                    duplicate = true;
                    break;
                }
            }
            if (!duplicate) result.tangents.push_back(
                {first_contact, second_contact, LineT<T>(first_contact, first_contact+direction)});
        }
    }
    return result;
}


} // namespace floating
} // namespace circle_detail

// Numerical APIs retain floating input precision (including __float128).
// Exact-field inputs such as Rational are explicitly returned as Real approximations.
template<class C> auto circle_area(const C& circle) {
    using F = floating_t<circle_detail::scalar_t<C>>;
    return circle_detail::floating::circle_area(circle_detail::cast_circle<F>(circle));
}
template<class T> auto circle_area(const SquaredCircleT<T>& circle) {
    using F = floating_t<T>;
    return scalar_acos(F(-1))*scalar_cast<F>(circle.radius_squared);
}
template<class T> auto circle_from_diameter(const PointT<T>& first, const PointT<T>& second) {
    using F = floating_t<T>;
    return circle_detail::floating::circle_from_diameter(point_cast<F>(first), point_cast<F>(second));
}
template<class T> auto circumcircle(const PointT<T>& first, const PointT<T>& second, const PointT<T>& third) {
    using F = floating_t<T>;
    return circle_detail::floating::circumcircle(point_cast<F>(first), point_cast<F>(second), point_cast<F>(third));
}
template<class T> auto incircle(const PointT<T>& first, const PointT<T>& second, const PointT<T>& third) {
    using F = floating_t<T>;
    return circle_detail::floating::incircle(point_cast<F>(first), point_cast<F>(second), point_cast<F>(third));
}
template<class T, class C> auto line_circle_intersections(const LineT<T>& line, const C& circle) {
    using F = circle_detail::floating_common_t<T, circle_detail::scalar_t<C>>;
    return circle_detail::floating::line_circle_intersections(
        LineT<F>(point_cast<F>(line.a), point_cast<F>(line.b)), circle_detail::cast_circle<F>(circle));
}
template<class T, class C> auto segment_circle_intersections(const PointT<T>& first, const PointT<T>& second,
                                                            const C& circle) {
    using F = circle_detail::floating_common_t<T, circle_detail::scalar_t<C>>;
    return circle_detail::floating::segment_circle_intersections(
        point_cast<F>(first), point_cast<F>(second), circle_detail::cast_circle<F>(circle));
}
template<class First, class Second> auto circle_intersections(const First& first, const Second& second) {
    using F = circle_detail::floating_common_t<circle_detail::scalar_t<First>, circle_detail::scalar_t<Second>>;
    return circle_detail::floating::circle_intersections(
        circle_detail::cast_circle<F>(first), circle_detail::cast_circle<F>(second));
}
template<class First, class Second> auto circle_overlap_area(const First& first, const Second& second) {
    using F = circle_detail::floating_common_t<circle_detail::scalar_t<First>, circle_detail::scalar_t<Second>>;
    return circle_detail::floating::circle_overlap_area(
        circle_detail::cast_circle<F>(first), circle_detail::cast_circle<F>(second));
}
template<class C, class T> auto circle_polygon_intersection_area(const C& circle,
                                                               const std::vector<PointT<T>>& polygon) {
    using F = circle_detail::floating_common_t<circle_detail::scalar_t<C>, T>;
    if constexpr (std::is_same_v<T,F>) {
        return circle_detail::floating::circle_polygon_intersection_area(circle_detail::cast_circle<F>(circle), polygon);
    } else {
        std::vector<PointT<F>> converted;
        converted.reserve(polygon.size());
        for (const auto& point : polygon) converted.push_back(point_cast<F>(point));
        return circle_detail::floating::circle_polygon_intersection_area(circle_detail::cast_circle<F>(circle), converted);
    }
}
template<class C, class T> auto tangent_points(const C& circle, const PointT<T>& point) {
    using F = circle_detail::floating_common_t<circle_detail::scalar_t<C>, T>;
    return circle_detail::floating::tangent_points(circle_detail::cast_circle<F>(circle), point_cast<F>(point));
}
template<class First, class Second> auto common_tangents(const First& first, const Second& second) {
    using F = circle_detail::floating_common_t<circle_detail::scalar_t<First>, circle_detail::scalar_t<Second>>;
    return circle_detail::floating::common_tangents(circle_detail::cast_circle<F>(first), circle_detail::cast_circle<F>(second));
}

template<class T> Circle approximate(const CircleT<T>& circle) { return circle_detail::cast_circle<Real>(circle); }
template<class T> Circle approximate(const SquaredCircleT<T>& circle) { return circle_detail::cast_circle<Real>(circle); }
template<class T> SquaredCircleT<T> as_squared_circle(const CircleT<T>& circle) {
    return {circle.center, circle.radius*circle.radius};
}
template<class T> const T& squared_radius(const SquaredCircleT<T>& circle) { return circle.radius_squared; }
template<class T> T squared_radius(const CircleT<T>& circle) { return circle.radius*circle.radius; }

// Field constructions: no sqrt, floating conversion, epsilon, or normalization.
template<class T> SquaredCircleT<T> circle_from_diameter_squared(const PointT<T>& first, const PointT<T>& second) {
    require_field<T>();
    return {(first+second)/T(2), norm2(first-second)/T(4)};
}
template<class T> SquaredCircleT<T> circumcircle_squared(const PointT<T>& first, const PointT<T>& second,
                                                        const PointT<T>& third) {
    require_field<T>();
    const auto second_delta = second-first, third_delta = third-first;
    const T determinant = T(2)*cross(second_delta, third_delta);
    if (determinant == 0) throw std::invalid_argument("circumcircle needs three noncollinear points");
    const auto offset = (perpendicular(second_delta)*norm2(third_delta)-
                         perpendicular(third_delta)*norm2(second_delta))/determinant;
    return {first+offset, norm2(offset)};
}
template<class C> bool circle_contains(const C& circle, const PointT<circle_detail::scalar_t<C>>& point) {
    return norm2(point-circle.center) <= squared_radius(circle);
}

// Real overloads preserve existing brace-initializer calls and function signatures.
inline Real circle_area(const Circle& c) { return circle_area<Circle>(c); }
inline Circle circle_from_diameter(Point a, Point b) { return circle_from_diameter<Real>(a,b); }
inline Circle circumcircle(Point a, Point b, Point c) { return circumcircle<Real>(a,b,c); }
inline Circle incircle(Point a, Point b, Point c) { return incircle<Real>(a,b,c); }
inline std::vector<Point> line_circle_intersections(const Line& line, const Circle& c) {
    return line_circle_intersections<Real,Circle>(line,c);
}
inline std::vector<Point> segment_circle_intersections(Point a, Point b, const Circle& c) {
    return segment_circle_intersections<Real,Circle>(a,b,c);
}
inline CircleIntersection circle_intersections(const Circle& a, const Circle& b) {
    return circle_intersections<Circle,Circle>(a,b);
}
inline Real circle_overlap_area(const Circle& a, const Circle& b) { return circle_overlap_area<Circle,Circle>(a,b); }
inline Real circle_polygon_intersection_area(const Circle& c, const std::vector<Point>& p) {
    return circle_polygon_intersection_area<Circle,Real>(c,p);
}
inline std::vector<Point> tangent_points(const Circle& c, Point p) { return tangent_points<Circle,Real>(c,p); }
inline CircleTangents common_tangents(const Circle& a, const Circle& b) { return common_tangents<Circle,Circle>(a,b); }

} // namespace cp_geometry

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

namespace cp_geometry {
namespace detail {
template<class T> struct GeometryTypes {
    using Scalar = T;
    using Point = PointT<T>;
    using Line = LineT<T>;
    using Polygon = std::vector<Point>;
    using ConvexPolygon = ConvexPolygonT<T>;
    using Location = cp_geometry::Location;
    using HalfPlane = HalfPlaneT<T>;
    using HalfPlaneRegion = HalfPlaneRegionT<T>;

    static int orientation(const Point& a, const Point& b, const Point& c) {
        return cp_geometry::sign((b-a).cross(c-a));
    }
    static bool on_segment(const Point& a, const Point& b, const Point& p) {
        return cp_geometry::on_segment(a,b,p);
    }
    static bool segments_intersect(const Point& a, const Point& b, const Point& c, const Point& d) {
        return cp_geometry::segments_intersect(a,b,c,d);
    }
    static Point line_intersection(const Line& a, const Line& b) {
        return cp_geometry::line_intersection(a,b);
    }
    static Point projection(const Line& line, const Point& p) {
        return cp_geometry::projection(line,p);
    }
    static T squared_segment_distance(const Point& a, const Point& b, const Point& p) {
        return cp_geometry::squared_segment_distance(a,b,p);
    }
    static T area2(const Polygon& polygon) { return cp_geometry::area2(polygon); }
    static T polygon_area(const Polygon& polygon) { return cp_geometry::polygon_area(polygon); }
    static Location contains(const Polygon& polygon, const Point& p) {
        return cp_geometry::contains(polygon,p);
    }
    static Polygon convex_hull(Polygon points) { return cp_geometry::convex_hull(std::move(points)); }
    static HalfPlaneRegion half_plane_intersection(const std::vector<HalfPlane>& constraints) {
        return cp_geometry::half_plane_intersection(constraints);
    }
    static HalfPlaneFeasibility half_plane_feasible(const std::vector<HalfPlane>& constraints) {
        return cp_geometry::half_plane_feasible(constraints);
    }
};
} // namespace detail

template<class T> class VoronoiDiagramT;
template<class T> struct PowerSiteT;

template<class T = long double> struct RealGeometry : detail::GeometryTypes<T> {
    static_assert(std::is_same_v<T,double> || std::is_same_v<T,long double>
#if defined(__SIZEOF_FLOAT128__)
                  || std::is_same_v<T,Float128>
#endif
                  , "RealGeometry needs double, long double, or Float128");
    using Point = PointT<T>;
    using Circle = CircleT<T>;
    using VoronoiDiagram = VoronoiDiagramT<T>;
    using PowerSite = PowerSiteT<T>;

    static T length(const Point& p) { return cp_geometry::length(p); }
    static T distance(const Point& a, const Point& b) { return cp_geometry::distance(a,b); }
    static Point rotate(const Point& p, T radians) { return cp_geometry::rotate(p,radians); }
};
} // namespace cp_geometry
