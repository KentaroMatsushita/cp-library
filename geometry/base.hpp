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
