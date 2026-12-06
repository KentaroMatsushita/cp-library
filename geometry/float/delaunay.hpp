#pragma once
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("no-fast-math")
#endif
#include "base.hpp"
#include <algorithm>
#include <array>
#include <cfenv>
#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>
#include <map>
#include <optional>

namespace cp_geometry {
template <class T> struct DelaunayTriangulationT {
    std::vector<PointT<T>> sites; // Exact distinct coordinates, lexicographically sorted.
    std::vector<std::size_t> representative; // Smallest original index of each site.
    std::vector<std::size_t> original_to_site;
    std::vector<std::array<std::size_t, 3>> triangles;      // CCW; smallest vertex first.
    std::vector<std::pair<std::size_t, std::size_t>> edges; // Unique, smaller index first.
    std::vector<std::size_t> hull; // CCW, retaining boundary-collinear sites.
};

using DelaunayTriangulation = DelaunayTriangulationT<Real>;

namespace delaunay_detail {
// Error-free expansion arithmetic, written from the arithmetic identities.
// Components are stored from least to most significant; zero components vanish.
template <class T> using ExpansionT = std::vector<T>;

template <class T> inline std::pair<T, T> two_sum(T a, T b) {
    const T sum = a + b, recovered_b = sum - a;
    const T error = (a - (sum - recovered_b)) + (b - recovered_b);
    return {sum, error};
}

template <class T> inline void grow(ExpansionT<T>& expansion, T value) {
    ExpansionT<T> next;
    next.reserve(expansion.size() + 1);
    for (T component : expansion) {
        const auto result = two_sum(value, component);
        if (result.second != 0) next.push_back(result.second);
        value = result.first;
    }
    if (value != 0) next.push_back(value);
    expansion.swap(next);
}

template <class T> inline ExpansionT<T> difference(T a, T b) {
    const auto result = two_sum(a, -b);
    ExpansionT<T> value;
    if (result.second != 0) value.push_back(result.second);
    if (result.first != 0) value.push_back(result.first);
    return value;
}

template <class T>
inline ExpansionT<T> add(ExpansionT<T> a, const ExpansionT<T>& b, int multiplier = 1) {
    for (T component : b) grow(a, multiplier * component);
    return a;
}

template <class T> inline ExpansionT<T> multiply(const ExpansionT<T>& a, const ExpansionT<T>& b) {
    ExpansionT<T> result;
    for (T left : a) {
        for (T right : b) {
            const T product = left * right;
            const T error = scalar_fma(left, right, -product);
            if (error != 0) grow(result, error);
            if (product != 0) grow(result, product);
        }
    }
    return result;
}

template <class T>
inline ExpansionT<T> determinant(const ExpansionT<T>& ax, const ExpansionT<T>& ay,
                                 const ExpansionT<T>& bx, const ExpansionT<T>& by) {
    return add(multiply(ax, by), multiply(ay, bx), -1);
}

template <class T> inline int expansion_sign(const ExpansionT<T>& expansion) {
    return expansion.empty() ? 0 : (expansion.back() > 0 ? 1 : -1);
}

template <class T> class FloatingPredicatesT {
    std::vector<PointT<T>> points_;

  public:
    explicit FloatingPredicatesT(const std::vector<PointT<T>>& points) {
        if (ScalarTraits<T>::radix != 2 || std::fegetround() != FE_TONEAREST) {
            throw std::invalid_argument(
                "Delaunay predicates require binary round-to-nearest arithmetic");
        }
        T magnitude = 0;
        for (PointT<T> point : points)
            magnitude = (std::max)({magnitude, scalar_abs(point.x), scalar_abs(point.y)});
        int exponent = 0;
        if (magnitude != 0) scalar_frexp(magnitude, &exponent);
        // Degree-four predicates need room for all four significands and their
        // residuals. Reject exponent spreads that could underflow exact products.
        const int safe_exponent = (ScalarTraits<T>::min_exponent + 8 * ScalarTraits<T>::digits) / 4;
        const T threshold = scalar_ldexp(T(1), safe_exponent);
        points_.reserve(points.size());
        for (PointT<T> point : points) {
            PointT<T> normalized{scalar_ldexp(point.x, -exponent),
                                 scalar_ldexp(point.y, -exponent)};
            for (auto coordinate : std::array<std::pair<T, T>, 2>{
                     {{point.x, normalized.x}, {point.y, normalized.y}}}) {
                if (coordinate.first != 0 && scalar_abs(coordinate.second) < threshold)
                    throw std::overflow_error("Delaunay coordinate exponent spread is too large");
            }
            points_.push_back(normalized);
        }
    }

    int orient(std::size_t i, std::size_t j, std::size_t k) const {
        const PointT<T> a = points_[i], b = points_[j], c = points_[k];
        const T ax = a.x - c.x, ay = a.y - c.y, bx = b.x - c.x, by = b.y - c.y;
        const T positive = ax * by, negative = ay * bx, result = positive - negative;
        const T error =
            64 * ScalarTraits<T>::epsilon() * (scalar_abs(positive) + scalar_abs(negative));
        if (scalar_abs(result) > error) return result > 0 ? 1 : -1;
        return expansion_sign(determinant(difference(a.x, c.x), difference(a.y, c.y),
                                          difference(b.x, c.x), difference(b.y, c.y)));
    }

    // Positive when d is inside the oriented circle of CCW (a,b,c).
    int incircle(std::size_t ia, std::size_t ib, std::size_t ic, std::size_t id) const {
        const PointT<T> a = points_[ia], b = points_[ib], c = points_[ic], d = points_[id];
        const T ax = a.x - d.x, ay = a.y - d.y, bx = b.x - d.x, by = b.y - d.y, cx = c.x - d.x,
                cy = c.y - d.y;
        const T aa = ax * ax + ay * ay, bb = bx * bx + by * by, cc = cx * cx + cy * cy;
        const T bc = bx * cy - by * cx, ca = cx * ay - cy * ax, ab = ax * by - ay * bx;
        const T result = aa * bc + bb * ca + cc * ab;
        const T permanent = aa * (scalar_abs(bx * cy) + scalar_abs(by * cx)) +
                            bb * (scalar_abs(cx * ay) + scalar_abs(cy * ax)) +
                            cc * (scalar_abs(ax * by) + scalar_abs(ay * bx));
        if (scalar_abs(result) > 512 * ScalarTraits<T>::epsilon() * permanent)
            return result > 0 ? 1 : -1;
        const auto ex = difference(a.x, d.x), ey = difference(a.y, d.y);
        const auto fx = difference(b.x, d.x), fy = difference(b.y, d.y);
        const auto gx = difference(c.x, d.x), gy = difference(c.y, d.y);
        const auto alift = add(multiply(ex, ex), multiply(ey, ey));
        const auto blift = add(multiply(fx, fx), multiply(fy, fy));
        const auto clift = add(multiply(gx, gx), multiply(gy, gy));
        return expansion_sign(add(add(multiply(alift, determinant(fx, fy, gx, gy)),
                                      multiply(blift, determinant(gx, gy, ex, ey))),
                                  multiply(clift, determinant(ex, ey, fx, fy))));
    }
};

using Expansion = ExpansionT<Real>;

// Topology depends only on signs of polynomial expressions. An exact ordered
// field (for example cp_arithmetic::Rational) needs neither EPS nor square roots.
template <class T, bool Floating = is_floating_v<T>> class PredicatesT {
    const std::vector<PointT<T>>& points_;

    static int exact_sign(const T& value) { return (value > 0) - (value < 0); }

  public:
    explicit PredicatesT(const std::vector<PointT<T>>& points) : points_(points) {
        static_assert(!std::is_integral_v<T>,
                      "Delaunay coordinates need a field; use Rational for exact integers");
    }

    int orient(std::size_t i, std::size_t j, std::size_t k) const {
        return exact_sign(cross(points_[i] - points_[k], points_[j] - points_[k]));
    }

    int incircle(std::size_t i, std::size_t j, std::size_t k, std::size_t l) const {
        const auto a = points_[i] - points_[l];
        const auto b = points_[j] - points_[l];
        const auto c = points_[k] - points_[l];
        return exact_sign(norm2(a) * cross(b, c) + norm2(b) * cross(c, a) + norm2(c) * cross(a, b));
    }
};

// Widen float/double exactly when long double has more significand bits. In
// particular, binary32 has too little exponent range for degree-four residuals.
// Binary128 remains binary128 and is never narrowed to Real.
template <class T>
using PredicateFloatT =
    std::conditional_t<(ScalarTraits<T>::digits < ScalarTraits<Real>::digits), Real, T>;

template <class T> class PredicatesT<T, true> : public FloatingPredicatesT<PredicateFloatT<T>> {
    using F = PredicateFloatT<T>;

    static std::vector<PointT<F>> converted(const std::vector<PointT<T>>& points) {
        std::vector<PointT<F>> result;
        result.reserve(points.size());
        for (const auto& point : points) result.push_back({F(point.x), F(point.y)});
        return result;
    }

  public:
    explicit PredicatesT(const std::vector<PointT<T>>& points)
        : FloatingPredicatesT<F>(converted(points)) {}
};

using Predicates = PredicatesT<Real>;

// Each undirected edge owns four rotated handles. Only primal handles (0,2)
// have a site origin. Onext stores a CCW ring around the origin.
template<class Predicate>
class QuadEdges {
    struct Node { std::size_t next=0,origin=0; };
    std::vector<Node> nodes_;
    std::vector<unsigned char> alive_;
    std::vector<std::size_t> free_;
    const Predicate& predicates_;
    static std::size_t rot(std::size_t edge) { return (edge&~std::size_t(3))|((edge+1)&3); }
    static std::size_t invrot(std::size_t edge) { return (edge&~std::size_t(3))|((edge+3)&3); }
public:
    explicit QuadEdges(const Predicate& predicates,std::size_t count):predicates_(predicates) {
        nodes_.reserve(16*count);
        alive_.reserve(4*count);
    }
    static std::size_t reverse(std::size_t edge) { return edge^2; }
    std::size_t origin(std::size_t edge) const { return nodes_[edge].origin; }
    std::size_t destination(std::size_t edge) const { return origin(reverse(edge)); }
    std::size_t next_origin(std::size_t edge) const { return nodes_[edge].next; }
    std::size_t previous_origin(std::size_t edge) const { return rot(next_origin(rot(edge))); }
    std::size_t next_left(std::size_t edge) const { return rot(next_origin(invrot(edge))); }
    std::size_t make_edge(std::size_t a,std::size_t b) {
        std::size_t edge;
        if(free_.empty()) { edge=nodes_.size(); nodes_.resize(edge+4); alive_.push_back(1); }
        else { edge=free_.back(); free_.pop_back(); alive_[edge/4]=1; }
        nodes_[edge]={edge,a}; nodes_[edge+1]={edge+3,0};
        nodes_[edge+2]={edge+2,b}; nodes_[edge+3]={edge+1,0};
        return edge;
    }
    void splice(std::size_t a,std::size_t b) {
        const std::size_t alpha=rot(next_origin(a)),beta=rot(next_origin(b));
        std::swap(nodes_[a].next,nodes_[b].next);
        std::swap(nodes_[alpha].next,nodes_[beta].next);
    }
    std::size_t connect(std::size_t a,std::size_t b) {
        const auto edge=make_edge(destination(a),origin(b));
        splice(edge,next_left(a));
        splice(reverse(edge),b);
        return edge;
    }
    void erase(std::size_t edge) {
        splice(edge,previous_origin(edge));
        splice(reverse(edge),previous_origin(reverse(edge)));
        const std::size_t base=edge&~std::size_t(3);
        alive_[base/4]=0; free_.push_back(base);
    }
    bool left_of(std::size_t vertex,std::size_t edge) const {
        return predicates_.orient(origin(edge),destination(edge),vertex)>0;
    }
    bool right_of(std::size_t vertex,std::size_t edge) const {
        return predicates_.orient(origin(edge),destination(edge),vertex)<0;
    }
    std::pair<std::size_t,std::size_t> build(std::size_t left,std::size_t right) {
        if(right-left==2) {
            const auto edge=make_edge(left,left+1);
            return {edge,reverse(edge)};
        }
        if(right-left==3) {
            const auto a=make_edge(left,left+1),b=make_edge(left+1,left+2);
            splice(reverse(a),b);
            const int orientation=predicates_.orient(left,left+1,left+2);
            if(orientation==0) return {a,reverse(b)};
            const auto c=connect(b,a);
            return orientation>0?std::make_pair(a,reverse(b)):std::make_pair(reverse(c),c);
        }
        const auto middle=left+(right-left)/2;
        auto lhs=build(left,middle),rhs=build(middle,right);
        auto left_outer=lhs.first,left_inner=lhs.second,right_inner=rhs.first,right_outer=rhs.second;
        while(true) {
            if(left_of(origin(right_inner),left_inner)) left_inner=next_left(left_inner);
            else if(right_of(origin(left_inner),right_inner)) right_inner=next_origin(reverse(right_inner));
            else break;
        }
        auto base=connect(reverse(right_inner),left_inner);
        if(origin(left_inner)==origin(left_outer)) left_outer=reverse(base);
        if(origin(right_inner)==origin(right_outer)) right_outer=base;
        while(true) {
            auto lc=next_origin(reverse(base));
            if(right_of(destination(lc),base)) {
                while(predicates_.incircle(destination(base),origin(base),destination(lc),
                                           destination(next_origin(lc)))>0) {
                    const auto successor=next_origin(lc); erase(lc); lc=successor;
                }
            }
            auto rc=previous_origin(base);
            if(right_of(destination(rc),base)) {
                while(predicates_.incircle(destination(base),origin(base),destination(rc),
                                           destination(previous_origin(rc)))>0) {
                    const auto predecessor=previous_origin(rc); erase(rc); rc=predecessor;
                }
            }
            const bool left_valid=right_of(destination(lc),base),right_valid=right_of(destination(rc),base);
            if(!left_valid&&!right_valid) break;
            if(!left_valid || (right_valid && predicates_.incircle(destination(lc),origin(lc),origin(rc),destination(rc))>0))
                base=connect(rc,reverse(base));
            else base=connect(reverse(base),reverse(lc));
        }
        return {left_outer,right_outer};
    }
    template<class T>
    void extract(DelaunayTriangulationT<T>& result) const {
        std::vector<unsigned char> seen(nodes_.size(),0);
        for(std::size_t group=0;group<alive_.size();++group) if(alive_[group]) {
            const auto edge=group*4;
            auto a=origin(edge),b=destination(edge);
            if(a>b) std::swap(a,b);
            result.edges.push_back({a,b});
            for(auto start:{edge,reverse(edge)}) if(!seen[start]) {
                std::vector<std::size_t> face;
                auto current=start;
                do {
                    if(seen[current]) throw std::runtime_error("invalid Delaunay face topology");
                    seen[current]=1; face.push_back(origin(current));
                    current=next_left(current);
                } while(current!=start);
                if(face.size()==3 && predicates_.orient(face[0],face[1],face[2])>0) {
                    std::rotate(face.begin(),std::min_element(face.begin(),face.end()),face.end());
                    result.triangles.push_back({face[0],face[1],face[2]});
                }
            }
        }
        std::sort(result.edges.begin(),result.edges.end());
        std::sort(result.triangles.begin(),result.triangles.end());
    }
};
} // namespace delaunay_detail

// Ordinary (unweighted) planar Delaunay triangulation. O(N log N) time and O(N)
// memory. Cocircular sites choose one deterministic triangulation, not all edges.
// Exact fields use exact determinant signs. Floating predicates require binary
// round-to-nearest arithmetic without fast-math; see docs. Complexity counts
// scalar operations; arbitrary-precision rational operations have a bit cost.
template <class T = Real>
inline DelaunayTriangulationT<T> delaunay_triangulation(const std::vector<PointT<T>>& points) {
#if defined(__FAST_MATH__) && (!defined(__GNUC__) || defined(__clang__))
    if constexpr (is_floating_v<T>)
        throw std::invalid_argument("Delaunay predicates require compilation without fast-math");
#endif
    DelaunayTriangulationT<T> result;
    result.original_to_site.resize(points.size());
    std::vector<std::size_t> order(points.size());
    std::iota(order.begin(), order.end(), std::size_t(0));
    for (const auto& point : points)
        if (!is_finite(point.x) || !is_finite(point.y))
            throw std::invalid_argument("Delaunay sites must be finite");
    std::sort(order.begin(), order.end(), [&](std::size_t i, std::size_t j) {
        if (points[i].x != points[j].x) return points[i].x < points[j].x;
        if (points[i].y != points[j].y) return points[i].y < points[j].y;
        return i < j;
    });
    for (std::size_t original : order) {
        const auto& point = points[original];
        if (result.sites.empty() || point.x != result.sites.back().x ||
            point.y != result.sites.back().y) {
            result.sites.push_back(point);
            result.representative.push_back(original);
        }
        result.original_to_site[original] = result.sites.size() - 1;
    }
    const auto count = result.sites.size();
    if (count < 2) {
        if (count) result.hull.push_back(0);
        return result;
    }
    const delaunay_detail::PredicatesT<T> predicates(result.sites);
    bool collinear = true;
    for (std::size_t i = 1; i + 1 < count; ++i) {
        if (predicates.orient(0, count - 1, i) != 0) {
            collinear = false;
            break;
        }
    }
    if (collinear) {
        result.hull.resize(count);
        std::iota(result.hull.begin(), result.hull.end(), std::size_t(0));
        for (std::size_t i = 1; i < count; ++i) result.edges.push_back({i - 1, i});
        return result;
    }
    // Boundary-collinear sites are kept: each boundary edge has a Voronoi ray.
    std::vector<std::size_t> lower, upper;
    for (std::size_t i = 0; i < count; ++i) {
        while (lower.size() > 1 && predicates.orient(lower[lower.size() - 2], lower.back(), i) < 0)
            lower.pop_back();
        lower.push_back(i);
    }
    for (std::size_t i = count; i-- > 0;) {
        while (upper.size() > 1 && predicates.orient(upper[upper.size() - 2], upper.back(), i) < 0)
            upper.pop_back();
        upper.push_back(i);
    }
    lower.pop_back();
    upper.pop_back();
    result.hull = std::move(lower);
    result.hull.insert(result.hull.end(), upper.begin(), upper.end());
    delaunay_detail::QuadEdges graph(predicates, count);
    graph.build(0, count);
    graph.extract(result);
    return result;
}
} // namespace cp_geometry
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif

#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC push_options
#pragma GCC optimize("no-fast-math")
#endif
namespace cp_geometry {

enum class VoronoiEdgeKind { segment, ray, line };

// origin + direction*t, with t in [0,1], [0,+inf), or (-inf,+inf).
// Site indices always refer to the ORIGINAL input, using its duplicate owner.
template <class T> struct VoronoiEdgeT {
    std::size_t first_site, second_site;
    VoronoiEdgeKind kind;
    PointT<T> origin, direction;

    bool contains_parameter(T parameter) const {
        if (kind == VoronoiEdgeKind::line) return true;
        if (parameter < -tolerance<T>()) return false;
        return kind == VoronoiEdgeKind::ray || parameter <= 1 + tolerance<T>();
    }

    // Clip any kind of edge to a closed finite rectangle. A point contact is
    // returned twice. No intersection => nullopt. O(1).
    std::optional<std::pair<PointT<T>, PointT<T>>> clip(PointT<T> lower, PointT<T> upper) const {
        if (!is_finite(lower.x) || !is_finite(lower.y) || !is_finite(upper.x) ||
            !is_finite(upper.y) || !(lower.x < upper.x && lower.y < upper.y)) {
            throw std::invalid_argument("invalid Voronoi clipping box");
        }
        std::optional<T> left, right;
        if (kind != VoronoiEdgeKind::line) left = T(0);
        if (kind == VoronoiEdgeKind::segment) right = T(1);
        auto restrict_axis = [&](T coordinate, T speed, T minimum, T maximum) {
            if (speed == 0) {
                return coordinate >= minimum - tolerance<T>() &&
                       coordinate <= maximum + tolerance<T>();
            }
            T a = (minimum - coordinate) / speed, b = (maximum - coordinate) / speed;
            if (a > b) std::swap(a, b);
            if (!left || a > *left) left = a;
            if (!right || b < *right) right = b;
            return !left || !right || *left <= *right;
        };
        if (!restrict_axis(origin.x, direction.x, lower.x, upper.x) ||
            !restrict_axis(origin.y, direction.y, lower.y, upper.y)) {
            return std::nullopt;
        }
        if (!left || !right) return std::nullopt;
        return std::pair<PointT<T>, PointT<T>>{origin + direction * (*left),
                                              origin + direction * (*right)};
    }

    // Intersection with a CLOSED segment. A coinciding overlap returns its
    // endpoints, not an infinite list. O(1), ordered from first toward second.
    std::vector<PointT<T>> segment_intersections(PointT<T> first, PointT<T> second) const {
        const T squared_length = norm2(direction);
        if (squared_length == 0) return {};
        const PointT<T> side = second - first, delta = first - origin;
        const auto collinear = [&] {
            if constexpr (is_floating_v<T>)
                return scalar_abs(cross(direction / length(direction), delta)) <= tolerance<T>();
            else
                return cross(direction, delta) == 0;
        };
        if (first.x == second.x && first.y == second.y) {
            T parameter = dot(delta, direction) / squared_length;
            if (contains_parameter(parameter) && collinear()) return {first};
            return {};
        }
        const T determinant = cross(direction, side);
        if (determinant != 0) {
            const T t = cross(delta, side) / determinant;
            const T u = cross(delta, direction) / determinant;
            if (!contains_parameter(t) || u < -tolerance<T>() || u > 1 + tolerance<T>()) return {};
            return {first + side * std::clamp(u, T(0), T(1))};
        }
        if (!collinear()) return {};
        T a = dot(first - origin, direction) / squared_length;
        T b = dot(second - origin, direction) / squared_length;
        T left = std::min(a, b), right = std::max(a, b);
        if (kind != VoronoiEdgeKind::line) left = std::max(left, T(0));
        if (kind == VoronoiEdgeKind::segment) right = std::min(right, T(1));
        if (left > right) return {};
        PointT<T> p = origin + direction * left, q = origin + direction * right;
        if (a > b) std::swap(p, q);
        if (near(p, q)) return {p};
        return {p, q};
    }
};

template <class T> struct VoronoiVertexT {
    PointT<T> point;
    std::size_t site; // One incident site, in the original input.
};

namespace voronoi_detail {
template <class T = Real> inline void validate_box(PointT<T> lower, PointT<T> upper) {
    if (!is_finite(lower.x) || !is_finite(lower.y) || !is_finite(upper.x) || !is_finite(upper.y) ||
        !(lower.x < upper.x && lower.y < upper.y)) {
        throw std::invalid_argument("invalid Voronoi clipping box");
    }
}

template <class T> inline PointT<T> triangle_center(PointT<T> a, PointT<T> b, PointT<T> c) {
    const PointT<T> u = b - a, v = c - a;
    if constexpr (!is_floating_v<T>) {
        const T determinant = cross(u, v);
        if (determinant == 0) throw std::invalid_argument("degenerate Delaunay triangle");
        return a + (perpendicular(u) * norm2(v) - perpendicular(v) * norm2(u)) / (2 * determinant);
    } else {
        const T positive = u.x * v.y, negative = u.y * v.x;
        const T determinant = positive - negative;
        PointT<T> center;
        if (is_finite(determinant) &&
            scalar_abs(determinant) >
                64 * ScalarTraits<T>::epsilon() * (scalar_abs(positive) + scalar_abs(negative))) {
            center =
                a + (perpendicular(u) * norm2(v) - perpendicular(v) * norm2(u)) / (2 * determinant);
        } else {
            // A certified noncollinear triangle can still have cross(u,v)==0 after
            // rounded products cancel. Evaluate the translated circumcenter's
            // determinant AND numerator with error-free expansions in scaled units.
            const T magnitude = (std::max)({scalar_abs(a.x), scalar_abs(a.y), scalar_abs(b.x),
                                            scalar_abs(b.y), scalar_abs(c.x), scalar_abs(c.y)});
            int exponent = 0;
            if (magnitude != 0) scalar_frexp(magnitude, &exponent);
            auto scaled = [&](PointT<T> p) {
                return PointT<T>(scalar_ldexp(p.x, -exponent), scalar_ldexp(p.y, -exponent));
            };
            const PointT<T> sa = scaled(a), sb = scaled(b), sc = scaled(c);
            const auto ux = delaunay_detail::difference(sb.x, sa.x),
                       uy = delaunay_detail::difference(sb.y, sa.y);
            const auto vx = delaunay_detail::difference(sc.x, sa.x),
                       vy = delaunay_detail::difference(sc.y, sa.y);
            const auto uu = delaunay_detail::add(delaunay_detail::multiply(ux, ux),
                                                 delaunay_detail::multiply(uy, uy));
            const auto vv = delaunay_detail::add(delaunay_detail::multiply(vx, vx),
                                                 delaunay_detail::multiply(vy, vy));
            const auto den = delaunay_detail::determinant(ux, uy, vx, vy);
            const auto x = delaunay_detail::add(delaunay_detail::multiply(uu, vy),
                                                delaunay_detail::multiply(vv, uy), -1);
            const auto y = delaunay_detail::add(delaunay_detail::multiply(vv, ux),
                                                delaunay_detail::multiply(uu, vx), -1);
            auto estimate = [](const delaunay_detail::ExpansionT<T>& expansion) {
                T result = 0;
                for (T part : expansion) result += part;
                return result;
            };
            const T denominator = 2 * estimate(den);
            if (denominator == 0) throw std::runtime_error("degenerate Delaunay triangle");
            center = {scalar_ldexp(sa.x + estimate(x) / denominator, exponent),
                      scalar_ldexp(sa.y + estimate(y) / denominator, exponent)};
        }
        if (!is_finite(center.x) || !is_finite(center.y))
            throw std::overflow_error("Voronoi vertex out of range");
        return center;
    }
}
} // namespace voronoi_detail

// Ordinary Euclidean Voronoi diagram via the Delaunay dual. O(N log N)
// construction and O(N) storage. See delaunay.hpp for predicate precision.
// Exact duplicate sites are owned by their smallest ORIGINAL index.
template <class T> class VoronoiDiagramT {
    std::vector<PointT<T>> input_;
    DelaunayTriangulationT<T> triangulation_;
    std::vector<std::vector<std::size_t>> neighbors_;
    std::vector<VoronoiEdgeT<T>> edges_;
    std::vector<VoronoiVertexT<T>> vertices_;

    void build_dual() {
        const auto& sites = triangulation_.sites;
        const auto& triangles = triangulation_.triangles;
        neighbors_.resize(sites.size());
        using Edge = std::pair<std::size_t, std::size_t>;
        std::map<Edge, std::vector<std::pair<std::size_t, std::size_t>>> faces;
        std::vector<PointT<T>> centers;
        centers.reserve(triangles.size());
        for (std::size_t t = 0; t < triangles.size(); ++t) {
            const auto& triangle = triangles[t];
            centers.push_back(voronoi_detail::triangle_center(
                sites[triangle[0]], sites[triangle[1]], sites[triangle[2]]));
            for (int k = 0; k < 3; ++k) {
                auto edge = std::minmax(triangle[k], triangle[(k + 1) % 3]);
                faces[edge].push_back({t, triangle[(k + 2) % 3]});
            }
        }
        const delaunay_detail::PredicatesT<T> predicates(sites);
        std::vector<std::size_t> parent(triangles.size());
        std::iota(parent.begin(), parent.end(), 0);
        auto root = [&](std::size_t v) {
            while (parent[v] != v) {
                parent[v] = parent[parent[v]];
                v = parent[v];
            }
            return v;
        };
        // A triangulation may choose arbitrary diagonals on cocircular sites.
        // Merge their coincident circumcenters and omit the zero-length duals.
        for (const auto& item : faces) {
            if (item.second.size() == 2) {
                const auto a = item.second[0].first, b = item.second[1].first;
                const auto& triangle = triangles[a];
                if (predicates.incircle(triangle[0], triangle[1], triangle[2],
                                        item.second[1].second) == 0) {
                    parent[root(a)] = root(b);
                }
            }
        }
        for (std::size_t i = 0; i < parent.size(); ++i) parent[i] = root(i);
        for (std::size_t i = 0; i < triangles.size(); ++i)
            if (parent[i] == i)
                vertices_.push_back({centers[i], triangulation_.representative[triangles[i][0]]});

        for (const auto& pair : triangulation_.edges) {
            const auto u = pair.first, v = pair.second;
            neighbors_[u].push_back(v);
            neighbors_[v].push_back(u);
            const PointT<T> delta = sites[v] - sites[u];
            PointT<T> normal = perpendicular(delta);
            if constexpr (is_floating_v<T>) normal = normal / length(delta);
            const auto found = faces.find(pair);
            const auto original_u = triangulation_.representative[u];
            const auto original_v = triangulation_.representative[v];
            if (found == faces.end()) {
                edges_.push_back(
                    {original_u, original_v, VoronoiEdgeKind::line, sites[u] + delta / 2, normal});
            } else if (found->second.size() == 1) {
                const auto face = found->second[0];
                // Use certified CCW topology instead of recomputing a rounded
                // orientation, which may be zero for nearly collinear sites.
                bool forward = false;
                const auto& triangle = triangles[face.first];
                for (int k = 0; k < 3; ++k)
                    if (triangle[k] == u && triangle[(k + 1) % 3] == v) forward = true;
                const PointT<T> outward = forward ? normal * -1 : normal;
                edges_.push_back({original_u, original_v, VoronoiEdgeKind::ray,
                                  centers[parent[face.first]], outward});
            } else {
                const auto a = parent[found->second[0].first], b = parent[found->second[1].first];
                if (a == b) continue;
                edges_.push_back({original_u, original_v, VoronoiEdgeKind::segment, centers[a],
                                  centers[b] - centers[a]});
            }
        }
    }

  public:
    explicit VoronoiDiagramT(std::vector<PointT<T>> sites)
        : input_(std::move(sites)), triangulation_(delaunay_triangulation(input_)) {
        build_dual();
    }

    const std::vector<PointT<T>>& sites() const { return input_; }

    const DelaunayTriangulationT<T>& triangulation() const { return triangulation_; }

    const std::vector<VoronoiEdgeT<T>>& edges() const { return edges_; }

    const std::vector<VoronoiVertexT<T>>& vertices() const { return vertices_; }

    std::size_t site_owner(std::size_t index) const {
        if (index >= input_.size()) throw std::out_of_range("Voronoi site index");
        return triangulation_.representative[triangulation_.original_to_site[index]];
    }

    // O(d log d) for d Delaunay neighbors. The original index must be used.
    // A duplicate non-owner or zero-area/empty clipped cell returns {}.
    std::vector<PointT<T>> cell(std::size_t index, PointT<T> lower, PointT<T> upper) const {
        voronoi_detail::validate_box(lower, upper);
        if (site_owner(index) != index) return {};
        const std::size_t unique = triangulation_.original_to_site[index];
        const PointT<T> origin = triangulation_.sites[unique];
        std::vector<HalfPlaneT<T>> constraints;
        constraints.reserve(neighbors_[unique].size());
        for (const auto other : neighbors_[unique]) {
            const PointT<T> delta = triangulation_.sites[other] - origin;
            constraints.push_back({delta.x, delta.y, norm2(delta) / 2});
        }
        auto polygon = half_plane_intersection(constraints, lower - origin, upper - origin);
        for (auto& point : polygon) point = point + origin;
        return polygon;
    }

    // All assigned cells, indexed like the original input. O(N log N) total,
    // O(N) total output for a RECTANGULAR domain (not N independent all-pair HPI).
    std::vector<std::vector<PointT<T>>> cells(PointT<T> lower, PointT<T> upper) const {
        voronoi_detail::validate_box(lower, upper);
        std::vector<std::vector<PointT<T>>> result(input_.size());
        for (const auto original : triangulation_.representative)
            result[original] = cell(original, lower, upper);
        return result;
    }
};

template <class T = Real> inline VoronoiDiagramT<T> voronoi_diagram(std::vector<PointT<T>> sites) {
    return VoronoiDiagramT<T>(std::move(sites));
}

template <class T = Real>
inline std::vector<std::vector<PointT<T>>> voronoi_cells(std::vector<PointT<T>> sites,
                                                         PointT<T> lower, PointT<T> upper) {
    return VoronoiDiagramT<T>(std::move(sites)).cells(lower, upper);
}

template <class T = Real>
inline std::vector<PointT<T>> voronoi_cell(std::vector<PointT<T>> sites, std::size_t index,
                                           PointT<T> lower, PointT<T> upper) {
    return VoronoiDiagramT<T>(std::move(sites)).cell(index, lower, upper);
}

template <class T> struct EmptyCircleResultT {
    PointT<T> center;
    T squared_radius;
    std::size_t nearest_site;
};

// Largest empty circle whose CENTER lies in the box. The disk itself need not
// fit inside the box. Input points are forbidden in its open interior.
// O(N log N), nullopt if there are no sites. This is NOT a disk-inscribed-in-box API.
template <class T = Real>
inline std::optional<EmptyCircleResultT<T>>
largest_empty_circle_in_box(const VoronoiDiagramT<T>& diagram, PointT<T> lower, PointT<T> upper) {
    auto cells = diagram.cells(lower, upper);
    std::optional<EmptyCircleResultT<T>> best;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        for (const auto& vertex : cells[i]) {
            const T squared_radius = norm2(vertex - diagram.sites()[i]);
            if (!best || squared_radius > best->squared_radius)
                best = EmptyCircleResultT<T>{vertex, squared_radius, i};
        }
    }
    return best;
}

// A SIMPLE polygon, in either orientation, may be concave. Only the CENTER is
// constrained to it, not the entire disk. O(N*M + N log N) with M polygon vertices.
// The diagram's finite vertices, boundary intersections and polygon vertices
// contain a maximizer. Nullopt for no sites or a polygon with fewer than 3 vertices.
template <class T = Real>
inline std::optional<EmptyCircleResultT<T>>
largest_empty_circle_in_polygon(const VoronoiDiagramT<T>& diagram,
                                const std::vector<PointT<T>>& polygon) {
    if (diagram.sites().empty() || polygon.size() < 3) return std::nullopt;
    std::optional<EmptyCircleResultT<T>> best;
    auto consider = [&](PointT<T> point, std::size_t site) {
        const T squared_radius = norm2(point - diagram.sites()[site]);
        if (!best || squared_radius > best->squared_radius)
            best = EmptyCircleResultT<T>{point, squared_radius, site};
    };
    for (const auto& vertex : diagram.vertices())
        if (contains(polygon, vertex.point) != Location::outside)
            consider(vertex.point, vertex.site);
    for (const auto& edge : diagram.edges()) {
        for (std::size_t i = 0; i < polygon.size(); ++i) {
            for (const auto& intersection :
                 edge.segment_intersections(polygon[i], polygon[(i + 1) % polygon.size()])) {
                consider(intersection, edge.first_site);
            }
        }
    }
    for (const auto& point : polygon) {
        std::size_t closest = 0;
        for (std::size_t i = 1; i < diagram.sites().size(); ++i)
            if (norm2(point - diagram.sites()[i]) < norm2(point - diagram.sites()[closest]))
                closest = i;
        consider(point, diagram.site_owner(closest));
    }
    return best;
}

using VoronoiEdge = VoronoiEdgeT<Real>;
using VoronoiVertex = VoronoiVertexT<Real>;
using VoronoiDiagram = VoronoiDiagramT<Real>;
using EmptyCircleResult = EmptyCircleResultT<Real>;

} // namespace cp_geometry
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC pop_options
#endif
