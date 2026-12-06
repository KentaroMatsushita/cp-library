#include "fraction/rational.hpp"
#include "geometry/float/base.hpp"
#include "geometry/minimum_enclosing_circle.hpp"
#include "geometry/maximum_inscribed_circle.hpp"
#include <algorithm>
#include <cassert>
#include <iostream>
#include <optional>
#include <random>
#include <type_traits>
#include <vector>

using namespace cp_geometry;
using Q = cp_arithmetic::Rational;
using QP = PointT<Q>;
using QC = SquaredCircleT<Q>;

static Q ratio(long long numerator, long long denominator = 1) {
    return Q(numerator) / Q(denominator);
}
static bool encloses(const QC& circle, const std::vector<QP>& points) {
    for (const auto& point : points)
        if (norm2(point - circle.center) > circle.radius_squared) return false;
    return true;
}

// Independent absolute-coordinate determinant formula, with no library circle
// construction or floating-point conversion in the exhaustive reference.
static std::optional<QC> brute_circle(const std::vector<QP>& points) {
    std::optional<QC> best;
    auto offer = [&](QC circle) {
        if ((!best || circle.radius_squared < best->radius_squared) && encloses(circle, points))
            best = std::move(circle);
    };
    for (const auto& a : points) offer({a, Q(0)});
    for (std::size_t i = 0; i < points.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            const auto& a = points[i];
            const auto& b = points[j];
            QP center{(a.x + b.x) / 2, (a.y + b.y) / 2};
            offer({center, norm2(a - center)});
            for (std::size_t k = 0; k < j; ++k) {
                const auto& c = points[k];
                const Q determinant = 2 * (a.x * (b.y - c.y) + b.x * (c.y - a.y) + c.x * (a.y - b.y));
                if (determinant == 0) continue;
                const Q na = norm2(a), nb = norm2(b), nc = norm2(c);
                center = {(na * (b.y - c.y) + nb * (c.y - a.y) + nc * (a.y - b.y)) / determinant,
                          (na * (c.x - b.x) + nb * (a.x - c.x) + nc * (b.x - a.x)) / determinant};
                offer({center, norm2(a - center)});
            }
        }
    }
    return best;
}
static void exact_tests() {
    const QP a{0, 0}, b{1, 0}, c{0, 1};
    const auto diameter = circle_from_diameter_squared(b, c);
    const auto circum = circumcircle_squared(a, b, c);
    assert(diameter.center == QP(ratio(1, 2), ratio(1, 2)));
    assert(diameter.radius_squared == ratio(1, 2));
    assert(circum.center == diameter.center && circum.radius_squared == diameter.radius_squared);
    assert(circle_contains(circum, a) && !circle_contains(circum, QP(2, 2)));
    assert(!minimum_enclosing_circle_squared(std::vector<QP>{}));
    const auto point_circle = minimum_enclosing_circle_squared(std::vector<QP>{a, a, a});
    assert(point_circle->center == a && point_circle->radius_squared == 0);
    const auto collinear = minimum_enclosing_circle_squared(std::vector<QP>{{-5, 2}, {3, 2}, {1, 2}, {-5, 2}});
    assert(collinear->center == QP(-1, 2) && collinear->radius_squared == 16);
    const auto obtuse = minimum_enclosing_circle_squared(std::vector<QP>{{0, 0}, {8, 0}, {3, 1}});
    assert(obtuse->center == QP(4, 0) && obtuse->radius_squared == 16);

    Q huge = 1;
    for (int i = 0; i < 100; ++i) huge *= 10;
    for (Q scale : {huge, Q(1) / huge}) {
        const QP shift{huge, -huge};
        const std::vector<QP> points{shift, shift + QP(scale, 0), shift + QP(0, scale)};
        const auto result = minimum_enclosing_circle_squared(points);
        assert(result->center == shift + QP(scale / 2, scale / 2));
        assert(result->radius_squared == scale * scale / 2);
        assert(encloses(*result, points));
    }

    std::mt19937_64 random(0xf8193a2dULL);
    for (int trial = 0; trial < 260; ++trial) {
        std::vector<QP> points;
        const int count = 1 + random() % 8;
        for (int i = 0; i < count; ++i)
            points.push_back({ratio(static_cast<int>(random() % 31) - 15, 1 + random() % 7),
                              ratio(static_cast<int>(random() % 31) - 15, 1 + random() % 7)});
        const auto expected = brute_circle(points);
        for (int permutation = 0; permutation < 3; ++permutation) {
            std::shuffle(points.begin(), points.end(), random);
            const auto actual = minimum_enclosing_circle_squared(points, random());
            assert(actual->center == expected->center);
            assert(actual->radius_squared == expected->radius_squared);
            assert(encloses(*actual, points));
        }
    }
}

static void approximate_rational_tests() {
    const CircleT<Q> disk({0, 0}, 1), translated({1, 0}, 1);
    const SquaredCircleT<Q> squared({0, 0}, 1);
    const Real pi = scalar_acos(Real(-1));
    static_assert(std::is_same_v<decltype(circle_area(disk)), Real>);
    assert(scalar_abs(circle_area(squared) - pi) < 1e-18L);
    const auto line_points = line_circle_intersections(LineT<Q>({-2, 0}, {2, 0}), squared);
    assert(line_points.size() == 2 && near(line_points[0], Point(-1, 0)) && near(line_points[1], Point(1, 0)));
    assert(segment_circle_intersections(QP(0, 0), QP(2, 0), disk).size() == 1);
    const auto intersections = circle_intersections(disk, translated);
    assert(intersections.points.size() == 2);
    assert(scalar_abs(intersections.points[0].x - 0.5L) < 1e-18L);
    const Real overlap = 2 * pi / 3 - scalar_sqrt(Real(3)) / 2;
    assert(scalar_abs(circle_overlap_area(disk, translated) - overlap) < 1e-18L);
    const std::vector<QP> square{{-2, -2}, {2, -2}, {2, 2}, {-2, 2}};
    assert(scalar_abs(circle_polygon_intersection_area(squared, square) - pi) < 1e-18L);
    assert(tangent_points(squared, QP(2, 0)).size() == 2);
    assert(common_tangents(disk, CircleT<Q>({4, 0}, 1)).tangents.size() == 4);
    const auto diameter = circle_from_diameter(QP(-1, 0), QP(1, 0));
    const auto circum = circumcircle(QP(0, 0), QP(1, 0), QP(0, 1));
    assert(diameter.radius == 1 && near(circum.center, Point(0.5L, 0.5L)));
    const auto in = incircle(QP(0, 0), QP(2, 0), QP(0, 1));
    const Real expected = (3 - scalar_sqrt(Real(5))) / 2;
    assert(scalar_abs(in.radius - expected) < 1e-18L);
    const auto enclosing = minimum_enclosing_circle(std::vector<QP>{{0, 0}, {1, 0}, {0, 1}});
    static_assert(std::is_same_v<std::decay_t<decltype(*enclosing)>, Circle>);
    assert(scalar_abs(enclosing->radius - scalar_sqrt(Real(0.5L))) < 1e-18L);
    const auto convex = convex_polygon_maximum_inscribed_circle(std::vector<QP>{{0, 0}, {2, 0}, {0, 1}}, 1e-14L, 180);
    assert(scalar_abs(convex->radius - expected) < 1e-12L);
    const auto general = maximum_inscribed_circle(square, 1e-12L, 10000);
    assert(general->radius > 2 - 1e-12L && general->radius <= 2);
}

#if defined(__SIZEOF_FLOAT128__) && __has_include(<quadmath.h>)
static void quad_tests() {
    using F = Float128;
    using P = PointT<F>;
    const F tiny = scalar_ldexp(F(1), -90);
    const F precision = scalar_ldexp(F(1), -100);
    const F pi = scalar_acos(F(-1));
    const CircleT<F> disk({1 + tiny, tiny}, 1);
    static_assert(std::is_same_v<decltype(circle_area(disk)), F>);
    assert(circle_area(disk) == pi);
    const auto line_points = line_circle_intersections(LineT<F>({-1, tiny}, {3, tiny}), disk);
    static_assert(std::is_same_v<std::decay_t<decltype(line_points[0])>, P>);
    assert(line_points.size() == 2 && scalar_abs(line_points[0].x - tiny) < precision);
    const auto intersection = circle_intersections(CircleT<F>({0, 0}, 1), CircleT<F>({1, 0}, 1));
    assert(scalar_abs(scalar_abs(intersection.points[0].y) - scalar_sqrt(F(3)) / 2) < precision);
    assert(segment_circle_intersections(P(-2, 0), P(2, 0), CircleT<F>({0, 0}, 1)).size() == 2);
    assert(tangent_points(disk, P(3 + tiny, tiny)).size() == 2);
    assert(common_tangents(disk, CircleT<F>({5 + tiny, tiny}, 1)).tangents.size() == 4);
    assert(circle_overlap_area(disk, disk) == pi);
    const std::vector<P> square{{-2, -2}, {2, -2}, {2, 2}, {-2, 2}};
    assert(scalar_abs(circle_polygon_intersection_area(CircleT<F>({0, 0}, 1), square) - pi) < precision);
    const auto enclosing = minimum_enclosing_circle(std::vector<P>{{tiny, 0}, {2 + tiny, 0}, {1 + tiny, 1}});
    static_assert(std::is_same_v<std::decay_t<decltype(*enclosing)>, CircleT<F>>);
    assert(enclosing->center.x == 1 + tiny && enclosing->radius == 1);
    const auto close = minimum_enclosing_circle(std::vector<P>{{1, 1}, {1 + tiny, 1}, {1, 1 + tiny}});
    assert(close->center == P(1 + tiny / 2, 1 + tiny / 2));
    assert(scalar_abs(close->radius / tiny - scalar_sqrt(F(1) / 2)) < precision);
    const auto squared = minimum_enclosing_circle_squared(std::vector<P>{{0, 0}, {1, 0}, {0, 1}});
    assert(squared->radius_squared == F(1) / 2);
    const auto in = incircle(P(0, 0), P(2, 0), P(0, 1));
    const F expected = (3 - scalar_sqrt(F(5))) / 2;
    assert(scalar_abs(in.radius - expected) < precision);
    const auto convex = convex_polygon_maximum_inscribed_circle(std::vector<P>{{0, 0}, {2, 0}, {0, 1}}, precision, 220);
    static_assert(std::is_same_v<std::decay_t<decltype(*convex)>, InscribedCircleResultT<F>>);
    assert(scalar_abs(convex->radius - expected) < scalar_ldexp(F(1), -95));
    const auto general = maximum_inscribed_circle(square, precision, 10000);
    assert(2 - general->radius < precision && general->radius <= 2);
    // Mixed exact and quad inputs promote the numerical kernel to quad.
    static_assert(std::is_same_v<decltype(circle_overlap_area(CircleT<Q>({0, 0}, 1), disk)), F>);
    assert(circle_intersections(CircleT<Q>({0, 0}, 1), CircleT<F>({1, 0}, 1)).points.size() == 2);
}
#endif

int main() {
    exact_tests();
    approximate_rational_tests();
#if defined(__SIZEOF_FLOAT128__) && __has_include(<quadmath.h>)
    quad_tests();
#endif
    std::cout << "rational/quad circles: exact exhaustive MEC, constructions, numerical circle APIs and inscribed circles passed\n";
}
