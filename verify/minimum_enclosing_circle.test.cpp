#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

#define INT(value) int value
#define IN(...) caller_input(__VA_ARGS__)
#define OUT(...) caller_output(__VA_ARGS__)
#define ON 8193
#define min(first, second) ((first) < (second) ? (first) : (second))
#define max(first, second) ((first) > (second) ? (first) : (second))
#define all(value) (value).begin(), (value).end()
#define rep(index, count) for (int index = 0; index < (count); ++index)
#include "geometry/minimum_enclosing_circle.hpp"
static_assert(min(4, 6) == 4 && max(4, 6) == 6 && ON == 8193);
#ifndef INT
#error INT must be preserved
#endif
#ifndef IN
#error IN must be preserved
#endif
#ifndef OUT
#error OUT must be preserved
#endif
#undef min
#undef max
#undef ON

using cp_geometry::Circle;
using cp_geometry::Point;
using cp_geometry::Real;
using cp_geometry::minimum_enclosing_circle;

static void close(Real actual, Real expected, Real tolerance = 1e-9L) {
    if (std::abs(actual-expected) > tolerance) {
        std::cerr << "actual=" << double(actual) << " expected=" << double(expected) << '\n';
        std::abort();
    }
}

static bool contains(const Circle& circle, Point point, Real tolerance = 1e-10L) {
    return std::hypot(point.x-circle.center.x, point.y-circle.center.y) <= circle.radius+tolerance;
}

// Independent exhaustive reference: an optimum is supported by at most three points.
static Circle brute_circle(const std::vector<Point>& points) {
    Circle best(points.front(), std::numeric_limits<Real>::max()/16);
    auto consider = [&](const Circle& candidate) {
        if (candidate.radius >= best.radius) return;
        for (Point point : points) if (!contains(candidate, point)) return;
        best = candidate;
    };
    for (Point point : points) consider(Circle(point, 0));
    for (std::size_t first = 0; first < points.size(); ++first) {
        for (std::size_t second = 0; second < first; ++second) {
            consider(cp_geometry::circle_from_diameter(points[first], points[second]));
            for (std::size_t third = 0; third < second; ++third) {
                if (cp_geometry::cross(points[second]-points[first], points[third]-points[first]) == 0)
                    continue;
                consider(cp_geometry::circumcircle(points[first], points[second], points[third]));
            }
        }
    }
    return best;
}

static Circle checked_circle(const std::vector<Point>& points, std::uint64_t seed = 123) {
    const auto result = minimum_enclosing_circle(points, seed);
    assert(result);
    // The final radius is recomputed from original points, so no geometric EPS is needed.
    for (Point point : points) assert(contains(*result, point, 0));
    return *result;
}

int main() {
    assert(!minimum_enclosing_circle({}));
    auto circle = checked_circle({{3, -7}});
    close(circle.center.x, 3); close(circle.center.y, -7); close(circle.radius, 0);
    circle = checked_circle({{2, 5}, {2, 5}, {2, 5}});
    close(circle.center.x, 2); close(circle.center.y, 5); close(circle.radius, 0);
    circle = checked_circle({{-4, 1}, {6, 1}});
    close(circle.center.x, 1); close(circle.center.y, 1); close(circle.radius, 5);
    circle = checked_circle({{-5, -10}, {0, 0}, {3, 6}, {-5, -10}, {1, 2}});
    close(circle.center.x, -1); close(circle.center.y, -2); close(circle.radius, 4*std::sqrt(Real(5)));
    circle = checked_circle({{0, 0}, {4, 0}, {1, 0.01L}});
    close(circle.center.x, 2); close(circle.center.y, 0); close(circle.radius, 2);
    circle = checked_circle({{0, 0}, {2, 0}, {0, 2}});
    close(circle.center.x, 1); close(circle.center.y, 1); close(circle.radius, std::sqrt(Real(2)));
    circle = checked_circle({{0, 0}, {2, 0}, {1, std::sqrt(Real(3))}});
    close(circle.center.x, 1); close(circle.center.y, std::sqrt(Real(3))/3);
    close(circle.radius, 2/std::sqrt(Real(3)));
    circle = checked_circle({{-1, 0}, {1, 0}, {0, 1+1e-14L}});
    close(circle.radius, 1, 1e-12L);
    circle = checked_circle({{0, 0}, {1, 1e-30L}, {2, 0}});
    close(circle.center.x, 1); close(circle.center.y, 0); close(circle.radius, 1);

    // Scale normalization preserves point clouds much smaller than geometry::eps.
    const Real tiny = 1e-100L;
    circle = checked_circle({{-tiny, 0}, {tiny, 0}, {0, tiny}});
    assert(circle.radius > 0);
    close(circle.radius/tiny, 1);
    close(circle.center.x/tiny, 0); close(circle.center.y/tiny, 0);
    const Real huge = 1e100L;
    circle = checked_circle({{-huge, 0}, {huge, 0}, {0, huge}});
    close(circle.radius/huge, 1);

    const Point translation{1e12L, -1e12L};
    circle = checked_circle({translation+Point{-3, 0}, translation+Point{3, 0},
                             translation+Point{0, 3}, translation+Point{0, -3}});
    close(circle.center.x, translation.x); close(circle.center.y, translation.y); close(circle.radius, 3);

    bool rejected = false;
    try { (void)minimum_enclosing_circle({{std::numeric_limits<Real>::infinity(), 0}}); }
    catch (const std::invalid_argument&) { rejected = true; }
    assert(rejected);
    rejected = false;
    try { (void)minimum_enclosing_circle({{0, std::numeric_limits<Real>::quiet_NaN()}}); }
    catch (const std::invalid_argument&) { rejected = true; }
    assert(rejected);
    rejected = false;
    try { (void)minimum_enclosing_circle({{std::numeric_limits<Real>::max(), 0},
                                         {-std::numeric_limits<Real>::max(), 0}}); }
    catch (const std::overflow_error&) { rejected = true; }
    assert(rejected);

    std::mt19937_64 random(69072531);
    for (int iteration = 0; iteration < 2200; ++iteration) {
        std::vector<Point> points;
        const int count = 1+int(random()%10);
        for (int index = 0; index < count; ++index) {
            if (index && random()%7 == 0) points.push_back(points[random()%index]);
            else points.push_back({Real(int(random()%41)-20), Real(int(random()%41)-20)});
        }
        const auto original = points;
        const Circle expected = brute_circle(points);
        for (int seed = 0; seed < 3; ++seed) {
            circle = checked_circle(points, random());
            close(circle.radius, expected.radius);
            close(circle.center.x, expected.center.x);
            close(circle.center.y, expected.center.y);
            std::shuffle(points.begin(), points.end(), random);
        }
        const auto first = minimum_enclosing_circle(original);
        const auto second = minimum_enclosing_circle(original);
        assert(first->center.x == second->center.x && first->center.y == second->center.y &&
               first->radius == second->radius);
    }

    const Real pi = std::acos(Real(-1));
    std::vector<Point> cocircular;
    for (int index = 0; index < 360; ++index) {
        const Real angle = 2*pi*index/360;
        cocircular.push_back({4+3*std::cos(angle), -2+3*std::sin(angle)});
    }
    for (int seed = 0; seed < 30; ++seed) {
        circle = checked_circle(cocircular, random());
        close(circle.center.x, 4); close(circle.center.y, -2); close(circle.radius, 3);
        std::shuffle(cocircular.begin(), cocircular.end(), random);
    }

    std::vector<Point> large_points{{-100, 0}, {100, 0}, {0, -100}, {0, 100}};
    for (int index = 0; index < 100000; ++index)
        large_points.push_back({Real(int(random()%10001)-5000)/100,
                                Real(int(random()%10001)-5000)/100});
    const auto original_first = large_points.front();
    const auto original_last = large_points.back();
    const auto start = std::chrono::steady_clock::now();
    circle = checked_circle(large_points);
    const auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now()-start).count();
    close(circle.center.x, 0); close(circle.center.y, 0); close(circle.radius, 100);
    assert(large_points.front().x == original_first.x && large_points.front().y == original_first.y);
    assert(large_points.back().x == original_last.x && large_points.back().y == original_last.y);
    std::cout << "minimum enclosing circle: 2200 brute comparisons with three permutations/seeds, "
                 "degeneracies and 100004-point run passed (" << elapsed << " ms)\n";
}
