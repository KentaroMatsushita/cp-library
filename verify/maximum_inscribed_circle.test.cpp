#include "geometry/maximum_inscribed_circle.hpp"
#include "geometry/float/base.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace cp_geometry;

void require(bool condition, int line) {
    if (!condition) {
        throw std::runtime_error("maximum inscribed circle failed at line " + std::to_string(line));
    }
}

#define CHECK_INSCRIBED(condition) require(bool(condition), __LINE__)

bool close(Real a, Real b, Real tolerance = 1e-7L) {
    return std::abs(a - b) <= tolerance;
}

Real clearance(const std::vector<Point>& polygon, Point point) {
    if (contains(polygon, point) == Location::outside) {
        return -1;
    }
    Real answer = std::numeric_limits<Real>::infinity();
    for (std::size_t i = 0; i < polygon.size(); ++i) {
        answer = (std::min)(answer,
                            segment_distance(polygon[i], polygon[(i + 1) % polygon.size()], point));
    }
    return answer;
}

void check_containment(const std::vector<Point>& polygon, const InscribedCircleResult& result) {
    CHECK_INSCRIBED(contains(polygon, result.center) != Location::outside);
    CHECK_INSCRIBED(clearance(polygon, result.center) + 1e-8L >= result.radius);
    CHECK_INSCRIBED(result.radius >= 0 && result.upper_bound >= result.radius);
}

void analytic(std::vector<Point> polygon, Real exact) {
    for (int direction = 0; direction < 2; ++direction) {
        if (direction) {
            std::reverse(polygon.begin(), polygon.end());
        }
        auto general = maximum_inscribed_circle(polygon, 1e-6L, 300000);
        auto convex = convex_polygon_maximum_inscribed_circle(polygon, 1e-10L, 120);
        CHECK_INSCRIBED(general && general->converged && convex && convex->converged);
        CHECK_INSCRIBED(close(general->radius, exact, 1.1e-6L));
        CHECK_INSCRIBED(close(convex->radius, exact, 2e-10L));
        CHECK_INSCRIBED(general->upper_bound + 1e-9L >= exact);
        CHECK_INSCRIBED(convex->upper_bound + 1e-9L >= exact);
        check_containment(polygon, *general);
        check_containment(polygon, *convex);
    }
}
} // namespace

int main() {
    using namespace cp_geometry;
    CHECK_INSCRIBED(!maximum_inscribed_circle({}));
    CHECK_INSCRIBED(!convex_polygon_maximum_inscribed_circle({}));
    for (auto polygon : std::vector<std::vector<Point>>{
             {{2, 3}}, {{0, 0}, {3, 4}}, {{0, 0}, {1, 1}, {2, 2}, {0, 0}}}) {
        auto a = maximum_inscribed_circle(polygon),
             b = convex_polygon_maximum_inscribed_circle(polygon);
        CHECK_INSCRIBED(a && b && a->radius == 0 && b->radius == 0 && a->converged && b->converged);
    }
    analytic({{0, 0}, {10, 0}, {10, 4}, {0, 4}}, 2);
    analytic({{0, 0}, {4, 0}, {0, 3}}, 1);
    analytic({{0, 0}, {2, 0}, {1, std::sqrt(Real(3))}}, std::sqrt(Real(3)) / 3);
    analytic({{0, 0}, {0, 0}, {5, 0}, {10, 0}, {10, 2}, {10, 4}, {0, 4}, {0, 0}}, 2);
    {
        // Long rectangles should terminate from the bounding-box radius bound.
        std::vector<Point> rectangle{{0, -1}, {1000000000, -1}, {1000000000, 1}, {0, 1}};
        auto result = maximum_inscribed_circle(rectangle, 1e-8L, 3);
        CHECK_INSCRIBED(result && result->converged && close(result->radius, 1));
        CHECK_INSCRIBED(result->evaluations == 1);
    }
    const std::vector<Point> concave{{0, 0}, {3, 0}, {3, 1}, {1, 1}, {1, 3}, {0, 3}};
    auto l = maximum_inscribed_circle(concave, 1e-7L, 300000);
    CHECK_INSCRIBED(l && l->converged && close(l->radius, 2 - std::sqrt(Real(2)), 1.1e-7L));
    CHECK_INSCRIBED(norm2(l->center - Point{l->radius, l->radius}) < 1e-12L);
    check_containment(concave, *l);
    bool rejected = false;
    try {
        (void)convex_polygon_maximum_inscribed_circle(concave);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    CHECK_INSCRIBED(rejected);
    {
        std::vector<Point> star;
        const Real pi = std::acos(Real(-1));
        for (int i = 0; i < 5; ++i) {
            star.push_back({std::cos(4 * pi * i / 5), std::sin(4 * pi * i / 5)});
        }
        rejected = false;
        try {
            (void)convex_polygon_maximum_inscribed_circle(star);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        CHECK_INSCRIBED(rejected);
    }
    {
        auto limited = maximum_inscribed_circle(concave, 1e-9L, 1);
        CHECK_INSCRIBED(limited && !limited->converged && limited->evaluations == 1);
        CHECK_INSCRIBED(limited->upper_bound >= 2 - std::sqrt(Real(2)));
        check_containment(concave, *limited);
        auto limited_convex =
            convex_polygon_maximum_inscribed_circle({{0, 0}, {4, 0}, {0, 3}}, 1e-12L, 1);
        CHECK_INSCRIBED(limited_convex && !limited_convex->converged &&
                        limited_convex->evaluations == 1);
        CHECK_INSCRIBED(limited_convex->radius <= 1 + 1e-9L &&
                        limited_convex->upper_bound >= 1 - 1e-9L);
    }
    std::mt19937 random(893475);
    for (int trial = 0; trial < 80; ++trial) {
        std::vector<Point> points;
        for (int i = 0; i < 12; ++i) {
            points.push_back({Real(int(random() % 61) - 30), Real(int(random() % 61) - 30)});
        }
        auto polygon = convex_hull(points);
        auto convex = convex_polygon_maximum_inscribed_circle(polygon, 1e-9L, 120);
        auto general = maximum_inscribed_circle(polygon, 1e-4L, 150000);
        CHECK_INSCRIBED(convex && convex->converged && general && general->converged);
        CHECK_INSCRIBED(close(convex->radius, general->radius, 1.1e-4L));
        check_containment(polygon, *convex);
        check_containment(polygon, *general);
        if (trial < 10) {
            Real sampled = 0;
            for (int x = -30; x <= 30; ++x) {
                for (int y = -30; y <= 30; ++y) {
                    sampled = (std::max)(sampled, clearance(polygon, {Real(x), Real(y)}));
                }
            }
            CHECK_INSCRIBED(convex->radius + 1e-7L >= sampled);
            CHECK_INSCRIBED(general->upper_bound + 1e-7L >= sampled);
        }
    }
    {
        // Translation, scaling and orientation must preserve the geometric answer.
        std::vector<Point> polygon{{0, 0}, {4, 0}, {0, 3}};
        const Point offset{1e12L, -1e12L};
        for (auto& point : polygon) {
            point = point * 100 + offset;
        }
        auto result = convex_polygon_maximum_inscribed_circle(polygon, 1e-5L);
        CHECK_INSCRIBED(result && result->converged && close(result->radius, 100, 1e-5L));
        CHECK_INSCRIBED(norm2(result->center - (offset + Point{100, 100})) < 1e-9L);
    }
    for (Real precision : {0.L, -1.L, std::numeric_limits<Real>::infinity(),
                           std::numeric_limits<Real>::quiet_NaN()}) {
        rejected = false;
        try {
            (void)maximum_inscribed_circle(concave, precision);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        CHECK_INSCRIBED(rejected);
    }
    rejected = false;
    try {
        (void)maximum_inscribed_circle(
            {{0, 0}, {1, std::numeric_limits<Real>::infinity()}, {1, 0}});
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    CHECK_INSCRIBED(rejected);
    rejected = false;
    try {
        (void)maximum_inscribed_circle({{0, 0}, {1e-1000L, 0}, {1, 1}, {0, 1}});
    } catch (const std::overflow_error&) {
        rejected = true;
    }
    CHECK_INSCRIBED(rejected);
    std::cout << "maximum inscribed circle: analytic polygons, concave L, 80 convex/general "
                 "comparisons, containment and explicit search limits passed\n";
}
