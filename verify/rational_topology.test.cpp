#include "fraction/rational.hpp"
#include "geometry/delaunay.hpp"
#include "geometry/directed_line_enumeration.hpp"
#include "geometry/power_diagram.hpp"
#include "geometry/voronoi.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <iostream>
#include <random>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <vector>

namespace {
using namespace cp_geometry;
using Q = cp_arithmetic::Rational;
using P = PointT<Q>;
using Record = std::array<std::size_t, 3>;

Q rational(long long numerator, long long denominator = 1) { return Q(numerator) / denominator; }

void verify_triangulation(const std::vector<P>& input) {
    const auto result = delaunay_triangulation(input);
    for (const auto& triangle : result.triangles) {
        const P a = result.sites[triangle[0]];
        const P b = result.sites[triangle[1]];
        const P c = result.sites[triangle[2]];
        assert(cross(b - a, c - a) > 0);
        const P center = voronoi_detail::triangle_center(a, b, c);
        const Q radius_squared = norm2(a - center);
        assert(norm2(b - center) == radius_squared);
        assert(norm2(c - center) == radius_squared);
        for (const auto& point : result.sites) assert(norm2(point - center) >= radius_squared);
    }
    if (!result.triangles.empty()) {
        assert(result.triangles.size() == 2 * result.sites.size() - 2 - result.hull.size());
        assert(result.edges.size() == 3 * result.sites.size() - 3 - result.hull.size());
    }
    for (std::size_t index = 0; index < input.size(); ++index) {
        assert(result.sites[result.original_to_site[index]] == input[index]);
        assert(result.representative[result.original_to_site[index]] <= index);
    }
}

void verify_directed_lines(const std::vector<P>& points) {
    std::vector<Record> quadratic;
    std::vector<Record> low_memory;
    std::vector<Record> sorted;
    for_each_directed_line(points, [&](std::size_t from, std::size_t to, std::size_t count) {
        std::size_t expected = 0;
        for (const auto& point : points)
            expected += cross(points[to] - points[from], point - points[from]) > 0;
        assert(count == expected);
        quadratic.push_back({from, to, count});
    });
    for_each_directed_line_low_memory(points,
                                      [&](std::size_t from, std::size_t to, std::size_t count) {
                                          low_memory.push_back({from, to, count});
                                      });
    assert(quadratic == low_memory);
    for_each_directed_line_by_left_count(points,
                                         [&](std::size_t from, std::size_t to, std::size_t count) {
                                             sorted.push_back({from, to, count});
                                         });
    std::stable_sort(quadratic.begin(), quadratic.end(),
                     [](const Record& a, const Record& b) { return a[2] < b[2]; });
    assert(quadratic == sorted);
}

// Independent quadratic clipping reference; no HPI or diagram implementation.
std::vector<P> reference_cell(const std::vector<PowerSiteT<Q>>& sites, std::size_t selected) {
    std::vector<P> polygon{{-2, -2}, {2, -2}, {2, 2}, {-2, 2}};
    for (std::size_t other = 0; other < sites.size(); ++other) {
        if (other == selected) continue;
        const auto& a = sites[selected];
        const auto& b = sites[other];
        if (a.point == b.point && a.weight == b.weight && other < selected) return {};
        const P normal = (b.point - a.point) * Q(2);
        const Q offset = norm2(b.point) - norm2(a.point) + a.weight - b.weight;
        std::vector<P> next;
        for (std::size_t i = 0; i < polygon.size(); ++i) {
            const P first = polygon[i];
            const P second = polygon[(i + 1) % polygon.size()];
            const Q f = dot(normal, first) - offset;
            const Q g = dot(normal, second) - offset;
            if (f <= 0) next.push_back(first);
            if ((f < 0 && g > 0) || (f > 0 && g < 0))
                next.push_back(first + (second - first) * (f / (f - g)));
        }
        polygon = std::move(next);
    }
    return polygon;
}

void verify_diagrams(const std::vector<P>& points, std::mt19937& random_engine) {
    const VoronoiDiagramT<Q> diagram(points);
    const auto cells = diagram.cells({-2, -2}, {2, 2});
    std::vector<PowerSiteT<Q>> sites;
    for (const auto& point : points) sites.push_back({point, 0});
    Q total = 0;
    for (std::size_t i = 0; i < cells.size(); ++i) {
        assert(polygon_area(cells[i]) == polygon_area(reference_cell(sites, i)));
        total += polygon_area(cells[i]);
        for (const auto& vertex : cells[i])
            for (const auto& point : points)
                assert(norm2(vertex - points[i]) <= norm2(vertex - point));
    }
    if (!points.empty()) assert(total == 16);
    for (auto& site : sites) site.weight = rational(int(random_engine() % 15) - 7, 7);
    const auto weighted = power_diagram(sites, P{-2, -2}, P{2, 2});
    total = 0;
    for (std::size_t i = 0; i < weighted.size(); ++i) {
        assert(polygon_area(weighted[i]) == polygon_area(reference_cell(sites, i)));
        total += polygon_area(weighted[i]);
    }
    if (!points.empty()) assert(total == 16);
}

void exact_regressions() {
    assert(delaunay_triangulation({}).sites.empty());
    const std::vector<PointT<float>> float_triangle{{0, 0}, {1, 0}, {0, 1}};
    assert(delaunay_triangulation(float_triangle).triangles.size() == 1);
    assert(delaunay_triangulation(std::vector<P>{}).sites.empty());
    verify_triangulation({{0, 0}, {1, 0}, {1, 0}, {2, 0}, {3, 0}});
    verify_triangulation({{0, 0}, {1, 0}, {1, 1}, {0, 1}});
    const Q tiny = Q(1) / Q(boost::multiprecision::cpp_int(1) << 500);
    const Q huge = Q(boost::multiprecision::cpp_int(1) << 600);
    std::vector<P> difficult{{huge, huge},
                             {huge + 1, huge},
                             {huge, huge + tiny},
                             {huge + 1, huge + tiny * 2},
                             {huge + rational(1, 3), huge + tiny}};
    verify_triangulation(difficult);
    verify_directed_lines(difficult);

    const VoronoiDiagramT<Q> triangle({{0, 0}, {rational(2, 3), 0}, {0, rational(4, 5)}});
    assert(triangle.vertices().size() == 1);
    assert((triangle.vertices()[0].point == P{rational(1, 3), rational(2, 5)}));
    const VoronoiDiagramT<Q> square({{0, 0}, {1, 0}, {1, 1}, {0, 1}});
    assert(square.vertices().size() == 1);
    assert(square.edges().size() == 4);
    const auto empty = largest_empty_circle_in_box(square, P{0, 0}, P{1, 1});
    assert(empty && empty->squared_radius == rational(1, 2));
    const std::vector<P> concave{{0, 0}, {2, 0}, {2, 1}, {1, 1}, {1, 2}, {0, 2}};
    assert(largest_empty_circle_in_polygon(square, concave));

    const VoronoiEdgeT<Q> line{0, 1, VoronoiEdgeKind::line, {rational(1, 3), 0}, {0, 7}};
    const auto clipped = line.clip({-1, -1}, {1, 1});
    assert(clipped && clipped->first == P(rational(1, 3), -1));
    assert(clipped->second == P(rational(1, 3), 1));
    assert(line.segment_intersections({-1, 0}, {1, 0}) == std::vector<P>({{rational(1, 3), 0}}));

    const std::vector<PowerSiteT<Q>> weighted{{{0, 0}, 0}, {{2, 0}, rational(8, 3)}};
    const auto bisector = power_bisector(weighted[0], weighted[1]);
    assert(bisector.a * rational(1, 3) == bisector.c);
    assert(bisector.b == 0);
    assert(polygon_area(power_cell(weighted, 0, P{-1, -1}, P{1, 1})) == rational(8, 3));
    assert(power_cell(weighted, 0).kind == RegionKind::UNBOUNDED);
    const std::vector<CircleT<Q>> circles{{{0, 0}, rational(1, 3)}};
    assert(power_sites_from_circles(circles)[0].weight == rational(1, 9));
    static_assert(
        std::is_same_v<decltype(circle_territory_area(circles, 0, P{-1, -1}, P{1, 1})), Real>);
    const boost::multiprecision::cpp_int large_denominator =
        boost::multiprecision::cpp_int(1) << 20000;
    const Q huge_ratio = Q(large_denominator + 1) / Q(large_denominator - 1);
    const std::vector<CircleT<Q>> point_circle{{{0, 0}, 0}};
    const Real territory = circle_territory_area(
        point_circle, 0, P{-huge_ratio, -huge_ratio}, P{huge_ratio, huge_ratio});
    assert(is_finite(territory) && territory == 4);
    bool duplicate_rejected = false;
    try {
        verify_directed_lines({{tiny, 0}, {tiny, 0}});
    } catch (const std::invalid_argument&) {
        duplicate_rejected = true;
    }
    assert(duplicate_rejected);
}

void quad_regressions() {
#if defined(__SIZEOF_FLOAT128__) && __has_include(<quadmath.h>)
    using F = Float128;
    using FP = PointT<F>;
    const F huge = scalar_ldexp(F(1), 90);
    const std::vector<FP> points{
        {huge, huge}, {huge + 4, huge}, {huge, huge + 4}, {huge + 1, huge + 1}};
    const auto triangulation = delaunay_triangulation(points);
    assert(triangulation.sites.size() == 4 && triangulation.triangles.size() == 3);
    const VoronoiDiagramT<F> triangle({points[0], points[1], points[2]});
    assert(triangle.vertices()[0].point.x == huge + 2);
    assert(triangle.vertices()[0].point.y == huge + 2);
    const F large = scalar_ldexp(F(1), 60);
    const std::vector<FP> cancellation{{0, 0}, {large, large - 1}, {large + 1, large}};
    assert(cross(cancellation[1], cancellation[2]) == 0);
    const delaunay_detail::PredicatesT<F> exact_orientation(cancellation);
    assert(exact_orientation.orient(0, 1, 2) == 1);
    const F tiny = scalar_ldexp(F(1), -100);
    const std::vector<FP> almost_cocircular{{0, 0}, {1, 0}, {0, 1}, {1, 1 + tiny}};
    const delaunay_detail::PredicatesT<F> exact_circle(almost_cocircular);
    assert(exact_circle.incircle(0, 1, 2, 3) == -1);
    std::size_t visited = 0;
    for_each_directed_line(points, [&](std::size_t from, std::size_t to, std::size_t count) {
        std::size_t expected = 0;
        for (const auto& point : points)
            expected += cross(points[to] - points[from], point - points[from]) > 0;
        assert(count == expected);
        ++visited;
    });
    assert(visited == 12);
    const std::vector<PowerSiteT<F>> sites{{{0, 0}, 0}, {{2, 0}, F(1) / 3}};
    static_assert(std::is_same_v<decltype(power_value(sites[0], FP{})), F>);
    const auto polygon = power_cell(sites, 0, FP{-1, -1}, FP{1, 1});
    assert(scalar_abs(polygon_area(polygon) - F(23) / 6) < scalar_ldexp(F(1), -100));
#endif
}
} // namespace

int main() {
    exact_regressions();
    quad_regressions();
    std::mt19937 random_engine(7012367);
    for (int iteration = 0; iteration < 120; ++iteration) {
        const std::size_t count = 1 + random_engine() % 12;
        std::vector<P> points;
        while (points.size() < count) {
            const P point{rational(int(random_engine() % 15) - 7, 1 + random_engine() % 7),
                          rational(int(random_engine() % 15) - 7, 1 + random_engine() % 7)};
            if (std::find(points.begin(), points.end(), point) == points.end())
                points.push_back(point);
        }
        verify_triangulation(points);
        verify_directed_lines(points);
        verify_diagrams(points, random_engine);
    }
    std::cout << "Rational topology: exact Delaunay/empty-circle, directed-line brute agreement, "
                 "Voronoi/power clipping and binary128 precision passed\n";
}
