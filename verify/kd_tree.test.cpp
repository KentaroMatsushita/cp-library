#define INT(...) kd_tree_preserves_INT(__VA_ARGS__)
#define min(first, second) kd_tree_preserves_min(first, second)
#define max(first, second) kd_tree_preserves_max(first, second)
#include "data_structure/kd_tree.hpp"
#ifndef INT
#error KD-tree removed the caller INT macro
#endif
#ifndef min
#error KD-tree removed the caller min macro
#endif
#ifndef max
#error KD-tree removed the caller max macro
#endif
#undef INT
#undef min
#undef max
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using cp_spatial::KDTree2D;
using cp_spatial::KDPoint2D;
using cp_spatial::KDNeighbor2D;
using Real = long double;

bool better(const KDNeighbor2D& left, const KDNeighbor2D& right) {
    if (left.squared_distance != right.squared_distance) return left.squared_distance < right.squared_distance;
    return left.id < right.id;
}
Real squared(KDPoint2D first, KDPoint2D second) {
    const Real dx = first.x - second.x, dy = first.y - second.y;
    return std::fma(dx, dx, dy * dy);
}
std::vector<KDNeighbor2D> brute_neighbors(const std::vector<KDPoint2D>& points, KDPoint2D query,
                                         std::optional<std::size_t> excluded = std::nullopt) {
    std::vector<KDNeighbor2D> result;
    for (std::size_t i = 0; i < points.size(); ++i) {
        if (!excluded || i != *excluded) result.push_back({i, squared(points[i], query)});
    }
    std::sort(result.begin(), result.end(), better);
    return result;
}
void compare(const std::vector<KDNeighbor2D>& actual, const std::vector<KDNeighbor2D>& expected) {
    assert(actual.size() == expected.size());
    for (std::size_t i = 0; i < actual.size(); ++i) {
        assert(actual[i].id == expected[i].id);
        assert(actual[i].squared_distance == expected[i].squared_distance);
    }
}
void verify_queries(const std::vector<KDPoint2D>& points, std::mt19937_64& random, int queries) {
    const KDTree2D tree(points);
    assert(tree.size() == points.size() && tree.empty() == points.empty());
    assert(tree.points().size() == points.size());
    for (std::size_t i = 0; i < points.size(); ++i) {
        assert(tree.points()[i].x == points[i].x && tree.points()[i].y == points[i].y);
    }
    for (int trial = 0; trial < queries; ++trial) {
        const KDPoint2D query{Real(int(random() % 91) - 45) / 2, Real(int(random() % 91) - 45) / 2};
        std::optional<std::size_t> excluded;
        if (!points.empty() && random() % 2 == 0) excluded = random() % points.size();
        auto expected = brute_neighbors(points, query, excluded);
        const auto nearest = tree.nearest(query, excluded);
        assert(bool(nearest) == !expected.empty());
        if (nearest) {
            assert(nearest->id == expected.front().id);
            assert(nearest->squared_distance == expected.front().squared_distance);
        }
        const std::size_t k = random() % (points.size() + 5);
        auto top = expected;
        if (top.size() > k) top.resize(k);
        compare(tree.k_nearest(query, k, excluded), top);
        const Real radius = Real(random() % 80) / 2;
        std::vector<KDNeighbor2D> radial;
        for (const auto candidate : expected) if (candidate.squared_distance <= radius * radius) radial.push_back(candidate);
        compare(tree.radius_search(query, radius, excluded), radial);
        KDPoint2D lower{Real(int(random() % 71) - 35), Real(int(random() % 71) - 35)};
        KDPoint2D upper{Real(int(random() % 71) - 35), Real(int(random() % 71) - 35)};
        if (lower.x > upper.x) std::swap(lower.x, upper.x);
        if (lower.y > upper.y) std::swap(lower.y, upper.y);
        std::vector<std::size_t> ids;
        for (std::size_t i = 0; i < points.size(); ++i) {
            if (lower.x <= points[i].x && points[i].x <= upper.x &&
                lower.y <= points[i].y && points[i].y <= upper.y) ids.push_back(i);
        }
        auto reported = tree.range_report(lower, upper);
        std::sort(reported.begin(), reported.end());
        assert(reported == ids);
        assert(tree.range_count(lower, upper) == ids.size());
    }
}

template <typename Exception, typename Function>
void must_throw(Function function) {
    bool threw = false;
    try { function(); } catch (const Exception&) { threw = true; }
    assert(threw);
}

void special_cases() {
    const KDTree2D empty;
    assert(empty.empty() && !empty.nearest({0, 0}));
    assert(empty.k_nearest({0, 0}, 100).empty());
    assert(empty.radius_search({0, 0}, 0).empty());
    assert(empty.range_report({0, 0}, {0, 0}).empty());
    assert(empty.range_count({0, 0}, {0, 0}) == 0);
    const KDTree2D one(std::vector<KDPoint2D>{{3, 4}});
    assert(one.nearest({0, 0})->id == 0 && one.nearest({0, 0})->squared_distance == 25);
    assert(!one.nearest({0, 0}, 0));
    assert(one.k_nearest({0, 0}, 100, 0).empty());
    assert(one.radius_search({0, 0}, 5).size() == 1);
    assert(one.radius_search({0, 0}, 4.999L).empty());
    assert(one.range_count({3, 4}, {3, 4}) == 1);
    const std::vector<KDPoint2D> symmetric{{1, 0}, {0, 1}, {-1, 0}, {0, -1}, {1, 0}};
    const KDTree2D tied(symmetric);
    compare(tied.k_nearest({0, 0}, 20), brute_neighbors(symmetric, {0, 0}));
    assert(tied.nearest({0, 0})->id == 0);
    assert(tied.nearest({0, 0}, 0)->id == 1);
    compare(tied.radius_search({0, 0}, 1), brute_neighbors(symmetric, {0, 0}));
    assert(tied.nearest({1, 0}, 0)->id == 4);
    assert(tied.radius_search({1, 0}, 0).size() == 2);
    assert(tied.range_count({1, 0}, {1, 0}) == 2);
    assert(tied.range_count({-1, 0}, {1, 0}) == 3);
    assert(tied.range_count({0, -1}, {0, 1}) == 2);
    struct UserPoint { long long x, y; };
    const KDTree2D adapted(std::vector<UserPoint>{{5, 4}, {0, 1}});
    assert(adapted.nearest({0, 0})->id == 1);
    auto copied = adapted;
    assert(copied.nearest({0, 0})->id == 1);
    auto moved = std::move(copied);
    assert(moved.nearest({0, 0})->id == 1);
    assert(copied.empty() && !copied.nearest({0, 0}));
    assert(copied.range_count({0, 0}, {10, 10}) == 0);
    copied = std::move(moved);
    assert(copied.nearest({0, 0})->id == 1 && moved.empty());
    assert(!moved.nearest({0, 0}));
    const Real infinity = std::numeric_limits<Real>::infinity();
    const Real nan = std::numeric_limits<Real>::quiet_NaN();
    must_throw<std::invalid_argument>([&] { KDTree2D invalid(std::vector<KDPoint2D>{{nan, 0}}); });
    must_throw<std::invalid_argument>([&] { KDTree2D invalid(std::vector<KDPoint2D>{{0, infinity}}); });
    must_throw<std::invalid_argument>([&] { one.nearest({nan, 0}); });
    must_throw<std::invalid_argument>([&] { one.k_nearest({0, infinity}, 0); });
    must_throw<std::invalid_argument>([&] { one.range_report({0, 0}, {nan, 0}); });
    must_throw<std::invalid_argument>([&] { one.range_count({1, 0}, {0, 1}); });
    must_throw<std::invalid_argument>([&] { one.radius_search({0, 0}, -1); });
    must_throw<std::invalid_argument>([&] { one.radius_search({0, 0}, infinity); });
    must_throw<std::out_of_range>([&] { one.nearest({0, 0}, 1); });
    must_throw<std::out_of_range>([&] { one.k_nearest({0, 0}, 0, 1); });
    must_throw<std::out_of_range>([&] { empty.nearest({0, 0}, 0); });
    const Real huge = std::numeric_limits<Real>::max() / 4;
    const KDTree2D outlier(std::vector<KDPoint2D>{{huge, 0}, {0, 0}});
    assert(outlier.nearest({0, 0})->id == 1);
    assert(outlier.k_nearest({0, 0}, 1)[0].id == 1);
    assert(outlier.radius_search({0, 0}, 1)[0].id == 1);
    assert(outlier.range_count({huge, 0}, {huge, 0}) == 1);
    must_throw<std::overflow_error>([&] { outlier.k_nearest({0, 0}, 2); });
    must_throw<std::overflow_error>([&] { outlier.nearest({0, 0}, 1); });
    must_throw<std::overflow_error>([&] { outlier.radius_search({0, 0}, huge); });
}

void large_cases() {
    constexpr std::size_t count = 100000;
    std::vector<KDPoint2D> same(count, {3, 4});
    const KDTree2D duplicates(same);
    assert(duplicates.nearest({0, 0})->id == 0);
    assert(duplicates.nearest({0, 0}, 0)->id == 1);
    const auto first = duplicates.k_nearest({0, 0}, 100);
    for (std::size_t i = 0; i < first.size(); ++i) assert(first[i].id == i);
    assert(duplicates.range_count({3, 4}, {3, 4}) == count);
    assert(duplicates.range_report({3, 4}, {3, 4}).size() == count);
    assert(duplicates.radius_search({3, 4}, 0).size() == count);
    std::vector<KDPoint2D> monotone;
    monotone.reserve(count);
    for (std::size_t i = 0; i < count; ++i) monotone.push_back({Real(i), Real(2 * i)});
    const KDTree2D tree(monotone);
    for (std::size_t i = 0; i < count; i += 1237) {
        const auto nearest = tree.nearest(monotone[i]);
        assert(nearest && nearest->id == i && nearest->squared_distance == 0);
        const auto excluded = tree.nearest(monotone[i], i);
        assert(excluded && excluded->id == (i == 0 ? 1 : i - 1));
    }
    assert(tree.range_count({1000, 2000}, {2000, 4000}) == 1001);
    assert(tree.range_count({1000, 1999}, {1000, 2001}) == 1);
    assert(tree.range_count({1000.1L, 2000}, {1000.2L, 2001}) == 0);
    const auto near = tree.k_nearest({50000.25L, 100000.5L}, 100);
    auto expected = brute_neighbors(monotone, {50000.25L, 100000.5L});
    expected.resize(100);
    compare(near, expected);
    std::vector<KDPoint2D> same_x;
    same_x.reserve(count);
    for (std::size_t i = 0; i < count; ++i) same_x.push_back({0, Real(i)});
    const KDTree2D vertical(same_x);
    assert(vertical.range_count({0, 123}, {0, 456}) == 334);
    assert(vertical.nearest({1, 50000.5L})->id == 50000);
}
}

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "--benchmark") {
        std::mt19937_64 random(17325);
        std::vector<KDPoint2D> points;
        points.reserve(100000);
        for (std::size_t i = 0; i < 100000; ++i) points.push_back({Real(random() % 100000000), Real(random() % 100000000)});
        const auto started = std::chrono::steady_clock::now();
        const KDTree2D tree(points);
        const auto built = std::chrono::steady_clock::now();
        std::size_t checksum = 0;
        for (std::size_t i = 0; i < 10000; ++i) checksum += tree.nearest({Real(random() % 100000000), Real(random() % 100000000)})->id;
        const auto finished = std::chrono::steady_clock::now();
        std::cout << "KD-tree benchmark: 100000 sites build " << std::chrono::duration<double>(built - started).count()
                  << " s; 10000 nearest queries " << std::chrono::duration<double>(finished - built).count()
                  << " s; checksum " << checksum << '\n';
        return 0;
    }
    special_cases();
    std::mt19937_64 random(381527);
    for (int trial = 0; trial < 400; ++trial) {
        std::vector<KDPoint2D> points;
        for (std::size_t i = 0, count = random() % 85; i < count; ++i) {
            points.push_back({Real(int(random() % 61) - 30), Real(int(random() % 61) - 30)});
        }
        verify_queries(points, random, 60);
    }
    large_cases();
    std::cout << "KD-tree: 24000 randomized brute-force comparisons, ties, exclusion, closed ranges, radii and 100000-point adversarial cases passed\n";
}
