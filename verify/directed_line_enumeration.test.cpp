#include <algorithm>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <random>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>
#include "geometry/float/directed_line_enumeration.hpp"

using cp_geometry::Point;
using cp_geometry::Real;
using cp_geometry::for_each_directed_line;
using cp_geometry::for_each_directed_line_by_left_count;
using cp_geometry::for_each_directed_line_low_memory;

struct IntegerPoint {
    long long x, y;
};

struct Record {
    std::size_t from, to, left;
    bool operator==(const Record& other) const {
        return from == other.from && to == other.to && left == other.left;
    }
};

static __int128 cross(const IntegerPoint& pivot, const IntegerPoint& first,
                      const IntegerPoint& second) {
    const __int128 first_x = __int128(first.x)-pivot.x;
    const __int128 first_y = __int128(first.y)-pivot.y;
    const __int128 second_x = __int128(second.x)-pivot.x;
    const __int128 second_y = __int128(second.y)-pivot.y;
    return first_x*second_y-first_y*second_x;
}

static std::vector<Point> real_points(const std::vector<IntegerPoint>& points) {
    std::vector<Point> result;
    for (const auto& point : points) result.emplace_back(Real(point.x), Real(point.y));
    return result;
}

// Independent O(N^3) exact-integer oracle, including every collinear point.
static std::vector<Record> brute_order(const std::vector<IntegerPoint>& points) {
    const std::size_t count = points.size();
    std::vector<Record> result;
    const Real full_turn = 2*std::acos(Real(-1));
    for (std::size_t pivot = 0; pivot < count; ++pivot) {
        std::vector<std::size_t> targets;
        for (std::size_t target = 0; target < count; ++target)
            if (target != pivot) targets.push_back(target);
        auto angle = [&](std::size_t target) {
            Real value = std::atan2(Real(points[target].y)-points[pivot].y,
                                    Real(points[target].x)-points[pivot].x);
            return value < 0 ? value+full_turn : value;
        };
        std::sort(targets.begin(), targets.end(), [&](std::size_t first, std::size_t second) {
            const __int128 direction_dot =
                (__int128(points[first].x)-points[pivot].x)*(__int128(points[second].x)-points[pivot].x)+
                (__int128(points[first].y)-points[pivot].y)*(__int128(points[second].y)-points[pivot].y);
            if (cross(points[pivot], points[first], points[second]) == 0 && direction_dot > 0)
                return first < second;
            const Real first_angle = angle(first), second_angle = angle(second);
            // Extremely close rational directions may round to the same atan2.
            if (first_angle == second_angle)
                return cross(points[pivot], points[first], points[second]) > 0;
            return first_angle < second_angle;
        });
        for (std::size_t target : targets) {
            std::size_t left = 0;
            for (std::size_t other = 0; other < count; ++other)
                if (cross(points[pivot], points[target], points[other]) > 0) ++left;
            result.push_back({pivot, target, left});
        }
    }
    return result;
}

template<class PointType>
static std::vector<Record> enumerate(const std::vector<PointType>& points, bool sorted) {
    std::vector<Record> records;
    auto callback = [&](std::size_t from, std::size_t to, std::size_t left) {
        assert(from < points.size() && to < points.size() && from != to);
        assert(left <= points.size()-2);
        records.push_back({from, to, left});
    };
    if (sorted) for_each_directed_line_by_left_count(points, callback);
    else for_each_directed_line(points, callback);
    return records;
}

template<class PointType>
static std::vector<Record> enumerate_low_memory(const std::vector<PointType>& points) {
    std::vector<Record> records;
    for_each_directed_line_low_memory(points, [&](std::size_t from, std::size_t to, std::size_t left) {
        records.push_back({from, to, left});
    });
    return records;
}

static void verify(const std::vector<IntegerPoint>& integer_points) {
    const auto points = real_points(integer_points);
    const std::size_t count = points.size();
    const auto expected = brute_order(integer_points);
    const auto ordinary = enumerate(points, false);
    if (ordinary != expected) {
        std::cerr << "Directed-line exact oracle/order mismatch for " << count << " points\n";
        std::abort();
    }
    assert(ordinary.size() == (count < 2 ? 0 : count*(count-1)));
    assert(enumerate_low_memory(points) == expected);
    assert(enumerate_low_memory(integer_points) == expected);
    std::vector<unsigned char> seen(count*count);
    std::vector<std::size_t> left_counts(count*count);
    for (const auto& record : ordinary) {
        assert(!seen[record.from*count+record.to]);
        seen[record.from*count+record.to] = 1;
        left_counts[record.from*count+record.to] = record.left;
    }
    for (std::size_t first = 0; first < count; ++first) {
        for (std::size_t second = 0; second < first; ++second) {
            std::size_t collinear = 0;
            for (std::size_t other = 0; other < count; ++other)
                if (cross(integer_points[first], integer_points[second], integer_points[other]) == 0)
                    ++collinear;
            assert(left_counts[first*count+second]+left_counts[second*count+first] == count-collinear);
        }
    }
    const auto sorted = enumerate(points, true);
    auto expected_sorted = expected;
    std::stable_sort(expected_sorted.begin(), expected_sorted.end(),
                     [](const Record& first, const Record& second) { return first.left < second.left; });
    assert(sorted == expected_sorted);
    assert(enumerate(integer_points, false) == expected);
    assert(enumerate(integer_points, true) == expected_sorted);
}

static void verify_fractional(const std::vector<IntegerPoint>& integer_points,
                               Real scale = 0.25L, Point translation = {0.125L, -0.375L}) {
    auto points = real_points(integer_points);
    for (auto& point : points) point = point*scale+translation;
    auto expected = brute_order(integer_points);
    assert(enumerate(points, false) == expected);
    assert(enumerate_low_memory(points) == expected);
    std::stable_sort(expected.begin(), expected.end(),
                     [](const Record& first, const Record& second) { return first.left < second.left; });
    assert(enumerate(points, true) == expected);
}

struct MoveOnlyCallback {
    std::vector<Record>* output;
    std::unique_ptr<int> ownership = std::make_unique<int>(42);
    explicit MoveOnlyCallback(std::vector<Record>& records) : output(&records) {}
    MoveOnlyCallback(const MoveOnlyCallback&) = delete;
    MoveOnlyCallback& operator=(const MoveOnlyCallback&) = delete;
    MoveOnlyCallback(MoveOnlyCallback&&) = default;
    MoveOnlyCallback& operator=(MoveOnlyCallback&&) = default;
    void operator()(std::size_t from, std::size_t to, std::size_t left) {
        assert(ownership && *ownership == 42);
        output->push_back({from, to, left});
    }
};

static void invalid_input(const std::vector<Point>& points) {
    for (int sorted = 0; sorted < 2; ++sorted) {
        bool rejected = false;
        auto callback = [](std::size_t, std::size_t, std::size_t) {};
        try {
            if (sorted) for_each_directed_line_by_left_count(points, callback);
            else for_each_directed_line(points, callback);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        assert(rejected);
    }
}

int main() {
    verify({});
    verify({{4, -2}});
    verify({{0, 0}, {5, 0}});
    verify({{0, 0}, {2, 0}, {0, 3}});
    verify({{0, 0}, {2, 0}, {2, 2}, {0, 2}});
    // Same direction with deliberately shuffled indices; opposite directions and zero angles.
    verify({{0, 0}, {5, 0}, {1, 0}, {-2, 0}, {0, 3}, {0, -1}, {-5, 0}, {3, 0}, {0, 1}});
    verify({{0, 0}, {2, 2}, {-2, -2}, {1, 1}, {3, 3}, {-1, -1}, {1, -1}, {-1, 1}});
    verify({{-1000000000, -1000000000}, {1000000000, -1000000000},
            {1000000000, 1000000000}, {-1000000000, 1000000000}, {0, 0}});
    constexpr long long nearly_parallel = 1LL << 40;
    const std::vector<IntegerPoint> shallow{{0, 0}, {nearly_parallel, nearly_parallel-1},
                                           {nearly_parallel+1, nearly_parallel}};
    verify(shallow);
    verify_fractional(shallow, 1, {0.125L, -0.375L});
    verify_fractional({{0, 0}, {3, 0}, {1, 1}, {2, -1}, {-1, 2}},
                       std::ldexp(Real(1), -400), {0, 0});
    verify_fractional({{0, 0}, {3, 0}, {1, 1}, {2, -1}, {-1, 2}},
                       0.25L, {1e12L+0.125L, -1e12L-0.375L});
    for (int side = 1; side <= 9; ++side) {
        std::vector<IntegerPoint> grid;
        for (int x = 0; x < side; ++x)
            for (int y = 0; y < side; ++y) grid.push_back({x-4, y-4});
        verify(grid);
    }
    std::vector<IntegerPoint> collinear;
    for (int index = -60; index <= 60; ++index) collinear.push_back({index, 3*index-7});
    verify(collinear);
    std::vector<IntegerPoint> vertical, horizontal;
    for (int index = -60; index <= 60; ++index) {
        vertical.push_back({5, index});
        horizontal.push_back({index, -3});
    }
    verify(vertical);
    verify(horizontal);
    verify_fractional(vertical);
    verify_fractional(collinear);

    std::mt19937_64 random(24091746);
    for (int iteration = 0; iteration < 1000; ++iteration) {
        const int count = int(random()%36);
        std::set<std::pair<std::int64_t, std::int64_t>> used;
        std::vector<IntegerPoint> points;
        while (int(points.size()) < count) {
            const std::int64_t limit = iteration%2 ? 20 : 1000000000;
            const std::int64_t x = std::int64_t(random()%(2*limit+1))-limit;
            const std::int64_t y = std::int64_t(random()%(2*limit+1))-limit;
            if (used.emplace(x, y).second) points.push_back({x, y});
        }
        verify(points);
        if (iteration%100 == 0) {
            verify_fractional(points);
            std::shuffle(points.begin(), points.end(), random);
            verify(points);
        }
    }

    const long long signed_min = std::numeric_limits<long long>::min();
    const long long signed_max = std::numeric_limits<long long>::max();
    const std::vector<IntegerPoint> signed_square{{signed_min, signed_min}, {signed_max, signed_min},
                                                  {signed_max, signed_max}, {signed_min, signed_max}};
    const std::vector<IntegerPoint> unit_square{{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    for (int sorted = 0; sorted < 2; ++sorted)
        assert(enumerate(signed_square, sorted) == enumerate(unit_square, sorted));
    const std::vector<IntegerPoint> signed_line{{signed_min, 0}, {signed_max, 0}, {0, 0}, {signed_max-1, 0}};
    const std::vector<IntegerPoint> small_line{{-10, 0}, {10, 0}, {0, 0}, {9, 0}};
    for (int sorted = 0; sorted < 2; ++sorted)
        assert(enumerate(signed_line, sorted) == enumerate(small_line, sorted));
    struct UnsignedPoint { unsigned long long x, y; };
    const auto unsigned_max = std::numeric_limits<unsigned long long>::max();
    const std::vector<UnsignedPoint> unsigned_square{{0, 0}, {unsigned_max, 0},
                                                     {unsigned_max, unsigned_max}, {0, unsigned_max}};
    const std::vector<UnsignedPoint> unsigned_small_square{{unsigned_max-1, unsigned_max-1},
        {unsigned_max, unsigned_max-1}, {unsigned_max, unsigned_max}, {unsigned_max-1, unsigned_max}};
    for (int sorted = 0; sorted < 2; ++sorted) {
        assert(enumerate(unsigned_square, sorted) == enumerate(unit_square, sorted));
        assert(enumerate(unsigned_small_square, sorted) == enumerate(unit_square, sorted));
    }

    const std::vector<IntegerPoint> small{{3, 4}, {-2, 1}, {8, -3}, {0, 0}, {3, 0}};
    const auto small_real = real_points(small);
    std::vector<Record> moved;
    for_each_directed_line(small_real, MoveOnlyCallback(moved));
    assert(moved == brute_order(small));
    moved.clear();
    for_each_directed_line_by_left_count(small_real, MoveOnlyCallback(moved));
    auto sorted_small = brute_order(small);
    std::stable_sort(sorted_small.begin(), sorted_small.end(),
                     [](const Record& first, const Record& second) { return first.left < second.left; });
    assert(moved == sorted_small);
    for (int sorted = 0; sorted < 2; ++sorted) {
        auto mutable_points = small;
        std::vector<Record> captured;
        auto mutate = [&](std::size_t from, std::size_t to, std::size_t left) {
            captured.push_back({from, to, left});
            mutable_points.assign(1, IntegerPoint{0, 0});
        };
        if (sorted) for_each_directed_line_by_left_count(mutable_points, mutate);
        else for_each_directed_line(mutable_points, mutate);
        assert(captured == (sorted ? sorted_small : brute_order(small)));
    }
    for (int sorted = 0; sorted < 2; ++sorted) {
        auto mutable_points = small_real;
        for (auto& point : mutable_points) point = point/4+Point{0.125L, -0.375L};
        std::vector<Record> captured;
        auto mutate = [&](std::size_t from, std::size_t to, std::size_t left) {
            captured.push_back({from, to, left});
            mutable_points.clear();
        };
        if (sorted) for_each_directed_line_by_left_count(mutable_points, mutate);
        else for_each_directed_line(mutable_points, mutate);
        assert(captured == (sorted ? sorted_small : brute_order(small)));
    }
    struct CallbackSignal {};
    for (int sorted = 0; sorted < 2; ++sorted) {
        std::size_t called = 0;
        bool propagated = false;
        auto callback = [&](std::size_t, std::size_t, std::size_t) {
            if (++called == 5) throw CallbackSignal{};
        };
        try {
            if (sorted) for_each_directed_line_by_left_count(small_real, callback);
            else for_each_directed_line(small_real, callback);
        } catch (const CallbackSignal&) {
            propagated = true;
        }
        assert(propagated && called == 5);
    }
    invalid_input({{0, 0}, {1, 2}, {0, 0}});
    invalid_input({{0.0L, 0.0L}, {-0.0L, 0.0L}});
    invalid_input({{std::numeric_limits<Real>::quiet_NaN(), 0}});
    invalid_input({{0, std::numeric_limits<Real>::infinity()}, {1, 2}});
    invalid_input({{0, 0}, {-std::numeric_limits<Real>::infinity(), 2}});
    const int original_rounding = std::fegetround();
    if (original_rounding != -1 && std::fesetround(FE_DOWNWARD) == 0) {
        bool rejected = false;
        try {
            const std::vector<Point> fractional{{0.125L, 0.375L}, {1.25L, 0.5L}, {0.25L, 2.5L}};
            invalid_input(fractional);
            rejected = true;
            // Native integer coordinates do not need floating-point predicates.
            assert(enumerate(small, false) == brute_order(small));
        } catch (...) {
            std::fesetround(original_rounding);
            throw;
        }
        std::fesetround(original_rounding);
        assert(rejected);
    }
    for (int sorted = 0; sorted < 2; ++sorted) {
        const std::vector<Point> excessive_spread{{0.125L, 0.375L}, {1.25L, 0.5L},
                                                 {std::numeric_limits<Real>::min(), 2.5L}};
        bool rejected = false;
        try { (void)enumerate(excessive_spread, sorted); }
        catch (const std::overflow_error&) { rejected = true; }
        assert(rejected);
    }

    // On y=x^2, the cross sign has a closed form. Stream a larger case without O(N^3).
    constexpr std::size_t count = 512;
    std::vector<Point> parabola;
    for (std::size_t index = 0; index < count; ++index)
        parabola.emplace_back(Real(index), Real(index)*index);
    for (int sorted = 0; sorted < 3; ++sorted) {
        std::vector<unsigned char> seen(count*count);
        std::size_t calls = 0, previous_left = 0, previous_order = 0;
        auto callback = [&](std::size_t from, std::size_t to, std::size_t left) {
            assert(from < count && to < count && from != to);
            assert(!seen[from*count+to]);
            seen[from*count+to] = 1;
            const std::size_t expected = from < to ? from+(count-1-to) : from-to-1;
            assert(left == expected);
            const std::size_t angular_rank = to > from ? to-from-1 : count-1-from+to;
            const std::size_t ordinary_order = from*(count-1)+angular_rank;
            if (sorted != 1) assert(ordinary_order == calls);
            else if (calls) assert(left > previous_left ||
                                    (left == previous_left && ordinary_order > previous_order));
            previous_left = left;
            previous_order = ordinary_order;
            ++calls;
        };
        if (sorted == 1) for_each_directed_line_by_left_count(parabola, callback);
        else if (sorted == 2) for_each_directed_line_low_memory(parabola, callback);
        else for_each_directed_line(parabola, callback);
        assert(calls == count*(count-1));
    }
    std::cout << "directed lines: 1000 exact-integer brute cases, grids/collinear/order/stability, "
                 "quadratic/low-memory agreement, move-only callbacks and 784896 parabola callbacks passed\n";
}
