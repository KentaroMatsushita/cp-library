#include "geometry/float/base.hpp"
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <type_traits>

// Deliberately calls no libquadmath function: this test must also link without
// -lquadmath, including when its local dependency is pasted without includes.
int main() {
    using namespace cp_geometry;
    static_assert(is_floating_v<Real> && !is_floating_v<long long>);
    assert(scalar_sqrt(Real(4)) == 2);
    assert(scalar_hypot(Real(3), Real(4)) == 5);
    assert(scalar_fma(Real(2), Real(3), Real(4)) == 10);
    assert(scalar_fmin(Real(3), Real(4)) == 3);
    assert(scalar_fmax(Real(3), Real(4)) == 4);
    assert(scalar_nextafter(Real(1), Real(2)) > 1);
    assert(sign(Real(0)) == 0 && sign(Real(2)) == 1 && sign(Real(-2)) == -1);
    assert(!is_finite((std::numeric_limits<Real>::infinity)()));
    assert(is_finite(Real(1)));
#if defined(__SIZEOF_FLOAT128__)
    using F = Float128;
    using Traits = ScalarTraits<F>;
    static_assert(is_floating_v<F> && std::is_same_v<floating_t<F>, F>);
    static_assert(Traits::digits == 113 && Traits::radix == 2);
    constexpr F epsilon = Traits::epsilon();
    static_assert(epsilon > 0 && 1 + epsilon != 1 && 1 + epsilon / 2 == 1);
    constexpr F smallest_normal = Traits::min();
    constexpr F smallest_subnormal = Traits::denorm_min();
    constexpr F largest = Traits::max();
    F independent = 1;
    for (int i = 0; i < 16382; ++i) independent /= 2;
    assert(smallest_normal == independent);
    for (int i = 0; i < 112; ++i) independent /= 2;
    assert(smallest_subnormal == independent && smallest_subnormal > 0);
    assert(smallest_subnormal / 2 == 0);
    assert(largest * smallest_normal == 4 - 2 * epsilon);
    assert(is_finite(largest) && is_finite(smallest_subnormal));
    assert(!is_finite(Traits::infinity()) && !is_finite(Traits::quiet_NaN()));
    assert(!is_finite<F>(Traits::infinity()) && is_finite<F>(largest));
    assert(Traits::quiet_NaN() != Traits::quiet_NaN());
    assert(tolerance<F>() > 0 && tolerance<F>() < epsilon * F(100000));
#endif
    std::cout << "scalar: ordinary math and binary128 constants need no quadmath link\n";
}
