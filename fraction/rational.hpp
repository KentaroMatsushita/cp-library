#pragma once
#include "rational_base.hpp"
#include "../geometry/float/base.hpp"
#include <boost/multiprecision/cpp_int.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#if defined(__SIZEOF_FLOAT128__) && defined(QUADMATH_H)
#include <boost/multiprecision/float128.hpp>
#endif

namespace cp_arithmetic {
// Only the integer storage comes from Boost. All rational arithmetic is shared
// with the Boost-free Rational64/Rational128 implementation in rational_base.hpp.
using Rational=RationalT<boost::multiprecision::cpp_int>;

namespace rational_detail {
template<class Floating> struct FloatingCast<Floating,boost::multiprecision::cpp_int> {
    static Floating cast(const boost::multiprecision::cpp_int& numerator,
                         const boost::multiprecision::cpp_int& denominator) {
        // A wide exponent prevents inf/inf for large but comparable integers.
        using Binary=boost::multiprecision::number<boost::multiprecision::cpp_bin_float<
            cp_geometry::ScalarTraits<Floating>::digits+16,boost::multiprecision::digit_base_2>>;
        const Binary quotient=Binary(numerator)/Binary(denominator);
#if defined(__SIZEOF_FLOAT128__)
        if constexpr (std::is_same_v<Floating,cp_geometry::Float128>) {
#if defined(QUADMATH_H) && defined(BOOST_MP_FLOAT128_HPP)
            return boost::multiprecision::float128(quotient).backend().value();
#else
            static_assert(!std::is_same_v<Floating,cp_geometry::Float128>,
                "Include <quadmath.h> and <boost/multiprecision/float128.hpp> before this code to convert to __float128");
#endif
        } else
#endif
            return quotient.template convert_to<Floating>();
    }
};
} // namespace rational_detail
} // namespace cp_arithmetic
