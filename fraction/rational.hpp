#pragma once
#include "../geometry/scalar.hpp"
#include <boost/multiprecision/cpp_int.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#if defined(__SIZEOF_FLOAT128__) && __has_include(<quadmath.h>)
#include <boost/multiprecision/float128.hpp>
#endif

namespace cp_arithmetic {
// Arbitrary-precision integer numerator and denominator, without float conversion.
using Rational = boost::multiprecision::number<
    boost::multiprecision::cpp_rational_backend, boost::multiprecision::et_off>;
} // namespace cp_arithmetic

namespace cp_geometry {
// Use a wide exponent range before rounding to the requested floating type.
// Converting numerator/denominator separately could turn a finite ratio into inf/inf.
template<class To> struct ScalarCast<To,cp_arithmetic::Rational> {
    static To cast(const cp_arithmetic::Rational& value) {
        if constexpr (!is_floating_v<To>) return static_cast<To>(value);
        else {
            using Binary=boost::multiprecision::number<boost::multiprecision::cpp_bin_float<
                ScalarTraits<To>::digits+16,boost::multiprecision::digit_base_2>>;
            const Binary wide(value);
#if defined(__SIZEOF_FLOAT128__) && __has_include(<quadmath.h>)
            if constexpr (std::is_same_v<To,Float128>)
                return boost::multiprecision::float128(wide).backend().value();
            else
#endif
                return wide.template convert_to<To>();
        }
    }
};
} // namespace cp_geometry
