#pragma once
#include <cmath>
#include <limits>
#include <type_traits>
#if defined(__SIZEOF_FLOAT128__) && __has_include(<quadmath.h>)
#include <quadmath.h>
#endif

namespace cp_geometry {
using Real = long double;
inline constexpr Real eps = 1e-12L;
template<class T> inline constexpr bool is_floating_v = std::is_floating_point_v<T>;
#if defined(__SIZEOF_FLOAT128__)
using Float128 = __float128;
template<> inline constexpr bool is_floating_v<Float128> = true;
#endif

namespace scalar_detail {
#if defined(__SIZEOF_FLOAT128__)
inline bool binary128_is_finite(Float128 value) {
    // Inspect IEEE binary128 directly; -ffast-math may fold isfinite to true.
    unsigned __int128 bits;
    __builtin_memcpy(&bits,&value,sizeof(bits));
    return ((bits>>112)&0x7fff)!=0x7fff;
}
#endif
template<class T> T standard_math_input(T value) {
#if defined(__SIZEOF_FLOAT128__) && !defined(QUADMATH_H)
    static_assert(!std::is_same_v<T,Float128>,
        "Include <quadmath.h> before this code to use __float128 math; link with -lquadmath");
#endif
    return value;
}
} // namespace scalar_detail
template<class T> struct ScalarTraits : std::numeric_limits<T> {
    static T tolerance() {
        if constexpr (std::is_floating_point_v<T>) return T(eps);
        else return T(0);
    }
};
template<class T> T tolerance() { return ScalarTraits<T>::tolerance(); }
template<class T> constexpr void require_field() {
    static_assert(!std::numeric_limits<T>::is_integer, "Use Rational for exact division of integer coordinates");
}
template<class T> int sign(const T& value) {
    return (value > tolerance<T>()) - (value < -tolerance<T>());
}
template<class T> T scalar_abs(const T& value) { return value < 0 ? -value : value; }
template<class T> bool is_finite(const T& value) {
    if constexpr (std::is_floating_point_v<T>) return std::isfinite(value);
#if defined(__SIZEOF_FLOAT128__)
    else if constexpr (std::is_same_v<T,Float128>) return scalar_detail::binary128_is_finite(value);
#endif
    else return true;
}
template<class T> T scalar_sqrt(T x) { return std::sqrt(scalar_detail::standard_math_input(x)); }
template<class T> T scalar_hypot(T x,T y) { return std::hypot(scalar_detail::standard_math_input(x),y); }
template<class T> T scalar_acos(T x) { return std::acos(scalar_detail::standard_math_input(x)); }
template<class T> T scalar_atan2(T y,T x) { return std::atan2(scalar_detail::standard_math_input(y),x); }
template<class T> T scalar_sin(T x) { return std::sin(scalar_detail::standard_math_input(x)); }
template<class T> T scalar_cos(T x) { return std::cos(scalar_detail::standard_math_input(x)); }
template<class T> T scalar_fmin(T x,T y) { return std::fmin(scalar_detail::standard_math_input(x),y); }
template<class T> T scalar_fmax(T x,T y) { return std::fmax(scalar_detail::standard_math_input(x),y); }
template<class T> T scalar_frexp(T x,int* exponent) { return std::frexp(scalar_detail::standard_math_input(x),exponent); }
template<class T> T scalar_ldexp(T x,int exponent) { return std::ldexp(scalar_detail::standard_math_input(x),exponent); }
template<class T> T scalar_trunc(T x) { return std::trunc(scalar_detail::standard_math_input(x)); }
template<class T> T scalar_nextafter(T x,T y) { return std::nextafter(scalar_detail::standard_math_input(x),y); }
template<class T> T scalar_fma(T x,T y,T z) {
    if constexpr (is_floating_v<T>) return std::fma(scalar_detail::standard_math_input(x),y,z);
    else return x*y+z;
}

// These exact binary128 constants need neither declarations nor libquadmath.
#if defined(__SIZEOF_FLOAT128__)
namespace scalar_detail {
constexpr Float128 power_of_two(int exponent) {
    Float128 result=1, factor=exponent<0?Float128(0.5):Float128(2);
    unsigned remaining=exponent<0?unsigned(-exponent):unsigned(exponent);
    while (remaining) {
        if (remaining&1) result*=factor;
        remaining>>=1;
        if (remaining) factor*=factor;
    }
    return result;
}
} // namespace scalar_detail
template<> struct ScalarTraits<Float128> {
    static constexpr int radix=2, digits=113, min_exponent=-16381, max_exponent=16384;
    static constexpr Float128 epsilon() { return Float128(0x1p-112L); }
    static constexpr Float128 infinity() { return __builtin_huge_valq(); }
    static constexpr Float128 quiet_NaN() { return __builtin_nanq(""); }
    static constexpr Float128 max() { return (2-epsilon())*scalar_detail::power_of_two(16383); }
    static constexpr Float128 min() { return scalar_detail::power_of_two(-16382); }
    static constexpr Float128 denorm_min() { return scalar_detail::power_of_two(-16494); }
    static constexpr Float128 tolerance() { return Float128(1e-30L); }
};
inline bool is_finite(Float128 x) { return scalar_detail::binary128_is_finite(x); }
#endif

// A header's presence on disk does not mean an include-free paste loaded it.
// Bind quadmath only after its real declarations have been included.
// Programs using these overloads link with -lquadmath.
#if defined(__SIZEOF_FLOAT128__) && defined(QUADMATH_H)
inline Float128 scalar_sqrt(Float128 x) { return sqrtq(x); }
inline Float128 scalar_hypot(Float128 x,Float128 y) { return hypotq(x,y); }
inline Float128 scalar_acos(Float128 x) { return acosq(x); }
inline Float128 scalar_atan2(Float128 y,Float128 x) { return atan2q(y,x); }
inline Float128 scalar_sin(Float128 x) { return sinq(x); }
inline Float128 scalar_cos(Float128 x) { return cosq(x); }
inline Float128 scalar_fmin(Float128 x,Float128 y) { return fminq(x,y); }
inline Float128 scalar_fmax(Float128 x,Float128 y) { return fmaxq(x,y); }
inline Float128 scalar_frexp(Float128 x,int* exponent) { return frexpq(x,exponent); }
inline Float128 scalar_ldexp(Float128 x,int exponent) { return ldexpq(x,exponent); }
inline Float128 scalar_trunc(Float128 x) { return truncq(x); }
inline Float128 scalar_nextafter(Float128 x,Float128 y) { return nextafterq(x,y); }
inline Float128 scalar_fma(Float128 x,Float128 y,Float128 z) { return fmaq(x,y,z); }
#endif
template<class T> using floating_t = std::conditional_t<is_floating_v<T>,T,Real>;
template<class To,class From> struct ScalarCast {
    static To cast(const From& value) { return static_cast<To>(value); }
};
template<class To,class From> To scalar_cast(const From& value) { return ScalarCast<To,From>::cast(value); }
} // namespace cp_geometry
