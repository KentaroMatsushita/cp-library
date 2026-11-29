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
    else return true;
}
template<class T> T scalar_sqrt(T x) { return std::sqrt(x); }
template<class T> T scalar_hypot(T x,T y) { return std::hypot(x,y); }
template<class T> T scalar_acos(T x) { return std::acos(x); }
template<class T> T scalar_atan2(T y,T x) { return std::atan2(y,x); }
template<class T> T scalar_sin(T x) { return std::sin(x); }
template<class T> T scalar_cos(T x) { return std::cos(x); }
template<class T> T scalar_fmin(T x,T y) { return std::fmin(x,y); }
template<class T> T scalar_fmax(T x,T y) { return std::fmax(x,y); }
template<class T> T scalar_frexp(T x,int* exponent) { return std::frexp(x,exponent); }
template<class T> T scalar_ldexp(T x,int exponent) { return std::ldexp(x,exponent); }
template<class T> T scalar_trunc(T x) { return std::trunc(x); }
template<class T> T scalar_nextafter(T x,T y) { return std::nextafter(x,y); }
template<class T> T scalar_fma(T x,T y,T z) {
    if constexpr (std::is_floating_point_v<T>) return std::fma(x,y,z);
    else return x*y+z;
}

// GCC binary128 math; link programs that instantiate it with -lquadmath.
#if defined(__SIZEOF_FLOAT128__) && __has_include(<quadmath.h>)
using Float128 = __float128;
template<> inline constexpr bool is_floating_v<Float128> = true;
template<> struct ScalarTraits<Float128> {
    static constexpr int radix=2, digits=113, min_exponent=-16381, max_exponent=16384;
    static Float128 epsilon() { return ldexpq(1,-112); }
    static Float128 infinity() { return __builtin_huge_valq(); }
    static Float128 quiet_NaN() { return nanq(""); }
    static Float128 max() { return ldexpq(2-ldexpq(1,-112),16383); }
    static Float128 min() { return ldexpq(1,-16382); }
    static Float128 denorm_min() { return ldexpq(1,-16494); }
    static Float128 tolerance() { return Float128(1e-30L); }
};
inline bool is_finite(Float128 x) { return finiteq(x); }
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
