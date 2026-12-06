#pragma once
#include <algorithm>
#include <cstdint>
#include <ios>
#include <istream>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace cp_arithmetic {
namespace rational_detail {
template<class Integer> struct UnsignedInteger { using Type=std::make_unsigned_t<Integer>; };
#if defined(__SIZEOF_INT128__)
template<> struct UnsignedInteger<__int128> { using Type=unsigned __int128; };
#endif
template<class Integer,bool Bounded=std::numeric_limits<Integer>::is_bounded>
struct MagnitudeType { using Type=Integer; };
template<class Integer> struct MagnitudeType<Integer,true> { using Type=typename UnsignedInteger<Integer>::Type; };
template<class T> inline constexpr bool integer_v=std::numeric_limits<std::decay_t<T>>::is_integer;
template<class T> inline constexpr bool floating_v=std::is_floating_point_v<T>;
#if defined(__SIZEOF_FLOAT128__)
template<> inline constexpr bool floating_v<__float128> = true;
#endif

template<class Floating,class Integer> struct FloatingCast {
    static Floating cast(const Integer& numerator,const Integer& denominator) {
        return static_cast<Floating>(numerator)/static_cast<Floating>(denominator);
    }
};
template<class Integer> Integer add(const Integer& a,const Integer& b) {
    Integer result;
    if constexpr (std::numeric_limits<Integer>::is_bounded) {
        if (__builtin_add_overflow(a,b,&result)) throw std::overflow_error("rational integer addition overflow");
    } else result=a+b;
    return result;
}
template<class Integer> Integer subtract(const Integer& a,const Integer& b) {
    Integer result;
    if constexpr (std::numeric_limits<Integer>::is_bounded) {
        if (__builtin_sub_overflow(a,b,&result)) throw std::overflow_error("rational integer subtraction overflow");
    } else result=a-b;
    return result;
}
template<class Integer> Integer multiply(const Integer& a,const Integer& b) {
    Integer result;
    if constexpr (std::numeric_limits<Integer>::is_bounded) {
        if (__builtin_mul_overflow(a,b,&result)) throw std::overflow_error("rational integer multiplication overflow");
    } else result=a*b;
    return result;
}
template<class Integer> Integer gcd(Integer a,Integer b) {
    while (b!=0) { Integer remainder=a%b; a=std::move(b); b=std::move(remainder); }
    return a;
}
} // namespace rational_detail

// An ordered field over a signed integer backend. Values are always reduced,
// denominators positive, and zero is 0/1. Fixed backends check every intermediate
// operation: an overflow may throw even when further cancellation would fit.
template<class Integer> struct RationalT {
private:
    static_assert(std::numeric_limits<Integer>::is_integer && std::numeric_limits<Integer>::is_signed,
                  "RationalT needs a signed integer backend");
    using Magnitude=typename rational_detail::MagnitudeType<Integer>::Type;
    Integer numerator_=0, denominator_=1;

    static Magnitude magnitude(const Integer& value) {
        if constexpr (std::numeric_limits<Integer>::is_bounded) {
            const Magnitude converted=static_cast<Magnitude>(value);
            return value<0?Magnitude(0)-converted:converted;
        } else return value<0?Integer(-value):value;
    }
    static Integer signed_magnitude(const Magnitude& value,bool negative) {
        if constexpr (std::numeric_limits<Integer>::is_bounded) {
            const Magnitude maximum=static_cast<Magnitude>((std::numeric_limits<Integer>::max)());
            if (value>maximum+Magnitude(negative)) throw std::overflow_error("rational integer is out of range");
            if (negative && value==maximum+1) return (std::numeric_limits<Integer>::lowest)();
        }
        const Integer converted=static_cast<Integer>(value);
        return negative?Integer(-converted):converted;
    }
    template<class Value> static Integer checked_integer(const Value& value) {
        if constexpr (std::numeric_limits<Integer>::is_bounded &&
            (!std::numeric_limits<Value>::is_bounded ||
             std::numeric_limits<Value>::digits>std::numeric_limits<Integer>::digits)) {
            if constexpr (std::numeric_limits<Value>::is_signed)
                if (value<static_cast<Value>((std::numeric_limits<Integer>::lowest)()))
                    throw std::overflow_error("rational integer is out of range");
            if (value>static_cast<Value>((std::numeric_limits<Integer>::max)()))
                throw std::overflow_error("rational integer is out of range");
        }
        return static_cast<Integer>(value);
    }
    static RationalT canonical(Integer numerator,Integer denominator) {
        RationalT result;
        result.numerator_=std::move(numerator);
        result.denominator_=std::move(denominator);
        return result;
    }
    static RationalT from_magnitudes(Magnitude numerator,Magnitude denominator,bool negative) {
        return canonical(signed_magnitude(numerator,negative),signed_magnitude(denominator,false));
    }
    void normalize() {
        if (denominator_==0) throw std::domain_error("rational denominator is zero");
        if (numerator_==0) { denominator_=1; return; }
        const bool negative=(numerator_<0)!=(denominator_<0);
        Magnitude numerator=magnitude(numerator_), denominator=magnitude(denominator_);
        const Magnitude common=rational_detail::gcd(numerator,denominator);
        numerator/=common;
        denominator/=common;
        numerator_=signed_magnitude(numerator,negative);
        denominator_=signed_magnitude(denominator,false);
    }
    static Integer parse_integer(std::string_view text) {
        if (text.empty()) throw std::invalid_argument("empty rational integer");
        const bool negative=text.front()=='-';
        if (text.front()=='-' || text.front()=='+') text.remove_prefix(1);
        if (text.empty()) throw std::invalid_argument("rational integer has no digits");
        Magnitude value=0;
        for (char digit:text) {
            if (digit<'0' || digit>'9') throw std::invalid_argument("invalid rational digit");
            value=rational_detail::add(rational_detail::multiply(value,Magnitude(10)),Magnitude(digit-'0'));
        }
        return signed_magnitude(value,negative);
    }
    static std::string integer_string(const Integer& value) {
        Magnitude remaining=magnitude(value);
        std::string result;
        do {
            result.push_back(char('0'+static_cast<unsigned>(remaining%10)));
            remaining/=10;
        } while (remaining!=0);
        if (value<0) result.push_back('-');
        std::reverse(result.begin(),result.end());
        return result;
    }
    static RationalT sum(const RationalT& a,const RationalT& b,bool subtract) {
        const Integer common=rational_detail::gcd(a.denominator_,b.denominator_);
        const Integer first_scale=b.denominator_/common, second_scale=a.denominator_/common;
        const Integer first=rational_detail::multiply(a.numerator_,first_scale);
        const Integer second=rational_detail::multiply(b.numerator_,second_scale);
        Integer numerator=subtract?rational_detail::subtract(first,second):rational_detail::add(first,second);
        if (numerator==0) return {};
        const Integer reduce=static_cast<Integer>(rational_detail::gcd(magnitude(numerator),Magnitude(common)));
        numerator/=reduce;
        return canonical(std::move(numerator),rational_detail::multiply(second_scale,Integer(b.denominator_/reduce)));
    }
    static int compare_positive(Magnitude an,Magnitude ad,Magnitude bn,Magnitude bd) {
        bool reverse=false;
        while (true) {
            const Magnitude aq=an/ad, bq=bn/bd;
            if (aq!=bq) { const int order=aq<bq?-1:1; return reverse?-order:order; }
            Magnitude ar=an%ad, br=bn%bd;
            if (ar==0 || br==0) {
                const int order=(ar!=0)-(br!=0);
                return reverse?-order:order;
            }
            an=std::move(ad); ad=std::move(ar);
            bn=std::move(bd); bd=std::move(br);
            reverse=!reverse;
        }
    }
    static int compare(const RationalT& a,const RationalT& b) {
        const bool anegative=a.numerator_<0, bnegative=b.numerator_<0;
        if (anegative!=bnegative) return anegative?-1:1;
        const int order=compare_positive(magnitude(a.numerator_),Magnitude(a.denominator_),
                                        magnitude(b.numerator_),Magnitude(b.denominator_));
        return anegative?-order:order;
    }
public:
    using IntegerType=Integer;
    RationalT()=default;
    RationalT(Integer numerator):numerator_(std::move(numerator)) {}
    RationalT(Integer numerator,Integer denominator)
        :numerator_(std::move(numerator)),denominator_(std::move(denominator)) { normalize(); }
    template<class Value,std::enable_if_t<rational_detail::integer_v<Value>,int> =0>
    RationalT(const Value& value):numerator_(checked_integer(value)) {}
    template<class Value,std::enable_if_t<rational_detail::floating_v<std::decay_t<Value>>,int> =0>
    RationalT(const Value&)=delete;
    template<class Numerator,class Denominator,std::enable_if_t<
        rational_detail::integer_v<Numerator> && rational_detail::integer_v<Denominator>,int> =0>
    RationalT(const Numerator& numerator,const Denominator& denominator)
        :RationalT(checked_integer(numerator),checked_integer(denominator)) {}
    template<class Numerator,class Denominator,std::enable_if_t<
        rational_detail::floating_v<std::decay_t<Numerator>> ||
        rational_detail::floating_v<std::decay_t<Denominator>>,int> =0>
    RationalT(const Numerator&,const Denominator&)=delete;
    explicit RationalT(std::string_view text) {
        const auto slash=text.find('/');
        numerator_=parse_integer(text.substr(0,slash));
        if (slash!=std::string_view::npos) denominator_=parse_integer(text.substr(slash+1));
        normalize();
    }
    const Integer& numerator() const noexcept { return numerator_; }
    const Integer& denominator() const noexcept { return denominator_; }
    template<class Floating,std::enable_if_t<rational_detail::floating_v<Floating>,int> =0>
    explicit operator Floating() const {
        return rational_detail::FloatingCast<Floating,Integer>::cast(numerator_,denominator_);
    }
    explicit operator bool() const { return numerator_!=0; }
    RationalT operator+() const { return *this; }
    RationalT operator-() const { return canonical(rational_detail::subtract(Integer(0),numerator_),denominator_); }
    friend RationalT operator+(const RationalT& a,const RationalT& b) { return sum(a,b,false); }
    friend RationalT operator-(const RationalT& a,const RationalT& b) { return sum(a,b,true); }
    friend RationalT operator*(const RationalT& a,const RationalT& b) {
        if (a.numerator_==0 || b.numerator_==0) return {};
        const Integer first=static_cast<Integer>(rational_detail::gcd(magnitude(a.numerator_),Magnitude(b.denominator_)));
        const Integer second=static_cast<Integer>(rational_detail::gcd(magnitude(b.numerator_),Magnitude(a.denominator_)));
        return canonical(rational_detail::multiply(Integer(a.numerator_/first),Integer(b.numerator_/second)),
                         rational_detail::multiply(Integer(a.denominator_/second),Integer(b.denominator_/first)));
    }
    friend RationalT operator/(const RationalT& a,const RationalT& b) {
        if (b.numerator_==0) throw std::domain_error("division by zero rational");
        if (a.numerator_==0) return {};
        Magnitude an=magnitude(a.numerator_), bn=magnitude(b.numerator_);
        Magnitude ad=a.denominator_, bd=b.denominator_;
        const Magnitude numerator_common=rational_detail::gcd(an,bn), denominator_common=rational_detail::gcd(ad,bd);
        an/=numerator_common; bn/=numerator_common;
        ad/=denominator_common; bd/=denominator_common;
        return from_magnitudes(rational_detail::multiply(an,bd),rational_detail::multiply(ad,bn),
                               (a.numerator_<0)!=(b.numerator_<0));
    }
    RationalT& operator+=(const RationalT& other) { *this=*this+other; return *this; }
    RationalT& operator-=(const RationalT& other) { *this=*this-other; return *this; }
    RationalT& operator*=(const RationalT& other) { *this=*this*other; return *this; }
    RationalT& operator/=(const RationalT& other) { *this=*this/other; return *this; }
    friend bool operator==(const RationalT& a,const RationalT& b) { return a.numerator_==b.numerator_ && a.denominator_==b.denominator_; }
    friend bool operator!=(const RationalT& a,const RationalT& b) { return !(a==b); }
    friend bool operator<(const RationalT& a,const RationalT& b) { return compare(a,b)<0; }
    friend bool operator>(const RationalT& a,const RationalT& b) { return b<a; }
    friend bool operator<=(const RationalT& a,const RationalT& b) { return !(b<a); }
    friend bool operator>=(const RationalT& a,const RationalT& b) { return !(a<b); }
    friend std::ostream& operator<<(std::ostream& stream,const RationalT& value) {
        stream<<integer_string(value.numerator_);
        if (value.denominator_!=1) stream<<'/'<<integer_string(value.denominator_);
        return stream;
    }
    friend std::istream& operator>>(std::istream& stream,RationalT& value) {
        std::string text;
        if (stream>>text) {
            try { RationalT parsed(text); value=std::move(parsed); }
            catch (const std::invalid_argument&) { stream.setstate(std::ios::failbit); }
            catch (const std::domain_error&) { stream.setstate(std::ios::failbit); }
            catch (const std::overflow_error&) { stream.setstate(std::ios::failbit); }
        }
        return stream;
    }
};

using Rational64=RationalT<std::int64_t>;
#if defined(__SIZEOF_INT128__)
using Rational128=RationalT<__int128>;
#endif
} // namespace cp_arithmetic
