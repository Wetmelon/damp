// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file backend.hpp
 * @brief Gives the embeddable core its small set of `std`-replacement types, aliased into `damp`
 *        from the standard library or from ETL.
 *
 * The core does not hard-depend on the C++ standard library. It uses vocabulary
 * types, type traits, limits, and concepts — `array`, `optional`, `tuple`/`pair`,
 * `is_same_v`, `numeric_limits`, `floating_point`, … — through the `damp::` aliases
 * defined here, which resolve to one of two backends selected at compile time:
 *
 *   - stdlib (default): `damp::array` → `std::array`, etc. Usable standalone (no
 *     third-party dependency).
 *   - ETL (`DAMP_BACKEND_ETL` in `damp_profile.hpp`): `damp::array` → `etl::array`,
 *     etc., with the [Embedded Template Library](https://www.etlcpp.com) on the
 *     include path. Put `ETL_NO_STL` in `etl_profile.h` for a toolchain with no C++
 *     standard headers.
 *
 * Anything not from the stdlib comes from ETL, with one exception: under `ETL_NO_STL`
 * `etl::optional` of anything but a fundamental type is not constexpr, so this header provides
 * the optional that constexpr designs return. `std::initializer_list` is intentionally
 * *not* aliased: it is a language name, which ETL declares itself without the STL.
 *
 * @note Selection is unified through `damp/config.hpp`: a single `damp_profile.hpp`
 *       sets `DAMP_BACKEND_ETL` (this header) alongside the math-backend macros
 *       (`damp/math/math_backend.hpp`). This header covers only the
 *       container/utility types.
 */

#include <stddef.h> // IWYU pragma: export C headers: every toolchain has them, even with no C++ headers
#include <stdint.h> // IWYU pragma: export

#include "damp/config.hpp" // IWYU pragma: export - pulls the profile's backend-selection macros

// Arduino.h defines abs as a macro, which would rewrite damp::abs and every .abs(): <cstdlib>
// removes it the same way. A sketch's abs() is then <cstdlib>'s and <cmath>'s.
#undef abs

namespace damp::numbers {

// Mathematical constants — our own definitions (no <numbers> dependency), so the
// core stays freestanding under either backend. Mirrors damp::numbers::*_v names
// so usage reads identically. (Resolves #21's "std::numbers replacement" item.)
template<typename T>
inline constexpr T pi_v = static_cast<T>(3.141592653589793238462643383279502884L);
template<typename T>
inline constexpr T e_v = static_cast<T>(2.718281828459045235360287471352662498L);
template<typename T>
inline constexpr T sqrt2_v = static_cast<T>(1.414213562373095048801688724209698079L);
template<typename T>
inline constexpr T sqrt3_v = static_cast<T>(1.732050807568877293527446341505872367L);
template<typename T>
inline constexpr T inv_pi_v = static_cast<T>(0.318309886183790671537767526745028724L);
template<typename T>
inline constexpr T inv_sqrt2_v = static_cast<T>(0.707106781186547524400844362104849039L);
template<typename T>
inline constexpr T inv_sqrt3_v = static_cast<T>(0.577350269189625764509148780501957456L);
template<typename T>
inline constexpr T ln2_v = static_cast<T>(0.693147180559945309417232121458176568L);
template<typename T>
inline constexpr T log2e_v = static_cast<T>(1.442695040888963407359924681001892137L);

} // namespace damp::numbers

#ifdef DAMP_BACKEND_ETL

#include <etl/platform.h> // IWYU pragma: keep - reads etl_profile.h, which can set ETL_NO_STL

// etl/tuple.h declares these itself, except on Clang 19 and 20 and on Apple, where it expects a
// standard header to have done so. With no C++ standard headers none has.
#if defined(ETL_NO_STL) && defined(__clang__) && !__has_include(<tuple>)
namespace std {
template<typename T>
struct tuple_size;
template<size_t Index, typename T>
struct tuple_element;
} // namespace std
#endif

#include <etl/algorithm.h>        // IWYU pragma: export
#include <etl/array.h>            // IWYU pragma: export
#include <etl/bit.h>              // IWYU pragma: export
#include <etl/concepts.h>         // IWYU pragma: export
#include <etl/initializer_list.h> // IWYU pragma: export declares std::initializer_list without the STL
#include <etl/limits.h>           // IWYU pragma: export
#include <etl/optional.h>         // IWYU pragma: export
#include <etl/tuple.h>            // IWYU pragma: export
#include <etl/type_traits.h>      // IWYU pragma: export
#include <etl/utility.h>          // IWYU pragma: export

// etl/limits.h includes C's math.h, whose classification macros would rewrite damp::isfinite and
// friends. <cmath> removes them with the STL; do the same without it.
#undef fpclassify
#undef isfinite
#undef isinf
#undef isnan
#undef isnormal
#undef signbit
#undef isgreater
#undef isgreaterequal
#undef isless
#undef islessequal
#undef islessgreater
#undef isunordered

namespace damp {
using etl::array;
using etl::bool_constant;
using etl::common_type_t;
using etl::conditional_t;
using etl::constructible_from;
using etl::convertible_to;
using etl::declval;
using etl::false_type;
using etl::floating_point;
using etl::forward;
using etl::get;
using etl::in_place;
using etl::in_place_t;
using etl::index_sequence;
using etl::integral;
using etl::integral_constant;
using etl::is_arithmetic_v;
using etl::is_base_of_v;
using etl::is_const_v;
using etl::is_constructible_v;
using etl::is_floating_point_v;
using etl::is_integral_v;
using etl::is_same_v;
using etl::is_signed_v;
using etl::is_unsigned_v;
using etl::make_index_sequence;
using etl::make_signed_t;
using etl::make_tuple;
using etl::make_unsigned_t;
using etl::move;
using etl::nullopt;
using etl::nullopt_t;
using etl::numeric_limits;
using etl::pair;
using etl::remove_const_t;
using etl::remove_cv_t;
using etl::remove_cvref_t;
using etl::remove_pointer_t;
using etl::same_as;
using etl::true_type;
using etl::tuple;
using etl::type_identity_t;

/** @brief True during constant evaluation; the builtin needs no header. */
[[nodiscard]] constexpr bool is_constant_evaluated() noexcept {
    return __builtin_is_constant_evaluated();
}

/** @brief Whether @p T is a class with no members to store; ETL has no such trait. */
template<typename T>
inline constexpr bool is_empty_v = __is_empty(T);

/** @brief Reinterpret the bits of @p from as To, usable in constant evaluation (etl::bit_cast is not, without the STL). */
template<typename To, typename From>
    requires(sizeof(To) == sizeof(From))
[[nodiscard]] constexpr To bit_cast(const From& from) noexcept {
    return __builtin_bit_cast(To, from);
}

/** @brief Bits needed to represent @p value, as int like std::bit_width (etl::bit_width returns T). */
template<typename T>
[[nodiscard]] constexpr int bit_width(T value) noexcept {
    return static_cast<int>(etl::bit_width(value));
}

#if ETL_USING_STL
using etl::optional;
#else
/**
 * @brief The optional of a toolchain with no C++ standard headers (ETL_NO_STL).
 *
 * etl::optional of anything but a fundamental type is constexpr only with the STL, POD structs
 * included, because it needs std::construct_at, and constexpr designs return one. This holds a value and a flag
 * instead, so T must be default-constructible and an empty optional still holds a T{}.
 * value() on an empty optional returns that T{}: there is nothing to throw and no trap on the
 * tick path, so check has_value() as with any optional.
 */
template<typename T>
class optional {
    T    value_{};
    bool engaged_{false};

public:
    using value_type = T;

    constexpr optional() = default;
    constexpr optional(nullopt_t) {} // NOLINT(google-explicit-constructor): as std::optional

    template<typename U = T>
        requires(is_constructible_v<T, U&&> && !is_same_v<remove_cvref_t<U>, optional> && !is_same_v<remove_cvref_t<U>, nullopt_t>)
    constexpr optional(U&& value) // NOLINT(google-explicit-constructor): as std::optional
        : value_(static_cast<T>(damp::forward<U>(value))),
          engaged_(true) {}

    /** @brief Constructs the T in place from @p args, as std::optional's in_place constructor does, with no temporary T to copy. */
    template<typename... Args>
        requires(is_constructible_v<T, Args&&...>)
    constexpr explicit optional(in_place_t /*tag*/, Args&&... args)
        : value_(damp::forward<Args>(args)...),
          engaged_(true) {}

    /** @brief From an optional of another type, as std::optional converts. */
    template<typename U>
        requires(!is_same_v<U, T> && is_constructible_v<T, const U&>)
    constexpr optional(const optional<U>& other) { // NOLINT(google-explicit-constructor): as std::optional
        if (other.has_value()) {
            value_ = static_cast<T>(*other);
            engaged_ = true;
        }
    }

    [[nodiscard]] constexpr bool     has_value() const noexcept { return engaged_; }
    [[nodiscard]] constexpr explicit operator bool() const noexcept { return engaged_; }

    [[nodiscard]] constexpr T&       value() noexcept { return value_; }
    [[nodiscard]] constexpr const T& value() const noexcept { return value_; }
    [[nodiscard]] constexpr T&       operator*() noexcept { return value_; }
    [[nodiscard]] constexpr const T& operator*() const noexcept { return value_; }
    [[nodiscard]] constexpr T*       operator->() noexcept { return &value_; }
    [[nodiscard]] constexpr const T* operator->() const noexcept { return &value_; }

    template<typename U>
    [[nodiscard]] constexpr T value_or(U&& fallback) const {
        return engaged_ ? value_ : static_cast<T>(damp::forward<U>(fallback));
    }

    constexpr void reset() noexcept {
        value_ = T{};
        engaged_ = false;
    }

    template<typename... Args>
    constexpr T& emplace(Args&&... args) {
        value_ = T(damp::forward<Args>(args)...);
        engaged_ = true;
        return value_;
    }
};

/** @brief Deduces the type of `optional{value}`, as std::optional does. */
template<typename T>
optional(T) -> optional<T>;
#endif

// ETL only exposes specialized swap overloads (array/pair/tuple/…), not a
// generic scalar swap. Provide one so LU pivots and friends can damp::swap(float&,
// float&) under the freestanding/ETL backend (matches std::swap).
template<typename T>
constexpr void swap(T& a, T& b) noexcept {
    T tmp = damp::move(a);
    a = damp::move(b);
    b = damp::move(tmp);
}
} // namespace damp

#else // stdlib backend (default)

#include <algorithm>        // IWYU pragma: export
#include <array>            // IWYU pragma: export
#include <bit>              // IWYU pragma: export
#include <concepts>         // IWYU pragma: export
#include <initializer_list> // IWYU pragma: export core language facility
#include <limits>           // IWYU pragma: export
#include <optional>         // IWYU pragma: export
#include <tuple>            // IWYU pragma: export
#include <type_traits>      // IWYU pragma: export
#include <utility>          // IWYU pragma: export

namespace damp {
using std::array;
using std::bit_cast;
using std::bit_width;
using std::bool_constant;
using std::common_type_t;
using std::conditional_t;
using std::constructible_from;
using std::convertible_to;
using std::declval;
using std::false_type;
using std::floating_point;
using std::forward;
using std::get;
using std::in_place;
using std::in_place_t;
using std::index_sequence;
using std::integral;
using std::integral_constant;
using std::is_arithmetic_v;
using std::is_base_of_v;
using std::is_const_v;
using std::is_constant_evaluated;
using std::is_constructible_v;
using std::is_empty_v;
using std::is_floating_point_v;
using std::is_integral_v;
using std::is_same_v;
using std::is_signed_v;
using std::is_unsigned_v;
using std::make_index_sequence;
using std::make_signed_t;
using std::make_tuple;
using std::make_unsigned_t;
using std::move;
using std::nullopt;
using std::nullopt_t;
using std::numeric_limits;
using std::optional;
using std::pair;
using std::remove_const_t;
using std::remove_cv_t;
using std::remove_cvref_t;
using std::remove_pointer_t;
using std::same_as;
using std::swap;
using std::true_type;
using std::tuple;
using std::type_identity_t;
} // namespace damp

#endif

namespace damp {

/**
 * @brief The smaller of a and b, by value; a tie returns a, and so does a NaN without -ffast-math.
 *
 * std::min and etl::min return a reference, which dangles once bound past a temporary argument,
 * and disagree on which argument a tie or a NaN returns. One VMINNM on FPv5 under -ffast-math,
 * which assumes no NaN: there a NaN may come out of either side, so test with damp::isfinite.
 */
template<typename T>
[[nodiscard]] constexpr T min(const T& a, const T& b) {
    return (b < a) ? b : a;
}

/** @brief The larger of a and b, by value; a tie returns a, and so does a NaN without -ffast-math. */
template<typename T>
[[nodiscard]] constexpr T max(const T& a, const T& b) {
    return (a < b) ? b : a;
}

/** @brief The leftmost smallest of a non-empty list, by value. */
template<typename T>
[[nodiscard]] constexpr T min(std::initializer_list<T> values) {
    T m = *values.begin();
    for (const T& v : values) {
        if (v < m) {
            m = v;
        }
    }
    return m;
}

/** @brief The leftmost largest of a non-empty list, by value. */
template<typename T>
[[nodiscard]] constexpr T max(std::initializer_list<T> values) {
    T m = *values.begin();
    for (const T& v : values) {
        if (m < v) {
            m = v;
        }
    }
    return m;
}

/**
 * @brief Clamps @p x to [lo, hi], by value: min(max(lo, x), hi).
 *
 * Branch-free (a VMAXNM/VMINNM pair on FPv5 under -ffast-math) and with no precondition: for
 * lo > hi, where std::clamp's behavior is undefined and etl::clamp returns lo below it, this
 * returns hi on every backend. lo is compared first, so a NaN x gives lo without -ffast-math
 * (under it, any of the three).
 */
template<typename T>
[[nodiscard]] constexpr T clamp(const T& x, const T& lo, const T& hi) {
    return damp::min(damp::max(lo, x), hi);
}

/**
 * @brief Names the end of an interval that a clamp took a value to (damp::clamp_with_side): none,
 *        the lower end (the value came up to lo), or the upper end (it came down to hi). Its value
 *        is the side's sign: lower −1, upper +1.
 */
enum class ClampSide : int8_t {
    lower = -1, ///< x was below lo: the value came up to the lower end
    none = 0,   ///< x was in the interval, its ends included: the value is x
    upper = 1,  ///< x was above hi: the value came down to the upper end
};

/**
 * @brief Returns the side that clamps took @p x to, read off what they made of it, `v`: upper where
 *        v is below x (it came down to an upper end), lower where above, none where they are equal
 *        (v is x itself where nothing bound).
 *
 * One comparison of the operands, the rule damp::clamp_with_side reads one clamp's side by and a
 * law a chain of clamps' (detail::SisoCommand::emit_with_side). A NaN gives one of the three,
 * whichever the comparison gave.
 */
template<typename T>
[[nodiscard]] constexpr ClampSide clamp_side(const T& v, const T& x) {
    return (v < x) ? ClampSide::upper : ((x < v) ? ClampSide::lower : ClampSide::none);
}

/** @brief A value clamped to an interval and the end it was clamped to (damp::clamp_with_side). */
template<typename T>
struct Clamped {
    T         value{};               ///< damp::clamp's value
    ClampSide side{ClampSide::none}; ///< The end the value was clamped to: none where x was inside
};

/**
 * @brief x clamped to [lo, hi] as damp::clamp clamps it, and the end it was clamped to
 *
 * The value is damp::clamp's, min(max(lo, x), hi), bit for bit, so where the side is not read the
 * code is clamp's (a VMAXNM/VMINNM pair on FPv5 under -ffast-math). The side is read off that
 * value, which is lo, hi, or x itself: one comparison of it with x says which way x moved, upper
 * where it came down, lower where it came up, none where it is x. No subtraction and no tolerance:
 * a law that decides on the side decides on what the clamp compared, never on a cut that must
 * round to exactly 0 (under -ffast-math the compiler may re-expand x in a difference v − x and
 * leave a rounding where the clamp did not bind), and the side and the value cannot disagree. x
 * at an end exactly, ±0 at a zero end included, is none. For lo > hi the value is hi, as clamp's
 * is, and the side the way it moved from x, none at hi. A NaN x gives an unspecified value under
 * -ffast-math (clamp's: any of the three) and a side that is one of the three, whichever the
 * comparison gave.
 *
 * Read off the value, the side costs one comparison and, where the law decides on it in the same
 * tick, a branch on its flags; taken from the clamp's own two comparisons it costs g++ 14 more on
 * Cortex-M4F, M7, and M33, which it branches for. A side kept for the next tick costs a three-way
 * choice from the flags, about ten instructions a clamp under g++ 14: a law that decides then
 * compares the operands it keeps instead (StateFeedbackCore::integrate).
 */
template<typename T>
[[nodiscard]] constexpr Clamped<T> clamp_with_side(const T& x, const T& lo, const T& hi) {
    const T v = damp::clamp(x, lo, hi);
    return {v, damp::clamp_side(v, x)};
}

/**
 * @brief Holds the least and the greatest value, as minmax returns them, under a pair's names
 *
 * A struct of its own, as g++ for Arm prints a -Wpsabi note where a function returns a std::pair of two floats (#829).
 */
template<typename T>
struct MinMax {
    T first{};  ///< The least
    T second{}; ///< The greatest

    /** @brief Returns whether both ends are the same. */
    [[nodiscard]] constexpr bool operator==(const MinMax&) const = default;
};

/**
 * @brief Ordered {min, max} pair returned by value.
 *
 * Unlike std::minmax (which returns a pair of *references* to its arguments and
 * dangles on temporaries, and lives in the non-freestanding @c algorithm header),
 * this returns by value and is backend-agnostic. Ties return {a, b}.
 */
template<typename T>
[[nodiscard]] constexpr MinMax<T> minmax(const T& a, const T& b) {
    return b < a ? MinMax<T>{b, a} : MinMax<T>{a, b};
}

/**
 * @brief Ordered {min, max} of an initializer list, returned by value.
 *
 * The by-value, backend-agnostic counterpart to `std::minmax(initializer_list)`
 * (which `etl::minmax` lacks entirely). Matches the standard's tie behaviour:
 * leftmost minimum, rightmost maximum. The list must be non-empty (UB otherwise,
 * as in the standard).
 */
template<typename T>
[[nodiscard]] constexpr MinMax<T> minmax(std::initializer_list<T> values) {
    T lo = *values.begin();
    T hi = *values.begin();
    for (const T& v : values) {
        if (v < lo) {
            lo = v;
        } // leftmost minimum
        if (!(v < hi)) {
            hi = v;
        } // rightmost maximum
    }
    return {lo, hi};
}

/**
 * @brief Element-wise static_cast of a damp::array to scalar type U (precision rebind).
 */
template<typename U, typename T, size_t N>
[[nodiscard]] constexpr damp::array<U, N> array_as(const damp::array<T, N>& in) {
    damp::array<U, N> out{};
    for (size_t i = 0; i < N; ++i) {
        out[i] = static_cast<U>(in[i]);
    }
    return out;
}

/**
 * @brief Returns `x` in the scalar U, as `x.as<U>()` does on a matrix, a design's result, or a model, for a template.
 *
 * In a template, where the type of `x` is dependent, the member call needs `.template`. Call it
 * qualified, `damp::as<U>(x)`: a type's member `as` hides an unqualified `as` inside it. The other
 * free forms of member templates (`mat::block`, `mat::segment`, …) are in matrix/core.hpp.
 */
template<typename U, typename X>
[[nodiscard]] constexpr decltype(auto) as(const X& x)
    requires requires { x.template as<U>(); }
{
    return x.template as<U>();
}

namespace detail {

/**
 * @brief Failed design:: result passed to a runtime law. Not constexpr, so a
 * constant-evaluated constructor becomes ill-formed and the error names this call.
 *
 * At run time it does nothing: Damp never faults. The caller carries on with what it refused,
 * reported as such (a law with valid() false, a result with success false), and the application
 * decides what to do.
 */
inline void refuse_failed_design() noexcept {}

/**
 * @brief A brace initializer with more rows, columns, or elements than the Matrix it initializes.
 * Not constexpr, so a constant-evaluated initialization becomes ill-formed; at run time the
 * entries past the matrix are dropped.
 */
inline void refuse_initializer_overflow() noexcept {
    refuse_failed_design();
}

} // namespace detail

} // namespace damp
