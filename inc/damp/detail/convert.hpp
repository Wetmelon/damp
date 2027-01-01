// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file convert.hpp
 * @brief The one conversion of a result, limits, gains or spec struct to another scalar, member by
 *        member: the body of their as<U>()
 */

#include "damp/backend.hpp"
#include "damp/math/complex.hpp"

namespace damp {

namespace detail {

/** @brief The most members detail::member_count counts and detail::convert binds. */
inline constexpr size_t kMaxMembers = 32;

/**
 * @brief An initializer of any one member, for counting them: it converts to the member's type,
 *        and only in an unevaluated operand (declared, never defined)
 *
 * The conversion is &&-qualified and the initializer a prvalue, so a member type with a
 * constructor template from anything, a 1 × 1 Matrix's from its scalar, takes the conversion and is
 * not ambiguous between the two.
 */
template<size_t>
struct AnyMember {
    template<typename M>
    operator M() &&; // NOLINT(google-explicit-constructor): it stands for an initializer of any type
};

/** @brief Whether braces with I... initializers, each of any type, initialize S. */
template<typename S, size_t... I>
[[nodiscard]] consteval bool initializes(damp::index_sequence<I...> /*initializers*/) {
    return requires { S{AnyMember<I>{}...}; };
}

/** @brief The most initializers S takes, at most N, counted down from N (see detail::member_count). */
template<typename S, size_t N>
[[nodiscard]] consteval size_t initializers_from() {
    if constexpr (detail::initializes<S>(damp::make_index_sequence<N>{})) {
        return N;
    } else if constexpr (N == 0) {
        static_assert(N > 0, "detail::member_count: no braces initialize this type, which is not an aggregate");
        return 0;
    } else {
        return detail::initializers_from<S, N - 1>();
    }
}

/** @brief The members of the aggregate S, refused past kMaxMembers (see detail::member_count). */
template<typename S>
[[nodiscard]] consteval size_t count_members() {
    constexpr size_t n = detail::initializers_from<S, kMaxMembers + 1>();
    static_assert(
        n <= kMaxMembers,
        "detail::member_count counts, and detail::convert binds, at most 32 members (detail::kMaxMembers): a struct with more keeps a "
        "hand-written as<U>(), or kMaxMembers grows with a case in detail::with_members"
    );
    return n;
}

/**
 * @brief The number of members of the aggregate S: the most initializers its braces take
 *
 * Each initializer converts to any type, so S{a₁, …, a_N} compiles for N up to S's members and
 * fails past them. The count goes down from kMaxMembers + 1 and stops at the first N that
 * compiles: no N below the count is tried, so braces that leave a member out are never formed and
 * no member's default initializer is instantiated (KalmanNoise's refuse to compile where they are
 * used). A base class counts as one member. A C array member would count as its elements, by
 * brace elision: no struct with an as<U>() holds one.
 *
 * @see "Boost.PFR" (Polukhin, 2016), the field count of an aggregate by braces of a type that
 *      converts to any field: the method, written anew here
 */
template<typename S>
inline constexpr size_t member_count = detail::count_members<damp::remove_cv_t<S>>();

/** @brief Whether M is a damp::array, and its element and size. */
template<typename M>
struct ArrayParts {
    static constexpr bool value = false; ///< Not a damp::array
};

/** @brief A damp::array's element and size. */
template<typename E, size_t N>
struct ArrayParts<damp::array<E, N>> {
    static constexpr bool   value = true; ///< A damp::array
    static constexpr size_t size = N;     ///< Its elements
    using element = E;                    ///< Their type
};

/**
 * @brief One member in scalar U: T as U, damp::complex<T> as damp::complex<U>, a member with an
 *        as<U>() through it, a damp::array element by element, anything else as it is
 *
 * The rules go in that order, so a Matrix, a Bounds or a nested result converts as its own as<U>()
 * does (Bounds::as keeps an unbounded end unbounded), and an index, a flag, a status, an option or
 * an Off<slot> is copied. A member that none converts and that does not copy into the result's
 * member fails to compile at the struct's as<U>().
 */
template<typename T, typename U, typename M>
[[nodiscard]] constexpr auto member_as(const M& m) {
    if constexpr (damp::is_same_v<M, T>) {
        const T c = m; // a copy: g++ 13.3 crashes on a cast of a structured binding's element inside an array of structs, in a constant expression
        return static_cast<U>(c);
    } else if constexpr (damp::is_same_v<M, damp::complex<T>>) {
        const damp::complex<T> c = m; // a copy: g++ 13 refuses a member call on a structured binding's element in a constant expression (#560)
        return damp::complex<U>{static_cast<U>(c.real()), static_cast<U>(c.imag())};
    } else if constexpr (requires { m.template as<U>(); }) {
        return m.template as<U>();
    } else if constexpr (ArrayParts<M>::value) {
        using E = decltype(detail::member_as<T, U>(damp::declval<const typename ArrayParts<M>::element&>()));
        damp::array<E, ArrayParts<M>::size> out{};
        for (size_t i = 0; i < ArrayParts<M>::size; ++i) {
            out[i] = detail::member_as<T, U>(m[i]);
        }
        return out;
    } else {
        return m;
    }
}

/** @brief Out from the members m..., each converted to U (detail::member_as): what with_members calls in rebuild_as. */
template<typename Out, typename T, typename U>
struct Rebuilt {
    /** @brief Out from the members. */
    template<typename... M>
    [[nodiscard]] constexpr Out operator()(const M&... m) const {
        return Out{detail::member_as<T, U>(m)...};
    }
};

/**
 * @brief @p f called with the members of the aggregate @p s, in declaration order, bound by their
 *        count (member_count): the walk of convert and of feed_constants
 *
 * @see "Boost.PFR" (Polukhin, 2016), the members of an aggregate bound by structured bindings,
 *      one case per count: the method, written anew here
 */
template<typename S, typename F>
[[nodiscard]] constexpr decltype(auto) with_members(const S& s, const F& f) {
    constexpr size_t n = member_count<S>;
    if constexpr (n == 0) {
        static_cast<void>(s);
        return f();
    } else if constexpr (n == 1) {
        const auto& [m0] = s;
        return f(m0);
    } else if constexpr (n == 2) {
        const auto& [m0, m1] = s;
        return f(m0, m1);
    } else if constexpr (n == 3) {
        const auto& [m0, m1, m2] = s;
        return f(m0, m1, m2);
    } else if constexpr (n == 4) {
        const auto& [m0, m1, m2, m3] = s;
        return f(m0, m1, m2, m3);
    } else if constexpr (n == 5) {
        const auto& [m0, m1, m2, m3, m4] = s;
        return f(m0, m1, m2, m3, m4);
    } else if constexpr (n == 6) {
        const auto& [m0, m1, m2, m3, m4, m5] = s;
        return f(m0, m1, m2, m3, m4, m5);
    } else if constexpr (n == 7) {
        const auto& [m0, m1, m2, m3, m4, m5, m6] = s;
        return f(m0, m1, m2, m3, m4, m5, m6);
    } else if constexpr (n == 8) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7);
    } else if constexpr (n == 9) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8);
    } else if constexpr (n == 10) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9);
    } else if constexpr (n == 11) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10);
    } else if constexpr (n == 12) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11);
    } else if constexpr (n == 13) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12);
    } else if constexpr (n == 14) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13);
    } else if constexpr (n == 15) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14);
    } else if constexpr (n == 16) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15);
    } else if constexpr (n == 17) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16);
    } else if constexpr (n == 18) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17);
    } else if constexpr (n == 19) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18);
    } else if constexpr (n == 20) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19);
    } else if constexpr (n == 21) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20);
    } else if constexpr (n == 22) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21);
    } else if constexpr (n == 23) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22);
    } else if constexpr (n == 24) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23);
    } else if constexpr (n == 25) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24);
    } else if constexpr (n == 26) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25);
    } else if constexpr (n == 27) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25, m26] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25, m26);
    } else if constexpr (n == 28) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25, m26, m27] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25, m26, m27);
    } else if constexpr (n == 29) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25, m26, m27, m28] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25, m26, m27, m28);
    } else if constexpr (n == 30) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25, m26, m27, m28, m29] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25, m26, m27, m28, m29);
    } else if constexpr (n == 31) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25, m26, m27, m28, m29, m30] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25, m26, m27, m28, m29, m30);
    } else if constexpr (n == 32) {
        const auto& [m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25, m26, m27, m28, m29, m30, m31] = s;
        return f(m0, m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12, m13, m14, m15, m16, m17, m18, m19, m20, m21, m22, m23, m24, m25, m26, m27, m28, m29, m30, m31);
    } else {
        // Past kMaxMembers, count_members has refused the struct already.
        static_assert(n > kMaxMembers, "detail::with_members has a case for each count up to detail::kMaxMembers");
        return f();
    }
}

/** @brief Out from the members of @p s, bound by count and each converted to U. */
template<typename Out, typename T, typename U, typename S>
[[nodiscard]] constexpr Out rebuild_as(const S& s) {
    return detail::with_members(s, Rebuilt<Out, T, U>{});
}

/**
 * @brief A struct on its way to scalar U: converts to the type the caller returns (detail::convert)
 *
 * It points at the struct it reads, so it lives no longer than the return statement that makes it.
 */
template<typename T, typename U, typename S>
struct Converted {
    const S* source{nullptr}; ///< The struct converted

    /** @brief The struct as Out, its members in order, each converted to U (detail::member_as). */
    template<typename Out>
    [[nodiscard]] constexpr operator Out() const { // NOLINT(google-explicit-constructor): the as<U>() it returns from names Out
        static_assert(member_count<Out> == member_count<S>, "detail::convert: the type as<U>() returns has another number of members than the struct it converts");
        return detail::rebuild_as<Out, T, damp::remove_cv_t<U>>(*source);
    }
};

/**
 * @brief The body of a struct's as<U>(): each member of @p source converted from scalar T to U,
 *        into the type the as<U>() returns
 *
 * `return detail::convert<T, U>(*this);` in an as<U>() that declares its result type: the proxy
 * converts to that type by braces over the converted members, in order (detail::member_as gives
 * the rule for each). The members are bound with structured bindings, by their count
 * (detail::member_count), so a member added to the struct is converted with no line to add, and
 * the struct needs no tuple interface. T is the struct's scalar, given rather than deduced, so a
 * member of another fixed type is copied as it is. U may be const: the members convert to its
 * unqualified type.
 *
 * A struct whose conversion is more than its members' keeps its own body (a bound row of a QP, a
 * tuning checked again in U) and checks its member count with a static_assert on member_count,
 * so a member added there does not compile until its body converts it.
 *
 * @see "Boost.PFR" (Polukhin, 2016), the members of an aggregate bound by structured bindings,
 *      one case per count: the method, written anew here
 *
 * @tparam T The struct's scalar
 * @tparam U The scalar to convert to
 * @param source The struct
 * @return A proxy that converts to the result type
 */
template<typename T, typename U, typename S>
[[nodiscard]] constexpr Converted<T, U, S> convert(const S& source) {
    return Converted<T, U, S>{&source};
}

} // namespace detail

namespace design::detail {
using ::damp::detail::convert;
using ::damp::detail::member_as; // MPCArtifacts' coupling, off without a CoupledLimits
using ::damp::detail::member_count;
using ::damp::detail::rebuild_as; // design::adrc retags design::state_feedback's result
} // namespace design::detail

namespace mat::detail {
using ::damp::detail::convert;
} // namespace mat::detail

} // namespace damp
