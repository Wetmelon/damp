// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file qp_store.hpp
 * @brief Holds a QP that a runtime solves on each tick, an MPC's or an MHE's: as a member, or its data
 *        as constants of the type on the Law of a `constexpr` design, beside the bounds and the limits
 *        that set_limits moves
 */

// IWYU pragma: private

#include "damp/backend.hpp"
#include "damp/detail/law.hpp"

namespace damp {
namespace detail {

/** @brief The limits in the QP's data @p art: an MPC's, among its constraints, or an MHE's. */
template<typename Artifacts>
[[nodiscard]] constexpr auto& qp_limits(Artifacts& art) {
    if constexpr (requires { art.constraints.limits; }) {
        return art.constraints.limits;
    } else {
        return art.limits;
    }
}

/** @brief A runtime's QP as a member: the design's data, and in it the bounds and the limits in force. */
template<typename Artifacts>
struct MemberQp {
    Artifacts art{}; ///< The QP

    /** @brief The design's data. */
    [[nodiscard]] constexpr const Artifacts& value() const { return art; }

    /** @brief The constant terms of the rows' bounds in force. */
    [[nodiscard]] constexpr const auto& bounds() const { return art.b_bound; }
    /** @brief The same, for a set_limits to rewrite. */
    [[nodiscard]] constexpr auto& bounds() { return art.b_bound; }

    /** @brief The limits in force. */
    [[nodiscard]] constexpr const auto& limits() const { return qp_limits(art); }
    /** @brief The same, for a set_limits to rewrite. */
    [[nodiscard]] constexpr auto& limits() { return qp_limits(art); }
};

/** @brief A runtime's QP on the Law of a `constexpr` design: the design's data the constant @p V of the type, and the bounds and the limits in force, which set_limits rewrites, members. */
template<const auto& V>
struct ConstantQp : TypeConstant<V> {
    /** @brief The constant terms of the rows' bounds in force. */
    [[nodiscard]] constexpr const auto& bounds() const { return bounds_; }
    /** @brief The same, for a set_limits to rewrite. */
    [[nodiscard]] constexpr auto& bounds() { return bounds_; }

    /** @brief The limits in force. */
    [[nodiscard]] constexpr const auto& limits() const { return limits_; }
    /** @brief The same, for a set_limits to rewrite. */
    [[nodiscard]] constexpr auto& limits() { return limits_; }

private:
    damp::remove_cvref_t<decltype(V.b_bound)>    bounds_ = V.b_bound;    ///< The bounds
    damp::remove_cvref_t<decltype(qp_limits(V))> limits_ = qp_limits(V); ///< The limits
};

/** @brief The same where no set_limits changes the limits, the design's (MPCCore::kLimitsFixed): the whole QP @p V a constant of the type. */
template<const auto& V>
struct FixedQp : TypeConstant<V> {
    /** @brief The constant terms of the rows' bounds. */
    [[nodiscard]] static constexpr const auto& bounds() { return V.b_bound; }

    /** @brief The limits. */
    [[nodiscard]] static constexpr const auto& limits() { return qp_limits(V); }
};

} // namespace detail
} // namespace damp
