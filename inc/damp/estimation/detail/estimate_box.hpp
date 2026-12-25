// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file estimate_box.hpp
 * @brief The gain set of a scalar estimator whose gains are the design's (PlainGainSet), and the box
 *        an estimator holds on its estimate where its design gives one.
 */

#include "damp/backend.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp {
namespace detail {

/** @brief Which of a scalar estimator's optional members an Off stands in for (Off, maybe). */
enum class EstimateSlot : uint8_t {
    estimate_limit,    ///< A scalar estimator's box on its estimate (InnovationDOBGainSet, DOBGainSet, RLSGainSet: a design without one)
    disturbance_limit, ///< A parameter estimator's box on its disturbance model's d̂, beside the one on its parameters (PlantParameterEstimator)
};

/** @brief What a scalar estimator's gain set holds beyond its gains (InnovationDOBGainSet, DOBGainSet, RLSGainSet). */
enum class EstimateParts : uint8_t {
    none = 0,                 ///< Its gains alone
    box = 1U << 0,            ///< The box its estimate is clamped into: none where a `constexpr` design bounds nothing
    disturbance_box = 1U << 1 ///< The box a parameter estimator clamps its disturbance model's d̂ into (PlantParameterEstimator)
};

/** @brief EstimateParts is a set of parts. */
template<>
inline constexpr bool is_parts<EstimateParts> = true;

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::EstimateSlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp {
namespace detail {

/** @brief A gain set that is a design's gains @p G and nothing else (a Madgwick filter's β). */
template<typename G, Checked C = Checked::at_run_time>
struct PlainGainSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    G gains{}; ///< The gains
};

/** @brief The box an estimator's gain set holds on its estimate: none where a `constexpr` design bounds nothing (@p Parts without the box). */
template<size_t N, typename T, EstimateParts Parts>
using estimate_box_t = maybe<has(Parts, EstimateParts::box), Bounds<N, T>, EstimateSlot::estimate_limit>;

/** @brief The box @p held, unbounded where it is none. */
template<size_t N, typename T, typename Box>
[[nodiscard]] constexpr Bounds<N, T> estimate_box(const Box& held) {
    if constexpr (damp::is_same_v<Box, Bounds<N, T>>) {
        return held;
    } else {
        static_cast<void>(held);
        return {};
    }
}

/** @brief @p v clamped into the box @p held, itself where it is none. */
template<size_t N, typename T, typename Box>
constexpr ColVec<N, T> clamp_estimate(const Box& held, const ColVec<N, T>& v) {
    if constexpr (damp::is_same_v<Box, Bounds<N, T>>) {
        return held.saturate(v);
    } else {
        static_cast<void>(held);
        return v;
    }
}

/** @brief Set the box @p held to @p box: false, nothing changed, for one that is not a box, or that bounds something where none is held. */
template<size_t N, typename T, typename Box>
[[nodiscard]] constexpr bool take_estimate_box(Box& held, const Bounds<N, T>& box) {
    if (!box.valid()) {
        return false;
    }
    if constexpr (damp::is_same_v<Box, Bounds<N, T>>) {
        held = box;
        return true;
    } else {
        static_cast<void>(held);
        return !bounds_anything(box);
    }
}

} // namespace detail
} // namespace damp
