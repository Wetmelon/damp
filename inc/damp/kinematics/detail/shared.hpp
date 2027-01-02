// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file shared.hpp
 * @brief The core's internals that the kinematics headers call, and a check they share
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/kinematics/pose.hpp"
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp::kinematics::detail {

// The core's internals that more than one kinematics header calls, named once for all of them.
using ::damp::detail::all_finite;
using ::damp::detail::convert;
using ::damp::detail::design_runs;
using ::damp::detail::invertible;
using ::damp::detail::member_as;

/** @brief True when the pose's translation and orientation are finite. */
template<typename T>
[[nodiscard]] constexpr bool pose_finite(const Pose<T>& p) {
    return detail::all_finite(p.translation) && detail::all_finite(p.orientation);
}

/** @brief An array of ones. */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::array<T, N> all_ones() {
    damp::array<T, N> out{};
    for (T& v : out) {
        v = T{1};
    }
    return out;
}

} // namespace damp::kinematics::detail
