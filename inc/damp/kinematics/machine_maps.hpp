// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file machine_maps.hpp
 * @brief Maps the motors of a gantry, a CoreXY machine, and a polar machine to the tool, and back: `CartesianMap`, `CoreXY`, and `PolarMap`.
 *
 * `forward(actuators)` returns the tool's coordinates and `inverse(point)` the actuators', in closed form. They reach
 * every point, and hold no limits. Lengths are in your own unit and angles in rad: toolbox/scaling.hpp converts
 * an encoder's counts.
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/kinematics/detail/shared.hpp"
#include "damp/kinematics/solution.hpp" // IWYU pragma: export (what inverse and forward return)
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/scaling.hpp" // IWYU pragma: export (AffineCal, a CartesianMap's axis)

namespace damp::kinematics {

/**
 * @brief Maps a gantry's actuators to its axes, each by a gain and an offset of its own.
 *
 * @code
 * constexpr kinematics::CartesianMap<2> gantry{{{{.gain = 0.01, .offset = 5.0}, {.gain = -2.0}}}};
 * @endcode
 *
 * @tparam N Number of axes
 * @tparam T Scalar type
 */
template<size_t N, typename T = float>
class CartesianMap {
public:
    /** @brief Constructs a map with no axes, which is not valid(). */
    constexpr CartesianMap() = default;

    /** @brief Constructs the map from each axis's gain (task units per actuator unit) and offset (the task value at actuator 0). */
    constexpr explicit CartesianMap(const damp::array<AffineCal<T>, N>& axes) : axes_(axes), valid_(true) {
        for (size_t i = 0; i < N; ++i) {
            const bool usable = detail::invertible(axes[i].gain) && damp::isfinite(axes[i].offset);
            inv_gain_[i] = usable ? T{1} / axes[i].gain : T{0};
            valid_ = valid_ && usable;
        }
    }

    /** @brief Returns true when every gain and offset is finite and every gain can be inverted. Checked once, at construction. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief Returns each axis's gain and offset. */
    [[nodiscard]] constexpr const damp::array<AffineCal<T>, N>& axes() const { return axes_; }

    /** @brief Returns the task coordinates at the given actuator positions. */
    [[nodiscard]] constexpr damp::array<T, N> forward(const damp::array<T, N>& actuators) const {
        damp::array<T, N> task{};
        for (size_t i = 0; i < N; ++i) {
            task[i] = axes_[i].apply(actuators[i]);
        }
        return task;
    }

    /** @brief Returns the actuator positions of a task point. `invalid`: not valid(), or @p task is not finite. */
    [[nodiscard]] constexpr JointSolution<N, T> inverse(const damp::array<T, N>& task) const {
        if (!valid_ || !detail::all_finite(task)) {
            return {};
        }
        JointSolution<N, T> act{.status = SolutionStatus::ok};
        for (size_t i = 0; i < N; ++i) {
            act.values[i] = (task[i] - axes_[i].offset) * inv_gain_[i];
        }
        return act;
    }

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr CartesianMap<N, U> as() const {
        return valid_ ? CartesianMap<N, U>(detail::member_as<T, U>(axes_)) : CartesianMap<N, U>{};
    }

private:
    damp::array<AffineCal<T>, N> axes_{};
    damp::array<T, N>            inv_gain_{};   ///< 1/gain
    bool                         valid_{false}; ///< Every axis can be inverted
};

/**
 * @brief Maps the two motors of a CoreXY belt machine to its head's x and y.
 *
 * Both motors turning alike move the head along x, and turning against each other along y: X = (A + B)/2 and
 * Y = (A − B)/2, with the motors' travel A and B as a length of belt.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct CoreXY {
    /** @brief Returns the motor positions {A, B} that put the head at (x, y). `invalid`: @p p is not finite. */
    [[nodiscard]] static constexpr JointSolution<2, T> inverse(const Vec2<T>& p) {
        if (!detail::all_finite(p)) {
            return {};
        }
        return {.values = {p[0] + p[1], p[0] - p[1]}, .status = SolutionStatus::ok};
    }

    /** @brief Returns the head's (x, y) at the motor positions {A, B}. */
    [[nodiscard]] static constexpr Vec2<T> forward(const damp::array<T, 2>& motors) {
        return Vec2<T>{T{0.5} * (motors[0] + motors[1]), T{0.5} * (motors[0] - motors[1])};
    }
};

/**
 * @brief Maps a polar machine's radius and angle to its tool's x and y, and back.
 * @tparam T Scalar type
 */
template<typename T = float>
struct PolarMap {
    /** @brief Returns the radius and the angle of (x, y), θ in [−π, π] rad. `invalid`: @p p is not finite. */
    [[nodiscard]] static constexpr JointSolution<2, T> inverse(const Vec2<T>& p) {
        if (!detail::all_finite(p)) {
            return {};
        }
        return {.values = {damp::hypot(p[0], p[1]), damp::atan2(p[1], p[0])}, .status = SolutionStatus::ok};
    }

    /** @brief Returns (x, y) at the radius and the angle {r, θ [rad]}. */
    [[nodiscard]] static constexpr Vec2<T> forward(const damp::array<T, 2>& axes) {
        const auto [s, c] = damp::sincos(axes[1]);
        return Vec2<T>{axes[0] * c, axes[0] * s};
    }
};

} // namespace damp::kinematics
