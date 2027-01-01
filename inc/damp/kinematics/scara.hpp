// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file scara.hpp
 * @brief Designs a SCARA from its link lengths, as a chain for SerialArm: `design::scara_arm`.
 *
 * A SCARA has a shoulder and an elbow about vertical axes, a vertical slide, and a wrist (RRPR). SerialArm runs it
 * like any other arm; solve its inverse for the position and the yaw, `TaskAxes::position_yaw()`. The parallel
 * SCARA, driven by two motors on its base, is the linkage of five_bar.hpp.
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/kinematics/detail/shared.hpp"
#include "damp/kinematics/pose.hpp"
#include "damp/kinematics/serial_arm.hpp" // IWYU pragma: export (SerialArm, which deploys scara_arm)
#include "damp/kinematics/solution.hpp"   // IWYU pragma: export (what inverse and forward return)
#include "damp/math/math.hpp"             // damp::sincos, atan2, sqrt, abs, isfinite
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::kinematics {

/**
 * @brief Describes the links of a series SCARA, for design::scara_arm.
 * @tparam T Scalar type
 */
template<typename T = double>
struct SCARAGeometry {
    T link1{};                             ///< Shoulder link length (a₁), > 0
    T link2{};                             ///< Elbow link length (a₂), > 0
    T base_height{};                       ///< Height of the arm's plane above the base (d₁)
    T z_stroke{};                          ///< Travel of the vertical axis, > 0: it raises the tool from base_height
    T tool{};                              ///< Fixed tool offset along +z (d₄)
    T joint_limit{damp::numbers::pi_v<T>}; ///< The revolute joints' limit, ± [rad]
};

} // namespace damp::kinematics

namespace damp::design {

/**
 * @brief Designs the arm from its links and its slide.
 *
 * Designs a series SCARA (RRPR) from its link lengths, as a chain of four joints for SerialArm to run.
 *
 * The joints are the shoulder, the elbow, the slide, from 0 to `z_stroke`, and the wrist. Solve its inverse with
 * `TaskAxes::position_yaw()`.
 *
 * @code
 * constexpr kinematics::SerialArm arm{design::scara_arm(
 *     kinematics::SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15})};
 * @endcode
 *
 * @param geometry The links, the stroke, and the revolute joints' limit
 * @return The arm, a @ref SerialArmResult for a kinematics::SerialArm to run.
 *
 * @par Errors
 * - `invalid_parameter`: a link or a stroke that is not positive, or a value that is not finite.
 */
template<typename T>
constexpr SerialArmResult<4, T> scara_arm(const kinematics::SCARAGeometry<T>& geometry) {
    if (!damp::finite_positive(geometry.link1) || !damp::finite_positive(geometry.link2) || !damp::finite_positive(geometry.z_stroke)) {
        return detail::refused<SerialArmResult<4, T>>(DesignStatus::invalid_parameter);
    }
    kinematics::DHChain<4, T> c{};
    //             a               alpha d                     θ_off lower                  upper                 type
    c.joints[0] = {geometry.link1, T{0}, geometry.base_height, T{0}, -geometry.joint_limit, geometry.joint_limit, kinematics::JointType::revolute};
    c.joints[1] = {geometry.link2, T{0}, T{0}, T{0}, -geometry.joint_limit, geometry.joint_limit, kinematics::JointType::revolute};
    c.joints[2] = {T{0}, T{0}, T{0}, T{0}, T{0}, geometry.z_stroke, kinematics::JointType::prismatic};
    c.joints[3] = {T{0}, T{0}, geometry.tool, T{0}, -geometry.joint_limit, geometry.joint_limit, kinematics::JointType::revolute};
    return serial_arm(c);
}

} // namespace damp::design
