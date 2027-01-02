// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pose.hpp
 * @brief Defines `Pose`, a rigid body's position and orientation, which the kinematics share.
 *
 * A Pose is a translation and a unit quaternion. `a * b` places the pose `b`, given in the frame of `a`, in the frame
 * that `a` is given in: with `a` the arm's base in the world and `b` the tool in the base, it is the tool in the
 * world. `transform_point(p)` does so for a point.
 *
 * It takes 7 scalars where a 4×4 homogeneous matrix takes 16, and about half the multiplications to compose.
 * `to_transform4()` and `from_transform4()` convert for code that uses the matrix.
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/geometry.hpp" // Quaternion, Vec3, Transform4
#include "damp/matrix/colvec.hpp"

namespace damp {

/**
 * @brief Holds a translation in space, a Vec3 with names of its own.
 * @tparam T Scalar type (floating point)
 */
template<typename T = double>
struct Translation3 : Vec3<T> {
    using Base = Vec3<T>;
    using Base::Base; // inherit the ColVec constructors

    constexpr Translation3() = default;
    constexpr Translation3(T x, T y, T z) {
        (*this)[0] = x;
        (*this)[1] = y;
        (*this)[2] = z;
    }
    constexpr explicit Translation3(const Base& v) : Base(v) {}

    /** @brief Returns the distance to another translation. */
    [[nodiscard]] constexpr T distance(const Translation3& other) const {
        return (static_cast<const Base&>(*this) - static_cast<const Base&>(other)).norm();
    }
};

/**
 * @brief Holds a rigid-body pose, a translation and a unit quaternion.
 * @tparam T Scalar type (floating point)
 */
template<typename T = double>
struct Pose {
    Quaternion<T>   orientation{Quaternion<T>::identity()}; ///< From this frame's axes to the parent's, of norm 1
    Translation3<T> translation{};                          ///< This frame's origin in the parent

    /** @brief Returns the identity pose: the origin, with no rotation. */
    [[nodiscard]] static constexpr Pose identity() { return Pose{}; }

    /** @brief Composes two poses: `*this * rhs` places `rhs` in this pose's frame (see file note). */
    [[nodiscard]] constexpr Pose operator*(const Pose& rhs) const {
        const Vec3<T> rotated = orientation.rotate(static_cast<const Vec3<T>&>(rhs.translation));
        return Pose{
            .orientation = orientation * rhs.orientation,
            .translation = Translation3<T>(static_cast<const Vec3<T>&>(translation) + rotated),
        };
    }

    /** @brief Returns a point of this pose's local frame in the parent frame. */
    constexpr Vec3<T> transform_point(const Vec3<T>& p) const {
        return static_cast<const Vec3<T>&>(translation) + orientation.rotate(p);
    }

    /** @brief Returns the inverse pose (assumes a unit quaternion). */
    [[nodiscard]] constexpr Pose inverse() const {
        const Quaternion<T> q_inv = orientation.conjugate();
        return Pose{
            .orientation = q_inv,
            .translation = Translation3<T>(-q_inv.rotate(static_cast<const Vec3<T>&>(translation))),
        };
    }

    /** @brief Converts to a 4×4 homogeneous transform. */
    [[nodiscard]] constexpr Transform4<T> to_transform4() const {
        return Transform4<T>::from_quaternion_translation(orientation, static_cast<const Vec3<T>&>(translation));
    }

    /** @brief Converts from a 4×4 homogeneous transform. */
    [[nodiscard]] static constexpr Pose from_transform4(const Transform4<T>& tf) {
        const auto& [q, t] = tf.to_quaternion_translation(); // {Quaternion, Vec3}
        return {q, t};
    }

    /**
     * @brief Converts to another scalar type.
     * Designated initializers follow declaration order: orientation, then translation.
     */
    template<typename U>
    [[nodiscard]] constexpr Pose<U> as() const {
        static_assert(detail::member_count<Pose> == 2, "Pose: a member added here needs a line in as<U>()");
        return {
            .orientation = damp::as<U>(orientation),
            .translation = Translation3<U>{
                static_cast<U>(translation[0]),
                static_cast<U>(translation[1]),
                static_cast<U>(translation[2]),
            },
        };
    }
};

} // namespace damp

namespace damp::kinematics {

/**
 * @brief Holds where the end of a tool is to be and which way the tool points, with its turn about that direction left free.
 *
 * It is the target of a tool that is the same all round: a welding torch, a glue nozzle, a mill, or a drill. The tool
 * points along the z axis of an arm's last frame, out of the flange. SerialArm::inverse takes it in place of a Pose, and
 * trajectory::ToolPath gives one for each point of a seam.
 *
 * @tparam T Scalar type (floating point)
 */
template<typename T = double>
struct ToolAim {
    Vec3<T> point{};     ///< The tool's end, in the base frame
    Vec3<T> direction{}; ///< The way the tool points, in the base frame, of any length but 0

    /** @brief Converts to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr ToolAim<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace damp::kinematics
