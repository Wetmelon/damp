// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file geometry.hpp
 * @brief Holds 3-D rotations, as a `DCM`, a `Quaternion`, or `Euler` angles, and the homogeneous transform `Transform4`.
 *
 * Use these for an attitude: an estimator's orientation, a gimbal's command, or a robot's frames.
 * A `Quaternion` is the working type, four numbers that compose and renormalize cheaply, and the
 * attitude filters hold one. A `DCM` is the 3×3 rotation matrix, the cheapest way to rotate many
 * vectors. `Euler` angles are for people to read and write, not to integrate. Each converts to the
 * others, and every angle is in radians.
 *
 * @par Example
 * @code
 * constexpr EulerZYX<double> ypr{0.5, 0.1, -0.2};                       // yaw, pitch, and roll [rad]
 * constexpr auto q = Quaternion<double>::from_euler(ypr);
 * constexpr auto p = *Quaternion<double>::from_axis_angle(ColVec{0.0, 0.0, 1.0}, 0.3); // 0.3 rad about z
 * constexpr auto qp = q * p;                                            // p first, then q
 * constexpr auto v = qp.rotate(ColVec{1.0, 0.0, 0.0});                  // a body-frame vector in the parent frame
 * constexpr auto e = qp.to_euler();                                     // back to yaw, pitch, and roll
 * @endcode
 *
 * Conventions:
 *   - @ref damp::DCM and @ref damp::Quaternion are active rotations: R maps
 *     body-frame coordinates into the parent frame (R_pb), and the quaternion
 *     uses the Hamilton product. The aerospace / MATLAB® @c angle2dcm and
 *     @c quat2dcm "DCM" is the passive parent→body matrix, the transpose.
 *   - Euler angles are intrinsic sequences: `Euler<T, Order>{θ₁, θ₂, θ₃}` is a
 *     rotation θ₁ about the first axis, then θ₂ about the once-rotated second
 *     axis, then θ₃ about the twice-rotated third axis, so the matrix is the
 *     product of principal rotations in sequence order (`XYZ`: Rx(θ₁) Ry(θ₂) Rz(θ₃)).
 *   - `EulerZYX{ψ, θ, φ}` is aerospace yaw-pitch-roll, R = Rz(ψ) Ry(θ) Rx(φ).
 *     The same matrix is the URDF / ROS (REP 103) `rpy` and Craig's X-Y-Z
 *     fixed angles (roll about fixed X, then pitch about fixed Y, then yaw about
 *     fixed Z): load URDF `rpy="r p y"` as `EulerZYX{y, p, r}`.
 *   - `EulerXYZ` is the intrinsic X-Y′-Z″ (Cardan) sequence, scipy
 *     `from_euler('XYZ')`. It is a different rotation from URDF / ROS `rpy`.
 *
 * `EulerZYX<T>` and `EulerXYZ<T>` name the two common orders of `Euler<T, Order>`; `SO3<T>` is
 * `DCM<T>`, and `SE3<T>` is `Transform4<T>`. `Quatf`, `DCMf`, `SO3f`, `SE3f`, `Transform4f`,
 * `EulerZYXf`, `EulerXYZf`, and `Vec3f` fix the scalar to `float`, and the same names ending in `d`
 * to `double`. The vectors are `Vec3<T>`, which is `ColVec<3, T>`, and a `DCM` and a `Transform4`
 * are a `Mat3<T>` and a `Mat4<T>`, `Matrix<3, 3, T>` and `Matrix<4, 4, T>`, with every member of
 * `Matrix`.
 *
 * For a rigid-body pose, a position and an orientation, `Pose` holds a `Quaternion` and a
 * translation; it is in damp/kinematics/pose.hpp, which `control.hpp` does not include.
 * `Transform4` is the 4×4 homogeneous matrix, for DH parameters and for export.
 *
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017): the Hamilton
 *      product and active rotations, the convention used here
 * @see "Representing Attitude: Euler Angles, Unit Quaternions, and Rotation Vectors" (Diebel,
 *      2006): the passive attitude matrix, the transpose of a `DCM`
 */


#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

namespace detail {

/**
 * @brief The squared length of a rotation's @p axis, where the axis, the @p angle, and the floor
 *        @p eps can make one: every entry finite, the squared length finite and above eps², the angle
 *        finite, and eps finite and not negative; nothing otherwise
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<T> axis_norm2_of(const Vec3<T>& axis, T angle, T eps) {
    if (!damp::isfinite(axis[0]) || !damp::isfinite(axis[1]) || !damp::isfinite(axis[2]) || !damp::isfinite(angle) || !damp::finite_non_negative(eps)) {
        return damp::nullopt; // a NaN compares either way under -ffinite-math-only: tested on its bits
    }
    const T axis_norm2 = (axis[0] * axis[0]) + (axis[1] * axis[1]) + (axis[2] * axis[2]);
    if (!damp::isfinite(axis_norm2) || axis_norm2 <= (eps * eps)) {
        return damp::nullopt; // too short, or so long its square overflows T
    }
    return axis_norm2;
}

} // namespace detail

/**
 * @brief Names the axes of an intrinsic Euler sequence, in the order of its three rotations.
 *
 * Each rotation is about the axis as moved by the previous ones. `ZYX` is
 * aerospace yaw-pitch-roll and equals URDF / ROS `rpy`; `XYZ` is intrinsic
 * X-Y′-Z″, which is not URDF / ROS `rpy` (see the conventions of geometry.hpp).
 */
enum class EulerOrder {
    XYZ, ///< X, then Y′, then Z″: R = Rx Ry Rz (Cardan; scipy 'XYZ').
    ZYX, ///< Z, then Y′, then X″: yaw, pitch, and roll (aerospace; URDF / ROS rpy), R = Rz Ry Rx.
    ZXY, ///< Z, then X′, then Y″: R = Rz Rx Ry.
    YXZ, ///< Y, then X′, then Z″: R = Ry Rx Rz.
    YZX, ///< Y, then Z′, then X″: R = Ry Rz Rx.
    XZY, ///< X, then Z′, then Y″: R = Rx Rz Ry.
};

/**
 * @brief Holds a rotation as its unit axis and its angle, as `Quaternion::to_axis_angle` returns it.
 *
 * `const auto [axis, angle] = q.to_axis_angle();` reads both. By default it is no rotation.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct [[nodiscard]] AxisAngle {
    Vec3<T> axis{T{1}, T{0}, T{0}}; ///< Unit axis
    T       angle{};                ///< Angle about it [rad]
};

// Forward declarations
template<typename T>
struct Quaternion;

template<typename T>
struct DCM;

template<typename T, EulerOrder Order>
struct Euler;

/**
 * @brief Holds a 3×3 rotation matrix that maps body-frame coordinates into the parent frame.
 *
 * R·v maps a vector's body-frame coordinates to parent-frame coordinates, and
 * `rotate_z(θ)` rotates a vector by +θ about Z: an active rotation, an element of SO(3), with
 * every member of `Mat3`. This is the transpose of the
 * passive (parent→body) direction cosine matrix used in much aerospace text.
 *
 * @note Compare with MATLAB®'s eul2rotm(eul) and quat2rotm(quat), which give the same matrix;
 *       angle2dcm and quat2dcm give its transpose.
 * @tparam T Floating-point scalar
 */
template<typename T>
struct DCM : public Mat3<T> {

    static_assert(damp::is_floating_point_v<T>, "DCM element type must be floating point");

    /** @brief Makes the identity rotation. */
    constexpr DCM() : Mat3<T>(Mat3<T>::identity()) {}
    constexpr DCM(const DCM&) = default;
    constexpr DCM& operator=(const DCM&) = default;
    constexpr DCM(DCM&&) = default;
    constexpr DCM& operator=(DCM&&) = default;
    constexpr ~DCM() = default;

    /** @brief Makes a rotation of a `Mat3`'s entries as they are, unchecked. */
    constexpr explicit DCM(const Mat3<T>& m) : Mat3<T>(m) {}

    /** @brief Makes a rotation of its three rows, every entry given, unchecked. */
    template<size_t... Ns>
    constexpr DCM(const T (&... rows)[Ns]) : Mat3<T>(rows...) {}

    /** @brief Returns the identity rotation. */
    [[nodiscard]] static constexpr DCM identity() { return DCM{}; }

    /** @brief Returns the rotation by @p angle [rad] about X. */
    [[nodiscard]] static constexpr DCM rotate_x(T angle) {
        const auto [s, c] = damp::sincos(angle);
        return DCM{
            {T{1}, T{0}, T{0}},
            {T{0}, c, -s},
            {T{0}, s, c},
        };
    }

    /** @brief Returns the rotation by @p angle [rad] about Y. */
    [[nodiscard]] static constexpr DCM rotate_y(T angle) {
        const auto [s, c] = damp::sincos(angle);
        return DCM{
            {c, T{0}, s},
            {T{0}, T{1}, T{0}},
            {-s, T{0}, c},
        };
    }

    /** @brief Returns the rotation by @p angle [rad] about Z. */
    [[nodiscard]] static constexpr DCM rotate_z(T angle) {
        const auto [s, c] = damp::sincos(angle);
        return DCM{
            {c, -s, T{0}},
            {s, c, T{0}},
            {T{0}, T{0}, T{1}},
        };
    }

    /** @brief Composes two rotations, R·R_rhs: @p rhs first, then this one. */
    [[nodiscard]] constexpr DCM operator*(const DCM& rhs) const {
        return DCM(static_cast<const Mat3<T>&>(*this) * static_cast<const Mat3<T>&>(rhs));
    }

    /** @brief Composes @p rhs into this rotation in place, R ← R·R_rhs. */
    constexpr DCM& operator*=(const DCM& rhs) {
        return *this = *this * rhs;
    }

    /** @brief Rotates a 3-vector, R·v: its body-frame coordinates into the parent frame. */
    constexpr Vec3<T> operator*(const Vec3<T>& v) const {
        return Vec3<T>(static_cast<const Mat3<T>&>(*this) * static_cast<const Matrix<3, 1, T>&>(v));
    }

    /** @brief Returns the transpose Rᵀ, the inverse rotation where R is orthonormal. */
    [[nodiscard]] constexpr DCM transpose() const {
        return DCM(Mat3<T>::transpose());
    }

    /** @brief Returns the inverse rotation as the transpose Rᵀ, exact where R is orthonormal. */
    [[nodiscard]] constexpr DCM inverse() const {
        return transpose();
    }

    /** @brief Returns the rotation as its `Mat3`. */
    [[nodiscard]] constexpr const Mat3<T>& matrix() const { return *this; }
    /** @brief Returns the rotation as its `Mat3`, to write. */
    [[nodiscard]] constexpr Mat3<T>& matrix() { return *this; }

    /** @brief Returns the unit quaternion of this rotation, as `Quaternion::from_dcm` makes it, unchecked. */
    [[nodiscard]] constexpr Quaternion<T> to_quaternion() const;

    /** @brief Returns the Euler angles of this rotation in sequence @p Order, by default `ZYX`: yaw, pitch, and roll. */
    template<EulerOrder Order = EulerOrder::ZYX>
    [[nodiscard]] constexpr Euler<T, Order> to_euler() const;

    /** @brief Returns the rotation of Euler angles in sequence @p Order. */
    template<EulerOrder Order>
    [[nodiscard]] static constexpr DCM from_euler(const Euler<T, Order>& e);

    /** @brief Returns the rotation of a quaternion, normalized first. */
    [[nodiscard]] static constexpr DCM from_quaternion(const Quaternion<T>& q);

    /**
     * @brief Returns the rotation by @p angle about @p axis (Rodrigues's formula), or nothing for a zero axis.
     *
     * The axis is normalized internally, so any nonzero axis is valid — its
     * length carries no meaning and short axes (e.g. small rotation vectors
     * from iterative solvers) are kept. @p eps is an optional linear floor in
     * the caller's units (@f$ \|a\| \le \varepsilon @f$ rejected); the default 0
     * rejects only a zero axis.
     *
     * @param axis  Rotation axis (normalized internally)
     * @param angle Rotation angle [rad]
     * @param eps   Linear axis-length floor (default 0)
     * @return DCM, or nullopt if ‖axis‖ ≤ eps, or an entry of the axis, the angle, or eps is not finite
     */
    [[nodiscard]] static constexpr damp::optional<DCM> from_axis_angle(const Vec3<T>& axis, T angle, T eps = T{0}) {
        const auto axis_norm2 = detail::axis_norm2_of(axis, angle, eps);
        if (!axis_norm2) {
            return damp::nullopt;
        }
        T inv_axis_norm = T{1} / damp::sqrt(*axis_norm2);
        T ux = axis[0] * inv_axis_norm;
        T uy = axis[1] * inv_axis_norm;
        T uz = axis[2] * inv_axis_norm;

        const auto [s, c] = damp::sincos(angle);
        T t = T{1} - c;

        return DCM{
            {(t * ux * ux) + c, (t * ux * uy) - (s * uz), (t * ux * uz) + (s * uy)},
            {(t * ux * uy) + (s * uz), (t * uy * uy) + c, (t * uy * uz) - (s * ux)},
            {(t * ux * uz) - (s * uy), (t * uy * uz) + (s * ux), (t * uz * uz) + c},
        };
    }
};

/**
 * @brief Holds the three angles of an intrinsic Euler sequence @p Order, by default `ZYX`: yaw, pitch, and roll.
 *
 * The angles are `angle1`, `angle2`, and `angle3`, about the sequence's axes in turn. For `ZYX`
 * they are yaw, pitch, and roll, which `yaw()`, `pitch()`, and `roll()` name. For `XYZ` they are
 * the rotations about X, Y′, and Z″; this is not URDF / ROS `rpy`, which is
 * `EulerZYX{yaw, pitch, roll}`.
 *
 * @tparam T     Floating-point scalar
 * @tparam Order Intrinsic rotation sequence
 */
template<typename T, EulerOrder Order = EulerOrder::ZYX>
struct Euler {

    static constexpr EulerOrder order = Order; ///< The sequence of the three rotations.

    T angle1{}; ///< First rotation about the sequence's first axis [rad]
    T angle2{}; ///< Second rotation [rad]
    T angle3{}; ///< Third rotation [rad]

    constexpr Euler() = default;
    /** @brief Makes the angles of the sequence's three rotations [rad]: yaw, pitch, and roll for `ZYX`. */
    constexpr Euler(T a1, T a2, T a3) : angle1(a1), angle2(a2), angle3(a3) {}
    constexpr Euler(const Euler&) = default;
    constexpr Euler& operator=(const Euler&) = default;
    constexpr Euler(Euler&&) = default;
    constexpr Euler& operator=(Euler&&) = default;
    constexpr ~Euler() = default;

    // --- ZYX (aerospace yaw-pitch-roll): angle1=yaw, angle2=pitch, angle3=roll ---

    /** @brief Returns the yaw [rad], `angle1` (ZYX only). */
    [[nodiscard]] constexpr T yaw() const
        requires(Order == EulerOrder::ZYX)
    { return angle1; }
    /** @brief Returns the yaw [rad], `angle1`, to write (ZYX only). */
    [[nodiscard]] constexpr T& yaw()
        requires(Order == EulerOrder::ZYX)
    { return angle1; }
    /** @brief Returns the pitch [rad], `angle2` (ZYX only). */
    [[nodiscard]] constexpr T pitch() const
        requires(Order == EulerOrder::ZYX)
    { return angle2; }
    /** @brief Returns the pitch [rad], `angle2`, to write (ZYX only). */
    [[nodiscard]] constexpr T& pitch()
        requires(Order == EulerOrder::ZYX)
    { return angle2; }
    /** @brief Returns the roll [rad], `angle3` (ZYX only). */
    [[nodiscard]] constexpr T roll() const
        requires(Order == EulerOrder::ZYX)
    { return angle3; }
    /** @brief Returns the roll [rad], `angle3`, to write (ZYX only). */
    [[nodiscard]] constexpr T& roll()
        requires(Order == EulerOrder::ZYX)
    { return angle3; }

    /** @brief Returns the rotation matrix, the product of the three rotations in sequence order. */
    [[nodiscard]] constexpr DCM<T> to_dcm() const {
        if constexpr (Order == EulerOrder::ZYX) {
            return DCM<T>::rotate_z(angle1) * DCM<T>::rotate_y(angle2) * DCM<T>::rotate_x(angle3);
        } else if constexpr (Order == EulerOrder::XYZ) {
            return DCM<T>::rotate_x(angle1) * DCM<T>::rotate_y(angle2) * DCM<T>::rotate_z(angle3);
        } else if constexpr (Order == EulerOrder::ZXY) {
            return DCM<T>::rotate_z(angle1) * DCM<T>::rotate_x(angle2) * DCM<T>::rotate_y(angle3);
        } else if constexpr (Order == EulerOrder::YXZ) {
            return DCM<T>::rotate_y(angle1) * DCM<T>::rotate_x(angle2) * DCM<T>::rotate_z(angle3);
        } else if constexpr (Order == EulerOrder::YZX) {
            return DCM<T>::rotate_y(angle1) * DCM<T>::rotate_z(angle2) * DCM<T>::rotate_x(angle3);
        } else if constexpr (Order == EulerOrder::XZY) {
            return DCM<T>::rotate_x(angle1) * DCM<T>::rotate_z(angle2) * DCM<T>::rotate_y(angle3);
        }
    }

    /** @brief Returns the unit quaternion of these angles, through their `DCM`. */
    [[nodiscard]] constexpr Quaternion<T> to_quaternion() const;

    /**
     * @brief Returns the Euler angles in sequence @p Order of a rotation matrix.
     *
     * One Tait–Bryan formula for all six sequences. With axes (i, j, k) and
     * s = +1 for a cyclic order (XYZ, YZX, ZXY), −1 otherwise:
     * @f$ \theta_2 = \operatorname{atan2}(s R_{ik}, \sqrt{R_{jk}^2 + R_{kk}^2}) @f$
     * (no asin cancellation near ±π/2) and
     * @f$ \theta_3 = \operatorname{atan2}(-s R_{ij}, R_{ii}) @f$. θ₁ is then
     * solved from column j of @f$ R\,R_k(\theta_3)^T = R_i(\theta_1) R_j(\theta_2) @f$:
     * @f$ \theta_1 = \operatorname{atan2}(s(c_3 R_{kj} + s\,s_3 R_{ki}),\; c_3 R_{jj} + s\,s_3 R_{ji}) @f$.
     * Near gimbal lock θ₃ comes from entries of size cos θ₂ and carries their
     * rounding error, but θ₁ absorbs that error, so the angles reproduce R to
     * rounding at every pitch. At lock (cos θ₂ ≤ ε) θ₃ is set to 0.
     */
    [[nodiscard]] static constexpr Euler from_dcm(const DCM<T>& R) {
        constexpr auto   axes = euler_axes();
        constexpr size_t i = axes[0];
        constexpr size_t j = axes[1];
        constexpr size_t k = axes[2];
        constexpr T      s = ((j == (i + 1) % 3) ? T{1} : T{-1}); // cyclic order

        const T cos2 = detail::plain_hypot(R(j, k), R(k, k));
        const T a2 = damp::atan2(s * R(i, k), cos2);
        const T a3 = (cos2 > damp::eps<T>()) ? damp::atan2(-s * R(i, j), R(i, i)) : T{0};
        const auto [s3, c3] = damp::sincos(a3);
        const T a1 = damp::atan2(s * ((c3 * R(k, j)) + (s * s3 * R(k, i))), (c3 * R(j, j)) + (s * s3 * R(j, i)));
        return Euler{a1, a2, a3};
    }

    /** @brief Returns the axis of each of the three rotations in @p Order: 0 for X, 1 for Y, and 2 for Z. */
    [[nodiscard]] static constexpr damp::array<size_t, 3> euler_axes() {
        switch (Order) {
            case EulerOrder::XYZ:
                return {0, 1, 2};
            case EulerOrder::ZYX:
                return {2, 1, 0};
            case EulerOrder::ZXY:
                return {2, 0, 1};
            case EulerOrder::YXZ:
                return {1, 0, 2};
            case EulerOrder::YZX:
                return {1, 2, 0};
            default: // XZY
                return {0, 2, 1};
        }
    }

    /** @brief Returns the Euler angles in sequence @p Order of a quaternion, through its `DCM`. */
    [[nodiscard]] static constexpr Euler from_quaternion(const Quaternion<T>& q);
};

/** @brief Names the aerospace yaw, pitch, and roll (ψ, θ, φ), R = Rz(ψ) Ry(θ) Rx(φ); also URDF / ROS rpy as {y, p, r}. */
template<typename T>
using EulerZYX = Euler<T, EulerOrder::ZYX>;

/** @brief Names the intrinsic X-Y′-Z″ angles, R = Rx(θ₁) Ry(θ₂) Rz(θ₃); not URDF / ROS rpy, which is `EulerZYX`. */
template<typename T>
using EulerXYZ = Euler<T, EulerOrder::XYZ>;

/**
 * @brief Holds a rotation as a unit quaternion (w, x, y, z), composed by the Hamilton product.
 *
 * Stored as a 4×1 matrix with the scalar part `w` first. It rotates body-frame coordinates into
 * the parent frame, as a `DCM` does: `to_dcm()` gives the matrix R with `q.rotate(v) = R v`.
 * For an orientation and a position together, see `Pose` in damp/kinematics/pose.hpp.
 *
 * @note Compare with MATLAB®'s quat2rotm(quat), which gives the same matrix; quat2dcm gives its
 *       transpose.
 *
 * @tparam T Floating-point scalar
 */
template<typename T>
struct Quaternion : public Matrix<4, 1, T> {
    static_assert(damp::is_floating_point_v<T>, "Quaternion element type must be floating point");

    // ---- parts --------------------------------------------------------------------------

    /** @brief Returns the scalar (real) part w, to write. */
    constexpr T& w() { return this->data_[0]; }
    /** @brief Returns the scalar (real) part w. */
    constexpr const T& w() const { return this->data_[0]; }
    /** @brief Returns the vector part's x, to write. */
    constexpr T& x() { return this->data_[1]; }
    /** @brief Returns the vector part's x. */
    constexpr const T& x() const { return this->data_[1]; }
    /** @brief Returns the vector part's y, to write. */
    constexpr T& y() { return this->data_[2]; }
    /** @brief Returns the vector part's y. */
    constexpr const T& y() const { return this->data_[2]; }
    /** @brief Returns the vector part's z, to write. */
    constexpr T& z() { return this->data_[3]; }
    /** @brief Returns the vector part's z. */
    constexpr const T& z() const { return this->data_[3]; }

    // ---- construction -------------------------------------------------------------------

    /** @brief Makes the identity quaternion (1, 0, 0, 0). */
    constexpr Quaternion() : Matrix<4, 1, T>() { w() = T{1}; }
    constexpr Quaternion(const Quaternion&) = default;
    constexpr Quaternion& operator=(const Quaternion&) = default;
    constexpr Quaternion(Quaternion&&) = default;
    constexpr Quaternion& operator=(Quaternion&&) = default;
    constexpr ~Quaternion() = default;

    /** @brief Makes the quaternion (w, x, y, z) as given: call `normalized()` where it is not of unit norm. */
    constexpr Quaternion(T w_, T x_, T y_, T z_) : Matrix<4, 1, T>() {
        w() = w_;
        x() = x_;
        y() = y_;
        z() = z_;
    }

    /** @brief Converts a quaternion of another scalar type. */
    template<typename U>
    constexpr explicit Quaternion(const Quaternion<U>& other) : Matrix<4, 1, T>(other) {}

    /** @brief Makes a quaternion of a 4×1 matrix's entries, as (w, x, y, z). */
    template<typename U>
    constexpr explicit Quaternion(const Matrix<4, 1, U>& other) : Matrix<4, 1, T>(other) {}

    /** @brief Assigns a 4×1 matrix's entries, as (w, x, y, z). */
    template<typename U>
    constexpr Quaternion& operator=(const Matrix<4, 1, U>& other) {
        Matrix<4, 1, T>::operator=(other);
        return *this;
    }

    /** @brief Returns the same quaternion in another scalar type @p U. */
    template<typename U>
    [[nodiscard]] constexpr Quaternion<U> as() const {
        return Quaternion<U>{*this};
    }

    /** @brief Returns the identity, no rotation. */
    [[nodiscard]] static constexpr Quaternion identity() { return Quaternion{T{1}, T{0}, T{0}, T{0}}; }

    // ---- norm and inverse ---------------------------------------------------------------

    /** @brief Returns the squared norm ‖q‖². */
    [[nodiscard]] constexpr T norm_squared() const { return (w() * w()) + (x() * x()) + (y() * y()) + (z() * z()); }
    /** @brief Returns the norm ‖q‖. */
    [[nodiscard]] constexpr T norm() const { return damp::sqrt(norm_squared()); }

    /**
     * @brief Returns q scaled to unit norm, or nothing for q = 0.
     *
     * Direction is defined for any nonzero q, so only a zero (or underflowed)
     * squared norm is rejected — the result does not depend on q's scale.
     */
    [[nodiscard]] constexpr damp::optional<Quaternion> normalized_safe() const {
        const T n2 = norm_squared();
        if (n2 <= T{0}) {
            return damp::nullopt;
        }
        const T inv_n = T{1} / damp::sqrt(n2);
        return Quaternion{w() * inv_n, x() * inv_n, y() * inv_n, z() * inv_n};
    }

    /**
     * @brief Scales q to unit norm in place.
     * @return false for q = 0, which is left unchanged
     */
    constexpr bool normalize_in_place() {
        const auto n = normalized_safe();
        if (!n) {
            return false;
        }
        *this = *n;
        return true;
    }

    /** @brief Returns q scaled to unit norm, or q unchanged for q = 0. */
    [[nodiscard]] constexpr Quaternion normalized() const { return normalized_safe().value_or(*this); }

    /** @brief Returns the conjugate (w, −x, −y, −z), the inverse rotation for a unit quaternion. */
    [[nodiscard]] constexpr Quaternion conjugate() const { return Quaternion{w(), -x(), -y(), -z()}; }

    /**
     * @brief Returns the inverse q⁻¹ = q̄ / ‖q‖², or nothing for q = 0.
     * @return Inverse, or nullopt if q = 0
     */
    [[nodiscard]] constexpr damp::optional<Quaternion> inverse() const {
        const T n2 = norm_squared();
        if (n2 <= T{0}) {
            return damp::nullopt;
        }
        const T inv_n2 = T{1} / n2; // one division, four uses: kept as one on every compiler
        return Quaternion{w() * inv_n2, -x() * inv_n2, -y() * inv_n2, -z() * inv_n2};
    }

    // ---- products -----------------------------------------------------------------------

    /** @brief Composes two rotations by the Hamilton product q ⊗ p: @p rhs first, then this one. */
    [[nodiscard]] constexpr Quaternion operator*(const Quaternion& rhs) const {
        return Quaternion{
            (w() * rhs.w()) - (x() * rhs.x()) - (y() * rhs.y()) - (z() * rhs.z()),
            (w() * rhs.x()) + (x() * rhs.w()) + (y() * rhs.z()) - (z() * rhs.y()),
            (w() * rhs.y()) - (x() * rhs.z()) + (y() * rhs.w()) + (z() * rhs.x()),
            (w() * rhs.z()) + (x() * rhs.y()) - (y() * rhs.x()) + (z() * rhs.w()),
        };
    }

    /** @brief Composes @p rhs into this rotation in place, q ← q ⊗ p. */
    constexpr Quaternion& operator*=(const Quaternion& rhs) {
        return *this = (*this) * rhs;
    }

    /** @brief Scales all four components by @p scalar. */
    [[nodiscard]] constexpr Quaternion operator*(T scalar) const {
        return Quaternion{w() * scalar, x() * scalar, y() * scalar, z() * scalar};
    }

    /** @brief Divides all four components by @p scalar: one division, its reciprocal scaling the four. */
    [[nodiscard]] constexpr Quaternion operator/(T scalar) const {
        const T inv = T{1} / scalar; // clang on 32-bit ARM and GCC at -Os run four divisions for four quotients
        return Quaternion{w() * inv, x() * inv, y() * inv, z() * inv};
    }

    // ---- rotation and conversions -------------------------------------------------------

    /** @brief Rotates a 3-vector, q v q̄: its body-frame coordinates into the parent frame (q of unit norm). */
    constexpr Vec3<T> rotate(const Vec3<T>& v) const {
        const Vec3<T> qv{x(), y(), z()};
        const T       t0 = T{2} * ((qv[1] * v[2]) - (qv[2] * v[1]));
        const T       t1 = T{2} * ((qv[2] * v[0]) - (qv[0] * v[2]));
        const T       t2 = T{2} * ((qv[0] * v[1]) - (qv[1] * v[0]));
        return Vec3<T>{
            v[0] + (w() * t0) + ((qv[1] * t2) - (qv[2] * t1)),
            v[1] + (w() * t1) + ((qv[2] * t0) - (qv[0] * t2)),
            v[2] + (w() * t2) + ((qv[0] * t1) - (qv[1] * t0)),
        };
    }

    /** @brief Returns the rotation matrix of q, normalized first. */
    [[nodiscard]] constexpr DCM<T> to_dcm() const {
        const Quaternion qn = normalized();

        const T ww = qn.w();
        const T xx = qn.x();
        const T yy = qn.y();
        const T zz = qn.z();

        return DCM<T>{
            {T{1} - (T{2} * ((yy * yy) + (zz * zz))), T{2} * ((xx * yy) - (zz * ww)), T{2} * ((xx * zz) + (yy * ww))},
            {T{2} * ((xx * yy) + (zz * ww)), T{1} - (T{2} * ((xx * xx) + (zz * zz))), T{2} * ((yy * zz) - (xx * ww))},
            {T{2} * ((xx * zz) - (yy * ww)), T{2} * ((yy * zz) + (xx * ww)), T{1} - (T{2} * ((xx * xx) + (yy * yy)))},
        };
    }

    /** @brief Returns the Euler angles of q in sequence @p Order, by default `ZYX`: yaw, pitch, and roll. */
    template<EulerOrder Order = EulerOrder::ZYX>
    [[nodiscard]] constexpr Euler<T, Order> to_euler() const {
        return Euler<T, Order>::from_dcm(to_dcm());
    }

    /**
     * @brief Returns the unit quaternion of a rotation matrix.
     *
     * Shepperd's method: it solves first for a component that cannot be small, w where the trace
     * is positive, else the one of the largest diagonal entry. The chosen branch has radicand s² ≥ 1 for any finite 3×3 input, so no
     * tolerance is needed and the result is always a unit quaternion. @p R is
     * not validated: a matrix that is not a rotation (reflection, scaled,
     * sheared) gives some unit quaternion with no defined relation to it.
     *
     * @param R Rotation matrix (precondition: orthonormal, det = +1)
     * @return Unit quaternion of @p R
     * @see "Quaternion from Rotation Matrix" (Shepperd, 1978)
     */
    [[nodiscard]] static constexpr Quaternion from_dcm(const DCM<T>& R) {
        const T half = static_cast<T>(0.5);
        const T trace = R(0, 0) + R(1, 1) + R(2, 2);
        if (trace > T{0}) {
            const T s = damp::sqrt(trace + T{1});
            const T inv_s = half / s;
            return Quaternion{
                half * s,
                (R(2, 1) - R(1, 2)) * inv_s,
                (R(0, 2) - R(2, 0)) * inv_s,
                (R(1, 0) - R(0, 1)) * inv_s,
            }
                .normalized();
        }
        if (R(0, 0) > R(1, 1) && R(0, 0) > R(2, 2)) {
            const T s = damp::sqrt(T{1} + R(0, 0) - R(1, 1) - R(2, 2));
            const T inv_s = half / s;
            return Quaternion{
                (R(2, 1) - R(1, 2)) * inv_s,
                half * s,
                (R(0, 1) + R(1, 0)) * inv_s,
                (R(0, 2) + R(2, 0)) * inv_s,
            }
                .normalized();
        }
        if (R(1, 1) > R(2, 2)) {
            const T s = damp::sqrt(T{1} + R(1, 1) - R(0, 0) - R(2, 2));
            const T inv_s = half / s;
            return Quaternion{
                (R(0, 2) - R(2, 0)) * inv_s,
                (R(0, 1) + R(1, 0)) * inv_s,
                half * s,
                (R(1, 2) + R(2, 1)) * inv_s,
            }
                .normalized();
        }
        const T s = damp::sqrt(T{1} + R(2, 2) - R(0, 0) - R(1, 1));
        const T inv_s = half / s;
        return Quaternion{
            (R(1, 0) - R(0, 1)) * inv_s,
            (R(0, 2) + R(2, 0)) * inv_s,
            (R(1, 2) + R(2, 1)) * inv_s,
            half * s,
        }
            .normalized();
    }

    /** @brief Returns the unit quaternion of Euler angles, through their `DCM`. */
    template<EulerOrder Order>
    [[nodiscard]] static constexpr Quaternion from_euler(const Euler<T, Order>& e) {
        return from_dcm(e.to_dcm());
    }

    /**
     * @brief Returns the unit quaternion of the rotation by @p angle about @p axis, or nothing for a zero axis.
     *
     * The axis is taken as `DCM::from_axis_angle` takes it: any nonzero axis is
     * valid, and @p eps is an optional floor on its length (default 0: only a zero axis is refused).
     *
     * @param axis  Rotation axis (normalized internally)
     * @param angle Rotation angle [rad]
     * @param eps   Linear axis-length floor (default 0)
     * @return Unit quaternion, or nullopt if ‖axis‖ ≤ eps, or an entry of the axis, the angle, or eps is not finite
     */
    [[nodiscard]] static constexpr damp::optional<Quaternion> from_axis_angle(const Vec3<T>& axis, T angle, T eps = T{0}) {
        const auto axis_norm2 = detail::axis_norm2_of(axis, angle, eps);
        if (!axis_norm2) {
            return damp::nullopt;
        }
        T inv_axis_norm = T{1} / damp::sqrt(*axis_norm2);
        T half = angle * static_cast<T>(0.5);
        const auto [s_half, c_half] = damp::sincos(half);
        T s = s_half * inv_axis_norm;
        return Quaternion{c_half, axis[0] * s, axis[1] * s, axis[2] * s};
    }

    /**
     * @brief Returns the rotation's unit axis and its angle, the inverse of `from_axis_angle`.
     *
     * The angle is in @f$ [0, \pi] @f$ via
     * @f$ 2 \operatorname{atan2}(\|v\|, w) @f$ (no prior normalize required).
     * @c q and @c -q are the same rotation; @c w is forced non-negative first.
     * Any nonzero vector part gives its own axis (so tiny rotations keep their
     * axis and angle); only an exactly zero vector part defaults the axis to
     * @f$ (1,0,0) @f$ with angle 0.
     */
    constexpr AxisAngle<T> to_axis_angle() const {
        // q and -q are the same rotation; canonicalize to w ≥ 0 so angle ∈ [0, π].
        T qw = w();
        T qx = x();
        T qy = y();
        T qz = z();
        if (qw < T{0}) {
            qw = -qw;
            qx = -qx;
            qy = -qy;
            qz = -qz;
        }
        T v2 = (qx * qx) + (qy * qy) + (qz * qz);
        if (v2 <= T{0}) {
            return {};
        }
        T vnorm = damp::sqrt(v2);
        T angle = T{2} * damp::atan2(vnorm, qw);
        T inv = T{1} / vnorm;
        return {Vec3<T>{qx * inv, qy * inv, qz * inv}, angle};
    }

    /**
     * @brief Returns the rotation vector, the axis times the angle [rad] (the log map).
     *
     * The inverse of the axis-angle construction: for a nonzero result r,
     * `from_axis_angle(r, ‖r‖)` is ±q, the same rotation. A zero result is the
     * identity rotation.
     */
    constexpr Vec3<T> log() const {
        auto [axis, angle] = to_axis_angle();
        return Vec3<T>{axis[0] * angle, axis[1] * angle, axis[2] * angle};
    }

    // ---- motion -------------------------------------------------------------------------

    /**
     * @brief Returns q advanced by body rates @p omega over @p dt, to first order: q ⊗ (1, ½ ω Δt), normalized.
     * @param omega Body angular rate [rad/s]
     * @param dt    Step [s]
     */
    [[nodiscard]] constexpr Quaternion integrate_body_rates(const Vec3<T>& omega, T dt) const {
        const T half_dt = dt * static_cast<T>(0.5);
        return ((*this) * Quaternion{T{1}, omega[0] * half_dt, omega[1] * half_dt, omega[2] * half_dt})
            .normalized();
    }

    /**
     * @brief Returns the rotation a fraction @p t of the way from @p a to @p b, the short way round (slerp).
     * @param a Start orientation
     * @param b End orientation
     * @param t Blend in [0,1] (clamped)
     */
    [[nodiscard]] static constexpr Quaternion slerp(const Quaternion& a, const Quaternion& b, T t) {
        T tt = t;
        if (tt < T{0}) {
            tt = T{0};
        }
        if (tt > T{1}) {
            tt = T{1};
        }

        T cos_theta = (a.w() * b.w()) + (a.x() * b.x()) + (a.y() * b.y()) + (a.z() * b.z());

        // Same hemisphere as a (shortest arc)
        const T bw = (cos_theta < T{0}) ? -b.w() : b.w();
        const T bx = (cos_theta < T{0}) ? -b.x() : b.x();
        const T by = (cos_theta < T{0}) ? -b.y() : b.y();
        const T bz = (cos_theta < T{0}) ? -b.z() : b.z();
        if (cos_theta < T{0}) {
            cos_theta = -cos_theta;
        }

        // The sin((1−t)θ)/sin θ weights stay accurate for small θ (an error in θ
        // from acos cancels in the ratio), so lerp is only needed where sin θ → 0.
        if (cos_theta > (T{1} - damp::eps<T>())) {
            return Quaternion{
                a.w() + (tt * (bw - a.w())),
                a.x() + (tt * (bx - a.x())),
                a.y() + (tt * (by - a.y())),
                a.z() + (tt * (bz - a.z())),
            }
                .normalized();
        }

        const T theta = damp::acos(cos_theta);
        const T sin_theta = damp::sin(theta);
        const T w1 = damp::sin((T{1} - tt) * theta) / sin_theta;
        const T w2 = damp::sin(tt * theta) / sin_theta;
        return Quaternion{
            (a.w() * w1) + (bw * w2),
            (a.x() * w1) + (bx * w2),
            (a.y() * w1) + (by * w2),
            (a.z() * w1) + (bz * w2),
        }
            .normalized();
    }
};

/**
 * @brief Scales all four components of a `Quaternion`, the scalar on the left.
 * @related Quaternion
 */
template<typename T>
[[nodiscard]] constexpr Quaternion<T> operator*(T scalar, const Quaternion<T>& q) {
    return q * scalar;
}

// Out-of-line members defined after all rotation types are complete.

template<typename T>
constexpr Quaternion<T> DCM<T>::to_quaternion() const {
    return Quaternion<T>::from_dcm(*this);
}

template<typename T>
template<EulerOrder Order>
constexpr Euler<T, Order> DCM<T>::to_euler() const {
    return Euler<T, Order>::from_dcm(*this);
}

template<typename T>
template<EulerOrder Order>
constexpr DCM<T> DCM<T>::from_euler(const Euler<T, Order>& e) {
    return e.to_dcm();
}

template<typename T>
constexpr DCM<T> DCM<T>::from_quaternion(const Quaternion<T>& q) {
    return q.to_dcm();
}

template<typename T, EulerOrder Order>
constexpr Quaternion<T> Euler<T, Order>::to_quaternion() const {
    return Quaternion<T>::from_euler(*this);
}

template<typename T, EulerOrder Order>
constexpr Euler<T, Order> Euler<T, Order>::from_quaternion(const Quaternion<T>& q) {
    return q.template to_euler<Order>();
}

/**
 * @brief Holds a rigid transform, a rotation and a translation, as a 4×4 homogeneous matrix.
 *
 * An element of SE(3), for DH parameters and for export, with every member of `Mat4`. To compose
 * poses, `Pose` in damp/kinematics/pose.hpp holds a `Quaternion` and a translation at about half the
 * cost, and converts with `Pose::to_transform4` and `Pose::from_transform4`.
 *
 * @tparam T Floating-point scalar
 */
template<typename T>
struct Transform4 : public Mat4<T> {

    static_assert(damp::is_floating_point_v<T>, "Transform4 element type must be floating point");

    /** @brief Makes the identity transform. */
    constexpr Transform4() : Mat4<T>(Mat4<T>::identity()) {}
    constexpr Transform4(const Transform4&) = default;
    constexpr Transform4& operator=(const Transform4&) = default;
    constexpr Transform4(Transform4&&) = default;
    constexpr Transform4& operator=(Transform4&&) = default;
    constexpr ~Transform4() = default;

    /** @brief Makes a transform of a `Mat4`'s entries as they are, unchecked. */
    constexpr explicit Transform4(const Mat4<T>& m) : Mat4<T>(m) {}

    /** @brief Makes a transform of its four rows, every entry given, unchecked. */
    template<size_t... Ns>
    constexpr Transform4(const T (&... rows)[Ns]) : Mat4<T>(rows...) {}

    /** @brief Returns the identity transform. */
    [[nodiscard]] static constexpr Transform4 identity() { return Transform4{}; }

    /** @brief Returns the transform of a rotation matrix and a translation. */
    [[nodiscard]] static constexpr Transform4 from_rotation_translation(const DCM<T>& R, const Vec3<T>& t) {
        return Transform4{
            {R(0, 0), R(0, 1), R(0, 2), t[0]},
            {R(1, 0), R(1, 1), R(1, 2), t[1]},
            {R(2, 0), R(2, 1), R(2, 2), t[2]},
            {T{0}, T{0}, T{0}, T{1}},
        };
    }

    /** @brief Returns the transform of a quaternion and a translation. */
    [[nodiscard]] static constexpr Transform4 from_quaternion_translation(const Quaternion<T>& q, const Vec3<T>& t) {
        return from_rotation_translation(q.to_dcm(), t);
    }

    /** @brief Returns the transform of Euler angles and a translation. */
    template<EulerOrder Order>
    [[nodiscard]] static constexpr Transform4 from_euler_translation(const Euler<T, Order>& e, const Vec3<T>& t) {
        return from_rotation_translation(e.to_dcm(), t);
    }

    /** @brief Returns the rotation, the upper-left 3×3 block, as a `DCM`. */
    [[nodiscard]] constexpr DCM<T> rotation() const {
        return DCM<T>{
            {this->data_[(0 * 4) + 0], this->data_[(0 * 4) + 1], this->data_[(0 * 4) + 2]},
            {this->data_[(1 * 4) + 0], this->data_[(1 * 4) + 1], this->data_[(1 * 4) + 2]},
            {this->data_[(2 * 4) + 0], this->data_[(2 * 4) + 1], this->data_[(2 * 4) + 2]},
        };
    }

    /** @brief Returns the translation, the last column's first three entries. */
    constexpr Vec3<T> translation() const {
        return Vec3<T>{this->data_[(0 * 4) + 3], this->data_[(1 * 4) + 3], this->data_[(2 * 4) + 3]};
    }

    /** @brief Composes two transforms, T·T_rhs: @p rhs first, then this one. */
    [[nodiscard]] constexpr Transform4 operator*(const Transform4& rhs) const {
        return Transform4(static_cast<const Mat4<T>&>(*this) * static_cast<const Mat4<T>&>(rhs));
    }

    /** @brief Composes @p rhs into this transform in place, T ← T·T_rhs. */
    constexpr Transform4& operator*=(const Transform4& rhs) {
        return *this = *this * rhs;
    }

    /** @brief Maps a point, R·p + t. */
    constexpr Vec3<T> transform_point(const Vec3<T>& p) const {
        return (rotation() * p) + translation();
    }

    /** @brief Maps a free vector, R·v, which the translation does not move. */
    constexpr Vec3<T> transform_vector(const Vec3<T>& v) const {
        return rotation() * v;
    }

    /**
     * @brief Returns the inverse of a rigid transform, [Rᵀ, −Rᵀt; 0 1].
     *
     * Formed from the blocks, with no 4×4 factorization. It returns an `optional`, as
     * `mat::inverse` does, which is never empty for finite input.
     */
    [[nodiscard]] constexpr damp::optional<Transform4> inverse() const {
        const DCM<T> Rt = rotation().transpose();
        return from_rotation_translation(Rt, -(Rt * translation()));
    }

    /** @brief Returns the rotation as a unit quaternion, and the translation. */
    [[nodiscard]] constexpr damp::pair<Quaternion<T>, Vec3<T>> to_quaternion_translation() const {
        return {rotation().to_quaternion(), translation()};
    }

    /** @brief Returns the rotation as Euler angles in sequence @p Order, by default `ZYX`, and the translation. */
    template<EulerOrder Order = EulerOrder::ZYX>
    [[nodiscard]] constexpr damp::pair<Euler<T, Order>, Vec3<T>> to_euler_translation() const {
        return {rotation().template to_euler<Order>(), translation()};
    }

    /** @brief Returns the transform as its `Mat4`. */
    [[nodiscard]] constexpr const Mat4<T>& matrix() const { return *this; }
    /** @brief Returns the transform as its `Mat4`, to write. */
    [[nodiscard]] constexpr Mat4<T>& matrix() { return *this; }
};

using Transform4f = Transform4<float>;  ///< @c Transform4 with @c float
using Transform4d = Transform4<double>; ///< @c Transform4 with @c double

/** @brief Names `Transform4` by its group, SE(3). */
template<typename T>
using SE3 = Transform4<T>;
using SE3f = Transform4<float>;  ///< @c SE3 with @c float
using SE3d = Transform4<double>; ///< @c SE3 with @c double

using Quatf = Quaternion<float>;  ///< @c Quaternion with @c float
using Quatd = Quaternion<double>; ///< @c Quaternion with @c double

using Vec3f = Vec3<float>;  ///< @c Vec3 with @c float
using Vec3d = Vec3<double>; ///< @c Vec3 with @c double

using DCMf = DCM<float>;  ///< @c DCM with @c float
using DCMd = DCM<double>; ///< @c DCM with @c double

/** @brief Names `DCM` by its group, SO(3). */
template<typename T>
using SO3 = DCM<T>;
using SO3f = DCM<float>;  ///< @c SO3 with @c float
using SO3d = DCM<double>; ///< @c SO3 with @c double

using EulerZYXf = EulerZYX<float>;  ///< Aerospace YPR, @c float
using EulerZYXd = EulerZYX<double>; ///< Aerospace YPR, @c double

using EulerXYZf = EulerXYZ<float>;  ///< Intrinsic X-Y′-Z″, @c float
using EulerXYZd = EulerXYZ<double>; ///< Intrinsic X-Y′-Z″, @c double

} // namespace damp
