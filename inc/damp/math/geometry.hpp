// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file geometry.hpp
 * @brief 3D rotations and homogeneous transforms: DCM, Quaternion, Euler, Transform4
 *
 * Working attitude types for estimation and robotics. Rigid-body pose
 * composition uses @c Quaternion + translation (@ref damp::Pose in @c pose.hpp);
 * @ref damp::Transform4 is retained for DH / homogeneous interop only.
 *
 * Conventions:
 *   - @ref damp::DCM and @ref damp::Quaternion are active rotations: R maps
 *     body-frame coordinates into the parent frame (R_pb), and the quaternion
 *     uses the Hamilton product. The aerospace / MATLAB® @c angle2dcm and
 *     @c quat2dcm "DCM" is the passive parent→body matrix, the transpose.
 *   - Euler angles are intrinsic sequences: Euler<T, Order>{θ₁, θ₂, θ₃} is a
 *     rotation θ₁ about the first axis, then θ₂ about the once-rotated second
 *     axis, then θ₃ about the twice-rotated third axis, so the matrix is the
 *     product of principal rotations in sequence order (`XYZ`: Rx(θ₁) Ry(θ₂) Rz(θ₃)).
 *   - @c EulerZYX{ψ, θ, φ} is aerospace yaw-pitch-roll, R = Rz(ψ) Ry(θ) Rx(φ).
 *     The same matrix is the URDF / ROS (REP 103) @c rpy and Craig's X-Y-Z
 *     fixed angles (roll about fixed X, then pitch about fixed Y, then yaw about
 *     fixed Z): load URDF @c rpy="r p y" as @c EulerZYX{y, p, r}.
 *   - @c EulerXYZ is the intrinsic X-Y′-Z″ (Cardan) sequence, scipy
 *     @c from_euler('XYZ'). It is a different rotation from URDF / ROS @c rpy.
 *
 * @see Solà et al., "Quaternion kinematics for the error-state Kalman filter" (2017)
 *      (Hamilton, active: the convention used here)
 * @see Diebel, "Representing Attitude: Euler Angles, Unit Quaternions, and Rotation Vectors" (2006)
 *      (uses the passive attitude matrix, the transpose of @ref damp::DCM)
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

// Forward declarations
template<typename T>
struct Quaternion;

template<typename T>
struct DCM;

template<typename T, EulerOrder Order>
struct Euler;

/**
 * @brief Rotation matrix, active body→parent (SO(3) wrapper over @ref Mat3)
 *
 * R v maps a vector's body-frame coordinates to parent-frame coordinates, and
 * @ref rotate_z(θ) rotates a vector by +θ about Z. This is the transpose of the
 * passive (parent→body) direction cosine matrix used in much aerospace text.
 *
 * @note Compare with MATLAB®'s eul2rotm / quat2rotm (same matrix); angle2dcm and
 *       quat2dcm return the transpose.
 * @tparam T Floating-point scalar
 */
template<typename T>
struct DCM : public Mat3<T> {

    static_assert(damp::is_floating_point_v<T>, "DCM element type must be floating point");

    constexpr DCM() : Mat3<T>(Mat3<T>::identity()) {}
    constexpr DCM(const DCM&) = default;
    constexpr DCM& operator=(const DCM&) = default;
    constexpr DCM(DCM&&) = default;
    constexpr DCM& operator=(DCM&&) = default;
    constexpr ~DCM() = default;

    /** @brief Construct from a raw @ref Mat3 (entries used as-is). */
    constexpr explicit DCM(const Mat3<T>& m) : Mat3<T>(m) {}

    /** @brief From its rows, every entry given (prvalue / RVO-friendly). */
    template<size_t... Ns>
    constexpr DCM(const T (&... rows)[Ns]) : Mat3<T>(rows...) {}

    /** @brief Identity rotation. */
    [[nodiscard]] static constexpr DCM identity() { return DCM{}; }

    /** @brief Principal-axis rotation about X by @p angle [rad]. */
    [[nodiscard]] static constexpr DCM rotate_x(T angle) {
        const auto [s, c] = damp::sincos(angle);
        return DCM{
            {T{1}, T{0}, T{0}},
            {T{0}, c, -s},
            {T{0}, s, c},
        };
    }

    /** @brief Principal-axis rotation about Y by @p angle [rad]. */
    [[nodiscard]] static constexpr DCM rotate_y(T angle) {
        const auto [s, c] = damp::sincos(angle);
        return DCM{
            {c, T{0}, s},
            {T{0}, T{1}, T{0}},
            {-s, T{0}, c},
        };
    }

    /** @brief Principal-axis rotation about Z by @p angle [rad]. */
    [[nodiscard]] static constexpr DCM rotate_z(T angle) {
        const auto [s, c] = damp::sincos(angle);
        return DCM{
            {c, -s, T{0}},
            {s, c, T{0}},
            {T{0}, T{0}, T{1}},
        };
    }

    /** @brief Compose rotations: R_this R_rhs. */
    [[nodiscard]] constexpr DCM operator*(const DCM& rhs) const {
        return DCM(static_cast<const Mat3<T>&>(*this) * static_cast<const Mat3<T>&>(rhs));
    }

    /** @brief In-place composition with @p rhs. */
    constexpr DCM& operator*=(const DCM& rhs) {
        return *this = *this * rhs;
    }

    /** @brief Rotate a 3-vector: R v. */
    [[nodiscard]] constexpr Vec3<T> operator*(const Vec3<T>& v) const {
        return Vec3<T>(static_cast<const Mat3<T>&>(*this) * static_cast<const Matrix<3, 1, T>&>(v));
    }

    /** @brief Matrix transpose (inverse when @c R is orthonormal). */
    [[nodiscard]] constexpr DCM transpose() const {
        return DCM(Mat3<T>::transpose());
    }

    /** @brief Inverse rotation (transpose for orthonormal @c R). */
    [[nodiscard]] constexpr DCM inverse() const {
        return transpose();
    }

    /** @brief Underlying @ref Mat3 view. */
    [[nodiscard]] constexpr const Mat3<T>& matrix() const { return *this; }
    /** @brief Underlying @ref Mat3 view (mutable). */
    [[nodiscard]] constexpr Mat3<T>& matrix() { return *this; }

    /** @brief Convert to a unit quaternion (see @ref Quaternion::from_dcm; not validated). */
    [[nodiscard]] constexpr Quaternion<T> to_quaternion() const;

    /** @brief Convert to Euler angles in sequence @p Order. */
    template<EulerOrder Order>
    [[nodiscard]] constexpr Euler<T, Order> to_euler() const;

    /** @brief Build from Euler angles in sequence @p Order. */
    template<EulerOrder Order>
    [[nodiscard]] static constexpr DCM from_euler(const Euler<T, Order>& e);

    /** @brief Build from a (unit) quaternion. */
    [[nodiscard]] static constexpr DCM from_quaternion(const Quaternion<T>& q);

    /**
     * @brief Rodrigues formula from axis-angle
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
 * @brief Intrinsic Euler angles for sequence @p Order (default @c ZYX aerospace YPR)
 *
 * Storage is @c angle1, @c angle2, @c angle3 along the sequence axes. For
 * `ZYX`: yaw/pitch/roll. For @c XYZ the angles are the rotations about X, Y′
 *, and Z″; this is not URDF / ROS @c rpy, which is @c EulerZYX{yaw, pitch, roll}.
 *
 * @tparam T     Floating-point scalar
 * @tparam Order Intrinsic rotation sequence
 */
template<typename T, EulerOrder Order = EulerOrder::ZYX>
struct Euler {

    static constexpr EulerOrder order = Order; ///< Compile-time sequence

    T angle1{}; ///< First rotation about the sequence's first axis [rad]
    T angle2{}; ///< Second rotation [rad]
    T angle3{}; ///< Third rotation [rad]

    constexpr Euler() = default;
    constexpr Euler(T a1, T a2, T a3) : angle1(a1), angle2(a2), angle3(a3) {}
    constexpr Euler(const Euler&) = default;
    constexpr Euler& operator=(const Euler&) = default;
    constexpr Euler(Euler&&) = default;
    constexpr Euler& operator=(Euler&&) = default;
    constexpr ~Euler() = default;

    // --- ZYX (aerospace yaw-pitch-roll): angle1=yaw, angle2=pitch, angle3=roll ---

    /** @brief Yaw (ZYX only) [rad]. */
    [[nodiscard]] constexpr T yaw() const
        requires(Order == EulerOrder::ZYX)
    { return angle1; }
    /** @brief Yaw (ZYX only) [rad], mutable. */
    [[nodiscard]] constexpr T& yaw()
        requires(Order == EulerOrder::ZYX)
    { return angle1; }
    /** @brief Pitch (ZYX only) [rad]. */
    [[nodiscard]] constexpr T pitch() const
        requires(Order == EulerOrder::ZYX)
    { return angle2; }
    /** @brief Pitch (ZYX only) [rad], mutable. */
    [[nodiscard]] constexpr T& pitch()
        requires(Order == EulerOrder::ZYX)
    { return angle2; }
    /** @brief Roll (ZYX only) [rad]. */
    [[nodiscard]] constexpr T roll() const
        requires(Order == EulerOrder::ZYX)
    { return angle3; }
    /** @brief Roll (ZYX only) [rad], mutable. */
    [[nodiscard]] constexpr T& roll()
        requires(Order == EulerOrder::ZYX)
    { return angle3; }

    /** @brief Compose principal rotations into a DCM for this sequence. */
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

    /** @brief Convert to a unit quaternion (via DCM). */
    [[nodiscard]] constexpr Quaternion<T> to_quaternion() const;

    /**
     * @brief Extract Euler angles from a DCM (sequence @p Order)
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

        const T cos2 = damp::hypot(R(j, k), R(k, k));
        const T a2 = damp::atan2(s * R(i, k), cos2);
        const T a3 = (cos2 > damp::eps<T>()) ? damp::atan2(-s * R(i, j), R(i, i)) : T{0};
        const auto [s3, c3] = damp::sincos(a3);
        const T a1 = damp::atan2(s * ((c3 * R(k, j)) + (s * s3 * R(k, i))), (c3 * R(j, j)) + (s * s3 * R(j, i)));
        return Euler{a1, a2, a3};
    }

    /** @brief Axis indices (0 = X, 1 = Y, 2 = Z) of the three rotations in @p Order. */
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

    /** @brief Build from a unit quaternion (via DCM). */
    [[nodiscard]] static constexpr Euler from_quaternion(const Quaternion<T>& q);
};

/** @brief Aerospace yaw-pitch-roll (ψ, θ, φ), R = Rz(ψ) Ry(θ) Rx(φ); also URDF / ROS rpy as {y, p, r}. */
template<typename T>
using EulerZYX = Euler<T, EulerOrder::ZYX>;

/** @brief Intrinsic X-Y′-Z″ angles, R = Rx(θ₁) Ry(θ₂) Rz(θ₃); not URDF / ROS rpy (that is @ref EulerZYX). */
template<typename T>
using EulerXYZ = Euler<T, EulerOrder::XYZ>;

/**
 * @brief Unit quaternion rotation (w, x, y, z) (Hamilton product)
 *
 * Stored as a 4×1 matrix with scalar part @c w first. Active body→parent
 * rotation, the same as @ref DCM. @ref to_dcm gives the matrix R with
 * @c q.rotate(v) = R v. Prefer @ref Pose for rigid-body frames; use this type
 * for pure orientation.
 *
 * @note Compare with MATLAB®'s quat2rotm (same matrix); quat2dcm returns the
 *       transpose.
 *
 * @tparam T Floating-point scalar
 */
template<typename T>
struct Quaternion : public Matrix<4, 1, T> {

    static_assert(damp::is_floating_point_v<T>, "Quaternion element type must be floating point");

    /** @brief Scalar (real) part. */
    constexpr T& w() { return this->data_[0]; }
    /** @brief Scalar (real) part. */
    constexpr const T& w() const { return this->data_[0]; }
    /** @brief Vector part x. */
    constexpr T& x() { return this->data_[1]; }
    /** @brief Vector part x. */
    constexpr const T& x() const { return this->data_[1]; }
    /** @brief Vector part y. */
    constexpr T& y() { return this->data_[2]; }
    /** @brief Vector part y. */
    constexpr const T& y() const { return this->data_[2]; }
    /** @brief Vector part z. */
    constexpr T& z() { return this->data_[3]; }
    /** @brief Vector part z. */
    constexpr const T& z() const { return this->data_[3]; }

    /** @brief Identity quaternion (1, 0, 0, 0). */
    constexpr Quaternion() : Matrix<4, 1, T>() { w() = T{1}; }
    constexpr Quaternion(const Quaternion&) = default;
    constexpr Quaternion& operator=(const Quaternion&) = default;
    constexpr Quaternion(Quaternion&&) = default;
    constexpr Quaternion& operator=(Quaternion&&) = default;
    constexpr ~Quaternion() = default;

    /** @brief Construct from components (w, x, y, z); call @ref normalized() if needed. */
    constexpr Quaternion(T w_, T x_, T y_, T z_) : Matrix<4, 1, T>() {
        w() = w_;
        x() = x_;
        y() = y_;
        z() = z_;
    }

    /** @brief Convert from another scalar precision. */
    template<typename U>
    constexpr explicit Quaternion(const Quaternion<U>& other) : Matrix<4, 1, T>(other) {}

    /** @brief Convert from a 4×1 matrix viewed as (w, x, y, z). */
    template<typename U>
    constexpr explicit Quaternion(const Matrix<4, 1, U>& other) : Matrix<4, 1, T>(other) {}

    /** @brief Assign from a 4×1 matrix viewed as (w, x, y, z). */
    template<typename U>
    constexpr Quaternion& operator=(const Matrix<4, 1, U>& other) {
        Matrix<4, 1, T>::operator=(other);
        return *this;
    }

    /** @brief The same quaternion in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr Quaternion<U> as() const {
        return Quaternion<U>{*this};
    }

    /** @brief Identity (no rotation). */
    [[nodiscard]] static constexpr Quaternion identity() { return Quaternion{T{1}, T{0}, T{0}, T{0}}; }

    /** @brief Squared Euclidean norm ‖q‖². */
    [[nodiscard]] constexpr T norm_squared() const { return (w() * w()) + (x() * x()) + (y() * y()) + (z() * z()); }
    /** @brief Euclidean norm ‖q‖. */
    [[nodiscard]] constexpr T norm() const { return damp::sqrt(norm_squared()); }

    /**
     * @brief Unit quaternion, or nullopt if q = 0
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
     * @brief Normalize in place
     * @return false if q = 0 (left unchanged)
     */
    constexpr bool normalize_in_place() {
        const auto n = normalized_safe();
        if (!n) {
            return false;
        }
        *this = *n;
        return true;
    }

    /** @brief Unit quaternion, or @c *this unchanged if q = 0. */
    [[nodiscard]] constexpr Quaternion normalized() const { return normalized_safe().value_or(*this); }

    /** @brief Conjugate (w, −x, −y, −z) (inverse for unit quaternions). */
    [[nodiscard]] constexpr Quaternion conjugate() const { return Quaternion{w(), -x(), -y(), -z()}; }

    /**
     * @brief Multiplicative inverse q⁻¹ = q̄ / ‖q‖²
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

    /** @brief In-place Hamilton product. */
    constexpr Quaternion& operator*=(const Quaternion& rhs) {
        return *this = (*this) * rhs;
    }

    /** @brief Scale all components. */
    [[nodiscard]] constexpr Quaternion operator*(T scalar) const {
        return Quaternion{w() * scalar, x() * scalar, y() * scalar, z() * scalar};
    }

    /**
     * @brief Divide all components by a scalar: one division, its reciprocal scaling the four
     *        (clang on 32-bit ARM and GCC at -Os run four divisions for four quotients)
     */
    [[nodiscard]] constexpr Quaternion operator/(T scalar) const {
        const T inv = T{1} / scalar;
        return Quaternion{w() * inv, x() * inv, y() * inv, z() * inv};
    }

    /** @brief Rotate a 3-vector by this orientation (sandwich q v q̄; assumes a unit quaternion). */
    [[nodiscard]] constexpr Vec3<T> rotate(const Vec3<T>& v) const {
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

    /** @brief Convert to a DCM (normalizes first). */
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

    /** @brief Convert to Euler angles (default aerospace @c ZYX). */
    template<EulerOrder Order = EulerOrder::ZYX>
    [[nodiscard]] constexpr Euler<T, Order> to_euler() const {
        return Euler<T, Order>::from_dcm(to_dcm());
    }

    /**
     * @brief Build a unit quaternion from a DCM (Shepperd / largest-component branch)
     *
     * The chosen branch has radicand s² ≥ 1 for any finite 3×3 input, so no
     * tolerance is needed and the result is always a unit quaternion. @p R is
     * not validated: a matrix that is not a rotation (reflection, scaled,
     * sheared) gives some unit quaternion with no defined relation to it.
     *
     * @param R Rotation matrix (precondition: orthonormal, det = +1)
     * @return Unit quaternion of @p R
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
     * @brief Axis-angle extraction (inverse of @ref from_axis_angle)
     *
     * Returns a unit axis and angle in @f$ [0, \pi] @f$ via
     * @f$ 2 \operatorname{atan2}(\|v\|, w) @f$ (no prior normalize required).
     * @c q and @c -q are the same rotation; @c w is forced non-negative first.
     * Any nonzero vector part gives its own axis (so tiny rotations keep their
     * axis and angle); only an exactly zero vector part defaults the axis to
     * @f$ (1,0,0) @f$ with angle 0.
     */
    [[nodiscard]] constexpr damp::pair<Vec3<T>, T> to_axis_angle() const {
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
            return {Vec3<T>{T{1}, T{0}, T{0}}, T{0}};
        }
        T vnorm = damp::sqrt(v2);
        T angle = T{2} * damp::atan2(vnorm, qw);
        T inv = T{1} / vnorm;
        return {Vec3<T>{qx * inv, qy * inv, qz * inv}, angle};
    }

    /**
     * @brief Log map to a rotation vector (axis · angle) [rad]
     *
     * Inverse of the axis-angle construction: for a nonzero result r,
     * @c from_axis_angle(r, ‖r‖) is ±q (same rotation). A zero result is the
     * identity rotation.
     */
    [[nodiscard]] constexpr Vec3<T> log() const {
        auto [axis, angle] = to_axis_angle();
        return Vec3<T>{axis[0] * angle, axis[1] * angle, axis[2] * angle};
    }

    /**
     * @brief First-order body-rate integration: q ← q ⊗ (1, ½ ω Δt)
     * @param omega Body angular rate [rad/s]
     * @param dt    Step [s]
     */
    [[nodiscard]] constexpr Quaternion integrate_body_rates(const Vec3<T>& omega, T dt) const {
        const T half_dt = dt * static_cast<T>(0.5);
        return ((*this) * Quaternion{T{1}, omega[0] * half_dt, omega[1] * half_dt, omega[2] * half_dt})
            .normalized();
    }

    /**
     * @brief Spherical linear interpolation on the unit sphere (shortest arc)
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
 * @brief Left scalar multiply for @ref Quaternion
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
 * @brief 4×4 homogeneous transform (SE(3) interop / DH export)
 *
 * Not the working pose representation — use @ref Pose (@c Quaternion + translation)
 * for composition. Convert with @c Pose::to_transform4 / @c Pose::from_transform4.
 *
 * @tparam T Floating-point scalar
 */
template<typename T>
struct Transform4 : public Mat4<T> {

    static_assert(damp::is_floating_point_v<T>, "Transform4 element type must be floating point");

    constexpr Transform4() : Mat4<T>(Mat4<T>::identity()) {}
    constexpr Transform4(const Transform4&) = default;
    constexpr Transform4& operator=(const Transform4&) = default;
    constexpr Transform4(Transform4&&) = default;
    constexpr Transform4& operator=(Transform4&&) = default;
    constexpr ~Transform4() = default;

    /** @brief Construct from a raw @ref Mat4. */
    constexpr explicit Transform4(const Mat4<T>& m) : Mat4<T>(m) {}

    /** @brief From its rows, every entry given (prvalue / RVO-friendly). */
    template<size_t... Ns>
    constexpr Transform4(const T (&... rows)[Ns]) : Mat4<T>(rows...) {}

    /** @brief Identity transform. */
    [[nodiscard]] static constexpr Transform4 identity() { return Transform4{}; }

    /** @brief Build from rotation matrix and translation. */
    [[nodiscard]] static constexpr Transform4 from_rotation_translation(const DCM<T>& R, const Vec3<T>& t) {
        return Transform4{
            {R(0, 0), R(0, 1), R(0, 2), t[0]},
            {R(1, 0), R(1, 1), R(1, 2), t[1]},
            {R(2, 0), R(2, 1), R(2, 2), t[2]},
            {T{0}, T{0}, T{0}, T{1}},
        };
    }

    /** @brief Build from quaternion orientation and translation. */
    [[nodiscard]] static constexpr Transform4 from_quaternion_translation(const Quaternion<T>& q, const Vec3<T>& t) {
        return from_rotation_translation(q.to_dcm(), t);
    }

    /** @brief Build from Euler orientation and translation. */
    template<EulerOrder Order>
    [[nodiscard]] static constexpr Transform4 from_euler_translation(const Euler<T, Order>& e, const Vec3<T>& t) {
        return from_rotation_translation(e.to_dcm(), t);
    }

    /** @brief Upper-left 3×3 rotation block as a @ref DCM. */
    [[nodiscard]] constexpr DCM<T> rotation() const {
        return DCM<T>{
            {this->data_[(0 * 4) + 0], this->data_[(0 * 4) + 1], this->data_[(0 * 4) + 2]},
            {this->data_[(1 * 4) + 0], this->data_[(1 * 4) + 1], this->data_[(1 * 4) + 2]},
            {this->data_[(2 * 4) + 0], this->data_[(2 * 4) + 1], this->data_[(2 * 4) + 2]},
        };
    }

    /** @brief Translation column (t_x, t_y, t_z). */
    [[nodiscard]] constexpr Vec3<T> translation() const {
        return Vec3<T>{this->data_[(0 * 4) + 3], this->data_[(1 * 4) + 3], this->data_[(2 * 4) + 3]};
    }

    /** @brief Compose transforms: T_this T_rhs. */
    [[nodiscard]] constexpr Transform4 operator*(const Transform4& rhs) const {
        return Transform4(static_cast<const Mat4<T>&>(*this) * static_cast<const Mat4<T>&>(rhs));
    }

    /** @brief In-place composition with @p rhs. */
    constexpr Transform4& operator*=(const Transform4& rhs) {
        return *this = *this * rhs;
    }

    /** @brief Map a point with rotation and translation: R p + t. */
    [[nodiscard]] constexpr Vec3<T> transform_point(const Vec3<T>& p) const {
        return (rotation() * p) + translation();
    }

    /** @brief Map a free vector (rotation only; no translation). */
    [[nodiscard]] constexpr Vec3<T> transform_vector(const Vec3<T>& v) const {
        return rotation() * v;
    }

    /**
     * @brief Rigid inverse [R t; 0 1]⁻¹ = [Rᵀ, −Rᵀt; 0 1]
     *
     * Analytic for a rigid transform (no 4×4 LU). Wrapped in @c optional so the
     * signature matches mat::inverse(); always succeeds for finite input.
     */
    [[nodiscard]] constexpr damp::optional<Transform4> inverse() const {
        const DCM<T> Rt = rotation().transpose();
        return from_rotation_translation(Rt, -(Rt * translation()));
    }

    /** @brief Split into unit quaternion and translation. */
    [[nodiscard]] constexpr damp::pair<Quaternion<T>, Vec3<T>> to_quaternion_translation() const {
        return {rotation().to_quaternion(), translation()};
    }

    /** @brief Split into Euler angles and translation (default aerospace @c ZYX). */
    template<EulerOrder Order = EulerOrder::ZYX>
    [[nodiscard]] constexpr damp::pair<Euler<T, Order>, Vec3<T>> to_euler_translation() const {
        return {rotation().template to_euler<Order>(), translation()};
    }

    /** @brief Underlying @ref Mat4 view. */
    [[nodiscard]] constexpr const Mat4<T>& matrix() const { return *this; }
    /** @brief Underlying @ref Mat4 view (mutable). */
    [[nodiscard]] constexpr Mat4<T>& matrix() { return *this; }
};

using Transform4f = Transform4<float>;  ///< @c Transform4 with @c float
using Transform4d = Transform4<double>; ///< @c Transform4 with @c double

/** @brief Alias: Special Euclidean group SE(3) ≡ @ref Transform4. */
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

/** @brief Alias: Special Orthogonal group SO(3) ≡ @ref DCM. */
template<typename T>
using SO3 = DCM<T>;
using SO3f = DCM<float>;  ///< @c SO3 with @c float
using SO3d = DCM<double>; ///< @c SO3 with @c double

using EulerZYXf = EulerZYX<float>;  ///< Aerospace YPR, @c float
using EulerZYXd = EulerZYX<double>; ///< Aerospace YPR, @c double

using EulerXYZf = EulerXYZ<float>;  ///< Intrinsic X-Y′-Z″, @c float
using EulerXYZd = EulerXYZ<double>; ///< Intrinsic X-Y′-Z″, @c double

} // namespace damp
