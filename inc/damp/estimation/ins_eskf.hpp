// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/estimation/ins_eskf.hpp
 * @brief 15-state navigation ESKF for loosely-coupled strapdown INS aiding
 *
 * Nominal nav state lives in @ref damp::InsState and is integrated by
 * @c mechanize_step. This header adds error dynamics, injection, sparse
 * absolute updates, and the Tier-3 @ref damp::InsNavigator runtime.
 *
 * ## Error state (15)
 *
 * @f[
 *   \delta x =
 *   [\delta\theta^\top,\; \delta v^\top,\; \delta p^\top,\;
 *    \delta b_g^\top,\; \delta b_a^\top]^\top
 * @f]
 *
 * Right-multiplicative attitude error (body frame):
 * @f$ q_{\mathrm{true}} = q \otimes \exp(\delta\theta) @f$.
 * Flat Earth (no transport rate / Earth rate).
 *
 * Continuous error model (Solà local ESKF;
 * @f$ \omega = \omega_m - b_g @f$, @f$ a_b = a_m - b_a @f$,
 * @f$ R = R(q) @f$ body→nav):
 *
 * @f[
 *   \dot{\delta\theta} = -[\omega]_\times \delta\theta - \delta b_g,\quad
 *   \dot{\delta v} = -R[a_b]_\times \delta\theta - R\,\delta b_a,\quad
 *   \dot{\delta p} = \delta v,\quad
 *   \dot{\delta b}_g = 0,\quad
 *   \dot{\delta b}_a = 0.
 * @f]
 *
 * Discretization is first-order: @f$ F_d = I + F_c\,\Delta t @f$.
 *
 * ## Aiding API (measurement-shaped)
 *
 * | Function | Measurement | Notes |
 * | -------- | ----------- | ----- |
 * | ins_update_position | p (3) | optional body lever-arm |
 * | ins_update_velocity / ins_update_zupt | v (3) | |
 * | ins_update_heading | yaw ψ (1) | dual-antenna / mag yaw |
 * | ins_update_orientation | q (3 as rotvec) | mocap attitude |
 * | ins_update_pose | p then q | sequential sparse updates |
 *
 * Each is a measurement update of the ESKF and returns nothing, as every estimator's update does:
 * the filter's last_status() says whether the reading was taken, and the nominal state is corrected
 * only when it was (a pose update stops at a refused position).
 *
 * Every Jacobian here is a PatternMatrix: its zeros and ones are known at compile time, so predict,
 * update and reset have no term for what they do not read.
 *
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
 * @see "Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems" (Groves, 2013)
 * @see eskf.hpp for the 6-state attitude ESKF core
 *
 * Example (design → deploy):
 * @code
 * constexpr auto d = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2, .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3}).as<float>();
 * static constinit InsNavigator nav{d, NavFrame::ENU}; // InsNavigator<float>, deduced from the design
 * // ISR: nav.predict(imu, dt); nav.update_position(p_gps); nav.update_heading(psi, R_psi);
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/ins_mechanization.hpp"
#include "damp/estimation/sqrt_covariance.hpp"
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/matrix/pattern_matrix.hpp"

namespace damp {

/** @brief Error-state dimension for full navigation ESKF (attitude, v, p, gyro bias, accel bias). */
inline constexpr size_t kInsErrorDim = 15;

/** @brief Sparse aiding measurement size (position or velocity triad). */
inline constexpr size_t kInsMeasDim = 3;

/**
 * @brief Start indices of each 3-vector block in the 15-state error δx
 */
namespace ins_err {
inline constexpr size_t dtheta = 0; ///< attitude error δθ [rad] (3)
inline constexpr size_t dv = 3;     ///< velocity error δv [m/s] (3)
inline constexpr size_t dp = 6;     ///< position error δp [m] (3)
inline constexpr size_t dbg = 9;    ///< gyro bias error δb_g [rad/s] (3)
inline constexpr size_t dba = 12;   ///< accel bias error δb_a [m/s²] (3)
} // namespace ins_err

/**
 * @brief The shape of the 15-state INS transition: δθ⁺ = (I − [ω]× dt) δθ − dt δb_g,
 *        δv⁺ = δv − R[a]× dt δθ − R dt δb_a, δp⁺ = δp + dt δv, biases held
 */
inline constexpr auto kInsTransitionPattern = SparsityPattern<kInsErrorDim, kInsErrorDim>::identity()
                                                  .values_off_diagonal(ins_err::dtheta, ins_err::dtheta, 3)
                                                  .value_diagonal(ins_err::dtheta, ins_err::dbg, 3)
                                                  .values(ins_err::dv, ins_err::dtheta, 3, 3)
                                                  .values(ins_err::dv, ins_err::dba, 3, 3)
                                                  .value_diagonal(ins_err::dp, ins_err::dv, 3);

/** @brief The shape of the reset Jacobian: I, but for the attitude block's off-diagonal. */
inline constexpr auto kInsResetPattern = SparsityPattern<kInsErrorDim, kInsErrorDim>::identity().values_off_diagonal(ins_err::dtheta, ins_err::dtheta, 3);

/** @brief The shape of a position reading through a lever arm: I on δp, a runtime block on δθ. */
inline constexpr auto kInsPositionPattern = SparsityPattern<kInsMeasDim, kInsErrorDim>{}.unit_diagonal(0, ins_err::dp, 3).values(0, ins_err::dtheta, 3, 3);

/** @brief The shape of a velocity reading: I on δv. */
inline constexpr auto kInsVelocityPattern = SparsityPattern<kInsMeasDim, kInsErrorDim>{}.unit_diagonal(0, ins_err::dv, 3);

/** @brief The shape of an orientation reading: I on δθ. */
inline constexpr auto kInsOrientationPattern = SparsityPattern<kInsMeasDim, kInsErrorDim>{}.unit_diagonal(0, ins_err::dtheta, 3);

/** @brief The shape of a heading reading: one row, a runtime block on δθ. */
inline constexpr auto kInsHeadingPattern = SparsityPattern<1, kInsErrorDim>{}.values(0, ins_err::dtheta, 1, 3);

namespace detail {

/**
 * Horizontal heading from a nav-frame direction.
 * ENU (E,N,U): ψ = atan2(E, N). NED (N,E,D): ψ = atan2(E, N).
 */
template<typename T>
[[nodiscard]] constexpr T heading_from_forward_nav(const Vec3<T>& f, NavFrame frame) {
    if (frame == NavFrame::NED) {
        return damp::atan2(f[1], f[0]); // E, N
    }
    return damp::atan2(f[0], f[1]); // E, N with (E,N,U)
}

/**
 * ∂ψ/∂f (1×3) for the heading convention of @p frame (horizontal only).
 *
 * Zero when @p f is (numerically) vertical: the horizontal projection is then
 * below √ε·‖f‖ and ψ carries no information.
 */
template<typename T>
[[nodiscard]] constexpr Matrix<1, 3, T> dheading_dforward(const Vec3<T>& f, NavFrame frame) {
    Matrix<1, 3, T> J = Matrix<1, 3, T>::zeros();
    // ψ = atan2(E, N); NED stores (N, E, ·), ENU stores (E, N, ·).
    const bool ned = (frame == NavFrame::NED);
    const T    n = ned ? f[0] : f[1];
    const T    e = ned ? f[1] : f[0];
    const T    r2 = n * n + e * e;
    if (!(r2 > eps<T>() * (r2 + f[2] * f[2]))) {
        return J;
    }
    const T dpsi_dn = -e / r2;
    const T dpsi_de = n / r2;
    J(0, 0) = ned ? dpsi_dn : dpsi_de;
    J(0, 1) = ned ? dpsi_de : dpsi_dn;
    return J;
}

} // namespace detail

namespace design {

/**
 * @struct InsNoise
 * @brief The IMU noise, the aiding position's noise and the initial uncertainty of a 15-state INS
 *        ESKF (design::ins_eskf), each field named with its units
 *
 * The IMU drives the error state between aiding readings, so its noise is a density, as a
 * continuous process noise is everywhere in Damp. @c gyro_density and @c accel_density are the
 * datasheet's noise densities, one-sided amplitude densities per √Hz, as @ref reading_variance takes
 * one: each white noise's intensity is half the square (KalmanNoise's Q = N²/2), and the angle and
 * velocity random walks, the Allan deviations at 1 s, are the densities over √2. The two bias walks
 * are random-walk coefficients K, a bias drifting by K·√t in t seconds, with the intensity K². The
 * navigator integrates them over each predict's dt. The position reading's noise is the standard deviation
 * of one reading, and the initial uncertainties one standard deviation of the prior. Name the
 * fields you set:
 *
 * @code
 * constexpr auto kDesign = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2,
 *                                            .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3,
 *                                            .position_std = 0.5});
 * @endcode
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct InsNoise {
    T gyro_density{};                              ///< Gyro white noise, the datasheet's one-sided amplitude density N [rad/s/√Hz], ≥ 0: an intensity of N²/2, an angle random walk of N/√2 [rad/√s]
    T accel_density{};                             ///< Accelerometer white noise, the datasheet's one-sided amplitude density N [m/s²/√Hz], ≥ 0: an intensity of N²/2, a velocity random walk of N/√2 [m/s/√s]
    T gyro_bias_walk{};                            ///< Gyro bias random walk, its coefficient K [rad/s/√s] (rad/s^{3/2}), ≥ 0: the bias drifts by K·√t in t seconds, an intensity of K²
    T accel_bias_walk{};                           ///< Accelerometer bias random walk, its coefficient K [m/s²/√s] (m/s^{5/2}), ≥ 0: the bias drifts by K·√t in t seconds, an intensity of K²
    T position_std{T{1}};                          ///< Position aiding noise of one reading, 1σ [m] per axis, > 0: the navigator's default R
    T initial_attitude_std{static_cast<T>(0.1)};   ///< Initial attitude 1σ [rad], ≥ 0
    T initial_velocity_std{T{1}};                  ///< Initial velocity 1σ [m/s], ≥ 0
    T initial_position_std{T{10}};                 ///< Initial position 1σ [m], ≥ 0
    T initial_gyro_bias_std{static_cast<T>(0.01)}; ///< Initial gyro bias 1σ [rad/s], ≥ 0
    T initial_accel_bias_std{static_cast<T>(0.1)}; ///< Initial accelerometer bias 1σ [m/s²], ≥ 0
};

/**
 * @brief Build Q_c / R / P0 for a 15-state INS ESKF from the IMU's noise densities
 *
 * Q_c is the IMU's densities on δẋ: σ_g²/2 I on δθ̇ and σ_a²/2 I on δv̇ (σ_g and σ_a one-sided
 * amplitude densities, so each intensity is half the square), σ_bg² I on δḃ_g and σ_ba² I on
 * δḃ_a, none on δṗ. The navigator integrates it over each predict's dt through the transition
 * (ErrorStateKalmanFilter::predict), so the noise reaches position through δṗ = δv, the attitude
 * through the gyro bias, and velocity through R(q)·δb_a, with the attitude the IMU has then: the
 * integral gives Q_pv = q_a dt²/2 and Q_θb = −σ_bg² dt²/2 exactly, and Q_pp = q_a dt³/2 against
 * the exact dt³/3, a term of order dt³, with q_a = σ_a²/2. R is the position reading's variance, @f$ \sigma_p^2 I @f$,
 * the navigator's default for update_position; P₀ is diagonal from the initial standard deviations.
 *
 * Refused with bad_weights for a field that is negative or not finite, or a position_std not
 * above 0.
 *
 * @param noise The IMU's densities, the position reading's 1σ and the prior's 1σ (InsNoise)
 * @return @ref ESKFResult with the density Q_c, the position R and P₀, for
 *         @ref InsNavigator or @ref ErrorStateKalmanFilter
 */
template<typename T = double>
[[nodiscard]] constexpr ESKFResult<kInsErrorDim, kInsMeasDim, T> ins_eskf(const InsNoise<T>& noise) {
    using Result = ESKFResult<kInsErrorDim, kInsMeasDim, T>;
    const bool finite = detail::nonneg_finite(noise.gyro_density) && detail::nonneg_finite(noise.accel_density) && detail::nonneg_finite(noise.gyro_bias_walk)
                     && detail::nonneg_finite(noise.accel_bias_walk) && detail::nonneg_finite(noise.initial_attitude_std)
                     && detail::nonneg_finite(noise.initial_velocity_std) && detail::nonneg_finite(noise.initial_position_std)
                     && detail::nonneg_finite(noise.initial_gyro_bias_std) && detail::nonneg_finite(noise.initial_accel_bias_std);
    if (!finite || !damp::finite_positive(noise.position_std)) {
        return detail::refused<Result>(DesignStatus::bad_weights);
    }

    Result r{};
    r.Qc = Matrix<kInsErrorDim, kInsErrorDim, T>::zeros();
    r.P0 = Matrix<kInsErrorDim, kInsErrorDim, T>::zeros();
    r.R = Matrix<kInsMeasDim, kInsMeasDim, T>::zeros();
    for (size_t i = 0; i < 3; ++i) {
        r.Qc(ins_err::dtheta + i, ins_err::dtheta + i) = T{0.5} * noise.gyro_density * noise.gyro_density;
        r.Qc(ins_err::dv + i, ins_err::dv + i) = T{0.5} * noise.accel_density * noise.accel_density;
        r.Qc(ins_err::dbg + i, ins_err::dbg + i) = noise.gyro_bias_walk * noise.gyro_bias_walk;
        r.Qc(ins_err::dba + i, ins_err::dba + i) = noise.accel_bias_walk * noise.accel_bias_walk;

        r.P0(ins_err::dtheta + i, ins_err::dtheta + i) = noise.initial_attitude_std * noise.initial_attitude_std;
        r.P0(ins_err::dv + i, ins_err::dv + i) = noise.initial_velocity_std * noise.initial_velocity_std;
        r.P0(ins_err::dp + i, ins_err::dp + i) = noise.initial_position_std * noise.initial_position_std;
        r.P0(ins_err::dbg + i, ins_err::dbg + i) = noise.initial_gyro_bias_std * noise.initial_gyro_bias_std;
        r.P0(ins_err::dba + i, ins_err::dba + i) = noise.initial_accel_bias_std * noise.initial_accel_bias_std;

        r.R(i, i) = noise.position_std * noise.position_std;
    }

    return detail::set_status(r, DesignStatus::ok);
}

} // namespace design

/**
 * @brief Discrete error-state transition for one IMU step, on its sparsity pattern
 *
 * First-order @f$ F_d = I + F_c\,\Delta t @f$ (flat Earth). Valid when
 * @f$ \|\omega\|\Delta t \ll 1 @f$ (typical IMU rates). Attitude block is
 * @f$ I-[\omega]_\times\Delta t @f$; for large steps prefer smaller @p dt.
 * The noise input is the identity, so it is not returned: the design's density is on δẋ
 * directly (@ref design::ins_eskf), and the predict integrates it over the same dt.
 *
 * @param q     nominal body→nav quaternion (before or after step; consistent use is fine for small dt)
 * @param omega bias-corrected body rate [rad/s]
 * @param a_b   bias-corrected body specific force [m/s²]
 * @param dt    [s]
 * @return F (15×15) on kInsTransitionPattern; `.to_matrix()` for the dense one
 */
template<typename T = double>
[[nodiscard]] constexpr PatternMatrix<kInsTransitionPattern, T> ins_error_jacobian(
    const Quaternion<T>& q,
    const Vec3<T>&       omega,
    const Vec3<T>&       a_b,
    T                    dt
) {
    PatternMatrix<kInsTransitionPattern, T> F{};
    if (!detail::period_usable(dt)) {
        return F; // the identity
    }

    const Mat3<T> R = q.to_dcm().matrix();
    const Mat3<T> W = detail::skew_sym(omega);
    const Mat3<T> A = detail::skew_sym(a_b);
    const Mat3<T> R_A = R * A;

    // δθ⁺ ≈ (I − [ω]× dt) δθ − dt δb_g
    F.template set_block<ins_err::dtheta, ins_err::dtheta>(Mat3<T>(W * (-dt)));
    F.template at<ins_err::dtheta, ins_err::dbg>() = -dt;
    F.template at<ins_err::dtheta + 1, ins_err::dbg + 1>() = -dt;
    F.template at<ins_err::dtheta + 2, ins_err::dbg + 2>() = -dt;

    // δv⁺ ≈ δv − R[a_b]× dt δθ − R dt δb_a
    F.template set_block<ins_err::dv, ins_err::dtheta>(Mat3<T>(R_A * (-dt)));
    F.template set_block<ins_err::dv, ins_err::dba>(Mat3<T>(R * (-dt)));

    // δp⁺ ≈ δp + dt δv  (+ ½ a dt² is only on nominal; keep F first-order)
    F.template at<ins_err::dp, ins_err::dv>() = dt;
    F.template at<ins_err::dp + 1, ins_err::dv + 1>() = dt;
    F.template at<ins_err::dp + 2, ins_err::dv + 2>() = dt;

    return F;
}

/**
 * @brief Inject δx into the nominal INS state (right-multiplicative q)
 *
 * @param x   nominal state (modified)
 * @param dx  error state from the filter
 * @return reset Jacobian G for @ref ErrorStateKalmanFilter::reset_error_state
 */
template<typename T = double>
[[nodiscard]] constexpr PatternMatrix<kInsResetPattern, T>
ins_inject(InsState<T>& x, const ColVec<kInsErrorDim, T>& dx) {
    const Vec3<T> dth{dx[0], dx[1], dx[2]};
    const Vec3<T> dv{dx[3], dx[4], dx[5]};
    const Vec3<T> dp{dx[6], dx[7], dx[8]};
    const Vec3<T> dbg{dx[9], dx[10], dx[11]};
    const Vec3<T> dba{dx[12], dx[13], dx[14]};

    x.q = (x.q * detail::exp_delta_theta(dth)).normalized();
    x.v = x.v + dv;
    x.p = x.p + dp;
    x.b_g = x.b_g + dbg;
    x.b_a = x.b_a + dba;

    PatternMatrix<kInsResetPattern, T> G{};
    G.template set_block<ins_err::dtheta, ins_err::dtheta>(detail::attitude_reset_jacobian(dth));
    return G;
}

namespace detail {

/** @brief Whether an INS can predict on an IMU sample over @p dt: every entry finite and dt not negative. One that is not would stay in the state and the covariance. */
template<typename T>
[[nodiscard]] constexpr bool imu_sample_usable(const ImuSample<T>& imu, T dt) {
    return entries_finite(imu.gyro) && entries_finite(imu.accel) && period_usable(dt);
}

} // namespace detail

/**
 * @brief Mechanize nominal state and propagate the error covariance
 *
 * An IMU sample or a @p dt that is not finite, or a negative @p dt, changes neither.
 *
 * @param eskf  15-state filter (its density Q_c set)
 * @param x     nominal INS state (updated by mechanization)
 * @param imu   body-frame IMU sample
 * @param dt    [s] the IMU sample's interval; the density is integrated over it
 * @param frame NED or ENU
 * @param g     gravity magnitude
 */
template<typename T = double>
constexpr void ins_predict(
    ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
    InsState<T>&                             x,
    const ImuSample<T>&                      imu,
    T                                        dt,
    NavFrame                                 frame,
    T                                        g = kStandardGravity<T>
) {
    if (!detail::imu_sample_usable(imu, dt)) {
        return;
    }
    const Vec3<T> omega = imu.gyro - x.b_g;
    const Vec3<T> a_b = imu.accel - x.b_a;
    // Jacobian at pre-step orientation (standard first-order practice)
    const auto F = ins_error_jacobian(x.q, omega, a_b, dt);
    x = mechanize_step_from_corrected(x, omega, a_b, dt, frame, g);
    eskf.predict(F, dt);
}

/**
 * @brief Inject filter correction into @p x and reset the error state
 */
template<typename T = double>
constexpr void ins_apply_correction(
    ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
    InsState<T>&                             x
) {
    const auto G = ins_inject(x, eskf.error_state());
    eskf.reset_error_state(G);
}

/**
 * @brief Predicted antenna / marker position with body lever-arm
 *
 * @f$ p_{\mathrm{aid}} = p + R(q)\, \ell_{\mathrm{body}} @f$
 */
template<typename T = double>
[[nodiscard]] constexpr Vec3<T> ins_aid_position(
    const InsState<T>& x,
    const Vec3<T>&     lever_body = Vec3<T>{}
) {
    return x.p + x.q.rotate(lever_body);
}

/**
 * @brief Horizontal heading [rad] of a body axis expressed in the nav frame
 *
 * Default body axis is +x (vehicle forward). Dual-antenna baseline should match
 * the body vector used here (see @ref heading_from_baseline_nav).
 *
 * @param x          nominal state
 * @param frame      NED or ENU (defines atan2 axes)
 * @param body_axis  unit (or any non-zero) direction in the body frame
 */
template<typename T = double>
[[nodiscard]] constexpr T ins_heading(
    const InsState<T>& x,
    NavFrame           frame,
    const Vec3<T>&     body_axis = Vec3<T>{T{1}, T{0}, T{0}}
) {
    return detail::heading_from_forward_nav(x.q.rotate(body_axis), frame);
}

/**
 * @brief Heading [rad] from a nav-frame baseline vector (dual-antenna difference)
 *
 * @param baseline_nav  p_secondary − p_primary in the nav frame (along the body baseline)
 * @param frame         NED or ENU
 */
template<typename T = double>
[[nodiscard]] constexpr T heading_from_baseline_nav(const Vec3<T>& baseline_nav, NavFrame frame) {
    return detail::heading_from_forward_nav(baseline_nav, frame);
}

/**
 * @brief Sparse position update: y = p + Rℓ
 *
 * @param eskf        filter
 * @param x           nominal state (corrected on success)
 * @param p_meas      measured position of the antenna / marker (nav frame)
 * @param R_pos       3×3 measurement covariance
 * @param lever_body  body-frame lever-arm from IMU origin to the antenna (default zero)
 *
 * Returns nothing: @p eskf's last_status() says whether the reading was taken, and @p x is
 * corrected only when it was.
 */
template<typename T = double>
constexpr void ins_update_position(
    ErrorStateKalmanFilter<kInsErrorDim, T>&   eskf,
    InsState<T>&                               x,
    const Vec3<T>&                             p_meas,
    const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
    const Vec3<T>&                             lever_body = Vec3<T>{}
) {
    detail::correct_estimate(x, [&eskf, p_meas, &R_pos, lever_body](InsState<T>& xhat) {
        const Vec3<T>          p_pred = ins_aid_position(xhat, lever_body);
        ColVec<kInsMeasDim, T> innov{
            p_meas[0] - p_pred[0],
            p_meas[1] - p_pred[1],
            p_meas[2] - p_pred[2],
        };

        // H_p = I on δp; H_θ = −R[ℓ]× for right-multiplicative attitude error
        PatternMatrix<kInsPositionPattern, T> H{};
        const Mat3<T>                         R = xhat.q.to_dcm().matrix();
        H.template set_block<0, ins_err::dtheta>(Mat3<T>((R * detail::skew_sym(lever_body)) * (-T{1})));

        eskf.update_innovation(innov, H, R_pos);
        if (eskf.last_status() == UpdateStatus::ok) {
            ins_apply_correction(eskf, xhat);
        }
    });
}

/**
 * @brief Sparse velocity update: y = v at the IMU origin (no lever-arm)
 *
 * @f$ H @f$ selects @f$ \delta v @f$ only. Body-lever / @f$ \omega\times R\ell @f$ is not modeled.
 */
template<typename T = double>
constexpr void ins_update_velocity(
    ErrorStateKalmanFilter<kInsErrorDim, T>&   eskf,
    InsState<T>&                               x,
    const Vec3<T>&                             v_meas,
    const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel
) {
    detail::correct_estimate(x, [&eskf, v_meas, &R_vel](InsState<T>& xhat) {
        ColVec<kInsMeasDim, T>                      innov{v_meas[0] - xhat.v[0], v_meas[1] - xhat.v[1], v_meas[2] - xhat.v[2]};
        const PatternMatrix<kInsVelocityPattern, T> H{};
        eskf.update_innovation(innov, H, R_vel);
        if (eskf.last_status() == UpdateStatus::ok) {
            ins_apply_correction(eskf, xhat);
        }
    });
}

/**
 * @brief Zero-velocity update (ZUPT): velocity measurement of zero
 */
template<typename T = double>
constexpr void ins_update_zupt(
    ErrorStateKalmanFilter<kInsErrorDim, T>&   eskf,
    InsState<T>&                               x,
    const Matrix<kInsMeasDim, kInsMeasDim, T>& R_zupt
) {
    ins_update_velocity(eskf, x, Vec3<T>{T{0}, T{0}, T{0}}, R_zupt);
}

/**
 * @brief Sparse dual-antenna / yaw heading update (scalar)
 *
 * Innovation is the wrapped heading residual. Jacobian couples into @f$ \delta\theta @f$
 * via the body baseline direction (default body +x). A heading that is not finite is refused, as
 * every reading is (last_status()); it is checked before the wrap, which may make a number of it.
 *
 * @param eskf       filter
 * @param x          nominal state
 * @param psi_meas   measured heading [rad] (same convention as @ref ins_heading)
 * @param R_psi      1×1 heading variance [rad²]
 * @param frame      NED or ENU
 * @param body_axis  body direction of the antenna baseline
 */
template<typename T = double>
constexpr void ins_update_heading(
    ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
    InsState<T>&                             x,
    T                                        psi_meas,
    const Matrix<1, 1, T>&                   R_psi,
    NavFrame                                 frame,
    const Vec3<T>&                           body_axis = Vec3<T>{T{1}, T{0}, T{0}}
) {
    if (!damp::isfinite(psi_meas)) {
        detail::refuse_update(eskf);
        return;
    }
    detail::correct_estimate(x, [&eskf, psi_meas, &R_psi, frame, body_axis](InsState<T>& xhat) {
        const Vec3<T> f = xhat.q.rotate(body_axis);
        const T       psi_pred = detail::heading_from_forward_nav(f, frame);
        ColVec<1, T>  innov{damp::wrap_pi(psi_meas - psi_pred)};

        // ∂f/∂δθ = −R [e]×  (right mult); H_θ = (∂ψ/∂f)(∂f/∂δθ)
        const Mat3<T>                        R = xhat.q.to_dcm().matrix();
        const Mat3<T>                        dfdth = (R * detail::skew_sym(body_axis)) * (-T{1});
        const auto                           dpsidf = detail::dheading_dforward(f, frame);
        PatternMatrix<kInsHeadingPattern, T> H{};
        const Matrix<1, 3, T>                H_th = dpsidf * dfdth;
        H.template set_block<0, ins_err::dtheta>(H_th);

        eskf.update_innovation(innov, H, R_psi);
        if (eskf.last_status() == UpdateStatus::ok) {
            ins_apply_correction(eskf, xhat);
        }
    });
}

/**
 * @brief Sparse orientation update from a measured body→nav quaternion
 *
 * Right-multiplicative residual: @f$ \delta\theta = \log(q^{-1} \otimes q_{\mathrm{meas}}) @f$.
 * A reading that is not finite, or a zero quaternion, which is no attitude, is refused
 * (last_status()): its logarithm may come out as 0, the residual of an exact match.
 *
 * @param eskf   INS error-state filter (updated in place)
 * @param x      nominal INS state (corrected after a successful update)
 * @param q_meas measured body→nav quaternion
 * @param R_att  3×3 attitude measurement covariance [rad²]
 */
template<typename T = double>
constexpr void ins_update_orientation(
    ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
    InsState<T>&                             x,
    const Quaternion<T>&                     q_meas,
    const Matrix<3, 3, T>&                   R_att
) {
    if (!damp::finite_positive(q_meas.norm_squared())) { // a NaN or an Inf entry carries into the sum
        detail::refuse_update(eskf);
        return;
    }
    detail::correct_estimate(x, [&eskf, q_meas, &R_att](InsState<T>& xhat) {
        const Quaternion<T>                            dq = (xhat.q.conjugate() * q_meas).normalized();
        const Vec3<T>                                  dth = dq.log();
        ColVec<3, T>                                   innov{dth[0], dth[1], dth[2]};
        const PatternMatrix<kInsOrientationPattern, T> H{};

        eskf.update_innovation(innov, H, R_att);
        if (eskf.last_status() == UpdateStatus::ok) {
            ins_apply_correction(eskf, xhat);
        }
    });
}

/**
 * @brief Generic pose alias: position then orientation (two sparse updates)
 *
 * Camera / IR / mocap-style absolute pose. Lever-arm applies to the position half.
 */
template<typename T = double>
constexpr void ins_update_pose(
    ErrorStateKalmanFilter<kInsErrorDim, T>&   eskf,
    InsState<T>&                               x,
    const Vec3<T>&                             p_meas,
    const Quaternion<T>&                       q_meas,
    const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
    const Matrix<3, 3, T>&                     R_att,
    const Vec3<T>&                             lever_body = Vec3<T>{}
) {
    ins_update_position(eskf, x, p_meas, R_pos, lever_body);
    if (eskf.last_status() == UpdateStatus::ok) {
        ins_update_orientation(eskf, x, q_meas, R_att);
    }
}

/**
 * @brief Pose alias: position + dual-antenna heading (two sparse updates)
 */
template<typename T = double>
constexpr void ins_update_pose_heading(
    ErrorStateKalmanFilter<kInsErrorDim, T>&   eskf,
    InsState<T>&                               x,
    const Vec3<T>&                             p_meas,
    T                                          psi_meas,
    const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
    const Matrix<1, 1, T>&                     R_psi,
    NavFrame                                   frame,
    const Vec3<T>&                             lever_body = Vec3<T>{},
    const Vec3<T>&                             body_axis = Vec3<T>{T{1}, T{0}, T{0}}
) {
    ins_update_position(eskf, x, p_meas, R_pos, lever_body);
    if (eskf.last_status() == UpdateStatus::ok) {
        ins_update_heading(eskf, x, psi_meas, R_psi, frame, body_axis);
    }
}

// =============================================================================
// Tier 3 — InsNavigator (Design → Deploy runtime)
// =============================================================================

/**
 * @brief Runtime strapdown navigator: nominal InsState + 15-state ESKF
 *
 * Lightweight ISR-friendly wrapper. Design Q_c/R/P0 offline with
 * @ref design::ins_eskf, convert with `.as<float>()`, then construct
 * once (`constinit` on target). Per tick: @ref predict then optional aiding.
 *
 * valid() is false for a navigator that cannot run: built from a failed design (which does not
 * compile where the navigator is constant-evaluated), or from a Q_c, a P₀ or a position R that is
 * not a covariance. An invalid navigator changes nothing: predict leaves the nominal state and
 * the covariance where they are, and every aiding update is refused (last_status()). An IMU sample
 * or a dt that is not finite, or a negative dt, changes nothing either, and last_status() is refused until the next
 * aiding update. Otherwise last_status() is what the last aiding update did.
 *
 * @tparam T Scalar type (default float for embedded)
 *
 * @see design::ins_eskf
 * @see ins_predict
 */
template<typename T = float>
class InsNavigator {
public:
    /** @brief A navigator with no design to run: not valid() until it is assigned one. */
    constexpr InsNavigator() = default;

    /**
     * @brief Construct from a design result (any scalar, converted with @c .as\<T\>())
     *
     * Non-explicit so design-is-deploy copy-init works; a failed design does not
     * compile under constant evaluation, the error naming its status, and at run time the
     * navigator is not valid().
     *
     * @param design  `design::ins_eskf`: Q_c, R (default position), P0
     * @param frame   local-level frame for gravity / heading
     * @param g       gravity magnitude
     */
    template<typename U>
    constexpr InsNavigator( // NOLINT(google-explicit-constructor): assign-from-design
        const design::ESKFResult<kInsErrorDim, kInsMeasDim, U>& design, NavFrame frame = NavFrame::NED, T g = kStandardGravity<T>
    )
        : eskf_(design),
          R_pos_(design.R.template as<T>()),
          frame_(frame),
          g_(g),
          position_noise_valid_(detail::runnable_covariance(R_pos_)) {
        x_.q = Quaternion<T>::identity();
    }

    /**
     * @brief Construct from the error filter's noise and prior and the position reading's
     *        covariance, held at run time
     *
     * A Q_c, a P₀ or an R that is not positive semidefinite and finite does not compile when
     * constant-evaluated; at run time the navigator is not valid().
     *
     * @param config      The error filter's process-noise density Q_c and its initial covariance P₀
     * @param R_position  Covariance of a position reading [m²], update_position's default
     * @param frame       local-level frame for gravity / heading
     * @param g           gravity magnitude
     */
    constexpr InsNavigator(
        const ErrorStateKalmanFilterConfig<kInsErrorDim, T>& config,
        const Matrix<kInsMeasDim, kInsMeasDim, T>&           R_position,
        NavFrame                                             frame = NavFrame::NED,
        T                                                    g = kStandardGravity<T>
    )
        : eskf_(config),
          R_pos_(R_position),
          frame_(frame),
          g_(g),
          position_noise_valid_(detail::runnable_covariance(R_position)) {
        x_.q = Quaternion<T>::identity();
    }

    template<typename U>
    constexpr explicit InsNavigator(const InsNavigator<U>& other)
        : eskf_(other.filter()),
          R_pos_(other.R_pos_.template as<T>()),
          x_{},
          frame_(other.frame()),
          g_(static_cast<T>(other.gravity())),
          last_status_(other.last_status_),
          position_noise_valid_(other.position_noise_valid_) {
        x_.q = Quaternion<T>{other.state().q};
        x_.v = Vec3<T>{other.state().v.template as<T>()};
        x_.p = Vec3<T>{other.state().p.template as<T>()};
        x_.b_g = Vec3<T>{other.state().b_g.template as<T>()};
        x_.b_a = Vec3<T>{other.state().b_a.template as<T>()};
    }

    /** @brief One IMU step: mechanize nominal + propagate covariance. An invalid navigator, or a sample or dt that is not finite or a negative dt, is refused (last_status()), the state and covariance held. */
    constexpr void predict(const ImuSample<T>& imu, T dt) {
        if (!valid() || !detail::imu_sample_usable(imu, dt)) {
            record(false);
            return;
        }
        ins_predict(eskf_, x_, imu, dt, frame_, g_);
    }

    /** @brief True when the navigator runs: from a successful design, or a Q_c, P₀ and position R that are covariances. */
    [[nodiscard]] constexpr bool valid() const { return eskf_.valid() && position_noise_valid_; }
    /** @brief What the last aiding update did: taken, or refused (S not positive definite, a reading that is not finite, or the navigator not valid()); refused too once predict refused its sample or dt, until the next aiding update. */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    constexpr void update_position(
        const Vec3<T>& p_meas,
        const Vec3<T>& lever_body = Vec3<T>{}
    ) {
        if (valid()) {
            ins_update_position(eskf_, x_, p_meas, R_pos_, lever_body);
        }
        record(valid() && eskf_.last_status() == UpdateStatus::ok);
    }

    constexpr void update_position(
        const Vec3<T>&                             p_meas,
        const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
        const Vec3<T>&                             lever_body = Vec3<T>{}
    ) {
        if (valid()) {
            ins_update_position(eskf_, x_, p_meas, R_pos, lever_body);
        }
        record(valid() && eskf_.last_status() == UpdateStatus::ok);
    }

    constexpr void update_velocity(
        const Vec3<T>&                             v_meas,
        const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel
    ) {
        if (valid()) {
            ins_update_velocity(eskf_, x_, v_meas, R_vel);
        }
        record(valid() && eskf_.last_status() == UpdateStatus::ok);
    }

    constexpr void update_zupt(const Matrix<kInsMeasDim, kInsMeasDim, T>& R_zupt) {
        if (valid()) {
            ins_update_zupt(eskf_, x_, R_zupt);
        }
        record(valid() && eskf_.last_status() == UpdateStatus::ok);
    }

    constexpr void update_heading(
        T                      psi_meas,
        const Matrix<1, 1, T>& R_psi,
        const Vec3<T>&         body_axis = Vec3<T>{T{1}, T{0}, T{0}}
    ) {
        if (valid()) {
            ins_update_heading(eskf_, x_, psi_meas, R_psi, frame_, body_axis);
        }
        record(valid() && eskf_.last_status() == UpdateStatus::ok);
    }

    constexpr void update_orientation(
        const Quaternion<T>&   q_meas,
        const Matrix<3, 3, T>& R_att
    ) {
        if (valid()) {
            ins_update_orientation(eskf_, x_, q_meas, R_att);
        }
        record(valid() && eskf_.last_status() == UpdateStatus::ok);
    }

    constexpr void update_pose(
        const Vec3<T>&                             p_meas,
        const Quaternion<T>&                       q_meas,
        const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
        const Matrix<3, 3, T>&                     R_att,
        const Vec3<T>&                             lever_body = Vec3<T>{}
    ) {
        if (valid()) {
            ins_update_pose(eskf_, x_, p_meas, q_meas, R_pos, R_att, lever_body);
        }
        record(valid() && eskf_.last_status() == UpdateStatus::ok);
    }

    constexpr void update_pose_heading(
        const Vec3<T>&                             p_meas,
        T                                          psi_meas,
        const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
        const Matrix<1, 1, T>&                     R_psi,
        const Vec3<T>&                             lever_body = Vec3<T>{},
        const Vec3<T>&                             body_axis = Vec3<T>{T{1}, T{0}, T{0}}
    ) {
        if (valid()) {
            ins_update_pose_heading(eskf_, x_, p_meas, psi_meas, R_pos, R_psi, frame_, lever_body, body_axis);
        }
        record(valid() && eskf_.last_status() == UpdateStatus::ok);
    }

    [[nodiscard]] constexpr const InsState<T>& state() const { return x_; }
    [[nodiscard]] constexpr InsState<T>&       state() { return x_; }
    [[nodiscard]] constexpr const auto&        filter() const { return eskf_; }
    [[nodiscard]] constexpr auto&              filter() { return eskf_; }
    [[nodiscard]] constexpr NavFrame           frame() const { return frame_; }
    [[nodiscard]] constexpr T                  gravity() const { return g_; }

    [[nodiscard]] constexpr T heading(const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}}) const {
        return ins_heading(x_, frame_, body_axis);
    }

    constexpr void set_state(const InsState<T>& x) { x_ = x; }
    constexpr void set_frame(NavFrame frame) { frame_ = frame; }

    /**
     * @brief Re-initialize nominal INS state and error-state covariance
     *
     * Clears the ESKF error state, sets P to @p P0, which is checked as at construction, and
     * forgets the last status. Does not change Q_c, R, frame, or gravity.
     */
    constexpr void reset(const InsState<T>& x0, const Matrix<kInsErrorDim, kInsErrorDim, T>& P0) {
        x_ = x0;
        eskf_.reset(ColVec<kInsErrorDim, T>{}, P0);
        last_status_ = UpdateStatus::ok;
    }

    template<typename U>
    [[nodiscard]] constexpr InsNavigator<U> as() const {
        return InsNavigator<U>(*this);
    }

private:
    template<typename>
    friend class InsNavigator;

    /** @brief Keep a reading's outcome for last_status(): refused for an aiding update while not valid() and for an IMU sample that is not finite. */
    constexpr void record(bool taken) { last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused; }

    ErrorStateKalmanFilter<kInsErrorDim, T> eskf_{};
    Matrix<kInsMeasDim, kInsMeasDim, T>     R_pos_{}; ///< Default position measurement noise (the design's R)
    InsState<T>                             x_{};
    NavFrame                                frame_{NavFrame::NED};
    T                                       g_{kStandardGravity<T>};
    UpdateStatus                            last_status_{UpdateStatus::ok}; ///< What the last aiding update did, or refused for an IMU sample since
    bool                                    position_noise_valid_{true};    ///< R_pos_ is a covariance
};

/** @brief Deduce the navigator from its design, keeping the result's scalar. */
template<typename T>
InsNavigator(const design::ESKFResult<kInsErrorDim, kInsMeasDim, T>&, NavFrame = NavFrame::NED) -> InsNavigator<T>;

/** @brief Deduce the navigator from its design and a gravity magnitude, keeping the result's scalar. */
template<typename T, typename G>
InsNavigator(const design::ESKFResult<kInsErrorDim, kInsMeasDim, T>&, NavFrame, G) -> InsNavigator<T>;

} // namespace damp
