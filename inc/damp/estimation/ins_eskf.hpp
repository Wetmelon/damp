// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/estimation/ins_eskf.hpp
 * @brief Runs a strapdown inertial navigator: the IMU integrated into a position, a velocity, and an orientation, corrected by aiding readings
 *
 * `design::ins_eskf` designs the navigator's filter from the IMU's noise, and `InsNavigator` runs it:
 * `predict(imu, dt)` at every IMU sample, and an update for each aiding reading when it arrives. The
 * state, an `InsState`, is integrated by `mechanize_step` (`damp/estimation/ins_mechanization.hpp`), and a
 * 15-state error-state Kalman filter corrects it. The navigation frame is a local level frame on a flat
 * Earth, NED by default.
 *
 * @code
 * constexpr auto kDesign = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2,
 *                                            .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3});
 * static constinit InsNavigator nav{kDesign.as<float>()}; // InsNavigator<float>, in NED
 * // each IMU sample: nav.predict(imu, dt);
 * // each fix: nav.update_position(p); nav.update_heading(psi, R_psi);
 * @endcode
 *
 * @par Aiding readings
 * | Update | Reading | Such as |
 * | --- | --- | --- |
 * | `update_position` | a position (3), with a lever arm | a GNSS antenna, a camera's marker |
 * | `update_velocity`, `update_zupt` | a velocity (3), or 0 at rest | a GNSS velocity, a stop |
 * | `update_heading` | the heading of a body axis (1) | a dual-antenna baseline, a compass |
 * | `update_orientation` | an orientation (3, as a rotation) | a motion-capture system |
 * | `update_pose`, `update_pose_heading` | a position, then an orientation or a heading | a camera's pose, a dual-antenna receiver |
 *
 * Each takes an `InnovationGate` after the covariance, which rejects an outlier.
 *
 * Each update returns nothing, as every estimator's does: `last_status()` says whether the reading was
 * taken, and the state is corrected only when it was. The free functions `ins_predict` and
 * `ins_update_*` are the same steps on a filter and a state you hold yourself.
 *
 * @par Algorithm
 * The error state is
 * @f$\delta x = [\delta\theta;\ \delta v;\ \delta p;\ \delta b_g;\ \delta b_a]@f$, with the orientation's
 * error on the right, @f$q_{\mathrm{true}} = q \otimes \exp(\delta\theta)@f$, in the body frame. With
 * @f$\omega = \omega_m - b_g@f$, @f$a_b = a_m - b_a@f$, and @f$R = R(q)@f$ body to navigation frame, the
 * error follows
 * @f[
 *   \dot{\delta\theta} = -[\omega]_\times \delta\theta - \delta b_g,\quad
 *   \dot{\delta v} = -R[a_b]_\times \delta\theta - R\,\delta b_a,\quad
 *   \dot{\delta p} = \delta v,\quad
 *   \dot{\delta b}_g = 0,\quad
 *   \dot{\delta b}_a = 0,
 * @f]
 * on the first-order transition @f$F_d = I + F_c\,\Delta t@f$, without the Earth's rate or the transport
 * rate. Every Jacobian is a `PatternMatrix`, whose zeros and ones are known at compile time, so the
 * predict, the updates, and the reset have no term for what they do not read.
 *
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
 * @see "Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems" (Groves, 2013)
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/innovation_gate.hpp" // IWYU pragma: export
#include "damp/estimation/ins_mechanization.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export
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

namespace detail {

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


/**
 * ∂ψ/∂f (1×3) for the heading convention of @p frame (horizontal only).
 *
 * Zero when @p f is (numerically) vertical: the horizontal projection is then
 * below √ε·‖f‖ and ψ carries no information.
 */
template<typename T>
constexpr Matrix<1, 3, T> dheading_dforward(const Vec3<T>& f, NavFrame frame) {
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
 * @brief Gives an inertial navigator the noise of its IMU and of a position reading, and its initial
 *        uncertainty.
 *
 * - `gyro_density` and `accel_density` are densities, since the IMU drives the estimate between aiding
 *   readings, and both are required. Take them from the datasheet's noise densities N, one-sided amplitude
 *   densities: each white noise has the intensity N²/2, as in `design::AttitudeNoise`, and as MATLAB®'s
 *   `gyroparams` and `accelparams` read `NoiseDensity` with their default `NoiseType`. Kalibr's noise
 *   densities and IEEE 952's angle and velocity random walks, the Allan deviation at τ = 1 s, are N/√2:
 *   give √2 times them. No value stands for one left out: 0 is a perfect sensor, whose covariance collapses.
 * - `gyro_bias_walk` and `accel_bias_walk` are the random-walk coefficients K of the two biases, with the
 *   intensity K²: IEEE 952's rate random walk and Kalibr's `gyroscope_random_walk` and
 *   `accelerometer_random_walk`. A bias drifts by K·√t in t seconds, 1σ. 0, the default, is a bias that does
 *   not move. The navigator integrates the densities over each step's dt, so one design runs at any rate.
 * - `position_std` is the standard deviation of one position reading, not scaled by the sample time.
 * - The fields that start with `initial_` are one standard deviation of the error at start-up.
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
    /**
     * @brief Gives the gyroscope's white noise, the datasheet's one-sided amplitude density
     *        [rad/s/√Hz], ≥ 0 (required): √2 times Kalibr's or the Allan deviation at 1 s.
     */
    T gyro_density = detail::required_density<T, detail::DensityField::gyro>();

    /**
     * @brief Gives the accelerometer's white noise, the datasheet's one-sided amplitude density
     *        [m/s²/√Hz], ≥ 0 (required): √2 times Kalibr's or the Allan deviation at 1 s.
     */
    T accel_density = detail::required_density<T, detail::DensityField::accel>();

    T gyro_bias_walk{};                            ///< Random-walk coefficient K of the gyroscope's bias [rad/s/√s], ≥ 0 (default 0, a bias that does not move)
    T accel_bias_walk{};                           ///< Random-walk coefficient K of the accelerometer's bias [m/s²/√s], ≥ 0 (default 0, a bias that does not move)
    T position_std{T{1}};                          ///< Noise of one position reading, 1σ per axis [m], > 0 (default 1), used by an update_position without a covariance of its own
    T initial_attitude_std{static_cast<T>(0.1)};   ///< Initial error of the orientation, 1σ per axis [rad], ≥ 0 (default 0.1)
    T initial_velocity_std{T{1}};                  ///< Initial error of the velocity, 1σ per axis [m/s], ≥ 0 (default 1)
    T initial_position_std{T{10}};                 ///< Initial error of the position, 1σ per axis [m], ≥ 0 (default 10)
    T initial_gyro_bias_std{static_cast<T>(0.01)}; ///< Initial error of the gyroscope's bias, 1σ per axis [rad/s], ≥ 0 (default 0.01)
    T initial_accel_bias_std{static_cast<T>(0.1)}; ///< Initial error of the accelerometer's bias, 1σ per axis [m/s²], ≥ 0 (default 0.1)
};

/**
 * @brief Designs the filter of a strapdown inertial navigator from the noise of its IMU and of a position reading.
 *
 * Designs the filter of a strapdown inertial navigator, which estimates position, velocity, orientation, and
 * the IMU's biases. The IMU carries the estimate from one sample to the next, and aiding readings (a GNSS or
 * camera position, a velocity, a heading, an orientation) correct it when they arrive. The estimator is an
 * error-state Kalman filter with 15 states. For an orientation alone, see `design::eskf_imu` and
 * `design::eskf_marg`.
 *
 * The result runs on InsNavigator, whose `predict(imu, dt)` takes its own dt. The noise is integrated over
 * it, so the design takes no sample time. The covariance of the position reading is the default of
 * `InsNavigator::update_position`. The other readings bring their own.
 *
 * The navigator is in NED unless its constructor is given `NavFrame::ENU`, as here. A GNSS receiver gives
 * latitude, longitude, and height: `enu_from_geodetic` (or `ned_from_geodetic` in NED) turns each fix into
 * meters about an origin, the position `update_position` takes.
 *
 * @code
 * constexpr auto kDesign = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2,
 *                                            .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3,
 *                                            .position_std = 0.5}); // [m], a GNSS fix's
 * static constinit InsNavigator nav{kDesign.as<float>(), NavFrame::ENU}; // a failed design does not compile
 * // each IMU sample: nav.predict(imu, dt);
 * // each GNSS fix: nav.update_position(enu_from_geodetic(fix, origin).as<float>());
 * @endcode
 *
 * @param noise The noise of the IMU and of the position reading and the initial uncertainty, an InsNoise.
 * @return The design, an @ref ESKFResult with 15 error states and 3 readings. Its `R` is the covariance of
 *         a position reading, which `InsNavigator::update_position` takes when it is given none.
 *
 * @par Errors
 * - `bad_weights`: a field is negative or not finite, or `position_std` is 0.
 *
 * @par Algorithm
 * The error state is @f$\delta x = [\delta\theta;\ \delta v;\ \delta p;\ \delta b_g;\ \delta b_a]@f$, with the
 * rotation error @f$\delta\theta@f$ in the body frame. With @f$\sigma_g@f$ and @f$\sigma_a@f$ the densities of
 * the gyroscope and the accelerometer, and @f$\sigma_{bg}@f$ and @f$\sigma_{ba}@f$ the walks of their biases,
 * the design forms
 * @f[
 *   Q_c = \operatorname{blkdiag}\bigl(\tfrac12\sigma_g^2 I_3,\ \tfrac12\sigma_a^2 I_3,\ 0,\ \sigma_{bg}^2 I_3,\ \sigma_{ba}^2 I_3\bigr), \qquad
 *   R = \sigma_p^2 I_3 ,
 * @f]
 * and a diagonal @f$P_0@f$ from the initial standard deviations. The position has no noise of its own: the
 * navigator integrates @f$Q_c@f$ through the transition over each step, so the accelerometer's noise reaches
 * the position through the velocity, and the walk of a bias reaches the orientation or the velocity it
 * drives. The covariances that couple them are exact to second order in dt.
 *
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
 * @see "Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems" (Groves, 2013)
 */
template<typename T = double>
constexpr ESKFResult<kInsErrorDim, kInsMeasDim, T> ins_eskf(const InsNoise<T>& noise) {
    using Result = ESKFResult<kInsErrorDim, kInsMeasDim, T>;
    const bool finite = damp::finite_non_negative(noise.gyro_density) && damp::finite_non_negative(noise.accel_density)
                     && damp::finite_non_negative(noise.gyro_bias_walk) && damp::finite_non_negative(noise.accel_bias_walk)
                     && damp::finite_non_negative(noise.initial_attitude_std) && damp::finite_non_negative(noise.initial_velocity_std)
                     && damp::finite_non_negative(noise.initial_position_std) && damp::finite_non_negative(noise.initial_gyro_bias_std)
                     && damp::finite_non_negative(noise.initial_accel_bias_std);
    if (!finite || !damp::finite_positive(noise.position_std)) {
        return detail::refused<Result>(DesignStatus::bad_weights);
    }

    Result r{};
    r.Q = Matrix<kInsErrorDim, kInsErrorDim, T>::zeros();
    r.P0 = Matrix<kInsErrorDim, kInsErrorDim, T>::zeros();
    r.R = Matrix<kInsMeasDim, kInsMeasDim, T>::zeros();
    for (size_t i = 0; i < 3; ++i) {
        r.Q(ins_err::dtheta + i, ins_err::dtheta + i) = T{0.5} * noise.gyro_density * noise.gyro_density;
        r.Q(ins_err::dv + i, ins_err::dv + i) = T{0.5} * noise.accel_density * noise.accel_density;
        r.Q(ins_err::dbg + i, ins_err::dbg + i) = noise.gyro_bias_walk * noise.gyro_bias_walk;
        r.Q(ins_err::dba + i, ins_err::dba + i) = noise.accel_bias_walk * noise.accel_bias_walk;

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

namespace detail {

/**
 * @brief Computes the transition of the 15-state error over one IMU step, on its sparsity pattern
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
 * @return F (15×15) on kInsTransitionPattern; `.dense()` for the dense one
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
    mat::set_block<ins_err::dtheta, ins_err::dtheta>(F, Mat3<T>(W * (-dt)));
    mat::at<ins_err::dtheta, ins_err::dbg>(F) = -dt;
    mat::at<ins_err::dtheta + 1, ins_err::dbg + 1>(F) = -dt;
    mat::at<ins_err::dtheta + 2, ins_err::dbg + 2>(F) = -dt;

    // δv⁺ ≈ δv − R[a_b]× dt δθ − R dt δb_a
    mat::set_block<ins_err::dv, ins_err::dtheta>(F, Mat3<T>(R_A * (-dt)));
    mat::set_block<ins_err::dv, ins_err::dba>(F, Mat3<T>(R * (-dt)));

    // δp⁺ ≈ δp + dt δv  (+ ½ a dt² is only on nominal; keep F first-order)
    mat::at<ins_err::dp, ins_err::dv>(F) = dt;
    mat::at<ins_err::dp + 1, ins_err::dv + 1>(F) = dt;
    mat::at<ins_err::dp + 2, ins_err::dv + 2>(F) = dt;

    return F;
}

/**
 * @brief Adds the error state δx to the nominal INS state (right-multiplicative q)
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
    mat::set_block<ins_err::dtheta, ins_err::dtheta>(G, detail::attitude_reset_jacobian(dth));
    return G;
}


/** @brief Whether an INS can predict on an IMU sample over @p dt: every entry finite and dt not negative. One that is not would stay in the state and the covariance. */
template<typename T>
[[nodiscard]] constexpr bool imu_sample_usable(const ImuSample<T>& imu, T dt) {
    return entries_finite(imu.gyro) && entries_finite(imu.accel) && period_usable(dt);
}

} // namespace detail

/**
 * @brief Integrates one IMU sample into a state and propagates its error's covariance, for a filter you hold yourself.
 *
 * It is `InsNavigator::predict` on an `ErrorStateKalmanFilter` and an `InsState` of your own. An IMU
 * sample or a `dt` that is not finite, or a negative `dt`, changes neither.
 *
 * @param eskf  The 15-state error filter, with its process-noise density, such as one built from `design::ins_eskf`.
 * @param x     The state, which the strapdown mechanization moves over `dt`.
 * @param imu   The sample in the body frame: the angular rate [rad/s] and the specific force [m/s²].
 * @param dt    Time since the previous sample [s], over which the density is integrated.
 * @param frame Navigation frame, NED or ENU.
 * @param g     Magnitude of gravity [m/s²] (default: `kStandardGravity`).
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
    const auto F = detail::ins_error_jacobian(x.q, omega, a_b, dt);
    x = mechanize_step_from_corrected(x, omega, a_b, dt, frame, g);
    eskf.predict(F, dt);
}

/**
 * @brief Predicts the position of an antenna or a marker at a lever arm from the IMU.
 *
 * The prediction is @f$p + R(q)\,\ell@f$, the position the state puts the antenna at.
 *
 * @param x          The state.
 * @param lever_body Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0).
 * @return The antenna's position in the navigation frame [m].
 */
template<typename T = double>
constexpr Vec3<T> ins_aid_position(
    const InsState<T>& x,
    const Vec3<T>&     lever_body = Vec3<T>{}
) {
    return x.p + x.q.rotate(lever_body);
}

namespace detail {

/**
 * @brief Adds the filter's correction to @p x and resets the error state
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
 * @brief One aiding reading, behind @p gate (NoGate or an InnovationGate), on one stored state
 *        (correct_estimate): @p form(x̂, H) fills H at the state and returns the innovation, and the
 *        state is corrected only when the reading is taken
 *
 * @return The innovation, the entries past the reading's size 0
 */
template<const auto& Pattern, size_t NY, typename T, typename Gate, typename Form>
constexpr ColVec<kInsMeasDim, T> ins_correct(
    ErrorStateKalmanFilter<kInsErrorDim, T>& eskf, InsState<T>& x, const Matrix<NY, NY, T>& R, const Gate& gate, const Form& form
) {
    return correct_estimate(x, [&eskf, &R, &gate, &form](InsState<T>& xhat) {
        PatternMatrix<Pattern, T> H{};
        const ColVec<NY, T>       nu = form(xhat, H);
        if (update_behind_gate(eskf, nu, H, R, gate) == UpdateStatus::ok) {
            ins_apply_correction(eskf, xhat);
        }
        ColVec<kInsMeasDim, T> seen{};
        for (size_t i = 0; i < NY; ++i) {
            seen[i] = nu[i];
        }
        return seen;
    });
}

/** @brief The position reading of ins_update_position, behind @p gate. */
template<typename T, typename Gate>
constexpr ColVec<kInsMeasDim, T> ins_correct_position(
    ErrorStateKalmanFilter<kInsErrorDim, T>& eskf, InsState<T>& x, const Vec3<T>& p_meas, const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos, const Vec3<T>& lever_body, const Gate& gate
) {
    return ins_correct<kInsPositionPattern>(eskf, x, R_pos, gate, [p_meas, lever_body](const InsState<T>& xhat, PatternMatrix<kInsPositionPattern, T>& H) {
        // H_p = I on δp; H_θ = −R[ℓ]× for right-multiplicative attitude error
        const Mat3<T> R = xhat.q.to_dcm().matrix();
        mat::set_block<0, ins_err::dtheta>(H, Mat3<T>((R * skew_sym(lever_body)) * (-T{1})));
        const Vec3<T> p_pred = ins_aid_position(xhat, lever_body);
        return ColVec<kInsMeasDim, T>{p_meas[0] - p_pred[0], p_meas[1] - p_pred[1], p_meas[2] - p_pred[2]};
    });
}

/** @brief The velocity reading of ins_update_velocity, behind @p gate. */
template<typename T, typename Gate>
constexpr ColVec<kInsMeasDim, T> ins_correct_velocity(
    ErrorStateKalmanFilter<kInsErrorDim, T>& eskf, InsState<T>& x, const Vec3<T>& v_meas, const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel, const Gate& gate
) {
    return ins_correct<kInsVelocityPattern>(eskf, x, R_vel, gate, [v_meas](const InsState<T>& xhat, const PatternMatrix<kInsVelocityPattern, T>& /*H*/) {
        return ColVec<kInsMeasDim, T>{v_meas[0] - xhat.v[0], v_meas[1] - xhat.v[1], v_meas[2] - xhat.v[2]};
    });
}

/** @brief The heading reading of ins_update_heading, behind @p gate: one that is not finite is refused before it is wrapped. */
template<typename T, typename Gate>
constexpr ColVec<kInsMeasDim, T> ins_correct_heading(
    ErrorStateKalmanFilter<kInsErrorDim, T>& eskf, InsState<T>& x, T psi_meas, const Matrix<1, 1, T>& R_psi, NavFrame frame, const Vec3<T>& body_axis, const Gate& gate
) {
    if (!damp::isfinite(psi_meas)) {
        refuse_update(eskf);
        return {};
    }
    return ins_correct<kInsHeadingPattern>(eskf, x, R_psi, gate, [psi_meas, frame, body_axis](const InsState<T>& xhat, PatternMatrix<kInsHeadingPattern, T>& H) {
        const Vec3<T> f = xhat.q.rotate(body_axis);
        // ∂f/∂δθ = −R [e]×  (right mult); H_θ = (∂ψ/∂f)(∂f/∂δθ)
        const Mat3<T> R = xhat.q.to_dcm().matrix();
        const Mat3<T> dfdth = (R * skew_sym(body_axis)) * (-T{1});
        mat::set_block<0, ins_err::dtheta>(H, Matrix<1, 3, T>(dheading_dforward(f, frame) * dfdth));
        return ColVec<1, T>{damp::wrap_pi(psi_meas - heading_from_forward_nav(f, frame))};
    });
}

/** @brief The orientation reading of ins_update_orientation, behind @p gate: one that is not finite, or of zeros, is refused. */
template<typename T, typename Gate>
constexpr ColVec<kInsMeasDim, T> ins_correct_orientation(
    ErrorStateKalmanFilter<kInsErrorDim, T>& eskf, InsState<T>& x, const Quaternion<T>& q_meas, const Matrix<3, 3, T>& R_att, const Gate& gate
) {
    if (!damp::finite_positive(q_meas.norm_squared())) { // a NaN or an Inf entry carries into the sum
        refuse_update(eskf);
        return {};
    }
    return ins_correct<kInsOrientationPattern>(eskf, x, R_att, gate, [q_meas](const InsState<T>& xhat, const PatternMatrix<kInsOrientationPattern, T>& /*H*/) {
        const Vec3<T> dth = (xhat.q.conjugate() * q_meas).normalized().log();
        return ColVec<3, T>{dth[0], dth[1], dth[2]};
    });
}

} // namespace detail

/**
 * @brief Computes the heading of a baseline between two antennas, from north toward east, for `update_heading`.
 *
 * @param baseline_nav The secondary antenna's position less the primary's, in the navigation frame [m].
 * @param frame        Navigation frame, NED or ENU.
 * @return The heading [rad], in [−π, π]: 0 north and π/2 east.
 */
template<typename T = double>
[[nodiscard]] constexpr T heading_from_baseline_nav(const Vec3<T>& baseline_nav, NavFrame frame) {
    return detail::heading_from_forward_nav(baseline_nav, frame);
}

/**
 * @brief Corrects a state with a position reading, y = p + R·ℓ with the lever arm ℓ, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_position`. It returns nothing: the filter's `last_status()` says whether the
 * reading was taken, and the state is corrected only when it was.
 *
 * @param eskf       The 15-state error filter.
 * @param x          The state, corrected when the reading is taken.
 * @param p_meas     Position of the antenna or the marker, in the navigation frame [m].
 * @param R_pos      Covariance of the reading [m²].
 * @param lever_body Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0).
 */
template<typename T = double>
constexpr void ins_update_position(
    ErrorStateKalmanFilter<kInsErrorDim, T>&   eskf,
    InsState<T>&                               x,
    const Vec3<T>&                             p_meas,
    const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
    const Vec3<T>&                             lever_body = Vec3<T>{}
) {
    static_cast<void>(detail::ins_correct_position(eskf, x, p_meas, R_pos, lever_body, detail::NoGate{}));
}

/**
 * @brief Corrects a state with a position reading unless its NIS passes the gate's threshold, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_position` with a gate. A reading the gate rejects changes nothing, and the
 * filter's `last_status()` is `rejected`.
 *
 * @param eskf       The 15-state error filter.
 * @param x          The state, corrected when the reading is taken.
 * @param p_meas     Position of the antenna or the marker, in the navigation frame [m].
 * @param R_pos      Covariance of the reading [m²].
 * @param gate       The largest NIS taken, a χ² quantile for 3 degrees of freedom, such as `{.max_nis = 11.34F}`.
 * @param lever_body Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0).
 */
template<typename T = double>
constexpr void ins_update_position(
    ErrorStateKalmanFilter<kInsErrorDim, T>&   eskf,
    InsState<T>&                               x,
    const Vec3<T>&                             p_meas,
    const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
    const design::InnovationGate<T>&           gate,
    const Vec3<T>&                             lever_body = Vec3<T>{}
) {
    static_cast<void>(detail::ins_correct_position(eskf, x, p_meas, R_pos, lever_body, gate));
}

/**
 * @brief Corrects a state with a velocity reading at the IMU, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_velocity`. A lever arm is not modeled: take its velocity, the angular rate
 * times the arm, off the reading first.
 *
 * @param eskf   The 15-state error filter.
 * @param x      The state, corrected when the reading is taken.
 * @param v_meas Velocity in the navigation frame [m/s].
 * @param R_vel  Covariance of the reading [(m/s)²].
 */
template<typename T = double>
constexpr void ins_update_velocity(
    ErrorStateKalmanFilter<kInsErrorDim, T>&   eskf,
    InsState<T>&                               x,
    const Vec3<T>&                             v_meas,
    const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel
) {
    static_cast<void>(detail::ins_correct_velocity(eskf, x, v_meas, R_vel, detail::NoGate{}));
}

/**
 * @brief Corrects a state with a velocity reading unless its NIS passes the gate's threshold, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_velocity` with a gate.
 *
 * @param eskf   The 15-state error filter.
 * @param x      The state, corrected when the reading is taken.
 * @param v_meas Velocity in the navigation frame [m/s].
 * @param R_vel  Covariance of the reading [(m/s)²].
 * @param gate   The largest NIS taken, a χ² quantile for 3 degrees of freedom.
 */
template<typename T = double>
constexpr void ins_update_velocity(
    ErrorStateKalmanFilter<kInsErrorDim, T>&   eskf,
    InsState<T>&                               x,
    const Vec3<T>&                             v_meas,
    const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel,
    const design::InnovationGate<T>&           gate
) {
    static_cast<void>(detail::ins_correct_velocity(eskf, x, v_meas, R_vel, gate));
}

/**
 * @brief Corrects a state with a velocity of zero while the IMU is known to be at rest (ZUPT), for a filter you hold yourself.
 *
 * It is `InsNavigator::update_zupt`.
 *
 * @param eskf   The 15-state error filter.
 * @param x      The state, corrected when the reading is taken.
 * @param R_zupt Covariance of the zero velocity [(m/s)²].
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
 * @brief Corrects a state with a velocity of zero unless its NIS passes the gate's threshold, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_zupt` with a gate, which rejects a stop declared while the body still moves.
 *
 * @param eskf   The 15-state error filter.
 * @param x      The state, corrected when the reading is taken.
 * @param R_zupt Covariance of the zero velocity [(m/s)²].
 * @param gate   The largest NIS taken, a χ² quantile for 3 degrees of freedom.
 */
template<typename T = double>
constexpr void ins_update_zupt(
    ErrorStateKalmanFilter<kInsErrorDim, T>&   eskf,
    InsState<T>&                               x,
    const Matrix<kInsMeasDim, kInsMeasDim, T>& R_zupt,
    const design::InnovationGate<T>&           gate
) {
    ins_update_velocity(eskf, x, Vec3<T>{T{0}, T{0}, T{0}}, R_zupt, gate);
}

/**
 * @brief Corrects a state with a heading reading, such as a dual-antenna baseline's or a compass's, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_heading`. The innovation, the reading less the heading of `body_axis` in
 * the state, is wrapped to half a turn either way. A heading that is not finite is refused, as every
 * reading is (`last_status()`).
 *
 * @param eskf      The 15-state error filter.
 * @param x         The state, corrected when the reading is taken.
 * @param psi_meas  Heading of the body axis [rad], from north toward east, as `heading()` gives it.
 * @param R_psi     Variance of the reading [rad²], a 1×1 matrix.
 * @param frame     Navigation frame, NED or ENU.
 * @param body_axis Direction of the antennas' baseline in the body frame, of any length (default: +x, forward).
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
    static_cast<void>(detail::ins_correct_heading(eskf, x, psi_meas, R_psi, frame, body_axis, detail::NoGate{}));
}

/**
 * @brief Corrects a state with a heading reading unless its NIS passes the gate's threshold, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_heading` with a gate.
 *
 * @param eskf      The 15-state error filter.
 * @param x         The state, corrected when the reading is taken.
 * @param psi_meas  Heading of the body axis [rad], from north toward east, as `heading()` gives it.
 * @param R_psi     Variance of the reading [rad²], a 1×1 matrix.
 * @param gate      The largest NIS taken, a χ² quantile for 1 degree of freedom, such as `{.max_nis = 6.63F}`.
 * @param frame     Navigation frame, NED or ENU.
 * @param body_axis Direction of the antennas' baseline in the body frame, of any length (default: +x, forward).
 */
template<typename T = double>
constexpr void ins_update_heading(
    ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
    InsState<T>&                             x,
    T                                        psi_meas,
    const Matrix<1, 1, T>&                   R_psi,
    const design::InnovationGate<T>&         gate,
    NavFrame                                 frame,
    const Vec3<T>&                           body_axis = Vec3<T>{T{1}, T{0}, T{0}}
) {
    static_cast<void>(detail::ins_correct_heading(eskf, x, psi_meas, R_psi, frame, body_axis, gate));
}

/**
 * @brief Corrects a state with an orientation reading, such as a motion-capture system's, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_orientation`. The innovation is the rotation from the state's orientation to
 * the reading, in the body frame, @f$\delta\theta = \log(q^{-1} \otimes q_{\mathrm{meas}})@f$. A reading
 * that is not finite, or a quaternion of zeros, which is no orientation, is refused (`last_status()`).
 *
 * @param eskf   The 15-state error filter.
 * @param x      The state, corrected when the reading is taken.
 * @param q_meas Orientation, body to navigation frame, normalized here.
 * @param R_att  Covariance of its rotation error in the body frame [rad²].
 */
template<typename T = double>
constexpr void ins_update_orientation(
    ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
    InsState<T>&                             x,
    const Quaternion<T>&                     q_meas,
    const Matrix<3, 3, T>&                   R_att
) {
    static_cast<void>(detail::ins_correct_orientation(eskf, x, q_meas, R_att, detail::NoGate{}));
}

/**
 * @brief Corrects a state with an orientation reading unless its NIS passes the gate's threshold, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_orientation` with a gate.
 *
 * @param eskf   The 15-state error filter.
 * @param x      The state, corrected when the reading is taken.
 * @param q_meas Orientation, body to navigation frame, normalized here.
 * @param R_att  Covariance of its rotation error in the body frame [rad²].
 * @param gate   The largest NIS taken, a χ² quantile for 3 degrees of freedom.
 */
template<typename T = double>
constexpr void ins_update_orientation(
    ErrorStateKalmanFilter<kInsErrorDim, T>& eskf,
    InsState<T>&                             x,
    const Quaternion<T>&                     q_meas,
    const Matrix<3, 3, T>&                   R_att,
    const design::InnovationGate<T>&         gate
) {
    static_cast<void>(detail::ins_correct_orientation(eskf, x, q_meas, R_att, gate));
}

/**
 * @brief Corrects a state with a position, then an orientation, such as a camera's pose, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_pose`. The lever arm applies to the position. A refused position stops the
 * update, and the orientation is not used.
 *
 * @param eskf       The 15-state error filter.
 * @param x          The state, corrected by each reading taken.
 * @param p_meas     Position of the marker, in the navigation frame [m].
 * @param q_meas     Orientation, body to navigation frame.
 * @param R_pos      Covariance of the position [m²].
 * @param R_att      Covariance of the orientation's rotation error in the body frame [rad²].
 * @param lever_body Position of the marker from the IMU, in the body frame [m] (default: 0).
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
 * @brief Corrects a state with a position, then an orientation, each unless its NIS passes the gate's threshold, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_pose` with a gate. A position that is refused or rejected stops the update, and
 * the orientation is not used.
 *
 * @param eskf       The 15-state error filter.
 * @param x          The state, corrected by each reading taken.
 * @param p_meas     Position of the marker, in the navigation frame [m].
 * @param q_meas     Orientation, body to navigation frame.
 * @param R_pos      Covariance of the position [m²].
 * @param R_att      Covariance of the orientation's rotation error in the body frame [rad²].
 * @param gate       The largest NIS taken of each of the two readings, a χ² quantile for 3 degrees of freedom.
 * @param lever_body Position of the marker from the IMU, in the body frame [m] (default: 0).
 */
template<typename T = double>
constexpr void ins_update_pose(
    ErrorStateKalmanFilter<kInsErrorDim, T>&   eskf,
    InsState<T>&                               x,
    const Vec3<T>&                             p_meas,
    const Quaternion<T>&                       q_meas,
    const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
    const Matrix<3, 3, T>&                     R_att,
    const design::InnovationGate<T>&           gate,
    const Vec3<T>&                             lever_body = Vec3<T>{}
) {
    ins_update_position(eskf, x, p_meas, R_pos, gate, lever_body);
    if (eskf.last_status() == UpdateStatus::ok) {
        ins_update_orientation(eskf, x, q_meas, R_att, gate);
    }
}

/**
 * @brief Corrects a state with a position, then a heading, such as a dual-antenna GNSS receiver's, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_pose_heading`. A refused position stops the update, and the heading is not
 * used.
 *
 * @param eskf       The 15-state error filter.
 * @param x          The state, corrected by each reading taken.
 * @param p_meas     Position of the antenna, in the navigation frame [m].
 * @param psi_meas   Heading of the body axis [rad], from north toward east.
 * @param R_pos      Covariance of the position [m²].
 * @param R_psi      Variance of the heading [rad²], a 1×1 matrix.
 * @param frame      Navigation frame, NED or ENU.
 * @param lever_body Position of the antenna from the IMU, in the body frame [m] (default: 0).
 * @param body_axis  Direction of the antennas' baseline in the body frame (default: +x, forward).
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

/**
 * @brief Corrects a state with a position, then a heading, each unless its NIS passes its gate's threshold, for a filter you hold yourself.
 *
 * It is `InsNavigator::update_pose_heading` with a gate for each reading, as they differ in size. A position
 * that is refused or rejected stops the update, and the heading is not used.
 *
 * @param eskf       The 15-state error filter.
 * @param x          The state, corrected by each reading taken.
 * @param p_meas     Position of the antenna, in the navigation frame [m].
 * @param psi_meas   Heading of the body axis [rad], from north toward east.
 * @param R_pos      Covariance of the position [m²].
 * @param R_psi      Variance of the heading [rad²], a 1×1 matrix.
 * @param gate_pos   The largest NIS taken of the position, a χ² quantile for 3 degrees of freedom.
 * @param gate_psi   The largest NIS taken of the heading, a χ² quantile for 1 degree of freedom.
 * @param frame      Navigation frame, NED or ENU.
 * @param lever_body Position of the antenna from the IMU, in the body frame [m] (default: 0).
 * @param body_axis  Direction of the antennas' baseline in the body frame (default: +x, forward).
 */
template<typename T = double>
constexpr void ins_update_pose_heading(
    ErrorStateKalmanFilter<kInsErrorDim, T>&   eskf,
    InsState<T>&                               x,
    const Vec3<T>&                             p_meas,
    T                                          psi_meas,
    const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
    const Matrix<1, 1, T>&                     R_psi,
    const design::InnovationGate<T>&           gate_pos,
    const design::InnovationGate<T>&           gate_psi,
    NavFrame                                   frame,
    const Vec3<T>&                             lever_body = Vec3<T>{},
    const Vec3<T>&                             body_axis = Vec3<T>{T{1}, T{0}, T{0}}
) {
    ins_update_position(eskf, x, p_meas, R_pos, gate_pos, lever_body);
    if (eskf.last_status() == UpdateStatus::ok) {
        ins_update_heading(eskf, x, psi_meas, R_psi, gate_psi, frame, body_axis);
    }
}

// =============================================================================
// InsNavigator (Design → Deploy runtime)
// =============================================================================

/**
 * @brief Runs a strapdown inertial navigator, which estimates position, velocity, orientation, and the IMU's
 *        biases from an IMU and aiding readings.
 *
 * Call `predict(imu, dt)` at every IMU sample, with the time since the previous one, and the update of each
 * aiding reading when it arrives, in any order and at any rate:
 *
 * @code
 * constexpr auto kDesign = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2,
 *                                            .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3,
 *                                            .position_std = 0.5});
 * static constinit InsNavigator nav{kDesign.as<float>()}; // in NED, the default
 * // each IMU sample:
 * nav.predict({.gyro = gyro, .accel = accel}, dt);
 * // each GNSS fix, in meters about an origin, the antenna at lever_arm from the IMU:
 * nav.update_position(ned_from_geodetic(fix, origin).as<float>(), lever_arm);
 * if (nav.last_status() != UpdateStatus::ok) { } // the reading was not taken
 *
 * const InsState<float>& x = nav.state(); // x.p, x.v, x.q, x.b_g, x.b_a
 * const float            psi = nav.heading(); // [rad], from north toward east
 * @endcode
 *
 * The IMU sample (an ImuSample) is in the body frame: `gyro` in rad/s and `accel`, the specific force, in
 * m/s². At rest and level the accelerometer reads (0, 0, +g) with the body's axes along ENU, and (0, 0, −g)
 * with them along NED. The state (an InsState) holds the position `p` [m] and the velocity `v` [m/s] in the
 * navigation frame, the orientation `q`, body to navigation, and the biases `b_g` [rad/s] and `b_a` [m/s²]
 * in the body frame.
 *
 * The navigation frame is a local level frame, NED by default or ENU, on a flat Earth: the Earth's rate and
 * the curvature are not modeled. Between aiding readings the position drifts without bound.
 *
 * A reading that is not finite, or whose innovation covariance is not positive definite, is refused: the
 * estimate and its covariance stay as they were. So is an IMU sample that is not finite, or a dt that is
 * negative or not finite.
 *
 * Every update takes an InnovationGate after its reading's covariance, or after the reading where the
 * covariance is the design's: `nav.update_position(p, {.max_nis = 11.34F}, lever_arm)`. A reading whose
 * normalized innovation squared passes it, such as a GNSS multipath jump, is `rejected`, and nothing changed.
 * The threshold is a χ² quantile for the reading's size: 11.34 rejects 1 % of good readings of 3 entries, and
 * 6.63 of a heading. `nis()`, `log_likelihood()`, and `innovation()` read the last reading taken or rejected. A
 * filter that is wrong and sure of it rejects every good reading, so give the start-up its real uncertainty, and
 * after a run of rejections restart it with `reset(x0, P0)`.
 *
 * A reading is applied to the state as it is now. For one that arrives late, such as a GNSS fix 50 to 200 ms
 * after its epoch, run the navigator in a `DelayedInsNavigator`.
 *
 * The functions under Related functions, `ins_predict` and the `ins_update_*`, are the same steps on an
 * `ErrorStateKalmanFilter<15, T>` and an `InsState` you hold yourself, to add a reading the navigator does
 * not take.
 *
 * `valid()` is false for a navigator built from a failed design, or from a noise density, an initial
 * covariance, or a position covariance that is not positive semidefinite and finite. None of these compiles
 * when constant-evaluated. At run time the navigator then changes nothing and refuses every reading.
 *
 * @par Algorithm
 * The navigator integrates the nominal state with @f$\omega = \omega_m - b_g@f$, @f$a_b = a_m - b_a@f$, and
 * @f$a_n = R(q)\,a_b + g_n@f$:
 * @f[
 *   p \leftarrow p + v\,\Delta t + \tfrac12 a_n \Delta t^2, \qquad
 *   v \leftarrow v + a_n \Delta t, \qquad
 *   q \leftarrow q \otimes \bigl(1,\ \tfrac12 \omega \Delta t\bigr),
 * @f]
 * with q then normalized. An ErrorStateKalmanFilter estimates the error
 * @f$\delta x = [\delta\theta;\ \delta v;\ \delta p;\ \delta b_g;\ \delta b_a]@f$ on the first-order
 * transition @f$F = I + F_c \Delta t@f$ of
 * @f[
 *   \dot{\delta\theta} = -[\omega]_\times \delta\theta - \delta b_g, \qquad
 *   \dot{\delta v} = -R\,[a_b]_\times \delta\theta - R\,\delta b_a, \qquad
 *   \dot{\delta p} = \delta v ,
 * @f]
 * with the biases constant but for their walk. Each reading corrects the error, which is added to the
 * nominal state and reset to zero.
 *
 * @tparam T Scalar type (default: float).
 *
 * @note Compare with MATLAB®'s insfilterErrorState and `insEKF`, which fuse an IMU with GNSS and other
 *       aiding readings, in NED by default too.
 *
 * @see design::ins_eskf
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
 * @see "Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems" (Groves, 2013)
 */
template<typename T = float>
class InsNavigator {
    template<typename>
    friend class InsNavigator;

    // ---- members ------------------------------------------------------------------------

    ErrorStateKalmanFilter<kInsErrorDim, T> eskf_{};                        ///< The error state and its covariance
    Matrix<kInsMeasDim, kInsMeasDim, T>     R_pos_{};                       ///< Default position measurement noise (the design's R)
    InsState<T>                             x_{};                           ///< The nominal state: orientation, velocity, position, and the two biases
    ColVec<kInsMeasDim, T>                  innovation_{};                  ///< The innovation of the last aiding reading taken or rejected, 0 past its size
    NavFrame                                frame_{NavFrame::NED};          ///< The navigation frame, NED or ENU
    T                                       g_{kStandardGravity<T>};        ///< The magnitude of gravity [m/s²]
    UpdateStatus                            last_status_{UpdateStatus::ok}; ///< What the last aiding update did, or refused for an IMU sample since
    bool                                    position_noise_valid_{true};    ///< R_pos_ is a covariance

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a navigator with no design, which is not `valid()` until it is assigned one. */
    constexpr InsNavigator() = default;

    /**
     * @brief Constructs the navigator from its design, in any scalar, at the origin, at rest, and at the identity.
     *
     * A failed design does not compile when constant-evaluated, and the error names its status. At run time
     * the navigator is not valid().
     *
     * @param result The design, from `design::ins_eskf`.
     * @param frame  Navigation frame, which sets the direction of gravity and the heading (default: NED).
     * @param g      Magnitude of gravity [m/s²] (default: 9.80665).
     */
    template<typename U>
    constexpr InsNavigator( // NOLINT(google-explicit-constructor): assign-from-design
        const design::ESKFResult<kInsErrorDim, kInsMeasDim, U>& result, NavFrame frame = NavFrame::NED, T g = kStandardGravity<T>
    )
        : eskf_(result),
          R_pos_(damp::as<T>(result.R)),
          frame_(frame),
          g_(g),
          position_noise_valid_(detail::runnable_covariance(R_pos_)) {
        x_.q = Quaternion<T>::identity();
    }

    /**
     * @brief Constructs the navigator from the covariances themselves, without a design.
     *
     * `InsNavigator nav{design::KalmanNoise{.Q = Qc, .R = R_pos}, design::InitialCovariance{.P0 = P0}}`. The start is
     * required, as no covariance of a position suits every navigator.
     *
     * A matrix that is not positive semidefinite and finite does not compile when constant-evaluated. At run
     * time the navigator is not valid().
     *
     * @param noise The noise: Q a density on the rate of the error state, and R the covariance of a position reading [m²], the default of `update_position`.
     * @param start The covariance of the error state at the start: the orientation's, the velocity's, the position's, and the two biases'.
     * @param frame Navigation frame, which sets the direction of gravity and the heading (default: NED).
     * @param g     Magnitude of gravity [m/s²] (default: 9.80665).
     */
    constexpr InsNavigator(
        const design::KalmanNoise<kInsErrorDim, kInsMeasDim, T>& noise,
        const design::InitialCovariance<kInsErrorDim, T>&        start,
        NavFrame                                                 frame = NavFrame::NED,
        T                                                        g = kStandardGravity<T>
    )
        : eskf_(design::KalmanNoise<kInsErrorDim, 0, T>{.Q = noise.Q}, start),
          R_pos_(noise.R),
          frame_(frame),
          g_(g),
          position_noise_valid_(detail::runnable_covariance(noise.R)) {
        x_.q = Quaternion<T>::identity();
    }

    /** @brief Constructs the same navigator in another scalar, with its state, covariance, last status, and innovation. */
    template<typename U>
    constexpr explicit InsNavigator(const InsNavigator<U>& other)
        : eskf_(other.filter()),
          R_pos_(damp::as<T>(other.R_pos_)),
          x_{},
          innovation_(damp::as<T>(other.innovation_)),
          frame_(other.frame()),
          g_(static_cast<T>(other.gravity())),
          last_status_(other.last_status_),
          position_noise_valid_(other.position_noise_valid_) {
        x_.q = Quaternion<T>{other.state().q};
        x_.v = Vec3<T>{damp::as<T>(other.state().v)};
        x_.p = Vec3<T>{damp::as<T>(other.state().p)};
        x_.b_g = Vec3<T>{damp::as<T>(other.state().b_g)};
        x_.b_a = Vec3<T>{damp::as<T>(other.state().b_a)};
    }

    /** @brief Converts the navigator to scalar type U, with its state. */
    template<typename U>
    [[nodiscard]] constexpr InsNavigator<U> as() const {
        return InsNavigator<U>(*this);
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Integrates one IMU sample into the state and propagates the covariance over `dt`.
     *
     * A sample that is not finite, a `dt` that is negative or not finite, or any sample on a navigator that is
     * not valid(), is refused: the state and the covariance are held, and `last_status()` is refused until the
     * next aiding reading.
     *
     * @param imu The sample in the body frame: the angular rate [rad/s] and the specific force [m/s²], as read.
     * @param dt  Time since the previous sample [s].
     */
    constexpr void predict(const ImuSample<T>& imu, T dt) {
        if (!valid() || !detail::imu_sample_usable(imu, dt)) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        ins_predict(eskf_, x_, imu, dt, frame_, g_);
    }

    /**
     * @brief Corrects the state with a position reading, with the design's covariance.
     *
     * @param p_meas     Position of the antenna or the marker, in the navigation frame [m].
     * @param lever_body Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0).
     */
    constexpr void update_position(const Vec3<T>& p_meas, const Vec3<T>& lever_body = Vec3<T>{}) { update_position(p_meas, R_pos_, lever_body); }

    /**
     * @brief Corrects the state with a position reading unless its NIS passes the gate's threshold, with the design's covariance.
     *
     * A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS that failed.
     *
     * @param p_meas     Position of the antenna or the marker, in the navigation frame [m].
     * @param gate       The largest NIS taken, a χ² quantile for 3 degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings.
     * @param lever_body Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0).
     */
    constexpr void update_position(const Vec3<T>& p_meas, const design::InnovationGate<T>& gate, const Vec3<T>& lever_body = Vec3<T>{}) {
        update_position(p_meas, R_pos_, gate, lever_body);
    }

    /**
     * @brief Corrects the state with a position reading that has a covariance of its own.
     *
     * @param p_meas     Position of the antenna or the marker, in the navigation frame [m].
     * @param R_pos      Covariance of the reading [m²].
     * @param lever_body Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0).
     */
    constexpr void update_position(const Vec3<T>& p_meas, const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos, const Vec3<T>& lever_body = Vec3<T>{}) {
        aid([&] { return detail::ins_correct_position(eskf_, x_, p_meas, R_pos, lever_body, detail::NoGate{}); });
    }

    /**
     * @brief Corrects the state with a position reading that has a covariance of its own, unless its NIS passes the gate's threshold.
     *
     * @param p_meas     Position of the antenna or the marker, in the navigation frame [m].
     * @param R_pos      Covariance of the reading [m²].
     * @param gate       The largest NIS taken, a χ² quantile for 3 degrees of freedom.
     * @param lever_body Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0).
     */
    constexpr void update_position(
        const Vec3<T>& p_meas, const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos, const design::InnovationGate<T>& gate, const Vec3<T>& lever_body = Vec3<T>{}
    ) {
        aid([&] { return detail::ins_correct_position(eskf_, x_, p_meas, R_pos, lever_body, gate); });
    }

    /**
     * @brief Corrects the state with a velocity reading at the IMU.
     *
     * A lever arm is not modeled: take its velocity, the angular rate times the arm, off the reading first.
     *
     * @param v_meas Velocity in the navigation frame [m/s].
     * @param R_vel  Covariance of the reading [(m/s)²].
     */
    constexpr void update_velocity(const Vec3<T>& v_meas, const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel) {
        aid([&] { return detail::ins_correct_velocity(eskf_, x_, v_meas, R_vel, detail::NoGate{}); });
    }

    /**
     * @brief Corrects the state with a velocity reading at the IMU, unless its NIS passes the gate's threshold.
     *
     * @param v_meas Velocity in the navigation frame [m/s].
     * @param R_vel  Covariance of the reading [(m/s)²].
     * @param gate   The largest NIS taken, a χ² quantile for 3 degrees of freedom.
     */
    constexpr void update_velocity(const Vec3<T>& v_meas, const Matrix<kInsMeasDim, kInsMeasDim, T>& R_vel, const design::InnovationGate<T>& gate) {
        aid([&] { return detail::ins_correct_velocity(eskf_, x_, v_meas, R_vel, gate); });
    }

    /**
     * @brief Corrects the state with a velocity of zero, while the IMU is known to be at rest.
     *
     * @param R_zupt Covariance of the zero velocity [(m/s)²].
     */
    constexpr void update_zupt(const Matrix<kInsMeasDim, kInsMeasDim, T>& R_zupt) { update_velocity(Vec3<T>{}, R_zupt); }

    /**
     * @brief Corrects the state with a velocity of zero, unless its NIS passes the gate's threshold.
     *
     * The gate rejects a stop that was declared while the body still moves.
     *
     * @param R_zupt Covariance of the zero velocity [(m/s)²].
     * @param gate   The largest NIS taken, a χ² quantile for 3 degrees of freedom.
     */
    constexpr void update_zupt(const Matrix<kInsMeasDim, kInsMeasDim, T>& R_zupt, const design::InnovationGate<T>& gate) { update_velocity(Vec3<T>{}, R_zupt, gate); }

    /**
     * @brief Corrects the state with a heading reading, such as a dual-antenna baseline's or a compass's.
     *
     * The innovation is wrapped to half a turn either way. While the axis points near the vertical its heading
     * carries no information, and the reading corrects nothing.
     *
     * @param psi_meas  Heading of the body axis [rad], from north toward east, as `heading()` gives it.
     * @param R_psi     Variance of the reading [rad²], a 1×1 matrix.
     * @param body_axis Direction of the antennas' baseline in the body frame, of any length (default: +x, forward).
     */
    constexpr void update_heading(T psi_meas, const Matrix<1, 1, T>& R_psi, const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}}) {
        aid([&] { return detail::ins_correct_heading(eskf_, x_, psi_meas, R_psi, frame_, body_axis, detail::NoGate{}); });
    }

    /**
     * @brief Corrects the state with a heading reading, unless its NIS passes the gate's threshold.
     *
     * @param psi_meas  Heading of the body axis [rad], from north toward east, as `heading()` gives it.
     * @param R_psi     Variance of the reading [rad²], a 1×1 matrix.
     * @param gate      The largest NIS taken, a χ² quantile for 1 degree of freedom: `{.max_nis = 6.63F}` rejects 1 % of good readings.
     * @param body_axis Direction of the antennas' baseline in the body frame, of any length (default: +x, forward).
     */
    constexpr void update_heading(T psi_meas, const Matrix<1, 1, T>& R_psi, const design::InnovationGate<T>& gate, const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}}) {
        aid([&] { return detail::ins_correct_heading(eskf_, x_, psi_meas, R_psi, frame_, body_axis, gate); });
    }

    /**
     * @brief Corrects the state with an orientation reading, such as a motion-capture system's.
     *
     * A quaternion of zeros is refused, as a reading that is not finite is.
     *
     * @param q_meas Orientation, body to navigation frame, normalized here.
     * @param R_att  Covariance of its rotation error in the body frame [rad²].
     */
    constexpr void update_orientation(const Quaternion<T>& q_meas, const Matrix<3, 3, T>& R_att) {
        aid([&] { return detail::ins_correct_orientation(eskf_, x_, q_meas, R_att, detail::NoGate{}); });
    }

    /**
     * @brief Corrects the state with an orientation reading, unless its NIS passes the gate's threshold.
     *
     * @param q_meas Orientation, body to navigation frame, normalized here.
     * @param R_att  Covariance of its rotation error in the body frame [rad²].
     * @param gate   The largest NIS taken, a χ² quantile for 3 degrees of freedom.
     */
    constexpr void update_orientation(const Quaternion<T>& q_meas, const Matrix<3, 3, T>& R_att, const design::InnovationGate<T>& gate) {
        aid([&] { return detail::ins_correct_orientation(eskf_, x_, q_meas, R_att, gate); });
    }

    /**
     * @brief Corrects the state with a position, then an orientation, such as a camera's pose.
     *
     * A refused position stops the update, and the orientation is not used.
     *
     * @param p_meas     Position of the marker, in the navigation frame [m].
     * @param q_meas     Orientation, body to navigation frame.
     * @param R_pos      Covariance of the position [m²].
     * @param R_att      Covariance of the orientation's rotation error in the body frame [rad²].
     * @param lever_body Position of the marker from the IMU, in the body frame [m] (default: 0).
     */
    constexpr void update_pose(
        const Vec3<T>&                             p_meas,
        const Quaternion<T>&                       q_meas,
        const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
        const Matrix<3, 3, T>&                     R_att,
        const Vec3<T>&                             lever_body = Vec3<T>{}
    ) {
        update_position(p_meas, R_pos, lever_body);
        if (last_status_ == UpdateStatus::ok) {
            update_orientation(q_meas, R_att);
        }
    }

    /**
     * @brief Corrects the state with a position, then an orientation, each unless its NIS passes the gate's threshold.
     *
     * A position that is refused or rejected stops the update, and the orientation is not used.
     *
     * @param p_meas     Position of the marker, in the navigation frame [m].
     * @param q_meas     Orientation, body to navigation frame.
     * @param R_pos      Covariance of the position [m²].
     * @param R_att      Covariance of the orientation's rotation error in the body frame [rad²].
     * @param gate       The largest NIS taken of each of the two readings, a χ² quantile for 3 degrees of freedom.
     * @param lever_body Position of the marker from the IMU, in the body frame [m] (default: 0).
     */
    constexpr void update_pose(
        const Vec3<T>&                             p_meas,
        const Quaternion<T>&                       q_meas,
        const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
        const Matrix<3, 3, T>&                     R_att,
        const design::InnovationGate<T>&           gate,
        const Vec3<T>&                             lever_body = Vec3<T>{}
    ) {
        update_position(p_meas, R_pos, gate, lever_body);
        if (last_status_ == UpdateStatus::ok) {
            update_orientation(q_meas, R_att, gate);
        }
    }

    /**
     * @brief Corrects the state with a position, then a heading, such as a dual-antenna GNSS receiver's.
     *
     * A refused position stops the update, and the heading is not used.
     *
     * @param p_meas     Position of the antenna, in the navigation frame [m].
     * @param psi_meas   Heading of the body axis [rad], from north toward east.
     * @param R_pos      Covariance of the position [m²].
     * @param R_psi      Variance of the heading [rad²], a 1×1 matrix.
     * @param lever_body Position of the antenna from the IMU, in the body frame [m] (default: 0).
     * @param body_axis  Direction of the antennas' baseline in the body frame (default: +x, forward).
     */
    constexpr void update_pose_heading(
        const Vec3<T>&                             p_meas,
        T                                          psi_meas,
        const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
        const Matrix<1, 1, T>&                     R_psi,
        const Vec3<T>&                             lever_body = Vec3<T>{},
        const Vec3<T>&                             body_axis = Vec3<T>{T{1}, T{0}, T{0}}
    ) {
        update_position(p_meas, R_pos, lever_body);
        if (last_status_ == UpdateStatus::ok) {
            update_heading(psi_meas, R_psi, body_axis);
        }
    }

    /**
     * @brief Corrects the state with a position, then a heading, each unless its NIS passes its gate's threshold.
     *
     * Each reading has a gate of its own, as they differ in size. A position that is refused or rejected stops
     * the update, and the heading is not used.
     *
     * @param p_meas     Position of the antenna, in the navigation frame [m].
     * @param psi_meas   Heading of the body axis [rad], from north toward east.
     * @param R_pos      Covariance of the position [m²].
     * @param R_psi      Variance of the heading [rad²], a 1×1 matrix.
     * @param gate_pos   The largest NIS taken of the position, a χ² quantile for 3 degrees of freedom.
     * @param gate_psi   The largest NIS taken of the heading, a χ² quantile for 1 degree of freedom.
     * @param lever_body Position of the antenna from the IMU, in the body frame [m] (default: 0).
     * @param body_axis  Direction of the antennas' baseline in the body frame (default: +x, forward).
     */
    constexpr void update_pose_heading(
        const Vec3<T>&                             p_meas,
        T                                          psi_meas,
        const Matrix<kInsMeasDim, kInsMeasDim, T>& R_pos,
        const Matrix<1, 1, T>&                     R_psi,
        const design::InnovationGate<T>&           gate_pos,
        const design::InnovationGate<T>&           gate_psi,
        const Vec3<T>&                             lever_body = Vec3<T>{},
        const Vec3<T>&                             body_axis = Vec3<T>{T{1}, T{0}, T{0}}
    ) {
        update_position(p_meas, R_pos, gate_pos, lever_body);
        if (last_status_ == UpdateStatus::ok) {
            update_heading(psi_meas, R_psi, gate_psi, body_axis);
        }
    }

    // ---- state and frame ----------------------------------------------------------------

    /** @brief Returns the state: orientation, velocity, position, and the two biases. */
    [[nodiscard]] constexpr const InsState<T>& state() const { return x_; }
    /** @brief Returns the state, writable in place. The covariance does not follow a change. */
    [[nodiscard]] constexpr InsState<T>& state() { return x_; }
    /** @brief Returns the error-state filter, an `ErrorStateKalmanFilter<15, T>`, whose `covariance()` is that of the orientation's, velocity's, position's, and two biases' errors. */
    [[nodiscard]] constexpr const auto& filter() const { return eskf_; }
    /** @brief Returns the error-state filter, writable in place: its `set_process_noise(Q)` replaces the process noise. */
    [[nodiscard]] constexpr auto& filter() { return eskf_; }
    /** @brief Returns the navigation frame, NED or ENU. */
    [[nodiscard]] constexpr NavFrame frame() const { return frame_; }
    /** @brief Returns the magnitude of gravity [m/s²]. */
    [[nodiscard]] constexpr T gravity() const { return g_; }

    /**
     * @brief Returns the horizontal heading of a body axis [rad], from north toward east.
     *
     * @param body_axis Direction in the body frame, of any length (default: +x, forward).
     */
    [[nodiscard]] constexpr T heading(const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}}) const {
        return damp::heading(x_.q, frame_, body_axis);
    }

    /**
     * @brief Overwrites the state. The covariance stays.
     *
     * @param x The state.
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite and for an
     *         orientation of norm 0.
     */
    [[nodiscard]] constexpr bool set_state(const InsState<T>& x) {
        if (!usable(x)) {
            return false;
        }
        x_ = x;
        return true;
    }
    /** @brief Changes the navigation frame. The state is not converted to it. */
    constexpr void set_frame(NavFrame frame) { frame_ = frame; }

    /**
     * @brief Restarts the navigator from a state and a covariance, and forgets the last status and the last reading's innovation and NIS.
     *
     * The noise, the frame, and the gravity stay.
     *
     * @param x0 The state.
     * @param P0 Covariance of its error: orientation, velocity, position, gyroscope bias, accelerometer bias.
     * @return True when the navigator restarted. False, with nothing changed, for an x0 that `set_state` refuses,
     *         and for a P0 that is not symmetric, positive semidefinite, and finite.
     */
    [[nodiscard]] constexpr bool reset(const InsState<T>& x0, const Matrix<kInsErrorDim, kInsErrorDim, T>& P0) {
        if (!usable(x0) || !eskf_.reset(ColVec<kInsErrorDim, T>{}, P0)) {
            return false;
        }
        x_ = x0;
        innovation_ = ColVec<kInsMeasDim, T>{};
        last_status_ = UpdateStatus::ok;
        return true;
    }

    // ---- status -------------------------------------------------------------------------

    /** @brief Returns true when the navigator runs: its design succeeded, or its covariances are positive semidefinite. */
    [[nodiscard]] constexpr bool valid() const { return eskf_.valid() && position_noise_valid_; }
    /**
     * @brief Returns whether the last aiding reading was taken (`ok`), refused (`refused`), or rejected by its gate (`rejected`).
     *
     * A `predict` that is refused sets `refused` too, until the next aiding reading.
     */
    constexpr UpdateStatus last_status() const { return last_status_; }
    /**
     * @brief Returns the innovation of the last aiding reading taken or rejected, the reading `nis()` is of: 0 before any.
     *
     * It is the reading less its prediction at the state before the update: 3 entries for a position [m], a
     * velocity [m/s], or an orientation (a rotation in the body frame [rad]), and entry 0 alone for a heading
     * [rad], the other two 0.
     */
    [[nodiscard]] constexpr const ColVec<kInsMeasDim, T>& innovation() const { return innovation_; }
    /** @brief Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last aiding reading taken or rejected, S = H·P·Hᵀ + R: 0 before any. */
    [[nodiscard]] constexpr T nis() const { return eskf_.nis(); }
    /** @brief Returns the Gaussian log-likelihood of the last aiding reading taken or rejected, −½(NIS + log det S + n·log 2π) for its n entries: 0 before any. */
    [[nodiscard]] constexpr T log_likelihood() const { return eskf_.log_likelihood(); }

private:
    // ---- state helpers ------------------------------------------------------------------

    /** @brief Whether @p x is a state to run from: every entry finite, and an orientation with a norm. */
    [[nodiscard]] static constexpr bool usable(const InsState<T>& x) {
        return damp::finite_positive(x.q.norm_squared()) && detail::entries_finite(x.v) && detail::entries_finite(x.p) && detail::entries_finite(x.b_g)
            && detail::entries_finite(x.b_a);
    }

    // ---- the tick helpers ---------------------------------------------------------------

    /** @brief One aiding reading: @p correct() corrects the state and returns the innovation, kept unless the reading is refused; not called while not valid(). */
    template<typename Correct>
    constexpr void aid(const Correct& correct) {
        if (!valid()) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        const ColVec<kInsMeasDim, T> nu = correct();
        last_status_ = eskf_.last_status();
        if (last_status_ != UpdateStatus::refused) {
            innovation_ = nu;
        }
    }
};

/** @brief Deduce the navigator from its design, keeping the result's scalar. */
template<typename T>
InsNavigator(const design::ESKFResult<kInsErrorDim, kInsMeasDim, T>&, NavFrame = NavFrame::NED) -> InsNavigator<T>;

/** @brief Deduce the navigator from its design and a gravity magnitude, keeping the result's scalar. */
template<typename T, typename G>
InsNavigator(const design::ESKFResult<kInsErrorDim, kInsMeasDim, T>&, NavFrame, G) -> InsNavigator<T>;

} // namespace damp
