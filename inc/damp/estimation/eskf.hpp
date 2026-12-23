// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file eskf.hpp
 * @brief Estimates an attitude with an error-state Kalman filter (ESKF): its designs and its
 *        runtime.
 *
 * Indirect (error-state) filter: the estimator tracks a small correction δx
 * while the full nominal state (quaternion, biases) is integrated outside the
 * KF. That avoids quaternion singularities and keeps the linearization valid
 * for small errors.
 *
 * Typical 6-state attitude error (Solà):
 * @f[
 *   \delta x = \bigl[\delta\theta^\top,\; \delta b_g^\top\bigr]^\top
 *   \in \mathbb{R}^{6}
 * @f]
 * with right-multiplicative attitude error on the body.
 *
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
 * @see ESKFOrientationFilter, the attitude filter that holds the orientation and the bias
 * @see ins_eskf.hpp for the 15-state navigation ESKF
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/joseph.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/innovation_gate.hpp" // IWYU pragma: export
#include "damp/estimation/kalman_filter.hpp"   // IWYU pragma: export
#include "damp/estimation/update_status.hpp"   // IWYU pragma: export
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/pattern_matrix.hpp"

namespace damp {

template<size_t NDX, typename T>
struct ErrorStateKalmanFilter;

namespace detail {

/** @brief Skew-symmetric (cross-product) matrix [v]×, so that [v]× w = v × w. */
template<typename T>
constexpr Matrix<3, 3, T> skew_sym(const Vec3<T>& v) {
    return Matrix<3, 3, T>{
        {T{0}, -v[2], v[1]},
        {v[2], T{0}, -v[0]},
        {-v[1], v[0], T{0}},
    };
}

/** @brief Right-multiplicative attitude perturbation exp(δθ) as a unit quaternion. */
template<typename T>
[[nodiscard]] constexpr Quaternion<T> exp_delta_theta(const Vec3<T>& dth) {
    const T n = dth.norm();
    if (!damp::finite_positive(n)) {
        return Quaternion<T>::identity();
    }
    return Quaternion<T>::from_axis_angle(dth, n, T{0}).value_or(Quaternion<T>::identity());
}

/**
 * Error-state reset Jacobian for a right-multiplicative attitude error after
 * injecting δθ: G_θθ = I − ½[δθ]× (Solà 2017, §6.3).
 */
template<typename T>
constexpr Matrix<3, 3, T> attitude_reset_jacobian(const Vec3<T>& dth) {
    return Matrix<3, 3, T>::identity() - (skew_sym(dth) * T{0.5});
}

/**
 * @brief Refuses a reading no innovation can be formed from, as update_innovation refuses one that is
 *        not finite: last_status() says so, δx and P unchanged
 */
template<size_t N, typename U>
constexpr void refuse_update(ErrorStateKalmanFilter<N, U>& filter) {
    filter.last_status_ = UpdateStatus::refused;
}

/** @brief One update_innovation behind @p gate, an InnovationGate or NoGate, for the filters that form the innovation themselves. */
template<size_t NY, size_t N, typename T, typename HMatrix, typename Gate>
constexpr UpdateStatus update_behind_gate(ErrorStateKalmanFilter<N, T>& filter, const ColVec<NY, T>& nu, const HMatrix& H, const Matrix<NY, NY, T>& R, const Gate& gate) {
    if constexpr (damp::is_same_v<Gate, NoGate>) {
        filter.update_innovation(nu, H, R);
    } else {
        filter.update_innovation(nu, H, R, gate);
    }
    return filter.last_status();
}

} // namespace detail

namespace design {

namespace detail {

/** @brief The density of an AttitudeNoise or an InsNoise that a required_density() initializer stands in for. */
enum class DensityField : unsigned char {
    gyro,  ///< The gyroscope's white noise, `gyro_density`
    accel, ///< The accelerometer's white noise, `accel_density`
};

/**
 * @brief The initializer of a sensor's white-noise density that the braces leave out: refused at
 *        compile time where it is used, as required_noise() refuses a KalmanNoise's Q or R
 *
 * No value can stand for "left out": 0 is a perfect sensor, whose share of the covariance collapses
 * so that the filter stops listening to the readings, and no other value is right for every sensor.
 */
template<typename T, DensityField F>
[[nodiscard]] constexpr T required_density() {
    static_assert(
        F != DensityField::gyro,
        "gyro_density is required: the gyroscope's rate noise density from its datasheet [rad/s/√Hz], a one-sided amplitude density. No value "
        "stands for one left out (0 is a perfect gyroscope, whose covariance collapses): give it, {.gyro_density = ..., ...}."
    );
    static_assert(
        F != DensityField::accel,
        "accel_density is required: the accelerometer's noise density from its datasheet [m/s²/√Hz], a one-sided amplitude density. No value "
        "stands for one left out (0 is a perfect accelerometer, whose covariance collapses): give it, {.accel_density = ..., ...}."
    );
    return T{};
}

} // namespace detail

/**
 * @struct AttitudeNoise
 * @brief Gives an attitude filter the noise of its gyroscope, accelerometer, and magnetometer, and its
 *        initial uncertainty.
 *
 * - `gyro_density` and `gyro_bias_walk` are densities, since the gyroscope's noise drives the estimate
 *   between readings. The filter integrates both over each step's dt, so one design runs at any rate, and
 *   through a late or missed sample.
 *   - `gyro_density` is required. It is the datasheet's rate noise density N, a one-sided amplitude density,
 *     whose intensity is N²/2. MATLAB®'s `gyroparams` reads its `NoiseDensity` so with its default
 *     `NoiseType`, `"double-sided"`. Kalibr's `gyroscope_noise_density` and IEEE 952's angle random walk,
 *     the Allan deviation at τ = 1 s in rad/√s, are the intensity's square root, N/√2: give √2 times either.
 *     No value stands for one left out: 0 is a perfect gyroscope, whose covariance collapses.
 *   - `gyro_bias_walk` is the random-walk coefficient K of the bias, with the intensity K²: IEEE 952's rate
 *     random walk, read on the Allan deviation's slope of +½ at τ = 3 s, and Kalibr's
 *     `gyroscope_random_walk`. The bias drifts by K·√t in t seconds, 1σ. 0, the default, is a bias that
 *     does not move.
 * - `accel_std` and `mag_std` are the standard deviations of one reading, as the firmware gets it. Do not
 *   scale them by the sample time. Log the sensor at rest and take its standard deviation, or take
 *   σ = ASD·√B from a datasheet, with B the noise bandwidth of the sensor's configured filter
 *   (`reading_variance` gives σ²).
 * - The fields that start with `initial_` are one standard deviation of the error at start-up.
 *
 * @code
 * constexpr auto kDesign = design::eskf_marg({.gyro_density = 0.003, .gyro_bias_walk = 1e-4,
 *                                             .accel_std = 0.3, .mag_std = 3.0});
 * @endcode
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct AttitudeNoise {
    /**
     * @brief Gives the gyroscope's white noise, the datasheet's rate noise density N, a one-sided
     *        amplitude density [rad/s/√Hz], ≥ 0 (required): √2 times Kalibr's or the Allan
     *        deviation at 1 s.
     */
    T gyro_density = detail::required_density<T, detail::DensityField::gyro>();

    T gyro_bias_walk{};                            ///< Random-walk coefficient K of the gyroscope's bias [rad/s/√s], ≥ 0 (default 0, a bias that does not move)
    T accel_std{};                                 ///< Noise of one accelerometer reading, 1σ per axis [m/s²], > 0
    T mag_std{};                                   ///< Noise of one magnetometer reading, 1σ per axis, in the reading's units, > 0 (design::eskf_imu does not read it)
    T initial_attitude_std{static_cast<T>(0.1)};   ///< Initial error of the orientation, 1σ per axis [rad], ≥ 0 (default 0.1)
    T initial_gyro_bias_std{static_cast<T>(0.01)}; ///< Initial error of the gyroscope's bias, 1σ per axis [rad/s], ≥ 0 (default 0.01)

    /** @brief The same noise in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr AttitudeNoise<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct ESKFResult
 * @brief Holds an error-state Kalman filter design: the process-noise density, the readings'
 *        covariance, the initial covariance, and whether and why it failed.
 *
 * It runs on @ref ESKFOrientationFilter, @ref InsNavigator, or @ref ErrorStateKalmanFilter. Q is a density
 * on the rate of the error state, not a covariance per step: each predict integrates it over its own dt,
 * so the result holds no sample time. Use `.as<float>()` for embedded deployment. A runtime built from a
 * failed design does not compile when constant-evaluated, and the error names `status`. At run time it is
 * not `valid()`.
 *
 * @tparam NDX Error-state size (6 for attitude + gyro bias)
 * @tparam NY  Measurement size (3 = IMU accel, 6 = MARG accel+mag)
 */
template<size_t NDX, size_t NY, typename T = double>
struct [[nodiscard]] ESKFResult {
    Matrix<NDX, NDX, T> Q{};                                     ///< Process-noise density on the rate of the error state, which predict integrates over each dt
    Matrix<NY, NY, T>   R{};                                     ///< Covariance of one sample's readings
    Matrix<NDX, NDX, T> P0{};                                    ///< Initial covariance of the error state
    bool                success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus        status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr ESKFResult<NDX, NY, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {


/**
 * @brief The density of the attitude and gyro-bias random walks on δẋ = [δθ̇; δḃ_g]: σ_g²/2 I₃ on
 *        the attitude, σ_bg² I₃ on the bias
 *
 * The gyro's white noise drives δθ̇ and the bias's random walk drives δḃ_g. σ_g is the gyro's
 * one-sided amplitude density, so the intensity of its white noise is σ_g²/2, as
 * reading_variance(σ_g, B) is σ_g²·B over a noise bandwidth B; σ_bg is the walk's coefficient, so
 * its intensity is σ_bg². The transition couples
 * them (δθ̇ = −[ω]× δθ − δb_g), so a predict over dt carries the bias's walk into the attitude,
 * Q_θb = −σ_bg² dt²/2 and σ_bg² dt³/2 more on Q_θθ by the trapezoidal rule (dt³/3 exactly).
 */
template<typename T>
constexpr Matrix<6, 6, T> attitude_bias_density(T gyro_density, T gyro_bias_walk) {
    Matrix<6, 6, T> Qc{};
    for (size_t i = 0; i < 3; ++i) {
        Qc(i, i) = T{0.5} * gyro_density * gyro_density;
        Qc(i + 3, i + 3) = gyro_bias_walk * gyro_bias_walk;
    }
    return Qc;
}

/**
 * @brief The attitude ESKF's design: the density Q_c from the gyro's densities, R from the
 *        readings' standard deviations, P₀ from the prior's, and why it failed
 *
 * Refused with bad_weights for a density, a standard deviation, or a prior that is negative or not
 * finite, or a reading with no noise (accel_std, or mag_std with a magnetometer, not above 0: the
 * attitude Jacobians [a]× and [m]× have rank 2, so S = H P Hᵀ + R would be singular and every
 * update refused).
 */
template<size_t NY, typename T>
constexpr ESKFResult<6, NY, T> eskf_attitude_design(const AttitudeNoise<T>& noise) {
    using Result = ESKFResult<6, NY, T>;
    const bool finite = damp::finite_non_negative(noise.gyro_density) && damp::finite_non_negative(noise.gyro_bias_walk)
                     && damp::finite_non_negative(noise.initial_attitude_std) && damp::finite_non_negative(noise.initial_gyro_bias_std);
    const bool readings = damp::finite_positive(noise.accel_std) && (NY != 6 || damp::finite_positive(noise.mag_std));
    if (!finite || !readings) {
        return refused<Result>(DesignStatus::bad_weights);
    }

    Result  result{};
    const T accel_var = noise.accel_std * noise.accel_std;
    const T att0 = noise.initial_attitude_std * noise.initial_attitude_std;
    const T b0 = noise.initial_gyro_bias_std * noise.initial_gyro_bias_std;
    result.Q = attitude_bias_density(noise.gyro_density, noise.gyro_bias_walk);
    result.P0 = Matrix<6, 6, T>::zeros();
    result.R = Matrix<NY, NY, T>::zeros();
    for (size_t i = 0; i < 3; ++i) {
        result.P0(i, i) = att0;
        result.P0(i + 3, i + 3) = b0;
        result.R(i, i) = accel_var;
    }
    if constexpr (NY == 6) {
        const T mag_var = noise.mag_std * noise.mag_std;
        for (size_t i = 0; i < 3; ++i) {
            result.R(i + 3, i + 3) = mag_var;
        }
    }
    return set_status(result, DesignStatus::ok);
}

} // namespace detail

/**
 * @brief Designs an attitude filter for a gyroscope and an accelerometer, from the noise of the two sensors.
 *
 * Designs an attitude filter for an IMU without a magnetometer, which estimates an orientation and the
 * gyroscope's bias with their covariance. It is an error-state Kalman filter. The gyroscope's rates carry
 * the orientation from one sample to the next, and the accelerometer corrects roll and pitch. Yaw is not
 * observable without a heading reading, and drifts with the gyroscope. With a magnetometer, use
 * `design::eskf_marg`. Use this one where the magnetic field is not usable, such as near a steel structure.
 *
 * The result runs on ESKFOrientationFilter, whose `step(accel, gyro, dt)` takes its own dt. The noise is
 * integrated over it, so the design takes no sample time. The orientation is in NED, and in ENU when the
 * step is given gravity in ENU, `gravity_nav(NavFrame::ENU, kStandardGravity<float>)`.
 *
 * @code
 * constexpr auto kDesign = design::eskf_imu({.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3});
 * static constinit ESKFOrientationFilter filt{kDesign.as<float>()}; // a failed design does not compile
 * // each sample: q = filt.step(accel, gyro, dt); dt the time since the last one
 * @endcode
 *
 * @param noise The noise of the gyroscope and the accelerometer and the initial uncertainty, an AttitudeNoise. Its `mag_std` is not read.
 * @return The design, an @ref ESKFResult with 6 error states and 3 readings.
 *
 * @par Errors
 * - `bad_weights`: a field other than `mag_std` is negative or not finite, or `accel_std` is 0. A reading
 *   with no noise would leave the innovation covariance singular, since the accelerometer observes two axes
 *   of the three.
 *
 * @par Algorithm
 * The error state is @f$\delta x = [\delta\theta;\ \delta b_g]@f$, the rotation error in the body frame and
 * the error of the bias. The design forms, with @f$\sigma_g@f$ the field `gyro_density`, @f$\sigma_{bg}@f$ the
 * field `gyro_bias_walk`, and @f$\sigma_a@f$ the field `accel_std`,
 * @f[
 *   Q_c = \begin{bmatrix} \tfrac12 \sigma_g^2 I_3 & 0 \\ 0 & \sigma_{bg}^2 I_3 \end{bmatrix}, \qquad
 *   R = \sigma_a^2 I_3 ,
 * @f]
 * and a diagonal @f$P_0@f$ from the initial standard deviations. The ½ is not a typo: @f$\sigma_g@f$ is a
 * one-sided density, whose white noise has the intensity @f$\tfrac12\sigma_g^2@f$ (`AttitudeNoise` gives
 * the conversion from the other conventions). The page of ESKFOrientationFilter gives the step.
 *
 * @see design::eskf_marg, the same filter with a magnetometer
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
 */
template<typename T = double>
constexpr ESKFResult<6, 3, T> eskf_imu(const AttitudeNoise<T>& noise) {
    return detail::eskf_attitude_design<3>(noise);
}

/**
 * @brief Designs an attitude filter for a gyroscope, an accelerometer, and a magnetometer, from their noise.
 *
 * Designs an attitude filter for an IMU with a magnetometer, which estimates an orientation and the
 * gyroscope's bias with their covariance. Such an IMU is a MARG sensor (magnetic, angular rate, and
 * gravity), or a 9-axis IMU. It is an error-state Kalman filter. The gyroscope's rates carry
 * the orientation from one sample to the next, the accelerometer corrects roll and pitch, and the
 * magnetometer corrects yaw where the local field is usable. Without a magnetometer, use
 * `design::eskf_imu`. For a filter with one or two gains and no covariance, see `design::madgwick` and
 * `design::mahony`.
 *
 * The result runs on ESKFOrientationFilter, whose `step(accel, gyro, mag, dt, g_nav, m_nav)` takes its own
 * dt. The noise is integrated over it, so the design takes no sample time. Give the step the local magnetic
 * field as `m_nav`, in the units of the reading and of `mag_std`.
 *
 * @code
 * constexpr auto kDesign = design::eskf_marg({.gyro_density = 0.003, .gyro_bias_walk = 1e-4,
 *                                             .accel_std = 0.3, .mag_std = 3.0}); // mag_std in µT
 * static constinit ESKFOrientationFilter filt{kDesign.as<float>()}; // a failed design does not compile
 * // each sample: q = filt.step(accel, gyro, mag, dt, gravity, field); dt the time since the last one
 * @endcode
 *
 * @param noise The noise of the three sensors and the initial uncertainty, an AttitudeNoise.
 * @return The design, an @ref ESKFResult with 6 error states and 6 readings, the accelerometer's and then the magnetometer's.
 *
 * @par Errors
 * - `bad_weights`: a field is negative or not finite, or `accel_std` or `mag_std` is 0. A reading with no
 *   noise would leave the innovation covariance singular, since each sensor observes two axes of the three.
 *
 * @par Algorithm
 * The error state, @f$Q_c@f$ and @f$P_0@f$ are those of `design::eskf_imu`. The readings' covariance is
 * @f$R = \operatorname{blkdiag}(\sigma_a^2 I_3,\ \sigma_m^2 I_3)@f$, with @f$\sigma_m@f$ the field `mag_std`.
 * The page of ESKFOrientationFilter gives the step.
 *
 * @see design::eskf_imu, the same filter without a magnetometer
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
 */
template<typename T = double>
constexpr ESKFResult<6, 6, T> eskf_marg(const AttitudeNoise<T>& noise) {
    return detail::eskf_attitude_design<6>(noise);
}

} // namespace design

/**
 * @brief Holds the transition F and the noise input G of one step of an error state.
 *
 * Return it from the callable of ErrorStateKalmanFilter::predict. Where the process noise enters the rate
 * of the error state as it is (G = I), return F alone (ESKFPredictFn), and the filter takes no product for
 * the noise.
 *
 * @tparam T   Scalar type
 * @tparam NDX Error state dimension
 */
template<typename T, size_t NDX>
struct ErrorStateJacobian {
    Matrix<NDX, NDX, T> F{}; ///< Transition of the error state over the step, ∂(δx[k+1])/∂(δx[k])
    Matrix<NDX, NDX, T> G{}; ///< Input matrix of the process noise: the density Q_c enters as G·Q_c·Gᵀ
};

/**
 * @brief Callable that returns one predict step's transition F, or F and G in an
 *        @ref damp::ErrorStateJacobian "ErrorStateJacobian"
 *
 * Signature: (dt) → Matrix<NDX, NDX, T>, G = I, or (dt) → ErrorStateJacobian. Nominal integration
 * (e.g. gyro on q) is the caller's job.
 */
template<typename Fn, typename T, size_t NDX>
concept ESKFPredictFn = requires(Fn&& fn, T dt) {
    { fn(dt) } -> damp::convertible_to<ErrorStateJacobian<T, NDX>>;
} || requires(Fn&& fn, T dt) {
    { fn(dt) } -> damp::convertible_to<Matrix<NDX, NDX, T>>;
};

namespace detail {

/** @brief The options an ErrorStateKalmanFilter built from its noise takes after it: the covariance it starts from. Its error state starts from 0. */
using error_state_kalman_filter_options = option_set<kind::InitialCovariance>;

} // namespace detail

/**
 * @brief Runs an error-state Kalman filter, which estimates the small error of a state you integrate
 *        yourself.
 *
 * You keep the nominal state, such as a quaternion and the sensors' biases, and integrate it. The filter
 * estimates its error δx and the covariance of that error. The error is small, so the linearization stays
 * accurate, and an orientation's error is three numbers without a singularity. Each sample takes these steps:
 *
 * - Form the transition F of the error at the nominal state, and integrate the nominal state over dt.
 * - Call `predict` with F and dt: `predict(F, dt)`, or a callable that forms F when the filter runs it.
 * - For each reading, call `update_innovation` with the innovation y − h(x), the Jacobian H of h with
 *   respect to δx, and the reading's covariance R. A reading can have any size.
 * - Add the error to the nominal state, and call `reset_error_state`.
 *
 * @code
 * ErrorStateKalmanFilter eskf{design::KalmanNoise{.Q = Q}, design::InitialCovariance{.P0 = P0}}; // or eskf{res}, from an ESKFResult
 * // each sample:
 * const Matrix<6, 6, float> F = error_transition(x_nom, imu, dt);
 * x_nom = integrate(x_nom, imu, dt);
 * eskf.predict(F, dt);
 * // each reading:
 * eskf.update_innovation(y - h(x_nom), H, R);
 * if (eskf.last_status() == UpdateStatus::ok) {
 *     x_nom = inject(x_nom, eskf.error_state());
 *     eskf.reset_error_state();
 * }
 * @endcode
 *
 * For an attitude from an IMU, ESKFOrientationFilter does all of this, and for a position and a velocity
 * too, InsNavigator. Use this class for another error state.
 *
 * The noise is a KalmanNoise with Q alone, as an ExtendedKalmanFilter's: a density on the rate of the error state
 * (through G), and each predict integrates it over its own dt. The noise added therefore follows the time that
 * passed, through a dt that jitters or a missed sample. A covariance per step of a fixed Ts is the density of that
 * over Ts, to first order. The filter runs on the symmetric part of Q. Each reading brings its own R.
 * `set_process_noise(Q)` replaces Q at run time.
 *
 * A `predict` whose dt is negative or not finite is refused, and so is an update whose innovation is not
 * finite, whose innovation covariance is not positive definite, or whose gate has a threshold that is not
 * finite and positive. The error state and the covariance then
 * stay as they were, and `last_status()` says so.
 *
 * @par Innovation and gating
 * `nis()` reads the normalized innovation squared of the last reading, νᵀ S⁻¹ ν with S = H·P·Hᵀ + R, and
 * `log_likelihood()` its Gaussian log-likelihood. An update given an InnovationGate after its R,
 * `eskf.update_innovation(nu, H, R, {.max_nis = 11.34F})`, rejects a reading whose NIS passes it: `last_status()`
 * is `rejected`, and nothing changed. The filter keeps no innovation, since you form it. When a correction is
 * not yet injected, ν is what you passed less H·δx.
 *
 * @par Validity
 * `valid()` is false for a filter built from a failed design, or with a Q or a P₀ that is not positive
 * semidefinite and finite. None of these compiles when constant-evaluated. At run time the filter then
 * changes nothing, and refuses every update. The covariance is checked where it is set, not after each
 * tick.
 *
 * @par Algorithm
 * Predict integrates the density by the trapezoidal rule, half before the transition and half after:
 * @f[
 *   \delta x \leftarrow F\,\delta x, \qquad
 *   P \leftarrow F\,\bigl(P + \tfrac{\Delta t}{2} G Q_c G^\top\bigr)\,F^\top + \tfrac{\Delta t}{2} G Q_c G^\top ,
 * @f]
 * a sum of positive semidefinite terms. The rule is exact on the leading term, @f$Q_c \Delta t@f$, and
 * carries the couplings F makes (a bias's walk into the attitude, an accelerometer's noise into position)
 * to second order in @f$\Delta t@f$. An update with the innovation @f$\nu@f$ is in the Joseph form:
 * @f[
 *   K = P H^\top (H P H^\top + R)^{-1}, \qquad
 *   \delta x \leftarrow \delta x + K(\nu - H\,\delta x), \qquad
 *   P \leftarrow (I - K H) P (I - K H)^\top + K R K^\top .
 * @f]
 *
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
 *
 * @tparam NDX Size of the error state: 6 for an orientation and a gyroscope bias, 15 for an inertial navigator.
 * @tparam T   Scalar type (default: float).
 */
template<size_t NDX, typename T = float>
struct ErrorStateKalmanFilter {
private:
    template<size_t, typename>
    friend struct ErrorStateKalmanFilter;

    template<size_t N, typename U>
    friend constexpr void detail::refuse_update(ErrorStateKalmanFilter<N, U>& filter);

    // ---- members ------------------------------------------------------------------------

    Matrix<NDX, NDX, T>      P_{};                           ///< Error covariance
    Matrix<NDX, NDX, T>      Qc_{};                          ///< Process-noise density on δẋ, its symmetric part
    ColVec<NDX, T>           delta_x_{};                     ///< Error state δx
    detail::InnovationFit<T> fit_{};                         ///< The NIS and the spread of the last reading taken or rejected
    bool                     q_is_diagonal_{true};           ///< Q_c has no off-diagonal entries: predict adds only its diagonal
    UpdateStatus             last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    bool                     noise_valid_{false};            ///< From a successful design, or a Q_c that is a covariance
    bool                     covariance_valid_{true};        ///< P₀, at construction or the last reset, a covariance

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a filter with no noise to run on, which is not `valid()` until it is assigned one. */
    constexpr ErrorStateKalmanFilter() = default;

    /**
     * @brief Constructs the filter from its process noise, and the covariance its error starts from.
     *
     * A density or a covariance that is not positive semidefinite and finite does not compile when
     * constant-evaluated. At run time `valid()` is false and the filter changes nothing.
     *
     * @param noise The process noise, a KalmanNoise with Q alone: a density on the rate of the error state, NDX × NDX, positive semidefinite.
     * @param opts  An InitialCovariance, the covariance of the error state, NDX × NDX (left out, the identity). The error state itself starts from 0.
     */
    template<typename... Opts>
    constexpr explicit ErrorStateKalmanFilter(const design::KalmanNoise<NDX, 0, T>& noise, const Opts&... opts)
        : Qc_(symmetric_part(noise.Q)),
          q_is_diagonal_(is_diagonal(Qc_)),
          noise_valid_(detail::runnable_covariance(Qc_)) {
        if constexpr (detail::check_filter_options<detail::error_state_kalman_filter_options, NDX, Opts...>()) {
            P_ = detail::initial_covariance<NDX, T>(opts...);
            covariance_valid_ = detail::runnable_covariance(P_);
        }
    }

    /** @brief Constructs the same filter in another scalar, with its state, validity, last status, and NIS. */
    template<typename U>
    constexpr ErrorStateKalmanFilter(const ErrorStateKalmanFilter<NDX, U>& other) // NOLINT(google-explicit-constructor): a scalar conversion
        : P_(damp::as<T>(other.covariance())),
          Qc_(damp::as<T>(other.process_noise())),
          delta_x_(damp::as<T>(other.error_state())),
          fit_{static_cast<T>(other.fit_.nis), static_cast<T>(other.fit_.inv_spread), static_cast<T>(other.fit_.entries)},
          q_is_diagonal_(is_diagonal(Qc_)),
          last_status_(other.last_status()),
          noise_valid_(other.noise_valid_),
          covariance_valid_(other.covariance_valid_) {}

    /**
     * @brief Constructs the filter from a design, in any scalar, with its process-noise density and its initial covariance.
     *
     * The filter does not take the design's R. Pass it to each update: `update_innovation(innovation, H, res.R)`.
     * A failed design does not compile when constant-evaluated, and the error names its status. At run time
     * `valid()` is false and the filter changes nothing.
     *
     * @param result The design, such as one from `design::eskf_imu` or `design::ins_eskf`.
     */
    template<typename U, size_t NY>
    constexpr ErrorStateKalmanFilter(const design::ESKFResult<NDX, NY, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : P_(damp::as<T>(result.P0)),
          Qc_(symmetric_part(damp::as<T>(result.Q))),
          q_is_diagonal_(is_diagonal(Qc_)),
          noise_valid_(detail::design_runs(result.success, result.status) && detail::runnable_covariance(Qc_)),
          covariance_valid_(detail::runnable_covariance(P_)) {}

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Propagates the error state and its covariance over one step of `dt`.
     *
     * Integrate the nominal state yourself. The filter calls `propagate_nominal` once, for the transition F of
     * the error state. A callable that returns F alone has the noise on the rate of the error state (G = I). One
     * that returns an ErrorStateJacobian gives the noise input G too.
     *
     * On a filter that is not valid(), and for a `dt` that is negative or not finite, nothing changes, the
     * callable is not called, and `last_status()` is refused.
     *
     * @param propagate_nominal Callable that takes dt and returns F, or an ErrorStateJacobian with F and G.
     * @param dt                Step the noise density is integrated over [s], ≥ 0.
     */
    template<typename PredictFn>
        requires ESKFPredictFn<PredictFn, T, NDX>
    constexpr void predict(const PredictFn& propagate_nominal, const T dt) {
        if (!valid() || !detail::period_usable(dt)) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        const auto jacobian = propagate_nominal(dt);
        if constexpr (damp::convertible_to<decltype(jacobian), ErrorStateJacobian<T, NDX>>) {
            const ErrorStateJacobian<T, NDX>& ej = jacobian;
            propagate(ej.F, quadratic_form(ej.G, Qc_) * (dt * T{0.5}));
        } else {
            const Matrix<NDX, NDX, T>& F = jacobian;
            propagate(F, Qc_ * (dt * T{0.5}));
        }
    }

    /**
     * @brief Propagates the error state and its covariance over one step of `dt`, with the transition F you formed.
     *
     * It is the callable's form with F given: `eskf.predict(F, dt)`. The noise is on the rate of the error state
     * (G = I). A filter that is not valid(), and a `dt` that is negative or not finite, are refused as there.
     *
     * @param F  The transition of the error state over the step, ∂(δx[k+1])/∂(δx[k]).
     * @param dt Step the noise density is integrated over [s], ≥ 0.
     */
    constexpr void predict(const Matrix<NDX, NDX, T>& F, const T dt) {
        if (!valid() || !detail::period_usable(dt)) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        propagate(F, Qc_ * (dt * T{0.5}));
    }

    /**
     * @brief Propagates the error state and its covariance over one step of `dt`, with the transition F and the
     *        noise input G you formed.
     *
     * It is the callable's form with F and G given: `eskf.predict({.F = F, .G = G}, dt)`. A filter that is not
     * valid(), and a `dt` that is negative or not finite, are refused as there.
     *
     * @param jacobian The transition F of the error state over the step, and the input G the density enters through.
     * @param dt       Step the noise density is integrated over [s], ≥ 0.
     */
    constexpr void predict(const ErrorStateJacobian<T, NDX>& jacobian, const T dt) {
        if (!valid() || !detail::period_usable(dt)) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        propagate(jacobian.F, quadratic_form(jacobian.G, Qc_) * (dt * T{0.5}));
    }

    /**
     * @brief Propagates over one step of `dt` with a transition whose zeros and ones are known at compile time.
     *
     * It gives the same numbers as the callable's form with F dense, to rounding, with no term for a zero and no
     * multiply for a one. The noise is on the rate of the error state (G = I). The covariance must be symmetric
     * at the start. A filter that is not valid(), and a `dt` that is negative or not finite, are refused as in
     * the callable's form.
     *
     * @tparam Pattern The sparsity pattern of F.
     * @param F  The transition of the error state over the step, its runtime values filled in.
     * @param dt Step the noise density is integrated over [s], ≥ 0.
     */
    template<const auto& Pattern>
    constexpr void predict(const detail::PatternMatrix<Pattern, T>& F, const T dt) {
        if (!valid() || !detail::period_usable(dt)) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        const T half = dt * T{0.5};
        delta_x_ = F * delta_x_;
        add_noise(half);
        quadratic_form_in_place(F, P_);
        add_noise(half);
    }

    /**
     * @brief Corrects the error state with one reading of any size, given by its innovation.
     *
     * Successive readings can be taken without a `reset_error_state` between them: the correction already
     * made, H·δx, is taken off each innovation. The update is refused, with nothing changed, on a filter that
     * is not valid(), for an innovation that is not finite, and when the innovation covariance H·P·Hᵀ + R is
     * not positive definite. `last_status()` says whether it was taken.
     *
     * @param innovation The reading less its prediction at the nominal state, y − h(x), wrapped where the reading is an angle.
     * @param H          Jacobian of h with respect to the error state, at the nominal state (NY × NDX).
     * @param R          Covariance of the reading's noise (NY × NY).
     */
    template<size_t NY>
    constexpr void update_innovation(
        const ColVec<NY, T>&                            innovation,
        const Matrix<NY, NDX, T>&                       H,
        const damp::type_identity_t<Matrix<NY, NY, T>>& R
    ) {
        correct(innovation, H, R, detail::NoGate{});
    }

    /**
     * @brief Corrects the error state with one reading unless its NIS passes the gate's threshold.
     *
     * A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS
     * that failed. Do not inject the error state after one: test for `ok`, as after any update.
     *
     * @param innovation The reading less its prediction at the nominal state, as the form without a gate takes it.
     * @param H          Jacobian of h with respect to the error state, at the nominal state (NY × NDX).
     * @param R          Covariance of the reading's noise (NY × NY).
     * @param gate       The largest NIS taken, a χ² quantile for NY degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings of 3 entries.
     */
    template<size_t NY>
    constexpr void update_innovation(
        const ColVec<NY, T>&                            innovation,
        const Matrix<NY, NDX, T>&                       H,
        const damp::type_identity_t<Matrix<NY, NY, T>>& R,
        const InnovationGate<T>&                        gate
    ) {
        correct(innovation, H, R, gate);
    }

    /**
     * @brief Corrects the error state with one reading whose Jacobian has zeros and ones known at compile time.
     *
     * The update is that of the form with a dense H, with no term for the states H does not read. It is
     * refused in the same cases. The covariance stays exactly symmetric.
     *
     * @tparam Pattern The sparsity pattern of H.
     * @param innovation The reading less its prediction at the nominal state, y − h(x), wrapped where the reading is an angle.
     * @param H          Jacobian of h with respect to the error state, at the nominal state, its runtime values filled in.
     * @param R          Covariance of the reading's noise (NY × NY).
     */
    template<const auto& Pattern, size_t NY>
    constexpr void update_innovation(
        const ColVec<NY, T>&                            innovation,
        const detail::PatternMatrix<Pattern, T>&        H,
        const damp::type_identity_t<Matrix<NY, NY, T>>& R
    ) {
        correct(innovation, H, R, detail::NoGate{});
    }

    /**
     * @brief Corrects the error state with one reading, its Jacobian on a pattern, unless its NIS passes the gate's threshold.
     *
     * @tparam Pattern The sparsity pattern of H.
     * @param innovation The reading less its prediction at the nominal state, as the form without a gate takes it.
     * @param H          Jacobian of h with respect to the error state, at the nominal state, its runtime values filled in.
     * @param R          Covariance of the reading's noise (NY × NY).
     * @param gate       The largest NIS taken, a χ² quantile for NY degrees of freedom.
     */
    template<const auto& Pattern, size_t NY>
    constexpr void update_innovation(
        const ColVec<NY, T>&                            innovation,
        const detail::PatternMatrix<Pattern, T>&        H,
        const damp::type_identity_t<Matrix<NY, NY, T>>& R,
        const InnovationGate<T>&                        gate
    ) {
        correct(innovation, H, R, gate);
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the estimate of the error state, which is zero after `reset_error_state`. */
    [[nodiscard]] constexpr const ColVec<NDX, T>& error_state() const { return delta_x_; }

    /**
     * @brief Overwrites the error state, before you add it to the nominal state.
     *
     * Use it to limit an orientation correction, so that a bad reading cannot turn the quaternion far, or to
     * hold a bias that has reached its limit.
     *
     * @param dx_new The error state.
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool set_error_state(const ColVec<NDX, T>& dx_new) {
        if (!detail::entries_finite(dx_new)) {
            return false;
        }
        delta_x_ = dx_new;
        return true;
    }

    /**
     * @brief Sets the error state to zero, after you have added it to the nominal state.
     *
     * The covariance becomes G·P·Gᵀ. For an orientation error δθ in the body frame, the attitude block of the
     * exact G is I − ½[δθ]×, close to the identity for a small correction (Solà, 2017, §6.3).
     *
     * @param G Jacobian of the reset (the identity by default).
     */
    constexpr void reset_error_state(const Matrix<NDX, NDX, T>& G = Matrix<NDX, NDX, T>::identity()) {
        delta_x_ = ColVec<NDX, T>{};
        P_ = quadratic_form(G, P_);
    }

    /**
     * @brief Sets the error state to zero with a reset Jacobian whose zeros and ones are known at compile time.
     *
     * @param G Jacobian of the reset, its runtime values filled in.
     */
    template<const auto& Pattern>
    constexpr void reset_error_state(const detail::PatternMatrix<Pattern, T>& G) {
        delta_x_ = ColVec<NDX, T>{};
        quadratic_form_in_place(G, P_);
    }

    /**
     * @brief Forgets the last status and the last reading's NIS. The error state and its covariance stay.
     *
     * Unlike the other filters' `reset()`, it does not return to the start. An error-state filter's reset is
     * the one after an injection (Solà, 2017, §6.3), `reset_error_state()`, which sets δx to 0 and carries P
     * as G·P·Gᵀ. A bare `reset()` that put P back to P₀ would discard the covariance where that one was
     * meant. `reset(dx0, P0)` restarts the filter.
     */
    constexpr void reset() {
        last_status_ = UpdateStatus::ok;
        fit_ = detail::InnovationFit<T>{};
    }

    /**
     * @brief Replaces the error state and its covariance, and forgets the last status and the last reading's NIS.
     *
     * Use it to restart the filter, or after a propagation done outside it. The noise density stays. A filter
     * that was not `valid()` for the P0 it was built with is valid after it.
     *
     * @param dx0 The error state.
     * @param P0  Its covariance.
     * @return True when the filter restarted. False, with nothing changed, for a dx0 with an entry that is not
     *         finite, and for a P0 that is not symmetric, positive semidefinite, and finite.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<NDX, T>& dx0, const Matrix<NDX, NDX, T>& P0) {
        if (!detail::factorable_covariance(P0) || !set_error_state(dx0)) {
            return false;
        }
        P_ = P0;
        covariance_valid_ = true;
        reset();
        return true;
    }

    // ---- covariance, noise, and status --------------------------------------------------

    /** @brief Returns the covariance of the error state. */
    [[nodiscard]] constexpr const Matrix<NDX, NDX, T>& covariance() const { return P_; }
    /** @brief Returns the process noise Q, a density on the rate of the error state: the symmetric part of the one given. */
    [[nodiscard]] constexpr const Matrix<NDX, NDX, T>& process_noise() const { return Qc_; }

    /**
     * @brief Replaces the process noise, for an adaptive Q or tuning on the device.
     *
     * The filter runs on the symmetric part of Q, as its constructor does. The error state, the covariance, and
     * `valid()` are kept.
     *
     * @param Q The noise as the constructor takes it, a density on the rate of the error state, NDX × NDX, positive semidefinite.
     * @return True when it is in force. False, with nothing changed, for a Q that is not positive semidefinite and finite.
     */
    [[nodiscard]] constexpr bool set_process_noise(const Matrix<NDX, NDX, T>& Q) {
        const Matrix<NDX, NDX, T> symmetric = symmetric_part(Q);
        if (!detail::factorable_covariance(symmetric)) {
            return false;
        }
        Qc_ = symmetric;
        q_is_diagonal_ = is_diagonal(Qc_);
        return true;
    }

    /**
     * @brief Returns whether the last update took its reading (`ok`), refused it (`refused`), or its gate rejected it (`rejected`).
     *
     * A `predict` that is refused sets `refused` too, until the next update.
     */
    constexpr UpdateStatus last_status() const { return last_status_; }
    /** @brief Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last reading taken or rejected, S = H·P·Hᵀ + R: 0 before any. */
    [[nodiscard]] constexpr T nis() const { return fit_.nis; }
    /** @brief Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + NY·log 2π): 0 before any. */
    [[nodiscard]] constexpr T log_likelihood() const { return fit_.log_likelihood(); }
    /** @brief Returns true when the filter runs: its design succeeded, and its noise density and its last initial covariance are positive semidefinite. */
    [[nodiscard]] constexpr bool valid() const { return noise_valid_ && covariance_valid_; }

private:
    // ---- construction -------------------------------------------------------------------

    /**
     * @brief ½(M + Mᵀ), the density a predict adds whatever its G: kept once, where Q_c is set, so
     *        no predict symmetrizes it and G = I and any other G add the same matrix. A symmetric
     *        M is returned as it is, to the bit.
     */
    static constexpr Matrix<NDX, NDX, T> symmetric_part(const Matrix<NDX, NDX, T>& m) {
        Matrix<NDX, NDX, T> s{detail::unfilled};
        for (size_t i = 0; i < NDX; ++i) {
            s(i, i) = m(i, i);
            for (size_t j = 0; j < i; ++j) {
                const T v = T{0.5} * (m(i, j) + m(j, i));
                s(i, j) = v;
                s(j, i) = v;
            }
        }
        return s;
    }

    /** @brief Whether @p m has no entry off its diagonal, so that add_noise adds the diagonal alone. */
    [[nodiscard]] static constexpr bool is_diagonal(const Matrix<NDX, NDX, T>& m) {
        for (size_t i = 0; i < NDX; ++i) {
            for (size_t j = 0; j < NDX; ++j) {
                if (i != j && m(i, j) != T{0}) {
                    return false;
                }
            }
        }
        return true;
    }

    // ---- the tick helpers ---------------------------------------------------------------

    /** @brief δx ← F δx and P ← F (P + Q_d) Fᵀ + Q_d: @p half, the step's Q_d, before the transition and after, each exactly symmetric. */
    constexpr void propagate(const Matrix<NDX, NDX, T>& F, const Matrix<NDX, NDX, T>& half) {
        // After an inject δx = 0 and this is a no-op; a correction that has not
        // been injected yet must still be carried through the error dynamics.
        delta_x_ = F * delta_x_;
        P_ = quadratic_form(F, Matrix<NDX, NDX, T>(P_ + half)) + half;
    }

    /**
     * @brief The update with a reading's innovation, H dense or on its pattern, its fit kept, behind @p gate
     *        (detail::NoGate or an InnovationGate): δx ← δx + K (ν − H δx) on one stored δx
     *        (detail::EstimateFence), and P in the Joseph form (detail::joseph_update)
     *
     * H δx stacks the reading on a correction not yet injected; after reset_error_state (δx = 0) it is 0.
     */
    template<size_t NY, typename HMatrix, typename Gate>
    constexpr void correct(const ColVec<NY, T>& innovation, const HMatrix& H, const Matrix<NY, NY, T>& R, const Gate& gate) {
        if (!valid()) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        detail::EstimateFence<ColVec<NDX, T>> fence{delta_x_}; // the innovation and the correction read one stored δx
        ColVec<NDX, T>&                       dx = fence.estimate();
        const ColVec<NY, T>                   nu = innovation - (H * dx);
        if (!finite(nu)) {
            last_status_ = UpdateStatus::refused;
            return;
        }
        Matrix<NDX, NY, T> K{detail::unfilled};
        last_status_ = detail::joseph_update(P_, H, R, nu, K, fit_, gate);
        if (last_status_ == UpdateStatus::ok) {
            dx = dx + (K * nu);
        }
    }

    /** @brief Whether every entry of an innovation is finite: a NaN or ±Inf reading is refused, not taken into δx. */
    template<size_t NY>
    [[nodiscard]] static constexpr bool finite(const ColVec<NY, T>& v) {
        return mat::all_of(v, [](T e) { return damp::isfinite(e); });
    }

    /** @brief P ← P + Q_c·@p scale, exactly symmetric (Q_c is): the diagonal, then the pairs off it when Q_c has any. */
    constexpr void add_noise(T scale) {
        for (size_t i = 0; i < NDX; ++i) {
            P_(i, i) += Qc_(i, i) * scale;
        }
        if (q_is_diagonal_) {
            return;
        }
        for (size_t i = 0; i < NDX; ++i) {
            for (size_t j = 0; j < i; ++j) {
                const T q = Qc_(i, j) * scale;
                P_(i, j) += q;
                P_(j, i) += q;
            }
        }
    }
};

/** @brief Deduce the filter from its design, keeping the result's scalar. */
template<size_t NDX, size_t NY, typename T>
ErrorStateKalmanFilter(const design::ESKFResult<NDX, NY, T>&) -> ErrorStateKalmanFilter<NDX, T>;

/** @brief Deduce the filter from its noise, whose Q has a row per error state: ErrorStateKalmanFilter eskf{design::KalmanNoise{.Q = Q}}. */
template<size_t NDX, typename T, typename... Opts>
ErrorStateKalmanFilter(const design::KalmanNoise<NDX, 0, T>&, const Opts&...) -> ErrorStateKalmanFilter<NDX, T>;

} // namespace damp
