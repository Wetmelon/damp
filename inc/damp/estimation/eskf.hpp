// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file eskf.hpp
 * @brief Error-state Kalman filter (ESKF) for attitude — design + runtime core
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
 * @see ESKFOrientationFilter for a turnkey IMU/MARG runtime
 * @see ins_eskf.hpp for the 15-state navigation ESKF
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/joseph.hpp" // IWYU pragma: export
#include "damp/estimation/sqrt_covariance.hpp"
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
[[nodiscard]] constexpr Matrix<3, 3, T> skew_sym(const Vec3<T>& v) {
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
    if (!(n > T{0})) {
        return Quaternion<T>::identity();
    }
    return Quaternion<T>::from_axis_angle(dth, n, T{0}).value_or(Quaternion<T>::identity());
}

/**
 * Error-state reset Jacobian for a right-multiplicative attitude error after
 * injecting δθ: G_θθ = I − ½[δθ]× (Solà 2017, §6.3).
 */
template<typename T>
[[nodiscard]] constexpr Matrix<3, 3, T> attitude_reset_jacobian(const Vec3<T>& dth) {
    return Matrix<3, 3, T>::identity() - (skew_sym(dth) * T{0.5});
}

/**
 * @brief Refuses a reading no innovation can be formed from, as update_innovation refuses one that is
 *        not finite: last_status() says so, δx and P unchanged
 */
template<size_t N, typename U>
constexpr void refuse_update(ErrorStateKalmanFilter<N, U>& filter) {
    filter.record(false);
}

} // namespace detail

namespace design {

/**
 * @struct AttitudeNoise
 * @brief The sensor noise and the initial uncertainty of an attitude ESKF (design::eskf_imu,
 *        design::eskf_marg), each field named with its units
 *
 * The gyro's noise drives the error state between readings, so it is a density, as a continuous
 * process noise is everywhere in Damp. @c gyro_density is the datasheet's rate noise density, a
 * one-sided amplitude density in rad/s/√Hz, as @ref reading_variance takes one: the white noise's
 * intensity on the attitude's rate is half its square (KalmanNoise's Q = N²/2), and the angle
 * random walk, the Allan deviation at 1 s, is gyro_density/√2. @c gyro_bias_walk is the bias's
 * random-walk coefficient K, the bias drifting by K·√t in t seconds, and its intensity is K². The
 * filter integrates both over each predict's dt, so one design runs
 * at any rate and through a late or missed IMU sample. The accelerometer and the magnetometer are
 * readings, so their noise
 * is the standard deviation of one reading as the firmware gets it, with no sample-time scaling:
 * log the sensor at rest and take its standard deviation, or from a datasheet σ = ASD·√B with B
 * the noise bandwidth of the sensor's configured filter. The initial uncertainties are one
 * standard deviation of the prior. Name the fields you set:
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
    T gyro_density{};                              ///< Gyro white noise, the datasheet's one-sided amplitude density N [rad/s/√Hz], ≥ 0: an intensity of N²/2, an angle random walk of N/√2 [rad/√s]
    T gyro_bias_walk{};                            ///< Gyro bias random walk, its coefficient K [rad/s/√s] (rad/s^{3/2}), ≥ 0: the bias drifts by K·√t in t seconds, an intensity of K²
    T accel_std{};                                 ///< Accelerometer noise of one reading, 1σ [m/s²] per axis, > 0
    T mag_std{};                                   ///< Magnetometer noise of one reading, 1σ, in the reading's units, per axis: > 0 for eskf_marg; eskf_imu reads no magnetometer
    T initial_attitude_std{static_cast<T>(0.1)};   ///< Initial attitude 1σ [rad], ≥ 0
    T initial_gyro_bias_std{static_cast<T>(0.01)}; ///< Initial gyro bias 1σ [rad/s], ≥ 0

    /** @brief The same noise in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr AttitudeNoise<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct ESKFResult
 * @brief Design payload for an ESKF: the process-noise density Q_c, R, P₀, success and status
 *
 * Pure data for @ref ErrorStateKalmanFilter / @ref ESKFOrientationFilter / @ref InsNavigator.
 * Q_c is a density on the error state's rate, not a covariance per step: each predict integrates
 * it over its own dt (ErrorStateKalmanFilter::predict), so the result holds no sample time. Use
 * @c .as\<float\>() before embedding on target. A runtime built from a failed one does not
 * compile when constant-evaluated, the error naming @c status; at run time it is not valid().
 *
 * @tparam NDX Error-state size (6 for attitude + gyro bias)
 * @tparam NY  Measurement size (3 = IMU accel, 6 = MARG accel+mag)
 */
template<size_t NDX, size_t NY, typename T = double>
struct [[nodiscard]] ESKFResult {
    Matrix<NDX, NDX, T> Qc{};                                    ///< Process-noise density Q_c on δẋ, positive semidefinite: predict integrates it over each dt
    Matrix<NY, NY, T>   R{};                                     ///< Measurement noise covariance R of the update (update_innovation(ν, H, R)), per reading
    Matrix<NDX, NDX, T> P0{};                                    ///< Initial error covariance P₀
    bool                success{false};                          ///< status == DesignStatus::ok
    DesignStatus        status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ESKFResult<NDX, NY, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief True if every entry is finite and >= 0 (densities, stds, dt). */
template<typename T>
[[nodiscard]] constexpr bool nonneg_finite(T x) {
    return damp::finite_non_negative(x);
}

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
[[nodiscard]] constexpr Matrix<6, 6, T> attitude_bias_density(T gyro_density, T gyro_bias_walk) {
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
 * Refused with bad_weights for a density, a standard deviation or a prior that is negative or not
 * finite, or a reading with no noise (accel_std, or mag_std with a magnetometer, not above 0: the
 * attitude Jacobians [a]× and [m]× have rank 2, so S = H P Hᵀ + R would be singular and every
 * update refused).
 */
template<size_t NY, typename T>
[[nodiscard]] constexpr ESKFResult<6, NY, T> eskf_attitude_design(const AttitudeNoise<T>& noise) {
    using Result = ESKFResult<6, NY, T>;
    const bool finite = nonneg_finite(noise.gyro_density) && nonneg_finite(noise.gyro_bias_walk) && nonneg_finite(noise.initial_attitude_std)
                     && nonneg_finite(noise.initial_gyro_bias_std);
    const bool readings = damp::finite_positive(noise.accel_std) && (NY != 6 || damp::finite_positive(noise.mag_std));
    if (!finite || !readings) {
        return refused<Result>(DesignStatus::bad_weights);
    }

    Result  result{};
    const T accel_var = noise.accel_std * noise.accel_std;
    const T att0 = noise.initial_attitude_std * noise.initial_attitude_std;
    const T b0 = noise.initial_gyro_bias_std * noise.initial_gyro_bias_std;
    result.Qc = attitude_bias_density(noise.gyro_density, noise.gyro_bias_walk);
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
 * @brief Design Q_c, R, P₀ for a 6-state IMU attitude ESKF (gyro + accel)
 *
 * Error state is δx = [δθ; δb_g]. Builds the process-noise density Q_c, 3×3
 * specific-force measurement noise R, and prior P₀.
 *
 * Observability: pitch/roll from gravity (specific force); yaw is free without
 * a heading aid (e.g. steel structures / excavator bases where mag is unreliable).
 *
 * Q_c is the gyro's densities on δẋ, σ_g²/2 I₃ on δθ̇ (σ_g the one-sided gyro_density) and σ_bg² I₃ on δḃ_g
 * (@c detail::attitude_bias_density): the filter integrates it over each step's dt, so the design
 * takes no sample time. R is the accelerometer's variance per reading, @f$ \sigma_a^2 I @f$, with
 * no sample-time scaling: a reading's noise is set by the sensor's own filter, not by how often the
 * firmware samples it. P₀ is diagonal from the initial standard deviations.
 *
 * @code
 * constexpr auto kDesign = design::eskf_imu({.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3});
 * static constinit ESKFOrientationFilter filt{kDesign.as<float>()}; // NY = 3, deduced from the design
 * @endcode
 *
 * Refused with bad_weights for a field that is negative or not finite, or an accel_std not above
 * 0. The magnetometer field is not read.
 *
 * @param noise The gyro's densities, the accelerometer's 1σ per reading and the prior's 1σ (AttitudeNoise)
 * @return @c ESKFResult<6, 3, T> for @ref ESKFOrientationFilter with NY=3
 *
 * @note Compare with Madgwick's 6-DOF IMU filter; Solà IMU kinematics + accel aid.
 * @see eskf_marg for accel + magnetometer (MARG)
 * @see ESKFOrientationFilter
 */
template<typename T = double>
[[nodiscard]] constexpr ESKFResult<6, 3, T> eskf_imu(const AttitudeNoise<T>& noise) {
    return detail::eskf_attitude_design<3>(noise);
}

/**
 * @brief Design Q_c, R, P₀ for a 6-state MARG attitude ESKF (gyro + accel + mag)
 *
 * Same error state and Q_c as @ref eskf_imu; measurement covariance is 6×6
 * (specific force 3 + magnetometer 3), each the variance of one reading. Mag observes yaw when
 * the local field is usable.
 *
 * @code
 * constexpr auto kDesign = design::eskf_marg({.gyro_density = 0.003, .gyro_bias_walk = 1e-4,
 *                                             .accel_std = 0.3, .mag_std = 3.0});
 * @endcode
 *
 * Refused with bad_weights for a field that is negative or not finite, or an accel_std or a
 * mag_std not above 0.
 *
 * @param noise The gyro's densities, the accelerometer's and the magnetometer's 1σ per reading and the prior's 1σ (AttitudeNoise)
 * @return @c ESKFResult<6, 6, T> for @ref ESKFOrientationFilter with NY=6
 *
 * @note Compare with Madgwick MARG / a 9-axis AHRS; Solà ESKF + vector aids.
 * @see eskf_imu for mag-free (IMU-only) mounts
 * @see ESKFOrientationFilter
 */
template<typename T = double>
[[nodiscard]] constexpr ESKFResult<6, 6, T> eskf_marg(const AttitudeNoise<T>& noise) {
    return detail::eskf_attitude_design<6>(noise);
}

} // namespace design

/**
 * @brief ESKF prediction Jacobians F and G (nominal state updated outside), for a G that is not I
 *
 * Where the process noise enters δẋ as it is, G = I, return F alone (ESKFPredictFn): the filter then
 * adds Q_c with no product, which it cannot know from the entries of a G.
 *
 * @tparam T   Scalar type
 * @tparam NDX Error state dimension
 */
template<typename T, size_t NDX>
struct ErrorStateJacobian {
    Matrix<NDX, NDX, T> F{}; ///< δx transition: ∂(δx[k+1])/∂(δx[k])
    Matrix<NDX, NDX, T> G{}; ///< Process-noise input: the density Q_c enters as G Q_c Gᵀ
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

/**
 * @brief Configuration of an ErrorStateKalmanFilter: the process-noise density and the initial
 *        covariance
 *
 * An aggregate; name the fields you set: `ErrorStateKalmanFilter<15, float> eskf{{.Qc = Qc, .P0 = P0}}`.
 * Q_c is a density on δẋ (through G), as the ExtendedKalmanFilter's: each predict integrates it
 * over its own dt. A covariance Q per step of a fixed Ts is the density Q/Ts to first order. The
 * filter keeps and runs on Q_c's symmetric part, ½(Q_c + Q_cᵀ), whatever G is.
 *
 * @tparam NDX Error-state size
 */
template<size_t NDX, typename T = float>
struct ErrorStateKalmanFilterConfig {
    Matrix<NDX, NDX, T> Qc{Matrix<NDX, NDX, T>::identity()}; ///< Process-noise density on δẋ (through G), positive semidefinite
    Matrix<NDX, NDX, T> P0{Matrix<NDX, NDX, T>::identity()}; ///< Initial error covariance
};

/**
 * @brief Runtime error-state KF: tracks δx and P, not the full nominal state
 *
 * Estimates a small error δx; the user keeps the nominal quaternion/biases
 * and injects corrections after @ref update_innovation. Typical layout:
 * δx = [δθ (3), δb_g (3), …].
 *
 * Workflow:
 * 1. Integrate nominal state (e.g. q ← q ⊗ Δq from gyro).
 * 2. @ref predict over the step's dt — @f$ P \leftarrow F (P + Q_d) F^\top + Q_d @f$,
 *    @f$ Q_d = \tfrac{\Delta t}{2} G Q_c G^\top @f$.
 * 3. @ref update_innovation with each reading, linearized at the nominal state —
 *    @f$ \delta x \leftarrow \delta x + K(\nu - H\,\delta x) @f$.
 * 4. Inject δx into the nominal state and @ref reset_error_state.
 *
 * The measurement model lives outside the filter with the nominal state, so each reading
 * arrives as its innovation ν = y − h(x_nom), its Jacobian H = ∂h/∂δx and its covariance R, of
 * any size.
 *
 * Process noise. Q_c is a power spectral density on δẋ, as the ExtendedKalmanFilter's is on ẋ,
 * and each predict integrates it over its own dt by the trapezoidal rule, half before the
 * transition and half after:
 * @f[
 *   P[k+1|k] = F\,\bigl(P[k|k] + \tfrac{\Delta t}{2} G Q_c G^\top\bigr)\,F^\top + \tfrac{\Delta t}{2} G Q_c G^\top ,
 * @f]
 * a sum of positive semidefinite terms. An IMU's dt jitters, and a missed sample doubles it: the
 * noise added follows the time that passed, where a covariance per step of a fixed Ts would add
 * the same amount whatever dt was. The rule is exact on the leading term, Q_c·dt, and carries the
 * couplings F makes (a bias's walk into the attitude, an accelerometer's noise into position) to
 * second order in dt.
 *
 * Its surface is KalmanFilter's where the error state allows: valid(), last_status(), which says
 * whether the last update took its reading, reset(dx0, P0). valid() is false for a filter that
 * cannot run: built from a failed design, or with a Q_c or a P₀ that is not positive semidefinite
 * and finite (the last reset's P₀, if any). None of these compiles where the filter is
 * constant-evaluated. At run time an invalid filter changes nothing: predict leaves δx and P
 * where they are and every update is refused (last_status()). A predict whose dt is not finite or is
 * negative is refused too, and so is an update whose innovation is not finite. The filter
 * carries P itself (Joseph form, not a factor), so valid() checks P where it is set, not after
 * each tick.
 *
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
 *
 * @tparam NDX Error state dimension
 * @tparam T   Scalar (default float for embedded runtime)
 */
template<size_t NDX, typename T = float>
struct ErrorStateKalmanFilter {
    // Error state dimension typically: 3 (attitude) + 3 (gyro bias) + 3 (accel bias) = 9
    // Nominal state (quaternion + biases) is tracked separately and not part of the KF

    /** @brief A filter with no noise to run on: not valid() until it is assigned one. */
    constexpr ErrorStateKalmanFilter() = default;

    /**
     * @brief Filter from its process-noise density and initial covariance
     *
     * A Q_c or a P₀ that is not positive semidefinite and finite does not compile when
     * constant-evaluated; at run time valid() is false and the filter changes nothing.
     */
    constexpr explicit ErrorStateKalmanFilter(const ErrorStateKalmanFilterConfig<NDX, T>& config)
        : P(config.P0),
          Qc(symmetric_part(config.Qc)),
          q_is_diagonal(is_diagonal(Qc)),
          noise_valid_(detail::runnable_covariance(Qc)),
          covariance_valid_(detail::runnable_covariance(config.P0)) {}

    /** @brief The same filter in another scalar, its validity and last status with it. */
    template<typename U>
    constexpr ErrorStateKalmanFilter(const ErrorStateKalmanFilter<NDX, U>& other) // NOLINT(google-explicit-constructor): a scalar conversion
        : P(other.covariance().template as<T>()),
          Qc(other.process_noise_density().template as<T>()),
          delta_x(other.error_state().template as<T>()),
          q_is_diagonal(is_diagonal(Qc)),
          last_status_(other.last_status()),
          noise_valid_(other.noise_valid_),
          covariance_valid_(other.covariance_valid_) {}

    /**
     * @brief From a design result (any scalar): its P₀ and Q_c via @c .as\<T\>(). The design's R
     *        is the update's: update_innovation(ν, H, res.R).
     *
     * A failed design does not compile when constant-evaluated, the error naming its status; at
     * run time valid() is false and the filter changes nothing.
     */
    template<typename U, size_t NY>
    constexpr ErrorStateKalmanFilter(const design::ESKFResult<NDX, NY, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : P(result.P0.template as<T>()),
          Qc(symmetric_part(result.Qc.template as<T>())),
          q_is_diagonal(is_diagonal(Qc)),
          noise_valid_(detail::design_runs(result.success, result.status) && detail::runnable_covariance(Qc)),
          covariance_valid_(detail::runnable_covariance(P)) {}

    /**
     * @brief Propagate the error mean and covariance over one step of @p dt (the nominal state is
     *        integrated by the caller)
     *
     *     {F, G}    = propagate_nominal(dt)
     *     δx[k+1|k] = F δx[k|k]
     *     P[k+1|k]  = F (P[k|k] + Q_d) Fᵀ + Q_d,   Q_d = (dt/2)·G Q_c Gᵀ
     *
     * Q_c is the symmetric part the filter keeps: a callable that returns F alone has G = I and adds
     * it as it is, one that returns an ErrorStateJacobian adds G Q_c Gᵀ of the same matrix. An invalid filter, or a dt that is not finite or is negative,
     * changes nothing (the callable is not called) and is refused (last_status()).
     *
     * @param propagate_nominal (dt) → F, or (dt) → ErrorStateJacobian{F, G}
     * @param dt                Step [s] the density is integrated over (≥ 0)
     */
    template<typename PredictFn>
        requires ESKFPredictFn<PredictFn, T, NDX>
    constexpr void predict(const PredictFn& propagate_nominal, const T dt) {
        if (!valid() || !detail::period_usable(dt)) {
            record(false);
            return;
        }
        const auto jacobian = propagate_nominal(dt);
        if constexpr (damp::convertible_to<decltype(jacobian), ErrorStateJacobian<T, NDX>>) {
            const ErrorStateJacobian<T, NDX>& ej = jacobian;
            propagate(ej.F, quadratic_form(ej.G, Qc) * (dt * T{0.5}));
        } else {
            const Matrix<NDX, NDX, T>& F = jacobian;
            propagate(F, Qc * (dt * T{0.5}));
        }
    }

    /**
     * @brief Propagate over one step of @p dt with F's zeros and ones known at compile time
     *        (G = I): δx ← F δx, P ← F (P + Q_d) Fᵀ + Q_d in place, Q_d = (dt/2)·Q_c, with no term
     *        for a zero and no multiply for a one
     *
     * The same numbers as predict() with F dense, to rounding, on the exactly symmetric P the filter
     * keeps (P0 has to be symmetric). A diagonal Q_c adds only its diagonal. An invalid filter, or a
     * dt that is not finite or is negative, changes nothing and is refused (last_status()).
     *
     * @tparam Pattern F's sparsity pattern
     * @param F  The transition of δx over the step, its runtime values filled in
     * @param dt Step [s] the density is integrated over (≥ 0)
     */
    template<const auto& Pattern>
    constexpr void predict(const PatternMatrix<Pattern, T>& F, const T dt) {
        if (!valid() || !detail::period_usable(dt)) {
            record(false);
            return;
        }
        const T half = dt * T{0.5};
        delta_x = F * delta_x;
        add_noise(half);
        quadratic_form_in_place(F, P);
        add_noise(half);
    }

    /**
     * @brief Joseph-form update with one reading of any size, from its innovation
     *
     * ν̄ = ν − H δx is the residual against the corrected estimate, which is ν itself after
     * reset_error_state (δx = 0). S = H P Hᵀ + R is symmetric positive definite, so
     * K = P Hᵀ S⁻¹ comes from S Kᵀ = H P by Cholesky, H P formed once for both. Then
     * δx ← δx + K ν̄ and P ← (I − K H) P (I − K H)ᵀ + K R Kᵀ, row by row from (I − K H) P
     * (detail::joseph_update): no I − K H and no triple product.
     *
     * @param innovation ν = y − h(x_nom), with any wrap the reading needs (a heading residual on (−π, π])
     * @param H          ∂h/∂δx at the nominal state (NY × NDX)
     * @param R          Covariance of the reading's noise
     *
     * Refused (last_status()), δx and P unchanged, if the filter is not valid(), the innovation is
     * not finite or S is not positive definite.
     */
    template<size_t NY>
    constexpr void update_innovation(
        const ColVec<NY, T>&                            innovation,
        const Matrix<NY, NDX, T>&                       H,
        const damp::type_identity_t<Matrix<NY, NY, T>>& R
    ) {
        if (!valid() || !finite(innovation)) {
            record(false);
            return;
        }
        Matrix<NDX, NY, T> K{detail::unfilled};
        if (!detail::joseph_update(P, H, R, K)) { // fail closed if S = H P Hᵀ + R is not positive definite
            record(false);
            return;
        }
        // Stack on any correction not yet injected. A single update after
        // reset_error_state (δx = 0) matches δx = K (y − h).
        correct(innovation, H, K);
        record(true);
    }

    /**
     * @brief Joseph-form update with H's zeros and ones known at compile time: the same factors as
     *        update_innovation with H dense, with no term for what H does not read
     *
     * With A = I − K H, P ← A P Aᵀ + K R Kᵀ stays that sum of two positive semidefinite terms; it is
     * not the shorter P − K H P, which can lose symmetry and positive definiteness to rounding. Only
     * the entries of A P that the result reads are computed: its lower triangle and the columns H
     * reads. The result is exactly symmetric.
     *
     * @tparam Pattern H's sparsity pattern
     * @param innovation ν = y − h(x_nom), with any wrap the reading needs
     * @param H          ∂h/∂δx at the nominal state, its runtime values filled in
     * @param R          Covariance of the reading's noise
     *
     * Refused (last_status()), δx and P unchanged, as update_innovation with H dense.
     */
    template<const auto& Pattern, size_t NY>
    constexpr void update_innovation(
        const ColVec<NY, T>&                            innovation,
        const PatternMatrix<Pattern, T>&                H,
        const damp::type_identity_t<Matrix<NY, NY, T>>& R
    ) {
        static_assert(PatternMatrix<Pattern, T>::NR == NY && PatternMatrix<Pattern, T>::NC == NDX, "H is NY × NDX.");
        if (!valid() || !finite(innovation)) {
            record(false);
            return;
        }
        Matrix<NDX, NY, T> K{detail::unfilled};
        if (!detail::joseph_update(P, H, R, K)) {
            record(false);
            return;
        }
        correct(innovation, H, K);
        record(true);
    }

    /**
     * @brief Zero the error state after its correction is injected into the nominal state
     *
     * G is the reset Jacobian (P ← G P Gᵀ); for a right-multiplicative attitude error its
     * attitude block is detail::attitude_reset_jacobian(δθ).
     */
    constexpr void reset_error_state(const Matrix<NDX, NDX, T>& G = Matrix<NDX, NDX, T>::identity()) {
        delta_x = ColVec<NDX, T>{};
        P = quadratic_form(G, P);
    }

    /** @brief Zero the error state, with the reset Jacobian's zeros and ones known at compile time: P ← G P Gᵀ in place. */
    template<const auto& Pattern>
    constexpr void reset_error_state(const PatternMatrix<Pattern, T>& G) {
        delta_x = ColVec<NDX, T>{};
        quadratic_form_in_place(G, P);
    }

    /** @brief The error-state estimate δx (zero after reset_error_state). */
    [[nodiscard]] constexpr const ColVec<NDX, T>& error_state() const { return delta_x; }
    /** @brief The error covariance P. */
    [[nodiscard]] constexpr const Matrix<NDX, NDX, T>& covariance() const { return P; }
    /** @brief The process-noise density Q_c on δẋ, which each predict integrates over its dt: the symmetric part of the one given. */
    [[nodiscard]] constexpr const Matrix<NDX, NDX, T>& process_noise_density() const { return Qc; }
    /** @brief What the last measurement update did: taken, or refused (δx and P unchanged); refused too once predict refused its dt, until the next update. */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }
    /**
     * @brief True when the filter runs: from a successful design, or a Q_c that is a covariance,
     *        with a P₀ that is one (the last reset(dx0, P0)'s, if any). An invalid filter changes
     *        nothing.
     */
    [[nodiscard]] constexpr bool valid() const { return noise_valid_ && covariance_valid_; }

    /**
     * @brief Overwrite the correction before injecting it: cap an attitude-error step so a bad
     *        measurement cannot slew the quaternion, or freeze a saturated bias correction
     */
    constexpr void set_error_state(const ColVec<NDX, T>& dx_new) { delta_x = dx_new; }

    /** @brief Forget the last status, as KalmanFilter::reset() does; the error state and its covariance are left in place (the filter keeps no innovation: the caller hands it each update). */
    constexpr void reset() { last_status_ = UpdateStatus::ok; }

    /**
     * @brief Replace the error state and its covariance: a re-initialization, or the result of a
     *        propagation done outside the filter. Q_c stays, and the last status is forgotten.
     *
     * A @p P0 that is not positive semidefinite or not finite does not compile when
     * constant-evaluated; at run time valid() is false until a reset with one that is.
     */
    constexpr void reset(const ColVec<NDX, T>& dx0, const Matrix<NDX, NDX, T>& P0) {
        delta_x = dx0;
        P = P0;
        covariance_valid_ = detail::runnable_covariance(P0);
        last_status_ = UpdateStatus::ok;
    }

private:
    template<size_t, typename>
    friend struct ErrorStateKalmanFilter;

    template<size_t N, typename U>
    friend constexpr void detail::refuse_update(ErrorStateKalmanFilter<N, U>& filter);

    Matrix<NDX, NDX, T> P{};                            ///< Error covariance
    Matrix<NDX, NDX, T> Qc{};                           ///< Process-noise density on δẋ, its symmetric part
    ColVec<NDX, T>      delta_x{};                      ///< Error state δx
    bool                q_is_diagonal{true};            ///< Q_c has no off-diagonal entries: predict adds only its diagonal
    UpdateStatus        last_status_{UpdateStatus::ok}; ///< What the last measurement update did
    bool                noise_valid_{false};            ///< From a successful design, or a Q_c that is a covariance
    bool                covariance_valid_{true};        ///< P₀, at construction or the last reset, a covariance

    /** @brief δx ← F δx and P ← F (P + Q_d) Fᵀ + Q_d: @p half, the step's Q_d, before the transition and after, each exactly symmetric. */
    constexpr void propagate(const Matrix<NDX, NDX, T>& F, const Matrix<NDX, NDX, T>& half) {
        // After an inject δx = 0 and this is a no-op; a correction that has not
        // been injected yet must still be carried through the error dynamics.
        delta_x = F * delta_x;
        P = quadratic_form(F, Matrix<NDX, NDX, T>(P + half)) + half;
    }

    /**
     * @brief ½(M + Mᵀ), the density a predict adds whatever its G: kept once, where Q_c is set, so
     *        no predict symmetrizes it and G = I and any other G add the same matrix. A symmetric
     *        M is returned as it is, to the bit.
     */
    [[nodiscard]] static constexpr Matrix<NDX, NDX, T> symmetric_part(const Matrix<NDX, NDX, T>& m) {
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

    /** @brief Keep an update's outcome for last_status(). */
    constexpr void record(bool taken) { last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused; }

    /**
     * @brief δx ← δx + K (ν − H δx), on one stored δx (detail::correct_estimate): both forms of
     *        update_innovation correct through here
     */
    template<size_t NY, typename HMatrix>
    constexpr void correct(const ColVec<NY, T>& innovation, const HMatrix& H, const Matrix<NDX, NY, T>& K) {
        detail::correct_estimate(delta_x, [innovation, &H, &K](ColVec<NDX, T>& dx) {
            const ColVec<NY, T> innov_bar = innovation - (H * dx);
            dx = dx + (K * innov_bar);
        });
    }

    /** @brief Whether every entry of an innovation is finite: a NaN or ±Inf reading is refused, not taken into δx. */
    template<size_t NY>
    [[nodiscard]] static constexpr bool finite(const ColVec<NY, T>& v) {
        return mat::all_of(v, [](T e) { return damp::isfinite(e); });
    }

    /** @brief P ← P + Q_c·@p scale, exactly symmetric (Q_c is): the diagonal, then the pairs off it when Q_c has any. */
    constexpr void add_noise(T scale) {
        for (size_t i = 0; i < NDX; ++i) {
            P(i, i) += Qc(i, i) * scale;
        }
        if (q_is_diagonal) {
            return;
        }
        for (size_t i = 0; i < NDX; ++i) {
            for (size_t j = 0; j < i; ++j) {
                const T q = Qc(i, j) * scale;
                P(i, j) += q;
                P(j, i) += q;
            }
        }
    }
};

/** @brief Deduce the filter from its design, keeping the result's scalar. */
template<size_t NDX, size_t NY, typename T>
ErrorStateKalmanFilter(const design::ESKFResult<NDX, NY, T>&) -> ErrorStateKalmanFilter<NDX, T>;

} // namespace damp
