// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file sensor_fusion.hpp
 * @brief Orientation estimation filters for IMU sensor fusion
 *
 * Provides several filters of increasing sophistication, each built from its design:
 *
 * | Runtime | Design | Tuning |
 * | --- | --- | --- |
 * | ComplementaryFilter (and ComplementaryFilter<T, T>, one scalar from a reading and its rate) | design::complementary | the crossover τ [s] |
 * | MadgwickFilter: gradient-descent AHRS (accel + mag) | design::madgwick | the gyro's error [rad/s], or β |
 * | MahonyFilter: nonlinear complementary filter with PI correction | design::mahony | Kp [rad/s], Ki [rad/s²] |
 * | ESKFOrientationFilter: Tier-3 attitude ESKF (IMU NY=3 or MARG NY=6) | design::eskf_imu, design::eskf_marg | the sensors' noise |
 *
 * Each design checks its tuning and says why it failed (DesignStatus); the runtime refuses a
 * failed one where it is constant-evaluated and is not valid() at run time. Every step takes its
 * own dt, so no design holds a sample time. The ESKF's runtime tick is ESKFOrientationFilter::step
 * (not free functions that take a bare @c ErrorStateKalmanFilter).
 *
 * @see "An efficient orientation filter for inertial and inertial/magnetic
 *      sensor arrays" (Madgwick, 2010)
 * @see "Nonlinear Complementary Filters on the Special Orthogonal Group"
 *      (Mahony et al., 2008)
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017)
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/ins_mechanization.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/pattern_matrix.hpp"

namespace damp {

namespace detail {

/**
 * @brief A complementary filter's blend over one tick: α = τ/(τ + dt), the share the propagated
 *        estimate keeps; 0 (follow the reading) when τ + dt is not finite and positive
 */
template<typename T>
[[nodiscard]] constexpr T complementary_alpha(T tau, T dt) {
    const T den = tau + dt;
    return damp::finite_positive(den) ? (tau / den) : T{0};
}

/** @brief Whether an orientation filter can predict on a gyro reading over @p dt: both finite and dt not negative. One that is not would stay in the estimate, so the step holds it. */
template<typename T>
[[nodiscard]] constexpr bool gyro_sample_usable(const Vec3<T>& gyro, T dt) {
    return entries_finite(gyro) && period_usable(dt);
}

} // namespace detail

namespace design {

/**
 * @struct ComplementarySpec
 * @brief Sets a complementary filter's crossover by its time constant τ, where the rate hands over to
 *        the reading.
 *
 * Above @f$1/\tau@f$ the estimate follows the integrated rate, and below it the reading. The filter
 * is often written with a blend @f$\alpha@f$ per tick of a fixed period @f$T_s@f$. That blend is
 * @f$\tau = \alpha T_s / (1 - \alpha)@f$: @f$\alpha = 0.98@f$ at 100 Hz is
 * @f$\tau = 0.49\;\text{s}@f$.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct ComplementarySpec {
    T tau{}; ///< Crossover time constant τ [s], > 0 (larger values trust the rate longer)

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ComplementarySpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct ScalarEstimate
 * @brief Makes a complementary filter blend one measurement with its rate, in place of an orientation
 *        from an accelerometer and a gyroscope.
 *
 * The design deploys as `ComplementaryFilter<T, T>`, whose `step(measurement, rate, dt)` estimates
 * one scalar, such as a tilt about one axis, or an altitude from a barometer and a climb rate.
 */
struct ScalarEstimate {
    using option_kind = kind::ComplementaryEstimate; ///< Design option kind (complementary estimate type)
};

/**
 * @struct OrientationEstimate
 * @brief Makes a complementary filter estimate an orientation from an accelerometer and a gyroscope.
 *
 * This is the default of `design::complementary`. The design deploys as `ComplementaryFilter<T>`,
 * whose tick is `step(accel, gyro, dt)`.
 */
struct OrientationEstimate {
    using option_kind = kind::ComplementaryEstimate; ///< Design option kind (complementary estimate type)
};

namespace detail {

/** @brief The options design::complementary takes: what it estimates. */
using complementary_options = option_set<kind::ComplementaryEstimate>;

} // namespace detail

/**
 * @struct ComplementaryResult
 * @brief Design result for a complementary filter: crossover time constant τ and status.
 *
 * Both `ComplementaryFilter<T>` (orientation) and `ComplementaryFilter<T, T>` (one scalar) are built
 * from it. A filter built from a failed design does not compile when constant-evaluated, and the
 * error names `status`. At run time that filter is not `valid()`.
 *
 * @tparam Estimate What the filter estimates: OrientationEstimate (default) or ScalarEstimate
 */
template<typename T = double, typename Estimate = OrientationEstimate>
struct [[nodiscard]] ComplementaryResult {
    ComplementarySpec<T> gains{};                                 ///< Crossover time constant τ
    bool                 success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus         status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr ComplementaryResult<U, Estimate> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a complementary filter from its crossover time constant τ.
 *
 * Designs a complementary filter, which fuses a rate with a reading of the same quantity. It trusts
 * the rate above the crossover @f$1/\tau@f$ and the reading below it. Each tick propagates the
 * estimate with the rate, then blends it toward the reading by @f$1 - \alpha@f$, where
 * @f$\alpha = \tau / (\tau + dt)@f$. The crossover is therefore @f$1/\tau@f$ at any sample rate.
 * `design::complementary({.tau = 0.5})` deploys as `ComplementaryFilter<T>`, which estimates an
 * orientation. With `ScalarEstimate` the design deploys as `ComplementaryFilter<T, T>`, which
 * estimates one scalar.
 *
 * @param spec Crossover time constant τ [s].
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref ComplementaryResult) holding τ and status.
 *
 * @par Errors
 * - `invalid_parameter`: `tau` is not finite and positive.
 *
 * @see "A Comparison of Complementary and Kalman Filtering" (Higgins, 1975), IEEE Trans. Aerospace and Electronic Systems 11(3)
 */
template<typename T = double, typename... Opts>
[[nodiscard]] constexpr auto complementary(const ComplementarySpec<T>& spec, const Opts&... opts) {
    detail::complementary_options::check<Opts...>();
    (static_cast<void>(opts), ...);
    ComplementaryResult<T, detail::option_t<kind::ComplementaryEstimate, OrientationEstimate, Opts...>> out{.gains = spec};
    return detail::set_status(out, damp::finite_positive(spec.tau) ? DesignStatus::ok : DesignStatus::invalid_parameter);
}

/**
 * @struct MadgwickSpec
 * @brief Sets a Madgwick filter's gain β from its gyroscope's error, β = √(3/4)·ω̃_β.
 *
 * Madgwick's gain β is the rate at which the gradient step turns the estimate. This spec sets it
 * from the gyroscope's mean-zero measurement error on each axis, ω̃_β: β = √(3/4)·ω̃_β (Madgwick,
 * 2010, §3.6). A larger β trusts the accelerometer and the magnetometer more, and the gyroscope
 * less.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct MadgwickSpec {
    T gyro_error{}; ///< [rad/s] ω̃_β, the gyroscope's mean-zero measurement error on each axis (> 0)
};

/**
 * @struct MadgwickGains
 * @brief Gives a Madgwick filter's gain β directly: `design::madgwick({.beta = 0.1})`.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct MadgwickGains {
    T beta{}; ///< [rad/s] β, the gradient step's rate (> 0)

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MadgwickGains<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct MadgwickResult
 * @brief A Madgwick filter's design: its β, and whether and why it failed
 *
 * A runtime built from a failed one does not compile when constant-evaluated, the error naming
 * @c status; at run time it is not valid().
 */
template<typename T = double>
struct [[nodiscard]] MadgwickResult {
    MadgwickGains<T> gains{};                                 ///< β
    bool             success{false};                          ///< status == DesignStatus::ok
    DesignStatus     status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MadgwickResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a Madgwick filter from the gain β you choose: `design::madgwick({.beta = 0.1})`.
 *
 * The design refuses a β that is not finite and positive with invalid_parameter.
 *
 * @param gains The gain β [rad/s]
 * @return The design, a @ref MadgwickResult for MadgwickFilter to run.
 */
template<typename T = double>
[[nodiscard]] constexpr MadgwickResult<T> madgwick(const MadgwickGains<T>& gains) {
    MadgwickResult<T> out{.gains = gains};
    return detail::set_status(out, damp::finite_positive(gains.beta) ? DesignStatus::ok : DesignStatus::invalid_parameter);
}

/**
 * @brief Designs a Madgwick filter from its gyroscope's error: `design::madgwick({.gyro_error = 0.05})`.
 *
 * The gain is the paper's rule, β = √(3/4)·ω̃_β. The design refuses an ω̃_β that is not finite and
 * positive with invalid_parameter.
 *
 * @param spec The gyroscope's mean-zero error ω̃_β on each axis [rad/s]
 * @return The design, a @ref MadgwickResult for MadgwickFilter to run.
 *
 * @see "An efficient orientation filter for inertial and inertial/magnetic sensor arrays"
 *      (Madgwick, 2010), §3.6 (filter gains)
 */
template<typename T = double>
[[nodiscard]] constexpr MadgwickResult<T> madgwick(const MadgwickSpec<T>& spec) {
    return madgwick(MadgwickGains<T>{.beta = damp::sqrt(static_cast<T>(0.75)) * spec.gyro_error});
}

/**
 * @struct MahonyGains
 * @brief Sets a Mahony filter's PI gains on the orientation error: `design::mahony({.Kp = 1.0, .Ki = 0.1})`.
 *
 * Kp is the filter's crossover: below it the vector readings set the orientation, and above it the
 * gyroscope does. With Ki = 0 each axis is ComplementaryFilter's blend, with τ = 1/Kp. Ki integrates
 * the error into an estimate of the gyroscope's bias. The linearized error's characteristic
 * polynomial is s² + Kp·s + Ki, so Ki = Kp²/4 is critically damped.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct MahonyGains {
    T Kp{}; ///< [rad/s] Proportional gain: the crossover (> 0)
    T Ki{}; ///< [rad/s²] Integral gain, the gyro bias's estimate (≥ 0; 0 for none)

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MahonyGains<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct MahonyResult
 * @brief A Mahony filter's design: its Kp and Ki, and whether and why it failed
 *
 * A runtime built from a failed one does not compile when constant-evaluated, the error naming
 * @c status; at run time it is not valid().
 */
template<typename T = double>
struct [[nodiscard]] MahonyResult {
    MahonyGains<T> gains{};                                 ///< Kp, Ki
    bool           success{false};                          ///< status == DesignStatus::ok
    DesignStatus   status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MahonyResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a Mahony filter from its PI gains: `design::mahony({.Kp = 1.0, .Ki = 0.1})`.
 *
 * The design refuses a Kp that is not finite and positive, or a Ki that is not finite and ≥ 0, with
 * invalid_parameter.
 *
 * @param gains The gains Kp [rad/s] and Ki [rad/s²]
 * @return The design, a @ref MahonyResult for MahonyFilter to run.
 *
 * @see "Nonlinear Complementary Filters on the Special Orthogonal Group" (Mahony, Hamel &
 *      Pflimlin, 2008), IEEE TAC 53(5)
 */
template<typename T = double>
[[nodiscard]] constexpr MahonyResult<T> mahony(const MahonyGains<T>& gains) {
    MahonyResult<T> out{.gains = gains};
    const bool      in_domain = damp::finite_positive(gains.Kp) && damp::finite_non_negative(gains.Ki);
    return detail::set_status(out, in_domain ? DesignStatus::ok : DesignStatus::invalid_parameter);
}

} // namespace design

/**
 * @brief Complementary filter: a fast, drifting rate fused with a slow, absolute reading,
 *        crossing over at 1/τ
 *
 * One law on two kinds of estimate. Each tick propagates the estimate with the rate over dt and
 * blends it toward what the reading says by 1 − α, α = τ/(τ + dt):
 *
 *     x ← α·(x ⊕ rate·dt) + (1 − α)·reading
 *
 * so the rate is high-passed and the reading low-passed at the same crossover 1/τ, whatever the
 * sample rate. Larger τ trusts the rate longer. Both are built from design::complementary:
 * `ComplementaryFilter<float> f{design::complementary({.tau = 0.5})}`; a failed design does not
 * compile where the filter is constant-evaluated, and at run time the filter is not valid(). The
 * first usable reading seeds the estimate (no start-up ramp from zero or the identity), reset()
 * waits for the next one, and a reading that cannot be used (not finite, or an accelerometer that
 * reads nothing) skips the blend: the rate alone carries the estimate that tick. A rate or a dt
 * that is not finite, or a negative dt, leaves nothing to propagate with: the step is refused and the estimate held.
 *
 * - `ComplementaryFilter<T>` (Estimate = Quaternion<T>, the default) estimates an orientation
 *   from an accelerometer's tilt and a gyro's rates: step(accel, gyro, dt), orientation().
 * - `ComplementaryFilter<T, T>` estimates one scalar from an absolute reading and its rate: a
 *   tilt angle from an inclinometer and one gyro axis, an altitude from a barometer and a
 *   vertical speed. step(measurement, rate, dt), value().
 *
 * For a gain on the orientation error and a gyro-bias estimate use @ref MahonyFilter (the
 * nonlinear complementary filter on SO(3)); for a covariance, @ref ESKFOrientationFilter.
 *
 * @see "A Comparison of Complementary and Kalman Filtering" (Higgins, 1975), IEEE Trans. Aerospace and Electronic Systems 11(3)
 * @see "Nonlinear Complementary Filters on the Special Orthogonal Group" (Mahony et al., 2008)
 *
 * @tparam T        Scalar type (default: float)
 * @tparam Estimate What the filter estimates: Quaternion<T> (default) or T
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a `constexpr`
 *               design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<typename T = float, typename Estimate = Quaternion<T>, typename Gains = void>
class ComplementaryFilter;

/**
 * @brief Complementary filter for orientation: gyro rates fused with the accelerometer's tilt
 *
 * Blends gyroscope integration (high-frequency) with accelerometer tilt
 * (low-frequency), crossing over at 1/τ: each tick slerps toward the accelerometer
 * tilt by dt/(τ + dt), i.e. 1 − α as in the scalar ComplementaryFilter<T, T>, so
 * the crossover does not depend on the sample rate. Yaw is carried by the gyro
 * alone (the accelerometer does not observe it). The first usable accelerometer reading sets
 * the tilt outright, and reset() returns to the identity and waits for the next.
 *
 * Conventions (shared by @ref MadgwickFilter and @ref MahonyFilter):
 * @c orientation() is body → world (@c q.rotate(v_body) is in the world frame,
 * z up), the same as @ref ESKFOrientationFilter and @ref InsState; @p accel is
 * the specific force in the body frame, the accelerometer output, as for
 * @ref ESKFOrientationFilter and @ref ImuSample — at rest and level it reads
 * (0, 0, +g).
 *
 * @tparam T Scalar type (default: float)
 */
template<typename T, typename Gains>
class ComplementaryFilter<T, Quaternion<T>, Gains> {
    using Store = detail::gain_store_t<Gains, detail::PlainGainSet<design::ComplementarySpec<T>>>; ///< The gains' storage
    static constexpr bool kHeld = !Store::constant;                                                ///< The gains are members: set_gains changes them

    [[no_unique_address]] Store                                 k_{}; ///< The gains: members, or no storage on a `constexpr` design's Law<kRes, T>
    Quaternion<T>                                               q{Quaternion<T>::identity()};
    bool                                                        seeded{false};
    UpdateStatus                                                last_status_{UpdateStatus::ok};
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false}; ///< Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable

public:
    /** @brief A filter with no design to run: not valid() until it is assigned one. */
    constexpr ComplementaryFilter() = default;

    /** @brief From its design, in any scalar: the crossover τ (larger trusts the gyro longer). */
    template<typename U>
    constexpr ComplementaryFilter(const design::ComplementaryResult<U, design::OrientationEstimate>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(design.success, design.status, damp::finite_positive(static_cast<T>(design.gains.tau)))) {
        if constexpr (kHeld) {
            k_.set.gains = design.gains.template as<T>();
        }
    }

    /**
     * @brief One tick: integrate @p gyro over @p dt, then blend toward the accelerometer tilt
     *
     * A zero or non-finite @p accel skips the blend (gyro only), as the
     * @ref ESKFOrientationFilter accel gate does, and last_status() is refused. The first usable
     * one takes its tilt outright. A @p gyro or @p dt that is not finite, or a negative @p dt, is refused, and so is a
     * step of a filter that is not valid(): neither changes anything.
     *
     * @return The orientation estimate q̂ (body→world), orientation()
     */
    constexpr const Quaternion<T>& step(const Vec3<T>& accel, const Vec3<T>& gyro, T dt) {
        if (!valid() || !detail::gyro_sample_usable(gyro, dt)) {
            last_status_ = UpdateStatus::refused;
            return q;
        }
        q = q.integrate_body_rates(gyro, dt);

        const T a_mag = accel.norm();
        if (!damp::finite_positive(a_mag)) {
            last_status_ = UpdateStatus::refused;
            return q;
        }

        // Specific force in body for body→world ZYX attitude (ψ, θ, φ):
        // Rᵀ·[0,0,1] = [−sinθ, sinφ·cosθ, cosφ·cosθ]. Invert for roll/pitch;
        // the pitch denominator is the horizontal (y,z) magnitude.
        const Vec3<T> a_norm = accel / a_mag;
        const T       roll = damp::atan2(a_norm[1], a_norm[2]);
        const T       pitch = damp::atan2(-a_norm[0], damp::hypot(a_norm[1], a_norm[2]));

        const T weight = seeded ? (T{1} - detail::complementary_alpha(k_->gains.tau, dt)) : T{1}; // 1 − α; τ = dt = 0: follow the accelerometer
        seeded = true;
        last_status_ = UpdateStatus::ok;
        detail::correct_estimate(q, [pitch, roll, weight](Quaternion<T>& qhat) {
            // Keep the gyro-integrated yaw: the accelerometer carries no heading.
            const T             yaw = Euler<T, EulerOrder::ZYX>::from_quaternion(qhat).yaw();
            const Quaternion<T> q_accel = Quaternion<T>::from_euler(Euler<T, EulerOrder::ZYX>(yaw, pitch, roll));
            qhat = Quaternion<T>::slerp(qhat, q_accel, weight).normalized();
        });
        return q;
    }

    [[nodiscard]] constexpr const Quaternion<T>& orientation() const { return q; } ///< body→world

    /** @brief The crossover time constant τ it runs. */
    [[nodiscard]] constexpr design::ComplementarySpec<T> gains() const { return k_->gains; }

    /**
     * @brief Retune the filter to @p g, its estimate kept
     * @return false, nothing changed, on a filter that is not valid() or for gains design::complementary would refuse
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::ComplementarySpec<T>& g)
        requires kHeld
    {
        if (!valid_ || !damp::finite_positive(g.tau)) {
            return false;
        }
        k_.set.gains = g;
        return true;
    }

    /**
     * @brief Install another design, in any scalar: its τ
     *
     * The estimate stays. It starts a runtime that is not valid(), as one built from the design.
     * @return false, nothing changed, for a failed design, or a τ that this scalar cannot hold
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::ComplementaryResult<U, design::OrientationEstimate>& result) {
        return detail::install_redesign(*this, result.template as<T>());
    }

    /** @brief True when built from a successful design; an invalid filter's step changes nothing. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief What the last step did with its accelerometer reading: blended it, or refused one that was zero or not finite (gyro only), or the whole step for a gyro or dt that was not finite or a negative dt (the estimate held). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Back to the identity; the next usable accelerometer reading sets the tilt again. τ stays. */
    constexpr void reset() {
        q = Quaternion<T>::identity();
        seeded = false;
        last_status_ = UpdateStatus::ok;
    }
};

/**
 * @brief Scalar (1-D) complementary filter: an absolute reading fused with its rate
 *
 * The classic two-input sensor blend: high-pass an integrated *rate* signal
 * (low drift, but accumulates error) and low-pass an *absolute* measurement
 * (no drift, but noisy), crossing them over at `1/τ`:
 *
 *   y ← α·(y + rate·dt) + (1−α)·measurement,   α = τ / (τ + dt).
 *
 * The textbook example is tilt from a gyro (`rate`) and accelerometer
 * (`measurement`); also altitude from baro + vertical speed, etc. For full
 * 3-D orientation use ComplementaryFilter<T> (on a quaternion) or @ref MahonyFilter.
 *
 * The first finite measurement seeds the state (no start-up ramp); a measurement that is not
 * finite skips the blend, so the rate alone carries the estimate that tick, and last_status() is
 * refused. It is refused too for a rate or a dt that is not finite and for a negative dt, and the estimate held.
 *
 * @tparam T Scalar type (default: float)
 */
template<typename T, typename Gains>
class ComplementaryFilter<T, T, Gains> {
    using Store = detail::gain_store_t<Gains, detail::PlainGainSet<design::ComplementarySpec<T>>>; ///< The gains' storage
    static constexpr bool kHeld = !Store::constant;                                                ///< The gains are members: set_gains changes them

public:
    /** @brief A filter with no design to run: not valid() until it is assigned one. */
    constexpr ComplementaryFilter() = default;

    /** @brief From its design, in any scalar: the crossover τ (larger trusts the rate longer). */
    template<typename U>
    constexpr ComplementaryFilter(const design::ComplementaryResult<U, design::ScalarEstimate>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(design.success, design.status, damp::finite_positive(static_cast<T>(design.gains.tau)))) {
        if constexpr (kHeld) {
            k_.set.gains = design.gains.template as<T>();
        }
    }

    /**
     * @brief One tick: propagate with @p rate over @p dt and blend toward @p measurement
     *
     * A filter that is not valid(), or a @p rate or @p dt that is not finite or a negative @p dt, changes nothing.
     *
     * @param measurement Absolute (slow/noisy) reading
     * @param rate        Its derivative (fast/low-drift)
     * @param dt          Sample time [s]
     * @return The estimate, value()
     */
    constexpr T step(T measurement, T rate, T dt) {
        const bool runs = valid() && damp::isfinite(rate) && detail::period_usable(dt);
        const bool usable = runs && damp::isfinite(measurement);
        last_status_ = usable ? UpdateStatus::ok : UpdateStatus::refused;
        if (!runs) {
            return y_;
        }
        if (!init_) {
            if (usable) {
                y_ = measurement;
                init_ = true;
            }
            return y_;
        }
        const T predicted = y_ + (rate * dt);
        if (!usable) {
            y_ = predicted;
            return y_;
        }
        const T alpha = detail::complementary_alpha(k_->gains.tau, dt); // τ = dt = 0: follow the measurement
        y_ = (alpha * predicted) + ((T{1} - alpha) * measurement);
        return y_;
    }

    /** @brief The estimate. */
    [[nodiscard]] constexpr T value() const { return y_; }

    /** @brief The crossover time constant τ it runs. */
    [[nodiscard]] constexpr design::ComplementarySpec<T> gains() const { return k_->gains; }

    /**
     * @brief Retune the filter to @p g, its estimate kept
     * @return false, nothing changed, on a filter that is not valid() or for gains design::complementary would refuse
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::ComplementarySpec<T>& g)
        requires kHeld
    {
        if (!valid_ || !damp::finite_positive(g.tau)) {
            return false;
        }
        k_.set.gains = g;
        return true;
    }

    /**
     * @brief Install another design, in any scalar: its τ
     *
     * The estimate stays. It starts a runtime that is not valid(), as one built from the design.
     * @return false, nothing changed, for a failed design, or a τ that this scalar cannot hold
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::ComplementaryResult<U, design::ScalarEstimate>& result) {
        return detail::install_redesign(*this, result.template as<T>());
    }

    /** @brief True when built from a successful design; an invalid filter's step changes nothing. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief What the last step did with its measurement: blended it, or refused one that was not finite (the rate alone), or the whole step for a rate or dt that was not finite or a negative dt (the estimate held). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Back to 0; the next finite measurement seeds the estimate again. τ stays. */
    constexpr void reset() {
        y_ = T{0};
        init_ = false;
        last_status_ = UpdateStatus::ok;
    }

private:
    [[no_unique_address]] Store                                 k_{}; ///< The gains: members, or no storage on a `constexpr` design's Law<kRes, T>
    T                                                           y_{T{0}};
    bool                                                        init_{false};
    UpdateStatus                                                last_status_{UpdateStatus::ok};
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false}; ///< Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable
};

/** @brief Deduce the orientation filter from its design, keeping the result's scalar. */
template<typename T>
ComplementaryFilter(const design::ComplementaryResult<T>&) -> ComplementaryFilter<T>;

/** @brief Deduce the scalar filter from a design with a ScalarEstimate. */
template<typename T>
ComplementaryFilter(const design::ComplementaryResult<T, design::ScalarEstimate>&) -> ComplementaryFilter<T, T>;

namespace detail {

/**
 * Mahony-style field-alignment error (measured × estimated, body frame) for a
 * body→world `q`: up from @p a_norm (unit specific force) and heading from
 * @p m_norm, whose world-frame reference is flattened to north = +Y. A zero
 * a_norm or m_norm drops its term.
 */
template<typename T>
[[nodiscard]] constexpr Vec3<T> attitude_field_error(const Quaternion<T>& q, const Vec3<T>& a_norm, const Vec3<T>& m_norm) {
    const Vec3<T>& up_meas = a_norm;
    const Vec3<T>  up_est = q.conjugate().rotate(Vec3<T>{T{0}, T{0}, T{1}});
    const Vec3<T>  h = q.rotate(m_norm);
    const Vec3<T>  m_est = q.conjugate().rotate(Vec3<T>{T{0}, damp::hypot(h[0], h[1]), h[2]});
    return up_meas.cross(up_est) + m_norm.cross(m_est);
}

/** @brief A field reading's direction and whether it is one: usable_direction()'s result. */
template<typename T>
struct FieldDirection {
    Vec3<T> dir{};         ///< @p v / |v|, or zero (its term left out)
    bool    usable{false}; ///< |v| finite and positive: dir is a unit vector
};

/**
 * @brief The direction of a field reading, @p v / |v|, or zero (its term left out) when |v| is zero or
 *        not finite, with that test's outcome, so no step takes the norm of the direction again
 */
template<typename T>
[[nodiscard]] constexpr FieldDirection<T> usable_direction(const Vec3<T>& v) {
    const T    n = v.norm();
    const bool usable = damp::finite_positive(n);
    return {usable ? Vec3<T>(v / n) : Vec3<T>{}, usable};
}

/** @brief A field-aided orientation step's status: ok when both readings were used, refused when one was left out. */
template<typename T>
[[nodiscard]] constexpr UpdateStatus field_readings_status(const FieldDirection<T>& a, const FieldDirection<T>& m) {
    return (a.usable && m.usable) ? UpdateStatus::ok : UpdateStatus::refused;
}

} // namespace detail

/**
 * @brief Madgwick gradient-descent AHRS filter
 *
 * Fuses gyroscope, accelerometer, and magnetometer using a gradient-descent
 * algorithm to minimize orientation error. Conventions as
 * @ref ComplementaryFilter (body → world, specific-force accel).
 *
 * Built from design::madgwick, from the gyroscope's error or a β you have:
 * `MadgwickFilter<float> f{design::madgwick({.gyro_error = 0.05})}`. A failed design does not
 * compile where the filter is constant-evaluated; at run time the filter is not valid() and its
 * step changes nothing.
 *
 * A reading that is zero or not finite is left out of the correction (a magnetometer that
 * drops out leaves the tilt correction, an accelerometer the heading), as ComplementaryFilter
 * skips one, and last_status() is refused for that step. A gyro or a dt that is not finite, or a negative dt,
 * refuses the whole step, the estimate held.
 *
 * @see "An efficient orientation filter for inertial and inertial/magnetic
 *      sensor arrays" (Madgwick, 2010)
 *
 * @tparam T Scalar type (default: float)
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a `constexpr`
 *               design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<typename T = float, typename Gains = void>
class MadgwickFilter {
    using Store = detail::gain_store_t<Gains, detail::PlainGainSet<design::MadgwickGains<T>>>; ///< The gains' storage
    static constexpr bool kHeld = !Store::constant;                                            ///< The gains are members: set_gains changes them

    [[no_unique_address]] Store                                 k_{}; ///< The gains: members, or no storage on a `constexpr` design's Law<kRes, T>
    Quaternion<T>                                               q{Quaternion<T>::identity()};
    UpdateStatus                                                last_status_{UpdateStatus::ok};
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false}; ///< Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable

public:
    /** @brief A filter with no design to run: not valid() until it is assigned one. */
    constexpr MadgwickFilter() = default;

    /** @brief From its design, in any scalar: β. */
    template<typename U>
    constexpr MadgwickFilter(const design::MadgwickResult<U>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(design.success, design.status, damp::finite_positive(static_cast<T>(design.gains.beta)))) {
        if constexpr (kHeld) {
            k_.set.gains = design.gains.template as<T>();
        }
    }

    /** @brief One tick: gyro rate plus a gradient-descent correction toward the accel/mag fields, integrated over @p dt. Returns the orientation estimate q̂, orientation(). */
    constexpr const Quaternion<T>& step(const Vec3<T>& accel, const Vec3<T>& gyro, const Vec3<T>& mag, T dt) {
        if (!valid() || !detail::gyro_sample_usable(gyro, dt)) {
            last_status_ = UpdateStatus::refused;
            return q;
        }
        const auto    a_dir = detail::usable_direction(accel);
        const auto    m_dir = detail::usable_direction(mag);
        const Vec3<T> a_norm = a_dir.dir;
        const Vec3<T> m_norm = m_dir.dir;
        last_status_ = detail::field_readings_status(a_dir, m_dir);
        detail::correct_estimate(q, [this, a_norm, m_norm, gyro, dt](Quaternion<T>& qhat) {
            const Vec3<T> e = detail::attitude_field_error(qhat, a_norm, m_norm);

            // q̇_gyro = ½ q ⊗ ω
            const Quaternion<T> q_dot_gyro = static_cast<T>(0.5) * qhat * Quaternion<T>{T{0}, gyro[0], gyro[1], gyro[2]};

            // Gradient-descent correction: ½ q ⊗ [0, e], normalized so the step size
            // is fixed at β regardless of error magnitude (the Madgwick characteristic).
            Quaternion<T> grad = static_cast<T>(0.5) * qhat * Quaternion<T>{T{0}, e[0], e[1], e[2]};
            const T       grad_norm = grad.norm();
            if (grad_norm > T{0}) {
                grad = grad / grad_norm;
            }

            const Quaternion<T> q_dot = Quaternion<T>(q_dot_gyro + k_->gains.beta * grad);
            qhat = (qhat + q_dot * dt).normalized();
        });
        return q;
    }

    [[nodiscard]] constexpr const Quaternion<T>& orientation() const { return q; } ///< body→world

    /** @brief The gain β it runs. */
    [[nodiscard]] constexpr design::MadgwickGains<T> gains() const { return k_->gains; }

    /**
     * @brief Retune the filter to @p g, its estimate kept
     * @return false, nothing changed, on a filter that is not valid() or for gains design::madgwick would refuse
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::MadgwickGains<T>& g)
        requires kHeld
    {
        if (!valid_ || !damp::finite_positive(g.beta)) {
            return false;
        }
        k_.set.gains = g;
        return true;
    }

    /**
     * @brief Install another design, in any scalar: its β
     *
     * The estimate stays. It starts a runtime that is not valid(), as one built from the design.
     * @return false, nothing changed, for a failed design, or a β that this scalar cannot hold
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::MadgwickResult<U>& result) {
        return detail::install_redesign(*this, result.template as<T>());
    }

    /** @brief True when built from a successful design; an invalid filter's step changes nothing. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief What the last step did with its readings: used both, or refused one that was zero or not finite (left out), or the whole step for a gyro or dt that was not finite or a negative dt (the estimate held). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Back to the identity. β stays. */
    constexpr void reset() {
        q = Quaternion<T>::identity();
        last_status_ = UpdateStatus::ok;
    }
};

/** @brief Deduce the filter from its design, keeping the result's scalar. */
template<typename T>
MadgwickFilter(const design::MadgwickResult<T>&) -> MadgwickFilter<T>;

namespace detail {

/** @brief A MahonyFilter's gains: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>, whose structure leaves the integral out at Ki = 0. */
template<typename T, bool Integral = true, bool Checked = false>
struct MahonyGainSet {
    static constexpr bool checked = Checked;   ///< A `constexpr` design's, checked where its Law is declared: valid() is true
    static constexpr bool integral = Integral; ///< The integral of the error is held

    design::MahonyGains<T> gains{}; ///< Kp and Ki
};

} // namespace detail

/**
 * @brief Mahony nonlinear complementary filter with PI correction
 *
 * Uses a proportional-integral controller on the orientation error
 * to correct gyroscope drift. Conventions as @ref ComplementaryFilter
 * (body → world, specific-force accel).
 *
 * Built from design::mahony: `MahonyFilter<float> f{design::mahony({.Kp = 1.0, .Ki = 0.1})}`. A
 * failed design does not compile where the filter is constant-evaluated; at run time the filter
 * is not valid() and its step changes nothing.
 *
 * A reading that is zero or not finite is left out of the correction, as in MadgwickFilter, and
 * last_status() is refused for that step. A gyro or a dt that is not finite, or a negative dt, refuses the whole
 * step, the estimate and the integral held.
 *
 * @see "Nonlinear Complementary Filters on the Special Orthogonal Group"
 *      (Mahony et al., 2008)
 *
 * @tparam T Scalar type (default: float)
 * @tparam Gains Where the gains live: void, the default, for members, or the constants of a `constexpr`
 *               design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<typename T = float, typename Gains = void>
class MahonyFilter {
    using Store = detail::gain_store_t<Gains, detail::MahonyGainSet<T>>; ///< The gains' storage
    static constexpr bool kHeld = !Store::constant;                      ///< The gains are members: set_gains changes them
    static constexpr bool kIntegral = Store::Set::integral;              ///< The integral of the error is held: the runtime's, or a design's with Ki > 0

    [[no_unique_address]] Store                                                               k_{};             ///< The gains: members, or no storage on a `constexpr` design's Law<kRes, T>
    [[no_unique_address]] detail::maybe<kIntegral, Vec3<T>, detail::OffSlot::mahony_integral> integral_error{}; ///< ∫e dt: none on a `constexpr` design's Law with Ki = 0
    Quaternion<T>                                                                             q{Quaternion<T>::identity()};
    UpdateStatus                                                                              last_status_{UpdateStatus::ok};
    [[no_unique_address]] detail::Validity<Store::Set::checked>                               valid_{false}; ///< Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable

public:
    /** @brief A filter with no design to run: not valid() until it is assigned one. */
    constexpr MahonyFilter() = default;

    /** @brief From its design, in any scalar: Kp and Ki. */
    template<typename U>
    constexpr MahonyFilter(const design::MahonyResult<U>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(design.success, design.status, damp::finite_positive(static_cast<T>(design.gains.Kp)) && damp::finite_non_negative(static_cast<T>(design.gains.Ki)))) {
        if constexpr (kHeld) {
            k_.set.gains = design.gains.template as<T>();
        }
    }

    /** @brief One tick: gyro rate plus the PI correction toward the accel/mag fields, integrated over @p dt. Returns the orientation estimate q̂, orientation(). */
    constexpr const Quaternion<T>& step(const Vec3<T>& accel, const Vec3<T>& gyro, const Vec3<T>& mag, T dt) {
        if (!valid() || !detail::gyro_sample_usable(gyro, dt)) {
            last_status_ = UpdateStatus::refused;
            return q;
        }
        // Without the magnetometer term yaw drift is uncorrected.
        const auto    a_dir = detail::usable_direction(accel);
        const auto    m_dir = detail::usable_direction(mag);
        const Vec3<T> a_norm = a_dir.dir;
        const Vec3<T> m_norm = m_dir.dir;
        last_status_ = detail::field_readings_status(a_dir, m_dir);
        detail::correct_estimate(q, [this, a_norm, m_norm, gyro, dt](Quaternion<T>& qhat) {
            const Vec3<T> error = detail::attitude_field_error(qhat, a_norm, m_norm);
            Vec3<T>       omega = gyro + k_->gains.Kp * error;
            if constexpr (kIntegral) {
                integral_error += error * dt;
                omega = omega + k_->gains.Ki * integral_error;
            }
            qhat = qhat.integrate_body_rates(omega, dt);
        });
        return q;
    }

    [[nodiscard]] constexpr const Quaternion<T>& orientation() const { return q; } ///< body→world

    /** @brief The gains Kp and Ki it runs. */
    [[nodiscard]] constexpr design::MahonyGains<T> gains() const { return k_->gains; }

    /**
     * @brief Retune the filter to @p g, its estimate kept
     * @return false, nothing changed, on a filter that is not valid() or for gains design::mahony would refuse, or, on a `constexpr`
     *         design's ::Tunable, a Ki other than 0 where its design has 0
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::MahonyGains<T>& g)
        requires kHeld
    {
        if (!valid_ || !damp::finite_positive(g.Kp) || !damp::finite_non_negative(g.Ki) || (!kIntegral && g.Ki != T{0})) {
            return false;
        }
        k_.set.gains = g;
        return true;
    }

    /**
     * @brief Install another design, in any scalar: its Kp and Ki
     *
     * The estimate and the integral stay. It starts a runtime that is not valid(), as one built from the design.
     * @return false, nothing changed, for a failed design, gains this scalar cannot hold, or, on a `constexpr` design's ::Tunable, a Ki its design left out
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::MahonyResult<U>& result) {
        return detail::install_redesign(*this, result.template as<T>());
    }

    /** @brief True when built from a successful design; an invalid filter's step changes nothing. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /** @brief What the last step did with its readings: used both, or refused one that was zero or not finite (left out), or the whole step for a gyro or dt that was not finite or a negative dt (the estimate held). */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Back to the identity, the integral of the error cleared. The gains stay. */
    constexpr void reset() {
        q = Quaternion<T>::identity();
        integral_error = {};
        last_status_ = UpdateStatus::ok;
    }
};

/** @brief Deduce the filter from its design, keeping the result's scalar. */
template<typename T>
MahonyFilter(const design::MahonyResult<T>&) -> MahonyFilter<T>;

namespace detail {

/** @brief design::complementary's deploys as the ComplementaryFilter of its estimate, an orientation or with a ScalarEstimate a scalar; ::Tunable's set_gains retunes τ. */
template<typename U, typename E>
struct law_family<design::ComplementaryResult<U, E>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = ComplementaryFilter<T, damp::conditional_t<damp::is_same_v<E, design::ScalarEstimate>, T, Quaternion<T>>, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = PlainGainSet<design::ComplementarySpec<T>, true>;
        const auto gains = Res.gains.template as<T>();
        return damp::finite_positive(gains.tau) ? damp::optional<Set>{Set{.gains = gains}} : damp::nullopt;
    }
};

/** @brief design::madgwick's deploys as MadgwickFilter; ::Tunable's set_gains retunes β. */
template<typename U>
struct law_family<design::MadgwickResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = MadgwickFilter<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = PlainGainSet<design::MadgwickGains<T>, true>;
        const auto g = Res.gains.template as<T>();
        return damp::finite_positive(g.beta) ? damp::optional<Set>{Set{.gains = g}} : damp::nullopt;
    }
};

/** @brief design::mahony's deploys as MahonyFilter: at Ki = 0 it holds no integral of the error, and ::Tunable's set_gains refuses a Ki. */
template<typename U>
struct law_family<design::MahonyResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = MahonyFilter<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = MahonyGainSet<T, (Res.gains.Ki != U{0}), true>;
        const auto g = Res.gains.template as<T>();
        return (damp::finite_positive(g.Kp) && damp::finite_non_negative(g.Ki)) ? damp::optional<Set>{Set{.gains = g}} : damp::nullopt;
    }
};

/** @brief The shape of the 6-state attitude transition: I, but for δθ's off-diagonal and −dt on δb_g. */
inline constexpr auto kAttitudeTransitionPattern = SparsityPattern<6, 6>::identity().values_off_diagonal(0, 0, 3).value_diagonal(0, 3, 3);

/** @brief The shape of its reset Jacobian: I, but for δθ's off-diagonal. */
inline constexpr auto kAttitudeResetPattern = SparsityPattern<6, 6>::identity().values_off_diagonal(0, 0, 3);

/** @brief The shape of an accelerometer or magnetometer reading: [a]× on δθ, zero on its diagonal. */
inline constexpr auto kAttitudeVectorPattern = SparsityPattern<3, 6>{}.values_off_diagonal(0, 0, 3);

/**
 * Gyro predict + error covariance for 6-state attitude ESKF, over a dt its caller checked (period_usable).
 * F uses first-order body-rate kinematics: δθ⁺ ≈ (I − [ω]×dt) δθ − dt δb_g
 * (same structure as @ref ins_error_jacobian attitude block).
 */
template<typename T>
constexpr void eskf_attitude_predict(
    ErrorStateKalmanFilter<6, T>& eskf, Quaternion<T>& q_nom, Vec3<T>& b_g_nom, const Vec3<T>& gyro_meas, T dt
) {
    const Vec3<T> omega = gyro_meas - b_g_nom;
    q_nom = q_nom.integrate_body_rates(omega, dt);

    PatternMatrix<kAttitudeTransitionPattern, T> F{};
    F.template set_block<0, 0>(Matrix<3, 3, T>(skew_sym(omega) * (-dt)));
    F.template at<0, 3>() = -dt;
    F.template at<1, 4>() = -dt;
    F.template at<2, 5>() = -dt;
    eskf.predict(F, dt);
}

template<typename T>
constexpr void eskf_attitude_inject(ErrorStateKalmanFilter<6, T>& eskf, Quaternion<T>& q_nom, Vec3<T>& b_g_nom) {
    const auto    dx = eskf.error_state();
    const Vec3<T> dth{dx[0], dx[1], dx[2]};
    q_nom = (q_nom * exp_delta_theta(dth)).normalized();
    b_g_nom = b_g_nom + Vec3<T>{dx[3], dx[4], dx[5]};
    PatternMatrix<kAttitudeResetPattern, T> G_reset{};
    G_reset.template set_block<0, 0>(attitude_reset_jacobian(dth));
    eskf.reset_error_state(G_reset);
}

template<typename T>
[[nodiscard]] constexpr bool eskf_accel_gate_ok(const Vec3<T>& accel, const Vec3<T>& g_nav, T gate) {
    const T g_norm = g_nav.norm();
    const T a_norm = accel.norm();
    if (!(a_norm > T{0}) || !damp::isfinite(a_norm) || !damp::finite_positive(g_norm)) {
        return false;
    }
    if (gate > T{0} && damp::abs(a_norm / g_norm - T{1}) > gate) {
        return false;
    }
    return true;
}

/**
 * @brief One field reading's update and its injection, on one stored q (detail::correct_estimate):
 *        the residual of @p meas against the reference @p ref_nav seen in the body, R(q)ᵀ r_n,
 *        with H = [R(q)ᵀ r_n]×. The accelerometer's reference is −g_n, the magnetometer's m_n.
 */
template<typename T>
constexpr void eskf_apply_field(
    ErrorStateKalmanFilter<6, T>& eskf,
    Quaternion<T>&                q_nom,
    Vec3<T>&                      b_g_nom,
    const Vec3<T>&                meas,
    const Vec3<T>&                ref_nav,
    const Matrix<3, 3, T>&        R
) {
    correct_estimate(q_nom, [&eskf, &b_g_nom, meas, ref_nav, &R](Quaternion<T>& q) {
        const Vec3<T> pred = q.conjugate().rotate(ref_nav);
        ColVec<3, T>  innov{};
        innov[0] = meas[0] - pred[0];
        innov[1] = meas[1] - pred[1];
        innov[2] = meas[2] - pred[2];
        PatternMatrix<kAttitudeVectorPattern, T> H{};
        H.template set_block<0, 0>(skew_sym(pred));
        eskf.update_innovation(innov, H, R);
        if (eskf.last_status() == UpdateStatus::ok) {
            eskf_attitude_inject(eskf, q, b_g_nom);
        }
    });
}

/** @brief Gyro predict + gated specific-force (IMU, NY=3). Used only by ESKFOrientationFilter. */
template<typename T>
constexpr void eskf_tick_imu(
    ErrorStateKalmanFilter<6, T>& eskf,
    Quaternion<T>&                q_nom,
    Vec3<T>&                      b_g_nom,
    const Vec3<T>&                accel_meas,
    const Vec3<T>&                gyro_meas,
    T                             dt,
    const Vec3<T>&                g_nav,
    T                             accel_gate,
    const Matrix<3, 3, T>&        R
) {
    eskf_attitude_predict(eskf, q_nom, b_g_nom, gyro_meas, dt);
    if (!eskf_accel_gate_ok(accel_meas, g_nav, accel_gate)) {
        return;
    }
    eskf_apply_field(eskf, q_nom, b_g_nom, accel_meas, Vec3<T>{-g_nav[0], -g_nav[1], -g_nav[2]}, R);
}

/** @brief Gyro predict + gated accel + independent mag (MARG, NY=6). Used only by ESKFOrientationFilter. */
template<typename T>
constexpr void eskf_tick_marg(
    ErrorStateKalmanFilter<6, T>& eskf,
    Quaternion<T>&                q_nom,
    Vec3<T>&                      b_g_nom,
    const Vec3<T>&                accel_meas,
    const Vec3<T>&                gyro_meas,
    const Vec3<T>&                mag_meas,
    T                             dt,
    const Vec3<T>&                g_nav,
    const Vec3<T>&                m_nav,
    T                             accel_gate,
    const Matrix<6, 6, T>&        R
) {
    eskf_attitude_predict(eskf, q_nom, b_g_nom, gyro_meas, dt);

    if (eskf_accel_gate_ok(accel_meas, g_nav, accel_gate)) {
        eskf_apply_field(eskf, q_nom, b_g_nom, accel_meas, Vec3<T>{-g_nav[0], -g_nav[1], -g_nav[2]}, Matrix<3, 3, T>(R.template block<3, 3>(0, 0)));
    }
    eskf_apply_field(eskf, q_nom, b_g_nom, mag_meas, m_nav, Matrix<3, 3, T>(R.template block<3, 3>(3, 3)));
}

} // namespace detail

/**
 * @brief Turnkey 6-state attitude ESKF: owns q, b_g, and the error filter
 *
 * Nominal state and error ESKF in one object:
 * @f[
 *   x = \bigl\{ q,\; b_g \bigr\},
 *   \qquad
 *   \delta x = \bigl[ \delta\theta;\; \delta b_g \bigr] \in \mathbb{R}^{6}
 * @f]
 * with body→world quaternion @f$ q @f$ and gyro bias @f$ b_g @f$. Each step():
 *
 * 1. Predict — integrate @f$ \omega = \omega_{\mathrm{meas}} - b_g @f$
 *    (right-multiplicative, @c Quaternion::integrate_body_rates); propagate
 *    @f$ P @f$ with
 *    @f$ \delta\theta^+ \approx \bigl(I - [\omega]\times\Delta t\bigr)\delta\theta
 *        - \Delta t\,\delta b_g @f$
 *    (same attitude block as @ref ins_error_jacobian), the design's density integrated over
 *    the step's own Δt.
 * 2. Accel (tilt) — specific-force residual
 *    @f$ a_b \approx -R(q)^{\top} g_n @f$ (INS convention; matches
 *    specific_force_at_rest). Jacobian @f$ H = [a_{\mathrm{pred}}]\times @f$.
 *    Skipped when the magnitude gate
 *    @f$ \bigl|\,\|a\|/\|g_n\| - 1\bigr| > \gamma @f$ fires
 *    (@ref set_accel_gate; default @f$ \gamma = 0 @f$ = always update).
 * 3. Mag (MARG only, NY=6) — body field residual
 *    @f$ m_b \approx R(q)^{\top} m_n @f$, independent of the accel gate so
 *    heading can still correct under motion.
 * 4. Inject — @f$ q \leftarrow q \otimes \exp(\delta\theta) @f$, add
 *    @f$ \delta b_g @f$ into @f$ b_g @f$, reset the error state (Solà).
 *
 * Its surface is the error-state filter's: valid() is false when it was built from a failed
 * design (which does not compile where the filter is constant-evaluated) or default-constructed,
 * with no design to run, as the other orientation filters are; an invalid filter's step changes
 * nothing, and last_status() is refused for it, as for any estimator handed a reading it cannot
 * run on. A gyro or a dt that is not finite, or a negative dt, refuses the whole step the same way: the estimate and
 * its covariance are held, the other readings not used. An accelerometer or magnetometer that is
 * not finite is left out, and last_status() is refused for that step. Otherwise last_status() is
 * what the last reading's update did (a reading the accelerometer gate skips is no update).
 *
 * @tparam T  Scalar (default float on target)
 * @tparam NY 3 = IMU (pitch/roll; yaw free), 6 = MARG (full attitude with mag)
 *
 * @note Compare with MATLAB®-style AHRS / Madgwick IMU vs MARG; measurement model
 *       follows strapdown specific force.
 *
 * @see design::eskf_imu
 * @see design::eskf_marg
 * @see ErrorStateKalmanFilter
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
 *
 * Example (design-is-deploy):
 * @code
 * constexpr auto kDesign = design::eskf_marg({.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3, .mag_std = 3.0});
 * static constinit ESKFOrientationFilter filt{kDesign.as<float>()}; // NY = 6, deduced from the design
 * // In loop: filt.step(accel, gyro, mag, dt); dt the time since the last sample
 * @endcode
 */
template<typename T = float, size_t NY = 6>
    requires(NY == 3 || NY == 6)
class ESKFOrientationFilter {
public:
    static constexpr size_t kNdx = 6;
    static constexpr size_t kNy = NY;

    /** @brief A filter with no design to run: not valid() until it is assigned one, as the other orientation filters. */
    constexpr ESKFOrientationFilter() = default;

    /**
     * @brief Construct from design payload
     *
     * Non-explicit so design-is-deploy copy-init works:
     * @code
     * static constinit ESKFOrientationFilter filt = kDesign.as<float>(); // ESKFOrientationFilter<float, 6>
     * @endcode
     *
     * A failed design does not compile when constant-evaluated, the error naming its status; at
     * run time valid() is false and step changes nothing.
     *
     * @param design  @ref design::ESKFResult from design::eskf_imu or design::eskf_marg
     */
    template<typename U>
    constexpr ESKFOrientationFilter(const design::ESKFResult<kNdx, kNy, U>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : eskf_(design), R_(design.R.template as<T>()), q_nom_(Quaternion<T>::identity()), b_g_nom_{} {}

    /** @brief The same filter in another scalar, its state, gate and last status with it. */
    template<typename U>
    constexpr explicit ESKFOrientationFilter(const ESKFOrientationFilter<U, NY>& other)
        : eskf_(other.eskf_),
          R_(other.R_.template as<T>()),
          q_nom_(other.q_nom_),
          b_g_nom_(other.b_g_nom_.template as<T>()),
          accel_gate_(static_cast<T>(other.accel_gate_)),
          last_status_(other.last_status_) {}

    /** @brief The same filter in scalar U. */
    template<typename U>
    [[nodiscard]] constexpr ESKFOrientationFilter<U, NY> as() const {
        return ESKFOrientationFilter<U, NY>(*this);
    }

    [[nodiscard]] constexpr const Quaternion<T>& orientation() const { return q_nom_; } ///< body→world
    [[nodiscard]] constexpr const Vec3<T>&       gyro_bias() const { return b_g_nom_; } ///< [rad/s]
    /** @brief True when the filter runs: built from a successful design (not default-constructed), with a covariance that is one. */
    [[nodiscard]] constexpr bool valid() const { return eskf_.valid(); }
    /** @brief What the last step did with its readings: taken, or refused (a filter that is not valid(), S not positive definite, a reading that is not finite). */
    [[nodiscard]] constexpr UpdateStatus                 last_status() const { return last_status_; }
    [[nodiscard]] constexpr const Matrix<kNdx, kNdx, T>& covariance() const {
        return eskf_.covariance();
    } ///< error-state P
    /** @brief The process-noise density Q_c on δẋ, which each step integrates over its dt. */
    [[nodiscard]] constexpr const Matrix<kNdx, kNdx, T>& process_noise_density() const {
        return eskf_.process_noise_density();
    }
    [[nodiscard]] constexpr const Matrix<kNy, kNy, T>& measurement_noise() const {
        return R_;
    }
    [[nodiscard]] constexpr T accel_gate() const { return accel_gate_; }

    constexpr void set_orientation(const Quaternion<T>& q) { q_nom_ = q.normalized(); }
    constexpr void set_gyro_bias(const Vec3<T>& b) { b_g_nom_ = b; }

    /**
     * @brief Specific-force magnitude gate fraction
     *
     * Skip the accel (tilt) update when
     * @f$ \bigl|\,\|a_{\mathrm{meas}}\|/\|g_n\| - 1\bigr| > \gamma @f$.
     * Zero (default) disables the gate. Mag updates (NY=6) are never gated by this.
     *
     * @param gate  γ ≥ 0
     * @return false, nothing changed, for a γ that is not finite or is negative
     */
    [[nodiscard]] constexpr bool set_accel_gate(T gate) {
        if (!damp::finite_non_negative(gate)) {
            return false;
        }
        accel_gate_ = gate;
        return true;
    }

    /** @brief Replace the error covariance, as a reset to @p P with the error state kept; the last status is forgotten, and the filter is not valid() on one that is not a covariance. */
    constexpr void set_covariance(const Matrix<kNdx, kNdx, T>& P) {
        eskf_.reset(eskf_.error_state(), P);
        last_status_ = UpdateStatus::ok;
    }
    /**
     * @brief Replace the accel (and mag) measurement covariance
     *
     * The noise of a reading and the gate are model data, not gains, so they keep setters of their own,
     * which refuse what the filter cannot run on as a law's set_gains does.
     * @return false, nothing changed, for an R that is not a covariance: not finite, or a negative
     *         variance
     */
    [[nodiscard]] constexpr bool set_measurement_noise(const Matrix<kNy, kNy, T>& R) {
        if (!detail::runnable_covariance(R)) {
            return false;
        }
        R_ = R;
        return true;
    }

    /**
     * @brief Re-initialize nominal orientation, gyro bias, and error covariance
     *
     * Clears the ESKF error state and forgets the last status. Q_c, R and the accel gate are kept.
     */
    constexpr void reset(const Quaternion<T>& q0, const Vec3<T>& b_g0, const Matrix<kNdx, kNdx, T>& P0) {
        q_nom_ = q0.normalized();
        b_g_nom_ = b_g0;
        eskf_.reset(ColVec<kNdx, T>{}, P0);
        last_status_ = UpdateStatus::ok;
    }

    /**
     * @brief One period — IMU (NY=3): gyro predict + gated specific-force tilt
     *
     * Pitch/roll observable; yaw free. Accel is specific force (body)
     * (at rest ENU: @f$ a \approx (0,0,+g) @f$).
     *
     * @param accel  specific force [m/s²] (body)
     * @param gyro   angular rate [rad/s] (body)
     * @param dt     sample period [s]
     * @param g_nav  gravity in nav frame (default ENU (0,0,-g))
     * @return The orientation estimate q̂ (body→world), orientation()
     */
    constexpr const Quaternion<T>& step(
        const Vec3<T>& accel,
        const Vec3<T>& gyro,
        T              dt,
        const Vec3<T>& g_nav = gravity_nav(NavFrame::ENU, kStandardGravity<T>)
    )
        requires(NY == 3)
    {
        if (!valid() || !detail::gyro_sample_usable(gyro, dt)) {
            last_status_ = UpdateStatus::refused; // no design to run, or nothing to predict with: changes nothing
            return q_nom_;
        }
        detail::eskf_tick_imu(eskf_, q_nom_, b_g_nom_, accel, gyro, dt, g_nav, accel_gate_, R_);
        last_status_ = detail::entries_finite(accel) ? eskf_.last_status() : UpdateStatus::refused; // the gate leaves a bad one out with no update
        return q_nom_;
    }

    /**
     * @brief One period — MARG (NY=6): gyro predict + gated accel + independent mag
     *
     * Accel residual is magnitude-gated (tilt). Magnetometer residual uses
     * @f$ m_b \approx R(q)^{\top} m_n @f$ and is applied even when the accel gate
     * skips, so heading remains observable under dynamics.
     *
     * @param accel  specific force [m/s²] (body)
     * @param gyro   angular rate [rad/s] (body)
     * @param mag    magnetic field in body (same units as @p m_nav)
     * @param dt     sample period [s]
     * @param g_nav  gravity in nav (default ENU (0,0,-g))
     * @param m_nav  magnetic reference in nav (default (0,1,0))
     * @return The orientation estimate q̂ (body→world), orientation()
     */
    constexpr const Quaternion<T>& step(
        const Vec3<T>& accel,
        const Vec3<T>& gyro,
        const Vec3<T>& mag,
        T              dt,
        const Vec3<T>& g_nav = gravity_nav(NavFrame::ENU, kStandardGravity<T>),
        const Vec3<T>& m_nav = Vec3<T>{T{0}, T{1}, T{0}}
    )
        requires(NY == 6)
    {
        if (!valid() || !detail::gyro_sample_usable(gyro, dt)) {
            last_status_ = UpdateStatus::refused; // no design to run, or nothing to predict with: changes nothing
            return q_nom_;
        }
        detail::eskf_tick_marg(eskf_, q_nom_, b_g_nom_, accel, gyro, mag, dt, g_nav, m_nav, accel_gate_, R_);
        last_status_ = detail::entries_finite(accel) ? eskf_.last_status() : UpdateStatus::refused; // the gate leaves a bad one out with no update
        return q_nom_;
    }

private:
    template<typename U, size_t M>
        requires(M == 3 || M == 6)
    friend class ESKFOrientationFilter;

    ErrorStateKalmanFilter<kNdx, T> eskf_{};
    Matrix<kNy, kNy, T>             R_{}; ///< Accel (and mag) measurement covariance

    Quaternion<T> q_nom_{Quaternion<T>::identity()};
    Vec3<T>       b_g_nom_{};
    T             accel_gate_{T{0}};
    UpdateStatus  last_status_{UpdateStatus::ok}; ///< What the last step did: refused when not valid() or for a reading or dt that is not finite or a negative dt, else the error filter's last update
};

template<typename T>
ESKFOrientationFilter(const design::ESKFResult<6, 6, T>&) -> ESKFOrientationFilter<T, 6>;

template<typename T>
ESKFOrientationFilter(const design::ESKFResult<6, 3, T>&) -> ESKFOrientationFilter<T, 3>;

} // namespace damp
