// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file sensor_fusion.hpp
 * @brief Estimates an orientation from an IMU, with or without a magnetometer
 *
 * The filters, from the simplest to the one with a covariance, each built from its design:
 *
 * | Runtime | Design | Tuning |
 * | --- | --- | --- |
 * | `ComplementaryFilter`, an orientation from a gyroscope and an accelerometer (`ComplementaryFilter<T, T>`: one scalar from a reading and its rate) | `design::complementary` | the crossover τ [s] |
 * | `MadgwickFilter`, a gradient-descent filter with one gain | `design::madgwick` | the gyroscope's error [rad/s], or β |
 * | `MahonyFilter`, a complementary filter on rotations with a proportional and an integral gain, the integral a bias estimate | `design::mahony` | Kp [rad/s] and Ki [rad/s²] |
 * | `ESKFOrientationFilter`, an error-state Kalman filter of the orientation and the gyroscope's bias | `design::eskf_imu` (no magnetometer) and `design::eskf_marg` (with one) | the sensors' noise |
 *
 * Each design checks its tuning and says why it failed (`DesignStatus`): a runtime built from a failed
 * one does not compile where it is constant-evaluated, and is not `valid()` at run time. Every step
 * takes its own dt, so no design holds a sample time.
 *
 * Every filter estimates the orientation body to a navigation frame, NED by default: a
 * `design::ReferenceFrame` among the options of `design::complementary`, `madgwick`, or `mahony`
 * picks ENU, and ESKFOrientationFilter takes gravity and the field in its frame. Madgwick and Mahony
 * also run without a magnetometer, `step(accel, gyro, dt)`. `set_orientation(q)` starts a filter at an
 * orientation, such as `align_orientation(accel, mag)` from navigation.hpp.
 *
 * @see "An efficient orientation filter for inertial and inertial/magnetic
 *      sensor arrays" (Madgwick, 2010)
 * @see "Nonlinear Complementary Filters on the Special Orthogonal Group"
 *      (Mahony et al., 2008)
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017)
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/estimate_box.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/innovation_gate.hpp" // IWYU pragma: export
#include "damp/estimation/navigation.hpp"      // IWYU pragma: export
#include "damp/estimation/update_status.hpp"   // IWYU pragma: export
#include "damp/law.hpp"                        // IWYU pragma: export
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"
#include "damp/matrix/pattern_matrix.hpp"

namespace damp {
namespace detail {

/** @brief Which of the Mahony filter's optional members an Off stands in for (Off, maybe). */
enum class MahonySlot : uint8_t {
    mahony_bias, ///< MahonyFilter's estimate of the gyroscope's bias (a design with Ki = 0)
};

/** @brief What a MahonyFilter holds beyond its gains and frame: the runtime holds the bias estimate, a `constexpr` design's Law only at Ki > 0. */
enum class MahonyParts : uint8_t {
    none = 0,      ///< No bias estimate: a design with Ki = 0
    bias = 1U << 0 ///< The estimate of the gyroscope's bias
};

/** @brief MahonyParts is a set of parts. */
template<>
inline constexpr bool is_parts<MahonyParts> = true;

/** @brief Whether Mahony gains run, Kp finite and > 0 and Ki finite and ≥ 0: design::mahony's check, which the runtime and its set_gains share. */
template<typename Gains>
[[nodiscard]] constexpr bool mahony_gains_usable(const Gains& g) {
    return damp::finite_positive(g.Kp) && damp::finite_non_negative(g.Ki);
}

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::mahony_gains_usable;
using ::damp::detail::MahonySlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp {

namespace detail {

/**
 * @brief An attitude filter's orientation @p q at unit norm, as its set_orientation and reset take it: empty
 *        for an entry that is not finite and for a norm of 0, or one past the scalar's range
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<Quaternion<T>> unit_attitude(const Quaternion<T>& q) {
    if (!damp::finite_positive(q.norm_squared())) {
        return damp::nullopt;
    }
    return q.normalized_safe();
}

/** @brief @p held set to @p q at unit norm (unit_attitude): false, @p held unchanged, where it has none. */
template<typename T>
[[nodiscard]] constexpr bool assign_attitude(Quaternion<T>& held, const Quaternion<T>& q) {
    const auto unit = unit_attitude(q);
    if (!unit) {
        return false;
    }
    held = *unit;
    return true;
}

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

/** @brief An orientation filter's gain set: its design's gains @p G and navigation frame, members of the runtime or constants of a `constexpr` design's Law. */
template<typename G, Checked C = Checked::at_run_time>
struct AttitudeGainSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    G        gains{};              ///< The gains
    NavFrame frame{NavFrame::NED}; ///< The navigation frame the orientation is in
};

/** @brief The tilt part of an orientation filter's error, in the body frame: the measured up @p a_norm (a unit specific force, or 0 to leave it out) × the up that @p q predicts in @p frame. */
template<typename T>
[[nodiscard]] constexpr Vec3<T> tilt_error(const Quaternion<T>& q, const Vec3<T>& a_norm, NavFrame frame) {
    return a_norm.cross(q.conjugate().rotate(nav_up<T>(frame)));
}

/**
 * @brief @p q turned the share @p weight of the way to the tilt of @p a_norm, a unit specific force, by the shortest
 *        rotation, whose axis is horizontal: the heading is not read or changed, at any attitude
 */
template<typename T>
[[nodiscard]] constexpr Quaternion<T> toward_tilt(const Quaternion<T>& q, const Vec3<T>& a_norm, NavFrame frame, T weight) {
    const Vec3<T> up = q.conjugate().rotate(nav_up<T>(frame));
    Vec3<T>       axis = a_norm.cross(up);
    const T       angle = damp::atan2(axis.norm(), a_norm.dot(up));
    if (!(axis.norm() > T{0})) { // the same tilt, or upside down, where any horizontal axis is as short
        axis = a_norm.cross((damp::abs(a_norm[0]) < static_cast<T>(0.7)) ? Vec3<T>{T{1}, T{0}, T{0}} : Vec3<T>{T{0}, T{1}, T{0}});
    }
    const auto turn = Quaternion<T>::from_axis_angle(axis, weight * angle);
    return turn ? Quaternion<T>(q * *turn).normalized() : q;
}

/**
 * @brief An orientation filter's error from an accelerometer and a magnetometer (measured × predicted, in the
 *        body frame), for a body-to-@p frame @p q: tilt_error, plus the heading's from @p m_norm, whose
 *        reference is the reading in the navigation frame with its horizontal part turned to north
 *        (north_reference). A zero a_norm or m_norm drops its term.
 */
template<typename T>
[[nodiscard]] constexpr Vec3<T> attitude_field_error(const Quaternion<T>& q, const Vec3<T>& a_norm, const Vec3<T>& m_norm, NavFrame frame) {
    const Vec3<T> m_est = q.conjugate().rotate(north_reference(q.rotate(m_norm), frame));
    return tilt_error(q, a_norm, frame) + m_norm.cross(m_est);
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

/**
 * @struct ReferenceFrame
 * @brief Sets the navigation frame an orientation filter estimates in: NED, the default, or ENU.
 *
 * The frame sets which way is up, so what the accelerometer reads at rest and level, and which axis is
 * magnetic north:
 *
 * | Frame | Up | Magnetic north | Body axes at the identity | The accelerometer at rest and level |
 * | --- | --- | --- | --- | --- |
 * | `NavFrame::NED` (default) | −z | +x | forward, right, down | (0, 0, −g) |
 * | `NavFrame::ENU` | +z | +y | forward, left, up | (0, 0, +g) |
 *
 * Without it a filter is in NED, as INSNavigator and ESKFOrientationFilter are by default, and as
 * MATLAB®'s ahrsfilter and imufilter are. The runtime's `frame()` says which, and a redesign in the other
 * frame is refused, since the estimate it keeps would be in the wrong one.
 *
 * @code
 * constexpr auto kDesign = design::mahony({.Kp = 1.0, .Ki = 0.1}, design::ReferenceFrame{NavFrame::ENU});
 * @endcode
 */
struct ReferenceFrame {
    using option_kind = kind::ReferenceFrame; ///< Design option kind (navigation frame)

    NavFrame frame{NavFrame::NED}; ///< The navigation frame: NavFrame::NED (default) or NavFrame::ENU
};

namespace detail {

/** @brief The options design::complementary takes: what it estimates, and an orientation's frame. */
using complementary_options = option_set<kind::ComplementaryEstimate, kind::ReferenceFrame>;

/** @brief The options design::madgwick takes: the frame. */
using madgwick_options = option_set<kind::ReferenceFrame>;

/** @brief The options design::mahony takes: the frame. */
using mahony_options = option_set<kind::ReferenceFrame>;

/** @brief The navigation frame among @p opts: NED when none names one. */
template<typename... Opts>
[[nodiscard]] constexpr NavFrame reference_frame(const Opts&... opts) {
    return detail::option<kind::ReferenceFrame>(ReferenceFrame{}, opts...).frame;
}

} // namespace detail

/**
 * @struct ComplementaryResult
 * @brief Holds a complementary filter design: its crossover time constant τ, and whether and why it
 *        failed.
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
    NavFrame             frame{NavFrame::NED};                    ///< Navigation frame of an orientation (a ScalarEstimate has none: NED)
    bool                 success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus         status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr ComplementaryResult<U, Estimate> as() const {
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
 * @code
 * // an orientation from a gyroscope and an accelerometer, in NED
 * constexpr auto kTilt = design::complementary({.tau = 0.5}); // [s]: the accelerometer below 2 rad/s
 * static constinit Law<kTilt, float> tilt;                     // a failed design does not compile
 * // each sample: q = tilt.step(accel, gyro, dt); dt the time since the last one
 *
 * // an altitude from a barometer and a climb rate
 * constexpr auto kAltitude = design::complementary({.tau = 2.0}, design::ScalarEstimate{});
 * static constinit Law<kAltitude, float> altitude;
 * // each sample: h = altitude.step(baro_altitude, climb_rate, dt);
 * @endcode
 *
 * @param spec Crossover time constant τ [s].
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return The design, a @ref ComplementaryResult, with τ and the frame.
 *
 * @par Options
 * - `ReferenceFrame`: the frame of an orientation, NED by default. A ScalarEstimate has none, and refuses
 *   one at compile time.
 *
 * @par Errors
 * - `invalid_parameter`: `tau` is not finite and positive.
 *
 * @see "A Comparison of Complementary and Kalman Filtering" (Higgins, 1975), IEEE Trans. Aerospace and Electronic Systems 11(3)
 */
template<typename T = double, typename... Opts>
[[nodiscard]] constexpr auto complementary(const ComplementarySpec<T>& spec, const Opts&... opts) {
    detail::complementary_options::check<Opts...>();
    using Estimate = detail::option_t<kind::ComplementaryEstimate, OrientationEstimate, Opts...>;
    static_assert(
        !damp::is_same_v<Estimate, ScalarEstimate> || detail::option_count<kind::ReferenceFrame, Opts...> == 0,
        "design::complementary: a ScalarEstimate has no navigation frame, so it takes no ReferenceFrame."
    );
    ComplementaryResult<T, Estimate> out{.gains = spec, .frame = detail::reference_frame(opts...)};
    return detail::set_status(out, damp::finite_positive(spec.tau) ? DesignStatus::ok : DesignStatus::invalid_parameter);
}

/**
 * @struct MadgwickSpec
 * @brief Sets a Madgwick filter's gain from its gyroscope's measurement error.
 *
 * The gain is the paper's rule, @f$\beta = \sqrt{3/4}\;\tilde\omega_\beta@f$, with
 * @f$\tilde\omega_\beta@f$ the zero-mean error of the gyroscope on each axis (Madgwick, 2010, §3.6).
 * A larger error trusts the accelerometer and the magnetometer more, and the gyroscope less.
 * To give the gain itself, use MadgwickGains.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct MadgwickSpec {
    T gyro_error{}; ///< Zero-mean measurement error of the gyroscope on each axis [rad/s], finite and > 0
};

/**
 * @struct MadgwickGains
 * @brief Gives the gain β of a Madgwick filter directly.
 *
 * β is the size of the correction toward the accelerometer and the magnetometer, as the magnitude of a
 * quaternion's derivative. The correction turns the estimate at 2β rad/s, whatever the size of the error.
 * A larger β trusts the two sensors more, and the gyroscope less. To set it from the gyroscope's error,
 * use MadgwickSpec.
 *
 * `MadgwickFilter::gains()` and `set_gains()` read it and change it at run time.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct MadgwickGains {
    T beta{}; ///< Gain β, the magnitude of the correction's quaternion derivative [rad/s], finite and > 0

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MadgwickGains<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct MadgwickResult
 * @brief Holds a Madgwick filter design: its gain β, and whether and why it failed.
 *
 * A runtime built from a failed design does not compile when constant-evaluated, and the error names
 * `status`. At run time it is not `valid()`.
 */
template<typename T = double>
struct [[nodiscard]] MadgwickResult {
    MadgwickGains<T> gains{};                                 ///< Gain β
    NavFrame         frame{NavFrame::NED};                    ///< Navigation frame of the orientation
    bool             success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus     status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr MadgwickResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a Madgwick filter from the gain β you choose.
 *
 * Designs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a
 * magnetometer, or from the first two alone. Each step integrates the gyroscope's rates, and turns the
 * estimate toward the directions that the accelerometer and the magnetometer give, at a rate the gain @f$\beta@f$
 * sets. It has one gain and no estimate of the gyroscope's bias. For a bias estimate, see
 * `design::mahony`, and for a covariance too, `design::eskf_marg`. The result runs on MadgwickFilter
 * (`MadgwickFilter filt{res.as<float>()}`), or as `Law<kRes, float>`. Its `step(accel, gyro, mag, dt)`, or
 * `step(accel, gyro, dt)` without a magnetometer, takes its own dt, so the design takes no sample time.
 *
 * This form takes β itself, `design::madgwick({.beta = 0.1})`. The other form sets it from the
 * gyroscope's error.
 *
 * @param gains The gain β, a MadgwickGains.
 * @param opts  Trailing options, in any order, at most one of each kind.
 * @return The design, a @ref MadgwickResult, with the gain β and the frame.
 *
 * @par Options
 * - `ReferenceFrame`: the frame of the orientation, NED by default.
 *
 * @par Errors
 * - `invalid_parameter`: `beta` is not finite and positive.
 *
 * @par Algorithm
 * With @f$a@f$ and @f$m@f$ the directions the accelerometer and the magnetometer read, in the body frame,
 * and @f$R@f$ the rotation of the estimate @f$\hat q@f$, body to navigation frame, the orientation error is
 * @f[
 *   e = a \times R^\top u + m \times R^\top b, \qquad
 *   h = R\,m, \qquad b = \sqrt{h_x^2 + h_y^2}\;n + h_z\,\hat z ,
 * @f]
 * with @f$u@f$ up and @f$n@f$ north in the navigation frame: @f$u = -\hat z@f$ and @f$n = \hat x@f$ in NED,
 * @f$u = \hat z@f$ and @f$n = \hat y@f$ in ENU. The magnetic field's reference @f$b@f$ is the reading itself
 * with its horizontal part turned north, so an error in the field's dip has no effect. Without a
 * magnetometer, the second term is left out. The step integrates
 * @f[
 *   \dot{\hat q} = \tfrac12\,\hat q \otimes \omega + \beta\,\frac{g}{\lVert g \rVert}, \qquad
 *   g = \tfrac12\,\hat q \otimes e ,
 * @f]
 * over dt, with @f$\omega@f$ the gyroscope's rates, then normalizes @f$\hat q@f$. The correction
 * @f$g@f$ is the cross-product error of the Mahony filter, which is the direction of the paper's
 * gradient @f$J^\top f@f$ on the unit sphere. The paper's gradient, over the four components of
 * @f$\hat q@f$, also has a part along @f$\hat q@f$ that only changes its norm, and its normalization
 * counts that part. Damp leaves it out, so the correction turns @f$\hat q@f$ at exactly 2β rad/s, where
 * the paper's turns it slower while the error is large: the paper's reference code gives slightly
 * different numbers.
 *
 * @see "An efficient orientation filter for inertial and inertial/magnetic sensor arrays"
 *      (Madgwick, 2010)
 */
template<typename T = double, typename... Opts>
constexpr MadgwickResult<T> madgwick(const MadgwickGains<T>& gains, const Opts&... opts) {
    detail::madgwick_options::check<Opts...>();
    MadgwickResult<T> out{.gains = gains, .frame = detail::reference_frame(opts...)};
    return detail::set_status(out, damp::finite_positive(gains.beta) ? DesignStatus::ok : DesignStatus::invalid_parameter);
}

/**
 * @brief Designs a Madgwick filter from its gyroscope's measurement error.
 *
 * The gain is the paper's rule, @f$\beta = \sqrt{3/4}\;\tilde\omega_\beta@f$, with
 * @f$\tilde\omega_\beta@f$ the gyroscope's error (Madgwick, 2010, §3.6).
 *
 * @code
 * constexpr auto kDesign = design::madgwick({.gyro_error = 0.05});
 * static constinit MadgwickFilter filt{kDesign.as<float>()}; // a failed design does not compile
 * // each sample: q = filt.step(accel, gyro, mag, dt); dt the time since the last one
 * @endcode
 *
 * @param spec The gyroscope's error, a MadgwickSpec.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return The design, a @ref MadgwickResult, with the gain β and the frame.
 *
 * @par Errors
 * - `invalid_parameter`: `gyro_error` is not finite and positive.
 */
template<typename T = double, typename... Opts>
constexpr MadgwickResult<T> madgwick(const MadgwickSpec<T>& spec, const Opts&... opts) {
    return madgwick(MadgwickGains<T>{.beta = damp::sqrt(static_cast<T>(0.75)) * spec.gyro_error}, opts...);
}

/**
 * @struct MahonyGains
 * @brief Sets the proportional and integral gains of a Mahony filter, which act on the orientation error.
 *
 * Kp sets the filter's crossover. Below it the accelerometer and the magnetometer set the orientation, and
 * above it the gyroscope does. In tilt, with the accelerometer alone, the crossover is Kp, and with Ki = 0
 * the filter is ComplementaryFilter's blend with τ = 1/Kp. The magnetometer adds to that correction, up to a
 * crossover of 2·Kp. In heading the crossover is @f$K_p \cos^2\delta@f$, with @f$\delta@f$ the dip of the
 * magnetic field: 0.25·Kp at a dip of 60°.
 *
 * Ki integrates the error into an estimate of the gyroscope's bias. Where the crossover is Kp, the
 * linearized error has the characteristic polynomial @f$s^2 + K_p s + K_i@f$, so Ki = Kp²/4 is critically
 * damped.
 *
 * `MahonyFilter::gains()` and `set_gains()` read the gains and change them at run time.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct MahonyGains {
    T Kp{}; ///< Proportional gain [rad/s], finite and > 0
    T Ki{}; ///< Integral gain [rad/s²], finite and ≥ 0 (0, the default, estimates no gyroscope bias)

    /** @brief The same gains in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr MahonyGains<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct MahonyResult
 * @brief Holds a Mahony filter design: its gains Kp and Ki, and whether and why it failed.
 *
 * A runtime built from a failed design does not compile when constant-evaluated, and the error names
 * `status`. At run time it is not `valid()`.
 */
template<typename T = double>
struct [[nodiscard]] MahonyResult {
    MahonyGains<T> gains{};                                 ///< Gains Kp and Ki
    NavFrame       frame{NavFrame::NED};                    ///< Navigation frame of the orientation
    bool           success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus   status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr MahonyResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a Mahony filter from its proportional and integral gains.
 *
 * Designs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a
 * gyroscope, an accelerometer, and a magnetometer, or from the first two alone. It is the complementary
 * filter on rotations: a proportional-integral correction turns the gyroscope's rates toward the
 * directions that the accelerometer and the magnetometer give. The result runs on MahonyFilter
 * (`MahonyFilter filt{res.as<float>()}`), or as `Law<kRes, float>`. Its `step(accel, gyro, mag, dt)`, or
 * `step(accel, gyro, dt)` without a magnetometer, takes its own dt, so the design takes no sample time.
 * For a covariance, see `design::eskf_marg`.
 *
 * On a `constexpr` design with Ki = 0, the `Law<kRes, T>` holds no bias estimate, and its `::Tunable`
 * refuses a Ki other than 0.
 *
 * @code
 * constexpr auto kDesign = design::mahony({.Kp = 1.0, .Ki = 0.1});
 * static constinit MahonyFilter filt{kDesign.as<float>()}; // a failed design does not compile
 * // each sample: q = filt.step(accel, gyro, mag, dt); dt the time since the last one
 * @endcode
 *
 * @param gains The gains Kp and Ki, a MahonyGains.
 * @param opts  Trailing options, in any order, at most one of each kind.
 * @return The design, a @ref MahonyResult, with the gains and the frame.
 *
 * @par Options
 * - `ReferenceFrame`: the frame of the orientation, NED by default.
 *
 * @par Errors
 * - `invalid_parameter`: `Kp` is not finite and positive, or `Ki` is negative or not finite.
 *
 * @par Algorithm
 * With @f$a@f$ and @f$m@f$ the directions the accelerometer and the magnetometer read, in the body frame,
 * and @f$R@f$ the rotation of the estimate @f$\hat q@f$, body to navigation frame, the orientation error is
 * @f[
 *   e = a \times R^\top u + m \times R^\top b, \qquad
 *   h = R\,m, \qquad b = \sqrt{h_x^2 + h_y^2}\;n + h_z\,\hat z ,
 * @f]
 * with @f$u@f$ up and @f$n@f$ north in the navigation frame: @f$u = -\hat z@f$ and @f$n = \hat x@f$ in NED,
 * @f$u = \hat z@f$ and @f$n = \hat y@f$ in ENU. The magnetic field's reference @f$b@f$ is the reading itself
 * with its horizontal part turned north. Without a magnetometer, the second term is left out. The step
 * integrates the bias estimate @f$\hat b@f$ and the corrected rates over dt:
 * @f[
 *   \dot{\hat b} = -K_i\,e, \qquad
 *   \dot{\hat q} = \tfrac12\,\hat q \otimes \bigl(\omega - \hat b + K_p\,e\bigr),
 * @f]
 * with @f$\omega@f$ the gyroscope's rates.
 *
 * @see "Nonlinear Complementary Filters on the Special Orthogonal Group" (Mahony, Hamel &
 *      Pflimlin, 2008), IEEE TAC 53(5)
 */
template<typename T = double, typename... Opts>
constexpr MahonyResult<T> mahony(const MahonyGains<T>& gains, const Opts&... opts) {
    detail::mahony_options::check<Opts...>();
    MahonyResult<T> out{.gains = gains, .frame = detail::reference_frame(opts...)};
    const bool      in_domain = detail::mahony_gains_usable(gains);
    return detail::set_status(out, in_domain ? DesignStatus::ok : DesignStatus::invalid_parameter);
}

} // namespace design

/**
 * @brief Fuses a rate that drifts with an absolute reading that is noisy, to estimate an orientation or
 *        one scalar.
 *
 * Each step propagates the estimate with the rate over dt, then blends it toward the reading:
 * @f[
 *   x \leftarrow \alpha\,(x \oplus \dot x\,dt) + (1 - \alpha)\,x_{\text{reading}}, \qquad
 *   \alpha = \frac{\tau}{\tau + dt} .
 * @f]
 * The rate is high-passed and the reading low-passed at the same crossover @f$1/\tau@f$, at any sample
 * rate. A larger τ trusts the rate longer. `design::complementary` sets τ, and its options pick what the
 * filter estimates:
 *
 * - `ComplementaryFilter<T>`, the default, estimates an orientation from a gyroscope and an accelerometer.
 *   Its tick is `step(accel, gyro, dt)`, and `orientation()` is the estimate.
 * - `ComplementaryFilter<T, T>`, from a design with a ScalarEstimate, estimates one scalar from a reading
 *   and its rate: a tilt angle from an inclinometer and one gyroscope axis, or an altitude from a
 *   barometer and a vertical speed. Its tick is `step(measurement, rate, dt)`, and `value()` is the
 *   estimate.
 *
 * @code
 * // an orientation
 * constexpr auto kAttitude = design::complementary({.tau = 0.5});
 * static constinit ComplementaryFilter attitude{kAttitude.as<float>()}; // ComplementaryFilter<float>
 * // each sample:
 * const Quaternion<float>& q = attitude.step(accel, gyro, dt);
 *
 * // one scalar
 * constexpr auto kTilt = design::complementary({.tau = 0.5}, design::ScalarEstimate{});
 * static constinit ComplementaryFilter tilt{kTilt.as<float>()}; // ComplementaryFilter<float, float>
 * // each sample:
 * const float angle = tilt.step(inclinometer, gyro_rate, dt);
 * @endcode
 *
 * The orientation is body to navigation frame: `q.rotate(v_body)` is in the frame of the design's
 * ReferenceFrame, NED by default. `accel` is the specific force in the body frame, which is the
 * accelerometer's output: (0, 0, −g) at rest and level in NED, (0, 0, +g) in ENU. The accelerometer does not
 * observe yaw, so the gyroscope alone carries it.
 *
 * The first usable reading sets the estimate outright, so it does not ramp from 0 or from the identity.
 * `reset()` waits for the next one, and `set_orientation(q)` sets the estimate, its yaw included, from
 * which the next reading blends. A reading that cannot be used (not finite, or an accelerometer that
 * reads 0) skips the blend, and the rate alone carries the estimate. A rate or a dt that is not finite, or
 * a negative dt, refuses the whole step, and the estimate is held. `last_status()` is refused in each of
 * these cases.
 *
 * A failed design does not compile when constant-evaluated, and the error names its status. At run time
 * `valid()` is false and a step changes nothing.
 *
 * For a gyroscope bias estimate use @ref MahonyFilter, and for a covariance, @ref ESKFOrientationFilter.
 *
 * @note Compare with MATLAB®'s complementaryFilter, which also takes a magnetometer. For one, a
 *       MahonyFilter with Ki = 0 is the same blend on rotations, with τ = 1/Kp.
 *
 * @see "A Comparison of Complementary and Kalman Filtering" (Higgins, 1975), IEEE Trans. Aerospace and Electronic Systems 11(3)
 * @see "Nonlinear Complementary Filters on the Special Orthogonal Group" (Mahony et al., 2008)
 *
 * @tparam T        Scalar type (default: float).
 * @tparam Estimate What the filter estimates: `Quaternion<T>` (the default) or `T`.
 * @tparam Gains    Where the gains are stored: `void` (the default) for members that `set_gains` changes.
 *                  `Law<kRes, T>` names the type that holds them as constants.
 */
template<typename T = float, typename Estimate = Quaternion<T>, typename Gains = void>
class ComplementaryFilter;

/**
 * @brief Fuses a gyroscope's rates with an accelerometer's tilt to estimate an orientation.
 *
 * Each step integrates the gyroscope's rates, then turns the estimate the share dt/(τ + dt) of the way to
 * the accelerometer's tilt, which is 1 − α, as ComplementaryFilter<T, T> blends. The turn is the shortest
 * one, about a horizontal axis, so the heading is the gyroscope's alone at every attitude, a vertical pitch
 * included. The first reading is taken whole, at the yaw the estimate has.
 *
 * Conventions, shared by @ref MadgwickFilter and `MahonyFilter`: `orientation()` is body to navigation
 * frame (`q.rotate(v_body)` is in the navigation frame, NED unless the design's ReferenceFrame says ENU),
 * the same as @ref ESKFOrientationFilter and @ref INSState. `accel` is the specific force in the body
 * frame, the accelerometer's output, as for @ref ESKFOrientationFilter and `IMUSample`: (0, 0, −g) at
 * rest and level in NED, (0, 0, +g) in ENU.
 *
 * @tparam T Scalar type (default: float)
 */
template<typename T, typename Gains>
class ComplementaryFilter<T, Quaternion<T>, Gains> {
    /** @brief The gains' storage. */
    using Store = detail::gain_store_t<Gains, detail::AttitudeGainSet<design::ComplementarySpec<T>>>;

    static constexpr bool kHeld = !Store::constant; ///< The gains are members: set_gains changes them

    [[no_unique_address]] Store k_{};                           ///< The gains: members, or no storage on a `constexpr` design's Law<kRes, T>
    Quaternion<T>               q_{Quaternion<T>::identity()};  ///< The orientation q̂, body to navigation frame
    bool                        seeded_{false};                 ///< A reading has set the tilt since construction or reset: the first one is taken whole
    UpdateStatus                last_status_{UpdateStatus::ok}; ///< What the last step did

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

public:
    /** @brief Constructs a filter with no design, which is not `valid()` until it is assigned one. */
    constexpr ComplementaryFilter() = default;

    /** @brief Constructs the filter from its design, in any scalar, at the identity. */
    template<typename U>
    constexpr ComplementaryFilter(const design::ComplementaryResult<U, design::OrientationEstimate>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(result.success, result.status, damp::finite_positive(static_cast<T>(result.gains.tau)))) {
        if constexpr (kHeld) {
            k_.set.gains = damp::as<T>(result.gains);
            k_.set.frame = result.frame;
        }
    }

    /**
     * @brief Integrates the gyroscope's rates over `dt`, then blends the estimate toward the accelerometer's tilt.
     *
     * An accelerometer reading that is 0 or not finite skips the blend. A gyroscope reading or a `dt` that is
     * not finite, a negative `dt`, or a filter that is not valid() refuses the whole step, and changes
     * nothing.
     *
     * @param accel Specific force in the body frame, in any unit: only its direction is used.
     * @param gyro  Angular rate in the body frame [rad/s].
     * @param dt    Time since the previous sample [s].
     * @return The orientation estimate, body to navigation frame, as `orientation()` gives it.
     */
    constexpr const Quaternion<T>& step(const Vec3<T>& accel, const Vec3<T>& gyro, T dt) {
        if (!valid() || !detail::gyro_sample_usable(gyro, dt)) {
            last_status_ = UpdateStatus::refused;
            return q_;
        }
        q_ = q_.integrate_body_rates(gyro, dt);

        const T a_mag = accel.norm();
        if (!damp::finite_positive(a_mag)) {
            last_status_ = UpdateStatus::refused;
            return q_;
        }

        last_status_ = UpdateStatus::ok;
        const Vec3<T> a_norm = accel / a_mag;
        if (!seeded_) {
            seeded_ = true;
            // Specific force in body for body→nav ZYX attitude (ψ, θ, φ) reads up, so the frame's +z in the
            // body is z_b = ±a/|a| (+ in ENU, − in NED): Rᵀ·[0,0,1] = [−sinθ, sinφ·cosθ, cosφ·cosθ]. Invert
            // for roll/pitch; the pitch denominator is the horizontal (y,z) magnitude.
            const Vec3<T> z_b = a_norm * detail::nav_up<T>(k_->frame)[2];
            const T       roll = damp::atan2(z_b[1], z_b[2]);
            const T       pitch = damp::atan2(-z_b[0], detail::plain_hypot(z_b[1], z_b[2]));
            const T       yaw = Euler<T, EulerOrder::ZYX>::from_quaternion(q_).yaw();
            q_ = Quaternion<T>::from_euler(Euler<T, EulerOrder::ZYX>(yaw, pitch, roll)).normalized();
            return q_;
        }
        const T    weight = T{1} - detail::complementary_alpha(k_->gains.tau, dt); // 1 − α; τ = dt = 0: follow the accelerometer
        const auto frame = k_->frame;
        detail::correct_estimate(q_, [&a_norm, frame, weight](Quaternion<T>& qhat) { qhat = detail::toward_tilt(qhat, a_norm, frame, weight); });
        return q_;
    }

    /** @brief Returns the orientation estimate, body to navigation frame. */
    [[nodiscard]] constexpr const Quaternion<T>& orientation() const { return q_; }

    /** @brief Returns the navigation frame of the estimate, the design's ReferenceFrame: NED by default. */
    [[nodiscard]] constexpr NavFrame frame() const { return k_->frame; }

    /**
     * @brief Overwrites the orientation estimate with `q`, body to navigation frame, normalized.
     *
     * The next usable accelerometer reading blends toward its tilt from there, as from any estimate, and the
     * yaw stays the one given until the gyroscope moves it.
     *
     * @return True when it is in force. False, with nothing changed, for a q with an entry that is not finite or
     *         of norm 0.
     */
    [[nodiscard]] constexpr bool set_orientation(const Quaternion<T>& q) {
        const auto unit = detail::unit_attitude(q);
        if (!unit) {
            return false;
        }
        q_ = *unit;
        seeded_ = true;
        return true;
    }

    /** @brief Returns the crossover time constant τ in force. */
    [[nodiscard]] constexpr design::ComplementarySpec<T> gains() const { return k_->gains; }

    /**
     * @brief Changes the crossover time constant τ, with the estimate kept.
     *
     * @param g The new τ, a ComplementarySpec.
     * @return True when it is in force. False, with nothing changed, on a filter that is not valid() or for a τ
     *         that `design::complementary` would refuse.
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
     * @brief Installs another design, in any scalar, with the estimate kept.
     *
     * On a filter that is not valid() it starts the filter, as the constructor does.
     *
     * @param result The design.
     * @return True when it is in force. False, with nothing changed, for a failed design, a τ that this scalar
     *         cannot hold, or, on a running filter, a design in another frame.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::ComplementaryResult<U, design::OrientationEstimate>& result) {
        return detail::install_redesign(*this, damp::as<T>(result));
    }

    /** @brief Returns true when the filter was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Returns what the last step did with its readings.
     *
     * @return `ok` when the accelerometer's tilt was blended in. `refused` when the accelerometer's reading was 0 or
     *         not finite, so the gyroscope alone moved the estimate, or when the whole step was refused.
     */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Returns the estimate to the identity; the next usable accelerometer reading sets the tilt. */
    constexpr void reset() {
        q_ = Quaternion<T>::identity();
        seeded_ = false;
        last_status_ = UpdateStatus::ok;
    }
};

/**
 * @brief Fuses an absolute reading with its rate to estimate one scalar.
 *
 * The filter integrates the rate, which is smooth and accumulates error, and corrects it with the
 * measurement, which is noisy and does not drift:
 *
 *   y ← α·(y + rate·dt) + (1 − α)·measurement,   α = τ / (τ + dt).
 *
 * An example is a tilt from a gyroscope (`rate`) and an accelerometer (`measurement`), or an altitude from
 * a vertical speed and a barometer. For a full orientation use ComplementaryFilter<T> or @ref MahonyFilter.
 *
 * @tparam T Scalar type (default: float)
 */
template<typename T, typename Gains>
class ComplementaryFilter<T, T, Gains> {
    /** @brief The gains' storage. */
    using Store = detail::gain_store_t<Gains, detail::PlainGainSet<design::ComplementarySpec<T>>>;

    static constexpr bool kHeld = !Store::constant; ///< The gains are members: set_gains changes them

public:
    /** @brief Constructs a filter with no design, which is not `valid()` until it is assigned one. */
    constexpr ComplementaryFilter() = default;

    /** @brief Constructs the filter from its design, in any scalar, at 0. */
    template<typename U>
    constexpr ComplementaryFilter(const design::ComplementaryResult<U, design::ScalarEstimate>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(result.success, result.status, damp::finite_positive(static_cast<T>(result.gains.tau)))) {
        if constexpr (kHeld) {
            k_.set.gains = damp::as<T>(result.gains);
        }
    }

    /**
     * @brief Integrates the rate over `dt`, then blends the estimate toward the measurement.
     *
     * The first finite measurement sets the estimate, which stays at 0 until then. After it, a measurement that
     * is not finite skips the blend. A rate or a `dt` that is not finite, a negative `dt`, or a filter that is
     * not valid() refuses the whole step, and changes nothing.
     *
     * @param measurement Absolute reading.
     * @param rate        Its rate of change [units/s].
     * @param dt          Time since the previous sample [s].
     * @return The estimate, as `value()` gives it.
     */
    constexpr T step(T measurement, T rate, T dt) {
        const bool runs = valid() && damp::isfinite(rate) && detail::period_usable(dt);
        const bool usable = runs && damp::isfinite(measurement);
        last_status_ = usable ? UpdateStatus::ok : UpdateStatus::refused;
        if (!runs) {
            return y_;
        }
        if (!seeded_) {
            if (usable) {
                y_ = measurement;
                seeded_ = true;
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

    /** @brief Returns the estimate, in the measurement's units. */
    [[nodiscard]] constexpr T value() const { return y_; }

    /** @brief Returns the crossover time constant τ in force. */
    [[nodiscard]] constexpr design::ComplementarySpec<T> gains() const { return k_->gains; }

    /**
     * @brief Changes the crossover time constant τ, with the estimate kept.
     *
     * @param g The new τ, a ComplementarySpec.
     * @return True when it is in force. False, with nothing changed, on a filter that is not valid() or for a τ
     *         that `design::complementary` would refuse.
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
     * @brief Installs another design, in any scalar, with the estimate kept.
     *
     * On a filter that is not valid() it starts the filter, as the constructor does.
     *
     * @param result The design.
     * @return True when it is in force. False, with nothing changed, for a failed design or a τ that this scalar
     *         cannot hold.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::ComplementaryResult<U, design::ScalarEstimate>& result) {
        return detail::install_redesign(*this, damp::as<T>(result));
    }

    /** @brief Returns true when the filter was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Returns what the last step did with its measurement.
     *
     * @return `ok` when the measurement was blended in. `refused` when it was not finite, so the rate alone moved
     *         the estimate, or when the whole step was refused.
     */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Returns the estimate to 0; the next finite measurement sets it. */
    constexpr void reset() {
        y_ = T{0};
        seeded_ = false;
        last_status_ = UpdateStatus::ok;
    }

private:
    [[no_unique_address]] Store k_{};                           ///< The gains: members, or no storage on a `constexpr` design's Law<kRes, T>
    T                           y_{T{0}};                       ///< The estimate
    bool                        seeded_{false};                 ///< A reading has set the estimate since construction or reset: the first one is taken whole
    UpdateStatus                last_status_{UpdateStatus::ok}; ///< What the last step did

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};
};

/** @brief Deduce the orientation filter from its design, keeping the result's scalar. */
template<typename T>
ComplementaryFilter(const design::ComplementaryResult<T>&) -> ComplementaryFilter<T>;

/** @brief Deduce the scalar filter from a design with a ScalarEstimate. */
template<typename T>
ComplementaryFilter(const design::ComplementaryResult<T, design::ScalarEstimate>&) -> ComplementaryFilter<T, T>;

namespace detail {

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
constexpr UpdateStatus field_readings_status(const FieldDirection<T>& a, const FieldDirection<T>& m) {
    return (a.usable && m.usable) ? UpdateStatus::ok : UpdateStatus::refused;
}

} // namespace detail

/**
 * @brief Runs a Madgwick filter, which estimates an orientation from a gyroscope, an accelerometer, and a
 *        magnetometer, or the first two alone, by gradient descent.
 *
 * Call `step` at every IMU sample, with the time since the previous one:
 *
 * @code
 * constexpr auto kDesign = design::madgwick({.gyro_error = 0.05});
 * static constinit MadgwickFilter filt{kDesign.as<float>()};
 * // at start-up, at rest: start from the readings rather than the identity
 * const auto q0 = align_orientation(accel, mag);
 * const bool started = q0 && filt.set_orientation(*q0); // nothing for a reading of 0 or at a magnetic pole
 * // each sample:
 * const Quaternion<float>& q = filt.step(accel, gyro, mag, dt); // or step(accel, gyro, dt) without a magnetometer
 * @endcode
 *
 * The orientation is body to navigation frame: `q.rotate(v_body)` is in the frame of the design's
 * ReferenceFrame, NED by default (x toward magnetic north, z down) or ENU (y toward magnetic north, z up).
 * `accel` is the specific force in the body frame, the accelerometer's output: (0, 0, −g) at rest and level
 * in NED, (0, 0, +g) in ENU. The filter starts at the identity, and turns toward the readings at no more
 * than 2β rad/s: with the design above, β = 0.043, a start 90° off takes some 18 s. `set_orientation`
 * with `align_orientation`'s result starts it at the readings instead. Without a magnetometer,
 * `step(accel, gyro, dt)` corrects the tilt alone, and the gyroscope alone carries the heading.
 *
 * An accelerometer or a magnetometer reading that is 0 or not finite is left out of the correction, and
 * the other one still corrects. A gyroscope reading or a dt that is not finite, or a negative dt, refuses
 * the whole step, and the estimate is held. `last_status()` is refused in each of these cases.
 *
 * A failed design does not compile when constant-evaluated, and the error names its status. At run time
 * `valid()` is false and a step changes nothing.
 *
 * @note Compare with MATLAB®'s ahrsfilter and imufilter, which are Kalman filters: see ESKFOrientationFilter.
 *
 * @see "An efficient orientation filter for inertial and inertial/magnetic
 *      sensor arrays" (Madgwick, 2010)
 *
 * @tparam T     Scalar type (default: float).
 * @tparam Gains Where the gain is stored: `void` (the default) for a member that `set_gains` changes.
 *               `Law<kRes, T>` names the type that holds it as a constant.
 */
template<typename T = float, typename Gains = void>
class MadgwickFilter {
    /** @brief The gains' storage. */
    using Store = detail::gain_store_t<Gains, detail::AttitudeGainSet<design::MadgwickGains<T>>>;

    static constexpr bool kHeld = !Store::constant; ///< The gains are members: set_gains changes them

    [[no_unique_address]] Store k_{};                           ///< The gains: members, or no storage on a `constexpr` design's Law<kRes, T>
    Quaternion<T>               q_{Quaternion<T>::identity()};  ///< The orientation q̂, body to navigation frame
    UpdateStatus                last_status_{UpdateStatus::ok}; ///< What the last step did

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

    /** @brief Integrates the gyroscope's rates and the normalized gradient of the error @p error(q̂) over @p dt, on one stored q̂. */
    template<typename Error>
    constexpr void correct(const Vec3<T>& gyro, T dt, const Error& error) {
        detail::correct_estimate(q_, [this, &error, gyro, dt](Quaternion<T>& qhat) {
            const Vec3<T> e = error(qhat);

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
    }

public:
    /** @brief Constructs a filter with no design, which is not `valid()` until it is assigned one. */
    constexpr MadgwickFilter() = default;

    /** @brief Constructs the filter from its design, in any scalar, at the identity. */
    template<typename U>
    constexpr MadgwickFilter(const design::MadgwickResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(result.success, result.status, damp::finite_positive(static_cast<T>(result.gains.beta)))) {
        if constexpr (kHeld) {
            k_.set.gains = damp::as<T>(result.gains);
            k_.set.frame = result.frame;
        }
    }

    /**
     * @brief Integrates the gyroscope's rates over `dt`, with a correction toward the accelerometer's and the magnetometer's directions.
     *
     * @param accel Specific force in the body frame, in any unit: only its direction is used.
     * @param gyro  Angular rate in the body frame [rad/s].
     * @param mag   Magnetic field in the body frame, in any unit: only its direction is used.
     * @param dt    Time since the previous sample [s].
     * @return The orientation estimate, body to navigation frame, as `orientation()` gives it.
     */
    constexpr const Quaternion<T>& step(const Vec3<T>& accel, const Vec3<T>& gyro, const Vec3<T>& mag, T dt) {
        if (!valid() || !detail::gyro_sample_usable(gyro, dt)) {
            last_status_ = UpdateStatus::refused;
            return q_;
        }
        const auto     a_dir = detail::usable_direction(accel);
        const auto     m_dir = detail::usable_direction(mag);
        const Vec3<T>  a_norm = a_dir.dir;
        const Vec3<T>  m_norm = m_dir.dir;
        const NavFrame f = frame();
        last_status_ = detail::field_readings_status(a_dir, m_dir);
        correct(gyro, dt, [a_norm, m_norm, f](const Quaternion<T>& qhat) { return detail::attitude_field_error(qhat, a_norm, m_norm, f); });
        return q_;
    }

    /**
     * @brief Integrates the gyroscope's rates over `dt`, with a correction toward the accelerometer's direction, for an IMU without a magnetometer.
     *
     * The accelerometer corrects roll and pitch, and the gyroscope alone carries the heading.
     *
     * @param accel Specific force in the body frame, in any unit: only its direction is used.
     * @param gyro  Angular rate in the body frame [rad/s].
     * @param dt    Time since the previous sample [s].
     * @return The orientation estimate, body to navigation frame, as `orientation()` gives it.
     */
    constexpr const Quaternion<T>& step(const Vec3<T>& accel, const Vec3<T>& gyro, T dt) {
        if (!valid() || !detail::gyro_sample_usable(gyro, dt)) {
            last_status_ = UpdateStatus::refused;
            return q_;
        }
        const auto     a_dir = detail::usable_direction(accel);
        const Vec3<T>  a_norm = a_dir.dir;
        const NavFrame f = frame();
        last_status_ = a_dir.usable ? UpdateStatus::ok : UpdateStatus::refused;
        correct(gyro, dt, [a_norm, f](const Quaternion<T>& qhat) { return detail::tilt_error(qhat, a_norm, f); });
        return q_;
    }

    /** @brief Returns the orientation estimate, body to navigation frame. */
    [[nodiscard]] constexpr const Quaternion<T>& orientation() const { return q_; }

    /** @brief Returns the navigation frame of the estimate, the design's ReferenceFrame: NED by default. */
    [[nodiscard]] constexpr NavFrame frame() const { return k_->frame; }

    /**
     * @brief Overwrites the orientation estimate with `q`, body to navigation frame, normalized: the next step
     *        corrects from there.
     *
     * @return True when it is in force. False, with nothing changed, for a q with an entry that is not finite or
     *         of norm 0.
     */
    [[nodiscard]] constexpr bool set_orientation(const Quaternion<T>& q) { return detail::assign_attitude(q_, q); }

    /** @brief Returns the gain β in force. */
    [[nodiscard]] constexpr design::MadgwickGains<T> gains() const { return k_->gains; }

    /**
     * @brief Changes the gain β, with the estimate kept.
     *
     * @param g The new β, a MadgwickGains.
     * @return True when it is in force. False, with nothing changed, on a filter that is not valid() or for a β
     *         that `design::madgwick` would refuse.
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
     * @brief Installs another design, in any scalar, with the estimate kept.
     *
     * On a filter that is not valid() it starts the filter, as the constructor does.
     *
     * @param result The design.
     * @return True when it is in force. False, with nothing changed, for a failed design, a β that this scalar
     *         cannot hold, or, on a running filter, a design in another frame.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::MadgwickResult<U>& result) {
        return detail::install_redesign(*this, damp::as<T>(result));
    }

    /** @brief Returns true when the filter was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Returns what the last step did with its readings.
     *
     * @return `ok` when every reading the step took corrected the estimate. `refused` when one of them was 0 or
     *         not finite and was left out, or when the whole step was refused.
     */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Restarts the filter at the identity, with the gain kept. */
    constexpr void reset() {
        q_ = Quaternion<T>::identity();
        last_status_ = UpdateStatus::ok;
    }

    /**
     * @brief Restarts the filter at an orientation, with the gain kept.
     *
     * @param q0 Orientation, body to navigation frame, normalized here.
     * @return True when the filter restarted. False, with nothing changed, for a q0 with an entry that is not
     *         finite or of norm 0.
     */
    [[nodiscard]] constexpr bool reset(const Quaternion<T>& q0) {
        if (!detail::assign_attitude(q_, q0)) {
            return false;
        }
        last_status_ = UpdateStatus::ok;
        return true;
    }
};

/** @brief Deduce the filter from its design, keeping the result's scalar. */
template<typename T>
MadgwickFilter(const design::MadgwickResult<T>&) -> MadgwickFilter<T>;

namespace detail {

/** @brief A MahonyFilter's gains and frame: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>, whose structure leaves the bias estimate out at Ki = 0. */
template<typename T, MahonyParts Parts = MahonyParts::bias, Checked C = Checked::at_run_time>
struct MahonyGainSet {
    static constexpr Checked checked = C;                              ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true
    static constexpr bool    integral = has(Parts, MahonyParts::bias); ///< The estimate of the gyroscope's bias is held

    design::MahonyGains<T> gains{};              ///< Kp and Ki
    NavFrame               frame{NavFrame::NED}; ///< The navigation frame the orientation is in
};

} // namespace detail

/**
 * @brief Runs a Mahony filter, which estimates an orientation and corrects the gyroscope's bias from a
 *        gyroscope, an accelerometer, and a magnetometer, or the first two alone.
 *
 * Call `step` at every IMU sample, with the time since the previous one:
 *
 * @code
 * constexpr auto kDesign = design::mahony({.Kp = 1.0, .Ki = 0.1});
 * static constinit MahonyFilter filt{kDesign.as<float>()};
 * // at start-up, at rest: start from the readings rather than the identity
 * const auto q0 = align_orientation(accel, mag);
 * const bool started = q0 && filt.set_orientation(*q0); // nothing for a reading of 0 or at a magnetic pole
 * // each sample:
 * const Quaternion<float>& q = filt.step(accel, gyro, mag, dt); // or step(accel, gyro, dt) without a magnetometer
 * const Vec3<float>        b = filt.gyro_bias();                // [rad/s]
 * @endcode
 *
 * The orientation is body to navigation frame: `q.rotate(v_body)` is in the frame of the design's
 * ReferenceFrame, NED by default (x toward magnetic north, z down) or ENU (y toward magnetic north, z up).
 * `accel` is the specific force in the body frame, the accelerometer's output: (0, 0, −g) at rest and level
 * in NED, (0, 0, +g) in ENU. The filter starts at the identity, with no bias. Without a magnetometer,
 * `step(accel, gyro, dt)` corrects the tilt alone: the heading and the bias about the vertical drift.
 *
 * `gyro_bias()` is the estimate of the gyroscope's bias, which the filter takes off its rates, and
 * `set_gyro_bias(b)` sets it, from a calibration at rest, say. With Ki = 0 the filter does not move it: a
 * runtime holds the bias it is given, and a `constexpr` design's Law holds none.
 *
 * An accelerometer or a magnetometer reading that is 0 or not finite is left out of the correction, and
 * the other one still corrects. A gyroscope reading or a dt that is not finite, or a negative dt, refuses
 * the whole step, and the estimate and the bias are held. `last_status()` is refused in each of these
 * cases.
 *
 * A failed design does not compile when constant-evaluated, and the error names its status. At run time
 * `valid()` is false and a step changes nothing.
 *
 * @see "Nonlinear Complementary Filters on the Special Orthogonal Group"
 *      (Mahony et al., 2008)
 *
 * @tparam T     Scalar type (default: float).
 * @tparam Gains Where the gains are stored: `void` (the default) for members that `set_gains` changes.
 *               `Law<kRes, T>` names the type that holds them as constants.
 */
template<typename T = float, typename Gains = void>
class MahonyFilter {
    using Store = detail::gain_store_t<Gains, detail::MahonyGainSet<T>>; ///< The gains' storage
    static constexpr bool kHeld = !Store::constant;                      ///< The gains are members: set_gains changes them
    static constexpr bool kIntegral = Store::Set::integral;              ///< The bias estimate is held: the runtime's, or a design's with Ki > 0

    [[no_unique_address]] Store k_{}; ///< The gains: members, or no storage on a `constexpr` design's Law<kRes, T>

    /** @brief b̂, the gyroscope's bias: none on a `constexpr` design's Law with Ki = 0. */
    [[no_unique_address]] detail::maybe<kIntegral, Vec3<T>, detail::MahonySlot::mahony_bias> bias_{};

    Quaternion<T> q_{Quaternion<T>::identity()};  ///< The orientation q̂, body to navigation frame
    UpdateStatus  last_status_{UpdateStatus::ok}; ///< What the last step did

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

    /** @brief Integrates the bias by −Ki·e and the corrected rates ω − b̂ + Kp·e over @p dt, on one stored q̂, with e = @p error(q̂). */
    template<typename Error>
    constexpr void correct(const Vec3<T>& gyro, T dt, const Error& error) {
        detail::correct_estimate(q_, [this, &error, gyro, dt](Quaternion<T>& qhat) {
            const Vec3<T> e = error(qhat);
            Vec3<T>       omega = gyro + k_->gains.Kp * e;
            if constexpr (kIntegral) {
                bias_ = bias_ - (k_->gains.Ki * dt) * e;
                omega = omega - bias_;
            }
            qhat = qhat.integrate_body_rates(omega, dt);
        });
    }

public:
    /** @brief Constructs a filter with no design, which is not `valid()` until it is assigned one. */
    constexpr MahonyFilter() = default;

    /** @brief Constructs the filter from its design, in any scalar, at the identity with no bias. */
    template<typename U>
    constexpr MahonyFilter(const design::MahonyResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : valid_(detail::design_runs(result.success, result.status, detail::mahony_gains_usable(damp::as<T>(result.gains)))) {
        if constexpr (kHeld) {
            k_.set.gains = damp::as<T>(result.gains);
            k_.set.frame = result.frame;
        }
    }

    /**
     * @brief Integrates the gyroscope's rates over `dt`, corrected toward the accelerometer's and the magnetometer's directions.
     *
     * @param accel Specific force in the body frame, in any unit: only its direction is used.
     * @param gyro  Angular rate in the body frame [rad/s].
     * @param mag   Magnetic field in the body frame, in any unit: only its direction is used.
     * @param dt    Time since the previous sample [s].
     * @return The orientation estimate, body to navigation frame, as `orientation()` gives it.
     */
    constexpr const Quaternion<T>& step(const Vec3<T>& accel, const Vec3<T>& gyro, const Vec3<T>& mag, T dt) {
        if (!valid() || !detail::gyro_sample_usable(gyro, dt)) {
            last_status_ = UpdateStatus::refused;
            return q_;
        }
        const auto     a_dir = detail::usable_direction(accel);
        const auto     m_dir = detail::usable_direction(mag);
        const Vec3<T>  a_norm = a_dir.dir;
        const Vec3<T>  m_norm = m_dir.dir;
        const NavFrame f = frame();
        last_status_ = detail::field_readings_status(a_dir, m_dir);
        correct(gyro, dt, [a_norm, m_norm, f](const Quaternion<T>& qhat) { return detail::attitude_field_error(qhat, a_norm, m_norm, f); });
        return q_;
    }

    /**
     * @brief Integrates the gyroscope's rates over `dt`, corrected toward the accelerometer's direction, for an IMU without a magnetometer.
     *
     * The accelerometer corrects roll and pitch, and the bias about the two horizontal axes. The heading and
     * the bias about the vertical are the gyroscope's alone.
     *
     * @param accel Specific force in the body frame, in any unit: only its direction is used.
     * @param gyro  Angular rate in the body frame [rad/s].
     * @param dt    Time since the previous sample [s].
     * @return The orientation estimate, body to navigation frame, as `orientation()` gives it.
     */
    constexpr const Quaternion<T>& step(const Vec3<T>& accel, const Vec3<T>& gyro, T dt) {
        if (!valid() || !detail::gyro_sample_usable(gyro, dt)) {
            last_status_ = UpdateStatus::refused;
            return q_;
        }
        const auto     a_dir = detail::usable_direction(accel);
        const Vec3<T>  a_norm = a_dir.dir;
        const NavFrame f = frame();
        last_status_ = a_dir.usable ? UpdateStatus::ok : UpdateStatus::refused;
        correct(gyro, dt, [a_norm, f](const Quaternion<T>& qhat) { return detail::tilt_error(qhat, a_norm, f); });
        return q_;
    }

    /** @brief Returns the orientation estimate, body to navigation frame. */
    [[nodiscard]] constexpr const Quaternion<T>& orientation() const { return q_; }

    /** @brief Returns the navigation frame of the estimate, the design's ReferenceFrame: NED by default. */
    [[nodiscard]] constexpr NavFrame frame() const { return k_->frame; }

    /** @brief Returns the estimate of the gyroscope's bias, in the body frame [rad/s]: 0 on a `constexpr` design's Law with Ki = 0, which holds none. */
    [[nodiscard]] constexpr Vec3<T> gyro_bias() const {
        if constexpr (kIntegral) {
            return bias_;
        } else {
            return Vec3<T>{};
        }
    }

    /**
     * @brief Overwrites the orientation estimate with `q`, body to navigation frame, normalized. The bias stays.
     *
     * @return True when it is in force. False, with nothing changed, for a q with an entry that is not finite or
     *         of norm 0.
     */
    [[nodiscard]] constexpr bool set_orientation(const Quaternion<T>& q) { return detail::assign_attitude(q_, q); }

    /**
     * @brief Overwrites the estimate of the gyroscope's bias [rad/s], which the filter takes off its rates.
     *
     * With Ki = 0 the filter holds it as given. A `constexpr` design's Law with Ki = 0 holds no bias, and does not
     * have this function.
     *
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool set_gyro_bias(const Vec3<T>& b)
        requires kIntegral
    {
        if (!detail::entries_finite(b)) {
            return false;
        }
        bias_ = b;
        return true;
    }

    /** @brief Returns the gains Kp and Ki in force. */
    [[nodiscard]] constexpr design::MahonyGains<T> gains() const { return k_->gains; }

    /**
     * @brief Changes the gains Kp and Ki, with the estimate and the bias kept.
     *
     * @param g The new gains, a MahonyGains.
     * @return True when they are in force. False, with nothing changed, on a filter that is not valid(), for gains
     *         that `design::mahony` would refuse, and, on a `constexpr` design's `::Tunable`, for a Ki other than 0
     *         where its design has 0.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::MahonyGains<T>& g)
        requires kHeld
    {
        if (!valid_ || !detail::mahony_gains_usable(g) || (!kIntegral && g.Ki != T{0})) {
            return false;
        }
        k_.set.gains = g;
        return true;
    }

    /**
     * @brief Installs another design, in any scalar, with the estimate and the bias kept.
     *
     * On a filter that is not valid() it starts the filter, as the constructor does.
     *
     * @param result The design.
     * @return True when it is in force. False, with nothing changed, for a failed design, for gains that this scalar
     *         cannot hold, on a `constexpr` design's `::Tunable` for a Ki that its design left out, and on a running
     *         filter for a design in another frame.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::MahonyResult<U>& result) {
        return detail::install_redesign(*this, damp::as<T>(result));
    }

    /** @brief Returns true when the filter was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }

    /**
     * @brief Returns what the last step did with its readings.
     *
     * @return `ok` when every reading the step took corrected the estimate. `refused` when one of them was 0 or
     *         not finite and was left out, or when the whole step was refused.
     */
    constexpr UpdateStatus last_status() const { return last_status_; }

    /** @brief Restarts the filter at the identity with no bias, with the gains kept. */
    constexpr void reset() {
        q_ = Quaternion<T>::identity();
        bias_ = {};
        last_status_ = UpdateStatus::ok;
    }

    /**
     * @brief Restarts the filter at an orientation with no bias, with the gains kept.
     *
     * @param q0 Orientation, body to navigation frame, normalized here.
     * @return True when the filter restarted. False, with nothing changed, for a q0 with an entry that is not
     *         finite or of norm 0.
     */
    [[nodiscard]] constexpr bool reset(const Quaternion<T>& q0) {
        if (!detail::assign_attitude(q_, q0)) {
            return false;
        }
        bias_ = {};
        last_status_ = UpdateStatus::ok;
        return true;
    }
};

/** @brief Deduce the filter from its design, keeping the result's scalar. */
template<typename T>
MahonyFilter(const design::MahonyResult<T>&) -> MahonyFilter<T>;

namespace detail {

/** @brief design::complementary's deploys as the ComplementaryFilter of its estimate, an orientation in its frame or with a ScalarEstimate a scalar; ::Tunable's set_gains retunes τ. */
template<typename U, typename E>
struct law_family<design::ComplementaryResult<U, E>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = ComplementaryFilter<T, damp::conditional_t<damp::is_same_v<E, design::ScalarEstimate>, T, Quaternion<T>>, Gains>; ///< The runtime on a gain store
    /** @brief The design's set: τ, and an orientation's frame. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        const auto gains = damp::as<T>(Res.gains);
        if constexpr (damp::is_same_v<E, design::ScalarEstimate>) {
            using Set = PlainGainSet<design::ComplementarySpec<T>, Checked::where_declared>;
            return damp::finite_positive(gains.tau) ? damp::optional<Set>{Set{.gains = gains}} : damp::nullopt;
        } else {
            using Set = AttitudeGainSet<design::ComplementarySpec<T>, Checked::where_declared>;
            return damp::finite_positive(gains.tau) ? damp::optional<Set>{Set{.gains = gains, .frame = Res.frame}} : damp::nullopt;
        }
    }
};

/** @brief design::madgwick's deploys as MadgwickFilter in its frame; ::Tunable's set_gains retunes β. */
template<typename U>
struct law_family<design::MadgwickResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = MadgwickFilter<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set: β and the frame. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = AttitudeGainSet<design::MadgwickGains<T>, Checked::where_declared>;
        const auto g = damp::as<T>(Res.gains);
        return damp::finite_positive(g.beta) ? damp::optional<Set>{Set{.gains = g, .frame = Res.frame}} : damp::nullopt;
    }
};

/** @brief design::mahony's deploys as MahonyFilter in its frame: at Ki = 0 it holds no bias estimate, and ::Tunable's set_gains refuses a Ki. */
template<typename U>
struct law_family<design::MahonyResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = MahonyFilter<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set: Kp, Ki, and the frame. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        using Set = MahonyGainSet<T, part_if(Res.gains.Ki != U{0}, MahonyParts::bias), Checked::where_declared>;
        const auto g = damp::as<T>(Res.gains);
        return mahony_gains_usable(g) ? damp::optional<Set>{Set{.gains = g, .frame = Res.frame}} : damp::nullopt;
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
 * (same structure as the attitude block of `detail::ins_error_jacobian`).
 */
template<typename T>
constexpr void eskf_attitude_predict(
    ErrorStateKalmanFilter<6, T>& eskf, Quaternion<T>& q_nom, Vec3<T>& b_g_nom, const Vec3<T>& gyro_meas, T dt
) {
    const Vec3<T> omega = gyro_meas - b_g_nom;
    q_nom = q_nom.integrate_body_rates(omega, dt);

    PatternMatrix<kAttitudeTransitionPattern, T> F{};
    mat::set_block<0, 0>(F, Matrix<3, 3, T>(skew_sym(omega) * (-dt)));
    mat::at<0, 3>(F) = -dt;
    mat::at<1, 4>(F) = -dt;
    mat::at<2, 5>(F) = -dt;
    eskf.predict(F, dt);
}

template<typename T>
constexpr void eskf_attitude_inject(ErrorStateKalmanFilter<6, T>& eskf, Quaternion<T>& q_nom, Vec3<T>& b_g_nom) {
    const auto    dx = eskf.error_state();
    const Vec3<T> dth{dx[0], dx[1], dx[2]};
    q_nom = (q_nom * exp_delta_theta(dth)).normalized();
    b_g_nom = b_g_nom + Vec3<T>{dx[3], dx[4], dx[5]};
    PatternMatrix<kAttitudeResetPattern, T> G_reset{};
    mat::set_block<0, 0>(G_reset, attitude_reset_jacobian(dth));
    eskf.reset_error_state(G_reset);
}

template<typename T>
[[nodiscard]] constexpr bool eskf_accel_gate_ok(const Vec3<T>& accel, const Vec3<T>& g_nav, T gate) {
    const T g_norm = g_nav.norm();
    const T a_norm = accel.norm();
    if (!damp::finite_positive(a_norm) || !damp::finite_positive(g_norm)) {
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
 *
 * @param gate An InnovationGate, or NoGate
 * @param seen The innovation, written when the reading is taken or rejected
 */
template<typename T, typename Gate>
constexpr UpdateStatus eskf_apply_field(
    ErrorStateKalmanFilter<6, T>& eskf,
    Quaternion<T>&                q_nom,
    Vec3<T>&                      b_g_nom,
    const Vec3<T>&                meas,
    const Vec3<T>&                ref_nav,
    const Matrix<3, 3, T>&        R,
    const Gate&                   gate,
    ColVec<3, T>&                 seen
) {
    return correct_estimate(q_nom, [&eskf, &b_g_nom, meas, ref_nav, &R, &gate, &seen](Quaternion<T>& q) {
        const Vec3<T> pred = q.conjugate().rotate(ref_nav);
        ColVec<3, T>  innov{};
        innov[0] = meas[0] - pred[0];
        innov[1] = meas[1] - pred[1];
        innov[2] = meas[2] - pred[2];
        PatternMatrix<kAttitudeVectorPattern, T> H{};
        mat::set_block<0, 0>(H, skew_sym(pred));
        const UpdateStatus taken = update_behind_gate(eskf, innov, H, R, gate);
        if (taken == UpdateStatus::ok) {
            eskf_attitude_inject(eskf, q, b_g_nom);
        }
        if (taken != UpdateStatus::refused) {
            seen = innov;
        }
        return taken;
    });
}

/** @brief Gyro predict + gated specific-force (IMU, NY=3), and what became of the reading (the update before it for one @p accel_gate skips). Used only by ESKFOrientationFilter. */
template<typename T, typename Gate>
constexpr UpdateStatus eskf_tick_imu(
    ErrorStateKalmanFilter<6, T>& eskf,
    Quaternion<T>&                q_nom,
    Vec3<T>&                      b_g_nom,
    const Vec3<T>&                accel_meas,
    const Vec3<T>&                gyro_meas,
    T                             dt,
    const Vec3<T>&                g_nav,
    T                             accel_gate,
    const Matrix<3, 3, T>&        R,
    const Gate&                   gate,
    ColVec<3, T>&                 seen
) {
    eskf_attitude_predict(eskf, q_nom, b_g_nom, gyro_meas, dt);
    if (!eskf_accel_gate_ok(accel_meas, g_nav, accel_gate)) {
        return eskf.last_status();
    }
    return eskf_apply_field(eskf, q_nom, b_g_nom, accel_meas, Vec3<T>{-g_nav[0], -g_nav[1], -g_nav[2]}, R, gate, seen);
}

/** @brief Gyro predict + gated accel + independent mag (MARG, NY=6), and what became of the two readings: refused if either was, else rejected if either was. Used only by ESKFOrientationFilter. */
template<typename T, typename Gate>
constexpr UpdateStatus eskf_tick_marg(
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
    const Matrix<6, 6, T>&        R,
    const Gate&                   gate,
    ColVec<3, T>&                 seen
) {
    eskf_attitude_predict(eskf, q_nom, b_g_nom, gyro_meas, dt);

    UpdateStatus accel = UpdateStatus::ok;
    if (eskf_accel_gate_ok(accel_meas, g_nav, accel_gate)) {
        accel = eskf_apply_field(eskf, q_nom, b_g_nom, accel_meas, Vec3<T>{-g_nav[0], -g_nav[1], -g_nav[2]}, Matrix<3, 3, T>(mat::block<3, 3>(R, 0, 0)), gate, seen);
    }
    const UpdateStatus mag = eskf_apply_field(eskf, q_nom, b_g_nom, mag_meas, m_nav, Matrix<3, 3, T>(mat::block<3, 3>(R, 3, 3)), gate, seen);
    return (accel == UpdateStatus::ok || mag == UpdateStatus::refused) ? mag : accel;
}

} // namespace detail

/**
 * @brief Runs an error-state Kalman filter that estimates an orientation and the gyroscope's bias from an
 *        IMU, with or without a magnetometer.
 *
 * Call `step` at every IMU sample, with the time since the previous one. The design picks its form:
 * `step(accel, gyro, dt)` on one from `design::eskf_imu` (NY = 3), or
 * `step(accel, gyro, mag, dt, g_nav, m_nav)` on one from `design::eskf_marg` (NY = 6).
 *
 * @code
 * constexpr auto kDesign = design::eskf_marg({.gyro_density = 0.003, .gyro_bias_walk = 1e-4,
 *                                             .accel_std = 0.3, .mag_std = 3.0});
 * static constinit ESKFOrientationFilter filt{kDesign.as<float>()}; // NY = 6, deduced from the design
 *
 * const Vec3<float> gravity = gravity_nav(NavFrame::NED, kStandardGravity<float>);
 * const Vec3<float> field{20.0F, 0.0F, 45.0F}; // the local magnetic field in NED [µT]
 * // each sample:
 * const Quaternion<float>& q = filt.step(accel, gyro, mag, dt, gravity, field);
 * @endcode
 *
 * The orientation is body to navigation frame: `q.rotate(v_body)` is in the frame of `g_nav` and `m_nav`,
 * NED by default. `accel` is the specific force in the body frame, the accelerometer's output in m/s²:
 * (0, 0, −g) at rest and level in NED, (0, 0, +g) in ENU. The estimated bias, `gyro_bias()`, is taken off
 * the gyroscope's rates. `covariance()` is the covariance of the orientation's error (a rotation in the
 * body frame, in rad), then of the bias's.
 *
 * The accelerometer reads gravity plus the body's acceleration, which tilts the estimate under motion.
 * `set_accel_gate` skips the readings whose magnitude is far from gravity. The gate does not apply to the
 * magnetometer, so the heading is still corrected under motion.
 *
 * @par Two gates
 * A step also takes an InnovationGate, `step(accel, gyro, mag, dt, gravity, field, {.max_nis = 11.34F})`. The
 * two gates test different things, and both can be on:
 *
 * | Gate | Tests | On | A reading past it |
 * | --- | --- | --- | --- |
 * | `set_accel_gate(gate)`, held by the filter | the accelerometer's magnitude against gravity, whatever the estimate | the accelerometer | is skipped before any update, and `last_status()` and `nis()` do not see it |
 * | `InnovationGate`, given to a step | the whole reading against its prediction, weighed by the covariance: its NIS | each of the two sensors | is `rejected`, and `nis()` gives its NIS |
 *
 * The accelerometer gate comes first. It catches a body that accelerates, also while the estimate is still
 * wrong. The innovation gate catches a reading of the right magnitude in the wrong direction, and a
 * magnetometer near iron. Its threshold is a χ² quantile for 3 degrees of freedom, since the sensors are
 * taken one after the other. An estimate that is wrong and sure of it rejects every good reading, so start from
 * `align_orientation`, or leave the innovation gate out until the covariance has settled.
 *
 * `nis()`, `log_likelihood()`, and `innovation()` read the last reading taken or rejected: the magnetometer's
 * where there is one.
 *
 * @par Refusals
 *
 * A gyroscope reading or a dt that is not finite, or a negative dt, refuses the whole step: the estimate
 * and its covariance are held. An accelerometer or magnetometer reading that is not finite is left out.
 * `last_status()` is refused in each of these cases. An innovation gate whose threshold is not finite and
 * positive refuses each reading.
 *
 * A failed design does not compile when constant-evaluated, and the error names its status. At run time
 * `valid()` is false and a step changes nothing.
 *
 * @par Algorithm
 * The filter holds the orientation @f$q@f$ and the bias @f$b_g@f$, and estimates their error
 * @f$\delta x = [\delta\theta;\ \delta b_g]@f$ with an ErrorStateKalmanFilter. Each step does the following:
 *
 * - It integrates @f$\omega = \omega_{\mathrm{meas}} - b_g@f$ into @f$q@f$, and propagates the covariance
 *   with @f$\delta\theta^+ \approx (I - [\omega]_\times \Delta t)\,\delta\theta - \Delta t\,\delta b_g@f$.
 *   The design's noise density is integrated over the step's own @f$\Delta t@f$.
 * - It corrects the tilt with the accelerometer, whose prediction is @f$-R(q)^\top g_n@f$, unless the gate
 *   skips the reading.
 * - With a magnetometer it then corrects with that reading, whose prediction is @f$R(q)^\top m_n@f$.
 * - After each correction it injects the error, @f$q \leftarrow q \otimes \exp(\delta\theta)@f$ and
 *   @f$b_g \leftarrow b_g + \delta b_g@f$, and resets the error state to zero.
 *
 * @tparam T  Scalar type (default: float).
 * @tparam NY Readings per sample: 3 for an accelerometer, 6 (the default) for an accelerometer and a
 *            magnetometer. A design's filter deduces it.
 *
 * @note Compare with MATLAB®'s imufilter (no magnetometer) and `ahrsfilter`, which are error-state Kalman
 *       filters too, and in NED by default, as this one is.
 *
 * @see design::eskf_imu
 * @see design::eskf_marg
 * @see ErrorStateKalmanFilter
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017), §5–6
 */
template<typename T = float, size_t NY = 6>
    requires(NY == 3 || NY == 6)
class ESKFOrientationFilter {
public:
    static constexpr size_t NDX = 6; ///< Error states: the orientation's error, then the bias's

    /** @brief Constructs a filter with no design, which is not `valid()` until it is assigned one. */
    constexpr ESKFOrientationFilter() = default;

    /**
     * @brief Constructs the filter from its design, in any scalar, at the identity with no bias.
     *
     * A failed design does not compile when constant-evaluated, and the error names its status. At run time
     * `valid()` is false and a step changes nothing.
     *
     * @param result The design, from `design::eskf_imu` or `design::eskf_marg`.
     */
    template<typename U>
    constexpr ESKFOrientationFilter(const design::ESKFResult<NDX, NY, U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : eskf_(result), R_(damp::as<T>(result.R)), q_nom_(Quaternion<T>::identity()), b_g_nom_{} {}

    /** @brief Constructs the same filter in another scalar, with its state, accelerometer gate, last status, and innovation. */
    template<typename U>
    constexpr explicit ESKFOrientationFilter(const ESKFOrientationFilter<U, NY>& other)
        : eskf_(other.eskf_),
          R_(damp::as<T>(other.R_)),
          q_nom_(other.q_nom_),
          b_g_nom_(damp::as<T>(other.b_g_nom_)),
          innovation_(damp::as<T>(other.innovation_)),
          accel_gate_(static_cast<T>(other.accel_gate_)),
          last_status_(other.last_status_) {}

    /** @brief Converts the filter to scalar type U, with its state. */
    template<typename U>
    [[nodiscard]] constexpr ESKFOrientationFilter<U, NY> as() const {
        return ESKFOrientationFilter<U, NY>(*this);
    }

    /** @brief Returns the orientation estimate, body to navigation frame. */
    [[nodiscard]] constexpr const Quaternion<T>& orientation() const { return q_nom_; }
    /** @brief Returns the estimate of the gyroscope's bias, in the body frame [rad/s]. */
    [[nodiscard]] constexpr const Vec3<T>& gyro_bias() const { return b_g_nom_; }
    /** @brief Returns true when the filter was built from a successful design, and its covariance is one. */
    [[nodiscard]] constexpr bool valid() const { return eskf_.valid(); }
    /**
     * @brief Returns what the last step did with its readings.
     *
     * @return `ok` when every reading the step looked at corrected the estimate. `refused` when one of them was
     *         refused or was not finite, or when the whole step was refused. `rejected` when an InnovationGate
     *         rejected one of them, and the other still corrected. A reading that the accelerometer gate skips is
     *         not looked at: without a magnetometer it leaves the result of the update before it.
     */
    constexpr UpdateStatus last_status() const { return last_status_; }
    /**
     * @brief Returns the innovation of the last reading taken or rejected, the reading `nis()` is of: 0 before any.
     *
     * It is the reading less its prediction in the body frame, the magnetometer's where there is one, in its units.
     */
    [[nodiscard]] constexpr const ColVec<3, T>& innovation() const { return innovation_; }
    /** @brief Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last reading taken or rejected, S = H·P·Hᵀ + R: 0 before any. */
    [[nodiscard]] constexpr T nis() const { return eskf_.nis(); }
    /** @brief Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + 3·log 2π): 0 before any. */
    [[nodiscard]] constexpr T log_likelihood() const { return eskf_.log_likelihood(); }
    /** @brief Returns the covariance of the error state: the orientation's error [rad], then the bias's [rad/s]. */
    [[nodiscard]] constexpr const Matrix<NDX, NDX, T>& covariance() const {
        return eskf_.covariance();
    }
    /** @brief Returns the process noise, a density on the error state's rate, which each step integrates over its dt. */
    [[nodiscard]] constexpr const Matrix<NDX, NDX, T>& process_noise() const {
        return eskf_.process_noise();
    }
    /** @brief Returns the covariance of the readings: the accelerometer's, then the magnetometer's. */
    [[nodiscard]] constexpr const Matrix<NY, NY, T>& measurement_noise() const {
        return R_;
    }
    /** @brief Returns the accelerometer gate, as a fraction of gravity (0: off). */
    [[nodiscard]] constexpr T accel_gate() const { return accel_gate_; }

    /**
     * @brief Overwrites the orientation estimate with `q`, body to navigation frame, normalized. The covariance stays.
     *
     * @return True when it is in force. False, with nothing changed, for a q with an entry that is not finite or
     *         of norm 0.
     */
    [[nodiscard]] constexpr bool set_orientation(const Quaternion<T>& q) { return detail::assign_attitude(q_nom_, q); }

    /**
     * @brief Overwrites the estimate of the gyroscope's bias [rad/s]. The covariance stays.
     *
     * @return True when it is in force. False, with nothing changed, for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool set_gyro_bias(const Vec3<T>& b) {
        if (!detail::entries_finite(b)) {
            return false;
        }
        b_g_nom_ = b;
        return true;
    }

    /**
     * @brief Sets how far the accelerometer's magnitude may be from gravity before its reading is skipped.
     *
     * The reading is skipped when @f$\bigl|\,\|a_{\mathrm{meas}}\|/\|g_n\| - 1\bigr| > \gamma@f$. The gate does
     * not apply to the magnetometer. It reads the magnitude alone, not the estimate. An InnovationGate given to
     * `step` tests the whole reading against its prediction, after this one.
     *
     * @param gate γ, a fraction of gravity, finite and ≥ 0. 0, the value at construction, turns the gate off.
     * @return True when it is in force. False, with nothing changed, for a γ that is negative or not finite.
     */
    [[nodiscard]] constexpr bool set_accel_gate(T gate) {
        if (!damp::finite_non_negative(gate)) {
            return false;
        }
        accel_gate_ = gate;
        return true;
    }

    /**
     * @brief Replaces the covariance of the error state, and forgets the last status and the last reading's innovation and NIS.
     *
     * @param P The covariance of the orientation's error [rad], then of the bias's error [rad/s].
     * @return True when it is in force. False, with nothing changed, for a matrix that is not symmetric, positive
     *         semidefinite, and finite.
     */
    [[nodiscard]] constexpr bool set_covariance(const Matrix<NDX, NDX, T>& P) {
        if (!eskf_.reset(eskf_.error_state(), P)) {
            return false;
        }
        innovation_ = ColVec<3, T>{};
        last_status_ = UpdateStatus::ok;
        return true;
    }
    /**
     * @brief Replaces the process noise.
     *
     * @param Q A density on the error state's rate: the orientation's error [rad²/s], then the bias's [(rad/s)²/s].
     * @return True when it is in force. False, with nothing changed, for a matrix that is not positive
     *         semidefinite and finite.
     */
    [[nodiscard]] constexpr bool set_process_noise(const Matrix<NDX, NDX, T>& Q) { return eskf_.set_process_noise(Q); }
    /**
     * @brief Replaces the covariance of the readings.
     *
     * @param R The accelerometer's covariance [(m/s²)²], then the magnetometer's, in its reading's units. The
     *          entries between the two sensors are not used.
     * @return True when it is in force. False, with nothing changed, for a matrix that is not positive
     *         semidefinite and finite.
     */
    [[nodiscard]] constexpr bool set_measurement_noise(const Matrix<NY, NY, T>& R) {
        if (!detail::runnable_covariance(R)) {
            return false;
        }
        R_ = R;
        return true;
    }

    /**
     * @brief Restarts the filter from an orientation, a gyroscope bias, and a covariance.
     *
     * The noise and the accelerometer gate stay. The last status and the last reading's innovation and NIS are
     * forgotten.
     *
     * @param q0   Orientation, body to navigation frame, normalized here.
     * @param b_g0 Gyroscope bias [rad/s].
     * @param P0   Covariance of the error state, as `set_covariance` takes it.
     * @return True when the filter restarted. False, with nothing changed, for a q0 with an entry that is not
     *         finite or of norm 0, for a bias with an entry that is not finite, and for a P0 `set_covariance` refuses.
     */
    [[nodiscard]] constexpr bool reset(const Quaternion<T>& q0, const Vec3<T>& b_g0, const Matrix<NDX, NDX, T>& P0) {
        const auto unit = detail::unit_attitude(q0);
        if (!unit || !detail::entries_finite(b_g0) || !eskf_.reset(ColVec<NDX, T>{}, P0)) {
            return false;
        }
        q_nom_ = *unit;
        b_g_nom_ = b_g0;
        innovation_ = ColVec<3, T>{};
        last_status_ = UpdateStatus::ok;
        return true;
    }

    /**
     * @brief Runs one step without a magnetometer (NY = 3): integrates the gyroscope, then corrects the tilt
     *        with the accelerometer.
     *
     * The accelerometer does not observe yaw, which drifts with the gyroscope.
     *
     * @param accel Specific force in the body frame [m/s²].
     * @param gyro  Angular rate in the body frame [rad/s].
     * @param dt    Time since the previous sample [s].
     * @param g_nav Gravity in the navigation frame [m/s²] (default: (0, 0, +g), NED).
     * @return The orientation estimate, body to navigation frame, as `orientation()` gives it.
     */
    constexpr const Quaternion<T>& step(
        const Vec3<T>& accel,
        const Vec3<T>& gyro,
        T              dt,
        const Vec3<T>& g_nav = gravity_nav(NavFrame::NED, kStandardGravity<T>)
    )
        requires(NY == 3)
    {
        tick_imu(accel, gyro, dt, g_nav, detail::NoGate{});
        return q_nom_;
    }

    /**
     * @brief Runs one step without a magnetometer (NY = 3), with the accelerometer's reading left out when its NIS
     *        passes the gate's threshold.
     *
     * The gyroscope is integrated either way. `last_status()` is `rejected` for a reading past the gate. The
     * filter's accelerometer gate, `set_accel_gate`, is tested first.
     *
     * @param accel Specific force in the body frame [m/s²].
     * @param gyro  Angular rate in the body frame [rad/s].
     * @param dt    Time since the previous sample [s].
     * @param gate  The largest NIS taken, a χ² quantile for 3 degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings.
     * @param g_nav Gravity in the navigation frame [m/s²] (default: (0, 0, +g), NED).
     * @return The orientation estimate, body to navigation frame, as `orientation()` gives it.
     */
    constexpr const Quaternion<T>& step(
        const Vec3<T>&                   accel,
        const Vec3<T>&                   gyro,
        T                                dt,
        const design::InnovationGate<T>& gate,
        const Vec3<T>&                   g_nav = gravity_nav(NavFrame::NED, kStandardGravity<T>)
    )
        requires(NY == 3)
    {
        tick_imu(accel, gyro, dt, g_nav, gate);
        return q_nom_;
    }

    /**
     * @brief Runs one step with a magnetometer (NY = 6): integrates the gyroscope, then corrects with the
     *        accelerometer and the magnetometer.
     *
     * The magnetometer is compared with the whole vector `m_nav`, its dip and its magnitude included. Give the
     * local field, in the magnetometer's units: a reference without the dip pulls the tilt. It has no default,
     * since no field is right everywhere.
     *
     * @param accel Specific force in the body frame [m/s²].
     * @param gyro  Angular rate in the body frame [rad/s].
     * @param mag   Magnetic field in the body frame, in the units of `m_nav`.
     * @param dt    Time since the previous sample [s].
     * @param g_nav Gravity in the navigation frame [m/s²], such as `gravity_nav(NavFrame::NED, kStandardGravity<float>)`.
     * @param m_nav Local magnetic field in the navigation frame, such as (20, 0, 45) µT in NED at a mid-latitude.
     * @return The orientation estimate, body to navigation frame, as `orientation()` gives it.
     */
    constexpr const Quaternion<T>& step(
        const Vec3<T>& accel,
        const Vec3<T>& gyro,
        const Vec3<T>& mag,
        T              dt,
        const Vec3<T>& g_nav,
        const Vec3<T>& m_nav
    )
        requires(NY == 6)
    {
        tick_marg(accel, gyro, mag, dt, g_nav, m_nav, detail::NoGate{});
        return q_nom_;
    }

    /**
     * @brief Runs one step with a magnetometer (NY = 6), with each sensor's reading left out when its NIS passes the
     *        gate's threshold.
     *
     * The gyroscope is integrated either way, and a sensor whose reading passes still corrects. `last_status()`
     * is `rejected` when either was past the gate. The filter's accelerometer gate, `set_accel_gate`, is tested
     * first.
     *
     * @param accel Specific force in the body frame [m/s²].
     * @param gyro  Angular rate in the body frame [rad/s].
     * @param mag   Magnetic field in the body frame, in the units of `m_nav`.
     * @param dt    Time since the previous sample [s].
     * @param g_nav Gravity in the navigation frame [m/s²].
     * @param m_nav Local magnetic field in the navigation frame.
     * @param gate  The largest NIS taken of each sensor's reading, a χ² quantile for 3 degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings.
     * @return The orientation estimate, body to navigation frame, as `orientation()` gives it.
     */
    constexpr const Quaternion<T>& step(
        const Vec3<T>&                   accel,
        const Vec3<T>&                   gyro,
        const Vec3<T>&                   mag,
        T                                dt,
        const Vec3<T>&                   g_nav,
        const Vec3<T>&                   m_nav,
        const design::InnovationGate<T>& gate
    )
        requires(NY == 6)
    {
        tick_marg(accel, gyro, mag, dt, g_nav, m_nav, gate);
        return q_nom_;
    }

private:
    template<typename U, size_t M>
        requires(M == 3 || M == 6)
    friend class ESKFOrientationFilter;

    ErrorStateKalmanFilter<NDX, T> eskf_{}; ///< The error state δx = [δθ; δb_g] and its covariance
    Matrix<NY, NY, T>              R_{};    ///< Accel (and mag) measurement covariance

    Quaternion<T> q_nom_{Quaternion<T>::identity()}; ///< The nominal orientation, body to navigation frame
    Vec3<T>       b_g_nom_{};                        ///< The nominal gyroscope bias [rad/s]
    ColVec<3, T>  innovation_{};                     ///< The innovation of the last reading taken or rejected
    T             accel_gate_{T{0}};                 ///< The accelerometer gate, a fraction of gravity (0: off)

    /**
     * @brief What the last step did: refused when not valid() or for a reading or dt that is not finite or a
     *        negative dt, else what became of the readings the step looked at
     */
    UpdateStatus last_status_{UpdateStatus::ok};

    /** @brief Whether the step can run: with no design to run, or nothing to predict with, it changes nothing and is refused. */
    [[nodiscard]] constexpr bool startable(const Vec3<T>& gyro, T dt) {
        if (!valid() || !detail::gyro_sample_usable(gyro, dt)) {
            last_status_ = UpdateStatus::refused;
            return false;
        }
        return true;
    }

    /** @brief One step without a magnetometer, behind @p gate (detail::NoGate or an InnovationGate). */
    template<typename Gate>
    constexpr void tick_imu(const Vec3<T>& accel, const Vec3<T>& gyro, T dt, const Vec3<T>& g_nav, const Gate& gate) {
        if (startable(gyro, dt)) {
            const UpdateStatus taken = detail::eskf_tick_imu(eskf_, q_nom_, b_g_nom_, accel, gyro, dt, g_nav, accel_gate_, R_, gate, innovation_);
            last_status_ = detail::entries_finite(accel) ? taken : UpdateStatus::refused; // the accelerometer gate leaves a bad one out with no update
        }
    }

    /** @brief One step with a magnetometer, behind @p gate (detail::NoGate or an InnovationGate). */
    template<typename Gate>
    constexpr void tick_marg(const Vec3<T>& accel, const Vec3<T>& gyro, const Vec3<T>& mag, T dt, const Vec3<T>& g_nav, const Vec3<T>& m_nav, const Gate& gate) {
        if (startable(gyro, dt)) {
            const UpdateStatus taken = detail::eskf_tick_marg(eskf_, q_nom_, b_g_nom_, accel, gyro, mag, dt, g_nav, m_nav, accel_gate_, R_, gate, innovation_);
            last_status_ = detail::entries_finite(accel) ? taken : UpdateStatus::refused; // the accelerometer gate leaves a bad one out with no update
        }
    }
};

template<typename T>
ESKFOrientationFilter(const design::ESKFResult<6, 6, T>&) -> ESKFOrientationFilter<T, 6>;

template<typename T>
ESKFOrientationFilter(const design::ESKFResult<6, 3, T>&) -> ESKFOrientationFilter<T, 3>;

} // namespace damp
