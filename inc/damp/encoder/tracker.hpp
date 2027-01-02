// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/encoder/tracker.hpp
 * @brief Tracks an encoder's position and smoothed velocity from absolute counts:
 *        design::encoder_tracker → EncoderTrackerResult → EncoderTracker
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kTracker = design::encoder_tracker({.bandwidth = 1000.0}, kTs);
 * // EncoderTracker<float>; a failed design does not compile
 * static constinit EncoderTracker tracker{kTracker.as<float>()};
 * // each tick, dt after the last: tracker.predict(dt);
 * // on a reading, dt_read after the last: tracker.update(counts, dt_read);
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/update_status.hpp" // IWYU pragma: export
#include "damp/law.hpp"                      // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/math/split_real.hpp"
#include "damp/matrix/colvec.hpp"

namespace damp {

namespace design {

/**
 * @struct EncoderTrackerSpec
 * @brief Sets an encoder tracking loop by its bandwidth, critically damped.
 *
 * Pass it to `design::encoder_tracker`. `EncoderTracker::gains()` and `set_gains()` read and retune
 * it at run time. The bandwidth ωn is the loop's double pole, at s = −ωn, as it is an ESO's poles and as
 * ODrive's encoder PLL has it. It is not a −3 dB bandwidth: the velocity estimate's is about 0.64·ωn, and the
 * position estimate's about 2.5·ωn.
 *
 * @tparam T Scalar type (deduced from bandwidth when the type is named)
 */
template<typename T = double>
struct EncoderTrackerSpec {
    T bandwidth{}; ///< Bandwidth ωn of the tracking loop, its double pole [rad/s], finite and > 0 (larger is faster and noisier)

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr EncoderTrackerSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct InterpolatePosition
 * @brief Makes an encoder tracker's position() return the loop's sub-count estimate, in place of the
 *        last reading extrapolated by the velocity.
 *
 * The estimate moves smoothly within a count instead of in one-count steps. Use it for a position
 * loop whose gain turns a one-count step into too much torque ripple. The estimate lags the shaft by
 * @f$a / \omega_{bw}^2@f$ while the shaft accelerates at @f$a@f$, with @f$\omega_{bw}@f$ the loop's
 * bandwidth (`EncoderTrackerSpec`). Without this option, `position()` is the
 * last reading plus the velocity estimate times the time since that reading.
 */
struct InterpolatePosition {
    using option_kind = kind::InterpolatePosition; ///< Design option kind
};

/**
 * @brief Holds the design of an encoder tracking loop: its bandwidth, its gains kₚ and kᵢ, its
 *        period, its starting state, whether it interpolates position, and whether and why it
 *        failed.
 */
template<typename T = double>
struct [[nodiscard]] EncoderTrackerResult {
    EncoderTrackerSpec<T> gains{};                     ///< Loop bandwidth ωn
    T                     kp{};                        ///< Position correction gain, about 2·ωn [1/s]
    T                     ki{};                        ///< Velocity correction gain, about ωn² [1/s²]
    T                     Ts{};                        ///< Period between readings, at which the gains place the loop [s]
    ColVec<2, T>          x0{};                        ///< Initial state [position (counts), velocity (counts/s)] from InitialEstimate (0 if omitted)
    bool                  interpolate_position{false}; ///< True when InterpolatePosition was passed

    bool         success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    constexpr EncoderTrackerResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/** @brief An EncoderTracker's loop: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<typename T, Checked C = Checked::at_run_time>
struct TrackerGainSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    T            bandwidth{};        ///< [rad/s] ω_n
    T            kp{};               ///< The speed loop's proportional gain, about 2ω_n
    T            ki{};               ///< Its integral gain, about ω_n²
    T            Ts{};               ///< [s] The design's reading period, for set_gains
    bool         interpolate{false}; ///< position() returns the loop's estimate
    ColVec<2, T> x0{};               ///< The design's starting state, position [counts] then velocity [counts/s], that reset() returns to
};

/**
 * @brief The loop at @p bandwidth with a reading every @p Ts, starting from @p x0, or nullopt for
 *        an ω_n or a Ts that is not finite and positive
 *
 * Predict, then update, every Ts: the error in position and velocity has the characteristic polynomial
 * z² − (2 − kₚTs − kᵢTs²) z + (1 − kₚTs), a phase that integrates (sampled_pole_pair).
 */
template<Checked C = Checked::at_run_time, typename T>
[[nodiscard]] constexpr damp::optional<TrackerGainSet<T, C>> tracker_gain_set(T bandwidth, T Ts, bool interpolate, const ColVec<2, T>& x0 = ColVec<2, T>{}) {
    const auto pair = sampled_pole_pair(bandwidth, T{1}, Ts);
    if (!pair) {
        return damp::nullopt;
    }
    return TrackerGainSet<T, C>{
        .bandwidth = bandwidth,
        .kp = pair->decay / Ts,
        .ki = (pair->reach / Ts) / Ts,
        .Ts = Ts,
        .interpolate = interpolate,
        .x0 = x0
    };
}

} // namespace detail

namespace design {

/** @brief The loop's gains under the designs' own detail: design::encoder_tracker forms them as the tracker's set_gains does. */
namespace detail {

using ::damp::detail::tracker_gain_set;

/** @brief The options design::encoder_tracker takes: the state it starts from, and whether position() interpolates. */
using encoder_tracker_options = option_set<kind::InitialEstimate, kind::InterpolatePosition>;

} // namespace detail

/**
 * @brief Designs an encoder PLL's gains from its bandwidth, with a reading every Ts.
 *
 * Designs an encoder tracker, which gives position and smoothed velocity from absolute counts. Velocity
 * comes from a second-order tracking loop on the reading, the encoder PLL, critically damped at its
 * bandwidth. Position is the last reading, extrapolated by the velocity estimate between readings, or
 * the loop's own estimate with `InterpolatePosition`. Deploy the result as
 * `EncoderTracker tracker{res.as<float>()}` or `Law<kRes, float>`. Call `tracker.predict(dt)` each
 * tick, with dt the time since the last tick, and `tracker.update(counts, dt)` on a reading, with dt
 * the time since the last reading.
 *
 * The loop is type 2, so it has no lag at constant velocity. The velocity estimate is the shaft velocity through
 * @f$\omega_n^2 / (s + \omega_n)^2@f$, a delay of about @f$2 / \omega_n@f$. The gains place the loop's
 * double pole at @f$-\omega_n@f$ with a reading every `Ts`, at any bandwidth. One of at most
 * 0.5/Ts leaves the loop room for a reading that comes a period late.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kTracker = design::encoder_tracker({.bandwidth = 1000.0}, kTs);
 * // EncoderTracker<float>; a failed design does not compile
 * static constinit EncoderTracker tracker{kTracker.as<float>()};
 * // each tick, dt after the last: tracker.predict(dt);
 * // on a reading, dt_read after the last: tracker.update(counts, dt_read);
 * @endcode
 *
 * @param spec Tracking-loop bandwidth ωn [rad/s].
 * @param Ts Period between encoder readings [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref EncoderTrackerResult) holding kₚ, kᵢ, the starting state, and status.
 *
 * @par Options
 * - `InitialEstimate`: two entries, the state the tracker starts from: its position in counts, then
 *   its velocity in counts/s, which `reset()` with no argument returns to. Another number of entries
 *   does not compile.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `bandwidth` is not finite and positive, a gain it gives is not, or an
 *   `InitialEstimate` entry is not finite.
 *
 * @par Algorithm
 * The tracker predicts, then updates, every Ts, and the error in position and velocity has the
 * characteristic polynomial @f$z^2 - (2 - k_p T_s - k_i T_s^2) z + (1 - k_p T_s)@f$. Matched to
 * @f$(z - e^{-\omega_n T_s})^2@f$,
 * @f[
 *   k_p = \frac{1 - e^{-2\omega_n T_s}}{T_s},\qquad k_i = \frac{(1 - e^{-\omega_n T_s})^2}{T_s^2},
 * @f]
 * which tend to @f$2\omega_n@f$ and @f$\omega_n^2@f$ at a small @f$\omega_n T_s@f$.
 *
 * @see ODrive's encoder PLL, whose gains are the limits at a small ω_n·Ts:
 *      https://github.com/odriverobotics/ODrive/blob/fw-v0.5.6/Firmware/MotorControl/encoder.cpp
 */
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr EncoderTrackerResult<T> encoder_tracker(const EncoderTrackerSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::encoder_tracker_options::check<Opts...>();
    using Result = EncoderTrackerResult<T>;
    using Given = detail::option_t<kind::InitialEstimate, InitialEstimate<2, T>, Opts...>;
    static_assert(Given::parameters == 2, "An encoder tracker starts from two states: InitialEstimate{{position_counts, velocity_counts_per_s}}.");
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    ColVec<2, T> x0{};
    if constexpr (Given::parameters == 2) {
        const auto o = detail::option<kind::InitialEstimate>(InitialEstimate<2, T>{}, opts...);
        x0 = ColVec<2, T>{static_cast<T>(o.values[0]), static_cast<T>(o.values[1])};
    }
    constexpr bool kInterpolate = detail::option_count<kind::InterpolatePosition, Opts...> > 0;
    const auto     loop = detail::tracker_gain_set(spec.bandwidth, Ts, kInterpolate, x0);
    if (!loop || !damp::finite_positive(loop->ki) || !damp::isfinite(x0(0)) || !damp::isfinite(x0(1))) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    Result out{
        .gains = spec,
        .kp = loop->kp,
        .ki = loop->ki,
        .Ts = Ts,
        .x0 = x0,
        .interpolate_position = kInterpolate,
    };
    return detail::set_status(out, DesignStatus::ok);
}

/** @brief Refuses a call without `Ts`. */
template<typename T = double, typename... Opts>
    requires(!detail::gives_sample_time<Opts...>)
constexpr auto encoder_tracker(const EncoderTrackerSpec<T>& spec, const Opts&... opts) {
    detail::refuse_without_ts<T, Opts...>();
    return encoder_tracker(spec, T{0}, opts...);
}

} // namespace design

/**
 * @brief Tracks an encoder's position and smoothed velocity from absolute counts.
 *
 * Call `predict(dt)` every control tick, and `update(counts, dt)` when a reading arrives, with `dt` the
 * time since the previous reading. `position()` and `velocity()` read the estimate at any time.
 *
 * The position is the last reading, extrapolated by the velocity estimate between readings,
 * @f$ \theta = \theta_{meas} + \omega\,t_{since} @f$. The velocity comes from a second-order
 * tracking loop (the encoder PLL) on the reading, critically damped at the design's @f$\omega_n@f$.
 * Choose @f$\omega_n@f$ above the bandwidth of the speed loop by the usual cascade ratio, and at most
 * 0.5/Ts, which leaves room for a late reading.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kTracker = design::encoder_tracker({.bandwidth = 1000.0}, kTs);
 * static constinit EncoderTracker tracker{kTracker.as<float>()};
 * // each control tick, dt after the last one:
 * tracker.predict(dt);
 * // on a reading, dt_reading after the last one:
 * tracker.update(counts, dt_reading);
 * const float velocity = tracker.velocity(); // counts/s
 * @endcode
 *
 * Readings are absolute counts in a SplitReal, which keeps a resolution below one count at any travel.
 * Unwrap a single-turn reading first (PhaseUnwrapper), check it (EncoderGate), and convert the position
 * to the axis's units afterwards (AxisPosition). A quadrature count n means that the shaft is between n
 * and n + 1, so the position has a constant offset of −½ count. A calibration taken through the same
 * tracker (encoder offset, homing) absorbs it.
 *
 * A failed design does not compile when constant-evaluated, and the error names its status. At run time
 * `valid()` is false, every `predict` and `update` is refused, and the state stays as it is.
 *
 * @tparam T     Scalar type (default: float).
 * @tparam Gains Where the gains are stored: `void` (the default) for members that `set_gains` changes.
 *               `Law<kRes, T>` names the type that holds them as constants.
 */
template<typename T = float, typename Gains = void>
class EncoderTracker {
    using Store = detail::gain_store_t<Gains, detail::TrackerGainSet<T>>; ///< The gains' storage
    static constexpr bool kHeld = !Store::constant;                       ///< The gains are members: set_gains changes them

    // ---- members ------------------------------------------------------------------------

    /** @brief ω_n, kₚ, kᵢ, the design's period, whether position() interpolates, and the state reset() returns to: members, or no storage on a `constexpr` design's Law<kRes, T>. */
    [[no_unique_address]] Store k_{};

    SplitReal<T> meas_{};         ///< [counts] last reading
    SplitReal<T> est_{};          ///< [counts] velocity loop's internal position estimate
    T            velocity_{T{0}}; ///< [counts/s] smoothed velocity
    T            since_{T{0}};    ///< [s] time since the last reading

    /** @brief Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable. */
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};

    UpdateStatus last_status_{UpdateStatus::ok}; ///< What the last update did

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a tracker with no design, which is not `valid()` until it is assigned one. */
    constexpr EncoderTracker() = default;

    /** @brief Constructs the tracker from a design in another scalar. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr EncoderTracker(const design::EncoderTrackerResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : EncoderTracker(damp::as<T>(result)) {}

    /** @brief Constructs the tracker from its design, at the design's InitialEstimate. */
    constexpr EncoderTracker(const design::EncoderTrackerResult<T>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : meas_(result.x0(0)),
          est_(meas_),
          velocity_(result.x0(1)),
          valid_(detail::design_runs(result.success, result.status, detail::tracker_gain_set(result.gains.bandwidth, result.Ts, result.interpolate_position).has_value())) {
        if constexpr (kHeld) {
            k_.set = {
                .bandwidth = result.gains.bandwidth,
                .kp = result.kp,
                .ki = result.ki,
                .Ts = result.Ts,
                .interpolate = result.interpolate_position,
                .x0 = result.x0
            };
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Advances the estimate by `dt` [s] without a reading; run it every control tick.
     *
     * It is refused, with nothing changed, on a tracker that is not valid() and for a `dt` that is negative or
     * not finite. `last_status()` then says so until the next update.
     */
    constexpr void predict(T dt) {
        if (!valid_ || !detail::period_usable(dt)) {
            record(false);
            return;
        }
        est_ += velocity_ * dt;
        since_ += dt;
    }

    /**
     * @brief Takes an absolute reading and corrects the position and the velocity with it.
     *
     * It is refused, with nothing changed, on a tracker that is not valid(), for a reading that is not finite,
     * and for a `dt` that is negative or not finite. `last_status()` says which happened. With a `dt` of 0 the
     * reading is kept as the last one, and the loop is not corrected.
     *
     * @param pos_meas The reading [counts].
     * @param dt       Time since the previous reading [s].
     */
    constexpr void update(const SplitReal<T>& pos_meas, T dt) {
        if (!valid_ || !damp::isfinite(pos_meas.frac) || !detail::period_usable(dt)) {
            record(false);
            return;
        }
        detail::correct_estimate(est_, [this, pos_meas, dt](SplitReal<T>& est) {
            const T delta = pos_meas - est;
            est += k_->kp * delta * dt;
            velocity_ += k_->ki * delta * dt;
        });
        meas_ = pos_meas;
        since_ = T{0};
        record(true);
    }

    /** @brief Returns the position [counts]: the last reading extrapolated by the velocity since it was taken, or the loop's own estimate with InterpolatePosition. */
    [[nodiscard]] constexpr SplitReal<T> position() const {
        if (k_->interpolate) {
            return est_;
        }
        return meas_ + (velocity_ * since_);
    }

    /** @brief Returns the smoothed velocity [counts/s]. */
    [[nodiscard]] constexpr T velocity() const { return velocity_; }

    // ---- state --------------------------------------------------------------------------

    /** @brief Restarts the tracker from the design's InitialEstimate, or from 0 where it gave none. */
    constexpr void reset() { static_cast<void>(reset(k_->x0)); } // a design refuses a start that is not finite

    /**
     * @brief Restarts the tracker from a position [counts] and a velocity [counts/s].
     *
     * @param x0 The position, then the velocity.
     * @return True when the tracker restarted. False, with nothing changed, for an entry that is not finite.
     */
    [[nodiscard]] constexpr bool reset(const ColVec<2, T>& x0) { return reset(SplitReal<T>{x0[0]}, x0[1]); }

    /**
     * @brief Restarts the tracker from an exact position, such as one after homing, and a velocity.
     *
     * @param pos   The position [counts].
     * @param velocity The velocity [counts/s].
     * @return True when the tracker restarted. False, with nothing changed, for a value that is not finite.
     */
    [[nodiscard]] constexpr bool reset(const SplitReal<T>& pos, T velocity) {
        if (!damp::isfinite(pos.frac) || !damp::isfinite(velocity)) {
            return false;
        }
        meas_ = pos;
        est_ = pos;
        velocity_ = velocity;
        since_ = T{0};
        last_status_ = UpdateStatus::ok;
        return true;
    }

    /** @brief Returns true when the tracker was built from a successful design. */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /**
     * @brief Returns whether the last update took its reading (`ok`) or refused it (`refused`).
     *
     * A `predict` that refuses its dt sets `refused` too, until the next update.
     */
    constexpr UpdateStatus last_status() const { return last_status_; }

    // ---- gains --------------------------------------------------------------------------

    /** @brief Returns the bandwidth in force. */
    [[nodiscard]] constexpr design::EncoderTrackerSpec<T> gains() const { return {.bandwidth = k_->bandwidth}; }

    /**
     * @brief Changes the loop's bandwidth, with the position, the velocity, and the state reset() returns to kept.
     *
     * The gains kₚ and kᵢ are computed again from it.
     *
     * @param spec The new bandwidth.
     * @return True when it is in force. False, with nothing changed, on a tracker that is not valid() or for a
     *         bandwidth that `design::encoder_tracker` would refuse at the design's Ts.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::EncoderTrackerSpec<T>& spec)
        requires kHeld
    {
        const auto set = detail::tracker_gain_set<Store::Set::checked>(spec.bandwidth, k_->Ts, k_->interpolate, k_->x0);
        if (!valid_ || !set) {
            return false;
        }
        k_.set = *set;
        return true;
    }

    /**
     * @brief Installs another design, in any scalar, with the position and the velocity kept.
     *
     * It takes the bandwidth, whether `position()` interpolates, and the InitialEstimate that reset()
     * returns to. On a tracker that is not valid() it starts the tracker, as the constructor does.
     *
     * @param result The design, at the same Ts.
     * @return True when it is in force. False, with nothing changed, for a failed design, one for another
     *         `sample_time()`, or one that this scalar cannot hold.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::EncoderTrackerResult<U>& result) {
        const auto design = damp::as<T>(result);
        if (!detail::install_redesign(*this, design)) {
            return false;
        }
        k_.set.interpolate = design.interpolate_position;
        k_.set.x0 = design.x0;
        return true;
    }

    /** @brief Returns the period between readings that the design was made for [s]. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }

private:
    // ---- the tick -----------------------------------------------------------------------

    /** @brief Keep an update's outcome, or a predict's refusal, for last_status(). */
    constexpr void record(bool taken) { last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused; }
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
EncoderTracker(const design::EncoderTrackerResult<T>&) -> EncoderTracker<T>;

namespace detail {

/** @brief An encoder tracker's design deploys as EncoderTracker; ::Tunable's set_gains retunes the loop's bandwidth, the state kept. */
template<typename U>
struct law_family<design::EncoderTrackerResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = EncoderTracker<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return tracker_gain_set<Checked::where_declared>(
            static_cast<T>(Res.gains.bandwidth), static_cast<T>(Res.Ts), Res.interpolate_position, damp::as<T>(Res.x0)
        );
    }
};

} // namespace detail

} // namespace damp
