// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/encoder/tracker.hpp
 * @brief Tracks an encoder's position and smoothed speed from absolute counts:
 *        design::encoder_tracker → EncoderTrackerResult → EncoderTracker
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kTracker = design::encoder_tracker({.natural_frequency = 1000.0}, kTs);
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
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/law.hpp"                        // IWYU pragma: export
#include "damp/math/math.hpp"
#include "damp/math/split_real.hpp"
#include "damp/matrix/colvec.hpp"

namespace damp {

namespace design {

/**
 * @struct EncoderTrackerSpec
 * @brief Sets an encoder tracking loop by its natural frequency, critically damped.
 *
 * Pass it to `design::encoder_tracker`. `EncoderTracker::gains()` and `set_gains()` read and retune
 * it at run time. The loop is critically damped, so ωn is also its double pole, at s = −ωn. It is not
 * a −3 dB bandwidth: the speed estimate's is about 0.64·ωn, and the position estimate's about 2.5·ωn.
 * ODrive calls the same number the encoder PLL's bandwidth.
 *
 * @tparam T Scalar type (deduced from natural_frequency when the type is named)
 */
template<typename T = double>
struct EncoderTrackerSpec {
    T natural_frequency{}; ///< Tracking loop's natural frequency ωn, its double pole [rad/s], finite and > 0 (larger is faster and noisier)

    /** @brief The same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr EncoderTrackerSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct InterpolatePosition
 * @brief Makes an encoder tracker's position() return the loop's sub-count estimate, in place of the
 *        last reading extrapolated by the speed.
 *
 * The estimate moves smoothly within a count instead of in one-count steps. Use it for a position
 * loop whose gain turns a one-count step into too much torque ripple. The estimate lags the shaft by
 * @f$a / \omega_{bw}^2@f$ while the shaft accelerates at @f$a@f$, with @f$\omega_{bw}@f$ the loop's
 * bandwidth (`EncoderTrackerSpec`). Without this option, `position()` is the
 * last reading plus the speed estimate times the time since that reading.
 */
struct InterpolatePosition {
    using option_kind = kind::InterpolatePosition; ///< Design option kind
};

/**
 * @brief Design result for an encoder tracking loop: its natural frequency, its gains kₚ and kᵢ, its period,
 *        its starting state, whether it interpolates position, and whether and why it failed.
 */
template<typename T = double>
struct [[nodiscard]] EncoderTrackerResult {
    EncoderTrackerSpec<T> gains{};                     ///< Loop natural frequency ωn
    T                     kp{};                        ///< Position correction gain 2·ωn [1/s]
    T                     ki{};                        ///< Speed correction gain ωn² [1/s²]
    T                     Ts{};                        ///< Period between readings, at which the loop is certified stable [s]
    ColVec<2, T>          x0{};                        ///< Initial state [position (counts), speed (counts/s)] from InitialEstimate (0 if omitted)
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

/**
 * @brief Whether the loop at ω_n is Schur stable with a reading every `Ts`: x = ω_n·Ts below
 *        2√2 − 2 ≈ 0.83
 *
 * Predict, then update, every Ts: the error [e_p; e_ω] runs on [[1 − 2x, (1 − 2x)·Ts], [−x²/Ts,
 * 1 − x²]], whose characteristic polynomial is z² − (2 − 2x − x²) z + (1 − 2x). Jury's test: P(1) = x²
 * > 0, |1 − 2x| < 1 for 0 < x < 1, and P(−1) = 4 − 4x − x² > 0 for x < 2√2 − 2.
 */
template<typename T>
[[nodiscard]] constexpr bool tracker_loop_stable(T natural_frequency, T Ts) {
    const T x = natural_frequency * Ts;
    return damp::finite_positive(x) && ((T{4} - (T{4} * x)) - (x * x)) > T{0};
}

/** @brief An EncoderTracker's loop: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<typename T, Checked C = Checked::at_run_time>
struct TrackerGainSet {
    static constexpr Checked checked = C; ///< Where its design is checked: where_declared for a `constexpr` design's Law, whose valid() is true

    T            natural_frequency{}; ///< [rad/s] ω_n
    T            kp{};                ///< The speed loop's proportional gain, 2ω_n
    T            ki{};                ///< Its integral gain, ω_n²
    T            Ts{};                ///< [s] The design's reading period, for set_gains
    bool         interpolate{false};  ///< position() returns the loop's estimate
    ColVec<2, T> x0{};                ///< The design's starting state, position [counts] then speed [counts/s], that reset() returns to
};

/** @brief The loop at @p natural_frequency with a reading every @p Ts, starting from @p x0, or nullopt for an ω_n that is not finite and positive or where it is unstable (tracker_loop_stable). */
template<Checked C = Checked::at_run_time, typename T>
[[nodiscard]] constexpr damp::optional<TrackerGainSet<T, C>> tracker_gain_set(T natural_frequency, T Ts, bool interpolate, const ColVec<2, T>& x0 = ColVec<2, T>{}) {
    if (!damp::finite_positive(natural_frequency) || !tracker_loop_stable(natural_frequency, Ts)) {
        return damp::nullopt;
    }
    return TrackerGainSet<T, C>{
        .natural_frequency = natural_frequency,
        .kp = T{2} * natural_frequency,
        .ki = natural_frequency * natural_frequency,
        .Ts = Ts,
        .interpolate = interpolate,
        .x0 = x0
    };
}

} // namespace detail

namespace design {

/** @brief The loop's stability under the designs' own detail: design::encoder_tracker certifies it as the tracker's set_gains does. */
namespace detail {

using ::damp::detail::tracker_loop_stable;

/** @brief The options design::encoder_tracker takes: the state it starts from, and whether position() interpolates. */
using encoder_tracker_options = option_set<kind::InitialEstimate, kind::InterpolatePosition>;

} // namespace detail

/**
 * @brief Designs an encoder PLL's gains from its natural frequency, and certifies the loop stable at the
 *        period between readings.
 *
 * Designs an encoder tracker, which gives position and smoothed speed from absolute counts. Speed
 * comes from a second-order tracking loop on the reading, the encoder PLL, critically damped at its
 * natural frequency. Position is the last reading, extrapolated by the speed estimate between readings, or
 * the loop's own estimate with `InterpolatePosition`. Deploy the result as
 * `EncoderTracker tracker{res.as<float>()}` or `Law<kRes, float>`. Call `tracker.predict(dt)` each
 * tick, with dt the time since the last tick, and `tracker.update(counts, dt)` on a reading, with dt
 * the time since the last reading.
 *
 * The gains are @f$k_p = 2\omega_n@f$ and @f$k_i = \omega_n^2@f$. The loop is type 2, so it has
 * no lag at constant speed. The speed estimate is the shaft speed through
 * @f$\omega_n^2 / (s + \omega_n)^2@f$, a delay of about @f$2 / \omega_n@f$. Run once per
 * reading at `Ts`, the loop is stable while @f$\omega_n T_s < 2\sqrt{2} - 2 \approx 0.83@f$. A
 * natural frequency of at most 0.5/Ts keeps it well damped.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kTracker = design::encoder_tracker({.natural_frequency = 1000.0}, kTs);
 * // EncoderTracker<float>; a failed design does not compile
 * static constinit EncoderTracker tracker{kTracker.as<float>()};
 * // each tick, dt after the last: tracker.predict(dt);
 * // on a reading, dt_read after the last: tracker.update(counts, dt_read);
 * @endcode
 *
 * @param spec Tracking-loop natural frequency ωn [rad/s].
 * @param Ts Period between encoder readings [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref EncoderTrackerResult) holding kₚ, kᵢ, the starting state, and status.
 *
 * @par Options
 * - `InitialEstimate`: two entries, the state the tracker starts from: its position in counts, then
 *   its speed in counts/s, which `reset()` with no argument returns to. Another number of entries
 *   does not compile.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `natural_frequency` is not finite and positive, or an `InitialEstimate` entry is
 *   not finite.
 * - `not_stabilizable`: the loop is unstable at this natural frequency, `ω_n·Ts ≥ 2√2 − 2`.
 *
 * @par Algorithm
 * The tracker predicts, then updates, every Ts. With `x = ω_n·Ts`, the error in position and speed
 * evolves by
 * @f[
 *   \begin{bmatrix} 1 - 2x & (1 - 2x) T_s \\ -x^2/T_s & 1 - x^2 \end{bmatrix},
 * @f]
 * whose characteristic polynomial is @f$P(z) = z^2 - (2 - 2x - x^2) z + (1 - 2x)@f$. Jury's test
 * gives three conditions: @f$P(1) = x^2 > 0@f$, which always holds, @f$|1 - 2x| < 1@f$, which holds
 * for @f$0 < x < 1@f$, and @f$P(-1) = 4 - 4x - x^2 > 0@f$, which holds for
 * @f$x < 2\sqrt{2} - 2@f$. The last is the tightest.
 *
 * @see ODrive's encoder PLL (fw-v0.5.6): the same gains; it refuses Ts·kₚ ≥ 1.
 */
template<typename T, typename... Opts>
    requires damp::floating_point<T>
constexpr EncoderTrackerResult<T> encoder_tracker(const EncoderTrackerSpec<T>& spec, T Ts, const Opts&... opts) {
    detail::encoder_tracker_options::check<Opts...>();
    using Result = EncoderTrackerResult<T>;
    using Given = detail::option_t<kind::InitialEstimate, InitialEstimate<2, T>, Opts...>;
    static_assert(Given::parameters == 2, "An encoder tracker starts from two states: InitialEstimate{{position_counts, speed_counts_per_s}}.");
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    ColVec<2, T> x0{};
    if constexpr (Given::parameters == 2) {
        const auto o = detail::option<kind::InitialEstimate>(InitialEstimate<2, T>{}, opts...);
        x0 = ColVec<2, T>{static_cast<T>(o.values[0]), static_cast<T>(o.values[1])};
    }
    if (!damp::finite_positive(spec.natural_frequency) || !damp::isfinite(x0(0)) || !damp::isfinite(x0(1))) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    if (!detail::tracker_loop_stable(spec.natural_frequency, Ts)) {
        return detail::refused<Result>(DesignStatus::not_stabilizable);
    }
    Result out{
        .gains = spec,
        .kp = T{2} * spec.natural_frequency,
        .ki = spec.natural_frequency * spec.natural_frequency,
        .Ts = Ts,
        .x0 = x0,
        .interpolate_position = detail::option_count<kind::InterpolatePosition, Opts...> > 0,
    };
    return detail::set_status(out, DesignStatus::ok);
}

} // namespace design

/**
 * @brief Tracks an encoder's position and smoothed speed from absolute counts.
 *
 * Call `predict(dt)` every control tick, and `update(counts, dt)` when a reading arrives, with `dt` the
 * time since the previous reading. `position()` and `omega()` read the estimate at any time.
 *
 * The position is the last reading, extrapolated by the speed estimate between readings,
 * @f$ \theta = \theta_{meas} + \omega\,t_{since} @f$. The speed comes from a second-order
 * tracking loop (the encoder PLL) on the reading, critically damped at the design's @f$\omega_n@f$:
 * @f$ k_p = 2\omega_n @f$, @f$ k_i = \omega_n^2 @f$. Choose @f$\omega_n@f$ above the bandwidth
 * of the speed loop by the usual cascade ratio, and at most 0.5/Ts. The design refuses
 * @f$\omega_n T_s \ge 0.83@f$, where the loop is unstable.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kTracker = design::encoder_tracker({.natural_frequency = 1000.0}, kTs);
 * static constinit EncoderTracker tracker{kTracker.as<float>()};
 * // each control tick, dt after the last one:
 * tracker.predict(dt);
 * // on a reading, dt_reading after the last one:
 * tracker.update(counts, dt_reading);
 * const float speed = tracker.omega(); // counts/s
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

    SplitReal<T> meas_{};      ///< [counts] last reading
    SplitReal<T> est_{};       ///< [counts] velocity loop's internal position estimate
    T            omega_{T{0}}; ///< [counts/s] smoothed speed
    T            since_{T{0}}; ///< [s] time since the last reading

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
    constexpr EncoderTracker(const design::EncoderTrackerResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : meas_(design.x0(0)),
          est_(meas_),
          omega_(design.x0(1)),
          valid_(detail::design_runs(design.success, design.status, detail::tracker_gain_set(design.gains.natural_frequency, design.Ts, design.interpolate_position).has_value())) {
        if constexpr (kHeld) {
            k_.set = {
                .natural_frequency = design.gains.natural_frequency,
                .kp = design.kp,
                .ki = design.ki,
                .Ts = design.Ts,
                .interpolate = design.interpolate_position,
                .x0 = design.x0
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
        est_ += omega_ * dt;
        since_ += dt;
    }

    /**
     * @brief Takes an absolute reading and corrects the position and the speed with it.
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
            omega_ += k_->ki * delta * dt;
        });
        meas_ = pos_meas;
        since_ = T{0};
        record(true);
    }

    /** @brief Returns the position [counts]: the last reading extrapolated by the speed since it was taken, or the loop's own estimate with InterpolatePosition. */
    [[nodiscard]] constexpr SplitReal<T> position() const {
        if (k_->interpolate) {
            return est_;
        }
        return meas_ + (omega_ * since_);
    }

    /** @brief Returns the smoothed speed [counts/s]. */
    [[nodiscard]] constexpr T omega() const { return omega_; }

    // ---- state --------------------------------------------------------------------------

    /** @brief Restarts the tracker from the design's InitialEstimate, or from 0 where it gave none. */
    constexpr void reset() { reset(k_->x0); }

    /**
     * @brief Restarts the tracker from a position [counts] and a speed [counts/s].
     *
     * @param x0 The position, then the speed.
     */
    constexpr void reset(const ColVec<2, T>& x0) { reset(SplitReal<T>{x0[0]}, x0[1]); }

    /** @brief Restarts the tracker from an exact position [counts], such as one after homing, and a speed [counts/s]. */
    constexpr void reset(const SplitReal<T>& pos, T omega) {
        meas_ = pos;
        est_ = pos;
        omega_ = omega;
        since_ = T{0};
        last_status_ = UpdateStatus::ok;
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

    /** @brief Returns the natural frequency in force. */
    [[nodiscard]] constexpr design::EncoderTrackerSpec<T> gains() const { return {.natural_frequency = k_->natural_frequency}; }

    /**
     * @brief Changes the loop's natural frequency, with the position, the speed, and the state reset() returns to kept.
     *
     * The gains kₚ and kᵢ are computed again from it.
     *
     * @param spec The new natural frequency.
     * @return True when it is in force. False, with nothing changed, on a tracker that is not valid() or for a
     *         natural frequency that `design::encoder_tracker` would refuse at the design's Ts.
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::EncoderTrackerSpec<T>& spec)
        requires kHeld
    {
        const auto set = detail::tracker_gain_set<Store::Set::checked>(spec.natural_frequency, k_->Ts, k_->interpolate, k_->x0);
        if (!valid_ || !set) {
            return false;
        }
        k_.set = *set;
        return true;
    }

    /**
     * @brief Installs another design, in any scalar, with the position and the speed kept.
     *
     * It takes the natural frequency, whether `position()` interpolates, and the InitialEstimate that reset()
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

/** @brief An encoder tracker's design deploys as EncoderTracker; ::Tunable's set_gains retunes the loop's natural frequency, the state kept. */
template<typename U>
struct law_family<design::EncoderTrackerResult<U>> : gain_set_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = EncoderTracker<T, Gains>; ///< The runtime on a gain store
    /** @brief The design's set. */
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return tracker_gain_set<Checked::where_declared>(
            static_cast<T>(Res.gains.natural_frequency), static_cast<T>(Res.Ts), Res.interpolate_position, damp::as<T>(Res.x0)
        );
    }
};

} // namespace detail

} // namespace damp
