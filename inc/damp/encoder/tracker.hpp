// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/encoder/tracker.hpp
 * @brief Encoder position (exact) and speed (smoothed) from absolute counts:
 *        design::encoder_tracker → EncoderTrackerResult → EncoderTracker
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kTracker = design::encoder_tracker({.bandwidth = 1000.0}, kTs);
 * static constinit EncoderTracker tracker{kTracker.as<float>()}; // EncoderTracker<float>; a failed design does not compile
 * // each tick: tracker.predict(Ts); on a reading: tracker.update(counts, dt);
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/law.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/sqrt_covariance.hpp" // UpdateStatus
#include "damp/math/math.hpp"
#include "damp/math/split_real.hpp"
#include "damp/matrix/colvec.hpp"

namespace damp {

namespace design {

/**
 * @struct EncoderTrackerSpec
 * @brief Sets an encoder tracking loop by its bandwidth.
 *
 * Pass it to `design::encoder_tracker`. `EncoderTracker::gains()` and `set_gains()` read and retune
 * it at run time.
 *
 * @tparam T Scalar type (deduced from bandwidth when the type is named)
 */
template<typename T = double>
struct EncoderTrackerSpec {
    T bandwidth{}; ///< Tracking loop's double pole ωbw [rad/s], finite and > 0 (critically damped; larger is faster and noisier)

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
 * @f$a / k_i@f$ while the shaft accelerates at @f$a@f$. Without this option, `position()` is the
 * last reading plus the speed estimate times the time since that reading.
 */
struct InterpolatePosition {
    using option_kind = kind::InterpolatePosition; ///< Design option kind
};

/**
 * @brief Design result for an encoder tracking loop: its bandwidth, its gains kₚ and kᵢ, its period,
 *        its starting state, whether it interpolates position, and whether and why it failed.
 */
template<typename T = double>
struct [[nodiscard]] EncoderTrackerResult {
    EncoderTrackerSpec<T> gains{};                                 ///< Loop bandwidth ωbw
    T                     kp{};                                    ///< Position correction gain 2·ωbw [1/s]
    T                     ki{};                                    ///< Speed correction gain ωbw² [1/s²]
    T                     Ts{};                                    ///< Period between readings, at which the loop is certified stable [s]
    ColVec<2, T>          x0{};                                    ///< Initial state [position (counts), speed (counts/s)] from InitialEstimate (0 if omitted)
    bool                  interpolate_position{false};             ///< True when InterpolatePosition was passed
    bool                  success{false};                          ///< True when status == DesignStatus::ok
    DesignStatus          status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same design in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr EncoderTrackerResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

} // namespace design

namespace detail {

/**
 * @brief Whether the loop at ω_bw is Schur stable with a reading every `Ts`: x = ω_bw·Ts below
 *        2√2 − 2 ≈ 0.83
 *
 * Predict, then update, every Ts: the error [e_p; e_ω] runs on [[1 − 2x, (1 − 2x)·Ts], [−x²/Ts,
 * 1 − x²]], whose characteristic polynomial is z² − (2 − 2x − x²) z + (1 − 2x). Jury's test: P(1) = x²
 * > 0, |1 − 2x| < 1 for 0 < x < 1, and P(−1) = 4 − 4x − x² > 0 for x < 2√2 − 2.
 */
template<typename T>
[[nodiscard]] constexpr bool tracker_loop_stable(T bandwidth, T Ts) {
    const T x = bandwidth * Ts;
    return damp::finite_positive(x) && ((T{4} - (T{4} * x)) - (x * x)) > T{0};
}

/** @brief An EncoderTracker's loop: the members it holds, or the constants of a `constexpr` design's Law<kRes, T>. */
template<typename T, bool Checked = false>
struct TrackerGainSet {
    static constexpr bool checked = Checked; ///< A `constexpr` design's, checked where its Law is declared: valid() is true

    T    bandwidth{};        ///< [rad/s] ω_bw
    T    kp{};               ///< The speed loop's proportional gain, 2ω_bw
    T    ki{};               ///< Its integral gain, ω_bw²
    T    Ts{};               ///< [s] The design's reading period, for set_gains
    bool interpolate{false}; ///< position() returns the loop's estimate
};

/** @brief The loop at @p bandwidth with a reading every @p Ts, or nullopt for an ω_bw that is not finite and positive or where it is unstable (tracker_loop_stable). */
template<bool Checked = false, typename T>
[[nodiscard]] constexpr damp::optional<TrackerGainSet<T, Checked>> tracker_gain_set(T bandwidth, T Ts, bool interpolate) {
    if (!damp::finite_positive(bandwidth) || !tracker_loop_stable(bandwidth, Ts)) {
        return damp::nullopt;
    }
    return TrackerGainSet<T, Checked>{.bandwidth = bandwidth, .kp = T{2} * bandwidth, .ki = bandwidth * bandwidth, .Ts = Ts, .interpolate = interpolate};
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
 * @brief Designs an encoder PLL's gains from its bandwidth, and certifies the loop stable at the
 *        period between readings.
 *
 * Designs an encoder tracker, which gives position and smoothed speed from absolute counts. Speed
 * comes from a second-order tracking loop on the reading, the encoder PLL, critically damped at its
 * bandwidth. Position is the last reading, extrapolated by the speed estimate between readings, or
 * the loop's own estimate with `InterpolatePosition`. Deploy the result as
 * `EncoderTracker tracker{res.as<float>()}` or `Law<kRes, float>`. Call `tracker.predict(Ts)` each
 * tick, and `tracker.update(counts, dt)` on a reading.
 *
 * The gains are @f$k_p = 2\omega_{bw}@f$ and @f$k_i = \omega_{bw}^2@f$. The loop is type 2, so it has
 * no lag at constant speed. The speed estimate is the shaft speed through
 * @f$\omega_{bw}^2 / (s + \omega_{bw})^2@f$, a delay of about @f$2 / \omega_{bw}@f$. Run once per
 * reading at `Ts`, the loop is stable while @f$\omega_{bw} T_s < 2\sqrt{2} - 2 \approx 0.83@f$. A
 * bandwidth of at most 0.5/Ts keeps it well damped.
 *
 * @code
 * constexpr double kTs = 1e-4;
 * constexpr auto kTracker = design::encoder_tracker({.bandwidth = 1000.0}, kTs);
 * static constinit EncoderTracker tracker{kTracker.as<float>()}; // EncoderTracker<float>; a failed design does not compile
 * // each tick: tracker.predict(Ts); on a reading: tracker.update(counts, dt);
 * @endcode
 *
 * @param spec Tracking-loop bandwidth ωbw [rad/s].
 * @param Ts Period between encoder readings [s], finite and positive.
 * @param opts Trailing options, in any order, at most one of each kind.
 * @return Design result (@ref EncoderTrackerResult) holding kₚ, kᵢ, the starting state, and status.
 *
 * @par Options
 * - `InitialEstimate`: two entries, the state the tracker starts from: its position in counts, then
 *   its speed in counts/s. Another number of entries does not compile. `reset()` with no argument
 *   restarts from zeros, not from this state.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `invalid_parameter`: `bandwidth` is not finite and positive, or an `InitialEstimate` entry is
 *   not finite.
 * - `not_stabilizable`: the loop is unstable at this bandwidth, `ω_bw·Ts ≥ 2√2 − 2`.
 *
 * @par Algorithm
 * The tracker predicts, then updates, every Ts. With `x = ω_bw·Ts`, the error in position and speed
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
[[nodiscard]] constexpr EncoderTrackerResult<T> encoder_tracker(const EncoderTrackerSpec<T>& spec, T Ts, const Opts&... opts) {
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
    if (!damp::finite_positive(spec.bandwidth) || !damp::isfinite(x0(0)) || !damp::isfinite(x0(1))) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    if (!detail::tracker_loop_stable(spec.bandwidth, Ts)) {
        return detail::refused<Result>(DesignStatus::not_stabilizable);
    }
    Result out{
        .gains = spec,
        .kp = T{2} * spec.bandwidth,
        .ki = spec.bandwidth * spec.bandwidth,
        .Ts = Ts,
        .x0 = x0,
        .interpolate_position = detail::option_count<kind::InterpolatePosition, Opts...> > 0,
    };
    return detail::set_status(out, DesignStatus::ok);
}

} // namespace design

/**
 * @brief Encoder position (exact) and speed (smoothed) from absolute counts, from
 *        design::encoder_tracker
 *
 * Position is the last reading, extrapolated by the speed estimate between readings:
 * @f$ \theta = \theta_{meas} + \omega\,t_{since} @f$. Speed comes from a second-order
 * tracking loop (the encoder PLL) on the reading, critically damped at the design's @f$\omega_{bw}@f$:
 * @f$ k_p = 2\omega_{bw} @f$, @f$ k_i = \omega_{bw}^2 @f$.
 *
 * Setting @f$\omega_{bw}@f$:
 * - a cascade ratio above the speed-loop bandwidth;
 * - at most 0.5/Ts when run once per tick (the design refuses @f$\omega_{bw} T_s \ge 0.83@f$, where
 *   the loop goes unstable).
 *
 * Readings are absolute counts in a SplitReal (sub-count resolution at any travel). Unwrap
 * single-turn readings (PhaseUnwrapper) and validate them (EncoderGate) upstream; convert to
 * turns outside (AxisPosition). A quadrature count n means the shaft is in [n, n + 1), so
 * either position carries a constant −½ count offset; a calibration taken through the same
 * tracker (encoder offset, homing) absorbs it.
 *
 * | Member | What it is |
 * | --- | --- |
 * | predict(dt) | advance by dt without a reading (every control tick): refused, nothing changed, on a failed design or a dt that is not finite or is negative (last_status() says so) |
 * | update(counts, dt) | one reading: refused, nothing changed, on a failed design, a reading that is not finite or a dt that is not finite or is negative (last_status() says so) |
 * | gains(), set_gains(spec) | the bandwidth in force (design::EncoderTrackerSpec), kₚ and kᵢ recomputed |
 *
 * A failed design does not compile when constant-evaluated, the error naming its status; at run
 * time valid() is false and every update is refused.
 *
 * @tparam T     Scalar type.
 * @tparam Gains Where the loop's gains live: void, the default, for members, or the constants of a
 *               `constexpr` design's Law<kRes, T> (detail::ConstantGainSet)
 */
template<typename T = float, typename Gains = void>
class EncoderTracker {
    using Store = detail::gain_store_t<Gains, detail::TrackerGainSet<T>>; ///< The gains' storage
    static constexpr bool kHeld = !Store::constant;                       ///< The gains are members: set_gains changes them

public:
    /** @brief A tracker with no design to run: not valid() until it is assigned one. */
    constexpr EncoderTracker() = default;

    /** @brief From a design result in another scalar: converts it with .as\<T\>() and builds from that. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr EncoderTracker(const design::EncoderTrackerResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : EncoderTracker(result.template as<T>()) {}

    /** @brief From its design. */
    constexpr EncoderTracker(const design::EncoderTrackerResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : meas_(design.x0(0)),
          est_(meas_),
          omega_(design.x0(1)),
          valid_(detail::design_runs(design.success, design.status, detail::tracker_gain_set(design.gains.bandwidth, design.Ts, design.interpolate_position).has_value())) {
        if constexpr (kHeld) {
            k_.set = {.bandwidth = design.gains.bandwidth, .kp = design.kp, .ki = design.ki, .Ts = design.Ts, .interpolate = design.interpolate_position};
        }
    }

    /** @brief The loop's bandwidth ω_bw in force. */
    [[nodiscard]] constexpr design::EncoderTrackerSpec<T> gains() const { return {.bandwidth = k_->bandwidth}; }

    /**
     * @brief Retune the loop's bandwidth: kₚ = 2ω_bw, kᵢ = ω_bw², the state kept
     * @return false, nothing changed, on a tracker that is not valid() or for an ω_bw design::encoder_tracker
     *         would refuse at the design's Ts
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    [[nodiscard]] constexpr bool set_gains(const design::EncoderTrackerSpec<T>& spec)
        requires kHeld
    {
        const auto set = detail::tracker_gain_set<Store::Set::checked>(spec.bandwidth, k_->Ts, k_->interpolate);
        if (!valid_ || !set) {
            return false;
        }
        k_.set = *set;
        return true;
    }

    /**
     * @brief Install another design, in any scalar: the bandwidth, and whether position() interpolates
     *
     * The position and the speed stay. It starts a runtime that is not valid(), as one built from the design.
     * @return false, nothing changed, for a failed design, one for another sample_time(), or one this scalar cannot hold
     * @note One context owns an estimator: call this between ticks, from the context that runs them (docs/guide.md, "Who owns a law").
     */
    template<typename U>
        requires kHeld
    [[nodiscard]] constexpr bool set_gains(const design::EncoderTrackerResult<U>& result) {
        if (!detail::install_redesign(*this, result.template as<T>())) {
            return false;
        }
        k_.set.interpolate = result.interpolate_position;
        return true;
    }

    /**
     * @brief Advance time by @p dt [s] without a reading (cheap; run every control tick)
     *
     * Refused, nothing changed, on a tracker that is not valid() or for a dt that is not finite or is
     * negative; last_status() says so until the next update.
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
     * @brief Take an absolute reading [counts]; @p dt [s] since the previous reading. The residual
     *        and the correction read one stored estimate (detail::correct_estimate).
     *
     * Refused (last_status()), nothing changed, on a failed design, a reading that is not finite
     * or a dt that is not finite or is negative. At a dt of 0 the reading is taken as the position
     * and corrects nothing.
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

    /** @return [counts] the last reading extrapolated by ω since it was taken, or the loop's estimate when interpolating */
    [[nodiscard]] constexpr SplitReal<T> position() const {
        if (k_->interpolate) {
            return est_;
        }
        return meas_ + (omega_ * since_);
    }

    /** @return [counts/s] smoothed speed */
    [[nodiscard]] constexpr T omega() const { return omega_; }

    /** @brief Restart from [position (counts), speed (counts/s)], zeros when left out (not the design's InitialEstimate). */
    constexpr void reset(const ColVec<2, T>& x0 = ColVec<2, T>{}) { reset(SplitReal<T>{x0[0]}, x0[1]); }

    /** @brief Restart from an absolute position [counts] (e.g. after homing) and speed [counts/s]. */
    constexpr void reset(const SplitReal<T>& pos, T omega) {
        meas_ = pos;
        est_ = pos;
        omega_ = omega;
        since_ = T{0};
        last_status_ = UpdateStatus::ok;
    }

    /** @brief [s] The period between readings the design was certified at. */
    [[nodiscard]] constexpr T sample_time() const { return k_->Ts; }
    /** @brief False when it was built from a failed design (or default-constructed). */
    [[nodiscard]] constexpr bool valid() const { return valid_; }
    /** @brief What the last update did: taken, or refused (nothing changed); refused too once predict refused its dt, until the next update. */
    [[nodiscard]] constexpr UpdateStatus last_status() const { return last_status_; }

private:
    /** @brief Keep an update's outcome, or a predict's refusal, for last_status(). */
    constexpr void record(bool taken) { last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused; }

    [[no_unique_address]] Store                                 k_{};                           ///< ω_bw, kₚ, kᵢ, the design's period and whether position() interpolates: members, or no storage on a `constexpr` design's Law<kRes, T>
    SplitReal<T>                                                meas_{};                        ///< [counts] last reading
    SplitReal<T>                                                est_{};                         ///< [counts] velocity loop's internal position estimate
    T                                                           omega_{T{0}};                   ///< [counts/s] smoothed speed
    T                                                           since_{T{0}};                   ///< [s] time since the last reading
    [[no_unique_address]] detail::Validity<Store::Set::checked> valid_{false};                  ///< Built from a successful design; always true, in no storage, on a `constexpr` design's Law and ::Tunable
    UpdateStatus                                                last_status_{UpdateStatus::ok}; ///< What the last update did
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
    [[nodiscard]] static constexpr auto gain_set() { return tracker_gain_set<true>(static_cast<T>(Res.gains.bandwidth), static_cast<T>(Res.Ts), Res.interpolate_position); }
};

} // namespace detail

} // namespace damp
