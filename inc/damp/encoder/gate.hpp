// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file damp/encoder/gate.hpp
 * @brief Rejects bad encoder readings before they reach an EncoderTracker.
 *
 * EncoderTracker is the core algorithm and assumes good readings. EncoderGate decides
 * which readings are good: it drops readings the interface flags as bad (CRC, frame
 * error) or that are not finite, drops jumps further from the prediction than the axis
 * can move, raises a stale fault when no reading has been accepted for too long, and
 * re-locks onto a new position once it has held for a few consecutive readings. A
 * dropped reading never reaches the tracker.
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/encoder/tracker.hpp" // EncoderTracker
#include "damp/math/math.hpp"       // damp::abs, damp::isfinite
#include "damp/math/split_real.hpp" // SplitReal

namespace damp {

/** @brief Says what an EncoderGate did with a reading. */
enum class [[nodiscard]] EncoderVerdict : uint8_t {
    Accepted, ///< The reading agrees with the prediction. Pass it to the tracker.
    Invalid,  ///< The interface flagged the reading (CRC, frame), or it is not finite. Drop it.
    Jump,     ///< The reading is further from the prediction than the axis can move. Drop it.
    Resync,   ///< A new position has held for `resync_count` readings. Restart the tracker there.
};

/**
 * @brief Sets how far a reading may be from the prediction, and when an EncoderGate reports a fault or locks onto a new position.
 *
 * Positions are in counts, as the tracker's.
 *
 * @tparam T Scalar type.
 */
template<typename T = float>
struct EncoderGateSpec {
    /**
     * @brief Sets the deviation from the prediction that is always allowed [counts]: quantization,
     *        noise, and the error of the velocity estimate over a reading interval. A value that is
     *        not positive (0 is the default) or not finite turns the jump check off.
     */
    T tolerance{T{0}};
    /**
     * @brief Sets the largest acceleration of the axis [counts/s²]. The window widens by ½·a·t²
     *        with the time t since the last accepted reading, so it opens across dropped readings.
     *        A value that is not positive (0 is the default) or not finite does not widen it.
     */
    T max_accel{T{0}};
    /**
     * @brief Sets the longest time without an accepted reading [s] (default 0.01). Past it the gate
     *        raises the stale fault and unlocks. A value that is not positive or not finite turns
     *        the fault off.
     */
    T stale_time{static_cast<T>(0.01)};
    /**
     * @brief Sets how many readings in a row, each consistent with the last, confirm a new position
     *        (default 4): at start-up, after a jump that persists, and after the stale fault. 1
     *        takes the first reading.
     */
    uint16_t resync_count{4};

    /** @brief Converts the spec to scalar type U. */
    template<typename U>
    [[nodiscard]] constexpr EncoderGateSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Checks encoder readings before they reach the tracker, and drops the bad ones.
 *
 * Call `update(tracker, reading, dt, valid)` once per expected reading, with `dt` the time since the
 * previous call. Pass `valid = false` when the frame failed its CRC or did not arrive, so that the time
 * still counts towards the stale fault. Each reading is compared with the prediction
 * @f$\hat p = p_{last} + \omega t@f$ from the last accepted reading, with @f$t@f$ the time since it and
 * @f$\omega@f$ the tracker's velocity estimate:
 * @f[
 *   |p - \hat p| \le \text{tolerance} + \tfrac12\,a_{max}\,t^2 .
 * @f]
 *
 * - Accepted: the reading is inside the window, and updates the tracker.
 * - Invalid or Jump: the reading is dropped. A jump starts or extends a candidate track, a run of
 *   readings that agree with each other under the same window and velocity.
 * - Resync: a candidate track reached `EncoderGateSpec::resync_count` readings, so the position did move
 *   (a slipped count, or an encoder set to a new zero). The tracker restarts at the reading with its velocity
 *   kept.
 *
 * The gate starts unlocked and locks with a Resync, so the first readings are confirmed too, and report
 * Jump until then. When no reading has been accepted for `EncoderGateSpec::stale_time`, `stale()` is true
 * and the gate unlocks. The fault clears at the next Resync.
 *
 * Put the gate before anything that keeps a state: a PhaseUnwrapper would count a bad reading as a turn.
 * For a single-turn sensor, first place the reading on the turn nearest the prediction.
 *
 * @code
 * EncoderGate<float> gate{{.tolerance = 4.0F, .max_accel = 2e9F, .stale_time = 1e-3F}};
 * // each encoder frame:
 * gate.update(tracker, SplitReal<float>{count, 0.0F}, dt, crc_ok);
 * if (gate.stale()) { fault(); }
 * @endcode
 *
 * @tparam T Scalar type.
 */
template<typename T = float>
class EncoderGate {
    static constexpr T max_time = static_cast<T>(1e6); ///< [s] time accumulators saturate here (finite window)

    // ---- members ------------------------------------------------------------------------

    EncoderGateSpec<T> spec_{};           ///< The jump check's tolerance and acceleration, the readings a Resync confirms, and the stale time
    SplitReal<T>       last_{};           ///< [counts] last accepted reading
    SplitReal<T>       cand_{};           ///< [counts] latest reading of the candidate track
    T                  since_{T{0}};      ///< [s] since the last accepted reading
    T                  cand_since_{T{0}}; ///< [s] since the latest candidate reading
    T                  interval_{T{0}};   ///< [s] between the last two accepted readings
    uint16_t           candidates_{0};    ///< length of the candidate track
    bool               locked_{false};    ///< a position is confirmed
    bool               stale_{false};     ///< no reading accepted for stale_time

public:
    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a gate with the default spec, whose jump check is off. */
    constexpr EncoderGate() noexcept = default;
    /** @brief Constructs an unlocked gate from its spec. */
    constexpr explicit EncoderGate(const EncoderGateSpec<T>& spec) noexcept : spec_(spec) {
        // Once here, so the tick tests a finite value: a non-finite limit is off, as one ≤ 0 is.
        if (!damp::isfinite(spec_.max_accel)) {
            spec_.max_accel = T{0};
        }
        if (!damp::isfinite(spec_.stale_time)) {
            spec_.stale_time = T{0};
        }
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Judges a reading against a velocity estimate you give, without a tracker.
     *
     * Use it with an estimator other than EncoderTracker. On Accepted, pass the reading to the estimator with
     * `interval()` as its dt. On Resync, restart the estimator at the reading and keep its velocity, since an
     * offset in position leaves the velocity as it was.
     *
     * @param reading Absolute position [counts].
     * @param velocity   Velocity estimate the prediction uses [counts/s]. One that is not finite is taken as 0.
     * @param dt      Time since the previous call [s]. One that is negative or not finite is taken as 0.
     * @param valid   False when the interface flags the frame as bad (CRC, timeout).
     * @return The verdict on the reading.
     */
    constexpr EncoderVerdict check(const SplitReal<T>& reading, T velocity, T dt, bool valid = true) {
        const T step = (damp::isfinite(dt) && dt > T{0}) ? dt : T{0};
        const T w = damp::isfinite(velocity) ? velocity : T{0};
        since_ = saturated(since_ + step);
        cand_since_ = saturated(cand_since_ + step);
        if (spec_.stale_time > T{0} && since_ > spec_.stale_time) {
            stale_ = true;
            locked_ = false;
        }
        if (!valid || !damp::isfinite(reading.frac)) {
            return EncoderVerdict::Invalid;
        }
        if (locked_ && within(reading - (last_ + (w * since_)), since_)) {
            interval_ = since_;
            last_ = reading;
            since_ = T{0};
            candidates_ = 0;
            return EncoderVerdict::Accepted;
        }
        return candidate(reading, w);
    }

    /**
     * @brief Judges a reading against the tracker's velocity and passes it to the tracker when it is good.
     *
     * An accepted reading updates the tracker, a Resync restarts it at the reading with its velocity, and a
     * dropped reading does not reach it. Call the tracker's `predict` yourself.
     *
     * @param tracker Tracker that takes the readings.
     * @param reading Absolute position [counts].
     * @param dt      Time since the previous call [s].
     * @param valid   False when the interface flags the frame as bad (CRC, timeout).
     * @return The verdict on the reading, as `check` gives it.
     */
    constexpr EncoderVerdict update(EncoderTracker<T>& tracker, const SplitReal<T>& reading, T dt, bool valid = true) {
        const EncoderVerdict v = check(reading, tracker.velocity(), dt, valid);
        if (v == EncoderVerdict::Accepted) {
            tracker.update(reading, interval_); // refused only on a reading or interval that is not finite, which the gate does not accept
        } else if (v == EncoderVerdict::Resync) {
            static_cast<void>(tracker.reset(reading, tracker.velocity())); // the gate took the reading as finite, and the velocity is the tracker's own
        }
        return v;
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns true when a position is confirmed and readings are being accepted. */
    [[nodiscard]] constexpr bool locked() const { return locked_; }
    /** @brief Returns the stale fault: no reading was accepted for `stale_time`. It clears at the next Resync. */
    [[nodiscard]] constexpr bool stale() const { return stale_; }
    /** @brief Returns the time between the last two accepted readings [s], which is the tracker's dt, or 0 after a Resync. */
    [[nodiscard]] constexpr T interval() const { return interval_; }
    /** @brief Returns the last accepted reading [counts]. */
    [[nodiscard]] constexpr const SplitReal<T>& last() const { return last_; }

    /** @brief Forgets the position and the fault; the gate is unlocked, and the next readings must confirm a position. */
    constexpr void reset() {
        last_ = {};
        cand_ = {};
        since_ = T{0};
        cand_since_ = T{0};
        interval_ = T{0};
        candidates_ = 0;
        locked_ = false;
        stale_ = false;
    }

private:
    // ---- the tick -----------------------------------------------------------------------

    [[nodiscard]] static constexpr T saturated(T t) { return (t < max_time) ? t : max_time; }

    /** @brief Inside the window after @p t seconds? Off when tolerance ≤ 0 or not finite. */
    [[nodiscard]] constexpr bool within(T deviation, T t) const {
        if (!damp::finite_positive(spec_.tolerance)) {
            return true;
        }
        const T accel = (spec_.max_accel > T{0}) ? spec_.max_accel : T{0};
        return damp::abs(deviation) <= spec_.tolerance + (static_cast<T>(0.5) * accel * t * t);
    }

    /** @brief Extend (or start) the candidate track with a reading the locked window did not take. */
    constexpr EncoderVerdict candidate(const SplitReal<T>& reading, T w) {
        const bool extends = candidates_ > 0 && within(reading - (cand_ + (w * cand_since_)), cand_since_);
        candidates_ = extends ? static_cast<uint16_t>(candidates_ + 1U) : uint16_t{1};
        cand_ = reading;
        cand_since_ = T{0};
        if (candidates_ < spec_.resync_count) {
            return EncoderVerdict::Jump;
        }
        last_ = reading;
        interval_ = T{0};
        since_ = T{0};
        candidates_ = 0;
        locked_ = true;
        stale_ = false;
        return EncoderVerdict::Resync;
    }
};

} // namespace damp
