// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file prbs.hpp
 * @brief Generates a pseudo-random binary sequence (design::prbs and its generator PRBS).
 */


#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/math.hpp"

namespace damp {

namespace detail {

// Galois LFSR helpers for maximal-length PRBS (orders 2..16).

[[nodiscard]] constexpr uint32_t prbs_bit_mask(size_t order) {
    if (order == 0 || order >= 32) {
        return 0u;
    }
    return (uint32_t{1u} << static_cast<unsigned>(order)) - uint32_t{1u};
}

[[nodiscard]] constexpr uint32_t prbs_feedback_mask(size_t order) {
    switch (order) {
        case 2: return 0x3u;
        case 3: return 0x6u;
        case 4: return 0xCu;
        case 5: return 0x14u;
        case 6: return 0x30u;
        case 7: return 0x60u;
        case 8: return 0xB8u;
        case 9: return 0x110u;
        case 10: return 0x240u;
        case 11: return 0x500u;
        case 12: return 0xE08u;
        case 13: return 0x1C80u;
        case 14: return 0x3802u;
        case 15: return 0x6000u;
        case 16: return 0xD008u;
        default: return 0u;
    }
}

[[nodiscard]] constexpr uint32_t prbs_advance(uint32_t state, size_t order) {
    const uint32_t lsb = state & uint32_t{1u};
    state >>= 1u;
    if (lsb != 0u) {
        state ^= prbs_feedback_mask(order);
    }
    const uint32_t mask = prbs_bit_mask(order);
    state &= mask;
    if (state == 0u) {
        state = uint32_t{1u};
    }
    return state;
}

} // namespace detail

namespace design {

/** @brief The LFSR's masks under the designs' own detail: PRBSSpec checks a seed against them as the generator runs it. */
namespace detail {

using ::damp::detail::prbs_bit_mask;
using ::damp::detail::prbs_feedback_mask;

} // namespace detail

/**
 * @struct PRBSSpec
 * @brief Sets a pseudo-random binary sequence's two levels, its length, the time each chip lasts, and its seed.
 *
 * The command is `+amplitude` or `-amplitude` for each chip, one `clock_period` long. An order `n`
 * gives a sequence of @f$2^n - 1@f$ chips, so the test lasts @f$(2^n - 1)@f$ times `clock_period`.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct PRBSSpec {
    static constexpr size_t kMinOrder = 2;  ///< Smallest lfsr_order
    static constexpr size_t kMaxOrder = 16; ///< Largest lfsr_order

    T        amplitude{T{1}};                     ///< Level A of the command, which is +A or −A [units of u], finite and > 0 (default 1)
    size_t   lfsr_order{10};                      ///< Order n of the shift register, from 2 to 16 (default 10): 2ⁿ − 1 chips
    T        clock_period{static_cast<T>(0.001)}; ///< Time each chip lasts [s], finite and > 0 (default 1e-3)
    uint32_t seed{1u};                            ///< Start state of the shift register, its lfsr_order low bits not all 0 (default 1): another seed starts the same sequence elsewhere

    /** @brief Returns true when every field is in its range. */
    [[nodiscard]] constexpr bool valid() const {
        if (!damp::finite_positive(amplitude)) {
            return false;
        }
        if (!damp::finite_positive(clock_period)) {
            return false;
        }
        if (lfsr_order < kMinOrder || lfsr_order > kMaxOrder) {
            return false;
        }
        const uint32_t mask = detail::prbs_bit_mask(lfsr_order);
        if ((seed & mask) == 0u) {
            return false;
        }
        if (detail::prbs_feedback_mask(lfsr_order) == 0u) {
            return false;
        }
        return true;
    }

    /** @brief Returns the same spec in another scalar. */
    template<typename U>
    [[nodiscard]] constexpr PRBSSpec<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct PRBSResult
 * @brief Holds the design of a PRBS: its spec, its length in chips, its period, and whether and
 *        why it failed.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct [[nodiscard]] PRBSResult {
    PRBSSpec<T>  spec{};                                  ///< The spec it runs
    size_t       period_bits{0};                          ///< Length of the sequence in chips, 2ⁿ − 1; 0 for a failed design
    bool         success{false};                          ///< True when status == DesignStatus::ok
    T            Ts{0};                                   ///< Sample period of step() [s]
    DesignStatus status{DesignStatus::invalid_parameter}; ///< DesignStatus::ok, or the reason the design failed

    /** @brief Returns true when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Returns the same design in another scalar. */
    template<typename U>
    constexpr PRBSResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Designs a PRBS from its level, its order, and its chip period, at the sample period Ts.
 *
 * Designs a pseudo-random binary sequence (PRBS), which switches a command between two opposite levels
 * in a fixed, repeatable pattern. Use it to excite a plant while you identify it, with a
 * `FirstOrderPlantEstimator` for example. To measure a frequency response, excite the plant with a
 * `design::stepped_sine` or a `design::multi_sine` instead, whose spec designs a
 * `FrequencyResponseEstimator`. Deploy the result as `PRBS excitation{res.as<float>()}`, and call
 * `step()` once per tick until `done()`.
 *
 * The sequence is of maximal length: an order `n` gives @f$2^n - 1@f$ chips before it repeats. The
 * level can change only every `clock_period`, one chip. The sequence is about 0: add it to the command
 * that holds the plant at its operating point, `u = u_op + excitation.step()`.
 *
 * Choose the chip from the plant's time constant τ. The sequence's power falls by 3 dB at about
 * 0.44/`clock_period` Hz, so a chip from τ/2 to τ excites the band the plant responds in, where a much
 * shorter one spends its power above it. The longest run of one level is `n` chips: make it longer
 * than the plant's rise time, so that the record holds its gain too. A higher order averages more
 * noise over a longer test. `examples/estimation/fo_plant_inertia/` excites an axis with τ = 0.2 s
 * through chips of 0.1 s at order 7.
 *
 * @code
 * constexpr double kTs = 1e-2;
 * constexpr auto kPrbs = design::prbs({.amplitude = 0.5, .lfsr_order = 7, .clock_period = 0.1}, kTs); // 127 chips, 12.7 s
 * static constinit PRBS excitation{kPrbs.as<float>()}; // PRBS<float>
 * // each tick, until excitation.done(): u = u_op + excitation.step();
 * @endcode
 *
 * @param spec Level, order, chip period, and seed.
 * @param Ts     Sample period of `step()` [s], finite, positive, and at most `clock_period`.
 * @return Design result (@ref PRBSResult) holding the spec, the length in chips, Ts, and the status.
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive, or is above `clock_period`, where
 *   `step()` would skip chips.
 * - `invalid_parameter`: `amplitude` or `clock_period` is not finite and positive, `lfsr_order` is
 *   not from 2 to 16, or the `lfsr_order` low bits of `seed` are all 0.
 *
 * @par Algorithm
 * The sequence comes from a Galois linear-feedback shift register of `n` bits with a maximal-length
 * feedback mask, which passes through every state but 0 once per period. Its lowest bit selects the
 * level, `+amplitude` for 1 and `-amplitude` for 0. One period therefore holds `+amplitude` for one
 * chip more than `-amplitude`.
 *
 * @note Compare with MATLAB®'s idinput with the type 'prbs', a maximal-length sequence of two levels.
 */
template<typename T = double>
constexpr PRBSResult<T>
prbs(const PRBSSpec<T>& spec, T Ts) {
    const bool    valid = spec.valid() && damp::finite_positive(Ts) && (Ts <= spec.clock_period);
    PRBSResult<T> result{.spec = spec, .period_bits = valid ? ((size_t{1} << spec.lfsr_order) - size_t{1}) : size_t{0}, .Ts = Ts};
    return detail::set_status(result, detail::checked_status(damp::finite_positive(Ts) && (!spec.valid() || Ts <= spec.clock_period), spec.valid()));
}

} // namespace design

/**
 * @ingroup discrete_controllers
 * @brief Generates a pseudo-random binary sequence, which switches a command between two opposite levels in a fixed, repeatable pattern.
 *
 * Call `step()` once per tick: it returns `+amplitude` or `-amplitude` for one whole period of the
 * sequence, then 0. `step(t)` evaluates the sequence at a time you give and does not move the internal
 * state. It repeats the sequence past one period, and it runs the shift register from the seed on each
 * call, up to 65534 steps at order 16, so use `step()` on a target.
 *
 * @code
 * constexpr double kTs = 1e-2;
 * constexpr auto kPrbs = design::prbs({.amplitude = 0.5, .lfsr_order = 7, .clock_period = 0.1}, kTs); // 127 chips, 12.7 s
 * static constinit PRBS excitation{kPrbs.as<float>()}; // PRBS<float>
 * // each tick, until excitation.done(): u = u_op + excitation.step();
 * @endcode
 *
 * @tparam T Scalar type (float for embedded deployment)
 */
template<typename T = float>
class PRBS {
public:
    /** @brief Constructs a generator with no design to run: step() returns 0 and done() is true until it is assigned one. */
    constexpr PRBS() = default;

    /** @brief Constructs the generator from a design in another scalar, converted with `.as<T>()`. */
    template<typename U>
        requires(!damp::is_same_v<U, T>)
    constexpr PRBS(const design::PRBSResult<U>& result) // NOLINT(google-explicit-constructor): assign-from-design
        : PRBS(damp::as<T>(result)) {}

    /** @brief Constructs the generator from its design: a failed one does not compile when constant-evaluated, and at run time step() returns 0 and done() is true. */
    constexpr PRBS(const design::PRBSResult<T>& design) // NOLINT(google-explicit-constructor): assign-from-design
        : spec_(design.spec), inv_clock_(inverse_clock(design.spec)), Ts_(design.Ts), valid_(design.success && damp::finite_positive(design.Ts)) {
        if (!design.success && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design.status); // constant-evaluated (constinit / constexpr): a failed design does not compile
        }
        reset();
    }

    /**
     * @brief Returns the sequence's level at the time @p t, and does not move the internal state.
     * @param t Time [s]; a negative one reads as 0
     * @return `+amplitude` or `-amplitude` for the chip ⌊t / clock_period⌋, the sequence repeated past one period
     */
    [[nodiscard]] constexpr T step(T t) const {
        if (!valid_) {
            return T{0};
        }

        // Reduce modulo the period in floating point first so the size_t cast is
        // in range for any t (a raw floor(t/clock) can exceed SIZE_MAX).
        const T      tc = damp::max(t, T{0});
        const size_t period = period_bits();
        const T      chip_pos = damp::fmod(damp::floor(tc * inv_clock_), static_cast<T>(period)); // t/clock_period, by 1/clock_period formed at construction
        auto         chips = static_cast<size_t>(chip_pos);
        if (chips >= period) {
            chips = 0; // fmod round-off at the period boundary
        }

        uint32_t state = seeded_state();
        for (size_t i = 0; i < chips; ++i) {
            state = detail::prbs_advance(state, spec_.lfsr_order);
        }

        return output_from_state(state);
    }

    /** @brief Returns the sequence's level at the internal time, and advances that time by Ts; returns 0 once done(). */
    [[nodiscard]] constexpr T step() {
        if (done()) {
            return T{0};
        }

        const T out = output_from_state(state_);
        elapsed_chip_time_ += Ts_;

        // a clock_period of whole samples is reached in rounding: a sum just short of it is not one more sample
        const T due = spec_.clock_period - (Ts_ / T{64});
        while (elapsed_chip_time_ >= due && !done()) {
            elapsed_chip_time_ -= spec_.clock_period;
            state_ = detail::prbs_advance(state_, spec_.lfsr_order);
            ++chips_generated_;
        }

        return out;
    }

    /** @brief Returns true when one period of the sequence is over at the time @p t [s], t ≥ period_bits()·clock_period. */
    [[nodiscard]] constexpr bool done(T t) const {
        if (!valid_) {
            return true;
        }
        const T period_duration = static_cast<T>(period_bits()) * spec_.clock_period;
        return t >= period_duration;
    }

    /** @brief Returns true once step() has returned one whole period of the sequence. */
    [[nodiscard]] constexpr bool done() const {
        return !valid_ || chips_generated_ >= period_bits();
    }

    /** @brief Restarts the sequence from its seed. */
    constexpr void reset() {
        state_ = seeded_state();
        chips_generated_ = 0;
        elapsed_chip_time_ = T{0};
    }

    /** @brief Returns the length of the sequence in chips, 2ⁿ − 1 at order n; 0 for a spec out of its range. */
    [[nodiscard]] constexpr size_t period_bits() const {
        if (!spec_.valid()) {
            return 0;
        }
        return (size_t{1} << spec_.lfsr_order) - size_t{1};
    }

    /** @brief Returns the shift register's state, whose lowest bit selects the next level. */
    [[nodiscard]] constexpr uint32_t state() const {
        return state_;
    }

private:
    /** @brief 1/clock_period of @p spec, formed once for step(t): 0 for a spec that is not valid (step(t) then returns 0) or a clock too short to invert. */
    [[nodiscard]] static constexpr T inverse_clock(const design::PRBSSpec<T>& spec) {
        if (!spec.valid()) {
            return T{0};
        }
        return detail::invertible(spec.clock_period) ? (T{1} / spec.clock_period) : T{0};
    }

    [[nodiscard]] constexpr uint32_t seeded_state() const {
        const uint32_t mask = detail::prbs_bit_mask(spec_.lfsr_order);
        const uint32_t seeded = spec_.seed & mask;
        if (seeded == 0u) {
            return 1u;
        }
        return seeded;
    }

    [[nodiscard]] constexpr T output_from_state(uint32_t state) const {
        return ((state & uint32_t{1u}) != 0u) ? spec_.amplitude : -spec_.amplitude;
    }

    design::PRBSSpec<T> spec_{};                                          ///< The level, the register, and the chip's period
    T                   inv_clock_{inverse_clock(design::PRBSSpec<T>{})}; ///< 1/clock_period, formed at construction
    T                   Ts_{T{0}};                                        ///< [s] The period of step()
    T                   elapsed_chip_time_{T{0}};                         ///< [s] Time into the chip under way
    size_t              chips_generated_{0};                              ///< Chips emitted
    uint32_t            state_{1u};                                       ///< The shift register
    bool                valid_{false};                                    ///< Built from a successful design
};

/** @brief Deduce the runtime from its design, keeping the result's scalar. */
template<typename T>
PRBS(const design::PRBSResult<T>&) -> PRBS<T>;

} // namespace damp
