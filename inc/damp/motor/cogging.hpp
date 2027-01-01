// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file cogging.hpp
 * @brief Cancels a motor's cogging torque: CoggingCalibration measures it over one turn, and the CoggingTable it gives is a feedforward by the rotor's angle.
 *
 * Cogging is the magnets pulling towards the stator's teeth: a torque that depends on the shaft's angle alone, comes back every
 * turn, and averages to 0 over one. A speed loop reacts to it once the speed has moved. A feedforward by the angle acts before.
 *
 * @see "Identification and compensation of torque ripple in high-precision permanent magnet motor drives"
 *      (Holtz & Springob, 1996), IEEE Trans. Ind. Electron. 43(2)
 * @see "Design techniques for reducing the cogging torque in surface-mounted PM motors" (Bianchi & Bolognani, 2002), IEEE
 *      Trans. Ind. Appl. 38(5), for where it comes from and its harmonics
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/math/turns.hpp"
#include "damp/motor/detail/weakening.hpp"

namespace damp::motor {

namespace detail {
using ::damp::detail::set_status; ///< The core's result status, named once in the motor pack
} // namespace detail

/**
 * @brief Holds a torque over one turn of the shaft in N bins, and returns it at an angle, interpolated.
 *
 * Add it to the torque command: `torque + cogging(angle)`. The angle is the shaft's, not the electrical one. A table of 0 adds nothing.
 *
 * @tparam N Bins in a turn: 8 or more for each period of the cogging, of which a turn has the least common multiple of the slots and the poles
 */
template<size_t N, typename T = float>
struct CoggingTable {
    damp::array<T, N> torque{}; ///< Torque in the middle of each bin [N·m]: bin k spans from k/N to (k + 1)/N of a turn

    /** @brief Returns the torque at the shaft's angle [N·m], linear between the middles of the bins and across the end of the turn. */
    [[nodiscard]] constexpr T operator()(TurnPhase<T> angle) const {
        const uint64_t at = (uint64_t{angle.count} * N) + (uint64_t{N} << 32U) - 0x80000000U; // in bins from the first one's middle, its fraction in the low half
        const size_t   k = static_cast<uint32_t>(at >> 32U) % N;
        const T        share = static_cast<T>(static_cast<uint32_t>(at)) * static_cast<T>(0x1p-32);
        const T        here = torque[k];
        return here + (share * (torque[(k + 1 < N) ? k + 1 : 0] - here));
    }

    /** @brief The same table in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr CoggingTable<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Gives the cogging table that a calibration measured, and the friction beside it.
 */
template<size_t N, typename T = float>
struct [[nodiscard]] CoggingResult {
    CoggingTable<N, T>   table{};                                     ///< The torque that cancels the cogging, its mean taken out
    T                    friction{};                                  ///< Half of what it took more to run forward than back [N·m]: the friction at that speed
    bool                 success{false};                              ///< status == DesignStatus::ok
    design::DesignStatus status{design::DesignStatus::not_converged}; ///< ok, or not_converged while a bin has no reading in one of the directions

    /** @brief Returns whether every bin was measured both ways. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }
};

/**
 * @brief Measures the cogging torque while the shaft turns slowly at a constant speed, first one way and then the other.
 *
 * Run the motor under its speed loop, without the feedforward, and give each tick's torque to `record`. At a constant speed the
 * loop's torque is the cogging, the friction, and the load together. Over both directions the friction cancels, which
 * changes its sign, and so does the loop's lag, to first order. The table's mean is the load, and `result` takes it out.
 *
 * @code
 * static motor::CoggingCalibration<512> calibration;
 * // each tick of a few turns forward at 0.1 turns/s, and as many back, once the speed has settled
 * calibration.record(shaft.phase(), speed_ref, torque);
 * // then
 * const auto cogging = calibration.result();
 * if (cogging) { feedforward = cogging.table; }
 * @endcode
 *
 * Turn slowly, so that the cogging passes at a tenth of the speed loop's bandwidth or less. The loop answers it in full then, and the speed hardly ripples.
 *
 * @tparam N Bins in a turn, as in `CoggingTable`
 */
template<size_t N, typename T = float>
class CoggingCalibration {
    /** @brief The readings of one direction in one bin. */
    struct Mean {
        T        value{}; ///< [N·m]
        uint32_t count{};
    };

    damp::array<Mean, N> forward_{};
    damp::array<Mean, N> back_{};

public:
    /**
     * @brief Takes one tick's torque into its bin.
     *
     * @param angle  The shaft's angle
     * @param speed  The speed asked for [turns/s]: its sign says which way the shaft turns, and at 0 nothing is taken
     * @param torque The torque of the motor's current [N·m]; one that is not finite is not taken
     */
    constexpr void record(TurnPhase<T> angle, T speed, T torque) {
        if (!damp::isfinite(torque) || !damp::isfinite(speed) || !(damp::abs(speed) > T{0})) {
            return;
        }
        Mean& bin = ((speed > T{0}) ? forward_ : back_)[static_cast<uint32_t>((uint64_t{angle.count} * N) >> 32U)];
        if (bin.count < kMost) {
            ++bin.count;
            bin.value += (torque - bin.value) / static_cast<T>(bin.count);
        }
    }

    /** @brief Returns the table, or `not_converged` while a bin has no reading in one of the directions. */
    constexpr CoggingResult<N, T> result() const {
        CoggingResult<N, T> out{};
        T                   load{};
        for (size_t k = 0; k < N; ++k) {
            if (forward_[k].count == 0 || back_[k].count == 0) {
                return {};
            }
            out.table.torque[k] = (forward_[k].value + back_[k].value) / T{2};
            load += out.table.torque[k] / static_cast<T>(N);
            out.friction += (forward_[k].value - back_[k].value) / (T{2} * static_cast<T>(N));
        }
        for (T& torque : out.table.torque) {
            torque -= load;
        }
        return detail::set_status(out, design::DesignStatus::ok);
    }

    /** @brief Forgets every reading. */
    constexpr void reset() { *this = CoggingCalibration{}; }

private:
    static constexpr uint32_t kMost = 1U << 20U; ///< readings that a float's mean still moves with
};

} // namespace damp::motor
