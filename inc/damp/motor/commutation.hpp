// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file commutation.hpp
 * @brief Runs a brushless motor from three Hall sensors: HallDecoder reads the rotor's sector and its frequency, and six_step says which two phases to drive.
 *
 * An electrical turn has six sectors of 60°. Sector k is centred on k·60°, with the angle of `PMSMModel`: at 0 the magnets' flux
 * points along phase a. Hall sensors switch at the sectors' ends, and a current through two phases points along one of six directions, at 30°,
 * 90°, and so on. So in each sector one of them is within 30° of the quarter turn ahead that makes the most torque, and six-step
 * commutation drives that one.
 *
 * @see "Permanent Magnet Synchronous and Brushless DC Motor Drives" (Krishnan, 2010), Ch. 9
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/math/turns.hpp"

namespace damp::motor {

/**
 * @brief Gives the rotor's angle and frequency as three Hall sensors show them.
 */
template<typename T = float>
struct HallReading {
    int          sector{-1};   ///< Sector of 60°, 0 to 5, the last good one while `valid` is false, and −1 before the first
    TurnPhase<T> angle{};      ///< Electrical angle of the sector's middle, right to ±30°
    T            frequency{};  ///< Electrical frequency [Hz], < 0 in reverse: the shaft's speed in turns/s times the pole pairs
    bool         valid{false}; ///< Whether the code is one that a sound sensor gives: false for all low and all high, a cut wire or a short
};

/**
 * @brief Decodes three Hall sensors into the rotor's electrical sector, the angle of its middle, and the frequency.
 *
 * @code
 * motor::HallDecoder<float> hall{};
 * // each tick
 * const auto rotor = hall.update(pin_a(), pin_b(), pin_c(), kTs);
 * const auto drive = motor::six_step(rotor.sector);
 * const float speed = rotor.frequency / kPolePairs; // [turns/s]
 * @endcode
 *
 * The frequency is a sixth of a turn over the time between two switches the same way. After a start, a fault, or a turn back
 * the next sector is not timed, as the rotor did not cross all of it. Between switches the frequency is at most a sixth of a turn over the time since the last one,
 * so it falls to 0 when the rotor stops. For field-oriented control, track the angle between the switches with a filter on it.
 *
 * Which code is which sector depends on where the sensors sit and on the order of the wires. The default is for sensors at 120° whose first
 * is high while the magnets' flux is within 90° of phase a. For another motor, turn the rotor through the sectors with a current along each
 * `k`·60°, and write the codes read into the table given to the constructor. Two motor wires swapped, or a motor mounted the other way round, is another table too.
 */
template<typename T = float>
class HallDecoder {
public:
    using SectorTable = damp::array<int8_t, 8>; ///< The sector of each code, c·4 + b·2 + a, and −1 for one that no sound sensor gives

private:
    SectorTable  sectors_{-1, 0, 2, 1, 4, 5, 3, -1}; ///< codes 1, 3, 2, 6, 4, 5 in the positive direction
    TurnPhase<T> offset_{};                          ///< added to every angle
    int          sector_{-1};                        ///< the last good one
    int          before_{-1};                        ///< the one the next switch leaves, −1 after a fault
    int          entered_{0};                        ///< the direction it was entered in, 0 when unknown
    T            time_{};                            ///< [s] since then
    T            frequency_{};                       ///< [Hz] the last one timed

public:
    /** @brief Constructs a decoder for the usual sensors: 120° apart, the first high within 90° of phase a. */
    constexpr HallDecoder() = default;

    /**
     * @brief Constructs a decoder for a motor's own sensors.
     *
     * @param sectors The sector 0 to 5 of each code c·4 + b·2 + a, and −1 for 0 and 7
     * @param offset  What to add to each angle, where the sensors switch before or after the sectors' ends
     */
    constexpr explicit HallDecoder(const SectorTable& sectors, TurnPhase<T> offset = {}) : sectors_(sectors), offset_(offset) {}

    /** @brief Takes the three sensors' levels, @p dt [s] after the last ones, and returns the rotor's sector, angle, and frequency. */
    constexpr HallReading<T> update(bool a, bool b, bool c, T dt) {
        const int  sector = sectors_[static_cast<size_t>((c ? 4 : 0) + (b ? 2 : 0) + (a ? 1 : 0))];
        const bool valid = sector >= 0 && sector < 6;
        time_ += damp::finite_positive(dt) ? dt : T{0};
        if (!valid) {
            before_ = -1; // switches may have been missed
        } else if (sector != before_) {
            enter(sector);
        }
        if (damp::abs(frequency_) * time_ > kSixth) { // no switch for longer than the last sector took
            frequency_ = damp::copysign(kSixth / time_, frequency_);
        }
        return {.sector = sector_, .angle = angle(), .frequency = frequency_, .valid = valid};
    }

    /** @brief Forgets the sector and the frequency. */
    constexpr void reset() {
        sector_ = -1;
        before_ = -1;
        entered_ = 0;
        time_ = T{0};
        frequency_ = T{0};
    }

private:
    static constexpr T kSixth = T{1} / T{6}; ///< [turn] a sector

    /** @brief Takes the switch into another sector, and the frequency from the time in the last one. */
    constexpr void enter(int sector) {
        const int ahead = (sector - before_ + 6) % 6; // 1 forward, 5 back, and anything else a switch missed
        const int direction = (before_ < 0) ? 0 : ((ahead == 1) ? 1 : ((ahead == 5) ? -1 : 0));
        if (direction != 0 && direction == entered_ && time_ > T{0}) {
            frequency_ = static_cast<T>(direction) * kSixth / time_;
        } else if (direction != 0 && direction == -entered_) {
            frequency_ = T{0}; // it turned back inside the sector
        }
        sector_ = sector;
        before_ = sector;
        entered_ = direction;
        time_ = T{0};
    }

    /** @brief The middle of the sector, k/6 of a turn. */
    [[nodiscard]] constexpr TurnPhase<T> angle() const {
        constexpr uint32_t kSector = 715827883U; // 2³²/6, rounded
        return TurnPhase<T>::from_count((static_cast<uint32_t>(sector_ < 0 ? 0 : sector_) * kSector) + offset_.count);
    }
};

/** @brief Gives the two phases that six-step commutation drives, 0 to 2 for a to c; the third floats. Both are −1 when none is driven. */
struct SixStep {
    int high{-1}; ///< Phase whose current flows in: switch its leg at the duty
    int low{-1};  ///< Phase whose current flows out: hold its leg low
};

/**
 * @brief Returns the two phases to drive in the rotor's electrical @p sector, 0 to 5, for a positive torque, or for a negative one with @p reverse.
 *
 * Their current points between 60° and 120° ahead of the rotor, so the torque is at least 87 % of its peak over the sector, and 95 % on average.
 * Another sector, such as a decoder's −1 before its first good reading, drives none.
 *
 * Without sensors, step the sector yourself, (sector + 1) % 6, half a sector after the floating phase's back-EMF crosses zero.
 */
[[nodiscard]] constexpr SixStep six_step(int sector, bool reverse = false) {
    if (sector < 0 || sector > 5) {
        return {};
    }
    // The current points at (k + 1)·60° + 30°: b to c, b to a, c to a, c to b, a to b, and a to c
    constexpr damp::array<SixStep, 6> kDrive{{{.high = 1, .low = 2}, {.high = 1, .low = 0}, {.high = 2, .low = 0}, {.high = 2, .low = 1}, {.high = 0, .low = 1}, {.high = 0, .low = 2}}};
    const SixStep                     drive = kDrive[static_cast<size_t>(sector)];
    return reverse ? SixStep{.high = drive.low, .low = drive.high} : drive;
}

} // namespace damp::motor
