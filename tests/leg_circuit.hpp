// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file leg_circuit.hpp
 * @brief The legs of a converter as circuits of ideal switches and diodes, and the gate driver in front of them,
 *        to hold the duties of damp/power/ against.
 *
 * A circuit is a list of devices between nodes, drawn from the schematic. Nothing in it is a table of states:
 * a state's voltage follows from which rail the current can come from, or go to, through the devices that
 * conduct. Of the rails that reach the output, a current out of the leg comes from the highest, as the diodes
 * of the others are reverse biased, and a current into it goes to the lowest.
 */

#include <cstddef>

#include "damp/backend.hpp"

namespace damp::test {

/// The nodes of a leg: its three rails from the top down, its output, and up to two inner nodes.
enum Node : size_t { kPos,
                     kMid,
                     kNeg,
                     kOut,
                     kUpper,
                     kLower,
                     kNodes };

/// A switch with the diode across it, or the diode alone.
struct Device {
    Node   high{};   ///< Where the switch takes its current in, and the diode's cathode
    Node   low{};    ///< Where the switch gives it out, and the diode's anode
    size_t gate{99}; ///< The gate that closes it; 99 for a diode alone
};

/// Which of a leg's gates are on, S1 first.
using Gates = damp::array<bool, 6>;

/// What a leg does in one state of its gates, in levels: 2 is the positive rail, 1 the midpoint, and 0 the negative rail.
struct LegState {
    bool   shorted{}; ///< A rail has a path to a lower one
    int    out{};     ///< The output's level while the current flows out of the leg
    int    in{};      ///< The output's level while it flows in
    double worst{};   ///< The most any open switch could have across it, in levels
    bool   operator==(const LegState&) const = default;
};

/// Solves the circuit for one state of its gates.
template<size_t ND>
LegState solve(const damp::array<Device, ND>& devices, const Gates& gates) {
    bool path[kNodes][kNodes]{};
    for (size_t n = 0; n < kNodes; ++n) {
        path[n][n] = true;
    }
    for (const Device& d : devices) {
        path[d.low][d.high] = true; // the diode
        if (d.gate < gates.size() && gates[d.gate]) {
            path[d.high][d.low] = true;
        }
    }
    for (size_t k = 0; k < kNodes; ++k) {
        for (size_t a = 0; a < kNodes; ++a) {
            for (size_t b = 0; b < kNodes; ++b) {
                path[a][b] = path[a][b] || (path[a][k] && path[k][b]);
            }
        }
    }
    const auto level = [](size_t rail) { return 2 - static_cast<int>(rail); };
    // The highest rail with a path to a node, which the node cannot be below, and the lowest it has a path to, which it cannot be above
    const auto floor_of = [&](size_t n) {
        for (size_t rail = kPos; rail <= kNeg; ++rail) {
            if (path[rail][n]) {
                return level(rail);
            }
        }
        return 0;
    };
    const auto ceiling_of = [&](size_t n) {
        for (size_t rail = kNeg + 1; rail-- > kPos;) {
            if (path[n][rail]) {
                return level(rail);
            }
        }
        return 2;
    };
    LegState s{
        .shorted = path[kPos][kMid] || path[kMid][kNeg] || path[kPos][kNeg],
        .out = floor_of(kOut),
        .in = ceiling_of(kOut),
        .worst = 0.0,
    };
    for (const Device& d : devices) {
        if (d.gate < gates.size() && !gates[d.gate]) {
            s.worst = damp::max(s.worst, static_cast<double>(ceiling_of(d.high) - floor_of(d.low)));
        }
    }
    return s;
}

/// Two switches between the rails.
inline constexpr damp::array<Device, 2> kTwoLevelLeg{{{kPos, kOut, 0}, {kOut, kNeg, 1}}};

/// Four switches in a row, with two diodes that tie the inner nodes to the midpoint (Nabae, Takahashi & Akagi, 1981, Fig. 1).
inline constexpr damp::array<Device, 6> kNPCLeg{{
    {kPos, kUpper, 0},
    {kUpper, kOut, 1},
    {kOut, kLower, 2},
    {kLower, kNeg, 3},
    {.high = kUpper, .low = kMid},
    {.high = kMid, .low = kLower},
}};

/// The same with a switch across each of the two diodes, T5 and T6 (Brückner, Bernet & Güldner, 2005, Fig. 1).
inline constexpr damp::array<Device, 6> kANPCLeg{{
    {kPos, kUpper, 0},
    {kUpper, kOut, 1},
    {kOut, kLower, 2},
    {kLower, kNeg, 3},
    {kUpper, kMid, 4},
    {kMid, kLower, 5},
}};

/// A switch to each rail, and two back to back to the midpoint, which share the node kLower (Schweizer & Kolar, 2013, Fig. 1).
inline constexpr damp::array<Device, 4> kTTypeLeg{{
    {kPos, kOut, 0},
    {kMid, kLower, 1},
    {kOut, kLower, 2},
    {kOut, kNeg, 3},
}};

/// A timer channel with its complement: each gate turns off at once and on after the dead time.
class ComplementaryPair {
public:
    bool high{false}; ///< The gate that is on while the duty is above the carrier
    bool low{false};  ///< The other one

    /// Starts with one of the two on, as if the command had been there for long.
    explicit ComplementaryPair(bool command) : high(command), low(!command), command_(command) {}

    /// Takes the comparator's output of this instant, one of @p blanking_steps a dead time.
    void step(bool command, int blanking_steps) {
        since_ = (command == command_) ? since_ + 1 : 0;
        command_ = command;
        high = command && since_ >= blanking_steps;
        low = !command && since_ >= blanking_steps;
    }

private:
    bool command_;
    int  since_{1 << 20};
};

/// An up-down counter at a share @p x of the period, from 0 to 1: 1 at the period's ends and 0 in its middle.
inline double carrier(double x) {
    return damp::abs(1.0 - (2.0 * x));
}

} // namespace damp::test
