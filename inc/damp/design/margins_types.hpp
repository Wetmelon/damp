// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/design/margins.hpp"

/**
 * @file margins_types.hpp
 * @brief Defines the margins a design is asked to have, design::Require, which the design checks its loop against.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"

namespace damp::design {

/**
 * @brief Refuses a design whose loop misses the margins given, with DesignStatus::margins_not_met.
 *
 * The design computes its loop's margins (design::loop_margins) on the plant it was designed on,
 * carries them on its result as `margins` (a WithMargins), and fails where one is short:
 * `static_assert(kRes)` and `Law<kRes, T>` then do not compile, so a change of the plant in review
 * that erodes the margins fails the build. Each field left out asks for nothing. The gain margin
 * holds both ways, the loop gain rising and falling, and on a law with several inputs every margin
 * holds at each input, loop-at-a-time (LoopMarginsResult).
 *
 * @code
 * constexpr double kTs = 1e-3; // [s]
 * constexpr auto kPid = design::pid(kPlant, kTs, design::LoopShape{.crossover = 40.0, .phase_margin = 55.0},
 *                                   design::Require{.phase_margin = 45, .gain_margin_db = 6, .Ms = 1.6});
 * static_assert(kPid); // fails, and says margins_not_met, where the loop has less
 * static constinit Law<kPid, float> law;
 * @endcode
 *
 * The margins are read on a fixed grid (design::loop_margins says how), so a resonance narrower
 * than the grid's spacing can hide between two of its points. On a step test's FOPDT the dead time
 * is exact, however many periods it spans (design::loop_margins on an FOPDT says how). A design
 * that has no plant to close its loop on (gains you have, a spec alone, a PR law, LoopShape at an
 * Ultimate) refuses a Require at compile time. A field that is not finite, or negative, is refused
 * with DesignStatus::invalid_parameter.
 *
 * A composite law and a table (`design::schedule`) hold the design without its margins: read those on the design
 * you gave them, `kPid.margins`. A `design::prefilter`, a `design::feedforward`, or a `design::actuator_map` leaves
 * them as they are. A `design::series` or a `design::augment` does not, as its filter or its terms are in the
 * loop: give the law's design the series' filter too, `MeasurementFilter{filter}`, and the margins are the ones of
 * the loop that runs, and measure an `augment` with `design::loop_margins(plant, res)`. What a cascade asks of its two loops together is a `Separation`.
 */
struct Require {
    using option_kind = kind::Require;              ///< Design option kind
    double phase_margin{0};                         ///< Smallest phase margin [deg], in [0, 180); default 0 asks for none
    double gain_margin_db{0};                       ///< Smallest gain margin [dB], the gain rising and falling alike, ≥ 0; default 0 asks for none
    double delay_margin{0};                         ///< Smallest delay margin [s], the extra delay the loop holds, ≥ 0; default 0 asks for none
    double Ms{damp::numeric_limits<double>::max()}; ///< Largest peak sensitivity max|S|, linear, > 0 (1.4 to 2 is usual); default: none
    double disk_margin{0};                          ///< Smallest balanced disk margin α, ≥ 0 (gain and phase varying together); default 0 asks for none
};

} // namespace damp::design
