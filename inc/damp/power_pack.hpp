// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file power_pack.hpp
 * @brief Includes the power pack, the converters, their modulation, and the temperature of their switches, outside `control.hpp`.
 *
 * It holds every header of `damp/power/` and of `damp/thermal/`:
 *
 * | Header | What it has |
 * | --- | --- |
 * | buck.hpp, boost.hpp, buck_boost.hpp, four_switch_buck_boost.hpp | A DC-DC converter's averaged model, and the map from its inductor's voltage to the duty |
 * | cuk.hpp, sepic.hpp, zeta.hpp | The models of the other three, which run on `BuckBoostMap` |
 * | half_bridge.hpp, totem_pole.hpp | `HalfBridgeMap`, and `TotemPoleMap` for a power-factor corrector |
 * | modulation.hpp | `ThreePhaseVSI` and its PWM schemes, and `BipolarHBridges` |
 * | three_level.hpp | `ThreeLevelLegs`: NPC, T-type, and ANPC legs, and the balance of their bus |
 * | pwm_compare.hpp, dead_time.hpp | A timer's compare levels, and a gate driver's `DeadTime` |
 * | fet_loss.hpp | `FETLossModel`: the heat of a leg's switches |
 * | network.hpp, junction.hpp, derating.hpp | `foster_network`, `cauer_network`, `JunctionEstimator`, and `Derating`, in `damp/thermal/` |
 * | concepts.hpp | What a map provides, for your own |
 *
 * Each header stands alone, for a build that needs one. The types are in `damp::power` and `damp::thermal`.
 * The laws in front of a converter are the core's: a `design::pid`, or a `design::cascade` of two.
 *
 * @code
 * #include "damp/control.hpp"
 * #include "damp/power_pack.hpp"
 * @endcode
 */

// Converters
#include "damp/power/boost.hpp"                  // IWYU pragma: export
#include "damp/power/buck.hpp"                   // IWYU pragma: export
#include "damp/power/buck_boost.hpp"             // IWYU pragma: export
#include "damp/power/cuk.hpp"                    // IWYU pragma: export
#include "damp/power/four_switch_buck_boost.hpp" // IWYU pragma: export
#include "damp/power/sepic.hpp"                  // IWYU pragma: export
#include "damp/power/zeta.hpp"                   // IWYU pragma: export

// Bridges, and their modulation
#include "damp/power/concepts.hpp"    // IWYU pragma: export
#include "damp/power/dead_time.hpp"   // IWYU pragma: export
#include "damp/power/half_bridge.hpp" // IWYU pragma: export
#include "damp/power/modulation.hpp"  // IWYU pragma: export
#include "damp/power/pwm_compare.hpp" // IWYU pragma: export
#include "damp/power/three_level.hpp" // IWYU pragma: export
#include "damp/power/totem_pole.hpp"  // IWYU pragma: export

// Losses and temperature
#include "damp/power/fet_loss.hpp"   // IWYU pragma: export
#include "damp/thermal/derating.hpp" // IWYU pragma: export
#include "damp/thermal/junction.hpp" // IWYU pragma: export
#include "damp/thermal/network.hpp"  // IWYU pragma: export
