// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file motor_pack.hpp
 * @brief Includes the motor pack, the models of electric motors, their estimators, and their current loops, outside `control.hpp`.
 *
 * It holds every header of `damp/motor/`:
 *
 * | Header | What it has |
 * | --- | --- |
 * | pmsm.hpp, induction_motor.hpp, dc_motor.hpp, stepper.hpp | A motor's model, for a design, and the currents that make a torque at any speed |
 * | mechanical_load.hpp | `RigidLoad` and `TwoMassLoad`: what the motor turns, for a speed loop or a load estimator |
 * | flux_observer.hpp | `design::flux_observer`: the angle and the speed without a sensor |
 * | foc.hpp | `design::foc`: the two current loops of field-oriented control |
 * | current_limits.hpp | `DriveLimit`, and what a battery leaves of the current |
 * | commissioning.hpp | `WindingTest`, `EncoderTest`, and `FluxTest`, which measure a motor on its own drive |
 * | commutation.hpp | `HallDecoder` and `six_step`, for a motor without an encoder |
 * | cogging.hpp | `CoggingCalibration`, and the table that it makes |
 *
 * Each header stands alone, for a build that needs one. The types are in `damp::motor`, and the designs in `damp::design`.
 * The inverter in front of a motor, `ThreePhaseVSI`, is in the power pack. The speed and the position loops around it are the
 * core's: a `design::pid` or a `design::state_feedback`.
 *
 * @code
 * #include "damp/control.hpp"
 * #include "damp/motor_pack.hpp"
 * #include "damp/power_pack.hpp"
 * @endcode
 */

#include "damp/motor/cogging.hpp"         // IWYU pragma: export
#include "damp/motor/commissioning.hpp"   // IWYU pragma: export
#include "damp/motor/commutation.hpp"     // IWYU pragma: export
#include "damp/motor/current_limits.hpp"  // IWYU pragma: export
#include "damp/motor/dc_motor.hpp"        // IWYU pragma: export
#include "damp/motor/flux_observer.hpp"   // IWYU pragma: export
#include "damp/motor/foc.hpp"             // IWYU pragma: export
#include "damp/motor/induction_motor.hpp" // IWYU pragma: export
#include "damp/motor/mechanical_load.hpp" // IWYU pragma: export
#include "damp/motor/pmsm.hpp"            // IWYU pragma: export
#include "damp/motor/stepper.hpp"         // IWYU pragma: export
