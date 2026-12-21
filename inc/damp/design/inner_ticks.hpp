// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file inner_ticks.hpp
 * @brief InnerTicks, the inner loop's ticks per tick of the outer loop, an option of
 *        design::close_loop and the count a Cascade runs its outer law on
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"

namespace damp::design {

/**
 * @brief Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}`.
 *
 * This is a count, not a time. The closed-loop model of `design::close_loop` is at that many inner
 * periods, with the outer command held over those inner ticks, and a `Cascade` built with the same
 * count runs its outer law on that tick of the inner law's: the model is exact. Without it, the
 * outer loop runs at the inner period. You call the `Cascade` at the inner period, and it ticks the
 * outer law on the first call and every `per_outer_tick`-th after it.
 *
 * @code
 * // A DC motor: x = y = [current, speed], u = voltage
 * constexpr StateSpace motor{
 *     .A = Matrix{{-1000.0, -50.0}, {500.0, -0.1}},
 *     .B = Matrix{{1000.0}, {0.0}},
 *     .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
 * };
 * constexpr StateSpace winding{.A = Matrix{{-1000.0}}, .B = Matrix{{1000.0}}, .C = Matrix{{1.0}}};
 * constexpr double kTs = 1e-4; // [s] the current loop's period
 * static constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega = 3000.0});
 * // The current loop reads the current, the speed loop the speed, every 10th tick
 * static constexpr auto kInner = design::close_loop(motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
 * static constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.wc = 200.0, .mode = PIDMode::PI});
 * static constinit Cascade<Law<kSpeed, float>, Law<kCurrent, float>> cascade{design::InnerTicks{10}};
 * float current_tick(float w_ref, float w, float i) {
 *     return cascade.step(w_ref, w, i); // the speed loop on every 10th call, the current loop on each
 * }
 * @endcode
 */
struct InnerTicks {
    using option_kind = kind::InnerTicks; ///< Design option kind
    size_t per_outer_tick{1};             ///< Inner-loop ticks per outer-loop tick, at least 1 (default 1); 0 is refused with invalid_parameter
};

} // namespace damp::design
