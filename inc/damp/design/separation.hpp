// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file separation.hpp
 * @brief Asks that a cascade's inner loop is some times faster than its outer loop: the Separation option of
 *        design::cascade, and the result that carries the ratio found.
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/detail/law.hpp"

namespace damp::design {

/**
 * @brief Refuses a cascade whose inner loop is not at least `min_ratio` times faster than its outer loop.
 *
 * The ratio is of the two loops' bandwidths: that of the slowest inner command which a driven reference
 * reaches, over that of the fastest outer command. A bandwidth is the one `design::loop_margins` gives,
 * the frequency at which the sensitivity |S| first rises past 1/√2, on the loop broken at that command
 * with the law's other commands closed. Five to ten is the usual rule: the outer loop then loses little of
 * its margins when the inner loop is slower than its model.
 *
 * Give `design::cascade` the closed inner loop the outer law was designed on (`design::close_loop`), as the
 * ratio needs both loops: with the inner law's own design it does not compile. A cascade that misses the
 * ratio fails with `DesignStatus::margins_not_met`, so `Law<kDrive, T>` does not compile, and its result carries the
 * ratio found, met or not (`separation`), and the two bandwidths. The `Law` holds none of them.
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
 * constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega_n = 3000.0});
 * constexpr auto kInner = design::close_loop(motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
 * constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI});
 *
 * constexpr auto kDrive = design::cascade(kSpeed, kInner, design::Separation{.min_ratio = 8});
 * static_assert(kDrive);                    // fails, and says margins_not_met, where the speed loop is too fast
 * static_assert(kDrive.separation > 10.0);  // the ratio found
 * static constinit Law<kDrive, float> drive;
 * @endcode
 *
 * - The bandwidth is feedback's, how fast a loop corrects an error. A `SetpointWeights` slows the
 *   answer to a reference and not the bandwidth.
 * - A loop whose |S| is above 1/√2 from the lowest frequency on has no bandwidth, such as one with a
 *   small gain and no integral: the ratio is then 0, and the cascade is refused.
 * - The outer loop is measured on the closed inner loop as it is: a delay or a filter on its
 *   reading that the outer design took on top is not in it.
 * - With three loops, each `design::cascade` checks the pair it joins. Where the outermost law goes around the
 *   closed loop of a closed loop, check the inner pair with a `design::cascade` of its own.
 *
 * @see design::loop_margins, which gives each loop's bandwidth and margins alone
 * @see "Multivariable Feedback Control" (Skogestad & Postlethwaite, 2005), §2.4 (the bandwidth ω_B)
 */
struct Separation {
    using option_kind = kind::Separation; ///< Design option kind
    double min_ratio{5.0};                ///< Smallest ratio of the inner loop's bandwidth to the outer one's (default 5), finite and > 0, else refused with invalid_parameter
};

/**
 * @brief Holds a cascade's result and the bandwidths its Separation checked: what `design::cascade` returns with one.
 *
 * It is the result, so it deploys as one, `Law<kDrive, T>`, and `kDrive.as<U>()` gives the result alone, in U.
 *
 * @tparam Result The cascade's result
 * @tparam T      Scalar
 */
template<typename Result, typename T>
struct [[nodiscard]] WithSeparation : Result {
    T separation{0};      ///< The inner loop's bandwidth over the outer one's; 0 where a loop has none, or the design failed before
    T inner_bandwidth{0}; ///< [rad/s] That of the slowest inner command which a driven reference reaches
    T outer_bandwidth{0}; ///< [rad/s] That of the fastest outer command; 0 where one has none
};

} // namespace damp::design

namespace damp::detail {

/** @brief A cascade with its bandwidths deploys as its result: the type its runtime is looked up by. */
template<typename Result, typename T>
struct design_type_of<design::WithSeparation<Result, T>> {
    using type = Result; ///< The result
};

} // namespace damp::detail
