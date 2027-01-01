// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file fopdt.hpp
 * @brief Models a plant as a first-order lag plus a dead time: what a step test fits and
 *        design::pid tunes on.
 *
 * `design::fit_fopdt` fits one to a recorded step, and `FirstOrderPlantEstimator::model()` gives one
 * online. `design::pid` tunes a PID on it with SIMC or AMIGO.
 */

#include "damp/backend.hpp"

namespace damp::design {

/**
 * @struct FOPDT
 * @brief Models a plant as first order plus dead time, K·exp(−Ls)/(τs + 1), which a step test fits and SIMC and AMIGO tune.
 *
 * Example: `FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}`. The scalar type is deduced from `K`, and the
 * other fields convert to it. A higher-order plant reduces to one by Skogestad's half rule, or by a
 * fit to its step response, `design::fit_fopdt`.
 *
 * @tparam T Scalar type (deduced from K)
 */
template<typename T = double>
struct FOPDT {
    static_assert(damp::is_floating_point_v<T>, "FOPDT's numbers are floating-point: FOPDT{.K = 2.0, .L = 0.5, .tau = 3.0}.");
    T                        K{};   ///< Static gain K, finite and nonzero (< 0 for a reverse-acting plant)
    damp::type_identity_t<T> L{};   ///< Dead time L [s], ≥ 0: the plant's own, without the loop's hold or delay
    damp::type_identity_t<T> tau{}; ///< Time constant τ [s], > 0
};

} // namespace damp::design
