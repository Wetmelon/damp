// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file law.hpp
 * @brief Law<kRes, T>: the runtime a design result deploys as, named by the result
 *
 * Each runtime's header specializes it for the results it runs, and exports this header; it exports
 * the parts those specializations share (detail/law_detail.hpp).
 */

#include "damp/controllers/detail/law_detail.hpp" // IWYU pragma: export

namespace damp {

/**
 * @brief The runtime a design result deploys as, named by the result: `Law<kRes, float> law;`
 *
 * A struct member's type cannot be deduced, so it is named by its design instead of its sizes.
 * kRes is a named result with static storage (namespace scope, or a `static` member or local).
 *
 * A `constexpr` kRes's Law has three spellings, the same ticks on each:
 * - `Law<kRes, T>`, the default: the structure is the design's (which terms exist, the sizes), and
 *   the gains are members, which set_gains retunes at run time within that structure. A term the
 *   design does not have costs no code and no storage. For deploying a fixed design.
 * - `Law<kRes, T>::Constant`: the same structure with the gains constants of the type, in flash
 *   and folded into the tick, no RAM for them and no set_gains. For frozen gains and the least RAM;
 *   where flash has wait states and no cache, keep the tick in RAM or tightly coupled memory.
 * - `Law<kRes, T>::Runtime`: the family's runtime class, which any design of the same shape fits:
 *   a retune that changes the structure (a PI becoming a PID), a member a redesign assigns,
 *   `Law<kRes, T>::Runtime law{kRes.as<T>()};`.
 *
 * Every SISO law takes these three today. The LQ laws, the observers, the ESO and MPC still run
 * their `Law<kRes, T>` on constants, as below, until they move to the same three spellings.
 *
 * On a kRes initialized at start-up, from values measured or identified at init, there is no
 * structure from the design: the Law is the full runtime, its `::Runtime` the same type, and a
 * runtime of the same shape assigned replaces it. Its `::Constant` does not compile.
 *
 * @code
 * inline constexpr auto kRes = design::state_feedback(plant, {.Q = Q, .R = R}, design::KalmanNoise{.process = Qn, .measurement = Rn});
 *
 * struct Axis {
 *     Law<kRes, float> law; // the design's law, in float
 *     float            offset{0.0f};
 * };
 * @endcode
 *
 * The runtime's header defines it for the results that runtime is built from: StateFeedback, the
 * LQ runtime (controllers/state_feedback_runtime.hpp, which lqr.hpp, lqi.hpp, lqg.hpp, lqgi.hpp and
 * oflqg.hpp include), and the observers
 * (estimation/fixed_gain_observer.hpp: FixedGainObserver, ReducedOrderObserver), design::eso (estimation/eso.hpp)
 * and the model inverses (design/model_inverse.hpp: StateFeedforward, OutputInverse), which all
 * run on constants when kRes is `constexpr`: their matrices take no RAM, and a coefficient that
 * is exactly 0 is no code, which removes the sparse work of a delay state, a plant with an
 * integrator or a measurement of a single state. Nothing replaces them, so a member a redesign
 * assigns is `::Runtime`. MPC (controllers/mpc.hpp) keeps its QP data in members, and its filter,
 * when it has one, is on constants; design::mhe's MHE (estimation/mhe.hpp) keeps its QP data in
 * members.
 *
 * Each SISO law's structure, when kRes is `constexpr`: PIDController (controllers/pid.hpp:
 * design::pid, the narrowest mode its gains need; `::Runtime` the full PID), PRController
 * (controllers/pr.hpp: design::pr, the bank's resonators), LeadLagController
 * (controllers/lead_lag.hpp: the sections), RepetitiveController (controllers/repetitive.hpp: its
 * buffer the design's period, no set_gains), SMCController and STSMCController
 * (controllers/smc.hpp, controllers/stsmc.hpp), ADRCController (controllers/adrc.hpp: the order,
 * its ESO's maps members on the default and constants on `::Constant`), ExtremumSeekingController
 * (controllers/esc.hpp) and SmithPredictor (controllers/smith_predictor.hpp: the delay states and
 * its primary the PID's narrowest mode; `::Runtime` a full PID primary). On `::Constant` the
 * gains, T_s and the coefficients the tick computes from them fold into it.
 * design::kalman's Law also names its recursive filter, `Law<kRes, float>::Recursive`: the KalmanFilter
 * of the same model and noise, on the same constants when kRes is `constexpr`.
 *
 * @tparam Res The design result
 * @tparam T   The runtime scalar
 */
template<const auto& Res, typename T>
struct Law {
    static_assert(sizeof(T) == 0, "Law<res, T>: res is not a design result a law is built from; include its runtime's header (controllers/state_feedback_runtime.hpp or lqr.hpp, lqi.hpp, lqg.hpp, lqgi.hpp, oflqg.hpp, mpc.hpp, adrc.hpp, pid.hpp, pr.hpp, lead_lag.hpp, repetitive.hpp, smc.hpp, stsmc.hpp, esc.hpp, smith_predictor.hpp, estimation/fixed_gain_observer.hpp, estimation/eso.hpp, estimation/mhe.hpp, design/model_inverse.hpp)");
};

} // namespace damp
