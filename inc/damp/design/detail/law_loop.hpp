// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file law_loop.hpp
 * @brief A designed law as a block on its plant: what its result is as a loop (its references and
 *        what it reads), and the plant at the law's period, which design::close_loop and
 *        design::loop_margins close it on
 */

#include "damp/backend.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::design::detail {

/** @brief The StateSpace of a law's tick, the type its to_state_space() returns: the block's inputs, outputs, and scalar. */
template<typename R>
using law_model_t = damp::remove_cvref_t<decltype(damp::declval<const R&>().to_state_space())>;

/** @brief The law's states, for design::close_loop. */
template<typename R>
struct law_shape {
    static constexpr size_t NX = law_model_t<R>::states; ///< States of the law's tick
};

/** @brief Whether @p R is an LQ law's or an MPC's result. */
template<typename R>
concept state_law_result = requires { R::kReferences; R::kEstimated; };

/** @brief Whether @p R is a SISO law's result: it holds the limits on its command, its own or its packed PID's (a Smith predictor's), which a filter's, a model's, and a bare gain do not. */
template<typename R>
concept siso_law_result = !state_law_result<R> && (requires(const R& r) { r.limits.actuator; } || requires(const R& r) { r.pid.limits.actuator; });

/** @brief Whether @p R is a Smith predictor's result: its packed PID, and the plant's model it runs with the delay and without it. */
template<typename R>
concept predictor_result = requires(const R& r) { r.pid.to_state_space(); r.a; r.b; r.b_fresh; r.b_stale; r.delay_samples; };

/** @brief What a result is as an inner loop: no law, with no reference. */
template<typename R>
struct InnerLaw {
    static constexpr size_t references = 0; ///< None: close_loop refuses it
};

/** @brief A SISO law's: one reference and one reading. */
template<siso_law_result R>
struct InnerLaw<R> {
    static constexpr size_t references = 1;      ///< Its reference r, first among its block's inputs
    static constexpr bool   reads_state = false; ///< Whether it reads its model's state, not the plant's outputs
};

/** @brief An LQ law's or an MPC's: its references, the state read where no filter estimates it. */
template<state_law_result R>
struct InnerLaw<R> {
    static constexpr size_t references = R::kReferences;  ///< Its references y_ref, first among its block's inputs
    static constexpr bool   reads_state = !R::kEstimated; ///< Whether it reads its model's state, not the plant's outputs
};

/**
 * @brief The plant at the inner law's period @p Ts, its delays and the filter on its reading in it:
 *        sampled where it is continuous, as given where it is discrete
 * @return its SampledModel, whose status is invalid_sample_time where @p Ts is not finite and
 *         positive or a discrete plant has another period, else filtered_model's
 */
template<typename P, typename T, typename... Opts>
[[nodiscard]] constexpr auto plant_at_inner_period(const P& plant, T Ts, const Opts&... opts) {
    constexpr size_t                             NU = plant_inputs<P>;
    constexpr size_t                             NY = plant_outputs<P>;
    const auto&                                  given = plant_of(plant);
    const bool                                   discrete = given.Ts != T{0};
    const StateSpace<plant_states<P>, NU, NY, T> quiet{.A = given.A, .B = given.B, .C = given.C, .D = given.D, .Ts = given.Ts};
    if (!damp::finite_positive(Ts) || !damp::isfinite(given.Ts) || (discrete && !(damp::abs(given.Ts - Ts) <= T{8} * eps<T>() * Ts))) {
        decltype(filtered_model(quiet, Ts, Domain::plant, delays_of(opts...), filter_of(opts...))) out{};
        out.status = DesignStatus::invalid_sample_time;
        return out;
    }
    return filtered_model(quiet, Ts, discrete ? Domain::plant : Domain::sampled, delays_of(opts...), filter_of(opts...));
}

} // namespace damp::design::detail
