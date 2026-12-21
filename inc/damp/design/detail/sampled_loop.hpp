// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file sampled_loop.hpp
 * @brief What a SISO design on a plant fits and certifies: the plant's response at a frequency,
 *        and the loop the firmware runs, the plant sampled at the law's period and closed with
 *        the law's tick (design::pid's LoopShape, the lead-lag designs on a plant)
 */

#include "damp/backend.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/detail/shown_modes.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::design::detail {

/**
 * @brief The plant's response at ω, or nullopt where there is none: P(jω)e^{−jωθ} of a continuous
 *        plant behind the input delay θ = @p delay, at z = e^{jωT_s} of a discrete one. A discrete
 *        reading is taken before the tick's command, so its feedthrough is of the command before:
 *        C(zI − A)⁻¹B + D z⁻¹.
 */
template<size_t NX, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr damp::optional<damp::complex<T>> plant_response(const damp::StateSpace<NX, 1, 1, T, NW, NV>& sys, T w, T delay) {
    using Cplx = damp::complex<T>;
    if (sys.Ts == T{0}) {
        const auto P = damp::eval_frf(sys, Cplx{T{0}, w});
        if (!P) {
            return damp::nullopt;
        }
        const auto [sn, cs] = damp::sincos(w * delay); // e^{−jωθ}, exact: no Padé term
        return damp::optional<Cplx>{(*P)(0, 0) * Cplx{cs, -sn}};
    }
    const auto [sn, cs] = damp::sincos(w * sys.Ts);
    const auto P = damp::eval_frf(StateSpace<NX, 1, 1, T>{.A = sys.A, .B = sys.B, .C = sys.C, .Ts = sys.Ts}, Cplx{cs, sn});
    return P ? damp::optional<Cplx>{(*P)(0, 0) + (sys.D(0, 0) * Cplx{cs, -sn})} : damp::nullopt;
}

/** @brief A continuous plant read through a filter, continuous or at the law's period: what a crossover is fitted on. */
template<typename Plant, typename Filter>
struct FilteredPlant {
    const Plant&                              plant;  ///< The plant without the filter
    const Filter&                             filter; ///< The filter's model
    damp::remove_cvref_t<decltype(Plant::Ts)> Ts{0};  ///< [s] The plant's: continuous
};

/** @brief The filtered plant's response at ω, or nullopt where there is none: plant_response times the filter's, at s = jω or at z = e^{jωT_s}. */
template<typename Plant, typename Filter, typename T>
[[nodiscard]] constexpr damp::optional<damp::complex<T>> plant_response(const FilteredPlant<Plant, Filter>& sys, T w, T delay) {
    using Cplx = damp::complex<T>;
    const auto P = plant_response(sys.plant, w, delay);
    const auto [sn, cs] = damp::sincos(w * sys.filter.Ts);
    const auto F = damp::eval_frf(sys.filter, (sys.filter.Ts == T{0}) ? Cplx{T{0}, w} : Cplx{cs, sn});
    return (P && F) ? damp::optional<Cplx>{*P * (*F)(0, 0)} : damp::nullopt;
}

/**
 * @brief The certificate of a SISO law's loop on the discrete plant @p sys: `stable(law)` holds
 *        for a law block from [r; y] to u (a result's to_state_space()) whose closed loop holds
 *        what it reads
 *
 * The plant gets its last command as a state, which a feedthrough reads: a reading is taken before
 * the tick's command. Every eigenvalue of the closed loop is inside the unit circle, but for a mode
 * y does not show, which may sit on it (holds_what_it_reads).
 */
template<size_t NX, typename T, size_t NW, size_t NV>
[[nodiscard]] constexpr auto held_command_certificate(const damp::StateSpace<NX, 1, 1, T, NW, NV>& sys) {
    return [held = held_command_model(sys)](const auto& law) { return holds_what_it_reads<HiddenModes::at_rest, 1>(held.A, held.B, held.C, law); };
}

} // namespace damp::design::detail
