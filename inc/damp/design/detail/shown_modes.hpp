// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file shown_modes.hpp
 * @brief The modes of a plant that a law's readings show, apart from the ones they do not: what
 *        design::close_loop and design::pid certify a loop on
 */

#include "damp/backend.hpp"
#include "damp/design/stability.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/realization.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::design::detail {

/** @brief A plant split by what its reading y = C x shows (shown_modes). */
template<size_t NX, size_t NU, size_t NY, typename T>
struct ShownModes {
    StateSpace<NX, NU, NY, T> shown{};        ///< The plant on the modes y shows, from u to y the same; the others cut off, at the pole asked for
    Matrix<NX, NX, T>         hidden{};       ///< A on the modes y does not show, the others at 0
    T                         norm{};         ///< The size of the balanced A, the scale of the rounding of its modes
    bool                      partial{false}; ///< Whether y leaves a mode out; false too where the split did not converge
};

/**
 * @brief Whether no mode y leaves out of @p modes grows, in the time domain @p D: each inside the
 *        stability boundary or on it, to the rounding of computing it (on_boundary_band), as a
 *        motor's angle that integrates its speed
 */
template<TimeDomain D, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr bool hidden_rest(const ShownModes<NX, NU, NY, T>& modes) {
    const T band = on_boundary_band<D, NX>(modes.norm);
    if constexpr (D == TimeDomain::discrete) {
        return stability::detail::poles_within(modes.hidden, T{1} + band);
    } else {
        return modes.norm == T{0} || stability::detail::poles_left_of(modes.hidden, band); // a plant of integrators alone: each mode at 0
    }
}

/**
 * @brief The plant @p sys split into the modes its y shows and the ones it does not, those put at the
 *        real pole @p hidden_pole in @ref ShownModes::shown
 *
 * No law on y moves a mode y does not show, and y does not move with it, so a loop's certificate is
 * on the others. They are the subspace y observes (the reachable subspace of (Aᵀ, Cᵀ), by the
 * staircase on the balanced plant), and the projection P onto it gives both parts,
 * @f$ P A P + p\,(I - P) @f$ and @f$ (I - P) A (I - P) @f$, p the pole asked for.
 */
template<StateSpaceModel Sys>
[[nodiscard]] constexpr ShownModes<Sys::states, Sys::inputs, Sys::outputs, typename Sys::scalar> shown_modes(const Sys& sys, typename Sys::scalar hidden_pole) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NY = Sys::outputs;
    using T = Sys::scalar;
    ShownModes<NX, Sys::inputs, NY, T> out{.shown = {.A = sys.A, .B = sys.B, .C = sys.C, .D = sys.D, .Ts = sys.Ts}};
    const auto                         plant = balance_states(sys).sys;
    const auto                         seen = stability::detail::controllable_subspace(
        Matrix<NX, NX, T>(plant.A.transpose()), Matrix<NX, NY, T>(plant.C.transpose()), static_cast<T>(NX) * T{64} * eps<T>()
    );
    if (!seen.converged || seen.dim == NX) {
        return out;
    }
    Matrix<NX, NX, T> P{}; // W Wᵀ, W the basis of what y observes
    for (size_t k = 0; k < seen.dim; ++k) {
        for (size_t i = 0; i < NX; ++i) {
            for (size_t j = 0; j < NX; ++j) {
                P(i, j) += seen.basis(i, k) * seen.basis(j, k);
            }
        }
    }
    const Matrix<NX, NX, T> rest = Matrix<NX, NX, T>::identity() - P;
    out.shown.A = (P * plant.A * P) + (hidden_pole * rest);
    out.shown.B = P * plant.B;
    out.shown.C = plant.C;
    out.hidden = rest * plant.A * rest;
    out.norm = plant.A.norm();
    out.partial = true;
    return out;
}

/** @brief What a loop's certificate takes of a mode the law's reading does not show. */
enum class HiddenModes : bool {
    left_to_outer, ///< Any: an outer law reads it and holds it
    at_rest,       ///< One that does not grow (hidden_rest): nothing holds it
};

/**
 * @brief Whether the law @p law, reading z = S x, holds the plant (A, B), both in the time domain
 *        @p D: every eigenvalue of the closed loop inside the stability boundary, or of the loop on
 *        the modes z shows where the others are ones @p Hidden takes
 *
 * The domain is the caller's to name, not read from the law's period: a design made on a device then
 * links the test of its own domain alone (stability::detail::poles_within, or poles_left_of).
 */
template<HiddenModes Hidden, size_t NR, TimeDomain D, size_t NX, size_t NU, size_t NZ, size_t NC, typename T>
[[nodiscard]] constexpr bool holds_what_it_reads(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, const Matrix<NZ, NX, T>& S, const StateSpace<NC, NR + NZ, NU, T>& law) {
    const auto stable = [](const auto& closed) {
        if constexpr (D == TimeDomain::discrete) {
            return stability::detail::poles_within(closed.A, T{1});
        } else {
            return stability::is_stable(closed);
        }
    };
    if (stable(closed_on<NR>(A, B, S, law))) {
        return true;
    }
    const auto modes = shown_modes(StateSpace<NX, NU, NZ, T>{.A = A, .B = B, .C = S, .Ts = law.Ts}, T{0});
    if (!modes.partial || (Hidden == HiddenModes::at_rest && !hidden_rest<D>(modes))) {
        return false;
    }
    return stable(closed_on<NR>(modes.shown.A, modes.shown.B, modes.shown.C, law));
}

} // namespace damp::design::detail
