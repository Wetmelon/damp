// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file cached_zoh.hpp
 * @brief Steps a continuous LTI plant with a cached ZOH map: the matrix exponential once, then many steps.
 *
 * `Exact` computes the matrix exponential again at every step. When the step h is fixed and the
 * input is held over it, as between a law's ticks, `CachedZoh` forms
 * @f$ A_d = e^{A h} @f$ and @f$ B_d = \int_0^h e^{A\tau} B \, d\tau @f$ once, and each step is
 * then a product, @f$ x^+ = A_d x + B_d u @f$: the same step as `Exact`'s, far cheaper.
 * `simulate_cached_zoh` records a run at one held input, and `simulate_cached_zoh_multirate` holds
 * each of a list of commands over a control period and records every fine step.
 *
 * @code
 * // A mass on a spring, x = [position, speed] and u = force, stepped every 0.1 ms
 * constexpr StateSpace sys{.A = Matrix{{0.0, 1.0}, {-4.0, -0.8}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
 * const auto zoh = sim::CachedZoh<2, 1>::from(sys, 1e-4); // the exponential, once
 * ColVec x{0.0, 0.0};
 * const ColVec u{1.0}; // held
 * for (int k = 0; k < 1000; ++k) {
 *     x = zoh.step(x, u);
 * }
 * // Or the whole run at once: the times, states, and outputs over 0.1 s
 * const auto run = sim::simulate_cached_zoh(sys, ColVec{0.0, 0.0}, u, 1e-4, 1000);
 * @endcode
 *
 * @see Exact, Discrete, discretize(..., DiscretizationMethod::ZOH), analysis::lsim
 * @see "Feedback Control of Dynamic Systems" (Franklin et al., 2015), §8.3
 */

#include <cstddef>
#include <vector>

#include "damp/backend.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/simulation/integrator.hpp"
#include "damp/simulation/simulate.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::sim {

/**
 * @brief Holds a continuous LTI plant's ZOH maps Ad and Bd for one step h, and steps the plant with them.
 *
 * Built from the continuous A and B with the same exponential as `Exact`'s:
 * @f[
 *   \begin{bmatrix} A_d & B_d \\ 0 & I \end{bmatrix}
 *   = \exp\left( \begin{bmatrix} A & B \\ 0 & 0 \end{bmatrix} h \right)
 * @f]
 *
 * @tparam NX Number of states
 * @tparam NU Number of inputs
 * @tparam T  Scalar type
 */
template<size_t NX, size_t NU, typename T = double>
struct CachedZoh {
    Matrix<NX, NX, T> Ad{};           ///< The discrete A, exp(A h)
    Matrix<NX, NU, T> Bd{};           ///< The discrete B, ∫₀ʰ exp(A τ) B dτ
    T                 h{T{0}};        ///< [s] Step size the maps were built for
    bool              success{false}; ///< The maps were built: a finite, positive step and an exponential that succeeded. false: Ad = I, Bd = 0, and step() holds the state

    /**
     * @brief Returns the maps for the continuous A and B at the step @p step.
     *
     * @param A     Continuous system matrix (NX × NX)
     * @param B     Continuous input matrix (NX × NU)
     * @param step  [s] ZOH sample period (must be > 0)
     *
     * A step that is not finite and positive, or an exponential that fails (a NaN or ±Inf entry),
     * gives success = false and maps that hold the state (Ad = I, Bd = 0); the simulate functions
     * here report it through their result's success.
     */
    [[nodiscard]] static CachedZoh from(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, T step) {
        // A failure holds the state, never a NaN: a quiet_NaN() fill is poison under clang's -ffinite-math-only.
        CachedZoh z{};
        z.h = step;
        z.Ad = Matrix<NX, NX, T>::identity();
        z.Bd = Matrix<NX, NU, T>::zeros();
        if (!damp::finite_positive(step)) {
            return z;
        }

        // Same augmented expm as Exact::evolve — matches exact_lti_step for this h.
        Matrix<NX + NU, NX + NU, T> M = Matrix<NX + NU, NX + NU, T>::zeros();
        mat::block<NX, NX>(M, 0, 0) = A;
        mat::block<NX, NU>(M, 0, NX) = B;
        const auto expM = mat::expm(Matrix<NX + NU, NX + NU, T>(M * step));
        if (!expM) {
            return z;
        }
        z.Ad = mat::block<NX, NX>(*expM, 0, 0);
        z.Bd = mat::block<NX, NU>(*expM, 0, NX);
        z.success = true;
        return z;
    }

    /**
     * @brief Returns the maps for a continuous StateSpace at the step @p step, from its A and B.
     */
    template<size_t NY, size_t NW, size_t NV>
    [[nodiscard]] static CachedZoh from(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T step) {
        return from(sys.A, sys.B, step);
    }

    /**
     * @brief Returns the state one step later, x⁺ = Ad x + Bd u, a product with no integration.
     */
    ColVec<NX, T> step(const ColVec<NX, T>& x, const ColVec<NU, T>& u) const {
        return Discrete<NX, T>{}.evolve(Ad, Bd, x, u).x;
    }

    /**
     * @brief Returns the discrete StateSpace at the step h, with the continuous plant's C and D.
     *
     * @param C  Output matrix
     * @param D  Feedthrough matrix
     * @return StateSpace with Ts = h
     */
    template<size_t NY>
    [[nodiscard]] StateSpace<NX, NU, NY, T> as_discrete_ss(
        const Matrix<NY, NX, T>& C,
        const Matrix<NY, NU, T>& D = {}
    ) const {
        return StateSpace{
            .A = Ad,
            .B = Bd,
            .C = C,
            .D = D,
            .Ts = h,
        };
    }
};

namespace detail {

/** @brief The result of a run that could not step: the sample at @p t0 alone, success false. */
template<StateSpaceModel Sys>
SimulationResult<Sys::states, Sys::inputs, Sys::outputs, typename Sys::scalar>
initial_sample_only(const Sys& sys, const ColVec<Sys::states, typename Sys::scalar>& x0, const ColVec<Sys::inputs, typename Sys::scalar>& u, typename Sys::scalar t0) {
    using T = Sys::scalar;
    SimulationResult<Sys::states, Sys::inputs, Sys::outputs, T> sim;
    sim.t.push_back(t0);
    sim.x.push_back(x0);
    sim.y.push_back(sys.C * x0 + sys.D * u);
    sim.u.push_back(u);
    sim.success = false;
    return sim;
}

} // namespace detail

/**
 * @brief Simulates a continuous LTI plant for a number of steps of h, its input held, with the cached ZOH maps.
 *
 * Forms @ref CachedZoh once, then records @p n_steps + 1 samples (initial plus
 * each post-step state). Input @p u is held constant for the whole run — the
 * dense-plotting case when the command does not change between samples.
 *
 * @param sys     Continuous plant (Ts == 0)
 * @param x0      Initial state
 * @param u       Held input
 * @param h       [s] Sample / plot period
 * @param n_steps Number of discrete steps
 * @param t0      [s] Start time for the time vector (default 0)
 * @return SimulationResult with t, x, y, u histories; only the initial sample, with success
 *         false, when the maps fail (CachedZoh::success: a step not finite and positive, or a
 *         plant whose exponential fails)
 */
template<StateSpaceModel Sys>
SimulationResult<Sys::states, Sys::inputs, Sys::outputs, typename Sys::scalar> simulate_cached_zoh(
    const Sys&                                       sys,
    const ColVec<Sys::states, typename Sys::scalar>& x0,
    const ColVec<Sys::inputs, typename Sys::scalar>& u,
    typename Sys::scalar                             h,
    size_t                                           n_steps,
    typename Sys::scalar                             t0 = typename Sys::scalar{0}
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    using T = Sys::scalar;
    const auto zoh = CachedZoh<NX, NU, T>::from(sys, h);
    if (!zoh.success) {
        return detail::initial_sample_only(sys, x0, u, t0);
    }
    SimulationResult<NX, NU, Sys::outputs, T> sim;
    sim.t.reserve(n_steps + 1);
    sim.x.reserve(n_steps + 1);
    sim.y.reserve(n_steps + 1);
    sim.u.reserve(n_steps + 1);

    ColVec<NX, T> x = x0;
    for (size_t k = 0; k <= n_steps; ++k) {
        sim.t.push_back(t0 + (static_cast<T>(k) * h)); // grid time, no running-sum drift
        sim.x.push_back(x);
        sim.y.push_back(sys.C * x + sys.D * u);
        sim.u.push_back(u);
        if (k < n_steps) {
            x = zoh.step(x, u);
        }
    }
    return sim;
}

/**
 * @brief Simulates a continuous LTI plant over a span at a step h, its input held, with the cached ZOH maps.
 *
 * Same as the n_steps overload; step count is the number of whole steps that fit
 * in the span (a span within rounding of n·h counts n). The final sample is at or
 * before @c tf — the partial last step is not taken; use @ref exact_lti_step for
 * a remainder shorter than @p h.
 *
 * @param sys    Continuous plant
 * @param x0     Initial state
 * @param u      Held input
 * @param t_span {t0, tf}
 * @param h      [s] Sample period
 * @return As the n_steps overload; only the initial sample, with success false, for a period or
 *         a span that is not finite and positive
 */
template<StateSpaceModel Sys>
SimulationResult<Sys::states, Sys::inputs, Sys::outputs, typename Sys::scalar> simulate_cached_zoh(
    const Sys&                                                    sys,
    const ColVec<Sys::states, typename Sys::scalar>&              x0,
    const ColVec<Sys::inputs, typename Sys::scalar>&              u,
    const damp::pair<typename Sys::scalar, typename Sys::scalar>& t_span,
    typename Sys::scalar                                          h
) {
    using T = Sys::scalar;
    const T span = t_span.second - t_span.first;
    if (!damp::finite_positive(h) || !damp::finite_positive(span)) {
        return detail::initial_sample_only(sys, x0, u, t_span.first);
    }
    const T      n_real = span / h;
    const size_t n_steps = static_cast<size_t>(damp::floor(n_real + (T{64} * eps<T>() * n_real))); // whole steps that fit
    return simulate_cached_zoh(sys, x0, u, h, n_steps, t_span.first);
}

/**
 * @brief Simulates a continuous LTI plant under a list of commands, each held over a control period, recording every fine step.
 *
 * For each control interval @p k, holds @p u_ctrl[k] and advances the plant with
 * the cached map @p n_fine times (plot stride @c h = control_period / n_fine).
 * Records every fine sample. @p u_ctrl.size() control holds are applied.
 *
 * @param sys      Continuous plant
 * @param x0       Initial state
 * @param u_ctrl   One input vector per control period (held for n_fine fine steps)
 * @param h_fine   [s] Fine sample period (the ZOH map is built for it here)
 * @param n_fine   Fine steps per control hold ( ≥ 1 )
 * @param t0       [s] Start time
 * @return SimulationResult with every fine sample; only the initial sample, with success false,
 *         when the maps fail (CachedZoh::success)
 */
template<StateSpaceModel Sys>
SimulationResult<Sys::states, Sys::inputs, Sys::outputs, typename Sys::scalar> simulate_cached_zoh_multirate(
    const Sys&                                                    sys,
    const ColVec<Sys::states, typename Sys::scalar>&              x0,
    const std::vector<ColVec<Sys::inputs, typename Sys::scalar>>& u_ctrl,
    typename Sys::scalar                                          h_fine,
    size_t                                                        n_fine,
    typename Sys::scalar                                          t0 = typename Sys::scalar{0}
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    using T = Sys::scalar;
    if (n_fine == 0) {
        n_fine = 1;
    }
    const ColVec<NU, T> u0 = u_ctrl.empty() ? ColVec<NU, T>{} : u_ctrl.front();
    const auto          zoh = CachedZoh<NX, NU, T>::from(sys, h_fine);
    if (!zoh.success) {
        return detail::initial_sample_only(sys, x0, u0, t0);
    }
    const size_t                              n_total = u_ctrl.size() * n_fine;
    SimulationResult<NX, NU, Sys::outputs, T> sim;
    sim.t.reserve(n_total + 1);
    sim.x.reserve(n_total + 1);
    sim.y.reserve(n_total + 1);
    sim.u.reserve(n_total + 1);

    ColVec<NX, T> x = x0;
    size_t        k_fine = 0;
    sim.t.push_back(t0);
    sim.x.push_back(x);
    sim.y.push_back(sys.C * x + sys.D * u0);
    sim.u.push_back(u0);

    for (size_t k = 0; k < u_ctrl.size(); ++k) {
        const ColVec<NU, T>& u = u_ctrl[k];
        for (size_t m = 0; m < n_fine; ++m) {
            x = zoh.step(x, u);
            ++k_fine;
            sim.t.push_back(t0 + (static_cast<T>(k_fine) * h_fine)); // grid time, no drift
            sim.x.push_back(x);
            sim.y.push_back(sys.C * x + sys.D * u);
            sim.u.push_back(u);
        }
    }
    return sim;
}

} // namespace damp::sim
