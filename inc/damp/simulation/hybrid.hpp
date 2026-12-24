// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file hybrid.hpp
 * @brief Simulates a piecewise-LTI plant driven by events, with an exact ZOH between them.
 *
 * A switched plant, such as a converter whose switch changes its equations at each PWM edge, is
 * linear in each mode: give each mode as a continuous `StateSpace` (`Ts` 0) in a `PiecewiseLTI`,
 * and `simulate_piecewise_lti` advances it exactly, with the matrix exponential (`Exact`), from one
 * event to the next, the input held over each interval. Two callbacks drive it: the schedule
 * returns the absolute time of the next event, and the event handler returns the mode, the input,
 * and the state from there on. A nonlinear plant (a drone, a flexible mechanism) stays on
 * `simulate` or `simulate_sampled`: don't force it into linear modes.
 *
 * @par Example
 * @code
 * // A buck converter, x = [i_L, v_C] and u = V_in: the switch on (mode 0), then off (mode 1)
 * constexpr double     L = 10e-6, C = 100e-6, R = 2.0;
 * constexpr StateSpace on{
 *     .A = Matrix{{0.0, -1.0 / L}, {1.0 / C, -1.0 / (R * C)}}, .B = Matrix{{1.0 / L}, {0.0}}, .C = Matrix{{0.0, 1.0}}};
 *
 * constexpr StateSpace off{.A = on.A, .B = Matrix{{0.0}, {0.0}}, .C = on.C};
 * const sim::PiecewiseLTI<2, 2, 1, 1> buck{.modes = {on, off}};
 *
 * constexpr double kPwm = 10e-6, kDuty = 0.4; // 100 kHz, 40 % on
 * const auto next_edge = [](double t, std::size_t mode, const auto& x, const auto& u) {
 *     return t + ((mode == 0 ? kDuty : 1.0 - kDuty) * kPwm); // the absolute time of the next edge
 * };
 * const auto toggle = [](double t, std::size_t mode, const auto& x, const auto& y, const auto& u) {
 *     return sim::HybridEventAction<2, 1>{.mode = 1 - mode, .u = u, .x = x};
 * };
 * const auto run = sim::simulate_piecewise_lti(buck, 0, ColVec{0.0, 0.0}, ColVec{12.0}, {0.0, 0.01}, next_edge, toggle);
 * // run.y[k][0] is v_C, settling near 0.4 · 12 V; run.mode[k] is the switch at each sample
 * @endcode
 *
 * By default a run records a sample at each event. Options with `.log = LogPolicy::FixedStride`
 * and an `.h_fine` also records every `h_fine` inside the intervals, for a ripple's waveform:
 * `HybridSimulationOptions{.log = LogPolicy::FixedStride, .h_fine = 1e-7}`. Write a long run of it with
 * `write_npy` rather than plotting it in HTML.
 *
 * @see Exact
 */

#include <cstddef>
#include <cstdint>
#include <vector>

#include "damp/backend.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"
#include "damp/simulation/cached_zoh.hpp"
#include "damp/simulation/integrator.hpp"
#include "damp/simulation/solver.hpp" // detail::step_count / grid_time
#include "damp/systems/state_space.hpp"

namespace damp::sim {

/**
 * @brief Says how often a piecewise-LTI run records a sample.
 */
enum class LogPolicy : std::uint8_t {
    EventsOnly,  ///< At each event (and endpoints)
    FixedStride, ///< Every h_fine inside segments, plus events
};

/**
 * @brief Sets what a piecewise-LTI run records and how many events it takes at most.
 */
template<typename T = double>
struct HybridSimulationOptions {
    LogPolicy   log = LogPolicy::EventsOnly; ///< Sampling density
    T           h_fine = T{0};               ///< [s] The spacing of the samples inside an interval, with FixedStride; > 0
    std::size_t max_events = 1'000'000;      ///< Stop (success false) after this many events
};

/**
 * @brief Holds a piecewise-LTI run: a SimulationResult's times, states, outputs, and inputs, and the mode at each sample.
 */
template<size_t NX, size_t NU, size_t NY, typename T = double>
struct [[nodiscard]] HybridSimulationResult {
    std::vector<T>             t{};    ///< Sample times
    std::vector<ColVec<NX, T>> x{};    ///< State at each sample
    std::vector<ColVec<NY, T>> y{};    ///< Output at each sample
    std::vector<ColVec<NU, T>> u{};    ///< Held input at each sample
    std::vector<std::size_t>   mode{}; ///< Active mode at each sample

    /**
     * @brief Says whether the run reached tf: false for max_events, an invalid mode or span, a
     *        non-finite mode, a mode whose cached ZOH map fails, or a non-advancing schedule.
     */
    bool success{true};

    std::size_t event_count{0}; ///< Events applied
};

/**
 * @brief Holds a switched plant's modes, each a continuous LTI model of the same sizes.
 */
template<size_t NModes, size_t NX, size_t NU, size_t NY, typename T = double>
struct PiecewiseLTI {
    damp::array<StateSpace<NX, NU, NY, T>, NModes> modes{}; ///< One continuous LTI model per mode
};

/**
 * @brief Gives the mode, the input, and the state a piecewise-LTI run takes from an event on.
 *
 * The event handler returns one, after the run has advanced exactly to the event's time.
 * All three fields replace the current mode, input, and state: a field left out is zero (mode 0,
 * u = 0, x = 0). To keep one, copy the callback's argument, e.g. `.x = x`.
 */
template<size_t NX, size_t NU, typename T = double>
struct HybridEventAction {
    std::size_t   mode{}; ///< Mode for the next segment
    ColVec<NU, T> u{};    ///< Input held over the next segment (ZOH)
    ColVec<NX, T> x{};    ///< State for the next segment: the event's x, or its projection / reset
};

namespace detail {

template<StateSpaceModel Sys>
constexpr ColVec<Sys::outputs, typename Sys::scalar> output_of(
    const Sys&                                       sys,
    const ColVec<Sys::states, typename Sys::scalar>& x,
    const ColVec<Sys::inputs, typename Sys::scalar>& u
) {
    return sys.C * x + sys.D * u;
}

template<size_t NX, size_t NU, size_t NY, typename T>
void push_sample(
    HybridSimulationResult<NX, NU, NY, T>& tr,
    T                                      t,
    const ColVec<NX, T>&                   x,
    const ColVec<NY, T>&                   y,
    const ColVec<NU, T>&                   u,
    std::size_t                            mode
) {
    tr.t.push_back(t);
    tr.x.push_back(x);
    tr.y.push_back(y);
    tr.u.push_back(u);
    tr.mode.push_back(mode);
}

template<size_t NX, size_t NU, typename T>
ColVec<NX, T> exact_step(
    const Exact<NX, T>&      exact,
    const Matrix<NX, NX, T>& A,
    const Matrix<NX, NU, T>& B,
    const ColVec<NX, T>&     x,
    const ColVec<NU, T>&     u,
    T                        h
) {
    if (!(h > T{0})) {
        return x;
    }
    return exact.evolve(A, B, x, u, h).x; // finite modes (checked on entry): the exponential succeeds
}

/**
 * @brief Whether a piecewise-LTI run can start: a finite span forward, a first mode in the table, and every mode's A and B
 *        finite, since a mode that is not would fail its exponential
 */
template<size_t NModes, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] bool piecewise_run_valid(const PiecewiseLTI<NModes, NX, NU, NY, T>& plant, std::size_t mode0, const damp::pair<T, T>& t_span) {
    const auto finite = [](T v) { return damp::isfinite(v); };
    bool       finite_modes = true;
    for (const auto& m : plant.modes) {
        finite_modes = finite_modes && mat::all_of(m.A, finite) && mat::all_of(m.B, finite);
    }
    return damp::isfinite(t_span.first) && damp::isfinite(t_span.second) && (t_span.second > t_span.first) && mode0 < NModes && finite_modes;
}

/**
 * @brief Advances @p x over the interval from @p t to @p t_next in the mode @p sys, the input @p u held, recording every
 *        h_fine inside it under LogPolicy::FixedStride; false where the fine steps' ZOH map fails
 */
template<StateSpaceModel Sys>
[[nodiscard]] bool advance_interval(
    HybridSimulationResult<Sys::states, Sys::inputs, Sys::outputs, typename Sys::scalar>& tr,
    const Sys&                                                                            sys,
    std::size_t                                                                           mode,
    ColVec<Sys::states, typename Sys::scalar>&                                            x,
    const ColVec<Sys::inputs, typename Sys::scalar>&                                      u,
    typename Sys::scalar                                                                  t,
    typename Sys::scalar                                                                  t_next,
    const HybridSimulationOptions<typename Sys::scalar>&                                  options
) {
    constexpr size_t NX = Sys::states;
    using T = Sys::scalar;
    const Exact<NX, T> exact{};
    if (options.log != LogPolicy::FixedStride || !damp::finite_positive(options.h_fine)) {
        x = exact_step(exact, sys.A, sys.B, x, u, t_next - t);
        return true;
    }
    // Fine samples at t + k·h_fine (no running-sum drift). Full fine steps
    // share one CachedZoh; a shorter final remainder uses Exact.
    const auto zoh = CachedZoh<NX, Sys::inputs, T>::from(sys.A, sys.B, options.h_fine);
    if (!zoh.success) {
        return false; // the exponential failed (e^{A h} past the range of T): the maps would hold the state
    }
    const std::size_t n_fine = step_count(t, t_next, options.h_fine);
    T                 t_cursor = t;
    for (std::size_t k = 1; k <= n_fine; ++k) {
        const T t_k = grid_time(t, t_next, options.h_fine, k, n_fine);
        const T h = t_k - t_cursor;
        x = (k < n_fine || h == options.h_fine) ? zoh.step(x, u) : exact_step(exact, sys.A, sys.B, x, u, h);
        t_cursor = t_k;
        if (k < n_fine) {
            push_sample(tr, t_cursor, x, output_of(sys, x, u), u, mode);
        }
    }
    return true;
}

/** @brief Records the sample after an event at @p t (same t, new discrete state): replaces the last one, if at t, else appends one. */
template<size_t NX, size_t NU, size_t NY, typename T>
void record_after_event(
    HybridSimulationResult<NX, NU, NY, T>& tr,
    T                                      t,
    const ColVec<NX, T>&                   x,
    const ColVec<NY, T>&                   y,
    const ColVec<NU, T>&                   u,
    std::size_t                            mode
) {
    if (!tr.t.empty() && tr.t.back() == t) {
        tr.x.back() = x;
        tr.y.back() = y;
        tr.u.back() = u;
        tr.mode.back() = mode;
    } else {
        push_sample(tr, t, x, y, u, mode);
    }
}

} // namespace detail

/**
 * @brief Simulates a piecewise-LTI plant, advanced exactly from one event to the next, the input held between them.
 *
 * @tparam NModes  Number of LTI modes
 * @tparam NX,NU,NY Dimensions
 * @tparam T       Scalar
 * @tparam Schedule  (T t, size_t mode, ColVec x, ColVec u) -> T t_next
 *                   Absolute time of the next event; must satisfy t_next > t
 *                   (or >= tf to finish). Clamped to tf. A non-advancing time
 *                   stops the run at t with `success` false.
 * @tparam OnEvent   (T t, size_t mode, ColVec x, ColVec y, ColVec u)
 *                   -> HybridEventAction  applied at each event at time t
 *                   (after the Exact advance onto t).
 *
 * @param plant     Mode table (continuous StateSpace, Ts == 0)
 * @param mode0     Initial mode index in [0, NModes)
 * @param x0        Initial state
 * @param u0        Initial input (held until first OnEvent change)
 * @param t_span    {t0, tf}
 * @param schedule  Next event time
 * @param on_event  Mode/input/state update at events
 * @param options   Logging and limits
 */
template<
    size_t NModes,
    size_t NX,
    size_t NU,
    size_t NY,
    typename T,
    typename Schedule,
    typename OnEvent>
HybridSimulationResult<NX, NU, NY, T> simulate_piecewise_lti(
    const PiecewiseLTI<NModes, NX, NU, NY, T>& plant,
    std::size_t                                mode0,
    const ColVec<NX, T>&                       x0,
    const ColVec<NU, T>&                       u0,
    const damp::pair<T, T>&                    t_span,
    Schedule&&                                 schedule,
    OnEvent&&                                  on_event,
    HybridSimulationOptions<T>                 options = {}
) {
    HybridSimulationResult<NX, NU, NY, T> tr{};
    if (!detail::piecewise_run_valid(plant, mode0, t_span)) {
        tr.success = false;
        return tr;
    }
    const T t0 = t_span.first;
    const T tf = t_span.second;

    std::size_t   mode = mode0;
    ColVec<NX, T> x = x0;
    ColVec<NU, T> u = u0;
    T             t = t0;

    const auto& sys0 = plant.modes[mode];
    detail::push_sample(tr, t, x, detail::output_of(sys0, x, u), u, mode);

    std::size_t events = 0;
    while (t < tf) {
        if (events >= options.max_events) {
            tr.success = false;
            break;
        }

        T t_next = schedule(t, mode, x, u);
        if (t_next > tf) {
            t_next = tf;
        }
        if (!damp::isfinite(t_next) || !(t_next > t)) {
            // A non-advancing schedule cannot be honoured: report it instead of
            // silently integrating the rest of the run open-loop in one mode.
            tr.success = false;
            break;
        }

        if (!detail::advance_interval(tr, plant.modes[mode], mode, x, u, t, t_next, options)) {
            tr.success = false;
            break;
        }
        t = t_next;

        const ColVec<NY, T> y = detail::output_of(plant.modes[mode], x, u);
        detail::push_sample(tr, t, x, y, u, mode);

        if (t >= tf) {
            break;
        }

        // Event at t: update mode / u / x for the next segment
        HybridEventAction<NX, NU, T> act = on_event(t, mode, x, y, u);
        if (act.mode >= NModes) {
            tr.success = false;
            break;
        }
        mode = act.mode;
        u = act.u;
        x = act.x;
        ++events;
        tr.event_count = events;

        // Re-log after projection / mode change (same t, new discrete state)
        detail::record_after_event(tr, t, x, detail::output_of(plant.modes[mode], x, u), u, mode);
    }

    return tr;
}

/**
 * @brief Exact open-loop step of a single continuous LTI system
 *
 * Host helper for piecewise-Exact SILs (also used by unit tests).
 */
template<StateSpaceModel Sys>
ColVec<Sys::states, typename Sys::scalar> exact_lti_step(
    const Sys&                                       sys,
    const ColVec<Sys::states, typename Sys::scalar>& x,
    const ColVec<Sys::inputs, typename Sys::scalar>& u,
    typename Sys::scalar                             h
) {
    using T = Sys::scalar;
    Exact<Sys::states, T> exact{};
    return detail::exact_step(exact, sys.A, sys.B, x, u, h);
}

/**
 * @brief Locate a state zero-crossing of g(x) on an Exact LTI segment
 *
 * Advances from @p x0 under constant @p u with the given continuous LTI system.
 * Assumes g(x0) and g(x(t1)) have opposite signs (or a root in between). Returns
 * the time in (t0, t1] where g crosses zero (bisection on Exact evaluations),
 * or @p t1 if there is no sign change.
 *
 * @tparam G Callable (ColVec<NX,T> const&) -> T
 * @param sys      Continuous LTI system advanced exactly over the segment
 * @param x0       State at @p t0
 * @param u        Input held constant over the segment
 * @param t0       [s] Segment start
 * @param t1       [s] Segment end
 * @param g        Guard function g(x); the crossing is where it changes sign
 * @param tol      [s] Bracket width to stop at; 0 (default) → 4·eps·max(|t0|, |t1|),
 *                 i.e. resolved to a few ULPs of the segment's own time scale.
 * @param max_iter Bisection cap.
 */
template<StateSpaceModel Sys, typename G>
[[nodiscard]] typename Sys::scalar locate_zero_crossing_exact(
    const Sys&                                       sys,
    const ColVec<Sys::states, typename Sys::scalar>& x0,
    const ColVec<Sys::inputs, typename Sys::scalar>& u,
    typename Sys::scalar                             t0,
    typename Sys::scalar                             t1,
    G&&                                              g,
    typename Sys::scalar                             tol = typename Sys::scalar{0},
    int                                              max_iter = 200
) {
    using T = Sys::scalar;
    // Sign tests, not products: ga·gb under/overflows for tiny or huge g.
    const auto same_side = [](T a, T b) { return (a > T{0} && b > T{0}) || (a < T{0} && b < T{0}); };
    const T    t_tol = (tol > T{0}) ? tol : T{4} * eps<T>() * damp::max(damp::abs(t0), damp::abs(t1));

    Exact<Sys::states, T> exact{};
    T                     ta = t0;
    T                     tb = t1;
    const T               ga = g(x0);
    if (same_side(ga, g(detail::exact_step(exact, sys.A, sys.B, x0, u, t1 - t0)))) {
        return t1; // no sign change — return endpoint
    }
    for (int i = 0; i < max_iter && (tb - ta) > t_tol; ++i) {
        const T tm = ta + ((tb - ta) / T{2});
        if (!(tm > ta && tm < tb)) {
            break;
        }
        const T gm = g(detail::exact_step(exact, sys.A, sys.B, x0, u, tm - t0));
        if (same_side(ga, gm)) {
            ta = tm;
        } else {
            tb = tm;
        }
    }
    return ta + ((tb - ta) / T{2});
}

} // namespace damp::sim
