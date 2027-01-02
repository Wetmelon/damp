// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file solver.hpp
 * @brief Solves an ODE over a time span with a fixed or an adaptive step, and keeps its trajectory.
 *
 * @defgroup solver ODE Solver Wrappers
 * @brief Solves ODEs on the host with a fixed or an adaptive step, over the integrators.
 *
 * Two layers. The integrators (`RK4`, `DP45`, `TRBDF2`, `Exact`, and the rest) each take one step
 * of dx/dt = f(t, x): they are in `control.hpp`, allocate nothing, and run on a target, as a model
 * inside an observer or a plant inside a test. The solvers of this header step an integrator
 * across a time span and keep every step in a `std::vector`: they are host only,
 * `#include <damp/workbench.hpp>`, and the simulations call them. Which call for which job:
 * - a fixed step, any integrator: `sim::fixed_solve<sim::RK4>(f, x0, {t0, tf}, h)`, or a
 *   `FixedStepSolver` for callbacks and events;
 * - an adaptive step, as MATLAB®'s ode45: `sim::adaptive_solve<sim::DP45>(f, x0, {t0, tf})`,
 *   `RK23` for a cheap one, or `TRBDF2`; an `AdaptiveStepSolver` for zero crossings, callbacks,
 *   and events;
 * - a continuous LTI plant stepped many times at one period with its input held: `CachedZOH`,
 *   the matrix exponential once and a product per step;
 * - one step on a target, nothing stored: the integrator itself, `sim::RK4<NX>{}.evolve(f, x, t, h)`.
 *
 * @par Example
 * @code
 * // A Van der Pol oscillator, dx/dt = f(t, x)
 * const auto f = [](double t, const ColVec<2>& x) { return ColVec{x[1], ((1.0 - (x[0] * x[0])) * x[1]) - x[0]}; };
 * const ColVec x0{2.0, 0.0};
 *
 * // A fixed step: RK4 every 10 ms
 * const auto fixed = sim::fixed_solve<sim::RK4>(f, x0, {0.0, 10.0}, 0.01);
 *
 * // An adaptive step, as MATLAB's ode45: DP45 at SciPy's default tolerances, or at tighter ones
 * const auto adaptive = sim::adaptive_solve<sim::DP45>(f, x0, {0.0, 10.0});
 * const auto tight = sim::adaptive_solve<sim::DP45>(f, x0, {0.0, 10.0}, {.atol = 1e-8, .rtol = 1e-6});
 * for (const auto& [t, x] : adaptive) {
 *     // each accepted step's time and state
 * }
 *
 * // On a target: one step of the integrator, nothing stored
 * const ColVec x_next = sim::RK4<2>{}.evolve(f, x0, 0.0, 0.001).x;
 * @endcode
 *
 * Every solve returns a `SolveResult`: the times and the states, and `success`, false on a step of
 * 0 or less, a span that ends before it starts, an adaptive step that could not meet its
 * tolerances, or a state that stops being finite, the result ending at the last good state. An
 * adaptive solve takes only an integrator with an error estimate of its own (`DP45`, `RK23`, or
 * `TRBDF2`); a fixed-step one such as `RK4` is refused at compile time, since its error is always
 * zero. Its tolerances default to SciPy's `solve_ivp`: `atol` 1e-6 and `rtol` 1e-3, a number for
 * every state or a `ColVec` of one each.
 */

#include <cstddef>
#include <functional>
#include <iterator>
#include <limits>
#include <vector>

#include "damp/backend.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/simulation/integrator.hpp"

namespace damp::sim {

namespace detail {

/**
 * @brief Number of steps of size @p h that cover [t0, tf]
 *
 * A trailing partial step counts once; a remainder within 64·eps·n of a whole
 * step count (the rounding of (tf − t0)/h, e.g. 0.3/0.1 = 2.9999999999999996), or
 * within the rounding of t0 and tf themselves (a control period late in a long run),
 * does not add a sliver step. Callers place step k at t0 + k·h (not a running
 * sum) and land the last one exactly on tf, so time labels do not drift.
 */
template<typename T>
[[nodiscard]] constexpr size_t step_count(T t0, T tf, T h) {
    const T n = (tf - t0) / h;
    if (!damp::finite_positive(n)) {
        return 0;
    }
    const T ends = T{2} * eps<T>() * (damp::max(damp::abs(t0), damp::abs(tf)) / h); // the rounding of t0 and tf, in steps
    return static_cast<size_t>(damp::ceil(n - damp::max(T{64} * eps<T>() * n, damp::min(ends, T{0.25}))));
}

/** @brief Time of step @p k of @p n on the uniform grid t0 + k·h, with the last step exactly at tf. */
template<typename T>
[[nodiscard]] constexpr T grid_time(T t0, T tf, T h, size_t k, size_t n) {
    return (k >= n) ? tf : t0 + (static_cast<T>(k) * h);
}

/** @brief f, counting each evaluation in @p n. */
template<size_t NX, typename T, typename F>
[[nodiscard]] auto counted_rhs(const F& f, size_t& n) {
    return [&f, &n](T t, const ColVec<NX, T>& x) -> ColVec<NX, T> {
        ++n;
        return f(t, x);
    };
}

/** @brief Returns the IntegrationResult of a step, of a plain integrator's or of an FSAL pair's. */
template<size_t NX, typename T>
[[nodiscard]] constexpr const IntegrationResult<NX, T>& result_of(const IntegrationResult<NX, T>& step) {
    return step;
}
template<size_t NX, typename T, size_t NS>
[[nodiscard]] constexpr const IntegrationResult<NX, T>& result_of(const FsalStep<NX, T, NS>& step) {
    return step.result;
}

/**
 * @brief Steps from (t, x) by h: an FsalStep for a first-same-as-last pair, from its first stage where @p first holds it
 *
 * @p first is left holding f(t, x), which stays the first stage of a shorter step from there. After an
 * accepted step the caller puts the last stage in it, or nothing where f or the state may have changed.
 */
template<typename Integrator, typename F, size_t NX, typename T>
auto step_from(const Integrator& integrator, const F& f, const ColVec<NX, T>& x, T t, T h, damp::optional<ColVec<NX, T>>& first) {
    if constexpr (FsalPair<Integrator, NX, T>) {
        if (!first) {
            first = f(t, x);
        }
        return integrator.evolve(f, x, t, h, *first);
    } else {
        return integrator.evolve(f, x, t, h);
    }
}

} // namespace detail

/**
 * @brief Holds an ODE solve's times and states, and whether it reached the end of its span.
 *
 * The points are the solve's steps from x0 on, or the times of `AdaptiveOptions::t_eval` where it is
 * given.
 *
 * A range-based for reads it as pairs of a time and a state: `for (const auto& [t, x] : result)`.
 *
 * @tparam NX Number of states
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct [[nodiscard]] SolveResult {
    std::vector<T>             t; ///< Time points
    std::vector<ColVec<NX, T>> x; ///< State vectors at each time point

    bool   success = true; ///< false on invalid input (h ≤ 0, tf < t0), adaptive-control failure, or a state that stops being finite: the result ends at the last good one
    size_t nfev = 0;       ///< Evaluations of f, as SciPy's solve_ivp counts them: the steps' stages, accepted and rejected, and the first step's choice
    size_t n_accepted = 0; ///< Accepted steps (adaptive solvers only)
    size_t n_rejected = 0; ///< Rejected steps (adaptive solvers only)

    /** @brief Steps through the pairs of a time and a state, for a range-based for. */
    struct Iterator {
        using iterator_category = std::forward_iterator_tag;
        using difference_type = std::ptrdiff_t;
        using value_type = damp::pair<T, const ColVec<NX, T>&>;
        using reference = value_type;

        Iterator(const std::vector<T>* t_vec, const std::vector<ColVec<NX, T>>* x_vec, size_t idx)
            : t_vec_(t_vec), x_vec_(x_vec), idx_(idx) {}

        reference operator*() const { return {(*t_vec_)[idx_], (*x_vec_)[idx_]}; }

        Iterator& operator++() {
            ++idx_;
            return *this;
        }

        Iterator operator++(int) {
            Iterator tmp = *this;
            ++idx_;
            return tmp;
        }

        bool operator==(const Iterator& other) const { return idx_ == other.idx_; }
        bool operator!=(const Iterator& other) const { return idx_ != other.idx_; }

    private:
        const std::vector<T>*             t_vec_;
        const std::vector<ColVec<NX, T>>* x_vec_;
        size_t                            idx_;
    };

    Iterator begin() const { return Iterator(&t, &x, 0); }
    Iterator end() const { return Iterator(&t, &x, t.size()); }

    /** @brief Returns the number of recorded points. */
    size_t size() const { return t.size(); }
};

/**
 * @brief Solves an ODE with any integrator at a fixed step, with a callback after each step, an early stop, and events.
 *
 * DP45 and RK23 are first-same-as-last pairs: the last stage of a step is the first of the next, so
 * a step after the first costs six evaluations of f with DP45 and three with RK23, and gives the
 * same states. The solver evaluates f afresh at every step where a step callback or an event
 * detector is set, since either may change what f reads, and where rounding put the last stage
 * beside the next step's time, since f may jump between the two. Each solve() starts afresh, so a
 * simulation that solves from one tick to the next sees each new command.
 *
 * @tparam NX             Number of states
 * @tparam T              Scalar type
 * @tparam IntegratorType Integrator struct (e.g., RK4<NX,T>)
 */
template<size_t NX, typename T, typename IntegratorType>
class FixedStepSolver {
public:
    explicit FixedStepSolver(IntegratorType integrator, T step_size = T(0.01))
        : integrator_(integrator), h_(step_size) {}

    /**
     * @brief Solves dx/dt = f(t, x) over [t0, tf].
     *
     * @param f      Right-hand side callable: f(t, x) -> ColVec<NX,T>
     * @param x0     Initial state
     * @param t_span Pair {t0, tf}
     * @return SolveResult with full time/state history
     */
    template<typename F>
    SolveResult<NX, T> solve(const F& f, const ColVec<NX, T>& x0, const damp::pair<T, T>& t_span) const {
        // Reset multi-step integrators if they have a reset() method
        if constexpr (requires { integrator_.reset(); }) {
            integrator_.reset();
        }

        SolveResult<NX, T> result;
        const T            t0 = t_span.first;
        const T            tf = t_span.second;
        T                  t = t0;
        ColVec<NX, T>      x = x0;

        result.t.push_back(t);
        result.x.push_back(x);
        if (!damp::finite_positive(h_) || !damp::isfinite(t0) || !damp::isfinite(tf) || !(tf >= t0)) {
            result.success = false; // forward integration with a positive step only
            return result;
        }

        // Step k lands on t0 + k·h (no running-sum drift); the last lands exactly on tf.
        const size_t n_steps = detail::step_count(t0, tf, h_);
        result.t.reserve(n_steps + 1);
        result.x.reserve(n_steps + 1);

        const auto                    counted = detail::counted_rhs<NX, T>(f, result.nfev);
        damp::optional<ColVec<NX, T>> first{}; // an FSAL pair's first stage f(t, x), where it is known
        for (size_t k = 1; k <= n_steps; ++k) {
            const T                        t_next = detail::grid_time(t0, tf, h_, k, n_steps);
            const IntegrationResult<NX, T> step_result = take_step(counted, x, t, t_next, first);
            if (!step_result.success || !mat::all_of(step_result.x, [](T v) { return damp::isfinite(v); })) {
                result.success = false; // implicit stage not converged or singular, or the plant diverged: stop at the last good state
                break;
            }

            t = t_next;
            x = step_result.x;
            result.t.push_back(t);
            result.x.push_back(x);
            if (after_step(t, x, result)) {
                break;
            }
        }

        return result;
    }

    /** @brief Sets the callback run after each step. */
    template<typename Callback>
    void set_on_step(Callback&& cb) {
        on_step_ = damp::forward<Callback>(cb);
    }

    /** @brief Sets the condition that stops the solve early, when it returns true. */
    template<typename Condition>
    void set_stop_condition(Condition&& cond) {
        stop_condition_ = damp::forward<Condition>(cond);
    }

    /**
     * @brief Sets the event detector, which may replace the state or stop the solve.
     *
     * The callable returns a struct or a tuple of `(bool triggered, ColVec<NX, T> new_state, bool stop)`.
     * When triggered, the state is replaced; on stop, the solve ends.
     */
    template<typename Detector>
    void set_event_detector(Detector&& det) {
        event_detector_ = damp::forward<Detector>(det);
    }

    /** @brief Sets the step h. */
    void set_step_size(T h) { h_ = h; }
    /** @brief Returns the step h. */
    [[nodiscard]] T step_size() const { return h_; }

private:
    /**
     * @brief Steps from (t, x) to t_next, a multistep method restarted first where that is not a step of h
     *
     * @p first is an FSAL pair's f(t, x) where it is known, and is left f(t_next, x⁺) where that is.
     */
    template<typename F>
    IntegrationResult<NX, T> take_step(const F& f, const ColVec<NX, T>& x, T t, T t_next, damp::optional<ColVec<NX, T>>& first) const {
        // A multistep integrator's coefficients assume the step h: a final step of another length is its first.
        if constexpr (requires { integrator_.reset(); }) {
            if (damp::abs((t_next - t) - h_) > T{64} * eps<T>() * (damp::abs(t_next) + h_)) {
                integrator_.reset();
            }
        }
        T          t_stage = t; // where f was last evaluated
        const auto staged = [&](T at, const ColVec<NX, T>& x_at) {
            t_stage = at;
            return f(at, x_at);
        };
        const auto step = detail::step_from(integrator_, staged, x, t, t_next - t, first);
        first.reset();
        if constexpr (detail::FsalPair<IntegratorType, NX, T>) {
            // The last stage is at t + (t_next − t), which rounding can leave an ulp off t_next: where f
            // jumps at t_next, that is f before the jump. One evaluation more is the cost of a miss.
            if (t_stage == t_next && !on_step_ && !event_detector_) {
                first = step.last_stage();
            }
        }
        return detail::result_of(step);
    }

    /**
     * @brief Runs the callbacks after a step to (t, x): the step callback, the event detector, which may replace x (and the
     *        state last recorded) and restarts a multistep method then, and the stop condition; true where the solve stops
     */
    bool after_step(T t, ColVec<NX, T>& x, SolveResult<NX, T>& result) const {
        if (on_step_) {
            on_step_(t, x);
        }
        if (event_detector_) {
            auto [triggered, new_state, stop] = event_detector_(t, x);
            if (triggered) {
                x = new_state;
                result.x.back() = x;
                if constexpr (requires { integrator_.reset(); }) {
                    integrator_.reset(); // the history before the jump in x is not the past of the new state
                }
            }
            if (stop) {
                return true;
            }
        }
        return stop_condition_ && stop_condition_(t, x);
    }

    mutable IntegratorType integrator_; ///< The method, mutable for a multistep one's history
    T                      h_;          ///< [s] The step

    /** @brief The callback run after each step. */
    std::function<void(T, const ColVec<NX, T>&)> on_step_;

    /** @brief The condition that ends the solve where true. */
    std::function<bool(T, const ColVec<NX, T>&)> stop_condition_;

    /** @brief The event detector, which returns (triggered, new state, stop). */
    std::function<damp::tuple<bool, ColVec<NX, T>, bool>(T, const ColVec<NX, T>&)> event_detector_;
};
/** @brief Deduces a FixedStepSolver's size and scalar from its integrator. */
template<template<size_t, typename> class Int, size_t NX, typename T>
FixedStepSolver(Int<NX, T>, T) -> FixedStepSolver<NX, T, Int<NX, T>>;

template<template<size_t, typename> class Int, size_t NX, typename T>
FixedStepSolver(Int<NX, T>) -> FixedStepSolver<NX, T, Int<NX, T>>;

/**
 * @brief Solves dx/dt = f(t, x) over a span with an integrator at a fixed step, in one call.
 *
 * @tparam Method Integrator template (e.g. RK4, Heun, TRBDF2)
 * @param f       Right-hand side: f(t, x) → ColVec
 * @param x0      Initial state
 * @param t_span  {t0, tf}
 * @param h       [s] Step size
 */
template<template<size_t, typename> class Method, size_t NX, typename T, typename F>
SolveResult<NX, T> fixed_solve(const F& f, const ColVec<NX, T>& x0, const damp::pair<T, T>& t_span, T h) {
    FixedStepSolver solver(Method<NX, T>{}, h);
    return solver.solve(f, x0, t_span);
}

/**
 * @brief Holds an adaptive solve's local-error tolerance, one number for every state or one per state.
 *
 * Built from a number, which every state takes, or from a `ColVec`, one per state, as SciPy's
 * `solve_ivp` takes `atol` and `rtol`.
 *
 * @tparam NX State dimension
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct ErrorTolerance {
    ColVec<NX, T> v{}; ///< Tolerance of each state

    /** @brief Gives every state the tolerance @p s. */
    constexpr ErrorTolerance(T s = T{0}) {
        for (size_t i = 0; i < NX; ++i) {
            v[i] = s;
        }
    }

    /** @brief Gives each state its own tolerance. */
    constexpr ErrorTolerance(const ColVec<NX, T>& c) : v(c) {}

    /** @brief Takes a brace list: one value for every state, or NX values, one per state. */
    constexpr ErrorTolerance(std::initializer_list<T> il) {
        if (il.size() == 1) {
            const T s = *il.begin();
            for (size_t i = 0; i < NX; ++i) {
                v[i] = s;
            }
        } else {
            size_t i = 0;
            for (const T& c : il) {
                if (i < NX) {
                    v[i] = c;
                }
                ++i;
            }
        }
    }

    [[nodiscard]] constexpr T  operator[](size_t i) const { return v[i]; }
    [[nodiscard]] constexpr T& operator[](size_t i) { return v[i]; }
};

/**
 * @brief Sets an adaptive solve's tolerances and step limits.
 *
 * Defaults match SciPy `solve_ivp` / `RK45`:
 * - atol = 1e-6, rtol = 1e-3 (scalar broadcast, or pass a ColVec per component)
 * - max_step unbounded (`numeric_limits::max()`)
 * - step growth factors safety=0.9, min_factor=0.2, max_factor=10
 * - first_step = 0 → Hairer / SciPy `select_initial_step` from f(t0, x0)
 * - Gustafsson PI step controller after the first accepted step
 *
 * `t_eval` asks for the state at given times, as `solve_ivp`'s does: finite, increasing, and in
 * [t0, tf], its ends included. The result then holds those times alone, and a solve that stops early
 * the ones it reached. Left out, the result holds x0 and every step. The steps are the same either
 * way: a time inside a step is read from the pair's dense output, at no evaluation of f, and with
 * `TRBDF2`, which has none, from one shorter step, which `nfev` counts.
 *
 * @code
 * // The state at four times, whatever steps the solve takes
 * const auto run = sim::adaptive_solve<sim::DP45>(f, x0, {0.0, 10.0}, {.t_eval = {0.0, 1.0, 5.0, 10.0}});
 * @endcode
 *
 * @note Compare with SciPy's `scipy.integrate.solve_ivp(…, t_eval, atol, rtol, first_step, max_step)`.
 * @see "Solving Ordinary Differential Equations I" (Hairer, Nørsett & Wanner), §II.4
 * @see "Control-theoretic techniques for stepsize selection in implicit Runge-Kutta methods" (Gustafsson, 1994), ACM TOMS 20(4)
 *
 * @tparam NX State dimension
 * @tparam T  Scalar type
 */
template<size_t NX, typename T = double>
struct AdaptiveOptions {
    ErrorTolerance<NX, T> atol{static_cast<T>(1e-6)};               ///< Absolute local-error tolerance (scalar or ColVec)
    ErrorTolerance<NX, T> rtol{static_cast<T>(1e-3)};               ///< Relative local-error tolerance (scalar or ColVec)
    T                     first_step = T{0};                        ///< Initial h; 0 → Hairer select_initial_step
    T                     min_step = T{0};                          ///< Floor on h; 0 → 10·ε·max(|t0|, |tf|)
    T                     max_step = std::numeric_limits<T>::max(); ///< Ceiling on h (SciPy: inf)
    T                     safety = static_cast<T>(0.9);             ///< Step-size safety factor
    T                     min_factor = static_cast<T>(0.2);         ///< Min h shrink/grow factor per attempt
    T                     max_factor = T{10};                       ///< Max h grow factor (SciPy RK45)
    size_t                max_nfev = 10'000'000;                    ///< Cap on evaluations of f
    bool                  fail_on_min_step = true;                  ///< Fail if error still exceeds tol at min_step
    std::vector<T>        t_eval{};                                 ///< [s] Times to record the state at, in place of every step
};

/**
 * @brief Solves an ODE with an adaptive step, with zero crossings, a callback after each step, an early stop, and events.
 *
 * Steps an integrator with an error estimate of its own (`AdaptiveStepIntegrator`), and adjusts h
 * so that the weighted RMS of the local error stays at most 1, as SciPy and Hairer do:
 * @f[
 *   s_i = \mathrm{atol}_i + \mathrm{rtol}_i \max(|x_i|, |x^+_i|), \qquad
 *   \lVert e \rVert = \sqrt{\tfrac{1}{N_X} \textstyle\sum_i (e_i / s_i)^2}
 * @f]
 *
 * Step-size control:
 * - First h from Hairer §II.4 / SciPy `select_initial_step` when
 *   `first_step == 0` (order-aware, uses f(t0,x0) and a trial f).
 * - After the first accepted step: Gustafsson PI controller
 *   `factor ∝ err^{-0.7/k} · err_prev^{0.4/k}` (k = error_order).
 * - On reject / first step: pure I-control `factor ∝ err^{-1/k}`.
 *
 * DP45 and RK23 are first-same-as-last pairs: the solver carries the last stage
 * of an accepted step to the next as its first, and keeps the first stage across
 * a rejected step, so a step costs six evaluations of f with DP45 and three with
 * RK23. It evaluates f afresh after a located zero crossing, and at every step
 * where a step callback or an event detector is set, since either may change
 * what f reads (simulate() updates the held command there, and a detector may
 * switch a mode). Each solve() starts afresh.
 *
 * Zero crossings are located by bisection on the pair's dense output over the
 * accepted step (DP45's continuous extension of order 4, RK23's cubic Hermite
 * interpolant), at no evaluation of f, and on the integrated trajectory for
 * TRBDF2 (each probe one step from the start of the accepted step). The
 * earliest crossing among all registered functions ends the step, at the first
 * bisection point past the sign change. Fixed-step integrators
 * (RK4, …) are rejected at compile time — their `error` is always zero and
 * would freeze h at the initial guess.
 *
 * Prefer adaptive_solve for the common case; keep this class when you
 * need events, zero-crossings, or per-step callbacks.
 *
 * | Method  | Use when                         |
 * |---------|----------------------------------|
 * | DP45    | Non-stiff default (MATLAB® ode45) |
 * | RK23    | Cheap non-stiff (ode23)          |
 * | TRBDF2  | ode23tb scheme; its fixed-point stages limit h on stiff plants as an explicit method's stability does |
 *
 * @note Compare with SciPy's `scipy.integrate.solve_ivp`, its `atol` and `rtol` error control.
 * @see "Solving Ordinary Differential Equations I" (Hairer, Nørsett & Wanner), §II.4
 * @see "Control-theoretic techniques for stepsize selection in implicit Runge-Kutta methods" (Gustafsson, 1994), ACM TOMS 20(4)
 *
 * @tparam NX             Number of states
 * @tparam T              Scalar type
 * @tparam IntegratorType Integrator modelling @ref AdaptiveStepIntegrator
 */
template<size_t NX, typename T, typename IntegratorType>
    requires AdaptiveStepIntegrator<IntegratorType, NX, T>
class AdaptiveStepSolver {
private:
    static constexpr bool fsal = detail::FsalPair<IntegratorType, NX, T>;

    /** @brief The earliest zero crossing over a step, where one was found. */
    struct [[nodiscard]] CrossingResult {
        bool          found = false; ///< A function changed sign over the step
        T             time = T(0);   ///< [s] The first bisection point past the change
        ColVec<NX, T> x{};           ///< The state there
    };

    /** @brief How far a solve has come, and what its step control remembers. */
    struct Progress {
        T             t{}; ///< [s] The time reached
        ColVec<NX, T> x{}; ///< The state there

        T tf{};    ///< [s] The span's end
        T h{};     ///< [s] The step to try next
        T h_min{}; ///< [s] The floor on h
        T h_max{}; ///< [s] The ceiling on h

        damp::optional<ColVec<NX, T>> first{};          ///< An FSAL pair's first stage f(t, x), where it is known
        T                             error_old = T{0}; ///< The last accepted step's error norm; 0 before one
        size_t                        rejections = 0;   ///< Steps rejected since the last accepted one
    };

    /** @brief A step to try. */
    struct Trial {
        T    h{};                 ///< [s] Its length
        T    t_end{};             ///< [s] Its end, tf itself on the last step
        bool at_min_step = false; ///< A full step of h_min, which cannot be made shorter
    };

    /** @brief What a tried step came to. */
    enum class Outcome {
        accepted, ///< Within the tolerances, or as short as it may be
        rejected, ///< To be tried again, shorter
        failed,   ///< As short as it may be, and not within the tolerances
    };

    static constexpr size_t kMaxRejections = 100; ///< Steps rejected in a row before a solve fails

    // ---- members ------------------------------------------------------------------------

    mutable IntegratorType integrator_; ///< The method, with an error estimate of its own
    AdaptiveOptions<NX, T> opts_;       ///< The tolerances and step limits

    /** @brief The callback run after each accepted step. */
    std::function<void(T, const ColVec<NX, T>&)> on_step_;

    /** @brief The condition that ends the solve where true. */
    std::function<bool(T, const ColVec<NX, T>&)> stop_condition_;

    /** @brief The event detector, which returns (triggered, new state, stop). */
    std::function<damp::tuple<bool, ColVec<NX, T>, bool>(T, const ColVec<NX, T>&)> event_detector_;

    /** @brief The functions whose sign changes end a step. */
    std::vector<std::function<T(T, const ColVec<NX, T>&)>> zero_crossings_;

public:
    // ---- constructors -------------------------------------------------------------------

    /**
     * @brief Constructs the solver on @p integrator with SciPy's options, or the ones given.
     */
    explicit AdaptiveStepSolver(IntegratorType integrator, AdaptiveOptions<NX, T> opts = {})
        : integrator_(damp::move(integrator)), opts_(damp::move(opts)) {}

    // ---- the solve ----------------------------------------------------------------------

    /**
     * @brief Solves dx/dt = f(t, x) over [t0, tf] with an adaptive step.
     *
     * @param f      Right-hand side callable: f(t, x) -> ColVec<NX,T>
     * @param x0     Initial state
     * @param t_span Pair {t0, tf}
     * @return SolveResult with full time/state history
     */
    template<typename F>
    SolveResult<NX, T> solve(const F& f, const ColVec<NX, T>& x0, const damp::pair<T, T>& t_span) const {
        if constexpr (requires { integrator_.reset(); }) {
            integrator_.reset();
        }

        const T            t0 = t_span.first;
        const T            tf = t_span.second;
        SolveResult<NX, T> result;
        result.t.push_back(t0);
        result.x.push_back(x0);
        if (!damp::isfinite(t0) || !damp::isfinite(tf) || !(tf >= t0) || !options_valid() || !output_times_valid(t0, tf)) {
            result.success = false; // forward integration only, with usable options
            return result;
        }
        if (!opts_.t_eval.empty() && opts_.t_eval.front() > t0) {
            result.t.clear(); // x0 is not asked for
            result.x.clear();
        }
        result.t.reserve(1000);
        result.x.reserve(1000);

        const auto counted = detail::counted_rhs<NX, T>(f, result.nfev);
        Progress   now = start(counted, x0, t0, tf);
        while (now.t < tf) {
            const Trial trial = next_trial(now);
            if (result.nfev >= opts_.max_nfev || now.rejections >= kMaxRejections || !damp::finite_positive(trial.h)) {
                result.success = false;
                return result;
            }
            const auto step = detail::step_from(integrator_, counted, now.x, now.t, trial.h, now.first);
            switch (judge(now, trial, detail::result_of(step))) {
                case Outcome::accepted:
                    if (advance(counted, now, trial, step, result)) {
                        return result;
                    }
                    break;
                case Outcome::rejected:
                    ++result.n_rejected;
                    break;
                case Outcome::failed:
                    result.success = false;
                    return result;
            }
        }
        return result;
    }

    // ---- zero crossings, callbacks, and events ------------------------------------------

    /** @brief Adds a function whose zero crossings end a step, located by bisection. */
    template<typename ZCF>
    void add_zero_crossing(ZCF&& zcf) {
        zero_crossings_.push_back(damp::forward<ZCF>(zcf));
    }

    /** @brief Sets the callback run after each accepted step. */
    template<typename Callback>
    void set_on_step(Callback&& cb) {
        on_step_ = damp::forward<Callback>(cb);
    }

    /** @brief Sets the condition that stops the solve early, when it returns true. */
    template<typename Condition>
    void set_stop_condition(Condition&& cond) {
        stop_condition_ = damp::forward<Condition>(cond);
    }

    /** @brief Sets the event detector, which returns (triggered, new state, stop), as FixedStepSolver's does. */
    template<typename Detector>
    void set_event_detector(Detector&& det) {
        event_detector_ = damp::forward<Detector>(det);
    }

    // ---- options ------------------------------------------------------------------------

    /**
     * @brief Returns whether the options can drive a solve: tolerances, first and min step finite and ≥ 0, and max step, safety, and the step factors finite and > 0.
     *
     * solve() fails on any other, and on a `t_eval` that is not finite, increasing, and in its span.
     */
    [[nodiscard]] constexpr bool options_valid() const {
        for (size_t i = 0; i < NX; ++i) {
            if (!damp::finite_non_negative(opts_.atol[i]) || !damp::finite_non_negative(opts_.rtol[i])) {
                return false;
            }
        }
        return damp::finite_non_negative(opts_.first_step) && damp::finite_non_negative(opts_.min_step) && damp::finite_positive(opts_.max_step)
            && damp::finite_positive(opts_.safety) && damp::finite_positive(opts_.min_factor) && damp::finite_positive(opts_.max_factor);
    }

    /** @brief Replaces the options: the tolerances, the step limits, and the cap on evaluations. */
    void set_options(AdaptiveOptions<NX, T> opts) { opts_ = damp::move(opts); }
    /** @brief Returns the options. */
    [[nodiscard]] const AdaptiveOptions<NX, T>& options() const { return opts_; }

private:
    /** @brief Returns whether `t_eval` is finite, increasing, and in [t0, tf]. */
    [[nodiscard]] bool output_times_valid(T t0, T tf) const {
        for (size_t i = 0; i < opts_.t_eval.size(); ++i) {
            const T t = opts_.t_eval[i];
            if (!damp::isfinite(t) || t < t0 || t > tf || (i > 0 && !(t > opts_.t_eval[i - 1]))) {
                return false;
            }
        }
        return true;
    }

    // ---- step control -------------------------------------------------------------------

    /** @brief Returns the solve at its start: the limits on h, and the first h, given or chosen from f(t0, x0). */
    template<typename F>
    [[nodiscard]] Progress start(const F& f, const ColVec<NX, T>& x0, T t0, T tf) const {
        Progress now{.t = t0, .x = x0, .tf = tf};
        // Auto min-step: a few ULPs of the largest |t| in the span (relative, so the
        // floor scales with the time units).
        now.h_min = (opts_.min_step > T{0}) ? opts_.min_step : T{10} * eps<T>() * damp::max(damp::abs(t0), damp::abs(tf));
        now.h_max = opts_.max_step;
        // std::clamp is UB when lo > hi — swap rather than poison the controller.
        if (now.h_min > now.h_max) {
            damp::swap(now.h_min, now.h_max);
        }
        T h = opts_.first_step;
        if (!(h > T{0})) {
            const ColVec<NX, T> f0 = f(t0, x0);
            h = select_initial_step(f, t0, x0, f0, tf - t0, now.h_max);
            now.first = f0;
        }
        now.h = damp::clamp(h, now.h_min, now.h_max);
        return now;
    }

    /** @brief Hairer §II.4 / SciPy select_initial_step — order-aware h0 from f(t0,x0). */
    template<typename F>
    [[nodiscard]] T select_initial_step(const F& f, T t0, const ColVec<NX, T>& x0, const ColVec<NX, T>& f0, T span, T h_max) const {
        if (!(span > T{0})) {
            return T{0};
        }
        const T d0 = weighted_rms(x0, x0, x0);
        const T d1 = weighted_rms(f0, x0, x0);

        T h0 = (d0 < static_cast<T>(1e-5) || d1 < static_cast<T>(1e-5)) ? static_cast<T>(1e-6) : static_cast<T>(0.01) * d0 / d1;
        h0 = damp::min({h0, span, h_max});
        if (!(h0 > T{0})) {
            return damp::min(span, h_max);
        }

        const ColVec<NX, T> x1 = x0 + h0 * f0;
        const ColVec<NX, T> f1 = f(t0 + h0, x1);
        const T             d2 = weighted_rms(f1 - f0, x0, x0) / h0;

        T h1;
        if (d1 <= static_cast<T>(1e-15) && d2 <= static_cast<T>(1e-15)) {
            h1 = damp::max(static_cast<T>(1e-6), h0 * static_cast<T>(1e-3));
        } else {
            // Hairer: h1^p · max(d1, d2) = 0.01 with p the local-error order. SciPy
            // writes 1/(error_estimator_order + 1), which is the same p (5 for DP45).
            h1 = damp::pow(static_cast<T>(0.01) / damp::max(d1, d2), T{1} / static_cast<T>(IntegratorType::error_order));
        }

        return damp::min({T{100} * h0, h1, span, h_max});
    }

    /**
     * @brief Returns the next step to try: h, never shorter than h_min while there is a full min-step of room left, and
     *        ending exactly at tf where it reaches it
     */
    [[nodiscard]] static Trial next_trial(const Progress& now) {
        const T remaining = now.tf - now.t;
        T       h = damp::min(now.h, remaining);
        if (remaining > now.h_min && h < now.h_min) {
            h = now.h_min;
        }
        const bool last_step = !(h < remaining);
        if (last_step) {
            h = remaining;
        }
        // "At min step" only for a full h_min attempt.
        const bool at_min_step = h <= now.h_min * (T{1} + T{10} * eps<T>()) && remaining > now.h_min;
        return {.h = h, .t_end = last_step ? now.tf : now.t + h, .at_min_step = at_min_step};
    }

    /** @brief Weighs a tried step's error against the tolerances, and sets the h to try next. */
    [[nodiscard]] Outcome judge(Progress& now, const Trial& trial, const IntegrationResult<NX, T>& step) const {
        const T error_norm = weighted_rms(step.error, now.x, step.x);
        // A non-finite estimate (stage overflow, f undefined) or a failed step (an implicit stage
        // that did not converge) is a rejection that must shrink h.
        const bool finite = step.success && damp::isfinite(error_norm);
        const bool within_tol = finite && error_norm <= T{1};
        if (!within_tol && trial.at_min_step && (opts_.fail_on_min_step || !finite)) {
            return Outcome::failed;
        }

        const T factor = finite ? step_factor(error_norm, now.error_old, within_tol, now.rejections > 0) : opts_.min_factor;
        now.h = damp::clamp(trial.h * factor, now.h_min, now.h_max);
        if (!(within_tol || trial.at_min_step)) {
            ++now.rejections; // error_old stays, for the next accept
            return Outcome::rejected;
        }
        now.rejections = 0;
        if (error_norm > T{0}) {
            now.error_old = error_norm;
        }
        return Outcome::accepted;
    }

    /**
     * @brief Returns the factor on h after a step of a finite error norm: Gustafsson PI on accept (with prior error), pure I
     *        on reject and on the first step
     *
     * The local error is O(h^k), k = error_order, and its norm is scaled to a target of 1.
     */
    [[nodiscard]] T step_factor(T error_norm, T error_old, bool within_tol, bool last_rejected) const {
        constexpr T inv_k = T{1} / T{IntegratorType::error_order};
        T           factor = opts_.max_factor;
        if (error_norm > T{0}) {
            if (within_tol && error_old > T{0}) {
                // PI: safety · err^{-0.7/k} · err_old^{0.4/k}
                factor = opts_.safety * damp::pow(error_norm, -static_cast<T>(0.7) * inv_k) * damp::pow(error_old, static_cast<T>(0.4) * inv_k);
            } else {
                // Pure I: safety · err^{-1/k}
                factor = opts_.safety * damp::pow(error_norm, -inv_k);
            }
            factor = damp::clamp(factor, opts_.min_factor, opts_.max_factor);
        }
        // After a rejection, do not grow on the next accepted step (SciPy RK).
        if (within_tol && last_rejected) {
            factor = damp::min(factor, T{1});
        }
        return factor;
    }

    /**
     * @brief SciPy-style weighted RMS: rms(v_i / (atol_i + rtol_i * max(|x_i|, |x_new_i|)))
     * Scale is floored away from zero so atol=rtol=0 with a zero state cannot 0/0 → NaN.
     */
    [[nodiscard]] constexpr T weighted_rms(const ColVec<NX, T>& v, const ColVec<NX, T>& x, const ColVec<NX, T>& x_new) const {
        T sum_sq = T{0};
        for (size_t i = 0; i < NX; ++i) {
            const T scale = opts_.atol[i] + opts_.rtol[i] * damp::max(damp::abs(x[i]), damp::abs(x_new[i]));
            const T denom = (scale > T{0}) ? scale : std::numeric_limits<T>::min();
            const T r = v[i] / denom;
            sum_sq += r * r;
        }
        return damp::sqrt(sum_sq / T{NX});
    }

    // ---- an accepted step ---------------------------------------------------------------

    /** @brief Moves to an accepted step's end, or to the first zero crossing in it, and records what is asked for; true where the solve stops. */
    template<typename F, typename Step>
    bool advance(const F& f, Progress& now, const Trial& trial, const Step& step, SolveResult<NX, T>& result) const {
        const CrossingResult crossing = earliest_crossing(f, now.x, now.t, step, trial.h, trial.t_end);
        const T              t_new = crossing.found ? crossing.time : trial.t_end;
        const auto&          t_eval = opts_.t_eval; // the result's next time is t_eval[result.size()]
        while (result.size() < t_eval.size() && t_eval[result.size()] < t_new) {
            const T t = t_eval[result.size()];
            result.x.push_back(state_inside(f, now.x, now.t, step, trial.h, t));
            result.t.push_back(t);
        }

        now.t = t_new;
        now.x = crossing.found ? crossing.x : detail::result_of(step).x;
        now.first.reset();
        if constexpr (fsal) {
            // f at the step's end is the next step's first stage, unless the step ends short of it at a
            // crossing, or a callback may change the state or what f reads.
            if (!crossing.found && !on_step_ && !event_detector_) {
                now.first = step.last_stage();
            }
        }
        ++result.n_accepted;
        const bool stop = after_step(now);
        if (t_eval.empty() || (result.size() < t_eval.size() && t_eval[result.size()] == t_new)) {
            result.t.push_back(now.t);
            result.x.push_back(now.x);
        }
        return stop;
    }

    /** @brief Runs the callbacks after a step: the event detector may replace the state; true where the solve stops. */
    bool after_step(Progress& now) const {
        if (on_step_) {
            on_step_(now.t, now.x);
        }
        if (event_detector_) {
            auto [triggered, new_state, stop] = event_detector_(now.t, now.x);
            if (triggered) {
                now.x = new_state;
            }
            if (stop) {
                return true;
            }
        }
        return stop_condition_ && stop_condition_(now.t, now.x);
    }

    /** @brief Returns the state at @p t inside a step of h from (t_a, x_a): an FSAL pair's dense output, or a shorter step to it. */
    template<typename F, typename Step>
    ColVec<NX, T> state_inside(const F& f, const ColVec<NX, T>& x_a, T t_a, const Step& step, T h, T t) const {
        if constexpr (fsal) {
            return IntegratorType::dense_output(x_a, h, step, damp::min((t - t_a) / h, T{1}));
        } else {
            return integrator_.evolve(f, x_a, t_a, t - t_a).x;
        }
    }

    // ---- zero crossings -----------------------------------------------------------------

    [[nodiscard]] static constexpr bool opposite_signs(T a, T b) {
        return (a > T{0} && b < T{0}) || (a < T{0} && b > T{0});
    }

    /** @brief Earliest sign change of any registered zero-crossing function over the accepted step [t_a, t_b] of size h. */
    template<typename F, typename Step>
    CrossingResult earliest_crossing(const F& f, const ColVec<NX, T>& x_a, T t_a, const Step& step, T h, T t_b) const {
        CrossingResult       best{};
        const ColVec<NX, T>& x_b = detail::result_of(step).x;
        for (const auto& zcf : zero_crossings_) {
            const T z_a = zcf(t_a, x_a);
            if (!opposite_signs(z_a, zcf(t_b, x_b))) {
                continue;
            }
            const CrossingResult c = locate_crossing(f, zcf, x_a, t_a, z_a, step, h, t_b);
            if (!best.found || c.time < best.time) {
                best = c;
            }
        }
        return best;
    }

    /**
     * @brief Bisection on the step's dense output (an FSAL pair) or on the integrated trajectory
     * x(τ) = evolve(f, x_a, t_a, τ − t_a) (TRBDF2).
     * Keeps z(lo) on z_a's side and returns hi — the first point at or past the
     * crossing — so the recorded state has crossed and is not re-detected.
     */
    template<typename F, typename Step>
    CrossingResult locate_crossing(
        const F&                                         f,
        const std::function<T(T, const ColVec<NX, T>&)>& zcf,
        const ColVec<NX, T>&                             x_a,
        T                                                t_a,
        T                                                z_a,
        const Step&                                      step,
        T                                                h,
        T                                                t_b
    ) const {
        T             lo = t_a;
        T             hi = t_b;
        ColVec<NX, T> x_hi = detail::result_of(step).x;
        // Resolve the time to a few ULPs of the step's end-point magnitude.
        const T t_tol = T{4} * eps<T>() * damp::max(damp::abs(t_a), damp::abs(t_b));
        for (int iter = 0; iter < 200 && (hi - lo) > t_tol; ++iter) {
            const T mid = lo + ((hi - lo) / T{2});
            if (!(mid > lo && mid < hi)) {
                break;
            }
            const ColVec<NX, T> x_mid = state_inside(f, x_a, t_a, step, h, mid);
            const T             z_mid = zcf(mid, x_mid);
            if (z_mid != T{0} && !opposite_signs(z_a, z_mid)) {
                lo = mid;
            } else {
                hi = mid;
                x_hi = x_mid;
            }
        }
        return {true, hi, x_hi};
    }
};

/** @brief Deduces an AdaptiveStepSolver's size and scalar from its integrator. */
template<template<size_t, typename> class Int, size_t NX, typename T>
AdaptiveStepSolver(Int<NX, T>, AdaptiveOptions<NX, T>) -> AdaptiveStepSolver<NX, T, Int<NX, T>>;

template<template<size_t, typename> class Int, size_t NX, typename T>
AdaptiveStepSolver(Int<NX, T>) -> AdaptiveStepSolver<NX, T, Int<NX, T>>;

/**
 * @brief Solves dx/dt = f(t, x) over a span with an adaptive step, in one call.
 *
 * Builds `Method<NX, T>`, steps it with an `AdaptiveStepSolver`, and returns the trajectory. The
 * method has an error estimate of its own (`DP45`, `RK23`, or `TRBDF2`), and the tolerances
 * default to SciPy's `solve_ivp`.
 *
 * @code
 * const auto f = [](double t, const ColVec<2>& x) { return ColVec{x[1], -x[0]}; };
 * const ColVec x0{1.0, 0.0};
 * const auto y = sim::adaptive_solve<sim::DP45>(f, x0, {0.0, 1.0}); // SciPy's tolerances
 * const auto z = sim::adaptive_solve<sim::TRBDF2>(f, x0, {0.0, 1.0}, {.atol = 1e-8, .rtol = 1e-6});
 * const auto w = sim::adaptive_solve<sim::DP45>(f, x0, {0.0, 1.0},
 *                                               sim::AdaptiveOptions<2>{.atol = ColVec{1e-12, 1e-3}, .rtol = 1e-6});
 * @endcode
 *
 * @tparam Method Integrator template (DP45, RK23, or TRBDF2)
 * @param f       Right-hand side: f(t, x) → ColVec
 * @param x0      Initial state
 * @param t_span  {t0, tf}
 * @param opts    Adaptive tolerances and step limits
 */
template<template<size_t, typename> class Method, size_t NX, typename T, typename F>
    requires AdaptiveStepIntegrator<Method<NX, T>, NX, T>
SolveResult<NX, T> adaptive_solve(
    const F&                f,
    const ColVec<NX, T>&    x0,
    const damp::pair<T, T>& t_span,
    AdaptiveOptions<NX, T>  opts = {}
) {
    AdaptiveStepSolver solver(Method<NX, T>{}, damp::move(opts));
    return solver.solve(f, x0, t_span);
}

} // namespace damp::sim
