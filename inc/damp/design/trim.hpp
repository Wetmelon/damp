// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file trim.hpp
 * @brief Finds the operating point where a nonlinear model rests, at design time: design::trim.
 *
 * design::trim finds x and u where ẋ = f(x, u) is 0 (or a given ẋ), with some states and inputs
 * held at known values and some outputs y = h(x, u) at targets: the point design::linearize then
 * linearizes about. The point in and out is one OperatingPoint.
 *
 * @code
 * // The pendulum held still at 0.5 rad: θ fixed, θ̇ and τ found
 * constexpr auto held = design::trim(pendulum, design::OperatingPoint{.x = {0.5, 0.0}}, design::FixedStates{0});
 * constexpr auto lin = design::linearize(pendulum, held.operating_point);
 * @endcode
 */

#include "damp/backend.hpp"
#include "damp/design/detail/field.hpp"
#include "damp/design/detail/trim_design.hpp"
#include "damp/design/linearization.hpp" // IWYU pragma: export (JacobianStep, and the linearization a trim feeds)
#include "damp/design/options.hpp"
#include "damp/design/tracked_outputs.hpp"  // IWYU pragma: export
#include "damp/design/trim_types.hpp"       // IWYU pragma: export
#include "damp/systems/operating_point.hpp" // IWYU pragma: export

namespace damp::design {

/**
 * @struct FixedStates
 * @brief Holds the listed states at their `OperatingPoint` values during a trim, as in
 *        `FixedStates{0, 2}`.
 *
 * The other states are free, and the trim moves them from their `OperatingPoint` values, its
 * initial guess. Left out (or `FixedStates{}`), no state is fixed. An index that is out of range or
 * listed twice is refused with `DesignStatus::bad_index_lists`.
 *
 * @tparam N Number of fixed state indices
 */
template<size_t N = 0>
struct FixedStates {
    static constexpr size_t listed = N;    ///< Number of fixed state indices
    using option_kind = kind::FixedStates; ///< Design option kind
    size_t states[N]{};                    ///< Indices of the states held at the point's values, each once
};

/** @brief Holds no state: no list. */
template<>
struct FixedStates<0> {
    static constexpr size_t listed = 0;    ///< Number of fixed state indices
    using option_kind = kind::FixedStates; ///< Design option kind
};

/** @brief FixedStates{0, 2}: N from the indices, as TrackedOutputs{…} takes its count. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
FixedStates(I, Rest...) -> FixedStates<1 + sizeof...(Rest)>;
/** @brief FixedStates{{0, 2}} and FixedStates{.states = {0, 2}}: N from the braces. */
template<size_t N>
FixedStates(size_t (&&)[N]) -> FixedStates<N>;

/**
 * @struct FixedInputs
 * @brief Holds the listed inputs at their `OperatingPoint` values during a trim, as in
 *        `FixedInputs{0}`.
 *
 * The other inputs are free, and the trim moves them from their `OperatingPoint` values, its
 * initial guess. Left out (or `FixedInputs{}`), no input is fixed. An index that is out of range or
 * listed twice is refused with `DesignStatus::bad_index_lists`.
 *
 * @tparam N Number of fixed input indices
 */
template<size_t N = 0>
struct FixedInputs {
    static constexpr size_t listed = N;    ///< Number of fixed input indices
    using option_kind = kind::FixedInputs; ///< Design option kind
    size_t inputs[N]{};                    ///< Indices of the inputs held at the point's values, each once
};

/** @brief Holds no input: no list. */
template<>
struct FixedInputs<0> {
    static constexpr size_t listed = 0;    ///< Number of fixed input indices
    using option_kind = kind::FixedInputs; ///< Design option kind
};

/** @brief FixedInputs{0}: N from the indices. */
template<typename I, typename... Rest>
    requires(damp::is_integral_v<I> && (damp::is_integral_v<Rest> && ...))
FixedInputs(I, Rest...) -> FixedInputs<1 + sizeof...(Rest)>;
/** @brief FixedInputs{{0, 1}} and FixedInputs{.inputs = {0, 1}}: N from the braces. */
template<size_t N>
FixedInputs(size_t (&&)[N]) -> FixedInputs<N>;

/**
 * @struct StateDerivative
 * @brief Gives the state derivative ẋ that a trim solves for, such as a steady climb or a constant
 *        drift, in place of rest (ẋ = 0).
 *
 * Give one entry per state: `StateDerivative{0.0, 1.5}` or `StateDerivative{{0.0, 1.5}}`. The count
 * comes from the list, and the scalar from its first entry (`double` for an integer). Left out, the
 * trim solves for @f$\dot x = 0@f$. A count other than the model's states does not compile, and an
 * entry that is not finite is refused with `DesignStatus::invalid_parameter`.
 *
 * The point found is then not at rest, on purpose. `design::linearize` there keeps that ẋ as its
 * `drift`, and a design that builds a law or a filter about the point refuses the linearization
 * with `DesignStatus::not_at_rest`. Its Jacobians are for analysis, or for a law about a
 * trajectory.
 */
template<size_t NX = 1, typename T = double>
struct StateDerivative {
    static constexpr size_t states = NX;       ///< Number of state derivative entries
    using option_kind = kind::StateDerivative; ///< Design option kind
    detail::ListField<NX, T> values{};         ///< ẋ, one entry per state, in x's units per second
};

/** @brief StateDerivative{0.0, 1.5}: NX from the list, the scalar from its first entry (double for an integer). */
template<typename P, typename... Rest>
    requires(damp::is_arithmetic_v<P> && (damp::is_arithmetic_v<Rest> && ...))
StateDerivative(P, Rest...) -> StateDerivative<1 + sizeof...(Rest), damp::conditional_t<damp::is_integral_v<P>, double, P>>;
/** @brief StateDerivative{{0.0, 1.5}} and StateDerivative{.values = {…}}: NX and the scalar from the braces. */
template<size_t NX, typename T>
StateDerivative(T (&&)[NX]) -> StateDerivative<NX, T>;

/**
 * @brief Finds an operating point `(x, u)` of a nonlinear model where `ẋ = f(x, u)` equals 0 (or a
 *        given `StateDerivative`) while holding fixed states, fixed inputs, and output targets.
 *
 * Finds the state and input at which a nonlinear model rests, as an operating point to linearize it
 * about. The model is @f$\dot x = f(x, u),\; y = h(x, u)@f$, in continuous time. You fix some states
 * and inputs and give some outputs a target, and the trim solves for the other states and inputs. It
 * returns a `TrimResult`: test its `success`, then pass its `operating_point` to `design::linearize`.
 *
 * @code
 * // A pendulum, θ from straight down: x = [θ, ω], u = torque [N·m]
 * constexpr double kGL = 9.81;     // [1/s²] g/ℓ
 * constexpr double kDamping = 0.2; // [1/s]
 * constexpr double kInertia = 0.5; // [kg·m²]
 * constexpr auto   pendulum = [](const ColVec<2>& x, const ColVec<1>& u) {
 *     return ColVec{x[1], (-kGL * damp::sin(x[0])) - (kDamping * x[1]) + (u[0] / kInertia)};
 * };
 *
 * // Held still at 0.5 rad: θ fixed, ω and the torque found (τ = I·(g/ℓ)·sin θ)
 * constexpr auto held = design::trim(pendulum, design::OperatingPoint{.x = {0.5, 0.0}}, design::FixedStates{0});
 * static_assert(held.success); // the linearization does not carry the trim's status: test it here
 * constexpr auto lin = design::linearize(pendulum, held.operating_point);
 * @endcode
 *
 * The system must be square: as many free entries as equations
 * @f$r = [f(x, u) - \dot x;\; y_i - \text{target}_i] = 0@f$. So the fixed states, the fixed inputs,
 * and the outputs held at a target must together number the model's inputs. Any other count does
 * not compile. To hold an output at a target, give the measurement after the model and the target
 * in the point's `.y`: `design::trim(plant, sensor, design::OperatingPoint{.x = {}, .u = {}, .y = {60.0}})`
 * finds the input and the state that read 60 there.
 *
 * The answer is certified: each equation must hold to the rounding of its terms, or to the
 * `RestTolerance` entry for it. Otherwise the status is `not_converged`, and `operating_point` holds
 * the last iterate. The search may have ended in a local minimum that is not a root, because the model
 * has no equilibrium where you asked or the guess was too far from it. Or the model's evaluation
 * rounds by more than the size of its terms (large constants that cancel, a state carried on a large
 * offset). A `RestTolerance` is for that second case.
 *
 * The trim finds one point, the one the search reaches from the guess. A model with several, such
 * as a pendulum that hangs or stands upright, gives the one near the guess. The trim does not bound
 * the entries. As in `design::linearize`, use units in which small coordinates are of order 1,
 * because the scale of each entry has a floor of one unit.
 *
 * The point of a trim that converged with `ẋ = 0` is at rest: `LinearizationResult::at_rest()`
 * allows twice the bound of the trim's certificate, and reads a `RestTolerance` as given, so give
 * `design::linearize` the one the trim took. Two points are not at rest, and a design that builds a
 * law or a filter about one refuses its linearization with `DesignStatus::not_at_rest`: the last
 * iterate of a trim that did not converge, and the point of a trim with a `StateDerivative`. The
 * linearization does not carry the trim's status, so test the trim's own `success` first.
 *
 * @see "An Algorithm for Least-Squares Estimation of Nonlinear Parameters" (Marquardt, 1963),
 *      SIAM J. Appl. Math. 11(2): the damped step and the rule for its damping, μ below
 * @see "The Levenberg-Marquardt Algorithm: Implementation and Theory" (Moré, 1978), Lecture
 *      Notes in Mathematics 630: the scaling D and the step by QR of [J; μ·D]
 * @see "Numerical Methods for Unconstrained Optimization and Nonlinear Equations" (Dennis &
 *      Schnabel, 1983), §7.2: stopping on the residual and on the step
 * @note Compare with MATLAB®'s `findop` with `operspec` (Simulink Control Design®) and
 *       python-control's `find_operating_point`: `FixedStates` and `FixedInputs` correspond to
 *       `Known` flags, and `OperatingPoint::y` and `TrackedOutputs` to output specifications. Both
 *       stop on their solvers' tolerances. Damp's search goes on to the residual's rounding, and a
 *       certificate then decides, which a `RestTolerance` widens.
 *
 * @par Options
 * - `OperatingPoint`: the values of the fixed entries, the initial guess for the free ones, and in
 *   `.y` the output targets. With a `.y` every output is held at its target, or only those a
 *   `TrackedOutputs` lists. A field left out is 0, and without an `OperatingPoint` the guess is the
 *   origin.
 * - `TrackedOutputs`: the outputs held at their `.y` targets.
 * - `RestTolerance`: widens the certificate, with `.drift` for each ẋ equation and `.output` for
 *   each output held, against its target. It does not end the search, which still goes on to the
 *   residual's rounding, so the point is as near the root as the model resolves. An equation can
 *   stall inside its tolerance, for example on a quantized output whose steps pull every iteration
 *   their way. The trim then holds that equation, to first order, and drives the others to their
 *   rounding. Give `design::linearize` the same tolerance, and the certified point passes
 *   `at_rest()`.
 *
 * @param dynamics Continuous nonlinear dynamics ẋ = f(x, u) (`Dynamics`).
 * @param output   Nonlinear measurement map y = h(x, u) (`Measurement`), whose outputs `.y` holds.
 * @param opts     Trailing options, in any order, at most one of each kind (`OperatingPoint`,
 *                 `FixedStates`, `FixedInputs`, `TrackedOutputs`, `StateDerivative`,
 *                 `JacobianStep`, `RestTolerance`).
 * @return Trim result (@ref TrimResult) holding the solved `operating_point` (x, u, and y = h(x, u)),
 *         iteration count, and status.
 *
 * @par Errors
 * - `invalid_parameter`: an entry of the guess, the targets, or the `StateDerivative` is not finite,
 *   the `JacobianStep` is not finite and positive, or an entry of the `RestTolerance` is negative
 *   or not finite.
 * - `non_finite_model`: the model or its Jacobian is not finite at the guess.
 * - `bad_index_lists`: an index of `FixedStates`, `FixedInputs`, or `TrackedOutputs` is out of range or
 *   listed twice.
 * - `not_converged`: the residual of an equation is past the certificate's bound (Algorithm).
 *
 * @par Algorithm
 * Levenberg–Marquardt on the free entries of `x` and `u`, scaled. Each step solves the damped
 * least-squares system @f$[W J;\; \mu D]\,\delta = [-W r;\; 0]@f$ by Householder QR, without forming
 * @f$J^\top J@f$. A step is taken when it lowers @f$\|W r\|@f$, and @f$\mu@f$ is then divided by 4.
 * Otherwise @f$\mu@f$ is multiplied by 4. `J` comes from the model's `jacobian(x, u)` when it has one,
 * else from central differences. `W` scales each equation by the size of its terms @f$s_i@f$ at the
 * current point, so equations in different units count alike. `D` scales each unknown by the largest
 * norm of its column so far (Moré), so the step does not depend on the unknowns' units. The search
 * stops when the residual reaches the rounding of its terms, when a step is below the rounding of the
 * entries, when no step lowers @f$\|W r\|@f$ (@f$\mu^2 > 1/\varepsilon@f$), or after 100 steps.
 *
 * The certificate then holds each equation to
 * @f[
 *   |r_i| \le \max\bigl(64(N_X + N_U)\,\varepsilon\,s_i,\; \text{tol}_i\bigr), \qquad
 *   s_i = \sum_j |\partial r_i/\partial v_j|\max(|v_j|, 1) + |\text{target}_i|,
 * @f]
 * with @f$v = [x; u]@f$. @f$s_i@f$ is the size of the terms that form the equation, and
 * @f$\text{tol}_i@f$ is the `RestTolerance` entry for it, 0 without one.
 */
template<typename F, typename H, typename... Opts>
    requires(!detail::design_option<H>)
[[nodiscard]] constexpr auto trim(const F& dynamics, const H& output, const Opts&... opts) {
    detail::trim_options::check<Opts...>();
    return detail::trim_checked<detail::ModelOutput::measurement>(dynamics, output, opts...);
}

/**
 * @brief Finds an operating point `(x, u)` of nonlinear dynamics where `ẋ = f(x, u)` equals 0 (or a
 *        given `StateDerivative`), with no output targets.
 *
 * Takes the options of `trim(dynamics, output, opts...)` except `TrackedOutputs` and an
 * `OperatingPoint` with a `.y`, which need the measurement. The fixed states and inputs together
 * number the model's inputs. The result's `operating_point` has no `.y`.
 *
 * @param dynamics Continuous nonlinear dynamics ẋ = f(x, u) (`Dynamics`).
 * @param opts     Trailing options, in any order, at most one of each kind (`OperatingPoint`,
 *                 `FixedStates`, `FixedInputs`, `StateDerivative`, `JacobianStep`,
 *                 `RestTolerance`).
 * @return Trim result (@ref TrimResult) holding solved x and u (no y), iteration count, and status.
 */
template<typename F, typename... Opts>
    requires detail::starts_with_option<Opts...>
[[nodiscard]] constexpr auto trim(const F& dynamics, const Opts&... opts) {
    detail::trim_options::check<Opts...>();
    return detail::trim_checked<detail::ModelOutput::none>(dynamics, detail::NoMeasurement{}, opts...);
}

} // namespace damp::design
