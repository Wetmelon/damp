# Integrators and cached ZOH

Integrates an ODE with a fixed step: Euler, BDF2, TR-BDF2, trapezoidal, Runge–Kutta, and Dormand–Prince. Solves an ODE over a time span with a fixed or an adaptive step, and keeps its trajectory. Steps a continuous LTI plant with a cached ZOH map: the matrix exponential once, then many steps.

Header <damp/simulation/integrator.hpp>, Header <damp/simulation/solver.hpp>, Header <damp/simulation/cached_zoh.hpp>, Category Analysis and simulation

## Overview

Two layers. The integrators (`RK4`, `DP45`, `TRBDF2`, `Exact`, and the rest) each take one step of dx/dt = f(t, x): they are in `control.hpp`, allocate nothing, and run on a target, as a model inside an observer or a plant inside a test. The solvers of this header step an integrator across a time span and keep every step in a `std::vector`: they are host only, `#include <damp/workbench.hpp>`, and the simulations call them. Which call for which job:

- a fixed step, any integrator: `sim::fixed_solve<sim::RK4>(f, x0, {t0, tf}, h)`, or a `FixedStepSolver` for callbacks and events;

- an adaptive step, as MATLAB®'s ode45: `sim::adaptive_solve<sim::DP45>(f, x0, {t0, tf})`, `RK23` for a cheap one, or `TRBDF2`; an `AdaptiveStepSolver` for zero crossings, callbacks, and events;

- a continuous LTI plant stepped many times at one period with its input held: `CachedZOH`, the matrix exponential once and a product per step;

- one step on a target, nothing stored: the integrator itself, `sim::RK4<NX>{}.evolve(f, x, t, h)`.

#### Example

```cpp
// A Van der Pol oscillator, dx/dt = f(t, x)
const auto f = [](double t, const ColVec<2>& x) { return ColVec{x[1], ((1.0 - (x[0] * x[0])) * x[1]) - x[0]}; };
const ColVec x0{2.0, 0.0};

// A fixed step: RK4 every 10 ms
const auto fixed = sim::fixed_solve<sim::RK4>(f, x0, {0.0, 10.0}, 0.01);

// An adaptive step, as MATLAB's ode45: DP45 at SciPy's default tolerances, or at tighter ones
const auto adaptive = sim::adaptive_solve<sim::DP45>(f, x0, {0.0, 10.0});
const auto tight = sim::adaptive_solve<sim::DP45>(f, x0, {0.0, 10.0}, {.atol = 1e-8, .rtol = 1e-6});
for (const auto& [t, x] : adaptive) {
    // each accepted step's time and state
}

// On a target: one step of the integrator, nothing stored
const ColVec x_next = sim::RK4<2>{}.evolve(f, x0, 0.0, 0.001).x;
```

Every solve returns a `SolveResult`: the times and the states, and `success`, false on a step of 0 or less, a span that ends before it starts, an adaptive step that could not meet its tolerances, or a state that stops being finite, the result ending at the last good state. An adaptive solve takes only an integrator with an error estimate of its own (`DP45`, `RK23`, or `TRBDF2`); a fixed-step one such as `RK4` is refused at compile time, since its error is always zero. Its tolerances default to SciPy's `solve_ivp`: `atol` 1e-6 and `rtol` 1e-3, a number for every state or a `ColVec` of one each.

`Exact` computes the matrix exponential again at every step. When the step h is fixed and the input is held over it, as between a law's ticks, `CachedZOH` forms $A_d = e^{A h}$ and $B_d = \int_0^h e^{A\tau} B \, d\tau$ once, and each step is then a product, $x^+ = A_d x + B_d u$: the same step as `Exact`'s, far cheaper. `simulate_cached_zoh` records a run at one held input, and `simulate_cached_zoh_multirate` holds each of a list of commands over a control period and records every fine step.

```cpp
// A mass on a spring, x = [position, speed] and u = force, stepped every 0.1 ms
constexpr StateSpace sys{.A = Matrix{{0.0, 1.0}, {-4.0, -0.8}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
const auto zoh = sim::CachedZOH<2, 1>::from(sys, 1e-4); // the exponential, once
ColVec x{0.0, 0.0};
const ColVec u{1.0}; // held
for (int k = 0; k < 1000; ++k) {
    x = zoh.step(x, u);
}
// Or the whole run at once: the times, states, and outputs over 0.1 s
const auto run = sim::simulate_cached_zoh(sys, ColVec{0.0, 0.0}, u, 1e-4, 1000);
```

## Functions

- `sim::fixed_solve<Method>(f, x0, t_span, h);`: Solves dx/dt = f(t, x) over a span with an integrator at a fixed step, in one call.

```cpp
template<template<size_t, typename> class Method, size_t NX, typename T, typename F>
SolveResult<NX, T> fixed_solve(const F& f,
                               const ColVec<NX, T>& x0,
                               const damp::pair<T, T>& t_span,
                               T h);
```

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side: f(t, x) → `ColVec`. |
| `x0` | Initial state. |
| `t_span` | {t0, tf}. |
| `h` | [s] Step size. |

- `sim::adaptive_solve<Method>(f, x0, t_span, opts);`: Solves dx/dt = f(t, x) over a span with an adaptive step, in one call.

```cpp
template<template<size_t, typename> class Method, size_t NX, typename T, typename F>
    requires AdaptiveStepIntegrator<Method<NX, T>, NX, T>
SolveResult<NX, T> adaptive_solve(const F& f,
                                  const ColVec<NX, T>& x0,
                                  const damp::pair<T, T>& t_span,
                                  AdaptiveOptions<NX, T> opts = {});
```

Builds `Method<NX, T>`, steps it with an `AdaptiveStepSolver`, and returns the trajectory. The method has an error estimate of its own (`DP45`, `RK23`, or `TRBDF2`), and the tolerances default to SciPy's `solve_ivp`.

```cpp
const auto f = [](double t, const ColVec<2>& x) { return ColVec{x[1], -x[0]}; };
const ColVec x0{1.0, 0.0};
const auto y = sim::adaptive_solve<sim::DP45>(f, x0, {0.0, 1.0}); // SciPy's tolerances
const auto z = sim::adaptive_solve<sim::TRBDF2>(f, x0, {0.0, 1.0}, {.atol = 1e-8, .rtol = 1e-6});
const auto w = sim::adaptive_solve<sim::DP45>(f, x0, {0.0, 1.0},
                                              sim::AdaptiveOptions<2>{.atol = ColVec{1e-12, 1e-3}, .rtol = 1e-6});
```

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side: f(t, x) → `ColVec`. |
| `x0` | Initial state. |
| `t_span` | {t0, tf}. |
| `opts` | Adaptive tolerances and step limits. |

- `sim::simulate_cached_zoh(sys, x0, u, h, n_steps, t0);`: Simulates a continuous LTI plant for a number of steps of h, its input held, with the cached ZOH maps.

```cpp
template<StateSpaceModel Sys>
SimulationResult<Sys::states, Sys::inputs, Sys::outputs, Sys::scalar> simulate_cached_zoh(
    const Sys& sys,
    const ColVec<Sys::states, Sys::scalar>& x0,
    const ColVec<Sys::inputs, Sys::scalar>& u,
    Sys::scalar h,
    size_t n_steps,
    Sys::scalar t0 = typename Sys::scalar{0});
```

Forms `CachedZOH` once, then records `n_steps` + 1 samples (initial plus each post-step state). Input `u` is held constant for the whole run — the dense-plotting case when the command does not change between samples.

| Argument | Meaning |
| --- | --- |
| `sys` | Continuous plant (Ts == 0). |
| `x0` | Initial state. |
| `u` | Held input. |
| `h` | [s] Sample / plot period. |
| `n_steps` | Number of discrete steps. |
| `t0` | [s] Start time for the time vector (default 0). |

Returns: `SimulationResult` with t, x, y, u histories; only the initial sample, with success false, when the maps fail (`CachedZOH::success`: a step not finite and positive, or a plant whose exponential fails).

- `sim::simulate_cached_zoh(sys, x0, u, t_span, h);`: Simulates a continuous LTI plant over a span at a step h, its input held, with the cached ZOH maps.

```cpp
template<StateSpaceModel Sys>
SimulationResult<Sys::states, Sys::inputs, Sys::outputs, Sys::scalar> simulate_cached_zoh(
    const Sys& sys,
    const ColVec<Sys::states, Sys::scalar>& x0,
    const ColVec<Sys::inputs, Sys::scalar>& u,
    const damp::pair<Sys::scalar, Sys::scalar>& t_span,
    Sys::scalar h);
```

Same as the `n_steps` overload; step count is the number of whole steps that fit in the span (a span within rounding of n·h counts n). The final sample is at or before `tf` — the partial last step is not taken; use `exact_lti_step` for a remainder shorter than `h`.

| Argument | Meaning |
| --- | --- |
| `sys` | Continuous plant. |
| `x0` | Initial state. |
| `u` | Held input. |
| `t_span` | {t0, tf}. |
| `h` | [s] Sample period. |

Returns: As the `n_steps` overload; only the initial sample, with success false, for a period or a span that is not finite and positive.

- `sim::simulate_cached_zoh_multirate(sys, x0, u_ctrl, h_fine, n_fine, t0);`: Simulates a continuous LTI plant under a list of commands, each held over a control period, recording every fine step.

```cpp
template<StateSpaceModel Sys>
SimulationResult<Sys::states, Sys::inputs, Sys::outputs, Sys::scalar> simulate_cached_zoh_multirate(
    const Sys& sys,
    const ColVec<Sys::states, Sys::scalar>& x0,
    const std::vector<ColVec<Sys::inputs, Sys::scalar>>& u_ctrl,
    Sys::scalar h_fine,
    size_t n_fine,
    Sys::scalar t0 = typename Sys::scalar{0});
```

For each control interval `k`, holds `u_ctrl`[k] and advances the plant with the cached map `n_fine` times (plot stride `h` = `control_period` / `n_fine`). Records every fine sample. `u_ctrl.size()` control holds are applied.

| Argument | Meaning |
| --- | --- |
| `sys` | Continuous plant. |
| `x0` | Initial state. |
| `u_ctrl` | One input vector per control period (held for `n_fine` fine steps). |
| `h_fine` | [s] Fine sample period (the ZOH map is built for it here). |
| `n_fine` | Fine steps per control hold ( ≥ 1 ). |
| `t0` | [s] Start time. |

Returns: `SimulationResult` with every fine sample; only the initial sample, with success false, when the maps fail (`CachedZOH::success`).

## sim::AdaptiveStepIntegrator

Integrator that reports a genuine embedded local-error estimate.

Every integrator's `evolve` returns `IntegrationResult` with an `error` vector; fixed-step methods leave that vector zero. Wrapping those in `AdaptiveStepSolver` would silently freeze the step size at the initial guess (scale stays 1 forever). Opt-in traits pin the real pairs:

- `provides_embedded_error = true`

- `error_order` — local error scales as O(h^{`error_order`}); the adaptive controller uses exponent `1/error_order`

The error vector is the unscaled embedded difference (e.g. x5 − x̂4 for DP45). `AdaptiveStepSolver` applies SciPy-style atol/rtol weighting.

| Method | Role | MATLAB® |
| --- | --- | --- |
| DP45 | Non-stiff default (order 5) | ode45 |
| RK23 | Cheap non-stiff (order 3) | ode23 |
| TRBDF2 | L-stable in the LTI overload (order 2); fixed-point stages under the solvers | ode23tb |

Prefer `adaptive_solve` for one-liners; `AdaptiveStepSolver` when you need events, zero-crossings, or callbacks.

## sim::IntegrationResult

Result of an integration step.

| Field | Type | Meaning |
| --- | --- | --- |
| `x` | `ColVec<NX, T>` | State at the end of the step (the start state when !success). |
| `error` | `ColVec<NX, T>` | Unscaled embedded local-error vector (zeros for fixed-step methods). |
| `success` | `bool` | false when an implicit stage did not converge, I − αhA is singular, or the exponential failed. |

## sim::FsalStep

Keeps a step of a first-same-as-last pair with its stages, for the next step and the dense output.

The last stage is f at the step's end, the first stage of the next step while f and the state are unchanged. The stages also give the pair's dense output over the step, at no evaluation of f.

| Field | Type | Meaning |
| --- | --- | --- |
| `result` | `IntegrationResult<NX, T>` | The step: the state at its end and the embedded error. |
| `k` | `damp::array<ColVec<NX, T>, NS>` | The stages, k[0] = f(t, x) and k[NS − 1] = f(t + h, x⁺). |

- `last_stage();`: Returns f at the step's end, the first stage of the next step.

```cpp
constexpr const ColVec<NX, T>& last_stage() const;
```

## sim::Discrete

Discrete-time integrator (no integration, just one step).

Applies an already-discretized state-space update directly; use this when A and B are discrete-time matrices rather than a continuous plant.

- `evolve(A, B, x, u);`: Advances an already-discrete system one step: x_{n+1} = A x_n + B u_n.

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u) const;
```

No integration is performed; A and B are treated as discrete-time matrices (e.g. already produced by `damp::discretize`).

| Argument | Meaning |
| --- | --- |
| `A` | Discrete system matrix. |
| `B` | Discrete input matrix. |
| `x` | Current state. |
| `u` | Current input. |

Returns: Next state and error estimate (always 0).

## sim::Exact

Exact integrator for LTI systems.

Uses the matrix exponential of the augmented [A B; 0 0] matrix to advance the state with zero truncation error, assuming u is held constant over h (zero-order hold). Exact but more expensive per step than the explicit methods below.

Note

Compare with MATLAB®'s `expm()` applied to the augmented matrix, or c2d(sys, h, 'zoh') followed by one discrete step.

- `evolve(A, B, x, u, h);`: Evolves an LTI system's state exactly over step h.

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u,
                                          T h) const;
```

| Argument | Meaning |
| --- | --- |
| `A` | System matrix. |
| `B` | Input matrix. |
| `x` | Current state. |
| `u` | Input (held constant over the duration of the step). |
| `h` | [s] Step size. |

Returns: Next state and error estimate (always 0); success false, with the start state, if the exponential fails (a non-finite entry).

## sim::ForwardEuler

Forward Euler integrator.

Fixed-step, explicit, 1st-order accurate:

```cpp
x_{n+1} = x_n + h f(t_n, x_n)
```

Cheapest method available (one function evaluation per step) but least accurate and only conditionally stable; use small step sizes, especially for stiff systems.

Note

Compare with MATLAB®/Simulink®'s `ode1()` fixed-step (explicit Euler) solver.

- `evolve(f, x, t, h);`: Evolves a nonlinear system's state by Forward Euler.

```cpp
constexpr IntegrationResult<NX, T> evolve(const auto& f, const ColVec<NX, T>& x, T t, T h) const;
```

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side function: dx/dt = f(t, x). |
| `x` | Current state. |
| `t` | [s] Current time (for passing to f). |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

- `evolve(A, B, x, u, h);`: Evolves an LTI system's state by Forward Euler: x_{n+1} = x_n + h(A x_n + B u_n).

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u,
                                          T h) const;
```

| Argument | Meaning |
| --- | --- |
| `A` | System matrix. |
| `B` | Input matrix. |
| `x` | Current state. |
| `u` | Current input. |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

## sim::SymplecticEuler

Semi-implicit (symplectic) Euler for mechanical systems.

Fixed-step, explicit, 1st-order accurate. State is stacked as `x = [q; v]` with `NQ = NX/2` configuration coordinates and `NQ` velocities. One step is

```cpp
v_{n+1} = v_n + h a(t_n, q_n, v_n)
q_{n+1} = q_n + h v_{n+1}
```

where `a` is the lower half of `f(t, x)`. Position is advanced with the updated velocity, so the method is symplectic on separable Hamiltonians and keeps energy error bounded over long horizons (unlike Forward Euler, which drifts monotonically). Requires even `NX` and the mechanical partitioning above — not a general ODE solver.

- `evolve(A, B, x, u, h);`: Evolves an LTI mechanical system one symplectic-Euler step.

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u,
                                          T h) const;
```

| Argument | Meaning |
| --- | --- |
| `A` | System matrix. |
| `B` | Input matrix. |
| `x` | Current state [q; v]. |
| `u` | Input (held constant over the step). |
| `h` | [s] Step size. |

Returns: Next state and error estimate (always 0).

- `evolve(f, x, t, h);`: Evolves a nonlinear mechanical system one symplectic-Euler step.

```cpp
template<typename F>
constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const;
```

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side: dx/dt = f(t, x) = [`v_expected`; a]; only `a` is used. |
| `x` | Current state [q; v]. |
| `t` | [s] Current time. |
| `h` | [s] Step size. |

Returns: Next state and error estimate (always 0).

## sim::BackwardEuler

Backward Euler integrator.

Implicit, 1st-order accurate:

```cpp
x_{n+1} = x_n + h f(t_{n+1}, x_{n+1})
```

A-stable, so the LTI overload remains stable at large step sizes for stiff systems where Forward Euler would diverge, at the cost of a linear solve per step. The nonlinear overload solves the implicit equation by fixed-point iteration, which converges only while h·Lipschitz(f) < 1 — it does not inherit A-stability on stiff problems (use the LTI overload there).

Note

Compare with MATLAB®/Simulink®'s `ode1be()` / implicit Euler fixed-step solver.

- `evolve(A, B, x, u, h);`: Evolves an LTI system's state by Backward Euler: (I − hA)x_{n+1} = x_n + hBu_n.

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u,
                                          T h) const;
```

| Argument | Meaning |
| --- | --- |
| `A` | System matrix. |
| `B` | Input matrix. |
| `x` | Current state. |
| `u` | Current input. |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

- `evolve(f, x, t, h);`: Evolves a nonlinear system's state by Backward Euler, solved by fixed-point iteration on y_{n+1} = x_n + h f(t_{n+1}, y_{n+1}).

```cpp
constexpr IntegrationResult<NX, T> evolve(const auto& f, const ColVec<NX, T>& x, T t, T h) const;
```

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side function: dx/dt = f(t, x). |
| `x` | Current state. |
| `t` | [s] Current time (for passing to f). |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

## sim::BDF2

Backward Differentiation Formula 2 (BDF2) integrator.

Implicit, 2-step, 2nd-order accurate:

```cpp
x_{n+1} = (4/3)x_n − (1/3)x_{n-1} + (2/3)h f(t_{n+1}, x_{n+1})
```

A-stable multistep method; more accurate than Backward Euler for the same step size on stiff problems, at the cost of keeping one step of history. The first step has no x_{n-1} yet and falls back to Backward Euler. The coefficients assume a constant step h — call `reset()` after changing h or after a discontinuity in x. The nonlinear overload uses fixed-point iteration (contractive only while (2/3)h·Lipschitz(f) < 1).

Note

Compare with MATLAB®'s `ode15s()` in fixed-order-2, fixed-step mode.

- `evolve(A, B, x, u, h);`: Evolves an LTI system's state by BDF2.

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u,
                                          T h) const;
```

First step falls back to Backward Euler (no x_{n-1} history yet); subsequent steps use the BDF2 formula above, solved implicitly since x_{n+1} appears on both sides.

| Argument | Meaning |
| --- | --- |
| `A` | System matrix. |
| `B` | Input matrix. |
| `x` | Current state. |
| `u` | Current input. |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

- `evolve(f, x, t, h);`: Evolves a nonlinear system's state by BDF2, solved by fixed-point iteration on y_{n+1} = (4/3)x_n − (1/3)x_{n-1} + (2/3)h f(t_{n+1}, y_{n+1}).

```cpp
template<typename F>
constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const;
```

First step falls back to Backward Euler (no x_{n-1} history yet).

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side function: dx/dt = f(t, x). |
| `x` | Current state. |
| `t` | [s] Current time (for passing to f). |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

- `reset();`: Discard multistep history and restart from Backward Euler on the next call to `evolve()` (e.g. after a discontinuity in x).

```cpp
void reset() const;
```

## sim::TRBDF2

TR-BDF2 composite integrator with an embedded error estimate (the ode23tb scheme).

One-step, 2nd-order, L-stable (γ = 2 − √2) in the LTI overload; the nonlinear overload solves each stage by fixed-point iteration, which converges only while (γh/2)·Lipschitz(f) < 1. Stage 1 advances to t_n + γh by the trapezoidal rule; stage 2 finishes with BDF2 on {x_n, xγ, x{n+1}}. Both stages share the iteration matrix I − (γh/2)A (two LTI solves, same LHS). No multistep history — no `reset()` after discontinuities (unlike BDF2). In the LTI overload, prefer this over Trapezoidal on very stiff modes (Trapezoidal only A-stable and can ring) and over BDF2 when the plant switches.

Embedded 3rd-order companion (Hosea–Shampine): reuses f at {t_n, tγ, t{n+1}} so the error estimate is free of extra stages; local error ~ O(h³). Usable fixed-step by ignoring `error`, or under `AdaptiveStepSolver` / `adaptive_solve`. The solvers call the nonlinear overload, whose fixed-point stages bound the step by the stiffness as an explicit method's stability does: on a stiff problem it takes more steps than DP45, and the L-stability holds for the LTI overload only.

Note

Compare with MATLAB®'s `ode23tb()`.

- `evolve(A, B, x, u, h);`: Evolves an LTI system's state by TR-BDF2.

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u,
                                          T h) const;
```

| Argument | Meaning |
| --- | --- |
| `A` | System matrix. |
| `B` | Input matrix. |
| `x` | Current state. |
| `u` | Input (held constant over the step). |
| `h` | [s] Step size. |

Returns: 2nd-order next state and embedded 3rd-order error estimate.

- `evolve(f, x, t, h);`: Evolves a nonlinear system's state by TR-BDF2 with embedded error.

```cpp
template<typename F>
constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const;
```

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side function: dx/dt = f(t, x). |
| `x` | Current state. |
| `t` | [s] Current time. |
| `h` | [s] Step size. |

Returns: 2nd-order next state and unscaled embedded error x₂ − x̂₃.

## sim::Trapezoidal

Trapezoidal (Tustin) integrator.

Implicit, 2nd-order accurate, A-stable:

```cpp
x_{n+1} = x_n + (h/2)(f(t_n, x_n) + f(t_{n+1}, x_{n+1}))
```

Averages the slope at the start and end of the step; good accuracy and (in the LTI overload) stability across a wide range of problems, including stiff ones, without the numerical damping Backward Euler introduces.

Note

Compare with MATLAB®'s c2d(sys, h, 'tustin') applied per step.

- `evolve(A, B, x, u, h);`: Evolves an LTI system's state by the trapezoidal rule: (I − ½hA)x_{n+1} = (I + ½hA)x_n + hBu_n.

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u,
                                          T h) const;
```

| Argument | Meaning |
| --- | --- |
| `A` | System matrix. |
| `B` | Input matrix. |
| `x` | Current state. |
| `u` | Current input. |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

- `evolve(f, x, t, h);`: Evolves a nonlinear system's state by the (implicit) trapezoidal rule.

```cpp
template<typename F>
constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const;
```

Solves x_{n+1} = x_n + (h/2)(f(t_n, x_n) + f(t_n+h, x_{n+1})) by fixed-point iteration from an explicit-Euler predictor, so it agrees with the LTI overload. Contractive only while (h/2)·Lipschitz(f) < 1 (use Heun for the explicit predictor-corrector variant).

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side function: dx/dt = f(t, x). |
| `x` | Current state. |
| `t` | [s] Current time (for passing to f). |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

## sim::RK4

Classical 4th-order Runge-Kutta (RK4) integrator.

Fixed-step, explicit, 4th-order accurate. The standard general-purpose choice when no error estimate is needed.

Note

Compare with MATLAB®/Simulink®'s `ode4()` fixed-step solver, not the adaptive ode45.

- `evolve(A, B, x, u, h);`: Evolves an LTI system's state by RK4 (wraps the ODE form below).

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u,
                                          T h) const;
```

| Argument | Meaning |
| --- | --- |
| `A` | System matrix. |
| `B` | Input matrix. |
| `x` | Current state. |
| `u` | Input (held constant over the duration of the step). |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

- `evolve(f, x, t, h);`: Evolves a nonlinear system's state by RK4.

```cpp
template<typename F>
constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const;
```

```cpp
k1 = f(t, x)
k2 = f(t+h/2, x+h/2 k1)
k3 = f(t+h/2, x+h/2 k2)
k4 = f(t+h, x+h k3)
x_{n+1} = x + (h/6)(k1 + 2k2 + 2k3 + k4)
```

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side function: dx/dt = f(t, x). |
| `x` | Current state. |
| `t` | [s] Current time (for passing to f). |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

## sim::DP45

Dormand-Prince 5(4) adaptive integrator — the ode45 pair.

Embedded 5th/4th-order explicit pair. Advances with the 5th-order solution (local extrapolation) and returns the unscaled embedded difference

```cpp
err = x5 − x̂4 = h Σᵢ (bᵢ − b̂ᵢ) kᵢ
```

for step-size control (weighted by atol/rtol in `AdaptiveStepSolver`). Seven stages; the pair is FSAL (the 7th stage equals the next step's first stage). `evolve(f, x, t, h)` is stateless and costs seven evaluations of f; `evolve(f, x, t, h, k1)` takes the first stage and returns every stage, so a solver that carries the last one to the next step pays six, and `dense_output` gives the state anywhere in the step from them. Also usable at a fixed step (the error output is simply ignored), where it is 5th-order accurate.

Note

Compare with MATLAB®'s `ode45()`, which uses this exact pair.

- `evolve(A, B, x, u, h);`: Evolves an LTI system's state by DP45 (wraps the ODE form below).

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u,
                                          T h) const;
```

| Argument | Meaning |
| --- | --- |
| `A` | System matrix. |
| `B` | Input matrix. |
| `x` | Current state. |
| `u` | Input (held constant over the duration of the step). |
| `h` | [s] Step size. |

Returns: 5th-order next state and embedded error estimate.

- `evolve(f, x, t, h);`: Evolves a nonlinear system's state by the Dormand-Prince 5(4) pair, returning the 5th-order solution and the embedded error estimate.

```cpp
template<typename F>
constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const;
```

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side function: dx/dt = f(t, x). |
| `x` | Current state. |
| `t` | [s] Current time (for passing to f). |
| `h` | [s] Step size. |

Returns: 5th-order next state and unscaled embedded error x5 − x̂4.

- `evolve(f, x, t, h, k1);`: Takes a step from its first stage and returns every stage, the last one f at the step's end.

```cpp
template<typename F>
constexpr FsalStep<NX, T, 7> evolve(const F& f,
                                    const ColVec<NX, T>& x,
                                    T t,
                                    T h,
                                    const ColVec<NX, T>& k1) const;
```

Six evaluations of f. The last stage is the next step's first while f and the state are unchanged, and the stages give `dense_output` over the step.

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side function: dx/dt = f(t, x). |
| `x` | Current state. |
| `t` | [s] Current time (for passing to f). |
| `h` | [s] Step size. |
| `k1` | f(t, x). |

Returns: The step (5th-order next state and x5 − x̂4) and its seven stages.

- `dense_output(x, h, step, theta);`: Returns the state at t + θh from a step's stages, the pair's continuous extension of order 4.

```cpp
static constexpr ColVec<NX, T> dense_output(const ColVec<NX, T>& x,
                                            T h,
                                            const FsalStep<NX, T, 7>& step,
                                            T theta);
```

The state is $x + h \sum_i b_i(\theta) k_i$ with quartic weights $b_i(\theta)$ that reach the 5th-order weights at θ = 1. No evaluation of f; the solvers locate events on it.

| Argument | Meaning |
| --- | --- |
| `x` | State at the step's start. |
| `h` | [s] Step size the step took. |
| `step` | The step, from evolve(f, x, t, h, k1). |
| `theta` | Fraction of the step, in [0, 1]. |

Returns: The state at t + θh.

Note

Compare with MATLAB®'s `ntrp45()` and SciPy's RK45 dense output, which use the same extension.

#### References

- "Some practical Runge-Kutta formulas" (Shampine, 1986), Math. Comp. 46(173), §5

## sim::Heun

Heun's method (Improved Euler, RK2) integrator.

Fixed-step, explicit, 2nd-order accurate predictor-corrector: one Euler predictor step followed by averaging its slope with the corrector slope.

Note

Compare with MATLAB®'s `ode2()` fixed-step solver.

- `evolve(A, B, x, u, h);`: Evolves an LTI system's state by Heun's method (wraps the ODE form below).

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u,
                                          T h) const;
```

| Argument | Meaning |
| --- | --- |
| `A` | System matrix. |
| `B` | Input matrix. |
| `x` | Current state. |
| `u` | Input (held constant over the duration of the step). |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

- `evolve(f, x, t, h);`: Evolves a nonlinear system's state by Heun's method.

```cpp
template<typename F>
constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const;
```

```cpp
k1 = f(t, x)
k2 = f(t+h, x+h k1)
x_{n+1} = x + (h/2)(k1 + k2)
```

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side function: dx/dt = f(t, x). |
| `x` | Current state. |
| `t` | [s] Current time (for passing to f). |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

## sim::RK23

Bogacki-Shampine 2(3) adaptive integrator.

Embedded 2nd/3rd-order pair; returns the 3rd-order solution with the difference against the 2nd-order solution as an error estimate. Cheaper per step than DP45. The pair is FSAL: `evolve(f, x, t, h)` costs four evaluations of f, and `evolve(f, x, t, h, k1)`, which takes the first stage and returns the last, three; `dense_output` is the cubic Hermite interpolant on the step's end values and slopes.

Note

Compare with MATLAB®'s `ode23()`.

- `evolve(A, B, x, u, h);`: Evolves an LTI system's state by RK23 (wraps the ODE form below).

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u,
                                          T h) const;
```

| Argument | Meaning |
| --- | --- |
| `A` | System matrix. |
| `B` | Input matrix. |
| `x` | Current state. |
| `u` | Input (held constant over the duration of the step). |
| `h` | [s] Step size. |

Returns: Next state and unscaled embedded error x3 − x2.

- `evolve(f, x, t, h);`: Evolves a nonlinear system's state by RK23, returning both the 3rd-order solution and a 2nd/3rd-order error estimate.

```cpp
template<typename F>
constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const;
```

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side function: dx/dt = f(t, x). |
| `x` | Current state. |
| `t` | [s] Current time (for passing to f). |
| `h` | [s] Step size. |

Returns: 3rd-order next state and unscaled embedded error x3 − x2.

- `evolve(f, x, t, h, k1);`: Takes a step from its first stage and returns every stage, the last one f at the step's end.

```cpp
template<typename F>
constexpr FsalStep<NX, T, 4> evolve(const F& f,
                                    const ColVec<NX, T>& x,
                                    T t,
                                    T h,
                                    const ColVec<NX, T>& k1) const;
```

Three evaluations of f. The last stage is the next step's first while f and the state are unchanged, and the stages give `dense_output` over the step.

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side function: dx/dt = f(t, x). |
| `x` | Current state. |
| `t` | [s] Current time (for passing to f). |
| `h` | [s] Step size. |
| `k1` | f(t, x). |

Returns: The step (3rd-order next state and x3 − x2) and its four stages.

- `dense_output(x, h, step, theta);`: Returns the state at t + θh from a step's end values and slopes, by cubic Hermite interpolation.

```cpp
static constexpr ColVec<NX, T> dense_output(const ColVec<NX, T>& x,
                                            T h,
                                            const FsalStep<NX, T, 4>& step,
                                            T theta);
```

With Δ = x⁺ − x, the state is

$$
x + \theta\Delta + \theta(\theta - 1)\left[(1 - 2\theta)\Delta + (\theta - 1) h k_1 + \theta h k_4\right],
$$

third order like the pair, and C¹ across steps. No evaluation of f; the solvers locate events on it.

| Argument | Meaning |
| --- | --- |
| `x` | State at the step's start. |
| `h` | [s] Step size the step took. |
| `step` | The step, from evolve(f, x, t, h, k1). |
| `theta` | Fraction of the step, in [0, 1]. |

Returns: The state at t + θh.

Note

Compare with MATLAB®'s `ntrp23()` and SciPy's RK23 dense output.

#### References

- "Solving Ordinary Differential Equations I" (Hairer, Nørsett & Wanner), §II.6
- "A 3(2) pair of Runge-Kutta formulas" (Bogacki & Shampine, 1989)

## sim::RK3

Classical 3rd-order Runge-Kutta (RK3) integrator.

Fixed-step, explicit, 3rd-order accurate. Cheaper than RK4 (3 stages vs 4) when 3rd-order accuracy is sufficient.

- `evolve(A, B, x, u, h);`: Evolves an LTI system's state by RK3 (wraps the ODE form below).

```cpp
template<size_t NU>
constexpr IntegrationResult<NX, T> evolve(const Matrix<NX, NX, T>& A,
                                          const Matrix<NX, NU, T>& B,
                                          const ColVec<NX, T>& x,
                                          const ColVec<NU, T>& u,
                                          T h) const;
```

| Argument | Meaning |
| --- | --- |
| `A` | System matrix. |
| `B` | Input matrix. |
| `x` | Current state. |
| `u` | Input (held constant over the duration of the step). |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

- `evolve(f, x, t, h);`: Evolves a nonlinear system's state by classical RK3.

```cpp
template<typename F>
constexpr IntegrationResult<NX, T> evolve(const F& f, const ColVec<NX, T>& x, T t, T h) const;
```

```cpp
k1 = f(t, x)
k2 = f(t+h/2, x+h/2 k1)
k3 = f(t+h, x−h k1+2h k2)
x_{n+1} = x + (h/6)(k1 + 4k2 + k3)
```

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side function: dx/dt = f(t, x). |
| `x` | Current state. |
| `t` | [s] Current time (for passing to f). |
| `h` | [s] Step size. |

Returns: Next state and estimated error (always 0).

## sim::SolveResult

Holds an ODE solve's times and states, and whether it reached the end of its span.

The points are the solve's steps from x0 on, or the times of `AdaptiveOptions::t_eval` where it is given.

A range-based for reads it as pairs of a time and a state: `for (const auto& [t, x] : result)`.

| Field | Type | Meaning |
| --- | --- | --- |
| `t` | `std::vector<T>` | Time points. |
| `x` | `std::vector<ColVec<NX, T>>` | State vectors at each time point. |
| `success` | `bool` | false on invalid input (h ≤ 0, tf < t0), adaptive-control failure, or a state that stops being finite: the result ends at the last good one. |
| `nfev` | `size_t` | Evaluations of f, as SciPy's `solve_ivp` counts them: the steps' stages, accepted and rejected, and the first step's choice. |
| `n_accepted` | `size_t` | Accepted steps (adaptive solvers only). |
| `n_rejected` | `size_t` | Rejected steps (adaptive solvers only). |

- `size();`: Returns the number of recorded points.

```cpp
size_t size() const;
```

## sim::FixedStepSolver

Solves an ODE with any integrator at a fixed step, with a callback after each step, an early stop, and events.

DP45 and RK23 are first-same-as-last pairs: the last stage of a step is the first of the next, so a step after the first costs six evaluations of f with DP45 and three with RK23, and gives the same states. The solver evaluates f afresh at every step where a step callback or an event detector is set, since either may change what f reads, and where rounding put the last stage beside the next step's time, since f may jump between the two. Each `solve()` starts afresh, so a simulation that solves from one tick to the next sees each new command.

- `solve(f, x0, t_span);`: Solves dx/dt = f(t, x) over [t0, tf].

```cpp
template<typename F>
SolveResult<NX, T> solve(const F& f, const ColVec<NX, T>& x0, const damp::pair<T, T>& t_span) const;
```

| Argument | Meaning |
| --- | --- |
| `f` | Right-hand side callable: f(t, x) -> `ColVec`<NX,T>. |
| `x0` | Initial state. |
| `t_span` | Pair {t0, tf}. |

Returns: `SolveResult` with full time/state history.

- `set_on_step(cb);`: Sets the callback run after each step.

```cpp
template<typename Callback>
void set_on_step(Callback&& cb);
```

- `set_stop_condition(cond);`: Sets the condition that stops the solve early, when it returns true.

```cpp
template<typename Condition>
void set_stop_condition(Condition&& cond);
```

- `set_event_detector(det);`: Sets the event detector, which may replace the state or stop the solve.

```cpp
template<typename Detector>
void set_event_detector(Detector&& det);
```

The callable returns a struct or a tuple of `(bool triggered, ColVec<NX, T> new_state, bool stop)`. When triggered, the state is replaced; on stop, the solve ends.

- `set_step_size(h);`: Sets the step h.

```cpp
void set_step_size(T h);
```

- `step_size();`: Returns the step h.

```cpp
T step_size() const;
```

## sim::ErrorTolerance

Holds an adaptive solve's local-error tolerance, one number for every state or one per state.

Built from a number, which every state takes, or from a `ColVec`, one per state, as SciPy's `solve_ivp` takes `atol` and `rtol`.

| Field | Type | Meaning |
| --- | --- | --- |
| `v` | `ColVec<NX, T>` | Tolerance of each state. |

- `ErrorTolerance(s);`: Gives every state the tolerance `s`.

```cpp
constexpr ErrorTolerance(T s = T{0});
```

- `ErrorTolerance(c);`: Gives each state its own tolerance.

```cpp
constexpr ErrorTolerance(const ColVec<NX, T>& c);
```

- `ErrorTolerance(il);`: Takes a brace list: one value for every state, or NX values, one per state.

```cpp
constexpr ErrorTolerance(std::initializer_list<T> il);
```

## sim::AdaptiveOptions

Sets an adaptive solve's tolerances and step limits.

Defaults match SciPy `solve_ivp` / `RK45`:

- atol = 1e-6, rtol = 1e-3 (scalar broadcast, or pass a `ColVec` per component)

- `max_step` unbounded (`numeric_limits::max()`)

- step growth factors safety=0.9, `min_factor`=0.2, `max_factor`=10

- `first_step` = 0 → Hairer / SciPy `select_initial_step` from f(t0, x0)

- Gustafsson PI step controller after the first accepted step

`t_eval` asks for the state at given times, as `solve_ivp`'s does: finite, increasing, and in [t0, tf], its ends included. The result then holds those times alone, and a solve that stops early the ones it reached. Left out, the result holds x0 and every step. The steps are the same either way: a time inside a step is read from the pair's dense output, at no evaluation of f, and with `TRBDF2`, which has none, from one shorter step, which `nfev` counts.

```cpp
// The state at four times, whatever steps the solve takes
const auto run = sim::adaptive_solve<sim::DP45>(f, x0, {0.0, 10.0}, {.t_eval = {0.0, 1.0, 5.0, 10.0}});
```

Note

Compare with SciPy's `scipy.integrate.solve_ivp(…, t_eval, atol, rtol, first_step, max_step)`.

| Field | Type | Meaning |
| --- | --- | --- |
| `atol` | `ErrorTolerance<NX, T>` | Absolute local-error tolerance (scalar or `ColVec`). |
| `rtol` | `ErrorTolerance<NX, T>` | Relative local-error tolerance (scalar or `ColVec`). |
| `first_step` | `T` | Initial h; 0 → Hairer `select_initial_step`. |
| `min_step` | `T` | Floor on h; 0 → 10·ε·max(\|t0\|, \|tf\|). |
| `max_step` | `T` | Ceiling on h (SciPy: inf). |
| `safety` | `T` | Step-size safety factor. |
| `min_factor` | `T` | Min h shrink/grow factor per attempt. |
| `max_factor` | `T` | Max h grow factor (SciPy RK45). |
| `max_nfev` | `size_t` | Cap on evaluations of f. |
| `fail_on_min_step` | `bool` | Fail if error still exceeds tol at `min_step`. |
| `t_eval` | `std::vector<T>` | [s] Times to record the state at, in place of every step. |

## sim::AdaptiveStepSolver

Solves an ODE with an adaptive step, with zero crossings, a callback after each step, an early stop, and events.

Steps an integrator with an error estimate of its own (`AdaptiveStepIntegrator`), and adjusts h so that the weighted RMS of the local error stays at most 1, as SciPy and Hairer do:

$$
s_i = \mathrm{atol}_i + \mathrm{rtol}_i \max(|x_i|, |x^+_i|), \qquad
   \lVert e \rVert = \sqrt{\tfrac{1}{N_X} \textstyle\sum_i (e_i / s_i)^2}
$$

Step-size control:

- First h from Hairer §II.4 / SciPy `select_initial_step` when `first_step == 0` (order-aware, uses f(t0,x0) and a trial f).

- After the first accepted step: Gustafsson PI controller `factor ∝ err^{-0.7/k} · err_prev^{0.4/k}` (k = `error_order`).

- On reject / first step: pure I-control `factor ∝ err^{-1/k}`.

DP45 and RK23 are first-same-as-last pairs: the solver carries the last stage of an accepted step to the next as its first, and keeps the first stage across a rejected step, so a step costs six evaluations of f with DP45 and three with RK23. It evaluates f afresh after a located zero crossing, and at every step where a step callback or an event detector is set, since either may change what f reads (`simulate()` updates the held command there, and a detector may switch a mode). Each `solve()` starts afresh.

Zero crossings are located by bisection on the pair's dense output over the accepted step (DP45's continuous extension of order 4, RK23's cubic Hermite interpolant), at no evaluation of f, and on the integrated trajectory for TRBDF2 (each probe one step from the start of the accepted step). The earliest crossing among all registered functions ends the step, at the first bisection point past the sign change. Fixed-step integrators (RK4, …) are rejected at compile time — their `error` is always zero and would freeze h at the initial guess.

Prefer `adaptive_solve` for the common case; keep this class when you need events, zero-crossings, or per-step callbacks.

| Method | Use when |
| --- | --- |
| DP45 | Non-stiff default (MATLAB® ode45) |
| RK23 | Cheap non-stiff (ode23) |
| TRBDF2 | ode23tb scheme; its fixed-point stages limit h on stiff plants as an explicit method's stability does |

Note

Compare with SciPy's `scipy.integrate.solve_ivp`, its `atol` and `rtol` error control.

## sim::CachedZOH

Holds a continuous LTI plant's ZOH maps Ad and Bd for one step h, and steps the plant with them.

Built from the continuous A and B with the same exponential as `Exact`'s:

$$
\begin{bmatrix} A_d & B_d \\ 0 & I \end{bmatrix}
   = \exp\left( \begin{bmatrix} A & B \\ 0 & 0 \end{bmatrix} h \right)
$$

| Field | Type | Meaning |
| --- | --- | --- |
| `Ad` | `Matrix<NX, NX, T>` | The discrete A, exp(A h). |
| `Bd` | `Matrix<NX, NU, T>` | The discrete B, ∫₀ʰ exp(A τ) B dτ. |
| `h` | `T` | [s] Step size the maps were built for. |
| `success` | `bool` | The maps were built: a finite, positive step and an exponential that succeeded. false: Ad = I, Bd = 0, and `step()` holds the state. |

- `step(x, u);`: Returns the state one step later, x⁺ = Ad x + Bd u, a product with no integration.

```cpp
ColVec<NX, T> step(const ColVec<NX, T>& x, const ColVec<NU, T>& u) const;
```

- `as_discrete_ss(C, D);`: Returns the discrete `StateSpace` at the step h, with the continuous plant's C and D.

```cpp
template<size_t NY>
StateSpace<NX, NU, NY, T> as_discrete_ss(const Matrix<NY, NX, T>& C,
                                         const Matrix<NY, NU, T>& D = {}) const;
```

| Argument | Meaning |
| --- | --- |
| `C` | Output matrix. |
| `D` | Feedthrough matrix. |

Returns: `StateSpace` with Ts = h.

- `from(A, B, step);`: Returns the maps for the continuous A and B at the step `step`.

```cpp
static CachedZOH from(const Matrix<NX, NX, T>& A, const Matrix<NX, NU, T>& B, T step);
```

A step that is not finite and positive, or an exponential that fails (a NaN or ±Inf entry), gives success = false and maps that hold the state (Ad = I, Bd = 0); the simulate functions here report it through their result's success.

| Argument | Meaning |
| --- | --- |
| `A` | Continuous system matrix (NX × NX). |
| `B` | Continuous input matrix (NX × NU). |
| `step` | [s] ZOH sample period (must be > 0). |

- `from(sys, step);`: Returns the maps for a continuous `StateSpace` at the step `step`, from its A and B.

```cpp
template<size_t NY, size_t NW, size_t NV>
static CachedZOH from(const StateSpace<NX, NU, NY, T, NW, NV>& sys, T step);
```

## References

- "Feedback Control of Dynamic Systems" (Franklin et al., 2015), §8.3

## See also

- `Exact`, `Discrete`, `discretize(..., DiscretizationMethod::ZOH)`, `analysis::lsim`
