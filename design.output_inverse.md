# design::output_inverse

Computes a stable inverse of a model, which gives the state and the input that make its outputs follow a reference.

Header <damp/design/model_inverse.hpp>, Category State feedback

## Overview

From a reference `y*` on the controlled outputs, given now and at `NP − 1` samples ahead (`design::output_inverse<NP>`), it gives the state `x*` and input `u*` of the model's trajectory through it: the reference point that the LQ laws and MPC take as `x_ref` and `u_ref`. Zeros inside the unit circle run forward as the runtime's state, and zeros outside it are solved over the preview, so a non-minimum-phase model has an inverse too. Deploy it as an `OutputInverse` (`OutputInverse inverse{res}` or `Law<kRes, T>`).

## Example

```cpp
// Two lags in series: x = [first, second], u = drive, y = the second lag's output
constexpr double kTs = 0.01; // [s]
constexpr StateSpace lags{
    .A = Matrix{{-1.0, 0.0}, {1.0, -1.0}},
    .B = Matrix{{1.0}, {0.0}},
    .C = Matrix{{0.0, 1.0}},
};
static constexpr auto kInverse = design::output_inverse<8>(lags, kTs);
static_assert(kInverse.output_miss < 0.01); // a step past the preview is missed by less than 1%
static constexpr auto kLqr = design::state_feedback(lags, kTs, design::LQRCost{.Q = diag(1.0, 10.0), .R = 0.1});
static constinit Law<kInverse, float> reference; // an OutputInverse
static constinit Law<kLqr, float> law;

// Each tick: the preview of y*, preview[j] at j samples ahead and preview[0] now, gives the
// trajectory's x* and u*, which a regulator takes as its x_ref and u_ref
float lag_tick(const Law<kInverse, float>::Preview& preview, const ColVec<2, float>& x) {
    const auto p = reference.step(preview);
    return law.step(p.x, p.u, x);
}
```

## Description

- `design::output_inverse<NP>(sys, [Ts,] opts...);`: Designs a stable preview-based inverse for a continuous plant discretized by ZOH at Ts (matching `output_inverse<NP>(discretize(plant, Ts))`).

```cpp
template<size_t NP, PlantModel P, typename... Opts>
constexpr auto design::output_inverse(const P& plant, auto Ts, const Opts&... opts);

template<size_t NP, PlantModel P, typename... Opts>
constexpr auto design::output_inverse(const P& sys, const Opts&... opts);
```

Discretizes the continuous plant with ZOH at `Ts`, then designs as `output_inverse<NP>(sys, opts…)` does. It returns the errors of that overload and the ones below.

#### Without `Ts`

Designs a stable preview-based inverse of a discrete model, computing the state and input trajectory that tracks output reference y* over a preview of NP samples.

This overload takes a discrete model. A minimum-phase model needs `NP = max rᵢ + 1`, where `rᵢ` is the relative degree of controlled output `i`. At rest the inverse is exact for any `NP` the design accepts. The runtime works on the preview's steps, `y*[k + l] − y*[k]`, so in `float` its digits go to the motion and not to the absolute position.

A model with a zero `z` outside the unit circle also needs a preview long enough for that zero. `output_miss` reports the largest error of an output of the trajectory, `C·x* + D·u*`, when a unit step in the reference enters at the end of the preview. Each extra sample of preview divides it by about `|z|`: at `z = 1.1`, 24 more samples leave a tenth of it. Any other reference is missed by at most `output_miss` times its change over `max rᵢ` samples, so a slow motion needs a shorter preview than a step.

The plant is a `StateSpace` or a linearization, which carries its operating point. About a point, the maps are the deviation model's while `y*`, `x*`, and `u*` are absolute: the runtime subtracts the controlled outputs' `y_op` from the reference and adds `x_op` and `u_op` to what the maps give, so a reference held at `y_op` returns `x_op` and `u_op`. A failed linearization is refused with its own status, and one whose point is not at rest with `not_at_rest`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `NP` | template argument, `size_t` | Without `Ts`: Preview length in samples, the reference now and NP − 1 ahead: at least max rᵢ + 1. Below 2 it does not compile. With `Ts`: Preview length in samples, the reference now and NP − 1 ahead: at least max rᵢ + 1, the delay's samples included. Below 2 it does not compile. |
| `sys` | `P` | Without `Ts`: Discrete model (`StateSpace` or a linearization carrying its operating point). With `Ts`: Continuous model (`StateSpace` or a linearization carrying its operating point). |
| `Ts` | the plant's scalar | Sample period [s], finite and positive. |
| `opts` | `Opts...` | Without `Ts`: Trailing options, under Options (`TrackedOutputs`, `OperatingPoint`). With `Ts`: Trailing options, under Options (`TrackedOutputs`, `OperatingPoint`, `InputDelay`). |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Tracking

- `TrackedOutputs`: Makes a controller follow a reference `y_ref` without integral action, or picks which outputs follow it.

#### On design::output_inverse

Selects the controlled outputs, the rows of `C` and `D` whose reference the inverse follows, one per input and each once. Left out, they are every output, on a model with as many outputs as inputs. Any other count does not compile.

Read more about TrackedOutputs →

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::output_inverse

Available only with `Ts`: delays are discretized together with the continuous plant.

The model's state becomes `[x; v(k−1); …; v(k−N)]`, and `x*` includes the inputs still on their way. Each relative degree grows by the whole samples of the delay, `⌊θ / Ts⌋`, and `NP` must cover them. A fraction of a sample splits each input over two periods, which moves the zeros and can put one outside the unit circle: `1 / ((s + 1)(s + 2))` delayed half a sample at `Ts = 0.125` has one. The preview solves it as any other.

Read more about InputDelay →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::output_inverse

`y*` is then in y's units, and `x*` and `u*` are absolute (`OutputInverseResult::operating_point`).

Read more about OperatingPoint →

## Output arguments

An `OutputInverseResult` containing the inverse maps; deploy with `OutputInverse inverse{res}` or `Law<kRes, float>`.

- `OutputInverseResult`: Holds the stable inverse of a discrete model over a preview of NP output samples.

With d the preview steps stacked, $d_l = y^\star_{k+l} - y^\star_k$ for l = 1 … NP − 1, and s the state of the stable zero dynamics in the model's coordinates (zero at rest),

$$
x^\star_k = X_h y^\star_k + X_p d + s_k,\qquad
   u^\star_k = U_h y^\star_k + U_p d + U_s s_k,\qquad
   s_{k+1} = S s_k + S_p d .
$$

At rest d = 0 and s = 0, so x* = X_h·y* is the steady state a law's target holds at `y_ref` = y*.

About an operating point (a linearization as the plant, or an `OperatingPoint` option) the maps are the deviation model's and y*, x*, and u* are absolute: `operating_point` holds the point on the model, and the runtime runs the maps on $y^\star_k - y_{op}$, formed first, and adds $x_{op}$ and $u_{op}$ to what they give. X_h·y* and X_h·`y_op` taken apart each round at the point's size, and their difference keeps that rounding.

| Member | Meaning |
| --- | --- |
| `x_hold` | X_h: the steady state x* per unit reference now, which holds the outputs there. |
| `u_hold` | U_h: the steady-state input u* per unit reference now, which holds X_h. |
| `x_preview` | X_p: the state x* per unit preview step. |
| `u_preview` | U_p: the input u* per unit preview step. |
| `zero_dynamics` | S: the transition matrix of the stable zero dynamics, in the model's coordinates. |
| `zero_preview` | S_p: the zero dynamics' input per unit preview step. |
| `u_zero` | U_s: the input u* per unit zero-dynamics state (x* takes that state as it is). |
| `relative_degree` | Relative degree rᵢ: samples from an input to controlled output i. |
| `unstable_zeros` | Number of zeros outside the unit circle, solved over the preview. |
| `output_miss` | Gives the largest error of an output of C·x* + D·u* when a unit step in the reference enters at the end of the preview: 0 without unstable zeros, above 1 an error larger than the step. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `operating_point` | Holds the operating point on the inverse's model, present only about a point: `x_op`, each delay state at `u_op`, `u_op`, and `y_op` on the controlled outputs, so y*, x*, and u* are absolute. |
| `tracked_outputs` | Lists the controlled outputs' indices among the plant's, in order, present only about a point: where `set_operating_point` reads `y_op` in a plant's point. |

#### Functions

- `as<U>();`: The same inverse in the scalar `U`.

```cpp
template<typename U>
constexpr OutputInverseResult<NX, NU, NP, U, OP> as() const;
```

The result runs as `OutputInverse`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` | Without `Ts` | The model is continuous (`Ts == 0`). |
| `invalid_sample_time` | With `Ts` | The plant is already discrete, or `Ts` is not finite and positive. |
| `non_finite_model` |  | An entry of the model is not finite. |
| `bad_index_lists` |  | A controlled output is out of range or listed twice. |
| `singular` |  | One of three cases. (1) No input reaches a controlled output. (2) The decoupling matrix is singular (the model has no vector relative degree for these outputs, or is not invertible), or its condition number, with rows then columns scaled to unit size, is above `1/√ε`, the limit `state_feedforward` sets on `B`. (3) A zero lies within `√ε` of the unit circle, such as the zero at −1 of a sampled double integrator, or a zero at 1. |
| `invalid_parameter` | Without `Ts` | `NP ≤ max rᵢ`, a preview that does not reach the inputs' effect, or an entry of the operating point that is not finite. A preview that is longer but still too short for a zero outside the unit circle is not refused: the design succeeds at any `output_miss`. Above 1, the trajectory misses a step by more than the step itself, so check it beside `success`. |
| `invalid_parameter` | With `Ts` | The `InputDelay` is outside `0 ≤ θ ≤ N·Ts`. |
| `not_converged` |  | The Schur form does not converge, a map overflows, or the inverse fails its steady-state certificate. |
| `not_at_rest` |  | The plant is a linearization whose point is not an equilibrium of its model (`LinearizationResult::drift`). A reference held at `y_op` would return the point, where the model moves. |
| `output_offset` |  | The plant is a linearization without an `OperatingPoint` whose output at the origin, `h(0, 0)`, is not 0. A law about no point would take that offset for a deviation. |

## Algorithm

Decouples the controlled outputs, then splits the zero dynamics at the unit circle.

For each controlled output `i`, the relative degree `rᵢ` is the first sample at which an input reaches it, and the decoupling matrix $D^\star$ (rows $C_i A^{r_i - 1} B$) must be nonsingular. Then $z_{i,k+r_i} = C^\star_i x_k + D^\star_i u_k$ gives $u_k = D^{\star-1} (\hat y_k - C^\star x_k)$, and every trajectory through `y*` obeys

$$
x_{k+1} = A_z x_k + B D^{\star-1} \hat y_k,\qquad A_z = A - B D^{\star-1} C^\star ,
$$

whose eigenvalues are the model's zeros plus $\sum r_i$ eigenvalues at 0. An ordered Schur form separates the zeros inside and outside the unit circle. The zeros inside run forward as the runtime's state. The zeros outside come from a non-minimum-phase plant, or from sampling a plant of relative degree three or more fast. They have one bounded solution, which runs backward from the future: the preview supplies `NP − rᵢ` of its terms exactly, and the reference held at its last sample supplies the rest.

At a fast sample time the zeros lie close to 1, and what tells them apart is far smaller than 1. The Schur form is therefore taken of $A_z - I$ with the eigenvalues at 0 set apart, the steady state is solved on the model, and with every zero inside the unit circle the runtime's transition matrix is $A_z$ itself. The result is then as accurate as the model's own entries allow. A zero outside the unit circle that is many times faster than the other zeros costs digits: at 20 times, up to 4 % in `float`.

A step that enters at the end of the preview therefore moves `x*` at once, which the model does not do. Output `i` of the trajectory misses the reference at the `rᵢ` samples from there, then follows it again. `output_miss` is the largest of these errors or, where it is larger, $|z|^{-m} (|z| - 1) / |z - 1|$ over the zeros outside, with $m = NP - 1 - \max r_i$. That second term is the least error a plant with one output can have under any input that starts when the step enters. The plant's own error under a law depends on the law.

The inverse is certified at steady state: `X_h` and `U_h` must solve the steady-state target system of the LQ laws and MPC with a normwise backward error below `√ε`, and each output row is checked against its own scale.

## References

- "Decoupling in the design and synthesis of multivariable control systems" (Falb & Wolovich, 1967), IEEE TAC 12(6): the relative degrees and the decoupling matrix
- "Inversion of multivariable linear systems" (Silverman, 1969), IEEE TAC 14(3)
- "Nonlinear inversion-based output tracking" (Devasia, Chen & Paden, 1996), IEEE TAC 41(7): the stable inverse, causal on the stable zeros and anticausal on the unstable ones
- "Preview-based stable-inversion for output tracking of linear systems" (Zou & Devasia, 1999), ASME J. Dyn. Sys., Meas., Control 121(4): the finite preview
- "Zeros of sampled systems" (Åström, Hagander & Sternby, 1984), Automatica 20(1): the sampling zeros outside the unit circle
