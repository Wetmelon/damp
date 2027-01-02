# design::state_feedforward

Computes the feedforward input for a state reference by inverting the model.

Header <damp/design/model_inverse.hpp>, Category State feedback

## Overview

From the reference now and one sample ahead, the input is the least-squares solution $u^\star_k$ of $B u = x^\star_{k+1} - A x^\star_k$. Deploy it as a `StateFeedforward` (`StateFeedforward ff{res}` or `Law<kRes, T>`), which runs two matrix–vector products per tick and holds no state.

## Example

```cpp
// A cart: x = [position, speed], u = force [N], its mass 2 kg
constexpr double kTs = 0.01; // [s]
constexpr StateSpace cart{
    .A = Matrix{{0.0, 1.0}, {0.0, 0.0}},
    .B = Matrix{{0.0}, {0.5}},
    .C = Matrix{{1.0, 0.0}},
};
static constexpr auto kFf = design::state_feedforward(cart, kTs);
static constexpr auto kLqr = design::state_feedback(cart, kTs, design::LQRCost{.Q = diag(100.0, 1.0), .R = 0.01});
static constinit Law<kFf, float> ff;
static constinit Law<kLqr, float> law;

// Each tick, along a planned trajectory: the feedforward's u* is the regulator's u_ref
float cart_tick(const ColVec<2, float>& x_ref, const ColVec<2, float>& x_ref_next, const ColVec<2, float>& x) {
    return law.step(x_ref, ff.control(x_ref, x_ref_next), x);
}
```

## Description

- `design::state_feedforward(sys, [Ts,] opts...);`: Designs plant-inversion feedforward for a continuous plant discretized by ZOH at Ts (matching `state_feedforward(discretize(plant, Ts))`).

```cpp
template<PlantModel P, typename... Opts>
constexpr auto design::state_feedforward(const P& plant, auto Ts, const Opts&... opts);

template<PlantModel P, typename... Opts>
constexpr auto design::state_feedforward(const P& sys, const Opts&... opts);
```

Discretizes the continuous plant with ZOH at `Ts`, then designs as `state_feedforward(sys)` does. It returns the errors of that overload and the ones below.

#### Without `Ts`

Designs plant-inversion feedforward for a discrete model, computing the input that drives x⁺ = A·x + B·u along a state trajectory.

This overload takes a discrete model. When $x^\star_{k+1} - A x^\star_k$ lies in the column space of `B` (a reference the model can follow), the input is exact. Otherwise it is the input whose step comes nearest in the 2-norm of the state, in the model's units. A model with more inputs than states does not compile, because its `B` cannot have full column rank.

The plant is a `StateSpace` or a linearization, which carries its operating point. About a point, the maps are the deviation model's while `x*` and `u*` are absolute: the runtime subtracts `x_op` from `x*` and adds `u_op` to the input, so a reference held at `x_op` returns `u_op`. A failed linearization is refused with its own status, and one whose point is not at rest with `not_at_rest`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `sys` | `P` | Without `Ts`: Discrete model (`StateSpace` or a linearization carrying its operating point). With `Ts`: Continuous model (`StateSpace` or a linearization carrying its operating point). |
| `Ts` | the plant's scalar | Sample period [s], finite and positive. |
| `opts` | `Opts...` | Without `Ts`: Trailing options, under Options (`OperatingPoint`). With `Ts`: Trailing options, under Options (`OperatingPoint`, `InputDelay`). |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::state_feedforward

Available only with `Ts`: delays are discretized together with the continuous plant.

The model's state becomes `[x; v(k−1); …; v(k−N)]`, the plant's state and then the inputs already sent. The reference `x*` therefore includes the inputs still on their way, and the feedforward moves that whole state along it. The `B` of this model has full column rank whatever the plant's `B` is, because each input loads its own delay state. About an operating point, the reference for each delay state at rest is `u_op`.

Read more about InputDelay →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::state_feedforward

Its `y` is not read. `x*` and `u*` are then absolute (`StateFeedforwardResult::operating_point`).

Read more about OperatingPoint →

## Output arguments

A `StateFeedforwardResult` containing the feedforward maps; deploy with `StateFeedforward ff{res}` or `Law<kRes, T>`.

- `StateFeedforwardResult`: Holds the plant-inversion feedforward of a discrete model: the maps B⁺ and B⁺(A − I) that give the input u* from a state reference.

The input is $u^\star_k = B^+ (x^\star_{k+1} - x^\star_k) - B^+ (A - I)\, x^\star_k$. The two maps give $B^+ (x^\star_{k+1} - A x^\star_k)$ without forming $A x^\star_k$: a state reference in metres at 0.1 m steps by micrometres per sample, and $x^\star_{k+1} - x^\star_k$ keeps those digits where $x^\star_{k+1} - A x^\star_k$ would cancel them.

About an operating point (a linearization as the plant, or an `OperatingPoint` option) the maps are the deviation model's and x* and u* are absolute: `operating_point` holds the point on the model, and the runtime forms $u^\star_k = u_{op} + B^+ (x^\star_{k+1} - x^\star_k) - B^+ (A - I)\, (x^\star_k - x_{op})$, $u_{op}$ plus the deviation's input. The reference less the point is formed before B⁺(A − I) multiplies it: B⁺(A − I)·x* and B⁺(A − I)·`x_op` taken apart each round at `x_op`'s size, and their difference keeps that rounding.

| Member | Meaning |
| --- | --- |
| `B_pinv` | B⁺ = (BᵀB)⁻¹Bᵀ (NU × NX): feedforward input per unit step of the state reference, from one sample to the next. |
| `drift` | B⁺(A − I) (NU × NX): the input per unit state reference that the model's own motion (A − I)·x* supplies. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `operating_point` | Holds the operating point on the feedforward's model, present only about a point: `x_op`, each delay state at `u_op`, and `u_op` (no y: it reads none), so x* and u* are absolute. |

#### Functions

- `as<U>();`: The same feedforward in the scalar `U`.

```cpp
template<typename U>
constexpr StateFeedforwardResult<NX, NU, U, OP> as() const;
```

The result runs as `StateFeedforward`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` | Without `Ts` | The model is continuous (`Ts == 0`). |
| `invalid_sample_time` | With `Ts` | The plant is already discrete, or `Ts` is not finite and positive. |
| `non_finite_model` |  | An entry of the model is not finite. |
| `singular` |  | `B` does not have full column rank, or is too close to losing it (two inputs that act alike). The limit on its condition number, with columns scaled to unit length, is `1/√ε`: 2900 in `float` and `6.7·10⁷` in `double`. Past it, more than half the digits of `u*` are rounding error. |
| `invalid_parameter` | Without `Ts` | An entry of the operating point is not finite. |
| `invalid_parameter` | With `Ts` | The `InputDelay` is outside `0 ≤ θ ≤ N·Ts`. |
| `not_at_rest` |  | The plant is a linearization whose point is not an equilibrium of its model (`LinearizationResult::drift`). The feedforward would hold `u_op` at `x_op`, where the model moves. |
| `output_offset` |  | The plant is a linearization without an `OperatingPoint` whose output at the origin, `h(0, 0)`, is not 0. A law about no point would take that offset for a deviation. |
| `not_converged` | With `Ts` | The sampled model overflows within one period. |

## Algorithm

Computes `B⁺` from the Householder QR of `B` (`B = Q R`) as `R⁻¹ Qᵀ` by back substitution, with no normal equations and no matrix inverse. Rank and condition are read from the singular values of `B` with its columns scaled to unit length (`mat::rank`), which do not depend on the order of the inputs, as the diagonal of an unpivoted QR would.

## References

- "Matrix Computations" (Golub & Van Loan, 2013), §5.3 (the full-rank least-squares problem)
- "Computer-Controlled Systems" (Åström & Wittenmark, 1997): feedforward from the inverse of the process model

## Examples

trajectory_feedforward

Linear axis following a planned move: the model's inverse feeds the move's force forward into an LQR's x_ref and u_ref
