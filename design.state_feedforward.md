# design::state_feedforward

Computes the feedforward input for a state reference by inverting the model. From the reference now and one sample ahead, the input is the least-squares solution $u^\star_k$ of $B u = x^\star_{k+1} - A x^\star_k$. Deploy it as a `StateFeedforward` (`StateFeedforward ff{res}` or `Law<kRes, T>`), which runs two matrix–vector products per tick and holds no state.

Header <damp/design/model_inverse.hpp>, Category State feedback and MPC

## Description

- `design::state_feedforward(sys, [Ts,] opts...);`: Designs plant-inversion feedforward for a continuous plant discretized by ZOH at Ts (matching `state_feedforward` on discretize(plant, Ts)).

```cpp
template<class P, typename... Opts>
constexpr auto design::state_feedforward(const P& plant,
                                         detail::plant_scalar_t<P> Ts,
                                         const Opts&... opts);

template<class P, typename... Opts>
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

- `InputDelay`: Models an actuator transport delay of θ seconds between issuing a command and the plant receiving it, using N delay states per input (0 ≤ θ ≤ N·Ts).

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

| Member | Meaning |
| --- | --- |
| `B_pinv` | B⁺ = (BᵀB)⁻¹Bᵀ (NU × NX): feedforward input per unit step of the state reference, from one sample to the next. |
| `drift` | B⁺(A − I) (NU × NX): the input per unit state reference that the model's own motion (A − I)·x* supplies, subtracted from B⁺(x*{k+1} − x_k). |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `operating_point` | The operating point on the feedforward's model, present only about a point (OP): `x_op`, each delay state at `u_op`, and `u_op` (no y: it reads none), so x* and u* are absolute. |

The result runs as `StateFeedforward`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | The model is continuous (`Ts == 0`). With `Ts`: The plant is already discrete, or `Ts` is not finite and positive. |
| `bad_weights` | An entry of the model is not finite. |
| `singular` | `B` does not have full column rank, or is too close to losing it (two inputs that act alike). The limit on its condition number, with columns scaled to unit length, is `1/√ε`: 2900 in `float` and `6.7·10⁷` in `double`. Past it, more than half the digits of `u*` are rounding error. |
| `invalid_parameter` | An entry of the operating point is not finite. With `Ts`: The `InputDelay` is outside `0 ≤ θ ≤ N·Ts`. |
| `not_at_rest` | The plant is a linearization whose point is not an equilibrium of its model (`LinearizationResult::drift`). The feedforward would hold `u_op` at `x_op`, where the model moves. |
| `output_offset` | The plant is a linearization without an `OperatingPoint` whose output at the origin, `h(0, 0)`, is not 0. A law about no point would take that offset for a deviation. |
| `not_converged` | With `Ts`: The sampled model overflows within one period. |

## Algorithm

Computes `B⁺` from the Householder QR of `B` (`B = Q R`) as `R⁻¹ Qᵀ` by back substitution, with no normal equations and no matrix inverse. Rank and condition are read from the singular values of `B` with its columns scaled to unit length (`mat::rank`), which do not depend on the order of the inputs.

The diagonal of an unpivoted QR does depend on it. For `B = [b₀, b₀ + 10⁻⁴·b₂, b₂]` with `σ₃/σ₁ = 10⁻¹⁷`, every `|R(j, j)|` clears its threshold and `B⁺` has entries of `2·10¹⁶`. With the same columns ordered as `[b₀, b₂, b₀ + 10⁻⁴·b₂]`, the last one shows the rank loss.

## References

- "Matrix Computations" (Golub & Van Loan, 2013), §5.3 (the full-rank least-squares problem)
- "Computer-Controlled Systems" (Åström & Wittenmark, 1997): feedforward from the inverse of the process model
