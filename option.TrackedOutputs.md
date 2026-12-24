# TrackedOutputs

Gives a law a `y_ref` without integral action or a disturbance model, or picks which outputs `y_ref` covers.

Header <damp/design/tracked_outputs.hpp>, Kind design::kind::TrackedOutputs, Category Reference and handover

## Description

A law takes a `y_ref` when one of its options says which outputs it covers: this one, an `IntegralAction`, or a disturbance model. With none of them it is a regulator: it ticks with `step(x)` and has no `step(y_ref, x)`. The other two cover the outputs in their own `.outputs`, or every output, so a design needs `TrackedOutputs` in two cases:

- To track in feedforward alone: an LQR, an LQG, or an MPC with nothing to remove the offset.

- To track more outputs than an `IntegralAction` or a disturbance model acts on.

`TrackedOutputs{0}` and `TrackedOutputs{0, 2}` list plant outputs by zero-based index, and `y_ref` follows the list's order. `TrackedOutputs{}` is every measured output. A law takes it with or without a filter.

The law holds the listed outputs through the model's steady-state target, `x* = Nₓ·y_ref` and `u* = Nᵤ·y_ref`, the reference input of a textbook state-space design: the law `u = u* − K·(x − x*)` is MATLAB® users' precompensator `Nbar = Nᵤ + K·Nₓ` on `y_ref`, formed from the model (`StateFeedbackResult::reference_gain()`). A model error or a constant disturbance leaves an offset. An `IntegralAction` (LQI, LQGI) or a disturbance model (LQG, MPC) removes it, on every tracked output or on the ones its own `.outputs` lists. In a design with both, each lists its own outputs and no output is in both lists. An output that neither acts on is tracked in feedforward alone. An MPC's QP still weights every plant output, and pulls the ones not listed here toward `C·x*`.

A steady state holds at most one output per input. A list longer than the plant's inputs does not compile, and neither does `TrackedOutputs{}` on a plant with more outputs than inputs. An index out of range or listed twice is refused with `DesignStatus::bad_index_lists`.

`NZ` is deduced from the list, `TrackedOutputs{0, 2}` or `TrackedOutputs{{0, 2}}`.

```cpp
// A DC motor: x = [angle, speed], u = voltage, y = angle
constexpr double kTs = 0.001; // [s]
constexpr StateSpace motor{
    .A = Matrix{{0.0, 1.0}, {0.0, -20.0}},
    .B = Matrix{{0.0}, {200.0}},
    .C = Matrix{{1.0, 0.0}},
};
// An LQR on the measured state that holds the angle at angle_ref, in feedforward alone
static constexpr auto kLqr = design::state_feedback(motor, kTs, design::LQRCost{.Q = diag(100.0, 0.01), .R = 0.1},
                                                    design::TrackedOutputs{0});
static constinit Law<kLqr, float> law;
float motor_tick(float angle_ref, const ColVec<2, float>& x) {
    return law.step(angle_ref, x); // u* − K·(x − x*), with x* and u* from angle_ref
}
```

The guide compares the ways to hold `y_ref` (Guide: LQR with TrackedOutputs, or LQI).

## Fields

```cpp
design::TrackedOutputs{…}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.outputs` | `size_t[NZ]` | Zero-based indices of the measured outputs held at `y_ref`, each once; `y_ref` follows their order (left out: every measured output). |

## Designs

- `design::mpc`

The outputs `y_ref` holds through the target, in the listed order. `TrackedOutputs{}` is every output, and `TrackedOutputs{{0}}` on a plant with four outputs takes a scalar `y_ref`. Without it or a disturbance model the law is a regulator and takes no `y_ref`. The QP still weights every output, and pulls the ones not listed toward `C·x*`. A list of every output has to be in the plant's order (`bad_index_lists` otherwise), since the runtime then reads `y_ref` as the QP's reference on each. With as many outputs as inputs the steady state must be unique. With fewer it is the minimum-norm one that holds every `y_ref`. The design is refused with `singular` when there is none. More outputs than inputs do not compile, since no steady state holds them all. A disturbance model beside it takes the offset off every tracked output, or off the ones in its own `.outputs`, and the others are then in feedforward alone.

- `design::output_inverse`

Selects the controlled outputs, the rows of `C` and `D` whose reference the inverse follows, one per input and each once. Left out, they are every output, on a model with as many outputs as inputs. Any other count does not compile.

- `design::state_feedback`

Holds the listed outputs at `y_ref` through the model's steady-state target (`x* = Nₓ·y_ref`, `u* = Nᵤ·y_ref`), ticked as `step(y_ref, x)`. More tracked outputs than inputs do not compile, since no steady state holds them all. An `IntegralAction` or a disturbance model beside it acts on every tracked output, or on the ones in its own `.outputs`. An output that neither acts on is tracked in feedforward alone, so a load leaves an offset on it.

- `design::trim`

The outputs held at their `.y` targets.

## References

- "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), the reference input of state-space design (N_x, N_u)
