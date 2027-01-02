# design::close_loop

Closes a designed inner law on its plant, and gives the closed loop as the plant of an outer design.

Header <damp/design/close_loop.hpp>, Category Cascade control

## Overview

An outer loop drives the inner loop's reference, so its plant is the closed inner loop and not the plant behind it. The model combines the inner law's discrete tick (its result's `to_state_space()`) with the sampled plant and its delays. Its inputs are the inner references the outer command drives, and its outputs are the plant outputs the outer law reads. Pass it to the outer design as a discrete plant, with no `Ts`. An inner `MPC` enters as its unconstrained law, which is exact while no constraint is active. A law with terms added to its command (`design::augment`, `design::feedforward`) enters with them, but for one with a repetitive controller, whose model would have a state for each sample of its period.

## Example

```cpp
// A DC motor: x = y = [current, speed], u = voltage
constexpr StateSpace motor{
    .A = Matrix{{-1000.0, -50.0}, {500.0, -0.1}},
    .B = Matrix{{1000.0}, {0.0}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
};
// Its winding alone, the back-EMF left out: the current loop's model
constexpr StateSpace winding{.A = Matrix{{-1000.0}}, .B = Matrix{{1000.0}}, .C = Matrix{{1.0}}};

constexpr double kTs = 1e-4; // [s] the current loop's period
constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega_n = 3000.0});
// The current loop closed on the motor: from i_ref to the speed, at the speed loop's 1 ms
constexpr auto kInner = design::close_loop(
    motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});

constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI});
constexpr auto kDrive = design::cascade(kSpeed, kInner); // both laws as one, Law<kDrive, float>
```

## Description

- `design::close_loop(plant, inner, opts...);`: Closes a designed inner controller around its plant to form a discrete plant model for outer-loop design.

```cpp
template<PlantModel P, typename Inner, typename... Opts>
constexpr auto design::close_loop(const P& plant, const Inner& inner, const Opts&... opts);
```

A single-loop inner law (PID, PR, lead-lag, ADRC, or Smith predictor) reads one output. On a plant with several, name that output with `InnerOutputs`. One designed about an operating point (a PID or a Smith predictor with an `OperatingPoint`) holds only its `u_op` and `y_op`, so its plant is the linearization about the same point, and the model carries it, with `y_op` as the reference's value there. A plant without a point does not compile with it. An LQ law or an `MPC` about a point holds the states there too, so on a plant without a point the model carries the law's. An inner design or a linearization that failed is refused with its own status.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `plant` | `P` | Plant the inner law drives: a `StateSpace`, continuous or discrete at the inner law's period, or a linearization carrying its operating point. |
| `inner` | `Inner` | Inner law's design result. Its sample period is the inner loop's. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Closed loop

- `DrivenReferences`: Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}`.
Read more about DrivenReferences →

- `InnerOutputs`: Selects the plant outputs that the inner law reads, as in `InnerOutputs{0}`.
Read more about InnerOutputs →

- `OuterOutputs`: Selects the plant outputs that the outer law reads, as in `OuterOutputs{1}`.
Read more about OuterOutputs →

- `InnerTicks`: Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}`.
Read more about InnerTicks →

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::close_loop

The delay of the plant's input. It can be the one the inner law was designed with or a different one.

Read more about InputDelay →

- `OutputDelay`: Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output.

#### On design::close_loop

The delay of the plant's readings, including those the outer law reads.

Read more about OutputDelay →

## Output arguments

A `ClosedLoopModel` holding the plant, the inner result, and the discrete closed-loop model.

- `ClosedLoopModel`: Holds a closed inner loop as the plant of an outer design: a discrete model from the driven inner references to the outputs the outer law reads.

`design::close_loop` returns it. It is a `PlantModel`, so an outer design takes it like any discrete plant, in its form without `Ts`. Its states are the plant's, then the delay states of an `InputDelay` and an `OutputDelay`, then the inner law's. About an operating point (a linearization as the plant, or an inner law designed about a point), it carries that point with the driven references' values there as its `.u`, and an outer LQ law or MPC on it works in absolute units.

| Member | Meaning |
| --- | --- |
| `plant` | The plant, as given. |
| `inner` | The inner law's result, as given. |
| `loop` | The closed inner loop at the outer period, in deviations from the point where there is one. |
| `references` | Inner reference indices driven by the outer command (`DrivenReferences`). |
| `outputs` | Plant output indices the outer law reads (`OuterOutputs`). |
| `inner_ticks` | Inner-loop ticks per outer-loop tick (`InnerTicks`). |
| `inner_plant` | The plant at the inner law's period, its delays in it, from the law's commands to what it reads. |
| `operating_point` | The point: the states (the inner law's at rest there), the driven references as .u and the measured outputs as .y. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason closing the loop failed. |

#### Functions

- `as<U>();`: The same model in another scalar.

```cpp
template<typename U>
constexpr auto as() const;
```

- `to_state_space();`: The closed inner loop, the model an outer design runs on.

```cpp
constexpr const StateSpace<NX, NU, NY, T>& to_state_space() const;
```

- `at_rest();`: Returns true on a success: `close_loop` refuses a plant whose point is not at rest.

```cpp
constexpr bool at_rest() const;
```

- `reads_zero();`: Returns true on a success: `close_loop` refuses a linearization about no point whose output there is not 0.

```cpp
constexpr bool reads_zero() const;
```

## Errors

| DesignStatus | When |
| --- | --- |
| `not_stabilizable` | The inner loop is not stable on the modes of this plant that the inner law's readings show. Any other mode, such as the position outside a speed loop, is left to the outer design, even one that grows. An outer `design::pid` takes a mode its own reading does not show only where that mode does not grow. |
| `non_finite_model` | An entry of the plant is not finite. |
| `bad_index_lists` | An index of `DrivenReferences`, `InnerOutputs`, or `OuterOutputs` is out of range or listed twice. |
| `invalid_sample_time` | The inner law has no sample period, or a discrete plant has a different one. |
| `invalid_parameter` | One of three cases. (1) `InnerTicks` is 0. (2) An output that the inner or the outer law reads has a feedthrough (`D ≠ 0`). A reading is taken before the tick's command, so it holds `D` times the previous command: give the plant that command as a state, with `D` in its `C`. The terms of a `design::augment` read an output too, also beside a law on the measured state. (3) The inner law was designed about a different point than the plant's, with another `u` or other values of what the law reads. |
| `not_at_rest` | The plant is a linearization whose point is not an equilibrium. |
| `output_offset` | The plant is a linearization without an `OperatingPoint` whose output at the origin is not 0. |
| `singular` | At the operating point, no reference makes the inner law command `u_op`. |
| `not_converged` | The model overflows within one period. |

## Algorithm

Samples the plant with a zero-order hold at the inner period, and closes the loop on it exactly.

With `InnerTicks{N}`, the model is $\Phi = A^N$ and $\Gamma = \sum_{k<N} A^k B$: the outer command is held over the `N` inner ticks, as in MATLAB®'s `d2d` of a zero-order-hold model. The model assumes that the outer command reaches the inner law on the tick that computes it. If your inner loop reads the outer command one tick later, the real loop has one inner period of delay more than the model.

## Compare with MATLAB®

Compare with MATLAB®'s `d2d(feedback(G * C, 1), N * Ts)`.

## See also

- `design::cascade`, which runs the outer law and the inner one as one law, on this model's timing, and with a `Separation` compares their bandwidths

## Examples

servo_cascade

Motor position cascade: a current PI at 10 kHz, and an LQGI on the angle designed on the closed current loop at 1 kHz
