# design::close_loop

Closes a designed inner law on its plant, and gives the closed loop as the plant of an outer design. An outer loop drives the inner loop's reference, so its plant is the closed inner loop and not the plant behind it. The model combines the inner law's discrete tick (its result's `to_state_space()`) with the sampled plant and its delays. Its inputs are the inner references the outer command drives, and its outputs are the plant outputs the outer law reads. Pass it to the outer design as a discrete plant, with no `Ts`. An inner `MPC` enters as its unconstrained law, which is exact while no constraint is active.

Header <damp/design/close_loop.hpp>, Category State feedback and MPC

## Description

- `design::close_loop(plant, inner, opts...);`: Closes a designed inner controller around its plant to form a discrete plant model for outer-loop design.

```cpp
template<class P, typename Inner, typename... Opts>
constexpr auto design::close_loop(const P& plant, const Inner& inner, const Opts&... opts);
```

A single-loop inner law (PID, PR, lead-lag, ADRC, or Smith predictor) reads one output. On a plant with several, name that output with `TrackedOutputs`. An inner design or a linearization that failed is refused with its own status.

```cpp
constexpr double kTs = 1e-4;
constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega = 3000.0});
constexpr auto kInner = design::close_loop(motor, kCurrent, design::TrackedOutputs{0}, design::MeasuredOutputs{1}, design::InnerTicks{10}); // i_ref to speed, at 1 ms
constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.wc = 200.0, .mode = PIDMode::PI});
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `plant` | `P` | Plant the inner law drives: a `StateSpace`, continuous or discrete at the inner law's period, or a linearization carrying its operating point. |
| `inner` | `Inner` | Inner law's design result. Its sample period is the inner loop's. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Tracking

- `TrackedOutputs`: Gives a law a `y_ref` without integral action or a disturbance model, or picks which outputs `y_ref` covers.

#### On design::close_loop

The plant outputs the inner law reads and holds at its `r`, for a law that reads fewer than the plant has. Left out, the law reads every output, in order. A law on the measured state reads the state and takes no `TrackedOutputs`.

Read more about TrackedOutputs →

### Closed loop

- `DrivenReferences`: Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}`.
Read more about DrivenReferences →

- `MeasuredOutputs`: Selects the plant outputs that the outer law reads, as in `MeasuredOutputs{1}`.
Read more about MeasuredOutputs →

- `InnerTicks`: Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}`.
Read more about InnerTicks →

### Plant

- `InputDelay`: Models an actuator transport delay of θ seconds between issuing a command and the plant receiving it, using N delay states per input (0 ≤ θ ≤ N·Ts).

#### On design::close_loop

The delay of the plant's input. It can be the one the inner law was designed with or a different one.

Read more about InputDelay →

- `OutputDelay`: Models a measurement transport delay of θ seconds using N delay states per output (0 ≤ θ ≤ N·Ts), so the reading arriving at sample k is y(t_k − θ).

#### On design::close_loop

The delay of the plant's readings, including those the outer law reads.

Read more about OutputDelay →

## Output arguments

A `ClosedLoopModel` holding the plant, the inner result, and the discrete closed-loop model.

| Member | Meaning |
| --- | --- |
| `plant` | The plant, as given. No outer design reads it: it is kept for `design::cascade` (#88), which reaches the innermost of three loops through it. |
| `inner` | The inner law's result, as given. No outer design reads it: it is kept for `design::cascade` (#88), which runs it under the outer law. |
| `loop` | The closed inner loop at the outer period, in deviations from the point where there is one. |
| `references` | Inner reference indices driven by the outer command (`DrivenReferences`). |
| `outputs` | Plant output indices measured by the outer law (`MeasuredOutputs`). |
| `inner_ticks` | Inner-loop ticks per outer-loop tick (`InnerTicks`). |
| `operating_point` | The point: the states (the inner law's at rest there), the driven references as .u and the measured outputs as .y. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason closing the loop failed. |

## Errors

| DesignStatus | When |
| --- | --- |
| `not_stabilizable` | The inner loop is not stable on the modes of this plant that the inner law's readings show. Any other mode, such as the position outside a speed loop, is left to the outer design, even one that grows. An outer `design::pid` takes a mode its own reading does not show only where that mode does not grow. |
| `bad_weights` | An index of `DrivenReferences` is out of range or listed twice, or an entry of the plant is not finite. |
| `bad_output_lists` | An index of `MeasuredOutputs` or `TrackedOutputs` is out of range or listed twice. |
| `invalid_sample_time` | The inner law has no sample period, or a discrete plant has a different one. |
| `invalid_parameter` | One of three cases. (1) `InnerTicks` is 0. (2) An output that the inner or the outer law reads has a feedthrough (`D ≠ 0`). A reading is taken before the tick's command, so it holds `D` times the previous command: give the plant that command as a state, with `D` in its `C`. (3) The inner law was designed about a different point than the plant's, with another `u` or other values of what the law reads. |
| `not_at_rest` | The plant is a linearization whose point is not an equilibrium. |
| `output_offset` | The plant is a linearization without an `OperatingPoint` whose output at the origin is not 0. |
| `singular` | At the operating point, no reference makes the inner law command `u_op`. |
| `not_converged` | The model overflows within one period. |

## Algorithm

Samples the plant with a zero-order hold at the inner period, and closes the loop on it exactly.

With `InnerTicks{N}`, the model is $\Phi = A^N$ and $\Gamma = \sum_{k<N} A^k B$: the outer command is held over the `N` inner ticks, as in MATLAB®'s `d2d` of a zero-order-hold model. The model assumes that the outer command reaches the inner law on the tick that computes it. If your inner loop reads the outer command one tick later, the real loop has one inner period of delay more than the model.

## Compare with MATLAB®

Compare with MATLAB®'s `d2d(feedback(G * C, 1), N * Ts)`.
