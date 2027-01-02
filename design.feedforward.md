# design::feedforward

Adds a feedforward of the reference to a law's command, u = F(r) + `u_fb`(r, y), and clamps the sum, so that a step of the reference moves the actuator at once and the law corrects what is left.

Header <damp/controllers/sum.hpp>, Category Cascade control

## Overview

F is a gain, such as 1 over the plant's gain at DC, or a filter: a low-pass, a model of your own such as the plant's inverse behind a roll-off (`design::to_coeffs`), or an FIR filter. It is outside the feedback loop: the law answers a disturbance as it does alone, and its margins stay the ones of its own design.

## Example

```cpp
constexpr double     kTs = 1e-3;
constexpr StateSpace kPlant{.A = Matrix{{-10.0}}, .B = Matrix{{5.0}}, .C = Matrix{{1.0}}}; // 5/(s + 10): 0.5 at DC
constexpr auto       kSpeed = design::pid(kPlant, kTs, design::LoopShape{.crossover = 20.0});
constexpr auto       kDrive = design::feedforward(kSpeed, 1.0 / 0.5, design::ActuatorLimits{.lower = -12.0, .upper = 12.0});

static constinit Law<kDrive, float> drive; // both designs and the limits are constants of the type
float u = drive.step(r, y);                // each period: 2·r, the PID, the clamp on their sum

// An LQI with two inputs and two references
constexpr auto kBoth = design::feedforward(kLqi, Matrix{{2.0, 0.0}, {0.1, 1.5}}, design::ActuatorLimits{.lower = {-12.0, -5.0}, .upper = {12.0, 5.0}});
```

## Description

- `design::feedforward(law, ff, opts...);`: Designs a law with a feedforward of its reference added to its command, ahead of the actuator's limits.

```cpp
template<typename LawDesign, typename Forward, typename... Opts>
constexpr auto design::feedforward(const LawDesign& law, const Forward& ff, const Opts&... opts);
```

The law's integral then holds only what F leaves, the model's error and the disturbance, and it does not take F for a saturation. It still gathers r − y while y is on its way, so a step of r overshoots by that much: a `design::prefilter` ahead of the whole law smooths the step for F and the law alike.

The law is a SISO law, or an LQ law with a tracked output. On an LQ law with several commands or references F is a matrix, with a row for each command and a column for each reference: `Matrix{{2.0, 0.0}, {0.1, 1.5}}` for two and two. A filter as F takes a law with one of each. An LQ law with `TrackedOutputs` feeds its reference forward already, at the gain that holds the output there, so give it a filter with a gain of 0 at DC, or none. An MPC is refused, as it plans its inputs over the actuator's range without F's share. For a feedforward from a planned state or trajectory, use `design::state_feedforward` or `design::output_inverse`, and report its command as `back_calculate`'s `u_ff`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `law` | `LawDesign` | The design of the law, with a reference or several. |
| `ff` | `Forward` | The gain from r to u, a number, or the design of a filter at the law's sample period; with several commands or references a matrix. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::feedforward

The actuator's, on the sum. Give them here and not to the law.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::feedforward

The actuator's, on the sum. A step of r through a gain steps the command.

Read more about ActuatorRateLimits →

It takes no `Require`: F is outside the feedback loop, so one on the law's own design covers the loop that runs.

## Output arguments

A `SumResult`, which holds both designs and the limits, or with a matrix a `FeedforwardResult`.

- `SumResult`: Holds a law's design, the designs of the terms added to its command, and the limits on the sum, checked together.

It deploys as a `Law`, as each of its parts does.

| Member | Meaning |
| --- | --- |
| `law` | The law's design. |
| `terms` | The terms' designs, in the call's order. |
| `limits` | The limits on the sum, the input the plant gets. |
| `Ts` | [s] The sample period of every part. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `part<I>();`: The law's design, part 0, or the I-th term's, from 1.

```cpp
template<size_t I>
    requires(I < parts)
constexpr auto& part() const;
```

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr auto as() const;
```

- `to_state_space();`: Returns the law and its terms as one discrete state-space block from [r; y] to u, what `design::close_loop` and `design::loop_margins` close on the plant.

```cpp
constexpr auto to_state_space() const;
```

The runtime's tick with no limit active. y is what the law reads, as in its own block: the state on a law that measures it, and the output its terms read is then C·x. The states are the law's, then each term's in the call's order. A failed design's is the zero system. A sum with a repetitive controller has no block.

The result runs as `Sum`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `bad_filter` | The filter is not stable. |
| `invalid_sample_time` | The filter is designed at another sample period than the law. |
| `invalid_parameter` | A gain that is not finite, or a limit that is not a box. |

## Algorithm

The law is told of the clamp as `design::augment` tells it: of the part of what the clamp cut off that takes its own command toward 0, or the operating point's u, and by no more than takes it there. The rest is F's, which has nothing to unwind, as a stable filter does not wind up. Told of all of it, a law with a short tracking time would discharge its integral by F's excess, and take as long to charge it again. With several commands each one's cut is split so, and the law is told of them all at once.

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), ch. 5: feedforward
