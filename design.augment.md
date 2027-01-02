# design::augment

Adds terms that run beside a law to its command, u = `u_fb`(r, y) + Σ uᵢ, and clamps the sum.

Header <damp/controllers/sum.hpp>, Category Cascade control

## Overview

A disturbance observer (`design::dob`) adds the estimate of a disturbance at the plant's input, with its sign changed. A repetitive controller, a PR, or a lead-lag adds its output on the error r − y, such as a PR at a harmonic that a PID leaves. No part winds up behind the clamp, and none takes up what another one pushes.

## Example

```cpp
constexpr double     kTs = 1e-3;
constexpr StateSpace kPlant{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}}; // 10/(s + 10)
constexpr auto       kDob = design::dob(kPlant, kTs, design::DOBSpec{.bandwidth = 200.0});
constexpr auto       kSpeed = design::pid(kPlant, kTs, design::LoopShape{.crossover = 30.0});
constexpr auto       kDrive = design::augment(kSpeed, kDob, design::ActuatorLimits{.lower = -12.0, .upper = 12.0});

static constinit Law<kDrive, float> drive; // the designs and the limits are constants of the type
float u = drive.step(r, y);                // each period: the PID, the observer, the clamp on their sum
```

## Description

- `design::augment(law, rest...);`: Designs a law with terms added to its command, a disturbance observer or terms on the error, ahead of the actuator's limits.

```cpp
template<typename Inner, typename... Rest>
constexpr auto design::augment(const Inner& law, const Rest&... rest);
```

The law has one command and one reference: a SISO law, or an LQ law of a plant with one input and one tracked output. A term on the error, or an observer, belongs to one loop, an input paired with an output, which a coupled plant does not have: there an LQ law's or an MPC's `InputDisturbance` is the observer. An MPC is refused, as it plans its inputs over the actuator's range without the terms' share, and so is a second law with an integral, such as a PID as a term: how two integrals of one error share a command is not determined.

Each term is in the feedback loop, so the margins of the law's own design are not the ones of the loop that runs.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `law` | `Inner` | The design of the law, with one command and one reference. |
| `rest` | `Rest...` | The designs of the terms, at the law's sample period, then the options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::augment

The actuator's, on the sum. Give them here and not to the parts.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::augment

The actuator's, on the sum.

Read more about ActuatorRateLimits →

It takes no `Require`, and one on the law's design does not cover the terms. `design::loop_margins(plant, kDrive)` measures the loop that runs, terms included. It takes no sum with a repetitive controller, whose model would have a state for each sample of its period: see `design::repetitive` for the condition its loop has to meet.

## Output arguments

A `SumResult`, which holds the designs and the limits.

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
| `invalid_sample_time` | A term is designed at another sample period than the law. |
| `invalid_parameter` | A limit is not a box. |

## Algorithm

With $v$ the input that went out and $e = v - \sum u_i$ what the clamp cut off, the parts are told shares of $e$ that add up to it, and each corrects itself on its share by back-calculation, by $\min(T_s/T_t, 1)$ of it with $T_t$ its tracking time. The law first gives up what it alone asked past $v$. The rest of $e$, which no part asked alone, is shared in proportion to each part's room: a term on the error can give up its own command, down to 0, and the law its own, down to its rest, 0 or the operating point's u, or to $v$ where that is farther. Each part gives up the same fraction of its room, so the shares add up to $e$, or to all the room there is where an observer's estimate went past the limit.

Shares that add up to $e$ correct the sum by $e$ a tick at most, as back-calculation corrects one law. Told of all of $e$, each part would take the others' excess for its own, and N parts with short tracking times would correct the sum N times over: the input swings to the other limit, and three parts chatter for as long as the clamp lasts. Bounded by its room, no part takes up what another one pushes: a PR does not grow behind the law, and a repetitive controller does not drift against it. The law goes first, as its integral holds the command's level, and a term's memory rings when it is corrected. The observer is told the plant's input instead, which its estimate needs, and so is an estimator in the law.

Back-calculation is Åström and Hägglund's. The split between the parts is Damp's own, chosen on runs of a PI beside a PR, two PRs, a repetitive controller, and a lag, at tracking times from Ts to 50 ms.

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation
