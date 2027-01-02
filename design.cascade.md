# design::cascade

Runs an outer law around an inner one, each of any kind and of any number of inputs and outputs, as one law.

Header <damp/controllers/cascade.hpp>, Category Cascade control

## Overview

The outer law's command is the inner law's reference: a speed loop around a current loop, a voltage loop around the currents of an inverter, or an LQG on the position around a servo's own loops. Both are designed on their own, the outer one on the closed inner loop that `design::close_loop` gives, and the cascade checks that they fit, runs each at its period, and keeps the outer law from winding up while the inner one is on a limit.

## Example

```cpp
// A DC motor: x = y = [current, speed], u = voltage
constexpr StateSpace motor{
    .A = Matrix{{-1000.0, -50.0}, {500.0, -0.1}},
    .B = Matrix{{1000.0}, {0.0}},
    .C = Matrix{{1.0, 0.0}, {0.0, 1.0}},
};
constexpr StateSpace winding{.A = Matrix{{-1000.0}}, .B = Matrix{{1000.0}}, .C = Matrix{{1.0}}};
constexpr design::ActuatorLimits kVolts{.lower = -24.0, .upper = 24.0};
constexpr design::ActuatorLimits kAmps{.lower = -5.0, .upper = 5.0};

constexpr double kTs = 1e-4; // [s] the current loop's period
constexpr auto kCurrent = design::pid(winding, kTs, design::PolePlacement{.omega_n = 3000.0}, kVolts);
// The current loop closed on the motor, and the speed loop on it, at one tick in 10
constexpr auto kInner = design::close_loop(motor, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, design::InnerTicks{10});
constexpr auto kSpeed = design::pid(kInner, design::LoopShape{.crossover = 200.0, .mode = PIDMode::PI}, kAmps);

constexpr auto kDrive = design::cascade(kSpeed, kInner); // or cascade(kSpeed, kCurrent, design::InnerTicks{10})
static constinit Law<kDrive, float> drive;
float v = drive.step(w_ref, w, i); // each tick of the current loop
```

## Description

- `design::cascade(outer, inner, opts...);`: Designs a cascade: an outer law whose commands are the references of an inner law, deployed as one law.

```cpp
template<typename Outer, typename Inner, typename... Opts>
constexpr auto design::cascade(const Outer& outer, const Inner& inner, const Opts&... opts);
```

Give it the closed loop the outer law was designed on: the inner law, the references driven, and the ticks come from it. With the inner law's own design, give the last two as options.

#### Three loops

The inner law may be a cascade, whose tick then takes a measurement for each law, `step(r, m_position, m_speed, m_current)`:

```cpp
constexpr auto kDrive = design::cascade(kSpeed, kCurrent, design::InnerTicks{10});      // the speed law on one tick in 10
constexpr auto kServo = design::cascade(kPosition, kDrive, design::InnerTicks{100});    // the position law on one in 100 of the same
```

The closed loop of a closed loop, `design::close_loop(kInner, kSpeed, …)`, gives the same law, `design::cascade(kPosition, kSpeedLoop)`.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `outer` | `Outer` | The design of the outer law, one command per inner reference it drives. |
| `inner` | `Inner` | The inner law's closed loop (`design::close_loop`), or its design: a law with references. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Closed loop

- `DrivenReferences`: Selects the inner-loop references that the outer command drives, as in `DrivenReferences{0}`.

#### On design::cascade

Only beside an inner law's own design, as a closed loop names them already. The references left out are the cascade's own: its tick takes them after the outer law's reference.

Read more about DrivenReferences →

- `InnerTicks`: Sets the number of inner-loop ticks per outer-loop tick, as in `InnerTicks{10}`.

#### On design::cascade

Only beside an inner law's own design, as a closed loop has its ticks already.

Read more about InnerTicks →

- `Separation`: Refuses a cascade whose inner loop is not at least `min_ratio` times faster than its outer loop.

#### On design::cascade

Only with the inner law's closed loop, and an outer law with a linear loop to measure, as `design::loop_margins` takes it. The result then carries the ratio found and the two bandwidths, a `WithSeparation`.

Read more about Separation →

## Output arguments

A `CascadeResult`, which holds both designs, with a `Separation` a `WithSeparation`, which holds its bandwidths too.

- `CascadeResult`: Holds the designs of an outer law and of the inner one it commands, checked together.

It deploys as a `Law`, as each of its parts does, and it is a law's design itself: the inner one of another cascade, or the law of `design::prefilter`, `design::series`, or `design::actuator_map`.

| Member | Meaning |
| --- | --- |
| `outer` | The outer law's design. |
| `inner` | The inner law's design. |
| `references` | The inner references the outer command drives, in its order (`DrivenReferences`). |
| `inner_ticks` | The inner law's ticks per tick of the outer law (`InnerTicks`). |
| `Ts` | [s] The inner law's sample period, at which the cascade ticks. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `part<I>();`: The outer law's design, part 0, or the inner law's, part 1.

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

The result runs as `Cascade`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `bad_index_lists` | A `DrivenReferences` lists an index out of range, or one twice. |
| `invalid_sample_time` | The outer law's sample period is not `InnerTicks` times the inner law's, or around an inner cascade not a whole number of ticks of its outer law. |
| `invalid_parameter` | `InnerTicks` is 0; the outer law's command and the inner references it drives have other values at the operating points of the two designs; or a driven reference holds an output that is the input's too (`D ≠ 0`), of an inner law that measures the state. |
| `margins_not_met` | With a `Separation`, the inner loop is not that many times faster than the outer one (the result's `separation` says how many), or one of the two has no bandwidth. `invalid_parameter` for a ratio that is not finite and above 0, and `not_stabilizable` where the outer law does not hold the closed inner loop. |
| `not_schedulable` | The inner law is a table of designs (`design::schedule`) on a measured state, and the outputs its references hold are another map of that state at another point. |

## Algorithm

The outer law runs on one tick in N of the inner law, and the inner law on every one, on the outer command held in between, which is the timing of the closed loop's model.

While a command of the inner law is on a limit, or a limit on a state or an output inside that law is active, the inner loop cannot follow its references. The outer law is told so once in its tick, by back-calculation: of each channel, that its command was where the output it drives is, and no further back than the last command the inner loop could follow. With $c$ the outer command, $c_h$ the last one that went out with the inner law on no limit, and $y$ the output,

$$
c_{told} = \mathrm{clamp}\left(y,\; \min(c, c_h),\; \max(c, c_h)\right).
$$

So a channel whose output still follows its command is not held for a limit on an input that has little to do with it, and one whose output does not is held where the inner loop is: the external reset of a process cascade, applied while the inner loop is limited. Two axes of current loops inside speed loops, the first at its voltage limit for 5 s and the second stepped, at an outer tracking time of 0.05 s, give on the second speed an integral of the absolute error of:

| Coupling of the axes | This rule | Every channel held at $c_h$ | None |
| --- | --- | --- | --- |
| 0 | 0.57 | 5.65 | 0.73 |
| 5 % | 0.74 | 5.60 | 3.00 |
| 30 % | 1.85 | 6.11 | 21.8 |

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: anti-windup by tracking
- "Process Control Systems" (Shinskey, 1996): external reset feedback in a cascade

## See also

- `design::close_loop`, whose closed loop is the outer design's plant

## Examples

reaction_wheel

Single-axis reaction-wheel stabilization — one plant and many designs, from a PI cascade to an MPC, each within the motor's torque

servo_cascade

Motor position cascade: a current PI at 10 kHz, and an LQGI on the angle designed on the closed current loop at 1 kHz
