# design::lead

Designs a lead compensator, which adds phase at the crossover to raise the phase margin and speed up the response.

Header <damp/controllers/lead_lag.hpp>, Category Single-loop control

## Overview

It is one first-order section $C(s) = K(s + z)/(s + p)$ with $z < p$, whose largest phase advance, $\varphi_{\max}$, is at $\omega_c$. Use it on a plant you have a model of, where a PD's derivative would amplify the sensor's noise: the lead's gain stops rising above $p$. On a plant, `lead(plant, kTs, LeadSpec{…})`, the gain makes the loop cross the unit circle at $\omega_c$, and the loop is certified as it runs. Without one, this form's gain at $\omega_c$ is 1, so the loop crosses there only where the plant's gain is 1. Deploy as `Law<kRes, T>` or construct a `LeadLagController` from the result. It accepts the same trailing options as `design::lead_lag`.

## Example

```cpp
constexpr double kTs = 1e-3;
// A motor's angle from its voltage, 50/(s(s + 5)): −166° at 20 rad/s, and the lead adds 46°
constexpr auto kMotor = TransferFunction{.num = {50.0}, .den = {1.0, 5.0, 0.0}};
constexpr auto kLead = design::lead(kMotor, kTs, design::LeadSpec{.phase_boost = 45.0, .crossover = 20.0},
                                    design::ActuatorLimits{.lower = -12.0, .upper = 12.0});
static constinit Law<kLead, float> lead; // each tick: u = lead.step(r, y);
// Without the plant, a section of unit gain at ωc: design::lead({.phase_boost = 45.0, .crossover = 20.0}, kTs)
```

## Description

- `design::lead(spec, Ts, opts...);`: Designs a lead compensator that adds phase boost at crossover, deployed at Ts.

```cpp
template<typename T = double, typename... Opts>
constexpr auto design::lead(const LeadSpec<T>& spec, T Ts, const Opts&... opts);
```

- `design::lead(plant, [Ts,] spec, opts...);`: Designs a lead at Ts on a continuous plant, its gain set so that the loop crosses at ωc.

```cpp
template<typename P, typename Spec, typename... Opts>
constexpr auto design::lead(const P& plant,
                            auto Ts,
                            const Spec& spec = Spec{},
                            const Opts&... opts);

template<typename P, typename Spec, typename... Opts>
constexpr auto design::lead(const P& plant, const Spec& spec = Spec{}, const Opts&... opts);
```

With Ts, the plant is continuous, a SISO `StateSpace` or `TransferFunction`. It is sampled at `Ts` by a zero-order hold, with the states of an `InputDelay` and a `MeasurementFilter`, and the design is the form without `Ts` on that model: the loop the firmware runs crosses the unit circle at $z = e^{j\omega_c T_s}$ and is certified, so `design::loop_margins` measures the crossover asked for at any `Ts`. The sections are placed at $\omega' = (2/T_s)\tan(\omega_c T_s/2)$, which Tustin maps onto ωc.

```cpp
constexpr double kTs = 1e-4;
constexpr auto kLoop = design::lead(
    plant, kTs, design::LeadSpec{.phase_boost = 35.0, .crossover = 200.0},
    design::InputDelay{kTs});
```

#### Without `Ts`

Designs a lead on a discrete plant, its gain set so that the loop crosses at ωc.

This form takes a discrete SISO `StateSpace`, whose `Ts` is the law's. The sections are placed at $\omega' = (2/T_s)\tan(\omega_c T_s/2)$, which Tustin maps onto ωc, so the sampled law is placed at ωc as the spec says. Its gain makes the sampled loop $C(z)P(z)$ cross the unit circle at $z = e^{j\omega_c T_s}$, with the sign of the plant's low-frequency gain, or the other where only that one holds the loop. The loop is certified as `design::pid`'s `LoopShape` certifies it: every pole that the plant's output shows inside the unit circle, and no mode it does not show growing.

```cpp
constexpr auto kLoop = design::lead(discrete_plant, design::LeadSpec{.phase_boost = 35.0, .crossover = 200.0});
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `plant` | `P` | Without `Ts`: Discrete SISO plant, a `StateSpace` with its `Ts`, which is the law's. With `Ts`: Continuous SISO plant, a `StateSpace` or a `TransferFunction`. |
| `Ts` | `T` or the plant's scalar | Controller sample period [s], finite and positive. |
| `spec` | `LeadSpec` | `lead(spec, Ts, opts...)`: Desired phase boost φ and target crossover frequency ωc. Without `Ts`: `LeadSpec`, its type named: the crossover ωc of the sampled loop, and the rest as without a plant. With `Ts`: `LeadSpec`, its type named: the crossover ωc of the loop, and the rest as without a plant. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::lead

Clamps the output `step()` returns, and the section's recursion runs on that clamped output, so it holds at the clamp.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::lead

Limits the output's rate, and the recursion runs on that clamped output too.

Read more about ActuatorRateLimits →

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::lead

Available only with `Ts`: delays are discretized together with the continuous plant.

On a continuous plant alone, the loop's delay θ in seconds, the design's alone: the law holds no delay states. The gain is fitted and the loop certified on the plant sampled with the delay. A design without a plant, or on a discrete one, refuses it at compile time.

Read more about InputDelay →

- `MeasurementFilter`: Puts the filter that runs on the reading in the loop the design tunes and checks.

#### On design::lead

On a plant alone, the filter on the reading, in the loop. The gain is fitted on the plant's response times the filter's at ωc, so the loop crosses there through the filter, and the loop is certified with the filter's states. The sections stay where the spec places them, so the phase the filter takes at ωc comes out of the margin: add it to a lead's `.phase_boost`. A design from its spec or its gains alone refuses it at compile time.

Read more about MeasurementFilter →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::lead

The loop's input and output where it works. The output is `u_op` plus the sections' own, and the limits are absolute. A design from its spec or its gains, or on a `TransferFunction`, has no states, so it takes `{.x = {}, .u, .y}`; a `StateSpace` takes the plant's point, and a linearization as the plant carries its own.

Read more about OperatingPoint →

### More

- `Handover`: Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`.

#### On design::lead

Only where the last section's pole is at `p = 2/Ts`, which Tustin maps to the origin of the z-plane, and which holds no memory of its output for `track()` to preload. After a `track(u, e)` the first output is then `u` clamped into the actuator limits, and the mismatch with the law's own decays by `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design refuses the option there.

Read more about Handover →

- `Require`: Refuses a design whose loop misses the margins given, with `DesignStatus::margins_not_met`.

#### On design::lead

On a plant alone, on the loop the firmware runs, the plant sampled at the law's period with the `InputDelay`'s states and the `MeasurementFilter`'s. A design from its spec or its gains alone refuses it at compile time.

Read more about Require →

## Output arguments

Single-section design result (`LeadLagResult`).

- `LeadLagResult`: Holds a lead-lag design deployed at a sample period: its sections in series, the limits the law starts with, and Ts.

C(s) = Π K_i(s + z_i)/(s + p_i), section 0 first. `LeadLagController` runs each section by Tustin at T_s, the map of a product being the product of the maps.

A design about an operating point (`Holds::point`) holds the loop's `u_op` and `y_op`, and one with a `design::Handover` (`Holds::handover`) its fade time; without them the result holds nothing for them.

| Member | Meaning |
| --- | --- |
| `gains` | Parameters (K, z, p) for each section in series, starting from the input. |
| `limits` | Initial limits on the output and output rate. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `fade_time` | [s] `Handover::fade_time`, on a design that took a Handover. |
| `operating_point` | The loop's input and output at the operating point, `u_op` and `y_op`, on a design about one (a linearization as the plant, or an `OperatingPoint` option). |

#### Functions

- `as<U>();`: The same design in another scalar.

```cpp
template<typename U>
constexpr LeadLagResult<U, NS, Parts> as() const;
```

- `to_continuous_transfer_function();`: Continuous-time transfer function Π K_i(s + z_i)/(s + p_i), highest power of s first.

```cpp
constexpr TransferFunction<NS + 1, NS + 1, T> to_continuous_transfer_function() const;
```

- `to_continuous_state_space();`: Returns the continuous law C(s) as a state-space model from e = r − y to u: the series, section 0 first, one state per section. A failed design is the zero system.

```cpp
constexpr StateSpace<NS, 1, 1, T> to_continuous_state_space() const;
```

- `to_state_space();`: The law as a discrete state-space block from [r; y] to u, what `design::close_loop` and the margins close on the plant.

```cpp
constexpr StateSpace<NS, 2, 1, T> to_state_space() const;
```

The runtime's tick, the continuous series mapped by Tustin at T_s, on r − y. The limits are not part of it. A failed design is the zero system.

The result runs as `LeadLagController`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_sample_time` | `lead(spec, Ts)` | `Ts` is not finite and positive. |
| `invalid_sample_time` | `lead(plant, spec)` | The plant is continuous (this form takes a discrete one), or `Ts` is not finite and positive. Also a `MeasurementFilter` at another period, or a continuous one. |
| `invalid_sample_time` | `lead(plant, Ts, spec)` | The plant is discrete (this form takes a continuous one), or `Ts` is not finite and positive. Also a `MeasurementFilter` designed at another period. |
| `invalid_parameter` | `lead(spec, Ts)` | A spec field or limit is out of domain, ωc is at or above the Nyquist frequency, a discrete coefficient overflows at `Ts`, or a `Handover` is given where the last section's pole is not at `p = 2/Ts` or with a `fade_time` that is not finite and positive. |
| `invalid_parameter` | `lead(plant, spec)` | A spec field or a limit is out of its domain, ωc is at or above the Nyquist frequency, a discrete coefficient overflows at `Ts`, a `TransferFunction` has `den[0] = 0`, or a `Handover` is given (its last section's pole is not at `p = 2/Ts`). Also a `MeasurementFilter` with an entry that is not finite; one whose own design failed gives its status. |
| `invalid_parameter` | `lead(plant, Ts, spec)` | A spec field or a limit is out of its domain, ωc is at or above the Nyquist frequency, a discrete coefficient overflows at `Ts`, a `TransferFunction` has `den[0] = 0`, or a `Handover` is given (its last section's pole is not at `p = 2/Ts`). Also an `InputDelay` that is negative, not finite, or longer than its `N * Ts`, or a `MeasurementFilter` with an entry that is not finite; one whose own design failed gives its status. |
| `non_finite_model` | `lead(plant, [Ts,] spec)` | An entry of the plant is not finite. |
| `singular` | `lead(plant, [Ts,] spec)` | The plant or the filter has a pole at $j\omega_c$, or no gain there. |
| `not_stabilizable` | `lead(plant, [Ts,] spec)` | Neither sign of the gain holds the loop as it runs. |
| `margins_not_met` | `lead(plant, [Ts,] spec)` | With a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a `Require` field out of its domain is `invalid_parameter`. |

## Algorithm

The zero and the pole sit symmetrically in log frequency about ω′, which Tustin at `Ts` maps onto ωc:

$$
\omega' = \frac{2}{T_s}\tan\frac{\omega_c T_s}{2},\qquad
   \alpha = \frac{1 - \sin\varphi_{\max}}{1 + \sin\varphi_{\max}},\qquad z = \omega'\sqrt{\alpha},\qquad
   p = \frac{\omega'}{\sqrt{\alpha}},\qquad K = \frac{1}{\sqrt{\alpha}} .
$$

So the lead that runs has its largest phase advance, and without a plant its gain of 1, at ωc.

## References

- "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), lead compensation

## See also

- `lag()` for the lag dual; `lead_lag()` for a lead and a lag in series
