# design::lead_lag

Designs a lead-lag compensator, which shapes a loop at one crossover: a lead for the phase margin and a lag for the gain below it.

Header <damp/controllers/lead_lag.hpp>, Category Single-loop control

## Overview

Its sections are first-order and in series, $C(s) = \prod K_i(s + z_i)/(s + p_i)$. A lead section ($z < p$) adds phase at the crossover, which raises the phase margin and improves the transient response. A lag section ($z > p$) adds gain at low frequency, which reduces the steady-state error, without disturbing the crossover. On a plant, `lead_lag(plant, kTs, LeadLagSpec{…})`, the gain makes the loop cross the unit circle at $\omega_c$, and the loop is certified as it runs, as `design::pid`'s `LoopShape` certifies it. Use `design::lead` or `design::lag` for a single section, or `design::lead_lag(LeadLagGains{…}, Ts)` for a section whose gain, zero, and pole you have. Deploy as `Law<kRes, T>` or construct a `LeadLagController` from the result. The scalar type follows `Ts`, so a braced spec needs no template argument.

## Example

```cpp
constexpr double kTs = 1e-3;
// A motor's angle from its voltage, 50/(s(s + 5)): the lead's phase at 20 rad/s, the lag's gain below it
constexpr auto kMotor = TransferFunction{.num = {50.0}, .den = {1.0, 5.0, 0.0}};
constexpr auto kLoop = design::lead_lag(
    kMotor, kTs, design::LeadLagSpec{.phase_boost = 45.0, .crossover = 20.0, .dc_gain_boost = 10.0},
    design::ActuatorLimits{.lower = -12.0, .upper = 12.0});

static constinit Law<kLoop, float> loop; // each tick: u = loop.step(r, y);
// Without the plant, the lead's gain at ωc is 1:
// design::lead_lag({.phase_boost = 45.0, .crossover = 20.0, .dc_gain_boost = 10.0}, kTs)
```

## Description

- `design::lead_lag(spec, Ts, opts...);`: Designs a lead and a lag in series at one crossover frequency, deployed at Ts.

```cpp
template<typename T = double, typename... Opts>
constexpr auto design::lead_lag(const LeadLagSpec<T>& spec, T Ts, const Opts&... opts);
```

This function puts a lead and a lag in series at one crossover:

$$
C(s) = K_{\text{lead}}\,\frac{s + z_{\text{lead}}}{s + p_{\text{lead}}} \cdot \frac{s + z_{\text{lag}}}{s + p_{\text{lag}}} .
$$

Section 0 is the lead and section 1 the lag. The lag is last because the runtime runs the last section's recursion on the clamped output, and the lag's slow pole is the one that would wind up behind a clamp.

- `design::lead_lag(plant, [Ts,] spec, opts...);`: Designs a lead and a lag in series at Ts on a continuous plant, its gain set so that the loop crosses at ωc.

```cpp
template<typename P, typename Spec, typename... Opts>
constexpr auto design::lead_lag(const P& plant,
                                auto Ts,
                                const Spec& spec = Spec{},
                                const Opts&... opts);

template<typename P, typename Spec, typename... Opts>
constexpr auto design::lead_lag(const P& plant, const Spec& spec = Spec{}, const Opts&... opts);
```

With Ts, the plant is continuous, a SISO `StateSpace` or `TransferFunction`. It is sampled at `Ts` by a zero-order hold, with the states of an `InputDelay` and a `MeasurementFilter`, and the design is the form without `Ts` on that model: the loop the firmware runs crosses the unit circle at $z = e^{j\omega_c T_s}$ and is certified, so `design::loop_margins` measures the crossover asked for at any `Ts`. The sections are placed at $\omega' = (2/T_s)\tan(\omega_c T_s/2)$, which Tustin maps onto ωc.

```cpp
constexpr double kTs = 1e-4;
constexpr auto kLoop = design::lead_lag(
    plant, kTs, design::LeadLagSpec{.phase_boost = 35.0, .crossover = 200.0, .dc_gain_boost = 10.0},
    design::InputDelay{kTs});
```

#### Without `Ts`

Designs a lead and a lag in series on a discrete plant, its gain set so that the loop crosses at ωc.

This form takes a discrete SISO `StateSpace`, whose `Ts` is the law's. The sections are placed at $\omega' = (2/T_s)\tan(\omega_c T_s/2)$, which Tustin maps onto ωc, so the sampled law is placed at ωc as the spec says. Its gain makes the sampled loop $C(z)P(z)$ cross the unit circle at $z = e^{j\omega_c T_s}$, with the sign of the plant's low-frequency gain, or the other where only that one holds the loop. The loop is certified as `design::pid`'s `LoopShape` certifies it: every pole that the plant's output shows inside the unit circle, and no mode it does not show growing.

```cpp
constexpr auto kLoop = design::lead_lag(
    discrete_plant, design::LeadLagSpec{.phase_boost = 35.0, .crossover = 200.0, .dc_gain_boost = 10.0});
```

- `design::lead_lag(gains, Ts, opts...);`: Builds one first-order section from the gain, zero, and pole you have, deployed at Ts.

```cpp
template<typename T = double, typename... Opts>
constexpr auto design::lead_lag(const LeadLagGains<T>& gains, T Ts, const Opts&... opts);
```

This overload builds one section $C(s) = K(s + z)/(s + p)$ as given: a lead when $z < p$, a lag when $z > p$, as `design::pid` takes `Parallel{…}` gains. It takes the same trailing options as the other forms.

```cpp
constexpr double kTs = 1e-3;
constexpr auto kSection = design::lead_lag(design::LeadLagGains{.K = 2.0, .z = 100.0, .p = 500.0}, kTs);
static constinit Law<kSection, float> section; // each tick: u = section.step(r, y);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `plant` | `P` | Without `Ts`: Discrete SISO plant, a `StateSpace` with its `Ts`, which is the law's. With `Ts`: Continuous SISO plant, a `StateSpace` or a `TransferFunction`. |
| `gains` | `LeadLagGains<T>` | Section gain K, zero z, and pole p, for C(s) = K(s + z)/(s + p). |
| `Ts` | `T` or the plant's scalar | Controller sample period [s], finite and positive. |
| `spec` | `LeadLagSpec` | `lead_lag(spec, Ts, opts...)`: Lead phase boost φ, crossover frequency ωc, lag DC gain boost, and margin factor. Without `Ts`: `LeadLagSpec`, its type named: the crossover ωc of the sampled loop, and the rest as without a plant. With `Ts`: `LeadLagSpec`, its type named: the crossover ωc of the loop, and the rest as without a plant. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::lead_lag

Clamps the output `step()` returns. The last section's recursion runs on that clamped output, so a lag's slow pole holds at the clamp instead of charging toward its DC gain. The sections before the last run on their own outputs.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::lead_lag

Limits the output's rate. The last section's recursion runs on that clamped output too.

Read more about ActuatorRateLimits →

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::lead_lag

Available only with `Ts`: delays are discretized together with the continuous plant.

On a continuous plant alone, the loop's delay θ in seconds, the design's alone: the law holds no delay states. The gain is fitted and the loop certified on the plant sampled with the delay. Give what comes on top of the hold, which the design counts itself: `InputDelay{kTs}` for a loop ticked in a PWM interrupt. A design without a plant, or on a discrete one, refuses it at compile time.

Read more about InputDelay →

- `MeasurementFilter`: Puts the filter that runs on the reading in the loop the design tunes and checks.

#### On design::lead_lag

On a plant alone, the filter on the reading, in the loop. The gain is fitted on the plant's response times the filter's at ωc, so the loop crosses there through the filter, and the loop is certified with the filter's states. The sections stay where the spec places them, so the phase the filter takes at ωc comes out of the margin: add it to a lead's `.phase_boost`. A design from its spec or its gains alone refuses it at compile time.

Read more about MeasurementFilter →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::lead_lag

The loop's input and output where it works. The output is `u_op` plus the sections' own, and the limits are absolute. A design from its spec or its gains, or on a `TransferFunction`, has no states, so it takes `{.x = {}, .u, .y}`; a `StateSpace` takes the plant's point, and a linearization as the plant carries its own.

Read more about OperatingPoint →

### More

- `Handover`: Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`.

#### On design::lead_lag

Only where the last section's pole is at `p = 2/Ts`, which Tustin maps to the origin of the z-plane, and which holds no memory of its output for `track()` to preload. After a `track(u, e)` the first output is then `u` clamped into the actuator limits, and the mismatch with the law's own decays by `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design refuses the option there.

Read more about Handover →

- `Require`: Refuses a design whose loop misses the margins given, with `DesignStatus::margins_not_met`.

#### On design::lead_lag

On a plant alone, on the loop the firmware runs, the plant sampled at the law's period with the `InputDelay`'s states and the `MeasurementFilter`'s. A design from its spec or its gains alone refuses it at compile time.

Read more about Require →

## Output arguments

Two-section design result (`LeadLagResult`), the lead and then the lag, with the initial limits and Ts.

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
| `invalid_sample_time` | `lead_lag(spec, Ts)` `lead_lag(gains, Ts)` | `Ts` is not finite and positive. |
| `invalid_sample_time` | `lead_lag(plant, spec)` | The plant is continuous (this form takes a discrete one), or `Ts` is not finite and positive. Also a `MeasurementFilter` at another period, or a continuous one. |
| `invalid_sample_time` | `lead_lag(plant, Ts, spec)` | The plant is discrete (this form takes a continuous one), or `Ts` is not finite and positive. Also a `MeasurementFilter` designed at another period. |
| `invalid_parameter` | `lead_lag(spec, Ts)` | A spec field or limit is out of domain, ωc is at or above the Nyquist frequency, a discrete coefficient overflows at `Ts`, or a `Handover` is given where the last section's pole is not at `p = 2/Ts` or with a `fade_time` that is not finite and positive. |
| `invalid_parameter` | `lead_lag(plant, spec)` | A spec field or a limit is out of its domain, ωc is at or above the Nyquist frequency, a discrete coefficient overflows at `Ts`, a `TransferFunction` has `den[0] = 0`, or a `Handover` is given (its last section's pole is not at `p = 2/Ts`). Also a `MeasurementFilter` with an entry that is not finite; one whose own design failed gives its status. |
| `invalid_parameter` | `lead_lag(plant, Ts, spec)` | A spec field or a limit is out of its domain, ωc is at or above the Nyquist frequency, a discrete coefficient overflows at `Ts`, a `TransferFunction` has `den[0] = 0`, or a `Handover` is given (its last section's pole is not at `p = 2/Ts`). Also an `InputDelay` that is negative, not finite, or longer than its `N * Ts`, or a `MeasurementFilter` with an entry that is not finite; one whose own design failed gives its status. |
| `invalid_parameter` | `lead_lag(gains, Ts)` | `K` is not finite or `z` or `p` is not finite and positive, a limit is not a box, a discrete coefficient overflows at `Ts`, or a `Handover` is given where `p` is not `2/Ts` or with a `fade_time` that is not finite and positive. |
| `non_finite_model` | `lead_lag(plant, [Ts,] spec)` | An entry of the plant is not finite. |
| `singular` | `lead_lag(plant, [Ts,] spec)` | The plant or the filter has a pole at $j\omega_c$, or no gain there. |
| `not_stabilizable` | `lead_lag(plant, [Ts,] spec)` | Neither sign of the gain holds the loop as it runs. |
| `margins_not_met` | `lead_lag(plant, [Ts,] spec)` | With a `Require`, the loop misses a margin it asks for (the result's `margins` say which); a `Require` field out of its domain is `invalid_parameter`. |

## Algorithm

The sections are placed at ω′, which Tustin at `Ts` maps onto ωc. The largest phase advance of the lead that runs is then at ωc, where its gain is 1. The lag's zero is the margin factor m below ω′, and its DC gain is the boost β:

$$
\omega' = \frac{2}{T_s}\tan\frac{\omega_c T_s}{2},\qquad
   \alpha = \frac{1 - \sin\varphi_{\max}}{1 + \sin\varphi_{\max}},\qquad
   z_{\text{lead}} = \omega'\sqrt{\alpha},\qquad p_{\text{lead}} = \frac{\omega'}{\sqrt{\alpha}},\qquad
   K_{\text{lead}} = \frac{1}{\sqrt{\alpha}},
$$

$$
z_{\text{lag}} = \frac{\omega'}{m},\qquad p_{\text{lag}} = \frac{z_{\text{lag}}}{\beta},\qquad
   K_{\text{lag}} = 1 .
$$

`LeadLagController` runs each section by Tustin at `Ts`, as `LeadLagResult::to_state_space()` does. On a plant the lead's gain is scaled by $1/|C(z_c)P(z_c)|$ at $z_c = e^{j\omega_c T_s}$, with $P(z)$ the plant held over `Ts`, an `InputDelay` and a `MeasurementFilter` in it, so the loop crosses at $\omega_c$.

## References

- "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), lead compensation
- "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), lag compensation
