# design::lag

Designs a lag compensator, which raises the loop's gain below the crossover to shrink the steady-state error, and leaves the crossover where it is. It is one first-order section $C(s) = K(s + z)/(s + p)$ with $z > p$, whose zero sits a margin factor below $\omega_c$. Use it where a loop has the margin it needs but too little gain at low frequency, and an integral's unbounded gain is not wanted. On a plant, `lag(plant, kTs, LagSpec{…})`, the gain makes the loop cross the unit circle at $\omega_c$, and the loop is certified as it runs. Without one, this form's gain at high frequency is 1. Deploy as `Law<kRes, T>` or construct a `LeadLagController` from the result. It accepts the same trailing options as `design::lead_lag`.

Header <damp/controllers/lead_lag.hpp>, Category Classical SISO

## Example

```cpp
constexpr double kTs = 1e-3;
// A first-order plant, 2/(0.5s + 1): ten times its DC gain, crossing at 20 rad/s
constexpr auto kPlant = TransferFunction{.num = {2.0}, .den = {0.5, 1.0}};
constexpr auto kLag = design::lag(kPlant, kTs, design::LagSpec{.wc = 20.0, .dc_gain_boost = 10.0},
                                  design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
static constinit Law<kLag, float> lag; // each tick: u = lag.step(r, y);
```

## Description

- `design::lag(spec, Ts, opts...);`: Designs a lag compensator that raises the DC gain below a crossover, deployed at Ts.

```cpp
template<typename T = double, typename... Opts>
constexpr auto design::lag(const LagSpec<T>& spec, T Ts, const Opts&... opts);
```

- `design::lag(plant, [Ts,] spec, opts...);`: Designs a lag at Ts on a continuous plant, its gain set so that the loop crosses at ωc.

```cpp
template<typename P, typename Spec, typename... Opts>
constexpr auto design::lag(const P& plant, auto Ts, const Spec& spec = Spec{}, const Opts&... opts);

template<typename P, typename Spec, typename... Opts>
constexpr auto design::lag(const P& plant, const Spec& spec = Spec{}, const Opts&... opts);
```

With Ts, the plant is continuous, a SISO `StateSpace` or `TransferFunction`. The sections are placed at ωc as without a plant, and their gain makes $C(j\omega_c)P(j\omega_c)$ cross the unit circle, behind an `InputDelay`'s exact phase $e^{-j\omega_c\theta}$ where one is given. The loop the firmware runs is certified: the plant sampled at `Ts` with the delay's states, closed with the law's tick, so a crossover near the Nyquist frequency, where the hold and the delay take the margin, is refused.

```cpp
constexpr double kTs = 1e-4;
constexpr auto kLoop = design::lag(plant, kTs, design::LagSpec{.wc = 200.0, .dc_gain_boost = 10.0}, design::InputDelay<2>{1.5 * kTs});
```

#### Without `Ts`

Designs a lag on a discrete plant, its gain set so that the loop crosses at ωc.

This form takes a discrete SISO `StateSpace`, whose `Ts` is the law's. The sections are placed at $\omega' = (2/T_s)\tan(\omega_c T_s/2)$, which Tustin maps onto ωc, so the sampled law is placed at ωc as the spec says. Its gain makes the sampled loop $C(z)P(z)$ cross the unit circle at $z = e^{j\omega_c T_s}$, with the sign of the plant's low-frequency gain, or the other where only that one holds the loop. The loop is certified as `design::pid`'s `LoopShape` certifies it: every pole that the plant's output shows inside the unit circle, and no mode it does not show growing.

```cpp
constexpr auto kLoop = design::lag(discrete_plant, design::LagSpec{.wc = 200.0, .dc_gain_boost = 10.0});
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `plant` | `P` | Without `Ts`: Discrete SISO plant, a `StateSpace` with its `Ts`, which is the law's. With `Ts`: Continuous SISO plant, a `StateSpace` or a `TransferFunction`. |
| `Ts` | `LagSpec` | Controller sample period [s], finite and positive. |
| `spec` | `LagSpec<T>` or `Spec` | `lag(spec, Ts, opts...)`: Desired crossover frequency ωc, DC gain boost, and margin factor. Without `Ts`: `LagSpec`, its type named: the crossover ωc of the sampled loop, and the rest as without a plant. With `Ts`: `LagSpec`, its type named: the crossover ωc of the loop, and the rest as without a plant. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::lag

Clamps the output `step()` returns, and the section's recursion runs on that clamped output, so it holds at the clamp.

Read more about ActuatorLimits →

- `ActuatorRateLimits`: Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

#### On design::lag

Limits the output's rate, and the recursion runs on that clamped output too.

Read more about ActuatorRateLimits →

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::lag

Available only with `Ts`: delays are discretized together with the continuous plant.

On a continuous plant alone, the loop's delay θ in seconds, the design's alone: the law holds no delay states. The gain is fitted on $P(j\omega_c)e^{-j\omega_c\theta}$ and the loop certified on the plant sampled with the delay. A design without a plant, or on a discrete one, refuses it at compile time.

Read more about InputDelay →

### More

- `Handover`: Makes the return from `track()` bumpless: the command starts at the tracked input and fades to the law's own with time constant `fade_time`.

#### On design::lag

Only where the last section's pole is at `p = 2/Ts`, which Tustin maps to the origin of the z-plane, and which holds no memory of its output for `track()` to preload. After a `track(u, e)` the first output is then `u` clamped into the actuator limits, and the mismatch with the law's own decays by `exp(−Ts/fade_time)` each tick. Any other last section is preloaded exactly, so the design refuses the option there.

Read more about Handover →

## Output arguments

Single-section design result (`LeadLagResult`).

- `LeadLagResult`: Holds a lead-lag design deployed at a sample period: its sections in series, the limits the law starts with, and Ts.

C(s) = Π K_i(s + z_i)/(s + p_i), section 0 first. `LeadLagController` runs each section by Tustin at T_s, the map of a product being the product of the maps.

A design with a `design::Handover` (`Holds::handover`) holds its fade time; without one the result holds nothing for it.

| Member | Meaning |
| --- | --- |
| `gains` | Parameters (K, z, p) for each section in series, starting from the input. |
| `limits` | Initial limits on the output and output rate. |
| `Ts` | Fixed-rate tick sample period [s]. |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `fade_time` | [s] `Handover::fade_time`, on a design that took a Handover. |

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

- `to_continuous_state_space();`: The continuous law C(s) as a state-space model from e = r − y to u: the series, section 0 first, one state per section. A failed design is the zero system.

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

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `lag(spec, Ts, opts...)`: `Ts` is not finite and positive. Without `Ts`: The plant is continuous (this form takes a discrete one), or `Ts` is not finite and positive. With `Ts`: The plant is discrete (this form takes a continuous one), or `Ts` is not finite and positive. |
| `invalid_parameter` | `lag(spec, Ts, opts...)`: A spec field or limit is out of domain, a discrete coefficient overflows at `Ts`, or a `Handover` is given where the last section's pole is not at `p = 2/Ts` or with a `fade_time` that is not finite and positive. Without `Ts`: A spec field or a limit is out of its domain, ωc is at or above the Nyquist frequency, a discrete coefficient overflows at `Ts`, a `TransferFunction` has `den[0] = 0`, or a `Handover` is given (its last section's pole is not at `p = 2/Ts`). With `Ts`: A spec field or a limit is out of its domain, a discrete coefficient overflows at `Ts`, a `TransferFunction` has `den[0] = 0`, or a `Handover` is given (its last section's pole is not at `p = 2/Ts`). Also an `InputDelay` that is negative, not finite, or longer than its `N * Ts`. |
| `non_finite_model` | An entry of the plant is not finite. |
| `singular` | The plant has a pole at $j\omega_c$, or no gain there. |
| `not_stabilizable` | Neither sign of the gain holds the loop as it runs. |

## Algorithm

For the margin factor m and the DC gain boost β:

$$
z = \frac{\omega_c}{m},\qquad p = \frac{z}{\beta},\qquad K = 1 .
$$

## References

- "Feedback Control of Dynamic Systems" (Franklin, Powell & Emami-Naeini, 2019), lag compensation

## See also

- `lead()` for phase boost at crossover
