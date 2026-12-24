# PRController

Runs a proportional-resonant (PR) controller, which tracks a sine at its resonance without steady-state error.

Header <damp/controllers/pr.hpp>, Category Classical SISO

## Description

A proportional path runs beside one resonant section per resonance. `NH = 1` is the PR law at `ω₀`. A bank (`design::Harmonics`) runs one resonator per harmonic `h`, of gain `Ki/h` at `h·ω₀`. `Law<kRes, float>` of a `constexpr` design is this type with its gains as constants of the type. Use `PRController` for a design made at start-up. `set_gains` and `set_frequency`, to follow the grid, need gains held as members: a `PRController`, or the `Law`'s `::Tunable`.

```cpp
constexpr double kTs = 1e-4;
constexpr double kGrid = 2.0 * damp::numbers::pi_v<double> * 50.0; // 50 Hz [rad/s]
static constinit PRController pr{design::pr({.Kp = 1.0, .Ki = 200.0, .w0 = kGrid, .wc = 10.0}, kTs).as<float>()};
// each tick:
float u = pr.step(i_ref, i_meas);
```

#### Limits and anti-windup

The sum of the resonant terms is clamped into `limits().resonant` (`AntiWindup::limits`), then the command's move into `limits().actuator_rate` times Ts, then the command into `limits().actuator`.

Against the last two clamps, and one reported with `back_calculate`, the resonators give back what the tick added to their outputs, in the order listed, until the command meets the clamp (conditional integration). With a tracking time they unwind instead, by `min(Ts/tracking_time, 1)` of what the clamp cut off (back-calculation).

The move is from the law's share of the input applied last tick: its last command, `u_sat − u_ff` after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()` it is from 0.

#### Handover

With a `design::Handover{.fade_time}` among the design's options, the first `step` after a `track` is the input tracked, clamped into the actuator limits, and the mismatch with the law's own command decays by `exp(−Ts/fade_time)` each tick. The resonators take it as a feedforward, not as a clamp. Without one the law holds nothing for it and adds no work to the tick.

#### Changing gains, frequency, and limits

They take effect at the next tick. A retune keeps each resonator's output and its increment, so the command does not jump. Each setter returns false and changes nothing for a value out of its domain:

```cpp
if (!pr.set_frequency(w_grid)) { } // a PLL's estimate: refused at or above Nyquist
auto lim = pr.limits();
lim.actuator = {.lower = -v_bus, .upper = v_bus};
if (!pr.set_limits(lim)) { }
```

#### A design that failed

A failed design does not compile when it is constant-evaluated. The same goes for a sample period that is not positive, a gain out of its domain, a limit that is not a box, or resonant limits that do not hold 0. At run time it leaves `valid()` false, and `step()` returns 0.

## Designs

| Design | What it does |
| --- | --- |
| `pr` | Designs a proportional-resonant (PR) controller, the AC counterpart of a PI. |

## Construction

- `PRController();`: Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned.

```cpp
constexpr PRController();
```

- `PRController(PRResult<U, NH, Parts> result);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr PRController(const design::PRResult<U, NH, Parts>& result);
```

- `PRController(PRResult<T, NH, Parts> result);`: Runs a design of `design::pr`, with its gains, its harmonics, its limits, and its sample period.

```cpp
constexpr PRController(const design::PRResult<T, NH, Parts>& result);
```

A design can be assigned too: `PRController<float> pr = design::pr(spec, kTs).as<float>();`. One the law refuses does not compile when it is constant-evaluated, and at run time leaves `valid()` false.

- `PRController(o);`: Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`.

```cpp
template<typename U, typename G>
constexpr PRController(const PRController<U, NH, G, Parts>& o);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(e), step(r, y)` | One tick on the error e = r − y. |
| `track(u, e), track(u, r, y)` | In place of each `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the law clamped the command. |
| `gains(), set_gains(g)` | The gains in force (`design::PRGains`); changes them at run time. |
| `set_frequency(w0)` | Changes the resonant frequency alone. |
| `limits(), set_limits(lim)` | The limits on the command, its move, and the resonant terms (`design::PRLimits`); changes them at run time. |
| `resonant(), harmonics()` | The sum of the resonant terms in the last command; the order of each resonator. |
| `last_command(), sample_time()` | The last command; the sample period. |
| `valid(), reset()` | Whether the law runs; clears the resonators, the last command, and a handover's mismatch. |

### Declarations

- `step(e);`: Runs one tick on the error `e` and returns the command.

```cpp
constexpr T step(T e);
```

| Argument | Meaning |
| --- | --- |
| `e` | The error, r − y. |

Returns: The command, `Kp·e` plus the resonant terms, inside the limits; 0 on a law that is not `valid()`.

- `step(r, y);`: Runs one tick on the reference `r` and the measurement `y`, as `step(r - y)`.

```cpp
constexpr T step(T r, T y);
```

- `track(u, e);`: Takes the place of `step(e)` while another source drives the plant, so that the resonators continue from `u`.

```cpp
constexpr void track(T u, T e);
```

The resonators run on `e`. Then the first one's output is shifted so that this tick's command, `Kp·e` plus the resonant terms, is `u` clamped into the actuator limits. The resonant limits clamp that memory last, and leave the command short of `u` by what they took. `u` is recorded as the command applied, so the first move is from it. With `Ki = 0` the law is a P and has nothing to preload.

This is not a preload of the next command, as a PID's is: a resonator cannot hold a constant, since it has zeros at `z = ±1`. The next `step` continues from the memory. For a `u` at the resonance it returns that sine's next sample. For a constant `u` the first `step` falls short of it by $\kappa\,(u - K_p e)$ with $\kappa \approx (\omega_0 T_s)^2$, then the resonance rings down at $\omega_c$. With a `design::Handover` the first `step` is `u` clamped into the actuator limits instead, and the mismatch fades by `exp(−Ts/fade_time)` a tick.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `e` | The error, r − y. |

- `track(u, r, y);`: Takes the place of `step(r, y)` while another source drives the plant, as `track(u, r - y)`.

```cpp
constexpr void track(T u, T r, T y);
```

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, so that the resonators do not wind up against a clamp after the law.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

Call it in the same tick as `step()`, after the stage that clamps. The clamp cut off `u_sat − (u + u_ff)`, with u the command `step()` returned. Each resonator gives back what the last tick added to its output, as far as that excess goes. With a tracking time, `min(Ts/tracking_time, 1)` of the excess is added to the resonators' outputs instead, which pulls the next command back toward the one the clamp lets through. The next move is from `u_sat − u_ff`.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the law's command before the clamp (default 0). |

- `limits();`: Returns the limits in force: the design's, or the last ones `set_limits` took.

```cpp
constexpr design::PRLimits<T> limits() const;
```

- `set_limits(lim);`: Changes the limits, from the next tick on.

```cpp
constexpr bool set_limits(const design::PRLimits<T>& lim);
```

The sum of the resonant terms is clamped into its new limits at once. Refused (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one, or resonant limits that do not hold 0. A `Law<kRes, T>::Tunable` also refuses to bound what its design left unbounded, which `::Dense` takes. A `Law<kRes, T>`, whose limits are constants of the type, has no `set_limits`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `valid();`: Returns whether the law has a design it runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a design it refuses: `step()` then returns 0. `set_gains` alone does not make it valid, since the sample period and the resonators come from a design.

- `last_command();`: Returns the command of the last `step()`, or the input the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `reset();`: Clears the resonators, the last command, and a handover's mismatch, and keeps the gains and the limits. The next move is from 0.

```cpp
constexpr void reset();
```

- `resonant();`: Returns the sum of the resonant terms in the last command, in u's units.

```cpp
constexpr T resonant() const;
```

- `gains();`: Returns the gains in force: the design's, or the last ones `set_gains` or `set_frequency` took.

```cpp
constexpr design::PRGains<T> gains() const;
```

- `set_gains(g);`: Changes the gains, from the next tick on.

```cpp
constexpr bool set_gains(const design::PRGains<T>& g);
```

Each resonator keeps its output and its increment, so the command does not jump. Refused (false, nothing changed) for a `Kp` or a `Ki` that is not finite, a `wc` or a `tracking_time` that is below 0 or not finite, a `w0` that is not finite and positive or that puts a resonance at or above Nyquist, or a coefficient that overflows. A `Law<kRes, T>::Tunable` also refuses a tracking time on a design without one. A `Law<kRes, T>`, whose gains are constants of the type, has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `set_frequency(w0);`: Moves the resonance to `w0`, for a grid frequency that drifts.

```cpp
constexpr bool set_frequency(T w0);
```

In a bank every harmonic moves with it. It is `set_gains` with `w0` alone changed. Refused (false, nothing changed) for a `w0` that is not finite and positive, or one that puts a resonance at or above Nyquist: the bank is retuned whole or not at all.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `w0` | The new resonant frequency [rad/s], a bank's fundamental. |

Returns: Whether the bank was retuned.

- `harmonics();`: Returns the order h of each resonator, of gain `Ki/h` at `h·ω₀`.

```cpp
constexpr const damp::array<size_t, NH>& harmonics() const;
```

- `sample_time();`: Returns the sample period Ts [s].

```cpp
constexpr T sample_time() const;
```

## Returned types

### `PRLimits`

Holds the limits of a PR law: on its command, on the command's move, and on its resonant terms.

Unbounded by default. `design::pr` sets the ones a law starts with from its options (`ActuatorLimits`, `ActuatorRateLimits`, `AntiWindup::limits`), and the law reads and changes them at run time with `PRController::limits` and `PRController::set_limits`.

`resonant` bounds the resonant terms' sum, `PRController::resonant`, which enters u with unit gain, so it is in u's units, as `PIDLimits::integral` bounds a PID's I term. A resonant term oscillates about 0 and has no constant part, so the box holds 0. A bound the oscillation reaches clips it, as a clamp on the command does: it is a guard against the resonators winding up (an open loop, a fault), set beyond the amplitude the law needs in steady state.

| Field | Type | Meaning |
| --- | --- | --- |
| `actuator` | `Bounds<1, T>` | The command u [lower, upper]. |
| `actuator_rate` | `Bounds<1, T>` | The command's rate [lower, upper], in u's units per second. |
| `resonant` | `Bounds<1, T>` | The resonant terms' sum, in u's units [lower ≤ 0 ≤ upper]. |

### `PRGains`

Holds a proportional-resonant law's gains, frequency, and tracking time, which `PRController` retunes at run time.

`design::pr` fills it from its `PRSpec` and the tracking time of an `AntiWindup` among its options (0 without one), as `design::pid` fills `PIDGains` from Parallel or Standard and its options. With `design::Harmonics` the gains are the fundamental's: each harmonic h gets Kᵢ/h at h·ω₀ (`harmonic`), and Kp is applied once.

| Field | Type | Meaning |
| --- | --- | --- |
| `Kp` | `T` | Proportional gain (finite). |
| `Ki` | `T` | Resonant (integral) gain (finite): the resonant term's gain at ω₀. |
| `w0` | `T` | [rad/s] Resonant frequency, the fundamental's in a bank, e.g. 2π·50 for a 50 Hz grid (> 0). |
| `wc` | `T` | [rad/s] Resonant-term bandwidth (≥ 0); 0 = ideal PR, 5–15 rad/s typical non-ideal. |
| `tracking_time` | `T` | [s] Back-calculation tracking time T_t (≥ 0; `AntiWindup::tracking_time`): ΔR = min(Ts/T_t, 1)(`u_sat` − (u + `u_ff`)); 0: the resonant terms hold against a clamp. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `NH` | Resonators (1: the PR law at ω₀). |
| `Gains` | Where the gains live: in the object (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it. |
| `Parts` | What the law holds beyond its gains (`damp::Holds`; on its own members, a Law's design says): `Holds::handover`, the command after a `track` fades from the input tracked (`design::Handover`). |

## Algorithm

Each resonator is

$$
R(s) = \frac{2 K_i \omega_c s}{s^2 + 2\omega_c s + \omega_0^2}\;\;(\omega_c > 0),\qquad
   R(s) = \frac{K_i s}{s^2 + \omega_0^2}\;\;(\omega_c = 0),
$$

discretized by Tustin, $s = (2/T_s)(z-1)/(z+1)$, at its pre-warped frequency. The peak of the discrete resonator then lies exactly on the resonance, which keeps the steady-state error at 0 there. Without the pre-warping it would lie off it, most of all for a high harmonic or a slow sample rate.
