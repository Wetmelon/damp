# LeadLagController

Runs a lead-lag compensator, first-order sections in series, on the tracking error.

Header <damp/controllers/lead_lag.hpp>, Category Classical SISO

## Description

Each section is $K(s + z)/(s + p)$, discretized by Tustin at the design's sample period. `Law<kRes, float>` of a `constexpr` design is this type with its sections as constants of the type. Use `LeadLagController` for a design made at start-up.

```cpp
constexpr double kTs = 1e-3;
static constinit LeadLagController ll{design::lead({.phase_max = 0.8, .wc = 100.0}, kTs).as<float>()};
// each tick:
float u = ll.step(r - y);
```

#### Limits and anti-windup

The output's move is clamped into `limits().actuator_rate` times Ts, then the output into `limits().actuator`. The last section's recursion runs on the clamped output, so the slow pole of a lag does not charge toward its DC gain behind the clamp. The sections before the last run on their own outputs. Where a stage after the compensator clamps, `back_calculate(u_sat)` puts the recursion on the output that went out.

The move is from the law's share of the output applied last tick: its last output, `u_sat − u_ff` after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()` it is from 0.

#### Handover

A `track` preloads the last section, so the next output is the input tracked. A last section with its pole at `p = 2/Ts`, at the origin of the z-plane, holds no memory to preload: with a `design::Handover{.fade_time}` among the design's options, the first `step` after a `track` is the input tracked, clamped into the actuator limits, and the mismatch with the law's own output decays by `exp(−Ts/fade_time)` each tick, a feedforward the last section's recursion does not take as its own. Without one the law holds nothing for it and adds no work to the tick.

#### Changing gains and limits

Read them, change them, and set them. They take effect at the next tick, and a retune keeps each section's memory:

```cpp
auto g = ll.gains();
g[0].z = 12.0f;
if (!ll.set_gains(g)) { } // refused: nothing changed
```

#### A design that failed

A failed design does not compile when it is constant-evaluated. The same goes for a sample period that is not positive, a section out of its domain, or a limit that is not a box. At run time it leaves `valid()` false, and `step()` returns 0 and holds its state.

## Designs

| Design | What it does |
| --- | --- |
| `lag` | Designs a lag compensator, which raises the loop's gain below the crossover to shrink the steady-state error, and leaves the crossover where it is. |
| `lead` | Designs a lead compensator, which adds phase at the crossover to raise the phase margin and speed up the response. |
| `lead_lag` | Designs a lead-lag compensator, which shapes a loop at one crossover: a lead for the phase margin and a lag for the gain below it. |

## Construction

- `LeadLagController();`: Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned.

```cpp
constexpr LeadLagController();
```

- `LeadLagController(LeadLagResult<U, NS, Parts> result);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr LeadLagController(const design::LeadLagResult<U, NS, Parts>& result);
```

- `LeadLagController(LeadLagResult<T, NS, Parts> result);`: Runs a design of `design::lead`, `design::lag`, `design::lead_lag`, or `design::lead_lag(gains, Ts)`.

```cpp
constexpr LeadLagController(const design::LeadLagResult<T, NS, Parts>& result);
```

A design can be assigned too: `LeadLagController<float> c = design::lead(spec, kTs).as<float>();`. One the law refuses does not compile when it is constant-evaluated, and at run time leaves `valid()` false.

- `LeadLagController(o);`: Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`.

```cpp
template<typename U, typename G>
constexpr LeadLagController(const LeadLagController<U, NS, G, Parts>& o);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(e), step(r, y)` | One tick on the error e = r − y. |
| `track(u, e), track(u, r, y)` | In place of each `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the output that went out, where a stage after the compensator clamped it. |
| `gains(), set_gains(g)` | Each section's K, z, and p (`design::LeadLagGains`); changes them at run time. |
| `limits(), set_limits(lim)` | The limits on the output and its move (`design::LeadLagLimits`); changes them at run time. |
| `last_command(), sample_time()` | The last output; the sample period. |
| `valid(), reset()` | Whether the compensator runs; clears the sections, the last output, and a handover's mismatch. |

### Declarations

- `step(e);`: Runs one tick on the input `e` and returns the output.

```cpp
constexpr T step(T e);
```

| Argument | Meaning |
| --- | --- |
| `e` | The compensator's input, usually the error r − y. |

Returns: The output, inside the limits; 0 on a compensator that is not `valid()`.

- `step(r, y);`: Runs one tick on the reference `r` and the measurement `y`, as `step(r - y)`, the form a `Cascade` takes.

```cpp
constexpr T step(T r, T y);
```

- `track(u, e);`: Takes the place of `step(e)` while another source drives the plant, so that the next output starts from `u`.

```cpp
constexpr void track(T u, T e);
```

The sections before the last run on `e`. The last one's memory is preloaded so that a `step` at the same `e` returns `u` clamped into `limits().actuator`. `u` is recorded as the output applied, so the first move is from it. A last section with its pole at `p = 2/Ts`, at the origin of the z-plane, has no memory of its output to preload: the next `step` returns the law's own output, or with a `design::Handover` `u` clamped into the actuator limits, the mismatch fading by `exp(−Ts/fade_time)` a tick.

| Argument | Meaning |
| --- | --- |
| `u` | The output applied. |
| `e` | The compensator's input. |

- `track(u, r, y);`: Takes the place of `step(r, y)` while another source drives the plant, as `track(u, r - y)`.

```cpp
constexpr void track(T u, T r, T y);
```

- `back_calculate(u_sat, u_ff);`: Records the output that went out, so that the last section does not wind up against a clamp after the compensator.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

Where `u_sat − u_ff`, the compensator's share of what was applied, is not its last output (beyond rounding), the last section's recursion continues from it, and so does the next move. Without a clamp nothing changes.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The output that went out. |
| `u_ff` | What was added to the output before the clamp. |

- `limits();`: Returns the limits in force: the design's, or the last ones `set_limits` took.

```cpp
constexpr design::LeadLagLimits<T> limits() const;
```

- `set_limits(lim);`: Changes the limits, from the next tick on.

```cpp
constexpr bool set_limits(const design::LeadLagLimits<T>& lim);
```

Refused (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one. A `Law<kRes, T>::Tunable` also refuses to bound what its design left unbounded, which `::Dense` takes. A `Law<kRes, T>`, whose limits are constants of the type, has no `set_limits`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `valid();`: Returns whether the law has a design it runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a design it refuses: `step()` then returns 0. `set_gains` alone does not make it valid, since the sample period comes from a design.

- `last_command();`: Returns the output of the last `step()`, or the one the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `reset();`: Clears every section's memory, the last output, and a handover's mismatch, and keeps the gains and the limits. The next move is from 0.

```cpp
constexpr void reset();
```

- `gains();`: Returns each section's K, z, and p in force: the design's, or the last ones `set_gains` took.

```cpp
constexpr damp::array<design::LeadLagGains<T>, NS> gains() const;
```

- `set_gains(g);`: Changes the sections, from the next tick on, and keeps each section's memory.

```cpp
constexpr bool set_gains(const damp::array<design::LeadLagGains<T>, NS>& g);
```

Refused (false, nothing changed) for a K that is not finite, a z or a p that is not finite and positive, or a coefficient that overflows at the sample period. A `Law<kRes, T>`, whose sections are constants of the type, has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `sample_time();`: Returns the sample period Ts [s].

```cpp
constexpr T sample_time() const;
```

## Returned types

### `LeadLagLimits`

Holds the limits of a lead-lag law: on its output and on the output's move.

Unbounded by default. The design sets the ones a law starts with from its options (`ActuatorLimits`, `ActuatorRateLimits`), and the law reads and changes them at run time with `LeadLagController::limits` and `LeadLagController::set_limits`.

| Field | Type | Meaning |
| --- | --- | --- |
| `actuator` | `Bounds<1, T>` | The output u [lower, upper]. |
| `actuator_rate` | `Bounds<1, T>` | The output's rate [lower, upper], in its units per second. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `NS` | Sections in series (1: a lead or a lag; 2: `design::lead_lag`'s). |
| `Gains` | Where the sections live: in the object (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it. |
| `Parts` | What the law holds beyond its sections (`damp::Holds`; on its own members, a Law's design says): `Holds::handover`, the output after a `track` fades from the input tracked (`design::Handover`). |

## References

- "Computer-Controlled Systems" (Åström & Wittenmark, 1997): the controller's recursion driven by the saturated output
