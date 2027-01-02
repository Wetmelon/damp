# LeadLagController

Runs a lead-lag compensator, first-order sections in series, on the tracking error.

Header <damp/controllers/lead_lag.hpp>, Category Single-loop control

## Description

Each section is $K(s + z)/(s + p)$, discretized by Tustin at the design's sample period. `Law<kRes, float>` of a `constexpr` design is this type with its sections as constants of the type. Use `LeadLagController` for a design made at start-up.

```cpp
constexpr double kTs = 1e-3;
static constinit LeadLagController ll{design::lead({.phase_boost = 45.0, .crossover = 100.0}, kTs).as<float>()};
// each tick:
float u = ll.step(r - y);
```

#### Limits and anti-windup

The output's move is clamped into `actuator_rate_limits()` times Ts, then the output into `actuator_limits()`. The last section's recursion runs on the clamped output, so the slow pole of a lag does not charge toward its DC gain behind the clamp. The sections before the last run on their own outputs. Where a stage after the compensator clamps, `back_calculate(u_sat)` puts the recursion on the output that went out.

The move is from the law's share of the output applied last tick: its last output, `u_sat − u_ff` after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()` it is from 0.

#### Operating point

A design about a point (a linearization as the plant, or an `OperatingPoint` option) gives a compensator whose output is `u_op` plus its sections' own, so at rest at the point it is `u_op`. The output, the limits, `track`'s u, `back_calculate`'s arguments, and `last_command()` are absolute, and the last section runs on the deviation from `u_op`. The error e = r − y has no point: `y_op` cancels in it, so `step(e)` and `step(r, y)` are the same tick, and `y_op` is held for `operating_point()` alone.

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
| `step(e)``step(r, y)` | One tick on the error e = r − y. |
| `track(u, e)``track(u, r, y)` | In place of each `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the output that went out, where a stage after the compensator clamped it. |
| `gains()``set_gains(g)` | Each section's K, z, and p (`design::LeadLagGains`); changes them at run time. |
| `set_gains(res)` | Installs another design of as many sections at the same sample period, and keeps the limits and the memory. |
| `operating_point()``set_operating_point(op)` | The point the compensator works about, `u_op` and `y_op`, on a design about one; moves it at run time. |
| `actuator_limits()``actuator_rate_limits()` | The limits on the output and on its rate, as the design's options. |
| `set_limits(opts...)` | Changes the limits given, and keeps the others. |
| `last_command()``sample_time()` | The last output; the sample period. |
| `saturated()` | Whether the last command is at a limit, on u or on its rate. |
| `valid()``reset()` | Whether the compensator runs; clears the sections, the last output, and a handover's mismatch. |

- `step(e);`: Runs one tick on the input `e` and returns the output.

```cpp
constexpr T step(T e);
```

| Argument | Meaning |
| --- | --- |
| `e` | The compensator's input, usually the error r − y. |

Returns: The output, inside the limits; 0 on a compensator that is not `valid()`.

- `step(r, y);`: Runs one tick on the reference `r` and the measurement `y`, as `step(r - y)`, the form every SISO law has.

```cpp
constexpr T step(T r, T y);
```

- `track(u, e);`: Takes the place of `step(e)` while another source drives the plant, so that the next output starts from `u`.

```cpp
constexpr void track(T u, T e);
```

The sections before the last run on `e`. The last one's memory is preloaded so that a `step` at the same `e` returns `u` clamped into `actuator_limits()`. `u` is recorded as the output applied, so the first move is from it. A last section with its pole at `p = 2/Ts`, at the origin of the z-plane, has no memory of its output to preload: the next `step` returns the law's own output, or with a `design::Handover` `u` clamped into the actuator limits, the mismatch fading by `exp(−Ts/fade_time)` a tick.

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

- `set_gains(result);`: Installs another design with as many sections, in any scalar, from the next tick on: its sections, and its handover's fade where the law has one.

```cpp
template<typename U>
constexpr bool set_gains(const design::LeadLagResult<U, NS, Parts>& result);
```

The limits, each section's memory, and the last output stay. A law that is not `valid()`, such as one default-constructed, starts as one built from the design, with its limits and its sample period.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a failed design, one at another sample period, or gains `set_gains(g)` refuses.

- `operating_point();`: Returns the operating point the law works about: the loop's `u_op` and `y_op`, the design's or the last one `set_operating_point` took.

```cpp
constexpr design::OperatingPoint<0, 1, 1, T> operating_point() const;
```

Present on a law whose design is about a point. The plant's x there is not the law's: it reads none of it.

- `set_operating_point(op);`: Moves the law to another operating point, from the next tick on.

```cpp
template<size_t GX, size_t GU, size_t GY, typename U>
constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op);
```

`op` is the plant's point, as every runtime's `set_operating_point` takes it: the law takes its `.u`, 0 when left out, and its `.y`, and not its `.x`. Each section's memory and the limits stay where they are, so at rest the command moves by the difference of the points' u. Refused (false, nothing changed) for an entry that is not finite. Absent on a `constexpr` design's `Law<kRes, T>`, whose point is a constant of the type, and on a law whose design took no point.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `actuator_limits();`: Returns the limits on the command in force: the design's, or the last ones `set_limits` took. An end without a limit is ∓`max()`.

```cpp
constexpr design::ActuatorLimits<1, T> actuator_limits() const;
```

- `actuator_rate_limits();`: Returns the limits on the command's rate in force, per second: the design's, or the last ones `set_limits` took. An end without a limit is ∓`max()`.

```cpp
constexpr design::ActuatorRateLimits<1, T> actuator_rate_limits() const;
```

- `set_limits(opts...);`: Changes the limits given, from the next tick on, and keeps the others.

```cpp
template<typename... Opts>
    requires(kLimitsHeld && sizeof...(Opts) > 0)
constexpr bool set_limits(const Opts&... opts);
```

It takes the options that the design takes, `ActuatorLimits` and `ActuatorRateLimits`: one or both, in any order. An end left out is unbounded. To move one end, change it on what the getter returns: `auto lim = law.actuator_limits(); lim.upper = 0.8f;`. Refused as a whole (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one. A limit that the design of a `Law<kRes, T>::Tunable` left out does not compile, and `::Dense` takes it. A `Law<kRes, T>`, whose limits are constants of the type, has no `set_limits`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `opts` | The limits to change. |

- `last_command();`: Returns the output of the last `step()`, or the one the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `sample_time();`: Returns the sample period Ts [s].

```cpp
constexpr T sample_time() const;
```

- `saturated();`: Returns whether the last command is at an end of `actuator_limits()`, or was cut by `actuator_rate_limits()`. A `back_calculate` does not change it, and after a `track` it says so of the input tracked.

```cpp
constexpr bool saturated() const;
```

- `valid();`: Returns whether the law has a design it runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a design it refuses: `step()` then returns 0. `set_gains(g)` alone does not make it valid, since the sample period comes from a design; `set_gains(res)` does.

- `reset();`: Clears every section's memory, the last output, and a handover's mismatch, and keeps the gains and the limits. The next move is from 0, or from the point's u about an operating point.

```cpp
constexpr void reset();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `NS` | Sections in series (1: a lead or a lag; 2: `design::lead_lag`'s). |
| `Gains` | Where the sections live: in the object (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it. |
| `Parts` | What the law holds beyond its sections (`damp::Holds`; on its own members, a Law's design says): `Holds::point`, it works about an operating point; `Holds::handover`, the output after a `track` fades from the input tracked (`design::Handover`). |

## References

- "Computer-Controlled Systems" (Åström & Wittenmark, 1997): the controller's recursion driven by the saturated output
