# ExtremumSeekingController

Runs an extremum-seeking controller, which moves an input toward the maximum or the minimum of a measured objective without a model.

Header <damp/controllers/esc.hpp>, Category Nonlinear

## Description

Each tick takes the objective measured at the last input, and returns the next input: the operating point û plus a small sinusoidal dither.

```cpp
constexpr double kTs = 1e-4;
static constinit ExtremumSeekingController seek{design::esc({.dither_amplitude = 0.05, .dither_omega = 251.0, .gain = 60.0}, kTs).as<float>()};
float u = seek.input(); // the first input, û₀ at the dither's phase 0
// each tick:
u = seek.step(measure_objective(u));
// the extremum's input, without the dither:
const float u_opt = seek.operating_point();
```

#### A bad measurement

`step(J, false)` ignores a measurement you flag as bad. û and the filters hold, and the dither keeps running.

#### Changing gains and limits

Read the gains, change them, and set them. They take effect at the next tick:

```cpp
auto g = seek.gains();
g.dither_amplitude = 0.01f; // a smaller ripple once converged
if (!seek.set_gains(g)) {
    // refused, and nothing changed: a field out of its range, or a dither under 8 samples a period
}
```

#### Handing over

While another source drives the plant (an operator, another law), call `track(u)` in place of `step(J)`. It takes no objective and no reference: û follows u inside the limits, and the gradient's filters restart, so no stale gradient moves û afterward. The dither holds its phase. The next `step` returns u plus the dither, and seeks from there.

#### A design that failed

A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` holds û.

## Designs

| Design | What it does |
| --- | --- |
| `esc` | Designs an extremum-seeking controller, which drives an input û toward the extremum of an unknown input-to-objective map J(u). |
| `esc_mppt` | Designs a maximum-power-point tracker (MPPT): `design::esc` with two defaults of its own. |

## Construction

- `ExtremumSeekingController();`: Constructs a law with no design: `valid()` is false and `step()` holds û at 0, until a design is assigned.

```cpp
constexpr ExtremumSeekingController();
```

- `ExtremumSeekingController(ESCResult<U> result);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr ExtremumSeekingController(const design::ESCResult<U>& result);
```

- `ExtremumSeekingController(ESCResult<T> result);`: Runs a design of `design::esc` or `design::esc_mppt`.

```cpp
constexpr ExtremumSeekingController(const design::ESCResult<T>& result);
```

A failed design, or a limit that is not a box, does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` holds û.

- `ExtremumSeekingController(o);`: Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`.

```cpp
template<typename U, typename G>
constexpr ExtremumSeekingController(const ExtremumSeekingController<U, G>& o);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(objective, measurement_valid)` | One tick: takes the objective measured at the last input, returns the next input. |
| `track(u)` | In place of `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Moves û by what a stage after the law cut off the input. |
| `gains(), set_gains(g)` | The dither, the adaptation gain, and the filter corners (`design::ESCGains`); changes them at run time. |
| `limits(), set_limits(lim)` | The limits on the input applied and on û (`design::ESCLimits`); changes them at run time. |
| `input(), operating_point(), gradient()` | The input to apply; û; the gradient estimate. |
| `last_command(), sample_time()` | The last input; the sample period. |
| `valid(), reset()` | Whether the law runs; returns to û₀ with the filters cleared. |

### Declarations

- `step(objective, measurement_valid);`: Runs one tick on the measured objective and returns the next input to apply.

```cpp
constexpr T step(T objective, bool measurement_valid = true);
```

| Argument | Meaning |
| --- | --- |
| `objective` | The objective J, measured at the input applied last. |
| `measurement_valid` | False to ignore `objective`: û and the filters hold, and only the dither moves. |

Returns: The next input, inside the limits; û on a law that is not `valid()`.

- `input();`: Returns the input to apply, û plus the dither at its present phase.

```cpp
constexpr T input() const;
```

It is clamped into `limits().actuator`. Near a bound the clamp cuts one side of the dither, which puts a small bias on the gradient. Limits on û inside the actuator's by the dither's amplitude (`limits().operating_point`) keep the dither whole.

- `track(u);`: Takes the place of `step(J)` while another source drives the plant at `u`.

```cpp
constexpr void track(T u);
```

û becomes `u`, inside the limits, and the gradient's filters restart: the high-pass starts from the next objective, and the low-pass from 0. The dither holds its phase. `u` is recorded as the last command.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, so that û does not integrate on behind a clamp after the law.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

û moves by what the clamp cut off, `u_sat − (u + u_ff)` with u the last command, then into the limits. An input applied as commanded changes nothing.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the input before the clamp. |

- `limits();`: Returns the limits in force: the design's, or the last ones `set_limits` took.

```cpp
constexpr design::ESCLimits<T> limits() const;
```

- `set_limits(lim);`: Changes the limits, from the next tick on.

```cpp
constexpr bool set_limits(const design::ESCLimits<T>& lim);
```

û moves inside them at once. Refused (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one. A `Law<kRes, T>::Tunable` also refuses to bound what its design left unbounded, which `::Dense` takes. A `Law<kRes, T>`, whose limits are constants of the type, has no `set_limits`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `last_command();`: Returns the input of the last `step()`, or the one the last `track()` recorded. Before the first `step` it is `input()`.

```cpp
constexpr T last_command() const;
```

- `operating_point();`: Returns the operating point û, the estimate of the extremum's input, without the dither.

```cpp
constexpr T operating_point() const;
```

- `gradient();`: Returns the gradient estimate the last `step` integrated, after the low-pass.

```cpp
constexpr T gradient() const;
```

- `valid();`: Returns whether the law has a design it runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a design it refuses: `step()` then holds û. `set_gains` alone does not make it valid, since the sample period comes from a design.

- `reset();`: Returns û to û₀, inside the limits in force, and clears the dither's phase and the filters.

```cpp
constexpr void reset();
```

- `gains();`: Returns the gains in force: the design's, or the last ones `set_gains` took.

```cpp
constexpr design::ESCGains<T> gains() const;
```

The high-pass corner is the one in use: a 0 in the spec reads as `dither_omega / 5`.

- `set_gains(g);`: Changes the gains, from the next tick on.

```cpp
constexpr bool set_gains(const design::ESCGains<T>& g);
```

û, the dither's phase, and the filters' memory stay, so û does not jump. The input does: the dither takes its new amplitude at once, a step of at most the change in amplitude. The low-pass settles from the gradient it had at the old amplitude to the new one. A high-pass corner of 0 selects `dither_omega / 5`, as in `design::esc`. The direction, the demodulation phase, and û₀ stay the design's.

Refused (false, nothing changed) for:

- a dither amplitude, a dither frequency, or a gain that is not finite and positive;

- a filter corner that is below 0 or not finite;

- a dither with fewer than 8 samples per period;

- a coefficient that overflows;

- on a `Law<kRes, T>::Tunable`, a low-pass corner other than 0 on a design without a low-pass, which `::Dense` takes.

A `Law<kRes, T>`, whose gains are constants of the type, has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `sample_time();`: Returns the sample period Ts [s].

```cpp
constexpr T sample_time() const;
```

## Returned types

### `ESCLimits`

Holds the limits of an extremum-seeking law: on the input it applies, û plus the dither, and on its operating point û.

Unbounded by default. `design::esc` sets `actuator` from an `ActuatorLimits` among its options and `operating_point` from an `OperatingPointLimits`. The law reads and changes both at run time with `ExtremumSeekingController::limits()` and `set_limits()`.

û stays inside both boxes. With `actuator` alone it stays inside the actuator limits, as the applied input does. `operating_point` narrows it further, for example by the dither's amplitude on each side, so that the dither is never clipped. Where the two boxes do not overlap, the actuator limits win.

| Field | Type | Meaning |
| --- | --- | --- |
| `actuator` | `Bounds<1, T>` | Bounds on the applied input û + a·sin(ωt) [lower, upper]. |
| `operating_point` | `Bounds<1, T>` | Bounds on the operating point û, which stays inside the actuator limits as well. |

### `ESCGains`

Holds an extremum-seeking law's dither, adaptation gain, and filter corners, which `ExtremumSeekingController` retunes at run time.

The high-pass corner is the one in force: `design::esc` resolves a spec's 0 to `dither_omega`/5, and `set_gains` does the same.

| Field | Type | Meaning |
| --- | --- | --- |
| `dither_amplitude` | `T` | a, the dither's amplitude in input units (> 0). |
| `dither_omega` | `T` | [rad/s] ω, the dither's frequency (> 0, at least 8 samples per period: ω·Ts ≤ π/4). |
| `gain` | `T` | k, the adaptation (integrator) gain (> 0). |
| `hp_omega` | `T` | [rad/s] The high-pass corner, normally below the dither (≥ 0; 0 = `dither_omega`/5). |
| `lp_omega` | `T` | [rad/s] The gradient low-pass corner (≥ 0; 0 = no low-pass). |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `Gains` | Where the gains live: in the object (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it. |
