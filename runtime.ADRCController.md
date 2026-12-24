# ADRCController

Runs an active disturbance rejection controller (ADRC), which estimates the total disturbance on a first- or second-order plant and cancels it.

Header <damp/controllers/adrc.hpp>, Category Classical SISO

## Description

An extended-state observer (`ESO`) estimates the output, its rate (`NX = 2`), and the total disturbance f̂: the load, the model error, and the plant's own dynamics together. A proportional law (`NX = 1`) or a PD law (`NX = 2`) acts on that estimate and cancels f̂, so a constant load leaves no offset and the law needs no integrator. The two gains to tune are the bandwidths `wc` of the law and `wo` of the observer. `Law<kRes, float>` of a `constexpr` design is this type with its gains and the ESO's matrices as constants of the type. Use `ADRCController` for a design made at start-up.

```cpp
constexpr double kTs = 1e-3;
static constinit ADRCController adrc{design::adrc<2>({.wc = 20.0, .wo = 100.0, .b0 = 5.0}, kTs).as<float>()};
// each tick:
float u = adrc.step(r, y);
```

#### Limits

The command's move is clamped into `limits().actuator_rate` times Ts, then the command into `limits().actuator`. The ESO takes the clamped command as the input applied, so f̂ does not absorb what the limits cut off. Where a stage after the law clamps, call `back_calculate(u_sat)`, so that the next tick of the ESO takes the input the plant received.

The move is from the law's share of the input applied last tick: its last command, `u_sat − u_ff` after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()` it is from 0.

#### Handing over

While another source drives the plant (an operator, another law), call `track(u, r, y)` in place of `step(r, y)`. The ESO ticks with the input applied, so its estimate follows the plant. Nothing is preloaded: the first `step` after it returns the law's own command on that current estimate. It is u where the plant rests at r under u.

#### A design that failed

A failed design does not compile when it is constant-evaluated. The same goes for a sample period that is not positive, a gain out of its domain, or a limit that is not a box. At run time it leaves `valid()` false, and `step()` returns 0.

## Designs

| Design | What it does |
| --- | --- |
| `adrc` | Designs a linear active disturbance rejection controller (ADRC), which estimates everything that acts on a first- or second-order plant besides its own input, and cancels it. |

## Construction

- `ADRCController();`: Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned.

```cpp
constexpr ADRCController();
```

- `ADRCController(ADRCResult<NX, U> result);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr ADRCController(const design::ADRCResult<NX, U>& result);
```

- `ADRCController(ADRCResult<NX, T> result);`: Runs a design of `design::adrc`, with the gains, the limits, and the sample period.

```cpp
constexpr ADRCController(const design::ADRCResult<NX, T>& result);
```

A failed design, a sample period that is not finite and positive or a limit that is not a box does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.

- `ADRCController(other);`: Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`.

```cpp
template<typename U, typename G>
constexpr ADRCController(const ADRCController<NX, U, G>& other);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(r, y)` | One tick: the ESO, then the law on its estimate. |
| `track(u, r, y)` | In place of `step` while another source drives the plant: the ESO runs on the input applied. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, which the next tick of the ESO takes. |
| `gains(), set_gains(g)` | `wc`, `wo`, and `b0` in force (`design::ADRCGains`); changes them at run time. |
| `limits(), set_limits(lim)` | The limits on the command and its move (`design::ADRCLimits`); changes them at run time. |
| `observer(), applied()` | The ESO's estimate; the input its next tick takes as applied. |
| `last_command(), sample_time()` | The last command; the sample period. |
| `valid(), reset(), reset(z0)` | Whether the law runs; clears the estimate and the last command; starts the estimate from z0. |

### Declarations

- `step(r, y);`: Runs one tick, the ESO and then the law on its estimate, and returns the command.

```cpp
constexpr T step(T r, T y);
```

The ESO predicts with the input applied over the last period, then corrects with `y`. A law that is not `valid()` returns 0 and holds the estimate.

| Argument | Meaning |
| --- | --- |
| `r` | Reference. |
| `y` | Measurement. |

Returns: The command u, inside the limits.

- `track(u, r, y);`: Takes the place of `step(r, y)` while another source drives the plant, and keeps the estimate current.

```cpp
constexpr void track(T u, T r, T y);
```

The ESO ticks on `y` with the input applied over the last period, then takes `u` as the one applied over the next. The first `step` after it returns the law's own command on that estimate, its move from `u`.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `r` | Reference, which is not read. |
| `y` | Measurement. |

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, so that the estimate does not absorb a clamp after the law.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

The next tick of the ESO takes `u_sat` as the input applied, and f̂ corrects itself: there is no integrator to unwind. A feedforward added after the law is already part of `u_sat`, so the ESO does not read `u_ff`. The next move is from `u_sat − u_ff`.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the law's command before the clamp. |

- `limits();`: Returns the limits in force: the design's, or the last ones `set_limits` took.

```cpp
constexpr design::ADRCLimits<T> limits() const;
```

- `set_limits(lim);`: Changes the limits, from the next tick on.

```cpp
constexpr bool set_limits(const design::ADRCLimits<T>& lim);
```

Refused (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one. A `Law<kRes, T>::Tunable` also refuses to bound what its design left unbounded, which `::Dense` takes. A `Law<kRes, T>`, whose limits are constants of the type, has no `set_limits`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `valid();`: Returns whether the law has a design it runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a design it refuses: `step()` then returns 0. `set_gains` alone does not make it valid, since the sample period comes from a design.

- `observer();`: Returns the ESO's estimate: the output, its rate (`NX = 2`), then the total disturbance f̂. Plot it when you commission the loop.

```cpp
constexpr const ColVec<NX + 1, T>& observer() const;
```

- `last_command();`: Returns the command of the last `step()`, or the input the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `applied();`: Returns the input the next tick of the ESO takes as applied: the last command, or the one `back_calculate` recorded after it.

```cpp
constexpr T applied() const;
```

- `reset();`: Clears the estimate, the input applied, and the last command. The next move is from 0.

```cpp
constexpr void reset();
```

- `reset(z0);`: Starts the estimate from `z0`, with no input applied.

```cpp
constexpr void reset(const ColVec<NX + 1, T>& z0);
```

Starting from the measured output, `[y0, 0, 0]`, avoids the kick of a first command on an estimate of 0. The next move is from 0.

| Argument | Meaning |
| --- | --- |
| `z0` | The estimate to start from: the output, its rate (`NX = 2`), then the total disturbance. |

- `gains();`: Returns the gains in force: the design's, or the last ones `set_gains` took.

```cpp
constexpr design::ADRCGains<T> gains() const;
```

- `set_gains(g);`: Changes the gains, from the next tick on, and keeps the estimate.

```cpp
constexpr bool set_gains(const design::ADRCGains<T>& g);
```

A new `b0` moves f̂ so that the estimate of the plant's highest derivative stays the same, so the command does not jump. Refused (false, nothing changed) for a `wc` or a `wo` that is not finite and positive, a `b0` that is 0, subnormal, or not finite, or an observer that `design::eso` refuses at the sample period. A `Law<kRes, T>`, whose gains are constants of the type, has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `sample_time();`: Returns the sample period Ts [s].

```cpp
constexpr T sample_time() const;
```

## Returned types

### `ADRCLimits`

Holds the limits of an ADRC law: on its command and on the command's move.

Unbounded by default. `design::adrc` sets them from an `ActuatorLimits` and an `ActuatorRateLimits` among its options, and the law reads and changes them at run time with `ADRCController::limits` and `set_limits`.

| Field | Type | Meaning |
| --- | --- | --- |
| `actuator` | `Bounds<1, T>` | The command u [lower, upper]: the ESO runs on the clamped command. |
| `actuator_rate` | `Bounds<1, T>` | The command's rate [lower, upper], in u's units per second: the ESO runs on that clamp too. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NX` | Plant order: 1 or 2. |
| `T` | Scalar type (default: float). |
| `Gains` | Where the gains and the ESO's matrices live: in the object (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it. |

## Algorithm

$$
u = \frac{K_p (r - \hat z_1) - K_d \hat z_2 - \hat f}{b_0},\qquad \hat f = \hat z_{NX+1},
$$

with $K_d = 0$ for $NX = 1$.

## References

- "From PID to Active Disturbance Rejection Control" (Han, 2009), IEEE Transactions on Industrial Electronics 56(3)
- "Active Disturbance Rejection Control: A Paradigm Shift in Feedback Control System Design" (Gao, 2006), ACC
- "Discrete implementation and generalization of the extended state observer" (Miklosovic, Radke & Gao, 2006), ACC
