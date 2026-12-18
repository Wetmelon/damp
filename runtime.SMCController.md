# SMCController

Runs a first-order sliding-mode controller, which drives the tracking error onto a line in the error and error-rate plane and holds it there.

Header <damp/controllers/smc.hpp>, Category PID and single-loop control

## Description

On that line, the sliding surface, the error decays at the rate you choose, under any disturbance or model error that the switching gain exceeds.

```cpp
constexpr double kTs = 1e-3;
static constinit SMCController smc{design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, kTs).as<float>()};
// each tick:
float u = smc.step(r, y);
```

#### Choosing the gains

- `lambda` sets how fast the error decays on the surface. Start near the bandwidth you want, in rad/s. A larger one is faster and amplifies more measurement noise.

- `k` has to exceed the worst disturbance. Increase it until disturbances are rejected.

- `phi` is the width of the boundary layer. With `phi = 0` the law switches between `±k/b0`, and the command chatters. With `phi > 0` the switch is a linear ramp for `|s| < phi`, which gives a continuous command for a small steady-state error. Add one rather than lowering `k`.

- `b0` is the plant's input gain in `ÿ = f + b0·u`, negative for a reverse-acting plant. If you do not know it, take ±1 and put the scale into `k`.

For a continuous command without a boundary layer, see `STSMCController`. On a first-order plant, `ẏ = f + b0·u`, the surface contains the command itself and the law settles off the reference: use an `ADRCController` with `NX = 1`, or a PID.

The error's rate is its backward difference, `(e − e_prev)/Ts`, so a noisy y puts its noise on the surface. Filter the measurement on a real sensor.

#### Limits

The command's move is clamped into `limits().actuator_rate` times Ts, then the command into `limits().actuator`. The law keeps only the last error, so a clamp winds nothing up. A move limit turns the jumps between `±k/b0` into ramps. The move is from the law's share of the input applied last tick: its last command, `u_sat − u_ff` after a `back_calculate`, or the u a `track` handed over from. After construction and `reset()` it is from 0.

## Designs

| Design | What it does |
| --- | --- |
| `smc` | Designs a first-order sliding-mode controller for a SISO plant $\ddot y = f + b_0 u$. |

## Construction

- `SMCController();`: Constructs a law with no design: `valid()` is false and `step()` returns 0, until a design is assigned.

```cpp
constexpr SMCController();
```

- `SMCController(result);`: Runs a design in another scalar, converted to `T`.

```cpp
template<typename U>
    requires(!damp::is_same_v<U, T>)
constexpr SMCController(const design::SMCResult<U>& result);
```

- `SMCController(result);`: Runs a design of `design::smc`, with the gains, the limits, and the sample period.

```cpp
constexpr SMCController(const design::SMCResult<T>& result);
```

A failed design, a gain out of its domain, or a limit that is not a box does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.

- `SMCController(other);`: Copies a law, with its live state, from another scalar or from a `Law<kRes, T>`.

```cpp
template<typename U, typename G>
    requires kHeld
constexpr SMCController(const SMCController<U, G>& other);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(r, y)` | One tick at the design's sample period. |
| `track(u, r, y)` | In place of `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the law clamped the command. |
| `gains(), set_gains(g)` | `lambda`, `k`, `b0`, and `phi` in force (`design::SMCGains`); changes them at run time. |
| `limits(), set_limits(lim)` | The limits on the command and its move (`design::SMCLimits`); changes them at run time. |
| `actuator_move()` | The limits on one tick's move. |
| `last_command(), sample_time()` | The last command; the sample period. |
| `valid(), reset()` | Whether the law runs; clears the last error and the last command. |

### Declarations

- `step(r, y);`: Runs one tick and returns the command.

```cpp
constexpr T step(T r, T y);
```

The error's rate is 0 on the first tick, so it has no derivative kick.

| Argument | Meaning |
| --- | --- |
| `r` | Reference. |
| `y` | Measurement. |

Returns: The command u, inside the limits; 0 on a law that is not `valid()`

- `track(u, r, y);`: Takes the place of `step(r, y)` while another source drives the plant.

```cpp
constexpr void track(T u, T r, T y);
```

The law has no memory to preload. `track` keeps the last error current, so a `step` at the same `r` and `y` has no derivative kick, and records `u`, so the first move is from it.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `r` | Reference. |
| `y` | Measurement. |

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, where a stage after the law clamped its command.

```cpp
constexpr void back_calculate(T u_sat, T u_ff = T{0});
```

Nothing winds up, so this only sets where the next move starts from: `u_sat − u_ff`, the law's share of what went out.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the law's command before the clamp. |

- `last_command();`: Returns the command of the last `step()`, or the input the last `track()` recorded.

```cpp
constexpr T last_command() const;
```

- `valid();`: Returns whether the law has a design it runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, and when built from a design it refuses: `step()` then returns 0. `set_gains` alone does not make it valid, since the sample period comes from a design.

- `reset();`: Clears the last error and the last command, and keeps the gains and the limits. The next move is from 0.

```cpp
constexpr void reset();
```

- `gains();`: Returns the gains in force: the design's, or the last ones `set_gains` took.

```cpp
constexpr design::SMCGains<T> gains() const;
```

- `set_gains(g);`: Changes the gains, from the next tick on, and keeps the last error.

```cpp
constexpr bool set_gains(const design::SMCGains<T>& g);
```

Refused (false, nothing changed) for a `lambda` or a `k` that is not finite and positive, a `b0` that is 0 or not finite, a `phi` that is below 0 or not finite, or a coefficient that overflows. A `Law<kRes, T>::Tunable` also refuses a `phi > 0` on a design without a boundary layer, which `::Dense` takes. A `Law<kRes, T>`, whose gains are constants of the type, has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `limits();`: Returns the limits in force: the design's, or the last ones `set_limits` took.

```cpp
constexpr design::SMCLimits<T> limits() const;
```

- `set_limits(lim);`: Changes the limits, from the next tick on.

```cpp
constexpr bool set_limits(const design::SMCLimits<T>& lim);
```

Refused (false, nothing changed) for an end that is NaN or ±Inf, or a lower end above its upper one. A `Law<kRes, T>::Tunable` also refuses to bound what its design left unbounded, which `::Dense` takes. A `Law<kRes, T>`, whose limits are constants of the type, has no `set_limits`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `actuator_move();`: Returns the limits on one tick's move, `limits().actuator_rate` times Ts: unbounded where the law holds none.

```cpp
constexpr Bounds<1, T> actuator_move() const;
```

- `sample_time();`: Returns the sample period Ts [s].

```cpp
constexpr T sample_time() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type (default: float). |
| `Gains` | Where the gains live: in the object (void, the default), or as `Law<kRes, T>` and its `::Tunable` name it. |

## Algorithm

With $e = r - y$, the surface and the law are

$$
s = \lambda e + \dot e,\qquad u = \frac{k}{b_0}\,\operatorname{sat}(s/\phi),
$$

where $\operatorname{sat}$ is the true sign for $\phi = 0$. On $s = 0$ the error decays as $e(t) = e(0)\,e^{-\lambda t}$. The surface is the case of relative degree 2 of Slotine's $(d/dt + \lambda)^{n-1} e$. For the plant $\ddot y = f + b_0 u$ it obeys $\dot s = -b_0 u + \ldots$, so the term above drives it to 0 in finite time while $k$ exceeds the disturbance.

## References

- Utkin, "Variable Structure Systems with Sliding Modes," IEEE TAC 22(2), 1977, https://doi.org/10.1109/TAC.1977.1101446
- Slotine & Li, "Applied Nonlinear Control," Prentice Hall, 1991 (ch. 7): the surface and the boundary layer
