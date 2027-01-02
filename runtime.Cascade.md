# Cascade

Runs an outer law and the inner law it commands, as `design::cascade` designs them.

Header <damp/controllers/cascade.hpp>, Category Cascade control

## Description

Call it at the inner law's period, with each law's measurement, the outer one's first: `step(r, m_outer, m_inner)`. A measurement is what that law's own `step` takes: a reading y of a SISO law, the readings of an LQG, or the state x of an LQI.

```cpp
static constinit Law<kDrive, float> drive; // kDrive = design::cascade(kSpeed, kInner)
float v = drive.step(w_ref, w, i);         // each tick of the current loop: the speed loop on one in inner_ticks()
```

#### The arguments

What each law takes after its reference goes in its place: a law with a `MeasuredDisturbance` takes d ahead of its measurement, `step(r, d, m_outer, m_inner)` with one on the outer law. An outer regulator has no r, `step(m_outer, m_inner)`, and an inner cascade takes both its laws' measurements, `step(r, m_position, m_speed, m_current)`. The outer law's arguments are read on its own ticks alone.

#### Limits and anti-windup

The command is the inner law's, so its limits are the cascade's. The outer law's limits bound the inner references (a current, a speed), and are set on it, `outer().set_limits(…)`. While the inner command is on its `ActuatorLimits` or its `ActuatorRateLimits`, or a clamp was reported with `back_calculate`, the outer law is told once in its tick where the inner loop is (`design::cascade`, Algorithm). In a cascade of three, the outermost law is told of the middle law's limits too.

A limit inside the inner law can hold it off its reference while its command is inside its own limits. The outer law is told in the same way where the inner law can say so:

- an LQ law with integrators, while its `StateLimits` clamps the reference of its state;

- an MPC on its default solver, while an `OutputLimits`, a `StateLimits`, or a `CoupledLimits` is active in its plan.

An LQ law without integrators, an explicit MPC, and an MPC with an `IntegerInputs` or on another solver do not say it: give the outer law an `ActuatorLimits` that keeps the reference where the inner law can hold it.

#### Handing over

`track(u, …)` is the manual mode of a process cascade: the driven references follow the outputs they hold, so the outer law tracks those outputs, and the inner law tracks u. The next `step` at the same arguments returns u where both laws have an integral to preload, or a `Handover`, and stay inside their limits.

#### About an operating point

Every argument and the command are absolute. The two laws have a point each, the plant's and that of the closed inner loop, so a cascade moves with `inner().set_operating_point(op)` and `outer().set_operating_point(op)`, one after the other, and has no `set_operating_point` of its own.

## Designs

| Design | What it does |
| --- | --- |
| `cascade` | Runs an outer law around an inner one, each of any kind and of any number of inputs and outputs, as one law. |

## Construction

- `Cascade();`: Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`.

```cpp
constexpr Cascade();
```

- `Cascade(result);`: Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`.

```cpp
template<class R>
constexpr Cascade(const R& result);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(r, [r_inner,] m_outer, m_inner)` | One tick: the outer law on its tick, then the inner law on its command; `r_inner` are the inner references a `DrivenReferences` leaves out, in order, where there are some. |
| `track(u, r, [r_inner,] m_outer, m_inner)` | In place of `step` while another source drives the plant. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the cascade clamped the command. |
| `actuator_limits()``actuator_rate_limits()``integral_limits()``disturbance_limits()``state_limits()` | The inner law's limits, those it has; the outer law's are `outer().actuator_limits()`. |
| `set_limits(opts...)` | Changes the inner law's limits given, and keeps the others. |
| `last_command()` | The command of the last `step`, or the input the last `track` recorded. |
| `saturated()` | The inner law's, on one that has it: whether the last command is at a limit. |
| `last_status()` | What the inner law's filter did with the last reading (`UpdateStatus`), on a law that runs on one. |
| `operating_point()` | The inner law's point, which the command is about. |
| `valid()``sample_time()` | Whether both laws run; the inner law's period. |
| `inner_ticks()` | The inner law's ticks per tick of the outer law. |
| `reset()` | Both laws at rest; the next `step` runs the outer law. |
| `set_gains(res)` | Installs another design of `design::cascade`, or nothing. |
| `outer()``inner()` | The two laws, each with its own functions. |

- `step(a...);`: Runs one tick, the outer law on one in `inner_ticks()` and the inner law on its command, and returns the inner law's command.

```cpp
template<typename... A>
    requires(takes<A...>(OuterArguments{}, InnerArguments{}))
constexpr Command step(const A&... a);
```

| Argument | Meaning |
| --- | --- |
| `a` | r, then the inner references the outer law does not drive where there are some, then what the outer law's own `step` takes after its reference, such as its measurement, then what the inner law's takes. |

Returns: The inner law's command; 0 on a law that is not `valid()`.

- `track(u, a...);`: Takes the place of `step(…)` while another source drives the plant, so that the next command starts from `u`.

```cpp
template<typename... A>
    requires(takes<A...>(OuterArguments{}, InnerArguments{}))
constexpr void track(const Command& u, const A&... a);
```

The outer law tracks the outputs its references hold, on the ticks `step` would run it, and the inner law tracks `u` with its references there.

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `a` | What `step` takes. |

- `back_calculate(u_sat, u_ff);`: Records the input the plant received, and what was added to the command before the clamp, so that neither law winds up against a clamp after the cascade.

```cpp
constexpr void back_calculate(const Command& u_sat, const Command& u_ff = Command{});
```

The inner law takes both. Where the clamp cut the command off, the outer law is told too, as of the inner law's own limits.

| Argument | Meaning |
| --- | --- |
| `u_sat` | The input the plant received. |
| `u_ff` | What was added to the command before the clamp. |

- `last_command();`: Returns the command of the last `step(…)`, or the input the last `track(…)` recorded; at rest, the operating point's u, or 0.

```cpp
constexpr Command last_command() const;
```

- `saturated();`: Returns the inner law's `saturated()`, on one that has it: whether the cascade's last command is at a limit. The outer law's is `outer().saturated()`.

```cpp
constexpr bool saturated() const;
```

- `operating_point();`: Returns the operating point the inner law works about, the plant's; the outer law's is `outer().operating_point()`.

```cpp
constexpr auto operating_point() const;
```

- `inner_ticks();`: Returns the inner law's ticks per tick of the outer law.

```cpp
constexpr size_t inner_ticks() const;
```

- `reset();`: Resets both laws and the record of the last tick; the next `step` runs the outer law.

```cpp
constexpr void reset();
```

- `set_gains(result);`: Installs another design of `design::cascade`, from the next tick on: the limits (`set_limits`) and the memory of both laws stay. A cascade that is not `valid()` starts as one built from `result`.

```cpp
template<class R>
    requires requires(Core& core, const R& r) { core.set_gains(r); }
constexpr bool set_gains(const R& result);
```

Returns: False, nothing changed, for a design a law refuses.

- `outer();`: Returns the outer law, with its own functions: its gains, its limits, an estimator.

```cpp
constexpr auto outer();
```

- `inner();`: Returns the inner law, with its own functions.

```cpp
constexpr auto inner();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Store` | Where the two designs live, set by `Law<kRes, T>` or deduced from the design. |

## See also

- `design::cascade`
