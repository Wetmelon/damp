# Prefilter

Runs a law on a filtered reference, as `design::prefilter` designs it.

Header <damp/controllers/prefilter.hpp>, Category Cascade control

## Description

Call it as you call the law: `step(r, …)` with the arguments of the law's own `step`, `step(r, y)` on a SISO law and `step(r, x)` on an LQI. The law gets the filtered r and the rest as it is. On a law with several references r is a `ColVec`.

```cpp
static constinit Law<kLoop, float> loop; // kLoop = design::prefilter(kSpeed, kSmooth)
float u = loop.step(r, y);               // each period
float shown = loop.filter().last_output(); // the reference the PID took, to plot; about a point, its difference from the point's
```

#### Handing over

`track(u, r, …)` puts the filter at rest at r, so the next `step` at the same arguments starts from u, as the law's own does. A change of r after that is filtered.

#### About an operating point

r is absolute, as the law takes it. The filter runs on r less the reference's value at the point, so a small step far from 0 keeps its resolution in float, and it starts at rest there, as `reset()` leaves it. With `set_operating_point(op)` or a redesign about another point, the reference the law takes stays where it is and the filter goes on from there.

An LQG that splits its tick into `update`, `control`, and `predict` runs its filter as a `Law` of its own: `u = law.control(filter.step(r))`.

## Designs

| Design | What it does |
| --- | --- |
| `prefilter` | Puts a filter on a law's reference, so that a step of the setpoint reaches the law smoothed. |

## Construction

- `Prefilter();`: Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`.

```cpp
constexpr Prefilter();
```

- `Prefilter(result);`: Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`.

```cpp
template<class R>
constexpr Prefilter(const R& result);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(r, …)` | One tick: the filter on r, then the law. |
| `track(u, r, …)` | In place of `step` while another source drives the plant; the filter rests at r. |
| `back_calculate(u_sat, u_ff)` | Records the input the plant received, where a stage after the law clamped the command. |
| `actuator_limits()``actuator_rate_limits()``integral_limits()``disturbance_limits()``state_limits()` | The law's limits, those it has. |
| `set_limits(opts...)` | Changes the limits given, and keeps the others. |
| `last_command()` | The law's last command. |
| `saturated()` | The law's, on one that has it: whether that command is at a limit. |
| `last_status()` | What the law's filter did with the last reading (`UpdateStatus`), on a law that runs on one. |
| `operating_point()``set_operating_point(op)` | The law's point, and moves it. |
| `valid()``sample_time()` | Whether both run; their sample period. |
| `reset()` | The filter and the law at rest. |
| `set_gains(res)` | Installs another design of `design::prefilter`, or nothing. |
| `law()``filter()` | The two parts, each with its own functions; with several references the filter is a `PerChannel`, and `filter().part<1>()` the second one's. |

- `step(r, m...);`: Runs one tick, the filter on `r` and then the law, and returns the command.

```cpp
template<typename... M>
    requires requires(Inner& in, const Reference& ref, const M&... m) { in.step(ref, m...); }
constexpr auto step(Vector r, const M&... m);
```

| Argument | Meaning |
| --- | --- |
| `r` | The reference, before the filter. |
| `m` | What the law's own `step` takes after its reference: y, or x. |

Returns: The law's command; 0 on a law that is not `valid()`.

- `track(u, r, m...);`: Takes the place of `step(r, …)` while another source drives the plant, so that the next command starts from `u`.

```cpp
template<typename U, typename... M>
    requires requires(Inner& in, const U& applied, const Reference& ref, const M&... m) { in.track(applied, ref, m...); }
constexpr void track(const U& u, Vector r, const M&... m);
```

| Argument | Meaning |
| --- | --- |
| `u` | The input applied to the plant. |
| `r` | The reference, where the filter rests. |
| `m` | What the law's own `track` takes after its reference: y, or x. |

- `back_calculate(u...);`: Records the input the plant received, and what was added to the command before the clamp, as the law's own `back_calculate` does.

```cpp
template<typename... U>
    requires requires(Inner& in, const U&... u) { in.back_calculate(u...); }
constexpr void back_calculate(const U&... u);
```

- `operating_point();`: Returns the operating point the law works about, as the law's own does.

```cpp
constexpr auto operating_point() const;
```

- `set_operating_point(op);`: Moves the law to another operating point, from the next tick on.

```cpp
template<typename Point>
constexpr bool set_operating_point(const Point& op);
```

The reference the law takes does not jump. Refused (false, nothing changed) as the law refuses it.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `set_gains(result);`: Installs another design of `design::prefilter`, from the next tick on: the limits (`set_limits`) and the memory stay, and the reference the law takes does not jump where the design is about another point.

```cpp
template<class R>
    requires requires(Core& core, const R& r) { core.set_gains(r); }
constexpr bool set_gains(const R& result);
```

Returns: False, nothing changed, for a design a part refuses.

- `law();`: Returns the law, with its own functions: its gains, its limits, an estimator.

```cpp
constexpr auto law();
```

- `filter();`: Returns the filter, with its own functions.

```cpp
constexpr auto filter();
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Store` | Where the two designs live, set by `Law<kRes, T>` or deduced from the design. |

## See also

- `design::prefilter`
