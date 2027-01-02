# ActuatorMap

Runs a law and the inverse of its actuator's dead zone and curve, inside the actuator's limits, as `design::actuator_map` designs them.

Header <damp/controllers/actuator_map.hpp>, Category Cascade control

## Description

Call it as you call the law: `step(…)` with the arguments of the law's own `step`, `step(r, y)` on a SISO law and `step(r, x)` on an LQI. It returns the actuator's command, in the actuator's unit, and on a law with several commands a `ColVec` of them.

```cpp
static constinit Law<kValve, float> valve; // kValve = design::actuator_map(kFlow, design::ActuatorCurve{…}, …)
float amps = valve.step(r, y);             // each period: the coil's current, inside the limits
float flow = valve.output_at(amps);        // what the valve gives there, to plot
```

#### Anti-windup

The law learns once a tick what the actuator gave, at the start of the next `step` or with `back_calculate`. Between the two, `law().i_term()` still shows the integral before that. An estimator in the law takes what the actuator gave as the plant's input.

#### Handing over

With `track(u, …)` the law tracks what the actuator gives at u, so the next `step` at the same arguments starts from u. From a u inside the dead zone it starts from 0, where the actuator gives the same.

## Designs

| Design | What it does |
| --- | --- |
| `actuator_map` | Puts the inverse of an actuator's dead zone, of its curve, or of both after a law. |

## Construction

- `ActuatorMap();`: Constructs the law of a `constexpr` design, whose type holds it; one without a design is not `valid()`.

```cpp
constexpr ActuatorMap();
```

- `ActuatorMap(result);`: Constructs the law from its design. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`.

```cpp
template<class R>
constexpr ActuatorMap(const R& result);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(…)` | One tick: the law, the inverse, then the limits. |
| `track(u, …)` | In place of `step` while another source drives the actuator, u in its unit. |
| `back_calculate(u_sat, u_ff)` | Records the command the actuator received, in its unit, where a stage after the limits changed it. |
| `actuator_limits()``actuator_rate_limits()` | The actuator's limits, in its unit; the law's own are `law().actuator_limits()`. |
| `set_limits(opts...)` | Changes the limits given, and keeps the other; refuses limits past the curve's ends. |
| `last_command()` | The last command returned, in the actuator's unit. |
| `saturated()` | Whether that command is at a limit, on it or on its rate, on one of its channels. |
| `last_status()` | What the law's filter did with the last reading (`UpdateStatus`), on a law that runs on one. |
| `output_at(u)` | What the actuator gives at the command u, in the law's unit. |
| `operating_point()``set_operating_point(op)` | The law's point, in the law's unit, and moves it. |
| `valid()``sample_time()` | Whether the law runs; its sample period. |
| `reset()` | The law at rest. |
| `set_gains(res)` | Installs another design of `design::actuator_map` with as many points, or nothing. |
| `law()` | The law, with its own functions. |

- `step(m...);`: Runs one tick, the law, the inverse, and the limits, and returns the actuator's command.

```cpp
template<typename... M>
    requires((!kSiso || sizeof...(M) == 2) && requires(Inner& in, const M&... m) { in.step(m...); })
constexpr Command step(const M&... m);
```

| Argument | Meaning |
| --- | --- |
| `m` | What the law's own `step` takes: r and y, or `y_ref` and x. A SISO law's `step(r, y, dt)` is not here. |

Returns: The command in the actuator's unit, inside its limits: a number, or a `ColVec` on a law with several; 0 on a law that is not `valid()`.

- `track(u, m...);`: Takes the place of `step(…)` while another source drives the actuator, so that the next command starts from `u`.

```cpp
template<typename... M>
    requires((!kSiso || sizeof...(M) == 2) && requires(Inner& in, Given u, const M&... m) { in.track(u, m...); })
constexpr void track(Given u, const M&... m);
```

| Argument | Meaning |
| --- | --- |
| `u` | The command applied, in the actuator's unit. |
| `m` | What the law's own `track` takes after its u: r and y, or `y_ref` and x. |

- `output_at(u);`: Returns what the actuator gives at the command `u`, in the law's unit.

```cpp
constexpr Command output_at(Given u) const;
```

Inside a dead zone that is what the curve gives at 0: 0 for a curve through the origin or none, and the whole flow for a normally open valve.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Store` | Where the design and the limits live, set by `Law<kRes, T>` or deduced from the design. |

## See also

- `design::actuator_map`
