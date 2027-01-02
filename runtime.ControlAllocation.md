# ControlAllocation

Runs a control allocation: the command for each actuator that gives the force a law asks for.

Header <damp/controllers/control_allocation.hpp>, Category Overactuated systems

## Description

Runs a design of `design::control_allocation`. Tick it after the law, and tell the law what the actuators gave, so that its integrators hold while they are at their limits:

```cpp
// kAxes: a law with a command for each of three axes. kShare: as on design::control_allocation's page
static constinit Law<kAxes, float>  law;
static constinit Law<kShare, float> share;

ColVec<4, float> stage_tick(const ColVec<3, float>& r, const ColVec<3, float>& y) {
    const auto u = share.step(law.step(r, y)); // a command for each motor, inside its limits
    law.back_calculate(share.achieved());      // the force they give: what was asked, or the nearest to it
    return u;
}
```

An actuator that has failed is one with no room: on a `::Tunable` or a `::Dense`, set both of its limits to 0 with `set_limits`, and the others take over its share from the next tick on.

## Designs

| Design | What it does |
| --- | --- |
| `control_allocation` | Designs the step after a law on a machine with more actuators than motions to control, such as a stage on eight linear motors, a multirotor, or a vehicle with a motor on each wheel. |

## Construction

- `ControlAllocation();`: Constructs an allocation with no design: `valid()` is false and `step()` returns 0, until a design is assigned or `set_gains` installs one.

```cpp
constexpr ControlAllocation();
```

- `ControlAllocation(result);`: Runs a design of `design::control_allocation`, in any scalar.

```cpp
template<typename U>
constexpr ControlAllocation(const design::ControlAllocationResult<NU, NW, U>& result);
```

A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false. A `Law<kRes, T>` reads the design from its type instead.

## Object functions

| Member | What it is |
| --- | --- |
| `step(w)` | The command for each actuator, for the force `w` on each axis. |
| `achieved()` | The force that the last commands give, per axis: `w` itself where nothing is missing. |
| `last_command()` | The last commands. |
| `saturated()` | Whether a limit holds one of them. The others may still give the whole force: compare `achieved()`. |
| `last_iterations()` | The iterations that the last tick's QP took, over both of its solves: 0 while no limit is active. |

- `step(w);`: Returns the command for each actuator that gives the force `w`, or the nearest to it, inside the limits.

```cpp
constexpr Command step(const Force& w);
```

| Argument | Meaning |
| --- | --- |
| `w` | The force asked for, per axis: a law's command. |

- `achieved();`: Returns the force that the last commands give, per axis: what was asked, or the nearest to it, for the law's `back_calculate`.

```cpp
constexpr const Force& achieved() const;
```

- `last_command();`: Returns the last commands.

```cpp
constexpr const Command& last_command() const;
```

- `saturated();`: Returns whether a limit holds one of the last commands.

```cpp
constexpr bool saturated() const;
```

- `last_iterations();`: Returns the iterations that the last tick's QP took.

```cpp
constexpr size_t last_iterations() const;
```

- `valid();`: Returns whether it has a design it runs.

```cpp
constexpr bool valid() const;
```

- `reset();`: Forgets the last commands and where the next QP starts from.

```cpp
constexpr void reset();
```

- `actuator_limits();`: Returns each actuator's range.

```cpp
constexpr design::ActuatorLimits<NU, T> actuator_limits() const;
```

- `set_limits(opts...);`: Changes the actuators' ranges, as `design::ActuatorLimits` with both ends: false, nothing changed, for one that is not a finite box.

```cpp
template<typename... Opts>
constexpr bool set_limits(const Opts&... opts);
```

The weights that the design took from the ranges stay. An actuator with both ends at 0 takes no part.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

- `set_gains(result);`: Installs a redesign of the same sizes, such as the one for another position, and keeps the limits in force.

```cpp
template<typename U>
constexpr bool set_gains(const design::ControlAllocationResult<NU, NW, U>& result);
```

Refused (false, nothing changed) for a failed design, and on a `Law<kRes, T>::Tunable` for a nonzero where its design has an exact 0. A `Law<kRes, T>` has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NU` | Actuators. |
| `NW` | Axes. |
| `T` | Scalar type. |
| `Store` | Where the design's data live: in the object (the default), or on a `constexpr` design's nonzeros, as `Law<kRes, T>` and its `::Tunable` name it. |

## See also

- `design::control_allocation`
