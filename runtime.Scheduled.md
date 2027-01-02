# Scheduled

Runs a gain schedule: interpolates the gains as the variable you measure moves, or for an MPC switches to the nearest design.

Header <damp/controllers/scheduled.hpp>, Category Adaptive control

## Description

Deploy a table of `design::schedule` as `Law<kTable, T>`, and before each tick give it the scheduling variable with `set_schedule(p)`: the gains are a share of the way between the two grid points about p, linearly, and clamped to the grid outside it. Every tick form, the limits, `track`, `back_calculate`, and the operating point are the unscheduled law's, which this derives from.

```cpp
static constinit Law<kTable, float> law;
if (!law.set_schedule(speed)) { } // refused (a NaN speed): the law keeps its gains
const float u = law.step(r, y);
```

The command stays continuous as the gains move. A PID's integral state is its I term, Kᵢ·∫e in u's units, which a change of gains leaves as it is. An LQ law's integrators hold ξ = ∫e, so after each blend ξ moves through the new gain's (∂u/∂ξ)⁺ to keep K_ξ·ξ, their share of the command, as it was. The state feedback and the target's feedforward move with the table, as the plant does. A filter's model and gain move with it too, and its estimate stays where it is, d̂ included, as the model moves with the plant: only the next prediction and correction change. A Kalman design's observer blends the whitener its `nis()` reads.

#### A table of MPC designs

The law runs the design of the grid point nearest p, and `set_schedule(p)` switches it where p passes the boundary halfway to the next point, by more than the table's `SwitchHysteresis` where it has one. There is one `MPC`, whose QP, target, operating point, and filter's model and gain the switch replaces with the new design's, a copy: no QP is formed and no matrix factored. What the law remembers is in the plant's own units and stays:

- the input applied, from which the next move starts, so the command moves by what the new design's plan asks, inside the limits on `u` and its rate;

- the filter's estimate of the state, and an input target set;

- the limits in force, a `set_limits` included, and the solver's warm start. The softness is the design's in force, which the getter returns with the limits: after a switch between designs of another softness, read the option again before you set it.

The estimate of a disturbance, d̂, moves on a switch. It holds what the model leaves out of the plant, and the next model leaves out something else, so the law takes the d̂ with which that model predicts the same motion and the same reading as the last one did, from the input applied. A loop at rest stays at rest, and one in motion keeps the motion the filter saw. The state's estimate moves with it where d̂ alone cannot do that: with an `OutputDisturbance`, with an input's delay states, which hold u + d̂, and where a state that is not measured rests elsewhere on the next model. The law takes the plant not to have changed at the switch, as it has not where the variable crosses the middle between two points. A plant that does jump with the variable, such as a gear shift, is learned by d̂ again. With fewer disturbances than readings, no estimate may match both the motion and every reading, and the law takes the closest. A d̂ past its `DisturbanceLimits` is clamped at the next update. Before the first reading, and after a reset, a switch leaves the estimate as it was given. Where you start the filter with a d̂ of your own, `estimator.reset(x0, d0)`, call `set_schedule(p)` first.

The tick that switches costs the copy, and its QP starts from the last active set, whose rows mean the same in every design. `active_point()` is the point whose design runs. A point or a filter's gain set by hand lasts until the next switch. With an `InvariantSet` each design's plan stays feasible under that design alone: a switch may leave the state outside the next design's set, and `last_qp_status()` says so.

`Law<kTable, T>` holds the table as constants of the type, in flash, and runs a `::Tunable` of the union of the points' structures, the gains in force in RAM: an MPC's table holds every design's QP in flash, and its law one of them in RAM. `::Tunable` and `::Dense` hold the table as members, beside the law on dense members.

## Designs

| Design | What it does |
| --- | --- |
| `schedule` | Designs a gain schedule: one design at each of several values of a variable you measure, such as a motor's speed, with the gains interpolated between them as it moves. |

## Construction

- `Scheduled();`: Constructs a law with no table: `valid()` is false until a table is assigned.

```cpp
constexpr Scheduled();
```

- `Scheduled(result);`: Runs a table of `design::schedule`, in any scalar, at its first point.

```cpp
template<typename D, typename U>
constexpr Scheduled(const design::ScheduleResult<D, NP, U>& result);
```

A failed table, or one with two points the runtime's scalar does not tell apart, does not compile when it is constant-evaluated, the error naming its status (`invalid_parameter` for the points), and at run time leaves `valid()` false.

## Object functions

| Member | What it is |
| --- | --- |
| `set_schedule(p)` | Interpolates the gains at the scheduling variable p, clamped to the grid, or switches an MPC to the design nearest p; false, nothing changed, for a p that is not finite or a law that is not `valid()`. |
| `schedule()` | The scheduling variable in force, clamped to the grid: point 0's until the first `set_schedule`. |
| `active_point()` | The index of the grid point whose design runs (a table of `design::mpc` designs). |
| `set_gains(table)` | Installs another table of the same type, at the scheduling variable in force (`::Tunable` and `::Dense`, and not of an MPC's). |
| `the unscheduled law's` | The tick, `track`, `back_calculate`, the limits and their getters, and the rest, except its `set_gains`: the gains are the table's. |

- `set_schedule(p);`: Interpolates the gains at the scheduling variable `p`, or switches an MPC to the design nearest it, from the next tick on.

```cpp
constexpr bool set_schedule(T p);
```

The gains are a share of the way between the two grid points about `p`, each entry linearly, and a `p` outside the grid takes the nearest end's. The command stays continuous: a PID's I term stays, and an LQ law's integrators keep their share of the command. An MPC keeps the design it runs until `p` passes a boundary, and then the next move starts from the input applied.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: false, nothing changed, for a `p` that is not finite, on a law that is not `valid()`, and where the live law refuses the gains (an LQ gain whose integrators' maps cannot be formed).

- `schedule();`: Returns the scheduling variable in force, clamped to the grid: the first point's until the first `set_schedule`.

```cpp
constexpr T schedule() const;
```

- `active_point();`: Returns the index of the grid point whose design runs, 0 until a `set_schedule` switches it (a table of `design::mpc` designs).

```cpp
constexpr size_t active_point() const;
```

- `set_gains(result);`: Installs another table of the same type, in any scalar, at the scheduling variable in force: its gains, with the limits and the law's memory kept. A law that is not `valid()` starts as one built from the table, with its limits.

```cpp
template<typename D, typename U>
constexpr bool set_gains(const design::ScheduleResult<D, NP, U>& result);
```

Absent on `Law<kTable, T>`, whose table is constants of the type.

Returns: false, nothing changed, for a failed table, one with two points the runtime's scalar does not tell apart, one for another `sample_time()` than a running law's, or gains the live law refuses.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `Live` | The law that runs: the family's runtime the table's gains go to. |
| `Table` | The table's slot: a member (`detail::HeldValue`) or a constant of the type (`detail::TypeConstant`) of a `detail::GainTable` or a `detail::RegimeTable`. |

## Compare with MATLAB®

Compare with MATLAB®'s Varying PID Controller block, whose I gain sits before its integrator for the same reason.
