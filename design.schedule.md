# design::schedule

Designs a gain schedule: one design at each of several values of a variable you measure, such as a motor's speed, with the gains interpolated between them as it moves.

Header <damp/controllers/scheduled.hpp>, Category Adaptive control

## Overview

It calls `design_fn` at each point and checks every design, so a table that deploys is one whose every point succeeded.

## Example

```cpp
constexpr double kTs = 1e-4; // [s]
// A PI per speed, each designed on the current loop's plant at that speed
static constexpr auto kTable = design::schedule({0.0, 500.0, 1000.0}, [](double w) {
    return design::pid(current_loop_at(w), kTs, design::LoopShape{.crossover = 2000.0});
});
static constinit Law<kTable, float> law; // the table in flash, the gains in force in RAM

law.set_schedule(speed); // each tick, then
const float u = law.step(r, y);
```

## Description

- `design::schedule(points, design_fn, opts...);`: Designs a table of designs over one scheduling variable, one at each grid point, for a law that interpolates their gains, or for an MPC switches between them.

```cpp
template<typename U, size_t NP, typename F, typename... Opts>
constexpr auto design::schedule(const U (&points)[NP], F&& design_fn, const Opts&... opts);
```

Deploy it as `Law<kTable, T>`, and give the law the scheduling variable with `set_schedule(p)` before its tick: the gains are interpolated linearly between the two grid points about p, and clamped to the grid outside it. A gain equal at two neighbouring points stays that value between them, so a zero of the structure stays one.

Every design has the type `design_fn` returns, so the same sizes and the same options' kinds. What a law holds beside its gains must be the same at every point: the sample period, the limits, the outputs `y_ref` holds and those the integrators read, and an MPC's bounded outputs and states and its integer inputs. The operating point may move from point to point, as a linearization's does: the law blends the plant's point and moves to it with `set_operating_point`, a PID taking the move of `u_op` back from its I term and a filter keeping its estimate absolute. The designs scheduled are `design::pid`, `design::state_feedback` (an LQR, an LQI, an LQG, or an LQGI), `design::observer`, `design::kalman`, and `design::mpc`. A filter's table blends its model A, B, C, D and its gain, and its estimate stays where it is on a change of schedule, but for an MPC's with a disturbance model, which moves onto the model switched to.

The QPs of two MPC designs have no blend that is a design, so the law of a table of `design::mpc` runs one of them at a time, that of the grid point nearest the variable. `set_schedule(p)` switches it, and with a `SwitchHysteresis` only once p is past the boundary by a margin. Each design has its own plant, cost, softness of its limits, terminal option, and operating point, and its QP is formed and factored with the table: a switch copies it. The next move starts from the input applied, so `Rdu` and an `ActuatorRateLimits` hold across the switch.

```cpp
// A valve whose gain rises with the pressure, and noise of 0.05 bar on the pressure read
static constexpr auto kTable = design::schedule({1.0, 2.0, 4.0}, [](double bar) {
    return design::mpc<20, 4>(flow_at(bar), kTs, design::MPCCost{}, design::ActuatorLimits{.lower = 0.0, .upper = 1.0}, design::TrackedOutputs{});
}, design::SwitchHysteresis{.margin = 0.1});
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `points` | `U[NP]` | The scheduling variable at each grid point, finite and strictly increasing, as a braced list: `{0.0, 500.0, 1000.0}`. The table holds it in the designs' scalar. |
| `design_fn` | `F` | The design at a point: a callable that takes the point and returns a design. |
| `opts` | `Opts...` | Trailing options, under Options: a `SwitchHysteresis`, on a table of `design::mpc` designs. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### More

- `SwitchHysteresis`: Keeps a table of MPC designs from switching back and forth where the scheduling variable moves about a boundary.
Read more about SwitchHysteresis →

## Output arguments

The table, a `ScheduleResult` with the points and every design.

- `ScheduleResult`: Holds a table of designs over one scheduling variable, from `design::schedule`: the grid points, a design at each, and whether every one succeeded.

Deploy it as `Law<kTable, T>`, whose `set_schedule(p)` interpolates the designs' gains about p, or for `design::mpc` designs runs the one of the grid point nearest p. Every design has the type `design_fn` returns, so the same sizes and the same options' kinds.

| Member | Meaning |
| --- | --- |
| `points` | The scheduling variable at each grid point, strictly increasing. |
| `designs` | The design at each grid point. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, a failed point's own status, `invalid_parameter` for the points, or `not_schedulable`. |
| `failed_point` | The index of the point that failed or differs from point 0 (NP: none). |
| `hysteresis` | How far past the boundary between two points a table of MPC designs switches (a `SwitchHysteresis`; 0: at the boundary). |

#### Functions

- `as<U>();`: Returns the table with its points and every design in another scalar: failed with `invalid_parameter` at the first point that is not finite in U or not above the one before it there, two points U does not tell apart, and with a design's own status where its `as<U>()` refuses it, as an MPC's whose Hessian does not factor in U.

```cpp
template<typename U>
constexpr ScheduleResult<damp::remove_cvref_t<?>, NP, U> as() const;
```

The result runs as `Scheduled`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A point is not finite, or not above the one before it, or a `SwitchHysteresis`'s margin is not finite, negative, or not below half the gap under a point. |
| `not_schedulable` | A design differs from point 0's in more than its gains: its sample period, its limits (a `StateLimits`' state and terms too), its handover, the outputs `y_ref` holds or its integrators read, the outputs or states an MPC's limits list, its integer inputs, a filter's start about no point, or a filter's point on its model that no plant's point places there (its delay states not at the point's u and its late readings' not at its y). |

## Compare with MATLAB®

Compare with MATLAB®'s Varying PID Controller block fed by lookup tables, and its LPV System block, which interpolate on a sampling grid, with its Multiple MPC Controllers block, which switches between MPCs, and with wpimath's LTV controllers, whose LQR gains are a table over velocity interpolated linearly and clamped.

## Examples

scheduled_mpc

Level of a conical tank by an MPC scheduled on the level: a design at each of four levels, each on

scheduled_speed

Spindle speed PI scheduled on the measured speed: a SIMC design at each speed of a table, the

gantry_crane

Gantry crane that moves a hanging load while it hoists: a planned swing-free path tracked by an LQR, and an MPC that takes only the target
