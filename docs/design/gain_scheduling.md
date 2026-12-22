# Gain scheduling

A design note for #93: a table of designs over one measured scheduling variable, and the law that runs it. The motivating cases are a motor's loops whose plant moves with speed, and a load observer whose input gain $K_t / J$ moves with an estimate of $J$. This is the LPV side of the library done the classical way: design at grid points, interpolate between them. A filter whose model changes every tick from matrices known at run time is the LTV side (#526); a scheduled MPC is #457.

## The API

```cpp
constexpr double kTs = 1e-4; // [s]

// One design per grid point of the speed, each from the plant at that speed
static constexpr auto kTable = design::schedule({0.0, 500.0, 1000.0}, [](double w) {
    return design::pid(current_loop_at(w), kTs, design::LoopShape{.crossover = 2000.0});
});

static constinit Law<kTable, float> law; // the table in flash, the gains in force in RAM

// each tick
law.set_schedule(speed); // the gains between the two grid points about speed, clamped to the grid
u = law.step(r, y);
```

- `design::schedule(points, design_fn)` calls `design_fn` at each point and keeps every result. The points are a C array, so a braced list deduces their number and scalar, as a list of indices does elsewhere. It is a combinator, not a design on a plant: it takes no plant, no `Ts`, and no options of its own, and has no `fn(plant, Ts, …)` form.
- The result, `ScheduleResult<Design, NP, U>`, holds the points, the NP designs, `success`, `status`, and `failed_point`, the index of the point that failed (NP when none did). `.as<V>()` converts every design.
- One type for every design falls out of C++: `design_fn` returns one type, so every point has the same sizes and the same options' kinds. What can differ at run time is checked at the call: a failed point fails the table with its status and its index, and points that are not finite and strictly increasing fail it with `invalid_parameter`.
- What a law holds beside its gains (its sample period, its limits, a demand limit's caps, the outputs its integrators read) must be the same at every point. A table where it is not fails with the new `DesignStatus::not_schedulable`, and `failed_point` names the first point that differs from point 0. The operating point may differ from point to point (below).
- Points that collide in the runtime's scalar (1 and 1 + 1e-9 in float) fail `.as<float>()` with `invalid_parameter` at the point, leave a runtime in that scalar not `valid()`, and do not compile as `Law<kTable, float>`: their segment would have no span.

### On the tick, or before it

The scheduling variable goes in through `set_schedule(p)`, before the tick, and every tick form of the unscheduled law stays as it is. So a scheduled law is still what `Cascade`, the composites, and the contract tests take, and `p` can move at its own rate (a speed estimate at 1 kHz under a 20 kHz current loop). Blending on every tick costs the same as a `set_schedule` before every tick. `schedule()` reads the variable in force.

### Interpolation

Piecewise linear in `p` between neighbouring grid points, and clamped outside the grid: below the first point the law runs the first design, above the last the last. It never extrapolates, since a gain extrapolated past the grid is a design nobody checked. The table holds `1/(p_{i+1} − p_i)` per segment, so a `set_schedule` has no division. A gain equal at two neighbouring points stays that value exactly between them (the blend is $g_i + t\,(g_{i+1} - g_i)$, whose difference is an exact 0), so a zero of the structure, or a setpoint weight at an exact 1, stays one.

| Family | What is blended | What must be equal at every point |
| --- | --- | --- |
| `design::pid` | `PIDGains`: Kp, Ki, Kd, Tf, b, c, and the tracking time; u_op and y_op | Ts, the limits, the handover |
| LQ laws (LQR, LQI, LQG, LQGI) | K, the target's maps from y_ref and d, a filter's model and gain, and the operating point | Ts, the limits (a demand limit's caps too), the integrated outputs and their feedthrough, the tracking time, the pairing, the reference's map of y |
| `design::kalman`, `design::observer` | the model A, B, C, D, the gain M, a Kalman observer's whitener W (its NIS), and the operating point | Ts, the box on d̂, the start (about no point) |

An interpolated LQR or Kalman gain between grid points is not the optimal gain there; the grid's spacing sets how far from it the law runs. That is the price every gain-scheduling scheme pays, and a denser grid is the remedy.

### Bumpless behaviour

Linear interpolation keeps the gains continuous in `p`, so a `p` that moves continuously moves the command continuously. What remains is the law's memory, where a state that stores ∫e turns a moving integral gain into a moving command even at rest.

- PID: the integral state is the I term itself, Ki·∫e, in u's units (Åström and Hägglund's form for bumpless parameter changes), so `set_gains` already leaves the command where it is in steady state. Nothing to rescale.
- LQ with integral action: the integrators hold ξ = ∫e, so a new K_ξ would move the command by ΔK_ξ·ξ. After each blend, ξ moves through (∂u/∂ξ)⁺ of the new gain, the map back-calculation already uses, so that K_ξ·ξ is what it was: exactly with at least as many integrators as inputs, least-squares with fewer, then clamped into the integrators' box.
- The state feedback and the target's feedforward move with the table, as they should: the plant at the new `p` needs another steady input.

A filter moves no state on a switch: the estimate stays where it is, and only the next prediction and correction change. A Kalman observer's whitener W, which `nis()` and a gate read, is blended too: lower triangular with a positive diagonal at both ends, so between them, and the factor of some covariance between the points'. The envelope's W has a place for each point's, since it is the factor of the sum of their covariances.

### About moving operating points

A linearization at each grid point is about its own point, so a table may hold designs about different points. The law blends the point with the gains and moves to it through `set_operating_point`, so every boundary stays absolute and each difference from the point is formed once, inside the runtime, as on an unscheduled law.

- PID: `set_operating_point` leaves the I term where it is, which would move the command at rest by Δu_op. The blend takes Δu_op back from the I term (clamped into its box), so u_op + I, the command at rest, stays.
- LQ: the target's maps are installed first, then the point, from which the law forms its target's offset again. The law between grid points is the law with the blended maps about the blended point: not the blend of the offsets, but the steady state its own maps give there, exact at the grid points. The integrators read y_ref − y, which a point does not move, and a filter's estimate stays absolute.
- A filter: its design holds the point on its model (u_op in each input delay state, y_op in each late reading's), from which the table takes the plant's point, blends it, and moves to it through `set_operating_point`, which places it on the model again and keeps the estimate absolute. A point on the model that no plant's point places there (a result built by hand) fails the table with `not_schedulable`. The start is point 0's, kept absolute, as on an LQG's filter.

### What a scheduled `Law` stores

`Law<kTable, T>` holds the table as constants of the type, in flash: the points, the segments' inverse spans, and NP gain sets. Its live law is the family's `::Tunable` on the table's envelope, the union of the points' structures, so a gain zero at every point is no member and no code, and the gains in force are the one set in RAM. `::Tunable` and `::Dense` hold the table as members (NP sets) beside the live law on dense members, and `set_gains(table)` installs another table of the same type at run time. An unscheduled design's law is unchanged: scheduling is a separate header, `damp/controllers/scheduled.hpp`, and no family's runtime gains a member.

Limits, `track`, `back_calculate`, and the operating point are the live law's, so they behave as on the unscheduled law. The live law's `set_gains` is hidden: its gains come from the table.

### Not yet

- More than one scheduling variable (a grid over speed and load). The table and the blend generalize to a tensor grid, bilinear on each cell; not needed by the motivating cases.

## Survey

| Tool | What it does | What Damp takes |
| --- | --- | --- |
| MATLAB®/Simulink® Varying PID Controller and Discrete Varying PID blocks | gains as input signals each sample; the block's integrator sits after the I gain so a gain change does not bump | the I term held in u's units, already Damp's PID state |
| Simulink Lookup Table Dynamic, n-D Lookup Table | linear interpolation of a table, clipped or extrapolated at the ends | linear, clipped; no extrapolation option |
| Simulink LPV System block, Varying State Space, Varying Transfer Function, Varying Lowpass and Notch blocks | an array of state-space models on a sampling grid, interpolated linearly (or nearest) | the filters' tables interpolate A, B, C, D the same way |
| Control System Toolbox `tunableSurface` with `systune` | a gain as a smooth function of the scheduling variables, tuned against all grid points at once | not taken: Damp designs each point on its own, and a smooth basis is a tuning problem, not a runtime one |
| Julia ControlSystemsMTK `GainScheduledStateSpace` | interpolates a vector of state-space systems over a scheduling variable with any interpolator | the same idea, linear only, at compile time |
| python-control | no primitive; the `steering-gainsched` example computes gains as a function of speed in a nonlinear I/O system | nothing to take |
| wpimath `LTVUnicycleController`, `LTVDifferentialDriveController`, `InterpolatingTreeMap` | an LQR gain table over velocity, interpolated linearly and clamped at the ends | the same scheme; Damp's table is built at compile time |
| Drake `FiniteHorizonLinearQuadraticRegulator`, CasADi and acados | time-varying gains along a trajectory, or a model re-linearized each solve (RTI) | the LTV side, #526 and #457 |

So the shape is the one MATLAB, wpimath, and Julia share: designs on a grid, interpolated linearly, clipped at the ends, with the scheduling variable a signal the law reads. What is Damp's own is that the table is a `constexpr` value checked where it is declared, and that its `Law` folds the table into flash.
