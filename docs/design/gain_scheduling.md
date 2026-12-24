# Gain scheduling

A design note for #93: a table of designs over one measured scheduling variable, and the law that runs it. The motivating cases are a motor's loops whose plant moves with speed, and a load observer whose input gain $K_t / J$ moves with an estimate of $J$. This is the LPV side of the library done the classical way: design at grid points, interpolate between them. An MPC takes the same table and switches between its designs (#457, [below](#a-table-of-mpc-designs)). A filter whose model changes every tick from matrices known at run time is the LTV side (#526).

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

- `design::schedule(points, design_fn)` calls `design_fn` at each point and keeps every result. The points are a C array, so a braced list deduces their number, as a list of indices does elsewhere, and the table holds them in its designs' scalar. It is a combinator, not a design on a plant: it takes no plant and no `Ts`, and has no `fn(plant, Ts, …)` form. Its one option, `SwitchHysteresis`, is for a table of MPC designs.
- The result, `ScheduleResult<Design, NP, T>`, holds the points, the NP designs, `success`, `status`, and `failed_point`, the index of the point that failed (NP when none did). `.as<V>()` converts every design.
- One type for every design falls out of C++: `design_fn` returns one type, so every point has the same sizes and the same options' kinds. What can differ at run time is checked at the call: a failed point fails the table with its status and its index, and points that are not finite and strictly increasing fail it with `invalid_parameter`.
- What a law holds beside its gains (its sample period, its limits, a `StateLimits`' state and terms, the outputs `y_ref` holds and its integrators read) must be the same at every point. A table where it is not fails with the new `DesignStatus::not_schedulable`, and `failed_point` names the first point that differs from point 0. The operating point may differ from point to point (below).
- Points that collide in the runtime's scalar (1 and 1 + 1e-9 in float) fail `.as<float>()` with `invalid_parameter` at the point, leave a runtime in that scalar not `valid()`, and do not compile as `Law<kTable, float>`: their segment would have no span.

### On the tick, or before it

The scheduling variable goes in through `set_schedule(p)`, before the tick, and every tick form of the unscheduled law stays as it is. So a scheduled law is still what `design::cascade`, the other composites, and the contract tests take, and `p` can move at its own rate (a speed estimate at 1 kHz under a 20 kHz current loop). Blending on every tick costs the same as a `set_schedule` before every tick. `schedule()` reads the variable in force.

### Interpolation

Piecewise linear in `p` between neighbouring grid points, and clamped outside the grid: below the first point the law runs the first design, above the last the last. It never extrapolates, since a gain extrapolated past the grid is a design nobody checked. The table holds `1/(p_{i+1} − p_i)` per segment, so a `set_schedule` has no division. A gain equal at two neighbouring points stays that value exactly between them (the blend is $g_i + t\,(g_{i+1} - g_i)$, whose difference is an exact 0), so a zero of the structure, or a setpoint weight at an exact 1, stays one.

| Family | What is blended | What must be equal at every point |
| --- | --- | --- |
| `design::pid` | `PIDGains`: Kp, Ki, Kd, Tf, b, c, and the tracking time; u_op and y_op | Ts, the limits, the handover |
| LQ laws (LQR, LQI, LQG, LQGI) | K, the target's maps from y_ref and d, a filter's model and gain, and the operating point | Ts, the limits (a `StateLimits`' state and terms too), the integrated outputs and their feedthrough, the tracking time, the pairing, the reference's map of y |
| `design::kalman`, `design::observer` | the model A, B, C, D, the gain M, a Kalman observer's whitener W (its NIS), and the operating point | Ts, the box on d̂, the start (about no point) |

An interpolated LQR or Kalman gain between grid points is not the optimal gain there; the grid's spacing sets how far from it the law runs. That is the price every gain-scheduling scheme pays, and a denser grid is the remedy.

### Bumpless behaviour

Linear interpolation keeps the gains continuous in `p`, so a `p` that moves continuously moves the command continuously. What remains is the law's memory, where a state that stores ∫e turns a moving integral gain into a moving command even at rest.

- PID: the integral state is the I term itself, Ki·∫e, in u's units (Åström and Hägglund's form for bumpless parameter changes), so `set_gains` already leaves the command where it is in steady state. Nothing to rescale.
- LQ with integral action: the integrators hold ξ = ∫e, so a new K_ξ would move the command by ΔK_ξ·ξ. After each blend, ξ moves through (∂u/∂ξ)⁺ of the new gain, the map back-calculation already uses, so that K_ξ·ξ is what it was: exactly with at least as many integrators as inputs, least-squares with fewer, then clamped into the integrators' box.
- The state feedback and the target's feedforward move with the table, as they should: the plant at the new `p` needs another steady input.

A filter moves no state on a blend: the estimate stays where it is, and only the next prediction and correction change. An MPC's, whose model a switch replaces at once, does (below). A Kalman observer's whitener W, which `nis()` and a gate read, is blended too: lower triangular with a positive diagonal at both ends, so between them, and the factor of some covariance between the points'. The envelope's W has a place for each point's, since it is the factor of the sum of their covariances.

### About moving operating points

A linearization at each grid point is about its own point, so a table may hold designs about different points. The law blends the point with the gains and moves to it through `set_operating_point`, so every boundary stays absolute and each difference from the point is formed once, inside the runtime, as on an unscheduled law.

- PID: `set_operating_point` leaves the I term where it is, which would move the command at rest by Δu_op. The blend takes Δu_op back from the I term (clamped into its box), so u_op + I, the command at rest, stays.
- LQ: the target's maps are installed first, then the point, from which the law forms its target's offset again. The law between grid points is the law with the blended maps about the blended point: not the blend of the offsets, but the steady state its own maps give there, exact at the grid points. The integrators read y_ref − y, which a point does not move, and a filter's estimate stays absolute.
- A filter: its design holds the point on its model (u_op in each input delay state, y_op in each late reading's), from which the table takes the plant's point, blends it, and moves to it through `set_operating_point`, which places it on the model again and keeps the estimate absolute. A point on the model that no plant's point places there (a result built by hand) fails the table with `not_schedulable`. The start is point 0's, kept absolute, as on an LQG's filter.

### What a scheduled `Law` stores

`Law<kTable, T>` holds the table as constants of the type, in flash: the points, the segments' inverse spans, and NP gain sets. Its live law is the family's `::Tunable` on the table's envelope, the union of the points' structures, so a gain zero at every point is no member and no code, and the gains in force are the one set in RAM. `::Tunable` and `::Dense` hold the table as members (NP sets) beside the live law on dense members, and `set_gains(table)` installs another table of the same type at run time. An unscheduled design's law is unchanged: scheduling is a separate header, `damp/controllers/scheduled.hpp`, and no family's runtime gains a member.

Limits, `track`, `back_calculate`, and the operating point are the live law's, so they behave as on the unscheduled law. The live law's `set_gains` is hidden: its gains come from the table.

### A table of MPC designs

```cpp
static constexpr auto kTable = design::schedule({0.4, 0.8, 1.6}, level_mpc_at, design::SwitchHysteresis{.margin = 0.05});
static constinit Law<kTable, float> law;

// each tick
law.set_schedule(level); // the design of the grid point nearest the level
u = law.step(y_ref, level);
```

The QPs of two designs have no useful blend. The mean of two Hessians is one, but its factor is not the mean of the factors, so a blend would need a factorization on the tick, and no design call checked the QP it gives. The law therefore runs one design at a time, a regime, and `set_schedule(p)` selects it.

**Selection.** The design of the grid point nearest p runs, so the boundary between two neighbours is halfway between them. `SwitchHysteresis{.margin = m}` moves the switch m past the boundary, both ways, in p's units. The margin is below half of the smallest gap (`invalid_parameter` otherwise), which keeps one property for every table: at a grid point the law runs that point's design. The margin is 0 when left out, and the law then switches at the boundary. `active_point()` is the index of the design that runs.

**What a switch replaces, and what stays.**

| Per design: replaced | Shared: stays |
| --- | --- |
| The QP: H and its factor, the gradient's maps, the rows with their softness, the scales, the iteration budget, the terminal rows | The input applied, the base of the next move, absolute |
| The target's maps from y_ref and [d̂; d] | An input target set by hand, absolute |
| The filter's model and gain, and with a disturbance model its estimate [x̂; d̂], moved onto the next model | Without one the estimate of the state, absolute |
| The operating point | The limits in force, absolute, a `set_limits` included, and the box on d̂ |
| | The solver's last active set, a hint for the next solve |

The limits are the law's, as in the other tables, so they must be the same at every point (`not_schedulable`). So must `Ts`, the outputs `y_ref` holds, the outputs and states the limits list, the integer inputs, and a filter's start about no point. The plant, the cost, the softness, the terminal option, the values of a `HoldSteps`, and the point may differ. The bounds in the QP are the limits less the point: a table's designs hold them formed, and where `set_limits` has moved a limit the switch forms them again.

**The handover.** An MPC plans moves from the input applied, so there is no memory to convert as an integrator's ξ is. The first command after a switch is that input plus the new design's first move, and the QP holds the limits on `u` and on its rate as on any tick. There is no jump other than the one the new plan asks for. `SwitchedController`'s way, a `track(u, …)` on the law switched in, gives the same first move. It needs every law, and through a filter every filter, to run on each tick.

**The filter.** There is one filter, and a switch retargets it.

Its d̂ is what the model in force leaves out of the plant, so it fits that model alone. A plant of gain 1.9 at rest at y = 1 under u = 0.526 reads d̂ = 0.474 on a model of gain 1 and d̂ = −0.193 on one of gain 3. A d̂ kept across the switch took u to 0.389 in one tick, and y left 1 by 2.9 % until the filter had learned the other one (#718). The switch therefore moves [x̂; d̂] so that the next model predicts the same motion x̂⁺ − x̂ and the same reading ŷ as the last one, from the input applied:

$$\begin{bmatrix} A_2 - I & B_{d,2} \\ C_2 & C_{d,2} \end{bmatrix} \begin{bmatrix} \Delta \hat x \\ \Delta \hat d \end{bmatrix} = \begin{bmatrix} (A_1 - A_2)\hat x + (B_{d,1} - B_{d,2})\hat d + (B_1 - B_2)u \\ (C_1 - C_2)\hat x + (C_{d,1} - C_{d,2})\hat d + (D_1 - D_2)u \end{bmatrix}$$

- The matrix has full column rank on every design with a disturbance model: it is the rank condition of offset-free control, which the design checks. The table holds its pseudoinverse for each point, so a switch multiplies and solves nothing.
- With a load at the input of a plant whose gain moves, x̂ stays and d̂ alone moves. With an `OutputDisturbance` both do. So they do with an `InputDelay`, whose delay states hold u + d, and on a motor whose friction moves and whose current is not read: the current at rest is another one on the next model. Moving d̂ alone leaves a bump of 6 % there, as keeping it did.
- The steady state of the next model is not used, as it would put the acceleration of a loop in motion into d̂.
- With fewer disturbances than readings there are more equations than unknowns, and the switch takes their least squares.
- An estimate that no reading has corrected yet stays where it is. At start-up the first `set_schedule` often goes from point 0 to the plant's own point, and the model of point 0 has nothing to say about the plant there.
- The plant is taken not to have changed at the switch. It has not where the variable crosses the middle between two points. Where the plant jumps by the whole gap with the variable, the old d̂ was the better one, and the filter learns it again: on the lag, from gain 1 to 3 at once under a load of 0.3, 0.20 of error at the peak against 0.16.

An LQG's or an LQGI's table keeps its d̂. Its model is a blend that moves with the variable, as the plant does, so d̂ goes on holding the load alone. With the same correction on every blend, d̂ takes back what the schedule knows of the plant: on the lag, its gain swept from 1 to 3 in 40 ticks under a load of 0.3 at the input, the peak error is 0.032 against 0.022 with five grid points, and with an `OutputDisturbance` and two points 0.137 against 0.077.

The filter of an offset-free MPC holds its estimate as a deviation from the last steady-state target, a steady state of the old model and in general not of the new one. A switch gives the anchor the drift it has on the new model, (A₂ − A₁)·a + (B₂ − B₁)·u_a. Without it the next prediction would be wrong by that amount. The same term was missing from an anchored `FixedGainObserver`'s `set_gains(res)`, and is there now.

**Storage.** One law is in RAM, and a switch copies a regime into it from the table, which is constants of the type in flash. The alternative is a law per point, each in RAM, with the others tracking. For a table of 4 designs in float with 2 states, `NP = 10`, `NC = 4`, a limit on u, its rate, and the output (18 rows and a slack), on a Cortex-M4F with arm-none-eabi-g++ 14 at `-O2`:

| | RAM, measured state | RAM, with a filter and d̂ | Table in flash |
| --- | --- | --- | --- |
| One design's `Law` | 1540 B | 1640 B | |
| `Law<kTable, float>` | 1548 B | 1712 B | 6.0 KB, 6.7 KB with the filter |
| Four laws, the others tracking | 6160 B | 6560 B | |

A law in RAM also has its initial value in flash, on every row. The tick that switches copies 1484 bytes in this case, 371 words. It factors nothing and divides by nothing, unless a `set_limits` has moved a limit, and its stack is under 130 bytes per frame. With a disturbance model the switch adds the products that move [x̂; d̂], and the table 36 bytes for each point. The other ticks compare p with the boundaries. When the QP's matrices of an MPC's `Law` become constants (#487), a law can read the regime in place, and the RAM falls to what `set_limits` and the solver write.

**Every feature of `design::mpc`** goes in a table, since each regime is a whole design: a `Preview`, a planned trajectory, an `IntegerInputs`, a `HoldSteps`, and an `InvariantSet`. A set makes the plan feasible under its own design alone, and a switch may leave the state outside the next one. An explicit MPC is refused: its regions replace the QP, and its law holds them as one constant of the type.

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
| MATLAB® Multiple MPC Controllers block, `mpcmoveMultiple` | an array of MPC objects, a switching signal that picks one, the inactive ones' estimators kept running | one filter and the nearest point's design, picked from the variable with a hysteresis, in place of an index the user computes |
| python-control | no primitive; the `steering-gainsched` example computes gains as a function of speed in a nonlinear I/O system | nothing to take |
| wpimath `LTVUnicycleController`, `LTVDifferentialDriveController`, `InterpolatingTreeMap` | an LQR gain table over velocity, interpolated linearly and clamped at the ends | the same scheme; Damp's table is built at compile time |
| Drake `FiniteHorizonLinearQuadraticRegulator`, CasADi and acados | time-varying gains along a trajectory, or a model re-linearized each solve (RTI) | the LTV side, #526 and #457 |

So the shape is the one MATLAB, wpimath, and Julia share: designs on a grid, interpolated linearly, clipped at the ends, with the scheduling variable a signal the law reads. What is Damp's own is that the table is a `constexpr` value checked where it is declared, and that its `Law` folds the table into flash.
