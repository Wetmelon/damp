# AGENTS.md

Guidance for humans and LLMs working in this repository. Prefer **short rules +
links** over re-stating the full library map here.

## Project

Header-only C++20 control library (`damp`): stack-only fixed sizes, no core heap,
`constexpr`-friendly design, firmware-ready runtime ticks.

**Tenets.** Damp fixes what makes a MIMO controller designed in Python or MATLAB® awkward to
ship: gains copied by hand, and a tick written twice. Judge a change, and rank an issue, by these:

1. **Design is deploy, for MIMO controllers and estimators.** The design is in the firmware's tree
   (variants as `constexpr` or template params), and the SIL runs the same runtime object.
2. **`constexpr` guaranteed.** Every `design::` call and every tick is constant-evaluable, and a
   test evaluates it so.
3. **Pay for what you use.** What a design leaves out costs no code, no RAM, and no cycles.
4. **Customization points.** A `damp::` call is right on the host and on the target: math and
   containers go through the backends of `damp_profile.hpp`.
5. **One options API.** One option type per thing, on every design that takes it
   ([One thing, one spelling](#one-thing-one-spelling)).

The SISO laws are there for completeness, by the same rules. DSP, identification, and motion are
extras around the core.

The public tree is the design-is-deploy **core** and three opt-in packs outside
`control.hpp`: the motion pack (`damp/motion_pack.hpp`: `damp/trajectory/` and
`damp/kinematics/`), the power pack (`damp/power/` and `damp/thermal/`), and the
motor pack (`damp/motor/`). The layout: [docs/architecture.md](docs/architecture.md#core-and-domain-packs).

## Where to look

| Topic | Doc |
| ----- | --- |
| Public API table | [REFERENCE.md](REFERENCE.md) (regen: `make refs` or `python3 tools/gen_reference.py`) |
| API shape: design calls, delays, ticks, limits, errors, the `Law` spellings | [docs/architecture.md](docs/architecture.md) |
| Option matrices | [docs/design_calls.md](docs/design_calls.md) |
| Every design call, its specs, and its runtime, on one page | The site's [API at a glance](https://wetmelon.github.io/damp/at-a-glance.html), its text in docs/site/at_a_glance.md and its tables from the headers |
| User docs (the site, `make site`, published to [wetmelon.github.io/damp](https://wetmelon.github.io/damp/) by `make site-publish`) | docs/getting_started.md (a first law, then build setup), docs/configuration.md (the profile and the math backends), docs/find_a_tool.md (tasks, and the names users know), docs/guide.md (limits, delays, ownership, handover, the tick), examples/README.md, the migration notes, CHANGELOG.md, docs/stability.md (what a version promises from 1.0 on), known limitations and issues, and a page per design function, option, spec, and runtime from the headers |
| Developer front door | [README.md](README.md) (a short blurb for users, then how Damp is built and checked), [docs/architecture.md](docs/architecture.md), [docs/design_calls.md](docs/design_calls.md) |

## Build and test

[Tup](https://gittup.org/tup/) + Makefile. Compiler path: `tup.config` (see
`tup.config.default`).

```bash
make                   # format + compiledb + build + run tests
make t T="test_svd"    # build and run the named suites of tests/ only, in seconds; ARGS='-tc="Matrix*"' goes to doctest
make tests             # build tests, then run
make doctor            # each tool the checks use: found or not, its version, what it covers, its tup.config key
make ci                # make without the formatting and the examples
make release-check     # before a release: make, clang-tests and every check below, each skip a failure
make clang-tests       # build the test runners with clang too, then run (about 70 s), and compile the headers' examples
make doc-examples      # the headers' examples alone: each @code block compiled for syntax with clang (about a minute)
make codegen-budget    # rewrite checks/codegen/budget.txt from the reference ticks' build
make run-ticks         # what each reference tick executes, in an emulator of a Cortex-M4F: loops as often as they run
make codegen-release-check  # the codegen budget's slower builds, and the estimate fence on TI's compilers (release-checks/codegen/)
make lto-check         # the filters' suites linked with -flto, g++ and clang (release-checks/lto/)
make flag-matrix       # the test runners at -O1 to -Oz, with and without fast-math, g++ and clang (release-checks/flags/)
tup --quiet tests      # compile tests only
tup --quiet compiledb  # refresh compile_commands.json, no full rebuild
./tests/build/test_runner.exe -ts="Matrix Functions"              # one suite (tests/build/test_runner on Unix)
./tests/build/test_runner.exe -tc="Matrix exponential - diagonal" # one case
```

**Final check: always run `make`.** Before reporting work as done, run plain
`make` and confirm it exits 0. It is the only command that covers everything:
formatting, the test runner, the backend runners, examples (built *and* run),
the embedded/freestanding/workbench/no-C++-headers contract checks, the
runtime-includes check (`law.hpp` and the LQ and MPC runtime cores reach no
eigensolver, matrix function, or discretization), the refusal cases (`checks/refusals/`), the option matrices of `docs/design_calls.md` against the
headers and the codegen budget. It doesn't regenerate `REFERENCE*.md`: a PR leaves them alone, so stacked PRs
don't conflict on them, and `make refs` regenerates them on `main` after merges.
`tup tests`, `test_runner`, or a hand-built subset are for iterating, not a
substitute. `make` builds with g++ (and checks that the product sketches fit
clang's constexpr budget); a change to deduction, templates, or NaN handling
also wants `make clang-tests`, which builds the runners with clang
(`clang-tests/`, skipped without clang++ 19+ on PATH). A check whose tool is
missing (clang++ 19+, `arm-none-eabi-g++`, a CPU with AVX2 and FMA, g++ 13.3) passes
without running, and `make` names it on its last lines: a pass covers only
what ran. `make STRICT=1` fails on a skip instead, and `make release-check`
always does: run it before tagging, not per change. There is no CI.

**Codegen budget** (`checks/codegen/`, #307): a reference tick per family (PID, LQR, LQI, an LQG and an MPC with a disturbance model, a Kalman and an ESKF update, a biquad, a FIR, an MHE with a limit, and a motor's current loops), each an `extern "C"` function in its own file, compiled with `arm-none-eabi-g++` at -O2, -O3, and -Os and with clang 19 and the newest clang at -O2, for a Cortex-M33, M4F, and M7. `make` fails when a tick's static instruction count or `cycle_guesser.py` estimate grows more than 2% past `checks/codegen/budget.txt`, when it gains a VDIV, a VSQRT, or a library call, when it calls a soft-float routine, or when g++ prints a `-Wpsabi` note, which our other builds turn off and a user on Arm sees (#829); the fence's builds fail on one too (`tools/no_abi_note.sh`). A change that moves a tick on purpose runs `make codegen-budget` and commits the table with it; a conflict in the table is resolved the same way. A compiler that is missing, or of another version than the table's, is skipped and named on `make`'s last lines; `CONFIG_CODEGEN_CLANG19` and `CONFIG_CODEGEN_CLANG` in `tup.config` name the two clangs. `make codegen-release-check` compares the rows `make` leaves out: the ticks about an operating point but for one build, a soft-float Cortex-M3, and TI's compilers for a Cortex-R5F and a C29 (`CONFIG_TI_ARM_CLANG`, `CONFIG_TI_C29_CLANG`), whose code it also reads for the estimate fence.

**Windows: run `make` from PowerShell or cmd, not Git Bash.** Git Bash puts MSYS `sh` first on PATH, whose tools write `*-pipe-nt-*` files that tup rejects ("was written to, but is not in .tup/db") and whose coreutils go missing inside tup jobs (`basename: command not found`). From PowerShell, `sh` is `C:\Tools\binutils\bin\sh.exe` (busybox), which works.

**Worktrees go outside the repo** (e.g. `C:/workspace/damp-<name>`). tup treats
any nested directory containing `tup.config` as a variant and refuses to build
the main tree. **Tup paths** are relative to the Tupfile's directory (e.g. `tests/build/`), not the repo root.

**Python tools:** the Makefile picks `python3` on Unix and `py -3` on Windows (`PYTHON` overrides it: `make refs PYTHON=python3`); by hand on Windows, `py -3 tools/…`. Prefer the shebang `#!/usr/bin/env python3` in scripts.

**Toolchains:** g++ 13.3+ (tested with 14) and clang++ 19+ (C++20); MSVC is not
supported. The named runtimes rely on class template argument deduction for alias
templates (P1814): `LQR law{res}` deduces through the `LQR` alias of `StateFeedback`,
which clang 18 and g++ 11 and 12 refuse. g++ 11 and 13.2 also cannot constant-evaluate
`bit_cast` of some float constants, which 13.3 can (#415). `make` compiles the tests
of both with the g++ at `CONFIG_GCC_FLOOR` in `tup.config` (`tools/gcc_floor_check.sh`). Flags live in `Tuprules.lua`. Format runs via
`make` / `clang-format`.

**Golden data** for the oracle tests: `tools/gen_oracle.py` writes
`tests/oracle_cases.hpp` (SciPy; run by hand, `make` never calls Python for it), and
`tools/gen_move_oracle.py` writes `tests/move_oracle_cases.hpp` the same way (Ruckig's move times).

## Architecture (essentials)

| Include | Role |
| ------- | ---- |
| `damp/control.hpp` | Embeddable core |
| `damp/workbench.hpp` | Host: analysis, sim, `matlab::` |

- `damp::design::` — heavy CST synthesis only (not PWM-rate).
- **Design calls:** the plant, `Ts` for a continuous one, and the spec (a cost, a gain spec, or a rule) are positional; everything else is a trailing pack of typed options, at most one per kind, refused at compile time otherwise.
- **`Ts`:** passing it means a sample and hold at `Ts`. A design computes its gains on the plant held over it, `design::pid`'s rules included, never from an s-plane formula deployed at `Ts`, and counts the hold itself. A new design that promises a pole or a margin gets a row in `tests/test_sampled_designs.cpp`.
- **Delays:** a delay is what comes on top of the hold, a model of the plant, an `InputDelay<N>{θ}` or `OutputDelay<M>{θ}` option of the sampled design, never a parameter of a law's tick.
- **Noise:** on a continuous plant `KalmanNoise{.Q, .R}` is a density and a variance, the continuous-discrete Kalman filter: the design integrates `.Q` over the period, and `.R` is each reading's variance, which no design scales by `Ts`.
- **Ticks:** estimators `predict` / `update`, controllers `control`, and `step` is predict, update, control; a SISO law's `step(r, y)` is its whole tick. An estimator's `predict` and `update` return nothing (`last_status()` says what the update did), and its `step` returns the estimate. `back_calculate(u_sat, u_ff = {})` records the input applied, and `track(u, …)` replaces `step` while another source drives the plant.
- **Limits:** a law's limits are its design's options, in the design call, in `set_limits(opts...)`, and from a getter per kind (`actuator_limits()`), and the tick returns a command inside them.
- **Operating point:** a design about a point (a linearization as the plant, or a `design::OperatingPoint` option) gives a runtime whose every argument and accessor is absolute, its limits and `set_operating_point(op)` on the plant's point included; a deviation is internal, under an internal name (`at_command()`), and each difference from the point is formed once, fenced (`detail::formed`).
- **Errors:** no exceptions and no run-time faults: a refusal is a compile error only under constant evaluation, and at run time a `DesignStatus` or `valid()`, for the application to decide.
- **Deploy:** a `constexpr` design deploys as `Law<kRes, T>` (constants of the type), `::Tunable` (members), or `::Dense`, and a design made at start-up as `::Dense`.

The narrative behind each line, and the vocabulary types: [docs/architecture.md](docs/architecture.md).

## Contributor rules

### One thing, one spelling

A setting, a limit, a quantity, or a member that means the same on two families is spelled the same on both: one option type, one field name, one accessor, in the design call and at run time. A user who learns it on one law expects it on the next, and two names for one thing is a defect, also when the second is "per family" (`MPCBrysonWeights` beside `BrysonWeights`, #702) or "only at run time" (`PIDLimits` beside `ActuatorLimits`, #701).

- **One thing** is what the user asks for, in the user's words, not how a family carries it out. "Keep the lean within ±0.26 rad" is one thing: an LQ law clamps the state's reference, and an MPC holds it in its plan, softly or not, so both take `StateLimits` (#701). Two things that share a mechanism stay two: `ActuatorLimits` and `IntegralLimits` are both bounds in u's units, but one is on the whole command and the other on the integrators' share of it.
- How each family carries it out goes on the option's Doxygen and on each design's page, with what the user should expect there (on an LQ law the state can overshoot its reference and pass the limit). A field only some families read (`.outer` on an LQ law, `.softness` on an MPC) stays on the one type, and the others refuse it with a message.
- Before adding a type, a field, or a member, find its concept in the table below or on another family, and use what is there. The family-specific prefix (`MPC…`, `PID…`, `SMC…`) is the warning sign.
- A difference of behavior that a family cannot avoid (an LQ law has no plan) is documented. One that is a choice (what a refused reading holds, how an operating point enters a filter) is decided once, in an issue, before the second PR merges (#704, #705).
- A change made on one family names the others in its PR body: done there too, or filed. A family that lacks a row's concept says why in its Doxygen, or the gap is filed (#707).
- A concept the table lacks gets its row in the PR that adds it. A row an open issue or PR changes links it: until that merges the code keeps the old spelling, and nothing new is added under Retires.
- An agent's brief links this section.

| Concept | The spelling, on every family | Retires |
| --- | --- | --- |
| **Limits** | | |
| The command's range | `ActuatorLimits{.lower, .upper}`, in the design call and in `set_limits` (#701) | `PIDLimits`, `PRLimits`, `ESCLimits`, `SMCLimits`, `STSMCLimits`, `LeadLagLimits`, `SwitchedLimits`, `CommandLimits` (#613), `StateFeedbackLimits`, `MPCLimits`, and `RelayLimits` (#701) |
| The command's rate | `ActuatorRateLimits{.lower, .upper}`, in u's units per second | the same structs |
| The integrators' range | `IntegralLimits{.lower, .upper}`: the integral's own share of the command, in its units, a range per input, without u_op | `AntiWindup::limits`, `IntegralAction::limits` |
| Anti-windup's tracking time | `AntiWindup{.tracking_time}`, on PID, PR, and LQ | `IntegralAction::tracking_time` |
| The disturbance estimate's range | `DisturbanceLimits` | `ObserverLimits`, `DOBLimits` (#701) |
| An output's range | `OutputLimits` | `MPCLimits` (#701) |
| A state's range | `StateLimits`: an LQ law clamps the state's whole reference, x*_s and what the outer terms ask (`.outer`), an MPC and an MHE hold it in the plan or the window (`.softness`); `state_limits()` on every one | `DemandLimit`, `DemandLimits`, `MPCLimits`, `MHELimits` (#701) |
| A parameter estimate's range | `ParameterLimits` | `RLSLimits` (#701) |
| A tracked frequency's band | `FrequencyLimits`: already the design option and `set_limits`' argument, the model for the rows above | |
| An ESC's optimum | `OptimumLimits` (#663) | `OperatingPointLimits` |
| A move's limits | `VelocityLimit`, `AccelerationLimit`, `DecelerationLimit`, `JerkLimit`, and `SnapLimit`, each a magnitude, `.max` (#699), on a planned move, a tool along its path, and a `JerkLimitedAxis`, with a getter per kind, `velocity_limit()` (#701) | `TrajectoryLimits` |
| The limits of the joints that move a tool | `JointLimits{.velocity, .acceleration}`, a magnitude for each joint (#701) | an array of `TrajectoryLimits` |
| **Models and settings** | | |
| A delay of the plant | `InputDelay<N>{θ}`, `OutputDelay<M>{θ}`, options of the sampled design | a delay argument on a tick |
| A reading whose latency varies | Its age in seconds, `update(…, R, age, gate)`, and `reach()`, the oldest one taken (#703) | a count of predicts, an `update_late` |
| The operating point | `design::OperatingPoint{.x, .u, .y}`, in the design call and in `set_operating_point(op)` | |
| A loop inside another | `DrivenReferences`, `InnerOutputs`, `OuterOutputs`, and `InnerTicks`, options of `design::close_loop`, whose model `design::cascade` reads them from. With an inner law's own design, `cascade` takes `DrivenReferences` and `InnerTicks` itself (#88) | a runtime class of two laws |
| How much faster an inner loop is than its outer one | `Separation{.min_ratio}`, on `cascade` with the closed loop: a ratio of `loop_margins`' bandwidths, a miss `margins_not_met` as a `Require`'s (#88) | |
| An unmeasured disturbance | `InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, or `CustomDisturbance` | |
| A measured disturbance | `MeasuredDisturbance`, its inputs `NM` in every family | |
| Where the spare joints of an arm belong | `Posture{.joints, .weights}`, in `SerialArm::inverse` and `follow`, or for each point of a path in the follower's call | |
| Noise | `KalmanNoise{.Q, .R}`, on the linear, the nonlinear, and the error-state filters, with `.Q` alone where each reading brings its R | `Qc`, `ErrorStateKalmanFilterSpec` |
| Where an estimator starts | `InitialEstimate{x0}` and `InitialCovariance{.P0}`, among the options of a design and of a filter built from its model alike | an x0 and a P0 by position |
| An unscented filter's points | `SigmaPoints{.alpha, .beta, .kappa}`, an option of the filter, read with `sigma_points()` | `UnscentedSpec`, `params()` |
| A filter on the reading, in the loop | `MeasurementFilter{filter design}` | |
| The fade after `track` | `Handover` | |
| Margins a design must have | `Require` | |
| Weights from tolerances | `BrysonWeights`, on `mpc` too: `.x_max` or `.y_max`, `.u_max`, and on `mpc` `.du_max`; one left out weighs nothing (#702) | `MPCBrysonWeights` |
| Weights on the setpoint | `SetpointWeights`: a PID's `.b` and `.c`, and on an LQ law with integrators `.b`, the share of y_ref's feedforward | `IntegralAction::reference_weight` |
| The iterations a tick may take | `QPIterations{.max_iterations}`, the result's `max_iterations`, and `last_iterations()` for the last tick's | `.budget`, `max_qp_iterations` |
| An outlier gate | `InnovationGate`, the update's argument after the reading and its R; on a law and on an MHE an option of its design, which every reading passes, with `update(m, gate)` for one reading (#590, #549) | |
| How readily a limit gives | `softness`, each end by its name (`{.lower = {0.0}, .upper = {0.0}}`, #823), on `OutputLimits`, `StateLimits`, and `CoupledLimits` | `softness` as a width (`DeadZone`'s is `step_width`) |
| **Run time** | | |
| What the last update did | `last_status()`, an `UpdateStatus`: `ok`, `refused`, or `rejected`, on the filters and the laws that run on one | a status enum per family |
| A reading or an argument that is not finite | A law's tick does not check its arguments: that is the application's job, as the guide says. A filter refuses a reading that is not finite (#187), and time still propagates: the filter predicts, the delay states move on, and an LQGI's integrators hold on a reading its filter refused (#705) | a check of the tick's arguments in a law |
| Whether it can run | `valid()` | |
| Limits | `set_limits(opts...)` with the design's options, the kinds left out kept, false and nothing changed when refused; a getter per kind, `actuator_limits()` (#701; `design/detail/limit_options.hpp`). What an MPC's or an MHE's option holds beside its ends (a list, a softness, rows) is the design's, and another is refused. | a public limits struct per law |
| Gains | `gains()`, `set_gains(g)`, and `set_gains(res)` for a redesign | |
| A part for each channel of a law with several | `design::per_channel(a, b, …)`, in the slot that takes one part on a law with one: a filter of `series` or `prefilter`, an `ActuatorCurve` or a `DeadZone` of `actuator_map`. `design::Through{}` for a channel without one, and a `Matrix` for a gain between channels (#809) | a list of its own per operator, one part spread over every channel |
| The plant, for a law that designs itself again | `design::adaptive(plant, design_at)`, whose law's `set_plant(plant)` is `set_gains(design_at(plant))`, false and nothing changed when refused (#458). A nonlinear MPC holds the plant itself, and its `set_plant(model)` takes another | a `set_plant` per family |
| A plant's parameters, estimated | A function from the parameters to the model, the one `design::adaptive` designs on, in `design::parameter_estimator(model, nominal, Ts, noise)`, whose `parameters()` go to `set_plant`. How fast they drift is `ParameterWalk{.walk}` (#813), and a load beside them is an `InputDisturbance{.walk}`, as on every filter (#816) | an augmented model by hand |
| When an estimate reaches the law | `AdaptationGate`, called once a period, with an `AdaptationGateSpec`: `.max_step` in each parameter's units, `.min_confidence`, a `.settled_count` of evaluations, and shares (`.settled_share`, `.worthwhile_share`) of the larger of a parameter and its `.size` (#817) | rules counted by hand beside the gate |
| A filter's noise | `process_noise()` and `set_process_noise(Q)`, `measurement_noise()` and `set_measurement_noise(R)`, in the units the filter was given them, false and nothing changed when refused | `process_noise_density()`, `process_noise_covariance()`, `measurement_noise_covariance()` |
| The input applied | `back_calculate(u_sat, u_ff = {})`, and `track(u, …)` while another source drives the plant | |
| The last command | `last_command()` (#590) | `applied()` |
| Whether a limit holds the last command | `saturated()`, a bool, about what `last_command()` reads (#590). A law with a move limit keeps a flag for it, a word at most, and an LQR that keeps no command has none | a comparison of the command with `actuator_limits()` |
| Whether a converter's map could not apply a command | `.clipped` in the map's output, beside its `.duties` (#468) | `is_clipped` |
| The voltage a converter's map applied | `.v_sat` in the map's output, clipped or not, which a law's `back_calculate` takes every tick (#469) | |
| Where a converter's model rests | `rest_point(v_out)`, a `design::OperatingPoint` for `design::linearize` (#469) | |
| The integral's share of the command | `i_term()`, in u's units, an entry per input, on a PID and on an LQ law with integrators (#590) | `−K_ξ·ξ` by hand |
| The period | `sample_time()` (#590) | |
| The point | `operating_point()`, and `set_operating_point(op)`, false and nothing changed when refused | |
| A law's filter | `.estimator`, in the design's result and on the law | a result's `.observer` |
| A design's result as an argument | `result` | `design`, which hides the namespace, and `res` |
| An estimator's or a filter's state | `reset()`, `reset(x0)`, `reset(x0, P0)`, and `set_state(x)`, false and nothing changed when refused (#589) | a setter that returns nothing |
| The disturbance estimate | `disturbance_estimate()`, in the input's units, a number for one disturbance (#587) | |
| **Names and units** | | |
| A frequency | `frequency`, in Hz (#663) | a `_hz` suffix, a `frequency` in rad/s |
| A gate driver's dead time | `DeadTime`, the `.dead_time` of every inverter and bridge, off where left out (#470) | |
| A PWM's frequency | `pwm_frequency`, in Hz, on a `power::DeadTime` and a `power::FETLossModel` (#468) | `f_sw` |
| A motor shaft's speed and angle | `speed`, in turns/s, and `position`, in turns: a `TurnPhase` on one turn, a `MultiTurn` over many. rad/s only inside the motor pack, as an `omega…`. An arm's joints and a trajectory stay in rad and rad/s (#472) | `omega_mech`, `omega_rad` |
| A motor's electrical angle and frequency | A `TurnPhase`, `shaft.electrical(pole_pairs)`, and a `frequency` in Hz, as `slip_frequency` (#472) | a slip or an electrical speed in rad/s |
| How fast a flux observer pulls its flux to the known length | `flux_bandwidth`, in rad/s. The loop that follows the flux's angle is a pair of poles, `omega_n` and `damping_ratio` (#473) | |
| A motor's nameplate | SI, as datasheets give it: `R`, `L`, `lambda`, `Kt`, `J`, and `B`, whose comments say what a speed-related one is per (#472) | |
| Where a model rests | `rest_point(…)`, a `design::OperatingPoint` for `design::linearize`: of the speed for a motor | |
| The voltage and the current that a drive has | `motor::DriveLimit{.v_max, .i_max}`, in a motor's `current_reference` and `peak_torque` (#472) | |
| A rate in rad/s | `bandwidth`, `crossover`, or `omega…` (#663) | `wc`, `w0`, `wo`, `natural_frequency` |
| A pair of poles | `omega_n`, in rad/s, and `damping_ratio`; where every pole is at one place, a `bandwidth` | `omega`, `zeta`, `damping` |
| A filter's corner | `cutoff`, in Hz; beside a rate in rad/s of the same spec, `highpass_omega` and `lowpass_omega` | `corner`, `hp_omega`, `lp_omega` |
| A phase | `phase…`, in degrees: `phase_margin`, `phase_boost`, `demodulation_phase` | a `_deg` or `_rad` suffix, `phase_max`, `demod_phase` |
| What a design is given | `FooSpec`, and a host simulation's settings `FooOptions` (#663). A `FooGains` is what a runtime holds, which `gains()` and `set_gains(g)` pass, also where the design takes it as it is (`PIDGains`, `SMCGains`). A runtime that holds its spec as given passes that, a `FooSpec` (`PLLSpec`, `DOBSpec`) | `FooConfig`, `ADRCGains`, `ESOGains` |
| A loop's margins | `gain_margin_db`, `phase_margin`, `delay_margin`: read off the loop, or asked for with `Require` | `gain_margin` as a factor on the gains (`STSMCSpec`'s is `gain_factor`) |
| The time units of a number the user gives | A limit is the hardware's, in SI on every plant: a rate per second on a discrete plant too (`ActuatorRateLimits`, a `CoupledLimits` row on the moves, #717). A weight or a noise follows the model's time domain: per second on a continuous plant (a density for `KalmanNoise::Q`), per step on a discrete one, as x⁺ = Ax + Bu is. `KalmanNoise::R` is each reading's variance on both | a limit per step |

### Designs and laws

`design::fn(...) → Result { gains, success, .as<U>() } → Runtime.tick(...)` is the ladder; plant builders and host sim are not on it. [docs/architecture.md](docs/architecture.md) gives each rule's context.

- The trailing pack is the one spelling: no options or config struct.
- A new option is a new type in `damp::design` that names its kind, `using option_kind = design::kind::…;`, and a new kind is a tag in `design/options.hpp`. Every option is `design::`, wherever else it is taken (`discretize`, a runtime): `make option-table-check` fails on one outside.
- What the gain does not depend on is an option, not a weight.
- A limit option's ends are `.lower` and `.upper`, given by name alone (its first member is a `detail::NamedEnds`, #825), a box inside another option is `.limits`, and a list of indices is a C array. A planned move's limits are the exception: each is a magnitude, `.max`, the same in both directions, as a `DecelerationLimit` goes by the speed falling and not by the acceleration's sign (#706).
- A field with one entry per input, state, or output takes a bare number for one entry, and a braced list for several: its guides are written with `design/detail/field.hpp`, on every option type whose fields' positions tell them apart.
- A new design has two overloads, `fn(sys, …, opts...)` and `fn(plant, Ts, …, opts...)`.
- A new design lists the kinds it takes once, `using fn_options = option_set<kind::…>;`: `tests/test_option_table.cpp` pins it, and `make option-table` rewrites the matrices. Kinds that exclude each other are listed as `one_of<kind::A, kind::B>`, and a kind that needs another as `needs<kind::A, kind::B>`, never as a check in the design; a new relation gets its message in `refuse_together` or `refuse_unmet`. A runtime built from its model takes options in its constructor and lists them the same way, `<runtime>_options` in `damp::detail`, with a line in `RUNTIMES` of `tools/option_table.py`.
- A spec after the plant (and `Ts`) names its type: the design lists the kinds its slot takes once, `using fn_spec = spec_set<kind::…>;`, pinned in the same test, and bare braces reach the slot as `detail::Unspelled`, refused with the slot's message.
- A new refusal, a `static_assert` a caller can reach, is tested twice (#108):
  - its condition is a named predicate the `static_assert` reads (`target_holdable`, `invariant_set_horizon`, `law_admissible`), which `tests/test_refusals.cpp` checks on the combinations that decide it;
  - each kind of refusal has a case in `checks/refusals/`, one misuse per file: its first line is `// expect-error: <text of the message>` (a second `// only-on: clang` for a misuse only clang refuses), and with `-DFIXED` the file compiles, so the case cannot pass on another error. `tools/refusal_check.sh` runs each with the build's compiler under `make`, and with clang under `make clang-tests`. The site's page Errors shows each case to users: its message, the comment that says what is wrong, and the code both ways;
  - a message changed on purpose changes its case's line. A case per kind, not per combination: the predicates' tests cover the combinations.
- A new law gets the whole contract, which `tests/test_contract.cpp` checks on every SISO runtime (`SISOLaw`):
  - every limit it clamps into is a design option;
  - its memory holds against its clamp and against one reported with `back_calculate`;
  - `set_limits` refuses a limit that is not a box (false, nothing changed);
  - it tests none of its arguments for NaN or ±Inf, which is the application's job (docs/guide.md, "Tick"); a state filter tests its own reading;
  - time goes on through a reading it refuses, a law's filter's or one flagged as not valid: the filter predicts, the delay states and a dither move, and only what would read it, such as an integrator, holds (`tests/test_law_bad_reading.cpp`);
  - gains a user retunes go through `gains()` / `set_gains(g)`, and a redesign through `set_gains(res)`, on `detail::install_redesign`.
- A new estimator, or a new option of one, gets the whole estimator contract, which `tests/test_estimator_contract.cpp` checks on every store and every pair of options: a row in its family's table, or a family of its own (the start, `reset()`, `reset(x0)`, `set_operating_point`, `set_gains(res)`, a scalar conversion, a NaN reading, the stores' agreement, and pay for use).
- A new public `design::` or `mat::` function has a test that constant-evaluates it, by its own name and against a known value, in the suite that tests it: `make constexpr-check` fails on one without. A new law or estimator ticks under constant evaluation as well: a row in `tests/test_contract.cpp` or `tests/test_estimator_contract.cpp` (`ticks_at_compile_time`), or a `static_assert` over a few ticks in its own suite.
- A move limit is multiplied by the period where the limit or the period is set, never on a fixed-rate tick.
- A count is the number it says: 0 never stands for "every" or "a default". A count that cannot be 0 refuses it (`invalid_parameter`, or `success` false on a simulation), and one where 0 is a real number (`LimitCycle::warmup`) keeps it.
- An option a design leaves out costs its `Law` no code and no RAM: `checks/pay_for_use.cpp` fails `make` where it costs code, and the tests, comparing sizes as relations and never byte counts, where it costs RAM (#274).
- Every product with a matrix of a `constexpr` design's `Law` goes through `detail::sparse_mul`. A new runtime with a matrix gets the three stores through it: dense members, and one `Store<Res, T, Where>` template whose matrices are `detail::OnDesign<kM, Where>`, `Where` a `detail::Storage` (the nonzeros as `members` or as `constants` of the type).
- A value a store holds as a member or as a constant of the type is a slot the store names, as it names a matrix's store: `detail::HeldValue` or `detail::TypeConstant`, read with `value()`. The code that reads it does not branch on `Store::constant`; a choice of code on it is made at compile time on the slot's `constant`.
- An LQ law's runtime, `StateFeedbackCore`, composes parts, each a dimension of its own with its members and its functions (`detail::LqIntegrators`). A new option of an LQ law is a part, or goes into one, never new `if constexpr` arms through the core. The core takes its sizes as one `LQShape`, and a filter its sizes as one `ObserverShape`: a new size or part is a field of the shape, never a new template parameter ([docs/design/runtime_shapes.md](docs/design/runtime_shapes.md)).
- `Law` is written once, in `damp/law.hpp`. A family registers its result with a `detail::law_family` specialization and writes no `Law` of its own (`detail/law_family.hpp`):
  - a family of matrices names its runtime on each store, `dense`, `tunable`, and `constant`;
  - a family of scalar gains derives from `detail::gain_set_family` and gives `runtime<Res, T, Gains>` and the checked `gain_set<Res, T>()` on the design's structure, which its runtime reads through the store, `k_->Kp`;
  - `Law` hands the family the design under a name that holds its type and its numbers (`detail::named`), so that g++ 14 gives two files' `kRes` two names (#774). A new public template on a user's `const auto&` does the same, as `PatternMatrix` and `ConstMatrix` do, and gets a line in `checks/law_twins/`, with each new family.

### Operating points

A runtime about a point works in deviations inside, and the user sees none of them. [docs/architecture.md](docs/architecture.md#operating-point) gives the frames and the reasons; `tests/test_operating_point_design.cpp` (the LQ laws and the filters), `tests/test_operating_point_qp.cpp` (MPC), `tests/test_operating_point_mhe.cpp` (MHE), and `tests/test_operating_point_inverse.cpp` (model inverses and linearizations) check each rule against the hand-offset design, the same design without the point ticked on the deviations.

- A law or an estimator about a point is absolute at every boundary:
  - in: readings, inputs, references, a planned trajectory, `reset(x0)`, and `set_state(x)`;
  - out: the command, `last_command()`, `state()`, `step()`'s return and every estimate;
  - limits: in the design's options, the getters, and `set_limits(…)` alike. One the tick reads as a deviation is shifted where the limit or the point is set (`detail::bounds_less`, `detail::demand_box_about`), never on the tick.
- `set_operating_point(op)` takes the plant's point, the `design::OperatingPoint` the design took, on every runtime:
  - `.x` and `.u` left out are 0, and `.y` left out does not compile on a runtime that reads it (a filter's readings, y_ref in y's units, output limits);
  - a runtime whose model holds more than the plant (delay states, a measured disturbance's input) places the point on it itself (`detail::filter_point`), and `operating_point()` returns the plant's point. A filter's type names the plant its point is of (its `ObserverShape`'s `.nxp`, `.nup`, and `.nidp`, read as a `detail::PointPlant`), so a point of another size does not compile;
  - the estimate and the limits stay where they are, and a point with an entry that is not finite is refused (false, nothing changed);
  - a model inverse's type names its plant (`detail::InversePlant`), and its point is placed as its design places it; `set_gains(res)` also installs a redesign's point.
- A law of two points, a cascade's, has no `set_operating_point`: each of its laws takes its own, `inner()` the plant's and `outer()` the closed loop's. Its `operating_point()` is the inner law's, which its command is about.
- The stored deviation has one internal name, `at_command()`, private to the filter, which a law reads in place through `detail::Access` (`detail/access.hpp`). No tick takes an estimate to absolute units and back: the point is added only where a value is read out.
- A difference from the point (y − y_op, u − u_op, y_ref − y_op, x_ref − x_op) is formed once and goes through `detail::formed` before anything is subtracted from it or multiplies it. A sum with the point is not a cancellation and needs no fence.
- Nothing is formed absolute and then taken back to a deviation, with or without fast-math:
  - a target is its move from the point, `SteadyStateTarget::shift` with y_ref − y_op, never `target_y_ref·y_ref + offset` less the point;
  - a disturbance model's anchor is that move, which the filter holds as it is (`SteadyStateTarget::anchor`, through the observer's private `anchor_from_point`);
  - a map that would multiply a value of the point's size runs on the difference: a model inverse's B⁺(A − I) on x* − x_op, its X_h and U_h on y* − y_op.
- A law or a filter about a point holds it as a rest point, so a design on a linearization refuses a point that is not one (`DesignStatus::not_at_rest`):
  - `design::linearize` succeeds at any point and keeps the model's ẋ there, `LinearizationResult::drift`;
  - `model_status` (`design/plant_model.hpp`) checks it for every design on a `PlantModel`, against a tolerance relative to ẋ's terms (`LinearizationResult::at_rest`, twice `design::trim`'s certificate), or the absolute one a `design::RestTolerance` given to `linearize` states where that is larger; trim takes the same option, used as given, so a point it certified is at rest;
  - a `StateSpace` with an `OperatingPoint` option has no model to ask. The caller states that it is the deviation's model about that point.
- A design without a point pays nothing: the type it had, no storage, the same tick. A point is there only where the user named one: `design::linearize` without an `OperatingPoint` is about none (`LinearizationResult::about_point`).
- A new law or estimator that takes a point gets a float test at a far point (`kFar`, x_op = 4096) against the hand-offset design, to a few ulps:
  - every reading, input, and reference goes through `handed_over()` (a volatile), as a sensor's would. A test that forms y_op + δy where the compiler sees it lets fast-math cancel the point for free, and hides the bug or invents one in the hand design;
  - the runner builds it at `-O3 -ffast-math`. Check it at `-O2` and at `-O3 -ffast-math -march=x86-64-v3` too.

### Naming

- Descriptive English primary names (`design::state_feedback`); MATLAB-style aliases
  (`matlab::dlqr`) call through.
- Results: `FooResult`. Runtime ticks: short `PascalCase` (`LQR`, `PIDController`).
- A `frequency` is in Hz, always, and has no `_hz`. A quantity in rad/s is a `bandwidth`, a `crossover`, or an `omega…`. A natural frequency beside a damping ratio is `omega_n`, in rad/s, and the ratio `damping_ratio`; where every pole is at one place, as on an ESO, an ADRC, or an encoder tracker, it is a `bandwidth`. A filter's corner is its `cutoff`, in Hz. One name has one meaning, and an old name gets no alias. Symbols in formulas and prose stay (ω₀, ω_c).
- A phase is in degrees, always, and has no `_deg`: a margin, a boost, a Bode point, a tone's start. The conversion to radians is done once, in the design or where the runtime sets it, never on the tick. An angle is in radians: a joint's, an attitude, and the angle a running tone is at, which goes into a sine (`Goertzel::phase()`, `SOGIFLL::phase()`), or it is a `TurnPhase`, as a PLL's. A motor's shaft is the exception: its speed is a `speed` in turns/s and its angle is in turns, at every call of the motor pack, and the conversion to rad/s is inside the model, under an `omega…` name.
- What a design or a runtime is given is a `FooSpec`, never a `FooConfig`, and never a `FooGains` unless a runtime holds it; a host simulation's settings are `FooOptions`.

### Code style

- `constexpr`-first for design; runtime = light mat-vec / scalar.
- **Solve, don’t invert** — `mat::solve` / `cholesky_solve` / `lu_solve`.
- Prefer ZOH (`discretize`) over a hand-rolled Euler step when an LTI model exists.
- Braces always on `if`/`for`/`while`. ~One-screen functions (~50 lines).
- A trailing `///<` is for a short declaration in a table of its kind, each group of related ones set apart by a blank line and aligned on its own: a declaration too long for its neighbours' table stands alone, its comment above it (`/** @brief … */`), so it pushes no other comment to the right.
  - A `///<` says what the declaration is in one line, about 140 characters at most: more goes in a `@brief` above it, or in the type's body.
  - A line of code past about 180 columns is broken, or names its inner type with an alias first.
- A class reads in sections: its preamble (sizes, aliases, checks, nested types), its members in one block, its public functions grouped by what they serve, then its private helpers in the same order. A section or a group of functions opens with a banner, `// ---- name ` padded with `-` to 92 columns; a group of declarations inside one, such as a preamble's sizes, is named by a lowercase comment above it (`// the sizes`). A class that reads on a screen or two needs neither.
- A quantity has one name across the library ([One thing, one spelling](#one-thing-one-spelling)), and inside a family too: the result, the runtime, its core, and its parts all call the measured-disturbance inputs `NM`, and no local name means something else there.
- A constant that names a condition is used wherever the condition is tested (`kIntegral`, not `NI > 0` beside it).
- A specialization that repeats its primary's fields repeats their comments too: keep them identical, or put the shared fields in one base.
- No `bool` template parameter: `HeldObserver<…, true, false>` says nothing where it is read. What a store or a result holds beyond its base is one parameter of a parts enum, an enum class whose values are bits, marked with `detail::is_parts` and combined with `|`, `has()`, and `part_if()` (`detail/parts.hpp`, as `ObserverParts`); a choice between two behaviors is a two-valued enum class named for the choice. `make template-bool-check` fails on one, `detail::maybe` aside.
- A function on a linear model takes `template<StateSpaceModel Sys> f(const Sys& sys)`, or `SISOModel Sys`, never a `StateSpace`'s six sizes: its body reads `Sys::states`, `Sys::inputs`, `Sys::outputs`, and `Sys::scalar`. A parameter the caller gives comes first, `template<size_t NR, StateSpaceModel Sys>`. A result that holds the model takes its type, `DiscretizationResult<Sys>`. The sizes stay where a signature ties several matrices to them (`matlab::lqg`).
- No `.template` on a call: in a template, write `mat::block<R, C>(m, r, c)`, `damp::as<U>(x)`, `mat::segment<N>(v, i)`, `mat::head<N>`, `mat::tail<N>`, `mat::reshape<R, C>`, `mat::at<R, C>`, and `mat::set_block<R, C>(m, b)` (`matrix/core.hpp`), and `trajectory::eval_jet<N>(profile, t)`, always qualified: most types have a member `as`, which hides an unqualified one. The matrix types' own members and a `requires` probe keep the member call.
- Templated literals: `T{1}` / `T{0.5}`; non-dyadic decimals
  `static_cast<T>(0.98)`.
- A literal names no size: a `ColVec` is written flat, `ColVec{a, b}` and `ColVec{x}`, a `Matrix` by rows, `Matrix{{a}, {b}}`, and both deduce their size and scalar from the entries (integers give double).
  - A literal gives every entry, its shape checked at compile time; nothing is zero-filled (set a few entries on `Matrix<R, C>{}`).
  - The size stays for entries of mixed types, a scalar other than the entries' (`Matrix<2, 2, float>{{1.0, 0.0}, {0.0, 1.0}}`), and where CTAD does not reach: a non-static member, a parameter, a return type, a template argument.
  - Braces around each entry of a `ColVec` draw clang's `-Wbraced-scalar-init`.
- Tolerances: scale `eps<T>()` to the data (size and magnitude) so results don't
  depend on units; `default_tol<T>()` only for convergence of an
  already-relative quantity. Always `damp::` math and backed aliases in
  `inc/damp` and tests (tests may use `std::` math as an oracle only). That
  includes traits, limits, and concepts (`damp::is_same_v`, `damp::numeric_limits`,
  `damp::floating_point`): `make nostd-check` builds the core with no C++ standard
  headers. New names go in both branches of `backend.hpp`. No structured bindings
  on `damp::tuple`; use `damp::get`.
- No virtuals, heap, exceptions, or global mutable state in core.
- Before 1.0, no backwards-compat burden: clarity over API stability. From 1.0, [docs/stability.md](docs/stability.md) says what may change in which release: the core, the motion pack, and the host tools keep their API within a major version, and motor control is not covered yet.
- **`detail` namespaces:** an internal lives in the `detail` of the namespace whose code calls it: `damp::detail` for the runtimes and systems, `design::detail` for the designs, `mat::detail`, `sim::detail` and so on. No one-off `foo_detail` namespaces.
  - A helper both sides call stays in `damp::detail`, and the other side's `detail` names it with one using-declaration in the header that defines it, as `status.hpp` does `refused`. So does a helper of `systems/`, `math/`, or `toolbox/` that only designs call.
  - A check a runtime's `set_gains` or `set_limits` shares with its design is one both sides call (`pid_gain_set`, `mhe_box_bounds`, `dob_rates`).
  - A lower layer's `detail` may be called from the layers above it, never from beside or below, and `design::detail` never from a runtime.
  - `make` checks it, and `tools/detail_namespace_check.py` spells out every rule and the layers' order.
- **Headers:** a name users spell is in a public header, and `detail/` holds `detail::` only.
  - A public header exports (`// IWYU pragma: export`) what its users name to call and deploy it: `Law` (`law.hpp`, through the header that registers the design), its configs and results, and the option types only its designs take (`KalmanNoise`, the disturbance models).
  - Vocabulary types (`Matrix`, `StateSpace`, `Bounds`, `InputDelay`) are the user's own includes, or come with `control.hpp`, which exports every public header, `backend.hpp`, and `math/math.hpp`.
  - A part of an umbrella (`matrix/core.hpp`, …) says `// IWYU pragma: private, include "damp/matrix/matrix.hpp"`, and every `detail/` header says `// IWYU pragma: private`.
  - `matrix/matrix.hpp` is the matrix type: its nine parts (`core`, `colvec`, `rowvec`, `block`, `views`, `concat`, `const_matrix`, `pattern_matrix`, `matrix_traits`) are private to it. The linear algebra is six public modules (`decomposition`, `solve`, `eigen`, `svd`, `functions`, `generalized_eigen`), which `matrix/linalg.hpp` exports with `matrix.hpp`. A library header that calls linear algebra includes the module it calls, not `linalg.hpp`, which only `control.hpp` exports: a runtime header that needs a solve then reaches no eigensolver.
  - A private header's exports stop at it, so a public header exports the public ones its users name itself (`lqr.hpp` exports `law.hpp`).
  - The examples include `control.hpp` (`workbench.hpp` in a SIL that simulates), and by name only the headers outside it (`motor/`, `trajectory/`, `kinematics/`, `plot_plotly.hpp`). A `detail/` include that `make fix_includes` adds to an example is a missing export.

### Docs (Doxygen)

- Lists take the Oxford comma, in comments, docs, and commit messages: `A, B, and C`.
- Public surfaces need `@brief` (feeds `REFERENCE.md`). `@file` once per header.
- **Math placement**
  - `@brief` / `@param` / `@return` / `@retval` / `@tparam` / `///<` one-liners:
    **Unicode** (α, ω, ≤, Kᵢ, L_g h, [0,1], …) — no `@f$...@f$` on those tags
    (keeps REFERENCE and IDE hovers readable).
  - Detailed description body: LaTeX fine — `@f$...@f$` / `@f[...@f]`.
- **Citations:** primary source on the algorithm with
  `@see "Title" (Author, Year), §…`. Doxygen owns the bibliography — no separate
  reference list in repo prose. Match `@see` style on nearby headers of the same
  family when adding algorithms.
- MATLAB note form: `@note Compare with MATLAB®'s ...`.
- House style: `make doxygen-style-check`. Prefer `///<` for members.
- **Algorithm detail lives in the Doxygen** of the function that implements it: the
  method, its source (`@see`), what it guards against, its limits. Not in the
  CHANGELOG.
- A design call in a Doxygen example or a doc passes the sample time as a named constant, `kTs`, never a bare literal between the plant and the weights.
- An example in a header compiles: `make doc-examples` (`tools/doc_examples.py`) compiles each `@code` block, and takes a name that the block does not declare as the reader's own. An example that needs a plant of other sizes than the usual two states gets it in the script's `GIVEN`, and a block that shows a shape and not code starts with `// sketch`.
- `@brief`, `@param`, `@return`, and `///<` are ASCII or Unicode, never LaTeX in any spelling: clangd shows them in editor hovers.

### Reference pages

`make site` (`tools/gen_site.py`) writes a page per public `design::` function, per option, per spec, and per runtime from the headers, through MrDocs, and a page per group of small blocks (the toolbox, the encoders' decoding). It stops on one its `CATEGORIES` or `BLOCKS` does not place, and `make site-check` fails on any warning it prints (a link, an anchor, or a repository file that does not exist, an id given twice, an option or a spec whose page leaves out a design that takes it). The generator's own logic (which designs take a type, what is a spec, how overloads merge) is tested by `tools/test_gen_site.py` on a small library in MrDocs' XML form, which `make` runs as `make site-test`: a change to that logic adds its case there. `TOPIC_GROUPS` puts each topic in a group, in the order a new user meets them (linear algebra, models, control, estimation, filters, and on), and stops on a topic in none. The sidebar's top level holds only what a topic is for, its main designs: a helper, a conversion, or a variant (`suggest_mpc_horizon`, `to_coeffs`) goes in `MORE`, which folds it under More functions. `SUBLISTS` lists apart, under a heading of its own, what a topic runs on that a reader can also call alone (the QP solvers under MPC). `PLAIN_NAMES` says beside an acronym what it stands for, and `TOPIC_HINTS` beside a topic what it holds where its name alone does not show it (Single-loop control: PID, lead-lag). A topic's or a group's page opens with its overview, the paragraphs and tables of `docs/topics/<slug>.md`, and shows its own example, a walk across its pages that none of them shows: the lines between `// [example]` and `// [end]` of `tests/test_topic_<name>.cpp`, which the test runner compiles and checks; `make site` warns of a topic without one. The search (`search.js`) reads each page's lede and the tables of docs/find_a_tool.md, so a design that users look for by a task or by MATLAB®'s name needs its row there.

AI assistants read `llms.txt` (docs/site/llms.md: the rules for writing Damp code, then a line on each page), `llms-full.txt`, and each page's `.md`. A change to how users call Damp changes the rules there too, and the sample, which `checks/llms_sample.cpp` compiles, and the page API at a glance, docs/site/at_a_glance.md, whose sample is from the same file: its rules, its tick calls, and its units are written by hand, and its `{designs}` and `{options}` are tables that `glance_page` writes from the headers. A design whose result a runtime takes as a template argument, as `Trajectory` does, needs its line in `PLAYERS`. The full lists are the Reference and Reference index pages, `REFERENCE.md` and `REFERENCE_INDEX.md` written by the same script (`tools/gen_reference.py`) from the headers as they are. It reads these, so every one of them follows them:

- **A design's overloads:**
  - `@brief`: one sentence on what that form designs, shown beside the form's call under Description and as the call builder's tooltip on the form.
  - The body: what that form does. The first overload in the header opens with one paragraph on the design as a whole, the page's lede. The lede's first sentence is the design's line in the index and the sidebar's tooltip, so it starts with its verb and says what the design gives (`Designs a notch, which removes a narrow band around one frequency.`), never a formula, a refusal, or a detail of the method.
  - `@param` for each positional argument (the plant, `Ts`, the spec) and one for `opts`: Input arguments, a row each with the argument's type. The type of a spec slot shows as the spec types it takes, each linked to its page. The `opts` text's "in any order, at most one of each kind" is the rule the Options section states, and the row links there.
  - The two forms `fn(sys, …)` and `fn(plant, Ts, …)` show as one, `fn(sys, [Ts,] …)`. Each overload's `@param` says what that overload takes, so an editor's hover is exact: the form without `Ts` a discrete plant (or a continuous one where it designs the gain alone), the form with `Ts` a continuous one. Where the two texts differ, the row shows both, labelled Without `Ts` and With `Ts`. The form with `Ts` says only what `Ts` changes, under "With Ts"; a delay, which only it takes, needs no note saying so: the page says it under the delay.
  - `@tparam` for each template argument the caller spells, shown under Input arguments.
  - `@return`, naming the result with `@ref`: Output arguments, with the result's fields.
  - `@par Options`, then a list with one item per option this design reads its own way, each starting with the option's name in code (`` `IntegralAction`: … ``). Only what differs on this design goes there; what an option means everywhere goes on the option. The note shows under that option on the design's page and on the option's page, its first word capitalized. A paragraph after the list names an option of the design's siblings that it does not take, with why and what to use in its place.
  - `@par Errors`, then a list with one item per status, each starting with it in code (`` `bad_weights`: … ``). The page gives a row to each status and form: a status the first overload lists stands for a later one that leaves it out, and one only a later overload lists is shown as that form's.
  - `@par Algorithm`, and `@see` for the papers (References). An `@see` that opens with a name of Damp's goes under See also instead, its names linked to their pages.
  - What a spec type means (its fields, their units, its time domain) goes on the spec type; the design says only what differs on it.
- **A design function without options** (`design::notch`, `design::minreal`, `design::chirp`) follows the same conventions, without the Options. A `design::` function that is no use to a caller goes in `design::detail` instead of getting a page.
- **A runtime:** a public type with member functions in `controllers/`, `estimation/`, `identification/`, `filters/`, or `design/`. The page links the designs whose result its constructors take, and each of those design pages links back.
  - `@brief`: one sentence in the voice below, with what it runs (`Runs a second-order IIR section, such as a notch or a band-pass.`). The body says how to use it: the tick, its order where it matters, and an `@code` with the design and the tick.
  - Every public constructor and member function has a one-sentence `@brief`, and a `@param` or a `@return` where the name does not say it all. A `@return` gives what comes back, not its type.
  - A table headed `| Member | What it is |` (or with a third column) in the body leads the page's Object functions. A type takes one when its functions come from a `detail` base, which MrDocs does not see, or when its members read better in pairs (`gains(), set_gains(g)`). `make site` warns of a public function with neither a `@brief` nor a row.
  - `@tparam` for each template argument.
- **A block:** a type or a function of `toolbox/`, `encoder/`, or `trajectory/`. Its page shows a header's types and functions (`BLOCKS`), and opens with the header's own `@brief`, under its `@file`.
- **An option type:** a one-sentence `@brief`, its summary line on every design page and its tooltip in the call builder; a body with what it means on every design that takes it, written once; and a `///<` on each field for the user: its meaning, units, and default. A note for maintainers is a `//` comment. Its page shows the body, the type as a call spells it with its fields, and every design that takes it, each with its note.
- **A spec type** (a cost, poles, a gain, a rule, a design's `*Spec` or `*Gains`, the models a PID rule tunes on): as an option type, and its page lists the designs that take it, by the argument it fills. `make site` finds them in the `<design>_spec` lists, `SLOT_TYPES`, and the designs' parameter types, and stops on one `CATEGORIES` does not place.
- **A brief's voice** (a design's, an option's, a spec's, a runtime's, or a block's): a whole sentence that starts with its verb and says what the thing does, in words an engineer uses (`Designs a lead section that adds phase at a crossover, deployed at Ts.`, `Bounds the command u, per input.`, `Models an unmeasured offset on each reading, …`). Its reader is a controls engineer who has not read the code: "the parts a runtime holds", "its shape", and "switched on by an option" say how the code is built, not what the thing is for, and a page few users need says so in its first sentence. It never restates the name it documents, which the page's heading or the button already shows, and never opens with a noun and a colon (`A measured disturbance: a known input …`). `make doxygen-style-check` flags one that does so on any public declaration.
- A formula on lines of its own stands between two blank comment lines, indented by 4, or in `@f[ … @f]`. A numbered list starts at `1.` on the comment's margin.
- MrDocs does not parse Markdown headings in a comment: they come out as plain text. Use `@par`. `make site` carries a Markdown table past it: each row on one line, a `|` in a cell written `\|`.
- MrDocs reads a comment as Markdown, so:
  - an underscore after a non-ASCII letter starts emphasis (`ω_bw … ω_bw`): use `@f$\omega_{bw}@f$` or a plain name;
  - code goes in backticks, each span on one line, with spaces around a `*` in it (`2*Ki` becomes emphasis); a `*` before a non-ASCII subscript (`u*ₖ`) opens emphasis too: write `x^\star` in a body, words in a one-liner;
  - a colon right after `@ref X` is dropped: use backticks there (`make site` reads `@c X` and `@p X` as backticks, which keep it);
  - an `@ref` on a list item's last line takes the next item into it: use backticks there;
  - a pair of `^` makes a superscript of what is between them (`e^{−a} … z^N`): write such a formula in `@f$`;
  - in the first paragraph under a `@par` heading or in a list item, the space before an inline `@f$` is dropped: `make site` puts it back, so write it as usual;
  - a line break inside `[…]` garbles it, and a backslash is dropped even in a code span (write MATLAB's `A \ L` as `mldivide(A, L)`).
- An overload that only refuses a wrong call at compile time starts its `@brief` with "Refuses": it gets no form on the page.

### CHANGELOG and release notes

- docs/releasing.md lists everything a release updates, in order, and `make release-status` shows which places are behind. A new place that shows the version, or that users get Damp from, goes in both.
- CHANGELOG: one line per entry, one or two sentences: what changed and what it
  means for a user, at most one number. Mechanism, measurements, and citations go
  in the Doxygen and the commit message.
- GitHub release notes are shorter still: a summary line, one line per
  user-visible change, and a link to the CHANGELOG.
- Credit the published method, never "as LAPACK does": that reads as copied code.

### Examples (design-is-deploy)

Example folders: deploy header + sketch + host SIL + derivation. Gold:
`examples/control/cart_pole/`. SIL must **call** the flashable tick — never
re-derive the cascade “for the sim.” A SIL checks what it prints: it returns
nonzero when a result leaves its band (`FAIL:` and the claim), so `make` fails
on a change in behavior, not only on a crash.

### Numerical / `-ffast-math`

Host tests and PIO target smoke use `-ffast-math`. Design `constexpr` stays
abstract IEEE; runtime hardens around fast-math (`damp::isfinite` is bit-pattern
based; no fragile cancellations; no ±Inf sentinels).

A guard that refuses a floating-point value tests it with `damp::isfinite`,
`damp::finite_positive`, or `damp::finite_non_negative`, never with a comparison
alone (`!(x > 0)`, `x <= 0`, `!(lo <= hi)`, `x != x`, `std::isnan`): under
`-ffinite-math-only` a comparison on a NaN may come out either way (g++ `-O3`
folds `!(x > 0)` to `x <= 0`, and x86 reads `NaN == 0` as true). A value that
must be finite refuses +Inf too; unbounded is `numeric_limits::max()`. A test of
a guard builds its NaN from bits at run time (through a volatile), as
`tests/test_nan_guards.cpp` does.

The same code must also hold where multiply-adds fuse (Cortex-M4F/M7, x86-64-v3) and under GCC 15, which folds more of fast-math. Two rules follow. A decision never waits for a cancellation to round to exactly 0: test the operands, or a tolerance scaled to them. A test never expects two inlined copies of the same formula to agree bit for bit: compare to a few ulps of the operands (`damp::test::within_ulps`, `tests/ulps.hpp`). Check a change with `-march=x86-64-v3` on the host.

A runtime that corrects its estimate with an innovation formed from it (a filter's measurement update, a PLL's phase detector, a quadrature generator's error, a tracker's or RLS's residual) runs it through `detail::correct_estimate` (`estimation/detail/estimate.hpp`), which forms the innovation and adds the correction on one stored x̂; its Doxygen lists the users. Under fast-math the compiler may otherwise carry x̂ twice, correct one copy from the other's innovation, and leave the second to the open-loop model: on an unstable plant it diverges (#174). No test of behavior catches a missing fence, so `make` looks for it in the generated code (`tools/fence_check.py`), from g++ and clang for a Cortex-M7 and for x86-64-v3, and `make codegen-release-check` in TI's compilers' for a Cortex-R5F and a C29: a new such runtime adds its update to `checks/fence/fence.cpp`, as `tick__<name>`, or `tick__<name>__2` where the tick runs two fenced updates (its own and its Kalman filter's): the check asks for that many different ones.

### Safety profile

Inspired by MISRA C++, AUTOSAR C++14, JSF AV C++, and the C++ Core Guidelines;
not a compliance target. Core = everything reachable from `damp/control.hpp`.
Host headers (`analysis/`, `simulation/`, `matlab.hpp`, `workbench.hpp`) are
exempt.

**Enforced by the build** — keep it that way: `-fno-exceptions -fno-rtti` in
`checks/`; the `Tuprules.lua` warning set (conversions, double promotion, casts,
fallthrough, shadowing); clang-tidy.

**Runtime ticks** (`control()`, `update()`, `step()`, …)

- No allocation, no exceptions, no recursion, no unbounded loops.
- Bounded worst-case time: every loop bound is a template size or a fixed cap.
- No undefined behavior: no signed overflow, no out-of-range float→int casts, no
  out-of-bounds indexing. Guard, or use unsigned/modular arithmetic.

**Design functions**

- Iterative solvers carry an iteration cap and report non-convergence through
  `success` / `optional`. Never return an unconverged value as a success.
- Certify outputs where a cheap check exists (residual, closed-loop stability).
- Tolerances are relative to the data (scaled `eps<T>()`); no absolute literals.

**Types and initialization**

- Every member has a default member initializer.
  - A field the user must give, for which no value can stand in when left out (`KalmanNoise`'s `.Q` and `.R`: zero is a legal covariance), has one that refuses at compile time where it is used (`design::detail::required_noise`), so braces that leave it out do not compile. A field with no entries stays optional.
- `detail::unfilled` skips `Matrix`'s run-time zero-fill. Use it only for a result whose
  every entry is written before it is read; constant evaluation still starts from zeros.
- Single-argument constructors are `explicit`, except documented
  assign-from-design constructors.
- A runtime constructed from a design result refuses a failed one when
  constant-evaluated: `refuse_failed_design(result.status)` names the cause.
  `static constinit LQR law{res};` then needs no separate
  `static_assert(res.success)`, and `Law<kRes, T>` of a `constexpr` design
  refuses one wherever it is declared.
- No virtuals, no RTTI, no type erasure on the product path.

**Annotations — only where they carry meaning**

- `constexpr` wherever possible. `[[nodiscard]]` goes on the type where it can: the
  Result structs (`struct [[nodiscard]] FooResult`), `Matrix`, `ColVec`, `RowVec`, and
  the status enums (`enum class [[nodiscard]] DesignStatus`), and a function returning
  one carries none of its own. A function returning `bool`, a scalar, an `optional`, a
  reference, or another unmarked type keeps `[[nodiscard]]`.
- `noexcept` on user-declared move operations and `swap`. Elsewhere optional:
  `-fno-exceptions` is the guarantee.
- No `final` / `override` (there are no virtuals). No trap paths: nothing
  reachable at run time is `[[noreturn]]`.
- No forced inlining (#306): no `always_inline`, `flatten`, or unroll pragma in
  `inc/`. A pack fold carries a design's structure (masked gains, `PatternMatrix`,
  `ConstMatrix`) in a function template whose parameters are the data, never a
  capturing lambda; a dense loop is a loop, past the 16 entries an entry-wise
  operation writes at constant indices (`detail::kConstantIndexEntries`).

### Scope

Controls / DSP lane only. Generic embedded containers →
[ETL](https://www.etlcpp.com) (`libs/etl`), not reimplemented here.

**Backends:** `damp_profile.hpp` maps `array`/`optional`/… to `std::` or `etl::`.
The one ETL-shaped type Damp owns is `damp::optional` under `ETL_NO_STL`, because
`etl::optional` of anything but a fundamental type is not constexpr there.
Host workbench may use vector/string; plotlypp for plots.

### What not to do

- Runtime polymorphism / type erasure on the product path
- Heap in embeddable core
- Exceptions for control flow
- Config macros instead of templates/args
- Inventing ETL-shaped utilities

## Third-party (host)

| Lib | Role |
| --- | ---- |
| fmt | tests / examples |
| nlohmann/json | tests / examples |
| plotlypp | plotting |
| etl | freestanding / embedded companion |
| expected.hpp | available; not core default yet |
| doctest | tests |
