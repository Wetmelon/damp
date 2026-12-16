# Migrating to 0.5

Some of the 0.5 API breaks. This page lists the old spelling and the new one, by topic. The [CHANGELOG](../CHANGELOG.md) has every entry; [design_calls.md](design_calls.md) has each design's options. From 0.3, start with [migrating_0.4.md](migrating_0.4.md).

## The spec names its type

A design's spec, the argument after the plant and `Ts`, names its type, one of the kinds its slot takes, with no default ([#343](https://github.com/Wetmelon/damp/issues/343)). Bare braces in its place don't compile, and the message names the kinds. The spec still takes its sizes and scalar from its fields, so it names no size, and the design converts the scalar to the plant's. The costs are named for what they are. A design that takes its spec first, before `Ts` (`design::dob({.bandwidth = 50.0}, kTs)`, `adrc`, `pr` and the like), keeps its bare braces.

| 0.4 | 0.5 |
| --- | --- |
| `design::state_feedback(plant, kTs, {.Q = Q, .R = R}, opts...)` | `design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, opts...)` |
| `design::LQRWeights{.Q, .R, .N}`, `LQRWeights<NX, NU, T>` | `design::LQRCost{.Q, .R, .N}`, `LQRCost<NX, NU, T>`: the same fields, and the type `design::discretize_lqr_cost` returns |
| `design::observer(plant, kTs, {.Q = Qc, .R = R}, opts...)` | `design::observer(plant, kTs, design::KalmanNoise{.Q = Qc, .R = R}, opts...)` |
| `design::observer(plant, kTs, {p1, p2, ...}, opts...)` | `design::observer(plant, kTs, design::ObserverPoles{p1, p2, ...}, opts...)` |
| `design::kalman(plant, kTs, {.Q, .R}, opts...)`, `design::mhe<NH>(plant, kTs, {.Q, .R}, opts...)` | `design::kalman(plant, kTs, design::KalmanNoise{.Q, .R}, opts...)`, and the same for `mhe` |
| A `KalmanNoise` in another scalar than the plant's, refused | converted to the plant's, its sizes still the plant's |
| `design::mpc<NP, NC>(plant, kTs, {.Qy = 1.0, .Rdu = 0.1}, opts...)`, `{}` for the defaults | `design::mpc<NP, NC>(plant, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, opts...)`, `design::MPCCost{}` |
| `design::MPCWeights<NU, NY, T>{.Qy = {1.0}, .Rdu = {0.1}}` | `design::MPCCost{.Qy = 1.0, .Rdu = 0.1}`: no sizes, each weight a `Matrix`, a scalar for one, or left out (`Qy` and `Rdu` the identity, `Ru` zero); a weight in braces doesn't compile |
| `design::TerminalWeight{.Qy = ...}` | `design::TerminalCost{.Qy = ...}` |
| `design::classical_dob<NQ>(plant, kTs, {.q_bandwidth = w}, opts...)` | `design::classical_dob<NQ>(plant, kTs, design::ClassicalDOBSpec{.q_bandwidth = w}, opts...)` |
| `design::pll(f_nom, kTs, {.bandwidth = w, .damping = z}, opts...)` | `design::pll({.frequency = f_nom, .bandwidth = w, .damping = z}, kTs, opts...)` |
| `design::kind::Weights` | `design::kind::GainSpec`, `state_feedback`'s slot; `MPCCost` and `ClassicalDOBSpec` have kinds of their own |

## The operating point

`design::linearize` and `design::relay_test` take their point as a `design::OperatingPoint{.x, .u, .y}`, the point every design about one takes ([#336](https://github.com/Wetmelon/damp/issues/336)). A design given the linearization as its plant runs about the point, in absolute units.

| 0.4 | 0.5 |
| --- | --- |
| `design::linearize(f, h, x_op, u_op)`, `design::linearize(f, h, x_op, u_op, epsilon)` | `design::linearize(f, h, design::OperatingPoint{.x = x_op, .u = u_op})`, and `design::JacobianStep{epsilon}` among the options; with no point, at the origin |
| `lin.x_op`, `lin.u_op`, `lin.y_op` | `lin.operating_point.x`, `.u`, `.y` |
| `design::state_feedback(lin.to_state_space(), …)` with the law ticked on x − x_op and u_op added | `design::state_feedback(lin, …)`: the law takes x and returns u absolute. A point that is not at rest is refused, `DesignStatus::not_at_rest`; `lin.to_state_space()` with an `OperatingPoint` option states the point instead |
| `design::relay_test(spec, kTs, design::OperatingPoint{.setpoint = r, .bias = u_bias})`, `res.operating_point.setpoint`, `.bias` | `design::relay_test(spec, kTs, design::OperatingPoint{.x = {}, .u = {u_bias}, .y = {r}})`, `res.operating_point.y(0)`, `.u(0)` |
| A non-finite point or guess to `linearize` or `trim`: `bad_weights` | `invalid_parameter`, as every design refuses one |

## An estimator's ticks

Every estimator's `predict` and `update` return nothing, and `last_status()` says what the last update did ([#294](https://github.com/Wetmelon/damp/issues/294)). Its `step` returns the estimate it holds.

| 0.4 | 0.5 |
| --- | --- |
| `if (!kf.update(y)) { ... }`, and the same on `ExtendedKalmanFilter`, `UnscentedKalmanFilter`, `MHE`, `RLS`, `DOB`, `EncoderTracker` and `FirstOrderPlantEstimator` | `kf.update(y); if (kf.last_status() != UpdateStatus::ok) { ... }` |
| `(void)kf.update(y);` | `kf.update(y);` |
| `eskf.update_innovation(nu, H, R)`, `nav.update_position(p)` and the other aiding updates, each a `bool` | the same calls, returning nothing; `last_status()` |
| `if (!ins_update_position(eskf, x, p, R)) { ... }`, and `ins_update_velocity`, `_zupt`, `_heading`, `_orientation`, `_pose`, `_pose_heading` | `ins_update_position(eskf, x, p, R); if (eskf.last_status() != UpdateStatus::ok) { ... }`: the ESKF's status; a pose update stops at a refused position as before |
| `T rate = red.update(f);` (`RobustExactDifferentiator`) | `T rate = red.step(f);`, and `red.last_status()` says whether it took the sample: one that is not finite is refused, both estimates held |
| `SinglePhasePLL`, `ThreePhasePLL`, `DsogiPll` and `SogiFll` fed a NaN, which stayed in their state | refused: `last_status()` is `UpdateStatus::refused`, the loop and the front end held; a PLL's phase runs on at its frequency |
| `rls.predict(phi)`, the model's output φᵀθ | `rls.output(phi)` |
| `ComplementaryFilter`, `MadgwickFilter`, `MahonyFilter` and `ESKFOrientationFilter`'s `step(...)`, returning nothing | the same, returning q̂ (`ComplementaryFilter<T, T>` its scalar estimate) |
| `SinglePhasePLL`, `ThreePhasePLL` and `DsogiPll`'s `step(...)`, `SogiFll::step(in)` and `StateVariableFilter::step(u)`, returning nothing | the same, returning θ̂ [rad], f̂ [Hz] and the filtered signals |
| `ParameterDriftMonitor<T> m{fast_alpha, slow_alpha, threshold}`, weights per sample | `ParameterDriftMonitor m{design::parameter_drift_monitor({.fast_time = τ_f, .slow_time = τ_s, .threshold = 3.0}, kTs)}`, time constants in seconds; a weight α is the time constant −Ts / ln(1 − α) |
| `bool drifted = m.update(r);` | `m.update(r); bool drifted = m.drift_detected();` |
| `ParameterDriftMonitor<T> m;`, a monitor on the default weights | not `valid()`, and refuses every update, until it is assigned a design: `m = ParameterDriftMonitor{design::parameter_drift_monitor(spec, kTs)}` |

## An estimator's state is the estimate

Everything a runtime takes or reports is in absolute units, and a deviation it works in is internal ([architecture.md](architecture.md#operating-point)). One 0.4 accessor returned a deviation: the state of a `FixedGainObserver` with a disturbance model, which it stores as a deviation from its anchor. The operating point is new in 0.5, so the rows about one have no 0.4 spelling.

| 0.4 | 0.5 |
| --- | --- |
| `obs.state()`, `obs.step(y, u)` on a filter with a disturbance model (an LQG's or an MPC's `law.estimator`): the stored deviation from the anchor, by const reference | the estimate [x̂; d̂], by value: `state_estimate()`, then `disturbance_estimate()`, the anchor added. Without a disturbance model and without a point it is the estimate by const reference, as it was |
| `obs.set_state(x)`, `obs.set_state(i, v)` on that filter: the stored deviation | the estimate, as `state()` reports it |
| `obs.at_command()`, the stored state by value | the same, by const reference: the one name of the stored deviation, for a law that reads it in place |
| `const ColVec<NX, T>& x = est.step(y, u);` in code generic over `StateEstimator` | `const auto& x = est.step(y, u);` or `ColVec<NX, T> x = …;`: an estimator that stores a deviation returns the estimate by value |
| (new in 0.5) `obs.state()`, `kf.state()`, `step()` and `set_state(x)` about an operating point | absolute, as `state_estimate()`: at rest at the point, `state()` is x_op |
| (new in 0.5) `obs.set_operating_point(op)`, `kf.set_operating_point(op)` | `op` is the plant's point, as a law's takes it: `.x` and `.u` left out are 0, `.y` is required, and the filter places it on a model with delay states itself. `obs.operating_point()` and `kf.operating_point()` return the plant's point |
| (new in 0.5) `design::DemandLimit{.state, .outer, .lower, .upper}` on a design about a point | `.lower` and `.upper` are values of the state, absolute as the law's other limits: on a speed whose point is 0.3, `.lower = 0.1, .upper = 0.5`. `limits()` and `set_limits` read and take the same ends |

## A filter with a reading of its own keeps its innovation

`design::InnovationRecord` is gone: a `FixedGainObserver` (a filter design's `Law<kRes, T>`, `::Tunable` and `::Dense`, and an LQG's or an MPC's `law.estimator`) keeps its last innovation, as `::Dense` did, and `innovation()` compiles on every store ([#295](https://github.com/Wetmelon/damp/issues/295)). `KalmanFilter` (and `Law<kRes, T>::Recursive`) and `ESO` keep theirs too. The EKF, the UKF and the MHE have no `innovation()`: an EKF's or a UKF's readings each bring their own size, and the MHE fits a window, not one reading.

| 0.4 | 0.5 |
| --- | --- |
| `design::kalman(plant, kTs, noise, design::InnovationRecord{})`, and on `observer`, `state_feedback` and `mpc` | `design::kalman(plant, kTs, noise)`: drop the option |
| `ObserverResult::innovation_record`, `design::kind::InnovationRecord` | none |
| (new in 0.5) `kf.innovation()` on `KalmanFilter` and `Law<kRes, T>::Recursive` | the innovation of the last `update(y)` taken, the model's own reading; `update(y, C, R)` and a refused reading leave it |
| (new in 0.5) `eso.innovation()` | y − ŷ of the last reading taken |

## A law with one input returns a number

A `StateFeedback` (LQR, LQI, LQG, LQGI, poles, a `Gain`) or an `MPC` with one input returns its command as a number, as a SISO law does ([#376](https://github.com/Wetmelon/damp/issues/376)). With more inputs nothing changes. u, u_ref and `back_calculate` took a number already, as a `ColVec<1>` does.

| 0.4 | 0.5 |
| --- | --- |
| `write_force(law.step(y_ref, x)(0));` | `write_force(law.step(y_ref, x));` |
| `ColVec<1, float> u = law.step(y_ref, x);`, `auto u = …; u(0)` | `float u = law.step(y_ref, x);`, `auto u = …;` a `float` (a `ColVec<1, float>` still takes it) |
| `law.step(y_ref, y).as<double>()` in a simulation | `static_cast<double>(law.step(y_ref, y))` |
| `law.applied()(0)`, an MPC's `law.input_target()(0)` | `law.applied()`, `law.input_target()` |
| `const ColVec<1, T>& u = law.applied();`, a reference kept across ticks | `T u = law.applied();` each tick: with one input it is a value, and a reference to it is a copy that no longer follows the law |
| `ff.control(x_ref, x_ref_next)(0)` on a `StateFeedforward` | `ff.control(x_ref, x_ref_next)` |
| `gov(u)(0)` on a one-input `ActionGovernor` | `gov(u)`, which also takes the law's number, `gov(law.step(y_ref, x))` |

## An LQG or an MPC with a disturbance model

`OFLQG` and `OFMPC` are gone ([#271](https://github.com/Wetmelon/damp/issues/271)). They were aliases of `StateFeedback` and `MPC` whose only job was to refuse a design without a disturbance model. An LQG or an MPC with a disturbance model is the same runtime under its own name, and `Law<kRes, T>` still picks it.

| 0.4 | 0.5 |
| --- | --- |
| `OFLQG law{res}` | `LQG law{res}`: `LQG` takes a filter with or without a disturbance model |
| `OFLQG<NX, NU, NY, NZ, T, Est, Store, NID, NM, NDU, HO, NYP>` | `LQG<NX, NU, NY, T, Est, NZ, Store, NID, NM, NDU, HO, NYP>`: `NZ` after the filter |
| `#include "damp/controllers/oflqg.hpp"` | `#include "damp/controllers/lqg.hpp"` |
| `OFMPC law{res}` | `MPC law{res}` |
| `OFMPC<NX, NU, NY, NP, NC, T, Solver, NT_max, Est, NXC, NYC, NID, NH, NDU>` | `MPC<NX, NU, NY, NP, NC, ND, T, Solver, NT_max, NXC, NYC, NID, NH, NDU, Est>`: `ND` the measured-disturbance inputs, the filter last |

## The steady-state target

`design::steady_state_target` is the designs' detail ([#272](https://github.com/Wetmelon/damp/issues/272)). Every law that holds y_ref through a target has it in its design's result, and `SteadyStateTarget` runs it, with `anchor` for a filter composed by hand.

| 0.4 | 0.5 |
| --- | --- |
| `design::steady_state_target(plant, kTs, opts...)` | `res.target` of `design::state_feedback(plant, kTs, spec, opts...)` or `design::mpc<NP, NC>(plant, kTs, cost, opts...)` with the same options |
| `SteadyStateTarget target{design::steady_state_target(plant, kTs, opts...)}` | `SteadyStateTarget target{res.target}` |

## An IMU's noise density is one-sided

`gyro_density` and `accel_density` (`design::AttitudeNoise`, `design::InsNoise`) are one-sided amplitude densities in units/√Hz, the number a datasheet gives and `damp::reading_variance` takes. The intensity of the white noise is half the square, where 0.4 took the square, so the same number gives half the process noise. The bias walks are unchanged.

| 0.4 | 0.5 |
| --- | --- |
| `.gyro_density = n`, read as an angle random walk in rad/√s | `.gyro_density = n * sqrt(2)` for the same filter; from a datasheet, its rate noise density as given |
| `.accel_density = n`, read as a velocity random walk | `.accel_density = n * sqrt(2)` for the same filter; from a datasheet, its noise density as given |

## Every option is `design::`

`InputDelay`, `OutputDelay` and `DemandLimit` were the three options in `damp::`; they are in `damp::design` with the others ([#363](https://github.com/Wetmelon/damp/issues/363)), so every option of a call is `design::X`. A type keeps that one name where something else takes it: `discretize`, `set_limits`, `set_operating_point`. Code with `using namespace damp::design;` keeps its bare names.

| 0.4 | 0.5 |
| --- | --- |
| `InputDelay<N>{θ}`, `damp::InputDelay` | `design::InputDelay<N>{θ}`, in a design call and in `discretize(sys, kTs, design::InputDelay{θ})` |
| `OutputDelay<M>{θ}`, `damp::OutputDelay` | `design::OutputDelay<M>{θ}` |
| `DemandLimit{.state, .outer, .lower, .upper}`, `l.demand = DemandLimit{…}` | `design::DemandLimit{…}`, `l.demand = design::DemandLimit{…}` |
| `OperatingPoint{.x, .u, .y}` (new in 0.5, first in `damp::`) | `design::OperatingPoint{.x, .u, .y}` |
| `design::NoDisturbance{}` among the options | leave it out: no disturbance model is the default |

## The runtime contract's names

The names from before 0.4's runtime contract are gone, with no aliases ([#259](https://github.com/Wetmelon/damp/issues/259)): every runtime reads and sets its gains with `gains()` and `set_gains(…)`, its limits with `limits()` and `set_limits(…)`, restarts with `reset(…)` and ticks with `step(…)`.

| 0.4 | 0.5 |
| --- | --- |
| `law.getK()` (LQR, LQI, LQG, LQGI) | `law.gains()` |
| `observer.gain()`, `observer.set_gain(M)` (`FixedGainObserver`, an LQG's `law.estimator`) | `observer.gains()`, `observer.set_gains(M)` |
| `mhe.set_initial_state(x0)`, `mhe.set_initial_state(x0, P0)` | `mhe.reset(x0)`, `mhe.reset(x0, P0)`: a restart at x0, the window forgotten as `reset()` forgets it. Before the first step it is the same call; mid-run, 0.4 kept the window |
| `foc.current_controller(Idq_ref, Idq, ω_e, Ts, Vmax)` | `foc.step(Idq_ref, Idq, ω_e, Ts, Vmax)` |
| `foc.dctrl`, `foc.qctrl` (read) | `foc.d_axis()`, `foc.q_axis()`, each a `const PIController&` |
| `foc.dctrl.set_limits(d); foc.qctrl.set_limits(q);` | `foc.set_limits(d, q)`, both or neither |
| `foc.plant_inversion_ff = true;` | `foc.set_plant_inversion(true);` |
| `foc.Ldq = Ldq; foc.R = R; foc.lambda = lambda;` | given to the constructor, and `foc.set_model(Ldq, R, lambda)` for a re-identified model |
| `dob.gain()`, `DOBResult::gain` (the share of the innovation an update takes) | `dob.innovation_weight()`, `DOBResult::innovation_weight` |
| `est.gain()` (`FirstOrderPlantEstimator`, the plant's K) | `est.steady_state_gain()` |
| `gov.set_constraints(A, b)`, `gov.set_bounds(b)` (`ActionGovernor`) | `gov.set_limits({.A = A, .b = b})`, `gov.set_limits(b)`, each returning false, nothing changed, for an entry that is not finite |
| `gov.A()`, `gov.b()` | `gov.limits().A`, `gov.limits().b` |
| (new in 0.5) `ParameterDriftMonitor` with no way to retune | `monitor.set_gains({.fast_time, .slow_time, .threshold})`, at the design's Ts, all or none |
| `delay.get_delay_samples()` (`Delay`) | `delay.delay_samples()` |
| `level.update(volts)`, `steer.update(adc)`, `rail.update(v_a, v_b)`, `button.update(raw, dt)` (`io::AnalogInput`, `AxisInput`, `RedundantAnalogPair`, `Button`) | `level.step(volts)`, `steer.step(adc)`, `rail.step(v_a, v_b)`, `button.step(raw, dt)` |
| `solver.get_step_size()`, `solver.get_options()` (the host ODE solvers) | `solver.step_size()`, `solver.options()` |

## 0.5.1 to 0.5.2

`matrix/matrix.hpp` is the matrix type, its views and its patterns. The linear algebra is in six modules, `decomposition.hpp`, `solve.hpp`, `eigen.hpp`, `svd.hpp`, `functions.hpp` and `generalized_eigen.hpp`, and `matrix/linalg.hpp` includes them all with `matrix.hpp` ([#443](https://github.com/Wetmelon/damp/issues/443)). `control.hpp` includes `linalg.hpp`, so a file that includes `control.hpp` changes only its inverses.

| 0.5.1 | 0.5.2 |
| --- | --- |
| `#include "damp/matrix/matrix.hpp"` alone, and a call to `mat::solve`, `mat::cholesky`, `mat::compute_eigenvalues`, `mat::svd`, `mat::expm` or another linear-algebra function | `#include "damp/matrix/linalg.hpp"`, or the module the function is in: `mat::solve` in `solve.hpp`, `mat::compute_eigenvalues` in `eigen.hpp`, and so on |
| `A.inverse()` on a `Matrix` | `mat::inverse(A)`, in `solve.hpp`, returning the same `damp::optional`; `mat::solve(A, B)` where the inverse only multiplies B. `DCM`, `Quaternion` and `Transform4` keep their `inverse()` |

`InputLimits` and `InputRateLimits` are `ActuatorLimits` and `ActuatorRateLimits`, in `design/actuator_limits.hpp`, and the limits structs' fields follow them, so `law.limits().actuator` reads as the option it came from ([#378](https://github.com/Wetmelon/damp/issues/378)). `InputDelay`, `InputDisturbance` and `OutputLimits` keep their names. One line (GNU `sed`) renames the types and the include in the files that name them:

```bash
grep -rlE 'InputLimits|InputRateLimits|input_limits\.hpp' src | xargs sed -i -E 's/\bInputLimits\b/ActuatorLimits/g; s/\bInputRateLimits\b/ActuatorRateLimits/g; s#design/input_limits\.hpp#design/actuator_limits.hpp#g'
```

The fields are the compiler's to find: `.input` names other members in most code, so no `sed` renames it safely, and a read of `.input` or `.input_rate` on a limits struct no longer compiles.

| 0.5.1 | 0.5.2 |
| --- | --- |
| `design::InputLimits{.lower = {…}, .upper = {…}}` | `design::ActuatorLimits{.lower = {…}, .upper = {…}}` |
| `design::InputRateLimits{.lower = {…}, .upper = {…}}` | `design::ActuatorRateLimits{.lower = {…}, .upper = {…}}` |
| `#include "damp/design/input_limits.hpp"` | `#include "damp/design/actuator_limits.hpp"` |
| `.input` of a limits struct: `law.limits().input`, a result's `limits.input`, `PIDLimits{.input = …}` | `.actuator` |
| `.input_rate` of a limits struct | `.actuator_rate` |
| A SISO law's `holds_input_limit` and `input_move()` | `holds_actuator_limit` and `actuator_move()` |
| `mpc.set_input_target(u);`, `biquad.set_coefficients(c);`, `cascade.set_section(i, c);`, returning nothing | the same calls, `[[nodiscard]]`: false, with nothing changed, for a value that is not finite or a failed design |

## 0.5.2 to the next release

`design::mpc`'s cost is on the signals in their own units, as an LQR's is, so a limit that does not bind leaves the law as it was ([#255](https://github.com/Wetmelon/damp/issues/255)). Until 0.5.2 each weight was on its signal over its limits' range s = upper − lower (s = 1 where an end was unbounded, or without a limit). A design whose ranges were all 1 or unbounded is unchanged. An MHE's `StateLimits` is as soft as an MPC's, in the state's units; its noise needs no change. To keep another design's loop, divide its weights:

| 0.5.2 | Next release |
| --- | --- |
| `MPCCost{.Qy = q}` beside `OutputLimits` of range s_y | `MPCCost{.Qy = q / (s_y * s_y)}`; for a matrix, entry (i, j) over s_i·s_j. The same for `TerminalCost::Qy` |
| `MPCCost{.Rdu = r, .Ru = p}` beside `ActuatorLimits` of range s_u, 40 W for one | `MPCCost{.Rdu = r / (s_u * s_u), .Ru = p / (s_u * s_u)}`: `.Ru = 320.0` on 0 … 40 W is `.Ru = 0.2` |
| A soft limit's `.lower_ecr` and `.upper_ecr` (`OutputLimits`, and `StateLimits` on an MPC or an MHE), left out 1: how far it gives, over its range s | the same in the signal's units: the old one times s |
| `mpc.last_slack()` and `mhe.last_slack()`, over the limits' range | in the units of the limited signal |

An MPC's and an MHE's QP holds each limit, l ≤ aᵀz ≤ u, as one row ([#349](https://github.com/Wetmelon/damp/issues/349)). `MPC law{res}` and `Law<kRes, T>` size it themselves; code that names the solver or reads the QP changes:

| 0.5.2 | Next release |
| --- | --- |
| `MPC law{res, design::AdmmSolver<Ctl::NZ1, Ctl::NI1, T>{}}`, `design::AdmmSolver<NZ, NI, T>{settings}` | `MPC law{res, AdmmSolver{}}`, `AdmmSolver{settings}`: the law sizes it, and left out the settings are the defaults in its scalar |
| `design::WarmStartActiveSetSolver<NZ, NI, T>` named in an `MPC` or `MHE` type | `WarmStartActiveSetSolver` |
| `design::ActiveSetSolver`, `design::InteriorPointSolver`, `design::AdmmSettings` | the same in `damp::` |
| `design::AdmmSolver<NV, NI, T> solver;` or `design::WarmStartActiveSetSolver<NV, NI, T> solver;` held on its own | `AdmmSolver<>::On<NV, NI, T>`, `WarmStartActiveSetSolver::On<NV, NI, T>` |
| A solver policy of your own, called with `(H, f, A, b, max_iterations)` | the same call, on rows aᵀz ≤ b, the upper sides then the lower ones; one with state sized on the QP holds it in a member template `On<NV, NI, T>` |
| `solver.solve_active_set(H, f, A, b, n)`, `solver.prepare(H, A)` | `solver.solve_active_set(H, f, rows, bounds, n)`, `solver.prepare(H, rows)`, on a `design::TwoSidedRows` and a `Bounds`; `solver(H, f, A, b, n)` takes rows aᵀz ≤ b as before |
| `res.mpc.A_con(i, j)`, `res.mpc.b_bound(i)`, and the MHE's | `res.mpc.A_con.A(i, j)` with the lower side's slack coefficient in `A_con.lower_last(i)`, and `b_bound.lower(i)`, `b_bound.upper(i)` |
| `res.mpc.B_map`, a row per QP row | a row per bounded output and state step, then the terminal rows |
| `mhe_res.H` | `mhe_res.hessian()`, formed on the call |
| `solver.refactor(factor)` on a `design::WarmStartActiveSetSolver` | gone: an `MHE` runs the solver on its window's own factor. `solver.reset()` factors a new H on the next call |

The QP's status has one name, and `last_status()` is an `UpdateStatus` wherever a runtime has it ([#494](https://github.com/Wetmelon/damp/pull/494)):

| 0.5.2 | Next release |
| --- | --- |
| `mpc.last_status()`, a `design::QPStatus` | `mpc.last_qp_status()` |
| `mhe.last_status() == design::QPStatus::Success` | `mhe.last_qp_status() == design::QPStatus::Success`; `mhe.last_status()` is `UpdateStatus::ok` when the update gave an estimate, `refused` when the prediction stands |

A controller design's `to_state_space()` is its sampled law, from [r; y] to u, and the continuous law's maps say that they are ([#431](https://github.com/Wetmelon/damp/issues/431)):

| 0.5.2 | Next release |
| --- | --- |
| `to_ss()`, `to_tf()` on `PIDGains`, `PRGains`, `LeadLagGains` and the PR, lead-lag and ADRC results, and `to_tf()` on an SMC's | `to_continuous_state_space()`, `to_continuous_transfer_function()` |
| `to_ss_2dof()` (`PIDGains`, ADRC), `to_tf_ff()` (`PIDGains`) | `to_continuous_state_space_2dof()`, `to_continuous_transfer_function_ff()` |
| `to_discrete_ss()` on a PR or a lead-lag, e to u | `*select(res.to_state_space(), 0, 0)`, the r → u channel |
| `lead_lag_result.to_discrete_ss(method)` | `discretize(res.to_continuous_state_space(), res.Ts, method)` |
| `to_ss()`, `to_tf()` on a Smith predictor's result | the same maps on `res.primary_pid()`, the primary's C(s) |

A PLL's front-end settings are its design's, checked there and constants on a `Law` ([#405](https://github.com/Wetmelon/damp/issues/405)):

| 0.5.2 | Next release |
| --- | --- |
| `pll.integrator_leak = a;` (`SinglePhasePLL`) | `design::SinglePhase{.integrator_leak = a}` among `design::pll`'s options, from 0 to 1/Ts; at run time `pll.set_gains(res)` with the redesign, and `pll.input().integrator_leak` reads it |
| `pll.sogi_gain = k;` (`DsogiPll`) | `design::PositiveSequence{.sogi_gain = k}`, finite and positive; the same at run time |
| `DsogiPll<T, MSTOGI>` | `design::PositiveSequence{.reject_dc = true}` |
| `SinglePhasePLL<T> pll{design::pll(…)}`, any PLL from one design | the design names its input: `design::SinglePhase{}`, `design::PositiveSequence{}`, or none for `ThreePhasePLL`. Another input's design does not compile |
| `ActuatorLimits{.lower = {-5.0}, .upper = {5.0}}` in `design::pll`, about 50 Hz | `design::FrequencyLimits{.lower = 45.0, .upper = 55.0}`, the frequency itself |
| `pll.loop_filter.limits()`, `pll.loop_filter.set_limits(lim)` | `pll.limits()`, `pll.set_limits({.lower, .upper})`; `pll.loop_filter()` reads the PI |
| `res.nominal_frequency`, `pll.nominal_frequency()` | `res.gains.frequency`, `pll.gains().frequency` |
| `pll.step(x, 0)`, refused | taken, and nothing moves; a negative or non-finite period is refused |

Every digital filter's design takes a named spec, then `Ts` ([#206](https://github.com/Wetmelon/damp/issues/206)). The continuous forms take the same spec without `Ts`:

| 0.5.2 | Next release |
| --- | --- |
| `design::lowpass<N>(fc, kTs)`, `lowpass_sections`, `highpass_sections`, `lowpass_1st`, `highpass_1st` | `design::lowpass<N>({.cutoff = fc}, kTs)`, and the same for the others (`CutoffSpec`) |
| `design::butterworth_lowpass<N>(fc, kTs).sys` | `design::lowpass<N>({.cutoff = fc}, kTs).to_state_space()` |
| `design::butterworth_lowpass<N>(fc).sys` | `design::lowpass<N>(design::CutoffSpec{.cutoff = fc}).tf.to_state_space()`, an optional |
| `design::lowpass(tf, kTs)`, a continuous transfer function by Tustin | `design::to_coeffs(tf, kTs)` for order 1 or 2, run by `FirstOrderSection` or `Biquad`. Above that, `design::second_order_sections(to_transfer_function(*discretize(*tf.to_state_space(), kTs, DiscretizationMethod::Tustin)), kTs)`, run by `BiquadCascade` |
| `design::FirstOrderCoeffs`, `design::SecondOrderCoeffs`, `design::FirDesignResult` | `design::FirstOrderSectionResult`, `design::BiquadResult`, `design::FirResult` |
| `res.to_state_space(kTs)` on a filter's design | `res.to_state_space()`: the result holds its `Ts`, as does one built by hand, `design::BiquadResult<T>{.b0 = …, .Ts = kTs}`, which a runtime refuses without |
| `design::second_order_sections(tf)` | `design::second_order_sections(tf, kTs)` |
| `#include "damp/filters/biquad.hpp"` or `lowpass.hpp` for a design | `#include "damp/filters/iir_design.hpp"`, or `second_order_sections.hpp` for `design::second_order_sections` |
| `design::lowpass_2nd(fc, Q, kTs)`, `highpass_2nd` | `design::lowpass_2nd({.cutoff = fc, .Q = Q}, kTs)` (`SecondOrderSpec`) |
| `design::notch(f0, Q, kTs)`, `bandpass`, `allpass` | `design::notch({.center = f0, .Q = Q}, kTs)` (`ResonanceSpec`) |
| `design::peaking(f0, Q, gain_db, kTs)`, `design::lowshelf(fc, gain_db, kTs, Q)`, `highshelf` | `design::peaking({.frequency = f0, .gain_db = gain_db, .Q = Q}, kTs)`, the shelves alike (`EqualizerSpec`) |
| `design::sogi(f0, alpha, kTs)`, `mstogi` | `design::sogi({.frequency = f0, .gain = alpha}, kTs)` (`SOGISpec`) |
| `design::pade_delay_1st(T_delay, kTs)`, `pade_delay_2nd` | `design::pade_delay_1st({.delay = T_delay}, kTs)` (`DelaySpec`) |
| `design::fir<M>(n, fc, kTs, type, window)` | `design::fir<M>({.taps = n, .cutoff = fc, .type = type, .window = window}, kTs)` (`FirSpec`) |
| `design::fir<M>(n, f_lo, f_hi, kTs, type, window)` | `design::fir<M>(design::FirBandSpec{.taps = n, .lower = f_lo, .upper = f_hi, .type = type, .window = window}, kTs)` |

A filter's runtime is built from its design, or deploys as `Law<kRes, T>`, and takes a redesign with `set_gains`, its delay line kept ([#206](https://github.com/Wetmelon/damp/issues/206), [#405](https://github.com/Wetmelon/damp/issues/405)):

| 0.5.2 | Next release |
| --- | --- |
| `y = filter(x)` on `LowPass`, `FirstOrderSection`, `Biquad`, `BiquadCascade`, `FirFilter`, `NlmsFilter`, `Delay`, `MedianFilter`, `MovingAverage`, `SOGI` and `MSTOGI` | `y = filter.step(x)`; `SOGI` and `MSTOGI` take `filter.step(x, {.frequency = f, .gain = alpha}, Ts)` |
| `LowPass<N, T> lpf{fc, kTs};` | `LowPass lpf{design::lowpass<N>({.cutoff = fc}, kTs)};` |
| `biquad.set_coefficients(c)` | `biquad.set_gains(c)`; on a `BiquadCascade`, `cascade.set_gains(res)` for every section, and `set_section(i, c)` as before |
| `fir.init(des)` | `fir.set_gains(des)`, which keeps the delay line; `fir.reset()` clears it |
| `fir.init(coeffs, n)` | `fir.set_gains(design::FirResult<M, T>{…})`, the coefficients in its `b`, their number in its `n_taps` and the period in its `Ts` |
| `cascade.reset_identity()` | `cascade = BiquadCascade<NS, T>{};` |
| `nlms.coefficients()` | `nlms.coefficients(kTs)`, the period of the filter that runs them |
| `SogiFll fll{f0, kTs, k, fll_gain, band};` | `SOGIFLL fll{design::sogi_fll({.frequency = f0, .gain = k, .fll_gain = fll_gain}, kTs, band)};` A band end that is not positive is refused, where it meant the default: leave it out |
| `fll.step(x)` [rad/s], `fll.frequency_hz()`, `fll.frequency_rad()` (`SogiFll`) | `fll.step(x)` [Hz], `fll.frequency()` [Hz] |
| `design::state_variable_filter(w, kTs)`, w in rad/s | `design::state_variable_filter({.corner = w / (2π)}, kTs)`, in Hz |
| `filter.time_constant()` (`ComplementaryFilter`), `res.tau` (`ComplementaryResult`) | `filter.gains().tau`, `res.gains.tau` |
| `ComplementaryFilter<T, T> f{design::complementary({.tau = t})};` | `ComplementaryFilter<T, T> f{design::complementary({.tau = t}, design::ScalarEstimate{})};` |
| `SogiFll`, `DsogiPll`, `RlsGains`, `RlsLimits`, `RlsResult`, `RlsState`, `ClassicalDobSpec`, `ClassicalDobResult` | `SOGIFLL`, `DSOGIPLL`, `RLSGains`, `RLSLimits`, `RLSResult`, `RLSState`, `ClassicalDOBSpec`, `ClassicalDOBResult` |
| `RobustExactDifferentiator d{L, kTs, lambda0, lambda1};` | `RobustExactDifferentiator d{design::exact_differentiator({.second_derivative = L, .lambda0 = lambda0, .lambda1 = lambda1}, kTs)};` |
| `delay.init(n)`, `delay.init(seconds, kTs)` | `delay.set_delay(n)`, `delay.set_delay(seconds, kTs)`, which keep the samples held and return false past `MaxDelay − 1` samples, where `init(n)` clamped; `delay.reset()` clears them |
| `nlms.init(n, mu, eps)` | `nlms.set_gains({.taps = n, .step_size = mu, .regularization = eps})`, `[[nodiscard]] bool`: false out of range, where `init` clamped. The weights are kept at the same length; `nlms.reset()` clears them |
| `eskf.set_accel_gate(g);`, `eskf.set_measurement_noise(R);` (`ESKFOrientationFilter`) | `[[nodiscard]] bool`: false where the value is refused, nothing changed |

The measures of a response have descriptive names, and their settling band is named ([#364](https://github.com/Wetmelon/damp/issues/364)). `matlab::stepinfo` and `matlab::lsiminfo` are called as before:

| 0.5.2 | Next release |
| --- | --- |
| `analysis::stepinfo(y, t, yfinal, 0.05)`, `analysis::stepinfo(sys, time)` | `analysis::step_info(y, t, y_final, {.fraction = 0.05})`, `analysis::step_info(sys, time)` |
| `analysis::lsiminfo(y, t, yfinal, 0.05)`, `analysis::LsimInfo<T>` | `analysis::response_info(y, t, y_final, {.fraction = 0.05})`, `analysis::ResponseInfo<T>` |

An `IntegralAction` tracks y_ref in feedforward too, through the model's steady state ([#391](https://github.com/Wetmelon/damp/issues/391)). The gain, the poles and the rejection of a load are the same. A step in y_ref now steps the command at once, and the integrators carry only what the model misses. The response of 0.5.2 is `.reference_weight = 0.0`.

| 0.5.2 | Next release |
| --- | --- |
| `design::IntegralAction{.Q = q}`, the integrators alone | `design::IntegralAction{.Q = q, .reference_weight = 0.0}` for the same response; without it, the feedforward is added |
| `matlab::lqi`, `matlab::dlqi`, `matlab::lqgtrack` | the same: they pass a weight of 0 |
| `LQI<NX, NU, NI, T, NY>` and `LQGI<…>` spelled out | the same names; as a `StateFeedback<…>`, NZ is NI |
| A `StateFeedbackResult` with integrators spelled out, NZ = 0 | NZ = NI: let it deduce |
| More integrators than inputs: a failed design | does not compile |
| `#include "damp/design/steady_state_target.hpp"` | `"damp/design/tracked_outputs.hpp"` for `TrackedOutputs`, `"damp/controllers/steady_state_target.hpp"` for `SteadyStateTarget` and its result |
| An output listed out of range or twice (`TrackedOutputs`, a disturbance model, an `IntegralAction`, `Measures`), or an MPC's full list out of order: `DesignStatus::bad_weights` | `DesignStatus::bad_output_lists` |
| `res.target.target_r`, `law.target.target_r` | `res.target.target_y_ref`, `law.target.target_y_ref` |
| The outputs listed in the disturbance model, `InputDisturbance{.outputs = {0}, .walk = q}` | the same, or `TrackedOutputs{{0}}, InputDisturbance{.walk = q}` |
