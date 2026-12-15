# Migrating to 0.5

Some of the 0.5 API breaks. This page lists the old spelling and the new one, by topic. The [CHANGELOG](../CHANGELOG.md) has every entry; [design_calls.md](design_calls.md) has each design's options. From 0.3, start with [migrating_0.4.md](migrating_0.4.md).

## The spec names its type

A design's spec, the argument after the plant (or `pll`'s `f_nom`) and `Ts`, names its type, one of the kinds its slot takes, with no default ([#343](https://github.com/Wetmelon/damp/issues/343)). Bare braces in its place don't compile, and the message names the kinds. The spec still takes its sizes and scalar from its fields, so it names no size, and the design converts the scalar to the plant's. The costs are named for what they are. A design that takes its spec first, before `Ts` (`design::dob({.bandwidth = 50.0}, kTs)`, `adrc`, `pr` and the like), keeps its bare braces.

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
| `design::classical_dob<NQ>(plant, kTs, {.q_bandwidth = w}, opts...)` | `design::classical_dob<NQ>(plant, kTs, design::ClassicalDobSpec{.q_bandwidth = w}, opts...)` |
| `design::pll(f_nom, kTs, {.bandwidth = w, .damping = z}, opts...)` | `design::pll(f_nom, kTs, design::PLLSpec{.bandwidth = w, .damping = z}, opts...)` |
| `design::kind::Weights` | `design::kind::GainSpec`, `state_feedback`'s slot; `MPCCost`, `ClassicalDobSpec` and `PLLSpec` have kinds of their own |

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
| `if (!kf.update(y)) { ... }`, and the same on `ExtendedKalmanFilter`, `UnscentedKalmanFilter`, `MHE`, `RLS`, `DOB`, `EncoderTracker` and `FirstOrderPlantEstimator` | `kf.update(y); if (kf.last_status() != UpdateStatus::ok) { ... }`; on `MHE`, `last_status()` is its QP's `design::QPStatus` |
| `(void)kf.update(y);` | `kf.update(y);` |
| `eskf.update_innovation(nu, H, R)`, `nav.update_position(p)` and the other aiding updates, each a `bool` | the same calls, returning nothing; `last_status()` |
| `if (!ins_update_position(eskf, x, p, R)) { ... }`, and `ins_update_velocity`, `_zupt`, `_heading`, `_orientation`, `_pose`, `_pose_heading` | `ins_update_position(eskf, x, p, R); if (eskf.last_status() != UpdateStatus::ok) { ... }`: the ESKF's status; a pose update stops at a refused position as before |
| `T rate = red.update(f);` (`RobustExactDifferentiator`) | `T rate = red.step(f);`, and `red.last_status()` says whether it took the sample: one that is not finite is refused, both estimates held |
| `SinglePhasePLL`, `ThreePhasePLL`, `DsogiPll` and `SogiFll` fed a NaN, which stayed in their state | refused: `last_status()` is `UpdateStatus::refused`, the loop and the front end held; a PLL's phase runs on at its frequency |
| `rls.predict(phi)`, the model's output φᵀθ | `rls.output(phi)` |
| `ComplementaryFilter`, `MadgwickFilter`, `MahonyFilter` and `ESKFOrientationFilter`'s `step(...)`, returning nothing | the same, returning q̂ (`ComplementaryFilter<T, T>` its scalar estimate) |
| `SinglePhasePLL`, `ThreePhasePLL` and `DsogiPll`'s `step(...)`, `SogiFll::step(in)` and `StateVariableFilter::step(u)`, returning nothing | the same, returning θ̂ [rad], ω̂ [rad/s] and the filtered signals |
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
| `write_force(law.step(r, x)(0));` | `write_force(law.step(r, x));` |
| `ColVec<1, float> u = law.step(r, x);`, `auto u = …; u(0)` | `float u = law.step(r, x);`, `auto u = …;` a `float` (a `ColVec<1, float>` still takes it) |
| `law.step(r, y).as<double>()` in a simulation | `static_cast<double>(law.step(r, y))` |
| `law.applied()(0)`, an MPC's `law.input_target()(0)` | `law.applied()`, `law.input_target()` |
| `const ColVec<1, T>& u = law.applied();`, a reference kept across ticks | `T u = law.applied();` each tick: with one input it is a value, and a reference to it is a copy that no longer follows the law |
| `ff.control(x_ref, x_ref_next)(0)` on a `StateFeedforward` | `ff.control(x_ref, x_ref_next)` |
| `gov(u)(0)` on a one-input `ActionGovernor` | `gov(u)`, which also takes the law's number, `gov(law.step(r, x))` |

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

`design::steady_state_target` is the designs' detail ([#272](https://github.com/Wetmelon/damp/issues/272)). Every law that holds r through a target has it in its design's result, and `SteadyStateTarget` runs it, with `anchor` for a filter composed by hand.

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
