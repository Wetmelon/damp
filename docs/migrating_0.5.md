# Migrating to 0.5

Version 0.5 breaks part of the API. This page gives the old spelling and the new one, by topic. The [CHANGELOG](../CHANGELOG.md) has every entry, and [design_calls.md](design_calls.md) has the options of each design. If you are upgrading from 0.3, start with [migrating_0.4.md](migrating_0.4.md).

## The spec names its type

The spec of a design, the argument after the plant and `Ts`, now names its type, and it has no default ([#343](https://github.com/Wetmelon/damp/issues/343)). Bare braces in its place do not compile, and the message lists the types the design takes. The spec still takes its sizes and scalar from its fields, so you write no size, and the design converts the scalar to the plant's. The cost types are now named `*Cost`. A design that takes its spec first, before `Ts` (`design::dob({.bandwidth = 50.0}, kTs)`, `adrc`, `pr` and the like), still takes bare braces.

| 0.4 | 0.5 |
| --- | --- |
| `design::state_feedback(plant, kTs, {.Q = Q, .R = R}, opts...)` | `design::state_feedback(plant, kTs, design::LQRCost{.Q = Q, .R = R}, opts...)` |
| `design::LQRWeights{.Q, .R, .N}`, `LQRWeights<NX, NU, T>` | `design::LQRCost{.Q, .R, .N}`, `LQRCost<NX, NU, T>` (same fields; also what `design::discretize_lqr_cost` takes and returns, in its result's `cost`) |
| `design::observer(plant, kTs, {.Q = Qc, .R = R}, opts...)` | `design::observer(plant, kTs, design::KalmanNoise{.Q = Qc, .R = R}, opts...)` |
| `design::observer(plant, kTs, {p1, p2, ...}, opts...)` | `design::observer(plant, kTs, design::ObserverPoles{p1, p2, ...}, opts...)` |
| `design::kalman(plant, kTs, {.Q, .R}, opts...)`, `design::mhe<NH>(plant, kTs, {.Q, .R}, opts...)` | `design::kalman(plant, kTs, design::KalmanNoise{.Q, .R}, opts...)` (and the same for `mhe`) |
| A `KalmanNoise` in another scalar than the plant's, refused | Converted to the plant's scalar; its sizes must still match the plant |
| `design::mpc<NP, NC>(plant, kTs, {.Qy = 1.0, .Rdu = 0.1}, opts...)` (`{}` for defaults) | `design::mpc<NP, NC>(plant, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, opts...)` (`design::MPCCost{}` for defaults) |
| `design::MPCWeights<NU, NY, T>{.Qy = {1.0}, .Rdu = {0.1}}` | `design::MPCCost{.Qy = 1.0, .Rdu = 0.1}`, with no sizes. Each weight is a `Matrix`, a scalar for one signal, or left out (`Qy` and `Rdu` are then the identity, `Ru` zero). A weight in braces does not compile |
| `design::TerminalWeight{.Qy = ...}` | `design::TerminalCost{.Qy = ...}` |
| `design::classical_dob<NQ>(plant, kTs, {.q_bandwidth = w}, opts...)` | `design::classical_dob<NQ>(plant, kTs, design::ClassicalDOBSpec{.q_bandwidth = w}, opts...)` |
| `design::pll(f_nom, kTs, {.bandwidth = w, .damping = z}, opts...)` | `design::pll({.frequency = f_nom, .bandwidth = w, .damping = z}, kTs, opts...)` |
| `design::kind::Weights` | `design::kind::GainSpec` (`state_feedback`'s spec slot); `MPCCost` and `ClassicalDOBSpec` have their own kinds |

## The operating point

`design::linearize` and `design::relay_test` now take their point as a `design::OperatingPoint{.x, .u, .y}`, as every design about a point does ([#336](https://github.com/Wetmelon/damp/issues/336)). Give a design the linearization as its plant, and the law or filter runs about that point in absolute units.

| 0.4 | 0.5 |
| --- | --- |
| `design::linearize(f, h, x_op, u_op)`, `design::linearize(f, h, x_op, u_op, epsilon)` | `design::linearize(f, h, design::OperatingPoint{.x = x_op, .u = u_op})` with `design::JacobianStep{epsilon}` among the options. Without an `OperatingPoint`, it linearizes at the origin |
| `lin.x_op`, `lin.u_op`, `lin.y_op` | `lin.operating_point.x`, `.u`, `.y` |
| `design::state_feedback(lin.to_state_space(), …)` with the law ticked on `x − x_op` and `u_op` added | `design::state_feedback(lin, …)`: the law takes `x` and returns `u` in absolute units. A point that is not at rest is refused (`DesignStatus::not_at_rest`). To state the point yourself instead, pass `lin.to_state_space()` with an `OperatingPoint` option |
| `design::relay_test(spec, kTs, design::OperatingPoint{.setpoint = r, .bias = u_bias})`, `res.operating_point.setpoint`, `.bias` | `design::relay_test(spec, kTs, design::OperatingPoint{.x = {}, .u = {u_bias}, .y = {r}})`, `res.operating_point.y(0)`, `.u(0)` |
| A point or guess for `linearize` or `trim` that is not finite: `bad_weights` | `DesignStatus::invalid_parameter`, as on every other design |

## An estimator's ticks

The `predict()` and `update()` of every estimator now return nothing, and `last_status()` says what the last update did ([#294](https://github.com/Wetmelon/damp/issues/294)). `step()` returns the estimate.

| 0.4 | 0.5 |
| --- | --- |
| `if (!kf.update(y)) { ... }` (and on `ExtendedKalmanFilter`, `UnscentedKalmanFilter`, `MHE`, `RLS`, `DOB`, `EncoderTracker`, `FirstOrderPlantEstimator`) | `kf.update(y); if (kf.last_status() != UpdateStatus::ok) { ... }` |
| `(void)kf.update(y);` | `kf.update(y);` |
| `eskf.update_innovation(nu, H, R)`, `nav.update_position(p)`, and other aiding updates (returned `bool`) | Same calls, returning `void`; inspect `last_status()` |
| `if (!ins_update_position(eskf, x, p, R)) { ... }` (and `ins_update_velocity`, `_zupt`, `_heading`, `_orientation`, `_pose`, `_pose_heading`) | `ins_update_position(eskf, x, p, R); if (eskf.last_status() != UpdateStatus::ok) { ... }` (a pose update still stops when its position is refused) |
| `T rate = red.update(f);` (`RobustExactDifferentiator`) | `T rate = red.step(f);`, and `red.last_status()` says whether it took the sample. A sample that is not finite is refused, and both estimates are held |
| `SinglePhasePLL`, `ThreePhasePLL`, `DsogiPll`, and `SogiFll` given a NaN, which stayed in their state | The sample is refused: `last_status()` is `UpdateStatus::refused`, and the loop and the front end are held. The phase of a PLL keeps advancing at its frequency |
| `rls.predict(phi)` (predicted output `φᵀθ`) | `rls.output(phi)` |
| `ComplementaryFilter`, `MadgwickFilter`, `MahonyFilter`, and `ESKFOrientationFilter` `step(...)` (returned `void`) | Same calls, now returning `q̂` (or the scalar estimate on `ComplementaryFilter<T, T>`) |
| `SinglePhasePLL`, `ThreePhasePLL`, `DsogiPll`, `SogiFll`, and `StateVariableFilter` `step(...)` (returned `void`) | Same calls, now returning `θ̂` [rad], `f̂` [Hz], or filtered signals |
| `ParameterDriftMonitor<T> m{fast_alpha, slow_alpha, threshold}` (per-sample weights) | `ParameterDriftMonitor m{design::parameter_drift_monitor({.fast_time = τ_f, .slow_time = τ_s, .threshold = 3.0}, kTs)}` (time constants in seconds; convert per-sample `α` via `−Ts / ln(1 − α)`) |
| `bool drifted = m.update(r);` | `m.update(r); bool drifted = m.drift_detected();` |
| Default-constructed `ParameterDriftMonitor<T> m;` (used default weights) | Starts invalid (`!valid()`) and refuses updates until assigned a design: `m = ParameterDriftMonitor{design::parameter_drift_monitor(spec, kTs)}` |

## An estimator's state is the estimate

Everything that a runtime takes or reports is now in absolute units, and a deviation that it works in is internal ([architecture.md](architecture.md#operating-point)). Only one 0.4 accessor returned a deviation: the state of a `FixedGainObserver` with a disturbance model, which it stores as a deviation from its anchor. The operating point is new in 0.5, so the rows about one have no 0.4 spelling.

| 0.4 | 0.5 |
| --- | --- |
| `obs.state()`, `obs.step(y, u)` on a disturbance-model observer (including LQG/MPC `law.estimator`), returning the stored deviation from the anchor by const reference | Returns the estimate `[x̂; d̂]` by value, with the anchor added: `state_estimate()`, then `disturbance_estimate()`. Without a disturbance model and without an operating point, it still returns the estimate by const reference |
| `obs.set_state(x)`, `obs.set_state(i, v)` on a disturbance-model observer (took the stored deviation) | Takes the estimate, as `state()` reports it |
| `obs.at_command()` (returned the stored deviation by value) | Returns the stored deviation by const reference, for a law that reads it in place |
| `const ColVec<NX, T>& x = est.step(y, u);` in code generic over `StateEstimator` | `const auto& x = est.step(y, u);` or `ColVec<NX, T> x = …;`, because an estimator that stores a deviation returns the estimate by value |
| *(new in 0.5)* `obs.state()`, `kf.state()`, `step()`, and `set_state(x)` around an operating point | Absolute, as `state_estimate()` is. With the plant at rest at the point, `state()` is `x_op` |
| *(new in 0.5)* `obs.set_operating_point(op)`, `kf.set_operating_point(op)` | `op` is the plant's point, as for a law: `.x` and `.u` left out are 0, and `.y` is required. On a model with delay states, the filter places the point itself. `operating_point()` returns the plant's point |
| *(new in 0.5)* `design::DemandLimit{.state, .outer, .lower, .upper}` around an operating point | `.lower` and `.upper` are values of the state, absolute like the law's other limits: on a speed whose point is 0.3, `.lower = 0.1, .upper = 0.5`. `limits()` and `set_limits()` use the same values |

## A filter with a reading of its own keeps its innovation

`design::InnovationRecord` is gone. A `FixedGainObserver` (a filter design's `Law<kRes, T>`, `::Tunable` and `::Dense`, and the `law.estimator` of an LQG or an MPC) now always keeps its last innovation, as `::Dense` did, so `innovation()` compiles on every store ([#295](https://github.com/Wetmelon/damp/issues/295)). `KalmanFilter` (and `Law<kRes, T>::Recursive`) and `ESO` now keep theirs too. The EKF, the UKF, and the MHE have no `innovation()`: each reading of an EKF or a UKF brings its own size, and an MHE fits a window, not one reading.

| 0.4 | 0.5 |
| --- | --- |
| `design::kalman(plant, kTs, noise, design::InnovationRecord{})` (and on `observer`, `state_feedback`, `mpc`) | `design::kalman(plant, kTs, noise)` (remove the option) |
| `ObserverResult::innovation_record`, `design::kind::InnovationRecord` | Removed |
| *(new in 0.5)* `kf.innovation()` on `KalmanFilter` and `Law<kRes, T>::Recursive` | The innovation of the last accepted `update(y)`, the model's own reading. `update(y, C, R)` and a refused reading leave it unchanged |
| *(new in 0.5)* `eso.innovation()` | `y − ŷ` of the last accepted reading |

## A law with one input returns a number

A `StateFeedback` (LQR, LQI, LQG, LQGI, poles, or a `Gain`) or an `MPC` with one input now returns its command as a number, as a SISO law does ([#376](https://github.com/Wetmelon/damp/issues/376)). With more inputs, nothing changes. `u`, `u_ref`, and `back_calculate` already took a number, which converts to a `ColVec<1>`.

| 0.4 | 0.5 |
| --- | --- |
| `write_force(law.step(y_ref, x)(0));` | `write_force(law.step(y_ref, x));` |
| `ColVec<1, float> u = law.step(y_ref, x);` or `auto u = …; u(0)` | `float u = law.step(y_ref, x);` (`auto` deduces `float`; `ColVec<1, float>` still converts implicitly) |
| `law.step(y_ref, y).as<double>()` in simulation | `static_cast<double>(law.step(y_ref, y))` |
| `law.applied()(0)`, `mpc.input_target()(0)` | `law.applied()`, `mpc.input_target()` |
| `const ColVec<1, T>& u = law.applied();` (reference kept across ticks) | `T u = law.applied();` on each tick. With one input it returns by value, so a reference to it is a copy that no longer follows the law |
| `ff.control(x_ref, x_ref_next)(0)` on `StateFeedforward` | `ff.control(x_ref, x_ref_next)` |
| `gov(u)(0)` on a single-input `ActionGovernor` | `gov(u)` (also accepts a scalar directly: `gov(law.step(y_ref, x))`) |

## An LQG or an MPC with a disturbance model

`OFLQG` and `OFMPC` are gone ([#271](https://github.com/Wetmelon/damp/issues/271)). They were aliases of `StateFeedback` and `MPC` that only refused a design without a disturbance model. An LQG or an MPC with a disturbance model is the same runtime under its own name, `LQG` or `MPC`, and `Law<kRes, T>` still picks it.

| 0.4 | 0.5 |
| --- | --- |
| `OFLQG law{res}` | `LQG law{res}` (`LQG` takes a filter with or without a disturbance model) |
| `OFLQG<NX, NU, NY, NZ, T, Est, Store, NID, NM, NDU, HO, NYP>` | `LQG<NX, NU, NY, T, Est, NZ, Store, NID, NM, NDU, HO, NYP>` (`NZ` moved after `Est`) |
| `#include "damp/controllers/oflqg.hpp"` | `#include "damp/controllers/lqg.hpp"` |
| `OFMPC law{res}` | `MPC law{res}` |
| `OFMPC<NX, NU, NY, NP, NC, T, Solver, NT_max, Est, NXC, NYC, NID, NH, NDU>` | `MPC<NX, NU, NY, NP, NC, ND, T, Solver, NT_max, NXC, NYC, NID, NH, NDU, Est>` (`ND` is the number of measured-disturbance inputs, and the filter `Est` is last) |

## The steady-state target

`design::steady_state_target` and `SteadyStateTarget` are now internal ([#272](https://github.com/Wetmelon/damp/issues/272)). `design::state_feedback` and `design::mpc` compute the target of every law that holds `y_ref` through one, and the law runs it. `res.target` holds its maps.

| 0.4 | 0.5 |
| --- | --- |
| `design::steady_state_target(plant, kTs, opts...)` | `res.target` of `design::state_feedback(plant, kTs, spec, opts...)` or `design::mpc<NP, NC>(plant, kTs, cost, opts...)` with the same options |

## An IMU's noise density is one-sided

`gyro_density` and `accel_density` in `design::AttitudeNoise` and `design::InsNoise` are now one-sided amplitude densities in `units/√Hz`: the number that a datasheet gives and that `damp::reading_variance` takes. The intensity of the white noise is now `density² / 2`, where 0.4 used `density²`, so the same number gives half the process noise. The bias walks are unchanged.

| 0.4 | 0.5 |
| --- | --- |
| `.gyro_density = n` (interpreted as angle random walk in `rad/√s`) | `.gyro_density = n * sqrt(2)` for the same filter. From a datasheet, give its rate noise density as it is |
| `.accel_density = n` (interpreted as velocity random walk) | `.accel_density = n * sqrt(2)` for the same filter. From a datasheet, give its noise density as it is |

## Every option is `design::`

`InputDelay`, `OutputDelay`, and `DemandLimit` moved from `damp::` to `damp::design`, where the other options were, so every option of a call is `design::X` ([#363](https://github.com/Wetmelon/damp/issues/363)). An option keeps that name where something else takes it: `discretize`, `set_limits`, `set_operating_point`. Code with `using namespace damp::design;` keeps its bare names.

| 0.4 | 0.5 |
| --- | --- |
| `InputDelay<N>{θ}`, `damp::InputDelay` | `design::InputDelay<N>{θ}`, in a design call and in `discretize(sys, kTs, design::InputDelay{θ})` |
| `OutputDelay<M>{θ}`, `damp::OutputDelay` | `design::OutputDelay<M>{θ}` |
| `DemandLimit{.state, .outer, .lower, .upper}`, `l.demand = DemandLimit{…}` | `design::DemandLimit{…}`, `l.demand = design::DemandLimit{…}` |
| `OperatingPoint{.x, .u, .y}` (new in 0.5, first in `damp::`) | `design::OperatingPoint{.x, .u, .y}` |
| `design::NoDisturbance{}` | Omit the option (no disturbance model is the default) |

## The runtime contract's names

The method names from before the runtime contract of 0.4 are gone, with no aliases ([#259](https://github.com/Wetmelon/damp/issues/259)). Every runtime reads and sets its gains with `gains()` and `set_gains(…)` and its limits with `limits()` and `set_limits(…)`, restarts with `reset(…)`, and ticks with `step(…)`.

| 0.4 | 0.5 |
| --- | --- |
| `law.getK()` (LQR, LQI, LQG, LQGI) | `law.gains()` |
| `observer.gain()`, `observer.set_gain(M)` (`FixedGainObserver`, LQG `law.estimator`) | `observer.gains()`, `observer.set_gains(M)` |
| `mhe.set_initial_state(x0)`, `mhe.set_initial_state(x0, P0)` | `mhe.reset(x0)`, `mhe.reset(x0, P0)`: a restart at `x0` that also clears the window, as `reset()` does. Before the first step it is the same call. In mid-run, 0.4 kept the window |
| `foc.current_controller(Idq_ref, Idq, ω_e, Ts, Vmax)` | `foc.step(Idq_ref, Idq, ω_e, Ts, Vmax)` |
| `foc.dctrl`, `foc.qctrl` (direct member reads) | `foc.d_axis()`, `foc.q_axis()` (returning `const PIController&`) |
| `foc.dctrl.set_limits(d); foc.qctrl.set_limits(q);` | `foc.set_limits(d, q)`, which sets both or neither |
| `foc.plant_inversion_ff = true;` | `foc.set_plant_inversion(true);` |
| `foc.Ldq = Ldq; foc.R = R; foc.lambda = lambda;` | Give them to the constructor, and use `foc.set_model(Ldq, R, lambda)` for a model identified again |
| `dob.gain()`, `DOBResult::gain` (the share of the innovation that an update takes) | `dob.innovation_weight()`, `DOBResult::innovation_weight` |
| `est.gain()` (`FirstOrderPlantEstimator` plant gain `K`) | `est.steady_state_gain()` |
| `gov.set_constraints(A, b)`, `gov.set_bounds(b)` (`ActionGovernor`) | `gov.set_limits({.A = A, .b = b})`, `gov.set_limits(b)`. Each returns `false`, with nothing changed, for an entry that is not finite |
| `gov.A()`, `gov.b()` | `gov.limits().A`, `gov.limits().b` |
| *(new in 0.5)* Retuning a `ParameterDriftMonitor` at run time | `monitor.set_gains({.fast_time, .slow_time, .threshold})`, at the design's `Ts`. It sets all of them or none |
| `delay.get_delay_samples()` (`Delay`) | `delay.delay_samples()` |
| `level.update(volts)`, `steer.update(adc)`, `rail.update(v_a, v_b)`, `button.update(raw, dt)` (`io::AnalogInput`, `AxisInput`, `RedundantAnalogPair`, `Button`) | `level.step(volts)`, `steer.step(adc)`, `rail.step(v_a, v_b)`, `button.step(raw, dt)` |
| `solver.get_step_size()`, `solver.get_options()` (host ODE solvers) | `solver.step_size()`, `solver.options()` |

## 0.5.1 to 0.5.2

`matrix/matrix.hpp` now holds only the matrix type, its views, and its patterns. The linear algebra is in six modules: `decomposition.hpp`, `solve.hpp`, `eigen.hpp`, `svd.hpp`, `functions.hpp`, and `generalized_eigen.hpp`. `matrix/linalg.hpp` includes them all with `matrix.hpp` ([#443](https://github.com/Wetmelon/damp/issues/443)). `control.hpp` includes `linalg.hpp`, so a file that includes `control.hpp` changes only its calls to `.inverse()`.

| 0.5.1 | 0.5.2 |
| --- | --- |
| `#include "damp/matrix/matrix.hpp"` alone, with calls to `mat::solve`, `mat::cholesky`, `mat::compute_eigenvalues`, `mat::svd`, `mat::expm`, or other linear algebra | `#include "damp/matrix/linalg.hpp"`, or the module the function is in: `solve.hpp` for `mat::solve`, `eigen.hpp` for `mat::compute_eigenvalues`, and so on |
| `A.inverse()` on `Matrix` | `mat::inverse(A)`, in `solve.hpp`, which returns the same `damp::optional`. Use `mat::solve(A, B)` where the inverse only multiplies `B`. `DCM`, `Quaternion`, and `Transform4` keep `.inverse()` |

`InputLimits` and `InputRateLimits` are now `ActuatorLimits` and `ActuatorRateLimits`, in `design/actuator_limits.hpp`. The fields `.input` and `.input_rate` of the limits structs are now `.actuator` and `.actuator_rate`, so `law.limits().actuator` reads as the option it came from ([#378](https://github.com/Wetmelon/damp/issues/378)). `InputDelay`, `InputDisturbance`, and `OutputLimits` keep their names. This command (GNU `sed`) renames the types and the include:

```bash
grep -rlE 'InputLimits|InputRateLimits|input_limits\.hpp' src | xargs sed -i -E \
    -e 's/\bInputLimits\b/ActuatorLimits/g' \
    -e 's/\bInputRateLimits\b/ActuatorRateLimits/g' \
    -e 's#design/input_limits\.hpp#design/actuator_limits.hpp#g'
```

Let the compiler find the fields. Most code has other members named `.input`, so no `sed` can rename it safely, and a read of `.input` or `.input_rate` on a limits struct no longer compiles.

| 0.5.1 | 0.5.2 |
| --- | --- |
| `design::InputLimits{.lower = {…}, .upper = {…}}` | `design::ActuatorLimits{.lower = {…}, .upper = {…}}` |
| `design::InputRateLimits{.lower = {…}, .upper = {…}}` | `design::ActuatorRateLimits{.lower = {…}, .upper = {…}}` |
| `#include "damp/design/input_limits.hpp"` | `#include "damp/design/actuator_limits.hpp"` |
| `.input` on a limits struct (`law.limits().input`, `res.limits.input`, `PIDLimits{.input = …}`) | `.actuator` |
| `.input_rate` on a limits struct | `.actuator_rate` |
| SISO `holds_input_limit` and `input_move()` | `holds_actuator_limit` and `actuator_move()` |
| `mpc.set_input_target(u);`, `biquad.set_coefficients(c);`, `cascade.set_section(i, c);` (returned `void`) | The same calls, now `[[nodiscard]] bool`: `false`, with nothing changed, for a value that is not finite or a failed design |
