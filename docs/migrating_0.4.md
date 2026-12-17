# Migrating to 0.4

Version 0.4 breaks most of the API, and the compiler does not say what replaced a name: `design::lqr(...)` gives only `'lqr' is not a member of 'damp::design'`. This page gives the old spelling and the new one, by topic: from 0.4.0 to 0.4.1 first, then from 0.3 to 0.4. The [CHANGELOG](../CHANGELOG.md#040--2026-12-01) has every entry, and [design_calls.md](design_calls.md) has the options of each design.

In 0.4, a design call is one positional core, then options in any order: `design::fn(plant, Ts, weights, opts...)`. Most of the rows below follow from that.

## From 0.4.0 to 0.4.1

The noise of the filters now uses Kalman's letters, `Q` and `R`, and the random walk of a disturbance moved to the disturbance model. The rows from 0.3, further down, use the 0.4.1 spelling.

| 0.4.0 | 0.4.1 |
| --- | --- |
| `KalmanNoise{.process = Q, ...}`, `{.process = Qc}` (EKF/UKF) | `KalmanNoise{.Q = Q, ...}`, `{.Q = Qc}` |
| `KalmanNoise{..., .measurement = R}` | `KalmanNoise{..., .R = R}` (`damp::reading_variance(asd, B)` gives the variance of a reading from a noise density) |
| A `KalmanNoise` field left out, which was read as the identity | Give both `.Q` and `.R`: leaving one out does not compile |
| `KalmanNoise{.process, .measurement, .disturbance = q}, design::InputDisturbance{}` | `KalmanNoise{.Q, .R}, design::InputDisturbance{.walk = q}` (the same for `OutputDisturbance`, `PlantDisturbance`, and `CustomDisturbance`). A disturbance model without a `.walk` does not compile where a Kalman filter reads it |
| `design::kalman(plant, Ts, {.process, .measurement}, design::InputDisturbance{})` (identity walk) | `design::kalman(plant, Ts, {.Q, .R}, design::InputDisturbance{.walk = q})` |
| `KalmanNoise<NW, NV, T, ND>` | `KalmanNoise<NW, NV, T>` (the size of the walk is the disturbance model's: `InputDisturbance<NZ, ND, T>`) |
| `design::DisturbanceSpec<S>` | `design::DisturbanceModel<S>` |

## LQ designs and laws

| 0.3 | 0.4 |
| --- | --- |
| `design::lqr(sys, LQRConfig{.Q, .R, .u_lim})` | `design::state_feedback(sys, {.Q, .R}, design::InputLimits{...})` (weights type `LQRWeights`) |
| `design::lqi(sys, {.Q, .R, .Q_integral = Qi})` | `design::state_feedback(sys, {.Q, .R}, design::IntegralAction{.Q = Qi})` |
| `design::lqg(sys, w, noise)` | `design::state_feedback(sys, w, noise)` (`design::KalmanNoise`) |
| `design::lqgi(...)` | `design::state_feedback(sys, w, design::KalmanNoise{...}, design::IntegralAction{...})` |
| `design::oflqg(...)` | `design::state_feedback(sys, w, design::KalmanNoise{...}, design::InputDisturbance{.walk = q})` (or another disturbance model) |
| `design::lqg_from_parts(kest, reg)` | One `design::state_feedback` call (`matlab::lqgreg(kest, k)` still assembles the two halves) |
| `LQR law{K}`, `LQR law{place_result}` | `design::state_feedback(plant, Ts, design::Poles{...})` or `design::Gain{.K = K}` |
| `design::discrete_lqr`, `continuous_lqr`, `place`, `lqr_gain` | `matlab::dlqr`, `lqr`, `place`, `acker` for bare gains (`design::dare` and `care` remain public) |
| `design::OFLQGResult` | `design::StateFeedbackResult` (shared by all LQ designs) |
| `DisturbanceModel{.Bd, .Cd, .outputs}` | `design::CustomDisturbance{.Bd, .Cd, .outputs, .walk}` (since 0.4.1, `design::DisturbanceModel` is the concept that every disturbance model meets, 0.4.0's `DisturbanceSpec`) |
| `IntegralAction::outputs` as a member array | A C array, now the last field. The braces give its length: `.outputs = {0, 2}` |
| `law.tracking_time` (public member) | `law.tracking_time()`; set a new one with `set_gains(res)` |
| `law.getK()` by reference | `law.getK()` by value |
| `law.last_command()` on LQ / MPC | `law.applied()` |
| Template parameters `NRU`, `NRY` | `NID`, `NOD` (`MHEResult::nid`, `nod`) |

## Filters

| 0.3 | 0.4 |
| --- | --- |
| `design::kalman(plant, Ts, InputDelay{theta}, noise)` | `design::kalman(plant, Ts, noise, InputDelay{theta})` (the noise comes right after `Ts`, so bare braces take their size from it: `{.Q = Qc, .R = R}`) |
| `design::place_observer(plant, Ts, poles)` | `design::observer(plant, Ts, {p1, p2, ...})` |
| `design::reduced_order_observer` | `design::observer` (full order) |
| `res.kalman` on LQ or MPC result | `res.observer` |
| `KalmanFilterConfig` | `KalmanFilter kf{sys, {.Q = Q, .R = R}, x0, P0}` |
| EKF / UKF config structs (per-step `Q`) | `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}, x0, P0}` (`Qc` is a density; an old per-step `Q` is about `Q / Ts`) |
| `UKF` | `UnscentedKalmanFilter` |
| `design::eskf_imu(..., Ts)`, `ins_eskf_design` | `design::eskf_imu(...)` and `design::ins_eskf(...)` without `Ts`, taking `design::AttitudeNoise` or `design::InsNoise` |
| `Complementary`, `filters/complementary.hpp` | `ComplementaryFilter<T, T>` |
| `damp::estimation::dob`, `classical_dob`, `state_variable_filter` | `design::dob({.bandwidth, .leak_time}, Ts, opts...)`, `design::classical_dob<NQ>(plant, Ts, {.q_bandwidth}, opts...)`, `design::state_variable_filter(w, Ts)` (`w` in rad/s); the runtimes are in `damp::` |
| `Filtered` | `FilteredSignal` |
| `rls_vector(RlsConfig{...})` → `RlsVector` | `design::rls<NP>({.memory = tau, .p0}, Ts, opts...)` → `RLS<NP, T>` |
| `EncoderTrackerConfig`, `RelayAutotuneConfig` | `design::encoder_tracker({.bandwidth}, Ts, opts...)`, `design::relay_test({.amplitude, .hysteresis}, Ts, opts...)` |
| `innovation()` on the `Law` of any filter | Needs `design::InnovationRecord{}` on the `Law` and `::Tunable` of a `constexpr` design (`::Dense` always keeps it) |

## PID and the SISO laws

| 0.3 | 0.4 |
| --- | --- |
| `pid.control(r, y)` (and other SISO `control()`) | `step(r, y)` |
| `design::simc`, `amigo_kappa_tau`, `pidtune`, `pid_pole_placement` | `design::pid(model, Ts, rule, opts...)` with `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement`, or `Poles{...}` |
| `ziegler_nichols`, `tyreus_luyben`, `cohen_coon`, `lambda_tuning` | `SIMC`, `AMIGO`, or `LoopShape` |
| PID gains you already have | `design::pid(design::Parallel{.Kp, .Ki, .Kd}, Ts, opts...)` or `Standard{...}` |
| `Kbc` | `design::AntiWindup{.tracking_time = Kbc / Ki}` (without a tracking time, the law uses conditional integration) |
| `pid.disable(u)`, `enable()`, `PIDRuntimeMode`, `track(u, y)` | `pid.track(u, r, y)` |
| `ContinuousPID` | `PIDController::step(r, y, dt)` |
| `design::pr({.Kp, .Ki, .w0, .wc, .Tt}, Ts)` | `design::pr({.Kp, .Ki, .w0, .wc}, Ts, design::AntiWindup{.tracking_time = Tt})` |
| `HarmonicSuppressor`, `pr_harmonics` | `design::pr(spec, Ts, design::Harmonics{{1, 5, 7}})` |
| `design::smc(spec)` with `Ts = 0` | `design::smc({.lambda, .k, .b0, .phi}, Ts, opts...)` (`Ts` must be finite and positive) |
| STSMC `control_sliding(s)` | `step_sliding(s)` |
| `smith_predictor_from_fopdt`, `smith_predictor_from_pid` | `design::smith_predictor(FOPDT{.K, .tau}, Ts, InputDelay<N>{theta}, primary, opts...)` |
| `ESCSpec::dither_freq_hz`, `hp_cutoff_hz`, `lp_cutoff_hz` | `dither_omega`, `hp_omega`, `lp_omega` (in rad/s) |
| `SwitchedController::last_u()` | `last_command()` |
| PLL loop gains | `design::pll(f_nom, Ts, {.bandwidth, .damping}, opts...)` |
| `FOController::tune(w, b)`, `disable()` / `enable()` | `motor::current_loop_pi(L, R, wc, Ts, opts...)` per axis, `set_gains(d, q)`, `track()` |
| `design::fir1`, `fir1_hz`, `fir_window` | `design::fir<MaxTaps>(n_taps, fc_hz, Ts, ...)` (`matlab::fir1(n, Wn)` for the MATLAB® form) |

## Limits and gains

| 0.3 | 0.4 |
| --- | --- |
| `law.u_lim = ...`, `LQRConfig::u_lim`, `MPCConstraints::u_lim` | `design::InputLimits{.lower = {...}, .upper = {...}}` among the design's options; at run time, `set_limits(lim)` |
| `du_lim`, a move per tick | `design::InputRateLimits{.lower, .upper}`, a rate per second: divide the old value by `Ts` |
| `integral_lim`, `demand_lim`, `disturbance_lim` members | `IntegralAction{.limits}`, `DemandLimit{.state, .outer, .lower, .upper}`, `DisturbanceLimits{...}`; read and set them with `limits()` / `set_limits()` |
| Public PID gain members | `gains()` / `set_gains(g)` |
| Public `Bounds` members on controllers | `limits()` returns them, and `set_limits()` refuses one that is not a box |

## MPC

| 0.3 | 0.4 |
| --- | --- |
| `design::ofmpc(...)` | `design::mpc<NP, NC>(plant, w, design::KalmanNoise{...}, <disturbance model with .walk>)` |
| `MPCConstraints` fields | `OutputLimits{.outputs, .lower, .upper}`, `StateLimits{.states, .lower, .upper}`, `InputLimits`, `InputRateLimits` |
| `MPCWeights::Qy_terminal`, `terminal`, `MPCTerminal` | `design::DareCost{}` (default), `design::InvariantSet<N>{...}`, `design::TerminalWeight{.Qy}` |
| `max_qp_iterations` | `design::QPIterations{n}` |
| `design::mpc<NP, NC, NT>` | `design::mpc<NP, NC>`, with `NT` in `InvariantSet<NT>` |
| `MPCWeights::u_target` | `law.set_input_target(u)`, `clear_input_target()` |
| An MPC that tracks every output by default | `design::TrackedOutputs{}`. Without it, and without a disturbance model, the MPC is a regulator with no `r` |
| `MPCLimits<NU, NYC, NXC, ...>` | `MPCLimits<NU, NXC, NYC, T, ND, NDU>` |
| `res.mpc.to_ss()` | `res.to_ss()` |
| `MPC::state_estimate()` on measured-state MPC | Removed: the state is the reading |

## Deploying

| 0.3 | 0.4 |
| --- | --- |
| `Law<kRes, T>`, with its gains in members | `Law<kRes, T>`, with its gains and limits constants of the type. `Law<kRes, T>::Tunable` holds them in members, to retune within the design's structure |
| `Law<kRes, T>::Runtime` | `Law<kRes, T>::Dense law{kRes.as<T>()}` |
| `Law<kRes, T>` of a design made at start-up | Does not compile. Deploy it as its runtime, `Law<kRes, T>::Dense law{kRes.as<T>()}` or `LQR law{res.as<float>()}` |

## Models and matrices

| 0.3 | 0.4 |
| --- | --- |
| `Matrix<2, 2>{{1.0}}` (short literal zero-filled) | Give every entry, `Matrix{{1.0, 0.0}, {0.0, 1.0}}`. A short literal does not compile |
| `linearize<NX, NU, NY>(...)`, `simulate<NX, NU, NY>(...)` | `linearize(...)`, `simulate(...)` (sizes deduced) |
| `PlantDisturbance` on a plant without `G` and `H` | Name `G` and `H` on the plant |
| `ImpulseConfig::width_samples` | `width_s` in seconds, passed to `design::impulse(config, Ts)` |
