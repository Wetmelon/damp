# Migrating to 0.8

Version 0.8 is not released yet. This page gives the old spelling and the new one, by topic. The [CHANGELOG](../CHANGELOG.md) has every entry, and [design_calls.md](design_calls.md) has the options of each design. If you are upgrading from 0.6, start with [migrating_0.7.md](migrating_0.7.md).

Check these first. The unit changed with the name, so a value carried over compiles and **means another frequency, another phase, or another limit**:

- `.phase_boost` of `design::LeadSpec` and `LeadLagSpec`, `.demodulation_phase` of `design::ESCSpec`, and `.phase` of `design::Tone` and `SteppedSineSpec` are in degrees, where `.phase_max`, `.demod_phase`, and `.phase_rad` were in radians: multiply the old value by 180/π. Braces without the names, as in `LeadSpec{0.8, 20.0}`, compile with no change at all;
- `.phase` of `FrfPoint` reads in degrees, where `.phase_rad` was in radians;
- `.frequency` of `design::PRSpec`, `design::PRGains`, and `design::RepetitiveSpec` is in Hz, where `.w0` was in rad/s: divide the old value by 2π;
- `set_frequency(f)` on a `PRController` and a `RepetitiveController` takes Hz under the name it had, so an old call in rad/s still compiles. Give it a PLL's `frequency()` as it is, without the 2π;
- the limits on an LQI's or an LQGI's integrators are in `u`'s units, where they were on `ξ ≈ ∫e·dt`: multiply the old value by the magnitude of the integrator's gain. On a PID about an operating point they no longer count `u_op`.

These give **another design or another value** from the numbers you had. Compare the gains, or a [design report](guide.md#a-design-report-for-review), before you flash them:

- an `InputDelay` is what comes on top of the sample and hold, in every design. Where yours counted the hold's half period too, take it off: a loop ticked in a PWM interrupt has `1.0 * kTs`, where the docs asked for `1.5 * kTs`, and a `0.5 * kTs` beside an `FOPDT` goes, as `SIMC` and `AMIGO` add it themselves;
- `design::SIMC{}` without a `.tau_c` takes the loop's dead time for it, Skogestad's own choice, where it was 0. Write `.tau_c = 0.0` for the old, faster tuning;
- a design at `Ts` computes its gains on the plant sampled and held there: a PID by `LoopShape` or `PolePlacement`, `design::lead`, `lag`, `lead_lag`, `pll`, and `encoder_tracker`, and `motor::current_loop_pi`. The gains were the continuous loop's, so they move the more the closer the loop's bandwidth is to the sample rate;
- `design::adrc` puts its poles at the sampled image of its bandwidth, and its commands differ by up to a few percent;
- an MPC's `.Ru` weighs the input at every step of the horizon, where a move that is held for many steps was weighed once. A design with an `.Ru` and fewer moves than steps gives other commands;
- an MPC that is given a `Preview` of `y_ref` ends its plan about the last value of the preview, where it was the first;
- `ESO::disturbance_estimate()` is f̂/b₀, in the units of the input. Take out a division by b₀ of your own. f̂ is the last entry of `state()`.

## A frequency is in Hz

A `frequency` is in Hz, always. A quantity in rad/s is a `bandwidth`, a `crossover`, or an `omega…`.

| 0.7 | 0.8 |
| --- | --- |
| **Unit:** `design::pr({.Kp = 1.0, .Ki = 200.0, .w0 = 2.0 * pi * 50.0, .wc = 10.0}, kTs)` | `design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 10.0}, kTs)`, the frequency in Hz and the bandwidth still in rad/s |
| **Unit:** `gains().w0` on a `PRController`, `res.gains.w0` | `gains().frequency`, `res.gains.frequency`, in Hz |
| **Unit:** `pr.set_frequency(2.0f * pi * pll.frequency())` | `pr.set_frequency(pll.frequency())` |
| **Unit:** `design::repetitive({.w0 = 2.0 * pi * 50.0}, kTs)` | `design::repetitive({.frequency = 50.0}, kTs)` |
| **Unit:** `rc.set_frequency(2.0f * pi * pll.frequency())` on a `RepetitiveController` | `rc.set_frequency(pll.frequency())` |
| `gains().wc` on a `PRController`, `res.gains.wc` | `gains().bandwidth`, `res.gains.bandwidth`, in rad/s as before |

## A phase is in degrees

A phase is in degrees, always, as a phase margin is. An angle stays in radians: a joint's, an attitude, and the angle a tone is at now, from `phase()` on a `Goertzel` and a `SOGIFLL`. A PLL's `phase()` is a `TurnPhase` as before.

| 0.7 | 0.8 |
| --- | --- |
| **Unit:** `design::LeadSpec{.phase_max = pi / 4.0, .wc = 20.0}`, and `LeadLagSpec` | `design::LeadSpec{.phase_boost = 45.0, .crossover = 20.0}` |
| **Unit:** `.demod_phase` of `design::ESCSpec` and `ESCResult` | `.demodulation_phase` |
| **Unit:** `.phase_rad` of `design::Tone`, `design::SteppedSineSpec`, and `FrfPoint` | `.phase` |
| `.phase_margin_deg` of `FrfMargins` and `analysis::DiskMarginResult` | `.phase_margin`, in degrees as before |
| `.phase_deg` of a Bode, a Nichols, and an impedance point | `.phase`, in degrees as before |
| `analysis::unwrap_phase_deg(phases)` | `analysis::unwrap_phase(phases)`, in degrees as before |

## Acronyms are in capitals

A type's name has its acronyms in capitals, as `MPCResult` and `PIDController` always had. Only the names change.

| 0.7 | 0.8 |
| --- | --- |
| `LqShape`, `MpcShape`, `MheShape` | `LQShape`, `MPCShape`, `MHEShape` |
| `FirFilter`, `design::FirSpec`, `FirBandSpec`, `FirResult`, `FirType`, `FirWindow` | `FIRFilter`, `design::FIRSpec`, `FIRBandSpec`, `FIRResult`, `FIRType`, `FIRWindow` |
| `NlmsFilter`, `design::NlmsSpec` | `NLMSFilter`, `design::NLMSSpec` |
| `InsNavigator`, `InsState`, `design::InsNoise`, `ImuSample` | `INSNavigator`, `INSState`, `design::INSNoise`, `IMUSample` |
| `AdmmSolver` | `ADMMSolver` |
| `design::DareCost`, `DareMethod` | `design::DARECost`, `DAREMethod` |
| `FrfPoint`, `FrfMargins`, `FrfFeatureKind`, `FrfFeatureResult` | `FRFPoint`, `FRFMargins`, `FRFFeatureKind`, `FRFFeatureResult` |
| `SisoController`, `SisoLaw` | `SISOController`, `SISOLaw` |
| `Lut1D`, `Lut2D`, `Lut3D`, `AdaptiveLut1D` | `LUT1D`, `LUT2D`, `LUT3D`, `AdaptiveLUT1D` |
| `SsFeed` | `SSFeed` |
| `sim::CachedZoh` | `sim::CachedZOH` |

## A function has the name of what it gives

| 0.7 | 0.8 |
| --- | --- |
| `mat::compute_eigenvalues(A)` | `mat::eigenvalues(A)` |
| `mat::lu_decomposition(A)`, `mat::qr_decompose(A)` | `mat::lu(A)`, `mat::qr(A)` |
| `damp::ss2tf(sys)`, `design::ss2tf(sys)` | `to_transfer_function(sys)`. `matlab::ss2tf` stays |
| `FrictionParams` | `FrictionSpec` |
| `.n_taps` of a `design::FirResult`, and `n_taps()` of its filters | `.taps`, and `taps()` |

## One name has one meaning

These names changed and nothing else did: the units and the values are the same, and an old name does not compile. A pair of poles is an `omega_n`, in rad/s, and a `damping_ratio`, and a filter's corner is a `cutoff`, in Hz.

| 0.7 | 0.8 |
| --- | --- |
| `.wc` of `design::LoopShape`, `LeadSpec`, `LagSpec`, and `LeadLagSpec` | `.crossover` |
| `design::ADRCGains{.wc, .wo, .b0}`, also as `res.adrc_gains` | `design::ADRCSpec{.bandwidth, .observer_bandwidth, .b0}`, `res.adrc_spec` |
| `design::ESOGains{.wo, .b0}`, and `.wo` of `ESOResult` | `design::ESOSpec{.bandwidth, .b0}`, `.bandwidth` |
| `.q_bandwidth` of `design::DOBSpec` | `.bandwidth` |
| `.natural_frequency` of `design::EncoderTrackerSpec` | `.bandwidth` |
| `.natural_frequency` and `.damping` of `design::PLLSpec` | `.omega_n` and `.damping_ratio` |
| `.omega` and `.zeta` of `design::PolePlacement` | `.omega_n` and `.damping_ratio` |
| `.zeta` of `ResonantMode`, `.require_valid_zeta` of `design::ModeExtractorSpec` | `.damping_ratio`, `.require_damping_ratio` |
| `.corner` of `design::StateVariableFilterSpec` | `.cutoff`, in Hz as before |
| `.hp_omega` and `.lp_omega` of `design::ESCSpec` and `ESCGains` | `.highpass_omega` and `.lowpass_omega`, in rad/s as before |
| `.gain_margin` of `design::STSMCSpec` | `.gain_factor` |
| `.Qc` of `design::ESKFResult` | `.Q`, the same density |
| `tracker.omega()` on an `EncoderTracker` | `tracker.velocity()`, in counts/s as before |
| `seek.operating_point()` on an `ExtremumSeekingController` | `seek.optimum()` |
| `design::OperatingPointLimits` | `design::OptimumLimits` |
| `limits().operating_point` on an `ExtremumSeekingController` | `optimum_limits()` ([below](#a-laws-limits-are-its-designs-options)) |
| `law.applied()` on an LQ law or an MPC | `law.last_command()`, the same value: the command, or after a `back_calculate` the input it reported. An `ADRC`'s `last_command()` stays the command, and its `applied()` is gone |
| `InnovationGate<float>{.max_nis = 9.21F}` | `design::InnovationGate{.max_nis = 9.21F}`; braces alone after a reading stay as they are |
| `.frequency` of `analysis::DiskMarginResult` and `analysis::HinfNormResult` | `.omega` |
| `.natural_freq` of `analysis::PoleInfo` | `.omega_n` |
| `.freq_hz` of `design::Tone` and `FrfPoint` | `.frequency` |
| `.f_start_hz` and `.f_end_hz` of `design::ChirpSpec` | `.start_frequency` and `.end_frequency` |
| `.frequencies_hz` of `design::SteppedSineSpec` and `FrequencyResponseEstimatorResult` | `.frequencies` |
| `frequency_hz()` on a `SteppedSine`, `.frequency_hz` of `ResonantMode` | `frequency()`, `.frequency` |
| `.gain_crossover_hz` and `.phase_crossover_hz` of `FrfMargins` | `.gain_crossover_frequency` and `.phase_crossover_frequency`, in Hz. The `.gain_crossover` and `.phase_crossover` of `design::LoopMargins` are in rad/s |
| `EncoderGateConfig` | `EncoderGateSpec` |
| `AdmmSettings` | `ADMMSpec` |
| `sim::EventSimConfig` | `sim::HybridSimulationOptions` |

## An MPC's cost

| 0.7 | 0.8 |
| --- | --- |
| `MPCCost{.Rdu = 0.1}`, `MPCCost{.Qy = 1.0, .Ru = 0.5}` | `MPCCost{.Qy = {}, .Rdu = 0.1}`, `MPCCost{.Qy = 1.0, .Rdu = {}, .Ru = 0.5}`: `{}` is the weight's default |
| `MPCCost{.Qy = 1.0, .Rdu = 0.1, .slack_weight = 1e6}` | `MPCCost{.Qy = 1.0, .Rdu = 0.1}`, and `SlackWeight{1e6}` among the options |

## An MPC's `Law` is constant

| 0.7 | 0.8 |
| --- | --- |
| `law = res.as<float>()` on the `Law<kRes, float>` of an MPC on the measured state | `Law<kRes, float>::Dense law{kRes.as<float>()};`, which a design of the same shape is assigned to |
| `Law<kRes, float>` and `Law<kRes, float>::Tunable` of an MPC on the measured state are one type | Two: the `Law` keeps the QP's data in flash |

## An MHE's `Law` is constant

| 0.7 | 0.8 |
| --- | --- |
| `law = res.as<float>()` on the `Law<kRes, float>` of an MHE | `Law<kRes, float>::Dense law{kRes.as<float>()};`, which a design of the same shape is assigned to |
| `Law<kRes, float>` and `Law<kRes, float>::Tunable` of an MHE are one type | Two: the `Law` keeps the QP's data in flash |
| `Law<kRes, float>` of a `design::mhe` made at start-up | `Law<kRes, float>::Dense law{kRes.as<float>()};`, as on every other design. The `Law` does not compile |
| `res.window.information[k]` | `res.window.first[k]`: the factor of the block, or with a `RecursiveArrival` the lower-triangular factor `G` of the information, `G Gᵀ` |

## An MHE's type says whether it has a `RecursiveArrival`

| 0.7 | 0.8 |
| --- | --- |
| `mhe.reset(x0, P0)` on a design without a `design::RecursiveArrival`, which returned false | It does not compile: use `mhe.reset(x0)`, or give the design the option |
| `res.recursive_arrival` | `res.shape.recursive_arrival()` |
| `MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8}, float>` for a design with the option | `MHE<MHEShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8, .parts = Holds::recursive_arrival}, float>` |

## A law's limits are its design's options

`set_limits` takes the options that the design call takes, one or more, and keeps the limits that the call leaves out. A getter for each kind returns the option in force. The structs that carried them (`PIDLimits`, `PRLimits`, `ESCLimits`, `SMCLimits`, `STSMCLimits`, `LeadLagLimits`, `SwitchedLimits`, `DOBLimits`, `RLSLimits`, `RelayLimits`, `StateFeedbackLimits`, `ObserverLimits`, `MPCLimits`, and `MHELimits`) are gone, and so is `limits()`. `res.limits` of a design's result stays.

| 0.7 | 0.8 |
| --- | --- |
| `auto l = pid.limits(); l.actuator = {.lower = {-1.0f}, .upper = {1.0f}}; pid.set_limits(l);`, and on a `PRController`, a lead-lag, an SMC, an STSMC, an ESC, a relay test, a `SwitchedController`, a `SmithPredictor`, an LQ law, and an `ADRC` | `pid.set_limits(design::ActuatorLimits{.lower = -1.0f, .upper = 1.0f});` |
| `l.actuator_rate = …` | `set_limits(design::ActuatorRateLimits{…})` |
| `l.integral = …` on a PID, `l.resonant = …` on a PR | `set_limits(design::IntegralLimits{…})` |
| **Unit:** `l.integral = …` on an LQI or an LQGI | `set_limits(design::IntegralLimits{…})`, in `u`'s units, one entry per input ([below](#an-integrals-options-are-the-same-on-every-law)) |
| `l.demand = design::DemandLimit{…}`, `l.demand = {}` | `set_limits(design::StateLimits{…})`, and `set_limits(design::StateLimits{.states = {2}})` turns it off |
| `l.optimum = …`, `l.disturbance = …` on a DOB, an LQG, a `FixedGainObserver`, a `KalmanFilter`, an MPC, and an `MHE`, `l.parameters = …` on an RLS | `set_limits(design::OptimumLimits{…})`, `set_limits(design::DisturbanceLimits{…})`, `set_limits(design::ParameterLimits{…})` |
| `law.limits().actuator.upper(0)` | `law.actuator_limits().upper[0]`, and `actuator_rate_limits()`, `integral_limits()`, `optimum_limits()`, `disturbance_limits()`, `state_limits()`, and `parameter_limits()` |
| `auto l = mpc.limits(); l.output.upper(0) = 1.2f; mpc.set_limits(l);`, and `l.state`, `l.coupled`, and on an `MHE` `l.state` | `auto y = mpc.output_limits(); y.upper(0) = 1.2f; mpc.set_limits(y);`, and `state_limits()` and `coupled_limits()`. The option holds the design's list, matrices, and softness, and one with others is refused |
| `pll.limits()`, and on a `SOGIFLL` | `pll.frequency_limits()` |
| `foc.set_limits(d, q)` with a `PIDLimits` for each axis | `foc.set_limits(design::ActuatorLimits{…}, design::ActuatorLimits{…})`, one option for each axis a call |
| `set_limits` returns false for a limit that a `::Tunable`'s design left out | It does not compile. Give the limit in the design, or use `::Dense`, which on an MPC and an MHE takes those on `u` and `d̂` |

## An integral's options are the same on every law

`IntegralLimits`, `AntiWindup`, and `SetpointWeights` are options of `design::pid` and of `design::state_feedback` beside an `IntegralAction`, and the first two of `design::pr`. `IntegralLimits` bounds the integral's own share of the command, in `u`'s units, one range per input.

| 0.7 | 0.8 |
| --- | --- |
| `design::AntiWindup{.tracking_time = 0.05, .limits = {.lower = {-0.6}, .upper = {0.6}}}` on a PID, a PR, and a Smith predictor | `design::IntegralLimits{.lower = -0.6, .upper = 0.6}, design::AntiWindup{.tracking_time = 0.05}` |
| **Value:** those limits on a PID about an operating point, which bounded `u_op + I` | They bound `I` alone: take `u_op` off each end |
| **Unit:** `design::IntegralAction{.Q = 80.0, .limits = {.lower = {-0.5}, .upper = {0.5}}}`, on `ξ`, per integrator | `design::IntegralAction{.Q = 80.0}, design::IntegralLimits{.lower = -s, .upper = s}`, on `−K_ξ·ξ`, per input. With one integrator and one input, `s` is `0.5` times the magnitude of `res.integral_gain()(0, 0)` |
| `design::IntegralAction{.Q = 80.0, .tracking_time = 0.05}` | `design::IntegralAction{.Q = 80.0}, design::AntiWindup{.tracking_time = 0.05}` |
| `design::IntegralAction{.Q = 80.0, .reference_weight = 0.0}` | `design::IntegralAction{.Q = 80.0}, design::SetpointWeights{.b = 0.0}` |
| `IntegralAction<double, double, 1>`, `IntegralAction<design::Unset, double, 0, double>` | `IntegralAction<double, 1>`, `IntegralAction<design::Unset, 0, double>`: the scalar of the limits is gone |

## A limit, a softness, and a `Bounds` name their ends

An `ActuatorLimits`, an `ActuatorRateLimits`, an `IntegralLimits`, a `DisturbanceLimits`, a `ParameterLimits`, an `OptimumLimits`, and a `FrequencyLimits` do not compile without the names of their ends. `ActuatorLimits{12.0}` was a command of at least 12, with no upper limit ([#825](https://github.com/Wetmelon/damp/issues/825)).

The `.softness` of an `OutputLimits`, a `StateLimits`, or a `CoupledLimits` does not compile without the names of its ends. A value alone set the lower end and left the upper one at its default ([#823](https://github.com/Wetmelon/damp/issues/823)).

A `Bounds` does not compile without the names of its ends either, for the same reason ([#827](https://github.com/Wetmelon/damp/issues/827)).

| 0.7 | 0.8 |
| --- | --- |
| `ActuatorLimits{12.0}`, which was a lower end alone | `ActuatorLimits{.lower = -12.0, .upper = 12.0}` for ±12 |
| `ActuatorLimits{{-1.0}, {1.0}}`, `FrequencyLimits{45.0, 55.0}` | `ActuatorLimits{.lower = -1.0, .upper = 1.0}`, `FrequencyLimits{.lower = 45.0, .upper = 55.0}` |
| `.softness = 0.0`, `.softness = {0.0}`, which made the lower end hard | `.softness = {.lower = {0.0}, .upper = {0.0}}` for two hard ends, `{.lower = {0.0}}` for the law you had |
| `.softness = {{a}, {b}}` | `.softness = {.lower = {a}, .upper = {b}}` |
| `Bounds<1>{12.0}`, which was a lower end alone | `Bounds<1>::symmetric(12.0)` for ±12 |
| `Bounds<2>{{-1.0, 0.0}, {1.0, 5.0}}` | `Bounds<2>{.lower = {-1.0, 0.0}, .upper = {1.0, 5.0}}` |

## A limit on a state is `StateLimits` on every design

`design::DemandLimit` is `design::StateLimits`, the option that `design::mpc` and `design::mhe` take. On `design::state_feedback` it needs `.outer`, as before.

**Value:** the limits now count the state's own reference. A target (`TrackedOutputs`, a disturbance model) or an `x_ref` that moved the state's reference moved the limits with it: at ±0.26 and a commanded 0.1, the law could ask for 0.36. It now asks for 0.26 at most. A law whose reference holds the state at 0, or at the operating point, commands what it did.

| 0.7 | 0.8 |
| --- | --- |
| `design::DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26}` | `design::StateLimits{.states = {2}, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26}` |
| `design::DemandLimits{…}`, with a cap on the integrator alone, `{.state = 2, .outer = {4}, .upper = 0.14}` | One `StateLimits`, and a `design::IntegralLimits` of the gain on the state times 0.14 ([lq_state_limits.md](lq_state_limits.md)). Caps on other nested sets of terms are gone |
| `LqShape{…, .nc = 2}` | Leave `.nc` out |

## A filter built from its model takes its start as options

A `KalmanFilter`, an `ExtendedKalmanFilter`, an `UnscentedKalmanFilter`, and a `FixedGainObserver` built from a model take the options `design::kalman` takes for its start, in any order, each left out alone. The defaults are what they were, 0 and the identity. A start that is not finite now makes the filter not `valid()`, as a P0 that is not a covariance does.

| 0.7 | 0.8 |
| --- | --- |
| `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}, x0, P0}`, and `UnscentedKalmanFilter` | `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}` |
| `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}, {}, P0}` | `ExtendedKalmanFilter ekf{f, kTs, {.Q = Qc}, design::InitialCovariance{.P0 = P0}}` |
| `UnscentedKalmanFilter ukf{f, kTs, {.Q = Qc}, x0, P0, UnscentedParams<float>{.alpha = 1.0f}}` | `UnscentedKalmanFilter ukf{f, kTs, {.Q = Qc}, …, design::SigmaPoints{.alpha = 1.0f}}`, with or without a start |
| `ukf.params()` | `ukf.sigma_points()` |
| `KalmanFilter kf{sys, {.Q = Q, .R = R}, x0, P0}` | `KalmanFilter kf{sys, {.Q = Q, .R = R}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}` |
| `FixedGainObserver obs{sys, M, x0}` | `FixedGainObserver obs{sys, M, design::InitialEstimate{x0}}` |
| `ErrorStateKalmanFilter<15, float> eskf{{.Qc = Qc, .P0 = P0}}`, `ErrorStateKalmanFilterConfig` | `ErrorStateKalmanFilter eskf{design::KalmanNoise{.Q = Qc}, design::InitialCovariance{.P0 = P0}}`, the size and the scalar from `Qc` |
| `InsNavigator<float> nav{{.Qc = Qc, .P0 = P0}, R_pos, frame, g}` | `INSNavigator nav{design::KalmanNoise{.Q = Qc, .R = R_pos}, design::InitialCovariance{.P0 = P0}, frame, g}` |

A filter's noise is read under the name it is set with:

| 0.7 | 0.8 |
| --- | --- |
| `process_noise_density()`, `process_noise_covariance()` | `process_noise()`, the Q the filter was given: a density on a continuous model, a covariance per step on a discrete one |
| `measurement_noise_covariance()` on a `KalmanFilter` | `measurement_noise()` |
| `obs.limit_disturbance(lim)` on a `FixedGainObserver` | A `design::DisturbanceLimits` among the design's options, or `obs.set_limits(design::DisturbanceLimits{…})` |

## Identification has a folder of its own

Code that includes `damp/control.hpp` does not change, and neither does a name or a namespace. A header included by name moved:

| 0.7 | 0.8 |
| --- | --- |
| `damp/estimation/excitation.hpp`, `damp/estimation/excitation/…` | `damp/identification/excitation.hpp`, `damp/identification/excitation/…` |
| `damp/estimation/frequency_response.hpp`, `parameter_estimation.hpp`, `relay_autotune.hpp`, `rls.hpp`, `state_variable_filter.hpp`, `fopdt_fit.hpp` | The same names in `damp/identification/` |
| `damp/estimation/friction_identification.hpp` | `damp/identification/friction.hpp` |
| `damp/estimation/sqrt_covariance.hpp`, for `UpdateStatus` or `InnovationGate` | `damp/estimation/update_status.hpp`, `damp/estimation/innovation_gate.hpp`. The rest was internal, and is in `detail/` |

## A law's filter is `estimator` in its design too

| 0.7 | 0.8 |
| --- | --- |
| `res.observer`, the filter's design in the result of `design::state_feedback` or `design::mpc` | `res.estimator`, as on the law, `law.estimator` |
| `QPIterations{.budget = 40}` | `QPIterations{.max_iterations = 40}`; `QPIterations{40}` stays |
| `max_qp_iterations` in an MPC's or an MHE's result | `max_iterations` |
| `ff.B_pinv`, `inverse.x_hold`, and the other maps of a `StateFeedforward` or an `OutputInverse` | the design's result has them. The runtimes' members are private, as on every other: `set_gains(res)` installs a design, which it checks |

## A function that takes a `PatternMatrix` takes its type

`PatternMatrix<kF, T>` is spelled as it was, and is now an alias, so a function template can no longer deduce the pattern `kF` from it. It is so since 0.7.1.

| 0.7 | 0.8 |
| --- | --- |
| `template<const auto& P> void fill(PatternMatrix<P, float>& F)` | `template<typename Sparse> void fill(Sparse& F)`, with `Sparse::pattern` for the pattern |

## A composite has one scalar

`SwitchedController` takes the scalar of its laws, so the last template argument, which named it, is not needed. Laws in two scalars do not compile.

| 0.7 | 0.8 |
| --- | --- |
| `SwitchedController<Normal, Test, Backup, double>` | `SwitchedController<Normal, Test, Backup>`, or `SwitchedController ctrl{normal, test, backup};` |

## A cascade is a design

`design::cascade` joins two designs, of any kind and any number of inputs, and deploys as one `Law`. The class `Cascade` is now its runtime, and no longer takes two runtime laws. Periods that do not fit are refused by the design, `DesignStatus::invalid_sample_time`. While the inner law is on a limit, the outer law is now told that its command was where the inner measurement is, and no further back than the last command that went out with the inner law on no limit, where it was told that last command. A limit inside the inner law, an LQI's `StateLimits` or an MPC's `OutputLimits`, counts too.

| 0.7 | 0.8 |
| --- | --- |
| `Cascade<Law<kSpeed, float>, Law<kCurrent, float>> cascade;` | `constexpr auto kDrive = design::cascade(kSpeed, kCurrent);` and `Law<kDrive, float> cascade;` |
| `Cascade<Law<kSpeed, float>, Law<kCurrent, float>> cascade{design::InnerTicks{10}};` | `design::cascade(kSpeed, kCurrent, design::InnerTicks{10})`, or `design::cascade(kSpeed, kInner)` with the `design::close_loop` result the speed law was designed on |
| `Cascade cascade{outer, inner};` of two laws designed at start-up | `Cascade cascade{design::cascade(outer_res, inner_res)};`, from the two results |
| `Cascade<Outer, Inner>` of a runtime of your own, or of a `SwitchedController` | `u = inner.step(outer.step(r, y_outer), y_inner)`, and report the inner law's clamp with `outer.back_calculate(…)` |
| `cascade.step(r, y_outer, y_inner)`, `track`, `back_calculate`, `outer()`, `inner()`, and `inner_ticks()` | The same |

## A result that holds a model is named by the model's type

A call does not change, unless it spells the sizes as template arguments. Code that writes one of these types out changes too, such as a member that holds the result.

| 0.7 | 0.8 |
| --- | --- |
| `DiscretizationResult<2, 1, 1>`, and `StateScaling`, `StateTransformResult`, `StaircaseFormResult`, `design::BalancedRealizationResult`, and `design::MinimalRealizationResult` | `DiscretizationResult<StateSpace<2, 1, 1>>`, and the same for each |
| `design::BalancedReductionResult<2, 1, 1>`, a model reduced to two states | `design::BalancedReductionResult<2, StateSpace<3, 1, 1>>`, with the type of the model it was reduced from |
| `matlab::estim<2, 1, 1>(sys, L)`, `analysis::norm_h2<2, 1, 1>(sys)`, and any other function on a `StateSpace` with its sizes spelled | `matlab::estim(sys, L)` and `analysis::norm_h2(sys)`: they come from the model |

## An `AdaptationGate` takes a spec

Its settings have names, and two new ones: `.settled_count`, with `.settled_share`, waits for an estimate that has settled, and `.worthwhile_share` for one that is worth a new design. Both are off when left out. With either, call `evaluate()` once a period.

| 0.7 | 0.8 |
| --- | --- |
| `AdaptationGate gate{0.8f, ColVec{0.5f, 0.1f}};` | `AdaptationGate gate{AdaptationGateSpec{.max_step = {0.5f, 0.1f}, .min_confidence = 0.8f}};` |

## An ADRC is an LQ law

`design::adrc` gives a `StateFeedbackResult`, which runs as `ADRC` and has the members of every LQ law ([#91](https://github.com/Wetmelon/damp/issues/91)). It designs any order, and takes a delay, a `Handover`, and the other options of `design::state_feedback` that mean something on its plant.

| 0.7 | 0.8 |
| --- | --- |
| `design::ADRCGains{.wc = 10.0, .wo = 50.0, .b0 = 1.0}` | `design::ADRCSpec{.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}` |
| `ADRCController adrc{res};`, `ADRCResult<2>` | `ADRC adrc{res};`, and `auto` for the result |
| `adrc.set_gains({.wc = 20.0f, .wo = 100.0f, .b0 = 1.0f})` | `adrc.set_gains(design::adrc<2>({.bandwidth = 20.0, .observer_bandwidth = 100.0, .b0 = 1.0}, kTs))` |
| `adrc.observer()`, whose last entry is f̂ | `adrc.state_estimate()`, and `adrc.disturbance_estimate()`, which is f̂/b₀ |

## An estimator's setters say whether they took the value

`set_state`, `set_error_state`, `set_covariance`, `reset(x0)`, and `reset(x0, P0)` return `false`, with nothing changed, for a value that is not finite or a covariance that is not one. So do the `reset(x)` of the filters, of `SlewLimiter`, and of `PhaseUnwrapper`. Each is `[[nodiscard]]`, so a call that drops the answer gets a warning ([#589](https://github.com/Wetmelon/damp/issues/589)).

| 0.7 | 0.8 |
| --- | --- |
| `filter.reset(x0);` | `if (!filter.reset(x0)) { … }`, or `static_cast<void>(filter.reset(x0));` where x0 is a constant |
| `law.disturbance_estimate()(0)` of one disturbance | `law.disturbance_estimate()`, a number |
| `law.set_gains(res)` with a design at another sample period | Refused, with `false`. Build the law again from the design |

## Two values have names

Three functions passed a `std::pair`, whose `.first` said little, and for which g++ for Arm prints a note at each call ([#832](https://github.com/Wetmelon/damp/issues/832)). They pass a struct now. `const auto [v, qv] = sogi.step(…)` and a point in braces, `{32650.0f, 273.15f}`, are written as before.

| 0.7 | 0.8 |
| --- | --- |
| `.first` and `.second` of `SOGI::step` and `MSTOGI::step` | `.in_phase` and `.quadrature`, of a `QuadraturePair` |
| `.first` and `.second` of `Quaternion::to_axis_angle()` | `.axis` and `.angle`, of an `AxisAngle` |
| A `std::pair` as a point of `design::steinhart_hart` | `design::ThermistorPoint{.resistance = 32650.0f, .temperature = 273.15f}`, or its two values in braces |

## The modulation is in the power pack

An inverter's modulation serves a grid as well as a motor, so it moved from `damp/motor/` to `damp/power/`, in `damp::power`. The duties are the same numbers, but a leg that a discontinuous scheme holds on a rail is at exactly 0 or 1.

| 0.7 | 0.8 |
| --- | --- |
| `#include "damp/motor/modulation.hpp"`, `motor::modulation_duty_cycles`, and the other names | `#include "damp/power/modulation.hpp"`, `power::modulation_duty_cycles`, and the other names |
| `motor::PwmScheme::Svpwm`, `Spwm`, `Thipwm`, `DpwmMax`, `DpwmMin`, and `Dpwm0` to `Dpwm3` | `power::PWMScheme::SVPWM`, `SPWM`, `THIPWM`, `DPWMMAX`, `DPWMMIN`, and `DPWM0` to `DPWM3` |
| `motor::svm_duty_cycles(v, v_dc)` | `power::modulation_duty_cycles(v, v_dc)`, whose default scheme is `SVPWM` |
| `motor::Modulator<float> mod{.scheme = s}`, `mod.duties(v, v_dc)` | `power::ThreePhaseVSI<float> vsi{.scheme = s}`, `vsi.modulate(v, {.v_dc = v_dc})` |
| `motor::SvmDuties`, `.is_clipped` | `power::ModulationDuties`, `.clipped` |
| `motor::linear_modulation_voltage(v_dc)` | `power::linear_voltage_limit(v_dc, scheme)`, or `vsi.vmax(v_dc)` |
| `motor::dpwm_zero_sequence(v_abc, v_dc, scheme, v_ab)` | `power::modulation_zero_sequence(v_abc, v_ab, v_dc, scheme)` |

## One model for every synchronous motor

`damp/motor/spm.hpp` held the formulas of a surface-magnet motor, each with the parameters as its arguments. `damp/motor/pmsm.hpp` has one model, `motor::PMSMModel`, for surface, interior, and reluctance motors, and the formulas are its functions. Speeds of a shaft are in turns/s in the whole motor pack.

| 0.7 | 0.8 |
| --- | --- |
| `#include "damp/motor/spm.hpp"` | `#include "damp/motor/pmsm.hpp"`, and `constexpr motor::PMSMModel kMotor{.R = R, .Ld = L, .Lq = L, .lambda = psi, .pole_pairs = 7};` |
| `motor::spm::flux_from_Kv(p, Kv)`, `flux_from_torque_constant(p, Kt)` | `motor::flux_from_Kv(Kv, p)`, `motor::flux_from_torque_constant(Kt, p)`, with the pole pairs last, as an integer |
| `motor::spm::torque_constant_from_flux(p, psi)`, `torque(p, psi, i_q)` | `kMotor.torque_constant()`, `kMotor.torque({.d = 0.0, .q = i_q})` |
| `motor::spm::iq_from_torque(T, p, psi)` | `kMotor.mtpa(T)`, a dq current, or `kMotor.current_reference(T, speed, limit)` inside the drive's limits |
| `motor::spm::steady_state_vdq(omega_e, Ldq, R, psi, i)`, `steady_state_voltage_magnitude(…)` | `kMotor.voltage(i, speed)`, and its `.abs()` |
| `motor::spm::max_torque_at_speed(omega_mech, …)`, `max_iq(omega_e, …)`, `torque_speed_envelope<N>(…)` | `kMotor.peak_torque(speed, {.v_max = v, .i_max = i})`, which weakens the field above the base speed, where the old functions held i_d at 0 |
| `motor::spm::motor_constant(Kt, R)` | `kMotor.torque(i) / sqrt(kMotor.copper_loss(i))`. The old one was √1.5 times too high, as it left the factor 3/2 out of the copper loss |
| `motor::constant_power_torque_limit(P, omega, T_peak)` | `min(T_peak, P / (2π·speed))`, or `motor::bus_current_ceiling` for a limit on the electrical power |

## The current loops of a motor are a design

`design::foc` takes the motor's model and a bandwidth, and its result deploys as `Law<kLoops, float>`, as every design does.

| 0.7 | 0.8 |
| --- | --- |
| `motor::FOController<float> foc{Ldq, R, lambda, current_loop_pi(Ld, R, wc, kTs), current_loop_pi(Lq, R, wc, kTs)}` | `constexpr auto kLoops = design::foc(kMotor, kTs, {.bandwidth = wc});` and `static constinit Law<kLoops, float> foc;` |
| `foc.step(i_ref, i, omega_e, Ts, Vmax).Vdq`, with the electrical speed in rad/s | `foc.step(i_ref, i, speed, v_max)`, with the shaft's speed in turns/s. It returns the voltage |
| `.is_saturated`, `.v_excess` | `foc.saturated()`, and `foc.last_command().abs() / v_max` |
| `foc.set_gains(d, q)`, `foc.set_model(Ldq, R, lambda)` | `foc.set_gains(design::foc(motor, Ts, {.bandwidth = wc}))`, on a `::Tunable` or a `FOController` |
| `foc.track(Vdq, i_ref, i, omega_e, Ts)` | `foc.track(v, i_ref, i, speed)` |
| `motor::voltage_circle_radius(Vdc, m)` | `power::linear_voltage_limit(v_dc, scheme)`, or `vsi.vmax(v_dc)` |
| `foc.set_plant_inversion(true)` | None: plan the current's reference instead, such as with a rate limit |

Past the longest voltage the d axis now keeps its part and the q axis gets the rest. Before, both were scaled, which let the flux grow back while it was being weakened.

## The weights and the noise per step are the design's own step

`design::discretize_lqr_cost`, `design::discretize_process_noise`, and `LQRCostResult` are gone. A design at `Ts` takes the continuous cost or noise as it is and integrates it over the period.

| 0.7 | 0.8 |
| --- | --- |
| `discretize(plant, kTs)` and `design::discretize_lqr_cost(plant, kTs, cost)`, then a design on the two | `design::state_feedback(plant, kTs, cost)`, or `design::mpc` |
| `discretize(plant, kTs)` and `design::discretize_process_noise(A, G, Qc, kTs)`, then a design on the two | `design::kalman(plant, kTs, design::KalmanNoise{.Q = Qc, .R = R})`, or `design::observer`, `design::mhe`, or an EKF or a UKF on the continuous model. The result's `.Q` is the covariance per step |
