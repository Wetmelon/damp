# Migrating to 0.7

Version 0.7 breaks how a runtime's type is written out, the `reset()` of the estimators, the default frame of the attitude filters, and names across the PID and SISO laws, the filters, the PLLs, identification, and the matrix types. This page gives the old spelling and the new one, by topic. The [CHANGELOG](../CHANGELOG.md) has every entry, and [design_calls.md](design_calls.md) has the options of each design. If you are upgrading from 0.5, start with [migrating_0.6.md](migrating_0.6.md).

Check these first. The code compiles as before and **behaves differently**:

- `reset()` on a `KalmanFilter`, a `FixedGainObserver`, an `MHE`, an `EncoderTracker`, an EKF or a UKF, or the filter of an LQG, an LQGI, or an MPC, which now returns the estimate to its start instead of keeping it;
- a complementary, Madgwick, or Mahony filter, and an `ESKFOrientationFilter` stepped without gravity, which now estimate in NED where they were in ENU;
- `design::pid` on a linearization about a point, whose law now takes and returns absolute values;
- `LoopShape` on a continuous plant, which now certifies the loop sampled at `Ts` and may refuse a crossover near Nyquist with `not_stabilizable`;
- a `design::stsmc` without `.b0`, now refused with `invalid_parameter`;
- a `Cascade` whose two laws run at different periods, which is not `valid()` without `design::InnerTicks`;
- a default-constructed `Biquad` or `BiquadCascade`, which now outputs 0 until it has a design;
- `HarmonicAnalyzer::rms()`, now the RMS of all K harmonics, and a PLL's `step()`, which now returns the phase of the sample it takes;
- a test for `DesignStatus::bad_weights` or `invalid_parameter` on a list of indices or on a model with a NaN or ±Inf entry, which now reports `bad_index_lists` or `non_finite_model`;
- `Poles`, `JordanPoles`, or `ObserverPoles` on a plant with several inputs, which now gives a different gain with the same poles.

## A runtime's type names its sizes as a shape

A runtime type written out takes its sizes as one shape value, each size named and the rest left out: `LqShape`, `ObserverShape`, `MpcShape`, or `MheShape`. `LQR law{res}`, `KalmanFilter kf{res}`, `FixedGainObserver obs{res}`, `MPC law{res}`, `MHE est{res}`, and `Law<kRes, T>` deduce it as before, so only code that writes a runtime's type out changes. The limits take a shape of the limits' sizes alone, so the `Law` and the `::Dense` of one design take the same limits. For a class member that holds a law designed at start-up, `runtime_t` names the type from the result's type:

| 0.6 | 0.7 |
| --- | --- |
| `LQR<2, 1, float>` | `LQR<LqShape{.nx = 2, .nu = 1}, float>` |
| `LQI<2, 1, 1, float, 1>` | `LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1}, float>` |
| `LQG<2, 1, 1, float, FixedGainObserver<2, 1, 1, float>>` | `LQG<LqShape{.nx = 2, .nu = 1, .ny = 1}, FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>, float>`. With a disturbance model, both shapes name its states in `.nd` |
| `KalmanFilter<2, 1, 1, float>`, `FixedGainObserver<2, 1, 1, float>` | `KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>`, `FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>` |
| `MPC<2, 1, 1, 10, 4, 0, float>` | `MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1}, float>`, with `.nz` the outputs held at y_ref |
| `MHE<2, 1, 1, 8, float>` | `MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8}, float>` |
| `design::StateFeedbackLimits<2, 1, float>` | `design::StateFeedbackLimits<LqShape{.nx = 2, .nu = 1}, float>`, which reads `nx`, `nu`, `ni`, `nd`, `ndu`, and `nc` |
| `design::MPCLimits<1, 0, 1, float>` | `design::MPCLimits<MpcShape{.nu = 1, .nyc = 1}, float>`, which reads `nu`, `nd`, `ndu`, `nyc`, and `nxc` |
| `design::MHELimits<1, float>` | `design::MHELimits<MheShape{.nxc = 1}, float>`, which reads `nxc` and `nd` |
| `design::StateFeedbackResult<…>`, `design::ObserverResult<…>`, `design::MPCArtifacts<…>`, `design::MHEResult<…>` written out | `design::StateFeedbackResult<S, T, Observer>`, `design::ObserverResult<S, T, Spec>`, `design::MPCArtifacts<S, T>`, `design::MHEResult<S, T>`, each `S` a shape; `auto` deduces them |
| `res.nxe` on an `MHEResult` | `res.shape.nxk()` |
| `MPC::NDE` | `MPC::ND`, the filter's disturbance states, beside `MPC::NM`, the measured ones |
| A member that holds a law designed at start-up, its type written out | `damp::runtime_t<decltype(design::state_feedback(kPlant, kTs, kCost)), float> law{};` |

## What a runtime holds is an enum, not a bool

A template argument that said with `true` or `false` what a runtime holds is now a value of an enum: `damp::Holds` (`Holds::point`, `Holds::handover`, combined with `|`), `InputDelayStates`, or `Dominant`. On the LQ laws, the MPC, and the MHE, it is a field of the shape. A PID, PR, lead-lag, or Smith predictor type written out names it last, `PIController<float, Holds::point>` about an operating point and `PRController<float, 1, void, Holds::handover>` with a `Handover`:

| 0.6 | 0.7 |
| --- | --- |
| `LQR<…>` with `true` for a `Handover` (likewise `LQI`, `LQG`, `LQGI`, and `StateFeedback`) | `LQR<LqShape{.nx = 2, .nu = 1, .parts = Holds::handover}, float>` |
| `design::LinearizationResult<2, 1, 2, double, true>` | `design::LinearizationResult<2, 1, 2, double, Holds::point>` |
| `MPC<…>` with `true` for an operating point | `MPC<MpcShape{…, .parts = Holds::point}, float, Estimator>` |
| `MHE<…>` with `false` for input delay states the window estimates, and `true` for an operating point | `MHE<MheShape{…, .delay = InputDelayStates::estimated, .parts = Holds::point}, float>` |
| `PIDResult<double>` from `design::pid` on a linearization about a point | `PIDResult<double, Holds::point>`, or `auto` |
| `Latch<true>`, `Latch<false>` | `Latch<Dominant::set>`, `Latch<Dominant::reset>`. `Latch<>` and `ResetDominantLatch` are unchanged |

## Headers and internals

`Law` has its own header, and a filter or an estimator no longer brings the controllers' headers with it. Every runtime's header and `control.hpp` still bring `Law`. Names that were internals have left the public API, with no public replacement:

| 0.6 | 0.7 |
| --- | --- |
| `#include "damp/controllers/law.hpp"` | `#include "damp/law.hpp"` |
| `#include "damp/concepts.hpp"` for `Dynamics`, `Measurement`, their Jacobian types, `AnalyticDynamics`, `DiscreteDynamics`, `PatternMeasurement`, `AnalyticMeasurement`, or `ResidualMeasurement` | `#include "damp/systems/model_concepts.hpp"`. `concepts.hpp` keeps the laws' and estimators' concepts, and `control.hpp` brings both |
| `at_command()` and `anchor_from_point` on a filter | Internal: read the estimate with `state()` |
| `SmithPredictor`'s model and command ring, a SISO law's `holds_actuator_limit`, `holds_move_limit`, and `actuator_move()` | Internal |
| The INS patterns, `ins_error_jacobian`, `ins_inject`, `ins_apply_correction`, and `continuous_lpf_exact_step` | Internal |
| `biquad.set_last_output(y)` | Removed |
| `TrajectoryLimits`, `Jet`, and `TrajectoryBoundary` | Removed. `trajectory_types.hpp` holds `TrajectoryState` alone |

## The estimators

`reset()` now returns an estimator to its start, where most kept the estimate: to the design's `InitialEstimate` and `InitialCovariance` when it has them, else to 0 or the operating point and the steady-state P. A filter built from a model (`FixedGainObserver{sys, M, x0}`, `KalmanFilter`, `ExtendedKalmanFilter`, and `UnscentedKalmanFilter`) returns to the x0 and P0 it was built with, and an `EncoderTracker` to its `InitialEstimate`. The disturbance observers swap names: `design::dob` and `DOB` are now Ohnishi's observer on a nominal plant, and the observer that integrates your own prediction's error is `innovation_dob`:

| 0.6 | 0.7 |
| --- | --- |
| `kf.reset()` to forget the last input and status, the estimate kept | `kf.reset(kf.state(), kf.covariance())` on a `KalmanFilter`. `kf.reset()` now returns to the start |
| `est.reset(x0)` after construction, to start from x0 | `design::InitialEstimate{1.25, -0.5}` among the options of `design::kalman`, `design::observer`, `design::mhe`, or the filter of `design::state_feedback` or `design::mpc`. `reset()` returns to it, and `design::InitialCovariance{.P0 = P0}` on `design::kalman` sets the covariance it starts from |
| `eso.disturbance()`, `dob.disturbance()` | `eso.disturbance_estimate()`, `dob.disturbance_estimate()`, as on every estimator |
| `design::classical_dob(plant, kTs, spec)`, `ClassicalDOB`, `ClassicalDOBSpec`, `ClassicalDOBResult` | `design::dob(plant, kTs, spec)`, `DOB`, `DOBSpec`, `DOBResult` |
| `design::dob({.bandwidth = 50.0, .leak_time = 2.0}, kTs)`, `DOB`, `DOBSpec`, `DOBResult` | `design::innovation_dob({.bandwidth = 50.0, .leak_time = 2.0}, kTs)`, `InnovationDOB`, `InnovationDOBSpec`, `InnovationDOBResult` |
| `dob.state()` on that observer, its last innovation | `dob.innovation()` on `InnovationDOB` |
| `obs.set_gains(M)` on a `FixedGainObserver` of a Kalman design | Returns false with nothing changed. `obs.set_gains(res)` takes a redesign |

## The attitude filters

The complementary, Madgwick, and Mahony filters, and the gravity an `ESKFOrientationFilter` assumes, now default to NED, as `InsNavigator` does. Their noise densities are required. `MahonyFilter` holds its bias estimate itself, so a new `Ki` keeps the bias where it scaled it in 0.6, and Madgwick's and Mahony's `reset()` restart at the identity:

| 0.6 | 0.7 |
| --- | --- |
| `design::mahony({.Kp = 1.0, .Ki = 0.1})` in ENU, the 0.6 default (likewise `design::complementary` and `design::madgwick`) | `design::mahony({.Kp = 1.0, .Ki = 0.1}, design::ReferenceFrame{NavFrame::ENU})` |
| `filt.step(accel, gyro, dt)` on an `ESKFOrientationFilter` in ENU | `filt.step(accel, gyro, dt, gravity_nav(NavFrame::ENU, kStandardGravity<float>))` |
| `design::eskf_imu({.accel_std = 0.3})`, `gyro_density` left at 0 | `design::eskf_imu({.gyro_density = 0.003, .accel_std = 0.3})`: `AttitudeNoise::gyro_density` is required, and so are `InsNoise`'s `gyro_density` and `accel_density` |
| `filt.reset(q0, b0, P0);`, `filt.set_orientation(q);`, `filt.set_gyro_bias(b);` on an `ESKFOrientationFilter` | The same, now `[[nodiscard]] bool`: false with nothing changed for a quaternion of norm 0 or a value that is not finite |
| `ins_heading(state, frame)` | `heading(state.q, frame)` |

## The PID, the SISO laws, and the cascade

`design::pid` on a linearization about a point (`design::linearize` given an `OperatingPoint`) now gives a law about that point: `step(r, y)` takes absolute values and returns an absolute command, a P or a PD commands `u_op` at the point, and a PI's integral starts at 0 there. `LoopShape` on a continuous plant now certifies the loop as it runs, sampled at `Ts` with its delay; where it refuses a crossover with `not_stabilizable`, lower `.wc`:

| 0.6 | 0.7 |
| --- | --- |
| `u = u_op + pid.step(r - y_op, y - y_op)` on a design on `lin`, a linearization about a point | `u = pid.step(r, y)` |
| `design::lead_lag_direct({.K = 2.0, .z = 100.0, .p = 500.0}, kTs)` | `design::lead_lag(design::LeadLagGains{.K = 2.0, .z = 100.0, .p = 500.0}, kTs)` |
| `design::lag({.dc_gain_boost = 10.0, .wc = 20.0}, kTs)` | `design::lag({.wc = 20.0, .dc_gain_boost = 10.0}, kTs)`: the fields are `.wc`, `.dc_gain_boost`, and `.margin_factor`, in that order |
| `design::repetitive_binomial<2>(spec, kTs)` | `design::repetitive(spec, kTs, design::BinomialFilter{.half_width = 2})`. A half-width above 4 is `design::BinomialFilter<M>{.half_width = M}` |
| `design::RepetitiveConfig`, `res.config`, `rc.config()` | `design::RepetitiveGains`, `res.gains`, `rc.gains()` |
| `design::stsmc({.disturbance_bound = 2.0, .lambda = 5.0}, kTs)`, and `STSMCGains` without `b0` | `design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, kTs)`: `.b0` is the plant's input gain, required on `STSMCSpec` and `STSMCGains`, and the law divides its gains by it |
| `CascadePPI<Outer, Inner>` | `Cascade<Outer, Inner>` |
| `Cascade<Outer, Inner> cascade{outer, inner}`, the outer law 10 times slower | `Cascade<Outer, Inner> cascade{outer, inner, design::InnerTicks{10}}`: the outer law runs on one tick in 10 |
| `design::close_loop(plant, kInner, design::TrackedOutputs{0}, design::MeasuredOutputs{1})` | `design::close_loop(plant, kInner, design::InnerOutputs{0}, design::OuterOutputs{1})` |

## The filters and the PLLs

`design::lowpass<N>` gives a Butterworth's second-order sections at any order, which `LowPass` and `BiquadCascade` both run. A PLL's phase is a `TurnPhase`, held in turns, and its `step()` returns the phase of the sample it takes, which `clarke_park_transform` of that sample's currents needs:

| 0.6 | 0.7 |
| --- | --- |
| `design::lowpass<4>({.cutoff = fc}, kTs).b`, `.a` | `.sections`, one `design::BiquadResult` per section in cascade order, or `.to_state_space()` |
| `design::lowpass_sections<N>(spec, kTs)` | `design::lowpass<N>(spec, kTs)`. To retune one section at a time, `BiquadCascade cascade{design::lowpass<N>(spec, kTs)};` |
| `design::highpass_sections<N>(spec, kTs)` | `design::highpass<N>(spec, kTs)`, run by a `BiquadCascade` |
| `design::notch({.center = f0}, kTs)`, refused at run time without `.Q` | `design::notch({.center = f0, .Q = 10.0}, kTs)`: `ResonanceSpec::Q` is required, on `bandpass` and `allpass` too |
| A default-constructed `Biquad` or `BiquadCascade`, which passed its input | Outputs 0 until it has a design |
| `cascade.section(1)` | `cascade.section<1>()`, which does not compile past the last section |
| `design::pll({.frequency = 50.0, .bandwidth = kWn, .damping = 0.707}, kTs)` | `design::pll({.frequency = 50.0, .natural_frequency = kWn, .damping = 0.707}, kTs)`, and `design::encoder_tracker({.natural_frequency = kWn}, kTs)` |
| `float th = pll.step(v);`, in [0, 2π), the next sample's phase | `const auto th = pll.step(v);`, this sample's phase: `th.to_radians()` in [−π, π], `park_transform(ab, th)` as it is, and `pll.phase_after(pll.sample_time())` for the next sample's |
| `RobustExactDifferentiator` | `ExactDifferentiator` |
| `analyzer.rms()`, the fundamental's RMS | `analyzer.fundamental_rms()`. `rms()` is now the RMS of the K harmonics together |

## Matrices and math

| 0.6 | 0.7 |
| --- | --- |
| `sincos(x).first`, `.second`, likewise on `sincos_turns` and `mat::sincos(A)` | `sincos(x).sin`, `.cos`, a `SinCos`. `const auto [s, c] = sincos(x);` still works |
| `hcat(A, B)` with `A` float and `B` double, likewise `vcat`, `blkdiag`, and `diag` | `hcat(A, B.as<float>())` |
| `use(A)`, a `ConstMatrix<kA>` passed where a `Matrix` is read | `use(A.dense())`. A `ConstMatrix` multiplies a `Matrix` or a `ColVec`, and goes where a filter takes a `PatternMatrix`, as it is |
| `P.block<2, 3>(0, 0).to_matrix()`, and `to_matrix()` on the row, column, and transpose views | `Matrix top = P.block<2, 3>(0, 0);`, or the view itself wherever a matrix is read. A `PatternMatrix` gives its dense matrix with `dense()` |
| `z.real_`, `z.imag_` on a `complex<T>` | `z.real()`, `z.imag()`, and `complex<T>{re, im}` to make one |
| `m.template block<2, 2>(0, 0)`, `x.template as<float>()` in a template | `mat::block<2, 2>(m, 0, 0)`, `damp::as<float>(x)`, and `mat::segment<N>(v, i)` (the member forms still work) |
| A discarded `Matrix`, `ColVec`, `RowVec`, or status enum returned by a function | Now warns: the types are `[[nodiscard]]` |

## Identification and test signals

The test signals' settings are `*Spec`, in `design::`, each result holds its `.spec`, and their times drop the `_s` suffix. A `FrequencyResponseEstimator` is designed from the stepped sine's or the multi-sine's own spec, so its points are the generator's frequencies:

| 0.6 | 0.7 |
| --- | --- |
| `design::StepConfig`, `ChirpConfig`, `PRBSConfig`, `ImpulseConfig`, `RampConfig`, `StepTrainConfig`, `SteppedSineConfig`, `MultiSineConfig`, `FirstOrderPlantEstimatorConfig` | `design::StepSpec`, `ChirpSpec`, `PRBSSpec`, `ImpulseSpec`, `RampSpec`, `StepTrainSpec`, `SteppedSineSpec`, `MultiSineSpec`, `FirstOrderPlantEstimatorSpec` |
| `res.config` | `res.spec` |
| `.duration_s`, `.width_s`, `.clock_period_s`, `.hold_s`, `.hold_at_end_s`, `.min_hold_s`, `.max_hold_s`, `.settle_confirm_s` | `.duration`, `.width`, `.clock_period`, `.hold`, `.hold_at_end`, `.min_hold`, `.max_hold`, `.confirm_time` |
| `design::SteppedSineConfig<3>{.frequencies_hz = {10.0, 20.0, 40.0}}` | `design::SteppedSineSpec{.frequencies_hz = {10.0, 20.0, 40.0}}`, its size deduced |
| `design::MultiSineConfig<2>{.tones = {{{.amplitude = 1.0, .freq_hz = 10.0}, {.amplitude = 0.5, .freq_hz = 20.0}}}}` | `design::MultiSineSpec{.tones = {{.amplitude = 1.0, .freq_hz = 10.0}, {.amplitude = 0.5, .freq_hz = 20.0}}}` |
| `FrequencyResponseEstimator<3> frf{fs};`, `frf.begin_bin(i, f, block, 2, settle)`, `frf.coherent_block_size(f, cycles)` | `FrequencyResponseEstimator frf{design::frequency_response_estimator(kTable, kTs).as<float>()};` with the `SteppedSineSpec` of the `SteppedSine`, and `frf.push(u, y)` on each tick |
| `frf.configure_bin(…)`, `frf.push_bank(u, y)` with a multi-sine | `design::frequency_response_estimator(kTones, kTs)` with the `MultiSineSpec`, and `frf.push(u, y)` |
| `design::extract_modes<8, 2>(table)`, likewise `extract_valleys` and `extract_frf_features` | `design::extract_modes<2>(table)`: the table's length is deduced |
| `ModeExtractorConfig`, `ModeExtractorResult`, `FrfFeatureResult` | `design::ModeExtractorSpec`, `design::ModeExtractorResult`, `design::FrfFeatureResult` |
| `mode.peak_gain` on a `ResonantMode` | `mode.gain`, a peak's height or a valley's depth |

## Design statuses

`DesignStatus` has one value per meaning:

| 0.6 | 0.7 |
| --- | --- |
| `DesignStatus::bad_output_lists` | `DesignStatus::bad_index_lists` |
| `bad_weights` or `invalid_parameter` for an index out of range or listed twice in `FixedStates`, `FixedInputs`, `DrivenReferences`, `StateLimits`, `OutputLimits`, or an `IntegralAction`'s `.paired_inputs` | `bad_index_lists` |
| `bad_weights`, `invalid_parameter`, or `not_converged` for a model with a NaN or ±Inf entry (the plant, a disturbance model's `B_d` or `C_d`, a nonlinear model at its point) | `DesignStatus::non_finite_model`, from every design, `design::linearize`, `design::trim`, `discretize`, `resample`, and `undiscretize` |
| `bad_weights` from `design::maximal_invariant_set` on a limit that is not finite | `invalid_parameter`, as for a `matlab::canon` type it does not know |

## Models and analysis

| 0.6 | 0.7 |
| --- | --- |
| `res.Ts` on an `LQRResult`, always 0 | Removed. `res.discrete` says whether the poles are in the z-plane |
| `design::discretize_lqr_cost(A, B, Q, R, kTs)`, an `optional<LQRCost>` | `design::discretize_lqr_cost(plant, kTs, design::LQRCost{.Q = Q, .R = R})`, an `LQRCostResult` with `.cost`, `.success`, and `.status` |
| `zpk.minreal()`, `zpk.cancel_matching()`, `design::minreal_zpk(zpk)` | `design::minreal(zpk)`, a `MinimalZPKResult` with `.zpk`, `.n_cancelled`, and `.extract<NzR, NpR>()` for the reduced `ZPK` |
| `stability::controllability_gramian(A, B, discrete)`, `stability::observability_gramian(A, C, discrete)` | `stability::controllability_gramian(sys)`, `stability::observability_gramian(sys)`, discrete where `sys.Ts > 0` |
| `stability::closed_loop_poles(A, B, K)`, all zeros where the eigenvalues do not converge | An `optional`, empty there |

## The solvers and the simulations

| 0.6 | 0.7 |
| --- | --- |
| `res.nfev` on a `SolveResult`, the integrator's steps | The evaluations of f, as SciPy's `solve_ivp` counts them: about 6 per step of `DP45` and 3 of `RK23` |
| `options.max_nfev` on `AdaptiveOptions`, a cap on steps | A cap on evaluations of f, 10'000'000 by default: multiply a cap you set by the evaluations per step |
| `design::LogStride{0}`, every step recorded | `design::LogStride{1}`, or leave it out. 0 now fails the run |
| `AdmmSettings{.adapt_every = 0}` to keep ρ as given | `AdmmSettings{.adapt_rho = false}`. `adapt_every = 0` is refused |
| `HybridSimulationResult::mode`, a `std::vector<std::uint32_t>` | A `std::vector<std::size_t>`, the type of `HybridEventAction::mode` |
| `sim::siso_ref(law, r, kTs)`, `sim::SisoReferenceAdapter` | Internal: `sim::simulate_lti_siso(sys, law, r, solver, kTs, x0, t_span)` steps the law with its reference |
| `analysis::frf_s_or_z`, `analysis::canonical_phase_margin` | Internal |

## The QP and safety filter types are in `damp::`

The types a tick reports and the safety filter's functions moved from `design::` to `damp::`, beside `project_box` and the runtimes that use them. Drop the `design::`:

| 0.6 | 0.7 |
| --- | --- |
| `design::QPStatus`, `design::QPResult`, `design::ActiveSetResult`, `design::TwoSidedRows`, `design::unbounded_bound()` | `QPStatus`, `QPResult`, `ActiveSetResult`, `TwoSidedRows`, `unbounded_bound()` |
| `design::project_affine(u, A, b)`, `design::cbf_relative_degree_1(…)`, `design::CBFConstraint` | `project_affine(u, A, b)`, `cbf_relative_degree_1(…)`, `CBFConstraint` |

## The toolbox

The `plc::` latches, edges, timers, and `plc::TFF` now run the steps of `Latch`, `RisingEdge`, `FallingEdge`, `OnDelayTimer`, `OffDelayTimer`, `PulseTimer`, and `Toggle`, so the two sets agree scan for scan:

| 0.6 | 0.7 |
| --- | --- |
| `timer.elapsed()` on a `PulseTimer`, held after a pulse | Returns to 0 once the input is false after a pulse, as `plc::TP`'s `ET` does |
