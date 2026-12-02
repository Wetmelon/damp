# Changelog

All notable changes to this project are documented here.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project uses [Semantic Versioning](https://semver.org/) for tags.

0.x releases may break API without a deprecation cycle (see [AGENTS.md](AGENTS.md)
and [known limitations](docs/known_limitations.md)).

## [Unreleased]

### Added

- `design::complementary({.tau})`, `design::madgwick({.gyro_error})` (or `{.beta}`) and `design::mahony({.Kp, .Ki})` design the gain-tuned filters with a `DesignStatus`, as `design::eskf_imu` does the ESKF: Madgwick's β comes from the gyro's error, β = √(3/4)·ω̃, and a runtime built from a failed `constexpr` design does not compile.
- `last_status()` on `ClassicalDOB` and `StateVariableFilter`, as `KalmanFilter` has it: a measurement that is not finite is refused and the filters hold their state (the state-variable filter refuses the whole sample, so its channels stay in step), and `DOB` refuses an innovation that is not finite.
- `valid()`, `last_status()` and `reset()` on `MadgwickFilter`, `MahonyFilter` and both `ComplementaryFilter`s: a filter whose design was refused changes nothing, and a reading that is zero or not finite is left out of the correction, the other field still correcting, where Madgwick and Mahony turned the quaternion to NaN.
- The excitation designs (`design::chirp`, `impulse`, `multi_sine`, `prbs`, `ramp`, `step`, `step_train`, `stepped_sine`) carry a `DesignStatus` beside `success` (`invalid_sample_time` or `invalid_parameter`), which a runtime built from a failed `constexpr` design names in the compile error.
- `RecursiveEstimator`, `ReportsUpdateStatus` and `ResetsEstimate` in `concepts.hpp` state the estimators' contract (`valid()`, `last_status()`, `predict(u)`, `covariance()`, `reset(x0, P0)`), and `tests/test_contract.cpp` checks every estimator against it, each gap listed until a PR closes it; `DOB` and `RLS` gain `last_status()`.
- The results of `design::dob`, `design::classical_dob`, `design::rls` and `design::state_variable_filter` carry a `DesignStatus` beside `success`, which a runtime built from a failed `constexpr` design names in the compile error; `design::rls` also refuses a θ₀ that is not finite.
- `design::ESKFResult` carries a `DesignStatus`, and `ErrorStateKalmanFilter`, `ESKFOrientationFilter` and `InsNavigator` have `valid()` and `last_status()`: built from a failed design or a noise or P₀ that is not a covariance, they change nothing and refuse every update, and a failed `constexpr` design names its status in the compile error.
- `valid()` and `reset()` on `ExtendedKalmanFilter` and `UnscentedKalmanFilter`, and `last_status()` on the UKF, as `KalmanFilter` has them: a filter whose `Ts`, density or P₀ cannot run holds its estimate and refuses every update, and does not compile where it is constant-evaluated.
- The SISO laws take an `InputRateLimits` (all but the ESC, whose dither it would clip): each tick's move from the input applied last tick is clamped before the command, the law's memory holds against it, and `limits().input_rate` moves it at run time, as on an LQ law.
- `AntiWindup{.limits}` bounds a PR law's resonant terms' sum in u's units, as it bounds a PID's I term, and `PRLimits::resonant` moves it at run time.
- `MPCResult::limits` holds the limits the law starts with, as every other design result does; limits edited there before deploying rewrite the QP's bounds as `set_limits` would.
- `Law<kRes, T>` of a repetitive design made at start-up runs on the buffer its call names, `design::repetitive<MaxPeriod>(spec, Ts)`, which refuses a period past it.
- `design::ObserverGain{.M}` runs a filter gain you hold: `design::observer(plant, Ts, ObserverGain{.M = M}, opts…)`, or an option of `design::state_feedback` and `design::mpc` in place of a `KalmanNoise`, refused unless it is finite and its error dynamics are stable on the model.
- `design::state_feedback(plant, [Ts,] design::Gain{.K = K}, opts…)` runs a law gain you hold with every option of the LQ design, sized from the plant like `Poles` and refused unless it is finite and closes a stable loop on the law's model, delay states and integrators included; `matlab::lqgreg(kest, K)` takes a bare K the same way.
- A filter design's result carries its error poles `e` and `is_stable()`, whatever its gain spec: eig((I − M·C)·A), the current form's.
- `FixedGainObserver` and `ESO` say what their last update did with `last_status()`, as `KalmanFilter` does, and refuse a reading that is not finite, the estimate left where predict left it.
- `KalmanFilter` on a design with a disturbance model reports `state_estimate()` and `disturbance_estimate()`, as `FixedGainObserver` does.
- The guide's encoder recipe: an encoder read every N ticks, `predict()` every tick and `update()` per reading, with the gain designed for the reading interval.

- `design::mhe<NH>(plant, Ts, noise, …)` designs a moving-horizon estimator from a continuous plant, reading the noise as `design::kalman(plant, Ts, …)` does: the process noise a density discretized exactly over the period, the measurement noise the variance of one reading.
- `MHE` reads and moves its state limits at run time with `limits()` and `set_limits(lim)` (`design::MHELimits`, which the result holds as `limits`), reports the slack its soft limits took with `last_slack()`, and `Law<kRes, T>` names it for a `design::mhe` result.
- `design::mhe(plant, Ts, noise, …)` takes `InputDelay<N>{θ}` and `OutputDelay<M>{θ}`, and either form a `MeasuredDisturbance{.Bd}`, as `design::kalman` does: the window is on the same delayed model and `MHE::state()` carries its delay states, the input's held by the runtime and read as inputs so the QP stays the plant's size. A `StateLimits` lists plant states only.
- `MHE` splits its tick into `predict(u)` and `update(y)`, as `KalmanFilter` does, for the low-latency order (update → control → write → predict); `step(y, u)` is the two, and `state()` after `predict` is the prediction.
- `design::RecursiveArrival{}` propagates an MHE's arrival covariance each tick by a factored Kalman step, from P∞ or from `set_initial_state(x0, P0)`, so an uncertain prior gives way to the readings at once; without it the weight stays P∞⁻¹ and the tick costs what it did.
- `design::mhe` takes `design::kalman`'s disturbance models (`InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`) through the same checks, so its window estimates d beside x and, unconstrained, is `kalman`'s filter on [x; d]; `MHE::disturbance_estimate()` reads d̂, `state_estimate()` the states without it as on `FixedGainObserver`, and `MHELimits::disturbance` bounds d̂ at run time.
- `design::observer(plant, [Ts,] {p, …}, opts...)` places a filter's error poles on the model `design::kalman` builds with the same options (a disturbance model, a measured d, delays), the poles sized from the plant so bare braces take them, and returns the Kalman design's result, which `FixedGainObserver` and `Law<kRes, T>` deploy unchanged. A placed filter with an `OutputDelay` and a disturbance model, in `state_feedback` and `mpc` too, is now on that model, d reaching each late reading as it was when taken.
- `KalmanFilter::valid()`: false for a filter built at run time from a failed design, or from a model whose Ts is not finite and positive or whose noise or P₀ does not factor; such a filter holds its estimate and refuses every update.
- `SisoLaw` in `concepts.hpp` states the SISO runtime contract (limits behind `limits()`/`set_limits()`, `track(u, r, y)`, `last_command()`, `valid()`), and `tests/test_contract.cpp` checks every SISO runtime against it, each gap a law still has listed until a PR closes it.
- SMC, STSMC, ADRC, Smith, `Cascade` and `SwitchedController` are on the SISO runtime contract, and ESC on its optimizer's share: each hands over with `track(u, r, y)` (`track(u, r, y_outer, y_inner)` on a cascade, `track(u)` on ESC) and has `last_command()` and `valid()`, so a `SwitchedController` hands any of them over, not only a PID.
- `gains()` and `set_gains(g)` on SMC (λ, k, b₀, φ), STSMC (k₁, k₂, λ, k_lin, φ) and ADRC (ω_c, ω_o, b₀) retune a law at run time and refuse a value outside its domain; ADRC's keeps its estimate, so a new b₀ does not bump the command.
- `Law<kRes, T>` deploys SMC, STSMC, ESC and Smith predictor designs, and a failed design does not compile wherever its `Law` is declared.
- `design::mpc` takes `ObserverPoles{…}` in place of a `KalmanNoise`, as `design::state_feedback` does: the MPC runs through the same filter with its error poles placed there, offset-free with a disturbance model, on the same `MPC` runtime.
- `InputRateLimits{.lower, .upper}`, the limits on the move Δu per sample, is an option of `design::state_feedback` (every LQ law) as of `design::mpc`: an LQ law's command moves at most that far from the input applied last tick, inside its `InputLimits`, and its integrators, filter and delay states hold against that clamp as against one reported with `back_calculate`. A law without one is the type and size it was.
- `MeasuredDisturbance{.Bd}` is an option of `design::state_feedback` (every LQ law), `design::kalman` and `design::steady_state_target` as it is of `design::mpc`, and goes with a `KalmanNoise` and a disturbance model in both families: the law's target is the steady state under the d it reads each tick (`steady_state_target`'s, its `target_d` per unit [d̂; d]), `step(r, d, y)` after the reference and its feedforward (`step(d, x)` on a regulator), and a filter takes d as a known input after u, so d̂ estimates only the part of a load it does not measure. It moves from `mpc.hpp` to `design/disturbance.hpp`; a design without it is the type and size it was.
- Every LQ law and MPC hands over bumplessly: `track(u, …)`, a twin of each `step(…)` with the applied input first, is called in place of `step` while another source drives the plant, and leaves the memory that starts the next command from u, an LQI's or LQGI's integrators preloaded, a filter predicting with u so an offset-free one learns the load, an MPC's held input u. `design::Handover{.fade_time}` among `state_feedback`'s options makes the first command of a law with nothing to preload (LQR, LQG, an OFLQG's transient) u and fades the mismatch; a law without it is the type and size it was.
- `design::state_feedback(plant, [Ts,] design::Poles{…}, opts...)` places the gain where `LQRWeights` weigh it, with every option of the LQ design (a target, limits, integrators, a filter, a disturbance model, a measured d, delays), and `design::ObserverPoles{…}` in place of a `KalmanNoise` places the law's filter, with either weights; the result and its runtime are the LQ design's types. The poles are s-plane in rad/s on the sampled form and z-plane on a discrete plant, the delay states take theirs deadbeat, and a wrong count does not compile.
- `MeasuredDisturbance{.Bd}` is an option of `design::state_feedback` (every LQ law) and `design::kalman` as it is of `design::mpc`, and goes with a `KalmanNoise` and a disturbance model in both families: the law's target is the steady state under the d it reads each tick, `step(r, d, y)` after the reference and its feedforward (`step(d, x)` on a regulator), and a filter takes d as a known input after u, so d̂ estimates only the part of a load it does not measure. It moves from `mpc.hpp` to `design/disturbance.hpp`; a design without it is the type and size it was.
- `MPC` and `OFMPC` take a feedforward from a planned trajectory, as the LQ laws do: `control(r, x_ref, u_ref)` and `step(r, x_ref, u_ref, y)`, or with a measured disturbance `control(r, x_ref, u_ref, d)` and `step(r, x_ref, u_ref, d, x)`, pose the QP about the target for r plus (x_ref, u_ref), the delay states at u_ref, so a moving reference is handed in on the plant's own readings instead of a frame shifted by hand. The output and state limits stay absolute; `control(r)` costs what it did.
- `design::mpc` and `design::steady_state_target` take a `TrackedOutputs{{i, …}}` without a disturbance model, as `state_feedback` does: r is on the outputs it lists, held through the steady-state target, while the MPC's QP weighs every output, each of the others toward the value that steady state gives it. With a disturbance model, its `.outputs` are the held ones and a `TrackedOutputs` does not compile, with the same message from all three designs.
- `design::mpc` takes an `InputDelay` on the sampled form, as `state_feedback`, `kalman` and `steady_state_target` do: `design::mpc<10, 5>(plant, Ts, weights, noise, design::InputDisturbance{}, InputDelay<3>{0.022})` designs on the plant whose input arrives late, with the plant's per-second weights and noise densities, the output cost integrated exactly over each period. A measured-state `MPC` takes the plant's state and holds the delay states itself, as the LQ laws do; an `OFMPC`'s filter carries them. The guide and the limitations lead with the option; designing on `discretize(sys, Ts, InputDelay<N>{θ})` remains for a model one holds.
- `OutputDelay<M>{θ}` is a trailing option of `design::kalman(plant, Ts, noise, …)`, of `design::state_feedback(plant, Ts, weights, noise, …)` (LQG, LQGI, OFLQG) and of `design::mpc<NP, NC>(plant, Ts, weights, noise, …)` (OFMPC), and of `steady_state_target`: the filter is on `discretize(plant, Ts, [InputDelay,] OutputDelay)`, the delay states of the readings already taken after the plant's, its process noise and a disturbance model's d exact up to when each reading was taken, so `update(y)` takes the reading as it arrives and the estimate is the current state. The gain is the plant's and the QP's model the plant's with its input delay, and neither reads those delay states; the target holds them at the steady output. The guide and the limitations lead with the option. It goes with an `InputDelay`; on a discrete plant, or on a law without a `KalmanNoise`, it is refused at compile time.
- `StateSpace{.A = {{…}}, .B = {{…}}, .C = {{…}}, .G = Matrix<NX, NX>::identity(), .H = Matrix<NY, NY>::identity()}` deduces its noise inputs from the named G and H, with or without `.D` and `.Ts`, and so does `StateSpace{.A = A, .B = B, .C = C, .G = G, .H = H}` from named matrices: a plant with noise inputs no longer names its sizes.
- `state_gain()`, `delay_gain()` and `integral_gain()` on a state-feedback design's result, `state_gain()` on an `LQRResult`: K's columns on the plant's states, on the delay states of a plant whose input arrives late (the commands still on their way) and on the integrators, so a law that reads its gain needs no index into [x; v; ξ].
- The `StateSpace` operators `*`, `+` and `-` take the optional an earlier one returned, on either side, so a chain composes and is checked once: `const auto L = P * C * F; if (L) { … }`, `nullopt` when any link refuses. Before, `a * b * c` did not compile.
- `design::DisturbanceSpec`, `DisturbanceModelFor`, `FilterSpec` and `GainSpec` name what the designs check an option against, so a test can ask whether an option fits a plant.
- `Matrix{{1.0, 0.0}, {0.0, 1.0}}` deduces its size and scalar from its rows, as `ColVec{a, b}` and `StateSpace` do, so a matrix literal no longer names `Matrix<R, C>`.
- `design::LoopShape` on a relay test's `Ultimate{.Ku, .Tu}` is Åström and Hägglund's phase-margin PID at the measured point, so a relay autotune result goes straight to a law: `design::pid(Ultimate{.Ku = out.Ku, .Tu = out.Tu}, Ts, LoopShape{.phase_margin = 45.0})`.
- `Law<kRes, T>` deploys a PID design as it does the LQ ones: on a `constexpr` design it runs in the narrowest mode its gains need (a PI when Kd = 0), and a failed design does not compile wherever the Law is declared.
- `PRController`, `LeadLagController` and `RepetitiveController` hand over with `track(u, r, y)` or `track(u, e)` in place of `step`: a lead-lag's next step returns u, a PR law's resonant memory holds the applied input so a handover at the resonance continues it, and the repetitive model keeps its phase without learning.
- `Law<kRes, T>` deploys a PR, lead-lag or repetitive design, and refuses a failed `constexpr` one wherever it is declared; a repetitive design's Law sizes its buffer to the design's period.
- Every SISO law's `Law<kRes, T>::Constant` holds a `constexpr` design's gains as constants of the type, in flash and folded into the tick, with no `set_gains` (a float PID's is 44 bytes of RAM): PID, PR, lead-lag, repetitive, SMC, STSMC, ADRC, ESC and Smith. ESC takes new gains with `gains()`/`set_gains()`, and its result holds them as `gains` in place of its flat dither, gain and filter coefficients.
- A SISO law's `Law<kRes, T>` of a `constexpr` design takes its structure from the design (a PI when Kd = 0, the PR bank's resonators, the lead-lag sections) and holds its gains as members, which `set_gains` retunes within that structure. `Law<kRes, T>::Dense` is the runtime any design of the shape fits (a full PID, a Smith predictor on a full PID primary, as a Smith design made at start-up now runs), built from the Law with its state.
- The LQ laws', the observers', the ESO's, the model inverses' and an MPC's filter's `Law<kRes, T>` of a `constexpr` design holds the nonzeros of each matrix its tick multiplies by as members, and `Law<kRes, T>::Constant` as constants of the type, so an exact 0 is no code by construction, under strict IEEE too: a two-axis LQR with decoupled axes holds 4 floats of K and does 4 multiply-adds where `::Dense` does 8.
- Every LQ law takes `set_gains(K)` and `gains()`, which retune K and recompute the integrators' back-calculation map, and `set_gains(res)`, which installs a redesign of the same shape, its filter included; a `constexpr` design's `Law<kRes, T>` refuses a gain that needs a nonzero where the design has an exact 0.
- `FixedGainObserver::set_gains(res)`, `ESO::set_gains(res)` and the model inverses' `set_gains(res)` install a redesign of the same shape, refused within a `constexpr` design's zeros as an LQ law's.
- `RLS` and `FirstOrderPlantEstimator` refuse a sample that is not finite and say what their last update did with `last_status()`, as the observers do.
- `Delay::init(seconds, Ts)` sets a delay given as a time, and refuses one that is not a whole number of samples rather than rounding it.

### Changed

- Breaking: `UnscentedKalmanFilter` carries the triangular factor of its covariance, as the EKF and `KalmanFilter` do: `covariance()` forms P from it and `covariance_factor()` is S, and its sums take no negative weight, so a float UKF at a small α no longer loses P.
- Breaking: the ESKF's process noise is a density each predict integrates over its own dt, as the EKF's is: `ESKFResult::Qc` and `ErrorStateKalmanFilterConfig{.Qc, .P0}` replace `Q`, `predict(F, dt)` takes the step, and `design::eskf_imu`, `eskf_marg` and `ins_eskf` take no `Ts`, so a late or missed IMU sample adds the noise of the time that passed.
- Breaking: `MadgwickFilter`, `MahonyFilter` and both `ComplementaryFilter`s are built from their design's result in place of a gain or τ, and a default-constructed one is not `valid()` until it is assigned one, nor is a default-constructed `ESKFOrientationFilter`, which ran on a built-in design.
- Breaking: `ExtendedKalmanFilter` and `UnscentedKalmanFilter` are built from their model, `Ts` and a `KalmanNoise` whose `.process` is a density on ẋ, `ExtendedKalmanFilter ekf{f, kTs, {.process = Qc}, x0, P0}`, as `design::kalman` reads it on a continuous plant; the filter integrates it over each step by the trapezoidal rule, so an old per-step Q is about `Q / Ts`. `ExtendedKalmanFilterConfig` and `UnscentedKalmanFilterConfig` are gone.
- Breaking: `UnscentedKalmanFilter::predict` returns nothing, as the EKF's and `KalmanFilter`'s do; a covariance that no sigma points can be drawn from makes `valid()` false until `reset(x0, P0)`.
- Breaking: one complementary filter: `ComplementaryFilter<T, T>`, one scalar from an absolute reading and its rate (`step(measurement, rate, dt)`, `value()`), replaces `Complementary` and `filters/complementary.hpp`, beside the orientation `ComplementaryFilter<T>`. Both seed from their first usable reading, so the orientation filter no longer ramps up from the identity, skip a reading they cannot use, and `reset()`.
- Breaking: `dob`, `classical_dob` and `state_variable_filter` are designs in `design::`, and their runtimes `DOB`, `ClassicalDOB` and `StateVariableFilter` are in `damp::`: the `damp::estimation` namespace is gone, and `Filtered` is `FilteredSignal`.
- Breaking: a default-constructed `DOB` or `RLS` is not `valid()` and takes no update, as a default-constructed filter does not; it ran on default gains before.
- Breaking: `design::eskf_imu(noise)`, `design::eskf_marg(noise)` and `design::ins_eskf(noise)` (was `ins_eskf_design`) take a named noise struct, `design::AttitudeNoise` or `design::InsNoise`, in place of six to eleven positional scalars, so a call says which number is which.
- Breaking: the accelerometer's and the magnetometer's noise in `design::AttitudeNoise` is the standard deviation of one reading, as `KalmanNoise::measurement` is a reading's variance, not a density divided by `Ts`: an old density d gives the same R as `accel_std = d / √Ts`.
- Breaking: `InsNavigator`'s run-time constructor takes an `ErrorStateKalmanFilterConfig{.Qc, .P0}` and the position R, in place of P₀, Q and R positionally.
- Breaking: the `UKF` alias is removed: it is no MATLAB® name (MATLAB®'s `unscentedKalmanFilter` takes a discrete model), so there is nothing for `matlab::` to call through to.
- Breaking: recursive least squares takes the design shape, `design::rls<NP>({.memory = τ, .p0}, Ts, ParameterLimits{…}, InitialEstimate{{…}})` → `RLS<NP, T>` in place of `rls_vector(RlsConfig{…})` → `RlsVector`, its forgetting a memory in seconds (λ = e^{−Ts/τ}; τ left out never forgets), the box moved with `limits()`/`set_limits()` and τ with `gains()`/`set_gains()`.
- Breaking: `FirstOrderPlantEstimator` is built from `design::first_order_plant_estimator({.memory, .p0, .confidence_scale}, Ts, …)`, its memory in seconds as an RLS's, in place of a config holding `Ts`, the per-sample `forgetting` and `initial_covariance`.
- Breaking: `design::fir<MaxTaps>(n_taps, fc_hz, Ts, …)` is the FIR window design, the cutoff in Hz; `design::fir1` (cycles per sample), `fir1_hz` and `fir_window` are gone, and `matlab::fir1(n, Wn)` takes MATLAB®'s order and Wn (1 = Nyquist).
- Breaking: a repetitive design's `lead` is a time in seconds, rounded to whole samples, and its result reports the samples used as `RepetitiveConfig::lead_samples`.
- Breaking: an impulse's width is `ImpulseConfig::width_s`, in seconds, rounded to whole samples (at least one); `design::impulse(config, Ts)` takes the sample time and reports `width_samples` and a `status`.
- Breaking: `InputRateLimits` is a rate in u's units per second on every law, LQ, MPC and SISO, not a move per tick: divide an old value by Ts. Each tick moves at most the rate times Ts, or times the measured dt on `PIDController::step(r, y, dt)`, and `limits().input_rate` reads it back per second.
- Breaking: an option a `constexpr` design leaves out costs its `Law<kRes, T>` and `::Constant` no code and no RAM, the limits too (`InputLimits`, `InputRateLimits`, `AntiWindup::limits`, an LQ law's `IntegralAction::limits` and `DemandLimit`), and `set_limits` refuses to add one later; `::Dense` keeps every limit settable, and their `valid()` is true with no flag in the tick.
- Breaking: a `constexpr` design's `Law<kRes, T>` holds only the terms its gains use: a PID's proportional term, setpoint weights, derivative filter and tracking time, an SMC's boundary layer, an STSMC's linear term and smoothing and a PR's tracking time cost no code and no RAM where the design leaves them out, and `set_gains` refuses a gain that would add one (`::Dense` keeps every gain settable).
- Every law converts its move limit to a move per tick once, where the limit or the period is set, not on each fixed-rate tick (about 100 fewer instructions on a Cortex-M4F PID); a law with a move limit holds the per-tick box beside the rate, which costs RAM.
- Breaking: `matlab::lqr`, `dlqr`, `lqry`, `lqi` and `lqgtrack` call `design::state_feedback`, as aliases should: they refuse what it refuses, and `lqi`'s and `lqgtrack`'s integrators are an `IntegralAction`'s (a `Ci` must pick one output per row).
- Breaking: `IntegralAction::outputs` is a C array, last among its fields (`{.Q, .limits, .tracking_time, .outputs}`), whose length is deduced from its braces, as `TrackedOutputs`' is, so an integral action that lists no outputs with fewer integrators than outputs, or lists other than one per integrator, does not compile where it was refused at run time.
- Breaking: an LQ law reads its tracking time with `tracking_time()` and takes a new one through `set_gains(res)`, which refuses one negative or not finite; it was a public member that nothing checked.
- Breaking: `design::smith_predictor` with `AMIGO` does not compile: AMIGO needs a dead time and the primary sees the delay-free plant, so it was always refused at run time.
- `design::adrc` and `design::smc` take a reverse-acting plant, b₀ < 0, as `design::eso` does; a b₀ of 0 is still refused.
- `design::eso` checks its sample time first, as every other design does, so a bad Ts with bad gains is `invalid_sample_time`.
- Breaking: `PlantDisturbance` does not compile on a plant that does not name its G and H: a filter's design read such a plant as G = I, NX disturbances, and `steady_state_target` as none.
- `matlab::lqg`, `lqgtrack` and `kalmd` size their noise as `design::state_feedback` and `design::kalman` do: NX × NX and NY × NY on a plant that names no G or H.
- Breaking: `design::mpc` with no terminal option uses the DARE terminal cost, the cost-to-go of its own stage cost solved at design time (`DareCost{}` spells it), so a short horizon no longer designs a loop that diverges; it needs RΔu + Ru positive definite, and nothing is added to the tick.
- Breaking: `MPCWeights::Qy_terminal` is gone: the plain finite-horizon cost, MATLAB®'s default, is the option `design::TerminalWeight{.Qy = …}`, and `TerminalWeight{}` weighs the last step by `Qy`.
- Breaking: `design::mpc` certifies the loop its law closes with no limit active, whatever the terminal option and NC, and refuses one that is not Schur stable with `not_stabilizable`.
- Breaking: `design::observer(plant, [Ts,] spec, opts…)` is the one filter design call, its gain spec positional: designated braces a noise (the steady-state Kalman gain), plain braces error poles, or an `ObserverGain`; `design::kalman` is its name for a noise and refuses any other spec.
- Breaking: a filter design returns `ObserverResult<…, Spec>`, the kind of its gain spec in the type; `KalmanResult` is the Kalman kind, the only one that holds Q, R and P.
- Breaking: a state-feedback or MPC design's filter is `.observer`, in place of `.kalman`.
- Breaking: `Law<kRes, T>::Recursive` of a filter placed or given does not compile, and says why, where it gave a recursive filter with no noise.
- Breaking: `KalmanFilter` counts its disturbance states, `KalmanFilter<NX, NU, NY, T, NW, NV, ND, Store>`, deduced from the design.

- Breaking: `DisturbanceModel{.Bd, .Cd, .outputs}` is `CustomDisturbance`, with no alias, and the docs and refusals call its category (`InputDisturbance`, `OutputDisturbance`, `PlantDisturbance`, `CustomDisturbance`) a disturbance model, not a disturbance spec.
- Breaking: the template parameters that count an `InputDelay`'s and an `OutputDelay`'s delay states are `NID` and `NOD`, after the options, in place of `NRU` and `NRY`, whose R said "registers" (`StateFeedbackResult`, the LQ runtimes, `MPCResult`, `MPC`, `MHEResult`, `MHE`); `MHEResult::nru` and `nry` are `nid` and `nod`.
- Breaking: `Law<kRes, T>::Runtime` is `Law<kRes, T>::Dense`, which says what sets it apart now that the default `Law` is tunable too.
- Breaking: `FixedGainObserver::set_gain(M)` returns whether it took M, refusing an entry that is not finite; `model()`, `gain()` and an LQ law's `getK()` return by value.
- Breaking: `design::kalman` takes its noise as the argument after the plant (and `Ts`), sized from them, so bare braces take it, `design::kalman(plant, Ts, {.process = Qc, .measurement = 0.01})`, as `design::mhe` does; a `KalmanNoise` after another option no longer compiles.
- Breaking: the SMC, STSMC, ADRC and ESO designs take a spec and `Ts` second, `design::smc({.lambda, .k, .b0, .phi}, Ts, opts...)`, `design::stsmc({.disturbance_bound, …}, Ts, opts...)` (`{.k1, .k2, …}` in place of `stsmc_gains`), `design::adrc<NX>({.wc, .wo, .b0}, Ts, opts...)` and `design::eso<NX>({.wo, .b0}, Ts)`, and refuse a `Ts` that is not finite and positive: `Ts = 0` is no longer a continuous design, whose analysis is the result's `to_tf()`/`to_ss()` at any `Ts`.
- Breaking: SMC, STSMC, ADRC and ESC take their limits as an `InputLimits` among the design's options in place of a `u_lim` on the spec or the result, and their runtimes read and set them with `limits()`/`set_limits()`; ESC's are `input` (û + dither) and `operating_point` (û).
- Breaking: `ESCSpec`'s frequencies are in rad/s, as every design's are: `dither_omega`, `hp_omega` and `lp_omega` replace `dither_freq_hz`, `hp_cutoff_hz` and `lp_cutoff_hz`.
- Breaking: `design::smith_predictor(FOPDT{.K, .tau}, Ts, InputDelay<N>{θ}, primary, opts...)` replaces `smith_predictor_from_fopdt` and `smith_predictor_from_pid`, exact for a delay of a fraction of a sample where L/Ts was rounded, and `SmithPredictor` deduces N from the result; its primary is any `SisoLaw`, whose limits are the predictor's.
- Breaking: `Cascade`'s `limits()` and `set_limits()` are its inner law's, and it finds a clamped inner loop through `limits().input` alone; `SwitchedController`'s `limits()` is the active law's command limit, and `set_limits()` sets it on every law.
- Breaking: a SISO law's tick is `step(r, y)`, not `control(r, y)` (PID, PR, lead-lag, SMC, STSMC, ADRC, Smith, repetitive, harmonic suppression, ESC, `Cascade`, `SwitchedController`), so `control` means one thing everywhere: an LQ or MPC law's command from what it already holds. `SisoController` asks for `step`, and STSMC's `control_sliding(s)` is `step_sliding(s)`.
- Breaking: `SwitchedController::last_u()` is `last_command()`, the name `Cascade` and the laws give it, and `PRController` has one too.
- Breaking: a PID law's gains and limits are read and set at run time with `gains()` / `set_gains(g)` and `limits()` / `set_limits(lim)` in place of public members; both refuse a non-finite or out-of-range value and change nothing, and a new `Ki` does not bump the command.
- Breaking: `PIDGains::tracking_time`, in seconds with 0 holding the integral against a clamp, replaces `Kbc`, as `IntegralAction::tracking_time` does on the LQ laws; `tracking_time = Kbc/Ki` gives the old numbers.
- Breaking: a PID hands over with `track(u, r, y)` in place of `track(u, y)`, `disable(u)` / `enable()` and `PIDRuntimeMode`, and the first `step(r, y)` after it now returns u, where the old preload was off by the P term wherever b·r ≠ y; `SwitchedController` hands a PID over that way, and `FOController`'s `disable` / `enable` become `track(Vdq, …)`.
- Breaking: `ContinuousPID` is folded into `PIDController::step(r, y, dt)`, the same law at a measured period with one division per tick at most; the PLLs' loop filters and `FOController` run on it.
- Breaking: one design call, `design::pid(model, Ts, rule, opts...)` → `design::PIDResult`, replaces the PID tuners and `PIDGains::discretize`: the model is an `FOPDT`, an `Ultimate` or a continuous `StateSpace` or `TransferFunction`, the rule `SIMC`, `AMIGO`, `LoopShape`, `PolePlacement` or `Poles{…}`, and gains you have are `Parallel{…}` or `Standard{…}` in place of both. `simc`, `amigo_kappa_tau`, `pidtune`, `pid_pole_placement`, `design::pid(Kp, Ki, Kd)`, `PIDTuneSpec` and `PIDPolePlacementSpec` are gone, `PIDGains` loses `success` and `status`, and `matlab::c2d(gains, Ts)` deploys continuous gains.
- Breaking: `ziegler_nichols`, `ziegler_nichols_step`, `tyreus_luyben`, `cohen_coon` and `lambda_tuning` are removed rather than made rules, since SIMC, AMIGO and LoopShape cover their models with a stated robustness: the Ziegler–Nichols family and Cohen–Coon tune for quarter-amplitude decay, and lambda tuning is SIMC without its cap on the integral time.
- Breaking: what a PID rule does not set is an option of `design::pid`, at most one of each: `InputLimits{.lower, .upper}` (one input), `DerivativeFilter{.Tf}`, `SetpointWeights{.b, .c}` and `AntiWindup{.tracking_time, .limits}`, the integral term's clamp in u's units; `LoopShape` fits the law with the filter and the weights.
- Breaking: no PID rule seeds a tracking time, so every design's integral holds against a clamp (conditional integration), as the LQ laws' do, unless an `AntiWindup{.tracking_time}` asks for back-calculation; `pidtune` seeded 1/ωc and the placements Tᵢ.
- Breaking: the motor current loop is a `design::pid` design: `motor::current_loop_pi(L, R, ω_c, Ts, opts…)` returns the `PIDResult` of Kp = ω_c·L, Kᵢ = ω_c·R at every bandwidth, and `FOController` takes each axis's design, with `set_gains(d, q)` in place of `tune(ω, b)` and the bandwidth constructor.
- Breaking: `smith_predictor_from_pid(pid, K, tau, L)` takes a `PIDResult` and its Ts, and `matlab::pidtune` returns an optional of continuous `PIDGains`.
- Breaking: `HarmonicSuppressor` is folded into `PRController`: `design::pr(gains, Ts, design::Harmonics{{1, 5, 7}})` runs as `PRController<T, 3>`, one resonator per harmonic with Kᵢ/h at h·ω₀ and Kp once, and `harmonic_suppressor`, `pr_harmonics` and `set_fundamental` are gone (`set_frequency` moves the bank).
- Breaking: PR and lead-lag laws read and set their limits with `limits()` / `set_limits()` and their gains with `gains()` / `set_gains()`, each refusing a value out of its domain, and an `InputLimits` among the design's options replaces the results' and runtimes' `u_lim`; `set_frequency` returns false where it ignored a frequency.
- Breaking: `design::pr` takes the linear law, `PRSpec{.Kp, .Ki, .w0, .wc}`, and its tracking time as an `AntiWindup{.tracking_time}` option, as `design::pid` takes `Parallel` and `AntiWindup` (`PRSpec::Tt` is gone); the result holds both in `PRGains`, which `gains()` and `set_gains()` read and retune, tracking time included.
- Breaking: the lead-lag designs take a spec, then Ts (`design::lead({.phase_max, .wc}, Ts)`, `lag`, `lead_lag`, `lead_lag_direct({.K, .z, .p}, Ts)`) and return one `LeadLagResult<T, NS>`, so `lead_lag`'s series, a `StateSpace` no runtime ran, runs as `LeadLagController<T, 2>`.
- Breaking: `design::repetitive` and `repetitive_binomial` take `({.w0, .gain, .q, .lead}, Ts)` in place of rates in Hz, and the spec's q scales the binomial filter.
- Breaking: `EncoderTracker` and `RelayAutotuner` are built from design calls, `design::encoder_tracker({.bandwidth}, Ts, opts…)` (an `InitialEstimate` and `InterpolatePosition` among the options, the loop certified at Ts) and `design::relay_test({.amplitude, .hysteresis}, Ts, opts…)` (`InputLimits` in place of `u_lim`, `OperatingPoint`, `LimitCycle` and `Timeout`), in place of `EncoderTrackerConfig` and `RelayAutotuneConfig`; the tracker gains `gains()`/`set_gains()` and `last_status()`, the relay `limits()`/`set_limits()`.
- Breaking: the PLLs take a design call, `design::pll(f_nom, Ts, {.bandwidth, .damping}, opts…)`, in place of the nominal-frequency constructor and its fixed Kp = 10, Kᵢ = 100: the loop filter's PI comes from the phase loop's natural frequency and damping, an `InputLimits` bounds the frequency offset, and `SinglePhasePLL`, `ThreePhasePLL` and `DsogiPll` retune with `gains()`/`set_gains()`.
- Breaking: the disturbance observers take the design shape: `design::dob({.bandwidth, .leak_time}, Ts, opts…)` in rad/s and seconds in place of a per-sample gain and leak, and `design::classical_dob<NQ>(plant, Ts, {.q_bandwidth}, opts…)` on the nominal plant in place of hand-discretized z⁻¹ arrays; a `DisturbanceLimits` option bounds d̂ (an `InnovationDeadband` is `dob`'s deadband), read and moved with `limits()`/`set_limits()`, and `DOB` retunes with `gains()`/`set_gains()`.
- Breaking: the bare-gain helpers `design::discrete_lqr`, `continuous_lqr`, `place`, `place_jordan` (with its `JordanBlock` and `JordanOptions`) and `lqr_gain` move into `design::detail`: a law is `design::state_feedback`, MATLAB®'s bare gains are `matlab::lqr`, `dlqr`, `place` and `acker`, and `dare` and `care` stay public as Riccati solvers.
- Breaking: `design::state_feedforward` and `design::output_inverse` take the design shape, a discrete model or a continuous plant and `Ts` (ZOH) then options: an `InputDelay<N>{θ}` inverts the plant whose input arrives late, and `output_inverse`'s controlled outputs are a `TrackedOutputs{{i, …}}` in place of a `damp::array`.
- Breaking: `design::pr` and the lead-lag designs refuse Ts = 0 with `invalid_sample_time`, where it meant a continuous design the runtime refused; the result's `to_ss()` and `to_tf()` are the continuous law.
- `LeadLagController` reports its command with `last_command()`, and `back_calculate` moves its recursion only when the output was clamped.
- `StateFeedback` (`controllers/state_feedback_runtime.hpp`) is the one runtime of every LQ design: `StateFeedback law{res}` deduces from any of them, with the members its design carries, and `LQR`, `LQI`, `LQG`, `LQGI` and `OFLQG` are aliases of it that refuse another kind's design, so `LQG law{res}` and the spelled-out types are as before. Every law with a target now shows it as `target` (an LQR or LQG with `TrackedOutputs`, any law with a `MeasuredDisturbance`), and an LQR with an `InputDelay` has `last_command()` and `applied()`.
- Breaking: `KalmanFilter`'s model constructor takes the noise as the designs spell it, `KalmanFilter kf{sys, {.process = Q, .measurement = R}, x0, P0}`, with x̂₀ and P₀ positional (zero and the identity by default); `KalmanFilterConfig` is gone.
- `OFMPC` is an alias of `MPC`, one runtime over its estimator: `MPC law{res}` runs every `design::mpc` design, now also one with a `KalmanNoise` and no disturbance model (a filter on the outputs, a regulator or the QP about the target of r), which no runtime took, and `OFMPC law{res}` deduces the same law from an offset-free design and refuses any other. Breaking: a measured-state `MPC` loses `state_estimate()`, which only a filter has, and `MPC::Result`.
- Breaking: `design::mpc` with no `TrackedOutputs` and no disturbance model is a regulator, as `design::state_feedback` is: its `MPC` takes no r, `control()` and `step(x)` (with a measured disturbance `control(d)` and `step(d, x)`, about the steady state that holds every output at 0), and stores no map of r. An MPC that took r on every output, as 0.3's did by default, spells it `design::mpc<NP, NC>(plant, weights, TrackedOutputs{})`, with the same commands; `MPC<…, NH>` counts the outputs it holds, 0 for a regulator, every output by default. `design::steady_state_target` with no list, spec or measured disturbance holds nothing and no longer compiles: `TrackedOutputs{}`.
- Breaking for a plant with more outputs than inputs: a steady-state target holds at most one output per input, so a `TrackedOutputs` (`TrackedOutputs{}` too) or a disturbance model's `.outputs` that holds more, and a regulator under a `MeasuredDisturbance`, no longer compile, where the target was a least-squares compromise that held none of them. Name the outputs r holds, `TrackedOutputs{{i, …}}` (r = 0 to regulate them) or the spec's `.outputs = {i, …}`.
- Every LQ law and MPC reads its run-time limits with `limits()` and sets them with `set_limits(lim)` (a breaking change): the LQ laws' public `u_lim`, `integral_lim`, `demand_lim` and `disturbance_lim` and the OFMPC's `disturbance_lim` move into `design::StateFeedbackLimits` (`input`, `input_rate`, `integral`, `demand`, `disturbance`) and `design::MPCLimits` (`input`, `input_rate`, `output`, `state`, `disturbance`, for 0.3's `u_lim`, `du_lim`, `y_lim` and `x_lim`), so `law.u_lim = {…}` becomes `auto l = law.limits(); l.input = {…}; law.set_limits(l);`, which refuses a NaN or infinite end, a lower end above its upper one or a demand limit the law cannot hold, and changes nothing. An LQ design's result holds the same struct as `limits` in place of its `u_lim`, `integral_lim` and `demand_lim` (`res.limits.input`), and so does an `LQRResult`. A `constexpr` design's `Law` refuses a demand limit other than its own and an MPC with an `InvariantSet` a change of its QP's limits, its `disturbance` still moving; the laws' sizes are unchanged.
- `design::mpc` loses its third template parameter, the terminal set's room, which the `InvariantSet` option now carries: `mpc<NP, NC, NT_max>(…)` with an invariant terminal set becomes `mpc<NP, NC>(…, InvariantSet<NT_max>{…})`. An `InvariantSet` with no room, with NC < NP or with a `StateLimits` no longer compiles, where the design refused it at run time.
- Breaking: `design::mhe` takes its state limits as a trailing `StateLimits{.states = {i, …}, .lower, .upper}`, as `design::mpc` does, and `MHEConstraints` is gone: the QP carries rows for the listed states alone, soft by default as the MPC's, so a hard bound is `StateLimits{.states = {0}, .lower = {0.0}, .lower_ecr = {0.0}}`. `MHE<NX, NU, NY, NH, T, NXC>` counts the bounded states before its solver, and `MHE est{res}` deduces it.
- Breaking: `MHE` takes a template flag `HoldsInputDelay` before its solver, false where an `InputDisturbance` rides an `InputDelay` and the window estimates the delay states, so a solver spelled by hand is `MHE<…, NM, ND, HoldsInputDelay, Solver>`; `MHE est{res}` still deduces both.
- `StateLimits` moves from `controllers/mpc.hpp` to `design/state_limits.hpp`, which `mpc.hpp` and `mhe.hpp` export.
- `design::mhe` takes its QP budget as a trailing `QPIterations{n}`, as `design::mpc` does, in place of `MHEConstraints::max_qp_iterations`, and `QPIterations{0}` is refused (`invalid_parameter`) where a 0 meant the default. `QPIterations` moves to `design/qp.hpp`, which `mpc.hpp` and `mhe.hpp` export.
- An offset-free MPC with an `InputDelay` carries the delay states per input in its type, `OFMPC<…, NXC, NYC, NID, NH>` as `MPC`'s, so its `x_ref` is on the plant's states as the LQ laws' is; `OFMPC law{res}` and `Law<kRes, T>` deduce it.
- Each trailing design option names its kind, `using option_kind = design::kind::InputLimits;`, and `design::OptionOf<O, Kind>` tests it; every design refuses a kind given twice with that kind's hint (`One InputLimits bounds every input: …`), and `state_feedback` a `KalmanNoise` beside `ObserverPoles`.
- Breaking: `MPCLimits` takes the bounded states before the bounded outputs, `MPCLimits<NU, NXC, NYC, T, ND, NDU>`, as `MPC` and `MPCArtifacts` do, and an MPC runtime is 16 bytes smaller in float: its QP data no longer repeats the terminal ingredient and the QP budget.
- Breaking: `design::linearize(f, h, x_op, u_op)` and `matlab::linmod` read the outputs off what h returns, so `linearize<NX, NU, NY>(…)` becomes `linearize(…)`, or `linearize<NX, NU>(…)` for an operating point in braces.
- Breaking: `sim::simulate`, `simulate_sampled`, `simulate_state_feedback` and `simulate_discrete_nonlinear` read the outputs off what the output map returns and the inputs off what the controller returns, so `simulate<NX, NU, NY>(…)` becomes `simulate(…)`.
- Breaking: a `Matrix`, `ColVec` or `RowVec` literal gives every entry, its shape checked at compile time, so a short one no longer zero-fills and a long one no longer drops its extra entries at run time: neither compiles. `Quaternion{w, x, y, z}` takes all four components, and `DCM` and `Transform4` take their rows the same way.
- Breaking: `InputLimits` and `InputRateLimits` take their inputs from their braces, `InputLimits{.upper = {40.0, 1.0}}` for two inputs bounded above, inside a template on clang too; an end is a braced list, so one set from a `ColVec` is written entry by entry.

- An MPC's weights and output limits are on every output of the plant, `MPCWeights<NU, NY>` sized from it and `OutputLimits` indexing the rows of C, and a disturbance model's `.outputs` names the outputs r holds, as in the OFLQG, no longer the only outputs the QP sees. A design that listed outputs and weighed only those gives them their weights and the others zeros, the same design.
- Ru weighs the input's deviation from the steady-state target's input, the steady input that holds r, so an Ru weight no longer leaves an offset and an offset-free MPC runs as one `step(r, y)`. `set_input_target` replaces that anchor with an operating point, and `clear_input_target()` returns to it; before, Ru pulled toward zero until an input target was set.
- An MPC without a disturbance model, on the measured state (a `MeasuredDisturbance` too) or through a filter, takes its target from `steady_state_target`'s design on the held outputs, as the LQ laws do. With as many held outputs as inputs a steady state that is not unique, or with fewer one that cannot hold every r, is refused (`singular`) where the nearest equilibrium was taken.
- `InputLimits{.lower, .upper}` is the one option for the limits on u and `InputRateLimits{.lower, .upper}` for those on Δu, among the trailing options of `design::state_feedback` and `design::mpc`, and they replace `LQRLimits` and `MPCConstraints`' `u_lim` and `du_lim`: the MPC's positional constraints argument is gone, `design::mpc<NP, NC>(plant, Ts, weights, InputLimits{.lower = {…}, .upper = {…}}, InputRateLimits{.lower = {…}, .upper = {…}}, …)`, its inputs and moves unbounded when they are left out.
- An MPC's QP carries rows on Δu only with an `InputRateLimits`: without one the QP, and the law that holds it, is 2·NC·NU rows smaller, the commands the same and `MPCLimits::input_rate` empty. A design that bounds Δu is the QP and the law it was. The default solver of an `MPC<…>` spelled out is sized for a QP without them.
- The limit options take flat `.lower` and `.upper` ends, each unbounded when left out, in place of a nested box (a breaking change for `DemandLimit`, whose `.lim` 0.3 shipped): `InputLimits{.lower = {-12.0}, .upper = {12.0}}`, `OutputLimits{.outputs = {1, 2}, .lower = {…}, .upper = {…}}`, `StateLimits{.states = {2}, .lower = {…}, .upper = {…}}` and `DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26}`, the sizes deducing as before. `IntegralAction`'s box is `.limits`.
- An MPC's output limits, terminal ingredient and QP budget are trailing options, as its state limits are. `OutputLimits{.outputs = {1, 2}, .lower = {…}, .upper = {…}}` (with `.lower_ecr`, `.upper_ecr`) bounds only the outputs it lists, and the QP carries rows for those alone, so a design without one has no output rows; `DareCost{}` or `InvariantSet<64>{.target_margin = 0.05}`, at most one, replaces `terminal` and `terminal_target_margin`, and `MPCTerminal` is internal; `QPIterations{n}` replaces `max_qp_iterations`. The runtime's `output` limits are on the listed outputs.
- `MPCWeights` loses `u_target`: an input target is an operating point the runtime holds, `set_input_target(u)`.
- An MPC's limits on states it does not track are an option of their own, `StateLimits{.states = {1}, .lower = {-0.3}, .upper = {0.3}}`, which takes its count from its list, in place of `MPCConstraints`' `x_states`, `x_lim`, `x_lower_ecr` and `x_upper_ecr` (`.lower_ecr`, `.upper_ecr`). The runtime's `limits()` and `set_limits()` keep them, as `state`.
- A `CustomDisturbance` that leaves `.Cd` out names no sizes: `CustomDisturbance{.Bd = sys.B}` is `CustomDisturbance<NX, 0, ND>`, NY 0 meaning d reaches no reading, and the design reads C_d as zero on the plant's outputs.
- The disturbance models take their count of held outputs from their list, as `TrackedOutputs` does: `InputDisturbance{{0, 2}}` is `InputDisturbance<2>`, and `CustomDisturbance{.Bd = Bd, .Cd = Cd, .outputs = {0}}` deduces every size. Their `outputs` is a C array; with none listed the option has no `outputs` member.
- The library, the tests and the examples write `StateSpace{…}` with no template arguments wherever the initializer gives every size, 298 places; each was checked to deduce exactly the type it named before.
- `design::state_feedback(plant, [Ts,] weights, opts...)` replaces `lqr`, `lqi`, `lqg`, `lqgi` and `oflqg`: its options pick the law, an `IntegralAction` for LQI, a `KalmanNoise` for LQG, both for LQGI, a noise and a disturbance model for OFLQG, `TrackedOutputs` for a tracking law. `design::mpc` takes the noise and the disturbance of what was `ofmpc`, and `design::kalman` its noise, the same way. Every design's features trail as a pack recognized by type, in any order, and an `InputDelay` moves there from before the weights: `state_feedback(plant, Ts, weights, KalmanNoise{.process = Qc, .measurement = 0.01}, InputDelay<3>{θ})`. A `KalmanNoise` deduces its sizes from its fields, a scalar for one channel. Integral action carries its own numbers, so the weights are the same with or without it: `IntegralAction{.Q = 80.0}` holds the integrators' cost, and `.outputs`, `.limits` and `.tracking_time` what `LQIConfig`'s `Q_integral`, `integral_lim` and `tracking_time` held; `LQIConfig` is internal. The cost is `LQRWeights{.Q, .R, .N}`, which `LQRConfig` was without its limits: those are options, as the gain does not depend on them, `InputLimits{.lower = {-12.0}, .upper = {12.0}}` and a `DemandLimit`. A `DemandLimit` lists its outer terms by index, the plant states then the integrators, `DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = …, .upper = …}`, and takes their count from its list; it replaces `.demand_lim`'s one flag per term and `IntegralAction`'s `demand_outer`, and a runtime takes one at run time through `set_limits()`, `l.demand = DemandLimit{…}` (`= {}` turns it off). `TrackedOutputs{{0, 2}}` takes its count from its list too. 44 design overloads become 8, and every LQ design returns a `StateFeedbackResult`; `matlab::` keeps the MATLAB® names.
- `state_feedback_core.hpp`, the runtime the LQ laws share and all of it `detail::`, moves to `controllers/detail/`.
- The header a design is in deploys its law: `state_feedback.hpp` includes the LQR, LQI, LQG, LQGI and OFLQG runtimes, and `ofmpc.hpp` folds into `mpc.hpp`, so `Law<kRes, T>` of an LQI or an OFMPC no longer needs a second header. `lqr.hpp` and the other runtime headers no longer bring the design.
- `Law<kRes, T>` is declared in `controllers/law.hpp`, which every header that specializes it exports, and the rest of `law_detail.hpp`, which `law.hpp` exports, moves to `controllers/detail/`. `lqg.hpp`, `lqgi.hpp` and `oflqg.hpp` export their law, configs and `KalmanNoise` (and `oflqg.hpp` the disturbance models) as `lqr.hpp` and `lqi.hpp` export theirs; `mpc.hpp` exports `KalmanNoise` and the disturbance models. `control.hpp` exports `backend.hpp` (`damp::clamp` and the other aliases), `math/math.hpp` (`damp::abs`, `damp::sqrt`, …) and the public headers it reached only through others (`complex.hpp`, `steady_state_target.hpp`, `invariant_set.hpp`, `model_result.hpp`, `dynamics.hpp`, `ins_mechanization.hpp`), the parts of `matrix.hpp` mark themselves private to it, and so does every `detail/` header (`law_detail.hpp` to `law.hpp`, `state_feedback_core.hpp` and `design/detail/config.hpp` among them) and the other internal ones (`constexpr_math.hpp`, `math_backend.hpp` and `trig.hpp` to `math.hpp`, `matrix_traits.hpp` to `matrix.hpp`, `joseph.hpp` to `eskf.hpp`), each exported by the header it names; `control.hpp` exports `split_real.hpp`. clang-include-cleaner no longer adds `law_detail.hpp`, `detail/lq_law.hpp`, `backend.hpp` or `matrix/core.hpp` to a file that includes `control.hpp`, or a part of `matrix.hpp` to one that includes a single law's header, and the examples include `control.hpp` (`workbench.hpp` in the three SILs that simulate) in place of the 2 to 20 headers each named.
- An MPC or OFMPC takes its reference and its input target braced, one value per channel (`control({0.3, 0.0})`, `set_input_target({0.1, 0.2})`), or as the scalar of a single channel. `set_input_target` takes an `InputTarget`, held or per move, so a braced `{x}` no longer reads as both.
- An OFMPC's filter is its public `estimator` member, as an OFLQG's is, no longer an `estimator()` accessor. `FixedGainObserver::reset(x0, d0)` restarts the estimate at x0 on the law's model and d0 on the disturbance, absolute as `state_estimate()` and `disturbance_estimate()` report them; before, an offset-free filter's `reset(x0)` took the deviation from its anchor.
- `LQRConfig`, `LQIConfig` and `MPCWeights` take their sizes from the fields a named one sets, with one input, integrator and controlled output unless a field says otherwise: `LQIConfig{.Q = diag(10.0, 1.0), .R = {1.0}, .Q_integral = {80.0}}` is `LQIConfig<2, 1, 1>`. A single weight is braced; the positional guides that kept `{.Q, .R, .demand_lim}` from deducing are gone.
- A Kalman design (`kalman`, `lqg`, `lqgi`, `oflqg`, `mpc` and `ofmpc` with noise, `mhe`) reads a plant that declares no noise inputs (`StateSpace<NX, NU, NY>`) as noise on every state and reading, G = I and H = I, so its `KalmanNoise` is NX × NX and NY × NY and the plant needs no `<…, T, NW, NV>`. Before, such a plant took only a `KalmanNoise<0, 0>`.
- `PRResult::Tt` and `PRController::Tt` are `tracking_time`, the name the LQI and LQGI runtimes give the same back-calculation tracking time.
- Every example SIL checks what it prints and returns nonzero when a result leaves its band, so `make` fails on a change in behavior, not only on a crash. Before, 2 of 18 did.
- `StateSpace::is_discrete()` and `is_continuous()` are both false for a `Ts` that is NaN, ±Inf or negative: such a model has no time domain, and every design, conversion and analysis that reads one refuses it (`invalid_sample_time`, or an empty result). Under `-ffast-math` a NaN `Ts` read as continuous.
- A design given an option it does not take says which it takes: the error names the kinds of the one list its call checks, which `docs/design_calls.md`'s option matrices are printed from, and `design::repetitive` and `design::eso` refuse an option the same way.
- `design::steady_state_target` takes every option of `design::state_feedback` and `design::mpc`, so a law's pack gives its target unchanged: an `IntegralAction` holds an LQI's integrated outputs at 0 under a measured d, as the law's target does, and the limits, `DemandLimit`, `Handover`, the terminal option and `QPIterations` are ignored.
- `design::pid`, `design::pr` and the lead-lag designs refuse an `InputLimits` on more than one input with the message every other SISO law gives ("This law has one input"); lead-lag's said "one output".
- `design::smith_predictor` with an option, or a rule other than SIMC, where its primary goes says what that place takes, a rule or gains before the options, rather than `design::pid`'s message about its rule.

### Removed

- Breaking: `design::place_observer` and `PlaceObserverResult`: `design::observer(plant, [Ts,] {p, …}, opts…)` places the filter on the same model, with the filter designs' options.
- Breaking: `design::reduced_order_observer`, `ReducedOrderObserverResult` and `ReducedOrderObserver`: a full-order `design::observer` carries θ̂ between readings, where the reduced one held a stale θ (see the guide's encoder recipe).

- `design::lqg_from_parts(kest, reg)` (a breaking change: 0.3 shipped it): an LQG is one call, `design::state_feedback(plant, [Ts,] weights, KalmanNoise{…})` (or `ObserverPoles{…}`), with the same gain, filter and commands, and `matlab::lqgreg(kest, k)` still assembles one from its halves.
- `LQR` no longer runs a bare gain, `design::place`'s `PlaceResult` or `discrete_lqr`'s `LQRResult` (a breaking change: the releases through 0.3.1 ran both), so `design::state_feedback` is the one way to build a law: `LQR law{design::place(plant, poles, Ts)}` becomes `LQR law{design::state_feedback(plant, Ts, design::Poles{…})}` and `LQR law{design::discrete_lqr(A, B, Q, R)}` becomes `LQR law{design::state_feedback(sys, {.Q = Q, .R = R})}`, the same gains. `matlab::lqr`, `dlqr`, `place` and `acker` stay the bare gains, as MATLAB®'s are.
- `design::OFLQGResult`, an alias nothing used: an OFLQG design returns a `StateFeedbackResult`, as every LQ design does, and `OFLQG law{res}` or `Law<kRes, T>` deploys it.

### Fixed

- `design::pid` with `Poles{…}` keeps a fast-sampled law's gains in float: they are formed in 1 − z, where a fast current loop's Kᵢ kept about three digits.
- A reading that is not finite is refused, the estimate and the covariance left as they were, by `KalmanFilter`, the EKF and the UKF (as their `last_status()` documented) and by the ESKF's `update_innovation`, where a NaN entered the estimate: a MARG `ESKFOrientationFilter` turned its quaternion to NaN on a NaN magnetometer reading.
- `ESKFOrientationFilter` and `InsNavigator` report `last_status()` refused for a reading handed to them while not `valid()`, as every other estimator does, where they kept the last update's status.
- An `ExtendedKalmanFilter` or `UnscentedKalmanFilter` whose model is not finite where a predict evaluates it leaves its estimate and factor as they were and is not `valid()` until `reset(x0, P0)`, where the EKF wrote NaN into both.
- A law through a `FixedGainObserver` (LQG, LQGI, OFLQG, an MPC with a filter) no longer diverges where g++ vectorizes its loop under `-ffast-math`: g++ 14 and 15 at `-march=x86-64-v3` carried the estimate twice, formed the innovation from one copy and corrected the other, which then ran open loop, so a delayed LQGI on an unstable plant ran away in double and in float. `update` now reads one stored estimate, and `make` also runs the filtered LQ suites built for x86-64-v3.
- Every other runtime that corrects an estimate with its innovation (the Kalman filters, the ESO, MHE, the ESKFs, the orientation filters, the PLLs and their SOGI and MSTOGI, `SogiFll`, the trackers, RLS) reads one stored estimate, as `FixedGainObserver` does, so none can run open loop where a compiler vectorizes it under `-ffast-math`. An `MHE` or `MPC` ticked while not `valid()` reports `last_status()` `QPStatus::Refused`, where it kept the last solve's status.
- Breaking: an MPC's block is `res.to_ss()` on the design's result, the steady-state target folded into its r and d gains, so closed around the plant it is the runtime's loop with the terminal cost and Ru, the held outputs' DC gain from r 1; `res.mpc.to_ss()`, which left the target's pull out of those gains, is removed.
- A DPWM mode no longer reports `is_clipped` in its linear range where multiply-adds fuse (x86-64-v3, Cortex-M4F/M7): the duty it puts on a rail lands an ulp past it there, and a duty now counts as clipped only past a rail by more than its roundoff.
- `design::esc` refuses a dither faster than its Ts allows with an empty result, as every refusal; it returned the gains filled in.
- `KalmanFilter kf{plant, noise}` on a plant that names no G or H reads it as the designs do, noise on every state and reading; it deduced a filter with no noise at all.
- `ExtremumSeekingController::back_calculate` compares the input applied with the command `step()` returned or `track()` recorded; it recomputed `input()`, which differs after `track(u)`.
- `design::pr` refuses `Harmonics` orders listed twice or out of increasing order (`invalid_parameter`): two resonators at one frequency doubled its gain.
- `design::kalman`, `design::observer` and `design::mhe` refuse a `CustomDisturbance` whose B_d or C_d is not finite with `bad_weights`, as `steady_state_target` does; the status depended on where the NaN landed.
- The docs of `design::state_feedback`, `kalman`, `observer`, `mpc`, the repetitive law, the options, `Law` and the `matlab::` aliases say what the code does ([#176](https://github.com/Wetmelon/damp/issues/176)): the statuses each refusal gives, filters other than a `KalmanNoise`, the outputs an MPC bounds, the preview under an input delay.
- An `MHE` survives a reading or an input that is not finite: its arrival step refuses the sample as it leaves the window (`last_arrival_status()`), and a QP that gives no estimate leaves the prediction standing. Before, one NaN reading reached the arrival mean and every later solve failed.
- `Bounds::as` keeps a NaN or ±Inf end one, so `valid()` refuses it after the conversion every design and `set_limits` make: before, +Inf read as unbounded, and under `-ffast-math` a NaN could too.
- `Law<kRes, T>` of a failed `constexpr` MPC design on the measured state no longer compiles, as an LQ design's and a filtered MPC's do, and the error names the status; it compiled before, `valid()` false at run time, and only `constinit` refused it.
- A `DemandLimit` whose box has an infinite or NaN end is refused (`invalid_parameter`), by the design and by `set_limits()`: its conversion to the law's scalar read an infinite end as unbounded before the box was tested.
- A `constexpr` design refused for its sample time now says why plain braces cause it. `fn(plant, {}, {…})` is the sampled form with Ts = 0, for a discrete plant as for a continuous one; the compile error's note at `design_refused::invalid_sample_time` names both right spellings, `fn(plant, weights, …)` for a discrete plant and `fn(plant, Ts, weights, …)` for a continuous one.
- Inside a template, clang deduces nothing from a designated field set to a literal or a constant ([llvm/llvm-project#114870](https://github.com/llvm/llvm-project/issues/114870)), so a test's `IntegralAction{.Q = 1e6}` in a function template did not compile there: the tests name the type, `IntegralAction<double>{.Q = 1e6}`, the design's message says to, and the [known limitations](docs/known_limitations.md) list the options it reaches. `make clang-tests` builds and runs the three test runners with clang as well, and the tests and examples build on clang without a warning, a `ColVec` written flat, `ColVec<2>{a, b}`, where `ColVec<2>{{a}, {b}}` drew clang's `-Wbraced-scalar-init`.
- Under `-ffast-math` a NaN passed the guards meant to refuse it, since g++ folds `!(x > 0)` into `x <= 0`, which a NaN fails: a cutoff, Q, sample time, gain, limit or config field in the filters, the controller and observer runtimes, the estimators, the PID and MPC helpers, the toolbox, the motor helpers and the host simulation. Each guard now tests finiteness by the bit pattern and refuses a NaN, or a +Inf where the value must be finite, as it documents; a PWM duty map parks mid-rail on a NaN bus voltage, and `analysis::arange` with a NaN step returns empty instead of looping forever. Inputs that had no check get one: `SmithPredictor`'s model pole, `SogiFll`'s FLL gain, the disk-margin skew, the adaptive ODE solver's options, the discrete PID runtimes' gains and others.
- An MPC or OFMPC built at run time from a design whose filter or target was refused reports `valid()` false and holds its input, as one with a refused QP does; it ran on the refused target before.
- The FOC SIL reported a 98% rise time one tick short (0 ms for the PI), and the LPF SIL called its first-order filter second-order Butterworth. The workflow SIL ran 2 s, before its 1 Hz PR mode settled; it runs 20 s and ends at r.
- The docs listed `/` as `StateSpace` feedback, which no operator defines (`a / b` did not compile). `feedback()` is the one spelling: in MATLAB®, ControlSystems.jl and python-control `/` is right division, a·inv(b).
- `design::mpc` and `design::steady_state_target` refuse a `CustomDisturbance` off the plant's sizes with its message, as `kalman` and `state_feedback` do, where they failed on a missing overload; every design says a number is not an option.
- `mat::svd` of a matrix with a NaN or ±Inf entry returns zeros with `success` false, as every refusal does ([#211](https://github.com/Wetmelon/damp/issues/211)); it filled a `quiet_NaN()` constant, which read as 0 under clang's `-ffinite-math-only`.
- Every QP solver (`solve_qp`, the warm-start, ADMM, interior-point and MIQP solvers) refuses a NaN or ±Inf in H, f, A or b with `NonFinite` and reports no solution, x zero ([#211](https://github.com/Wetmelon/damp/issues/211)); under `-ffast-math`, `solve_qp` read a NaN bᵢ as an unbounded row, dropped it and reported `Success`.
- `sim::CachedZoh` reports `success`, and a failed one holds the state (Ad = I, Bd = 0) where it filled NaN; the cached-ZOH simulations then return the initial sample with `success` false, as they now do for a period that is not finite and positive.
- `maximal_invariant_set` refuses a NaN or ±Inf in A, G₀ or h₀ (`bad_weights`), and `ActionGovernor::as<U>()` keeps a NaN or ±Inf bound one for the solve to refuse, as `Bounds::as` does: under `-ffast-math` either could read a NaN as an unbounded row.
- `plot::XyPlotOpts`' axis ends are `std::optional`, left out for an automatic axis, where a NaN default marked one.
- `to_ss()` of an LQG, LQGI or OFLQG with an `OutputDelay` compiles, its filter on the late readings' delay states as the runtime's ([#209](https://github.com/Wetmelon/damp/issues/209)); it sized the filter by the law's model and did not.
- `ActionGovernor::as<U>()` and the MPC, MHE and invariant-set results' `as<U>()` convert a finite bound past float's range to float's unbounded value, as `Bounds::as` does ([#215](https://github.com/Wetmelon/damp/issues/215)); they cast it, which overflowed.

## [0.3.1] — 2026-11-17

The LQ integrators hold against a clamp by default again, as a PID's integral does.

### Changed

- The LQI and LQGI integrators hold against a clamp (conditional integration) when `tracking_time` is 0, the default, as a PID's integral does with `Kbc = 0`. A `tracking_time` above 0 unwinds them by back-calculation, and one up to Ts takes the whole excess each tick, 0.3.0's default: set `tracking_time = Ts` to keep 0.3.0's behaviour. Near its limit with noise on the reading, that default took each excursion that reached the clamp back from the integrators, from one side only, and an LQI settled short of r by about ten times the offset of holding; a slow integrator gave back for seconds what a short clamp took from it. Back-calculation still recovers from a long clamp without holding's overshoot.
- An LQ design whose (∂u/∂ξ)⁺ cannot be formed is refused only when it asks for back-calculation.

## [0.3.0] — 2026-11-17

Designs for a plant whose input arrives late, one limits and anti-windup contract for every law (with state limits on MPC and a bound on the offset-free laws' disturbance estimate), a Kalman filter and an MPC that hold in float, no fault at run time, and Damp after `Arduino.h`. The API breaks: `LQRWeights` is now `LQRConfig`, or `LQIConfig` with integral action, and a `SisoController` needs `back_calculate`.

### Added

- `MPCConstraints` takes `x_states` and `x_lim`, with their softness: an MPC or OFMPC bounds states it does not track over the horizon, soft or hard, and `set_limits` moves them. The type names how many, `MPCConstraints<NU, NY, T, NXC>`.
- `last_status()` on `KalmanFilter` and `ExtendedKalmanFilter`: whether the last measurement update was taken or refused (`UpdateStatus`), so the refusal `step()` drops is still there to read. MPC's `last_status()` reports its QP the same way.
- `OFMPC::disturbance_lim` clamps the disturbance estimate d̂ at each update, as on `OFLQG`, and `estimator()` has a mutable overload to restart the filter or set its estimate.
- `to_ss()` on an OFLQG design: the law as a discrete block at r = 0, its filter on [x; d] and the target's d̂ terms folded into the gain, to close on a plant other than the design's (one with another delay, say) for its poles.
- `LQRConfig` and `LQIConfig` take `demand_lim`, a `DemandLimit`: the LQ laws bound what the gain's outer terms ask of one state, read as a cascade (a balancing robot's position and integral asking for a lean), and the integrators unwind against it. Off by default, and free in a `constexpr` design's `Law`.
- `OFLQG::disturbance_lim` clamps the disturbance estimate d̂ at each update, so a load past it (a wall the plant is held against) does not wind d̂ and the target up, the way `integral_lim` bounds an LQI's integrator. Unbounded by default.
- `design::lqr`, `lqi`, `lqg`, `lqgi`, `oflqg`, `kalman` and `steady_state_target` take an `InputDelay` after Ts: the continuous plant, its weights and its noise, the cost and the noise discretized exactly on the delayed model. A measured-state law holds the registers itself, so `update` takes the plant state; a filter carries them with no noise on them.
- `LQRConfig`, the weights of an LQ design, takes `u_lim`, and `LQIConfig` also `integral_lim`: the LQR, LQI, LQG, LQGI and OFLQG runtimes clamp their command and their integral state to them, and unwind the integrators against that clamp with no `back_calculate`. Both are members of the runtime (`law.u_lim`, `law.integral.lim`), so a limit can move at run time.
- `Bounds::valid()`: no end NaN and no lower end above its upper one, the test `design::mpc` and `design::mhe` already applied.
- `u_lim` on `ADRCResult`, `STSMCResult` and `LeadLagResult`, and as a member of their runtimes and of `ExtremumSeekingController`: the command is clamped into it and the law's memory holds against that clamp.
- `back_calculate(u_sat, u_ff)` on `STSMCController`, `LeadLagController`, `ExtremumSeekingController`, `SmithPredictor`, `RepetitiveController` and `ClassicalDOB`: a clamp after the law is reported the same way to every law with memory.
- `back_calculate` on every SISO law and in the `SisoController` concept: P, PD and SMC take it as a no-op, and `HarmonicSuppressor`, `Cascade` and `SwitchedController` pass a clamp on to the laws they hold.
- `u_lim` on `PRResult`, `HarmonicSuppressorResult` and `SMCResult` and as a member of their runtimes: the command is clamped into it, and the resonators of a PR law or a harmonic bank hold against the clamp.
- `valid()` on the PID runtimes, the LQ laws, `MPC` and `OFMPC`, as on the other laws: false when built from a design they refuse, and the law sends 0 (an MPC holds its input).

### Changed

- `StateFeedbackResult` and the LQR, LQI, LQG, LQGI and OFLQG runtimes take a last template argument, NRU, the input registers of the law's model (0: none); K, S and e are on [x; v(k−1); …; v(k−NRU)] then the integrators.
- `damp::min`, `damp::max` and `damp::clamp` return by value on both backends, so a result bound to a reference cannot dangle on a temporary argument. The backends now agree: a tie gives `min` and `max` their first argument (a NaN too, without `-ffast-math`), and `clamp` with lo > hi gives hi, where `std::clamp` is undefined.
- `LQRWeights<NX, NU, NI>` is `LQRConfig<NX, NU>` for `lqr`, `lqg` and `oflqg`, and `LQIConfig<NX, NU, NI>` with `Q_integral` for `lqi` and `lqgi`: each has only its law's fields, the limits with the cost. A design called with braces, `{.Q = Q, .R = R}`, does not change.
- `mat::pseudo_inverse`, `mat::null_space` and `mat::two_norm` return an optional, empty when the SVD fails, where they returned NaN; `matlab::pinv` and `matlab::null` follow. `design::steady_state_target` with more outputs than inputs refuses a failed factorization, where it could report NaN maps as a success.
- `+` and `−` on matrices and views need equal shapes: a dimension of size 1 is no longer stretched to fit (NumPy's broadcast), so a missing transpose does not compile. An offset on every entry is `A + scalar`.
- A PID with an output limit and `Kbc = 0` holds its integral against the clamp (conditional integration), where it wound up, and `back_calculate` does the same for a clamp downstream. A `Kbc` still unwinds it by back-calculation.
- `PIDGains::discretize`, the PID runtimes' constructors and `design::esc` refuse a limit that is not a box, as the LQ and MPC designs do. In `ESCSpec`, `lower ≥ upper` no longer switches the clamp off.
- `ADRCController::last_command()` is the command the law returned, as on the other laws; the input its observer takes as applied is `applied()`.
- `Bounds::as` saturates a finite end past the narrower type's range.
- `state_feedback_core.hpp` holds only the runtime the LQ laws share. `LQRConfig`, `IntegralAction`, `NoEstimator` and `StateFeedbackResult` are in `state_feedback_types.hpp`, and the design behind them in `controllers/detail/`; `lqr.hpp`, `lqi.hpp`, `lqg.hpp`, `lqgi.hpp` and `oflqg.hpp` include all of it as before.
- `solve_qp` at its iteration budget: a solve that its last allowed iteration completes is `Success`, and a `MaxIterations` point is the minimizer on the constraints taken in so far.
- A float MPC riding a hard output limit at full input can read `Infeasible` on a tick whose rounded state is past the limit's reach, and hold its input. It returned `Success` there with the limit's row violated.
- `KalmanFilter` and `ExtendedKalmanFilter` carry the triangular factor S of their covariance, P = S Sᵀ: `covariance()` returns P by value, formed on each call, and `covariance_factor()` is S.
- A perfect measurement on `KalmanFilter` or `ExtendedKalmanFilter` (R = 0, or a zero-variance row of R) is taken at the rounding of its own prior variance: the estimate reads it to eps, and the covariance keeps eps times the prior there instead of zero.
- A P₀ or a Q of `KalmanFilter` or `ExtendedKalmanFilter` may be singular, and one that is not positive semidefinite or not finite does not compile where the filter is constant-evaluated; at run time P₀ becomes the identity and such a Q adds no process noise.
- The update of `KalmanFilter` and `ExtendedKalmanFilter` takes far less stack, about a ninth for a large filter; a `KalmanFilter` that holds its matrices is larger by the factors of its Q and R.
- Damp never faults at run time. A PID runtime built from gains it refuses is invalid where its constructor trapped, `DiscretizationResult::value()` of a refused result is the zero model, and a matrix initializer longer than the matrix drops the extra entries; each is still a compile error under constant evaluation.
- `Cascade` holds the outer law while the inner law's command is clamped, at its `u_lim` or by a clamp reported with `back_calculate`, so an outer integrator no longer winds up while the inner loop cannot follow.
- `SwitchedController` starts a law with a tracking mode, a PID, from the command the plant last received when it is switched in, where it started from its reset state.
- `PRController` with `Tt = 0` holds its resonant section against a clamp reported with `back_calculate`, where it ignored the report.
- The integrators' limits of the LQI and LQGI runtimes and their design results are `integral_lim`, the name `LQIConfig` gives them, where they were `integral.lim`.
- The LQI and LQGI integrators unwind against a clamp by back-calculation, where they held (conditional integration): a law recovers from a long clamp without the overshoot. `tracking_time` on `LQIConfig` and the runtimes slows it; the default takes the whole excess back each tick.

### Fixed

- Damp's headers compile after `Arduino.h`, the order an `.ino` sketch gets: Damp undefines Arduino's `abs` macro, as `<cstdlib>` does, and no longer names anything its `F`, `PI` or binary-constant (`B1`) macros rewrite.
- A float MPC with soft output limits solves its QP on every tick. Once the moves sat on their limits the active-set solver ended `Degenerate`, or called a feasible problem `Infeasible`, on up to every tick of a recovery from outside the limits; it now keeps an orthogonal factorization of the active constraints.
- `solve_qp` in float no longer returns `Success` with a constraint violated past its tolerance: the point is recomputed on the active constraints after each step, and every solved point meets its rows.
- PID back-calculation with a `Kbc` under half of `Ki·Ts` diverged, and overshot under `Ki·Ts`; it takes at most the whole excess per tick.
- An LQ design refused for its limits no longer carries them into a runtime, and an `integral_lim` narrowed at run time pulls the integrator in on the next tick.
- `PRController<float>` and `HarmonicSuppressor<float>` hold a resonance far below the sample rate, where the output used to lose its gain at ω₀ or run to Inf (f₀/fs = 5e-5). The resonant section, `PRController::resonant`, is a `PRResonator` on the output and its increment instead of a `Biquad`.
- `KalmanFilter` and `ExtendedKalmanFilter` in float keep their covariance under a prior far wider than a reading's noise: stored as P it went indefinite within a few ticks once P₀/R passed about 10⁵, and nearly every later update was refused.
- `PRController` with a tracking time `Tt` under the sample period overshot the realizable command on each unwind, and diverged under half of it; it takes at most the whole excess per tick.

## [0.2.2] — 2026-11-10

A fix for graded matrices, which 0.2.1's balancing change broke.

### Fixed

- Balancing takes a matrix's grading out in full again, and keeps it only where it pays, so `logm` of a graded matrix in float has the accuracy of the ungraded one (0.2.1 lost up to 16×, and failed a test on some hosts). A matrix of one scale is still left unscaled.

## [0.2.1] — 2026-11-10

Numerical robustness fixes across the matrix core, tested in float first, and Damp on the PlatformIO registry.

### Added

- `library.json`: Damp on the PlatformIO registry, `lib_deps = wetmelon/damp@^0.2.1`.

### Changed

- `mat::ldlt` pivots, P·A·Pᵀ = L·D·Lᴴ with 1×1 and 2×2 blocks, so `LDLT` gains `perm` and `e`. `ldlt_solve(A, B)` is unchanged.
- `QRDecomposition::full_rank()` is removed: it was not a rank test. Decide rank with `mat::rank`.
- An eigenvalue, Schur entry, generalized eigenvalue or singular value that overflows the type is a failure (`success = false`), not an Inf.
- For a matrix with isolated eigenvalues, `EigenResult::schur_vectors` includes the balancing permutation, and `values` can come in a different order.

### Fixed

- Balancing counts the diagonal in its row and column norms, so a matrix whose diagonal dominates is no longer over-scaled. This fixes `sqrtm_jordan_3`, which failed `make` on Intel and generic-tuned hosts. `balance_states` does the same.
- Eigenvalues and Schur forms balance with a permutation step: triangular, cascade and integrator-augmented matrices get exact eigenvalues, where a 4×4 with all-negative eigenvalues could return a positive one.
- Real Schur forms, `lyap`, `sqrt` and `log` hold from 1e-30 to 1e30 in float and from 1e-300 to 1e300 in double. A complex pair used to come back wrong past about 1e±19 in float and 1e±155 in double.
- A lower-triangular 2×2 Schur block is exchanged exactly instead of losing its small eigenvalue to cancellation.
- The QR sweep's reflector stays symmetric under `-ffast-math`, so the Schur form keeps the accuracy of a build without it.
- QZ (`generalized_eigenvalues`, `transmission_zeros`) solves its 2×2 blocks without cancellation: close eigenvalues keep their digits, and a real pair no longer comes out complex.
- QZ scales the pencil by powers of two, so ‖A‖/‖B‖ no longer has to stay within about 1e±18 in float.
- `svd` prescales by a power of two, so a matrix near the ends of the type's range no longer returns all-zero singular values as a success.
- `cholesky`, LU and the triangular solves refuse a NaN or Inf pivot under `-ffast-math`. `KalmanFilter::update` with a NaN in R returns false and leaves the state untouched.
- `ldlt` stays accurate on indefinite matrices (a float case went from 3.6e-3 relative error to 4.7e-9) and refuses NaN under `-ffast-math`.
- `state_feedforward` and the decoupling in `output_inverse` decide rank by singular values, so a rank-deficient B is refused whatever its column order.
- Norms pass a NaN or Inf entry through, so a `residual.norm() <= tol` check no longer passes on a NaN residual.

## [0.2.0] — 2026-11-09

One runtime and one set of tick verbs for every LQ and MPC design, input and output delay in the plant model, and a core that builds with no C++ standard headers. The API breaks from 0.1.0 throughout: see Changed and Removed.

### Added

- `design::oflqg` / `OFLQG` and `design::ofmpc` / `OFMPC`, output-feedback LQG and MPC, over one shared state-feedback core.
- `TrackedOutputs`: LQR and LQG can `control(r)` / `step(r, m)` through the model's steady-state target.
- `design::output_inverse` / `OutputInverse` and `design::state_feedforward`.
- `InputDelay<N>{θ}` and `OutputDelay<N>{θ}` on `discretize`: input and measurement delay in N registers, exact under ZOH, one delay per channel if needed. Tustin pre-warp: `discretize(sys, Ts, Tustin, w0)`.
- `Law<kRes, T>`: a `constexpr` design runs on its constants, so its matrices take no RAM and its exact zeros cost no code. It covers the LQ family, the observers, ESO, ADRC, `StateFeedforward`, `OutputInverse`, OFMPC's filter, and `design::kalman` through `Law<kRes, T>::Recursive`.
- `SparsityPattern` and `PatternMatrix`: zeros and ones fixed at compile time, other entries at run time, used by the ESKF, the INS and `KalmanFilter::update`. A 15-state `F P Fᵀ` on a Cortex-M4F drops from 37,618 to 3,906 estimated cycles.
- `DiscretizationResult`, `lft` and canonical forms; transmission zeros (QZ), `norm_hinf` and disk margins on the host.
- `diag` / `blkdiag` / `hcat` / `vcat`, `mat::ldlt`, `lyapunov_cholesky` / `dlyapchol`, an SOS IIR cascade, `sim::quantize`, and encoders under `damp/encoder/`.
- `design::eso` / `ESO`, the Han–Gao extended-state observer on its own, and `reset(z0)` on `ESO` and `ADRCController`.
- `FeedbackLaw`: `control(r)` and `step(r, m)` on top of the `FeedbackRuntime` lifecycle.
- Examples `heater_ofmpc` and `heater_lqg`; [docs/guide.md](docs/guide.md), from plant to law with MATLAB®, firmware and python-control names; [docs/known_issues.md](docs/known_issues.md), compiler bugs that change results.
- `make workbench-check`, and the README and guide snippets compiled as checks. The ETL backend takes any copy of ETL on the include path. CMake alias `wetmelon::damp`.

### Changed

- One tick vocabulary: estimators `predict` / `update`, controllers `control`, `step` for a whole tick, and `back_calculate(u_sat, u_ff = {})` for the applied input. Ts lives on the design.
- Every design reports `success` / `DesignStatus` and `explicit operator bool()`, a refused `constinit` law names the cause, and every `*Result` struct is `[[nodiscard]]`.
- `Luenberger` → `FixedGainObserver`, `ReducedLuenberger` → `ReducedOrderObserver`, `design::luenberger` → `design::place_observer`, with their results and header renamed to match.
- `mat::EigenResult::values` is a `damp::array<damp::complex<T>, N>`, like the other eigenvalue lists.
- `LQRWeights` takes NX, NU, NI, T (`LQRWeights<2, 1, 1>` is LQI); `design::lqr` follows the plant's time domain; `PIDGains` is the PID result; `design::kalman` takes a disturbance spec.
- MPC and MHE are allocation-free in `control.hpp`. An infeasible MPC tick holds the last applied input, and a horizon too short for an input to reach any output is refused unless a terminal cost or an `Ru` weight covers it.
- The core builds on ETL with no C++ standard headers (`ETL_NO_STL`), checked by `make nostd-check`. With no profile and no backend macro it builds on the host defaults without a warning.
- The examples and the guide deploy as `Law<kRes, float>`, and the README and the guide show the three deploy forms side by side.
- Matrix operations skip the zero-fill of results they write in full, taking `memset` and `memcpy` off the run-time path: a dense 3-row ESKF update drops from 61,809 to 51,463 estimated cycles on a Cortex-M4F.
- Compilers: GCC 11.3+ and Clang 19+; Clang on Windows targets MinGW's libstdc++. MSVC is not supported.
- Build: examples and `make target-smoke` link statically, `make` no longer needs `arm-none-eabi-g++`, and `make embedded-check` checks only Damp's own headers.

### Removed

- `CONFIG_BACKEND` and `CONFIG_COMPILER_PREFIX` in `tup.config`.
- `ins_propagate_covariance` and `ins_F_mul`: `ErrorStateKalmanFilter::predict(F)` on the sparse transition replaces them.
- `design/synthesis.hpp` (the `*_bundle` wrappers), `StateFeedback` as a public runtime, and `offset_free_mpc.hpp`, which `OFMPC` replaces.
- `toolbox/encoder.hpp` (now `damp/encoder/`), `toolbox/thermal.hpp`, `estimation/commissioning_frontends.hpp`, `estimation/experiment_safety.hpp`, `estimation/successive_compensator.hpp` and `filters/highpass.hpp`.

### Fixed

- GCC 11 and 14 no longer crash (internal compiler error) on a `constexpr` constructor that copies a `Matrix`.
- `UnscentedKalmanFilter::NSIG` is now `NSP`, since MinGW's `<signal.h>` defines `NSIG`.
- Results no longer depend on a cancellation rounding to exactly 0 under GCC 15 `-ffast-math` or fused multiply-adds: `design::eso`, the implicit integrators, the transfer-function stability checks and `MHE`.
- `lyap` and `dlyap` return an exactly symmetric X for a symmetric Q.
- `design::place_jordan` no longer fails under GCC 15.2's vectorizer, and GCC 15's warnings are gone.
- The PLLs treat a subnormal amplitude as no signal, so `integrator_leak` bleeds the offset back.
- `assoc_barrier` and `discretize` with a NaN `Ts` work on GCC 11, `design::lowpass<3>` / `<4>` keep unit DC gain in float, `math_backend.hpp` honours the profile when included first, and `dpwm_zero_sequence` is constexpr on Clang 19.
- Build: `make embedded-check` reports compile errors, `make tidy` / `iwyu` / `fix_includes` work with clang tools, CMake's `docs` target exists only at the top level, and the README's FetchContent snippet skips the submodules.

## [0.1.0] — 2026-08-09

First public release of Damp: header-only C++20 control design that ships in the
same tree as firmware (design-is-deploy: same types in SIL and on the MCU).

License: Boost Software License 1.0. Third-party host-only components are listed
in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

### Entry points

| Include | Role |
| ------- | ---- |
| `damp/control.hpp` | Embeddable core: matrix, systems, `design::`, core design-is-deploy controllers/estimators (incl. ESKF), filters, fixed-step integrators, toolbox |
| `damp/workbench.hpp` | Host: control plus Bode/margins, ODE solvers, closed-loop `simulate`, `matlab::` short names |

Drop `inc/` into an existing firmware tree, or use CMake (`find_package` / FetchContent).

### Library

- Matrix / math: fixed-size stack `Matrix`, views, decompositions, solve; pluggable math backend; geometry (quaternion / DCM)
- LTI systems: `StateSpace`, transfer functions, ZPK, discretization (ZOH / Tustin / Euler), interconnections
- Design (not PWM-rate): place, Riccati / DARE, PID rules, minreal / model reduction, stability, synthesis bundles → Result + `.as<U>()`
- Core design-is-deploy controllers: PID, PR, LQR / LQI / LQG / LQGI, lead-lag, ADRC, SMC / STSMC, Smith predictor, action governor
- Core design-is-deploy estimators: Kalman, EKF, UKF, ESKF + attitude fusion, Luenberger, DOB, RLS
- Filters: biquad family and common signal blocks; robust exact differentiator
- Simulation: fixed-step integrators on-target; host ODE solvers and closed-loop simulate via workbench
- Host analysis: Bode, Nyquist, margins, step/impulse/lsim, poles; MATLAB®-style aliases

Runtime controllers and estimators default to `float`; design synthesis defaults to `double`.

### Examples and validation

- Design-is-deploy folder layout under `examples/control/` and `examples/estimation/`
- Unit tests and embedded/freestanding contracts for the core surface

### Documentation

- [README.md](README.md)
- [REFERENCE.md](REFERENCE.md)
- [docs/known_limitations.md](docs/known_limitations.md)
- [examples/](examples/)

### Known limitations

See [docs/known_limitations.md](docs/known_limitations.md).

[0.3.1]: https://github.com/Wetmelon/damp/releases/tag/v0.3.1
[0.3.0]: https://github.com/Wetmelon/damp/releases/tag/v0.3.0
[0.2.2]: https://github.com/Wetmelon/damp/releases/tag/v0.2.2
[0.2.1]: https://github.com/Wetmelon/damp/releases/tag/v0.2.1
[0.2.0]: https://github.com/Wetmelon/damp/releases/tag/v0.2.0
[0.1.0]: https://github.com/Wetmelon/damp/releases/tag/v0.1.0
