# Errors

Damp refuses a wrong call while you compile it, and a design that cannot work with a status. This page lists both, with what to write in place of each wrong call.

Paste a compiler's message into the search box to find it here.

## A design that failed

A design returns a result with `.success` and `.status`, and a `constexpr` one that failed does not deploy: `Law<kRes, T>` stops the build and names the status. A design made at run time leaves its law with `valid()` false, and the law's tick returns 0. Each design's page says what gives each status there.

| DesignStatus | What it says |
| --- | --- |
| `ok` | The design passed its checks. They say nothing of its margins, unless a Require asked for them. |
| `not_stabilizable` | No input reaches an unstable mode of the plant (A and B), or the loop that came out is unstable. |
| `not_detectable` | No reading shows an unstable mode of the plant (A and C), or the disturbance that a disturbance model adds to it. |
| `not_converged` | The design's iteration ran to its limit, or a number passed the range of the scalar type, as an unstable mode sampled over a long period does. |
| `singular` | A matrix that the design divides by is singular: two inputs that do the same, an R + BᵀSB or an innovation covariance without an inverse, or a target with no one steady state. |
| `bad_weights` | A weight or a noise that cannot be one: not symmetric, not finite, a Q that is not positive semidefinite, or an R or an integrator's Q that is not positive definite. Or a mode on the stability boundary, such as an integrator, that Q does not weight. |
| `not_placeable` | The poles asked for cannot be placed on this plant, or rounding moves the loop's poles away from them. |
| `invalid_sample_time` | A Ts that is not finite and positive, one given for a plant that is discrete already, or a continuous plant without one where the design needs it. Empty braces in its place, fn(plant, {}, …), are a Ts of 0. |
| `invalid_parameter` | A number out of its range: a cutoff past half the sample rate, a gain, a time constant, a damping ratio, or a bandwidth that is not positive, or a limit whose lower end is above its upper one or that no command meets. |
| `bad_index_lists` | A list of indices (TrackedOutputs, InnerOutputs, OuterOutputs, DrivenReferences, FixedStates, FixedInputs, the .states or .outputs of a limit, an .outputs, an IntegralAction's .paired_inputs) holds an index past what it indexes or one twice; an IntegralAction's or a disturbance model's .outputs lists an output a TrackedOutputs beside it does not, both list the same one, or an IntegralAction lists every tracked output in another order; an MPC's TrackedOutputs lists every output in another order than the plant's; an IntegralAction pairs an integrator with an input it does not move. |
| `not_at_rest` | The plant is a linearization whose point is not an equilibrium of its model, ẋ = f(x_op, u_op) ≠ 0 (LinearizationResult::drift): a law or a filter about it would hold a point the plant leaves. design::trim finds a point at rest. |
| `output_offset` | The plant is a linearization about no point (no OperatingPoint, so at the origin) whose output there, h(0, 0), is not 0 (LinearizationResult::reads_zero): a law about no point reads y as it is and would take that offset for a deviation. OperatingPoint{} names the origin as the point, and its law subtracts it. |
| `non_finite_model` | An entry of the model is NaN or ±Inf: A, B, C, D, G, or H, a transfer function's coefficient, a ZPK's root or gain, a disturbance model's B_d or C_d, a measured disturbance's B_d, or a nonlinear model's f, h, or Jacobian at the point. |
| `margins_not_met` | The loop misses a margin its design::Require asks for: the gain, phase, or delay margin, the peak sensitivity Ms, or the disk margin, at the plant's inputs (the result's margins say which). Or the inner loop of a cascade is not as many times faster than the outer one as its design::Separation asks for (the result's separation says how many). |
| `not_schedulable` | The designs of a schedule (design::schedule) differ in more than their gains: their sample period, their limits, the outputs y_ref holds or their integrators read, or an MPC's bounded outputs and states or its integer inputs. ScheduleResult::failed_point names the first that differs from point 0. |
| `bad_filter` | A filter does not fit its place in the loop: it is not stable, or its gain at DC is not 1 ahead of a law (design::prefilter), where it would scale the setpoint, or not above 0 after one (design::series), where a constant command would not reach the plant, or it is a design::MeasurementFilter that blocks DC or leads, which no dead time stands for on an FOPDT. |

## A call that does not compile

The compiler prints several lines for a wrong call. The one to read has `static assertion failed` in it, and then the sentence below. Each entry has a call that is refused for it, and the same call put right. Damp's tests compile both, on these:

```cpp
inline constexpr double kTs = 0.01; // [s]

/** @brief A double integrator, continuous: one input, one output (the position). */
inline constexpr StateSpace kCart{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};

/** @brief The same, reading both states: one input, two outputs. */
inline constexpr StateSpace kCartBoth{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}, {0.0, 1.0}}};

/** @brief The double integrator's LQ cost. */
inline constexpr design::LQRCost kCost{.Q = diag(10.0, 1.0), .R = 0.1};
```

- A closed loop (design::close_loop) says which inner references are driven and on how many ticks

A closed loop (design::close_loop) says which inner references are driven and on how many ticks: give it the DrivenReferences and the InnerTicks, not design::cascade.

The ticks again, on a closed loop that has them (design::detail::cascade_options_apply).

Refused:

```cpp
constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto       kLoop = design::close_loop(kLag, design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs), design::InnerTicks{2});
constexpr auto       kOuter = design::pid(design::Parallel{.Kp = 0.5}, 2.0 * kTs);
constexpr auto kDrive = design::cascade(kOuter, kLoop, design::InnerTicks{2});
```

Put right:

```cpp
constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto       kLoop = design::close_loop(kLag, design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs), design::InnerTicks{2});
constexpr auto       kOuter = design::pid(design::Parallel{.Kp = 0.5}, 2.0 * kTs);
constexpr auto kDrive = design::cascade(kOuter, kLoop);
```

- A control allocation needs the range of every actuator

A control allocation needs the range of every actuator, one entry per column of its matrix at each end: control_allocation(B, ActuatorLimits{.lower = {...}, .upper = {...}}).

A control allocation without the actuators' limits.

Refused:

```cpp
constexpr Matrix                 kStage{{1.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 1.0}, {-0.2, 0.2, -0.2, 0.2}};
constexpr design::ActuatorLimits kMotors{.lower = {-20.0, -20.0, -20.0, -20.0}, .upper = {20.0, 20.0, 20.0, 20.0}};

constexpr auto kShare = design::control_allocation(kStage);
```

Put right:

```cpp
constexpr Matrix                 kStage{{1.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 1.0}, {-0.2, 0.2, -0.2, 0.2}};
constexpr design::ActuatorLimits kMotors{.lower = {-20.0, -20.0, -20.0, -20.0}, .upper = {20.0, 20.0, 20.0, 20.0}};

constexpr auto kShare = design::control_allocation(kStage, kMotors);
```

- A disturbance observer beside a law about an operating point reads y less the point's

A disturbance observer beside a law about an operating point reads y less the point's, which the law has to hold: a SISO law does, and an LQ law with a filter (KalmanNoise) on a plant with one output. An LQ law on a measured state holds x and u alone.

A disturbance observer beside a law about a point that holds no y of it (design::detail::sum_point_known).

Refused:

```cpp
constexpr StateSpace kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr auto       kDob = design::dob(kLag, kTs, design::DOBSpec{.bandwidth = 20.0});
constexpr auto       kAt = design::OperatingPoint{.x = {2.0}, .u = {2.0}, .y = {2.0}};
constexpr auto kLaw = design::state_feedback(kLag, kTs, design::LQRCost{.Q = Matrix{{1.0}}, .R = 1.0}, design::IntegralAction{.Q = 2.0}, kAt);
constexpr auto kLoop = design::augment(kLaw, kDob);
```

Put right:

```cpp
constexpr StateSpace kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr auto       kDob = design::dob(kLag, kTs, design::DOBSpec{.bandwidth = 20.0});
constexpr auto       kAt = design::OperatingPoint{.x = {2.0}, .u = {2.0}, .y = {2.0}};
constexpr auto kLaw = design::pid(kLag, kTs, design::LoopShape{.crossover = 3.0}, kAt);
constexpr auto kLoop = design::augment(kLaw, kDob);
```

- A filter's start has the size of its model

A filter's start has the size of its model: an InitialEstimate one entry per state, as reset(x0) takes it, and an InitialCovariance's .P0 is NX x NX, a row and a column per state.

A UKF's InitialCovariance of another size than its model.

Refused:

```cpp
constexpr auto   kModel = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0)}; };
constexpr ColVec kX0{0.1, 0.0};
static constinit UnscentedKalmanFilter ukf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}, design::InitialEstimate{kX0}, design::InitialCovariance{.P0 = 1.0}};
```

Put right:

```cpp
constexpr auto   kModel = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0)}; };
constexpr ColVec kX0{0.1, 0.0};
static constinit UnscentedKalmanFilter ukf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}, design::InitialEstimate{kX0}, design::InitialCovariance{.P0 = diag(1.0, 1.0)}};
```

- A frequency response is measured through the filter on the reading

A frequency response is measured through the filter on the reading, which it holds already: push the filtered reading to the estimator, and give no MeasurementFilter.

A MeasurementFilter on a measured frequency response, whose estimator read the filtered reading.

Refused:

```cpp
constexpr damp::array<FRFPoint<double>, 2> kTable{{{.frequency = 1.0, .magnitude = 1.0, .phase = -100.0, .valid = true}, {.frequency = 2.0, .magnitude = 0.4, .phase = -130.0, .valid = true}}};

constexpr auto kPid = design::pid(kTable, kTs, design::LoopShape{.crossover = 9.0, .phase_margin = 45.0},
                                  design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)});
```

Put right:

```cpp
constexpr damp::array<FRFPoint<double>, 2> kTable{{{.frequency = 1.0, .magnitude = 1.0, .phase = -100.0, .valid = true}, {.frequency = 2.0, .magnitude = 0.4, .phase = -130.0, .valid = true}}};

constexpr auto kPid = design::pid(kTable, kTs, design::LoopShape{.crossover = 9.0, .phase_margin = 45.0});
```

- A Kalman filter on [x; d] reads d's random walk from the disturbance model

A Kalman filter on [x; d] reads d's random walk from the disturbance model: InputDisturbance{.walk = q}, and so on OutputDisturbance, PlantDisturbance and CustomDisturbance. q is ND x ND, a density in (units of d)^2/s on a continuous plant (d drifts sqrt(q*tau) in tau seconds), a covariance per step on a discrete one.

A disturbance model without the walk its Kalman filter reads.

Refused:

```cpp
constexpr auto kLqg = design::state_feedback(kCart, kTs, kCost, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InputDisturbance{});
```

Put right:

```cpp
constexpr auto kLqg = design::state_feedback(kCart, kTs, kCost, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InputDisturbance{.walk = 1e-2});
```

- A law with IntegerInputs searches the integer plans with its own solver, and takes no other: MPC law{res}, or Law<kRes, T>.

Another QP solver named to an MPC with an IntegerInputs.

Refused:

```cpp
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::IntegerInputs{0});

inline MPC law{kMpc.as<float>(), ADMMSolver{}};
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::IntegerInputs{0});

inline MPC law{kMpc.as<float>()};
```

- A lead-lag design from its spec or its gains alone is not fitted to a plant

A lead-lag design from its spec or its gains alone is not fitted to a plant, so there is no loop for a MeasurementFilter to lag: give it the plant, design::lead(plant, kTs, LeadSpec{...}, MeasurementFilter{filter}), or measure its loop on one with it, design::loop_margins(plant, res, MeasurementFilter{filter}).

A MeasurementFilter on a lead from its spec alone, which has no plant whose loop holds it.

Refused:

```cpp
constexpr auto kLead = design::lead(design::LeadSpec{.phase_boost = 45.0, .crossover = 20.0}, kTs,
                                    design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)});
```

Put right:

```cpp
constexpr auto kLead = design::lead(design::LeadSpec{.phase_boost = 45.0, .crossover = 20.0}, kTs);
```

- A lead-lag design from its spec or its gains alone is not fitted to a plant

A lead-lag design from its spec or its gains alone is not fitted to a plant, so there is no loop for a Require to check: give it the plant, design::lead(plant, kTs, LeadSpec{...}, Require{...}), or measure its loop on one with design::loop_margins(plant, res).

A Require on a lead from its spec alone, which has no plant to check its loop on.

Refused:

```cpp
constexpr auto kLead = design::lead(design::LeadSpec{.phase_boost = 45.0, .crossover = 20.0}, kTs,
                                    design::Require{.phase_margin = 45});
```

Put right:

```cpp
constexpr auto kLead = design::lead(design::LeadSpec{.phase_boost = 45.0, .crossover = 20.0}, kTs);
```

- A limit given to set_limits has one entry for each that the law bounds

A limit given to set_limits has one entry for each that the law bounds, at each end given: .upper = {a, b} for two, a bare number for one alone. An LQ law's StateLimits lists one state.

set_limits of an estimator of two parameters with a limit on one.

Refused:

```cpp
bool narrow(RLS<2, float>& rls) {
    return rls.set_limits(design::ParameterLimits{.lower = 0.0f});
}
```

Put right:

```cpp
bool narrow(RLS<2, float>& rls) {
    return rls.set_limits(design::ParameterLimits{.lower = {0.0f, 0.0f}});
}
```

- A limit given to set_limits has one entry for each that the law bounds

A limit given to set_limits has one entry for each that the law bounds, at each end given: .upper = {a, b} for two, a bare number for one alone. An LQ law's StateLimits lists one state.

set_limits of an LQ law with a StateLimits on two states: it clamps the reference of one.

Refused:

```cpp
using Balance = LQR<LQShape{.nx = 3, .nu = 1}, float>;

bool lean_less(Balance& law) {
    return law.set_limits(design::StateLimits{.states = {2, 1}, .lower = {-0.2, -1.0}, .upper = {0.2, 1.0}});
}
```

Put right:

```cpp
using Balance = LQR<LQShape{.nx = 3, .nu = 1}, float>;

bool lean_less(Balance& law) {
    return law.set_limits(design::StateLimits{.states = {2}, .outer = {0, 1}, .lower = -0.2f, .upper = 0.2f});
}
```

- A limit's end has one entry for each input, state, or parameter that it bounds: .lower = {...} with as many as the option's size.

A limit on two inputs with one entry, which would bound the second at 0.

Refused:

```cpp
constexpr design::ActuatorLimits<2> kLimits{.upper = {5.0}};
```

Put right:

```cpp
constexpr design::ActuatorLimits<2> kLimits{.upper = {5.0, 5.0}};
```

- A measured frequency response has the loop's delay in its phase already: no InputDelay.

An InputDelay on a measured frequency response, which holds the loop's delay.

Refused:

```cpp
constexpr damp::array<FRFPoint<double>, 2> kTable{{{.frequency = 1.0, .magnitude = 1.0, .phase = -100.0, .valid = true}, {.frequency = 2.0, .magnitude = 0.4, .phase = -130.0, .valid = true}}};

constexpr auto kPid = design::pid(kTable, kTs, design::LoopShape{.crossover = 9.0, .phase_margin = 45.0},
                                  design::InputDelay<1>{0.01});
```

Put right:

```cpp
constexpr damp::array<FRFPoint<double>, 2> kTable{{{.frequency = 1.0, .magnitude = 1.0, .phase = -100.0, .valid = true}, {.frequency = 2.0, .magnitude = 0.4, .phase = -130.0, .valid = true}}};

constexpr auto kPid = design::pid(kTable, kTs, design::LoopShape{.crossover = 9.0, .phase_margin = 45.0});
```

- A MeasurementFilter is a linear filter of one reading

A MeasurementFilter is a linear filter of one reading, one input and one output: a filter's design, MeasurementFilter{design::lowpass<1>({.cutoff = fc}, kTs)}, or its model, a StateSpace or a TransferFunction.

A MeasurementFilter on a quadrature generator, whose model has two outputs.

Refused:

```cpp
constexpr design::MeasurementFilter kFilter{design::sogi({.frequency = 5.0}, kTs).sys};
```

Put right:

```cpp
constexpr design::MeasurementFilter kFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)};
```

- A MeasurementFilter is on one reading, which the law reads

A MeasurementFilter is on one reading, which the law reads: loop_margins takes it with a law on the output of a plant with one, not a law on the state.

loop_margins with a MeasurementFilter and a law that reads the state.

Refused:

```cpp
constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);
constexpr auto kMargins = design::loop_margins(kCart, kLqr, design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)});
```

Put right:

```cpp
constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);
constexpr auto kMargins = design::loop_margins(kCart, kLqr);
```

- A number is not an option: a QP's iteration budget is QPIterations{n}, and an MPC's terminal set's room InvariantSet<N>{...}.

A bool where a count goes, in the trailing pack: a number is not an option.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{}, true);
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{}, design::QPIterations{20});
```

- A parameter estimator's InitialEstimate is the plant's state

A parameter estimator's InitialEstimate is the plant's state, one entry per state, then optionally one per disturbance, as the parameters start from the nominal ones, and its InitialCovariance's .P0 is on [x; d; theta], a row and a column per state, then per disturbance where it has a model of one, and then per parameter.

A start that gives the parameters too, which start from the nominal ones.

Refused:

```cpp
constexpr auto                lag = [](const auto& p) { return StateSpace{.A = {{-p[0]}}, .B = {{p[0]}}, .C = {{1.0}}}; };
constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 1e-4};
constexpr auto kFit = design::parameter_estimator(lag, ColVec{1.0}, kTs, kNoise, design::InitialEstimate{0.5, 1.0});
```

Put right:

```cpp
constexpr auto                lag = [](const auto& p) { return StateSpace{.A = {{-p[0]}}, .B = {{p[0]}}, .C = {{1.0}}}; };
constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 1e-4};
constexpr auto kFit = design::parameter_estimator(lag, ColVec{1.0}, kTs, kNoise, design::InitialEstimate{0.5});
```

- A parameter estimator's model function takes the parameters

A parameter estimator's model function takes the parameters, a ColVec<NP, T>, and returns a StateSpace in the same scalar T. A Law in float calls it with floats: take a const auto&, and return a StateSpace<NX, NU, NY, T>, T being the parameters' value_type.

A model in double, which a Law in float would run in double on each tick.

Refused:

```cpp
constexpr auto lag = [](const auto& p) { return StateSpace<1, 1, 1, double>{.A = {{-double{p[0]}}}, .B = {{2.0}}, .C = {{1.0}}}; };
static constexpr auto             kFit = design::parameter_estimator(lag, ColVec{1.0}, kTs, design::KalmanNoise{.Q = 1e-3, .R = 1e-4});
static constinit Law<kFit, float> fit;
```

Put right:

```cpp
constexpr auto lag = [](const auto& p) {
    using T = damp::remove_cvref_t<decltype(p)>::value_type;
    return StateSpace<1, 1, 1, T>{.A = {{-p[0]}}, .B = {{T{2}}}, .C = {{T{1}}}};
};
static constexpr auto             kFit = design::parameter_estimator(lag, ColVec{1.0}, kTs, design::KalmanNoise{.Q = 1e-3, .R = 1e-4});
static constinit Law<kFit, float> fit;
```

- A PR law from its spec is not tuned on a plant

A PR law from its spec is not tuned on a plant, so there is no loop for a Require to check: measure its loop on the plant with design::loop_margins(plant, res), and refuse it there.

A Require on a PR law, which has no plant to check its loop on.

Refused:

```cpp
constexpr auto kPr = design::pr(design::PRSpec{.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 5.0}, kTs,
                                design::Require{.phase_margin = 45});
```

Put right:

```cpp
constexpr auto kPr = design::pr(design::PRSpec{.Kp = 1.0, .Ki = 100.0, .frequency = 50.0, .bandwidth = 5.0}, kTs);
```

- a regulator takes no y_ref

A y_ref on a regulator, refused by the comment on the deleted tick's line, which the compiler quotes.

Refused:

```cpp
constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);
float tick(Law<kLqr, float>& law, float y_ref, const ColVec<2, float>& x) {
    return law.step(y_ref, x);
}
```

Put right:

```cpp
constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost, design::TrackedOutputs{});
float tick(Law<kLqr, float>& law, float y_ref, const ColVec<2, float>& x) {
    return law.step(y_ref, x);
}
```

- A relay test's ultimate point is measured through the filter on the reading

A relay test's ultimate point is measured through the filter on the reading, which it holds already: run the test with the filter in the loop, and give no MeasurementFilter.

A MeasurementFilter on a relay test's ultimate point, measured with the filter in the loop.

Refused:

```cpp
constexpr auto kPid = design::pid(design::Ultimate{.Ku = 4.0, .Tu = 2.0}, kTs, design::LoopShape{.phase_margin = 45.0}, design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)});
```

Put right:

```cpp
constexpr auto kPid = design::pid(design::Ultimate{.Ku = 4.0, .Tu = 2.0}, kTs, design::LoopShape{.phase_margin = 45.0});
```

- A single-loop law's point is the loop's input and output

A single-loop law's point is the loop's input and output: give .y, one entry, as linearize's point holds it, and .u one, or none for 0.

A single-loop law moved to a point with no y.

Refused:

```cpp
static constexpr auto kRes = design::lead({.phase_boost = 45.0, .crossover = 20.0}, kTs, design::OperatingPoint{.x = {}, .u = {0.4}, .y = {48.0}});

bool moved(Law<kRes, float>::Tunable& law) {
    return law.set_operating_point(design::OperatingPoint{.x = {}, .u = {0.5}});
}
```

Put right:

```cpp
static constexpr auto kRes = design::lead({.phase_boost = 45.0, .crossover = 20.0}, kTs, design::OperatingPoint{.x = {}, .u = {0.4}, .y = {48.0}});

bool moved(Law<kRes, float>::Tunable& law) {
    return law.set_operating_point(design::OperatingPoint{.x = {}, .u = {0.5}, .y = {60.0}});
}
```

- A SmithPredictor runs its primary law in the scalar of its model

A SmithPredictor runs its primary law in the scalar of its model: give it both in the same one, SmithPredictor smith{Law<kPrimary, float>{}, res.as<float>()}.

A Smith predictor on a primary in float and a design in double.

Refused:

```cpp
constexpr auto kRes = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 0.5}, kTs, design::InputDelay<20>{0.2});
constexpr auto kPrimary = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
static constinit SmithPredictor smith{Law<kPrimary, float>{}, kRes};
```

Put right:

```cpp
constexpr auto kRes = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 0.5}, kTs, design::InputDelay<20>{0.2});
constexpr auto kPrimary = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
static constinit SmithPredictor smith{Law<kPrimary, float>{}, kRes.as<float>()};
```

- A SwitchedController runs its three laws in one scalar

A SwitchedController runs its three laws in one scalar: give it all three in the same one, such as Law<kNormal, float>, Law<kTest, float>, and Law<kBackup, float>.

A SwitchedController of laws in double and in float.

Refused:

```cpp
constexpr auto kNormal = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, kTs);
constexpr auto kBackup = design::pid(design::Parallel{.Kp = 1.0, .Ki = 0.5}, kTs);
static constinit SwitchedController law{Law<kNormal, double>{}, Law<kNormal, double>{}, Law<kBackup, float>{}};
```

Put right:

```cpp
constexpr auto kNormal = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, kTs);
constexpr auto kBackup = design::pid(design::Parallel{.Kp = 1.0, .Ki = 0.5}, kTs);
static constinit SwitchedController law{Law<kNormal, float>{}, Law<kNormal, float>{}, Law<kBackup, float>{}};
```

- ActuatorLimits bounds a law's command: an option of design::state_feedback

ActuatorLimits bounds a law's command: an option of design::state_feedback, mpc, nmpc, pid, smith_predictor, pr, lead_lag, smc, stsmc, adrc, esc, relay_test, series, augment, feedforward, actuator_map, and control_allocation, not of this design; a repetitive controller runs under design::augment's, and a PLL's frequency is bounded by FrequencyLimits (option_of_kinds<the option given, kind::...> names the kinds it takes).

An option of a library kind a design does not take, named with the designs that take it.

Refused:

```cpp
constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
```

Put right:

```cpp
constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4});
```

- ActuatorLimits, ActuatorRateLimits, and IntegralLimits bound each input of the plant

ActuatorLimits, ActuatorRateLimits, and IntegralLimits bound each input of the plant: one entry per input in each end given, .upper = {a, b} for two, a bare number for one input alone.

A bare number as an ActuatorLimits' end on a plant of two inputs.

Refused:

```cpp
constexpr StateSpace      kTwoInputs{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0, 1.0}, {1.0, 0.0}}, .C = {{1.0, 0.0}}};
constexpr design::LQRCost kTwoCost{.Q = diag(10.0, 1.0), .R = diag(0.1, 0.1)};

constexpr auto kLaw = design::state_feedback(kTwoInputs, kTs, kTwoCost, design::ActuatorLimits{.upper = 24.0});
```

Put right:

```cpp
constexpr StateSpace      kTwoInputs{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0, 1.0}, {1.0, 0.0}}, .C = {{1.0, 0.0}}};
constexpr design::LQRCost kTwoCost{.Q = diag(10.0, 1.0), .R = diag(0.1, 0.1)};

constexpr auto kLaw = design::state_feedback(kTwoInputs, kTs, kTwoCost, design::ActuatorLimits{.upper = {24.0, 12.0}});
```

- ActuatorLimits, ActuatorRateLimits, and IntegralLimits bound each input of the plant

ActuatorLimits, ActuatorRateLimits, and IntegralLimits bound each input of the plant: one entry per input in each end given, .upper = {a, b} for two, a bare number for one input alone.

A clamp for one command on a series with two (design::detail::command_limits_of).

Refused:

```cpp
constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kLoop = design::series(kLaw, design::per_channel(kSmooth, kSmooth), design::ActuatorLimits{.lower = -1.0, .upper = 1.0});
```

Put right:

```cpp
constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kLoop = design::series(kLaw, design::per_channel(kSmooth, kSmooth), design::ActuatorLimits{.lower = {-1.0, -2.0}, .upper = {1.0, 2.0}});
```

- AllocationCost's .Qy weighs each axis, a row of the allocation's matrix

AllocationCost's .Qy weighs each axis, a row of the allocation's matrix, and .Ru each actuator, a column: .Qy = diag(...) with one entry per axis, .Ru = diag(...) with one per actuator.

An AllocationCost with a weight for each actuator where one for each axis goes.

Refused:

```cpp
constexpr Matrix                 kStage{{1.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 1.0}, {-0.2, 0.2, -0.2, 0.2}};
constexpr design::ActuatorLimits kMotors{.lower = {-20.0, -20.0, -20.0, -20.0}, .upper = {20.0, 20.0, 20.0, 20.0}};

constexpr auto kShare = design::control_allocation(kStage, kMotors, design::AllocationCost{.Qy = diag(1.0, 1.0, 1.0, 20.0)});
```

Put right:

```cpp
constexpr Matrix                 kStage{{1.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 1.0}, {-0.2, 0.2, -0.2, 0.2}};
constexpr design::ActuatorLimits kMotors{.lower = {-20.0, -20.0, -20.0, -20.0}, .upper = {20.0, 20.0, 20.0, 20.0}};

constexpr auto kShare = design::control_allocation(kStage, kMotors, design::AllocationCost{.Qy = diag(1.0, 1.0, 20.0)});
```

- An ADRC designed without a plant has no loop for a Require to check

An ADRC designed without a plant has no loop for a Require to check: give it the plant, adrc(plant, Ts, ADRCSpec{...}, Require{...}), or measure its loop on one with design::loop_margins(plant, res).

A Require on an ADRC from its gains alone, which has no plant to check its loop on.

Refused:

```cpp
constexpr auto kAdrc = design::adrc<2>(design::ADRCSpec{.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, kTs,
                                       design::Require{.phase_margin = 45});
```

Put right:

```cpp
constexpr auto kAdrc = design::adrc<2>(design::ADRCSpec{.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 1.0}, kTs);
```

- An explicit MPC's regions are solved for a d held over the horizon: its law takes no MeasuredPreview. Run the online MPC for one.

A preview of d on an explicit MPC.

Refused:

```cpp
constexpr design::MeasuredDisturbance kLoad{.Bd = Matrix{{0.0}, {0.5}}};

inline double tick(const damp::array<ColVec<1, double>, 8>& d_ahead, const ColVec<2, double>& x) {
    static MPC law{design::explicit_mpc<4, 8>(
        design::mpc<8, 1>(kCart, kTs, design::MPCCost{}, kLoad, design::DisturbancePreview{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}),
        design::ExplicitRange{
            .state = Bounds{.lower = ColVec{-1.0, -1.0}, .upper = ColVec{1.0, 1.0}},
            .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
            .disturbance = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
        })};
    return law.step(d_ahead, x);
}
```

Put right:

```cpp
constexpr design::MeasuredDisturbance kLoad{.Bd = Matrix{{0.0}, {0.5}}};

inline double tick(const damp::array<ColVec<1, double>, 8>& d_ahead, const ColVec<2, double>& x) {
    static MPC law{design::explicit_mpc<4, 8>(
        design::mpc<8, 1>(kCart, kTs, design::MPCCost{}, kLoad, design::DisturbancePreview{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}),
        design::ExplicitRange{
            .state = Bounds{.lower = ColVec{-1.0, -1.0}, .upper = ColVec{1.0, 1.0}},
            .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
            .disturbance = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}},
        })};
    return law.step(d_ahead[0], x);
}
```

- An explicit MPC's regions hold the QP's continuous minimizer: a design with IntegerInputs runs online, MPC law{res}.

An explicit MPC of a design with an IntegerInputs.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 1>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}}, design::IntegerInputs{0});

inline auto solve() {
    return design::explicit_mpc<8, 8>(kMpc, design::ExplicitRange{.state = Bounds{.lower = ColVec{-1.0, -1.0}, .upper = ColVec{1.0, 1.0}}, .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}});
}
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 1>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}});

inline auto solve() {
    return design::explicit_mpc<8, 8>(kMpc, design::ExplicitRange{.state = Bounds{.lower = ColVec{-1.0, -1.0}, .upper = ColVec{1.0, 1.0}}, .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}});
}
```

- An IntegralAction and a disturbance model each remove the offset of their own tracked outputs

An IntegralAction and a disturbance model each remove the offset of their own tracked outputs, and one that lists none takes them all: list each one's, IntegralAction{.Q = ..., .outputs = {i, ...}} and InputDisturbance{{j, ...}}, no output in both.

An IntegralAction and a disturbance model that both take every tracked output.

Refused:

```cpp
inline constexpr StateSpace kTwo{.A = {{-1.0, 0.0}, {0.0, -2.0}}, .B = {{1.0, 0.0}, {0.0, 1.0}}, .C = {{1.0, 0.0}, {0.0, 1.0}}};

constexpr auto kLaw = design::state_feedback(kTwo, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(0.1, 0.1)}, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = diag(1e-4, 1e-4)},
                                             design::TrackedOutputs{}, design::IntegralAction{.Q = diag(1.0, 1.0)}, design::InputDisturbance{.walk = diag(1e-2, 1e-2)});
```

Put right:

```cpp
inline constexpr StateSpace kTwo{.A = {{-1.0, 0.0}, {0.0, -2.0}}, .B = {{1.0, 0.0}, {0.0, 1.0}}, .C = {{1.0, 0.0}, {0.0, 1.0}}};

constexpr auto kLaw = design::state_feedback(kTwo, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(0.1, 0.1)}, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = diag(1e-4, 1e-4)},
                                             design::TrackedOutputs{}, design::IntegralAction{.Q = 1.0, .outputs = {0}}, design::InputDisturbance{.outputs = {1}, .walk = diag(1e-2, 1e-2)});
```

- An InvariantSet keeps the QP feasible under a terminal move that is not an integer

An InvariantSet keeps the QP feasible under a terminal move that is not an integer: leave it out beside an IntegerInputs, for the DARE terminal cost alone.

An InvariantSet beside an IntegerInputs.

Refused:

```cpp
constexpr auto kMpc = design::mpc<8, 8>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::IntegerInputs{0}, design::InvariantSet<128>{});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::IntegerInputs{0});
```

- An InvariantSet needs a free move at every step for the shifted plan

An InvariantSet needs a free move at every step for the shifted plan: mpc<NP, NP>, or leave it out for the DARE terminal cost alone.

An InvariantSet with NC < NP.

Refused:

```cpp
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::InvariantSet<128>{});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<8, 8>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::InvariantSet<128>{});
```

- An InvariantSet's rows do not cover a CoupledLimits: leave the InvariantSet out for the DARE terminal cost alone.

An InvariantSet beside a CoupledLimits.

Refused:

```cpp
constexpr auto kMpc = design::mpc<8, 8>(kCart, kTs, design::MPCCost{}, design::CoupledLimits{.Eu = 1.0, .Ey = 0.5, .lower = {-1.0}, .upper = {1.0}}, design::InvariantSet<128>{});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<8, 8>(kCart, kTs, design::MPCCost{}, design::CoupledLimits{.Eu = 1.0, .Ey = 0.5, .lower = {-1.0}, .upper = {1.0}});
```

- An InvariantSet's rows do not cover a StateLimits

An InvariantSet's rows do not cover a StateLimits: bound an output that reads the state with OutputLimits{...}, or leave it out for the DARE terminal cost alone.

An InvariantSet beside a StateLimits.

Refused:

```cpp
constexpr auto kMpc = design::mpc<8, 8>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::InvariantSet<128>{},
                                        design::StateLimits{.states = {1}, .lower = {-2.0}, .upper = {2.0}});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<8, 8>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::InvariantSet<128>{});
```

- An MHE's InitialCovariance has one row per state of its model

An MHE's InitialCovariance has one row per state of its model, as reset(x0, P0) takes it: the plant's states, then the input delay states, the late readings', and d, as state() reports them.

An MHE's InitialCovariance of another size than its model, whose delay state counts.

Refused:

```cpp
constexpr design::KalmanNoise kNoise{.Q = diag(0.1, 0.1), .R = 1e-4};
constexpr design::InitialCovariance kStart{.P0 = diag(1.0, 1.0)};
constexpr auto kWindow = design::mhe<2>(kCart, kTs, kNoise, design::InputDelay{0.5 * kTs}, design::RecursiveArrival{}, kStart);
```

Put right:

```cpp
constexpr design::KalmanNoise kNoise{.Q = diag(0.1, 0.1), .R = 1e-4};
constexpr design::InitialCovariance kStart{.P0 = diag(1.0, 1.0, 0.0)};
constexpr auto kWindow = design::mhe<2>(kCart, kTs, kNoise, design::InputDelay{0.5 * kTs}, design::RecursiveArrival{}, kStart);
```

- An option given twice: each kind of option is given at most once.

A kind of option given twice that has no message of its own.

Refused:

```cpp
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost, design::InputDelay<1>{0.01}, design::InputDelay<1>{0.01});
```

Put right:

```cpp
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost, design::InputDelay<1>{0.01});
```

- An option of a type this design does not take

An option of a type this design does not take: the options are recognized by type, and option_of_kinds<the option given, kind::...> names the kinds it takes.

An option a design does not take, of a kind of its own.

Refused:

```cpp
/** @brief An option of a kind no design takes. */
struct Unknown {
    using option_kind = struct UnknownKind;
};

constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost, Unknown{});
```

Put right:

```cpp
/** @brief An option of a kind no design takes. */
struct Unknown {
    using option_kind = struct UnknownKind;
};

constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost);
```

- An option without one that it needs: needs<the option's kind

An option without one that it needs: needs<the option's kind, kind::...> names what to give beside it, one option of each, or of a one_of<...> any one.

A need with no message of its own, on a list that no design has.

Refused:

```cpp
using Options = design::detail::option_set<
    design::kind::ActuatorLimits, design::detail::needs<design::kind::ActuatorRateLimits, design::kind::ActuatorLimits>>;

/** @brief A design that bounds a move only inside a range. */
template<typename... Opts>
constexpr bool bounded(const Opts&... /*opts*/) {
    Options::check<Opts...>();
    return true;
}

static_assert(bounded(
    design::ActuatorRateLimits{.lower = -1.0, .upper = 1.0}));
```

Put right:

```cpp
using Options = design::detail::option_set<
    design::kind::ActuatorLimits, design::detail::needs<design::kind::ActuatorRateLimits, design::kind::ActuatorLimits>>;

/** @brief A design that bounds a move only inside a range. */
template<typename... Opts>
constexpr bool bounded(const Opts&... /*opts*/) {
    Options::check<Opts...>();
    return true;
}

static_assert(bounded(
    design::ActuatorRateLimits{.lower = -1.0, .upper = 1.0},
    design::ActuatorLimits{.lower = -5.0, .upper = 5.0}));
```

- BrysonWeights weighs the states or the outputs: give .x_max or .y_max, not both.

A BrysonWeights on the inputs alone, neither .x_max nor .y_max given.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::BrysonWeights{.u_max = {5.0}});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::BrysonWeights{.y_max = {0.1}, .u_max = {5.0}});
```

- BrysonWeights::du_max weighs the moves of the command

BrysonWeights::du_max weighs the moves of the command, which design::mpc's cost does and an LQ gain's does not: leave it out here. An ActuatorRateLimits bounds how fast the command moves.

A tolerance on the moves on an LQ gain, whose cost has none.

Refused:

```cpp
constexpr auto kGain = design::state_feedback(kCart, kTs, design::BrysonWeights{.y_max = {0.1}, .u_max = {5.0}, .du_max = {50.0}});
```

Put right:

```cpp
constexpr auto kGain = design::state_feedback(kCart, kTs, design::BrysonWeights{.y_max = {0.1}, .u_max = {5.0}});
```

- BrysonWeights::x_max weighs the states, which design::state_feedback's cost does and design::mpc's does not

BrysonWeights::x_max weighs the states, which design::state_feedback's cost does and design::mpc's does not: give .y_max, a tolerance on each output of the plant, with an output that reads the state to weigh it.

A tolerance on the states on an MPC, whose cost is on the outputs.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::BrysonWeights{.x_max = {0.1, 0.5}, .u_max = {5.0}});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::BrysonWeights{.y_max = {0.1}, .u_max = {5.0}});
```

- BrysonWeights::y_max lists one tolerance per output of the plant (the comparison: the entries given == the plant's outputs).

A BrysonWeights not sized to the plant.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::BrysonWeights{.y_max = {0.1, 0.5}, .du_max = {5.0}});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::BrysonWeights{.y_max = {0.1}, .du_max = {5.0}});
```

- close_loop(plant, inner, opts...) takes a linear law's design as its inner

close_loop(plant, inner, opts...) takes a linear law's design as its inner: the result of design::pid, pr, lead_lag, adrc, smith_predictor, state_feedback or mpc, or of design::augment or feedforward on one, which has a to_state_space(). A sum with a repetitive controller has none: it would have a state for each sample of the controller's period.

A repetitive controller beside the inner law, whose model would have as many states as its period has samples.

Refused:

```cpp
constexpr StateSpace kLag{.A = {{-10.0}}, .B = {{10.0}}, .C = {{1.0}}};
constexpr auto       kPi = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
constexpr auto kInner = design::augment(kPi, design::repetitive({.frequency = 5.0}, kTs));
constexpr auto kLoop = design::close_loop(kLag, kInner);
```

Put right:

```cpp
constexpr StateSpace kLag{.A = {{-10.0}}, .B = {{10.0}}, .C = {{1.0}}};
constexpr auto       kPi = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
constexpr auto kInner = design::augment(kPi, design::dob(kLag, kTs, design::DOBSpec{.bandwidth = 20.0}));
constexpr auto kLoop = design::close_loop(kLag, kInner);
```

- CoupledLimits limits a combination of the inputs (.Eu), the moves (.Edu), and the outputs (.Ey): give at least one, as a Matrix.

A CoupledLimits with ends and no matrix.

Refused:

```cpp
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::CoupledLimits{.upper = {5.0}});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::CoupledLimits{.Eu = 1.0, .Ey = 0.5, .upper = {5.0}});
```

- CoupledLimits limits one combination per row

CoupledLimits limits one combination per row: .Eu and .Edu have a column for each input of the plant, .Ey one for each output, and .lower and .upper an entry for each row, CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {5.0}} for one limit on two inputs.

A CoupledLimits whose .Eu has a column for one input of a plant with two.

Refused:

```cpp
constexpr StateSpace kPair{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};

constexpr auto kMpc = design::mpc<8, 3>(kPair, kTs, design::MPCCost{}, design::CoupledLimits{.Eu = Matrix{{1.0}}, .upper = {5.0}});
```

Put right:

```cpp
constexpr StateSpace kPair{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};

constexpr auto kMpc = design::mpc<8, 3>(kPair, kTs, design::MPCCost{}, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {5.0}});
```

- design::actuator_map(law, opts...) inverts what its options describe

design::actuator_map(law, opts...) inverts what its options describe: give it an ActuatorCurve{.command = {...}, .output = {...}}, a DeadZone{.lower = ..., .upper = ...}, or both, and on a law with several commands design::per_channel of either, one for each.

An actuator's map without the actuator's curve or its dead zone (design::detail::actuator_mapped).

Refused:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kCoil = design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}};
constexpr auto kLoop = design::actuator_map(kPid, kCoil);
```

Put right:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kCoil = design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}};
constexpr auto kLoop = design::actuator_map(kPid, design::DeadZone{.lower = -0.2, .upper = 0.2}, kCoil);
```

- design::adaptive(plant, design_at) takes a design function that holds nothing

design::adaptive(plant, design_at) takes a design function that holds nothing, a lambda without a capture: what it needs is a constexpr it names. Wrap a function by its name, [](const auto& plant) { return my_design(plant); }.

A design function with a capture, whose value the law's type would not hold.

Refused:

```cpp
constexpr double kGain = 2.0;
constexpr auto kLoop = design::adaptive(kCart, [q = kGain](const auto& plant) { return design::state_feedback(plant, kTs, design::LQRCost{.Q = diag(q, 1.0), .R = 0.1}); });
```

Put right:

```cpp
constexpr double kGain = 2.0;
constexpr auto kLoop = design::adaptive(kCart, [](const auto& plant) { return design::state_feedback(plant, kTs, design::LQRCost{.Q = diag(kGain, 1.0), .R = 0.1}); });
```

- design::adaptive(plant, design_at) takes a function that returns a design whose law takes another one while it runs

design::adaptive(plant, design_at) takes a function that returns a design whose law takes another one while it runs, with set_gains(res): design::mpc, state_feedback, pid, adrc, kalman, observer, mhe, or another with a set_gains. An explicit MPC and a Smith predictor have none.

A Smith predictor, whose law has no set_gains(res).

Refused:

```cpp
constexpr design::FOPDT kLag{.K = 1.0, .tau = 2.0};
constexpr auto kLoop = design::adaptive(kLag, [](const auto& lag) { return design::smith_predictor(lag, kTs, design::InputDelay<8>{0.05}); });
```

Put right:

```cpp
constexpr design::FOPDT kLag{.K = 1.0, .tau = 2.0};
constexpr auto kLoop = design::adaptive(kLag, [](const auto& lag) { return design::pid(lag, kTs, design::SIMC{.tau_c = 0.5}); });
```

- design::augment(law, terms..., opts...) adds terms that run beside the law

design::augment(law, terms..., opts...) adds terms that run beside the law: one disturbance observer (design::dob), and any number that run on the error, a repetitive controller, a PR, or a lead-lag about no operating point.

A second law with an integral as a term beside a law (design::detail::augment_takes_terms).

Refused:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kTerm = design::pid(design::Parallel{.Kp = 0.0, .Ki = 2.0}, kTs);
constexpr auto kLoop = design::augment(kPid, kTerm);
```

Put right:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kTerm = design::pr(design::PRSpec{.Kp = 0.0, .Ki = 2.0, .frequency = 5.0}, kTs);
constexpr auto kLoop = design::augment(kPid, kTerm);
```

- design::augment(law, terms..., opts...) takes a law with one command and one reference first

design::augment(law, terms..., opts...) takes a law with one command and one reference first: a SISO law's design, or an LQ law's of a plant with one input and one tracked output. An MPC plans its inputs without the terms' share, and a cascade takes the terms on its outer or its inner law.

Terms beside an MPC, which plans its inputs without them (design::detail::sum_takes_law).

Refused:

```cpp
constexpr auto kTerm = design::pr(design::PRSpec{.Kp = 0.0, .Ki = 2.0, .frequency = 5.0}, kTs);
constexpr auto kLaw = design::mpc<10, 2>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = 0.1}, design::TrackedOutputs{});
constexpr auto kLoop = design::augment(kLaw, kTerm);
```

Put right:

```cpp
constexpr auto kTerm = design::pr(design::PRSpec{.Kp = 0.0, .Ki = 2.0, .frequency = 5.0}, kTs);
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost, design::TrackedOutputs{});
constexpr auto kLoop = design::augment(kLaw, kTerm);
```

- design::cartesian_move and design::topp keep each joint within its limits

design::cartesian_move and design::topp keep each joint within its limits: give JointLimits{.velocity = {...}, .acceleration = {...}}, an entry per joint.

A path with no limit on its joints.

Refused:

```cpp
using namespace damp::design;

constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr JointLimits                    kJoints{.velocity = 1.0, .acceleration = 4.0};

constexpr auto kIk = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{.values = {p[0]}, .status = kinematics::SolutionStatus::ok}; };

constexpr auto kMove = topp<8>(kPath, kIk, kPath.length());
```

Put right:

```cpp
using namespace damp::design;

constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr JointLimits                    kJoints{.velocity = 1.0, .acceleration = 4.0};

constexpr auto kIk = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{.values = {p[0]}, .status = kinematics::SolutionStatus::ok}; };

constexpr auto kMove = topp<8>(kPath, kIk, kPath.length(), kJoints);
```

- design::cartesian_move limits the tool along its path

design::cartesian_move limits the tool along its path: give a VelocityLimit, an AccelerationLimit, and a JerkLimit, each a number. design::topp takes the JointLimits alone, for the least time.

A tool with no jerk limit along its path.

Refused:

```cpp
using namespace damp::design;

constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr JointLimits                    kJoints{.velocity = 1.0, .acceleration = 4.0};

constexpr auto kIk = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{.values = {p[0]}, .status = kinematics::SolutionStatus::ok}; };

constexpr auto kMove = cartesian_move<8>(kPath, kIk, kPath.length(), VelocityLimit{0.5}, AccelerationLimit{2.0}, kJoints);
```

Put right:

```cpp
using namespace damp::design;

constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr JointLimits                    kJoints{.velocity = 1.0, .acceleration = 4.0};

constexpr auto kIk = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{.values = {p[0]}, .status = kinematics::SolutionStatus::ok}; };

constexpr auto kMove = cartesian_move<8>(kPath, kIk, kPath.length(), VelocityLimit{0.5}, AccelerationLimit{2.0}, JerkLimit{40.0}, kJoints);
```

- design::cartesian_move: the tool's limits are along its path

design::cartesian_move: the tool's limits are along its path, so each is a number. The joints' go in JointLimits, an entry per joint.

A velocity limit per axis on a tool's path, where the joints' go in JointLimits.

Refused:

```cpp
using namespace damp::design;

constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr JointLimits                    kJoints{.velocity = 1.0, .acceleration = 4.0};

constexpr auto kIk = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{.values = {p[0]}, .status = kinematics::SolutionStatus::ok}; };

constexpr auto kMove = cartesian_move<8>(kPath, kIk, kPath.length(), VelocityLimit{ColVec{0.5, 0.5}}, AccelerationLimit{2.0}, JerkLimit{40.0}, kJoints);
```

Put right:

```cpp
using namespace damp::design;

constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr JointLimits                    kJoints{.velocity = 1.0, .acceleration = 4.0};

constexpr auto kIk = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{.values = {p[0]}, .status = kinematics::SolutionStatus::ok}; };

constexpr auto kMove = cartesian_move<8>(kPath, kIk, kPath.length(), VelocityLimit{0.5}, AccelerationLimit{2.0}, JerkLimit{40.0}, kJoints);
```

- design::cascade(outer, inner, opts...) takes the inner law second

design::cascade(outer, inner, opts...) takes the inner law second, its design or its closed loop (design::close_loop), with a reference for the outer command to drive: a SISO law, or an LQ law or an MPC with an IntegralAction, a TrackedOutputs, or a disturbance model.

A cascade on an inner regulator, which takes no reference for the outer command to drive (design::detail::cascade_takes_inner).

Refused:

```cpp
constexpr auto kOuter = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kInner = design::state_feedback(kCart, kTs, kCost);
constexpr auto kDrive = design::cascade(kOuter, kInner);
```

Put right:

```cpp
constexpr auto kOuter = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kInner = design::state_feedback(kCart, kTs, kCost, design::TrackedOutputs{});
constexpr auto kDrive = design::cascade(kOuter, kInner);
```

- design::cascade(outer, inner, opts...) takes the outer law's design first

design::cascade(outer, inner, opts...) takes the outer law's design first: a SISO law's, an LQ law's, an MPC's, or a composite law's.

A closed loop, the plant of the outer design, given as the outer law (design::detail::cascade_takes_outer).

Refused:

```cpp
constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto       kInner = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto       kLoop = design::close_loop(kLag, kInner);
constexpr auto       kOuter = design::pid(design::Parallel{.Kp = 0.5}, kTs);
constexpr auto kDrive = design::cascade(kLoop, kInner);
```

Put right:

```cpp
constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto       kInner = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto       kLoop = design::close_loop(kLag, kInner);
constexpr auto       kOuter = design::pid(design::Parallel{.Kp = 0.5}, kTs);
constexpr auto kDrive = design::cascade(kOuter, kLoop);
```

- design::cascade: the outer law's commands and the inner references they drive differ in number

design::cascade: the outer law's commands and the inner references they drive differ in number. DrivenReferences{i, ...} lists the references driven, one per command, on design::close_loop where the inner is its closed loop, or on design::cascade.

An outer law with one command around an inner one with two references, and no word on which it drives (design::detail::cascade_commands_fit).

Refused:

```cpp
constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kInner = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto       kOuter = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kDrive = design::cascade(kOuter, kInner);
```

Put right:

```cpp
constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kInner = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto       kOuter = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kDrive = design::cascade(kOuter, kInner, design::DrivenReferences{1});
```

- design::feedforward(law, F, opts...) takes the gain from the references to the commands of a law with several of either as a Matrix

design::feedforward(law, F, opts...) takes the gain from the references to the commands of a law with several of either as a Matrix, with a row for each command and a column for each reference: Matrix{{2.0, 0.0}, {0.1, 1.5}} for two and two.

A number as the feedforward of a law with two commands and two references (design::detail::feedforward_matrix).

Refused:

```cpp
constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto kLoop = design::feedforward(kLaw, 2.0);
```

Put right:

```cpp
constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto kLoop = design::feedforward(kLaw, Matrix{{2.0, 0.0}, {0.1, 1.5}});
```

- design::feedforward(law, ff, opts...) runs ff on the reference

design::feedforward(law, ff, opts...) runs ff on the reference: a number, the gain from r to u, or a filter's design, a low-pass, a biquad, a cascade of them, a first-order section, or an FIR filter.

A law, not a gain or a filter, as the feedforward of a law (design::detail::feedforward_takes).

Refused:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kForward = design::pid(design::Parallel{.Kp = 1.0}, kTs);
constexpr auto kLoop = design::feedforward(kPid, kForward);
```

Put right:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kForward = design::lowpass_1st({.cutoff = 5.0}, kTs);
constexpr auto kLoop = design::feedforward(kPid, kForward);
```

- design::mhe takes its window as a template argument

design::mhe takes its window as a template argument: design::mhe<NH>(plant, kTs, KalmanNoise{.Q = ..., .R = ...}, opts...), NH steps, at least 1.

An MHE without its window.

Refused:

```cpp
constexpr design::KalmanNoise kNoise{.Q = diag(1e-4, 1e-2), .R = 1e-4};
constexpr auto kMhe = design::mhe(kCart, kTs, kNoise);
```

Put right:

```cpp
constexpr design::KalmanNoise kNoise{.Q = diag(1e-4, 1e-2), .R = 1e-4};
constexpr auto kMhe = design::mhe<4>(kCart, kTs, kNoise);
```

- design::mpc takes its horizons as template arguments

design::mpc takes its horizons as template arguments: design::mpc<NP, NC>(plant, kTs, cost, opts...), NP steps of prediction and NC moves of control, 1 <= NC <= NP. design::suggest_mpc_horizon gives a pair from the settling time.

An MPC without its horizons.

Refused:

```cpp
constexpr auto kMpc = design::mpc(kCart, kTs, design::MPCCost{});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{});
```

- design::mpc's cost, after the plant (and Ts)

design::mpc's cost, after the plant (and Ts), names its type: MPCCost{.Qy = ..., .Rdu = ...}, or MPCCost{} for its defaults (BrysonWeights{.y_max = {...}, .du_max = {...}} with its weights from tolerances). Bare braces name none (option_of_kinds<the argument given, kind::...>).

Bare braces in design::mpc's cost slot.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, {.Qy = 1.0, .Rdu = 0.1});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 0.1});
```

- design::mpc's cost, after the plant (and Ts)

design::mpc's cost, after the plant (and Ts), names its type: MPCCost{.Qy = ..., .Rdu = ...}, or MPCCost{} for its defaults (BrysonWeights{.y_max = {...}, .du_max = {...}} with its weights from tolerances). Bare braces name none (option_of_kinds<the argument given, kind::...>).

Tolerances in bare braces in design::mpc's cost slot.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, {.y_max = {0.1}, .du_max = {5.0}});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::BrysonWeights{.y_max = {0.1}, .du_max = {5.0}});
```

- design::nmpc needs the point that it brings the plant to, where the model is at rest: OperatingPoint{.x = {...}, .u = {...}}.

A nonlinear MPC without the point that it brings the plant to.

Refused:

```cpp
constexpr auto lever = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x[1], damp::sin(x[0]) + u[0]}; };
constexpr auto kRest = design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0};

constexpr auto kRes = design::nmpc<10>(lever, 0.05, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});
```

Put right:

```cpp
constexpr auto lever = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x[1], damp::sin(x[0]) + u[0]}; };
constexpr auto kRest = design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0};

constexpr auto kRes = design::nmpc<10>(lever, 0.05, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1}, kRest);
```

- design::nmpc takes its model as an object

design::nmpc takes its model as an object, whose type the law is made on: a struct with a constexpr operator()(x, u), or a lambda. Call a function from a lambda: [](const auto& x, const auto& u) { return plant(x, u); }.

A function where a nonlinear MPC takes a struct or a lambda.

Refused:

```cpp
constexpr ColVec<2> lever(const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x[1], damp::sin(x[0]) + u[0]}; }

constexpr auto kCost = design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1};
constexpr auto kRest = design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0};

constexpr auto kRes = design::nmpc<10>(lever, 0.05, kCost, kRest);
```

Put right:

```cpp
constexpr ColVec<2> lever(const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x[1], damp::sin(x[0]) + u[0]}; }

constexpr auto kCost = design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1};
constexpr auto kRest = design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0};

constexpr auto kRes = design::nmpc<10>([](const ColVec<2>& x, const ColVec<1>& u) { return lever(x, u); }, 0.05, kCost, kRest);
```

- design::nmpc's cost, after the model and Ts

design::nmpc's cost, after the model and Ts, is an LQR's: LQRCost{.Q = ..., .R = ...}, or BrysonWeights{.x_max = {...}, .u_max = {...}} with its weights from tolerances. Bare braces name none.

Poles where a nonlinear MPC takes a cost.

Refused:

```cpp
constexpr auto lever = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x[1], damp::sin(x[0]) + u[0]}; };
constexpr auto kRest = design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0};

constexpr auto kRes = design::nmpc<10>(lever, 0.05, design::Poles{-3.0, -4.0}, kRest);
```

Put right:

```cpp
constexpr auto lever = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x[1], damp::sin(x[0]) + u[0]}; };
constexpr auto kRest = design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0};

constexpr auto kRes = design::nmpc<10>(lever, 0.05, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1}, kRest);
```

- design::parameter_estimator reads where a disturbance enters from your model function

design::parameter_estimator reads where a disturbance enters from your model function, at each value of the parameters: InputDisturbance{.walk = q} for a load that adds to u, OutputDisturbance for an offset on each reading, and in place of a CustomDisturbance a PlantDisturbance, with the function's model naming the channel as its G and H.

A disturbance's channel as a value, which the parameters do not move.

Refused:

```cpp
constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 1e-4};
constexpr auto lag = [](const auto& p) { return StateSpace{.A = {{-p[0]}}, .B = {{p[0]}}, .C = {{1.0}}}; };
constexpr auto kFit = design::parameter_estimator(lag, ColVec{1.0}, kTs, kNoise, design::CustomDisturbance{.Bd = Matrix{{0.5}}, .walk = 1.0});
```

Put right:

```cpp
constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 1e-4};
constexpr auto lag = [](const auto& p) { return StateSpace<1, 1, 1, double, 1, 1>{.A = {{-p[0]}}, .B = {{p[0]}}, .C = {{1.0}}, .G = {{0.5 * p[0]}}, .H = {{0.0}}}; };
constexpr auto kFit = design::parameter_estimator(lag, ColVec{1.0}, kTs, kNoise, design::PlantDisturbance{.walk = 1.0});
```

- design::parameter_estimator(model, nominal

design::parameter_estimator(model, nominal, Ts, noise) takes a model function that holds nothing, a lambda without a capture: what it needs is a constexpr it names. Wrap a function by its name, [](const auto& p) { return my_model(p); }.

A model function with a capture, whose value the estimator's type would not hold.

Refused:

```cpp
constexpr double              kArea = 2.0;
constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 1e-4};
constexpr auto kFit = design::parameter_estimator([a = kArea](const auto& p) { return StateSpace{.A = {{-a * p[0]}}, .B = {{1.0}}, .C = {{1.0}}}; }, ColVec{1.0}, kTs, kNoise);
```

Put right:

```cpp
constexpr double              kArea = 2.0;
constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 1e-4};
constexpr auto kFit = design::parameter_estimator([](const auto& p) { return StateSpace{.A = {{-kArea * p[0]}}, .B = {{1.0}}, .C = {{1.0}}}; }, ColVec{1.0}, kTs, kNoise);
```

- design::per_channel(a, b, ...) lists a part for each channel of a law with two or more: a law with one takes the part itself.

A list of one part (design::per_channel).

Refused:

```cpp
constexpr auto kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kLoop = design::series(kPid, design::per_channel(kSmooth));
```

Put right:

```cpp
constexpr auto kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kLoop = design::series(kPid, kSmooth);
```

- design::per_channel(a, b, ...) lists another number of parts than the law has channels

design::per_channel(a, b, ...) lists another number of parts than the law has channels: one for each command on design::series and design::actuator_map, and one for each reference on design::prefilter. A law with one takes the part itself, without per_channel.

A part for three channels on a law with two references (design::detail::part_for_each).

Refused:

```cpp
constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kLoop = design::prefilter(kLaw, design::per_channel(kSmooth, kSmooth, kSmooth));
```

Put right:

```cpp
constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kLoop = design::prefilter(kLaw, design::per_channel(kSmooth, kSmooth));
```

- design::per_channel(a, b, ...) lists parts of one kind

design::per_channel(a, b, ...) lists parts of one kind, in the channels' order: designs of filters, ActuatorCurves, or DeadZones, with design::Through{} for a channel that takes none. On design::actuator_map the curves go in one per_channel and the dead zones in another.

A curve and a dead zone in one list (design::detail::channel_parts_agree).

Refused:

```cpp
constexpr StateSpace            kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto                  kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr design::ActuatorCurve kCurve{.command = {-1.0, 0.0, 1.0}, .output = {-3.0, 0.0, 3.0}};
constexpr design::DeadZone      kZone{.lower = -0.2, .upper = 0.2};
constexpr auto kLoop = design::actuator_map(kLaw, design::per_channel(kCurve, kZone));
```

Put right:

```cpp
constexpr StateSpace            kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto                  kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr design::ActuatorCurve kCurve{.command = {-1.0, 0.0, 1.0}, .output = {-3.0, 0.0, 3.0}};
constexpr design::DeadZone      kZone{.lower = -0.2, .upper = 0.2};
constexpr auto kLoop = design::actuator_map(kLaw, design::per_channel(kCurve, design::Through{}), design::per_channel(design::Through{}, kZone));
```

- design::prefilter(law, filter) takes a filter's design second

design::prefilter(law, filter) takes a filter's design second: a low-pass, a biquad, a cascade of them, a first-order section, or an FIR filter, or on a law with several references design::per_channel of them, one for each.

Dead zones where a series takes filters (design::detail::filters_channels).

Refused:

```cpp
constexpr StateSpace       kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto             kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto             kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr design::DeadZone kZone{.lower = -0.2, .upper = 0.2};
constexpr auto kLoop = design::series(kLaw, design::per_channel(kZone, kZone));
```

Put right:

```cpp
constexpr StateSpace       kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto             kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto             kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr design::DeadZone kZone{.lower = -0.2, .upper = 0.2};
constexpr auto kLoop = design::series(kLaw, design::per_channel(kSmooth, kSmooth));
```

- design::prefilter(law, filter) takes a filter's design second

design::prefilter(law, filter) takes a filter's design second: a low-pass, a biquad, a cascade of them, a first-order section, or an FIR filter, or on a law with several references design::per_channel of them, one for each.

A series's two designs in the wrong order (design::detail::signal_filter_design).

Refused:

```cpp
constexpr auto kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kLoop = design::series(kSmooth, kPid);
```

Put right:

```cpp
constexpr auto kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kLoop = design::series(kPid, kSmooth);
```

- design::prefilter(law, filter) takes a law with a reference first

design::prefilter(law, filter) takes a law with a reference first: a SISO law's design, or an LQ law's or an MPC's with a tracked output (TrackedOutputs{i}, or an IntegralAction).

A prefilter's two designs in the wrong order (design::detail::prefilter_takes_law).

Refused:

```cpp
constexpr auto kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kLoop = design::prefilter(kSmooth, kPid);
```

Put right:

```cpp
constexpr auto kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kLoop = design::prefilter(kPid, kSmooth);
```

- design::prefilter(law, filter) takes a law with a reference first

design::prefilter(law, filter) takes a law with a reference first: a SISO law's design, or an LQ law's or an MPC's with a tracked output (TrackedOutputs{i}, or an IntegralAction).

A prefilter on a law that takes no reference (design::detail::prefilter_takes_law).

Refused:

```cpp
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost);
constexpr auto kLoop = design::prefilter(kLaw, design::lowpass_1st({.cutoff = 2.0}, kTs));
```

Put right:

```cpp
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost, design::IntegralAction{.Q = 10.0});
constexpr auto kLoop = design::prefilter(kLaw, design::lowpass_1st({.cutoff = 2.0}, kTs));
```

- design::schedule: a SwitchHysteresis is for a table of design::mpc designs

design::schedule: a SwitchHysteresis is for a table of design::mpc designs, whose law switches from one to the next. The gains of this design are interpolated between grid points, with no switch to hold: leave it out.

A SwitchHysteresis on a table of PIDs, whose gains are interpolated.

Refused:

```cpp
constexpr auto pi_at(double p) { return design::pid(design::Parallel{.Kp = 1.0 + p, .Ki = 4.0}, kTs); }

constexpr auto kTable = design::schedule({0.0, 1.0}, pi_at, design::SwitchHysteresis{.margin = 0.1});
```

Put right:

```cpp
constexpr auto pi_at(double p) { return design::pid(design::Parallel{.Kp = 1.0 + p, .Ki = 4.0}, kTs); }

constexpr auto kTable = design::schedule({0.0, 1.0}, pi_at);
```

- design::schedule: this design has no scheduled law

design::schedule: this design has no scheduled law. The designs scheduled are design::pid, design::state_feedback, design::observer, design::kalman, and design::mpc. An explicit MPC's regions are one design's: schedule the design::mpc it is made from.

A table of explicit MPCs, whose regions are one design's.

Refused:

```cpp
constexpr auto mpc_at(double p) { return design::mpc<10, 1>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = p}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}}); }

inline auto table() {
    return design::schedule({1.0, 2.0}, [](double p) {
        return design::explicit_mpc<8, 8>(
            mpc_at(p), design::ExplicitRange{.state = Bounds{.lower = ColVec{-1.0, -1.0}, .upper = ColVec{1.0, 1.0}}, .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}});
    });
}
```

Put right:

```cpp
constexpr auto mpc_at(double p) { return design::mpc<10, 1>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = p}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}}); }

inline auto table() {
    return design::schedule({1.0, 2.0}, mpc_at);
}
```

- design::Separation compares the inner loop with the outer one

design::Separation compares the inner loop with the outer one, and an inner law's own design has no plant to close a loop on: give design::cascade the closed loop, design::close_loop(plant, inner, opts...), that the outer law was designed on.

A Separation beside the inner law's own design, which has no loop to compare (design::detail::separation_has_loops).

Refused:

```cpp
constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto       kInner = design::pid(design::Parallel{.Kp = 50.0, .Ki = 100.0}, kTs);
constexpr auto       kOuter = design::pid(design::Parallel{.Kp = 0.5, .Ki = 1.0}, kTs);
constexpr auto kDrive = design::cascade(kOuter, kInner, design::Separation{});
```

Put right:

```cpp
constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto       kInner = design::pid(design::Parallel{.Kp = 50.0, .Ki = 100.0}, kTs);
constexpr auto       kOuter = design::pid(design::Parallel{.Kp = 0.5, .Ki = 1.0}, kTs);
constexpr auto kDrive = design::cascade(kOuter, design::close_loop(kLag, kInner), design::Separation{});
```

- design::Separation measures the outer law's loop on the closed inner loop

design::Separation measures the outer law's loop on the closed inner loop: the outer law is a linear law's design (design::pid, pr, lead_lag, adrc, smith_predictor, state_feedback, or mpc) that reads that loop's outputs, or its state with no InputDelay of the outer design's own.

A Separation with an outer law that has no linear loop, a prefilter around a PI (design::detail::separation_measures_outer).

Refused:

```cpp
constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto       kLoop = design::close_loop(kLag, design::pid(design::Parallel{.Kp = 50.0, .Ki = 100.0}, kTs));
constexpr auto       kPi = design::pid(design::Parallel{.Kp = 0.5, .Ki = 1.0}, kTs);
constexpr auto kDrive = design::cascade(design::prefilter(kPi, design::lowpass_1st({.cutoff = 1.0}, kTs)), kLoop, design::Separation{});
```

Put right:

```cpp
constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto       kLoop = design::close_loop(kLag, design::pid(design::Parallel{.Kp = 50.0, .Ki = 100.0}, kTs));
constexpr auto       kPi = design::pid(design::Parallel{.Kp = 0.5, .Ki = 1.0}, kTs);
constexpr auto kDrive = design::cascade(kPi, kLoop, design::Separation{});
```

- design::serial_arm_pose's noise, after the chain

design::serial_arm_pose's noise, after the chain, names its type: ArmPoseNoise{.angle_walk = ..., .angle_std = ...}. Bare braces name none (option_of_kinds<the argument given, kind::ArmPoseNoise>).

Bare braces in the noise slot of an arm-pose design.

Refused:

```cpp
constexpr auto                 kArm = design::scara_arm(kinematics::SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15});
constexpr design::ArmPoseNoise kNoise{.angle_walk = 0.02, .length_walk = 0.05, .initial_length_std = 0.1};

constexpr auto kPose = design::serial_arm_pose(kArm.chain, {.angle_walk = 0.02, .length_walk = 0.05});
```

Put right:

```cpp
constexpr auto                 kArm = design::scara_arm(kinematics::SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15});
constexpr design::ArmPoseNoise kNoise{.angle_walk = 0.02, .length_walk = 0.05, .initial_length_std = 0.1};

constexpr auto kPose = design::serial_arm_pose(kArm.chain, kNoise);
```

- design::state_feedback's spec, after the plant

design::state_feedback's spec, after the plant (and Ts), names its type: LQRCost{.Q = ..., .R = ...} for the LQ gain (BrysonWeights{.x_max = {...}, .u_max = {...}} with its weights from tolerances), Poles{p, ...} for a gain placed there (JordanPoles{.blocks = {...}} with its structure), or Gain{.K = ...} for a gain given; a filter's KalmanNoise, ObserverPoles or ObserverGain goes among the options after it. Bare braces name none (option_of_kinds<the argument given, kind::...>).

Bare braces in a spec slot.

Refused:

```cpp
constexpr auto kLqr = design::state_feedback(kCart, kTs, {.Q = diag(10.0, 1.0), .R = 0.1});
```

Put right:

```cpp
constexpr auto kLqr = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});
```

- design::trajectory goes from a StartBoundary to an EndBoundary

design::trajectory goes from a StartBoundary to an EndBoundary, its first two arguments: design::trajectory(StartBoundary{position, velocity, ...}, EndBoundary{position, ...}, opts...).

A move without a target.

Refused:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0}, VelocityLimit{0.5}, AccelerationLimit{2.0});
```

Put right:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0});
```

- design::trajectory needs to know when: limits for the least time

design::trajectory needs to know when: limits for the least time, VelocityLimit{...} and AccelerationLimit{...}, or Times{...} of your own.

A move with neither limits nor a time.

Refused:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2});
```

Put right:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, Times{0.8});
```

- design::trajectory takes a VelocityLimit and an AccelerationLimit together

design::trajectory takes a VelocityLimit and an AccelerationLimit together, or Times in place of both: one left out would be no limit at all.

A jerk limit without a velocity limit, which would be no limit on the speed.

Refused:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, AccelerationLimit{2.0}, JerkLimit{40.0});
```

Put right:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0}, JerkLimit{40.0});
```

- design::trajectory takes limits, for the least time, or Times, and not both.

A move with limits and a time.

Refused:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0}, Times{0.8});
```

Put right:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0});
```

- design::trajectory: a CornerRadius rounds the corners of a move through Waypoints under limits

design::trajectory: a CornerRadius rounds the corners of a move through Waypoints under limits: give it those beside it. With Times the move is a spline, which has no corners.

A CornerRadius on a move through Waypoints at Times, a spline, which has no corners.

Refused:

```cpp
using namespace damp::design;

constexpr StartBoundary kFrom{ColVec{0.0, 0.0}, kZero};
constexpr EndBoundary   kTo{ColVec{0.2, 0.1}, kZero};

constexpr auto kMove = design::trajectory(kFrom, kTo, Waypoints{ColVec{0.2, 0.0}}, Times{0.4, 0.8}, CornerRadius{0.01});
```

Put right:

```cpp
using namespace damp::design;

constexpr StartBoundary kFrom{ColVec{0.0, 0.0}, kZero};
constexpr EndBoundary   kTo{ColVec{0.2, 0.1}, kZero};

constexpr auto kMove = design::trajectory(kFrom, kTo, Waypoints{ColVec{0.2, 0.0}}, Times{0.4, 0.8});
```

- design::trajectory: a move through Waypoints under limits goes in straight lines

design::trajectory: a move through Waypoints under limits goes in straight lines, from rest to rest. Give the two positions alone, each a ColVec, limits that are numbers, which hold along the path, and no SnapLimit. One axis has no corners: plan a move to each point where it turns back.

Waypoints of one axis under limits, which have no corners.

Refused:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, Waypoints{0.1}, VelocityLimit{0.5}, AccelerationLimit{2.0});
```

Put right:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{ColVec{0.0, 0.0}}, EndBoundary{ColVec{0.2, 0.1}}, Waypoints{ColVec{0.2, 0.0}}, VelocityLimit{0.5}, AccelerationLimit{2.0});
```

- design::trajectory: an end gives more than the limits can hold

design::trajectory: an end gives more than the limits can hold. A trapezoidal move holds a position and a velocity, and so does a snap-limited one. An acceleration needs a JerkLimit and no SnapLimit.

An acceleration at the start of a trapezoidal move.

Refused:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0, 0.1, 1.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0});
```

Put right:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0, 0.1, 1.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0}, JerkLimit{40.0});
```

- design::trajectory: every entry of the boundaries and waypoints is a number for one axis

design::trajectory: every entry of the boundaries and waypoints is a number for one axis, or a ColVec with an entry per axis for several, as the start's position is. kZero fits any, after a position.

A target of another number of axes than the start.

Refused:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{ColVec{0.0, 0.0}}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0});
```

Put right:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{ColVec{0.0, 0.0}}, EndBoundary{ColVec{0.2, 0.1}}, VelocityLimit{0.5}, AccelerationLimit{2.0});
```

- design::trajectory: in a given time both ends give the same derivatives, which set the curve's order. kZero is 0 on every axis.

A velocity at one end of a curve alone.

Refused:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0, 0.1}, EndBoundary{0.2}, Times{0.8});
```

Put right:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0, 0.1}, EndBoundary{0.2, kZero}, Times{0.8});
```

- design::trajectory: in a given time each end takes a position and up to five derivatives

design::trajectory: in a given time each end takes a position and up to five derivatives, four where one end is a state. With Waypoints it takes a position and a velocity, for a cubic spline, or an acceleration too, for a quintic one.

Straight lines between waypoints, which have no design.

Refused:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, Waypoints{0.1}, Times{0.4, 0.8});
```

Put right:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0, kZero}, EndBoundary{0.2, kZero}, Waypoints{0.1}, Times{0.4, 0.8});
```

- design::trajectory: the limits are all numbers

design::trajectory: the limits are all numbers, along the line, or all ColVecs with an entry per axis, as many as the start's position has.

A limit along the line beside one for each axis.

Refused:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{ColVec{0.0, 0.0}}, EndBoundary{ColVec{0.2, 0.1}}, VelocityLimit{0.5}, AccelerationLimit{ColVec{2.0, 2.0}});
```

Put right:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{ColVec{0.0, 0.0}}, EndBoundary{ColVec{0.2, 0.1}}, VelocityLimit{ColVec{0.5, 1.0}}, AccelerationLimit{ColVec{2.0, 2.0}});
```

- design::trajectory: Times has one time for each waypoint, then the end's, all counted from the start.

A time short of the points.

Refused:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0, kZero}, EndBoundary{0.2, kZero}, Waypoints{0.1}, Times{0.8});
```

Put right:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0, kZero}, EndBoundary{0.2, kZero}, Waypoints{0.1}, Times{0.4, 0.8});
```

- DisturbanceLimits bounds a disturbance estimate

DisturbanceLimits bounds a disturbance estimate: an option of design::state_feedback, mpc, kalman, observer, mhe, and parameter_estimator with a disturbance model, and of design::adrc, dob, and innovation_dob, not of this design; clamp an ESO's where you use it, disturbance_estimate() (option_of_kinds<the option given, kind::...> names the kinds it takes).

set_limits of a law with an option of a kind the law has not: the message a design call gives.

Refused:

```cpp
bool derate(PIDController<float>& law) {
    return law.set_limits(design::DisturbanceLimits{.lower = -0.5f, .upper = 0.5f});
}
```

Put right:

```cpp
bool derate(PIDController<float>& law) {
    return law.set_limits(design::IntegralLimits{.lower = -0.5f, .upper = 0.5f});
}
```

- DisturbanceLimits bounds a disturbance model's estimate d̂

DisturbanceLimits bounds a disturbance model's estimate d̂: give the model among the options, an InputDisturbance, OutputDisturbance, PlantDisturbance, or CustomDisturbance.

An option without the one that it needs, on a filter: DisturbanceLimits without a disturbance model.

Refused:

```cpp
constexpr auto kFilter = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::DisturbanceLimits{.lower = -1.0, .upper = 1.0});
```

Put right:

```cpp
constexpr auto kFilter = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::DisturbanceLimits{.lower = -1.0, .upper = 1.0},
                                        design::InputDisturbance{.walk = 0.1});
```

- DisturbancePreview lets a tick take the measured disturbance d over the horizon

DisturbancePreview lets a tick take the measured disturbance d over the horizon: give the design a MeasuredDisturbance{.Bd = Bd} beside it, which says where d enters.

A DisturbancePreview on an MPC that measures no disturbance.

Refused:

```cpp
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::DisturbancePreview{});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, design::MeasuredDisturbance{.Bd = Matrix{{0.0}, {0.5}}}, design::DisturbancePreview{});
```

- Estimating ND disturbances needs at least ND independent readings (ND <= NY).

A load on each of two inputs from one reading, which cannot tell them apart.

Refused:

```cpp
constexpr StateSpace<2, 2, 1> kTwo{.A = {{-1.0, 0.0}, {0.0, -2.0}}, .B = {{1.0, 0.0}, {0.0, 1.0}}, .C = {{1.0, 1.0}}};
constexpr auto                kRes = design::kalman(kTwo, kTs, design::KalmanNoise{.Q = diag(1e-3, 1e-3), .R = 1e-4}, design::InputDisturbance{.walk = diag(1.0, 1.0)});
```

Put right:

```cpp
constexpr StateSpace<2, 2, 2> kTwo{.A = {{-1.0, 0.0}, {0.0, -2.0}}, .B = {{1.0, 0.0}, {0.0, 1.0}}, .C = {{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto                kRes = design::kalman(kTwo, kTs, design::KalmanNoise{.Q = diag(1e-3, 1e-3), .R = diag(1e-4, 1e-4)}, design::InputDisturbance{.walk = diag(1.0, 1.0)});
```

- ExplicitRange is sized on the design: .state one entry per state of the law's model

ExplicitRange is sized on the design: .state one entry per state of the law's model (with an InputDelay on the measured state, its delay states after the plant's), .input one per input, .disturbance one per channel [d̂; d] (left out without one), .reference one per output the target holds (left out on a regulator).

An ExplicitRange not sized to the MPC design.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 1>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}});

inline auto solve() {
    return design::explicit_mpc<8, 8>(kMpc, design::ExplicitRange{.state = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}, .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}});
}
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 1>(kCart, kTs, design::MPCCost{}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}});

inline auto solve() {
    return design::explicit_mpc<8, 8>(kMpc, design::ExplicitRange{.state = Bounds{.lower = ColVec{-1.0, -1.0}, .upper = ColVec{1.0, 1.0}}, .input = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}});
}
```

- Gain::K is the law's gain on its model (the comparison

Gain::K is the law's gain on its model (the comparison: its rows and columns == the given K's): one row per input; one column per plant state, then per delay state of an InputDelay (N per input), then per integrator of an IntegralAction. A disturbance model's states and an OutputDelay's take none.

A Gain not sized to the law.

Refused:

```cpp
constexpr auto kLaw = design::state_feedback(kCart, kTs, design::Gain{.K = Matrix{{1.0, 2.0, 3.0}}});
```

Put right:

```cpp
constexpr auto kLaw = design::state_feedback(kCart, kTs, design::Gain{.K = Matrix{{1.0, 2.0}}});
```

- Gains you have are not tuned on a plant, so there is no loop for a MeasurementFilter to lag

Gains you have are not tuned on a plant, so there is no loop for a MeasurementFilter to lag: give the model and a rule, pid(model, Ts, rule, MeasurementFilter{filter}), or measure the gains' loop with it, design::loop_margins(plant, res, MeasurementFilter{filter}).

A MeasurementFilter on a PID from gains, which has no loop to put it in.

Refused:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)});
```

Put right:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
```

- Gains you have are not tuned on a plant, so there is no loop for a Require to check

Gains you have are not tuned on a plant, so there is no loop for a Require to check: give the model and a rule, pid(plant, Ts, rule, Require{...}), or measure the gains' loop on a plant with design::loop_margins(plant, res).

A Require on a PID from gains, which has no plant to check its loop on.

Refused:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::Require{.phase_margin = 45});
```

Put right:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
```

- Handover is an LQ law's: an offset added outside the QP would break its constraints

Handover is an LQ law's: an offset added outside the QP would break its constraints. An MPC hands over from the input track() holds, the base of its first move.

A Handover on design::mpc, refused with its own message.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{}, design::Handover{});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{});
```

- HoldSteps gives the periods each planned move is held

HoldSteps gives the periods each planned move is held, one entry per move and NP together: mpc<NP, NC> takes NC of them, HoldSteps{1, 1, 2, 6} on mpc<10, 4>.

A HoldSteps with a hold for each of 3 moves on an MPC that plans 4.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 4>(kCart, kTs, design::MPCCost{}, design::HoldSteps{1, 2, 7});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 4>(kCart, kTs, design::MPCCost{}, design::HoldSteps{1, 1, 2, 6});
```

- IMUMounts holds one orientation per DH frame, the arm's joints and one more, base first: IMUMounts{q0, ..., qN}.

An IMUMounts of another count than the arm's frames.

Refused:

```cpp
constexpr auto                 kArm = design::scara_arm(kinematics::SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15});
constexpr design::ArmPoseNoise kNoise{.angle_walk = 0.02, .length_walk = 0.05, .initial_length_std = 0.1};

constexpr auto kPose = design::serial_arm_pose(kArm.chain, kNoise, design::IMUMounts<4>{});
```

Put right:

```cpp
constexpr auto                 kArm = design::scara_arm(kinematics::SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15});
constexpr design::ArmPoseNoise kNoise{.angle_walk = 0.02, .length_walk = 0.05, .initial_length_std = 0.1};

constexpr auto kPose = design::serial_arm_pose(kArm.chain, kNoise, design::IMUMounts<5>{});
```

- InitialCovariance starts an MHE's arrival covariance

InitialCovariance starts an MHE's arrival covariance, which only a RecursiveArrival propagates: give design::RecursiveArrival{} beside it. Without one the steady-state covariance weights the arrival on every tick.

An MHE's InitialCovariance without the RecursiveArrival that propagates it.

Refused:

```cpp
constexpr auto kWindow = design::mhe<2>(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InitialCovariance{.P0 = diag(1.0, 1.0)});
```

Put right:

```cpp
constexpr auto kWindow = design::mhe<2>(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InitialCovariance{.P0 = diag(1.0, 1.0)},
                                        design::RecursiveArrival{});
```

- InitialCovariance's .P0 is required: the covariance of the initial estimate's error

InitialCovariance's .P0 is required: the covariance of the initial estimate's error, positive semidefinite. No value stands for one left out (P0 = 0 is an estimate known exactly): give it, InitialCovariance{.P0 = ...}, or leave the option out to start from the design's steady-state P.

A required field left out: InitialCovariance's P0.

Refused:

```cpp
constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InitialCovariance<2>{});
```

Put right:

```cpp
constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InitialCovariance{.P0 = diag(1.0, 1.0)});
```

- InitialEstimate starts the law's filter: give one among the options

InitialEstimate starts the law's filter: give one among the options, a KalmanNoise, ObserverPoles, or an ObserverGain. A law on the measured state estimates nothing.

An option without one that it needs, any one of a group: InitialEstimate on a law without a filter.

Refused:

```cpp
constexpr auto kLqg = design::state_feedback(kCart, kTs, kCost, design::InitialEstimate{1.0, 0.0});
```

Put right:

```cpp
constexpr auto kLqg = design::state_feedback(kCart, kTs, kCost, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InitialEstimate{1.0, 0.0});
```

- InnovationGate compares a reading's innovation with the covariance that the noise gives it

InnovationGate compares a reading's innovation with the covariance that the noise gives it: give the law's filter a KalmanNoise among the options. ObserverPoles and an ObserverGain say nothing of the noise.

An InnovationGate on an LQG whose filter's gain is given: no noise, so no covariance of the innovation.

Refused:

```cpp
constexpr StateSpace kMotor{.A = Matrix{{-2.0}}, .B = Matrix{{2.0}}, .C = Matrix{{1.0}}};
constexpr auto       kLaw = design::state_feedback(
    kMotor, kTs, design::LQRCost{.Q = 1.0, .R = 1.0},
    design::ObserverGain{Matrix{{0.5}}},
    design::InnovationGate{.max_nis = 6.63});
```

Put right:

```cpp
constexpr StateSpace kMotor{.A = Matrix{{-2.0}}, .B = Matrix{{2.0}}, .C = Matrix{{1.0}}};
constexpr auto       kLaw = design::state_feedback(
    kMotor, kTs, design::LQRCost{.Q = 1.0, .R = 1.0},
    design::KalmanNoise{.Q = 1.0, .R = 0.01},
    design::InnovationGate{.max_nis = 6.63});
```

- InnovationGate leaves a reading out of an MHE's window

InnovationGate leaves a reading out of an MHE's window, and the covariance of the estimate then grows past the steady-state one: give the RecursiveArrival that propagates it among the options.

An MHE's InnovationGate without the RecursiveArrival whose covariance it weighs a reading with.

Refused:

```cpp
constexpr auto kWindow = design::mhe<2>(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InnovationGate{.max_nis = 6.63});
```

Put right:

```cpp
constexpr auto kWindow = design::mhe<2>(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::InnovationGate{.max_nis = 6.63},
                                        design::RecursiveArrival{});
```

- Inside a template, clang deduces nothing from a CoupledLimits' matrix set to a number or to a constant declared outside it

Inside a template, clang deduces nothing from a CoupledLimits' matrix set to a number or to a constant declared outside it (llvm/llvm-project#114870): write the matrix there, .Eu = Matrix{{1.0, 1.0}}, or declare the CoupledLimits outside the template.

A CoupledLimits set to literals inside a template, which clang does not deduce: refused with a message that says so.

Refused:

```cpp
template<typename T>
constexpr auto design_mpc() {
    return design::mpc<10, 5>(kCart, kTs, design::MPCCost<>{}, design::CoupledLimits{.Eu = Matrix{{1.0}}, .Ey = 0.5, .upper = {2.0}});
}
constexpr auto kMpc = design_mpc<double>();
```

Put right:

```cpp
template<typename T>
constexpr auto design_mpc() {
    return design::mpc<10, 5>(kCart, kTs, design::MPCCost<>{}, design::CoupledLimits<1, Matrix<1, 1>, design::Unset, double>{.Eu = Matrix{{1.0}}, .Ey = 0.5, .upper = {2.0}});
}
constexpr auto kMpc = design_mpc<double>();
```

- IntegralAction::outputs lists one output per integrator: as many as Q's NI.

An IntegralAction whose outputs and integrators differ in count.

Refused:

```cpp
constexpr auto kLqi = design::state_feedback(kCartBoth, kTs, kCost, design::IntegralAction{.Q = 80.0, .outputs = {0, 1}});
```

Put right:

```cpp
constexpr auto kLqi = design::state_feedback(kCartBoth, kTs, kCost, design::IntegralAction{.Q = 80.0, .outputs = {0}});
```

- IntegralAction<damp::design::Unset

An IntegralAction with its Q set to a literal inside a template, which clang does not deduce: its type keeps Unset, and the design takes none.

Refused:

```cpp
template<typename T>
constexpr auto design_lqi() {
    return design::state_feedback(kCart, kTs, kCost, design::IntegralAction{.Q = 80.0});
}
constexpr auto kLqi = design_lqi<double>();
```

Put right:

```cpp
template<typename T>
constexpr auto design_lqi() {
    return design::state_feedback(kCart, kTs, kCost, design::IntegralAction<double>{.Q = 80.0});
}
constexpr auto kLqi = design_lqi<double>();
```

- IntegralLimits bounds the integral's share of the command

IntegralLimits bounds the integral's share of the command: an option of design::pid, smith_predictor, pr, and state_feedback with an IntegralAction, and of their laws' set_limits, not of this call (option_of_kinds<the option given, kind::...> names the kinds it takes).

IntegralLimits given to an MPC, which has no integrators: a disturbance model takes the offset out.

Refused:

```cpp
inline constexpr design::MPCCost kMpcCost{.Qy = 10.0, .Rdu = 0.1};
constexpr auto kMpc = design::mpc<10, 3>(kCart, kTs, kMpcCost, design::IntegralLimits{.lower = -1.0, .upper = 1.0});
```

Put right:

```cpp
inline constexpr design::MPCCost kMpcCost{.Qy = 10.0, .Rdu = 0.1};
constexpr auto kMpc = design::mpc<10, 3>(kCart, kTs, kMpcCost, design::ActuatorLimits{.lower = -1.0, .upper = 1.0});
```

- IntegralLimits, AntiWindup, and SetpointWeights act on a law's integrators

IntegralLimits, AntiWindup, and SetpointWeights act on a law's integrators, and an LQ law has none without an IntegralAction: give IntegralAction{.Q = ...} beside them. An ActuatorLimits bounds the whole command.

An option on an LQ law's integrators, on a law that has none.

Refused:

```cpp
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost, design::AntiWindup{.tracking_time = 0.05});
```

Put right:

```cpp
constexpr auto kLaw = design::state_feedback(kCart, kTs, kCost, design::IntegralAction{.Q = 80.0}, design::AntiWindup{.tracking_time = 0.05});
```

- invalid_parameter

The Law in float of a table whose grid points collide in float: 1 and 1 + 1e-9 are two points in double and one in float, so the segment between them has no span, refused with refuse_failed_design(invalid_parameter).

Refused:

```cpp
constexpr auto pi_at(double p) { return design::pid(design::Parallel{.Kp = 1.0 + p, .Ki = 4.0}, kTs); }

static constexpr auto kTable = design::schedule({0.0, 1.0, 1.0 + 1e-9}, pi_at);
static_assert(kTable.success); // in double, the table is fine
static constinit Law<kTable, float> law;
```

Put right:

```cpp
constexpr auto pi_at(double p) { return design::pid(design::Parallel{.Kp = 1.0 + p, .Ki = 4.0}, kTs); }

static constexpr auto kTable = design::schedule({0.0, 1.0, 1.0 + 1e-3}, pi_at);
static_assert(kTable.success); // in double, the table is fine
static constinit Law<kTable, float> law;
```

- InvariantSet<N>{.target_margin = ...} names the room N the QP keeps for the terminal set's rows

InvariantSet<N>{.target_margin = ...} names the room N the QP keeps for the terminal set's rows, at least its facet count (~48 on a 2-state double integrator): the count is known only once the set is computed.

InvariantSet<0>, no room for the terminal set's rows.

Refused:

```cpp
constexpr design::InvariantSet<0> kSet{.target_margin = 0.1};
```

Put right:

```cpp
constexpr design::InvariantSet<64> kSet{.target_margin = 0.1};
```

- JerkLimitedAxis is one axis, so each of its limits is a number: give each axis its own.

A velocity limit for two axes on one.

Refused:

```cpp
using namespace damp::design;

constexpr trajectory::JerkLimitedAxis kAxis{1e-3, {.bandwidth = 5.0}, VelocityLimit{ColVec{1.0, 2.0}}, AccelerationLimit{2.0}, JerkLimit{20.0}};
```

Put right:

```cpp
using namespace damp::design;

constexpr trajectory::JerkLimitedAxis kAxis{1e-3, {.bandwidth = 5.0}, VelocityLimit{1.0}, AccelerationLimit{2.0}, JerkLimit{20.0}};
```

- JerkLimitedAxis stops within its limits: give it a VelocityLimit

JerkLimitedAxis stops within its limits: give it a VelocityLimit, an AccelerationLimit, and a JerkLimit, and a DecelerationLimit where it brakes harder or softer than it speeds up.

An online axis with no jerk limit.

Refused:

```cpp
using namespace damp::design;

constexpr trajectory::JerkLimitedAxis kAxis{1e-3, {.bandwidth = 5.0}, VelocityLimit{1.0}, AccelerationLimit{2.0}};
```

Put right:

```cpp
using namespace damp::design;

constexpr trajectory::JerkLimitedAxis kAxis{1e-3, {.bandwidth = 5.0}, VelocityLimit{1.0}, AccelerationLimit{2.0}, JerkLimit{20.0}};
```

- JointLimits is an option of design::cartesian_move and design::topp

JointLimits is an option of design::cartesian_move and design::topp, and PathSpeeds of design::topp, not of this design: they are for a tool's path through your inverse kinematics. design::trajectory limits an axis with VelocityLimit and AccelerationLimit (option_of_kinds<the option given, kind::...> names the kinds it takes).

A path's joint limits on a move of the axes themselves.

Refused:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, JointLimits{.velocity = 0.5, .acceleration = 2.0});
```

Put right:

```cpp
using namespace damp::design;

constexpr auto kMove = design::trajectory(StartBoundary{0.0}, EndBoundary{0.2}, VelocityLimit{0.5}, AccelerationLimit{2.0});
```

- KalmanNoise's .R is required: the covariance of each sample's readings

KalmanNoise's .R is required: the covariance of each sample's readings, each reading's variance on its diagonal, not a density and never divided by Ts (damp::reading_variance from a datasheet's noise density). No value stands for one left out (R = 0 is a perfect reading): give both, {.Q = ..., .R = ...}.

A required field left out: KalmanNoise's R.

Refused:

```cpp
constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise<2, 1>{.Q = diag(0.1, 0.1)});
```

Put right:

```cpp
constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4});
```

- LateReadings applies its readings again after a late one

LateReadings applies its readings again after a late one: name each sensor's h at construction, LateReadings filter{ekf, Lookback<N>{}, h1, h2}.

A reading of a sensor that LateReadings holds no place for.

Refused:

```cpp
constexpr auto cart = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x[1], u[0]}; };
constexpr auto wheel = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec{x[1]}; };
constexpr auto camera = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec{x[0]}; };

void on_camera(float position) {
    static LateReadings filter{ExtendedKalmanFilter{cart, 0.01F, {.Q = Matrix{{0.0F, 0.0F}, {0.0F, 0.1F}}}}, Lookback<10>{}, wheel};
    filter.update(camera, ColVec{position}, 1e-4F, 0.06F);
}
```

Put right:

```cpp
constexpr auto cart = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x[1], u[0]}; };
constexpr auto wheel = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec{x[1]}; };
constexpr auto camera = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec{x[0]}; };

void on_camera(float position) {
    static LateReadings filter{ExtendedKalmanFilter{cart, 0.01F, {.Q = Matrix{{0.0F, 0.0F}, {0.0F, 0.1F}}}}, Lookback<10>{}, wheel, camera};
    filter.update(camera, ColVec{position}, 1e-4F, 0.06F);
}
```

- LateReadings gives every sensor's h(x, u) the filter's state

LateReadings gives every sensor's h(x, u) the filter's state: write each h in the filter's scalar, a ColVec<NX, float> and a ColVec<NU, float> for a filter in float.

A sensor's h in double on a LateReadings of a filter in float.

Refused:

```cpp
constexpr auto cart = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x[1], u[0]}; };
constexpr auto camera = [](const ColVec<2, double>& x, const ColVec<1, double>& /*u*/) { return ColVec{x[0]}; };
static constinit LateReadings filter{ExtendedKalmanFilter{cart, 0.01F, {.Q = Matrix{{0.0F, 0.0F}, {0.0F, 0.1F}}}}, Lookback<10>{}, camera};
```

Put right:

```cpp
constexpr auto cart = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x[1], u[0]}; };
constexpr auto camera = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec{x[0]}; };
static constinit LateReadings filter{ExtendedKalmanFilter{cart, 0.01F, {.Q = Matrix{{0.0F, 0.0F}, {0.0F, 0.1F}}}}, Lookback<10>{}, camera};
```

- Law<kRes, T> sizes an input shaper's delay line from a constexpr design

Law<kRes, T> sizes an input shaper's delay line from a constexpr design. One made at start-up names the longest delay it may have: trajectory::InputShaper<MaxDelay, T> shaper{kRes.as<T>()};

The Law of an input shaper designed at start-up, which has no delay to size it.

Refused:

```cpp
const auto kShaper = design::input_shaper({.omega_n = 12.0, .damping_ratio = 0.05}, 0.01, design::ZVD{});
Law<kShaper, float> shaper;
```

Put right:

```cpp
constexpr auto kShaper = design::input_shaper({.omega_n = 12.0, .damping_ratio = 0.05}, 0.01, design::ZVD{});
Law<kShaper, float> shaper;
```

- Law<kRes, T>: kRes failed, DesignStatus::bad_filter

Law<kRes, T>: kRes failed, DesignStatus::bad_filter: a filter is not stable, or its gain at DC is not 1 ahead of a law (design::prefilter), where it would scale the setpoint, or not above 0 after one (design::series), where a constant command would not reach the plant: scale the filter's numerator to a gain of 1 at DC. Or a design::MeasurementFilter on an FOPDT blocks DC or leads, which no dead time stands for.

A prefilter that would scale the setpoint (DesignStatus::bad_filter).

Refused:

```cpp
constexpr auto kFilter = design::highpass_1st({.cutoff = 2.0}, kTs);
constexpr auto              kLoop = design::prefilter(design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs), kFilter);
constinit Law<kLoop, float> loop;
```

Put right:

```cpp
constexpr auto kFilter = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto              kLoop = design::prefilter(design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs), kFilter);
constinit Law<kLoop, float> loop;
```

- Law<kRes, T>: kRes failed, DesignStatus::bad_filter

Law<kRes, T>: kRes failed, DesignStatus::bad_filter: a filter is not stable, or its gain at DC is not 1 ahead of a law (design::prefilter), where it would scale the setpoint, or not above 0 after one (design::series), where a constant command would not reach the plant: scale the filter's numerator to a gain of 1 at DC. Or a design::MeasurementFilter on an FOPDT blocks DC or leads, which no dead time stands for.

A series whose filter blocks a constant command (DesignStatus::bad_filter).

Refused:

```cpp
constexpr auto kFilter = design::highpass_1st({.cutoff = 2.0}, kTs);
constexpr auto              kLoop = design::series(design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs), kFilter);
constinit Law<kLoop, float> loop;
```

Put right:

```cpp
constexpr auto kFilter = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto              kLoop = design::series(design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs), kFilter);
constinit Law<kLoop, float> loop;
```

- Law<kRes, T>: kRes failed, DesignStatus::bad_weights

Law<kRes, T>: kRes failed, DesignStatus::bad_weights: a weight is not symmetric, Q or R is not positive semidefinite (R positive definite for a continuous plant's gain), a weight or noise entry is not finite, or a BrysonWeights or IntegralAction tolerance is not finite and positive.

The Law of a constexpr design that failed, named by its status.

Refused:

```cpp
static constexpr auto kLqr = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = -0.1});
static constinit Law<kLqr, float> lqr;
```

Put right:

```cpp
static constexpr auto kLqr = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});
static constinit Law<kLqr, float> lqr;
```

- Law<kRes, T>: kRes failed, DesignStatus::not_schedulable

Law<kRes, T>: kRes failed, DesignStatus::not_schedulable: the designs of the schedule differ in more than their gains (their Ts, their limits, the outputs y_ref holds or their integrators read, or the outputs, states, and integer inputs an MPC's options list); failed_point names the first that differs from point 0.

The Law of a table of MPCs whose limit moves with the grid point: the limits are the law's, one set for the table.

Refused:

```cpp
constexpr double top(double p) { return p; }

static constexpr auto               kTable = design::schedule({1.0, 2.0}, [](double p) {
    return design::mpc<10, 2>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = p}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {top(p)}});
});
static constinit Law<kTable, float> law;
```

Put right:

```cpp
constexpr double top(double) { return 1.0; }

static constexpr auto               kTable = design::schedule({1.0, 2.0}, [](double p) {
    return design::mpc<10, 2>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = p}, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {top(p)}});
});
static constinit Law<kTable, float> law;
```

- Law<kRes, T>: kRes is a continuous design

Law<kRes, T>: kRes is a continuous design, with no sample time to run at (DesignStatus::invalid_sample_time). Design it at one, design::fn(plant, kTs, ...) on the continuous plant, or on a plant discretized first.

The Law of a continuous design.

Refused:

```cpp
static constexpr auto kLqr = design::state_feedback(kCart, kCost);
static constinit Law<kLqr, float> lqr;
```

Put right:

```cpp
static constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);
static constinit Law<kLqr, float> lqr;
```

- Law<kRes, T>: kRes is initialized at start-up

Law<kRes, T>: kRes is initialized at start-up, so it has no structure or constants to fold into a Law. Deploy it as its runtime: Law<kRes, T>::Dense law{kRes.as<T>()};, or make kRes constexpr.

The Law of a design made at start-up.

Refused:

```cpp
static const auto kLqr = design::state_feedback(kCart, kTs, kCost);
Law<kLqr, float> lqr;
```

Put right:

```cpp
static const auto kLqr = design::state_feedback(kCart, kTs, kCost);
Law<kLqr, float>::Dense lqr{kLqr.as<float>()};
```

- Law<kRes, T>: kRes succeeded in its own scalar

Law<kRes, T>: kRes succeeded in its own scalar, and kRes.as<T>() refuses it, DesignStatus::singular: in T an MPC's Hessian does not factor, or an MHE's arrival weight does not. Deploy it in the design's scalar, Law<kRes, double>, or design a better conditioned one: an MPC with a larger .Rdu or a shorter horizon, an MHE with noise of its own on each of two states that move alike.

A float Law of an MHE design that float does not hold: two states of one pole under one noise, which its arrival covariance holds equal past float's digits.

Refused:

```cpp
constexpr StateSpace<2, 1, 1, double, 1, 1> kTwins{.A = {{0.9, 0.0}, {0.0, 0.9}}, .B = {{0.1}, {0.1}}, .C = {{1.0, 0.0}}, .G = {{1.0}, {1.0}}, .Ts = 0.1};
constexpr auto                              kRes = design::mhe<8>(kTwins, design::KalmanNoise{.Q = 1e-3, .R = 2.5e-3});
static_assert(kRes.success);
static constinit Law<kRes, float> law;
```

Put right:

```cpp
constexpr StateSpace<2, 1, 1, double, 1, 1> kTwins{.A = {{0.9, 0.0}, {0.0, 0.9}}, .B = {{0.1}, {0.1}}, .C = {{1.0, 0.0}}, .G = {{1.0}, {1.0}}, .Ts = 0.1};
constexpr auto                              kRes = design::mhe<8>(kTwins, design::KalmanNoise{.Q = 1e-3, .R = 2.5e-3});
static_assert(kRes.success);
static constinit Law<kRes, double> law;
```

- LinkAttitude, LinkLevels, and IMUMounts are options of design::serial_arm_pose

LinkAttitude, LinkLevels, and IMUMounts are options of design::serial_arm_pose, not of this design (option_of_kinds<the option given, kind::...> names the kinds it takes).

An arm-pose filter's option on another design.

Refused:

```cpp
constexpr StateSpace          kCart{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::KalmanNoise kNoise{.Q = diag(0.1, 0.1), .R = 1e-4};

constexpr auto kObs = design::kalman(kCart, 0.01, kNoise, design::IMUMounts<3>{});
```

Put right:

```cpp
constexpr StateSpace          kCart{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::KalmanNoise kNoise{.Q = diag(0.1, 0.1), .R = 1e-4};

constexpr auto kObs = design::kalman(kCart, 0.01, kNoise);
```

- LinkLevels holds one position per DH frame

LinkLevels holds one position per DH frame, the arm's joints and one more, base first, or none: LinkLevels{.angle_std = ..., .position = ...}.

A LinkLevels with another count of positions than the arm's frames.

Refused:

```cpp
constexpr auto                 kArm = design::scara_arm(kinematics::SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15});
constexpr design::ArmPoseNoise kNoise{.angle_walk = 0.02, .length_walk = 0.05, .initial_length_std = 0.1};

constexpr auto kPose = design::serial_arm_pose(kArm.chain, kNoise, design::LinkLevels<4>{.angle_std = 0.1});
```

Put right:

```cpp
constexpr auto                 kArm = design::scara_arm(kinematics::SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15});
constexpr design::ArmPoseNoise kNoise{.angle_walk = 0.02, .length_walk = 0.05, .initial_length_std = 0.1};

constexpr auto kPose = design::serial_arm_pose(kArm.chain, kNoise, design::LinkLevels<5>{.angle_std = 0.1});
```

- LoopShape at an Ultimate knows one point of the loop

LoopShape at an Ultimate knows one point of the loop, which is no plant for a Require to check: AMIGO, which assumes the FOPDT through the point and the static gain, checks its margins there, pid(Ultimate{.Ku, .Tu, .K}, Ts, AMIGO{}, Require{...}); or measure the law's loop on a plant with design::loop_margins(plant, res).

A Require on LoopShape at a relay test's ultimate point, one point of the loop and no plant.

Refused:

```cpp
constexpr auto kPid = design::pid(design::Ultimate{.Ku = 4.0, .Tu = 2.0}, kTs, design::LoopShape{.phase_margin = 45.0}, design::Require{.phase_margin = 45});
```

Put right:

```cpp
constexpr auto kPid = design::pid(design::Ultimate{.Ku = 4.0, .Tu = 2.0}, kTs, design::LoopShape{.phase_margin = 45.0});
```

- LoopShape on a measured frequency response knows the plant at the points alone

LoopShape on a measured frequency response knows the plant at the points alone, which is no model for a Require to close the loop on: measure the loop with the law in it, and read its margins with design::margins_from_frf(table).

A Require on LoopShape at a measured frequency response, points of the plant and no model of it.

Refused:

```cpp
constexpr damp::array<FRFPoint<double>, 2> kTable{{{.frequency = 1.0, .magnitude = 1.0, .phase = -100.0, .valid = true}, {.frequency = 2.0, .magnitude = 0.4, .phase = -130.0, .valid = true}}};

constexpr auto kPid = design::pid(kTable, kTs, design::LoopShape{.crossover = 9.0, .phase_margin = 45.0},
                                  design::Require{.phase_margin = 45});
```

Put right:

```cpp
constexpr damp::array<FRFPoint<double>, 2> kTable{{{.frequency = 1.0, .magnitude = 1.0, .phase = -100.0, .valid = true}, {.frequency = 2.0, .magnitude = 0.4, .phase = -130.0, .valid = true}}};

constexpr auto kPid = design::pid(kTable, kTs, design::LoopShape{.crossover = 9.0, .phase_margin = 45.0});
```

- MeasurementFilter puts the filter on the reading in the loop a law is tuned on

MeasurementFilter puts the filter on the reading in the loop a law is tuned on: an option of design::pid, lead, lag, lead_lag, smith_predictor, and loop_margins, not of this design. An estimator reads the raw reading, ahead of a filter that the firmware runs, and a design on a StateSpace takes a continuous filter in its plant, series(plant, filter); loop_margins(plant, res, MeasurementFilter{...}) measures an ADRC behind one (option_of_kinds<the option given, kind::...> names the kinds it takes).

A MeasurementFilter on a design that does not take one, which takes a continuous filter in its plant.

Refused:

```cpp
constexpr auto kKf = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0})});
```

Put right:

```cpp
constexpr auto kKf = design::kalman(*series(kCart, *design::lowpass<1>({.cutoff = 5.0}).tf.to_state_space()), kTs, design::KalmanNoise{.Q = diag(0.1, 0.1, 0.1), .R = 1e-4});
```

- MPCCost weighs every output and input of the plant

MPCCost weighs every output and input of the plant: .Qy NY x NY, .Rdu and .Ru NU x NU, each a Matrix, a floating-point scalar for one, or left out (Qy and Rdu the identity, Ru zero).

An MPCCost not sized to the plant.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{.Qy = diag(1.0, 1.0)});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{.Qy = 1.0});
```

- Name each end, {.lower = {...}, .upper = {...}}: a value without a name does not say which end it is for.

A box given as a number, which would set the lower end alone: the values from 12 up.

Refused:

```cpp
constexpr Bounds<1> kBox{12.0};
```

Put right:

```cpp
constexpr Bounds<1> kBox = Bounds<1>::symmetric(12.0);
```

- Name each end, {.lower = {...}, .upper = {...}}: a value without a name does not say which end it is for.

A limit given as a number, which would set the lower end alone: a command of at least 12.

Refused:

```cpp
constexpr design::ActuatorLimits kLimits{12.0};
```

Put right:

```cpp
constexpr design::ActuatorLimits kLimits{.lower = -12.0, .upper = 12.0};
```

- Name each end, {.lower = {...}, .upper = {...}}: a value without a name does not say which end it is for.

A softness given as a number, which would make the lower end hard and leave the upper one soft.

Refused:

```cpp
constexpr design::StateLimits kLimits{.states = {0}, .lower = -0.4, .upper = 0.4, .softness = 0.0};
```

Put right:

```cpp
constexpr design::StateLimits kLimits{.states = {0}, .lower = -0.4, .upper = 0.4, .softness = {.lower = {0.0}, .upper = {0.0}}};
```

- No steady state holds more outputs than the plant has inputs

No steady state holds more outputs than the plant has inputs: list the ones the target holds, at most one per input, TrackedOutputs{{i, ...}} (y_ref = 0 for a regulator under a MeasuredDisturbance) or a disturbance model's .outputs = {i, ...}; an LQI holds its IntegralAction's .outputs.

A target that holds more outputs than the plant has inputs.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCartBoth, kTs, design::MPCCost{.Qy = diag(1.0, 1.0)}, design::TrackedOutputs{});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCartBoth, kTs, design::MPCCost{.Qy = diag(1.0, 1.0)}, design::TrackedOutputs{0});
```

- ObserverPoles lists one pole per plant state and per state of the disturbance model

ObserverPoles lists one pole per plant state and per state of the disturbance model (the comparison: that count == the poles listed). The delay states of an InputDelay and an OutputDelay take theirs at 0.

ObserverPoles that do not list one pole per state.

Refused:

```cpp
constexpr auto kObserver = design::observer(kCart, kTs, design::ObserverPoles{-20.0});
```

Put right:

```cpp
constexpr auto kObserver = design::observer(kCart, kTs, design::ObserverPoles{-20.0, -25.0});
```

- One derivative filter: DerivativeFilter{.Tf = ...}.

A kind of option given twice, with the kind's message.

Refused:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, kTs, design::DerivativeFilter{.Tf = 0.01}, design::DerivativeFilter{.Tf = 0.02});
```

Put right:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, kTs, design::DerivativeFilter{.Tf = 0.01});
```

- One filter: a KalmanNoise for the Kalman gain, ObserverPoles for a placed one, or an ObserverGain for one given, not two.

Two filter specs of one group.

Refused:

```cpp
constexpr auto kLqg = design::state_feedback(kCart, kTs, kCost, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4}, design::ObserverPoles{-20.0, -25.0});
```

Put right:

```cpp
constexpr auto kLqg = design::state_feedback(kCart, kTs, kCost, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4});
```

- OperatingPoint is an option of design::linearize

OperatingPoint is an option of design::linearize, trim, relay_test, state_feedback, mpc, nmpc, pid, lead, lag, lead_lag, pr, smc, stsmc, adrc, smith_predictor, observer, kalman, mhe, state_feedforward and output_inverse, and of the sampled simulations, not of this design: a composite works about its law's point, and elsewhere the model is in deviations from its point, and so is the law (option_of_kinds<the option given, kind::...> names the kinds it takes).

An OperatingPoint on a composite, whose law has it, and not the message of an ESC, which finds its own (check_siso_options).

Refused:

```cpp
constexpr StateSpace kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 5.0}, kTs);
constexpr auto       kRule = design::LoopShape{.crossover = 4.0};
constexpr auto       kAt = design::OperatingPoint{.x = {2.0}, .u = {2.0}, .y = {2.0}};
constexpr auto kLoop = design::series(design::pid(kLag, kTs, kRule), kSmooth, kAt);
```

Put right:

```cpp
constexpr StateSpace kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 5.0}, kTs);
constexpr auto       kRule = design::LoopShape{.crossover = 4.0};
constexpr auto       kAt = design::OperatingPoint{.x = {2.0}, .u = {2.0}, .y = {2.0}};
constexpr auto kLoop = design::series(design::pid(kLag, kTs, kRule, kAt), kSmooth);
```

- OutputLimits lists the outputs it bounds: .outputs = {i, ...}, at least one; leave it out for none.

An OutputLimits that lists no output.

Refused:

```cpp
constexpr design::OutputLimits<0> kLimits{};
```

Put right:

```cpp
constexpr design::OutputLimits<1> kLimits{.outputs = {0}, .lower = {-1.0}, .upper = {1.0}};
```

- ParameterWalk gives each parameter its walk

ParameterWalk gives each parameter its walk: one entry per parameter, .walk = {q1, q2} or diag(q1, q2) for two, a bare number for one alone.

A walk for one of two parameters.

Refused:

```cpp
constexpr auto                lag = [](const auto& p) { return StateSpace{.A = {{-p[0]}}, .B = {{p[1]}}, .C = {{1.0}}}; };
constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 1e-4};
constexpr auto kFit = design::parameter_estimator(lag, ColVec{1.0, 1.0}, kTs, kNoise, design::ParameterWalk{.walk = 1e-3});
```

Put right:

```cpp
constexpr auto                lag = [](const auto& p) { return StateSpace{.A = {{-p[0]}}, .B = {{p[1]}}, .C = {{1.0}}}; };
constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 1e-4};
constexpr auto kFit = design::parameter_estimator(lag, ColVec{1.0, 1.0}, kTs, kNoise, design::ParameterWalk{.walk = {1e-3, 1e-3}});
```

- PolePlacement and Poles place the poles of the plant without a filter on its reading

PolePlacement and Poles place the poles of the plant without a filter on its reading: tune the loop by LoopShape{...}, which certifies it with the MeasurementFilter, or by SIMC{...} or AMIGO{} on an FOPDT.

A MeasurementFilter beside a pole placement, whose plant has no states for it.

Refused:

```cpp
constexpr auto kPid = design::pid(kCart, kTs, design::PolePlacement{.omega_n = 5.0},
                                  design::MeasurementFilter{design::lowpass<1>({.cutoff = 5.0}, kTs)});
```

Put right:

```cpp
constexpr auto kPid = design::pid(kCart, kTs, design::PolePlacement{.omega_n = 5.0});
```

- Poles lists one pole per plant state and per integrator of an IntegralAction

Poles lists one pole per plant state and per integrator of an IntegralAction (the comparison: that count == the poles listed). An InputDelay's delay states take theirs at 0, and a disturbance model's states none.

Poles that do not list one pole per state.

Refused:

```cpp
constexpr auto kLaw = design::state_feedback(kCart, kTs, design::Poles{-2.0, -3.0, -4.0});
```

Put right:

```cpp
constexpr auto kLaw = design::state_feedback(kCart, kTs, design::Poles{-2.0, -3.0});
```

- Put design::actuator_map last: this law has its actuator's map on it already

Put design::actuator_map last: this law has its actuator's map on it already, so its command is in the actuator's unit. Give the map the law with its filter, its feedforward, or its terms, actuator_map(series(law, filter), ActuatorCurve{...}, ActuatorLimits{...}).

A filter after an actuator's map, where the command is in the actuator's unit (design::detail::has_actuator_map).

Refused:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kZone = design::DeadZone{.lower = -0.2, .upper = 0.2};
constexpr auto kLoop = design::series(design::actuator_map(kPid, kZone), kSmooth);
```

Put right:

```cpp
constexpr auto kPid = design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs);
constexpr auto kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kZone = design::DeadZone{.lower = -0.2, .upper = 0.2};
constexpr auto kLoop = design::actuator_map(design::series(kPid, kSmooth), kZone);
```

- refuse_failed_design

A runtime constant-initialized from a design that failed.

Refused:

```cpp
static constexpr auto kLqr = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = -0.1});
static constinit LQR lqr{kLqr};
```

Put right:

```cpp
static constexpr auto kLqr = design::state_feedback(kCart, kTs, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1});
static constinit LQR lqr{kLqr};
```

- Require checks the margins of a law's loop on the plant it is designed on

Require checks the margins of a law's loop on the plant it is designed on: an option of design::state_feedback, mpc, pid, smith_predictor, lead, lag, lead_lag, and adrc, not of this design. Give it to a composite's own law, and where design::series puts a filter in that loop, give the law's design MeasurementFilter{filter} beside it (option_of_kinds<the option given, kind::...> names the kinds this design takes).

A Require on a composite, which has no plant to check its loop on: it goes to the law's design, with the filter.

Refused:

```cpp
constexpr StateSpace kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 5.0}, kTs);
constexpr auto       kRule = design::LoopShape{.crossover = 4.0};
constexpr auto kPid = design::pid(kLag, kTs, kRule, design::MeasurementFilter{kSmooth});
constexpr auto kLoop = design::series(kPid, kSmooth, design::Require{.phase_margin = 45});
```

Put right:

```cpp
constexpr StateSpace kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 5.0}, kTs);
constexpr auto       kRule = design::LoopShape{.crossover = 4.0};
constexpr auto kPid = design::pid(kLag, kTs, kRule, design::MeasurementFilter{kSmooth}, design::Require{.phase_margin = 45});
constexpr auto kLoop = design::series(kPid, kSmooth);
```

- SigmaPoints is an option of an UnscentedKalmanFilter

SigmaPoints is an option of an UnscentedKalmanFilter, the only filter that draws sigma points, not of this one (option_of_kinds<the option given, kind::...> names the kinds it takes).

The unscented filter's option on an EKF, which draws no sigma points.

Refused:

```cpp
constexpr auto   kModel = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0)}; };
constexpr ColVec kX0{0.1, 0.0};
static constinit ExtendedKalmanFilter ekf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}, design::InitialEstimate{kX0}, design::SigmaPoints{.alpha = 0.5}};
```

Put right:

```cpp
constexpr auto   kModel = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0)}; };
constexpr ColVec kX0{0.1, 0.0};
static constinit UnscentedKalmanFilter ukf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}, design::InitialEstimate{kX0}, design::SigmaPoints{.alpha = 0.5}};
```

- StateLimits on design::state_feedback bounds the reference of one state

StateLimits on design::state_feedback bounds the reference of one state: .states = {i}. For limits on several states use design::mpc.

A StateLimits on two states of an LQ design: an MPC holds several.

Refused:

```cpp
constexpr StateSpace kMass{.A = Matrix{{0.0, 1.0}, {0.0, -0.1}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr double     kTs = 0.01;

constexpr design::StateLimits kLimit{.states = {0, 1}, .lower = {-1.0, -0.5}, .upper = {1.0, 0.5}};
constexpr auto kLaw = design::state_feedback(kMass, kTs, design::LQRCost{.Q = Matrix{{4.0, 0.0}, {0.0, 1.0}}, .R = 1.0}, kLimit);
```

Put right:

```cpp
constexpr StateSpace kMass{.A = Matrix{{0.0, 1.0}, {0.0, -0.1}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr double     kTs = 0.01;

constexpr design::StateLimits kLimit{.states = {1}, .outer = {0}, .lower = {-0.5}, .upper = {0.5}};
constexpr auto kLaw = design::state_feedback(kMass, kTs, design::LQRCost{.Q = Matrix{{4.0, 0.0}, {0.0, 1.0}}, .R = 1.0}, kLimit);
```

- StateLimits on design::state_feedback needs .outer

StateLimits on design::state_feedback needs .outer, the terms of the gain that ask for the state, as an outer loop does: StateLimits{.states = {2}, .outer = {0, 1}, .lower = -0.26, .upper = 0.26}, the plant's states by index, then the integrators.

A StateLimits on an LQ design without its outer terms, as design::mpc takes it.

Refused:

```cpp
constexpr StateSpace kMass{.A = Matrix{{0.0, 1.0}, {0.0, -0.1}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr double     kTs = 0.01;

constexpr design::StateLimits kSpeed{.states = {1}, .lower = {-0.5}, .upper = {0.5}};
constexpr auto kLaw = design::state_feedback(kMass, kTs, design::LQRCost{.Q = Matrix{{4.0, 0.0}, {0.0, 1.0}}, .R = 1.0}, kSpeed);
```

Put right:

```cpp
constexpr StateSpace kMass{.A = Matrix{{0.0, 1.0}, {0.0, -0.1}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr double     kTs = 0.01;

constexpr design::StateLimits kSpeed{.states = {1}, .outer = {0}, .lower = {-0.5}, .upper = {0.5}};
constexpr auto kLaw = design::state_feedback(kMass, kTs, design::LQRCost{.Q = Matrix{{4.0, 0.0}, {0.0, 1.0}}, .R = 1.0}, kSpeed);
```

- StateLimits::outer lists the terms of an LQ gain that ask for the state

StateLimits::outer lists the terms of an LQ gain that ask for the state. An MPC holds the state itself in its plan, and an MHE in its window: leave .outer out.

The outer terms of an LQ law's StateLimits given to an MPC.

Refused:

```cpp
constexpr StateSpace kMass{.A = Matrix{{0.0, 1.0}, {0.0, -0.1}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr double     kTs = 0.1;

constexpr design::StateLimits kSpeed{.states = {1}, .outer = {0, 2}, .lower = {-0.5}, .upper = {0.5}};
constexpr auto kPlan = design::mpc<10, 3>(kMass, kTs, design::MPCCost{}, kSpeed);
```

Put right:

```cpp
constexpr StateSpace kMass{.A = Matrix{{0.0, 1.0}, {0.0, -0.1}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr double     kTs = 0.1;

constexpr design::StateLimits kSpeed{.states = {1}, .lower = {-0.5}, .upper = {0.5}};
constexpr auto kPlan = design::mpc<10, 3>(kMass, kTs, design::MPCCost{}, kSpeed);
```

- TerminalCost::Qy weighs every output of the plant on the last step

TerminalCost::Qy weighs every output of the plant on the last step, NY x NY: a Matrix, or a scalar on one output (left out: MPCCost::Qy).

A TerminalCost not sized to the plant's outputs.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{}, design::TerminalCost{.Qy = diag(2.0, 2.0)});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{}, design::TerminalCost{.Qy = 2.0});
```

- The CoupledLimits given to set_limits has the design's rows

The CoupledLimits given to set_limits has the design's rows: .Eu and .Edu with a column for each input of the plant, and .Ey one for each output.

A CoupledLimits set at run time whose matrix has another number of columns than the plant has inputs.

Refused:

```cpp
constexpr double     kTs = 0.1;
constexpr StateSpace kTank{.A = Matrix{{0.98}}, .B = Matrix{{0.05, 0.05}}, .C = Matrix{{1.0}}, .Ts = kTs};
constexpr auto       kLevel = design::mpc<10, 3>(
    kTank, design::MPCCost{.Qy = 1.0, .Rdu = diag(0.1, 0.1), .Ru = diag(0.01, 0.01)}, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {5.0}});

bool lower_budget(Law<kLevel, float>& law) {
    return law.set_limits(design::CoupledLimits{.Eu = Matrix{{1.0f}}, .upper = {4.0f}});
}
```

Put right:

```cpp
constexpr double     kTs = 0.1;
constexpr StateSpace kTank{.A = Matrix{{0.98}}, .B = Matrix{{0.05, 0.05}}, .C = Matrix{{1.0}}, .Ts = kTs};
constexpr auto       kLevel = design::mpc<10, 3>(
    kTank, design::MPCCost{.Qy = 1.0, .Rdu = diag(0.1, 0.1), .Ru = diag(0.01, 0.01)}, design::CoupledLimits{.Eu = Matrix{{1.0, 1.0}}, .upper = {5.0}});

bool lower_budget(Law<kLevel, float>& law) {
    return law.set_limits(design::CoupledLimits{.Eu = Matrix{{1.0f, 1.0f}}, .upper = {4.0f}});
}
```

- The filter's process noise .Q is NX x NX

The filter's process noise .Q is NX x NX, a row and a column per state of the model, in the model's scalar: {.Q = diag(q1, ..., qNX)}, with .as<float>() on a matrix of doubles for a model in float.

An EKF whose .Q is not sized to its model.

Refused:

```cpp
constexpr auto kModel = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0)}; };
static constinit ExtendedKalmanFilter ekf{kModel, kTs, {.Q = diag(1e-4, 1e-2, 1e-2)}};
```

Put right:

```cpp
constexpr auto kModel = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0)}; };
static constinit ExtendedKalmanFilter ekf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}};
```

- The filter's process noise .Q is NX x NX

The filter's process noise .Q is NX x NX, a row and a column per state of the model, in the model's scalar: {.Q = diag(q1, ..., qNX)}, with .as<float>() on a matrix of doubles for a model in float.

A UKF on a discrete model in float whose .Q is in double.

Refused:

```cpp
constexpr auto kModel = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x(1), u(0)}; };
constexpr auto kQ = diag(1e-4, 1e-2);
static constinit UnscentedKalmanFilter ukf{DiscreteModel{kModel, 0.01F}, {.Q = kQ}};
```

Put right:

```cpp
constexpr auto kModel = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x(1), u(0)}; };
constexpr auto kQ = diag(1e-4, 1e-2);
static constinit UnscentedKalmanFilter ukf{DiscreteModel{kModel, 0.01F}, {.Q = kQ.as<float>()}};
```

- The inner law measures the state about an operating point

The inner law measures the state about an operating point, which does not give its outputs' values there: design the outer law about the point too, on the inner law's closed loop (design::close_loop), which carries it.

An inner law on the measured state about an operating point, under an outer law about none (design::detail::cascade_point_known).

Refused:

```cpp
constexpr design::OperatingPoint kPoint{.x = {2.0, 0.0}, .u = {0.0}, .y = {2.0}};
constexpr auto                   kInner = design::state_feedback(kCart, kTs, kCost, design::IntegralAction{.Q = 10.0}, kPoint);
constexpr StateSpace             kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto kOuter = design::pid(kLag, kTs, design::LoopShape{.crossover = 1.0});
constexpr auto kDrive = design::cascade(kOuter, kInner);
```

Put right:

```cpp
constexpr design::OperatingPoint kPoint{.x = {2.0, 0.0}, .u = {0.0}, .y = {2.0}};
constexpr auto                   kInner = design::state_feedback(kCart, kTs, kCost, design::IntegralAction{.Q = 10.0}, kPoint);
constexpr StateSpace             kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
constexpr auto kOuter = design::pid(kLag, kTs, design::LoopShape{.crossover = 1.0}, design::OperatingPoint{.x = {2.0}, .u = {2.0}, .y = {2.0}});
constexpr auto kDrive = design::cascade(kOuter, kInner);
```

- The inner law reads another number of outputs than the plant has

The inner law reads another number of outputs than the plant has, or than InnerOutputs lists: name them with InnerOutputs{i, ...}, the plant outputs the inner law reads, one per reading.

An inner law that reads fewer outputs than the plant has, without InnerOutputs.

Refused:

```cpp
constexpr auto kInner = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
constexpr auto kLoop = design::close_loop(kCartBoth, kInner);
```

Put right:

```cpp
constexpr auto kInner = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
constexpr auto kLoop = design::close_loop(kCartBoth, kInner, design::InnerOutputs{0});
```

- The inner law was designed about an operating point

The inner law was designed about an operating point, its u_op and y_op, which holds none of the plant's states: give close_loop the linearization of the plant about the same point, which carries them.

A Smith predictor about a point, closed on a plant that does not carry the point.

Refused:

```cpp
constexpr auto kPlant = design::linearize(
    [](const auto& x, const auto& u) { return ColVec{0.25 - x[0] + u[0]}; }, [](const auto& x, const auto&) { return ColVec{2.0 * x[0]}; },
    design::OperatingPoint{.x = ColVec{1.0}, .u = ColVec{0.75}});
constexpr design::InputDelay<5> kDelay{0.05};
constexpr auto                  kInner = design::smith_predictor(
    design::FOPDT{.K = 2.0, .tau = 1.0}, kTs, kDelay, design::SIMC{.tau_c = 0.2}, design::OperatingPoint{.x = {}, .u = {0.75}, .y = {2.0}});
constexpr auto kLoop = design::close_loop(kPlant.to_state_space(), kInner, kDelay);
```

Put right:

```cpp
constexpr auto kPlant = design::linearize(
    [](const auto& x, const auto& u) { return ColVec{0.25 - x[0] + u[0]}; }, [](const auto& x, const auto&) { return ColVec{2.0 * x[0]}; },
    design::OperatingPoint{.x = ColVec{1.0}, .u = ColVec{0.75}});
constexpr design::InputDelay<5> kDelay{0.05};
constexpr auto                  kInner = design::smith_predictor(
    design::FOPDT{.K = 2.0, .tau = 1.0}, kTs, kDelay, design::SIMC{.tau_c = 0.2}, design::OperatingPoint{.x = {}, .u = {0.75}, .y = {2.0}});
constexpr auto kLoop = design::close_loop(kPlant, kInner, kDelay);
static_assert(kLoop.success);
```

- the inverse kinematics of a path planner returns a kinematics::JointSolution<NJoints

the inverse kinematics of a path planner returns a kinematics::JointSolution<NJoints, T>, one value for each joint of the JointLimits and whether they answer it: every inverse() in damp/kinematics/ does, and your own returns {.values = {...}, .status = kinematics::SolutionStatus::ok}

An inverse kinematics that returns bare joint values, with no status.

Refused:

```cpp
constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr design::JointLimits            kJoints{.velocity = 1.0, .acceleration = 4.0};

constexpr auto kIk = [](const Vec3<double>& p) { return damp::array<double, 1>{p[0]}; };
constexpr auto kMove = design::topp<8>(kPath, kIk, kPath.length(), kJoints);
```

Put right:

```cpp
constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr design::JointLimits            kJoints{.velocity = 1.0, .acceleration = 4.0};

constexpr auto kIk = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{.values = {p[0]}, .status = kinematics::SolutionStatus::ok}; };
constexpr auto kMove = design::topp<8>(kPath, kIk, kPath.length(), kJoints);
```

- The noise, after the plant (and Ts), names its type

The noise, after the plant (and Ts), names its type: design::kalman(plant, kTs, KalmanNoise{.Q = ..., .R = ...}, opts...), design::mhe<NH>(plant, kTs, KalmanNoise{...}, opts...), design::parameter_estimator(model, nominal, kTs, KalmanNoise{...}, opts...). Bare braces name none (option_of_kinds<the argument given, kind::KalmanNoise>).

Bare braces in design::kalman's noise slot.

Refused:

```cpp
constexpr auto kKalman = design::kalman(kCart, kTs, {.Q = diag(0.1, 0.1), .R = 1e-4});
```

Put right:

```cpp
constexpr auto kKalman = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.1, 0.1), .R = 1e-4});
```

- The point is the loop's input and output

The point is the loop's input and output, and a deviation model does not say its y: give .y, OperatingPoint{.x = {}, .u = {u_op}, .y = {y_op}}.

A spec-designed law about an operating point given its u alone: with no model to give y there, the point needs its .y.

Refused:

```cpp
constexpr design::OperatingPoint kPoint{.x = {}, .u = {0.4}};
constexpr auto kRes = design::lead({.phase_boost = 45.0, .crossover = 20.0}, kTs, kPoint);
static_assert(kRes.Ts >= 0.0);
```

Put right:

```cpp
constexpr design::OperatingPoint kPoint{.x = {}, .u = {0.4}, .y = {48.0}};
constexpr auto kRes = design::lead({.phase_boost = 45.0, .crossover = 20.0}, kTs, kPoint);
static_assert(kRes.Ts >= 0.0);
```

- The sample time is missing: Ts, in seconds

The sample time is missing: Ts, in seconds, is the second argument, after the spec or the plant: design::fn(spec, kTs, opts...), design::fn(plant, kTs, spec, opts...).

A filter design that takes no options, without its Ts.

Refused:

```cpp
constexpr auto kPeak = design::peaking({.frequency = 10.0, .gain_db = 6.0, .Q = 1.0});
```

Put right:

```cpp
constexpr auto kPeak = design::peaking({.frequency = 10.0, .gain_db = 6.0, .Q = 1.0}, kTs);
```

- The sample time is missing: Ts, in seconds

The sample time is missing: Ts, in seconds, is the second argument, after the spec or the plant: design::fn(spec, kTs, opts...), design::fn(plant, kTs, spec, opts...).

A PID's own gains without their Ts, an option after them.

Refused:

```cpp
constexpr design::ActuatorLimits kLimits{.lower = {-1.0}, .upper = {1.0}};
constexpr auto kPid = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, kLimits);
```

Put right:

```cpp
constexpr design::ActuatorLimits kLimits{.lower = {-1.0}, .upper = {1.0}};
constexpr auto kPid = design::pid(design::Parallel{.Kp = 4.0, .Ki = 8.0}, kTs, kLimits);
```

- The sample time is missing: Ts, in seconds

The sample time is missing: Ts, in seconds, is the second argument, after the spec or the plant: design::fn(spec, kTs, opts...), design::fn(plant, kTs, spec, opts...).

A PID tuned on an FOPDT without its Ts.

Refused:

```cpp
constexpr design::FOPDT kModel{.K = 2.5, .L = 0.4, .tau = 3.0};
constexpr auto kPid = design::pid(kModel, design::SIMC{.tau_c = 0.4});
```

Put right:

```cpp
constexpr design::FOPDT kModel{.K = 2.5, .L = 0.4, .tau = 3.0};
constexpr auto kPid = design::pid(kModel, kTs, design::SIMC{.tau_c = 0.4});
```

- The sample time is missing: Ts, in seconds

The sample time is missing: Ts, in seconds, is the second argument, after the spec or the plant: design::fn(spec, kTs, opts...), design::fn(plant, kTs, spec, opts...).

An ADRC on a plant without its Ts.

Refused:

```cpp
constexpr auto kAdrc = design::adrc(kCart, design::ADRCSpec{.bandwidth = 10.0, .observer_bandwidth = 40.0});
```

Put right:

```cpp
constexpr auto kAdrc = design::adrc(kCart, kTs, design::ADRCSpec{.bandwidth = 10.0, .observer_bandwidth = 40.0});
```

- The sample time is missing: Ts, in seconds

The sample time is missing: Ts, in seconds, is the second argument, after the spec or the plant: design::fn(spec, kTs, opts...), design::fn(plant, kTs, spec, opts...).

A Smith predictor without its Ts, the delay where Ts goes.

Refused:

```cpp
constexpr design::FOPDT kLag{.K = 2.5, .L = 0.0, .tau = 3.0};
constexpr auto kSmith = design::smith_predictor(kLag, design::InputDelay<2>{0.02});
```

Put right:

```cpp
constexpr design::FOPDT kLag{.K = 2.5, .L = 0.0, .tau = 3.0};
constexpr auto kSmith = design::smith_predictor(kLag, kTs, design::InputDelay<2>{0.02});
```

- The sample time is missing: Ts, in seconds

The sample time is missing: Ts, in seconds, is the second argument, after the spec or the plant: design::fn(spec, kTs, opts...), design::fn(plant, kTs, spec, opts...).

A spec-first design without its Ts, its spec in braces, an option after it.

Refused:

```cpp
constexpr auto kPr = design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 3.0}, design::AntiWindup{.tracking_time = 0.1});
```

Put right:

```cpp
constexpr auto kPr = design::pr({.Kp = 1.0, .Ki = 200.0, .frequency = 50.0, .bandwidth = 3.0}, kTs, design::AntiWindup{.tracking_time = 0.1});
```

- The spec given twice: LQRCost{...}, BrysonWeights{...}

The spec given twice: LQRCost{...}, BrysonWeights{...}, Poles{...} or Gain{.K = ...} is the one argument after the plant (and Ts), state_feedback(plant, [Ts,] spec, opts...), never an option.

A second gain spec among the options.

Refused:

```cpp
constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost, design::Poles{-2.0, -3.0});
```

Put right:

```cpp
constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);
```

- The tick of a nonlinear MPC calls the model in its own scalar

The tick of a nonlinear MPC calls the model in its own scalar: write its call operator as a template, template<typename T> constexpr ColVec<NX, T> operator()(const ColVec<NX, T>& x, const ColVec<NU, T>& u) const, or give the model an as<U>().

A nonlinear MPC deployed in float on a model that takes double alone.

Refused:

```cpp
struct Lever {
    constexpr ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& u) const {
        return {x[1], damp::sin(x[0]) + u[0]};
    }
};

constexpr auto kRes = design::nmpc<10>(Lever{}, 0.05, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1}, design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0});

Law<kRes, float> law;
```

Put right:

```cpp
struct Lever {
    template<typename T>
    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        return {x[1], damp::sin(x[0]) + u[0]};
    }
};

constexpr auto kRes = design::nmpc<10>(Lever{}, 0.05, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1}, design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0});

Law<kRes, float> law;
```

- This design takes no options: option_of_kinds<the option given> names no kind after it.

An option given to a design that takes none.

Refused:

```cpp
/** @brief An option of a kind no design takes. */
struct Unknown {
    using option_kind = struct UnknownKind;
};

constexpr auto kEso = design::eso(kCart, kTs, design::ESOSpec{.bandwidth = 40.0, .b0 = 1.0},
                                  Unknown{});
```

Put right:

```cpp
/** @brief An option of a kind no design takes. */
struct Unknown {
    using option_kind = struct UnknownKind;
};

constexpr auto kEso = design::eso(kCart, kTs, design::ESOSpec{.bandwidth = 40.0, .b0 = 1.0});
```

- This field's type comes from its value, and bare braces carry none

This field's type comes from its value, and bare braces carry none: write the weight as a scalar or a Matrix (80.0, diag(1.0, 2.0), Matrix<2, 2>{...}). On an MPCCost, write {} for a weight left out ahead of one given: MPCCost{.Qy = {}, .Rdu = 0.1}.

An MPCCost's weight given after one left out: the fields' types are deduced in order.

Refused:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{.Rdu = 0.1});
```

Put right:

```cpp
constexpr auto kMpc = design::mpc<10, 5>(kCart, kTs, design::MPCCost{.Qy = {}, .Rdu = 0.1});
```

- This is Law<kRes, T>::Tunable, on the design's structure

This is Law<kRes, T>::Tunable, on the design's structure: retune it with set_gains and set_limits (an MPC's filter through its estimator), which keep it. A member a redesign assigns, or one that needs a term, a nonzero or a limit the design does not have, is Law<kRes, T>::Dense law{kRes.as<T>()};

A redesign assigned to a Law's ::Tunable, which retunes in place.

Refused:

```cpp
static constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);

void retune() {
    static constinit Law<kLqr, float>::Tunable lqr;
    lqr = kLqr.as<float>();
}
```

Put right:

```cpp
static constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);

void retune() {
    static constinit Law<kLqr, float>::Tunable lqr;
    lqr.set_gains(kLqr.as<float>());
}
```

- This law has no place for a limit of this kind

This law has no place for a limit of this kind: its design left the option out, so its Law and ::Tunable hold none, or the law has no such term (a P's integral). Give the limit in the design call, or run the ::Dense, which holds the limits that a design leaves out. An MPC's and an MHE's ::Dense holds those on u and on the disturbance alone: give its limit on a rate, an output, a state, or a combination in the design call, its ends left out where they are set later.

A limit set at run time on a ::Tunable whose design left it out, so it has no RAM for one.

Refused:

```cpp
constexpr double kTs = 0.01;
constexpr auto   kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::ActuatorLimits{.lower = -1.0, .upper = 1.0});

bool slow_down(Law<kSpeed, float>::Tunable& law) {
    return law.set_limits(design::ActuatorRateLimits{.lower = -20.0f, .upper = 20.0f});
}
```

Put right:

```cpp
constexpr double kTs = 0.01;
constexpr auto   kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::ActuatorLimits{.lower = -1.0, .upper = 1.0});

bool slow_down(Law<kSpeed, float>::Tunable& law) {
    return law.set_limits(design::ActuatorLimits{.lower = -0.5f, .upper = 0.5f});
}
```

- This law has one input: IntegralLimits{.lower = lo, .upper = hi}, one entry at each end.

IntegralLimits on two inputs, on a PID, which has one.

Refused:

```cpp
constexpr auto kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::IntegralLimits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}});
```

Put right:

```cpp
constexpr auto kSpeed = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::IntegralLimits{.lower = -1.0, .upper = 1.0});
```

- This law has several channels, and this is a part for one

This law has several channels, and this is a part for one: give a part for each, in the channels' order, design::per_channel(a, b), with design::Through{} for a channel that is left as it is. design::series and design::actuator_map take one for each command, and design::prefilter one for each reference.

One curve on a law with two commands (design::detail::check_actuators).

Refused:

```cpp
constexpr StateSpace       kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto             kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr design::DeadZone kZone{.lower = -0.2, .upper = 0.2};
constexpr auto kLoop = design::actuator_map(kLaw, kZone);
```

Put right:

```cpp
constexpr StateSpace       kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto             kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr design::DeadZone kZone{.lower = -0.2, .upper = 0.2};
constexpr auto kLoop = design::actuator_map(kLaw, design::per_channel(kZone, kZone));
```

- This law has several channels, and this is a part for one

This law has several channels, and this is a part for one: give a part for each, in the channels' order, design::per_channel(a, b), with design::Through{} for a channel that is left as it is. design::series and design::actuator_map take one for each command, and design::prefilter one for each reference.

One filter on a law with two commands (design::detail::check_channels).

Refused:

```cpp
constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kLoop = design::series(kLaw, kSmooth);
```

Put right:

```cpp
constexpr StateSpace kAxes{.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kLaw = design::state_feedback(kAxes, kTs, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(1.0, 1.0)}, design::TrackedOutputs{});
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 2.0}, kTs);
constexpr auto kLoop = design::series(kLaw, design::per_channel(kSmooth, design::Through{}));
```

- This law holds the measured disturbance d over the horizon

This law holds the measured disturbance d over the horizon: to give it a value for each period, add design::DisturbancePreview{} to the design's options.

A preview of d on an MPC designed without a DisturbancePreview.

Refused:

```cpp
constexpr design::MeasuredDisturbance kLoad{.Bd = Matrix{{0.0}, {0.5}}};

constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, kLoad);

inline float tick(const damp::array<ColVec<1, float>, 8>& d_ahead, const ColVec<2, float>& x) {
    static constinit Law<kMpc, float> law;
    return law.step(d_ahead, x);
}
```

Put right:

```cpp
constexpr design::MeasuredDisturbance kLoad{.Bd = Matrix{{0.0}, {0.5}}};

constexpr auto kMpc = design::mpc<8, 3>(kCart, kTs, design::MPCCost{}, kLoad, design::DisturbancePreview{});

inline float tick(const damp::array<ColVec<1, float>, 8>& d_ahead, const ColVec<2, float>& x) {
    static constinit Law<kMpc, float> law;
    return law.step(d_ahead, x);
}
```

- This Law<kRes, T> holds its gains and limits as constants of the type

This Law<kRes, T> holds its gains and limits as constants of the type, so there is nothing to replace. Law<kRes, T>::Tunable holds them as members and retunes them with set_gains and set_limits (an MPC's filter through its estimator); a member a redesign assigns is Law<kRes, T>::Dense law{kRes.as<T>()};

A redesign assigned to a Law of constants.

Refused:

```cpp
static constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);

void retune() {
    static constinit Law<kLqr, float> lqr;
    lqr = kLqr.as<float>();
    static_cast<void>(lqr);
}
```

Put right:

```cpp
static constexpr auto kLqr = design::state_feedback(kCart, kTs, kCost);

void retune() {
    static constinit Law<kLqr, float> lqr;
    static constinit Law<kLqr, float>::Tunable tunable;
    tunable.set_gains(kLqr.as<float>());
    static_cast<void>(lqr);
}
```

- VelocityLimit, AccelerationLimit, DecelerationLimit

VelocityLimit, AccelerationLimit, DecelerationLimit, and JerkLimit are options of design::trajectory, of design::cartesian_move, whose tool they limit, and of a JerkLimitedAxis, not of this design. The joints of a path take JointLimits{.velocity = {...}, .acceleration = {...}} (option_of_kinds<the option given, kind::...> names the kinds it takes).

A tool's speed limit on design::topp, which limits the joints alone.

Refused:

```cpp
using namespace damp::design;

constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr JointLimits                    kJoints{.velocity = 1.0, .acceleration = 4.0};

constexpr auto kIk = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{.values = {p[0]}, .status = kinematics::SolutionStatus::ok}; };

constexpr auto kMove = topp<8>(kPath, kIk, kPath.length(), kJoints, VelocityLimit{0.5});
```

Put right:

```cpp
using namespace damp::design;

constexpr trajectory::LinearPath<double> kPath{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
constexpr JointLimits                    kJoints{.velocity = 1.0, .acceleration = 4.0};

constexpr auto kIk = [](const Vec3<double>& p) { return kinematics::JointSolution<1, double>{.values = {p[0]}, .status = kinematics::SolutionStatus::ok}; };

constexpr auto kMove = topp<8>(kPath, kIk, kPath.length(), kJoints);
```

- Waypoints, CornerRadius, SnapLimit, and Times are options of design::trajectory

Waypoints, CornerRadius, SnapLimit, and Times are options of design::trajectory, not of this design, and a StartBoundary and an EndBoundary are its first two arguments: design::trajectory(StartBoundary{...}, EndBoundary{...}, opts...) (option_of_kinds<the option given, kind::...> names the kinds it takes).

A move's option on another design.

Refused:

```cpp
constexpr StateSpace          kCart{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::KalmanNoise kNoise{.Q = diag(0.1, 0.1), .R = 1e-4};

constexpr auto kObs = design::kalman(kCart, 0.01, kNoise, design::SnapLimit{1.0});
```

Put right:

```cpp
constexpr StateSpace          kCart{.A = Matrix{{0.0, 1.0}, {0.0, -0.5}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::KalmanNoise kNoise{.Q = diag(0.1, 0.1), .R = 1e-4};

constexpr auto kObs = design::kalman(kCart, 0.01, kNoise);
```

- What follows a filter's model and noise are options

What follows a filter's model and noise are options, in any order, and each names what it is: design::InitialEstimate{x0} for the estimate it starts from, design::InitialCovariance{.P0 = P0} for its covariance, and on an UnscentedKalmanFilter design::SigmaPoints{.alpha = ...}.

An EKF's start given as a bare ColVec, by position.

Refused:

```cpp
constexpr auto   kModel = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0)}; };
constexpr ColVec kX0{0.1, 0.0};
static constinit ExtendedKalmanFilter ekf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}, kX0};
```

Put right:

```cpp
constexpr auto   kModel = [](const ColVec<2>& x, const ColVec<1>& u) { return ColVec{x(1), u(0)}; };
constexpr ColVec kX0{0.1, 0.0};
static constinit ExtendedKalmanFilter ekf{kModel, kTs, {.Q = diag(1e-4, 1e-2)}, design::InitialEstimate{kX0}};
```
