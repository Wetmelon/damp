# design::parameter_estimator

Estimates a plant's masses, frictions, and other physical parameters while its loop runs, and the plant's state with them.

Header <damp/identification/parameter_estimator.hpp>, Category Adaptive control

## Overview

You give the function that makes the plant's model from the parameters, the one that a `design::adaptive` law makes its design on, so that the estimator and the law cannot disagree about what a parameter means. You write no Jacobian. It takes any number of states, inputs, outputs, and parameters.

## Example

```cpp
constexpr double kTs = 0.01; // [s]
// p = [mass, friction], the force to the position, in the scalar of p
constexpr auto cart = [](const auto& p) {
    using T = damp::remove_cvref_t<decltype(p)>::value_type;
    return StateSpace<2, 1, 1, T>{.A = {{T{0}, T{1}}, {T{0}, -p[1] / p[0]}}, .B = {{T{0}}, {T{1} / p[0]}}, .C = {{T{1}, T{0}}}};
};
constexpr ColVec kNominal{1.0, 0.5}; // [kg, N·s/m]

static constexpr auto kLoop = design::adaptive(kNominal, [](const auto& p) { return my_design(cart(p)); });
static constexpr auto kFit = design::parameter_estimator(cart, kNominal, kTs, design::KalmanNoise{.Q = diag(0.0, 1e-3), .R = 1e-8},
                                                         design::ParameterWalk{.walk = {1e-2, 1e-3}},
                                                         design::ParameterLimits{.lower = {0.2, 0.0}, .upper = {10.0, 5.0}});
static constinit Law<kLoop, float> law;
static constinit Law<kFit, float>  fit;
// settled for 0.2 s, 10 % off the parameters that the law is designed on, and known to 12 %
constexpr AdaptationGateSpec kWhen{.size = {1.0, 1.0}, .min_confidence = 0.4, .settled_count = 20, .worthwhile_share = 0.1};
static constinit AdaptationGate<2, float> gate{kWhen, kNominal};

float tick(float r, float y) {
    fit.update(y);
    if (gate.evaluate(fit.valid(), fit.confidence(), fit.parameters()).allow_update) {
        if (!law.set_plant(gate.accepted_parameters())) { } // refused: the last design runs on
    }
    const float u = law.step(r, y);
    fit.predict(u);
    return u;
}
```

## Description

- `design::parameter_estimator(model, nominal, Ts, noise, opts...);`: Designs an estimator of a plant's physical parameters, such as a mass and a friction, that runs beside its loop on the inputs and the readings.

```cpp
template<typename F, size_t NP, typename T, typename Noise, typename... Opts>
    requires damp::floating_point<T>
constexpr auto design::parameter_estimator(const F& model,
                                           const ColVec<NP, T>& nominal,
                                           T Ts,
                                           const Noise& noise = Noise{},
                                           const Opts&... opts);
```

The plant has to move for its parameters to show. A mass shows where the force changes, and a friction where the speed does. At rest nothing shows them. The estimate can then drift inside its limits, above all where the command feeds the readings' noise back and `.Q` is larger than the noise that is there, while its covariance grows with the walk and `confidence()` falls. An `AdaptationGate` keeps such an estimate out of the law by its `.min_confidence`. After a rest, or after a step of a parameter, the estimate takes a moment to arrive while `confidence()` already rises, so give the gate a `.settled_count` too. Two parameters that enter the model only as a ratio, such as a motor's constant and its inertia, are never told apart: estimate the ratio.

What the model leaves out goes into the parameters: a slope or a dry friction reads as mass, and no less confidently than the right mass would. An `InputDisturbance{.walk = q}` estimates such a load beside them, a force d that adds to u, and `disturbance_estimate()` reads it. The law keeps the plain model, as its integrator takes the load up. `examples/control/adaptive_cart/` does it on a cart whose mass triples.

The model is linear in x at each θ. For one that is not, write an `ExtendedKalmanFilter` on your own [x; θ], as `examples/estimation/joint_inertia/` does.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `model` | `F` | The function from the parameters to the plant: it takes a `ColVec<NP, T>` and returns a continuous `StateSpace` in the same T. It is a lambda without a capture, or another function object that holds nothing. |
| `nominal` | `ColVec<NP, T>` | The parameters that it starts from, in the units that the function takes, NP entries. Their sizes also scale the default covariance, the steps of the differences, and `confidence()`. |
| `Ts` | `T` | The period between ticks [s]. |
| `noise` | `KalmanNoise` | The plant's noise, a `KalmanNoise` as `design::kalman` takes one: `.Q` a density on ẋ, or on the inputs of the model's G at the nominal parameters, and `.R` each reading's variance. |
| `opts` | `Opts...` | Trailing options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimator

- `ParameterWalk`: Says how fast each estimated parameter may drift, as the density of a random walk.

#### On design::parameter_estimator

How fast each parameter drifts. Left out, they are taken as constant: the estimator identifies them once, and then follows a change ever more slowly.

Read more about ParameterWalk →

- `InitialEstimate`: Starts a recursive estimator from the estimate given, one entry per state or parameter.

#### On design::parameter_estimator

The plant's state that the estimate starts from, NX entries, or NX + ND with d̂₀ last (left out, 0). The parameters start from `nominal`.

Read more about InitialEstimate →

- `InitialCovariance`: Starts a recursive Kalman filter, or a moving-horizon estimator, from the error covariance given.

#### On design::parameter_estimator

The covariance of the start's error on [x; d; θ], NX + ND + NP rows, or NX + NP without a disturbance model. Left out, it is 1 on each state and on each disturbance, and a 1σ of half of its nominal value on each parameter. A nominal of 0 has no size, so it needs one.

Read more about InitialCovariance →

### Disturbance model (pick one)

`InputDisturbance`, `OutputDisturbance`, and `PlantDisturbance`: the filter estimates [x; d; θ], with the disturbances d between the plant's state and the parameters. Where d enters comes from your function at each θ, so an `InputDisturbance` is a force on whatever mass the estimate has. The `walk`, a density in (units of d)²/s, says how fast d may move. Keep it as small as the load allows: at a steady speed a load and a viscous friction look alike, and a d that may move fast takes the friction's share. The readings must detect d, so ND ≤ NY, else it does not compile.

- `InputDisturbance`: Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking.
Read more about InputDisturbance →

- `OutputDisturbance`: Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings.
Read more about OutputDisturbance →

- `PlantDisturbance`: Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H.
Read more about PlantDisturbance →

- `CustomDisturbance`: Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements).

#### On design::parameter_estimator

Does not compile here, as its B_d would not move with the parameters. Name the channel as the model's G and H in your function, and give a `PlantDisturbance`.

Read more about CustomDisturbance →

### Limits

- `ParameterLimits`: Keeps an estimator's parameters θ inside bounds, one pair per parameter, after each update.

#### On design::parameter_estimator

The box that θ is clamped into after each reading taken, and at the start. Keep a parameter that the model divides by above 0, such as a mass.

Read more about ParameterLimits →

- `DisturbanceLimits`: Bounds the disturbance estimate d̂, per disturbance state, in d's units.

#### On design::parameter_estimator

The box that d̂ is clamped into after each reading taken, and at the start.

Read more about DisturbanceLimits →

## Output arguments

The design (`ParameterEstimatorResult`), whose `model(p)` is the plant at the parameters p.

| Member | Meaning |
| --- | --- |
| `x0` | The estimate it starts from: the plant's state, the disturbances, then the nominal parameters inside their limits. |
| `P0` | The covariance of its error. |
| `Q` | The process noise, a density: the plant's, the disturbances' walk, then the parameters'. |
| `R` | Each reading's covariance. |
| `size` | The size of each parameter, which the steps of the differences and `confidence()` are scaled to. |
| `leak` | [1/s] What holds each parameter's variance under its prior. |
| `limits` | The boxes on θ (from `ParameterLimits`) and on d̂ (from `DisturbanceLimits`), unbounded if omitted. |
| `Ts` | [s] The period between ticks. |
| `success` | status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |

#### Functions

- `as<U>();`: Returns the same design in another scalar; refused with `bad_weights` where a covariance does not factor in it.

```cpp
template<typename U>
constexpr ParameterEstimatorResult<damp::remove_const_t<U>, NP, F> as() const;
```

- `model(theta);`: Returns the plant at the parameters `theta`, in any scalar the function takes: your model function's, without a disturbance model's states.

```cpp
template<typename U>
static constexpr auto model(const ColVec<NP, U>& theta);
```

The result runs as `PlantParameterEstimator`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_sample_time` | `Ts` is not finite and positive, the function returns a discrete model, or a pole at the nominal parameters is faster than 2.5/Ts, which the filter's RK4 step does not follow. |
| `invalid_parameter` | A nominal parameter is not finite, or is 0 without an `InitialCovariance` that gives its 1σ, a `ParameterLimits` or a `DisturbanceLimits` is not a box, an `InitialEstimate` entry is not finite, or an `InitialCovariance` is not positive semidefinite and finite. |
| `non_finite_model` | The model at the nominal parameters has an entry that is not finite. |
| `bad_weights` | `.Q`, `.R`, or the parameters' walk is not positive semidefinite and finite, or a disturbance model's `walk` is not positive definite. |
| `not_detectable` | The readings do not tell the disturbance from the plant's state at the nominal parameters, such as an `OutputDisturbance` on a position that integrates. |

## Algorithm

An `ExtendedKalmanFilter` runs on $z = [x; \theta]$ with

$$
\dot x = A(\theta) x + B(\theta) u, \qquad \dot \theta = w_\theta, \qquad y = C(\theta) x + D(\theta) u .
$$

Its Jacobian takes A(θ) and C(θ) from your function, and the derivatives by θ from central differences with a step of ∛ε of each parameter, about 0.5 % in float. A parameter of any size is then differenced as well as one near 1.

With a disturbance model x is [x; d] there, with $\dot d = w_d$, and d enters through $B_d(\theta)$ and $C_d(\theta)$: B and D of your function's model for an `InputDisturbance`.

With a walk q, the variance of a parameter that nothing excites grows toward its prior and stops there, $\dot P = q\,(1 - P/P_0)$, as RLS caps its covariance. A walk alone would grow it for as long as the plant rests, and the first motion would then throw the estimate.

## Compare with MATLAB®

Compare with MATLAB®'s Extended Kalman Filter block with the parameters among its states, whose model and Jacobian you write. Its Recursive Polynomial Model Estimator fits a black-box model instead, whose coefficients are no physical parameters.

## References

- "Optimal State Estimation" (Simon, 2006), §13.4 (parameter estimation)
- "Asymptotic behavior of the extended Kalman filter as a parameter estimator for linear systems" (Ljung, 1979), IEEE Transactions on Automatic Control 24(1)

## Examples

adaptive_cart

Cart that picks up a payload — an LQGI that designs itself again on the mass and the friction that an estimator finds beside it
