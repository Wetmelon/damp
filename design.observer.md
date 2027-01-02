# design::observer

Designs a state observer, which estimates a plant's states from its readings with a constant gain.

Header <damp/estimation/observer.hpp>, Category Kalman filters and observers

## Overview

The filter is a `FixedGainObserver` on the model that the plant and the options build. One call designs it for every kind of gain. The gain spec is the argument after the plant, and its type says which kind it is. `design::kalman` is this call for a noise, under the name you would search for. The result is the `ObserverResult` of the spec's kind, and `FixedGainObserver obs{res}` or `Law<kRes, T>` deploys any of them. Only the Kalman kind also deploys as the recursive `KalmanFilter` (`Law<kRes, T>::Recursive`), since a placed or given gain has no noise to propagate.

## Example

```cpp
// A mass on a spring, its position read: x = [position, speed], u = force per unit mass
constexpr double     kTs = 0.01;
constexpr StateSpace kPlant{.A = Matrix{{0.0, 1.0}, {-4.0, -0.4}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
// The error poles in rad/s: one per state, then one for the load that an InputDisturbance adds to u
constexpr auto kRes = design::observer(
    kPlant, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::InputDisturbance{});

static constinit FixedGainObserver obs{kRes.as<float>()}; // a failed design does not compile

// Each tick: correct with the reading, cancel the load the estimate holds, then predict with the command
float tick(float position, float u_nominal) {
    obs.update(ColVec{position});
    const float u = u_nominal - obs.disturbance_estimate();
    obs.predict(ColVec{u});
    return u;
}

// The same form takes the delays: the force 22 ms late, or the reading 4 ms late
constexpr auto kDriven = design::observer(
    kPlant, kTs, design::ObserverPoles{-30.0, -35.0}, design::InputDelay<3>{0.022});

constexpr auto kLate = design::observer(kPlant, kTs, design::ObserverPoles{-30.0, -35.0}, design::OutputDelay{0.004});
```

## Description

- `design::observer(sys, [Ts,] spec, opts...);`: Designs the filter for a continuous plant sampled at Ts, its gain the Kalman gain of a noise density, placed at s-plane poles, or given.

```cpp
template<PlantModel P, typename Spec, typename... Opts>
constexpr auto design::observer(const P& sys,
                                auto Ts,
                                const Spec& spec = Spec{},
                                const Opts&... opts);

template<PlantModel P, typename Spec, typename... Opts>
    requires(!damp::is_arithmetic_v<Spec>)
constexpr auto design::observer(const P& sys, const Spec& spec = Spec{}, const Opts&... opts);
```

The plant is discretized by ZOH at Ts, with its delays when the options hold them, and the filter is designed on that model as `observer(sys, spec, opts…)` designs it. The spec is read in continuous time:

- The process noise of a `KalmanNoise` is a density, which the design integrates over the period (Van Loan). Its R is the covariance of each sample's readings, used as it is (see `design::kalman(plant, Ts, …)`).

- `ObserverPoles` and `ObserverJordanPoles` are in rad/s, mapped to $z = e^{s T_s}$, so the same poles give the same error dynamics at any rate.

- An `ObserverGain` is the exception: its M is the gain on the sampled model.

The options are the discrete form's and mean the same, and this form also takes the delays.

#### Without `Ts`

Designs the filter on a discrete plant, its gain the steady-state Kalman gain of a noise, placed at z-plane error poles, or given.

The spec is one of four. Each takes any scalar, converted to the plant's, and is sized to the plant and the options. Another size does not compile, and neither do bare braces:

- `KalmanNoise{.Q, .R}`: the steady-state Kalman gain. The result is the `KalmanResult`, with Q, R, and P∞. See `design::kalman` for the filter DARE and the noise.

- `ObserverPoles{p, …}`: the gain that places the error poles eig((I − M·C)·A), one per plant state and per state of the disturbance model. Real entries convert, and complex ones come in adjacent conjugate pairs.

- `ObserverJordanPoles{.blocks, …}`: the same poles as Jordan blocks, with a structure you choose and a choice of what the freedom of several readings is spent on.

- `ObserverGain{.M = M}`: the gain you give, one row per state of the filter's model and one column per reading. The design checks that its error dynamics are Schur stable.

The filter is the current estimator, $\hat x[k|k] = \hat x[k|k-1] + M(y - C\hat x[k|k-1] - D u)$. Its error after an update is $e[k|k] = (I - M C) A\, e[k-1|k-1]$. The poles of that error, which are also those of the predictor error A − L·C with L = A·M, are the result's `e` for every kind.

This form takes a discrete plant (Ts > 0), and the poles in the z-plane. A gain spec among the trailing options does not compile. A refused design has the status of the first check that fails, in this order: a pole that is not finite, the plant's sample time, the model's entries, then the spec's own checks.

The plant is a `StateSpace` or a linearization, the result of `design::linearize`, which carries its operating point. A design about a point, the linearization's or an `OperatingPoint` option's, keeps it as the result's `operating_point`. Its runtime takes absolute readings and inputs and reports an absolute estimate (`FixedGainObserver`). A linearization that failed is refused with its own status.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `sys` | `P` | Without `Ts`: The discrete plant, a `StateSpace` or a linearization that carries its operating point. With `Ts`: The continuous plant, a `StateSpace` or a linearization that carries its operating point. |
| `Ts` | the plant's scalar | The filter's sample period [s], finite and positive. |
| `spec` | `KalmanNoise`, `ObserverPoles`, `ObserverJordanPoles`, or `ObserverGain` | Without `Ts`: The gain spec, sized to the plant and the options: a `KalmanNoise` (Q the process covariance per step), `ObserverPoles` or `ObserverJordanPoles` in the z-plane, or an `ObserverGain`. With `Ts`: The gain spec, sized to the plant and the options: a `KalmanNoise` (Q the process-noise density, R the covariance of each sample's readings), `ObserverPoles` or `ObserverJordanPoles` in rad/s, or an `ObserverGain` on the sampled model. |
| `opts` | `Opts...` | The options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimator

- `InitialEstimate`: Starts a recursive estimator from the estimate given, one entry per state or parameter.

#### On design::observer

x̂₀ of the runtime, as its `reset(x0)` takes it: one entry per state of the model before the disturbance (the plant's, an `InputDelay`'s delay states, and an `OutputDelay`'s late readings), or one per state with d̂₀ last.

Read more about InitialEstimate →

- `InitialCovariance`: Starts a recursive Kalman filter, or a moving-horizon estimator, from the error covariance given.

#### On design::observer

With a `KalmanNoise` only, P₀ of the recursive `KalmanFilter` in place of P. A gain placed or given has no covariance, and it does not compile.

Read more about InitialCovariance →

### Disturbance model (pick one)

Without `Ts`: The filter estimates [x; d], with ND integrating disturbances after the plant's states. List the plant's poles, then those of d. ND ≤ NY, else it does not compile.

With `Ts`: d is a state of the plant held over the period.

- `InputDisturbance`: Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking.

#### On design::observer

The filter estimates [x; d], with ND integrating disturbances after the plant's states. List the plant's poles, then those of d. ND ≤ NY, else it does not compile.

Read more about InputDisturbance →

- `OutputDisturbance`: Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings.
Read more about OutputDisturbance →

- `PlantDisturbance`: Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H.
Read more about PlantDisturbance →

- `CustomDisturbance`: Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements).
Read more about CustomDisturbance →

### Limits

- `DisturbanceLimits`: Bounds the disturbance estimate d̂, per disturbance state, in d's units.

#### On design::observer

The result holds the box as `limits.disturbance`, and each runtime of it clamps d̂ into the box after each update: `FixedGainObserver`, and on a design with a `KalmanNoise` the recursive `KalmanFilter` too. The gain is the same without it.

Read more about DisturbanceLimits →

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::observer

Available only with `Ts`: delays are discretized together with the continuous plant.

The filter is on `discretize(plant, Ts, design::InputDelay<N>{θ})`: the plant, then the delay states v(k−1) … v(k−N) of the inputs still on their way. A Kalman or placed M is zero on their rows, as predict shifts the applied input in and the readings do not correct it, and their error poles are at 0. With an `InputDisturbance` those rows carry the correction of d. A given M has a row for each delay state, used as given.

Read more about InputDelay →

- `OutputDelay`: Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output.

#### On design::observer

Available only with `Ts`: delays are discretized together with the continuous plant.

For placed poles, the error poles of its delay states are at 0 too, as Jordan chains where there are more of them than readings.

Read more about OutputDelay →

- `MeasuredDisturbance`: Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick.

#### On design::observer

The known d is an input after u, and the model's D is [D, 0]. The gain is the same without it. Predict with [u; d].

Read more about MeasuredDisturbance →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::observer

The result carries the point as `operating_point`, on the filter's model before the disturbance. The runtime forms u − `u_op` and y − `y_op` itself, and its estimate is absolute.

Read more about OperatingPoint →

## Output arguments

The design, an `ObserverResult` of the spec's kind on the filter's model: M, L, the error poles e, and the status, and with a noise Q, R, and P.

- `ObserverResult`: Holds a filter design: its discrete model, the innovation gain M, the predictor gain L = A·M, the error poles, and for a Kalman gain the noise and the steady-state covariance P.

`design::observer` and `design::kalman` return it, and it is the filter half of a `design::state_feedback` or `design::mpc` design with a filter. Its type holds the kind of the gain spec it was designed from, `Spec`: `kind::KalmanNoise` for the steady-state Kalman gain (`KalmanResult`), `kind::ObserverPoles` for a gain placed at error poles, and `kind::ObserverGain` for a gain given. Every kind holds the model, M, L, e, and the box a `DisturbanceLimits` gave d̂ (`limits`). The Kalman kind also holds Q, R, and P.

Any kind runs on `FixedGainObserver`, with the constant gain M (`FixedGainObserver obs{res}` or `Law<kRes, T>`). Only the Kalman kind runs on `KalmanFilter` (`Law<kRes, T>::Recursive`), which starts from P and propagates it with Q and R. A gain placed or given has no noise, so its Q, R, and P are empty and take no storage. Use `.as<float>()` to convert for embedded deployment.

The sizes are the filter model's, its `ObserverShape` `S`: `S.nx` counts the plant's states, its delay states, and the disturbance states, and `S.nu` the inputs: u, then a `MeasuredDisturbance`'s known inputs.

A design about an operating point (a linearization as the plant, or an `OperatingPoint` option) holds it as `operating_point`, on the filter's model before the disturbance: the plant's x, then the point's u in each input delay state and its y in each late reading's. Its inputs are the point's u, then 0 for a `MeasuredDisturbance`'s. The shape names the plant the point is of (`S.nxp`, `S.nup`, and `S.nidp`: its states, its inputs, and its input delay states per input). So the runtime's `operating_point()` returns the plant's point, its `set_operating_point` takes one and places it on the model, and a point of another size does not compile. The runtime takes absolute readings and inputs and reports an absolute estimate (`FixedGainObserver`).

| Member | Meaning |
| --- | --- |
| `sys` | The filter's model: the plant's states, its delay states, then the ND disturbance states. |
| `Q` | Per-step process noise covariance on G inputs (Kalman designs; empty otherwise). |
| `R` | Per-sample measurement noise covariance on H inputs (Kalman designs; empty otherwise). |
| `L` | Predictor gain A·M (MATLAB®'s L): x̂(k+1\|k) = A·x̂(k\|k−1) + B·u + L·(y − C·x̂(k\|k−1) − D·u). |
| `M` | Holds the innovation gain, the current form's (MATLAB®'s Mx, dlqe's M): x̂(k\|k) = x̂(k\|k−1) + M·(y − C·x̂(k\|k−1) − D·u). A Kalman gain is P·Cᵀ·(C·P·Cᵀ + H·R·Hᵀ)⁻¹. |
| `P` | Steady-state a priori error covariance P(k\|k−1), the filter DARE's solution (MATLAB®'s P; Kalman designs; empty otherwise). |
| `e` | Discrete z-plane error poles eig((I − M·C)·A) = eig(A − L·C) (zero on failure). |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `operating_point` | Holds the operating point on the filter's model before the disturbance: `x_op`, then `u_op` in each input delay state, and `y_op` in each late reading's (empty without a point). |
| `limits` | The box the runtime clamps d̂ into after each update (from `DisturbanceLimits`; unbounded without one). |
| `x0` | Holds the estimate the runtime starts from and `reset()` returns to, an `InitialEstimate`'s, less the operating point's x on the model before d: [x̂₀ − `x_op`; d̂₀] (empty without one: the runtime starts from 0, the point's x about one). |
| `P0` | The covariance the recursive `KalmanFilter` starts from and `reset()` returns to, an `InitialCovariance`'s (empty without one: it starts from P). |
| `max_nis` | The largest NIS a law's filter takes, its design's `InnovationGate` (empty without one). |

#### Functions

- `is_stable();`: Whether the design succeeded and every error pole is strictly inside the unit circle.

```cpp
constexpr bool is_stable() const;
```

- `as<U>();`: Returns the same design in the scalar `U`: `res.as<float>()` for the embedded runtime.

```cpp
template<typename U>
constexpr as_t<U> as() const;
```

- `to_state_space();`: The filter as a discrete state-space block from [u; y] to the estimate x̂(k|k), d̂ last.

```cpp
constexpr StateSpace<NX, NU + NY, NX, T> to_state_space() const;
```

The tick with the fixed gain M: predict with the last input, then the update on y, the reading less D times that input. The state is x̂(k|k) − M·y, and u is the input applied after the update, a `MeasuredDisturbance`'s after the plant's. About an operating point it is the filter in deviations from it.

The result runs as `FixedGainObserver` or `KalmanFilter`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | Form | When |
| --- | --- | --- |
| `invalid_parameter` | Without `Ts` | A pole is not finite, which is checked first; the blocks of an `ObserverJordanPoles` do not add up to the poles the filter places; its `objective_weight` is outside [0, 1], or is below 1 with no objective to weight (`Separated`); an entry of a given gain is not finite; the operating point or an `InitialEstimate` has an entry that is not finite; an `InitialCovariance` is not positive semidefinite and finite; or the `DisturbanceLimits` is not a box. |
| `invalid_parameter` | With `Ts` | `discretize` refuses the delay: it is negative, not finite, or longer than its delay states hold. |
| `invalid_sample_time` | Without `Ts` | The plant is not discrete. A continuous one takes `observer(plant, Ts, …)`. |
| `invalid_sample_time` | With `Ts` | The plant is already discrete, or Ts is not finite and positive. |
| `non_finite_model` |  | An entry of the model or of a measured channel is not finite. |
| `not_placeable` |  | The poles are on a mode the readings do not observe, a disturbance model's d among them, or a complex pole comes without its conjugate. With `ObserverJordanPoles`, also more blocks at a pole than readings, or a structure the plant does not admit. Also when the gain misses the poles by more than 5 % for rounding, as it can where the plant's modes are many decades apart or the readings barely show one: leave the fast modes out of the model, or design in double. |
| `singular` |  | Poles on a plant whose C is rank-deficient. |
| `not_stabilizable` |  | The error dynamics (I − M·C)·A of a given gain are not Schur stable on the whole model. |
| `not_converged` |  | The eigenvalues of a given gain's error dynamics do not converge. |
| `not_detectable` |  | A noise on a disturbance model whose d the readings do not detect. Otherwise a noise is refused as `design::kalman` refuses it. |
| `not_at_rest` |  | The plant is a linearization whose point is not an equilibrium of its model (`LinearizationResult::drift`). The filter would predict no motion at `x_op` under `u_op`, where the model moves. |
| `output_offset` |  | The plant is a linearization without an `OperatingPoint`, and its output at the origin, h(0, 0), is not 0. The filter, about no point, would take that offset for a deviation. |

## Algorithm

A noise's gain solves the filter DARE (see `design::kalman`). Poles are placed on the dual pair (Aᵀ, Cᵀ), as `design::state_feedback` places them, which gives the predictor gain L. The innovation gain M then solves A·M = L. On a numerically singular A, M is placed directly on (A, C·A) instead. A given gain is checked: its entries, then the eigenvalues of its error dynamics on the whole model.

## Compare with MATLAB®

Compare with MATLAB®'s kalman(sys, Q, R) for a noise, L = place(A', C', p)' with the current estimator's Mx = mldivide(A, L) for poles, on the model augmented by hand.

## References

- "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
- "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)

## See also

- `design::kalman`, the same call for a noise under its searchable name
