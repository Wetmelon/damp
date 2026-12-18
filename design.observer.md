# design::observer

Designs a state observer, which estimates a plant's states from its readings with a constant gain. The filter is a `FixedGainObserver` on the model that the plant and the options build. One call designs it for every kind of gain. The gain spec is the argument after the plant, and its type says which kind it is. `design::kalman` is this call for a noise, under the name you would search for. The result is the `ObserverResult` of the spec's kind, and `FixedGainObserver obs{res}` or `Law<kRes, T>` deploys any of them. Only the Kalman kind also deploys as the recursive `KalmanFilter` (`Law<kRes, T>::Recursive`), since a placed or given gain has no noise to propagate.

Header <damp/estimation/observer.hpp>, Category Estimation

## Description

- `design::observer(sys, [Ts,] spec, opts...);`: Designs the filter for a continuous plant sampled at Ts, its gain the Kalman gain of a noise density, placed at s-plane poles, or given.

```cpp
template<class P, typename Spec = detail::Unspelled, typename... Opts>
constexpr auto design::observer(const P& sys,
                                detail::plant_scalar_t<P> Ts,
                                const Spec& spec = Spec{},
                                const Opts&... opts);

template<class P, typename Spec = detail::Unspelled, typename... Opts>
    requires(!damp::is_arithmetic_v<Spec>)
constexpr auto design::observer(const P& sys, const Spec& spec = Spec{}, const Opts&... opts);
```

The plant is discretized by ZOH at Ts, with its delays when the options hold them, and the filter is designed on that model as `observer(sys, spec, opts…)` designs it. The spec is read in continuous time:

- The process noise of a `KalmanNoise` is a density, which the design integrates over the period (Van Loan). Its R is the covariance of each sample's readings, used as it is (see `design::kalman(plant, Ts, …)`).

- `ObserverPoles` and `ObserverJordanPoles` are in rad/s, mapped to z = e^{s·Ts}, so the same poles give the same error dynamics at any rate.

- An `ObserverGain` is the exception: its M is the gain on the sampled model.

The options are the discrete form's and mean the same, and this form also takes the delays.

```cpp
constexpr double kTs = 0.01;
constexpr auto kKf = design::observer(plant, kTs, design::KalmanNoise{.Q = Qc, .R = 1e-4}, design::InputDelay<3>{0.022});
constexpr auto kObs = design::observer(plant, kTs, design::ObserverPoles{-30.0, -35.0}, design::InputDelay<3>{0.022});
constexpr auto kLate = design::observer(plant, kTs, design::ObserverPoles{-30.0, -35.0, -40.0}, design::OutputDisturbance{}, design::OutputDelay{0.004});
```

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

### Disturbance modelpick one

- `InputDisturbance`: Models an unmeasured load or actuator bias on each input as a random-walk state added to u (B_d = B, C_d = D).

#### On design::observer

The filter estimates [x; d], with ND integrating disturbances after the plant's states. List the plant's poles, then those of d. ND ≤ NY, else it does not compile.

The d of a disturbance model other than an `InputDisturbance` is a state of the plant held over the period.

Read more about InputDisturbance →

- `OutputDisturbance`: Models an unmeasured additive offset on each measurement as a random-walk state added to y (B_d = 0, C_d = I).

#### On design::observer

The filter estimates [x; d], with ND integrating disturbances after the plant's states. List the plant's poles, then those of d. ND ≤ NY, else it does not compile.

The d of a disturbance model other than an `InputDisturbance` is a state of the plant held over the period.

Read more about OutputDisturbance →

- `PlantDisturbance`: Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H.

#### On design::observer

The filter estimates [x; d], with ND integrating disturbances after the plant's states. List the plant's poles, then those of d. ND ≤ NY, else it does not compile.

The d of a disturbance model other than an `InputDisturbance` is a state of the plant held over the period.

Read more about PlantDisturbance →

- `CustomDisturbance`: Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements).

#### On design::observer

The filter estimates [x; d], with ND integrating disturbances after the plant's states. List the plant's poles, then those of d. ND ≤ NY, else it does not compile.

The d of a disturbance model other than an `InputDisturbance` is a state of the plant held over the period.

Read more about CustomDisturbance →

### Plant

- `InputDelay`: Models an actuator transport delay of θ seconds between issuing a command and the plant receiving it, using N delay states per input (0 ≤ θ ≤ N·Ts).

#### On design::observer

Available only with `Ts`: delays are discretized together with the continuous plant.

The filter is on `discretize(plant, Ts, design::InputDelay<N>{θ})`: the plant, then the delay states v(k−1) … v(k−N) of the inputs still on their way. A Kalman or placed M is zero on their rows, as predict shifts the applied input in and the readings do not correct it, and their error poles are at 0. With an `InputDisturbance` those rows carry the correction of d. A given M has a row for each delay state, used as given.

Read more about InputDelay →

- `OutputDelay`: Models a measurement transport delay of θ seconds using N delay states per output (0 ≤ θ ≤ N·Ts), so the reading arriving at sample k is y(t_k − θ).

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

| Member | Meaning |
| --- | --- |
| `sys` | The filter's model: the plant's states, its delay states, then the ND disturbance states. |
| `Q` | Per-step process noise covariance on G inputs (Kalman designs; empty otherwise). |
| `R` | Per-sample measurement noise covariance on H inputs (Kalman designs; empty otherwise). |
| `L` | Predictor gain A·M (MATLAB®'s L): x̂(k+1\|k) = A·x̂(k\|k−1) + B·u + L·(y − C·x̂(k\|k−1) − D·u). |
| `M` | Innovation gain, the current form's (MATLAB®'s Mx, dlqe's M): x̂(k\|k) = x̂(k\|k−1) + M·(y − C·x̂(k\|k−1) − D·u). A Kalman gain is P·Cᵀ·(C·P·Cᵀ + H·R·Hᵀ)⁻¹. |
| `P` | Steady-state a priori error covariance P(k\|k−1), the filter DARE's solution (MATLAB®'s P; Kalman designs; empty otherwise). |
| `e` | Discrete z-plane error poles eig((I − M·C)·A) = eig(A − L·C) (zero on failure). |
| `success` | True when status == `DesignStatus::ok`. |
| `status` | `DesignStatus::ok`, or the reason the design failed. |
| `operating_point` | The operating point on the filter's model before the disturbance: `x_op`, then `u_op` in each input delay state, and `y_op` in each late reading's (empty without a point). |

The result runs as `FixedGainObserver` or `KalmanFilter`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | A pole is not finite, which is checked first; the blocks of an `ObserverJordanPoles` do not add up to the poles the filter places; its `objective_weight` is outside [0, 1], or is below 1 with no objective to weight (`Separated`); an entry of a given gain is not finite; or the operating point has an entry that is not finite. With `Ts`: `discretize` refuses the delay: it is negative, not finite, or longer than its delay states hold. |
| `invalid_sample_time` | The plant is not discrete. A continuous one takes `observer(plant, Ts, …)`. With `Ts`: The plant is already discrete, or Ts is not finite and positive. |
| `bad_weights` | An entry of the model or of a measured channel is not finite. |
| `not_placeable` | The poles are on a mode the readings do not observe, a disturbance model's d among them, or a complex pole comes without its conjugate. With `ObserverJordanPoles`, also more blocks at a pole than readings, or a structure the plant does not admit. |
| `singular` | Poles on a plant whose C is rank-deficient. |
| `not_stabilizable` | The error dynamics (I − M·C)·A of a given gain are not Schur stable on the whole model. |
| `not_converged` | The eigenvalues of a given gain's error dynamics do not converge. |
| `not_detectable` | A noise on a disturbance model whose d the readings do not detect. Otherwise a noise is refused as `design::kalman` refuses it. |
| `not_at_rest` | The plant is a linearization whose point is not an equilibrium of its model (`LinearizationResult::drift`). The filter would predict no motion at `x_op` under `u_op`, where the model moves. |
| `output_offset` | The plant is a linearization without an `OperatingPoint`, and its output at the origin, h(0, 0), is not 0. The filter, about no point, would take that offset for a deviation. |

## Algorithm

A noise's gain solves the filter DARE (see `design::kalman`). Poles are placed on the dual pair (Aᵀ, Cᵀ), as `design::state_feedback` places them, which gives the predictor gain L. The innovation gain M then solves A·M = L. On a numerically singular A, M is placed directly on (A, C·A) instead. A given gain is checked: its entries, then the eigenvalues of its error dynamics on the whole model.

## Compare with MATLAB®

Compare with MATLAB®'s kalman(sys, Q, R) for a noise, L = place(A', C', p)' with the current estimator's Mx = mldivide(A, L) for poles, on the model augmented by hand.

## References

- "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
- "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)

## See also

- `design::kalman`, the same call for a noise under its searchable name
