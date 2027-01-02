# design::kalman

Designs a steady-state Kalman filter, which estimates a plant's states from noisy readings with a constant gain.

Header <damp/estimation/kalman.hpp>, Category Kalman filters and observers

## Overview

Its innovation gain $M$ minimizes the steady-state error covariance, for process noise of covariance $Q$ and measurement noise of covariance $R$. `design::kalman` is `design::observer` with a `KalmanNoise`, under the name you would search for: the same design and the same result, the Kalman kind of `ObserverResult` (`KalmanResult`). Run the result on `FixedGainObserver`, which holds $M$ and updates no covariance (`FixedGainObserver obs{res}`), or on `KalmanFilter`, which starts from $P_\infty$ and propagates $P$ each tick (`KalmanFilter filt{res}`).

## Example

```cpp
// A cart sampled at kTs: x = [position, speed], u = force per unit mass, y = position
constexpr double     kTs = 0.01;
constexpr StateSpace kCart{
    .A = Matrix{{1.0, kTs}, {0.0, 1.0}}, .B = Matrix{{0.5 * kTs * kTs}, {kTs}}, .C = Matrix{{1.0, 0.0}}, .Ts = kTs};
// Q: the covariance the model's error adds per step; R: each position reading's variance [m²]
constexpr auto kRes = design::kalman(kCart, design::KalmanNoise{.Q = diag(1e-8, 1e-4), .R = 1e-6});
static constinit FixedGainObserver obs{kRes.as<float>()}; // the fixed gain M; a failed design does not compile
static constinit KalmanFilter      filt{kRes.as<float>()}; // or the recursive filter, from P∞

// Each tick: the reading y, and the force u applied over the last period
ColVec<2, float> tick(float y, float u) {
    return obs.step(ColVec{y}, ColVec{u}); // predict with u, then correct with y: [position, speed]
}
```

## Description

- `design::kalman(sys, [Ts,] noise, opts...);`: Designs the steady-state Kalman filter for a continuous plant sampled at Ts, discretizing the process-noise density with the plant (ZOH, Van Loan) and taking each reading's noise as a variance.

```cpp
template<PlantModel P, typename Noise, typename... Opts>
constexpr auto design::kalman(const P& sys,
                              auto Ts,
                              const Noise& noise = Noise{},
                              const Opts&... opts);

template<PlantModel P, typename Noise, typename... Opts>
    requires(!damp::is_arithmetic_v<Noise>)
constexpr auto design::kalman(const P& sys, const Noise& noise = Noise{}, const Opts&... opts);
```

This is the continuous-discrete (sampled-data) Kalman design. It discretizes the plant by ZOH at Ts, and the process-noise density over one period (Van Loan), then designs the discrete filter as `kalman(sys, noise)` does. The result holds the discrete model and its noise: `sys` is sampled at Ts with G = I, as Q_d is a full NX × NX covariance on the states, `Q` is Q_d, and `R` is `noise.R`. It deploys as any other `KalmanResult`.

On this form the two fields of the noise are not the same kind of number, and `KalmanNoise` gives the reasons. `noise.Q` is a density, since the plant integrates the process noise between readings. The same number means the same at any rate: never multiply it by Ts. `noise.R` is the covariance of each sample's readings, since a reading is taken at an instant, with the variance its sensor gives it at any rate. The design uses it as it is. Log the sensor at rest and take the variance, or give the datasheet's noise density to `reading_variance` (σ² = ASD²·B, with B the noise bandwidth of the configured sensor filter). MATLAB®'s kalmd uses R/Ts instead, which assumes an integrate-and-dump sampler, a reading averaged over one period.

The options are those of `kalman(sys, noise, opts…)` and mean the same, and this form also takes the delays. Its errors past the discretization are the discrete form's.

```cpp
// A heater: ẋ = −0.1·x + 0.05·u [K/s], x its temperature and u its power [W], read by a thermocouple
constexpr double     kTs = 0.01;
constexpr StateSpace kHeater{.A = Matrix{{-0.1}}, .B = Matrix{{0.05}}, .C = Matrix{{1.0}}};
// Q: a density [K²/s], integrated over each period; R: the reading's variance, 0.2 K RMS [K²]
constexpr design::KalmanNoise kNoise{.Q = 1e-3, .R = 0.04};
constexpr auto kNow = design::kalman(kHeater, kTs, kNoise);
constexpr auto kDriven = design::kalman(kHeater, kTs, kNoise, design::InputDelay<3>{0.022}); // the power 22 ms late
constexpr auto kLate = design::kalman(kHeater, kTs, kNoise, design::OutputDelay<2>{0.015});  // the reading 15 ms late
```

#### Without `Ts`

Designs the steady-state Kalman filter on a discrete plant, its gain from the filter DARE for the process noise Q and the measurement noise R.

This form takes a discrete plant (Ts > 0), with Q the covariance added per step. There is no continuous-time (Kalman–Bucy) design. For a continuous plant with a noise density, pass the sample time as well: `kalman(sys, Ts, noise)` discretizes both.

The noise is the argument after the plant, a `KalmanNoise` spelled and sized to the plant. Bare braces and a noise of another size do not compile, and neither does a gain spec (a `KalmanNoise`, `ObserverPoles`, or an `ObserverGain`) among the trailing options. To place the error poles or give the gain, use `design::observer`, which does it on the same model.

The plant is a `StateSpace` or a linearization, the result of `design::linearize`, which carries its operating point. A design about a point, the linearization's or an `OperatingPoint` option's, keeps it as the result's `operating_point`. Its runtime takes absolute readings and inputs and reports an absolute estimate. A linearization that failed is refused with its own status.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `sys` | `P` | Without `Ts`: The discrete plant, a `StateSpace` or a linearization that carries its operating point, with the noise entering through G and H. With `Ts`: The continuous plant, a `StateSpace` or a linearization that carries its operating point, with the noise entering through G and H. |
| `Ts` | the plant's scalar | The filter's sample period [s], finite and positive. |
| `noise` | `KalmanNoise` | Without `Ts`: The noise, a `KalmanNoise` sized to the plant: Q the process covariance per step, R the covariance of each sample's readings. With `Ts`: The noise, a `KalmanNoise` sized to the plant: Q the process-noise density, never multiplied by Ts; R the covariance of each sample's readings, a variance and not a density. |
| `opts` | `Opts...` | The options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Estimator

- `InitialEstimate`: Starts a recursive estimator from the estimate given, one entry per state or parameter.

#### On design::kalman

x̂₀ of both runtimes, as their `reset(x0)` takes it: one entry per state of the model before the disturbance (the plant's, an `InputDelay`'s delay states, and an `OutputDelay`'s late readings), or one per state with d̂₀ last. The result holds it less the point, `x0`.

Read more about InitialEstimate →

- `InitialCovariance`: Starts a recursive Kalman filter, or a moving-horizon estimator, from the error covariance given.

#### On design::kalman

P₀ of the recursive `KalmanFilter`, the result's `P0`, in place of P. The fixed-gain observer has no covariance and ignores it.

Read more about InitialCovariance →

### Disturbance model (pick one)

Without `Ts`: The filter estimates [x; d], with ND integrating disturbances after the plant's state. The plant's process noise enters through G as without one, and the model's `walk` is the covariance of d's random walk per step, so G is blkdiag(G, I) on [x; d]. The readings must detect d, so ND ≤ NY, else it does not compile.

With `Ts`: The process noise is one period of ẋ = Ax + Bu + B_d d + Gw, ḋ = w_d, with the density `noise.Q` on w and the model's `walk`, a density too, on w_d. The discretization (Van Loan) includes the cross terms, as the walk of d moves x within the period. G is then I on [x; d].

- `InputDisturbance`: Models an unmeasured load or actuator bias on each input as a random walk added to u, for offset-free tracking.
Read more about InputDisturbance →

- `OutputDisturbance`: Models an unmeasured offset on each reading as a random walk added to y, for offset-free tracking of the readings.
Read more about OutputDisturbance →

- `PlantDisturbance`: Models an unmeasured disturbance entering through the plant's own disturbance matrices, B_d = G and C_d = H.
Read more about PlantDisturbance →

- `CustomDisturbance`: Models an unmeasured disturbance with custom coupling matrices B_d (into states) and optional C_d (into measurements).
Read more about CustomDisturbance →

### Limits

- `DisturbanceLimits`: Bounds the disturbance estimate d̂, per disturbance state, in d's units.

#### On design::kalman

The result holds the box as `limits.disturbance`, and both runtimes clamp d̂ into it, `FixedGainObserver` and the recursive `KalmanFilter`. M, L, and P are those of the design without it.

Read more about DisturbanceLimits →

### Plant

- `InputDelay`: Models a delay of θ seconds between a command and the plant receiving it, such as a computation, PWM, or bus latency, in N delay states per input.

#### On design::kalman

Available only with `Ts`: delays are discretized together with the continuous plant.

The filter is on the model `discretize(sys, Ts, delay)`: the plant, then the delay states v(k−1) … v(k−N) of the inputs still on their way. The process noise acts on the plant and not through the delay, so Q_d is the plant's over the period, the delay states take none, and G is [I; 0]. The filter carries the delay states exactly: predict shifts the applied input in, their covariance is zero, and no reading moves them. An `InputDisturbance` is the exception: d adds to u on its way through them, so the readings correct them.

Read more about InputDelay →

- `OutputDelay`: Models a reading that arrives θ seconds after it was taken, such as a camera's or a GPS fix's latency, in N delay states per output.

#### On design::kalman

Available only with `Ts`: delays are discretized together with the continuous plant.

The filter is on the model `discretize(sys, Ts, OutputDelay)`, or `discretize(sys, Ts, InputDelay, OutputDelay)` with both: the plant, the input's delay states, then M delay states per output, which hold the readings already taken. The noise is exact on that model (Van Loan), with G = I. A reading taken s seconds into the period holds the process noise up to then, $C Q(s) C^\top$, and its covariance with the state at the period's end is $e^{A (T_s - s)} Q(s) C^\top$. A reading taken at a sample holds none. The measurement noise is on the reading as it arrives. An `InputDisturbance` adds to u, which the model carries into the late readings. The d of another disturbance model is a state of the plant held over the period, so each reading holds d as it was when the reading was taken: what the plant moved under it until then, C_d·d, and in the noise its walk up to then. The model, d last, is the delayed discretization of `[A, B_d; 0, 0]`, read through `[C, C_d]`.

Read more about OutputDelay →

- `MeasuredDisturbance`: Feeds forward an input you measure but don't command, such as a load torque, a feed rate, or the ambient temperature, read each tick.

#### On design::kalman

The known d is an input after u, and the model's D is [D, 0]. M, L, and P are those of the design without it, as d is not noise. Predict with [u; d].

Read more about MeasuredDisturbance →

- `OperatingPoint`: Gives the state x, input u, and output y that a model is linearized or trimmed about, or that a design's deviation model is about.

#### On design::kalman

The result carries the point as `operating_point`, on the filter's model before the disturbance: the plant's x, each input delay state at the point's u, and each late reading's at its y. The runtime forms u − `u_op` and y − `y_op` itself, and its estimate is absolute (`FixedGainObserver`, `KalmanFilter`).

Read more about OperatingPoint →

## Output arguments

The design, an `ObserverResult` of the Kalman kind (`KalmanResult`), on the plant and a disturbance model's d: the gains L and M, the error poles e, the covariance P, and the status.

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
| `invalid_sample_time` | Without `Ts` | The plant is not discrete (Ts ≤ 0). There is no continuous-time design. |
| `invalid_sample_time` | With `Ts` | The plant is already discrete, or Ts is not finite and positive. |
| `non_finite_model` | Without `Ts` | An entry of A, B, C, D, G, or H is not finite. With a disturbance model, also a B_d or C_d that is not finite, and with a `MeasuredDisturbance`, a B_d that is not finite. |
| `non_finite_model` | With `Ts` | An entry of A, B, C, D, G, or H is not finite. |
| `bad_weights` | Without `Ts` | An entry of Q or R is not finite; Q or R is not symmetric and positive semidefinite, to the rounding of its own entries; or the process noise leaves a mode on the unit circle unexcited (GQGᵀ does not reach it, such as a constant bias with no noise on it), which has no stabilizing filter. With a disturbance model, also a `walk` that is not positive definite. |
| `bad_weights` | With `Ts` | An entry of the noise is not finite, or Q or R is not positive semidefinite. In `float`, also a state whose variance per step is below the smallest normal number, about 1e-38: scale its units, or design in `double`. |
| `not_detectable` |  | (A, C) is not detectable, so no gain stabilizes the filter; or the readings do not detect the disturbance model's d. The rank of `[A − I, B_d; C, C_d]`, on the filter's model before d, is then below that model's states plus ND. |
| `singular` |  | The innovation covariance S = C·P·Cᵀ + H·R·Hᵀ, which the gain inverts, is singular, or its Cholesky factor's inverse, which the runtimes whiten each reading with for the NIS, is not finite. A singular R alone is accepted: a reading, or a combination of readings, with no noise of its own. |
| `not_converged` | Without `Ts` | The DARE does not converge, or rounding keeps the filter's covariance from settling, as it can where an error pole is very near the unit circle or the readings barely see a mode. |
| `not_converged` | With `Ts` | The model overflows within one period. |
| `invalid_parameter` | Without `Ts` | The operating point has an entry that is not finite, or the `DisturbanceLimits` is not a box (an end is NaN or ±Inf, or the lower end is above the upper one). An `InitialEstimate` entry that is not finite, or an `InitialCovariance` that is not positive semidefinite and finite. |
| `invalid_parameter` | With `Ts` | `discretize` refuses the delay: it is negative, not finite, or longer than N samples. |
| `not_at_rest` |  | The plant is a linearization whose point is not an equilibrium of its model (`LinearizationResult::drift`). The filter would predict no motion at `x_op` under `u_op`, where the model moves. |
| `output_offset` |  | The plant is a linearization without an `OperatingPoint`, and its output at the origin, h(0, 0), is not 0. The filter, about no point, would take that offset for a deviation. |

## Algorithm

The filter is designed for the discrete model

$$
x_{k+1} = A x_k + B u_k + G w_k, \qquad y_k = C x_k + D u_k + H v_k,
$$

with $w \sim \mathcal{N}(0, Q)$ and $v \sim \mathcal{N}(0, R)$, where Q is `noise.Q` and R is `noise.R`. The gain minimizes the steady-state error covariance $P = E[(x - \hat x)(x - \hat x)^\top]$, the solution of the filter DARE

$$
P = A P A^\top + G Q G^\top - A P C^\top (C P C^\top + H R H^\top)^{-1} C P A^\top .
$$

The innovation gain is then $M = P C^\top (C P C^\top + H R H^\top)^{-1}$ (MATLAB®'s Mx, the current-form gain), and the predictor gain is L = A·M (MATLAB®'s L).

The DARE's solution is right relative to its largest entry. P is then refined as the covariance of the filter with its own gain, on factors, which keeps the digits of a variance much smaller than the others, in `float` too.

A success gives a filter that runs: Q, R, and P each factor, as the recursive `KalmanFilter` needs them to. The DARE's P is right to the rounding of its largest entry, which can leave a much smaller variance negative, in `float` most of all. P is then the steady-state covariance of the filter with this gain, summed on its Cholesky factor, where rounding cannot make it indefinite. M and L are the same either way.

The solve is the control-form `dare` on the dual, P = dare(Aᵀ, Cᵀ, GQGᵀ, HRHᵀ). Use `dare` with that dual only when you need P alone, and this design when you need the estimator's gains.

With a disturbance model the same DARE runs on the model on [x; d],

$$
x_{k+1} = A x_k + B u_k + B_d d_k, \qquad d_{k+1} = d_k + w_{d,k}, \qquad
   y_k = C x_k + C_d d_k + D u_k ,
$$

with the process noise $\operatorname{blkdiag}(Q, \text{walk})$ through $\operatorname{blkdiag}(G, I)$.

## Compare with MATLAB®

Compare with MATLAB®'s kalman(sys, Q, R), whose outputs are [kest, L, P, Mx], and dlqe(A, G, C, Q, R), whose outputs are [M, P]; the latter is `matlab::dlqe` in matlab.hpp.

Compare with MATLAB®'s kalmd(sys, Qn, Rn, Ts), which passes Rn/Ts as the measurement variance; `matlab::kalmd` keeps that convention and forwards here.

## References

- "Optimal State Estimation" (Simon, 2006), §5.3–5.4
- "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
- "Disturbance modeling for offset-free linear model predictive control" (Muske & Badgwell, 2002), Journal of Process Control 12(5)
- "Stochastic Processes and Filtering Theory" (Jazwinski, 1970), ch. 7 (the continuous-discrete filter)
- "Optimal State Estimation" (Simon, 2006), §8.1 (continuous and discrete white noise)

## See also

- `dare` — control-form DARE solver; filter form via dual (Aᵀ, Cᵀ, …)
- `design::state_feedback` with a `KalmanNoise` — pairs this M with LQR’s K

## Examples

gantry_crane

Gantry crane that moves a hanging load while it hoists: a planned swing-free path tracked by an LQR, and an MPC that takes only the target
