# FixedGainObserver

Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error poles, or one you give.

Header <damp/estimation/fixed_gain_observer.hpp>, Category Kalman filters and observers

## Description

It runs any design of `design::kalman` or `design::observer`, and it is the estimator inside an LQG, an LQGI, and an MPC with a filter. Each tick costs two matrix-vector products for the prediction and two for the correction: at 10 states and 6 outputs, about 6 % of the multiply-accumulates of the recursive `KalmanFilter`, with no square root. Use `KalmanFilter` where the noise or C changes from one reading to the next, or where readings arrive at no fixed rate.

```cpp
// A cart: x = [position, speed], u = force per unit mass, y = position
constexpr double     kTs = 0.01;
constexpr StateSpace kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr auto       kRes = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.0, 0.5), .R = 1e-6});
static constinit FixedGainObserver obs{kRes.as<float>()}; // a failed design does not compile

// Each tick, for low latency: the reading, a law on the estimate, then the prediction with its command
float tick(float position) {
    obs.update(ColVec{position});
    const float u = (-4.0F * obs.state()[0]) - (3.0F * obs.state()[1]);
    obs.predict(ColVec{u});
    return u;
}
// Or both in one call, with the command applied over the last period:
// const auto x_hat = obs.step(ColVec{position}, ColVec{u_last});
```

`predict(u)` takes the input the plant receives over the period, and `update(y)` the reading at its end. `step(y, u)` is both in one call. Call `predict` every tick, and `update` only when a reading arrives. A sensor read every few ticks then works with the same gain, and the estimate follows the model between readings.

A reading that is not finite, or whose innovation is not, is refused, and so is any reading on an observer that is not `valid()`. The estimate stays where `predict` left it, and `last_status()` says so. The last innovation, `innovation()`, is the first signal to check on a filter: compare its variance with the design's.

#### NIS and gate

An observer of a Kalman design (`design::kalman`, or `design::observer` with a `KalmanNoise`) knows its innovation covariance from the design, S = C·P·Cᵀ + H·R·Hᵀ, and holds the factor that whitens a reading with it, a constant of the type on a Law. `nis()` reads each reading's normalized innovation squared νᵀ S⁻¹ ν, and `log_likelihood()` its Gaussian log-likelihood. An `InnovationGate` after the reading, `obs.update(y, {.max_nis = 6.63F})`, rejects a reading whose NIS passes it: `last_status()` is `rejected`, and nothing else changes. A gain placed or given has no noise, so its observer has neither. An update without a gate pays nothing for them: `nis()` and `log_likelihood()` whiten the last innovation when they are read. A gain of your own, `set_gains(M)`, is refused on such an observer, since S follows the gain through P: `set_gains(res)` installs a redesign with its S.

A failed design, or a continuous model (Ts = 0), does not compile when constant-evaluated. At run time `valid()` is false, the gain is zero, and the observer follows its model alone.

#### Disturbance model

A design with a disturbance model has the disturbance's ND states last. `state_estimate()` reads the model's states and `disturbance_estimate()` d. The observer stores the difference between the estimate and an anchor, a steady state near which the plant runs, so that what it stores stays small however far the plant is from zero. A law moves the anchor to its target (`anchor`), and everything the observer reports is absolute. A `DisturbanceLimits` among the design's options bounds d: each update taken clamps it into the box, which `limits()` reads and `set_limits(lim)` moves (`design::ObserverLimits`). `limit_disturbance(lim)` clamps d once, into the box given.

#### Delays and measured disturbances

A design with an `InputDelay` holds the delayed inputs v(k−1) … v(k−N) among its states, after the plant's. A design with a `MeasuredDisturbance` takes it as inputs after u: `predict` takes [u; d], with the d that the plant receives over the period.

#### Operating point

On a design about an operating point (a linearization as the plant, or an `OperatingPoint` option) the observer takes and reports absolute values: readings, inputs, estimates, limits, and anchor. Inside it works in deviations from the point, which keep their precision in float far from zero. `set_operating_point(op)` moves the point and keeps the estimate, and an `InitialEstimate`'s start, absolute.

#### Start

The observer starts from the design's `InitialEstimate` x̂₀, else from 0, or the point on a design about one, and `reset()` returns there. A dense observer and a `::Tunable` hold x̂₀ as a member, NX entries, so that `set_gains(res)` installs a redesign's and `set_operating_point(op)` leaves it where it is, absolute, as the estimate; on a `Law<kRes, T>` x̂₀ is a constant of the type. `reset(x0)` restarts it elsewhere.

#### Constant model

`Law<kRes, T>` of a `constexpr` design is this observer with its model and gain as constants of the type, and `Law<kRes, T>::Tunable` holds their nonzeros as members. An entry that is exactly zero in the design has no code in either, such as those of a chain of integrators, a delay state, or a reading of one state.

## Designs

| Design | What it does |
| --- | --- |
| `kalman` | Designs a steady-state Kalman filter, which estimates a plant's states from noisy readings with a constant gain. |
| `observer` | Designs a state observer, which estimates a plant's states from its readings with a constant gain. |

## Construction

- `FixedGainObserver();`: Constructs an observer with no design, which is not `valid()` until it is assigned one; a `Law<kRes, T>` is valid.

```cpp
constexpr FixedGainObserver();
```

- `FixedGainObserver(result);`: Constructs the observer from its design, in any scalar, at the design's start.

```cpp
template<ObserverShape SR, typename U, typename Spec, detail::FilterStart Init>
    requires(SR.nx == NX && SR.nu == NU && SR.ny == NY)
constexpr FixedGainObserver(const design::ObserverResult<SR, U, Spec, Init>& result);
```

The estimate starts from the design's `InitialEstimate`, else 0, or the point on a design about one, and `reset()` returns there. A design with a disturbance model gives an observer of its ND disturbance states, or, on an observer whose shape leaves nd out, states like any other. A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and the gain is 0.

| Argument | Meaning |
| --- | --- |
| `result` | The design, from `design::kalman` or `design::observer`. |

- `FixedGainObserver(model, M);`: Constructs the observer from a discrete model and an innovation gain of your own.

```cpp
template<size_t NW, size_t NV>
constexpr FixedGainObserver(const StateSpace<NX, NU, NY, T, NW, NV>& model,
                            const Matrix<NX, NY, T>& M);
```

A continuous model (Ts = 0) does not compile when constant-evaluated. At run time `valid()` is false and the gain is 0. The constructor does not check that the gain is stabilizing: `design::observer` with an `ObserverGain` does.

The estimate starts from 0, and `reset()` returns there: give the start as a third argument, `FixedGainObserver{sys, M, x0}`, or `reset(x0)` starts it elsewhere.

| Argument | Meaning |
| --- | --- |
| `model` | The discrete model. |
| `M` | The innovation gain, x̂ ← x̂ + M·(y − C·x̂ − D·u), which is MATLAB®'s Mx. The predictor gain is A·M. |

- `FixedGainObserver(model, M, x0);`: Constructs the observer from a discrete model, an innovation gain of your own, and the estimate it starts from and `reset()` returns to.

```cpp
template<size_t NW, size_t NV>
constexpr FixedGainObserver(const StateSpace<NX, NU, NY, T, NW, NV>& model,
                            const Matrix<NX, NY, T>& M,
                            const ColVec<NX, T>& x0);
```

As the constructor without `x0`, which starts from 0, and as `KalmanFilter{sys, noise, x0, P0}` holds its start.

| Argument | Meaning |
| --- | --- |
| `model` | The discrete model. |
| `M` | The innovation gain, x̂ ← x̂ + M·(y − C·x̂ − D·u). |
| `x0` | The estimate the observer starts from and `reset()` returns to. |

- `FixedGainObserver(other);`: Constructs the same observer, with its state, in another scalar, or from a Law<kRes, T> onto members.

```cpp
template<typename U, typename Other>
constexpr FixedGainObserver(const FixedGainObserver<S, U, Other>& other);
```

## Object functions

- `predict(u_applied);`: Propagates the estimate over one period with the input the plant receives over it.

```cpp
constexpr void predict(const ColVec<NU, T>& u_applied);
```

The input is not tested: one that is not finite makes the estimate not finite, and every reading after it is refused until a `reset(x0)`. Check it first, with `damp::isfinite`, where it can be.

| Argument | Meaning |
| --- | --- |
| `u_applied` | The input applied, with a measured disturbance after it. |

- `update(y);`: Corrects the estimate with a reading, whose feedthrough takes the input of the last predict.

```cpp
constexpr void update(const ColVec<NY, T>& y);
```

A reading that is not finite, or any reading on an observer that is not `valid()`, is refused: the estimate and the innovation stay as they were, and `last_status()` says so.

| Argument | Meaning |
| --- | --- |
| `y` | The reading. |

- `update(y, gate);`: Corrects the estimate with a reading, unless its NIS passes the gate's threshold.

```cpp
constexpr void update(const ColVec<NY, T>& y, const InnovationGate<T>& gate);
```

A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS that failed. A gate whose threshold is not finite and positive refuses the reading. Only an observer of a Kalman design takes a gate, as only its noise gives the innovation's covariance.

| Argument | Meaning |
| --- | --- |
| `y` | The reading. |
| `gate` | The largest NIS taken, a χ² quantile for NY entries: `{.max_nis = 9.21F}` for two. |

- `update(y, u);`: Corrects the estimate with a reading, whose feedthrough takes the input you give.

```cpp
constexpr void update(const ColVec<NY, T>& y, const ColVec<NU, T>& u);
```

An input that is not finite is refused as a reading that is not finite is.

| Argument | Meaning |
| --- | --- |
| `y` | The reading. |
| `u` | The input the plant holds when the reading is taken. |

- `update(y, u, gate);`: Corrects the estimate with a reading, whose feedthrough takes the input you give, unless its NIS passes the gate's threshold.

```cpp
constexpr void update(const ColVec<NY, T>& y,
                      const ColVec<NU, T>& u,
                      const InnovationGate<T>& gate);
```

| Argument | Meaning |
| --- | --- |
| `y` | The reading. |
| `u` | The input the plant holds when the reading is taken. |
| `gate` | The largest NIS taken, a χ² quantile for NY entries. |

- `step(y, u);`: Runs one tick: predicts with the last input, then corrects with the reading.

```cpp
constexpr Estimate step(const ColVec<NY, T>& y, const ColVec<NU, T>& u);
```

| Argument | Meaning |
| --- | --- |
| `y` | The reading taken now. |
| `u` | The input applied over the period before it. |

Returns: The estimate, as `state()` gives it.

- `limits();`: Returns the box the disturbance estimate is clamped into after each update: the design's `DisturbanceLimits`, or the last `set_limits`.

```cpp
constexpr design::ObserverLimits<ND, T> limits() const;
```

- `set_limits(lim);`: Moves the box the disturbance estimate is clamped into after each update.

```cpp
constexpr bool set_limits(const design::ObserverLimits<ND, T>& lim);
```

The estimate is clamped at the next update taken. On a `constexpr` design's Law the box is a constant of the type, and this does not compile.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `lim` | The new limits: read `limits()`, change an end, and pass it back. |

Returns: True when they are in force. False, with nothing changed, for an end that is NaN or ±Inf or a lower end above its upper one, and for a box that bounds something where the observer holds none: one without disturbance states, and a `constexpr` design's ::Tunable whose design gave no `DisturbanceLimits`.

- `limit_disturbance(lim);`: Clamps the disturbance estimate into `lim`, with the anchor kept (with a disturbance model).

```cpp
constexpr void limit_disturbance(const Bounds<ND, T>& lim);
```

The box is shifted by the anchor's d here, and the stored deviation clamped into it: an estimate inside the box is left as it is, to the bit.

- `state();`: Returns the estimate of the observer's states, the ND disturbance states last, in absolute units.

```cpp
constexpr Estimate state() const;
```

With an operating point or a disturbance model it is formed on the call and returned by value. Otherwise it is returned by reference.

Note

Compare with MATLAB®'s mpcstate, whose Plant states are in engineering units with the model's Nominal offsets added, and with `MHE::state()`.

- `state_estimate();`: Returns the estimate of the model's states, without the ND disturbance states, in absolute units.

```cpp
constexpr ColVec<NXE, T> state_estimate() const;
```

- `disturbance_estimate();`: Returns the estimate of the disturbance, with no entries when ND = 0.

```cpp
constexpr ColVec<ND, T> disturbance_estimate() const;
```

- `model();`: Returns the observer's discrete model, dense.

```cpp
constexpr StateSpace<NX, NU, NY, T> model() const;
```

- `innovation();`: Returns the innovation y − C·x̂ − D·u of the last reading that was taken.

```cpp
constexpr const ColVec<NY, T>& innovation() const;
```

It is 0 before the first, and a refused reading leaves it as it was.

- `nis();`: Returns the normalized innovation squared of the last reading taken or rejected, νᵀ S⁻¹ ν with S = C P Cᵀ + H R Hᵀ the design's innovation covariance (0 before any reading).

```cpp
constexpr T nis() const;
```

For a model and a noise that fit the plant it is χ² with NY degrees of freedom: its mean over many readings is NY. Only an observer of a Kalman design has one. It is formed on the call, from the whitener and `innovation()`, so an update without a gate forms none of it.

- `log_likelihood();`: Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + NY·log 2π) (0 before any reading), formed on the call.

```cpp
constexpr T log_likelihood() const;
```

- `last_status();`: Returns whether the last update took its reading (`ok`) or refused it (`refused`), with the estimate left as the last predict gave it.

```cpp
constexpr UpdateStatus last_status() const;
```

- `valid();`: Returns true when the observer was built from a successful design, or from a discrete model and a gain.

```cpp
constexpr bool valid() const;
```

- `set_state(x_new);`: Overwrites the estimate, as `state()` reports it, with the innovation, the last input, and the anchor kept.

```cpp
constexpr void set_state(const ColVec<NX, T>& x_new);
```

Use it after a tick to clamp the estimate to a physical range or to wrap an angle. To restart the observer, use `reset(x0)`.

- `set_state(i, value);`: Overwrites entry `i` of the estimate, as `state()` reports it. An index past the state changes nothing.

```cpp
constexpr void set_state(size_t i, T value);
```

- `reset();`: Returns the observer to its start, with the model, the gain, and the anchor kept.

```cpp
constexpr void reset();
```

The estimate returns to the design's `InitialEstimate`, else to 0, or the operating point, and d̂ to its x̂₀ entries, else 0, as `reset(x0)` places them. The last input (0, or the point's u), the innovation, the last status, and the last NIS are forgotten.

- `reset(x0, d0);`: Restarts the observer from an estimate, with the model, the gain, the anchor, and the start kept.

```cpp
constexpr void reset(const ColVec<NXE, T>& x0, const ColVec<ND, T>& d0 = {});
```

The last input, the innovation and the last status are forgotten. A later `reset()` returns to the design's start, not to this one.

| Argument | Meaning |
| --- | --- |
| `x0` | The estimate of the model's states, as `state_estimate()` reports it. |
| `d0` | The estimate of the disturbance, as `disturbance_estimate()` reports it (default: 0). |

- `gains();`: Returns the innovation gain M in force (MATLAB®'s Mx), dense. The predictor gain is A·M.

```cpp
constexpr Matrix<NX, NY, T> gains() const;
```

- `set_gains(M_new);`: Replaces the innovation gain, such as one for another noise or other poles on the same model.

```cpp
constexpr bool set_gains(const Matrix<NX, NY, T>& M_new);
```

The estimate stays. `Law<kRes, T>` has no `set_gains`, since its gain is a constant of the type. An observer that reports the NIS refuses every gain: the innovation covariance S = C P Cᵀ + H R Hᵀ it whitens readings with depends on the gain through P, so a gain of its own would leave `nis()` and a gate reading the old design's S. Install a redesign with `set_gains(res)`, which brings its S.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `M_new` | The innovation gain. |

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite, on an observer of a Kalman design (one that reports the NIS), and, on a `constexpr` design's `::Tunable`, for a nonzero where the design's gain is exactly 0 (such as the row of a delay state).

- `set_gains(result);`: Installs another design of the same sizes, in any scalar, with its model and its gain.

```cpp
template<typename R>
constexpr bool set_gains(const R& result);
```

Use it for a plant identified again or a noise tuned again at run time. The estimate, the anchor, and the last input stay. The design's model is of its own sample time, so from then on the observer runs at that one. An observer that was not `valid()` starts on the design, as the constructor does.

On an observer that reports the NIS, the design is of the Kalman kind, and its noise and covariance give the NIS from then on. The box on the disturbance estimate stays: `set_limits` moves it.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design, from `design::kalman` or `design::observer`. |

Returns: True when it is in force. False, with nothing changed, for a failed design, an entry that is not finite, and, on a `constexpr` design's `::Tunable`, for a nonzero where its design has an exact 0.

- `operating_point();`: Returns the operating point the observer runs about: the plant's states, inputs, and outputs there.

```cpp
constexpr design::OperatingPoint<NXP, NUP, NY, T> operating_point() const;
```

It is the point the design took, or the last `set_operating_point`. It has the plant's sizes, without the delay states and the measured disturbance that the observer's model adds.

- `set_operating_point(op);`: Moves the operating point of the observer's model, with the estimate kept.

```cpp
template<size_t GX, size_t GU, size_t GY, typename U>
constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op);
```

The readings and the inputs from then on are about the new point. It is the plant's point, as `design::linearize` and `design::trim` hold it: the observer places it on its own model, u in each input delay state, y in each late reading's, and 0 for a measured disturbance. `.x` or `.u` left out is 0. The observer reads `.y`, so a point without it does not compile, and neither does a `.x` or a `.u` of another size than the plant's.

With a disturbance model the anchor keeps its difference from the point, and so moves with it until the next `anchor`.

The function is absent on a design without a point, and on `Law<kRes, T>`, whose point is a constant of the type.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `op` | The new point, in any scalar. |

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite.

- `anchor(x_t, u_t, x_ref, u_ref);`: Moves the anchor that the observer stores its estimate relative to, with the estimate kept.

```cpp
constexpr void anchor(const ColVec<NXE, T>& x_t,
                      const ColVec<NU, T>& u_t,
                      const ColVec<NXE, T>& x_ref = ColVec<NXE, T>{},
                      const ColVec<NU, T>& u_ref = ColVec<NU, T>{});
```

A law with a disturbance model calls this with its steady-state target. The anchor's disturbance becomes the current estimate of d. With a planned trajectory the target is taken about a reference point, whose own motion over the period goes into the next `predict`, so it need not be a trajectory of the model.

| Argument | Meaning |
| --- | --- |
| `x_t` | State of the anchor, the target's, absolute about an operating point. |
| `u_t` | Input of the anchor, the target's, absolute about an operating point. |
| `x_ref` | State of the reference point, a difference from the target (default: 0, a setpoint). |
| `u_ref` | Input of the reference point, a difference from the target (default: 0). |

- `anchor_state();`: Returns the anchor's state, absolute about an operating point (with a disturbance model).

```cpp
constexpr auto anchor_state() const;
```

- `anchor_input();`: Returns the anchor's input, absolute about an operating point (with a disturbance model).

```cpp
constexpr auto anchor_input() const;
```

- `anchor_disturbance();`: Returns the anchor's disturbance (with a disturbance model).

```cpp
constexpr const ColVec<ND, T>& anchor_disturbance() const;
```

## Returned types

### `ObserverLimits`

Holds a filter's limits: the box its disturbance estimate d̂ is clamped into.

`ObserverResult::limits` holds the box a design's `DisturbanceLimits` gave, and the runtimes, `FixedGainObserver` and `KalmanFilter`, read it with `limits()` and move it with `set_limits(lim)`: `auto l = obs.limits(); l.disturbance.upper(0) = 2.0F; obs.set_limits(l);`.

| Field | Type | Meaning |
| --- | --- | --- |
| `disturbance` | `Bounds<ND, T>` | Bounds on the disturbance estimate d̂, in d's units (from `DisturbanceLimits`; unbounded without one). |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `S` | The observer's sizes (`ObserverShape`, its noise inputs left out): its states, the model's then the nd disturbance states, its inputs, a measured disturbance's after u, and its outputs. |
| `T` | Scalar type (default: float). |
| `StoreKind` | Where the model and the gain are stored, less the shape and the scalar, which the observer gives it (`StoreKind::of<S, T>`): members by default, and `HeldObserver`<Parts> names what they hold beyond the model and the gain. `Law<kRes, T>` names the store that holds them as constants. |

## Algorithm

The observer runs the innovation gain M in the current form:

$$
\hat x \leftarrow A \hat x + B u, \qquad
   \hat x \leftarrow \hat x + M\,(y - C \hat x - D u) .
$$

The error after an update evolves as $e[k|k] = (I - M C) A\, e[k-1|k-1]$, and the eigenvalues of that matrix are the design's error poles, `ObserverResult::e`. The predictor gain is $L = A M$, and $A - L C$ has the same eigenvalues.

## References

- "Digital Control of Dynamic Systems" (Franklin, Powell & Workman, 1998), §8.2 (current estimator)
- "Disturbance Models for Offset-Free Model-Predictive Control" (Pannocchia & Rawlings, 2003), AIChE Journal 49(2)
- "Optimal State Estimation" (Simon, 2006), §5.3 (steady-state Kalman filter)
