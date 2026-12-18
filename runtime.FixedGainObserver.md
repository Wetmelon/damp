# FixedGainObserver

Runs a state observer with a constant gain: a steady-state Kalman gain, one that places the error poles, or one you give.

Header <damp/estimation/fixed_gain_observer.hpp>, Category Estimation

## Description

It runs any design of `design::kalman` or `design::observer`, and it is the estimator inside an LQG, an LQGI, and an MPC with a filter. Each tick costs two matrix-vector products for the prediction and two for the correction: at 10 states and 6 outputs, about 6 % of the multiply-accumulates of the recursive `KalmanFilter`, with no square root. Use `KalmanFilter` where the noise or C changes from one reading to the next, or where readings arrive at no fixed rate.

```cpp
constexpr double kTs = 0.01;
constexpr auto kRes = design::kalman(plant, kTs, design::KalmanNoise{.Q = Qc, .R = sigma2});
static constinit FixedGainObserver obs{kRes.as<float>()}; // a failed design does not compile
// each tick:
const auto& x_hat = obs.step(y, u_previous);
// or, for low latency:
obs.update(y);
u = law.step(obs.state());
obs.predict(u);
```

`predict(u)` takes the input the plant receives over the period, and `update(y)` the reading at its end. `step(y, u)` is both in one call. Call `predict` every tick, and `update` only when a reading arrives. A sensor read every few ticks then works with the same gain, and the estimate follows the model between readings.

A reading that is not finite, or whose innovation is not, is refused, and so is any reading on an observer that is not `valid()`. The estimate stays where `predict` left it, and `last_status()` says so. The last innovation, `innovation()`, is the first signal to check on a filter: compare its variance with the design's.

A failed design, or a continuous model (Ts = 0), does not compile when constant-evaluated. At run time `valid()` is false, the gain is zero, and the observer follows its model alone.

#### Disturbance model

A design with a disturbance model has the disturbance's ND states last. `state_estimate()` reads the model's states and `disturbance_estimate()` d. The observer stores the difference between the estimate and an anchor, a steady state near which the plant runs, so that what it stores stays small however far the plant is from zero. A law moves the anchor to its target (`anchor`), and everything the observer reports is absolute. `limit_disturbance` clamps d.

#### Delays and measured disturbances

A design with an `InputDelay` holds the delayed inputs v(k−1) … v(k−N) among its states, after the plant's. A design with a `MeasuredDisturbance` takes it as inputs after u: `predict` takes [u; d], with the d that the plant receives over the period.

#### Operating point

On a design about an operating point (a linearization as the plant, or an `OperatingPoint` option) the observer takes and reports absolute values: readings, inputs, estimates, limits, and anchor. Inside it works in deviations from the point, which keep their precision in float far from zero. `set_operating_point(op)` moves the point and keeps the estimate.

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

- `FixedGainObserver(result);`: Constructs the observer from its design, in any scalar, at an estimate of 0.

```cpp
template<typename U, size_t NW, size_t NV, size_t NDR, typename Spec, auto OP>
constexpr FixedGainObserver(const design::ObserverResult<NX, NU, NY, U, NW, NV, NDR, Spec, OP>& result);
```

The estimate of a design about an operating point starts at the point. A design with a disturbance model gives an observer of its ND disturbance states, or, on an observer declared with ND = 0, states like any other. A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and the gain is 0.

| Argument | Meaning |
| --- | --- |
| `result` | The design, from `design::kalman` or `design::observer`. |

- `FixedGainObserver(model, M, x0);`: Constructs the observer from a discrete model and an innovation gain of your own.

```cpp
template<size_t NW, size_t NV>
    requires(!Store::constant)
constexpr FixedGainObserver(const StateSpace<NX, NU, NY, T, NW, NV>& model,
                            const Matrix<NX, NY, T>& M,
                            const ColVec<NX, T>& x0 = ColVec<NX, T>{});
```

A continuous model (Ts = 0) does not compile when constant-evaluated. At run time `valid()` is false and the gain is 0. The constructor does not check that the gain is stabilizing: `design::observer` with an `ObserverGain` does.

| Argument | Meaning |
| --- | --- |
| `model` | The discrete model. |
| `M` | The innovation gain, x̂ ← x̂ + M·(y − C·x̂ − D·u), which is MATLAB®'s Mx. The predictor gain is A·M. |
| `x0` | Initial estimate (default: 0). |

- `FixedGainObserver(other);`: Constructs the same observer, with its state, in another scalar, or from a Law<kRes, T> onto members.

```cpp
template<typename U, typename S>
    requires(damp::is_same_v<Store, detail::HeldObserver<NX, NU, NY, T, S::about>>)
constexpr FixedGainObserver(const FixedGainObserver<NX, NU, NY, U, ND, S>& other);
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

- `update(y, u);`: Corrects the estimate with a reading, whose feedthrough takes the input you give.

```cpp
constexpr void update(const ColVec<NY, T>& y, const ColVec<NU, T>& u);
```

An input that is not finite is refused as a reading that is not finite is.

| Argument | Meaning |
| --- | --- |
| `y` | The reading. |
| `u` | The input the plant holds when the reading is taken. |

- `step(y, u);`: Runs one tick: predicts with the last input, then corrects with the reading.

```cpp
constexpr Estimate step(const ColVec<NY, T>& y, const ColVec<NU, T>& u);
```

| Argument | Meaning |
| --- | --- |
| `y` | The reading taken now. |
| `u` | The input applied over the period before it. |

Returns: The estimate, as `state()` gives it.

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

- `anchor_from_point(x_move, u_move, x_ref, u_ref);`: Moves the anchor as `anchor` does, given its difference from the operating point.

```cpp
constexpr void anchor_from_point(const ColVec<NXE, T>& x_move,
                                 const ColVec<NU, T>& u_move,
                                 const ColVec<NXE, T>& x_ref = ColVec<NXE, T>{},
                                 const ColVec<NU, T>& u_ref = ColVec<NU, T>{});
```

A steady-state target about the same point has this difference already, and it is taken with no rounding. Without an operating point it is the same as `anchor`.

| Argument | Meaning |
| --- | --- |
| `x_move` | State of the anchor less the point's. |
| `u_move` | Input of the anchor less the point's. |
| `x_ref` | State of the reference point, a difference from the target (default: 0, a setpoint). |
| `u_ref` | Input of the reference point, a difference from the target (default: 0). |

- `at_command();`: Returns the estimate as the observer stores it, a deviation from the operating point and from the anchor where it has them.

```cpp
constexpr const ColVec<NX, T>& at_command() const;
```

It is for a law that runs on the deviation. Read `state()`, `state_estimate()`, or `disturbance_estimate()` instead, which are absolute.

- `state();`: Returns the estimate of the observer's states, the ND disturbance states last, in absolute units.

```cpp
constexpr Estimate state() const;
```

With an operating point or a disturbance model it is formed on the call and returned by value. Otherwise it is returned by reference.

- `state_estimate();`: Returns the estimate of the model's states, without the ND disturbance states, in absolute units.

```cpp
constexpr ColVec<NXE, T> state_estimate() const;
```

- `operating_point();`: Returns the operating point the observer runs about: the plant's states, inputs, and outputs there.

```cpp
constexpr design::OperatingPoint<NXP, NUP, NY, T> operating_point() const;
```

It is the point the design took, or the last `set_operating_point`. It has the plant's sizes, without the delay states and the measured disturbance that the observer's model adds.

- `set_operating_point(op);`: Moves the operating point of the observer's model, with the estimate kept.

```cpp
template<size_t GX, size_t GU, size_t GY, typename U>
    requires(Store::point && !Store::constant)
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

- `disturbance_estimate();`: Returns the estimate of the disturbance, with no entries when ND = 0.

```cpp
constexpr ColVec<ND, T> disturbance_estimate() const;
```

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

- `model();`: Returns the observer's discrete model, dense.

```cpp
constexpr StateSpace<NX, NU, NY, T> model() const;
```

- `gains();`: Returns the innovation gain M in force (MATLAB®'s Mx), dense. The predictor gain is A·M.

```cpp
constexpr Matrix<NX, NY, T> gains() const;
```

- `innovation();`: Returns the innovation y − C·x̂ − D·u of the last reading that was taken.

```cpp
constexpr const ColVec<NY, T>& innovation() const;
```

It is 0 before the first, and a refused reading leaves it as it was.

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

- `limit_disturbance(lim);`: Clamps the disturbance estimate into `lim`, with the anchor kept (with a disturbance model).

```cpp
constexpr void limit_disturbance(const Bounds<ND, T>& lim);
```

- `set_gains(M_new);`: Replaces the innovation gain, such as one for another noise or other poles on the same model.

```cpp
constexpr bool set_gains(const Matrix<NX, NY, T>& M_new);
```

The estimate stays. `Law<kRes, T>` has no `set_gains`, since its gain is a constant of the type.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `M_new` | The innovation gain. |

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite, and, on a `constexpr` design's `::Tunable`, for a nonzero where the design's gain is exactly 0 (such as the row of a delay state).

- `set_gains(result);`: Installs another design of the same sizes, in any scalar, with its model and its gain.

```cpp
template<typename R>
    requires(!Store::constant && detail::observer_result_for<R, NX, NU, NY, ND, Store::about>)
constexpr bool set_gains(const R& result);
```

Use it for a plant identified again or a noise tuned again at run time. The estimate, the anchor, and the last input stay. The design's model is of its own sample time, so from then on the observer runs at that one. An observer that was not `valid()` starts on the design, as the constructor does.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The design, from `design::kalman` or `design::observer`. |

Returns: True when it is in force. False, with nothing changed, for a failed design, an entry that is not finite, and, on a `constexpr` design's `::Tunable`, for a nonzero where its design has an exact 0.

- `reset();`: Forgets the last input and the last status, with the estimate and the anchor kept.

```cpp
constexpr void reset();
```

The input returns to 0, or to the operating point's.

- `reset(x0, d0);`: Restarts the observer from an estimate, with the model, the gain, and the anchor kept.

```cpp
constexpr void reset(const ColVec<NXE, T>& x0, const ColVec<ND, T>& d0 = {});
```

The last input, the innovation and the last status are forgotten.

| Argument | Meaning |
| --- | --- |
| `x0` | The estimate of the model's states, as `state_estimate()` reports it. |
| `d0` | The estimate of the disturbance, as `disturbance_estimate()` reports it (default: 0). |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NX` | States of the observer: the model's, then the ND disturbance states. |
| `NU` | Inputs of the model, a measured disturbance's after u. |
| `NY` | Outputs of the model. |
| `T` | Scalar type (default: float). |
| `ND` | Disturbance states among the NX, last (default: 0). |
| `Store` | Where the model and the gain are stored: members by default. `Law<kRes, T>` names the type that holds them as constants. |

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
