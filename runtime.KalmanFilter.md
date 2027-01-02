# KalmanFilter

Runs the recursive Kalman filter of a linear model, which propagates the estimate and its covariance each tick.

Header <damp/estimation/kalman_filter.hpp>, Category Kalman filters and observers

## Description

Use it where the gain cannot be constant: a reading whose noise or geometry changes, several sensors at different rates, or a start from an uncertain estimate. Where the readings arrive every period with a constant noise, run the same design on `FixedGainObserver`. Its gain is constant, and at 10 states and 6 outputs it takes about 6 % of this filter's multiply-accumulates per tick, with no square root.

Call `predict(u)` once per period with the input the plant receives over it, and an update for each reading:

```cpp
// A cart: x = [position, speed], u = force per unit mass, y = its position from a rangefinder
constexpr double     kTs = 0.01;
constexpr StateSpace kCart{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr auto       kRes = design::kalman(kCart, kTs, design::KalmanNoise{.Q = diag(0.0, 0.5), .R = 1e-4});
static constinit KalmanFilter kf{kRes.as<float>()}; // a failed design does not compile

// Each tick: the rangefinder, a wheel's speed when one arrived, then the force for the next period
float tick(float range, bool wheel_read, float wheel_speed) {
    kf.update(ColVec{range}); // the model's own reading, with its C, D, and R
    if (wheel_read) {
        kf.update(ColVec{wheel_speed}, Matrix{{0.0F, 1.0F}}, Matrix{{0.01F}}); // another sensor: y = C·x + v, its R
    }
    const float u = (-4.0F * kf.state()[0]) - (3.0F * kf.state()[1]); // a law on the estimate
    kf.predict(ColVec{u});                                              // to the next sample
    return u;
}
```

`step(y, u)` is both in one call: predict with the input applied over the last period, then update. Without a design, build the filter from a discrete model and its noise: `KalmanFilter kf{sys, {.Q = Q, .R = R}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}`, a start left out being 0 and the identity.

The Φ, B, C, and D given to a tick are each a dense Matrix, a `PatternMatrix`, whose zeros and ones are known at compile time, or a `ConstMatrix`, whose every entry is. A zero of the last two costs nothing and a one no multiply, for the same estimate to rounding.

An update is refused, with the estimate and the covariance unchanged, for a reading that is not finite, an R that is not positive semidefinite, or an innovation covariance C·P·Cᵀ + R that is singular. `last_status()` says whether the last reading was taken. A `predict` with a Φ, a B, or a Q of its own is refused where one is not usable, and `last_status()` says so until the next update.

An R given to an update should be positive definite, but for a reading with no noise of its own, whose row is 0. One that is singular because the readings' noises depend on each other, such as V·Vᵀ with fewer columns than readings, is indefinite to rounding about once in a hundred, and that update is refused. Raise each variance of such an R by 1e-4 of itself in `float`, or by 1e-12 in `double`: an update does not do it, as it would cost every tick code. The design and `set_measurement_noise(R)` do, for the model's own R.

`nis()` reads the normalized innovation squared of the last reading, νᵀ S⁻¹ ν with S = C·P·Cᵀ + R, and `log_likelihood()` its Gaussian log-likelihood. Every update takes an `InnovationGate` after its R, `kf.update(y, C, R, {.max_nis = 11.34F})`, and rejects a reading whose NIS passes it (`rejected`, nothing changed). `set_process_noise(Q)` and `set_measurement_noise(R)` replace the noise at run time, except on `Law<kRes, T>::Recursive`. A design's `DisturbanceLimits` clamps the disturbance estimate after each update taken, and leaves the covariance as it is.

The initial covariance, Q, and R may be singular: a state known exactly, or a noise input with no variance. A reading with no noise of its own is a perfect measurement, and the estimate then agrees with it to rounding. It is refused only where the state it reads is already known exactly.

`valid()` is false for a filter from a failed design, or from a model whose Ts is not finite and positive or whose P₀, Q, or R is not positive semidefinite and finite. None of these compiles when constant-evaluated. At run time `predict` then changes nothing, and every update is refused. A `reset(x0, P0)` with a good P₀ makes the filter valid again, unless its model or its noise is what failed.

#### Time-varying model

A model that is linear in the state, with an A known at run time, keeps this filter: `predict(u, Phi)` takes the transition of each period, where an `ExtendedKalmanFilter` pays for an RK4 step, a Jacobian, and a series. A noise given each period costs what that saves. A model that `design::kalman` refuses, because one value of its A alone does not show every state, is built without a design:

```cpp
// A motor's load and inertia from its encoder: x = [θ, ω, a_d, γ], ω̇ = γ·i_q + a_d, a_d and γ random walks.
// A³ = 0, so Φ = I + A·Ts + A²·Ts²/2 exactly, with the measured i_q in two entries
inline constexpr auto kPhi = SparsityPattern<4, 4>::identity().values(0, 1, 1, 3).values(1, 2, 1, 2);

// each period: the encoder now, and the current held over the period before it
void tick(float angle, float iq) {
    constexpr float            ts = 1e-3F;
    constexpr float            h = 0.5F * ts * ts;
    PatternMatrix<kPhi, float> Phi;
    mat::set_block<0, 1>(Phi, Matrix{{ts, h, h * iq}});
    mat::set_block<1, 2>(Phi, Matrix{{ts, ts * iq}});
    kf.predict({}, Phi); // the input sits in Phi: none beside it
    kf.update(ColVec{angle});
}
```

#### Disturbance model and delays

A design with a disturbance model runs as one filter on the plant's states and the disturbance's, d last. `state_estimate()` reads the plant's states and `disturbance_estimate()` d. A design with an `InputDelay` or an `OutputDelay` holds the delay states among its states, after the plant's. An input's delay states are known exactly, so their covariance is zero.

#### Operating point

On a design about an operating point (a linearization as the plant, or an `OperatingPoint` option) the filter takes and reports absolute values: inputs, readings, estimates, `set_state(x)`, and `reset(x0, P0)`. Inside it works in deviations from the point, which keep their precision in float far from zero. `set_operating_point(op)` moves the point and keeps the estimate, and an `InitialEstimate`'s start, absolute. A `predict` with a Φ of its own is absent there.

#### Constant model

On a `constexpr` design, `Law<kRes, float>::Recursive` is this filter with the model and the noise as constants of the type. They take no RAM, and the products with A and C have no term for an exact zero. It is default-constructed only, at an estimate of 0 with the design's steady-state covariance. An update with another C runs dense.

## Designs

| Design | What it does |
| --- | --- |
| `kalman` | Designs a steady-state Kalman filter, which estimates a plant's states from noisy readings with a constant gain. |
| `observer` | Designs a state observer, which estimates a plant's states from its readings with a constant gain. |

## Construction

- `KalmanFilter();`: Constructs a filter with no design, which is not `valid()` until it is assigned one; `Law<kRes, T>::Recursive` is valid.

```cpp
constexpr KalmanFilter();
```

- `KalmanFilter(result);`: Constructs the filter from its design, in any scalar, at the design's start: its x̂₀ and P₀.

```cpp
template<ObserverShape SR, typename U, detail::FilterParts Init>
constexpr KalmanFilter(const design::KalmanResult<SR, U, Init>& result);
```

The estimate starts from the design's `InitialEstimate`, else 0, or the point on a design about one. The covariance starts from its `InitialCovariance`, else the design's steady-state P. `reset()` returns to both, which the filter holds as members: x̂₀ and P₀'s factor, NX + NX × NX entries. The design's Q and R are the noise. A design with a disturbance model gives a filter of its ND disturbance states, or, on a filter whose shape leaves nd out, states like any other. A failed design does not compile when constant-evaluated, and the error names its status. At run time `valid()` is false and the filter changes nothing.

| Argument | Meaning |
| --- | --- |
| `result` | The design, from `design::kalman` or `design::observer` with a `KalmanNoise`. |

- `KalmanFilter(StateSpace<NX, NU, NY, T, NW, NV> model, KalmanNoise<NW, NV, T> noise, Opts... opts...);`: Constructs the filter from a discrete model and its noise, `KalmanFilter kf{sys, {.Q = Q, .R = R}}`.

```cpp
template<typename... Opts>
constexpr KalmanFilter(const StateSpace<NX, NU, NY, T, NW, NV>& model,
                       const design::KalmanNoise<NW, NV, T>& noise,
                       const Opts&... opts);
```

The model's own reading, which `update(y)` takes, has the covariance H·R·Hᵀ. A continuous model, a noise or a covariance that is not positive semidefinite and finite, or a start that is not finite, does not compile when constant-evaluated. At run time `valid()` is false and the filter changes nothing.

| Argument | Meaning |
| --- | --- |
| `model` | The discrete model (Ts > 0). |
| `noise` | The noise: Q the covariance added per step on the inputs of G, R the covariance of each reading on the inputs of H. |
| `opts` | The start, which `reset()` returns to: an `InitialEstimate` (left out, 0) and an `InitialCovariance` (left out, the identity), in any order, at most one of each kind. |

- `KalmanFilter(StateSpace<NX, NU, NY, T, NWP, NVP> model, KalmanNoise<NW, NV, T> noise, Opts... opts...);`: Constructs the filter from a discrete model that names no noise inputs.

```cpp
template<size_t NWP, size_t NVP, typename... Opts>
constexpr KalmanFilter(const StateSpace<NX, NU, NY, T, NWP, NVP>& model,
                       const design::KalmanNoise<NW, NV, T>& noise,
                       const Opts&... opts);
```

A model with no G has noise on every state (G = I, Q is NX × NX), and one with no H on every reading (H = I, R is NY × NY), as `design::kalman` reads it. The arguments are otherwise those of the form above.

| Argument | Meaning |
| --- | --- |
| `model` | The discrete model (Ts > 0). |
| `noise` | The noise: Q the covariance added per step, R the covariance of each reading. |
| `opts` | The start: an `InitialEstimate` and an `InitialCovariance`, in any order, at most one of each kind. |

## Object functions

| Member | What it is |
| --- | --- |
| `predict(u)` | Carries the estimate and its covariance over one period, with the input applied over it. |
| `predict(u, Φ)``predict(u, Φ, Q)``predict(u, Φ, B, Q)` | The same with this period's own transition, noise, and input matrix, for a linear model that changes at run time. |
| `update(y)``update(y, gate)` | Corrects with the model's own reading, with its C, D, and R; with a gate, rejects one whose NIS passes it. |
| `update(y, C, R)``update(y, C, D, R)` | Corrects with another reading, y = C·x + v or C·x + D·u + v; an `InnovationGate` may follow R. |
| `step(y, u)``step(y, u, gate)` | One tick: predicts with the input applied over the last period, updates with the model's own reading, behind a gate or not, and returns the estimate. |
| `state()``state_estimate()``disturbance_estimate()` | The estimate of every state, of the model's states, and of the disturbance. |
| `covariance()``covariance_factor()` | The error covariance P, and its triangular factor S, P = S·Sᵀ. |
| `innovation()``nis()``log_likelihood()``last_status()` | The last reading's innovation, its NIS and log-likelihood, and whether it was taken, refused, or rejected. |
| `model()``sample_time()` | The discrete model and its Ts. |
| `process_noise()``set_process_noise(Q)``measurement_noise()``set_measurement_noise(R)` | Q per step and the R of the model's own reading, and each replaced at run time. |
| `set_state(x)``reset(x0)``reset(x0, P0)` | The estimate overwritten; a restart from an estimate, with the start's P₀ or a covariance of its own. Each returns false, with nothing changed, for a value that is not finite or not a covariance. |
| `reset()` | A return to the design's start, x̂₀ and P₀ (its `InitialEstimate` and `InitialCovariance`, else 0 and P∞). |
| `operating_point()``set_operating_point(op)` | The plant's point the filter runs about, and the point moved with the estimate kept. |
| `disturbance_limits()``set_limits(opts...)` | The box the disturbance estimate is clamped into after each update, the design's `DisturbanceLimits`, as that option; moves it at run time. |
| `valid()` | Whether the filter runs: its design succeeded, or its model and noise are usable. |

- `predict(u);`: Propagates the estimate and the covariance over one period with the input `u`.

```cpp
constexpr void predict(const ColVec<NU, T>& u);
```

`u` is the input the plant receives over the period. The updates' feedthrough D·u takes it until the next predict. A filter that is not `valid()` changes nothing.

The input is not tested: one that is not finite makes the estimate not finite, and every reading after it is refused until a reset. Check it first, with `damp::isfinite`, where it can be.

- `predict(u, Phi);`: Propagates the estimate and the covariance over one period with the input `u` and the transition Φ of this period, for a linear model whose A changes at run time.

```cpp
template<typename PhiMatrix = Matrix<NX, NX, T>>
constexpr void predict(const ColVec<NU, T>& u, const PhiMatrix& Phi);
```

The model's B and its process noise per step stay in force, and only A is replaced, for this period alone: `model()` and `predict(u)` keep the filter's own. Pass `{}` for `u` where the input sits in Φ and the model has none to add.

Φ is the discrete transition, which you form: $e^{A T_s}$ of a continuous A held over the period. Where A is nilpotent the series ends, and Φ has a closed form in a few entries. Φ is on every state of the filter, its delay and disturbance states included, as an update's C is.

A filter that is not `valid()`, and a Φ that is not finite, are refused: nothing changes, `valid()` included, and `last_status()` is `refused` until the next update. The input is not tested, as in `predict(u)`.

The function is absent on a filter about an operating point. A new Φ there could act on the state, as an update's C does, or on its deviation from the point, as the design's A does, and the two differ by (Φ − I)·`x_op`.

| Argument | Meaning |
| --- | --- |
| `u` | The input the plant receives over the period, which the updates' D·u takes until the next predict. |
| `Phi` | The transition over the period, NX × NX: a Matrix, or a `PatternMatrix` or a `ConstMatrix`, whose zeros and ones cost nothing. |

- `predict(u, Phi, Q);`: Propagates over one period with the transition Φ and the process noise Q of this period.

```cpp
template<typename PhiMatrix = Matrix<NX, NX, T>>
constexpr void predict(const ColVec<NU, T>& u, const PhiMatrix& Phi, const Matrix<NW, NW, T>& Q);
```

Q is what `set_process_noise` takes, the covariance added per step on the inputs of G, and holds for this period alone. It is factored on each call, which costs more than the rest of the prediction: where the noise is fixed, leave it out. From a density Qc on the rate of the state, the trapezoidal rule that `ExtendedKalmanFilter` integrates by is `quadratic_form(Phi, Qh) + Qh` with Qh = Qc·Ts/2, on a model without a G.

It is refused as the form without Q is, and for a Q that is not positive semidefinite and finite.

| Argument | Meaning |
| --- | --- |
| `u` | The input the plant receives over the period. |
| `Phi` | The transition over the period, NX × NX: a Matrix, a `PatternMatrix`, or a `ConstMatrix`. |
| `Q` | The covariance added over the period on the inputs of G, NW × NW, positive semidefinite. |

- `predict(u, Phi, B, Q);`: Propagates over one period with the whole model of this period: the transition Φ, the input matrix B, and the process noise Q.

```cpp
template<typename PhiMatrix = Matrix<NX, NX, T>, typename BMatrix = Matrix<NX, NU, T>>
constexpr void predict(const ColVec<NU, T>& u,
                       const PhiMatrix& Phi,
                       const BMatrix& B,
                       const Matrix<NW, NW, T>& Q);
```

It is the form for a linear time-varying plant whose input gain changes too. To keep the model's noise, pass `process_noise()`. It is refused as the form without B is, and for a B that is not finite.

| Argument | Meaning |
| --- | --- |
| `u` | The input the plant receives over the period. |
| `Phi` | The transition over the period, NX × NX: a Matrix, a `PatternMatrix`, or a `ConstMatrix`. |
| `B` | The discrete input matrix over the period, NX × NU: as Phi, any of the three. |
| `Q` | The covariance added over the period on the inputs of G, NW × NW, positive semidefinite. |

- `update(y);`: Corrects the estimate with the model's own reading, whose C, D, and noise are the model's.

```cpp
constexpr void update(const ColVec<NY, T>& y);
```

`innovation()` then gives the innovation of this reading. A refused reading changes nothing, and `last_status()` says so.

| Argument | Meaning |
| --- | --- |
| `y` | The reading. |

- `update(y, gate);`: Corrects the estimate with the model's own reading unless its NIS passes the gate's threshold.

```cpp
constexpr void update(const ColVec<NY, T>& y, const design::InnovationGate<T>& gate);
```

A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS that failed. The update forms the NIS before it applies any row of the reading.

| Argument | Meaning |
| --- | --- |
| `y` | The reading. |
| `gate` | The largest NIS taken, a χ² quantile for NY degrees of freedom: `{.max_nis = 9.21F}` rejects 1 % of good readings of 2 entries. |

- `update(y, C, R);`: Corrects the estimate with a reading of any size, y = C·x + v, such as a second sensor's.

```cpp
template<size_t NY2, typename CMatrix = Matrix<NY2, NX, T>>
constexpr void update(const ColVec<NY2, T>& y, const CMatrix& C, const Matrix<NY2, NY2, T>& R);
```

Use it too for a reading whose noise or geometry changes, or for a part of the model's outputs. A refused reading changes nothing, and `last_status()` says so.

| Argument | Meaning |
| --- | --- |
| `y` | The reading, NY2 entries. |
| `C` | Output matrix of the reading on the filter's states, NY2 × NX: a Matrix, or a `PatternMatrix` or a `ConstMatrix`, whose zeros and ones cost nothing. |
| `R` | Covariance of the reading's noise, positive definite. A row with no variance is taken too, as a perfect measurement. |

- `update(y, C, D, R);`: Corrects the estimate with a reading of any size that has a feedthrough, y = C·x + D·u + v.

```cpp
template<size_t NY2, typename CMatrix = Matrix<NY2, NX, T>, typename DMatrix = Matrix<NY2, NU, T>>
constexpr void update(const ColVec<NY2, T>& y,
                      const CMatrix& C,
                      const DMatrix& D,
                      const Matrix<NY2, NY2, T>& R);
```

u is the input of the last `predict`. A refused reading changes nothing, and `last_status()` says so.

| Argument | Meaning |
| --- | --- |
| `y` | The reading, NY2 entries. |
| `C` | Output matrix of the reading on the filter's states, NY2 × NX: a Matrix, a `PatternMatrix`, or a `ConstMatrix`. |
| `D` | Feedthrough of the input, NY2 × NU: as C, any of the three. |
| `R` | Covariance of the reading's noise, positive definite. A row with no variance is taken too, as a perfect measurement. |

- `update(y, C, R, gate);`: Corrects the estimate with a reading y = C·x + v unless its NIS passes the gate's threshold.

```cpp
template<size_t NY2, typename CMatrix = Matrix<NY2, NX, T>>
constexpr void update(const ColVec<NY2, T>& y,
                      const CMatrix& C,
                      const Matrix<NY2, NY2, T>& R,
                      const design::InnovationGate<T>& gate);
```

A reading the gate rejects changes nothing, `last_status()` is `rejected`, and `nis()` gives the NIS that failed.

| Argument | Meaning |
| --- | --- |
| `y` | The reading, NY2 entries. |
| `C` | Output matrix of the reading on the filter's states, NY2 × NX: a Matrix, a `PatternMatrix`, or a `ConstMatrix`. |
| `R` | Covariance of the reading's noise, positive definite, as an update takes it. |
| `gate` | The largest NIS taken, a χ² quantile for NY2 degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings of 3 entries. |

- `update(y, C, D, R, gate);`: Corrects the estimate with a reading y = C·x + D·u + v unless its NIS passes the gate's threshold.

```cpp
template<size_t NY2, typename CMatrix = Matrix<NY2, NX, T>, typename DMatrix = Matrix<NY2, NU, T>>
constexpr void update(const ColVec<NY2, T>& y,
                      const CMatrix& C,
                      const DMatrix& D,
                      const Matrix<NY2, NY2, T>& R,
                      const design::InnovationGate<T>& gate);
```

- `step(y, u);`: Runs one tick, given the reading first and then the last input: predicts with the input, then corrects with the model's own reading.

```cpp
constexpr Estimate step(const ColVec<NY, T>& y, const ColVec<NU, T>& u);
```

With one input and one output, the two swapped compile too, so mind the order.

When the reading is refused the prediction stands, and `last_status()` says so. A filter that is not `valid()` returns the estimate as it was.

| Argument | Meaning |
| --- | --- |
| `y` | The reading taken now. |
| `u` | The input applied over the period before it. |

Returns: The estimate, as `state()` gives it.

- `step(y, u, gate);`: Runs one tick with the reading behind a gate: predicts with the last input, then corrects with the model's own reading unless its NIS passes the gate's threshold.

```cpp
constexpr Estimate step(const ColVec<NY, T>& y,
                        const ColVec<NU, T>& u,
                        const design::InnovationGate<T>& gate);
```

When the gate rejects the reading the prediction stands, and `last_status()` is `rejected`.

| Argument | Meaning |
| --- | --- |
| `y` | The reading taken now. |
| `u` | The input applied over the period before it. |
| `gate` | The largest NIS taken, a χ² quantile for NY degrees of freedom, as `update(y, gate)` takes it. |

Returns: The estimate, as `state()` gives it.

- `state();`: Returns the estimate of the filter's states, the ND disturbance states last.

```cpp
constexpr Estimate state() const;
```

It is absolute about an operating point, and is then formed on the call and returned by value. Otherwise it is returned by reference.

- `state_estimate();`: Returns the estimate of the model's states, without the ND disturbance states, absolute about an operating point.

```cpp
constexpr ColVec<NXE, T> state_estimate() const;
```

- `disturbance_estimate();`: Returns the estimate of the disturbance, the last ND states: a number where the model has one, else a `ColVec`, with no entries when ND = 0.

```cpp
constexpr auto disturbance_estimate() const;
```

With an `InputDisturbance` it is in the units of u and adds to u.

- `covariance();`: Returns the covariance P of the estimate's error, formed from its factor on each call.

```cpp
constexpr Matrix<NX, NX, T> covariance() const;
```

- `covariance_factor();`: Returns the factor S of the covariance, P = S·Sᵀ, lower triangular, with a zero row for a state known exactly.

```cpp
constexpr const Matrix<NX, NX, T>& covariance_factor() const;
```

- `last_status();`: Returns whether the last update took its reading (`ok`), refused it (`refused`), or its gate rejected it (`rejected`), with the estimate and the covariance unchanged.

```cpp
constexpr UpdateStatus last_status() const;
```

A `predict` with a Φ of its own that is refused sets `refused` too, until the next update.

- `nis();`: Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last reading taken or rejected, S = C·P·Cᵀ + R: 0 before any.

```cpp
constexpr T nis() const;
```

- `log_likelihood();`: Returns the Gaussian log-likelihood of the last reading taken or rejected, −½(NIS + log det S + n·log 2π) for a reading of n entries: 0 before any.

```cpp
constexpr T log_likelihood() const;
```

Summed over a log, it is what the prediction-error method maximizes to identify a parameter or to tune Q and R. The update keeps √det S as a product of the rows' standard deviations, so a reading whose det S is past the scalar's range (far below 10⁻³⁸ in float, as from many rows of microradian noise) gives the NIS term alone.

- `innovation();`: Returns the innovation y − C·x̂ − D·u of the last `update(y)` taken or rejected.

```cpp
constexpr const ColVec<NY, T>& innovation() const;
```

It is 0 before the first. A reading its gate rejects leaves its own here, the one that failed. A refused reading leaves it as it was, and so does a reading with a C of its own.

- `model();`: Returns the filter's discrete model.

```cpp
constexpr const StateSpace<NX, NU, NY, T, NW, NV>& model() const;
```

- `sample_time();`: Returns the model's sample time [s], the period of a `predict(u)`.

```cpp
constexpr T sample_time() const;
```

- `process_noise();`: Returns the covariance Q of the process noise per step, on the inputs of G.

```cpp
constexpr const Matrix<NW, NW, T>& process_noise() const;
```

- `measurement_noise();`: Returns the covariance R of the model's own reading, on the inputs of H.

```cpp
constexpr const Matrix<NV, NV, T>& measurement_noise() const;
```

- `set_process_noise(Q);`: Replaces the process-noise covariance Q per step, on the inputs of G, for an adaptive Q or tuning on the device.

```cpp
constexpr bool set_process_noise(const Matrix<NW, NW, T>& Q);
```

Q is factored once, here. One that is not positive semidefinite and finite is refused: false, and nothing changed. The estimate, the covariance, and `valid()` are kept. It does not compile on `Law<kRes, T>::Recursive`, whose noise is a constant of the type.

| Argument | Meaning |
| --- | --- |
| `Q` | The covariance added per step on the inputs of G, NW × NW, positive semidefinite. |

Returns: true when the covariance was taken.

- `set_measurement_noise(R);`: Replaces the covariance R of the model's own reading, on the inputs of H, for an adaptive R or tuning on the device.

```cpp
constexpr bool set_measurement_noise(const Matrix<NV, NV, T>& R);
```

H·R·Hᵀ is factored once, here. An R that is not positive semidefinite and finite is refused: false, and nothing changed. The estimate, the covariance, and `valid()` are kept. A reading with a C of its own brings its R to each update. It does not compile on `Law<kRes, T>::Recursive`, whose noise is a constant of the type.

| Argument | Meaning |
| --- | --- |
| `R` | The covariance of each reading on the inputs of H, NV × NV, positive semidefinite. |

Returns: true when the covariance was taken.

- `set_state(x);`: Overwrites the estimate, as `state()` reports it, with the covariance and the last input kept.

```cpp
constexpr bool set_state(const ColVec<NX, T>& x);
```

Use it between updates to clamp the estimate to a physical bound or to wrap an angle.

| Argument | Meaning |
| --- | --- |
| `x` | The estimate, as `state()` reports it. |

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite.

- `reset();`: Returns the filter to its start: the estimate to x̂₀ and the covariance to P₀, with the noise kept.

```cpp
constexpr void reset();
```

x̂₀ is the design's `InitialEstimate`, else 0, or the operating point; P₀ its `InitialCovariance`, else its steady-state P. A filter built from a model returns to its own, else to 0 and the identity. The last input (0, or the point's u), the innovation, the last status, and the last reading's NIS are forgotten.

- `reset(x0);`: Restarts the filter from an estimate, with the covariance `reset()` returns to.

```cpp
constexpr bool reset(const ColVec<NX, T>& x0);
```

That P₀ is the design's `InitialCovariance`, else its steady-state P, or the one the filter was built with. What is forgotten and what is kept are as in `reset(x0, P0)`.

| Argument | Meaning |
| --- | --- |
| `x0` | The estimate, as `state()` reports it. |

Returns: True when the filter restarted. False, with nothing changed, for an x0 with an entry that is not finite, and on a filter built with a P0 that is not a covariance: give it one, `reset(x0, P0)`.

- `reset(x0, P0);`: Restarts the filter from an estimate and its covariance, with the noise and the start kept.

```cpp
constexpr bool reset(const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0);
```

The last input, the innovation, and the last status are forgotten. A later `reset()` returns to the design's start, not to these. A filter that was not `valid()` for the P0 it was built with is valid after it.

| Argument | Meaning |
| --- | --- |
| `x0` | The estimate, as `state()` reports it. |
| `P0` | Its covariance, positive semidefinite; it may be singular. |

Returns: True when the filter restarted. False, with nothing changed, for an x0 with an entry that is not finite, and for a P0 that is not symmetric, positive semidefinite, and finite.

- `operating_point();`: Returns the operating point the filter runs about: the plant's states, inputs, and outputs there.

```cpp
constexpr design::OperatingPoint<NXP, NUP, NY, T> operating_point() const;
```

It is the point the design took, or the last `set_operating_point`. It has the plant's sizes, without the delay states that the filter's model adds.

- `set_operating_point(op);`: Moves the operating point of the filter's model, with the estimate and its covariance kept.

```cpp
template<size_t GX, size_t GU, size_t GY, typename U>
constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op);
```

The readings and the inputs from then on are about the new point. It is the plant's point, as `design::linearize` and `design::trim` hold it: the filter places it on its own model, u in each input delay state and y in each late reading's. `.x` or `.u` left out is 0. The filter reads `.y`, so a point without it does not compile, and neither does a `.x` or a `.u` of another size than the plant's.

The function is absent on a design without a point, and on `Law<kRes, T>::Recursive`, whose point is a constant of the type.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `op` | The new point, in any scalar. |

Returns: True when it is in force. False, with nothing changed, for an entry that is not finite.

- `disturbance_limits();`: Returns the limits the disturbance estimate is clamped into after each update: the design's `DisturbanceLimits`, or the last ones `set_limits` took. An end without a limit is ∓`max()`.

```cpp
constexpr design::DisturbanceLimits<ND, T> disturbance_limits() const;
```

- `set_limits(opts...);`: Changes the limits the disturbance estimate is clamped into, from the next update taken on.

```cpp
template<typename... Opts>
constexpr bool set_limits(const Opts&... opts);
```

It takes a `DisturbanceLimits`, one entry per disturbance state at each end given; an end left out is unbounded. To move one end, change it on what `disturbance_limits()` returns, and pass it back. A filter without a disturbance model has no such limits: this does not compile on one, nor on `Law<kRes, T>::Recursive`, whose box is a constant of the type.

Note

One context owns an estimator: call this between ticks, from the context that runs them (Guide: Who owns a law).

Returns: True when they are in force. False, with nothing changed, for an end that is NaN or ±Inf, or a lower end above its upper one.

- `valid();`: Returns true when the filter runs: its design succeeded, or its model is discrete with a noise and an initial covariance that are positive semidefinite.

```cpp
constexpr bool valid() const;
```

## Related functions

- `reading_variance(asd, noise_bandwidth);`: Computes the variance of one reading from its sensor's noise density, for the diagonal of `KalmanNoise::R`.

```cpp
template<typename T>
    requires damp::is_floating_point_v<T>
constexpr T reading_variance(T asd, T noise_bandwidth);
```

`asd` is the sensor's white-noise amplitude spectral density, one-sided, in units/√Hz as datasheets give it. `noise_bandwidth` is the equivalent noise bandwidth (ENBW) B of the filter the reading passes through before it is sampled, in Hz: the width of the ideal filter that passes the same noise power. The reading's variance is

$$
\sigma^2 = \int_0^\infty \mathrm{ASD}^2\,|H(f)|^2\,df = \mathrm{ASD}^2 \cdot B .
$$

| The sensor's filter | B |
| --- | --- |
| first order, −3 dB at f_c | (π/2)·f_c |
| second-order Butterworth, −3 dB at f_c | ≈ 1.11·f_c |
| an average over T (integrate and dump) | 1/(2T), the case behind MATLAB®'s R/Ts |
| otherwise | the noise bandwidth the datasheet gives |

The usual mistake is passing the −3 dB cutoff in place of B: it understates σ², by π/2 ≈ 1.57 for a first-order filter. The bandwidth is an argument, so a density is never scaled by Ts on its own.

Readings filtered below the Nyquist frequency are correlated from one sample to the next. A filter that takes them as white over-trusts them: model the sensor's filter as states of the plant, or raise σ².

Several readings combine on R's diagonal:

```cpp
constexpr double kAccelB = 1.57 * 50.0; // a first-order filter at 50 Hz
constexpr double kGyroB = 1.11 * 40.0;  // a second-order Butterworth at 40 Hz
constexpr design::KalmanNoise noise{
    .Q = Qc,
    .R = diag(reading_variance(2.0e-3, kAccelB), reading_variance(1.0e-4, kGyroB)),
};
```

Nothing is guarded: a NaN, or a negative bandwidth, reaches R, which the design refuses (`DesignStatus::bad_weights`).

| Argument | Meaning |
| --- | --- |
| `asd` | The noise's one-sided amplitude spectral density [units/√Hz]. |
| `noise_bandwidth` | The equivalent noise bandwidth B of the sensor's filter [Hz]. |

Returns: The variance of one reading [units²].

## Template arguments

| Argument | Meaning |
| --- | --- |
| `S` | The filter's sizes (`ObserverShape`): its states, the model's then the nd disturbance states, its inputs, its outputs, and its noise inputs, the columns of G and H. |
| `T` | Scalar type (default: float). |
| `StoreKind` | Where the model and the noise are stored, less the shape and the scalar, which the filter gives it (`StoreKind::of<S, T>`): members by default. `Law<kRes, T>::Recursive` names the store that holds them as constants. |

## Algorithm

The filter computes

$$
\hat x \leftarrow A \hat x + B u, \qquad P \leftarrow A P A^\top + G Q G^\top
$$

in `predict`, and in an update

$$
K = P C^\top (C P C^\top + R)^{-1}, \qquad
   \hat x \leftarrow \hat x + K (y - C \hat x - D u), \qquad
   P \leftarrow (I - K C) P .
$$

It holds the lower-triangular factor S of the covariance, $P = S S^\top$, and never P itself. A covariance stored as P loses its small eigenvalues once its condition number passes about 1/ε, which a prior far wider than a reading's noise reaches in float. The factor holds the square of that range. `predict` triangularizes $[A S,\ G Q^{1/2}]$ by Householder reflections. An update whitens the reading with the factor of its R, then applies Carlson's triangular update one row at a time.

## References

- "Optimal State Estimation" (Simon, 2006), §5.1
- "Discrete square root filtering: a survey of current techniques" (Kaminski, Bryson & Schmidt, 1971), IEEE TAC 16(6)
- "Fast triangular formulation of the square root filter" (Carlson, 1973), AIAA Journal 11(9)
