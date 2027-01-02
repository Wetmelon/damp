# LateReadings

Runs an `ExtendedKalmanFilter` or an `UnscentedKalmanFilter` whose readings may arrive late, each applied at the time it was taken.

Header <damp/estimation/late_readings.hpp>, Category Kalman filters and observers

## Description

A GNSS fix, a camera's pose, or a reading over a slow bus describes the state of some periods ago. Give the filter to a `LateReadings` with how far back a reading may reach and the function h of each sensor, then tick it in the filter's place: `predict(u)` every period, `update(h, y, R)` for a reading taken now, and `update(h, y, R, age)` for one taken `age` seconds ago. The estimate is then what the filter would have given had every reading come on time, on a linear and a nonlinear model alike.

```cpp
// a cart from its acceleration command: x = [position, speed]
constexpr auto cart = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x[1], u[0]}; };
constexpr auto wheel = [](const ColVec<2, float>& x, const ColVec<1, float>&) { return ColVec{x[1]}; };  // every tick
constexpr auto camera = [](const ColVec<2, float>& x, const ColVec<1, float>&) { return ColVec{x[0]}; }; // up to 100 ms late

constexpr float  kTs = 0.01F;
constexpr Matrix kQc{{0.0F, 0.0F}, {0.0F, 0.1F}}; // a density on the acceleration [(m/s²)²·s]
static constinit LateReadings filter{ExtendedKalmanFilter{cart, kTs, {.Q = kQc}}, Lookback<10>{}, wheel, camera};

void tick(float accel, float speed) {
    filter.predict(ColVec{accel}); // the acceleration over the last period
    filter.update(wheel, ColVec{speed}, 1e-3F);
}

void on_camera(float position, float age) { // from the frame's time stamp: now less its epoch [s]
    filter.update(camera, ColVec{position}, 1e-4F, age);
}
```

#### Epoch

A reading's age is the time since it was taken, up to the last predict [s]: 0 is a reading taken now, as `update` without an age takes it. `reach()` is the oldest age now: 0 at the start and after a reset, then N periods once N predicts have run. A reading goes to the predict nearest to its age, over the steps' own `dt` where they differ, which errs by up to half a period of the state's motion. An age that is negative, or past `reach()` by more than half a period, is `refused`, with nothing changed.

#### Sensors

The type names the function h of every sensor, on time or late, as a late reading has the readings after it applied again. Each period holds one reading per function named. Name a function twice for a sensor that reads twice a period. A reading with no place left in its period is `refused`. An h with members, such as the position of the beacon a range is measured to, is held with its reading, and its type needs a default constructor.

#### Gates and refusals

A gate, a reading that is not finite, and an R that is not a covariance do what they do on the filter's `update`, judged at the reading's epoch: `last_status()` says so, and the estimate is unchanged. A reading that a gate rejected is still held, and is judged again when an earlier reading arrives after it.

#### Changing the filter

`filter()` is read only. There is no `set_state`: the next late reading would run the filter again without it. Wrap an angle in the reading's `residual(y, y_hat)`, not in the estimate.

#### Cost

The filter is held twice, with N inputs and N readings of each sensor, so RAM grows with the readings and not with N covariances. Every `predict` past the first N, and the readings of one period, run twice: once at the present and once at the oldest epoch. A late reading runs every predict held and their readings, at most N of each, however late it is, and holds one more filter on the stack. Give one `update` the readings that share an epoch, such as a fix's position and velocity, in one h. In float, a filter of 4 states with N = 10, a reading of 1 entry every period, and a late one of 2 takes 1.3 kB, where the filter alone takes 0.3 kB, and a late reading takes about 11 times as long as a period's predict and reading.

## Construction

- `LateReadings(filter, Lookback<N>, const Hs&......);`: Takes a filter at its start, how far back a late reading may reach, and the sensors' functions.

```cpp
constexpr LateReadings(const Filter& filter, Lookback<N>, const Hs&...);
```

| Argument | Meaning |
| --- | --- |
| `filter` | The filter, which is copied. |
| `lookback` | `Lookback<N>{}`: the most predicts back. |
| `sensors` | The h(x, u) of every sensor whose readings `update` will be given. Only their types are kept. |

## Object functions

| Member | What it is |
| --- | --- |
| `state()``covariance()``covariance_factor()` | The estimate now and its covariance. |
| `last_status()``nis()` | What the last `update` made of its reading. |
| `reach()` | The oldest age a reading may have now. |
| `filter()` | The filter at the present, for its model and its other accessors. |

- `state();`: Returns the estimate of the state now.

```cpp
constexpr const ColVec<NX, T>& state() const;
```

- `covariance();`: Returns the covariance P of the estimate's error now, formed from its factor on each call.

```cpp
constexpr Matrix<NX, NX, T> covariance() const;
```

- `covariance_factor();`: Returns the factor S of the covariance now, P = S·Sᵀ, lower triangular.

```cpp
constexpr const Matrix<NX, NX, T>& covariance_factor() const;
```

- `last_status();`: Returns whether the last reading was taken (`ok`), was refused (`refused`: unusable, too old, or with no place left in its period), or failed its gate (`rejected`).

```cpp
constexpr UpdateStatus last_status() const;
```

- `nis();`: Returns the normalized innovation squared of the last reading taken or rejected, at its own epoch: 0 before any.

```cpp
constexpr T nis() const;
```

- `reach();`: Returns the oldest age a reading may have now [s]: N periods, or fewer until N predicts have run since the start.

```cpp
constexpr T reach() const;
```

- `filter();`: Returns the filter at the present. After a late reading, its `last_status()` and `nis()` are those of the last reading applied again.

```cpp
constexpr const Filter& filter() const;
```

- `predict(u);`: Propagates the estimate over one sample time with the input `u`, as the filter's `predict(u)` does.

```cpp
constexpr void predict(const ColVec<NU, T>& u);
```

| Argument | Meaning |
| --- | --- |
| `u` | The input the plant holds over the period. |

- `predict(u, dt);`: Propagates the estimate over a step of `dt` with the input `u`, as the filter's `predict(u, dt)` does.

```cpp
constexpr void predict(const ColVec<NU, T>& u, T dt);
```

A dt that is not finite and positive changes nothing, and is no predict to count.

| Argument | Meaning |
| --- | --- |
| `u` | The input the plant holds over the step. |
| `dt` | The step [s], > 0. |

- `update(h, y, R);`: Corrects the estimate with a reading taken now, as the filter's `update(h, y, R)` does.

```cpp
template<typename H, size_t NY>
    requires Measurement<H, NX, NU, NY, T>
constexpr void update(const H& h, const ColVec<NY, T>& y, const Matrix<NY, NY, T>& R);
```

| Argument | Meaning |
| --- | --- |
| `h` | The sensor's function h(x, u), one of those named at construction. |
| `y` | The reading, NY entries. |
| `R` | Covariance of the reading's noise, positive semidefinite. |

- `update(h, y, R, gate);`: Corrects the estimate with a reading taken now unless its NIS passes the gate's threshold.

```cpp
template<typename H, size_t NY>
    requires Measurement<H, NX, NU, NY, T>
constexpr void update(const H& h,
                      const ColVec<NY, T>& y,
                      const Matrix<NY, NY, T>& R,
                      const design::InnovationGate<T>& gate);
```

| Argument | Meaning |
| --- | --- |
| `h` | The sensor's function h(x, u), one of those named at construction. |
| `y` | The reading, NY entries. |
| `R` | Covariance of the reading's noise, positive semidefinite. |
| `gate` | The largest NIS taken, a χ² quantile for NY degrees of freedom. |

- `update(h, y, R, age);`: Corrects the estimate with a reading taken `age` seconds ago.

```cpp
template<typename H, size_t NY>
    requires Measurement<H, NX, NU, NY, T>
constexpr void update(const H& h, const ColVec<NY, T>& y, const Matrix<NY, NY, T>& R, T age);
```

The filter runs again from the oldest epoch held, with this reading at its own. A refused reading changes nothing, and `last_status()` says so.

| Argument | Meaning |
| --- | --- |
| `h` | The sensor's function h(x, u), one of those named at construction. Its u is the input of the predict before the reading. |
| `y` | The reading, NY entries. |
| `R` | Covariance of the reading's noise, positive semidefinite. |
| `age` | Time since the reading was taken, up to the last predict [s], from 0 to `reach()`. |

- `update(h, y, R, age, gate);`: Corrects the estimate with a reading taken `age` seconds ago unless its NIS there passes the gate's threshold.

```cpp
template<typename H, size_t NY>
    requires Measurement<H, NX, NU, NY, T>
constexpr void update(const H& h,
                      const ColVec<NY, T>& y,
                      const Matrix<NY, NY, T>& R,
                      T age,
                      const design::InnovationGate<T>& gate);
```

| Argument | Meaning |
| --- | --- |
| `h` | The sensor's function h(x, u), one of those named at construction. |
| `y` | The reading, NY entries. |
| `R` | Covariance of the reading's noise, positive semidefinite. |
| `age` | Time since the reading was taken, up to the last predict [s], from 0 to `reach()`. |
| `gate` | The largest NIS taken, a χ² quantile for NY degrees of freedom. |

- `valid();`: Returns true when the filter runs, as its own `valid()` says.

```cpp
constexpr bool valid() const;
```

- `reset();`: Restarts the filter as its own `reset()` does, and forgets the inputs and the readings held.

```cpp
constexpr void reset();
```

- `reset(x0);`: Restarts the filter from an estimate, with the covariance it was constructed with.

```cpp
constexpr bool reset(const ColVec<NX, T>& x0);
```

| Argument | Meaning |
| --- | --- |
| `x0` | The estimate. |

Returns: False, with nothing changed, where the filter's `reset(x0)` refuses it.

- `reset(x0, P0);`: Restarts the filter from an estimate and its covariance.

```cpp
constexpr bool reset(const ColVec<NX, T>& x0, const Matrix<NX, NX, T>& P0);
```

| Argument | Meaning |
| --- | --- |
| `x0` | The estimate. |
| `P0` | Its covariance, positive semidefinite. |

Returns: False, with nothing changed, where the filter's `reset(x0, P0)` refuses them.

- `set_process_noise(Q);`: Replaces the process noise, for every predict still held too when a late reading runs them again.

```cpp
constexpr bool set_process_noise(const Matrix<NX, NX, T>& Q);
```

| Argument | Meaning |
| --- | --- |
| `Q` | The noise as the filter's constructor takes it. |

Returns: False, with nothing changed, for a Q that is not positive semidefinite and finite.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `Filter` | The filter, an `ExtendedKalmanFilter` or an `UnscentedKalmanFilter`. |
| `N` | Predicts held, the oldest epoch a late reading may have. |
| `Hs` | The sensors' functions h(x, u), in the order a period's readings are applied again. |

## Algorithm

The second filter stands N predicts back, with every reading up to there applied. A late reading is put among those held, and the trailing filter's copy runs forward over them to now. Nothing is approximated: each step is the filter's own, linearized at the estimate it would have had. Methods that keep no readings correct the present estimate through its correlation with the past one (Larsen's, and the retrodiction of Bar-Shalom), which is exact on a linear model at best.

## References

- "Incorporation of time delayed measurements in a discrete-time Kalman filter" (Larsen et al., 1998)
- "One-step solution for the multistep out-of-sequence-measurement problem in tracking" (Bar-Shalom et al., 2004)
