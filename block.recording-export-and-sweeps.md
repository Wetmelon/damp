# Recording, export, and sweeps

Records named signals from a tick while a sampled simulation runs, and names a run's signals. Writes an array of doubles as a NumPy .npy file. Writes a simulation's whole trace to a CSV or a .npy file in one call. Runs one SIL over many cases: the corners of a tolerance table, hardware variants, or operating points. Smooths a log with a Kalman filter: the estimate at each step from every reading, before and after it.

Header <damp/simulation/recorder.hpp>, Header <damp/simulation/npy_export.hpp>, Header <damp/simulation/trace_export.hpp>, Header <damp/simulation/sweep.hpp>, Header <damp/simulation/smoother.hpp>, Category Analysis and simulation

## Overview

What to do with a run once it has run: look inside the law while it ticks, keep the run in a file, run it again over a table of plants, or reconstruct the state from a log of the target. All of it is host only, `#include <damp/workbench.hpp>`. Which call for which job:

- a signal inside the tick, an error or an estimate its command does not show: give the tick a `sim::Recorder&` as its last parameter and write `record("name", value)`; the run keeps it in `signals`;

- a run to a file: `sim::write_csv(path, run, names)` for a spreadsheet or pandas, and `sim::write_npy(path, run)` for a long, dense run, read back with `numpy.load`; `sim::write_npy_f64` writes an array of your own;

- one SIL over many plants, a Monte Carlo or the corners of a tolerance table: `sim::corners` or `sim::samples` give the plants, `sim::sweep` runs them, and `Sweep::worst` names the case with the largest of a measure;

- a log from the target: `sim::smooth` runs the filter the firmware runs over its inputs and readings, then back (a Rauch–Tung–Striebel smoother), for the state at each step from every reading.

#### Example

```cpp
// A tank's level under a PI every 0.1 s, its error recorded from inside the tick
constexpr double kTs = 0.1; // [s]
constexpr auto kPi =
    design::pid(design::Parallel{.Kp = 2.0, .Ki = 0.2}, kTs, design::ActuatorLimits{.lower = 0.0, .upper = 1.0});

PIController<double> pi{kPi};
// inflow less outflow
const auto tank = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec{u[0] - (0.1 * x[0])}; };
const auto level = [](const ColVec<1>& x) { return x; };
const auto tick = [&](double t, const ColVec<1>& y, sim::Recorder& record) {
    const double r = t < 30.0 ? 2.0 : 3.0; // [m] a step at 30 s
    record("error [m]", r - y[0]);
    return pi.step(r, y[0]);
};
const auto run = sim::simulate_sampled(
    tank, level, tick, sim::FixedStepSolver(sim::RK4<1>{}, kTs / 10.0), kTs, ColVec{0.0}, {0.0, 60.0});

// One file: the time, the level, the inflow, each tick's reading and command, and the error
const bool written = sim::write_csv("tank.csv", run, {.y = {"level [m]"}, .u = {"inflow [m/s]"}});
```

A dense run, a converter's ripple or a high-rate IMU log, is too long for an HTML plot. Write it as a .npy file and read it in Python with `numpy.load`: a run whole with `write_npy`, or an array of your own with `write_npy_f64`. The file is NumPy's format 1.0, little-endian, in C order, of float64.

One row per recorded sample, one column per signal, in the order

- the time,

- a hybrid run's mode,

- the states, outputs, and inputs,

- a two-rate run's held reference, and

- from a sampled simulation, what its ticks held at that sample: the readings, the commands, and the signals recorded (Recorder).

A tick's value is held from its tick to the next, as the input is: the sample at a tick's instant ends the period before it.

A sweep is a list of named cases and a function that runs one and returns its measures: `sim::sweep` runs them all, and `Sweep::worst` names the case with the largest of a measure, so a SIL fails on the worst corner by name.

```cpp
// run(m): a SIL of the loop on the motor m; check(ok, claim): prints FAIL: and the claim when ok is false
struct Motor { double K; double tau; };
const Motor nominal{.K = 2.0, .tau = 0.5};
const auto  motors = sim::corners(nominal, {
    sim::Tolerance{.name = "K", .field = &Motor::K, .lower = -0.2, .upper = 0.2},
    sim::Tolerance{.name = "tau", .field = &Motor::tau, .lower = -0.3, .upper = 0.1},
});
const auto result = sim::sweep(motors, [](const Motor& m) { return analysis::step_info(run(m), 0, {0.0, 1.0}, 50.0); });
const auto worst = result.worst([](const auto& info) { return info.overshoot; });
// worst->name: "K +20 %, tau -30 %"
check(worst && worst->value.overshoot < 10.0, "the worst corner overshoots under 10 %");
```

The cases need not come from a table: operating points, references, or tilts are cases with a name each. Variants whose designs differ are different types, one `Law<kRes, T>` each, so they are a call per variant, and their results make the Sweep's cases (examples/control/pid).

A run starts from a law of its own, constructed in it: one that keeps its memory, its run-time gains, or its limits from the last case makes the cases depend on their order.

`sim::smooth` runs a `KalmanFilter`, an `ExtendedKalmanFilter`, or an `UnscentedKalmanFilter` over a recorded sequence of inputs and readings, then runs the Rauch–Tung–Striebel recursion back over what the filter stored.

## sim::Signal

Holds a signal recorded from inside a tick: a value each time the tick wrote it.

| Field | Type | Meaning |
| --- | --- | --- |
| `name` | `std::string` | Its name. |
| `t` | `std::vector<double>` | [s] The time of each tick that wrote it. |
| `value` | `std::vector<double>` | What each of them wrote. |

## sim::Recorder

Records a tick's internal signals by name; a sampled simulation hands one to a tick that takes it.

A tick with a `Recorder&` as its last parameter writes the signals its return value does not show, once per tick each, and the result keeps them (`SimulationResult::signals`), where `write_csv`, `write_npy`, and `plot::plot_simulation` read them. It records in double, whatever the precision of the run or the law.

```cpp
// law: a heater's Law<kRes, float> designed with an InputDisturbance; r: the reference [°C]
const auto tick = [&](double t, const ColVec<1, float>& y, sim::Recorder& record) {
    const float p = law.step(r, y);
    record("disturbance estimate [W]", law.disturbance_estimate());
    return p;
};
```

- `operator()(name, value);`: Writes `value`, of any arithmetic type, on the signal `name` at this tick.

```cpp
template<typename V>
void operator()(std::string_view name, const V& value);
```

- `at(t);`: Moves to the tick at time `t`; the simulation calls it, not the tick.

```cpp
void at(double t);
```

- `take();`: Returns the signals recorded, in the order they were first written, and keeps none.

```cpp
std::vector<Signal> take();
```

## sim::SignalNames

Names a run's states, outputs, and inputs, for a CSV's header and a figure's legend.

A name left out is the signal's letter and index: x0, y1, u0.

| Field | Type | Meaning |
| --- | --- | --- |
| `x` | `std::vector<std::string>` | The states' names. |
| `y` | `std::vector<std::string>` | The outputs' names. |
| `u` | `std::vector<std::string>` | The inputs' names. |

## sim::Case

Holds a value with a name: a plant of a sweep, its measures, or a run on a figure.

| Field | Type | Meaning |
| --- | --- | --- |
| `name` | `std::string` | Its name. |
| `value` | `P` | The value. |

## sim::Tolerance

Varies a parameter of a plant about its nominal value, its ends relative to it.

| Field | Type | Meaning |
| --- | --- | --- |
| `name` | `std::string` | The parameter's name, for the cases' names. |
| `field` | `?` | The parameter, a member of the plant's struct: `&Motor::K`. |
| `lower` | `T` | The lowest it goes, relative to its nominal value: −0.2 for −20 % (default 0). |
| `upper` | `T` | The highest it goes, relative to its nominal value: 0.2 for +20 % (default 0). |

## sim::Sweep

Holds the measures of each case of a sweep, named as the cases are.

| Field | Type | Meaning |
| --- | --- | --- |
| `cases` | `std::vector<Case<M>>` | Each case's measures, in the order they ran. |

- `worst(measure);`: Returns the case with the largest `measure`, one that is not finite counting as the largest.

```cpp
template<typename F>
damp::optional<Case<M>> worst(F&& measure) const;
```

| Argument | Meaning |
| --- | --- |
| `measure` | M → number, or a pointer to a member of M. |

Returns: The case, its name, and all its measures; nullopt from an empty sweep, so a SIL that checks it fails where nothing ran.

## sim::SmoothingResult

Holds a smoothed log: the estimate and its covariance at each step, from every reading, and the filter's beside them.

Every vector has one entry per step. `sim::write_csv` and `sim::write_npy` take it as they take a run, with the time and the smoothed states as its columns.

| Field | Type | Meaning |
| --- | --- | --- |
| `t` | `std::vector<T>` | [s] The time of each step, k·Ts. |
| `x` | `std::vector<ColVec<NX, T>>` | The smoothed estimate, from every reading. |
| `P` | `std::vector<Matrix<NX, NX, T>>` | The covariance of the smoothed estimate's error. |
| `x_filtered` | `std::vector<ColVec<NX, T>>` | The filter's estimate, from the readings up to that step. |
| `P_filtered` | `std::vector<Matrix<NX, NX, T>>` | The covariance of the filter's estimate's error. |
| `success` | `bool` | false, with every vector empty, for a filter that is not `valid()` or stops being valid during the run, or an `UnscentedKalmanFilter` whose weights give its centre point a negative weight. |

## Functions

- `sim::write_npy_f64(path, shape, data);`: Writes a float64 array, in C order, as a .npy file.

```cpp
bool write_npy_f64(std::string_view path,
                   const std::vector<std::size_t>& shape,
                   const std::vector<double>& data);
```

| Argument | Meaning |
| --- | --- |
| `path` | Output path (e.g. "`buck_trace`.npy"). |
| `shape` | Dimension sizes (e.g. {N, C} for N samples × C channels). |
| `data` | Row-major (C-order) length = product(shape). |

Returns: true on success (false on a shape/size mismatch, I/O error, or a big-endian host).

- `sim::write_csv(path, run, names);`: Writes a run as a CSV: a header row with the signals' names, then a row per recorded sample.

```cpp
template<typename Run>
bool write_csv(std::string_view path, const Run& run, const SignalNames& names = {});
```

The columns are in the order above: the time, a hybrid run's mode, the states, outputs, and inputs, a two-rate run's reference, and a sampled run's readings, commands, and recorded signals. Each number is the shortest text that reads back as the same value, with a decimal point in every locale, and the text is UTF-8. The folder must exist.

```cpp
// run: what simulate_sampled returned, for a heater's temperature under its power
const bool written = sim::write_csv("plots/control/heater_lqg.csv", run, {.y = {"T [°C]"}, .u = {"P [W]"}});
```

| Argument | Meaning |
| --- | --- |
| `path` | Output path. |
| `run` | A `SimulationResult`, a `TwoRateSimulationResult`, a `HybridSimulationResult`, or a `SmoothingResult`. |
| `names` | The states', outputs', and inputs' names (default x0, y0, u0, …). |

Returns: true when the file was written whole.

- `sim::write_npy(path, run);`: Writes a run as one float64 array of a row per sample and a column per signal, `write_csv`'s columns without their names.

```cpp
template<typename Run>
bool write_npy(std::string_view path, const Run& run);
```

| Argument | Meaning |
| --- | --- |
| `path` | Output path. |
| `run` | A `SimulationResult`, a `TwoRateSimulationResult`, a `HybridSimulationResult`, or a `SmoothingResult`. |

Returns: true when the file was written whole (`write_npy_f64`).

- `sim::corners(nominal, tolerances);`: Returns the 2ⁿ corner plants of a table of n tolerances, every parameter at one end or the other.

```cpp
template<typename P, typename T, std::size_t N>
std::vector<Case<P>> corners(const P& nominal, const Tolerance<P, T> (&tolerances)[N]);
```

Each is named after its changes, "K +20 %, tau -30 %". The nominal plant is not among them. A closed loop's worst case need not be at a corner; `samples` looks inside the box. More than 16 tolerances, past 65 536 corners, do not compile: sample those.

| Argument | Meaning |
| --- | --- |
| `nominal` | The nominal plant, a struct of parameters. |
| `tolerances` | The parameters that vary, written in the call or a C array: `const Tolerance<Motor> table[]{…}`. |

- `sim::samples(nominal, tolerances, count, seed);`: Returns seeded samples of a table of tolerances, each parameter uniform between its ends and independent of the others.

```cpp
template<typename P, typename T, std::size_t N>
std::vector<Case<P>> samples(const P& nominal,
                             const Tolerance<P, T> (&tolerances)[N],
                             std::size_t count,
                             uint64_t seed);
```

| Argument | Meaning |
| --- | --- |
| `nominal` | The nominal plant, a struct of parameters. |
| `tolerances` | The parameters that vary, written in the call or a C array. |
| `count` | How many plants to draw. |
| `seed` | The draws' seed. |

- `sim::sweep(cases, run);`: Runs `run` on every case and keeps what it returns, named.

```cpp
template<typename P, typename Run>
auto sweep(const std::vector<Case<P>>& cases, Run&& run);
```

| Argument | Meaning |
| --- | --- |
| `cases` | The cases: corners, samples, or a list of your own. |
| `run` | P → its measures: a `StepInfo`, a struct of your own, or the whole `SimulationResult`, whose cases `plot::plot_simulation` draws as a family. |

- `sim::smooth(filter, u, readings);`: Smooths a log: runs a Kalman filter over its inputs and readings, then the Rauch–Tung–Striebel recursion back over them.

```cpp
template<typename Filter, size_t NU, typename T, typename Readings>
    requires requires(Filter& f, const ColVec<NU, T>& v, const Readings& r, size_t k) {
        f.predict(v);
        f.covariance_factor();
        r(f, k);
    }
auto smooth(Filter filter, const std::vector<ColVec<NU, T>>& u, const Readings& readings);
```

Smoothing estimates the state at each step from every reading, those after it included. On a log it gives the best reconstruction of what the plant did, for identification, tuning, or a post-mortem. The filter is a `KalmanFilter`, an `ExtendedKalmanFilter`, or an `UnscentedKalmanFilter`, as the firmware runs it, at its estimate and covariance before the first step. It is taken by value: the one passed is not changed.

Each step k calls `readings(filter, k)`, which applies that step's readings with the filter's own updates, any number of them and of any kind, then predicts with `u[k]`, the input the plant held from step k to k + 1. The last step's input is not used. The smoothed estimate at the last step is the filter's.

```cpp
// y[k] and u[k] read from a log at kTs; the angle is read on each step
ExtendedKalmanFilter ekf{Pendulum{}, kTs, {.Q = Qc}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
const auto smoothed = sim::smooth(ekf, u, [&](auto& f, size_t k) { f.update(angle, y[k], r); });
(void)sim::write_csv("pendulum_smoothed.csv", smoothed, {.x = {"theta", "omega"}});
```

| Argument | Meaning |
| --- | --- |
| `filter` | The filter, at its estimate and covariance before the first step. |
| `u` | The input of each step, held from that step to the next. |
| `readings` | Callable `readings(filter, k)` that applies step k's readings with the filter's updates. |

Returns: The smoothed estimates and covariances, the filter's beside them; empty, with `success` false, for a filter that is not `valid()` or stops being valid.

#### Algorithm

The forward pass stores at each step the filtered estimate $\hat x_k$ and the factor of its covariance $P_k$, the predicted $\hat x^-_{k+1}$ and $P^-_{k+1}$, the transition $\Phi_k$, and a factor W of the step's process noise, $P^-_{k+1} = \Phi_k P_k \Phi_k^\top + W W^\top$. The backward pass computes

$$
G_k = P_k \Phi_k^\top (P^-_{k+1})^{-1}, \qquad
   \hat x^s_k = \hat x_k + G_k (\hat x^s_{k+1} - \hat x^-_{k+1}),
$$

$$
P^s_k = (I - G_k \Phi_k) P_k (I - G_k \Phi_k)^\top + G_k W W^\top G_k^\top + G_k P^s_{k+1} G_k^\top ,
$$

which is $P_k + G_k (P^s_{k+1} - P^-_{k+1}) G_k^\top$ as a sum of squares: the factor of $P^s_k$ is that of the three blocks side by side, by Householder reflections, as the filters keep theirs, so it stays a covariance in float. A direction the predicted covariance does not span (a state known exactly) takes no correction.

- `KalmanFilter`: $\Phi_k$ is the model's A, and $W W^\top = G Q G^\top$.

- `ExtendedKalmanFilter`: $\Phi_k$ is the filter's own, the RK4 step's Jacobian at $\hat x_k$, and $W W^\top = \Phi_k \tfrac{T_s}{2} Q_c \Phi_k^\top + \tfrac{T_s}{2} Q_c$. On a discrete model (`DiscreteModel`) $\Phi_k = \partial f/\partial x$ at $\hat x_k$, from the model's jacobian(x, u) or central differences, and $W W^\top = Q_d$, the covariance per step.

- `UnscentedKalmanFilter`: the unscented smoother, with the cross-covariance $C_k = P_k \bar\Phi_k^\top$ from the filter's own sigma points. $\bar\Phi_k = D \tilde S^{-1}$ is the step's statistical linearization, D the points' first differences about $\tilde S$, the factor they are drawn from, and W holds the rest of the predicted covariance, $Q_d$ among it on a discrete model, whose points are drawn from $P_k$ itself. This takes 2·NX + 1 steps of the model per step again.

#### References

- "Maximum likelihood estimates of linear dynamic systems" (Rauch, Tung & Striebel, 1965), AIAA Journal 3(8)
- "Unscented Rauch–Tung–Striebel smoother" (Särkkä, 2008), IEEE TAC 53(3)
- "Bayesian Filtering and Smoothing" (Särkkä, 2013), ch. 8 and 9
