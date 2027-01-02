# LogStride

Records every n-th integration step of a sampled simulation, and the last of each control period.

Header <damp/simulation/sampled_options.hpp>, Kind design::kind::LogStride, Category Analysis and simulation

## Description

`LogStride{10}` on a solver that takes 20 steps a period records two samples a period. The steps count from the period's tick, across the arrival of a command an `InputDelay` holds back. Left out, every step is recorded, as with `LogStride{1}`. A stride of 0 is refused: the run records nothing and its `success` is false. What the law read, returned, and recorded is kept at every tick whatever the stride.

```cpp
// A tank's level under a PI every 0.1 s, the solver taking 10 steps a period
constexpr double kTs = 0.1; // [s]
constexpr auto kPi =
    design::pid(design::Parallel{.Kp = 2.0, .Ki = 0.2}, kTs, design::ActuatorLimits{.lower = 0.0, .upper = 1.0});

bool simulate() {
    PIController<double> pi{kPi};
    // inflow less outflow
    const auto tank = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec{u[0] - (0.1 * x[0])}; };
    const auto level = [](const ColVec<1>& x) { return x; };
    const auto tick = [&](double, const ColVec<1>& y) { return pi.step(2.0, y[0]); }; // [m] held at 2 m
    // Two samples a period, the 5th step and the 10th: a fifth of the rows
    const auto run = sim::simulate_sampled(tank, level, tick, sim::FixedStepSolver(sim::RK4<1>{}, kTs / 10.0), kTs,
                                           ColVec{0.0}, {0.0, 60.0}, design::LogStride{5});
    return run.success;
}
```

## Fields

```cpp
design::LogStride{.steps = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.steps` | `std::size_t` | Integration steps per recorded sample, at least 1 (default 1); 0 is refused. |

## Simulations

`sim::simulate_sampled`, `sim::simulate_lti_siso`, `sim::simulate_multirate`, `sim::simulate_two_rate`, `sim::simulate_two_rate_lti`.
