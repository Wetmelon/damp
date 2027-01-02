# TickJitter

Fires each tick of a sampled simulation late, by a seeded random time up to a peak.

Header <damp/simulation/sampled_options.hpp>, Kind design::kind::TickJitter, Category Analysis and simulation

## Description

Tick k reads the plant at k·Ts + δₖ, δₖ uniform on [0, peak): the interrupts ahead of it. Its command takes effect from there, an `InputDelay` later if there is one, and the law itself is told nothing, as on target. The time the tick is handed is the one it fired at. The same seed gives the same ticks. The plant holds 0 until the first tick fires, or an `OperatingPoint`'s `.u`. A peak that is negative, not finite, or not below Ts makes the run fail (`success` false).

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
    // Each tick up to 20 ms late, by the same times on every run of seed 7
    const auto run = sim::simulate_sampled(tank, level, tick, sim::FixedStepSolver(sim::RK4<1>{}, kTs / 10.0), kTs,
                                           ColVec{0.0}, {0.0, 60.0}, design::TickJitter{.peak = 0.02, .seed = 7});
    return run.success;
}
```

## Fields

```cpp
design::TickJitter{.peak = …, .seed = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.peak` | `double` | The latest a tick fires after its instant [s], 0 ≤ peak < Ts (default 0). |
| `.seed` | `uint64_t` | The random stream's seed (default 1). |

## Simulations

`sim::simulate_sampled`, `sim::simulate_lti_siso`, `sim::simulate_multirate`, `sim::simulate_two_rate`, `sim::simulate_two_rate_lti`.
