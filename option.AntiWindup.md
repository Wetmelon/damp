# AntiWindup

Sets how fast a PID's integral term or a PR's resonant terms unwind after a clamp, and bounds them.

Header <damp/design/anti_windup.hpp>, Kind design::kind::AntiWindup, Category PID and PR

## Description

It acts on the law's memory: a PID's integral term I, or a PR's resonant terms. That memory enters the command with unit gain, so it is in u's units.

Without an `AntiWindup`, or with `.tracking_time = 0`, the law uses conditional integration: the memory holds its value where the next step would push a clamped command further past its limit. This is the default, as on the LQ laws (`IntegralAction`). A `.tracking_time` $T_t > 0$ uses back-calculation instead, which takes $\min(T_s / T_t, 1)$ of the clamp's excess out of the memory each tick. `.limits` clamps the memory itself, in u's units. Neither field changes the linear law, so this is an option and not one of the gains. The runtime keeps the tracking time beside the gains, and `set_gains()` retunes it.

An LQ design takes an `IntegralAction` instead. There the integrators themselves are the option, so their tracking time is a field of it, and its `.limits` bound $\xi \approx \int e\,dt$, which a gain row turns into u. The designs that take an `AntiWindup` refuse an `IntegralAction` at compile time, with a message that names `AntiWindup`. A tracking time that is negative or not finite, or `.limits` that are not a box, are refused with `DesignStatus::invalid_parameter`.

The same tracking time applies to the law's own limits (`ActuatorLimits` and `ActuatorRateLimits`) and to a clamp after the law, reported with `back_calculate(u_sat, u_ff)`. An input from another source, such as an operator or another law, is not a clamp: call `track(u, r, y)` while that source drives the plant.

Note

Compare with MATLAB®'s PID Controller block, where back-calculation gain Kb (internal saturation) and tracking gain Kt (external TR input, corresponding to `back_calculate`) are both ≈ 1/T_t. Damp uses one T_t for both, with T_t = 0 corresponding to the block's clamping method.

## Fields

```cpp
design::AntiWindup{.tracking_time = …, .limits = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.tracking_time` | `T` | Back-calculation tracking time T_t [s], ≥ 0; 0 (default) uses conditional integration (clamping). |
| `.limits` | `Bounds<1, T>` | Bounds on the memory itself [units of u]: a PID's I term, or the sum of a PR's resonant terms; unbounded if omitted. |

## Designs

- `design::pid`

Acts on the integral term I. Its tracking time is `PIDGains::tracking_time`, which `set_gains()` retunes, and its `.limits` clamp I (`PIDLimits::integral`). On a design about an operating point they are absolute, the bounds of `u_op` + I, as the command's are.

- `design::pr`

Acts on the resonant terms. Its tracking time is `PRGains::tracking_time`, which `set_gains()` retunes, and its `.limits` clamp the resonant terms' sum (`PRLimits::resonant`). Those limits must contain 0, because a resonant term has no constant part. A bound the oscillation reaches clips it, so set it beyond the amplitude the law needs in steady state: it guards against the resonators winding up in an open loop or a fault.

- `design::smith_predictor`

The primary PID's, as on `design::pid` with `SIMC`, `Parallel`, or `Standard`.

## References

- "Advanced PID Control" (Åström & Hägglund, 2006), §3.5: back-calculation and conditional integration
