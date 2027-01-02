# ActuatorRateLimits

Bounds how fast the command moves, its slew rate, per input, in the input's units per second.

Header <damp/design/actuator_limits.hpp>, Kind design::kind::ActuatorRateLimits, Category Limits

## Description

The limit is a rate in continuous time, as the designs' weights and noise densities are and as a `SlewLimiter`'s rates are: `ActuatorRateLimits{.lower = -20.0, .upper = 20.0}` lets one input move at most 20 units per second either way. Each tick bounds its move $\Delta u = u_k - u_{k-1}$ to $[\text{lower}, \text{upper}] \cdot T_s$, or to the limits times `dt` on a `PIDController::step(r, y, dt)`. At `Ts = 0.01 s` the example moves at most 0.2 per tick.

```cpp
// A heater whose duty cycle moves at most 0.05 per second either way, inside [0, 1]
constexpr double kTs = 1.0; // [s]
constexpr auto kHeat = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::SIMC{.tau_c = 4.0},
                                   design::ActuatorLimits{.lower = 0.0, .upper = 1.0},
                                   design::ActuatorRateLimits{.lower = -0.05, .upper = 0.05});
static constinit Law<kHeat, float> heater;
float heater_tick(float r, float y) {
    return heater.step(r, y); // within 0.05 of the last command, and inside [0, 1]
}
```

The input count and the scalar come from the ends, as for `ActuatorLimits`. An end left out is unbounded over any period. So is an end at or past `max()/4`, or one whose product with the period would reach it, and no product overflows.

On a law's tick, the command is clamped into both `u_prev + [lower, upper] * Ts` and the `ActuatorLimits`. Here `u_prev` is the law's last command, the `u_sat - u_ff` given to `back_calculate()`, or the `u` given to `track()`. The law's memory holds against that clamp as it does against the `ActuatorLimits`.

A matrix design pays for this limit only when you give it. An MPC's QP then carries the `NC * NU` rows on Δu, and an LQ law the clamp and the record of `u_prev`. Without it, an MPC shapes its moves with `MPCCost::Rdu` alone. A limit given but left unbounded keeps the rows and the clamp, so that `set_limits()` can change it at run time, in the same units per second: it takes this option, and `actuator_rate_limits()` returns it.

A SISO law's `::Dense` runtime always holds a move limit, unbounded without one. It costs two comparisons a tick, and RAM for the box and `u_prev`. The `Law` of a `constexpr` design holds one only when given, as a constant of the type, and its `::Tunable` as a member.

Every design refuses an end that is NaN or ±Inf, or a lower end above its upper one, with `DesignStatus::invalid_parameter`. `set_limits()` refuses the same.

If `u_prev` lies outside the `ActuatorLimits` (after a limit change), the two boxes may not overlap. The `ActuatorLimits` then win: the command is their end nearest to the move's box. After construction and `reset()`, `u_prev` is 0. For a bumpless transfer, record another with `back_calculate()`.

Note

Compare with MATLAB®'s mpc object's ManipulatedVariables RateMin/RateMax, which are hard by default and expressed per sample period: a RateMax of r there equals r / Ts here.

## Fields

```cpp
design::ActuatorRateLimits{.lower = …, .upper = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.lower` | `detail::EndField<NU, T>` | Lowest rate per input [units of u/s]; left out, unbounded. |
| `.upper` | `detail::EndField<NU, T>` | Highest rate per input [units of u/s]; left out, unbounded. |

## Designs

- `design::actuator_map`

The actuator's, in its own unit per second. A step across a dead zone takes time under them.

- `design::adrc`

Limits the command's move, and the observer runs on that clamped command too.

- `design::augment`

The actuator's, on the sum.

- `design::feedforward`

The actuator's, on the sum. A step of r through a gain steps the command.

- `design::lag`

Limits the output's rate, and the recursion runs on that clamped output too.

- `design::lead`

Limits the output's rate, and the recursion runs on that clamped output too.

- `design::lead_lag`

Limits the output's rate. The last section's recursion runs on that clamped output too.

- `design::mpc`

Hard limits `Δu ∈ [lower, upper]·Ts` over the control horizon, so the plan is one a slew-limited actuator can follow, and a clamp on the move applied. The first move is from the held input `u_prev`. `set_limits()` changes them the same way.

- `design::nmpc`

The same, on the command's rate.

- `design::pid`

Limits the command's rate, and the integral holds against that clamp too.

- `design::pr`

Limits the command's rate, and the resonators hold against that clamp too.

- `design::series`

The actuator's, on the filter's output.

- `design::smc`

Limits the command's rate, which turns the relay's jumps between `±k/b₀` into ramps.

- `design::smith_predictor`

The primary's. The primary holds against that clamp, and both models run on the clamped command.

- `design::state_feedback`

Clamps the command's move from `u_prev`, the law's share of the input applied last tick. That is `u_sat − u_ff` from `back_calculate()`, else the last command.

- `design::stsmc`

Limits the command's rate, and `v` holds against that clamp too.
