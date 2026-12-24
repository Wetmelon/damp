# ActuatorLimits

Bounds the command u, per input.

Header <damp/design/actuator_limits.hpp>, Kind design::kind::ActuatorLimits, Category Limits

## Description

Without this option the inputs are unbounded, and an end left out is unbounded too. Write each end as a flat brace list with one entry per input. The braces give the input count and the scalar type: `ActuatorLimits{.lower = {-12.0}, .upper = {12.0}}` for one input, `ActuatorLimits{.lower = {0.0, -1.0}, .upper = {40.0, 1.0}}` for two, or `ActuatorLimits{.upper = {40.0, 1.0}}` for two bounded above alone. Entries of mixed types (such as `{0, 1.5}`) need the count named, `ActuatorLimits<2>{...}`. A count other than the design's inputs (1 on a SISO law) does not compile.

```cpp
// A heater: the command, a duty cycle, stays in [0, 1]
constexpr double kTs = 1.0; // [s]
constexpr auto kHeat = design::pid(design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0}, kTs, design::SIMC{.tau_c = 4.0},
                                   design::ActuatorLimits{.lower = {0.0}, .upper = {1.0}});
static constinit Law<kHeat, float>::Tunable heater; // ::Tunable holds its limits as members

float heater_tick(float r, float y) {
    return heater.step(r, y); // inside [0, 1], the integral held against the clamp
}
bool derate() { // at run time, a weaker supply: at most 80 %
    auto lim = heater.limits();
    lim.actuator.upper[0] = 0.8f;
    return heater.set_limits(lim); // false, and nothing changed, for a box that is not one
}
```

How a design applies the limits is on that design's page: an LQ law or a PID clamps its command, and an MPC's QP constrains it. `set_limits()` changes them at run time (`StateFeedbackLimits::actuator`, `MPCLimits::actuator`, `limits().actuator` of each SISO law, `RelayLimits::actuator`). Use `back_calculate()` to report a stage that clamps after the law. Every design refuses an end that is NaN or ±Inf, or a lower end above its upper one, with `DesignStatus::invalid_parameter`. `design::relay_test` also refuses limits that clip a relay level.

The other limits are options of their own: `ActuatorRateLimits` for the command's rate, `DemandLimit` for what an LQ gain's outer terms ask of one state, `IntegralAction::limits` for LQ integrators, and `OutputLimits` and `StateLimits` for an MPC.

Note

Compare with MATLAB®'s mpc object's ManipulatedVariables Min/Max.

## Fields

```cpp
design::ActuatorLimits{.lower = {…}, .upper = {…}}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.lower` | `T[NU]` | Lowest command per input [units of u]; left out, unbounded. |
| `.upper` | `T[NU]` | Highest command per input [units of u]; left out, unbounded. |

## Designs

- `design::adrc`

Clamps the command `step()` returns. The ESO runs on the clamped command, so its disturbance estimate does not wind up behind the clamp.

- `design::esc`

Clamps the input `step()` returns, û plus the dither. The operating point û, the law's memory, stays inside them too.

- `design::esc_mppt`

- `design::lag`

Clamps the output `step()` returns, and the section's recursion runs on that clamped output, so it holds at the clamp.

- `design::lead`

Clamps the output `step()` returns, and the section's recursion runs on that clamped output, so it holds at the clamp.

- `design::lead_lag`

Clamps the output `step()` returns. The last section's recursion runs on that clamped output, so a lag's slow pole holds at the clamp instead of charging toward its DC gain. The sections before the last run on their own outputs.

- `design::mpc`

Hard limits on `u` over the control horizon, as MATLAB®'s are by default. Left out, `u` is unbounded.

- `design::pid`

Clamps the command `step()` returns, and the integral holds against that clamp.

- `design::pr`

Clamps the command `step()` returns, and the resonators hold against that clamp.

- `design::relay_test`

The relay's command is clamped into them. Both relay levels, `u_bias + d⁺` and `u_bias − d⁻`, must lie inside the box or on its ends, because a clipped level is not the `d` that `Kᵤ = 4d/(πa)` uses. The autotuner's `set_limits()` moves the box at run time (`RelayLimits::actuator`).

- `design::smc`

Clamps the command `step()` returns. The controller keeps only the last error, for the backward difference ė, so the clamp winds nothing up.

- `design::smith_predictor`

The primary's. The command `step()` returns is the primary's, clamped into them, and the primary's memory holds against that clamp. Both models run on the clamped command.

- `design::state_feedback`

Clamps the command `control()` returns, per input. The integrators hold against that clamp, and the filter and the delay states run on the clamped command. The gain is the same without it (Guide: Limits and anti-windup).

- `design::stsmc`

Clamps the command `step()` returns, and the integral state `v` holds against that clamp (conditional integration).
