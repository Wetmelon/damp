# IntegralLimits

Bounds the integral's own share of the command, per input, in the command's units.

Header <damp/design/actuator_limits.hpp>, Kind design::kind::IntegralLimits, Category Limits

## Description

The share is what the law's integral adds to the command: a PID's I term, a PR's resonant sum, or $-K_\xi\,\xi$ of an LQ law with an `IntegralAction`. A range tighter than the `ActuatorLimits` leaves the other terms their part of the command. About an operating point it is the share alone, without `u_op`. Give one range per input. The count and the scalar come from the ends, as for `ActuatorLimits`, and an end left out is unbounded.

`design::pid`, `pr`, and `state_feedback` take it, and `design::smith_predictor` for its primary PID. At run time `set_limits()` takes it, and `integral_limits()` returns it. A PID's and a PR's term is clamped into new limits at once, and an LQ law's integrators at the next `predict()`, before the next command.

```cpp
// A drive hot after a long pull: the integral may hold at most 60 % of the command
bool derate_integral(PIDController<float>& pid) {
    return pid.set_limits(design::IntegralLimits{.lower = -0.6f, .upper = 0.6f}); // the other limits stay
}
```

#### On an LQ law

After the integrators' step, what their share is past the range comes off `ξ` through the map the anti-windup uses, $(\partial u / \partial \xi)^{+}$. A new gain keeps the range, since it is not a range on `ξ`. With one integrator and one input, a share of at most `s` is `ξ` within $\pm s / |K_\xi|$.

With as many integrators as inputs, each input's share is inside its range at every command, and an input inside its own keeps its share. With fewer integrators than inputs, one integrator moves several inputs' shares together: the law then holds the share nearest the ranges in least squares, which can stay past one. There `IntegralAction::paired_inputs` holds the paired inputs' ranges first. With `.paired_inputs` a share at its limit holds its own integrator, so another channel settles without error, as at a clamp of the command.

#### Errors

Every design refuses an end that is NaN or ±Inf, or a lower end above its upper one, with `DesignStatus::invalid_parameter`. `design::pr` also refuses limits that do not hold 0, as its terms have no constant part. `set_limits()` refuses the same, false and nothing changed. On `design::state_feedback` without an `IntegralAction` the option does not compile.

## Fields

```cpp
design::IntegralLimits{.lower = …, .upper = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.lower` | `detail::EndField<NU, T>` | Lowest share of the integral per input [units of u]; left out, unbounded. |
| `.upper` | `detail::EndField<NU, T>` | Highest share of the integral per input [units of u]; left out, unbounded. |

## Designs

- `design::pid`

Clamps the integral term I, in u's units. On a design about an operating point it bounds I alone, without `u_op`. A P and a PD have no such term and hold no limits.

- `design::pr`

Clamps the resonant terms' sum. The limits must contain 0, because a resonant term has no constant part. A bound the oscillation reaches clips it, so set it beyond the amplitude the law needs in steady state: it guards against the resonators winding up in an open loop or a fault.

- `design::smith_predictor`

The primary PID's, as on `design::pid` with `SIMC`, `Parallel`, or `Standard`.

- `design::state_feedback`

Limits the integrators' share of the command, `−K_ξ·ξ`, one range per input, beside an `IntegralAction`. The gain is the same without it. With fewer integrators than inputs a share can stay past its range.
