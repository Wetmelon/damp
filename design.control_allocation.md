# design::control_allocation

Designs the step after a law on a machine with more actuators than motions to control, such as a stage on eight linear motors, a multirotor, or a vehicle with a motor on each wheel.

Header <damp/controllers/control_allocation.hpp>, Category Overactuated systems

## Overview

The law asks for a force on each axis, and the `ControlAllocation` finds a command for each actuator that gives it. Of all the commands that do, it takes the one with the least effort. Where the actuators cannot give the whole force, it gives the nearest one, and no actuator passes its limits.

## Example

```cpp
// A stage on four linear motors: a column holds what 1 N from that motor does, along x, along y, and as a moment
constexpr Matrix kB{{1.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 1.0}, {-0.2, 0.2, -0.2, 0.2}};

constexpr auto kShare = design::control_allocation(
    kB, design::ActuatorLimits{.lower = {-20.0, -20.0, -20.0, -20.0}, .upper = {20.0, 20.0, 20.0, 20.0}});

static constinit Law<kShare, float> share;
// each tick: u = share.step(law.step(r, y)); law.back_calculate(share.achieved());
```

## Description

- `design::control_allocation(effectiveness, opts...);`: Designs a control allocation, which shares the force a law asks for among more actuators than axes, inside each one's limits.

```cpp
template<size_t NW, size_t NU, typename T, typename... Opts>
constexpr ControlAllocationResult<NU, NW, T> design::control_allocation(
    const Matrix<NW, NU, T>& effectiveness,
    const Opts&... opts);
```

The matrix holds for small moves about one position. Where it changes with the position, design again for the new one and install it, `share.set_gains(design::control_allocation(B_at(q), limits))`, on a `ControlAllocation` or a `::Dense`: one of 3 axes and 4 motors is cheap enough for a slow tick.

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `effectiveness` | `Matrix<NW, NU, T>` | What one unit of each actuator's command gives each axis: a row per axis, a column per actuator. |
| `opts` | `Opts...` | `ActuatorLimits`, which every allocation needs, and the other options, under Options. |

## Options

Trailing options may appear in any order, with at most one option of each kind.

### Limits

- `ActuatorLimits`: Bounds the command u, per input.

#### On design::control_allocation

Each actuator's range, both ends of it. A propeller that cannot pull has a lower end of 0.

Read more about ActuatorLimits →

### More

- `AllocationCost`: Weights which axis gives way first when the actuators run out, and how much of the work each actuator takes.
Read more about AllocationCost →

- `QPIterations`: Caps the QP solver's iterations per tick, an iteration limit that bounds the tick's time.

#### On design::control_allocation

12 for each actuator when left out. None of 450,000 random forces on machines of 4 to 14 actuators took that many. A tick that runs out still returns commands inside the limits, and not the nearest ones.

Read more about QPIterations →

## Output arguments

The design, a `ControlAllocationResult`. `Law<kRes, T>` and `ControlAllocation` run it.

| Member | Meaning |
| --- | --- |
| `share` | The commands per unit of force, while no limit is active. |
| `effectiveness` | What one unit of each command gives each axis, as the design was given it. |
| `hessian` | The QP's: Ru, and the weight on the missing force. |
| `pull` | What the QP's gradient gains per unit of missing force, for the second solve. |
| `resolution` | The missing force that counts as none, per axis: a thousandth of the axis's reach. |
| `limits` | Each actuator's range. |
| `max_iterations` | The QP's iterations per tick, at most. |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `as<U>();`: Returns the same design in another scalar.

```cpp
template<typename U>
constexpr ControlAllocationResult<NU, NW, U> as() const;
```

The result runs as `ControlAllocation`, or by name with `Law<kRes, T>`.

## Errors

| DesignStatus | When |
| --- | --- |
| `invalid_parameter` | An entry of the matrix that is not finite, an actuator whose range is empty or not finite at both ends, or no iterations. |
| `singular` | An axis that no actuator moves, or two axes that the actuators only move together. |
| `bad_weights` | A weight that is not symmetric and positive definite, or weights too far apart for `float`. |

## Algorithm

With $B$ the matrix and $w$ the force asked for, the commands of least effort $u^\top R_u u$ that give $w$ are

$$
u^\star = R_u^{-1} B^\top \big(B R_u^{-1} B^\top\big)^{-1} w ,
$$

a constant matrix times $w$. Where one of them is past its limit, the move $\delta$ from there comes from a QP,

$$
\min_\delta\; \delta^\top R_u\, \delta + \rho\, (B\delta)^\top Q_y\, (B\delta)
   \quad \text{s.t.} \quad u_{min} \le u^\star + \delta \le u_{max} ,
$$

whose price $\rho$ on a missing force is $10^4$ times that of the effort which gives it. The QP is solved by the active-set method that `design::mpc`'s tick runs, from the last tick's answer, and once more with what was missing added to the force, which leaves the square of the first error. While no limit is active the answer is $\delta = 0$, and the force is exact.

## Compare with MATLAB®

Compare with MATLAB®'s Control Allocation examples for Simulink®, and with the allocation of PX4 and Paparazzi.

## References

- "Efficient active set algorithms for solving constrained least squares problems in aircraft control allocation" (Härkegård, 2002), IEEE CDC: the weighted least-squares form
