# Actuators

Converts a trajectory's joint-unit motion into the position, velocity, and torque setpoints of a servo drive.

Header <damp/toolbox/actuator.hpp>, Category Embedded toolbox

## Overview

A motion planner emits motion in SI joint units: position in rad (or m for a linear axis), velocity in rad/s, acceleration in rad/s². A field servo drive wants a setpoint triple per axis in its own mechanical units: position in turns, velocity feedforward in turns/s, and torque feedforward in Nm at the motor. This header converts the one into the other. It holds no planner: the `TrajectoryState` of each axis comes from a planner of your own.

- `ServoCommand` holds the drive-native `{position, velocity, torque}` triple.

- `ServoAxis` holds one transmission: a signed ratio from the joint unit to motor turns, plus a homing offset. The torque reflection follows from the same ratio by power conservation (below), so one number describes an axis. Build one with `rotary_gearbox` or `linear_screw`.

- `ConstantInertiaFeedforward` is the per-axis torque feedforward of a decoupled drivetrain (single actuators, Cartesian, `CoreXY`, gantry, polar): `τ = J·a + b·v + τ_c·sign(v) + g`, an inertia term with viscous and Coulomb friction and a settable gravity term. The coupled torque of a serial arm (mass matrix `M(q)`, Coriolis, gravity) is not a per-axis constant and is not modelled.

- `ServoBank` maps a whole `array<TrajectoryState, NAxes>`, one sample of every axis's plan, to an `array<ServoCommand, NAxes>` to write to the drives.

Each is `constexpr` and allocation-free.

#### Power-consistent transmission

For an ideal (lossless, backlash-free) transmission, one signed ratio `turns_per_unit` `r` describes the whole axis. Kinematics scale forward:

$$
p_\text{drive} = r\,q + p_0, \qquad v_\text{drive} = r\,\dot q .
$$

Torque reflects backward, and the scale follows from power balance $\tau_\text{motor}\,\omega_\text{motor} = \tau_\text{joint}\,\dot q$ with $\omega_\text{motor} = 2\pi r\,\dot q$:

$$
\tau_\text{motor} = \frac{\tau_\text{joint}}{2\pi\,r}.
$$

The sign of `r` (drive direction) therefore reflects into the torque sign automatically — no separate direction flag is needed. For a rotary $n{:}1$ gearbox on a joint in radians, $r = n/2\pi$ turns per rad; for a leadscrew of lead $L$ [m/rev] on a linear axis in metres, $r = 1/L$ turns per metre.

Note

Ideal transmission. Reflection assumes lossless, rigid, one-piece transmission (no efficiency, compliance, or backlash). Add motor rotor inertia by reflecting it to the joint side, $J_\text{joint} =
       J_\text{load} + (2\pi r)^2 J_\text{motor}$, when populating the feedforward inertia.

## ServoCommand

Holds the position, velocity, and torque setpoints of one servo drive axis.

Units are the drive's own, typically turns, turns/s, and Nm. Write the three fields to the position, velocity feedforward, and torque feedforward inputs of a closed-loop position drive.

| Field | Type | Meaning |
| --- | --- | --- |
| `position` | `T` | Commanded position [drive units, e.g. turns]. |
| `velocity` | `T` | Velocity feedforward [drive units/s, e.g. turns/s]. |
| `torque` | `T` | Torque feedforward at the motor [Nm]. |

- `as<U>();`: Converts the command to scalar type U.

```cpp
template<typename U>
constexpr ServoCommand<U> as() const;
```

## ServoAxis

Converts between one axis's joint units and its drive (motor) units.

Holds a single signed kinematic ratio `turns_per_unit` and a homing offset. Position and velocity scale forward to motor turns; torque reflects backward through the same ratio by power conservation (see the file header). Build one with `rotary_gearbox` or `linear_screw` instead of setting the fields.

| Field | Type | Meaning |
| --- | --- | --- |
| `turns_per_unit` | `T` | Signed ratio r: motor turns per joint unit (rad or m). |
| `position_offset` | `T` | Added to the position command [turns] (home/zero offset). |

- `position_command(q);`: Converts a joint position [rad or m] to a drive position command [turns].

```cpp
constexpr T position_command(T q) const;
```

- `velocity_command(v);`: Converts a joint velocity [rad/s or m/s] to a velocity feedforward [turns/s].

```cpp
constexpr T velocity_command(T v) const;
```

- `reflect_torque(joint_effort);`: Reflects a joint-side effort (torque [Nm] or force [N]) to a motor torque feedforward [Nm].

```cpp
constexpr T reflect_torque(T joint_effort) const;
```

The result is τ_joint / (2π·r), so the sign of r carries into the torque.

- `to_command(s, joint_effort);`: Converts a joint `TrajectoryState` and a joint-side effort into a drive command.

```cpp
constexpr ServoCommand<T> to_command(const TrajectoryState<T>& s, T joint_effort = T{0}) const;
```

The torque comes from a feedforward policy, not the profile, so the caller passes the effort in [Nm or N]; it defaults to 0.

- `as<U>();`: Converts the axis to scalar type U.

```cpp
template<typename U>
constexpr ServoAxis<U> as() const;
```

## ConstantInertiaFeedforward

Computes the torque feedforward of each axis of a decoupled drivetrain from its motion state.

It models a single actuator, or an orthogonal machine (Cartesian, `CoreXY`, gantry, polar) where each axis sees a roughly constant effective inertia. Per axis:

$$
\tau_i = J_i\,\ddot q_i + b_i\,\dot q_i + \tau_{c,i}\,\operatorname{sign}(\dot q_i) + g_i .
$$

`inertia` ($J_i$, the joint-side inertia including the reflected rotor inertia) gives the inertia term; `viscous` and `coulomb` add friction; `gravity` is a per-axis hold torque you update each tick (default 0). The effort is in joint-side units (Nm for a rotary joint, N for a linear one), and the owning `ServoAxis` reflects it to motor Nm.

Note

A serial arm is not decoupled: its effective joint inertia is the configuration-dependent mass matrix `M(q)` with Coriolis/centrifugal coupling, which this policy does not model. For an arm, leave the torque at zero (position and velocity feedforward only) or drive `gravity` from an external gravity-compensation term.

| Field | Type | Meaning |
| --- | --- | --- |
| `inertia` | `damp::array<T, NAxes>` | Joint-side effective inertia Jᵢ [kg·m² or kg]. |
| `viscous` | `damp::array<T, NAxes>` | Viscous friction bᵢ [Nm·s/rad or N·s/m]. |
| `coulomb` | `damp::array<T, NAxes>` | Coulomb friction τ_c,ᵢ [Nm or N]. |
| `gravity` | `damp::array<T, NAxes>` | Gravity / hold torque gᵢ [Nm or N], settable per tick. |

- `operator()(i, s);`: Returns the joint-side feedforward effort [Nm or N] of axis `i` for its motion state `s`.

```cpp
constexpr T operator()(size_t i, const TrajectoryState<T>& s) const;
```

## ServoBank

Maps a synchronized multi-axis `TrajectoryState` array to drive commands in one call.

It holds one `ServoAxis` per axis and takes one sample of every axis's plan, an `array<TrajectoryState, NAxes>` from a planner of your own, in SI joint units.

```cpp
// Two axes: a rotary joint behind a 10:1 gearbox, and a 5 mm leadscrew
constexpr ServoBank<2> servos{{rotary_gearbox(10.0), linear_screw(0.005)}};
ConstantInertiaFeedforward<2> ff{.inertia = {0.02, 1.5}}; // kg·m², kg

// Each tick: the plan's sample in rad and m, to turns, turns/s, and Nm at each motor
damp::array<ServoCommand<double>, 2> to_drives(const damp::array<TrajectoryState<double>, 2>& plan) {
    return servos.command(plan, ff);
}
```

- `ServoBank();`: Constructs a bank of default axes (ratio 1, no offset).

```cpp
constexpr ServoBank();
```

- `ServoBank(axes);`: Constructs a bank from one `ServoAxis` per axis.

```cpp
constexpr ServoBank(const damp::array<ServoAxis<T>, NAxes>& axes);
```

- `axis(i);`: Returns the transmission of axis `i`.

```cpp
constexpr const ServoAxis<T>& axis(size_t i) const;
```

- `set_axis(i, a);`: Replaces the transmission of axis `i`.

```cpp
constexpr void set_axis(size_t i, const ServoAxis<T>& a);
```

- `command(states, policy);`: Maps all axes, taking each joint-side effort from a torque policy `T effort = policy(i, state)`.

```cpp
template<typename TorquePolicy>
constexpr CommandArray command(const StateArray& states, const TorquePolicy& policy) const;
```

- `command(states);`: Maps all axes with no torque feedforward (position and velocity only).

```cpp
constexpr CommandArray command(const StateArray& states) const;
```

- `as<U>();`: Converts the bank to scalar type U.

```cpp
template<typename U>
constexpr ServoBank<NAxes, U> as() const;
```

## Functions

- `rotary_gearbox(gear_ratio, direction, offset_turns);`: Builds a `ServoAxis` for a rotary joint behind a gearbox.

```cpp
template<typename T = double>
constexpr ServoAxis<T> rotary_gearbox(T gear_ratio, T direction = T{1}, T offset_turns = T{0});
```

The joint coordinate is in radians. `gear_ratio` is the reduction $n$ (motor revs per joint rev); the motor turns per joint radian is $r = n/2\pi$. `direction` (±1) flips the motor's sense relative to the joint.

| Argument | Meaning |
| --- | --- |
| `gear_ratio` | Reduction n:1 (motor revs per output rev), > 0. |
| `direction` | +1 or −1 (motor rotation sense vs. joint). |
| `offset_turns` | Homing offset added to the position command [turns]. |

- `linear_screw(lead, direction, offset_turns);`: Builds a `ServoAxis` for a linear axis driven by a leadscrew or belt.

```cpp
template<typename T = double>
constexpr ServoAxis<T> linear_screw(T lead, T direction = T{1}, T offset_turns = T{0});
```

The joint coordinate is in metres. `lead` is the linear travel per motor revolution [m/rev], so the motor turns per metre is $r = 1/L$. With this ratio the torque reflection $\tau_\text{motor} = F\,L/2\pi$ falls out of `ServoAxis::reflect_torque` automatically (F is the joint-side force [N]).

| Argument | Meaning |
| --- | --- |
| `lead` | Linear travel per motor revolution [m/rev], ≠ 0. |
| `direction` | +1 or −1 (motor rotation sense vs. travel). |
| `offset_turns` | Homing offset added to the position command [turns]. |

## See also

- `TrajectoryState`, `AffineCal`
