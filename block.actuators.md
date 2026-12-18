# Actuators

Converts a trajectory's joint-unit motion into the position, velocity, and torque setpoints of a servo drive.

Header <damp/toolbox/actuator.hpp>, Category Toolbox

## ServoCommand

Holds the position, velocity, and torque setpoints of one servo drive axis.

Units are the drive's own, typically turns, turns/s, and Nm. Write the three fields to the position, velocity feedforward, and torque feedforward inputs of a closed-loop position drive.

| Field | Type | Meaning |
| --- | --- | --- |
| `position` | `T` | Commanded position [drive units, e.g. turns]. |
| `velocity` | `T` | Velocity feedforward [drive units/s, e.g. turns/s]. |
| `torque` | `T` | Torque feedforward at the motor [Nm]. |

- `as();`: Converts the command to scalar type U.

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

- `as();`: Converts the axis to scalar type U.

```cpp
template<typename U>
constexpr ServoAxis<U> as() const;
```

## ConstantInertiaFeedforward

Computes the torque feedforward of each axis of a decoupled drivetrain from its motion state.

It models a single actuator, or an orthogonal machine (Cartesian, CoreXY, gantry, polar) where each axis sees a roughly constant effective inertia. Per axis:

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

It holds one `ServoAxis` per axis and pairs with TrajectoryBank, or any planner that produces an `array<TrajectoryState, NAxes>`. The loop body is:

```cpp
auto states = bank.step(dt);            // array<TrajectoryState, N> in SI joint units
auto cmds   = servos.command(states, ff); // array<ServoCommand, N> in drive units
for (size_t i = 0; i < N; ++i) {
    drive[i].input_pos    = cmds[i].position;   // turns
    drive[i].vel_ff       = cmds[i].velocity;   // turns/s
    drive[i].torque_ff    = cmds[i].torque;     // Nm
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

- `as();`: Converts the bank to scalar type U.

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
