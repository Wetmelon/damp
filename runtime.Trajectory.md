# Trajectory

Plays a planned move on a clock, one commanded state per tick.

Header <damp/trajectory/trajectory_player.hpp>, Category Trajectories

## Description

`step(dt)` advances the clock and returns the position, velocity, acceleration, and jerk to command: the position is the reference of a control law, and the rest are its feedforward. For a path move (`design::cartesian_move`, `design::topp`) it returns one state per joint. Past the end it holds the last state, and `done()` is true.

```cpp
constexpr double kTs = 1e-3; // [s]
constexpr auto kMove = design::trajectory(
    design::StartBoundary{0.0}, design::EndBoundary{0.2}, design::VelocityLimit{0.5}, design::AccelerationLimit{2.0}, design::JerkLimit{40.0}
);

static constinit Law<kMove, float> player; // a move that failed to plan does not compile

const auto ref = player.step(static_cast<float>(kTs)); // each tick
```

The Law of a `constexpr` plan reads it from flash, and only its clock is in RAM. A move planned at start-up, or one that another replaces, is in RAM: `Trajectory player{plan};`. As a struct's member, its type is `runtime_t<decltype(kMove), float>`, the same as `Law<kMove, float>::Dense`.

To go somewhere else mid-move, plan from the state it commanded last and hand the result to `set_profile`:

```cpp
static constinit trajectory::Trajectory player{kMove.as<float>()}; // in RAM, so another plan can replace it

const bool taken = player.set_profile(design::trajectory(design::StartBoundary{ref}, design::EndBoundary{goal}, kSpeed, kAccel, kJerk)); // false: the old move plays on
```

The new move is of the same type as the old one, whose limits were of the same kinds. Under a `JerkLimit` nothing steps, on whatever tick the goal comes, and without one the acceleration steps as on any trapezoidal move.

## Designs

| Design | What it does |
| --- | --- |
| `cartesian_move` | Plans a tool's move along a path through your inverse kinematics, slowed until every joint is within its limits. |
| `topp` | Plans the least-time move of a tool along a path through your inverse kinematics, under each joint's velocity and acceleration limits (TOPP). |
| `trajectory` | Plans a move of one axis or of several, the simplest one that satisfies what you pass: limits give the least time, and a time of your own the smoothest curve. |

## Construction

- `Trajectory();`: Constructs a player with no move, which is not `valid()` until `set_profile` gives it one.

```cpp
constexpr Trajectory();
```

- `Trajectory(profile);`: Constructs a player from a planned move, `design::trajectory(...).as<T>()`, its clock at 0.

```cpp
constexpr Trajectory(const Profile& profile);
```

## Object functions

- `step(dt);`: Advances the clock by dt and returns the commanded state at the new time.

```cpp
constexpr State step(value_type dt);
```

The clock stops at duration: past the end, `step` keeps returning the final state and `time()` stays exactly `duration()` (no drift on long runs).

| Argument | Meaning |
| --- | --- |
| `dt` | Sample period [s]. Non-positive or non-finite values leave the clock unchanged. |

- `reset();`: Rewinds the clock to the start of the move.

```cpp
constexpr void reset();
```

- `time();`: Returns the clock [s], from 0 at the start of the move to `duration()`.

```cpp
constexpr T time() const;
```

- `duration();`: Returns the length of the move [s].

```cpp
constexpr T duration() const;
```

- `done();`: Returns true once the clock is at the end of the move.

```cpp
constexpr bool done() const;
```

- `set_profile(profile);`: Replaces the move and rewinds the clock, to start a new one.

```cpp
constexpr bool set_profile(const Profile& profile);
```

Refused (false, nothing changed) for a failed design: the profile that was playing plays on.

- `eval(t);`: Returns the state at time t from the start of the move, and leaves the clock where it is.

```cpp
constexpr State eval(value_type t) const;
```

- `valid();`: Returns true when the move was planned.

```cpp
constexpr bool valid() const;
```

- `profile();`: Returns the planned profile.

```cpp
constexpr const Profile& profile() const;
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `Profile` | The planned move's type, deduced from it (see `MotionProfile`). |
| `Plan` | Where the plan lives: a member, the default, or a constant of a `constexpr` plan's Law<kRes, T>. |
