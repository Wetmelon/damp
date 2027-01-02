# design::cam_profile

Designs a cam table, a follower's position over one cycle of its leader, for `CamFollower` to run.

Header <damp/trajectory/cam.hpp>, Category Trajectories

## Example

```cpp
// The leader's turns, and the follower's position there: up, and back
constexpr damp::array kTurns{0.0, 0.25, 0.5, 0.75, 1.0};
constexpr damp::array kLift{0.0, 0.5, 1.0, 0.5, 0.0};
constexpr auto kCam = design::cam_profile(design::periodic_spline<3>(kTurns, kLift));

static constinit Law<kCam, float> follower; // its table in flash
const auto ref = follower.follow(turns, turns_per_second); // each tick
```

## Description

- `design::cam_profile(spline);`: Designs the cam table from a spline over the leader's position.

```cpp
template<size_t NPts, size_t Order, typename T>
constexpr CamProfileResult<NPts, Order, T> design::cam_profile(
    const SplineResult<NPts, Order, T>& spline);
```

## Input arguments

| Argument | Type | Meaning |
| --- | --- | --- |
| `spline` | `SplineResult<NPts, Order, T>` | The spline, whose span is the cycle: a periodic one, or the follower steps in acceleration each cycle. |

## Output arguments

The cam table, a `CamProfileResult` for a `CamFollower` to run.

- `CamProfileResult`: Holds a cam table, the follower's position as a function of the leader's over one cycle.

The cycle is the spline's span and need not start at 0: a table in degrees may run from 90 to 450. A dwell is a run of equal waypoints. `eval` gives the derivatives in the leader's position, and `CamFollower` turns them into derivatives in time.

| Member | Meaning |
| --- | --- |
| `spline` | Follower vs leader-parameter spline. |
| `cycle` | Leader cycle length L = spline span (> 0). |
| `success` | status == `DesignStatus::ok`. |
| `status` | ok, or why the design failed. |

#### Functions

- `eval(theta);`: Returns the follower position and its first three derivatives in the leader, wrapped into the cycle; a failed design holds its first knot.

```cpp
constexpr trajectory::Jet<4, T> eval(T theta) const;
```

- `as<U>();`: Converts to another scalar type.

```cpp
template<typename U>
constexpr CamProfileResult<NPts, Order, damp::remove_const_t<U>> as() const;
```

The result runs as `CamFollower`, or by name with `Law<kRes, T>`.
