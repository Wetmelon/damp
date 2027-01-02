# CamFollower

Follows a leader through a cam table.

Header <damp/trajectory/cam.hpp>, Category Trajectories

## Description

`follow(theta, theta_vel)` returns the follower's position, velocity, acceleration, and jerk in time, for the law's reference and its feedforward. `set_leader_map(α, φ)` shifts and scales the leader, and `set_follower_map(k, o)` the follower, so one table serves several stations:

$$
q = k\, f(\alpha \theta + \varphi) + o,\quad
   \dot q = k f' \alpha \dot\theta,\quad
   \ddot q = k\bigl(f''(\alpha\dot\theta)^2 + f'\alpha\ddot\theta\bigr),\quad
   \dddot q = k\bigl(f'''(\alpha\dot\theta)^3 + 3 f''\alpha^2\dot\theta\ddot\theta\bigr).
$$

The jerk leaves out one term, $k f'\alpha\dddot\theta$, as it does not read the leader's jerk. So it is exact at a constant leader speed, and at a constant leader acceleration given to `follow`. A leader that speeds up without its acceleration given is taken to run at its speed now, and the acceleration and the jerk leave out its share.

`Law<kCam, T>` of a `constexpr` cam reads its table from flash, and holds the two maps in RAM. A cam designed at start-up is in RAM: `CamFollower follower{cam};`.

## Designs

| Design | What it does |
| --- | --- |
| `cam_profile` | Designs a cam table, a follower's position over one cycle of its leader, for `CamFollower` to run. |

## Construction

- `CamFollower();`: Constructs a follower with no cam, which is not `valid()` until it is assigned one.

```cpp
constexpr CamFollower();
```

- `CamFollower(cam);`: Constructs a follower of a cam table. A failed one does not compile under constant evaluation; at run time the follower holds its first knot.

```cpp
constexpr CamFollower(const design::CamProfileResult<NPts, Order, T>& cam);
```

## Object functions

- `set_leader_map(scale, phase);`: Sets the leader's phase φ and scale α, α·θ + φ: false, with nothing changed, where either is not finite.

```cpp
constexpr bool set_leader_map(T scale, T phase);
```

- `set_follower_map(scale, offset);`: Sets the follower's gain k and offset o, k·q + o: false, with nothing changed, where either is not finite.

```cpp
constexpr bool set_follower_map(T scale, T offset);
```

- `follow(theta, theta_vel, theta_acc);`: Returns the follower's command from the leader's position, velocity, and acceleration.

```cpp
constexpr TrajectoryState<T> follow(T theta, T theta_vel, T theta_acc = T{0}) const;
```

| Argument | Meaning |
| --- | --- |
| `theta` | Leader position θ. |
| `theta_vel` | Leader velocity θ̇. |
| `theta_acc` | Leader acceleration θ̈ (default 0). |

Returns: The follower's position, velocity, acceleration, and jerk in time, the jerk without the share of the leader's own.

- `valid();`: Returns true when the cam's design succeeded.

```cpp
constexpr bool valid() const;
```

- `profile();`: Returns the cam table.

```cpp
constexpr const design::CamProfileResult<NPts, Order, T>& profile() const;
```

- `cycle();`: Returns the leader's travel over one cycle.

```cpp
constexpr T cycle() const;
```

## Related functions

The functions of its header are on Cams and rise laws.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NPts` | Number of waypoints. |
| `Order` | Degree of the spline. |
| `T` | Scalar type. |
| `Table` | Where the cam table lives: a member, the default, or a constant of a `constexpr` cam's Law<kRes, T>. |
