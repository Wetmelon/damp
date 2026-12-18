# Trajectory types

Defines the value types that describe a motion profile: its kinematic limits, its position, velocity, and acceleration at a time, and the derivative chain and boundary conditions of a polynomial profile.

Header <damp/trajectory/trajectory_types.hpp>, Category Toolbox

## TrajectoryLimits

Holds the velocity, acceleration, deceleration, and jerk limits of a trapezoidal or S-curve motion profile.

`max_acceleration` bounds the approach-to-cruise ramp and `max_deceleration` the approach-to-target ramp (they may differ). The velocity, acceleration, and deceleration limits must be > 0, and the jerk limit too for an S-curve.

Units are consistent with the caller's length unit LU: velocity LU/s, acceleration LU/s², jerk LU/s³. Profile times (`Ta`, `duration`, and runtime `step(dt)`) are in seconds. Use the same LU for position endpoints.

| Field | Type | Meaning |
| --- | --- | --- |
| `max_velocity` | `T` | Velocity limit, \|v\| ≤ `max_velocity` [LU/s] (> 0). |
| `max_acceleration` | `T` | Acceleration limit Amax of the approach-to-cruise ramp [LU/s²] (> 0). |
| `max_deceleration` | `T` | Deceleration limit Dmax of the approach-to-target ramp [LU/s²] (> 0). |
| `max_jerk` | `T` | Jerk limit, \|j\| ≤ `max_jerk` [LU/s³] (> 0; S-curve only, ignored by a trapezoidal profile). |

- `valid();`: Returns true if the velocity, acceleration, and deceleration limits are finite and positive (the jerk limit is not required).

```cpp
constexpr bool valid() const;
```

- `valid_jerk_limited();`: Returns true if the limits are valid and the jerk limit is also finite and positive (an S-curve).

```cpp
constexpr bool valid_jerk_limited() const;
```

## TrajectoryState

Holds the commanded position, velocity, acceleration, and jerk of a motion profile at one time.

It is a time-domain servo command for the feedforward inputs, and it stops at jerk, which is enough for a trapezoidal profile, an S-curve, and cascade feedforward. Polynomials of higher order (nonic and above) use Jet.

Units match `TrajectoryLimits`: position [LU], velocity [LU/s], acceleration [LU/s²], jerk [LU/s³]. Time arguments that produce a `TrajectoryState` are in seconds.

| Field | Type | Meaning |
| --- | --- | --- |
| `position` | `T` | Commanded position [LU]. |
| `velocity` | `T` | Commanded velocity [LU/s]. |
| `acceleration` | `T` | Commanded acceleration [LU/s²]. |
| `jerk` | `T` | Commanded jerk [LU/s³] (meaningful for poly / S-curve). |

## Jet

Holds the position and its first N − 1 time derivatives of a scalar motion sample, d[k] = s⁽ᵏ⁾.

$d[0] $ is position, $d[1] $ velocity, $d[2] $ acceleration, and so on. `N` sets the order, so septic and nonic profiles and cam parameter maps can carry snap and beyond, which `TrajectoryState` cannot.

| Field | Type | Meaning |
| --- | --- | --- |
| `d` | `damp::array<T, N>` | d[k] = k-th derivative of the scalar sample. |

- `position();`: Returns the position, order 0.

```cpp
constexpr T position() const;
```

- `velocity();`: Returns the velocity, order 1, or 0 if the jet stores none.

```cpp
constexpr T velocity() const;
```

- `acceleration();`: Returns the acceleration, order 2, or 0 if the jet stores none.

```cpp
constexpr T acceleration() const;
```

- `jerk();`: Returns the jerk, order 3, or 0 if the jet stores none.

```cpp
constexpr T jerk() const;
```

- `snap();`: Returns the snap, order 4, or 0 if the jet stores none.

```cpp
constexpr T snap() const;
```

- `as_trajectory_state();`: Converts the jet to a `TrajectoryState`, dropping the orders from 4 up and leaving the orders the jet lacks at 0.

```cpp
constexpr TrajectoryState<T> as_trajectory_state() const;
```

- `as();`: Converts the jet to scalar type U.

```cpp
template<typename U>
constexpr Jet<N, damp::remove_const_t<U>> as() const;
```

## TrajectoryBoundary

Holds the position and its time derivatives through jerk at one endpoint of a polynomial trajectory.

It serves the cubic to septic polynomials (order up to 7). For nonic and above, use a Jet of length $(\text{order}+1)/2$ instead.

| Field | Type | Meaning |
| --- | --- | --- |
| `position` | `T` | Position at the endpoint [LU]. |
| `velocity` | `T` | Velocity at the endpoint [LU/s]. |
| `acceleration` | `T` | Acceleration at the endpoint [LU/s²]. |
| `jerk` | `T` | Jerk at the endpoint [LU/s³]. |

- `as_jet();`: Packs the conditions into a jet of length `N`; slots beyond jerk stay 0 and orders past `N` are dropped.

```cpp
template<size_t N>
constexpr Jet<N, T> as_jet() const;
```
