# Cams and rise laws

Couples an axis to another: a cam table (`design::cam_profile`, `CamFollower`), a gear ratio (`ElectronicGear`), and the standard rises.

Header <damp/trajectory/cam.hpp>, Category Trajectories

## Overview

A cam follower tracks a function of the leader's position, not of time, as in packaging machines, flying shears, and indexing tables. The leader is another axis, real or virtual, and may run backward.

To build a cam table, choose the waypoints of one cycle and join them with `design::periodic_spline`, the cubic or the quintic one, so that nothing steps where the cycle repeats. `design::cam_profile` makes the spline a cam. The rises (`cycloidal_rise`, `modified_sine_rise`, and the rest) are the textbook laws from one dwell to the next, and `design::sample_rise_law` samples one into waypoints, or a whole cycle of a rise, a dwell, and a return:

| Rise | Peak acceleration, for a unit rise | Where it meets a dwell |
| --- | --- | --- |
| `cubic_rise` | 6 | the acceleration steps |
| `quintic_rise` (3-4-5) | 5.77 | the jerk steps |
| `septic_rise` (4-5-6-7) | 7.51 | the jerk is continuous |
| `cycloidal_rise` | 6.28 | the jerk steps |
| `modified_sine_rise` | 5.53 | the jerk steps |
| `modified_trapezoid_rise` | 4.89 | the jerk steps |

## Functions

- `trajectory::cycloidal_rise(u, h);`: Returns a cycloidal rise, whose acceleration is one period of a sine.

```cpp
template<typename T>
constexpr Jet<4, T> cycloidal_rise(T u, T h = T{1});
```

$s = h\bigl(u - \sin(2\pi u)/(2\pi)\bigr)$. Its acceleration is 0 at both ends.

| Argument | Meaning |
| --- | --- |
| `u` | Fraction of the rise, held to [0, 1], where the derivatives are 0 outside. |
| `h` | Height of the rise (default 1). |

- `trajectory::cubic_rise(u, h);`: Returns a cubic rise, whose acceleration steps where it meets a dwell.

```cpp
template<typename T>
constexpr Jet<4, T> cubic_rise(T u, T h = T{1});
```

$s = h(3u^2 - 2u^3)$. Use `quintic_rise` next to a dwell. `design::poly_rise` with Order 3 gives its coefficients.

| Argument | Meaning |
| --- | --- |
| `u` | Fraction of the rise, held to [0, 1], where the derivatives are 0 outside. |
| `h` | Height of the rise (default 1). |

- `trajectory::quintic_rise(u, h);`: Returns a quintic rise, whose acceleration is 0 at its ends (the 3-4-5 polynomial).

```cpp
template<typename T>
constexpr Jet<4, T> quintic_rise(T u, T h = T{1});
```

$s = h(10u^3 - 15u^4 + 6u^5)$, the minimum-jerk move. `design::poly_rise` with Order 5 gives its coefficients.

| Argument | Meaning |
| --- | --- |
| `u` | Fraction of the rise, held to [0, 1], where the derivatives are 0 outside. |
| `h` | Height of the rise (default 1). |

- `trajectory::septic_rise(u, h);`: Returns a septic rise, whose acceleration and jerk are 0 at its ends (the 4-5-6-7 polynomial).

```cpp
template<typename T>
constexpr Jet<4, T> septic_rise(T u, T h = T{1});
```

$s = h(35u^4 - 84u^5 + 70u^6 - 20u^7)$, the smoothest of the rises, with the highest peak acceleration. `design::poly_rise` with Order 7 gives its coefficients.

| Argument | Meaning |
| --- | --- |
| `u` | Fraction of the rise, held to [0, 1], where the derivatives are 0 outside. |
| `h` | Height of the rise (default 1). |

- `trajectory::modified_sine_rise(u, h);`: Returns a modified-sine rise, whose low peak velocity suits a heavy follower.

```cpp
template<typename T>
constexpr Jet<4, T> modified_sine_rise(T u, T h = T{1});
```

A sine of a high frequency at each end, joined by one of a low frequency between, over $u\in[0,\tfrac18],[\tfrac18,\tfrac78],[\tfrac78,1] $.

| Argument | Meaning |
| --- | --- |
| `u` | Fraction of the rise, held to [0, 1], where the derivatives are 0 outside. |
| `h` | Height of the rise (default 1). |

#### References

- "Cam Design and Manufacturing Handbook" (Norton, 2nd ed., 2009)

- `trajectory::modified_trapezoid_rise(u, h);`: Returns a modified-trapezoid rise, which has the lowest peak acceleration of the standard rises.

```cpp
template<typename T>
constexpr Jet<4, T> modified_trapezoid_rise(T u, T h = T{1});
```

Norton's normalized law over five zones of the unit rise, with peak acceleration $C = 8\pi/(\pi + 2)\,h \approx 4.888\,h$:

$$
s''(u) = \begin{cases}
     C \sin 4\pi u & u \in [0, \tfrac18] \\
     C & u \in [\tfrac18, \tfrac38] \\
     C \cos 4\pi (u - \tfrac38) & u \in [\tfrac38, \tfrac58] \\
     -C & u \in [\tfrac58, \tfrac78] \\
     -C \sin 4\pi (1 - u) & u \in [\tfrac78, 1]
   \end{cases}
$$

Position, velocity, and acceleration are continuous; jerk is finite. The second half mirrors the first: $s(u) = h - s(1 - u)$.

#### References

- "Cam Design and Manufacturing Handbook" (Norton, 2nd ed., 2009), §3.9

## References

- "Cam Design and Manufacturing Handbook" (Norton, 2nd ed., 2009)
- "Trajectory Planning for Automatic Machines and Robots" (Biagiotti & Melchiorri, 2008), §7
