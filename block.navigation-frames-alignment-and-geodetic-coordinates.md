# Navigation frames, alignment, and geodetic coordinates

Names the navigation frames, NED and ENU, and gives gravity, a heading, an initial orientation, and local coordinates of a GNSS position in them.

Header <damp/estimation/navigation.hpp>, Category Attitude and navigation

## Overview

Every attitude filter and the inertial navigator estimate an orientation body to a local level frame, NED by default, as MATLAB®'s sensor fusion filters do:

| NavFrame | Axes (x, y, z) | Gravity $ g_n $ | An accelerometer at rest and level reads |
| --- | --- | --- | --- |
| NED (default) | North, East, Down | $ (0, 0, +g) $ | $ (0, 0, -g) $, body axes forward, right, and down |
| ENU | East, North, Up | $ (0, 0, -g) $ | $ (0, 0, +g) $, body axes forward, left, and up |

The orientation `q` is body to navigation frame: `q.rotate(v_body)` is in the navigation frame. The accelerometer reads specific force, the reaction to gravity, so up at rest.

- `heading(q, frame)` is the compass heading of a body axis, from north toward east, in either frame.

- `align_orientation(accel, mag, frame)` is the orientation of one accelerometer and one magnetometer reading (TRIAD, MATLAB®'s `ecompass`), to start a filter from with its `set_orientation`.

- `ned_from_geodetic(p, origin)` and `enu_from_geodetic(p, origin)` place a GNSS position, latitude, longitude, and height on the WGS-84 ellipsoid, in the local frame about an origin (MATLAB®'s `lla2ned` and `lla2enu`), for `INSNavigator::update_position`.

#### Example

```cpp
// filt: an attitude filter in NED, such as a MahonyFilter; nav: an INSNavigator in NED
// at start-up, with the vehicle at rest, from one reading of accel [m/s²] and mag [µT]:
const auto q0 = align_orientation(accel, mag);
const bool started = q0 && filt.set_orientation(*q0); // nothing for a reading of 0 or at a magnetic pole
const float psi = heading(filt.orientation()); // [rad], from magnetic north toward east

// each GNSS fix, a Geodetic, about an origin such as the first fix:
nav.update_position(ned_from_geodetic(fix, origin).as<float>()); // [m], (north, east, down)
```

## Geodetic

Holds a position on the WGS-84 ellipsoid, as a GNSS receiver gives it: latitude, longitude, and height.

The angles are in radians, as every angle in Damp: a receiver's degrees are times π/180. The fields are double, since a float holds an Earth-centered coordinate to about half a meter only.

| Field | Type | Meaning |
| --- | --- | --- |
| `latitude` | `double` | Geodetic latitude [rad], positive north, in [−π/2, π/2]. |
| `longitude` | `double` | Longitude [rad], positive east. |
| `height` | `double` | Height above the WGS-84 ellipsoid [m], as a receiver gives it (not above mean sea level). |

## NavFrame

Selects the local level navigation frame: NED, the default, or ENU.

| Value | Meaning |
| --- | --- |
| `NED` | North, east, down: gravity is (0, 0, +g). |
| `ENU` | East, north, up: gravity is (0, 0, −g). |

## Functions

- `gravity_nav(frame, g);`: Returns the gravity vector in the navigation frame [m/s²].

```cpp
template<typename T = double>
constexpr Vec3<T> gravity_nav(NavFrame frame, T g = kStandardGravity<T>);
```

| Argument | Meaning |
| --- | --- |
| `frame` | NED or ENU. |
| `g` | Magnitude of gravity [m/s²] (default: `kStandardGravity`). |

Returns: (0, 0, +g) in NED, (0, 0, −g) in ENU.

- `ned_from_enu(enu);`: Converts an ENU vector to NED.

```cpp
template<typename T = double>
constexpr Vec3<T> ned_from_enu(const Vec3<T>& enu);
```

ENU $(E,N,U)$ → NED $(N,E,D) = (N,E,-U)$.

- `enu_from_ned(ned);`: Converts a NED vector to ENU.

```cpp
template<typename T = double>
constexpr Vec3<T> enu_from_ned(const Vec3<T>& ned);
```

NED $(N,E,D)$ → ENU $(E,N,U) = (E,N,-D)$.

- `heading(q, frame, body_axis);`: Returns the heading of a body axis [rad], from north toward east, in an orientation.

```cpp
template<typename T>
constexpr T heading(const Quaternion<T>& q,
                    NavFrame frame = NavFrame::NED,
                    const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}});
```

The heading is the angle of the axis's horizontal part from north, positive toward east, in [−π, π]: 0 north and π/2 east, in either frame. With the axis +x, it is the yaw of the ZYX Euler angles in NED, and the heading `INSNavigator::heading()` and `update_heading` use.

```cpp
const float psi = heading(filt.orientation());                    // NED, the body's +x
const float psi_enu = heading(q_enu, NavFrame::ENU);              // ENU, the body's +x
const float psi_mast = heading(q, NavFrame::NED, Vec3<float>{0.0F, 1.0F, 0.0F}); // the body's +y
```

| Argument | Meaning |
| --- | --- |
| `q` | Orientation, body to navigation frame, as every attitude filter and `INSState` give it. |
| `frame` | Navigation frame of `q` (default: NED). |
| `body_axis` | Direction in the body frame, of any length (default: +x, forward). |

Returns: The heading [rad]. An axis within rounding of vertical has none, and gives any angle.

- `align_orientation(accel, mag, frame);`: Returns the orientation of one accelerometer and one magnetometer reading, to start an attitude filter from (TRIAD).

```cpp
template<typename T>
constexpr damp::optional<Quaternion<T>> align_orientation(
    const Vec3<T>& accel,
    const Vec3<T>& mag,
    NavFrame frame = NavFrame::NED);
```

The accelerometer gives up, exactly, and the magnetometer's horizontal part gives north, so the magnetic field's dip has no effect. The vehicle must be at rest or moving at a constant velocity: an acceleration tilts the result. North is magnetic north: add the local declination to the heading for true north.

Use it to start a filter at the right orientation, in place of the identity, where turning there at the filter's own rate would take seconds:

```cpp
const auto q0 = align_orientation(accel, mag); // NED
const bool started = q0 && filt.set_orientation(*q0); // false for a reading of 0 or at a magnetic pole
```

Averaging a few readings at rest before the call takes out most of their noise.

| Argument | Meaning |
| --- | --- |
| `accel` | Specific force in the body frame, the accelerometer's output, in any unit: only its direction is used. |
| `mag` | Magnetic field in the body frame, in any unit: only its direction is used. |
| `frame` | Navigation frame of the result (default: NED). |

Returns: The orientation, body to navigation frame. Nothing when a reading is 0 or not finite, or when the field is vertical within √ε rad (at a magnetic pole), which leaves north undefined.

#### Algorithm

With $u = a/\lVert a\rVert$ up and $m$ the field, in the body frame, east is $e = m \times u$ and north $n = u \times e$, each normalized. The rows of the rotation body to navigation frame are the navigation frame's axes in the body frame: $(n, e, -u)$ in NED and $(e, n, u)$ in ENU.

Note

Compare with MATLAB®'s ecompass, which gives the same orientation, as a rotation of points from the body to the navigation frame, in NED by default.

#### References

- "A passive system for determining the attitude of a satellite" (Black, 1964), AIAA Journal 2(7)

- `ecef_from_geodetic(p);`: Returns the Earth-centered, Earth-fixed coordinates [m] of a geodetic position on WGS-84.

```cpp
constexpr Vec3<double> ecef_from_geodetic(const Geodetic& p);
```

| Argument | Meaning |
| --- | --- |
| `p` | Latitude and longitude [rad], and height above the ellipsoid [m]. |

Returns: (x, y, z) [m]: x toward latitude 0 and longitude 0, z toward the north pole.

#### Algorithm

With $e^2 = f(2 - f)$ and the prime vertical radius $N = a / \sqrt{1 - e^2 \sin^2\varphi}$,

$$
x = (N + h)\cos\varphi\cos\lambda, \quad y = (N + h)\cos\varphi\sin\lambda, \quad
   z = \bigl(N (1 - e^2) + h\bigr)\sin\varphi .
$$

- `ned_from_geodetic(p, origin);`: Returns the position of a geodetic point in NED about an origin [m], for GNSS aiding.

```cpp
constexpr Vec3<double> ned_from_geodetic(const Geodetic& p, const Geodetic& origin);
```

The result is exact on the ellipsoid, not a flat-Earth approximation: north, east, and down along the axes of the local level frame at the origin. Take the origin once, a first fix or a surveyed point, and give each fix's result to `INSNavigator::update_position` on a navigator in NED.

```cpp
const Geodetic     origin{.latitude = 0.7854, .longitude = -1.2915, .height = 40.0}; // [rad, rad, m]
const Vec3<double> p = ned_from_geodetic(fix, origin); // [m]
```

| Argument | Meaning |
| --- | --- |
| `p` | The point: latitude and longitude [rad], and height above the ellipsoid [m]. |
| `origin` | The origin of the local frame, in the same units. |

Returns: (north, east, down) [m] from the origin.

#### Algorithm

The difference of the two Earth-centered positions, $d$, turned into the frame at the origin's latitude $\varphi_0$ and longitude $\lambda_0$:

$$
\begin{bmatrix} n \\ e \\ d \end{bmatrix} =
   \begin{bmatrix}
     -\sin\varphi_0\cos\lambda_0 & -\sin\varphi_0\sin\lambda_0 & \cos\varphi_0 \\
     -\sin\lambda_0 & \cos\lambda_0 & 0 \\
     -\cos\varphi_0\cos\lambda_0 & -\cos\varphi_0\sin\lambda_0 & -\sin\varphi_0
   \end{bmatrix} d .
$$

Note

Compare with MATLAB®'s lla2ned with the method "ellipsoid", which takes degrees.

- `enu_from_geodetic(p, origin);`: Returns the position of a geodetic point in ENU about an origin [m], for GNSS aiding.

```cpp
constexpr Vec3<double> enu_from_geodetic(const Geodetic& p, const Geodetic& origin);
```

It is `ned_from_geodetic` with its axes as ENU names them: east, north, and up.

| Argument | Meaning |
| --- | --- |
| `p` | The point: latitude and longitude [rad], and height above the ellipsoid [m]. |
| `origin` | The origin of the local frame, in the same units. |

Returns: (east, north, up) [m] from the origin.

Note

Compare with MATLAB®'s lla2enu with the method "ellipsoid", which takes degrees.

## Constants

| Constant | Meaning |
| --- | --- |
| `kStandardGravity` | Standard gravity magnitude [m/s²] (CGPM conventional value). |
| `kWgs84SemiMajorAxis` | The WGS-84 ellipsoid's semi-major axis [m]. |
| `kWgs84Flattening` | The WGS-84 ellipsoid's flattening. |

## References

- "Principles of GNSS, Inertial, and Multisensor Integrated Navigation Systems" (Groves, 2013), §2.3–2.4
