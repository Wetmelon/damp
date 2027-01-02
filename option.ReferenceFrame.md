# ReferenceFrame

Sets the navigation frame an orientation filter estimates in: NED, the default, or ENU.

Header <damp/estimation/sensor_fusion.hpp>, Kind design::kind::ReferenceFrame, Category Attitude and navigation

## Description

The frame sets which way is up, so what the accelerometer reads at rest and level, and which axis is magnetic north:

| Frame | Up | Magnetic north | Body axes at the identity | The accelerometer at rest and level |
| --- | --- | --- | --- | --- |
| `NavFrame::NED` (default) | −z | +x | forward, right, down | (0, 0, −g) |
| `NavFrame::ENU` | +z | +y | forward, left, up | (0, 0, +g) |

Without it a filter is in NED, as `INSNavigator` and `ESKFOrientationFilter` are by default, and as MATLAB®'s ahrsfilter and imufilter are. The runtime's `frame()` says which, and a redesign in the other frame is refused, since the estimate it keeps would be in the wrong one.

```cpp
constexpr auto kDesign = design::mahony({.Kp = 1.0, .Ki = 0.1}, design::ReferenceFrame{NavFrame::ENU});
```

## Fields

```cpp
design::ReferenceFrame{.frame = …}
```

| Field | Type | Meaning |
| --- | --- | --- |
| `.frame` | `NavFrame` | The navigation frame: `NavFrame::NED` (default) or `NavFrame::ENU`. |

## Designs

- `design::complementary`

The frame of an orientation, NED by default. A `ScalarEstimate` has none, and refuses one at compile time.

- `design::madgwick`

The frame of the orientation, NED by default.

- `design::mahony`

The frame of the orientation, NED by default.
