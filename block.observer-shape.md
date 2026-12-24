# Observer shape

Names the sizes of a linear filter, as one value: `KalmanFilter<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>`.

Header <damp/estimation/observer_shape.hpp>, Category Kalman filters and observers

## Overview

A design call fills the shape of its `design::ObserverResult` from the plant and the options, and `KalmanFilter kf{res}`, `FixedGainObserver obs{res}`, and `Law<kRes, T>` deduce it. A type written out names each size it sets, and leaves out the rest:

```cpp
FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, float> obs{}; // assigned a design at start-up
```

`runtime_t<decltype(res), float>` names the same runtime from a result's type, with no shape written out.

## ObserverShape

Names the sizes of a linear filter: the shape of a `design::ObserverResult` and of the `KalmanFilter` or `FixedGainObserver` that runs it.

The sizes are the filter model's: `nx` counts the plant's states, its delay states, and the disturbance states, and `nu` the plant's inputs, then a `MeasuredDisturbance`'s. Each field is named where it is written, and a field left out is the design's without the option that sets it: `KalmanFilter<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, float>` is a Kalman filter on two plant states and an input disturbance, with noise on every state and every reading. A `FixedGainObserver` reads no noise, so its shape leaves `nw` and `nv` out.

A filter about an operating point names the plant the point is of (`nxp`, `nup`, and `nidp`), so that its `set_operating_point` takes the plant's point and places it on the model.

| Field | Type | Meaning |
| --- | --- | --- |
| `nx` | `size_t` | The filter's states: the plant's, its delay states, then the nd disturbance states. |
| `nu` | `size_t` | Inputs: the plant's, then a `MeasuredDisturbance`'s. |
| `ny` | `size_t` | Readings. |
| `nw` | `size_t` | Process-noise inputs, the columns of G (default: one per state; a `FixedGainObserver` leaves it out). |
| `nv` | `size_t` | Measurement-noise inputs, the columns of H (default: one per reading; a `FixedGainObserver` leaves it out). |
| `nd` | `size_t` | Disturbance states, last among the nx (0: none). |
| `nxp` | `size_t` | The plant's states, for a filter about an operating point: the plant the point is of (0: no point). |
| `nup` | `size_t` | The plant's inputs, before a `MeasuredDisturbance`'s (a filter about a point; 0 without one). |
| `nidp` | `size_t` | The plant's input delay states per input (a filter about a point; 0 without one). |

- `nxe();`: The filter's model before the disturbance: the plant's states, then its delay states.

```cpp
constexpr size_t nxe() const;
```

- `about_point();`: Whether the filter runs about an operating point.

```cpp
constexpr bool about_point() const;
```

- `operator==(const ObserverShape&);`: Whether two shapes are the same.

```cpp
constexpr bool operator==(const ObserverShape&) const;
```
