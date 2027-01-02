# MPC shape

Gives the sizes of an MPC in its C++ type, for the rare place where you write the type out yourself: `MPC<MPCShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1}, float>`. Lists the sizes that a nonlinear MPC is made of, each one named: the template argument of NMPC and of `design::NMPCResult`.

Header <damp/controllers/mpc_shape.hpp>, Header <damp/controllers/nmpc_shape.hpp>, Category Model predictive control

## Overview

Most code never needs this. A design call works the sizes out from the plant, the horizons, and the options, and `Law<kRes, T>` and `MPC law{res}` take them from its result. Where you write the type out, name each size that is not 0:

```cpp
MPC<MPCShape{.nx = 2, .nu = 1, .ny = 1, .np = 15, .nc = 5, .nz = 1}, float> law{}; // assigned a design at start-up
```

`runtime_t<decltype(res), float>` is often simpler: it is the same type, taken from the design's result with no size written out.

## MPCShape

Lists the sizes of an MPC, such as its states, inputs, horizons, and limited outputs, and its optional features.

Each field is named where it is written, and a field left out is the design's without the option that sets it: `MPC<MPCShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1, .nyc = 1}, float>` is an MPC on two states over 10 steps and 4 moves that holds its output at `y_ref` and bounds it, on the measured state.

The disturbances have one name each: `nd` the disturbance states a filter estimates, `nm` the inputs a `MeasuredDisturbance` measures, and `ndm()` the two together, the channels [d̂; d] of the QP and the target.

| Field | Type | Meaning |
| --- | --- | --- |
| `nx` | `size_t` | Plant states. |
| `nu` | `size_t` | Inputs. |
| `ny` | `size_t` | Outputs the QP predicts and weights: every row of the plant's C. |
| `np` | `size_t` | Prediction horizon [steps]. |
| `nc` | `size_t` | Control horizon [moves], 1 ≤ nc ≤ np. |
| `nz` | `size_t` | Outputs held at `y_ref` (0: a regulator, which takes no `y_ref`). |
| `nd` | `size_t` | Disturbance states the filter estimates, a disturbance model's (0: none). |
| `nm` | `size_t` | Measured-disturbance inputs, a `MeasuredDisturbance`'s (0: none). |
| `nmp` | `size_t` | Measured-disturbance inputs a tick takes ahead, over the horizon: nm with a `DisturbancePreview` (0: d is held over it). |
| `nid` | `size_t` | Input delay states per input, nid·nu states after the plant's (0: none). |
| `nuc` | `size_t` | Inputs with limits held: nu, or 0 on the Law of a `constexpr` design without an `ActuatorLimits`. |
| `ndu` | `size_t` | Inputs with a move limit: nu with an `ActuatorRateLimits` (0: none). |
| `nyc` | `size_t` | Outputs with limits, an `OutputLimits`' (0: none). |
| `nxc` | `size_t` | States with limits, a `StateLimits`' (0: none). |
| `ncl` | `size_t` | Limits on combinations of signals, a `CoupledLimits`' (0: none). |
| `nclp` | `size_t` | Points of the horizon each of those holds at: nc, np, or np + 1 (`detail::coupled_points`; 0: none). |
| `nui` | `size_t` | Inputs that take integer values, an `IntegerInputs`' (0: none). |
| `nh` | `size_t` | Moves held as a `HoldSteps` says: nc with one (0: each for one period, the last to the horizon's end). |
| `nt_max` | `size_t` | Rows held for the terminal set, the room an `InvariantSet<N>` names (0: none). |
| `parts` | `Holds` | What the law holds beyond its QP: `Holds::point`, an operating point (an `OperatingPoint`, or a linearization as the plant). |

- `nxl();`: Returns the states of the law's model: the plant's, then the input delay states.

```cpp
constexpr size_t nxl() const;
```

- `ndm();`: Returns the disturbance channels [d̂; d] of the QP and the target: the nd estimated, then the nm measured.

```cpp
constexpr size_t ndm() const;
```

- `about_point();`: Whether the law runs about an operating point.

```cpp
constexpr bool about_point() const;
```

- `operator==(const MPCShape&);`: Whether two shapes are the same.

```cpp
constexpr bool operator==(const MPCShape&) const;
```

## NMPCShape

Lists the sizes of a nonlinear MPC: its states, inputs, horizon, and limits.

`runtime_t<decltype(res), float>` names a design's runtime with no size written out.

| Field | Type | Meaning |
| --- | --- | --- |
| `nx` | `size_t` | States. |
| `nu` | `size_t` | Inputs. |
| `np` | `size_t` | Prediction horizon [steps]. |
| `nuc` | `size_t` | Inputs with limits: nu with an `ActuatorLimits` (0: none). |
| `ndu` | `size_t` | Inputs with a limit on their rate: nu with an `ActuatorRateLimits` (0: none). |
| `nxc` | `size_t` | States with limits, a `StateLimits`' (0: none). |

- `rows();`: Returns the rows that one step has in the QP.

```cpp
constexpr size_t rows() const;
```

- `variables();`: Returns the QP's variables: a correction of each input at every step, and the slack of the limits on the states.

```cpp
constexpr size_t variables() const;
```

- `operator==(const NMPCShape&);`: Whether two shapes are the same.

```cpp
constexpr bool operator==(const NMPCShape&) const;
```
