# MPC shape

Names the sizes of an MPC and the parts it holds, as one value: `MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1}, float>`.

Header <damp/controllers/mpc_shape.hpp>, Category MPC

## Overview

A design call fills the shape of its `design::MPCResult` from the plant, the horizons, and the options, and `MPC law{res}` and `Law<kRes, T>` deduce it. A type written out names each size it sets, and leaves out the rest:

```cpp
MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 15, .nc = 5, .nz = 1}, float> law{}; // assigned a design at start-up
```

`runtime_t<decltype(res), float>` names the same runtime from a result's type, with no shape written out.

## MpcShape

Names the sizes of an MPC and what it holds beyond its QP: the shape of a `design::MPCResult`, of its QP (`design::MPCArtifacts`), and of the `MPC` that runs it.

Each field is named where it is written, and a field left out is the design's without the option that sets it: `MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 4, .nz = 1, .nyc = 1}, float>` is an MPC on two states over 10 steps and 4 moves that holds its output at `y_ref` and bounds it, on the measured state.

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
| `nid` | `size_t` | Input delay states per input, nid·nu states after the plant's (0: none). |
| `nuc` | `size_t` | Inputs with limits held: nu, or 0 on the Law of a `constexpr` design without an `ActuatorLimits`. |
| `ndu` | `size_t` | Inputs with a move limit: nu with an `ActuatorRateLimits` (0: none). |
| `nyc` | `size_t` | Outputs with limits, an `OutputLimits`' (0: none). |
| `nxc` | `size_t` | States with limits, a `StateLimits`' (0: none). |
| `nt_max` | `size_t` | Rows held for the terminal set, the room an `InvariantSet<N>` names (0: none). |
| `parts` | `Holds` | What the law holds beyond its QP: `Holds::point`, an operating point (an `OperatingPoint`, or a linearization as the plant). |

- `nxl();`: The law's model: the plant's states, then the input delay states.

```cpp
constexpr size_t nxl() const;
```

- `ndm();`: The disturbance channels [d̂; d] of the QP and the target: the nd estimated, then the nm measured.

```cpp
constexpr size_t ndm() const;
```

- `about_point();`: Whether the law runs about an operating point.

```cpp
constexpr bool about_point() const;
```

- `operator==(const MpcShape&);`: Whether two shapes are the same.

```cpp
constexpr bool operator==(const MpcShape&) const;
```
