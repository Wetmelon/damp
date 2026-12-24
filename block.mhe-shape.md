# MHE shape

Names the sizes of a moving-horizon estimator and the parts it holds, as one value: `MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8}, float>`.

Header <damp/estimation/mhe_shape.hpp>, Category Kalman filters and observers

## Overview

A design call fills the shape of its `design::MHEResult` from the plant, the horizon, and the options, and `MHE estimator{res}` and `Law<kRes, T>` deduce it. A type written out names each size it sets, and leaves out the rest:

```cpp
MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8, .nxc = 1}, float> estimator{}; // assigned a design at start-up
```

`runtime_t<decltype(res), float>` names the same runtime from a result's type, with no shape written out.

## MheShape

Names the sizes of a moving-horizon estimator and what it holds beyond its window: the shape of a `design::MHEResult` and of the `MHE` that runs it.

Each field is named where it is written, and a field left out is the design's without the option that sets it: `MHE<MheShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8, .nd = 1, .nxc = 1}, float>` is an MHE on two states over a window of 9 that estimates one disturbance state and bounds one state.

The estimate is on the design's model, [x; v; late readings; d]: `nxl()` is the plant with its input delay states, `nxe()` the model before the disturbance, and `nxk()` the whole, what `MHE::state()` returns. Each window state holds `nxw()` of them, the ones the window estimates.

| Field | Type | Meaning |
| --- | --- | --- |
| `nx` | `size_t` | Plant states. |
| `nu` | `size_t` | Plant inputs u. |
| `ny` | `size_t` | Outputs. |
| `nh` | `size_t` | Estimation horizon [samples]: the window holds nh + 1 states, nh ≥ 1. |
| `nd` | `size_t` | Disturbance states of a disturbance model, last in each window state (0: none). |
| `nm` | `size_t` | Measured-disturbance inputs after u, a `MeasuredDisturbance`'s (0: none). |
| `nid` | `size_t` | Input delay states per input, an `InputDelay`'s: nid·nu states after the plant's (0: none). |
| `nod` | `size_t` | Delay states per output of a late reading, an `OutputDelay`'s (0: none). |
| `nxc` | `size_t` | States with limits, a `StateLimits`' (0: none, no rows). |
| `ndc` | `size_t` | Disturbance states with rows on d̂: nd, or 0 on the Law of a `constexpr` design without a `DisturbanceLimits`. |
| `delay` | `InputDelayStates` | Who holds the input delay states: the runtime, or the window where an `InputDisturbance` adds d to them. |
| `parts` | `Holds` | What the estimator holds beyond its window: `Holds::point`, an operating point. |

- `nxl();`: The plant's states, then its input delay states: where the late readings' states start on the model.

```cpp
constexpr size_t nxl() const;
```

- `nxr();`: The late readings' delay states, nod per output.

```cpp
constexpr size_t nxr() const;
```

- `nxe();`: The model before the disturbance: the plant's states, the input delay states, then the late readings'.

```cpp
constexpr size_t nxe() const;
```

- `nxk();`: The filter's states, the model [x; v; late readings; d]: what `MHE::state()` returns.

```cpp
constexpr size_t nxk() const;
```

- `holds_input_delay();`: Whether the runtime holds the input delay states (false: the window estimates them).

```cpp
constexpr bool holds_input_delay() const;
```

- `nxd();`: The input delay states the runtime holds, the inputs applied over the last nid periods (0 where the window estimates them).

```cpp
constexpr size_t nxd() const;
```

- `nxw();`: The states the window estimates at each sample: the model's but the input delay states the runtime holds, and the late readings' past the first of each output, which are earlier window states' readings.

```cpp
constexpr size_t nxw() const;
```

- `nut();`: The inputs the runtime takes, [u; d]: u, then the measured disturbance.

```cpp
constexpr size_t nut() const;
```

- `nuw();`: The inputs the window reads, [u; d; v]: the runtime's, then the input delay states it holds.

```cpp
constexpr size_t nuw() const;
```

- `about_point();`: Whether the estimator runs about an operating point.

```cpp
constexpr bool about_point() const;
```

- `operator==(const MheShape&);`: Whether two shapes are the same.

```cpp
constexpr bool operator==(const MheShape&) const;
```

## InputDelayStates

Says who holds an MHE's input delay states: the runtime, which records the inputs applied, or the window, which estimates them.

| Value | Meaning |
| --- | --- |
| `held` | The runtime holds them and the window reads them as inputs (every design but an `InputDisturbance` on a delayed input). |
| `estimated` | The window estimates them, after the plant's states (an `InputDisturbance` on a delayed input). |
