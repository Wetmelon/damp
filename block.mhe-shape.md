# MHE shape

Gives the sizes of a moving-horizon estimator in its C++ type, for the rare place where you write the type out yourself: `MHE<MHEShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8}, float>`.

Header <damp/estimation/mhe_shape.hpp>, Category Kalman filters and observers

## Overview

Most code never needs this. A design call works the sizes out from the plant, the window, and the options, and `Law<kRes, T>` and `MHE estimator{res}` take them from its result. Where you write the type out, name each size that is not 0:

```cpp
MHE<MHEShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8, .nxc = 1}, float> estimator{}; // assigned a design at start-up
```

`runtime_t<decltype(res), float>` is often simpler: it is the same type, taken from the design's result with no size written out.

## MHEShape

Lists the sizes of a moving-horizon estimator, such as its states, readings, and window, and its optional features.

Each field is named where it is written, and a field left out is the design's without the option that sets it: `MHE<MHEShape{.nx = 2, .nu = 1, .ny = 1, .nh = 8, .nd = 1, .nxc = 1}, float>` is an MHE on two states over a window of 9 that estimates one disturbance state and bounds one state.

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
| `parts` | `Holds` | What the estimator holds beyond its window: `Holds::point`, an operating point, `Holds::recursive_arrival`, a `RecursiveArrival`'s covariance, `Holds::start_covariance`, the P₀ it starts from, and `Holds::innovation_gate`, an `InnovationGate`. |

- `nxl();`: Returns the plant's states and its input delay states: where the late readings' states start on the model.

```cpp
constexpr size_t nxl() const;
```

- `nxr();`: Returns the late readings' delay states, nod per output.

```cpp
constexpr size_t nxr() const;
```

- `nxe();`: Returns the states of the model before the disturbance: the plant's, the input delay states, then the late readings'.

```cpp
constexpr size_t nxe() const;
```

- `nxk();`: Returns the filter's states, the model [x; v; late readings; d]: what `MHE::state()` returns.

```cpp
constexpr size_t nxk() const;
```

- `holds_input_delay();`: Whether the runtime holds the input delay states (false: the window estimates them).

```cpp
constexpr bool holds_input_delay() const;
```

- `nxd();`: Returns the input delay states the runtime holds, the inputs applied over the last nid periods (0 where the window estimates them).

```cpp
constexpr size_t nxd() const;
```

- `nxw();`: Returns the states the window estimates at each sample: the model's but the input delay states the runtime holds, and the late readings' past the first of each output, which are earlier window states' readings.

```cpp
constexpr size_t nxw() const;
```

- `nut();`: Returns the inputs the runtime takes, [u; d]: u, then the measured disturbance.

```cpp
constexpr size_t nut() const;
```

- `nuw();`: Returns the inputs the window reads, [u; d; v]: the runtime's, then the input delay states it holds.

```cpp
constexpr size_t nuw() const;
```

- `about_point();`: Whether the estimator runs about an operating point.

```cpp
constexpr bool about_point() const;
```

- `recursive_arrival();`: Whether the estimator propagates its arrival covariance each tick, a `RecursiveArrival`'s (false: the arrival's weight is the design's).

```cpp
constexpr bool recursive_arrival() const;
```

- `start_covariance();`: Whether the design gave the covariance the arrival starts from, an `InitialCovariance`'s P₀ (false: P∞).

```cpp
constexpr bool start_covariance() const;
```

- `gated();`: Whether every reading passes a gate, the design's `InnovationGate`.

```cpp
constexpr bool gated() const;
```

- `nxg();`: Returns the states of the filter whose covariance the gate weighs a reading with: the model's but the input delay states the runtime holds.

```cpp
constexpr size_t nxg() const;
```

- `operator==(const MHEShape&);`: Whether two shapes are the same.

```cpp
constexpr bool operator==(const MHEShape&) const;
```

## InputDelayStates

Says who holds an MHE's input delay states: the runtime, which records the inputs applied, or the window, which estimates them.

| Value | Meaning |
| --- | --- |
| `held` | The runtime holds them and the window reads them as inputs (every design but an `InputDisturbance` on a delayed input). |
| `estimated` | The window estimates them, after the plant's states (an `InputDisturbance` on a delayed input). |
