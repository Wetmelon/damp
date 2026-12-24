# LQ shape

Names the sizes of an LQ law and the parts it holds, as one value: `LQR<LqShape{.nx = 2, .nu = 1}, float>`.

Header <damp/controllers/lq_shape.hpp>, Category State feedback (MIMO)

## Overview

A design call fills the shape of its `design::StateFeedbackResult` from the plant and the options, and `StateFeedback law{res}`, `LQR law{res}`, and `Law<kRes, T>` deduce it. A type written out names each size it sets, and leaves out the rest:

```cpp
LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1}, float> law{}; // assigned a design at start-up
```

`runtime_t<decltype(res), float>` names the same runtime from a result's type, with no shape written out.

## LqShape

Names the sizes of an LQ law and what it holds beyond its gains: the shape of a `design::StateFeedbackResult` and of the `StateFeedback` that runs it.

Each field is named where it is written, and a field left out is the design's without the option that sets it: `LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1}, float>` is an LQI on two states that integrates one output, with no `TrackedOutputs`.

`nd` repeats the disturbance states of the law's filter, which its type names too: the limits read it, `design::StateFeedbackLimits` taking the limits' sizes alone (`nx`, `nu`, `ni`, `nd`, `ndu`, and `nc`), and the law and its result refuse a shape whose `nd` is not their filter's. An LQG with a disturbance model written out names it in both shapes: `LQG<LqShape{.nx = 1, .nu = 1, .nz = 1, .nd = 1}, FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1, .nd = 1}, double>, double>`.

| Field | Type | Meaning |
| --- | --- | --- |
| `nx` | `size_t` | Plant states. |
| `nu` | `size_t` | Inputs. |
| `ni` | `size_t` | Integrators (0: none). |
| `ny` | `size_t` | Measured outputs: a filter's readings, or those the integrators read through C on a measured state. |
| `nz` | `size_t` | Outputs held at `y_ref` by the steady-state target (0: none). |
| `nid` | `size_t` | Input delay states per input, nid·nu states after the plant's (0: none). |
| `nd` | `size_t` | The filter's disturbance states, d̂ beside x̂, with a disturbance model (0: none). |
| `nm` | `size_t` | Measured-disturbance inputs (0: none). |
| `ndu` | `size_t` | Inputs with a move limit: nu with an `ActuatorRateLimits` (0: none). |
| `nyp` | `size_t` | The operating point's outputs, the plant's ny, for a design about one (0: none). |
| `nc` | `size_t` | The demand limit's caps: 1 for a `DemandLimit` or none, more for nested `DemandLimits`. |
| `parts` | `Holds` | What the law holds beyond its gains: `Holds::handover`, the fade of the mismatch after a track (a Handover). |

- `nxl();`: The law's model: the plant's states, then the input delay states.

```cpp
constexpr size_t nxl() const;
```

- `nk();`: The gain's state: the law's model, then the integrators.

```cpp
constexpr size_t nk() const;
```

- `nr();`: The size of `y_ref`: the held outputs, or one per integrator (0: a regulator).

```cpp
constexpr size_t nr() const;
```

- `operator==(const LqShape&);`: Whether two shapes are the same.

```cpp
constexpr bool operator==(const LqShape&) const;
```
