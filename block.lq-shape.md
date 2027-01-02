# LQ shape

Gives the sizes of an LQ controller in its C++ type, for the rare place where you write the type out yourself: `LQR<LQShape{.nx = 2, .nu = 1}, float>`.

Header <damp/controllers/lq_shape.hpp>, Category State feedback

## Overview

Most code never needs this. A design call works the sizes out from the plant and the options, and `Law<kRes, T>`, `LQR law{res}`, and `StateFeedback law{res}` take them from its result. Where you write the type out, name each size that is not 0:

```cpp
LQI<LQShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1}, float> law{}; // assigned a design at start-up
```

`runtime_t<decltype(res), float>` is often simpler: it is the same type, taken from the design's result with no size written out.

## LQShape

Lists the sizes of an LQ controller, such as its states, inputs, and integrators, and its optional features.

Each field is named where it is written, and a field left out is the design's without the option that sets it: `LQI<LQShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1}, float>` is an LQI on two states that integrates one output, with no `TrackedOutputs`.

`nd` repeats the disturbance states of the law's filter, which its type names too: the limits read it, `detail::StateFeedbackLimits` taking the limits' sizes alone (`nx`, `nu`, `ni`, `nd`, and `ndu`), and the law and its result refuse a shape whose `nd` is not their filter's. An LQG with a disturbance model written out names it in both shapes: `LQG<LQShape{.nx = 1, .nu = 1, .nz = 1, .nd = 1}, FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1, .nd = 1}, double>, double>`.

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
| `parts` | `Holds` | What the law holds beyond its gains: `Holds::handover`, the fade of the mismatch after a track (a Handover). |
| `family` | `LQFamily` | Names the design it comes from: `LQFamily::adrc` for `design::adrc`'s, which only ADRC runs, else `design::state_feedback`'s. |

- `nxl();`: Returns the states of the law's model: the plant's, then the input delay states.

```cpp
constexpr size_t nxl() const;
```

- `nk();`: Returns the states the gain reads: the law's model's, then the integrators.

```cpp
constexpr size_t nk() const;
```

- `nr();`: Returns the size of `y_ref`: the held outputs, or one per integrator (0: a regulator).

```cpp
constexpr size_t nr() const;
```

- `operator==(const LQShape&);`: Whether two shapes are the same.

```cpp
constexpr bool operator==(const LQShape&) const;
```

## LQFamily

Names the design an LQ law comes from, which picks the name that runs it: `LQR`, `LQI`, `LQG`, and `LQGI` run `design::state_feedback`'s, and `ADRC` runs `design::adrc`'s.

| Value | Meaning |
| --- | --- |
| `state_feedback` | `design::state_feedback`: LQR, LQI, LQG, or LQGI, by its options. |
| `adrc` | `design::adrc`: ADRC, which reports its last command as every SISO law does. |
