# OutputInverse

Runs a stable inverse of a model: the state and the input that make its outputs follow a reference over a preview.

Header <damp/design/model_inverse.hpp>, Category State feedback and MPC

## Description

Runs a design of `design::output_inverse`. Each tick takes the reference `y*` of the controlled outputs, now and at `NP − 1` samples ahead, and returns `x*` and `u*`: the state and the input now of the model's trajectory through it. A law takes them as its `x_ref` and `u_ref`. A tick costs seven matrix–vector products.

```cpp
constexpr double kTs = 0.01;
static constexpr auto kInverse = design::output_inverse<14>(plant, kTs, design::TrackedOutputs{{0, 1}});
static constinit OutputInverse inverse{kInverse.as<float>()};
// each tick:
const auto p = inverse.step(preview); // preview[j] is y* j samples ahead, preview[0] now
u = law.control(p.x, p.u);            // a regulator
u = law.control({}, p.x, p.u);        // a law that takes y_ref: 0, since p adds to its target
```

#### Preview

Move the preview on by one sample each tick. The zero dynamics of the model are a state of the runtime. They start at rest, and `reset()` returns them there, so start with a reference that is constant over the whole first preview. With a zero outside the unit circle, a step that is already `n` samples ahead in the first preview is missed as by a preview of `n + 1` samples (`OutputInverseResult::output_miss`).

#### Input delay

With an `InputDelay`, `x*` is the model's state: the plant's, then the delay states. A law's `x_ref` is the plant's, so give it the leading entries of `p.x`. The law puts `u_ref` in its own delay states. That is exact at a steady state and not in a transient, where the inputs on their way are not `u*`.

#### Operating point

About an operating point (a design on a linearization, or with an `OperatingPoint` option), `y*`, `x*`, and `u*` are absolute, as a regulator about that point takes `x_ref` and `u_ref`. Beside `y_ref`, a law takes them as a difference from its target.

#### A design that failed

A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `step()` returns 0.

## Designs

| Design | What it does |
| --- | --- |
| `output_inverse` | Computes a stable inverse of a model, which gives the state and the input that make its outputs follow a reference. |

## Construction

- `OutputInverse();`: Constructs an inverse with no design: `valid()` is false and `step()` returns 0, until a design is assigned or `set_gains` installs one.

```cpp
constexpr OutputInverse();
```

- `OutputInverse(result);`: Runs a design of `design::output_inverse`, in any scalar.

```cpp
template<typename U, auto OP>
constexpr OutputInverse(const design::OutputInverseResult<NX, NU, NP, U, OP>& result);
```

A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false. A `Law<kRes, T>` reads the maps from its type instead.

## Object functions

- `valid();`: Returns whether it has a design it runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, until a design is assigned or `set_gains` installs one, and when built from a design it refuses: one that failed, or with an entry that is not finite. It then returns 0.

- `set_gains(result);`: Installs a redesign of the same shape, with its operating point, and keeps the state of the zero dynamics.

```cpp
template<typename U>
    requires(!Store::constant)
constexpr bool set_gains(const design::OutputInverseResult<NX, NU, NP, U, Store::about>& result);
```

For a plant re-identified at run time. Refused (false, nothing changed) for a failed design, an entry that is not finite, and on a `Law<kRes, T>::Tunable` for a nonzero where its design has an exact 0. A `Law<kRes, T>` has no `set_gains`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `result` | The redesign, in any scalar. |

Returns: Whether it was installed.

- `operating_point();`: Returns the operating point the maps run about, the plant's `.x` and `.u`.

```cpp
constexpr auto operating_point() const;
```

Present on a design that took a point. The y of the controlled outputs there is `point.y`.

- `set_operating_point(op);`: Moves the operating point to the plant's point `op` and keeps the maps and the state of the zero dynamics.

```cpp
template<size_t GX, size_t GU, size_t GY, typename U>
    requires(Store::point && !Store::constant)
constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op);
```

`.x` and `.u` left out are 0. The inverse reads the point's y, so a point without `.y` does not compile. Each input delay state goes to the point's u. Refused (false, nothing changed) for an entry that is not finite, and on an inverse that is not `valid()`. Absent on a `Law<kRes, T>`, whose point is a constant of the type, and on a design that took no point.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `op` | The plant's operating point, in any scalar. |

Returns: Whether the point was moved.

- `step(y_ref);`: Returns the state and the input of the trajectory now, then moves the zero dynamics on by one sample.

```cpp
constexpr TargetPoint<NX, NU, T> step(const Preview& y_ref);
```

| Argument | Meaning |
| --- | --- |
| `y_ref` | Reference of the controlled outputs, `y_ref`[j] at j samples ahead and `y_ref`[0] now (absolute about an operating point). |

Returns: x* and u* now, absolute about an operating point

- `reset();`: Returns the zero dynamics to rest.

```cpp
constexpr void reset();
```

## Fields

| Field | Type | Meaning |
| --- | --- | --- |
| `x_hold` | `Store::x_hold` | x* per unit y*ₖ. |
| `u_hold` | `Store::u_hold` | u* per unit y*ₖ. |
| `x_preview` | `Store::x_preview` | x* per unit preview step. |
| `u_preview` | `Store::u_preview` | u* per unit preview step. |
| `zero_dynamics` | `Store::zero_dynamics` | The stable zero dynamics. |
| `zero_preview` | `Store::zero_preview` | Their input per unit preview step. |
| `u_zero` | `Store::u_zero` | u* per unit zero-dynamics state. |
| `point` | `Point` | The operating point y*, x*, and u* are absolute about (a design that took one). |
| `zero_dynamics_state` | `ColVec<NX, T>` | The stable zero dynamics' state (0 at rest). |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NX` | States of the model: the plant's, then NU per period of an `InputDelay`. |
| `NU` | Inputs, and as many controlled outputs. |
| `NP` | Samples in the preview: the reference now and NP − 1 ahead. |
| `T` | Scalar type. |
| `Store` | Where the maps live: in the object, dense (the default), or on a `constexpr` design's nonzeros, as `Law<kRes, T>` and its `::Tunable` name it. |

## Algorithm

With $d_l = y^\star_{k+l} - y^\star_k$ the preview's steps, stacked for $l = 1 \ldots NP - 1$, and $s$ the state of the zero dynamics,

$$
x^\star_k = X_h y^\star_k + X_p d + s_k,\qquad
   u^\star_k = U_h y^\star_k + U_p d + U_s s_k,\qquad
   s_{k+1} = S s_k + S_p d .
$$

About an operating point, the maps take $y^\star_k - y_{op}$, and $x_{op}$ and $u_{op}$ are added to the results.
