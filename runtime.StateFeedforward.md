# StateFeedforward

Runs a plant-inversion feedforward: the input that moves the model from one state reference to the next.

Header <damp/design/model_inverse.hpp>, Category State feedback (MIMO)

## Description

Runs a design of `design::state_feedforward`. Each tick takes the state reference now and one sample ahead, and costs two matrix–vector products. It holds no state. `StateFeedforward ff{res.as<float>()}` deduces the type from the result, and `Law<kRes, float>` names it for a struct member.

```cpp
// cart, kTs, kFf, and kLqr as on design::state_feedforward's page
static constinit StateFeedforward ff{kFf.as<float>()};
static constinit Law<kLqr, float> law;

// Each tick, along a planned trajectory: u* is the regulator's u_ref
float cart_tick(const ColVec<2, float>& x_ref, const ColVec<2, float>& x_ref_next, const ColVec<2, float>& x) {
    const auto u_ref = ff.control(x_ref, x_ref_next); // x_ref_next is one sample ahead
    return law.step(x_ref, u_ref, x);
}
```

About an operating point (a design on a linearization, or with an `OperatingPoint` option), `x*` and `u*` are absolute.

A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false, and `control()` returns 0.

## Designs

| Design | What it does |
| --- | --- |
| `state_feedforward` | Computes the feedforward input for a state reference by inverting the model. |

## Construction

- `StateFeedforward();`: Constructs a feedforward with no design: `valid()` is false and `control()` returns 0, until a design is assigned or `set_gains` installs one.

```cpp
constexpr StateFeedforward();
```

- `StateFeedforward(result);`: Runs a design of `design::state_feedforward`, in any scalar.

```cpp
template<typename U, auto OP>
constexpr StateFeedforward(const design::StateFeedforwardResult<NX, NU, U, OP>& result);
```

A failed design does not compile when it is constant-evaluated. At run time it leaves `valid()` false. A `Law<kRes, T>` reads the maps from its type instead.

## Object functions

- `control(x_ref, x_ref_next);`: Returns the input that moves the model from `x_ref` to `x_ref_next` in one sample.

```cpp
constexpr Command control(const ColVec<NX, T>& x_ref, const ColVec<NX, T>& x_ref_next) const;
```

Where no input does so exactly, it is the least-squares one.

| Argument | Meaning |
| --- | --- |
| `x_ref` | State reference now, x*ₖ (absolute about an operating point). |
| `x_ref_next` | State reference one sample ahead, x*ₖ₊₁. |

Returns: The input u*, for a law's `u_ref`: a number on a plant with one input, else a `ColVec`; absolute about an operating point.

- `valid();`: Returns whether it has a design it runs.

```cpp
constexpr bool valid() const;
```

False when default-constructed, until a design is assigned or `set_gains` installs one, and when built from a design it refuses: one that failed, or with an entry that is not finite. It then returns 0.

- `set_gains(result);`: Installs a redesign of the same shape, with its operating point.

```cpp
template<typename U>
constexpr bool set_gains(const design::StateFeedforwardResult<NX, NU, U, Store::about>& result);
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

Present on a design that took a point. The point's y is not read, and is left empty.

- `set_operating_point(op);`: Moves the operating point to the plant's point `op` and keeps the maps.

```cpp
template<size_t GX, size_t GU, size_t GY, typename U>
constexpr bool set_operating_point(const design::OperatingPoint<GX, GU, GY, U>& op);
```

A field left out is 0, and the point's y is not read. Each input delay state goes to the point's u. Refused (false, nothing changed) for an entry that is not finite, and on a feedforward that is not `valid()`. Absent on a `Law<kRes, T>`, whose point is a constant of the type, and on a design that took no point.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `op` | The plant's operating point, in any scalar. |

Returns: Whether the point was moved.

## Fields

| Field | Type | Meaning |
| --- | --- | --- |
| `B_pinv` | `auto` | B⁺: u* per unit state step. |
| `drift` | `auto` | B⁺(A − I): u* per unit state. |
| `point` | `Point` | The operating point x* and u* are absolute about (a design that took one). |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `NX` | States of the model: the plant's, then NU per period of an `InputDelay`. |
| `NU` | Inputs. |
| `T` | Scalar type. |
| `Store` | Where the maps live: in the object, dense (the default), or on a `constexpr` design's nonzeros, as `Law<kRes, T>` and its `::Tunable` name it. |

## Algorithm

$$
u^\star_k = B^+ (x^\star_{k+1} - x^\star_k) - B^+ (A - I)\, x^\star_k .
$$

About an operating point, the second product takes $x^\star_k - x_{op}$, and $u_{op}$ is added to the result.
