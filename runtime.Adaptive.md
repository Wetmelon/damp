# Adaptive

Runs the law of `design::adaptive`, and designs it again on the plant given to `set_plant`.

Header <damp/controllers/adaptive.hpp>, Category Adaptive control

## Description

Every other member is the law's own: the tick, the limits, `track`, and the rest.

`Law<kLoop, T>` holds its gains in RAM, dense, as any plant's design has to fit, and so do its `::Tunable` and `::Dense`, which are the same.

## Designs

| Design | What it does |
| --- | --- |
| `adaptive` | Makes a controller that you can design again while it runs, for a plant that changes. |

## Construction

- `Adaptive();`: Constructs a law with no design: `valid()` is false until `set_plant` or `set_gains` gives it one.

```cpp
constexpr Adaptive();
```

- `Adaptive(result);`: Constructs the law from its design, in any scalar. A failed one does not compile when constant-evaluated, and at run time leaves the law not `valid()`.

```cpp
template<typename U, typename Design>
constexpr Adaptive(const design::AdaptiveResult<U, Design, F>& result);
```

## Object functions

| Member | What it is |
| --- | --- |
| `set_plant(plant)` | Designs the law again on that plant, and installs the design; false, nothing changed, where it fails. |
| `set_gains(res)` | Installs a design made elsewhere, such as `kLoop.design_at(plant)` in a background task. |

- `set_plant(plant);`: Designs the law again on `plant`, with the function of `design::adaptive`, and installs the design from the next tick on.

```cpp
template<typename Plant>
    requires requires(Live& law, const Plant& p) { law.set_gains(F{}(p)); }
constexpr bool set_plant(const Plant& plant);
```

The limits in force and the law's memory stay, as on `set_gains(res)`.

Note

One context owns a law: call this between ticks, from the context that runs them (Guide: Who owns a law).

| Argument | Meaning |
| --- | --- |
| `plant` | The plant, in any scalar, in a form the design function takes. |

Returns: True when the new design is in force. False, with nothing changed, where the design fails on this plant or the law refuses it. `kLoop.design_at(plant).status` says why.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Live` | The law that runs: the design's `::Dense`. |
| `F` | The design function's type. |

## See also

- `design::adaptive`
