# PerChannel

Runs a filter for each entry of a vector, as `design::per_channel` lists them.

Header <damp/controllers/per_channel.hpp>, Category Cascade control

## Description

`Series::filter()` and `Prefilter::filter()` return one on a law with several channels. It runs on its own too: an LQG that splits its tick into `update`, `control`, and `predict` filters its references with one.

```cpp
static constexpr auto kSmoothed = design::per_channel(kSmooth, design::Through{});
static constinit Law<kSmoothed, float> smooth;
const auto u = law.control(smooth.step({r0, r1})); // each period
```

## Designs

| Design | What it does |
| --- | --- |
| `per_channel` | Lists a filter, an actuator curve, or a dead zone for each channel of a controller with several commands or references. |

## Construction

- `PerChannel();`: Constructs the filters of a `constexpr` design, whose type holds them; without a design they are not `valid()`.

```cpp
constexpr PerChannel();
```

- `PerChannel(result);`: Constructs the filters from their designs. A failed one does not compile when constant-evaluated, and at run time leaves them not `valid()`.

```cpp
template<class R>
constexpr PerChannel(const R& result);
```

## Object functions

| Member | What it is |
| --- | --- |
| `step(x)` | One tick: each filter on its entry; an entry with a `design::Through` as it is. |
| `reset()``reset(x)` | Every filter at rest, on 0 or on x. |
| `part<I>()` | The I-th channel's filter, with its own functions. |
| `valid()` | Whether every filter runs. |
| `set_gains(res)` | Installs another list of the same kinds of filters, or nothing. |

- `step(x);`: Runs one tick: each filter on its entry of `x`.

```cpp
constexpr ColVec<N, T> step(const ColVec<N, T>& x);
```

Returns: The filtered entries; 0 where the filters are not `valid()`.

- `reset(x);`: Starts every filter at rest on a constant input `x`.

```cpp
constexpr bool reset(const ColVec<N, T>& x);
```

Returns: False, nothing changed, for an entry that is not finite.

## Template arguments

| Argument | Meaning |
| --- | --- |
| `T` | Scalar type, float or double. |
| `Store` | Where the filters' designs live, set by `Law<kRes, T>` or deduced from the design. |
| `N` | The number of channels. |

## See also

- `design::per_channel`
