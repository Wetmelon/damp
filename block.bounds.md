# Bounds

Gives a lower and an upper limit for each entry of a vector.

Header <damp/toolbox/bounds.hpp>, Category Laws and limits

## Overview

Every limit in the library has the same shape: a closed interval $[\,\text{lower}_i,\ \text{upper}_i\,]$ per channel. A set of state limits is a `Bounds<Nx>` and a set of output or actuator limits is a `Bounds<Nu>`: the same type on a different vector. The ends are column vectors, so they enter matrix expressions directly. A scalar saturation pair is a `Bounds<1>`, `{.lower = lo, .upper = hi}`: the PID output and integrator limits, the ESC and relay-autotune clamps and the SOGI-FLL frequency range. The vector form carries the MPC input, move, and output limits and the MHE state limits. `Bounds::symmetric` builds the symmetric box $|x_i|\le \text{max}_i$.

It holds hard constraints only. A soft or weighted constraint (an MPC cost coefficient or a slack penalty per channel) pairs a `Bounds` with a weight, which `Bounds` does not hold.

A design's result holds its limits as `Bounds`, the box that its `ActuatorLimits`, `OutputLimits`, or `StateLimits` option gave. A clamp of your own on a vector, a saturation channel by channel, is `saturate(x)`, and `contains(x)` tests whether every channel is inside.

#### Example

```cpp
// A two-input command, each clamped to its own range
constexpr Bounds<2> kBox{.lower = {-12.0, 0.0}, .upper = {12.0, 1.0}};
constexpr auto      u = kBox.saturate(ColVec{15.0, 0.5}); // 12, 0.5
static_assert(kBox.contains(u));
```

## Bounds

Limits each channel of a vector to a closed interval.

An aggregate: `{.lower = -12.0, .upper = 12.0}` for one channel (a one-element `ColVec` takes its scalar), `{.lower = {-1.0, -2.0}, .upper = {1.0, 2.0}}` for two. Name each end: `Bounds<1>{12.0}` does not compile, and `Bounds::symmetric` gives ±12. An end left out stays unbounded. The default is unbounded: every end at the widest finite value, ∓`max()`. The ends are never ±Inf, because the library builds under -ffinite-math-only, where producing ±Inf is undefined. A zero-initialised box would clamp every channel to 0.

| Field | Type | Meaning |
| --- | --- | --- |
| `lower` | `ColVec<N, T>` | Lower end of each channel's interval, lower(i) ≤ x(i). |
| `upper` | `ColVec<N, T>` | Upper end of each channel's interval, x(i) ≤ upper(i). |

- `saturate(ColVec<N, T> x);`: Clamps each channel of `x` into its interval.

```cpp
constexpr ColVec<N, T> saturate(const ColVec<N, T>& x) const;
```

It is `damp::clamp` per channel, which has no precondition: an interval whose lower end is above its upper one (which `valid()` refuses at design, but a member set at run time can hold) returns its upper end on every backend.

- `contains(ColVec<N, T> x);`: Returns true if every channel of `x` is within its interval.

```cpp
constexpr bool contains(const ColVec<N, T>& x) const;
```

- `valid();`: Returns true if the box is usable: every end finite (∓`max()` for none) and no lower end above its upper one.

```cpp
constexpr bool valid() const;
```

- `saturate(T x);`: Clamps a scalar into the interval of a single-channel box.

```cpp
constexpr T saturate(T x) const;
```

- `contains(T x);`: Returns true if a scalar is within the interval of a single-channel box.

```cpp
constexpr bool contains(T x) const;
```

- `as<U>();`: Converts the box to scalar type U, end by end. A finite end at or beyond `max()`/4 in T is unbounded and becomes ±`max()` of U, and so does a finite end past the range of a narrower U: a plain cast of either to float would overflow. A NaN or ±Inf end stays one, for `valid()` to refuse.

```cpp
template<typename U>
constexpr Bounds<N, U> as() const;
```

- `symmetric(mag);`: Builds the symmetric box [−mag, +mag] per channel, the |xᵢ| ≤ magᵢ convention.

```cpp
static constexpr Bounds symmetric(const ColVec<N, T>& mag);
```

## See also

- `design::ActuatorLimits`, `design::OutputLimits`, `design::StateLimits`, `PIDController`
