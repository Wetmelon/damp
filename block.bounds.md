# Bounds

Holds the closed-interval limits of a state, output, or input vector, one interval per channel.

Header <damp/toolbox/bounds.hpp>, Category Toolbox

## Bounds

Limits each channel of a vector to a closed interval.

An aggregate: `{.lower = -12.0, .upper = 12.0}` for one channel (a one-element `ColVec` takes its scalar), `{.lower = {-1.0, -2.0}, .upper = {1.0, 2.0}}` for two. An end left out stays unbounded. The default is unbounded: every end at the widest finite value, ∓`max()`. The ends are never ±Inf, because the library builds under -ffinite-math-only, where producing ±Inf is undefined. A zero-initialised box would clamp every channel to 0.

| Field | Type | Meaning |
| --- | --- | --- |
| `lower` | `ColVec<N, T>` | Lower end of each channel's interval, lower(i) ≤ x(i). |
| `upper` | `ColVec<N, T>` | Upper end of each channel's interval, x(i) ≤ upper(i). |

- `saturate(x);`: Clamps each channel of `x` into its interval.

```cpp
constexpr ColVec<N, T> saturate(const ColVec<N, T>& x) const;
```

It is `damp::clamp` per channel, which has no precondition: an interval whose lower end is above its upper one (which `valid()` refuses at design, but a member set at run time can hold) returns its upper end on every backend.

- `contains(x);`: Returns true if every channel of `x` is within its interval.

```cpp
constexpr bool contains(const ColVec<N, T>& x) const;
```

- `valid();`: Returns true if the box is usable: every end finite (∓`max()` for none) and no lower end above its upper one.

```cpp
constexpr bool valid() const;
```

- `saturate(x);`: Clamps a scalar into the interval of a single-channel box.

```cpp
constexpr T saturate(T x) const;
```

- `contains(x);`: Returns true if a scalar is within the interval of a single-channel box.

```cpp
constexpr bool contains(T x) const;
```

- `as();`: Converts the box to scalar type U, end by end. A finite end at or beyond `max()`/4 in T is unbounded and becomes ±`max()` of U, and so does a finite end past the range of a narrower U: a plain cast of either to float would overflow. A NaN or ±Inf end stays one, for `valid()` to refuse.

```cpp
template<typename U>
constexpr Bounds<N, U> as() const;
```

- `symmetric(mag);`: Builds the symmetric box [−mag, +mag] per channel, the |xᵢ| ≤ magᵢ convention.

```cpp
constexpr Bounds symmetric(const ColVec<N, T>& mag);
```
