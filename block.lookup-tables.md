# Lookup tables

Interpolates fixed-size breakpoint tables in one, two, and three dimensions, and adapts the cell values of a table online.

Header <damp/toolbox/lookup.hpp>, Category Embedded toolbox

## Overview

A table maps a reading to a value where a straight line (`AffineCal`) does not fit: a sensor's curve, a gain schedule, a fan, efficiency, or torque-speed curve, or a motor's (id, iq) map. Which table for which data:

- one input: `Lut1D`, linear between breakpoints by default, `Interpolation::Cubic` for a curve with a continuous slope, or `nearest` for a value per band;

- two inputs: `Lut2D`, bilinear, or `SplineSurface` for a surface with a continuous slope;

- three inputs: `Lut3D`, trilinear;

- a table that learns its values from measurements as it runs, such as a feedforward map that a law's error corrects: `AdaptiveLut1D` and `AdaptiveLut2D`.

Breakpoints increase strictly. A query past the ends holds the end value by default (`Extrapolation::Clamp`), or continues the end segment's slope (`Extrapolation::Linear`).

#### Example

```cpp
// A gain schedule: a law's gain against speed [rad/s], smooth between the points
constexpr Lut1D<4, float> kp_of_speed{{0.0f, 100.0f, 300.0f, 600.0f},
                                      {2.0f, 1.6f, 1.1f, 0.8f},
                                      Extrapolation::Clamp,
                                      Interpolation::Cubic};
const float kp = kp_of_speed(speed);
```

The tables are `constexpr` and allocation-free, built at compile time and read on a tick. Breakpoints and values are `ColVec` and `Matrix` (a 3-D table's values are a flat `damp::array`), and a lookup finds its segment by a binary search, about log₂ N steps over N breakpoints.

## Lut1D

Interpolates a value from a table of increasing breakpoints in one dimension.

It stores `N` strictly increasing breakpoints `xs` and their values `ys` as `ColVec`. `operator()` interpolates as `interp` says (linear by default); `nearest` returns the nearest value. Queries outside `[xs[0], xs[N-1]]` follow the `oob` policy (clamp or linear extrapolation).

```cpp
// NTC: resistance (kΩ) -> temperature (°C). Breakpoints must increase, so a
// falling curve is tabulated from low to high resistance.
constexpr Lut1D<3, float> ntc{{3.6f, 10.0f, 32.6f}, {50.0f, 25.0f, 0.0f}};
float t = ntc(measured_kohm);
```

Note

Compare with MATLAB®'s interp1(xs, ys, x), and Simulink®'s 1-D Lookup Table.

| Field | Type | Meaning |
| --- | --- | --- |
| `xs` | `ColVec<N, T>` | Strictly increasing breakpoints. |
| `ys` | `ColVec<N, T>` | Value at each breakpoint. |
| `oob` | `Extrapolation` | Out-of-range policy. |
| `interp` | `Interpolation` | In-range interpolant. |

- `operator()(x);`: Returns the value interpolated at `x` as `interp` says, extrapolating per `oob`.

```cpp
constexpr T operator()(T x) const;
```

- `nearest(x);`: Returns the value of the breakpoint nearest to `x`, clamping to the breakpoint range.

```cpp
constexpr T nearest(T x) const;
```

- `nearest_index(x);`: Returns the index of the breakpoint nearest to `x`.

```cpp
constexpr size_t nearest_index(T x) const;
```

## Lut2D

Interpolates a value bilinearly from a grid of breakpoints in two dimensions.

Row breakpoints `rows` (length `R`) and column breakpoints `cols` (length `C`) index a grid of values `z` (`z(r, c)`), stored as a Matrix. `operator()(r, c)` bilinearly interpolates. Queries outside the grid follow `oob` per axis (clamp or linear end-segment extrapolation), as `Lut1D` and `Lut3D` do.

```cpp
// Efficiency map vs (speed, torque):
Lut2D<2, 2, float> eff{{0.0f, 1.0f}, {0.0f, 1.0f},
                       {{0.80f, 0.85f}, {0.88f, 0.92f}}};
float e = eff(speed, torque);
```

Note

Compare with MATLAB®'s interp2(cols, rows, z, c, r), and Simulink®'s 2-D Lookup Table.

| Field | Type | Meaning |
| --- | --- | --- |
| `rows` | `ColVec<R, T>` | Strictly increasing row breakpoints. |
| `cols` | `ColVec<C, T>` | Strictly increasing column breakpoints. |
| `z` | `Matrix<R, C, T>` | Grid values, z(row, col). |
| `oob` | `Extrapolation` | Out-of-range policy (applied per axis). |

- `operator()(r, c);`: Returns the value bilinearly interpolated at (`r`, `c`), extrapolating per `oob`.

```cpp
constexpr T operator()(T r, T c) const;
```

## Lut3D

Interpolates a value trilinearly from a grid of breakpoints in three dimensions.

Axis breakpoints `xs` / `ys` / `zs` (lengths `NX` / `NY` / `NZ`) index a dense value tensor `v` with layout $v(i,j,k) \mapsto \mathrm{index}\, i\cdot(N_Y N_Z) + j\cdot N_Z + k$ (x slowest, z fastest). `operator()(x, y, z)` trilinearly interpolates using the same `inverse_lerp` / `lerp` path as `Lut2D`. Queries outside the grid follow `oob` per axis (clamp or linear end-segment extrapolation).

A typical use is a three-parameter map such as the volumetric efficiency of a hydraulic pump, $\eta_v = f(V_g, \omega, p)$. The axis roles are yours; for that map:

- `xs` = displacement fraction $V_g$ (or swash fraction) ∈ [0, 1]

- `ys` = shaft speed $\omega$ [rad/s] (or rpm if the grid is in rpm)

- `zs` = differential pressure $p$ [Pa] (or bar if the grid is in bar)

- `v` = $\eta_v$ (or another scalar map value) at each grid node

Keep units consistent between the breakpoints and the query arguments; the table does not convert units.

```cpp
// η_v vs (V_g ∈ [0,1], ω rad/s, p bar) — hydraulic-shaped axes.
constexpr Lut3D<2, 2, 2, float> eta{
    {0.0f, 1.0f},       // xs: V_g
    {0.0f, 200.0f},     // ys: ω [rad/s]
    {0.0f, 300.0f},     // zs: p [bar]
    // v(i,j,k): flat, k (pressure) fastest
    {0.90f, 0.88f,  // i=0,j=0, k=0..1
     0.92f, 0.90f,  // i=0,j=1
     0.93f, 0.91f,  // i=1,j=0
     0.95f, 0.93f}  // i=1,j=1
};
float e = eta(0.5f, 100.0f, 150.0f); // V_g, ω [rad/s], p [bar]
```

| Field | Type | Meaning |
| --- | --- | --- |
| `xs` | `ColVec<NX, T>` | Strictly increasing x breakpoints. |
| `ys` | `ColVec<NY, T>` | Strictly increasing y breakpoints. |
| `zs` | `ColVec<NZ, T>` | Strictly increasing z breakpoints. |
| `v` | `damp::array<T, NX * NY * NZ>` | Dense values; see `at` for (i,j,k). |
| `oob` | `Extrapolation` | Out-of-range policy (applied per axis). |

- `at(i, j, k);`: Returns a reference to the value at grid node (`i`, `j`, `k`).

```cpp
constexpr T& at(size_t i, size_t j, size_t k);
```

- `operator()(x, y, z);`: Returns the value trilinearly interpolated at (`x`, `y`, `z`), extrapolating per `oob`.

```cpp
constexpr T operator()(T x, T y, T z) const;
```

- `index(i, j, k);`: Returns the flat index of grid node (`i`, `j`, `k`); x slowest, z fastest.

```cpp
static constexpr size_t index(size_t i, size_t j, size_t k);
```

## SplineSurface

Interpolates a smooth surface through a grid of values with a Catmull-Rom spline.

It has the shape and query interface of `Lut2D` (strictly increasing `rows` and `cols` breakpoints, a `z` grid, and `operator()(r, c)`), but interpolates with a separable non-uniform Catmull-Rom spline instead of a bilinear one. The surface is C¹ and passes through every grid point. It can stand wherever a callable `(r, c) -> T` is wanted (for example `damp::io::steer_map`) when the facets of bilinear interpolation are undesirable. Queries clamp to the grid.

The spline is local (4 points per axis) and needs no pre-solve, so it is `constexpr` and allocation-free. It can overshoot between grid points, as any Catmull-Rom spline does; clamp the output if it must stay bounded.

| Field | Type | Meaning |
| --- | --- | --- |
| `rows` | `ColVec<R, T>` | Strictly increasing row breakpoints. |
| `cols` | `ColVec<C, T>` | Strictly increasing column breakpoints. |
| `z` | `Matrix<R, C, T>` | Grid values, z(row, col). |

- `operator()(r, c);`: Returns the Catmull-Rom interpolated value at (`r`, `c`), clamped to the grid edges.

```cpp
constexpr T operator()(T r, T c) const;
```

## AdaptiveLut1D

Updates the values of a 1-D lookup table online from measurements, with the breakpoints fixed.

Each sample `(x, measured)` updates the nearest cell (`Lut1D::nearest_index`) by one of two laws. With `forgetting == false` the cell keeps a running mean, $y \leftarrow y + (m-y)/n$ with the per-cell sample count `n`. With `forgetting == true` it forgets exponentially, $y \leftarrow (1-\alpha)y + \alpha m$ with the adaptation gain `alpha` in (0, 1].

`enabled` false freezes updates; `reset` restores `ys_init` and clears the counts; a nonzero entry of `locked` skips that cell. Out-of-range samples follow `adapt_oob`.

A query uses the interpolant and extrapolation of `Lut1D` through `table()`.

| Field | Type | Meaning |
| --- | --- | --- |
| `xs` | `ColVec<N, T>` | Strictly increasing breakpoints (fixed). |
| `ys` | `ColVec<N, T>` | Adapted value at each breakpoint. |
| `ys_init` | `ColVec<N, T>` | Initial values restored by `reset`. |
| `n` | `ColVec<N, T>` | Sample counts (running-mean mode). |
| `locked` | `ColVec<N, T>` | A nonzero entry means the cell does not adapt. |
| `oob` | `Extrapolation` | Query out-of-range policy. |
| `interp` | `Interpolation` | Query interpolant. |
| `adapt_oob` | `AdaptOutOfRange` | Out-of-range sample policy. |
| `alpha` | `T` | Forgetting gain in (0, 1]; ignored if `forgetting` is false. |
| `forgetting` | `bool` | True: exponential forgetting; false: running mean. |
| `enabled` | `bool` | False freezes the adaptation. |

- `table();`: Returns the current table as a `Lut1D`.

```cpp
constexpr Lut1D<N, T> table() const;
```

- `operator()(x);`: Returns the value interpolated from the current table at `x`.

```cpp
constexpr T operator()(T x) const;
```

- `set_enabled(on);`: Enables or freezes the adaptation.

```cpp
constexpr void set_enabled(bool on);
```

- `reset();`: Restores the initial values and clears the sample counts.

```cpp
constexpr void reset();
```

- `is_locked(i);`: Returns true if cell `i` does not adapt.

```cpp
constexpr bool is_locked(size_t i) const;
```

- `set_locked(i, on);`: Locks or unlocks cell `i`.

```cpp
constexpr void set_locked(size_t i, bool on);
```

- `observe(x, measured);`: Updates the cell nearest to `x` with the `measured` value; it does nothing if adaptation is disabled, the cell is locked, or `x` is out of range and ignored.

```cpp
constexpr void observe(T x, T measured);
```

- `from_lut(lut);`: Builds an adaptive table from a static one, keeping its values for `reset`.

```cpp
static constexpr AdaptiveLut1D from_lut(const Lut1D<N, T>& lut);
```

## AdaptiveLut2D

Updates the values of a 2-D lookup table online from measurements, with the grid fixed.

Each sample updates the nearest grid node, with the adaptation laws and settings of `AdaptiveLut1D`. A query is bilinear through `table()`.

| Field | Type | Meaning |
| --- | --- | --- |
| `rows` | `ColVec<R, T>` | Strictly increasing row breakpoints (fixed). |
| `cols` | `ColVec<C, T>` | Strictly increasing column breakpoints (fixed). |
| `z` | `Matrix<R, C, T>` | Adapted grid values. |
| `z_init` | `Matrix<R, C, T>` | Initial values restored by `reset`. |
| `n` | `Matrix<R, C, T>` | Sample counts (running-mean mode). |
| `lock` | `Matrix<R, C, T>` | A nonzero entry means the node does not adapt. |
| `oob` | `Extrapolation` | Query out-of-range policy. |
| `adapt_oob` | `AdaptOutOfRange` | Out-of-range sample policy. |
| `alpha` | `T` | Forgetting gain in (0, 1]; ignored if `forgetting` is false. |
| `forgetting` | `bool` | True: exponential forgetting; false: running mean. |
| `enabled` | `bool` | False freezes the adaptation. |

- `table();`: Returns the current table as a `Lut2D`.

```cpp
constexpr Lut2D<R, C, T> table() const;
```

- `operator()(r, c);`: Returns the value interpolated from the current table at (`r`, `c`).

```cpp
constexpr T operator()(T r, T c) const;
```

- `set_enabled(on);`: Enables or freezes the adaptation.

```cpp
constexpr void set_enabled(bool on);
```

- `reset();`: Restores the initial values and clears the sample counts.

```cpp
constexpr void reset();
```

- `is_locked(i, j);`: Returns true if cell (`i`, `j`) does not adapt.

```cpp
constexpr bool is_locked(size_t i, size_t j) const;
```

- `set_locked(i, j, on);`: Locks or unlocks cell (`i`, `j`).

```cpp
constexpr void set_locked(size_t i, size_t j, bool on);
```

- `observe(r, c, measured);`: Updates the node nearest to (`r`, `c`) with the `measured` value; it does nothing if adaptation is disabled, the node is locked, or the point is out of range and ignored.

```cpp
constexpr void observe(T r, T c, T measured);
```

- `from_lut(lut);`: Builds an adaptive table from a static one, keeping its values for `reset`.

```cpp
static constexpr AdaptiveLut2D from_lut(const Lut2D<R, C, T>& lut);
```

## Extrapolation

Selects what a `Lut1D`, `Lut2D`, or `Lut3D` query beyond its breakpoints returns.

| Value | Meaning |
| --- | --- |
| `Clamp` | Hold the nearest endpoint value. |
| `Linear` | Continue the slope of the nearest end segment. |

## Interpolation

Selects how `Lut1D` interpolates between breakpoints (a 2-D table stays bilinear; `SplineSurface` gives a C¹ grid).

| Value | Meaning |
| --- | --- |
| `Linear` | Piecewise-linear between breakpoints. |
| `Cubic` | Non-uniform Catmull-Rom through the nodes (C¹, local; uses `catmull_1d`). |

## AdaptOutOfRange

Selects what `AdaptiveLut1D` and `AdaptiveLut2D` do with a sample outside the breakpoint span.

| Value | Meaning |
| --- | --- |
| `Ignore` | Drop the sample (no cell update). |
| `NearestCell` | Update the nearest endpoint cell. |

## Functions

- `lut_segment(xs, x);`: Returns the index of the interpolation segment that contains `x`.

```cpp
template<size_t N, typename T>
constexpr size_t lut_segment(const ColVec<N, T>& xs, T x);
```

For strictly increasing breakpoints `xs`, returns the largest `i` with `xs[i] <= x`, clamped to `[0, N-2]` so `i` and `i+1` always bracket a valid segment. O(log N) binary search.

- `catmull_1d(xs, y, q);`: Evaluates a non-uniform Catmull-Rom (cubic Hermite) curve through values at increasing breakpoints.

```cpp
template<size_t N, typename T, typename Yf>
constexpr T catmull_1d(const ColVec<N, T>& xs, Yf y, T q);
```

It interpolates the values `y` (indexed `y(i)`) at strictly increasing breakpoints `xs`, at the query `q` (clamped to the breakpoint range). It uses local finite-difference tangents scaled for non-uniform spacing, so the curve passes through every node (C¹) with no linear solve, unlike a natural cubic spline. Two breakpoints degrade to linear; one returns the value. Used by `Lut1D` with `Interpolation::Cubic`.

## See also

- `AffineCal`, `poly_horner`, `Thermistor`
