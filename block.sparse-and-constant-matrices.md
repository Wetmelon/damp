# Sparse and constant matrices

Holds a matrix whose zeros and ones are known at compile time, so a product with it skips them. Holds a matrix known at compile time, whose product with a vector has no term for a 0 and no multiply for a 1.

Header <damp/matrix/matrix.hpp>, Category Matrices

## Overview

Use a `PatternMatrix` for a matrix whose numbers change at run time but whose shape does not: a filter's Jacobian, such as an error-state transition that depends on the attitude, or a measurement matrix that reads a few states. A `SparsityPattern` says at compile time which entries are exactly 0, which are exactly 1, and which are values; the matrix stores the values alone. A product then has no term for a 0 and no multiply for a 1, under any floating-point flags, and neither costs RAM.

#### Example

```cpp
// F = [1 dt; 0 1], a constant-velocity model whose period dt is measured each tick
inline constexpr auto kF = SparsityPattern<2, 2>::identity().value_diagonal(0, 1, 1);

PatternMatrix<kF, float> F; // one float of storage, F(0, 1)
F.at<0, 1>() = dt;
const auto x1 = F * x;                // x₀ + dt·x₁ and x₁: one multiply
const auto P1 = quadratic_form(F, P); // F P Fᵀ, exactly symmetric
```

Pass one where a filter takes a matrix it multiplies by: `eskf.predict(F, dt)`, `eskf.update_innovation(nu, H, R)`, `kf.predict(u, Phi)`, `kf.update(y, C, R)`, or an EKF measurement whose `jacobian(x, u)` returns one. A `ConstMatrix`, whose values are known at compile time too, goes there as well. The pattern must have static storage, such as an `inline constexpr` at namespace scope, since the matrix's type names it. `F(i, j)` and `dense()` read entries for a check or a display, not in a tick.

Use a `ConstMatrix` for a matrix you know when you compile, in a tick you write yourself. A `constexpr` design's `Law` stores its own matrices this way.

## SparsityPattern

Says which entries of an R × C matrix are exactly 0, exactly 1, or values known only at run time.

Build one at compile time by chaining, from all zeros, `SparsityPattern<R, C>{}`, or from the identity. Each call returns the pattern with a part changed:

```cpp
// 4 states: two positions, two velocities. F = [I  dt·I; A₂₁ I], dt and A₂₁ known at run time
inline constexpr auto kF = SparsityPattern<4, 4>::identity().value_diagonal(0, 2, 2).values(2, 0, 2, 2);
```

| Field | Type | Meaning |
| --- | --- | --- |
| `entries` | `damp::array<PatternEntry, R * C>` | What each entry is, row by row. |

- `operator()(r, c);`: Returns what entry (r, c) is known to be.

```cpp
constexpr PatternEntry operator()(size_t r, size_t c) const;
```

- `unit_diagonal(r0, c0, n);`: Returns this pattern with exact ones on `n` entries of a diagonal from (`r0`, `c0`).

```cpp
constexpr SparsityPattern unit_diagonal(size_t r0, size_t c0, size_t n) const;
```

- `value_diagonal(r0, c0, n);`: Returns this pattern with run-time values on `n` entries of a diagonal from (`r0`, `c0`).

```cpp
constexpr SparsityPattern value_diagonal(size_t r0, size_t c0, size_t n) const;
```

- `values(r0, c0, nr, nc);`: Returns this pattern with run-time values on the whole `nr` × `nc` block at (`r0`, `c0`).

```cpp
constexpr SparsityPattern values(size_t r0, size_t c0, size_t nr, size_t nc) const;
```

- `values_off_diagonal(r0, c0, n);`: Returns this pattern with run-time values off the diagonal of the `n` × `n` block at (`r0`, `c0`), its diagonal as it was.

```cpp
constexpr SparsityPattern values_off_diagonal(size_t r0, size_t c0, size_t n) const;
```

- `value_count();`: Returns how many entries are run-time values: the numbers a `PatternMatrix` on it stores.

```cpp
constexpr size_t value_count() const;
```

- `unit_row(r);`: Returns whether row `r` is exactly the unit row eᵣ, so that row of F·P is row r of P.

```cpp
constexpr bool unit_row(size_t r) const;
```

- `rows();`: Returns the number of rows.

```cpp
static constexpr size_t rows();
```

- `cols();`: Returns the number of columns.

```cpp
static constexpr size_t cols();
```

- `identity();`: Returns the identity's pattern: ones on the main diagonal, zeros elsewhere.

```cpp
static constexpr SparsityPattern identity();
```

## PatternEntry

Says what an entry of a sparsity pattern is known to be at compile time.

| Value | Meaning |
| --- | --- |
| `zero` | Exactly 0: no term. |
| `one` | Exactly 1: no multiply. |
| `value` | Known only at run time: one number in the matrix's storage. |

## Functions

- `times_transpose(a, h);`: Returns A Hᵀ for a dense A and a `PatternMatrix` H, with H's terms alone.

```cpp
template<auto& P, typename T, typename V, size_t K, size_t NC>
constexpr Matrix<K, PatternMatrix<P, T, V>::NR, T> times_transpose(
    const Matrix<K, NC, T>& a,
    const PatternMatrix<P, T, V>& h);
```

- `quadratic_form_in_place(F, S);`: Replaces a symmetric S with F S Fᵀ in place, skipping every multiply the pattern can.

```cpp
template<auto& P, typename V, size_t N, typename T>
constexpr void quadratic_form_in_place(const PatternMatrix<P, T, V>& F, Matrix<N, N, T>& S);
```

S must be exactly symmetric, as `quadratic_form`'s X: its entries are read from either triangle. The result is exactly symmetric, and no copy of S is made.

#### Algorithm

$W = F S$ is computed first, only where it is read, and only then is S written. A unit row of F has no row of W: it is that row of S. Only the lower triangle is computed. An entry of the result in a unit row l and another row i is $W_{il}$, which other rows usually read anyway, and an entry in two unit rows is the one already there. That sharing is most of what a symbolic common-subexpression pass finds.

- `quadratic_form(F, S);`: Returns F S Fᵀ for a symmetric S, exactly symmetric, as `quadratic_form_in_place` makes it on a copy.

```cpp
template<auto& P, typename V, size_t N, typename T>
constexpr Matrix<N, N, T> quadratic_form(const PatternMatrix<P, T, V>& F, const Matrix<N, N, T>& S);
```

## Other names

| Name | What it is |
| --- | --- |
| `PatternMatrix` | Holds a matrix on a sparsity pattern, storing its values alone, so a product has no term for a 0 and no multiply for a 1. |
| `ConstMatrix` | Holds a matrix known at compile time as constants of its type, so a product has no term for a 0 and no multiply for a 1. |

## Algorithm

The product with a vector is expanded at compile time over each row's nonzero entries: a 1 is its column's entry, a value is a load (or a literal) times it, and a 0 is no code. A row with no nonzero entry is exactly 0, even where the vector holds an ∞ or a NaN in the columns it does not read. `quadratic_form(F, S)` forms $W = F S$ only where $F S F^\top$ reads it, then the lower triangle of $W F^\top$, mirrored; a unit row of F copies a row of S.
