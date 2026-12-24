# RowVec

Holds a row of N entries on the stack: a 1×N Matrix indexed by one subscript.

Header <damp/matrix/matrix.hpp>, Category Matrices and matrix operations

## Description

A literal gives every entry and deduces the size and the scalar: `RowVec{1.0, 2.0}` is a `RowVec<2, double>`, and integers give double. The gain of a plant with one input, $u = -K x$, is one. It is a 1×N `Matrix` and has every member of one, and a 1×N matrix of the same scalar converts to it implicitly, so `RowVec r = x.transpose();` reads as written.

#### Example

```cpp
RowVec k{2.0, 0.5, 0.1};
k[2] = 0.2;                         // or k(2)
const ColVec x{1.0, 0.0, -1.0};
const double u = -(k * x)(0, 0);    // a 1×1 product
k.segment<2>(0) = RowVec{1.0, 1.5}; // writes k(0) and k(1) in place
const RowVec r = x.transpose();     // a column's transpose, as a row
```

## Other names

| Name | What it is |
| --- | --- |
| `RowVec2` | `RowVec<2, T>` |
| `RowVec3` | `RowVec<3, T>` |
| `RowVec4` | `RowVec<4, T>` |

## Construction

- `RowVec();`: Makes a vector of zeros.

```cpp
constexpr RowVec();
```

- `RowVec(array<T, N> arr);`: Makes a vector from a `damp::array` of its N entries, the size and the scalar deduced.

```cpp
constexpr RowVec(const damp::array<T, N>& arr);
```

- `RowVec(T[M] arr);`: Makes a vector from a C array of exactly N entries, implicitly.

```cpp
template<size_t M>
    requires(M == N && M > 0)
constexpr RowVec(const T (&arr)[M]);
```

It takes `T[N]` and not a pointer, so a buffer of another length does not compile.

## Object functions

It has every member of `Matrix` too.

| Member | What it is |
| --- | --- |
| `RowVec{a, b, …}` | The vector of its entries, the size and the scalar deduced. |
| `x(i), x[i]` | Entry i, counted from 0; writable on a vector that is not const. |
| `x.size()` | The number of entries, N. |
| `x.segment<L>(i), x.head<L>(), x.tail<L>()` | Views of L entries: from entry i, the first L, and the last L. |
| `dot(x, y), x.norm()` | The inner product, x conjugated; the Euclidean length. |
| `x * A` | A row times a matrix, a row. |
| `x.cross(y)` | The cross product, for N = 3. |
| `x.normalized()` | X over its length, or x itself where the length is 0. |
| `x.as<U>()` | A copy in the scalar U. |

### Declarations

- `operator[](idx);`: Returns entry `idx`, to read or write: `k[0] = 1.0;`.

```cpp
constexpr T& operator[](size_t idx);
```

| Argument | Meaning |
| --- | --- |
| `idx` | The entry, from 0. |

Returns: A reference to the entry.

- `operator()(idx);`: Returns entry `idx`, writable, as operator[] does.

```cpp
constexpr T& operator()(size_t idx);
```

- `cross(other);`: Returns the cross product of this 3-vector and `other`.

```cpp
constexpr RowVec<3, T> cross(const RowVec<3, T>& other) const;
```

| Argument | Meaning |
| --- | --- |
| `other` | The other 3-vector. |

Returns: This × other.

- `normalized();`: Returns the vector scaled to length 1, or the vector itself where its length is 0.

```cpp
constexpr RowVec normalized() const;
```

It costs one square root and one reciprocal where the sum of squares is in range, and no square overflows or underflows elsewhere. `norm()` is the length.

Returns: The unit vector along this one.

- `size();`: Returns the number of entries, N.

```cpp
constexpr size_t size() const;
```

- `segment<Len>(start);`: Returns a view of the Len entries from `start`, which reads and writes them in place.

```cpp
template<size_t Len>
constexpr Block<1, Len, N, T> segment(size_t start);
```

The same view as `block<1, Len>(0, start)`. `start + Len` must be at most N. On a temporary it returns a copy, since a view would dangle.

| Argument | Meaning |
| --- | --- |
| `start` | The first entry, from 0. |

Returns: A 1 × Len `Block` of this vector.

- `head<Len>();`: Returns a view of the first Len entries, as `segment<Len>(0)` does.

```cpp
template<size_t Len>
constexpr Block<1, Len, N, T> head();
```

- `tail<Len>();`: Returns a view of the last Len entries, as `segment<Len>(N - Len)` does.

```cpp
template<size_t Len>
constexpr Block<1, Len, N, T> tail();
```

- `as<U>();`: Converts to the scalar U, a `RowVec<N, U>`: the one way to change precision.

```cpp
template<typename U>
constexpr RowVec<N, U> as() const;
```

- `operator+=(other);`: Adds a vector, a matrix, or a view of the same shape, in place.

```cpp
template<class M>
    requires ConvertsExactly<typename M::value_type, T>
constexpr RowVec& operator+=(const M& other);
```

- `operator-=(other);`: Subtracts a vector, a matrix, or a view of the same shape, in place.

```cpp
template<class M>
    requires ConvertsExactly<typename M::value_type, T>
constexpr RowVec& operator-=(const M& other);
```

- `operator+=(scalar);`: Adds `scalar` to every entry, in place.

```cpp
constexpr RowVec& operator+=(T scalar);
```

- `operator-=(scalar);`: Subtracts `scalar` from every entry, in place.

```cpp
constexpr RowVec& operator-=(T scalar);
```

- `operator*=(scalar);`: Multiplies every entry by `scalar`, in place.

```cpp
constexpr RowVec& operator*=(T scalar);
```

- `operator/=(scalar);`: Divides every entry by `scalar`, in place.

```cpp
constexpr RowVec& operator/=(T scalar);
```

## Related functions

- `dot(vec1, vec2);`: Returns the inner product of two row vectors, the first conjugated.

```cpp
constexpr T dot(const RowVec<N, T>& vec1, const RowVec<N, T>& vec2);
```

$$
\langle u, v\rangle = \textstyle\sum_i \overline{u_i}\, v_i
$$

On a real vector the conjugate is nothing, and it is the sum of $u_i v_i$.

| Argument | Meaning |
| --- | --- |
| `vec1` | First vector, conjugated. |
| `vec2` | Second vector. |

Returns: The inner product.

- `operator*(vec, mat);`: Multiplies a row vector by a matrix, giving a row vector.

```cpp
template<size_t N, size_t Cols, typename T, typename U>
    requires SamePrecision<T, U>
constexpr auto operator*(const RowVec<N, T>& vec, const Matrix<N, Cols, U>& mat);
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `N` | Number of entries. |
| `T` | Scalar, double by default. |
