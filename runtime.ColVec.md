# ColVec

Holds a column of N entries on the stack: an N×1 Matrix indexed by one subscript.

Header <damp/matrix/matrix.hpp>, Category Matrices and matrix operations

## Description

A literal gives every entry and deduces the size and the scalar: `ColVec{1.0, 2.0}` is a `ColVec<2, double>`, and integers give double. A state, an input, and a reading are each one. It is an N×1 `Matrix` and has every member of one, and an N×1 matrix of the same scalar converts to it implicitly, so `ColVec x_next = A * x + B * u;` reads as written.

#### Example

```cpp
ColVec x{1.0, 2.0, 3.0};
x[0] = 0.5;                          // or x(0)
x.segment<2>(1) = ColVec{4.0, 5.0};  // writes x(1) and x(2) in place
const auto   p = x.head<2>();        // a view of x(0) and x(1)
const double n = x.norm();           // the Euclidean length
const auto   u = x.normalized();
const auto   c = x.cross(ColVec{0.0, 0.0, 1.0});
```

## Other names

| Name | What it is |
| --- | --- |
| `Vec2` | `ColVec<2, T>` |
| `Vec3` | `ColVec<3, T>` |
| `Vec4` | `ColVec<4, T>` |

## Construction

- `ColVec();`: Makes a vector of zeros.

```cpp
constexpr ColVec();
```

- `ColVec(array<T, N> arr);`: Makes a vector from a `damp::array` of its N entries, the size and the scalar deduced.

```cpp
constexpr ColVec(const damp::array<T, N>& arr);
```

- `ColVec(T[M] arr);`: Makes a vector from a C array of exactly N entries, implicitly.

```cpp
template<size_t M>
    requires(M == N && M > 0)
constexpr ColVec(const T (&arr)[M]);
```

It takes `T[N]` and not a pointer, so a buffer of another length does not compile. Implicit, so a `float abc[3]` passes where a `ColVec<3, float>` is expected.

## Object functions

It has every member of `Matrix` too.

| Member | What it is |
| --- | --- |
| `ColVec{a, b, …}` | The vector of its entries, the size and the scalar deduced. |
| `x(i), x[i]` | Entry i, counted from 0; writable on a vector that is not const. |
| `x.size()` | The number of entries, N. |
| `x.segment<L>(i), x.head<L>(), x.tail<L>()` | Views of L entries: from entry i, the first L, and the last L. |
| `dot(x, y), x.norm()` | The inner product, x conjugated; the Euclidean length. |
| `x.cross(y)` | The cross product, for N = 3. |
| `x.normalized()` | X over its length, or x itself where the length is 0. |
| `x.as<U>()` | A copy in the scalar U. |

### Declarations

- `operator[](idx);`: Returns entry `idx`, to read or write: `x[0] = 1.0;`.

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
constexpr ColVec<3, T> cross(const ColVec<3, T>& other) const;
```

| Argument | Meaning |
| --- | --- |
| `other` | The other 3-vector. |

Returns: This × other.

- `normalized();`: Returns the vector scaled to length 1, or the vector itself where its length is 0.

```cpp
constexpr ColVec normalized() const;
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
constexpr Block<Len, 1, 1, T> segment(size_t start);
```

The same view as `block<Len, 1>(start, 0)`. `start + Len` must be at most N. On a temporary it returns a copy, since a view would dangle.

| Argument | Meaning |
| --- | --- |
| `start` | The first entry, from 0. |

Returns: A Len × 1 `Block` of this vector.

- `as<U>();`: Converts to the scalar U, a `ColVec<N, U>`: the one way to change precision.

```cpp
template<typename U>
constexpr ColVec<N, U> as() const;
```

- `operator+=(other);`: Adds a vector, a matrix, or a view of the same shape, in place.

```cpp
template<class M>
    requires ConvertsExactly<typename M::value_type, T>
constexpr ColVec& operator+=(const M& other);
```

- `operator-=(other);`: Subtracts a vector, a matrix, or a view of the same shape, in place.

```cpp
template<class M>
    requires ConvertsExactly<typename M::value_type, T>
constexpr ColVec& operator-=(const M& other);
```

- `operator+=(scalar);`: Adds `scalar` to every entry, in place.

```cpp
constexpr ColVec& operator+=(T scalar);
```

- `operator-=(scalar);`: Subtracts `scalar` from every entry, in place.

```cpp
constexpr ColVec& operator-=(T scalar);
```

- `operator*=(scalar);`: Multiplies every entry by `scalar`, in place.

```cpp
constexpr ColVec& operator*=(T scalar);
```

- `operator/=(scalar);`: Divides every entry by `scalar`, in place.

```cpp
constexpr ColVec& operator/=(T scalar);
```

## Related functions

- `dot(vec1, vec2);`: Returns the inner product of two column vectors, the first conjugated.

```cpp
constexpr T dot(const ColVec<N, T>& vec1, const ColVec<N, T>& vec2);
```

$$
\langle u, v\rangle = \textstyle\sum_i \overline{u_i}\, v_i
$$

It is conjugate-linear in the first argument; on a real vector the conjugate is nothing, and it is the sum of $u_i v_i$.

| Argument | Meaning |
| --- | --- |
| `vec1` | First vector, conjugated. |
| `vec2` | Second vector. |

Returns: The inner product.

- `operator*(mat, vec);`: Multiplies a column vector by a matrix of the same precision, giving a column vector.

```cpp
template<size_t Rows, size_t Cols, typename T, typename U>
    requires SamePrecision<T, U>
constexpr auto operator*(const Matrix<Rows, Cols, T>& mat, const ColVec<Cols, U>& vec);
```

## Template arguments

| Argument | Meaning |
| --- | --- |
| `N` | Number of entries. |
| `T` | Scalar, double by default. |
