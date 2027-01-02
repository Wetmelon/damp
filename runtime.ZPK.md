# ZPK

Holds a SISO model as its zeros, poles, and gain, k·∏(s − zᵢ)/∏(s − pⱼ).

Header <damp/systems/zpk.hpp>, Category LTI models

## Description

Represents the factored transfer function

$$
H(s) = k \frac{\prod_{i} (s - z_i)}{\prod_{j} (s - p_j)}
$$

with zeros $z_i$, poles $p_j$, and scalar gain $k$. The same form holds in $z$ for a discrete model: there is no `Ts`, so you keep track of the domain. A real model has its zeros and its poles each closed under conjugation; the conversions to TF and SS assume it.

The braces give the sizes and the scalar: a real root is written as it is, a complex one as a `damp::complex`, and a model without zeros leaves `.zeros` out. One list may hold both, in float or in double. The zeros and the poles share one scalar: a float root and a double one do not deduce, as a `Matrix` literal's entries do not. Roots already in arrays deduce too, `ZPK{.poles = other.poles}`.

```cpp
constexpr ZPK lead{.zeros = {-2.0}, .poles = {-10.0}, .gain = 5.0};                       // ZPK<1, 1>
constexpr ZPK pair{.poles = {damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}}};      // ZPK<0, 2>
constexpr ZPK lag3{.poles = {damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}, -3.0}}; // ZPK<0, 3>
```

## Object functions

- `as<U>();`: The same model in the scalar `U`.

```cpp
template<typename U>
constexpr ZPK<Nz, Np, U> as() const;
```

- `to_transfer_function();`: Multiplies the factors out into a `TransferFunction`.

```cpp
constexpr TransferFunction<Nz + 1, Np + 1, T> to_transfer_function() const;
```

Expands $k \prod(s - z_i) / \prod(s - p_j)$ into real polynomials, highest power first. Intermediate products use complex coefficients so conjugate pairs cancel imaginary parts; the returned TF stores the real parts. The zeros and the poles must each be closed under conjugation: a complex root without its conjugate has no real polynomial, and the imaginary parts it leaves are dropped.

Returns: The transfer function, of Nz + 1 numerator and Np + 1 denominator coefficients.

Note

Compare with MATLAB®'s zpk2tf, or tf(`zpk_sys`).

- `to_state_space();`: Realizes the model as a `StateSpace`, the companion form of its transfer function.

```cpp
constexpr StateSpace<Np, 1, 1, T> to_state_space() const;
```

The expanded denominator is monic, so the companion realization always exists.

Returns: A continuous `StateSpace` (Ts = 0) of Np states.

Note

Compare with MATLAB®'s ss(`zpk_sys`).

- `eval(s, tol);`: Evaluates H(s) = k·∏(s − zᵢ)/∏(s − pⱼ) at one complex point.

```cpp
constexpr damp::optional<damp::complex<T>> eval(damp::complex<T> s, T tol = T{0}) const;
```

| Argument | Meaning |
| --- | --- |
| `s` | Complex frequency (s or z). |
| `tol` | Pole-coincidence distance \|s − pⱼ\| (default 0: only an exact hit; an absolute default would refuse slow-but-nonzero poles). |

Returns: H(s), or an empty optional where a pole lies within `tol` of `s`.

- `dcgain(tol);`: Returns the DC gain of a continuous model, H(0).

```cpp
constexpr damp::optional<T> dcgain(T tol = T{0}) const;
```

Returns: The DC gain, or an empty optional where a pole is at the origin.

Note

Compare with MATLAB®'s dcgain for continuous zpk models.

- `dcgain_discrete(tol);`: Returns the DC gain of a discrete model, H(1).

```cpp
constexpr damp::optional<T> dcgain_discrete(T tol = T{0}) const;
```

Returns: The DC gain, or an empty optional where a pole is at z = 1.

Note

Compare with MATLAB®'s dcgain for discrete zpk models.

## Related functions

The functions of its header are on Conversions and connections.

## Fields

| Field | Type | Meaning |
| --- | --- | --- |
| `zeros` | `damp::array<damp::complex<T>, Nz>` | Zeros of the transfer function, closed under conjugation. |
| `poles` | `damp::array<damp::complex<T>, Np>` | Poles of the transfer function, closed under conjugation. |
| `gain` | `T` | Gain k of the monic factored form. |

## Template arguments

| Argument | Meaning |
| --- | --- |
| `Nz` | Number of zeros. |
| `Np` | Number of poles. |
| `T` | Floating-point scalar type. |

## Compare with MATLAB®

Compare with MATLAB®'s zpk(z, p, k).
