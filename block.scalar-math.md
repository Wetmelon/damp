# Scalar math

Computes the scalar math functions, `damp::sin` to `damp::sqrt`, at compile time in a design and at run time through your math backend. Gives Damp's own `float` and `double` sine, cosine, inverse trig, and square root kernels, which the `DAMP_MATH_BACKEND_DAMP` backend runs in place of libm's. Holds a complex number, `complex<T>`, with `constexpr` arithmetic for designs and ticks alike.

Header <damp/math/math.hpp>, Header <damp/math/complex.hpp>, Category Scalar math and rotations

## Overview

Call `damp::sin`, `damp::sqrt`, and the rest of this header in place of `std::`'s. Each one runs at compile time, in a `constexpr` design, and at run time, in a tick, through the math backend your profile picks: `std::` (`<cmath>`) by default, Damp's own `float` and `double` kernels, a series with no libm, or a target's own (Configuration: Math backends). Each is a template on its argument, `float` or `double`, and returns that type.

#### Example

```cpp
constexpr double kTs = 0.001;
constexpr double kPole = damp::exp(-2.0 * numbers::pi_v<double> * 20.0 * kTs); // a 20 Hz pole at Ts, at compile time

float heading_error(float heading, float target) {
    return damp::wrap_pi(target - heading); // in a tick, through the backend: the short way round, in [−π, π)
}
```

Angles are in radians in every call but `sincos_turns`, which takes turns. `wrap_pi` and `wrap_two_pi` fold an angle into one turn, and `rad2deg`, `deg2rad`, `mag2db`, and `db2mag` convert units.

The domain guards are in this header, ahead of either path, so a design and its tick agree at the edges, where `<cmath>` would return a NaN or an infinity, which `-ffast-math` does not handle: `sqrt`, `log`, and `log10` of a value outside their domain return 0, `asin` and `acos` clamp their argument to [−1, 1], `fmod` by 0 returns 0, and `exp` and `pow` saturate at the largest finite value. Test a value with `damp::isfinite`, `finite_positive`, or `finite_non_negative`, which read the bit pattern and hold under `-ffast-math`, where `std::isfinite` may be folded to true.

At compile time each function is within a few ulp (`float` within 4, `double` about 1) on every backend, so a design gives the same gains on the host and on the target. At run time the accuracy and the cost are the backend's: the C library's on the default `std::` backend.

The default `std::` backend does not run them. Set `DAMP_MATH_BACKEND_DAMP` in your `damp_profile.hpp` on a Cortex-M with an FPU, where libm's `sinf` is large and slow: `damp::sin`, `cos`, `sincos`, `asin`, `acos`, `atan`, `atan2`, `sqrt`, and `nearbyint` then run these at run time, and the rest of math.hpp stays on `<cmath>`. In `float`, sin is within 1.4e-7 and cos within 2.5e-7 for |x| ≤ 2.5e4 rad, and asin, acos, atan, and atan2 within 5e-7; in `double`, each is within a few ulp. On a Cortex-M7 at -O2, sin links in 320 bytes, where newlib's `sinf` takes 2.1 kB (4.2 kB on a single-precision Cortex-M4F); newlib's is correct to 0.6 ulp, and these trade that for size and time.

Damp's designs and analyses give poles, zeros, and frequency responses as `complex<T>`, and `SequenceComponents` holds a three-phase set's phasors in it at run time. It is Damp's own type: `std::complex` has no `constexpr` `abs`, `arg`, or `sqrt`, and a target without the C++ standard library has no `<complex>`. Where `<complex>` is there, a `std::complex` converts to it.

#### Example

```cpp
constexpr complex<double> p{-1.0, 2.0};                   // a pole, −1 + 2j
constexpr double          wn = damp::abs(p);              // its natural frequency, √5 rad/s
constexpr double          zeta = -p.real() / wn;          // its damping ratio
constexpr auto            r = damp::sqrt(complex{-4.0, 0.0}); // 0 + 2j, the principal root
```

Read the parts with `real()` and `imag()`. `abs`, `sqrt`, and division do not overflow where the squares of the parts would.

## SinCos

Holds the sine and cosine of one angle, each by its name, `.sin` and `.cos`.

`sincos` and `sincos_turns` return one, and the Park transforms take one, so a tick that rotates at one angle twice takes its sine and cosine once. The transforms take only a named `SinCos`: bare braces, `park_transform(ab, {c, s})`, do not compile, so the two are never read in the wrong order. Build one by hand as `SinCos{.sin = s, .cos = c}`.

```cpp
const auto sc   = sincos_turns(theta.electrical(kPolePairs)); // one sine and cosine per tick
const auto i_dq = park_transform(clarke_transform(i_abc), sc);
const auto v_ab = inverse_park_transform(v_dq, sc);
```

`const auto [s, c] = sincos(x);` reads both. `mat::sincos(A)` returns the sine and cosine of a square matrix in one too, a `SinCos<Matrix<N, N, T>>`.

| Field | Type | Meaning |
| --- | --- | --- |
| `sin` | `T` | The sine of the angle. |
| `cos` | `T` | The cosine of the angle; with `sin`, the angle 0 by default (1, or the identity). |

## complex

Holds a complex number, its real and imaginary parts in `T`, with `constexpr` arithmetic.

The same type serves a `constexpr` design, where Damp's eigenvalue solvers and pole placement use it, and a tick, where `SequenceComponents` holds phasors in it.

- `complex(r, i);`: Makes the number with real part `r` and imaginary part `i`, both 0 by default.

```cpp
constexpr complex(T r = T{}, T i = T{});
```

| Argument | Meaning |
| --- | --- |
| `r` | Real part (default: 0). |
| `i` | Imaginary part (default: 0). |

- `complex(complex<U> other);`: Converts a complex number of another scalar type.

```cpp
template<typename U>
constexpr complex(const complex<U>& other);
```

| Argument | Meaning |
| --- | --- |
| `other` | Complex number to convert from. |

- `complex(complex<U> other);`: Converts a `std::complex`, where `<complex>` is there.

```cpp
template<typename U>
constexpr complex(const std::complex<U>& other);
```

| Argument | Meaning |
| --- | --- |
| `other` | `std::complex` number to convert from. |

- `operator+(other);`: Adds two complex numbers.

```cpp
constexpr complex operator+(const complex& other) const;
```

| Argument | Meaning |
| --- | --- |
| `other` | Complex number to add. |

Returns: Sum of this and other.

- `operator-(other);`: Subtracts a complex number.

```cpp
constexpr complex operator-(const complex& other) const;
```

| Argument | Meaning |
| --- | --- |
| `other` | Complex number to subtract. |

Returns: Difference of this and other.

- `operator-();`: Negates both parts.

```cpp
constexpr complex operator-() const;
```

Returns: Negated complex number.

- `operator*(other);`: Multiplies two complex numbers.

```cpp
constexpr complex operator*(const complex& other) const;
```

| Argument | Meaning |
| --- | --- |
| `other` | Complex number to multiply. |

Returns: Product of this and other.

- `operator/(other);`: Divides by a complex number, without overflow in the square of its magnitude.

```cpp
constexpr complex operator/(const complex& other) const;
```

It divides through by the larger part of `other`, so |other|² is never formed.

| Argument | Meaning |
| --- | --- |
| `other` | Complex number to divide by. |

Returns: Quotient of this and other.

#### References

- "Algorithm 116: Complex Division" (Smith, 1962)

- `operator+=(other);`: Adds `other` to this number in place.

```cpp
constexpr complex& operator+=(const complex& other);
```

| Argument | Meaning |
| --- | --- |
| `other` | Complex number to add. |

Returns: Reference to this.

- `operator-=(other);`: Subtracts `other` from this number in place.

```cpp
constexpr complex& operator-=(const complex& other);
```

| Argument | Meaning |
| --- | --- |
| `other` | Complex number to subtract. |

Returns: Reference to this.

- `operator*=(other);`: Multiplies this number by `other` in place.

```cpp
constexpr complex& operator*=(const complex& other);
```

| Argument | Meaning |
| --- | --- |
| `other` | Complex number to multiply. |

Returns: Reference to this.

- `operator/=(other);`: Divides this number by `other` in place.

```cpp
constexpr complex& operator/=(const complex& other);
```

| Argument | Meaning |
| --- | --- |
| `other` | Complex number to divide by. |

Returns: Reference to this.

- `operator+(scalar);`: Adds a real number to the real part.

```cpp
constexpr complex operator+(T scalar) const;
```

| Argument | Meaning |
| --- | --- |
| `scalar` | Real scalar to add. |

Returns: Sum of this and scalar.

- `operator-(scalar);`: Subtracts a real number from the real part.

```cpp
constexpr complex operator-(T scalar) const;
```

| Argument | Meaning |
| --- | --- |
| `scalar` | Real scalar to subtract. |

Returns: Difference of this and scalar.

- `operator*(scalar);`: Scales both parts by a real number.

```cpp
constexpr complex operator*(T scalar) const;
```

| Argument | Meaning |
| --- | --- |
| `scalar` | Real scalar to multiply. |

Returns: Product of this and scalar.

- `operator/(scalar);`: Divides both parts by a real number: one division, its reciprocal scaling both parts.

```cpp
constexpr complex operator/(T scalar) const;
```

| Argument | Meaning |
| --- | --- |
| `scalar` | Real scalar to divide by. |

Returns: Quotient of this and scalar.

- `real();`: Returns the real part.

```cpp
constexpr T real() const;
```

Returns: Real component.

- `imag();`: Returns the imaginary part.

```cpp
constexpr T imag() const;
```

Returns: Imaginary component.

- `norm();`: Returns the squared magnitude |z|², as `std::norm` does.

```cpp
constexpr T norm() const;
```

Returns: |z|² = real² + imag².

- `conj();`: Returns the complex conjugate.

```cpp
constexpr complex conj() const;
```

Returns: Complex conjugate, real − j·imag.

- `abs();`: Returns the magnitude |z|, without overflow in the squares of the parts.

```cpp
constexpr T abs() const;
```

Returns: |z| = √(real² + imag²).

- `operator==(other);`: Compares both parts exactly.

```cpp
constexpr bool operator==(const complex& other) const;
```

| Argument | Meaning |
| --- | --- |
| `other` | Complex number to compare. |

Returns: True if real and imaginary parts are equal.

- `operator!=(other);`: Compares both parts exactly: true where either differs.

```cpp
constexpr bool operator!=(const complex& other) const;
```

| Argument | Meaning |
| --- | --- |
| `other` | Complex number to compare. |

Returns: True if real or imaginary parts differ.

## Functions

- `sqrt(x);`: Returns the square root √x, and 0 for x < 0.

```cpp
template<typename T>
constexpr T sqrt(T x);
```

A negative x returns 0 on both paths, since a NaN cannot be tested under `-ffinite-math-only` or formed in constant evaluation. For x ≥ 0: Newton–Raphson at compile time, the backend's `sqrt` at run time.

- `abs(x);`: Returns the absolute value |x|.

```cpp
template<typename T>
constexpr T abs(T x);
```

- `hypot(x, y);`: Returns √(x² + y²), the length of the vector (x, y), without overflow in the squares.

```cpp
template<typename T>
constexpr T hypot(T x, T y);
```

Scales by the larger magnitude before squaring, so it stays finite where x² or y² would overflow, and is exact on the axes. The same body runs at compile time and at run time, on `damp::sqrt` and `damp::abs`. The scaling costs a division: where the squares are known to stay in range, `sqrt((x * x) + (y * y))` is cheaper.

A NaN in x or y gives a NaN. Under `-ffast-math` a compiler may still drop one beside a larger number, so test a reading with `damp::isfinite` first.

Note

Compare with MATLAB®'s hypot(x, y).

- `cbrt(x);`: Returns the cube root ∛x, negative for a negative x.

```cpp
template<typename T>
constexpr T cbrt(T x);
```

- `atan2(y, x);`: Returns the angle of the point (x, y) from the x axis, atan2(y, x), in [−π, π] rad.

```cpp
template<typename T>
constexpr T atan2(T y, T x);
```

Note

Compare with MATLAB®'s atan2(y, x).

- `atan(x);`: Returns the arctangent of x, in (−π/2, π/2) rad.

```cpp
template<typename T>
constexpr T atan(T x);
```

- `asin(x);`: Returns the arcsine of x, in [−π/2, π/2] rad, with x clamped to [−1, 1].

```cpp
template<typename T>
constexpr T asin(T x);
```

The clamp is the same at compile time and at run time, where `std::asin` would return NaN for |x| > 1.

- `acos(x);`: Returns the arccosine of x, in [0, π] rad, with x clamped to [−1, 1].

```cpp
template<typename T>
constexpr T acos(T x);
```

The clamp is the same at compile time and at run time, where `std::acos` would return NaN for |x| > 1.

- `cos(x);`: Returns the cosine of an angle x in radians.

```cpp
template<typename T>
constexpr T cos(T x);
```

| Argument | Meaning |
| --- | --- |
| `x` | Angle in radians. |

- `sin(x);`: Returns the sine of an angle x in radians.

```cpp
template<typename T>
constexpr T sin(T x);
```

| Argument | Meaning |
| --- | --- |
| `x` | Angle in radians. |

- `operator==(const SinCos&, const SinCos&);`: Compares both exactly.

```cpp
constexpr bool operator==(const SinCos&, const SinCos&);
```

- `sincos(x);`: Returns the sine and cosine of an angle x in radians, `.sin` and `.cos`, from one call.

```cpp
template<typename T>
constexpr SinCos<T> sincos(T x);
```

Prefer it to `sin` and `cos` where both are needed, as `park_transform` does: a backend that reduces the angle once for both, as Damp's own does, costs about half of two calls. The default `std::` backend calls `std::sin` and `std::cos`.

| Argument | Meaning |
| --- | --- |
| `x` | Angle in radians. |

- `sincos_turns(t);`: Returns the sine and cosine of an angle t in turns, sin(2πt) and cos(2πt), `.sin` and `.cos`.

```cpp
template<typename T>
constexpr SinCos<T> sincos_turns(T t);
```

An angle in turns wraps at 1, which is exact, and its reduction to a quadrant is exact too, so the result is as accurate at 10⁶ turns as the angle itself, and exactly 0 and ±1 at every quarter turn. No 2π is multiplied in before the polynomials, so none rounds. Measured absolute error, at any angle: float 7.2e-8 (5.3e-8 with fused multiply-adds), double 1.6e-16.

The std::, Damp, and freestanding backends run this kernel, at compile time and at run time alike. A platform whose hardware takes an angle in turns overrides `MathBackend<T>::sincos_turns`, as c29_backend.hpp does, and the accuracy is then the hardware's.

| Argument | Meaning |
| --- | --- |
| `t` | Angle in turns, any finite value (±Inf and NaN give a result that is not finite). |

Note

Compare with MATLAB®'s sinpi(2·t) and cospi(2·t), and IEEE 754-2019's sinPi and cosPi.

#### See also

- `damp::TurnPhase` for an angle in turns that is integrated without drift

- `tan(x);`: Returns the tangent of an angle x in radians.

```cpp
template<typename T>
constexpr T tan(T x);
```

| Argument | Meaning |
| --- | --- |
| `x` | Angle in radians. |

Note

Compare with MATLAB®'s tan(x).

- `exp(x);`: Returns eˣ, saturated at the largest finite value where it would overflow.

```cpp
template<typename T>
constexpr T exp(T x);
```

Neither path returns an infinity, which `-ffinite-math-only` does not handle: an overflow gives `numeric_limits<T>::max()`, and an underflow 0. At compile time, a reduction by ln 2 and a Taylor series; at run time, the backend's `exp`.

- `log(x);`: Returns the natural logarithm ln x, and 0 for x ≤ 0.

```cpp
template<typename T>
constexpr T log(T x);
```

An x ≤ 0 returns 0 on both paths, since NaN and −∞ cannot be tested under `-ffinite-math-only` or formed in constant evaluation. For x > 0: an atanh series at compile time, the backend's `log` at run time.

- `pow(base, exponent);`: Returns `base` to a real power `exponent`, and 0 where that is not a real number.

```cpp
template<typename T>
    requires damp::is_floating_point_v<T>
constexpr T pow(T base, T exponent);
```

The same on both paths: an exponent of 0 gives 1; a base of 0, or a negative base with an exponent that is not whole, gives 0. A negative base with a whole exponent keeps its sign, as `std::pow` does. Otherwise exp(exponent · ln|base|) at compile time and the backend's `pow` at run time, an overflow saturated at ±`numeric_limits<T>::max()`.

The exponent takes the type of `base` (it does not take part in deduction), so a float base with a double exponent stays on this overload. Pass an integer type for an exact integer power (the binary-exponentiation overload).

- `pow(base, up);`: Returns `base` to a whole power `up`, by binary exponentiation.

```cpp
template<typename T, damp::integral I>
    requires damp::is_floating_point_v<T>
constexpr T pow(T base, I up);
```

The same body runs at compile time and at run time, on no backend. A base of 0 returns 0 for any exponent, a negative one included, since no infinity is returned. A result past the finite range saturates at ±`numeric_limits<T>::max()`, and a negative power whose magnitude would pass it returns 0; no intermediate product overflows, so this holds in constant evaluation too.

| Argument | Meaning |
| --- | --- |
| `base` | Base value. |
| `up` | Integer exponent. |

- `floor(x);`: Returns the largest integer ≤ x.

```cpp
template<typename T>
constexpr T floor(T x);
```

- `ceil(x);`: Returns the smallest integer ≥ x.

```cpp
template<typename T>
constexpr T ceil(T x);
```

- `nearbyint(x);`: Rounds x to the nearest integer, ties to even.

```cpp
template<typename T>
constexpr T nearbyint(T x);
```

Every backend and the compile-time path round the same way, as `std::nearbyint` does in the default rounding mode, `FE_TONEAREST`.

- `fmod(x, y);`: Returns the remainder of x / y with the sign of x, x − y·trunc(x/y), as `std::fmod` does.

```cpp
template<typename T>
constexpr T fmod(T x, T y);
```

A y of 0 returns 0 on both paths, where `std::fmod` returns NaN.

- `log10(x);`: Returns the base-10 logarithm log₁₀ x, and 0 for x ≤ 0.

```cpp
template<typename T>
constexpr T log10(T x);
```

An x ≤ 0 returns 0 on both paths. For x > 0: ln(x)/ln(10) at compile time, the backend's `log10` at run time.

- `sgn(val);`: Returns the sign of `val` as an int: −1, 0, or 1.

```cpp
template<typename T>
constexpr int sgn(T val);
```

It compares, and calls no backend.

- `smooth_sign(x, width);`: Returns a smoothed sign of x: an odd quintic through ±`width`, exactly ±1 outside it.

```cpp
template<typename T>
constexpr T smooth_sign(T x, T width);
```

$s(u) = \tfrac{u}{8}(15 - 10u^2 + 3u^4)$ on $u = x/w \in [-1, 1] $: value ±1 and zero first and second derivatives at the band edges (C²), slope 15/(8w) through zero. Unlike tanh or x/(|x|+ε) it reaches ±1 exactly, so outside the band it is the true sign, and it costs a few multiplies, a test of `width`, and one division. A `width` ≤ 0, not finite, or subnormal (too small to invert) gives the plain sign.

- `copysign(mag, sgn_src);`: Returns the magnitude of `mag` with the sign of `sgn_src`.

```cpp
template<typename T>
constexpr T copysign(T mag, T sgn_src);
```

- `isfinite(x);`: Tests whether x is finite: false for NaN and ±∞, under `-ffast-math` too.

```cpp
template<typename T>
constexpr bool isfinite(T x);
```

It reads the IEEE 754 exponent bits, at compile time and at run time, where `std::isfinite` and a comparison may be folded away under `-ffast-math` or `-ffinite-math-only`. A guard that refuses a value tests it with this, `finite_positive`, or `finite_non_negative`. A guard against values that are large but finite still needs a bound on the magnitude.

- `finite_positive(x);`: Tests whether `x` is finite and greater than 0.

```cpp
template<typename T>
constexpr bool finite_positive(T x);
```

The check a design makes on a cutoff frequency, a duration, an amplitude, or a sample time, under `-ffast-math` too.

- `finite_non_negative(x);`: Tests whether `x` is finite and at least 0.

```cpp
template<typename T>
constexpr bool finite_non_negative(T x);
```

- `mag2db(mag);`: Converts a magnitude to decibels, 20·log₁₀(mag).

```cpp
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T mag2db(T mag);
```

Returns: 20·log10(mag); −`max()` (the finite stand-in for −∞) for mag ≤ 0.

Note

Compare with MATLAB®'s mag2db(mag).

- `db2mag(db);`: Converts decibels to a magnitude, 10^(db/20).

```cpp
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T db2mag(T db);
```

Note

Compare with MATLAB®'s db2mag(db).

- `rad2deg(rad);`: Converts radians to degrees, rad·180/π.

```cpp
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T rad2deg(T rad);
```

Note

Compare with MATLAB®'s rad2deg(rad).

- `deg2rad(deg);`: Converts degrees to radians, deg·π/180.

```cpp
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T deg2rad(T deg);
```

Note

Compare with MATLAB®'s deg2rad(deg).

- `wrap(x, min, max);`: Folds `x` into the half-open interval [min, max), whose width max − min is the period.

```cpp
template<typename T>
    requires damp::is_floating_point_v<T>
constexpr T wrap(T x, T min, T max);
```

It rounds about the interval's midpoint: `x − range·nearbyint((x − mid)·(1/range))`. For an angle, `wrap(θ, −π, π)`, it is the cheap phase reduction: where the bounds are compile-time constants, such as ±π, the reciprocal is one too, with or without `-ffast-math`, so the inlined form is one multiply and one round to nearest, with no division at run time.

Once ulp(x) approaches the period (|x| ≳ range/ε) the product above no longer holds the remainder; the result then falls back to the exact remainder of x and stays in [min, max), but x itself no longer resolves the angle. An empty interval (max ≤ min), or one whose width is not finite or is subnormal, returns min. An x that is not finite is returned as it is, so a check after the wrap still sees it.

- `wrap_pi(theta);`: Folds an angle into [−π, π).

```cpp
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T wrap_pi(T theta);
```

The signed error the short way round: a heading's innovation, a PLL's phase error, a joint's nearest branch, or a motor's electrical angle where a range about 0 suits. For a stored phase that locks near 0, prefer `wrap_two_pi`, so the seam sits at a full turn rather than at ±π (180°). An angle integrated over many turns is better kept in turns, as a `TurnPhase`.

| Argument | Meaning |
| --- | --- |
| `theta` | Angle [rad]. |

Returns: θ folded into [−π, π).

Note

Compare with MATLAB®'s wrapToPi(θ).

- `wrap_two_pi(theta);`: Folds an angle into [0, 2π).

```cpp
template<typename T = double>
    requires damp::is_floating_point_v<T>
constexpr T wrap_two_pi(T theta);
```

The range for a PLL's or an oscillator's phase that locks about 0: noise near lock does not flicker across the seam, and 180° of a split phase lies inside the interval, where `wrap_pi` has its seam.

| Argument | Meaning |
| --- | --- |
| `theta` | Angle [rad]. |

Returns: θ folded into [0, 2π).

Note

Compare with MATLAB®'s wrapTo2Pi(θ).

- `operator*(scalar, c);`: Scales both parts of `c` by a real number.

```cpp
template<typename T>
constexpr complex<T> operator*(T scalar, const complex<T>& c);
```

| Argument | Meaning |
| --- | --- |
| `scalar` | Real scalar multiplier. |
| `c` | Complex number. |

Returns: Product scalar * c.

- `operator*(c, scalar);`: Scales both parts of `c` by a real number, on the right.

```cpp
template<typename T>
constexpr complex<T> operator*(const complex<T>& c, T scalar);
```

| Argument | Meaning |
| --- | --- |
| `c` | Complex number. |
| `scalar` | Real scalar multiplier. |

Returns: Product c * scalar.

- `operator+(scalar, c);`: Adds a real number and a complex number.

```cpp
template<typename T>
constexpr complex<T> operator+(T scalar, const complex<T>& c);
```

| Argument | Meaning |
| --- | --- |
| `scalar` | Real scalar to add. |
| `c` | Complex number. |

Returns: Sum scalar + c.

- `operator-(scalar, c);`: Subtracts a complex number from a real number.

```cpp
template<typename T>
constexpr complex<T> operator-(T scalar, const complex<T>& c);
```

| Argument | Meaning |
| --- | --- |
| `scalar` | Real scalar. |
| `c` | Complex number to subtract. |

Returns: Difference scalar - c.

- `operator/(scalar, c);`: Divides a real number by a complex number.

```cpp
template<typename T>
constexpr complex<T> operator/(T scalar, const complex<T>& c);
```

| Argument | Meaning |
| --- | --- |
| `scalar` | Real scalar numerator. |
| `c` | Complex number denominator. |

Returns: Quotient scalar / c.

- `sqrt(z);`: Returns the principal square root of `z`, the root whose real part is at least 0.

```cpp
template<typename T>
constexpr complex<T> sqrt(const complex<T>& z);
```

The larger component comes from $\sqrt{(|z| + |\mathrm{Re}\,z|)/2}$ (no cancellation); the smaller one is $|\mathrm{Im}\,z| / (2 \cdot \text{larger})$. The imaginary part takes the sign of Im(z).

| Argument | Meaning |
| --- | --- |
| `z` | Complex number to compute square root of. |

Returns: Principal square root of z.

- `abs(z);`: Returns the magnitude |z| of a complex number, without overflow in the squares of the parts.

```cpp
template<typename T>
constexpr T abs(const complex<T>& z);
```

| Argument | Meaning |
| --- | --- |
| `z` | Complex number. |

Returns: |z| = √(real² + imag²).

- `arg(z);`: Returns the angle of a complex number from the positive real axis, in [−π, π] rad.

```cpp
template<typename T>
constexpr T arg(const complex<T>& z);
```

| Argument | Meaning |
| --- | --- |
| `z` | Complex number. |

Returns: atan2(imag, real) [rad].

- `conj(value);`: Returns a real number as its own conjugate.

```cpp
template<typename T>
constexpr T conj(const T& value);
```

- `conj(z);`: Returns the complex conjugate.

```cpp
template<typename T>
constexpr complex<T> conj(const complex<T>& z);
```

- `real(z);`: Returns the real part.

```cpp
template<typename T>
constexpr T real(const complex<T>& z);
```

- `imag(value);`: Returns 0, the imaginary part of a real number.

```cpp
template<typename T>
constexpr T imag(const T& value);
```

- `imag(z);`: Returns the imaginary part.

```cpp
template<typename T>
constexpr T imag(const complex<T>& z);
```

## Algorithm

Each function asks `std::is_constant_evaluated()`. At compile time it runs Damp's series and Newton–Raphson bodies (constexpr_math.hpp), which a `constexpr` design needs: `<cmath>`'s functions are not `constexpr`. At run time it calls `MathBackend<T>`, bound from the profile's macros (math_backend.hpp). The guards above run before either path, so both agree by construction.

sin and cos reduce the angle by π, x = π·n + r with n the nearest integer to x/π: π is split in three words in `float` and two in `double`, so that n times the high words is exact (Cody–Waite). Minimax polynomials then give the sine and cosine of the rest, their sign from n's parity, and `sincos` shares the one reduction: sin(r) = r + r³·Q(r²) and cos(r) = 1 + r²·Q(r²), whose exact first terms leave one rounding at the result's size, so cos(0) is 1. asin is a polynomial in x for |x| ≤ ½ and, above it, π/2 − 2·asin(√((1 − |x|)/2)) on the same polynomial, as is acos. atan reduces its argument to |t| ≤ 1 in `float` and to |t| ≤ tan(π/8) in `double`, and atan2 runs it on min(|x|, |y|)/max(|x|, |y|). The `float` sin, cos, and asin coefficients are Lawson's reweighted least-squares fits, rounded to `float`, and the `double` sin and cos ones Remez's exchange.

Measured absolute error, `float`: sin 1.4e-7 and cos 2.5e-7 for |x| ≤ 2.5e4 rad (past it the angle's own ulp, as a 24-bit 1/π cannot count the half-turns), and sin² + cos² within 2.9e-7 of 1; asin 2.1e-7, acos 4.6e-7, atan 2.5e-7, atan2 4.2e-7 (atan and asin are odd with relative error ≤ 4e-7, and sin of a small angle keeps the angle's digits). `double`: sin 2.2e-16, cos 3.4e-16 for |x| ≤ 6e6 rad; asin 3.3 ulp, acos 3.1 ulp, atan and atan2 2.1 ulp against a quad-precision reference (relative error ≤ 6.8e-16; atan, asin, and atan2 odd, exactly 0 at 0). `float` sin and cos were checked over every float; `double` on 3.2e7 samples per domain.

The kernels fence their order of evaluation: g++ and Clang at -O2, at -O3 -ffast-math, and with -fno-associative-math return the same bits on a target that does not fuse multiply-adds, and differ in the last place where one does. tools/`trig_report`.py checks that against libquadmath, next to the host's libm, and compares each target's linked size with its own library's (#253).

## References

- "Software Manual for the Elementary Functions" (Cody & Waite, 1980), Ch. 8
- "Contributions to the Theory of Linear Least Maximum Approximation" (Lawson, 1961)
- "Approximations for Digital Computers" (Hastings, 1955)
- "Handbook of Mathematical Functions" (Abramowitz & Stegun, 1964), §4.4.45
