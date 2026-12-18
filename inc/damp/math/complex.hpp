// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file complex.hpp
 * @brief Holds a complex number, `complex<T>`, with `constexpr` arithmetic for designs and ticks alike.
 *
 * Damp's designs and analyses give poles, zeros, and frequency responses as `complex<T>`, and
 * `SequenceComponents` holds a three-phase set's phasors in it at run time. It is Damp's own type:
 * `std::complex` has no `constexpr` `abs`, `arg`, or `sqrt`, and a target without the C++ standard
 * library has no `<complex>`. Where `<complex>` is there, a `std::complex` converts to it.
 *
 * @par Example
 * @code
 * constexpr complex<double> p{-1.0, 2.0};                   // a pole, −1 + 2j
 * constexpr double          wn = damp::abs(p);              // its natural frequency, √5 rad/s
 * constexpr double          zeta = -p.real() / wn;          // its damping ratio
 * constexpr auto            r = damp::sqrt(complex{-4.0, 0.0}); // 0 + 2j, the principal root
 * @endcode
 *
 * Read the parts with `real()` and `imag()`. `abs`, `sqrt`, and division do not overflow
 * where the squares of the parts would.
 */

#include "damp/math/math.hpp"

// std::complex interop is hosted-only: convenience conversions to/from
// std::complex. Guarded so the freestanding core (no <complex>) still provides
// the full damp::complex type. No C99 `_Complex` interop — use damp::complex or
// std::complex. Do not pull std::complex_literals into the global namespace.
#if __has_include(<complex>) && (!defined(DAMP_BACKEND_ETL) || ETL_USING_STL)
#define DAMP_HAS_STD_COMPLEX 1
#include <complex>
#else
#define DAMP_HAS_STD_COMPLEX 0
#endif

namespace damp {

/**
 * @brief Holds a complex number, its real and imaginary parts in `T`, with `constexpr` arithmetic.
 * @ingroup linear_algebra
 *
 * The same type serves a `constexpr` design, where Damp's eigenvalue solvers and pole placement
 * use it, and a tick, where `SequenceComponents` holds phasors in it.
 *
 * @tparam T Underlying floating-point type (e.g., float, double)
 */
template<typename T>
struct complex {
    T real_; ///< Real part; read it with `real()`.
    T imag_; ///< Imaginary part; read it with `imag()`.

    // Value type

    /**
     * @brief Makes the number with real part `r` and imaginary part `i`, both 0 by default.
     * @param r Real part (default: 0)
     * @param i Imaginary part (default: 0)
     */
    constexpr complex(T r = T{}, T i = T{}) : real_(r), imag_(i) {}

    /**
     * @brief Converts a complex number of another scalar type.
     * @tparam U Source element type
     * @param other Complex number to convert from
     */
    template<typename U>
    constexpr complex(const complex<U>& other) : real_(static_cast<T>(other.real_)), imag_(static_cast<T>(other.imag_)) {}

#if DAMP_HAS_STD_COMPLEX
    /**
     * @brief Converts a `std::complex`, where `<complex>` is there.
     * @tparam U Source element type
     * @param other std::complex number to convert from
     */
    template<typename U>
    constexpr complex(const std::complex<U>& other) : real_(static_cast<T>(other.real())), imag_(static_cast<T>(other.imag())) {}
#endif

    /**
     * @brief Adds two complex numbers.
     * @param other Complex number to add
     * @return Sum of this and other
     */
    constexpr complex operator+(const complex& other) const {
        return {real_ + other.real_, imag_ + other.imag_};
    }

    /**
     * @brief Subtracts a complex number.
     * @param other Complex number to subtract
     * @return Difference of this and other
     */
    constexpr complex operator-(const complex& other) const {
        return {real_ - other.real_, imag_ - other.imag_};
    }

    /**
     * @brief Negates both parts.
     * @return Negated complex number
     */
    constexpr complex operator-() const {
        return {-real_, -imag_};
    }

    /**
     * @brief Multiplies two complex numbers.
     * @param other Complex number to multiply
     * @return Product of this and other
     */
    constexpr complex operator*(const complex& other) const {
        return {(real_ * other.real_) - (imag_ * other.imag_), (real_ * other.imag_) + (imag_ * other.real_)};
    }

    /**
     * @brief Divides by a complex number, without overflow in the square of its magnitude.
     *
     * It divides through by the larger part of @p other, so |other|² is never formed.
     *
     * @param other Complex number to divide by
     * @return Quotient of this and other
     * @see "Algorithm 116: Complex Division" (Smith, 1962)
     */
    constexpr complex operator/(const complex& other) const {
        // Smith's algorithm: divide through by the larger denominator component
        // so |c|² + |d|² is never formed (no overflow/underflow for |z| ≷ 1e±154).
        const T c = other.real_;
        const T d = other.imag_;
        if (damp::abs(c) >= damp::abs(d)) {
            const T r = d / c;
            const T den = c + (d * r);
            return {(real_ + (imag_ * r)) / den, (imag_ - (real_ * r)) / den};
        }
        const T r = c / d;
        const T den = (c * r) + d;
        return {((real_ * r) + imag_) / den, ((imag_ * r) - real_) / den};
    }

    /**
     * @brief Adds @p other to this number in place.
     * @param other Complex number to add
     * @return Reference to this
     */
    constexpr complex& operator+=(const complex& other) {
        real_ += other.real_;
        imag_ += other.imag_;
        return *this;
    }

    /**
     * @brief Subtracts @p other from this number in place.
     * @param other Complex number to subtract
     * @return Reference to this
     */
    constexpr complex& operator-=(const complex& other) {
        real_ -= other.real_;
        imag_ -= other.imag_;
        return *this;
    }

    /**
     * @brief Multiplies this number by @p other in place.
     * @param other Complex number to multiply
     * @return Reference to this
     */
    constexpr complex& operator*=(const complex& other) {
        T new_real = (real_ * other.real_) - (imag_ * other.imag_);
        T new_imag = (real_ * other.imag_) + (imag_ * other.real_);
        real_ = new_real;
        imag_ = new_imag;
        return *this;
    }

    /**
     * @brief Divides this number by @p other in place.
     * @param other Complex number to divide by
     * @return Reference to this
     */
    constexpr complex& operator/=(const complex& other) {
        return *this = *this / other;
    }

    /**
     * @brief Adds a real number to the real part.
     * @param scalar Real scalar to add
     * @return Sum of this and scalar
     */
    constexpr complex operator+(T scalar) const {
        return {real_ + scalar, imag_};
    }

    /**
     * @brief Subtracts a real number from the real part.
     * @param scalar Real scalar to subtract
     * @return Difference of this and scalar
     */
    constexpr complex operator-(T scalar) const {
        return {real_ - scalar, imag_};
    }

    /**
     * @brief Scales both parts by a real number.
     * @param scalar Real scalar to multiply
     * @return Product of this and scalar
     */
    constexpr complex operator*(T scalar) const {
        return {real_ * scalar, imag_ * scalar};
    }

    /**
     * @brief Divides both parts by a real number: one division, its reciprocal scaling both parts.
     * @param scalar Real scalar to divide by
     * @return Quotient of this and scalar
     */
    constexpr complex operator/(T scalar) const {
        const T inv = T{1} / scalar;
        return {real_ * inv, imag_ * inv};
    }

    /**
     * @brief Returns the real part.
     * @return Real component
     */
    constexpr T real() const {
        return real_;
    }

    /**
     * @brief Returns the imaginary part.
     * @return Imaginary component
     */
    constexpr T imag() const {
        return imag_;
    }

    /**
     * @brief Returns the squared magnitude |z|², as `std::norm` does.
     * @return |z|² = real² + imag²
     */
    constexpr T norm() const {
        return (real_ * real_) + (imag_ * imag_);
    }

    /**
     * @brief Returns the complex conjugate.
     * @return Complex conjugate, real − j·imag
     */
    constexpr complex conj() const {
        return {real_, -imag_};
    }

    /**
     * @brief Returns the magnitude |z|, without overflow in the squares of the parts.
     *
     * @return |z| = √(real² + imag²)
     */
    constexpr T abs() const {
        return damp::hypot(real_, imag_);
    }

    /**
     * @brief Compares both parts exactly.
     * @param other Complex number to compare
     * @return True if real and imaginary parts are equal
     */
    constexpr bool operator==(const complex& other) const {
        return real_ == other.real_ && imag_ == other.imag_;
    }

    /**
     * @brief Compares both parts exactly: true where either differs.
     * @param other Complex number to compare
     * @return True if real or imaginary parts differ
     */
    constexpr bool operator!=(const complex& other) const {
        return !(*this == other);
    }
};

/**
 * @brief Scales both parts of @p c by a real number.
 * @tparam T Underlying floating-point type
 * @param scalar Real scalar multiplier
 * @param c Complex number
 * @return Product scalar * c
 */
template<typename T>
constexpr complex<T> operator*(T scalar, const complex<T>& c) {
    return {scalar * c.real_, scalar * c.imag_};
}

/**
 * @brief Scales both parts of @p c by a real number, on the right.
 * @tparam T Underlying floating-point type
 * @param c Complex number
 * @param scalar Real scalar multiplier
 * @return Product c * scalar
 */
template<typename T>
constexpr complex<T> operator*(const complex<T>& c, T scalar) {
    return {c.real_ * scalar, c.imag_ * scalar};
}

/**
 * @brief Adds a real number and a complex number.
 * @tparam T Underlying floating-point type
 * @param scalar Real scalar to add
 * @param c Complex number
 * @return Sum scalar + c
 */
template<typename T>
constexpr complex<T> operator+(T scalar, const complex<T>& c) {
    return {scalar + c.real_, c.imag_};
}

/**
 * @brief Subtracts a complex number from a real number.
 * @tparam T Underlying floating-point type
 * @param scalar Real scalar
 * @param c Complex number to subtract
 * @return Difference scalar - c
 */
template<typename T>
constexpr complex<T> operator-(T scalar, const complex<T>& c) {
    return {scalar - c.real_, -c.imag_};
}

/**
 * @brief Divides a real number by a complex number.
 * @tparam T Underlying floating-point type
 * @param scalar Real scalar numerator
 * @param c Complex number denominator
 * @return Quotient scalar / c
 */
template<typename T>
constexpr complex<T> operator/(T scalar, const complex<T>& c) {
    return complex<T>{scalar, T{0}} / c;
}

/**
 * @brief Returns the principal square root of @p z, the root whose real part is at least 0.
 *
 * The larger
 * component comes from @f$ \sqrt{(|z| + |\mathrm{Re}\,z|)/2} @f$ (no
 * cancellation); the smaller one is @f$ |\mathrm{Im}\,z| / (2 \cdot \text{larger}) @f$.
 * The imaginary part takes the sign of Im(z).
 *
 * @tparam T Underlying floating-point type
 * @param z  Complex number to compute square root of
 *
 * @return Principal square root of z
 */
template<typename T>
constexpr complex<T> sqrt(const complex<T>& z) {
    T re = z.real();
    T im = z.imag();

    if (re == T{0} && im == T{0}) {
        return complex<T>{T{0}, T{0}};
    }

    // (|z| + |re|)/2 computed as |z|/2 + |re|/2 so it cannot overflow.
    const T big = damp::sqrt((damp::hypot(re, im) / T{2}) + (damp::abs(re) / T{2}));
    const T small = damp::abs(im) / (T{2} * big);
    const T im_sign = (im < T{0}) ? T{-1} : T{1};
    if (re >= T{0}) {
        return complex<T>{big, im_sign * small};
    }
    return complex<T>{small, im_sign * big};
}

/**
 * @brief Returns the magnitude |z| of a complex number, without overflow in the squares of the parts.
 * @tparam T Underlying floating-point type
 * @param z Complex number
 * @return |z| = √(real² + imag²)
 */
template<typename T>
constexpr T abs(const complex<T>& z) {
    return z.abs();
}

/**
 * @brief Returns the angle of a complex number from the positive real axis, in [−π, π] rad.
 * @tparam T Underlying floating-point type
 * @param z Complex number
 * @return atan2(imag, real) [rad]
 */
template<typename T>
constexpr T arg(const complex<T>& z) {
    return atan2(z.imag(), z.real());
}

/** @brief Returns a real number as its own conjugate. */
template<typename T>
constexpr T conj(const T& value) {
    return value;
}

/** @brief Returns the complex conjugate. */
template<typename T>
constexpr complex<T> conj(const complex<T>& z) {
    return complex<T>{z.real(), -z.imag()};
}

/** @brief Returns the real part. */
template<typename T>
constexpr T real(const complex<T>& z) {
    return z.real();
}

/** @brief Returns 0, the imaginary part of a real number. */
template<typename T>
constexpr T imag(const T& value) {
    (void)value; // Suppress unused parameter warning
    return T{0};
}

/** @brief Returns the imaginary part. */
template<typename T>
constexpr T imag(const complex<T>& z) {
    return z.imag();
}

} // namespace damp