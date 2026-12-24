// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file zpk.hpp
 * @brief Holds a SISO LTI model as its zeros, poles, and gain, and converts it to and from the other forms.
 *
 * A `ZPK` is a model by its roots, k·∏(s − zᵢ)/∏(s − pⱼ): the form a root locus, a Bode sketch,
 * or a filter design speaks in. Like `TransferFunction` it has no sample time, and its roots are in
 * s or in z as you keep track. `ZPK::dcgain` is H(0) for a continuous model and
 * `ZPK::dcgain_discrete` H(1) for a discrete one.
 *
 * @par Example
 * @code
 * // A lead compensator, (s + 2)/(s + 10), from its polynomials to its roots and back
 * constexpr TransferFunction lead{.num = {1.0, 2.0}, .den = {1.0, 10.0}};
 * constexpr auto             factored = to_zpk(lead); // ZPKResult: zero −2, pole −10, gain 1
 * static_assert(factored.success);
 * constexpr auto back = factored.zpk.to_transfer_function();
 * @endcode
 *
 * @par Conversions
 * | From → To | Call | What it does |
 * | --------- | ---- | ------------ |
 * | ZPK → TF | `ZPK::to_transfer_function` | Multiplies the factors out; always succeeds |
 * | ZPK → SS | `ZPK::to_state_space` | The companion realization of that transfer function |
 * | TF → ZPK | `to_zpk(tf)` | Roots of both polynomials; succeeds where the leading coefficients are not 0 and the eigenvalues converge |
 * | SS → ZPK | `to_zpk(sys)`, SISO | Zeros from the system pencil (`transmission_zeros`), gain from the Markov parameter at the relative degree |
 * | SS → TF | `to_transfer_function(sys)` or `ss2tf(sys)` | The factors of `to_zpk(sys)` multiplied out, checked against the Markov parameters |
 *
 * A `StateSpace` carries `Ts`, and its conversion to a ZPK drops it: set it again on a model you
 * realize from one.
 *
 * The polynomial roots are the eigenvalues of the companion matrix (`mat::compute_eigenvalues`):
 * closed form to degree 2, the Francis QR iteration above, and `success` false where it does not
 * converge. The zeros of a `StateSpace` come from its system pencil, not from the numerator's
 * coefficients, so they do not carry those coefficients' rounding. The root finding is solid for
 * the orders of a plant, but it is not a multiprecision polynomial solver: past degree 8 to 12,
 * keep a model as a `StateSpace`.
 *
 * @note Compare with MATLAB®'s zpk, zpkdata, tf2zpk, zpk2tf, ss2zpk, and ss2tf. `design::minreal`
 *       cancels a ZPK's matching pole-zero pairs, as MATLAB®'s minreal does on a zpk model.
 */


#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zeros.hpp"

namespace damp {

// ============================================================================
// Fixed-size polynomial roots (embeddable)
// ============================================================================

/**
 * @brief Roots of a real polynomial given highest power first
 *
 * For coefficients @f$ c_0 x^{N-1} + c_1 x^{N-2} + \cdots + c_{N-1} @f$, returns the
 * @f$ N-1 @f$ roots as eigenvalues of the companion matrix. Requires a nonzero
 * leading coefficient @f$ c_0 @f$ (only an exact zero is rejected: the
 * coefficients scale as powers of the variable's unit, so no magnitude floor
 * on them is unit-invariant).
 *
 * - Degree 0 (@c N == 1): empty root set, @c success = true
 * - Degree 1–2: closed form
 * - Higher degree: Francis QR via mat::compute_eigenvalues; @c success
 *   mirrors the eigen convergence flag
 *
 * @note Compare with MATLAB®'s roots(c).
 * @see `to_zpk`, which roots a transfer function's polynomials with it.
 *
 * @tparam N Number of coefficients (degree N−1 when N ≥ 1)
 * @tparam T Floating-point scalar type
 */
template<size_t N, typename T = double>
struct [[nodiscard]] PolyRootsResult {
    damp::array<damp::complex<T>, (N > 0 ? N - 1 : 0)> roots{}; ///< Roots (empty when N ≤ 1)

    bool success{false}; ///< true if leading coeff OK and eigen converged

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same roots in the scalar @p U. */
    template<typename U>
    constexpr PolyRootsResult<N, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Finds the roots of a real polynomial, its coefficients highest power first.
 *
 * @param c Coefficients c₀, c₁, …, c_{N−1} of c₀·xᴺ⁻¹ + c₁·xᴺ⁻² + … + c_{N−1}
 * @return The roots, with `success` false where c₀ = 0 or the eigenvalues do not converge
 */
template<size_t N, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr PolyRootsResult<N, T> poly_roots(const damp::array<T, N>& c) {
    if constexpr (N <= 1) {
        return PolyRootsResult<N, T>{.success = true};
    } else if constexpr (N == 2) {
        if (c[0] == T{0}) {
            return PolyRootsResult<N, T>{};
        }
        return PolyRootsResult<N, T>{
            .roots = {damp::complex<T>{-c[1] / c[0], T{0}}},
            .success = true,
        };
    } else {
        if (c[0] == T{0}) {
            return PolyRootsResult<N, T>{};
        }
        constexpr size_t M = N - 1;
        Matrix<M, M, T>  companion{};
        for (size_t i = 0; i + 1 < M; ++i) {
            companion(i, i + 1) = T{1};
        }
        // Last row −[c_N−1 … c_1]/c₀: column j multiplies x^j.
        const T inv_lead = T{1} / c[0];
        for (size_t j = 0; j < M; ++j) {
            companion(M - 1, j) = -c[N - 1 - j] * inv_lead;
        }
        const auto eig = mat::compute_eigenvalues(companion);
        return PolyRootsResult<N, T>{.roots = eig.values, .success = eig.success};
    }
}

namespace detail {

/**
 * @brief Multiply a polynomial of @p degree by (s − @p root) in place; poly[k] multiplies sᵏ.
 */
template<typename Poly, typename C>
constexpr void mul_linear(Poly& poly, size_t degree, C root) {
    poly[degree + 1] = poly[degree];
    for (size_t j = degree; j > 0; --j) {
        poly[j] = poly[j - 1] - root * poly[j];
    }
    poly[0] = -root * poly[0];
}

} // namespace detail

// ============================================================================
// ZPK type
// ============================================================================

/**
 * @brief Holds a SISO model as its zeros, poles, and gain, k·∏(s − zᵢ)/∏(s − pⱼ).
 *
 * Represents the factored transfer function
 * @f[
 *   H(s) = k \frac{\prod_{i} (s - z_i)}{\prod_{j} (s - p_j)}
 * @f]
 * with zeros @f$z_i@f$, poles @f$p_j@f$, and scalar gain @f$k@f$. The same form
 * holds in @f$z@f$ for a discrete model: there is no `Ts`, so you keep track of the domain.
 * A real model has its zeros and its poles each closed under conjugation; the conversions to
 * TF and SS assume it.
 *
 * The braces give the sizes and the scalar: a real root is written as it is, a complex one as a
 * `damp::complex`, and a model without zeros leaves `.zeros` out. One list may hold both, in float
 * or in double. The zeros and the poles share one scalar: a float root and a double one do not
 * deduce, as a `Matrix` literal's entries do not. Roots already in arrays deduce too,
 * `ZPK{.poles = other.poles}`.
 *
 * @code
 * constexpr ZPK lead{.zeros = {-2.0}, .poles = {-10.0}, .gain = 5.0};                       // ZPK<1, 1>
 * constexpr ZPK pair{.poles = {damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}}};      // ZPK<0, 2>
 * constexpr ZPK lag3{.poles = {damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}, -3.0}}; // ZPK<0, 3>
 * @endcode
 *
 * @note Compare with MATLAB®'s zpk(z, p, k).
 *
 * @tparam Nz   Number of zeros
 * @tparam Np   Number of poles
 * @tparam T    Floating-point scalar type
 */
template<size_t Nz, size_t Np, typename T = double>
    requires damp::is_floating_point_v<T>
struct ZPK {
    damp::array<damp::complex<T>, Nz> zeros{}; ///< Zeros of the transfer function, closed under conjugation
    damp::array<damp::complex<T>, Np> poles{}; ///< Poles of the transfer function, closed under conjugation
    T                                 gain{1}; ///< Gain k of the monic factored form

    /** @brief The same model in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr ZPK<Nz, Np, U> as() const {
        return detail::convert<T, U>(*this);
    }

    /**
     * @brief Multiplies the factors out into a `TransferFunction`.
     *
     * Expands @f$ k \prod(s - z_i) / \prod(s - p_j) @f$ into real polynomials,
     * highest power first. Intermediate products use complex coefficients so conjugate
     * pairs cancel imaginary parts; the returned TF stores the real parts. The zeros and the
     * poles must each be closed under conjugation: a complex root without its conjugate has
     * no real polynomial, and the imaginary parts it leaves are dropped.
     *
     * @note Compare with MATLAB®'s zpk2tf, or tf(zpk_sys).
     * @return The transfer function, of Nz + 1 numerator and Np + 1 denominator coefficients
     */
    [[nodiscard]] constexpr TransferFunction<Nz + 1, Np + 1, T> to_transfer_function() const {
        TransferFunction<Nz + 1, Np + 1, T> tf{};

        damp::array<damp::complex<T>, Nz + 1> num_c{};
        num_c[0] = damp::complex<T>{gain, T{0}};
        for (size_t i = 0; i < Nz; ++i) {
            detail::mul_linear(num_c, i, zeros[i]);
        }
        for (size_t k = 0; k < Nz + 1; ++k) {
            tf.num[k] = num_c[Nz - k].real(); // num_c[k] multiplies s^k
        }

        damp::array<damp::complex<T>, Np + 1> den_c{};
        den_c[0] = damp::complex<T>{T{1}, T{0}};
        for (size_t i = 0; i < Np; ++i) {
            detail::mul_linear(den_c, i, poles[i]);
        }
        for (size_t k = 0; k < Np + 1; ++k) {
            tf.den[k] = den_c[Np - k].real();
        }

        return tf;
    }

    /**
     * @brief Realizes the model as a `StateSpace`, the companion form of its transfer function.
     *
     * The expanded denominator is monic, so the companion realization always exists.
     *
     * @note Compare with MATLAB®'s ss(zpk_sys).
     * @return A continuous `StateSpace` (Ts = 0) of Np states
     */
    [[nodiscard]] constexpr StateSpace<Np, 1, 1, T> to_state_space() const {
        auto ss = to_transfer_function().to_state_space();
        // Expanded monic den has leading 1; companion always succeeds for valid ZPK.
        return ss ? *ss : StateSpace<Np, 1, 1, T>{};
    }

    /**
     * @brief Evaluates H(s) = k·∏(s − zᵢ)/∏(s − pⱼ) at one complex point.
     *
     * @param s   Complex frequency (s or z)
     * @param tol Pole-coincidence distance |s − pⱼ| (default 0: only an exact hit; an
     *            absolute default would refuse slow-but-nonzero poles)
     * @return H(s), or an empty optional where a pole lies within @p tol of @p s
     */
    [[nodiscard]] constexpr damp::optional<damp::complex<T>> eval(damp::complex<T> s, T tol = T{0}) const {
        damp::complex<T> num{gain, T{0}};
        damp::complex<T> den{T{1}, T{0}};
        for (size_t i = 0; i < Nz; ++i) {
            num = num * (s - zeros[i]);
        }
        for (size_t j = 0; j < Np; ++j) {
            const damp::complex<T> d = s - poles[j];
            if (damp::abs(d) <= tol) {
                return damp::nullopt;
            }
            den = den * d;
        }
        return num / den;
    }

    /**
     * @brief Returns the DC gain of a continuous model, H(0).
     *
     * @return The DC gain, or an empty optional where a pole is at the origin
     * @note Compare with MATLAB®'s dcgain for continuous zpk models.
     */
    [[nodiscard]] constexpr damp::optional<T> dcgain(T tol = T{0}) const {
        const auto h = eval(damp::complex<T>{T{0}, T{0}}, tol);
        if (!h) {
            return damp::nullopt;
        }
        return h->real();
    }

    /**
     * @brief Returns the DC gain of a discrete model, H(1).
     *
     * @return The DC gain, or an empty optional where a pole is at z = 1
     * @note Compare with MATLAB®'s dcgain for discrete zpk models.
     */
    [[nodiscard]] constexpr damp::optional<T> dcgain_discrete(T tol = T{0}) const {
        const auto h = eval(damp::complex<T>{T{1}, T{0}}, tol);
        if (!h) {
            return damp::nullopt;
        }
        return h->real();
    }
};

namespace detail {

/** @brief The scalar of a root as a ZPK's braces write it: a damp::complex's parts, a real's own type, double for an integer. */
template<typename R>
using zpk_root_scalar_t = literal_scalar_t<scalar_type_t<R>>;

/** @brief Whether the roots Z of the zeros and P of the poles share one scalar: a float and a double do not deduce, as a Matrix literal's entries do not. */
template<typename Z, typename P>
concept zpk_one_scalar = damp::is_same_v<zpk_root_scalar_t<Z>, zpk_root_scalar_t<P>>;

/**
 * @brief A root in a ZPK's braces of the scalar S, real or a damp::complex, for the guides that
 *        read a list mixing the two.
 *
 * A root of another type, of another scalar among them, leaves the guide out, so a float and a
 * double in one list do not deduce. Only the guides name it; none is ever made.
 */
template<typename S>
struct ZPKRoot {
    /** @brief Takes a root of S, real or complex: implicit, so each entry of the braces converts in the guide. */
    template<typename U>
        requires(damp::is_same_v<U, S> || damp::is_same_v<U, damp::complex<S>>)
    constexpr ZPKRoot(const U& /*root*/) {} // NOLINT(google-explicit-constructor)
};

} // namespace detail

// The guides from braces deduce a list of one type with the first four, and a list mixing real and
// complex roots, in float or double, with the eight after them, whose entries convert to ZPKRoot.

/** @brief Sizes and scalar from the braces of the zeros and the poles: `ZPK{.zeros = {-2.0}, .poles = {-1.0, -3.0}}`. */
template<typename Z, size_t Nz, typename P, size_t Np>
    requires detail::zpk_one_scalar<Z, P>
ZPK(const Z (&)[Nz], const P (&)[Np]) -> ZPK<Nz, Np, detail::zpk_root_scalar_t<P>>;

/** @brief Sizes and scalar from the braces of the zeros and the poles, and the gain: `ZPK{.zeros = {-2.0}, .poles = {-1.0, -3.0}, .gain = 5.0}`. */
template<typename Z, size_t Nz, typename P, size_t Np>
    requires detail::zpk_one_scalar<Z, P>
ZPK(const Z (&)[Nz], const P (&)[Np], damp::type_identity_t<detail::zpk_root_scalar_t<P>>) -> ZPK<Nz, Np, detail::zpk_root_scalar_t<P>>;

/** @brief No zeros, the poles' size and scalar from their braces: `ZPK{.poles = {-1.0, -3.0}}`. */
template<typename P, size_t Np>
ZPK(const P (&)[Np]) -> ZPK<0, Np, detail::zpk_root_scalar_t<P>>;

/**
 * @brief No zeros, the poles' size and scalar from their braces, and the gain: `ZPK{.poles = {-1.0, -3.0}, .gain = 2.0}`.
 *
 * The gain is deduced, so braces after the poles (`ZPK{.zeros = {-2.0}, .poles = {-10.0}}`) are the
 * poles of the guide above, not a gain.
 */
template<typename P, size_t Np, typename G>
    requires damp::is_arithmetic_v<G>
ZPK(const P (&)[Np], G) -> ZPK<0, Np, detail::zpk_root_scalar_t<P>>;

/** @brief Sizes from braces of real and complex roots in double: `ZPK{.zeros = {-2.0}, .poles = {damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}, -3.0}}`. */
template<size_t Nz, size_t Np>
ZPK(const detail::ZPKRoot<double> (&)[Nz], const detail::ZPKRoot<double> (&)[Np]) -> ZPK<Nz, Np, double>;

/** @brief Sizes from braces of real and complex roots in double, and the gain. */
template<size_t Nz, size_t Np>
ZPK(const detail::ZPKRoot<double> (&)[Nz], const detail::ZPKRoot<double> (&)[Np], double) -> ZPK<Nz, Np, double>;

/** @brief No zeros, the poles' size from braces of real and complex roots in double: `ZPK{.poles = {damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}, -3.0}}`. */
template<size_t Np>
ZPK(const detail::ZPKRoot<double> (&)[Np]) -> ZPK<0, Np, double>;

/** @brief No zeros, the poles' size from braces of real and complex roots in double, and the gain. */
template<size_t Np, typename G>
    requires damp::is_arithmetic_v<G>
ZPK(const detail::ZPKRoot<double> (&)[Np], G) -> ZPK<0, Np, double>;

/** @brief Sizes from braces of real and complex roots in float. */
template<size_t Nz, size_t Np>
ZPK(const detail::ZPKRoot<float> (&)[Nz], const detail::ZPKRoot<float> (&)[Np]) -> ZPK<Nz, Np, float>;

/** @brief Sizes from braces of real and complex roots in float, and the gain. */
template<size_t Nz, size_t Np>
ZPK(const detail::ZPKRoot<float> (&)[Nz], const detail::ZPKRoot<float> (&)[Np], float) -> ZPK<Nz, Np, float>;

/** @brief No zeros, the poles' size from braces of real and complex roots in float. */
template<size_t Np>
ZPK(const detail::ZPKRoot<float> (&)[Np]) -> ZPK<0, Np, float>;

/** @brief No zeros, the poles' size from braces of real and complex roots in float, and the gain. */
template<size_t Np, typename G>
    requires damp::is_arithmetic_v<G>
ZPK(const detail::ZPKRoot<float> (&)[Np], G) -> ZPK<0, Np, float>;

// From roots already sized: `ZPK{.zeros = other.zeros, .poles = other.poles}`. A user-declared guide
// switches off the implicit aggregate deduction, so these restate it.

/** @brief Sizes and scalar from arrays of roots (zeros, poles). */
template<size_t Nz, size_t Np, typename T>
ZPK(damp::array<damp::complex<T>, Nz>, damp::array<damp::complex<T>, Np>) -> ZPK<Nz, Np, T>;

/** @brief Sizes and scalar from arrays of roots (zeros, poles), and the gain. */
template<size_t Nz, size_t Np, typename T>
ZPK(damp::array<damp::complex<T>, Nz>, damp::array<damp::complex<T>, Np>, damp::type_identity_t<T>) -> ZPK<Nz, Np, T>;

/** @brief No zeros, the poles' size and scalar from an array of roots: `ZPK{.poles = other.poles}`. */
template<size_t Np, typename T>
ZPK(damp::array<damp::complex<T>, Np>) -> ZPK<0, Np, T>;

/** @brief No zeros, the poles' size and scalar from an array of roots, and the gain: `ZPK{.poles = other.poles, .gain = 2.0}`. */
template<size_t Np, typename T, typename G>
    requires damp::is_arithmetic_v<G>
ZPK(damp::array<damp::complex<T>, Np>, G) -> ZPK<0, Np, T>;

// ============================================================================
// TF → ZPK
// ============================================================================

/**
 * @brief Holds a transfer function factored into zeros, poles, and gain, and whether the roots converged.
 *
 * @tparam Nz Number of zeros (= Nnum − 1)
 * @tparam Np Number of poles (= Nden − 1)
 * @tparam T  Scalar type
 *
 * @note Compare with MATLAB®'s tf2zpk, or `[z, p, k] = zpkdata(tf)`.
 */
template<size_t Nz, size_t Np, typename T = double>
struct [[nodiscard]] ZPKResult {
    ZPK<Nz, Np, T> zpk{}; ///< Factored model (valid when success)

    bool success{false}; ///< true if both poly root solves succeeded

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same model in the scalar @p U. */
    template<typename U>
    constexpr ZPKResult<Nz, Np, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Factors a SISO transfer function into its zeros, poles, and gain.
 *
 * Factors @f$ G = \mathrm{num}/\mathrm{den} @f$ by rooting both real polynomials.
 * The ZPK gain is @f$ k = a_{\mathrm{num,lead}} / a_{\mathrm{den,lead}} @f$ so
 * @f$ G(s) = k \prod(s-z)/\prod(s-p) @f$ with monic factors.
 *
 * Requires nonzero leading coefficients (a zero-padded array has fewer roots
 * than its fixed size and is rejected; a constant denominator of 0 is refused too). That
 * includes the numerator to_transfer_function(StateSpace) returns for a strictly proper model,
 * padded with leading zeros: to_zpk(StateSpace) is the direct route there. Degree ≥ 3 uses
 * iterative QR (design-time).
 *
 * @note Compare with MATLAB®'s tf2zpk, or zpk(tf_sys).
 * @see `ZPK::to_transfer_function`, the inverse map, and `poly_roots`.
 *
 * @param tf Transfer function (coefficients highest power first)
 * @return The factored model, with `success` false where a leading coefficient is 0 or the roots do not converge
 */
template<size_t Nnum, size_t Nden, typename T = double>
    requires damp::is_floating_point_v<T>
constexpr ZPKResult<(Nnum > 0 ? Nnum - 1 : 0), (Nden > 0 ? Nden - 1 : 0), T>
to_zpk(const TransferFunction<Nnum, Nden, T>& tf) {
    constexpr size_t     Nz = (Nnum > 0 ? Nnum - 1 : 0);
    constexpr size_t     Np = (Nden > 0 ? Nden - 1 : 0);
    ZPKResult<Nz, Np, T> art{};

    if constexpr (Nden == 0 || Nnum == 0) {
        return art;
    }
    if (tf.den[0] == T{0}) {
        return art; // no leading denominator coefficient (a constant 0 has no gain)
    }

    const auto zr = poly_roots(tf.num);
    const auto pr = poly_roots(tf.den);
    if (!zr.success || !pr.success) {
        return art;
    }

    art.zpk.gain = tf.num[0] / tf.den[0];
    if constexpr (Nz > 0) {
        for (size_t i = 0; i < Nz; ++i) {
            art.zpk.zeros[i] = zr.roots[i];
        }
    }
    if constexpr (Np > 0) {
        for (size_t j = 0; j < Np; ++j) {
            art.zpk.poles[j] = pr.roots[j];
        }
    }
    art.success = true;
    return art;
}

// ============================================================================
// SS → TF / ZPK (SISO)
// ============================================================================

namespace detail {

/**
 * @brief Faddeev–LeVerrier characteristic polynomial and adjoint coefficient matrices
 *
 * Builds monic @f$ \det(sI-A) @f$ (@c den, highest power first) and @f$ M_1,\ldots,M_n @f$
 * with @f$ M_1 = I @f$ such that
 * @f$ \mathrm{adj}(sI-A) = \sum_{j=0}^{n-1} s^{n-1-j} M_{j+1} @f$.
 *
 * @see Faddeev–LeVerrier; Golub & Van Loan, Matrix Computations
 */
template<size_t NX, typename T>
struct [[nodiscard]] LeverrierResult {
    damp::array<T, NX + 1>             den{}; ///< Monic char poly, highest power first
    damp::array<Matrix<NX, NX, T>, NX> M{};   ///< M_1 .. M_NX
};

template<size_t NX, typename T>
constexpr LeverrierResult<NX, T> leverrier(const Matrix<NX, NX, T>& A) {
    if constexpr (NX == 0) {
        return LeverrierResult<NX, T>{.den = {T{1}}};
    } else {
        LeverrierResult<NX, T> r{};

        const auto        I = Matrix<NX, NX, T>::identity();
        Matrix<NX, NX, T> Mk = Matrix<NX, NX, T>::zeros();
        T                 c_prev = T{1};
        r.den[0] = T{1};

        for (size_t k = 1; k <= NX; ++k) {
            Mk = A * Mk + c_prev * I;
            r.M[k - 1] = Mk;
            const T ck = -(A * Mk).trace() / static_cast<T>(k);
            r.den[k] = ck;
            c_prev = ck;
        }
        return r;
    }
}

template<SisoModel Sys>
[[nodiscard]] constexpr TransferFunction<Sys::states + 1, Sys::states + 1, typename Sys::scalar> ss_to_tf_full(const Sys& sys) {
    constexpr size_t NX = Sys::states;
    using T = Sys::scalar;
    if constexpr (NX == 0) {
        return TransferFunction<NX + 1, NX + 1, T>{
            {sys.D(0, 0)},
            {T{1}},
        };
    } else {
        TransferFunction<NX + 1, NX + 1, T> tf{};
        const auto                          lev = leverrier(sys.A);
        tf.den = lev.den;

        const T D0 = sys.D(0, 0);
        for (size_t k = 0; k <= NX; ++k) {
            tf.num[k] = D0 * tf.den[k];
        }

        const ColVec<NX, T> b = sys.B;
        for (size_t j = 0; j < NX; ++j) {
            const ColVec<NX, T> Mb = lev.M[j] * b;
            T                   cMb = T{0};
            for (size_t r = 0; r < NX; ++r) {
                cMb += sys.C(0, r) * Mb[r];
            }
            tf.num[j + 1] += cMb; // M_{j+1} multiplies s^{NX−1−j}
        }
        return tf;
    }
}

/**
 * @brief Magnitude scale of each strictly proper Leverrier numerator coefficient
 *
 * scale[j+1] = Σᵣ |C|ᵣ (|M_{j+1}| |B|)ᵣ — the size of the terms whose sum forms
 * the coefficient, so a coefficient far below it is cancellation residue.
 */
template<SisoModel Sys>
[[nodiscard]] constexpr damp::array<typename Sys::scalar, Sys::states + 1> leverrier_num_scale(const Sys& sys) {
    constexpr size_t NX = Sys::states;
    using T = Sys::scalar;
    damp::array<T, NX + 1> scale{};
    if constexpr (NX > 0) {
        const auto lev = leverrier(sys.A);
        for (size_t j = 0; j < NX; ++j) {
            T s = T{0};
            for (size_t r = 0; r < NX; ++r) {
                T row = T{0};
                for (size_t c = 0; c < NX; ++c) {
                    row += damp::abs(lev.M[j](r, c)) * damp::abs(sys.B(c, 0));
                }
                s += damp::abs(sys.C(0, r)) * row;
            }
            scale[j + 1] = s;
        }
    }
    return scale;
}

/**
 * @brief @p num, or the numerator the Markov parameters give over @p den when @p num misses it
 *
 * Any realization satisfies num[k] = Σ_{j≤k} den[j]·h_{k−j}, h₀ = D, hᵢ = C·A^{i−1}·B. The sum's
 * own roundoff is about (NX+1)·eps·sₖ, with sₖ = Σ_{j≤k} |den[j]|·|h_{k−j}|ₛ the size of its terms
 * (|hᵢ|ₛ = |C|·|A|^{i−1}·|B| entrywise, |h₀|ₛ = |D|); a @p num that misses it by more than
 * 8·(NX+1)·eps·sₖ is the less accurate of the two, and the sum replaces it. Zeros of a badly scaled pencil (a Tustin realization in float) miss it; the
 * factors of a model whose poles spread over decades pass, as sₖ is large there. Markov
 * parameters past the range of T keep @p num.
 */
template<SisoModel Sys>
[[nodiscard]] constexpr damp::array<typename Sys::scalar, Sys::states + 1> markov_checked_numerator(
    const Sys&                                                sys,
    const damp::array<typename Sys::scalar, Sys::states + 1>& den,
    const damp::array<typename Sys::scalar, Sys::states + 1>& num
) {
    constexpr size_t NX = Sys::states;
    using T = Sys::scalar;
    const auto             mag = [](T v) { return damp::abs(v); };
    const auto             A_abs = mat::transform(sys.A, mag);
    const auto             C_abs = mat::transform(sys.C, mag);
    Matrix<NX, 1, T>       v = sys.B;                           // A^{i−1}·B
    Matrix<NX, 1, T>       v_size = mat::transform(sys.B, mag); // |A|^{i−1}·|B|
    damp::array<T, NX + 1> h{sys.D(0, 0)};
    damp::array<T, NX + 1> h_size{damp::abs(sys.D(0, 0))};
    for (size_t i = 1; i <= NX; ++i) {
        h[i] = (sys.C * v)(0, 0);
        h_size[i] = (C_abs * v_size)(0, 0);
        v = sys.A * v;
        v_size = A_abs * v_size;
    }
    damp::array<T, NX + 1> markov{};
    bool                   missed = false;
    for (size_t k = 0; k <= NX; ++k) {
        T size = T{0};
        for (size_t j = 0; j <= k; ++j) {
            markov[k] += den[j] * h[k - j];
            size += damp::abs(den[j]) * h_size[k - j];
        }
        const T bound = static_cast<T>(NX + 1) * T{8} * eps<T>() * size;
        if (!damp::isfinite(bound) || !damp::isfinite(markov[k])) {
            return num;
        }
        if (damp::abs(num[k] - markov[k]) > bound) {
            missed = true;
        }
    }
    return missed ? markov : num;
}

} // namespace detail

namespace detail {

/** @brief Whether every zero, every pole, and the gain of @p sys is finite: a design refuses one that is not with DesignStatus::non_finite_model. */
template<size_t Nz, size_t Np, typename T>
[[nodiscard]] constexpr bool finite_zpk(const ZPK<Nz, Np, T>& sys) {
    bool finite = damp::isfinite(sys.gain);
    for (const auto& z : sys.zeros) {
        finite = finite && damp::isfinite(z.real()) && damp::isfinite(z.imag());
    }
    for (const auto& p : sys.poles) {
        finite = finite && damp::isfinite(p.real()) && damp::isfinite(p.imag());
    }
    return finite;
}

} // namespace detail

/** @brief The Leverrier numerator's scale and the ZPK's finiteness under the designs' own detail: design::pid reads a plant's numerator against the first, and design::minreal and design::second_order_sections check a ZPK with the second. */
namespace design::detail {

using ::damp::detail::finite_zpk;
using ::damp::detail::leverrier_num_scale;

} // namespace design::detail

/**
 * @brief Holds a SISO state-space model factored into zeros, poles, and gain, with its number of finite zeros.
 *
 * Poles fill @c poles[0..NX). Finite zeros fill @c zeros[0..n_zeros).
 * Call `as_zpk<Nz>()` for a `ZPK` when you know `n_zeros` at compile time.
 *
 * @note Compare with MATLAB®'s ss2zpk, or zpk(ss_sys).
 */
template<size_t NX, typename T = double>
struct [[nodiscard]] StateSpaceZPKResult {
    damp::array<damp::complex<T>, NX> poles{};    ///< Eigenvalues of A
    damp::array<damp::complex<T>, NX> zeros{};    ///< First @ref n_zeros entries valid
    size_t                            n_zeros{0}; ///< Number of finite zeros
    T                                 gain{T{1}}; ///< Gain k of the monic factored form

    bool success{false}; ///< true if the eigen/root solves converged

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief The same model in the scalar @p U. */
    template<typename U>
    constexpr StateSpaceZPKResult<NX, U> as() const {
        return detail::convert<T, U>(*this);
    }

    /**
     * @brief Returns the model as a `ZPK` of Nz zeros, where Nz equals `n_zeros`.
     *
     * @return The `ZPK`, or an empty optional where Nz is not `n_zeros` or the factoring failed
     */
    template<size_t Nz>
    [[nodiscard]] constexpr damp::optional<ZPK<Nz, NX, T>> as_zpk() const {
        if (!success || Nz != n_zeros) {
            return damp::nullopt;
        }
        ZPK<Nz, NX, T> z{};
        z.gain = gain;
        for (size_t i = 0; i < Nz; ++i) {
            z.zeros[i] = zeros[i];
        }
        for (size_t j = 0; j < NX; ++j) {
            z.poles[j] = poles[j];
        }
        return z;
    }
};

/**
 * @brief Factors a SISO state-space model into its zeros, poles, and gain.
 *
 * - Poles: eigenvalues of @f$ A @f$
 * - Zeros: transmission_zeros, the finite zeros of the system pencil (QZ on the pencil reduced
 *   by orthogonal transformations; no polynomial is formed and D is not inverted). A D at
 *   roundoff level counts as zero, and the zeros it would put far out as infinite
 * - Gain: the leading numerator coefficient, the Markov parameter at the relative degree
 *   r = NX − n_zeros: @f$ k = D @f$ for r = 0, @f$ k = C A^{r-1} B @f$ otherwise
 *
 * The rank decisions are relative to the model scaled by powers of two, so @c n_zeros does not
 * depend on the units of time, of the input, of the output, or of the states.
 *
 * @note Compare with MATLAB®'s zpk(sys) for SISO ss.
 * @param sys SISO plant (NU = NY = 1)
 * @return The factored model, with its number of finite zeros
 */
template<SisoModel Sys>
constexpr StateSpaceZPKResult<Sys::states, typename Sys::scalar> to_zpk(const Sys& sys) {
    constexpr size_t NX = Sys::states;
    using T = Sys::scalar;
    StateSpaceZPKResult<NX, T> art{};

    if constexpr (NX == 0) {
        art.gain = sys.D(0, 0);
        art.n_zeros = 0;
        art.success = true;
        return art;
    } else {
        const auto pe = mat::compute_eigenvalues(sys.A);
        if (!pe.success) {
            return art;
        }
        art.poles = pe.values;
        const auto tz = transmission_zeros(sys);
        if (!tz.success) {
            return art;
        }
        art.zeros = tz.zeros;
        art.n_zeros = tz.n_zeros;
        const size_t relative_degree = NX - tz.n_zeros;
        if (relative_degree == 0) {
            art.gain = sys.D(0, 0);
        } else {
            Matrix<1, NX, T> row = sys.C; // C·A^(r−1)
            for (size_t k = 1; k < relative_degree; ++k) {
                row = row * sys.A;
            }
            art.gain = (row * sys.B)(0, 0);
        }
        art.success = true;
        return art;
    }
}

/**
 * @brief Converts a SISO state-space model to a transfer function of NX + 1 coefficients over NX + 1.
 *
 * Monic denominator, highest power first. The leading numerator coefficient, num[0], is @c D (zero
 * when strictly proper, so the numerator is padded with leading zeros, which to_zpk(TransferFunction)
 * refuses: to_zpk(StateSpace) is the direct route to the factors).
 *
 * The polynomials are the expanded factors of to_zpk(StateSpace): den = ∏(s − pᵢ) over the
 * eigenvalues of A, num = k·∏(s − zᵢ) over the transmission zeros, k the Markov parameter at
 * the relative degree. Expanding factors loses no digits to cancellation when the poles spread
 * over decades, which the Faddeev–LeVerrier trace recursion does (its coefficients come from
 * cancelling terms that grow like |λ_max|ᵏ). The numerator is checked against the Markov
 * parameters, num[k] = Σ_{j≤k} den[j]·h_{k−j} with h₀ = D and hᵢ = C·A^{i−1}·B: transmission
 * zeros of a badly scaled pencil (a Tustin realization in float, B ~ 1e−9 against C ~ 1e6) can
 * move by percents, and when the expanded factors miss that sum by more than its roundoff the
 * sum is the numerator. Faddeev–LeVerrier is the fallback only when the eigenvalue or zero
 * computation does not converge.
 *
 * @note Compare with MATLAB®'s ss2tf, or tf(ss_sys).
 * @see "Computation of zeros of linear multivariable systems" (Emami-Naeini & Van Dooren, 1982)
 */
template<SisoModel Sys>
[[nodiscard]] constexpr TransferFunction<Sys::states + 1, Sys::states + 1, typename Sys::scalar>
to_transfer_function(const Sys& sys) {
    constexpr size_t NX = Sys::states;
    using T = Sys::scalar;
    const StateSpaceZPKResult<NX, T> factors = to_zpk(sys);
    if (!factors.success) {
        return detail::ss_to_tf_full(sys);
    }
    damp::array<damp::complex<T>, NX + 1> num_c{}; // num_c[k] multiplies sᵏ
    damp::array<damp::complex<T>, NX + 1> den_c{};
    num_c[0] = damp::complex<T>{factors.gain, T{0}};
    den_c[0] = damp::complex<T>{T{1}, T{0}};
    for (size_t i = 0; i < factors.n_zeros; ++i) {
        detail::mul_linear(num_c, i, factors.zeros[i]);
    }
    for (size_t i = 0; i < NX; ++i) {
        detail::mul_linear(den_c, i, factors.poles[i]);
    }
    TransferFunction<NX + 1, NX + 1, T> tf{};
    for (size_t k = 0; k <= NX; ++k) {
        tf.den[k] = den_c[NX - k].real();
        tf.num[k] = (NX - k <= factors.n_zeros) ? num_c[NX - k].real() : T{0}; // right-aligned on the constant term
    }
    tf.num = detail::markov_checked_numerator(sys, tf.den, tf.num);
    return tf;
}

/**
 * @brief Converts a SISO state-space model to a transfer function, as `to_transfer_function` does.
 * @note Compare with MATLAB®'s ss2tf.
 */
template<SisoModel Sys>
[[nodiscard]] constexpr TransferFunction<Sys::states + 1, Sys::states + 1, typename Sys::scalar>
ss2tf(const Sys& sys) {
    return to_transfer_function(sys);
}

// ============================================================================
// design:: thin aliases (design-time conversion)
// ============================================================================

namespace design {

using damp::poly_roots;
using damp::ss2tf;
using damp::to_transfer_function;
using damp::to_zpk;

} // namespace design

} // namespace damp
