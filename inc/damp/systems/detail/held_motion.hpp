// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file held_motion.hpp
 * @brief A plant's motion over one period with its inputs held (held_motion): A_d, B_d, and G_d from
 *        one series, which the cost's and the noise's integral over a period shares (exp_series)
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp::detail {

/**
 * @brief The terms past the first after which the series of e^{Fh} − I, and of the integral of a
 *        weight along e^{Fτ} (van_loan), is converged to ε/2, whatever F, the weight, and the held
 *        inputs of @p n states
 *
 * With ‖F‖h ≤ ½ term k of the integral W(h) of a weight S is at most ‖Sh‖/(k + 1)!, so what follows
 * term K is under 1.1·‖Sh‖/(K + 2)!, and ‖W(h)‖ is at least (3 − e)·‖Sh‖: the series cut at K is off
 * by less than 4/(K + 2)! of ‖W(h)‖. K is the first count that puts that under ε/2: 10 in float, 17 in
 * double. The terms of e^{Fh} − I, at most ‖Fh‖/(2ᵏ(k + 1)!), fall faster.
 *
 * That holds for ‖W‖, not for each entry: the far end of a chain of n integrators, with the noise on the
 * other end, has its first term at m = 2(n − 1). Each term after it is at most 1/(k + 1) of the one
 * before, so the count goes on from there to 4·(m + 1)!/(K + 2)! under ε/2: 16 in float at n = 6.
 */
template<typename T>
[[nodiscard]] constexpr int series_terms(size_t n = 1) {
    int terms = 2 * static_cast<int>(n - 1);
    T   bound = T{4} / static_cast<T>(terms + 2); // 4·(m + 1)!/(terms + 2)!
    while (bound > eps<T>() * T{0.5}) {
        ++terms;
        bound /= static_cast<T>(terms + 2);
    }
    return terms;
}

/**
 * @brief True when adding @p term again would leave every entry of @p sum as it is: |termᵢⱼ| ≤ ¼ε·|sumᵢⱼ|
 *
 * Entry by entry, not by norm: at a short period a chain of integrators has entries many orders of
 * magnitude apart (Ts⁵/20 beside Ts in the noise of three), and a test on the norm would stop before
 * the small ones have a term at all.
 */
template<size_t R, size_t C, typename T>
[[nodiscard]] constexpr bool series_settled(const Matrix<R, C, T>& term, const Matrix<R, C, T>& sum) {
    const T* const tp = term.data();
    const T* const sp = sum.data();
    for (size_t i = 0; i < R * C; ++i) {
        if (!(damp::abs(tp[i]) <= damp::abs(sp[i]) * (eps<T>() * T{0.25}))) {
            return false;
        }
    }
    return true;
}

/**
 * @brief [e^{Ah} − I, ∫₀^h e^{Aτ}dτ·B] from @p Fh = [A, B]·h with ‖A‖h ≤ ½, by its Taylor series
 *
 * The rows of e^{[A B; 0 0]h} − I that are not 0, B any number of held inputs, or none. Term k is
 * Ah/(k + 1) times the one before. The sum ends at the first term too small to change an entry
 * (series_settled), and by series_terms() at the latest.
 */
template<size_t NX, size_t N, typename T>
constexpr Matrix<NX, N, T> exp_series(const Matrix<NX, N, T>& Fh) {
    const Matrix<NX, NX, T> Ah = mat::block<NX, NX>(Fh, 0, 0);
    Matrix<NX, N, T>        Y = Fh;
    Matrix<NX, N, T>        dY = Fh;
    constexpr int           kTerms = series_terms<T>(NX);
    for (int k = 1; k <= kTerms; ++k) {
        dY = (Ah * dY) * (T{1} / static_cast<T>(k + 1));
        Y = Y + dY;
        if (series_settled(dY, Y)) {
            break;
        }
    }
    return Y;
}

/**
 * @brief The motion [A_d, B_d] of ẋ = A·x + B·u over one period with u held, from @p F = [A, B]·Ts;
 *        G's columns go beside B's
 *
 * @f$ A_d = e^{A T_s} @f$ and @f$ B_d = \int_0^{T_s} e^{A\tau} d\tau\, B @f$. The series of
 * @f$ Y = [e^{Ah} - I,\; \int_0^h e^{A\tau} d\tau\, B] @f$ (exp_series) at @f$ h = T_s/2^s @f$ with
 * @f$ \|A\|_F h \le 1/2 @f$, then doubled s times:
 * @f[
 *   Y \leftarrow 2Y + Y_A Y, \quad Y_A = e^{Ah} - I.
 * @f]
 * B does not enter the step: each input's column is linear in it.
 *
 * Every product is of entries that keep their own size, so states and inputs in units far apart
 * cost no digits. The Padé approximant of mat::expm solves one linear system for the whole
 * matrix, and an entry far below the others loses the digits between them.
 *
 * The doubling runs on @f$ e^{Ah} - I @f$, which holds a slow mode to its own relative precision where a
 * fast one makes h short. It holds a mode that has died out only to ε, so there @f$ e^{Ah} @f$ is held
 * itself, as undiscretize reads its logarithm:
 * - once @f$ \|e^{Ah}\| < 1/2 @f$, every mode is dying out, and the doubling squares @f$ e^{Ah} @f$;
 * - the modes of a triangular A are its diagonal's, each e^{aᵢᵢTs}, whatever the others do.
 *
 * Limits: a fast mode and a slow one in the same states cost up to about @f$ \varepsilon\|A\|T_s @f$ of the
 * slow one's rate.
 *
 * @return [A_d, B_d], or damp::nullopt on an entry that is not finite, or an unstable mode that overflows over
 *         the period
 * @see "Nineteen Dubious Ways to Compute the Exponential of a Matrix, Twenty-Five Years Later"
 *      (Moler & Van Loan, 2003), §3 (the series, scaling and squaring)
 * @see "Computing Integrals Involving the Matrix Exponential" (Van Loan, 1978) (the held input's column)
 */
template<size_t NX, size_t N, typename T>
[[nodiscard]] constexpr damp::optional<Matrix<NX, N, T>> held_motion(const Matrix<NX, N, T>& F) {
    const Matrix<NX, NX, T> A = mat::block<NX, NX>(F, 0, 0);
    T                       a = A.norm();
    if (!damp::isfinite(a)) {
        return damp::nullopt;
    }
    Matrix<NX, N, T> Fh = F;
    int              s = 0;
    for (; a > T{0.5}; a *= T{0.5}) { // a is finite: max_exponent + 1 halvings at most
        Fh = Fh * T{0.5};
        ++s;
    }
    Matrix<NX, N, T> Y = exp_series(Fh);
    const auto       with_identity = [&Y] {
        Matrix<NX, NX, T> Phi = mat::block<NX, NX>(Y, 0, 0);
        for (size_t i = 0; i < NX; ++i) {
            Phi(i, i) += T{1};
        }
        return Phi;
    };
    bool decayed = false; // Y_A is e^{Ah} itself
    for (int k = 0; k < s; ++k) {
        if (!decayed) {
            const Matrix<NX, NX, T> Phi = with_identity();
            if (mat::infinity_norm(Phi) < T{0.5}) {
                mat::block<NX, NX>(Y, 0, 0) = Phi;
                decayed = true;
            }
        }
        const Matrix<NX, NX, T> YA = mat::block<NX, NX>(Y, 0, 0);
        const Matrix<NX, N, T>  P = YA * Y;
        for (size_t i = 0; i < NX; ++i) {
            for (size_t j = 0; j < N; ++j) {
                const T kept = !decayed ? T{2} * Y(i, j) : ((j < NX) ? T{0} : Y(i, j));
                Y(i, j) = kept + P(i, j);
            }
        }
    }
    if (!decayed) {
        mat::block<NX, NX>(Y, 0, 0) = with_identity();
    }
    if (mat::detail::expm_triangle(A) != mat::detail::ExpmTriangle::none) {
        for (size_t i = 0; i < NX; ++i) {
            Y(i, i) = damp::exp(A(i, i));
        }
    }
    if (!mat::all_of(Y, [](T v) { return damp::isfinite(v); })) {
        return damp::nullopt;
    }
    return Y;
}

} // namespace damp::detail
