// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file poles.hpp
 * @brief Computes open-loop poles, damping and natural frequency, pole-zero maps, and the root locus. */

#include <cstddef>
#include <limits>
#include <vector>

#include "damp/backend.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zeros.hpp"


namespace damp {
namespace analysis {

/**
 * @brief Returns the poles of a state matrix, the eigenvalues of A.
 *
 * The eigenvalues from the Francis QR eigensolver, or nullopt when it does not converge or A has
 * a non-finite entry.
 *
 * @param A State matrix
 * @return Pole locations as complex numbers, or nullopt if the eigensolver fails
 */
template<size_t NX, typename T = double>
[[nodiscard]] constexpr damp::optional<damp::array<damp::complex<T>, NX>> poles(const Matrix<NX, NX, T>& A) {
    const auto eigen = mat::compute_eigenvalues(A);
    if (!eigen.success) {
        return damp::nullopt;
    }
    return eigen.values;
}

/**
 * @brief Holds a pole with its natural frequency, damping ratio, and time constant.
 */
template<typename T = double>
struct PoleInfo {
    damp::complex<T> location{};      ///< The pole, in the s-plane [rad/s]
    T                omega_n{};       ///< ωn = |pole| (rad/s)
    T                damping_ratio{}; ///< ζ = -Re(pole)/|pole|
    T                time_constant{}; ///< τ = -1/Re(pole) (seconds, for stable poles)
};

/**
 * @brief Computes the natural frequency, damping ratio, and time constant of each pole of A.
 *
 * Reads A as a continuous model's, its poles in the s-plane. For a discrete model's, map each pole
 * z to @f$ s = \ln(z) / T_s @f$ first.
 *
 * @param A State matrix
 * @return Array of PoleInfo with ωn, ζ, τ for each pole, or nullopt if the eigensolver fails
 *         (as @ref poles)
 */
template<size_t NX, typename T = double>
[[nodiscard]] constexpr damp::optional<damp::array<PoleInfo<T>, NX>>
damp(const Matrix<NX, NX, T>& A) {
    const auto eigen = mat::compute_eigenvalues(A);
    if (!eigen.success) {
        return damp::nullopt;
    }
    damp::array<PoleInfo<T>, NX> info{};
    for (size_t i = 0; i < NX; ++i) {
        auto p = eigen.values[i];
        T    wn = damp::abs(p);
        T    zeta = (wn > T{0}) ? -p.real() / wn : T{0};
        T    tau = (p.real() < T{0}) ? T{-1} / p.real() : std::numeric_limits<T>::max();
        info[i] = PoleInfo<T>{p, wn, zeta, tau};
    }
    return info;
}

// ============================================================================
// Pole-Zero Maps
// ============================================================================

/**
 * @brief Holds the poles and zeros of a system, for a pole-zero plot.
 *
 * Vectors, because the number of zeros depends on the data.
 *
 * @note Compare with MATLAB®'s pzmap (its data).
 */
template<typename T = double>
struct PoleZeroMap {
    std::vector<damp::complex<T>> poles; ///< Pole locations
    std::vector<damp::complex<T>> zeros; ///< Zero locations
};

namespace detail {

/**
 * @brief Append the roots of the degree-@p m polynomial c[0…m] (c[m] ≠ 0), m ≤ M
 *
 * Recurses on the compile-time companion size down to the runtime degree.
 */
template<size_t M, size_t N, typename T>
void append_poly_roots(const damp::array<T, N>& c, size_t m, std::vector<damp::complex<T>>& out) {
    if constexpr (M >= 1) {
        if (m < M) {
            append_poly_roots<M - 1>(c, m, out);
            return;
        }
        Matrix<M, M, T> companion{};
        for (size_t i = 0; i + 1 < M; ++i) {
            companion(i, i + 1) = T{1};
        }
        for (size_t j = 0; j < M; ++j) {
            companion(M - 1, j) = -c[j] / c[M];
        }
        const auto eig = mat::compute_eigenvalues(companion);
        if (!eig.success) {
            return;
        }
        for (size_t i = 0; i < M; ++i) {
            out.push_back(eig.values[i]);
        }
    }
}

} // namespace detail

/**
 * @brief Returns the roots of a polynomial, its coefficients highest power first.
 *
 * For coefficients c[0]·x^{N-1} + … + c[N-2]·x + c[N-1], returns the roots as the
 * eigenvalues of the companion matrix. Leading zero coefficients (fixed-size
 * padding, e.g. a TF numerator of lower degree than its array) are dropped, so
 * a degree-m polynomial yields m roots. An all-zero polynomial, or an eigensolver
 * that does not converge, yields no roots.
 */
template<size_t N, typename T>
[[nodiscard]] std::vector<damp::complex<T>> poly_roots(const damp::array<T, N>& c) {
    std::vector<damp::complex<T>> out;
    if constexpr (N >= 2) {
        damp::array<T, N> a{}; // a[k] multiplies x^k
        for (size_t k = 0; k < N; ++k) {
            a[k] = c[N - 1 - k];
        }
        size_t m = N - 1; // effective degree: highest nonzero coefficient
        while (m > 0 && a[m] == T{0}) {
            --m;
        }
        out.reserve(m);
        detail::append_poly_roots<N - 1>(a, m, out);
    }
    return out;
}

/**
 * @brief Returns the poles and zeros of a SISO transfer function.
 *
 * Poles are the roots of the denominator, zeros the roots of the numerator.
 *
 * @note Compare with MATLAB®'s pzmap(tf).
 */
template<size_t Nnum, size_t Nden, typename T>
[[nodiscard]] PoleZeroMap<T> pzmap(const TransferFunction<Nnum, Nden, T>& tf) {
    return {poly_roots(tf.den), poly_roots(tf.num)};
}

/**
 * @brief Returns the poles of a state matrix, the eigenvalues of A, with no zeros.
 *
 * `pzmap(sys)` on a `StateSpace` adds the transmission zeros. No poles when the eigensolver fails.
 */
template<size_t NX, typename T>
[[nodiscard]] PoleZeroMap<T> pzmap(const Matrix<NX, NX, T>& A) {
    PoleZeroMap<T> r;
    const auto     eig = mat::compute_eigenvalues(A);
    if (!eig.success) {
        return r;
    }
    r.poles.reserve(NX);
    for (size_t i = 0; i < NX; ++i) {
        r.poles.push_back(eig.values[i]);
    }
    return r;
}

/**
 * @brief Returns the poles and transmission zeros of a state-space model.
 *
 * Any number of inputs and outputs. The poles are the eigenvalues of A, and the zeros are
 * `transmission_zeros(sys)`, none when it fails.
 *
 * @note Compare with MATLAB®'s pzmap(sys).
 */
template<StateSpaceModel Sys>
[[nodiscard]] PoleZeroMap<typename Sys::scalar> pzmap(const Sys& sys) {
    using T = Sys::scalar;
    PoleZeroMap<T> r = pzmap(sys.A);
    const auto     z = transmission_zeros(sys);
    if (z.success) {
        r.zeros.assign(z.zeros.begin(), z.zeros.begin() + static_cast<std::ptrdiff_t>(z.n_zeros));
    }
    return r;
}

// ============================================================================
// Root locus (SISO closed-loop poles vs gain)
// ============================================================================

/**
 * @brief Holds a root locus: the closed-loop poles at each gain of a grid.
 *
 * For unity negative feedback with scalar gain @f$ k @f$, the closed-loop
 * state matrix of a SISO plant @f$(A,B,C,D)@f$ is
 * @f[
 *   A_{\mathrm{cl}}(k) = A - \frac{k}{1 + k D}\, B C
 * @f]
 * (the usual @f$ A - kBC @f$ when @f$ D = 0 @f$). Each sample stores the
 * eigenvalues of @f$ A_{\mathrm{cl}}(k) @f$, ordered for continuity along the
 * gain grid by nearest-neighbor matching to the previous sample.
 *
 * @note Compare with MATLAB®'s rlocus / rlocusplot (minimal gain-grid form;
 *       no adaptive branch tracking beyond nearest-neighbor reordering).
 */
template<typename T = double>
struct [[nodiscard]] RootLocusResult {
    std::vector<T>                             gains;           ///< Gain samples k
    std::vector<std::vector<damp::complex<T>>> poles;           ///< poles[i] = closed-loop poles at gains[i]
    std::vector<damp::complex<T>>              open_loop_poles; ///< Eigenvalues of A (k = 0)
    std::vector<damp::complex<T>>              open_loop_zeros; ///< Open-loop zeros: numerator roots (TF) or transmission zeros (SS)
};

namespace detail {

/**
 * @brief Reorder @p curr so each entry is nearest (in C) to the matching @p prev entry
 *
 * Greedy sequential matching; good enough for smooth gain grids on modest NX.
 */
template<typename T>
[[nodiscard]] std::vector<damp::complex<T>> match_pole_order(
    const std::vector<damp::complex<T>>& prev,
    std::vector<damp::complex<T>>        curr
) {
    if (prev.size() != curr.size() || prev.empty()) {
        return curr;
    }
    std::vector<damp::complex<T>> ordered(curr.size());
    std::vector<bool>             used(curr.size(), false);
    for (size_t i = 0; i < prev.size(); ++i) {
        size_t best = 0;
        T      best_d = std::numeric_limits<T>::max();
        for (size_t j = 0; j < curr.size(); ++j) {
            if (used[j]) {
                continue;
            }
            const T d = damp::abs(curr[j] - prev[i]);
            if (d < best_d) {
                best_d = d;
                best = j;
            }
        }
        used[best] = true;
        ordered[i] = curr[best];
    }
    return ordered;
}

/**
 * @brief The closed-loop A of the SISO plant @p sys under u = −k y, A − k/(1 + kD)·B C, or nullopt where 1 + kD is lost to
 *        round-off: a closed-loop pole at infinity, from the direct feedthrough
 */
template<SisoModel Sys>
[[nodiscard]] constexpr damp::optional<Matrix<Sys::states, Sys::states, typename Sys::scalar>> closed_loop_a(const Sys& sys, typename Sys::scalar k) {
    constexpr size_t NX = Sys::states;
    using T = Sys::scalar;
    const T d = sys.D(0, 0);
    // 1 + k·D is dimensionless: "zero" means lost to round-off in that sum.
    const T den = T{1} + k * d;
    if (!(damp::abs(den) > T{4} * eps<T>() * (T{1} + damp::abs(k * d)))) {
        return damp::nullopt;
    }
    const T scale = k / den;
    // A_cl = A - scale * B * C  (outer product B C is NX×NX)
    Matrix<NX, NX, T> A_cl = sys.A;
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NX; ++j) {
            A_cl(i, j) = A_cl(i, j) - scale * sys.B(i, 0) * sys.C(0, j);
        }
    }
    return A_cl;
}

} // namespace detail

/**
 * @brief Computes the root locus of a SISO state-space plant: its closed-loop poles at each gain of a grid.
 *
 * Samples the closed-loop poles of the negative feedback @f$ u = -k y @f$ at each
 * gain in @p gains. Points where @f$ |1 + k D| @f$ is near zero (infinite
 * closed-loop pole from direct feedthrough) are skipped.
 *
 * @param sys   SISO plant (continuous or discrete; same A_cl formula)
 * @param gains Gain samples (typically non-negative, increasing)
 * @return RootLocusResult with per-gain pole vectors and open-loop poles
 *
 * @note Compare with MATLAB®'s r = rlocus(sys, k).
 */
template<SisoModel Sys>
RootLocusResult<typename Sys::scalar> rlocus(
    const Sys&                               sys,
    const std::vector<typename Sys::scalar>& gains
) {
    using T = Sys::scalar;
    RootLocusResult<T> result;
    result.gains.reserve(gains.size());
    result.poles.reserve(gains.size());

    // Open-loop poles
    {
        const auto eig = mat::compute_eigenvalues(sys.A);
        if (eig.success) {
            result.open_loop_poles.assign(eig.values.begin(), eig.values.end());
        }
        const auto z = transmission_zeros(sys);
        if (z.success) {
            result.open_loop_zeros.assign(z.zeros.begin(), z.zeros.begin() + static_cast<std::ptrdiff_t>(z.n_zeros));
        }
    }

    std::vector<damp::complex<T>> prev;
    for (const T k : gains) {
        const auto A_cl = detail::closed_loop_a(sys, k);
        if (!A_cl) {
            continue; // direct-feedthrough singularity
        }
        const auto p = poles(*A_cl);
        if (!p) {
            continue;
        }
        std::vector<damp::complex<T>> poles_k(p->begin(), p->end());
        if (!prev.empty()) {
            poles_k = detail::match_pole_order(prev, damp::move(poles_k));
        }
        prev = poles_k;
        result.gains.push_back(k);
        result.poles.push_back(damp::move(poles_k));
    }

    return result;
}

/**
 * @brief Computes the root locus of a SISO transfer function: its closed-loop poles at each gain of a grid.
 *
 * Realizes the transfer function in companion form and takes the state-space path.
 * Open-loop zeros are filled from the numerator roots. Returns an empty
 * result (zeros still filled when possible) if companion realization fails
 * (zero leading denominator coefficient).
 *
 * @note Compare with MATLAB®'s r = rlocus(sys, k).
 */
template<size_t Nnum, size_t Nden, typename T>
RootLocusResult<T> rlocus(
    const TransferFunction<Nnum, Nden, T>& tf,
    const std::vector<T>&                  gains
) {
    RootLocusResult<T> result;
    result.open_loop_zeros = poly_roots(tf.num);
    const auto ss = tf.to_state_space();
    if (!ss) {
        return result;
    }
    auto ss_rl = rlocus(*ss, gains);
    result.gains = damp::move(ss_rl.gains);
    result.poles = damp::move(ss_rl.poles);
    result.open_loop_poles = damp::move(ss_rl.open_loop_poles);
    return result;
}

} // namespace analysis
} // namespace damp
