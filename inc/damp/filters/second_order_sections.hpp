// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file second_order_sections.hpp
 * @brief Factors a transfer function or a ZPK in z into second-order sections for BiquadCascade:
 *        design::second_order_sections
 */

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/filters/biquad.hpp" // IWYU pragma: export
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix_traits.hpp" // eps
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zpk.hpp"

namespace damp {
namespace design {

namespace detail {

/** @brief One section's roots: none, one real root, or a pair (complex conjugate, or two reals). */
template<typename T>
struct SectionRoots {
    damp::array<damp::complex<T>, 2> r{};  ///< The roots, r[0 .. n)
    size_t                           n{0}; ///< 0, 1, or 2
};

/** @brief Up to M finite roots of a polynomial and its first nonzero coefficient. */
template<size_t M, typename T>
struct FiniteRoots {
    damp::array<damp::complex<T>, M> roots{};  ///< roots[0 .. count)
    size_t                           count{0}; ///< The degree once the leading zeros are dropped
    T                                lead{0};  ///< First nonzero coefficient; 0 for the zero polynomial

    bool success{true}; ///< The eigenvalue solve converged
};

/**
 * @brief Roots of @p c (highest power first), its leading exact zeros dropped: in z they are roots
 *        at infinity, which a section realizes as a delay.
 */
template<size_t N, typename T>
    requires(N >= 1)
[[nodiscard]] constexpr FiniteRoots<N - 1, T> finite_roots(const damp::array<T, N>& c) {
    FiniteRoots<N - 1, T> out{};
    if (c[0] != T{0}) {
        const auto r = poly_roots(c);
        out.roots = r.roots;
        out.count = N - 1;
        out.lead = c[0];
        out.success = r.success;
    } else if constexpr (N > 1) {
        damp::array<T, N - 1> tail{};
        for (size_t i = 0; i + 1 < N; ++i) {
            tail[i] = c[i + 1];
        }
        const auto inner = finite_roots(tail);
        for (size_t i = 0; i < inner.count; ++i) {
            out.roots[i] = inner.roots[i];
        }
        out.count = inner.count;
        out.lead = inner.lead;
        out.success = inner.success;
    }
    return out;
}

/** @brief Roots grouped into sections' worth: conjugate pairs, then reals two by two. */
template<size_t M, typename T>
struct RootGroups {
    damp::array<SectionRoots<T>, M> g{};      ///< g[0 .. count)
    size_t                          count{0}; ///< Number of groups

    bool success{true}; ///< Every complex root found its conjugate
};

/** @brief The unused root of r[0 .. n) in the lower half plane closest to the conjugate of r[i], or M if there is none. */
template<size_t M, typename T>
[[nodiscard]] constexpr size_t nearest_conjugate(const damp::array<damp::complex<T>, M>& r, size_t n, const damp::array<bool, M>& used, size_t i) {
    size_t best = M;
    T      best_d{0};
    for (size_t j = 0; j < n; ++j) {
        if (used[j] || !(r[j].imag() < T{0})) {
            continue;
        }
        const T d = damp::abs(r[j] - damp::conj(r[i]));
        if (best == M || d < best_d) {
            best = j;
            best_d = d;
        }
    }
    return best;
}

/** @brief Sorts v[0 .. n) by absolute value, largest first (an insertion sort: equal values keep their order). */
template<size_t M, typename T>
constexpr void sort_by_magnitude(damp::array<T, M>& v, size_t n) {
    for (size_t i = 1; i < n; ++i) {
        const T x = v[i];
        size_t  j = i;
        while (j > 0 && damp::abs(v[j - 1]) < damp::abs(x)) {
            v[j] = v[j - 1];
            --j;
        }
        v[j] = x;
    }
}

/**
 * @brief Group @p n roots as zp2sos does: each complex root with its conjugate, and the real roots
 *        two by two, each with the one closest to it in absolute value.
 *
 * A root is real when |Im r| ≤ 100·ε·|r| (MATLAB®'s cplxpair tolerance). An odd real root is
 * left alone, the smallest in absolute value.
 */
template<size_t M, typename T>
[[nodiscard]] constexpr RootGroups<M, T> group_roots(const damp::array<damp::complex<T>, M>& r, size_t n) {
    RootGroups<M, T>     out{};
    damp::array<bool, M> used{};
    damp::array<T, M>    reals{};
    size_t               nr = 0;
    for (size_t i = 0; i < n; ++i) {
        if (damp::abs(r[i].imag()) <= T{100} * eps<T>() * damp::abs(r[i])) {
            reals[nr++] = r[i].real();
            used[i] = true;
        }
    }
    for (size_t i = 0; i < n; ++i) {
        if (used[i] || r[i].imag() < T{0}) {
            continue;
        }
        const size_t best = nearest_conjugate(r, n, used, i);
        if (best == M) {
            out.success = false;
            return out;
        }
        used[i] = true;
        used[best] = true;
        const T re = (r[i].real() + r[best].real()) / T{2};
        const T im = (r[i].imag() - r[best].imag()) / T{2};
        out.g[out.count++] = SectionRoots<T>{{damp::complex<T>{re, im}, damp::complex<T>{re, -im}}, 2};
    }
    for (size_t i = 0; i < n; ++i) {
        if (!used[i]) {
            out.success = false;
            return out;
        }
    }
    if constexpr (M >= 2) { // one root has nothing to sort or pair
        sort_by_magnitude(reals, nr);
        for (size_t i = 0; i + 1 < nr; i += 2) {
            out.g[out.count++] = SectionRoots<T>{{damp::complex<T>{reals[i], T{0}}, damp::complex<T>{reals[i + 1], T{0}}}, 2};
        }
    }
    if (nr % 2 == 1) {
        out.g[out.count++] = SectionRoots<T>{{damp::complex<T>{reals[nr - 1], T{0}}, damp::complex<T>{}}, 1};
    }
    return out;
}

/** @brief Distance of a group's roots from the unit circle: min |1 − |r||. */
template<typename T>
[[nodiscard]] constexpr T circle_distance(const SectionRoots<T>& s) {
    T d = damp::abs(T{1} - damp::abs(s.r[0]));
    if (s.n == 2) {
        const T d1 = damp::abs(T{1} - damp::abs(s.r[1]));
        d = (d1 < d) ? d1 : d;
    }
    return d;
}

/** @brief Closest distance between a root of @p a and a root of @p b. */
template<typename T>
[[nodiscard]] constexpr T group_distance(const SectionRoots<T>& a, const SectionRoots<T>& b) {
    T    d{0};
    bool first = true;
    for (size_t i = 0; i < a.n; ++i) {
        for (size_t j = 0; j < b.n; ++j) {
            const T dij = damp::abs(a.r[i] - b.r[j]);
            if (first || dij < d) {
                d = dij;
                first = false;
            }
        }
    }
    return d;
}

/** @brief The monic polynomial in z of a group's roots, highest power first: {1, c₁, c₂}. */
template<typename T>
[[nodiscard]] constexpr damp::array<T, 3> monic(const SectionRoots<T>& s) {
    damp::array<T, 3> c{T{1}, T{0}, T{0}};
    if (s.n == 1) {
        c[1] = -s.r[0].real();
    } else if (s.n == 2) {
        c[1] = -(s.r[0] + s.r[1]).real();
        c[2] = (s.r[0] * s.r[1]).real();
    }
    return c;
}

/**
 * @brief The section Π(z − qᵢ)/Π(z − pⱼ) in z⁻¹: a section with fewer zeros than poles carries the
 *        difference as a delay, b = {0, …}.
 */
template<typename T>
constexpr BiquadResult<T> section_of(const SectionRoots<T>& poles, const SectionRoots<T>& zeros, T Ts) {
    const auto        a = monic(poles);
    const auto        q = monic(zeros);
    damp::array<T, 3> b{};
    const size_t      shift = poles.n - zeros.n;
    for (size_t i = 0; i <= zeros.n; ++i) {
        b[i + shift] = q[i];
    }
    return BiquadResult<T>{.b0 = b[0], .b1 = b[1], .b2 = b[2], .a1 = a[1], .a2 = a[2], .Ts = Ts};
}

/** @brief The indices of the groups g[0 .. n), closest to the unit circle first (an insertion sort: ties keep their order). */
template<size_t M, typename T>
[[nodiscard]] constexpr damp::array<size_t, M> circle_order(const RootGroups<M, T>& groups, size_t n) {
    damp::array<size_t, M> order{};
    if constexpr (M > 1) { // one group has nothing to sort
        for (size_t i = 0; i < n; ++i) {
            size_t j = i;
            while (j > 0 && circle_distance(groups.g[i]) < circle_distance(groups.g[order[j - 1]])) {
                order[j] = order[j - 1];
                --j;
            }
            order[j] = i;
        }
    }
    return order;
}

/** @brief How many of the groups g[0 .. n) are pairs. */
template<size_t M, typename T>
[[nodiscard]] constexpr size_t pair_count(const RootGroups<M, T>& groups, size_t n) {
    size_t pairs = 0;
    for (size_t i = 0; i < n; ++i) {
        if (groups.g[i].n == 2) {
            ++pairs;
        }
    }
    return pairs;
}

/**
 * @brief The zero group not yet taken closest to the pole group @p p, with no more roots than it (a
 *        pair where @p needs_pair), or MZ if there is none
 */
template<size_t MZ, typename T>
[[nodiscard]] constexpr size_t nearest_zeros(
    const RootGroups<MZ, T>&     zeros,
    size_t                       n,
    const damp::array<bool, MZ>& taken,
    const SectionRoots<T>&       p,
    bool                         needs_pair
) {
    size_t best = MZ;
    T      best_d{0};
    for (size_t j = 0; j < n; ++j) {
        const auto& q = zeros.g[j];
        if (taken[j] || q.n > p.n || (needs_pair && q.n != 2)) {
            continue;
        }
        const T d = group_distance(q, p);
        if (best == MZ || d < best_d) {
            best = j;
            best_d = d;
        }
    }
    return best;
}

/**
 * @brief Pair zeros with poles and order the sections as zp2sos does by default ('up', scale 'none').
 *
 * The poles closest to the unit circle take the zeros closest to them first; the sections run
 * from the poles farthest from the unit circle to the closest, and the gain is in the first.
 */
template<size_t NS, size_t MZ, size_t MP, typename T>
constexpr SecondOrderSectionsResult<NS, T> sections_from_roots(
    const damp::array<damp::complex<T>, MZ>& zeros,
    size_t                                   nz,
    const damp::array<damp::complex<T>, MP>& poles,
    size_t                                   np,
    T                                        gain,
    T                                        Ts
) {
    using Result = SecondOrderSectionsResult<NS, T>;
    if (nz > np || !damp::isfinite(gain)) { // more zeros than poles: not causal in z
        return refused<Result>(DesignStatus::invalid_parameter);
    }
    const auto zg = group_roots(zeros, nz);
    const auto pg = group_roots(poles, np);
    if (!zg.success || !pg.success) {
        return refused<Result>(DesignStatus::not_converged);
    }

    const size_t n_zg = (zg.count < MZ) ? zg.count : MZ;
    const size_t n_pg = (pg.count < MP) ? pg.count : MP;

    const auto order = circle_order(pg, n_pg); // pole groups, closest to the unit circle first
    size_t     z_pairs = pair_count(zg, n_zg); // zero pairs and pole pairs not yet placed: a zero pair needs a pole pair
    size_t     p_pairs = pair_count(pg, n_pg);

    Result                out{.Ts = Ts};
    damp::array<bool, MZ> taken{};
    for (size_t k = 0; k < n_pg; ++k) {
        const auto&     p = pg.g[order[k]];
        const bool      needs_pair = (p.n == 2) && (z_pairs > 0) && (z_pairs >= p_pairs);
        const size_t    best = nearest_zeros(zg, n_zg, taken, p, needs_pair);
        SectionRoots<T> q{};
        if (best != MZ) {
            taken[best] = true;
            q = zg.g[best];
            z_pairs -= (q.n == 2) ? 1 : 0;
        }
        p_pairs -= (p.n == 2) ? 1 : 0;
        out.sections[n_pg - 1 - k] = section_of(p, q, Ts);
    }
    for (size_t j = 0; j < n_zg; ++j) {
        if (!taken[j]) {
            return refused<Result>(DesignStatus::invalid_parameter);
        }
    }
    for (size_t k = n_pg; k < NS; ++k) {
        out.sections[k] = BiquadResult<T>{.b0 = T{1}, .Ts = Ts};
    }
    out.sections[0].b0 *= gain;
    out.sections[0].b1 *= gain;
    out.sections[0].b2 *= gain;
    out.sections[0].b_dc *= gain; // the numerator at z = 1 the filter runs on, with its taps
    return set_status(out, DesignStatus::ok);
}

} // namespace detail

/**
 * @brief Factors a transfer function in z into sections, which BiquadCascade runs.
 *
 * Factors a discrete filter of any order into second-order sections (SOS), which run it accurately in float.
 * Use it for a filter you have as coefficients in z, from MATLAB®, SciPy, or a filter tool. A filter of order 3 or
 * more that runs as one difference equation loses accuracy as its poles crowd near z = 1, because the
 * rounding of the coefficients moves the poles by much more than the rounding itself. A cascade keeps
 * each pole pair in two coefficients of its own, which the rounding moves little.
 *
 * The transfer function is in z. Discretize a model in s first, or convert one of first or second order
 * with `design::to_coeffs`. A numerator of lower degree than the denominator is a delay, and the sections
 * with fewer zeros than poles carry it: a section with two poles and no zero has b = {0, 0, 1}. Leading
 * coefficients that are exactly 0 lower the degree of a polynomial.
 *
 * @code
 * constexpr double kTs = 1e-3;
 *
 * // [b, a] = ellip(4, 0.5, 40, 0.1) in MATLAB® or SciPy: an elliptic low-pass at 50 Hz, 40 dB down above it
 * constexpr TransferFunction<5, 5> kEllip{
 *     .num = {0.01196187489325914, -0.03146443376776552, 0.04266176992658215, -0.03146443376776552, 0.01196187489325914},
 *     .den = {1.0, -3.5322204076143677, 4.786936473809313, -2.941562293596817, 0.6907195498426387},
 * };
 * constexpr auto kSos = design::second_order_sections(kEllip, kTs); // 2 sections
 * static constinit Law<kSos, float> ellip;                           // each tick: y = ellip.step(x);
 *
 * // A fractional delay of 4.6 samples, an all-pass of order 5: 3 sections
 * constexpr auto kDelay = fractional_delay<5>(4.6e-3, kTs);
 * constexpr auto kLine = design::second_order_sections(*kDelay, kTs);
 * static constinit Law<kLine, float> line; // each tick: y = line.step(x);
 * @endcode
 *
 * @param tf The transfer function in z, highest power first, of order 1 or more. Its numerator has no more
 *           coefficients than its denominator.
 * @param Ts The sample time [s] that the transfer function is for, finite and positive.
 * @return The sections, one for each two poles, and their sample time (@ref SecondOrderSectionsResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `non_finite_model`: a coefficient is not finite.
 * - `invalid_parameter`: the denominator is 0, or the numerator is of higher degree than the denominator
 *   (not causal).
 * - `not_converged`: the search for the roots failed, or a complex root has no conjugate.
 *
 * @par Algorithm
 * The pairing and the order are the defaults of MATLAB®'s `zp2sos`. The poles closest to the unit circle
 * take the zeros closest to them. The sections run from the poles farthest from the unit circle to the
 * closest, and the first one holds the overall gain.
 *
 * @note Compare with MATLAB®'s `tf2sos`. `matlab::tf2sos` takes MATLAB®'s vectors in powers of 1/z.
 * @see "Discrete-Time Signal Processing" (Oppenheim & Schafer, 3rd ed., 2010), §6.3.2 (cascade form)
 */
template<size_t Nnum, size_t Nden, typename T>
    requires(Nnum >= 1 && Nnum <= Nden && Nden >= 2)
constexpr SecondOrderSectionsResult<Nden / 2, T> second_order_sections(const TransferFunction<Nnum, Nden, T>& tf, damp::type_identity_t<T> Ts) {
    constexpr size_t NS = Nden / 2;
    using Result = SecondOrderSectionsResult<NS, T>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    if (!detail::all_finite(tf.num) || !detail::all_finite(tf.den)) {
        return detail::refused<Result>(DesignStatus::non_finite_model);
    }
    const auto zr = detail::finite_roots(tf.num);
    const auto pr = detail::finite_roots(tf.den);
    if (pr.lead == T{0}) {
        return detail::refused<Result>(DesignStatus::invalid_parameter);
    }
    if (!zr.success || !pr.success) {
        return detail::refused<Result>(DesignStatus::not_converged);
    }
    return detail::sections_from_roots<NS>(zr.roots, zr.count, pr.roots, pr.count, zr.lead / pr.lead, Ts);
}

/**
 * @brief Factors a discrete filter given by its zeros, poles, and gain into sections, which BiquadCascade
 *        runs.
 *
 * The filter is @f$H(z) = k \prod_i (z - z_i) / \prod_j (z - p_j)@f$, with its roots given, so there is
 * none to search for. Fewer zeros than poles is a delay, and a bad `Ts` is refused, as in the form above.
 *
 * @param sys The zeros, the poles, and the gain in z, with one pole or more and no more zeros than poles.
 * @param Ts The sample time [s] that the zeros and poles are for, finite and positive.
 * @return The sections, one for each two poles, and their sample time (@ref SecondOrderSectionsResult).
 *
 * @par Errors
 * - `invalid_sample_time`: `Ts` is not finite and positive.
 * - `non_finite_model`: a zero, a pole, or the gain is not finite.
 * - `not_converged`: a complex root has no conjugate.
 *
 * @note Compare with MATLAB®'s `zp2sos(z, p, k)`.
 */
template<size_t Nz, size_t Np, typename T>
    requires(Nz <= Np && Np >= 1)
constexpr SecondOrderSectionsResult<(Np + 1) / 2, T> second_order_sections(const ZPK<Nz, Np, T>& sys, damp::type_identity_t<T> Ts) {
    constexpr size_t NS = (Np + 1) / 2;
    using Result = SecondOrderSectionsResult<NS, T>;
    if (!damp::finite_positive(Ts)) {
        return detail::refused<Result>(DesignStatus::invalid_sample_time);
    }
    if (!detail::finite_zpk(sys)) {
        return detail::refused<Result>(DesignStatus::non_finite_model);
    }
    return detail::sections_from_roots<NS>(sys.zeros, Nz, sys.poles, Np, sys.gain, Ts);
}

} // namespace design
} // namespace damp
