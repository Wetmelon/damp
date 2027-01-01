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
#include "damp/filters/detail/second_order_sections_design.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/systems/zpk.hpp"

namespace damp {
namespace design {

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
