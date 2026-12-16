// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file lpf_sil.cpp
 * @brief Low-pass filter — host check of the deployed float filters: −3 dB at fc on both, the first order's step
 *
 * Runs the header's two designs in float, as the sketch deploys them: a sine at fc through each,
 * its amplitude read off the last periods, and a unit step through the first order (the sketch's).
 */

#include "damp/control.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "lpf_filter.hpp"

using namespace damp;
using namespace damp::examples_lpf;

static constinit LowPass lpf{coeffs1.as<float>()};  // the sketch's filter
static constinit LowPass lpf2{coeffs2.as<float>()}; // the second-order Butterworth

namespace {

/**
 * @brief The gain of @p filter at fc: a sine at fc for 1 s, its output's amplitude over the last
 *        half second (whole periods), from the sine and cosine sums of that one frequency
 */
template<typename Filter>
[[nodiscard]] double gain_at_fc(Filter& filter) {
    constexpr int    n = static_cast<int>((1.0 / Ts) + 0.5); // 1 s: the transients die in 0.1 s
    constexpr double w = 2.0 * numbers::pi_v<double> * fc;
    double           s = 0.0;
    double           c = 0.0;
    int              m = 0;
    for (int k = 0; k < n; ++k) {
        const double t = static_cast<double>(k) * Ts;
        const double y = static_cast<double>(filter.step(static_cast<float>(damp::sin(w * t))));
        if (k >= n / 2) {
            s += y * damp::sin(w * t);
            c += y * damp::cos(w * t);
            ++m;
        }
    }
    return 2.0 * damp::sqrt((s * s) + (c * c)) / static_cast<double>(m);
}

} // namespace

int main() {
    fmt::print("===== LPF: the deployed float filters (host) =====\n\n");
    fmt::print("fc={:.0f} Hz, Ts={:.0f} us\n\n", fc, Ts * 1e6);

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* what) {
        if (!cond) {
            fmt::print("FAIL: {}\n", what);
            ok = false;
        }
    };

    // Prewarped Tustin maps the analog corner onto fc exactly: both read 1/√2 there, to the
    // rounding of float taps and of the 500 samples summed
    const double inv_sqrt2 = numbers::inv_sqrt2_v<double>;
    const double g1 = gain_at_fc(lpf);
    const double g2 = gain_at_fc(lpf2);
    fmt::print("Gain at fc: first order {:.5f}, second order {:.5f} (1/sqrt(2) = {:.5f}, -3.01 dB)\n", g1, g2, inv_sqrt2);
    check(damp::abs(g1 - inv_sqrt2) < 1e-3 * inv_sqrt2, "the first order is -3 dB at fc, to 0.1 %");
    check(damp::abs(g2 - inv_sqrt2) < 1e-3 * inv_sqrt2, "the second order is -3 dB at fc, to 0.1 %");

    // The sketch's filter on a unit step: a first order rises to 1 and never past it, and after
    // 100 samples (6.3 time constants, τ = 1/(2π fc) = 16 ms) is within e^−6.3 = 0.2 % of it
    lpf.reset();
    float prev = 0.0f;
    bool  monotone = true;
    for (int i = 0; i < 101; ++i) {
        const float y = lpf.step(1.0f);
        if (i % 20 == 0) {
            fmt::print("Step {}: output = {:.4f}\n", i, static_cast<double>(y));
        }
        monotone = monotone && y >= prev && y <= 1.0f;
        prev = y;
    }
    check(monotone, "the first order's step response rises to 1 and never past it");
    check(prev > 0.995f, "the first order's step reaches 0.995 after 6 time constants (unit DC gain)");
    return ok ? 0 : 1;
}
