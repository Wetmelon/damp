// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

#include "damp/backend.hpp"
#include "damp/math/transforms.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/concepts.hpp"
#include "damp/power/dead_time.hpp"
#include "damp/power/modulation.hpp"
#include "damp/power/pwm_compare.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using namespace damp::power;

namespace {
/// A stage that keeps per-tick state (e.g. a dead-time compensator memory).
struct StatefulStage {
    using scalar = float;
    using Command = AlphaBeta<float>;
    using Feedback = VSIFeedback<float>;
    using Output = ThreePhaseVSI<float>::Output;

    static constexpr size_t num_duties = 3;

    int ticks = 0;

    [[nodiscard]] constexpr bool   valid() const { return true; }
    [[nodiscard]] constexpr float  vmax(float v_dc) const { return v_dc / 2.0f; }
    [[nodiscard]] constexpr Output modulate(const Command& v_ab, const Feedback& fb) {
        ++ticks;
        return ThreePhaseVSI<float>{.scheme = PWMScheme::SPWM}.modulate(v_ab, fb);
    }
};

/// A stage whose output is @p O.
template<typename O>
struct StageWith {
    using scalar = float;
    using Command = AlphaBeta<float>;
    using Feedback = VSIFeedback<float>;
    using Output = O;

    static constexpr size_t        num_duties = 3;
    [[nodiscard]] constexpr bool   valid() const { return true; }
    [[nodiscard]] constexpr float  vmax(float v_dc) const { return v_dc; }
    [[nodiscard]] constexpr Output modulate(const Command&, const Feedback&) const { return {}; }
};

/// Output without duties: an adapter could not forward it to the timer.
struct NoDuties {
    bool             clipped = false;
    AlphaBeta<float> v_sat{};
};

} // namespace

TEST_SUITE("VSI inverter / dead-time") {

    TEST_CASE("dual-edge compare matches time edges scaled by period") {
        constexpr double duty = 0.3;
        constexpr double Ts = 100e-6;
        constexpr double N = 10000.0;                                    // ticks per full period
        const auto [t_on, t_off] = pwm_center_aligned_compare(duty, Ts); // the same edges in seconds
        const auto [c_on, c_off] = pwm_center_aligned_compare(duty, N);
        CHECK(c_on == doctest::Approx(t_on / Ts * N));
        CHECK(c_off == doctest::Approx(t_off / Ts * N));
        CHECK((c_off - c_on) == doctest::Approx(duty * N));
    }

    TEST_CASE("single CCR is duty times ARR") {
        CHECK(pwm_center_aligned_ccr(0.0, 4000) == doctest::Approx(0.0));
        CHECK(pwm_center_aligned_ccr(1.0, 4000) == doctest::Approx(4000.0));
        CHECK(pwm_center_aligned_ccr(0.25, 4000) == doctest::Approx(1000.0));
        const ColVec<3> duties{0.1, 0.5, 0.9};
        const auto      ccr = pwm_center_aligned_ccrs(duties, 2000.0);
        CHECK(ccr[0] == doctest::Approx(200.0));
        CHECK(ccr[1] == doctest::Approx(1000.0));
        CHECK(ccr[2] == doctest::Approx(1800.0));
    }

    TEST_CASE("compare dead-time delays rising edge only") {
        constexpr double N = 1000.0;
        constexpr double dead = 50.0;
        const auto [c_dead, c_high, c_off] = pwm_center_aligned_compare_deadtime(0.5, dead, N);
        CHECK(c_high == doctest::Approx(c_dead + dead));
        CHECK(c_off == doctest::Approx(N - c_dead)); // symmetric ideal edges
        // Fully blanked pulse: Td larger than high window
        const auto blanked = pwm_center_aligned_compare_deadtime(0.05, 200.0, N);
        CHECK(blanked.c_high == doctest::Approx(blanked.c_off));
    }

    TEST_CASE("ThreePhaseVSI budget is zero, not negative, without a bus") {
        const ThreePhaseVSI<float> vsi{};
        CHECK(vsi.vmax(-48.0f) == 0.0f);
        CHECK(vsi.vmax(0.0f) == 0.0f);
        CHECK(vsi.vmax(48.0f) == doctest::Approx(48.0f / std::sqrt(3.0f)));
    }

    TEST_CASE("VoltageSourceStage admits stateful stages and requires the duties and the voltage applied") {
        static_assert(VoltageSourceStage<StatefulStage>);
        static_assert(VoltageSourceStage<StageWith<ThreePhaseVSI<float>::Output>>);
        static_assert(!VoltageSourceStage<StageWith<NoDuties>>);
        static_assert(!VoltageSourceStage<StageWith<ModulationDuties<float>>>); // a law in front could not be told of a clip
        StatefulStage s;
        static_cast<void>(s.modulate({.alpha = 1.0f, .beta = 0.0f}, {.v_dc = 10.0f}));
        CHECK(s.ticks == 1);
    }

    TEST_CASE("integer CCR rounds to nearest tick") {
        // d·A = 999.6 → 1000, not 999 (truncation biases every leg low by ½ LSB).
        CHECK(pwm_center_aligned_ccr(0.9996, 1000) == 1000);
        CHECK(pwm_center_aligned_ccr(0.0004, 1000) == 0);
        CHECK(pwm_center_aligned_ccr(0.2506, 1000) == 251);
        for (int k = 0; k <= 1000; ++k) {
            const double d = k / 1000.0 + 0.00037;
            const int    ccr = pwm_center_aligned_ccr(d, 1000);
            CHECK(std::abs(ccr - std::min(d, 1.0) * 1000.0) <= 0.5);
        }
    }

    TEST_CASE("integer dual compares: duty 0 is empty, duty 1 is full, odd N") {
        for (const int N : {1000, 1001}) {
            const auto [on0, off0] = pwm_center_aligned_compare(0.0, N);
            CHECK(off0 - on0 <= 0); // no high window at duty 0
            const auto [on1, off1] = pwm_center_aligned_compare(1.0, N);
            CHECK(on1 == 0);
            CHECK(off1 == N);
        }
        // Nearest-tick: high width (N − 2·c_on) within one tick of d·N.
        for (int k = 0; k <= 200; ++k) {
            const double d = k / 200.0;
            const auto [on, off] = pwm_center_aligned_compare(d, 1000);
            CHECK(std::abs((off - on) - d * 1000.0) <= 1.0 + 1e-9);
        }
    }

    TEST_CASE("a non-finite duty holds the output low and never casts NaN to a register") {
        const double nan = test::runtime_nan<double>();
        CHECK(pwm_center_aligned_ccr<double, uint16_t>(nan, 1000) == 0);
        const auto cmp = pwm_center_aligned_compare<double, uint16_t>(nan, 2000);
        CHECK(cmp.first == 1000); // duty 0: empty window
        CHECK(cmp.second == 1000);
        // float duty 1 on a 32-bit ARR rounds past 2³² − 1: saturate, do not convert out of range.
        CHECK(pwm_center_aligned_ccr<float, uint32_t>(1.0f, 0xFFFFFFFFU) == 0xFFFFFFFFU);
    }

    TEST_CASE("compare dead-time on a 16-bit register: blanking past the pulse never wraps") {
        constexpr uint16_t N = 60000;
        const auto [on, high, off] = pwm_center_aligned_compare_deadtime<float, uint16_t>(0.0f, 40000, N); // c_on + dead > 65535
        CHECK(on == 30000);
        CHECK(high == off);
        const auto kept = pwm_center_aligned_compare_deadtime<float, uint16_t>(0.5f, 100, N);
        CHECK(kept.c_high == 15100);
        CHECK(kept.c_off == 45000);
        const auto odd = pwm_center_aligned_compare_deadtime<float, uint16_t>(0.0f, 0, 1001); // c_off one tick before c_on
        CHECK(odd.c_high == odd.c_off);
    }

    TEST_CASE("ThreePhaseVSI duties go straight to the timer") {
        const ThreePhaseVSI<float> vsi{.scheme = PWMScheme::DPWM1};
        const auto                 pwm = vsi.modulate({.alpha = 12.0f, .beta = 0.0f}, {.i_abc = {}, .v_dc = 48.0f});
        const auto                 ccr = pwm_center_aligned_ccrs(pwm.duties, 4250);
        CHECK(ccr[0] == 4250); // phase a clamped high
        CHECK(ccr[1] == ccr[2]);
        CHECK(static_cast<float>(ccr[0] - ccr[1]) / 4250.0f * 48.0f == doctest::Approx(18.0f).epsilon(1e-3)); // v_ab = 3/2·12 V
    }
}
