// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file current_loop_sil.cpp
 * @brief Current loop at 20 kHz — host SIL: the sketch's explicit MPC on the winding, the online MPC
 *        beside it on the same readings
 *
 * The winding is stepped exactly over each period (its ZOH), the back-EMF rising from 0 to 6 V as the
 * motor spins up, and the shunt's reading carries a noise of about 0.09 A. The sketch's law,
 * Law<kExplicit, float>, drives it through three current steps; the online MPC it was solved from,
 * Law<kOnline, float>, reads the same readings each period, and its command is compared. Then both
 * run the logged readings again, alone, to time them on this host. Host only. Flashable path:
 * current_loop_sketch.cpp + current_loop_controller.hpp.
 */

#include <chrono>
#include <cstddef>
#include <cstdint>

#include "current_loop_controller.hpp"
#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"

using namespace damp;
using namespace damp::examples_current_loop;

// The same law as the sketch, and the online MPC it was solved from, both in float
static constinit Law<kExplicit, float> law;
static constinit Law<kOnline, float>   online;

// Fresh copies of each, for the timing
static constinit Law<kExplicit, float> timed_explicit;
static constinit Law<kOnline, float>   timed_online;

namespace {

constexpr std::size_t kPeriods = 400; // 20 ms

/** @brief The current asked for in period @p k [A]: three steps. */
float reference(std::size_t k) {
    if (k < 20) {
        return 0.0f;
    }
    if (k < 160) {
        return 10.0f;
    }
    return (k < 300) ? -15.0f : 5.0f;
}

/** @brief The back-EMF in period @p k [V]: 0, then a ramp to kEmfMax from 3 ms to 10 ms as the motor spins up. */
double back_emf(std::size_t k) {
    const double ramp = (static_cast<double>(k) - 60.0) / 140.0;
    return kEmfMax * damp::clamp(ramp, 0.0, 1.0);
}

/** @brief The shunt's noise, uniform in ±0.15 A (σ ≈ 0.09 A), the same on every platform. */
struct ShuntNoise {
    uint32_t state{2024U};

    double operator()() {
        state = (1664525U * state) + 1013904223U;
        return 0.15 * ((static_cast<double>(state >> 8U) / static_cast<double>(1U << 24U) * 2.0) - 1.0);
    }
};

/** @brief Nanoseconds per tick of @p mpc over the logged readings, run @p rounds times. */
template<typename Mpc>
double time_ticks(Mpc& mpc, const damp::array<float, kPeriods>& readings, std::size_t rounds) {
    volatile float sink = 0.0f;
    const auto     start = std::chrono::steady_clock::now();
    for (std::size_t n = 0; n < rounds; ++n) {
        for (std::size_t k = 0; k < kPeriods; ++k) {
            sink = current_period(mpc, reference(k), readings[k]);
        }
    }
    const auto elapsed = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - start).count();
    static_cast<void>(sink);
    return elapsed / static_cast<double>(rounds * kPeriods);
}

} // namespace

int main() {
    fmt::print("===== Current loop, explicit MPC (host SIL) =====\n\n");
    fmt::print("R={:.1f} Ω, L={:.1f} mH, ±{:.0f} V, {:.0f} kHz\n", kR, kL * 1e3, kVbus, 1e-3 / kTs);
    fmt::print("Regions: {} (room for {}), table {} bytes of flash in float\n", kExplicit.regions.regions, decltype(kExplicit.regions)::region_room, sizeof(law.qp_solver()));

    const double a = damp::exp(-kR * kTs / kL); // the winding over one period, exactly
    double       i = 0.0;                       // [A] the true current
    ShuntNoise   noise{};

    damp::array<float, kPeriods> readings{};
    double                       command_gap = 0.0; // the largest |v_explicit − v_online|
    double                       volts_peak = 0.0;
    std::size_t                  outside = 0;                            // ticks no region held
    std::size_t                  iterations = 0;                         // the online MPC's most iterations in a tick
    double                       emf_mean = 0.0;                         // the back-EMF estimate over the last 1 ms
    damp::array<double, 4>       settled{};                              // the largest |i − i_ref| over the last 1 ms of each step
    constexpr std::size_t        kStepEnd[4] = {20, 160, 300, kPeriods}; // each step's end
    for (std::size_t k = 0; k < kPeriods; ++k) {
        readings[k] = static_cast<float>(i + noise());
        const float r = reference(k);
        const float v = current_period(law, r, readings[k]);
        const float w = current_period(online, r, readings[k]);
        command_gap = damp::max(command_gap, static_cast<double>(damp::abs(v - w)));
        volts_peak = damp::max(volts_peak, static_cast<double>(damp::abs(v)));
        outside += (law.last_qp_status() == QPStatus::Success) ? 0U : 1U;
        iterations = damp::max(iterations, online.last_iterations());
        if (k + 20 >= kPeriods) {
            emf_mean -= static_cast<double>(law.disturbance_estimate()(0)) / 20.0; // its input adds to the bridge's voltage: the estimate is −e
        }
        for (std::size_t s = 0; s < 4; ++s) {
            if (k + 20 >= kStepEnd[s] && k < kStepEnd[s]) {
                settled[s] = damp::max(settled[s], damp::abs(i - static_cast<double>(r)));
            }
        }
        i = (a * i) + ((1.0 - a) / kR * (static_cast<double>(v) - back_emf(k)));
    }
    fmt::print("Largest |v_explicit - v_online| = {:.2e} V, max |v| = {:.2f} V, ticks outside every region: {}\n", command_gap, volts_peak, outside);
    fmt::print("Over the last 1 ms of each step, max |i - i_ref| = {:.3f}, {:.3f}, {:.3f}, {:.3f} A\n", settled[0], settled[1], settled[2], settled[3]);
    fmt::print("Back-EMF estimate over the last 1 ms: {:.2f} V (true {:.2f} V)\n", emf_mean, back_emf(kPeriods - 1));
    fmt::print("The online MPC took up to {} active-set iterations a tick; the explicit law, a lookup of the same size every tick\n", iterations);

    const double ns_explicit = time_ticks(timed_explicit, readings, 200);
    const double ns_online = time_ticks(timed_online, readings, 200);
    fmt::print("On this host: {:.0f} ns a tick explicit, {:.0f} ns online\n", ns_explicit, ns_online);

    bool ok = true;
    if (command_gap > 1e-2) {
        fmt::print("FAIL: the explicit law's command left the online MPC's by more than 10 mV\n");
        ok = false;
    }
    if (outside > 0) {
        fmt::print("FAIL: a tick found no region: θ left the range\n");
        ok = false;
    }
    if (volts_peak > kVbus + 1e-6) {
        fmt::print("FAIL: the voltage left the bridge's ±{:.0f} V\n", kVbus);
        ok = false;
    }
    for (std::size_t s = 0; s < 4; ++s) {
        if (settled[s] > 0.4) {
            fmt::print("FAIL: step {} ends more than 0.4 A from its current\n", s);
            ok = false;
        }
    }
    if (damp::abs(emf_mean - kEmfMax) > 0.5) {
        fmt::print("FAIL: the back-EMF estimate ends more than 0.5 V from the back-EMF\n");
        ok = false;
    }
    return ok ? 0 : 1;
}
