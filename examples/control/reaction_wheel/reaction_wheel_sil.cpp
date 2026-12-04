// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file reaction_wheel_sil.cpp
 * @brief Reaction-wheel gallery — host SIL: every law balances the body through a push and a payload
 *
 * The body, the header's plant, is integrated with RK4 at 10 kHz; every 1 ms a law, Law<kRes,
 * float> of its design, reads the gyro's ω and the roll angle θ (each law what it uses) and its
 * torque is held until the next tick. Upright at rest, the body is pushed (10 N·m for 0.1 s at
 * 0.5 s, 1 rad/s of roll rate), and from 7 s carries a payload off-centre (a constant 0.5 N·m).
 * A second run tips the body 0.3 rad and recovers it with the sketch's Cascade and with the same
 * two PIs chained by hand. Host only. Flashable path: reaction_wheel_sketch.cpp +
 * reaction_wheel_controller.hpp.
 */

#include <cstddef>

#include "damp/workbench.hpp"
#include "fmt/base.h"
#include "fmt/core.h"
#include "reaction_wheel_controller.hpp"

using namespace damp;
using namespace damp::examples_reaction_wheel;
using namespace damp::sim;

// The sketch's law, and each design of the gallery as its Law in float
static constinit Cascade<Law<angle_pi, float>, Law<rate_pi, float>> cascade;
static constinit Law<adrc, float>                                   adrc_law;
static constinit Law<smc, float>                                    smc_law;
static constinit Law<stsmc, float>                                  stsmc_law;
static constinit Law<placed, float>                                 placed_law;
static constinit Law<lqr, float>                                    lqr_law;
static constinit Law<lqi, float>                                    lqi_law;
static constinit Law<lqgi, float>                                   lqgi_law;
static constinit Law<of_mpc, float>                                 mpc_law;

// The counterexample: the cascade's two PIs chained by hand, the angle PI never told that the
// rate PI's torque is clamped
static constinit Law<angle_pi, float> angle_alone;
static constinit Law<rate_pi, float>  rate_alone;

namespace {

constexpr double push = 10.0;         // [N·m] the push, for push_time from t_push
constexpr double t_push = 0.5;        // [s]
constexpr double push_time = 0.1;     // [s]
constexpr double payload = 0.5;       // [N·m] the payload's torque about the axis, from t_payload
constexpr double t_payload = 7.0;     // [s]
constexpr double t_end = 13.0;        // [s]
constexpr double tilt = 0.3;          // [rad] the cascade run's starting tilt (17°)
constexpr double resolution = 1.7e-3; // [rad] 0.1°, a fused roll estimate's resolution

struct Response {
    double tilt_peak{0.0};      ///< [rad] max |θ| before the payload
    double torque_peak{0.0};    ///< [N·m] max |u|
    double before_payload{0.0}; ///< [rad] max |θ| over the second before the payload
    double last_second{0.0};    ///< [rad] max |θ| over the last second
    double final_tilt{0.0};     ///< [rad] θ at the end
    double swing{0.0};          ///< [rad] the furthest θ went past upright, against the starting tilt
    bool   success{false};
};

/**
 * @brief The body under @p tick every Ts, its torque held over each period, from @p theta0 at rest
 *
 * @p disturbed adds the push and the payload. The sensors read θ and ω; @p tick takes both, as
 * the cascade does, and a law reading θ alone takes y(0).
 */
template<typename Tick>
[[nodiscard]] Response run(Tick tick, double theta0, bool disturbed) {
    const auto body = [disturbed](double t, const ColVec<2, double>& x, const ColVec<1, double>& u) -> ColVec<2, double> {
        double d = 0.0;
        if (disturbed) {
            d = ((t >= t_push && t < t_push + push_time) ? push : 0.0) + ((t >= t_payload) ? payload : 0.0);
        }
        return (plant.A * x) + (plant.B * ColVec{u(0) + d});
    };
    const auto sensors = [](const ColVec<2, double>& x) -> ColVec<2, double> {
        return x; // the roll angle (fused on target) and the gyro's rate
    };
    const auto law = [&tick](double /*t*/, const ColVec<2, double>& y) -> ColVec<1, double> {
        return ColVec{static_cast<double>(tick(y.as<float>()))};
    };
    RK4<2>          rk4;
    FixedStepSolver solver(rk4, Ts / 10.0);
    const auto      sim = simulate_sampled(body, sensors, law, solver, Ts, ColVec{theta0, 0.0}, {0.0, t_end}, 10);

    Response res{.final_tilt = sim.x.back()(0), .success = sim.success};
    for (size_t i = 0; i < sim.t.size(); ++i) {
        const double t = sim.t[i];
        const double theta = sim.x[i](0);
        res.torque_peak = damp::max(res.torque_peak, damp::abs(sim.u[i](0)));
        if (t < t_payload) {
            res.tilt_peak = damp::max(res.tilt_peak, damp::abs(theta));
        }
        if (t >= t_payload - 1.0 && t < t_payload) {
            res.before_payload = damp::max(res.before_payload, damp::abs(theta));
        }
        if (t >= t_end - 1.0) {
            res.last_second = damp::max(res.last_second, damp::abs(theta));
        }
        res.swing = damp::max(res.swing, -theta);
    }
    return res;
}

bool ok = true;

void check(bool cond, const char* law, const char* what) {
    if (!cond) {
        fmt::print("FAIL: {} {}\n", law, what);
        ok = false;
    }
}

/// What every law must do: stay inside the torque limit its design took, and be back upright before the payload.
void check_balance(const char* name, const Response& r) {
    fmt::print("{:<8} {:9.4f} rad {:9.2f} N·m {:12.1e} rad {:15.1e} rad\n", name, r.tilt_peak, r.torque_peak, r.before_payload, r.last_second);
    check(r.success, name, "simulation reaches the end");
    check(r.torque_peak <= u_max * (1.0 + 1e-6), name, "torque stays inside the design's motor_limits");
    // The slowest pole of the gallery is the LQ integrator's real one, at 1.6 rad/s: it shrinks an
    // error five-fold a second, so 6 s after the push even LQGI's 0.25 rad is well under 0.1°.
    check(r.before_payload < resolution, name, "is back within 0.1° of upright before the payload");
}

/// A law with an integrator or a disturbance estimate takes the payload up: no offset at the end.
void check_offset_free(const char* name, const Response& r) {
    check(r.last_second < resolution, name, "holds upright within 0.1° under the payload");
}

/**
 * @brief A proportional law leaves the offset its stiffness K predicts: at rest under the payload,
 *        0 = ω₀²θ + b_u(d − Kθ), so θ = b_u·d / (b_u·K − ω₀²)
 */
void check_offset(const char* name, const Response& r, double stiffness) {
    const double expected = b_u * payload / ((b_u * stiffness) - (w0 * w0));
    fmt::print("  {:<8} offset under the payload {:.3e} rad, its stiffness K = {:.4g} predicts {:.3e}\n", name, r.final_tilt, stiffness, expected);
    check(damp::abs(r.final_tilt - expected) < 0.02 * expected, name, "settles at the offset its stiffness predicts (to 2 %)");
}

} // namespace

int main() {
    fmt::print("===== Reaction-wheel roll: the gallery balancing the body (host SIL) =====\n\n");
    fmt::print("Plant: θ̈ = ({:.3g})² θ + ({:.3g}) u, Ts = {:.4g} s, |u| <= {:.0f} N·m\n", w0, b_u, Ts, u_max);
    fmt::print("Push {:.0f} N·m for {:.1f} s at {:.1f} s, payload {:.1f} N·m from {:.0f} s\n\n", push, push_time, t_push, payload, t_payload);

    const Response r_cascade = run([](const ColVec<2, float>& y) { return cascade.step(0.0f, y(0), y(1)); }, 0.0, true);
    const Response r_adrc = run([](const ColVec<2, float>& y) { return adrc_law.step(0.0f, y(0)); }, 0.0, true);
    const Response r_smc = run([](const ColVec<2, float>& y) { return smc_law.step(0.0f, y(0)); }, 0.0, true);
    const Response r_stsmc = run([](const ColVec<2, float>& y) { return stsmc_law.step(0.0f, y(0)); }, 0.0, true);
    const Response r_placed = run([](const ColVec<2, float>& y) { return placed_law.step(y)(0); }, 0.0, true);
    const Response r_lqr = run([](const ColVec<2, float>& y) { return lqr_law.step(y)(0); }, 0.0, true);
    const Response r_lqi = run([](const ColVec<2, float>& y) { return lqi_law.step(ColVec{0.0f}, y)(0); }, 0.0, true);
    const Response r_lqgi = run([](const ColVec<2, float>& y) { return lqgi_law.step(ColVec{0.0f}, ColVec{y(0)})(0); }, 0.0, true);
    const Response r_mpc = run([](const ColVec<2, float>& y) { return mpc_law.step(0.0f, y(0))(0); }, 0.0, true);

    fmt::print("law      peak tilt     peak torque   before payload   last second\n");
    check_balance("cascade", r_cascade);
    check_balance("ADRC", r_adrc);
    check_balance("SMC", r_smc);
    check_balance("STSMC", r_stsmc);
    check_balance("placed", r_placed);
    check_balance("LQR", r_lqr);
    check_balance("LQI", r_lqi);
    check_balance("LQGI", r_lqgi);
    check_balance("OF-MPC", r_mpc);
    fmt::print("\n");

    // The integrators (the cascade's PIs, LQI's, LQGI's), ADRC's extended state, STSMC's integral
    // term and the MPC's disturbance estimate take the payload's torque up
    check_offset_free("cascade", r_cascade);
    check_offset_free("ADRC", r_adrc);
    check_offset_free("STSMC", r_stsmc);
    check_offset_free("LQI", r_lqi);
    check_offset_free("LQGI", r_lqgi);
    check_offset_free("OF-MPC", r_mpc);
    // The proportional laws hold the payload with a tilt: placed and LQR with their gain on θ, SMC
    // inside its boundary layer, where its torque is (k/b₀)·s/φ and s = λθ at rest
    check_offset("placed", r_placed, placed.K(0, 0));
    check_offset("LQR", r_lqr, lqr.K(0, 0));
    check_offset("SMC", r_smc, smc.gains.k * smc.gains.lambda / (smc.gains.b0 * smc.gains.phi));

    // The cascade from a 0.3 rad tilt: the rate PI's torque is clamped for the first 0.2 s
    cascade.reset();
    const Response held = run([](const ColVec<2, float>& y) { return cascade.step(0.0f, y(0), y(1)); }, tilt, false);
    const Response chained = run([](const ColVec<2, float>& y) { return rate_alone.step(angle_alone.step(0.0f, y(0)), y(1)); }, tilt, false);
    fmt::print("\nFrom a {:.1f} rad tilt: the Cascade swings {:.1f} % past upright, the two PIs chained by hand {:.1f} %\n", tilt, 100.0 * held.swing / tilt, 100.0 * chained.swing / tilt);
    // The angle PI placed at ω has its zero at ω/2: on its own it overshoots 1 + e⁻² − 1 = 13.5 %.
    // The Cascade holds its integral while the torque is clamped, so it does no worse.
    check(held.swing < 0.15 * tilt, "cascade", "swings less than 15 % past upright from the tilt (the angle PI's own 13.5 %)");
    // Chained by hand, the angle PI integrates the tilt the clamped loop cannot follow, and gives it
    // back as a swing the other way.
    check(chained.swing > 2.0 * held.swing, "chained PIs", "swing more than twice as far as the Cascade (windup)");

    return ok ? 0 : 1;
}
