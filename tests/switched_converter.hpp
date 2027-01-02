// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file switched_converter.hpp
 * @brief Simulates converters switch by switch, to hold their averaged models, their duty maps, and the loops around them against.
 *
 * Each circuit is written from its schematic: the node voltages that its switches set, Kirchhoff's laws
 * at the nodes, and L·di/dt and C·dv/dt of its own parts. None of it is an averaged equation or is taken
 * from the models of damp/power/, whose component values alone it reads. The schematics are those of
 * "Fundamentals of Power Electronics" (Erickson & Maksimović, 2020), Ch. 2 and Ch. 6, with ideal
 * switches: a closed one has no voltage across it, and an open one no current. The line of a corrector and of a
 * three-phase converter is a source of its own, at one value over a period: give it the one in the period's middle.
 */

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/simulation/pwm_period.hpp"

namespace damp::test {

/// A period from its start at the state x: where it ends, its average, and the least total inductor current in it.
template<size_t NX>
struct PeriodRun {
    ColVec<NX> x{};       ///< The state, at the period's end after a run
    ColVec<NX> average{}; ///< The average over the period
    double     i_least{}; ///< The least sum of the inductor currents: a diode conducts through its whole interval where it stays above 0
};

/// Runs one period of a circuit, ẋ = circuit(x, on), with each switch's pulse centered in it. The first @p NL states are the inductors' currents.
template<size_t NL, typename Circuit, size_t NX, size_t NQ>
PeriodRun<NX> run_period(const Circuit& circuit, const ColVec<NX>& x0, const ColVec<NQ>& d, double Ts) {
    double     i_least = 1e9;
    const auto run = sim::simulate_pwm_period(circuit, x0, d, Ts, {}, [&](double /*t*/, const ColVec<NX>& x, const auto& /*on*/) {
        double i = 0.0;
        for (size_t j = 0; j < NL; ++j) {
            i += x[j];
        }
        i_least = damp::min(i_least, i);
    });
    return {.x = run.x, .average = run.average, .i_least = i_least};
}

/// Runs one period of a switched circuit, ẋ = circuit(x, q), q the switches that are closed.
template<size_t NL, typename Circuit, size_t NX, size_t NQ>
PeriodRun<NX> switched_period(const Circuit& circuit, const ColVec<NX>& x0, const ColVec<NQ>& d, double Ts) {
    return run_period<NL>([&](const ColVec<NX>& x, const sim::PWMOutputs<NQ>& on) { return circuit(x, on.main); }, x0, d, Ts);
}

/// Runs one period of an averaged model at the duties @p d, for its average over the same time.
template<size_t NL, typename Model, size_t NX, size_t NU>
PeriodRun<NX> averaged_period(const Model& model, const ColVec<NX>& x0, const ColVec<NU>& d, double Ts) {
    return run_period<NL>([&](const ColVec<NX>& x, const auto& /*on*/) { return ColVec<NX>{model(x, d)}; }, x0, d, Ts);
}

using Switch = damp::array<bool, 1>;  ///< Whether the active switch is closed; the diode, or its synchronous switch, is where it is open
using TwoLegs = damp::array<bool, 2>; ///< Whether the high sides of the buck and the boost leg are closed; each low side is its complement

/// Buck: the switch from V_in to node a, the diode from ground to a, and L from a to the output.
template<typename Parts>
auto buck_circuit(const Parts& p) {
    return [p](const ColVec<2>& x, const Switch& q) {
        const double v_a = q[0] ? p.v_in : 0.0;
        const double i_cap = x[0] - (x[1] / p.R);
        return ColVec{(v_a - x[1]) / p.L, i_cap / p.C};
    };
}

/// Boost: L from V_in to node a, the switch from a to ground, and the diode from a to the output.
template<typename Parts>
auto boost_circuit(const Parts& p) {
    return [p](const ColVec<2>& x, const Switch& q) {
        const double v_a = q[0] ? 0.0 : x[1];
        const double i_diode = q[0] ? 0.0 : x[0];
        return ColVec{(p.v_in - v_a) / p.L, (i_diode - (x[1] / p.R)) / p.C};
    };
}

/// Inverting buck-boost: the switch from V_in to node a, L from a to ground, and the diode from the output, at −vₒ, to a.
template<typename Parts>
auto buck_boost_circuit(const Parts& p) {
    return [p](const ColVec<2>& x, const Switch& q) {
        const double v_a = q[0] ? p.v_in : -x[1];
        const double i_diode = q[0] ? 0.0 : x[0]; // out of the output node, which drives it further below ground
        return ColVec{v_a / p.L, (i_diode - (x[1] / p.R)) / p.C};
    };
}

/// Four-switch buck-boost: Q1 and Q2 tie node a to V_in or ground, L runs from a to b, and Q3 and Q4 tie b to the output or ground.
template<typename Parts>
auto four_switch_circuit(const Parts& p) {
    return [p](const ColVec<2>& x, const TwoLegs& q) {
        const double v_a = q[0] ? p.v_in : 0.0;
        const double v_b = q[1] ? x[1] : 0.0;
        const double i_q3 = q[1] ? x[0] : 0.0;
        return ColVec{(v_a - v_b) / p.L, (i_q3 - (x[1] / p.R)) / p.C};
    };
}

/// Ćuk: L₁ from V_in to node a, the switch from a to ground, C₁ from a (+) to b, the diode from b to ground, and L₂ from
/// the output, at −vₒ, to b.
template<typename Parts>
auto cuk_circuit(const Parts& p) {
    return [p](const ColVec<4>& x, const Switch& q) {
        const double v_a = q[0] ? 0.0 : x[2]; // the diode holds b at ground where the switch is open
        const double v_b = v_a - x[2];
        const double i_c1 = q[0] ? -x[1] : x[0]; // into a: i₂ comes back through C₁ and the switch, or i₁ runs through C₁ and the diode
        return ColVec{(p.v_in - v_a) / p.L1, (-x[3] - v_b) / p.L2, i_c1 / p.C1, (x[1] - (x[3] / p.R)) / p.C2};
    };
}

/// SEPIC: L₁ from V_in to node a, the switch from a to ground, C₁ from a (+) to b, L₂ from ground to b, and the diode from b to the output.
template<typename Parts>
auto sepic_circuit(const Parts& p) {
    return [p](const ColVec<4>& x, const Switch& q) {
        const double v_b = q[0] ? -x[2] : x[3]; // a at ground, or the diode holds b at the output
        const double v_a = v_b + x[2];
        const double i_c1 = q[0] ? -x[1] : x[0];
        const double i_diode = q[0] ? 0.0 : i_c1 + x[1];
        return ColVec{(p.v_in - v_a) / p.L1, (0.0 - v_b) / p.L2, i_c1 / p.C1, (i_diode - (x[3] / p.R)) / p.C2};
    };
}

/// Zeta: the switch from V_in to node a, L₁ from a to ground, C₁ from a to b (+), the diode from ground to b, and L₂ from b to the output.
template<typename Parts>
auto zeta_circuit(const Parts& p) {
    return [p](const ColVec<4>& x, const Switch& q) {
        const double v_a = q[0] ? p.v_in : -x[2]; // the diode holds b at ground where the switch is open
        const double v_b = v_a + x[2];
        const double i_c1 = q[0] ? -x[1] : x[0]; // into b: i₂ leaves through C₁, or i₁ returns by the diode through C₁
        return ColVec{v_a / p.L1, (v_b - x[3]) / p.L2, i_c1 / p.C1, (x[1] - (x[3] / p.R)) / p.C2};
    };
}

/// Totem-pole corrector at the line voltage @p v_ac: L from the line to the middle of the fast leg, and the neutral to the
/// middle of the slow leg, both between the bus and ground. The bus has a capacitor and the converter it feeds, which takes the power @p P.
/// The state is the line's current and the bus voltage, and the switches are the legs' high sides, the fast one first.
template<typename Parts>
auto totem_pole_circuit(const Parts& p, double v_ac, double P) {
    return [p, v_ac, P](const ColVec<2>& x, const TwoLegs& q) {
        const double v_fast = q[0] ? x[1] : 0.0;
        const double v_slow = q[1] ? x[1] : 0.0;
        const double i_bus = (q[0] ? x[0] : 0.0) - (q[1] ? x[0] : 0.0); // in through the fast leg's high side, and back out through the slow leg's
        return ColVec{(v_ac - (v_fast - v_slow)) / p.L, (i_bus - (P / x[1])) / p.C};
    };
}

/// The currents of three inductors from a converter's legs, at @p v_leg, to the three phases of a grid, at @p grid, whose neutral is not connected.
template<typename Parts>
ColVec<3> grid_currents_rate(const Parts& p, const ColVec<3>& i, const ColVec<3>& v_leg, const ColVec<3>& grid) {
    const double v_neutral = (v_leg[0] + v_leg[1] + v_leg[2] - grid[0] - grid[1] - grid[2]) / 3.0; // where the three currents add up to 0
    ColVec<3>    rate{};
    for (size_t k = 0; k < 3; ++k) {
        rate[k] = (v_leg[k] - v_neutral - grid[k] - (p.R * i[k])) / p.L;
    }
    return rate;
}

/// Three-phase converter on a stiff bus @p v_dc: each leg's middle to the bus or to ground. The state is the currents, out of the legs.
template<typename Parts>
auto two_level_circuit(const Parts& p, double v_dc, const ColVec<3>& grid) {
    return [p, v_dc, grid](const ColVec<3>& x, const damp::array<bool, 3>& q) {
        return grid_currents_rate(p, x, ColVec<3>{q[0] ? v_dc : 0.0, q[1] ? v_dc : 0.0, q[2] ? v_dc : 0.0}, grid);
    };
}

/// The same with three-level legs on a bus split by two capacitors of @p p.C each: a leg is at the bus with S1 on, at the midpoint
/// with S2 alone, and at ground with neither. The state is the currents and the midpoint's voltage.
template<typename Parts>
auto three_level_circuit(const Parts& p, double v_dc, const ColVec<3>& grid) {
    return [p, v_dc, grid](const ColVec<4>& x, const damp::array<bool, 6>& q) {
        ColVec<3> v_leg{};
        double    i_mid = 0.0; // out of the midpoint
        for (size_t k = 0; k < 3; ++k) {
            const bool middle = q[3 + k] && !q[k];
            v_leg[k] = q[k] ? v_dc : (middle ? x[3] : 0.0);
            i_mid += middle ? x[k] : 0.0;
        }
        const ColVec<3> rate = grid_currents_rate(p, ColVec<3>{x[0], x[1], x[2]}, v_leg, grid);
        return ColVec{rate[0], rate[1], rate[2], -i_mid / (2.0 * p.C)};
    };
}

} // namespace damp::test
