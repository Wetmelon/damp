// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file anpc.hpp
 * @brief Single-phase 3-level ANPC leg map (voltage command → 6 switch duties)
 *
 * Runtime: @c damp::power::AnpcMap (HardSwitchingConverter) — layer 3,
 * @c modulate only. Tunables (@c np_balance, @c auto_o_path) are plain
 * members; there is no @c design:: synthesizer (nothing iterative to design).
 *
 * Current PI + voltage FF compose above (or via CurrentStage with AnpcMap).
 *
 * Devices: T1/T4 outer, T2/T3 inner, T5 clamps the T1–T2 node to the midpoint
 * (upper O path), T6 clamps the T3–T4 node (lower O path). Switching states:
 *
 * - P: T1, T2, T6 on; T3, T4, T5 off
 * - O_U: T2, T3, T5 on; T1, T4, T6 off
 * - O_L: T2, T3, T6 on; T1, T4, T5 off
 * - N: T3, T4, T5 on; T1, T2, T6 off
 *
 * T1 with T5, or T4 with T6, shorts a bus capacitor. Complementary pairs:
 * T1↔T3, T2↔T4, T5↔T6. Each duty is the summed dwell of the states in which the
 * device is on; with PD modulation a period holds one rail state (centred) and O.
 *
 * @see "The Active NPC Converter and Its Loss-Balancing Control"
 *      (Brückner, Bernet & Güldner, 2005)
 * @see multilevel.hpp
 * @see NpcMap
 * @see CurrentStage
 */

#include "damp/backend.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/concepts.hpp"   // IWYU pragma: export
#include "damp/power/multilevel.hpp" // IWYU pragma: export

namespace damp::power {

/**
 * @brief Single-phase ANPC leg map: voltage command → 6 duties (layer 3)
 *
 * Set @c np_balance and @c auto_o_path directly (aggregate or assignment).
 *
 * Three phases on one split bus: set @c np_balance.k_np = 0 here and balance the midpoint
 * with one shared zero-sequence offset (three_level_np_offset on `ColVec<3>`,
 * three_level_modulator on three commands, in multilevel.hpp) passed as voltage feedforward.
 * Per-leg offsets differ between phases, so they would disturb the
 * line-to-line voltages the current loops control.
 */
template<typename T = float>
struct AnpcMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 6; ///< Duty channels

    using Command = VoltageCommand<T>;      ///< Pole-to-mid voltage command [V]
    using Feedback = ThreeLevelFeedback<T>; ///< Pole current, bus and midpoint

    /** @brief SwitchDuties and the modulation behind them. */
    struct Output {
        ColVec<num_duties, T> duties{};       ///< T1..T6 compare duties in [0, 1]
        bool                  clipped{false}; ///< True if |m| was limited, or parked at 0 (no bus, a command not finite)
        T                     v_sat{};        ///< Pole voltage applied when clipped, for anti-windup: (m − m₀)·V_dc/2 [V], the NP offset excluded; 0 otherwise
        ThreeLevelDwells<T>   dwells{};       ///< P/O/N dwells behind the duties (e.g. midpoint current d_O·i)
        T                     m{};            ///< Unit modulator, the NP offset included
        T                     m0{};           ///< NP offset in @c m: 0 when balancing is off or has no lever
        bool                  o_upper{true};  ///< O path used this period (true → O_U via T5)
    };

    NpBalance<T> np_balance{};      ///< Neutral-point balancing: gain (≤ 0 → off) and |m₀| clamp
    bool         auto_o_path{true}; ///< True → O_U for i ≥ 0, O_L for i < 0; false → always O_U

    /** @brief True if the balancing's settings are usable; it is off where they are not. */
    [[nodiscard]] constexpr bool valid() const { return np_balance.valid(); }

    /** @brief Voltage command → T1..T6 duties; with no bus or a command that is not finite, the O state, clipped. */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        const auto mod = three_level_modulator(cmd, fb, np_balance);
        const bool o_upper = auto_o_path ? !(fb.i < T{0}) : true;

        // O-path choice by current sign is a fixed conduction split (i ≥ 0: T2 + D5,
        // i < 0: T3 + D6), not temperature-feedback loss balancing.
        const auto d = three_level_pd_dwells(mod.m);
        const T    d_ou = o_upper ? d.d_o : T{0};
        const T    d_ol = o_upper ? T{0} : d.d_o;
        return Output{
            .duties = ColVec<num_duties, T>{
                d.d_p,           // T1
                (d.d_p + d.d_o), // T2
                (d.d_o + d.d_n), // T3
                d.d_n,           // T4
                (d.d_n + d_ou),  // T5: on in N and O_U
                (d.d_p + d_ol),  // T6: on in P and O_L
            },
            .clipped = mod.clipped,
            .v_sat = mod.clipped ? detail::finite_or_zero((mod.m - mod.m0) * fb.v_dc * static_cast<T>(0.5)) : T{0},
            .dwells = d,
            .m = mod.m,
            .m0 = mod.m0,
            .o_upper = o_upper,
        };
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr AnpcMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(SingleCurrentConverter<AnpcMap<float>>);

} // namespace damp::power
