// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file npc.hpp
 * @brief Single-phase 3-level diode NPC leg map (voltage command → 4 switch duties)
 *
 * Runtime: @c damp::power::NpcMap (HardSwitchingConverter) — layer 3,
 * @c modulate only. Tunables (@c np_balance) are plain members; there is no
 * @c design:: synthesizer (nothing iterative to design).
 *
 * Current PI + voltage FF compose above (or via CurrentStage with NpcMap).
 *
 * S1/S4 outer, S2/S3 inner; clamp diodes D5/D6 tie the inner nodes to the
 * midpoint. Switching states P = {S1, S2}, O = {S2, S3}, N = {S3, S4};
 * complementary pairs S1↔S3, S2↔S4. TTypeMap reuses this map.
 *
 * @see "A New Neutral-Point-Clamped PWM Inverter" (Nabae, Takahashi & Akagi, 1981)
 * @see multilevel.hpp
 * @see AnpcMap
 * @see CurrentStage
 */

#include "damp/backend.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/concepts.hpp"   // IWYU pragma: export
#include "damp/power/multilevel.hpp" // IWYU pragma: export

namespace damp::power {

/**
 * @brief Single-phase diode NPC leg map: voltage command → 4 duties (layer 3)
 *
 * Set @c np_balance directly (aggregate or assignment).
 *
 * Three phases on one split bus: set @c np_balance.k_np = 0 here and balance the midpoint
 * with one shared zero-sequence offset (three_level_np_offset on `ColVec<3>`,
 * three_level_modulator on three commands, in multilevel.hpp) passed as voltage feedforward.
 * Per-leg offsets differ between phases, so they would disturb the
 * line-to-line voltages the current loops control.
 */
template<typename T = float>
struct NpcMap {
    using scalar = T;                       ///< Scalar type
    static constexpr size_t num_duties = 4; ///< Duty channels

    using Command = VoltageCommand<T>;      ///< Pole-to-mid voltage command [V]
    using Feedback = ThreeLevelFeedback<T>; ///< Pole current, bus and midpoint

    /** @brief SwitchDuties and the modulation behind them. */
    struct Output {
        ColVec<num_duties, T> duties{};       ///< S1..S4 top→bottom duties in [0, 1]
        bool                  clipped{false}; ///< True if |m| was limited, or parked at 0 (no bus, a command not finite)
        T                     v_sat{};        ///< Pole voltage applied when clipped, for anti-windup: (m − m₀)·V_dc/2 [V], the NP offset excluded; 0 otherwise
        ThreeLevelDwells<T>   dwells{};       ///< P/O/N dwells behind the duties (e.g. midpoint current d_O·i)
        T                     m{};            ///< Unit modulator, the NP offset included
        T                     m0{};           ///< NP offset in @c m: 0 when balancing is off or has no lever
    };

    NpBalance<T> np_balance{}; ///< Neutral-point balancing: gain (≤ 0 → off) and |m₀| clamp

    /** @brief True if the balancing's settings are usable; it is off where they are not. */
    [[nodiscard]] constexpr bool valid() const { return np_balance.valid(); }

    /** @brief Voltage command → S1..S4 duties; with no bus or a command that is not finite, the O state, clipped. */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        const auto mod = three_level_modulator(cmd, fb, np_balance);
        // P=(1,1,0,0), O=(0,1,1,0), N=(0,0,1,1); complements S1↔S3, S2↔S4
        const auto d = three_level_pd_dwells(mod.m);
        return Output{
            .duties = ColVec<num_duties, T>{d.d_p, (d.d_p + d.d_o), (d.d_o + d.d_n), d.d_n},
            .clipped = mod.clipped,
            .v_sat = mod.clipped ? detail::finite_or_zero((mod.m - mod.m0) * fb.v_dc * static_cast<T>(0.5)) : T{0},
            .dwells = d,
            .m = mod.m,
            .m0 = mod.m0,
        };
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr NpcMap<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(SingleCurrentConverter<NpcMap<float>>);

} // namespace damp::power
