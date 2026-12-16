// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file totem_pole.hpp
 * @brief Totem-pole bridgeless PFC map (TotemPoleMap)
 *
 * Layer 3 only: same CCM boost plant inverse as BoostMap, plus slow-leg
 * polarity fan-out. Use `CurrentStage<TotemPoleMap<float>>`; outer bus /
 * line template and near-ZC blanking compose above.
 *
 * The map works in rectified (boost-equivalent) quantities: @c v_in = |v_ac|,
 * @c i = |i_L|, and the HF duty is the active (boost) switch's: the low-side HF
 * device for @f$ v_{ac} > 0 @f$, the high-side one for @f$ v_{ac} < 0 @f$; the
 * other HF device is its synchronous rectifier. Power factor comes from the
 * current reference above (@f$ i^* = G\,|v_{ac}| @f$); this map only inverts
 * the boost plant, @f$ d = 1 - (|v_{ac}| - v)/V_{out} @f$ (input-voltage feedforward).
 *
 * Classic diode-bridge + HF boost PFC uses BoostMap directly
 * (@c v_in = @f$ |v_{\mathrm{ac}}| @f$).
 *
 * @see "Average Current Mode Control of Switching Power Supplies" (Dixon, 1990)
 * @see "Duty-Ratio Feedforward for Digitally Controlled Boost PFC Converters"
 *      (Van de Sype et al., 2005)
 * @see CurrentStage
 * @see BoostMap
 */

#include "damp/backend.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/boost.hpp"    // IWYU pragma: export
#include "damp/power/concepts.hpp" // IWYU pragma: export
#include "damp/toolbox/bounds.hpp"

namespace damp::power {

/**
 * @brief AC line polarity for totem-pole slow (LF) leg
 *
 * Firmware sets this from ZCD / PLL; near-ZC blanking is composed above the stage.
 */
enum class AcPolarity : uint8_t {
    Negative = 0, ///< v_ac < 0: slow high-side ON; HF high-side active
    Positive = 1, ///< v_ac > 0: slow low-side ON; HF low-side active
};

/**
 * @brief Totem-pole bridgeless map — boost plant + slow-leg polarity fan-out
 *
 * The first `Nb` duties are the HF active duty (equal), the last the slow leg's high side, 0 or 1.
 *
 * @tparam T  Scalar type
 * @tparam Nb Interleaved HF bridges. Timer carriers at φₖ = 2πk/Nb.
 */
template<typename T = float, size_t Nb = 1>
struct TotemPoleMap {
    static_assert(Nb >= 1, "TotemPoleMap Nb (HF bridges) must be >= 1");

    using scalar = T;                            ///< Scalar type
    static constexpr size_t num_duties = Nb + 1; ///< Duty channels

    using Command = VoltageCommand<T>;          ///< Averaged inductor-voltage command, in boost-equivalent quantities
    using Output = SwitchDuties<num_duties, T>; ///< [0..Nb) = the HF active switch, [Nb] = the slow leg's high side, 0 or 1

    /** @brief DcDcFeedback in boost-equivalent quantities, and the line's polarity. */
    struct Feedback {
        T          i{};                            ///< Period-average |i_L| (rectified) [A]
        T          v_in{};                         ///< Boost-equivalent input [V] (≥ 0); typically |v_ac|
        T          v_out{};                        ///< DC bulk [V] (> 0)
        AcPolarity polarity{AcPolarity::Positive}; ///< Line polarity, for the slow leg
    };

    Bounds<1, T> duty_limits{.lower = T{0}, .upper = static_cast<T>(0.98)}; ///< The HF active switch's duty limits, fraction of the period; give both ends

    /** @brief True if the duty limits are usable: finite, 0 ≤ lower < upper ≤ 1. */
    [[nodiscard]] constexpr bool valid() const { return detail::duty_limits_valid(duty_limits); }

    /** @brief The slow leg's high-side duty: 1 on the negative half-cycle, 0 on the positive. */
    [[nodiscard]] static constexpr T slow_high_duty(AcPolarity p) {
        return (p == AcPolarity::Negative) ? T{1} : T{0};
    }

    /** @brief The boost's CCM inverse d = 1 − (V_in − v)/Vₒ (BoostMap::duty_ff). */
    [[nodiscard]] static constexpr T duty_ff(T v_in, T v_out, T v = T{0}) {
        return BoostMap<T, 1>::duty_ff(v_in, v_out, v);
    }

    /**
     * @brief Voltage command → HF duties (BoostMap::modulate) and the slow leg from the line polarity
     *
     * With V_out not finite and positive, limits that are not usable, or a reading or a command that
     * is not finite, the HF duty is 0, which turns off the active switch only. Its complement, the
     * synchronous rectifier, is then on for the whole period and ties a charged output to the line
     * through L: gate both HF devices off on the same readings.
     */
    [[nodiscard]] constexpr Output modulate(const Command& cmd, const Feedback& fb) const {
        const auto hf = BoostMap<T>{.duty_limits = duty_limits}.modulate(cmd, {.i = fb.i, .v_in = fb.v_in, .v_out = fb.v_out});

        Output out{.duties = ColVec<num_duties, T>::constant(hf.duties[0]), .clipped = hf.clipped, .v_sat = hf.v_sat};
        out.duties[Nb] = slow_high_duty(fb.polarity);
        return out;
    }

    /** @brief The same map in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr TotemPoleMap<U, Nb> as() const {
        return detail::convert<T, U>(*this);
    }
};

static_assert(SingleCurrentConverter<TotemPoleMap<float>>);
static_assert(SingleCurrentConverter<TotemPoleMap<float, 2>>);
static_assert(TotemPoleMap<float, 2>::num_duties == 3);

} // namespace damp::power
