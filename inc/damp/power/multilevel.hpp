// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file multilevel.hpp
 * @brief Shared three-level PD dwells, NP balance (one pole and three), and pole voltage helpers
 *
 * Gate maps live on NpcMap / AnpcMap / TTypeMap (@c modulate).
 * This header is the common front half: unit @f$ m @f$ → P/O/N dwells and NP offset.
 *
 * NP balance comes in two shapes. A single leg against the midpoint uses a
 * per-leg offset (@ref damp::power::three_level_np_offset on scalars, inside the maps). A
 * three-phase three-wire converter uses one shared zero-sequence offset for all
 * three poles (@ref damp::power::three_level_np_offset and
 * @ref damp::power::three_level_modulator on `ColVec<3>`): line-to-line voltages are untouched, so the
 * balancing never disturbs the current loops.
 *
 * Phase-disposition (PD) carriers, centre-aligned: in one PWM period the pole
 * uses two states only, the active rail (P for @f$ m \ge 0 @f$, N otherwise) as a
 * centred pulse and O for the rest:
 *
 * @f[
 *   m \ge 0:\ d_P=m,\ d_O=1-m,\ d_N=0;\qquad
 *   m < 0:\ d_N=-m,\ d_O=1+m,\ d_P=0.
 * @f]
 *
 * Sign conventions shared by the maps: @c v_mid is the midpoint measured from
 * the negative rail N (ideal @f$ V_{dc}/2 @f$); the pole current @c i is positive
 * out of the pole terminal into the filter / load.
 *
 * @see "Pulse Width Modulation for Power Converters: Principles and Practice"
 *      (Holmes & Lipo, 2003), §11
 * @see "A Comprehensive Study of Neutral-Point Voltage Balancing Problem in
 *      Three-Level Neutral-Point-Clamped Voltage Source PWM Inverters"
 *      (Celanovic & Boroyevich, 2000)
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/power/concepts.hpp"

namespace damp::power {

/**
 * @brief P/O/N dwell fractions for one pole (sum to 1 in the linear region)
 */
template<typename T = float>
struct ThreeLevelDwells {
    T d_p{T{0}}; ///< Time fraction at positive rail (P)
    T d_o{T{1}}; ///< Time fraction at mid (O)
    T d_n{T{0}}; ///< Time fraction at negative rail (N)
};

/**
 * @brief Phase-disposition (PD) dwell map for one pole
 * @param m Unit modulator in [−1, 1]
 * @return The P, O and N dwells
 */
template<typename T = float>
[[nodiscard]] constexpr ThreeLevelDwells<T> three_level_pd_dwells(T m) {
    if (m >= T{0}) {
        return ThreeLevelDwells<T>{
            .d_p = m,
            .d_o = T{1} - m,
            .d_n = T{0},
        };
    }
    return ThreeLevelDwells<T>{
        .d_p = T{0},
        .d_o = T{1} + m,
        .d_n = -m,
    };
}

/** @brief Neutral-point balancing of a three-level converter, the setting of NpcMap, AnpcMap and the three-phase modulator. */
template<typename T = float>
struct NpBalance {
    T k_np{static_cast<T>(0.5)};    ///< Gain of the offset on the midpoint's error over V_dc/2 [-] (≤ 0 → off)
    T m0_max{static_cast<T>(0.15)}; ///< |m₀| clamp, of V_dc/2 [-] (0 → off)

    /** @brief True if both are finite and the clamp is not negative; balancing is off otherwise. */
    [[nodiscard]] constexpr bool valid() const { return damp::isfinite(k_np) && damp::finite_non_negative(m0_max); }

    /** @brief The same settings in the scalar @p U. */
    template<typename U>
    [[nodiscard]] constexpr NpBalance<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief The measurements of one three-level pole. */
template<typename T = float>
struct ThreeLevelFeedback {
    T i{};     ///< Pole current, positive out of the pole [A] (its sign only)
    T v_dc{};  ///< Full DC bus [V] (P to N)
    T v_mid{}; ///< Midpoint voltage from the negative rail [V] (ideal V_dc/2)
};

/** @brief The measurements of three three-level poles on one split bus. */
template<typename T = float>
struct ThreePhaseThreeLevelFeedback {
    ColVec<3, T> i_abc{}; ///< Pole currents, positive out of the pole [A]
    T            v_dc{};  ///< Full DC bus [V] (P to N)
    T            v_mid{}; ///< Midpoint voltage from the negative rail [V] (ideal V_dc/2)
};

namespace detail {

/** @brief 1/(V_dc/2), the scale of the unit modulators, formed once per tick; 0 without a bus. */
template<typename T>
[[nodiscard]] constexpr T inverse_half_bus(T v_dc) {
    return damp::finite_positive(v_dc) ? T{2} / v_dc : T{0};
}

/** @brief The balancing's demand k_np·e, e = (V_dc/2 − v_mid)/(V_dc/2); 0 when it is off or there is no bus. */
template<typename T>
[[nodiscard]] constexpr T np_demand(T v_dc, T v_mid, T inv_half, const NpBalance<T>& np) {
    if (!damp::finite_positive(inv_half) || !damp::finite_positive(np.m0_max) || !damp::finite_positive(np.k_np)) {
        return T{0};
    }
    return np.k_np * (((v_dc * static_cast<T>(0.5)) - v_mid) * inv_half);
}

/** @brief three_level_np_offset given 1/(V_dc/2). */
template<typename T>
[[nodiscard]] constexpr T np_offset(T m_ref, const ThreeLevelFeedback<T>& fb, const NpBalance<T>& np, T inv_half) {
    const T raw = detail::np_demand(fb.v_dc, fb.v_mid, inv_half, np) * static_cast<T>(damp::sgn(m_ref) * damp::sgn(fb.i));
    if (!damp::isfinite(raw) || !damp::isfinite(fb.i) || !damp::isfinite(np.m0_max)) {
        return T{0};
    }
    // An offset that opposes m_ref stops at m = 0.
    const T m0_max = damp::max(np.m0_max, T{0});
    const T stop = (raw * m_ref < T{0}) ? damp::min(m0_max, damp::abs(m_ref)) : m0_max;
    return damp::clamp(raw, -stop, stop);
}

/** @brief three_level_np_offset of three poles, given 1/(V_dc/2). */
template<typename T>
[[nodiscard]] constexpr T np_offset(const ColVec<3, T>& m_ref, const ThreePhaseThreeLevelFeedback<T>& fb, const NpBalance<T>& np, T inv_half) {
    const T demand = detail::np_demand(fb.v_dc, fb.v_mid, inv_half, np);
    T       lever{0};
    T       i_sum{0};
    T       m_hi = m_ref[0];
    T       m_lo = m_ref[0];
    for (size_t k = 0; k < 3; ++k) {
        lever += static_cast<T>(damp::sgn(m_ref[k])) * fb.i_abc[k];
        i_sum += damp::abs(fb.i_abc[k]);
        m_hi = damp::max(m_hi, m_ref[k]);
        m_lo = damp::min(m_lo, m_ref[k]);
    }
    if (!(i_sum > T{0}) || !damp::isfinite(np.m0_max)) {
        return T{0};
    }
    const T raw = demand * (lever / i_sum);
    if (!damp::isfinite(raw)) {
        return T{0};
    }
    const T m0_max = damp::max(np.m0_max, T{0});
    const T room_up = damp::max(T{0}, T{1} - m_hi);
    const T room_down = damp::min(T{0}, T{-1} - m_lo);
    return damp::clamp(damp::clamp(raw, -m0_max, m0_max), room_down, room_up);
}

} // namespace detail

/**
 * @brief Neutral-point offset m₀ added to the unit modulator m_ref
 *
 * The pole draws @f$ d_O\,i = (1-|m|)\,i @f$ out of the midpoint on average,
 * which lowers @c v_mid. An offset changes that draw by
 * @f$ -\mathrm{sign}(m)\,m_0\,i @f$, so
 * @f$ m_0 = k_{np}\,e\,\mathrm{sign}(m_{ref})\,\mathrm{sign}(i) @f$ with
 * @f$ e = (V_{dc}/2 - v_{mid})/(V_{dc}/2) @f$ always moves the midpoint toward
 * @f$ V_{dc}/2 @f$. An offset that opposes @f$ m_{ref} @f$ stops at @f$ m = 0 @f$
 * (maximum O dwell); past it @f$ |m| @f$ grows again and the correction reverses.
 * Zero when @f$ m_{ref} = 0 @f$ or @f$ i = 0 @f$ (no lever).
 *
 * Two legs of an H-bridge (@f$ -m_{ref}, -i @f$) get the same @f$ m_0 @f$, so
 * the offset is common-mode there. On a single leg against the midpoint it is a
 * voltage disturbance that the current loop sees.
 *
 * @param m_ref Unit modulator before the offset (pole-to-mid / (V_dc/2))
 * @param fb    Pole current, bus and midpoint
 * @param np    Balancing gain and |m₀| clamp
 * @return m₀ (0 without a bus, gain or lever, or with a reading that is not finite)
 */
template<typename T = float>
[[nodiscard]] constexpr T three_level_np_offset(T m_ref, const ThreeLevelFeedback<T>& fb, const NpBalance<T>& np) {
    return detail::np_offset(m_ref, fb, np, detail::inverse_half_bus(fb.v_dc));
}

/**
 * @brief Unit modulator of one three-level pole
 */
template<typename T = float>
struct ThreeLevelModulation {
    T    m{};            ///< Unit modulator in [−1, 1] (NP offset included)
    T    m0{};           ///< NP offset contained in @c m
    bool clipped{false}; ///< True if m_ref + m₀ was clamped to [−1, 1] (or parked at 0)
};

/**
 * @brief Unit modulator of one pole from its pole-to-mid voltage command, with neutral-point balancing
 *
 * @f$ m = \mathrm{sat}_{[-1,1]}(v_{cmd}/(V_{dc}/2) + m_0) @f$, assuming a balanced
 * bus for the scaling.
 *
 * @param cmd Desired pole voltage relative to mid [V]
 * @param fb  Pole current, bus and midpoint
 * @param np  Balancing gain and |m₀| clamp
 * @return {m, m₀, clipped}; V_dc not finite and positive, or a command not finite → m = 0, clipped
 */
template<typename T = float>
[[nodiscard]] constexpr ThreeLevelModulation<T>
three_level_modulator(const VoltageCommand<T>& cmd, const ThreeLevelFeedback<T>& fb, const NpBalance<T>& np) {
    const T inv_half = detail::inverse_half_bus(fb.v_dc);
    const T m_ref = cmd.v * inv_half;
    if (!damp::finite_positive(inv_half) || !damp::isfinite(m_ref)) {
        return ThreeLevelModulation<T>{.m = T{0}, .m0 = T{0}, .clipped = true};
    }
    const T m0 = detail::np_offset(m_ref, fb, np, inv_half);
    const T raw = m_ref + m0;
    const T m = damp::clamp(raw, T{-1}, T{1});
    return ThreeLevelModulation<T>{.m = m, .m0 = m0, .clipped = detail::clamp_cut(m, raw)};
}

/**
 * @brief Shared zero-sequence NP offset m₀ for three three-level poles (three-phase, three-wire)
 *
 * Averaged over a PWM period the poles draw
 * @f$ i_o = \sum_x (1 - |m_x|)\,i_x = -\sum_x |m_x|\,i_x @f$ out of the midpoint
 * (@f$ \sum_x i_x = 0 @f$), and @f$ 2C\,\dot v_{mid} = -i_o @f$ for two equal bus
 * capacitors. A common offset @f$ m_0 @f$ on all three modulators changes that
 * draw by @f$ -m_0 S @f$ with lever @f$ S = \sum_x \mathrm{sign}(m_x)\,i_x @f$, so
 * @f[
 *   m_0 = k_{np}\, e\, \frac{S}{\sum_x |i_x|},
 *   \qquad e = \frac{V_{dc}/2 - v_{mid}}{V_{dc}/2},
 * @f]
 * always moves the midpoint toward @f$ V_{dc}/2 @f$. The lever is normalized by
 * @f$ \sum_x |i_x| @f$, so @f$ k_{np} @f$ is dimensionless and the correction
 * fades where the poles have no authority (light load, @f$ S \approx 0 @f$).
 * The offset is clamped to @f$ \pm m_{0,\max} @f$ and to the headroom that keeps
 * every pole in [−1, 1] (never pushing a pole further out than it already is).
 * Zero-sequence only: line-to-line voltages, hence the currents, are unchanged.
 *
 * @param m_ref Unit modulators before the offset (pole-to-mid / (V_dc/2)), any
 *              zero-sequence (SVPWM, DPWM) already included
 * @param fb    Pole currents, bus and midpoint
 * @param np    Balancing gain and |m₀| clamp
 * @return m₀ (0 without a bus, gain, current, or headroom)
 *
 * @see "A Comprehensive Study of Neutral-Point Voltage Balancing Problem in
 *      Three-Level Neutral-Point-Clamped Voltage Source PWM Inverters"
 *      (Celanovic & Boroyevich, 2000)
 */
template<typename T = float>
[[nodiscard]] constexpr T three_level_np_offset(const ColVec<3, T>& m_ref, const ThreePhaseThreeLevelFeedback<T>& fb, const NpBalance<T>& np) {
    return detail::np_offset(m_ref, fb, np, detail::inverse_half_bus(fb.v_dc));
}

/**
 * @brief Unit modulators of three three-level poles sharing one NP offset
 */
template<typename T = float>
struct ThreePhaseThreeLevelModulation {
    ColVec<3, T> m{};            ///< Unit modulators in [−1, 1] (shared NP offset included)
    T            m0{};           ///< Shared NP offset contained in every @c m
    bool         clipped{false}; ///< True if a pole was clamped to [−1, 1] (or parked at 0)
};

/**
 * @brief Unit modulators of three poles from their pole-to-mid voltage commands, with shared neutral-point balancing
 *
 * @f$ m_x = \mathrm{sat}_{[-1,1]}(v_x/(V_{dc}/2) + m_0) @f$ with one
 * @f$ m_0 @f$ from @ref three_level_np_offset for all three poles. Feed each
 * @f$ m_x @f$ to @ref three_level_pd_dwells (or the maps' gate patterns).
 *
 * With one @c CurrentStage per phase, set @c k_np = 0 on the maps and pass
 * @f$ m_0 V_{dc}/2 @f$ as the stages' voltage feedforward instead, with
 * @f$ m_0 @f$ from the previous tick's modulators (the midpoint is slow).
 *
 * @param v_abc Pole-to-mid voltage commands [V] (zero-sequence of choice included)
 * @param fb    Pole currents, bus and midpoint
 * @param np    Balancing gain and |m₀| clamp
 * @return {m, m₀, clipped}; V_dc not finite and positive, or a command not finite → m = 0, clipped
 */
template<typename T = float>
[[nodiscard]] constexpr ThreePhaseThreeLevelModulation<T>
three_level_modulator(const ColVec<3, T>& v_abc, const ThreePhaseThreeLevelFeedback<T>& fb, const NpBalance<T>& np) {
    const T            inv_half = detail::inverse_half_bus(fb.v_dc);
    const ColVec<3, T> m_ref = v_abc * inv_half;
    if (!damp::finite_positive(inv_half) || !mat::all_of(m_ref, [](T m) { return damp::isfinite(m); })) {
        return ThreePhaseThreeLevelModulation<T>{.m = {}, .m0 = T{0}, .clipped = true};
    }
    const T                           m0 = detail::np_offset(m_ref, fb, np, inv_half);
    ThreePhaseThreeLevelModulation<T> out{.m = {}, .m0 = m0, .clipped = false};
    for (size_t k = 0; k < 3; ++k) {
        const T raw = m_ref[k] + m0;
        out.m[k] = damp::clamp(raw, T{-1}, T{1});
        out.clipped = out.clipped || detail::clamp_cut(out.m[k], raw);
    }
    return out;
}

/**
 * @brief Average pole-to-negative voltage [V]: N = 0, O = v_mid, P = V_dc
 */
template<typename T = float>
[[nodiscard]] constexpr T three_level_pole_to_neg(const ThreeLevelDwells<T>& d, T v_dc, T v_mid) {
    return (d.d_p * v_dc) + (d.d_o * v_mid);
}

/**
 * @brief Average pole-to-mid voltage [V]: on a balanced bus P = V_dc/2, O = 0, N = −V_dc/2
 */
template<typename T = float>
[[nodiscard]] constexpr T three_level_pole_to_mid(const ThreeLevelDwells<T>& d, T v_dc, T v_mid) {
    return three_level_pole_to_neg(d, v_dc, v_mid) - v_mid;
}

} // namespace damp::power
