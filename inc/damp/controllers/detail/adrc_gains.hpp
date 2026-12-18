// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/adrc.hpp"

/**
 * @file adrc_gains.hpp
 * @brief What ADRCController ticks on: its bandwidths, b₀ and PD gains at the fixed sample period,
 *        and where its ESO's maps live, as members or as the constants of a `constexpr` design's Law<kRes, T>
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/siso_command.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/math/math.hpp"

namespace damp {
namespace detail {

/** @brief Which of the ADRC's optional members an Off stands in for (Off, maybe). */
enum class AdrcSlot : uint8_t {
    adrc_derivative, ///< ADRCGainSet's K_d (a first-order law, NX = 1)
};

} // namespace detail

namespace design {
namespace detail {

using ::damp::detail::AdrcSlot;

} // namespace detail
} // namespace design
} // namespace damp

namespace damp::detail {

/**
 * @brief 1/b₀, the factor the tick scales the control law by, formed where b₀ is set; nullopt for a
 *        b₀ the law cannot divide by: zero, not finite, or subnormal (invertible())
 */
template<typename T>
[[nodiscard]] constexpr damp::optional<T> adrc_inverse_gain(T b0) {
    if (!invertible(b0)) {
        return damp::nullopt;
    }
    return T{1} / b0;
}

/**
 * @brief An ADRCController's gains, its fixed sample period and its PD gains: the members an
 *        ADRCController holds, or the constants of a `constexpr` design's Law<kRes, T>
 */
template<size_t NX, typename T, SisoShape Shape = SisoShape{}>
struct ADRCGainSet {
    static constexpr SisoShape siso = Shape; ///< The command's limits held, and whether the design was checked

    T                                                                    wc{T{0}};     ///< [rad/s] Controller bandwidth ω_c
    T                                                                    wo{T{0}};     ///< [rad/s] Observer bandwidth ω_o
    T                                                                    b0{T{0}};     ///< Plant gain b₀
    T                                                                    inv_b0{T{0}}; ///< 1/b₀, which the tick scales the control law by, formed where b₀ is set
    T                                                                    Kp{T{0}};     ///< Proportional gain (ω_c or ω_c²)
    [[no_unique_address]] maybe<(NX == 2), T, AdrcSlot::adrc_derivative> Kd{};         ///< Derivative gain 2ω_c: none on a first-order law, whose K_d is 0
    T                                                                    Ts{T{0}};     ///< [s] The tick's period, which set_gains designs at
};

/** @brief The gain set of a design @p r (an ADRCResult, or another law's set), in the scalar @p T; its 1/b₀ is 0 where the law cannot divide by b₀ (adrc_inverse_gain). */
template<size_t NX, typename T, SisoShape Shape = SisoShape{}, typename G, typename R>
[[nodiscard]] constexpr ADRCGainSet<NX, T, Shape> adrc_gain_set(const G& gains, const R& r) {
    const T                   b0 = static_cast<T>(gains.b0);
    ADRCGainSet<NX, T, Shape> set{.wc = static_cast<T>(gains.wc), .wo = static_cast<T>(gains.wo), .b0 = b0, .inv_b0 = adrc_inverse_gain(b0).value_or(T{0}), .Kp = static_cast<T>(r.Kp), .Ts = static_cast<T>(r.Ts)};
    if constexpr (NX == 2) {
        set.Kd = static_cast<T>(r.Kd);
    }
    return set;
}

} // namespace damp::detail

/** @brief 1/b₀ under the designs' own detail: design::adrc refuses a b₀ as the runtime's set_gains does. */
namespace damp::design::detail {

using ::damp::detail::adrc_inverse_gain;

} // namespace damp::design::detail
