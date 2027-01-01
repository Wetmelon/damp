// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file network.hpp
 * @brief Builds Foster and Cauer thermal networks as plants, from the R and τ or the R and C of a datasheet.
 *
 * They fit a power module, a motor winding, and a heatsink alike:
 * - foster_network and cauer_network: the rise above a reference, one input (power) and one output,
 *   which thermal::JunctionEstimator steps over a case reading;
 * - cauer_ambient_network: absolute temperatures with the ambient as an input, whose junction
 *   temperature a filter estimates from another node's reading: design::kalman on the network, run
 *   by FixedGainObserver (the fixed steady-state gain) or KalmanFilter (the recursive filter).
 *
 * Each is nullopt where a resistance, a capacitance or a time constant cannot be used, as
 * discretize is on a plant it cannot sample.
 *
 * Example: the junction temperature from a case NTC
 * @code
 * #include "damp/thermal/network.hpp"
 * #include "damp/estimation/kalman.hpp"
 * #include "damp/estimation/fixed_gain_observer.hpp"
 *
 * using namespace damp;
 *
 * constexpr double kTs = 1e-3;
 * constexpr auto network = thermal::cauer_ambient_network<1>(damp::array{0.4, 0.6}, damp::array{0.02, 0.1}); // node 1 is the case
 * static_assert(network.has_value());
 * // Q is a density, K²/s on each node; R is one reading's variance, K²
 * constexpr auto kf = design::kalman(*network, kTs, design::KalmanNoise{.Q = diag(10.0, 1.0), .R = 1.0});
 * static_assert(kf.success);
 *
 * static constinit FixedGainObserver obs{kf.as<float>()}; // the fixed gain; KalmanFilter for a recursive P
 * // tick: obs.predict(ColVec{p_watts, t_ambient});
 * //       obs.update(ColVec{t_case_ntc});
 * // float tj = obs.state()[0];
 * @endcode
 *
 * @see "Heat Transfer" (Incropera & DeWitt) for RC thermal-network modelling
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp" // IWYU pragma: export

namespace damp::thermal {

/**
 * @brief Builds a Foster network from the R and τ pairs of a datasheet: the rise above a reference.
 * @param R   [K/W] section thermal resistances (each finite; a transfer path's fit may have negative ones)
 * @param tau [s]   section time constants (each > 0)
 * @return Continuous StateSpace<N, 1, 1, T>; nullopt if any tau ≤ 0, or any R or tau is not finite
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<StateSpace<N, 1, 1, T>> foster_network(const damp::array<T, N>& R, const damp::array<T, N>& tau) {
    StateSpace<N, 1, 1, T> sys{};
    for (size_t i = 0; i < N; ++i) {
        if (!damp::isfinite(R[i]) || !damp::finite_positive(tau[i])) {
            return damp::nullopt;
        }
        sys.A(i, i) = -T{1} / tau[i];
        sys.B(i, 0) = R[i] / tau[i];
        sys.C(0, i) = T{1};
    }
    return sys;
}

namespace detail {

/**
 * @brief Fills the Cauer ladder's A and its power and ambient columns of B.
 *
 * Shared by the grounded and the ambient ladders. Returns false
 * (and leaves @p A / @p B unchanged) if any R or C is non-positive or non-finite.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool fill_cauer_ambient_ab(
    const damp::array<T, N>& R,
    const damp::array<T, N>& C,
    Matrix<N, N, T>&         A,
    Matrix<N, 2, T>&         B
) {
    for (size_t i = 0; i < N; ++i) {
        if (!damp::finite_positive(R[i]) || !damp::finite_positive(C[i])) {
            return false;
        }
    }
    A = Matrix<N, N, T>{};
    B = Matrix<N, 2, T>{};
    // Couplings between adjacent nodes via R[i] (i = 0..N-2).
    for (size_t i = 0; i + 1 < N; ++i) {
        const T g = T{1} / R[i];
        A(i, i) -= g / C[i];
        A(i, i + 1) += g / C[i];
        A(i + 1, i) += g / C[i + 1];
        A(i + 1, i + 1) -= g / C[i + 1];
    }
    // Last node returns to ambient through R[N-1]:
    //   C_{N-1} \dot T_{N-1} += -(T_{N-1} - T_amb)/R_{N-1}
    // so A picks up -1/(R C) and B(:,1) picks up +1/(R C).
    const T g_amb = (T{1} / R[N - 1]) / C[N - 1];
    A(N - 1, N - 1) -= g_amb;
    B(0, 0) = T{1} / C[0]; // power [W] at the junction node
    B(N - 1, 1) = g_amb;   // ambient temperature input
    return true;
}

} // namespace detail

/**
 * @brief Builds a Cauer ladder from resistances and heat capacities: the rise above a reference.
 * @param R [K/W] stage resistances (each > 0)
 * @param C [J/K] node capacitances (each > 0)
 * @return Continuous StateSpace<N, 1, 1, T>; nullopt if any R or C is not finite and positive
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<StateSpace<N, 1, 1, T>> cauer_network(const damp::array<T, N>& R, const damp::array<T, N>& C) {
    StateSpace<N, 1, 1, T> sys{};
    Matrix<N, 2, T>        B{};
    if (!detail::fill_cauer_ambient_ab(R, C, sys.A, B)) {
        return damp::nullopt;
    }
    sys.B(0, 0) = B(0, 0); // the power column; the ambient end is the grounded reference
    sys.C(0, 0) = T{1};
    return sys;
}

/**
 * @brief Builds a Cauer ladder in absolute temperature, with the ambient as an input.
 *
 * Physical ladder: series thermal resistance @f$ R_i @f$ from node @f$ i @f$ to
 * node @f$ i+1 @f$ (or to ambient for @f$ i = N-1 @f$) and shunt capacitance
 * @f$ C_i @f$ at each node. States are absolute node temperatures; inputs are
 * @f$ u = [P,\, T_{\mathrm{amb}}]^\top @f$ (power at node 0, ambient at the
 * far end). The outputs are the temperatures of the nodes in @p Nodes: 0 is the
 * junction, @f$ N-1 @f$ the case or heatsink end.
 *
 * @f[
 *   C_i\dot T_i = \frac{T_{i-1}-T_i}{R_{i-1}}
 *     - \frac{T_i - T_{i+1}}{R_i}\ (+\,P\ \text{at node 0}),
 * @f]
 * with @f$ T_N \equiv T_{\mathrm{amb}} @f$. Steady state:
 * @f$ T_0 = T_{\mathrm{amb}} + P\sum_i R_i @f$.
 *
 * Process noise enters every node's temperature (@f$ G = I_N @f$), so design::kalman on this
 * network and a sample time takes a density in K²/s per node.
 *
 * Continuous (@f$ T_s = 0 @f$); discretize with discretize (ZOH is exact
 * for piecewise-constant power and ambient).
 *
 * @code
 * const auto junction = thermal::cauer_ambient_network(R, C);       // y = the junction, node 0
 * const auto sensed   = thermal::cauer_ambient_network<1>(R, C);    // y = node 1's temperature
 * const auto two_ntcs = thermal::cauer_ambient_network<1, 2>(R, C); // y = nodes 1 and 2
 * @endcode
 *
 * @tparam Nodes The nodes measured, in the outputs' order; none is the junction, node 0
 * @param R [K/W] stage resistances (R[N-1] to ambient; each > 0)
 * @param C [J/K] node capacitances (each > 0)
 * @return Continuous StateSpace<N, 2, NY, T, N, NY>; nullopt if any R or C is not finite and positive
 */
template<size_t... Nodes, size_t N, typename T>
    requires((Nodes < N) && ...)
[[nodiscard]] constexpr auto cauer_ambient_network(const damp::array<T, N>& R, const damp::array<T, N>& C) {
    if constexpr (sizeof...(Nodes) == 0) {
        return cauer_ambient_network<0>(R, C);
    } else {
        constexpr size_t NY = sizeof...(Nodes);

        StateSpace<N, 2, NY, T, N, NY> sys{}; // G = I_N, H = I by default
        if (!detail::fill_cauer_ambient_ab(R, C, sys.A, sys.B)) {
            return damp::optional<StateSpace<N, 2, NY, T, N, NY>>{};
        }
        size_t row = 0;
        ((sys.C(row++, Nodes) = T{1}), ...);
        return damp::optional<StateSpace<N, 2, NY, T, N, NY>>{sys};
    }
}

} // namespace damp::thermal
