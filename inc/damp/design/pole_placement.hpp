// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file pole_placement.hpp
 * @brief Places the closed-loop poles of a state feedback or a filter: the kernels behind
 *        design::state_feedback's Poles, the placed filter of design::observer, and matlab::place
 *        and acker.
 *
 * @defgroup pole_placement Robust pole placement
 * @brief Placement of any spectrum in any admissible Jordan structure, the eigenvectors of several inputs kept apart
 *
 * For a controllable pair (A, B) and a desired closed-loop spectrum, find a
 * state-feedback gain K such that the eigenvalues of (A − B·K) equal the desired
 * poles. The gain follows from the closed loop's eigenvectors V, K = −W·V⁻¹, and with several
 * inputs they are free within a subspace of NU dimensions each (Klein & Moore, 1977). That
 * freedom goes to the condition number of V, which bounds how far the placed poles move with A, B,
 * and K. Each eigenvector is first picked farthest from those before it, then re-chosen in turn,
 * given the others, while ‖V⁻¹‖_F falls (separate_eigenvectors). The poles are exact however far
 * the sweeps run: that takes only an invertible V.
 *
 * A pole repeated more times than its eigenvectors allow goes on as Jordan chains, the shortest
 * that the pair (A, B) admits, or in the structure JordanPoles gives. JordanPoles also asks for
 * the searched objectives (search_eigenvectors).
 *
 * Everything here is design::detail: the gain alone is not a law. A law placed at a spectrum is
 * design::state_feedback(sys, [Ts,] Poles{…}, opts…), the same placement on the law's model, with
 * every option of an LQ design (a target, limits, integrators, a filter, a disturbance model,
 * delays), which runs as LQR, LQI, LQG, or LQGI. A filter placed at its error poles is
 * design::observer(plant, [Ts,] ObserverPoles{p, …}). MATLAB®'s bare gain is matlab::place or matlab::acker,
 * a PlaceResult, which no runtime takes.
 *
 * ## Time domain
 *
 * The kernels take the plant as a StateSpace, and the domain follows it:
 *
 * | Call | Plant | Poles | Gain |
 * |------|-------|-------|------|
 * | `detail::place(sys, poles)` | continuous (`sys.Ts == 0`) | s-plane | continuous K for ẋ = (A − BK)x |
 * | `detail::place(sys, poles)` | discrete (`sys.Ts > 0`) | z-plane | discrete K for x⁺ = (A − BK)x |
 * | `detail::place(sys, poles, Ts)` | continuous, sampled at Ts | s-plane | discrete K on the ZOH model, poles mapped by z = e^{s·Ts} |
 *
 * A trailing `Ts` only means "this continuous plant, sampled at Ts". A discrete plant
 * with a trailing `Ts` is refused (DesignStatus::invalid_sample_time), so a discrete
 * model is never discretized a second time.
 *
 * @see "Robust pole assignment in linear state feedback" (Kautsky, Nichols & Van Dooren, 1985),
 *      Int. J. Control 41(5), https://doi.org/10.1080/00207178508933420
 * @see "Eigenvalue-generalized eigenvector assignment with state feedback" (Klein & Moore, 1977)
 */

#include "damp/backend.hpp"
#include "damp/design/detail/pole_placement_design.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/complex.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {

namespace design {

/**
 * @struct PlaceResult
 * @brief Holds a placed gain: K, the achieved closed-loop poles e, and Ts.
 *
 * The bare gain, what matlab::place and matlab::acker return: a law placed at the same poles,
 * which a runtime runs, is design::state_feedback(sys, [Ts,] Poles{…}, opts…)
 * (`static constinit Law<kRes, float> law;`).
 * `e` holds eig(A − BK) computed from the gain, not the requested poles; `Ts` is the law's
 * sample time (0 for a continuous gain).
 *
 * @tparam NX Number of states
 * @tparam NU Number of inputs
 * @tparam T  Scalar type
 */
template<size_t NX, size_t NU, typename T = double>
struct [[nodiscard]] PlaceResult {
    Matrix<NU, NX, T>                 K{};                                 ///< The gain: u = −Kx
    damp::array<damp::complex<T>, NX> e{};                                 ///< Achieved closed-loop poles, eig(A − BK)
    bool                              success{false};                      ///< status == DesignStatus::ok
    DesignStatus                      status{DesignStatus::not_converged}; ///< ok, or why the design failed
    T                                 Ts{0};                               ///< Sample time of the law: 0 continuous, > 0 discrete

    /** @brief True when the design succeeded (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /**
     * @brief Returns whether the design succeeded and the closed loop is stable: every pole inside
     *        the unit circle (Ts > 0) or in the left half plane (Ts = 0).
     */
    [[nodiscard]] constexpr bool is_stable() const {
        if (!success) {
            return false;
        }
        for (size_t i = 0; i < NX; ++i) {
            if ((Ts > T{0}) ? (e[i].abs() >= T{1}) : (e[i].real() >= T{0})) {
                return false;
            }
        }
        return true;
    }

    template<typename U>
    constexpr PlaceResult<NX, NU, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/**
 * @ingroup pole_placement
 * @brief Robust pole placement: the gain K with eig(A − B·K) at @p poles, in the domain of @p sys
 *
 * A continuous plant takes s-plane poles and gives a continuous gain; a discrete plant
 * takes z-plane poles and gives a discrete gain. Multi-input (NU ≤ NX): the freedom
 * beyond the spectrum goes to eigenvector conditioning.
 * Complex poles come as adjacent conjugate pairs, named as complex values
 * (`place(sys, {damp::complex{-1.0, 2.0}, damp::complex{-1.0, -2.0}})`); a real pole
 * converts implicitly (`place(sys, {-1.0, -2.0})`). A pole repeated more than NU times takes
 * Jordan chains; with one input the repeat is one chain and the gain the unique (Ackermann) gain.
 *
 * The bare gain of matlab::place and matlab::acker; a law is design::state_feedback(sys, [Ts,]
 * Poles{…}, opts…), whose placement is place_on on the law's model.
 *
 * Two poles are the same pole when they agree to 64·ε relative to their magnitude, so
 * distinct poles are never merged, whatever their units. For a single input, nearly
 * repeated poles (agreeing to √ε relative) take the Ackermann gain. The achieved
 * eig(A − BK) is checked against the request before the design is reported as a success.
 *
 * Status: invalid_parameter if a pole is non-finite; not_placeable if the spectrum cannot
 * be assigned (an uncontrollable mode, a pole without its conjugate) or the
 * achieved poles miss the request by more than 5% (matched_poles); singular if B is rank-deficient.
 *
 * @param sys   Plant; only A and B are used
 * @param poles Desired closed-loop eigenvalues, adjacent conjugate pairs
 * @return PlaceResult with K, e = eig(A − BK), and Ts = sys.Ts
 *
 */
template<StateSpaceModel Sys>
constexpr PlaceResult<Sys::states, Sys::inputs, typename Sys::scalar> place(
    const Sys&                                                           sys,
    const damp::array<damp::complex<typename Sys::scalar>, Sys::states>& poles
) {
    using T = Sys::scalar;
    return detail::place_on(sys, PlacedPoles<Sys::states, T>{.poles = poles});
}

/**
 * @ingroup pole_placement
 * @brief Pole placement for a continuous plant sampled at `Ts`: s-plane poles, discrete gain
 *
 * ZOH-discretizes @p sys at @p Ts, maps each pole to z = e^{s·Ts}, and places on the
 * sampled pair, so the gain deploys at Ts with the closed-loop poles chosen in rad/s.
 * A discrete @p sys is refused with DesignStatus::invalid_sample_time (it is already
 * sampled; pass z-plane poles to place(sys, poles) instead), as is Ts ≤ 0 or non-finite.
 *
 * @param sys   Continuous plant (sys.Ts == 0)
 * @param poles Desired continuous closed-loop poles (s-plane), adjacent conjugate pairs
 * @param Ts    [s] Sample period of the law
 * @return PlaceResult with the discrete K, e = eig(A_d − B_d K) (z-plane) and Ts
 */
template<StateSpaceModel Sys>
constexpr PlaceResult<Sys::states, Sys::inputs, typename Sys::scalar> place(
    const Sys&                                                           sys,
    const damp::array<damp::complex<typename Sys::scalar>, Sys::states>& poles,
    typename Sys::scalar                                                 Ts
) {
    constexpr size_t NX = Sys::states;
    constexpr size_t NU = Sys::inputs;
    using T = Sys::scalar;
    Sys                sampled{};
    const DesignStatus status = detail::sample_plant(sys, Ts, sampled);
    if (status != DesignStatus::ok) {
        return detail::refused<PlaceResult<NX, NU, T>>(status);
    }
    if (!detail::finite_poles(poles)) { // before the map, which takes Re s = −∞ to a deadbeat z = 0
        return detail::refused<PlaceResult<NX, NU, T>>(DesignStatus::invalid_parameter);
    }
    return detail::place_on(sampled, PlacedPoles<NX, T>{.poles = detail::poles_s_to_z(poles, Ts)});
}

} // namespace detail

} // namespace design

} // namespace damp
