// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private: a public header that exports it provides its names

/**
 * @file placed_design.hpp
 * @brief The gain of a state-feedback design that no cost gives: placed at Poles or given as a
 *        Gain, on the law's model (placed_or_given_law_design), and the compile-time checks of
 *        their sizes. The filter of a design, from a KalmanNoise, ObserverPoles or an ObserverGain,
 *        is design::observer's (estimation/observer.hpp: filter_design)
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/law_detail.hpp"
#include "damp/controllers/detail/lq_cost.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/detail/sampled_model.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/poles.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/placed_filter.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

namespace damp {
namespace design {
namespace detail {

/**
 * @brief Poles lists the count its gain places: the plant's states plus the integrators. A
 *        compile error otherwise, the two counts its template arguments.
 */
template<size_t kPolesExpected, size_t kPolesGiven>
consteval bool controller_pole_count() {
    static_assert(
        kPolesExpected == kPolesGiven,
        "Poles lists one pole per plant state and per integrator of an IntegralAction (the comparison: that count == the poles listed). "
        "An InputDelay's delay states take theirs at 0, and a disturbance model's states none."
    );
    return kPolesExpected == kPolesGiven;
}

/**
 * @brief A Gain's K is sized to the law's model: one row per input, one column per plant state,
 *        then per delay state of an InputDelay, then per integrator. A compile error otherwise, the
 *        sizes its template arguments.
 */
template<size_t kRowsExpected, size_t kColsExpected, size_t kRowsGiven, size_t kColsGiven>
consteval bool controller_gain_size() {
    static_assert(
        kRowsExpected == kRowsGiven && kColsExpected == kColsGiven,
        "Gain::K is the law's gain on its model (the comparison: its rows and columns == the given K's): one row per input; one column per plant state, "
        "then per delay state of an InputDelay (N per input), then per integrator of an IntegralAction. A disturbance model's states and an OutputDelay's take none."
    );
    return kRowsExpected == kRowsGiven && kColsExpected == kColsGiven;
}

/** @brief Whether @p S is a Gain: the law's gain given. */
template<typename S>
inline constexpr bool is_given_gain = false;

/** @brief A Gain is. */
template<size_t NU, size_t NK, typename T>
inline constexpr bool is_given_gain<Gain<NU, NK, T>> = true;

/**
 * @brief Whether the gain spec @p Spec fits the law on this plant with the options @p Opts and
 *        @p NI integrators: Poles list the plant's and the integrators' poles, a Gain's K is one
 *        row per input and one column per state of the law's model. The LQ gain (LQGain) is the
 *        cost's, whose size state_feedback_spec_of has checked.
 */
template<typename Spec, size_t NX, size_t NU, size_t NI, typename... Opts>
inline constexpr bool gain_spec_sized = [] {
    using S = damp::remove_cvref_t<Spec>;
    if constexpr (is_given_gain<S>) {
        return S::inputs == NU && S::states == NX + (input_delay_states<delays_t<Opts...>> * NU) + NI;
    } else if constexpr (is_poles<S>) {
        return S::listed == NX + NI;
    } else {
        return true;
    }
}();

/** @brief The compile error of a gain spec that does not fit the law (gain_spec_sized): the count of its poles, or the size of its gain. */
template<typename Spec, size_t NX, size_t NU, size_t NI, typename... Opts>
consteval bool check_gain_spec_size() {
    using S = damp::remove_cvref_t<Spec>;
    if constexpr (is_given_gain<S>) {
        return controller_gain_size<NU, NX + (input_delay_states<delays_t<Opts...>> * NU) + NI, S::inputs, S::states>();
    } else if constexpr (is_poles<S>) {
        return controller_pole_count<NX + NI, S::listed>();
    } else {
        return true;
    }
}

/**
 * @brief The gain of @p spec on the law's model: placed at its poles (PlacedPoles), or given (a
 *        Gain) and checked; on the plant, or with the integrators of @p Ci (NI > 0) and the delay
 *        states of @p delay (an InputDelay) as law_design and delayed_law_design build it.
 *
 * The model is the same for both. A placement's listed poles are the plant's and the integrators':
 * s-plane on the sampled form, mapped to z = e^{s·Ts} on the discrete model as
 * the placement kernel (design::detail::place) maps them; z-plane on a discrete plant; s-plane for the continuous
 * gain of a continuous plant without Ts (analysis, as the LQ design's CARE). The delay states hold
 * the commands still on their way, and the gain empties them (deadbeat): N·NU poles at 0 on top of
 * the list. Placement is design::detail::place_on's on the law's (A, B): KNV, the Jordan construction and
 * Ackermann's gain for one input, certified against the request. With one input the gain is unique
 * and takes any delay; with several, a pole is placed at most NU times, so N ≥ 2 delay states per
 * input (a deadbeat chain, which is defective) is refused with not_placeable.
 *
 * A given gain is the law's K on that model, in its domain, every column (the delay states' and
 * the integrators' included), checked by design::detail::given_gain_on: every entry finite, and
 * eig(A − B·K) inside the unit circle (the left half plane for the continuous gain).
 *
 * @p model is the law's model, sampled_model(sys, Ts, D, delay), when the caller has sampled it
 * already, else null.
 *
 * @return The design's @p Result as law_design fills it for the LQ cost, S zero (no Riccati
 *         equation); status sampled_model's for the plant, then for a placement invalid_parameter
 *         for a pole that is not finite and the placement kernel's (not_placeable, singular), for a given
 *         gain given_gain_on's (invalid_parameter, not_stabilizable, not_converged)
 */
template<typename Result, Domain D, size_t NI, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename Spec, typename In>
[[nodiscard]] constexpr Result placed_or_given_law_design(
    const StateSpace<NX, NU, NY, T, NW, NV>&                              sys,
    T                                                                     Ts,
    const Spec&                                                           spec,
    const Matrix<NI, NY, T>&                                              Ci,
    const In&                                                             delay,
    const SampledModel<NX + delay_states<In, NU, NY>, NU, NY, T, NW, NV>* model = nullptr
) {
    constexpr size_t NID = input_delay_states<In>;
    constexpr size_t NXL = NX + (NID * NU); // the law's model: the plant, then the delay states
    constexpr size_t NK = NXL + NI;
    constexpr bool   kGiven = is_given_gain<Spec>;
    const auto       gain_on = [&](const auto& law) { // on the model, in the law's domain
        if constexpr (kGiven) {
            return given_gain_on(law.A, law.B, spec.K, law.Ts);
        } else {
            return place_on(law, with_deadbeat<NID * NU, D>(spec.poles, Ts));
        }
    };
    if constexpr (kGiven) {
        static_assert(Spec::inputs == NU && Spec::states == NK, "The given gain is sized to the law's model.");
    } else {
        static_assert(Spec::listed + (NID * NU) == NK, "The poles listed are the plant's and the integrators'.");
        if (!finite_poles(spec.poles)) {
            return refused<Result>(DesignStatus::invalid_parameter); // before z = e^{s·Ts} maps −∞ to 0
        }
    }
    if constexpr ((D == Domain::plant) && NI == 0 && NID == 0) {
        if (sys.is_continuous()) {
            const auto gain = gain_on(sys); // the continuous gain, for analysis
            Result     out{};
            out.K = gain.K;
            out.e = gain.e;
            return set_status(out, gain.status);
        }
    }
    const auto m = (model != nullptr) ? *model : sampled_model(sys, Ts, D, delay);
    if (m.status != DesignStatus::ok) {
        return refused<Result>(m.status);
    }
    const T                  h = (D == Domain::plant) ? sys.Ts : Ts;
    Result                   out{.Ts = h};
    StateSpace<NK, NU, 1, T> law{.Ts = h};
    if constexpr (NI == 0) {
        law.A = m.law.A;
        law.B = m.law.B;
    } else {
        const auto im = integral_model(m.law.A, m.law.B, m.law.C, m.law.D, Ci, h); // as the LQ design's
        law.A = im.A;
        law.B = im.B;
        out.integral = IntegralDesign<NI, NXL, NU, NY, T>{Ci, Ci * m.law.C, Ci * m.law.D, h};
    }
    const auto gain = gain_on(law);
    out.K = gain.K;
    out.e = gain.e;
    return set_status(out, gain.status);
}

} // namespace detail
} // namespace design
} // namespace damp
