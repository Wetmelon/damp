// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// StateFeedback, the one runtime of the LQ designs: it deduces from any of them, LQR, LQI, LQG and
// LQGI are the same type for their own kind and refuse another's, Law<kRes, T> names it, each
// law is the type it was as one of five structs, and its Law holds only what its options keep.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <utility>

#include "damp/backend.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/detail/state_feedback_core.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqgi.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/state_feedback_runtime.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/riccati.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/law.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"

using namespace damp;

namespace {

constexpr double kTs = 0.01;

/// A mass on a spring and a damper: position, speed; force in; position out. Noise on both states and the reading.
constexpr StateSpace<2, 1, 1, double, 2, 1> plant() {
    return {
        .A = Matrix{{0.0, 1.0}, {-1.0, -0.5}},
        .B = Matrix{{0.0}, {1.0}},
        .C = Matrix{{1.0, 0.0}},
        .G = Matrix<2, 2>::identity(),
        .H = Matrix<1, 1>::identity(),
    };
}

constexpr design::LQRCost<2, 1>      kW{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = 1.0};
constexpr design::KalmanNoise<2, 1>  kNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.1}}, .R = Matrix{{1e-4}}};
constexpr design::IntegralAction     kInt{.Q = 80.0};
constexpr design::ActuatorRateLimits kRate{.lower = {-0.002 / kTs}, .upper = {0.002 / kTs}}; // 0.002 a tick
constexpr design::Handover           kFade{.fade_time = 0.1};
constexpr Matrix                     kLoad{{0.0}, {1.0}};

// One design of each kind, with each option that changes the law's type: tracked outputs, a
// delayed input, a late reading, a measured disturbance, a move limit, a handover's fade, a gain
// or a filter placed at poles.
inline constexpr auto kLqr = design::state_feedback(plant(), kTs, kW);
inline constexpr auto kLqrTrack = design::state_feedback(plant(), kTs, kW, design::TrackedOutputs{{0}});
inline constexpr auto kLqrDelayed = design::state_feedback(plant(), kTs, kW, design::InputDelay{kTs});
inline constexpr auto kLqrMeasured = design::state_feedback(plant(), kTs, kW, design::MeasuredDisturbance{kLoad});
inline constexpr auto kLqrTrackMeasured = design::state_feedback(plant(), kTs, kW, design::TrackedOutputs{{0}}, design::MeasuredDisturbance{kLoad});
inline constexpr auto kLqrRate = design::state_feedback(plant(), kTs, kW, kRate);
inline constexpr auto kLqrFaded = design::state_feedback(plant(), kTs, kW, kFade);
inline constexpr auto kLqrPlaced = design::state_feedback(plant(), kTs, design::Poles{-5.0, -6.0});
inline constexpr auto kLqi = design::state_feedback(plant(), kTs, kW, kInt);
inline constexpr auto kLqiDelayed = design::state_feedback(plant(), kTs, kW, kInt, design::InputDelay{kTs});
inline constexpr auto kLqiMeasured = design::state_feedback(plant(), kTs, kW, kInt, design::MeasuredDisturbance{kLoad});
inline constexpr auto kLqiRate = design::state_feedback(plant(), kTs, kW, kInt, kRate);
inline constexpr auto kLqiFaded = design::state_feedback(plant(), kTs, kW, kInt, kFade);
inline constexpr auto kLqg = design::state_feedback(plant(), kTs, kW, kNoise);
inline constexpr auto kLqgTrack = design::state_feedback(plant(), kTs, kW, kNoise, design::TrackedOutputs{{0}});
inline constexpr auto kLqgDelayed = design::state_feedback(plant(), kTs, kW, kNoise, design::InputDelay{kTs});
inline constexpr auto kLqgLate = design::state_feedback(plant(), kTs, kW, kNoise, design::OutputDelay{kTs});
inline constexpr auto kLqgMeasured = design::state_feedback(plant(), kTs, kW, kNoise, design::MeasuredDisturbance{kLoad});
inline constexpr auto kLqgRate = design::state_feedback(plant(), kTs, kW, kNoise, kRate);
inline constexpr auto kLqgFaded = design::state_feedback(plant(), kTs, kW, kNoise, kFade);
inline constexpr auto kLqgPlaced = design::state_feedback(plant(), kTs, design::Poles{-5.0, -6.0}, design::ObserverPoles{-20.0, -25.0});
inline constexpr auto kLqgi = design::state_feedback(plant(), kTs, kW, kNoise, kInt);
inline constexpr auto kLqgiDelayed = design::state_feedback(plant(), kTs, kW, kNoise, kInt, design::InputDelay{kTs});
inline constexpr auto kLqgiMeasured = design::state_feedback(plant(), kTs, kW, kNoise, kInt, design::MeasuredDisturbance{kLoad});
inline constexpr auto kLqgiRate = design::state_feedback(plant(), kTs, kW, kNoise, kInt, kRate);
inline constexpr auto kLqgiFaded = design::state_feedback(plant(), kTs, kW, kNoise, kInt, kFade);
inline constexpr auto kLqgDist = design::state_feedback(plant(), kTs, kW, kNoise, design::InputDisturbance{.walk = 1.0});
inline constexpr auto kLqgDistDelayed = design::state_feedback(plant(), kTs, kW, kNoise, design::InputDisturbance{.walk = 1.0}, design::InputDelay{kTs});
inline constexpr auto kLqgDistLate = design::state_feedback(plant(), kTs, kW, kNoise, design::InputDisturbance{.walk = 1.0}, design::OutputDelay{kTs});
inline constexpr auto kLqgDistMeasured = design::state_feedback(plant(), kTs, kW, kNoise, design::InputDisturbance{.walk = 1.0}, design::MeasuredDisturbance{kLoad});
inline constexpr auto kLqgDistRate = design::state_feedback(plant(), kTs, kW, kNoise, design::InputDisturbance{.walk = 1.0}, kRate);
inline constexpr auto kLqgDistFaded = design::state_feedback(plant(), kTs, kW, kNoise, design::InputDisturbance{.walk = 1.0}, kFade);
inline constexpr auto kAdrc = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 2.0}, kTs);
inline constexpr auto kAdrcDelayed = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 2.0}, kTs, design::InputDelay{kTs}, kRate);

template<const auto& kRes>
using Res = damp::remove_cvref_t<decltype(kRes)>;

using PlantFilter = FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>;                                                              // on [x]
using DelayFilter = FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1}, double>;                                                              // on [x; v(k−1)], or [x; z(k−1)] for a late reading
using MeasuredFilter = FixedGainObserver<ObserverShape{.nx = 2, .nu = 2, .ny = 1}, double>;                                                           // on [x], d a known input after u
using LoadFilter = FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, double, detail::HeldObserver<detail::ObserverParts::none>>;   // on [x; d], the box on d̂ the law's
using LoadDelay = FixedGainObserver<ObserverShape{.nx = 4, .nu = 1, .ny = 1, .nd = 1}, double, detail::HeldObserver<detail::ObserverParts::none>>;    // on [x; v(k−1); d], or [x; z(k−1); d]
using LoadMeasured = FixedGainObserver<ObserverShape{.nx = 3, .nu = 2, .ny = 1, .nd = 1}, double, detail::HeldObserver<detail::ObserverParts::none>>; // on [x; d], the measured d after u
using Held = detail::HeldGains;

/// Whether a law refuses the design it is built from: an alias's of another kind's design, its store detail::LQKindRefused.
template<LqShape S, typename Est, typename T, typename Store>
constexpr bool refuses(const StateFeedback<S, Est, T, Store>* /*law*/) {
    return requires { Store::lq_kind_refused; };
}

/// Whether the law @p L deduced runs its design: one an alias deduced from another kind's design refuses it where it is built, in words.
template<typename L>
concept runs = !refuses(static_cast<L*>(nullptr));

// Whether a name runs a design: an alias deduces from another kind's design a law that refuses it.
template<typename R>
concept feedback_takes = requires { StateFeedback{std::declval<const R&>()}; } && runs<decltype(StateFeedback{std::declval<const R&>()})>;
template<typename R>
concept lqr_takes = requires { LQR{std::declval<const R&>()}; } && runs<decltype(LQR{std::declval<const R&>()})>;
template<typename R>
concept lqi_takes = requires { LQI{std::declval<const R&>()}; } && runs<decltype(LQI{std::declval<const R&>()})>;
template<typename R>
concept lqg_takes = requires { LQG{std::declval<const R&>()}; } && runs<decltype(LQG{std::declval<const R&>()})>;
template<typename R>
concept lqgi_takes = requires { LQGI{std::declval<const R&>()}; } && runs<decltype(LQGI{std::declval<const R&>()})>;
template<typename R>
concept adrc_takes = requires { ADRC{std::declval<const R&>()}; } && runs<decltype(ADRC{std::declval<const R&>()})>;

constexpr int kLQR = 0;
constexpr int kLQI = 1;
constexpr int kLQG = 2;
constexpr int kLQGI = 3;
constexpr int kADRC = 4;

/// Exactly one of the five names takes @p R, the one @p kind names, and StateFeedback takes it.
template<typename R>
constexpr bool only(int kind) {
    const bool takes[] = {lqr_takes<R>, lqi_takes<R>, lqg_takes<R>, lqgi_takes<R>, adrc_takes<R>};
    bool       ok = feedback_takes<R>;
    for (int k = 0; k < 5; ++k) {
        ok = ok && (takes[k] == (k == kind));
    }
    return ok;
}

// An alias named without a filter, or LQI and LQGI with no integrators, does not form.
template<typename Est>
concept forms_lqg = requires { typename LQG<LqShape{.nx = 2, .nu = 1, .ny = 1}, Est, double>; };
template<typename Est>
concept forms_lqgi = requires { typename LQGI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1}, Est, double>; };
template<size_t NI>
concept forms_lqi = requires { typename LQI<LqShape{.nx = 2, .nu = 1, .ni = NI, .ny = 1, .nz = NI}, double>; };
template<size_t NI>
concept forms_lqgi_with = requires { typename LQGI<LqShape{.nx = 2, .nu = 1, .ni = NI, .ny = 1, .nz = NI}, PlantFilter, double>; };

/// The measured-disturbance inputs a StateFeedback takes (NM).
template<LqShape S, typename Est, typename T, typename Store>
constexpr size_t measured_of(const StateFeedback<S, Est, T, Store>* /*law*/) {
    return S.nm;
}

/// A reading with some structure.
double reading(int k) {
    return (0.5 * std::sin(0.037 * k)) + (((k / 150) % 2 == 0) ? 0.3 : -0.2);
}

/// The planned trajectory a run's ticks give.
enum class Plan {
    every_third, ///< One every third tick, none on the others
    left_out,    ///< None
    zeros,       ///< x_ref = 0 and u_ref = 0, spelled
};

/// The tick's arguments at sample @p k: the measurement, r, a measured d and a planned trajectory.
template<typename L>
struct Arguments {
    static constexpr size_t NIn = L::Core::NIn;
    static constexpr size_t NR = L::Core::NR;
    static constexpr size_t NM = measured_of(static_cast<L*>(nullptr));

    ColVec<NIn, double> m{};
    ColVec<NR, double>  r{};
    ColVec<NM, double>  d{};
    ColVec<2, double>   x_ref{0.01, 0.0};
    ColVec<1, double>   u_ref{0.02};

    bool ff{}; ///< The tick gives x_ref and u_ref

    Arguments(int k, Plan plan) : ff(plan == Plan::zeros || (plan == Plan::every_third && (k % 3) == 0)) {
        if (plan == Plan::zeros) {
            x_ref = {};
            u_ref = {};
        }
        for (size_t i = 0; i < NIn; ++i) {
            m(i) = reading(k + (7 * static_cast<int>(i)));
        }
        for (size_t i = 0; i < NR; ++i) {
            r(i) = ((k / 200) % 2 == 0) ? 0.2 : -0.1;
        }
        for (size_t i = 0; i < NM; ++i) {
            d(i) = 0.3 * std::sin(0.011 * k);
        }
    }
};

/**
 * One tick through step, the feedforward form where @p plan has one: track(u, …) while another source drives
 * the plant, then step(…) with a clamp after the law, told with back_calculate.
 */
template<typename L>
double step_tick(L& law, int k, bool tracking, Plan plan = Plan::every_third) {
    const Arguments<L>      a(k, plan);
    const bool              ff = a.ff;
    constexpr size_t        NR = Arguments<L>::NR;
    constexpr size_t        NM = Arguments<L>::NM;
    const ColVec<1, double> other{0.4 * std::sin(0.05 * k)};
    if (tracking) {
        if constexpr (NR == 0 && NM == 0) {
            ff ? law.track(other, a.x_ref, a.u_ref, a.m) : law.track(other, a.m);
        } else if constexpr (NR == 0) {
            ff ? law.track(other, a.x_ref, a.u_ref, a.d, a.m) : law.track(other, a.d, a.m);
        } else if constexpr (NM == 0) {
            ff ? law.track(other, a.r, a.x_ref, a.u_ref, a.m) : law.track(other, a.r, a.m);
        } else {
            ff ? law.track(other, a.r, a.x_ref, a.u_ref, a.d, a.m) : law.track(other, a.r, a.d, a.m);
        }
        return other(0);
    }
    ColVec<1, double> u{};
    if constexpr (NR == 0 && NM == 0) {
        u = ff ? law.step(a.x_ref, a.u_ref, a.m) : law.step(a.m);
    } else if constexpr (NR == 0) {
        u = ff ? law.step(a.x_ref, a.u_ref, a.d, a.m) : law.step(a.d, a.m);
    } else if constexpr (NM == 0) {
        u = ff ? law.step(a.r, a.x_ref, a.u_ref, a.m) : law.step(a.r, a.m);
    } else {
        u = ff ? law.step(a.r, a.x_ref, a.u_ref, a.d, a.m) : law.step(a.r, a.d, a.m);
    }
    const ColVec<1, double> applied{std::clamp(u(0), -5.0, 5.0)};
    law.back_calculate(applied);
    return applied(0);
}

/// One tick in the ISR's order, the feedforward form where @p plan has one: update, control, back_calculate after a clamp, predict.
template<typename L>
double isr_tick(L& law, int k, Plan plan = Plan::every_third) {
    const Arguments<L> a(k, plan);
    const bool         ff = a.ff;
    constexpr size_t   NR = Arguments<L>::NR;
    constexpr size_t   NM = Arguments<L>::NM;
    law.update(a.m);
    ColVec<1, double> u{};
    if constexpr (NR == 0 && NM == 0) {
        u = ff ? law.control(a.x_ref, a.u_ref) : law.control();
    } else if constexpr (NR == 0) {
        u = ff ? law.control(a.x_ref, a.u_ref, a.d) : law.control(a.d);
    } else if constexpr (NM == 0) {
        u = ff ? law.control(a.r, a.x_ref, a.u_ref) : law.control(a.r);
    } else {
        u = ff ? law.control(a.r, a.x_ref, a.u_ref, a.d) : law.control(a.r, a.d);
    }
    const ColVec<1, double> applied{std::clamp(u(0), -5.0, 5.0)};
    law.back_calculate(applied);
    law.predict();
    return applied(0);
}

/// The law with members and the Law on the design's constants send the same commands, to rounding, in both orders.
template<const auto& kRes>
void same_commands() {
    double worst = 0.0;
    double scale = 0.0;
    {
        StateFeedback                       held{kRes};
        typename Law<kRes, double>::Tunable constant;
        for (int k = 0; k < 600; ++k) {
            const bool   tracking = (k % 200) < 40; // another source drives the plant, then the law takes over
            const double a = step_tick(held, k, tracking);
            const double b = step_tick(constant, k, tracking);
            worst = std::max(worst, std::abs(a - b));
            scale = std::max(scale, std::abs(a));
        }
    }
    {
        StateFeedback                       held{kRes};
        typename Law<kRes, double>::Tunable constant;
        for (int k = 0; k < 600; ++k) {
            const double a = isr_tick(held, k);
            const double b = isr_tick(constant, k);
            worst = std::max(worst, std::abs(a - b));
            scale = std::max(scale, std::abs(a));
        }
    }
    CAPTURE(worst);
    CAPTURE(scale);
    CHECK(scale > 0.0);
    CHECK(worst <= 1e-11 * std::max(scale, 1.0));
}

/// A tick that gives no x_ref and u_ref is the tick with both 0, to rounding, on the law @p L of @p kRes, in both orders.
template<const auto& kRes, typename L>
void left_out_as_zeros() {
    L given = [] {
        if constexpr (std::is_same_v<L, decltype(StateFeedback{kRes})>) {
            return L{kRes};
        } else {
            return L{};
        }
    }();
    L      none = given;
    L      isr_given = given;
    L      isr_none = given;
    double worst = 0.0;
    double scale = 0.0;
    for (int k = 0; k < 600; ++k) {
        const bool   tracking = (k % 200) < 40;
        const double a = step_tick(given, k, tracking, Plan::zeros);
        const double b = step_tick(none, k, tracking, Plan::left_out);
        const double c = isr_tick(isr_given, k, Plan::zeros);
        const double d = isr_tick(isr_none, k, Plan::left_out);
        worst = std::max({worst, std::abs(a - b), std::abs(c - d)});
        scale = std::max({scale, std::abs(a), std::abs(c)});
    }
    CAPTURE(worst);
    CAPTURE(scale);
    CHECK(scale > 0.0);
    CHECK(worst <= 1e-11 * std::max(scale, 1.0));
}

/// left_out_as_zeros on each law of @p kRes: dense members, the design's nonzeros as members, and constants of the type.
template<const auto& kRes>
void left_out_as_zeros_on_each() {
    left_out_as_zeros<kRes, decltype(StateFeedback{kRes})>();
    left_out_as_zeros<kRes, typename Law<kRes, double>::Tunable>();
    left_out_as_zeros<kRes, Law<kRes, double>>();
}

/// Law ≤ ::Tunable ≤ ::Dense in float ≤ the runtime in double, and Law<kRes, float> holds what
/// Law<kBase, float> holds and kFloats scalars more: what kRes's option keeps between ticks.
template<const auto& kRes, const auto& kBase = kRes, size_t kFloats = 0>
void sizes_are() {
    using L = Law<kRes, float>;
    static_assert(sizeof(L) <= sizeof(typename L::Tunable));                 // the limits its design leaves out and the flag go (#221)
    static_assert(sizeof(typename L::Tunable) <= sizeof(typename L::Dense)); // ::Tunable: the nonzeros as members
    static_assert(sizeof(typename L::Dense) <= sizeof(decltype(StateFeedback{kRes})));
    static_assert(sizeof(L) == sizeof(Law<kBase, float>) + (kFloats * sizeof(float)));
}

} // namespace

// Each design deduces StateFeedback, its kind's name the same type, the one that name spelled out was.
static_assert(std::is_same_v<decltype(StateFeedback{kLqr}), decltype(LQR{kLqr})> && std::is_same_v<decltype(LQR{kLqr}), LQR<LqShape{.nx = 2, .nu = 1}, double>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqrTrack}), decltype(LQR{kLqrTrack})> && std::is_same_v<decltype(LQR{kLqrTrack}), LQR<LqShape{.nx = 2, .nu = 1, .nz = 1}, double>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqrDelayed}), decltype(LQR{kLqrDelayed})> && std::is_same_v<decltype(LQR{kLqrDelayed}), LQR<LqShape{.nx = 2, .nu = 1, .nid = 1}, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqrMeasured}), decltype(LQR{kLqrMeasured})> && std::is_same_v<decltype(LQR{kLqrMeasured}), LQR<LqShape{.nx = 2, .nu = 1, .nm = 1}, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqrTrackMeasured}), decltype(LQR{kLqrTrackMeasured})> && std::is_same_v<decltype(LQR{kLqrTrackMeasured}), LQR<LqShape{.nx = 2, .nu = 1, .nz = 1, .nm = 1}, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqrRate}), decltype(LQR{kLqrRate})> && std::is_same_v<decltype(LQR{kLqrRate}), LQR<LqShape{.nx = 2, .nu = 1, .ndu = 1}, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqrFaded}), decltype(LQR{kLqrFaded})> && std::is_same_v<decltype(LQR{kLqrFaded}), LQR<LqShape{.nx = 2, .nu = 1, .parts = Holds::handover}, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqrPlaced}), decltype(LQR{kLqrPlaced})> && std::is_same_v<decltype(LQR{kLqrPlaced}), LQR<LqShape{.nx = 2, .nu = 1}, double>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqi}), decltype(LQI{kLqi})> && std::is_same_v<decltype(LQI{kLqi}), LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1}, double>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqiDelayed}), decltype(LQI{kLqiDelayed})> && std::is_same_v<decltype(LQI{kLqiDelayed}), LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1, .nid = 1}, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqiMeasured}), decltype(LQI{kLqiMeasured})> && std::is_same_v<decltype(LQI{kLqiMeasured}), LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1, .nm = 1}, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqiRate}), decltype(LQI{kLqiRate})> && std::is_same_v<decltype(LQI{kLqiRate}), LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1, .ndu = 1}, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqiFaded}), decltype(LQI{kLqiFaded})> && std::is_same_v<decltype(LQI{kLqiFaded}), LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1, .parts = Holds::handover}, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqg}), decltype(LQG{kLqg})> && std::is_same_v<decltype(LQG{kLqg}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1}, PlantFilter, double>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgTrack}), decltype(LQG{kLqgTrack})> && std::is_same_v<decltype(LQG{kLqgTrack}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .nz = 1}, PlantFilter, double>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgDelayed}), decltype(LQG{kLqgDelayed})> && std::is_same_v<decltype(LQG{kLqgDelayed}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .nid = 1}, DelayFilter, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgLate}), decltype(LQG{kLqgLate})> && std::is_same_v<decltype(LQG{kLqgLate}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1}, DelayFilter, double>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgMeasured}), decltype(LQG{kLqgMeasured})> && std::is_same_v<decltype(LQG{kLqgMeasured}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .nm = 1}, MeasuredFilter, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgRate}), decltype(LQG{kLqgRate})> && std::is_same_v<decltype(LQG{kLqgRate}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .ndu = 1}, PlantFilter, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgFaded}), decltype(LQG{kLqgFaded})> && std::is_same_v<decltype(LQG{kLqgFaded}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .parts = Holds::handover}, PlantFilter, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgPlaced}), decltype(LQG{kLqgPlaced})> && std::is_same_v<decltype(LQG{kLqgPlaced}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1}, PlantFilter, double>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgi}), decltype(LQGI{kLqgi})> && std::is_same_v<decltype(LQGI{kLqgi}), LQGI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1}, PlantFilter, double>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgiDelayed}), decltype(LQGI{kLqgiDelayed})> && std::is_same_v<decltype(LQGI{kLqgiDelayed}), LQGI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1, .nid = 1}, DelayFilter, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgiMeasured}), decltype(LQGI{kLqgiMeasured})> && std::is_same_v<decltype(LQGI{kLqgiMeasured}), LQGI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1, .nm = 1}, MeasuredFilter, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgiRate}), decltype(LQGI{kLqgiRate})> && std::is_same_v<decltype(LQGI{kLqgiRate}), LQGI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1, .ndu = 1}, PlantFilter, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgiFaded}), decltype(LQGI{kLqgiFaded})> && std::is_same_v<decltype(LQGI{kLqgiFaded}), LQGI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1, .parts = Holds::handover}, PlantFilter, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgDist}), decltype(LQG{kLqgDist})> && std::is_same_v<decltype(LQG{kLqgDist}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .nz = 1, .nd = 1}, LoadFilter, double>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgDistDelayed}), decltype(LQG{kLqgDistDelayed})> && std::is_same_v<decltype(LQG{kLqgDistDelayed}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .nz = 1, .nid = 1, .nd = 1}, LoadDelay, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgDistLate}), decltype(LQG{kLqgDistLate})> && std::is_same_v<decltype(LQG{kLqgDistLate}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .nz = 1, .nd = 1}, LoadDelay, double>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgDistMeasured}), decltype(LQG{kLqgDistMeasured})> && std::is_same_v<decltype(LQG{kLqgDistMeasured}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .nz = 1, .nd = 1, .nm = 1}, LoadMeasured, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgDistRate}), decltype(LQG{kLqgDistRate})> && std::is_same_v<decltype(LQG{kLqgDistRate}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .nz = 1, .nd = 1, .ndu = 1}, LoadFilter, double, Held>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqgDistFaded}), decltype(LQG{kLqgDistFaded})> && std::is_same_v<decltype(LQG{kLqgDistFaded}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1, .nz = 1, .nd = 1, .parts = Holds::handover}, LoadFilter, double, Held>>);

// The scalar is the result's, and a gain K of its own is an LQR on the measured state.
static_assert(std::is_same_v<decltype(StateFeedback{kLqr.as<float>()}), LQR<LqShape{.nx = 2, .nu = 1}, float>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqg.as<float>()}), LQG<LqShape{.nx = 2, .nu = 1, .ny = 1}, FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>, float>>);
static_assert(std::is_same_v<decltype(StateFeedback{kLqr.K}), LQR<LqShape{.nx = 2, .nu = 1}, double>> && std::is_same_v<decltype(LQR{kLqr.K}), LQR<LqShape{.nx = 2, .nu = 1}, double>>);
static_assert(std::is_same_v<LQR<LqShape{.nx = 2, .nu = 1}, double>, StateFeedback<LqShape{.nx = 2, .nu = 1}, NoEstimator, double>>);
static_assert(std::is_same_v<LQI<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1}, double>, StateFeedback<LqShape{.nx = 2, .nu = 1, .ni = 1, .ny = 1, .nz = 1}, NoEstimator, double>>);

// Each name takes its own kind's design and refuses every other's; StateFeedback takes them all.
static_assert(only<Res<kLqr>>(kLQR) && only<Res<kLqrTrack>>(kLQR) && only<Res<kLqrDelayed>>(kLQR) && only<Res<kLqrMeasured>>(kLQR));
static_assert(only<Res<kLqrTrackMeasured>>(kLQR) && only<Res<kLqrRate>>(kLQR) && only<Res<kLqrFaded>>(kLQR) && only<Res<kLqrPlaced>>(kLQR));
static_assert(only<Res<kLqi>>(kLQI) && only<Res<kLqiDelayed>>(kLQI) && only<Res<kLqiMeasured>>(kLQI) && only<Res<kLqiRate>>(kLQI) && only<Res<kLqiFaded>>(kLQI));
static_assert(only<Res<kLqg>>(kLQG) && only<Res<kLqgTrack>>(kLQG) && only<Res<kLqgDelayed>>(kLQG) && only<Res<kLqgLate>>(kLQG));
static_assert(only<Res<kLqgMeasured>>(kLQG) && only<Res<kLqgRate>>(kLQG) && only<Res<kLqgFaded>>(kLQG) && only<Res<kLqgPlaced>>(kLQG));
static_assert(only<Res<kLqgi>>(kLQGI) && only<Res<kLqgiDelayed>>(kLQGI) && only<Res<kLqgiMeasured>>(kLQGI) && only<Res<kLqgiRate>>(kLQGI) && only<Res<kLqgiFaded>>(kLQGI));
static_assert(only<Res<kLqgDist>>(kLQG) && only<Res<kLqgDistDelayed>>(kLQG) && only<Res<kLqgDistLate>>(kLQG));
static_assert(only<Res<kLqgDistMeasured>>(kLQG) && only<Res<kLqgDistRate>>(kLQG) && only<Res<kLqgDistFaded>>(kLQG));
static_assert(only<Res<kAdrc>>(kADRC) && only<Res<kAdrcDelayed>>(kADRC));                       // design::adrc's, an LQG's structure under its own name (#91)
static_assert(only<Matrix<1, 2>>(kLQR));                                                        // a gain K of its own
static_assert(!feedback_takes<design::LQRResult<2, 1>> && !lqr_takes<design::LQRResult<2, 1>>); // the bare gain runs on no runtime

// Named with its arguments, an alias does not form without its filter, or without integrators.
static_assert(forms_lqg<PlantFilter> && forms_lqg<DelayFilter> && forms_lqg<LoadFilter> && !forms_lqg<NoEstimator>);
static_assert(forms_lqgi<PlantFilter> && forms_lqgi<LoadFilter> && !forms_lqgi<NoEstimator>); // a disturbance model goes beside the integrators
static_assert(forms_lqi<1> && !forms_lqi<0> && forms_lqgi_with<1> && !forms_lqgi_with<0>);

// Law<kRes, T> runs the same type: its ::Dense is the deduced law, each kind's name.
static_assert(std::is_same_v<Law<kLqr, float>::Dense, LQR<LqShape{.nx = 2, .nu = 1}, float>>);
static_assert(std::is_same_v<Law<kLqrTrack, double>::Dense, decltype(LQR{kLqrTrack})>);
static_assert(std::is_same_v<Law<kLqrDelayed, double>::Dense, decltype(LQR{kLqrDelayed})>);
static_assert(std::is_same_v<Law<kLqrMeasured, double>::Dense, decltype(LQR{kLqrMeasured})>);
static_assert(std::is_same_v<Law<kLqrFaded, double>::Dense, decltype(LQR{kLqrFaded})>);
static_assert(std::is_same_v<Law<kLqi, double>::Dense, decltype(LQI{kLqi})>);
static_assert(std::is_same_v<Law<kLqiRate, double>::Dense, decltype(LQI{kLqiRate})>);
static_assert(std::is_same_v<Law<kLqg, double>::Dense, decltype(LQG{kLqg})>);
static_assert(std::is_same_v<Law<kLqgLate, double>::Dense, decltype(LQG{kLqgLate})>);
static_assert(std::is_same_v<Law<kLqgPlaced, double>::Dense, decltype(LQG{kLqgPlaced})>);
static_assert(std::is_same_v<Law<kLqgi, double>::Dense, decltype(LQGI{kLqgi})>);
static_assert(std::is_same_v<Law<kLqgiMeasured, double>::Dense, decltype(LQGI{kLqgiMeasured})>);
static_assert(std::is_same_v<Law<kLqgDist, double>::Dense, decltype(LQG{kLqgDist})>);
static_assert(std::is_same_v<Law<kLqgDistDelayed, double>::Dense, decltype(LQG{kLqgDistDelayed})>);
// runtime_t names the same runtime from the result's type alone, float by default: a member's type with no constexpr design to name.
static_assert(std::is_same_v<runtime_t<decltype(kLqr)>, Law<kLqr, float>::Dense>);
static_assert(std::is_same_v<runtime_t<decltype(kLqgi), double>, decltype(LQGI{kLqgi})>);
static_assert(std::is_same_v<runtime_t<decltype(kLqgDistDelayed), float>, Law<kLqgDistDelayed, float>::Dense>);
static_assert(std::is_base_of_v<StateFeedback<LqShape{.nx = 2, .nu = 1}, NoEstimator, float, detail::LqStore<kLqr, float, detail::Storage::members>>, Law<kLqr, float>::Tunable>); // on the design's nonzeros, as members
static_assert(std::is_base_of_v<StateFeedback<LqShape{.nx = 2, .nu = 1}, NoEstimator, float, detail::LqStore<kLqr, float, detail::Storage::constants>>, Law<kLqr, float>>);        // on the design's constants

// What the law has follows from its design: a data member it does not carry is an empty type, a function does not compile.
template<typename L>
concept has_state_estimate = requires(const L& l) { l.state_estimate(); };
template<typename L>
concept has_disturbance_estimate = requires(const L& l) { l.disturbance_estimate(); };
template<typename L>
concept has_applied = requires(const L& l) { l.applied(); };
template<typename L>
concept has_last_command = requires(const L& l) { l.last_command(); }; // none on an LQ law: no tick reads it, applied() is the record
template<typename L>
concept has_integrators = requires(L l) { l.integral.xi; };
template<typename L>
concept has_target = requires(L l) { l.target.target_d; };
template<typename L>
inline constexpr bool has_estimator = !std::is_empty_v<decltype(L{}.estimator)>;
template<typename L>
concept has_tracking_time = requires(const L l) { l.tracking_time(); };

// The limits it reports: an empty box for each it does not have, on the limits' sizes alone.
template<typename L, size_t NI, size_t ND, size_t NDU>
inline constexpr bool limits_sized = std::is_same_v<decltype(L{}.limits()), design::StateFeedbackLimits<LqShape{.nx = 2, .nu = 1, .ni = NI, .nd = ND, .ndu = NDU}, double>>;

template<typename C, typename... A>
concept controls_with = requires(C c, const A&... a) { c.control(a...); };
template<typename C, typename... A>
concept steps_with = requires(C c, const A&... a) { c.step(a...); };
template<typename C, typename... A>
concept tracks_with = requires(C c, const A&... a) { c.track(a...); };

using V1 = ColVec<1, double>; // u, u_ref, y, r, d
using X2 = ColVec<2, double>; // x, x_ref

using Lqr = decltype(LQR{kLqr});
using LqrTrack = decltype(LQR{kLqrTrack});
using LqrDelayed = decltype(LQR{kLqrDelayed});
using LqrMeasured = decltype(LQR{kLqrMeasured});
using LqrRate = decltype(LQR{kLqrRate});
using Lqi = decltype(LQI{kLqi});
using LqiMeasured = decltype(LQI{kLqiMeasured});
using Lqg = decltype(LQG{kLqg});
using LqgTrack = decltype(LQG{kLqgTrack});
using LqgMeasured = decltype(LQG{kLqgMeasured});
using Lqgi = decltype(LQGI{kLqgi});
using LqgDist = decltype(LQG{kLqgDist});
using LqgDistMeasured = decltype(LQG{kLqgDistMeasured});

static_assert(!has_state_estimate<Lqr> && !has_applied<Lqr> && !has_integrators<Lqr> && !has_target<Lqr> && !has_estimator<Lqr> && !has_tracking_time<Lqr>);
static_assert(has_target<LqrTrack> && has_target<LqrMeasured> && !has_integrators<LqrTrack> && !has_applied<LqrTrack>);
static_assert(has_applied<LqrDelayed> && !has_last_command<LqrDelayed> && !has_state_estimate<LqrDelayed>); // it keeps the inputs still on their way
static_assert(has_integrators<Lqi> && has_tracking_time<Lqi> && has_applied<Lqi> && !has_last_command<Lqi> && !has_state_estimate<Lqi> && has_target<Lqi> && has_target<LqiMeasured>);
static_assert(has_state_estimate<Lqg> && has_estimator<Lqg> && !has_disturbance_estimate<Lqg> && !has_integrators<Lqg> && !has_target<Lqg> && has_target<LqgTrack>);
static_assert(has_state_estimate<Lqgi> && has_integrators<Lqgi> && !has_disturbance_estimate<Lqgi> && has_target<Lqgi>);
static_assert(has_state_estimate<LqgDist> && has_disturbance_estimate<LqgDist> && has_target<LqgDist> && !has_integrators<LqgDist> && !has_tracking_time<LqgDist>);
static_assert(limits_sized<Lqr, 0, 0, 0> && limits_sized<LqrRate, 0, 0, 1> && limits_sized<Lqi, 1, 0, 0> && limits_sized<Lqgi, 1, 0, 0> && limits_sized<LqgDist, 0, 1, 0>);
static_assert(limits_sized<LqrTrack, 0, 0, 0> && limits_sized<LqrDelayed, 0, 0, 0> && limits_sized<LqrMeasured, 0, 0, 0> && limits_sized<Lqg, 0, 0, 0> && limits_sized<LqgDistMeasured, 0, 1, 0>); // a target, a delay, or a filter changes the law's shape, not its limits'

// The tick each law takes: no r on a regulator, d on a measured disturbance's, and a track beside each step.
static_assert(controls_with<Lqr> && steps_with<Lqr, X2> && tracks_with<Lqr, V1, X2> && !controls_with<Lqr, V1>);
static_assert(controls_with<LqrMeasured, V1> && steps_with<LqrMeasured, V1, X2> && tracks_with<LqrMeasured, V1, V1, X2> && !controls_with<LqrMeasured>);
static_assert(controls_with<LqrMeasured, X2, V1, V1> && steps_with<LqrMeasured, X2, V1, V1, X2> && tracks_with<LqrMeasured, V1, X2, V1, V1, X2>);
static_assert(controls_with<Lqi, V1> && steps_with<Lqi, V1, X2> && tracks_with<Lqi, V1, V1, X2> && !controls_with<Lqi>);
static_assert(controls_with<LqiMeasured, V1, V1> && steps_with<LqiMeasured, V1, V1, X2> && tracks_with<LqiMeasured, V1, V1, V1, X2> && !controls_with<LqiMeasured, V1>);
static_assert(controls_with<LqgMeasured, V1> && steps_with<LqgMeasured, V1, V1> && !steps_with<LqgMeasured, V1, X2>);
static_assert(controls_with<LqgDistMeasured, V1, V1> && controls_with<LqgDistMeasured, V1, X2, V1, V1> && !controls_with<LqgDistMeasured, V1>);

TEST_SUITE("StateFeedback") {
    TEST_CASE("each LQ law's Law holds its kind's and what its option keeps, and no more than its ::Tunable") {
        //! Relations, not sizes, so they hold on any target and through a change to every law's members
        //! (#274). A bare LQR's Law holds its measured state, the last command, and last_status(). An option adds what it keeps between
        //! ticks: a delay state, the input applied where the law kept no record of it, in a record
        //! the feedforward a move's base is read with (#219), a handover's mismatch and flag; a tracked output, a measured disturbance or a
        //! placed gain add constants of the type, nothing. The flag shares padding where there is some.
        static_assert(sizeof(Law<kLqr, float>) == sizeof(ColVec<2, float>) + sizeof(ColVec<1, float>) + sizeof(float)); // the state, the last command, and last_status() in a word
        sizes_are<kLqr>();
        sizes_are<kLqrTrack, kLqr>();
        sizes_are<kLqrDelayed, kLqr, 2>();
        sizes_are<kLqrMeasured, kLqr>();
        sizes_are<kLqrTrackMeasured, kLqr>();
        sizes_are<kLqrRate, kLqr>(); // the last command is the base of the move
        sizes_are<kLqrFaded, kLqr, 1>();
        sizes_are<kLqrPlaced, kLqr>();
        sizes_are<kLqi>();
        sizes_are<kLqiDelayed, kLqi, 1>();
        sizes_are<kLqiMeasured, kLqi>();
        sizes_are<kLqiRate, kLqi, 1>();
        sizes_are<kLqiFaded, kLqi, 1>();
        sizes_are<kLqg>();
        sizes_are<kLqgTrack, kLqg>();
        sizes_are<kLqgDelayed, kLqg, 1>();
        sizes_are<kLqgLate, kLqg, 1>();
        sizes_are<kLqgMeasured, kLqg, 1>();
        sizes_are<kLqgRate, kLqg, 1>();
        sizes_are<kLqgFaded, kLqg, 1>();
        sizes_are<kLqgPlaced, kLqg>();
        sizes_are<kLqgi>();
        sizes_are<kLqgiDelayed, kLqgi, 1>();
        sizes_are<kLqgiMeasured, kLqgi, 1>();
        sizes_are<kLqgiRate, kLqgi, 1>();
        sizes_are<kLqgiFaded, kLqgi, 1>();
        sizes_are<kLqgDist>();
        sizes_are<kLqgDistDelayed, kLqgDist, 1>(); // the delay state: the filter holds no anchor to carry it too
        sizes_are<kLqgDistLate, kLqgDist, 1>();
        sizes_are<kLqgDistMeasured, kLqgDist, 1>(); // the measured d held for the next predict
        sizes_are<kLqgDistRate, kLqgDist, 1>();
        sizes_are<kLqgDistFaded, kLqgDist, 1>();
    }

    TEST_CASE("StateFeedback law{res} of each kind sends the commands of its Law on constants, through step, track and the ISR's order") {
        same_commands<kLqr>();
        same_commands<kLqrTrack>();
        same_commands<kLqrDelayed>();
        same_commands<kLqrMeasured>();
        same_commands<kLqrTrackMeasured>();
        same_commands<kLqrRate>();
        same_commands<kLqrFaded>();
        same_commands<kLqrPlaced>();
        same_commands<kLqi>();
        same_commands<kLqiDelayed>();
        same_commands<kLqiMeasured>();
        same_commands<kLqiRate>();
        same_commands<kLqiFaded>();
        same_commands<kLqg>();
        same_commands<kLqgTrack>();
        same_commands<kLqgDelayed>();
        same_commands<kLqgLate>();
        same_commands<kLqgMeasured>();
        same_commands<kLqgRate>();
        same_commands<kLqgFaded>();
        same_commands<kLqgPlaced>();
        same_commands<kLqgi>();
        same_commands<kLqgiDelayed>();
        same_commands<kLqgiMeasured>();
        same_commands<kLqgiRate>();
        same_commands<kLqgiFaded>();
        same_commands<kLqgDist>();
        same_commands<kLqgDistDelayed>();
        same_commands<kLqgDistLate>();
        same_commands<kLqgDistMeasured>();
        same_commands<kLqgDistRate>();
        same_commands<kLqgDistFaded>();
    }

    TEST_CASE("a tick with no x_ref and u_ref sends the command of the tick with both 0, on each of a design's laws (#506)") {
        left_out_as_zeros_on_each<kLqr>();
        left_out_as_zeros_on_each<kLqrTrack>();
        left_out_as_zeros_on_each<kLqrDelayed>();
        left_out_as_zeros_on_each<kLqrMeasured>();
        left_out_as_zeros_on_each<kLqrTrackMeasured>();
        left_out_as_zeros_on_each<kLqi>();
        left_out_as_zeros_on_each<kLqiDelayed>();
        left_out_as_zeros_on_each<kLqiMeasured>();
        left_out_as_zeros_on_each<kLqiFaded>();
        left_out_as_zeros_on_each<kLqgTrack>();
        left_out_as_zeros_on_each<kLqgDelayed>();
        left_out_as_zeros_on_each<kLqgMeasured>();
        left_out_as_zeros_on_each<kLqgiDelayed>();
        left_out_as_zeros_on_each<kLqgDist>();
        left_out_as_zeros_on_each<kLqgDistDelayed>();
        left_out_as_zeros_on_each<kLqgDistLate>();
        left_out_as_zeros_on_each<kLqgDistMeasured>();
    }

    TEST_CASE("a design at init deploys as its ::Dense, a StateFeedback, which takes a redesign of the same kind") {
        static const auto           at_init = design::state_feedback(plant(), kTs, kW, kNoise);
        Law<at_init, double>::Dense law{at_init};
        static_assert(std::is_same_v<decltype(LQG{kLqg}), Law<at_init, double>::Dense>);
        law = LQG{design::state_feedback(plant(), kTs, design::LQRCost{.Q = kW.Q * 10.0, .R = 1.0}, kNoise)};
        CHECK(law.valid());
        CHECK(law.K(0, 0) != doctest::Approx(kLqg.K(0, 0)));
    }
}
