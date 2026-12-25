// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_per_channel.cpp
 * @brief design::per_channel (#809): design::series, actuator_map, prefilter, and feedforward on a law with several commands or references
 */

#include <algorithm>
#include <cmath>
#include <tuple>
#include <utility>
#include <vector>

#include "damp/backend.hpp"
#include "damp/controllers/actuator_map.hpp"
#include "damp/controllers/adaptive.hpp"
#include "damp/controllers/cascade.hpp"
#include "damp/controllers/feedforward.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/per_channel.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/prefilter.hpp"
#include "damp/controllers/scheduled.hpp"
#include "damp/controllers/series.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/sum.hpp"
#include "damp/design/close_loop.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/filters/biquad.hpp"
#include "damp/filters/detail/signal_filter.hpp"
#include "damp/filters/first_order_section.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_nan;
using design::per_channel;
using design::Through;

namespace {

constexpr double kTs = 0.01;

// Two coupled lags, and the same with a third input that acts on both.
constexpr StateSpace kPair{.A = Matrix{{-1.0, 0.3}, {0.2, -2.0}}, .B = Matrix{{1.0, 0.2}, {0.1, 1.5}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr StateSpace kWide{.A = Matrix{{-1.0, 0.3}, {0.2, -2.0}}, .B = Matrix{{1.0, 0.2, 0.5}, {0.1, 1.5, 0.5}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};

constexpr auto kCost = design::LQRCost{.Q = diag(4.0, 2.0), .R = diag(1.0, 1.0)};
constexpr auto kIntegral = design::IntegralAction{.Q = diag(20.0, 20.0)};
constexpr auto kNoise = design::KalmanNoise{.Q = diag(1e-2, 1e-2), .R = diag(1e-4, 1e-4)};
constexpr auto kLqi = design::state_feedback(kPair, kTs, kCost, kIntegral);
constexpr auto kLqgi = design::state_feedback(kPair, kTs, kCost, kNoise, kIntegral);
constexpr auto kMpc = design::mpc<10, 2>(kPair, kTs, design::MPCCost{.Qy = diag(1.0, 1.0), .Rdu = diag(0.1, 0.1)}, design::TrackedOutputs{});
constexpr auto kWideLqi = design::state_feedback(kWide, kTs, design::LQRCost{.Q = diag(4.0, 2.0), .R = diag(1.0, 1.0, 1.0)}, kIntegral);

constexpr auto kNotch = design::notch({.center = 5.0, .Q = 1.0}, kTs);
constexpr auto kSmooth = design::lowpass_2nd({.cutoff = 2.0}, kTs);
constexpr auto kHalf = design::FirstOrderSectionResult<double>{.b0 = 0.05, .b1 = 0.0, .a1 = -0.9, .Ts = kTs}; // a gain of 0.5

constexpr auto kBox = design::ActuatorLimits{.lower = {-1.0, -0.5}, .upper = {1.0, 0.8}};
constexpr auto kRate = design::ActuatorRateLimits{.lower = {-20.0, -10.0}, .upper = {20.0, 10.0}};
constexpr auto kBox3 = design::ActuatorLimits{.lower = {-1.0, -0.5, -0.3}, .upper = {1.0, 0.8, 0.3}};

constexpr design::ActuatorCurve kCurve{.command = {-1.0, -0.5, 0.0, 0.5, 1.0}, .output = {-3.0, -1.0, 0.0, 1.0, 3.0}};
constexpr design::ActuatorCurve kOpen{.command = {0.0, 1.0, 2.0}, .output = {2.0, 0.5, -2.0}}; // normally open: the output falls as the command rises
constexpr design::DeadZone      kZone{.lower = -0.2, .upper = 0.2};
constexpr Matrix                kGain{{0.8, 0.0}, {0.1, 1.2}};

constexpr auto kSeries = design::series(kLqi, per_channel(kNotch, kHalf), kBox, kRate);
constexpr auto kSeriesFilter = design::series(kLqgi, per_channel(kNotch, Through{}), kBox);
constexpr auto kSeriesMpc = design::series(kMpc, per_channel(Through{}, kNotch), kBox);
constexpr auto kSeriesWide = design::series(kWideLqi, per_channel(kNotch, Through{}, kHalf), kBox3);
constexpr auto kMap = design::actuator_map(kLqi, per_channel(kCurve, kOpen), per_channel(kZone, Through{}), design::ActuatorLimits{.lower = {-1.1, 0.0}, .upper = {1.0, 2.0}});
constexpr auto kMapFilter = design::actuator_map(kLqgi, per_channel(Through{}, kZone), kBox, kRate);
constexpr auto kSmoothed = design::prefilter(kLqgi, per_channel(kSmooth, Through{}));
constexpr auto kSmoothedWide = design::prefilter(kWideLqi, per_channel(kSmooth, kSmooth));
constexpr auto kForward = design::feedforward(kLqi, kGain, kBox, kRate);
constexpr auto kForwardFilter = design::feedforward(kLqgi, kGain, kBox);
constexpr auto kForwardWide = design::feedforward(kWideLqi, Matrix{{0.8, 0.0}, {0.1, 1.2}, {0.0, 0.3}}, kBox3);
static_assert(kSeries && kSeriesFilter && kSeriesMpc && kSeriesWide && kMap && kMapFilter && kSmoothed && kSmoothedWide && kForward && kForwardFilter && kForwardWide);

// What the design holds, and why one fails: the first part that did, or one that does not suit its channel.
static_assert(kSeries.dc_gain(0) > 0.999 && kSeries.dc_gain(1) > 0.499 && kSeries.dc_gain(1) < 0.501);
static_assert(kSeriesFilter.dc_gain(1) == 1.0 && kSeriesFilter.direct(1) == 1.0);
static_assert(per_channel(kNotch, Through{}).success && per_channel(kNotch, Through{}).part<0>().b0 == kNotch.b0);
static_assert(per_channel(Through{}, design::notch({.center = -5.0, .Q = 1.0}, kTs)).status == design::notch({.center = -5.0, .Q = 1.0}, kTs).status);
static_assert(design::series(kLqi, per_channel(kNotch, design::highpass_1st({.cutoff = 1.0}, kTs))).status == design::DesignStatus::bad_filter);
static_assert(design::series(kLqi, per_channel(Through{}, design::notch({.center = 5.0, .Q = 1.0}, 0.02))).status == design::DesignStatus::invalid_sample_time);
static_assert(design::series(kLqi, per_channel(kNotch, kNotch), design::ActuatorLimits{.lower = {-1.0, 1.0}, .upper = {1.0, -1.0}}).status == design::DesignStatus::invalid_parameter);
static_assert(design::prefilter(kLqi, per_channel(Through{}, kHalf)).status == design::DesignStatus::bad_filter);                                                                                // a gain of 0.5 at DC
static_assert(design::actuator_map(kLqi, per_channel(kCurve, Through{}), design::ActuatorLimits{.lower = {-1.2, -9.0}, .upper = {1.0, 9.0}}).status == design::DesignStatus::invalid_parameter); // past the first curve's end
static_assert(design::feedforward(kLqi, kGain, design::ActuatorLimits{.lower = {1.0, 1.0}, .upper = {-1.0, 1.0}}).status == design::DesignStatus::invalid_parameter);

// A law with one command keeps the types and the numbers it had.
constexpr auto kPi = design::pid(design::Parallel{.Kp = 3.0, .Ki = 4.0}, kTs);
constexpr auto kLag = StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr auto kOneLqi = design::state_feedback(kLag, kTs, design::LQRCost{.Q = 1.0, .R = 1.0}, design::IntegralAction{.Q = 2.0});
constexpr auto kOneSeries = design::series(kOneLqi, kNotch, design::ActuatorLimits{.lower = -1.0, .upper = 1.0});
constexpr auto kOneMap = design::actuator_map(kPi, kCurve);
static_assert(damp::is_same_v<decltype(kOneSeries), const design::SeriesResult<double, damp::remove_cvref_t<decltype(kOneLqi)>, damp::remove_cvref_t<decltype(kNotch)>>>);
static_assert(damp::is_same_v<decltype(kOneMap), const design::ActuatorMapResult<double, damp::remove_cvref_t<decltype(kPi)>, 5>>);
static_assert(damp::is_same_v<decltype(kOneSeries.dc_gain), double> && damp::is_same_v<decltype(kOneSeries.limits.actuator), Bounds<1, double>>);
static_assert(damp::is_same_v<decltype(damp::declval<Law<kOneSeries, float>&>().step(0.0F, ColVec<1, float>{})), float>);
static_assert(damp::is_same_v<decltype(damp::declval<Law<kSeries, float>&>().step(ColVec<2, float>{}, ColVec<2, float>{})), ColVec<2, float>>);

// ---------------------------------------------------------------------------------------------
// The parts wired by hand
// ---------------------------------------------------------------------------------------------

/** @brief One command's filter by hand, with the report design::series asks for. */
template<typename T, typename Filter>
struct HandFilter {
    Filter filter;
    T      dc;
    T      direct;
    T      asked{};
    T      out{};

    T ahead(T u) {
        asked = u;
        out = filter.step(u);
        return out;
    }
    T not_asked(T v) const {
        const T room = (v / dc) - asked;
        T       cut = (v - out) / damp::max(dc, damp::abs(direct));
        cut = (out > v) ? damp::max(cut, damp::min(room, T{0})) : damp::min(cut, damp::max(room, T{0}));
        return v - asked - cut;
    }
    T given(T v) const { return v; }
};

/** @brief A command that goes out as it is. */
template<typename T>
struct HandThrough {
    T ahead(T u) { return u; }
    T not_asked(T /*v*/) const { return T{0}; }
    T given(T v) const { return v; }
};

/** @brief One actuator's inverse by hand: the curve's points by linear search, and the dead zone's edges. */
template<typename T>
struct HandMap {
    std::vector<T> command{};
    std::vector<T> output{};
    T              lower{};
    T              upper{};
    T              asked{};
    T              out{};

    static T line(const std::vector<T>& xs, const std::vector<T>& ys, T x) {
        const bool rises = xs.back() > xs.front();
        const T    at = std::clamp(x, std::min(xs.front(), xs.back()), std::max(xs.front(), xs.back()));
        for (size_t i = 0; i + 1 < xs.size(); ++i) {
            if (rises ? at <= xs[i + 1] : at >= xs[i + 1]) {
                return ys[i] + ((ys[i + 1] - ys[i]) * (at - xs[i]) / (xs[i + 1] - xs[i]));
            }
        }
        return ys.back();
    }
    T ahead(T v) {
        asked = v;
        const T x = command.empty() ? v : line(output, command, v);
        out = (x > T{0}) ? x + upper : ((x < T{0}) ? x + lower : T{0});
        return out;
    }
    T given(T u) const {
        const T x = (u > upper) ? u - upper : ((u < lower) ? u - lower : T{0});
        return command.empty() ? x : line(command, output, x);
    }
    T not_asked(T /*u*/) const { return T{0}; }
};

/** @brief A filter's design by hand, with its gain at DC and its direct term. */
template<const auto& Res, typename T>
auto hand_filter() {
    const auto f = design::detail::signal_filter(Res);
    return HandFilter<T, typename Law<Res, T>::Dense>{typename Law<Res, T>::Dense{damp::as<T>(Res)}, static_cast<T>(f.dc), static_cast<T>(f.direct)};
}

/** @brief A law with a stage on each command, the clamps, and the report, all by hand: what the composites run. */
template<typename T, size_t NU, typename Alone, typename... Stage>
struct ByHand {
    Alone                law;
    std::tuple<Stage...> stage;
    ColVec<NU, T>        lower;
    ColVec<NU, T>        upper;
    ColVec<NU, T>        down; // the move limits over one tick
    ColVec<NU, T>        up;
    ColVec<NU, T>        last{};

    template<typename Tick>
    ColVec<NU, T> step(const Tick& tick) {
        const ColVec<NU, T> u = tick(law);
        ColVec<NU, T>       sent{};
        ColVec<NU, T>       got{};
        ColVec<NU, T>       ff{};
        [&]<size_t... I>(std::index_sequence<I...>) {
            ((sent(I) = clamped(I, std::get<I>(stage).ahead(u(I)))), ...);
            ((got(I) = std::get<I>(stage).given(sent(I))), ...);
            ((ff(I) = std::get<I>(stage).not_asked(sent(I))), ...);
        }(std::make_index_sequence<NU>{});
        law.back_calculate(got, ff);
        last = sent;
        return sent;
    }
    T clamped(size_t i, T u) const { return std::clamp(std::clamp(u, last(i) + down(i), last(i) + up(i)), lower(i), upper(i)); }
};

/** @brief ByHand of the law @p Alone, on the limits @p box and @p rate. */
template<typename T, const auto& Alone, typename Box, typename Rate, typename... Stage>
auto by_hand(const Box& box, const Rate& rate, Stage... stage) {
    constexpr size_t NU = sizeof...(Stage);
    using L = Law<Alone, T>::Dense;
    ByHand<T, NU, L, Stage...> out{.law = L{damp::as<T>(Alone)}, .stage = {stage...}, .lower = {}, .upper = {}, .down = {}, .up = {}};
    for (size_t i = 0; i < NU; ++i) {
        out.lower(i) = static_cast<T>(box.lower[i]);
        out.upper(i) = static_cast<T>(box.upper[i]);
        out.down(i) = static_cast<T>(rate.lower[i] * kTs);
        out.up(i) = static_cast<T>(rate.upper[i] * kTs);
    }
    return out;
}

constexpr auto kNoRate = design::ActuatorRateLimits{.lower = {-1e6, -1e6, -1e6}, .upper = {1e6, 1e6, 1e6}};

/** @brief The references of tick @p k: steps that hold both inputs at a limit for a while. */
template<typename T>
constexpr ColVec<2, T> wanted(int k) {
    return {(k % 300 < 150) ? static_cast<T>(0.6) : static_cast<T>(-1.5), (k % 200 < 120) ? static_cast<T>(-0.2) : static_cast<T>(0.9)};
}

/** @brief The largest difference of the commands of @p law and of @p hand on the plant @p sys, both given the plant that @p law drives, @p tick(law, r, x) one law's tick. */
template<typename T, size_t NU, typename L, typename Hand, typename Tick>
double apart(L law, Hand hand, const StateSpace<2, NU, 2>& sys, const Tick& tick) {
    const auto   plant = damp::as<T>(*discretize(sys, kTs));
    ColVec<2, T> x{};
    double       worst = 0.0;
    for (int k = 0; k < 900; ++k) {
        const ColVec<2, T>  r = wanted<T>(k);
        const ColVec<NU, T> u = tick(law, r, x);
        const ColVec<NU, T> v = hand.step([&](auto& alone) { return tick(alone, r, x); });
        for (size_t i = 0; i < NU; ++i) {
            worst = std::max(worst, static_cast<double>(std::abs(u(i) - v(i))));
        }
        x = ColVec<2, T>((plant.A * x) + (plant.B * u));
    }
    return worst;
}

/** @brief apart, on each store of the design @p Res. */
template<const auto& Res, typename T, size_t NU, typename Hand, typename Tick>
double worst_apart(const Hand& hand, const StateSpace<2, NU, 2>& sys, const Tick& tick) {
    return std::max({apart<T>(Law<Res, T>{}, hand, sys, tick), apart<T>(typename Law<Res, T>::Tunable{}, hand, sys, tick), apart<T>(typename Law<Res, T>::Dense{damp::as<T>(Res)}, hand, sys, tick)});
}

constexpr auto step_on = [](auto& law, const auto& r, const auto& x) { return law.step(r, x); }; // y = x on both plants

template<typename T>
constexpr double kClose = 2e4 * static_cast<double>(eps<T>()); // the MPC's QP and the notches amplify a rounding

} // namespace

TEST_SUITE("Per channel") {
    TEST_CASE_TEMPLATE("a series with several commands is the law, the filters, and the clamps by hand", T, float, double) {
        CHECK(worst_apart<kSeries, T>(by_hand<T, kLqi>(kBox, kRate, hand_filter<kNotch, T>(), hand_filter<kHalf, T>()), kPair, step_on) < kClose<T>);
        CHECK(worst_apart<kSeriesFilter, T>(by_hand<T, kLqgi>(kBox, kNoRate, hand_filter<kNotch, T>(), HandThrough<T>{}), kPair, step_on) < kClose<T>);
        CHECK(worst_apart<kSeriesMpc, T>(by_hand<T, kMpc>(kBox, kNoRate, HandThrough<T>{}, hand_filter<kNotch, T>()), kPair, step_on) < kClose<T>);
        CHECK(worst_apart<kSeriesWide, T>(by_hand<T, kWideLqi>(kBox3, kNoRate, hand_filter<kNotch, T>(), HandThrough<T>{}, hand_filter<kHalf, T>()), kWide, step_on) < kClose<T>);
    }

    TEST_CASE_TEMPLATE("an actuator map with several commands is the law, the inverses, and the clamps by hand", T, float, double) {
        const HandMap<T> valve{.command = {-1, static_cast<T>(-0.5), 0, static_cast<T>(0.5), 1}, .output = {-3, -1, 0, 1, 3}, .lower = static_cast<T>(-0.2), .upper = static_cast<T>(0.2)};
        const HandMap<T> open{.command = {0, 1, 2}, .output = {2, static_cast<T>(0.5), -2}};
        const HandMap<T> zone{.lower = static_cast<T>(-0.2), .upper = static_cast<T>(0.2)};
        const auto       on_valves = [&](auto& law, const auto& r, const auto& x) { return law.step(r, x); };

        // Each law gets the plant's state from its own run: the plant takes what the valves give.
        const auto valves_apart = [&](auto law, auto hand, const auto& outputs) {
            const auto   plant = damp::as<T>(*discretize(kPair, kTs));
            ColVec<2, T> x{};
            double       worst = 0.0;
            for (int k = 0; k < 900; ++k) {
                const ColVec<2, T> r = wanted<T>(k);
                const ColVec<2, T> u = on_valves(law, r, x);
                const ColVec<2, T> v = hand.step([&](auto& alone) { return on_valves(alone, r, x); });
                worst = std::max({worst, static_cast<double>(std::abs(u(0) - v(0))), static_cast<double>(std::abs(u(1) - v(1)))});
                const ColVec<2, T> given = law.output_at(u);
                CHECK(static_cast<double>(std::abs(given(0) - outputs(u)(0))) < kClose<T>);
                CHECK(static_cast<double>(std::abs(given(1) - outputs(u)(1))) < kClose<T>);
                x = ColVec<2, T>((plant.A * x) + (plant.B * given));
            }
            return worst;
        };
        const auto map_box = design::ActuatorLimits{.lower = {-1.1, 0.0}, .upper = {1.0, 2.0}};
        const auto by_hand_map = by_hand<T, kLqi>(map_box, kNoRate, valve, open);
        const auto through_both = [&](const auto& u) { return ColVec<2, T>{valve.given(u(0)), open.given(u(1))}; };
        CHECK(valves_apart(Law<kMap, T>{}, by_hand_map, through_both) < kClose<T>);
        CHECK(valves_apart(typename Law<kMap, T>::Tunable{}, by_hand_map, through_both) < kClose<T>);
        CHECK(valves_apart(typename Law<kMap, T>::Dense{damp::as<T>(kMap)}, by_hand_map, through_both) < kClose<T>);

        const auto by_hand_zone = by_hand<T, kLqgi>(kBox, kRate, HandThrough<T>{}, zone);
        const auto through_zone = [&](const auto& u) { return ColVec<2, T>{u(0), zone.given(u(1))}; };
        CHECK(valves_apart(Law<kMapFilter, T>{}, by_hand_zone, through_zone) < kClose<T>);
        CHECK(valves_apart(typename Law<kMapFilter, T>::Tunable{}, by_hand_zone, through_zone) < kClose<T>);
    }

    TEST_CASE_TEMPLATE("a prefilter with several references is a filter on each ahead of the law", T, float, double) {
        const auto run = [](auto law, auto alone, auto first, auto second, const auto& sys) {
            const auto   plant = damp::as<T>(*discretize(sys, kTs));
            ColVec<2, T> x{};
            double       worst = 0.0;
            for (int k = 0; k < 400; ++k) {
                const ColVec<2, T> r = wanted<T>(k);
                const auto         u = law.step(r, x);
                const auto         v = alone.step(ColVec<2, T>{first(r(0)), second(r(1))}, x);
                for (size_t i = 0; i < decltype(u)::rows(); ++i) {
                    worst = std::max(worst, static_cast<double>(std::abs(u(i) - v(i))));
                }
                x = ColVec<2, T>((plant.A * x) + (plant.B * u));
            }
            return worst;
        };
        const auto smooth = [filter = Law<kSmooth, T>{}](T r) mutable { return filter.step(r); };
        const auto through = [](T r) { return r; };
        CHECK(run(Law<kSmoothed, T>{}, Law<kLqgi, T>{}, smooth, through, kPair) < kClose<T>);
        CHECK(run(typename Law<kSmoothed, T>::Dense{damp::as<T>(kSmoothed)}, Law<kLqgi, T>{}, smooth, through, kPair) < kClose<T>);
        CHECK(run(typename Law<kSmoothedWide, T>::Tunable{}, Law<kWideLqi, T>{}, smooth, smooth, kWide) < kClose<T>);

        // The filters alone, as the law of a split tick runs them.
        static constexpr auto kFilters = per_channel(kSmooth, Through{});
        Law<kFilters, T>      filters;
        Law<kSmooth, T>       one;
        for (int k = 0; k < 50; ++k) {
            const ColVec<2, T> r = wanted<T>(k);
            const ColVec<2, T> v = filters.step(r);
            CHECK(static_cast<double>(std::abs(v(0) - one.step(r(0)))) < kClose<T>);
            CHECK(v(1) == r(1));
        }
        CHECK(filters.reset(ColVec<2, T>{T{2}, T{3}}));
        CHECK(static_cast<double>(std::abs(filters.step(ColVec<2, T>{T{2}, T{3}})(0) - T{2})) < kClose<T>);
        CHECK(!filters.reset(ColVec<2, T>{T{0}, runtime_nan<T>()}));
        CHECK(static_cast<double>(std::abs(filters.step(ColVec<2, T>{T{2}, T{3}})(0) - T{2})) < kClose<T>); // nothing changed
        filters.reset();
        CHECK(filters.step(ColVec<2, T>{})(0) == T{0});
    }

    TEST_CASE_TEMPLATE("a feedforward with a matrix is the law, the gain on the references, and the clamps by hand", T, float, double) {
        // The law is told of each clamp what takes its own command toward 0, as with one command.
        const auto hand_on = [](auto alone, const auto& gain, const auto& box, const auto& rate, const auto& sys) {
            using V = decltype(ColVec<damp::remove_cvref_t<decltype(gain)>::rows(), T>{});
            return [alone, F = damp::as<T>(gain), box, rate, plant = damp::as<T>(*discretize(sys, kTs))](auto law) mutable {
                ColVec<2, T> x{};
                V            last{};
                double       worst = 0.0;
                for (int k = 0; k < 900; ++k) {
                    const ColVec<2, T> r = wanted<T>(k);
                    const V            u = law.step(r, x);
                    const V            asked = alone.step(r, x);
                    const V            ff = F * r;
                    V                  sent{};
                    V                  not_asked{};
                    for (size_t i = 0; i < V::rows(); ++i) {
                        const T sum = asked(i) + ff(i);
                        sent(i) = std::clamp(std::clamp(sum, last(i) + static_cast<T>(rate.lower[i] * kTs), last(i) + static_cast<T>(rate.upper[i] * kTs)), static_cast<T>(box.lower[i]), static_cast<T>(box.upper[i]));
                        const T cut = sent(i) - sum;
                        const T room = (cut < T{0}) ? std::min(std::min(T{0}, sent(i)) - asked(i), T{0}) : std::max(std::max(T{0}, sent(i)) - asked(i), T{0});
                        const T own = (cut < T{0}) ? std::max(cut, room) : std::min(cut, room);
                        not_asked(i) = sent(i) - asked(i) - own;
                        worst = std::max(worst, static_cast<double>(std::abs(u(i) - sent(i))));
                    }
                    alone.back_calculate(sent, not_asked);
                    last = sent;
                    x = ColVec<2, T>((plant.A * x) + (plant.B * u));
                }
                return worst;
            };
        };
        const auto pair = hand_on(Law<kLqi, T>{}, kGain, kBox, kRate, kPair);
        CHECK(damp::remove_cvref_t<decltype(pair)>{pair}(Law<kForward, T>{}) < kClose<T>);
        CHECK(damp::remove_cvref_t<decltype(pair)>{pair}(typename Law<kForward, T>::Tunable{}) < kClose<T>);
        CHECK(damp::remove_cvref_t<decltype(pair)>{pair}(typename Law<kForward, T>::Dense{damp::as<T>(kForward)}) < kClose<T>);
        auto filtered = hand_on(Law<kLqgi, T>{}, kGain, kBox, kNoRate, kPair);
        CHECK(filtered(Law<kForwardFilter, T>{}) < kClose<T>);
        auto wide = hand_on(Law<kWideLqi, T>{}, kForwardWide.gain, kBox3, kNoRate, kWide);
        CHECK(wide(Law<kForwardWide, T>{}) < kClose<T>);
    }
}

// ---------------------------------------------------------------------------------------------
// Through: no state, no code, no RAM
// ---------------------------------------------------------------------------------------------

namespace {

constexpr auto kNone = per_channel(Through{}, Through{});
constexpr auto kSeriesNone = design::series(kLqi, kNone);
constexpr auto kSeriesNoneFilter = design::series(kLqgi, kNone);
constexpr auto kSeriesNoneMpc = design::series(kMpc, kNone);
constexpr auto kMapNone = design::actuator_map(kLqi, kNone);
constexpr auto kSmoothedNone = design::prefilter(kLqgi, kNone);
constexpr auto kNotchOnce = design::series(kLqi, per_channel(kNotch, Through{}));
constexpr auto kNotchTwice = design::series(kLqi, per_channel(kNotch, kNotch));
constexpr auto kZoneOnce = design::actuator_map(kLqi, per_channel(kZone, Through{}));

template<const auto& A, const auto& B>
constexpr bool smaller = sizeof(Law<A, float>) < sizeof(Law<B, float>)
                      && sizeof(typename Law<A, float>::Tunable) < sizeof(typename Law<B, float>::Tunable)
                      && sizeof(typename Law<A, float>::Dense) < sizeof(typename Law<B, float>::Dense);
static_assert(smaller<kSeriesNone, kNotchOnce> && smaller<kNotchOnce, kNotchTwice> && smaller<kMapNone, kZoneOnce>);
static_assert(sizeof(Law<kSeriesNone, float>) == sizeof(Law<kMapNone, float>));
static_assert(sizeof(Law<kSmoothedNone, float>) == sizeof(Law<kLqgi, float>));
static_assert(damp::is_empty_v<Law<kNone, float>>);

/** @brief The laws @p a and @p b give the same commands for @p ticks ticks, bit for bit, through a track and a report. */
template<typename T, typename A, typename B>
constexpr bool same_commands(A a, B b, int ticks = 40) {
    ColVec<2, T> x{};
    for (int k = 0; k < ticks; ++k) {
        const ColVec<2, T> r = wanted<T>(k);
        if (k % 16 == 5) {
            a.track(ColVec<2, T>{T{0.25}, T{-0.5}}, r, x);
            b.track(ColVec<2, T>{T{0.25}, T{-0.5}}, r, x);
            continue;
        }
        const ColVec<2, T> u = a.step(r, x);
        const ColVec<2, T> v = b.step(r, x);
        if (!(u == v) || !(ColVec<2, T>(a.last_command()) == ColVec<2, T>(b.last_command()))) {
            return false;
        }
        if (k % 7 == 3) {
            const ColVec<2, T> sat{damp::min(u(0), T{0.125}), damp::max(u(1), T{-0.125})};
            a.back_calculate(sat);
            b.back_calculate(sat);
        }
        x = ColVec<2, T>(x + (T{0.0625} * (u - x)));
    }
    return true;
}

} // namespace

/** @brief The three spellings of the design @p Res tick under constant evaluation, and give the same commands there, to rounding. */
template<const auto& Res>
constexpr bool ticks_at_compile_time() {
    using T = float;
    Law<Res, T>                   law{};
    typename Law<Res, T>::Tunable tunable{};
    typename Law<Res, T>::Dense   dense{damp::as<T>(Res)};
    T                             worst{0};
    for (int k = 0; k < 6; ++k) {
        const ColVec<2, T> r = wanted<T>(k);
        const ColVec<2, T> x{static_cast<T>(0.1), static_cast<T>(0.0625) * static_cast<T>(k)};
        const auto         u = law.step(r, x);
        const auto         v = tunable.step(r, x);
        const auto         w = dense.step(r, x);
        for (size_t i = 0; i < decltype(u)::rows(); ++i) {
            worst = damp::max(worst, damp::max(damp::abs(u(i) - v(i)), damp::abs(u(i) - w(i))));
        }
    }
    return worst <= T{1024} * eps<T>();
}
static_assert(ticks_at_compile_time<kSeries>() && ticks_at_compile_time<kSeriesFilter>() && ticks_at_compile_time<kSeriesWide>());
static_assert(ticks_at_compile_time<kMap>() && ticks_at_compile_time<kSmoothed>() && ticks_at_compile_time<kForward>() && ticks_at_compile_time<kForwardWide>());

// `Series law{res}` is deduced to run in the design's scalar.
static_assert(damp::is_same_v<decltype(Series{damp::as<float>(kSeries)}), Law<kSeries, float>::Dense>);
static_assert(damp::is_same_v<decltype(ActuatorMap{damp::as<float>(kMap)}), Law<kMap, float>::Dense>);
static_assert(damp::is_same_v<decltype(Prefilter{damp::as<float>(kSmoothed)}), Law<kSmoothed, float>::Dense>);
static_assert(damp::is_same_v<decltype(Feedforward{damp::as<float>(kForward)}), Law<kForward, float>::Dense>);

TEST_SUITE("Per channel") {
    TEST_CASE("Through on every channel is the law alone, bit for bit") {
        // Under constant evaluation, where each expression is computed as it is written: under fast-math two inlined copies of one law may round apart.
        static_assert(same_commands<double>(Law<kSeriesNone, double>{}, Law<kLqi, double>{}));
        static_assert(same_commands<float>(Law<kSeriesNone, float>{}, Law<kLqi, float>{}));
        static_assert(same_commands<float>(typename Law<kSeriesNone, float>::Dense{damp::as<float>(kSeriesNone)}, typename Law<kLqi, float>::Dense{damp::as<float>(kLqi)}));
        static_assert(same_commands<float>(Law<kSeriesNoneFilter, float>{}, Law<kLqgi, float>{}));
        static_assert(same_commands<float>(Law<kSmoothedNone, float>{}, Law<kLqgi, float>{}));
        static_assert(same_commands<float>(Law<kMapNone, float>{}, Law<kLqi, float>{}));
        static_assert(same_commands<double>(Law<kSeriesNoneMpc, double>{}, Law<kMpc, double>{}, 8));
    }
}

// ---------------------------------------------------------------------------------------------
// Anti-windup: one input held at its limit for long, the other free
// ---------------------------------------------------------------------------------------------

namespace {

constexpr auto kHeldBox = design::ActuatorLimits{.lower = {-1.0, -10.0}, .upper = {1.0, 10.0}};
constexpr auto kLqiHeld = design::state_feedback(kPair, kTs, kCost, kIntegral, kHeldBox); // the limits in the law's own design
constexpr auto kSeriesHeld = design::series(kLqi, kNone, kHeldBox);
constexpr auto kNotchHeld = design::series(kLqi, per_channel(kNotch, kNotch), kHeldBox);
constexpr auto kForwardHeld = design::feedforward(kLqi, kGain, kHeldBox);
constexpr auto kZoneHeld = design::actuator_map(kLqi, per_channel(kZone, kZone), kHeldBox);

/** @brief What a long clamp of the first input does. */
struct LongClamp {
    double free_error{0.0};  ///< The integral of the free output's absolute error, stepped while the first input is held
    double after_error{0.0}; ///< That of the held output, once its reference can be met again
    double held{0.0};        ///< The lowest first input while held
};

/** @brief 20 s with the first reference out of the first input's reach, the second one stepped at 10 s, then 5 s with both in reach. */
template<typename T, typename L, typename Given>
LongClamp clamp_for_long(L law, const Given& given) {
    const auto   plant = damp::as<T>(*discretize(kPair, kTs));
    ColVec<2, T> x{};
    LongClamp    out{.held = 1e9};
    for (int k = 0; k < 2500; ++k) {
        const ColVec<2, T> r{(k < 2000) ? T{4} : static_cast<T>(0.5), (k < 1000) ? T{0} : T{1}};
        const ColVec<2, T> u = law.step(r, x);
        if (k > 100 && k < 2000) {
            out.held = std::min(out.held, static_cast<double>(u(0)));
        }
        if (k >= 1000 && k < 2000) {
            out.free_error += kTs * static_cast<double>(std::abs(r(1) - x(1)));
        }
        if (k >= 2000) {
            out.after_error += kTs * static_cast<double>(std::abs(r(0) - x(0)));
        }
        x = ColVec<2, T>((plant.A * x) + (plant.B * given(u)));
    }
    return out;
}

} // namespace

TEST_SUITE("Per channel") {
    TEST_CASE_TEMPLATE("with one input at its limit for 20 s, the other channel is as good as under the law's own limits", T, float, double) {
        const auto      as_sent = [](const auto& u) { return u; };
        const LongClamp alone = clamp_for_long<T>(Law<kLqiHeld, T>{}, as_sent);
        CHECK(alone.held == doctest::Approx(1.0));

        const LongClamp through = clamp_for_long<T>(Law<kSeriesHeld, T>{}, as_sent);
        CHECK(through.free_error == doctest::Approx(alone.free_error).epsilon(1e-3));
        CHECK(through.after_error == doctest::Approx(alone.after_error).epsilon(1e-3));

        const LongClamp notch = clamp_for_long<T>(Law<kNotchHeld, T>{}, as_sent);
        CHECK(notch.held == doctest::Approx(1.0));
        CHECK(notch.free_error < 1.1 * alone.free_error);
        CHECK(notch.after_error < 1.3 * alone.after_error); // the notches' lag is in the loop

        const LongClamp forward = clamp_for_long<T>(Law<kForwardHeld, T>{}, as_sent);
        CHECK(forward.held == doctest::Approx(1.0));
        CHECK(forward.free_error < 1.1 * alone.free_error);
        CHECK(forward.after_error < 1.1 * alone.after_error);

        const Law<kZoneHeld, T> zones;
        const LongClamp         zone = clamp_for_long<T>(zones, [&](const auto& u) { return zones.output_at(u); });
        CHECK(zone.held == doctest::Approx(1.0));
        CHECK(zone.free_error < 1.1 * alone.free_error);
    }
}

// ---------------------------------------------------------------------------------------------
// About an operating point far from 0
// ---------------------------------------------------------------------------------------------

namespace {

constexpr double kFar = 4096.0;
constexpr double kFarU = 512.0;
constexpr auto   kPoint = design::OperatingPoint{.x = {kFar, -kFar}, .u = {kFarU, -kFarU}, .y = {kFar, -kFar}};
constexpr auto   kFarBox = design::ActuatorLimits{.lower = {kFarU - 1.0, -kFarU - 0.5}, .upper = {kFarU + 1.0, -kFarU + 0.8}};
constexpr auto   kLqiPoint = design::state_feedback(kPair, kTs, kCost, kIntegral, kPoint);
constexpr auto   kLqgiPoint = design::state_feedback(kPair, kTs, kCost, kNoise, kIntegral, kPoint);
constexpr auto   kMpcPoint = design::mpc<10, 2>(kPair, kTs, design::MPCCost{.Qy = diag(1.0, 1.0), .Rdu = diag(0.1, 0.1)}, design::TrackedOutputs{}, kPoint);

constexpr auto kFarSeries = design::series(kLqiPoint, per_channel(kNotch, kHalf), kFarBox, kRate);
constexpr auto kFarFilter = design::series(kLqgiPoint, per_channel(kNotch, Through{}), kFarBox);
constexpr auto kFarMpc = design::series(kMpcPoint, per_channel(Through{}, kNotch), kFarBox);
constexpr auto kFarSmoothed = design::prefilter(kLqgiPoint, per_channel(kSmooth, Through{}));
constexpr auto kFarForward = design::feedforward(kLqgiPoint, kGain, kFarBox);
static_assert(kFarSeries && kFarFilter && kFarMpc && kFarSmoothed && kFarForward);

/** @brief A value handed over at run time, as a sensor's or an operator's is. */
template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}

/** @brief The two entries of @p v from the point, absolute, handed over. */
template<typename T>
ColVec<2, T> about(const ColVec<2, T>& v) {
    return {handed_over(static_cast<T>(kFar) + v(0)), handed_over(static_cast<T>(-kFar) + v(1))};
}

/** @brief The worst difference of @p far about the point and @p near on the deviations, in ulps of the point. */
template<typename T, typename Far, typename Near>
double ulps_apart(Far far, Near near) {
    double worst = 0.0;
    for (int k = 0; k < 500; ++k) {
        const ColVec<2, T> dr{(k % 200 < 100) ? T{0.5} : T{-0.25}, (k % 150 < 80) ? T{-0.125} : T{0.25}};
        const ColVec<2, T> dy{static_cast<T>(k % 64) / T{128}, static_cast<T>(k % 32) / T{-128}}; // exact at the point's resolution, in float too
        const ColVec<2, T> u = far.step(about(dr), about(dy));
        const ColVec<2, T> v = near.step(dr, dy);
        worst = std::max({worst, std::abs(static_cast<double>(u(0)) - kFarU - static_cast<double>(v(0))), std::abs(static_cast<double>(u(1)) + kFarU - static_cast<double>(v(1)))});
    }
    return worst / (kFar * static_cast<double>(eps<T>()));
}

template<const auto& Far, const auto& Near, typename T>
double worst_ulps() {
    using Tunable = Law<Far, T>::Tunable;
    using Dense = Law<Far, T>::Dense;
    return std::max({ulps_apart<T>(Law<Far, T>{}, Law<Near, T>{}), ulps_apart<T>(Tunable{}, Law<Near, T>{}), ulps_apart<T>(Dense{damp::as<T>(Far)}, Law<Near, T>{})});
}

} // namespace

TEST_SUITE("Per channel") {
    TEST_CASE_TEMPLATE("about a far point each operator is itself on the deviations, to a few ulps of the point", T, float, double) {
        CHECK(worst_ulps<kFarSeries, kSeries, T>() <= 16.0);
        CHECK(worst_ulps<kFarFilter, kSeriesFilter, T>() <= 16.0);
        CHECK(worst_ulps<kFarMpc, kSeriesMpc, T>() <= 32.0);
        CHECK(worst_ulps<kFarSmoothed, kSmoothed, T>() <= 16.0);
        CHECK(worst_ulps<kFarForward, kForwardFilter, T>() <= 16.0);
    }

    TEST_CASE_TEMPLATE("each rests at the point's u, and moves with it", T, float, double) {
        const T    near_u = static_cast<T>(64) * eps<T>() * static_cast<T>(kFarU);
        const auto at_rest = [&](const ColVec<2, T>& u, T first, T second) { return std::abs(u(0) - first) <= near_u && std::abs(u(1) - second) <= near_u; };
        const auto check = [&](auto law) {
            const ColVec<2, T> here = about(ColVec<2, T>{});
            CHECK(at_rest(law.last_command(), static_cast<T>(kFarU), static_cast<T>(-kFarU)));
            CHECK(at_rest(law.step(here, here), static_cast<T>(kFarU), static_cast<T>(-kFarU)));
            static_cast<void>(law.step(about(ColVec<2, T>{T{1}, T{0}}), here));
            law.reset();
            CHECK(at_rest(law.step(here, here), static_cast<T>(kFarU), static_cast<T>(-kFarU)));

            const ColVec<2, T> there{T{8}, T{4}};
            CHECK(!law.set_operating_point(design::OperatingPoint{.x = there, .u = ColVec<2, T>{T{0}, runtime_nan<T>()}, .y = there}));
            CHECK(at_rest(law.step(here, here), static_cast<T>(kFarU), static_cast<T>(-kFarU)));
            CHECK(law.set_limits(design::ActuatorLimits{.lower = {T{-600}, T{-600}}, .upper = {T{600}, T{600}}}));
            CHECK(law.set_operating_point(design::OperatingPoint{.x = there, .u = ColVec<2, T>{T{2}, T{3}}, .y = there}));
            CHECK(law.operating_point().u(1) == T{3});
            law.reset();
            CHECK(at_rest(law.step(there, there), T{2}, T{3}));
        };
        check(typename Law<kFarFilter, T>::Dense{damp::as<T>(kFarFilter)});
        check(typename Law<kFarSeries, T>::Dense{damp::as<T>(kFarSeries)});
        check(typename Law<kFarForward, T>::Dense{damp::as<T>(kFarForward)});
        check(typename Law<kFarForward, T>::Tunable{});
        typename Law<kFarSmoothed, T>::Dense smoothed{damp::as<T>(kFarSmoothed)};
        const ColVec<2, T>                   there{T{8}, T{4}};
        CHECK(smoothed.set_operating_point(design::OperatingPoint{.x = there, .u = ColVec<2, T>{T{2}, T{3}}, .y = there}));
        smoothed.reset();
        CHECK(at_rest(smoothed.step(there, there), T{2}, T{3}));
    }
}

// ---------------------------------------------------------------------------------------------
// The contract: the handover, the limits, the reports, and a redesign
// ---------------------------------------------------------------------------------------------

namespace {

constexpr auto kSeriesStiff = design::series(design::state_feedback(kPair, kTs, design::LQRCost{.Q = diag(40.0, 20.0), .R = diag(1.0, 1.0)}, kIntegral), per_channel(design::notch({.center = 8.0, .Q = 1.0}, kTs), kHalf), kBox, kRate);
constexpr auto kSeriesFailed = design::series(kLqi, per_channel(kNotch, design::FirstOrderSectionResult<double>{.b0 = -0.1, .b1 = 0.0, .a1 = -0.9, .Ts = kTs}), kBox); // a sign inversion

} // namespace

TEST_SUITE("Per channel") {
    TEST_CASE_TEMPLATE("a track hands over with no bump, in the limits and past them", T, float, double) {
        const auto check = [](auto law, const ColVec<2, T>& u, const ColVec<2, T>& next) {
            const ColVec<2, T> r{static_cast<T>(0.2), static_cast<T>(-0.1)};
            const ColVec<2, T> x{static_cast<T>(0.1), static_cast<T>(0.1)};
            for (int k = 0; k < 50; ++k) {
                static_cast<void>(law.step(r, x));
            }
            for (int k = 0; k < 400; ++k) {
                law.track(u, r, x);
            }
            CHECK(ColVec<2, T>(law.last_command()) == u);
            const ColVec<2, T> first = law.step(r, x);
            CHECK(static_cast<double>(std::abs(first(0) - next(0))) < 0.02);
            CHECK(static_cast<double>(std::abs(first(1) - next(1))) < 0.02);
        };
        const ColVec<2, T> in{static_cast<T>(0.4), static_cast<T>(-0.3)};
        const ColVec<2, T> past{T{2}, T{-2}};
        const ColVec<2, T> ends{T{1}, static_cast<T>(-0.5)};
        check(Law<kSeriesFilter, T>{}, in, in);
        check(Law<kSeriesFilter, T>{}, past, ends);
        check(Law<kForwardFilter, T>{}, in, in);
        check(Law<kForwardFilter, T>{}, past, ends);
        check(typename Law<kMapFilter, T>::Tunable{}, in, in);
        check(Law<kSmoothed, T>{}, in, in);
        check(Law<kSeriesMpc, T>{}, in, in);
    }

    TEST_CASE_TEMPLATE("while another source drives the actuators, the law's filter takes what they give as the plant's input", T, float, double) {
        const auto check = [](auto law) {
            Law<kLqgi, T>      alone;
            const ColVec<2, T> r{static_cast<T>(0.2), static_cast<T>(-0.1)};
            const ColVec<2, T> u{static_cast<T>(0.4), static_cast<T>(-0.7)}; // the second past its limit, and its dead zone takes 0.2 of it
            for (int k = 0; k < 60; ++k) {
                const ColVec<2, T> y{static_cast<T>(0.002) * static_cast<T>(k), static_cast<T>(0.1)};
                law.track(u, r, y);
                alone.track(law.output_at(u), r, y);
                CHECK(static_cast<double>(std::abs(law.law().estimator.state()(0) - alone.estimator.state()(0))) < kClose<T>);
                CHECK(static_cast<double>(std::abs(law.law().estimator.state()(1) - alone.estimator.state()(1))) < kClose<T>);
            }
        };
        check(Law<kMapFilter, T>{});
        check(typename Law<kMapFilter, T>::Tunable{});
        check(typename Law<kMapFilter, T>::Dense{damp::as<T>(kMapFilter)});
    }

    TEST_CASE_TEMPLATE("the limits, the reports, and what a law that does not run gives", T, float, double) {
        const auto check = [](auto law) {
            const ColVec<2, T> far{T{50}, T{50}};
            const ColVec<2, T> x{};
            CHECK(law.valid());
            CHECK(!law.saturated());
            CHECK(law.sample_time() == static_cast<T>(kTs));
            for (int k = 0; k < 100; ++k) {
                const ColVec<2, T> u = law.step(far, x);
                CHECK((u(0) <= T{1} && u(1) <= static_cast<T>(0.8)));
            }
            CHECK(law.saturated());
            CHECK(law.actuator_limits().upper[1] == static_cast<T>(0.8));
            const auto before = law.actuator_limits();
            CHECK(!law.set_limits(design::ActuatorLimits{.lower = {T{0}, T{1}}, .upper = {T{1}, T{-1}}}));
            CHECK(!law.set_limits(design::ActuatorLimits{.lower = {T{0}, runtime_nan<T>()}, .upper = {T{1}, T{1}}}));
            CHECK(law.actuator_limits().lower[0] == before.lower[0]);
            CHECK(law.set_limits(design::ActuatorLimits{.lower = {T{-2}, T{-3}}, .upper = {static_cast<T>(0.25), static_cast<T>(0.125)}}));
            const ColVec<2, T> u = law.step(far, x);
            CHECK(u(0) == static_cast<T>(0.25));
            CHECK(u(1) == static_cast<T>(0.125));
            CHECK(ColVec<2, T>(law.last_command()) == u);
            law.reset();
            CHECK(ColVec<2, T>(law.last_command()) == x);
        };
        check(typename Law<kSeriesFilter, T>::Tunable{});
        check(typename Law<kSeriesFilter, T>::Dense{damp::as<T>(kSeriesFilter)});
        check(typename Law<kForwardFilter, T>::Tunable{});
        check(typename Law<kForwardFilter, T>::Dense{damp::as<T>(kForwardFilter)});

        typename Law<kSeriesFilter, T>::Dense filtered{damp::as<T>(kSeriesFilter)};
        static_cast<void>(filtered.step(ColVec<2, T>{}, ColVec<2, T>{runtime_nan<T>(), T{0}}));
        CHECK(filtered.last_status() == UpdateStatus::refused);
        static_cast<void>(filtered.step(ColVec<2, T>{}, ColVec<2, T>{}));
        CHECK(filtered.last_status() == UpdateStatus::ok);

        typename Law<kSeries, T>::Dense none;
        CHECK(!none.valid());
        CHECK(none.step(ColVec<2, T>{T{1}, T{1}}, ColVec<2, T>{}) == ColVec<2, T>{});
        typename Law<kSeries, T>::Dense refused{damp::as<T>(kSeries)};
        CHECK(!refused.set_gains(damp::as<T>(kSeriesFailed)));
        CHECK(refused.valid());
    }

    TEST_CASE_TEMPLATE("set_gains(res) installs another design, the limits and the memory kept", T, float, double) {
        const auto check = [](auto law, const auto& next, auto fresh) {
            CHECK(law.set_limits(design::ActuatorLimits{.lower = {T{-9}, T{-9}}, .upper = {T{9}, T{9}}}));
            CHECK(fresh.set_limits(design::ActuatorLimits{.lower = {T{-9}, T{-9}}, .upper = {T{9}, T{9}}}));
            CHECK(law.set_gains(next));
            for (int k = 0; k < 100; ++k) {
                const ColVec<2, T> r = wanted<T>(k);
                const ColVec<2, T> u = law.step(r, ColVec<2, T>{});
                const ColVec<2, T> v = fresh.step(r, ColVec<2, T>{});
                CHECK(static_cast<double>(std::abs(u(0) - v(0))) < 1e4 * static_cast<double>(eps<T>()));
                CHECK(static_cast<double>(std::abs(u(1) - v(1))) < 1e4 * static_cast<double>(eps<T>()));
            }
        };
        const auto stiff = damp::as<T>(kSeriesStiff);
        check(typename Law<kSeries, T>::Dense{damp::as<T>(kSeries)}, stiff, typename Law<kSeriesStiff, T>::Dense{stiff});
        check(typename Law<kSeries, T>::Tunable{}, stiff, typename Law<kSeriesStiff, T>::Dense{stiff});
        static constexpr auto kForwardOther = design::feedforward(kLqi, Matrix{{0.2, 0.0}, {0.4, -1.0}}, kBox, kRate);
        check(typename Law<kForward, T>::Tunable{}, damp::as<T>(kForwardOther), typename Law<kForwardOther, T>::Dense{damp::as<T>(kForwardOther)});
        typename Law<kForward, T>::Tunable masked;
        CHECK(!masked.set_gains(damp::as<T>(design::feedforward(kLqi, Matrix{{0.2, 0.3}, {0.4, -1.0}}, kBox, kRate)))); // the design's gain has a zero there
        static_assert(!requires(Law<kSeries, T>& law) { law.set_gains(kSeriesStiff); });
        static_assert(!requires(typename Law<kSeriesFilter, T>::Dense& law) { law.set_gains(kSeriesStiff); }); // Through where the other has a filter
    }
}

// ---------------------------------------------------------------------------------------------
// Among the other composites
// ---------------------------------------------------------------------------------------------

namespace {

// A drive on each axis: the currents' law inside, with a notch on each voltage, and the speeds' around it.
constexpr StateSpace kDrives{.A = Matrix{{-100.0, 0.0, -5.0, 0.0}, {0.0, -80.0, 0.0, -5.0}, {50.0, 5.0, -1.0, 0.0}, {5.0, 40.0, 0.0, -1.0}}, .B = Matrix{{100.0, 0.0}, {0.0, 80.0}, {0.0, 0.0}, {0.0, 0.0}}, .C = Matrix<4, 4>::identity()};
constexpr StateSpace kWindings{.A = Matrix{{-100.0, 0.0}, {0.0, -80.0}}, .B = Matrix{{100.0, 0.0}, {0.0, 80.0}}, .C = Matrix<2, 2>::identity()};
constexpr double     kFast = 1e-3;
constexpr auto       kHum = design::notch({.center = 300.0, .Q = 1.0}, kFast);
constexpr auto       kVolts = design::ActuatorLimits{.lower = {-2.0, -2.0}, .upper = {2.0, 2.0}};
constexpr auto       kCurrents = design::series(design::state_feedback(kWindings, kFast, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(0.1, 0.1)}, design::IntegralAction{.Q = diag(1e5, 1e5)}), per_channel(kHum, kHum), kVolts);
constexpr StateSpace kSpeeds{.A = Matrix{{-1.0, 0.0}, {0.0, -1.0}}, .B = Matrix{{50.0, 5.0}, {5.0, 40.0}}, .C = Matrix<2, 2>::identity()};
constexpr auto       kSpeedLaw = design::state_feedback(kSpeeds, 10.0 * kFast, design::LQRCost{.Q = diag(1.0, 1.0), .R = diag(20.0, 20.0)}, design::IntegralAction{.Q = diag(200.0, 200.0)});
constexpr auto       kAmps = design::ActuatorLimits{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}};
constexpr auto       kDriveLaw = design::cascade(design::series(kSpeedLaw, per_channel(design::lowpass_1st({.cutoff = 20.0}, 10.0 * kFast), Through{}), kAmps), kCurrents, design::InnerTicks{10});
constexpr auto       kDriveSmooth = design::prefilter(kDriveLaw, per_channel(design::lowpass_2nd({.cutoff = 5.0}, kFast), Through{}));
static_assert(kCurrents && kSpeedLaw && kDriveLaw && kDriveSmooth);

} // namespace

TEST_SUITE("Per channel") {
    TEST_CASE_TEMPLATE("it is an inner and an outer law of a cascade, under a prefilter", T, float, double) {
        const auto check = [](auto law) {
            const auto   plant = damp::as<T>(*discretize(kDrives, kFast));
            ColVec<4, T> x{};
            for (int k = 0; k < 4000; ++k) {
                const ColVec<2, T> speeds{x(2), x(3)};
                const ColVec<2, T> currents{x(0), x(1)};
                const ColVec<2, T> u = law.step(ColVec<2, T>{T{5}, (k < 1000) ? T{0} : T{-4}}, speeds, currents);
                CHECK((std::abs(u(0)) <= T{2} && std::abs(u(1)) <= T{2}));
                CHECK((std::abs(currents(0)) <= T{2} && std::abs(currents(1)) <= T{2}));
                x = ColVec<4, T>((plant.A * x) + (plant.B * u));
            }
            CHECK(static_cast<double>(x(2)) == doctest::Approx(5.0).epsilon(0.01));
            CHECK(static_cast<double>(x(3)) == doctest::Approx(-4.0).epsilon(0.01));
        };
        check(Law<kDriveSmooth, T>{});
        check(typename Law<kDriveLaw, T>::Dense{damp::as<T>(kDriveLaw)});
    }

    TEST_CASE_TEMPLATE("it takes a composite, a table, and an adaptive design's plant", T, float, double) {
        static constexpr auto kBoth = design::prefilter(kSeries, per_channel(kSmooth, kSmooth));
        static constexpr auto kSwapped = design::series(design::prefilter(kLqi, per_channel(kSmooth, kSmooth)), per_channel(kNotch, kHalf), kBox, kRate);
        static constexpr auto kAll = design::actuator_map(design::series(design::feedforward(kLqi, kGain), per_channel(kNotch, Through{})), per_channel(kZone, kZone), kBox);
        static_assert(kBoth && kSwapped && kAll);
        Law<kBoth, T>    outside;
        Law<kSwapped, T> inside;
        Law<kAll, T>     all;
        for (int k = 0; k < 400; ++k) {
            const ColVec<2, T> x{static_cast<T>(0.1), static_cast<T>(-0.1)};
            const ColVec<2, T> a = outside.step(wanted<T>(k), x);
            const ColVec<2, T> b = inside.step(wanted<T>(k), x);
            CHECK(static_cast<double>(std::abs(a(0) - b(0)) + std::abs(a(1) - b(1))) < 1e3 * static_cast<double>(eps<T>()));
            const ColVec<2, T> c = all.step(wanted<T>(k), x);
            CHECK((std::abs(c(0)) <= T{1} && c(1) <= static_cast<T>(0.8)));
        }

        static constexpr auto kDesignAt = [](const auto& plant) {
            using S = damp::remove_cvref_t<decltype(plant.A(0, 0))>;
            const auto law = design::state_feedback(plant, static_cast<S>(kTs), damp::as<S>(kCost), design::IntegralAction{.Q = damp::as<S>(diag(20.0, 20.0))});
            return design::series(law, damp::as<S>(per_channel(kNotch, Through{})), design::ActuatorLimits{.lower = {S{-1}, S{-1}}, .upper = {S{1}, S{1}}});
        };
        static constexpr auto kAdaptive = design::adaptive(kPair, kDesignAt);
        Law<kAdaptive, T>     adaptive;
        CHECK(adaptive.valid());
        StateSpace moved = damp::as<T>(kPair);
        moved.B(0, 0) = T{2};
        CHECK(adaptive.set_plant(moved));
        const auto                                    again = kDesignAt(moved);
        damp::remove_cvref_t<decltype(Series{again})> fresh{again};
        const ColVec<2, T>                            u = adaptive.step(ColVec<2, T>{T{1}, T{0}}, ColVec<2, T>{});
        const ColVec<2, T>                            v = fresh.step(ColVec<2, T>{T{1}, T{0}}, ColVec<2, T>{});
        CHECK(static_cast<double>(std::abs(u(0) - v(0))) < 1e3 * static_cast<double>(eps<T>()));

        static constexpr auto kTable = design::schedule({0.0, 1.0}, [](double p) { return design::state_feedback(kPair, kTs, design::LQRCost{.Q = diag(4.0 + p, 2.0), .R = diag(1.0, 1.0)}, kIntegral); });
        static constexpr auto kOnTable = design::series(kTable, per_channel(kNotch, Through{}), kBox);
        static_assert(kOnTable.success);
        Law<kOnTable, T> scheduled;
        CHECK(scheduled.law().set_schedule(static_cast<T>(0.5)));
        const ColVec<2, T> w = scheduled.step(ColVec<2, T>{T{1}, T{1}}, ColVec<2, T>{});
        CHECK((w(0) > T{0} && w(1) > T{0}));
    }

    TEST_CASE("a feedforward's block is its tick, and close_loop takes it") {
        const auto runs_as = [](auto law, const auto& block) {
            ColVec<damp::remove_cvref_t<decltype(block)>::states, double> z{};
            ColVec<2>                                                     x{};
            const auto                                                    plant = *discretize(kPair, kTs);
            double                                                        worst = 0.0;
            for (int k = 0; k < 300; ++k) {
                const ColVec<2> r = wanted<double>(k);
                const ColVec<4> in{r(0), r(1), x(0), x(1)};
                const ColVec<2> u = law.step(r, x);
                const ColVec<2> v = (block.C * z) + (block.D * in);
                worst = std::max({worst, std::abs(u(0) - v(0)), std::abs(u(1) - v(1))});
                z = (block.A * z) + (block.B * in);
                x = (plant.A * x) + (plant.B * u);
            }
            return worst;
        };
        static constexpr auto kFree = design::feedforward(kLqi, kGain);
        static constexpr auto kFreeFilter = design::feedforward(kLqgi, kGain);
        CHECK(runs_as(Law<kFree, double>{}, kFree.to_state_space()) < 1e-10);
        CHECK(runs_as(Law<kFreeFilter, double>{}, kFreeFilter.to_state_space()) < 1e-10);

        const auto settles = [](const auto& closed) { // on its references: the integrators take what the gain gives too much
            const auto&                                                         loop = closed.loop;
            ColVec<damp::remove_cvref_t<decltype(closed.loop)>::states, double> z{};
            const ColVec<2>                                                     r{1.0, -2.0};
            for (int k = 0; k < 3000; ++k) {
                z = (loop.A * z) + (loop.B * r);
            }
            const ColVec<2> y = loop.C * z;
            return closed.success && std::abs(y(0) - 1.0) < 1e-6 && std::abs(y(1) + 2.0) < 1e-6;
        };
        CHECK(settles(design::close_loop(kPair, kFree)));
        CHECK(settles(design::close_loop(kPair, kFreeFilter)));
    }
}
