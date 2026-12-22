// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// One NaN or ±Inf in any argument of a tick leaves an LQ law or an MPC able to recover (#585): the
// tick returns a command inside the limits, last_status() says refused until the next good tick, and
// the loop comes back to y_ref. Before, an LQGI's integrator took it, the clamp turned the command
// into one of its limits, and the law stayed there with valid() true.

#include <cmath>
#include <cstddef>

#include "damp/controllers/adrc.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqgi.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;

namespace {

// ---- the plant ----------------------------------------------------------------------------------

constexpr double     kTs = 0.02;                                                                                       // [s]
constexpr StateSpace kPlant{.A = Matrix{{0.0, 1.0}, {0.0, -1.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}}; // 1/(s(s+1))
constexpr double     kMax = 24.0;                                                                                      // |u|

constexpr design::LQRCost             kCost{.Q = diag(100.0, 1.0), .R = 0.01};
constexpr design::KalmanNoise         kNoise{.Q = diag(0.01, 1.0), .R = 1e-6};
constexpr design::InputDisturbance    kLoad{.walk = 100.0};
constexpr design::MeasuredDisturbance kPush{.Bd = Matrix{{0.0}, {1.0}}};
constexpr design::ActuatorLimits      kInput{.lower = {-kMax}, .upper = {kMax}};
constexpr design::ActuatorRateLimits  kRate{.lower = {-600.0}, .upper = {600.0}}; // per second
constexpr design::IntegralAction      kIntegral{.Q = 400.0};
constexpr design::IntegralAction      kTracking{.Q = 400.0, .tracking_time = 0.1};
constexpr design::InputDelay<2>       kLate{2 * kTs};
constexpr design::OperatingPoint      kFar{.x = {4096.0, 0.0}, .u = {3.0}, .y = {4096.0}};
constexpr design::Handover            kHandover{.fade_time = 0.1};
constexpr design::TrackedOutputs<0>   kTracked{};
constexpr design::MPCCost             kMpcCost{.Qy = 100.0, .Rdu = 1e-5};

/// The plant sampled exactly under a held input, with the load and the point's input on it.
struct Plant {
    double x1{0.0};
    double x2{0.0};
    double u_op{0.0}; ///< The input that holds it at rest
    double load{0.0}; ///< Adds to u
    size_t late{0};   ///< Periods an input takes to arrive
    double sent[3]{}; ///< The inputs on their way, the newest first

    void step(double u) {
        sent[2] = sent[1];
        sent[1] = sent[0];
        sent[0] = u;
        const double v = sent[late] + load - u_op;
        const double a = std::exp(-kTs);
        x1 += ((1.0 - a) * x2) + ((kTs - (1.0 - a)) * v);
        x2 = (a * x2) + ((1.0 - a) * v);
    }
};

// ---- the ticks ----------------------------------------------------------------------------------

/// What a tick takes, over every form.
enum class Arg { none,
                 reading,
                 y_ref,
                 x_ref,
                 u_ref,
                 d };

constexpr Arg kArgs[]{Arg::reading, Arg::y_ref, Arg::x_ref, Arg::u_ref, Arg::d};

template<typename T>
struct Args {
    ColVec<1, T> y_ref{};
    ColVec<2, T> x_ref{};
    ColVec<1, T> u_ref{};
    ColVec<1, T> d{};
    ColVec<2, T> x{}; ///< The state, whose first entry is the reading through a filter
};

/// The law's reading of @p a: the state, or the output.
template<typename Law, typename T>
auto reading_of(const Args<T>& a) {
    if constexpr (Law::Measurement::rows() == 1) {
        return ColVec<1, T>{a.x(0)};
    } else {
        return a.x;
    }
}

/// Calls @p f with the widest form's arguments before the reading that @p law's control takes.
template<typename Law, typename T, typename F>
auto with_args(Law& law, const Args<T>& a, const F& f) {
    if constexpr (requires { law.control(a.y_ref, a.x_ref, a.u_ref, a.d); }) {
        return f(a.y_ref, a.x_ref, a.u_ref, a.d);
    } else if constexpr (requires { law.control(a.y_ref, a.x_ref, a.u_ref); }) {
        return f(a.y_ref, a.x_ref, a.u_ref);
    } else {
        static_assert(requires { law.control(a.x_ref, a.u_ref); }, "a regulator");
        return f(a.x_ref, a.u_ref);
    }
}

/// Whether @p law's tick takes @p arg.
template<typename Law, typename T>
bool takes(Law& law, Arg arg) {
    const Args<T> a{};
    if (arg == Arg::d) {
        return requires { law.control(a.y_ref, a.x_ref, a.u_ref, a.d); };
    }
    if (arg == Arg::y_ref) {
        return requires { law.control(a.y_ref); } || requires { law.control(a.y_ref, a.d); };
    }
    return true;
}

template<typename Law, typename T>
T step(Law& law, const Args<T>& a) {
    return with_args(law, a, [&](const auto&... v) { return law.step(v..., reading_of<Law>(a)); });
}

/// step() in its parts, the low-latency order: the command goes out before the next predict.
template<typename Law, typename T>
T split(Law& law, const Args<T>& a) {
    law.update(reading_of<Law>(a));
    const T u = with_args(law, a, [&](const auto&... v) { return law.control(v...); });
    law.back_calculate(u);
    law.predict();
    return u;
}

template<typename Law, typename T>
void track(Law& law, const ColVec<1, T>& u, const Args<T>& a) {
    with_args(law, a, [&](const auto&... v) { law.track(u, v..., reading_of<Law>(a)); });
}

template<typename T>
T non_finite(int k) {
    if (k == 0) {
        return runtime_nan<T>();
    }
    return (k == 1) ? runtime_inf<T>() : -runtime_inf<T>();
}

template<typename T>
Args<T> spoiled(Args<T> a, Arg arg, T v) {
    switch (arg) {
        case Arg::reading:
            a.x(0) = v;
            break;
        case Arg::y_ref:
            a.y_ref(0) = v;
            break;
        case Arg::x_ref:
            a.x_ref(0) = v;
            break;
        case Arg::u_ref:
            a.u_ref(0) = v;
            break;
        case Arg::d:
            a.d(0) = v;
            break;
        case Arg::none:
            break;
    }
    return a;
}

/// How a loop meets the plant.
struct Loop {
    double y_op{0.0};    ///< The point's output
    double u_op{0.0};    ///< The point's input
    double load{0.0};    ///< A load on the input, measured where the law takes d
    size_t late{0};      ///< Periods an input takes to arrive
    bool   offset{true}; ///< The law clears the load's offset (integrators, a disturbance model, or a measured d)
};

template<typename T>
struct Bench {
    Loop  loop;
    Plant plant;

    explicit Bench(const Loop& l) : loop(l) {
        plant.u_op = l.u_op;
        plant.load = l.offset ? l.load : 0.0;
        plant.late = l.late;
        for (double& u : plant.sent) {
            u = l.u_op;
        }
    }

    /// This tick's arguments: the reference one unit past the point, or the regulator's (x_ref, u_ref) there.
    template<typename Law>
    Args<T> args(Law& law) const {
        Args<T> a{};
        a.x = {static_cast<T>(loop.y_op + plant.x1), static_cast<T>(plant.x2)};
        a.d(0) = static_cast<T>(plant.load);
        if (takes<Law, T>(law, Arg::y_ref)) {
            a.y_ref(0) = static_cast<T>(loop.y_op + 1.0);
        } else {
            a.x_ref(0) = static_cast<T>(loop.y_op + 1.0); // absolute, on a regulator
            a.u_ref(0) = static_cast<T>(loop.u_op);
        }
        return a;
    }

    template<typename Law>
    void run(Law& law, int ticks, bool parts) {
        for (int k = 0; k < ticks; ++k) {
            const Args<T> a = args(law);
            plant.step(static_cast<double>(parts ? split(law, a) : step(law, a)));
        }
    }

    [[nodiscard]] double error() const { return std::abs(plant.x1 - 1.0); }
};

/// The loop's band about y_ref: a float resolves 4.9e-4 at 4096.
constexpr double kBand = 0.01;

template<typename T>
bool inside(T u) {
    return damp::isfinite(u) && u >= static_cast<T>(-kMax) && u <= static_cast<T>(kMax);
}

/// One bad argument in a settled loop, on step() and on the split tick: refused, and the loop comes back.
template<typename T, typename Law>
void check_ticks(const Law& fresh, const Loop& loop) {
    constexpr bool kFiltered = Law::Measurement::rows() == 1;
    for (const bool parts : {false, true}) {
        CAPTURE(parts);
        Law      settled = fresh;
        Bench<T> bench(loop);
        bench.run(settled, 1500, parts);
        REQUIRE(bench.error() < kBand);
        REQUIRE(settled.last_status() == UpdateStatus::ok);

        for (const Arg arg : kArgs) {
            if (!takes<Law, T>(settled, arg)) {
                continue;
            }
            for (int k = 0; k < 3; ++k) {
                CAPTURE(static_cast<int>(arg));
                CAPTURE(k);
                Law           law = settled;
                Bench<T>      b = bench;
                const Args<T> before = b.args(law);
                const T       u0 = parts ? split(law, before) : step(law, before);
                b.plant.step(static_cast<double>(u0));

                const Args<T> bad = spoiled(b.args(law), arg, non_finite<T>(k));
                const T       u = parts ? split(law, bad) : step(law, bad);
                CHECK(law.last_status() == UpdateStatus::refused);
                CHECK(inside(u));
                if (arg != Arg::reading || !kFiltered) {
                    CHECK(u == u0); // the last command; on a filter a refused reading leaves its prediction to command from
                } else {
                    CHECK(static_cast<double>(damp::abs(u - u0)) < 0.2 * kMax); // a float resolves 4.9e-4 at 4096, and the gain multiplies it
                }
                b.plant.step(static_cast<double>(u));

                const Args<T> good = b.args(law);
                const T       next = parts ? split(law, good) : step(law, good);
                CHECK(law.last_status() == UpdateStatus::ok);
                CHECK(inside(next));
                b.plant.step(static_cast<double>(next));
                b.run(law, 1500, parts);
                CHECK(b.error() < kBand);
            }
        }
    }
}

/// A bad u_sat, u_ff, or u, and bad arguments beside a good u.
template<typename T, typename Law>
void check_reports(const Law& fresh, const Loop& loop) {
    Law      settled = fresh;
    Bench<T> bench(loop);
    bench.run(settled, 1500, false);
    REQUIRE(bench.error() < kBand);

    for (int k = 0; k < 3; ++k) {
        CAPTURE(k);
        const ColVec<1, T> bad{non_finite<T>(k)};
        for (int which = 0; which < 4; ++which) {
            CAPTURE(which);
            Law           law = settled;
            Bench<T>      b = bench;
            const Args<T> a = b.args(law);
            T             u = step(law, a);
            if (which == 0) {
                law.back_calculate(bad);
            } else if (which == 1) {
                law.back_calculate(ColVec<1, T>{u}, bad);
            }
            if (which >= 2) {
                b.plant.step(static_cast<double>(u));
                const Args<T> now = b.args(law);
                if (which == 2) {
                    track(law, bad, now);
                } else {
                    track(law, ColVec<1, T>{u}, spoiled(now, Arg::x_ref, bad(0)));
                }
            }
            CHECK(law.last_status() == UpdateStatus::refused);
            b.plant.step(static_cast<double>(u));
            u = step(law, b.args(law));
            CHECK(law.last_status() == UpdateStatus::ok);
            CHECK(inside(u));
            b.plant.step(static_cast<double>(u));
            b.run(law, 1500, false);
            CHECK(b.error() < kBand);
        }
    }

    Law reset = settled;
    reset.back_calculate(ColVec<1, T>{runtime_nan<T>()});
    reset.reset();
    CHECK(reset.last_status() == UpdateStatus::ok);
}

template<typename T, typename Law>
void check(const Law& fresh, const Loop& loop) {
    REQUIRE(fresh.valid());
    CHECK(fresh.last_status() == UpdateStatus::ok);
    check_ticks<T>(fresh, loop);
    check_reports<T>(fresh, loop);
}

/// The `Law` of a `constexpr` design.
template<const auto& Res, typename T>
void check_law(const Loop& loop) {
    check<T>(Law<Res, T>{}, loop);
}

/// Its three stores.
template<const auto& Res, typename T>
void check_stores(const Loop& loop) {
    SUBCASE("Law") { check_law<Res, T>(loop); }
    SUBCASE("Tunable") { check<T>(typename Law<Res, T>::Tunable{}, loop); }
    SUBCASE("Dense") { check<T>(typename Law<Res, T>::Dense{damp::as<T>(Res)}, loop); }
}

// ---- the designs --------------------------------------------------------------------------------

constexpr Loop kPlain{};
constexpr Loop kLoaded{.load = 2.0};
constexpr Loop kAtPoint{.y_op = 4096.0, .u_op = 3.0};
constexpr Loop kLoadedAtPoint{.y_op = 4096.0, .u_op = 3.0, .load = 2.0};
constexpr Loop kDelayed{.late = 2};
constexpr Loop kDelayedLoaded{.load = 2.0, .late = 2};

constexpr auto kRegulator = design::state_feedback(kPlant, kTs, kCost, kInput);
constexpr auto kLqr = design::state_feedback(kPlant, kTs, kCost, kTracked, kInput);
constexpr auto kLqrRate = design::state_feedback(kPlant, kTs, kCost, kTracked, kInput, kRate);
constexpr auto kLqrPushed = design::state_feedback(kPlant, kTs, kCost, kTracked, kPush, kInput);
constexpr auto kLqi = design::state_feedback(kPlant, kTs, kCost, kIntegral, kInput);
constexpr auto kLqiTracking = design::state_feedback(kPlant, kTs, kCost, kTracking, kInput, kHandover);
constexpr auto kLqiFar = design::state_feedback(kPlant, kTs, kCost, kIntegral, kInput, kFar);
constexpr auto kLqiLate = design::state_feedback(kPlant, kTs, kCost, kIntegral, kInput, kLate);
constexpr auto kLqgi = design::state_feedback(kPlant, kTs, kCost, kNoise, kIntegral, kInput);
constexpr auto kLqgiTracking = design::state_feedback(kPlant, kTs, kCost, kNoise, kTracking, kInput, kRate);
constexpr auto kLqgiFar = design::state_feedback(kPlant, kTs, kCost, kNoise, kIntegral, kInput, kFar);
constexpr auto kLqgiLate = design::state_feedback(kPlant, kTs, kCost, kNoise, kIntegral, kInput, kLate);
constexpr auto kLqg = design::state_feedback(kPlant, kTs, kCost, kNoise, kTracked, kInput);
constexpr auto kLqgLoad = design::state_feedback(kPlant, kTs, kCost, kNoise, kLoad, kInput);
constexpr auto kLqgLoadFar = design::state_feedback(kPlant, kTs, kCost, kNoise, kLoad, kInput, kFar);
constexpr auto kLqgPushed = design::state_feedback(kPlant, kTs, kCost, kNoise, kTracked, kPush, kInput);
constexpr auto kLqgLate = design::state_feedback(kPlant, kTs, kCost, kNoise, kLoad, kInput, kLate);
constexpr auto kAdrc = design::adrc(kPlant, kTs, design::ADRCGains{.bandwidth = 5.0, .observer_bandwidth = 25.0}, kInput);
constexpr auto kMpc = design::mpc<10, 3>(kPlant, kTs, kMpcCost, kTracked, kInput);

/// @p res on a law made at run time, in @p T.
template<typename T, typename R>
void check_mpc(const R& res, const Loop& loop) {
    REQUIRE(res.success);
    check<T>(MPC{damp::as<T>(res)}, loop);
}

} // namespace

TEST_SUITE("LQ laws and MPC refuse a tick that is not finite") {
    TEST_CASE("LQR") {
        SUBCASE("a regulator on a trajectory") { check_law<kRegulator, float>(kPlain); }
        SUBCASE("tracked outputs") { check_law<kLqr, float>(kPlain); }
        SUBCASE("a move limit") { check_law<kLqrRate, float>(kPlain); }
        SUBCASE("a measured disturbance") { check_law<kLqrPushed, float>(kLoaded); }
    }

    TEST_CASE("LQI") {
        SUBCASE("conditional integration") { check_stores<kLqi, float>(kLoaded); }
        SUBCASE("in double") { check_law<kLqi, double>(kLoaded); }
        SUBCASE("back-calculation and a handover") { check_law<kLqiTracking, float>(kLoaded); }
        SUBCASE("about a point") { check_law<kLqiFar, float>(kLoadedAtPoint); }
        SUBCASE("an input delay") { check_law<kLqiLate, float>(kDelayedLoaded); }
    }

    TEST_CASE("LQGI") {
        SUBCASE("conditional integration") { check_stores<kLqgi, float>(kLoaded); }
        SUBCASE("in double") { check_law<kLqgi, double>(kLoaded); }
        SUBCASE("back-calculation and a move limit") { check_law<kLqgiTracking, float>(kLoaded); }
        SUBCASE("about a point") { check_law<kLqgiFar, float>(kLoadedAtPoint); }
        SUBCASE("an input delay") { check_law<kLqgiLate, float>(kDelayedLoaded); }
    }

    TEST_CASE("LQG") {
        SUBCASE("no disturbance model") { check_law<kLqg, float>(kPlain); }
        SUBCASE("a disturbance model") { check_law<kLqgLoad, float>(kLoaded); }
        SUBCASE("in double") { check_law<kLqgLoad, double>(kLoaded); }
        SUBCASE("a disturbance model about a point") { check_law<kLqgLoadFar, float>(kLoadedAtPoint); }
        SUBCASE("a measured disturbance") { check_law<kLqgPushed, float>(kLoaded); }
        SUBCASE("a disturbance model and an input delay") { check_law<kLqgLate, float>(kDelayedLoaded); }
    }

    TEST_CASE("ADRC") {
        SUBCASE("in float") { check_law<kAdrc, float>(kLoaded); }
        SUBCASE("in double") { check_law<kAdrc, double>(kLoaded); }
    }

    TEST_CASE("MPC") {
        SUBCASE("on the state") { check_law<kMpc, float>(kPlain); }
        SUBCASE("a disturbance model") { check_mpc<float>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kLoad, kInput), kLoaded); }
        SUBCASE("in double") { check_mpc<double>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kLoad, kInput), kLoaded); }
        SUBCASE("a filter alone") { check_mpc<float>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kTracked, kInput), kPlain); }
        SUBCASE("a measured disturbance, on the state") { check_mpc<float>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kTracked, kPush, kInput), kLoaded); }
        SUBCASE("a measured disturbance, through a filter") { check_mpc<float>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kTracked, kPush, kInput), kLoaded); }
        SUBCASE("a disturbance model about a point, a measured one with it") { check_mpc<float>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kLoad, kPush, kInput, kFar), kLoadedAtPoint); }
        SUBCASE("on the state, about a point") { check_mpc<float>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kTracked, kInput, kFar), kAtPoint); }
        SUBCASE("on the state, an input delay and a move limit") { check_mpc<float>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kTracked, kInput, kRate, kLate), kDelayed); }
        SUBCASE("a disturbance model and an input delay") { check_mpc<float>(design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kLoad, kInput, kLate), kDelayedLoaded); }
    }

    TEST_CASE("an MPC refuses a Preview with one step that is not finite, and solves nothing") {
        const auto res = design::mpc<10, 3>(kPlant, kTs, kMpcCost, kNoise, kLoad, kInput);
        REQUIRE(res.success);
        MPC   law{res.as<float>()};
        float u = 0.0F;
        for (int k = 0; k < 20; ++k) {
            u = law.step(1.0F, 0.0F);
        }
        decltype(law)::Preview preview{};
        for (auto& at : preview) {
            at(0) = 1.0F;
        }
        preview[7](0) = runtime_nan<float>();
        CHECK(law.step(preview, 0.0F) == u);
        CHECK(law.last_status() == UpdateStatus::refused);
        CHECK(law.last_qp_status() == QPStatus::NonFinite);
        static_cast<void>(law.step(1.0F, 0.0F));
        CHECK(law.last_status() == UpdateStatus::ok);
        CHECK(law.last_qp_status() == QPStatus::Success);
    }

    //! The integrators hold on a refused tick: neither the bad error nor the last good one again.
    TEST_CASE_TEMPLATE("the integrators hold through a refused tick", T, float, double) {
        const auto hold = [](auto law, const Args<T>& good, Arg arg) {
            for (int k = 0; k < 5; ++k) {
                static_cast<void>(step(law, good));
            }
            law.predict(); // the last good error, taken
            const T xi = law.integral.xi(0);
            CHECK(damp::abs(xi) > T{0});
            const Args<T> bad = spoiled(good, arg, runtime_nan<T>());
            law.update(reading_of<decltype(law)>(bad));
            static_cast<void>(with_args(law, bad, [&](const auto&... v) { return law.control(v...); }));
            CHECK(law.last_status() == UpdateStatus::refused);
            law.predict();
            CHECK(law.integral.xi(0) == xi);
            for (int k = 0; k < 50; ++k) { // for as long as it lasts, and with a clamp after the law
                const T u = step(law, bad);
                if (arg == Arg::y_ref) {
                    law.back_calculate(u / 2);
                }
            }
            CHECK(law.integral.xi(0) == xi);
        };
        Args<T> good{};
        good.y_ref(0) = static_cast<T>(0.01); // off its limits
        for (const Arg arg : {Arg::reading, Arg::y_ref}) {
            CAPTURE(static_cast<int>(arg));
            hold(Law<kLqi, T>{}, good, arg);
            hold(typename Law<kLqi, T>::Dense{kLqi}, good, arg);
            hold(Law<kLqgi, T>{}, good, arg);
            hold(Law<kLqgiTracking, T>{}, good, arg);
            hold(typename Law<kLqiTracking, T>::Dense{kLqiTracking}, good, arg);
        }
    }

    //! Finite arguments whose sum overflows are refused too: the integrators hold no Inf.
    TEST_CASE("an overflow of finite arguments is refused") {
        Law<kLqi, float> law;
        const float      u = law.step(0.01F, {0.0F, 0.0F});
        volatile float   huge = 3e38F;
        CHECK(law.step(static_cast<float>(huge), {-static_cast<float>(huge), 0.0F}) == u);
        CHECK(law.last_status() == UpdateStatus::refused);
        law.predict();
        CHECK(damp::isfinite(law.integral.xi(0)));
        static_cast<void>(law.step(0.01F, {0.0F, 0.0F}));
        CHECK(law.last_status() == UpdateStatus::ok);
    }

    TEST_CASE("the command held is inside limits moved since, and a law with no design refuses") {
        typename Law<kLqgi, float>::Dense law{kLqgi};
        CHECK(law.step(1.0F, 0.0F) == 24.0F);
        auto lim = law.limits();
        lim.actuator.upper(0) = 5.0F;
        REQUIRE(law.set_limits(lim));
        CHECK(law.step(runtime_nan<float>(), 0.0F) == 5.0F);

        typename Law<kLqgi, float>::Dense none;
        CHECK(none.step(1.0F, 0.0F) == 0.0F);
        CHECK(none.last_status() == UpdateStatus::refused);
        typename Law<kLqr, float>::Dense lqr;
        CHECK(lqr.step(1.0F, {0.0F, 0.0F}) == 0.0F);
        CHECK(lqr.last_status() == UpdateStatus::refused);
        MPC<MpcShape{.nx = 2, .nu = 1, .ny = 1, .np = 10, .nc = 3}, float> mpc;
        CHECK(mpc.step({0.0F, 0.0F}) == 0.0F);
        CHECK(mpc.last_status() == UpdateStatus::refused);
    }

    //! About a point the first command of a law whose first tick is bad is the point's input.
    TEST_CASE("before any good tick the command held is the point's input") {
        Law<kLqiFar, float> law;
        CHECK(law.step(4097.0F, {runtime_nan<float>(), 0.0F}) == 3.0F);
        CHECK(law.last_status() == UpdateStatus::refused);
        Law<kLqi, float> plain;
        CHECK(plain.step(runtime_nan<float>(), {0.0F, 0.0F}) == 0.0F);
    }
}
