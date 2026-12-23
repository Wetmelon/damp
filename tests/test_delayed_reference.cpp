// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// A planned trajectory on the delayed model, delay states included, into an LQ law or an MPC (#235):
// what design::state_feedforward and design::output_inverse give with an InputDelay.

#include <cmath>
#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/model_inverse.hpp"
#include "damp/design/options.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

constexpr double kTs = 0.05;
constexpr size_t kTicks = 240;

/** Two lags in series, unity gain: the target at y_ref = r is x = [r, r], u = r, each delay state r. */
constexpr StateSpace          kLags{.A = Matrix{{-1.0, 1.0}, {0.0, -2.0}}, .B = Matrix{{0.0}, {2.0}}, .C = Matrix{{1.0, 0.0}}};
constexpr design::LQRCost     kCost{.Q = Matrix{{40.0, 0.0}, {0.0, 1.0}}, .R = 0.1};
constexpr design::KalmanNoise kNoise{.Q = Matrix{{1e-3, 0.0}, {0.0, 1e-2}}, .R = 1e-4};
constexpr design::MPCCost     kMpc{.Qy = 40.0, .Rdu = 0.01, .Ru = 0.1};

constexpr design::MeasuredDisturbance kPush{.Bd = Matrix{{0.0}, {1.0}}};
constexpr design::InputDisturbance    kLoad{.walk = 1e-2};
constexpr design::IntegralAction      kIntegral{.Q = 20.0};
constexpr design::SetpointWeights     kIntegralAlone{.b = 0.0}; // y_ref is the integrators' alone: x_ref and u_ref are the trajectory itself
constexpr design::InputDelay<2>       kFractional{1.5 * kTs};
constexpr design::InputDelay<2>       kWhole{2.0 * kTs};

/** x* of a trajectory of @p model from rest that never settles: a ramp and a sine on each input. */
template<size_t NX, size_t NU, size_t NY>
damp::array<ColVec<NX>, kTicks + 1> moving_reference(const StateSpace<NX, NU, NY>& model) {
    damp::array<ColVec<NX>, kTicks + 1> x{};
    for (size_t k = 0; k < kTicks; ++k) {
        ColVec<NU> u{};
        for (size_t j = 0; j < NU; ++j) {
            const double t = static_cast<double>(k);
            u(j) = (0.5 * std::sin((0.21 + (0.1 * static_cast<double>(j))) * t)) + (0.002 * t);
        }
        x[k + 1] = ColVec<NX>((model.A * x[k]) + (model.B * u));
    }
    return x;
}

/** The widest gaps |x − x*| on the plant's states, the law given the whole reference and its plant's states. */
struct Gaps {
    double whole{};
    double plant{};
};

/**
 * The plant whose input arrives late, in double, from rest under the law's command, the law given
 * the feedforward's x* and u*: tick(law, x_ref, u_ref, x, k).
 */
template<typename T, size_t NXP, typename Law, size_t NX, size_t NU, size_t NY, typename Feedforward, typename Tick>
Gaps follow(const Law& start, const StateSpace<NX, NU, NY>& model, const Feedforward& ff, const Tick& tick) {
    const auto plan = moving_reference(model);
    const auto run = [&](const auto& reference) {
        Law        law = start;
        ColVec<NX> x{};
        double     worst = 0.0;
        for (size_t k = 0; k < kTicks; ++k) {
            for (size_t i = 0; i < NXP; ++i) {
                worst = damp::max(worst, damp::abs(x(i) - plan[k](i)));
            }
            const ColVec<NX, T>  x_ref = damp::as<T>(plan[k]);
            const ColVec<NU, T>  u_ref{ff.control(x_ref, damp::as<T>(plan[k + 1]))};
            const ColVec<NXP, T> x_now = damp::as<T>(ColVec<NXP>(mat::head<NXP>(x)));
            const ColVec<NU, T>  u{tick(law, reference(x_ref), u_ref, x_now, k)};
            x = ColVec<NX>((model.A * x) + (model.B * damp::as<double>(u)));
        }
        return worst;
    };
    return {
        .whole = run([](const ColVec<NX, T>& x_ref) { return x_ref; }),
        .plant = run([](const ColVec<NX, T>& x_ref) { return ColVec<NXP, T>(mat::head<NXP>(x_ref)); }),
    };
}

/** The whole reference is followed at rounding, and the plant's states alone are not. */
template<typename T>
void check_follows(const Gaps& gap) {
    CAPTURE(gap.whole);
    CAPTURE(gap.plant);
    CHECK(gap.whole <= 32.0 * static_cast<double>(eps<T>()));
    CHECK(gap.plant > 1e-3);
}

/** check_follows on the Law, ::Tunable, and ::Dense of the design @p Res. */
template<const auto& Res, typename T, size_t NX, size_t NU, size_t NY, typename Feedforward, typename Tick>
void check_stores(const StateSpace<NX, NU, NY>& model, const Feedforward& ff, const Tick& tick) {
    check_follows<T>(follow<T, 2>(Law<Res, T>{}, model, ff, tick));
    check_follows<T>(follow<T, 2>(typename Law<Res, T>::Tunable{}, model, ff, tick));
    check_follows<T>(follow<T, 2>(typename Law<Res, T>::Dense{damp::as<T>(Res)}, model, ff, tick));
}

/** Every law of the two families on one delay, on each of its stores. */
template<const auto& Delay, typename T>
void check_laws() {
    static constexpr auto kModel = *discretize(kLags, kTs, Delay);
    static constexpr auto kFf = design::state_feedforward(kLags, kTs, Delay);
    const Law<kFf, T>     ff;
    const auto            y_of = [](const auto& x) { return ColVec<1, T>{x(0)}; };

    // the measured state
    static constexpr auto kLqr = design::state_feedback(kLags, kTs, kCost, Delay);
    static constexpr auto kLqi = design::state_feedback(kLags, kTs, kCost, kIntegral, kIntegralAlone, Delay);
    check_stores<kLqr, T>(kModel, ff, [](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t) { return law.step(x_ref, u_ref, x); });
    check_stores<kLqi, T>(kModel, ff, [&](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t) { return law.step(y_of(x_ref), x_ref, u_ref, x); });
    // through a filter
    static constexpr auto kLqg = design::state_feedback(kLags, kTs, kCost, kNoise, Delay);
    static constexpr auto kLqgi = design::state_feedback(kLags, kTs, kCost, kNoise, kIntegral, kIntegralAlone, Delay);
    check_stores<kLqg, T>(kModel, ff, [&](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t) { return law.step(x_ref, u_ref, y_of(x)); });
    check_stores<kLqgi, T>(kModel, ff, [&](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t) { return law.step(y_of(x_ref), x_ref, u_ref, y_of(x)); });
    // beside y_ref a difference from the target: each delay state's is r there, on a disturbance model's too
    static constexpr auto kTracked = design::state_feedback(kLags, kTs, kCost, design::TrackedOutputs{}, Delay);
    static constexpr auto kLoaded = design::state_feedback(kLags, kTs, kCost, kNoise, kLoad, Delay);
    const T               r = static_cast<T>(0.4);
    const auto            less = [&](auto v) {
        for (size_t i = 0; i < decltype(v)::rows(); ++i) {
            v(i) -= r;
        }
        return v;
    };
    check_stores<kTracked, T>(kModel, ff, [&](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t) { return law.step(r, less(x_ref), less(u_ref), x); });
    check_stores<kLoaded, T>(kModel, ff, [&](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t) { return law.step(r, less(x_ref), less(u_ref), y_of(x)); });
    // the MPC: on the state, through a filter, and with a disturbance model
    static constexpr auto kMpcState = design::mpc<10, 3>(kLags, kTs, kMpc, Delay);
    static constexpr auto kMpcFilter = design::mpc<10, 3>(kLags, kTs, kMpc, kNoise, Delay);
    static constexpr auto kMpcLoaded = design::mpc<10, 3>(kLags, kTs, kMpc, kNoise, kLoad, Delay);
    check_stores<kMpcState, T>(kModel, ff, [](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t) { return law.step(x_ref, u_ref, x); });
    check_stores<kMpcFilter, T>(kModel, ff, [&](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t) { return law.step(x_ref, u_ref, y_of(x)); });
    check_stores<kMpcLoaded, T>(kModel, ff, [&](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t) { return law.step(r, less(x_ref), less(u_ref), y_of(x)); });
}

/** Whether a law takes a planned state of @p N entries. */
template<typename Law, size_t N>
concept takes_reference = requires(Law law, ColVec<N> x_ref, ColVec<1> u_ref, ColVec<2> x) {
    law.control(x_ref, u_ref);
    law.step(x_ref, u_ref, x);
    law.track(u_ref, x_ref, u_ref, x);
};

/** The widest gap between a law given the plant's states and one given u_ref on each delay state too, over control, step, and track: the same reference. */
template<typename T, typename Law, typename Forms>
double forms_gap(const Law& start, const Forms& forms) {
    Law    a = start;
    Law    b = start;
    double worst = 0.0;
    for (int k = 0; k < 60; ++k) {
        const T            t = static_cast<T>(k);
        const ColVec<2, T> x{static_cast<T>(0.3) * damp::sin(static_cast<T>(0.1) * t), static_cast<T>(0.01) * t};
        const T            u_ref = static_cast<T>(0.2) * damp::cos(static_cast<T>(0.13) * t);
        const ColVec<2, T> x_ref{static_cast<T>(0.02) * t, static_cast<T>(0.1)};
        const ColVec<4, T> model_ref{x_ref(0), x_ref(1), u_ref, u_ref};
        worst = damp::max(worst, damp::abs(static_cast<double>(forms(a, x_ref, u_ref, x, k)) - static_cast<double>(forms(b, model_ref, u_ref, x, k))));
    }
    return worst;
}

/** forms_gap at rounding, on the Law and ::Dense of the design @p Res. */
template<const auto& Res, typename T, typename Forms>
void check_forms(const Forms& forms) {
    const double tol = 512.0 * static_cast<double>(eps<T>());
    CHECK(forms_gap<T>(Law<Res, T>{}, forms) <= tol);
    CHECK(forms_gap<T>(typename Law<Res, T>::Dense{damp::as<T>(Res)}, forms) <= tol);
}

} // namespace

TEST_SUITE("Delayed reference") {
    TEST_CASE_TEMPLATE("a delayed feedforward's whole x* is followed at rounding, its plant's states alone are not: a fractional delay (#235)", T, float, double) { check_laws<kFractional, T>(); }

    TEST_CASE_TEMPLATE("a delayed feedforward's whole x* is followed at rounding, its plant's states alone are not: whole periods (#235)", T, float, double) { check_laws<kWhole, T>(); }

    TEST_CASE_TEMPLATE("output_inverse's x* and u* go to a regulator as they are", T, float, double) {
        static constexpr auto kModel = *discretize(kLags, kTs, kFractional);
        static constexpr auto kInverse = design::output_inverse<30>(kLags, kTs, kFractional);
        static constexpr auto kLqr = design::state_feedback(kLags, kTs, kCost, kFractional);
        const auto            y_ref = [](size_t k) { return (k < 30) ? 0.0 : 1.0 - std::cos(0.05 * static_cast<double>(k - 30)); };
        const auto            worst = [&](const auto& reference) {
            Law<kInverse, T> inverse;
            Law<kLqr, T>     law;
            ColVec<4>        x{};
            double           out = 0.0;
            for (size_t k = 0; k < kTicks; ++k) {
                out = damp::max(out, damp::abs(x(0) - y_ref(k)));
                damp::array<ColVec<1, T>, 30> preview{};
                for (size_t j = 0; j < 30; ++j) {
                    preview[j] = ColVec<1, T>{static_cast<T>(y_ref(k + j))};
                }
                const auto p = inverse.step(preview);
                x = ColVec<4>((kModel.A * x) + (kModel.B * ColVec{static_cast<double>(law.step(reference(p.x), p.u, ColVec<2, T>{static_cast<T>(x(0)), static_cast<T>(x(1))}))}));
            }
            return out;
        };
        const double whole = worst([](const auto& x) { return x; });
        const double plant = worst([](const auto& x) { return ColVec<2, T>(mat::head<2>(x)); });
        CAPTURE(whole);
        CAPTURE(plant);
        CHECK(whole <= (512.0 * static_cast<double>(eps<T>())) + (8.0 * kInverse.output_miss));
        CHECK(plant > 1e-3);
    }

    TEST_CASE_TEMPLATE("two inputs, each with its own delay: the delay states in the model's order", T, float, double) {
        static constexpr StateSpace                       kPair{.A = Matrix{{-1.0, 0.5}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.3, 2.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
        static constexpr design::InputDelay<2, ColVec<2>> kEach{{0.7 * kTs, 1.6 * kTs}};
        static constexpr auto                             kModel = *discretize(kPair, kTs, kEach);
        static constexpr auto                             kFf = design::state_feedforward(kPair, kTs, kEach);
        static constexpr auto                             kLqr = design::state_feedback(kPair, kTs, design::LQRCost{.Q = Matrix{{20.0, 0.0}, {0.0, 20.0}}, .R = Matrix{{0.1, 0.0}, {0.0, 0.1}}}, kEach);
        static constexpr auto                             kPairMpc = design::mpc<10, 3>(kPair, kTs, design::MPCCost{.Qy = {}, .Rdu = Matrix{{0.01, 0.0}, {0.0, 0.01}}}, kEach);
        const auto                                        tick = [](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t) { return law.step(x_ref, u_ref, x); };
        check_follows<T>(follow<T, 2>(Law<kLqr, T>{}, kModel, Law<kFf, T>{}, tick));
        check_follows<T>(follow<T, 2>(MPC{damp::as<T>(kPairMpc)}, kModel, Law<kFf, T>{}, tick));
    }

    TEST_CASE_TEMPLATE("a law follows on after a track along the trajectory: an LQI, an LQG with a disturbance model, and an MPC", T, float, double) {
        static constexpr auto kModel = *discretize(kLags, kTs, kFractional);
        static constexpr auto kFf = design::state_feedforward(kLags, kTs, kFractional);
        static constexpr auto kLqi = design::state_feedback(kLags, kTs, kCost, kIntegral, kIntegralAlone, kFractional);
        static constexpr auto kLoaded = design::state_feedback(kLags, kTs, kCost, kNoise, kLoad, kFractional);
        static constexpr auto kMpcLoaded = design::mpc<10, 3>(kLags, kTs, kMpc, kNoise, kLoad, kFractional);
        // An operator sends u* for the first 100 ticks.
        const auto after = [](auto& law, const auto& r, const auto& x_ref, const auto& u_ref, const auto& m, size_t k) -> ColVec<1, T> {
            if (k < 100) {
                law.track(u_ref, r, x_ref, u_ref, m);
                return u_ref;
            }
            return ColVec<1, T>{law.step(r, x_ref, u_ref, m)};
        };
        const auto        on_state = [&](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t k) { return after(law, x_ref(0), x_ref, u_ref, x, k); };
        const auto        on_reading = [&](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t k) { return after(law, T{0}, x_ref, u_ref, ColVec<1, T>{x(0)}, k); };
        const Law<kFf, T> ff;
        check_follows<T>(follow<T, 2>(Law<kLqi, T>{}, kModel, ff, on_state));
        check_follows<T>(follow<T, 2>(typename Law<kLoaded, T>::Dense{damp::as<T>(kLoaded)}, kModel, ff, on_reading));
        check_follows<T>(follow<T, 2>(MPC{damp::as<T>(kMpcLoaded)}, kModel, ff, on_reading));
    }

    TEST_CASE_TEMPLATE("an MPC's limits hold the whole command's move, the planned one in it", T, float, double) {
        // Wide limits, whose rows the QP has, leave the trajectory exact.
        static constexpr auto kModel = *discretize(kLags, kTs, kFractional);
        static constexpr auto kFf = design::state_feedforward(kLags, kTs, kFractional);
        static constexpr auto kWide = design::mpc<10, 3>(kLags, kTs, kMpc, kFractional, design::ActuatorLimits{.lower = {-5.0}, .upper = {5.0}}, design::ActuatorRateLimits{.lower = {-100.0}, .upper = {100.0}});
        check_follows<T>(follow<T, 2>(Law<kWide, T>{}, kModel, Law<kFf, T>{}, [](auto& law, const auto& x_ref, const auto& u_ref, const auto& x, size_t) { return law.step(x_ref, u_ref, x); }));

        // One move and one input: the limited QP's command is the free one's, clamped. The planned move is
        // wide of the limit and the law's own part pulls back, or the other way about.
        static constexpr auto kFree = design::mpc<10, 1>(kLags, kTs, kMpc, kFractional);
        static constexpr auto kTight = design::mpc<10, 1>(kLags, kTs, kMpc, kFractional, design::ActuatorRateLimits{.lower = {-2.0}, .upper = {2.0}}); // 0.1 a tick
        Law<kFree, T>         free;
        Law<kTight, T>        tight;
        bool                  held = false;
        bool                  inside = false;
        for (int k = 0; k < 200; ++k) {
            const T            t = static_cast<T>(k);
            const T            u_ref = static_cast<T>(0.4) * damp::sin(static_cast<T>(1.3) * t);
            const ColVec<4, T> x_ref{T{0}, T{0}, static_cast<T>(0.4) * damp::cos(static_cast<T>(0.7) * t), T{0}};
            const ColVec<2, T> x{static_cast<T>(0.3) * damp::sin(static_cast<T>(0.9) * t), static_cast<T>(0.2) * damp::cos(static_cast<T>(2.1) * t)};
            const T            u_prev = tight.last_command();
            const T            u_free = free.step(x_ref, u_ref, x);
            const T            u = tight.step(x_ref, u_ref, x);
            const T            clamped = damp::max(u_prev - static_cast<T>(0.1), damp::min(u_prev + static_cast<T>(0.1), u_free));
            CHECK(tight.last_qp_status() == QPStatus::Success);
            CHECK(damp::abs(u - clamped) <= T{256} * eps<T>());
            held = held || damp::abs(u_free - u_prev) > static_cast<T>(0.11);
            inside = inside || damp::abs(u_free - u_prev) < static_cast<T>(0.09);
            free.back_calculate(ColVec<1, T>{u}); // the two laws from the same input held
        }
        CHECK(held);
        CHECK(inside);

        // A trajectory that is not finite moves nothing.
        const T bad = damp::test::runtime_nan<T>();
        CHECK(free.step(ColVec<4, T>{T{0}, T{0}, bad, T{0}}, T{0}, ColVec<2, T>{}) == tight.last_command());
        CHECK(free.last_qp_status() == QPStatus::NonFinite);
        CHECK(damp::isfinite(tight.step(ColVec<4, T>{T{0}, T{0}, bad, T{0}}, T{0}, ColVec<2, T>{})));
    }

    TEST_CASE_TEMPLATE("u_ref on each delay state is the plant's form, in every form of every law", T, float, double) {
        // Track, which returns 0, takes every tenth tick, and control every third of the others.
        const auto forms = [](const auto& read, const auto&... before) {
            return [=](auto& law, const auto& x_ref, T u_ref, const ColVec<2, T>& x, int k) -> T {
                const auto m = read(x);
                if (k % 10 == 5) {
                    law.track(static_cast<T>(0.1), before..., x_ref, u_ref, m);
                    return T{0};
                }
                return (k % 3 == 0) ? law.control(before..., x_ref, u_ref) : law.step(before..., x_ref, u_ref, m);
            };
        };
        const auto pushed = [](const auto& read, const auto&... before) {
            return [=](auto& law, const auto& x_ref, T u_ref, const ColVec<2, T>& x, int k) -> T {
                const auto m = read(x);
                const T    d = static_cast<T>(0.3);
                if (k % 10 == 5) {
                    law.track(static_cast<T>(0.1), before..., x_ref, u_ref, d, m);
                    return T{0};
                }
                return (k % 3 == 0) ? law.control(before..., x_ref, u_ref, d) : law.step(before..., x_ref, u_ref, d, m);
            };
        };
        const auto            state = [](const ColVec<2, T>& x) { return x; };
        const auto            reading = [](const ColVec<2, T>& x) { return ColVec<1, T>{x(0)}; };
        const T               r = static_cast<T>(0.4);
        static constexpr auto kLqr = design::state_feedback(kLags, kTs, kCost, kFractional);
        static constexpr auto kLqrR = design::state_feedback(kLags, kTs, kCost, design::TrackedOutputs{}, kFractional);
        static constexpr auto kLqrD = design::state_feedback(kLags, kTs, kCost, kPush, kFractional);
        static constexpr auto kLqgRD = design::state_feedback(kLags, kTs, kCost, kNoise, kLoad, kPush, kFractional);
        static constexpr auto kLqgBoth = design::state_feedback(kLags, kTs, kCost, kNoise, design::TrackedOutputs{}, kFractional, design::OutputDelay{0.4 * kTs});
        check_forms<kLqr, T>(forms(state));
        check_forms<kLqrR, T>(forms(state, r));
        check_forms<kLqrD, T>(pushed(state));
        check_forms<kLqgRD, T>(pushed(reading, r));
        check_forms<kLqgBoth, T>(forms(reading, r)); // the late readings' delay states are the filter's: x_ref has none
        static constexpr auto kMpcR = design::mpc<10, 3>(kLags, kTs, kMpc, design::TrackedOutputs{}, kFractional);
        static constexpr auto kMpcD = design::mpc<10, 3>(kLags, kTs, kMpc, kPush, kFractional);
        static constexpr auto kMpcRD = design::mpc<10, 3>(kLags, kTs, kMpc, kNoise, kLoad, kPush, kFractional);
        check_forms<kMpcR, T>(forms(state, r));
        check_forms<kMpcD, T>(pushed(state));
        check_forms<kMpcRD, T>(pushed(reading, r));
        typename Law<kMpcR, T>::Preview preview{};
        for (size_t j = 0; j < 10; ++j) {
            preview[j] = ColVec<1, T>{static_cast<T>(0.05) * static_cast<T>(j)};
        }
        check_forms<kMpcR, T>(forms(state, preview));
    }

    TEST_CASE("a law takes the plant's states or its whole model's, nothing else, and a braced x_ref is the plant's") {
        static constexpr auto kLate = design::state_feedback(kLags, kTs, kCost, kFractional);
        static constexpr auto kPlain = design::state_feedback(kLags, kTs, kCost);
        static constexpr auto kMpcLate = design::mpc<10, 3>(kLags, kTs, kMpc, kFractional);
        static constexpr auto kMpcPlain = design::mpc<10, 3>(kLags, kTs, kMpc);
        static_assert(takes_reference<Law<kLate, double>, 2> && takes_reference<Law<kLate, double>, 4>);
        static_assert(!takes_reference<Law<kLate, double>, 1> && !takes_reference<Law<kLate, double>, 3> && !takes_reference<Law<kLate, double>, 5>);
        static_assert(takes_reference<Law<kPlain, double>, 2> && !takes_reference<Law<kPlain, double>, 3> && !takes_reference<Law<kPlain, double>, 4>);
        static_assert(takes_reference<Law<kMpcLate, double>, 2> && takes_reference<Law<kMpcLate, double>, 4> && !takes_reference<Law<kMpcLate, double>, 3>);
        static_assert(takes_reference<Law<kMpcPlain, double>, 2> && !takes_reference<Law<kMpcPlain, double>, 4>);
        static_assert(damp::is_same_v<Law<kLate, double>::ModelState, ColVec<4>> && damp::is_same_v<Law<kPlain, double>::ModelState, ColVec<2>>);
        Law<kLate, double> law;
        CHECK(law.control({0.2, 0.1}, 0.3) == law.control(ColVec{0.2, 0.1}, 0.3));
        CHECK(law.control({}, 0.3) == law.control(ColVec<2>{}, 0.3));
    }
}
