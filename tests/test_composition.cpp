// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include "damp/backend.hpp"
#include "damp/controllers/actuator_map.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/composition.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/prefilter.hpp"
#include "damp/controllers/scheduled.hpp"
#include "damp/controllers/series.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/controllers/sum.hpp"
#include "damp/design/detail/limit_options.hpp"
#include "damp/design/margins.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/estimation/dob.hpp"
#include "damp/filters/differentiator.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/filters/pll.hpp"
#include "damp/filters/sogi.hpp"
#include "damp/identification/rls.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "chain_law.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;

namespace {

// Minimal SisoController for switch tests.
template<typename T>
struct GainController {
    T                         k{T{1}};
    T                         last_r{T{0}};
    T                         last_y{T{0}};
    int                       resets{0};
    int                       reports{0};
    [[nodiscard]] constexpr T step(T r, T y) {
        last_r = r;
        last_y = y;
        return k * (r - y);
    }
    constexpr void back_calculate(T /*u_sat*/, T /*u_ff*/ = T{0}) { ++reports; }
    constexpr void reset() {
        last_r = T{0};
        last_y = T{0};
        ++resets;
    }
};

} // namespace

TEST_SUITE("SwitchedController") {
    TEST_CASE("SwitchedController ticks under constant evaluation") {
        static_assert([] {
            using PI = PIController<double>;
            const PI                               pi{design::pid(design::Parallel{.Kp = 1.0, .Ki = 0.5}, 0.01)};
            SwitchedController<PI, PI, PI, double> sw{pi, pi, pi};
            static_cast<void>(sw.step(1.0, 0.0));
            sw.back_calculate(0.5);
            sw.track(0.75, 0.5, 0.25);
            sw.set_mode(SwitchMode::Backup);
            return damp::abs(sw.step(0.5, 0.25) - 0.75) < 0.01; // the law switched in starts from the input tracked
        }());
    }

    TEST_CASE_TEMPLATE("SwitchedController runs in the scalar of its laws, deduced or named", T, float, double) {
        using PI = PIController<T>;
        constexpr auto     res = design::pid(design::Parallel{.Kp = 2.0, .Ki = 0.5}, 0.01).as<T>();
        const T            third = T{1} / T{3}; // rounds, and not alike in the two scalars
        SwitchedController sw{PI{res}, PI{res}, PI{res}};
        static_assert(damp::is_same_v<decltype(sw), SwitchedController<PI, PI, PI, T>> && damp::is_same_v<SwitchedController<PI, PI, PI>, SwitchedController<PI, PI, PI, T>>);
        PI alone{res};
        CHECK(damp::test::within_ulps(sw.step(T{1}, third), alone.step(T{1}, third)));

        // a switch nests in another, and a controller of the user's own gives its scalar too
        SwitchedController nested{sw, GainController<T>{}, PI{res}};
        static_assert(damp::is_same_v<decltype(nested.step(T{1}, T{0})), T>);
    }

    TEST_CASE("SwitchedController of laws about an operating point starts from its u") {
        constexpr double                 Ts = 1e-3;
        constexpr design::OperatingPoint op{.x = {20.0}, .u = {20.0}, .y = {20.0}};
        constexpr StateSpace             slow{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
        const auto                       outer = design::pid(slow, Ts, design::PolePlacement{.omega_n = 10.0}, op, design::AntiWindup{.tracking_time = 0.01});
        REQUIRE(outer.success);
        SwitchedController<PIDController<double, PIDMode::PID, void, Holds::point>, GainController<double>, PIDController<double, PIDMode::PID, void, Holds::point>, double> sw{outer, GainController<double>{}, outer};
        CHECK(sw.last_command() == 20.0);
        sw.set_mode(SwitchMode::Backup); // before the first tick
        CHECK(sw.step(20.0, 20.0) == doctest::Approx(20.0));
    }

    TEST_CASE("SwitchedController modes") {
        GainController<float>                                                                          n{1.0f};
        GainController<float>                                                                          e{5.0f};
        GainController<float>                                                                          b{0.1f};
        SwitchedController<GainController<float>, GainController<float>, GainController<float>, float> sw{
            n, e, b
        };
        CHECK(sw.step(1.0f, 0.0f) == doctest::Approx(1.0f));
        sw.set_mode(SwitchMode::Experiment);
        CHECK(sw.step(1.0f, 0.0f) == doctest::Approx(5.0f));
        sw.set_mode(SwitchMode::Backup);
        CHECK(sw.step(1.0f, 0.0f) == doctest::Approx(0.1f));
        sw.inject(99.0f); // ignored outside Experiment
        CHECK(sw.last_command() == doctest::Approx(0.1f));
        sw.set_mode(SwitchMode::Experiment);
        sw.inject(7.0f);
        CHECK(sw.last_command() == doctest::Approx(7.0f));
    }

    TEST_CASE("SwitchedController set_mode resets newly selected path") {
        GainController<double>                                                                             n{1.0};
        GainController<double>                                                                             e{2.0};
        GainController<double>                                                                             b{3.0};
        SwitchedController<GainController<double>, GainController<double>, GainController<double>, double> sw{
            n, e, b
        };
        (void)sw.step(1.0, 0.25); // warm normal (last_y = 0.25)
        CHECK(sw.normal().last_y == doctest::Approx(0.25));

        const int e_before = sw.experiment().resets;
        sw.set_mode(SwitchMode::Experiment);
        CHECK(sw.experiment().resets == e_before + 1);
        CHECK(sw.experiment().last_r == doctest::Approx(0.0));
        CHECK(sw.experiment().last_y == doctest::Approx(0.0));

        const int n_before = sw.normal().resets;
        sw.set_mode(SwitchMode::Normal);
        CHECK(sw.normal().resets == n_before + 1);
        CHECK(sw.normal().last_y == doctest::Approx(0.0));

        sw.back_calculate(0.5); // to the active law only
        CHECK(sw.normal().reports == 1);
        CHECK(sw.experiment().reports == 0);
    }

    TEST_CASE("SwitchedController starts a PID switched in from the command the plant last received") {
        const auto gains = design::pid(design::Parallel{.Kp = 1.0, .Ki = 10.0}, 0.01);
        using PI = PIController<double>;
        SwitchedController<PI, PI, PI, double> sw{PI{gains}, PI{gains}, PI{gains}};
        double                                 u = 0.0;
        for (int k = 0; k < 50; ++k) {
            u = sw.step(1.0, 0.0); // the integral builds: u = 1 + 0.1·50
        }
        CHECK(u == doctest::Approx(6.0));
        sw.set_mode(SwitchMode::Backup);
        CHECK(sw.step(0.5, 0.5) == doctest::Approx(u)); // at zero error: was 0, the backup's reset state

        sw.back_calculate(4.0); // the plant received 4
        sw.set_mode(SwitchMode::Normal);
        CHECK(sw.step(0.5, 0.5) == doctest::Approx(4.0));
    }

    TEST_CASE("SwitchedController hands over exactly at r ≠ y with a setpoint weight b ≠ 1 (#87)") {
        //! The old track(u, y) preloaded the integral as if r = y: the first command of a PID switched
        //! in was u + Kp·(b·r − y) − Kp·(b − 1)·y, 2.4 off here. track(u, r, y) preloads at this r.
        const auto gains = design::pid(design::Parallel{.Kp = 2.0, .Ki = 10.0, .Kd = 0.05}, 0.01, design::SetpointWeights{.b = 0.4, .c = 0.0}, design::DerivativeFilter{.Tf = 0.01}, design::ActuatorLimits{.lower = {-20.0}, .upper = {20.0}});
        using Law = PIDController<double>;
        SwitchedController<Law, Law, Law, double> sw{Law{gains}, Law{gains}, Law{gains}};
        double                                    u = 0.0;
        for (int k = 0; k < 50; ++k) {
            u = sw.step(3.0, 0.02 * static_cast<double>(k));
        }
        sw.set_mode(SwitchMode::Backup);
        CHECK(sw.step(2.5, 1.3) == doctest::Approx(u).epsilon(1e-12)); // r and y both moved at the switch
        CHECK(sw.backup().last_command() == doctest::Approx(u).epsilon(1e-12));
        const double next = sw.step(2.5, 1.3);
        CHECK(damp::abs(next - u) < 0.2); // then the law's own: one tick of the integral, no jump
    }

    TEST_CASE("SwitchedController hands a super-twisting law over too, now that it has track") {
        //! Only a PID had track(u, r, y): a super-twisting backup switched in started from v = 0.
        const auto pi_gains = design::pid(design::Parallel{.Kp = 1.0, .Ki = 10.0}, 1e-3);
        const auto st = design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, 1e-3);
        using PI = PIController<double>;
        using ST = STSMCController<double>;
        SwitchedController<PI, PI, ST, double> sw{PI{pi_gains}, PI{pi_gains}, ST{st}};
        double                                 u = 0.0;
        for (int k = 0; k < 50; ++k) {
            u = sw.step(1.0, 0.0);
        }
        sw.set_mode(SwitchMode::Backup);
        CHECK(sw.step(1.0, 0.2) == doctest::Approx(u).epsilon(1e-12));
    }

    TEST_CASE("SwitchedController track: the active law lands on u, and a law switched in next starts from it") {
        const auto gains = design::pid(design::Parallel{.Kp = 2.0, .Ki = 10.0}, 0.01);
        using PI = PIController<double>;
        SwitchedController<PI, PI, PI, double> sw{PI{gains}, PI{gains}, PI{gains}};
        for (int k = 0; k < 20; ++k) {
            sw.track(3.0, 1.0, 0.4); // an operator drives the plant
        }
        CHECK(sw.last_command() == 3.0);
        CHECK(sw.step(1.0, 0.4) == doctest::Approx(3.0).epsilon(1e-12));
        sw.track(-1.5, 1.0, 0.4);
        sw.set_mode(SwitchMode::Backup);
        CHECK(sw.step(0.2, 0.9) == doctest::Approx(-1.5).epsilon(1e-12));
    }

    /// A law of the user's own: a PI that refuses an upper limit below 2
    struct AtLeastTwo : PIController<double> {
        [[nodiscard]] constexpr bool set_limits(const design::ActuatorLimits<>& lim) { return lim.upper[0] >= 2.0 && PIController<double>::set_limits(lim); }
    };

    TEST_CASE("SwitchedController::set_limits refuses as a whole what one law refuses (#516)") {
        //! It returned true, and the experiment kept its unbounded upper limit.
        static constexpr auto kBoxed = design::pid(design::Parallel{.Kp = 1.0, .Ki = 0.5}, 0.01, design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}});
        static constexpr auto kFree = design::pid(design::Parallel{.Kp = 1.0, .Ki = 0.5}, 0.01);
        using Boxed = Law<kBoxed, double>::Tunable;
        using Free = Law<kFree, double>::Tunable; // no limit in the design, so no place for one
        const design::ActuatorLimits tighter{.lower = -1.0, .upper = 1.0};
        static_assert(!detail::limits_held<Free, design::ActuatorLimits<>> && detail::limits_held<Boxed, design::ActuatorLimits<>>); // refused at compile time
        static_assert(detail::limits_held<Law<kFree, double>::Dense, design::ActuatorLimits<>>);

        SwitchedController<Boxed, AtLeastTwo, Boxed, double> mixed{};
        CHECK_FALSE(mixed.set_limits(tighter));
        CHECK(mixed.normal().actuator_limits().upper[0] == 2.0); // nothing changed, on the laws that could take them too
        CHECK(mixed.backup().actuator_limits().upper[0] == 2.0);
        CHECK(mixed.set_limits(design::ActuatorLimits{.lower = -3.0, .upper = 3.0}));
        CHECK(mixed.backup().actuator_limits().upper[0] == 3.0);

        SwitchedController<Boxed, Boxed, Boxed, double> alike{};
        CHECK(alike.set_limits(tighter));
        CHECK(alike.normal().actuator_limits().upper[0] == 1.0);
        CHECK(alike.experiment().actuator_limits().upper[0] == 1.0);
        CHECK(alike.backup().actuator_limits().upper[0] == 1.0);
    }

    TEST_CASE("SwitchedController limits: the active law's command limits, set on every law; refused when not a box") {
        const auto gains = design::pid(design::Parallel{.Kp = 2.0, .Ki = 10.0}, 0.01, design::IntegralLimits{.lower = -5.0, .upper = 5.0});
        using PI = PIController<double>;
        SMCController<double>                                     smc{design::smc({.lambda = 10.0, .k = 50.0, .b0 = 1.0}, 0.01)};
        SwitchedController<PI, PI, SMCController<double>, double> sw{PI{gains}, PI{gains}, smc};
        CHECK(sw.valid());
        auto lim = sw.actuator_limits();
        lim = {.lower = -2.0, .upper = 2.0};
        REQUIRE(sw.set_limits(lim));
        CHECK(sw.normal().actuator_limits().upper[0] == 2.0);
        CHECK(sw.experiment().actuator_limits().lower[0] == -2.0);
        CHECK(sw.backup().actuator_limits().upper[0] == 2.0);
        CHECK(sw.normal().integral_limits().upper[0] == 5.0); // each law's other limits are its own
        CHECK(sw.step(10.0, 0.0) == 2.0);
        sw.set_mode(SwitchMode::Backup);
        CHECK(sw.step(10.0, 0.0) == 2.0); // the relay's 50, clamped
        CHECK(sw.actuator_limits().upper[0] == 2.0);
        for (const double bad : {runtime_nan(), 3.0}) {
            auto l = sw.actuator_limits();
            l.lower = bad; // NaN, or above the upper end
            CHECK_FALSE(sw.set_limits(l));
            CHECK(sw.normal().actuator_limits().lower[0] == -2.0);
            CHECK(sw.backup().actuator_limits().lower[0] == -2.0);
        }
        SwitchedController<PI, PI, PI, double> broken{PI{gains}, PI{design::PIDResult<double>{}}, PI{gains}};
        CHECK_FALSE(broken.valid()); // a law it refuses in any slot
    }
}

// =============================================================================================
// The machinery every composite law shares (#430, controllers/detail/composite.hpp), on the
// smallest composite (chain_law.hpp): u = inner(w·r + outer(r, y), y)
// =============================================================================================

namespace {

using damp::test::Chain;
using damp::test::chain;

constexpr double kTs = 0.01;

constexpr auto pi_at(double Kp, double Ki, double Ts = kTs) {
    return design::pid(design::Parallel{.Kp = Kp, .Ki = Ki}, Ts, design::ActuatorLimits{.lower = {-2.0}, .upper = {2.0}});
}
constexpr auto lqr_at(double R) {
    return design::state_feedback(StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}}, kTs, design::LQRCost{.Q = 1.0, .R = R});
}

constexpr auto kOuterPi = pi_at(1.0, 2.0);
constexpr auto kInnerPi = pi_at(3.0, 4.0);
constexpr auto kOuterLqr = lqr_at(1.0);
constexpr auto kPair = chain(kOuterPi, kInnerPi, 0.5);
constexpr auto kAlone = chain(detail::NoPart{}, kInnerPi, 0.5); // the outer part left out
constexpr auto kAloneTwice = chain(detail::NoPart{}, kAlone, 0.5);
constexpr auto kOnLqr = chain(kOuterLqr, kInnerPi, 0.5);
constexpr auto kOuterMpc = design::mpc<5, 2>(StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}}, kTs, design::MPCCost{});
constexpr auto kOnMpc = chain(kOuterMpc, kInnerPi, 0.5); // a part whose data stay members, and which bounds no input
constexpr auto kNested = chain(kOuterPi, kOnLqr, 0.25);  // a composite's part is a composite
constexpr auto kSmithed = chain(design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 2.0}, kTs, design::InputDelay<12>{0.1}), kInnerPi, 0.5);

constexpr auto kRetuned = chain(pi_at(0.5, 1.0), chain(lqr_at(4.0), pi_at(2.0, 8.0), 0.75), 1.5);

static_assert(kNested.success && kSmithed.success && kRetuned.success);

// Status: the first part's failure, whatever the operator's own check says, then that check's.
constexpr auto kNoTs = pi_at(1.0, 2.0, -1.0);
constexpr auto kNoR = lqr_at(-1.0);
static_assert(kNoTs.status == design::DesignStatus::invalid_sample_time && kNoR.status == design::DesignStatus::bad_weights);
static_assert(!chain(kNoTs, kNoR, 0.5).success && chain(kNoTs, kNoR, 0.5).status == design::DesignStatus::invalid_sample_time);
static_assert(chain(kNoR, kNoTs, -1.0).status == design::DesignStatus::bad_weights);
static_assert(chain(kOuterPi, kNoTs, 0.5).status == design::DesignStatus::invalid_sample_time);
static_assert(chain(kOuterPi, kInnerPi, -1.0).status == design::DesignStatus::invalid_parameter);
static_assert(chain(kOuterPi, chain(kOuterLqr, kNoTs, 0.5), 0.5).status == design::DesignStatus::invalid_sample_time); // from two levels down

// Each part is on the composite's spelling, the part's own runtime there.
template<typename L>
using outer_of = damp::remove_cvref_t<decltype(damp::declval<L&>().outer())>;
template<typename L>
using inner_of = damp::remove_cvref_t<decltype(damp::declval<L&>().inner())>;
static_assert(damp::is_same_v<inner_of<Law<kPair, float>::Dense>, Law<kInnerPi, float>::Dense>);
static_assert(damp::is_same_v<outer_of<inner_of<Law<kNested, float>::Dense>>, Law<kOuterLqr, float>::Dense>);
static_assert(damp::is_same_v<Law<kNested, float>::Dense, decltype(Chain{kNested.as<float>()})>); // what a result alone deduces
static_assert(damp::is_same_v<outer_of<Law<kOnMpc, float>::Dense>, Law<kOuterMpc, float>::Dense>);
static_assert(sizeof(outer_of<Law<kOnMpc, float>>) < sizeof(Law<kOuterMpc, float>::Dense)); // its QP in flash, and no rows for the limit it leaves out, inside a composite too

// An operator with a clamp of its own has no output part: it holds a limit unless it says otherwise,
// whatever its first part holds, so a cascade around it looks for saturation.
constexpr auto kUnlimitedFirst = chain(design::pid(design::Parallel{.Kp = 1.0, .Ki = 2.0}, kTs), design::pid(design::Parallel{.Kp = 1.0}, kTs), 0.5);
template<typename Runtime>
struct store_of;
template<typename T, typename Store>
struct store_of<Chain<T, Store>> {
    using type = Store;
};
using UnlimitedStore = store_of<detail::law_runtime<kUnlimitedFirst, double, detail::Storage::constants>::type>::type;
using OwnClamp = detail::CompositeCore<double, UnlimitedStore, 2, 2>;
static_assert(!detail::Access::holds_limit<detail::CompositeCore<double, UnlimitedStore, 2>, design::kind::ActuatorLimits> && !detail::Access::holds_limit<detail::CompositeCore<double, UnlimitedStore, 2>, design::kind::ActuatorRateLimits>);
static_assert(detail::Access::holds_limit<OwnClamp, design::kind::ActuatorLimits> && detail::Access::holds_limit<OwnClamp, design::kind::ActuatorRateLimits>);

// A part left out costs no RAM, and the others what they cost alone; the operator's datum is one scalar where it is a member.
template<const auto& Res>
constexpr size_t law_size = sizeof(Law<Res, float>);
template<const auto& Res>
constexpr size_t tunable_size = sizeof(typename Law<Res, float>::Tunable);
static_assert(law_size<kAlone> == law_size<kInnerPi>);
static_assert(tunable_size<kAlone> == tunable_size<kInnerPi> + sizeof(float));
static_assert(law_size<kAloneTwice> == law_size<kInnerPi>); // at two levels
static_assert(law_size<kPair> == law_size<kOuterPi> + law_size<kInnerPi>);
static_assert(law_size<kNested> == law_size<kOuterPi> + law_size<kOuterLqr> + law_size<kInnerPi>);

// What retunes: nothing on the Law, the whole on ::Tunable and ::Dense, and not where a part has no set_gains.
template<typename L, typename R>
concept TakesRedesign = requires(L& l, const R& r) { l.set_gains(r); };
template<typename L>
concept SetsLimits = requires(L& l) { l.set_limits(l.actuator_limits()); };
static_assert(!TakesRedesign<Law<kNested, float>, decltype(kNested)> && !SetsLimits<Law<kNested, float>>);
static_assert(TakesRedesign<Law<kNested, float>::Tunable, decltype(kNested)> && TakesRedesign<Law<kNested, float>::Dense, decltype(kNested)>);
static_assert(TakesRedesign<Law<kAlone, float>::Tunable, decltype(kAlone)>);
static_assert(!TakesRedesign<Law<kSmithed, float>::Tunable, decltype(kSmithed)>);

/** @brief The worst difference between two laws' commands over a run, over 1 + |u|. */
template<typename T, typename A, typename B>
double worst_apart(A& a, B& b, int n = 300) {
    double worst = 0.0;
    for (int k = 0; k < n; ++k) {
        const T      r = static_cast<T>(0.4 * damp::sin(0.05 * k));
        const T      y = static_cast<T>(0.2 * damp::sin(0.031 * k));
        const T      ua = a.step(r, y);
        const T      ub = b.step(r, y);
        const double ref = static_cast<double>(ub);
        worst = damp::max(worst, damp::abs(static_cast<double>(ua) - ref) / (1.0 + damp::abs(ref)));
    }
    return worst;
}

/** @brief The composite wired by hand from its parts' own laws, for comparison. */
template<typename T>
struct ByHand {
    typename Law<kOuterPi, T>::Dense  outer{kOuterPi};
    typename Law<kOuterLqr, T>::Dense middle{kOuterLqr.as<T>()};
    typename Law<kInnerPi, T>::Dense  inner{kInnerPi};

    T step(T r, T y) {
        const T r1 = (static_cast<T>(0.25) * r) + outer.step(r, y);
        const T r2 = (static_cast<T>(0.5) * r1) + middle.step(ColVec<1, T>{y});
        return inner.step(r2, y);
    }
};

// Estimators as parts, each beside a redesign: the outer part only has to be held and retuned here.
constexpr auto pll_at(double omega_n, double leak) {
    return design::pll({.frequency = 50.0, .omega_n = omega_n}, 1e-4, design::SinglePhase{.integrator_leak = leak});
}
constexpr auto kOnPll = chain(pll_at(100.0, 0.0), kInnerPi, 0.5);
constexpr auto kOnFll = chain(design::sogi_fll({.frequency = 50.0}, 1e-4), kInnerPi, 0.5);
constexpr auto kOnRls = chain(design::rls<2>({.memory = 1.0, .p0 = 100.0}, kTs), kInnerPi, 0.5);
constexpr auto kOnRate = chain(design::exact_differentiator({.second_derivative = 500.0}, 1e-3), kInnerPi, 0.5);

// Designed when the program starts: nothing of it is constexpr.
volatile double measured_gain = 3.0;
const auto      kStartUp = chain(pi_at(1.0, 2.0), chain(lqr_at(1.0), pi_at(measured_gain, 4.0), 0.5), 0.25);

} // namespace

TEST_SUITE("Composite laws") {
    TEST_CASE_TEMPLATE("a nested composite ticks as its parts wired by hand, on every spelling", T, float, double) {
        const double                      tol = 256.0 * static_cast<double>(eps<T>());
        Law<kNested, T>                   constant;
        typename Law<kNested, T>::Tunable tunable;
        typename Law<kNested, T>::Dense   dense{kNested.as<T>()};
        ByHand<T>                         h1;
        ByHand<T>                         h2;
        ByHand<T>                         h3;
        CHECK(worst_apart<T>(constant, h1) <= tol);
        CHECK(worst_apart<T>(tunable, h2) <= tol);
        CHECK(worst_apart<T>(dense, h3) <= tol);

        constant.reset(); // every part, two levels down
        Law<kNested, T> fresh;
        CHECK(worst_apart<T>(constant, fresh) == 0.0);
    }

    TEST_CASE("a part that is an MPC without an ActuatorLimits runs without its rows, and as it runs alone") {
        Law<kOnMpc, float>    law;
        Law<kOuterMpc, float> outer;
        Law<kInnerPi, float>  inner;
        REQUIRE(law.valid());
        CHECK(law.outer().valid());
        for (int k = 0; k < 20; ++k) {
            const float r = 0.4F * damp::sin(0.3F * static_cast<float>(k));
            const float y = 0.2F * damp::sin(0.2F * static_cast<float>(k));
            const float ref = (0.5F * r) + outer.step(ColVec{y});
            CHECK(law.step(r, y) == doctest::Approx(inner.step(ref, y)));
        }
    }

    TEST_CASE_TEMPLATE("a composite designed at start-up deploys as its ::Dense", T, float, double) {
        REQUIRE(kStartUp.success);
        typename Law<kStartUp, T>::Dense law{kStartUp.as<T>()};
        ByHand<T>                        hand;
        CHECK(law.valid());
        CHECK(worst_apart<T>(law, hand) <= 256.0 * static_cast<double>(eps<T>()));

        const auto refused = chain(pi_at(1.0, 2.0), pi_at(measured_gain, 4.0), -measured_gain); // its parts run; its own check fails
        Chain      idle{damp::as<T>(refused)};
        CHECK(idle.inner().valid());
        CHECK_FALSE(idle.valid());
        CHECK(idle.step(T{1}, T{0}) == T{0});
        const auto broken = chain(pi_at(1.0, 2.0), pi_at(-measured_gain, 4.0, -measured_gain), 0.5); // a part's
        CHECK(broken.status == design::DesignStatus::invalid_sample_time);
        CHECK_FALSE(Chain{damp::as<T>(broken)}.valid());
    }

    TEST_CASE_TEMPLATE("set_gains(res) installs every part and the operator's data, or nothing", T, float, double) {
        const auto check = [&](auto law) {
            const auto untouched = law;
            const auto unchanged = [&] {
                auto a = law;
                auto b = untouched;
                return worst_apart<T>(a, b) == 0.0 && law.weight() == untouched.weight() && law.outer().gains().Kp == untouched.outer().gains().Kp
                    && law.inner().weight() == untouched.inner().weight() && law.inner().inner().gains().Kp == untouched.inner().inner().gains().Kp;
            };
            const auto with_inner = [&](const auto& inner) { return chain(kRetuned.outer, chain(kRetuned.inner.outer, inner, 0.75), 1.5); };

            CHECK_FALSE(law.set_gains(chain(kRetuned.outer, kRetuned.inner, -1.0))); // the operator's check
            CHECK(unchanged());
            CHECK_FALSE(law.set_gains(with_inner(pi_at(2.0, 8.0, -1.0)))); // the last part's design failed
            CHECK(unchanged());
            CHECK_FALSE(law.set_gains(with_inner(pi_at(2.0, 8.0, 2.0 * kTs)))); // designed at another period than the part runs at
            CHECK(unchanged());
            auto poisoned = kRetuned; // a success whose last part, or whose data, the runtime refuses
            poisoned.inner.inner.gains.Kp = runtime_nan();
            CHECK_FALSE(law.set_gains(poisoned));
            CHECK(unchanged());
            poisoned = kRetuned;
            poisoned.weight = runtime_nan();
            CHECK_FALSE(law.set_gains(poisoned));
            CHECK(unchanged());

            REQUIRE(law.set_gains(kRetuned));
            Law<kRetuned, T> fresh;
            CHECK(worst_apart<T>(law, fresh) <= 256.0 * static_cast<double>(eps<T>()));
        };
        check(typename Law<kNested, T>::Tunable{});
        check(typename Law<kNested, T>::Dense{kNested.as<T>()});

        // A gain the design's structure has no term for: ::Tunable refuses the whole, ::Dense takes it.
        const auto                        pid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 8.0, .Kd = 0.1}, kTs);
        const auto                        wider = chain(kRetuned.outer, chain(kRetuned.inner.outer, pid, 0.75), 1.5);
        typename Law<kNested, T>::Tunable tunable;
        typename Law<kNested, T>::Dense   dense{kNested.as<T>()};
        CHECK_FALSE(tunable.set_gains(wider));
        CHECK(tunable.outer().gains().Kp == T{1});
        CHECK(dense.set_gains(wider));
        CHECK(dense.inner().inner().gains().Kd == static_cast<T>(0.1));
    }

    TEST_CASE_TEMPLATE("a part's accessor retunes that part alone, and the limits are the output part's", T, float, double) {
        typename Law<kNested, T>::Tunable law;
        auto                              g = law.inner().inner().gains();
        g.Kp = T{7};
        REQUIRE(law.inner().inner().set_gains(g));
        CHECK(law.inner().inner().gains().Kp == T{7});
        CHECK(law.outer().gains().Kp == T{1});
        CHECK(law.weight() == static_cast<T>(0.25));

        auto lim = law.actuator_limits();
        CHECK(lim.upper[0] == T{2});
        lim = {.lower = {T{-1}}, .upper = {T{1}}};
        REQUIRE(law.set_limits(lim));
        CHECK(law.inner().inner().actuator_limits().upper[0] == T{1});
        CHECK(law.outer().actuator_limits().upper[0] == T{2});
        CHECK(law.step(T{50}, T{0}) == T{1});
        CHECK(law.last_command() == T{1});
        lim.upper = static_cast<T>(runtime_nan());
        CHECK_FALSE(law.set_limits(lim));
        CHECK(law.actuator_limits().upper[0] == T{1});
    }

    TEST_CASE("a composite that holds an estimator takes a whole redesign, at the estimator's own period") {
        Law<kOnPll, float>::Tunable on_pll;
        CHECK(on_pll.set_gains(chain(pll_at(200.0, 3.0), kInnerPi, 0.75)));
        CHECK(on_pll.outer().gains().omega_n == 200.0f);
        CHECK(on_pll.outer().input().integrator_leak == 3.0f);
        CHECK(on_pll.weight() == 0.75f);

        Law<kOnFll, float>::Tunable on_fll;
        CHECK(on_fll.set_gains(chain(design::sogi_fll({.frequency = 60.0}, 1e-4), kInnerPi, 0.5)));
        CHECK_FALSE(on_fll.set_gains(chain(design::sogi_fll({.frequency = 55.0}, 2e-4), kInnerPi, 0.5)));
        CHECK(on_fll.outer().gains().frequency == 60.0f);

        Law<kOnRls, float>::Tunable on_rls;
        CHECK(on_rls.set_gains(chain(design::rls<2>({.memory = 2.0, .p0 = 100.0}, kTs), kInnerPi, 0.5)));
        CHECK_FALSE(on_rls.set_gains(chain(design::rls<2>({.memory = 3.0, .p0 = 100.0}, 2.0 * kTs), kInnerPi, 0.5)));
        CHECK(on_rls.outer().gains().memory == 2.0f);

        Law<kOnRate, float>::Tunable on_rate;
        CHECK(on_rate.set_gains(chain(design::exact_differentiator({.second_derivative = 100.0}, 1e-3), kInnerPi, 0.5)));
        CHECK_FALSE(on_rate.set_gains(chain(design::exact_differentiator({.second_derivative = 50.0}, 2e-3), kInnerPi, 0.5)));
        CHECK(on_rate.outer().gains().second_derivative == 100.0f);
    }

    TEST_CASE_TEMPLATE("a composite hands over through its parts", T, float, double) {
        typename Law<kNested, T>::Tunable law;
        const T                           r = static_cast<T>(0.3);
        const T                           y = static_cast<T>(0.1);
        law.track(static_cast<T>(0.6), r, y);
        CHECK(static_cast<double>(law.step(r, y)) == doctest::Approx(0.6).epsilon(1e-5));
    }
}

// A design with a Require holds the margins it met beside the law's design: an operator takes the design alone.
namespace {

constexpr double          kReqTs = 0.01;
constexpr StateSpace      kReqLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr design::Require kReq{.phase_margin = 1.0};
constexpr auto            kReqSmooth = design::lowpass_2nd({.cutoff = 10.0}, kReqTs);
constexpr auto            kReqDob = design::dob(kReqLag, kReqTs, design::DOBSpec{.bandwidth = 5.0});
constexpr auto            kReqIntegral = design::IntegralAction{.Q = 50.0}; // not in the lambda, where clang does not deduce it

// Each family that takes a Require, designed with the options given.
constexpr auto pi_of = [](const auto&... req) { return design::pid(kReqLag, kReqTs, design::LoopShape{.crossover = 3.0}, req...); };
constexpr auto lqg_of = [](const auto&... req) {
    return design::state_feedback(kReqLag, kReqTs, design::LQRCost{.Q = 20.0, .R = 0.1}, design::KalmanNoise{.Q = 1e-2, .R = 1e-4}, kReqIntegral, req...);
};
constexpr auto mpc_of = [](const auto&... req) {
    return design::mpc<10, 2>(kReqLag, kReqTs, design::MPCCost{.Qy = 1.0, .Rdu = 0.1}, design::KalmanNoise{.Q = 1e-2, .R = 1e-4}, design::InputDisturbance{.walk = 1.0}, req...);
};
constexpr auto adrc_of = [](const auto&... req) { return design::adrc(kReqLag, kReqTs, design::ADRCSpec{.bandwidth = 3.0, .observer_bandwidth = 15.0}, req...); };
constexpr auto lead_lag_of = [](const auto&... req) { return design::lead_lag(kReqLag, kReqTs, design::LeadLagSpec{.phase_boost = 45.0, .crossover = 1.0, .dc_gain_boost = 10.0}, req...); };
constexpr auto smith_of = [](const auto&... req) {
    return design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 1.0}, kReqTs, design::InputDelay<20>{0.1}, design::SIMC{.tau_c = 0.2}, req...);
};

constexpr auto prefiltered = [](const auto& law) { return design::prefilter(law, kReqSmooth); };
constexpr auto filtered = [](const auto& law) { return design::series(law, kReqSmooth); };
constexpr auto mapped = [](const auto& law) { return design::actuator_map(law, design::DeadZone{.lower = -0.1, .upper = 0.1}); };
constexpr auto observed = [](const auto& law) { return design::augment(law, kReqDob); };
constexpr auto fed = [](const auto& law) { return design::feedforward(law, 1.0); };
constexpr auto beside_a_pi = [](const auto& term) { return design::augment(pi_of(), term); };
constexpr auto tabled = [](const auto& law) { return design::schedule({0.0, 1.0}, [&](double) { return law; }); };

// Whether the operator gives one type for the family's design with a Require and without.
template<typename Op, typename Family>
consteval bool one_type(Op op, Family of) {
    return damp::is_same_v<decltype(op(of(kReq))), decltype(op(of()))>;
}

// Runs the operator on the design with a Require and on the one without: one type, and one command, tick by tick.
template<auto Op, auto Family>
void check_same_law() {
    static constexpr auto kWith = Op(Family(kReq));
    static constexpr auto kPlain = Op(Family());
    static_assert(damp::is_same_v<decltype(kWith), decltype(kPlain)>);
    static_assert(kWith.success && kPlain.success);
    Law<kWith, double>  with;
    Law<kPlain, double> plain;
    for (int k = 0; k < 40; ++k) {
        const double r = (k < 20) ? 1.0 : -0.5;
        const double y = 0.01 * k;
        const double u = with.step(r, y);
        CHECK(damp::abs(u) > 0.0);
        CHECK(damp::test::within_ulps(u, plain.step(r, y), 8.0, 10.0)); // of the terms, up to 10, which cancel in a sum
    }
}

} // namespace

TEST_SUITE("Composites of a design with a Require") {
    TEST_CASE("design::prefilter: every family's law, and its commands") {
        static_assert(one_type(prefiltered, lqg_of) && one_type(prefiltered, mpc_of) && one_type(prefiltered, adrc_of));
        static_assert(one_type(prefiltered, lead_lag_of) && one_type(prefiltered, smith_of));
        check_same_law<prefiltered, pi_of>();
    }

    TEST_CASE("design::series: every family's law, and its commands") {
        static_assert(one_type(filtered, lqg_of) && one_type(filtered, mpc_of) && one_type(filtered, adrc_of));
        static_assert(one_type(filtered, lead_lag_of) && one_type(filtered, smith_of));
        check_same_law<filtered, pi_of>();
    }

    TEST_CASE("design::actuator_map: every family's law, and its commands") {
        static_assert(one_type(mapped, lqg_of) && one_type(mapped, mpc_of) && one_type(mapped, adrc_of));
        static_assert(one_type(mapped, lead_lag_of) && one_type(mapped, smith_of));
        check_same_law<mapped, pi_of>();
    }

    TEST_CASE("design::augment: every family's law it takes, and a lead-lag as its term") {
        static_assert(one_type(observed, lqg_of) && one_type(observed, adrc_of) && one_type(observed, lead_lag_of) && one_type(observed, smith_of));
        check_same_law<observed, pi_of>();
        check_same_law<beside_a_pi, lead_lag_of>();
    }

    TEST_CASE("design::feedforward: every family's law it takes, and its commands") {
        static_assert(one_type(fed, lqg_of) && one_type(fed, adrc_of) && one_type(fed, lead_lag_of) && one_type(fed, smith_of));
        check_same_law<fed, pi_of>();
    }

    TEST_CASE("design::schedule: every family's table it takes, and its commands") {
        static_assert(one_type(tabled, lqg_of) && one_type(tabled, mpc_of) && one_type(tabled, adrc_of));
        check_same_law<tabled, pi_of>();
    }

    TEST_CASE("a Require the loop misses fails the composite with its status") {
        static constexpr auto kMissed = design::prefilter(pi_of(design::Require{.phase_margin = 170.0}), kReqSmooth);
        static_assert(!kMissed.success && kMissed.status == design::DesignStatus::margins_not_met);
        static constexpr auto kTable = tabled(pi_of(design::Require{.phase_margin = 170.0}));
        static_assert(!kTable.success && kTable.status == design::DesignStatus::margins_not_met);
    }
}
