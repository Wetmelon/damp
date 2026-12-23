// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Law<kRes, T> of a constexpr design, on the design's nonzeros as members, and its Law, on
// them as constants of the type. Both have to be the same law as ::Dense, the runtime on dense
// members, tick for tick, on every family, with no term for an exact zero.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/lqg.hpp"
#include "damp/controllers/lqgi.hpp"
#include "damp/controllers/lqi.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/margins.hpp"
#include "damp/design/model_inverse.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/detail/law.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/sensor_fusion.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/const_matrix.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;

namespace {

constexpr double kTs = 0.01;

constexpr StateSpace<2, 1, 1, double, 2, 1> mass_spring() {
    StateSpace<2, 1, 1, double, 2, 1> s{};
    s.A(0, 1) = 1.0;
    s.A(1, 0) = -4.0;
    s.A(1, 1) = -0.4;
    s.B(1, 0) = 1.0;
    s.C(0, 0) = 1.0;
    return s; // G = I, H = I by default
}

inline constexpr auto       kPlant = *discretize(mass_spring(), kTs);
inline constexpr StateSpace kLag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}};
inline constexpr auto       kDelayed = *discretize(mass_spring(), kTs, design::InputDelay{kTs}); // [x; u(k−1)]

inline constexpr Matrix kQ2{{1e3, 0.0}, {0.0, 1.0}};
inline constexpr Matrix kQ3{{1e3, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 0.0}};
inline constexpr Matrix kQn{{1e-4, 0.0}, {0.0, 1e-2}};

// A motor driving a load through a shaft: the current, the motor's speed, the shaft's torque and the load's
// speed, which r is. Its steady state moves every state and the voltage with r, and only the speeds by r itself.
inline constexpr StateSpace kServo{
    .A = Matrix{{-200.0, -20.0, 0.0, 0.0}, {100.0, -1.0, -500.0, 0.0}, {0.0, 40.0, 0.0, -40.0}, {0.0, 0.0, 100.0, -2.0}},
    .B = Matrix{{400.0}, {0.0}, {0.0}, {0.0}},
    .C = Matrix{{0.0, 0.0, 0.0, 1.0}},
};
inline constexpr design::LQRCost kServoCost{.Q = Matrix{{0.1, 0.0, 0.0, 0.0}, {0.0, 0.1, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 10.0}}, .R = 1.0};
constexpr double                 kServoTs = 0.001; // [s]
// The target folded into one gain (#391): r alone, with a measured load torque, with delay states, and beside an integrator whose demand limit asks of the current
inline constexpr design::MeasuredDisturbance kLoad{.Bd = Matrix{{0.0}, {0.0}, {0.0}, {-20.0}}};
inline constexpr auto                        kFoldLqr = design::state_feedback(kServo, kServoTs, kServoCost, design::TrackedOutputs{});
inline constexpr auto                        kFoldLoad = design::state_feedback(kServo, kServoTs, kServoCost, design::TrackedOutputs{}, kLoad, design::InputDelay<2>{0.0015});
inline constexpr auto                        kFoldLqi = design::state_feedback(
    kServo, kServoTs, kServoCost, design::IntegralAction{.Q = 50.0}, design::InputDelay<2>{0.0015}, design::StateLimits{.states = {0}, .outer = {2, 3, 4}, .lower = -0.5, .upper = 0.5}
);

// Every family, with and without the delay state.
inline constexpr auto kLqr = design::state_feedback(kPlant, design::LQRCost{.Q = kQ2, .R = 1e-2});
inline constexpr auto kLqrDelayed = design::state_feedback(kDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2});
inline constexpr auto kLqrTrack = design::state_feedback(kPlant, design::LQRCost{.Q = kQ2, .R = 1e-2}, design::TrackedOutputs{{0}});
inline constexpr auto kLqi = design::state_feedback(kPlant, design::LQRCost{.Q = kQ2, .R = 1e-2}, design::IntegralAction{.Q = 1e2});
inline constexpr auto kLqiDelayed = design::state_feedback(kDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2}, design::IntegralAction{.Q = 1e2});
inline constexpr auto kLqg = design::state_feedback(kPlant, design::LQRCost{.Q = kQ2, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4});
inline constexpr auto kLqgDelayed = design::state_feedback(kDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4});
inline constexpr auto kLqgTrack = design::state_feedback(kPlant, design::LQRCost{.Q = kQ2, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::TrackedOutputs{{0}});
inline constexpr auto kLqgi = design::state_feedback(kPlant, design::LQRCost{.Q = kQ2, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::IntegralAction{.Q = 1e2});
inline constexpr auto kLqgiDelayed = design::state_feedback(kDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::IntegralAction{.Q = 1e2});
inline constexpr auto kLqgDist = design::state_feedback(kPlant, design::LQRCost{.Q = kQ2, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::InputDisturbance{.walk = 1e-2});
inline constexpr auto kLqgDistDelayed = design::state_feedback(kDelayed, design::LQRCost{.Q = kQ3, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::InputDisturbance{.walk = 1e-2});

/// The same design on the runtime with dense members.
template<const auto& Res, typename T>
[[nodiscard]] auto held() {
    return typename Law<Res, T>::Dense{damp::as<T>(Res)};
}

/// A reading with some structure.
double reading(int k) {
    return (0.5 * std::sin(0.037 * k)) + (((k / 150) % 2 == 0) ? 0.3 : -0.2);
}

/// A second input: a reference, or a state to feed back.
double second(int k) {
    return (0.2 * std::cos(0.021 * k)) + (((k / 90) % 2 == 0) ? 0.1 : -0.1);
}

/// Close enough for the same arithmetic in another order: -ffast-math may associate either form.
template<typename T>
double tolerance() {
    return std::is_same_v<T, float> ? 1e-4 : 1e-11;
}

/// The whole-tick form, and the ISR's order with a clamp, on both runtimes: @p tick maps a law and k to its command.
template<typename T, typename Held, typename Fixed, typename Tick>
void check_same_commands(Held held, Fixed fixed, Tick tick) {
    double worst = 0.0;
    double scale = 0.0;
    for (int k = 0; k < 3000; ++k) {
        const double a = static_cast<double>(tick(held, k));
        const double b = static_cast<double>(tick(fixed, k));
        worst = std::max(worst, std::abs(a - b));
        scale = std::max(scale, std::abs(a));
    }
    CAPTURE(worst);
    CAPTURE(scale);
    CHECK(scale > 0.0);
    CHECK(worst <= tolerance<T>() * std::max(scale, 1.0));
}

/// ::Tunable and the Law, each against ::Dense: check_same_commands for both.
template<const auto& Res, typename T, typename Tick>
void check_three(Tick tick) {
    check_same_commands<T>(held<Res, T>(), typename Law<Res, T>::Tunable{}, tick);
    check_same_commands<T>(held<Res, T>(), Law<Res, T>{}, tick);
}

/// Update, control, clamp, back_calculate, predict, against the design's own runtime.
template<typename T, typename Law, typename Control>
[[nodiscard]] T isr_tick(Law& law, int k, const ColVec<Law::Core::NIn, T>& m, Control control) {
    law.update(m);
    const T requested = control(law);
    const T applied = std::clamp(requested, T{-5}, T{5});
    law.back_calculate(ColVec<1, T>{applied});
    law.predict();
    static_cast<void>(k);
    return applied;
}

} // namespace

TEST_SUITE("ConstMatrix") {
    static constexpr Matrix kSparse{{1.0, 0.0, 0.5, 0.0}, {0.0, 0.0, 0.0, 0.0}, {-1.0, 2.0, 0.0, 3.0}};
    static constexpr Matrix kDense{{1.0F, 2.0F}, {3.0F, 4.0F}};

    TEST_CASE("it takes no storage and has no term for an exact zero") {
        static_assert(std::is_empty_v<ConstMatrix<kSparse>>);
        static_assert(detail::nonzero_columns<kSparse, 0>.n == 2);
        static_assert(detail::nonzero_columns<kSparse, 0>.col[1] == 2);
        static_assert(detail::nonzero_columns<kSparse, 1>.n == 0);
        static_assert(detail::nonzero_columns<kSparse, 2>.n == 3);
        static_assert(detail::nonzero_columns<kDense, 1>.n == 2);
    }

    TEST_CASE("its product is the matrix's, an all-zero row included") {
        const ColVec    x{1.0, -2.0, 3.0, 0.5};
        const ColVec<3> y = ConstMatrix<kSparse>{} * x;
        const ColVec<3> dense = kSparse * x;
        CHECK((y - dense).norm() == 0.0);
        CHECK(y[1] == 0.0);
        constexpr ColVec<2, float> folded = ConstMatrix<kDense>{} * ColVec{1.0F, 1.0F}; // constant-evaluated too
        static_assert(folded[0] == 3.0F && folded[1] == 7.0F);
    }

    TEST_CASE("it reads as the matrix it is") {
        constexpr ConstMatrix<kSparse> m{};
        static_assert(decltype(m)::rows() == 3 && decltype(m)::cols() == 4);
        CHECK(m(2, 3) == 3.0);
        static_assert(m.dense() == kSparse);
    }

    TEST_CASE("it is the store a Law holds a design's matrix in: its ones need no multiply, and it multiplies a matrix") {
        static_assert(std::is_same_v<ConstMatrix<kSparse>, detail::OnDesign<detail::named<kSparse>(), detail::Storage::constants>>);
        static_assert(ConstMatrix<kSparse>::constant && ConstMatrix<kSparse>::NV == 4); // 0.5, −1, 2, and 3: the 1 is no value
        static_assert(ConstMatrix<kSparse>::pattern(0, 0) == PatternEntry::one);
        static constexpr Matrix<4, 2, double> kM{{1.0, 2.0}, {3.0, 4.0}, {5.0, 6.0}, {7.0, 8.0}};
        constexpr auto                        product = ConstMatrix<kSparse>{} * kM;
        static_assert(product == kSparse * kM);
        static constexpr Matrix kF{{1.0F, 0.1F}, {0.0F, 1.0F}};
        static constexpr Matrix kP{{2.0F, 0.5F}, {0.5F, 1.0F}};
        CHECK(test::within_ulps(quadratic_form(ConstMatrix<kF>{}, kP), quadratic_form(kF, kP), 4.0F)); // F P Fᵀ, as a filter takes it
    }
}

TEST_SUITE("A design's name in its Law") {
    // Two files' kRes must have two names (#774); checks/law_twins/ runs two such files.
    TEST_CASE("it holds the design's type and every number, and not the object's identity alone") {
        static constexpr auto kGain = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
        static constexpr auto kSame = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
        static constexpr auto kNext = design::pid(design::Parallel{.Kp = 2.0000000000000004, .Ki = 5.0}, kTs); // an ulp away
        static_assert(detail::constant_digest<kGain> == detail::constant_digest<kSame>);
        static_assert(detail::constant_digest<kGain> != detail::constant_digest<kNext>);
        static_assert(&detail::law_named<kGain, float>() != &kGain && detail::law_named<kGain, float>().gains.Kp == 2.0);
        // One set of numbers in two types: the attitude's filter and the angle's
        static constexpr auto kAttitude = design::complementary({.tau = 0.5});
        static constexpr auto kAngle = design::complementary({.tau = 0.5}, design::ScalarEstimate{});
        static_assert(detail::constant_digest<kAttitude> != detail::constant_digest<kAngle>);
        // The margins of a Require are not in the name: no Law reads them
        static constexpr auto kPlain = design::pid(kLag, kTs, design::LoopShape{.crossover = 2.0});
        static constexpr auto kChecked = design::pid(kLag, kTs, design::LoopShape{.crossover = 2.0}, design::Require{.phase_margin = 30.0});
        static_assert(std::is_same_v<decltype(detail::law_named<kChecked, float>()), decltype(detail::law_named<kPlain, float>())>);
    }

    TEST_CASE("a design made at start-up has no numbers to name it by, and names its ::Dense") {
        const volatile double kp = 2.0; // measured when the program starts
        static const auto     kStarted = design::pid(design::Parallel{.Kp = static_cast<double>(kp), .Ki = 5.0}, kTs);
        static_assert(&detail::law_named<kStarted, float>() == &kStarted);
        static_assert(std::is_same_v<Law<kStarted, float>::Dense, PIDController<float>>);
    }
}

TEST_SUITE("Constant indices past the unroll limit") {
    TEST_CASE("the matrix operators give the same answer folded (up to 64 entries) and looped") {
        const auto fill = []<size_t R, size_t C>(Matrix<R, C> m, double scale) {
            for (size_t i = 0; i < R; ++i) {
                for (size_t j = 0; j < C; ++j) {
                    m(i, j) = scale * (1.0 + static_cast<double>(i) + (0.1 * static_cast<double>(j)));
                }
            }
            return m;
        };
        const auto check = [&]<size_t R, size_t C>(Matrix<R, C> zero) {
            const Matrix<R, C> a = fill(zero, 1.0);
            const Matrix<R, C> b = fill(zero, 0.5);
            const Matrix<R, C> sum = a + b;
            const Matrix<R, C> diff = a - b;
            const Matrix<R, C> neg = -a;
            Matrix<R, C>       inc = a;
            inc += b;
            Matrix<R, C> dec = a;
            dec -= b;
            for (size_t i = 0; i < R; ++i) {
                for (size_t j = 0; j < C; ++j) {
                    CHECK(sum(i, j) == a(i, j) + b(i, j));
                    CHECK(diff(i, j) == a(i, j) - b(i, j));
                    CHECK(neg(i, j) == -a(i, j));
                    CHECK(inc(i, j) == sum(i, j));
                    CHECK(dec(i, j) == diff(i, j));
                }
            }
        };
        check(Matrix<18, 1>{}); // past 16 iterations, folded
        check(Matrix<1, 18>{});
        check(Matrix<8, 8>{}); // the largest folded
        check(Matrix<9, 8>{}); // the first looped
    }

    TEST_CASE("an aliased += reads before it writes, and constant evaluation still works") {
        Matrix a{{1.0, 2.0}, {3.0, 4.0}};
        a += a.transpose();
        CHECK(a(0, 1) == 5.0);
        CHECK(a(1, 0) == 5.0);
        static constexpr Matrix<2, 2> folded = Matrix{{1.0, 2.0}, {3.0, 4.0}} + Matrix{{1.0, 1.0}, {1.0, 1.0}};
        static_assert(folded(1, 1) == 5.0);
    }
}

/** @brief A law that takes a new gain on the 1 × 2 K of these tests. */
template<typename L>
concept SetsGains = requires(L& l, const Matrix<1, 2, float>& k) { l.set_gains(k); };

/** @brief A Law that still names the old ::Constant spelling. */
template<typename L>
concept NamesConstant = requires { typename L::Constant; };

/// A filter that reports its last innovation: every store of one (#295).
template<typename L>
concept ReadsInnovation = requires(const L& l) { l.innovation(); };

TEST_SUITE("Law of a constexpr design") {
    TEST_CASE("const by default: the Law holds its gains as constants, ::Tunable as members, and there is no ::Constant") {
        //! The Law has nothing to set, and its ::Tunable retunes within the design's structure. A design
        //! made at start-up has no constants to fold: its Law is refused where it is constructed, and it
        //! deploys as its runtime, ::Dense.
        static const auto kAtStart = design::state_feedback(kPlant, design::LQRCost{.Q = kQ2, .R = 1e-2});
        static_assert(!SetsGains<Law<kLqr, float>> && SetsGains<Law<kLqr, float>::Tunable>);
        static_assert(!NamesConstant<Law<kLqr, float>>);
        static_assert(std::is_base_of_v<detail::StartUpLaw<kAtStart, Law<kAtStart, float>::Dense>, Law<kAtStart, float>>);
        static_assert(!SetsGains<Law<kAtStart, float>> && SetsGains<Law<kAtStart, float>::Dense>);
        static_assert(sizeof(Law<kLqr, float>) < sizeof(Law<kLqr, float>::Tunable));
        // Law<kAtStart, float> refused; // ill-formed: kRes is initialized at start-up, deploy it as ::Dense (detail::StartUpLaw)
        Law<kAtStart, float>::Dense start_up{kAtStart.as<float>()};
        CHECK(start_up.set_gains(start_up.gains())); // members: a design made at start-up runs on the runtime
    }

    TEST_CASE("an LQ law's integrator step and tracking time are constants of its Law's type, members of its ::Tunable") {
        static constexpr auto kTracked = design::state_feedback(kPlant, design::LQRCost{.Q = kQ2, .R = 1e-2}, design::IntegralAction{.Q = 1e2}, design::AntiWindup{.tracking_time = 0.05}, design::ActuatorLimits{.lower = {-0.2}, .upper = {0.2}});
        static_assert(kTracked.success);
        //! The Law holds neither: its step is the design's Ts and its tracking time 0.05 s, both in the
        //! type; ::Tunable holds both, for set_gains(res) to replace, and the share min(Ts/T_t, 1) of
        //! the excess back-calculation takes, formed from them there and not on a tick.
        Law<kTracked, float>          law;
        Law<kTracked, float>::Tunable tunable;
        static_assert(sizeof(Law<kTracked, float>) + (3 * sizeof(float)) <= sizeof(Law<kTracked, float>::Tunable));
        CHECK(law.tracking_time() == 0.05f);
        CHECK(tunable.tracking_time() == 0.05f);
        for (int k = 0; k < 300; ++k) {
            const ColVec<2, float> x{-4.0f + (0.02f * static_cast<float>(k)), 0.0f}; // saturated at first: back-calculation runs
            const float            a = law.step(ColVec{1.0f}, x);
            const float            b = tunable.step(ColVec{1.0f}, x);
            CHECK(static_cast<double>(a) == doctest::Approx(static_cast<double>(b)).epsilon(1e-5)); // folded constants may round otherwise than members, and the integrator carries it
        }
    }

    TEST_CASE("Law's matrices take no room in the object, ::Tunable's only the nonzeros; the same laws run as the design's runtimes") {
        static_assert(sizeof(Law<kLqgDelayed, float>) < sizeof(Law<kLqgDelayed, float>::Dense) / 2);
        static_assert(sizeof(Law<kLqr, float>) < sizeof(Law<kLqr, float>::Dense));
        static_assert(sizeof(Law<kLqgDistDelayed, float>) < sizeof(Law<kLqgDistDelayed, float>::Dense) / 2);
        static_assert(std::is_empty_v<detail::ObserverStore<kLqg, float, detail::Storage::constants>::Model>);

        // ::Tunable holds the nonzeros: the delay state's zeros of A, B, C, M and K cost no room.
        static_assert(sizeof(Law<kLqgDelayed, float>) < sizeof(Law<kLqgDelayed, float>::Tunable));
        static_assert(sizeof(Law<kLqgDelayed, float>::Tunable) < sizeof(Law<kLqgDelayed, float>::Dense));
        static_assert(sizeof(Law<kLqgDistDelayed, float>::Tunable) < sizeof(Law<kLqgDistDelayed, float>::Dense));
        static_assert(sizeof(Law<kLqr, float>::Tunable) <= sizeof(Law<kLqr, float>::Dense));

        // The delay state's row of A, and of M, is no code at all.
        using Observer = detail::ObserverStore<kLqgDelayed, float, detail::Storage::constants>;
        static_assert(detail::nonzero_columns<Observer::kA, 2>.n == 0);
        static_assert(detail::nonzero_columns<Observer::kM, 2>.n == 0);
        static_assert(detail::nonzero_columns<Observer::kC, 0>.n == 1);
        static_assert(detail::nonzero_columns<Observer::kD, 0>.n == 0);
    }

    TEST_CASE("a constexpr design runs on constants; one initialized at start-up deploys as ::Dense, members that can be replaced") {
        static_assert(detail::constant_design<kLqg>);
        static const auto kAtInit = design::state_feedback(kPlant, design::LQRCost{.Q = kQ2, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4});
        static_assert(!detail::constant_design<kAtInit>);
        static_assert(std::is_same_v<Law<kLqg, float>::Dense, Law<kAtInit, float>::Dense>);
        static_assert(sizeof(Law<kLqg, float>) < sizeof(Law<kAtInit, float>::Dense) / 2);

        Law<kAtInit, float>::Dense law{kAtInit.as<float>()};
        CHECK(law.K(0, 0) == static_cast<float>(kAtInit.K(0, 0)));
        const float before = law.K(0, 0);
        law = LQG{design::state_feedback(kPlant, design::LQRCost{.Q = kQ2 * 10.0, .R = 1e-2}, design::KalmanNoise{.Q = kQn, .R = 1e-4}).as<float>()};
        CHECK(law.K(0, 0) > before);

        // The two forms are the same law.
        check_same_commands<double>(Law<kAtInit, double>::Dense{kAtInit}, Law<kLqg, double>::Tunable{}, [](auto& l, int k) { return l.step(ColVec<1, double>{reading(k)}); });

        static const auto                kKalmanAtInit = design::kalman(kPlant, design::KalmanNoise{.Q = kQn, .R = 1e-4});
        Law<kKalmanAtInit, float>::Dense observer{kKalmanAtInit.as<float>()};
        observer.update(ColVec{0.5F});
        CHECK(observer.valid());
    }

    TEST_CASE("constinit, and in float by default construction") {
        static constinit Law<kLqgDelayed, float>::Tunable     lqg;
        static constinit Law<kLqr, float>::Tunable            lqr;
        static constinit Law<kLqgDistDelayed, float>::Tunable lqg_dist;
        CHECK(damp::isfinite(lqg.step(ColVec{0.5F})));
        CHECK(damp::isfinite(lqr.step(ColVec{0.5F, 0.0F})));
        CHECK(damp::isfinite(lqg_dist.step(ColVec{0.5F}, ColVec{0.1F})));
    }

    TEST_CASE("what a law exposes reads the design's numbers") {
        Law<kLqgDelayed, double>::Tunable law;
        for (size_t j = 0; j < 3; ++j) {
            CHECK(law.K(0, j) == kLqgDelayed.K(0, j));
            CHECK(law.gains()(0, j) == kLqgDelayed.K(0, j));
            CHECK(law.estimator.gains()(j, 0) == kLqgDelayed.observer.M(j, 0));
        }
        CHECK(law.estimator.model().A(0, 1) == kLqgDelayed.observer.sys.A(0, 1));
        CHECK(law.estimator.valid());
    }

    TEST_CASE("LQR: the same commands") {
        const auto tick = [](auto& law, int k) { return law.step(ColVec<2, double>{reading(k), second(k)}); };
        check_three<kLqr, double>(tick);
        const auto delayed = [](auto& law, int k) { return law.step(ColVec<3, double>{reading(k), second(k), reading(k - 1)}); };
        check_three<kLqrDelayed, double>(delayed);
        const auto tracked = [](auto& law, int k) { return law.step(ColVec<1, double>{second(k)}, ColVec<2, double>{reading(k), 0.1}); };
        check_three<kLqrTrack, double>(tracked);
    }

    TEST_CASE_TEMPLATE("A target no filter reads is folded into one gain on r and d: the commands of ::Dense, which forms it, a demand limit's too (#391)", T, float, double) {
        const auto state = [](int k) { return ColVec<4, T>{T(0.3 * reading(k)), T(second(k)), T(0.05 * reading(k + 3)), T(reading(k))}; };
        const auto check = [](auto& law, auto& dense, const auto& tick) {
            for (int k = 0; k < 200; ++k) {
                const T u = tick(law, k);
                const T u_dense = tick(dense, k);
                CHECK(test::within_ulps(u, u_dense, T{16}, T{20})); // K's terms are up to 20 at these states
            }
        };
        const auto r = [](int k) { return T(1.5 * second(k + 1)); };
        {
            Law<kFoldLqr, T>                 law;
            typename Law<kFoldLqr, T>::Dense dense{damp::as<T>(kFoldLqr)};
            check(law, dense, [&](auto& l, int k) { return l.step(r(k), state(k)); });
        }
        {
            Law<kFoldLoad, T>                 law;
            typename Law<kFoldLoad, T>::Dense dense{damp::as<T>(kFoldLoad)};
            check(law, dense, [&](auto& l, int k) { return l.step(ColVec{r(k)}, ColVec{T(second(k + 5))}, state(k)); });
        }
        {
            Law<kFoldLqi, T>                 law;
            typename Law<kFoldLqi, T>::Dense dense{damp::as<T>(kFoldLqi)};
            int                              bound = 0;
            check(law, dense, [&](auto& l, int k) {
                const T u = l.step(r(k), state(k));
                bound += (l.integral.asked(0) != l.last_command()) ? 1 : 0; // no limit on u: the demand limit's move
                return u;
            });
            CHECK(bound > 50);
            CHECK(bound < 350);
        }
    }

    TEST_CASE("LQI: the same commands, the integrators held against a clamp") {
        const auto tick = [](auto& law, int k) {
            using L = std::remove_cvref_t<decltype(law)>;
            return isr_tick<double>(law, k, ColVec<2, double>{reading(k), second(k)}, [&](L& l) { return l.control(ColVec<1, double>{second(k)}); });
        };
        check_three<kLqi, double>(tick);
        const auto delayed = [](auto& law, int k) {
            using L = std::remove_cvref_t<decltype(law)>;
            return isr_tick<double>(law, k, ColVec<3, double>{reading(k), second(k), reading(k - 1)}, [&](L& l) { return l.control(ColVec<1, double>{second(k)}); });
        };
        check_three<kLqiDelayed, double>(delayed);
    }

    TEST_CASE("LQG: the same commands, the filter on the input applied") {
        const auto whole = [](auto& law, int k) { return law.step(ColVec<1, double>{reading(k)}); };
        check_three<kLqg, double>(whole);
        check_three<kLqgDelayed, double>(whole);
        const auto isr = [](auto& law, int k) {
            using L = std::remove_cvref_t<decltype(law)>;
            return isr_tick<double>(law, k, ColVec<1, double>{reading(k)}, [](L& l) { return l.control(); });
        };
        check_three<kLqgDelayed, double>(isr);
        const auto feedforward = [](auto& law, int k) { return law.step(ColVec<3, double>{second(k), 0.0, second(k - 1)}, ColVec{0.2}, ColVec<1, double>{reading(k)}); };
        check_three<kLqgDelayed, double>(feedforward);
        const auto tracked = [](auto& law, int k) { return law.step(ColVec<1, double>{second(k)}, ColVec<1, double>{reading(k)}); };
        check_three<kLqgTrack, double>(tracked);
    }

    TEST_CASE("LQGI: the same commands, the integrators held against a clamp") {
        const auto isr = [](auto& law, int k) {
            using L = std::remove_cvref_t<decltype(law)>;
            return isr_tick<double>(law, k, ColVec<1, double>{reading(k)}, [&](L& l) { return l.control(ColVec<1, double>{second(k)}); });
        };
        check_three<kLqgi, double>(isr);
        check_three<kLqgiDelayed, double>(isr);
    }

    TEST_CASE("LQG with a disturbance model: the same commands and disturbance estimate, the anchor moving and a reference point") {
        const auto isr = [](auto& law, int k) {
            using L = std::remove_cvref_t<decltype(law)>;
            return isr_tick<double>(law, k, ColVec<1, double>{reading(k)}, [&](L& l) { return l.control(ColVec<1, double>{second(k)}); });
        };
        check_three<kLqgDist, double>(isr);
        check_three<kLqgDistDelayed, double>(isr);
        const auto point = [](auto& law, int k) {
            return law.step(ColVec<1, double>{second(k)}, ColVec<3, double>{0.1 * second(k), 0.0, 0.05}, ColVec{0.05}, ColVec<1, double>{reading(k)});
        };
        check_three<kLqgDistDelayed, double>(point);

        auto                                  held = ::held<kLqgDistDelayed, double>();
        Law<kLqgDistDelayed, double>::Tunable fixed;
        for (int k = 0; k < 500; ++k) {
            static_cast<void>(held.step(ColVec{0.2}, ColVec<1, double>{reading(k)}));
            static_cast<void>(fixed.step(ColVec{0.2}, ColVec<1, double>{reading(k)}));
        }
        CHECK(std::abs(held.disturbance_estimate() - fixed.disturbance_estimate()) < 1e-10);
        CHECK(std::abs(held.state_estimate()[0] - fixed.state_estimate()[0]) < 1e-10);
    }

    TEST_CASE("an observer design: the same estimate as FixedGainObserver, a Kalman gain and a placed one") {
        static constexpr auto kKalman = design::kalman(kDelayed, design::KalmanNoise{.Q = kQn, .R = 1e-4});
        static constexpr auto kPlaced = design::observer(kPlant, design::ObserverPoles{0.9, 0.92});
        static constexpr auto kAnchored = design::kalman(kDelayed, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::InputDisturbance{.walk = 1e-2});
        static_assert(sizeof(Law<kKalman, float>) < sizeof(Law<kKalman, float>::Dense) / 2);
        static_assert(sizeof(Law<kKalman, float>::Tunable) < sizeof(Law<kKalman, float>::Dense));

        const auto run = [](auto held, auto fixed) {
            double worst = 0.0;
            for (int k = 0; k < 2000; ++k) {
                const ColVec<1> u{second(k)};
                const ColVec<1> y{reading(k)};
                held.predict(u);
                fixed.predict(u);
                held.update(y);
                fixed.update(y);
                worst = std::max(worst, (held.state() - fixed.state()).norm());
                worst = std::max(worst, (held.innovation() - fixed.innovation()).norm());
            }
            CHECK(worst < 1e-10);
        };
        run(FixedGainObserver{kKalman}, Law<kKalman, double>::Tunable{});
        run(FixedGainObserver{kKalman}, Law<kKalman, double>{});
        run(FixedGainObserver{kPlaced}, Law<kPlaced, double>::Tunable{});
        run(FixedGainObserver{kPlaced}, Law<kPlaced, double>{});

        // The anchor: the deviation shifts with it, the reference point's motion carried.
        FixedGainObserver               held{kAnchored};
        Law<kAnchored, double>::Tunable fixed;
        double                          worst = 0.0;
        for (int k = 0; k < 1000; ++k) {
            const ColVec<3> x_t{0.1 * second(k), 0.0, 0.2};
            const ColVec    u_t{0.2};
            const ColVec<3> x_ref{0.0, 0.05 * second(k), 0.0};
            const ColVec    u_ref{0.01};
            held.anchor(x_t, u_t, x_ref, u_ref);
            fixed.anchor(x_t, u_t, x_ref, u_ref);
            held.predict(ColVec<1>{second(k)});
            fixed.predict(ColVec<1>{second(k)});
            held.update(ColVec<1>{reading(k)});
            fixed.update(ColVec<1>{reading(k)});
            worst = std::max(worst, (held.state() - fixed.state()).norm());
            worst = std::max(worst, std::abs(held.disturbance_estimate() - fixed.disturbance_estimate()));
        }
        CHECK(worst < 1e-10);
        static constinit Law<kKalman, float>::Tunable deployed;
        deployed.predict(ColVec{0.1F});
        deployed.update(ColVec{0.5F});
        CHECK(deployed.valid());
        CHECK(deployed.model().A(0, 1) == static_cast<float>(kKalman.sys.A(0, 1)));
    }

    TEST_CASE("every filter keeps its last innovation: a `constexpr` design's Law, ::Tunable and ::Dense alike") {
        //! The update forms the innovation to correct x̂ and keeps it, NY scalars, on every store (#295).
        static constexpr auto kPlaced = design::observer(kPlant, design::ObserverPoles{0.9, 0.92});
        static_assert(ReadsInnovation<Law<kPlaced, float>> && ReadsInnovation<Law<kPlaced, float>::Tunable> && ReadsInnovation<Law<kPlaced, float>::Dense>);

        //! A law through a filter: an LQG's estimator and an MPC's.
        static constexpr auto kMpc = design::mpc<12, 3>(kDelayed, design::MPCCost{.Qy = {}, .Rdu = 1.0}, design::KalmanNoise{.Q = kQn, .R = 1e-4});
        static_assert(ReadsInnovation<decltype(Law<kLqg, float>::estimator)> && ReadsInnovation<decltype(Law<kLqg, float>::Tunable::estimator)>);
        static_assert(ReadsInnovation<decltype(Law<kLqg, float>::Dense::estimator)> && ReadsInnovation<decltype(Law<kMpc, float>::estimator)>);
        static_assert(ReadsInnovation<decltype(Law<kMpc, float>::Tunable::estimator)>);

        FixedGainObserver        held{kPlaced};
        Law<kPlaced, double>     fixed;
        Law<kLqg, double>        lqg;
        Law<kLqg, double>::Dense lqg_held{kLqg};
        double                   worst = 0.0;
        for (int k = 0; k < 500; ++k) {
            held.predict(ColVec<1>{second(k)});
            fixed.predict(ColVec<1>{second(k)});
            held.update(ColVec<1>{reading(k)});
            fixed.update(ColVec<1>{reading(k)});
            static_cast<void>(lqg.step(ColVec<1>{reading(k)}));
            static_cast<void>(lqg_held.step(ColVec<1>{reading(k)}));
            worst = std::max({worst, std::abs(held.innovation()[0] - fixed.innovation()[0]), std::abs(lqg.estimator.innovation()[0] - lqg_held.estimator.innovation()[0])});
        }
        CHECK(std::abs(held.innovation()[0]) > 0.0);
        CHECK(worst < 1e-10);

        //! A refused reading leaves it as it was; reset clears it.
        const double last = fixed.innovation()[0];
        fixed.update(ColVec<1>{damp::test::runtime_inf<double>()});
        CHECK(fixed.last_status() == UpdateStatus::refused);
        CHECK(fixed.innovation()[0] == last);
        CHECK(fixed.reset(ColVec<2>{}));
        CHECK(fixed.innovation()[0] == 0.0);
    }

    TEST_CASE("the innovation costs a filter NY scalars on every store, and ::Dense nothing more (#274, #295)") {
        //! One more output is one more innovation scalar: on a Law, whose model is the type's, and on
        //! the recursive filter on constants, nothing else grows. ::Tunable is the Law plus its gains
        //! and the whitener of its NIS, and ::Dense grows by its model's, gain's, and whitener's growth
        //! and the one scalar.
        static constexpr auto kTwoOutputs = [] {
            auto                              s = mass_spring();
            StateSpace<2, 1, 2, double, 2, 2> two{};
            two.A = s.A;
            two.B = s.B;
            two.C = Matrix{{1.0, 0.0}, {0.0, 1.0}};
            return *discretize(two, kTs);
        }();
        static constexpr auto kOne = design::kalman(kPlant, design::KalmanNoise{.Q = kQn, .R = 1e-4});
        static constexpr auto kTwo = design::kalman(kTwoOutputs, design::KalmanNoise{.Q = kQn, .R = Matrix{{1e-4, 0.0}, {0.0, 1e-4}}});
        static_assert(sizeof(Law<kTwo, float>) == sizeof(Law<kOne, float>) + sizeof(float));
        static_assert(sizeof(Law<kTwo, float>::Recursive) == sizeof(Law<kOne, float>::Recursive) + sizeof(float));
        using MaskedOne = detail::ObserverStore<kOne, float, detail::Storage::members>;
        using MaskedTwo = detail::ObserverStore<kTwo, float, detail::Storage::members>;
        static_assert(sizeof(Law<kOne, float>::Tunable) == sizeof(Law<kOne, float>) + sizeof(MaskedOne::Model) + sizeof(MaskedOne::Gain) + sizeof(MaskedOne::Whitener) + sizeof(ColVec<2, float>)); // and x̂₀, a member
        static_assert(sizeof(Law<kTwo, float>::Tunable) == sizeof(Law<kTwo, float>) + sizeof(MaskedTwo::Model) + sizeof(MaskedTwo::Gain) + sizeof(MaskedTwo::Whitener) + sizeof(ColVec<2, float>));
        using HeldOne = Law<kOne, float>::Dense::Store;
        using HeldTwo = Law<kTwo, float>::Dense::Store;
        static_assert(
            sizeof(Law<kTwo, float>::Dense)
            == sizeof(Law<kOne, float>::Dense) + (sizeof(HeldTwo::Model) - sizeof(HeldOne::Model)) + (sizeof(HeldTwo::Gain) - sizeof(HeldOne::Gain)) + (sizeof(HeldTwo::Whitener) - sizeof(HeldOne::Whitener)) + sizeof(float)
        );
        static_assert(ReadsInnovation<Law<kOne, float>::Recursive> && ReadsInnovation<Law<kTwo, float>::Recursive>);
    }

    TEST_CASE("Law<kRes, T>::Recursive: the recursive filter on constants, the same estimate and covariance as KalmanFilter") {
        static constexpr auto kNamed = design::kalman(kDelayed, design::KalmanNoise{.Q = kQn, .R = 1e-4});
        static_assert(std::is_same_v<Law<kNamed, double>::Recursive, Law<kNamed, double>::Recursive>); // no set_gains: constants on both
        //! Run both on the same readings: a slowly moving input and a deterministic wobble on y.
        const auto gap = [](const auto& a, const auto& b) {
            using A = std::remove_cvref_t<decltype(a)>;
            double g = 0.0;
            for (size_t r = 0; r < A::rows(); ++r) {
                for (size_t c = 0; c < A::cols(); ++c) {
                    g = std::max(g, std::abs(static_cast<double>(a(r, c)) - static_cast<double>(b(r, c))));
                }
            }
            return g;
        };
        const auto compare = [&gap](auto& on_constants, auto& held, double tol) {
            using Held = std::remove_cvref_t<decltype(held)>;
            constexpr size_t NX = std::remove_cvref_t<decltype(held.state())>::rows();
            CHECK(gap(on_constants.covariance(), held.covariance()) <= tol);
            ColVec<NX> truth{};
            const auto plant = held.model();
            for (int k = 0; k < 300; ++k) {
                const double u = std::sin(0.031 * k) + ((k / 70) % 2 == 0 ? 0.4 : -0.4);
                const auto   y = ColVec<1>(damp::as<double>(plant.C) * damp::as<double>(truth)) + ColVec<1>{1e-3 * std::sin(1.7 * k)};
                using S = std::remove_cvref_t<decltype(held.state())>::value_type;
                const ColVec<1, S> ys{static_cast<S>(y(0))};
                const ColVec<1, S> us{static_cast<S>(u)};
                on_constants.update(ys);
                held.update(ys);
                REQUIRE(on_constants.last_status() == held.last_status());
                on_constants.predict(us);
                held.predict(us);
                truth = ColVec<NX>(damp::as<double>(plant.A) * truth) + ColVec<NX>(damp::as<double>(plant.B) * ColVec<1>{u});
                CAPTURE(k);
                REQUIRE(gap(on_constants.state(), held.state()) <= tol * (1.0 + static_cast<double>(held.state().norm())));
                REQUIRE(gap(on_constants.innovation(), held.innovation()) <= tol * (1.0 + static_cast<double>(held.innovation().norm())));
                REQUIRE(gap(on_constants.covariance(), held.covariance()) <= tol * (1.0 + static_cast<double>(held.covariance().norm())));
            }
            static_assert(!std::is_same_v<std::remove_cvref_t<decltype(on_constants)>, Held>);
        };

        SUBCASE("one delay state, a model with no disturbance") {
            static constexpr auto           kKalman = design::kalman(kDelayed, design::KalmanNoise{.Q = kQn, .R = 1e-4});
            Law<kKalman, double>::Recursive on_constants;
            KalmanFilter                    held{kKalman};
            static_assert(sizeof(on_constants) < sizeof(held));
            compare(on_constants, held, 1e-12);
            CHECK(on_constants.model().A(0, 1) == kKalman.sys.A(0, 1));
            CHECK(on_constants.process_noise_covariance()(1, 1) == kKalman.Q(1, 1));
            CHECK(on_constants.measurement_noise_covariance()(0, 0) == kKalman.R(0, 0));

            // A reading of another C and R runs dense, the same on both.
            const Matrix C2{{0.0, 1.0, 0.0}};
            on_constants.update(ColVec{0.2}, C2, 1e-3);
            held.update(ColVec{0.2}, C2, 1e-3);
            REQUIRE(on_constants.last_status() == held.last_status());
            CHECK(gap(on_constants.state(), held.state()) <= 1e-12);
            CHECK(gap(on_constants.covariance(), held.covariance()) <= 1e-12);
        }

        SUBCASE("three delay states: their zeros cost nothing, and the numbers are the same") {
            static constexpr auto           kModel = *discretize(mass_spring(), kTs, design::InputDelay<3>{3.0 * kTs});
            static constexpr auto           kKalman = design::kalman(kModel, design::KalmanNoise{.Q = kQn, .R = 1e-4});
            Law<kKalman, double>::Recursive on_constants;
            KalmanFilter                    held{kKalman};
            compare(on_constants, held, 1e-12);
        }

        SUBCASE("a disturbance design runs on [x; d], as KalmanFilter from it does") {
            static constexpr auto           kKalman = design::kalman(kDelayed, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::InputDisturbance{.walk = 1e-2});
            Law<kKalman, double>::Recursive on_constants;
            KalmanFilter                    held{kKalman};
            compare(on_constants, held, 1e-12);
        }

        SUBCASE("in float, to float's precision") {
            static constexpr auto          kKalman = design::kalman(kDelayed, design::KalmanNoise{.Q = kQn, .R = 1e-4});
            Law<kKalman, float>::Recursive on_constants;
            KalmanFilter                   held{kKalman.as<float>()};
            compare(on_constants, held, 1e-4);
        }

        SUBCASE("a design initialized at start-up names the filter with members") {
            static const auto kAtInit = design::kalman(kDelayed, design::KalmanNoise{.Q = kQn, .R = 1e-4});
            static_assert(std::is_same_v<Law<kAtInit, double>::Recursive, KalmanFilter<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nw = 2}, double>>);
        }
    }

    TEST_CASE("deployed in float: the same commands to float's precision") {
        const auto lqg = [](auto& law, int k) { return law.step(ColVec<1, float>{static_cast<float>(reading(k))}); };
        check_three<kLqgDelayed, float>(lqg);
        const auto lqg_dist = [](auto& law, int k) { return law.step(ColVec{0.2F}, ColVec<1, float>{static_cast<float>(reading(k))}); };
        check_three<kLqgDistDelayed, float>(lqg_dist);
    }
}

TEST_SUITE("The other runtimes on a constexpr design") {
    TEST_CASE("ESO: the same estimate, and a chain of integrators' zeros cost nothing (and its ones, on Law)") {
        static constexpr auto kEso = design::eso<2>({.bandwidth = 50.0, .b0 = 2.0}, 0.001);
        REQUIRE(kEso.success);
        static_assert(sizeof(Law<kEso, float>) < sizeof(Law<kEso, float>::Tunable));
        static_assert(sizeof(Law<kEso, float>::Tunable) < sizeof(Law<kEso, float>::Dense));
        using Store = detail::ESOStore<kEso, double, detail::Storage::constants>;
        static_assert(detail::nonzero_columns<Store::kPhi, 2>.n == 1); // f̂ is held: one unit entry
        Law<kEso, double>::Dense   held{kEso};
        Law<kEso, double>::Tunable fixed;
        Law<kEso, double>          folded;
        double                     worst = 0.0;
        for (int k = 0; k < 2000; ++k) {
            const auto a = held.step(ColVec<1>{reading(k)}, ColVec<1>{second(k)});
            const auto b = fixed.step(ColVec<1>{reading(k)}, ColVec<1>{second(k)});
            const auto c = folded.step(ColVec<1>{reading(k)}, ColVec<1>{second(k)});
            worst = std::max({worst, (a - b).norm(), (a - c).norm()});
        }
        CHECK(worst < 1e-9);
        CHECK(fixed.valid());
        static constinit Law<kEso, float>::Tunable deployed;
        CHECK(damp::isfinite(deployed.step(ColVec{0.5F}, ColVec{0.1F})[0]));
    }

    TEST_CASE("ADRC: the same commands, its observer on constants (Law<kRes, T>; Law<kRes, T>::Tunable holds its maps as members)") {
        static constexpr auto kAdrc = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 2.0}, 0.001);
        REQUIRE(kAdrc.success);
        static_assert(sizeof(Law<kAdrc, float>) < sizeof(Law<kAdrc, float>::Dense));
        Law<kAdrc, double>::Dense held{kAdrc};
        Law<kAdrc, double>        fixed;
        double                    worst = 0.0;
        for (int k = 0; k < 2000; ++k) {
            worst = std::max(worst, std::abs(held.step(second(k), reading(k)) - fixed.step(second(k), reading(k))));
        }
        CHECK(worst < 1e-8);
        CHECK(fixed.valid());
    }

    TEST_CASE("StateFeedforward and OutputInverse: the same reference points") {
        static constexpr StateSpace kSquare{.A = {{0.9, 0.1}, {0.0, 0.8}}, .B = {{1.0, 0.0}, {0.0, 1.0}}, .C = {{1.0, 0.0}, {0.0, 1.0}}, .Ts = 0.01};
        static constexpr auto       kFeedforward = design::state_feedforward(kSquare);
        REQUIRE(kFeedforward.success);
        static_assert(sizeof(Law<kFeedforward, float>::Tunable) < sizeof(Law<kFeedforward, float>::Dense));
        Law<kFeedforward, double>::Dense   held_ff{kFeedforward};
        Law<kFeedforward, double>::Tunable fixed_ff;
        const ColVec                       x0{0.3, -0.2};
        const ColVec                       x1{0.35, -0.1};
        CHECK((held_ff.control(x0, x1) - fixed_ff.control(x0, x1)).norm() < 1e-12);

        static constexpr auto kInverse = design::output_inverse<3>(kSquare);
        REQUIRE(kInverse.success);
        static_assert(sizeof(Law<kInverse, float>::Tunable) < sizeof(Law<kInverse, float>::Dense));
        Law<kInverse, double>::Dense   held{kInverse};
        Law<kInverse, double>::Tunable fixed;
        double                         worst = 0.0;
        for (int k = 0; k < 500; ++k) {
            damp::array<ColVec<2>, 3> y{};
            for (int l = 0; l < 3; ++l) {
                y[static_cast<size_t>(l)] = ColVec<2>{reading(k + l), second(k + l)};
            }
            const auto a = held.step(y);
            const auto b = fixed.step(y);
            worst = std::max(worst, (a.x - b.x).norm());
            worst = std::max(worst, (a.u - b.u).norm());
        }
        CHECK(worst < 1e-10);
    }

    TEST_CASE("MPC with a disturbance model: the same commands, its filter on the design's nonzeros (members, or constants on Law) and its QP unchanged") {
        static constexpr auto kMpcDist = design::mpc<12, 3>(kDelayed, design::MPCCost{.Qy = {}, .Rdu = 1.0}, design::KalmanNoise{.Q = kQn, .R = 1e-4}, design::InputDisturbance{.walk = 1e-2});
        REQUIRE(kMpcDist.success);
        static_assert(sizeof(Law<kMpcDist, float>) < sizeof(Law<kMpcDist, float>::Tunable));
        static_assert(sizeof(Law<kMpcDist, float>::Tunable) < sizeof(Law<kMpcDist, float>::Dense));
        Law<kMpcDist, double>::Dense   held{kMpcDist};
        Law<kMpcDist, double>::Tunable fixed;
        Law<kMpcDist, double>          folded;
        double                         worst = 0.0;
        for (int k = 0; k < 800; ++k) {
            const auto a = held.step(ColVec<1>{second(k)}, ColVec<1>{reading(k)});
            const auto b = fixed.step(ColVec<1>{second(k)}, ColVec<1>{reading(k)});
            const auto c = folded.step(ColVec<1>{second(k)}, ColVec<1>{reading(k)});
            worst = std::max({worst, std::abs(a - b), std::abs(a - c)});
        }
        CHECK(worst < 1e-9);
    }

    TEST_CASE("a design initialized at start-up deploys as ::Dense, members that can be replaced, on these too") {
        static const auto kEsoAtInit = design::eso<1>({.bandwidth = 50.0, .b0 = 2.0}, 0.001);
        static_assert(!detail::constant_design<kEsoAtInit>);
        Law<kEsoAtInit, float>::Dense law{kEsoAtInit.as<float>()};
        CHECK(law.valid());
        law = ESO{design::eso<1>({.bandwidth = 80.0, .b0 = 2.0}, 0.001).as<float>()};
        CHECK(law.valid());
    }
}
