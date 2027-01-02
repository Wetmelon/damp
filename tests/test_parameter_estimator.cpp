// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_parameter_estimator.cpp
 * @brief design::parameter_estimator (#813): the estimate against a filter with its Jacobian written by hand, parameters
 *        of any size in float, a plant with several inputs and outputs, the limits, the bound on the covariance, a
 *        disturbance model beside the parameters (#816), the estimator contract, and what the design refuses
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/control.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using design::DesignStatus;

namespace {

constexpr double kTs = 0.01; // [s]

/** @brief The scalar of the parameters @p P. */
template<typename P>
using scalar_of = std::remove_cvref_t<P>::value_type;

/** @brief A cart, p = [mass, friction]: the force to the position. */
constexpr auto cart = [](const auto& p) {
    using T = scalar_of<decltype(p)>;
    return StateSpace<2, 1, 1, T>{.A = {{T{0}, T{1}}, {T{0}, -p[1] / p[0]}}, .B = {{T{0}}, {T{1} / p[0]}}, .C = {{T{1}, T{0}}}};
};

constexpr ColVec                  kNominal{1.0, 0.5}; // [kg, N·s/m]
constexpr design::KalmanNoise     kNoise{.Q = diag(0.0, 1e-4), .R = 1e-8};
constexpr design::ParameterWalk   kWalk{.walk = {1e-2, 1e-3}};
constexpr design::ParameterLimits kBox{.lower = {0.2, 0.0}, .upper = {10.0, 5.0}};

constexpr auto kFit = design::parameter_estimator(cart, kNominal, kTs, kNoise, kWalk, kBox);
constexpr auto kFree = design::parameter_estimator(cart, kNominal, kTs, kNoise); // no limits, no walk
static_assert(kFit.success && kFree.success);

/**
 * @brief Two carts on a spring, p = [m₁, m₂, k, s]: two forces to the first cart's position, the second's on a scale s that
 *        is not known, and the first one's acceleration, so that A, B, C, and D all move with p
 */
constexpr auto pair_of_carts = [](const auto& p) {
    using T = scalar_of<decltype(p)>;
    const T k1 = p[2] / p[0];
    const T k2 = p[2] / p[1];
    return StateSpace<4, 2, 3, T>{
        .A = {{T{0}, T{1}, T{0}, T{0}}, {-k1, T{-1}, k1, T{0}}, {T{0}, T{0}, T{0}, T{1}}, {k2, T{0}, -k2, T{-1}}},
        .B = {{T{0}, T{0}}, {T{1} / p[0], T{0}}, {T{0}, T{0}}, {T{0}, T{1} / p[1]}},
        .C = {{T{1}, T{0}, T{0}, T{0}}, {T{0}, T{0}, p[3], T{0}}, {-k1, T{-1}, k1, T{0}}},
        .D = {{T{0}, T{0}}, {T{0}, T{0}}, {T{1} / p[0], T{0}}},
    };
};
constexpr auto kPair = design::parameter_estimator(
    pair_of_carts, ColVec{1.0, 1.0, 20.0, 1.0}, kTs, design::KalmanNoise{.Q = diag(0.0, 1e-4, 0.0, 1e-4), .R = diag(1e-8, 1e-8, 1e-4)},
    design::ParameterWalk{.walk = diag(1e-4, 1e-4, 1e-2, 1e-6)}
);
static_assert(kPair.success);

/** @brief The cart with a load as a third state by hand, a force d that adds to u: what an InputDisturbance makes of `cart`. */
constexpr auto loaded_cart = [](const auto& p) {
    using T = scalar_of<decltype(p)>;
    return StateSpace<3, 1, 1, T>{
        .A = {{T{0}, T{1}, T{0}}, {T{0}, -p[1] / p[0], T{1} / p[0]}, {T{0}, T{0}, T{0}}},
        .B = {{T{0}}, {T{1} / p[0]}, {T{0}}},
        .C = {{T{1}, T{0}, T{0}}}
    };
};

/** @brief The cart with the place of an outside force named in its G, and none on its reading in H. */
constexpr auto pushed_cart = [](const auto& p) {
    using T = scalar_of<decltype(p)>;
    const auto plant = cart(p);
    return StateSpace<2, 1, 1, T, 1, 1>{.A = plant.A, .B = plant.B, .C = plant.C, .G = {{T{0}}, {T{1} / p[0]}}, .H = {{T{0}}}};
};

constexpr design::InputDisturbance kLoad{.walk = 0.1}; // [N²/s]

constexpr auto kLoaded = design::parameter_estimator(cart, kNominal, kTs, kNoise, kWalk, kBox, kLoad);
constexpr auto kLoadedBoxed = design::parameter_estimator(cart, kNominal, kTs, kNoise, kWalk, kLoad, design::DisturbanceLimits{.lower = -2.0, .upper = 2.0});
static_assert(kLoaded.success && kLoadedBoxed.success);

/** @brief The plant @p sys over a tick under @p u, in ten steps. */
template<typename Sys, typename T, size_t NX, size_t NU>
void move(const Sys& sys, ColVec<NX>& x, const ColVec<NU, T>& u) {
    const ColVec<NU> v = damp::as<double>(u);
    for (int i = 0; i < 10; ++i) {
        const ColVec<NX> half = x + (((sys.A * x) + (sys.B * v)) * (kTs / 20.0));
        x += ((sys.A * half) + (sys.B * v)) * (kTs / 10.0);
    }
}

/** @brief A square force of period @p period ticks. */
constexpr double force(int k, int period = 80) { return ((k % period) < (period / 2)) ? 3.0 : -3.0; }

/** @brief @p fit beside the cart @p p for the ticks from @p from to @p to, under the square force scaled by @p scale, and a load that it is not told of. */
template<typename T, typename Fit>
void ride(Fit& fit, ColVec<2>& x, const ColVec<2>& p, int from, int to, double scale = 1.0, double load = 0.0, int period = 80) {
    for (int k = from; k < to; ++k) {
        fit.update(static_cast<T>(x[0]));
        const ColVec<1, T> u = static_cast<T>(scale * force(k, period));
        fit.predict(u);
        move(cart(p), x, ColVec{static_cast<double>(u[0]) + load});
    }
}

/** @brief How far @p a is from @p b, relative to @p b. */
template<typename A, typename B>
double off(const A& a, const B& b) {
    return std::abs((static_cast<double>(a) / static_cast<double>(b)) - 1.0);
}

/** @brief The cart's filter model on [x, v, m, b] with its Jacobian by hand, and the leak q/(2·P₀) on the parameters. */
template<typename T>
struct HandCart {
    constexpr ColVec<4, T>                            operator()(const ColVec<4, T>& z, const ColVec<1, T>& u) const { return ColVec{z[1], (u[0] - (z[3] * z[1])) / z[2], T{0}, T{0}}; }
    [[nodiscard]] constexpr DynamicsJacobian<4, 1, T> jacobian(const ColVec<4, T>& z, const ColVec<1, T>& u) const {
        DynamicsJacobian<4, 1, T> J{};
        J.A(0, 1) = T{1};
        J.A(1, 1) = -z[3] / z[2];
        J.A(1, 2) = -(u[0] - (z[3] * z[1])) / (z[2] * z[2]);
        J.A(1, 3) = -z[1] / z[2];
        J.A(2, 2) = -static_cast<T>(1e-2 / (2.0 * 0.25));
        J.A(3, 3) = -static_cast<T>(1e-3 / (2.0 * 0.0625));
        J.B(1, 0) = T{1} / z[2];
        return J;
    }
};

/** @brief @p a and @p b hold the same estimate, covariance, and status, bit for bit. */
template<typename E>
bool same(const E& a, const E& b) {
    return a.state() == b.state() && a.covariance() == b.covariance() && a.valid() == b.valid() && a.last_status() == b.last_status() && a.nis() == b.nis();
}

// Its sizes: a design without limits holds none, but on ::Dense.
static_assert(sizeof(Law<kFree, float>) < sizeof(Law<kFree, float>::Dense) && sizeof(Law<kFit, float>) == sizeof(Law<kFit, float>::Dense));

// A disturbance model puts its states and its box on it, and costs nothing where it is left out.
template<typename E>
concept EstimatesDisturbance = requires(const E& e) { e.disturbance_estimate(); };
static_assert(EstimatesDisturbance<Law<kLoaded, float>> && !EstimatesDisturbance<Law<kFit, float>> && Law<kLoaded, float>::ND == 1 && Law<kFit, float>::ND == 0);
static_assert(sizeof(Law<kFit, float>::Dense) == sizeof(PlantParameterEstimator<float, 2, std::remove_const_t<decltype(cart)>, damp::detail::EstimateParts::box>));
static_assert(sizeof(Law<kLoaded, float>) < sizeof(Law<kLoaded, float>::Dense)); // no box on d

// The concepts it is on, on every spelling.
template<typename E>
concept Contract = ParameterEstimator<E, 2, float> && RecursiveEstimator<E, 4, 1, float> && ReportsValidity<E> && ReportsUpdateStatus<E>;
static_assert(ParameterEstimator<Law<kLoaded, float>, 2, float> && RecursiveEstimator<Law<kLoaded, float>, 5, 1, float>);
static_assert(Contract<Law<kFit, float>> && Contract<Law<kFit, float>::Tunable> && Contract<Law<kFit, float>::Dense> && Contract<Law<kFree, float>>);
static_assert(std::is_same_v<Law<kFit, float>::Dense, runtime_t<decltype(kFit), float>> && std::is_same_v<Law<kFit, float>::Dense, decltype(PlantParameterEstimator{kFit.as<float>()})>);

// What the design refuses at compile time, by its predicates (checks/refusals/parameter_estimator_*.cpp)
constexpr auto in_double = [](const auto& p) { return StateSpace<1, 1, 1>{.A = {{-static_cast<double>(p[0])}}, .B = {{1.0}}, .C = {{1.0}}}; };
constexpr auto no_model = [](const auto& p) { return p[0]; };
static_assert(design::detail::models_parameters<decltype(cart), 2, float> && design::detail::models_parameters<decltype(in_double), 1, double>);
static_assert(!design::detail::models_parameters<decltype(in_double), 1, float> && !design::detail::models_parameters<decltype(no_model), 1, double>);
static_assert(!design::detail::models_parameters<int, 1, double>);
static_assert(design::detail::parameter_start_fits<2, 0, 2> && design::detail::parameter_start_fits<2, 0, 2, design::InitialEstimate<2>, design::InitialCovariance<4>>);
static_assert(!design::detail::parameter_start_fits<2, 0, 2, design::InitialEstimate<4>> && !design::detail::parameter_start_fits<2, 0, 2, design::InitialCovariance<2>>);
static_assert(design::detail::parameter_start_fits<2, 1, 2, design::InitialEstimate<2>, design::InitialCovariance<5>> && design::detail::parameter_start_fits<2, 1, 2, design::InitialEstimate<3>>);
static_assert(!design::detail::parameter_start_fits<2, 1, 2, design::InitialEstimate<5>> && !design::detail::parameter_start_fits<2, 1, 2, design::InitialCovariance<4>>);
static_assert(design::detail::channel_of_model<design::InputDisturbance<>> && design::detail::channel_of_model<design::OutputDisturbance<0, 1>> && design::detail::channel_of_model<design::PlantDisturbance<>>);
static_assert(design::detail::channel_of_model<design::detail::Absent> && !design::detail::channel_of_model<design::CustomDisturbance<2>>);

// It ticks under constant evaluation, by its own name and against the cart's own numbers.
constexpr double kTicks = [] {
    PlantParameterEstimator fit{design::parameter_estimator(cart, ColVec{1.0, 0.0}, kTs, kNoise, design::ParameterWalk{.walk = {0.1, 0.0}}, design::InitialCovariance{.P0 = diag(1e-8, 1e-8, 0.25, 1e-12)})};
    double                  v = 0.0;
    double                  y = 0.0;
    for (int k = 0; k < 100; ++k) { // 2 N on 2 kg without friction: ½·t²
        static_cast<void>(fit.step(ColVec{y}, ColVec{(k == 0) ? 0.0 : 2.0}));
        y += (v * kTs) + (0.5 * kTs * kTs);
        v += kTs;
    }
    return fit.last_status() == UpdateStatus::ok ? fit.parameters()[0] : 0.0;
}();
static_assert(damp::abs(kTicks - 2.0) < 0.02);

// With a disturbance model too: ±2 N on 2 kg under a load of 1 N.
constexpr ColVec kLoadedTicks = [] {
    constexpr auto          kDesign = design::parameter_estimator(cart, ColVec{1.0, 0.0}, kTs, kNoise, design::ParameterWalk{.walk = {0.1, 0.0}}, kLoad, design::InitialCovariance{.P0 = diag(1e-8, 1e-8, 1.0, 0.25, 1e-12)});
    PlantParameterEstimator fit{kDesign};
    double                  v = 0.0;
    double                  y = 0.0;
    for (int k = 0; k < 300; ++k) {
        fit.update(ColVec{y});
        const double u = ((k / 50) % 2 == 0) ? 2.0 : -2.0;
        const double a = 0.5 * (u + 1.0);
        fit.predict(ColVec{u});
        y += (v * kTs) + (0.5 * a * kTs * kTs);
        v += a * kTs;
    }
    return ColVec{fit.parameters()[0], fit.disturbance_estimate()};
}();
static_assert(damp::abs(kLoadedTicks[0] - 2.0) < 0.02 && damp::abs(kLoadedTicks[1] - 1.0) < 0.02);

} // namespace

TEST_SUITE("parameter estimator") {
    TEST_CASE_TEMPLATE("a cart's mass and friction are found, and followed when the mass triples", T, float, double) {
        Law<kFit, T> fit;
        CHECK(fit.parameters() == damp::as<T>(kNominal));
        CHECK(fit.sample_time() == static_cast<T>(kTs));
        ColVec<2> x{};
        for (const ColVec<2>& p : {ColVec{0.7, 1.0}, ColVec{2.1, 1.0}}) {
            const T before = fit.confidence();
            ride<T>(fit, x, p, 0, 1500);
            CHECK(off(fit.parameters()[0], p[0]) < 0.01);
            CHECK(off(fit.parameters()[1], p[1]) < 0.03);
            CHECK(off(fit.state_estimate()[1], x[1]) < 0.01);
            CHECK(fit.confidence() > T{4} * ((p[0] < 1.0) ? before : T{0}));
            CHECK(fit.parameter_covariance()(0, 0) < static_cast<T>(4e-3));
        }
    }

    TEST_CASE_TEMPLATE("it is the filter with its Jacobian by hand, to the differences' error", T, float, double) {
        PlantParameterEstimator fit{design::parameter_estimator(cart, kNominal, kTs, kNoise, kWalk).template as<T>()};
        ExtendedKalmanFilter    hand{
            HandCart<T>{},
            static_cast<T>(kTs),
            {.Q = damp::as<T>(diag(0.0, 1e-4, 1e-2, 1e-3))},
            design::InitialEstimate{ColVec{T{0}, T{0}, T{1}, T{0.5}}},
            design::InitialCovariance{.P0 = damp::as<T>(diag(1.0, 1.0, 0.25, 0.0625))}
        };
        const auto position = [](const ColVec<4, T>& z, const ColVec<1, T>&) { return ColVec{z[0]}; };
        ColVec<2>  x{};
        double     worst = 0.0;
        for (int k = 0; k < 1000; ++k) {
            const ColVec y{static_cast<T>(x[0])};
            const ColVec u{static_cast<T>(force(k))};
            fit.update(y);
            hand.update(position, y, Matrix{{static_cast<T>(1e-8)}});
            fit.predict(u);
            hand.predict(u);
            worst = std::max({worst, off(fit.parameters()[0], hand.state()[2]), off(fit.parameters()[1], hand.state()[3])});
            move(cart(ColVec{2.0, 0.8}), x, u);
        }
        CHECK(worst < (std::is_same_v<T, float> ? 2e-2 : 1e-5));
        CHECK(off(fit.parameter_covariance()(0, 0), hand.covariance()(2, 2)) < 1e-2);
    }

    TEST_CASE("in float, a parameter of 1e-4 or 1e6 is estimated as one of 1 is") {
        const auto run = [](double scale) {
            const design::ParameterWalk walk{.walk = {1e-2 * scale * scale, 1e-3 * scale * scale}};
            PlantParameterEstimator     fit{design::parameter_estimator(cart, ColVec{scale, 0.5 * scale}, kTs, kNoise, walk).as<float>()};
            REQUIRE(fit.valid());
            ColVec<2> x{};
            ride<float>(fit, x, ColVec{2.1 * scale, scale}, 0, 1500, scale);
            CHECK(off(fit.parameters()[0], 2.1 * scale) < 0.01);
            CHECK(off(fit.parameters()[1], scale) < 0.03);
            return fit;
        };
        const auto unit = run(1.0);
        for (const double scale : {1e-4, 1e6}) {
            const auto fit = run(scale);
            CHECK(off(fit.parameters()[0], scale * static_cast<double>(unit.parameters()[0])) < 1e-3);
            CHECK(off(fit.confidence(), unit.confidence()) < 1e-2);
        }
    }

    TEST_CASE_TEMPLATE("four parameters of two carts on a spring, in A, B, C, and D, from two inputs and three readings", T, float, double) {
        const ColVec  p{1.5, 0.8, 30.0, 1.2};
        const auto    plant = pair_of_carts(p);
        Law<kPair, T> fit;
        ColVec<4>     x{};
        ColVec<2, T>  u{};
        for (int k = 0; k < 3000; ++k) {
            fit.update(damp::as<T>(ColVec<3>((plant.C * x) + (plant.D * damp::as<double>(u))))); // the forces of the period before, as predict() took them
            u = ColVec{static_cast<T>(force(k)), static_cast<T>(force(k, 130))};
            fit.predict(u);
            move(plant, x, u);
        }
        for (size_t i = 0; i < 4; ++i) {
            INFO("parameter " << i);
            CHECK(off(fit.parameters()[i], p[i]) < 0.02);
        }
    }

    TEST_CASE_TEMPLATE("under a load that the model leaves out, an InputDisturbance reads the mass right, and the load (#816)", T, float, double) {
        const ColVec    p{2.1, 1.0};
        Law<kLoaded, T> fit;
        Law<kFit, T>    without;
        ColVec<2>       x{};
        ColVec<2>       same_ride{};
        ride<T>(fit, x, p, 0, 1500, 1.0, 1.2, 300);
        ride<T>(without, same_ride, p, 0, 1500, 1.0, 1.2, 300);
        CHECK(off(fit.parameters()[0], p[0]) < 0.01);
        CHECK(off(fit.parameters()[1], p[1]) < 0.03);
        CHECK(off(fit.disturbance_estimate(), 1.2) < 0.03);
        CHECK(without.parameters()[0] > static_cast<T>(1.2 * p[0])); // the load read as mass, at a higher confidence
        CHECK(without.confidence() > fit.confidence());

        ride<T>(fit, x, p, 1500, 3000, 1.0, -0.8, 300); // the load changes, and the mass stays
        CHECK(off(fit.parameters()[0], p[0]) < 0.01);
        CHECK(off(fit.disturbance_estimate(), -0.8) < 0.05);
        CHECK(fit.state() == ColVec{fit.state_estimate()[0], fit.state_estimate()[1], fit.disturbance_estimate(), fit.parameters()[0], fit.parameters()[1]});

        // The contract with d among the states: every spelling runs the same, a reading refused holds d, and reset() is the start.
        const Law<kLoaded, T>           fresh;
        typename Law<kLoaded, T>::Dense dense{kLoaded};
        fit.reset();
        CHECK(same(fit, fresh));
        ColVec<2> again{};
        ColVec<2> beside{};
        ride<T>(fit, again, p, 0, 300, 1.0, 1.2);
        ride<T>(dense, beside, p, 0, 300, 1.0, 1.2);
        CHECK(test::within_ulps(fit.state(), dense.state(), T{1024}, T{1})); // 300 ticks of two copies
        const auto before = fit.state();
        fit.update(test::runtime_nan<T>());
        CHECK(fit.last_status() == UpdateStatus::refused);
        CHECK(fit.state() == before);
        CHECK(fit.reset(fresh.state()));
        CHECK(same(fit, fresh));
    }

    TEST_CASE_TEMPLATE("an InputDisturbance is the load as a state of the model by hand, and a PlantDisturbance on its place too", T, float, double) {
        constexpr auto        kNoiseByHand = design::KalmanNoise{.Q = diag(0.0, 1e-4, 0.1), .R = 1e-8};
        constexpr auto        kHand = design::parameter_estimator(loaded_cart, kNominal, kTs, kNoiseByHand, kWalk, kBox);
        static constexpr auto kPushed = design::parameter_estimator(pushed_cart, kNominal, kTs, design::KalmanNoise{.Q = 1e-4, .R = 1e-8}, kWalk, kBox, design::PlantDisturbance{.walk = 0.1});
        static_assert(kHand.success && kPushed.success);
        CHECK(kLoaded.x0 == kHand.x0);
        CHECK(kLoaded.P0 == kHand.P0);
        CHECK(kLoaded.Q == kHand.Q);
        CHECK(kPushed.Q(2, 2) == 0.1);
        CHECK(kLoaded.model(ColVec{2.0, 1.0}).A == cart(ColVec{2.0, 1.0}).A); // the plant alone

        Law<kLoaded, T>         fit;
        Law<kPushed, T>         pushed;
        PlantParameterEstimator hand{kHand.template as<T>()};
        ColVec<2>               x{};
        for (int k = 0; k < 500; ++k) {
            const T y = static_cast<T>(x[0]);
            const T u = static_cast<T>(force(k));
            fit.update(y);
            fit.predict(u);
            hand.update(y);
            hand.predict(u);
            pushed.update(y);
            pushed.predict(u);
            move(cart(ColVec{1.6, 0.8}), x, ColVec{u + T{1}});
        }
        for (size_t i = 0; i < 5; ++i) {
            INFO("entry " << i);
            CHECK(off(fit.state()[i], hand.state()[i]) < (std::is_same_v<T, float> ? 1e-3 : 1e-9));
        }
        CHECK(off(pushed.disturbance_estimate(), fit.disturbance_estimate()) < 0.05);
        CHECK(off(pushed.parameters()[0], fit.parameters()[0]) < 0.01);
    }

    TEST_CASE_TEMPLATE("an OutputDisturbance reads an offset on a plant that settles, beside its two parameters", T, float, double) {
        constexpr auto lag = [](const auto& p) { // p = [gain, 1/τ]
            using S = scalar_of<decltype(p)>;
            return StateSpace<1, 1, 1, S>{.A = {{-p[1]}}, .B = {{p[0] * p[1]}}, .C = {{S{1}}}};
        };
        static constexpr auto kOffset = design::parameter_estimator(
            lag, ColVec{1.0, 1.0}, kTs, design::KalmanNoise{.Q = 1e-6, .R = 1e-6}, design::ParameterWalk{.walk = {1e-4, 1e-4}}, design::OutputDisturbance{.walk = 1e-4},
            design::ParameterLimits{.lower = {0.1, 0.1}}
        );
        static_assert(kOffset.success);
        Law<kOffset, T> fit;
        double          x = 0.0;
        for (int k = 0; k < 6000; ++k) {
            const double u = force(k, 400);
            fit.update(static_cast<T>(x + 0.7));
            fit.predict(static_cast<T>(u));
            x += (1.0 - std::exp(-2.0 * kTs)) * ((1.5 * u) - x);
        }
        CHECK(off(fit.parameters()[0], 1.5) < 0.02);
        CHECK(off(fit.parameters()[1], 2.0) < 0.02);
        CHECK(off(fit.disturbance_estimate(), 0.7) < 0.05);
    }

    TEST_CASE_TEMPLATE("two loads beside three parameters, through B and D", T, float, double) {
        constexpr auto        on_scale = [](const auto& p) { return pair_of_carts(ColVec{p[0], p[1], p[2], static_cast<scalar_of<decltype(p)>>(1.2)}); }; // the second position's scale is known
        static constexpr auto kLoads = design::parameter_estimator(
            on_scale, ColVec{1.0, 1.0, 20.0}, kTs, design::KalmanNoise{.Q = diag(0.0, 1e-4, 0.0, 1e-4), .R = diag(1e-8, 1e-8, 1e-4)},
            design::ParameterWalk{.walk = {1e-4, 1e-4, 1e-2}}, design::InputDisturbance{.walk = diag(0.1, 0.1)}
        );
        static_assert(kLoads.success && std::is_same_v<decltype(Law<kLoads, T>{}.disturbance_estimate()), ColVec<2, T>>);
        const ColVec   p{1.5, 0.8, 30.0};
        const ColVec   load{0.5, -0.4};
        const auto     plant = on_scale(p);
        Law<kLoads, T> fit;
        ColVec<4>      x{};
        ColVec<2, T>   u{};
        for (int k = 0; k < 2000; ++k) {
            fit.update(damp::as<T>(ColVec<3>((plant.C * x) + (plant.D * (damp::as<double>(u) + load)))));
            u = ColVec{static_cast<T>(force(k)), static_cast<T>(force(k, 130))};
            fit.predict(u);
            move(plant, x, ColVec<2>(damp::as<double>(u) + load));
        }
        for (size_t i = 0; i < 3; ++i) {
            INFO("parameter " << i);
            CHECK(off(fit.parameters()[i], p[i]) < 0.02);
        }
        for (size_t i = 0; i < 2; ++i) {
            INFO("load " << i);
            CHECK(off(fit.disturbance_estimate()[i], load[i]) < 0.05);
        }
    }

    TEST_CASE_TEMPLATE("the disturbance stays inside its limits, and its start is one", T, float, double) {
        Law<kLoadedBoxed, T> fit;
        ColVec<2>            x{};
        T                    most{0};
        for (int k = 0; k < 600; ++k) { // a load past the box
            ride<T>(fit, x, ColVec{1.4, 0.5}, k, k + 1, 1.0, 6.0);
            REQUIRE(std::abs(fit.disturbance_estimate()) <= T{2});
            most = std::max(most, fit.disturbance_estimate());
        }
        CHECK(most == T{2});
        CHECK(fit.disturbance_limits().upper[0] == T{2});
        CHECK(fit.set_limits(design::DisturbanceLimits{.lower = -8.0, .upper = 8.0}));
        CHECK_FALSE(fit.set_limits(design::DisturbanceLimits{.lower = 1.0, .upper = -1.0}));
        CHECK_FALSE(fit.set_limits(design::DisturbanceLimits{.upper = test::runtime_nan<T>()}));
        CHECK(fit.disturbance_limits().upper[0] == T{8});
        ride<T>(fit, x, ColVec{1.4, 0.5}, 0, 1500, 1.0, 6.0);
        CHECK(fit.disturbance_estimate() > T{4}); // past the old box, from the next reading on
        CHECK(off(fit.parameters()[0], 1.4) < 0.02);

        // ::Dense takes both kinds, together or alone, and keeps the one left out.
        typename Law<kLoaded, T>::Dense dense{kLoaded};
        CHECK(dense.set_limits(design::DisturbanceLimits{.lower = {T{-1}}, .upper = {T{1}}}));
        CHECK(dense.parameter_limits().upper[0] == T{10});
        CHECK(dense.set_limits(design::ParameterLimits{.lower = {T{1}, T{0}}, .upper = {T{2}, T{5}}}, design::DisturbanceLimits{.lower = {T{-3}}, .upper = {T{3}}}));
        CHECK(dense.disturbance_limits().lower[0] == T{-3});
        CHECK(dense.set_state(ColVec{T{0}, T{0}, T{9}, T{9}, T{1}}));
        CHECK(dense.state() == ColVec{T{0}, T{0}, T{3}, T{2}, T{1}});

        // x̂₀ alone or with d̂₀, inside its limits, and P₀ on [x; d; θ].
        static constexpr auto kStart = design::parameter_estimator(
            cart, kNominal, kTs, kNoise, kLoad, design::DisturbanceLimits{.lower = -2.0, .upper = 2.0}, design::InitialEstimate{0.5, 1.0, 3.0}, design::InitialCovariance{.P0 = diag(1e-4, 1e-2, 4.0, 0.04, 0.01)}
        );
        const Law<kStart, T> fresh;
        CHECK(fresh.state() == ColVec{static_cast<T>(0.5), T{1}, T{2}, T{1}, static_cast<T>(0.5)});
        CHECK(off(fresh.covariance()(2, 2), 4.0) < 1e-6);
        CHECK(off(fresh.parameter_covariance()(0, 0), 0.04) < 1e-6);
        constexpr auto kAlone = design::parameter_estimator(cart, kNominal, kTs, kNoise, kLoad, design::InitialEstimate{0.5, 1.0});
        CHECK(kAlone.x0 == ColVec{0.5, 1.0, 0.0, 1.0, 0.5});
    }

    TEST_CASE_TEMPLATE("the parameters stay inside their limits, and come back from one", T, float, double) {
        PlantParameterEstimator fit{design::parameter_estimator(cart, kNominal, kTs, kNoise, kWalk, design::ParameterLimits{.lower = {0.2, 0.0}, .upper = {1.5, 5.0}}).template as<T>()};
        const auto              prior = fit.parameter_covariance();
        ColVec<2>               x{};
        for (int k = 0; k < 1500; ++k) { // a mass twice its upper limit
            ride<T>(fit, x, ColVec{3.0, 0.5}, k, k + 1);
            REQUIRE(fit.parameters()[0] <= static_cast<T>(1.5));
            REQUIRE(fit.parameters()[1] >= T{0});
            REQUIRE(fit.parameter_covariance()(0, 0) <= static_cast<T>(1.0001) * prior(0, 0));
            REQUIRE(fit.parameter_covariance()(1, 1) <= static_cast<T>(1.0001) * prior(1, 1));
        }
        CHECK(fit.parameters()[0] == static_cast<T>(1.5));
        ride<T>(fit, x, ColVec{0.8, 0.5}, 0, 1500);
        CHECK(off(fit.parameters()[0], 0.8) < 0.01);

        // Moved at run time: from the next reading taken. An end that is not one is refused, with nothing changed.
        CHECK(fit.set_limits(design::ParameterLimits{.lower = {T{1}, T{0}}, .upper = {T{2}, T{5}}}));
        fit.update(static_cast<T>(x[0]));
        CHECK(fit.parameters()[0] == T{1});
        CHECK_FALSE(fit.set_limits(design::ParameterLimits{.lower = {T{3}, T{0}}, .upper = {T{2}, T{5}}}));
        CHECK_FALSE(fit.set_limits(design::ParameterLimits{.lower = {test::runtime_nan<T>(), T{0}}}));
        CHECK(fit.parameter_limits().lower[0] == T{1});
    }

    TEST_CASE("a cart at rest for an hour leaves the estimate, and the covariance stops at the prior") {
        Law<kFit, float> fit;
        const auto       prior = fit.parameter_covariance();
        ColVec<2>        x{};
        ride<float>(fit, x, ColVec{0.7, 1.0}, 0, 1500);
        const float known = fit.confidence();
        x = ColVec{x[0], 0.0};
        CHECK(fit.reset(ColVec{static_cast<float>(x[0]), 0.0F, fit.parameters()[0], fit.parameters()[1]}, fit.covariance()));
        const auto held = fit.parameters();
        float      last = 0.0F;
        for (int k = 0; k < 360000; ++k) {
            static_cast<void>(fit.step(static_cast<float>(x[0]), 0.0F));
            if (k % 1000 == 0) {
                const float variance = fit.parameter_covariance()(0, 0);
                CHECK(variance >= 0.999F * last);
                CHECK(variance <= 1.001F * prior(0, 0));
                last = variance;
            }
        }
        CHECK(off(last, prior(0, 0)) < 0.01); // the walk alone would have added 36
        CHECK(off(fit.parameters()[0], held[0]) < 1e-3);
        CHECK(fit.confidence() < 0.1F * known);
        ride<float>(fit, x, ColVec{0.7, 1.0}, 0, 1500);
        CHECK(off(fit.parameters()[0], 0.7) < 0.01);
    }

    TEST_CASE_TEMPLATE("a refused reading leaves the parameters, and time goes on", T, float, double) {
        Law<kFit, T> fit;
        ColVec<2>    x{};
        ride<T>(fit, x, ColVec{0.7, 1.0}, 0, 300);
        const auto before = fit.state();
        fit.update(test::runtime_nan<T>());
        CHECK(fit.last_status() == UpdateStatus::refused);
        CHECK(fit.state() == before);
        fit.update(static_cast<T>(x[0] + 1.0), {.max_nis = static_cast<T>(10.8)}); // a reading 1 m off
        CHECK(fit.last_status() == UpdateStatus::rejected);
        CHECK(fit.nis() > static_cast<T>(10.8));
        CHECK(fit.state() == before);
        fit.predict(T{3});
        CHECK(fit.valid());
        CHECK(fit.parameters() == ColVec{before[2], before[3]});
        CHECK_FALSE(fit.state_estimate() == ColVec{before[0], before[1]});
        auto       twin = fit;
        const auto stepped = fit.step(T{1}, T{0});
        CHECK(stepped == fit.parameters());
        twin.predict(T{0});
        twin.update(T{1});
        CHECK(same(fit, twin));
        fit.predict(test::runtime_inf<T>());
        CHECK_FALSE(fit.valid());
        CHECK(fit.confidence() == T{0});
        fit.reset();
        CHECK(fit.valid());
    }

    TEST_CASE_TEMPLATE("the estimator contract: the start, the resets, the spellings, and refused setters", T, float, double) {
        static constexpr Matrix kP0 = diag(1e-4, 1e-2, 0.04, 0.01);
        static constexpr auto   kStart = design::parameter_estimator(cart, kNominal, kTs, kNoise, kWalk, kBox, design::InitialEstimate{2.0, -1.0}, design::InitialCovariance{.P0 = kP0});
        const Law<kStart, T>    fresh;
        CHECK(fresh.state() == ColVec{T{2}, T{-1}, T{1}, T{0.5}}); // 1
        CHECK(off(fresh.covariance()(2, 2), 0.04) < 1e-6);
        auto                           fit = fresh;
        typename Law<kStart, T>::Dense dense{kStart};
        PlantParameterEstimator        deduced{kStart.template as<T>()};
        const auto                     run = [](auto& e) {
            ColVec<2> x{2.0, -1.0};
            ride<T>(e, x, ColVec{1.4, 0.4}, 0, 50);
        };
        run(fit);
        run(dense);
        run(deduced);
        CHECK(test::within_ulps(fit.state(), dense.state(), T{64}, T{1})); // 8
        CHECK(test::within_ulps(fit.state(), deduced.state(), T{64}, T{1}));
        CHECK_FALSE(fit.state() == fresh.state());
        fit.reset(); // 2
        CHECK(same(fit, fresh));
        CHECK(fit.reset(ColVec{T{0}, T{0}, T{20}, T{1}})); // 3, the mass clamped into its limits
        CHECK(fit.parameters() == ColVec{T{10}, T{1}});
        CHECK(fit.covariance() == fresh.covariance());
        CHECK(fit.reset(ColVec{T{0}, T{0}, T{2}, T{1}}, Matrix<4, 4, T>::identity()));
        CHECK(fit.covariance() == Matrix<4, 4, T>::identity());
        fit.reset();
        CHECK(same(fit, fresh));

        run(fit); // 10
        const auto twin = fit;
        ColVec     bad{T{0}, T{0}, test::runtime_nan<T>(), T{1}};
        auto       broken = Matrix<4, 4, T>::identity();
        broken(0, 1) = test::runtime_nan<T>();
        CHECK_FALSE(fit.set_state(bad));
        CHECK_FALSE(fit.reset(bad));
        CHECK_FALSE(fit.reset(bad, damp::as<T>(kP0)));
        CHECK_FALSE(fit.reset(fresh.state(), broken));
        CHECK(same(fit, twin));
        CHECK(fit.set_state(ColVec{T{0}, T{0}, T{0}, T{1}}));
        CHECK(fit.parameters() == ColVec{static_cast<T>(0.2), T{1}});
    }

    TEST_CASE("what the design refuses at run time, and an estimator without a design") {
        const auto   status = [](const ColVec<2>& nominal, double Ts, const auto&... opts) { return design::parameter_estimator(cart, nominal, Ts, opts...).status; };
        const double nan = test::runtime_nan();
        CHECK(status(kNominal, 0.0, kNoise) == DesignStatus::invalid_sample_time);
        CHECK(status(kNominal, nan, kNoise) == DesignStatus::invalid_sample_time);
        CHECK(status(ColVec{1.0, 251.0}, kTs, kNoise) == DesignStatus::invalid_sample_time); // a pole at 2.51/Ts
        CHECK(status(ColVec{1.0, 249.0}, kTs, kNoise) == DesignStatus::ok);
        CHECK(status(ColVec{nan, 0.5}, kTs, kNoise) == DesignStatus::invalid_parameter);
        CHECK(status(ColVec{0.0, 0.5}, kTs, kNoise) == DesignStatus::non_finite_model);
        CHECK(status(ColVec{1.0, 0.0}, kTs, kNoise) == DesignStatus::invalid_parameter); // a friction of no size
        CHECK(status(ColVec{1.0, 0.0}, kTs, kNoise, design::InitialCovariance{.P0 = diag(1.0, 1.0, 0.25, 0.01)}) == DesignStatus::ok);
        CHECK(status(kNominal, kTs, kNoise, design::InitialCovariance{.P0 = diag(1.0, 1.0, -0.25, 0.01)}) == DesignStatus::invalid_parameter);
        CHECK(status(kNominal, kTs, kNoise, design::InitialEstimate{nan, 0.0}) == DesignStatus::invalid_parameter);
        CHECK(status(kNominal, kTs, kNoise, design::ParameterLimits{.lower = {2.0, 0.0}, .upper = {1.0, 1.0}}) == DesignStatus::invalid_parameter);
        CHECK(status(kNominal, kTs, kNoise, design::ParameterWalk{.walk = {-1.0, 0.0}}) == DesignStatus::bad_weights);
        CHECK(status(kNominal, kTs, design::KalmanNoise{.Q = diag(0.0, -1.0), .R = 1e-8}) == DesignStatus::bad_weights);
        CHECK(status(kNominal, kTs, design::KalmanNoise{.Q = diag(0.0, 1.0), .R = nan}) == DesignStatus::bad_weights);
        CHECK(status(kNominal, kTs, kNoise, design::InputDisturbance{.walk = 1.0}) == DesignStatus::ok);
        for (const double walk : {0.0, -1.0, nan}) { // a load that never moves, which no filter learns
            CHECK(status(kNominal, kTs, kNoise, design::InputDisturbance{.walk = walk}) == DesignStatus::bad_weights);
        }
        CHECK(status(kNominal, kTs, kNoise, design::OutputDisturbance{.walk = 1.0}) == DesignStatus::not_detectable); // an offset on a position that integrates
        CHECK(status(kNominal, kTs, kNoise, design::InputDisturbance{.walk = 1.0}, design::DisturbanceLimits{.lower = 1.0, .upper = -1.0}) == DesignStatus::invalid_parameter);
        CHECK(status(kNominal, kTs, kNoise, design::InputDisturbance{.walk = 1.0}, design::InitialEstimate{0.0, 0.0, nan}) == DesignStatus::invalid_parameter);
        constexpr auto discrete = [](const auto& p) { return StateSpace<1, 1, 1>{.A = {{p[0]}}, .B = {{1.0}}, .C = {{1.0}}, .Ts = kTs}; };
        CHECK(design::parameter_estimator(discrete, ColVec{0.5}, kTs, design::KalmanNoise{.Q = 1.0, .R = 1.0}).status == DesignStatus::invalid_sample_time);

        const auto              failed = design::parameter_estimator(cart, kNominal, nan, kNoise);
        PlantParameterEstimator fit{failed.as<float>()};
        CHECK_FALSE(fit.valid());
        CHECK(fit.confidence() == 0.0F);
        fit.predict(1.0F);
        fit.update(1.0F);
        CHECK(fit.last_status() == UpdateStatus::refused);
        fit = kFit.as<float>();
        CHECK(fit.valid());
    }

    TEST_CASE("the noise enters through the model's G and H, and a nominal outside its limits starts on one") {
        constexpr auto pushed = [](const auto& p) { // the noise is a force
            using T = scalar_of<decltype(p)>;
            return StateSpace<2, 1, 1, T, 1, 1>{.A = {{T{0}, T{1}}, {T{0}, T{0}}}, .B = {{T{0}}, {T{1} / p[0]}}, .C = {{T{1}, T{0}}}, .G = {{T{0}}, {T{1} / p[0]}}, .H = {{T{2}}}};
        };
        const auto res = design::parameter_estimator(pushed, ColVec{2.0}, kTs, design::KalmanNoise{.Q = 4.0, .R = 1e-6}, design::ParameterWalk{.walk = 0.5}, design::ParameterLimits{.lower = 4.0});
        REQUIRE(res.success);
        CHECK(res.x0[2] == 4.0);
        CHECK(res.Q(1, 1) == doctest::Approx(4.0 / 16.0)); // (1/m)²·q at m = 4
        CHECK(res.Q(2, 2) == 0.5);
        CHECK(res.R(0, 0) == doctest::Approx(4e-6));
    }
}
