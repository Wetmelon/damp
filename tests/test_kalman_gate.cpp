// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The recursive filters' reach into their noise at run time (#532, #536): the NIS and the
// log-likelihood of each reading against S = C P Cᵀ + R formed by hand, a χ² gate that leaves a
// rejected reading's estimate and factor bit for bit, set_process_noise, predict(u, dt) on the EKF and
// UKF, step, and a reading whose residual wraps. The error-state filters (#540): the same NIS and gate
// on ErrorStateKalmanFilter, ESKFOrientationFilter, and every update of InsNavigator, and the NIS of
// each on simulated noise against its χ² distribution.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <random>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/fixed_gain_observer.hpp" // IWYU pragma: keep (defines Law<kRes, T>::Recursive)
#include "damp/estimation/innovation_gate.hpp"
#include "damp/estimation/ins_eskf.hpp"
#include "damp/estimation/ins_mechanization.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/kalman_filter.hpp"
#include "damp/estimation/sensor_fusion.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/pattern_matrix.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/model_concepts.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

/// NIS νᵀS⁻¹ν and log det S of a reading, in double, through S's Cholesky factor: the oracle.
struct HandFit {
    double nis{0.0};
    double log_det{0.0};

    [[nodiscard]] double log_likelihood(size_t n) const { return -0.5 * (nis + log_det + (static_cast<double>(n) * std::log(2.0 * 3.14159265358979323846))); }
};

template<size_t NY>
HandFit hand_fit(const Matrix<NY, NY, double>& S, const ColVec<NY, double>& nu) {
    Matrix<NY, NY, double> L{};
    for (size_t j = 0; j < NY; ++j) {
        double d = S(j, j);
        for (size_t k = 0; k < j; ++k) {
            d -= L(j, k) * L(j, k);
        }
        L(j, j) = std::sqrt(d);
        for (size_t i = j + 1; i < NY; ++i) {
            double e = S(i, j);
            for (size_t k = 0; k < j; ++k) {
                e -= L(i, k) * L(j, k);
            }
            L(i, j) = e / L(j, j);
        }
    }
    HandFit            out{};
    ColVec<NY, double> z{};
    for (size_t i = 0; i < NY; ++i) {
        double e = nu[i];
        for (size_t k = 0; k < i; ++k) {
            e -= L(i, k) * z[k];
        }
        z[i] = e / L(i, i);
        out.nis += z[i] * z[i];
        out.log_det += 2.0 * std::log(L(i, i));
    }
    return out;
}

template<size_t R, size_t C, typename T>
Matrix<R, C, double> in_double(const Matrix<R, C, T>& M) {
    return damp::as<double>(M);
}

bool relatively_close(double a, double b, double tol) { return std::abs(a - b) <= tol * std::max(1.0, std::abs(b)); }

template<typename T>
constexpr StateSpace<3, 1, 2, T> three_state_plant() {
    return StateSpace<3, 1, 2, T>{
        .A = Matrix<3, 3, T>{{T{1}, static_cast<T>(0.01), T{0}}, {T{0}, T{1}, static_cast<T>(0.01)}, {T{0}, T{0}, static_cast<T>(0.99)}},
        .B = Matrix<3, 1, T>{{T{0}}, {T{0}}, {static_cast<T>(0.01)}},
        .C = Matrix<2, 3, T>{{T{1}, T{0}, T{0}}, {T{0}, T{1}, T{0}}},
        .D = Matrix<2, 1, T>{},
        .Ts = static_cast<T>(0.01),
    };
}

// Constant velocity on a continuous model, for the EKF and the UKF: ṗ = v, v̇ = u.
template<typename T>
struct Cart {
    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const { return {x[1], u[0]}; }
};

template<typename T>
struct Position {
    constexpr ColVec<1, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return ColVec{x[0]}; }
};

template<typename T>
struct BothStates {
    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return x; }
};

// A heading θ = x[0] read through a wrapping sensor, with and without the residual that wraps back.
template<typename T>
struct Heading {
    constexpr ColVec<1, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return ColVec{wrap_pi(x[0])}; }
    constexpr ColVec<1, T> residual(const ColVec<1, T>& y, const ColVec<1, T>& y_hat) const { return ColVec{wrap_pi(y[0] - y_hat[0])}; }
};
template<typename T>
struct HeadingNoResidual {
    constexpr ColVec<1, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return ColVec{wrap_pi(x[0])}; }
};
// A residual that gives a finite innovation for any reading, as one that wraps may under -ffast-math.
template<typename T>
struct HeadingHidesNaN : Heading<T> {
    constexpr ColVec<1, T> residual(const ColVec<1, T>& y, const ColVec<1, T>& y_hat) const {
        const T apart = y[0] - y_hat[0];
        return ColVec{damp::isfinite(apart) ? wrap_pi(apart) : T{1}};
    }
};
static_assert(ResidualMeasurement<Heading<float>, 1, float>);
static_assert(ResidualMeasurement<HeadingHidesNaN<float>, 1, float>);
static_assert(!ResidualMeasurement<HeadingNoResidual<float>, 1, float>);

template<typename T>
Matrix<2, 2, T> cart_density() {
    return Matrix<2, 2, T>{{static_cast<T>(1e-4), T{0}}, {T{0}, static_cast<T>(0.5)}};
}

template<typename F, typename Q>
concept can_set_noise = requires(F f, Q q) { f.set_process_noise(q); };
template<typename F, typename R>
concept can_set_reading_noise = requires(F f, R r) { f.set_measurement_noise(r); };

template<typename F, typename U, typename S>
concept can_predict_over = requires(F f, U u, S dt) { f.predict(u, dt); };

template<typename F>
bool same_bits(const F& a, const F& b) {
    for (size_t i = 0; i < F::rows(); ++i) {
        for (size_t j = 0; j < F::cols(); ++j) {
            if (!(a(i, j) == b(i, j))) {
                return false;
            }
        }
    }
    return true;
}

/// A nominal state, bit for bit.
template<typename T>
bool same_state(const InsState<T>& a, const InsState<T>& b) {
    bool same = same_bits(a.v, b.v) && same_bits(a.p, b.p) && same_bits(a.b_g, b.b_g) && same_bits(a.b_a, b.b_a);
    for (size_t i = 0; i < 4; ++i) {
        same = same && a.q(i, 0) == b.q(i, 0);
    }
    return same;
}

/// Gaussian noise, the same on every run.
struct Noise {
    std::mt19937                     engine{540};
    std::normal_distribution<double> normal{0.0, 1.0};

    template<typename T>
    Vec3<T> vec3(double sigma) {
        const double a = sigma * normal(engine);
        const double b = sigma * normal(engine);
        const double c = sigma * normal(engine);
        return Vec3<T>{static_cast<T>(a), static_cast<T>(b), static_cast<T>(c)};
    }
};

/// The NIS of many readings of n entries against χ² with n degrees of freedom: its mean n, and 1 % past its 99 % quantile.
struct Consistency {
    double n{1.0};
    double q99{6.63};
    double sum{0.0};
    int    past{0};
    int    count{0};

    void add(double nis) {
        sum += nis;
        past += nis > q99 ? 1 : 0;
        ++count;
    }
    /// The mean within @p sigmas of its own standard deviation √(2n/count), and between 0.3 % and 2 % past the quantile.
    [[nodiscard]] bool holds(double sigmas) const {
        const double tail = static_cast<double>(past) / count;
        return std::abs((sum / count) - n) <= sigmas * std::sqrt(2.0 * n / count) && tail > 0.003 && tail < 0.02;
    }
};

template<typename T>
constexpr InsNavigator<T> settled_navigator() {
    return InsNavigator<T>{design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2, .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3, .position_std = 0.5, .initial_attitude_std = 0.05, .initial_velocity_std = 0.1, .initial_position_std = 0.5})};
}

/// A reading of the first and the third of six error states.
inline constexpr auto kTwoOfSix = SparsityPattern<2, 6>{}.values(0, 0, 1, 1).values(1, 2, 1, 1);

template<typename T>
Matrix<6, 6, T> full_covariance() {
    Matrix<6, 6, T> L{};
    for (size_t i = 0; i < 6; ++i) {
        L(i, i) = static_cast<T>(0.5 + (0.1 * static_cast<double>(i)));
        for (size_t j = 0; j < i; ++j) {
            L(i, j) = static_cast<T>(0.07 * static_cast<double>(i + 1) - (0.05 * static_cast<double>(j)));
        }
    }
    return Matrix<6, 6, T>(L * L.transpose());
}

} // namespace

TEST_SUITE("Kalman filter NIS, gate, and noise") {
    TEST_CASE_TEMPLATE("KalmanFilter: the NIS and the log-likelihood are those of S = C P Cᵀ + R, a full R and a second reading", T, float, double) {
        const auto            sys = three_state_plant<T>();
        const Matrix<3, 3, T> P0{{T{2}, static_cast<T>(0.3), T{0}}, {static_cast<T>(0.3), T{1}, static_cast<T>(0.1)}, {T{0}, static_cast<T>(0.1), static_cast<T>(0.5)}};
        const Matrix<2, 2, T> R{{static_cast<T>(0.04), static_cast<T>(0.01)}, {static_cast<T>(0.01), static_cast<T>(0.09)}};
        KalmanFilter          kf{sys, {.Q = Matrix<3, 3, T>::identity() * static_cast<T>(1e-4), .R = R}, design::InitialCovariance{.P0 = P0}};
        CHECK(kf.nis() == T{0});
        CHECK(kf.log_likelihood() == T{0});
        const double tol = std::is_same_v<T, float> ? 1e-4 : 1e-11;

        // the model's own reading
        const ColVec<2, T>         y{static_cast<T>(0.7), static_cast<T>(-0.4)};
        const Matrix<2, 2, double> S = (in_double(sys.C) * in_double(kf.covariance()) * in_double(sys.C).transpose()) + in_double(R);
        const HandFit              own = hand_fit<2>(S, ColVec<2, double>(damp::as<double>(y) - (in_double(sys.C) * damp::as<double>(kf.state()))));
        kf.update(y);
        REQUIRE(kf.last_status() == UpdateStatus::ok);
        CHECK(relatively_close(static_cast<double>(kf.nis()), own.nis, tol));
        CHECK(relatively_close(static_cast<double>(kf.log_likelihood()), own.log_likelihood(2), tol));

        // a scalar reading with a C of its own, after a predict
        kf.predict(ColVec<1, T>{T{1}});
        const Matrix<1, 3, T> C2{{T{1}, T{1}, T{1}}};
        const ColVec<1, T>    y2{static_cast<T>(0.5)};
        const Matrix<1, 1, T> R2{{static_cast<T>(0.25)}};
        const HandFit         second = hand_fit<1>(
            Matrix<1, 1, double>((in_double(C2) * in_double(kf.covariance()) * in_double(C2).transpose()) + in_double(R2)),
            ColVec<1, double>(damp::as<double>(y2) - (in_double(C2) * damp::as<double>(kf.state())))
        );
        kf.update(y2, C2, R2);
        CHECK(relatively_close(static_cast<double>(kf.nis()), second.nis, tol));
        CHECK(relatively_close(static_cast<double>(kf.log_likelihood()), second.log_likelihood(1), tol));

        kf.reset();
        CHECK(kf.nis() == T{0});
    }

    TEST_CASE_TEMPLATE("a perfect row (R singular) adds ν²/(c P cᵀ) to the NIS", T, float, double) {
        const auto            sys = three_state_plant<T>();
        KalmanFilter          kf{sys, {.Q = Matrix<3, 3, T>::identity() * static_cast<T>(1e-4), .R = Matrix<2, 2, T>::identity()}};
        const Matrix<1, 3, T> C{{T{1}, T{0}, T{0}}};
        kf.update(ColVec<1, T>{T{2}}, C, Matrix<1, 1, T>{});
        REQUIRE(kf.last_status() == UpdateStatus::ok);
        CHECK(within_ulps(kf.nis(), T{4}, T{64})); // P = I: ν²/1
    }

    TEST_CASE_TEMPLATE("a gate rejects a reading past it, leaving the estimate and the factor bit for bit, and takes one inside it as the update without a gate", T, float, double) {
        const auto   sys = three_state_plant<T>();
        const auto   noise = design::KalmanNoise<3, 2, T>{.Q = Matrix<3, 3, T>::identity() * static_cast<T>(1e-4), .R = Matrix<2, 2, T>::identity() * static_cast<T>(0.01)};
        KalmanFilter gated{sys, noise};
        KalmanFilter plain{sys, noise};
        gated.predict(ColVec<1, T>{T{1}});
        plain.predict(ColVec<1, T>{T{1}});

        // a glitch: 20 σ off
        const auto x_before = gated.state();
        const auto S_before = gated.covariance_factor();
        gated.update(ColVec<2, T>{T{20}, T{0}}, design::InnovationGate<T>{.max_nis = static_cast<T>(9.21)});
        CHECK(gated.last_status() == UpdateStatus::rejected);
        CHECK(same_bits(gated.state(), x_before));
        CHECK(same_bits(gated.covariance_factor(), S_before));
        CHECK(gated.nis() > T{100});                                                           // the NIS that failed
        CHECK(within_ulps(gated.innovation()[0], T{20} - (sys.C * x_before)[0], T{4}, T{20})); // and its innovation

        // a good reading: the update without a gate, to a few ulps
        const ColVec<2, T> y{static_cast<T>(0.05), static_cast<T>(-0.02)};
        gated.update(y, {.max_nis = static_cast<T>(9.21)});
        plain.update(y);
        REQUIRE(gated.last_status() == UpdateStatus::ok);
        for (size_t i = 0; i < 3; ++i) {
            CHECK(within_ulps(gated.state()[i], plain.state()[i], T{16}, T{1}));
            for (size_t j = 0; j < 3; ++j) {
                CHECK(within_ulps(gated.covariance_factor()(i, j), plain.covariance_factor()(i, j), T{16}, T{1}));
            }
        }
        CHECK(within_ulps(gated.nis(), plain.nis(), T{16}));

        // step(y, u, gate) is predict and the gated update
        auto stepped = gated;
        stepped.step(ColVec<2, T>{T{20}, T{0}}, ColVec<1, T>{T{1}}, {.max_nis = static_cast<T>(9.21)});
        auto predicted = gated;
        predicted.predict(ColVec<1, T>{T{1}});
        CHECK(stepped.last_status() == UpdateStatus::rejected);
        CHECK(within_ulps(stepped.state(), predicted.state(), T{4}, T{1})); // the prediction stands

        // every form takes a gate: C dense, C with D, and the gate refuses a threshold that is not finite and positive
        const Matrix<1, 3, T> C{{T{1}, T{0}, T{0}}};
        gated.update(ColVec<1, T>{T{30}}, C, Matrix<1, 1, T>{{static_cast<T>(0.01)}}, {.max_nis = static_cast<T>(6.63)});
        CHECK(gated.last_status() == UpdateStatus::rejected);
        gated.update(ColVec<1, T>{T{30}}, C, Matrix<1, 1, T>{}, Matrix<1, 1, T>{{static_cast<T>(0.01)}}, {.max_nis = static_cast<T>(6.63)});
        CHECK(gated.last_status() == UpdateStatus::rejected);
        const auto x_kept = gated.state();
        gated.update(y, {.max_nis = runtime_nan<T>()});
        CHECK(gated.last_status() == UpdateStatus::refused);
        gated.update(y, {.max_nis = T{0}});
        CHECK(gated.last_status() == UpdateStatus::refused);
        CHECK(same_bits(gated.state(), x_kept));
    }

    TEST_CASE_TEMPLATE("set_process_noise: the filter built with the new Q, and a Q that is not a covariance refused with nothing changed", T, float, double) {
        const auto   sys = three_state_plant<T>();
        const auto   R = Matrix<2, 2, T>::identity() * static_cast<T>(0.01);
        const auto   Q1 = Matrix<3, 3, T>::identity() * static_cast<T>(1e-4);
        const auto   Q2 = Matrix<3, 3, T>::identity() * static_cast<T>(3e-2);
        KalmanFilter moved{sys, {.Q = Q1, .R = R}};
        KalmanFilter built{sys, {.Q = Q2, .R = R}};
        CHECK(moved.set_process_noise(Q2));
        CHECK(same_bits(moved.process_noise(), Q2));
        for (int k = 0; k < 5; ++k) {
            moved.step(ColVec<2, T>{static_cast<T>(0.1 * k), T{0}}, ColVec<1, T>{T{1}});
            built.step(ColVec<2, T>{static_cast<T>(0.1 * k), T{0}}, ColVec<1, T>{T{1}});
        }
        CHECK(same_bits(moved.covariance_factor(), built.covariance_factor()));

        Matrix<3, 3, T> indefinite = Q2;
        indefinite(1, 1) = T{-1};
        Matrix<3, 3, T> nan_q = Q2;
        nan_q(2, 2) = runtime_nan<T>();
        CHECK_FALSE(moved.set_process_noise(indefinite));
        CHECK_FALSE(moved.set_process_noise(nan_q));
        Matrix<3, 3, T> lopsided = Q2; // above the diagonal, where the factorization does not read
        lopsided(0, 1) = T{5};
        Matrix<3, 3, T> nan_above = Q2;
        nan_above(0, 2) = runtime_nan<T>();
        CHECK_FALSE(moved.set_process_noise(lopsided));
        CHECK_FALSE(moved.set_process_noise(nan_above));
        CHECK(same_bits(moved.process_noise(), Q2));
        moved.predict(ColVec<1, T>{T{1}});
        built.predict(ColVec<1, T>{T{1}});
        CHECK(same_bits(moved.covariance_factor(), built.covariance_factor()));
    }

    TEST_CASE_TEMPLATE("set_measurement_noise: the filter built with the new R, and an R that is not a covariance refused with nothing changed", T, float, double) {
        const auto sys = three_state_plant<T>();
        const auto Q = Matrix<3, 3, T>::identity() * static_cast<T>(1e-4);
        const auto R1 = Matrix<2, 2, T>::identity() * static_cast<T>(0.01);
        const auto R2 = Matrix<2, 2, T>{{static_cast<T>(0.3), static_cast<T>(0.1)}, {static_cast<T>(0.1), static_cast<T>(0.2)}};

        KalmanFilter moved{sys, {.Q = Q, .R = R1}};
        KalmanFilter built{sys, {.Q = Q, .R = R2}};
        CHECK(moved.set_measurement_noise(R2));
        CHECK(same_bits(moved.measurement_noise(), R2));
        const auto run = [&] {
            for (int k = 0; k < 5; ++k) {
                moved.step(ColVec<2, T>{static_cast<T>(0.1 * k), T{0}}, ColVec<1, T>{T{1}});
                built.step(ColVec<2, T>{static_cast<T>(0.1 * k), T{0}}, ColVec<1, T>{T{1}});
            }
            CHECK(same_bits(moved.state(), built.state()));
            CHECK(same_bits(moved.covariance_factor(), built.covariance_factor()));
        };
        run();

        Matrix<2, 2, T> indefinite = R2;
        indefinite(1, 1) = T{-1};
        Matrix<2, 2, T> nan_r = R2;
        nan_r(0, 0) = runtime_nan<T>();
        Matrix<2, 2, T> lopsided = R2;
        lopsided(0, 1) = T{5};
        CHECK_FALSE(moved.set_measurement_noise(indefinite));
        CHECK_FALSE(moved.set_measurement_noise(nan_r));
        CHECK_FALSE(moved.set_measurement_noise(lopsided));
        CHECK(same_bits(moved.measurement_noise(), R2));
        run();
    }

    TEST_CASE_TEMPLATE("a filter built from its model takes its start as options, in any order and each alone, and refuses one that is not a start", T, float, double) {
        const ColVec<2, T>    x0{T{1}, T{-2}};
        const Matrix<2, 2, T> P0{{T{4}, T{1}}, {T{1}, T{2}}};
        const Matrix<2, 2, T> I = Matrix<2, 2, T>::identity();
        const auto            check = [&](const auto& build) {
            const design::InitialEstimate   from{x0};
            const design::InitialCovariance spread{.P0 = P0};
            const auto                      both = build(from, spread);
            const auto                      swapped = build(spread, from);
            CHECK(both.state() == x0);
            CHECK(same_bits(both.covariance_factor(), swapped.covariance_factor()));
            CHECK(swapped.state() == x0);
            CHECK(build(from).state() == x0);
            CHECK(build(from).covariance() == I);
            CHECK(build(spread).state() == ColVec<2, T>{});
            CHECK(same_bits(build(spread).covariance_factor(), both.covariance_factor()));
            CHECK(build().state() == ColVec<2, T>{});
            CHECK(build().covariance() == I);

            // in another scalar than the model's, converted as a design converts it
            const auto listed = build(design::InitialEstimate{1.0, -2.0}, design::InitialCovariance{.P0 = Matrix{{4.0, 1.0}, {1.0, 2.0}}});
            CHECK(listed.state() == x0);
            CHECK(same_bits(listed.covariance_factor(), both.covariance_factor()));

            // x0 not finite: not valid, as with a P0 that is not a covariance, until a restart that gives both
            auto unsure = build(design::InitialEstimate{T{1}, runtime_nan<T>()}, spread);
            CHECK_FALSE(unsure.valid());
            unsure.reset();
            CHECK_FALSE(unsure.valid());
            CHECK_FALSE(unsure.reset(x0));
            CHECK(unsure.reset(x0, P0));
            CHECK(unsure.valid());
            CHECK_FALSE(build(design::InitialCovariance{.P0 = Matrix<2, 2, T>(P0 * T{-1})}).valid());
        };
        const T Ts = static_cast<T>(0.01);
        SUBCASE("ExtendedKalmanFilter") {
            check([&](const auto&... opts) { return ExtendedKalmanFilter{Cart<T>{}, Ts, {.Q = cart_density<T>()}, opts...}; });
        }
        SUBCASE("UnscentedKalmanFilter") {
            check([&](const auto&... opts) { return UnscentedKalmanFilter{Cart<T>{}, Ts, {.Q = cart_density<T>()}, opts...}; });
        }
        SUBCASE("KalmanFilter") {
            const StateSpace sys{.A = Matrix{{T{1}, Ts}, {T{0}, T{1}}}, .B = Matrix{{T{0}}, {Ts}}, .C = Matrix{{T{1}, T{0}}}, .Ts = Ts};
            check([&](const auto&... opts) { return KalmanFilter{sys, {.Q = cart_density<T>(), .R = T{1}}, opts...}; });
        }
    }

    TEST_CASE("set_process_noise and set_measurement_noise do not compile on Law<kRes, T>::Recursive, whose noise is a constant of the type") {
        static constexpr auto kRes = design::kalman(three_state_plant<double>(), design::KalmanNoise{.Q = Matrix<3, 3>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 0.01});
        using Constant = Law<kRes, float>::Recursive;
        static_assert(!can_set_noise<Constant, Matrix<3, 3, float>>);
        static_assert(!can_set_reading_noise<Constant, Matrix<2, 2, float>>);
        static_assert(can_set_reading_noise<KalmanFilter<ObserverShape{.nx = 3, .nu = 1, .ny = 2}, float>, Matrix<2, 2, float>>);
        static_assert(can_set_noise<KalmanFilter<ObserverShape{.nx = 3, .nu = 1, .ny = 2}, float>, Matrix<3, 3, float>>);
        Constant law;
        law.update(ColVec{0.1F, 0.0F}, {.max_nis = 9.21F}); // the gate on the constant store
        CHECK(law.last_status() == UpdateStatus::ok);
        CHECK(law.nis() > 0.0F);
    }

    TEST_CASE_TEMPLATE("EKF and UKF: the NIS and the log-likelihood of a linear reading are those of C P Cᵀ + R", T, float, double) {
        const T               Ts = static_cast<T>(0.01);
        const Matrix<2, 2, T> P0{{T{1}, static_cast<T>(0.2)}, {static_cast<T>(0.2), static_cast<T>(0.5)}};
        const Matrix<2, 2, T> R{{static_cast<T>(0.04), static_cast<T>(0.01)}, {static_cast<T>(0.01), static_cast<T>(0.09)}};
        ExtendedKalmanFilter  ekf{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialCovariance{.P0 = P0}};
        UnscentedKalmanFilter ukf{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialCovariance{.P0 = P0}};
        ekf.predict(ColVec<1, T>{T{1}});
        ukf.predict(ColVec<1, T>{T{1}});
        const ColVec<2, T> y{static_cast<T>(0.3), static_cast<T>(-0.2)};
        const double       tol = std::is_same_v<T, float> ? 1e-4 : 1e-9;
        const HandFit      e = hand_fit<2>(Matrix<2, 2, double>(in_double(ekf.covariance()) + in_double(R)), ColVec<2, double>(damp::as<double>((y - ekf.state()))));
        const HandFit      u = hand_fit<2>(Matrix<2, 2, double>(in_double(ukf.covariance()) + in_double(R)), ColVec<2, double>(damp::as<double>((y - ukf.state()))));
        ekf.update(BothStates<T>{}, y, R);
        ukf.update(BothStates<T>{}, y, R);
        CHECK(relatively_close(static_cast<double>(ekf.nis()), e.nis, tol));
        CHECK(relatively_close(static_cast<double>(ekf.log_likelihood()), e.log_likelihood(2), tol));
        CHECK(relatively_close(static_cast<double>(ukf.nis()), u.nis, tol));
        CHECK(relatively_close(static_cast<double>(ukf.log_likelihood()), u.log_likelihood(2), tol));
    }

    TEST_CASE_TEMPLATE("EKF and UKF: a gate rejects a glitch bit for bit and takes a good reading", T, float, double) {
        const T               Ts = static_cast<T>(0.01);
        const Matrix<1, 1, T> R{{static_cast<T>(1e-4)}};
        ExtendedKalmanFilter  ekf{Cart<T>{}, Ts, {.Q = cart_density<T>()}};
        UnscentedKalmanFilter ukf{Cart<T>{}, Ts, {.Q = cart_density<T>()}};
        const auto            ex = ekf.state();
        const auto            ES = ekf.covariance_factor();
        const auto            ux = ukf.state();
        const auto            US = ukf.covariance_factor();
        ekf.update(Position<T>{}, ColVec<1, T>{T{50}}, R, {.max_nis = static_cast<T>(6.63)});
        ukf.update(Position<T>{}, ColVec<1, T>{T{50}}, R, {.max_nis = static_cast<T>(6.63)});
        CHECK(ekf.last_status() == UpdateStatus::rejected);
        CHECK(ukf.last_status() == UpdateStatus::rejected);
        CHECK(same_bits(ekf.state(), ex));
        CHECK(same_bits(ekf.covariance_factor(), ES));
        CHECK(same_bits(ukf.state(), ux));
        CHECK(same_bits(ukf.covariance_factor(), US));
        CHECK(within_ulps(ekf.nis(), T{2500} / (T{1} + static_cast<T>(1e-4)), T{64})); // P = I
        ekf.update(Position<T>{}, ColVec<1, T>{static_cast<T>(0.5)}, R, {.max_nis = static_cast<T>(6.63)});
        ukf.update(Position<T>{}, ColVec<1, T>{static_cast<T>(0.5)}, R, {.max_nis = static_cast<T>(6.63)});
        CHECK(ekf.last_status() == UpdateStatus::ok);
        CHECK(ukf.last_status() == UpdateStatus::ok);
    }

    TEST_CASE_TEMPLATE("predict(u, dt) is predict(u) of the filter built at Ts = dt, and a dt that is not finite and positive changes nothing", T, float, double) {
        const T               Ts = static_cast<T>(0.01);
        const T               dt = static_cast<T>(0.0037);
        const Matrix<2, 2, T> P0{{T{1}, static_cast<T>(0.2)}, {static_cast<T>(0.2), static_cast<T>(0.5)}};
        ExtendedKalmanFilter  ekf{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialEstimate{T{1}, T{2}}, design::InitialCovariance{.P0 = P0}};
        ExtendedKalmanFilter  ekf_dt{Cart<T>{}, dt, {.Q = cart_density<T>()}, design::InitialEstimate{T{1}, T{2}}, design::InitialCovariance{.P0 = P0}};
        UnscentedKalmanFilter ukf{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialEstimate{T{1}, T{2}}, design::InitialCovariance{.P0 = P0}};
        UnscentedKalmanFilter ukf_dt{Cart<T>{}, dt, {.Q = cart_density<T>()}, design::InitialEstimate{T{1}, T{2}}, design::InitialCovariance{.P0 = P0}};
        ekf.predict(ColVec<1, T>{T{3}}, dt);
        ekf_dt.predict(ColVec<1, T>{T{3}});
        ukf.predict(ColVec<1, T>{T{3}}, dt);
        ukf_dt.predict(ColVec<1, T>{T{3}});
        for (size_t i = 0; i < 2; ++i) {
            CHECK(within_ulps(ekf.state()[i], ekf_dt.state()[i], T{8}, T{1}));
            CHECK(within_ulps(ukf.state()[i], ukf_dt.state()[i], T{8}, T{1}));
            for (size_t j = 0; j < 2; ++j) {
                CHECK(within_ulps(ekf.covariance()(i, j), ekf_dt.covariance()(i, j), T{16}, T{1}));
                CHECK(within_ulps(ukf.covariance()(i, j), ukf_dt.covariance()(i, j), T{16}, T{1}));
            }
        }
        const auto ex = ekf.state();
        const auto ES = ekf.covariance_factor();
        const auto ux = ukf.state();
        const auto US = ukf.covariance_factor();
        for (const T bad : {T{0}, T{-1}, runtime_nan<T>()}) {
            ekf.predict(ColVec<1, T>{T{3}}, bad);
            ukf.predict(ColVec<1, T>{T{3}}, bad);
        }
        CHECK(same_bits(ekf.state(), ex));
        CHECK(same_bits(ekf.covariance_factor(), ES));
        CHECK(same_bits(ukf.state(), ux));
        CHECK(same_bits(ukf.covariance_factor(), US));
        CHECK(ekf.valid());
        CHECK(ukf.valid());
    }

    TEST_CASE("predict(u, dt) does not compile on a discrete model, whose step is its own") {
        constexpr auto step = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x[0] + (0.01F * x[1]), x[1] + (0.01F * u[0])}; };
        using Ekf = ExtendedKalmanFilter<DiscreteModel<std::remove_cvref_t<decltype(step)>>>;
        using Ukf = UnscentedKalmanFilter<DiscreteModel<std::remove_cvref_t<decltype(step)>>>;
        static_assert(!can_predict_over<Ekf, ColVec<1, float>, float>);
        static_assert(!can_predict_over<Ukf, ColVec<1, float>, float>);
        static_assert(can_predict_over<ExtendedKalmanFilter<Cart<float>>, ColVec<1, float>, float>);

        // set_process_noise on a discrete model takes a covariance per step, as its constructor does
        const Matrix<2, 2, float> Q1{{1e-6F, 0.0F}, {0.0F, 1e-4F}};
        const Matrix<2, 2, float> Q2{{4e-6F, 0.0F}, {0.0F, 1e-3F}};
        Ekf                       moved{DiscreteModel{step, 0.01F}, {.Q = Q1}};
        Ekf                       built{DiscreteModel{step, 0.01F}, {.Q = Q2}};
        Ukf                       umoved{DiscreteModel{step, 0.01F}, {.Q = Q1}};
        Ukf                       ubuilt{DiscreteModel{step, 0.01F}, {.Q = Q2}};
        CHECK(moved.set_process_noise(Q2));
        CHECK(umoved.set_process_noise(Q2));
        moved.predict(ColVec{1.0F});
        built.predict(ColVec{1.0F});
        umoved.predict(ColVec{1.0F});
        ubuilt.predict(ColVec{1.0F});
        CHECK(within_ulps(moved.covariance_factor(), built.covariance_factor()));
        CHECK(within_ulps(umoved.covariance_factor(), ubuilt.covariance_factor()));
    }

    TEST_CASE_TEMPLATE("EKF and UKF set_process_noise: the filter built with the density, and one that is not a covariance refused", T, float, double) {
        const T               Ts = static_cast<T>(0.01);
        const Matrix<2, 2, T> Q2 = cart_density<T>() * T{4};
        ExtendedKalmanFilter  ekf{Cart<T>{}, Ts, {.Q = cart_density<T>()}};
        ExtendedKalmanFilter  ekf2{Cart<T>{}, Ts, {.Q = Q2}};
        UnscentedKalmanFilter ukf{Cart<T>{}, Ts, {.Q = cart_density<T>()}};
        UnscentedKalmanFilter ukf2{Cart<T>{}, Ts, {.Q = Q2}};
        CHECK(ekf.set_process_noise(Q2));
        CHECK(ukf.set_process_noise(Q2));
        Matrix<2, 2, T> bad = Q2;
        bad(0, 0) = runtime_nan<T>();
        CHECK_FALSE(ekf.set_process_noise(bad));
        CHECK_FALSE(ukf.set_process_noise(Matrix<2, 2, T>{{T{1}, T{2}}, {T{2}, T{1}}})); // indefinite
        CHECK(same_bits(ekf.process_noise(), Q2));
        CHECK(same_bits(ukf.process_noise(), Q2));
        ekf.predict(ColVec<1, T>{T{1}});
        ekf2.predict(ColVec<1, T>{T{1}});
        ukf.predict(ColVec<1, T>{T{1}});
        ukf2.predict(ColVec<1, T>{T{1}});
        CHECK(same_bits(ekf.covariance_factor(), ekf2.covariance_factor()));
        CHECK(same_bits(ukf.covariance_factor(), ukf2.covariance_factor()));
    }

    TEST_CASE_TEMPLATE("step(h, y, R, u) is predict(u) and update(h, y, R), and step(h, y, R, u, dt) predict(u, dt)", T, float, double) {
        const T               Ts = static_cast<T>(0.01);
        const Matrix<1, 1, T> R{{static_cast<T>(1e-2)}};
        ExtendedKalmanFilter  a{Cart<T>{}, Ts, {.Q = cart_density<T>()}};
        ExtendedKalmanFilter  b{Cart<T>{}, Ts, {.Q = cart_density<T>()}};
        UnscentedKalmanFilter c{Cart<T>{}, Ts, {.Q = cart_density<T>()}};
        UnscentedKalmanFilter d{Cart<T>{}, Ts, {.Q = cart_density<T>()}};
        for (int k = 0; k < 4; ++k) {
            const ColVec<1, T> y{static_cast<T>(0.1 * k)};
            const ColVec<1, T> u{T{1}};
            const auto&        xa = a.step(Position<T>{}, y, R, u);
            b.predict(u);
            b.update(Position<T>{}, y, R);
            CHECK(same_bits(xa, b.state()));
            const auto& xc = c.step(Position<T>{}, y, R, u, static_cast<T>(0.02));
            d.predict(u, static_cast<T>(0.02));
            d.update(Position<T>{}, y, R);
            CHECK(same_bits(xc, d.state()));
        }
    }

    TEST_CASE_TEMPLATE("a heading near ±π: the residual hook updates as the unwrapped reading does, in the EKF and across the UKF's straddling sigma points", T, float, double) {
        // θ just short of π, its reading just past it, wrapped to near −π
        const T               Ts = static_cast<T>(0.01);
        const T               pi = static_cast<T>(3.14159265358979323846);
        const ColVec<2, T>    x0{pi - static_cast<T>(0.02), T{0}};
        const Matrix<2, 2, T> P0{{static_cast<T>(0.01), T{0}}, {T{0}, static_cast<T>(0.01)}}; // σ = 0.1: the sigma points straddle π
        const Matrix<1, 1, T> R{{static_cast<T>(1e-3)}};
        const T               y_true = pi + static_cast<T>(0.01);
        const ColVec<1, T>    y_wrapped{y_true - (T{2} * pi)};
        const ColVec<1, T>    y_unwrapped{y_true};
        const T               tol = std::is_same_v<T, float> ? static_cast<T>(1e-5) : static_cast<T>(1e-12);

        ExtendedKalmanFilter hooked{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        ExtendedKalmanFilter linear{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        ExtendedKalmanFilter naive{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        hooked.update(Heading<T>{}, y_wrapped, R);
        linear.update(Position<T>{}, y_unwrapped, R);
        naive.update(HeadingNoResidual<T>{}, y_wrapped, R);
        CHECK(std::abs(hooked.state()[0] - linear.state()[0]) <= tol);
        CHECK(hooked.state()[0] > x0[0]);       // toward π, the short way
        CHECK(naive.state()[0] < x0[0] - T{1}); // without the hook: pulled 2π the wrong way

        UnscentedKalmanFilter uhooked{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        UnscentedKalmanFilter ulinear{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        uhooked.update(Heading<T>{}, y_wrapped, R);
        ulinear.update(Position<T>{}, y_unwrapped, R);
        REQUIRE(uhooked.last_status() == UpdateStatus::ok);
        CHECK(std::abs(uhooked.state()[0] - ulinear.state()[0]) <= tol);
        CHECK(std::abs(uhooked.covariance()(0, 0) - ulinear.covariance()(0, 0)) <= tol);
        CHECK(std::abs(uhooked.nis() - ulinear.nis()) <= tol * T{100});
    }

    TEST_CASE_TEMPLATE("EKF and UKF: step with a gate is predict(u) and update(h, y, R, gate), and a rejected reading leaves the prediction", T, float, double) {
        const T                         Ts = static_cast<T>(0.01);
        const Matrix<1, 1, T>           R{{static_cast<T>(1e-2)}};
        const ColVec<1, T>              u{T{1}};
        const design::InnovationGate<T> gate{.max_nis = static_cast<T>(6.63)};
        const auto                      check = [&](auto stepped, auto split) {
            CHECK(same_bits(stepped.step(Position<T>{}, ColVec<1, T>{static_cast<T>(0.1)}, R, u, gate), [&] { split.predict(u); split.update(Position<T>{}, ColVec<1, T>{static_cast<T>(0.1)}, R, gate); return split.state(); }()));
            CHECK(stepped.last_status() == UpdateStatus::ok);
            // a glitch: the prediction stands
            split.predict(u);
            stepped.step(Position<T>{}, ColVec<1, T>{T{50}}, R, u, {.max_nis = static_cast<T>(6.63)});
            CHECK(stepped.last_status() == UpdateStatus::rejected);
            CHECK(same_bits(stepped.state(), split.state()));
            CHECK(same_bits(stepped.covariance_factor(), split.covariance_factor()));
            // over a dt of its own
            split.predict(u, static_cast<T>(0.02));
            stepped.step(Position<T>{}, ColVec<1, T>{T{50}}, R, u, static_cast<T>(0.02), {.max_nis = static_cast<T>(6.63)});
            CHECK(stepped.last_status() == UpdateStatus::rejected);
            CHECK(same_bits(stepped.state(), split.state()));
            stepped.step(Position<T>{}, ColVec<1, T>{T{0}}, R, u, {.max_nis = runtime_nan<T>()});
            CHECK(stepped.last_status() == UpdateStatus::refused);
        };
        const ExtendedKalmanFilter  ekf{Cart<T>{}, Ts, {.Q = cart_density<T>()}};
        const UnscentedKalmanFilter ukf{Cart<T>{}, Ts, {.Q = cart_density<T>()}};
        check(ekf, ekf);
        check(ukf, ukf);
    }

    TEST_CASE_TEMPLATE("ErrorStateKalmanFilter: the NIS and the log-likelihood are those of S = H P Hᵀ + R, H dense and on its pattern, on a correction not yet injected too", T, float, double) {
        const Matrix<6, 6, T>       P0 = full_covariance<T>();
        const Matrix<2, 2, T>       R{{static_cast<T>(0.04), static_cast<T>(0.01)}, {static_cast<T>(0.01), static_cast<T>(0.09)}};
        PatternMatrix<kTwoOfSix, T> Hp{};
        mat::at<0, 0>(Hp) = static_cast<T>(1.5);
        mat::at<1, 2>(Hp) = static_cast<T>(-0.7);
        const Matrix<2, 6, T> H = Hp.dense();
        const double          tol = std::is_same_v<T, float> ? 2e-4 : 1e-11;

        const auto check = [&](const auto& jacobian) {
            ErrorStateKalmanFilter<6, T> eskf{{.Q = Matrix<6, 6, T>::identity() * static_cast<T>(1e-3)}, design::InitialCovariance{.P0 = P0}};
            CHECK(eskf.nis() == T{0});
            CHECK(eskf.log_likelihood() == T{0});
            // the second reading stacks on the first's correction, which is not injected
            for (const auto& y : {ColVec<2, T>{static_cast<T>(0.7), static_cast<T>(-0.4)}, ColVec<2, T>{static_cast<T>(-0.2), static_cast<T>(0.3)}}) {
                const Matrix<2, 2, double> S = (in_double(H) * in_double(eskf.covariance()) * in_double(H).transpose()) + in_double(R);
                const HandFit              hand = hand_fit<2>(S, ColVec<2, double>(damp::as<double>(y) - (in_double(H) * damp::as<double>(eskf.error_state()))));
                eskf.update_innovation(y, jacobian, R);
                REQUIRE(eskf.last_status() == UpdateStatus::ok);
                CHECK(relatively_close(static_cast<double>(eskf.nis()), hand.nis, tol));
                CHECK(relatively_close(static_cast<double>(eskf.log_likelihood()), hand.log_likelihood(2), tol));
            }
            const ErrorStateKalmanFilter<6, double> converted{eskf};
            CHECK(relatively_close(converted.nis(), static_cast<double>(eskf.nis()), 1e-6));
            CHECK(relatively_close(converted.log_likelihood(), static_cast<double>(eskf.log_likelihood()), 1e-6));
            eskf.reset();
            CHECK(eskf.nis() == T{0});
            CHECK(eskf.log_likelihood() == T{0});
        };
        check(H);
        check(Hp);
    }

    TEST_CASE_TEMPLATE("ErrorStateKalmanFilter: a gate rejects an outlier bit for bit, takes a good reading as the update without one, and refuses a threshold that is not finite and positive", T, float, double) {
        const Matrix<2, 2, T>       R = Matrix<2, 2, T>::identity() * static_cast<T>(0.01);
        PatternMatrix<kTwoOfSix, T> Hp{};
        mat::at<0, 0>(Hp) = T{1};
        mat::at<1, 2>(Hp) = T{1};
        const design::InnovationGate<T> gate{.max_nis = static_cast<T>(9.21)};
        const auto                      check = [&](const auto& H) {
            ErrorStateKalmanFilter<6, T> gated{{.Q = Matrix<6, 6, T>::identity()}, design::InitialCovariance{.P0 = full_covariance<T>()}};
            ErrorStateKalmanFilter<6, T> plain = gated;
            const ColVec<2, T>           good{static_cast<T>(0.1), static_cast<T>(-0.2)};
            gated.update_innovation(good, H, R, gate);
            plain.update_innovation(good, H, R);
            REQUIRE(gated.last_status() == UpdateStatus::ok);
            CHECK(within_ulps(gated.covariance(), plain.covariance(), T{16}));
            CHECK(within_ulps(gated.nis(), plain.nis(), T{32}));
            for (size_t i = 0; i < 6; ++i) {
                CHECK(within_ulps(gated.error_state()[i], plain.error_state()[i], T{16}, T{1}));
            }

            const auto dx = gated.error_state();
            const auto P = gated.covariance();
            gated.update_innovation(ColVec<2, T>{T{30}, T{0}}, H, R, {.max_nis = static_cast<T>(9.21)});
            CHECK(gated.last_status() == UpdateStatus::rejected);
            CHECK(gated.nis() > T{100}); // the NIS that failed
            const T failed = gated.nis();
            for (const T bad : {runtime_nan<T>(), damp::test::runtime_inf<T>(), T{0}, T{-1}}) {
                gated.update_innovation(good, H, R, {.max_nis = bad});
                CHECK(gated.last_status() == UpdateStatus::refused);
            }
            gated.update_innovation(ColVec<2, T>{runtime_nan<T>(), T{0}}, H, R, gate);
            CHECK(gated.last_status() == UpdateStatus::refused);
            CHECK(gated.nis() == failed); // a refused reading leaves the last one's
            CHECK(same_bits(gated.error_state(), dx));
            CHECK(same_bits(gated.covariance(), P));
        };
        check(Hp.dense());
        check(Hp);
    }

    TEST_CASE_TEMPLATE("ErrorStateKalmanFilter: the NIS on simulated noise is χ² with the reading's size", T, float, double) {
        // The error of a position, a velocity, and a sensor bias, with the noise the predict integrates (half of
        // Qc dt before the transition, half after), read as a position off by the bias and a velocity.
        const double                 dt = 0.05;
        const double                 half[3] = {0.0, std::sqrt(0.5 * 0.2 * dt), std::sqrt(0.5 * 0.01 * dt)};
        const Matrix<3, 3, T>        F{{T{1}, static_cast<T>(dt), T{0}}, {T{0}, T{1}, T{0}}, {T{0}, T{0}, T{1}}};
        const Matrix<2, 3, T>        H{{T{1}, T{0}, T{1}}, {T{0}, T{1}, T{0}}};
        const Matrix<2, 2, T>        R{{static_cast<T>(0.09), T{0}}, {T{0}, static_cast<T>(0.04)}};
        ErrorStateKalmanFilter<3, T> eskf{{.Q = Matrix<3, 3, T>{{T{0}, T{0}, T{0}}, {T{0}, static_cast<T>(0.2), T{0}}, {T{0}, T{0}, static_cast<T>(0.01)}}}};
        Noise                        noise;
        double                       e[3] = {noise.normal(noise.engine), noise.normal(noise.engine), noise.normal(noise.engine)}; // P0 = I
        const auto                   walk = [&] { for (size_t i = 0; i < 3; ++i) { e[i] += half[i] * noise.normal(noise.engine); } };
        Consistency                  chi2{.n = 2.0, .q99 = 9.21};
        for (int k = 0; k < 10000; ++k) {
            eskf.predict(F, static_cast<T>(dt));
            walk();
            e[0] += dt * e[1];
            walk();
            const double y0 = e[0] + e[2] + (0.3 * noise.normal(noise.engine));
            const double y1 = e[1] + (0.2 * noise.normal(noise.engine));
            eskf.update_innovation(ColVec<2, T>{static_cast<T>(y0), static_cast<T>(y1)}, H, R);
            REQUIRE(eskf.last_status() == UpdateStatus::ok);
            chi2.add(static_cast<double>(eskf.nis()));
        }
        CAPTURE(chi2.sum / chi2.count);
        CAPTURE(chi2.past);
        CHECK(chi2.holds(4.0));
    }

    TEST_CASE_TEMPLATE("InsNavigator: a gate on every update rejects an outlier bit for bit, with innovation() and nis() the rejected reading's", T, float, double) {
        const InsNavigator<T>           start = settled_navigator<T>();
        const Matrix<3, 3, T>           R3 = Matrix<3, 3, T>::identity() * static_cast<T>(0.01);
        const Matrix<1, 1, T>           R1{{static_cast<T>(1e-3)}};
        const Vec3<T>                   origin{};
        const Vec3<T>                   lever{T{1}, T{0}, T{0}};
        const Vec3<T>                   far{T{50}, T{0}, T{0}};
        const Quaternion<T>             turned = Quaternion<T>::from_axis_angle(Vec3<T>{T{0}, T{0}, T{1}}, T{1}).value_or(Quaternion<T>::identity());
        const design::InnovationGate<T> g3{.max_nis = static_cast<T>(11.34)};
        const design::InnovationGate<T> g1{.max_nis = static_cast<T>(6.63)};

        const auto rejects = [&](T nu0, size_t entry, const auto& update) {
            InsNavigator<T> nav = start;
            update(nav);
            CHECK(nav.last_status() == UpdateStatus::rejected);
            CHECK(same_state(nav.state(), start.state()));
            CHECK(same_bits(nav.filter().covariance(), start.filter().covariance()));
            CHECK(within_ulps(nav.innovation()[entry], nu0, T{16}));
            CHECK(nav.nis() > static_cast<T>(11.34));
            CHECK(nav.log_likelihood() < T{0});
        };
        rejects(T{50}, 0, [&](auto& nav) { nav.update_position(far, {.max_nis = static_cast<T>(11.34)}); });
        rejects(T{49}, 0, [&](auto& nav) { nav.update_position(far, g3, lever); });
        rejects(T{50}, 0, [&](auto& nav) { nav.update_position(far, R3, {.max_nis = static_cast<T>(11.34)}); });
        rejects(T{49}, 0, [&](auto& nav) { nav.update_position(far, R3, g3, lever); });
        rejects(T{50}, 0, [&](auto& nav) { nav.update_velocity(far, R3, g3); });
        rejects(T{1}, 0, [&](auto& nav) { nav.update_heading(T{1}, R1, g1); });
        rejects(T{1}, 2, [&](auto& nav) { nav.update_orientation(turned, R3 * static_cast<T>(0.1), g3); });
        rejects(T{50}, 0, [&](auto& nav) { nav.update_pose(far, turned, R3, R3, g3); }); // the position stops it
        rejects(T{50}, 0, [&](auto& nav) { nav.update_pose_heading(far, T{0}, R3, R1, g3, g1); });

        // a stop declared at 5 m/s
        InsNavigator<T> moving = start;
        moving.state().v = Vec3<T>{T{5}, T{0}, T{0}};
        const InsState<T> before = moving.state();
        moving.update_zupt(R3, g3);
        CHECK(moving.last_status() == UpdateStatus::rejected);
        CHECK(moving.innovation()[0] == T{-5});
        CHECK(same_state(moving.state(), before));

        // a good position and an outlier after it: the position corrects, and the second reading is the last one looked at
        const Vec3<T>   near{static_cast<T>(0.1), T{0}, T{0}};
        InsNavigator<T> pose = start;
        InsNavigator<T> position = start;
        position.update_position(near, R3, g3);
        REQUIRE(position.last_status() == UpdateStatus::ok);
        pose.update_pose_heading(near, T{1}, R3, R1, g3, g1);
        CHECK(pose.last_status() == UpdateStatus::rejected);
        CHECK(within_ulps(pose.innovation()[0], T{1}, T{64}, T{1}));
        CHECK(pose.innovation()[1] == T{0});
        CHECK(within_ulps(pose.state().p[0], position.state().p[0], T{16}));
        CHECK(within_ulps(pose.filter().covariance(), position.filter().covariance(), T{16}));

        // a threshold that is not finite and positive, and a reading that is not finite, are refused: the last reading's innovation and NIS stay
        const T       nis = pose.nis();
        const ColVec  nu = pose.innovation();
        const Vec3<T> nan_position{runtime_nan<T>(), T{0}, T{0}};
        const auto    kept = pose.state();
        for (const T bad : {runtime_nan<T>(), T{0}}) {
            pose.update_position(near, {.max_nis = bad});
            CHECK(pose.last_status() == UpdateStatus::refused);
            pose.update_heading(T{0}, R1, {.max_nis = bad});
            CHECK(pose.last_status() == UpdateStatus::refused);
        }
        pose.update_position(nan_position, g3);
        CHECK(pose.last_status() == UpdateStatus::refused);
        pose.update_heading(runtime_nan<T>(), R1, g1);
        CHECK(pose.last_status() == UpdateStatus::refused);
        pose.update_orientation(Quaternion<T>{T{0}, T{0}, T{0}, T{0}}, R3, g3);
        CHECK(pose.last_status() == UpdateStatus::refused);
        CHECK(pose.nis() == nis);
        CHECK(same_bits(pose.innovation(), nu));
        CHECK(same_state(pose.state(), kept));
        CHECK(same_bits(damp::as<double>(pose).innovation(), damp::as<double>(nu)));

        REQUIRE(pose.reset(InsState<T>{}, Matrix<15, 15, T>::identity()));
        CHECK(pose.nis() == T{0});
        CHECK(same_bits(pose.innovation(), ColVec<3, T>{}));

        // a filter you hold yourself takes the gate at the same place
        InsNavigator<T> own = start;
        ins_update_position(own.filter(), own.state(), far, R3, {.max_nis = static_cast<T>(11.34)}, lever);
        CHECK(own.filter().last_status() == UpdateStatus::rejected);
        ins_update_heading(own.filter(), own.state(), T{1}, R1, g1, NavFrame::NED);
        CHECK(own.filter().last_status() == UpdateStatus::rejected);
        ins_update_velocity(own.filter(), own.state(), far, R3, g3);
        CHECK(own.filter().last_status() == UpdateStatus::rejected);
        ins_update_orientation(own.filter(), own.state(), turned, Matrix<3, 3, T>(R3 * static_cast<T>(0.1)), g3);
        CHECK(own.filter().last_status() == UpdateStatus::rejected);
        ins_update_pose(own.filter(), own.state(), far, turned, R3, R3, g3);
        CHECK(own.filter().last_status() == UpdateStatus::rejected);
        ins_update_pose_heading(own.filter(), own.state(), far, T{0}, R3, R1, g3, g1, NavFrame::NED);
        CHECK(own.filter().last_status() == UpdateStatus::rejected);
        ins_update_zupt(own.filter(), own.state(), R3, g3);
        CHECK(own.filter().last_status() == UpdateStatus::ok);
        CHECK(same_bits(own.state().v, origin));
    }

    TEST_CASE_TEMPLATE("InsNavigator: the NIS of each reading on simulated noise is χ² with the reading's size", T, float, double) {
        // At rest in NED, with the white noise of the design's densities (a one-sided amplitude density N has the
        // intensity N²/2, a variance N²/(2 dt) per sample) and no walk of the biases.
        const double    dt = 0.01;
        const double    gyro_density = 2e-3;
        const double    accel_density = 2e-2;
        const auto      res = design::ins_eskf({.gyro_density = gyro_density, .accel_density = accel_density, .position_std = 0.5, .initial_attitude_std = 0.01, .initial_velocity_std = 0.1, .initial_position_std = 0.5, .initial_gyro_bias_std = 1e-3, .initial_accel_bias_std = 1e-2});
        InsNavigator<T> nav{res};
        Noise           noise;

        InsState<T> x0{}; // the estimate off the truth (0, identity, no bias) by the design's P0
        x0.q = detail::exp_delta_theta(noise.vec3<T>(0.01));
        x0.v = noise.vec3<T>(0.1);
        x0.p = noise.vec3<T>(0.5);
        x0.b_g = noise.vec3<T>(1e-3);
        x0.b_a = noise.vec3<T>(1e-2);
        REQUIRE(nav.reset(x0, damp::as<T>(res.P0)));

        const Matrix<1, 1, T> R_psi{{static_cast<T>(4e-4)}};
        Consistency           position{.n = 3.0, .q99 = 11.34};
        Consistency           heading{.n = 1.0, .q99 = 6.63};
        const Vec3<T>         rest{T{0}, T{0}, -kStandardGravity<T>};
        for (int k = 1; k <= 60000; ++k) {
            nav.predict({.gyro = noise.vec3<T>(gyro_density / std::sqrt(2.0 * dt)), .accel = rest + noise.vec3<T>(accel_density / std::sqrt(2.0 * dt))}, static_cast<T>(dt));
            if (k % 10 == 0) {
                nav.update_position(noise.vec3<T>(0.5));
                REQUIRE(nav.last_status() == UpdateStatus::ok);
                position.add(static_cast<double>(nav.nis()));
                nav.update_heading(static_cast<T>(0.02 * noise.normal(noise.engine)), R_psi);
                heading.add(static_cast<double>(nav.nis()));
            }
        }
        CAPTURE(position.sum / position.count);
        CAPTURE(position.past);
        CAPTURE(heading.sum / heading.count);
        CAPTURE(heading.past);
        CHECK(position.holds(4.0));
        CHECK(heading.holds(4.0));
    }

    TEST_CASE_TEMPLATE("ESKFOrientationFilter: the innovation gate beside the accelerometer gate", T, float, double) {
        constexpr auto                  kMarg = design::eskf_marg({.gyro_density = 0.003, .accel_std = 0.3, .mag_std = 1.0});
        constexpr auto                  kImu = design::eskf_imu({.gyro_density = 0.003, .accel_std = 0.3});
        const Vec3<T>                   gravity = gravity_nav(NavFrame::NED, kStandardGravity<T>);
        const Vec3<T>                   field{T{20}, T{0}, T{45}};
        const Vec3<T>                   level{T{0}, T{0}, -kStandardGravity<T>};
        const Vec3<T>                   sideways{kStandardGravity<T>, T{0}, T{0}}; // g in the wrong direction
        const Vec3<T>                   still{};
        const Vec3<T>                   iron{T{-60}, T{30}, T{45}};
        const T                         dt = static_cast<T>(0.01);
        const design::InnovationGate<T> gate{.max_nis = static_cast<T>(11.34)};

        // no magnetometer: the accelerometer gate passes a reading of 1 g, and the innovation gate rejects its direction
        ESKFOrientationFilter<T, 3> imu{kImu};
        ESKFOrientationFilter<T, 3> coast{kImu};
        REQUIRE(imu.set_accel_gate(static_cast<T>(0.1)));
        REQUIRE(coast.set_accel_gate(static_cast<T>(0.1)));
        imu.step(sideways, still, dt, gate);
        CHECK(imu.last_status() == UpdateStatus::rejected);
        CHECK(imu.nis() > static_cast<T>(11.34));
        CHECK(within_ulps(imu.innovation()[0], kStandardGravity<T>, T{8}));
        coast.step(Vec3<T>{T{0}, T{0}, T{-30}}, still, dt, gate); // 3 g: skipped before the innovation gate, which does not see it
        CHECK(coast.last_status() == UpdateStatus::ok);
        CHECK(coast.nis() == T{0});
        CHECK(same_bits(coast.innovation(), ColVec<3, T>{}));
        CHECK(within_ulps(imu.covariance(), coast.covariance(), T{8})); // both only predicted
        for (size_t i = 0; i < 4; ++i) {
            CHECK(within_ulps(imu.orientation()(i, 0), coast.orientation()(i, 0), T{8}, T{1}));
        }
        const T nis = imu.nis();
        imu.step(level, still, dt, {.max_nis = runtime_nan<T>()});
        CHECK(imu.last_status() == UpdateStatus::refused);
        CHECK(imu.nis() == nis);
        imu.step(level, still, dt, {.max_nis = static_cast<T>(11.34)}, gravity);
        CHECK(imu.last_status() == UpdateStatus::ok);
        CHECK(imu.nis() < T{1});

        // with one: a reading past the gate is left out and the other sensor's still corrects
        const ESKFOrientationFilter<T, 6> start{kMarg};
        ESKFOrientationFilter<T, 6>       marg = start;
        marg.step(level, still, iron, dt, gravity, field, gate);
        CHECK(marg.last_status() == UpdateStatus::rejected);
        CHECK(marg.nis() > static_cast<T>(11.34)); // the magnetometer's, the last one looked at
        CHECK(within_ulps(marg.innovation()[0], T{-80}, T{16}));
        CHECK(marg.covariance()(0, 0) < static_cast<T>(0.5) * start.covariance()(0, 0)); // the accelerometer corrected
        CHECK(marg.covariance()(2, 2) >= start.covariance()(2, 2));                      // and the magnetometer did not
        ESKFOrientationFilter<T, 6> tilted = start;
        tilted.step(sideways, still, field, dt, gravity, field, gate);
        CHECK(tilted.last_status() == UpdateStatus::rejected); // the accelerometer's, with the magnetometer's NIS inside the gate
        CHECK(tilted.nis() < T{1});
        CHECK(tilted.covariance()(1, 1) < static_cast<T>(0.5) * start.covariance()(1, 1)); // about the axis across the field
        CHECK(same_bits(damp::as<double>(tilted).innovation(), damp::as<double>(tilted.innovation())));

        // without a gate both are taken
        ESKFOrientationFilter<T, 6> open = start;
        open.step(level, still, iron, dt, gravity, field);
        CHECK(open.last_status() == UpdateStatus::ok);
        REQUIRE(open.reset(Quaternion<T>::identity(), still, start.covariance()));
        CHECK(open.nis() == T{0});
        CHECK(same_bits(open.innovation(), ColVec<3, T>{}));
    }

    TEST_CASE_TEMPLATE("ESKFOrientationFilter: the NIS on simulated noise is χ² with 3 degrees of freedom", T, float, double) {
        const double  dt = 0.01;
        const double  density = 0.01;
        const auto    imu = design::eskf_imu({.gyro_density = density, .accel_std = 0.3, .initial_attitude_std = 0.02, .initial_gyro_bias_std = 1e-3});
        const auto    marg = design::eskf_marg({.gyro_density = density, .accel_std = 0.3, .mag_std = 1.0, .initial_attitude_std = 0.02, .initial_gyro_bias_std = 1e-3});
        const Vec3<T> gravity = gravity_nav(NavFrame::NED, kStandardGravity<T>);
        const Vec3<T> field{T{20}, T{0}, T{45}};
        const Vec3<T> level{T{0}, T{0}, -kStandardGravity<T>};
        Noise         noise;
        const auto    gyro = [&] { return noise.vec3<T>(density / std::sqrt(2.0 * dt)); };

        ESKFOrientationFilter<T, 3> tilt{imu};
        ESKFOrientationFilter<T, 6> full{marg};
        REQUIRE(tilt.reset(detail::exp_delta_theta(noise.vec3<T>(0.02)), noise.vec3<T>(1e-3), damp::as<T>(imu.P0)));
        REQUIRE(full.reset(detail::exp_delta_theta(noise.vec3<T>(0.02)), noise.vec3<T>(1e-3), damp::as<T>(marg.P0)));
        Consistency accel{.n = 3.0, .q99 = 11.34};
        Consistency mag{.n = 3.0, .q99 = 11.34};
        for (int k = 0; k < 10000; ++k) {
            tilt.step(level + noise.vec3<T>(0.3), gyro(), static_cast<T>(dt));
            full.step(level + noise.vec3<T>(0.3), gyro(), field + noise.vec3<T>(1.0), static_cast<T>(dt), gravity, field);
            accel.add(static_cast<double>(tilt.nis()));
            mag.add(static_cast<double>(full.nis()));
        }
        CAPTURE(accel.sum / accel.count);
        CAPTURE(accel.past);
        CAPTURE(mag.sum / mag.count);
        CAPTURE(mag.past);
        CHECK(accel.holds(4.0));
        CHECK(mag.holds(4.0));
    }

    TEST_CASE_TEMPLATE("a reading that is not finite is refused, whatever its residual makes of it (#689)", T, float, double) {
        const T               Ts = static_cast<T>(0.01);
        const ColVec<2, T>    x0{static_cast<T>(0.1), T{0}};
        const Matrix<2, 2, T> P0 = Matrix<2, 2, T>::identity();
        const Matrix<1, 1, T> R{{static_cast<T>(1e-3)}};
        const auto            check = [&](auto filter, const auto& reading) {
            filter.update(reading, ColVec{static_cast<T>(0.2)}, R);
            REQUIRE(filter.last_status() == UpdateStatus::ok);
            const auto before = filter;
            for (const T bad : {runtime_nan<T>(), damp::test::runtime_inf<T>()}) {
                filter.update(reading, ColVec{bad}, R);
                CHECK(filter.last_status() == UpdateStatus::refused);
                CHECK(filter.state() == before.state());
                CHECK(filter.covariance_factor() == before.covariance_factor());
            }
        };
        check(ExtendedKalmanFilter{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}, Heading<T>{});
        check(ExtendedKalmanFilter{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}, HeadingHidesNaN<T>{});
        check(UnscentedKalmanFilter{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}, Heading<T>{});
        check(UnscentedKalmanFilter{Cart<T>{}, Ts, {.Q = cart_density<T>()}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}, HeadingHidesNaN<T>{});
    }
}
