// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The recursive filters' reach into their noise at run time (#532, #536): the NIS and the
// log-likelihood of each reading against S = C P Cᵀ + R formed by hand, a χ² gate that leaves a
// rejected reading's estimate and factor bit for bit, set_process_noise, predict(u, dt) on the EKF and
// UKF, step, and a reading whose residual wraps.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/fixed_gain_observer.hpp" // IWYU pragma: keep (defines Law<kRes, T>::Recursive)
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/kalman_filter.hpp"
#include "damp/estimation/sqrt_covariance.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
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
static_assert(ResidualMeasurement<Heading<float>, 1, float>);
static_assert(!ResidualMeasurement<HeadingNoResidual<float>, 1, float>);

template<typename T>
Matrix<2, 2, T> cart_density() {
    return Matrix<2, 2, T>{{static_cast<T>(1e-4), T{0}}, {T{0}, static_cast<T>(0.5)}};
}

template<typename F, typename Q>
concept can_set_noise = requires(F f, Q q) { f.set_process_noise(q); };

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

} // namespace

TEST_SUITE("Kalman filter NIS, gate, and noise") {
    TEST_CASE_TEMPLATE("KalmanFilter: the NIS and the log-likelihood are those of S = C P Cᵀ + R, a full R and a second reading", T, float, double) {
        const auto            sys = three_state_plant<T>();
        const Matrix<3, 3, T> P0{{T{2}, static_cast<T>(0.3), T{0}}, {static_cast<T>(0.3), T{1}, static_cast<T>(0.1)}, {T{0}, static_cast<T>(0.1), static_cast<T>(0.5)}};
        const Matrix<2, 2, T> R{{static_cast<T>(0.04), static_cast<T>(0.01)}, {static_cast<T>(0.01), static_cast<T>(0.09)}};
        KalmanFilter          kf{sys, {.Q = Matrix<3, 3, T>::identity() * static_cast<T>(1e-4), .R = R}, ColVec<3, T>{}, P0};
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
        gated.update(ColVec<2, T>{T{20}, T{0}}, InnovationGate<T>{.max_nis = static_cast<T>(9.21)});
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
        CHECK(same_bits(moved.process_noise_covariance(), Q2));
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
        CHECK(same_bits(moved.process_noise_covariance(), Q2));
        moved.predict(ColVec<1, T>{T{1}});
        built.predict(ColVec<1, T>{T{1}});
        CHECK(same_bits(moved.covariance_factor(), built.covariance_factor()));
    }

    TEST_CASE("set_process_noise does not compile on Law<kRes, T>::Recursive, whose noise is a constant of the type") {
        static constexpr auto kRes = design::kalman(three_state_plant<double>(), design::KalmanNoise{.Q = Matrix<3, 3>::identity() * 1e-4, .R = Matrix<2, 2>::identity() * 0.01});
        using Constant = Law<kRes, float>::Recursive;
        static_assert(!can_set_noise<Constant, Matrix<3, 3, float>>);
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
        ExtendedKalmanFilter  ekf{Cart<T>{}, Ts, {.Q = cart_density<T>()}, ColVec<2, T>{}, P0};
        UnscentedKalmanFilter ukf{Cart<T>{}, Ts, {.Q = cart_density<T>()}, ColVec<2, T>{}, P0};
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
        ExtendedKalmanFilter  ekf{Cart<T>{}, Ts, {.Q = cart_density<T>()}, ColVec<2, T>{T{1}, T{2}}, P0};
        ExtendedKalmanFilter  ekf_dt{Cart<T>{}, dt, {.Q = cart_density<T>()}, ColVec<2, T>{T{1}, T{2}}, P0};
        UnscentedKalmanFilter ukf{Cart<T>{}, Ts, {.Q = cart_density<T>()}, ColVec<2, T>{T{1}, T{2}}, P0};
        UnscentedKalmanFilter ukf_dt{Cart<T>{}, dt, {.Q = cart_density<T>()}, ColVec<2, T>{T{1}, T{2}}, P0};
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
        CHECK(same_bits(ekf.process_noise_density(), Q2));
        CHECK(same_bits(ukf.process_noise_density(), Q2));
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

        ExtendedKalmanFilter hooked{Cart<T>{}, Ts, {.Q = cart_density<T>()}, x0, P0};
        ExtendedKalmanFilter linear{Cart<T>{}, Ts, {.Q = cart_density<T>()}, x0, P0};
        ExtendedKalmanFilter naive{Cart<T>{}, Ts, {.Q = cart_density<T>()}, x0, P0};
        hooked.update(Heading<T>{}, y_wrapped, R);
        linear.update(Position<T>{}, y_unwrapped, R);
        naive.update(HeadingNoResidual<T>{}, y_wrapped, R);
        CHECK(std::abs(hooked.state()[0] - linear.state()[0]) <= tol);
        CHECK(hooked.state()[0] > x0[0]);       // toward π, the short way
        CHECK(naive.state()[0] < x0[0] - T{1}); // without the hook: pulled 2π the wrong way

        UnscentedKalmanFilter uhooked{Cart<T>{}, Ts, {.Q = cart_density<T>()}, x0, P0};
        UnscentedKalmanFilter ulinear{Cart<T>{}, Ts, {.Q = cart_density<T>()}, x0, P0};
        uhooked.update(Heading<T>{}, y_wrapped, R);
        ulinear.update(Position<T>{}, y_unwrapped, R);
        REQUIRE(uhooked.last_status() == UpdateStatus::ok);
        CHECK(std::abs(uhooked.state()[0] - ulinear.state()[0]) <= tol);
        CHECK(std::abs(uhooked.covariance()(0, 0) - ulinear.covariance()(0, 0)) <= tol);
        CHECK(std::abs(uhooked.nis() - ulinear.nis()) <= tol * T{100});
    }
}
