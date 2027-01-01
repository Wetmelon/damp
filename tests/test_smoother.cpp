// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// sim::smooth: the Rauch–Tung–Striebel smoother on a filter's log, against the dense textbook recursion on a
// linear plant, its covariance below the filter's, and the EKF's and the UKF's on a nonlinear plant.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "damp/backend.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/kalman_filter.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/simulation/smoother.hpp"
#include "damp/simulation/trace_export.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/model_concepts.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;

namespace {

/// A repeatable standard normal: the sum of four uniforms from a 64-bit LCG, scaled to unit variance.
struct Gauss {
    std::uint64_t s = 0x9E3779B97F4A7C15ULL;
    double        operator()() {
        double sum = 0.0;
        for (int i = 0; i < 4; ++i) {
            s = (s * 6364136223846793005ULL) + 1442695040888963407ULL;
            sum += static_cast<double>(s >> 11) * 0x1.0p-53;
        }
        return (sum - 2.0) * std::sqrt(3.0);
    }
};

constexpr double kTs = 0.05;
constexpr size_t kSteps = 200;

/// A position and its velocity under a force, the position read.
template<typename T>
StateSpace<2, 1, 1, T, 2, 1> cart() {
    StateSpace<2, 1, 1, T, 2, 1> sys{};
    sys.A = {{T{1}, static_cast<T>(kTs)}, {T{0}, T{1}}};
    sys.B = {{static_cast<T>(kTs * kTs / 2)}, {static_cast<T>(kTs)}};
    sys.C = {{T{1}, T{0}}};
    sys.G = Matrix<2, 2, T>::identity();
    sys.H = Matrix<1, 1, T>::identity();
    sys.Ts = static_cast<T>(kTs);
    return sys;
}

/// The cart's step, discrete as written, with its Jacobian: an ExtendedKalmanFilter on it is the KalmanFilter.
struct CartStep {
    [[nodiscard]] ColVec<2>                      operator()(const ColVec<2>& x, const ColVec<1>& u) const { return (cart<double>().A * x) + (cart<double>().B * u); }
    [[nodiscard]] DynamicsJacobian<2, 1, double> jacobian(const ColVec<2>& /*x*/, const ColVec<1>& /*u*/) const { return {.A = cart<double>().A, .B = cart<double>().B}; }
    [[nodiscard]] double                         sample_time() const { return kTs; }
};

template<typename T>
Matrix<2, 2, T> cart_noise() {
    return Matrix<2, 2, T>::diagonal({static_cast<T>(1e-6), static_cast<T>(1e-3)});
}

constexpr double kCartR = 1e-2;

/// The cart's log: the inputs and the readings of a run with process and reading noise.
struct CartLog {
    std::vector<ColVec<1>> u;
    std::vector<ColVec<1>> y;
};

CartLog cart_log() {
    CartLog            log;
    Gauss              g;
    const auto         sys = cart<double>();
    ColVec<2>          x{0.0, 0.0};
    const Matrix<2, 2> Q = cart_noise<double>();
    for (size_t k = 0; k < kSteps; ++k) {
        log.y.push_back(ColVec{x[0] + (std::sqrt(kCartR) * g())});
        log.u.push_back(ColVec{std::sin(0.1 * static_cast<double>(k))});
        x = (sys.A * x) + (sys.B * log.u.back()) + ColVec{std::sqrt(Q(0, 0)) * g(), std::sqrt(Q(1, 1)) * g()};
    }
    return log;
}

/// The textbook filter and RTS smoother on P itself, in double.
struct DenseRts {
    std::vector<ColVec<2>>    x;
    std::vector<Matrix<2, 2>> P;
};

DenseRts dense_rts(const StateSpace<2, 1, 1, double, 2, 1>& sys, const Matrix<2, 2>& Q, double R, const CartLog& log, const ColVec<2>& x0, const Matrix<2, 2>& P0) {
    const size_t              N = log.u.size();
    std::vector<ColVec<2>>    xf(N), xp(N);
    std::vector<Matrix<2, 2>> Pf(N), Pp(N);
    ColVec<2>                 x = x0;
    Matrix<2, 2>              P = P0;
    for (size_t k = 0; k < N; ++k) {
        const double       s = (sys.C * P * sys.C.t())(0, 0) + R;
        const Matrix<2, 1> K = (P * sys.C.t()) * (1.0 / s);
        x = x + K * (log.y[k] - (sys.C * x));
        const Matrix<2, 2> IKC = Matrix<2, 2>::identity() - (K * sys.C);
        P = (IKC * P * IKC.t()) + (K * K.t()) * R;
        xf[k] = x;
        Pf[k] = P;
        x = (sys.A * x) + (sys.B * log.u[k]);
        P = (sys.A * P * sys.A.t()) + Q;
        xp[k] = x;
        Pp[k] = P;
    }
    DenseRts out{std::vector<ColVec<2>>(N), std::vector<Matrix<2, 2>>(N)};
    out.x[N - 1] = xf[N - 1];
    out.P[N - 1] = Pf[N - 1];
    for (size_t k = N - 1; k-- > 0;) {
        const auto         Gt = mat::cholesky_solve(Pp[k], sys.A * Pf[k]); // Gᵀ = P_p⁻¹ A P_f
        const Matrix<2, 2> G = Gt.value().t();
        out.x[k] = xf[k] + G * (out.x[k + 1] - xp[k]);
        out.P[k] = Pf[k] + (G * (out.P[k + 1] - Pp[k]) * G.t());
    }
    return out;
}

/// The smallest eigenvalue of A − B, both symmetric 2 × 2.
template<typename T>
T least_gap(const Matrix<2, 2, T>& B, const Matrix<2, 2, T>& A) {
    const Matrix<2, 2, T> D = A - B;
    const T               mean = (D(0, 0) + D(1, 1)) / T{2};
    const T               half = (D(0, 0) - D(1, 1)) / T{2};
    return mean - std::sqrt((half * half) + (D(0, 1) * D(1, 0)));
}

/// Whether A − B is positive semidefinite, to @p ulps of A's trace.
template<typename T>
bool below(const Matrix<2, 2, T>& B, const Matrix<2, 2, T>& A, T ulps) {
    return least_gap(B, A) >= -(ulps * damp::eps<T>() * (A(0, 0) + A(1, 1)));
}

/// A hanging pendulum, θ̈ = −(g/l)·sin θ − c·θ̇ + u, swinging to ±1 rad: mildly nonlinear.
template<typename T>
struct Pendulum {
    [[nodiscard]] ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        return ColVec<2, T>{x[1], (static_cast<T>(-9.81) * damp::sin(x[0])) - (static_cast<T>(0.1) * x[1]) + u[0]};
    }
};

template<typename T>
struct Angle {
    [[nodiscard]] ColVec<1, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return ColVec<1, T>{x[0]}; }
};

constexpr double kAngleR = 0.1 * 0.1;
constexpr double kPendulumQ = 0.05;

struct PendulumLog {
    std::vector<ColVec<1>> u;
    std::vector<ColVec<1>> y;
    std::vector<ColVec<2>> x; ///< The truth
};

PendulumLog pendulum_log() {
    PendulumLog log;
    Gauss       g;
    ColVec<2>   x{1.0, 0.0};
    for (size_t k = 0; k < kSteps; ++k) {
        log.x.push_back(x);
        log.y.push_back(ColVec{x[0] + (std::sqrt(kAngleR) * g())});
        log.u.push_back(ColVec{0.0});
        x = detail::rk4_step<2, 1, double>(Pendulum<double>{}, x, log.u.back(), kTs);
        x[1] += std::sqrt(kPendulumQ * kTs) * g();
    }
    return log;
}

template<size_t NX, typename T>
double rms_error(const std::vector<ColVec<NX, T>>& estimate, const std::vector<ColVec<2>>& truth, size_t i) {
    double sum = 0.0;
    for (size_t k = 0; k < truth.size(); ++k) {
        const double e = static_cast<double>(estimate[k][i]) - truth[k][i];
        sum += e * e;
    }
    return std::sqrt(sum / static_cast<double>(truth.size()));
}

} // namespace

TEST_SUITE("RTS smoother") {
    TEST_CASE("RTS smoother - a KalmanFilter's log matches the dense textbook recursion in double") {
        const auto         log = cart_log();
        const auto         sys = cart<double>();
        const ColVec<2>    x0{0.5, -0.2};
        const Matrix<2, 2> P0 = Matrix<2, 2>::diagonal({1.0, 1.0});
        KalmanFilter       kf{sys, design::KalmanNoise<2, 1, double>{.Q = cart_noise<double>(), .R = Matrix<1, 1>{{kCartR}}}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        const auto         res = sim::smooth(kf, log.u, [&](auto& f, size_t k) { f.update(log.y[k]); });
        REQUIRE(res.success);
        REQUIRE(res.x.size() == kSteps);
        const DenseRts ref = dense_rts(sys, cart_noise<double>(), kCartR, log, x0, P0);
        for (size_t k = 0; k < kSteps; ++k) {
            CHECK(test::within_ulps(res.x[k], ref.x[k], 64.0, 1.0));
            CHECK(test::within_ulps(res.P[k], ref.P[k], 256.0)); // a recursion over the run: fast-math regroups it
            CHECK(below(res.P[k], res.P_filtered[k], 8.0));
        }
        CHECK(res.P[0](0, 0) < 0.5 * res.P_filtered[0](0, 0)); // the readings after it narrow the first step most
        CHECK(res.t[1] == kTs);
        CHECK(kf.state()[0] == 0.5); // the filter passed is not run
    }

    TEST_CASE("RTS smoother - a float KalmanFilter's log matches the double recursion to float's rounding") {
        const auto                    log = cart_log();
        const auto                    sys = cart<float>();
        const ColVec<2, float>        x0{0.5F, -0.2F};
        const Matrix<2, 2, float>     P0 = Matrix<2, 2, float>::identity();
        KalmanFilter                  kf{sys, design::KalmanNoise<2, 1, float>{.Q = cart_noise<float>(), .R = Matrix<1, 1, float>{{static_cast<float>(kCartR)}}}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        std::vector<ColVec<1, float>> u;
        std::vector<ColVec<1, float>> y;
        for (size_t k = 0; k < kSteps; ++k) {
            u.push_back(log.u[k].as<float>());
            y.push_back(log.y[k].as<float>());
        }
        const auto res = sim::smooth(kf, u, [&](auto& f, size_t k) { f.update(y[k]); });
        REQUIRE(res.success);
        CartLog rounded{};
        for (size_t k = 0; k < kSteps; ++k) {
            rounded.u.push_back(u[k].as<double>());
            rounded.y.push_back(y[k].as<double>());
        }
        const DenseRts ref = dense_rts(sys.as<double>(), cart_noise<float>().as<double>(), static_cast<double>(static_cast<float>(kCartR)), rounded, x0.as<double>(), P0.as<double>());
        for (size_t k = 0; k < kSteps; ++k) {
            const ColVec<2>    x = res.x[k].as<double>();
            const Matrix<2, 2> P = res.P[k].as<double>();
            for (size_t i = 0; i < 2; ++i) {
                CHECK(test::within_ulps(static_cast<float>(x[i]), static_cast<float>(ref.x[k][i]), 64.0F, 1.0F));
                CHECK(test::within_ulps(static_cast<float>(P(i, i)), static_cast<float>(ref.P[k](i, i)), 64.0F));
            }
            CHECK(below(res.P[k], res.P_filtered[k], 8.0F));
        }
    }

    TEST_CASE("RTS smoother - the EKF and the UKF on a pendulum: smoothing lowers the error of every state") {
        const auto         log = pendulum_log();
        const ColVec<2>    x0{0.8, 0.0};
        const Matrix<2, 2> P0 = Matrix<2, 2>::diagonal({0.1, 0.1});
        const Matrix<2, 2> Qc = Matrix<2, 2>::diagonal({1e-6, kPendulumQ});
        const auto         read = [&](auto& f, size_t k) { f.update(Angle<double>{}, log.y[k], Matrix<1, 1>{{kAngleR}}); };

        ExtendedKalmanFilter ekf{Pendulum<double>{}, kTs, {.Q = Qc}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        const auto           e = sim::smooth(ekf, log.u, read);
        REQUIRE(e.success);
        UnscentedKalmanFilter ukf{Pendulum<double>{}, kTs, {.Q = Qc}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        const auto            s = sim::smooth(ukf, log.u, read);
        REQUIRE(s.success);
        for (size_t i = 0; i < 2; ++i) {
            CHECK(rms_error(e.x, log.x, i) < 0.8 * rms_error(e.x_filtered, log.x, i));
            CHECK(rms_error(s.x, log.x, i) < 0.8 * rms_error(s.x_filtered, log.x, i));
        }
        for (size_t k = 0; k < kSteps; ++k) {
            CHECK(below(e.P[k], e.P_filtered[k], 8.0));
            // The UKF's second differences at α = 10⁻³ carry eps/γ of rounding, γ ≈ 1.4·10⁻³: its W agrees with its
            // predicted covariance to about 10³ ulps, and so does the gap.
            CHECK(below(s.P[k], s.P_filtered[k], 1e4));
        }
    }

    TEST_CASE("RTS smoother - the UKF on a linear model smooths as the EKF does") {
        struct Linear {
            [[nodiscard]] ColVec<2> operator()(const ColVec<2>& x, const ColVec<1>& u) const { return ColVec{x[1], (-4.0 * x[0]) - (0.4 * x[1]) + u[0]}; }
        };
        const auto         log = cart_log();
        const Matrix<2, 2> Qc = Matrix<2, 2>::diagonal({1e-4, 1e-2});
        const auto         read = [&](auto& f, size_t k) { f.update(Angle<double>{}, log.y[k], Matrix<1, 1>{{kCartR}}); };
        const auto         e = sim::smooth(ExtendedKalmanFilter{Linear{}, kTs, {.Q = Qc}}, log.u, read);
        const auto         s = sim::smooth(UnscentedKalmanFilter{Linear{}, kTs, {.Q = Qc}}, log.u, read);
        REQUIRE(e.success);
        REQUIRE(s.success);
        // The two filters agree to the UKF's rounding at α = 10⁻³ (eps/γ²), and the smoothers add none of their own.
        double filtered = 0.0;
        double smoothed = 0.0;
        double filtered_P = 0.0;
        double smoothed_P = 0.0;
        for (size_t k = 0; k < kSteps; ++k) {
            for (size_t i = 0; i < 2; ++i) {
                filtered = std::max(filtered, std::abs(s.x_filtered[k][i] - e.x_filtered[k][i]));
                smoothed = std::max(smoothed, std::abs(s.x[k][i] - e.x[k][i]));
                for (size_t j = 0; j < 2; ++j) {
                    filtered_P = std::max(filtered_P, std::abs(s.P_filtered[k](i, j) - e.P_filtered[k](i, j)));
                    smoothed_P = std::max(smoothed_P, std::abs(s.P[k](i, j) - e.P[k](i, j)));
                }
            }
        }
        CHECK(filtered < 1e-7);
        CHECK(smoothed <= 2.0 * filtered);
        CHECK(filtered_P < 1e-10);
        CHECK(smoothed_P <= 2.0 * filtered_P);
    }

    TEST_CASE("RTS smoother - an EKF and a UKF on the cart's discrete step smooth as its KalmanFilter does") {
        const auto         log = cart_log();
        const ColVec<2>    x0{0.5, -0.2};
        const Matrix<2, 2> P0 = Matrix<2, 2>::identity();
        const Matrix<2, 2> Qd = cart_noise<double>();
        KalmanFilter       kf{cart<double>(), design::KalmanNoise<2, 1, double>{.Q = Qd, .R = Matrix<1, 1>{{kCartR}}}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}};
        const auto         ref = sim::smooth(kf, log.u, [&](auto& f, size_t k) { f.update(log.y[k]); });
        REQUIRE(ref.success);
        const auto read = [&](auto& f, size_t k) { f.update(Angle<double>{}, log.y[k], Matrix<1, 1>{{kCartR}}); };
        const auto step = [](const ColVec<2>& x, const ColVec<1>& u) { return CartStep{}(x, u); };
        const auto exact = sim::smooth(ExtendedKalmanFilter{CartStep{}, {.Q = Qd}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}, log.u, read);               // Φ from the model's jacobian
        const auto diffs = sim::smooth(ExtendedKalmanFilter{DiscreteModel{step, kTs}, {.Q = Qd}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}, log.u, read); // Φ by central differences
        const auto sigma = sim::smooth(UnscentedKalmanFilter{CartStep{}, {.Q = Qd}, design::InitialEstimate{x0}, design::InitialCovariance{.P0 = P0}}, log.u, read);
        REQUIRE(exact.success);
        REQUIRE(diffs.success);
        REQUIRE(sigma.success);
        // The largest difference from the KalmanFilter's smoothed estimate and covariance, and from its filtered ones.
        const auto gap = [&](const auto& res) {
            double x = 0.0;
            double P = 0.0;
            double x_f = 0.0;
            double P_f = 0.0;
            for (size_t k = 0; k < kSteps; ++k) {
                for (size_t i = 0; i < 2; ++i) {
                    x = std::max(x, std::abs(res.x[k][i] - ref.x[k][i]));
                    x_f = std::max(x_f, std::abs(res.x_filtered[k][i] - ref.x_filtered[k][i]));
                    for (size_t j = 0; j < 2; ++j) {
                        P = std::max(P, std::abs(res.P[k](i, j) - ref.P[k](i, j)));
                        P_f = std::max(P_f, std::abs(res.P_filtered[k](i, j) - ref.P_filtered[k](i, j)));
                    }
                }
            }
            return std::array<double, 4>{x, P, x_f, P_f};
        };
        const auto e = gap(exact);
        const auto d = gap(diffs);
        const auto s = gap(sigma);
        // Each agrees with the KalmanFilter to its own rounding (the UKF's at α = 10⁻³, eps/γ²), as filtered so smoothed.
        CHECK(e[0] < 1e-11);
        CHECK(e[1] < 1e-13);
        CHECK(d[0] < 1e-9);
        CHECK(d[1] < 1e-10);
        CHECK(s[0] < 1e-7);
        CHECK(s[1] < 1e-11);
        CHECK(s[0] <= 2.0 * s[2]);
    }

    TEST_CASE("RTS smoother - a state known exactly smooths the same first or last, on a KF, an EKF, and a UKF") {
        // x⁺ = 0.9 x + 0.5 d + w, d⁺ = u: the delay state d is known after a step, so P_p is singular.
        const std::array<double, 5> y{1.0, 1.6, 0.9, 2.2, 1.4};
        std::vector<ColVec<1>>      u;
        for (size_t k = 0; k < y.size(); ++k) {
            u.push_back(ColVec{(0.3 * static_cast<double>(k)) - 0.2});
        }
        const Matrix<1, 1> R{{0.04}};
        // The plant's state at index i, the delay state at 1 − i: x̂ and P at the first step, by numpy's pinv(P_p).
        const auto check = [&](auto filter, size_t i, const auto& read) {
            const auto res = sim::smooth(filter, u, [&](auto& f, size_t k) {
                if (k != 2) {
                    read(f, ColVec{y[k]});
                }
            });
            REQUIRE(res.success);
            const size_t d = 1 - i;
            CHECK(res.x[0][i] == doctest::Approx(1.073263196).epsilon(1e-7));
            CHECK(res.x[0][d] == doctest::Approx(1.613801717).epsilon(1e-7));
            CHECK(res.P[0](i, i) == doctest::Approx(0.034667944).epsilon(1e-7));
            CHECK(res.P[0](d, d) == doctest::Approx(0.208496958).epsilon(1e-7));
            CHECK(res.P[0](0, 1) == doctest::Approx(-0.054796364).epsilon(1e-7));
        };
        for (const size_t i : {size_t{0}, size_t{1}}) {
            const size_t                      d = 1 - i;
            StateSpace<2, 1, 1, double, 2, 1> sys{};
            sys.A(i, i) = 0.9;
            sys.A(i, d) = 0.5;
            sys.B(d, 0) = 1.0;
            sys.C(0, i) = 1.0;
            sys.G = Matrix<2, 2>::identity();
            sys.H = Matrix<1, 1>::identity();
            sys.Ts = 0.1;
            Matrix<2, 2> Q{};
            Q(i, i) = 0.01;
            const Matrix<2, 2> P0 = Matrix<2, 2>::identity();
            const auto         step = [i, d](const ColVec<2>& x, const ColVec<1>& in) {
                ColVec<2> next{};
                next[i] = (0.9 * x[i]) + (0.5 * x[d]);
                next[d] = in[0];
                return next;
            };
            const auto sensor = [i](const ColVec<2>& x, const ColVec<1>&) { return ColVec{x[i]}; };
            const auto nonlinear = [&](auto& f, const ColVec<1>& yk) { f.update(sensor, yk, R); };
            check(KalmanFilter{sys, design::KalmanNoise<2, 1, double>{.Q = Q, .R = R}, design::InitialCovariance{.P0 = P0}}, i, [](auto& f, const ColVec<1>& yk) { f.update(yk); });
            check(ExtendedKalmanFilter{DiscreteModel{step, 0.1}, {.Q = Q}, design::InitialCovariance{.P0 = P0}}, i, nonlinear);
            check(UnscentedKalmanFilter{DiscreteModel{step, 0.1}, {.Q = Q}, design::InitialCovariance{.P0 = P0}}, i, nonlinear);
        }
    }

    TEST_CASE("RTS smoother - write_csv takes the result, and a filter that is not valid smooths nothing") {
        const auto   log = cart_log();
        KalmanFilter kf{cart<double>(), design::KalmanNoise<2, 1, double>{.Q = cart_noise<double>(), .R = Matrix<1, 1>{{kCartR}}}};
        const auto   res = sim::smooth(kf, log.u, [&](auto& f, size_t k) { f.update(log.y[k]); });
        const auto   columns = sim::detail::trace_columns(res, {.x = {"p", "v"}});
        REQUIRE(columns.size() == 3);
        CHECK(columns[1].name == "p");
        CHECK(columns[2].value.size() == kSteps);

        auto bad = cart<double>();
        bad.Ts = -1.0;
        KalmanFilter broken{bad, design::KalmanNoise<2, 1, double>{.Q = cart_noise<double>(), .R = Matrix<1, 1>{{kCartR}}}};
        const auto   none = sim::smooth(broken, log.u, [&](auto& f, size_t k) { f.update(log.y[k]); });
        CHECK_FALSE(none.success);
        CHECK(none.x.empty());
        CHECK(none.t.empty());
    }
}
