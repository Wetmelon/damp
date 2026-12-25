// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <numbers>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/access.hpp"
#include "damp/estimation/detail/placed_filter.hpp" // IWYU pragma: keep (design::detail::solvable_for_innovation_gain)
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/innovation_gate.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/observer.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/functions.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/operating_point.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/toolbox/bounds.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "limit_checks.hpp"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using namespace damp::mat;
using damp::test::within_ulps;

namespace {

// A discrete plant (Ts = 0.1) with the given A and C, for the observer designs; B is unused by the placement.
template<size_t NX, size_t NY>
constexpr StateSpace<NX, 1, NY> observer_plant(const Matrix<NX, NX>& A, const Matrix<NY, NX>& C) {
    return StateSpace<NX, 1, NY>{.A = A, .C = C, .Ts = 0.1};
}

// The current form's error dynamics: e[k|k] = (I − M C) A e[k−1|k−1].
template<size_t NX, size_t NY>
Matrix<NX, NX> current_error(const Matrix<NX, NX>& A, const Matrix<NY, NX>& C, const Matrix<NX, NY>& M) {
    return (Matrix<NX, NX>::identity() - (M * C)) * A;
}

// Two real eigenvalues match {p, q} as a set.
bool real_pair_is(const damp::array<damp::complex<double>, 2>& ev, double p, double q) {
    const double a = ev[0].real();
    const double b = ev[1].real();
    const bool   imag_zero = damp::abs(ev[0].imag()) < 1e-9 && damp::abs(ev[1].imag()) < 1e-9;
    return imag_zero
        && ((a == doctest::Approx(p).epsilon(1e-9) && b == doctest::Approx(q).epsilon(1e-9))
            || (a == doctest::Approx(q).epsilon(1e-9) && b == doctest::Approx(p).epsilon(1e-9)));
}

} // namespace

TEST_SUITE("FixedGainObserver") {
    TEST_CASE("design::observer places error poles at requested (real) locations") {
        constexpr Matrix A{{1.0, 0.1}, {0.0, 1.0}};
        constexpr Matrix C{{1.0, 0.0}};

        const auto result = design::observer(observer_plant<2, 1>(A, C), design::ObserverPoles{0.3, 0.4});
        REQUIRE(result.success);

        // Error dynamics matrix A - L*C must have eigenvalues at {0.3, 0.4}.
        const Matrix<2, 2> A_err = A - result.L * C;
        const auto         ev = compute_eigenvalues<2, double>(A_err).values;

        const double a = ev[0].real();
        const double b = ev[1].real();
        const bool   matches = (a == doctest::Approx(0.3).epsilon(1e-9) && b == doctest::Approx(0.4).epsilon(1e-9))
                            || (a == doctest::Approx(0.4).epsilon(1e-9) && b == doctest::Approx(0.3).epsilon(1e-9));
        CHECK(matches);
        CHECK(ev[0].imag() == doctest::Approx(0.0).epsilon(1e-9));
        CHECK(ev[1].imag() == doctest::Approx(0.0).epsilon(1e-9));
        CHECK(result.is_stable());

        // The current form runs M with A M = L: (I − M C) A = A⁻¹ (A − L C) A has the same poles.
        CHECK((A * result.M - result.L).norm() < 1e-12);
        const auto ev_c = compute_eigenvalues<2, double>(current_error(A, C, result.M)).values;
        CHECK(real_pair_is(ev_c, 0.3, 0.4));
    }

    TEST_CASE("design::observer handles complex-conjugate pole pairs") {
        constexpr Matrix A{{1.0, 0.1}, {0.0, 1.0}};
        constexpr Matrix C{{1.0, 0.0}};

        const auto result = design::observer(observer_plant<2, 1>(A, C), design::ObserverPoles{damp::complex{0.5, 0.2}, damp::complex{0.5, -0.2}});
        REQUIRE(result.success);

        // Gain must be real (conjugate pairs cancel imaginary parts).
        const Matrix<2, 2> A_err = A - result.L * C;
        const auto         ev = compute_eigenvalues<2, double>(A_err).values;
        // Both eigenvalues share real part 0.5 and |imag| 0.2.
        CHECK(ev[0].real() == doctest::Approx(0.5).epsilon(1e-9));
        CHECK(ev[1].real() == doctest::Approx(0.5).epsilon(1e-9));
        CHECK(std::abs(ev[0].imag()) == doctest::Approx(0.2).epsilon(1e-9));

        const auto ev_c = compute_eigenvalues<2, double>(current_error(A, C, result.M)).values;
        CHECK(ev_c[0].real() == doctest::Approx(0.5).epsilon(1e-9));
        CHECK(ev_c[1].real() == doctest::Approx(0.5).epsilon(1e-9));
        CHECK(std::abs(ev_c[0].imag()) == doctest::Approx(0.2).epsilon(1e-9));
    }

    TEST_CASE("multi-output observer places error poles (NY > 1)") {
        // 3 states, 2 measured outputs — the dual place() path that Ackermann could not do.
        constexpr Matrix A{{1.0, 0.1, 0.0}, {0.0, 1.0, 0.1}, {0.0, 0.0, 1.0}};
        constexpr Matrix C{{1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}};

        const auto result = design::observer(observer_plant<3, 2>(A, C), design::ObserverPoles{0.2, 0.3, 0.4});
        REQUIRE(result.success);

        const Matrix<3, 3> A_err = A - result.L * C;
        const auto         ev = compute_eigenvalues<3, double>(A_err).values;
        // Match the requested spectrum {0.2, 0.3, 0.4} as a set.
        double sum = 0.0;
        double prod = 1.0;
        for (size_t i = 0; i < 3; ++i) {
            CHECK(ev[i].imag() == doctest::Approx(0.0).epsilon(1e-9));
            sum += ev[i].real();
            prod *= ev[i].real();
        }
        CHECK(sum == doctest::Approx(0.9).epsilon(1e-9));    // 0.2 + 0.3 + 0.4
        CHECK(prod == doctest::Approx(0.024).epsilon(1e-9)); // 0.2 * 0.3 * 0.4
        CHECK(result.is_stable());

        // The current form: the same spectrum for (I − M C) A.
        const auto ev_c = compute_eigenvalues<3, double>(current_error(A, C, result.M)).values;
        double     sum_c = 0.0;
        double     prod_c = 1.0;
        for (size_t i = 0; i < 3; ++i) {
            CHECK(ev_c[i].imag() == doctest::Approx(0.0).epsilon(1e-9));
            sum_c += ev_c[i].real();
            prod_c *= ev_c[i].real();
        }
        CHECK(sum_c == doctest::Approx(0.9).epsilon(1e-9));
        CHECK(prod_c == doctest::Approx(0.024).epsilon(1e-9));
    }

    TEST_CASE("multi-output observer places a repeated pole beside a complex pair") {
        // Dual of a 4-state, 2-input placement: with a pair beside the repeat at −2.
        constexpr Matrix          A{{0.0, 0.0, 0.0, 1.0}, {1.0, 0.0, 0.0, 2.0}, {0.0, 1.0, 0.0, 3.0}, {0.0, 0.0, 1.0, 4.0}};
        constexpr Matrix          C{{0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 1.0}};
        const StateSpace<4, 1, 2> sys{.A = A, .C = C, .Ts = 1.0}; // z-plane, the placement's spectrum anywhere
        const auto                result = design::observer(sys, design::ObserverPoles{damp::complex<double>{-2.0, 0.0}, damp::complex<double>{-2.0, 0.0}, damp::complex<double>{-1.0, 1.0}, damp::complex<double>{-1.0, -1.0}});
        REQUIRE(result.success);
        const auto ev = compute_eigenvalues<4, double>(A - (result.L * C)).values;
        int        at_minus_two = 0;
        for (size_t i = 0; i < 4; ++i) {
            if (damp::abs(ev[i] - damp::complex<double>{-2.0, 0.0}) < 1e-6) {
                ++at_minus_two;
            }
        }
        CHECK(at_minus_two == 2);
    }

    TEST_CASE("single-output observer places nearly repeated poles") {
        // The dual of a single-input cluster: the gain is unique, so the cluster at 0.5 is placed.
        constexpr Matrix A{{1.0, 0.1, 0.0}, {0.0, 1.0, 0.1}, {0.0, 0.0, 1.0}};
        constexpr Matrix C{{1.0, 0.0, 0.0}};
        const auto       result = design::observer(observer_plant<3, 1>(A, C), design::ObserverPoles{0.5, 0.5 * (1.0 + 1e-9), 0.5 * (1.0 + 2e-9)});
        REQUIRE(result.success);
        const Matrix<3, 3> A_err = A - (result.L * C);
        CHECK(A_err.trace() == doctest::Approx(1.5).epsilon(1e-8)); // (z − 0.5)³
        CHECK(det(A_err) == doctest::Approx(0.125).epsilon(1e-8));
    }

    TEST_CASE("unobservable system reports failure") {
        // C sees only state 0; state 1 is decoupled and unobservable.
        constexpr Matrix A{{1.0, 0.0}, {0.0, 1.0}};
        constexpr Matrix C{{1.0, 0.0}};

        const auto result = design::observer(observer_plant<2, 1>(A, C), design::ObserverPoles{0.3, 0.4});
        CHECK_FALSE(result.success);
        CHECK(result.status == design::DesignStatus::not_placeable);
    }

    TEST_CASE("result carries the plant and the achieved poles; the runtime deduces from it") {
        constexpr StateSpace sys{
            .A = Matrix{{1.0, 0.1}, {0.0, 1.0}},
            .B = Matrix{{0.005}, {0.1}},
            .C = Matrix{{1.0, 0.0}},
            .Ts = 0.1,
        };
        constexpr auto result = design::observer(sys, design::ObserverPoles{0.3, 0.4});
        static_assert(result.success);
        static_assert(result.sys.Ts == 0.1);

        // e is eig(A − LC) from the gain, sorted here for the comparison.
        const double e0 = damp::min(result.e[0].real(), result.e[1].real());
        const double e1 = damp::max(result.e[0].real(), result.e[1].real());
        CHECK(e0 == doctest::Approx(0.3).epsilon(1e-9));
        CHECK(e1 == doctest::Approx(0.4).epsilon(1e-9));

        static constinit FixedGainObserver observer{result.as<float>()}; // no plant passed again
        static_assert(std::is_same_v<decltype(observer), FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float>>);
        CHECK(observer.valid());
        CHECK(observer.gains()(1, 0) == doctest::Approx(static_cast<float>(result.M(1, 0)))); // the runtime holds M
        CHECK((sys.A * result.M - result.L).norm() < 1e-12);
    }

    TEST_CASE("continuous plant with a trailing Ts: ZOH model, z = e^{s Ts} poles") {
        constexpr StateSpace plant{
            .A = Matrix{{0.0, 1.0}, {0.0, 0.0}},
            .B = Matrix{{0.0}, {1.0}},
            .C = Matrix{{1.0, 0.0}},
        };
        constexpr double Ts = 0.01;
        const auto       sampled = design::observer(plant, Ts, design::ObserverPoles{-20.0, -30.0});
        REQUIRE(sampled.success);
        CHECK(sampled.sys.Ts == doctest::Approx(Ts));

        const auto plant_d = *discretize(plant, Ts, DiscretizationMethod::ZOH);
        const auto direct = design::observer(plant_d, design::ObserverPoles{std::exp(-20.0 * Ts), std::exp(-30.0 * Ts)});
        REQUIRE(direct.success);
        CHECK(sampled.L(0, 0) == doctest::Approx(direct.L(0, 0)).epsilon(1e-9));
        CHECK(sampled.L(1, 0) == doctest::Approx(direct.L(1, 0)).epsilon(1e-9));
        CHECK(sampled.M(1, 0) == doctest::Approx(direct.M(1, 0)).epsilon(1e-9));

        // A continuous plant has no current form: the discrete form refuses it.
        CHECK(design::observer(plant, design::ObserverPoles{-20.0, -30.0}).status == design::DesignStatus::invalid_sample_time);

        // A discrete plant is already sampled: a Ts is refused, not applied twice.
        const auto twice = design::observer(plant_d, Ts, design::ObserverPoles{-20.0, -30.0});
        CHECK_FALSE(twice.success);
        CHECK(twice.status == design::DesignStatus::invalid_sample_time);
    }

    TEST_CASE("observer estimate converges to the true state") {
        constexpr Matrix A{{1.0, 0.1}, {0.0, 1.0}};
        constexpr Matrix B{{0.005}, {0.1}};
        constexpr Matrix C{{1.0, 0.0}};
        const StateSpace sys{
            .A = A,
            .B = B,
            .C = C,
            .D = Matrix<1, 1>::zeros(),
            .Ts = 0.1
        };

        const auto result = design::observer(sys, design::ObserverPoles{0.2, 0.3});
        REQUIRE(result.success);

        FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double> observer(result);
        CHECK(observer.reset(ColVec{0.0, 0.0}));

        ColVec       x{1.0, -0.5}; // unknown true state
        const ColVec u{0.1};

        for (int k = 0; k < 60; ++k) {
            x = A * x + B * u; // the input over the last period moved the plant
            const ColVec<1> y = C * x;
            observer.step(y, u); // predict with u, then correct with the reading
        }

        const auto xhat = observer.state();
        CHECK(xhat(0, 0) == doctest::Approx(x(0, 0)).epsilon(1e-4));
        CHECK(xhat(1, 0) == doctest::Approx(x(1, 0)).epsilon(1e-4));
    }

    TEST_CASE("a singular A (a delay state): M placed on (A, C A), the delay state's mode pinned at z = 0") {
        // x⁺ = 0.9 x + 0.1 v, v⁺ = u: v is the command sent last period, so A has a zero row.
        constexpr Matrix A{{0.9, 0.1}, {0.0, 0.0}};
        constexpr Matrix B{{0.0}, {1.0}};
        constexpr Matrix C{{1.0, 0.0}};
        const StateSpace sys{.A = A, .B = B, .C = C, .Ts = 0.1};

        const auto result = design::observer(sys, design::ObserverPoles{0.0, 0.3});
        REQUIRE(result.success);
        CHECK((A * result.M - result.L).norm() < 1e-12); // L = A M
        CHECK(real_pair_is(result.e, 0.0, 0.3));
        const auto ev_c = compute_eigenvalues<2, double>(current_error(A, C, result.M)).values;
        CHECK(real_pair_is(ev_c, 0.0, 0.3));
        const auto ev_p = compute_eigenvalues<2, double>(A - result.L * C).values;
        CHECK(real_pair_is(ev_p, 0.0, 0.3));

        // The estimate converges.
        FixedGainObserver observer{result};
        ColVec            x{0.4, -0.2};
        for (int k = 0; k < 40; ++k) {
            const ColVec<1> u{0.2 * damp::sin(0.3 * k)};
            x = A * x + B * u;
            observer.step(C * x, u);
        }
        CHECK((observer.state() - x).norm() < 1e-12);

        // The delay state's mode is unobservable through C A: a pole anywhere else is not placeable.
        const auto pinned = design::observer(sys, design::ObserverPoles{0.2, 0.3});
        CHECK_FALSE(pinned.success);
        CHECK(pinned.status == design::DesignStatus::not_placeable);
        CHECK(pinned.M.norm() == 0.0);
        CHECK(pinned.L.norm() == 0.0);
    }

    TEST_CASE("a well-conditioned A takes the solve A M = L: e, the runtime's poles, at the placed ones") {
        constexpr Matrix A{{1.0, 0.1}, {0.0, 1.0}};
        constexpr Matrix C{{1.0, 0.0}};
        CHECK(design::detail::solvable_for_innovation_gain(A));

        const auto result = design::observer(observer_plant<2, 1>(A, C), design::ObserverPoles{0.3, 0.4});
        REQUIRE(result.success);
        const double kappa = one_norm(A) * one_norm(*solve(A, Matrix<2, 2>::identity()));
        const double tol = 256.0 * 2.0 * kappa * damp::eps<double>();
        const double lo = damp::min(result.e[0].real(), result.e[1].real());
        const double hi = damp::max(result.e[0].real(), result.e[1].real());
        CHECK(damp::abs(lo - 0.3) <= tol);
        CHECK(damp::abs(hi - 0.4) <= tol);
        CHECK(damp::abs(result.e[0].imag()) <= tol);
        CHECK(damp::abs(result.e[1].imag()) <= tol);
        CHECK((A * result.M - result.L).norm() <= tol * result.L.norm()); // L = A M to rounding: the solve
    }

    TEST_CASE("an ill-conditioned A (a mode much faster than the sample): M placed on (A, C A), never solved") {
        // κ₁(A) = 0.9 / 1e-12 = 9e11 > 1/√ε ≈ 6.7e7: A M = L would lose M's digits along the fast
        // mode, so M is placed directly on (A, C A).
        constexpr Matrix A{{0.9, 0.0}, {0.0, 1e-12}};
        constexpr Matrix B{{1.0}, {1.0}};
        constexpr Matrix C{{1.0, 1.0}}; // sees both states
        const StateSpace sys{.A = A, .B = B, .C = C, .Ts = 0.1};
        CHECK_FALSE(design::detail::solvable_for_innovation_gain(A));

        //! a pole near 0 for the fast mode: M bounded, e at the request
        const auto fast = design::observer(sys, design::ObserverPoles{0.5, 0.0});
        REQUIRE(fast.success);
        // L = A M: the direct placement forms L as this product, which a build with fused multiply-adds
        // may round differently here, so to n·ε·‖A‖‖M‖.
        CHECK((A * fast.M - fast.L).norm() <= 2.0 * eps<double>() * A.norm() * fast.M.norm());
        CHECK(fast.M.norm() < 2.0 / C.norm()); // comparable to 1/‖C‖: M = [4/9, 5/9]
        CHECK(fast.M(0, 0) == doctest::Approx(4.0 / 9.0).epsilon(1e-12));
        CHECK(fast.M(1, 0) == doctest::Approx(5.0 / 9.0).epsilon(1e-12));
        CHECK(real_pair_is(fast.e, 0.5, 0.0));
        const auto ev_c = compute_eigenvalues<2, double>(current_error(A, C, fast.M)).values;
        CHECK(real_pair_is(ev_c, 0.5, 0.0)); // e is the runtime's eig((I − M C) A)

        // The float runtime: the estimate converges with no amplified rounding along the fast mode.
        FixedGainObserver observer{fast.as<float>()};
        ColVec            x{0.4, -0.2};
        double            scale = x.norm();
        for (int k = 0; k < 40; ++k) {
            const ColVec<1> u{0.2 * damp::sin(0.3 * k)};
            x = A * x + B * u;
            scale = damp::max(scale, x.norm());
            observer.step((C * x).as<float>(), u.as<float>());
        }
        CHECK((observer.state().as<double>() - x).norm() <= 64.0 * static_cast<double>(damp::eps<float>()) * scale);
    }

    TEST_CASE("a slow pole requested for a mode the plant forgets: the gain it demands, or not_placeable") {
        // A = diag(0.9, λ), C = [1 1]: det((I − M C) A) = 0.9 λ (1 − C M) must equal 0.5 · 0.4, so
        // C M ≈ −0.2 / (0.9 λ). No bounded gain moves the fast mode's current-form pole away from 0.
        // The placement on (A, C A) starts refusing between λ = 1e-12 and 1e-13 (its rank test
        // on the eigenvectors is 64·NX·ε relative); λ = 1e-12 sits at that edge, so the two cases
        // below are taken clear of it on either side.
        constexpr Matrix C{{1.0, 1.0}};

        //! λ = 1e-10 (κ₁(A) = 9e9: the direct placement): the pair (A, C A) is still observable in
        //! double, so the request is honoured with a gain of order 1/λ.
        constexpr Matrix A{{0.9, 0.0}, {0.0, 1e-10}};
        CHECK_FALSE(design::detail::solvable_for_innovation_gain(A));
        const auto slow = design::observer(observer_plant<2, 1>(A, C), design::ObserverPoles{0.5, 0.4});
        REQUIRE(slow.success);
        CHECK(slow.M.norm() > 0.1 / 1e-10);
        const double kappa = one_norm(A) * one_norm(*solve(A, Matrix<2, 2>::identity()));
        const double tol = 64.0 * kappa * damp::eps<double>(); // the placement's rounding on the nearly unobservable mode
        const double lo = damp::min(slow.e[0].real(), slow.e[1].real());
        const double hi = damp::max(slow.e[0].real(), slow.e[1].real());
        CHECK(damp::abs(lo - 0.4) <= tol);
        CHECK(damp::abs(hi - 0.5) <= tol);

        //! λ = e^{−62}, below ε against the slow mode: the fast mode is numerically unobservable
        //! through C A, so the placement refuses. A pole near 0 for it is placed with M bounded.
        const Matrix<2, 2> A62{{0.9, 0.0}, {0.0, damp::exp(-62.0)}};
        const auto         refused = design::observer(observer_plant<2, 1>(A62, C), design::ObserverPoles{0.5, 0.4});
        CHECK_FALSE(refused.success);
        CHECK(refused.status == design::DesignStatus::not_placeable);
        CHECK(refused.M.norm() == 0.0);
        CHECK(refused.L.norm() == 0.0);
        const auto placed = design::observer(observer_plant<2, 1>(A62, C), design::ObserverPoles{0.5, 0.0});
        REQUIRE(placed.success);
        CHECK(placed.M.norm() < 2.0 / C.norm());
        CHECK(real_pair_is(placed.e, 0.5, 0.0));
    }

    TEST_CASE("the current form on design::kalman's gain: error poles of (I − M C) A, and the estimate converges") {
        StateSpace<2, 1, 1, double, 2, 1> sys{};
        sys.A = {{1.0, 0.1}, {0.0, 1.0}};
        sys.B = {{0.005}, {0.1}};
        sys.C = {{1.0, 0.0}};
        sys.Ts = 0.1;
        const auto kf = design::kalman(sys, design::KalmanNoise{.Q = Matrix<2, 2>::identity() * 1e-3, .R = 1e-2});
        REQUIRE(kf.success);

        FixedGainObserver obs{kf};
        static_assert(std::is_same_v<decltype(obs), FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double, damp::detail::HeldObserver<damp::detail::ObserverParts::box | damp::detail::ObserverParts::anchor | damp::detail::ObserverParts::whitener>>>); // a Kalman design's: its NIS
        CHECK((obs.gains() - kf.M).norm() == 0.0);
        const auto ev = compute_eigenvalues<2, double>(current_error(sys.A, sys.C, kf.M)).values;
        CHECK(ev[0].abs() < 1.0);
        CHECK(ev[1].abs() < 1.0);

        ColVec x{1.0, -0.5};
        for (int k = 0; k < 400; ++k) {
            const ColVec u{0.1};
            x = sys.A * x + sys.B * u;
            obs.step(sys.C * x, u);
        }
        CHECK((obs.state() - x).norm() < 1e-9);
    }

    TEST_CASE("from the model and an innovation gain; a continuous model is inert at run time") {
        constexpr StateSpace sys{
            .A = Matrix{{1.0, 0.1}, {0.0, 1.0}},
            .B = Matrix{{0.005}, {0.1}},
            .C = Matrix{{1.0, 0.0}},
            .Ts = 0.1,
        };
        constexpr auto result = design::observer(sys, design::ObserverPoles{0.3, 0.4});
        static_assert(result.success);

        //! the matrices: the same observer as the design's
        FixedGainObserver from_design{result};
        FixedGainObserver from_matrices{sys, result.M};
        static_assert(std::is_same_v<decltype(from_matrices), FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double>>);
        CHECK(from_matrices.valid());
        for (int k = 0; k < 10; ++k) {
            const ColVec<1> y{0.1 * k};
            const ColVec    u{0.5};
            CHECK(within_ulps(from_design.step(y, u), from_matrices.step(y, u), 64.0, 1.0)); // a gain and its A·M from the design, or formed at run time: to rounding
        }

        //! a continuous model is not a sampled observer: valid() false, every reading refused
        FixedGainObserver inert_m{StateSpace{.A = sys.A, .B = sys.B, .C = sys.C}, result.M};
        CHECK_FALSE(inert_m.valid());

        //! the same observer in another scalar
        const FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, float> as_float{from_design};
        CHECK(as_float.state()(0) == doctest::Approx(static_cast<float>(from_design.state()(0))));
    }

    TEST_CASE("design is constexpr-evaluable") {
        constexpr auto result = [] {
            constexpr Matrix A{{1.0, 0.1}, {0.0, 1.0}};
            constexpr Matrix C{{1.0, 0.0}};
            return design::observer(observer_plant<2, 1>(A, C), design::ObserverPoles{0.3, 0.4});
        }();
        static_assert(result.success, "observer design must evaluate at compile time");

        constexpr auto result_f = result.as<float>();
        static_assert(result_f.success);
        CHECK(result_f.success);
    }

    TEST_CASE("set_state clamps the estimate between steps") {
        constexpr Matrix A{{1.0, 0.1}, {0.0, 1.0}};
        constexpr Matrix B{{0.0}, {0.1}};
        constexpr Matrix C{{1.0, 0.0}};
        constexpr Matrix D{{0.0}};
        const StateSpace sys{.A = A, .B = B, .C = C, .D = D, .Ts = 0.1};
        const auto       result = design::observer(sys, design::ObserverPoles{0.3, 0.4});
        REQUIRE(result.success);

        FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, double> obs(result);

        obs.step(ColVec{1.0}, {});
        // Force a non-physical estimate, then clamp it.
        CHECK(obs.set_state(ColVec{99.0, -99.0}));
        CHECK(obs.state()(0, 0) == doctest::Approx(99.0));

        CHECK(obs.set_state(1, 0.0)); // clamp the velocity component
        CHECK(obs.state()(1, 0) == doctest::Approx(0.0));
    }

    TEST_CASE_TEMPLATE("with a disturbance model state() and step() are the estimate [x; d], the anchor added: an anchor that moves does not move them, and set_state takes the same vector", T, float, double) {
        const StateSpace sys{.A = Matrix{{1.0, 0.1}, {0.0, 1.0}}, .B = Matrix{{0.005}, {0.1}}, .C = Matrix{{1.0, 0.0}}, .Ts = 0.1};
        const auto       res = design::observer(sys, design::KalmanNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 1e-3}, design::InputDisturbance{.walk = 1e-2});
        REQUIRE(res.success);
        FixedGainObserver obs{damp::as<T>(res)};
        static_assert(std::is_same_v<decltype(obs.step(ColVec<1, T>{}, ColVec<1, T>{})), ColVec<3, T>>); // the stored state is a deviation from the anchor: the estimate is formed on the call
        static_assert(std::is_same_v<decltype(obs.state()), ColVec<3, T>>);
        static_assert(std::is_same_v<decltype(damp::detail::Access::at_command(obs)), const ColVec<3, T>&>); // the stored deviation, in place: the laws' name for it
        for (int k = 0; k < 40; ++k) {
            const ColVec<3, T> x = obs.step(ColVec{static_cast<T>(0.5)}, ColVec{static_cast<T>(0.2)});
            CHECK(within_ulps(x, obs.state(), T{8}, T{1}));
            CHECK(within_ulps(damp::detail::leading<2>(x), obs.state_estimate(), T{8}, T{1}));
            CHECK(within_ulps(x(2), obs.disturbance_estimate(), T{8}, T{1}));
            obs.anchor(ColVec{static_cast<T>(0.4), T{0}}, ColVec{static_cast<T>(0.1) * static_cast<T>(k % 3)}); // where a law's target puts it
            CHECK(within_ulps(obs.state(), x, T{64}, T{1}));                                                    // the anchor moved, the estimate did not
            CHECK(damp::detail::Access::at_command(obs)(2) == T{0});                                            // the anchor took d: its stored deviation is 0, written and read back
        }
        CHECK(obs.set_state(ColVec{static_cast<T>(0.6), static_cast<T>(-0.1), static_cast<T>(0.3)}));
        CHECK(within_ulps(obs.state_estimate(), ColVec{static_cast<T>(0.6), static_cast<T>(-0.1)}, T{64}, T{1}));
        CHECK(within_ulps(obs.disturbance_estimate(), static_cast<T>(0.3), T{64}, T{1}));
        CHECK(obs.set_state(1, T{0}));       // one entry, in the same units
        CHECK_FALSE(obs.set_state(7, T{5})); // past the state: nothing changes
        CHECK(within_ulps(obs.state(), ColVec{static_cast<T>(0.6), T{0}, static_cast<T>(0.3)}, T{64}, T{1}));
    }
}

namespace {

// A double integrator at Ts = 0.01 with a load on its input, read in position: the Kalman designs with and without a
// box on the load's estimate, and a gain placed on the same model.
constexpr StateSpace          kCart{.A = Matrix{{1.0, 0.01}, {0.0, 1.0}}, .B = Matrix{{0.00005}, {0.01}}, .C = Matrix{{1.0, 0.0}}, .Ts = 0.01};
constexpr design::KalmanNoise kCartNoise{.Q = Matrix{{1e-6, 0.0}, {0.0, 1e-4}}, .R = Matrix{{1e-4}}};
constexpr auto                kLoadWalk = design::InputDisturbance{.walk = Matrix{{1e-4}}};
constexpr auto                kBoxed = design::kalman(kCart, kCartNoise, kLoadWalk, design::DisturbanceLimits{.lower = {-0.5}, .upper = {0.5}});
constexpr auto                kUnboxed = design::kalman(kCart, kCartNoise, kLoadWalk);
constexpr auto                kPlacedBoxed = design::observer(kCart, design::ObserverPoles{0.6, 0.65, 0.7}, kLoadWalk, design::DisturbanceLimits{.upper = {0.5}});
constexpr auto                kPlacedUnboxed = design::observer(kCart, design::ObserverPoles{0.6, 0.65, 0.7}, kLoadWalk);

// Whether an observer reports the NIS, and takes an InnovationGate with a reading.
template<typename O>
constexpr bool reports_nis = requires(const O& o) { o.nis(); };
template<typename O, typename T>
constexpr bool takes_gate = requires(O& o, const ColVec<1, T>& y) { o.update(y, design::InnovationGate<T>{}); };

// νᵀ (C P Cᵀ + H R Hᵀ)⁻¹ ν of a Kalman design, by a solve: the NIS the observer's whitener must give.
template<typename R>
double nis_by_solve(const R& res, const ColVec<1>& nu) {
    const Matrix<1, 1> S = (res.sys.C * res.P * res.sys.C.transpose()) + (res.sys.H * res.R * res.sys.H.transpose());
    return nu(0) * nu(0) / S(0, 0);
}

} // namespace

TEST_SUITE("FixedGainObserver: DisturbanceLimits, NIS, and gate") {
    TEST_CASE("design::kalman and design::observer take a DisturbanceLimits: the result holds the box, and a box that is not one is refused") {
        REQUIRE(kBoxed.success);
        CHECK(kBoxed.limits.disturbance.lower(0) == -0.5);
        CHECK(kBoxed.limits.disturbance.upper(0) == 0.5);
        CHECK_FALSE(damp::detail::bounds_anything(kUnboxed.limits.disturbance));
        REQUIRE(kPlacedBoxed.success);
        CHECK(kPlacedBoxed.limits.disturbance.upper(0) == 0.5);
        CHECK(kBoxed.M == kUnboxed.M); // the box is not part of the gain
        const auto flipped = design::kalman(kCart, kCartNoise, kLoadWalk, design::DisturbanceLimits{.lower = {1.0}, .upper = {-1.0}});
        CHECK(flipped.status == design::DesignStatus::invalid_parameter);
        const auto sampled = design::observer(StateSpace{.A = Matrix{{0.0, 1.0}, {0.0, 0.0}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}}, 0.01, kCartNoise, kLoadWalk, design::DisturbanceLimits{.upper = {0.5}});
        REQUIRE(sampled.success);
        CHECK(sampled.limits.disturbance.upper(0) == 0.5);
        CHECK(damp::as<float>(kBoxed).limits.disturbance.upper(0) == 0.5F);
    }

    TEST_CASE_TEMPLATE("the box holds d̂ on every runtime of the design: dense, Law, ::Tunable, and the recursive filter", T, float, double) {
        // A load of 2 the box holds at 0.5: each runtime's d̂ settles on the box's upper end.
        FixedGainObserver                  dense{damp::as<T>(kBoxed)};
        Law<kBoxed, T>                     law;
        typename Law<kBoxed, T>::Tunable   tunable;
        typename Law<kBoxed, T>::Recursive recursive;
        KalmanFilter                       kf{damp::as<T>(kBoxed)};
        ColVec<3, T>                       x{};
        const ColVec<1, T>                 u{T{0}};
        for (int k = 0; k < 2000; ++k) {
            x = ColVec<3, T>{x(0) + static_cast<T>(0.01) * x(1) + static_cast<T>(0.00005) * T{2}, x(1) + static_cast<T>(0.01) * T{2}, T{0}};
            const ColVec<1, T> y{x(0)};
            dense.predict(u);
            dense.update(y);
            law.predict(u);
            law.update(y);
            tunable.predict(u);
            tunable.update(y);
            recursive.predict(u);
            recursive.update(y);
            kf.predict(u);
            kf.update(y);
            CHECK(dense.disturbance_estimate() <= static_cast<T>(0.5));
            CHECK(recursive.disturbance_estimate() <= static_cast<T>(0.5));
        }
        CHECK(dense.disturbance_estimate() == static_cast<T>(0.5));
        CHECK(law.disturbance_estimate() == static_cast<T>(0.5));
        CHECK(tunable.disturbance_estimate() == static_cast<T>(0.5));
        CHECK(recursive.disturbance_estimate() == static_cast<T>(0.5));
        CHECK(kf.disturbance_estimate() == static_cast<T>(0.5));
        CHECK(law.disturbance_limits().upper[0] == static_cast<T>(0.5));
        CHECK(recursive.disturbance_limits().upper[0] == static_cast<T>(0.5));
    }

    TEST_CASE_TEMPLATE("set_limits takes a DisturbanceLimits, and disturbance_limits() gives it back, on the observer and the KalmanFilter (#701)", T, float, double) {
        const design::DisturbanceLimits d{.lower = T{-3}, .upper = T{0.25}};
        test::check_limits(typename Law<kBoxed, T>::Dense{damp::as<T>(kBoxed)}, d);
        test::check_limits(typename Law<kBoxed, T>::Tunable{}, d);
        test::check_limits(KalmanFilter{damp::as<T>(kBoxed)}, d);
        test::check_limits(KalmanFilter{damp::as<T>(kUnboxed)}, d);                             // unbounded at first
        static_assert(!damp::detail::limits_held<Law<kBoxed, T>, design::DisturbanceLimits<>>); // a constant of the type
    }

    TEST_CASE("set_limits moves the box, refuses one that is not a box, and refuses a box where the observer holds none") {
        FixedGainObserver obs{kBoxed};
        auto              lim = obs.disturbance_limits();
        lim.upper = 0.25;
        REQUIRE(obs.set_limits(lim));
        CHECK(obs.disturbance_limits().upper[0] == 0.25);
        auto flipped = lim;
        flipped.lower = 1.0;
        CHECK_FALSE(obs.set_limits(flipped));
        CHECK(obs.disturbance_limits().upper[0] == 0.25); // nothing changed
        auto nan = lim;
        nan.upper = runtime_nan<double>();
        CHECK_FALSE(obs.set_limits(nan));
        KalmanFilter kf{kBoxed};
        REQUIRE(kf.set_limits(lim));
        CHECK(kf.disturbance_limits().upper[0] == 0.25);
        // A ::Tunable of a design without a box holds none, and one given to it does not compile.
        static_assert(!damp::detail::limits_held<Law<kUnboxed, double>::Tunable, design::DisturbanceLimits<>> && damp::detail::limits_held<Law<kBoxed, double>::Tunable, design::DisturbanceLimits<>>);
        static_assert(sizeof(Law<kBoxed, float>::Tunable) > sizeof(Law<kUnboxed, float>::Tunable));           // the box it has none of
        static_assert(sizeof(Law<kBoxed, float>) == sizeof(Law<kUnboxed, float>) + sizeof(Bounds<1, float>)); // the box a constant of the type, held less the anchor's d, which moves
    }

    TEST_CASE("an observer inside a law holds no box of its own: the law clamps d̂") {
        using Dense = decltype(FixedGainObserver{kUnboxed.as<float>()});
        using InLaw = FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, float, damp::detail::HeldObserver<damp::detail::ObserverParts::none>>; // the filter of an LQG's Law::Dense
        static_assert(std::is_same_v<Dense, FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, float, damp::detail::HeldObserver<damp::detail::ObserverParts::box | damp::detail::ObserverParts::whitener | damp::detail::ObserverParts::anchor>>>);
        static_assert(sizeof(InLaw) < sizeof(Dense)); // no box, no whitener, no NIS, no anchor
    }

    TEST_CASE_TEMPLATE("an observer of a Kalman design reports the NIS and the log-likelihood of each reading, on every store", T, float, double) {
        FixedGainObserver dense{damp::as<T>(kUnboxed)};
        Law<kUnboxed, T>  law;
        CHECK(dense.nis() == T{0});
        CHECK(dense.log_likelihood() == T{0});
        const ColVec<1, T> u{T{0}};
        const ColVec<1, T> y{static_cast<T>(0.013)};
        dense.predict(u);
        law.predict(u);
        const ColVec<1> nu{static_cast<double>(y(0)) - static_cast<double>(dense.state()(0))};
        dense.update(y);
        law.update(y);
        const double eps = std::is_same_v<T, float> ? 1e-4 : 1e-10;
        const double expected = nis_by_solve(kUnboxed, nu);
        CHECK(static_cast<double>(dense.nis()) == doctest::Approx(expected).epsilon(eps));
        CHECK(within_ulps(dense.nis(), law.nis(), T{16}));
        const double S = (kUnboxed.sys.C * kUnboxed.P * kUnboxed.sys.C.transpose())(0, 0) + (kUnboxed.sys.H * kUnboxed.R * kUnboxed.sys.H.transpose())(0, 0);
        const double ll = -0.5 * (expected + std::log(S) + std::log(2.0 * std::numbers::pi));
        CHECK(static_cast<double>(dense.log_likelihood()) == doctest::Approx(ll).epsilon(eps));
        CHECK(within_ulps(dense.log_likelihood(), law.log_likelihood(), T{64}));
    }

    TEST_CASE("the observer's NIS is the recursive filter's at the design's steady state") {
        // Both start at the design's a-priori steady state, P∞ the recursive filter's covariance: the first update reads the same S.
        FixedGainObserver obs{kUnboxed};
        KalmanFilter      kf{kUnboxed};
        const ColVec<1>   y{0.02};
        obs.update(y);
        kf.update(y);
        CHECK(obs.nis() == doctest::Approx(kf.nis()).epsilon(1e-9));
        CHECK(obs.log_likelihood() == doctest::Approx(kf.log_likelihood()).epsilon(1e-9));
        CHECK(obs.state()(0) == doctest::Approx(kf.state()(0)).epsilon(1e-9));
    }

    TEST_CASE_TEMPLATE("a gate rejects a reading whose NIS passes its threshold, with nothing changed; a gate that is not one refuses it", T, float, double) {
        Law<kBoxed, T>     law;
        FixedGainObserver  dense{damp::as<T>(kBoxed)};
        const ColVec<1, T> u{T{0}};
        law.predict(u);
        law.update(ColVec<1, T>{static_cast<T>(0.001)});
        dense.predict(u);
        dense.update(ColVec<1, T>{static_cast<T>(0.001)});
        law.predict(u);
        dense.predict(u);
        const auto         held = law.state();
        const ColVec<1, T> glitch{T{1}}; // a hundred standard deviations of the reading
        law.update(glitch, {.max_nis = static_cast<T>(6.63)});
        dense.update(glitch, u, {.max_nis = static_cast<T>(6.63)});
        CHECK(law.last_status() == UpdateStatus::rejected);
        CHECK(dense.last_status() == UpdateStatus::rejected);
        CHECK(law.state() == held);
        CHECK(within_ulps(law.innovation(), ColVec<1, T>{T{1} - held(0)}, T{4}, T{1})); // the innovation that failed, as the NIS
        CHECK(law.nis() > static_cast<T>(6.63));
        const ColVec<1, T> fine{law.state()(0)};
        law.update(fine, {.max_nis = static_cast<T>(6.63)});
        CHECK(law.last_status() == UpdateStatus::ok);
        CHECK(law.nis() <= static_cast<T>(6.63));
        const auto rejected = dense.innovation();
        for (const T bad : {T{0}, T{-1}, runtime_nan<T>()}) {
            dense.update(fine, {.max_nis = bad});
            CHECK(dense.last_status() == UpdateStatus::refused);
        }
        CHECK(dense.innovation() == rejected); // a refused reading leaves the last one
        dense.reset();
        CHECK(dense.nis() == T{0});
    }

    TEST_CASE_TEMPLATE("step(y, u, gate) is predict and the gated update, and a rejected reading leaves the prediction", T, float, double) {
        Law<kBoxed, T>     law;
        FixedGainObserver  dense{damp::as<T>(kBoxed)};
        const ColVec<1, T> u{static_cast<T>(0.5)};
        const auto         check = [&u](auto& obs) {
            auto by_hand = obs;
            for (const T y : {static_cast<T>(0.001), T{1}}) { // taken, then a glitch
                const auto x = obs.step(ColVec<1, T>{y}, u, {.max_nis = static_cast<T>(6.63)});
                by_hand.predict(u);
                by_hand.update(ColVec<1, T>{y}, u, {.max_nis = static_cast<T>(6.63)});
                CHECK(obs.last_status() == by_hand.last_status());
                CHECK(within_ulps(x, by_hand.state(), T{4}, T{1}));
            }
            CHECK(obs.last_status() == UpdateStatus::rejected);
        };
        check(law);
        check(dense);
    }

    TEST_CASE("sample_time() is the design's, on every store") {
        CHECK(Law<kBoxed, float>{}.sample_time() == static_cast<float>(kBoxed.sys.Ts));
        CHECK(Law<kBoxed, float>::Tunable{}.sample_time() == static_cast<float>(kBoxed.sys.Ts));
        CHECK(FixedGainObserver{kBoxed}.sample_time() == kBoxed.sys.Ts);
        CHECK(Law<kBoxed, float>::Recursive{}.sample_time() == static_cast<float>(kBoxed.sys.Ts));
        CHECK(KalmanFilter{kBoxed}.sample_time() == kBoxed.sys.Ts);
    }

    TEST_CASE("a gain placed or given has no NIS and takes no gate: its type holds no whitener") {
        using Placed = decltype(FixedGainObserver{kPlacedBoxed});
        static_assert(!reports_nis<Placed> && !takes_gate<Placed, double>);
        static_assert(reports_nis<Law<kUnboxed, float>> && takes_gate<Law<kUnboxed, float>, float>);
        static_assert(sizeof(Placed) < sizeof(decltype(FixedGainObserver{kBoxed})));
    }

    TEST_CASE("set_gains(res) takes a redesign's whitener: the NIS follows the new noise") {
        FixedGainObserver obs{kUnboxed};
        const auto        noisier = design::kalman(kCart, design::KalmanNoise{.Q = kCartNoise.Q, .R = Matrix{{4e-4}}}, kLoadWalk);
        REQUIRE(noisier.success);
        FixedGainObserver reference{noisier};
        REQUIRE(obs.set_gains(noisier));
        const ColVec<1> y{0.02};
        obs.update(y, ColVec<1>{0.0});
        reference.update(y, ColVec<1>{0.0});
        CHECK(obs.nis() == doctest::Approx(reference.nis()).epsilon(1e-12));
    }

    TEST_CASE_TEMPLATE("set_gains(res) that its point refuses installs nothing, the whitener included", T, float, double) {
        // A redesign for a noisier sensor, about a point with an entry that is not finite (a result filled by hand):
        // take_point refuses it, and the NIS stays the old design's.
        constexpr design::OperatingPoint kAt{.x = {1.0, 0.0}, .u = {0.0}, .y = {1.0}};
        const auto                       before = design::kalman(kCart, kCartNoise, kAt);
        auto                             noisier = design::kalman(kCart, design::KalmanNoise{.Q = kCartNoise.Q, .R = Matrix{{1.0}}}, kAt);
        REQUIRE(noisier.success);
        noisier.operating_point.x(0) = runtime_nan<double>();
        FixedGainObserver obs{damp::as<T>(before)};
        FixedGainObserver untouched{damp::as<T>(before)};
        CHECK_FALSE(obs.set_gains(noisier));
        for (auto* o : {&obs, &untouched}) {
            o->predict(ColVec<1, T>{T{0}});
            o->update(ColVec<1, T>{static_cast<T>(1.5)});
        }
        CHECK(obs.nis() == untouched.nis());
        CHECK(obs.state() == untouched.state());
    }

    TEST_CASE_TEMPLATE("an observer whose whitener is not finite in its scalar is not valid: no NIS of 0 that passes every gate", T, float, double) {
        // S ≈ 2·10⁻⁸⁰: its whitener, ≈ 7·10³⁹, is finite in double and past a float's range. The Law refuses it at
        // compile time; the dense observer built at run time reports it.
        constexpr auto kFaint = design::kalman(kCart, design::KalmanNoise{.Q = Matrix{{1e-80, 0.0}, {0.0, 1e-80}}, .R = Matrix{{1e-80}}});
        REQUIRE(kFaint.success);
        using Observer = decltype(FixedGainObserver{damp::as<T>(kFaint)});
        const Observer obs{kFaint};
        CHECK(obs.valid() == std::is_same_v<T, double>);
    }

    TEST_CASE_TEMPLATE("nis() is formed when read: the update without a gate stores the innovation alone", T, float, double) {
        // An observer of a Kalman design holds no more than one of a gain placed, of the same sizes: W is a constant of
        // the type, and the NIS of a reading taken or rejected is formed from its innovation.
        static_assert(sizeof(Law<kUnboxed, T>) == sizeof(Law<kPlacedUnboxed, T>));
        FixedGainObserver  obs{damp::as<T>(kUnboxed)};
        const ColVec<1, T> u{T{0}};
        obs.predict(u);
        obs.update(ColVec<1, T>{static_cast<T>(0.002)});
        const T taken = obs.nis();
        CHECK(within_ulps(taken, static_cast<T>(nis_by_solve(kUnboxed, damp::as<double>(obs.innovation()))), T{64}));
        obs.update(ColVec<1, T>{T{1}}, {.max_nis = static_cast<T>(6.63)}); // rejected: its innovation kept, which the NIS whitens
        REQUIRE(obs.last_status() == UpdateStatus::rejected);
        const T rejected = obs.nis();
        CHECK(rejected > static_cast<T>(6.63));
        obs.update(ColVec<1, T>{runtime_nan<T>()}); // refused: the NIS stays the rejected reading's
        REQUIRE(obs.last_status() == UpdateStatus::refused);
        CHECK(obs.nis() == rejected);
        obs.update(ColVec<1, T>{static_cast<T>(0.002)}); // taken: the NIS whitens its innovation
        CHECK(obs.nis() < static_cast<T>(6.63));
        CHECK(obs.log_likelihood() != T{0});
        obs.reset();
        CHECK(obs.nis() == T{0});
        CHECK(obs.log_likelihood() == T{0});
    }

    TEST_CASE_TEMPLATE("set_gains(M) is refused on an observer that reports the NIS, whose S follows the gain; set_gains(res) brings it", T, float, double) {
        FixedGainObserver obs{damp::as<T>(kUnboxed)};
        const auto        M = obs.gains();
        CHECK_FALSE(obs.set_gains(M * T{2}));
        CHECK(obs.gains() == M); // nothing changed
        typename Law<kUnboxed, T>::Tunable tunable;
        CHECK_FALSE(tunable.set_gains(tunable.gains()));
        FixedGainObserver placed{damp::as<T>(kPlacedBoxed)};
        CHECK(placed.set_gains(placed.gains() * T{2})); // a gain placed has no noise: any gain of its own runs
    }

    TEST_CASE_TEMPLATE("the box on d̂ is held less the anchor's d: an update leaves an estimate inside it to the bit", T, float, double) {
        // A load of 1000 the box does not reach, the anchor on it: the dense observer, which holds an unbounded box and
        // clamps into it each update, keeps d̂ bit for bit with one that holds none, and so does one clamped with
        // limit_disturbance each update, as a law clamps its filter's d̂. x̂ agrees to rounding.
        using Unboxed = FixedGainObserver<ObserverShape{.nx = 3, .nu = 1, .ny = 1, .nd = 1}, T, damp::detail::HeldObserver<damp::detail::ObserverParts::whitener | damp::detail::ObserverParts::anchor>>;
        FixedGainObserver  boxed{damp::as<T>(kUnboxed)};
        Unboxed            plain{damp::as<T>(kUnboxed)};
        Unboxed            clamped{damp::as<T>(kUnboxed)};
        const ColVec<1, T> u{T{0}};
        for (auto* o : {&plain, &clamped}) {
            CHECK(o->reset(ColVec<2, T>{}, ColVec<1, T>{T{1000}}));
            o->anchor(ColVec<2, T>{}, u);
        }
        CHECK(boxed.reset(ColVec<2, T>{}, ColVec<1, T>{T{1000}}));
        boxed.anchor(ColVec<2, T>{}, u);
        const Bounds<1, T> wide{.lower = {T{-1e6}}, .upper = {T{1e6}}};
        for (int k = 0; k < 200; ++k) {
            boxed.predict(u);
            plain.predict(u);
            clamped.predict(u);
            const ColVec<1, T> y{static_cast<T>(1e-4)};
            boxed.update(y);
            plain.update(y);
            clamped.update(y);
            damp::detail::Access::limit_disturbance(clamped, wide);
        }
        CHECK(boxed.disturbance_estimate() == plain.disturbance_estimate());
        CHECK(within_ulps(boxed.state(), plain.state())); // x̂ to rounding: two instantiations of the update may fuse differently (x86-64-v3)
        CHECK(within_ulps(clamped.state(), plain.state()));
    }

    TEST_CASE_TEMPLATE("the box on d̂ holds at its absolute end while the anchor moves, and disturbance_limits() reads it as set", T, float, double) {
        // A load of 2 the box holds at 0.5, the anchor moved to the estimate each tick, as a law moves it.
        FixedGainObserver  dense{damp::as<T>(kBoxed)};
        Law<kBoxed, T>     law;
        ColVec<3, T>       x{};
        const ColVec<1, T> u{T{0}};
        for (int k = 0; k < 2000; ++k) {
            x = ColVec<3, T>{x(0) + static_cast<T>(0.01) * x(1) + static_cast<T>(0.00005) * T{2}, x(1) + static_cast<T>(0.01) * T{2}, T{0}};
            const ColVec<1, T> y{x(0)};
            dense.predict(u);
            dense.update(y);
            dense.anchor(dense.state_estimate(), u);
            law.predict(u);
            law.update(y);
            law.anchor(law.state_estimate(), u);
            CHECK(dense.disturbance_estimate() <= static_cast<T>(0.5) * (T{1} + (T{4} * damp::numeric_limits<T>::epsilon())));
        }
        CHECK(within_ulps(dense.disturbance_estimate(), static_cast<T>(0.5), T{2}));
        CHECK(within_ulps(law.disturbance_estimate(), static_cast<T>(0.5), T{2}));
        CHECK(dense.disturbance_limits().upper[0] == static_cast<T>(0.5));
        CHECK(law.disturbance_limits().upper[0] == static_cast<T>(0.5));
    }
}

namespace {

// A cart, x = [position, speed], read in position, and the same with a load on its input (d̂ last).
constexpr StateSpace                kStartCart{.A = Matrix{{1.0, 0.1}, {0.0, 1.0}}, .B = Matrix{{0.005}, {0.1}}, .C = Matrix{{1.0, 0.0}}, .Ts = 0.1};
constexpr design::KalmanNoise       kStartNoise{.Q = Matrix{{1e-4, 0.0}, {0.0, 1e-2}}, .R = 1e-2};
constexpr auto                      kStartBare = design::kalman(kStartCart, kStartNoise);
constexpr auto                      kStartGiven = design::kalman(kStartCart, kStartNoise, design::InitialEstimate{1.5, -0.25});
constexpr auto                      kStartPlaced = design::observer(kStartCart, design::ObserverPoles{0.5, 0.6}, design::InitialEstimate{1.5, -0.25});
constexpr auto                      kStartLoad = design::kalman(kStartCart, kStartNoise, design::InputDisturbance{.walk = 1e-3}, design::InitialEstimate{1.5, -0.25});
constexpr auto                      kStartLoadD = design::kalman(kStartCart, kStartNoise, design::InputDisturbance{.walk = 1e-3}, design::InitialEstimate{1.5, -0.25, 0.75});
constexpr design::InitialCovariance kStartP0{.P0 = Matrix{{0.5, 0.0}, {0.0, 0.2}}};
constexpr auto                      kStartBoth = design::kalman(kStartCart, kStartNoise, design::InitialEstimate{1.5, -0.25}, kStartP0);
static_assert(kStartBare.success && kStartGiven.success && kStartPlaced.success && kStartLoad.success && kStartLoadD.success && kStartBoth.success);

/** @brief Ticks @p obs off its start: predicts and readings far from it. */
template<typename Obs, typename T>
void move_off(Obs& obs) {
    for (int k = 0; k < 20; ++k) {
        obs.predict(ColVec<1, T>{static_cast<T>(0.5)});
        obs.update(ColVec<1, T>{static_cast<T>(-2.0 + (0.1 * k))});
    }
}

} // namespace

TEST_SUITE("FixedGainObserver and KalmanFilter: the start, InitialEstimate and InitialCovariance (#555)") {
    TEST_CASE_TEMPLATE("the observer starts from InitialEstimate, and reset() returns there after updates moved it; left out, 0", T, float, double) {
        const auto check = [](auto& obs, const ColVec<2, T>& x0) {
            CHECK(within_ulps(obs.state_estimate(), x0, T{2}, T{1}));
            move_off<std::remove_cvref_t<decltype(obs)>, T>(obs);
            CHECK(!within_ulps(obs.state_estimate(), x0, T{2}, T{1}));
            obs.reset();
            CHECK(within_ulps(obs.state_estimate(), x0, T{2}, T{1}));
            CHECK(obs.innovation() == ColVec<1, T>{});
            CHECK(obs.last_status() == UpdateStatus::ok);
        };
        const ColVec<2, T> x0{static_cast<T>(1.5), static_cast<T>(-0.25)};
        {
            FixedGainObserver obs{kStartGiven.as<T>()};
            check(obs, x0);
        }
        {
            FixedGainObserver obs{kStartPlaced.as<T>()};
            check(obs, x0);
        }
        {
            Law<kStartGiven, T> obs;
            check(obs, x0);
        }
        {
            typename Law<kStartGiven, T>::Tunable obs;
            check(obs, x0);
        }
        {
            Law<kStartBare, T> obs;
            check(obs, ColVec<2, T>{});
        }
        {
            FixedGainObserver obs{kStartBare.as<T>()};
            check(obs, ColVec<2, T>{});
        }
    }

    TEST_CASE_TEMPLATE("a disturbance model's d̂ starts from 0, or from the entries after the model's states, and reset() returns there", T, float, double) {
        Law<kStartLoad, T>                  load;
        typename Law<kStartLoadD, T>::Dense load_d{kStartLoadD.as<T>()};
        const ColVec<2, T>                  x0{static_cast<T>(1.5), static_cast<T>(-0.25)};
        CHECK(within_ulps(load.disturbance_estimate(), T{0}, T{2}, T{1}));
        CHECK(within_ulps(load_d.disturbance_estimate(), static_cast<T>(0.75), T{2}, T{1}));
        move_off<Law<kStartLoad, T>, T>(load);
        move_off<typename Law<kStartLoadD, T>::Dense, T>(load_d);
        load.reset();
        load_d.reset();
        CHECK(within_ulps(load.state_estimate(), x0, T{2}, T{1}));
        CHECK(within_ulps(load.disturbance_estimate(), T{0}, T{2}, T{1}));
        CHECK(within_ulps(load_d.state_estimate(), x0, T{2}, T{1}));
        CHECK(within_ulps(load_d.disturbance_estimate(), static_cast<T>(0.75), T{2}, T{1}));
    }

    TEST_CASE_TEMPLATE("the recursive filter starts from x̂₀ and P₀, P∞ left out, and reset() returns to both bit for bit", T, float, double) {
        const auto check = [](auto& kf, const ColVec<2, T>& x0, const Matrix<2, 2, T>& P0) {
            const auto fresh = kf;
            CHECK(within_ulps(kf.state(), x0, T{2}, T{1}));
            CHECK(within_ulps(kf.covariance(), P0, T{16}, T{1}));
            move_off<std::remove_cvref_t<decltype(kf)>, T>(kf);
            CHECK(!within_ulps(kf.covariance(), P0, T{16}, T{1}));
            kf.reset();
            CHECK(kf.state() == fresh.state());
            CHECK(kf.covariance_factor() == fresh.covariance_factor());
            CHECK(kf.innovation() == ColVec<1, T>{});
        };
        const ColVec<2, T> x0{static_cast<T>(1.5), static_cast<T>(-0.25)};
        {
            KalmanFilter kf{kStartBoth.as<T>()};
            check(kf, x0, kStartP0.P0.as<T>());
        }
        {
            typename Law<kStartBoth, T>::Recursive kf;
            check(kf, x0, kStartP0.P0.as<T>());
        }
        {
            KalmanFilter kf{kStartBare.as<T>()};
            check(kf, ColVec<2, T>{}, kStartBare.P.as<T>());
        }
        {
            typename Law<kStartBare, T>::Recursive kf;
            check(kf, ColVec<2, T>{}, kStartBare.P.as<T>());
        }
        {
            // From a model: back to the x0 and P0 it was built with.
            KalmanFilter kf{kStartCart.as<T>(), kStartNoise.as<T>(), design::InitialEstimate{x0}, kStartP0};
            check(kf, x0, kStartP0.P0.as<T>());
        }
    }

    TEST_CASE("a dense or ::Tunable observer holds x̂₀ either way, and on a Law x̂₀ and P₀ are constants of the type, so an InitialEstimate left out costs a Law nothing") {
        static_assert(sizeof(Law<kStartGiven, float>) == sizeof(Law<kStartBare, float>));
        static_assert(sizeof(Law<kStartGiven, float>::Tunable) == sizeof(Law<kStartBare, float>::Tunable)); // x̂₀ a member either way, which set_gains(res) moves
        static_assert(sizeof(Law<kStartGiven, float>::Dense) == sizeof(Law<kStartBare, float>::Dense));     // x̂₀ a member either way
        static_assert(sizeof(Law<kStartBoth, float>::Recursive) == sizeof(Law<kStartBare, float>::Recursive));
        CHECK(true);
    }

    TEST_CASE_TEMPLATE("an InitialEstimate entry that is not finite, or an InitialCovariance that is not a covariance, is refused", T, float, double) {
        const T    nan = runtime_nan<T>();
        const auto bad_x = design::kalman(kStartCart.as<T>(), kStartNoise.as<T>(), design::InitialEstimate{{nan, T{0}}});
        CHECK(bad_x.status == design::DesignStatus::invalid_parameter);
        const auto bad_placed = design::observer(kStartCart.as<T>(), design::ObserverPoles{0.5, 0.6}, design::InitialEstimate{{T{0}, nan}});
        CHECK(bad_placed.status == design::DesignStatus::invalid_parameter);
        const auto bad_p = design::kalman(kStartCart.as<T>(), kStartNoise.as<T>(), design::InitialCovariance{.P0 = Matrix<2, 2, T>{{T{1}, T{0}}, {T{0}, T{-1}}}});
        CHECK(bad_p.status == design::DesignStatus::invalid_parameter);
        const auto nan_p = design::kalman(kStartCart.as<T>(), kStartNoise.as<T>(), design::InitialCovariance{.P0 = Matrix<2, 2, T>{{nan, T{0}}, {T{0}, T{1}}}});
        CHECK(nan_p.status == design::DesignStatus::invalid_parameter);
        const auto nan_upper = design::kalman(kStartCart.as<T>(), kStartNoise.as<T>(), design::InitialCovariance{.P0 = Matrix<2, 2, T>{{T{1}, nan}, {T{0}, T{1}}}});
        CHECK(nan_upper.status == design::DesignStatus::invalid_parameter); // the upper triangle too, which the factor does not read
        const auto lopsided = design::kalman(kStartCart.as<T>(), kStartNoise.as<T>(), design::InitialCovariance{.P0 = Matrix<2, 2, T>{{T{1}, T{5}}, {T{0}, T{1}}}});
        CHECK(lopsided.status == design::DesignStatus::invalid_parameter);                                                             // not symmetric
        const auto fine = design::kalman(kStartCart.as<T>(), kStartNoise.as<T>(), design::InitialCovariance{.P0 = Matrix<2, 2, T>{}}); // P₀ = 0: known exactly
        CHECK(fine.success);
        // reset(x0, P0) refuses a P₀ that is not symmetric, on every store
        const Matrix<2, 2, T> lopsided_p{{T{1}, T{5}}, {T{0}, T{1}}};
        const auto            refuses = [&](auto& kf) {
            const auto kept = kf.state();
            CHECK_FALSE(kf.reset(ColVec<2, T>{}, lopsided_p));
            CHECK(kf.state() == kept);
            CHECK(kf.valid());
        };
        typename Law<kStartBoth, T>::Recursive on_constants;
        refuses(on_constants);
        KalmanFilter on_members{kStartBoth.as<T>()};
        refuses(on_members);
    }

    TEST_CASE_TEMPLATE("an observer built from a model and a gain starts from the x0 it was given, and reset() returns there; without one, 0", T, float, double) {
        const auto         sys = kStartCart.as<T>();
        const auto         M = damp::as<T>(kStartGiven.M);
        const ColVec<2, T> x0{T{1.5}, T{-0.25}};
        FixedGainObserver  started{sys, M, design::InitialEstimate{x0}};
        FixedGainObserver  bare{sys, M};
        static_assert(damp::is_same_v<decltype(started), decltype(bare)>); // one type: x̂₀ is a member either way
        CHECK(started.state_estimate() == x0);
        for (int k = 0; k < 10; ++k) {
            static_cast<void>(started.step(ColVec{static_cast<T>(0.3)}, ColVec{T{1}}));
            static_cast<void>(bare.step(ColVec{static_cast<T>(0.3)}, ColVec{T{1}}));
        }
        CHECK(started.state_estimate() != x0);
        started.reset();
        bare.reset();
        CHECK(started.state_estimate() == x0);
        CHECK(bare.state_estimate() == ColVec<2, T>{});

        const FixedGainObserver bad{sys, M, design::InitialEstimate{T{1}, runtime_nan<T>()}}; // refused as a design refuses it
        CHECK_FALSE(bad.valid());
        CHECK(started.valid());
    }

    TEST_CASE_TEMPLATE("set_gains(res) on a ::Tunable installs a redesign's InitialEstimate, which reset() returns to, as on ::Dense", T, float, double) {
        const auto redesign = damp::as<T>(design::kalman(kStartCart, kStartNoise, design::InitialEstimate{3.0, 1.0}));
        const auto check = [&](auto& obs) {
            CHECK(obs.set_gains(redesign));
            obs.reset();
            CHECK(obs.state_estimate()(0) == doctest::Approx(3.0));
            CHECK(obs.state_estimate()(1) == doctest::Approx(1.0));
        };
        typename Law<kStartGiven, T>::Tunable tunable;
        check(tunable);
        typename Law<kStartGiven, T>::Dense dense{kStartGiven.as<T>()};
        check(dense);
    }
}
