// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <algorithm>
#include <cmath>
#include <type_traits>

#include "damp/design/status.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "delay_state_form.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

/// Double integrator (position, speed), force input, position output.
constexpr StateSpace<2, 1, 1> double_integrator() {
    StateSpace<2, 1, 1> s{};
    s.A(0, 1) = 1.0;
    s.B(1, 0) = 1.0;
    s.C(0, 0) = 1.0;
    return s;
}

/// A sampled input sequence with some structure.
double u_at(int k) {
    return (k < 0) ? 0.0 : std::sin(0.37 * k) + ((k % 7 == 0) ? 1.0 : 0.0);
}

} // namespace

TEST_SUITE("Input delay") {
    TEST_CASE("the delay-state model is exact against the continuous plant for a delay of up to one sample") {
        // θ = 0.4·Ts: during each sample the plant holds u(k−1) for 0.4·Ts, then u(k); the delay state
        // holds u(k−1). θ = Ts: it holds u(k−1) for the whole sample.
        constexpr double Ts = 0.01;
        for (const double frac : {0.4, 1.0}) {
            CAPTURE(frac);
            const auto model = discretize(double_integrator(), Ts, design::InputDelay{frac * Ts});
            REQUIRE(model.has_value());
            static_assert(std::is_same_v<std::remove_cvref_t<decltype(*model)>, StateSpace<3, 1, 1>>);
            ColVec<3> xa{};
            double    p = 0.0;
            double    v = 0.0;
            double    worst = 0.0;
            // Exact double-integrator step over h at constant acceleration a.
            const auto hold = [&](double a, double h) {
                p += (v * h) + (0.5 * a * h * h);
                v += a * h;
            };
            for (int k = 0; k < 300; ++k) {
                worst = std::max({worst, std::abs(xa[0] - p), std::abs(xa[1] - v), std::abs(xa[2] - u_at(k - 1))});
                hold(u_at(k - 1), frac * Ts);
                hold(u_at(k), (1.0 - frac) * Ts);
                xa = model->A * xa + model->B * ColVec<1>{u_at(k)};
            }
            CHECK(worst < 1e-12 * 1e3); // states grow to ~10³ over the run
        }
    }

    TEST_CASE("boundaries 0, 16εTs, Ts−16εTs, Ts: snap, ordinary ZOH on the plant, Γ continuous") {
        constexpr double Ts = 0.01;
        const auto       plain = discretize(double_integrator(), Ts, DiscretizationMethod::ZOH).value();
        const double     snap = 16.0 * eps<double>() * Ts;
        const auto       delayed = [&](double theta) {
            const auto m = discretize(double_integrator(), Ts, design::InputDelay{theta});
            REQUIRE(m.has_value());
            return *m;
        };
        const auto gamma0 = [](const StateSpace<3, 1, 1>& m) { return Matrix<2, 1>(m.B.block<2, 1>(0, 0)); };
        const auto gamma1 = [](const StateSpace<3, 1, 1>& m) { return Matrix<2, 1>(m.A.block<2, 1>(0, 2)); };

        const auto zero = delayed(0.0);
        CHECK((zero.A.block<2, 2>(0, 0) - plain.A).norm() < 1e-15);
        CHECK((gamma0(zero) - plain.B).norm() < 1e-15);
        CHECK(gamma1(zero).norm() < 1e-15);
        CHECK((delayed(0.5 * snap).A - zero.A).norm() == 0.0); // snaps to no delay

        const auto whole = delayed(Ts);
        CHECK(gamma0(whole).norm() < 1e-15);
        CHECK((gamma1(whole) - plain.B).norm() < 1e-15);
        CHECK((delayed(Ts - 0.5 * snap).A - whole.A).norm() == 0.0); // snaps to one sample

        const double gscale = 1.0 + plain.B.norm();
        const auto   tiny = delayed(2.0 * snap); // just outside the zero snap
        CHECK((gamma0(tiny) - plain.B).norm() < 1e-9 * gscale);
        CHECK(gamma1(tiny).norm() < 1e-9 * gscale);
        const auto almost = delayed(Ts - 2.0 * snap);
        CHECK(gamma0(almost).norm() < 1e-9 * gscale);
        CHECK((gamma1(almost) - plain.B).norm() < 1e-9 * gscale);

        // Interior delays stay exact against the held continuous plant, including the ends.
        for (const double frac : {0.0, 2.0 * snap / Ts, 0.5, 1.0 - 2.0 * snap / Ts, 1.0}) {
            CAPTURE(frac);
            const auto model = delayed(frac * Ts);
            ColVec<3>  xa{};
            double     p = 0.0;
            double     v = 0.0;
            double     worst = 0.0;
            const auto hold = [&](double a, double h) {
                p += (v * h) + (0.5 * a * h * h);
                v += a * h;
            };
            for (int k = 0; k < 300; ++k) {
                worst = std::max({worst, std::abs(xa[0] - p), std::abs(xa[1] - v), std::abs(xa[2] - u_at(k - 1))});
                hold(u_at(k - 1), frac * Ts);
                hold(u_at(k), (1.0 - frac) * Ts);
                xa = model.A * xa + model.B * ColVec<1>{u_at(k)};
            }
            CHECK(worst < 1e-12 * 1e3);
        }
    }

    TEST_CASE("no delay leaves the delay state empty; a whole sample is Γ₀ = 0, Γ₁ = Γ; continuous and discrete models agree") {
        constexpr double Ts = 0.01;
        const auto       plain = discretize(double_integrator(), Ts, DiscretizationMethod::ZOH).value();
        for (const double theta : {0.0, Ts}) {
            CAPTURE(theta);
            const auto a = discretize(double_integrator(), Ts, design::InputDelay{theta});
            const auto b = discretize(plain, Ts, design::InputDelay{theta});
            REQUIRE(a.has_value());
            REQUIRE(b.has_value());
            CHECK((a->A - b->A).norm() < 1e-12);
            CHECK((a->B - b->B).norm() < 1e-12);
            CHECK((a->C - b->C).norm() < 1e-12);
            CHECK((a->A.block<2, 2>(0, 0) - plain.A).norm() < 1e-15);
            const Matrix<2, 1> gamma0 = a->B.block<2, 1>(0, 0);
            const Matrix<2, 1> gamma1 = a->A.block<2, 1>(0, 2);
            const Matrix<2, 1> expect0 = (theta == 0.0) ? plain.B : Matrix<2, 1>{};
            const Matrix<2, 1> expect1 = (theta == 0.0) ? Matrix<2, 1>{} : plain.B;
            CHECK((gamma0 - expect0).norm() < 1e-15);
            CHECK((gamma1 - expect1).norm() < 1e-15);
            CHECK(a->B(2, 0) == 1.0); // the delay state loads u(k)
            CHECK(a->A(2, 2) == 0.0);
        }
        // A whole sample with another method: the delay state feeds that method's Γ.
        const auto tustin = discretize(double_integrator(), Ts, DiscretizationMethod::Tustin).value();
        const auto late = discretize(double_integrator(), Ts, design::InputDelay{Ts}, DiscretizationMethod::Tustin);
        REQUIRE(late.has_value());
        CHECK((late->A.block<2, 1>(0, 2) - tustin.B).norm() < 1e-15);
        CHECK(Matrix<2, 1>(late->B.block<2, 1>(0, 0)).norm() == 0.0);
    }

    TEST_CASE("the feedthrough reads the input the plant holds at the sample instant") {
        // y = x + 0.5·u on a first-order lag: with no delay the plant holds u(k) at the sample instant,
        // with any delay in (0, Ts] it still holds u(k−1), the delay state.
        StateSpace<1, 1, 1> lag{};
        lag.A(0, 0) = -1.0;
        lag.B(0, 0) = 1.0;
        lag.C(0, 0) = 1.0;
        lag.D(0, 0) = 0.5;
        constexpr double Ts = 0.1;
        const auto       now = discretize(lag, Ts, design::InputDelay{0.0}).value();
        CHECK(now.D(0, 0) == 0.5);
        CHECK(now.C(0, 1) == 0.0);
        for (const double theta : {0.4 * Ts, Ts}) {
            CAPTURE(theta);
            const auto held = discretize(lag, Ts, design::InputDelay{theta}).value();
            CHECK(held.D(0, 0) == 0.0);
            CHECK(held.C(0, 1) == 0.5);
        }
    }

    TEST_CASE("the delay state is a command already sent: no process noise reaches it") {
        const StateSpace<2, 1, 1, double, 2, 1> plant{.A = double_integrator().A, .B = double_integrator().B, .C = double_integrator().C, .G = Matrix<2, 2>::identity()};
        for (const double theta : {0.004, 0.01}) {
            CAPTURE(theta);
            const auto delayed = discretize(plant, 0.01, design::InputDelay{theta}).value();
            CHECK(delayed.G(2, 0) == 0.0);
            CHECK(delayed.G(2, 1) == 0.0);
            CHECK(delayed.G(0, 0) != 0.0);
        }
    }

    TEST_CASE("the delay state gets no process noise when NW == NX + NU (G is not the square default identity)") {
        const StateSpace<2, 1, 1, double, 3> plant{.A = double_integrator().A, .B = double_integrator().B, .C = double_integrator().C, .G = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}}};
        for (const double theta : {0.0, 0.004, 0.01}) {
            CAPTURE(theta);
            const auto delayed = discretize(plant, 0.01, design::InputDelay{theta}).value();
            CHECK(delayed.G(2, 0) == 0.0);
            CHECK(delayed.G(2, 1) == 0.0);
            CHECK(delayed.G(2, 2) == 0.0);
            CHECK(delayed.G(0, 0) != 0.0);
        }
    }

    TEST_CASE("a delay that cannot be honoured is refused, not silently wrong") {
        const double nan = runtime_nan();
        CHECK_FALSE(discretize(double_integrator(), 0.01, design::InputDelay{0.014}).has_value()); // more than one sample
        CHECK_FALSE(discretize(double_integrator(), 0.01, design::InputDelay{0.02}).has_value());  // two whole samples
        CHECK_FALSE(discretize(double_integrator(), 0.01, design::InputDelay{-0.001}).has_value());
        CHECK_FALSE(discretize(double_integrator(), 0.01, design::InputDelay{nan}).has_value());
        CHECK_FALSE(discretize(double_integrator(), 0.01, design::InputDelay{0.004}, DiscretizationMethod::Tustin).has_value()); // a fraction needs ZOH
        const auto sys_d = discretize(double_integrator(), 0.01, DiscretizationMethod::ZOH).value();
        CHECK_FALSE(discretize(sys_d, 0.01, design::InputDelay{0.004}).has_value()); // a fraction on a discrete model
        CHECK_FALSE(discretize(sys_d, 0.02, design::InputDelay{0.02}).has_value());  // a discrete model at another Ts
        CHECK(discretize(sys_d, 0.01, design::InputDelay{0.01}).has_value());        // a whole sample on a discrete model
        for (const auto method : {DiscretizationMethod::ForwardEuler, DiscretizationMethod::ZOH, DiscretizationMethod::Tustin}) {
            CHECK(discretize(double_integrator(), 0.01, design::InputDelay{0.01}, method).has_value()); // a whole sample: any method
        }
    }

    TEST_CASE("InputDelay<N>: the scalar and the size follow the arguments; the type does not depend on θ") {
        static_assert(std::is_same_v<decltype(design::InputDelay{0.1}), design::InputDelay<1, double>>);
        static_assert(std::is_same_v<decltype(design::InputDelay{0.1F}), design::InputDelay<1, float>>);
        constexpr auto compile_time = discretize(double_integrator(), 0.01, design::InputDelay<3>{0.024});
        static_assert(compile_time.has_value());
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(*compile_time)>, StateSpace<5, 1, 1>>);
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(*discretize(double_integrator(), 0.01, design::InputDelay<3>{0.0}))>, StateSpace<5, 1, 1>>);

        const StateSpace single{.A = {{0.0F, 1.0F}, {0.0F, 0.0F}}, .B = {{0.0F}, {1.0F}}, .C = {{1.0F, 0.0F}}};
        const auto       model = discretize(single, 0.01F, design::InputDelay<2>{0.015F}); // a double delay on a float plant
        REQUIRE(model.has_value());
        CHECK(model->A(0, 3) != 0.0F);                                                                                       // a fraction past one whole sample reads the second delay state
        CHECK(within_ulps(model->A(0, 3), discretize(single, 0.01F, design::InputDelay<2, float>{0.015F})->A(0, 3), 64.0F)); // two calls of one discretization: to rounding
    }

    TEST_CASE("InputDelay<N> against the delay-state form, built apart from discretize") {
        constexpr double Ts = 0.01;
        for (const double periods : {0.0, 0.4, 1.0, 1.4, 2.0, 2.4, 3.0}) {
            CAPTURE(periods);
            const auto model = discretize(double_integrator(), Ts, design::InputDelay<3>{periods * Ts});
            REQUIRE(model.has_value());
            const auto oracle = test::delay_state_form<3>(double_integrator(), Ts, periods * Ts);
            CHECK((model->A - oracle.A).norm() < 1e-15);
            CHECK((model->B - oracle.B).norm() < 1e-15);
            CHECK((model->C - oracle.C).norm() == 0.0);
            CHECK(model->Ts == Ts);
        }
    }

    TEST_CASE("InputDelay<N> is exact against the continuous plant; the delay states hold the inputs sent") {
        // θ = 2.4·Ts: over each sample the plant holds u(k−3) for 0.4·Ts, then u(k−2).
        constexpr double Ts = 0.01;
        constexpr double frac = 0.4;
        const auto       model = discretize(double_integrator(), Ts, design::InputDelay<3>{(2.0 + frac) * Ts});
        REQUIRE(model.has_value());
        ColVec<5>  xa{};
        double     p = 0.0;
        double     v = 0.0;
        double     worst = 0.0;
        const auto hold = [&](double a, double h) {
            p += (v * h) + (0.5 * a * h * h);
            v += a * h;
        };
        for (int k = 0; k < 300; ++k) {
            worst = std::max({worst, std::abs(xa[0] - p), std::abs(xa[1] - v), std::abs(xa[2] - u_at(k - 1)), std::abs(xa[3] - u_at(k - 2)), std::abs(xa[4] - u_at(k - 3))});
            hold(u_at(k - 3), frac * Ts);
            hold(u_at(k - 2), (1.0 - frac) * Ts);
            xa = model->A * xa + model->B * ColVec<1>{u_at(k)};
        }
        CHECK(worst < 1e-12 * 1e3); // states grow to ~10³ over the run
    }

    TEST_CASE("InputDelay<N>: a delay shorter than the capacity leaves the last delay states unread") {
        constexpr double Ts = 0.01;
        const auto       model = discretize(double_integrator(), Ts, design::InputDelay<4>{1.4 * Ts}).value(); // two delay states read, two not
        CHECK(Matrix<2, 1>(model.A.block<2, 1>(0, 2)).norm() != 0.0);
        CHECK(Matrix<2, 1>(model.A.block<2, 1>(0, 3)).norm() != 0.0);
        CHECK(Matrix<2, 2>(model.A.block<2, 2>(0, 4)).norm() == 0.0);
        CHECK(model.A(5, 4) == 1.0); // the chain still shifts
    }

    TEST_CASE("InputDelay<N> with two inputs: a delay state per input per sample, in order") {
        const StateSpace plant{.A = {{-1.0}}, .B = {{1.0, 2.0}}, .C = {{1.0}}};
        constexpr double Ts = 0.1;
        const auto       model = discretize(plant, Ts, design::InputDelay<2>{2.0 * Ts}).value();
        static_assert(std::is_same_v<std::remove_cvref_t<decltype(model)>, StateSpace<5, 2, 1>>);
        const auto plain = discretize(plant, Ts, DiscretizationMethod::ZOH).value();
        CHECK(model.A(0, 3) == plain.B(0, 0)); // the plant reads v(k−2), both inputs
        CHECK(model.A(0, 4) == plain.B(0, 1));
        CHECK(model.A(0, 1) == 0.0);
        CHECK(model.B(1, 0) == 1.0); // the first delay state loads v(k)
        CHECK(model.B(2, 1) == 1.0);
        CHECK(model.A(3, 1) == 1.0); // the second loads the first
        CHECK(model.A(4, 2) == 1.0);
        CHECK(Matrix<1, 2>(model.B.block<1, 2>(0, 0)).norm() == 0.0);
    }

    TEST_CASE("InputDelay<N>: the feedthrough reads the input held at the sample instant") {
        const StateSpace lag{.A = {{-1.0}}, .B = {{1.0}}, .C = {{1.0}}, .D = {{0.5}}};
        constexpr double Ts = 0.1;
        const auto       whole = discretize(lag, Ts, design::InputDelay<3>{2.0 * Ts}).value();
        CHECK(whole.D(0, 0) == 0.0);
        CHECK(whole.C(0, 2) == 0.5); // v(k−2)
        CHECK(whole.C(0, 3) == 0.0);
        const auto part = discretize(lag, Ts, design::InputDelay<3>{2.4 * Ts}).value();
        CHECK(part.D(0, 0) == 0.0);
        CHECK(part.C(0, 2) == 0.0);
        CHECK(part.C(0, 3) == 0.5); // v(k−3): the switch is still to come at the sample instant
        const auto none = discretize(lag, Ts, design::InputDelay<3>{0.0}).value();
        CHECK(none.D(0, 0) == 0.5);
    }

    TEST_CASE("InputDelay<N>: no process noise reaches any delay state") {
        const StateSpace<2, 1, 1, double, 2, 1> plant{.A = double_integrator().A, .B = double_integrator().B, .C = double_integrator().C, .G = Matrix<2, 2>::identity()};
        const auto                              model = discretize(plant, 0.01, design::InputDelay<3>{0.024}).value();
        CHECK(Matrix<3, 2>(model.G.block<3, 2>(2, 0)).norm() == 0.0);
        CHECK(model.G(0, 0) != 0.0);
    }

    TEST_CASE("InputDelay<N>: the capacity and the rules of a fraction") {
        using design::DesignStatus;
        constexpr double Ts = 0.01;
        const double     nan = runtime_nan();
        const auto       sys_d = discretize(double_integrator(), Ts, DiscretizationMethod::ZOH).value();
        CHECK(discretize(double_integrator(), Ts, design::InputDelay<3>{3.0 * Ts}).has_value());
        CHECK(discretize(double_integrator(), Ts, design::InputDelay<3>{3.0 * Ts * (1.0 + (4.0 * eps<double>()))}).has_value()); // roundoff of the product
        CHECK(discretize(double_integrator(), Ts, design::InputDelay<3>{3.01 * Ts}).status == DesignStatus::invalid_parameter);  // past the capacity
        CHECK(discretize(double_integrator(), Ts, design::InputDelay<3>{-0.001}).status == DesignStatus::invalid_parameter);
        CHECK(discretize(double_integrator(), Ts, design::InputDelay<3>{nan}).status == DesignStatus::invalid_parameter);
        CHECK(discretize(double_integrator(), Ts, design::InputDelay<3>{1.4 * Ts}, DiscretizationMethod::Tustin).status == DesignStatus::invalid_parameter); // a fraction needs ZOH
        CHECK(discretize(sys_d, Ts, design::InputDelay<3>{1.4 * Ts}).status == DesignStatus::invalid_sample_time);                                           // a fraction needs the continuous plant
        CHECK(discretize(sys_d, 2.0 * Ts, design::InputDelay<3>{2.0 * Ts}).status == DesignStatus::invalid_sample_time);                                     // a discrete model at another Ts

        const auto a = discretize(double_integrator(), Ts, design::InputDelay<3>{2.0 * Ts});
        const auto b = discretize(sys_d, Ts, design::InputDelay<3>{2.0 * Ts}); // whole samples on a discrete model
        REQUIRE(a.has_value());
        REQUIRE(b.has_value());
        CHECK((a->A - b->A).norm() < 1e-12);
        const auto tustin = discretize(double_integrator(), Ts, DiscretizationMethod::Tustin).value();
        const auto late = discretize(double_integrator(), Ts, design::InputDelay<3>{2.0 * Ts}, DiscretizationMethod::Tustin);
        REQUIRE(late.has_value());
        CHECK((Matrix<2, 1>(late->A.block<2, 1>(0, 3)) - tustin.B).norm() < 1e-15); // whole samples: that method's Γ
    }
}
