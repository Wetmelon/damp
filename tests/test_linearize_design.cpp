// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// design::linearize constant-evaluated into a design (#292), the examples' shape for a nonlinear
// plant: one constexpr model, linearized at compile time, an LQG designed on the linearization
// and deployed as a Law. The Jacobians are the analytic ones within central differences' error,
// and a coordinate the model does not read is an exact 0, which the Law keeps as structure.
//
// Every constant evaluation here must fit clang's default constexpr budget, as a product sketch's
// do: on clang this file builds at that budget, and a g++ build checks it with clang
// (tests/Tupfile.lua, tools/clang_budget_check.sh).

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/controllers/detail/masked_gains.hpp"
#include "damp/controllers/law.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/design/input_limits.hpp"
#include "damp/design/linearization.hpp"
#include "damp/design/status.hpp"
#include "damp/design/steady_state_target.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// A pole on a stage the motor accelerates. x = [p, v, θ, ω]: the stage's position and speed, the
// pole's angle from upright and its rate; u = [a], the stage's acceleration. A point mass at ℓ,
// damped at the pivot: θ̈ = (g sin θ − a cos θ)/ℓ − c ω.
constexpr double kG = 9.81; // [m/s²]
constexpr double kL = 0.4;  // [m]
constexpr double kC = 0.2;  // [1/s]
constexpr double kTs = 0.01;

constexpr ColVec<4, double> stage_pole(const ColVec<4, double>& x, const ColVec<1, double>& u) {
    const auto sc = damp::sincos(x(2));
    return ColVec{x(1), u(0), x(3), (((kG * sc.first) - (u(0) * sc.second)) / kL) - (kC * x(3))};
}

// What the encoders read: the stage's position and the pole's angle, no rate
constexpr ColVec<2, double> encoders(const ColVec<4, double>& x, const ColVec<1, double>& /*u*/) {
    return ColVec{x(0), x(2)};
}

// Upright at rest; and tilted by 0.3 rad, the stage accelerating at g·tan θ, which holds it there
constexpr double      kTilt = 0.3;
inline constexpr auto kUpright = design::linearize(stage_pole, encoders);
inline constexpr auto kTilted = design::linearize(stage_pole, encoders, design::OperatingPoint{.x = {0.0, 0.0, kTilt, 0.0}, .u = {kG * damp::tan(kTilt)}});

// The examples' LQG on the upright linearization: the continuous plant and the sample time, a
// Kalman filter on the two encoders, the stage's position held at r, its acceleration limited
inline constexpr auto kLqg = design::state_feedback(
    kUpright.to_state_space(),
    kTs,
    design::LQRCost{.Q = diag(10.0, 1.0, 50.0, 1.0), .R = 1.0},
    design::KalmanNoise{.Q = diag(0.0, 1e-3, 0.0, 1e-2), .R = diag(1e-8, 1e-6)},
    design::TrackedOutputs{0},
    design::InputLimits{.lower = {-5.0}, .upper = {5.0}}
);

// Central differences step each coordinate by h = ∛ε (relative, at least one unit) and err by
// O(h²) relative to the model's derivatives, here of the order of g/ℓ
constexpr double kStep = damp::cbrt(eps<double>());
constexpr double kTol = 16.0 * kStep * kStep * (kG / kL);

constexpr bool near(double a, double b) {
    return damp::abs(a - b) <= kTol;
}

// Which entries of a Jacobian the model reads: each one held is nonzero, each one not is exactly 0
template<size_t R, size_t C>
constexpr bool has_pattern(const Matrix<R, C, double>& J, const bool (&held)[R][C]) {
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            if ((J(i, j) != 0.0) != held[i][j]) {
                return false;
            }
        }
    }
    return true;
}

// The same, for a Law's pattern of a matrix the design derived from the Jacobian
template<const auto& Pattern, size_t R, size_t C>
constexpr bool holds(const bool (&held)[R][C]) {
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            if ((Pattern(i, j) != PatternEntry::zero) != held[i][j]) {
                return false;
            }
        }
    }
    return true;
}

// ṗ reads v, v̇ reads only a, θ̇ reads ω, ω̇ reads θ, ω and a; the encoders read p and θ
constexpr bool kA[4][4] = {{false, true, false, false}, {false, false, false, false}, {false, false, false, true}, {false, false, true, true}};
constexpr bool kB[4][1] = {{false}, {true}, {false}, {true}};
constexpr bool kCy[2][4] = {{true, false, false, false}, {false, false, true, false}};
constexpr bool kD[2][1] = {{false}, {false}};

// The design's LQG in float, its structure the design's
static constinit Law<kLqg, float> law;

using Filter = detail::ObserverMatrices<kLqg, float>;

} // namespace

TEST_SUITE("Linearize into a design") {
    TEST_CASE("constant-evaluated, the Jacobians are the analytic ones within central differences' error") {
        static_assert(kUpright.success && kTilted.success);

        // Upright the model rests. Tilted, the pole is held but the stage accelerates, v̇ = a: the
        // linearization succeeds and keeps that as its drift, and a design about the point refuses it
        static_assert(kUpright.at_rest() && !kTilted.at_rest());
        static_assert(kTilted.drift(0) == 0.0 && kTilted.drift(1) == kG * damp::tan(kTilt) && kTilted.drift(2) == 0.0);
        static_assert(design::state_feedback(kTilted, kTs, design::LQRCost{.Q = diag(10.0, 1.0, 50.0, 1.0), .R = 1.0}).status == design::DesignStatus::not_at_rest);

        // Upright: θ̈ = (g/ℓ)·θ − a/ℓ − c·ω
        static_assert(near(kUpright.A(0, 1), 1.0) && near(kUpright.A(2, 3), 1.0));
        static_assert(near(kUpright.A(3, 2), kG / kL) && near(kUpright.A(3, 3), -kC));
        static_assert(near(kUpright.B(1, 0), 1.0) && near(kUpright.B(3, 0), -1.0 / kL));
        static_assert(near(kUpright.C(0, 0), 1.0) && near(kUpright.C(1, 2), 1.0));

        // Tilted: ∂θ̈/∂θ = (g cos θ + a sin θ)/ℓ = g/(ℓ cos θ) at a = g·tan θ, and ∂θ̈/∂a = −cos θ/ℓ
        constexpr double c = damp::cos(kTilt);
        static_assert(near(kTilted.A(3, 2), kG / (kL * c)) && near(kTilted.A(3, 3), -kC));
        static_assert(near(kTilted.B(1, 0), 1.0) && near(kTilted.B(3, 0), -c / kL));
        static_assert(kTilted.operating_point.y(0) == 0.0 && kTilted.operating_point.y(1) == kTilt);

        // The design took the upright plant: continuous, with the sample time its own
        static_assert(kUpright.to_state_space().Ts == 0.0);
        static_assert(kLqg.success && kLqg.is_stable());
        CHECK(kLqg.observer.sys.Ts == kTs);
    }

    TEST_CASE("a coordinate the model does not read is an exact 0, and the Law keeps it as structure") {
        static_assert(has_pattern(kUpright.A, kA) && has_pattern(kUpright.B, kB));
        static_assert(has_pattern(kUpright.C, kCy) && has_pattern(kUpright.D, kD));
        static_assert(has_pattern(kTilted.A, kA) && has_pattern(kTilted.B, kB));

        // The filter in the Law reads the encoders through C's two nonzeros, and its model keeps the
        // stage's chain of integrators: the position is read by no row but its own, the speed's
        // row is its own step
        static_assert(holds<detail::nonzero_pattern<Filter::kC>>(kCy));
        static_assert(detail::nonzero_pattern<Filter::kD>.value_count() == 0);
        constexpr bool kAd[4][4] = {{true, true, false, false}, {false, true, false, false}, {false, false, true, true}, {false, false, true, true}};
        static_assert(holds<detail::nonzero_pattern<Filter::kA>>(kAd));

        CHECK(law.valid());
        CHECK(law.limits().input.upper[0] == 5.0f);
    }
}
