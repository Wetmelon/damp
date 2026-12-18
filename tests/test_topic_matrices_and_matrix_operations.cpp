// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// The example on the site's page of the topic "Matrices and matrix operations": tools/gen_site.py shows
// the lines between the markers, and the checks after them hold what its comments say.

#include <cmath>

#include "damp/control.hpp"
#include "doctest.h"

using namespace damp;

namespace {

// [example]
// A mass on a spring and a damper: x = [position, speed], u = force, y = position
constexpr double kTs = 0.01; // [s]
constexpr Matrix A{{0.0, 1.0}, {-4.0, -0.8}};
constexpr Matrix B{{0.0}, {1.0}};
constexpr Matrix C{{1.0, 0.0}};

// Assemble: the plant with an integrator of the position, [ẋ; ż] = [A 0; C 0] [x; z] + [B; 0] u
constexpr auto Ai = vcat(hcat(A, Matrix<2, 1>{}), hcat(C, Matrix<1, 1>{}));
constexpr auto Bi = vcat(B, Matrix<1, 1>{});

// Solve, don't invert: where a 1 N force holds the mass, A x + B u = 0
constexpr auto x_ss = mat::solve(A, -B); // empty if A were singular; here [0.25; 0]

// Eigenvalues: the poles, −0.4 ± 1.96j, lightly damped
constexpr auto poles = mat::compute_eigenvalues(A);

// A matrix function: the transition over one period, x[k+1] = Φ x[k] with the force at 0
constexpr auto Phi = mat::expm(A * kTs);

// On the target, in float: the matrix converted once, a product each tick
constexpr auto kPhi = Phi->as<float>();

ColVec<2, float> free_response(const ColVec<2, float>& x) {
    return kPhi * x;
}
// [end]

} // namespace

TEST_CASE("Topic example: matrices and matrix operations") {
    static_assert(Ai.rows() == 3 && Ai.cols() == 3 && Bi.rows() == 3);
    CHECK(Ai(2, 0) == 1.0);
    CHECK(Ai(1, 1) == -0.8);
    CHECK(Bi(1, 0) == 1.0);

    static_assert(x_ss.has_value());
    CHECK((*x_ss)(0, 0) == doctest::Approx(0.25));
    CHECK((*x_ss)(1, 0) == doctest::Approx(0.0));

    static_assert(poles.success);
    CHECK(poles.values[0].real() == doctest::Approx(-0.4));
    CHECK(std::abs(poles.values[0].imag()) == doctest::Approx(std::sqrt(4.0 - 0.16)));

    static_assert(Phi.has_value());
    // e^{A Ts} ≈ I + A Ts + (A Ts)²/2 over a period this short
    CHECK((*Phi)(0, 1) == doctest::Approx(kTs - 0.8 * kTs * kTs / 2.0).epsilon(1e-6));

    const auto x1 = free_response(ColVec{1.0f, 0.0f});
    CHECK(x1[0] == doctest::Approx(1.0 - 4.0 * kTs * kTs / 2.0).epsilon(1e-5));
}
