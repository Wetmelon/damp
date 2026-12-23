// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/design/detail/target_design.hpp"
#include "damp/design/model_inverse.hpp"
#include "damp/design/status.hpp"
#include "damp/design/tracked_outputs.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/matrix_traits.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "companion_rates.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;

namespace {

/**
 * Two coupled channels, minimum phase: output 0 has relative degree 1 and output 1 relative
 * degree 2; the zeros are 0.5 and −0.3, the poles 0.2 … 0.9. The inputs are mixed by a
 * nonsingular M, and the second channel reads the first one's state.
 */
constexpr StateSpace<5, 2, 2> mimo_minimum_phase() {
    const Matrix A{
        {0.0, 1.0, 0.0, 0.0, 0.0},
        {-0.48, 1.4, 0.0, 0.0, 0.0},
        {0.0, 0.0, 0.0, 1.0, 0.0},
        {0.0, 0.0, 0.0, 0.0, 1.0},
        {0.1, 0.0, 0.126, -0.95, 1.8},
    };
    const Matrix B{{0.0, 0.0}, {1.0, 0.5}, {0.0, 0.0}, {0.0, 0.0}, {-0.3, 1.0}};
    const Matrix C{{-0.5, 1.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.3, 1.0, 0.0}};
    return StateSpace{.A = A, .B = B, .C = C, .Ts = 0.1};
}

/** (z − 2)/((z − 0.5)(z − 0.6)(z + 0.2)): relative degree 2, one zero outside the unit circle. */
constexpr StateSpace<3, 1, 1> siso_nonminimum_phase() {
    return StateSpace{
        .A = Matrix{{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {-0.06, -0.08, 0.9}},
        .B = Matrix{{0.0}, {0.0}, {1.0}},
        .C = Matrix{{-2.0, 1.0, 0.0}},
        .Ts = 0.1,
    };
}

/**
 * (z² − 2z + 2.5)/((z − 0.5)(z − 0.6)(z + 0.2)(z − 0.3)): relative degree 2, a complex pair of
 * zeros 1 ± 1.22i outside the unit circle, which the Schur form holds as one 2×2 block.
 */
constexpr StateSpace<4, 1, 1> siso_complex_zeros() {
    return StateSpace{
        .A = Matrix{{0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 1.0}, {0.018, -0.036, -0.35, 1.2}},
        .B = Matrix{{0.0}, {0.0}, {0.0}, {1.0}},
        .C = Matrix{{2.5, -2.0, 1.0, 0.0}},
        .Ts = 0.1,
    };
}

/** 1/(s(s + 1)(s + 2)) under ZOH at 0.1 s: relative degree 1, sampling zeros at −3.47 and −0.25. */
StateSpace<3, 1, 1> sampled_third_order() {
    const StateSpace plant{
        .A = Matrix{{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, -2.0, -3.0}},
        .B = Matrix{{0.0}, {0.0}, {1.0}},
        .C = Matrix{{1.0, 0.0, 0.0}},
    };
    return *discretize(plant, 0.1);
}

/** 1/((s + 1)(s + 2)), continuous: relative degree 2, so its ZOH model has a sampling zero near −1. */
template<typename T>
constexpr StateSpace<2, 1, 1, T> lag_pair() {
    return StateSpace{
        .A = Matrix{{T{0}, T{1}}, {T{-2}, T{-3}}},
        .B = Matrix{{T{0}}, {T{1}}},
        .C = Matrix{{T{1}, T{0}}},
    };
}

template<size_t N, size_t NX, size_t NU>
struct Trajectory {
    damp::array<ColVec<NX>, N> x{};
    damp::array<ColVec<NU>, N> u{};
    damp::array<ColVec<NU>, N> y{};
};

/** The model's response from rest to an input that runs between samples @p on and @p off. */
template<size_t N, size_t NX, size_t NU, size_t NY>
Trajectory<N, NX, NY> simulate(const StateSpace<NX, NU, NY>& sys, size_t on, size_t off) {
    Trajectory<N, NX, NY> t{};
    ColVec<NX>            x{};
    for (size_t k = 0; k < N; ++k) {
        ColVec<NU> u{};
        if (k > on && k < off) {
            for (size_t i = 0; i < NU; ++i) {
                u(i) = damp::sin((0.3 * static_cast<double>(k)) + static_cast<double>(i)) - (0.5 * static_cast<double>(i));
            }
        }
        t.x[k] = x;
        t.u[k] = u;
        t.y[k] = ColVec<NY>(sys.C * x);
        x = ColVec<NX>((sys.A * x) + (sys.B * u));
    }
    return t;
}

/** y*ₖ … y*ₖ₊NP₋₁, held at the last sample past the end. */
template<size_t NP, size_t N, size_t NY>
damp::array<ColVec<NY>, NP> preview_at(const damp::array<ColVec<NY>, N>& y, size_t k) {
    damp::array<ColVec<NY>, NP> p{};
    for (size_t j = 0; j < NP; ++j) {
        p[j] = y[damp::min(k + j, N - 1)];
    }
    return p;
}

template<size_t N>
constexpr double max_abs(const ColVec<N>& v) {
    double m = 0.0;
    for (size_t i = 0; i < N; ++i) {
        m = damp::max(m, damp::abs(v(i)));
    }
    return m;
}

template<size_t R, size_t C>
constexpr double max_abs(const Matrix<R, C>& M) {
    double m = 0.0;
    for (size_t i = 0; i < R; ++i) {
        for (size_t j = 0; j < C; ++j) {
            m = damp::max(m, damp::abs(M(i, j)));
        }
    }
    return m;
}

/** Run the inverse over @p t and return the largest x* and u* errors against it, up to sample @p last. */
template<size_t NP, size_t N, size_t NX, size_t NU>
damp::array<double, 2> inverse_error(OutputInverse<NX, NU, NP, double>& inv, const Trajectory<N, NX, NU>& t, size_t last) {
    damp::array<double, 2> worst{};
    for (size_t k = 0; k <= last; ++k) {
        const auto p = inv.step(preview_at<NP>(t.y, k));
        worst[0] = damp::max(worst[0], max_abs(ColVec<NX>(p.x - t.x[k])));
        worst[1] = damp::max(worst[1], max_abs(ColVec<NU>(p.u - t.u[k])));
    }
    return worst;
}

template<size_t N, size_t NX, size_t NU>
damp::array<double, 2> trajectory_size(const Trajectory<N, NX, NU>& t) {
    damp::array<double, 2> size{};
    for (size_t k = 0; k < N; ++k) {
        size[0] = damp::max(size[0], max_abs(t.x[k]));
        size[1] = damp::max(size[1], max_abs(t.u[k]));
    }
    return size;
}

/** (z − 1.1)/((z − 0.5)(z − 0.6)(z + 0.2)): relative degree 2, a zero near the unit circle (#490). */
constexpr StateSpace<3, 1, 1> siso_slow_zero() {
    auto sys = siso_nonminimum_phase();
    sys.C(0, 0) = -1.1;
    return sys;
}

/** (z − 1.2)(z + 1.5)(z − 0.5) over the poles of siso_complex_zeros: relative degree 1, two zeros outside. */
constexpr StateSpace<4, 1, 1> siso_three_zeros() {
    auto sys = siso_complex_zeros();
    sys.C = Matrix{{0.9, -1.95, -0.2, 1.0}};
    return sys;
}

/** Two coupled channels of relative degrees 2 and 1 with zeros outside the unit circle, their inputs mixed. */
constexpr StateSpace<6, 2, 2> mimo_nonminimum_phase() {
    return StateSpace{
        .A = Matrix{
            {0.0, 1.0, 0.0, 0.0, 0.0, 0.0},
            {0.0, 0.0, 1.0, 0.0, 0.0, 0.0},
            {-0.06, -0.08, 0.9, 0.0, 0.0, 0.0},
            {0.0, 0.0, 0.0, 0.0, 1.0, 0.0},
            {0.0, 0.0, 0.0, 0.0, 0.0, 1.0},
            {0.4, 0.0, 0.0, -0.02, 0.2, -0.1},
        },
        .B = Matrix{{0.0, 0.0}, {0.0, 0.0}, {1.0, 0.5}, {0.0, 0.0}, {0.0, 0.0}, {-0.3, 1.0}},
        .C = Matrix{{-1.2, 1.0, 0.0, 0.0, 0.0, 0.0}, {0.2, 0.0, 0.0, 0.0, 1.3, 1.0}},
        .Ts = 0.1,
    };
}

/** y and a state ζ₊ = 1.1ζ + b·y that no output shows: the zero 1.1, with ζ in units of 1/b, which acts back on y by @p back. */
constexpr StateSpace<2, 1, 1> hidden_zero(double b, double back) {
    return StateSpace{.A = Matrix{{0.5, back / b}, {b, 1.1}}, .B = Matrix{{1.0}, {0.0}}, .C = Matrix{{1.0, 0.0}}, .Ts = 0.1};
}

struct OutputError {
    double miss{0.0};     ///< Largest |C·x* − y*|
    double rounding{0.0}; ///< What rounding in T can add to it: ε times the size of the terms C·x* sums
};

/**
 * Runs @p res in its own scalar along the reference @p y_ref(i, k), output i at sample k, over
 * @p N samples and returns what C·x* misses it by, formed in double.
 */
template<size_t N, size_t NX, size_t NU, size_t NP, typename T, typename Reference>
OutputError output_error(const StateSpace<NX, NU, NU>& sys, const design::OutputInverseResult<NX, NU, NP, T>& res, const Reference& y_ref) {
    OutputInverse inv{res};
    OutputError   out{};
    for (size_t k = 0; k < N; ++k) {
        damp::array<ColVec<NU, T>, NP> ahead{};
        for (size_t l = 0; l < NP; ++l) {
            for (size_t i = 0; i < NU; ++i) {
                ahead[l][i] = static_cast<T>(y_ref(i, k + l));
            }
        }
        const ColVec<NX> x = damp::as<double>(inv.step(ahead).x);
        for (size_t i = 0; i < NU; ++i) {
            double y = 0.0;
            double terms = 1.0;
            for (size_t j = 0; j < NX; ++j) {
                y += sys.C(i, j) * x[j];
                terms += damp::abs(sys.C(i, j) * x[j]);
            }
            out.miss = damp::max(out.miss, damp::abs(y - static_cast<double>(ahead[0][i])));
            out.rounding = damp::max(out.rounding, 256.0 * static_cast<double>(eps<T>()) * terms);
        }
    }
    return out;
}

/** The largest miss of a step that enters at the end of the preview, over the signs of the references' steps. */
template<size_t NX, size_t NU, size_t NP, typename T>
OutputError step_error(const StateSpace<NX, NU, NU>& sys, const design::OutputInverseResult<NX, NU, NP, T>& res) {
    OutputError worst{};
    for (size_t signs = 0; signs < (size_t{1} << NU); ++signs) {
        const auto e = output_error<(2 * NP) + 20>(sys, res, [signs](size_t i, size_t k) {
            const double step = ((signs >> i) & size_t{1}) != 0 ? -1.0 : 1.0;
            return k >= NP + 5 ? step : 0.0;
        });
        worst.miss = damp::max(worst.miss, e.miss);
        worst.rounding = damp::max(worst.rounding, e.rounding);
    }
    return worst;
}

constexpr double kEps = damp::eps<double>();

/**
 * Three columns of an orthogonal N × N reflector Q: b₀ = Q·e₀, b₂ = Q·e₁ and b₁ = Q·(e₀ + τ·e₁) =
 * b₀ + τ·b₂ up to rounding, so σ₃/σ₁ is roundoff. In the order [b₀, b₁, b₂] every diagonal of an
 * unpivoted QR clears its column's floor; in the order [b₀, b₂, b₁] the last one does not.
 */
template<size_t N>
Matrix<N, 3> hidden_dependency(double tau, bool b1_last) {
    const damp::array<double, 4> w{0.3, -0.5, 0.7, 0.4};
    double                       ww = 0.0;
    for (size_t i = 0; i < N; ++i) {
        ww += w[i] * w[i];
    }
    Matrix<N, 3> B{};
    for (size_t i = 0; i < N; ++i) {
        const double q0 = ((i == 0) ? 1.0 : 0.0) - (2.0 * w[i] * w[0] / ww); // Q(i, 0)
        const double q1 = ((i == 1) ? 1.0 : 0.0) - (2.0 * w[i] * w[1] / ww); // Q(i, 1)
        B(i, 0) = q0;
        B(i, b1_last ? 2 : 1) = q0 + (tau * q1);
        B(i, b1_last ? 1 : 2) = q1;
    }
    return B;
}

constexpr auto kMimoInverse = design::output_inverse<3>(mimo_minimum_phase());
static_assert(kMimoInverse.success);
static_assert(kMimoInverse.relative_degree[0] == 1 && kMimoInverse.relative_degree[1] == 2);
static_assert(kMimoInverse.unstable_zeros == 0);
static_assert(kMimoInverse.output_miss == 0.0);

constexpr auto kSlowZeroInverse = design::output_inverse<3>(siso_slow_zero().as<float>());
static_assert(kSlowZeroInverse.success);
static_assert(kSlowZeroInverse.output_miss > 9.99F && kSlowZeroInverse.output_miss < 10.01F); // missed by 10 times the step (#490)

constexpr auto kMimoFeedforward = design::state_feedforward(mimo_minimum_phase());
static_assert(kMimoFeedforward.success);

} // namespace

TEST_SUITE("Model inverse: plant-inversion feedforward and the stable output inverse") {
    TEST_CASE("state_feedforward recovers the input of a model trajectory") {
        const auto sys = mimo_minimum_phase();
        const auto t = simulate<60>(sys, 3, 40);
        const auto res = design::state_feedforward(sys);
        REQUIRE(res.success);
        const StateFeedforward ff{res};
        double                 worst = 0.0;
        double                 bound = 0.0;
        for (size_t k = 0; k + 1 < 60; ++k) {
            const ColVec<2> u = ff.control(t.x[k], t.x[k + 1]);
            worst = damp::max(worst, max_abs(u - t.u[k]));
            // Rounding of the simulated step and of the two products, in absolute values.
            const double step = (max_abs(sys.A) * max_abs(t.x[k]) * 5.0) + (max_abs(sys.B) * max_abs(t.u[k]) * 2.0);
            bound = damp::max(bound, (max_abs(res.B_pinv) * 5.0 * (step + max_abs(t.x[k]) + max_abs(t.x[k + 1]))) + (max_abs(res.drift) * 5.0 * max_abs(t.x[k])));
        }
        CHECK(worst <= 64.0 * kEps * bound);
        CHECK(worst > 0.0); // the products round: the check is not vacuous
    }

    TEST_CASE("the model inverses tick under constant evaluation") {
        static_assert([] { // B's input back from a step of the model
            const auto             sys = mimo_minimum_phase();
            const StateFeedforward ff{kMimoFeedforward};
            const ColVec           x{0.2, -0.1, 0.4, 0.3, -0.2};
            const ColVec           u{0.7, -1.1};
            return max_abs(ff.control(x, (sys.A * x) + (sys.B * u)) - u) < 1e-12;
        }());
        static_assert([] { // the state that holds the outputs asked for
            OutputInverse inv{kMimoInverse};
            const ColVec  y{0.5, -0.25};
            const auto    p = inv.step({y, y, y});
            return max_abs(mimo_minimum_phase().C * p.x - y) < 1e-12;
        }());
    }

    TEST_CASE("state_feedforward is the least-squares input off the model's range") {
        // x*ₖ₊₁ − A·x*ₖ = B·u + w with w orthogonal to range(B): u is recovered, w ignored.
        const auto             sys = mimo_minimum_phase();
        const StateFeedforward ff{design::state_feedforward(sys)};
        const ColVec           x{0.2, -0.1, 0.4, 0.3, -0.2};
        const ColVec           u{0.7, -1.1};
        const ColVec           w{1.0, 0.0, 0.5, -0.25, 0.0}; // Bᵀw = 0: B's nonzero rows are 1 and 4
        const ColVec<5>        x_next = (sys.A * x) + (sys.B * u) + w;
        const ColVec<2>        got = ff.control(x, x_next);
        CHECK(max_abs(got - u) <= 64.0 * kEps * 4.0);
    }

    TEST_CASE("StateFeedforward::Command names what control returns: a number on one input, else a ColVec (#547)") {
        using Two = StateFeedforward<5, 2, double>;
        using One = StateFeedforward<3, 1, float>;
        static_assert(std::is_same_v<Two::Command, ColVec<2, double>> && std::is_same_v<decltype(Two{}.control(ColVec<5>{}, ColVec<5>{})), Two::Command>);
        static_assert(std::is_same_v<One::Command, float> && std::is_same_v<decltype(One{}.control(ColVec<3, float>{}, ColVec<3, float>{})), One::Command>);
        CHECK(One{}.control(ColVec<3, float>{}, ColVec<3, float>{}) == 0.0f); // no design: 0
    }

    TEST_CASE("state_feedforward refuses a rank-deficient B and a continuous model") {
        const StateSpace alike{
            .A = Matrix<3, 3>::identity() * 0.9,
            .B = Matrix{{1.0, 2.0}, {2.0, 4.0}, {0.0, 0.0}},
            .C = Matrix{{1.0, 0.0, 0.0}},
            .Ts = 0.1,
        };
        CHECK(design::state_feedforward(alike).status == design::DesignStatus::singular);
        auto continuous = mimo_minimum_phase();
        continuous.Ts = 0.0;
        CHECK(design::state_feedforward(continuous).status == design::DesignStatus::invalid_sample_time);
    }

    TEST_CASE_TEMPLATE("A model inverse is valid() with a design it runs, and returns 0 without one", T, float, double) {
        const auto forward = damp::as<T>(design::state_feedforward(mimo_minimum_phase()));
        const auto inverse = damp::as<T>(design::output_inverse<3>(mimo_minimum_phase()));
        REQUIRE(forward.success);
        REQUIRE(inverse.success);
        CHECK(StateFeedforward{forward}.valid());
        CHECK(OutputInverse{inverse}.valid());

        auto failed_forward = forward; // a refused design that kept what it computed
        failed_forward.success = false;
        auto nan_forward = forward;
        nan_forward.B_pinv(0, 0) = runtime_nan<T>();
        for (const auto& bad : {failed_forward, nan_forward}) {
            StateFeedforward ff{bad};
            CHECK_FALSE(ff.valid());
            auto x = ColVec<decltype(forward.drift)::cols(), T>{};
            x(0) = T{1};
            CHECK(ff.control(x, x * T{2}).norm() == T{0});
            CHECK_FALSE(ff.set_gains(bad));
            CHECK_FALSE(ff.valid());
            CHECK(ff.set_gains(forward));
            CHECK(ff.valid());
        }
        auto failed_inverse = inverse;
        failed_inverse.success = false;
        OutputInverse refused{failed_inverse};
        CHECK_FALSE(refused.valid());
        typename decltype(refused)::Preview y{};
        y[0](0) = T{1};
        CHECK(refused.step(y).u.norm() == T{0});
        CHECK(refused.set_gains(inverse));
        CHECK(refused.valid());
    }

    TEST_CASE_TEMPLATE("state_feedforward and output_inverse refuse a B whose dependency hides in the column order", T, float, double) {
        // B = [b₀, b₀ + τ·b₂, b₂] has rank 2. The unpivoted QR kept every |R(j, j)| above its
        // column's floor, and state_feedforward returned success with |B⁺| up to 2·10¹⁶; the
        // same columns as [b₀, b₂, b₁] were refused. Both orders are refused by mat::rank now.
        for (const double tau : {1e-4, 1e-6}) {
            for (const bool b1_last : {false, true}) {
                INFO("tau ", tau, ", b1 last ", b1_last);
                const Matrix<4, 3, T> B = damp::as<T>(hidden_dependency<4>(tau, b1_last));
                const StateSpace      sys{
                    .A = Matrix<4, 4, T>::identity() * T(0.9),
                    .B = B,
                    .C = Matrix<1, 4, T>{{T(1), T(0), T(0), T(0)}},
                    .Ts = T(0.1),
                };
                const auto ff = design::state_feedforward(sys);
                CHECK_FALSE(ff.success);
                CHECK(ff.status == design::DesignStatus::singular);

                // The decoupling matrix of y = x, three outputs of relative degree 1, is B itself.
                const StateSpace square{
                    .A = Matrix<3, 3, T>::identity() * T(0.5),
                    .B = damp::as<T>(hidden_dependency<3>(tau, b1_last)),
                    .C = Matrix<3, 3, T>::identity(),
                    .Ts = T(0.1),
                };
                CHECK(design::output_inverse<3>(square).status == design::DesignStatus::singular);
            }
        }
        // Columns of different sizes are not a dependency.
        const StateSpace scaled{
            .A = Matrix<4, 4, T>::identity() * T(0.9),
            .B = Matrix<4, 3, T>{{T(1), T(0), T(0)}, {T(0), T(1e-3), T(0)}, {T(0), T(0), T(1e3)}, {T(0), T(0), T(0)}},
            .C = Matrix<1, 4, T>{{T(1), T(0), T(0), T(0)}},
            .Ts = T(0.1),
        };
        CHECK(design::state_feedforward(scaled).success);
    }

    TEST_CASE_TEMPLATE("state_feedforward and output_inverse refuse two inputs that act almost alike", T, float, double) {
        // b₀ and b₁ an angle θ apart: κ(B) = cot(θ/2) ≈ 2/θ, and u* keeps ε/θ. Refused past 1/√ε,
        // where half its digits are gone. The unit of the second input (k) changes neither verdict.
        // The outputs x₀ and x₀ + x₁ both read the inputs' common part, so the decoupling matrix has
        // rows θ apart (y = x would not do: the second output alone then gives u₁ to full accuracy).
        const double root = std::sqrt(static_cast<double>(damp::eps<T>()));
        const auto   model = [](double theta, double k) {
            return StateSpace{
                .A = Matrix<2, 2, T>::identity() * T(0.5),
                .B = Matrix<2, 2, T>{{T(1), static_cast<T>(k * std::cos(theta))}, {T(0), static_cast<T>(k * std::sin(theta))}},
                .C = Matrix<2, 2, T>{{T(1), T(0)}, {T(1), T(1)}},
                .Ts = T(0.1),
            };
        };
        for (const double k : {1.0, 1e-5, 1e5}) {
            CAPTURE(k);
            for (const double theta : {1.0, 0.1, 20.0 * root, 5.0 * root}) {
                CAPTURE(theta);
                const auto sys = model(theta, k);
                const auto ff = design::state_feedforward(sys);
                REQUIRE(ff.success);
                CHECK(design::output_inverse<3>(sys).success);
                // B⁺·B·u for u = (1, −1/k), the difference that cancels.
                const ColVec<2, double> Bu{static_cast<double>(sys.B(0, 0)) - (static_cast<double>(sys.B(0, 1)) / k), -static_cast<double>(sys.B(1, 1)) / k};
                for (size_t i = 0; i < 2; ++i) {
                    const double u = (static_cast<double>(ff.B_pinv(i, 0)) * Bu[0]) + (static_cast<double>(ff.B_pinv(i, 1)) * Bu[1]);
                    const double expected = (i == 0) ? 1.0 : -1.0 / k;
                    CHECK(std::fabs(u - expected) <= 8.0 * static_cast<double>(damp::eps<T>()) / theta * std::fabs(expected));
                }
            }
            for (const double theta : {1.5 * root, 0.1 * root}) {
                CAPTURE(theta);
                CHECK(design::state_feedforward(model(theta, k)).status == design::DesignStatus::singular);
                CHECK(design::output_inverse<3>(model(theta, k)).status == design::DesignStatus::singular);
            }
        }
    }

    TEST_CASE("output_inverse recovers x and u of a minimum-phase MIMO model, vector relative degree (1, 2)") {
        const auto sys = mimo_minimum_phase();
        const auto t = simulate<80>(sys, 5, 45);
        const auto res = design::output_inverse<3>(sys, design::TrackedOutputs{{0, 1}});
        REQUIRE(res.success);
        CHECK(res.relative_degree[0] == 1);
        CHECK(res.relative_degree[1] == 2);
        CHECK(res.unstable_zeros == 0);
        CHECK(res.output_miss == 0.0);
        OutputInverse inv{res};
        const auto    err = inverse_error(inv, t, 80 - 3);
        const auto    size = trajectory_size(t);
        CHECK(err[0] <= 1024.0 * kEps * size[0]);
        CHECK(err[1] <= 1024.0 * kEps * (size[1] + (max_abs(res.u_zero) * size[0])));
    }

    TEST_CASE("output_inverse solves a zero outside the unit circle over the preview") {
        const auto sys = siso_nonminimum_phase();
        const auto t = simulate<120>(sys, 40, 70);
        const auto res = design::output_inverse<44>(sys);
        REQUIRE(res.success);
        CHECK(res.relative_degree[0] == 2);
        CHECK(res.unstable_zeros == 1);
        CHECK(res.output_miss == doctest::Approx(damp::pow(0.5, 41.0)).epsilon(1e-9)); // |z|^−(NP − 1 − r)/(z − 1), z = 2
        OutputInverse inv{res};
        const auto    err = inverse_error(inv, t, 120 - 44);
        const auto    size = trajectory_size(t);
        // The preview holds the reference past its end: the bound is output_miss, not ε.
        CHECK(err[0] <= ((32.0 * res.output_miss) + (1024.0 * kEps)) * size[0]);
        CHECK(err[1] <= ((32.0 * res.output_miss) + (1024.0 * kEps)) * (size[1] + (max_abs(res.u_zero) * size[0])));
    }

    TEST_CASE("output_inverse solves a complex pair of zeros outside the unit circle") {
        const auto sys = siso_complex_zeros();
        const auto t = simulate<160>(sys, 60, 90);
        const auto res = design::output_inverse<60>(sys);
        REQUIRE(res.success);
        CHECK(res.relative_degree[0] == 2);
        CHECK(res.unstable_zeros == 2);
        OutputInverse inv{res};
        const auto    err = inverse_error(inv, t, 160 - 60);
        const auto    size = trajectory_size(t);
        CHECK(err[0] <= ((32.0 * res.output_miss) + (1024.0 * kEps)) * size[0]);
        CHECK(err[1] <= ((32.0 * res.output_miss) + (1024.0 * kEps)) * (size[1] + (max_abs(res.u_zero) * size[0])));
    }

    TEST_CASE_TEMPLATE("output_inverse's output_miss is what C·x* misses a step past the preview by", T, float, double) {
        // Designed and run in T. It covers the miss, and is the miss where C·x* shows the jump.
        const auto check = [](const auto& sys, const auto& res) {
            REQUIRE(res.success);
            const double reported = static_cast<double>(res.output_miss);
            const auto   step = step_error(sys, res);
            CAPTURE(reported);
            CAPTURE(step.miss);
            CHECK(step.miss <= (1.001 * reported) + step.rounding);
            CHECK(reported <= (1.001 * step.miss) + step.rounding);
            return reported;
        };
        const auto slow = siso_slow_zero();
        const auto slow_t = damp::as<T>(slow);
        CHECK(check(slow, design::output_inverse<3>(slow_t)) == doctest::Approx(10.0).epsilon(1e-3)); // 1/(z − 1): a step missed by 1000%
        CHECK(check(slow, design::output_inverse<10>(slow_t)) == doctest::Approx(10.0 * damp::pow(1.1, -7)).epsilon(1e-3));
        CHECK(check(slow, design::output_inverse<60>(slow_t)) < 0.05);
        CHECK(check(slow, design::output_inverse<220>(slow_t)) < 2e-8); // below ε in float
        const auto three = siso_three_zeros();
        CHECK(check(three, design::output_inverse<2>(damp::as<T>(three))) > 1.0);
        CHECK(check(three, design::output_inverse<20>(damp::as<T>(three))) < 0.2);
        const auto two = mimo_nonminimum_phase();
        CHECK(check(two, design::output_inverse<3>(damp::as<T>(two))) > 1.0);
        CHECK(check(two, design::output_inverse<40>(damp::as<T>(two))) < 0.01);
    }

    TEST_CASE_TEMPLATE("output_inverse's output_miss covers a complex pair of zeros", T, float, double) {
        const auto sys = siso_complex_zeros();
        const auto check = [&sys](const auto& res) {
            REQUIRE(res.success);
            const auto   step = step_error(sys, res);
            const double reported = static_cast<double>(res.output_miss);
            CHECK(step.miss <= (1.001 * reported) + step.rounding);
            CHECK(reported <= (2.0 * step.miss) + step.rounding);
        };
        check(design::output_inverse<3>(damp::as<T>(sys)));
        check(design::output_inverse<4>(damp::as<T>(sys)));
        check(design::output_inverse<5>(damp::as<T>(sys)));
        check(design::output_inverse<12>(damp::as<T>(sys)));
    }

    TEST_CASE_TEMPLATE("output_inverse's output_miss does not vanish with the units of a state no output shows", T, float, double) {
        // x* jumps along ζ, which C·x* does not show: where ζ hardly acts back on y, C·x* misses by
        // less than 1e-3 of the step, while the plant, under any input, misses by at least
        // |z|^−(NP − 1 − r). The units of ζ change neither.
        constexpr size_t NP = 10;
        const double     least = damp::pow(1.1, -8);
        for (const auto& [b, back] : {damp::array<double, 2>{1.0, 0.3}, damp::array<double, 2>{1e-3, 0.3}, damp::array<double, 2>{1.0, 1e-6}, damp::array<double, 2>{1e-3, 1e-6}}) {
            CAPTURE(b);
            CAPTURE(back);
            const auto sys = hidden_zero(b, back);
            const auto res = design::output_inverse<NP>(damp::as<T>(sys));
            REQUIRE(res.success);
            const auto step = step_error(sys, res);
            CHECK(static_cast<double>(res.output_miss) >= 0.999 * least);
            CHECK(step.miss <= (1.001 * static_cast<double>(res.output_miss)) + step.rounding);
            CHECK((back > 1e-3 || step.miss < 1e-3));
            const auto in_ones = step_error(hidden_zero(1.0, back), design::output_inverse<NP>(damp::as<T>(hidden_zero(1.0, back))));
            CHECK(step.miss == doctest::Approx(in_ones.miss).epsilon(0.1)); // the balance rounds the units to powers of two

            // The plant under a law about (x*, u*) that places both poles at 0.5.
            const double  k1 = 1.6 - 1.0;                // trace A − k₁ = 1
            const double  k2 = ((0.6 * 0.6) + back) / b; // and (1.1 − 0.5)² + back = b·k₂
            OutputInverse inv{res};
            ColVec<2>     x{};
            double        plant_miss = 0.0;
            for (size_t k = 0; k < 120; ++k) {
                damp::array<ColVec<1, T>, NP> ahead{};
                for (size_t l = 0; l < NP; ++l) {
                    ahead[l][0] = (k + l >= NP + 5) ? T{1} : T{0};
                }
                const auto p = inv.step(ahead);
                plant_miss = damp::max(plant_miss, damp::abs(x[0] - static_cast<double>(ahead[0][0])));
                const double u = static_cast<double>(p.u[0]) - (k1 * (x[0] - static_cast<double>(p.x[0]))) - (k2 * (x[1] - static_cast<double>(p.x[1])));
                x = ColVec<2>((sys.A * x) + (sys.B * u));
            }
            CHECK(damp::abs(x[0] - 1.0) < 1e-2); // the law is stable
            CHECK(plant_miss >= 0.99 * least);
        }
    }

    TEST_CASE_TEMPLATE("output_inverse with an output_miss above 1 still follows a slow motion", T, float, double) {
        // Why a short preview succeeds: a step would be missed by twice its size, and this motion
        // of 200 samples by 2% of it. The bound is output_miss times the move within r = 2 samples.
        constexpr size_t NP = 20;
        const auto       sys = siso_slow_zero();
        const auto       res = design::output_inverse<NP>(damp::as<T>(sys));
        REQUIRE(res.success);
        CHECK(res.output_miss > T(1.9));
        const auto move = [](size_t /*i*/, size_t k) {
            const double t = damp::clamp((static_cast<double>(k) - 25.0) / 200.0, 0.0, 1.0);
            return t * t * t * (10.0 - (15.0 * t) + (6.0 * t * t));
        };
        double within_two = 0.0;
        for (size_t k = 0; k < 260; ++k) {
            within_two = damp::max(within_two, move(0, k + 2) - move(0, k));
        }
        const auto e = output_error<280>(sys, res, move);
        CHECK(e.miss <= (static_cast<double>(res.output_miss) * within_two) + e.rounding);
        CHECK(e.miss < 0.02);
    }

    TEST_CASE("output_inverse started with a step already in its preview misses it as a shorter preview would") {
        const auto sys = siso_slow_zero();
        const auto res = design::output_inverse<30>(sys);
        const auto e = output_error<60>(sys, res, [](size_t /*i*/, size_t k) { return k >= 9 ? 1.0 : 0.0; }); // 9 samples ahead
        CHECK(e.miss == doctest::Approx(design::output_inverse<10>(sys).output_miss).epsilon(1e-9));
    }

    TEST_CASE("output_inverse inverts a sampled third-order plant through its sampling zero at −3.47") {
        const auto sys = sampled_third_order();
        const auto t = simulate<200>(sys, 20, 60);
        const auto res = design::output_inverse<30>(sys);
        REQUIRE(res.success);
        CHECK(res.relative_degree[0] == 1);
        CHECK(res.unstable_zeros == 1);
        OutputInverse inv{res};
        const auto    err = inverse_error(inv, t, 200 - 30);
        const auto    size = trajectory_size(t);
        CHECK(err[0] <= ((32.0 * res.output_miss) + (1024.0 * kEps)) * size[0]);
        CHECK(err[1] <= ((32.0 * res.output_miss) + (1024.0 * kEps)) * (size[1] + (max_abs(res.u_zero) * size[0])));

        // The two feedforwards agree: u* is the plant-inversion input between consecutive x*.
        OutputInverse          again{res};
        const StateFeedforward ff{design::state_feedforward(sys)};
        auto                   p = again.step(preview_at<30>(t.y, 0));
        double                 worst = 0.0;
        for (size_t k = 0; k + 30 < 200; ++k) {
            const auto next = again.step(preview_at<30>(t.y, k + 1));
            worst = damp::max(worst, damp::abs(ff.control(p.x, next.x) - p.u(0)));
            p = next;
        }
        CHECK(worst <= ((32.0 * res.output_miss) + (1024.0 * kEps)) * (size[1] + (max_abs(res.u_zero) * size[0])));
    }

    TEST_CASE("output_inverse holds the steady state of design::detail::steady_state_target at rest") {
        const auto sys = sampled_third_order();
        const auto res = design::output_inverse<30>(sys);
        REQUIRE(res.success);
        const auto target = design::detail::steady_state_target(sys, design::TrackedOutputs{});
        REQUIRE(target.success);
        // Per unit output: x_hold is O(1); u_hold carries x_hold's rounding through D*⁻¹ (u_zero).
        const double tol_x = 1024.0 * kEps;
        const double tol_u = 1024.0 * kEps * (1.0 + max_abs(res.u_zero));
        for (size_t i = 0; i < 3; ++i) {
            CHECK(damp::abs(res.x_hold(i, 0) - target.target_y_ref(i, 0)) <= tol_x);
        }
        CHECK(damp::abs(res.u_hold(0, 0) - target.target_y_ref(3, 0)) <= tol_u);

        // A held reference in float: x* = x_hold·y*, the zero dynamics stay at rest.
        OutputInverse<3, 1, 30, float>    inv{res};
        damp::array<ColVec<1, float>, 30> held{};
        for (auto& v : held) {
            v = ColVec{0.25f};
        }
        for (int k = 0; k < 5; ++k) {
            const auto p = inv.step(held);
            CHECK(p.x(0) == doctest::Approx(0.25f));
            CHECK(damp::abs(p.u(0)) <= 1e-6f);
        }
        OutputInverse<3, 1, 30, float> fresh{res};
        CHECK(inv.step(held).x == fresh.step(held).x); // to the bit: their state is still 0
    }

    TEST_CASE("Law<kRes, float>::Tunable runs an output inverse") {
        Law<kMimoInverse, float>::Tunable law{};
        damp::array<ColVec<2, float>, 3>  held{};
        for (auto& v : held) {
            v = ColVec{0.5f, -0.25f};
        }
        const auto p = law.step(held);
        const auto y = damp::as<float>(mimo_minimum_phase().C) * p.x;
        CHECK(y(0, 0) == doctest::Approx(0.5f).epsilon(1e-5));
        CHECK(y(1, 0) == doctest::Approx(-0.25f).epsilon(1e-5));
    }

    TEST_CASE("output_inverse refuses what it cannot invert") {
        // The zero at −1 of a sampled double integrator: no bounded inverse.
        const StateSpace double_integrator{
            .A = Matrix{{0.0, 1.0}, {0.0, 0.0}},
            .B = Matrix{{0.0}, {1.0}},
            .C = Matrix{{1.0, 0.0}},
        };
        CHECK(design::output_inverse<8>(*discretize(double_integrator, 0.01)).status == design::DesignStatus::singular);

        // Two outputs that read the same combination: the decoupling matrix is singular.
        const StateSpace twin{
            .A = Matrix{{0.5, 0.0}, {0.0, 0.6}},
            .B = Matrix<2, 2>::identity(),
            .C = Matrix{{1.0, 1.0}, {2.0, 2.0}},
            .Ts = 0.1,
        };
        CHECK(design::output_inverse<3>(twin).status == design::DesignStatus::singular);

        // An output no input reaches.
        const StateSpace unreached{
            .A = Matrix{{0.5, 0.0}, {0.0, 0.6}},
            .B = Matrix{{1.0}, {0.0}},
            .C = Matrix{{0.0, 1.0}},
            .Ts = 0.1,
        };
        CHECK(design::output_inverse<3>(unreached).status == design::DesignStatus::singular);

        // A preview that ends before the input reaches the output (r = 2 needs NP ≥ 3).
        CHECK(design::output_inverse<2>(siso_nonminimum_phase()).status == design::DesignStatus::invalid_parameter);

        // A continuous model, and controlled outputs out of range or listed twice.
        auto continuous = mimo_minimum_phase();
        continuous.Ts = 0.0;
        CHECK(design::output_inverse<3>(continuous).status == design::DesignStatus::invalid_sample_time);
        CHECK(design::output_inverse<3>(mimo_minimum_phase(), design::TrackedOutputs{{0, 2}}).status == design::DesignStatus::bad_index_lists);
        CHECK(design::output_inverse<3>(mimo_minimum_phase(), design::TrackedOutputs{{1, 1}}).status == design::DesignStatus::bad_index_lists);
    }
}

TEST_SUITE("model inverse: roundoff in A − B·D*⁻¹C* and non-finite models") {
    TEST_CASE("output_inverse in float holds the steady state, states rescaled or not") {
        // A − B·D*⁻¹C* cancels whole entries to roundoff; balancing that noise spread the exponents
        // over decades, so float was refused, and with rescaled states passed the certificate with
        // C·x_hold off the identity by 1.8 %.
        const auto   sys = mimo_minimum_phase();
        Matrix<5, 5> S{};
        Matrix<5, 5> S_inv{};
        const double d[5] = {3.0, 1.0 / 3.0, 7.0, 1.0 / 7.0, 5.0};
        for (size_t i = 0; i < 5; ++i) {
            S(i, i) = d[i];
            S_inv(i, i) = 1.0 / d[i];
        }
        const StateSpace scaled{.A = S_inv * sys.A * S, .B = S_inv * sys.B, .C = sys.C * S, .Ts = 0.1};
        for (const auto& model : {sys.as<float>(), scaled.as<float>()}) {
            const auto inv = design::output_inverse<3>(model);
            REQUIRE(inv.success);
            const Matrix<2, 2, float> Cx = model.C * inv.x_hold;
            CHECK(Cx(0, 0) == doctest::Approx(1.0f).epsilon(1e-4));
            CHECK(Cx(1, 1) == doctest::Approx(1.0f).epsilon(1e-4));
            CHECK(damp::abs(Cx(0, 1)) < 1e-4f);
            CHECK(damp::abs(Cx(1, 0)) < 1e-4f);
        }
    }

    TEST_CASE("state_feedforward refuses a non-finite model with non_finite_model") {
        auto sys = mimo_minimum_phase();
        sys.A(0, 0) = runtime_nan();
        const auto ff = design::state_feedforward(sys);
        CHECK_FALSE(ff.success);
        CHECK(ff.status == design::DesignStatus::non_finite_model);
    }
}

TEST_SUITE("Model inverse: the sampled forms and an input delay") {
    TEST_CASE_TEMPLATE("state_feedforward and output_inverse of a plant sampled at Ts are those of its ZOH model", T, float, double) {
        const auto plant = lag_pair<T>();
        const T    Ts = T{0.125};
        const auto model = *discretize(plant, Ts);

        const auto ff = design::state_feedforward(plant, Ts);
        const auto ff_model = design::state_feedforward(model);
        REQUIRE(ff.success);
        REQUIRE(ff_model.success);
        CHECK(damp::test::within_ulps(ff.B_pinv, ff_model.B_pinv));
        CHECK(damp::test::within_ulps(ff.drift, ff_model.drift));

        const auto inv = design::output_inverse<12>(plant, Ts);
        const auto inv_model = design::output_inverse<12>(model);
        REQUIRE(inv.success);
        REQUIRE(inv_model.success);
        CHECK(inv.relative_degree[0] == 1);
        CHECK(inv.unstable_zeros == inv_model.unstable_zeros);
        CHECK(damp::test::within_ulps(inv.x_hold, inv_model.x_hold, T{64}));
        CHECK(damp::test::within_ulps(inv.u_hold, inv_model.u_hold, T{64}));
        CHECK(damp::test::within_ulps(inv.x_preview, inv_model.x_preview, T{64}));
        CHECK(damp::test::within_ulps(inv.u_preview, inv_model.u_preview, T{64}));
        CHECK(damp::test::within_ulps(inv.zero_dynamics, inv_model.zero_dynamics, T{64}));
    }

    TEST_CASE_TEMPLATE("output_inverse with an InputDelay inverts the plant whose input arrives late", T, float, double) {
        // θ = 1.5 samples: a whole sample, which adds one to the relative degree, then half a
        // sample, which splits each input over two periods and moves the zeros.
        constexpr size_t            NP = 40;
        const auto                  plant = lag_pair<T>();
        const T                     Ts = T{0.125};
        const design::InputDelay<2> late{0.1875};
        const auto                  inv = design::output_inverse<NP>(plant, Ts, late);
        REQUIRE(inv.success);
        static_assert(std::is_same_v<decltype(inv), const design::OutputInverseResult<4, 1, NP, T>>); // [x; v(k−1); v(k−2)]
        CHECK(inv.relative_degree[0] == 2);

        const auto inv_model = design::output_inverse<NP>(*discretize(plant, Ts, late));
        REQUIRE(inv_model.success);
        CHECK(damp::test::within_ulps(inv.x_hold, inv_model.x_hold, T{64}));
        CHECK(damp::test::within_ulps(inv.u_preview, inv_model.u_preview, T{64}));

        // The delayed model's own trajectory, in double: x* carries the inputs on their way.
        const auto                 model = *discretize(lag_pair<double>(), 0.125, design::InputDelay<2>{0.1875});
        const auto                 t = simulate<200>(model, 30, 90);
        OutputInverse<4, 1, NP, T> runtime{inv};
        double                     err_x = 0.0;
        double                     err_u = 0.0;
        for (size_t k = 0; k + NP <= 200; ++k) {
            damp::array<ColVec<1, T>, NP> preview{};
            for (size_t j = 0; j < NP; ++j) {
                preview[j] = damp::as<T>(t.y[damp::min(k + j, size_t{199})]);
            }
            const auto p = runtime.step(preview);
            err_x = damp::max(err_x, max_abs(ColVec<4>(damp::as<double>(p.x) - t.x[k])));
            err_u = damp::max(err_u, max_abs(ColVec<1>(damp::as<double>(p.u) - t.u[k])));
        }
        const auto   size = trajectory_size(t);
        const double tol = (32.0 * static_cast<double>(inv.output_miss)) + (4096.0 * static_cast<double>(eps<T>()));
        CHECK(err_x <= tol * size[0]);
        CHECK(err_u <= tol * (size[1] + (max_abs(Matrix<1, 4>(damp::as<double>(inv.u_zero))) * size[0])));
    }

    TEST_CASE_TEMPLATE("state_feedforward with an InputDelay recovers the input of the plant whose input arrives late", T, float, double) {
        const auto plant = lag_pair<T>();
        const auto ff = design::state_feedforward(plant, T{0.125}, design::InputDelay{0.0625}); // half a sample
        REQUIRE(ff.success);
        static_assert(std::is_same_v<decltype(ff), const design::StateFeedforwardResult<3, 1, T>>); // [x; v(k−1)]

        const auto             model = *discretize(lag_pair<double>(), 0.125, design::InputDelay{0.0625});
        const auto             t = simulate<60>(model, 3, 40);
        const StateFeedforward run{ff};
        double                 worst = 0.0;
        double                 scale = 0.0;
        for (size_t k = 0; k + 1 < 60; ++k) {
            const ColVec<1, T> u = run.control(damp::as<T>(t.x[k]), damp::as<T>(t.x[k + 1]));
            worst = damp::max(worst, damp::abs(static_cast<double>(u(0)) - t.u[k](0)));
            scale = damp::max(scale, max_abs(t.x[k]) + max_abs(t.x[k + 1]));
        }
        const double pinv = max_abs(Matrix<1, 3>(damp::as<double>(ff.B_pinv))) + max_abs(Matrix<1, 3>(damp::as<double>(ff.drift)));
        CHECK(worst <= 256.0 * static_cast<double>(eps<T>()) * pinv * (1.0 + max_abs(model.A)) * scale);
    }

    TEST_CASE("the sampled forms refuse a delay or a preview that does not fit, and a plant in the other domain") {
        const auto plant = lag_pair<double>();
        CHECK(design::output_inverse<12>(plant, 0.125, design::InputDelay<2>{0.3}).status == design::DesignStatus::invalid_parameter);   // θ > N·Ts
        CHECK(design::output_inverse<2>(plant, 0.125, design::InputDelay<2>{0.1875}).status == design::DesignStatus::invalid_parameter); // r = 2 needs NP ≥ 3
        CHECK(design::state_feedforward(plant, 0.125, design::InputDelay{-0.01}).status == design::DesignStatus::invalid_parameter);     // θ < 0
        CHECK(design::state_feedforward(plant, 0.0).status == design::DesignStatus::invalid_sample_time);                                // no Ts
        CHECK(design::state_feedforward(*discretize(plant, 0.125), 0.125).status == design::DesignStatus::invalid_sample_time);          // a discrete plant sampled again
        CHECK(design::output_inverse<12>(*discretize(plant, 0.125), 0.125).status == design::DesignStatus::invalid_sample_time);
        auto broken = plant;
        broken.A(1, 0) = runtime_nan();
        CHECK(design::output_inverse<12>(broken, 0.125).status == design::DesignStatus::non_finite_model);
        CHECK(design::state_feedforward(broken, 0.125).status == design::DesignStatus::non_finite_model);
    }

    TEST_CASE_TEMPLATE("output_inverse keeps its digits on a companion model with slow or fast zeros (#680)", T, float, double) {
        // The model sampled as I + h·A, h = 2^(−6 − shift), so its poles and zeros lie within a few h of 1. The reference is
        // the plant itself, driven from rest by u* alone: x* is its state, and its output the reference.
        constexpr size_t             NP = 256;                                       // the zeros outside have |z| = 1.16, so the preview shows the reference to ε
        const damp::array<double, 6> inside{1.0, 3.25, 5.25, 5.25, 3.25, 1.0};       // near a Butterworth filter's
        const damp::array<double, 6> outside{104.0, 188.0, 169.0, 66.0, -18.0, 1.0}; // (s² − 20s + 104)(s + 1)(s² + s + 1)
        const auto                   move = [](size_t k) {
            const double t = damp::clamp((static_cast<double>(k) - 270.0) / 200.0, 0.0, 1.0);
            return t * t * (3.0 - (2.0 * t));
        };
        const auto worst_error = [&move](const damp::array<double, 6>& zeros, int shift, bool dual) {
            const auto             A = damp::test::companion_at_rate<T>(shift);
            StateSpace<6, 1, 1, T> sys{.A = Matrix<6, 6, T>::identity(), .B = {}, .C = {}, .Ts = T{1}};
            for (size_t i = 0; i < 6; ++i) {
                for (size_t j = 0; j < 6; ++j) {
                    (dual ? sys.A(j, i) : sys.A(i, j)) += mat::detail::scale_by_pow2(A(i, j), -6 - shift);
                }
                (dual ? sys.B(i, 0) : sys.C(0, i)) = mat::detail::scale_by_pow2(static_cast<T>(zeros[i]), -shift * static_cast<int>(i));
            }
            (dual ? sys.C(0, 5) : sys.B(5, 0)) = mat::detail::scale_by_pow2(T{1}, 5 * shift);
            const auto res = design::output_inverse<NP>(sys);
            REQUIRE(res.success);
            CHECK(res.unstable_zeros == (zeros[0] > 1.0 ? 2 : 0));
            const auto    plant = damp::as<double>(sys);
            OutputInverse inv{res};
            ColVec<6>     x{};
            ColVec<6>     peak{};
            ColVec<6>     off{};
            double        miss = 0.0;
            for (size_t k = 0; k < 700; ++k) {
                damp::array<ColVec<1, T>, NP> ahead{};
                for (size_t l = 0; l < NP; ++l) {
                    ahead[l][0] = static_cast<T>(move(k + l));
                }
                const auto p = inv.step(ahead);
                for (size_t i = 0; i < 6; ++i) {
                    peak[i] = damp::max(peak[i], damp::abs(x[i]));
                    off[i] = damp::max(off[i], damp::abs(static_cast<double>(p.x[i]) - x[i]));
                }
                miss = damp::max(miss, damp::abs((plant.C * x)[0] - static_cast<double>(ahead[0][0])));
                x = ColVec<6>((plant.A * x) + (plant.B * static_cast<double>(p.u[0])));
            }
            for (size_t i = 0; i < 6; ++i) {
                miss = damp::max(miss, off[i] / peak[i]);
            }
            return miss / static_cast<double>(eps<T>());
        };
        for (const int shift : {-20, -10, 0, 10, 20}) {
            CAPTURE(shift);
            CHECK(worst_error(inside, shift, false) < 256.0);
            CHECK(worst_error(inside, shift, true) < 256.0);
            CHECK(worst_error(outside, shift, true) < 16384.0);
        }
    }
}
