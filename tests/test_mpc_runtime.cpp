// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/state_feedback_types.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/detail/config.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/riccati.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double Ts = 0.1;

// Double integrator, ZOH-discretized at Ts = 0.1, the state measured, the position the controlled output.
constexpr StateSpace double_integrator{
    .A = {{1.0, Ts}, {0.0, 1.0}},
    .B = {{0.5 * Ts * Ts}, {Ts}},
    .C = {{1.0, 0.0}},
    .Ts = Ts,
};

// Same plant with every state a controlled output (C = I), for the LQR-equivalence tests.
constexpr StateSpace double_integrator_full{
    .A = {{1.0, Ts}, {0.0, 1.0}},
    .B = {{0.5 * Ts * Ts}, {Ts}},
    .C = {{1.0, 0.0}, {0.0, 1.0}},
    .Ts = Ts,
};

/// The move weight @p rdu, the position weighted by the default Qy = 1.
auto move_weight(double rdu) {
    design::MPCCost w{.Qy = {}, .Rdu = rdu};
    return w;
}

constexpr ColVec<2> plant_step(const ColVec<2>& x, double u) {
    return ColVec<2>{
        x(0) + (Ts * x(1)) + (0.5 * Ts * Ts * u),
        x(1) + (Ts * u),
    };
}

/// A solver policy that keeps the QP of the last tick and its result: the data for a check of the
/// solve that owes nothing to the solver.
template<size_t NV, size_t NI, typename T>
struct RecordingSolver {
    WarmStartActiveSetSolver::On<NV, NI, T> solver{};
    Matrix<NV, NV, T>                       H{};
    ColVec<NV, T>                           f{};
    Matrix<NI, NV, T>                       A{};
    ColVec<NI, T>                           b{};
    QPResult<NV, NI, T>                     result{};

    QPResult<NV, NI, T> operator()(
        const Matrix<NV, NV, T>& H_in, const ColVec<NV, T>& f_in, const Matrix<NI, NV, T>& A_in, const ColVec<NI, T>& b_in, size_t max_iterations
    ) {
        H = H_in;
        f = f_in;
        A = A_in;
        b = b_in;
        result = solver(H_in, f_in, A_in, b_in, max_iterations);
        return result;
    }
};

/// The KKT conditions of a recorded solve, formed in double from its data. Each residual is over
/// the terms that form it, so it reads against the ε of the solve's own scalar.
struct KktResiduals {
    double primal{0.0};       ///< Largest aᵢᵀx − bᵢ, over |bᵢ| + Σ|aᵢⱼxⱼ| + ‖aᵢ‖₁‖x‖∞
    double tight{0.0};        ///< Largest |aᵢᵀx − bᵢ| on a row with λᵢ > 0, over the same
    double stationarity{0.0}; ///< ‖Hx + f + Aᵀλ‖∞ over the largest sum of one entry's terms
    double lambda_min{0.0};   ///< Smallest multiplier, 0 when none is negative

    void take_worst(const KktResiduals& other) {
        primal = damp::max(primal, other.primal);
        tight = damp::max(tight, other.tight);
        stationarity = damp::max(stationarity, other.stationarity);
        lambda_min = damp::min(lambda_min, other.lambda_min);
    }
};

template<size_t NV, size_t NI, typename T>
KktResiduals kkt_residuals(const RecordingSolver<NV, NI, T>& qp) {
    const auto                 at = [](T v) { return static_cast<double>(v); };
    const double               disabled = at(unbounded_bound<T>()) / 4.0;
    const QPResult<NV, NI, T>& res = qp.result;
    KktResiduals               out{};
    double                     x_max = 0.0;
    for (size_t v = 0; v < NV; ++v) {
        x_max = damp::max(x_max, damp::abs(at(res.x(v))));
    }
    for (size_t i = 0; i < NI; ++i) {
        if (at(qp.b(i)) >= disabled) {
            continue;
        }
        double ax = 0.0;
        double terms = damp::abs(at(qp.b(i)));
        double a_norm = 0.0;
        for (size_t v = 0; v < NV; ++v) {
            const double term = at(qp.A(i, v)) * at(res.x(v));
            ax += term;
            terms += damp::abs(term);
            a_norm += damp::abs(at(qp.A(i, v)));
        }
        const double scale = terms + (a_norm * x_max);
        const double miss = ax - at(qp.b(i));
        if (scale > 0.0) {
            out.primal = damp::max(out.primal, miss / scale);
            if (res.lambda(i) > T{0}) {
                out.tight = damp::max(out.tight, damp::abs(miss) / scale);
            }
        }
        out.lambda_min = damp::min(out.lambda_min, at(res.lambda(i)));
    }
    double gradient = 0.0;
    double largest = 0.0;
    for (size_t v = 0; v < NV; ++v) {
        double g = at(qp.f(v));
        double terms = damp::abs(g);
        for (size_t c = 0; c < NV; ++c) {
            const double term = at(qp.H(v, c)) * at(res.x(c));
            g += term;
            terms += damp::abs(term);
        }
        for (size_t i = 0; i < NI; ++i) {
            const double term = at(qp.A(i, v)) * at(res.lambda(i));
            g += term;
            terms += damp::abs(term);
        }
        gradient = damp::max(gradient, damp::abs(g));
        largest = damp::max(largest, terms);
    }
    //! Below √min the products of T underflow: a loop at rest (x ≈ 1e-33 in float) has no digits to test.
    if (largest > damp::sqrt(at(damp::numeric_limits<T>::min()))) {
        out.stationarity = gradient / largest;
    }
    return out;
}

/// The soft-bounded loop of the float regression: |u| ≤ 1 (soft_box), |Δu| ≤ 0.2 a tick (soft_moves, 2 a second), soft |y| ≤ 0.5 (soft_y), r = 0.
constexpr design::ActuatorLimits<1>     soft_box{.lower = {-1.0}, .upper = {1.0}};
constexpr design::ActuatorRateLimits<1> soft_moves{.lower = {-0.2 / Ts}, .upper = {0.2 / Ts}};

/// Its soft |y| ≤ 0.5 on the position.
constexpr design::OutputLimits soft_y{.outputs = {0}, .lower = {-0.5}, .upper = {0.5}};

/// Whether @p got is the type @p Want: what a limit option deduced.
template<typename Want, typename Got>
constexpr bool deduces_to(const Got& got) {
    static_cast<void>(got);
    return std::is_same_v<Want, Got>;
}

/// Ends declared outside the template: llvm/llvm-project#114870 is a field set to such a constant.
constexpr double kCeiling = 2.0;
constexpr float  kFloor = -1.0f;

/// The limit options deduce inside a function template as at namespace scope, on g++ and clang:
/// braces give an actuator limit its inputs and scalar, an index list an output or state limit its count.
template<size_t N>
constexpr bool deduced_in_template() {
    return deduces_to<design::ActuatorLimits<1>>(design::ActuatorLimits{.upper = {1.0}})
        && deduces_to<design::ActuatorLimits<2>>(design::ActuatorLimits{.lower = {-1.0, -2.0}, .upper = {1.0, 2.0}})
        && deduces_to<design::ActuatorLimits<2>>(design::ActuatorLimits{.upper = {kCeiling, kCeiling}})
        && deduces_to<design::ActuatorRateLimits<1>>(design::ActuatorRateLimits{.lower = {-0.2}, .upper = {0.2}})
        && deduces_to<design::ActuatorRateLimits<2, float>>(design::ActuatorRateLimits{.upper = {1.0f, 2.0f}})
        && deduces_to<design::ActuatorRateLimits<1, float>>(design::ActuatorRateLimits{.lower = {kFloor}})
        && deduces_to<design::OutputLimits<2>>(design::OutputLimits{.outputs = {1, 2}, .lower = {-0.4, -0.26}, .upper = {0.4, 0.26}})
        && deduces_to<design::StateLimits<1>>(design::StateLimits{.states = {2}, .lower = {-0.26}, .upper = {0.26}})
        && deduces_to<design::DemandLimit<3>>(design::DemandLimit{.state = 2, .outer = {0, 1, 4}, .lower = -0.26, .upper = 0.26}) && N == 0;
}

} // namespace

TEST_CASE("artifact float conversion maps the unbounded sentinels safely") {
    constexpr auto art = design::mpc<3, 3>(double_integrator, design::MPCCost{}, design::TrackedOutputs{});
    constexpr auto art_f = art.as<float>();
    static_assert(art_f.success);

    // Default constraints are unbounded: the double sentinel must arrive as
    // the float sentinel, not as an overflowed cast.
    static_assert(art_f.mpc.constraints.limits.actuator.upper(0) == std::numeric_limits<float>::max());
    static_assert(art_f.mpc.constraints.limits.actuator.lower(0) == -std::numeric_limits<float>::max());
    static_assert(art_f.mpc.b_bound.upper(0) == std::numeric_limits<float>::max());
}

TEST_CASE("MPC runtime runs in float") {
    auto weights = move_weight(0.05);

    design::ActuatorLimits<1> limits{.lower = {-0.5}, .upper = {0.5}};

    const auto art = design::mpc<10, 4>(double_integrator, weights, limits, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC              controller{art.as<float>()};
    ColVec<2, float> x{};
    const ColVec     r{1.0F};

    for (size_t k = 0; k < 150; ++k) {
        const auto u = controller.step(r, x);
        CHECK(u <= 0.5F + 1e-6F);
        CHECK(u >= -0.5F - 1e-6F);
        x = ColVec<2, float>{
            x(0) + (0.1F * x(1)) + (0.005F * u),
            x(1) + (0.1F * u),
        };
    }
    CHECK(x(0) == doctest::Approx(1.0).epsilon(0.05));
}

namespace {

// Solver policy that counts invocations and forwards to the default solver —
// exercises the pluggable-solver seam with a stateful policy.
struct CountingSolver {
    size_t calls = 0;

    template<size_t NV, size_t NI, typename T>
    constexpr QPResult<NV, NI, T> operator()(
        const Matrix<NV, NV, T>& H,
        const ColVec<NV, T>&     f,
        const Matrix<NI, NV, T>& A,
        const ColVec<NI, T>&     b,
        size_t                   max_iterations
    ) {
        ++calls;
        return design::solve_qp(H, f, A, b, max_iterations);
    }
};

} // namespace

TEST_CASE("MPC accepts a custom QP solver policy") {
    auto weights = move_weight(0.05);

    const auto art = design::mpc<8, 4>(double_integrator, weights, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC reference{art};
    MPC custom{art, CountingSolver{}};

    ColVec       xr{0.5, 0.0};
    ColVec       xc{0.5, 0.0};
    const ColVec r{1.0};

    for (size_t k = 0; k < 20; ++k) {
        const auto ur = reference.step(r, xr);
        const auto uc = custom.step(r, xc);
        CHECK(uc == doctest::Approx(ur).epsilon(1e-12));
        xr = plant_step(xr, ur);
        xc = plant_step(xc, uc);
    }
    CHECK(custom.qp_solver().calls == 20);
}

TEST_CASE("horizon advisor reads the dominant time constant") {
    // First-order plant, pole at 0.9: tau = -Ts/ln(0.9) = 0.9491 s;
    // 4*tau = 3.796 s at Ts = 0.1 -> NP = 38, NC = 20% = 8.
    constexpr StateSpace plant{
        .A = {{0.9}},
        .B = {{1.0}},
        .C = {{1.0}},
        .Ts = 0.1,
    };

    constexpr auto h = design::suggest_mpc_horizon(plant);
    static_assert(h.success);
    CHECK(h.time_constant == doctest::Approx(0.94912).epsilon(1e-4));
    CHECK(h.prediction_horizon == 38);
    CHECK(h.control_horizon == 8);
}

TEST_CASE("horizon advisor covers the dead time, so its horizon is one design::mpc accepts") {
    constexpr StateSpace lag{.A = {{0.9}}, .B = {{0.1}}, .C = {{1.0}}, .Ts = Ts};
    constexpr auto       model = discretize(lag, Ts, design::InputDelay<5>{5.0 * Ts}).value();
    constexpr auto       h = design::suggest_mpc_horizon(model);
    static_assert(h.success);
    CHECK(h.prediction_horizon == 43); // 4τ = 3.80 s and the 0.5 s delay, at Ts = 0.1
    CHECK(design::mpc<h.prediction_horizon, h.control_horizon>(model, move_weight(0.05), design::TrackedOutputs{}).success);
    CHECK(design::suggest_mpc_horizon(lag).prediction_horizon == 38); // no delay: unchanged
}

TEST_CASE("horizon advisor falls back to the settling-time overload on integrating plants") {
    // A pure integrator chain has no strictly stable pole to read tau from.
    const auto from_poles = design::suggest_mpc_horizon(double_integrator);
    CHECK(!from_poles.success);

    // The explicit target works anywhere: 2 s at Ts = 0.1 -> NP = 20, NC = 4.
    const auto h = design::suggest_mpc_horizon(2.0, 0.1);
    REQUIRE(h.success);
    CHECK(h.prediction_horizon == 20);
    CHECK(h.control_horizon == 4);
}

TEST_CASE("unconstrained_law of the LQR-equivalent design is the LQR gain on x and no memory of u_prev") {
    const Matrix Q{{1.0, 0.0}, {0.0, 0.1}};
    const Matrix R{{0.5}};
    const auto   lqr = design::detail::discrete_lqr(double_integrator_full.A, double_integrator_full.B, Q, R);
    REQUIRE(lqr.success);

    design::MPCCost weights{.Qy = Q, .Rdu = Matrix<1, 1>{}, .Ru = R};

    const auto art = design::mpc<8, 8>(double_integrator_full, weights, design::TerminalCost{.Qy = lqr.S}); // a free move every step: equals LQR
    REQUIRE(art.success);

    // A regulator: state u_prev, inputs x alone. Δu = −K_x x − K_u u_prev with K_x the LQR gain and
    // K_u = 1, so u = u_prev + Δu = −K_lqr x and the block keeps nothing of u_prev (A_c = C_c = 0).
    const auto ss = art.unconstrained_law();
    CHECK(ss.Ts == doctest::Approx(Ts));
    CHECK(ss.A(0, 0) == doctest::Approx(0.0).scale(1.0).epsilon(1e-8));
    CHECK(ss.C(0, 0) == doctest::Approx(0.0).scale(1.0).epsilon(1e-8));
    CHECK(ss.D(0, 0) == doctest::Approx(-lqr.K(0, 0)).epsilon(1e-8));
    CHECK(ss.D(0, 1) == doctest::Approx(-lqr.K(0, 1)).epsilon(1e-8));
}

TEST_CASE("MPC reset and bumpless seeding") {
    const auto art = design::mpc<5, 5>(double_integrator, design::MPCCost{}, design::TrackedOutputs{});
    REQUIRE(art.success);

    MPC controller{art};
    controller.back_calculate(ColVec{0.3}); // the input another controller applied
    controller.predict();
    CHECK(controller.last_command() == doctest::Approx(0.3));

    controller.reset();
    CHECK(controller.last_command() == doctest::Approx(0.0));
    CHECK(controller.last_iterations() == 0);
    CHECK(controller.last_slack() == doctest::Approx(0.0));
}

TEST_CASE("MPC step is predict, update, then control; the no-input step holds the last command") {
    auto                      weights = move_weight(0.05);
    design::ActuatorLimits<1> limits{.lower = {-1.0}, .upper = {1.0}};
    const auto                art = design::mpc<15, 5>(double_integrator, weights, limits, design::TrackedOutputs{});
    REQUIRE(art.success);

    // A downstream clamp tighter than the MPC's: the applied input is the base of the next move.
    MPC          fused{art};
    MPC          split{art};
    ColVec<2>    x{};
    ColVec<1>    u_applied{};
    const ColVec r{0.5};
    for (int k = 0; k < 40; ++k) {
        fused.back_calculate(u_applied);
        CHECK(fused.last_command() == u_applied(0)); // what the step's predict takes
        const ColVec<1> u_fused = fused.step(r, x);
        split.back_calculate(u_applied);
        split.predict();
        split.update(x);
        const ColVec<1> u_split = split.control(r);
        CHECK(u_fused(0) == doctest::Approx(u_split(0)).epsilon(1e-12));
        CHECK(fused.last_command() == u_fused(0)); // then the command, until a back_calculate reports another
        u_applied = ColVec<1>{damp::clamp(u_fused(0), -0.3, 0.3)};
        x = plant_step(x, u_applied(0));
    }

    // Without an applied input the step holds the command it returned last.
    MPC       implicit{art};
    MPC       explicit_u{art};
    ColVec<2> xi{};
    ColVec<2> xe{};
    for (int k = 0; k < 40; ++k) {
        const ColVec<1> ui = implicit.step(r, xi);
        explicit_u.back_calculate(explicit_u.last_command());
        const ColVec<1> ue = explicit_u.step(r, xe);
        CHECK(ui(0) == doctest::Approx(ue(0)).epsilon(1e-12));
        xi = plant_step(xi, ui(0));
        xe = plant_step(xe, ue(0));
    }
    CHECK(xi(0) == doctest::Approx(0.5).epsilon(1e-3));
}

namespace {

/// A damped mass, the position controlled, continuous.
constexpr StateSpace kDampedMass{.A = {{0.0, 1.0}, {-2.0, -0.6}}, .B = {{0.0}, {1.5}}, .C = {{1.0, 0.0}}};

/// The position at every @p every-th tick of a 3 s step to 1 under @p art's runtime, on the plant sampled at @p h.
template<typename Result>
damp::array<double, 30> step_response(const Result& art, double h, size_t every) {
    const auto              sampled = discretize(kDampedMass, h).value();
    MPC                     law{art};
    ColVec<2>               x{};
    damp::array<double, 30> y{};
    for (size_t k = 0; k < 30 * every; ++k) {
        if (k % every == 0) {
            y[k / every] = x[0];
        }
        x = sampled.A * x + sampled.B * law.step(ColVec{1.0}, x);
    }
    return y;
}

} // namespace

TEST_CASE("the continuous-plant design's QP is the Van Loan integral of its continuous cost") {
    // J = Σ_k ∫ q·(y − r)² dt over each period, + R_Δu·Δu²/Ts per move, + Ts·R_u·u² per period.
    constexpr double      h = 0.1;
    constexpr size_t      NP = 6;
    constexpr size_t      NC = 3;
    const design::MPCCost w{.Qy = 2.0, .Rdu = 0.3, .Ru = 0.5};
    const auto            art = design::mpc<NP, NC>(kDampedMass, h, w, design::TrackedOutputs{}, design::TerminalCost{}); // the plain cost: the last period on Qy too
    REQUIRE(art.success);

    // Hand-built: the reference a constant state, the period's cost one Van Loan exponential.
    const Matrix A_aug{{0.0, 1.0, 0.0}, {-2.0, -0.6, 0.0}, {0.0, 0.0, 0.0}};
    const Matrix B_aug{{0.0}, {1.5}, {0.0}};
    const Matrix E{{1.0, 0.0, -1.0}}; // y − r on [x; r]
    const auto   period = design::discretize_lqr_cost(StateSpace{.A = A_aug, .B = B_aug, .C = E}, h, design::LQRCost<3, 1>{.Q = E.transpose() * (w.Qy * E)}).cost;
    const auto   sampled = discretize(kDampedMass, h).value();
    const ColVec x0{0.4, -0.2};
    const double u_prev = 0.3;
    const double r = 1.0;
    const auto   J = [&](const ColVec<NC>& moves) {
        double    cost = 0.0;
        ColVec<2> x = x0;
        double    u = u_prev;
        for (size_t k = 0; k < NP; ++k) {
            if (k < NC) {
                u += moves[k];
                cost += (w.Rdu / h) * moves[k] * moves[k];
            }
            cost += h * w.Ru * u * u;
            const ColVec<3> p{x[0], x[1], r};
            cost += (p.transpose() * period.Q * p)(0, 0) + (2.0 * (p.transpose() * period.N)(0, 0) * u) + (period.R(0, 0) * u * u);
            x = sampled.A * x + sampled.B * ColVec<1>{u};
        }
        return cost;
    };

    // The QP at that point, unit scales and u_target = 0: ½ZᵀHZ + fᵀZ with f = F_x·x̃₀ − F_r·R′.
    const ColVec<3> xa{x0[0], x0[1], u_prev};
    ColVec<NP>      R{};
    for (size_t k = 0; k < NP; ++k) {
        R[k] = r;
    }
    const ColVec<NC> f = (art.mpc.F_x * xa) - (art.mpc.F_r * R);
    const double     scale = damp::abs(J(ColVec<NC>{}));
    for (size_t i = 0; i < NC; ++i) {
        ColVec<NC> ei{};
        ei[i] = 1.0;
        const double g = 0.5 * (J(ei) - J(ei * -1.0));
        CHECK(f[i] == doctest::Approx(g).epsilon(1e-9).scale(scale));
        for (size_t j = 0; j < NC; ++j) {
            ColVec<NC> ej{};
            ej[j] = 1.0;
            const double hij = J(ei + ej) - J(ei) - J(ej) + J(ColVec<NC>{});
            CHECK(art.mpc.H(i, j) == doctest::Approx(hij).epsilon(1e-9).scale(scale));
        }
    }
}

TEST_CASE("halving the period at fixed continuous weights keeps the closed loop") {
    // The same 2 s horizon and 0.4 s of moves at 0.1 s and 0.05 s. The weights are per second,
    // so the cost is the same functional of the response and the closed loop barely moves; the
    // same numbers taken per step (the discrete-plant form) weigh the output twice as often at
    // the finer period and give a different loop.
    const design::MPCCost w{.Qy = 50.0, .Rdu = 0.5};
    const auto            coarse = step_response(design::mpc<20, 4>(kDampedMass, 0.1, w, design::TrackedOutputs{}), 0.1, 1);
    const auto            fine = step_response(design::mpc<40, 8>(kDampedMass, 0.05, w, design::TrackedOutputs{}), 0.05, 2);
    const auto            coarse_d = step_response(design::mpc<20, 4>(discretize(kDampedMass, 0.1).value(), w, design::TrackedOutputs{}), 0.1, 1);
    const auto            fine_d = step_response(design::mpc<40, 8>(discretize(kDampedMass, 0.05).value(), w, design::TrackedOutputs{}), 0.05, 2);
    double                gap = 0.0;
    double                gap_per_step = 0.0;
    for (size_t j = 0; j < 30; ++j) {
        gap = damp::max(gap, damp::abs(coarse[j] - fine[j]));
        gap_per_step = damp::max(gap_per_step, damp::abs(coarse_d[j] - fine_d[j]));
    }
    MESSAGE("largest position gap, 0.1 s against 0.05 s: continuous weights ", gap, ", per-step weights ", gap_per_step);
    CHECK(fine[29] == doctest::Approx(1.0).epsilon(1e-2)); // settling onto the step at 2.9 s
    CHECK(gap < 0.03);
    CHECK(gap < 0.5 * gap_per_step);
}

TEST_CASE("the continuous-plant terminal cost is the cost-to-go of the period cost: a free move every step gives one law at any horizon") {
    // With NC = NP and V_f the exact cost-to-go of the stage the QP sums, the first move is the
    // infinite-horizon law whatever NP is (Bellman), if and only if the two costs agree.
    const design::MPCCost w{.Qy = 5.0, .Rdu = 0.2, .Ru = 0.1};
    const auto            short_h = design::mpc<3, 3>(kDampedMass, 0.1, w, design::DareCost{}, design::TrackedOutputs{});
    const auto            long_h = design::mpc<7, 7>(kDampedMass, 0.1, w, design::DareCost{}, design::TrackedOutputs{});
    REQUIRE(short_h.success);
    REQUIRE(long_h.success);
    const auto a = short_h.unconstrained_law(); // in [r; x]: the gains on u_prev, on x and, through the target, on r
    const auto b = long_h.unconstrained_law();
    CHECK(a.A(0, 0) == doctest::Approx(b.A(0, 0)).epsilon(1e-8));
    CHECK(a.D(0, 0) == doctest::Approx(b.D(0, 0)).epsilon(1e-8));
    CHECK(a.D(0, 1) == doctest::Approx(b.D(0, 1)).epsilon(1e-8));
    CHECK(a.D(0, 2) == doctest::Approx(b.D(0, 2)).epsilon(1e-8));
}

TEST_CASE("mpc rejects any nonzero feedthrough, whatever its units") {
    StateSpace sys{
        .A = {{1.0, 0.1}, {0.0, 1.0}},
        .B = {{0.005}, {0.1}},
        .C = {{1.0, 0.0}},
        .D = {{1e-13}}, // e.g. y in V, u in MW: real feedthrough, tiny number
        .Ts = 0.1,
    };
    CHECK_FALSE(design::mpc<5, 2>(sys, design::MPCCost{}, design::TrackedOutputs{}).success);
    sys.D = Matrix<1, 1>{};
    CHECK(design::mpc<5, 2>(sys, design::MPCCost{}, design::TrackedOutputs{}).success);
}

TEST_CASE("suggest_mpc_horizon does not read a defective integrator as a slow pole") {
    // Double integrator in a non-orthogonal basis with a large off-diagonal:
    // the computed eigenvalues sit O(√eps) off 1.
    const Matrix J{{1.0, 100.0}, {0.0, 1.0}};
    const Matrix Tm{{1.0, 0.3}, {0.7, 1.9}};
    const auto   Ti = mat::inverse(Tm);
    REQUIRE(Ti.has_value());
    const StateSpace<2, 1, 1> sys{.A = Tm * J * *Ti, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}, .Ts = 0.1};
    CHECK_FALSE(design::suggest_mpc_horizon(sys).success);

    // A triple integrator's poles land O(eps^(1/3)) = 1e-6 off 1, outside a √eps band: it
    // suggested NP = 8686359.
    const Matrix J3{{1.0, 0.1, 0.005}, {0.0, 1.0, 0.1}, {0.0, 0.0, 1.0}};
    const Matrix T3{{1.0, 0.3, -0.2}, {0.7, 1.9, 0.4}, {0.1, -0.5, 1.3}};
    const auto   T3i = mat::inverse(T3);
    REQUIRE(T3i.has_value());
    const StateSpace<3, 1, 1> triple{.A = T3 * J3 * *T3i, .B = {{0.0}, {0.0}, {1.0}}, .C = {{1.0, 0.0, 0.0}}, .Ts = 0.1};
    CHECK_FALSE(design::suggest_mpc_horizon(triple).success);
    const StateSpace slow{.A = {{0.99, 0.0}, {0.0, 0.5}}, .B = {{1.0}, {1.0}}, .C = {{1.0, 1.0}}, .Ts = 0.1};
    CHECK(design::suggest_mpc_horizon(slow).time_constant == doctest::Approx(-0.1 / damp::log(0.99)));

    // A genuinely stable pole still yields a suggestion.
    const StateSpace stable{.A = {{0.9}}, .B = {{1.0}}, .C = {{1.0}}, .Ts = 0.1};
    CHECK(design::suggest_mpc_horizon(stable).success);
    CHECK_FALSE(design::suggest_mpc_horizon(1e300, 1e-300).success); // NP not representable
}

TEST_CASE("a measured disturbance with a terminal cost settles on r: the target is the steady state under d") {
    //! The target ignored d, so V_f pulled the plan toward the d = 0 steady state: y = 0.969 for r = 1.
    const StateSpace plant{.A = {{0.9}}, .B = {{0.1}}, .C = {{1.0}}, .Ts = 0.1};
    const auto       art = design::mpc<10, 10>(plant, move_weight(0.1), design::DareCost{}, design::MeasuredDisturbance{Matrix{{0.1}}}, design::TrackedOutputs{});
    REQUIRE(art.success);
    MPC       law{art};
    double    x = 0.0;
    ColVec<1> u{};
    for (size_t k = 0; k < 400; ++k) {
        u = law.step(ColVec{1.0}, ColVec{2.0}, ColVec<1>{x});
        x = (0.9 * x) + (0.1 * u(0)) + (0.1 * 2.0);
    }
    CHECK(x == doctest::Approx(1.0).epsilon(1e-6));
    CHECK(u(0) == doctest::Approx(-1.0).epsilon(1e-6));
}

TEST_CASE("as<float>() refuses a Hessian that does not factor in float") {
    //! It kept success: constinit compiled and every float tick returned NotPositiveDefinite.
    design::ActuatorLimits<1> limits{.lower = {-1.0}, .upper = {1.0}};
    const auto                art = design::mpc<40, 10>(double_integrator, move_weight(1e-3), limits, design::TrackedOutputs{});
    REQUIRE(art.success);
    const auto art_f = art.as<float>();
    CHECK_FALSE(art_f.success);
    CHECK(art_f.status == design::DesignStatus::singular);
    CHECK_FALSE(art_f.mpc.success);
}

TEST_CASE("Law<kRes, float> of an MPC whose Hessian does not factor in float is refused at compile time, with a filter and without") {
    //! It compiled, and its law was not valid(): only the design's own success was read (#559).
    static constexpr auto measured = design::mpc<20, 4>(double_integrator, design::MPCCost{.Qy = {}, .Rdu = 1e-9}, design::TrackedOutputs{});
    static constexpr auto filtered = design::mpc<20, 4>(
        double_integrator, design::MPCCost{.Qy = {}, .Rdu = 1e-9}, design::TrackedOutputs{}, design::KalmanNoise{.Q = diag(1e-4, 1e-2), .R = 1e-4}
    );
    static_assert(measured.success && filtered.success);
    static_assert(damp::detail::converted_status<measured, float>() == design::DesignStatus::singular); // what the Law's static_assert reads
    static_assert(damp::detail::converted_status<filtered, float>() == design::DesignStatus::singular);
    CHECK(Law<measured, double>{}.valid()); // it deploys in its own scalar
    CHECK(Law<filtered, double>{}.valid());

    static constexpr auto fits = design::mpc<20, 4>(double_integrator, design::MPCCost{.Qy = {}, .Rdu = 0.1}, design::TrackedOutputs{});
    static_assert(damp::detail::converted_status<fits, float>() == design::DesignStatus::ok);
    CHECK(Law<fits, float>{}.valid());
}

TEST_CASE("one hard output side by designated initializer leaves the other side soft") {
    //! the softness was once a Bounds: {.upper = {0.0}} set the lower softness to −max(), a hard lower
    //! bound and ±inf under as<float>().
    const design::ActuatorLimits<1> limits{.lower = {-1.0}, .upper = {1.0}};
    const design::OutputLimits      band{
        .outputs = {0},
        .lower = {0.2},
        .upper = {1.0},
        .softness = {.upper = {0.0}}
    };
    const auto art = design::mpc<10, 3>(double_integrator, move_weight(0.1), limits, band, design::TrackedOutputs{});
    REQUIRE(art.success);
    MPC        controller{art};
    const auto u = controller.step(ColVec{0.5}, ColVec<2>{}); // y = 0 starts below the soft lower bound
    CHECK(controller.last_qp_status() == QPStatus::Success);
    CHECK(u > 0.0);
    constexpr size_t r_y = 3;                     // after the u rows of NC = 3 moves
    CHECK(art.mpc.A_con.A(r_y, 3) == 0.0);        // the slack column: the upper side hard
    CHECK(art.mpc.A_con.lower_last(r_y) == -1.0); // the lower side soft
    CHECK(art.mpc.as<float>().A_con.lower_last(r_y) == -1.0F);
}

TEST_CASE("design::mpc refuses NaN or inverted limits, negative softness and indefinite weights") {
    //! The design accepted what set_limits refuses (an actuator box {1, −1}: std::clamp with lo > hi on
    //! every tick), and output weights design::state_feedback refuses.
    design::ActuatorLimits<1> inverted{.lower = {1.0}, .upper = {-1.0}};
    CHECK(design::mpc<6, 2>(double_integrator, move_weight(1.0), inverted, design::TrackedOutputs{}).status == design::DesignStatus::invalid_parameter);
    design::ActuatorRateLimits<1> nan_du{};
    nan_du.upper[0] = runtime_nan(); // a NaN from its bits at run time: -ffast-math folds a constant one
    CHECK(design::mpc<6, 2>(double_integrator, move_weight(1.0), nan_du, design::TrackedOutputs{}).status == design::DesignStatus::invalid_parameter);
    CHECK(design::mpc<6, 2>(double_integrator, move_weight(1.0), design::ActuatorRateLimits{.lower = {0.2}, .upper = {-0.2}}, design::TrackedOutputs{}).status == design::DesignStatus::invalid_parameter);
    CHECK(design::mpc<6, 2>(double_integrator, move_weight(1.0), design::OutputLimits{.outputs = {0}, .softness = {.upper = {-1.0}}}, design::TrackedOutputs{}).status == design::DesignStatus::bad_weights);

    design::MPCCost negative{.Qy = -0.05};
    CHECK(design::mpc<6, 2>(double_integrator, negative, design::TrackedOutputs{}).status == design::DesignStatus::bad_weights);
    CHECK(design::mpc<6, 2>(double_integrator, move_weight(1.0), design::TrackedOutputs{}, design::TerminalCost{.Qy = -0.05}).status == design::DesignStatus::bad_weights);
    CHECK(design::mpc<6, 2>(double_integrator, move_weight(1.0), design::TrackedOutputs{}, design::TerminalCost{.Qy = runtime_nan()}).status == design::DesignStatus::bad_weights);
    design::MPCCost asymmetric{.Qy = Matrix{{1.0, 5.0}, {0.0, 1.0}}};
    CHECK(design::mpc<6, 2>(double_integrator_full, asymmetric, design::TrackedOutputs{{0}}).status == design::DesignStatus::bad_weights);
    CHECK(design::mpc<6, 2>(double_integrator, move_weight(1.0), design::TrackedOutputs{}).success);
}

TEST_CASE("a horizon no output sees an input's first move in is refused") {
    //! On the plain cost (TerminalCost) it succeeded, and the law returned u = 0 at any error: no
    //! output in the horizon could pay for a move, and the move weight charged for one. The terminal
    //! cost, the default, weighs the state at NP and sees past the horizon (the first SUBCASE).
    const auto delayed = discretize(double_integrator, Ts, design::InputDelay{Ts}).value(); // [x; u(k−1)]
    const auto blind = design::mpc<1, 1>(delayed, move_weight(0.05), design::TrackedOutputs{}, design::TerminalCost{});
    CHECK_FALSE(blind.success);
    CHECK(blind.status == design::DesignStatus::invalid_parameter);

    //! A horizon the move reaches passes the check; the rest is the certificate's: 0.2 s of plain
    //! horizon does not hold the double integrator (not_stabilizable), 1 s does, and uses the input.
    const auto reaches = [](const auto& res) { return res.status != design::DesignStatus::invalid_parameter; };
    CHECK(design::mpc<2, 1>(delayed, move_weight(0.05), design::TrackedOutputs{}, design::TerminalCost{}).status == design::DesignStatus::not_stabilizable);
    const auto sees = design::mpc<10, 2>(delayed, move_weight(0.05), design::TrackedOutputs{}, design::TerminalCost{});
    REQUIRE(sees.success);
    MPC law{sees};
    CHECK(law.step(ColVec{1.0}, ColVec<3>{}) > 0.0);

    SUBCASE("a terminal cost weights the delay state, so it sees past the horizon") {
        const auto res = design::mpc<1, 1>(delayed, move_weight(0.05), design::DareCost{}, design::TrackedOutputs{});
        REQUIRE(res.success);
        MPC with_terminal{res};
        CHECK(with_terminal.step(ColVec{1.0}, ColVec<3>{}) > 0.0);
    }

    SUBCASE("the plant's relative degree, with no delay at all") {
        const StateSpace<2, 1, 1> euler{.A = double_integrator.A, .B = {{0.0}, {Ts}}, .C = double_integrator.C, .Ts = Ts}; // C·B = 0
        CHECK(design::mpc<1, 1>(euler, move_weight(0.05), design::TrackedOutputs{}, design::TerminalCost{}).status == design::DesignStatus::invalid_parameter);
        CHECK(reaches(design::mpc<2, 1>(euler, move_weight(0.05), design::TrackedOutputs{}, design::TerminalCost{})));
    }

    SUBCASE("one input of two: the other reaching the output does not save it") {
        const StateSpace      two{.A = {{0.9, 0.1}, {0.0, 0.0}}, .B = {{0.1, 0.0}, {0.0, 1.0}}, .C = {{1.0, 0.0}}, .Ts = Ts}; // u₁ a step behind u₀
        const design::MPCCost w{};
        CHECK(design::mpc<1, 1>(two, w, design::TrackedOutputs{}, design::TerminalCost{}).status == design::DesignStatus::invalid_parameter);
        //! With no Ru, u₀ = −u₁ holds y where it is: a mode on the unit circle that no weight sees,
        //! which the law would leave to drift. Both costs refuse the weights (bad_weights).
        CHECK(design::mpc<2, 1>(two, w, design::TrackedOutputs{}, design::TerminalCost{}).status == design::DesignStatus::bad_weights);
        CHECK(design::mpc<2, 1>(two, w, design::TrackedOutputs{}).status == design::DesignStatus::bad_weights);
        const design::MPCCost on_u0{.Qy = {}, .Rdu = {}, .Ru = Matrix{{0.01, 0.0}, {0.0, 0.0}}}; // on u₀ alone: u₁ is still blind at NP = 1
        CHECK(design::mpc<1, 1>(two, on_u0, design::TrackedOutputs{}, design::TerminalCost{}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::mpc<2, 1>(two, on_u0, design::TrackedOutputs{}, design::TerminalCost{}).success);
        CHECK(design::mpc<1, 1>(two, on_u0, design::TrackedOutputs{}).success); // the terminal cost sees past NP
    }

    SUBCASE("relative to the plant's size: a small gain is not a blind input") {
        const StateSpace tiny{.A = double_integrator.A, .B = double_integrator.B * 1e-9, .C = double_integrator.C, .Ts = Ts};
        CHECK(reaches(design::mpc<1, 1>(tiny, move_weight(0.05), design::TrackedOutputs{}, design::TerminalCost{})));
        const StateSpace tinier{.A = double_integrator.A, .B = double_integrator.B * 1e-11, .C = double_integrator.C, .Ts = Ts};
        CHECK(reaches(design::mpc<2, 1>(discretize(tinier, Ts, design::InputDelay{Ts}).value(), move_weight(0.05), design::TrackedOutputs{}, design::TerminalCost{})));
    }

    SUBCASE("relative to the data: a delay state, float and the input's units do not refuse a horizon that sees") {
        //! The test compared C A^k B with max|C|·max|B|, and a delay state's 1 set max|B|.
        for (const float unit : {1.0F, 1e3F}) {
            CAPTURE(unit);
            constexpr float  ts = 1e-3F;
            const StateSpace plant{.A = {{1.0F, ts}, {0.0F, 1.0F}}, .B = {{0.5F * ts * ts * unit}, {ts * unit}}, .C = {{1.0F, 0.0F}}, .Ts = ts};
            const auto       model = discretize(plant, ts, design::InputDelay{ts}).value();
            design::MPCCost  w{.Qy = {}, .Rdu = 1e-6F};
            CHECK(reaches(design::mpc<2, 1>(model, w, design::TrackedOutputs{}, design::TerminalCost{})));
            CHECK(design::mpc<1, 1>(model, w, design::TrackedOutputs{}, design::TerminalCost{}).status == design::DesignStatus::invalid_parameter);
        }
    }

    SUBCASE("in any basis of the same model: a blind horizon is refused, one that sees is not") {
        //! In a dense basis C A^k B of a blind horizon is roundoff, not 0, and was read as a path.
        const auto model = discretize(double_integrator, Ts, design::InputDelay<5>{5.0 * Ts}).value(); // a 5-sample delay, 7 states
        for (size_t seed = 1; seed <= 40; ++seed) {
            CAPTURE(seed);
            Matrix<7, 7> Q = Matrix<7, 7>::identity(); // a product of plane rotations: orthogonal and dense
            for (size_t i = 0; i < 7; ++i) {
                for (size_t j = i + 1; j < 7; ++j) {
                    const double a = (0.37 * static_cast<double>(seed * (i + 1))) + (0.11 * static_cast<double>(j));
                    Matrix<7, 7> G = Matrix<7, 7>::identity();
                    G(i, i) = std::cos(a);
                    G(j, j) = std::cos(a);
                    G(i, j) = -std::sin(a);
                    G(j, i) = std::sin(a);
                    Q = Q * G;
                }
            }
            const StateSpace rotated{.A = Q * model.A * Q.transpose(), .B = Q * model.B, .C = model.C * Q.transpose(), .Ts = Ts};
            CHECK(design::mpc<5, 1>(rotated, move_weight(0.05), design::TrackedOutputs{}, design::TerminalCost{}).status == design::DesignStatus::invalid_parameter);
            CHECK(reaches(design::mpc<6, 1>(rotated, move_weight(0.05), design::TrackedOutputs{}, design::TerminalCost{})));
        }
    }

    SUBCASE("an input an Ru weight steers to its target is not blind, while some input sees") {
        //! u₁ reaches y only a step later; at NP = 1 its Ru weight holds it at its target.
        const StateSpace two{.A = {{0.9, 0.1}, {0.0, 0.0}}, .B = {{0.1, 0.0}, {0.0, 1.0}}, .C = {{1.0, 0.0}}, .Ts = Ts};
        design::MPCCost  w{.Qy = {}, .Rdu = {}, .Ru = Matrix{{0.0, 0.0}, {0.0, 1.0}}};
        const auto       res = design::mpc<1, 1>(two, w, design::TrackedOutputs{}, design::TerminalCost{});
        REQUIRE(res.success);
        MPC steered{res};
        CHECK(steered.set_input_target({0.0, 5.0}));
        CHECK(steered.step(ColVec{1.0}, ColVec<2>{})(1) > 0.0);

        const design::MPCCost only_ru{.Qy = {}, .Rdu = 0.05, .Ru = 1.0}; // no input reaches the output: refused, Ru or not
        CHECK(design::mpc<1, 1>(delayed, only_ru, design::TrackedOutputs{}, design::TerminalCost{}).status == design::DesignStatus::invalid_parameter);
    }

    SUBCASE("the offset-free design too") {
        const StateSpace<1, 1, 1, double, 1, 1> lag{.A = {{0.9}}, .B = {{0.1}}, .C = {{1.0}}, .Ts = Ts};
        const auto                              model = discretize(lag, Ts, design::InputDelay{Ts}).value();
        const design::KalmanNoise<1, 1>         noise{.Q = 0.01, .R = 0.001};
        const design::ActuatorLimits<1>         none{};
        CHECK(design::mpc<1, 1>(model, move_weight(0.05), none, noise, design::InputDisturbance{.walk = 0.01}, design::TerminalCost{}).status == design::DesignStatus::invalid_parameter);
        CHECK(design::mpc<2, 1>(model, move_weight(0.05), none, noise, design::InputDisturbance{.walk = 0.01}, design::TerminalCost{}).success);
    }
}

TEST_CASE_TEMPLATE("MPC with soft output bounds, started outside them, solves every tick and converges", T, float, double) {
    //! The float active set reported Infeasible on most such ticks, the input was held and the
    //! double integrator ran off to y = −356. Then it ended Degenerate on 17 to 35 of the 300
    //! ticks from x₀ = 1.5, which this test did not count, and on 295 from x₀ = 20: with the moves
    //! pinned by their limits a row is met through the slack alone, at a sine of 2·10⁻⁴ to the
    //! active normals (qp.hpp).
    const auto art = design::mpc<30, 10>(double_integrator, move_weight(0.01), soft_box, soft_moves, soft_y, design::TrackedOutputs{});
    REQUIRE(art.success);
    using Recorder = RecordingSolver<11, 102, T>;
    MPC controller{damp::as<T>(art), Recorder{}};
    MPC reference{art}; // in double, from the same state and held input each tick

    double x0 = 0.0;
    size_t ticks = 0;
    SUBCASE("from x₀ = 1.5") {
        x0 = 1.5;
        ticks = 300;
    }
    SUBCASE("from x₀ = 20: the slack and its multiplier 40 times larger") {
        x0 = 20.0;
        ticks = 500;
    }
    CAPTURE(x0);

    ColVec<2>    x{x0, 0.0};
    size_t       unsolved = 0;
    size_t       reference_unsolved = 0;
    double       worst_move = 0.0;
    KktResiduals worst{};
    for (size_t k = 0; k < ticks; ++k) {
        const ColVec<2, T> x_read{damp::as<T>(x)}; // the state as the controller reads it
        const auto         u = controller.step(ColVec<1, T>{T{0}}, x_read);
        unsolved += (controller.last_qp_status() != QPStatus::Success) ? 1U : 0U;
        const auto u_ref = reference.step(ColVec{0.0}, ColVec<2>{damp::as<double>(x_read)});
        reference_unsolved += (reference.last_qp_status() != QPStatus::Success) ? 1U : 0U;
        worst_move = damp::max(worst_move, damp::abs(static_cast<double>(u) - u_ref));
        reference.back_calculate(ColVec<1>{static_cast<double>(u)});
        worst.take_worst(kkt_residuals(controller.qp_solver()));
        x = plant_step(x, static_cast<double>(u));
    }
    const double e = static_cast<double>(eps<T>());
    CHECK(unsolved == 0);
    CHECK(reference_unsolved == 0);
    //! The move against the double controller's. Rounding H and f to ε moves the first move of
    //! an unconstrained plan by up to ε·Σⱼ|H⁻¹|₀ⱼ·(|fⱼ| + Σₖ|Hⱼₖ Zₖ|): the first row of H⁻¹ sums to
    //! 55 and the gradient's terms reach 600 here, 6.6·10⁴·ε in u (8·10⁻³ in float). Measured in
    //! float: 7.5·10⁻⁴ from 1.5, 1.5·10⁻³ from 20.
    CHECK(worst_move <= 65536.0 * e);
    //! The KKT conditions of every tick's solve. Rows: the solver's own tolerance, 64·(NV+1)·ε of
    //! a row's terms, and 16·ε on the rows with a multiplier (measured 0.4·ε). Stationarity:
    //! 4096·ε of the largest term (measured 430·ε): the multipliers reach 4·10⁶.
    CHECK(worst.primal <= ((64.0 * 12.0) + 16.0) * e);
    CHECK(worst.tight <= 16.0 * e);
    CHECK(worst.stationarity <= 4096.0 * e);
    CHECK(worst.lambda_min >= 0.0);
    CHECK(x(0) == doctest::Approx(0.0).scale(1.0).epsilon(1e-3));
    CHECK(x(1) == doctest::Approx(0.0).scale(1.0).epsilon(1e-3));
}

TEST_CASE("float MPC solves with a slack weight 10 times the default") {
    //! The margin the dependence floor of the active set leaves in single precision: the sine of
    //! a row met through the slack falls as 1/√ρ, 3.9·10⁻⁵ here against a floor of 1.1·10⁻⁵. At
    //! 100 times the default it is on the floor, and past that some ticks end Degenerate.
    const design::MPCCost weights{.Qy = {}, .Rdu = 0.01};
    const auto            art = design::mpc<30, 10>(double_integrator, weights, design::SlackWeight{1e6}, soft_box, soft_moves, soft_y, design::TrackedOutputs{});
    REQUIRE(art.success);
    for (const double x0 : {1.5, 20.0}) {
        CAPTURE(x0);
        MPC       controller{art.as<float>()};
        ColVec<2> x{x0, 0.0};
        size_t    unsolved = 0;
        for (size_t k = 0; k < 300; ++k) {
            const auto u = controller.step(ColVec{0.0F}, x.as<float>());
            unsolved += (controller.last_qp_status() != QPStatus::Success) ? 1U : 0U;
            x = plant_step(x, static_cast<double>(u));
        }
        CHECK(unsolved == 0);
    }
}

TEST_CASE("float MPC with soft limits in unlike units brakes from outside one, whatever its QP reports") {
    //! A position in m beside a speed in rpm, one slack for both at the default softness: in float the
    //! speed's row hardly reaches the slack and some solves read Infeasible, which with every row soft
    //! is never so. The command is the plan's, full braking, not the input held at 0.
    constexpr StateSpace plant{.A = {{0.0, 1e-4}, {0.0, -1.0}}, .B = {{0.0}, {2000.0}}, .C = {{1.0, 0.0}}};
    const auto           art = design::mpc<20, 5>(
        plant, 0.01, design::MPCCost{.Qy = 1e4, .Rdu = 0.01}, design::ActuatorLimits{.lower = {-20.0}, .upper = {20.0}},
        design::StateLimits{.states = {0, 1}, .lower = {-0.01, -3000.0}, .upper = {0.01, 3000.0}}, design::TrackedOutputs{}
    );
    REQUIRE(art.success);
    const StateSpace model = *discretize(plant, 0.01);
    const auto       peak = [&]<typename T>(T) {
        MPC       controller{damp::as<T>(art)};
        ColVec<2> x{0.0, 4000.0};
        double    worst = 0.0;
        for (size_t k = 0; k < 200; ++k) {
            const auto u = static_cast<double>(controller.step(ColVec{T{0}}, x.as<T>()));
            if (k == 0) {
                CHECK(u == doctest::Approx(-20.0));
            }
            x = (model.A * x) + (model.B * ColVec{u});
            worst = damp::max(worst, damp::abs(x(0)));
        }
        return worst;
    };
    CHECK(peak(0.0F) == doctest::Approx(peak(0.0)).epsilon(0.05));
}

TEST_CASE_TEMPLATE("MPC rests on a soft output bound the reference lies beyond", T, float, double) {
    //! r = 1 above the soft ceiling y ≤ 0.5: the output settles on the ceiling plus the slack the
    //! cost buys, 30·0.5/(30 + ρ) = 1.5·10⁻⁴, with soft rows active on every tick from then on.
    //! On the Gram factor the float input chattered by 10⁻² there.
    const auto art = design::mpc<30, 10>(double_integrator, move_weight(0.01), soft_box, soft_moves, design::OutputLimits{.outputs = {0}, .upper = {0.5}}, design::TrackedOutputs{});
    REQUIRE(art.success);
    MPC controller{damp::as<T>(art)};
    MPC reference{art};

    ColVec<2> x{};
    size_t    unsolved = 0;
    double    worst_move = 0.0;
    double    y_low = 1.0;
    double    y_high = 0.0;
    double    u_tail = 0.0;
    for (size_t k = 0; k < 400; ++k) {
        const ColVec<2, T> x_read{damp::as<T>(x)};
        const auto         u = controller.step(ColVec<1, T>{T{1}}, x_read);
        unsolved += (controller.last_qp_status() != QPStatus::Success) ? 1U : 0U;
        const auto u_ref = reference.step(ColVec{1.0}, ColVec<2>{damp::as<double>(x_read)});
        worst_move = damp::max(worst_move, damp::abs(static_cast<double>(u) - u_ref));
        reference.back_calculate(ColVec<1>{static_cast<double>(u)});
        x = plant_step(x, static_cast<double>(u));
        if (k >= 300) {
            y_low = damp::min(y_low, x(0));
            y_high = damp::max(y_high, x(0));
            u_tail = damp::max(u_tail, damp::abs(static_cast<double>(u)));
        }
    }
    CHECK(unsolved == 0);
    CHECK(worst_move <= 65536.0 * static_cast<double>(eps<T>())); // as above; measured 8·10⁻⁴ in float
    CHECK(y_low > 0.5);
    CHECK(y_high < 0.5 + 2.0e-4);
    CHECK(static_cast<double>(controller.last_slack()) == doctest::Approx(1.5e-4).epsilon(0.05));
    CHECK(u_tail < 1e-3); // at rest on the bound: 2·10⁻⁴ in float
}

TEST_CASE_TEMPLATE("MPC under a hard output ceiling below the reference: a solved tick meets its rows", T, float, double) {
    //! r = 1 above a hard ceiling y ≤ 0.8: the output brakes onto the ceiling and stays, hard
    //! rows active on every tick. A QP on the edge of infeasible is a hard ceiling's lot (the
    //! plan rides it with no margin, and a rounded state can be past it); what a Success must
    //! mean is that the point meets every row. On the Gram factor 200 of these 300 float ticks
    //! returned Success with a row violated by up to 1.2·10⁵·ε of its terms.
    constexpr design::OutputLimits ceiling{.outputs = {0}, .upper = {0.8}, .softness = {.upper = {0.0}}};
    const auto                     run = [](const auto& art) {
        REQUIRE(art.success);
        using A = std::remove_cvref_t<decltype(art.mpc)>;
        using Recorder = RecordingSolver<A::NZ1, 2 * A::NI1, T>;
        constexpr size_t r_y = A::NZR + A::NMOVES; // the output rows, after Δu's (with the move limit) and u's: their upper sides
        MPC              controller{damp::as<T>(art), Recorder{}};

        ColVec<2>    x{};
        size_t       stalled = 0;    // MaxIterations or Degenerate: the solver gave up
        size_t       infeasible = 0; // the rounded state past the ceiling's reach
        size_t       on_ceiling = 0; // ticks with a hard output row active
        double       peak = 0.0;
        KktResiduals worst{};
        for (size_t k = 0; k < 300; ++k) {
            const ColVec<2, T> x_read{damp::as<T>(x)};
            const auto         u = controller.step(ColVec<1, T>{T{1}}, x_read);
            const auto         status = controller.last_qp_status();
            infeasible += (status == QPStatus::Infeasible) ? 1U : 0U;
            stalled += (status == QPStatus::MaxIterations || status == QPStatus::Degenerate) ? 1U : 0U;
            if (status == QPStatus::Success) {
                worst.take_worst(kkt_residuals(controller.qp_solver()));
                bool active = false;
                for (size_t row = r_y; row < r_y + 20; ++row) { // the upper output rows
                    active = active || controller.qp_solver().result.lambda(row) > T{0};
                }
                on_ceiling += active ? 1U : 0U;
            }
            x = plant_step(x, static_cast<double>(u));
            peak = damp::max(peak, x(0));
        }
        const double e = static_cast<double>(eps<T>());
        CHECK(stalled == 0);
        CHECK(infeasible <= 6); // 2 to 3 in float, none in double
        CHECK(on_ceiling > 250);
        CHECK(worst.primal <= ((64.0 * 10.0) + 16.0) * e); // the solver's row tolerance; measured 306·ε
        CHECK(worst.tight <= 16.0 * e);
        CHECK(worst.lambda_min >= 0.0);
        CHECK(peak <= 0.8 + 1e-6); // the plant is the model: over by the rounding of the state read, 10⁻⁷ in float
        CHECK(x(0) == doctest::Approx(0.8).epsilon(1e-5));
    };
    SUBCASE("the input free to move") {
        run(design::mpc<20, 8>(double_integrator, move_weight(0.01), soft_box, ceiling, design::TrackedOutputs{}));
    }
    SUBCASE("the moves limited") {
        run(design::mpc<20, 8>(double_integrator, move_weight(0.01), soft_box, soft_moves, ceiling, design::TrackedOutputs{}));
    }
}

TEST_CASE("back_calculate with a feedforward: the command is the law's share, and the loop settles on r") {
    //! The held input already carried u_ff, the user added it again: y = 1.092 for u_ff = 0.2.
    const StateSpace plant{.A = {{0.9}}, .B = {{0.1}}, .C = {{1.0}}, .Ts = 0.1};
    const auto       art = design::mpc<10, 3>(plant, move_weight(0.1), design::TrackedOutputs{});
    REQUIRE(art.success);
    MPC    law{art};
    double x = 0.0;
    double total = 0.0;
    for (size_t k = 0; k < 400; ++k) {
        const auto command = law.step(ColVec{1.0}, ColVec<1>{x});
        total = command + 0.2;
        law.back_calculate(ColVec<1>{total}, ColVec{0.2});
        x = (0.9 * x) + (0.1 * total);
    }
    CHECK(x == doctest::Approx(1.0).epsilon(1e-6));
    CHECK(total == doctest::Approx(1.0).epsilon(1e-6));
}

namespace {

/// A constant declared outside the template that reads it.
constexpr double kMoveWeight = 0.01;

/// One design in a template whose horizon is its parameter, each weight written another way.
template<size_t NP>
constexpr bool weights_reach_the_design() {
    constexpr double local = 10.0;
    const auto       named = design::mpc<NP, 2>(double_integrator, design::MPCCost<double, double, double>{.Qy = 10.0, .Rdu = 0.01, .Ru = 0.5});
    const auto       same = [&](const auto& res) { return res.success && res.mpc.H == named.mpc.H && res.mpc.F_x == named.mpc.F_x; };
    return same(design::mpc<NP, 2>(double_integrator, design::MPCCost{.Qy = 10.0, .Rdu = 0.01, .Ru = 0.5}))
        && same(design::mpc<NP, 2>(double_integrator, design::MPCCost{.Qy = local, .Rdu = kMoveWeight, .Ru = 0.5}))
        && same(design::mpc<NP, 2>(double_integrator, design::MPCCost{.Qy = Matrix{{10.0}}, .Rdu = 0.01, .Ru = 0.5}))
        && design::mpc<NP, 2>(double_integrator, design::MPCCost{}).mpc.H == design::mpc<NP, 2>(double_integrator, design::MPCCost{.Qy = 1.0, .Rdu = 1.0, .Ru = 0.0}).mpc.H;
}

} // namespace

TEST_CASE("an MPCCost's weights reach the design from inside a template, literals and constants too, and the default is the identity (#751)") {
    //! clang dropped a weight set to one (llvm/llvm-project#114870), and the design ran on its default.
    static_assert(weights_reach_the_design<6>());
}

TEST_CASE("MPCCost, ActuatorLimits and the limits options take their sizes from the fields they set") {
    using design::ActuatorLimits;
    using design::MPCCost;
    using design::OutputLimits;
    //! Each weight's type is its value's, a weight left out Unset: the design sizes the cost from the plant.
    using design::Unset;
    constexpr MPCCost siso{.Qy = {}, .Rdu = 1.6};
    static_assert(damp::is_same_v<decltype(siso), const MPCCost<Unset, double>> && siso.Rdu == 1.6);
    constexpr MPCCost two_outputs{.Qy = diag(20.0, 1.0), .Rdu = 0.1};
    static_assert(damp::is_same_v<decltype(two_outputs), const MPCCost<Matrix<2, 2>, double>>);
    static_assert(design::detail::mpc_cost_fits<MPCCost<Matrix<2, 2>, double>, 1, 2> && !design::detail::mpc_cost_fits<MPCCost<Matrix<2, 2>, double>, 1, 1>);
    static_assert(design::detail::stage_cost_of<2, 2, double>(MPCCost{}).Rdu == Matrix<2, 2>::identity()); // left out: the identity, sized from the plant
    //! The terminal weight's type is its value's: none (MPCCost::Qy), a scalar or a Matrix.
    static_assert(damp::is_same_v<decltype(design::TerminalCost{}), design::TerminalCost<design::Unset>>);
    static_assert(damp::is_same_v<decltype(design::TerminalCost{.Qy = 2.0}), design::TerminalCost<double>>);
    static_assert(damp::is_same_v<decltype(design::TerminalCost{.Qy = diag(20.0, 1.0)}), design::TerminalCost<Matrix<2, 2>>>);
    static_assert(design::detail::terminal_choice(two_outputs.Qy, design::TerminalCost{}).Qy == two_outputs.Qy);
    static_assert(design::detail::terminal_choice(two_outputs.Qy, design::TerminalCost{.Qy = diag(1.0, 0.0)}).Qy == diag(1.0, 0.0));
    static_assert(design::detail::terminal_choice(two_outputs.Qy).kind == design::detail::MPCTerminal::dare_cost);
    constexpr MPCCost two_inputs{.Qy = {}, .Rdu = diag(0.1, 0.2)};
    static_assert(damp::is_same_v<decltype(two_inputs), const MPCCost<Unset, Matrix<2, 2>>>);

    constexpr ActuatorLimits limits{.lower = {0.0}, .upper = {40.0}};
    static_assert(damp::is_same_v<decltype(limits), const ActuatorLimits<1>> && limits.upper[0] == 40.0);
    //! The braces give the inputs and the scalar.
    constexpr ActuatorLimits two_actuator_limits{.lower = {0.0, -1.0}, .upper = {40.0, 1.0}};
    static_assert(damp::is_same_v<decltype(two_actuator_limits), const ActuatorLimits<2>>);
    constexpr double kMax = damp::numeric_limits<double>::max();
    constexpr auto   box = [](const auto& option) { return design::detail::actuator_limits_of<std::remove_cvref_t<decltype(option)>::inputs, double>(option); };
    static_assert(box(two_actuator_limits).lower(1) == -1.0 && box(two_actuator_limits).upper(0) == 40.0);
    //! An end left out is unbounded, as a Bounds' is, whatever the count the other end gives.
    constexpr ActuatorLimits ceiling{.upper = {1.0}};
    static_assert(damp::is_same_v<decltype(ceiling), const ActuatorLimits<1>> && box(ceiling).lower(0) == -kMax && box(ceiling).upper(0) == 1.0);
    constexpr ActuatorLimits floors{.lower = {0.0, -1.0, -2.0}};
    static_assert(damp::is_same_v<decltype(floors), const ActuatorLimits<3>> && box(floors).lower(2) == -2.0 && box(floors).upper(1) == kMax);
    static_assert(box(ActuatorLimits{}).lower(0) == -kMax && box(ActuatorLimits{}).upper(0) == kMax);
    //! Integer entries are the limits they say; mixed entries name the type, as a Matrix literal's do.
    static_assert(damp::is_same_v<decltype(ActuatorLimits{.upper = {40}}), ActuatorLimits<1, int>> && box(ActuatorLimits{.upper = {40}}).upper(0) == 40.0);
    static_assert(box(ActuatorLimits<2>{.lower = {0, -1.5}}).lower(1) == -1.5);
    //! The move limit deduces the same way.
    constexpr design::ActuatorRateLimits moves{.lower = {-0.2}, .upper = {0.2}};
    static_assert(damp::is_same_v<decltype(moves), const design::ActuatorRateLimits<1>> && moves.upper[0] == 0.2);
    constexpr design::ActuatorRateLimits up{.upper = {0.5}};
    static_assert(design::detail::actuator_rate_limits_of<1, double>(up).lower(0) == -kMax && design::detail::actuator_rate_limits_of<1, double>(up).upper(0) == 0.5);
    constexpr design::ActuatorRateLimits two_moves{.lower = {-1.0f, -2.0f}, .upper = {1.0f, 2.0f}};
    static_assert(damp::is_same_v<decltype(two_moves), const design::ActuatorRateLimits<2, float>>);
    constexpr design::ActuatorRateLimits<2> spelled{.lower = {-1.0, -1.0}, .upper = {1.0, 1.0}};
    static_assert(spelled.upper[1] == 1.0);
    //! Inside a function template too, on g++ and clang, the spellings above, and an end set to a
    //! constant declared outside the template, which llvm/llvm-project#114870 leaves undeduced in a ColVec field.
    static_assert(deduced_in_template<0>());

    //! The bounded outputs' count from the list; a side made hard with braces, which deduce nothing.
    constexpr OutputLimits pair{.outputs = {1, 2}, .lower = {-0.4, -0.26}, .upper = {0.4, 0.26}};
    static_assert(damp::is_same_v<decltype(pair), const OutputLimits<2>> && pair.outputs[1] == 2 && pair.softness.lower(1) == 1.0);
    constexpr OutputLimits hard_cap{.outputs = {0}, .upper = {1.02}, .softness = {.upper = {0.0}}};
    static_assert(damp::is_same_v<decltype(hard_cap), const OutputLimits<1>> && hard_cap.softness.upper(0) == 0.0 && hard_cap.softness.lower(0) == 1.0);
    //! The terminal set's room is named, as its facet count is known only once the set is computed.
    static_assert(damp::is_same_v<decltype(design::InvariantSet<64>{.target_margin = 0.1}), design::InvariantSet<64, double>> && design::InvariantSet<64>{}.target_margin == 0.05);
    static_assert(design::detail::terminal_rows<design::InvariantSet<64>> == 64 && design::detail::terminal_rows<design::DareCost> == 0);
    static_assert(design::QPIterations{40}.budget == 40);
}

TEST_CASE("an MPC takes its reference and input target braced, one value per channel, or as a scalar") {
    design::MPCCost weights{.Qy = {}, .Rdu = {}, .Ru = Matrix<1, 1>{0.1}};
    const auto      art = design::mpc<8, 4>(double_integrator_full, weights, design::TrackedOutputs{{0}});
    REQUIRE(art.success);
    const ColVec x{1.0, -0.5};

    //! One input: the target as its scalar or braced, as the ColVec it holds.
    MPC by_vector{art};
    MPC by_braces{art};
    MPC by_scalar{art};
    CHECK(by_vector.set_input_target(ColVec{-0.2}));
    CHECK(by_braces.set_input_target({-0.2}));
    CHECK(by_scalar.set_input_target(-0.2));
    for (size_t k = 0; k < 4; ++k) {
        CHECK(by_braces.input_target_preview()[k] == ColVec{-0.2});
        CHECK(by_scalar.input_target_preview()[k] == ColVec{-0.2});
    }

    //! One held output: the reference as its scalar, or the ColVec it is.
    const double u_vector = by_vector.step(ColVec{0.3}, x);
    CHECK(by_scalar.step(0.3, x) == doctest::Approx(u_vector).epsilon(1e-12));

    //! Two inputs, both outputs held: the target and the reference braced, one value per channel.
    const StateSpace two{.A = {{0.9, 0.1}, {0.0, 0.0}}, .B = {{0.1, 0.0}, {0.0, 1.0}}, .C = {{1.0, 0.0}, {0.0, 1.0}}, .Ts = Ts};
    design::MPCCost  w2{.Qy = {}, .Rdu = {}, .Ru = diag(0.1, 0.1)};
    const auto       art2 = design::mpc<2, 1>(two, w2, design::TrackedOutputs{});
    REQUIRE(art2.success);
    MPC two_inputs{art2};
    MPC two_braced{art2};
    MPC two_mixed{art2};
    MPC two_converted{art2};
    CHECK(two_inputs.set_input_target({0.1, 0.2}));
    CHECK(two_inputs.input_target_preview()[0] == ColVec{0.1, 0.2});
    const ColVec x2{0.4, -0.1};
    const double u_two = two_braced.step(ColVec{0.3, 0.0}, x2)(0);
    CHECK(two_mixed.step({0.3, 0.0}, x2)(0) == doctest::Approx(u_two).epsilon(1e-12));
    CHECK(two_converted.step({0.3, 0}, x2)(0) == doctest::Approx(u_two).epsilon(1e-12)); // any value that converts
}
