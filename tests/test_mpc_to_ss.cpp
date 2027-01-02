// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_mpc_to_ss.cpp
 * @brief MPCResult::unconstrained_law(), the unconstrained MPC as a block on [r; d; x]: the steady-state
 *        target's maps folded into its r and d gains, so the block closed around the plant is the
 *        runtime's loop for every terminal option and with Ru, its poles the ones design::mpc
 *        certified and its DC gain from r the target's.
 */

#include <cmath>
#include <cstddef>
#include <type_traits>
#include <utility>

#include "damp/analysis/norms.hpp"
#include "damp/backend.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/disturbance.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/status.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/math/complex.hpp"
#include "damp/matrix/eigen.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "doctest.h"
#include "ulps.hpp"

using namespace damp;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.1;

/// Double integrator at kTs, the state measured, the position read.
constexpr StateSpace kDouble{.A = {{1.0, kTs}, {0.0, 1.0}}, .B = {{0.5 * kTs * kTs}, {kTs}}, .C = {{1.0, 0.0}}, .Ts = kTs};

/// Two lags in a row, both read, continuous: x₁' = −x₁ + u, x₂' = x₁ − x₂.
constexpr StateSpace<2, 1, 2> kLags{.A = {{-1.0, 0.0}, {1.0, -1.0}}, .B = {{1.0}, {0.0}}, .C = Matrix<2, 2>::identity()};

/// A damped mass, the position read, continuous.
constexpr StateSpace kDampedMass{.A = {{0.0, 1.0}, {-2.0, -0.6}}, .B = {{0.0}, {1.5}}, .C = {{1.0, 0.0}}};

/// Actuator limits wide enough to stay inactive on these runs: the QP scales u by their range (100), which leaves the law as it was (#255).
constexpr design::ActuatorLimits kLoose{.lower = {-50.0}, .upper = {50.0}};

/// Move limits as loose: the QP carries their rows, never active.
constexpr design::ActuatorRateLimits kLooseMoves{.lower = {-20.0 / kTs}, .upper = {20.0 / kTs}}; // 20 a tick

/// The move weight, and Ru pulling the input toward the target's.
auto weights() {
    return design::MPCCost{.Qy = {}, .Rdu = 0.05, .Ru = 0.2};
}

/// The runs' length.
constexpr size_t kSteps = 60;

/// The inputs of a block.
template<typename Block>
constexpr size_t inputs = std::remove_cvref_t<decltype(std::declval<Block>().B)>::cols();

/// The largest gap between two signals over a run, and the larger one's peak: they agree to
/// rounding when the gap is a few ulps of the peak (within_ulps with the peak as its scale).
struct Gap {
    double worst = 0.0; ///< max |a − b|
    double peak = 0.0;  ///< max |a|, |b|

    void take(double a, double b) {
        worst = std::fmax(worst, std::fabs(a - b));
        peak = std::fmax(peak, std::fmax(std::fabs(a), std::fabs(b)));
    }

    /** @brief The gap in ulps of the peak. */
    [[nodiscard]] double ulps() const { return worst / (damp::eps<double>() * peak); }

    /** @brief Whether the gap is within @p n ulps of the peak. */
    [[nodiscard]] bool within(double n) const { return within_ulps(worst, 0.0, n, peak); }
};

/// The gaps of a run: the outputs and the commands.
struct LoopGap {
    Gap y{}; ///< The outputs read
    Gap u{}; ///< The commands
};

/**
 * The block @p c closed around the law's model x⁺ = A·x + B·u + B_d·d, y = C·x, its x the model's
 * state: the state [x; u_prev], the inputs [r; d] (its NR references, then d), the outputs [y; u].
 */
template<size_t NR, typename Block, size_t NX, size_t NU, size_t NY, size_t ND>
StateSpace<NX + NU, NR + ND, NY + NU> closed(const Block& c, const Matrix<NX, NX>& A, const Matrix<NX, NU>& B, const Matrix<NY, NX>& C, const Matrix<NX, ND>& Bd) {
    constexpr size_t     NW = NR + ND;
    const Matrix<NU, NX> Dx = mat::block<NU, NX>(c.D, 0, NW);
    const Matrix<NU, NX> Bx = mat::block<NU, NX>(c.B, 0, NW);
    const Matrix<NU, NW> Dw = mat::block<NU, NW>(c.D, 0, 0);
    const Matrix<NU, NW> Bw = mat::block<NU, NW>(c.B, 0, 0);
    Matrix<NX, NW>       E{}; // d into the plant, after the references
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < ND; ++j) {
            E(i, NR + j) = Bd(i, j);
        }
    }
    StateSpace<NX + NU, NW, NY + NU> out{.Ts = c.Ts};
    mat::block<NX, NX>(out.A, 0, 0) = A + (B * Dx);
    mat::block<NX, NU>(out.A, 0, NX) = B * c.C;
    mat::block<NU, NX>(out.A, NX, 0) = Bx;
    mat::block<NU, NU>(out.A, NX, NX) = c.A;
    mat::block<NX, NW>(out.B, 0, 0) = (B * Dw) + E;
    mat::block<NU, NW>(out.B, NX, 0) = Bw;
    mat::block<NY, NX>(out.C, 0, 0) = C;
    mat::block<NU, NX>(out.C, NY, 0) = Dx;
    mat::block<NU, NU>(out.C, NY, NX) = c.C;
    mat::block<NU, NW>(out.D, NY, 0) = Dw;
    return out;
}

/**
 * The block @p c closed through its filter @p obs around the plant x⁺ = A·x + B·u + E·w, y = C·x:
 * the state [x; ŝ; u_prev], ŝ = [x̂; d̂] the filter's estimate at the last tick (the current form
 * on its model, gain M), the inputs [r; w], the outputs [y; u]. The block reads x̂, the law's NXL
 * leading states of ŝ, and d̂, its last ND. Each tick: ŝ = (I − M·C_f)(A_f·ŝ + B_f·u_prev) + M·y,
 * then u from [r; d̂; x̂].
 */
template<size_t NR, size_t NXL, size_t ND, typename Block, typename Observer, size_t NX, size_t NU, size_t NY, size_t NW>
auto through_filter(const Block& c, const Observer& obs, const Matrix<NX, NX>& A, const Matrix<NX, NU>& B, const Matrix<NY, NX>& C, const Matrix<NX, NW>& E) {
    constexpr size_t     NF = std::remove_cvref_t<decltype(obs.M)>::rows();
    constexpr size_t     NS = NX + NF + NU;
    const Matrix<NF, NF> ImMC = Matrix<NF, NF>::identity() - (obs.M * obs.sys.C);
    const Matrix<NF, NF> Phi = ImMC * obs.sys.A;
    const Matrix<NF, NU> Psi = ImMC * obs.sys.B;
    const Matrix<NF, NX> MC = obs.M * C;
    Matrix<NU, NF>       G{}; // the block's output on ŝ: its x̂ and d̂ columns
    Matrix<NU, NF>       H{}; // and its state's
    const Matrix<NU, NR> Dr = mat::block<NU, NR>(c.D, 0, 0);
    const Matrix<NU, NR> Br = mat::block<NU, NR>(c.B, 0, 0);
    for (size_t i = 0; i < NU; ++i) {
        for (size_t j = 0; j < ND; ++j) {
            G(i, NF - ND + j) = c.D(i, NR + j);
            H(i, NF - ND + j) = c.B(i, NR + j);
        }
        for (size_t j = 0; j < NXL; ++j) {
            G(i, j) = c.D(i, NR + ND + j);
            H(i, j) = c.B(i, NR + ND + j);
        }
    }
    StateSpace<NS, NR + NW, NY + NU> out{.Ts = c.Ts};
    mat::block<NX, NX>(out.A, 0, 0) = A + (B * (G * MC));
    mat::block<NX, NF>(out.A, 0, NX) = B * (G * Phi);
    mat::block<NX, NU>(out.A, 0, NX + NF) = B * (c.C + (G * Psi));
    mat::block<NF, NX>(out.A, NX, 0) = MC;
    mat::block<NF, NF>(out.A, NX, NX) = Phi;
    mat::block<NF, NU>(out.A, NX, NX + NF) = Psi;
    mat::block<NU, NX>(out.A, NX + NF, 0) = H * MC;
    mat::block<NU, NF>(out.A, NX + NF, NX) = H * Phi;
    mat::block<NU, NU>(out.A, NX + NF, NX + NF) = c.A + (H * Psi);
    mat::block<NX, NR>(out.B, 0, 0) = B * Dr;
    mat::block<NX, NW>(out.B, 0, NR) = E;
    mat::block<NU, NR>(out.B, NX + NF, 0) = Br;
    mat::block<NY, NX>(out.C, 0, 0) = C;
    mat::block<NU, NX>(out.C, NY, 0) = G * MC;
    mat::block<NU, NF>(out.C, NY, NX) = G * Phi;
    mat::block<NU, NU>(out.C, NY, NX + NF) = c.C + (G * Psi);
    mat::block<NU, NR>(out.D, NY, 0) = Dr;
    return out;
}

/**
 * The closed loop @p cl and the runtime driven side by side from rest on the plant
 * x⁺ = A·x + B·u + E·w, y = C·x, the inputs w at tick k from @p input(k): @p tick(w, x) is the
 * runtime's command at the plant state x. The outputs and the commands compared.
 */
template<typename Closed, size_t NX, size_t NU, size_t NY, size_t NW, typename Input, typename Tick>
LoopGap side_by_side(const Closed& cl, const Matrix<NX, NX>& A, const Matrix<NX, NU>& B, const Matrix<NY, NX>& C, const Matrix<NX, NW>& E, Input input, Tick tick) {
    constexpr size_t NS = std::remove_cvref_t<decltype(cl.A)>::rows();
    ColVec<NS>       s{};
    ColVec<NX>       x{};
    LoopGap          gap{};
    for (size_t k = 0; k < kSteps; ++k) {
        const ColVec<NW>      w = input(k);
        const ColVec<NY + NU> out = (cl.C * s) + (cl.D * w);
        s = (cl.A * s) + (cl.B * w);
        const ColVec<NY> y = C * x;
        const ColVec<NU> u = tick(w, x);
        for (size_t i = 0; i < NY; ++i) {
            gap.y.take(out(i), y(i));
        }
        for (size_t j = 0; j < NU; ++j) {
            gap.u.take(out(NY + j), u(j));
        }
        x = (A * x) + (B * u) + (E * w);
    }
    return gap;
}

/// The block's command at the runtime's own u_prev (last_command(), before its step) and inputs [w; x]: the law's one tick.
template<typename Block, size_t NW, size_t NXL>
double block_at(const Block& c, const ColVec<1>& u_prev, const ColVec<NW>& w, const ColVec<NXL>& x) {
    return ((c.C * u_prev) + (c.D * damp::detail::stacked(w, x)))(0);
}

/**
 * κ(H_z), the condition of the QP's Hessian on the moves: the runtime solves H_z·Z = −f each tick,
 * so its move is accurate to κ·ε of its size, and the block's gains, columns of H_z⁻¹, as well.
 * Two computations of the same law then agree to κ ulps of the signals.
 */
template<typename Art>
double hessian_condition(const Art& a) {
    constexpr size_t             NMOVES = Art::NMOVES;
    const Matrix<NMOVES, NMOVES> Hz = mat::block<NMOVES, NMOVES>(a.H, 0, 0);
    const auto                   eig = mat::eigenvalues(Hz);
    REQUIRE(eig.success);
    double lo = eig.values[0].real();
    double hi = lo;
    for (size_t i = 1; i < NMOVES; ++i) {
        lo = std::fmin(lo, eig.values[i].real());
        hi = std::fmax(hi, eig.values[i].real());
    }
    REQUIRE(lo > 0.0);
    return hi / lo;
}

/// The runtime's tick left the QP unconstrained: solved, no row ever taken into the active set.
template<typename Law>
bool unconstrained(const Law& law) {
    return law.last_qp_status() == QPStatus::Success && law.last_iterations() == 0;
}

/**
 * The poles design::mpc certified for @p res on its law's model (A, B): the first move's gain K on
 * z = [x − x_t; u′_prev − u′_t], closed on the Δu form's model with B scaled as the QP's.
 */
template<typename Result, size_t NX, size_t NU>
damp::array<damp::complex<double>, NX + NU> certified_poles(const Result& res, const Matrix<NX, NX>& A, const Matrix<NX, NU>& B) {
    Matrix<NX, NU> Bs = B;
    for (size_t i = 0; i < NX; ++i) {
        for (size_t j = 0; j < NU; ++j) {
            Bs(i, j) *= res.mpc.scale_u(j);
        }
    }
    const auto m = design::detail::mpc_terminal_model(A, Bs);
    const auto K = design::detail::mpc_first_move_gain(res.mpc);
    REQUIRE(K.has_value());
    const auto loop = design::detail::given_gain_on(m.A, m.B, *K, res.mpc.Ts);
    REQUIRE(loop.success);
    return loop.e;
}

/// Whether @p a and @p b are the same poles, each within @p tol of one of the other's, paired once.
template<size_t N>
bool same_poles(const damp::array<damp::complex<double>, N>& a, const damp::array<damp::complex<double>, N>& b, double tol) {
    damp::array<bool, N> used{};
    for (size_t i = 0; i < N; ++i) {
        size_t best = N;
        double gap = 0.0;
        for (size_t j = 0; j < N; ++j) {
            const double d = (a[i] - b[j]).abs();
            if (!used[j] && (best == N || d < gap)) {
                best = j;
                gap = d;
            }
        }
        if (best == N || !(gap <= tol * (1.0 + a[i].abs()))) {
            return false;
        }
        used[best] = true;
    }
    return true;
}

/// The poles of a closed loop.
template<size_t N>
damp::array<damp::complex<double>, N> poles_of(const Matrix<N, N>& A) {
    const auto eig = mat::eigenvalues(A);
    REQUIRE(eig.success);
    return eig.values;
}

/**
 * The law in absolute coordinates, the block MPCArtifacts::to_ss() gave before the target was
 * folded in (single input and output): r through the QP's own reference columns held over the
 * horizon, d through its disturbance columns, x and u_prev as they are, the input target at 0.
 * Exact only where the target's pull cancels: a TerminalCost and no Ru.
 */
template<typename Art>
StateSpace<1, 1 + Art::NDM + Art::NXL, 1> absolute_block(const Art& a) {
    constexpr size_t             NMOVES = Art::NMOVES;
    constexpr size_t             NX = Art::NXL;
    constexpr size_t             ND = Art::NDM;
    const Matrix<NMOVES, NMOVES> Hz = mat::block<NMOVES, NMOVES>(a.H, 0, 0);
    const auto                   Gx = mat::cholesky_solve(Hz, a.F_x);
    const auto                   Gr = mat::cholesky_solve(Hz, a.F_r);
    REQUIRE(Gx.has_value());
    REQUIRE(Gr.has_value());
    const double                  su = a.scale_u(0);
    StateSpace<1, 1 + ND + NX, 1> out{.Ts = a.Ts};
    double                        held = 0.0;
    for (size_t kb = 0; kb < Art::shape.np; ++kb) {
        held += (*Gr)(0, kb);
    }
    out.B(0, 0) = (su * held) / a.scale_y(0);
    for (size_t j = 0; j < ND; ++j) {
        out.B(0, 1 + j) = -su * (*Gx)(0, NX + 1 + j);
    }
    for (size_t j = 0; j < NX; ++j) {
        out.B(0, 1 + ND + j) = -su * (*Gx)(0, j);
    }
    out.A(0, 0) = 1.0 - (*Gx)(0, NX);
    out.C = out.A;
    out.D = out.B;
    return out;
}

/// The reference of a run: 1, then −0.5 from halfway.
double reference(size_t k) {
    return (k < kSteps / 2) ? 1.0 : -0.5;
}

} // namespace

TEST_SUITE("MPC unconstrained law") {
    TEST_CASE("closed around the plant, the block is the runtime's loop with the terminal cost and Ru: the certified poles, unit DC gain from r") {
        const auto res = design::mpc<15, 5>(kDouble, weights(), kLoose, kLooseMoves, design::TrackedOutputs{});
        REQUIRE(res.success);
        const double kappa = hessian_condition(res.mpc); // the ulps two computations of the law agree to
        const auto   c = res.unconstrained_law();        // state u_prev, in [r; x], out u
        static_assert(std::remove_cvref_t<decltype(c.A)>::rows() == 1 && inputs<decltype(c)> == 3);
        CHECK(c.Ts == kTs);

        const auto cl = closed<1>(c, kDouble.A, kDouble.B, kDouble.C, Matrix<2, 0>{});
        MPC        law{res};
        bool       free = true;
        Gap        tick{};
        const auto gap = side_by_side(
            cl, kDouble.A, kDouble.B, kDouble.C, Matrix<2, 1>{}, [](size_t k) { return ColVec<1>{reference(k)}; },
            [&](const ColVec<1>& w, const ColVec<2>& x) {
            const ColVec<1> u_prev = law.last_command();
            const ColVec<1> u = law.step(w, x);
            free = free && unconstrained(law);
            tick.take(block_at(c, u_prev, w, x), u(0));
            return u;
        }
        );
        MESSAGE("κ(H_z) ", kappa, "; in ulps of the peak, the block at the runtime's state ", tick.ulps(), ", closed around the plant: y ", gap.y.ulps(), ", u ", gap.u.ulps());
        CHECK(free);
        CHECK(tick.within(kappa));
        CHECK(gap.y.within(kappa));
        CHECK(gap.u.within(kappa));

        const auto dc = analysis::dcgain(cl);
        REQUIRE(dc.has_value());
        CHECK(within_ulps((*dc)(0, 0), 1.0, 64.0));
        CHECK(same_poles(poles_of(cl.A), certified_poles(res, kDouble.A, kDouble.B), 1e-12));

        //! The float design (as<float>()) gives the same block, to κ ulps of float.
        const auto cf = res.as<float>().unconstrained_law();
        CHECK(within_ulps(cf.A, c.A.as<float>(), static_cast<float>(kappa)));
        CHECK(within_ulps(cf.B, c.B.as<float>(), static_cast<float>(kappa)));
    }

    TEST_CASE("a limit that never binds leaves the law as it was: the block with and without one (#255)") {
        //! The QP scales each signal by its limits' range, and the cost stays on the signal itself.
        constexpr StateSpace         plant{.A = {{0.9}}, .B = {{0.1}}, .C = {{1.0}}, .Ts = kTs};
        const design::MPCCost        cost{.Qy = 1.0, .Rdu = 1.0, .Ru = 0.1};
        const design::TrackedOutputs held{};
        const auto                   free = design::mpc<10, 3>(plant, cost, held);
        REQUIRE(free.success);
        const auto   c = free.unconstrained_law();
        const double n = hessian_condition(free.mpc); // the ulps two computations of the law agree to
        const auto   same = [&](const auto& res) {
            REQUIRE(res.success);
            const auto b = res.unconstrained_law();
            CHECK(within_ulps(b.A, c.A, n, 1.0));
            CHECK(within_ulps(b.D, c.D, n, c.D.norm()));
            CHECK(within_ulps(damp::as<float>(res).unconstrained_law().D, c.D.as<float>(), static_cast<float>(n), static_cast<float>(c.D.norm())));
        };
        same(design::mpc<10, 3>(plant, cost, held, design::ActuatorLimits{.lower = {0.0}, .upper = {40.0}}));
        same(design::mpc<10, 3>(plant, cost, held, design::ActuatorLimits{.lower = {-1000.0}, .upper = {1000.0}}));
        same(design::mpc<10, 3>(plant, cost, held, design::OutputLimits{.outputs = {0}, .lower = {-500.0}, .upper = {500.0}}));
        same(design::mpc<10, 3>(plant, cost, held, design::StateLimits{.states = {0}, .lower = {-0.01}, .upper = {0.01}}, design::ActuatorLimits{.lower = {-0.1}, .upper = {0.1}}));

        //! A TerminalCost's weight too, and the weights per second of a continuous plant.
        const design::TerminalCost   last{.Qy = 3.0};
        const design::ActuatorLimits wide{.lower = {-1000.0}, .upper = {1000.0}};
        const design::OutputLimits   tall{.outputs = {0}, .lower = {-500.0}, .upper = {500.0}};
        const auto                   bare = design::mpc<20, 3>(kDampedMass, kTs, cost, held, last);
        const auto                   boxed = design::mpc<20, 3>(kDampedMass, kTs, cost, held, last, wide, tall);
        REQUIRE(bare.success);
        REQUIRE(boxed.success);
        const double m = hessian_condition(bare.mpc);
        CHECK(within_ulps(boxed.unconstrained_law().D, bare.unconstrained_law().D, 64.0 * m, bare.unconstrained_law().D.norm())); // the period's exponential on scaled and unscaled data
    }

    TEST_CASE("the slack is in the limited signal's units: a soft limit's range does not change how far it gives (#255)") {
        //! y held at 2 against a soft limit of 1: the same violation whatever the lower end, which
        //! sets the range y is scaled by, and last_slack() reports it.
        constexpr StateSpace plant{.A = {{0.9}}, .B = {{0.1}}, .C = {{1.0}}, .Ts = kTs};
        const auto           settle = [&](double lower) {
            const auto res = design::mpc<10, 3>(plant, design::MPCCost{.Qy = {}, .Rdu = 0.1}, design::SlackWeight{100.0}, design::TrackedOutputs{}, design::OutputLimits{.outputs = {0}, .lower = {lower}, .upper = {1.0}});
            REQUIRE(res.success);
            MPC    law{res};
            double x = 0.0;
            for (size_t k = 0; k < 300; ++k) {
                x = (0.9 * x) + (0.1 * law.step(2.0, ColVec{x}));
                REQUIRE(law.last_qp_status() == QPStatus::Success);
            }
            CHECK(law.last_slack() == doctest::Approx(x - 1.0).epsilon(1e-6));
            return x;
        };
        const double near = settle(-1.0);
        CHECK(near > 1.0 + 1e-4);
        CHECK(settle(-1000.0) == doctest::Approx(near).epsilon(1e-8));
        CHECK(settle(-damp::numeric_limits<double>::max()) == doctest::Approx(near).epsilon(1e-8)); // unbounded: not scaled
    }

    TEST_CASE("without the target, the block in absolute coordinates misses Ru's pull: exact only with no Ru, and with a TerminalCost under a d") {
        //! Ru is posed about the target: in absolute coordinates the r gain is the QP's reference columns
        //! alone, the terminal cost's among them, and a loop that needs an input at rest settles off r.
        const auto mass = discretize(kDampedMass, kTs).sys;
        const auto dare = design::mpc<15, 5>(mass, weights(), kLoose, design::TrackedOutputs{});
        REQUIRE(dare.success);
        const auto old_dc = analysis::dcgain(closed<1>(absolute_block(dare.mpc), mass.A, mass.B, mass.C, Matrix<2, 0>{}));
        const auto new_dc = analysis::dcgain(closed<1>(dare.unconstrained_law(), mass.A, mass.B, mass.C, Matrix<2, 0>{}));
        REQUIRE(old_dc.has_value());
        REQUIRE(new_dc.has_value());
        MESSAGE("DC gain r → y: without the target ", (*old_dc)(0, 0), ", with it ", (*new_dc)(0, 0));
        CHECK(std::fabs((*old_dc)(0, 0) - 1.0) > 0.05);
        CHECK(within_ulps((*new_dc)(0, 0), 1.0, 64.0));

        //! A TerminalCost and no Ru: the target is an equilibrium of the plain cost, whose
        //! gradient is then zero there, so the absolute form is the same law: both blocks agree,
        //! a measured d's column too.
        const auto plain = design::mpc<15, 5>(kDouble, design::MPCCost{.Qy = {}, .Rdu = 0.05}, kLoose, design::MeasuredDisturbance{kDouble.B}, design::TrackedOutputs{}, design::TerminalCost{});
        REQUIRE(plain.success);
        const double kappa = hessian_condition(plain.mpc); // the ulps two computations of the law agree to
        const auto   a = absolute_block(plain.mpc);
        const auto   b = plain.unconstrained_law();
        static_assert(std::is_same_v<decltype(a), decltype(b)>);
        CHECK(within_ulps(a.A, b.A, kappa));
        CHECK(within_ulps(a.B, b.B, kappa));
    }

    TEST_CASE("TrackedOutputs on one output of two: r on the held one, the other settling where the target puts it") {
        const auto lags = discretize(kLags, kTs).value();
        const auto res = design::mpc<20, 5>(lags, design::MPCCost{.Qy = diag(1.0, 10.0), .Rdu = 0.1, .Ru = 0.5}, kLoose, design::TrackedOutputs{{1}});
        REQUIRE(res.success);
        const double kappa = hessian_condition(res.mpc); // the ulps two computations of the law agree to
        const auto   c = res.unconstrained_law();        // in [r; x], r on output 1 alone
        static_assert(inputs<decltype(c)> == 3);

        const auto cl = closed<1>(c, lags.A, lags.B, lags.C, Matrix<2, 0>{});
        MPC        law{res};
        bool       free = true;
        Gap        tick{};
        const auto gap = side_by_side(
            cl, lags.A, lags.B, lags.C, Matrix<2, 1>{}, [](size_t k) { return ColVec<1>{reference(k)}; },
            [&](const ColVec<1>& w, const ColVec<2>& x) {
            const ColVec<1> u_prev = law.last_command();
            const ColVec<1> u = law.step(w, x);
            free = free && unconstrained(law);
            tick.take(block_at(c, u_prev, w, x), u(0));
            return u;
        }
        );
        MESSAGE("κ(H_z) ", kappa, "; in ulps of the peak, the block at the runtime's state ", tick.ulps(), ", closed around the plant: y ", gap.y.ulps(), ", u ", gap.u.ulps());
        CHECK(free);
        CHECK(tick.within(kappa));
        CHECK(gap.y.within(kappa));
        CHECK(gap.u.within(kappa));

        const auto dc = analysis::dcgain(cl);
        REQUIRE(dc.has_value());
        CHECK(within_ulps((*dc)(1, 0), 1.0, 64.0));                           // the held output at r
        CHECK(within_ulps((*dc)(0, 0), res.target.target_y_ref(0, 0), 64.0)); // the other at the target's x₁
        CHECK(same_poles(poles_of(cl.A), certified_poles(res, lags.A, lags.B), 1e-12));
    }

    TEST_CASE("a MeasuredDisturbance: d between r and x, the target under it in d's gain") {
        const auto res = design::mpc<15, 5>(kDouble, weights(), kLoose, design::MeasuredDisturbance{kDouble.B}, design::TrackedOutputs{});
        REQUIRE(res.success);
        const double kappa = hessian_condition(res.mpc); // the ulps two computations of the law agree to
        const auto   c = res.unconstrained_law();        // in [r; d; x]
        static_assert(inputs<decltype(c)> == 4);

        const auto cl = closed<1>(c, kDouble.A, kDouble.B, kDouble.C, kDouble.B);
        MPC        law{res};
        bool       free = true;
        Gap        tick{};
        const auto gap = side_by_side(
            cl, kDouble.A, kDouble.B, kDouble.C, Matrix<2, 2>{{0.0, kDouble.B(0, 0)}, {0.0, kDouble.B(1, 0)}},
            [](size_t k) { return ColVec<2>{reference(k), (k < 15) ? 0.0 : 0.4}; },
            [&](const ColVec<2>& w, const ColVec<2>& x) {
            const ColVec<1> u_prev = law.last_command();
            const ColVec<1> u = law.step(ColVec<1>{w(0)}, ColVec<1>{w(1)}, x);
            free = free && unconstrained(law);
            tick.take(block_at(c, u_prev, w, x), u(0));
            return u;
        }
        );
        MESSAGE("κ(H_z) ", kappa, "; in ulps of the peak, the block at the runtime's state ", tick.ulps(), ", closed around the plant: y ", gap.y.ulps(), ", u ", gap.u.ulps());
        CHECK(free);
        CHECK(tick.within(kappa));
        CHECK(gap.y.within(kappa));
        CHECK(gap.u.within(kappa));

        const auto dc = analysis::dcgain(cl);
        REQUIRE(dc.has_value());
        CHECK(within_ulps((*dc)(0, 0), 1.0, 64.0));      // r held
        CHECK(within_ulps((*dc)(0, 1), 0.0, 64.0, 1.0)); // d rejected: the target's input cancels it
        CHECK(within_ulps((*dc)(1, 1), -1.0, 64.0));     // by u = −d at the input
        CHECK(same_poles(poles_of(cl.A), certified_poles(res, kDouble.A, kDouble.B), 1e-12));

        //! A regulator under d: no r, the block on [d; x], every output held at 0.
        const auto reg = design::mpc<15, 5>(kDouble, weights(), kLoose, design::MeasuredDisturbance{kDouble.B});
        REQUIRE(reg.success);
        const auto rc = reg.unconstrained_law();
        static_assert(inputs<decltype(rc)> == 3);
        const auto rcl = closed<0>(rc, kDouble.A, kDouble.B, kDouble.C, kDouble.B);
        MPC        regulator{reg};
        tick = Gap{};
        const auto rgap = side_by_side(
            rcl, kDouble.A, kDouble.B, kDouble.C, kDouble.B, [](size_t k) { return ColVec<1>{(k < 15) ? 0.0 : 0.4}; },
            [&](const ColVec<1>& d, const ColVec<2>& x) {
            const ColVec<1> u_prev = regulator.last_command();
            const ColVec<1> u = regulator.step(d, x);
            free = free && unconstrained(regulator);
            tick.take(block_at(rc, u_prev, d, x), u(0));
            return u;
        }
        );
        MESSAGE("the regulator, in ulps of the peak: at the runtime's state ", tick.ulps(), ", closed: y ", rgap.y.ulps(), ", u ", rgap.u.ulps());
        CHECK(free);
        CHECK(tick.within(hessian_condition(reg.mpc)));
        //! y is held at 0, its peak a transient of about 1/150 of the 0.4 load: its gap in ulps of
        //! its own peak counts the loop's rounding 150 times over, so it is taken on the load's scale
        CHECK(within_ulps(rgap.y.worst, 0.0, hessian_condition(reg.mpc), std::fmax(rgap.y.peak, 0.4)));
        CHECK(rgap.u.within(hessian_condition(reg.mpc)));
        const auto rdc = analysis::dcgain(rcl);
        REQUIRE(rdc.has_value());
        CHECK(within_ulps((*rdc)(0, 0), 0.0, 64.0, 1.0));
    }

    TEST_CASE("an InputDelay: x is the delayed model's state, the delay states the runtime holds") {
        const design::InputDelay<2> delay{1.5 * kTs};
        const auto                  res = design::mpc<20, 5>(kDampedMass, kTs, weights(), kLoose, design::TrackedOutputs{}, delay);
        REQUIRE(res.success);
        const double kappa = hessian_condition(res.mpc);                  // the ulps two computations of the law agree to
        const auto   truth = discretize(kDampedMass, kTs, delay).value(); // [x; v(k−1); v(k−2)]
        const auto   c = res.unconstrained_law();                         // in [r; x; v(k−1); v(k−2)]
        static_assert(inputs<decltype(c)> == 5);

        const auto cl = closed<1>(c, truth.A, truth.B, truth.C, Matrix<4, 0>{});
        MPC        law{res};
        bool       free = true;
        Gap        tick{};
        const auto gap = side_by_side(
            cl, truth.A, truth.B, truth.C, Matrix<4, 1>{}, [](size_t k) { return ColVec<1>{reference(k)}; },
            [&](const ColVec<1>& w, const ColVec<4>& z) {
            const ColVec<1> u_prev = law.last_command();
            const ColVec<1> u = law.step(w, ColVec<2>{z(0), z(1)}); // the plant's state: the law holds the delay states
            free = free && unconstrained(law);
            tick.take(block_at(c, u_prev, w, z), u(0));
            return u;
        }
        );
        MESSAGE("κ(H_z) ", kappa, "; in ulps of the peak, the block at the runtime's state ", tick.ulps(), ", closed around the plant: y ", gap.y.ulps(), ", u ", gap.u.ulps());
        CHECK(free);
        CHECK(tick.within(kappa));
        CHECK(gap.y.within(kappa));
        CHECK(gap.u.within(kappa));

        const auto dc = analysis::dcgain(cl);
        REQUIRE(dc.has_value());
        CHECK(within_ulps((*dc)(0, 0), 1.0, 64.0));
        //! The two delay states close a double pole at 0, which an eigenvalue solver finds only to √ε.
        CHECK(same_poles(poles_of(cl.A), certified_poles(res, truth.A, truth.B), 1e-7));
    }

    TEST_CASE("an offset-free MPC: x̂ and d̂ from its filter on the block's x and d, the load rejected") {
        const design::KalmanNoise<2, 1> noise{.Q = diag(1e-4, 1e-4), .R = Matrix{{1e-4}}};
        const auto                      res = design::mpc<15, 5>(kDouble, weights(), kLoose, noise, design::InputDisturbance{.walk = 1e-2});
        REQUIRE(res.success);
        const double kappa = hessian_condition(res.mpc); // the ulps two computations of the law agree to
        const auto   c = res.unconstrained_law();        // in [r; d̂; x̂]
        static_assert(inputs<decltype(c)> == 4);
        const Matrix<2, 2> load{{0.0, kDouble.B(0, 0)}, {0.0, kDouble.B(1, 0)}}; // [r; w]: an unmeasured load at the input

        //! The block on the runtime's own estimates gives its command.
        {
            MPC       law{res};
            ColVec<2> x{};
            ColVec<1> xc{};
            Gap       u_gap{};
            bool      free = true;
            for (size_t k = 0; k < kSteps; ++k) {
                const ColVec<1> r{reference(k)};
                const ColVec<1> u = law.step(r, kDouble.C * x);
                free = free && unconstrained(law);
                const ColVec<2> x_hat = law.state_estimate();
                const double    d_hat = law.disturbance_estimate();
                const ColVec<4> in{r(0), d_hat, x_hat(0), x_hat(1)};
                const ColVec<1> uc = (c.C * xc) + (c.D * in);
                xc = (c.A * xc) + (c.B * in);
                u_gap.take(uc(0), u(0));
                x = (kDouble.A * x) + (kDouble.B * u) + (load * ColVec<2>{0.0, (k < 15) ? 0.0 : 0.3});
            }
            MESSAGE("κ(H_z) ", kappa, "; the block on the runtime's estimates, in ulps of the peak: u ", u_gap.ulps());
            CHECK(free);
            CHECK(u_gap.within(kappa));
        }

        //! Closed through its filter around the plant: the runtime's loop, the r step held and the load rejected.
        const auto cl = through_filter<1, 2, 1>(c, res.estimator, kDouble.A, kDouble.B, kDouble.C, kDouble.B);
        MPC        law{res};
        bool       free = true;
        const auto gap = side_by_side(
            cl, kDouble.A, kDouble.B, kDouble.C, load, [](size_t k) { return ColVec<2>{reference(k), (k < 15) ? 0.0 : 0.3}; },
            [&](const ColVec<2>& w, const ColVec<2>& x) {
            const ColVec<1> u = law.step(ColVec<1>{w(0)}, kDouble.C * x);
            free = free && unconstrained(law);
            return u;
        }
        );
        MESSAGE("the block through the filter against the runtime, in ulps of the peak: y ", gap.y.ulps(), ", u ", gap.u.ulps());
        CHECK(free);
        CHECK(gap.y.within(kappa));
        CHECK(gap.u.within(kappa));

        const auto dc = analysis::dcgain(cl);
        REQUIRE(dc.has_value());
        CHECK(within_ulps((*dc)(0, 0), 1.0, 64.0));      // r held
        CHECK(within_ulps((*dc)(0, 1), 0.0, 64.0, 1.0)); // the load rejected, offset-free

        //! The loop's poles: the law's, certified, and the filter's error poles (separation).
        const auto                            law_poles = certified_poles(res, kDouble.A, kDouble.B);
        damp::array<damp::complex<double>, 6> both{};
        for (size_t i = 0; i < 3; ++i) {
            both[i] = law_poles[i];
            both[3 + i] = res.estimator.e[i];
        }
        CHECK(same_poles(poles_of(cl.A), both, 1e-10));
    }

    TEST_CASE("an offset-free MPC on a late reading: its filter carries the readings' delay states, the block reads x̂ and d̂ alone") {
        const design::KalmanNoise<2, 1> noise{.Q = diag(1e-4, 1e-4), .R = Matrix{{1e-4}}};
        const design::OutputDelay<2>    late{1.4 * kTs};
        const auto                      res = design::mpc<20, 5>(kDampedMass, kTs, weights(), kLoose, noise, design::InputDisturbance{.walk = 1e-2}, late);
        REQUIRE(res.success);
        const double kappa = hessian_condition(res.mpc);                 // the ulps two computations of the law agree to
        const auto   truth = discretize(kDampedMass, kTs, late).value(); // [x; the readings on their way]
        const auto   c = res.unconstrained_law();                        // in [r; d̂; x̂]: the law's model, none of the readings
        static_assert(inputs<decltype(c)> == 4);
        static_assert(std::remove_cvref_t<decltype(res.estimator.M)>::rows() == 5);                                      // the filter: x, the two readings, d
        const Matrix<4, 2> load{{0.0, truth.B(0, 0)}, {0.0, truth.B(1, 0)}, {0.0, truth.B(2, 0)}, {0.0, truth.B(3, 0)}}; // [r; w]: a load at the input

        const auto cl = through_filter<1, 2, 1>(c, res.estimator, truth.A, truth.B, truth.C, truth.B);
        MPC        law{res};
        bool       free = true;
        const auto gap = side_by_side(
            cl, truth.A, truth.B, truth.C, load, [](size_t k) { return ColVec<2>{reference(k), (k < 15) ? 0.0 : 0.3}; },
            [&](const ColVec<2>& w, const ColVec<4>& x) {
            const ColVec<1> u = law.step(ColVec<1>{w(0)}, truth.C * x);
            free = free && unconstrained(law);
            return u;
        }
        );
        MESSAGE("κ(H_z) ", kappa, "; the block through the filter against the runtime, in ulps of the peak: y ", gap.y.ulps(), ", u ", gap.u.ulps());
        CHECK(free);
        CHECK(gap.y.within(kappa));
        CHECK(gap.u.within(2.0 * kappa)); // through the filter of five states as well

        const auto dc = analysis::dcgain(cl);
        REQUIRE(dc.has_value());
        CHECK(within_ulps((*dc)(0, 0), 1.0, 64.0));      // r held
        CHECK(within_ulps((*dc)(0, 1), 0.0, 64.0, 1.0)); // the load rejected, offset-free
    }

    TEST_CASE("a failed design gives the zero block") {
        StateSpace feedthrough = kDouble;
        feedthrough.D = Matrix<1, 1>{{1e-3}}; // the QP's output has feedthrough: bad_weights
        const auto res = design::mpc<5, 2>(feedthrough, weights(), design::TrackedOutputs{});
        REQUIRE_FALSE(res.success);
        const auto c = res.unconstrained_law();
        CHECK(c.A == Matrix<1, 1>{});
        CHECK(c.B == Matrix<1, 3>{});
        CHECK(c.C == Matrix<1, 1>{});
        CHECK(c.D == Matrix<1, 3>{});
    }

    TEST_CASE("a design without its unbounded u rows is the same law, and one that bounds u does not lose them (#494)") {
        const auto res = design::mpc<15, 5>(kDouble, weights(), design::TrackedOutputs{});
        REQUIRE(res.success);
        const auto bare = damp::detail::WithoutUnboundedRows<damp::remove_cvref_t<decltype(res)>>::of(res);
        CHECK(bare.unconstrained_law().D == res.unconstrained_law().D);
        CHECK(bare.to_state_space().D == res.to_state_space().D);
        MPC          law{res};
        MPC          rowless{bare};
        MPC          solver_given{bare, ActiveSetSolver{}};
        ColVec<2>    x{0.1, 0.0};
        const double u = law.step(1.0, x);
        CHECK(within_ulps(rowless.step(1.0, x), u, 64.0, 1.0));
        CHECK(within_ulps(solver_given.step(1.0, x), u, 64.0, 1.0));

        const auto limited = design::mpc<15, 5>(kDouble, weights(), design::TrackedOutputs{}, design::ActuatorLimits{.lower = {-0.5}, .upper = {0.5}});
        REQUIRE(limited.success);
        const auto refused = damp::detail::WithoutUnboundedRows<damp::remove_cvref_t<decltype(limited)>>::of(limited);
        CHECK_FALSE(refused.success);
        CHECK(refused.status == design::DesignStatus::invalid_parameter);
        CHECK(refused.mpc.status == design::DesignStatus::invalid_parameter);
    }
}
