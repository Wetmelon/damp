// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <random>

#include "damp/backend.hpp"
#include "damp/kinematics/pose.hpp"
#include "damp/kinematics/scara.hpp"
#include "damp/kinematics/serial_arm.hpp"
#include "damp/math/geometry.hpp"
#include "damp/matrix/matrix.hpp"
#include "nonfinite.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;
using namespace damp::kinematics;

namespace {

constexpr double pi = 3.14159265358979323846;

// Reproducible LCG.
struct Rng {
    uint64_t s{0xD1B54A32D192ED03ull};
    double   operator()(double lo, double hi) {
        s = (s * 6364136223846793005ull) + 1442695040888963407ull;
        const double u = static_cast<double>(s >> 11) / static_cast<double>(1ull << 53);
        return lo + ((hi - lo) * u);
    }
};

// Independent textbook standard-DH 4x4 transform.
Matrix<4, 4, double> dh_mat(double a, double alpha, double d, double theta) {
    const double         ct = std::cos(theta);
    const double         st = std::sin(theta);
    const double         ca = std::cos(alpha);
    const double         sa = std::sin(alpha);
    Matrix<4, 4, double> m{};
    m(0, 0) = ct;
    m(0, 1) = -st * ca;
    m(0, 2) = st * sa;
    m(0, 3) = a * ct;
    m(1, 0) = st;
    m(1, 1) = ct * ca;
    m(1, 2) = -ct * sa;
    m(1, 3) = a * st;
    m(2, 0) = 0;
    m(2, 1) = sa;
    m(2, 2) = ca;
    m(2, 3) = d;
    m(3, 0) = 0;
    m(3, 1) = 0;
    m(3, 2) = 0;
    m(3, 3) = 1;
    return m;
}

// Build a generic (non-spherical) 6R chain for stress-testing the numerics.
constexpr DHChain<6, double> generic_chain() {
    DHChain<6, double> c{};
    c.joints[0] = {0.10, pi / 2, 0.30, 0.0, -pi, pi};
    c.joints[1] = {0.45, 0.0, 0.05, -pi / 2, -pi, pi};
    c.joints[2] = {0.08, pi / 2, 0.0, 0.0, -pi, pi};
    c.joints[3] = {0.0, -pi / 2, 0.42, 0.0, -pi, pi};
    c.joints[4] = {0.03, pi / 2, 0.0, 0.0, -pi, pi};
    c.joints[5] = {0.0, 0.0, 0.10, 0.0, -pi, pi};
    return c;
}

/// A 6R arm with a spherical wrist: 0.4, 0.5, 0.4 and 0.1 of the unit.
template<typename T>
constexpr design::SerialArmResult<6, T> wrist_arm(T unit = T(1)) {
    return design::arm_spherical_wrist(SphericalWristGeometry<T>{.base_height = T(0.4) * unit, .upper_arm = T(0.5) * unit, .forearm = T(0.4) * unit, .tool = T(0.1) * unit});
}

/// A SCARA with links of 0.4 and 0.3 and a stroke of 0.15 of the unit.
template<typename T>
constexpr design::SerialArmResult<4, T> scara(T unit = T(1)) {
    return design::scara_arm(SCARAGeometry<T>{.link1 = T(0.4) * unit, .link2 = T(0.3) * unit, .base_height = T(0.2) * unit, .z_stroke = T(0.15) * unit});
}

} // namespace

TEST_SUITE("serial_arm") {

    TEST_CASE("synthesize: valid chain succeeds; spherical-wrist builder is flagged") {
        constexpr auto cfg = wrist_arm<double>();
        static_assert(cfg.success, "builder must produce a valid chain");
        static_assert(kinematics::is_spherical_wrist(cfg.chain), "builder must be a spherical wrist");
        static_assert(design::arm_spherical_wrist(SphericalWristGeometry<double>{.base_height = 0.4, .upper_arm = 0.5, .forearm = 0.4, .tool = 0.1}).chain.joints[1].a == 0.5); // the upper arm, a₂
        static_assert(design::serial_arm(generic_chain()).success && design::serial_arm(generic_chain()).chain.joints[1].a == 0.45);
        CHECK(cfg.success);
        CHECK(kinematics::is_spherical_wrist(cfg.chain));

        // A generic chain is valid but not a spherical wrist.
        const auto g = design::serial_arm(generic_chain());
        CHECK(g.success);
        CHECK_FALSE(kinematics::is_spherical_wrist(g.chain));

        // a4 ≠ 0 breaks Pieper concurrency even if a5=a6=d5=0.
        auto almost = wrist_arm<double>().chain;
        almost.joints[3].a = 0.05; // a₄
        CHECK_FALSE(kinematics::is_spherical_wrist(almost));

        // Inverted joint limits fail validation.
        auto bad = generic_chain();
        bad.joints[2].lower = 1.0;
        bad.joints[2].upper = -1.0;
        CHECK_FALSE(design::serial_arm(bad).success);
    }

    TEST_CASE("forward: matches the textbook DH 4x4 transform chain") {
        const SerialArm<6, double> arm(design::serial_arm(generic_chain()));
        const auto&                c = arm.chain();
        Rng                        rng;

        for (int trial = 0; trial < 50; ++trial) {
            damp::array<double, 6> q{};
            for (auto& v : q) {
                v = rng(-pi, pi);
            }
            // Independent 4x4 product.
            Matrix<4, 4, double> T = Matrix<4, 4, double>::identity();
            for (size_t i = 0; i < 6; ++i) {
                T = T * dh_mat(c.joints[i].a, c.joints[i].alpha, c.joints[i].d, q[i] + c.joints[i].theta_offset);
            }
            const Pose<double> p = arm.forward(q);

            // Translation.
            CHECK(p.translation[0] == doctest::Approx(T(0, 3)).epsilon(1e-10));
            CHECK(p.translation[1] == doctest::Approx(T(1, 3)).epsilon(1e-10));
            CHECK(p.translation[2] == doctest::Approx(T(2, 3)).epsilon(1e-10));
            // Rotation block.
            const auto R = p.orientation.to_dcm();
            for (size_t r = 0; r < 3; ++r) {
                for (size_t col = 0; col < 3; ++col) {
                    CHECK(R(r, col) == doctest::Approx(T(r, col)).epsilon(1e-9));
                }
            }
        }
    }

    TEST_CASE("forward: 2R planar arm matches the closed-form position") {
        DHChain<2, double> c{};
        c.joints[0] = {0.5, 0.0, 0.0, 0.0, -pi, pi};
        c.joints[1] = {0.3, 0.0, 0.0, 0.0, -pi, pi};
        const SerialArm<2, double> arm(design::serial_arm(c));

        const double                 q1 = 0.4;
        const double                 q2 = -0.7;
        const damp::array<double, 2> q{q1, q2};
        const Pose<double>           p = arm.forward(q);
        CHECK(p.translation[0] == doctest::Approx((0.5 * std::cos(q1)) + (0.3 * std::cos(q1 + q2))));
        CHECK(p.translation[1] == doctest::Approx((0.5 * std::sin(q1)) + (0.3 * std::sin(q1 + q2))));
        CHECK(p.translation[2] == doctest::Approx(0.0));
    }

    TEST_CASE("jacobian: matches a finite difference of the end-effector twist") {
        const SerialArm<6, double>   arm(design::serial_arm(generic_chain()));
        const damp::array<double, 6> q{0.3, -0.5, 0.8, 0.2, -0.6, 0.4};
        const auto                   J = arm.jacobian(q);

        const double h = 1e-6;
        for (size_t j = 0; j < 6; ++j) {
            damp::array<double, 6> qp = q;
            damp::array<double, 6> qm = q;
            qp[j] += h;
            qm[j] -= h;
            const Pose<double> pp = arm.forward(qp);
            const Pose<double> pm = arm.forward(qm);
            // Linear velocity column.
            CHECK(J(0, j) == doctest::Approx((pp.translation[0] - pm.translation[0]) / (2 * h)).epsilon(1e-4));
            CHECK(J(1, j) == doctest::Approx((pp.translation[1] - pm.translation[1]) / (2 * h)).epsilon(1e-4));
            CHECK(J(2, j) == doctest::Approx((pp.translation[2] - pm.translation[2]) / (2 * h)).epsilon(1e-4));
            // Angular velocity column: rotvec(Rp * Rm^T) / (2h).
            const auto         dq = pp.orientation * pm.orientation.conjugate();
            Quaternion<double> qd = dq;
            if (qd.w() < 0) {
                qd = Quaternion<double>{-qd.w(), -qd.x(), -qd.y(), -qd.z()};
            }
            const Vec3<double> v{qd.x(), qd.y(), qd.z()};
            const double       vn = v.norm();
            const double       ang = (vn > 0) ? 2 * std::atan2(vn, qd.w()) : 0.0;
            const Vec3<double> w = (vn > 0) ? (v * (ang / vn)) : Vec3<double>{};
            CHECK(J(3, j) == doctest::Approx(w[0] / (2 * h)).epsilon(1e-4));
            CHECK(J(4, j) == doctest::Approx(w[1] / (2 * h)).epsilon(1e-4));
            CHECK(J(5, j) == doctest::Approx(w[2] / (2 * h)).epsilon(1e-4));
        }
    }

    TEST_CASE("inverse: full-pose DLS round-trips forward across the workspace") {
        const SerialArm<6, double> arm(wrist_arm<double>());
        Rng                        rng;
        int                        ok = 0;

        for (int trial = 0; trial < 150; ++trial) {
            damp::array<double, 6> q{};
            for (auto& v : q) {
                v = rng(-2.0, 2.0);
            }
            const Pose<double> target = arm.forward(q);
            // Seed away from the true configuration.
            damp::array<double, 6> seed = q;
            for (auto& v : seed) {
                v += rng(-0.3, 0.3);
            }
            const auto sol = arm.inverse(target, seed, TaskAxes::all(), {.iterations = 200, .damping = 0.02, .tolerance = 1e-10});
            if (!sol) {
                continue;
            }
            ++ok;
            // The recovered configuration reproduces the target pose (branch may differ).
            const Pose<double> got = arm.forward(sol.values);
            CHECK(got.translation.distance(target.translation) < 1e-6);
            const auto   qd = (target.orientation * got.orientation.conjugate());
            const double ang = 2 * std::acos(std::min(1.0, std::abs(qd.w())));
            CHECK(ang < 1e-5);
        }
        CHECK(ok > 110); // most seeds converge from a nearby start
    }

    TEST_CASE("inverse: position-only task mask on a 3-DOF arm") {
        DHChain<3, double> c{};
        c.joints[0] = {0.0, pi / 2, 0.3, 0.0, -pi, pi};
        c.joints[1] = {0.4, 0.0, 0.0, 0.0, -pi, pi};
        c.joints[2] = {0.4, 0.0, 0.0, 0.0, -pi, pi};
        const SerialArm<3, double> arm(design::serial_arm(c));

        const damp::array<double, 3> q{0.5, -0.6, 0.7};
        const Pose<double>           target = arm.forward(q);
        const damp::array<double, 3> seed{0.3, -0.4, 0.5};

        const auto sol = arm.inverse(target, seed, TaskAxes::position(), {.iterations = 200, .damping = 0.02, .tolerance = 1e-10});
        REQUIRE(sol);
        // Position is reproduced; orientation is left free by the mask.
        const Pose<double> got = arm.forward(sol.values);
        CHECK(got.translation.distance(target.translation) < 1e-6);
    }

    TEST_CASE("manipulability: positive in general, vanishes at a wrist singularity") {
        const SerialArm<6, double>   arm(wrist_arm<double>());
        const damp::array<double, 6> generic{0.3, -0.5, 0.8, 0.2, 0.6, 0.4};
        // Wrist pitch (joint 5, index 4) at zero aligns the two wrist roll axes —
        // the classic roll-pitch-roll wrist singularity, where the full 6×6
        // Jacobian loses rank.
        const damp::array<double, 6> wrist_sing{0.3, -0.5, 0.8, 0.2, 0.0, 0.4};

        CHECK(arm.manipulability(generic) > 1e-3);
        CHECK(arm.manipulability(wrist_sing) < 1e-6 * arm.manipulability(generic)); // √det rounds at about √ε relative
        CHECK(arm.near_singular(wrist_sing));
        CHECK_FALSE(arm.near_singular(generic));
    }

    TEST_CASE("select_nearest: picks the branch closest in wrapped joint space") {
        damp::array<damp::array<double, 3>, 4> sols{};
        sols[0] = {3.0, 0.0, 0.0};
        sols[1] = {0.1, -0.1, 0.05}; // closest to the reference
        sols[2] = {-3.0, 2.0, 1.0};
        sols[3] = {2.0, 2.0, 2.0};
        const damp::array<double, 3> ref{0.0, 0.0, 0.0};
        const DHChain<3, double>     chain{}; // revolute joints
        CHECK(select_nearest(chain, sols, 4u, ref) == 1u);

        // Wrapping: an angle near +π is "close" to one near −π.
        damp::array<damp::array<double, 1>, 2> w{};
        w[0] = {pi - 0.05};
        w[1] = {0.5};
        const damp::array<double, 1> rw{-pi + 0.05};
        CHECK(select_nearest(DHChain<1, double>{}, w, 2u, rw) == 0u);

        // Empty candidate set returns the invalid index.
        CHECK(select_nearest(chain, sols, 0u, ref) == 0u);
    }

    TEST_CASE("as<float>: rebinds the chain and config") {
        const auto cfg = wrist_arm<double>();
        const auto cfgf = cfg.as<float>();
        CHECK(cfgf.success == cfg.success);

        const SerialArm6<float>     armf(cfgf);
        const damp::array<float, 6> q{0.1F, 0.2F, -0.3F, 0.4F, -0.5F, 0.6F};
        const Pose<float>           p = armf.forward(q);
        // Cross-check the float FK position against the double arm.
        const SerialArm6<double>     armd(cfg);
        const damp::array<double, 6> qd{0.1, 0.2, -0.3, 0.4, -0.5, 0.6};
        const Pose<double>           pd = armd.forward(qd);
        CHECK(p.translation[0] == doctest::Approx(pd.translation[0]).epsilon(1e-4));
        CHECK(p.translation[2] == doctest::Approx(pd.translation[2]).epsilon(1e-4));
    }

    TEST_CASE("N>6 redundant arm: FK and DLS position IK") {
        // 7R planar-ish stack — joint space free; task space still SE(3) 6×N
        DHChain<7, double> c{};
        const double       h = damp::numbers::pi_v<double> / 2.0;
        c.joints[0] = {0.0, h, 0.3, 0.0, -3.0, 3.0};
        for (size_t i = 1; i < 7; ++i) {
            c.joints[i] = {0.25, 0.0, 0.0, 0.0, -3.0, 3.0};
        }
        const SerialArm<7, double> arm(design::serial_arm(c));
        damp::array<double, 7>     q{0.1, 0.2, -0.15, 0.3, -0.2, 0.1, 0.05};
        const Pose<double>         tcp = arm.forward(q);
        CHECK(arm.jacobian(q).rows() == 6);
        CHECK(arm.jacobian(q).cols() == 7);

        // Position-only DLS from a nearby seed (redundant — expect convergence)
        damp::array<double, 7> seed = q;
        seed[1] += 0.05;
        const auto sol = arm.inverse(tcp, seed, TaskAxes::position(), {.iterations = 80, .damping = 0.08, .tolerance = 1e-6});
        CHECK(sol);
        const auto p = arm.forward(sol.values).translation;
        CHECK((static_cast<const Vec3<double>&>(p) - static_cast<const Vec3<double>&>(tcp.translation)).norm() < 1e-4);
    }

    TEST_CASE("inverse: float solves converge with the default tolerance") {
        const auto                  cfg = wrist_arm<float>();
        const SerialArm6<float>     arm(cfg);
        const damp::array<float, 6> q_true{0.2F, -0.4F, 0.8F, 0.1F, 0.5F, -0.3F};
        const damp::array<float, 6> seed{0.25F, -0.35F, 0.75F, 0.15F, 0.45F, -0.25F};
        const auto                  sol = arm.inverse(arm.forward(q_true), seed);
        CHECK(sol);
        CHECK(sol.residual < 1e-5F);
    }

    TEST_CASE("non-finite guards: NaN and Inf refused under -ffast-math") {
        const double nan = test::runtime_nan<double>();
        const double inf = test::runtime_inf<double>();

        // Non-finite DH parameter refused by design::serial_arm
        auto bad_chain = generic_chain();
        bad_chain.joints[1].a = nan;
        CHECK_FALSE(design::serial_arm(bad_chain).success);

        auto inf_chain = generic_chain();
        inf_chain.joints[0].upper = inf;
        CHECK_FALSE(design::serial_arm(inf_chain).success);

        // Non-finite target / seed / damping refused by inverse
        const auto                   cfg = wrist_arm<double>();
        const SerialArm6<double>     arm(cfg);
        const damp::array<double, 6> q{0.2, -0.4, 0.8, 0.1, 0.5, -0.3};
        Pose<double>                 bad_target = arm.forward(q);
        bad_target.translation[0] = nan;
        CHECK_FALSE(arm.inverse(bad_target, q));

        damp::array<double, 6> bad_seed = q;
        bad_seed[2] = inf;
        CHECK_FALSE(arm.inverse(arm.forward(q), bad_seed));
        CHECK_FALSE(arm.inverse(arm.forward(q), q, TaskAxes::all(), {.iterations = 50, .damping = nan}));
        CHECK(arm.manipulability(bad_seed) == 0.0);
        CHECK(arm.near_singular(bad_seed));
    }

    TEST_CASE("near_singular: float finds the wrist singularity, and the length unit does not matter") {
        const damp::array<float, 6> generic{0.3F, -0.5F, 0.8F, 0.2F, 0.6F, 0.4F};
        const damp::array<float, 6> wrist_sing{0.3F, -0.5F, 0.8F, 0.2F, 0.0F, 0.4F};
        for (const float unit : {1.0F, 1000.0F}) { // m, mm
            CAPTURE(unit);
            const SerialArm6<float> arm(wrist_arm(unit));
            CHECK(arm.near_singular(wrist_sing));
            CHECK_FALSE(arm.near_singular(generic));
        }

        // Fewer joints than task DOF: J has independent columns until two revolute axes coincide.
        DHChain<2, float> c{};
        c.joints[0] = {.a = 0.5F};
        c.joints[1] = {.a = 0.3F};
        CHECK_FALSE(SerialArm<2, float>(design::serial_arm(c)).near_singular({0.2F, 0.4F}));
        c.joints[0].a = 0.0F;
        CHECK(SerialArm<2, float>(design::serial_arm(c)).near_singular({0.2F, 0.4F}));
    }

    TEST_CASE("is_spherical_wrist: an offset is judged against the arm's reach") {
        auto chain = wrist_arm<float>().chain;
        chain.joints[4].d = 1e-7F; // rounding of a chain computed in float
        CHECK(kinematics::is_spherical_wrist(chain));
        chain.joints[4].d = 1e-3F; // a real offset
        CHECK_FALSE(kinematics::is_spherical_wrist(chain));
        CHECK(kinematics::is_spherical_wrist(chain, 2e-3F));
    }

    TEST_CASE_TEMPLATE("inverse: a far seed is not thrown onto a joint limit", T, float, double) {
        // The SCARA's elbow 0.5 to 1.5 rad from the seed, at two dampings: a full step from there
        // at the lower one put it on its ±π limit for about one target in 25, and it stayed.
        const SerialArm<4, T>   arm(scara<T>());
        const damp::array<T, 4> seed{T(0.3), T(1.2), T(0.07), T(-1.0)};
        for (const double lambda : {0.05, 0.01}) {
            int missed = 0;
            for (int k = 0; k <= 1000; ++k) {
                const double            u = k / 1000.0;
                const damp::array<T, 4> q{T(-1.0 + (1.2 * u)), T(1.4 + (0.5 * u)), T(0.05 + (0.05 * u)), T(0.1 - (1.5 * u))};
                missed += arm.inverse(arm.forward(q), seed, TaskAxes::position_yaw(), {.iterations = 100, .damping = T(lambda)}) ? 0 : 1;
            }
            CHECK(missed == 0);
        }
    }

    TEST_CASE_TEMPLATE("near_singular: a prismatic joint's column has no length unit either", T, float, double) {
        const damp::array<double, 4> q{0.3, 0.5, 0.05, 0.2}; // a SCARA with its elbow bent
        for (const double unit : {1.0, 1000.0}) {            // m, mm
            CAPTURE(unit);
            const SerialArm<4, T> arm(scara(T(unit)));
            CHECK_FALSE(arm.near_singular({T(0.3), T(0.5), T(q[2] * unit), T(0.2)}, T(0.02)));
            CHECK(arm.near_singular({T(0.3), T(0), T(q[2] * unit), T(0.2)}));
        }
    }

    TEST_CASE_TEMPLATE("inverse: no damping solves a masked task away from its singularities", T, float, double) {
        const SerialArm<4, T>   arm(scara<T>());
        const damp::array<T, 4> q{T(0.3), T(1.2), T(0.07), T(-1.0)};
        const damp::array<T, 4> seed{T(0.2), T(1.0), T(0.05), T(-0.8)};
        const auto              sol = arm.inverse(arm.forward(q), seed, TaskAxes::position_yaw(), {.iterations = 20, .damping = T(0)});
        REQUIRE(sol);
        for (size_t i = 0; i < 4; ++i) {
            CHECK(sol.values[i] == doctest::Approx(q[i]).epsilon(1e-4));
        }
    }

    TEST_CASE_TEMPLATE("inverse: a seed outside the joint limits is no solution, at the target or not", T, float, double) {
        const SerialArm<4, T>   arm(scara<T>());
        const damp::array<T, 4> outside{T(0.3), T(1.2), T(0.25), T(-1.0)}; // the stroke ends at 0.15
        for (const size_t iters : {size_t{0}, size_t{50}}) {
            const auto sol = arm.inverse(arm.forward(outside), outside, TaskAxes::position_yaw(), {.iterations = iters});
            CHECK(sol.status == SolutionStatus::not_converged);
            CHECK(sol.values[2] <= arm.chain().joints[2].upper);
        }
    }

    TEST_CASE("is_spherical_wrist: three revolute axes, not a prismatic one among them") {
        auto chain = wrist_arm<double>().chain;
        for (size_t j = 3; j < 6; ++j) {
            auto sliding = chain;
            sliding.joints[j].type = JointType::prismatic;
            REQUIRE(sliding.valid());
            CHECK_FALSE(kinematics::is_spherical_wrist(sliding));
        }
    }

    TEST_CASE_TEMPLATE("inverse: a continuous joint goes through ±π, as the arm-pose filter's does", T, float, double) {
        DHChain<2, T> c{}; // the default limits, one whole turn
        c.joints[0].a = T(0.5);
        c.joints[1].a = T(0.3);
        REQUIRE(c.joints[0].continuous());
        const SerialArm<2, T> arm(design::serial_arm(c));
        const auto            sol = arm.inverse(arm.forward({T(-3), T(0.5)}), {T(3), T(0.5)}, TaskAxes::position());
        CHECK(sol);
        CHECK(sol.values[0] == doctest::Approx(-3.0).epsilon(1e-4)); // 0.28 rad on from the seed, inside the limits
        CHECK(sol.values[1] == doctest::Approx(0.5).epsilon(1e-4));

        // A joint that stops short of a whole turn keeps its stops.
        c.joints[0].lower = T(-3.1);
        c.joints[0].upper = T(3.1);
        REQUIRE_FALSE(c.joints[0].continuous());
        const auto held = SerialArm<2, T>(design::serial_arm(c)).inverse(arm.forward({T(-3), T(0.5)}), {T(3), T(0.5)}, TaskAxes::position());
        CHECK(damp::abs(held.values[0]) <= T(3.1));
    }

    TEST_CASE_TEMPLATE("select_nearest: a stroke is a length, and no turn of it is taken off", T, float, double) {
        DHChain<1, T> slide{};
        slide.joints[0] = {.lower = T(0), .upper = T(10), .type = JointType::prismatic}; // mm
        const damp::array<damp::array<T, 1>, 2> strokes{damp::array<T, 1>{T(6.2832)}, damp::array<T, 1>{T(1)}};
        CHECK(select_nearest(slide, strokes, 2u, {T(0)}) == 1u);
    }

    TEST_CASE_TEMPLATE("inverse: a locked joint stays where it is, and the others solve without it", T, float, double) {
        DHChain<4, T> c = scara<T>().chain;
        c.joints[2].lower = T(0.1); // the stroke clamped at 0.1
        c.joints[2].upper = T(0.1);
        const SerialArm<4, T> arm(design::serial_arm(c));
        REQUIRE(arm.valid());
        const auto sol = arm.inverse(arm.forward({T(0.3), T(1.2), T(0.1), T(-1)}), {T(0.1), T(0.9), T(0), T(-0.7)}, TaskAxes::position_yaw());
        REQUIRE(sol);
        CHECK(sol.values[2] == T(0.1));
        CHECK(sol.values[1] == doctest::Approx(1.2).epsilon(1e-4));
        CHECK(arm.limits().lower[2] == T(0.1));
        CHECK(arm.limits().upper[0] == damp::numbers::pi_v<T>);
    }

    TEST_CASE_TEMPLATE("an arm from a failed design is not valid, solves nothing and stays at its base", T, float, double) {
        auto c = scara<T>().chain;
        c.joints[1].lower = T(1);
        c.joints[1].upper = T(-1);
        const auto design = design::serial_arm(c);
        REQUIRE(design.status == design::DesignStatus::invalid_parameter);
        const damp::array<T, 4> q{T(0.3), T(0.5), T(0.05), T(0.2)};
        for (const auto& arm : {SerialArm<4, T>(design), SerialArm<4, T>{}}) {
            CHECK_FALSE(arm.valid());
            CHECK(arm.forward(q).translation.norm() == T(0));
            CHECK(arm.inverse(Pose<T>{}, q).status == SolutionStatus::invalid);
            CHECK(arm.near_singular(q));
        }
        // A length left out is refused, not taken as 0.
        CHECK_FALSE(design::scara_arm(SCARAGeometry<T>{.link1 = T(0.4), .link2 = T(0.3)}).success);
        CHECK_FALSE(design::arm_spherical_wrist(SphericalWristGeometry<T>{.upper_arm = T(0.4)}).success);
    }

    TEST_CASE_TEMPLATE("inverse: a target out of reach ends not converged, at the best values it found", T, float, double) {
        const SerialArm<4, T>   arm(scara<T>());
        const damp::array<T, 4> seed{T(0.3), T(1.2), T(0.07), T(-1.0)};
        Pose<T>                 far{};
        far.translation = Translation3<T>(T(0.9), T(0), T(0.25)); // the links reach 0.7
        const auto sol = arm.inverse(far, seed, TaskAxes::position());
        CHECK(sol.status == SolutionStatus::not_converged);
        const T left = arm.forward(sol.values).translation.distance(far.translation);
        CHECK(sol.residual == doctest::Approx(left).epsilon(1e-3));
        CHECK(left < arm.forward(seed).translation.distance(far.translation));
    }

    TEST_CASE_TEMPLATE("inverse of a ToolAim: the tool's end and its direction are met, on an arm with its tool on the last axis and on one without", T, float, double) {
        const T    close = T{2000} * eps<T>();
        const auto check = [&](const SerialArm<6, T>& arm, bool on_axis) {
            std::mt19937                     gen{11};
            std::uniform_real_distribution<> about{-0.35, 0.35};
            for (int i = 0; i < 200; ++i) {
                CAPTURE(i);
                const damp::array<double, 6> middle{0.4, 2.2, 0.3, -0.5, 1.1, 0.7};
                damp::array<T, 6>            there{};
                damp::array<T, 6>            seed{};
                for (size_t j = 0; j < 6; ++j) {
                    there[j] = static_cast<T>(middle[j] + about(gen));
                    seed[j] = static_cast<T>(middle[j] + about(gen));
                }
                const Pose<T>    tool = arm.forward(there);
                const Vec3<T>    points = tool.orientation.rotate(Vec3<T>{T{0}, T{0}, T{1}});
                const ToolAim<T> target{.point = tool.translation, .direction = points * T(3)}; // of any length
                const auto       q = arm.inverse(target, seed);
                REQUIRE(q);
                const Pose<T> got = arm.forward(q.values);
                CHECK((got.translation - target.point).norm() < close);
                CHECK(got.orientation.rotate(Vec3<T>{T{0}, T{0}, T{1}}).cross(points).norm() < close);
                CHECK(got.orientation.rotate(Vec3<T>{T{0}, T{0}, T{1}}).dot(points) > T{0});
                if (on_axis) { // the last joint turns the tool about itself, which nobody asked for
                    CHECK(damp::abs(q.values[5] - seed[5]) < close);
                }
            }
        };
        check(SerialArm<6, T>{wrist_arm<T>()}, true);
        check(SerialArm<6, T>{design::serial_arm(generic_chain()).as<T>()}, false);
    }

    TEST_CASE_TEMPLATE("inverse of a ToolAim: a tool that points the other way turns round, no damping solves it, and what cannot be read is refused", T, float, double) {
        const SerialArm<6, T>   arm{wrist_arm<T>()};
        const damp::array<T, 6> seed{T(0.1), T(2.2), T(0.3), T(0.2), T(1.2), T(0.4)};
        const Pose<T>           now = arm.forward(seed);
        const Vec3<T>           points = now.orientation.rotate(Vec3<T>{T{0}, T{0}, T{1}});

        // From straight down to straight up, which no axis is the shortest way for
        const auto round = arm.inverse(ToolAim<T>{.point = {T(0.45), T(0.1), T(0.5)}, .direction = {T{0}, T{0}, T{1}}}, arm.inverse(ToolAim<T>{.point = {T(0.45), T(0.1), T(0.5)}, .direction = {T{0}, T{0}, T{-1}}}, seed).values);
        CHECK(round);

        const ToolAim<T> beside{.point = now.translation + Vec3<T>{T(0.02), T(-0.01), T(0.03)}, .direction = points + Vec3<T>{T(0.05), T(0.02), T{0}}};
        CHECK(arm.inverse(beside, seed, {.damping = T{0}}));

        const T nan = damp::test::runtime_nan<T>();
        for (const auto& bad : {ToolAim<T>{.point = now.translation}, ToolAim<T>{.point = now.translation, .direction = {nan, T{0}, T{1}}}, ToolAim<T>{.point = {nan, T{0}, T{0}}, .direction = points}}) {
            const auto q = arm.inverse(bad, seed);
            CHECK(q.status == SolutionStatus::invalid);
            CHECK(q.values == seed);
        }
        CHECK(SerialArm<6, T>{}.inverse(beside, seed).status == SolutionStatus::invalid);

        // At compile time
        constexpr SerialArm<6, double>   at_compile_time{wrist_arm<double>()};
        constexpr damp::array<double, 6> start{0.0, 2.2, 0.3, 0.0, 1.2, 0.0};
        static_assert(at_compile_time.inverse(ToolAim<double>{.point = {0.45, 0.0, 0.3}, .direction = {0.0, 0.0, -1.0}}, start));
    }

    TEST_CASE_TEMPLATE("follow: each solve starts from the last, and a joint goes on through a half turn", T, float, double) {
        const SerialArm<6, T>   arm{wrist_arm<T>()};
        const damp::array<T, 6> start{T(2.8), T(2.4), T(0.3), T{0}, T(1.1), T{0}};
        const auto              ik = arm.follow(start);
        CHECK(ik.last() == start);

        // Once round the base and a half, with the tool straight down
        T last = T(2.8);
        for (int i = 0; i <= 300; ++i) {
            const auto [s, c] = damp::sincos(T(2.8) + (T(0.0314) * static_cast<T>(i)));
            const Vec3<T> point{T(0.45) * c, T(0.45) * s, T(0.3)};
            const auto    q = (i % 2 == 0) ? ik(ToolAim<T>{.point = point, .direction = {T{0}, T{0}, T{-1}}}) : ik(Pose<T>{.orientation = arm.forward(ik.last()).orientation, .translation = Translation3<T>(point)});
            REQUIRE(q);
            CHECK(damp::abs(q.values[0] - last) < T(0.1));
            CHECK((arm.forward(q.values).translation - point).norm() < T{2000} * eps<T>());
            last = q.values[0];
        }
        CHECK(last > T(11));

        // A point out of reach leaves it where it was
        const auto before = ik.last();
        CHECK_FALSE(ik(ToolAim<T>{.point = {T{9}, T{0}, T{0}}, .direction = {T{0}, T{0}, T{-1}}}));
        CHECK(ik.last() == before);
    }
}

// ---- joint angles from the links' orientations (#877) ----------------------------------------

namespace {

/// The joints read back from what ideal orientation sensors on the links of @p arm read at @p q.
template<size_t N, typename T>
constexpr damp::array<T, N> read_back(const SerialArm<N, T>& arm, const damp::array<T, N>& q) {
    return joint_angles_from_frame_orientations(arm.chain(), frame_orientations(arm, q));
}

/// Whether two sets of joints are @p tol apart at most, an angle the short way around.
template<size_t N, typename T>
constexpr bool near_joints(const damp::array<T, N>& a, const damp::array<T, N>& b, T tol) {
    for (size_t j = 0; j < N; ++j) {
        if (!(damp::abs(damp::wrap_pi(a[j] - b[j])) <= tol)) {
            return false;
        }
    }
    return true;
}

} // namespace

TEST_SUITE("joint angles from the links' orientations") {
    TEST_CASE_TEMPLATE("a spherical wrist's joints, which have twists and an offset, come back from its links' orientations", T, float, double) {
        const SerialArm<6, T> arm{wrist_arm<T>()};
        bool                  twisted = false;
        bool                  offset = false;
        for (const auto& joint : arm.chain().joints) {
            twisted = twisted || joint.alpha != T{0};
            offset = offset || joint.theta_offset != T{0};
        }
        REQUIRE((twisted && offset)); // or this tests neither
        for (int k = 0; k < 200; ++k) {
            CAPTURE(k);
            damp::array<T, 6> q{};
            for (size_t j = 0; j < 6; ++j) {
                q[j] = T(3.1) * std::sin(static_cast<T>(k) * (T(0.7) + (T(0.3) * static_cast<T>(j)))); // near ±π on some
            }
            CHECK(near_joints(read_back(arm, q), q, T(64) * eps<T>()));
        }
    }

    TEST_CASE_TEMPLATE("a prismatic joint reads 0, and the joints around it their angles", T, float, double) {
        const SerialArm<4, T>   arm{scara<T>()};
        const damp::array<T, 4> q{T(0.3), T(-1.2), T(0.07), T(2.9)};
        const auto              read = read_back(arm, q);
        REQUIRE(arm.chain().joints[2].type == JointType::prismatic);
        CHECK(read[2] == T{0});
        CHECK(near_joints(read, {q[0], q[1], T{0}, q[3]}, T(64) * eps<T>()));
    }

    TEST_CASE_TEMPLATE("revolute_angle_about_axis is the turn of the child in the parent, in both directions and near ±π", T, float, double) {
        const auto parent = *Quaternion<T>::from_axis_angle(Vec3<T>{T(0.6), T(0), T(0.8)}, T(1.1)); // the joint turns with its parent
        for (const Vec3<T>& axis : {Vec3<T>{T(0), T(0), T(1)}, Vec3<T>{T(0.6), T(-0.8), T(0)}}) {
            for (const T angle : {T(0), T(0.4), T(-0.4), T(1.7), T(-1.7), T(3.1), T(-3.1)}) {
                CAPTURE(angle);
                const auto child = parent * *Quaternion<T>::from_axis_angle(axis, angle);
                CHECK(std::abs(revolute_angle_about_axis(parent, child, axis) - angle) <= T(32) * eps<T>());
                CHECK(std::abs(revolute_angle_about_axis(child, parent, axis) + angle) <= T(32) * eps<T>());
            }
        }
    }

    TEST_CASE("both are constant-evaluable") {
        constexpr SerialArm              arm{scara<double>()};
        constexpr damp::array<double, 4> q{0.3, -1.2, 0.0, 0.9};
        static_assert(near_joints(read_back(arm, q), q, 1e-14));
        constexpr Vec3<double> z{0.0, 0.0, 1.0};
        constexpr double       angle = revolute_angle_about_axis(Quaternion<double>::identity(), *Quaternion<double>::from_axis_angle(z, 0.5), z);
        static_assert(angle > 0.5 - 1e-14 && angle < 0.5 + 1e-14);
    }
}
