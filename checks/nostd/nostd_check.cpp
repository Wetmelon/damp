// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Design and tick with no C++ standard headers: tools/contract_check.sh nostd builds this with
// -nostdinc++ and runs it. In a subfolder so the checks/ asm glob does not pick it up. ETL_NO_STL
// comes from etl_profile.h beside this file, the setup README.md gives.
#define DAMP_BACKEND_ETL
#define DAMP_MATH_BACKEND_FREESTANDING

#include "damp/control.hpp"
#include "damp/motion_pack.hpp"
#include "damp/motor/foc.hpp"
#include "damp/motor/spm.hpp"
#include "damp/power/boost.hpp"
#include "damp/power/buck.hpp"
#include "damp/power/cuk.hpp"
#include "damp/power/fet_loss.hpp"
#include "damp/power/four_switch_buck_boost.hpp"
#include "damp/power/half_bridge.hpp"
#include "damp/power/modulation.hpp"
#include "damp/power/pwm_compare.hpp"
#include "damp/power/sepic.hpp"
#include "damp/power/three_level.hpp"
#include "damp/power/totem_pole.hpp"
#include "damp/power/zeta.hpp"
#include "damp/thermal/derating.hpp"
#include "damp/thermal/junction.hpp"
#include "damp/thermal/network.hpp"

using namespace damp;
using namespace damp::kinematics;
using namespace damp::trajectory;

namespace {

// The optional this configuration provides: a non-POD value, empty and engaged, in constant evaluation.
struct NonPod {
    int v{7};
};
constexpr optional<NonPod> kEmpty{};
constexpr optional<NonPod> kNull{nullopt};
constexpr optional<NonPod> kFull{NonPod{3}};
constexpr optional<NonPod> kInPlace{in_place, NonPod{4}}; // how the solves build their result
static_assert(!kEmpty.has_value() && !kNull && kFull.has_value() && kFull->v == 3 && (*kFull).v == 3);
static_assert(kInPlace.has_value() && kInPlace->v == 4);
static_assert(kEmpty.value_or(NonPod{9}).v == 9 && kFull.value_or(NonPod{9}).v == 3);
static_assert([] {
    optional<NonPod> o{NonPod{1}};
    o.reset();
    const bool cleared = !o.has_value();
    o.emplace(NonPod{5});
    return cleared && o.value().v == 5;
}());

constexpr auto sys = StateSpace{.A = Matrix<2, 2>{{0.0, 1.0}, {9.81, -0.1}}, .B = Matrix<2, 1>{{0.0}, {1.0}}, .C = Matrix<1, 2>{{1.0, 0.0}}};

constexpr auto       kLqr = design::state_feedback(sys, 0.01, design::LQRCost{.Q = Matrix<2, 2>::identity() * 10.0, .R = 1.0});
constexpr auto       kEso = design::eso<2>({.bandwidth = 40.0, .b0 = 20.0}, 1e-3);
constexpr auto       kPid = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, 0.01);
constexpr StateSpace noisy{.A = sys.A, .B = sys.B, .C = sys.C, .G = Matrix<2, 1>{{0.0}, {1.0}}, .H = Matrix<1, 1>{{1.0}}};
constexpr auto       kLqg = design::state_feedback(noisy, 0.01, design::LQRCost{.Q = Matrix<2, 2>::identity() * 10.0, .R = 1.0}, design::KalmanNoise<1, 1>{.Q = 0.5, .R = 1e-4});
static_assert(kLqr.success && kEso.success && kLqg.success);

static constinit LQR                       lqr{kLqr.as<float>()};
static constinit ESO                       eso{kEso.as<float>()};
static constinit PIDController             pid{kPid.as<float>()};
static constinit LQG                       lqg{kLqg.as<float>()};
static constinit Law<kLqr, float>          lqr_on_constants; // the same law, its gains constants of the type
static constinit Law<kLqg, float>::Tunable lqg_on_nonzeros;  // the same law, its matrices' nonzeros members

// The Laws of the filters and of the laws that hold another, whose numbers are checked where they are declared.
constexpr design::ActuatorLimits kVolts{.lower = -12.0, .upper = 12.0};
constexpr auto                   kNotch = design::notch({.center = 20.0, .Q = 1.0}, 0.01);
constexpr auto                   kLag = design::lowpass_1st({.cutoff = 5.0}, 0.01);
constexpr auto                   kPll = design::pll({.frequency = 50.0, .omega_n = 60.0, .damping_ratio = 0.707}, 1e-3);
constexpr auto                   kRepeat = design::repetitive({.frequency = 5.0}, 0.01);
constexpr auto                   kNotched = design::series(kPid, kNotch, kVolts);
constexpr auto                   kValve = design::actuator_map(kPid, design::DeadZone{.lower = -0.2, .upper = 0.2}, kVolts);

static constinit Law<kNotch, float>   notch;
static constinit Law<kLag, float>     lag;
static constinit Law<kPll, float>     pll;
static constinit Law<kRepeat, float>  repeat;
static constinit Law<kNotched, float> notched;
static constinit Law<kValve, float>   valve;

// A nonlinear MPC on a model of the user's own
struct Lever {
    template<typename T>
    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const { return {x[1], damp::sin(x[0]) + u[0]}; }
};
constexpr auto kPlan = design::nmpc<6>(Lever{}, 0.05, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1}, design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0}, kVolts);

static constinit Law<kPlan, float> plan;

bool laws_run() {
    static_cast<void>(pll.step(ColVec{1.0F, -0.5F, -0.5F}));
    return damp::isfinite(notch.step(1.0F) + lag.step(1.0F) + pll.frequency() + repeat.step(1.0F)) && plan.step(ColVec{0.2F, 0.0F}) < 0.0F && notched.step(1.0F, 0.0F) > 0.0F && valve.step(1.0F, 0.0F) > 0.0F;
}

// A planned profile of each family and its clock.
constexpr design::StartBoundary     kFrom{0.0};
constexpr design::EndBoundary       kTo{1.0};
constexpr design::VelocityLimit     kSpeed{1.0};
constexpr design::AccelerationLimit kAccel{4.0};
constexpr design::JerkLimit         kJerk{40.0};

static constinit Trajectory trapezoid{design::trajectory(kFrom, kTo, kSpeed, kAccel).as<float>()};
static constinit Trajectory scurve{design::trajectory(kFrom, kTo, kSpeed, kAccel, kJerk).as<float>()};
static constinit Trajectory quintic{design::trajectory(design::StartBoundary{0.0, 0.0, 0.0}, design::EndBoundary{1.0, 0.0, 0.0}, design::Times{1.0}).as<float>()};
static constinit Trajectory spline{
    design::trajectory(design::StartBoundary{0.0, 0.0}, design::EndBoundary{1.0, 0.0}, design::Waypoints{0.3}, design::Times{0.5, 1.0}).as<float>()
};

// One of each other generator: a cam, an online axis, a shaper and the two path planners.
constexpr auto kCam = design::cam_profile(design::periodic_spline<3>(damp::array<double, 4>{0.0, 0.3, 0.7, 1.0}, damp::array<double, 4>{0.0, 1.0, 0.5, 0.0}));
constexpr auto kShaper = design::input_shaper({.omega_n = 30.0, .damping_ratio = 0.05}, 1e-2, design::ZVD{});

static constinit CamFollower         follower{kCam.as<float>()};
static constinit Law<kShaper, float> shaper;
static constinit JerkLimitedAxis     axis{0.01F, {.bandwidth = 5.0F}, kSpeed, kAccel, kJerk};

constexpr auto path = LinearPath<float>{{0.0F, 0.0F, 0.0F}, {1.0F, 0.0F, 0.0F}};
constexpr auto ik = [](const Vec3<float>& p) { return JointSolution<1, float>{.values = {p[0]}, .status = SolutionStatus::ok}; };
constexpr auto kJoints = design::JointLimits{.velocity = 1.0F, .acceleration = 4.0F};

static constinit Trajectory cartesian{design::cartesian_move<32>(path, ik, path.length(), kSpeed, kAccel, kJerk, kJoints)};
static constinit Trajectory topp{design::topp<32>(path, ik, path.length(), kJoints)};

/** Whether a path planner's one joint stops on the path's end, 1. */
bool path_lands(auto& move) {
    for (int i = 0; i < 40; ++i) {
        (void)move.step(0.1F);
    }
    return move.done() && damp::abs(move.step(0.1F)[0].position - 1.0F) <= 1e-5F;
}

/** Whether the cam, the online axis and the shaper each give what they are asked for. */
bool others_run() {
    static_cast<void>(shaper.reset(1.0F));
    for (int i = 0; i < 1000; ++i) {
        (void)axis.step(0.5F);
    }
    return damp::abs(follower.follow(1.3F, 1.0F).position - 1.0F) <= 1e-4F && damp::abs(shaper.step(1.0F) - 1.0F) <= 1e-5F && axis.state().velocity == 0.5F;
}

/** Whether a profile played past its end stops on its target, 1. */
bool lands(auto& trajectory) {
    for (int i = 0; i < 20; ++i) {
        (void)trajectory.step(0.1F);
    }
    return trajectory.done() && damp::abs(trajectory.step(0.1F).position - 1.0F) <= 1e-5F;
}

// The opt-in robotics headers: each runtime ticks once on a constexpr design.
constexpr auto kArm = design::scara_arm(SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15});
constexpr auto kPose = design::serial_arm_pose(
    kArm.chain,
    design::ArmPoseNoise{.angle_walk = 0.02, .length_walk = 0.05, .initial_length_std = 0.1, .angle_std = 0.01, .position_std = 0.005},
    design::LinkAttitude{.frame = 0, .noise = {.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3}}
);
constexpr auto kRig = design::stewart_symmetric(SymmetricStewartGeometry{.base_radius = 1.0, .platform_radius = 0.5, .base_half_angle = 0.25, .platform_half_angle = 0.55, .home_height = 1.2, .limits = {.lower = 0.8, .upper = 1.8}});
static_assert(kPose.success && kRig.success);

static constinit SerialArmPoseFilter arm_pose{kPose.as<float>()};

bool robotics_run() {
    arm_pose.step({}, 0.01F);
    arm_pose.update_joint(0, 0.1F);
    arm_pose.update_position(4, {0.5F, 0.1F, 0.2F});
    const SerialArm<4, float> arm(kArm.as<float>());
    const Posture             posture{.joints = {0.0F, 0.0F, 0.0F, 0.0F}};
    const bool                arm_ok = arm_pose.last_status() == UpdateStatus::ok && arm.inverse(arm_pose.tip(), arm_pose.state(), TaskAxes::position_yaw())
                     && arm.inverse(arm_pose.tip(), arm_pose.state(), posture, TaskAxes::position_yaw()) && arm.follow(arm_pose.state(), posture).last()[0] == arm_pose.state()[0];

    const StewartPlatform<float> rig(kRig.as<float>());
    const Pose<float>            home{.orientation = {}, .translation = {0.0F, 0.0F, 1.2F}};
    const bool                   rig_ok = static_cast<bool>(rig.forward(rig.inverse(home).values, home));

    const RotaryDelta<float> rotary(design::rotary_delta(RotaryDeltaGeometry<float>{200.0F, 80.0F, 80.0F, 280.0F}));
    const LinearDelta<float> linear(design::linear_delta(LinearDeltaGeometry<float>{120.0F, 30.0F, 250.0F}));
    const FiveBar<float>     five_bar(design::five_bar(FiveBarGeometry<float>{0.2F, 0.15F, 0.2F}));
    const bool               maps_ok = rotary.forward(rotary.inverse({0.0F, 0.0F, -200.0F}).values) && linear.forward({1.0F, 1.0F, 1.0F}) && five_bar.forward({1.2F, 1.9F});
    return arm_ok && rig_ok && maps_ok;
}

// The opt-in power headers: an inverter's duties at the timer, and the derating on its junction temperature.
constexpr auto kModule = *discretize(*thermal::foster_network(damp::array<double, 2>{0.4, 0.2}, damp::array<double, 2>{0.01, 0.1}), 1e-3, DiscretizationMethod::ZOH);

static constinit thermal::JunctionEstimator junction{power::FETLossModel<float>{.rds_on = 5e-3F}, kModule.as<float>()};

bool power_runs() {
    const power::ThreePhaseVSI<float> vsi{.dead_time = {.duration = 1e-6F, .pwm_frequency = 20e3F, .current_band = 0.5F}};
    const auto                        pwm = vsi.modulate({10.0F, 0.0F}, {.i_abc = {5.0F, -2.5F, -2.5F}, .v_dc = 48.0F});
    const auto                        ccrs = power::pwm_center_aligned_ccrs(pwm.duties, uint16_t{4000});
    const thermal::Derating<2, float> limits{thermal::derate_window(100.0F, 120.0F), 125.0F};
    return !pwm.clipped && ccrs[0] > 2000 && ccrs[1] < 2000 && limits.evaluate(junction.step(20.0F, 48.0F, 40.0F)).ok;
}

// The DC-DC converters: each model at rest, and each map at the model's duty.
template<typename Map, typename Model>
bool converter_rests(const Map& map, const Model& model, float v_out) {
    const auto op = model.rest_point(v_out);
    const auto pwm = map.modulate({.v = 0.0F}, {.i = op.x[0], .v_in = model.v_in, .v_out = v_out});
    return design::linearize(model, op).at_rest() && !pwm.clipped && damp::abs(pwm.duties[0] - op.u[0]) < 1e-5F;
}

bool converters_run() {
    return converter_rests(power::BuckMap<float>{}, power::BuckModel<float>{.L = 100e-6F, .C = 220e-6F, .R = 5.0F, .v_in = 24.0F}, 12.0F)
        && converter_rests(power::BoostMap<float>{}, power::BoostModel<float>{.L = 100e-6F, .C = 220e-6F, .R = 5.0F, .v_in = 24.0F}, 48.0F)
        && converter_rests(power::BuckBoostMap<float>{}, power::BuckBoostModel<float>{.L = 100e-6F, .C = 220e-6F, .R = 5.0F, .v_in = 24.0F}, 12.0F)
        && converter_rests(power::FourSwitchBuckBoostMap<float>{}, power::FourSwitchBuckBoostModel<float>{.L = 100e-6F, .C = 220e-6F, .R = 5.0F, .v_in = 24.0F}, 24.0F)
        && converter_rests(power::BuckBoostMap<float>{}, power::CukModel<float>{.L1 = 100e-6F, .L2 = 150e-6F, .C1 = 10e-6F, .C2 = 220e-6F, .R = 5.0F, .v_in = 24.0F}, 12.0F)
        && converter_rests(power::BuckBoostMap<float>{}, power::SEPICModel<float>{.L1 = 100e-6F, .L2 = 150e-6F, .C1 = 10e-6F, .C2 = 220e-6F, .R = 5.0F, .v_in = 24.0F}, 12.0F)
        && converter_rests(power::BuckBoostMap<float>{}, power::ZetaModel<float>{.L1 = 100e-6F, .L2 = 150e-6F, .C1 = 10e-6F, .C2 = 220e-6F, .R = 5.0F, .v_in = 24.0F}, 12.0F);
}

// The bridges: a half bridge, a totem-pole corrector, and three NPC, T-type, or ANPC legs that balance their bus.
bool bridges_run() {
    const auto half = power::HalfBridgeMap<float>{}.modulate({.v = 50.0F}, {.i = 1.0F, .v_dc = 400.0F});
    const auto pfc = power::TotemPoleMap<float>{}.modulate({.v = 0.0F}, {.i = -1.0F, .v_ac = -100.0F, .v_dc = 400.0F, .positive = false});
    const auto legs = power::ThreeLevelLegs<3, float>{.balance = {.gain = 2.0F}}.modulate({100.0F, -50.0F, -50.0F}, {.i = {10.0F, -5.0F, -5.0F}, .v_dc = 800.0F, .v_mid = 390.0F});
    return half.duties[0] > 0.6F && pfc.duties[1] > 0.5F && !legs.clipped && legs.offset > 0.0F && legs.v_sat[0] > 99.0F;
}

bool friction_runs() {
    LuGre<float> friction{{.Fc = 0.5F, .Fs = 0.7F, .sigma0 = 1e5F}};
    const auto   fit = design::fit_friction(array<float, 6>{0.1F, -0.1F, 0.2F, -0.2F, 0.3F, -0.3F}, array<float, 6>{0.7F, -0.7F, 0.9F, -0.9F, 1.1F, -1.1F});
    return friction.step(0.1F, 0.01F) > 0.0F && fit.success;
}

} // namespace

int main() {
    const float u = lqr.step(ColVec<2, float>{0.1F, 0.0F});
    const float uc = lqr_on_constants.step(ColVec<2, float>{0.1F, 0.0F});
    (void)eso.step(0.1F, u);
    const float v = pid.step(1.0F, 0.0F);
    const float w = lqg.step(ColVec<1, float>{0.1F});
    const float wn = lqg_on_nonzeros.step(ColVec<1, float>{0.1F});
    const bool  ok = damp::isfinite(u) && (u < 0.0F) && damp::isfinite(eso.disturbance_estimate()) && damp::isfinite(v) && (v > 0.0F) && damp::isfinite(w) && (damp::abs(uc - u) <= 1e-5F * (1.0F + damp::abs(u)))
                  && (damp::abs(wn - w) <= 1e-5F * (1.0F + damp::abs(w)));
    return (ok && laws_run() && friction_runs() && power_runs() && converters_run() && bridges_run() && lands(trapezoid) && lands(scurve) && lands(quintic) && lands(spline) && path_lands(cartesian) && path_lands(topp) && others_run() && robotics_run()) ? 0 : 1;
}
