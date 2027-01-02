// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// One measurement update of each runtime that corrects an estimate with an innovation formed from it
// (the users detail::EstimateFence lists), for tools/fence_check.py: the generated code of each has to
// hold the fence (#174, #333). No loop on today's compilers diverges without it, so this, and no
// test, fails when a change drops it. A new runtime that fences its estimate adds its tick here.
//
// A tick that runs more than one fenced update says how many in its name, tick__<name>__<count>, and
// the check asks for that many different ones (#610): each call of detail::correct_estimate, and each
// detail::EstimateFence built directly, is one, however often the tick runs it.

/** @brief A number for the update @p Site, a hash of its name, which g++'s RTL dump shows with the update's fence. */
template<typename Site>
consteval int fence_site() {
    unsigned hash = 2166136261u; // FNV-1a
    for (const char* c = __PRETTY_FUNCTION__; *c != '\0'; ++c) {
        hash = (hash ^ static_cast<unsigned char>(*c)) * 16777619u;
    }
    return static_cast<int>(hash >> 1);
}
#define DAMP_FENCE_SITE(Site) fence_site<Site>() // read by estimation/detail/estimate.hpp, so ahead of it

#include "damp/encoder/tracker.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/ins_eskf.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/mhe.hpp"
#include "damp/estimation/sensor_fusion.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/filters/differentiator.hpp"
#include "damp/filters/pll.hpp"
#include "damp/filters/sogi.hpp"
#include "damp/identification/parameter_estimator.hpp"
#include "damp/identification/rls.hpp"
#include "damp/kinematics/serial_arm_pose.hpp"
#include "damp/motor/flux_observer.hpp"

using namespace damp;

namespace {

struct Pendulum {
    constexpr ColVec<2, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& u) const { return {x[1], (-9.81f * x[0]) + u[0]}; }
};

struct Angle {
    constexpr ColVec<1, float> operator()(const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) const { return ColVec<1, float>{x[0]}; }
};

constexpr auto lag = [](const auto& p) {
    using T = damp::remove_cvref_t<decltype(p)>::value_type;
    return StateSpace<1, 1, 1, T>{.A = {{-p[0]}}, .B = {{p[1]}}, .C = {{T{1}}}};
};
constexpr auto kFit = design::parameter_estimator(
    lag, ColVec{1.0, 2.0}, 0.01, design::KalmanNoise{.Q = 1e-3, .R = 1e-4}, design::ParameterWalk{.walk = {1e-3, 1e-3}}, design::ParameterLimits{.lower = {0.1, 0.1}}
);

constexpr StateSpace kTank{.A = Matrix{{0.9}}, .B = Matrix{{0.1}}, .C = Matrix{{1.0}}, .Ts = 0.1};
constexpr auto       kMhe = design::mhe<4>(
    kTank, design::KalmanNoise{.Q = Matrix{{1e-3}}, .R = Matrix{{2.5e-3}}}, design::RecursiveArrival{}
);

} // namespace

extern "C" {

void tick__observer(FixedGainObserver<ObserverShape{.nx = 4, .nu = 1, .ny = 1}, float>& f, const ColVec<1, float>& y) { f.update(y); }
void tick__kalman(KalmanFilter<ObserverShape{.nx = 4, .nu = 1, .ny = 1}, float>& f, const ColVec<1, float>& y) { f.update(y); }
void tick__ekf(ExtendedKalmanFilter<Pendulum, float>& f, const ColVec<1, float>& y, const Matrix<1, 1, float>& R) { f.update(Angle{}, y, R); }
void tick__ukf(UnscentedKalmanFilter<Pendulum, float>& f, const ColVec<1, float>& y, const Matrix<1, 1, float>& R) { f.update(Angle{}, y, R); }
void tick__eso(ESO<2, float>& f, const ColVec<1, float>& y) { f.update(y); }
void tick__mhe(Law<kMhe, float>& f, const ColVec<1, float>& y) { f.update(y); }
void tick__eskf(ErrorStateKalmanFilter<6, float>& f, const ColVec<1, float>& nu, const Matrix<1, 6, float>& H, const Matrix<1, 1, float>& R) { f.update_innovation(nu, H, R); }
void tick__eskf_orientation__2(ESKFOrientationFilter<float>& f, const Vec3<float>& a, const Vec3<float>& w, const Vec3<float>& m, float dt, const Vec3<float>& g_nav, const Vec3<float>& m_nav) { f.step(a, w, m, dt, g_nav, m_nav); }
void tick__ins_position__2(ErrorStateKalmanFilter<kInsErrorDim, float>& f, INSState<float>& x, const Vec3<float>& p, const Matrix<3, 3, float>& R, const Vec3<float>& lever) { ins_update_position(f, x, p, R, lever); }
void tick__ins_velocity__2(ErrorStateKalmanFilter<kInsErrorDim, float>& f, INSState<float>& x, const Vec3<float>& v, const Matrix<3, 3, float>& R) { ins_update_velocity(f, x, v, R); }
void tick__ins_heading__2(ErrorStateKalmanFilter<kInsErrorDim, float>& f, INSState<float>& x, float psi, const Matrix<1, 1, float>& R) { ins_update_heading(f, x, psi, R, NavFrame::NED); }
void tick__ins_orientation__2(ErrorStateKalmanFilter<kInsErrorDim, float>& f, INSState<float>& x, const Quaternion<float>& q, const Matrix<3, 3, float>& R) { ins_update_orientation(f, x, q, R); }
void tick__complementary(ComplementaryFilter<float, Quaternion<float>>& f, const Vec3<float>& a, const Vec3<float>& w, float dt) { f.step(a, w, dt); }
void tick__madgwick(MadgwickFilter<float>& f, const Vec3<float>& a, const Vec3<float>& w, const Vec3<float>& m, float dt) { f.step(a, w, m, dt); }
void tick__mahony(MahonyFilter<float>& f, const Vec3<float>& a, const Vec3<float>& w, const Vec3<float>& m, float dt) { f.step(a, w, m, dt); }
void tick__madgwick_imu(MadgwickFilter<float>& f, const Vec3<float>& a, const Vec3<float>& w, float dt) { f.step(a, w, dt); }
void tick__mahony_imu(MahonyFilter<float>& f, const Vec3<float>& a, const Vec3<float>& w, float dt) { f.step(a, w, dt); }
void tick__pll_single__2(SinglePhasePLL<float>& f, float v) { f.step(v); }
void tick__pll_three(ThreePhasePLL<float>& f, const ColVec<3, float>& v) { f.step(v); }
void tick__pll_dsogi__2(DSOGIPLL<float>& f, const AlphaBeta<float>& v) { f.step(v); }
void tick__flux_observer__2(motor::FluxObserver<float>& f, const AlphaBeta<float>& v, const AlphaBeta<float>& i) { f.step(v, i); }
void tick__sogi(SOGI<float>& f, float v, float frequency, float Ts) { static_cast<void>(f.step(v, {.frequency = frequency}, Ts)); }
void tick__sogi_fll(SOGIFLL<float>& f, float v) { f.step(v); }
void tick__encoder(EncoderTracker<float>& f, const SplitReal<float>& y, float dt) { f.update(y, dt); }
void tick__differentiator(ExactDifferentiator<float>& f, float v) { f.step(v); }
void tick__parameter_estimator(Law<kFit, float>& f, const ColVec<1, float>& y) { f.update(y); }
void tick__rls(RLS<2, float>& f, const ColVec<2, float>& phi, float y) { f.update(phi, y); }
void tick__arm_levels(kinematics::SerialArmPoseFilter<4, float, design::ArmPoseParts::levels>& f, const damp::array<IMUSample<float>, 5>& imus) { f.predict(imus, 0.01F); }
void tick__arm_joint(kinematics::SerialArmPoseFilter<4, float>& f, float y) { f.update_joint(1, y); }
void tick__arm_position(kinematics::SerialArmPoseFilter<4, float>& f, const Vec3<float>& p) { f.update_position(4, p); }
void tick__arm_joint_gated(kinematics::SerialArmPoseFilter<4, float>& f, float y, const design::InnovationGate<float>& gate) { f.update_joint(1, y, gate); }
void tick__arm_position_gated(kinematics::SerialArmPoseFilter<4, float>& f, const Vec3<float>& p, const design::InnovationGate<float>& gate) { f.update_position(4, p, gate); }

} // extern "C"
