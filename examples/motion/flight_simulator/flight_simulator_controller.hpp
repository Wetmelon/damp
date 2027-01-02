// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file flight_simulator_controller.hpp
 * @brief Flight simulator on a Stewart platform: what the pilot should feel, the legs that give it, and one LQG for the six of them, as the firmware deploys them
 *
 *   flight_simulator_controller.hpp  — this file (the rig, the cueing, the legs' forces, the law, the rig's tick)
 *   flight_simulator_sketch.cpp      — the firmware loop: the aircraft's motion and six encoders in, six forces out
 *   flight_simulator_sil.cpp         — host SIL: an aircraft, the cabin's whole dynamics, and a 3D animation. With --live you fly it in a browser
 *   flight_simulator_derivation.md   — the cueing, why no stick reaches the ends of the legs, and the law
 *
 * Axes: x forward, y to the left, and z up, in the cabin as in the aircraft.
 */

#pragma once

#include "damp/control.hpp"
#include "damp/kinematics/stewart.hpp"
#include "damp/trajectory/jerk_limited_axis.hpp"
#include "damp/trajectory/trajectory_design.hpp"

namespace damp::examples_flight_simulator {

inline constexpr double kTs = 1e-3;      // [s]
inline constexpr double kGravity = 9.81; // [m/s²]

// ---- The rig -------------------------------------------------------------------------------

inline constexpr auto kLinks = design::stewart_symmetric(kinematics::SymmetricStewartGeometry{.base_radius = 1.1, .platform_radius = 0.7, .base_half_angle = 0.16, .platform_half_angle = 0.16, .home_height = 1.07, .limits = {.lower = 0.9, .upper = 1.7}});

template<typename T = double>
inline constexpr kinematics::StewartPlatform kRig{kLinks.as<T>()};

inline constexpr Vec3<double> kHead{0.0, 0.0, 0.95}; // [m], the pilot's, over the plane of the platform's joints

/** @brief The cabin with its pilot, as one body. */
struct Cabin {
    double       mass{};    ///< [kg]
    Vec3<double> center{};  ///< [m], of its mass, from the platform's origin in the cabin's axes
    Vec3<double> inertia{}; ///< [kg·m²] about that center, along the cabin's axes
};

inline constexpr Cabin  kCabin{.mass = 280.0, .center = {0.05, 0.0, 0.45}, .inertia = {45.0, 55.0, 50.0}};
inline constexpr double kLegMass = 90.0;    // [kg], the rotor and the screw of a leg, as felt along it
inline constexpr double kForceMax = 4000.0; // [N], a leg's
inline constexpr double kCount = 5e-6;      // [m], of a leg's encoder

/** @brief The force and the moment about the platform's origin that a motion of the cabin takes, by Newton and Euler, in the base's axes. */
template<typename T>
[[nodiscard]] constexpr ColVec<6, T> wrench(const Cabin& cabin, const kinematics::PlatformMotion<T>& to, T gravity) {
    const auto&   R = to.pose.orientation;
    const Vec3<T> arm = R.rotate(damp::as<T>(cabin.center));
    const Vec3<T> inertia = damp::as<T>(cabin.inertia);
    const auto    about_center = [&](const Vec3<T>& w) { // the cabin's inertia times w, both in the base's axes
        const Vec3<T> own = R.conjugate().rotate(w);
        return R.rotate(Vec3<T>{inertia[0] * own[0], inertia[1] * own[1], inertia[2] * own[2]});
    };
    const Vec3<T>& w = to.angular_velocity;
    const Vec3<T>  force = (to.acceleration + to.angular_acceleration.cross(arm) + w.cross(w.cross(arm)) + Vec3<T>{T{0}, T{0}, gravity}) * static_cast<T>(cabin.mass);
    const Vec3<T>  moment = arm.cross(force) + about_center(to.angular_acceleration) + w.cross(about_center(w));
    return {force[0], force[1], force[2], moment[0], moment[1], moment[2]};
}

// ---- What the pilot should feel ------------------------------------------------------------

/** @brief What the pilot of the aircraft feels: what an accelerometer and a gyro at the head read, in the aircraft's axes. */
struct Flight {
    Vec3<float> force{0.0F, 0.0F, static_cast<float>(kGravity)}; ///< [m/s²], gravity's share in it: at rest it points up
    Vec3<float> rates{};                                         ///< [rad/s]
};

/** @brief How one direction of the cue follows the aircraft: a share of it, up to a limit, which then washes out. */
struct WashoutSpec {
    double gain{};  ///< The share of the aircraft's motion that the cue gives
    double most{};  ///< The most of it, an acceleration [m/s²] or a rate [rad/s]
    double omega{}; ///< [rad/s], the cue is the aircraft's above this, and comes back to the middle below it
    double other{}; ///< [rad/s], the third pole: how slowly the last of a shift goes home, or how fast a turn starts
};

inline constexpr damp::array<WashoutSpec, 3> kShift{{{0.35, 0.7, 3.0, 0.5}, {0.35, 0.7, 3.0, 0.5}, {0.4, 0.8, 3.5, 1.0}}};   // surge, sway, and heave
inline constexpr damp::array<WashoutSpec, 3> kTurn{{{0.3, 0.15, 2.0, 20.0}, {0.3, 0.15, 2.0, 20.0}, {0.3, 0.2, 2.0, 20.0}}}; // roll, pitch, and yaw

/**
 * @brief A washout sampled at kTs: @p input to a position, its speed, and its acceleration, which are each other's derivatives.
 *
 * k·s/((s + ω)²(s + p)) gives the position. Its high frequencies are the input integrated twice where @p input is an acceleration
 * (k = 1), and once where it is a rate (k = p), and a constant input leaves it at 0.
 */
[[nodiscard]] constexpr auto washout(const WashoutSpec& spec, double k) {
    const double w = spec.omega;
    const double p = spec.other;
    const double d0 = w * w * p;
    const double d1 = (w * w) + (2.0 * w * p);
    const double d2 = (2.0 * w) + p;
    return discretize(
        StateSpace{
            .A = Matrix{{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {-d0, -d1, -d2}},
            .B = Matrix{{0.0}, {0.0}, {k}},
            .C = Matrix{{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {-d0, -d1, -d2}},
            .D = Matrix{{0.0}, {0.0}, {k}},
        },
        kTs
    );
}

inline constexpr damp::array kShiftFilters{washout(kShift[0], 1.0), washout(kShift[1], 1.0), washout(kShift[2], 1.0)};
inline constexpr damp::array kTurnFilters{washout(kTurn[0], kTurn[0].other), washout(kTurn[1], kTurn[1].other), washout(kTurn[2], kTurn[2].other)};
static_assert(kShiftFilters[0].success && kShiftFilters[2].success && kTurnFilters[0].success && kTurnFilters[2].success);

/// A steady push is felt as a tilt: gravity then leans on the pilot as it would. It turns slower than a pilot notices
inline constexpr double kTiltMost = 0.11;  // [rad]
inline constexpr double kTiltRate = 0.052; // [rad/s], 3 degrees a second

/** @brief One washout as it runs. */
class Washout {
public:
    constexpr Washout(const auto& filter, const WashoutSpec& spec) : filter_(damp::as<float>(*filter)), gain_(static_cast<float>(spec.gain)), most_(static_cast<float>(spec.most)) {}

    constexpr TrajectoryState<float> step(float input) {
        const ColVec<1, float> u{damp::clamp(gain_ * input, -most_, most_)};
        const ColVec<3, float> y = (filter_.C * x_) + (filter_.D * u);
        x_ = (filter_.A * x_) + (filter_.B * u);
        return {.position = y(0), .velocity = y(1), .acceleration = y(2)};
    }

private:
    decltype(damp::as<float>(*kShiftFilters[0])) filter_;
    ColVec<3, float>                             x_{};
    float                                        gain_;
    float                                        most_;
};

/** @brief The cueing: the aircraft's motion to the platform's (a classical washout, with tilt coordination). */
class Cueing {
public:
    /** @brief One tick, with the cabin lifted by @p lift from home. */
    constexpr kinematics::PlatformMotion<float> step(const Flight& flight, const TrajectoryState<float>& lift) {
        constexpr float g = static_cast<float>(kGravity);
        const auto      x = surge_.step(flight.force[0]);
        const auto      y = sway_.step(flight.force[1]);
        const auto      z = heave_.step(flight.force[2] - g);
        const auto      roll = with_tilt(roll_.step(flight.rates[0]), lean_, static_cast<float>(kShift[1].gain) * flight.force[1] / g);
        const auto      pitch = with_tilt(pitch_.step(flight.rates[1]), nod_, static_cast<float>(-kShift[0].gain) * flight.force[0] / g);
        const auto      yaw = yaw_.step(flight.rates[2]);

        // The three angles turn about axes that the ones before them have turned
        const auto [sy, cy] = damp::sincos(yaw.position);
        const auto [sp, cp] = damp::sincos(pitch.position);
        const Vec3<float> yaw_axis{0.0F, 0.0F, 1.0F};
        const Vec3<float> pitch_axis{-sy, cy, 0.0F};
        const Vec3<float> roll_axis{cy * cp, sy * cp, -sp};
        const Vec3<float> before_roll = (yaw_axis * yaw.velocity) + (pitch_axis * pitch.velocity);

        kinematics::PlatformMotion<float> out{};
        out.pose.orientation = Quaternion<float>::from_euler(EulerZYX<float>{yaw.position, pitch.position, roll.position});
        out.angular_velocity = before_roll + (roll_axis * roll.velocity);
        out.angular_acceleration = (yaw_axis * yaw.acceleration) + (pitch_axis * pitch.acceleration) + (roll_axis * roll.acceleration)
                                 + (yaw_axis.cross(pitch_axis) * (yaw.velocity * pitch.velocity)) + (before_roll.cross(roll_axis) * roll.velocity);

        // The shifts are the pilot's head's, and the cabin turns about it
        constexpr Vec3<float> head = damp::as<float>(kHead);
        const Vec3<float>     arm = out.pose.orientation.rotate(head);
        const Vec3<float>&    w = out.angular_velocity;
        const Vec3<float>     home{0.0F, 0.0F, static_cast<float>(kLinks.geometry.home_height)};
        out.pose.translation = Translation3<float>(Vec3<float>(home + head + Vec3<float>{x.position, y.position, z.position + lift.position} - arm));
        out.velocity = Vec3<float>{x.velocity, y.velocity, z.velocity + lift.velocity} - w.cross(arm);
        out.acceleration = Vec3<float>{x.acceleration, y.acceleration, z.acceleration + lift.acceleration} - out.angular_acceleration.cross(arm) - w.cross(w.cross(arm));
        return out;
    }

private:
    using Axis = trajectory::JerkLimitedAxis<float>;

    /// An angle that goes to its target within a rate and an angular acceleration: the axis's velocity is the angle here
    static constexpr Axis tilting() {
        return Axis{
            static_cast<float>(kTs),
            {.bandwidth = 3.0F},
            design::VelocityLimit{static_cast<float>(kTiltMost)},
            design::AccelerationLimit{static_cast<float>(kTiltRate)},
            design::JerkLimit{0.3F}
        };
    }

    static constexpr TrajectoryState<float> with_tilt(TrajectoryState<float> turn, Axis& tilt, float target) {
        turn.position += tilt.step(target);
        turn.velocity += tilt.state().acceleration;
        turn.acceleration += tilt.last_jerk();
        return turn;
    }

    Washout surge_{kShiftFilters[0], kShift[0]};
    Washout sway_{kShiftFilters[1], kShift[1]};
    Washout heave_{kShiftFilters[2], kShift[2]};
    Washout roll_{kTurnFilters[0], kTurn[0]};
    Washout pitch_{kTurnFilters[1], kTurn[1]};
    Washout yaw_{kTurnFilters[2], kTurn[2]};
    Axis    lean_ = tilting(); // to the side
    Axis    nod_ = tilting();  // forward and back
};

// ---- Up and down ---------------------------------------------------------------------------

inline constexpr double kSettled = -0.45; // [m], from home, where the pilot climbs in

/** @brief The cabin's lift from one height to another, at rest at both. */
[[nodiscard]] constexpr auto lift(double from, double to) {
    return design::trajectory(design::StartBoundary{from}, design::EndBoundary{to}, design::VelocityLimit{0.15}, design::AccelerationLimit{0.3}, design::JerkLimit{1.0});
}

inline constexpr auto   kRise = lift(kSettled, 0.0);
inline constexpr auto   kSettle = lift(0.0, kSettled);
inline constexpr double kCalm = 4.0; // [s], for the cue to wash out before the cabin goes down

// ---- The law -------------------------------------------------------------------------------

/**
 * @brief One LQG for the six legs, on how far each is off its length
 *
 * Its model is the cabin at home as the legs feel it, M = m_leg·I + J⁻ᵀ·M_cabin·J⁻¹: a force on one leg moves the others too. The
 * filter also estimates the force that the firmware's model gets wrong at each leg, such as friction and a heavier pilot.
 */
[[nodiscard]] constexpr auto legs_law() {
    const Pose<double> home{.translation = {0.0, 0.0, kLinks.geometry.home_height}};
    Matrix<6, 6>       cabin{};
    for (size_t j = 0; j < 6; ++j) {
        kinematics::PlatformMotion<double> one{.pose = home};
        (j < 3 ? one.acceleration : one.angular_acceleration)[j % 3] = 1.0;
        const ColVec<6> column = wrench(kCabin, one, 0.0);
        for (size_t i = 0; i < 6; ++i) {
            cabin(i, j) = column(i);
        }
    }
    const Matrix<6, 6> J = kRig<>.jacobian(home);
    const Matrix<6, 6> back = *mat::solve(J, Matrix<6, 6>::identity());
    const Matrix<6, 6> felt = (back.transpose() * cabin * back) + (Matrix<6, 6>::identity() * kLegMass);
    const StateSpace   plant{
        .A = vcat(hcat(Matrix<6, 6>{}, Matrix<6, 6>::identity()), Matrix<6, 12>{}),
        .B = vcat(Matrix<6, 6>{}, *mat::solve(felt, Matrix<6, 6>::identity())),
        .C = hcat(Matrix<6, 6>::identity(), Matrix<6, 6>{}),
    };
    constexpr double r = kCount * kCount / 12.0;
    constexpr double most = 1500.0; // [N], what the law may add
    return design::state_feedback(
        plant, kTs, design::BrysonWeights{.y_max = {5e-4, 5e-4, 5e-4, 5e-4, 5e-4, 5e-4}, .u_max = {most, most, most, most, most, most}},
        design::KalmanNoise{.Q = diag(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01), .R = diag(r, r, r, r, r, r)},
        design::InputDisturbance{.walk = diag(1e5, 1e5, 1e5, 1e5, 1e5, 1e5)},
        design::ActuatorLimits{.lower = {-most, -most, -most, -most, -most, -most}, .upper = {most, most, most, most, most, most}}
    );
}

// ---- The rig's tick ------------------------------------------------------------------------

/** @brief What the rig is doing. */
enum class Stage : uint8_t {
    parked,   ///< Down, on its brakes
    rising,   ///< To home
    flying,   ///< The cabin follows the aircraft
    calming,  ///< The cue washes out
    settling, ///< Down again
};

/** @brief The simulator: the cue, the legs, and the law. */
class Simulator {
public:
    /** @brief Designs the law, once at start-up. False when it failed: then the rig must stay on its brakes. */
    [[nodiscard]] constexpr bool begin() {
        law_ = damp::as<float>(legs_law());
        return law_.valid();
    }

    /** @brief Lifts a parked cabin. It follows the aircraft once it is home. */
    constexpr void start() {
        if (stage_ == Stage::parked) {
            stage_ = Stage::rising;
            rise_.reset();
        }
    }

    /** @brief Brings the cabin down, whatever it does: the cue washes out first. */
    constexpr void stop() {
        if (stage_ == Stage::flying) {
            stage_ = Stage::calming;
            calm_ = 0;
        }
    }

    /** @brief What the rig is doing. */
    [[nodiscard]] constexpr Stage stage() const { return stage_; }

    /** @brief Where the cabin is, from the legs' encoders. */
    [[nodiscard]] constexpr const Pose<float>& pose() const { return pose_; }

    /** @brief What the cabin was asked to do on the last tick. */
    [[nodiscard]] constexpr const kinematics::PlatformMotion<float>& motion() const { return motion_; }

    /** @brief One tick: the legs' forces [N], from what the aircraft's pilot feels and the legs' lengths [m]. */
    constexpr ColVec<6, float> step(const Flight& flight, const ColVec<6, float>& encoders) {
        if (const auto at = kRig<float>.forward({encoders(0), encoders(1), encoders(2), encoders(3), encoders(4), encoders(5)}, pose_, 4); at) {
            pose_ = at.values;
        }
        ColVec<6, float> off{};
        for (size_t i = 0; i < 6; ++i) {
            off(i) = encoders(i) - legs_[i].position;
        }
        const ColVec<6, float> add = law_.step(ColVec<6, float>{}, off);

        // The forces that the asked motion takes, each leg's own mass among them
        const auto       held = mat::solve(kRig<float>.jacobian(motion_.pose).transpose(), wrench(kCabin, motion_, static_cast<float>(kGravity)));
        ColVec<6, float> out{};
        for (size_t i = 0; i < 6 && held; ++i) {
            out(i) = (*held)(i, 0) + (static_cast<float>(kLegMass) * legs_[i].acceleration) + add(i);
        }
        next(flight);
        return out;
    }

private:
    /** @brief Where the cabin and its legs should be at the next tick. */
    constexpr void next(const Flight& flight) {
        constexpr float        dt = static_cast<float>(kTs);
        TrajectoryState<float> height{};
        switch (stage_) {
            case Stage::parked: height.position = static_cast<float>(kSettled); break;
            case Stage::rising:
                height = rise_.step(dt);
                stage_ = rise_.done() ? Stage::flying : Stage::rising;
                break;
            case Stage::flying: break;
            case Stage::calming:
                if (++calm_ >= static_cast<uint32_t>(kCalm / kTs)) {
                    stage_ = Stage::settling;
                    settle_.reset();
                }
                break;
            case Stage::settling:
                height = settle_.step(dt);
                stage_ = settle_.done() ? Stage::parked : Stage::settling;
                break;
        }
        const auto to = cueing_.step((stage_ == Stage::flying) ? flight : Flight{}, height);
        if (const auto legs = kRig<float>.inverse(to); legs) { // the cueing cannot ask for more than they have: the SIL checks it
            motion_ = to;
            legs_ = legs.values;
        }
    }

    static constexpr kinematics::PlatformMotion<float> parked() {
        return {.pose = {.translation = {0.0F, 0.0F, static_cast<float>(kLinks.geometry.home_height + kSettled)}}};
    }

    Law<kRise, float>                      rise_{}; // the plans in flash
    Law<kSettle, float>                    settle_{};
    Cueing                                 cueing_{};
    runtime_t<decltype(legs_law()), float> law_{};
    kinematics::PlatformMotion<float>      motion_ = parked();
    damp::array<TrajectoryState<float>, 6> legs_ = kRig<float>.inverse(parked()).values;
    Pose<float>                            pose_ = parked().pose;
    Stage                                  stage_{Stage::parked};
    uint32_t                               calm_{0}; // ticks
};

} // namespace damp::examples_flight_simulator
