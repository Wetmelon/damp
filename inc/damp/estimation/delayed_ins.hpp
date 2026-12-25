// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file delayed_ins.hpp
 * @brief Late fixes on an inertial navigator
 *
 * DelayedInsNavigator runs an InsNavigator a fixed time behind the present, so a GNSS fix that arrives late is
 * still ahead of it and goes in at its epoch. The IMU's motion since then carries the navigator's state to now.
 */

#include "damp/backend.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/innovation_gate.hpp" // IWYU pragma: export
#include "damp/estimation/ins_eskf.hpp"        // IWYU pragma: export
#include "damp/estimation/ins_mechanization.hpp"
#include "damp/estimation/late_readings.hpp" // IWYU pragma: export
#include "damp/estimation/update_status.hpp" // IWYU pragma: export
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/pattern_matrix.hpp"

namespace damp {

/**
 * @brief Sets how many aiding readings a DelayedInsNavigator holds at once until its navigator reaches them.
 *
 * Count the readings of every sensor over the lookback and one step more, a position and a velocity as two: a 10 Hz
 * receiver's position and velocity over 200 ms in steps of 20 ms are 6 at most.
 *
 * @tparam R Readings held, at least 1.
 */
template<size_t R>
    requires(R > 0)
struct HeldReadings {};

namespace detail {

/**
 * @brief The motion an IMU's samples make over a time, free of the state it starts from and of gravity
 *        (preintegration): x.q, x.v, and x.p in the body frame at its start, and x.b_g and x.b_a the biases taken
 *        off the samples
 */
template<typename T>
struct ImuMotion {
    InsState<T> x{};  ///< The motion from the identity, at rest
    T           dt{}; ///< Its length [s]
};

/** @brief The motion with the biases of @p x taken off its samples in place of those it was made with, to first order in the change. */
template<typename T>
[[nodiscard]] constexpr ImuMotion<T> with_biases_of(const InsState<T>& x, const ImuMotion<T>& m) {
    const Vec3<T> d_g = x.b_g - m.x.b_g;
    const Vec3<T> d_a = x.b_a - m.x.b_a;
    const Vec3<T> turned = d_g.cross(m.x.v); // a gyro's error turns the specific force more the longer it has run
    return {
        .x = {
            .q = m.x.q.integrate_body_rates(d_g * -T{1}, m.dt),
            .v = m.x.v - ((d_a + (turned * T{0.5})) * m.dt),
            .p = m.x.p - (((d_a * T{0.5}) + (turned * static_cast<T>(1.0 / 6.0))) * (m.dt * m.dt)),
            .b_g = x.b_g,
            .b_a = x.b_a,
        },
        .dt = m.dt,
    };
}

/** @brief The state @p x moved by @p m: what mechanize_step gives sample by sample, to rounding. */
template<typename T>
[[nodiscard]] constexpr InsState<T> moved(const InsState<T>& x, const ImuMotion<T>& m, NavFrame frame, T g) {
    const Vec3<T> fall = gravity_nav(frame, g) * m.dt;
    return {
        .q = (x.q * m.x.q).normalized(),
        .v = x.v + (x.q.rotate(m.x.v) + fall),
        .p = x.p + ((x.v + (fall * T{0.5})) * m.dt) + x.q.rotate(m.x.p),
        .b_g = x.b_g,
        .b_a = x.b_a,
    };
}

/** @brief The first @p h seconds of a motion, at its mean rate and specific force, 0 < h < m.dt. */
template<typename T>
[[nodiscard]] constexpr ImuMotion<T> first_part(const ImuMotion<T>& m, T h) {
    const T f = h / m.dt;
    return {
        .x = {.q = Quaternion<T>::slerp(Quaternion<T>::identity(), m.x.q, f), .v = m.x.v * f, .p = m.x.p * (f * f), .b_g = m.x.b_g, .b_a = m.x.b_a},
        .dt = h,
    };
}

/** @brief What is left of @p m after its @p first part: the two in turn are @p m. */
template<typename T>
[[nodiscard]] constexpr ImuMotion<T> motion_after(const ImuMotion<T>& m, const ImuMotion<T>& first) {
    const Quaternion<T> back = first.x.q.conjugate();
    const T             left = m.dt - first.dt;
    return {
        .x = {
            .q = (back * m.x.q).normalized(),
            .v = back.rotate(m.x.v - first.x.v),
            .p = back.rotate((m.x.p - first.x.p) - (first.x.v * left)),
            .b_g = m.x.b_g,
            .b_a = m.x.b_a,
        },
        .dt = left,
    };
}

/** @brief The shape of the INS error's transition over a motion: kInsTransitionPattern with the whole of its rotation. */
inline constexpr auto kInsMotionPattern = kInsTransitionPattern.values(ins_err::dtheta, ins_err::dtheta, 3, 3);

/**
 * @brief The transition of the 15-state error over a motion @p m from the orientation @p q
 *
 * ins_error_jacobian over a longer step: the attitude's block is the rotation itself, not I − [ω]×Δt, whose norm
 * grows with the angle squared, and the velocity's reads the motion's own Δv.
 */
template<typename T>
[[nodiscard]] constexpr PatternMatrix<kInsMotionPattern, T> ins_motion_jacobian(const Quaternion<T>& q, const ImuMotion<T>& m) {
    const Mat3<T> R = q.to_dcm().matrix();

    PatternMatrix<kInsMotionPattern, T> F{};
    mat::set_block<ins_err::dtheta, ins_err::dtheta>(F, Mat3<T>(m.x.q.conjugate().to_dcm().matrix()));
    mat::at<ins_err::dtheta, ins_err::dbg>(F) = -m.dt;
    mat::at<ins_err::dtheta + 1, ins_err::dbg + 1>(F) = -m.dt;
    mat::at<ins_err::dtheta + 2, ins_err::dbg + 2>(F) = -m.dt;

    mat::set_block<ins_err::dv, ins_err::dtheta>(F, Mat3<T>((R * skew_sym(m.x.v)) * -T{1}));
    mat::set_block<ins_err::dv, ins_err::dba>(F, Mat3<T>(R * -m.dt));

    mat::at<ins_err::dp, ins_err::dv>(F) = m.dt;
    mat::at<ins_err::dp + 1, ins_err::dv + 1>(F) = m.dt;
    mat::at<ins_err::dp + 2, ins_err::dv + 2>(F) = m.dt;
    return F;
}

} // namespace detail

/**
 * @brief Runs an InsNavigator whose aiding readings may arrive late, such as a GNSS fix, each applied at the time
 *        it was taken.
 *
 * A GNSS fix arrives 50 to 200 ms after its epoch, and at 30 m/s the vehicle has moved up to 6 m since. Give the
 * navigator to a DelayedInsNavigator with how far back a reading may reach, then tick it in the navigator's place:
 * `predict(imu, dt)` at every IMU sample, and the update of each reading when it arrives, with its age in seconds.
 * `state()` is the state now, at the IMU's rate.
 *
 * @code
 * constexpr auto kDesign = design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2,
 *                                            .gyro_bias_walk = 1e-4, .accel_bias_walk = 1e-3,
 *                                            .position_std = 0.5});
 * // 10 steps of 20 ms: fixes up to 200 ms old
 * static constinit DelayedInsNavigator nav{InsNavigator{kDesign.as<float>()}, Lookback<10>{}, 0.02F};
 *
 * void on_imu(const ImuSample<float>& imu, float dt) {
 *     nav.predict(imu, dt);
 *     const InsState<float>& x = nav.state(); // now, not 200 ms ago
 * }
 *
 * void on_fix(const Vec3<float>& p_ned, const Vec3<float>& v_ned, float age) { // from its time stamp: now less its epoch [s]
 *     nav.update_position(p_ned, age);
 *     nav.update_velocity(v_ned, 0.01F * Matrix<3, 3, float>::identity(), age);
 * }
 * @endcode
 *
 * @par Lookback
 * The IMU's samples are gathered into steps of the length given at construction, each closed at the sample nearest
 * to it, and the navigator runs N steps behind. A reading may be as old as N steps, and `reach()` is the most now:
 * 0 at the start and after a reset, then N to N + 1 steps. Take N times the step above the longest latency. A step
 * of 10 to 20 ms suits most vehicles: a longer one costs fewer ticks of the filter, and a coarser rate and
 * specific force where a reading's epoch falls inside it.
 *
 * @par Epoch
 * A reading's age is the time since its epoch, up to the last IMU sample [s]: 0 is a reading taken with that sample.
 * With a receiver's pulse per second (PPS), latch a timer on the pulse, and the age is the timer now less the epoch
 * on it. The epoch may fall anywhere between two IMU samples. An age that is negative or past `reach()` is refused.
 *
 * @par When a reading takes effect
 * A reading is held until the navigator reaches its epoch, N steps after it was taken, whenever it arrived. Until
 * then `state()` runs on the IMU without it. This is the price of a tick with no burst: a fix that corrects the
 * state 200 ms after its epoch in place of 100 ms leaves the IMU 100 ms longer on its own, over which it drifts
 * little.
 *
 * @par Gates and refusals
 * `last_status()` says at once whether a reading is held: `refused` for one that is not finite, a covariance or a
 * gate that is not one, an age out of reach, or no place left. The gate is judged when the navigator reaches the
 * epoch, as on `InsNavigator`: `readings_rejected()` counts those it did not take, and `navigator()` has the NIS
 * and the innovation of the last.
 *
 * | Member | What it is |
 * | ------ | ---------- |
 * | `state()`, `heading()` | The state now, and the heading of a body axis |
 * | `last_status()` | Whether the last reading is held |
 * | `navigator()` | The InsNavigator, `reach()` behind the present: its covariance, NIS, and innovation |
 * | `reach()`, `readings_held()`, `readings_rejected()` | The oldest age a reading may have, those waiting, and those not taken |
 *
 * @par Pose and zero velocity
 * A pose is its position and its orientation or heading: two updates with the same age. A zero-velocity update is
 * `update_velocity(Vec3<float>{}, R, 0.0F)`.
 *
 * @par Cost
 * The filter runs once a step, not once a sample, and no tick runs the lookback's filter steps again. A sample
 * within a step takes two mechanizations and no covariance. The longest tick ends a step: one filter predict, one
 * more for each epoch inside the step, the step's readings, and N steps' motion composed. None of it grows with the
 * IMU's rate. On a desktop CPU in float with 5 steps, a sample takes a fifth of `InsNavigator::predict`, the end of
 * a step 2.3 times it, and one that takes a position and a velocity 11 times, where `InsNavigator` takes 8 for the
 * two and its predict. To run a second navigator again over 100 ms at 1 kHz would take 100 predicts in one tick.
 *
 * The RAM is the navigator's, 68 bytes in float for each of N + 1 steps, and some 80 for each reading held: 3.1 kB
 * with 5 steps and 8 readings, where `InsNavigator` alone takes 2.0 kB.
 *
 * @par Algorithm
 * Each step's samples are integrated once, from the identity and without gravity, into a rotation, a velocity
 * change, and a position change, with the biases of the moment taken off (preintegration, as Lupton's and
 * Forster's). The error-state filter runs at the delayed horizon alone, one step at a time, and splits a step at a
 * reading's epoch. The steps since carry the horizon's state to now, each corrected to first order for a bias that
 * has changed since. With no reading, the state is that of `InsNavigator` to rounding. PX4's EKF2 runs its filter
 * at a delayed horizon too, and pulls a second integrator toward it with a complementary filter, where this
 * composes the steps exactly.
 *
 * @see "Visual-Inertial-Aided Navigation for High-Dynamic Motion in Built Environments Without Initial Conditions" (Lupton and Sukkarieh, 2012)
 * @see "On-Manifold Preintegration for Real-Time Visual-Inertial Odometry" (Forster et al., 2017), §VI
 * @see "Recursive Attitude Estimation in the Presence of Multi-rate and Multi-delay Vector Measurements" (Khosravian et al., 2015)
 *
 * @tparam T Scalar type.
 * @tparam N Steps between the navigator and the present, from `Lookback<N>{}`.
 * @tparam R Readings held at once, from `HeldReadings<R>{}`, 8 when it is left out.
 */
template<typename T, size_t N, size_t R = 8>
    requires(N > 0 && R > 0)
class DelayedInsNavigator {
    using Covariance = Matrix<kInsMeasDim, kInsMeasDim, T>;
    using Motion = detail::ImuMotion<T>;

    /** @brief What a held reading is of. */
    enum class Sensor : uint8_t {
        position,        ///< y a position, body its lever arm
        design_position, ///< The same, with the design's covariance
        velocity,        ///< y a velocity
        heading,         ///< y[0] a heading, cov(0, 0) its variance, body its axis
        orientation,     ///< y a quaternion, w first
    };

    /** @brief A reading waiting for the navigator to reach its epoch. */
    struct Reading {
        ColVec<4, T>              y{};                            ///< The reading
        Covariance                cov{};                          ///< Its covariance
        Vec3<T>                   body{};                         ///< Its lever arm or its axis, in the body frame
        design::InnovationGate<T> gate{numeric_limits<T>::max()}; ///< Its gate, past any NIS without one
        T                         at{0};                          ///< Its epoch, from the start of its step [s]
        size_t                    step{0};                        ///< Its step, 0 the oldest held
        Sensor                    sensor{Sensor::position};       ///< What it is of
    };

    // ---- members ------------------------------------------------------------------------

    InsNavigator<T>            nav_;                      ///< The navigator, at the start of the oldest step
    InsState<T>                now_{};                    ///< The state at the last IMU sample
    damp::array<Motion, N + 1> steps_{};                  ///< The steps since the navigator, a ring, the last one open
    damp::array<Reading, R>    readings_{};               ///< The readings held, in the order of their epochs
    T                          length_{};                 ///< The length of a step [s]
    size_t                     first_{0};                 ///< Where the ring's oldest step is
    size_t                     closed_{0};                ///< Steps closed, the open one after them
    size_t                     held_{0};                  ///< Readings held
    size_t                     rejected_{0};              ///< Readings the navigator did not take
    UpdateStatus               status_{UpdateStatus::ok}; ///< What became of the last reading handed over

public:
    // ---- constructors -------------------------------------------------------------------

    /**
     * @brief Takes a navigator at its start, how many steps back a reading may reach, and a step's length.
     *
     * A length that is not finite and positive does not compile when constant-evaluated. At run time the navigator
     * is not `valid()`.
     *
     * @param nav      The navigator, which is copied, with its frame, its gravity, and its state.
     * @param lookback `Lookback<N>{}`: the steps between the navigator and the present.
     * @param step     Length of a step [s]: N times it is the oldest reading taken.
     * @param readings `HeldReadings<R>{}`: the readings held at once (default: 8).
     */
    constexpr DelayedInsNavigator(const InsNavigator<T>& nav, Lookback<N> /*lookback*/, damp::type_identity_t<T> step, HeldReadings<R> /*readings*/ = {})
        : nav_(nav), length_(damp::finite_positive(step) ? step : T{0}) {
        if (!damp::finite_positive(step) && damp::is_constant_evaluated()) {
            detail::refuse_failed_design(design::DesignStatus::invalid_sample_time);
        }
        restart();
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Integrates one IMU sample into the state now, and at the end of a step carries the navigator over the
     *        oldest one, with the readings taken in it.
     *
     * A sample that is not finite, a `dt` that is negative or not finite, or any sample on a navigator that is not
     * valid(), is refused as by `InsNavigator`: the state is held, and its time counts in no reading's age.
     *
     * @param imu The sample in the body frame: the angular rate [rad/s] and the specific force [m/s²], as read.
     * @param dt  Time since the previous sample [s].
     */
    constexpr void predict(const ImuSample<T>& imu, T dt) {
        if (!valid() || !detail::imu_sample_usable(imu, dt)) {
            status_ = UpdateStatus::refused;
            return;
        }
        now_ = mechanize_step(now_, imu, dt, nav_.frame(), nav_.gravity());

        Motion& open = step(closed_);
        open.x = mechanize_step(open.x, imu, dt, nav_.frame(), T{0});
        open.dt += dt;
        if (open.dt + (dt * T{0.5}) >= length_) {
            close_step();
        }
    }

    // ---- readings -----------------------------------------------------------------------

    /**
     * @brief Corrects the state with a position reading, with the design's covariance.
     *
     * @param p_meas     Position of the antenna or the marker, in the navigation frame [m].
     * @param age        Time since the reading was taken, up to the last IMU sample [s].
     * @param lever_body Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0).
     */
    constexpr void update_position(const Vec3<T>& p_meas, T age, const Vec3<T>& lever_body = Vec3<T>{}) {
        hold({.y = entries(p_meas), .body = lever_body, .sensor = Sensor::design_position}, age);
    }

    /**
     * @brief Corrects the state with a position reading unless its NIS passes the gate's threshold, with the design's covariance.
     *
     * @param p_meas     Position of the antenna or the marker, in the navigation frame [m].
     * @param age        Time since the reading was taken, up to the last IMU sample [s].
     * @param gate       The largest NIS taken, a χ² quantile for 3 degrees of freedom.
     * @param lever_body Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0).
     */
    constexpr void update_position(const Vec3<T>& p_meas, T age, const design::InnovationGate<T>& gate, const Vec3<T>& lever_body = Vec3<T>{}) {
        hold({.y = entries(p_meas), .body = lever_body, .gate = gate, .sensor = Sensor::design_position}, age);
    }

    /**
     * @brief Corrects the state with a position reading that has a covariance of its own.
     *
     * @param p_meas     Position of the antenna or the marker, in the navigation frame [m].
     * @param R_pos      Covariance of the reading [m²].
     * @param age        Time since the reading was taken, up to the last IMU sample [s].
     * @param lever_body Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0).
     */
    constexpr void update_position(const Vec3<T>& p_meas, const Covariance& R_pos, T age, const Vec3<T>& lever_body = Vec3<T>{}) {
        hold({.y = entries(p_meas), .cov = R_pos, .body = lever_body, .sensor = Sensor::position}, age);
    }

    /**
     * @brief Corrects the state with a position reading that has a covariance of its own, unless its NIS passes the gate's threshold.
     *
     * @param p_meas     Position of the antenna or the marker, in the navigation frame [m].
     * @param R_pos      Covariance of the reading [m²].
     * @param age        Time since the reading was taken, up to the last IMU sample [s].
     * @param gate       The largest NIS taken, a χ² quantile for 3 degrees of freedom.
     * @param lever_body Position of the antenna or the marker from the IMU, in the body frame [m] (default: 0).
     */
    constexpr void update_position(const Vec3<T>& p_meas, const Covariance& R_pos, T age, const design::InnovationGate<T>& gate, const Vec3<T>& lever_body = Vec3<T>{}) {
        hold({.y = entries(p_meas), .cov = R_pos, .body = lever_body, .gate = gate, .sensor = Sensor::position}, age);
    }

    /**
     * @brief Corrects the state with a velocity reading at the IMU, or a velocity of zero while it is known to be at rest.
     *
     * @param v_meas Velocity in the navigation frame [m/s], a lever arm's taken off.
     * @param R_vel  Covariance of the reading [(m/s)²].
     * @param age    Time since the reading was taken, up to the last IMU sample [s].
     */
    constexpr void update_velocity(const Vec3<T>& v_meas, const Covariance& R_vel, T age) {
        hold({.y = entries(v_meas), .cov = R_vel, .sensor = Sensor::velocity}, age);
    }

    /**
     * @brief Corrects the state with a velocity reading at the IMU, unless its NIS passes the gate's threshold.
     *
     * @param v_meas Velocity in the navigation frame [m/s], a lever arm's taken off.
     * @param R_vel  Covariance of the reading [(m/s)²].
     * @param age    Time since the reading was taken, up to the last IMU sample [s].
     * @param gate   The largest NIS taken, a χ² quantile for 3 degrees of freedom.
     */
    constexpr void update_velocity(const Vec3<T>& v_meas, const Covariance& R_vel, T age, const design::InnovationGate<T>& gate) {
        hold({.y = entries(v_meas), .cov = R_vel, .gate = gate, .sensor = Sensor::velocity}, age);
    }

    /**
     * @brief Corrects the state with a heading reading, such as a dual-antenna GNSS receiver's.
     *
     * @param psi_meas  Heading of the body axis [rad], from north toward east.
     * @param R_psi     Variance of the heading [rad²], a 1×1 matrix.
     * @param age       Time since the reading was taken, up to the last IMU sample [s].
     * @param body_axis Axis the heading is of, in the body frame (default: +x, forward).
     */
    constexpr void update_heading(T psi_meas, const Matrix<1, 1, T>& R_psi, T age, const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}}) {
        hold({.y = {psi_meas, T{0}, T{0}, T{0}}, .cov = variance(R_psi), .body = body_axis, .sensor = Sensor::heading}, age);
    }

    /**
     * @brief Corrects the state with a heading reading, unless its NIS passes the gate's threshold.
     *
     * @param psi_meas  Heading of the body axis [rad], from north toward east.
     * @param R_psi     Variance of the heading [rad²], a 1×1 matrix.
     * @param age       Time since the reading was taken, up to the last IMU sample [s].
     * @param gate      The largest NIS taken, a χ² quantile for 1 degree of freedom.
     * @param body_axis Axis the heading is of, in the body frame (default: +x, forward).
     */
    constexpr void update_heading(T psi_meas, const Matrix<1, 1, T>& R_psi, T age, const design::InnovationGate<T>& gate, const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}}) {
        hold({.y = {psi_meas, T{0}, T{0}, T{0}}, .cov = variance(R_psi), .body = body_axis, .gate = gate, .sensor = Sensor::heading}, age);
    }

    /**
     * @brief Corrects the state with an orientation reading, such as a motion-capture system's.
     *
     * @param q_meas Orientation, body to navigation frame, normalized here. One of zeros is refused.
     * @param R_att  Covariance of its rotation error in the body frame [rad²].
     * @param age    Time since the reading was taken, up to the last IMU sample [s].
     */
    constexpr void update_orientation(const Quaternion<T>& q_meas, const Covariance& R_att, T age) { update_orientation(q_meas, R_att, age, {numeric_limits<T>::max()}); }

    /**
     * @brief Corrects the state with an orientation reading, unless its NIS passes the gate's threshold.
     *
     * @param q_meas Orientation, body to navigation frame, normalized here. One of zeros is refused.
     * @param R_att  Covariance of its rotation error in the body frame [rad²].
     * @param age    Time since the reading was taken, up to the last IMU sample [s].
     * @param gate   The largest NIS taken, a χ² quantile for 3 degrees of freedom.
     */
    constexpr void update_orientation(const Quaternion<T>& q_meas, const Covariance& R_att, T age, const design::InnovationGate<T>& gate) {
        if (!damp::finite_positive(q_meas.norm_squared())) {
            status_ = UpdateStatus::refused;
            return;
        }
        hold({.y = {q_meas.w(), q_meas.x(), q_meas.y(), q_meas.z()}, .cov = R_att, .gate = gate, .sensor = Sensor::orientation}, age);
    }

    // ---- state --------------------------------------------------------------------------

    /** @brief Returns the state now, at the last IMU sample: orientation, velocity, position, and the two biases. */
    [[nodiscard]] constexpr const InsState<T>& state() const { return now_; }

    /**
     * @brief Returns the horizontal heading of a body axis now [rad], from north toward east.
     *
     * @param body_axis Direction in the body frame, of any length (default: +x, forward).
     */
    [[nodiscard]] constexpr T heading(const Vec3<T>& body_axis = Vec3<T>{T{1}, T{0}, T{0}}) const { return damp::heading(now_.q, nav_.frame(), body_axis); }

    /** @brief Returns the navigator, `reach()` behind the present: its state and covariance then, and what became of the last reading it came to. */
    [[nodiscard]] constexpr const InsNavigator<T>& navigator() const { return nav_; }

    /**
     * @brief Restarts from a state and a covariance now, and forgets the samples and the readings held.
     *
     * @param x0 The state.
     * @param P0 Covariance of its error: orientation, velocity, position, gyroscope bias, accelerometer bias.
     * @return True when it restarted. False, with nothing changed, where the navigator's `reset(x0, P0)` refuses them.
     */
    [[nodiscard]] constexpr bool reset(const InsState<T>& x0, const Matrix<kInsErrorDim, kInsErrorDim, T>& P0) {
        if (!nav_.reset(x0, P0)) {
            return false;
        }
        restart();
        return true;
    }

    /**
     * @brief Replaces the process noise, for every step still held too.
     *
     * @param Q The noise as the navigator's constructor takes it, a density on the rate of the error state.
     * @return False, with nothing changed, for a Q that is not positive semidefinite and finite.
     */
    [[nodiscard]] constexpr bool set_process_noise(const Matrix<kInsErrorDim, kInsErrorDim, T>& Q) { return nav_.filter().set_process_noise(Q); }

    // ---- status -------------------------------------------------------------------------

    /** @brief Returns true when it runs: the navigator is `valid()`, and the step's length finite and positive. */
    [[nodiscard]] constexpr bool valid() const { return nav_.valid() && length_ > T{0}; }
    /** @brief Returns whether the last reading is held (`ok`) or was refused (`refused`: unusable, out of reach, or no place left). A `predict` that is refused sets `refused` too. */
    constexpr UpdateStatus last_status() const { return status_; }
    /** @brief Returns the oldest age a reading may have now [s]: how far the navigator is behind the present. */
    [[nodiscard]] constexpr T reach() const {
        T sum{0};
        for (size_t i = 0; i <= closed_; ++i) {
            sum += step(i).dt;
        }
        return sum;
    }
    /** @brief Returns how many readings wait for the navigator to reach them. */
    [[nodiscard]] constexpr size_t readings_held() const { return held_; }
    /** @brief Returns how many readings the navigator has reached and not taken since the start or a reset, most of them past their gate. */
    [[nodiscard]] constexpr size_t readings_rejected() const { return rejected_; }

private:
    // ---- the steps ----------------------------------------------------------------------

    /** @brief The step @p i places after the oldest, i ≤ closed_: the open one at closed_. */
    [[nodiscard]] constexpr const Motion& step(size_t i) const {
        const size_t at = first_ + i;
        return steps_[(at <= N) ? at : at - (N + 1)];
    }
    [[nodiscard]] constexpr Motion& step(size_t i) {
        const size_t at = first_ + i;
        return steps_[(at <= N) ? at : at - (N + 1)];
    }

    /** @brief An empty step, its samples to be taken less the navigator's biases. */
    [[nodiscard]] constexpr Motion empty_step() const { return {.x = {.b_g = nav_.state().b_g, .b_a = nav_.state().b_a}, .dt = T{0}}; }

    /** @brief The navigator at the present, with nothing held. */
    constexpr void restart() {
        now_ = nav_.state();
        first_ = 0;
        closed_ = 0;
        steps_[0] = empty_step();
        held_ = 0;
        rejected_ = 0;
        status_ = UpdateStatus::ok;
    }

    /** @brief Close the open step and open the next: with N closed before it, the navigator first moves over the oldest, and the state now is formed again from it. */
    constexpr void close_step() {
        if (closed_ < N) {
            ++closed_;
            step(closed_) = empty_step();
            return;
        }
        advance();
        first_ = (first_ < N) ? first_ + 1 : 0;
        now_ = nav_.state();
        for (size_t i = 0; i < N; ++i) {
            now_ = detail::moved(now_, detail::with_biases_of(now_, step(i)), nav_.frame(), nav_.gravity());
        }
        step(N) = empty_step();
    }

    /** @brief The navigator over the oldest step, stopping at the epoch of each reading in it. */
    constexpr void advance() {
        Motion ahead = step(0);
        T      done{0};
        size_t reached = 0;
        for (; reached < held_ && readings_[reached].step == 0; ++reached) {
            const Reading& reading = readings_[reached];
            const T        until = reading.at - done;
            if (until > T{0} && until < ahead.dt) {
                const Motion first = detail::first_part(ahead, until);
                carry(first);
                ahead = detail::motion_after(ahead, first);
            } else if (until > T{0}) {
                carry(ahead);
                ahead = Motion{};
            }
            done = damp::max(done, reading.at);
            apply(reading);
        }
        carry(ahead);

        held_ -= reached;
        for (size_t i = 0; i < held_; ++i) {
            readings_[i] = readings_[i + reached];
            --readings_[i].step;
        }
    }

    /** @brief The navigator over a motion: its error's covariance, then its state. */
    constexpr void carry(const Motion& m) {
        if (!(m.dt > T{0})) {
            return;
        }
        InsState<T>& x = nav_.state();
        const Motion over = detail::with_biases_of(x, m);
        nav_.filter().predict(detail::ins_motion_jacobian(x.q, over), over.dt);
        x = detail::moved(x, over, nav_.frame(), nav_.gravity());
    }

    // ---- the readings -------------------------------------------------------------------

    static constexpr ColVec<4, T> entries(const Vec3<T>& v) { return {v[0], v[1], v[2], T{0}}; }

    /** @brief A heading's variance as a 3×3 covariance. */
    [[nodiscard]] static constexpr Covariance variance(const Matrix<1, 1, T>& R_psi) {
        Covariance cov{};
        cov(0, 0) = R_psi(0, 0);
        return cov;
    }

    /** @brief Hold a reading until the navigator reaches its epoch, after those of the same epoch, or refuse it. */
    constexpr void hold(Reading reading, T age) {
        const bool usable = valid() && detail::entries_finite(reading.y) && detail::entries_finite(reading.body) && damp::finite_positive(reading.gate.max_nis)
                         && detail::factorable_covariance(reading.cov);
        if (!usable || held_ == R || !place(reading, age)) {
            status_ = UpdateStatus::refused;
            return;
        }
        size_t i = held_;
        for (; i > 0 && later(readings_[i - 1], reading); --i) {
            readings_[i] = readings_[i - 1];
        }
        readings_[i] = reading;
        ++held_;
        status_ = UpdateStatus::ok;
    }

    /** @brief Whether @p a was taken after @p b. */
    [[nodiscard]] static constexpr bool later(const Reading& a, const Reading& b) { return (a.step != b.step) ? a.step > b.step : a.at > b.at; }

    /** @brief Find the step @p age falls in, and where in it: false for one out of reach. */
    [[nodiscard]] constexpr bool place(Reading& reading, T age) const {
        if (!detail::period_usable(age)) {
            return false;
        }
        T left = age;
        for (size_t i = closed_ + 1; i > 0; --i) {
            const T dt = step(i - 1).dt;
            // an age that is reach() to rounding is still the oldest epoch
            if (left <= dt || (i == 1 && left - dt <= static_cast<T>(1e-3) * length_)) {
                reading.step = i - 1;
                reading.at = damp::max(dt - left, T{0});
                return true;
            }
            left -= dt;
        }
        return false;
    }

    /** @brief A reading on the navigator, now at its epoch. */
    constexpr void apply(const Reading& r) {
        const Vec3<T> y{r.y[0], r.y[1], r.y[2]};
        switch (r.sensor) {
            case Sensor::position:
                nav_.update_position(y, r.cov, r.gate, r.body);
                break;
            case Sensor::design_position:
                nav_.update_position(y, r.gate, r.body);
                break;
            case Sensor::velocity:
                nav_.update_velocity(y, r.cov, r.gate);
                break;
            case Sensor::heading:
                nav_.update_heading(r.y[0], Matrix<1, 1, T>{{r.cov(0, 0)}}, r.gate, r.body);
                break;
            case Sensor::orientation:
                nav_.update_orientation(Quaternion<T>{r.y[0], r.y[1], r.y[2], r.y[3]}, r.cov, r.gate);
                break;
        }
        if (nav_.last_status() != UpdateStatus::ok) {
            ++rejected_;
        }
    }
};

} // namespace damp
