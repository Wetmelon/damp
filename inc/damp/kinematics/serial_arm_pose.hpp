// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file serial_arm_pose.hpp
 * @brief Estimates a serial arm's joints from an IMU on each link, with an optional attitude filter on one link and sparse encoder, length, and position readings.
 *
 * The state is the arm's joint vector @f$ q \in \mathbb{R}^{N} @f$ on its DHChain, plus the
 * attitude of one chosen DH frame (an undercarriage, or the house above the swing). The link
 * orientations follow from q by forward kinematics, so they are not free
 * @f$ \mathrm{SO}(3) @f$ states that can drift apart.
 *
 * Opt-in, outside control.hpp. SerialArmPoseFilter is the runtime, design::serial_arm_pose its
 * design, and synthetic_arm_imus makes its readings for a SIL.
 *
 * @see "Human Joint Angle Estimation with Inertial Sensors and Validation with A Robot Arm" (El-Gohary & McNames, 2015), IEEE Trans. Biomed. Eng. 62(7)
 * @see "Quaternion kinematics for the error-state Kalman filter" (Solà, 2017)
 */

#include "damp/backend.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/convert.hpp"
#include "damp/detail/law.hpp"
#include "damp/detail/parts.hpp"
#include "damp/estimation/detail/estimate.hpp"
#include "damp/estimation/detail/joseph.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/eskf.hpp"              // IWYU pragma: export
#include "damp/estimation/innovation_gate.hpp"   // IWYU pragma: export
#include "damp/estimation/ins_mechanization.hpp" // IWYU pragma: export
#include "damp/estimation/sensor_fusion.hpp"     // IWYU pragma: export
#include "damp/estimation/update_status.hpp"     // IWYU pragma: export
#include "damp/kinematics/detail/shared.hpp"
#include "damp/kinematics/pose.hpp"       // IWYU pragma: export
#include "damp/kinematics/serial_arm.hpp" // IWYU pragma: export
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp::kinematics {

/**
 * @brief Selects which world components of a frame's position a reading gives.
 *
 * All three for a marker (mocap, IR), z_only() for a laser plane or another height.
 */
struct PositionAxes {
    bool x{true}; ///< Fuse x
    bool y{true}; ///< Fuse y
    bool z{true}; ///< Fuse z

    /** @brief Returns x, y, and z. */
    [[nodiscard]] static constexpr PositionAxes all() { return {true, true, true}; }
    /** @brief Returns the height alone. */
    [[nodiscard]] static constexpr PositionAxes z_only() { return {false, false, true}; }
    /** @brief Returns the horizontal position alone. */
    [[nodiscard]] static constexpr PositionAxes xy() { return {true, true, false}; }
};

} // namespace damp::kinematics

namespace damp::design {

/**
 * @struct ArmPoseNoise
 * @brief Sets how far an arm's joints move between readings, how well their start is known, and the noise of their readings.
 *
 * Each field is one standard deviation, an angle's in rad and a length's in the arm's length unit:
 * a revolute joint takes the angle fields, a prismatic one the length fields. A joint's angle between
 * readings is its neighbours' gyros integrated, so its uncertainty grows as a random walk:
 * @c angle_walk is that walk's deviation after one second, and the filter integrates it over each
 * tick's dt. A prismatic joint is not seen by the gyros at all, and @c length_walk is how far the
 * stroke may move in a second. A reading's deviation is that of one reading, with no sample-time
 * scaling.
 *
 * No length has a default, since the arm's unit is yours: an arm with a prismatic joint needs
 * @c length_walk and @c initial_length_std. A reading's deviation left out says that the arm has no
 * such reading: its update is refused unless the call gives the variance.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct ArmPoseNoise {
    using option_kind = kind::ArmPoseNoise;   ///< Its kind: design::serial_arm_pose's noise
    T angle_walk{static_cast<T>(0.05)};       ///< A revolute joint's random walk, 1σ after 1 s [rad/√s], ≥ 0
    T length_walk{};                          ///< A prismatic joint's, 1σ after 1 s [length/√s], > 0 on an arm that has one
    T initial_angle_std{static_cast<T>(0.2)}; ///< A revolute joint's start, 1σ [rad], ≥ 0
    T initial_length_std{};                   ///< A prismatic joint's start, 1σ [length], > 0 on an arm that has one
    T angle_std{};                            ///< An encoder's reading of a revolute joint, 1σ [rad]: update_joint's noise (left out: none)
    T length_std{};                           ///< A length sensor's reading of a prismatic joint, 1σ [length]: update_joint's noise (left out: none)
    T position_std{};                         ///< A position reading of a frame, 1σ per axis [length]: update_position's noise (left out: none)

    /** @brief Converts the noise to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr ArmPoseNoise<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief ArmPoseNoise{.angle_walk = w, .angle_std = s}: the scalar is the first field's, an integer's double. */
template<typename T = double, typename... Rest>
    requires(damp::is_arithmetic_v<T> && (damp::is_arithmetic_v<Rest> && ...))
ArmPoseNoise(T, Rest...) -> ArmPoseNoise<detail::literal_scalar_t<T>>;

/**
 * @struct LinkAttitude
 * @brief Runs an attitude filter on one link's IMU, for an arm whose base tilts or turns.
 *
 * Without it the chain's base frame is the world. With it, the filter runs an
 * ESKFOrientationFilter on the IMU of DH frame @c frame, and that frame's attitude places the
 * whole chain in the world.
 *
 * @tparam T Scalar type
 */
template<typename T = double>
struct LinkAttitude {
    using option_kind = kind::LinkAttitude;            ///< Its kind of design option
    size_t           frame{0};                         ///< DH frame that carries the attitude, 0 (the base) to N
    AttitudeNoise<T> noise{};                          ///< The IMU's noise, as `eskf_imu` takes it (required: `.gyro_density` and `.accel_std` have no default)
    T                accel_gate{static_cast<T>(0.15)}; ///< Skip the accelerometer when | |a|/g − 1 | is past this, ≥ 0 (0: never skip)
    NavFrame         nav{NavFrame::ENU};               ///< The world's axes, for gravity (default ENU, z up, so `update_height` reads a height; the attitude filters alone default to NED)

    /** @brief Converts the option to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr LinkAttitude<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @struct LinkLevels
 * @brief Keeps an arm's joints from drifting by the accelerometer of each link's IMU, with no other sensor.
 *
 * Each accelerometer shows which way is up in its link, and the difference between two links is the
 * joint between them. The filter reads them on every tick. An accelerometer also feels the arm move, so
 * the filter takes out the motion that the gyros show, and a machine that swings or digs does not lean
 * its estimate.
 *
 * - A level says nothing about a turn around the vertical, such as an excavator's swing. The filter takes
 *   from each joint what its axis shows, and nothing where the axis is vertical: give that joint an
 *   encoder, and read it with `update_joint`.
 * - On a slope every link leans alike, and the lean drops out. The base's z has to point up, roughly: an
 *   arm mounted on a wall, or on a machine that rolls far over, needs a LinkAttitude too.
 * - It takes no stroke of a prismatic joint, and takes a stroke to move slowly.
 *
 * @code
 * constexpr auto kPose = design::serial_arm_pose(
 *     kArm.chain,
 *     design::ArmPoseNoise{.angle_walk = 0.01, .initial_angle_std = 0.5},
 *     design::LinkLevels{.angle_std = 0.1}
 * );
 * @endcode
 *
 * With `.angle_walk` it sets how fast a joint follows its levels: in about
 * `.angle_std` · √Ts / `.angle_walk` seconds, 0.6 s for the numbers above at 250 Hz. A slower
 * filter averages more noise, and a gyro's bias then turns a joint by more, by the bias times that time.
 *
 * @tparam M Number of positions: the arm's joints and one more, or 0 for none
 * @tparam T Scalar type
 */
template<size_t M = 0, typename T = double>
struct LinkLevels {
    using option_kind = kind::LinkLevels; ///< Its kind of design option
    T                       angle_std{};  ///< One tick's level of one joint, 1σ [rad], > 0 (required): the accelerometers' noise over g, and the noise of the motion taken out, which the gyros' noise over Ts makes several times larger
    damp::array<Vec3<T>, M> position{};   ///< Where each IMU sits in its link's DH frame [length], base first. Left out: at the frame's origin, which is the link's far end

    /** @brief Converts the option to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr LinkLevels<M, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief LinkLevels{.angle_std = s}: every IMU at its frame's origin. */
template<typename T>
    requires(damp::is_arithmetic_v<T>)
LinkLevels(T) -> LinkLevels<0, detail::literal_scalar_t<T>>;
/** @brief LinkLevels{.angle_std = s, .position = positions}: the count from the array. */
template<typename T, size_t M, typename U>
    requires(damp::is_arithmetic_v<T>)
LinkLevels(T, damp::array<Vec3<U>, M>) -> LinkLevels<M, U>;

/**
 * @struct IMUMounts
 * @brief Gives each IMU's orientation in its link's DH frame, for IMUs that are not aligned with it.
 *
 * One quaternion per DH frame, base first, each turning the IMU's axes into the frame's. List them,
 * or set @c orientation entry by entry on an IMUMounts of N + 1, whose entries start at the
 * identity. Another count than the arm's N + 1 frames does not compile. Left out, every IMU is
 * aligned with its frame and the filter turns no reading. Where an IMU sits along its link matters only
 * to a LinkLevels, which takes the positions.
 *
 * @tparam M DH frames, the arm's joints and one more
 * @tparam T Scalar type
 */
template<size_t M, typename T = double>
struct IMUMounts {
    using option_kind = kind::IMUMounts;         ///< Its kind of design option
    damp::array<Quaternion<T>, M> orientation{}; ///< From the IMU's axes to its frame's, one per DH frame {0,…,N}

    /** @brief Converts the option to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr IMUMounts<M, U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/** @brief IMUMounts{q0, q1, …}: the count from the list, the scalar from its first entry. */
template<typename T, typename... Rest>
IMUMounts(Quaternion<T>, Rest...) -> IMUMounts<1 + sizeof...(Rest), T>;
/** @brief IMUMounts{orientations}: the count and the scalar from the array. */
template<size_t M, typename T>
IMUMounts(damp::array<Quaternion<T>, M>) -> IMUMounts<M, T>;

/** @brief Lists the options an arm-pose filter holds storage for, each switched on by its design; combine them with `|`. */
enum class ArmPoseParts : uint8_t {
    none = 0,           ///< The joints alone
    attitude = 1U << 0, ///< A LinkAttitude's attitude filter
    mounts = 1U << 1,   ///< The orientations of IMUMounts
    levels = 1U << 2,   ///< A LinkLevels' variance, and the gyros of the tick before
    places = 1U << 3,   ///< A LinkLevels' positions of the IMUs
};

} // namespace damp::design

namespace damp::detail {

/** @brief ArmPoseParts is a set of parts (detail/parts.hpp). */
template<>
inline constexpr bool is_parts<design::ArmPoseParts> = true;

/** @brief Which of an arm-pose filter's optional members an Off stands in for (Off, maybe). */
enum class ArmPoseSlot : uint8_t {
    attitude, ///< The attitude filter or its design (a design without a LinkAttitude)
    mounts,   ///< The IMUs' orientations (a design without IMUMounts)
    levels,   ///< The accelerometers as levels (a design without a LinkLevels)
    places,   ///< The IMUs' positions (a design whose LinkLevels gives none)
};

} // namespace damp::detail

namespace damp::design {

namespace detail {
using ::damp::detail::ArmPoseSlot;
} // namespace detail

using detail::operator|; // ArmPoseParts::attitude | ArmPoseParts::mounts, found beside ArmPoseParts

/**
 * @brief Holds a LinkAttitude's design: the attitude filter and the frame it runs on.
 * @tparam T Scalar type
 */
template<typename T = double>
struct LinkAttitudeResult {
    ESKFResult<6, 3, T> filter{};           ///< The attitude filter's design (eskf_imu)
    size_t              frame{0};           ///< DH frame it runs on
    T                   accel_gate{};       ///< Its accelerometer gate
    NavFrame            nav{NavFrame::ENU}; ///< The world's axes

    /** @brief Converts the design to another scalar type. */
    template<typename U>
    [[nodiscard]] constexpr LinkAttitudeResult<U> as() const {
        return detail::convert<T, U>(*this);
    }
};

/**
 * @brief Holds an arm-pose filter's design: the chain, the joints' noise and start, and what its options gave.
 * @tparam N      Number of joints
 * @tparam T      Scalar type
 * @tparam kParts The options it was given
 */
template<size_t N, typename T = double, ArmPoseParts kParts = ArmPoseParts::none>
struct [[nodiscard]] SerialArmPoseResult {
    using Attitude = detail::maybe<detail::has(kParts, ArmPoseParts::attitude), LinkAttitudeResult<T>, detail::ArmPoseSlot::attitude>;       ///< The attitude filter's design, or nothing
    using Mounts = detail::maybe<detail::has(kParts, ArmPoseParts::mounts), damp::array<Quaternion<T>, N + 1>, detail::ArmPoseSlot::mounts>; ///< The IMUs' orientations, or nothing
    using Levels = detail::maybe<detail::has(kParts, ArmPoseParts::levels), T, detail::ArmPoseSlot::levels>;                                 ///< The variance of a level, or nothing
    using Places = detail::maybe<detail::has(kParts, ArmPoseParts::places), damp::array<Vec3<T>, N + 1>, detail::ArmPoseSlot::places>;       ///< The IMUs' positions, or nothing

    kinematics::DHChain<N, T> chain{};      ///< The arm
    ColVec<N, T>              Q{};          ///< Process-noise density on each joint's rate, the diagonal of Q, which each tick integrates over its dt
    ColVec<N, T>              P0{};         ///< Variance of each joint's start, the diagonal of P₀, which reset() returns to
    ColVec<N, T>              R_joint{};    ///< Variance of one encoder or length reading of each joint (0: none)
    T                         R_position{}; ///< Variance of one position reading, per axis (0: none)

    [[no_unique_address]] Attitude attitude{}; ///< The LinkAttitude's design: none without one
    [[no_unique_address]] Mounts   mounts{};   ///< Each IMU's orientation in its link's DH frame: none without IMUMounts
    [[no_unique_address]] Levels   R_level{};  ///< Variance of one tick's level of a joint: none without a LinkLevels
    [[no_unique_address]] Places   places{};   ///< Where each IMU sits in its link's DH frame: none without a LinkLevels that gives it

    bool         success{false};                          ///< status == DesignStatus::ok
    DesignStatus status{DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    /** @brief Returns true when the design succeeded. */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Converts the design to another scalar type. */
    template<typename U>
    constexpr SerialArmPoseResult<N, U, kParts> as() const {
        return detail::convert<T, U>(*this);
    }
};

namespace detail {

/** @brief The options design::serial_arm_pose takes: an attitude filter on one link, the accelerometers as levels, and how the IMUs are mounted. */
using serial_arm_pose_options = option_set<kind::LinkAttitude, kind::LinkLevels, kind::IMUMounts>;

/** @brief The kinds design::serial_arm_pose's noise takes: an ArmPoseNoise, by its type. */
using serial_arm_pose_spec = spec_set<kind::ArmPoseNoise>;

/** @brief Every deviation finite and ≥ 0, and the stroke's walk and start given where the arm has one. */
template<size_t N, typename T>
[[nodiscard]] constexpr bool arm_noise_valid(const ArmPoseNoise<T>& noise, const kinematics::DHChain<N, T>& chain) {
    bool ok = all_finite(ColVec<7, T>{noise.angle_walk, noise.length_walk, noise.initial_angle_std, noise.initial_length_std, noise.angle_std, noise.length_std, noise.position_std});
    ok = ok && noise.angle_walk >= T{0} && noise.length_walk >= T{0} && noise.initial_angle_std >= T{0} && noise.initial_length_std >= T{0};
    ok = ok && noise.angle_std >= T{0} && noise.length_std >= T{0} && noise.position_std >= T{0};
    for (const auto& joint : chain.joints) {
        ok = ok && (joint.type == kinematics::JointType::revolute || (noise.length_walk > T{0} && noise.initial_length_std > T{0}));
    }
    return ok;
}

/** @brief Every mount of an arm's IMUs is finite: their orientations, or their positions. */
template<typename V, size_t M>
[[nodiscard]] constexpr bool mounts_finite(const damp::array<V, M>& mounts) {
    bool ok = true;
    for (const auto& q : mounts) {
        ok = ok && all_finite(q);
    }
    return ok;
}

/** @brief The number of positions in a LinkLevels: 0 in any other option. */
template<typename Opt>
inline constexpr size_t level_positions = 0;
template<size_t M, typename T>
inline constexpr size_t level_positions<LinkLevels<M, T>> = M;

/** @brief Whether the LinkLevels among @p Opts, if any, gives a position for each of an arm's N + 1 frames, or none. */
template<size_t N, typename... Opts>
inline constexpr bool levels_fit = ((level_positions<Opts> == 0 || level_positions<Opts> == N + 1) && ...);

} // namespace detail

/**
 * @brief Designs a filter that estimates an arm's joints from an IMU on each link.
 *
 * Designs a filter that estimates an arm's joints from an inertial sensor on each link, for a machine without
 * joint encoders, such as an excavator.
 *
 * The filter's state is the arm's joint vector. The links' gyros give the joints' rates, and something
 * absolute takes out their drift: the same IMUs' accelerometers, with a `LinkLevels`, or an encoder, a
 * length sensor, or a position reading, as often as it comes. It runs as SerialArmPoseFilter, at any
 * rate: each tick takes its own dt. The filter holds the options the design is given and nothing for
 * those left out.
 *
 * @code
 * constexpr auto kPose = design::serial_arm_pose(
 *     kArm.chain,
 *     design::ArmPoseNoise{.angle_walk = 0.02, .angle_std = 0.005},
 *     design::LinkAttitude{.frame = 0, .noise = {.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3}}
 * );
 * static constinit kinematics::SerialArmPoseFilter filt{kPose.as<float>()};
 * @endcode
 *
 * @param chain The arm's geometry and joint limits, the chain of a design::serial_arm.
 * @param noise The joints' walk and start, and the readings' deviations.
 * @param opts The options, in any order, at most one of each kind.
 * @return The design, a @ref SerialArmPoseResult with the chain, the noise, and the options' designs.
 *
 * @par Errors
 * - `invalid_parameter`: a chain that is not valid(), a LinkAttitude on a frame past N or with a gate that is
 *   negative or not finite, or a mount or a position that is not finite.
 * - `bad_weights`: a deviation or a density that is negative or not finite, an arm with a prismatic joint and no
 *   `length_walk` or `initial_length_std`, a LinkAttitude with no `accel_std`, or a LinkLevels with no `angle_std`.
 *
 * @par Algorithm
 * Each joint is a random walk about its integrated gyro rate, so the process noise is a diagonal
 * density, the walks squared, and the start's covariance is diagonal too. A LinkAttitude's filter is
 * the one design::eskf_imu gives.
 *
 * @see "Human Joint Angle Estimation with Inertial Sensors and Validation with A Robot Arm" (El-Gohary & McNames, 2015), IEEE Trans. Biomed. Eng. 62(7)
 */
template<size_t N, typename T, typename Spec = detail::Unspelled, typename... Opts>
[[nodiscard]] constexpr auto serial_arm_pose(const kinematics::DHChain<N, T>& chain, const Spec& noise = Spec{}, const Opts&... opts) {
    detail::serial_arm_pose_options::check<Opts...>();
    constexpr ArmPoseParts kParts = detail::part_if(detail::option_count<kind::LinkAttitude, Opts...> > 0, ArmPoseParts::attitude)
                                  | detail::part_if(detail::option_count<kind::IMUMounts, Opts...> > 0, ArmPoseParts::mounts)
                                  | detail::part_if(detail::option_count<kind::LinkLevels, Opts...> > 0, ArmPoseParts::levels)
                                  | detail::part_if(((detail::level_positions<Opts> > 0) || ...), ArmPoseParts::places);
    static_assert(
        detail::levels_fit<N, Opts...>,
        "LinkLevels holds one position per DH frame, the arm's joints and one more, base first, or none: LinkLevels{.angle_std = ..., .position = ...}."
    );
    using Result = SerialArmPoseResult<N, T, kParts>;
    if constexpr (!detail::serial_arm_pose_spec::check<Spec>()) {
        return Result{};
    } else {
        const ArmPoseNoise<T> given = damp::as<T>(noise);
        if (!chain.valid()) {
            return detail::refused<Result>(DesignStatus::invalid_parameter);
        }
        if (!detail::arm_noise_valid(given, chain)) {
            return detail::refused<Result>(DesignStatus::bad_weights);
        }
        Result r{};
        r.chain = chain;
        for (size_t j = 0; j < N; ++j) {
            const bool revolute = chain.joints[j].type == kinematics::JointType::revolute;
            const T    walk = revolute ? given.angle_walk : given.length_walk;
            const T    start = revolute ? given.initial_angle_std : given.initial_length_std;
            const T    reading = revolute ? given.angle_std : given.length_std;
            r.Q[j] = walk * walk;
            r.P0[j] = start * start;
            r.R_joint[j] = reading * reading;
        }
        r.R_position = given.position_std * given.position_std;
        if constexpr (detail::has(kParts, ArmPoseParts::attitude)) {
            const LinkAttitude<T> link = damp::as<T>(detail::the<kind::LinkAttitude>(opts...));
            if (link.frame > N || !damp::finite_non_negative(link.accel_gate)) {
                return detail::refused<Result>(DesignStatus::invalid_parameter);
            }
            r.attitude = {.filter = eskf_imu(link.noise), .frame = link.frame, .accel_gate = link.accel_gate, .nav = link.nav};
            if (!r.attitude.filter.success) {
                return detail::refused<Result>(r.attitude.filter.status);
            }
        }
        if constexpr (detail::has(kParts, ArmPoseParts::mounts)) {
            const auto     mounts = damp::as<T>(detail::the<kind::IMUMounts>(opts...));
            constexpr bool kPerFrame = damp::is_same_v<damp::remove_cvref_t<decltype(mounts)>, IMUMounts<N + 1, T>>;
            static_assert(kPerFrame, "IMUMounts holds one orientation per DH frame, the arm's joints and one more, base first: IMUMounts{q0, ..., qN}.");
            if constexpr (kPerFrame) {
                r.mounts = mounts.orientation;
                if (!detail::mounts_finite(r.mounts)) {
                    return detail::refused<Result>(DesignStatus::invalid_parameter);
                }
            }
        }
        if constexpr (detail::has(kParts, ArmPoseParts::levels) && detail::levels_fit<N, Opts...>) {
            const auto levels = damp::as<T>(detail::the<kind::LinkLevels>(opts...));
            if (!damp::finite_positive(levels.angle_std)) {
                return detail::refused<Result>(DesignStatus::bad_weights);
            }
            r.R_level = levels.angle_std * levels.angle_std;
            if constexpr (detail::has(kParts, ArmPoseParts::places)) {
                r.places = levels.position;
                if (!detail::mounts_finite(r.places)) {
                    return detail::refused<Result>(DesignStatus::invalid_parameter);
                }
            }
        }
        return detail::set_status(r, DesignStatus::ok);
    }
}

} // namespace damp::design

namespace damp::kinematics {

namespace detail {

// The estimators' internals the filter calls.
using ::damp::detail::ArmPoseSlot;
using ::damp::detail::correct_estimate;
using ::damp::detail::factorable_covariance;
using ::damp::detail::has;
using ::damp::detail::InnovationFit;
using ::damp::detail::joseph_update;
using ::damp::detail::maybe;
using ::damp::detail::NoGate;
using ::damp::detail::period_usable;
using ::damp::detail::runnable_covariance;
using ::damp::detail::unfilled;

/** @brief Every frame of @p f seen from a parent in which their base is turned by @p R0. */
template<size_t M, typename T>
constexpr void turn_base(damp::array<Pose<T>, M>& f, const Quaternion<T>& R0) {
    const Pose<T> base{.orientation = R0, .translation = {}};
    for (auto& frame : f) {
        frame = base * frame;
    }
}

/** @brief The attitude filter of a design with a LinkAttitude, and the DH frame it runs on. */
template<typename T>
struct LinkAttitudeFilter {
    ESKFOrientationFilter<T, 3> filter{};           ///< The attitude filter
    size_t                      frame{0};           ///< DH frame it runs on
    NavFrame                    nav{NavFrame::ENU}; ///< The world's axes
    ColVec<6, T>                P0{};               ///< The diagonal of its starting covariance, which reset() returns to
};

/** @brief What a design with a LinkLevels holds between its ticks. */
template<size_t M, typename T>
struct LinkLevelState {
    T                       R{};         ///< Variance of one tick's level of a joint
    damp::array<Vec3<T>, M> rates{};     ///< Each link's rate at the last tick, in its DH frame [rad/s]
    bool                    seen{false}; ///< There was a last tick since the start
};

} // namespace detail

/**
 * @brief Returns the world poses of an arm's DH frames {0,…,N}, the chain's origin at the world's and its base turned by R0.
 * @param arm The arm
 * @param q   Joint values
 * @param R0  Base orientation, body → world
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::array<Pose<T>, N + 1> arm_frames_world(
    const SerialArm<N, T>&   arm,
    const damp::array<T, N>& q,
    const Quaternion<T>&     R0 = Quaternion<T>::identity()
) {
    auto f = arm.frames(q);
    detail::turn_base(f, R0);
    return f;
}

/**
 * @brief Runs an arm's pose filter: joint values from the relative gyro rates of the links, corrected by the readings the arm has.
 *
 * Each tick, step(imus, dt) or predict(imus, dt), which is the same without the return:
 *
 * 1. With a LinkAttitude, the attitude ESKF of its frame takes that link's gyro and, unless the
 *    gate skips it, its accelerometer.
 * 2. Each revolute joint's rate is its two links' relative rate about its axis. The axis is z in
 *    the parent's frame and, whatever q is, (0, sin α, cos α) in the child's, so
 *    @f[
 *      \dot q_j = \sin\alpha_j\,\omega^{y}_{j+1} + \cos\alpha_j\,\omega^{z}_{j+1} - \omega^{z}_{j},
 *    @f]
 *    with the gyros as they read: a z bias the two share cancels where their axes are parallel
 *    (α = 0). A prismatic joint's rate is 0, since no gyro sees a stroke.
 * 3. q integrates the rates, wrapped or clamped into the joints' limits, and P grows by Q_c dt.
 * 4. With a LinkLevels, each link's accelerometer is compared with what it would read on an arm at q̂
 *    that moves as the gyros say. With a the one and f the other, both turned into the world, the link is
 *    off by the small rotation a × f/g², but for a turn around the vertical, which a level does not show.
 *    The difference of two links along the axis n of the joint between them corrects that joint,
 *    @f[
 *      n \cdot \frac{a_{j+1} \times f_{j+1} - a_j \times f_j}{g^2}
 *        = \big(1 - (n \cdot \hat g)^2\big)\,\delta q_j + v ,
 *    @f]
 *    which fades out by itself as the axis comes near the vertical. The cross product and not an angle:
 *    f differentiates the gyros and is noisy, and the average of an angle of noisy vectors is off, while the
 *    product is linear in each. The motion in f comes from the gyros alone and never from q̂'s own
 *    changes, which hold the corrections.
 *
 * The gyros alone drift, so the pose needs absolute readings: a LinkLevels, or, as often as they come,
 * update_joint (an encoder, a length sensor), update_position, and update_height. Each is a
 * Joseph-form Kalman update. The attitude's uncertainty is not in P: a position reading corrects
 * the joints and takes the attitude as known.
 *
 * nis() reads the normalized innovation squared of the last reading, and log_likelihood() its Gaussian
 * log-likelihood. An update given an InnovationGate last, `filt.update_joint(0, y, {.max_nis = 6.63F})`,
 * rejects a reading whose NIS passes the threshold: the joints and P stay, and last_status() is
 * rejected. A position is taken or rejected whole, on the NIS of all its components. An attitude that
 * is off by more than the position's noise shows in that NIS, since P does not hold it.
 *
 * Its surface is the other estimators': valid() is false for a failed design (which does not
 * compile where the filter is constant-evaluated), a default-constructed filter, or one built with
 * joints that are not finite, and an invalid filter changes nothing. set_state(q), reset(q0), and
 * reset(q0, P0) return false, with nothing changed, for joints that are not finite or a covariance
 * that is not one (the attitude filter's too). last_status() is what the last predict or update did:
 * refused, with the joints, P, and the attitude as they were, for a gyro, a dt, or a reading that is
 * not finite, a reading whose noise neither the design nor the call gives, or a gate whose threshold
 * is not finite and positive. An accelerometer that
 * is not finite is refused alone: the gyros still carry the tick.
 *
 * @code
 * const auto& q = filt.step(imus, dt);   // one IMUSample per DH frame, base first
 * filt.update_joint(0, swing_encoder);
 * const auto bucket = filt.tip();        // in the world
 * @endcode
 *
 * @tparam N      Number of joints
 * @tparam T      Scalar type (default float for embedded)
 * @tparam kParts The options its design was given, deduced from it: without a LinkAttitude or
 *                the others the filter holds nothing for it and runs nothing of it
 *
 * @see design::serial_arm_pose
 */
template<size_t N, typename T = float, design::ArmPoseParts kParts = design::ArmPoseParts::none>
class SerialArmPoseFilter {
    static constexpr bool kAttitude = detail::has(kParts, design::ArmPoseParts::attitude); ///< It runs an attitude filter on one link
    static constexpr bool kMounts = detail::has(kParts, design::ArmPoseParts::mounts);     ///< It turns each IMU's readings into its link's axes
    static constexpr bool kLevels = detail::has(kParts, design::ArmPoseParts::levels);     ///< It reads the links' accelerometers as levels
    static constexpr bool kPlaces = detail::has(kParts, design::ArmPoseParts::places);     ///< Its IMUs sit elsewhere than at their frames' origins

public:
    using Joints = damp::array<T, N>;                 ///< One value per joint: rad, or length on a prismatic joint
    using Frames = damp::array<Pose<T>, N + 1>;       ///< One pose per DH frame {0,…,N}
    using Mounts = damp::array<Quaternion<T>, N + 1>; ///< Each IMU's orientation in its link's DH frame
    using Imus = damp::array<IMUSample<T>, N + 1>;    ///< One sample per DH frame {0,…,N}
    using Covariance = Matrix<N, N, T>;               ///< Joint covariance

    // ---- constructors -------------------------------------------------------------------

    /** @brief Constructs a filter with no design, which is not valid() until it is assigned one. */
    constexpr SerialArmPoseFilter() = default;

    /**
     * @brief Constructs the filter from its design, in any scalar.
     *
     * Non-explicit so design-is-deploy copy-init works. A failed design does not compile where
     * the filter is constant-evaluated; at run time the filter is not valid().
     *
     * @param result design::serial_arm_pose
     * @param q0     Initial joint values
     */
    template<typename U>
    constexpr SerialArmPoseFilter( // NOLINT(google-explicit-constructor): assign-from-design
        const design::SerialArmPoseResult<N, U, kParts>& result, const Joints& q0 = {}
    )
        : arm_(design::serial_arm(damp::as<T>(result.chain))),
          q_(q0),
          P_(diag(damp::as<T>(result.P0))),
          Qc_(damp::as<T>(result.Q)),
          R_joint_(damp::as<T>(result.R_joint)),
          R_position_(static_cast<T>(result.R_position)),
          q0_(q0),
          P0_(damp::as<T>(result.P0)),
          design_valid_(detail::design_runs(result.success, result.status) && arm_.valid() && detail::all_finite(Qc_)),
          start_valid_(detail::all_finite(q0) && detail::runnable_covariance(P_)) {
        if constexpr (kAttitude) {
            attitude_ = {.filter = ESKFOrientationFilter<T, 3>(result.attitude.filter), .frame = result.attitude.frame, .nav = result.attitude.nav};
            for (size_t i = 0; i < 6; ++i) {
                attitude_.P0[i] = static_cast<T>(result.attitude.filter.P0(i, i));
            }
            design_valid_ = attitude_.filter.set_accel_gate(static_cast<T>(result.attitude.accel_gate)) && attitude_.frame <= N && design_valid_;
        }
        if constexpr (kMounts) {
            design_valid_ = set_mounts(detail::member_as<U, T>(result.mounts)) && design_valid_;
        }
        if constexpr (kLevels) {
            levels_.R = static_cast<T>(result.R_level);
            design_valid_ = damp::finite_positive(levels_.R) && design_valid_;
        }
        if constexpr (kPlaces) {
            places_ = detail::member_as<U, T>(result.places);
            design_valid_ = design::detail::mounts_finite(places_) && design_valid_;
        }
        for (size_t j = 0; j < N; ++j) {
            const auto [s, c] = damp::sincos(arm_.chain().joints[j].alpha);
            axis_y_[j] = s;
            axis_z_[j] = c;
        }
        hold_limits(q_);
    }

    /** @brief Constructs the same filter in another scalar, with its state and last status. */
    template<typename U>
    constexpr explicit SerialArmPoseFilter(const SerialArmPoseFilter<N, U, kParts>& other)
        : arm_(design::serial_arm(damp::as<T>(other.arm_.chain()))),
          q_(detail::member_as<U, T>(other.q_)),
          qdot_(detail::member_as<U, T>(other.qdot_)),
          P_(damp::as<T>(other.P_)),
          Qc_(damp::as<T>(other.Qc_)),
          R_joint_(damp::as<T>(other.R_joint_)),
          R_position_(static_cast<T>(other.R_position_)),
          q0_(detail::member_as<U, T>(other.q0_)),
          P0_(damp::as<T>(other.P0_)),
          axis_y_(detail::member_as<U, T>(other.axis_y_)),
          axis_z_(detail::member_as<U, T>(other.axis_z_)),
          mounts_(detail::member_as<U, T>(other.mounts_)),
          places_(detail::member_as<U, T>(other.places_)),
          fit_{static_cast<T>(other.fit_.nis), static_cast<T>(other.fit_.inv_spread), static_cast<T>(other.fit_.entries)},
          last_status_(other.last_status_),
          design_valid_(other.design_valid_),
          start_valid_(other.start_valid_) {
        if constexpr (kAttitude) {
            attitude_ = {.filter = ESKFOrientationFilter<T, 3>(other.attitude_.filter), .frame = other.attitude_.frame, .nav = other.attitude_.nav, .P0 = damp::as<T>(other.attitude_.P0)};
        }
        if constexpr (kLevels) {
            levels_ = {.R = static_cast<T>(other.levels_.R), .rates = detail::member_as<U, T>(other.levels_.rates), .seen = other.levels_.seen};
        }
    }

    /** @brief Converts the filter to scalar type U, with its state. */
    template<typename U>
    [[nodiscard]] constexpr SerialArmPoseFilter<N, U, kParts> as() const {
        return SerialArmPoseFilter<N, U, kParts>(*this);
    }

    // ---- status and state ---------------------------------------------------------------

    /** @brief Returns true when the filter was built from a successful design, its start is finite, and its attitude filter, where the design has one, is valid(). */
    [[nodiscard]] constexpr bool valid() const {
        if constexpr (kAttitude) {
            return design_valid_ && start_valid_ && attitude_.filter.valid();
        } else {
            return design_valid_ && start_valid_;
        }
    }
    /** @brief Returns what the last predict or update did: taken, refused (a reading that is not finite or has no noise, or a filter that is not valid()), or rejected by its gate. */
    constexpr UpdateStatus last_status() const { return last_status_; }
    /**
     * @brief Returns the normalized innovation squared νᵀ·S⁻¹·ν of the last joint or position reading taken or rejected: 0 before any.
     *
     * A position's is the sum over its components, each against the estimate the one before left, which
     * is the whole reading's νᵀ·S⁻¹·ν where the arm is linear over the correction.
     */
    [[nodiscard]] constexpr T nis() const { return fit_.nis; }
    /** @brief Returns the Gaussian log-likelihood of the last joint or position reading taken or rejected, −½(NIS + log det S + n·log 2π) for its n components: 0 before any. */
    [[nodiscard]] constexpr T log_likelihood() const { return fit_.log_likelihood(); }

    /** @brief Returns the arm. */
    [[nodiscard]] constexpr const SerialArm<N, T>& arm() const { return arm_; }
    /** @brief Returns the joint estimate q̂. */
    [[nodiscard]] constexpr const Joints& state() const { return q_; }
    /** @brief Returns the last tick's joint rates, 0 on a prismatic joint. */
    [[nodiscard]] constexpr const Joints& joint_rates() const { return qdot_; }
    /** @brief Returns the joint covariance P. */
    [[nodiscard]] constexpr const Covariance& covariance() const { return P_; }
    // ---- the IMUs and the attitude ------------------------------------------------------

    /** @brief Returns each IMU's orientation in its link's DH frame. */
    [[nodiscard]] constexpr const Mounts& mounts() const
        requires(kMounts)
    {
        return mounts_;
    }
    /** @brief Returns the index of the DH frame that carries the attitude. */
    [[nodiscard]] constexpr size_t attitude_frame() const
        requires(kAttitude)
    {
        return attitude_.frame;
    }
    /** @brief Returns the attitude filter. */
    [[nodiscard]] constexpr const ESKFOrientationFilter<T, 3>& attitude() const
        requires(kAttitude)
    {
        return attitude_.filter;
    }
    /** @brief Returns the attitude filter, to seed its orientation and bias. */
    [[nodiscard]] constexpr ESKFOrientationFilter<T, 3>& attitude()
        requires(kAttitude)
    {
        return attitude_.filter;
    }

    // ---- the pose -----------------------------------------------------------------------

    /**
     * @brief Returns the world poses of the DH frames {0,…,N}.
     *
     * The chain's origin is the world's. Without an attitude its base is the world's axes; with
     * one on frame k, the base is turned by @f$ R_{\mathrm{att}}\,(R^{0}_{k})^{\top} @f$, so that
     * frame k has the attitude filter's orientation.
     */
    [[nodiscard]] constexpr Frames frames_world() const { return frames_world(q_); }

    /** @brief Returns the world pose of the last frame, the tool. */
    [[nodiscard]] constexpr Pose<T> tip() const { return frames_world()[N]; }

    // ---- restarting ---------------------------------------------------------------------

    /**
     * @brief Overwrites the joint estimate, held to the limits, and keeps P.
     * @param q Joint values
     * @return True when it is in force. False, with nothing changed, for a value that is not finite.
     */
    [[nodiscard]] constexpr bool set_state(const Joints& q) {
        if (!detail::all_finite(q)) {
            return false;
        }
        q_ = q;
        hold_limits(q_);
        return true;
    }

    /** @brief Sets the IMUs' orientations: false, with nothing changed, for one that is not finite. */
    [[nodiscard]] constexpr bool set_mounts(const Mounts& mounts)
        requires(kMounts)
    {
        if (!design::detail::mounts_finite(mounts)) {
            return false;
        }
        mounts_ = mounts;
        return true;
    }

    /**
     * @brief Returns the filter to its start: the joints it was built with, the design's covariance, and the
     *        attitude at the identity with no bias. The noise and the mounts stay.
     */
    constexpr void reset() {
        start_valid_ = usable_start(q0_, diag(P0_));
        restart(q0_, diag(P0_));
        if constexpr (kAttitude) {
            start_valid_ = attitude_.filter.reset(Quaternion<T>::identity(), Vec3<T>{}, diag(attitude_.P0)) && start_valid_;
        }
    }

    /**
     * @brief Restarts from joint values, with the covariance `reset()` returns to, and the attitude at the identity with no bias.
     *
     * What is forgotten and what is kept are as in `reset(q0, P0)`.
     *
     * @param q0 Joint values
     * @return True when the filter restarted. False, with nothing changed, for a value that is not finite.
     */
    [[nodiscard]] constexpr bool reset(const Joints& q0) {
        if constexpr (kAttitude) {
            return reset(q0, diag(P0_), diag(attitude_.P0));
        } else {
            return reset(q0, diag(P0_));
        }
    }

    /**
     * @brief Restarts from joint values and their covariance, the rates zeroed and the last status forgotten.
     *
     * The noise and the mounts stay, and so does the start that `reset()` returns to. A filter that was not
     * valid() for the joints it was built with is valid after it.
     *
     * @param q0 Joint values
     * @param P0 Joint covariance, positive semidefinite; it may be singular
     * @return True when the filter restarted. False, with nothing changed, for a joint value that is not finite,
     *         and for a P0 that is not symmetric, positive semidefinite, and finite.
     */
    [[nodiscard]] constexpr bool reset(const Joints& q0, const Covariance& P0)
        requires(!kAttitude)
    {
        if (!usable_start(q0, P0)) {
            return false;
        }
        restart(q0, P0);
        start_valid_ = true;
        return true;
    }

    /**
     * @brief Restarts the joints as without an attitude, and the attitude filter from the identity and no bias.
     * @param q0     Joint values
     * @param P0     Joint covariance
     * @param P0_att The attitude filter's error covariance
     * @return True when the filter restarted. False, with nothing changed, for a joint value that is not finite,
     *         and for a P0 or a P0_att that is not symmetric, positive semidefinite, and finite.
     */
    [[nodiscard]] constexpr bool reset(const Joints& q0, const Covariance& P0, const Matrix<6, 6, T>& P0_att)
        requires(kAttitude)
    {
        if (!usable_start(q0, P0) || !detail::factorable_covariance(P0_att)
            || !attitude_.filter.reset(Quaternion<T>::identity(), Vec3<T>{}, P0_att)) {
            return false;
        }
        restart(q0, P0);
        start_valid_ = true;
        return true;
    }

    // ---- the tick -----------------------------------------------------------------------

    /**
     * @brief Runs one period of the IMUs: the attitude filter's tick, the joints' rates integrated over dt, and the links' levels.
     * @param imus One sample per DH frame, base first, each in its IMU's own axes
     * @param dt   Time since the last tick [s]; one that is not finite or is negative is refused (last_status())
     */
    constexpr void predict(const Imus& imus, T dt) {
        bool usable = valid() && detail::period_usable(dt);
        for (const auto& imu : imus) {
            usable = usable && detail::all_finite(imu.gyro);
        }
        record(usable);
        if (!usable) {
            return;
        }
        if constexpr (kAttitude) {
            const size_t k = attitude_.frame;
            attitude_.filter.step(in_link(k, imus[k].accel), in_link(k, imus[k].gyro), dt, gravity_nav<T>(attitude_.nav));
            record(detail::all_finite(imus[k].accel) && attitude_.filter.last_status() == UpdateStatus::ok);
        }
        Vec3<T> parent = in_link(0, imus[0].gyro);
        for (size_t j = 0; j < N; ++j) {
            const Vec3<T> child = in_link(j + 1, imus[j + 1].gyro);
            const bool    revolute = arm_.chain().joints[j].type == JointType::revolute;
            qdot_[j] = revolute ? ((axis_y_[j] * child[1]) + (axis_z_[j] * child[2]) - parent[2]) : T{0};
            q_[j] += qdot_[j] * dt;
            P_(j, j) += Qc_[j] * dt;
            parent = child;
        }
        hold_limits(q_);
        if constexpr (kLevels) {
            record(level_joints(imus, dt) && last_status_ == UpdateStatus::ok);
        }
    }

    /** @brief Runs one tick, predict(imus, dt), and returns the joint estimate q̂. */
    constexpr const Joints& step(const Imus& imus, T dt) {
        predict(imus, dt);
        return q_;
    }

    // ---- readings -----------------------------------------------------------------------

    /**
     * @brief Corrects with a joint's own reading: an encoder's angle or a length sensor's stroke.
     *
     * A revolute joint whose range is exactly one turn (DHJoint's default) is continuous(): its
     * innovation wraps to [−π, π) and its estimate into its range. Every other joint, a
     * multi-turn one included, takes the plain difference and is held to its limits.
     *
     * @param j     Joint index, below N
     * @param y     The reading, in the joint's coordinate
     * @param R_var Its variance (the default: the design's angle_std² or length_std²; refused without either)
     */
    constexpr void update_joint(size_t j, T y, const damp::optional<T>& R_var = damp::nullopt) {
        correct_joint(j, y, R_var, detail::NoGate{});
    }

    /**
     * @brief Corrects with a joint's own reading unless its NIS passes the gate's threshold, with the design's variance.
     * @param j    Joint index, below N
     * @param y    The reading, in the joint's coordinate
     * @param gate The largest NIS taken, a χ² quantile for 1 degree of freedom: `{.max_nis = 6.63F}` rejects 1 % of good readings.
     */
    constexpr void update_joint(size_t j, T y, const design::InnovationGate<T>& gate) {
        correct_joint(j, y, damp::nullopt, gate);
    }

    /**
     * @brief Corrects with a joint's own reading that has a variance of its own, unless its NIS passes the gate's threshold.
     * @param j     Joint index, below N
     * @param y     The reading, in the joint's coordinate
     * @param R_var Its variance (`nullopt`: the design's)
     * @param gate  The largest NIS taken, a χ² quantile for 1 degree of freedom
     */
    constexpr void update_joint(size_t j, T y, const damp::optional<T>& R_var, const design::InnovationGate<T>& gate) {
        correct_joint(j, y, R_var, gate);
    }

    /**
     * @brief Corrects with the world position of a DH frame's origin: a marker, GPS, or a laser plane.
     *
     * The selected components are fused one after the other, each a scalar update linearized at
     * the estimate the one before left, with the same variance and independent noise. With the
     * attitude on frame k the base turns with the joints below k, so joint j's column of the
     * Jacobian is, in the world with its origin at the chain's,
     * @f[
     *   \frac{\partial p_f}{\partial q_j} =
     *   \begin{cases}
     *     [j < f]\, z_j \times (p_f - p_j) - [j < k]\, z_j \times p_f & \text{revolute} \\
     *     [j < f]\, z_j & \text{prismatic.}
     *   \end{cases}
     * @f]
     *
     * @param frame DH frame, 0 to N (N: the tool)
     * @param p     Its measured world position; a component @p axes leaves out is not read
     * @param axes  Which components the reading gives
     * @param R_var Variance per component (the default: the design's position_std²; refused without either)
     */
    constexpr void update_position(
        size_t                   frame,
        const Vec3<T>&           p,
        PositionAxes             axes = PositionAxes::all(),
        const damp::optional<T>& R_var = damp::nullopt
    ) {
        correct_position(frame, p, axes, R_var, detail::NoGate{});
    }

    /**
     * @brief Corrects with the world position of a DH frame's origin unless its NIS passes the gate's threshold, with the design's variance.
     * @param frame DH frame, 0 to N (N: the tool)
     * @param p     Its measured world position
     * @param gate  The largest NIS taken, a χ² quantile for 3 degrees of freedom: `{.max_nis = 11.34F}` rejects 1 % of good readings.
     */
    constexpr void update_position(size_t frame, const Vec3<T>& p, const design::InnovationGate<T>& gate) {
        correct_position(frame, p, PositionAxes::all(), damp::nullopt, gate);
    }

    /**
     * @brief Corrects with some components of a DH frame's position unless their NIS passes the gate's threshold.
     *
     * The reading is taken or rejected whole: a component that is off takes the others with it.
     *
     * @param frame DH frame, 0 to N (N: the tool)
     * @param p     Its measured world position; a component @p axes leaves out is not read
     * @param axes  Which components the reading gives
     * @param gate  The largest NIS taken, a χ² quantile for as many degrees of freedom as @p axes gives components: 6.63, 9.21, and 11.34 reject 1 % of good readings of 1, 2, and 3.
     */
    constexpr void update_position(size_t frame, const Vec3<T>& p, PositionAxes axes, const design::InnovationGate<T>& gate) {
        correct_position(frame, p, axes, damp::nullopt, gate);
    }

    /**
     * @brief Corrects with some components of a DH frame's position, with a variance of their own, unless their NIS passes the gate's threshold.
     * @param frame DH frame, 0 to N (N: the tool)
     * @param p     Its measured world position; a component @p axes leaves out is not read
     * @param axes  Which components the reading gives
     * @param R_var Variance per component (`nullopt`: the design's)
     * @param gate  The largest NIS taken, a χ² quantile for as many degrees of freedom as @p axes gives components
     */
    constexpr void update_position(size_t frame, const Vec3<T>& p, PositionAxes axes, const damp::optional<T>& R_var, const design::InnovationGate<T>& gate) {
        correct_position(frame, p, axes, R_var, gate);
    }

    /** @brief Corrects with the world height of a DH frame's origin: update_position with PositionAxes::z_only(). */
    constexpr void update_height(size_t frame, T z, const damp::optional<T>& R_var = damp::nullopt) {
        update_position(frame, Vec3<T>{T{0}, T{0}, z}, PositionAxes::z_only(), R_var);
    }

    /** @brief Corrects with the world height of a DH frame's origin unless its NIS passes the gate's threshold, a χ² quantile for 1 degree of freedom. */
    constexpr void update_height(size_t frame, T z, const design::InnovationGate<T>& gate) {
        update_position(frame, Vec3<T>{T{0}, T{0}, z}, PositionAxes::z_only(), gate);
    }

    /** @brief Corrects with the world height of a DH frame's origin, with a variance of its own, unless its NIS passes the gate's threshold. */
    constexpr void update_height(size_t frame, T z, const damp::optional<T>& R_var, const design::InnovationGate<T>& gate) {
        update_position(frame, Vec3<T>{T{0}, T{0}, z}, PositionAxes::z_only(), R_var, gate);
    }

private:
    template<size_t, typename, design::ArmPoseParts>
    friend class SerialArmPoseFilter;

    constexpr void record(bool taken) { last_status_ = taken ? UpdateStatus::ok : UpdateStatus::refused; }

    /** @brief A reading @p v of frame @p i's IMU in the frame's axes: turned by its mount where the design has mounts. */
    [[nodiscard]] constexpr Vec3<T> in_link(size_t i, const Vec3<T>& v) const {
        if constexpr (kMounts) {
            return mounts_[i].rotate(v);
        } else {
            static_cast<void>(i);
            return v;
        }
    }

    /** @brief Whether the joints can start from @p q0 and @p P0: finite, and a covariance. */
    [[nodiscard]] static constexpr bool usable_start(const Joints& q0, const Covariance& P0) {
        return detail::all_finite(q0) && detail::factorable_covariance(P0);
    }

    /** @brief The joints' half of a reset. */
    constexpr void restart(const Joints& q0, const Covariance& P0) {
        q_ = q0;
        qdot_ = {};
        P_ = P0;
        fit_ = {};
        last_status_ = UpdateStatus::ok;
        hold_limits(q_);
        if constexpr (kLevels) {
            levels_.seen = false;
        }
    }

    /**
     * @brief Corrects each revolute joint by the levels of its two links (step 4 of the tick): false where an accelerometer is not finite, whose joints are left out
     *
     * The first tick after a start has no rates to differentiate, and only keeps its own.
     */
    constexpr bool level_joints(const Imus& imus, T dt) {
        damp::array<Vec3<T>, N + 1> change{}; // each link's angular acceleration, in its frame
        for (size_t i = 0; i <= N; ++i) {
            const Vec3<T> rate = in_link(i, imus[i].gyro);
            change[i] = (dt > T{0}) ? (rate - levels_.rates[i]) * (T{1} / dt) : Vec3<T>{};
            levels_.rates[i] = rate;
        }
        const bool seen = levels_.seen;
        levels_.seen = true;
        if (!seen || !(dt > T{0})) {
            return true;
        }
        return detail::correct_estimate(q_, [this, &imus, &change](Joints& q) {
            Vec3<T> up = gravity_nav<T>(NavFrame::ENU);
            if constexpr (kAttitude) {
                up = gravity_nav<T>(attitude_.nav);
            }
            up = up * T{-1}; // what an accelerometer at rest reads
            const T                     g2 = up.dot(up);
            const Joints                at = q;
            const Frames                f = frames_world(q);
            Vec3<T>                     origin{}; // the acceleration of this link's frame
            damp::array<Vec3<T>, N + 1> off{};    // each link's error, as a rotation in the world
            damp::array<bool, N + 1>    read{};
            bool                        all_read = true;
            for (size_t i = 0; i <= N; ++i) {
                const Vec3<T> w = f[i].orientation.rotate(levels_.rates[i]);
                const Vec3<T> dw = f[i].orientation.rotate(change[i]);
                const auto    about = [&w, &dw](const Vec3<T>& r) { return dw.cross(r) + w.cross(w.cross(r)); };
                if (i > 0) {
                    origin = origin + about(f[i].translation - f[i - 1].translation);
                }
                Vec3<T> felt = up + origin;
                if constexpr (kPlaces) {
                    felt = felt + about(f[i].orientation.rotate(places_[i]));
                }
                read[i] = detail::all_finite(imus[i].accel);
                all_read = all_read && read[i];
                if (read[i]) {
                    off[i] = f[i].orientation.rotate(in_link(i, imus[i].accel)).cross(felt) * (T{1} / g2);
                }
            }
            for (size_t j = 0; j < N; ++j) {
                if (arm_.chain().joints[j].type != JointType::revolute || !read[j] || !read[j + 1]) {
                    continue;
                }
                const Vec3<T>   axis = f[j].orientation.rotate(Vec3<T>{T{0}, T{0}, T{1}});
                const T         vertical = axis.dot(up);
                Matrix<1, N, T> H{};
                H(0, j) = T{1} - (vertical * vertical / g2);
                // less what the joints before this one have already moved it by
                const T                  innovation = axis.dot(off[j + 1] - off[j]) - (H(0, j) * (q[j] - at[j]));
                detail::InnovationFit<T> fit{};
                all_read = fuse(q, P_, H, innovation, levels_.R, fit, detail::NoGate{}) == UpdateStatus::ok && all_read;
            }
            return all_read;
        });
    }

    /** @brief frames_world() at joint values @p q. */
    [[nodiscard]] constexpr Frames frames_world(const Joints& q) const {
        Frames f = arm_.frames(q);
        if constexpr (kAttitude) {
            detail::turn_base(f, Quaternion<T>((attitude_.filter.orientation() * f[attitude_.frame].orientation.conjugate()).normalized()));
        }
        return f;
    }

    /** @brief update_joint() behind @p gate, an InnovationGate or NoGate. */
    template<typename Gate>
    constexpr void correct_joint(size_t j, T y, const damp::optional<T>& R_var, const Gate& gate) {
        if (!valid() || j >= N || !damp::isfinite(y)) {
            record(false);
            return;
        }
        const T R = R_var.value_or(R_joint_[j]);
        if (!damp::finite_positive(R)) {
            record(false);
            return;
        }
        last_status_ = detail::correct_estimate(q_, [this, j, y, R, &gate](Joints& q) {
            const T         diff = y - q[j];
            Matrix<1, N, T> H{};
            H(0, j) = T{1};
            return fuse(q, P_, H, arm_.chain().joints[j].continuous() ? damp::wrap_pi(diff) : diff, R, fit_, gate);
        });
    }

    /**
     * @brief update_position() behind @p gate, an InnovationGate or NoGate
     *
     * The components are fused one after the other, so the whole reading's NIS is known once the last is in.
     * A gated reading is therefore fused on a copy of the joints and P, which replaces them when the NIS
     * passes; without a gate there is no copy.
     */
    template<typename Gate>
    constexpr void correct_position(size_t frame, const Vec3<T>& p, PositionAxes axes, const damp::optional<T>& R_var, const Gate& gate) {
        const T R = R_var.value_or(R_position_);
        bool    usable = valid() && frame <= N && (axes.x || axes.y || axes.z) && damp::finite_positive(R);
        usable = usable && (!axes.x || damp::isfinite(p[0])) && (!axes.y || damp::isfinite(p[1])) && (!axes.z || damp::isfinite(p[2]));
        if constexpr (damp::is_same_v<Gate, detail::NoGate>) {
            record(usable && fuse_position(q_, P_, frame, p, axes, R, fit_));
        } else {
            if (!usable || !damp::finite_positive(gate.max_nis)) {
                record(false);
                return;
            }
            Joints                   q = q_;
            Covariance               P = P_;
            detail::InnovationFit<T> fit{};
            if (!fuse_position(q, P, frame, p, axes, R, fit)) {
                record(false);
                return;
            }
            fit_ = fit;
            if (!damp::isfinite(fit.nis) || fit.nis > gate.max_nis) { // a NIS past the scalar's range is past any gate
                last_status_ = UpdateStatus::rejected;
                return;
            }
            q_ = q;
            P_ = P;
            record(true);
        }
    }

    /** @brief The components of a position that @p axes gives, fused into @p q and @p P one after the other, and the whole reading's @p fit: false where a component's S is not positive. */
    [[nodiscard]] constexpr bool fuse_position(Joints& q, Covariance& P, size_t frame, const Vec3<T>& p, PositionAxes axes, T R, detail::InnovationFit<T>& fit) const {
        const damp::array<bool, 3> read{axes.x, axes.y, axes.z};
        detail::InnovationFit<T>   whole{};
        for (size_t i = 0; i < 3; ++i) {
            if (!read[i]) {
                continue;
            }
            const T                  y = p[i];
            detail::InnovationFit<T> part{};
            const UpdateStatus       taken = detail::correct_estimate(q, [this, &P, &part, frame, i, y, R](Joints& qhat) {
                const Frames fw = frames_world(qhat);
                return fuse(qhat, P, position_row(fw, frame, i), y - fw[frame].translation[i], R, part, detail::NoGate{});
            });
            if (taken != UpdateStatus::ok) {
                return false;
            }
            whole.nis += part.nis;
            whole.inv_spread *= part.inv_spread;
            whole.entries += part.entries;
        }
        fit = whole;
        return true;
    }

    /** @brief Scalar Kalman update of @p q and @p P by an innovation through the row @p H, behind @p gate: nothing changed where S is not positive (refused) or the gate rejects it. */
    template<typename Gate>
    constexpr UpdateStatus fuse(Joints& q, Covariance& P, const Matrix<1, N, T>& H, T innovation, T R, detail::InnovationFit<T>& fit, const Gate& gate) const {
        Matrix<N, 1, T>    K{detail::unfilled};
        const UpdateStatus taken = detail::joseph_update(P, H, Matrix<1, 1, T>{{R}}, ColVec<1, T>{innovation}, K, fit, gate);
        if (taken != UpdateStatus::ok) {
            return taken;
        }
        for (size_t i = 0; i < N; ++i) {
            q[i] += K(i, 0) * innovation;
        }
        hold_limits(q);
        return UpdateStatus::ok;
    }

    /** @brief Component @p axis of ∂p_f/∂q (update_position), from the world frames @p fw. */
    constexpr Matrix<1, N, T> position_row(const Frames& fw, size_t frame, size_t axis) const {
        Matrix<1, N, T> H{};
        const Vec3<T>   pf = fw[frame].translation;
        size_t          pinned = 0; // the joints below the attitude's frame turn the base
        if constexpr (kAttitude) {
            pinned = attitude_.frame;
        }
        for (size_t j = 0; j < N; ++j) {
            const Vec3<T> z = fw[j].orientation.rotate(Vec3<T>{T{0}, T{0}, T{1}});
            if (arm_.chain().joints[j].type != JointType::revolute) {
                H(0, j) = (j < frame) ? z[axis] : T{0};
                continue;
            }
            if (j < frame) {
                const Vec3<T> pj = fw[j].translation;
                H(0, j) += z.cross(pf - pj)[axis];
            }
            if (j < pinned) {
                H(0, j) -= z.cross(pf)[axis];
            }
        }
        return H;
    }

    /** @brief Each joint into its range (DHJoint::hold): a continuous one wrapped, any other clamped. */
    constexpr void hold_limits(Joints& q) const {
        for (size_t j = 0; j < N; ++j) {
            q[j] = arm_.chain().joints[j].hold(q[j]);
        }
    }

    using HeldAttitude = detail::maybe<kAttitude, detail::LinkAttitudeFilter<T>, detail::ArmPoseSlot::attitude>; ///< The attitude filter, or nothing
    using HeldMounts = detail::maybe<kMounts, Mounts, detail::ArmPoseSlot::mounts>;                              ///< The mounts, or nothing
    using HeldLevels = detail::maybe<kLevels, detail::LinkLevelState<N + 1, T>, detail::ArmPoseSlot::levels>;    ///< The levels' variance and the last rates, or nothing
    using HeldPlaces = detail::maybe<kPlaces, damp::array<Vec3<T>, N + 1>, detail::ArmPoseSlot::places>;         ///< The IMUs' positions, or nothing

    SerialArm<N, T> arm_{};
    Joints          q_{};
    Joints          qdot_{};
    Covariance      P_{};
    ColVec<N, T>    Qc_{};         ///< The process noise's diagonal
    ColVec<N, T>    R_joint_{};    ///< Variance of each joint's own reading, 0 for none
    T               R_position_{}; ///< Variance of a position reading, 0 for none
    Joints          q0_{};         ///< The joints given at construction, which reset() returns to; not clamped, since a clamp may turn a NaN into a limit
    ColVec<N, T>    P0_{};         ///< The design's P₀, its diagonal
    Joints          axis_y_{};     ///< sin α: joint j's axis in its child's frame, y
    Joints          axis_z_{};     ///< cos α: and z

    [[no_unique_address]] HeldMounts   mounts_{};
    [[no_unique_address]] HeldPlaces   places_{};
    [[no_unique_address]] HeldLevels   levels_{};
    [[no_unique_address]] HeldAttitude attitude_{};

    detail::InnovationFit<T> fit_{};                         ///< The NIS and the spread of the last reading taken or rejected
    UpdateStatus             last_status_{UpdateStatus::ok}; ///< What the last predict or update did
    bool                     design_valid_{false};           ///< The design, the mounts, and Q_c run
    bool                     start_valid_{false};            ///< q₀ is finite and P₀ a covariance
};

/** @brief Deduce the filter from its design, keeping the result's scalar. */
template<size_t N, typename T, design::ArmPoseParts kParts>
SerialArmPoseFilter(const design::SerialArmPoseResult<N, T, kParts>&) -> SerialArmPoseFilter<N, T, kParts>;

/** @brief Deduce the filter from its design and initial joint values. */
template<size_t N, typename T, design::ArmPoseParts kParts>
SerialArmPoseFilter(const design::SerialArmPoseResult<N, T, kParts>&, const damp::array<T, N>&) -> SerialArmPoseFilter<N, T, kParts>;

/**
 * @brief Returns an IMU's sample from three successive world poses of it, for a SIL.
 *
 * The gyro is the mean body rate over the last step, and the specific force the second
 * difference of the position less gravity. At a @p dt that is not finite and positive, the
 * sample of an IMU at rest.
 *
 * @param before Pose two samples back
 * @param last   Pose one sample back
 * @param now    Pose at this sample
 * @param dt     Sample period [s]
 * @param nav    The world's axes, for gravity
 */
template<typename T>
[[nodiscard]] constexpr IMUSample<T> synthetic_link_imu(
    const Pose<T>& before,
    const Pose<T>& last,
    const Pose<T>& now,
    T              dt,
    NavFrame       nav = NavFrame::ENU
) {
    IMUSample<T> s{};
    if (!damp::finite_positive(dt)) {
        s.accel = specific_force_at_rest(now.orientation, nav);
        return s;
    }
    s.gyro = (last.orientation.conjugate() * now.orientation).normalized().log() / dt;
    const Vec3<T> p0 = before.translation;
    const Vec3<T> p1 = last.translation;
    const Vec3<T> p2 = now.translation;
    const Vec3<T> a = ((p2 - p1) - (p1 - p0)) / (dt * dt);
    s.accel = now.orientation.conjugate().rotate(a - gravity_nav<T>(nav));
    return s;
}

/**
 * @brief Returns the IMU samples of every link of an arm from three successive joint vectors, for a SIL.
 *
 * @param arm    The arm
 * @param before Joint values two samples back
 * @param last   Joint values one sample back
 * @param now    Joint values at this sample
 * @param dt     Sample period [s]
 * @param nav    The world's axes, for gravity
 * @param mounts Each IMU's pose in its link's DH frame
 * @param R0     The base's orientation, body → world, held constant
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::array<IMUSample<T>, N + 1> synthetic_arm_imus(
    const SerialArm<N, T>&             arm,
    const damp::array<T, N>&           before,
    const damp::array<T, N>&           last,
    const damp::array<T, N>&           now,
    T                                  dt,
    NavFrame                           nav = NavFrame::ENU,
    const damp::array<Pose<T>, N + 1>& mounts = {},
    const Quaternion<T>&               R0 = Quaternion<T>::identity()
) {
    const auto                       f0 = arm_frames_world(arm, before, R0);
    const auto                       f1 = arm_frames_world(arm, last, R0);
    const auto                       f2 = arm_frames_world(arm, now, R0);
    damp::array<IMUSample<T>, N + 1> out{};
    for (size_t i = 0; i <= N; ++i) {
        out[i] = synthetic_link_imu(f0[i] * mounts[i], f1[i] * mounts[i], f2[i] * mounts[i], dt, nav);
    }
    return out;
}

} // namespace damp::kinematics
