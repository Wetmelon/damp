// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file flight_simulator_sil.cpp
 * @brief Flight simulator — host SIL: an aircraft flown by its sticks, the sketch's tick, and the cabin's whole dynamics on its six legs, checked and in 3D
 *
 *   flight_simulator_sil                     a take-off, a turn, rough air, and the engine cut, and the checks
 *   flight_simulator_sil --live [--port N]   the same aircraft, firmware, and rig at http://127.0.0.1:8767, flown by a gamepad or the keys
 *
 * The cabin is 30 kg heavier than the firmware has it and its mass sits elsewhere, each leg has friction, and the encoders count.
 * Host only. Flashable path: flight_simulator_sketch.cpp + flight_simulator_controller.hpp.
 */

#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "animate_3d.hpp"
#include "damp/workbench.hpp"
#include "flight_simulator_controller.hpp"
#include "fmt/format.h"
#include "live_page.hpp"

using namespace damp;
using namespace damp::examples_flight_simulator;
using kinematics::PlatformMotion;

namespace {

constexpr double kDegree = damp::numbers::pi_v<double> / 180.0;

// ---- The aircraft --------------------------------------------------------------------------

/** What the pilot does. */
struct Controls {
    double roll{};   ///< To the right positive, in [-1, 1]
    double pull{};   ///< Nose up positive, in [-1, 1]
    double thrust{}; ///< In [0, 1]
};

/** A light jet: it turns without slipping and holds its height in a turn. */
class Aircraft {
public:
    void step(const Controls& to, double rough) {
        const auto follow = [](double& x, double target, double time) { x += (target - x) * (kTs / time); };
        follow(roll_rate_, 0.7 * to.roll, 0.25);
        follow(pull_rate_, 0.16 * to.pull, 0.25);
        follow(thrust_, 3.5 * to.thrust, 0.5);

        const Vec3<double> up = attitude_.conjugate().rotate(Vec3<double>{0.0, 0.0, 1.0});
        const double       turn = (speed_ > 30.0) ? -kGravity * up[1] / speed_ : 0.0;
        const double       hold = (damp::abs(up[2]) > 0.3) ? turn * up[1] / up[2] : 0.0; // the nose comes round with the turn
        const Vec3<double> rates{roll_rate_, hold - pull_rate_, turn};

        // Rough air: a slow and a quick share, sideways and up
        for (size_t i = 0; i < 2; ++i) {
            follow(slow_[i], 14.0 * rough * (noise_.uniform() - 0.5), 0.25);
            follow(quick_[i], slow_[i], 0.05);
        }
        const double push = thrust_ - (4.0e-4 * speed_ * speed_);
        flight_.force = damp::as<float>(Vec3<double>{push, quick_[0], (kGravity * up[2]) - (speed_ * rates[1]) + (2.0 * quick_[1])});
        flight_.rates = damp::as<float>(rates);
        speed_ = damp::max(speed_ + (kTs * (push - (kGravity * up[0]))), 5.0);
        attitude_ = attitude_.integrate_body_rates(rates, kTs);
    }

    [[nodiscard]] const Flight&             flight() const { return flight_; }
    [[nodiscard]] const Quaternion<double>& attitude() const { return attitude_; }
    [[nodiscard]] double                    speed() const { return speed_; }

private:
    struct Noise { // reproducible on every compiler
        uint64_t s{0xD1B54A32D192ED03ull};
        double   uniform() {
            s = (s * 6364136223846793005ull) + 1442695040888963407ull;
            return static_cast<double>(s >> 11U) / static_cast<double>(1ull << 53U);
        }
    };

    Quaternion<double>    attitude_ = Quaternion<double>::identity();
    double                speed_{5.0}; // [m/s]
    double                roll_rate_{};
    double                pull_rate_{};
    double                thrust_{}; // [m/s²]
    std::array<double, 2> slow_{};
    std::array<double, 2> quick_{};
    Noise                 noise_{};
    Flight                flight_{};
};

// ---- The rig as built ----------------------------------------------------------------------

constexpr Cabin  kBuilt{.mass = 310.0, .center = {0.08, 0.02, 0.5}, .inertia = {50.0, 62.0, 55.0}};
constexpr double kFriction = 60.0; // [N], a leg's

/** The cabin on its legs, and the firmware that drives them. */
class Rig {
public:
    Rig() {
        ready_ = firmware_.begin();
        x_[2] = kLinks.geometry.home_height + kSettled;
        x_[3] = 1.0;
    }

    /** One tick: the firmware's, and the cabin's motion over it. */
    void step(const Flight& flight) {
        ColVec<6, float> encoders{};
        const auto       now = kRig<>.inverse(pose()).values;
        for (size_t i = 0; i < 6; ++i) {
            encoders(i) = static_cast<float>(sim::quantize(now[i], kCount, 0.0, 2.0));
        }
        force_ = damp::as<double>(firmware_.step(flight, encoders));
        for (size_t i = 0; i < 6; ++i) {
            force_(i) = damp::clamp(force_(i), -kForceMax, kForceMax);
        }
        const auto moves = [this](double /*t*/, const ColVec<13>& x) { return slope(x); };
        x_ = sim::RK4<13>{}.evolve(moves, x_, 0.0, kTs).x;
        const double size = damp::sqrt((x_[3] * x_[3]) + (x_[4] * x_[4]) + (x_[5] * x_[5]) + (x_[6] * x_[6]));
        for (size_t i = 3; i < 7; ++i) {
            x_[i] /= size;
        }
    }

    /** What the pilot feels, in the cabin's axes [m/s²]. */
    [[nodiscard]] Vec3<double> felt() const {
        const ColVec<13>   dx = slope(x_);
        const Vec3<double> arm = pose().orientation.rotate(kHead);
        const Vec3<double> w{x_[10], x_[11], x_[12]};
        const Vec3<double> head = Vec3<double>{dx[7], dx[8], dx[9] + kGravity} + Vec3<double>{dx[10], dx[11], dx[12]}.cross(arm) + w.cross(w.cross(arm));
        return pose().orientation.conjugate().rotate(head);
    }

    [[nodiscard]] bool                   ready() const { return ready_; }
    [[nodiscard]] Simulator&             firmware() { return firmware_; }
    [[nodiscard]] const Simulator&       firmware() const { return firmware_; }
    [[nodiscard]] Pose<double>           pose() const { return pose_of(x_); }
    [[nodiscard]] damp::array<double, 6> legs() const { return kRig<>.inverse(pose()).values; }
    [[nodiscard]] const ColVec<6>&       force() const { return force_; }

private:
    /** x = [the origin, the orientation, the velocity, the angular velocity], in the base's axes. */
    static Pose<double> pose_of(const ColVec<13>& x) { return {.orientation = Quaternion<double>{x[3], x[4], x[5], x[6]}.normalized(), .translation = {x[0], x[1], x[2]}}; }

    [[nodiscard]] ColVec<13> slope(const ColVec<13>& x) const {
        PlatformMotion<double> now{.pose = pose_of(x), .velocity = {x[7], x[8], x[9]}, .angular_velocity = {x[10], x[11], x[12]}};
        const auto             legs = kRig<>.inverse(now).values; // with no acceleration of the cabin, the legs' own turning is left
        const Matrix<6, 6>     J = kRig<>.jacobian(now.pose);
        Matrix<6, 6>           inertia = J.transpose() * J * kLegMass;
        for (size_t j = 0; j < 6; ++j) {
            PlatformMotion<double> one{.pose = now.pose};
            (j < 3 ? one.acceleration : one.angular_acceleration)[j % 3] = 1.0;
            const ColVec<6> column = wrench(kBuilt, one, 0.0);
            for (size_t i = 0; i < 6; ++i) {
                inertia(i, j) += column(i);
            }
        }
        ColVec<6> push{};
        for (size_t i = 0; i < 6; ++i) {
            push(i) = force_(i) - (kFriction * std::tanh(legs[i].velocity / 1e-3)) - (kLegMass * legs[i].acceleration);
        }
        const ColVec<6>          a = *mat::solve(inertia, ColVec<6>{(J.transpose() * push) - wrench(kBuilt, now, kGravity)});
        const Quaternion<double> spin = Quaternion<double>{0.0, x[10], x[11], x[12]} * Quaternion<double>{x[3], x[4], x[5], x[6]};
        return {x[7], x[8], x[9], 0.5 * spin.w(), 0.5 * spin.x(), 0.5 * spin.y(), 0.5 * spin.z(), a(0), a(1), a(2), a(3), a(4), a(5)};
    }

    Simulator  firmware_{};
    ColVec<13> x_{};
    ColVec<6>  force_{};
    bool       ready_{false};
};

// ---- A flight ------------------------------------------------------------------------------

/** What the pilot does from a time on, and what the page says of it. */
struct Leg {
    double      from{};
    Controls    to{};
    double      rough{};
    const char* text{};
};

constexpr double kStop = 48.0; // [s], the pilot has had enough
constexpr double kEnd = 58.0;

const std::array kFlight{
    Leg{0.0, {}, 0.0, "The cabin rises from where the pilot climbs in"},
    Leg{5.0, {.thrust = 1.0}, 0.0, "Take-off: the cabin surges forward, and then tilts back, slower than the pilot notices, so that gravity goes on pushing"},
    Leg{19.0, {.pull = 0.7, .thrust = 1.0}, 0.0, "The nose comes up"},
    Leg{21.0, {.thrust = 1.0}, 0.0, "The climb"},
    Leg{24.0, {.roll = 0.8, .thrust = 0.9}, 0.0, "Into a turn to the right"},
    Leg{25.0, {.thrust = 0.9}, 0.0, "In the turn the pilot feels heavier, and no push to the side: the cabin comes back to level"},
    Leg{31.0, {.roll = -0.8, .thrust = 0.9}, 0.0, "Out of it"},
    Leg{32.0, {.pull = -0.5, .thrust = 0.7}, 0.0, "The nose goes down to level"},
    Leg{34.0, {.thrust = 0.7}, 1.0, "Rough air"},
    Leg{42.0, {.thrust = 0.0}, 0.0, "The engine is cut: the cabin leans forward"},
    Leg{kStop, {}, 0.0, "The end: the cue washes out, and the cabin goes down"},
};

/** What happened at each tick. */
struct Run {
    std::vector<Pose<double>>       cabin{};
    std::vector<Quaternion<double>> aircraft{};
    std::vector<Vec3<double>>       felt{};        ///< [m/s²]
    std::vector<Vec3<double>>       in_flight{};   ///< [m/s²], what the aircraft's pilot feels
    double                          shortest{1e9}; ///< [m], a leg's
    double                          longest{0};
    double                          off{0};    ///< [m], the most a leg was off its length in flight
    double                          astray{0}; ///< [m], the most the firmware was wrong about where the cabin is
    double                          force{0};  ///< [N], the most of a leg's
    bool                            landed{false};
};

Run fly() {
    Run      out{};
    Rig      rig{};
    Aircraft aircraft{};
    size_t   leg = 0;
    rig.firmware().start();
    for (size_t i = 0; static_cast<double>(i) * kTs < kEnd; ++i) {
        const double t = static_cast<double>(i) * kTs;
        while (leg + 1 < kFlight.size() && t >= kFlight[leg + 1].from) {
            ++leg;
        }
        if (t >= 5.0) {
            aircraft.step(kFlight[leg].to, kFlight[leg].rough);
        }
        if (t >= kStop) {
            rig.firmware().stop();
        }
        const auto asked = kRig<>.inverse(rig.firmware().motion().pose.as<double>()).values; // for this tick
        const auto legs = rig.legs();
        rig.step(aircraft.flight());
        for (size_t k = 0; k < 6; ++k) {
            out.shortest = damp::min(out.shortest, legs[k]);
            out.longest = damp::max(out.longest, legs[k]);
            out.off = damp::max(out.off, damp::abs(legs[k] - asked[k]));
            out.force = damp::max(out.force, damp::abs(rig.force()(k)));
        }
        out.astray = damp::max(out.astray, rig.firmware().pose().as<double>().translation.distance(out.cabin.empty() ? rig.pose().translation : out.cabin.back().translation));
        out.cabin.push_back(rig.pose());
        out.aircraft.push_back(aircraft.attitude());
        out.felt.push_back(rig.felt());
        out.in_flight.push_back(damp::as<double>(aircraft.flight().force));
    }
    out.landed = rig.firmware().stage() == Stage::parked;
    return out;
}

/** The mean of a flight's push forward from @p from to @p to [s]. */
double mean_push(const std::vector<Vec3<double>>& of, double from, double to) {
    double sum = 0.0;
    size_t count = 0;
    for (auto i = static_cast<size_t>(from / kTs); i < static_cast<size_t>(to / kTs); ++i, ++count) {
        sum += of[i][0];
    }
    return sum / static_cast<double>(count);
}

// ---- What no pilot can do ------------------------------------------------------------------

/** The most a washout's position can be, whatever the aircraft does: the sum of |its answer to one tick's input|, times the most of that. */
double reach_of(const auto& filter, const WashoutSpec& spec) {
    auto   x = filter->B;
    double sum = 0.0;
    for (int i = 0; i < 60000; ++i) {
        sum += damp::abs((filter->C * x)(0, 0));
        x = filter->A * x;
    }
    return sum * spec.most;
}

/** The legs' lengths over every pose that the cue can reach, all of its directions at their most together. */
std::pair<double, double> lengths_at_most() {
    std::array<double, 6> most{};
    for (size_t i = 0; i < 3; ++i) {
        most[i] = reach_of(kShiftFilters[i], kShift[i]);
        most[3 + i] = reach_of(kTurnFilters[i], kTurn[i]) + ((i < 2) ? kTiltMost : 0.0);
    }
    fmt::print("The most of the cue, whatever the pilot does: {:.0f}, {:.0f}, and {:.0f} mm, and {:.1f}, {:.1f}, and {:.1f} degrees\n", 1e3 * most[0], 1e3 * most[1], 1e3 * most[2], most[3] / kDegree, most[4] / kDegree, most[5] / kDegree);
    std::pair<double, double> out{1e9, 0.0};
    constexpr int             steps = 5; // on each direction, its two ends among them
    for (int c = 0; c < steps * steps * steps * steps * steps * steps; ++c) {
        std::array<double, 6> p{};
        int                   left = c;
        for (size_t i = 0; i < 6; ++i) {
            p[i] = most[i] * ((static_cast<double>(left % steps) / 2.0) - 1.0);
            left /= steps;
        }
        Pose<double> pose{.orientation = Quaternion<double>::from_euler(EulerZYX<double>{p[5], p[4], p[3]})};
        pose.translation = Translation3<double>(Vec3<double>(Vec3<double>{p[0], p[1], kLinks.geometry.home_height + p[2]} + kHead - pose.orientation.rotate(kHead)));
        for (const double length : kRig<>.inverse(pose).values) {
            out = {damp::min(out.first, length), damp::max(out.second, length)};
        }
    }
    return out;
}

// ---- The animation -------------------------------------------------------------------------

using namespace damp::examples_plot3d;

const char* const kDark = "#3b4048";
const char* const kSteel = "#c9ced4";
const char* const kPaint = "#2f6fb5";
const char* const kGlass = "#22303b";

Pose<double> at(double x, double y, double z) { return {.translation = {x, y, z}}; }

Solid block(double x, double y, double z, std::array<double, 3> size, const char* color) { return {.size = size, .at = at(x, y, z), .color = color}; }

/** The bodies: the floor's, the cabin, a barrel and a rod for each leg, and a small aircraft that flies as the real one. */
std::vector<Body> bodies() {
    using Solid::Shape::cylinder;
    const double half = damp::sqrt(0.5);
    Body         floor{.solids = {{.shape = cylinder, .size = {1.3, 1.3, 0.04}, .at = at(0.0, 0.0, -0.06), .color = "#6b7480"}}};
    Body         cabin{.solids = {
                           {.shape = cylinder, .size = {0.78, 0.78, 0.05}, .at = at(0.0, 0.0, 0.03), .color = kDark},
                           block(0.05, 0.0, 0.3, {1.35, 0.8, 0.46}, kPaint),
                           block(0.62, 0.0, 0.62, {0.3, 0.7, 0.22}, kPaint), // the panel
                           block(0.52, 0.0, 0.8, {0.06, 0.6, 0.18}, kGlass),
                           block(-0.3, 0.0, 0.78, {0.14, 0.44, 0.7}, kDark),      // the seat
                           block(-0.14, 0.0, 0.74, {0.2, 0.32, 0.44}, "#c98a3c"), // the pilot
                           {.shape = cylinder, .size = {0.11, 0.09, 0.22}, .at = at(-0.12, 0.0, 1.07), .color = "#e8d3b8"},
                       }};
    for (size_t i = 0; i < 6; ++i) {
        floor.solids.push_back({.shape = cylinder, .size = {0.07, 0.07, 0.08}, .at = at(kLinks.geometry.base[i][0], kLinks.geometry.base[i][1], -0.01), .color = kDark});
    }
    Body              aircraft{.solids = {
                                   {.shape = cylinder, .size = {0.07, 0.05, 0.9}, .at = {.orientation = {half, 0.0, half, 0.0}, .translation = {0.0, 0.0, 0.0}}, .color = kSteel},
                                   {.shape = cylinder, .size = {0.05, 0.01, 0.16}, .at = {.orientation = {half, 0.0, half, 0.0}, .translation = {0.53, 0.0, 0.0}}, .color = kPaint},
                                   block(0.02, 0.0, -0.01, {0.22, 1.1, 0.018}, kPaint),
                                   block(-0.4, 0.0, 0.03, {0.13, 0.42, 0.016}, kPaint),
                                   block(-0.4, 0.0, 0.12, {0.14, 0.016, 0.2}, kPaint),
                                   block(0.22, 0.0, 0.07, {0.2, 0.07, 0.06}, kGlass),
                               }};
    std::vector<Body> out{floor, cabin};
    for (size_t i = 0; i < 6; ++i) {
        out.push_back({.solids = {{.shape = cylinder, .size = {0.055, 0.055, 0.82}, .at = at(0.0, 0.0, 0.41), .color = kDark}}});
    }
    for (size_t i = 0; i < 6; ++i) {
        out.push_back({.solids = {{.shape = cylinder, .size = {0.032, 0.032, 0.84}, .at = at(0.0, 0.0, -0.42), .color = kSteel}}});
    }
    out.push_back(aircraft);
    return out;
}

/** Where they are, in the order of bodies(). */
std::vector<Pose<double>> places(const Pose<double>& cabin, const Quaternion<double>& aircraft) {
    std::vector<Pose<double>> barrels{};
    std::vector<Pose<double>> rods{};
    for (size_t i = 0; i < 6; ++i) {
        const Vec3<double> from = kLinks.geometry.base[i];
        const Vec3<double> to = cabin.transform_point(kLinks.geometry.platform[i]);
        const Vec3<double> way = (to - from) / (to - from).norm();
        const Vec3<double> axis = Vec3<double>{0.0, 0.0, 1.0}.cross(way); // of the turn that takes z to the leg
        const auto         along = Quaternion<double>{1.0 + way[2], axis[0], axis[1], axis[2]}.normalized();
        barrels.push_back({.orientation = along, .translation = Translation3<double>(from)});
        rods.push_back({.orientation = along, .translation = Translation3<double>(to)});
    }
    std::vector<Pose<double>> out{at(0.0, 0.0, 0.0), cabin};
    out.insert(out.end(), barrels.begin(), barrels.end());
    out.insert(out.end(), rods.begin(), rods.end());
    out.push_back({.orientation = aircraft, .translation = {0.3, 1.9, 2.3}});
    return out;
}

constexpr SceneBox kView{.x = {-1.6, 1.6}, .y = {-1.4, 2.4}, .z = {0.0, 2.8}, .eye_x = 2.4, .eye_y = -4.4, .eye_z = 2.5, .center_x = 0.1, .center_y = 0.35, .center_z = 1.25};

void animate(const Run& r) {
    constexpr size_t every = 20; // ticks a frame: 50 frames a second
    Scene            scene{.title = "A flight simulator on six legs: the cabin, and the aircraft that its pilot flies", .dt = static_cast<double>(every) * kTs, .count = ((r.cabin.size() - 1) / every) + 1, .bodies = bodies(), .box = kView};
    for (size_t i = 0; i < scene.count; ++i) {
        const auto now = places(r.cabin[every * i], r.aircraft[every * i]);
        for (size_t k = 0; k < now.size(); ++k) {
            if (k > 0 || i == 0) { // the first stands still
                scene.bodies[k].track.push_back(now[k]);
            }
        }
    }
    for (const Leg& leg : kFlight) {
        scene.captions.push_back({.from = leg.from, .text = leg.text});
    }
    write_animated_scene("plots/motion/flight_simulator_3d.html", scene);
}

// ---- Flown from a browser ------------------------------------------------------------------

int live(int port) {
    Rig      rig{};
    Aircraft aircraft{};
    bool     rough = false;
    double   thrust = 0.0;
    rig.firmware().start();
    const auto now = [&] { return places(rig.pose(), aircraft.attitude()); };

    Scene scene{.title = "Flight simulator, live", .dt = 1.0, .count = 1, .bodies = bodies(), .box = kView};
    for (size_t k = 0; k < scene.bodies.size(); ++k) {
        scene.bodies[k].track = {now()[k]};
    }
    return examples_live::serve(
        port,
        scene,
        {
            .period = kTs,
            .controls = {{.label = "Up or down", .key = "KeyR", .button = 8}, {.label = "Rough air", .key = "KeyP", .button = 3}},
            .press = [&](size_t control) {
                if (control == 1) {
                    rough = !rough;
                } else if (rig.firmware().stage() == Stage::parked) {
                    aircraft = Aircraft{};
                    thrust = 0.0;
                    rig.firmware().start();
                } else {
                    rig.firmware().stop();
                } },
            .step = [&](const examples_live::Axes& axes) {
                thrust = damp::clamp(thrust + (0.5 * kTs * axes.left_y), 0.0, 1.0);
                if (rig.firmware().stage() == Stage::flying) {
                    aircraft.step({.roll = axes.right_x, .pull = -axes.right_y, .thrust = thrust}, rough ? 1.0 : 0.0);
                }
                rig.step(aircraft.flight()); },
            .poses = now,
            .status = [&] {
                const auto felt = rig.felt();
                return fmt::format("The right stick rolls, and lifts the nose as you pull it. The left one sets the thrust: {:.0f} %. {:.0f} m/s. The pilot feels {:+.1f} m/s² forward and {:.2f} g", 100.0 * thrust, aircraft.speed(), felt[0], felt[2] / kGravity); },
        }
    );
}

} // namespace

int main(int argc, char** argv) {
    if (const int port = examples_live::live_port(argc, argv, 8767); port != 0) {
        return live(port);
    }

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* claim) {
        if (!cond) {
            fmt::print("FAIL: {}\n", claim);
            ok = false;
        }
    };

    check(Rig{}.ready(), "the law is designed");
    const auto [shortest, longest] = lengths_at_most();
    fmt::print("  for which the legs are from {:.3f} to {:.3f} m long, of {:.1f} to {:.1f}\n", shortest, longest, kLinks.geometry.limits.lower[0], kLinks.geometry.limits.upper[0]);
    check(shortest > kLinks.geometry.limits.lower[0] && longest < kLinks.geometry.limits.upper[0], "no flight takes a leg to its end");

    const Run    r = fly();
    const double onset = mean_push(r.felt, 5.2, 6.2);
    const double steady = mean_push(r.felt, 14.0, 18.0);
    fmt::print("The flight: the legs from {:.3f} to {:.3f} m, at most {:.2f} mm off their lengths, and {:.0f} N from a leg\n", r.shortest, r.longest, 1e3 * r.off, r.force);
    fmt::print("  the firmware finds the cabin from the legs to {:.3f} mm\n", 1e3 * r.astray);
    fmt::print("  at take-off the aircraft's pilot feels {:.2f} m/s2 forward, and the cabin's {:.2f} in the first second and {:.2f} at the end\n", mean_push(r.in_flight, 5.2, 6.2), onset, steady);
    check(r.shortest > kLinks.geometry.limits.lower[0] && r.longest < kLinks.geometry.limits.upper[0], "the legs stay inside their stroke");
    check(r.off < 1e-3, "each leg stays within 1 mm of its length, with a cabin that the model has wrong");
    check(r.astray < 1e-4, "the forward kinematics finds the cabin on every tick");
    check(r.force < kForceMax, "no leg is asked for more force than it has");
    check(onset > 0.2 && steady > 0.6, "the cabin's pilot feels the take-off, at once and to its end");
    check(r.landed, "the cabin is down again");

    animate(r);
    return ok ? 0 : 1;
}
