// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file excavator_sil.cpp
 * @brief Mini excavator — host SIL: the sketch's tick digs and dumps by its sticks, checked and in 3D, and with --live a gamepad or the keys drive it in a browser
 *
 *   excavator_sil                     the scripted dig, its checks, and plots/motion/excavator_3d.html
 *   excavator_sil --live [--port N]   the same machine and firmware at http://127.0.0.1:8766, until Ctrl+C
 *
 * The gyros and the accelerometers have a bias and noise, and the cylinders follow their commands with a lag.
 * Host only. Flashable path: excavator_sketch.cpp + excavator_controller.hpp.
 */

#include <array>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "animate_3d.hpp"
#include "damp/workbench.hpp"
#include "excavator_controller.hpp"
#include "fmt/format.h"
#include "live_page.hpp"

using namespace damp;
using namespace damp::examples_excavator;
using namespace damp::examples_plot3d;

namespace {

constexpr kinematics::SerialArm<4, double> kArm{design::serial_arm(kChain)};
constexpr double                           kDegree = damp::numbers::pi_v<double> / 180.0;

/** The joints in the other scalar. */
template<typename To, typename From>
Joints<To> joints_as(const Joints<From>& q) { return {static_cast<To>(q[0]), static_cast<To>(q[1]), static_cast<To>(q[2]), static_cast<To>(q[3])}; }

// ---- The machine ---------------------------------------------------------------------------

/** The machine as built, with the firmware at its valves. */
class Machine {
public:
    static constexpr Joints<double> kStart{0.0, 0.72, -1.78, -1.3};

    Machine() {
        for (size_t i = 0; i < 5; ++i) {
            for (size_t a = 0; a < 3; ++a) {
                bias_[i].gyro[a] = random_.normal(0.004); // [rad/s]
                bias_[i].accel[a] = random_.normal(0.05); // [m/s²]
            }
        }
        static_cast<void>(gyros_.set_state(joints_as<float>(kStart))); // finite
    }

    /** One tick of the firmware, and the machine until the next one. */
    void step(const Sticks& sticks, StickPattern pattern) {
        constexpr double turn = 2.0 * damp::numbers::pi_v<double>;
        const Imus       imus = read_imus();
        const Speeds     speeds = firmware_.step(sticks, pattern, imus, static_cast<float>(sim::quantize(damp::wrap_pi(q_[swing]), turn / 4096.0, -turn, turn)));
        gyros_.predict(imus, kTs);
        speeds_ = speeds;
        for (size_t n = 0; n < kSteps; ++n) {
            move(speeds);
        }
    }

    [[nodiscard]] const Joints<double>&  q() const { return q_; }
    [[nodiscard]] const Strokes<double>& strokes() const { return strokes_; }
    [[nodiscard]] const Speeds&          speeds() const { return speeds_; }                                       ///< What the firmware asks for
    [[nodiscard]] Joints<double>         estimate() const { return joints_as<double>(firmware_.pose().state()); } ///< The filter's joints
    [[nodiscard]] Joints<double>         gyros_alone() const { return joints_as<double>(gyros_.state()); }        ///< And those of the gyros with nothing to correct them
    [[nodiscard]] double                 hardest_stop() const { return hardest_stop_; }                           ///< The fastest a cylinder ran into an end [m/s]

private:
    static constexpr size_t kSteps = 4;
    static constexpr double kStep = static_cast<double>(kTs) / static_cast<double>(kSteps);
    static constexpr double kLag = 0.05; // [s], of the valves and the oil

    void move(const Speeds& speeds) {
        for (size_t j = 0; j < 4; ++j) {
            speed_[j] += (static_cast<double>(speeds[j]) - speed_[j]) * (kStep / kLag);
        }
        for (size_t i = 0; i < 3; ++i) {
            const double to = strokes_[i] + (speed_[boom + i] * kStep);
            strokes_[i] = damp::clamp(to, kEnds<double>.lower[i], kEnds<double>.upper[i]);
            if (strokes_[i] != to) { // against the end of its barrel
                hardest_stop_ = damp::max(hardest_stop_, damp::abs(speed_[boom + i]));
                speed_[boom + i] = 0.0;
            }
        }
        before_ = std::exchange(last_, q_);
        q_ = joints_at(q_[swing] + (speed_[swing] * kStep), strokes_);
    }

    Imus read_imus() {
        const auto exact = kinematics::synthetic_arm_imus(kArm, before_, last_, q_, kStep);
        Imus       out{};
        for (size_t i = 0; i < 5; ++i) {
            for (size_t a = 0; a < 3; ++a) {
                out[i].gyro[a] = static_cast<float>(exact[i].gyro[a] + bias_[i].gyro[a] + random_.normal(0.002));
                out[i].accel[a] = static_cast<float>(exact[i].accel[a] + bias_[i].accel[a] + random_.normal(0.05));
            }
        }
        return out;
    }

    Excavator                                 firmware_{};
    kinematics::SerialArmPoseFilter<4, float> gyros_{design::serial_arm_pose(damp::as<float>(kChain), design::ArmPoseNoise<float>{})};
    sim::RandomSource                         random_{2027};
    std::array<IMUSample<double>, 5>          bias_{};

    Joints<double>         q_{kStart};
    Joints<double>         last_{kStart}; // a step back, and two
    Joints<double>         before_{kStart};
    Strokes<double>        strokes_{strokes_at(kStart)};
    damp::array<double, 4> speed_{};
    Speeds                 speeds_{};
    double                 hardest_stop_{0};
};

/** How far the joints @p a are off @p b [rad], the worst of the arm's three. */
double joints_off(const Joints<double>& a, const Joints<double>& b) {
    return damp::max(damp::abs(a[boom] - b[boom]), damp::max(damp::abs(a[dipper] - b[dipper]), damp::abs(a[bucket] - b[bucket])));
}

/** And the bucket's teeth [m]. */
double teeth_off(const Joints<double>& a, const Joints<double>& b) { return kArm.forward(a).translation.distance(kArm.forward(b).translation); }

/** A cylinder's stroke, 0 with it in and 1 with it out. */
double share_of(const Strokes<double>& strokes, size_t i) { return (strokes[i] - kEnds<double>.lower[i]) / (kEnds<double>.upper[i] - kEnds<double>.lower[i]); }

// ---- The scripted dig ----------------------------------------------------------------------

/** Where the operator wants the arm after a time, and what the page says on the way there. */
struct Move {
    double         duration{}; ///< [s]
    Joints<double> to{};       ///< [rad]; past a joint's end, the operator holds the stick there
    const char*    says{};
};

constexpr std::array kDig{
    Move{1.5, Machine::kStart, "At rest: the accelerometers find the joints"},
    Move{3.0, {0.0, 0.0, -0.75, -0.5}, "Down to the face"},
    Move{3.5, {0.0, 0.05, -1.50, -0.85}, "The dipper comes in, and the bucket fills"},
    Move{2.0, {0.0, 0.18, -1.55, -3.5}, "The bucket curls, its stick held until the cylinder is at its end"},
    Move{2.5, {-0.3, 0.75, -1.45, -3.5}, "The boom goes up"},
    Move{3.0, {-1.6, 0.75, -1.05, -2.0}, "To the heap"},
    Move{2.5, {-1.6, 0.75, -0.95, 1.5}, "The bucket opens, as far as its cylinder goes"},
    Move{4.0, Machine::kStart, "And back"},
    Move{1.0, Machine::kStart, "At rest"},
};

/** The operator: each stick pushed by how far its joint is from where it should be by now. */
Sticks operate(const Joints<double>& want, const Joints<double>& q) {
    const auto push = [&](size_t j, double gain) { return static_cast<float>(damp::clamp(gain * (want[j] - q[j]), -1.0, 1.0)); };
    return {.left_x = -push(swing, 4.0), .left_y = push(dipper, 8.0), .right_x = push(bucket, 8.0), .right_y = -push(boom, 8.0)};
}

/** What the machine did at each tick. */
struct Run {
    std::vector<Joints<double>> q{};
    std::vector<Joints<double>> estimate{};
    std::vector<Joints<double>> gyros{};
    std::vector<Speeds>         speeds{};
    std::vector<Caption>        captions{};
    Strokes<double>             shortest{kEnds<double>.upper}; ///< Of each cylinder [m]
    Strokes<double>             longest{kEnds<double>.lower};
    double                      hardest_stop{0}; ///< [m/s]
};

Run dig() {
    Run            out{};
    Machine        machine{};
    Joints<double> from = Machine::kStart;
    for (const Move& m : kDig) {
        out.captions.push_back({.from = static_cast<double>(kTs) * static_cast<double>(out.q.size()), .text = m.says});
        const auto ticks = static_cast<size_t>(m.duration / static_cast<double>(kTs));
        for (size_t k = 0; k < ticks; ++k) {
            const double   s = static_cast<double>(k + 1) / static_cast<double>(ticks);
            const double   share = s * s * (3.0 - (2.0 * s));
            Joints<double> want{};
            for (size_t j = 0; j < 4; ++j) {
                want[j] = from[j] + (share * (m.to[j] - from[j]));
            }
            machine.step(operate(want, machine.q()), StickPattern::iso);
            out.q.push_back(machine.q());
            out.estimate.push_back(machine.estimate());
            out.gyros.push_back(machine.gyros_alone());
            out.speeds.push_back(machine.speeds());
            for (size_t i = 0; i < 3; ++i) {
                out.shortest[i] = damp::min(out.shortest[i], machine.strokes()[i]);
                out.longest[i] = damp::max(out.longest[i], machine.strokes()[i]);
            }
        }
        from = m.to;
        for (size_t j = boom; j < 4; ++j) { // from the end, where the stick was held there
            from[j] = damp::clamp(from[j], kChain.joints[j].lower, kChain.joints[j].upper);
        }
    }
    out.hardest_stop = machine.hardest_stop();
    return out;
}

/** Whether a stick pushed fully one way moves only the joint that the pattern says, and that way. */
bool moves(StickPattern pattern, const Sticks& sticks, size_t joint, double way) {
    Machine              machine{};
    const Joints<double> before = machine.q();
    for (int k = 0; k < 250; ++k) {
        machine.step(sticks, pattern);
    }
    bool alone = way * (machine.q()[joint] - before[joint]) > 0.1;
    for (size_t j = 0; j < 4; ++j) {
        alone = alone && (j == joint || damp::abs(machine.q()[j] - before[j]) < 1e-9);
    }
    return alone;
}

// ---- The 3D scene --------------------------------------------------------------------------

constexpr double kPit = 1.25; // [m], from the tracks down to the floor of the pit in front of them

const char* const kPaint = "#f5b335";
const char* const kDark = "#3b4048";
const char* const kGlass = "#22303b";
const char* const kSteel = "#c9ced4";
const char* const kIron = "#7a838d";
const char* const kEarth = "#8f7b5f";

Pose<double> at(double x, double y, double z, double turn = 0.0) { return {.orientation = {damp::cos(0.5 * turn), 0.0, 0.0, damp::sin(0.5 * turn)}, .translation = {x, y, z}}; }

Solid block(double x, double y, double z, std::array<double, 3> size, const char* color) { return {.size = size, .at = at(x, y, z), .color = color}; }

/** A beam between two points of the arm's plane. */
Solid beam(const Pin<>& from, const Pin<>& to, double height, double width, const char* color, double z = 0.0) {
    const Pin<> mid = (from + to) * 0.5;
    const Pin<> way = to - from;
    return {.size = {way.norm(), height, width}, .at = at(mid[0], mid[1], z, bearing(way)), .color = color};
}

/** A pin across the arm. */
Solid pin(const Pin<>& p, double radius, double width) { return {.shape = Solid::Shape::cylinder, .size = {radius, radius, width}, .at = at(p[0], p[1], 0.0), .color = kDark}; }

/** A round bar along x. */
Solid bar(double from, double to, double radius, const char* color) {
    const double half = damp::sqrt(0.5);
    return {.shape = Solid::Shape::cylinder, .size = {radius, radius, to - from}, .at = {.orientation = {half, 0.0, half, 0.0}, .translation = {0.5 * (from + to), 0.0, 0.0}}, .color = color};
}

/** The bodies: what stands still, then what places() puts in the same order, the truth first and a ghost's arm per name. */
std::vector<Body> bodies(const std::vector<std::pair<std::string, std::string>>& ghosts) {
    using Solid::Shape::cylinder;
    const Pin<> dipper_pin{-1.45, 0.0}; // from the bucket's
    const Pin<> foot{-2.55, 0.0};       // of the boom, from the dipper's pin
    const Pin<> knee{-1.15, 0.42};

    Body still{.solids = {
                   block(-0.15, -0.1, -0.5 * kPit, {3.7, 3.4, kPit}, kEarth),
                   block(0.0, 0.0, 0.38, {1.3, 1.0, 0.26}, kDark),
                   {.shape = cylinder, .size = {0.42, 0.42, 0.14}, .at = at(0.0, 0.0, 0.56), .color = kDark},
                   block(1.3, 0.0, 0.2, {0.06, 1.6, 0.34}, kPaint), // the blade
                   block(0.95, 0.3, 0.3, {0.7, 0.08, 0.1}, kPaint),
                   block(0.95, -0.3, 0.3, {0.7, 0.08, 0.1}, kPaint),
                   {.shape = cylinder, .size = {1.0, 0.05, 0.75}, .at = at(-0.1, -4.0, 0.375 - kPit), .color = kEarth}, // the heap
               }};
    for (const double side : {-0.64, 0.64}) {
        still.solids.push_back(block(0.0, side, 0.26, {1.6, 0.32, 0.52}, kDark));
        for (const double end : {-0.8, 0.8}) {
            still.solids.push_back({.shape = cylinder, .size = {0.26, 0.26, 0.32}, .at = {.orientation = {damp::sqrt(0.5), damp::sqrt(0.5), 0.0, 0.0}, .translation = {end, side, 0.26}}, .color = kDark});
        }
    }

    const Body  house{.solids = {
                          block(-0.25, 0.0, 0.7, {1.5, 1.5, 0.14}, kDark),
                          block(-0.75, 0.0, 1.1, {0.7, 1.56, 0.7}, kPaint), // the engine, over the counterweight
                          block(0.05, -0.48, 1.0, {0.9, 0.55, 0.46}, kPaint),
                          block(0.03, 0.37, 1.05, {0.96, 0.8, 0.56}, kPaint), // the cab
                          block(0.03, 0.37, 1.7, {0.92, 0.76, 0.8}, kGlass),
                          block(0.03, 0.37, 2.13, {1.0, 0.84, 0.07}, kPaint),
                          block(0.44, 0.0, 0.8, {0.34, 0.26, 0.4}, kDark), // the boom's bracket
                          block(0.62, 0.0, 0.66, {0.14, 0.2, 0.12}, kDark),
                      }};
    const Body  boom_body{.solids = {
                              beam(foot, knee, 0.24, 0.2, kPaint),
                              beam(knee, {0.0, 0.0}, 0.2, 0.18, kPaint),
                              beam({-1.12, 0.45}, kDipperBase, 0.14, 0.1, kPaint),
                              pin(foot, 0.1, 0.3),
                              pin(knee, 0.13, 0.19),
                              pin({0.0, 0.0}, 0.09, 0.26),
                          }};
    const Body  dipper_body{.solids = {
                                beam(dipper_pin, {0.0, 0.0}, 0.18, 0.15, kPaint),
                                beam(dipper_pin, dipper_pin + kDipperRod, 0.16, 0.13, kPaint),
                                beam({-1.25, 0.05}, kBucketBase, 0.14, 0.1, kPaint),
                                pin({0.0, 0.0}, 0.07, 0.24),
                            }};
    const Pin<> bucket_pin{-0.82, 0.0};
    Body        bucket_body{.solids = {
                                beam(bucket_pin + Pin<>{0.0, -0.03}, bucket_pin + kEar, 0.12, 0.2, kIron),
                                beam(bucket_pin + kEar, {-0.6, 0.36}, 0.05, 0.74, kIron),
                                beam({-0.62, 0.36}, {-0.28, 0.31}, 0.05, 0.74, kIron),
                                beam({-0.3, 0.32}, {-0.06, 0.07}, 0.05, 0.74, kIron),
                            }};
    for (const double side : {-0.36, 0.36}) {
        bucket_body.solids.push_back(beam({-0.74, 0.15}, {-0.3, 0.15}, 0.28, 0.03, kIron, side));
        bucket_body.solids.push_back(beam({-0.3, 0.1}, {-0.17, 0.1}, 0.14, 0.03, kIron, side));
    }
    for (const double tooth : {-0.3, -0.1, 0.1, 0.3}) {
        bucket_body.solids.push_back(beam({-0.1, 0.11}, {0.0, 0.0}, 0.04, 0.07, kSteel, tooth));
    }
    const auto barrel = [](size_t i) { return Body{.solids = {bar(-0.05, kEnds<double>.lower[i] - 0.12, 0.055, kDark), pin({0.0, 0.0}, 0.06, 0.16)}}; };
    const auto rod = [](size_t i) { return Body{.solids = {bar(-kEnds<double>.lower[i] + 0.15, 0.0, 0.03, kSteel), pin({0.0, 0.0}, 0.055, 0.16)}}; };
    const auto strap = [](double length, double z) { return Body{.solids = {beam({0.0, 0.0}, {length, 0.0}, 0.07, 0.04, kDark, z), beam({0.0, 0.0}, {length, 0.0}, 0.07, 0.04, kDark, -z)}}; };

    std::vector<Body> out{still, house, boom_body, dipper_body, bucket_body, barrel(0), barrel(1), barrel(2), rod(0), rod(1), rod(2), strap(kRockerLength, 0.11), strap(kLinkLength, 0.06)};
    for (const auto& [name, color] : ghosts) {
        const auto ghost = [&](const Body& body, std::ptrdiff_t n) { out.push_back({.solids = {body.solids.begin(), body.solids.begin() + n}, .outline = color, .name = name}); }; // its first parts, the large ones
        ghost(boom_body, 2);
        ghost(dipper_body, 1);
        ghost(bucket_body, 4);
    }
    return out;
}

/** Where the bodies are, in the order of bodies(). */
std::vector<Pose<double>> places(const Joints<double>& q, const std::vector<Joints<double>>& ghosts) {
    const auto f = kArm.frames(q);
    /// A body whose origin is at @p a and whose x axis points at @p b, both in the plane of the frame
    const auto  between = [](const Pose<double>& frame, const Pin<>& a, const Pin<>& b) { return frame * at(a[0], a[1], 0.0, bearing(Pin<>{b - a})); };
    const Pin<> boom_rod = turned(kBoomRod, q[boom]);
    const Pin<> dipper_rod = turned(kDipperRod, q[dipper]);
    const Pin<> rocker = rocker_end(q[bucket]);
    const auto  behind = [](const Pose<double>& barrel, double stroke) { return barrel * at(stroke, 0.0, 0.0); };
    const auto  strokes = strokes_at(q);
    const auto  lift = between(f[1], kBoomBase, boom_rod);
    const auto  crowd = between(f[2], kDipperBase, dipper_rod);
    const auto  curl = between(f[3], kBucketBase, rocker);

    std::vector<Pose<double>> out{at(0.0, 0.0, 0.0), at(0.0, 0.0, 0.0, q[swing]), f[2], f[3], f[4], lift, crowd, curl, behind(lift, strokes[0]), behind(crowd, strokes[1]), behind(curl, strokes[2]), between(f[3], kRocker, rocker), between(f[3], rocker, turned(kEar, q[bucket]))};
    for (const auto& ghost : ghosts) {
        const auto g = kArm.frames(ghost);
        out.insert(out.end(), {g[2], g[3], g[4]});
    }
    return out;
}

constexpr const char* kFilterGhost = "#1f86ff";
constexpr const char* kGyrosGhost = "#d6213c";

constexpr SceneBox kView{.x = {-2.4, 5.2}, .y = {-5.2, 2.4}, .z = {-kPit, 3.4}, .eye_x = 6.3, .eye_y = -6.5, .eye_z = 2.9, .center_x = 1.0, .center_y = -0.6, .center_z = 0.5};

void animate(const Run& r) {
    constexpr size_t every = 4; // ticks a frame: 62.5 frames a second
    Scene            scene{.title = "Mini excavator: its arm's pose from an IMU on each link", .dt = static_cast<double>(every) * static_cast<double>(kTs), .count = ((r.q.size() - 1) / every) + 1, .captions = r.captions, .box = kView};
    scene.bodies = bodies({{"The filter's estimate", kFilterGhost}, {"The gyros alone", kGyrosGhost}});
    for (size_t i = 0; i < scene.count; ++i) {
        const auto now = places(r.q[every * i], {r.estimate[every * i], r.gyros[every * i]});
        for (size_t k = 0; k < now.size(); ++k) {
            if (k > 0 || i == 0) { // the first stands still
                scene.bodies[k].track.push_back(now[k]);
            }
        }
    }
    write_animated_scene("plots/motion/excavator_3d.html", scene);
}

// ---- Driven from a browser -----------------------------------------------------------------

int live(int port) {
    Machine      machine{};
    StickPattern pattern = StickPattern::iso;
    const auto   now = [&] { return places(machine.q(), {machine.estimate()}); };

    Scene scene{.title = "Mini excavator, live", .dt = 1.0, .count = 1, .bodies = bodies({{"The filter's estimate", kFilterGhost}}), .box = kView};
    for (size_t k = 0; k < scene.bodies.size(); ++k) {
        scene.bodies[k].track = {now()[k]};
    }
    return examples_live::serve(
        port,
        scene,
        {
            .period = static_cast<double>(kTs),
            .controls = {{.label = "Reset", .key = "KeyR", .button = 8}, {.label = "ISO or SAE", .key = "KeyP", .button = 3}},
            .press = [&](size_t control) {
                if (control == 0) {
                    machine = Machine{};
                } else {
                    pattern = (pattern == StickPattern::iso) ? StickPattern::sae : StickPattern::iso;
                } },
            .step = [&](const examples_live::Axes& axes) { machine.step({.left_x = static_cast<float>(axes.left_x), .left_y = static_cast<float>(axes.left_y), .right_x = static_cast<float>(axes.right_x), .right_y = static_cast<float>(axes.right_y)}, pattern); },
            .poses = now,
            .status = [&] {
                const bool iso = pattern == StickPattern::iso;
                return fmt::format("{}. The estimate is {:.1f}° off, and {:.0f} mm at the teeth.", iso ? "ISO: the left stick swings, and moves the dipper out and in. The right one curls the bucket, and moves the boom down and up" : "SAE: the left stick swings, and moves the boom down and up. The right one curls the bucket, and moves the dipper out and in", joints_off(machine.estimate(), machine.q()) / kDegree, 1e3 * teeth_off(machine.estimate(), machine.q())); },
        }
    );
}

} // namespace

int main(int argc, char** argv) {
    if (const int port = examples_live::live_port(argc, argv, 8766); port != 0) {
        return live(port);
    }

    bool       ok = true;
    const auto check = [&ok](bool cond, const char* claim) {
        if (!cond) {
            fmt::print("FAIL: {}\n", claim);
            ok = false;
        }
    };

    const Run r = dig();

    const auto settled = static_cast<size_t>(1.0 / static_cast<double>(kTs)); // the first second finds the joints
    double     joint = 0.0;
    double     teeth = 0.0;
    double     lowest = 0.0;
    double     highest = 0.0;
    double     fastest = 0.0; // the most of any speed limit, and of any acceleration limit
    double     hardest = 0.0;
    Excavator  limits{};
    for (size_t k = settled; k < r.q.size(); ++k) {
        joint = damp::max(joint, joints_off(r.estimate[k], r.q[k]));
        teeth = damp::max(teeth, teeth_off(r.estimate[k], r.q[k]));
        const double z = kArm.forward(r.q[k]).translation[2];
        lowest = damp::min(lowest, z);
        highest = damp::max(highest, z);
        for (size_t j = 0; j < 4; ++j) {
            const auto& axis = limits.axes()[j];
            fastest = damp::max(fastest, static_cast<double>(damp::abs(r.speeds[k][j]) / axis.velocity_limit().max));
            hardest = damp::max(hardest, static_cast<double>(damp::abs(r.speeds[k][j] - r.speeds[k - 1][j]) / (kTs * axis.acceleration_limit().max)));
        }
    }
    const double gyros_joint = joints_off(r.gyros.back(), r.q.back());
    const double gyros_teeth = teeth_off(r.gyros.back(), r.q.back());

    fmt::print("A dig of {:.0f} s, from {:.2f} m under the tracks to {:.2f} m over them:\n", static_cast<double>(r.q.size()) * static_cast<double>(kTs), -lowest, highest);
    fmt::print("  the filter's joints are at most {:.2f}° off, and the bucket's teeth {:.0f} mm\n", joint / kDegree, 1e3 * teeth);
    fmt::print("  by the gyros alone a joint ends {:.1f}° off, and the teeth {:.0f} mm\n", gyros_joint / kDegree, 1e3 * gyros_teeth);
    fmt::print("The bucket's cylinder goes from {:.1f} to {:.1f} % of its stroke, and meets an end at {:.1f} mm/s at most\n", 100.0 * share_of(r.shortest, 2), 100.0 * share_of(r.longest, 2), 1e3 * r.hardest_stop);

    check(joint < 1.0 * kDegree, "the filter's joints stay within 1 degree");
    check(teeth < 0.05, "and the bucket's teeth within 50 mm");
    check(gyros_teeth > 5.0 * teeth, "the gyros alone end more than five times as far off");
    check(lowest < -0.9 && lowest > -kPit, "the teeth dig 0.9 m under the tracks, and stay above the pit's floor");
    check(highest > 1.5, "and dump 1.5 m over the tracks");
    check(share_of(r.shortest, 2) < 0.02 && share_of(r.longest, 2) > 0.98, "the bucket's cylinder reaches both of its ends");
    check(r.hardest_stop < 0.01, "a cylinder meets its end at less than 10 mm/s, with the stick held over");
    check(fastest <= 1.0 + 1e-4 && hardest <= 1.0 + 1e-2, "the speeds asked for keep their limits, and how fast they change too");
    check(moves(StickPattern::iso, {.left_x = -1.0F}, swing, 1.0) && moves(StickPattern::sae, {.left_x = -1.0F}, swing, 1.0), "the left stick to the left swings the house left");
    check(moves(StickPattern::iso, {.right_x = -1.0F}, bucket, -1.0) && moves(StickPattern::sae, {.right_x = -1.0F}, bucket, -1.0), "the right stick to the left curls the bucket");
    check(moves(StickPattern::iso, {.right_y = -1.0F}, boom, 1.0) && moves(StickPattern::sae, {.left_y = -1.0F}, boom, 1.0), "the boom comes up as the right stick is pulled in ISO, and the left one in SAE");
    check(moves(StickPattern::iso, {.left_y = -1.0F}, dipper, -1.0) && moves(StickPattern::sae, {.right_y = -1.0F}, dipper, -1.0), "the dipper comes in as the left stick is pulled in ISO, and the right one in SAE");

    animate(r);
    return ok ? 0 : 1;
}
