// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Keep in sync with docs/api/law.md: each block below is one of the page's snippets, in its order.
// The page's snippets are files of their own; here the later ones sit in namespaces of one TU.

// ---- Example: axis.cpp ----------------------------------------------------------------------
// axis.cpp: the design, its law, and the function the control ISR calls
#include "damp/control.hpp"
using namespace damp;

static constexpr double kTs = 0.01; // [s] the control ISR's period

static constexpr double m = 1.0; // [kg]
static constexpr double k = 1.0; // [N/m]
static constexpr double c = 0.5; // [N·s/m]

// x = [position, speed], u = force, y = position
static constexpr auto plant = StateSpace{
    .A = {{0.0, 1.0}, {-k / m, -c / m}},
    .B = {{0.0}, {1.0 / m}},
    .C = {{1.0, 0.0}},
};

// An LQI on the position, the force clamped to ±1.2 N; a failed design does not compile
static constexpr auto kRes = design::state_feedback(
    plant,
    kTs,
    design::LQRWeights{.Q = diag(10.0, 1.0), .R = 0.1},
    design::IntegralAction{.Q = 80.0},
    design::InputLimits{.lower = {-1.2}, .upper = {1.2}}
);

// The law in float: gains and limits are constants of the type, the integrator and the last command are members
static constinit Law<kRes, float> law;

// The force [N] for this tick, clamped into the InputLimits, the integrator held while it is clamped
float axis_tick(float position_target, float position, float speed) {
    return law.step(ColVec{position_target}, ColVec{position, speed})(0);
}

// ---- ::Tunable: speed.cpp -------------------------------------------------------------------
namespace tunable_snippet {

static constexpr double kTs = 0.001; // [s]

// A PI on a motor's speed, the voltage clamped to ±12 V: no D term, so ::Tunable holds none
static constexpr auto kPid = design::pid(design::Parallel{.Kp = 0.5, .Ki = 20.0}, kTs, design::InputLimits{.lower = {-12.0}, .upper = {12.0}});

static constinit Law<kPid, float>::Tunable pid;

float speed_tick(float target, float speed) {
    return pid.step(target, speed);
}

// Between ticks, in the context that ticks pid. A Kd is refused: false, and nothing changed.
bool set_speed_gains(float kp, float ki) {
    auto g = pid.gains();
    g.Kp = kp;
    g.Ki = ki;
    return pid.set_gains(g);
}

} // namespace tunable_snippet

// ---- ::Dense: a redesign at start-up --------------------------------------------------------
namespace dense_snippet {

static constexpr auto kWeights = design::LQRWeights{.Q = diag(10.0, 1.0), .R = 0.1};
static constexpr auto kNominal = design::state_feedback(plant, kTs, kWeights);

// Every entry of K a member: the nominal design until a redesign replaces it
static constinit Law<kNominal, float>::Dense regulator{kNominal.as<float>()};

// At start-up, before the first tick: the stiffness measured, the law redesigned for it
void on_stiffness_measured(double k_measured) {
    auto measured = plant;
    measured.A(1, 0) = -k_measured / m;
    const auto res = design::state_feedback(measured, kTs, kWeights);
    if (res.success) {
        regulator = res.as<float>();
    }
}

} // namespace dense_snippet

// ---- ::Recursive ----------------------------------------------------------------------------
namespace recursive_snippet {

// Process noise density on [position, speed], and the position reading's variance
static constexpr auto kFilter = design::kalman(plant, kTs, design::KalmanNoise{.Q = diag(1e-6, 1e-2), .R = 1e-6});

// The KalmanFilter of the same model and noise: P propagates every tick, from the design's steady state
static constinit Law<kFilter, float>::Recursive filter;

ColVec<2, float> filter_tick(float force_applied, float position) {
    filter.predict(ColVec{force_applied});
    static_cast<void>(filter.update(ColVec{position}));
    return filter.state();
}

} // namespace recursive_snippet

// ---- Where the design lives: the shared header ----------------------------------------------
namespace shared_header_snippet {

// axis_design.hpp: one design that several files of the program name, and what it is designed from
inline constexpr double kTs = 0.01; // [s]
inline constexpr auto   plant = StateSpace{.A = {{0.0, 1.0}, {-1.0, -0.5}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
inline constexpr auto   kAxis = design::state_feedback(plant, kTs, design::LQRWeights{.Q = diag(10.0, 1.0), .R = 0.1}, design::IntegralAction{.Q = 80.0});

extern constinit Law<kAxis, float> axis_law;

// axis.cpp
constinit Law<kAxis, float> axis_law;

// isr.cpp includes axis_design.hpp and ticks axis_law

} // namespace shared_header_snippet

// ---- Object functions: what the page says each spelling has ---------------------------------
namespace object_functions {

static constinit Law<tunable_snippet::kPid, float> fixed_pid;

// On the Law, limits() and gains() read the constants; a reset starts the memory over.
void read_and_reset() {
    [[maybe_unused]] const auto lim = law.limits();
    [[maybe_unused]] const auto K = law.gains();
    [[maybe_unused]] const auto pid_lim = fixed_pid.limits();
    [[maybe_unused]] const auto pid_gains = fixed_pid.gains();
    static_assert(Law<kRes, float>{}.valid()); // true with no flag on a constexpr design's Law
    law.reset();
    law = decltype(law){};
    tunable_snippet::pid = decltype(tunable_snippet::pid){};
    fixed_pid.reset();
}

// The low-latency tick: update, control, write, back_calculate, predict.
float low_latency_tick(float position_target, float position, float speed, float (*write)(float)) {
    law.update(ColVec{position, speed});
    const auto u = law.control(ColVec{position_target});
    law.back_calculate(ColVec{write(u(0))});
    law.predict();
    return u(0);
}

// While another source drives the plant: track in place of step.
void manual(float force_applied, float position_target, float position, float speed) {
    law.track(ColVec{force_applied}, ColVec{position_target}, ColVec{position, speed});
}

} // namespace object_functions

static float write_force(float u) {
    return u;
}

int main() {
    static_cast<void>(axis_tick(1.0f, 0.0f, 0.0f));
    static_cast<void>(tunable_snippet::speed_tick(100.0f, 0.0f));
    static_cast<void>(tunable_snippet::set_speed_gains(0.6f, 25.0f));
    dense_snippet::on_stiffness_measured(1.1);
    static_cast<void>(recursive_snippet::filter_tick(0.0f, 0.0f));
    static_cast<void>(shared_header_snippet::axis_law.step(ColVec{1.0f}, ColVec{0.0f, 0.0f}));
    object_functions::read_and_reset();
    static_cast<void>(object_functions::low_latency_tick(1.0f, 0.0f, 0.0f, write_force));
    object_functions::manual(0.0f, 1.0f, 0.0f, 0.0f);
}
