// Pay only for what you use (#221, #228): one tick per family, bare and with each option a design
// can leave out, on Law<kRes, float> and its ::Tunable, and with each term a design's numbers can
// leave out (an ESC's low-pass, a Smith predictor's stale gain). tools/pay_for_use_check.sh compiles this file
// for a Cortex-M7 and fails make when a bare tick is not strictly smaller than the same tick with
// the option added: an option a design leaves out costs no code. The comparison is between two
// ticks of one build, so it needs no stored budget and does not move with the compiler.
//
// Each tick is pfu__<family>__<option>__<spelling>, extern "C" so its symbol is its name, and
// flatten so its size is the whole tick, inlined.
//
// An option without a row, on pid, state_feedback, mpc, kalman, observer, and mhe, adds no code to compare:
// - AntiWindup's tracking time replaces the default anti-windup (conditional integration) rather than
//   adding to it, and on the Law, whose gains are constants, back-calculation can be the shorter of the two.
// - Read by the design alone: a Require, pid's InputDelay and MeasurementFilter (the firmware ticks the filter
//   itself, ahead of the law), and an MPC's DareCost and TerminalCost.
// - A number the tick reads anyway: SlackWeight, QPIterations, a KalmanNoise's or ObserverPoles' gain, and
//   an ObserverGain's.
// - A start, which reset() reads and the tick does not: InitialEstimate and InitialCovariance.
// tests/test_pay_for_use.cpp compares the RAM of the same options.
//
// One option left out does cost code, and has no row until it does not: RecursiveArrival. An MHE holds its
// design as a member, so its tick reads whether the arrival's covariance is propagated at run time and
// carries both: 1.7 kB of the 5.7 kB of a bare MHE on two states, and its RAM is the same with the option.

#include <numbers>

#include "damp/control.hpp"

using namespace damp;
using namespace damp::design;

namespace {

constexpr double kPi = std::numbers::pi;

constexpr OperatingPoint kLoopPoint{.x = {}, .u = {1.0}, .y = {1.0}}; // the loop's, for the laws designed from a spec

// ---- the designs, bare and with each option -----------------------------------------------

constexpr auto pid_of(const auto&... opts) {
    return pid(Parallel{.Kp = 2.0, .Ki = 40.0, .Kd = 0.01}, 0.001, opts...);
}
constexpr auto kPidBare = pid_of();
constexpr auto kPidInput = pid_of(ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
constexpr auto kPidRate = pid_of(ActuatorRateLimits{.lower = {-50.0}, .upper = {50.0}});
constexpr auto kPidIntegral = pid_of(IntegralLimits{.lower = -0.5, .upper = 0.5});
constexpr auto kPidFilter = pid_of(DerivativeFilter{.Tf = 0.002});
constexpr auto kPidWeights = pid_of(SetpointWeights{.b = 0.5, .c = 0.0});
constexpr auto kPidHandover = pid_of(Handover{.fade_time = 0.1});
// About a point: a plant's, LoopShape's gains of the bare one's structure (K_p, K_i, K_d, b = c = 1, no filter).
constexpr auto kPidPoint = pid(StateSpace{.A = Matrix{{-2.0}}, .B = Matrix{{2.0}}, .C = Matrix{{1.0}}}, 0.001, LoopShape{.crossover = 20.0}, OperatingPoint{.x = {1.0}, .u = {1.0}, .y = {1.0}});
// About a step test's point: an FOPDT's, SIMC's gains of the bare one's structure.
constexpr auto kPidModelPoint = pid(FOPDT{.K = 2.0, .L = 0.01, .tau = 0.1}, 0.001, SIMC{.tau_c = 0.02, .mode = PIDMode::PID}, OperatingPoint{.x = {}, .u = {1.0}, .y = {1.0}});

constexpr auto pr_of(const auto&... opts) {
    return pr({.Kp = 1.0, .Ki = 50.0, .frequency = 50.0, .bandwidth = 5.0}, 1e-4, opts...);
}
constexpr auto kPrBare = pr_of();
constexpr auto kPrInput = pr_of(ActuatorLimits{.lower = {-3.0}, .upper = {3.0}});
constexpr auto kPrRate = pr_of(ActuatorRateLimits{.lower = {-2e4}, .upper = {2e4}});
constexpr auto kPrResonant = pr_of(IntegralLimits{.lower = -1.0, .upper = 1.0});
constexpr auto kPrHandover = pr_of(Handover{.fade_time = 0.01});
constexpr auto kPrPoint = pr_of(kLoopPoint);

constexpr auto lead_lag_of(const auto&... opts) {
    return lead_lag({.phase_boost = 35.0, .crossover = 20.0, .dc_gain_boost = 10.0}, 1e-3, opts...);
}
constexpr auto kLeadLagBare = lead_lag_of();
constexpr auto kLeadLagInput = lead_lag_of(ActuatorLimits{.lower = {-3.0}, .upper = {3.0}});
constexpr auto kLeadLagRate = lead_lag_of(ActuatorRateLimits{.lower = {-10.0}, .upper = {10.0}});
constexpr auto kLeadLagPoint = lead_lag_of(kLoopPoint);

// A Handover only where the last section's pole is at z = 0 (p = 2/Ts): one such section, bare and with it.
constexpr auto lead_lag_origin_of(const auto&... opts) {
    return lead_lag({.K = 2.0, .z = 100.0, .p = 2.0 / 1e-3}, 1e-3, opts...);
}
constexpr auto kLeadLagOriginBare = lead_lag_origin_of();
constexpr auto kLeadLagOriginHandover = lead_lag_origin_of(Handover{.fade_time = 0.01});

constexpr auto smc_of(const auto&... opts) {
    return smc({.lambda = 10.0, .k = 5.0, .b0 = 1.0}, 0.01, opts...);
}
constexpr auto kSmcBare = smc_of();
constexpr auto kSmcInput = smc_of(ActuatorLimits{.lower = {-3.0}, .upper = {3.0}});
constexpr auto kSmcRate = smc_of(ActuatorRateLimits{.lower = {-5.0}, .upper = {5.0}});
constexpr auto kSmcPoint = smc_of(kLoopPoint);

constexpr auto stsmc_of(const auto&... opts) {
    return stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, 1e-3, opts...);
}
constexpr auto kStsmcBare = stsmc_of();
constexpr auto kStsmcInput = stsmc_of(ActuatorLimits{.lower = {-3.0}, .upper = {3.0}});
constexpr auto kStsmcRate = stsmc_of(ActuatorRateLimits{.lower = {-10.0}, .upper = {10.0}});
constexpr auto kStsmcPoint = stsmc_of(kLoopPoint);

constexpr auto adrc_of(const auto&... opts) {
    return adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 2.0}, 1e-3, opts...);
}
constexpr auto kAdrcBare = adrc_of();
constexpr auto kAdrcInput = adrc_of(ActuatorLimits{.lower = {-3.0}, .upper = {3.0}});
constexpr auto kAdrcRate = adrc_of(ActuatorRateLimits{.lower = {-50.0}, .upper = {50.0}});
constexpr auto kAdrcPoint = adrc_of(kLoopPoint);

constexpr auto esc_of(double lowpass_omega, const auto&... opts) {
    return esc({.dither_amplitude = 0.05, .dither_omega = 2.0 * kPi * 40.0, .gain = 60.0, .lowpass_omega = lowpass_omega}, 1e-3, opts...);
}
constexpr auto kEscBare = esc_of(0.0); // no gradient low-pass
constexpr auto kEscInput = esc_of(0.0, ActuatorLimits{.lower = {0.0}, .upper = {1.0}});
constexpr auto kEscOptimum = esc_of(0.0, OptimumLimits{.lower = {0.2}, .upper = {0.8}});
constexpr auto kEscLowPass = esc_of(2.0 * kPi * 8.0);

constexpr auto smith_of(double delay, const auto&... opts) {
    return smith_predictor(FOPDT{.K = 1.5, .tau = 2.0}, 0.1, InputDelay<12>{delay}, SIMC{.tau_c = 1.0}, opts...);
}
constexpr auto kSmithBare = smith_of(1.0);                                                   // whole samples: no gain on the command before the switch
constexpr auto kSmithStale = smith_of(1.05);                                                 // half a sample more: the stale gain is a term
constexpr auto kSmithPoint = smith_of(1.0, OperatingPoint{.x = {}, .u = {1.0}, .y = {1.0}}); // about the step test's point

constexpr StateSpace<2, 1, 1> kCart{.A = {{0.0, 1.0}, {0.0, 0.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
constexpr LQRCost<2, 1>       kCost{.Q = Matrix{{10.0, 0.0}, {0.0, 1.0}}, .R = 1.0};

constexpr auto lqr_of(const auto&... opts) {
    return state_feedback(kCart, 0.01, kCost, opts...);
}
constexpr auto kLqrBare = lqr_of();
constexpr auto kLqrInput = lqr_of(ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
constexpr auto kLqrRate = lqr_of(ActuatorRateLimits{.lower = {-2.0}, .upper = {2.0}});
constexpr auto kLqrDemand = lqr_of(StateLimits{.states = {1}, .outer = {0}, .lower = -0.3, .upper = 0.3});
constexpr auto kLqrHandover = lqr_of(Handover{.fade_time = 0.1});
constexpr auto kLqrPoint = lqr_of(OperatingPoint{.x = {0.5, 0.0}, .u = {1.0}}); // a point: x − x_op and u_op + δu
constexpr auto kLqrDelay = lqr_of(InputDelay<1>{0.005});                        // the command still on its way: K's gain on it, and its memory
constexpr auto kLqrMeasured = lqr_of(MeasuredDisturbance{.Bd = Matrix{{0.0}, {0.5}}});

constexpr auto kLqrTracked = lqr_of(TrackedOutputs{}); // y_ref's feedforward, and what each way to hold y_ref adds to it

constexpr auto kLqiBare = lqr_of(IntegralAction{.Q = 80.0}, SetpointWeights{.b = 0.0}); // the integrators alone
constexpr auto kLqiFeedforward = lqr_of(IntegralAction{.Q = 80.0});                     // y_ref's feedforward beside them
constexpr auto kLqiIntegral = lqr_of(IntegralAction{.Q = 80.0}, IntegralLimits{.lower = -1.0, .upper = 1.0}, SetpointWeights{.b = 0.0});
constexpr auto kLqiPoint = lqr_of(IntegralAction{.Q = 80.0}, SetpointWeights{.b = 0.0}, OperatingPoint{.x = {0.5, 0.0}, .u = {1.0}, .y = {0.7}}); // and y_ref at the point

constexpr OperatingPoint kHeldAt{.x = {0.5, 0.0}, .u = {1.0}, .y = {0.7}}; // a point that the filters, the MPCs, and the MHEs run about

constexpr KalmanNoise<2, 1> kNoise{.Q = Matrix{{0.01, 0.0}, {0.0, 0.1}}, .R = Matrix{{1e-4}}};
constexpr auto              kLqgBare = lqr_of(kNoise);
constexpr auto              kLqgInput = lqr_of(kNoise, ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
constexpr auto              kLqgPoint = lqr_of(kNoise, OperatingPoint{.x = {0.5, 0.0}, .u = {1.0}}); // the filter's y − y_op and u − u_op
constexpr auto              kLqgDelay = lqr_of(kNoise, InputDelay<1>{0.005});
constexpr auto              kLqgLate = lqr_of(kNoise, OutputDelay<1>{0.005});

constexpr auto kLqgTracked = lqr_of(kNoise, TrackedOutputs{}); // without the disturbance model of kLqgDistBare

constexpr auto kLqgDistBare = lqr_of(kNoise, InputDisturbance{.walk = 1.0});
constexpr auto kLqgDistDisturbance = lqr_of(kNoise, InputDisturbance{.walk = 1.0}, DisturbanceLimits{.lower = {-0.5}, .upper = {0.5}});
constexpr auto kLqgDistPoint = lqr_of(kNoise, InputDisturbance{.walk = 1.0}, OperatingPoint{.x = {0.5, 0.0}, .u = {1.0}, .y = {0.7}}); // the target's offset, the filter's anchor about the point

// An MPC and an MHE (#227): a limit left out is no row of the QP, with no bound to form, no side to
// scan and no clamp, and with no row at all the tick is the QP's unconstrained minimum.
constexpr auto mpc_of(const auto&... opts) {
    return mpc<6, 2>(kCart, 0.01, MPCCost{.Qy = 10.0}, TrackedOutputs{}, opts...);
}
constexpr auto kMpcBare = mpc_of();
constexpr auto kMpcInput = mpc_of(ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
constexpr auto kMpcRate = mpc_of(ActuatorRateLimits{.lower = {-2.0}, .upper = {2.0}});
constexpr auto kMpcOutput = mpc_of(OutputLimits{.outputs = {0}, .upper = {1.5}});
constexpr auto kMpcInteger = mpc_of(IntegerInputs{0});
constexpr auto kMpcHold = mpc_of(HoldSteps{2, 4}); // code of its own only under a Preview: Ru's target over each hold
constexpr auto kMpcCoupled = mpc_of(CoupledLimits{.Eu = 1.0, .Ey = 0.5, .upper = {1.5}});
constexpr auto kMpcState = mpc_of(StateLimits{.states = {1}, .lower = {-0.4}, .upper = {0.4}});
constexpr auto kMpcPoint = mpc_of(kHeldAt); // x − x_op, y_ref − y_op, and u_op + δu
constexpr auto kMpcDelay = mpc_of(InputDelay<1>{0.005});
constexpr auto kMpcMeasured = mpc_of(MeasuredDisturbance{.Bd = Matrix{{0.0}, {0.5}}});
constexpr auto kMpcFiltered = mpc_of(kNoise); // without the disturbance model of kMpcDistBare

// An InvariantSet keeps rows on the last state, and a move at every step (NC = NP): on an integrator, whose set has few.
constexpr auto mpc_terminal_of(const auto&... opts) {
    return mpc<3, 3>(StateSpace{.A = Matrix{{0.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}}, 0.5, MPCCost{.Qy = 10.0}, TrackedOutputs{}, ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, opts...);
}
constexpr auto kMpcTerminalBare = mpc_terminal_of();
constexpr auto kMpcTerminalSet = mpc_terminal_of(InvariantSet<16>{});

// With a measured disturbance: held over the horizon, or over it (a DisturbancePreview).
constexpr auto mpc_measured_of(const auto&... opts) {
    return mpc_of(MeasuredDisturbance{.Bd = Matrix{{0.0}, {0.5}}}, OutputLimits{.outputs = {0}, .upper = {1.5}}, opts...);
}
constexpr auto kMpcMeasuredBare = mpc_measured_of();
constexpr auto kMpcMeasuredAhead = mpc_measured_of(DisturbancePreview{});

constexpr auto mpc_dist_of(const auto&... opts) {
    return mpc<6, 2>(kCart, 0.01, MPCCost{.Qy = 10.0}, kNoise, InputDisturbance{.walk = 1.0}, opts...);
}
constexpr auto kMpcDistBare = mpc_dist_of();
constexpr auto kMpcDistInput = mpc_dist_of(ActuatorLimits{.lower = {-1.0}, .upper = {1.0}});
constexpr auto kMpcDistDisturbance = mpc_dist_of(DisturbanceLimits{.lower = {-0.5}, .upper = {0.5}});
constexpr auto kMpcDistPoint = mpc_dist_of(kHeldAt);
constexpr auto kMpcDistLate = mpc_dist_of(OutputDelay<1>{0.005});

constexpr auto mhe_of(const auto&... opts) {
    return mhe<3>(kCart, 0.01, kNoise, InputDisturbance{.walk = 1.0}, opts...);
}
constexpr auto kMheBare = mhe_of();
constexpr auto kMheState = mhe_of(StateLimits{.states = {1}, .lower = {-0.4}, .upper = {0.4}});
constexpr auto kMheDisturbance = mhe_of(DisturbanceLimits{.lower = {-0.5}, .upper = {0.5}});
constexpr auto kMhePoint = mhe_of(kHeldAt); // u − u_op, and x̂ + x_op
constexpr auto kMheDelay = mhe_of(InputDelay<1>{0.005});
constexpr auto kMheLate = mhe_of(OutputDelay<1>{0.005});
constexpr auto kMheMeasured = mhe_of(MeasuredDisturbance{.Bd = Matrix{{0.0}, {0.5}}});

constexpr auto kMheFree = mhe<3>(kCart, 0.01, kNoise); // without the disturbance model of kMheBare

// The filters alone: a Kalman design on its fixed gain and on the recursive filter, and an observer of
// placed poles, on the fixed gain. With a disturbance model, which a DisturbanceLimits needs, a family of its own.
constexpr auto kalman_of(const auto&... opts) {
    return kalman(kCart, 0.01, kNoise, opts...);
}
constexpr auto kKalmanBare = kalman_of();
constexpr auto kKalmanPoint = kalman_of(kHeldAt); // y − y_op, u − u_op, and x̂ + x_op
constexpr auto kKalmanDelay = kalman_of(InputDelay<1>{0.005});
constexpr auto kKalmanLate = kalman_of(OutputDelay<1>{0.005});
constexpr auto kKalmanLoad = kalman_of(InputDisturbance{.walk = 1.0});
constexpr auto kKalmanMeasured = kalman_of(MeasuredDisturbance{.Bd = Matrix{{0.0}, {0.5}}});
constexpr auto kKalmanDistDisturbance = kalman_of(InputDisturbance{.walk = 1.0}, DisturbanceLimits{.lower = {-0.5}, .upper = {0.5}});
constexpr auto kKalmanDistPoint = kalman_of(InputDisturbance{.walk = 1.0}, kHeldAt);

constexpr auto observer_of(const auto&... opts) {
    return observer(kCart, 0.01, ObserverPoles{0.8, 0.82}, opts...);
}
constexpr auto kObserverBare = observer_of();
constexpr auto kObserverPoint = observer_of(kHeldAt);
constexpr auto kObserverDelay = observer_of(InputDelay<1>{0.005});

// The LQG on a nonlinear model linearized (#396): at the origin with no point, which the design
// runs about none, and at a point where u = x + x³ holds it, which it runs about. The origin
// unnamed costs no point on either spelling, its zeros as members on ::Tunable included.
constexpr ColVec<2, double> stiffening(const ColVec<2, double>& x, const ColVec<1, double>& u) {
    return ColVec{x(1), u(0) - x(0) - (x(0) * x(0) * x(0))};
}
constexpr ColVec<1, double> position(const ColVec<2, double>& x, const ColVec<1, double>& /*u*/) {
    return ColVec{x(0)};
}
constexpr auto kLqgLinBare = state_feedback(linearize(stiffening, position), 0.01, kCost, kNoise);
constexpr auto kLqgLinPoint = state_feedback(linearize(stiffening, position, OperatingPoint{.x = {0.5, 0.0}, .u = {0.625}}), 0.01, kCost, kNoise);

// The model inverses, on a lag the stable inverse takes, held at x = 0.4 by u = 0.8.
constexpr StateSpace<2, 1, 1> kLag{.A = {{0.0, 1.0}, {-2.0, -3.0}}, .B = {{0.0}, {1.0}}, .C = {{1.0, 0.0}}};
constexpr OperatingPoint      kHeld{.x = {0.4, 0.0}, .u = {0.8}, .y = {0.45}};
constexpr auto                kFeedforwardBare = state_feedforward(kLag, 0.01);
constexpr auto                kFeedforwardPoint = state_feedforward(kLag, 0.01, kHeld); // u* absolute: its offset added
constexpr auto                kInverseBare = output_inverse<3>(kLag, 0.01);
constexpr auto                kInversePoint = output_inverse<3>(kLag, 0.01, kHeld); // y*, x* and u* absolute: its offset added

} // namespace

// ---- the ticks ------------------------------------------------------------------------------

#define PFU_SISO(family, option, res)                                                          \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__tunable(float r, float y) { \
        static constinit Law<res, float>::Tunable law;                                         \
        return law.step(r, y);                                                                 \
    }                                                                                          \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__law(float r, float y) {     \
        static constinit Law<res, float> law;                                                  \
        return law.step(r, y);                                                                 \
    }

#define PFU_ESC(option, res)                                                   \
    extern "C" [[gnu::flatten]] float pfu__esc__##option##__tunable(float j) { \
        static constinit Law<res, float>::Tunable law;                         \
        return law.step(j);                                                    \
    }                                                                          \
    extern "C" [[gnu::flatten]] float pfu__esc__##option##__law(float j) {     \
        static constinit Law<res, float> law;                                  \
        return law.step(j);                                                    \
    }

#define PFU_STATE(family, option, res)                                                           \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__tunable(float x0, float x1) { \
        static constinit Law<res, float>::Tunable law;                                           \
        return law.step(ColVec{x0, x1});                                                         \
    }                                                                                            \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__law(float x0, float x1) {     \
        static constinit Law<res, float> law;                                                    \
        return law.step(ColVec{x0, x1});                                                         \
    }

#define PFU_TRACKING(family, option, res)                                                                     \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__tunable(float y_ref, float x0, float x1) { \
        static constinit Law<res, float>::Tunable law;                                                        \
        return law.step(ColVec{y_ref}, ColVec{x0, x1});                                                       \
    }                                                                                                         \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__law(float y_ref, float x0, float x1) {     \
        static constinit Law<res, float> law;                                                                 \
        return law.step(ColVec{y_ref}, ColVec{x0, x1});                                                       \
    }

// The reference over the horizon, a Preview of 6 periods.
#define PFU_PREVIEW(family, option, res)                                                                             \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__tunable(const float* y_ref, float x0, float x1) { \
        static constinit Law<res, float>::Tunable law;                                                               \
        decltype(law)::Preview                    ahead{};                                                           \
        for (size_t k = 0; k < ahead.size(); ++k) {                                                                  \
            ahead[k] = ColVec{y_ref[k]};                                                                             \
        }                                                                                                            \
        return law.step(ahead, ColVec{x0, x1});                                                                      \
    }                                                                                                                \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__law(const float* y_ref, float x0, float x1) {     \
        static constinit Law<res, float> law;                                                                        \
        decltype(law)::Preview           ahead{};                                                                    \
        for (size_t k = 0; k < ahead.size(); ++k) {                                                                  \
            ahead[k] = ColVec{y_ref[k]};                                                                             \
        }                                                                                                            \
        return law.step(ahead, ColVec{x0, x1});                                                                      \
    }

// The measured disturbance, held over the horizon.
#define PFU_MEASURED(family, option, res)                                                                              \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__tunable(float y_ref, float d, float x0, float x1) { \
        static constinit Law<res, float>::Tunable law;                                                                 \
        return law.step(ColVec{y_ref}, ColVec{d}, ColVec{x0, x1});                                                     \
    }                                                                                                                  \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__law(float y_ref, float d, float x0, float x1) {     \
        static constinit Law<res, float> law;                                                                          \
        return law.step(ColVec{y_ref}, ColVec{d}, ColVec{x0, x1});                                                     \
    }

// The same over the horizon, a DisturbancePreview of 6 periods.
#define PFU_MEASURED_AHEAD(family, option, res)                                                                               \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__tunable(float y_ref, const float* d, float x0, float x1) { \
        static constinit Law<res, float>::Tunable law;                                                                        \
        decltype(law)::MeasuredPreview            ahead{};                                                                    \
        for (size_t k = 0; k < ahead.size(); ++k) {                                                                           \
            ahead[k] = ColVec{d[k]};                                                                                          \
        }                                                                                                                     \
        return law.step(ColVec{y_ref}, ahead, ColVec{x0, x1});                                                                \
    }                                                                                                                         \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__law(float y_ref, const float* d, float x0, float x1) {     \
        static constinit Law<res, float> law;                                                                                 \
        decltype(law)::MeasuredPreview   ahead{};                                                                             \
        for (size_t k = 0; k < ahead.size(); ++k) {                                                                           \
            ahead[k] = ColVec{d[k]};                                                                                          \
        }                                                                                                                     \
        return law.step(ColVec{y_ref}, ahead, ColVec{x0, x1});                                                                \
    }

#define PFU_OFFSET(family, option, res)                                                            \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__tunable(float y_ref, float y) { \
        static constinit Law<res, float>::Tunable law;                                             \
        return law.step(ColVec{y_ref}, ColVec{y});                                                 \
    }                                                                                              \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__law(float y_ref, float y) {     \
        static constinit Law<res, float> law;                                                      \
        return law.step(ColVec{y_ref}, ColVec{y});                                                 \
    }

#define PFU_FEEDFORWARD(option, res)                                                                                  \
    extern "C" [[gnu::flatten]] float pfu__feedforward__##option##__tunable(float x0, float x1, float n0, float n1) { \
        static constinit Law<res, float>::Tunable law;                                                                \
        return law.control(ColVec{x0, x1}, ColVec{n0, n1});                                                           \
    }                                                                                                                 \
    extern "C" [[gnu::flatten]] float pfu__feedforward__##option##__law(float x0, float x1, float n0, float n1) {     \
        static constinit Law<res, float> law;                                                                         \
        return law.control(ColVec{x0, x1}, ColVec{n0, n1});                                                           \
    }

#define PFU_INVERSE(option, res)                                                                        \
    extern "C" [[gnu::flatten]] float pfu__inverse__##option##__tunable(float y0, float y1, float y2) { \
        static constinit Law<res, float>::Tunable law;                                                  \
        const auto                                p = law.step({ColVec{y0}, ColVec{y1}, ColVec{y2}});   \
        return p.x(0) + p.x(1) + p.u(0);                                                                \
    }                                                                                                   \
    extern "C" [[gnu::flatten]] float pfu__inverse__##option##__law(float y0, float y1, float y2) {     \
        static constinit Law<res, float> law;                                                           \
        const auto                       p = law.step({ColVec{y0}, ColVec{y1}, ColVec{y2}});            \
        return p.x(0) + p.x(1) + p.u(0);                                                                \
    }

#define PFU_FILTERED(family, option, res)                                             \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__tunable(float y) { \
        static constinit Law<res, float>::Tunable law;                                \
        return law.step(ColVec{y});                                                   \
    }                                                                                 \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__law(float y) {     \
        static constinit Law<res, float> law;                                         \
        return law.step(ColVec{y});                                                   \
    }

#define PFU_ESTIMATOR(family, option, res)                                                     \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__tunable(float y, float u) { \
        static constinit Law<res, float>::Tunable law;                                         \
        return law.step(ColVec{y}, ColVec{u})(0);                                              \
    }                                                                                          \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__law(float y, float u) {     \
        static constinit Law<res, float> law;                                                  \
        return law.step(ColVec{y}, ColVec{u})(0);                                              \
    }

// An estimator's own input u, and with a measured disturbance d after it.
#define PFU_MEASURED_ESTIMATOR(family, option, res)                                                     \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__tunable(float y, float u, float d) { \
        static constinit Law<res, float>::Tunable law;                                                  \
        return law.step(ColVec{y}, ColVec{u, d})(0);                                                    \
    }                                                                                                   \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__law(float y, float u, float d) {     \
        static constinit Law<res, float> law;                                                           \
        return law.step(ColVec{y}, ColVec{u, d})(0);                                                    \
    }

// An MHE's predict alone. Its update solves the window's QP, 10 to 30 kB in which a point is a dozen
// operations, less than the compiler's layout of the rest moves: with the update, the tick about a point is the
// shorter by 12 bytes of 9752.
#define PFU_PREDICT(family, option, res)                                              \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__tunable(float u) { \
        static constinit Law<res, float>::Tunable law;                                \
        law.predict(ColVec{u});                                                       \
        return law.state_estimate()(0);                                               \
    }                                                                                 \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__law(float u) {     \
        static constinit Law<res, float> law;                                         \
        law.predict(ColVec{u});                                                       \
        return law.state_estimate()(0);                                               \
    }

// A Kalman design on the recursive filter, whose covariance the tick carries.
#define PFU_RECURSIVE(family, option, res)                                                       \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__recursive(float y, float u) { \
        static constinit Law<res, float>::Recursive law;                                         \
        return law.step(ColVec{y}, ColVec{u})(0);                                                \
    }

// A law on the state with a measured disturbance.
#define PFU_MEASURED_STATE(family, option, res)                                                           \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__tunable(float d, float x0, float x1) { \
        static constinit Law<res, float>::Tunable law;                                                    \
        return law.step(ColVec{d}, ColVec{x0, x1});                                                       \
    }                                                                                                     \
    extern "C" [[gnu::flatten]] float pfu__##family##__##option##__law(float d, float x0, float x1) {     \
        static constinit Law<res, float> law;                                                             \
        return law.step(ColVec{d}, ColVec{x0, x1});                                                       \
    }

PFU_SISO(pid, bare, kPidBare)
PFU_SISO(pid, input, kPidInput)
PFU_SISO(pid, rate, kPidRate)
PFU_SISO(pid, integral, kPidIntegral)
PFU_SISO(pid, filter, kPidFilter)
PFU_SISO(pid, weights, kPidWeights)
PFU_SISO(pid, handover, kPidHandover)
PFU_SISO(pid, point, kPidPoint)
PFU_SISO(pid, model_point, kPidModelPoint)

PFU_SISO(pr, bare, kPrBare)
PFU_SISO(pr, input, kPrInput)
PFU_SISO(pr, rate, kPrRate)
PFU_SISO(pr, resonant, kPrResonant)
PFU_SISO(pr, handover, kPrHandover)
PFU_SISO(pr, point, kPrPoint)

PFU_SISO(leadlag, bare, kLeadLagBare)
PFU_SISO(leadlag, input, kLeadLagInput)
PFU_SISO(leadlag, rate, kLeadLagRate)
PFU_SISO(leadlag, point, kLeadLagPoint)

PFU_SISO(leadlagorigin, bare, kLeadLagOriginBare)
PFU_SISO(leadlagorigin, handover, kLeadLagOriginHandover)

PFU_SISO(smc, bare, kSmcBare)
PFU_SISO(smc, input, kSmcInput)
PFU_SISO(smc, rate, kSmcRate)
PFU_SISO(smc, point, kSmcPoint)

PFU_SISO(stsmc, bare, kStsmcBare)
PFU_SISO(stsmc, input, kStsmcInput)
PFU_SISO(stsmc, rate, kStsmcRate)
PFU_SISO(stsmc, point, kStsmcPoint)

PFU_SISO(adrc, bare, kAdrcBare)
PFU_SISO(adrc, input, kAdrcInput)
PFU_SISO(adrc, rate, kAdrcRate)
PFU_SISO(adrc, point, kAdrcPoint)

PFU_ESC(bare, kEscBare)
PFU_ESC(input, kEscInput)
PFU_ESC(operating, kEscOptimum)
PFU_ESC(lowpass, kEscLowPass)

PFU_SISO(smith, bare, kSmithBare)
PFU_SISO(smith, stale, kSmithStale)
PFU_SISO(smith, point, kSmithPoint)

PFU_STATE(lqr, bare, kLqrBare)
PFU_STATE(lqr, input, kLqrInput)
PFU_STATE(lqr, rate, kLqrRate)
PFU_STATE(lqr, demand, kLqrDemand)
PFU_STATE(lqr, handover, kLqrHandover)
PFU_STATE(lqr, point, kLqrPoint)
PFU_STATE(lqr, delay, kLqrDelay)
PFU_MEASURED_STATE(lqr, measured, kLqrMeasured)
PFU_TRACKING(lqr, tracked, kLqrTracked)

PFU_TRACKING(lqr_tracked, bare, kLqrTracked)
PFU_TRACKING(lqr_tracked, integral, kLqiFeedforward)

PFU_TRACKING(lqi, bare, kLqiBare)
PFU_TRACKING(lqi, feedforward, kLqiFeedforward)
PFU_TRACKING(lqi, integral, kLqiIntegral)
PFU_TRACKING(lqi, point, kLqiPoint)

PFU_FILTERED(lqg, bare, kLqgBare)
PFU_FILTERED(lqg, input, kLqgInput)
PFU_FILTERED(lqg, point, kLqgPoint)
PFU_FILTERED(lqg, delay, kLqgDelay)
PFU_FILTERED(lqg, late, kLqgLate)

PFU_OFFSET(lqg_tracked, bare, kLqgTracked)
PFU_OFFSET(lqg_tracked, load, kLqgDistBare)

PFU_FILTERED(lqg_lin, bare, kLqgLinBare)
PFU_FILTERED(lqg_lin, point, kLqgLinPoint)

PFU_OFFSET(lqg_dist, bare, kLqgDistBare)
PFU_OFFSET(lqg_dist, disturbance, kLqgDistDisturbance)
PFU_OFFSET(lqg_dist, point, kLqgDistPoint)

PFU_TRACKING(mpc, bare, kMpcBare)
PFU_TRACKING(mpc, input, kMpcInput)
PFU_TRACKING(mpc, rate, kMpcRate)
PFU_TRACKING(mpc, output, kMpcOutput)
PFU_TRACKING(mpc, state, kMpcState)
PFU_TRACKING(mpc, integer, kMpcInteger)
PFU_TRACKING(mpc, coupled, kMpcCoupled)
PFU_TRACKING(mpc, point, kMpcPoint)
PFU_TRACKING(mpc, delay, kMpcDelay)
PFU_MEASURED(mpc, measured, kMpcMeasured)

PFU_OFFSET(mpc_terminal, bare, kMpcTerminalBare)
PFU_OFFSET(mpc_terminal, set, kMpcTerminalSet)

PFU_PREVIEW(mpc_preview, bare, kMpcBare)
PFU_PREVIEW(mpc_preview, hold, kMpcHold)

PFU_MEASURED(mpc_measured, bare, kMpcMeasuredBare)
PFU_MEASURED_AHEAD(mpc_measured, ahead, kMpcMeasuredAhead)

PFU_OFFSET(mpc_dist, bare, kMpcDistBare)
PFU_OFFSET(mpc_dist, input, kMpcDistInput)
PFU_OFFSET(mpc_dist, disturbance, kMpcDistDisturbance)
PFU_OFFSET(mpc_dist, point, kMpcDistPoint)
PFU_OFFSET(mpc_dist, late, kMpcDistLate)

PFU_OFFSET(mpc_filtered, bare, kMpcFiltered)
PFU_OFFSET(mpc_filtered, load, kMpcDistBare)

PFU_ESTIMATOR(mhe, bare, kMheBare)
PFU_ESTIMATOR(mhe, state, kMheState)
PFU_ESTIMATOR(mhe, disturbance, kMheDisturbance)
PFU_ESTIMATOR(mhe, delay, kMheDelay)
PFU_ESTIMATOR(mhe, late, kMheLate)
PFU_MEASURED_ESTIMATOR(mhe, measured, kMheMeasured)

PFU_PREDICT(mhe_predict, bare, kMheBare)
PFU_PREDICT(mhe_predict, point, kMhePoint)

PFU_ESTIMATOR(mhe_free, bare, kMheFree)
PFU_ESTIMATOR(mhe_free, load, kMheBare)

PFU_ESTIMATOR(kalman, bare, kKalmanBare)
PFU_ESTIMATOR(kalman, point, kKalmanPoint)
PFU_ESTIMATOR(kalman, delay, kKalmanDelay)
PFU_ESTIMATOR(kalman, late, kKalmanLate)
PFU_ESTIMATOR(kalman, load, kKalmanLoad)
PFU_MEASURED_ESTIMATOR(kalman, measured, kKalmanMeasured)

PFU_ESTIMATOR(kalman_dist, bare, kKalmanLoad)
PFU_ESTIMATOR(kalman_dist, disturbance, kKalmanDistDisturbance)
PFU_ESTIMATOR(kalman_dist, point, kKalmanDistPoint)

PFU_RECURSIVE(kalman, bare, kKalmanBare)
PFU_RECURSIVE(kalman, point, kKalmanPoint)
PFU_RECURSIVE(kalman, delay, kKalmanDelay)
PFU_RECURSIVE(kalman, late, kKalmanLate)
PFU_RECURSIVE(kalman, load, kKalmanLoad)

PFU_RECURSIVE(kalman_dist, bare, kKalmanLoad)
PFU_RECURSIVE(kalman_dist, disturbance, kKalmanDistDisturbance)
PFU_RECURSIVE(kalman_dist, point, kKalmanDistPoint)

PFU_ESTIMATOR(observer, bare, kObserverBare)
PFU_ESTIMATOR(observer, point, kObserverPoint)
PFU_ESTIMATOR(observer, delay, kObserverDelay)

PFU_FEEDFORWARD(bare, kFeedforwardBare)
PFU_FEEDFORWARD(point, kFeedforwardPoint)

PFU_INVERSE(bare, kInverseBare)
PFU_INVERSE(point, kInversePoint)
