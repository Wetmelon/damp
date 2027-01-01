// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

/**
 * @file test_converter_loops.cpp
 * @brief Whole control loops around the power pack's maps (#471), made of the core's designs as a user writes them, each
 *        in float against a switched simulation of its circuit (switched_converter.hpp).
 *
 * The bench samples as a converter does: at the start of a period, which is the middle of the carrier's off time, where
 * the ripple crosses the current's average. The duties computed from a sample run in the next period.
 */

#include <cmath>
#include <complex>
#include <cstddef>

#include "damp/control.hpp"
#include "damp/power_pack.hpp"
#include "doctest.h"
#include "nonfinite.hpp"
#include "switched_converter.hpp"

using namespace damp;
using namespace damp::power;

namespace {

constexpr double kPi = numbers::pi_v<double>;

// ---- a buck: a voltage loop over a current loop ---------------------------------------------

namespace buck {

constexpr double    kTs = 5e-6; // 200 kHz, sampled and updated once a period
constexpr BuckModel kModel{.L = 10e-6, .C = 330e-6, .R = 1.2, .v_in = 24.0};
constexpr double    kVout = 12.0;
constexpr double    kAmps = 15.0;
constexpr BuckMap<> kMap{.duty_limits = {.lower = 0.0f, .upper = 0.95f}};

// The current loop: behind the map its plant is the inductor, and the duty is loaded a period after the sample
constexpr design::InputDelay kLoad{kTs};
constexpr auto               kCurrent = design::pid(
    TransferFunction{.num = {1.0}, .den = {kModel.L, 0.0}}, kTs,
    design::LoopShape{.crossover = 8e4, .phase_margin = 50.0, .mode = PIDMode::PI}, kLoad,
    design::Require{.phase_margin = 45.0, .gain_margin_db = 6.0}
);

// The converter with the map in front of it: the average voltage across the inductor in, the current and the output voltage out
constexpr auto kBehindMap = [](const ColVec<2>& x, const ColVec<1>& v) {
    return kModel(x, kMap.as<double>().modulate({.v = v[0]}, {.i = x[0], .v_in = kModel.v_in, .v_out = x[1]}).duties);
};
constexpr auto kPlant = design::linearize(kBehindMap, design::OperatingPoint{.x = kModel.rest_point(kVout).x, .u = ColVec{0.0}});

// The voltage loop on the closed current loop, its command the current, and the two as one law
constexpr auto kInner = design::close_loop(kPlant, kCurrent, design::InnerOutputs{0}, design::OuterOutputs{1}, kLoad);
constexpr auto kVoltage = design::pid(
    kInner, design::LoopShape{.crossover = 1.2e4, .phase_margin = 60.0, .mode = PIDMode::PI},
    design::ActuatorLimits{.lower = -5.0, .upper = kAmps}, design::Require{.phase_margin = 55.0, .gain_margin_db = 10.0}
);
constexpr auto kLoops = design::cascade(kVoltage, kInner, design::Separation{.min_ratio = 5.0});
static_assert(kCurrent.success && kPlant.success && kInner.success && kVoltage.success && kLoops.success);

// The voltage that the map could not apply is taken back from both loops
constexpr BuckMap<>::Output tick(Law<kLoops, float>& law, const DCDCFeedback<float>& y) {
    const auto pwm = kMap.modulate({.v = law.step(static_cast<float>(kVout), y.v_out, y.i)}, y);
    law.back_calculate(pwm.v_sat);
    return pwm;
}

} // namespace buck

// ---- a power-factor corrector: the line's shape on a current loop, and its size from the bus -----

namespace pfc {

constexpr double         kTs = 10e-6; // 100 kHz
constexpr double         kTb = 1e-3;  // the bus voltage's loop, on one tick in 100
constexpr double         kRms = 230.0;
constexpr double         kVbus = 400.0;
constexpr double         kAmps = 24.0;  // peak of the line's current
constexpr int            kCycle = 2000; // ticks in 20 ms
constexpr TotemPoleMap<> kBridge{.duty_limits = {.lower = 0.0f, .upper = 0.99f}};

struct Parts {
    double L{300e-6};
    double C{1.5e-3};
};
constexpr Parts kParts{};

constexpr auto kCurrent = design::pid(
    TransferFunction{.num = {1.0}, .den = {kParts.L, 0.0}}, kTs,
    design::LoopShape{.crossover = 4e4, .phase_margin = 50.0, .mode = PIDMode::PI}, design::InputDelay{kTs}
);

// The bus: C·v·dv/dt is the power from the line less the load's, so from the line's power to the voltage 1/(C·V·s) at
// any line voltage. The power pulses at twice the line's frequency, and a notch keeps that ripple out of the command
constexpr auto kNotch = design::notch({.center = 100.0, .Q = 1.0}, kTb);
constexpr auto kBus = design::pid(
    TransferFunction{.num = {1.0}, .den = {kParts.C * kVbus, 0.0}}, kTb,
    design::LoopShape{.crossover = 75.0, .phase_margin = 55.0, .mode = PIDMode::PI},
    design::MeasurementFilter{kNotch}, design::ActuatorLimits{.lower = 0.0, .upper = 3900.0}
);
static_assert(kCurrent.success && kNotch.success && kBus.success);

struct Corrector {
    Law<kCurrent, float>      current{};
    Law<kBus, float>::Tunable bus{};
    Law<kNotch, float>        notch{};
    MovingAverage<10, float>  line{};        // of the line's square, over a half-cycle
    float                     conductance{}; // [S] the line's current for each volt of it
    int                       count{};

    constexpr TotemPoleMap<>::Output step(const TotemPoleMap<>::Feedback& y) {
        const float v_squared = y.v_ac * y.v_ac;
        if (count == 0) {
            const float rms_squared = line.step(v_squared);
            // The current's limit, as the power it carries at this line voltage
            static_cast<void>(bus.set_limits(design::ActuatorLimits{.lower = 0.0f, .upper = static_cast<float>(kAmps) * damp::sqrt(0.5f * rms_squared)}));
            const float watts = bus.step(static_cast<float>(kVbus), notch.step(y.v_dc));
            conductance = rms_squared > 1.0f ? watts / rms_squared : 0.0f;
        }
        count = (count + 1) % 100;
        const auto pwm = kBridge.modulate({.v = current.step(conductance * y.v_ac, y.i)}, y);
        current.back_calculate(pwm.v_sat);
        return pwm;
    }
};

} // namespace pfc

// ---- a three-phase converter on a grid: a current loop on each axis ------------------------------

namespace grid {

constexpr double kTs = 50e-6; // 20 kHz
constexpr double kHz = 50.0;
constexpr double kPeak = 325.0;

struct Parts {
    double L{2e-3};
    double R{0.05};
    double C{1e-3}; // each half of a split bus
};
constexpr Parts kParts{};

constexpr auto kPll = design::pll({.frequency = kHz, .omega_n = 2.0 * kPi * 10.0, .damping_ratio = 0.707}, kTs, design::FrequencyLimits{.lower = 45.0, .upper = 55.0});
constexpr auto kCurrent = design::pid(
    TransferFunction{.num = {1.0}, .den = {kParts.L, kParts.R}}, kTs,
    design::LoopShape{.crossover = 7e3, .phase_margin = 50.0, .mode = PIDMode::PI}, design::InputDelay{kTs}
);
static_assert(kPll.success && kCurrent.success);

struct Readings {
    ColVec<3, float> v_grid{};
    ColVec<3, float> i{};
    float            v_dc{};
    float            v_mid{};
};

// The two bridges: αβ volts to duties, and the αβ volts they applied
struct TwoLevel {
    static constexpr ThreePhaseVSI<> kBridge{};

    static constexpr auto             modulate(const AlphaBeta<float>& v, const Readings& y) { return kBridge.modulate(v, {.i_abc = y.i, .v_dc = y.v_dc}); }
    static constexpr AlphaBeta<float> applied(const ThreePhaseVSI<>::Output& pwm) { return pwm.v_sat; }
};
struct ThreeLevel {
    static constexpr ThreeLevelLegs<3> kBridge{.balance = {.gain = 2.0f}};

    static constexpr auto modulate(const AlphaBeta<float>& v, const Readings& y) {
        const ColVec<3, float> phases = inverse_clarke_transform(v, modulation_zero_sequence(inverse_clarke_transform(v), v, y.v_dc, PWMScheme::SVPWM));
        return kBridge.modulate(phases, {.i = y.i, .v_dc = y.v_dc, .v_mid = y.v_mid});
    }
    static constexpr AlphaBeta<float> applied(const ThreeLevelLegs<3>::Output& pwm) { return clarke_transform(pwm.v_sat); }
};

template<typename Bridge>
struct Converter {
    Law<kPll, float>     pll{};
    Law<kCurrent, float> d{};
    Law<kCurrent, float> q{};
    bool                 told{true}; // whether the loops are told of the voltage applied

    constexpr auto step(const DirectQuadrature<float>& i_ref, const Readings& y) {
        const TurnPhase<float>        theta = pll.step(y.v_grid);
        const TurnPhase<float>        then = pll.phase_after(static_cast<float>(1.5 * kTs)); // the middle of the period the duties run in
        const DirectQuadrature<float> i = clarke_park_transform(y.i, theta);
        // The grid's voltage and the inductors' coupling, ahead of the loops
        const float                   x = static_cast<float>(2.0 * kPi * kParts.L) * pll.frequency();
        const DirectQuadrature<float> ahead = clarke_park_transform(y.v_grid, theta) + DirectQuadrature<float>{.d = -x * i.q, .q = x * i.d};

        const DirectQuadrature<float> v = ahead + DirectQuadrature<float>{.d = d.step(i_ref.d, i.d), .q = q.step(i_ref.q, i.q)};
        const auto                    pwm = Bridge::modulate(inverse_park_transform(v, then), y);
        if (told) {
            const auto applied = park_transform(Bridge::applied(pwm), then);
            d.back_calculate(applied.d, ahead.d);
            q.back_calculate(applied.q, ahead.q);
        }
        return pwm;
    }
};

} // namespace grid

// ---- the bench ------------------------------------------------------------------------------

/// A DC-DC converter that runs each duty in the period after the sample it was computed from.
template<size_t NX, size_t NU>
struct Bench {
    ColVec<NX> x{};
    ColVec<NU> d{};
    double     low{1e9};   ///< Least output voltage since watch()
    double     high{-1e9}; ///< Greatest output voltage
    double     amps{0.0};  ///< Greatest current of the first inductor

    void watch() {
        low = 1e9;
        high = -1e9;
        amps = 0.0;
    }
    [[nodiscard]] DCDCFeedback<float> reading(double v_in) const { return {.i = static_cast<float>(x[0]), .v_in = static_cast<float>(v_in), .v_out = static_cast<float>(x[NX - 1])}; }

    template<typename Circuit>
    void run(const Circuit& circuit, const ColVec<NU, float>& next, double Ts) {
        x = test::switched_period<NX / 2>(circuit, x, d, Ts).x;
        d = damp::as<double>(next);
        low = damp::min(low, x[NX - 1]);
        high = damp::max(high, x[NX - 1]);
        amps = damp::max(amps, x[0]);
    }
};

constexpr double kTs = 5e-6;

constexpr BoostModel               kBoost{.L = 100e-6, .C = 220e-6, .R = 20.0, .v_in = 24.0};
constexpr BuckBoostModel           kBuckBoost{.L = 100e-6, .C = 220e-6, .R = 10.0, .v_in = 24.0};
constexpr FourSwitchBuckBoostModel kFourSwitch{.L = 100e-6, .C = 220e-6, .R = 10.0, .v_in = 24.0};
constexpr CukModel                 kCuk{.L1 = 100e-6, .L2 = 150e-6, .C1 = 10e-6, .C2 = 220e-6, .R = 5.0, .v_in = 24.0};
constexpr SEPICModel               kSepic{.L1 = 100e-6, .L2 = 150e-6, .C1 = 10e-6, .C2 = 220e-6, .R = 5.0, .v_in = 24.0};
constexpr ZetaModel                kZeta{.L1 = 100e-6, .L2 = 150e-6, .C1 = 10e-6, .C2 = 220e-6, .R = 5.0, .v_in = 24.0};

/// The current loop of an inductance L.
constexpr auto current_loop(double L) {
    return design::pid(TransferFunction{.num = {1.0}, .den = {L, 0.0}}, kTs, design::LoopShape{.crossover = 6e4, .phase_margin = 50.0, .mode = PIDMode::PI}, design::InputDelay{kTs});
}

/// Designs the two loops of a converter on its model with its map in front, and runs them on its circuit, through half its load resistance and back.
template<const auto& kModel, typename Map, double kVout, typename Circuit>
void regulates(const Circuit& circuit) {
    static constexpr auto   kRest = kModel.rest_point(kVout);
    static constexpr Map    kMap{};
    static constexpr size_t NX = decltype(kRest.x){}.size();
    static constexpr double kL = [] {
        if constexpr (NX == 4) {
            return kModel.L1;
        } else {
            return kModel.L;
        }
    }();
    static constexpr auto behind_map = [](const ColVec<NX>& x, const ColVec<1>& v) {
        return kModel(x, kMap.template as<double>().modulate({.v = v[0]}, {.i = x[0], .v_in = kModel.v_in, .v_out = x[NX - 1]}).duties);
    };
    static constexpr auto reads = [](const ColVec<NX>& x, const ColVec<1>& /*v*/) { return ColVec{x[0], x[NX - 1]}; };
    static constexpr auto kPlant = design::linearize(behind_map, reads, design::OperatingPoint{.x = kRest.x, .u = ColVec{0.0}});
    static constexpr auto kInner = design::close_loop(kPlant, current_loop(kL), design::InnerOutputs{0}, design::OuterOutputs{1}, design::InputDelay{kTs});
    static constexpr auto kVoltage = design::pid(
        kInner, design::LoopShape{.crossover = 3e3, .phase_margin = 60.0, .mode = PIDMode::PI},
        design::ActuatorLimits{.lower = -2.0, .upper = 4.0 * kRest.x[0]}
    );
    static constexpr auto kLoops = design::cascade(kVoltage, kInner);
    static_assert(kLoops.success);
    CHECK(design::loop_margins(kInner, kVoltage).gain_margin_db > 6.0);

    Law<kLoops, float>         law;
    Bench<NX, Map::num_duties> bench{.x = kRest.x, .d = kRest.u};
    auto                       model = kModel;
    for (const double load : {1.0, 0.5, 1.0}) {
        model.R = load * kModel.R;
        bench.watch();
        for (int k = 0; k < 3000; ++k) {
            const auto y = bench.reading(model.v_in);
            const auto pwm = kMap.modulate({.v = law.step(static_cast<float>(kVout), y.v_out, y.i)}, y);
            law.back_calculate(pwm.v_sat);
            bench.run(circuit(model), pwm.duties, kTs);
        }
        CHECK(bench.x[NX - 1] == doctest::Approx(kVout).epsilon(1e-3));
        CHECK(bench.low > 0.7 * kVout);
        CHECK(bench.high < 1.4 * kVout);
    }
}

/// The gain of a loop at ω, broken at a reading: with a sine added to what the law reads, −(the plant's own reading)/(what the law reads).
struct LoopGain {
    std::complex<double> plant{};
    std::complex<double> law{};
    double               angle{};

    void add(double y, double injected) {
        const std::complex<double> turn = std::polar(1.0, -angle);
        plant += y * turn;
        law += (y + injected) * turn;
    }
    [[nodiscard]] std::complex<double> value() const { return -plant / law; }
};

} // namespace

TEST_SUITE("Converter loops") {

    TEST_CASE("a buck holds its output through load and input steps, and its current at the limit through an overload") {
        Law<buck::kLoops, float> law;
        auto                     model = buck::kModel;
        Bench<2, 1>              bench{};
        const auto               run = [&](double load, double v_in, double ms) {
            model.R = load;
            model.v_in = v_in;
            bench.watch();
            for (int k = 0; k < static_cast<int>(ms * 1e-3 / buck::kTs); ++k) {
                bench.run(test::buck_circuit(model), buck::tick(law, bench.reading(model.v_in)).duties, buck::kTs);
            }
            return bench.x[1];
        };
        const auto rest = doctest::Approx(buck::kVout).epsilon(1e-3);

        CHECK(run(1.2, 24.0, 2.0) == rest); // from 0 V into 10 A
        CHECK(bench.high < 1.05 * buck::kVout);
        CHECK(bench.amps < 1.2 * buck::kAmps);
        CHECK(run(12.0, 24.0, 2.0) == rest); // 9 A off: the capacitor takes them until the loop has crossed over, 9 A / (C·ω_c) = 2.3 V
        CHECK(bench.high < buck::kVout + 2.3);
        CHECK(run(1.2, 24.0, 2.0) == rest); // and on
        CHECK(bench.low > buck::kVout - 2.3);
        CHECK(run(1.2, 18.0, 2.0) == rest); // the input alone: the map takes it up
        CHECK(bench.low > 0.99 * buck::kVout);
        CHECK(run(1.2, 24.0, 2.0) == rest);
        CHECK(bench.high < 1.01 * buck::kVout);

        CHECK(run(0.3, 24.0, 1.0) == doctest::Approx(0.3 * buck::kAmps).epsilon(1e-2)); // an overload that asks for 40 A: 15 A, and what they make of it
        CHECK(bench.x[0] == doctest::Approx(buck::kAmps).epsilon(1e-3));
        CHECK(bench.amps < 1.1 * buck::kAmps);
        CHECK(run(1.2, 24.0, 2.0) == rest); // back from it as from the start, with no windup
        CHECK(bench.high < 1.05 * buck::kVout);
    }

    TEST_CASE("the tick runs at compile time, and holds the rest point") {
        constexpr auto pwm = [] {
            Law<buck::kLoops, float> law;
            BuckMap<>::Output        out{};
            for (int k = 0; k < 20; ++k) {
                out = buck::tick(law, {.i = 10.0f, .v_in = 24.0f, .v_out = 12.0f});
            }
            return out;
        }();
        static_assert(!pwm.clipped && pwm.duties[0] > 0.0f && pwm.duties[0] < 0.95f);
        Law<buck::kLoops, float> law;
        law.track(0.0f, 12.0f, 12.0f, 10.0f); // at rest at 10 A
        CHECK(buck::tick(law, {.i = 10.0f, .v_in = 24.0f, .v_out = 12.0f}).duties[0] == doctest::Approx(0.5f));
    }

    TEST_CASE("the loops take over from a start-up sequencer without a bump") {
        Law<buck::kLoops, float> law;
        Bench<2, 1>              bench{};
        constexpr float          kLast = 0.4f;
        for (int k = 0; k < 2000; ++k) { // the duty ramped up by hand, to 9.6 V
            const auto  y = bench.reading(24.0);
            const float d = damp::min(kLast, kLast * static_cast<float>(k) / 1000.0f);
            law.track(BuckMap<>::inductor_voltage(y.v_in, y.v_out, d), static_cast<float>(buck::kVout), y.v_out, y.i);
            bench.run(test::buck_circuit(buck::kModel), ColVec{d}, buck::kTs);
        }
        const auto y = bench.reading(24.0);
        CHECK(buck::tick(law, y).duties[0] == doctest::Approx(kLast).epsilon(1e-3));
        bench.watch();
        for (int k = 0; k < 400; ++k) {
            bench.run(test::buck_circuit(buck::kModel), buck::tick(law, bench.reading(24.0)).duties, buck::kTs);
        }
        CHECK(bench.low > 9.5);
        CHECK(bench.high < 1.03 * buck::kVout);
        CHECK(bench.x[1] == doctest::Approx(buck::kVout).epsilon(1e-3));
    }

    TEST_CASE("one bad reading of the input opens the switch for a period, and leaves the loops as they were") {
        Law<buck::kLoops, float> law;
        Bench<2, 1>              bench{.x = buck::kModel.rest_point(buck::kVout).x, .d = ColVec{0.5}};
        const auto               run = [&](int periods) {
            bench.watch();
            for (int k = 0; k < periods; ++k) {
                bench.run(test::buck_circuit(buck::kModel), buck::tick(law, bench.reading(24.0)).duties, buck::kTs);
            }
        };
        run(1000);
        for (const float bad : {test::runtime_nan<float>(), test::runtime_inf<float>(), 0.0f}) {
            auto y = bench.reading(24.0);
            y.v_in = bad;
            const auto pwm = buck::tick(law, y);
            CHECK(pwm.clipped);
            CHECK(pwm.duties[0] == 0.0f);
            bench.run(test::buck_circuit(buck::kModel), pwm.duties, buck::kTs);
            run(1000);
            CHECK(bench.low > 0.98 * buck::kVout);
            CHECK(bench.high < 1.02 * buck::kVout);
            CHECK(bench.x[1] == doctest::Approx(buck::kVout).epsilon(1e-3));
        }
    }

    TEST_CASE("a buck's loops have the margins their designs promise, measured on the switched circuit") {
        // Each loop broken at its reading with a sine at the crossover and at the phase crossover that its design gives
        const auto measure = [](auto& law, const auto& margins, const auto& command, double amplitude, bool voltage) {
            const auto gain_at = [&](double omega) {
                constexpr int kWindow = 20000;
                const double  cycles = std::round(omega * buck::kTs * kWindow / (2.0 * kPi));
                Bench<2, 1>   bench{.x = buck::kModel.rest_point(buck::kVout).x, .d = ColVec{0.5}};
                LoopGain      gain{};
                law.reset();
                for (int k = -4000; k < kWindow; ++k) {
                    gain.angle = 2.0 * kPi * cycles * k / kWindow;
                    const double sine = amplitude * std::sin(gain.angle);
                    const auto   y = bench.reading(buck::kModel.v_in);
                    if (k >= 0) {
                        gain.add(static_cast<double>(voltage ? y.v_out : y.i), sine);
                    }
                    const auto pwm = buck::kMap.modulate({.v = command(y, static_cast<float>(sine))}, y);
                    law.back_calculate(pwm.v_sat);
                    bench.run(test::buck_circuit(buck::kModel), pwm.duties, buck::kTs);
                }
                return gain.value();
            };
            const auto crossover = gain_at(margins.gain_crossover);
            CHECK(std::abs(crossover) == doctest::Approx(1.0).epsilon(0.03));
            CHECK(std::abs(180.0 + (std::arg(crossover) * 180.0 / kPi) - margins.phase_margin) < 2.0); // in degrees: the map reads the output a sample late
            CHECK(std::abs((-20.0 * std::log10(std::abs(gain_at(margins.phase_crossover)))) - margins.gain_margin_db) < 0.3);
        };
        Law<buck::kCurrent, float> current; // alone, at 10 A
        measure(current, buck::kCurrent.margins, [&](const auto& y, float sine) { return current.step(10.0f, y.i + sine); }, 0.1, false);
        Law<buck::kLoops, float> loops;
        measure(loops, buck::kVoltage.margins, [&](const auto& y, float sine) { return loops.step(static_cast<float>(buck::kVout), y.v_out + sine, y.i); }, 0.02, true);
        // What the designs asked for
        CHECK(buck::kCurrent.margins.phase_margin == doctest::Approx(50.0).epsilon(1e-3));
        CHECK(buck::kVoltage.margins.phase_margin == doctest::Approx(60.0).epsilon(1e-3));
        CHECK(buck::kLoops.separation > 5.0);
    }

    TEST_CASE("an input too low for the output winds no integral up, where the law is told what the duty left of its command") {
        const auto peak = [](bool told) {
            static Law<buck::kLoops, float> law;
            law.reset();
            auto        model = buck::kModel;
            Bench<2, 1> bench{.x = model.rest_point(buck::kVout).x, .d = ColVec{0.5}};
            for (int k = 0; k < 3000; ++k) { // 1 ms at 24 V, 4 ms at 10 V, and 10 ms at 24 V again
                model.v_in = (k >= 200 && k < 1000) ? 10.0 : 24.0;
                if (k == 1000) {
                    bench.watch();
                }
                const auto y = bench.reading(model.v_in);
                const auto pwm = buck::kMap.modulate({.v = law.step(static_cast<float>(buck::kVout), y.v_out, y.i)}, y);
                if (told) {
                    law.back_calculate(pwm.v_sat);
                }
                bench.run(test::buck_circuit(model), pwm.duties, buck::kTs);
            }
            CHECK(bench.x[1] == doctest::Approx(buck::kVout).epsilon(1e-3));
            return bench.high;
        };
        CHECK(peak(true) < 1.05 * buck::kVout);
        CHECK(peak(false) > 2.0 * buck::kVout); // the input itself, and above it
    }

    TEST_CASE("the same two designs serve every DC-DC converter, on its model behind its map") {
        regulates<buck::kModel, BuckMap<>, 12.0>([](const auto& model) { return test::buck_circuit(model); });
        regulates<kBoost, BoostMap<>, 48.0>([](const auto& model) { return test::boost_circuit(model); });
        regulates<kBuckBoost, BuckBoostMap<>, 24.0>([](const auto& model) { return test::buck_boost_circuit(model); });
        regulates<kFourSwitch, FourSwitchBuckBoostMap<>, 24.0>([](const auto& model) { return test::four_switch_circuit(model); });
        regulates<kCuk, BuckBoostMap<>, 24.0>([](const auto& model) { return test::cuk_circuit(model); });
        regulates<kSepic, BuckBoostMap<>, 24.0>([](const auto& model) { return test::sepic_circuit(model); });
        regulates<kZeta, BuckBoostMap<>, 24.0>([](const auto& model) { return test::zeta_circuit(model); });
    }

    TEST_CASE("with two inductors the loop on the first one's current holds, the one on the second's does not, and close_loop says which") {
        // At 36 V out of 24 V and 7 A. The coupling capacitor resonates with the inductors, and the map, which takes it for
        // a constant voltage, leaves the loop to damp it
        const auto both = []<typename Model>(const Model& model, const auto& circuit) {
            const auto               at = model.rest_point(36.0);
            constexpr BuckBoostMap<> map{};
            for (const size_t which : {size_t{0}, size_t{1}}) {
                CAPTURE(which);
                const auto behind = [&](const ColVec<4>& x, const ColVec<1>& v) { return model(x, map.as<double>().modulate({.v = v[0]}, {.i = 0.0, .v_in = model.v_in, .v_out = x[3]}).duties); };
                const auto reads = [&](const ColVec<4>& x, const ColVec<1>& /*v*/) { return ColVec{x[which]}; };
                const auto plant = design::linearize(behind, reads, design::OperatingPoint{.x = at.x, .u = ColVec{0.0}});
                const auto current = current_loop(which == 0 ? model.L1 : model.L2);
                const auto closed = design::close_loop(plant, current, design::InputDelay{kTs});
                REQUIRE(plant.success);
                REQUIRE(current.success);
                CHECK(closed.status == (which == 0 ? design::DesignStatus::ok : design::DesignStatus::not_stabilizable));

                PIController<float> law{damp::as<float>(current)};
                Bench<4, 1>         bench{.x = at.x, .d = at.u};
                double              off = 0.0; // the coupling capacitor's voltage from its rest, in the last quarter
                for (int k = 0; k < 4000; ++k) {
                    const auto  y = bench.reading(model.v_in);
                    const float i = static_cast<float>(bench.x[which]);
                    const auto  pwm = map.modulate({.v = law.step(static_cast<float>(1.02 * at.x[which]), i)}, y);
                    law.back_calculate(pwm.v_sat);
                    bench.run(circuit, pwm.duties, kTs);
                    off = (k < 3000) ? 0.0 : damp::max(off, std::abs(bench.x[2] - at.x[2]) / at.x[2]);
                }
                if (which == 0) {
                    CHECK(off < 0.05);
                } else {
                    CHECK(off > 0.5);
                }
            }
        };
        both(kCuk, test::cuk_circuit(kCuk));
        both(kSepic, test::sepic_circuit(kSepic));
        both(kZeta, test::zeta_circuit(kZeta));
    }

    TEST_CASE("a totem-pole corrector draws a sine from the line, and holds its bus through load steps, a sag, and an overload") {
        pfc::Corrector law;
        for (int k = 0; k < 10; ++k) {
            static_cast<void>(law.line.step(static_cast<float>(pfc::kRms * pfc::kRms)));
        }
        ColVec    x{0.0, pfc::kVbus};
        ColVec<2> d{0.5, 0.0};
        struct Cycle {
            double low{1e9};   // of the bus
            double high{0.0};  // of the bus
            double peak{0.0};  // of the line's current
            double error{0.0}; // the largest, of the current over a period
            double power{0.0};
            double rms{0.0}; // of the line's current
        };
        const auto run = [&](double load, double rms, int cycles) { // the last of them
            Cycle c{};
            for (int k = 0; k < cycles * pfc::kCycle; ++k) {
                if (k % pfc::kCycle == 0) {
                    c = Cycle{};
                }
                const auto line = [&](double at) { return numbers::sqrt2_v<double> * rms * std::sin(2.0 * kPi * ((k % pfc::kCycle) + at) / pfc::kCycle); };
                const auto pwm = law.step({.i = static_cast<float>(x[0]), .v_ac = static_cast<float>(line(0.0)), .v_dc = static_cast<float>(x[1]), .positive = k % pfc::kCycle < pfc::kCycle / 2});
                const auto period = test::switched_period<1>(test::totem_pole_circuit(pfc::kParts, line(0.5), load), x, d, pfc::kTs);
                x = period.x;
                d = damp::as<double>(pwm.duties);
                c.low = damp::min(c.low, x[1]);
                c.high = damp::max(c.high, x[1]);
                c.peak = damp::max(c.peak, std::abs(x[0]));
                c.error = damp::max(c.error, std::abs(period.average[0] - (static_cast<double>(law.conductance) * line(0.5))));
                c.power += line(0.5) * period.average[0] / pfc::kCycle;
                c.rms += period.average[0] * period.average[0] / pfc::kCycle;
            }
            c.rms = std::sqrt(c.rms);
            return c;
        };

        const Cycle full = run(3000.0, 230.0, 8);
        CHECK(full.power == doctest::Approx(3000.0).epsilon(1e-2));
        CHECK(full.power / (230.0 * full.rms) > 0.9999); // the power factor
        CHECK(full.error < 0.3);                         // of 18.4 A, and at the crossing
        CHECK(full.low > 391.0);                         // the ripple of the power, 3 kW/(2ω·C·V) = 8 V
        CHECK(full.high < 409.0);

        const Cycle off = run(1000.0, 230.0, 1); // 2 kW off, and on
        CHECK(off.high < 445.0);
        CHECK(run(3000.0, 230.0, 8).power == doctest::Approx(3000.0).epsilon(5e-3));

        const Cycle sag = run(3000.0, 184.0, 1); // the same power at 80 % of the line, which needs 23 A of the 24 A
        CHECK(sag.low > 375.0);
        CHECK(sag.peak < 1.01 * pfc::kAmps);
        const Cycle low_line = run(3000.0, 184.0, 7);
        CHECK(low_line.power == doctest::Approx(3000.0).epsilon(5e-3));
        CHECK(low_line.power / (184.0 * low_line.rms) > 0.999);

        const Cycle overload = run(4600.0, 230.0, 2); // for 40 ms: the line gives 3.9 kW at 24 A, and the bus the rest
        CHECK(overload.peak < 1.01 * pfc::kAmps);
        CHECK(overload.peak > 0.99 * pfc::kAmps);
        CHECK(overload.low > 325.3); // above the line's peak, or the diodes would conduct past any control
        double high = 0.0;
        for (int k = 0; k < 8; ++k) { // and no windup after it
            high = damp::max(high, run(3000.0, 230.0, 1).high);
        }
        CHECK(high < 415.0);
        CHECK(x[1] == doctest::Approx(pfc::kVbus).epsilon(0.01));
    }

    TEST_CASE("a half and a full bridge hold a coil's current, and come back at once from one that the bus cannot drive") {
        static constexpr double kL = 1e-3;
        static constexpr double kR = 1.0;
        static constexpr double kBus = 48.0;
        static constexpr double kPeriod = 50e-6;
        static constexpr auto   kCoil = design::pid(
            TransferFunction{.num = {1.0}, .den = {kL, kR}}, kPeriod,
            design::LoopShape{.crossover = 7e3, .phase_margin = 50.0, .mode = PIDMode::PI}, design::InputDelay{kPeriod}
        );
        const auto holds = [](const auto& bridge, double most) { // the largest voltage of the bridge
            Law<kCoil, float> law;
            ColVec<1>         x{};
            ColVec<1>         d{0.5};
            const auto        run = [&](double amps, double ms) {
                for (int k = 0; k < static_cast<int>(std::lround(ms * 1e-3 / kPeriod)); ++k) {
                    const float next = bridge(law, static_cast<float>(amps), static_cast<float>(x[0]));
                    x = test::switched_period<1>([&](const ColVec<1>& i, const test::Switch& q) { return ColVec{((q[0] ? most : -most) - (kR * i[0])) / kL}; }, x, d, kPeriod).x;
                    d[0] = static_cast<double>(next);
                }
                return x[0];
            };
            CHECK(run(10.0, 5.0) == doctest::Approx(10.0).epsilon(1e-2));
            CHECK(run(-10.0, 5.0) == doctest::Approx(-10.0).epsilon(1e-2));
            CHECK(run(2.0 * most, 20.0) == doctest::Approx(most).epsilon(0.05)); // the whole bus across the coil
            CHECK(run(10.0, 2.0) == doctest::Approx(10.0).epsilon(1e-2));
        };
        holds([](auto& law, float i_ref, float i) {
            constexpr HalfBridgeMap<> map{.duty_limits = {.lower = 0.0f, .upper = 1.0f}};
            const auto                pwm = map.modulate({.v = law.step(i_ref, i)}, {.i = i, .v_dc = static_cast<float>(kBus)});
            law.back_calculate(pwm.v_sat);
            return pwm.duties[0];
        }, 0.5 * kBus);
        holds([](auto& law, float i_ref, float i) {
            constexpr BipolarHBridges<1> map{};
            const auto                   pwm = map.modulate(ColVec{law.step(i_ref, i)}, {.i = {i}, .v_dc = static_cast<float>(kBus)});
            law.back_calculate(pwm.v_sat[0]);
            return pwm.duties[0];
        }, kBus);
    }

    TEST_CASE("a three-phase converter holds its currents on a grid, and a bus too low for them winds nothing up") {
        struct Run {
            double largest{0.0}; // the largest current
            double error{0.0};   // at the end
            double mid{0.0};     // the midpoint at the end, from half the bus
        };
        const auto runs = []<typename Bridge>(grid::Converter<Bridge> law) {
            constexpr bool   kThree = damp::is_same_v<Bridge, grid::ThreeLevel>;
            constexpr size_t NX = kThree ? 4 : 3;
            constexpr size_t NQ = kThree ? 6 : 3;
            ColVec<NX>       x{};
            ColVec<NQ>       d{};
            for (size_t j = 0; j < NQ; ++j) { // no voltage
                d[j] = kThree ? (j < 3 ? 0.0 : 1.0) : 0.5;
            }
            double bus = 700.0;
            int    tick = 0;
            if constexpr (kThree) {
                x[3] = 330.0; // 20 V low
            }
            const auto run = [&](double amps, double v_dc, double ms) {
                if constexpr (kThree) {
                    x[3] += 0.5 * (v_dc - bus); // the two capacitors share a step of the bus
                }
                bus = v_dc;
                Run out{};
                for (const int end = tick + static_cast<int>(std::lround(ms * 1e-3 / grid::kTs)); tick < end; ++tick) {
                    const auto      angle = [&](double at) { return 2.0 * kPi * grid::kHz * (tick + at) * grid::kTs; };
                    const auto      phases = [&](double at) { return inverse_clarke_transform(AlphaBeta<double>{.alpha = grid::kPeak * std::cos(angle(at)), .beta = grid::kPeak * std::sin(angle(at))}); };
                    const ColVec<3> i{x[0], x[1], x[2]};
                    const auto      i_dq = clarke_park_transform(i, angle(0.0));
                    out.largest = damp::max(out.largest, i_dq.abs());
                    out.error = std::hypot(i_dq.d - amps, i_dq.q);
                    grid::Readings y{.v_grid = damp::as<float>(phases(0.0)), .i = damp::as<float>(i), .v_dc = static_cast<float>(v_dc), .v_mid = 0.0f};
                    if constexpr (kThree) {
                        y.v_mid = static_cast<float>(x[3]);
                    }
                    const auto pwm = law.step({.d = static_cast<float>(amps), .q = 0.0f}, y);
                    if constexpr (kThree) {
                        x = test::switched_period<3>(test::three_level_circuit(grid::kParts, v_dc, phases(0.5)), x, d, grid::kTs).x;
                        out.mid = x[3] - (0.5 * v_dc);
                    } else {
                        x = test::switched_period<3>(test::two_level_circuit(grid::kParts, v_dc, phases(0.5)), x, d, grid::kTs).x;
                    }
                    d = damp::as<double>(pwm.duties);
                }
                return out;
            };
            static_cast<void>(run(0.0, 700.0, 10.0));
            // 30 A into the grid, out of it, and into it again from a bus whose V_dc/√3, 329 V, hardly exceeds the grid's 325 V
            return array<Run, 4>{run(30.0, 700.0, 20.0), run(-30.0, 700.0, 20.0), run(30.0, 570.0, 20.0), run(30.0, 700.0, 20.0)};
        };
        const auto holds = [&](const auto& law) {
            const auto out = runs(law);
            for (const Run& r : out) {
                CHECK(r.error < 0.3);
                CHECK(std::abs(r.mid) < 10.0);
            }
            CHECK(out[0].largest < 1.1 * 30.0);
            CHECK(out[1].largest < 1.25 * 30.0); // after a step of 60 A
            CHECK(out[2].largest < 1.1 * 30.0);
            CHECK(out[3].largest < 1.1 * 30.0);
        };
        holds(grid::Converter<grid::TwoLevel>{});
        holds(grid::Converter<grid::ThreeLevel>{});

        grid::Converter<grid::TwoLevel> deaf{};
        deaf.told = false;
        CHECK(runs(deaf)[2].largest > 2.0 * 30.0);
    }
}
