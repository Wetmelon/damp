// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// damp::law_crc and analysis::write_report: the checksum's bytes as its Doxygen defines them, the
// same value under constant evaluation and at run time, each family's report, its checks passing
// and failing, and the comparison with a committed copy, in float and double.

#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "damp/analysis/design_report.hpp"
#include "damp/control.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"

using namespace damp;

namespace {

constexpr double kTs = 0.01; // [s]

constexpr auto kPi = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs, design::ActuatorLimits{.lower = {0.0}, .upper = {100.0}});
constexpr auto kPiRetuned = design::pid(design::Parallel{.Kp = 2.001, .Ki = 5.0}, kTs, design::ActuatorLimits{.lower = {0.0}, .upper = {100.0}});

// A first-order lag 1/(s + 1), and the same lag sampled at 0.1 s
constexpr StateSpace                        kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr StateSpace<1, 1, 1, double, 1, 1> kSampled{.A = Matrix{{0.9}}, .B = Matrix{{0.1}}, .C = Matrix{{1.0}}, .Ts = 0.1};

constexpr auto kLqr = design::state_feedback(kSampled, design::LQRCost{.Q = 1.0, .R = 1.0});
constexpr auto kLqgi = design::state_feedback(
    kSampled, design::LQRCost{.Q = 1.0, .R = 1.0}, design::KalmanNoise{.Q = 0.01, .R = 0.1}, design::IntegralAction{.Q = 2.0}, design::TrackedOutputs{}
);
constexpr auto kKalman = design::kalman(kSampled, design::KalmanNoise{.Q = 0.01, .R = 0.1});
constexpr auto kNotch = design::notch({.center = 50.0, .Q = 5.0}, 1e-3);
constexpr auto kLowPass = design::lowpass<4>({.cutoff = 20.0}, 1e-3);

constexpr auto pi_at(double p) {
    return design::pid(design::Parallel{.Kp = 1.0 + p, .Ki = 4.0 + (2.0 * p)}, kTs, design::ActuatorLimits{.lower = {-10.0}, .upper = {10.0}});
}
constexpr auto kTable = design::schedule({0.0, 1.0, 3.0}, pi_at);

// A DC motor, its angle held at y_ref inside ±6 V
constexpr StateSpace kMotor{.A = Matrix{{0.0, 1.0}, {0.0, -10.0}}, .B = Matrix{{0.0}, {20.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};
constexpr auto       kMpc = design::mpc<10, 3>(
    kMotor, 0.02, design::MPCCost{.Qy = diag(100.0, 0.0), .Rdu = 1e-4}, design::ActuatorLimits{.lower = {-6.0}, .upper = {6.0}}, design::TrackedOutputs{{0}}
);

// The PI with a term beside it, the same with the term retuned, and with a second term
constexpr auto kLead = design::lead_lag({.K = 2.0, .z = 1.0, .p = 5.0}, kTs);
constexpr auto kSum = design::augment(kPi, kLead);
constexpr auto kSumRetuned = design::augment(kPi, design::lead_lag({.K = 2.5, .z = 1.0, .p = 5.0}, kTs));
constexpr auto kSumOfTwo = design::augment(kPi, kLead, kLead);

// The families beside PID, LQ, and MPC
constexpr StateSpace kFastLag{.A = Matrix{{-10.0}}, .B = Matrix{{10.0}}, .C = Matrix{{1.0}}};
constexpr auto       kPr = design::pr(
    {.Kp = 1.0, .Ki = 50.0, .frequency = 50.0, .bandwidth = 5.0}, 1e-4, design::Harmonics{1, 5}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}
);
constexpr auto kSmc = design::smc({.lambda = 20.0, .k = 5.0, .b0 = 1.0, .phi = 0.05}, 1e-3);
constexpr auto kStsmc = design::stsmc({.k1 = 2.0, .k2 = 2.25, .b0 = 1.0, .lambda = 5.0}, 1e-3);
constexpr auto kEsc = design::esc({.dither_amplitude = 0.05, .dither_omega = 250.0, .gain = 60.0, .lowpass_omega = 50.0}, 1e-3, design::OptimumLimits{.lower = {0.0}, .upper = {2.0}});
constexpr auto kRepetitive = design::repetitive({.frequency = 50.0, .gain = 0.5}, 1e-4, design::BinomialFilter{.half_width = 2});
constexpr auto kSmith = design::smith_predictor(design::FOPDT{.K = 1.0, .tau = 2.0}, 0.1, design::InputDelay<12>{1.05}, design::SIMC{.tau_c = 1.0});
constexpr auto kAdrc = design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 50.0, .b0 = 2.0}, 1e-3);
constexpr auto kEso = design::eso<2>({.bandwidth = 50.0, .b0 = 2.0}, 1e-3);
constexpr auto kDob = design::dob(kFastLag, 0.01, design::DOBSpec{.bandwidth = 20.0}, design::DisturbanceLimits{.lower = {-3.0}, .upper = {3.0}});
constexpr auto kInnovationDob = design::innovation_dob({.bandwidth = 70.0}, 1e-3);
constexpr auto kMhe = design::mhe<4>(kSampled, design::KalmanNoise{.Q = 0.01, .R = 0.1}, design::StateLimits{.states = {0}, .lower = {0.0}, .upper = {2.0}});
constexpr auto kPll = design::pll({.frequency = 50.0, .omega_n = 60.0, .damping_ratio = 0.7}, 1e-4, design::FrequencyLimits{.lower = 45.0, .upper = 55.0});
constexpr auto kEskf = design::eskf_imu(design::AttitudeNoise{.gyro_density = 0.003, .gyro_bias_walk = 1e-4, .accel_std = 0.3});

// Designs made of others, an explicit MPC, an adaptive law, and the estimators without a model
constexpr auto kSmooth = design::lowpass_1st({.cutoff = 5.0}, kTs);
constexpr auto kPrefiltered = design::prefilter(kPi, kSmooth);
constexpr auto kInSeries = design::series(kPi, kSmooth);
constexpr auto kFed = design::feedforward(kPi, 0.5);
constexpr auto kNested = design::cascade(design::pid(design::Parallel{.Kp = 0.5, .Ki = 0.1}, 0.05), kPi, design::InnerTicks{5});
constexpr auto kOnline = design::mpc<10, 1>(kLag, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 1e-3}, design::ActuatorLimits{.lower = -2.0, .upper = 2.0}, design::TrackedOutputs{});
constexpr auto kExplicit = design::explicit_mpc<8, 8>(
    kOnline,
    design::ExplicitRange{.state = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}, .input = Bounds{.lower = ColVec{-2.0}, .upper = ColVec{2.0}}, .reference = Bounds{.lower = ColVec{-1.0}, .upper = ColVec{1.0}}}
);
constexpr auto kAdaptive = design::adaptive(2.0, [](double gain) {
    return design::pid(StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{gain}}, .C = Matrix{{1.0}}}, kTs, design::LoopShape{.crossover = 4.0});
});
constexpr auto kRls = design::rls<2>({.memory = 0.5, .p0 = 100.0}, kTs);

// A PI shaped on the lag, without and with a Require, which carries its margins
constexpr auto kShaped = design::pid(kLag, kTs, design::LoopShape{.crossover = 2.0, .phase_margin = 60.0});
constexpr auto kRequired = design::pid(kLag, kTs, design::LoopShape{.crossover = 2.0, .phase_margin = 60.0}, design::Require{.phase_margin = 30});

/** @brief The bytes law_crc covers, built by hand as its Doxygen says. */
struct Bytes {
    std::vector<unsigned char> b{};

    void u32(uint32_t v) {
        for (int i = 0; i < 4; ++i) {
            b.push_back(static_cast<unsigned char>((v >> (8 * i)) & 0xFFU));
        }
    }
    template<typename T>
    void number(T v) {
        if constexpr (sizeof(T) == 4) {
            u32(damp::bit_cast<uint32_t>(v));
        } else {
            const auto bits = damp::bit_cast<uint64_t>(v);
            u32(static_cast<uint32_t>(bits & 0xFFFFFFFFU));
            u32(static_cast<uint32_t>(bits >> 32U));
        }
    }
    template<typename T>
    void box(T lower, T upper) { // a Bounds<1>: two 1 × 1 vectors
        u32(1);
        u32(1);
        number(lower);
        u32(1);
        u32(1);
        number(upper);
    }
};

/** @brief The report's line that starts with @p key, without its indent. */
std::string line_of(const std::string& report, const std::string& key) {
    std::istringstream is(report);
    for (std::string line; std::getline(is, line);) {
        const auto at = line.find_first_not_of(' ');
        if (at != std::string::npos && line.compare(at, key.size(), key) == 0) {
            return line.substr(at);
        }
    }
    return {};
}

/** @brief law_crc as the report writes it. */
std::string hex(uint32_t v) {
    char buf[16]{};
    std::snprintf(buf, sizeof(buf), "0x%08X", static_cast<unsigned>(v));
    return buf;
}

} // namespace

TEST_SUITE("Design report") {
    TEST_CASE("law_crc is CRC-32/ISO-HDLC: its check value") {
        constexpr unsigned char digits[] = {'1', '2', '3', '4', '5', '6', '7', '8', '9'};
        static_assert(damp::detail::crc32(digits, 9) == 0xCBF43926U);
        CHECK(damp::detail::crc32(digits, 9) == 0xCBF43926U);
    }

    TEST_CASE_TEMPLATE("law_crc covers the bytes its Doxygen lists, in order", T, double, float) {
        // A PIDResult: its gains, its limits, Ts, success, and status, and nothing for the point and the fade it leaves out
        const auto g = kPi.gains.as<T>();
        Bytes      bytes{};
        for (const T v : {g.Kp, g.Ki, g.Kd, g.tracking_time, g.b, g.c, g.Tf}) {
            bytes.number(v);
        }
        const T top = damp::numeric_limits<T>::max();
        bytes.box(T{0}, T{100});
        bytes.box(-top, top);
        bytes.box(-top, top);
        bytes.number(static_cast<T>(kTs));
        bytes.u32(1); // success
        bytes.u32(0); // DesignStatus::ok
        CHECK(bytes.b.size() == damp::detail::law_crc_of<T>(kPi).bytes);
        CHECK(damp::detail::crc32(bytes.b.data(), bytes.b.size()) == law_crc<T>(kPi));
    }

    TEST_CASE("law_crc is one constant of the type, the same at run time, and moves with a gain and with the scalar") {
        constexpr uint32_t kPiCrc = law_crc<float>(kPi);
        static_assert(kPiCrc == law_crc<float>(kPi));
        static_assert(law_crc<float>(kPi) != law_crc<double>(kPi));
        static_assert(law_crc<float>(kPi) != law_crc<float>(kPiRetuned));
        // every family the report names has one under constant evaluation
        static_assert(law_crc<float>(kLqr) != 0U && law_crc<float>(kLqgi) != 0U && law_crc<float>(kKalman) != 0U);
        static_assert(law_crc<float>(kNotch) != 0U && law_crc<float>(kLowPass) != 0U && law_crc<float>(kTable) != 0U && law_crc<float>(kMpc) != 0U);
        // a result with margins checks the result alone
        static_assert(law_crc<float>(kRequired) == law_crc<float>(kShaped));
        // A sum's terms, one or more, are each in it.
        static_assert(law_crc<float>(kSum) != law_crc<float>(kSumRetuned) && law_crc<float>(kSum) != law_crc<float>(kSumOfTwo));

        const auto* volatile res = &kPi; // at run time, from the same result
        CHECK(law_crc<float>(*res) == kPiCrc);
    }

    TEST_CASE_TEMPLATE("A PID's report: its gains, limits, checksum, loop, and checks", T, double, float) {
        std::ostringstream os;
        CHECK(analysis::write_report<T>(os, "speed", kPi, kLag, design::Require{.phase_margin = 30}));
        const std::string r = os.str();
        CHECK(line_of(r, "law speed") == std::string("law speed (in ") + (sizeof(T) == 4 ? "float" : "double") + ")");
        CHECK(line_of(r, "design:") == "design: design::pid");
        CHECK(line_of(r, "Kp =") == "Kp = 2");
        CHECK(line_of(r, "Ki =") == "Ki = 5");
        CHECK(line_of(r, "actuator:") == "actuator: [0, 100]");
        CHECK(line_of(r, "integral:") == "integral: [-unbounded, unbounded]");
        CHECK(line_of(r, "checksum:") == "checksum: law_crc " + hex(law_crc<T>(kPi)) + " over " + std::to_string(damp::detail::law_crc_of<T>(kPi).bytes) + " bytes");
        CHECK(line_of(r, "PASS closed-loop") == "PASS closed-loop poles inside the unit circle");
        CHECK(line_of(r, "PASS margins meet") == "PASS margins meet Require: phase margin >= 30 deg");
        CHECK(line_of(r, "FAIL").empty());

        // the deployed value is exact in T: Ts reads back to the float or double the law holds
        const std::string ts = line_of(r, "sample time [s] =").substr(18);
        CHECK(static_cast<T>(std::stod(ts)) == static_cast<T>(kTs));

        std::ostringstream again;
        CHECK(analysis::write_report<T>(again, "speed", kPi, kLag, design::Require{.phase_margin = 30}));
        CHECK(again.str() == r);
    }

    TEST_CASE("a loop is written as matrices too, which another tool closes again") {
        std::ostringstream   os;
        constexpr StateSpace kStore{.A = Matrix{{1.0}}, .B = Matrix{{0.5}}, .C = Matrix{{1.0}}, .Ts = 0.25};
        CHECK(analysis::write_report<double>(os, "gain", design::state_feedback(kStore, design::LQRCost{.Q = 1.0, .R = 0.0}), kStore));
        const std::string r = os.str();
        CHECK(line_of(r, "this loop as matrices") == "this loop as matrices, at a period of 0.25 s:");
        CHECK(line_of(r, "plant [A B; C 0]") == "plant [A B; C 0], states 1 = [[1, 0.5], [1, 0]]");
        CHECK(line_of(r, "law [A B; C D]") == "law [A B; C D], states 0, references 0 = [[-2]]"); // R = 0: deadbeat, K = A/B
    }

    TEST_CASE("a law without a period closes on the continuous plant as it is") {
        std::ostringstream os;
        CHECK(analysis::write_report<double>(os, "servo", design::state_feedback(kMotor, design::LQRCost{.Q = diag(100.0, 1.0), .R = 1.0}), kMotor));
        CHECK(line_of(os.str(), "closed-loop poles on the plant") == "closed-loop poles on the plant (2):");
        CHECK(line_of(os.str(), "PASS closed-loop") == "PASS closed-loop poles in the left half-plane");
        CHECK(line_of(os.str(), "plant [A B; C 0]").rfind("plant [A B; C 0], states 2 = [[0, 1, 0], [0, -10, 20], ", 0) == 0);
    }

    TEST_CASE("A margin the loop misses fails its check, and the report says so") {
        std::ostringstream os;
        CHECK_FALSE(analysis::write_report<float>(os, "speed", kPi, kLag, design::Require{.phase_margin = 80}));
        CHECK(line_of(os.str(), "FAIL margins meet") == "FAIL margins meet Require: phase margin >= 80 deg");
    }

    TEST_CASE("A design that carries its margins is checked against the margins the report computes") {
        std::ostringstream os;
        CHECK(analysis::write_report<float>(os, "speed", kRequired, kLag));
        CHECK(line_of(os.str(), "PASS margins the design carries").rfind("PASS margins the design carries (its Require) agree", 0) == 0);
    }

    TEST_CASE_TEMPLATE("Each family's report: an LQ law, a filter, a schedule, an MPC, and the filters' sections", T, double, float) {
        std::ostringstream os;
        CHECK(analysis::write_report<T>(os, "lqr", kLqr, kSampled));
        CHECK(analysis::write_report<T>(os, "lqgi", kLqgi, kSampled));
        CHECK(analysis::write_report<T>(os, "kalman", kKalman));
        CHECK(analysis::write_report<T>(os, "table", kTable));
        CHECK(analysis::write_report<T>(os, "mpc", kMpc, kMotor));
        CHECK(analysis::write_report<T>(os, "notch", kNotch));
        CHECK(analysis::write_report<T>(os, "lowpass", kLowPass));
        const std::string r = os.str();
        CHECK(line_of(r, "design: design::state_feedback, LQR") == "design: design::state_feedback, LQR");
        CHECK(line_of(r, "design: design::state_feedback, LQGI") == "design: design::state_feedback, LQGI");
        CHECK(line_of(r, "design: design::kalman") == "design: design::kalman");
        CHECK(line_of(r, "M (innovation)") != "");
        CHECK(line_of(r, "Q (density)") == ""); // a filter with a model lists its gains, not an error-state filter's noise
        CHECK(line_of(r, "PASS error poles") == "PASS error poles inside the unit circle");
        CHECK(line_of(r, "design: design::schedule") == "design: design::schedule, 3 points");
        CHECK(line_of(r, "point 2 at") == "point 2 at 3:");
        CHECK(line_of(r, "QP:") == "QP: 10 steps predicted, 3 moves, 3 decision variables, 3 two-sided rows, at most 90 iterations a tick");
        CHECK(line_of(r, "actuator: [-6, 6]") == "actuator: [-6, 6]");
        CHECK(line_of(r, "section 1:") == "section 1:");
        CHECK(line_of(r, "FAIL").empty());

        // K reads back to the gain the law holds in T
        const std::string k = r.substr(r.find("K (1 x 1):") + 10);
        CHECK(static_cast<T>(std::stod(k)) == static_cast<T>(kLqr.K(0, 0)));
    }

    TEST_CASE("a schedule's report has the loop at each of its points, on the plant there") {
        const auto         plant_at = [](double p) { return StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0 / (1.0 + p)}}, .C = Matrix{{1.0}}}; };
        std::ostringstream os;
        CHECK(analysis::write_report<float>(os, "table", kTable, plant_at, design::Require{.phase_margin = 45}));
        const std::string r = os.str();
        for (size_t i = 0; i < 3; ++i) {
            const std::string at = " (point " + std::to_string(i) + ")";
            CHECK(r.find("PASS closed-loop poles inside the unit circle" + at) != std::string::npos);
            CHECK(r.find("PASS margins meet Require: phase margin >= 45 deg" + at) != std::string::npos);
            // the margins of that point's own loop
            const auto m = design::loop_margins(plant_at(kTable.points(i, 0)), kTable.designs[i]);
            CHECK(r.substr(r.find("point " + std::to_string(i) + " at")).find("phase margin " + analysis::detail::rounded(m.phase_margin)) != std::string::npos);
        }
        // a point that misses is named
        os.str("");
        CHECK_FALSE(analysis::write_report<float>(os, "table", kTable, [](double p) { return StateSpace{.A = Matrix{{p - 1.5}}, .B = Matrix{{1e-3}}, .C = Matrix{{1.0}}}; }));
        CHECK(os.str().find("PASS closed-loop poles inside the unit circle (point 0)") != std::string::npos);
        CHECK(os.str().find("FAIL closed-loop poles inside the unit circle (point 2)") != std::string::npos);
    }

    TEST_CASE("a schedule's report has the loop between its points, with the gains its law runs there") {
        // The halfway gains of each family are those of its law at the same value of the variable
        const auto lag_at = [](double p) { return StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0 / (1.0 + p)}}, .C = Matrix{{1.0}}}; };
        {
            Law<kTable, double>::Dense law{kTable};
            REQUIRE(law.set_schedule(0.5));
            const auto mid = analysis::detail::halfway(kTable.designs[0], kTable.designs[1]);
            CHECK(mid.gains.Kp == doctest::Approx(law.gains().Kp).epsilon(1e-12));
            CHECK(mid.gains.Ki == doctest::Approx(law.gains().Ki).epsilon(1e-12));
            std::ostringstream os;
            CHECK(analysis::write_report<float>(os, "table", kTable, lag_at, design::Require{.phase_margin = 45}));
            const std::string between = os.str().substr(os.str().find("halfway between points 0 and 1, at 0.5:"));
            CHECK(between.find("phase margin " + analysis::detail::rounded(design::loop_margins(lag_at(0.5), mid).phase_margin)) != std::string::npos);
            CHECK(os.str().find("PASS margins meet Require: phase margin >= 45 deg (halfway between points 1 and 2)") != std::string::npos);
        }
        // A plant that is unstable only between the points fails there, and there alone
        {
            std::ostringstream os;
            CHECK_FALSE(analysis::write_report<float>(os, "table", kTable, [&](double p) { return StateSpace{.A = Matrix{{p == 2.0 ? 50.0 : -1.0}}, .B = lag_at(p).B, .C = Matrix{{1.0}}}; }));
            CHECK(os.str().find("PASS closed-loop poles inside the unit circle (point 2)") != std::string::npos);
            CHECK(os.str().find("PASS closed-loop poles inside the unit circle (halfway between points 0 and 1)") != std::string::npos);
            CHECK(os.str().find("FAIL closed-loop poles inside the unit circle (halfway between points 1 and 2)") != std::string::npos);
        }
        // An LQG: its gain, its target's maps, and its filter
        constexpr auto mass_at = [](double m) { return StateSpace{.A = Matrix{{0.0, 1.0}, {0.0, -0.1 / m}}, .B = Matrix{{0.0}, {1.0 / m}}, .C = Matrix{{1.0, 0.0}}}; };
        {
            static constexpr auto lqg = design::schedule({1.0, 3.0}, [&](double m) {
                return design::state_feedback(mass_at(m), 0.01, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1}, design::KalmanNoise{.Q = diag(1e-4, 1.0), .R = 1e-4}, design::TrackedOutputs{});
            });
            static_assert(lqg.success);
            Law<lqg, double>::Dense law{lqg};
            REQUIRE(law.set_schedule(2.0));
            const auto mid = analysis::detail::halfway(lqg.designs[0], lqg.designs[1]);
            CHECK((mid.K - law.gains()).norm() < 1e-12);
            CHECK((mid.target.target_y_ref - law.target.target_y_ref).norm() < 1e-12);
            CHECK((mid.estimator.sys.A - law.estimator.model().A).norm() < 1e-12);
            std::ostringstream os;
            CHECK(analysis::write_report<float>(os, "lqg", lqg, mass_at));
            CHECK(os.str().find("PASS closed-loop poles inside the unit circle (halfway between points 0 and 1)") != std::string::npos);
        }
        // A filter's own table, which needs no plant
        {
            const auto         filters = design::schedule({1.0, 3.0}, [&](double m) { return design::kalman(mass_at(m), 0.01, design::KalmanNoise{.Q = diag(1e-4, 1.0), .R = 1e-4}); });
            std::ostringstream os;
            CHECK(analysis::write_report<float>(os, "filter", filters));
            CHECK(os.str().find("PASS error poles inside the unit circle (halfway between points 0 and 1)") != std::string::npos);
        }
        // An MPC's law runs one design, past the boundary by the hysteresis
        {
            const auto mpc = design::schedule({1.0, 3.0}, [&](double m) { return design::mpc<10, 3>(mass_at(m), 0.05, design::MPCCost{}); }, design::SwitchHysteresis{.margin = 0.25});
            REQUIRE(mpc.success);
            std::ostringstream os;
            CHECK(analysis::write_report<float>(os, "mpc", mpc, mass_at));
            CHECK(os.str().find("point 0's design where it gives way to point 1's, at 2.25:") != std::string::npos);
            CHECK(os.str().find("point 1's design where it gives way to point 0's, at 1.75:") != std::string::npos);
        }
    }

    TEST_CASE("a nonlinear MPC's report has its law near the point, its limits, and its point") {
        struct Lever {
            constexpr ColVec<2, double> operator()(const ColVec<2, double>& x, const ColVec<1, double>& u) const { return {x[1], damp::sin(x[0]) + u[0]}; }
            constexpr ColVec<2, float>  operator()(const ColVec<2, float>& x, const ColVec<1, float>& u) const { return {x[1], damp::sin(x[0]) + u[0]}; }
        };
        constexpr auto     kPlan = design::nmpc<8>(Lever{}, 0.05, design::LQRCost{.Q = diag(10.0, 1.0), .R = 0.1}, design::OperatingPoint{.x = {0.0, 0.0}, .u = 0.0}, design::ActuatorLimits{.lower = -2.0, .upper = 2.0});
        std::ostringstream os;
        CHECK(analysis::write_report<float>(os, "lever", kPlan));
        CHECK(line_of(os.str(), "design:") == "design: design::nmpc");
        CHECK(line_of(os.str(), "actuator:") == "actuator: [-2, 2]");
        CHECK(line_of(os.str(), "K (near the operating point") != "");
    }

    TEST_CASE_TEMPLATE("Each further family's report: its name, its values, and a checksum that moves with a gain", T, double, float) {
        std::ostringstream os;
        const auto         report = [&os](const auto& res, const auto&... plant) {
            os.str("");
            CHECK(analysis::write_report<T>(os, "part", res, plant...));
            CHECK(line_of(os.str(), "checksum:").find(hex(law_crc<T>(res))) != std::string::npos);
            CHECK(line_of(os.str(), "FAIL").empty());
            return os.str();
        };
        /** Whether the line that opens with @p key ends in @p v, read back in T. */
        const auto reads = [](const std::string& r, const std::string& key, double v) {
            const std::string line = line_of(r, key + " = ");
            return !line.empty() && static_cast<T>(std::stod(line.substr(key.size() + 3))) == static_cast<T>(v);
        };

        const std::string pr = report(kPr);
        CHECK(line_of(pr, "design:") == "design: design::pr, 2 resonators");
        CHECK(reads(pr, "Ki", 50.0));
        CHECK(reads(pr, "frequency [Hz]", 50.0));
        CHECK(line_of(pr, "harmonics:") == "harmonics: 1 5");
        CHECK(line_of(pr, "actuator:") == "actuator: [-1, 1]");

        const std::string lead = report(kLead);
        CHECK(line_of(lead, "design:") == "design: design::lead_lag (or lead, lag), 1 section");
        CHECK(reads(lead, "K", 2.0));
        CHECK(reads(lead, "z [rad/s]", 1.0));
        CHECK(reads(lead, "p [rad/s]", 5.0));

        const std::string smc = report(kSmc);
        CHECK(line_of(smc, "design:") == "design: design::smc");
        CHECK(reads(smc, "lambda [1/s]", 20.0));
        CHECK(reads(smc, "k", 5.0));
        CHECK(reads(smc, "phi", 0.05));

        const std::string stsmc = report(kStsmc);
        CHECK(line_of(stsmc, "design:") == "design: design::stsmc");
        CHECK(reads(stsmc, "k1", 2.0));
        CHECK(reads(stsmc, "k2", 2.25));

        const std::string esc = report(kEsc);
        CHECK(line_of(esc, "design:") == "design: design::esc");
        CHECK(reads(esc, "dither omega [rad/s]", 250.0));
        CHECK(reads(esc, "high-pass omega [rad/s]", 50.0)); // the default, resolved
        CHECK(line_of(esc, "optimum:") == "optimum: [0, 2]");

        const std::string repetitive = report(kRepetitive);
        CHECK(line_of(repetitive, "design:") == "design: design::repetitive");
        CHECK(line_of(repetitive, "period:") == "period: 200 samples");
        CHECK(reads(repetitive, "Q center tap", kRepetitive.gains.q_filter));
        CHECK_FALSE(line_of(repetitive, "Q side taps:").empty());

        const std::string smith = report(kSmith);
        CHECK(line_of(smith, "design:") == "design: design::smith_predictor");
        CHECK(reads(smith, "Kp", kSmith.pid.gains.Kp));
        CHECK(reads(smith, "tau [s]", 2.0));
        CHECK(line_of(smith, "delay: ") == "delay: 10 whole samples");

        const std::string adrc = report(kAdrc);
        CHECK(line_of(adrc, "design:") == "design: design::adrc");
        CHECK(reads(adrc, "controller bandwidth [rad/s]", 10.0));
        CHECK(reads(adrc, "observer bandwidth [rad/s]", 50.0));

        const std::string eso = report(kEso);
        CHECK(line_of(eso, "design:") == "design: design::eso");
        CHECK(reads(eso, "bandwidth [rad/s]", 50.0));
        CHECK(line_of(eso, "PASS poles") == "PASS poles inside the unit circle");

        const std::string dob = report(kDob);
        CHECK(line_of(dob, "design:") == "design: design::dob");
        CHECK(reads(dob, "Q step", kDob.q_step));
        CHECK(line_of(dob, "disturbance:") == "disturbance: [-3, 3]");

        const std::string innovation = report(kInnovationDob);
        CHECK(line_of(innovation, "design:") == "design: design::innovation_dob");
        CHECK(reads(innovation, "innovation weight", kInnovationDob.innovation_weight));

        const std::string mhe = report(kMhe);
        CHECK(line_of(mhe, "design:") == "design: design::mhe");
        CHECK(line_of(mhe, "QP:").rfind("QP: a window of 4 steps, 6 decision variables,", 0) == 0); // five states and a slack
        CHECK(line_of(mhe, "state:") == "state: [0, 2]");

        const std::string pll = report(kPll);
        CHECK(line_of(pll, "design:") == "design: design::pll");
        CHECK(reads(pll, "omega_n [rad/s]", 60.0));
        CHECK(reads(pll, "Kp", kPll.loop_filter.gains.Kp));
        CHECK(line_of(pll, "band [Hz]:") == "band [Hz]: [45, 55]");

        const std::string eskf = report(kEskf);
        CHECK(line_of(eskf, "design:") == "design: an error-state Kalman filter (design::eskf_imu, design::ins_eskf, ...)");
        CHECK(eskf.find("Q (density) (6 x 6):") != std::string::npos);

        const std::string rls = report(kRls);
        CHECK(line_of(rls, "design:") == "design: design::rls, 2 parameters");
        CHECK(reads(rls, "memory [s]", 0.5));
        const std::string complementary = report(design::complementary({.tau = 0.5}));
        CHECK(line_of(complementary, "design:") == "design: design::complementary");
        CHECK(reads(complementary, "tau [s]", 0.5));
        const std::string mahony = report(design::mahony({.Kp = 2.0, .Ki = 0.25}));
        CHECK(line_of(mahony, "design:") == "design: design::mahony");
        CHECK(reads(mahony, "Ki", 0.25));
        CHECK(line_of(mahony, "navigation frame:") == "navigation frame: NED");

        // each value is in the checksum: a design with one number moved has another
        static_assert(law_crc<float>(kPr) != law_crc<float>(design::pr({.Kp = 1.0, .Ki = 50.5, .frequency = 50.0, .bandwidth = 5.0}, 1e-4, design::Harmonics{1, 5}, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}})));
        static_assert(law_crc<float>(kLead) != law_crc<float>(design::lead_lag({.K = 2.0, .z = 1.5, .p = 5.0}, kTs)));
        static_assert(law_crc<float>(kSmc) != law_crc<float>(design::smc({.lambda = 20.0, .k = 5.5, .b0 = 1.0, .phi = 0.05}, 1e-3)));
        static_assert(law_crc<float>(kStsmc) != law_crc<float>(design::stsmc({.k1 = 2.0, .k2 = 2.5, .b0 = 1.0, .lambda = 5.0}, 1e-3)));
        static_assert(law_crc<float>(kRepetitive) != law_crc<float>(design::repetitive({.frequency = 50.0, .gain = 0.75}, 1e-4, design::BinomialFilter{.half_width = 2})));
        static_assert(law_crc<float>(kAdrc) != law_crc<float>(design::adrc<2>({.bandwidth = 10.0, .observer_bandwidth = 51.0, .b0 = 2.0}, 1e-3)));
        static_assert(law_crc<float>(kEso) != law_crc<float>(design::eso<2>({.bandwidth = 51.0, .b0 = 2.0}, 1e-3)));
        static_assert(law_crc<float>(kDob) != law_crc<float>(design::dob(kFastLag, 0.01, design::DOBSpec{.bandwidth = 21.0}, design::DisturbanceLimits{.lower = {-3.0}, .upper = {3.0}})));
        static_assert(law_crc<float>(kInnovationDob) != law_crc<float>(design::innovation_dob({.bandwidth = 71.0}, 1e-3)));
        static_assert(law_crc<float>(kMhe) != law_crc<float>(design::mhe<4>(kSampled, design::KalmanNoise{.Q = 0.02, .R = 0.1}, design::StateLimits{.states = {0}, .lower = {0.0}, .upper = {2.0}})));
        static_assert(law_crc<float>(kEsc) != 0U && law_crc<float>(kSmith) != 0U && law_crc<float>(kPll) != 0U && law_crc<float>(kEskf) != 0U);
    }

    TEST_CASE_TEMPLATE("The report of a design made of others has each part's, and a part's check that fails fails it", T, double, float) {
        std::ostringstream os;
        const auto         report = [&os](const auto& res, const auto&... plant) {
            os.str("");
            CHECK(analysis::write_report<T>(os, "whole", res, plant...));
            CHECK(line_of(os.str(), "FAIL").empty());
            CHECK(os.str().find("does not name") == std::string::npos);
            return os.str();
        };

        const std::string nested = report(kNested);
        CHECK(line_of(nested, "design:") == "design: design::cascade, 5 inner ticks per outer tick");
        CHECK(nested.find("  outer law:\n    design: design::pid\n") != std::string::npos);
        CHECK(nested.find("  inner law:\n    design: design::pid\n") != std::string::npos);
        CHECK(line_of(nested, "PASS the design succeeded (inner law)") == "PASS the design succeeded (inner law)");

        const std::string prefiltered = report(kPrefiltered);
        CHECK(line_of(prefiltered, "design:") == "design: design::prefilter");
        CHECK(prefiltered.find("  filter:\n    design: a first-order section") != std::string::npos);
        CHECK(line_of(report(kInSeries), "design:") == "design: design::series");
        CHECK(line_of(report(kSumOfTwo), "design:") == "design: design::augment (or feedforward), 2 terms");
        const std::string fed = report(kFed);
        CHECK(line_of(fed, "design:") == "design: design::augment (or feedforward), 1 term");
        CHECK(line_of(fed, "taps (1):") == "taps (1): 0.5");

        // an explicit MPC's table, and the MPC it solves with its loop on the plant
        const std::string table = report(kExplicit, kLag, design::Require{.phase_margin = 30});
        CHECK(line_of(table, "design:") == "design: design::explicit_mpc, " + std::to_string(kExplicit.regions.regions) + " regions");
        CHECK(table.find("  the online MPC it solves:\n    design: design::mpc\n") != std::string::npos);
        CHECK_FALSE(line_of(table, "PASS margins meet Require").empty());

        const std::string adaptive = report(kAdaptive, StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{2.0}}, .C = Matrix{{1.0}}});
        CHECK(line_of(adaptive, "design:") == "design: design::adaptive");
        CHECK(line_of(adaptive, "PASS closed-loop poles inside the unit circle") == "PASS closed-loop poles inside the unit circle (first plant)");

        // a margin that the inner design misses fails the whole
        os.str("");
        CHECK_FALSE(analysis::write_report<T>(os, "strict", kExplicit, kLag, design::Require{.phase_margin = 179}));
    }

    TEST_CASE("matches_golden compares line by line, a carriage return ignored") {
        std::ostringstream os;
        CHECK(analysis::write_report<float>(os, "speed", kPi, kLag));
        const std::string report = os.str();
        const auto        path = (std::filesystem::temp_directory_path() / "damp_test_design_report.txt").string();

        std::string crlf;
        for (const char c : report) {
            crlf += (c == '\n') ? std::string("\r\n") : std::string(1, c);
        }
        std::ofstream(path, std::ios::binary) << crlf;
        std::ostringstream err;
        CHECK(analysis::matches_golden(report, path, err));
        CHECK(err.str().empty());

        std::ostringstream retuned;
        CHECK(analysis::write_report<float>(retuned, "speed", kPiRetuned, kLag));
        CHECK_FALSE(analysis::matches_golden(retuned.str(), path, err));
        CHECK(err.str().find("Kp = 2.00099993") != std::string::npos);

        std::filesystem::remove(path);
        CHECK_FALSE(analysis::matches_golden(report, path, err));
    }
}
