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
