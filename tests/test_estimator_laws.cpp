// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Law<kRes, T> of the scalar estimators and filters (#245, #265, #206): its three spellings, and the
// runtime deduced from the result, are one tick.

#include <cmath>
#include <cstddef>
#include <type_traits>

#include "damp/backend.hpp"
#include "damp/design/actuator_limits.hpp"
#include "damp/design/options.hpp"
#include "damp/design/status.hpp"
#include "damp/encoder/tracker.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/dob.hpp"
#include "damp/estimation/sensor_fusion.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/filters/biquad.hpp"
#include "damp/filters/differentiator.hpp"
#include "damp/filters/fir.hpp"
#include "damp/filters/first_order_section.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/filters/lowpass.hpp"
#include "damp/filters/pll.hpp"
#include "damp/filters/sogi.hpp"
#include "damp/identification/parameter_estimation.hpp"
#include "damp/identification/rls.hpp"
#include "damp/law.hpp"
#include "damp/math/split_real.hpp"
#include "damp/math/transforms.hpp"
#include "damp/math/turns.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/state_space.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;

namespace {

constexpr double kPi = 3.14159265358979323846;

/// A runtime whose gains set_gains changes at run time: it takes back the gains it reports.
template<typename L>
concept Retunable = requires(L& l) { l.set_gains(l.gains()); };

/// A Law holds no more RAM than its ::Tunable less a gain, and that no more than ::Dense; only the Law does not retune.
template<const auto& Res>
inline constexpr bool spellings_hold = sizeof(Law<Res, float>) < sizeof(typename Law<Res, float>::Tunable)
                                    && sizeof(typename Law<Res, float>::Tunable) <= sizeof(typename Law<Res, float>::Dense)
                                    && Retunable<typename Law<Res, float>::Tunable> && Retunable<typename Law<Res, float>::Dense> && !Retunable<Law<Res, float>>;

/// The largest difference over @p n ticks between the constant Law and each of the other spellings, @p tick(law, k) the output of one tick.
template<const auto& Res, typename Tick>
[[nodiscard]] float widest_gap(int n, Tick tick) {
    Law<Res, float>                   law{};
    typename Law<Res, float>::Tunable tunable{};
    typename Law<Res, float>::Dense   dense{damp::as<float>(Res)};
    float                             gap = 0.0f;
    for (int k = 0; k < n; ++k) {
        const float a = tick(law, k);
        gap = std::max({gap, std::abs(a - tick(tunable, k)), std::abs(a - tick(dense, k))});
    }
    return gap;
}

/// A loop at 10 kHz on a 50 Hz grid.
inline constexpr design::PLLSpec kLoop{.frequency = 50.0, .omega_n = 2.0 * kPi * 20.0, .damping_ratio = 0.7};
inline constexpr auto            kThree = design::pll(kLoop, 1e-4);
inline constexpr auto            kSingle = design::pll(kLoop, 1e-4, design::SinglePhase{});
inline constexpr auto            kSequence = design::pll(kLoop, 1e-4, design::PositiveSequence{}, design::FrequencyLimits{.lower = 45.0, .upper = 55.0});

inline constexpr auto kLeaky = design::pll(kLoop, 1e-4, design::SinglePhase{.integrator_leak = 5.0});
inline constexpr auto kSoftSogi = design::pll(kLoop, 1e-4, design::PositiveSequence{.sogi_gain = 1.0});

inline constexpr auto kTracker = design::encoder_tracker(design::EncoderTrackerSpec{.bandwidth = 500.0}, 1e-4);

inline constexpr auto kInnovationDob = design::innovation_dob({.bandwidth = 50.0, .leak_time = 2.0}, 1e-3);
inline constexpr auto kInnovationDobBoxed = design::innovation_dob({.bandwidth = 50.0}, 1e-3, design::DisturbanceLimits{.lower = {-0.2}, .upper = {0.2}});

/// 1/(s(s + 1)), and the same with more friction.
constexpr auto plant_with(double damping) {
    return StateSpace{.A = Matrix{{0.0, 1.0}, {0.0, -damping}}, .B = Matrix{{0.0}, {1.0}}, .C = Matrix{{1.0, 0.0}}};
}
inline constexpr auto kDob = design::dob<2>(plant_with(1.0), 1e-3, design::DOBSpec{.bandwidth = 60.0});

inline constexpr auto kMadgwick = design::madgwick(design::MadgwickGains{.beta = 0.1});
inline constexpr auto kMahony = design::mahony({.Kp = 2.0, .Ki = 0.05});
inline constexpr auto kMahonyP = design::mahony({.Kp = 2.0});
inline constexpr auto kTilt = design::complementary({.tau = 0.5});
inline constexpr auto kScalar = design::complementary({.tau = 0.5}, design::ScalarEstimate{});

inline constexpr auto kRls = design::rls<2>({.memory = 1.0, .p0 = 100.0}, 1e-2, design::InitialEstimate{0.5, 0.1});
inline constexpr auto kRlsBoxed = design::rls<2>({.memory = 1.0, .p0 = 100.0}, 1e-2, design::ParameterLimits{.lower = {0.0, 0.0}, .upper = {0.85, 1.0}});
inline constexpr auto kPlantEstimator = design::first_order_plant_estimator({.memory = 2.0}, 1e-2);
inline constexpr auto kMonitor = design::parameter_drift_monitor({.fast_time = 0.1, .slow_time = 1.0}, 1e-2);

inline constexpr auto kWashout = design::highpass_1st({.cutoff = 2.0}, 1e-3);
inline constexpr auto kNotch = design::notch({.center = 50.0, .Q = 5.0}, 1e-3);
inline constexpr auto kSections = design::SecondOrderSectionsResult<3, double>{design::lowpass<5>({.cutoff = 80.0}, 1e-3)}; // its sections, which Law deploys as a cascade
inline constexpr auto kLowPass = design::lowpass<2>({.cutoff = 80.0}, 1e-3);
inline constexpr auto kFll = design::sogi_fll({.frequency = 48.0}, 1e-4, design::FrequencyLimits{.lower = 45.0, .upper = 55.0});
inline constexpr auto kRate = design::exact_differentiator({.second_derivative = 500.0}, 1e-3);
inline constexpr auto kTaps = design::fir<64>({.taps = 21, .cutoff = 100.0}, 1e-3);

/// The grid's phase angle at tick @p k, 51 Hz.
float grid(int k) { return static_cast<float>(2.0 * kPi * 51.0 * 1e-4 * k); }

ColVec<3, float> phases(int k) {
    const float third = static_cast<float>(2.0 * kPi / 3.0);
    return {std::cos(grid(k)), std::cos(grid(k) - third), std::cos(grid(k) + third)};
}

} // namespace

TEST_SUITE("Estimator Laws") {
    TEST_CASE("a PLL's design names the input it locks to, and its Law and PLL pll{res} are that PLL") {
        static_assert(std::is_same_v<Law<kThree, float>::Dense, ThreePhasePLL<float>>);
        static_assert(std::is_same_v<Law<kSingle, float>::Dense, SinglePhasePLL<float>>);
        static_assert(std::is_same_v<Law<kSequence, float>::Dense, DSOGIPLL<float>>);
        static_assert(std::is_base_of_v<ThreePhasePLL<double>, decltype(PLL{kThree})>);
        static_assert(std::is_base_of_v<SinglePhasePLL<float>, decltype(PLL{kSingle.as<float>()})>);
        static_assert(std::is_base_of_v<DSOGIPLL<double>, decltype(PLL{kSequence})>);
        static_assert(spellings_hold<kThree> && spellings_hold<kSingle> && spellings_hold<kSequence>);

        CHECK(widest_gap<kThree>(5000, [](auto& pll, int k) { pll.step(phases(k)); return pll.frequency(); }) < 1e-3f);
        CHECK(widest_gap<kSingle>(5000, [](auto& pll, int k) { pll.step(std::cos(grid(k))); return pll.frequency(); }) < 1e-3f);
        CHECK(widest_gap<kSequence>(5000, [](auto& pll, int k) { pll.step(clarke_transform(phases(k))); return pll.frequency(); }) < 1e-3f);

        static constinit Law<kThree, float> pll;
        PLL                                 named{kThree.as<float>()};
        for (int k = 0; k < 20000; ++k) {
            pll.step(phases(k));
            named.step(phases(k));
        }
        CHECK(pll.frequency() == doctest::Approx(51.0f).epsilon(1e-3));
        CHECK(named.frequency() == doctest::Approx(51.0f).epsilon(1e-3));
        CHECK(pll.valid());
    }

    TEST_CASE("a PLL's ::Tunable retunes its phase loop and its frequency limits") {
        static constinit Law<kSequence, float>::Tunable pll;
        REQUIRE(pll.set_gains({.frequency = 50.0f, .omega_n = 100.0f, .damping_ratio = 1.0f}));
        CHECK(pll.loop_filter().gains().Kp == doctest::Approx(200.0 / (2.0 * kPi)).epsilon(0.02)); // 2ζω_n/2π as Ts → 0
        CHECK_FALSE(pll.set_gains({.frequency = 50.0f, .omega_n = -1.0f}));
        CHECK(pll.gains().omega_n == 100.0f);
        CHECK(pll.set_limits(design::FrequencyLimits{.lower = 49.0f, .upper = 51.0f}));
        CHECK(pll.frequency_limits().upper == 51.0f);
        for (int k = 0; k < 2000; ++k) {
            pll.step(clarke_transform(phases(3 * k)));
            CHECK(pll.frequency() <= 51.0f + 1e-4f);
        }
    }

    TEST_CASE("a PLL's input settings are the design's: constants of the Law, checked, and a redesign's on ::Tunable") {
        static_assert(spellings_hold<kLeaky> && spellings_hold<kSoftSogi>);
        static_assert(Law<kLeaky, float>{}.input().integrator_leak == 5.0f && Law<kSoftSogi, float>{}.input().sogi_gain == 1.0f);
        static_assert(sizeof(Law<kLeaky, float>) == sizeof(Law<kSingle, float>));
        static_assert(sizeof(detail::PLLGainSet<float, design::ThreePhase>) == 5 * sizeof(float)); // f, ω_n, ζ and the band: no settings
        CHECK(widest_gap<kLeaky>(5000, [](auto& pll, int k) { pll.step(std::cos(grid(k))); return pll.frequency(); }) < 1e-3f);
        CHECK(widest_gap<kSoftSogi>(5000, [](auto& pll, int k) { pll.step(clarke_transform(phases(k))); return pll.frequency(); }) < 1e-3f);

        const auto leak = [](double a) { return design::pll(kLoop, 1e-4, design::SinglePhase{.integrator_leak = a}); };
        const auto gain = [](double k) { return design::pll(kLoop, 1e-4, design::PositiveSequence{.sogi_gain = k}); };
        CHECK(leak(1e4).success); // the whole integral each tick
        CHECK(leak(1e4).as<float>().success);
        for (const double bad : {-1.0, 1.1e4, test::runtime_nan<double>(), test::runtime_inf<double>()}) {
            CHECK(leak(bad).status == design::DesignStatus::invalid_parameter);
        }
        for (const double bad : {0.0, -1.0, test::runtime_nan<double>(), test::runtime_inf<double>()}) {
            CHECK(gain(bad).status == design::DesignStatus::invalid_parameter);
        }

        static constinit Law<kSingle, float>::Tunable pll;
        CHECK(pll.sample_time() == 1e-4f);
        for (int k = 0; k < 2000; ++k) {
            pll.step(std::cos(grid(k)));
        }
        const TurnPhase<float> phase = pll.phase();
        CHECK_FALSE(pll.set_gains(leak(-1.0)));
        CHECK_FALSE(pll.set_gains(design::pll(kLoop, 2e-4, design::SinglePhase{}))); // another period
        CHECK(pll.input().integrator_leak == 0.0f);
        REQUIRE(pll.set_gains(design::pll({.frequency = 60.0, .omega_n = 100.0}, 1e-4, design::SinglePhase{.integrator_leak = 2.0})));
        CHECK(pll.input().integrator_leak == 2.0f);
        CHECK(pll.gains().frequency == 60.0f);
        CHECK(pll.gains().omega_n == 100.0f);
        CHECK(pll.phase() == phase);
    }

    TEST_CASE("an encoder tracker's Law") {
        static_assert(spellings_hold<kTracker>);
        static_assert(std::is_same_v<decltype(EncoderTracker{kTracker.as<float>()}), Law<kTracker, float>::Dense>);
        const auto tick = [](auto& tracker, int k) {
            tracker.predict(1e-4f);
            tracker.update(SplitReal<float>{std::floor(0.05f * static_cast<float>(k))}, 1e-4f);
            return tracker.velocity();
        };
        CHECK(widest_gap<kTracker>(3000, tick) < 1e-2f); // counts/s, at 500 counts/s
        static constinit Law<kTracker, float>::Tunable tracker;
        CHECK(tracker.set_gains({.bandwidth = 1000.0f}));
        CHECK_FALSE(tracker.set_gains({.bandwidth = -1.0f}));
        CHECK(tracker.gains().bandwidth == 1000.0f);
    }

    TEST_CASE("a SOGI-FLL's Law, and ::Tunable's set_gains and set_limits") {
        static_assert(spellings_hold<kFll>);
        static_assert(std::is_same_v<decltype(SOGIFLL{kFll.as<float>()}), Law<kFll, float>::Dense>);
        CHECK(widest_gap<kFll>(5000, [](auto& fll, int k) { fll.step(std::cos(grid(k))); return fll.frequency(); }) < 1e-3f);
        static constinit Law<kFll, float> fll;
        for (int k = 0; k < 20000; ++k) {
            fll.step(std::cos(grid(k)));
        }
        CHECK(fll.frequency() == doctest::Approx(51.0f).epsilon(1e-2));
        CHECK(fll.frequency_limits().upper == 55.0f);

        static constinit Law<kFll, float>::Tunable tunable;
        CHECK(tunable.frequency() == doctest::Approx(48.0f));
        CHECK(tunable.set_gains({.frequency = 50.0f, .fll_gain = 4.0f}));
        CHECK_FALSE(tunable.set_gains({.frequency = -50.0f}));
        CHECK(tunable.gains().fll_gain == 4.0f);
        CHECK(tunable.set_limits(design::FrequencyLimits{.lower = 49.0f, .upper = 52.0f}));
        CHECK(tunable.frequency() == doctest::Approx(49.0f));
    }

    TEST_CASE("an exact differentiator's Law, and ::Tunable's set_gains") {
        static_assert(spellings_hold<kRate>);
        static_assert(std::is_same_v<decltype(ExactDifferentiator{kRate.as<float>()}), Law<kRate, float>::Dense>);
        CHECK(widest_gap<kRate>(2000, [](auto& red, int k) { return red.step(std::sin(0.01f * static_cast<float>(k))); }) < 1e-2f); // a rate of 10
        static constinit Law<kRate, float>::Tunable red;
        CHECK(red.set_gains({.second_derivative = 100.0f}));
        CHECK_FALSE(red.set_gains({.second_derivative = 0.0f}));
        CHECK(red.gains().second_derivative == 100.0f);
    }

    TEST_CASE("an InnovationDOB's Law: a box the design leaves out is no RAM, and ::Tunable refuses one") {
        static_assert(spellings_hold<kInnovationDob> && spellings_hold<kInnovationDobBoxed>);
        static_assert(std::is_same_v<decltype(InnovationDOB{kInnovationDob.as<float>()}), Law<kInnovationDob, float>::Dense>);
        static_assert(sizeof(Law<kInnovationDob, float>::Tunable) + (2 * sizeof(float)) == sizeof(Law<kInnovationDobBoxed, float>::Tunable));
        const auto tick = [](auto& dob, int k) {
            dob.update(0.0f, std::sin(0.01f * static_cast<float>(k)));
            return dob.compensate(0.0f);
        };
        CHECK(widest_gap<kInnovationDob>(2000, tick) < 1e-5f);
        CHECK(widest_gap<kInnovationDobBoxed>(2000, tick) < 1e-6f);

        Law<kInnovationDob, float>::Tunable free{};
        static_assert(!detail::limits_held<std::remove_cvref_t<decltype(free)>, design::DisturbanceLimits<>>); // refused at compile time
        CHECK(free.disturbance_limits().upper[0] == damp::numeric_limits<float>::max());
        Law<kInnovationDobBoxed, float>::Tunable boxed{};
        for (int k = 0; k < 500; ++k) {
            boxed.update(0.0f, 1.0f);
        }
        CHECK(boxed.disturbance_estimate() == 0.2f);
        CHECK(boxed.set_limits(design::DisturbanceLimits{.lower = -0.1f, .upper = 0.1f}));
        CHECK(boxed.disturbance_estimate() == 0.1f);
    }

    TEST_CASE("a DOB's Law, and ::Tunable's redesign") {
        static_assert(sizeof(Law<kDob, float>) < sizeof(Law<kDob, float>::Tunable));
        static_assert(sizeof(Law<kDob, float>::Tunable) < sizeof(Law<kDob, float>::Dense)); // the box it has none of
        static_assert(std::is_same_v<decltype(DOB{kDob.as<float>()}), Law<kDob, float>::Dense>);
        const auto tick = [](auto& dob, int k) { return dob.step(1e-3f * std::sin(0.01f * static_cast<float>(k)), 0.0f); };
        CHECK(widest_gap<kDob>(2000, tick) < 2e-3f);

        constexpr auto            kFaster = design::dob<2>(plant_with(3.0), 1e-3, design::DOBSpec{.bandwidth = 120.0});
        Law<kDob, float>::Tunable retuned{};
        DOB                       fresh{kFaster.as<float>()};
        REQUIRE(retuned.set_gains(kFaster));
        for (int k = 0; k < 500; ++k) {
            CHECK(tick(retuned, k) == doctest::Approx(tick(fresh, k)).epsilon(1e-4));
        }
        constexpr auto kFailed = design::dob<2>(plant_with(1.0), 1e-3, design::DOBSpec{.bandwidth = -1.0});
        CHECK_FALSE(retuned.set_gains(kFailed));
        static constinit Law<kDob, float> law;
        CHECK(law.valid());
    }

    TEST_CASE("the orientation filters' Laws, and ::Tunable's set_gains") {
        static_assert(spellings_hold<kMadgwick> && spellings_hold<kMahony> && spellings_hold<kMahonyP> && spellings_hold<kTilt> && spellings_hold<kScalar>);
        static_assert(std::is_same_v<Law<kTilt, float>::Dense, ComplementaryFilter<float>>);
        static_assert(std::is_same_v<Law<kScalar, float>::Dense, ComplementaryFilter<float, float>>);
        static_assert(std::is_same_v<decltype(ComplementaryFilter{kScalar.as<float>()}), ComplementaryFilter<float, float>>);
        //! Ki = 0 is no integral of the error: no RAM.
        static_assert(sizeof(Law<kMahonyP, float>) + sizeof(Vec3<float>) <= sizeof(Law<kMahony, float>));

        const auto fields = [](auto& filter, int k) {
            const float roll = 0.3f * std::sin(0.01f * static_cast<float>(k));
            filter.step(Vec3<float>{0.0f, 9.81f * std::sin(roll), 9.81f * std::cos(roll)}, Vec3<float>{0.02f, 0.01f, -0.03f}, Vec3<float>{0.5f, 0.0f, -0.8f}, 1e-2f);
            return filter.orientation().x();
        };
        CHECK(widest_gap<kMadgwick>(1000, fields) < 1e-4f);
        CHECK(widest_gap<kMahony>(1000, fields) < 1e-4f);
        CHECK(widest_gap<kMahonyP>(1000, fields) < 1e-4f);
        const auto tilt = [](auto& filter, int k) {
            const float roll = 0.3f * std::sin(0.01f * static_cast<float>(k));
            filter.step(Vec3<float>{0.0f, 9.81f * std::sin(roll), 9.81f * std::cos(roll)}, Vec3<float>{0.02f, 0.01f, 0.0f}, 1e-2f);
            return filter.orientation().x();
        };
        CHECK(widest_gap<kTilt>(1000, tilt) < 1e-4f);
        CHECK(widest_gap<kScalar>(1000, [](auto& filter, int k) { return filter.step(std::sin(0.01f * static_cast<float>(k)), 1.0f, 1e-2f); }) < 1e-5f);

        Law<kMahonyP, float>::Tunable proportional{};
        CHECK(proportional.set_gains({.Kp = 3.0f, .Ki = 0.0f}));
        CHECK_FALSE(proportional.set_gains({.Kp = 3.0f, .Ki = 0.1f})); // a term its design does not have
        CHECK_FALSE(proportional.set_gains({.Kp = -3.0f, .Ki = 0.0f}));
        CHECK(proportional.gains().Kp == 3.0f);
        MahonyFilter full{kMahonyP.as<float>()};
        CHECK(full.set_gains({.Kp = 3.0f, .Ki = 0.1f}));
        Law<kScalar, float>::Tunable scalar{};
        CHECK(scalar.set_gains({.tau = 1.0f}));
        CHECK_FALSE(scalar.set_gains({.tau = 0.0f}));
        CHECK(scalar.gains().tau == 1.0f);
        Law<kMadgwick, float>::Tunable gradient{};
        CHECK(gradient.set_gains({.beta = 0.2f}));
        CHECK_FALSE(gradient.set_gains({.beta = 0.0f}));
        CHECK_FALSE(MadgwickFilter<float>{}.set_gains({.beta = 0.2f})); // no design to run
    }

    TEST_CASE("the recursive estimators' Laws: θ and P are memory, the gains and θ₀ constants") {
        static_assert(spellings_hold<kRls> && spellings_hold<kRlsBoxed> && spellings_hold<kPlantEstimator> && spellings_hold<kMonitor>);
        // y = 0.9·y₋₁ + 0.2·u₋₁, u a square wave
        const auto wave = [](int k) { return ((k / 20) % 2 == 0) ? 1.0f : -1.0f; };
        const auto output = [&](int k) { return 2.0f * wave(k) * (1.0f - (2.0f * std::pow(0.9f, static_cast<float>(k % 20)) / (1.0f + std::pow(0.9f, 20.0f)))); };
        const auto tick = [&](auto& rls, int k) {
            rls.update(ColVec<2, float>{output(k), wave(k)}, output(k + 1));
            return rls.state().theta(0);
        };
        CHECK(widest_gap<kRls>(500, tick) < 1e-2f);
        CHECK(widest_gap<kRlsBoxed>(500, tick) < 1e-2f);
        Law<kRls, float> rls{};
        CHECK(rls.state().theta(0) == 0.5f);
        Law<kRlsBoxed, float>::Tunable boxed{};
        for (int k = 0; k < 400; ++k) {
            tick(rls, k);
            tick(boxed, k);
            CHECK(boxed.state().theta(0) <= 0.85f);
        }
        CHECK(rls.state().theta(0) == doctest::Approx(0.9f).epsilon(1e-2));
        rls.reset();
        CHECK(rls.state().theta(0) == 0.5f); // θ₀, a constant of the type
        Law<kRls, float>::Tunable free{};
        static_assert(!detail::limits_held<std::remove_cvref_t<decltype(free)>, design::ParameterLimits<2>>); // refused at compile time

        Law<kPlantEstimator, float> plant{};
        for (int k = 0; k < 600; ++k) {
            plant.update(output(k), wave(k));
        }
        CHECK(plant.steady_state_gain() == doctest::Approx(2.0f).epsilon(3e-2));

        CHECK(widest_gap<kMonitor>(500, [](auto& monitor, int k) { monitor.update(1.0f + (0.5f * std::sin(0.1f * static_cast<float>(k)))); return monitor.drift_score(); }) < 1e-5f);
    }

    TEST_CASE("the filters' Laws: the coefficients constants, the delay line the design's, set_gains(res) keeps it") {
        const auto tick = [](auto& filter, int k) { return filter.step(std::sin(0.3f * static_cast<float>(k)) + ((k % 50 == 0) ? 1.0f : 0.0f)); };
        CHECK(widest_gap<kWashout>(500, tick) < 1e-5f);
        CHECK(widest_gap<kNotch>(500, tick) < 1e-5f);
        CHECK(widest_gap<kSections>(500, tick) < 1e-4f);
        CHECK(widest_gap<kLowPass>(500, tick) < 1e-5f);
        CHECK(widest_gap<kTaps>(500, tick) < 1e-5f);
        static_assert(sizeof(Law<kWashout, float>) == 3 * sizeof(float)); // x[n−1], y[n−1], and the rounding of y fed back (#529)
        static_assert(sizeof(Law<kNotch, float>) == 4 * sizeof(float));
        static_assert(sizeof(Law<kSections, float>) == (2 * sizeof(Law<kNotch, float>)) + (3 * sizeof(float)));              // 5th order: its first-order section keeps x[n−1], y[n−1], and the rounding of y (#531)
        static_assert(sizeof(Law<kTaps, float>) == (21 * sizeof(float)) + sizeof(size_t) + ((alignof(size_t) > 4) ? 4 : 0)); // 21 taps, not MaxTaps
        static_assert(std::is_same_v<Law<kTaps, float>::Dense, FirFilter<64, float>>);

        constexpr Law<kNotch, float> kClean{};
        static_assert(kClean.valid() && kClean.sample_time() == 1e-3f && kClean.gains().b0 == static_cast<float>(kNotch.b0));
        static_assert(Law<kSections, float>{}.valid() && Law<kSections, float>{}.sample_time() == 1e-3f);

        constexpr auto              kMoved = design::notch({.center = 60.0, .Q = 5.0}, 1e-3);
        Law<kNotch, float>::Tunable notch{};
        for (int k = 0; k < 2000; ++k) {
            notch.step(1.0f);
        }
        CHECK(notch.set_gains(kMoved));
        CHECK(notch.step(1.0f) == doctest::Approx(1.0f).epsilon(1e-5)); // the delay line kept
        CHECK_FALSE(notch.set_gains(design::notch({.center = 600.0, .Q = 5.0}, 1e-3)));
        Law<kSections, float>::Tunable cascade{};
        CHECK(cascade.set_gains(design::lowpass<5>({.cutoff = 40.0}, 1e-3)));
        CHECK_FALSE(cascade.set_gains(design::lowpass<5>({.cutoff = -40.0}, 1e-3)));
        Law<kTaps, float>::Tunable fir{};
        CHECK(fir.set_gains(design::fir<64>({.taps = 21, .cutoff = 50.0}, 1e-3)));
        CHECK_FALSE(fir.set_gains(design::fir<64>({.taps = 31, .cutoff = 50.0}, 1e-3))); // longer than its delay line
        static constinit Law<kSections, float> law;
        for (int k = 0; k < 2000; ++k) {
            law.step(1.0f);
        }
        CHECK(law.step(1.0f) == doctest::Approx(1.0f).epsilon(1e-4));
        law.reset();
        CHECK(law.step(0.0f) == 0.0f);
    }

    TEST_CASE_TEMPLATE("every estimator takes a redesign with set_gains(res): all or nothing, at its own period, and one with no design starts on it (#494)", T, float, double) {
        // first: the design it runs; next: the redesign, in the other scalar; slower: next at another period.
        const auto redesigns = [](const doctest::String& name, auto runtime, const auto& next, const auto& failed) {
            CAPTURE(name);
            using Runtime = decltype(runtime);
            const auto is = [](const auto& a, const auto& b) { return __builtin_memcmp(&a, &b, sizeof(a)) == 0; };
            const auto before = runtime.gains();
            CHECK_FALSE(runtime.set_gains(failed));
            CHECK(is(runtime.gains(), before));
            CHECK(runtime.set_gains(next));
            const auto expected = damp::as<T>(next.gains);
            CHECK(is(runtime.gains(), expected));

            Runtime none{};
            CHECK_FALSE(none.set_gains(expected)); // no design, so no period to retune at
            CHECK_FALSE(none.set_gains(failed));
            CHECK(none.set_gains(next));
            CHECK(is(none.gains(), expected));
        };
        const auto at_its_period = [](auto runtime, const auto& slower) {
            REQUIRE(slower.success);
            CHECK_FALSE(runtime.set_gains(slower));
        };
        redesigns("SOGI-FLL", SOGIFLL<T>{kFll}, design::sogi_fll({.frequency = 50.0, .gain = 1.0}, 1e-4), design::sogi_fll({.frequency = -1.0}, 1e-4));
        at_its_period(SOGIFLL<T>{kFll}, design::sogi_fll({.frequency = 50.0}, 2e-4));
        redesigns("differentiator", ExactDifferentiator<T>{kRate}, design::exact_differentiator({.second_derivative = 50.0}, 1e-3), design::exact_differentiator({.second_derivative = 0.0}, 1e-3));
        at_its_period(ExactDifferentiator<T>{kRate}, design::exact_differentiator({.second_derivative = 50.0}, 2e-3));
        redesigns("encoder tracker", EncoderTracker<T>{kTracker}, design::encoder_tracker({.bandwidth = 900.0}, 1e-4, design::InterpolatePosition{}), design::encoder_tracker({.bandwidth = -1.0}, 1e-4));
        at_its_period(EncoderTracker<T>{kTracker}, design::encoder_tracker({.bandwidth = 900.0}, 2e-4));
        redesigns("InnovationDOB", InnovationDOB<T>{kInnovationDobBoxed}, design::innovation_dob({.bandwidth = 80.0, .leak_time = 1.0}, 1e-3), design::innovation_dob({.bandwidth = -1.0}, 1e-3));
        at_its_period(InnovationDOB<T>{kInnovationDob}, design::innovation_dob({.bandwidth = 80.0}, 2e-3));
        const auto dob_at = [](double w, double Ts) { return design::dob<2>(plant_with(3.0), Ts, design::DOBSpec{.bandwidth = w}); };
        redesigns("DOB", DOB{kDob.as<T>()}, dob_at(120.0, 1e-3), dob_at(-1.0, 1e-3));
        at_its_period(DOB{kDob.as<T>()}, dob_at(120.0, 2e-3));
        redesigns("RLS", RLS<2, T>{kRls}, design::rls<2>({.memory = 2.0, .p0 = 50.0}, 1e-2), design::rls<2>({.memory = -1.0}, 1e-2));
        at_its_period(RLS<2, T>{kRls}, design::rls<2>({.memory = 2.0}, 2e-2));
        redesigns("drift monitor", ParameterDriftMonitor<T>{kMonitor}, design::parameter_drift_monitor({.fast_time = 0.2, .slow_time = 2.0}, 1e-2), design::parameter_drift_monitor({.fast_time = 2.0, .slow_time = 0.2}, 1e-2));
        at_its_period(ParameterDriftMonitor<T>{kMonitor}, design::parameter_drift_monitor({.fast_time = 0.2, .slow_time = 2.0}, 2e-2));
        redesigns("complementary", ComplementaryFilter<T>{kTilt}, design::complementary({.tau = 0.8}), design::complementary({.tau = 0.0}));
        redesigns("scalar complementary", ComplementaryFilter<T, T>{kScalar}, design::complementary({.tau = 0.8}, design::ScalarEstimate{}), design::complementary({.tau = 0.0}, design::ScalarEstimate{}));
        redesigns("Madgwick", MadgwickFilter<T>{kMadgwick}, design::madgwick(design::MadgwickGains{.beta = 0.2}), design::madgwick(design::MadgwickGains{.beta = 0.0}));
        redesigns("Mahony", MahonyFilter<T>{kMahony}, design::mahony({.Kp = 1.0, .Ki = 0.1}), design::mahony({.Kp = 0.0}));

        //! A complementary filter takes the design of its own estimate alone.
        static_assert(!std::is_constructible_v<ComplementaryFilter<T>, decltype(kScalar)> && !std::is_constructible_v<ComplementaryFilter<T, T>, decltype(kTilt)>);

        //! What a redesign holds beside its gains, and what stays.
        InnovationDOB<T> dob{kInnovationDobBoxed};
        for (int k = 0; k < 500; ++k) {
            dob.update(T{0}, T{1});
        }
        REQUIRE(dob.set_gains(design::innovation_dob({.bandwidth = 80.0}, 1e-3, design::InnovationDeadband{.threshold = 0.5}, design::DisturbanceLimits{.lower = {-9.0}, .upper = {9.0}})));
        CHECK(dob.deadband() == static_cast<T>(0.5));
        CHECK(dob.disturbance_estimate() == static_cast<T>(0.2));
        CHECK(dob.disturbance_limits().upper[0] == static_cast<T>(0.2));
        RLS<2, T> rls{kRls};
        REQUIRE(rls.set_gains(design::rls<2>({.memory = 2.0, .p0 = 50.0}, 1e-2, design::InitialEstimate{0.25, 0.75})));
        CHECK(rls.state().theta(0) == static_cast<T>(0.5)); // kept
        rls.reset();
        CHECK(rls.state().theta(0) == static_cast<T>(0.25));
        FirstOrderPlantEstimator<T> plant{};
        CHECK_FALSE(plant.set_gains(design::RLSGains<T>{.memory = T{2}}));
        REQUIRE(plant.set_gains(kPlantEstimator));
        plant.update(T{1}, T{1});
        CHECK(plant.last_status() == UpdateStatus::ok);

        //! DOB's set_gains(spec) is the redesign at that corner.
        DOB by_spec{kDob.as<T>()};
        DOB by_design{kDob.as<T>()};
        CHECK(by_spec.sample_time() == static_cast<T>(1e-3));
        REQUIRE(by_spec.set_gains({.bandwidth = T{90}}));
        REQUIRE(by_design.set_gains(design::dob<2>(plant_with(1.0), 1e-3, design::DOBSpec{.bandwidth = 90.0})));
        for (int k = 0; k < 300; ++k) {
            const T y = static_cast<T>(1e-3 * std::sin(0.01 * k));
            CHECK(static_cast<double>(by_spec.step(y, T{0})) == doctest::Approx(static_cast<double>(by_design.step(y, T{0}))).epsilon(1e-4));
        }
        CHECK_FALSE(by_spec.set_gains({.bandwidth = T{0}}));
        CHECK(by_spec.gains().bandwidth == T{90});
    }
}
