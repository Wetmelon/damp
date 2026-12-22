// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// A NaN parameter, or a +Inf one where the parameter must be finite, is refused as documented
// under -ffast-math too. -ffinite-math-only lets the compiler assume no NaN or Inf, so it may
// answer any comparison on one either way: g++ -O3 folds !(x > 0) into x <= 0 and a NaN passes.
// Each guard here tests finiteness by the bit pattern (damp::isfinite) before it compares. The
// values arrive at run time, from bits through a volatile (nonfinite.hpp), as a sensor's or a
// config file's would: a NaN or Inf constant could be folded at compile time.

#include <bit>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "damp/analysis/disk_margin.hpp"
#include "damp/analysis/frequency.hpp"
#include "damp/analysis/linspace.hpp"
#include "damp/analysis/norms.hpp"
#include "damp/analysis/time_response.hpp"
#include "damp/backend.hpp"
#include "damp/controllers/adrc.hpp"
#include "damp/controllers/composition.hpp"
#include "damp/controllers/esc.hpp"
#include "damp/controllers/lead_lag.hpp"
#include "damp/controllers/lqr.hpp"
#include "damp/controllers/mpc.hpp"
#include "damp/controllers/pid.hpp"
#include "damp/controllers/pr.hpp"
#include "damp/controllers/repetitive.hpp"
#include "damp/controllers/smc.hpp"
#include "damp/controllers/smith_predictor.hpp"
#include "damp/controllers/state_feedback.hpp"
#include "damp/controllers/stsmc.hpp"
#include "damp/design/model_reduction.hpp"
#include "damp/design/options.hpp"
#include "damp/design/pid_design.hpp"
#include "damp/design/pole_placement.hpp"
#include "damp/design/qp.hpp"
#include "damp/design/stability.hpp"
#include "damp/design/status.hpp"
#include "damp/design/trim.hpp"
#include "damp/encoder/gate.hpp"
#include "damp/encoder/tracker.hpp"
#include "damp/estimation/dob.hpp"
#include "damp/estimation/eskf.hpp"
#include "damp/estimation/eso.hpp"
#include "damp/estimation/excitation/prbs.hpp"
#include "damp/estimation/fixed_gain_observer.hpp"
#include "damp/estimation/frequency_response.hpp"
#include "damp/estimation/ins_eskf.hpp"
#include "damp/estimation/ins_mechanization.hpp"
#include "damp/estimation/kalman.hpp"
#include "damp/estimation/parameter_estimation.hpp"
#include "damp/estimation/relay_autotune.hpp"
#include "damp/estimation/rls.hpp"
#include "damp/estimation/sensor_fusion.hpp"
#include "damp/estimation/sqrt_covariance.hpp"
#include "damp/estimation/state_variable_filter.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/filters/biquad.hpp"
#include "damp/filters/differentiator.hpp"
#include "damp/filters/fir.hpp"
#include "damp/filters/first_order_section.hpp"
#include "damp/filters/iir_design.hpp"
#include "damp/filters/lowpass.hpp"
#include "damp/filters/moving_average.hpp"
#include "damp/filters/pade.hpp"
#include "damp/filters/pll.hpp"
#include "damp/filters/sogi.hpp"
#include "damp/filters/spectral.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/geometry.hpp"
#include "damp/math/math.hpp"
#include "damp/math/split_real.hpp"
#include "damp/math/transforms.hpp"
#include "damp/math/turns.hpp"
#include "damp/matlab.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/motor/modulation.hpp"
#include "damp/motor/spm.hpp"
#include "damp/simulation/cached_zoh.hpp"
#include "damp/simulation/hybrid.hpp"
#include "damp/simulation/integrator.hpp"
#include "damp/simulation/quantize.hpp"
#include "damp/simulation/simulate.hpp"
#include "damp/simulation/solver.hpp"
#include "damp/systems/discretization.hpp"
#include "damp/systems/state_space.hpp"
#include "damp/systems/transfer_function.hpp"
#include "damp/toolbox/bounds.hpp"
#include "damp/toolbox/conditioning.hpp"
#include "damp/toolbox/thermistor.hpp"
#include "damp/toolbox/timing.hpp"
#include "damp/trajectory/trajectory_types.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using design::DesignStatus;

namespace {

/// The values a finite parameter refuses: NaN and +Inf (index 0 and 1).
template<typename T>
std::vector<T> non_finite() {
    return {runtime_nan<T>(), runtime_inf<T>()};
}

/// One step of an orientation filter with a magnetometer, in ENU and a level field of magnitude 1.
template<typename F, typename T>
void step_marg(F& f, const Vec3<T>& accel, const Vec3<T>& gyro, const Vec3<T>& mag, T dt) {
    if constexpr (requires { f.step(accel, gyro, mag, dt); }) {
        f.step(accel, gyro, mag, dt);
    } else {
        f.step(accel, gyro, mag, dt, gravity_nav(NavFrame::ENU, kStandardGravity<T>), Vec3<T>{T{0}, T{1}, T{0}}); // the ESKF compares with the whole field
    }
}

/// One step of an orientation filter without a magnetometer, in ENU: the ESKF is given ENU's gravity, the others are designed in ENU.
template<typename F, typename T>
void step_imu(F& f, const Vec3<T>& accel, const Vec3<T>& gyro, T dt) {
    if constexpr (requires { f.step(accel, gyro, dt, gravity_nav(NavFrame::ENU, kStandardGravity<T>)); }) {
        f.step(accel, gyro, dt, gravity_nav(NavFrame::ENU, kStandardGravity<T>));
    } else {
        f.step(accel, gyro, dt);
    }
}

/// The frame the classic orientation filters' tests read their sensors in: ENU, as step_marg and step_imu.
constexpr design::ReferenceFrame kEnu{NavFrame::ENU};

/// The bits of a float or double, to check a value was left exactly as it was.
template<typename T>
auto bits_of(T x) {
    if constexpr (sizeof(T) == 4) {
        return std::bit_cast<std::uint32_t>(x);
    } else {
        return std::bit_cast<std::uint64_t>(x);
    }
}

} // namespace

TEST_SUITE("NaN guards") {
    TEST_CASE_TEMPLATE("an axis-angle rotation refuses an axis, an angle, or a floor that is not finite", T, float, double) {
        const Vec3<T> axis{T{0}, T{0}, T{1}};
        CHECK(DCM<T>::from_axis_angle(axis, T{1}).has_value());
        CHECK(Quaternion<T>::from_axis_angle(axis, T{1}).has_value());
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>(), -runtime_inf<T>()}) {
            const Vec3<T> bad_axis{T{0}, bad, T{1}};
            CHECK_FALSE(DCM<T>::from_axis_angle(bad_axis, T{1}).has_value());
            CHECK_FALSE(Quaternion<T>::from_axis_angle(bad_axis, T{1}).has_value());
            CHECK_FALSE(DCM<T>::from_axis_angle(axis, bad).has_value());
            CHECK_FALSE(Quaternion<T>::from_axis_angle(axis, bad).has_value());
            CHECK_FALSE(DCM<T>::from_axis_angle(axis, T{1}, bad).has_value());
            CHECK_FALSE(Quaternion<T>::from_axis_angle(axis, T{1}, bad).has_value());
        }
        const T huge = damp::numeric_limits<T>::max(); // finite, but its square overflows T
        CHECK_FALSE(Quaternion<T>::from_axis_angle(Vec3<T>{huge, T{0}, T{0}}, T{1}).has_value());
    }

    TEST_CASE_TEMPLATE("IIR designs refuse a non-finite cutoff, Q or sample time", T, float, double) {
        const T ts{static_cast<T>(1e-3)};
        for (const T bad : non_finite<T>()) {
            CHECK(design::lowpass_1st(design::CutoffSpec{.cutoff = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::highpass_1st(design::CutoffSpec{.cutoff = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::lowpass_2nd(design::SecondOrderSpec{.cutoff = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::lowpass_2nd(design::SecondOrderSpec{.cutoff = T{10}, .Q = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::highpass_2nd(design::SecondOrderSpec{.cutoff = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::highpass_2nd(design::SecondOrderSpec{.cutoff = T{10}, .Q = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::bandpass(design::ResonanceSpec{.center = bad, .Q = T{1}}).status == DesignStatus::invalid_parameter);
            CHECK(design::bandpass(design::ResonanceSpec{.center = T{10}, .Q = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::notch(design::ResonanceSpec{.center = bad, .Q = T{1}}).status == DesignStatus::invalid_parameter);
            CHECK(design::notch(design::ResonanceSpec{.center = T{10}, .Q = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::allpass(design::ResonanceSpec{.center = bad, .Q = T{1}}).status == DesignStatus::invalid_parameter);
            CHECK(design::allpass(design::ResonanceSpec{.center = T{10}, .Q = bad}).status == DesignStatus::invalid_parameter);

            CHECK(design::lowpass_1st({.cutoff = bad}, ts).status == DesignStatus::invalid_parameter);
            CHECK(design::lowpass_1st({.cutoff = T{10}}, bad).status == DesignStatus::invalid_sample_time);
            CHECK(design::lowpass_2nd({.cutoff = T{10}, .Q = bad}, ts).status == DesignStatus::invalid_parameter);
            CHECK(design::notch({.center = T{10}, .Q = T{1}}, bad).status == DesignStatus::invalid_sample_time);
            CHECK(design::bandpass({.center = bad, .Q = T{1}}, ts).status == DesignStatus::invalid_parameter);

            const TransferFunction<2, 2, T> first{.num = {T{0}, T{1}}, .den = {T{1}, T{1}}};
            const TransferFunction<1, 2, T> first_pole{.num = {T{1}}, .den = {T{1}, T{1}}};
            const TransferFunction<3, 3, T> second{.num = {T{0}, T{0}, T{1}}, .den = {T{1}, T{1}, T{1}}};
            CHECK(design::to_coeffs(first, bad).status == DesignStatus::invalid_sample_time);
            CHECK(design::to_coeffs(first_pole, bad).status == DesignStatus::invalid_sample_time);
            CHECK(design::to_coeffs(second, bad).status == DesignStatus::invalid_sample_time);
            CHECK(design::to_coeffs(StateSpace<1, 1, 1, T>{}, bad).status == DesignStatus::invalid_sample_time);
            CHECK(design::to_coeffs(StateSpace<2, 1, 1, T>{}, bad).status == DesignStatus::invalid_sample_time);
        }
        CHECK(design::lowpass_2nd({.cutoff = T{10}, .Q = T{1}}, ts).success); // the finite design is unchanged
    }

    TEST_CASE_TEMPLATE("the equalizers refuse a gain that is not finite, or one their coefficients cannot hold", T, float, double) {
        const T    ts{static_cast<T>(1e-4)};
        const auto all = [&](T gain_db) {
            const design::EqualizerSpec<T> spec{.frequency = T{100}, .gain_db = gain_db, .Q = T{1}};
            return std::array{design::peaking(spec, ts), design::lowshelf(spec, ts), design::highshelf(spec, ts)};
        };
        for (const T bad : non_finite<T>()) {
            for (const auto& c : all(bad)) {
                CHECK(c.status == DesignStatus::invalid_parameter);
            }
        }
        for (const double past : {20000.0, -20000.0}) { // 10^±500
            for (const auto& c : all(static_cast<T>(past))) {
                CHECK(c.status == DesignStatus::invalid_parameter);
                CHECK_FALSE(c.success);
            }
        }
        if constexpr (damp::is_same_v<T, float>) {
            CHECK(design::lowshelf<T>({.frequency = T{100}, .gain_db = T{1200}, .Q = T{1}}, ts).status == DesignStatus::invalid_parameter); // A holds, A² does not
        }
        for (const auto& c : all(T{-60})) {
            CHECK(c.success);
        }
        // A delay whose square leaves T.
        const T huge = damp::numeric_limits<T>::max() / T{4};
        CHECK(design::pade_delay_2nd(design::DelaySpec<T>{.delay = huge}).status == DesignStatus::invalid_parameter);
        CHECK(design::pade_delay_2nd(design::DelaySpec<T>{.delay = huge}, ts).status == DesignStatus::invalid_parameter);
    }

    TEST_CASE("a double design whose numbers overflow a float leaves its float runtime without them") {
        const volatile double big_v = 1e300;
        const double          big = big_v;

        auto fir = design::fir<16>({.taps = 9, .cutoff = 100.0}, 1e-3);
        REQUIRE(fir.success);
        fir.b[4] = big;
        CHECK(FirFilter<16, float>{fir}.step(1.0f) == 0.0f);
        auto lpf = design::lowpass<2>({.cutoff = 100.0}, 1e-3);
        lpf.sections[0].b0 = big;
        CHECK(LowPass<2, float>{lpf}.step(1.0f) == 0.0f);
        auto first = design::highpass_1st({.cutoff = 10.0}, 1e-3);
        first.b0 = big;
        CHECK(FirstOrderSection<float>{first}.step(1.0f) == 0.0f);
        auto section = design::notch({.center = 50.0, .Q = 5.0}, 1e-3);
        section.b0 = big;
        CHECK(Biquad<float>{section}.step(1.0f) == 0.0f); // not its input
        auto cascade = design::lowpass<4>({.cutoff = 100.0}, 1e-3);
        cascade.sections[1].b0 = big;
        CHECK(BiquadCascade<2, float>{cascade}.step(1.0f) == 0.0f);

        auto eso = design::eso<1>({.bandwidth = 40.0, .b0 = 2.0}, 1e-3);
        REQUIRE(ESO<1, float>{eso}.valid());
        eso.L[1] = big;
        ESO<1, float> observer{eso};
        CHECK_FALSE(observer.valid());
        CHECK_FALSE(observer.set_gains(eso));
        const StateSpace<1, 1, 1> lag{.A = Matrix{{0.9}}, .B = Matrix{{0.1}}, .C = Matrix{{1.0}}, .Ts = 0.1};
        auto                      placed = design::observer(lag, design::ObserverPoles{0.5});
        REQUIRE(FixedGainObserver<ObserverShape{.nx = 1, .nu = 1, .ny = 1}, float>{placed}.valid());
        placed.M(0, 0) = big;
        FixedGainObserver<ObserverShape{.nx = 1, .nu = 1, .ny = 1}, float> filter{placed};
        CHECK_FALSE(filter.valid());
        filter.update(ColVec{1.0f});
        CHECK(filter.state()[0] == 0.0f);

        auto tracker = design::encoder_tracker({.natural_frequency = 100.0}, 1e-4);
        REQUIRE(EncoderTracker<float>{tracker.as<float>()}.valid());
        tracker.gains.natural_frequency = big;
        CHECK_FALSE(EncoderTracker<float>{tracker}.valid());
        CHECK_FALSE(MadgwickFilter<float>{design::madgwick({.beta = big})}.valid());
        CHECK_FALSE(MahonyFilter<float>{design::mahony({.Kp = big, .Ki = 0.0})}.valid());
        CHECK_FALSE(ComplementaryFilter<float>{design::complementary({.tau = big})}.valid());
        auto dob = design::innovation_dob({.bandwidth = 100.0}, 1e-4);
        REQUIRE(InnovationDOB<float>{dob}.valid());
        dob.gains.bandwidth = big;
        CHECK_FALSE(InnovationDOB<float>{dob}.valid());
        CHECK_FALSE(RLS<2, float>{design::rls<2>({.memory = 0.5, .p0 = big}, 1e-3)}.valid());
        auto                            plant = design::first_order_plant_estimator({.memory = 0.5}, 1e-3);
        FirstOrderPlantEstimator<float> fits{plant};
        fits.update(1.0f, 1.0f);
        REQUIRE(fits.last_status() == UpdateStatus::ok);
        plant.confidence_scale = big;
        FirstOrderPlantEstimator<float> estimator{plant};
        estimator.update(1.0f, 1.0f);
        CHECK(estimator.last_status() == UpdateStatus::refused);
        auto drift = design::parameter_drift_monitor({.fast_time = 0.1, .slow_time = 1.0, .threshold = 0.2}, 1e-3);
        REQUIRE(ParameterDriftMonitor<float>{drift}.valid());
        drift.gains.threshold = big;
        CHECK_FALSE(ParameterDriftMonitor<float>{drift}.valid());
    }

    TEST_CASE_TEMPLATE("FIR, moving-average and continuous low-pass helpers refuse a non-finite parameter", T, float, double) {
        for (const T bad : non_finite<T>()) {
            CHECK(design::fir<16, T>({.taps = 9, .cutoff = bad}, static_cast<T>(1e-3)).status == DesignStatus::invalid_parameter);
            CHECK(design::fir<16, T>({.taps = 9, .cutoff = T{100}}, bad).status == DesignStatus::invalid_sample_time);
            CHECK(comb_notch_window(bad, static_cast<T>(1e-3)) == 0);
            CHECK(comb_notch_window(T{50}, bad) == 0);
            CHECK(detail::continuous_lpf_exact_step(T{1}, T{3}, bad, static_cast<T>(0.01)) == T{1});
            CHECK(detail::continuous_lpf_exact_step(T{1}, T{3}, T{10}, bad) == T{1});
        }
        CHECK(design::fir<16, T>({.taps = 9, .cutoff = T{200}}, static_cast<T>(1e-3)).success);
        CHECK(comb_notch_window(T{50}, static_cast<T>(1e-3)) == 20);
    }

    TEST_CASE_TEMPLATE("SOGI-FLL, Goertzel and the robust differentiator refuse a non-finite parameter", T, float, double) {
        const T ts{static_cast<T>(1e-4)};
        for (const T bad : non_finite<T>()) {
            CHECK_FALSE(design::sogi_fll({.frequency = bad}, ts).success);
            CHECK_FALSE(design::sogi_fll({.frequency = T{50}}, bad).success);
            CHECK_FALSE(design::sogi_fll({.frequency = T{50}, .gain = bad}, ts).success);
            CHECK_FALSE(design::sogi_fll({.frequency = T{50}}, ts, design::FrequencyLimits{.lower = bad, .upper = T{60}}).success);
            CHECK(Goertzel<T>(bad, ts, 64).block_size() == 0);
            CHECK_FALSE(design::exact_differentiator({.second_derivative = bad}, static_cast<T>(0.01)).success);
            CHECK_FALSE(design::exact_differentiator({.second_derivative = T{10}}, bad).success);

            // A result whose fields were changed past the design's check is refused by the runtime's own.
            auto fll_by_hand = design::sogi_fll({.frequency = T{50}}, ts);
            REQUIRE(fll_by_hand.success);
            fll_by_hand.gains.gain = bad;
            CHECK_FALSE(SOGIFLL{fll_by_hand}.valid());
            auto red_by_hand = design::exact_differentiator({.second_derivative = T{10}}, ts);
            REQUIRE(red_by_hand.success);
            red_by_hand.Ts = bad;
            CHECK_FALSE(ExactDifferentiator{red_by_hand}.valid());
        }
        CHECK_FALSE(design::sogi_fll({.frequency = T{50}}, ts, design::FrequencyLimits{.upper = runtime_nan<T>()}).success);
        SOGIFLL fll{design::sogi_fll({.frequency = T{50}}, ts)};
        REQUIRE(fll.valid());
        for (int k = 0; k < 100; ++k) {
            fll.step(damp::sin(T{2} * numbers::pi_v<T> * T{50} * static_cast<T>(k) * ts));
        }
        CHECK(damp::isfinite(fll.frequency()));
        CHECK(Goertzel<T>(T{50}, ts, 64).block_size() == 64);
    }

    TEST_CASE_TEMPLATE("the PLLs, the SOGI-FLL and the robust differentiator refuse a sample that is not finite, and say so", T, float, double) {
        //! Each refusal follows a good sample, so a path that leaves the status as it was fails.
        const T                  ts{static_cast<T>(1e-4)};
        const T                  two_pi = T{2} * numbers::pi_v<T>;
        const design::PLLSpec<T> loop{.frequency = T{50}, .natural_frequency = T{100}, .damping = static_cast<T>(0.707)};
        const auto               wave = [&](int k, T shift) { return damp::cos((two_pi * T{50} * static_cast<T>(k) * ts) + shift); };
        const auto               refuses = [&](auto& pll, const auto& good, const auto& bad) {
            static_cast<void>(pll.step(good));
            REQUIRE(pll.last_status() == UpdateStatus::ok);
            const TurnPhase<T> coasted = pll.phase_after(ts); // θ̂ advanced at f̂ over the period: the prediction
            const T            f = pll.frequency();
            static_cast<void>(pll.step(bad));
            CHECK(pll.last_status() == UpdateStatus::refused);
            CHECK(pll.frequency() == f); // the loop filter held
            CHECK(pll.phase() == coasted);
            static_cast<void>(pll.step(good));
            REQUIRE(pll.last_status() == UpdateStatus::ok);
            const TurnPhase<T> held = pll.phase();
            static_cast<void>(pll.step(good, runtime_nan<T>())); // a measured period that is not finite: nothing moves
            CHECK(pll.last_status() == UpdateStatus::refused);
            CHECK(pll.phase() == held);
            static_cast<void>(pll.step(good, -ts)); // nor over a negative one
            CHECK(pll.last_status() == UpdateStatus::refused);
            CHECK(pll.phase() == held);
            const T held_f = pll.frequency();
            static_cast<void>(pll.step(good, T{0})); // no time has passed: taken, and nothing moves
            CHECK(pll.last_status() == UpdateStatus::ok);
            CHECK(pll.phase() == held);
            CHECK(pll.frequency() == held_f);
            pll.reset();
            CHECK(pll.last_status() == UpdateStatus::ok);
        };
        for (const T bad : non_finite<T>()) {
            SinglePhasePLL<T> single{design::pll(loop, ts, design::SinglePhase{})};
            ThreePhasePLL<T>  three{design::pll(loop, ts)};
            DSOGIPLL<T>       dsogi{design::pll(loop, ts, design::PositiveSequence{})};
            for (int k = 0; k < 50; ++k) {
                static_cast<void>(single.step(wave(k, T{0})));
                static_cast<void>(three.step(ColVec<3, T>{wave(k, T{0}), wave(k, -two_pi / T{3}), wave(k, two_pi / T{3})}));
                static_cast<void>(dsogi.step(AlphaBeta<T>{wave(k, T{0}), wave(k, -two_pi / T{4})}));
            }
            refuses(single, wave(50, T{0}), bad);
            refuses(three, ColVec<3, T>{wave(50, T{0}), wave(50, -two_pi / T{3}), wave(50, two_pi / T{3})}, ColVec<3, T>{T{0}, bad, T{0}});
            refuses(dsogi, AlphaBeta<T>{wave(50, T{0}), wave(50, -two_pi / T{4})}, AlphaBeta<T>{T{0}, bad});

            SOGIFLL fll{design::sogi_fll({.frequency = T{50}}, ts)};
            for (int k = 0; k < 50; ++k) {
                static_cast<void>(fll.step(wave(k, T{0})));
            }
            REQUIRE(fll.last_status() == UpdateStatus::ok);
            const T w = fll.frequency();
            const T v = fll.in_phase();
            CHECK(fll.step(bad) == w);
            CHECK(fll.last_status() == UpdateStatus::refused);
            CHECK(fll.in_phase() == v);

            ExactDifferentiator red{design::exact_differentiator({.second_derivative = T{10}}, static_cast<T>(0.01))};
            static_cast<void>(red.step(T{1}));
            REQUIRE(red.last_status() == UpdateStatus::ok);
            const T z0 = red.value();
            const T z1 = red.derivative();
            CHECK(red.step(bad) == z1);
            CHECK(red.last_status() == UpdateStatus::refused);
            CHECK(red.value() == z0);
            red.reset();
            CHECK(red.last_status() == UpdateStatus::ok);
        }

        //! One that is not valid() refuses every sample, and nothing moves.
        SinglePhasePLL<T> none{};
        CHECK(none.step(T{1}) == TurnPhase<T>{});
        CHECK(none.last_status() == UpdateStatus::refused);
        SOGIFLL<T> no_fll{};
        static_cast<void>(no_fll.step(T{1}));
        CHECK(no_fll.last_status() == UpdateStatus::refused);
    }

    TEST_CASE_TEMPLATE("PR and lead-lag set_limits, set_gains and set_frequency refuse a NaN or an infinite value and change nothing", T, float, double) {
        const T                   Ts = static_cast<T>(1e-4);
        PRController<T, 2>        pr{design::pr<T>({.Kp = T{1}, .Ki = T{10}, .frequency = T{50}, .bandwidth = T{5}}, Ts, design::Harmonics{{1, 3}})};
        LeadLagController<T, 2>   ll{design::lead_lag<T>({.phase_max = static_cast<T>(0.5), .crossover = T{10}, .dc_gain_boost = T{5}}, Ts)};
        const design::PRGains<T>  pr_gains = pr.gains();
        const auto                ll_gains = ll.gains();
        const design::PRLimits<T> held{.actuator = {.lower = T{-1}, .upper = T{1}}};
        REQUIRE(pr.valid());
        REQUIRE(ll.valid());
        REQUIRE(pr.set_limits(held));
        REQUIRE(ll.set_limits({.actuator = held.actuator}));
        for (const T bad : non_finite<T>()) {
            CHECK_FALSE(pr.set_limits({.actuator = {.lower = bad, .upper = T{1}}}));
            CHECK_FALSE(pr.set_limits({.actuator = {.lower = T{-1}, .upper = bad}}));
            CHECK_FALSE(pr.set_limits({.actuator = held.actuator, .resonant = {.lower = bad, .upper = T{1}}}));
            CHECK_FALSE(pr.set_limits({.actuator = held.actuator, .resonant = {.lower = T{-1}, .upper = bad}}));
            CHECK_FALSE(ll.set_limits({.actuator = {.lower = bad, .upper = T{1}}}));
            CHECK_FALSE(ll.set_limits({.actuator = {.lower = T{-1}, .upper = bad}}));
            for (int field = 0; field < 5; ++field) { // Kp, Ki, frequency, bandwidth, tracking_time
                auto g = pr_gains;
                (field == 0 ? g.Kp : field == 1 ? g.Ki
                                 : field == 2   ? g.frequency
                                 : field == 3   ? g.bandwidth
                                                : g.tracking_time)
                    = bad;
                CHECK_FALSE(pr.set_gains(g));
            }
            CHECK_FALSE(pr.set_frequency(bad));
            for (int field = 0; field < 6; ++field) { // K, z, p of each section
                auto  g = ll_gains;
                auto& section = g[static_cast<size_t>(field / 3)];
                (field % 3 == 0 ? section.K : field % 3 == 1 ? section.z
                                                             : section.p)
                    = bad;
                CHECK_FALSE(ll.set_gains(g));
            }
        }
        CHECK(bits_of(pr.limits().actuator.lower(0)) == bits_of(T{-1}));
        CHECK(bits_of(ll.limits().actuator.upper(0)) == bits_of(T{1}));
        CHECK(bits_of(pr.gains().frequency) == bits_of(pr_gains.frequency));
        CHECK(bits_of(pr.gains().Ki) == bits_of(pr_gains.Ki));
        CHECK(bits_of(ll.gains()[1].p) == bits_of(ll_gains[1].p));
        CHECK(damp::isfinite(pr.step(T{1})));
        CHECK(damp::isfinite(ll.step(T{1})));
    }

    TEST_CASE_TEMPLATE("controllers built from a result with a non-finite sample time, pole, zero or gain are invalid", T, float, double) {
        const T ts{static_cast<T>(1e-3)};
        for (const T bad : non_finite<T>()) {
            auto lead = design::lead({.phase_max = static_cast<T>(0.5), .crossover = T{10}}, ts);
            REQUIRE(lead.success);
            CHECK(LeadLagController<T>{lead}.valid());
            for (int field = 0; field < 3; ++field) { // Ts, z, p
                auto broken = lead;
                (field == 0 ? broken.Ts : field == 1 ? broken.gains[0].z
                                                     : broken.gains[0].p)
                    = bad;
                LeadLagController<T> c{broken};
                CHECK_FALSE(c.valid());
                CHECK(c.step(T{1}, T{0}) == T{0});
            }

            auto pr = design::pr(design::PRSpec<T>{.Kp = T{1}, .Ki = T{10}, .frequency = T{50}}, static_cast<T>(1e-4));
            REQUIRE(pr.success);
            pr.Ts = bad;
            CHECK_FALSE(PRController<T>{pr}.valid());

            auto smc = design::smc({.lambda = T{5}, .k = T{2}, .b0 = T{1}, .phi = static_cast<T>(0.1)}, ts);
            REQUIRE(smc.success);
            auto smc_ts = smc;
            smc_ts.Ts = bad;
            CHECK_FALSE(SMCController<T>{smc_ts}.valid());
            auto smc_phi = smc;
            smc_phi.gains.phi = bad;
            CHECK(smc_phi.to_continuous_transfer_function().num[0] == T{0}); // the zero TF of a design without a boundary layer
            CHECK_FALSE(SMCController<T>{smc_phi}.valid());
            auto smc_b0 = smc;
            smc_b0.gains.b0 = bad;
            CHECK(smc_b0.to_continuous_transfer_function().num[0] == T{0});
            CHECK_FALSE(SMCController<T>{smc_b0}.valid());
            CHECK(design::smc({.lambda = T{5}, .k = T{2}, .b0 = T{1}}, bad).status == DesignStatus::invalid_sample_time);

            auto stsmc = design::stsmc({.disturbance_bound = T{1}, .b0 = T{1}}, ts);
            REQUIRE(stsmc.success);
            auto stsmc_k1 = stsmc;
            stsmc_k1.gains.k1 = bad;
            CHECK_FALSE(STSMCController<T>{stsmc_k1}.valid());
            auto stsmc_b0 = stsmc;
            stsmc_b0.gains.b0 = bad;
            CHECK_FALSE(STSMCController<T>{stsmc_b0}.valid());
            CHECK(design::stsmc({.disturbance_bound = T{1}, .b0 = bad}, ts).status == DesignStatus::invalid_parameter);
            stsmc.Ts = bad;
            CHECK_FALSE(STSMCController<T>{stsmc}.valid());
            CHECK(design::stsmc({.k1 = T{1}, .k2 = T{1}, .b0 = T{1}}, bad).status == DesignStatus::invalid_sample_time);

            auto smith = design::smith_predictor(design::FOPDT<T>{.K = T{2}, .tau = T{1}}, static_cast<T>(0.01), design::InputDelay<16, T>{static_cast<T>(0.1)});
            REQUIRE(smith.success);
            auto smith_ts = smith;
            smith_ts.Ts = bad;
            CHECK(smith_ts.primary_pid().Kp == T{0});
            auto smith_b = smith;
            smith_b.b_fresh = bad;
            SmithPredictor<16, T> hand{PIController<T>{smith.pid}, smith_b};
            CHECK_FALSE(hand.valid());
            CHECK(design::smith_predictor(design::FOPDT<T>{.K = T{2}, .tau = T{1}}, bad, design::InputDelay<16, T>{static_cast<T>(0.1)}).status == DesignStatus::invalid_sample_time);
            CHECK(design::smith_predictor(design::FOPDT<T>{.K = T{2}, .tau = T{1}}, static_cast<T>(0.01), design::InputDelay<16, T>{bad}).status == DesignStatus::invalid_parameter);
        }
    }

    TEST_CASE_TEMPLATE("SMC, STSMC, ADRC and ESC set_gains and set_limits refuse a bad value at run time and change nothing", T, float, double) {
        //! A gain or a limit that arrives at run time, from a tuning link or a config file.
        const T                      Ts = static_cast<T>(1e-3);
        SMCController<T>             smc{design::smc({.lambda = T{10}, .k = T{5}, .b0 = T{1}, .phi = static_cast<T>(0.5)}, Ts, design::ActuatorLimits<1, T>{.lower = {T{-2}}, .upper = {T{2}}})};
        STSMCController<T>           st{design::stsmc({.k1 = T{2}, .k2 = T{2}, .b0 = T{1}, .lambda = T{5}}, Ts, design::ActuatorLimits<1, T>{.lower = {T{-2}}, .upper = {T{2}}})};
        const auto                   adrc_of = [&](T wc, T wo, T b0) { return design::adrc<2>({.bandwidth = wc, .observer_bandwidth = wo, .b0 = b0}, Ts, design::ActuatorLimits<1, T>{.lower = {T{-2}}, .upper = {T{2}}}); };
        ADRC                         adrc{adrc_of(T{10}, T{50}, T{2})};
        ExtremumSeekingController<T> esc{design::esc({.dither_amplitude = static_cast<T>(0.05), .dither_omega = T{250}, .gain = T{60}}, Ts, design::ActuatorLimits<1, T>{.lower = {T{-2}}, .upper = {T{2}}})};
        REQUIRE((smc.valid() && st.valid() && adrc.valid() && esc.valid()));
        for (int k = 0; k < 20; ++k) {
            const T y = static_cast<T>(0.01) * static_cast<T>(k);
            (void)smc.step(T{1}, y);
            (void)st.step(T{1}, y);
            (void)adrc.step(T{1}, y);
            (void)esc.step(y);
        }
        const auto smc_g = smc.gains();
        const auto st_g = st.gains();
        const auto adrc_K = adrc.gains();
        const auto lim = smc.limits();
        const T    v = st.integral_state();
        const auto z = adrc.disturbance_estimate();
        const T    uhat = esc.operating_point();
        const auto unchanged = [&] {
            const auto a = smc.gains();
            const auto b = st.gains();
            const auto c = adrc.gains();
            const auto adrc_lim = adrc.limits();
            return bits_of(a.lambda) == bits_of(smc_g.lambda) && bits_of(a.k) == bits_of(smc_g.k) && bits_of(a.b0) == bits_of(smc_g.b0)
                && bits_of(a.phi) == bits_of(smc_g.phi) && bits_of(b.k1) == bits_of(st_g.k1) && bits_of(b.k2) == bits_of(st_g.k2)
                && bits_of(b.b0) == bits_of(st_g.b0) && bits_of(b.lambda) == bits_of(st_g.lambda) && bits_of(b.k_lin) == bits_of(st_g.k_lin) && bits_of(b.phi) == bits_of(st_g.phi)
                && bits_of(c(0, 0)) == bits_of(adrc_K(0, 0)) && bits_of(c(0, 1)) == bits_of(adrc_K(0, 1))
                && bits_of(st.integral_state()) == bits_of(v) && bits_of(adrc.disturbance_estimate()) == bits_of(z)
                && bits_of(esc.operating_point()) == bits_of(uhat)
                && bits_of(smc.limits().actuator.upper(0)) == bits_of(lim.actuator.upper(0)) && bits_of(st.limits().actuator.lower(0)) == bits_of(lim.actuator.lower(0))
                && bits_of(adrc_lim.actuator.upper(0)) == bits_of(lim.actuator.upper(0)) && bits_of(adrc_lim.actuator.lower(0)) == bits_of(lim.actuator.lower(0)) && bits_of(esc.limits().actuator.lower(0)) == bits_of(lim.actuator.lower(0));
        };
        for (const T bad : non_finite<T>()) {
            for (int field = 0; field < 4; ++field) {
                auto     g = smc_g;
                T* const slots[] = {&g.lambda, &g.k, &g.b0, &g.phi};
                *slots[field] = bad;
                CHECK_FALSE(smc.set_gains(g));
                CHECK(unchanged());
            }
            for (int field = 0; field < 6; ++field) {
                auto     g = st_g;
                T* const slots[] = {&g.k1, &g.k2, &g.b0, &g.lambda, &g.k_lin, &g.phi};
                *slots[field] = bad;
                CHECK_FALSE(st.set_gains(g));
                CHECK(unchanged());
            }
            //! ADRC retunes with a redesign, which refuses the bad gain: set_gains takes none.
            CHECK_FALSE(adrc.set_gains(adrc_of(bad, T{50}, T{2})));
            CHECK_FALSE(adrc.set_gains(adrc_of(T{10}, bad, T{2})));
            CHECK_FALSE(adrc.set_gains(adrc_of(T{10}, T{50}, bad)));
            CHECK(unchanged());
            for (int end = 0; end < 2; ++end) {
                auto l = lim;
                (end == 0 ? l.actuator.lower(0) : l.actuator.upper(0)) = bad;
                CHECK_FALSE(smc.set_limits(l));
                CHECK_FALSE(st.set_limits({l.actuator}));
                auto a = adrc.limits();
                a.actuator = l.actuator;
                CHECK_FALSE(adrc.set_limits(a));
                auto e = esc.limits();
                (end == 0 ? e.actuator.lower(0) : e.actuator.upper(0)) = bad;
                CHECK_FALSE(esc.set_limits(e));
                auto o = esc.limits();
                (end == 0 ? o.operating_point.lower(0) : o.operating_point.upper(0)) = bad;
                CHECK_FALSE(esc.set_limits(o));
                CHECK(unchanged());
            }
        }
        auto neg_phi = smc_g;
        neg_phi.phi = static_cast<T>(-0.1);
        CHECK_FALSE(smc.set_gains(neg_phi));
        CHECK_FALSE(adrc.set_gains(adrc_of(T{10}, T{50}, T{0})));
        auto inverted = lim;
        inverted.actuator = {.lower = T{1}, .upper = T{-1}};
        CHECK_FALSE(smc.set_limits(inverted));
        CHECK(unchanged());
        //! And the laws run on as they did.
        CHECK(damp::isfinite(smc.step(T{1}, T{0})));
        CHECK(damp::isfinite(st.step(T{1}, T{0})));
        CHECK(damp::isfinite(adrc.step(T{1}, T{0})));
    }

    TEST_CASE_TEMPLATE("the laws' other tick forms refuse a NaN or an infinite argument and hold (#585)", T, float, double) {
        // step(r, y) and track(u, r, y) of every law: tests/test_contract.cpp.
        const T r = static_cast<T>(0.4);
        const T y = static_cast<T>(0.1);
        const T u = static_cast<T>(0.2);

        // One held tick: @p refused, then @p good on the law and on a twin that skipped it, the same to a few ulps.
        const auto holds = [](auto law, auto good, auto refused) {
            for (int k = 0; k < 10; ++k) {
                good(law, k);
            }
            CHECK(law.last_status() == UpdateStatus::ok);
            auto    twin = law;
            const T before = law.last_command();
            CHECK(bits_of(static_cast<T>(refused(law))) == bits_of(before));
            CHECK(bits_of(static_cast<T>(law.last_command())) == bits_of(before));
            CHECK(law.last_status() == UpdateStatus::refused);
            for (int k = 10; k < 40; ++k) {
                good(law, k);
                good(twin, k);
                CHECK(law.last_status() == UpdateStatus::ok);
                CHECK(static_cast<double>(law.last_command()) == doctest::Approx(static_cast<double>(twin.last_command())).epsilon(256.0 * static_cast<double>(eps<T>())));
            }
        };
        const auto tracked = [](auto& law, auto... args) {
            law.track(args...);
            return law.last_command();
        };
        const auto wave = [](int k) { return static_cast<T>(std::sin(0.3 * k)); };

        const PIDController<T> pid{damp::as<T>(design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0, .Kd = 0.1}, 0.01, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}, design::DerivativeFilter{.Tf = 0.02}, design::AntiWindup{.tracking_time = 0.1}))};
        const T                dt = static_cast<T>(0.012);
        const auto             timed = [&](auto& law, int k) { static_cast<void>(law.step(wave(k), y, dt)); };
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>(), -runtime_inf<T>()}) {
            holds(pid, timed, [&](auto& law) { return law.step(bad, y, dt); });
            holds(pid, timed, [&](auto& law) { return law.step(r, bad, dt); });
            holds(pid, timed, [&](auto& law) { return law.step(r, y, bad); });
            holds(pid, timed, [&](auto& law) { return tracked(law, bad, r, y, dt); });
            holds(pid, timed, [&](auto& law) { return tracked(law, u, bad, y, dt); });
            holds(pid, timed, [&](auto& law) { return tracked(law, u, r, bad, dt); });
            holds(pid, timed, [&](auto& law) { return tracked(law, u, r, y, bad); });

            PIDController<T> leaked = pid;
            leaked.set_i_term(u);
            leaked.set_i_term(bad);
            CHECK(leaked.i_term() == u);

            // The error forms, and the super-twisting law's on s.
            const auto on_error = [&](auto& law, int k) { static_cast<void>(law.step(wave(k))); };
            const auto on_error_alone = [&](const auto& law) {
                holds(law, on_error, [&](auto& l) { return l.step(bad); });
                holds(law, on_error, [&](auto& l) { return tracked(l, bad, r); });
                holds(law, on_error, [&](auto& l) { return tracked(l, u, bad); });
            };
            on_error_alone(PRController<T>{damp::as<T>(design::pr({.Kp = 0.5, .Ki = 200.0, .frequency = 50.0, .bandwidth = 5.0}, 1e-4))});
            on_error_alone(LeadLagController<T, 2>{damp::as<T>(design::lead_lag({.phase_max = 0.6, .crossover = 20.0, .dc_gain_boost = 10.0}, 1e-3))});
            on_error_alone(RepetitiveController<24, T>{damp::as<T>(design::repetitive({.frequency = 50.0, .gain = 0.5}, 1e-3))});
            holds(RepetitiveController<24, T>{damp::as<T>(design::repetitive({.frequency = 50.0, .gain = 0.5}, 1e-3))}, on_error, [&](auto& l) {
                l.back_calculate(bad, u);
                return l.last_command();
            });
            const STSMCController<T> stsmc{damp::as<T>(design::stsmc({.disturbance_bound = 2.0, .b0 = 1.0, .lambda = 5.0}, 1e-3))};
            const auto               sliding = [&](auto& law, int k) { static_cast<void>(law.step_sliding(wave(k))); };
            holds(stsmc, sliding, [&](auto& l) { return l.step_sliding(bad); });
            holds(stsmc, sliding, [&](auto& l) {
                l.track_sliding(bad, r);
                return l.last_command();
            });
            holds(stsmc, sliding, [&](auto& l) {
                l.track_sliding(u, bad);
                return l.last_command();
            });

            // The optimizer: a NaN objective is refused, unless it is flagged as not measured, which the law does not read.
            ExtremumSeekingController<T> esc{damp::as<T>(design::esc({.dither_amplitude = 0.05, .dither_omega = 250.0, .gain = 60.0, .lp_omega = 50.0}, 1e-3))};
            const auto                   seek = [&](auto& law, int k) { static_cast<void>(law.step(wave(k))); };
            holds(esc, seek, [&](auto& l) { return l.step(bad); });
            holds(esc, seek, [&](auto& l) { return tracked(l, bad); });
            holds(esc, seek, [&](auto& l) {
                l.back_calculate(bad);
                return l.last_command();
            });
            CHECK(damp::isfinite(esc.step(bad, false)));
            CHECK(esc.last_status() == UpdateStatus::ok);
        }
    }

    TEST_CASE_TEMPLATE("Cascade and SwitchedController refuse a NaN or an infinite argument for their laws, and hold (#585)", T, float, double) {
        const PIController<T> pi{damp::as<T>(design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01, design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}}))};
        const PIController<T> slow{damp::as<T>(design::pid(design::Parallel{.Kp = 0.5, .Ki = 1.0}, 0.03))};
        const T               y = static_cast<T>(0.1);
        const T               u = static_cast<T>(0.2);
        const auto            ref = [](int k) { return static_cast<T>(0.4 * std::sin(0.3 * k)); };

        using Loops = Cascade<PIController<T>, PIController<T>, T>;
        const auto tracks = [](Loops& c, T a, T b, T d, T e) {
            c.track(a, b, d, e);
            return c.last_command();
        };
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>(), -runtime_inf<T>()}) {
            const auto held = [&](auto refused, int ticks) { // the refused tick lands on an outer tick or on an inner one alone
                Loops law{slow, pi, design::InnerTicks{3}};
                REQUIRE(law.valid());
                for (int k = 0; k < ticks; ++k) {
                    static_cast<void>(law.step(ref(k), y, y));
                }
                Loops twin = law;
                CHECK(refused(law) == twin.last_command());
                CHECK(law.last_status() == UpdateStatus::refused);
                law.back_calculate(u / T{2}); // the refused tick's: not learned
                for (int k = ticks; k < ticks + 20; ++k) {
                    CHECK(static_cast<double>(law.step(ref(k), y, y)) == doctest::Approx(static_cast<double>(twin.step(ref(k), y, y))).epsilon(256.0 * static_cast<double>(eps<T>())));
                    CHECK(law.last_status() == UpdateStatus::ok);
                }
            };
            for (const int ticks : {9, 10}) {
                held([&](Loops& c) { return c.step(bad, y, y); }, ticks);
                held([&](Loops& c) { return c.step(y, bad, y); }, ticks);
                held([&](Loops& c) { return c.step(y, y, bad); }, ticks);
                held([&](Loops& c) { return c.step(bad, bad, y); }, ticks);
                held([&](Loops& c) { return tracks(c, bad, y, y, y); }, ticks);
                held([&](Loops& c) { return tracks(c, u, bad, y, y); }, ticks);
                held([&](Loops& c) { return tracks(c, u, y, bad, y); }, ticks);
                held([&](Loops& c) { return tracks(c, u, y, y, bad); }, ticks);
                held([&](Loops& c) { c.back_calculate(bad); return c.last_command(); }, ticks);
            }

            // A law switched in on a refused tick is still handed over on the next one.
            SwitchedController<PIController<T>, PIController<T>, PIController<T>, T> sw{pi, pi, slow};
            static_cast<void>(sw.step(y + u, y));
            const T before = sw.last_command();
            sw.set_mode(SwitchMode::Backup);
            CHECK(sw.step(bad, y) == before);
            CHECK(sw.last_status() == UpdateStatus::refused);
            CHECK(static_cast<double>(sw.step(y + u, y)) == doctest::Approx(static_cast<double>(before)).epsilon(16.0 * static_cast<double>(eps<T>())));

            // An experiment's command from outside.
            sw.set_mode(SwitchMode::Experiment);
            sw.inject(u);
            CHECK(sw.last_status() == UpdateStatus::ok);
            sw.inject(bad);
            CHECK(sw.last_status() == UpdateStatus::refused);
            CHECK(sw.last_command() == u);
        }
    }

    TEST_CASE_TEMPLATE("a refused tick returns the last command inside the limits in force (#585)", T, float, double) {
        const T                      nan = runtime_nan<T>();
        PIController<T>              pi{damp::as<T>(design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, 0.01))};
        ExtremumSeekingController<T> esc{damp::as<T>(design::esc({.dither_amplitude = 0.05, .dither_omega = 250.0, .gain = 60.0, .u_init = 1.0}, 1e-3))};
        CHECK(pi.step(nan, T{0}) == T{0}); // before any tick
        CHECK(pi.step(T{2}, T{0}) > T{4});
        auto lim = pi.limits();
        lim.actuator = {.lower = T{-1}, .upper = T{1}};
        REQUIRE(pi.set_limits(lim));
        CHECK(pi.step(T{2}, nan) == T{1});
        CHECK(pi.last_command() > T{4}); // the memory as it was
        auto seek = esc.limits();
        seek.actuator = {.lower = T{0}, .upper = static_cast<T>(0.5)};
        REQUIRE(esc.set_limits(seek));
        CHECK(esc.step(nan) == static_cast<T>(0.5));

        // A law that runs no design is not refusing a reading, but says it did not take it.
        PIDController<T> none{};
        CHECK(none.step(T{1}, T{0}) == T{0});
        CHECK(none.last_status() == UpdateStatus::refused);
    }

    TEST_CASE_TEMPLATE("ADRC refuses a result with an entry that is not finite: its gain or its observer's", T, float, double) {
        const auto good = design::adrc<1>({.bandwidth = T{10}, .observer_bandwidth = T{40}, .b0 = T{2}}, static_cast<T>(1e-3));
        REQUIRE(good.success);
        REQUIRE(ADRC{good}.valid());
        for (const T bad : non_finite<T>()) {
            auto gain = good;
            gain.K(0, 0) = bad;
            auto observer = good;
            observer.observer.M(1, 0) = bad;
            for (const auto& broken : {gain, observer}) {
                ADRC c{broken};
                CHECK_FALSE(c.valid());
                CHECK(c.step(T{1}, T{0}) == T{0});
            }
        }
    }

    TEST_CASE_TEMPLATE("ADRC and ESO on a plant refuse a b0 that is not finite rather than take the plant's", T, float, double) {
        const auto plant = TransferFunction{.num = {T{3}}, .den = {T{1}, T{2}, T{0}}}; // 3/(s(s + 2)): b₀ = 3
        const T    ts = static_cast<T>(1e-3);
        REQUIRE(design::adrc(plant, ts, design::ADRCGains<T>{.bandwidth = T{10}, .observer_bandwidth = T{40}, .b0 = T{0}}).success); // 0: the plant's
        for (const T bad : non_finite<T>()) {
            const auto a = design::adrc(plant, ts, design::ADRCGains<T>{.bandwidth = T{10}, .observer_bandwidth = T{40}, .b0 = bad});
            CHECK_FALSE(a.success);
            CHECK(a.status == design::DesignStatus::invalid_parameter);
            const auto e = design::eso(plant, ts, design::ESOGains<T>{.bandwidth = T{40}, .b0 = bad});
            CHECK_FALSE(e.success);
            CHECK(e.status == design::DesignStatus::invalid_parameter);
        }
    }

    TEST_CASE_TEMPLATE("PID helpers refuse a non-finite filter or damping", T, float, double) {
        for (const T bad : non_finite<T>()) {
            design::PIDGains<T> g{};
            g.Kp = T{1};
            g.Ki = T{1};
            g.Kd = static_cast<T>(0.1);
            g.Tf = bad;
            CHECK_FALSE(g.to_continuous_state_space_2dof().has_value());
            //! Each gives 0, which the rule it feeds refuses (#514): they gave 30 degrees and a NaN.
            CHECK(design::phase_margin_from_damping_ratio(bad) == T{0});
            CHECK(design::damping_ratio_from_overshoot_percent(bad) == T{0});
        }
        CHECK(design::phase_margin_from_damping_ratio(T{-1}) == T{0});
        CHECK(design::phase_margin_from_damping_ratio(T{1}) > T{70});
        const T Ts = static_cast<T>(0.01);
        CHECK(design::pid(design::Ultimate{.Ku = T{4}, .Tu = T{1}}, Ts, design::LoopShape{.phase_margin = T{0}}).status == DesignStatus::invalid_parameter);
        const auto motor = TransferFunction<1, 2, T>{.num = {T{1}}, .den = {T{1}, T{1}}};
        CHECK(design::pid(motor, Ts, design::PolePlacement{.omega = T{5}, .zeta = T{0}}).status == DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("an adaptation gate never allows a set, a confidence or a threshold that is not finite (#514)", T, float, double) {
        const ColVec<2, T> good{T{1}, T{2}};
        for (const T bad : non_finite<T>()) {
            AdaptationGate<2, T> gate{static_cast<T>(0.5), ColVec<2, T>{T{1}, T{1}}};
            CHECK_FALSE(gate.evaluate(true, bad, good).allow_update);
            CHECK_FALSE(gate.evaluate(true, T{1}, ColVec<2, T>{T{1}, bad}).allow_update); // the first set, with nothing to compare it with
            CHECK_FALSE(gate.has_accepted());
            CHECK(gate.evaluate(true, T{1}, good).allow_update);
            CHECK_FALSE(gate.evaluate(true, T{1}, ColVec<2, T>{bad, T{2}}).allow_update);
            CHECK(gate.accepted_parameters()(0) == T{1});
            CHECK_FALSE((AdaptationGate<2, T>{bad, ColVec<2, T>{T{1}, T{1}}}.evaluate(true, T{1}, good).allow_update));
            CHECK_FALSE((AdaptationGate<2, T>{T{0}, ColVec<2, T>{T{1}, bad}}.evaluate(true, T{1}, good).allow_update));
        }
        CHECK(AdaptationGate<2, T>{}.evaluate(true, T{0}, good).allow_update);
    }

    TEST_CASE_TEMPLATE("a relay test fails on a reading that is not finite, and sends its bias (#514)", T, float, double) {
        const T    Ts = static_cast<T>(0.01);
        const auto test = design::relay_test({.amplitude = T{1}}, Ts, design::OperatingPoint{.x = {}, .u = {static_cast<T>(0.25)}, .y = {T{0}}});
        REQUIRE(test.success);
        for (const T bad : non_finite<T>()) {
            for (const int at : {0, 37, 400}) { // on the first sample, in the warm-up, and while it measures
                RelayAutotuner<T> tuner{test};
                T                 y{0};
                T                 slow{0};
                for (int k = 0; k < at; ++k) {
                    const T u = tuner.step(y).u;
                    slow += Ts * T{5} * (u - slow); // two lags and an integrator, which oscillate under a relay
                    y += Ts * T{2} * slow;
                }
                if (tuner.status() == RelayAutotuneStatus::Done) {
                    continue;
                }
                const auto out = tuner.step(bad);
                CHECK(out.status == RelayAutotuneStatus::Failed);
                CHECK(out.u == static_cast<T>(0.25));
                CHECK(tuner.step(T{0}).status == RelayAutotuneStatus::Failed);
                tuner.reset();
                CHECK(tuner.step(T{0}).status == RelayAutotuneStatus::Warmup);
            }
        }
    }

    TEST_CASE_TEMPLATE("a frequency-response point with a sample that is not finite is not valid (#514)", T, float, double) {
        const T w = T{2} * damp::numbers::pi_v<T> / T{20}; // 50 Hz at 1 kHz: 20 samples per cycle
        for (const T bad : non_finite<T>()) {
            for (const bool input : {false, true}) {
                const T                          Ts = static_cast<T>(1e-3);
                FrequencyResponseEstimator<1, T> sequential{design::frequency_response_estimator(design::SteppedSineSpec<1, T>{.frequencies_hz = {T{50}}, .cycles_per_freq = 3, .blocks = 3}, Ts)};
                FrequencyResponseEstimator<1, T> bank{design::frequency_response_estimator(design::MultiSineSpec<1, T>{.tones = {{.amplitude = T{1}, .freq_hz = T{50}}}}, Ts)};
                REQUIRE(sequential.size() == 1);
                for (int k = 0; k < 60; ++k) {
                    const T    s = damp::sin(w * static_cast<T>(k));
                    const bool hit = k == 25; // in the second block of three
                    const T    u = (hit && input) ? bad : s;
                    const T    y = (hit && !input) ? bad : T{2} * s;
                    const bool done = sequential.push(u, y);
                    CHECK(done == (k == 59));
                    if (bank.push(u, y)) {
                        CHECK(bank.point(0).valid == (k != 39)); // only its own block is lost
                    }
                }
                CHECK_FALSE(sequential.point(0).valid);
                CHECK(damp::isfinite(sequential.point(0).magnitude));
                CHECK(sequential.valid_count() == 0);
            }
        }
    }

    TEST_CASE_TEMPLATE("to_coeffs and the balanced reductions refuse a model with an entry that is not finite (#514)", T, float, double) {
        const T Ts = static_cast<T>(0.01);
        for (const T bad : non_finite<T>()) {
            for (const T period : {T{0}, Ts}) { // continuous, and discrete
                const T    a = (period > T{0}) ? static_cast<T>(0.5) : T{-1};
                StateSpace one{.A = Matrix<1, 1, T>{{a}}, .B = Matrix<1, 1, T>{{T{1}}}, .C = Matrix<1, 1, T>{{T{1}}}, .D = Matrix<1, 1, T>{{T{0}}}, .Ts = period};
                StateSpace two{.A = Matrix<2, 2, T>{{a, T{0}}, {T{0}, a / T{2}}}, .B = Matrix<2, 1, T>{{T{1}}, {T{1}}}, .C = Matrix<1, 2, T>{{T{1}, T{1}}}, .D = Matrix<1, 1, T>{{T{0}}}, .Ts = period};
                REQUIRE(design::to_coeffs(one, Ts).success);
                REQUIRE(design::to_coeffs(two, Ts).success);
                for (const int where : {0, 1, 2, 3}) {
                    auto m = one;
                    auto n = two;
                    (where == 0 ? m.A(0, 0) : where == 1 ? m.B(0, 0)
                                          : where == 2   ? m.C(0, 0)
                                                         : m.D(0, 0))
                        = bad;
                    (where == 0 ? n.A(0, 1) : where == 1 ? n.B(1, 0)
                                          : where == 2   ? n.C(0, 1)
                                                         : n.D(0, 0))
                        = bad;
                    CHECK(design::to_coeffs(m, Ts).status == DesignStatus::singular);
                    CHECK(design::to_coeffs(n, Ts).status == DesignStatus::singular);
                }
            }
            StateSpace<2, 1, 1, T, 1, 1> noisy{.A = {{T{-1}, T{0}}, {T{0}, T{-10}}}, .B = {{T{1}}, {T{1}}}, .C = {{T{1}, static_cast<T>(0.1)}}, .G = {{T{1}}, {T{0}}}, .H = {{T{1}}}};
            REQUIRE(design::balanced_realization(noisy).success);
            REQUIRE(design::balanced_reduction<1>(noisy).success);
            for (const bool process : {false, true}) {
                auto m = noisy;
                (process ? m.G(1, 0) : m.H(0, 0)) = bad;
                CHECK(design::balanced_realization(m).status == DesignStatus::non_finite_model);
                CHECK(design::balanced_reduction<1>(m).status == DesignStatus::non_finite_model);
                CHECK_FALSE(design::hankel_singular_values(m).has_value());
            }
        }
    }

    TEST_CASE_TEMPLATE("an input that is not finite is the caller's: predict takes it, and every reading after it is refused until a restart (#514)", T, float, double) {
        const T    Ts = static_cast<T>(0.01);
        StateSpace plant{.A = Matrix<1, 1, T>{{T{-1}}}, .B = Matrix<1, 1, T>{{T{1}}}, .C = Matrix<1, 1, T>{{T{1}}}};
        const auto kalman = design::kalman(plant, Ts, design::KalmanNoise{.Q = Matrix<1, 1, T>{{T{1}}}, .R = Matrix<1, 1, T>{{static_cast<T>(0.01)}}});
        const auto eso = design::eso<1>({.bandwidth = T{50}, .b0 = T{1}}, Ts);
        REQUIRE(kalman.success);
        REQUIRE(eso.success);
        const auto check = [](auto& filter, T bad, const auto& restart) {
            filter.predict(ColVec<1, T>{T{1}});
            filter.update(ColVec<1, T>{T{1}});
            REQUIRE(filter.last_status() == UpdateStatus::ok);
            filter.predict(ColVec<1, T>{bad});
            for (int k = 0; k < 3; ++k) {
                filter.update(ColVec<1, T>{T{1}});
                CHECK(filter.last_status() == UpdateStatus::refused);
                filter.predict(ColVec<1, T>{T{1}});
            }
            restart(filter);
            filter.predict(ColVec<1, T>{T{1}});
            filter.update(ColVec<1, T>{T{1}});
            CHECK(filter.last_status() == UpdateStatus::ok);
        };
        for (const T bad : non_finite<T>()) {
            FixedGainObserver observer{kalman};
            KalmanFilter      filter{kalman};
            ESO               disturbance{eso};
            check(observer, bad, [](auto& o) { o.reset(ColVec<1, T>{}); }); // reset(x0) to a start of the test's own, as the others
            check(filter, bad, [](auto& k) { k.reset(ColVec<1, T>{}, Matrix<1, 1, T>::identity()); });
            check(disturbance, bad, [](auto& z) { z.reset(); });
        }
    }

    TEST_CASE("AMIGO refuses a relay point whose finite inputs overflow its model") {
        // Ks·Ku overflows to +Inf, so τ is +Inf and the gains NaN: they were returned as a success.
        volatile double big = 1e200;
        const auto      gains = design::pid(design::Ultimate{.Ku = static_cast<double>(big), .Tu = 1.0, .K = static_cast<double>(big)}, 0.01, design::AMIGO{});
        CHECK(gains.status == DesignStatus::invalid_parameter);
        CHECK(design::pid(design::Ultimate{.Ku = 4.0, .Tu = 1.0, .K = 0.5}, 0.01, design::AMIGO{}).success);
    }

    TEST_CASE_TEMPLATE("design::pid refuses a non-finite model, rule, option or Ts number", T, float, double) {
        const T ts = static_cast<T>(0.01);
        REQUIRE(design::pid(design::FOPDT<T>{.K = T{2}, .L = T{1}, .tau = T{5}}, ts, design::SIMC<T>{.tau_c = T{1}}).success);
        REQUIRE(design::pid(design::FOPDT<T>{.K = T{2}, .L = T{1}, .tau = T{5}}, ts, design::AMIGO{}).success);
        REQUIRE(design::pid(design::Ultimate<T>{.Ku = T{4}, .Tu = T{2}}, ts, design::LoopShape<T>{}).success);
        REQUIRE(design::pid(design::Parallel<T>{.Kp = T{1}, .Ki = T{1}}, ts).success);
        REQUIRE(design::pid(design::Standard<T>{.Kp = T{1}, .Ti = T{1}}, ts).success);
        for (const T bad : non_finite<T>()) {
            const auto simc = [&](T K, T L, T tau, T tau_c) { return design::pid(design::FOPDT<T>{.K = K, .L = L, .tau = tau}, ts, design::SIMC<T>{.tau_c = tau_c}).status; };
            CHECK(simc(bad, T{1}, T{5}, T{1}) == DesignStatus::invalid_parameter);
            CHECK(simc(T{2}, bad, T{5}, T{1}) == DesignStatus::invalid_parameter);
            CHECK(simc(T{2}, T{1}, bad, T{1}) == DesignStatus::invalid_parameter);
            CHECK(simc(T{2}, T{1}, T{5}, bad) == DesignStatus::invalid_parameter);
            CHECK(design::pid(design::FOPDT<T>{.K = T{2}, .L = bad, .tau = T{5}}, ts, design::AMIGO{}).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(design::FOPDT<T>{.K = T{2}, .L = T{1}, .tau = bad}, ts, design::AMIGO{}).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(design::Ultimate<T>{.Ku = bad, .Tu = T{2}}, ts, design::LoopShape<T>{}).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(design::Ultimate<T>{.Ku = T{4}, .Tu = bad}, ts, design::LoopShape<T>{}).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(design::Ultimate<T>{.Ku = T{4}, .Tu = T{2}}, ts, design::LoopShape<T>{.phase_margin = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(design::Ultimate<T>{.Ku = T{4}, .Tu = T{2}, .K = bad}, ts, design::AMIGO{}).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(design::Parallel<T>{.Kp = bad}, ts).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(design::Parallel<T>{.Kp = T{1}, .Ki = bad}, ts).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(design::Parallel<T>{.Kp = T{1}, .Kd = bad}, ts).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(design::Standard<T>{.Kp = T{1}, .Ti = bad}, ts).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(design::Standard<T>{.Kp = T{1}, .Ti = T{1}, .Td = bad}, ts).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(design::Parallel<T>{.Kp = T{1}}, bad).status == DesignStatus::invalid_sample_time);
            const auto opt = [&](const auto& option) { return design::pid(design::Parallel<T>{.Kp = T{1}, .Ki = T{1}, .Kd = T{1}}, ts, option).status; };
            CHECK(opt(design::DerivativeFilter<T>{.Tf = bad}) == DesignStatus::invalid_parameter);
            CHECK(opt(design::SetpointWeights<T>{.b = bad}) == DesignStatus::invalid_parameter);
            CHECK(opt(design::SetpointWeights<T>{.c = bad}) == DesignStatus::invalid_parameter);
            CHECK(opt(design::AntiWindup<T>{.tracking_time = bad}) == DesignStatus::invalid_parameter);
            CHECK(opt(design::AntiWindup<T>{.limits = {.lower = bad, .upper = T{1}}}) == DesignStatus::invalid_parameter);
            const design::PRSpec<T> resonant{.Kp = T{1}, .Ki = T{10}, .frequency = T{50}};
            CHECK(design::pr(resonant, static_cast<T>(1e-4), design::AntiWindup<T>{.tracking_time = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::pr(resonant, static_cast<T>(1e-4), design::AntiWindup<T>{.limits = {.lower = T{-1}, .upper = bad}}).status == DesignStatus::invalid_parameter);
            CHECK(opt(design::ActuatorLimits<1, T>{.lower = {T{-1}}, .upper = {bad}}) == DesignStatus::invalid_parameter);
            const StateSpace<1, 1, 1, T> lag{.A = {{T{-1}}}, .B = {{T{1}}}, .C = {{T{1}}}};
            CHECK(design::pid(lag, ts, design::LoopShape<T>{.crossover = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(lag, ts, design::PolePlacement<T>{.omega = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(lag, ts, design::PolePlacement<T>{.omega = T{2}, .zeta = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::pid(lag, ts, design::Poles{bad, T{-5}}).status == DesignStatus::invalid_parameter);
        }
    }

    TEST_CASE_TEMPLATE("MPC horizon suggestions refuse a non-finite settling time or sample time", T, float, double) {
        for (const T bad : non_finite<T>()) {
            CHECK_FALSE(design::suggest_mpc_horizon(bad, static_cast<T>(0.01)).success);
            CHECK_FALSE(design::suggest_mpc_horizon(T{1}, bad).success);
            const StateSpace<1, 1, 1, T> plant{.A = {{static_cast<T>(0.9)}}, .B = {{T{1}}}, .C = {{T{1}}}, .Ts = bad};
            CHECK_FALSE(design::suggest_mpc_horizon(plant).success);
        }
        CHECK(design::suggest_mpc_horizon(T{1}, static_cast<T>(0.01)).success);
    }

    TEST_CASE("JordanPoles refuses a weight that is not finite with invalid_parameter") {
        const StateSpace<2, 1, 1, double> sys{
            .A = {{1.0, 0.1}, {0.0, 1.0}},
            .B = {{0.005}, {0.1}},
            .C = {{1.0, 0.0}},
            .Ts = 0.1,
        };
        for (const double bad : {runtime_nan<double>(), runtime_inf<double>()}) {
            CHECK(design::state_feedback(sys, design::JordanPoles{.blocks = {design::JordanBlock{0.5, 2}}, .objective = design::JordanObjective::ConditionNumber, .objective_weight = bad}).status == DesignStatus::invalid_parameter);
        }
        CHECK(design::state_feedback(sys, design::JordanPoles{.blocks = {design::JordanBlock{0.5, 2}}}).success);
    }

    TEST_CASE("branch-and-bound floor passes a NaN through instead of casting it") {
        CHECK_FALSE(damp::isfinite(design::detail::floor_scalar(runtime_nan<double>())));
        CHECK(design::detail::floor_scalar(2.5) == 2.0);
        CHECK(design::detail::floor_scalar(-2.5) == -3.0);
    }

    TEST_CASE_TEMPLATE("observers built from a result with a non-finite sample time are invalid", T, float, double) {
        for (const T bad : non_finite<T>()) {
            auto eso = design::eso<1>({.bandwidth = T{40}, .b0 = T{2}}, static_cast<T>(1e-3));
            REQUIRE(eso.success);
            eso.Ts = bad;
            CHECK_FALSE(ESO<1, T>{eso}.valid());
            CHECK(design::eso<1>({.bandwidth = T{40}, .b0 = T{2}}, bad).status == DesignStatus::invalid_sample_time);
            CHECK(design::adrc<1>({.bandwidth = T{10}, .observer_bandwidth = T{40}, .b0 = T{2}}, bad).status == DesignStatus::invalid_sample_time);

            const StateSpace<2, 1, 1, T> sys{
                .A = {{T{1}, static_cast<T>(0.1)}, {T{0}, T{1}}},
                .B = {{static_cast<T>(0.005)}, {static_cast<T>(0.1)}},
                .C = {{T{1}, T{0}}},
                .Ts = static_cast<T>(0.1),
            };
            auto placed = design::observer(sys, design::ObserverPoles{static_cast<T>(0.3), static_cast<T>(0.4)});
            REQUIRE(placed.success);
            CHECK(FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, T>{placed}.valid());
            placed.sys.Ts = bad;
            CHECK_FALSE(FixedGainObserver<ObserverShape{.nx = 2, .nu = 1, .ny = 1}, T>{placed}.valid());

            auto filtered = design::kalman(sys, design::KalmanNoise{.Q = Matrix<2, 2, T>::identity(), .R = static_cast<T>(0.01)});
            REQUIRE(filtered.success);
            CHECK(KalmanFilter{filtered}.valid());
            filtered.sys.Ts = bad;
            CHECK_FALSE(KalmanFilter{filtered}.valid());
            // The model route: the same model and noise, the estimate held where it starts.
            KalmanFilter recursive{filtered.sys, {.Q = filtered.Q, .R = filtered.R}, ColVec<2, T>{T{1}, T{2}}};
            CHECK_FALSE(recursive.valid());
            recursive.predict(ColVec<1, T>{T{1}});
            recursive.update(ColVec<1, T>{T{0}});
            CHECK(recursive.last_status() == UpdateStatus::refused);
            CHECK(recursive.state()[0] == T{1});
            CHECK(recursive.state()[1] == T{2});
        }
    }

    TEST_CASE_TEMPLATE("design::innovation_dob, design::dob, and the DOB's kernel refuse a non-finite entry", T, float, double) {
        const T Ts = static_cast<T>(1e-3);
        for (const T bad : non_finite<T>()) {
            REQUIRE(design::innovation_dob<T>({.bandwidth = T{50}, .leak_time = T{2}}, Ts).success);
            CHECK(design::innovation_dob<T>({.bandwidth = bad}, Ts).status == DesignStatus::invalid_parameter);
            CHECK(design::innovation_dob<T>({.bandwidth = T{50}, .leak_time = bad}, Ts).status == DesignStatus::invalid_parameter);
            CHECK(design::innovation_dob<T>({.bandwidth = T{50}}, bad).status == DesignStatus::invalid_sample_time);
            CHECK(design::innovation_dob<T>({.bandwidth = T{50}}, Ts, design::InnovationDeadband<T>{.threshold = bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::innovation_dob<T>({.bandwidth = T{50}}, Ts, design::DisturbanceLimits<1, T>{.lower = {bad}, .upper = {T{1}}}).status == DesignStatus::invalid_parameter);
            const StateSpace<1, 1, 1, T> plant{.A = Matrix<1, 1, T>{{T{-10}}}, .B = Matrix<1, 1, T>{{T{10}}}, .C = Matrix<1, 1, T>{{T{1}}}};
            REQUIRE(design::dob(plant, Ts, design::DOBSpec{.q_bandwidth = T{100}}).success);
            CHECK(design::dob(plant, Ts, design::DOBSpec{.q_bandwidth = bad}).status == DesignStatus::invalid_parameter);
            auto broken = plant;
            broken.A(0, 0) = bad;
            CHECK(design::dob(broken, Ts, design::DOBSpec{.q_bandwidth = T{100}}).status == DesignStatus::non_finite_model);
            const damp::array<T, 2> Bn{T{1}, static_cast<T>(0.5)};
            const damp::array<T, 2> An{T{1}, static_cast<T>(-0.9)};
            const damp::array<T, 1> Qn{static_cast<T>(0.1)};
            const damp::array<T, 2> Qd{T{1}, static_cast<T>(-0.9)};
            REQUIRE(design::detail::dob_from(Bn, An, Qn, Qd).success);
            CHECK_FALSE(design::detail::dob_from(damp::array<T, 2>{bad, static_cast<T>(0.5)}, An, Qn, Qd).success);
            CHECK_FALSE(design::detail::dob_from(Bn, damp::array<T, 2>{bad, static_cast<T>(-0.9)}, Qn, Qd).success);
            CHECK_FALSE(design::detail::dob_from(Bn, An, Qn, damp::array<T, 2>{T{1}, bad}).success);
            CHECK_FALSE(::damp::detail::schur_stable(damp::array<T, 3>{T{1}, bad, static_cast<T>(0.25)}));
        }
    }

    TEST_CASE_TEMPLATE("a frequency-response estimator refuses a non-finite frequency or sample time", T, float, double) {
        const T Ts = static_cast<T>(1e-3);
        for (const T bad : non_finite<T>()) {
            CHECK(design::frequency_response_estimator(design::SteppedSineSpec<2, T>{.frequencies_hz = {T{10}, bad}}, Ts).status == DesignStatus::invalid_parameter);
            CHECK(design::frequency_response_estimator(design::SteppedSineSpec<1, T>{.frequencies_hz = {T{10}}}, bad).status == DesignStatus::invalid_sample_time);
            CHECK(design::frequency_response_estimator(design::MultiSineSpec<1, T>{.tones = {{.amplitude = T{1}, .freq_hz = bad}}}, Ts).status == DesignStatus::invalid_parameter);
            CHECK(design::frequency_response_estimator(design::MultiSineSpec<1, T>{.tones = {{.amplitude = T{1}, .freq_hz = T{10}}}}, bad).status == DesignStatus::invalid_sample_time);
        }
        CHECK(design::frequency_response_estimator(design::SteppedSineSpec<1, T>{.frequencies_hz = {T{10}}}, Ts).success);
        CHECK(design::frequency_response_estimator(design::MultiSineSpec<1, T>{.tones = {{.amplitude = T{1}, .freq_hz = T{10}}}}, Ts).success);
    }

    TEST_CASE_TEMPLATE("INS and attitude steps hold on a non-finite dt", T, float, double) {
        for (const T bad : non_finite<T>()) {
            InsState<T> x{};
            x.v = Vec3<T>{T{1}, T{2}, T{3}};
            const Vec3<T>     omega{static_cast<T>(0.1), T{0}, T{0}};
            const Vec3<T>     a_b{T{0}, T{0}, static_cast<T>(-9.8)};
            const InsState<T> y = mechanize_step_from_corrected(x, omega, a_b, bad, NavFrame::NED);
            CHECK(bits_of(y.v[0]) == bits_of(x.v[0]));
            CHECK(bits_of(y.p[2]) == bits_of(x.p[2]));
            const auto F = detail::ins_error_jacobian(x.q, omega, a_b, bad);
            CHECK(F(0, 0) == T{1}); // the identity
            CHECK(F(3, 6) == T{0});

            CHECK_FALSE(detail::eskf_accel_gate_ok(Vec3<T>{T{0}, T{0}, T{1}}, Vec3<T>{T{0}, T{0}, bad}, static_cast<T>(0.1)));
        }
    }

    TEST_CASE_TEMPLATE("an orientation filter refuses a non-finite reading or dt and recovers (#478)", T, float, double) {
        //! One NaN gyro sample left the quaternion NaN until reset(), in all five filters.
        const T       dt = static_cast<T>(0.01);
        const auto    q_true = Quaternion<T>::from_euler(Euler<T, EulerOrder::ZYX>(T{0}, static_cast<T>(-0.2), static_cast<T>(0.3)));
        const Vec3<T> up{T{0}, T{0}, T{1}};
        const Vec3<T> accel = q_true.conjugate().rotate(Vec3<T>{T{0}, T{0}, kStandardGravity<T>});
        const Vec3<T> mag = q_true.conjugate().rotate(Vec3<T>{T{0}, T{1}, T{0}});

        // A sample is [accel, gyro, mag, dt]: entries 3 to 5 and 9 are what the prediction runs on.
        ColVec<10, T> good{};
        for (size_t i = 0; i < 3; ++i) {
            good[i] = accel[i];
            good[6 + i] = mag[i];
        }
        good[9] = dt;

        const auto recovers = [&](const doctest::String& name, const auto& design, auto with_mag) {
            CAPTURE(name);
            const auto step = [](auto& f, const ColVec<10, T>& s) {
                const Vec3<T> a{s[0], s[1], s[2]};
                const Vec3<T> w{s[3], s[4], s[5]};
                if constexpr (decltype(with_mag)::value) {
                    step_marg(f, a, w, Vec3<T>{s[6], s[7], s[8]}, s[9]);
                } else {
                    step_imu(f, a, w, s[9]);
                }
            };
            for (size_t entry = 0; entry < 10; ++entry) {
                if (!decltype(with_mag)::value && entry >= 6 && entry <= 8) {
                    continue; // takes no magnetometer
                }
                for (const T bad : non_finite<T>()) {
                    CAPTURE(entry);
                    auto f = design;
                    auto clean = design;
                    for (int k = 0; k < 10; ++k) {
                        step(f, good);
                        step(clean, good);
                    }
                    REQUIRE(f.last_status() == UpdateStatus::ok);
                    const Quaternion<T> before = f.orientation();

                    ColVec<10, T> sample = good;
                    sample[entry] = bad;
                    step(f, sample);
                    step(clean, good);
                    CHECK(f.last_status() == UpdateStatus::refused);
                    const Quaternion<T> after = f.orientation();
                    REQUIRE(damp::isfinite(after.w()));
                    REQUIRE(damp::isfinite(after.x()));
                    REQUIRE(damp::isfinite(after.y()));
                    REQUIRE(damp::isfinite(after.z()));
                    if (entry == 9 || (entry >= 3 && entry <= 5)) { // no prediction to make: the estimate is held
                        CHECK(bits_of(after.w()) == bits_of(before.w()));
                        CHECK(bits_of(after.x()) == bits_of(before.x()));
                        CHECK(bits_of(after.y()) == bits_of(before.y()));
                        CHECK(bits_of(after.z()) == bits_of(before.z()));
                    }

                    for (int k = 0; k < 1500; ++k) {
                        step(f, good);
                        step(clean, good);
                    }
                    CHECK(f.last_status() == UpdateStatus::ok);
                    const Quaternion<T> error = clean.orientation().conjugate() * f.orientation();
                    CHECK(error.log().norm() < static_cast<T>(5e-3));
                    CHECK((f.orientation().conjugate().rotate(up) - q_true.conjugate().rotate(up)).norm() < static_cast<T>(5e-3));
                }
            }
        };

        const design::AttitudeNoise<T> noise{.gyro_density = static_cast<T>(0.003), .gyro_bias_walk = static_cast<T>(1e-4), .accel_std = static_cast<T>(0.3), .mag_std = static_cast<T>(0.05)};
        recovers("complementary", ComplementaryFilter<T>{design::complementary({.tau = 0.5}, kEnu)}, damp::false_type{});
        recovers("Madgwick", MadgwickFilter<T>{design::madgwick({.beta = 0.1}, kEnu)}, damp::true_type{});
        recovers("Madgwick, IMU", MadgwickFilter<T>{design::madgwick({.beta = 0.1}, kEnu)}, damp::false_type{});
        recovers("Mahony", MahonyFilter<T>{design::mahony({.Kp = 2.0, .Ki = 0.1}, kEnu)}, damp::true_type{});
        recovers("Mahony, IMU", MahonyFilter<T>{design::mahony({.Kp = 2.0, .Ki = 0.1}, kEnu)}, damp::false_type{});
        recovers("ESKF, IMU", ESKFOrientationFilter<T, 3>{design::eskf_imu(noise)}, damp::false_type{});
        recovers("ESKF, MARG", ESKFOrientationFilter<T, 6>{design::eskf_marg(noise)}, damp::true_type{});
    }

    TEST_CASE_TEMPLATE("the scalar complementary filter refuses a non-finite rate or dt and holds (#478)", T, float, double) {
        for (const T bad : non_finite<T>()) {
            ComplementaryFilter<T, T> f{design::complementary({.tau = 0.5}, design::ScalarEstimate{})};
            const T                   dt = static_cast<T>(0.01);
            f.step(T{1}, bad, dt); // seeds nothing
            CHECK(f.last_status() == UpdateStatus::refused);
            f.step(T{1}, T{0}, dt);
            REQUIRE(f.value() == T{1});
            f.step(T{2}, bad, dt);
            CHECK(f.last_status() == UpdateStatus::refused);
            CHECK(bits_of(f.value()) == bits_of(T{1}));
            f.step(T{2}, T{0}, bad);
            CHECK(f.last_status() == UpdateStatus::refused);
            CHECK(bits_of(f.value()) == bits_of(T{1}));
            f.step(T{2}, T{0}, dt);
            CHECK(f.last_status() == UpdateStatus::ok);
            CHECK(f.value() > T{1});
        }
    }

    TEST_CASE_TEMPLATE("InsNavigator refuses a non-finite IMU sample and holds (#478)", T, float, double) {
        const T            dt = static_cast<T>(0.01);
        const ImuSample<T> level{.gyro = Vec3<T>{}, .accel = specific_force_at_rest(Quaternion<T>::identity(), NavFrame::ENU)};
        for (const T bad : non_finite<T>()) {
            for (size_t entry = 0; entry < 7; ++entry) {
                CAPTURE(entry);
                InsNavigator<T> nav{damp::as<T>(design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2})), NavFrame::ENU};
                nav.predict(level, dt);
                nav.update_position(Vec3<T>{static_cast<T>(0.1), T{0}, T{0}});
                REQUIRE(nav.last_status() == UpdateStatus::ok);
                const InsState<T> before = nav.state();
                const auto        P = nav.filter().covariance();

                ImuSample<T> imu = level;
                T            step = dt;
                if (entry < 3) {
                    imu.gyro[entry] = bad;
                } else if (entry < 6) {
                    imu.accel[entry - 3] = bad;
                } else {
                    step = bad;
                }
                nav.predict(imu, step);
                CHECK(nav.last_status() == UpdateStatus::refused);
                CHECK(bits_of(nav.state().q.w()) == bits_of(before.q.w()));
                CHECK(bits_of(mechanize_step(before, imu, step, NavFrame::ENU).q.w()) == bits_of(before.q.w()));
                for (size_t i = 0; i < 3; ++i) {
                    CHECK(bits_of(nav.state().v[i]) == bits_of(before.v[i]));
                    CHECK(bits_of(nav.state().p[i]) == bits_of(before.p[i]));
                    CHECK(bits_of(mechanize_step(before, imu, step, NavFrame::ENU).v[i]) == bits_of(before.v[i]));
                }
                for (size_t i = 0; i < kInsErrorDim; ++i) {
                    CHECK(bits_of(nav.filter().covariance()(i, i)) == bits_of(P(i, i)));
                }

                nav.predict(level, dt);
                nav.update_position(Vec3<T>{});
                CHECK(nav.last_status() == UpdateStatus::ok);
                CHECK(damp::isfinite(nav.state().p[0]));
            }
        }
    }

    TEST_CASE_TEMPLATE("an orientation filter and InsNavigator refuse a negative dt, hold, and take dt = 0 (#494)", T, float, double) {
        const T       dt = static_cast<T>(0.01);
        const Vec3<T> accel{T{0}, T{1}, static_cast<T>(9.7)};
        const Vec3<T> gyro{static_cast<T>(0.3), static_cast<T>(-0.2), static_cast<T>(0.1)};
        const Vec3<T> mag{T{0}, T{1}, T{0}};

        const auto holds = [&](const doctest::String& name, auto f, auto step) {
            CAPTURE(name);
            for (int k = 0; k < 10; ++k) {
                step(f, dt);
            }
            REQUIRE(f.last_status() == UpdateStatus::ok);
            const Quaternion<T> before = f.orientation();
            step(f, -dt);
            CHECK(f.last_status() == UpdateStatus::refused);
            CHECK(bits_of(f.orientation().w()) == bits_of(before.w()));
            CHECK(bits_of(f.orientation().x()) == bits_of(before.x()));
            CHECK(bits_of(f.orientation().y()) == bits_of(before.y()));
            CHECK(bits_of(f.orientation().z()) == bits_of(before.z()));
            step(f, T{0});
            CHECK(f.last_status() == UpdateStatus::ok);
        };
        const auto imu = [&](auto& f, T h) { step_imu(f, accel, gyro, h); };
        const auto marg = [&](auto& f, T h) { step_marg(f, accel, gyro, mag, h); };

        const design::AttitudeNoise<T> noise{.gyro_density = static_cast<T>(0.003), .gyro_bias_walk = static_cast<T>(1e-4), .accel_std = static_cast<T>(0.3), .mag_std = static_cast<T>(0.05)};
        holds("complementary", ComplementaryFilter<T>{design::complementary({.tau = 0.5}, kEnu)}, imu);
        holds("Madgwick", MadgwickFilter<T>{design::madgwick({.beta = 0.1}, kEnu)}, marg);
        holds("Madgwick, IMU", MadgwickFilter<T>{design::madgwick({.beta = 0.1}, kEnu)}, imu);
        holds("Mahony", MahonyFilter<T>{design::mahony({.Kp = 2.0, .Ki = 0.1}, kEnu)}, marg);
        holds("Mahony, IMU", MahonyFilter<T>{design::mahony({.Kp = 2.0, .Ki = 0.1}, kEnu)}, imu);
        holds("ESKF, IMU", ESKFOrientationFilter<T, 3>{design::eskf_imu(noise)}, imu);
        holds("ESKF, MARG", ESKFOrientationFilter<T, 6>{design::eskf_marg(noise)}, marg);

        ComplementaryFilter<T, T> scalar{design::complementary({.tau = 0.5}, design::ScalarEstimate{})};
        scalar.step(T{1}, T{0}, dt);
        scalar.step(T{2}, T{1}, -dt);
        CHECK(scalar.last_status() == UpdateStatus::refused);
        CHECK(bits_of(scalar.value()) == bits_of(T{1}));

        InsNavigator<T> nav{damp::as<T>(design::ins_eskf({.gyro_density = 1e-3, .accel_density = 1e-2})), NavFrame::ENU};
        nav.predict({.gyro = gyro, .accel = accel}, dt);
        REQUIRE(nav.last_status() == UpdateStatus::ok);
        const InsState<T> before = nav.state();
        const T           p00 = nav.filter().covariance()(0, 0);
        nav.predict({.gyro = gyro, .accel = accel}, -dt);
        CHECK(nav.last_status() == UpdateStatus::refused);
        CHECK(bits_of(nav.state().v[1]) == bits_of(before.v[1]));
        CHECK(bits_of(nav.filter().covariance()(0, 0)) == bits_of(p00));

        InsNavigator<T> no_design{};
        no_design.predict({.gyro = gyro, .accel = accel}, dt);
        CHECK(no_design.last_status() == UpdateStatus::refused);
    }

    TEST_CASE_TEMPLATE("the encoder tracker, the error-state filter and the quadrature generators refuse a period that is not finite or is negative, and take 0 (#494)", T, float, double) {
        const T Ts = static_cast<T>(1e-3);
        for (const T bad : {-Ts, runtime_nan<T>(), runtime_inf<T>(), -runtime_inf<T>()}) {
            EncoderTracker<T> tracker{design::encoder_tracker({.natural_frequency = 100.0}, 1e-3)};
            for (int k = 0; k < 200; ++k) {
                tracker.predict(Ts);
                tracker.update(SplitReal<T>{static_cast<T>(2 * k)}, Ts);
            }
            REQUIRE(tracker.last_status() == UpdateStatus::ok);
            const T w = tracker.omega();
            const T position = tracker.position().value();
            tracker.predict(bad); // a NaN used to stay in the estimate, the next update reporting ok
            CHECK(tracker.last_status() == UpdateStatus::refused);
            CHECK(bits_of(tracker.position().value()) == bits_of(position));
            tracker.update(SplitReal<T>{T{400}}, bad);
            CHECK(tracker.last_status() == UpdateStatus::refused);
            CHECK(bits_of(tracker.omega()) == bits_of(w));
            tracker.update(SplitReal<T>{T{400}}, T{0}); // the reading is the position; over no time it corrects nothing
            CHECK(tracker.last_status() == UpdateStatus::ok);
            CHECK(tracker.position().value() == T{400});
            CHECK(bits_of(tracker.omega()) == bits_of(w));
            tracker.predict(Ts);
            tracker.update(SplitReal<T>{T{402}}, Ts);
            CHECK(damp::isfinite(tracker.omega()));

            ErrorStateKalmanFilter<2, T> eskf{{}};
            const auto                   doubling = [](T) { return Matrix<2, 2, T>::identity() * T{2}; };
            eskf.predict(doubling, bad);
            CHECK(eskf.last_status() == UpdateStatus::refused);
            CHECK(eskf.covariance()(0, 0) == T{1});
            eskf.update_innovation(ColVec<1, T>{T{1}}, Matrix<1, 2, T>{{T{1}, T{0}}}, Matrix<1, 1, T>{{T{1}}});
            CHECK(eskf.last_status() == UpdateStatus::ok);

            SOGI<T>    sogi{};
            MSTOGI<T>  mstogi{};
            const auto holds = [&](auto& f) {
                static_cast<void>(f.step(T{1}, {.frequency = T{50}}, Ts));
                const auto before = f.step(T{1}, {.frequency = T{50}}, T{0});
                CHECK(f.last_status() == UpdateStatus::ok);
                const auto held = f.step(T{1}, {.frequency = T{50}}, bad);
                CHECK(f.last_status() == UpdateStatus::refused);
                CHECK(bits_of(held.first) == bits_of(before.first));
                CHECK(static_cast<double>(held.second) == doctest::Approx(static_cast<double>(before.second)));
                if (!damp::isfinite(bad)) {
                    static_cast<void>(f.step(bad, {.frequency = T{50}}, Ts));
                    CHECK(f.last_status() == UpdateStatus::refused);
                    static_cast<void>(f.step(T{1}, {.frequency = bad}, Ts));
                    CHECK(f.last_status() == UpdateStatus::refused);
                }
                CHECK(damp::isfinite(f.step(T{1}, {.frequency = T{50}}, Ts).first));
            };
            holds(sogi);
            holds(mstogi);
        }
        EncoderTracker<T> none{};
        none.predict(Ts);
        CHECK(none.last_status() == UpdateStatus::refused);
    }

    TEST_CASE_TEMPLATE("RLS, parameter-estimator and relay-autotune configs refuse a non-finite entry", T, float, double) {
        for (const T bad : non_finite<T>()) {
            const T ts = static_cast<T>(0.01);
            CHECK(design::rls<1>({.memory = bad}, ts).status == DesignStatus::invalid_parameter);
            CHECK(design::rls<1>({.memory = T{1}, .p0 = bad}, ts).status == DesignStatus::invalid_parameter);
            CHECK(design::rls<1>({.memory = T{1}}, bad).status == DesignStatus::invalid_sample_time);

            CHECK(design::first_order_plant_estimator({.memory = T{1}}, bad).status == DesignStatus::invalid_sample_time);
            for (T design::FirstOrderPlantEstimatorSpec<T>::* field :
                 {&design::FirstOrderPlantEstimatorSpec<T>::memory, &design::FirstOrderPlantEstimatorSpec<T>::p0, &design::FirstOrderPlantEstimatorSpec<T>::confidence_scale}) {
                design::FirstOrderPlantEstimatorSpec<T> cfg{.memory = T{1}};
                REQUIRE(design::first_order_plant_estimator(cfg, ts).success);
                cfg.*field = bad;
                CHECK(design::first_order_plant_estimator(cfg, ts).status == DesignStatus::invalid_parameter);
            }

            const T relay_ts = static_cast<T>(0.01);
            REQUIRE(design::relay_test<T>({.amplitude = T{1}}, relay_ts).success);
            CHECK_FALSE(design::relay_test<T>({.amplitude = bad}, relay_ts).success);
            CHECK_FALSE(design::relay_test<T>({.amplitude = T{1}, .amplitude_neg = bad}, relay_ts).success);
            CHECK_FALSE(design::relay_test<T>({.amplitude = T{1}, .hysteresis = bad}, relay_ts).success);
            CHECK_FALSE(design::relay_test<T>({.amplitude = T{1}}, relay_ts, design::OperatingPoint{.x = {}, .u = {bad}}).success);
            CHECK_FALSE(design::relay_test<T>({.amplitude = T{1}}, relay_ts, design::LimitCycle<T>{.period_tolerance = bad}).success);
            CHECK_FALSE(design::relay_test<T>({.amplitude = T{1}}, relay_ts, design::Timeout<T>{.seconds = bad}).success);
            CHECK_FALSE(design::relay_test<T>({.amplitude = T{1}}, relay_ts, design::ActuatorLimits<1, T>{.upper = {runtime_nan<T>()}}).success);

            auto relay = design::relay_test<T>({.amplitude = T{1}}, relay_ts);
            REQUIRE(relay.success);
            relay.Ts = bad;
            CHECK(RelayAutotuner<T>{relay}.status() == RelayAutotuneStatus::Failed);
        }
    }

    TEST_CASE_TEMPLATE("RLS skips a reading whose regressor is NaN and keeps its estimate", T, float, double) {
        RLS<1, T> rls(design::rls<1>(design::RLSGains<T>{}, static_cast<T>(0.01)));
        rls.update(ColVec<1, T>{T{1}}, T{2});
        REQUIRE(rls.last_status() == UpdateStatus::ok);
        const T theta = rls.state().theta[0];
        const T p = rls.state().covariance(0, 0);
        rls.update(ColVec<1, T>{runtime_nan<T>()}, T{2});
        CHECK(rls.last_status() == UpdateStatus::refused);
        CHECK(bits_of(rls.state().theta[0]) == bits_of(theta));
        CHECK(bits_of(rls.state().covariance(0, 0)) == bits_of(p));
    }

    TEST_CASE_TEMPLATE("state-variable filter, PRBS and UKF weights refuse a non-finite parameter", T, float, double) {
        for (const T bad : non_finite<T>()) {
            CHECK_FALSE(design::state_variable_filter({.corner = bad}, static_cast<T>(0.01)).success);
            CHECK_FALSE(design::state_variable_filter({.corner = T{10}}, bad).success);

            const design::PRBSSpec<T> cfg{.amplitude = T{1}, .lfsr_order = 5, .clock_period = static_cast<T>(0.1), .seed = 0x1u};
            auto                      prbs = design::prbs(cfg, static_cast<T>(0.1));
            REQUIRE(prbs.success);
            prbs.Ts = bad;
            PRBS<T> seq{prbs};
            for (int k = 0; k < 4; ++k) {
                CHECK(seq.step() == T{0});
            }
        }
        // κ = NaN makes λ = α²(n + κ) − n NaN: the weights fall back to the plain unscented transform.
        UnscentedParams<T> p{};
        p.kappa = runtime_nan<T>();
        struct Still {
            ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return x; }
        };
        struct First {
            ColVec<1, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return ColVec<1, T>{x[0]}; }
        };
        UnscentedKalmanFilter<Still> ukf{Still{}, static_cast<T>(0.01), {.Q = Matrix<2, 2, T>::identity()}, ColVec<2, T>{T{1}, T{2}}, Matrix<2, 2, T>::identity(), p};
        ukf.predict({});
        CHECK(ukf.valid());
        ukf.update(First{}, ColVec<1, T>{static_cast<T>(1.5)}, static_cast<T>(0.1));
        CHECK(ukf.last_status() == UpdateStatus::ok);
        CHECK(damp::isfinite(ukf.state()[0]));
        CHECK(damp::isfinite(ukf.state()[1]));
    }

    TEST_CASE_TEMPLATE("sample-time matching and polynomial stability refuse NaN", T, float, double) {
        const T nan = runtime_nan<T>();
        CHECK_FALSE(detail::same_sample_time(nan, nan));
        CHECK_FALSE(detail::same_sample_time(nan, static_cast<T>(0.1)));
        CHECK_FALSE(detail::same_sample_time(runtime_inf<T>(), runtime_inf<T>()));
        CHECK(detail::same_sample_time(static_cast<T>(0.1), static_cast<T>(0.1)));
        CHECK_FALSE(::damp::detail::schur_stable(damp::array<T, 2>{nan, static_cast<T>(0.5)}));
        CHECK(::damp::detail::schur_stable(damp::array<T, 2>{T{1}, static_cast<T>(0.5)}));
    }

    TEST_CASE_TEMPLATE("designs for a continuous plant refuse a plant whose Ts is NaN", T, float, double) {
        // x86 under -ffast-math reads NaN == 0 as true: a test sys.Ts != 0 took a NaN for continuous.
        StateSpace<2, 1, 1, T> plant{.A = {{T{0}, T{1}}, {T{-2}, T{-3}}}, .B = {{T{0}}, {T{1}}}, .C = {{T{1}, T{0}}}};
        const T                ts{static_cast<T>(0.01)};
        REQUIRE(design::pid(plant, ts, design::LoopShape<T>{.crossover = T{2}}).success);
        REQUIRE(design::kalman(plant, ts, design::KalmanNoise{.Q = Matrix<2, 2, T>::identity(), .R = static_cast<T>(0.01)}).success);
        REQUIRE(design::state_feedback(plant, ts, design::LQRCost{.Q = Matrix<2, 2, T>::identity(), .R = {T{1}}}).success);
        plant.Ts = runtime_nan<T>();
        CHECK(design::pid(plant, ts, design::LoopShape<T>{.crossover = T{2}}).status == DesignStatus::invalid_sample_time);
        CHECK(design::pid(plant, ts, design::PolePlacement<T>{.omega = T{2}}).status == DesignStatus::invalid_sample_time);
        CHECK(design::kalman(plant, ts, design::KalmanNoise{.Q = Matrix<2, 2, T>::identity(), .R = static_cast<T>(0.01)}).status == DesignStatus::invalid_sample_time);
        CHECK(design::state_feedback(plant, ts, design::LQRCost{.Q = Matrix<2, 2, T>::identity(), .R = {T{1}}}).status == DesignStatus::invalid_sample_time);
        CHECK_FALSE(discretize(plant, ts, design::InputDelay{static_cast<T>(0.005)}).success);
    }

    TEST_CASE_TEMPLATE("ESC for MPPT refuses a NaN low-pass corner instead of taking the default", T, float, double) {
        design::ESCSpec<T> spec{.dither_amplitude = static_cast<T>(0.1), .dither_omega = T{314}, .gain = T{20}};
        REQUIRE(design::esc_mppt(spec, static_cast<T>(1e-3)).success);
        spec.lp_omega = runtime_nan<T>();
        CHECK(design::esc_mppt(spec, static_cast<T>(1e-3)).status == DesignStatus::invalid_parameter);
        spec.lp_omega = T{0};
        CHECK(design::esc(spec, runtime_nan<T>()).status == DesignStatus::invalid_sample_time);
        CHECK(design::esc(spec, static_cast<T>(1e-3), design::ActuatorLimits<1, T>{.lower = {runtime_nan<T>()}, .upper = {T{1}}}).status == DesignStatus::invalid_parameter);
    }

    TEST_CASE_TEMPLATE("toolbox blocks hold or fall back on a non-finite parameter", T, float, double) {
        const Thermistor<T> ntc{design::thermistor_beta(T{10000}, static_cast<T>(298.15), T{3950})};
        for (const T bad : non_finite<T>()) {
            CHECK(scaled_deadband(static_cast<T>(0.5), bad) == T{0});

            SlewLimiter<T> slew{T{1}};
            (void)slew(T{0}, static_cast<T>(0.1));
            CHECK(slew(T{5}, bad) == T{0}); // held

            CHECK(ntc.kelvin(bad) == numeric_limits<T>::max()); // reads hottest, so protection trips

            Periodic<T> tick{bad};
            for (int k = 0; k < 4; ++k) {
                CHECK_FALSE(tick(T{1}));
            }

            CHECK(smooth_sign(static_cast<T>(0.3), bad) == T{1}); // the plain sign
            CHECK_FALSE(trajectory::TrajectoryLimits<T>{.max_velocity = bad, .max_acceleration = T{1}, .max_deceleration = T{1}}.valid());
            CHECK_FALSE(trajectory::TrajectoryLimits<T>{.max_velocity = T{1}, .max_acceleration = T{1}, .max_deceleration = T{1}, .max_jerk = bad}.valid_jerk_limited());
            CHECK(wrap(T{1}, T{0}, bad) == T{0});
        }
        CHECK(smooth_sign(static_cast<T>(-0.3), numeric_limits<T>::denorm_min()) == T{-1}); // a band too narrow to invert: the plain sign
        CHECK(trajectory::TrajectoryLimits<T>{.max_velocity = T{1}, .max_acceleration = T{1}, .max_deceleration = T{1}, .max_jerk = T{1}}.valid_jerk_limited());
        CHECK(scaled_deadband(T{1}, static_cast<T>(0.5)) == doctest::Approx(1.0));
        CHECK(ntc.kelvin(T{10000}) == doctest::Approx(298.15));
    }

    TEST_CASE_TEMPLATE("encoder gate with a non-finite tolerance is off", T, float, double) {
        for (const T bad : non_finite<T>()) {
            EncoderGate<T> gate{{.tolerance = bad, .resync_count = 1}};
            REQUIRE(gate.check(SplitReal<T>{0, T{0}}, T{0}, static_cast<T>(1e-3)) == EncoderVerdict::Resync);
            for (int k = 1; k < 4; ++k) {
                // A jump of 100 counts at rest: a finite tolerance drops it, an unusable one is no window.
                CHECK(gate.check(SplitReal<T>{100 * k, T{0}}, T{0}, static_cast<T>(1e-3)) == EncoderVerdict::Accepted);
            }
        }
    }

    TEST_CASE_TEMPLATE("modulation parks mid-rail on a non-finite bus voltage or command", T, float, double) {
        for (const T bad : non_finite<T>()) {
            const auto duties = motor::modulation_duty_cycles<T>(AlphaBeta<T>{T{1}, T{0}}, bad);
            CHECK(duties.is_clipped);
            CHECK(duties.duties[0] == static_cast<T>(0.5));
            CHECK(motor::modulation_index<T>(AlphaBeta<T>{T{1}, T{0}}, bad) == T{0});
        }
        const T    nan = runtime_nan<T>();
        const auto six = motor::six_step_duty_cycles<T>(AlphaBeta<T>{nan, T{0}});
        CHECK(six.is_clipped);
        CHECK(six.duties[1] == static_cast<T>(0.5));
        CHECK(motor::thipwm_zero_sequence<T>(AlphaBeta<T>{nan, T{0}}) == T{0});
    }

    TEST_CASE_TEMPLATE("SPM envelope helpers return no current for a non-finite parameter or speed", T, float, double) {
        const T we{T{100}};
        const T v{T{24}};
        const T i_max{T{10}};
        const T lq{static_cast<T>(1e-3)};
        const T r{static_cast<T>(0.1)};
        const T psi{static_cast<T>(0.01)};
        REQUIRE(motor::spm::max_iq(we, v, i_max, lq, r, psi) > T{0});
        for (const T bad : non_finite<T>()) {
            CHECK(motor::spm::max_iq(bad, v, i_max, lq, r, psi) == T{0});
            CHECK(motor::spm::max_iq(we, bad, i_max, lq, r, psi) == T{0});
            CHECK(motor::spm::max_iq(we, v, bad, lq, r, psi) == T{0});
            CHECK(motor::spm::max_iq(we, v, i_max, bad, r, psi) == T{0});
            CHECK(motor::spm::max_iq(we, v, i_max, lq, r, bad) == T{0});
            CHECK(motor::spm::max_torque_at_speed(T{10}, v, i_max, lq, r, psi, bad).iq == T{0});
        }
    }

    TEST_CASE_TEMPLATE("host helpers refuse a non-finite step, tolerance or span", T, float, double) {
        for (const T bad : non_finite<T>()) {
            CHECK(analysis::arange(T{0}, T{1}, bad).empty()); // terminates: the loop's end test never sees NaN
            CHECK(analysis::arange(T{0}, bad, static_cast<T>(0.25)).empty());
            CHECK(analysis::arange(bad, T{1}, static_cast<T>(0.25)).empty());
            CHECK(analysis::geomspace(bad, T{10}, 5).empty());
            CHECK(analysis::geomspace(T{1}, bad, 5).empty());

            const StateSpace<1, 1, 1, T> sys{.A = {{T{-1}}}, .B = {{T{1}}}, .C = {{T{1}}}};
            CHECK_FALSE(analysis::norm_hinf(sys, bad).success);
            CHECK_FALSE(analysis::detail::discretize_on_grid(sys, std::vector<T>{T{0}, bad}).has_value());
            CHECK_FALSE(analysis::detail::discretize_on_grid(sys, std::vector<T>{T{0}, static_cast<T>(0.1), bad}).has_value());

            CHECK(sim::quantize(static_cast<T>(0.3), bad, T{-1}, T{1}) == static_cast<T>(0.3));
            CHECK(sim::detail::step_count(T{0}, T{1}, bad) == 0);
            const auto zoh = sim::CachedZoh<1, 1, T>::from(sys.A, sys.B, bad);
            CHECK_FALSE(zoh.success);
            CHECK(zoh.Ad(0, 0) == T{1}); // identity: the state holds
            CHECK(zoh.Bd(0, 0) == T{0});

            //! A plant the exponential refuses gave NaN maps from a quiet_NaN() constant, which clang
            //! makes poison under -ffinite-math-only. Now the maps hold the state and success says why.
            const StateSpace<1, 1, 1, T> nan_plant{.A = {{bad}}, .B = {{T{1}}}, .C = {{T{1}}}};
            const auto                   failed = sim::CachedZoh<1, 1, T>::from(nan_plant, static_cast<T>(0.1));
            CHECK_FALSE(failed.success);
            CHECK(failed.Ad(0, 0) == T{1});
            CHECK(failed.Bd(0, 0) == T{0});
            const auto run = sim::simulate_cached_zoh(nan_plant, ColVec<1, T>{T{1}}, ColVec<1, T>{T{1}}, static_cast<T>(0.1), 10);
            CHECK_FALSE(run.success);
            CHECK(run.t.size() == 1);
            CHECK_FALSE(sim::simulate_cached_zoh(sys, ColVec<1, T>{T{1}}, ColVec<1, T>{T{1}}, {T{0}, T{1}}, bad).success);
            CHECK_FALSE(sim::simulate_cached_zoh_multirate(nan_plant, ColVec<1, T>{T{1}}, {ColVec<1, T>{T{1}}}, static_cast<T>(0.1), 2).success);
        }
        CHECK(sim::CachedZoh<1, 1, T>::from(StateSpace<1, 1, 1, T>{.A = {{T{-1}}}, .B = {{T{1}}}, .C = {{T{1}}}}, static_cast<T>(0.1)).success);
        CHECK(analysis::arange(T{0}, T{1}, static_cast<T>(0.25)).size() == 4);
        CHECK(sim::detail::step_count(T{0}, T{1}, static_cast<T>(0.25)) == 4);
    }

    TEST_CASE_TEMPLATE("parameters that had no guard are refused when not finite", T, float, double) {
        const T ts{static_cast<T>(1e-4)};
        auto    smith = design::smith_predictor(design::FOPDT<T>{.K = T{2}, .tau = T{1}}, static_cast<T>(0.01), design::InputDelay<8, T>{static_cast<T>(0.02)});
        REQUIRE(smith.success);
        for (const T bad : non_finite<T>()) {
            CHECK_FALSE(design::sogi_fll({.frequency = T{50}, .fll_gain = bad}, ts).success);
            CHECK_FALSE(design::exact_differentiator({.second_derivative = T{10}, .lambda0 = bad}, static_cast<T>(0.01)).success);
            CHECK_FALSE(design::exact_differentiator({.second_derivative = T{10}, .lambda1 = bad}, static_cast<T>(0.01)).success);
            auto by_hand = smith;
            by_hand.a = bad;
            CHECK_FALSE(SmithPredictor<8, T>(PIController<T>{smith.pid}, by_hand).valid());

            CHECK_FALSE(design::relay_test<T>({.amplitude = T{1}}, static_cast<T>(0.01), design::OperatingPoint{.x = {}, .u = {}, .y = {bad}}).success);
            CHECK_FALSE(design::encoder_tracker<T>({.natural_frequency = bad}, ts).success);
            CHECK_FALSE(design::encoder_tracker<T>({.natural_frequency = T{10}}, ts, design::InitialEstimate<2, T>{{bad, T{0}}}).success);

            CHECK(design::rls<1>({.memory = T{1}}, ts, design::ParameterLimits<1, T>{.lower = {T{0}}, .upper = {bad}}).status == DesignStatus::invalid_parameter);
            RLS<1, T>               rls{design::rls<1>({.memory = T{1}}, ts)};
            design::RLSLimits<1, T> lim{};
            lim.parameters.upper(0) = bad;
            CHECK_FALSE(rls.set_limits(lim));
            CHECK_FALSE(rls.set_gains({.memory = bad, .p0 = T{1}}));

            // Every gain a PID runtime reads, in a result built by hand past design::pid's check; a
            // NaN Kd must not read as no derivative.
            design::PIDResult<T> g{.Ts = ts};
            design::detail::set_status(g, DesignStatus::ok);
            g.gains.Kp = bad;
            CHECK_FALSE(PIDController<T, PIDMode::PID>{g}.valid());
            CHECK_FALSE(PIDController<T, PIDMode::PI>{g}.valid());
            CHECK_FALSE(PIDController<T, PIDMode::PD>{g}.valid());
            CHECK_FALSE(PIDController<T, PIDMode::P>{g}.valid());
            design::PIDResult<T> kd = g;
            kd.gains.Kp = T{1};
            kd.gains.Kd = bad;
            CHECK_FALSE(PIDController<T, PIDMode::PI>{kd}.valid());
            CHECK_FALSE(PIDController<T, PIDMode::P>{kd}.valid());
            design::PIDResult<T> tt = g;
            tt.gains.Kp = T{1};
            tt.gains.tracking_time = bad;
            CHECK_FALSE(PIDController<T, PIDMode::PI>{tt}.valid());
            design::PIDResult<T> bad_ts = g;
            bad_ts.gains.Kp = T{1};
            bad_ts.Ts = bad;
            CHECK_FALSE(PIDController<T, PIDMode::P>{bad_ts}.valid());
        }
        CHECK(design::sogi_fll({.frequency = T{50}, .fll_gain = T{0}}, ts).success); // Γ = 0: a fixed frequency
        CHECK(SmithPredictor<8, T>(PIController<T>{smith.pid}, smith).valid());
        design::PIDResult<T> p{.Ts = ts};
        design::detail::set_status(p, DesignStatus::ok);
        p.gains.Kp = T{1};
        CHECK(PIDController<T, PIDMode::P>{p}.valid());
    }

    TEST_CASE_TEMPLATE("linearize and trim refuse a non-finite point, target, ẋ or step", T, float, double) {
        const auto f = [](const ColVec<2, T>& x, const ColVec<1, T>& u) { return ColVec{x(1), (T{10} * damp::sin(x(0))) + u(0)}; };
        const auto h = [](const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) { return ColVec{x(0)}; };
        REQUIRE(design::linearize(f, h).success);
        REQUIRE(design::trim(f, design::OperatingPoint{.x = {T{0}, T{0}}}, design::FixedStates{0}).success);
        REQUIRE(design::trim(f, h, design::OperatingPoint{.x = {}, .u = {}, .y = {T{0}}}).success);
        for (const T bad : non_finite<T>()) {
            CHECK(design::linearize(f, h, design::OperatingPoint{.x = {bad, T{0}}}).status == DesignStatus::invalid_parameter);
            CHECK(design::linearize(f, h, design::OperatingPoint{.x = {}, .u = {bad}}).status == DesignStatus::invalid_parameter);
            CHECK(design::linearize(f, design::JacobianStep{bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::trim(f, design::OperatingPoint{.x = {bad, T{0}}}, design::FixedStates{0}).status == DesignStatus::invalid_parameter); // a value held
            CHECK(design::trim(f, design::OperatingPoint{.x = {T{0}, bad}}, design::FixedStates{0}).status == DesignStatus::invalid_parameter); // a guess
            CHECK(design::trim(f, design::OperatingPoint{.x = {}, .u = {bad}}, design::FixedStates{0}).status == DesignStatus::invalid_parameter);
            CHECK(design::trim(f, h, design::OperatingPoint{.x = {}, .u = {}, .y = {bad}}).status == DesignStatus::invalid_parameter); // a target
            CHECK(design::trim(f, design::FixedStates{0}, design::StateDerivative{T{0}, bad}).status == DesignStatus::invalid_parameter);
            CHECK(design::trim(f, design::FixedStates{0}, design::JacobianStep{bad}).status == DesignStatus::invalid_parameter);
            // A RestTolerance entry that is not finite (#399), in either field, the drift's or an output's, held or not
            CHECK(design::linearize(f, design::RestTolerance{.drift = {T{0}, bad}}).status == DesignStatus::invalid_parameter);
            CHECK(design::linearize(f, h, design::RestTolerance{.drift = {}, .output = {bad}}).status == DesignStatus::invalid_parameter);
            CHECK(design::trim(f, design::FixedStates{0}, design::RestTolerance{.drift = {bad, T{0}}}).status == DesignStatus::invalid_parameter);
            CHECK(design::trim(f, h, design::OperatingPoint{.x = {}, .u = {}, .y = {T{0}}}, design::RestTolerance{.drift = {}, .output = {bad}}).status == DesignStatus::invalid_parameter);
            CHECK(design::trim(f, h, design::FixedStates{0}, design::RestTolerance{.drift = {}, .output = {bad}}).status == DesignStatus::invalid_parameter); // an output not held
        }
        // A negative one too
        CHECK(design::linearize(f, design::RestTolerance{.drift = {T{-1}, T{0}}}).status == DesignStatus::invalid_parameter);
        CHECK(design::trim(f, design::FixedStates{0}, design::RestTolerance{.drift = {T{0}, T{-1}}}).status == DesignStatus::invalid_parameter);
        // A result built by hand with a NaN tolerance is not at rest, nor does it read 0: no comparison decides on it
        design::LinearizationResult<1, 1, 1, T, Holds::point> held{};
        held.rest_tolerance.drift(0) = runtime_nan<T>();
        held.rest_tolerance.output(0) = runtime_nan<T>();
        design::detail::set_status(held, DesignStatus::ok);
        CHECK_FALSE(held.at_rest());
        CHECK_FALSE(held.reads_zero());
        held.rest_tolerance.drift(0) = T{0};
        held.rest_tolerance.output(0) = T{0};
        CHECK(held.at_rest()); // zeros at the origin, with no tolerance past the bound
        CHECK(held.reads_zero());
    }

    TEST_CASE_TEMPLATE("PID set_gains and set_limits refuse a bad value at run time and change nothing", T, float, double) {
        //! A gain or a limit that arrives at run time, from a tuning link or a config file.
        const T          Ts = static_cast<T>(0.01);
        PIDController<T> pid{design::pid(design::Parallel<T>{.Kp = T{2}, .Ki = T{4}, .Kd = static_cast<T>(0.1)}, Ts, design::AntiWindup<T>{.tracking_time = static_cast<T>(0.5)}, design::DerivativeFilter<T>{.Tf = static_cast<T>(0.02)}, design::ActuatorLimits<1, T>{.lower = {T{-1}}, .upper = {T{1}}})};
        PIController<T>  pi{design::pid(design::Parallel<T>{.Kp = T{2}, .Ki = T{4}}, Ts)};
        const auto       settle = [&] {
            for (int k = 0; k < 20; ++k) {
                (void)pid.step(T{1}, static_cast<T>(0.01) * static_cast<T>(k));
                (void)pi.step(T{1}, static_cast<T>(0.01) * static_cast<T>(k));
            }
        };
        settle();
        const auto gains = pid.gains();
        const auto limits = pid.limits();
        const T    I = pid.i_term();
        const auto unchanged = [&] {
            const auto g = pid.gains();
            const auto l = pid.limits();
            return bits_of(g.Kp) == bits_of(gains.Kp) && bits_of(g.Ki) == bits_of(gains.Ki) && bits_of(g.Kd) == bits_of(gains.Kd)
                && bits_of(g.Tf) == bits_of(gains.Tf) && bits_of(g.tracking_time) == bits_of(gains.tracking_time)
                && bits_of(g.b) == bits_of(gains.b) && bits_of(g.c) == bits_of(gains.c)
                && bits_of(l.actuator.lower(0)) == bits_of(limits.actuator.lower(0)) && bits_of(l.actuator.upper(0)) == bits_of(limits.actuator.upper(0))
                && bits_of(l.integral.lower(0)) == bits_of(limits.integral.lower(0)) && bits_of(l.integral.upper(0)) == bits_of(limits.integral.upper(0))
                && bits_of(pid.i_term()) == bits_of(I);
        };
        for (const T bad : non_finite<T>()) {
            for (int field = 0; field < 7; ++field) {
                auto     g = gains;
                T* const slots[] = {&g.Kp, &g.Ki, &g.Kd, &g.Tf, &g.tracking_time, &g.b, &g.c};
                *slots[field] = bad;
                CHECK_FALSE(pid.set_gains(g));
                CHECK(unchanged());
            }
            for (int end = 0; end < 4; ++end) {
                auto     l = limits;
                T* const ends[] = {&l.actuator.lower(0), &l.actuator.upper(0), &l.integral.lower(0), &l.integral.upper(0)};
                *ends[end] = bad;
                CHECK_FALSE(pid.set_limits(l));
                CHECK(unchanged());
            }
        }
        auto neg_tf = gains;
        neg_tf.Tf = static_cast<T>(-0.001);
        CHECK_FALSE(pid.set_gains(neg_tf));
        auto neg_tt = gains;
        neg_tt.tracking_time = static_cast<T>(-0.1);
        CHECK_FALSE(pid.set_gains(neg_tt));
        auto inverted = limits;
        inverted.actuator = {.lower = T{1}, .upper = T{-1}};
        CHECK_FALSE(pid.set_limits(inverted));
        CHECK(unchanged());
        auto with_d = pi.gains();
        with_d.Kd = static_cast<T>(0.1); // a PI cannot realize the D term
        const T pi_I = pi.i_term();
        CHECK_FALSE(pi.set_gains(with_d));
        CHECK(pi.gains().Kd == T{0});
        CHECK(pi.i_term() == pi_I);
        //! And the law runs on as it did.
        CHECK(damp::isfinite(pid.step(T{1}, T{0})));
    }

    TEST_CASE_TEMPLATE("disk margins refuse a non-finite skew", T, float, double) {
        const StateSpace<1, 1, 1, T> loop{.A = {{T{-1}}}, .B = {{T{1}}}, .C = {{T{2}}}};
        REQUIRE(analysis::disk_margin(loop).success);
        for (const T bad : non_finite<T>()) {
            const auto dm = analysis::disk_margin(loop, bad);
            CHECK_FALSE(dm.success);
            CHECK(dm.stable); // the loop is stable; only the disk has no size
            const auto mimo = analysis::loop_at_a_time_disk_margin(loop, bad);
            CHECK_FALSE(mimo.success);
            CHECK(mimo.stable);
        }
    }

    TEST_CASE("the adaptive ODE solver refuses options that are not finite") {
        const auto   decay = [](double /*t*/, const ColVec<1>& x) { return ColVec<1>{-x(0, 0)}; };
        sim::DP45<1> dp;
        REQUIRE(sim::AdaptiveStepSolver(dp, sim::AdaptiveOptions<1>{}).solve(decay, ColVec{1.0}, {0.0, 1.0}).success);
        const double nan = runtime_nan<double>();
        const double inf = runtime_inf<double>();
        for (int field = 0; field < 8; ++field) {
            sim::AdaptiveOptions<1> o{};
            switch (field) {
                case 0: o.atol = nan; break;
                case 1: o.rtol = nan; break;
                case 2: o.first_step = nan; break;
                case 3: o.min_step = nan; break;
                case 4: o.max_step = inf; break; // unbounded is max(), the default
                case 5: o.safety = nan; break;
                case 6: o.min_factor = nan; break;
                default: o.max_factor = nan; break;
            }
            INFO("field ", field);
            CHECK_FALSE(sim::AdaptiveStepSolver(dp, o).solve(decay, ColVec{1.0}, {0.0, 1.0}).success);
        }
    }

    TEST_CASE_TEMPLATE("UKF weights fall back to the plain transform on a non-finite alpha or beta", T, float, double) {
        struct Still {
            ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return x; }
        };
        struct First {
            ColVec<1, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return ColVec<1, T>{x[0]}; }
        };
        for (int which = 0; which < 2; ++which) {
            UnscentedParams<T> p{};
            (which == 0 ? p.alpha : p.beta) = runtime_nan<T>();
            UnscentedKalmanFilter<Still> ukf{Still{}, static_cast<T>(0.01), {.Q = Matrix<2, 2, T>::identity()}, ColVec<2, T>{T{1}, T{2}}, Matrix<2, 2, T>::identity(), p};
            ukf.predict({});
            CHECK(ukf.valid());
            ukf.update(First{}, ColVec<1, T>{static_cast<T>(1.5)}, static_cast<T>(0.1));
            CHECK(ukf.last_status() == UpdateStatus::ok);
            CHECK(damp::isfinite(ukf.state()[0]));
            CHECK(damp::isfinite(ukf.covariance()(0, 0)));
        }
    }

    TEST_CASE_TEMPLATE("encoder gate turns a non-finite acceleration limit or stale time off", T, float, double) {
        for (const T bad : non_finite<T>()) {
            EncoderGate<T> gate{{.tolerance = T{4}, .max_accel = bad, .stale_time = bad, .resync_count = 1}};
            REQUIRE(gate.check(SplitReal<T>{0, T{0}}, T{0}, static_cast<T>(1e-3)) == EncoderVerdict::Resync);
            CHECK(gate.check(SplitReal<T>{3, T{0}}, T{0}, T{1}) == EncoderVerdict::Accepted); // a second on: never stale
            CHECK_FALSE(gate.stale());
            CHECK(gate.check(SplitReal<T>{10, T{0}}, T{0}, T{1}) != EncoderVerdict::Accepted); // the window does not widen
        }
    }

    TEST_CASE_TEMPLATE("discrete and event-driven simulations refuse a non-finite step", T, float, double) {
        for (const T bad : non_finite<T>()) {
            const auto run = sim::simulate_discrete_nonlinear(
                [](size_t /*k*/, const ColVec<1, T>& x, const ColVec<1, T>& u) { return ColVec<1, T>{x[0] + u[0]}; },
                [](const ColVec<1, T>& x) { return x; },
                [](const ColVec<1, T>& /*y*/) { return ColVec<1, T>{T{1}}; },
                ColVec<1, T>{},
                bad,
                4
            );
            CHECK_FALSE(run.success);
        }
        // A NaN fine-log step logs the events only; with no finite step the run still ends.
        const StateSpace              integ{.A = Matrix{{0.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
        sim::PiecewiseLTI<1, 1, 1, 1> plant{.modes = {integ}};
        const auto                    schedule = [](double, std::size_t, const auto&, const auto&) { return 1.0; };
        const auto                    on_event = [](double, std::size_t m, const auto& x, const auto&, const auto& u) {
            return sim::HybridEventAction<1, 1>{.mode = m, .u = u, .x = x};
        };
        const sim::EventSimConfig<> events{.log = sim::LogPolicy::EventsOnly};
        const sim::EventSimConfig<> nan_stride{.log = sim::LogPolicy::FixedStride, .h_fine = runtime_nan<double>()};
        const auto                  a = sim::simulate_piecewise_lti(plant, 0, ColVec{0.0}, ColVec{1.0}, {0.0, 1.0}, schedule, on_event, events);
        const auto                  b = sim::simulate_piecewise_lti(plant, 0, ColVec{0.0}, ColVec{1.0}, {0.0, 1.0}, schedule, on_event, nan_stride);
        CHECK(b.t.size() == a.t.size());
    }

    TEST_CASE_TEMPLATE("a StateSpace whose Ts is NaN, infinite or negative has no time domain", T, float, double) {
        StateSpace<1, 1, 1, T> sys{.A = {{T{-1}}}, .B = {{T{1}}}, .C = {{T{1}}}};
        CHECK(sys.is_continuous());
        CHECK_FALSE(sys.is_discrete());
        sys.Ts = static_cast<T>(0.1);
        CHECK(sys.is_discrete());
        CHECK_FALSE(sys.is_continuous());
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>(), -runtime_inf<T>(), static_cast<T>(-0.1)}) {
            sys.Ts = bad;
            CHECK_FALSE(sys.is_discrete());
            CHECK_FALSE(sys.is_continuous());
        }
    }

    TEST_CASE_TEMPLATE("designs and conversions refuse a plant with no time domain", T, float, double) {
        using C = damp::complex<T>;
        StateSpace<2, 1, 1, T>  plant{.A = {{T{0}, T{1}}, {T{-2}, T{-3}}}, .B = {{T{0}}, {T{1}}}, .C = {{T{1}, T{0}}}};
        const damp::array<C, 2> poles{C{T{-4}, T{0}}, C{T{-5}, T{0}}};
        const design::LQRCost   weights{.Q = Matrix<2, 2, T>::identity(), .R = {T{1}}};
        const T                 ts{static_cast<T>(0.01)};
        REQUIRE(design::to_coeffs(plant, ts).success);
        REQUIRE(design::state_feedback(plant, weights).success);
        REQUIRE(design::detail::place(plant, poles).success);
        REQUIRE(design::observer(plant, ts, design::ObserverPoles{C{T{-4}, T{0}}, C{T{-5}, T{0}}}).success);
        REQUIRE(design::balanced_realization(plant).success);
        REQUIRE(design::detail::residualize_states<1>(plant).has_value());
        auto discrete = design::state_feedback(plant, ts, weights);
        REQUIRE(discrete.success);
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>()}) {
            plant.Ts = bad;
            CHECK(design::to_coeffs(plant, ts).status == DesignStatus::invalid_sample_time);
            CHECK(design::state_feedback(plant, weights).status == DesignStatus::invalid_sample_time);
            CHECK(design::detail::place(plant, poles).status == DesignStatus::invalid_sample_time);
            CHECK(design::observer(plant, ts, design::ObserverPoles{C{T{-4}, T{0}}, C{T{-5}, T{0}}}).status == DesignStatus::invalid_sample_time);
            CHECK(design::balanced_realization(plant).status == DesignStatus::invalid_sample_time);
            CHECK_FALSE(design::detail::residualize_states<1>(plant).has_value());
            auto broken = discrete;
            broken.Ts = bad;
            CHECK_FALSE(LQR{broken}.valid());
        }
    }

    TEST_CASE_TEMPLATE("analysis of a model with no time domain gives no result", T, float, double) {
        StateSpace<1, 1, 1, T> sys{.A = {{T{-1}}}, .B = {{T{1}}}, .C = {{T{1}}}};
        const std::vector<T>   w{T{1}, T{10}};
        REQUIRE(analysis::bode(sys, w).points.size() == 2);
        REQUIRE(stability::is_stable(sys));
        for (const T bad : {runtime_nan<T>(), runtime_inf<T>()}) {
            sys.Ts = bad;
            CHECK(analysis::bode(sys, w).points.empty());
            CHECK(analysis::nyquist(sys, w).points.empty());
            CHECK(analysis::sigma(sys, w).points.empty());
            CHECK(analysis::loop_response(sys, w).open_loop.points.empty());
            CHECK(analysis::impedance(sys, w).points.empty());
            CHECK(analysis::impedance_from_admittance(sys, w).points.empty());
            CHECK_FALSE(analysis::dcgain(sys).has_value());
            CHECK_FALSE(analysis::norm_h2(sys).has_value());
            CHECK_FALSE(analysis::norm_hinf(sys).success);
            CHECK_FALSE(analysis::detail::discretize_on_grid(sys, std::vector<T>{T{0}, static_cast<T>(0.1)}).has_value());
            CHECK_FALSE(stability::is_stable(sys));
            CHECK_FALSE(stability::is_stabilizable(sys));
            CHECK(stability::stability_margin(sys) == T{-1});
            CHECK_FALSE(matlab::gram(sys).has_value());
            CHECK_FALSE(sim::simulate_discrete(sys, [](const ColVec<1, T>& /*y*/) { return ColVec<1, T>{}; }, ColVec<1, T>{}, 4).success);
        }
    }

    TEST_CASE_TEMPLATE("An MPC's set_input_target and a biquad's set_gains refuse a non-finite value and change nothing", T, float, double) {
        constexpr StateSpace plant{.A = {{1.0, 0.1}, {0.0, 1.0}}, .B = {{0.005}, {0.1}}, .C = {{1.0, 0.0}}, .Ts = 0.1};
        const auto           res = design::mpc<10, 4>(plant, design::MPCCost<double, double>{.Qy = 1.0, .Rdu = 0.05}, design::TrackedOutputs{});
        REQUIRE(res.success);
        MPC law{damp::as<T>(res)};
        CHECK(law.set_input_target(static_cast<T>(0.25)));
        const auto              coeffs = design::notch({.center = T{50}, .Q = T{5}}, static_cast<T>(1e-3));
        Biquad<T>               section{coeffs};
        Biquad<T>               kept{coeffs};
        BiquadCascade<2, T>     cascade{};
        design::BiquadResult<T> failed{};
        failed.success = false;
        CHECK_FALSE(section.set_gains(failed));
        CHECK(cascade.set_section(1, coeffs));
        CHECK_FALSE(cascade.set_section(2, coeffs)); // past the last section
        for (const T bad : non_finite<T>()) {
            CHECK_FALSE(law.set_input_target(bad));
            CHECK(law.input_target_preview()[0](0) == static_cast<T>(0.25));
            auto c = coeffs;
            c.a2 = bad;
            CHECK_FALSE(section.set_gains(c));
            CHECK_FALSE(cascade.set_section(0, c));
        }
        CHECK(section.step(T{1}) == kept.step(T{1}));
        CHECK(section.set_gains(coeffs));
    }

    TEST_CASE_TEMPLATE("set_limits on the LQ laws and the MPC refuses a non-finite limit and changes nothing", T, float, double) {
        constexpr StateSpace            plant{.A = {{1.0, 0.1}, {0.0, 1.0}}, .B = {{0.005}, {0.1}}, .C = {{1.0, 0.0}}, .Ts = 0.1};
        const auto                      weights = design::LQRCost<2, 1>{.Q = Matrix<2, 2>::identity(), .R = 0.01};
        const auto                      noise = design::KalmanNoise<2, 1>{.Q = Matrix<2, 2>::identity() * 1e-3, .R = Matrix{{1e-4}}};
        const auto                      lqi = design::state_feedback(plant, weights, design::IntegralAction<double>{.Q = 1.0}, design::ActuatorRateLimits<1>{.lower = {-5.0}, .upper = {5.0}}); // 0.5 a tick
        const auto                      lqg_dist = design::state_feedback(StateSpace<2, 1, 1, double, 2, 1>{.A = plant.A, .B = plant.B, .C = plant.C, .Ts = plant.Ts}, weights, noise, design::InputDisturbance{.walk = 1.0});
        design::MPCCost<double, double> mpc_weights{.Qy = 1.0, .Rdu = 0.05}; // named: clang deduces nothing here (llvm/llvm-project#114870)
        const auto                      mpc = design::mpc<10, 4>(plant, mpc_weights, design::ActuatorLimits<1>{.lower = {-1.0}, .upper = {1.0}}, design::ActuatorRateLimits<1>{.lower = {-5.0}, .upper = {5.0}}, design::OutputLimits<1>{.outputs = {0}, .lower = {-2.0}, .upper = {2.0}}, design::TrackedOutputs{});
        const auto                      mpc_dist = design::mpc<10, 4>(StateSpace<2, 1, 1, double, 2, 1>{.A = plant.A, .B = plant.B, .C = plant.C, .Ts = plant.Ts}, mpc_weights, noise, design::InputDisturbance{.walk = 1.0});
        REQUIRE(lqi.success);
        REQUIRE(lqg_dist.success);
        REQUIRE(mpc.success);
        REQUIRE(mpc_dist.success);
        LQI        lq{damp::as<T>(lqi)};
        LQG        of{damp::as<T>(lqg_dist)};
        MPC        law{damp::as<T>(mpc)};
        MPC        of_law{damp::as<T>(mpc_dist)};
        const auto lq_before = lq.limits();
        const auto of_before = of.limits();
        const auto mpc_before = law.limits();
        const auto mpc_dist_before = of_law.limits();
        for (const T bad : non_finite<T>()) {
            for (const T end : {bad, -bad}) {
                auto l = lq_before;
                l.actuator.upper(0) = end;
                CHECK_FALSE(lq.set_limits(l));
                l = lq_before;
                l.actuator.lower(0) = end;
                CHECK_FALSE(lq.set_limits(l));
                l = lq_before;
                l.actuator_rate.lower(0) = end;
                CHECK_FALSE(lq.set_limits(l));
                l = lq_before;
                l.integral.upper(0) = end;
                CHECK_FALSE(lq.set_limits(l));
                l = lq_before;
                l.demand = design::DemandLimit{.state = 1, .outer = {0}, .lower = end, .upper = T{1}};
                CHECK_FALSE(lq.set_limits(l));
                l.demand = design::DemandLimit{.state = 1, .outer = {0}, .lower = T{-1}, .upper = end};
                CHECK_FALSE(lq.set_limits(l));
                //! A demand limit's box went through as<T>(), which reads an infinite end as unbounded, before it was tested: the design took one.
                CHECK(design::state_feedback(plant, weights, design::DemandLimit{.state = 1, .outer = {0}, .lower = -1.0, .upper = static_cast<double>(end)}).status == DesignStatus::invalid_parameter);
                auto o = of_before;
                o.disturbance.lower(0) = end;
                CHECK_FALSE(of.set_limits(o));
                auto m = mpc_before;
                m.actuator.upper(0) = end;
                CHECK_FALSE(law.set_limits(m));
                m = mpc_before;
                m.actuator_rate.lower(0) = end;
                CHECK_FALSE(law.set_limits(m));
                m = mpc_before;
                m.output.upper(0) = end;
                CHECK_FALSE(law.set_limits(m));
                auto om = mpc_dist_before;
                om.disturbance.upper(0) = end;
                CHECK_FALSE(of_law.set_limits(om));
            }
        }
        CHECK(lq.limits().actuator.upper(0) == lq_before.actuator.upper(0));
        CHECK(lq.limits().actuator_rate.lower(0) == T{-5});
        CHECK(lq.limits().integral.upper(0) == lq_before.integral.upper(0));
        CHECK(lq.limits().demand.state == lq_before.demand.state);
        CHECK(of.limits().disturbance.lower(0) == of_before.disturbance.lower(0));
        CHECK(law.limits().actuator.upper(0) == T{1});
        CHECK(law.limits().actuator_rate.lower(0) == T{-5});
        CHECK(law.limits().output.upper(0) == T{2});
        CHECK(of_law.limits().disturbance.upper(0) == mpc_dist_before.disturbance.upper(0));
        static_cast<void>(law.step(ColVec<1, T>{T{1}}, ColVec<2, T>{}));
        CHECK(law.last_qp_status() == QPStatus::Success);
    }
}
