// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Readings that arrive late on the EKF and the UKF (#534): LateReadings against the same filter given
// every reading on time, with a fast sensor in between, on a linear and a nonlinear model. It runs the
// filter's own steps again in the on-time order, linearized where the on-time filter linearizes them, so
// the two agree to rounding on the nonlinear model as well, not only to the size of a linearization error.

#include <cstddef>

#include "damp/backend.hpp"
#include "damp/estimation/detail/sqrt_covariance.hpp"
#include "damp/estimation/ekf.hpp"
#include "damp/estimation/late_readings.hpp"
#include "damp/estimation/ukf.hpp"
#include "damp/estimation/update_status.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/systems/dynamics.hpp"
#include "damp/systems/model_concepts.hpp"

#define DOCTEST_CONFIG_INCLUDE_TYPE_TRAITS
#include "doctest.h"
#include "nonfinite.hpp"
#include "ulps.hpp"

using namespace damp;
using damp::test::runtime_inf;
using damp::test::runtime_nan;
using damp::test::within_ulps;

namespace {

constexpr double kTs = 0.01;

// Every model and sensor gives its Jacobian: a central difference divides the last-bit gap between two filters
// by its step, ∛ε, and they would then agree only to ε^(2/3).

/// A cart, x = [position, speed], stepped as a discrete model: every step is linear.
template<typename T>
struct CartStep {
    static constexpr T                  sample_time() { return static_cast<T>(kTs); }
    constexpr ColVec<2, T>              operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const { return {x[0] + (static_cast<T>(kTs) * x[1]), x[1] + (static_cast<T>(kTs) * u[0])}; }
    constexpr DynamicsJacobian<2, 1, T> jacobian(const ColVec<2, T>& /*x*/, const ColVec<1, T>& /*u*/) const {
        return {.A = {{T{1}, static_cast<T>(kTs)}, {T{0}, T{1}}}, .B = {{T{0}}, {static_cast<T>(kTs)}}};
    }
};

/// A pendulum swinging over tens of degrees: its Jacobian changes from tick to tick.
template<typename T>
struct Pendulum {
    constexpr ColVec<2, T> operator()(const ColVec<2, T>& x, const ColVec<1, T>& u) const {
        return {x[1], (static_cast<T>(-9.81) * damp::sin(x[0])) - (static_cast<T>(0.1) * x[1]) + u[0]};
    }
    constexpr DynamicsJacobian<2, 1, T> jacobian(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const {
        return {.A = {{T{0}, T{1}}, {static_cast<T>(-9.81) * damp::cos(x[0]), static_cast<T>(-0.1)}}, .B = {{T{0}}, {T{1}}}};
    }
};

/// The fast sensor, every tick: the rate.
template<typename T>
struct Rate {
    constexpr ColVec<1, T>                    operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return {x[1]}; }
    constexpr MeasurementJacobian<2, 1, 1, T> jacobian(const ColVec<2, T>& /*x*/, const ColVec<1, T>& /*u*/) const { return {.C = {{T{0}, T{1}}}}; }
};

/// A slow one, late: the position, as the cart's model reads it.
template<typename T>
struct Position {
    constexpr ColVec<1, T>                    operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return {x[0]}; }
    constexpr MeasurementJacobian<2, 1, 1, T> jacobian(const ColVec<2, T>& /*x*/, const ColVec<1, T>& /*u*/) const { return {.C = {{T{1}, T{0}}}}; }
};

/// A slow one, late, and nonlinear: where a camera sees the bob, two entries.
template<typename T>
struct Camera {
    constexpr ColVec<2, T>                    operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return {damp::sin(x[0]), damp::cos(x[0])}; }
    constexpr MeasurementJacobian<2, 1, 2, T> jacobian(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return {.C = {{damp::cos(x[0]), T{0}}, {-damp::sin(x[0]), T{0}}}}; }
};

/// A range to a beacon, which each reading names: an h with a member.
template<typename T>
struct Range {
    T beacon{};

    constexpr ColVec<1, T>                    operator()(const ColVec<2, T>& x, const ColVec<1, T>& /*u*/) const { return {damp::sqrt(T{1} + ((x[0] - beacon) * (x[0] - beacon)))}; }
    constexpr MeasurementJacobian<2, 1, 1, T> jacobian(const ColVec<2, T>& x, const ColVec<1, T>& u) const { return {.C = {{(x[0] - beacon) / (*this)(x, u)[0], T{0}}}}; }
};

template<typename T>
constexpr ColVec<2, T> start() {
    return {static_cast<T>(0.8), T{0}};
}

/// The cart's or the pendulum's filter, an EKF or a UKF.
template<template<typename, typename> class Filter, typename Model, typename T>
constexpr auto make_filter() {
    // A UKF at α = 10⁻³, its default in double, sums differences of the state times 1/(2γ²) = 2.5·10⁵: rounding that much
    // larger, where a build rounds the two filters' copies of one step apart. At α = 0.5 what differs is the replay.
    const Matrix<2, 2, T> P0 = diag(static_cast<T>(0.1), static_cast<T>(0.1));
    const auto            on = [&](const auto&... spread) {
        if constexpr (detail::declares_sample_time<Model>) {
            return Filter<Model, T>{Model{}, {.Q = diag(static_cast<T>(1e-6), static_cast<T>(1e-3))}, design::InitialEstimate{start<T>()}, design::InitialCovariance{.P0 = P0}, spread...};
        } else {
            return Filter<Model, T>{Model{}, static_cast<T>(kTs), {.Q = diag(static_cast<T>(1e-4), static_cast<T>(0.1))}, design::InitialEstimate{start<T>()}, design::InitialCovariance{.P0 = P0}, spread...};
        }
    };
    if constexpr (damp::is_same_v<Filter<Model, T>, UnscentedKalmanFilter<Model, T>>) {
        return on(design::SigmaPoints{.alpha = 0.5});
    } else {
        return on();
    }
}

/// The age of a reading taken @p predicts predicts ago.
template<typename T>
constexpr T ago(size_t predicts) {
    return static_cast<T>(static_cast<double>(predicts) * kTs);
}

template<typename T>
T handed_over(T v) {
    volatile T held = v;
    return held;
}

/// A repeatable input and noise, −1 to 1.
double wobble(int k) { return static_cast<double>(((k * 7919) % 201) - 100) / 100.0; }

template<typename T>
ColVec<1, T> input(int k) {
    return {handed_over(static_cast<T>(wobble(k / 10)))};
}
template<typename T>
ColVec<1, T> rate_reading(int k) {
    return {handed_over(static_cast<T>((-1.5 * damp::sin(0.03 * k)) + (0.02 * wobble(k + 3))))};
}
template<typename T>
ColVec<1, T> position_reading(int k) {
    return {handed_over(static_cast<T>((0.5 * damp::cos(0.03 * k)) + (0.01 * wobble(k + 5))))};
}
template<typename T>
ColVec<2, T> camera_reading(int k) {
    const double angle = (0.5 * damp::cos(0.03 * k)) + (0.01 * wobble(k + 5));
    return {handed_over(static_cast<T>(damp::sin(angle))), handed_over(static_cast<T>(damp::cos(angle)))};
}

template<typename T>
constexpr T kRateVariance = static_cast<T>(1e-3);
template<typename T>
constexpr Matrix<2, 2, T> kCameraNoise{{static_cast<T>(1e-3), T{0}}, {T{0}, static_cast<T>(1e-3)}};

/// The estimate and the factor of two filters, to rounding: that of one tick, carried and forgotten as the filter's error is.
template<typename A, typename B>
bool agree(const A& a, const B& b, double ulps = 16.0) {
    using T = damp::remove_cvref_t<decltype(a.state()[0])>;
    return within_ulps(a.state(), b.state(), static_cast<T>(ulps), T{1}) && within_ulps(a.covariance_factor(), b.covariance_factor(), static_cast<T>(ulps), T{1});
}

/// Bit for bit: nothing has changed.
template<typename A, typename V, typename S>
bool unchanged(const A& a, const V& x, const S& factor) {
    return a.state() == x && a.covariance_factor() == factor;
}

/// The late filter against one given every reading on time: the slow reading of tick k, k a multiple of 10,
/// arrives `latency` ticks later. From then to the next slow reading the two have seen the same readings.
template<template<typename, typename> class Filter, typename Model, typename Slow, typename T>
void check_against_on_time(const auto& reading, const auto& noise, size_t latency) {
    CAPTURE(latency);
    auto         on_time = make_filter<Filter, Model, T>();
    auto         as_if_now = on_time; // what a filter does without LateReadings: the late reading, on the present estimate
    LateReadings late{on_time, Lookback<8>{}, Rate<T>{}, Slow{}};
    static_assert(damp::is_same_v<typename decltype(late)::T, T>); // the filter's scalar
    double worst_as_if_now = 0.0;

    const int lag = static_cast<int>(latency);
    for (int k = 1; k <= 400; ++k) {
        const bool taken = (k % 10) == 0;
        const bool arrives = k > lag && ((k - lag) % 10) == 0;
        on_time.predict(input<T>(k));
        on_time.update(Rate<T>{}, rate_reading<T>(k), kRateVariance<T>);
        as_if_now.predict(input<T>(k));
        as_if_now.update(Rate<T>{}, rate_reading<T>(k), kRateVariance<T>);
        late.predict(input<T>(k));
        late.update(Rate<T>{}, rate_reading<T>(k), kRateVariance<T>);
        REQUIRE(late.last_status() == UpdateStatus::ok);
        if (taken) {
            on_time.update(Slow{}, reading(k), noise);
        }
        if (arrives) {
            as_if_now.update(Slow{}, reading(k - lag), noise);
            late.update(Slow{}, reading(k - lag), noise, ago<T>(latency));
            REQUIRE(late.last_status() == UpdateStatus::ok);
        }
        if (k > lag && ((k - lag) % 10) < 10 - lag) {
            REQUIRE(agree(late, on_time));
            worst_as_if_now = damp::max(worst_as_if_now, static_cast<double>(damp::abs(as_if_now.state()[0] - on_time.state()[0])));
        }
    }
    CHECK(within_ulps(late.reach(), ago<T>(8), T{8}));
    CHECK((latency == 0 || worst_as_if_now > 0.01));
}

} // namespace

TEST_CASE_TEMPLATE("Late readings: a linear model's filter agrees with one given every reading on time", T, float, double) {
    const auto reading = [](int k) { return position_reading<T>(k); };
    const T    noise = static_cast<T>(1e-3);
    for (const size_t latency : {size_t{0}, size_t{1}, size_t{5}, size_t{8}}) { // 8: the oldest epoch held
        check_against_on_time<ExtendedKalmanFilter, CartStep<T>, Position<T>, T>(reading, noise, latency);
        check_against_on_time<UnscentedKalmanFilter, CartStep<T>, Position<T>, T>(reading, noise, latency);
    }
}

TEST_CASE_TEMPLATE("Late readings: a nonlinear model's filter agrees with one given every reading on time", T, float, double) {
    const auto reading = [](int k) { return camera_reading<T>(k); };
    for (const size_t latency : {size_t{0}, size_t{1}, size_t{5}, size_t{8}}) {
        check_against_on_time<ExtendedKalmanFilter, Pendulum<T>, Camera<T>, T>(reading, kCameraNoise<T>, latency);
        check_against_on_time<UnscentedKalmanFilter, Pendulum<T>, Camera<T>, T>(reading, kCameraNoise<T>, latency);
    }
}

TEST_CASE_TEMPLATE("Late readings: two late sensors out of order, and two readings of one epoch", T, float, double) {
    auto         on_time = make_filter<ExtendedKalmanFilter, Pendulum<T>, T>();
    LateReadings late{on_time, Lookback<10>{}, Rate<T>{}, Camera<T>{}, Range<T>{}, Range<T>{}};
    const auto   range = [](T beacon) { return ColVec{handed_over(damp::sqrt(T{1} + ((static_cast<T>(0.4) - beacon) * (static_cast<T>(0.4) - beacon))))}; };
    const T      near{2};
    const T      far{-3};
    const T      noise = static_cast<T>(1e-3);

    for (int k = 1; k <= 30; ++k) {
        on_time.predict(input<T>(k));
        on_time.update(Rate<T>{}, rate_reading<T>(k), kRateVariance<T>);
        if (k == 25) {
            on_time.update(Camera<T>{}, camera_reading<T>(k), kCameraNoise<T>);
        }
        if (k == 22) {
            on_time.update(Range<T>{near}, range(near), noise);
            on_time.update(Range<T>{far}, range(far), noise);
        }
        late.predict(input<T>(k));
        late.update(Rate<T>{}, rate_reading<T>(k), kRateVariance<T>);
    }
    late.update(Camera<T>{}, camera_reading<T>(25), kCameraNoise<T>, ago<T>(5));
    late.update(Range<T>{near}, range(near), noise, ago<T>(8)); // taken before the camera's, and after it here
    late.update(Range<T>{far}, range(far), noise, ago<T>(8));   // each with its own beacon
    CHECK(late.last_status() == UpdateStatus::ok);
    CHECK(agree(late, on_time));

    // a third range in that period has no place
    const auto x = late.state();
    const auto S = late.covariance_factor();
    late.update(Range<T>{near}, range(near), noise, ago<T>(8));
    CHECK(late.last_status() == UpdateStatus::refused);
    CHECK(unchanged(late, x, S));
    // nor does a second rate now
    late.update(Rate<T>{}, rate_reading<T>(30), kRateVariance<T>);
    CHECK(late.last_status() == UpdateStatus::refused);
    CHECK(unchanged(late, x, S));
}

TEST_CASE_TEMPLATE("Late readings: one too old, not finite, or past its gate changes nothing, then or later", T, float, double) {
    const auto   filter = make_filter<ExtendedKalmanFilter, Pendulum<T>, T>();
    LateReadings late{filter, Lookback<6>{}, Rate<T>{}, Camera<T>{}};
    LateReadings twin = late;
    const auto   tick = [](auto& f, int k) {
        f.predict(input<T>(k));
        f.update(Rate<T>{}, rate_reading<T>(k), kRateVariance<T>);
    };
    const auto refuses = [&late](const ColVec<2, T>& y, const Matrix<2, 2, T>& R, T age) {
        const auto x = late.state();
        const auto S = late.covariance_factor();
        const T    nis = late.nis();
        late.update(Camera<T>{}, y, R, age);
        CHECK(late.last_status() == UpdateStatus::refused);
        CHECK(unchanged(late, x, S));
        CHECK(late.nis() == nis);
    };

    // before any predict there is only now
    CHECK(within_ulps(late.reach(), ago<T>(0), T{8}));
    refuses(camera_reading<T>(0), kCameraNoise<T>, ago<T>(1));
    for (int k = 1; k <= 3; ++k) {
        tick(late, k);
        tick(twin, k);
    }
    CHECK(within_ulps(late.reach(), ago<T>(3), T{8}));
    refuses(camera_reading<T>(0), kCameraNoise<T>, ago<T>(4)); // before the start
    for (int k = 4; k <= 20; ++k) {
        tick(late, k);
        tick(twin, k);
    }
    CHECK(within_ulps(late.reach(), ago<T>(6), T{8}));
    refuses(camera_reading<T>(13), kCameraNoise<T>, ago<T>(7));
    refuses(camera_reading<T>(13), kCameraNoise<T>, -ago<T>(1));
    refuses(camera_reading<T>(20), kCameraNoise<T>, runtime_nan<T>());

    const Matrix<2, 2, T> negative{{T{-1}, T{0}}, {T{0}, T{1}}};
    for (const size_t back : {size_t{0}, size_t{3}, size_t{6}}) {
        refuses({runtime_nan<T>(), T{1}}, kCameraNoise<T>, ago<T>(back));
        refuses({T{0}, runtime_inf<T>()}, kCameraNoise<T>, ago<T>(back));
        refuses(camera_reading<T>(20), negative, ago<T>(back));

        const auto x = late.state();
        const auto S = late.covariance_factor();
        late.update(Camera<T>{}, ColVec{handed_over(T{5}), handed_over(T{5})}, kCameraNoise<T>, ago<T>(back), {.max_nis = T{14}});
        CHECK(late.last_status() == UpdateStatus::rejected);
        CHECK(late.nis() > T{14});
        CHECK(unchanged(late, x, S));
        late.update(Camera<T>{}, camera_reading<T>(17), kCameraNoise<T>, ago<T>(back), {.max_nis = runtime_nan<T>()});
        CHECK(late.last_status() == UpdateStatus::refused);
        CHECK(unchanged(late, x, S));
    }

    // Neither filter shows them on the ticks that follow, nor when a late reading runs the held ones again.
    for (int k = 21; k <= 23; ++k) {
        tick(late, k);
        tick(twin, k);
    }
    late.update(Camera<T>{}, camera_reading<T>(22), kCameraNoise<T>, ago<T>(1), {.max_nis = T{100}});
    twin.update(Camera<T>{}, camera_reading<T>(22), kCameraNoise<T>, ago<T>(1));
    CHECK(late.last_status() == UpdateStatus::ok);
    CHECK(agree(late, twin));
}

TEST_CASE_TEMPLATE("Late readings: a reading its gate rejected is judged again after an earlier one", T, float, double) {
    // An uncertain start: the rate reading is far out for the wrong estimate, and fits once the late camera has corrected it.
    const auto   filter = ExtendedKalmanFilter{Pendulum<T>{}, static_cast<T>(kTs), {.Q = Matrix<2, 2, T>::identity() * static_cast<T>(1e-4)}, design::InitialEstimate{start<T>()}, design::InitialCovariance{.P0 = Matrix<2, 2, T>::identity() * static_cast<T>(0.01)}};
    auto         on_time = filter;
    LateReadings late{filter, Lookback<4>{}, Camera<T>{}, Position<T>{}};
    const ColVec angle{handed_over(static_cast<T>(0.2))};
    const ColVec seen{handed_over(damp::sin(static_cast<T>(0.2))), handed_over(damp::cos(static_cast<T>(0.2)))};
    const T      noise = static_cast<T>(1e-4);

    on_time.predict(input<T>(1));
    on_time.update(Camera<T>{}, seen, kCameraNoise<T>);
    on_time.predict(input<T>(2));
    on_time.update(Position<T>{}, angle, noise, {.max_nis = T{11}});
    REQUIRE(on_time.last_status() == UpdateStatus::ok);

    late.predict(input<T>(1));
    late.predict(input<T>(2));
    late.update(Position<T>{}, angle, noise, {.max_nis = T{11}});
    CHECK(late.last_status() == UpdateStatus::rejected);
    late.update(Camera<T>{}, seen, kCameraNoise<T>, ago<T>(1));
    CHECK(late.last_status() == UpdateStatus::ok);
    CHECK(agree(late, on_time));
}

TEST_CASE_TEMPLATE("Late readings: steps of uneven length are run again over their own dt", T, float, double) {
    auto         on_time = make_filter<UnscentedKalmanFilter, Pendulum<T>, T>();
    LateReadings late{on_time, Lookback<5>{}, Camera<T>{}};
    T            age{0}; // of the reading at k = 37
    for (int k = 1; k <= 40; ++k) {
        const T dt = handed_over(static_cast<T>(kTs * (1.0 + (0.5 * wobble(k)))));
        if (k % 3 == 0) {
            on_time.predict(input<T>(k));
            late.predict(input<T>(k));
        } else {
            on_time.predict(input<T>(k), dt);
            late.predict(input<T>(k), dt);
        }
        age += (k <= 37) ? T{0} : ((k % 3 == 0) ? static_cast<T>(kTs) : dt);
        late.predict(input<T>(k), runtime_nan<T>()); // no predict: nothing to count
        late.predict(input<T>(k), T{0});
        if (k == 37) {
            on_time.update(Camera<T>{}, camera_reading<T>(k), kCameraNoise<T>);
        }
    }
    // An age between two predicts goes to the nearer one, over the steps as they were.
    for (const double off : {0.0, -0.3 * kTs, 0.2 * kTs}) {
        LateReadings near = late;
        near.update(Camera<T>{}, camera_reading<T>(37), kCameraNoise<T>, age + static_cast<T>(off));
        CHECK(near.last_status() == UpdateStatus::ok);
        CHECK(agree(near, on_time));
    }
    LateReadings past = late;
    past.update(Camera<T>{}, camera_reading<T>(37), kCameraNoise<T>, late.reach() + static_cast<T>(0.8 * kTs));
    CHECK(past.last_status() == UpdateStatus::refused);
}

TEST_CASE_TEMPLATE("Late readings: a reset forgets what is held, and a process noise reaches both filters", T, float, double) {
    auto         plain = make_filter<ExtendedKalmanFilter, Pendulum<T>, T>();
    LateReadings late{plain, Lookback<4>{}, Rate<T>{}, Camera<T>{}};
    const auto   disturb = [&late] {
        for (int k = 1; k <= 9; ++k) {
            late.predict(input<T>(k));
            late.update(Rate<T>{}, rate_reading<T>(k), kRateVariance<T>);
        }
    };
    const auto follows = [&late, &plain] {
        CHECK(within_ulps(late.reach(), ago<T>(0), T{8}));
        CHECK(late.last_status() == UpdateStatus::ok);
        CHECK(late.nis() == T{0});
        CHECK(unchanged(late, plain.state(), plain.covariance_factor()));
        for (int k = 1; k <= 7; ++k) {
            plain.predict(input<T>(k));
            late.predict(input<T>(k));
            if (k == 5) {
                plain.update(Camera<T>{}, camera_reading<T>(k), kCameraNoise<T>);
            }
        }
        late.update(Camera<T>{}, camera_reading<T>(5), kCameraNoise<T>, ago<T>(2));
        CHECK(late.last_status() == UpdateStatus::ok);
        CHECK(agree(late, plain));
    };
    const ColVec<2, T>    x0{static_cast<T>(0.3), static_cast<T>(-0.2)};
    const Matrix<2, 2, T> P0 = Matrix<2, 2, T>::identity() * static_cast<T>(0.5);

    disturb();
    late.reset();
    follows();
    disturb();
    REQUIRE(late.reset(x0));
    REQUIRE(plain.reset(x0));
    follows();
    disturb();
    REQUIRE(late.reset(x0, P0));
    REQUIRE(plain.reset(x0, P0));
    follows();

    CHECK_FALSE(late.reset({runtime_nan<T>(), T{0}}));
    CHECK_FALSE(late.reset(x0, P0 * T{-1}));
    CHECK(within_ulps(late.reach(), ago<T>(4), T{8})); // nothing forgotten
    CHECK(agree(late, plain));
    CHECK_FALSE(late.set_process_noise(P0 * T{-1}));

    late.reset();
    plain.reset();
    REQUIRE(late.set_process_noise(P0));
    REQUIRE(plain.set_process_noise(P0));
    follows();
}

TEST_CASE("Late readings: a predict that is not finite stops the filter until a reset") {
    LateReadings late{make_filter<ExtendedKalmanFilter, Pendulum<float>, float>(), Lookback<4>{}, Rate<float>{}};
    late.predict(input<float>(1));
    const ColVec<2, float> x = late.state();
    late.predict(ColVec{runtime_nan<float>()});
    CHECK_FALSE(late.valid());
    CHECK(late.state() == x);
    late.update(Rate<float>{}, rate_reading<float>(1), kRateVariance<float>, ago<float>(1));
    CHECK(late.last_status() == UpdateStatus::refused);
    late.reset();
    CHECK(late.valid());
    late.predict(input<float>(1));
    late.predict(input<float>(2));
    late.update(Rate<float>{}, rate_reading<float>(1), kRateVariance<float>, ago<float>(1));
    CHECK(late.last_status() == UpdateStatus::ok);
}

namespace {

// Lambdas for a model and its sensors, constant-initialized, as the header's example.
constexpr auto   kCart = [](const ColVec<2, float>& x, const ColVec<1, float>& u) { return ColVec{x[1], u[0]}; };
constexpr auto   kWheel = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec{x[1]}; };
constexpr auto   kCamera = [](const ColVec<2, float>& x, const ColVec<1, float>& /*u*/) { return ColVec{x[0]}; };
constexpr Matrix kQc{{0.0F, 0.0F}, {0.0F, 0.1F}};

constinit LateReadings deployed{ExtendedKalmanFilter{kCart, 0.01F, {.Q = kQc}}, Lookback<10>{}, kWheel, kCamera};

/// The same late reading under constant evaluation.
constexpr bool runs_constexpr() {
    LateReadings late{ExtendedKalmanFilter{kCart, 0.01F, {.Q = kQc}}, Lookback<3>{}, kWheel, kCamera};
    for (int k = 0; k < 5; ++k) {
        late.predict(ColVec{1.0F});
        late.update(kWheel, ColVec{0.01F}, 1e-3F);
    }
    const float before = late.state()[0];
    late.update(kCamera, ColVec{0.5F}, 1e-4F, ago<float>(2));
    return late.last_status() == UpdateStatus::ok && late.state()[0] > before + 0.4F;
}
static_assert(runs_constexpr());

using CartFilter = ExtendedKalmanFilter<damp::remove_cvref_t<decltype(kCart)>, float>;
template<size_t N, typename... H>
using LateCart = LateReadings<CartFilter, N, H...>;
using Wheel = damp::remove_cvref_t<decltype(kWheel)>;
static_assert(sizeof(LateCart<10, Wheel>) < sizeof(LateCart<20, Wheel>));
static_assert(sizeof(LateCart<10>) < sizeof(LateCart<10, Wheel>)); // a sensor pays for its own readings
static_assert(LateCart<4, Wheel>::holds<Wheel> && !LateCart<4>::holds<Wheel>);

} // namespace

TEST_CASE("Late readings: the header's example, constant-initialized") {
    float position = 0.0F;
    float speed = 0.0F;
    for (int k = 1; k <= 200; ++k) {
        const float accel = 0.5F * damp::sin(0.05F * static_cast<float>(k));
        position += (speed * 0.01F) + (0.5F * accel * 1e-4F);
        speed += accel * 0.01F;
        deployed.predict(ColVec{accel});
        deployed.update(kWheel, ColVec{speed}, 1e-3F);
        if (k % 20 == 6) { // the frame of 6 ticks ago
            deployed.update(kCamera, ColVec{position - (6.0F * 0.01F * speed)}, 1e-4F, ago<float>(6));
            CHECK((k < 7 || deployed.last_status() == UpdateStatus::ok));
        }
    }
    CHECK(damp::abs(deployed.state()[0] - position) < 0.01F);
}
