// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#88): a speed PI around a current PI on one tick in 10, each with its actuator
// limits, joined by design::cascade, as Law<kRes, float>.

#include "damp/controllers/cascade.hpp"

#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"

namespace {

using namespace damp::design;

constexpr double kTs = 1e-4;
constexpr auto   kCurrent = pid(Parallel{.Kp = 5.0, .Ki = 4500.0}, kTs, ActuatorLimits{.lower = {-24.0}, .upper = {24.0}});
constexpr auto   kSpeed = pid(Parallel{.Kp = 0.4, .Ki = 8.0}, 10.0 * kTs, ActuatorLimits{.lower = {-5.0}, .upper = {5.0}});
constexpr auto   kDrive = cascade(kSpeed, kCurrent, InnerTicks{10});

} // namespace

extern "C" float tick__cascade(const float* w_ref, const float* w, const float* i) {
    static constinit damp::Law<kDrive, float> law;
    return law.step(*w_ref, *w, *i);
}
