// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#307): a PID with its actuator limits and a filtered derivative, as Law<kRes, float>.

#include "damp/controllers/pid.hpp"
#include "damp/design/pid_design.hpp"

namespace {

constexpr double kTs = 0.001;
constexpr auto   kPid = damp::design::pid(
    damp::design::Parallel{.Kp = 2.0, .Ki = 40.0, .Kd = 0.01}, kTs, damp::design::ActuatorLimits{.lower = {-1.0}, .upper = {1.0}},
    damp::design::DerivativeFilter{.Tf = 0.002}
);

} // namespace

extern "C" float tick__pid(const float* r, const float* y) {
    static constinit damp::Law<kPid, float> law;
    return law.step(*r, *y);
}
