// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#340): a motor's two current loops as Law<kRes, float>, from the phase currents to the
// voltage in the stator's frame, on a sine and a cosine taken once by the caller. It divides nothing, and takes one
// square root, for what the longest voltage leaves the q axis.

#include "damp/motor/foc.hpp"

#include "damp/math/transforms.hpp"
#include "damp/motor/pmsm.hpp"

namespace {

using namespace damp;

constexpr motor::PMSMModel kMotor{.R = 0.1, .Ld = 0.2e-3, .Lq = 0.5e-3, .lambda = 0.01, .pole_pairs = 4};
constexpr auto             kLoops = design::foc(kMotor, 1.0 / 20000.0, {.bandwidth = 6000.0});

} // namespace

extern "C" void tick__foc(const DirectQuadrature<float>* i_ref, const ColVec<3, float>* i_abc, const SinCos<float>* at, const float* speed, const float* v_max, AlphaBeta<float>* v) {
    static constinit Law<kLoops, float> law;
    *v = inverse_park_transform(law.step(*i_ref, clarke_park_transform(*i_abc, *at), *speed, *v_max), *at);
}
