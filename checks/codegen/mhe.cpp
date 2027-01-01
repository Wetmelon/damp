// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Reference tick (#500): the balancer's moving-horizon estimator over 10 steps, 4 states on 4
// readings with its speed bounded, as Law<kRes, float>: the window's QP on its factor by blocks.

#include "balancer.hpp"
#include "damp/estimation/mhe.hpp"

namespace {

constexpr auto kMhe = damp::design::mhe<10>(
    codegen::kBalancer, codegen::kTs, codegen::kNoise, damp::design::StateLimits{.states = {1}, .lower = {-1.5}, .upper = {1.5}}
);

} // namespace

extern "C" float tick__mhe(const float* y, const float* u) {
    static constinit damp::Law<kMhe, float> estimator;
    return estimator.step(codegen::read4(y), damp::ColVec{*u})(1);
}
