// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

// Control ticks on the C29 math backend (#489): each must run on the CPU's trig instructions and call
// no library function. From the repository's root (the compiler is CONFIG_TI_C29_CLANG in tup.config):
//
//   sh tools/c29_trig_check.sh <c29clang> checks/build/c29_trig.ok
//
// It compiles this file with
//
//   c29clang -std=c++20 -O2 -mcpu=c29.c0 -mfpu=f32 -fno-exceptions -fno-rtti -Ichecks/c29 -Iinc -S checks/c29/foc_tick.cpp
//
// without -ffast-math, under which the compiler would use the instructions for <cmath> by itself.

#include "damp/math/math.hpp"
#include "damp/math/transforms.hpp"
#include "damp/math/turns.hpp"

using namespace damp;

// Constant evaluation stays on the portable kernels, which are exact here.
static_assert(damp::sincos_turns(0.25f).sin == 1.0f && damp::sincos_turns(0.25f).cos == 0.0f);
static_assert(damp::sincos_turns(TurnPhase<float>{0.5f}).cos == -1.0f);

extern "C" {

// Park, a proportional current loop and the inverse Park, on one angle in radians
void current_tick(AlphaBeta<float>* v, const AlphaBeta<float>* i, const DirectQuadrature<float>* ref, float gain, float theta) {
    const DirectQuadrature<float> i_dq = park_transform(*i, theta);
    const DirectQuadrature<float> v_dq{.d = gain * (ref->d - i_dq.d), .q = gain * (ref->q - i_dq.q)};
    *v = inverse_park_transform(v_dq, theta);
}

// The same tick on an angle in turns: one sine and cosine, taken once, for both rotations (#340)
void turn_current_tick(AlphaBeta<float>* v, const AlphaBeta<float>* i, const DirectQuadrature<float>* ref, float gain, TurnPhase<float> theta) {
    const SinCos<float>           sc = sincos_turns(theta.electrical(4));
    const DirectQuadrature<float> i_dq = park_transform(*i, sc);
    const DirectQuadrature<float> v_dq{.d = gain * (ref->d - i_dq.d), .q = gain * (ref->q - i_dq.q)};
    *v = inverse_park_transform(v_dq, sc);
}

// A rotor angle integrated as a count and its electrical angle's sine and cosine
void phase_tick(float* sc, TurnPhase<float>* theta, const TurnStep* step) {
    *theta += *step;
    const auto [s, c] = sincos_turns(theta->electrical(4));
    sc[0] = s;
    sc[1] = c;
}

// A back-EMF observer's angle and amplitude
void emf_tick(float* out, float e_alpha, float e_beta) {
    out[0] = damp::atan2(-e_alpha, e_beta);
    out[1] = damp::sqrt((e_alpha * e_alpha) + (e_beta * e_beta));
}

// One function each, for the instruction counts
void one_sin(float* out, float x) { *out = damp::sin(x); }
void one_cos(float* out, float x) { *out = damp::cos(x); }
void one_sincos(float* out, float x) {
    const auto [s, c] = damp::sincos(x);
    out[0] = s;
    out[1] = c;
}
void one_sincos_turns(float* out, float t) {
    const auto [s, c] = damp::sincos_turns(t);
    out[0] = s;
    out[1] = c;
}
void one_atan(float* out, float x) { *out = damp::atan(x); }
void one_atan2(float* out, float y, float x) { *out = damp::atan2(y, x); }
void one_asin(float* out, float x) { *out = damp::asin(x); }
void one_acos(float* out, float x) { *out = damp::acos(x); }
void one_tan(float* out, float x) { *out = damp::tan(x); }
void one_sqrt(float* out, float x) { *out = damp::sqrt(x); }
void one_abs(float* out, float x) { *out = damp::abs(x); }
void one_log(float* out, float x) { *out = damp::log(x); }
void one_log10(float* out, float x) { *out = damp::log10(x); }
void one_exp(float* out, float x) { *out = damp::exp(x); }
void one_floor(float* out, float x) { *out = damp::floor(x); }
void one_ceil(float* out, float x) { *out = damp::ceil(x); }
// The backend's own, flattened: it is too long to inline by itself, and the check reads this body
[[gnu::flatten]] void one_fmod(float* out, float x, float y) { *out = damp::MathBackend<float>::fmod(x, y); }
void                  one_wrap_pi(float* out, float x) { *out = damp::wrap_pi(x); }
void                  one_wrap_turn(float* out, float x) { *out = damp::wrap(x, 0.0f, 0.7f); }

} // extern "C"
