// expect-error: a composite works about its law's point
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An OperatingPoint on a composite, whose law has it (design/options.hpp, refuse_known_option),
// and not the message of an ESC, which finds its own (check_siso_options).
#include "plants.hpp"

constexpr StateSpace kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 5.0}, kTs);
constexpr auto       kRule = design::LoopShape{.crossover = 4.0};
constexpr auto       kAt = design::OperatingPoint{.x = {2.0}, .u = {2.0}, .y = {2.0}};
#ifdef FIXED
constexpr auto kLoop = design::series(design::pid(kLag, kTs, kRule, kAt), kSmooth);
#else
constexpr auto kLoop = design::series(design::pid(kLag, kTs, kRule), kSmooth, kAt);
#endif
