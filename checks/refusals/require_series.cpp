// expect-error: where design::series puts a filter in that loop, give the law's design MeasurementFilter{filter} beside it
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Require on a composite, which has no plant to check its loop on (design/options.hpp,
// refuse_known_option): it goes to the law's design, with the filter.
#include "plants.hpp"

constexpr StateSpace kLag{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}};
constexpr auto       kSmooth = design::lowpass_1st({.cutoff = 5.0}, kTs);
constexpr auto       kRule = design::LoopShape{.crossover = 4.0};
#ifdef FIXED
constexpr auto kPid = design::pid(kLag, kTs, kRule, design::MeasurementFilter{kSmooth}, design::Require{.phase_margin = 45});
constexpr auto kLoop = design::series(kPid, kSmooth);
#else
constexpr auto kPid = design::pid(kLag, kTs, kRule, design::MeasurementFilter{kSmooth});
constexpr auto kLoop = design::series(kPid, kSmooth, design::Require{.phase_margin = 45});
#endif
