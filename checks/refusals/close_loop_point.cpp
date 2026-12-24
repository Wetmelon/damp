// expect-error: The inner law was designed about an operating point, its u_op and y_op, which holds none of the plant's states
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A Smith predictor about a point, closed on a plant that does not carry the point
// (design/detail/close_loop_design.hpp, point_has_states).
#include "plants.hpp"

constexpr auto kPlant = design::linearize(
    [](const auto& x, const auto& u) { return ColVec{0.25 - x[0] + u[0]}; }, [](const auto& x, const auto&) { return ColVec{2.0 * x[0]}; },
    design::OperatingPoint{.x = ColVec{1.0}, .u = ColVec{0.75}}
);
constexpr design::InputDelay<5> kDelay{0.05};
constexpr auto                  kInner = design::smith_predictor(
    design::FOPDT{.K = 2.0, .tau = 1.0}, kTs, kDelay, design::SIMC{.tau_c = 0.2}, design::OperatingPoint{.x = {}, .u = {0.75}, .y = {2.0}}
);
#ifdef FIXED
constexpr auto kLoop = design::close_loop(kPlant, kInner, kDelay);
static_assert(kLoop.success);
#else
constexpr auto kLoop = design::close_loop(kPlant.to_state_space(), kInner, kDelay);
#endif
