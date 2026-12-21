// expect-error: IntegralAction<damp::design::detail::Unset
// only-on: clang
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An IntegralAction with its Q set to a literal inside a template, which clang does not deduce
// (llvm/llvm-project#114870, docs/known_limitations.md): its type keeps Unset, and the design takes
// none.
#include "plants.hpp"

template<typename T>
constexpr auto design_lqi() {
#ifdef FIXED
    return design::state_feedback(kCart, kTs, kCost, design::IntegralAction<double>{.Q = 80.0});
#else
    return design::state_feedback(kCart, kTs, kCost, design::IntegralAction{.Q = 80.0});
#endif
}
constexpr auto kLqi = design_lqi<double>();
