// expect-error: Inside a template, clang deduces nothing from an MPCCost's weight
// only-on: clang
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// An MPCCost set to literals inside a template, which clang does not deduce (llvm/llvm-project#114870,
// docs/known_limitations.md): refused with a message that says so (controllers/mpc_types.hpp).
#include "plants.hpp"

template<typename T>
constexpr auto design_mpc() {
#ifdef FIXED
    return design::mpc<10, 5>(kCart, kTs, design::MPCCost<double, double>{.Qy = 1.0, .Rdu = 0.1});
#else
    return design::mpc<10, 5>(kCart, kTs, design::MPCCost{.Qy = 1.0, .Rdu = 0.1});
#endif
}
constexpr auto kMpc = design_mpc<double>();
