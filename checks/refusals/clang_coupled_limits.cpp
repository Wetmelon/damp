// expect-error: Inside a template, clang deduces nothing from a CoupledLimits' matrix
// only-on: clang
// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// A CoupledLimits set to literals inside a template, which clang does not deduce (llvm/llvm-project#114870,
// docs/known_limitations.md): refused with a message that says so (controllers/mpc_types.hpp).
#include "plants.hpp"

template<typename T>
constexpr auto design_mpc() {
#ifdef FIXED
    return design::mpc<10, 5>(kCart, kTs, design::MPCCost<>{}, design::CoupledLimits<1, Matrix<1, 1>, design::Unset, double>{.Eu = Matrix{{1.0}}, .Ey = 0.5, .upper = {2.0}});
#else
    return design::mpc<10, 5>(kCart, kTs, design::MPCCost<>{}, design::CoupledLimits{.Eu = Matrix{{1.0}}, .Ey = 0.5, .upper = {2.0}});
#endif
}
constexpr auto kMpc = design_mpc<double>();
