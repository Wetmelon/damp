// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file shared.hpp
 * @brief The core's internals that more than one header of the power pack calls, named once for all of them
 */

#include "damp/detail/convert.hpp"

namespace damp::power::detail {

using ::damp::detail::convert;

} // namespace damp::power::detail
