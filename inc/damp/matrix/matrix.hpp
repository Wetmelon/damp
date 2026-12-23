// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file matrix.hpp
 * @brief Includes the fixed-size matrix type: Matrix, ColVec, and RowVec, blocks, views, and
 *        concatenation, ConstMatrix, SparsityPattern, and PatternMatrix, and the traits they share.
 *        Linear algebra (factorizations, solves, eigenvalues, the SVD, and matrix functions) is in
 *        linalg.hpp and its modules.
 *
 * Each part includes core.hpp itself, so the order here does not matter and the formatter may
 * sort these freely.
 */

#include "damp/matrix/block.hpp"          // IWYU pragma: export
#include "damp/matrix/colvec.hpp"         // IWYU pragma: export
#include "damp/matrix/concat.hpp"         // IWYU pragma: export
#include "damp/matrix/const_matrix.hpp"   // IWYU pragma: export
#include "damp/matrix/core.hpp"           // IWYU pragma: export
#include "damp/matrix/matrix_traits.hpp"  // IWYU pragma: export
#include "damp/matrix/pattern_matrix.hpp" // IWYU pragma: export
#include "damp/matrix/rowvec.hpp"         // IWYU pragma: export
#include "damp/matrix/views.hpp"          // IWYU pragma: export
