// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file linalg.hpp
 * @brief Includes the matrix type and all of its linear algebra: matrix.hpp and the six modules,
 *        decomposition.hpp (Cholesky, LDLᵀ, LU, QR), solve.hpp (the solves and mat::inverse),
 *        eigen.hpp (eigenvalues and the real Schur form), svd.hpp (the SVD, pseudoinverse, and null
 *        space), functions.hpp (norms, determinant, rank, expm, and the other matrix functions),
 *        and generalized_eigen.hpp (the QZ algorithm).
 *
 * A header or a firmware file that calls one module includes that module with matrix.hpp, and
 * none of the others: a Kalman update needs solve.hpp and no eigensolver.
 */

#include "damp/matrix/decomposition.hpp"     // IWYU pragma: export
#include "damp/matrix/eigen.hpp"             // IWYU pragma: export
#include "damp/matrix/functions.hpp"         // IWYU pragma: export
#include "damp/matrix/generalized_eigen.hpp" // IWYU pragma: export
#include "damp/matrix/matrix.hpp"            // IWYU pragma: export
#include "damp/matrix/solve.hpp"             // IWYU pragma: export
#include "damp/matrix/svd.hpp"               // IWYU pragma: export
