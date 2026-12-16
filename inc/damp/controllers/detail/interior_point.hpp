// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

// IWYU pragma: private, include "damp/controllers/qp_solvers.hpp"

/**
 * @file interior_point.hpp
 * @brief The primal-dual interior-point iteration of design::solve_qp_interior_point and
 *        InteriorPointSolver
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/active_set.hpp"
#include "damp/design/qp_types.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/decomposition.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"

namespace damp {

namespace detail {

/** @brief The solve of design::solve_qp_interior_point, which has the method and its limits. */
template<size_t NV, size_t NI, typename T>
[[nodiscard]] constexpr design::QPResult<NV, NI, T> interior_point(
    const Matrix<NV, NV, T>& H,
    const ColVec<NV, T>&     f,
    const Matrix<NI, NV, T>& A,
    const ColVec<NI, T>&     b,
    size_t                   max_iterations
) {
    constexpr T big = design::unbounded_bound<T>();
    constexpr T skip_threshold = big / T{4};
    constexpr T sigma = static_cast<T>(0.1); // centering
    constexpr T tau = static_cast<T>(0.995); // fraction to boundary
    // Residuals are tested relative to the terms that form them (scale-invariant).
    const T tol = damp::sqrt(eps<T>());

    design::QPResult<NV, NI, T> result{};

    // Active-row mask (sentinel rows are absent from the problem; a NaN bound is not one).
    damp::array<bool, NI> active{};
    size_t                m = 0;
    for (size_t i = 0; i < NI; ++i) {
        if (!damp::isfinite(b(i))) {
            result.status = design::QPStatus::NonFinite;
            return result;
        }
        active[i] = (b(i) < skip_threshold);
        m += active[i] ? 1U : 0U;
    }

    const auto L_opt = mat::cholesky(H);
    if (!L_opt) {
        result.status = factor_failure(H);
        return result;
    }
    ColVec<NV, T> x = -mat::backward_substitute_transpose(L_opt.value(), mat::forward_substitute(L_opt.value(), f));
    for (size_t v = 0; v < NV; ++v) {
        if (!damp::isfinite(x(v))) {
            result.status = design::QPStatus::NonFinite; // a non-finite H or f
            return result;
        }
    }

    if (m == 0) {
        result.x = x;
        result.status = design::QPStatus::Success;
        result.success = true;
        T obj = T{0};
        for (size_t r = 0; r < NV; ++r) {
            T hx = T{0};
            for (size_t c = 0; c < NV; ++c) {
                hx += H(r, c) * x(c);
            }
            obj += x(r) * (static_cast<T>(0.5) * hx + f(r));
        }
        result.objective = obj;
        return result;
    }

    // Strictly interior start.
    ColVec<NI, T> s{};
    ColVec<NI, T> lam{};
    for (size_t i = 0; i < NI; ++i) {
        if (!active[i]) {
            continue;
        }
        T slack = b(i);
        for (size_t v = 0; v < NV; ++v) {
            slack -= A(i, v) * x(v);
        }
        s(i) = (slack > T{1}) ? slack : T{1};
        lam(i) = T{1};
    }

    size_t stalls = 0;
    for (size_t it = 0; it < max_iterations; ++it) {
        // Residuals and duality measure.
        ColVec<NV, T> r_d = f;
        bool          dual_ok = true;
        T             gap_scale = T{0}; // magnitude of the objective and of λᵀ(b − Ax)
        T             r_sum = T{0};     // Σ|r_d| + Σ|r_p| + μ: carries a NaN that the maxima and tests below may drop
        for (size_t v = 0; v < NV; ++v) {
            T mag = damp::abs(f(v));
            T hx = T{0};
            for (size_t c = 0; c < NV; ++c) {
                hx += H(v, c) * x(c);
                mag += damp::abs(H(v, c) * x(c));
            }
            r_d(v) += hx;
            for (size_t i = 0; i < NI; ++i) {
                if (active[i]) {
                    r_d(v) += A(i, v) * lam(i);
                    mag += damp::abs(A(i, v) * lam(i));
                }
            }
            dual_ok = dual_ok && (damp::abs(r_d(v)) <= tol * mag);
            r_sum += damp::abs(r_d(v));
            gap_scale += damp::abs(x(v) * hx) + damp::abs(f(v) * x(v));
        }
        ColVec<NI, T> r_p{};
        T             mu = T{0};
        bool          primal_ok = true;
        for (size_t i = 0; i < NI; ++i) {
            if (!active[i]) {
                continue;
            }
            T ax = T{0};
            T mag = damp::abs(s(i)) + damp::abs(b(i));
            for (size_t v = 0; v < NV; ++v) {
                ax += A(i, v) * x(v);
                mag += damp::abs(A(i, v) * x(v));
            }
            r_p(i) = ax + s(i) - b(i);
            primal_ok = primal_ok && (damp::abs(r_p(i)) <= tol * mag);
            r_sum += damp::abs(r_p(i));
            gap_scale += lam(i) * mag; // λᵢ(|bᵢ| + |aᵢᵀx| + sᵢ) bounds the gap term λᵢsᵢ
            mu += s(i) * lam(i);
        }
        mu /= static_cast<T>(m);

        if (!damp::isfinite(r_sum + mu)) {
            result.status = design::QPStatus::NonFinite; // a non-finite row of A, or an iterate: the tests below could read it as converged
            break;
        }
        if (dual_ok && primal_ok && (static_cast<T>(m) * mu <= tol * gap_scale)) {
            result.status = design::QPStatus::Success;
            result.success = true;
            break;
        }

        // Newton system on the condensed normal equations.
        Matrix<NV, NV, T> M = H;
        ColVec<NV, T>     rhs{};
        for (size_t v = 0; v < NV; ++v) {
            rhs(v) = -r_d(v);
        }
        for (size_t i = 0; i < NI; ++i) {
            if (!active[i]) {
                continue;
            }
            const T ratio = lam(i) / s(i);
            for (size_t r = 0; r < NV; ++r) {
                for (size_t c = 0; c < NV; ++c) {
                    M(r, c) += ratio * A(i, r) * A(i, c);
                }
            }
            // r_c_i = s_i λ_i − σμ;  rhs −= aᵢ (λ_i r_p_i − r_c_i)/s_i
            const T coeff = (lam(i) * r_p(i) - (s(i) * lam(i) - sigma * mu)) / s(i);
            for (size_t v = 0; v < NV; ++v) {
                rhs(v) -= A(i, v) * coeff;
            }
        }
        const auto M_chol = mat::cholesky(M);
        if (!M_chol) {
            result.status = design::QPStatus::Degenerate;
            break;
        }
        const ColVec<NV, T> dx = mat::backward_substitute_transpose(M_chol.value(), mat::forward_substitute(M_chol.value(), rhs));

        // Recover Δs, Δλ and the fraction-to-boundary step length.
        ColVec<NI, T> ds{};
        ColVec<NI, T> dlam{};
        T             step = T{1};
        for (size_t i = 0; i < NI; ++i) {
            if (!active[i]) {
                continue;
            }
            T adx = T{0};
            for (size_t v = 0; v < NV; ++v) {
                adx += A(i, v) * dx(v);
            }
            ds(i) = -r_p(i) - adx;
            dlam(i) = (-(s(i) * lam(i) - sigma * mu) - lam(i) * ds(i)) / s(i);
            if (ds(i) < T{0}) {
                const T limit = -tau * s(i) / ds(i);
                step = (limit < step) ? limit : step;
            }
            if (dlam(i) < T{0}) {
                const T limit = -tau * lam(i) / dlam(i);
                step = (limit < step) ? limit : step;
            }
        }

        if (step < static_cast<T>(1.0e-10)) {
            ++stalls;
            if (stalls >= 3) {
                result.status = design::QPStatus::Infeasible;
                break;
            }
        } else {
            stalls = 0;
        }

        for (size_t v = 0; v < NV; ++v) {
            x(v) += step * dx(v);
        }
        for (size_t i = 0; i < NI; ++i) {
            if (active[i]) {
                s(i) += step * ds(i);
                lam(i) += step * dlam(i);
            }
        }
        result.iterations = it + 1;
    }

    if (result.status == design::QPStatus::NonFinite || !all_finite(x)) {
        design::QPResult<NV, NI, T> refused{}; // no solution: x, λ and the objective zero
        refused.status = design::QPStatus::NonFinite;
        refused.iterations = result.iterations;
        return refused;
    }
    result.x = x;
    for (size_t i = 0; i < NI; ++i) {
        result.lambda(i) = active[i] ? lam(i) : T{0};
    }
    T obj = T{0};
    for (size_t r = 0; r < NV; ++r) {
        T hx = T{0};
        for (size_t c = 0; c < NV; ++c) {
            hx += H(r, c) * x(c);
        }
        obj += x(r) * (static_cast<T>(0.5) * hx + f(r));
    }
    result.objective = obj;
    return result;
}

} // namespace detail

namespace design::detail {

using ::damp::detail::interior_point;

} // namespace design::detail

} // namespace damp
