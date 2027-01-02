// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private

/**
 * @file spare_joints.hpp
 * @brief One step of an arm's inverse toward its target and its posture: the two quadratic programs that SerialArm::inverse solves, and how far to go by the second
 */

#include "damp/backend.hpp"
#include "damp/controllers/detail/active_set.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/toolbox/bounds.hpp"

namespace damp::kinematics::detail {

using ::damp::detail::cold_active_set;
using ::damp::detail::two_sided;

/** @brief An arm linearized where it stands, in joint units of one size: an angle [rad], or a slide as a share of the arm's reach. */
template<size_t N, typename T>
struct SpareProblem {
    Matrix<6, N, T> jacobian{}; ///< To the task, 0 in the rows that do not count and in a locked joint's column
    ColVec<6, T>    error{};    ///< The task's error, 0 in the rows that do not count
    ColVec<N, T>    away{};     ///< How far each joint is from the posture
    ColVec<N, T>    weights{};  ///< The posture's, > 0
    Bounds<N, T>    room{};     ///< What the limits leave each joint to move, 0 inside it
};

/** @brief A step in two parts: the joints' move toward the target, and the further move toward the posture, which leaves the tool where the first puts it. */
template<size_t N, typename T>
struct SpareStep {
    ColVec<N, T> to_target{};
    ColVec<N, T> to_posture{};
    bool         solved{false}; ///< Both parts are found. Without the second, the first still goes toward the target
};

/**
 * @brief The move toward the target: bounded least squares, min ‖J·Δ − e‖² + λ²‖Δ‖² inside the limits.
 *
 * It has a solution at a singularity, and where the limits do not let the tool go the whole way.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr auto step_to_target(const SpareProblem<N, T>& p, T lam2) {
    const Matrix<N, 6, T>       Jt = p.jacobian.transpose();
    Matrix<N, N, T>             H = Jt * p.jacobian;
    const TwoSidedRows<N, N, T> box{.A = Matrix<N, N, T>::identity()};
    for (size_t i = 0; i < N; ++i) {
        H(i, i) += lam2;
    }
    return detail::cold_active_set(H, ColVec<N, T>(-(Jt * p.error)), detail::two_sided(box, p.room), 20 * N);
}

/**
 * @brief The whole step Δ, as near to the posture as the tool lets the joints go: min Σ wᵢ(awayᵢ + Δᵢ)² with J·Δ = J·@p first, inside the limits.
 *
 * @p first meets every one of its rows, so it has a solution.
 */
template<size_t N, typename T>
[[nodiscard]] constexpr auto step_to_posture(const SpareProblem<N, T>& p, const ColVec<N, T>& first) {
    TwoSidedRows<N, N + 6, T> rows{};
    Bounds<N + 6, T>          bounds{};
    Matrix<N, N, T>           W{};
    ColVec<N, T>              f{};
    const ColVec<6, T>        moved = p.jacobian * first;
    for (size_t i = 0; i < N; ++i) {
        W(i, i) = p.weights[i];
        f[i] = p.weights[i] * p.away[i];
        rows.A(i, i) = T{1};
        bounds.lower[i] = p.room.lower[i];
        bounds.upper[i] = p.room.upper[i];
        for (size_t r = 0; r < 6; ++r) {
            rows.A(N + r, i) = p.jacobian(r, i);
        }
    }
    for (size_t r = 0; r < 6; ++r) {
        bounds.lower[N + r] = moved[r];
        bounds.upper[N + r] = moved[r];
    }
    return detail::cold_active_set(W, f, detail::two_sided(rows, bounds), 20 * (N + 6));
}

/** @brief Both parts of a step. */
template<size_t N, typename T>
[[nodiscard]] constexpr SpareStep<N, T> spare_step(const SpareProblem<N, T>& p, T lam2) {
    SpareStep<N, T> step{};
    const auto      first = detail::step_to_target(p, lam2);
    if (!first.success) {
        return step;
    }
    step.to_target = first.x;
    const auto whole = detail::step_to_posture(p, first.x);
    if (whole.success) {
        step.to_posture = whole.x - first.x;
        step.solved = true;
    }
    return step;
}

/**
 * @brief How much of the move toward the posture to take, from how the last one changed it.
 *
 * The step is right where the arm is a straight line. Where the tool holds still, its joints move on a curve, and a whole step
 * may go past the posture's nearest point and further than it was from it. Two steps in a row show that: one of the share α that
 * took the move from p to p⁺ asks for α·|p|²/(p·(p − p⁺)) next, the secant step.
 *
 * @see "Two-Point Step Size Gradient Methods" (Barzilai & Borwein, 1988)
 */
template<size_t N, typename T>
class PostureShare {
public:
    /** @brief The share of @p step's move to the posture to take, no further than the limits. */
    [[nodiscard]] constexpr T of(const SpareProblem<N, T>& p, const SpareStep<N, T>& step) const {
        T size{};
        T change{};
        T largest{};
        T room = kMost;
        for (size_t j = 0; j < N; ++j) {
            const T d = step.to_posture[j];
            size += p.weights[j] * last_[j] * last_[j];
            change += p.weights[j] * last_[j] * (last_[j] - d);
            largest = damp::max(largest, damp::abs(d));
            if (damp::abs(d) * kMost > eps<T>()) {
                room = damp::min(room, (((d > T{0}) ? p.room.upper[j] : p.room.lower[j]) - step.to_target[j]) / d);
            }
        }
        T share = taken_;
        if (size > T{0}) { // a move that did not shrink asks for a larger one, as where the posture is the furthest point
            share = (change * kMost > size * taken_) ? damp::max(taken_ * (size / change), kLeast) : damp::min(T{2} * taken_, kMost);
        }
        share = damp::min(share, damp::max(room, T{1})); // the whole step is inside the limits
        return (share * largest > kLargest) ? kLargest / largest : share;
    }

    /** @brief Keeps what was taken of @p step: @p share of its move to the posture. */
    constexpr void keep(const SpareStep<N, T>& step, T share) {
        last_ = step.to_posture;
        taken_ = share;
    }

private:
    static constexpr T kMost{4};
    static constexpr T kLeast = static_cast<T>(0.05);
    static constexpr T kLargest = static_cast<T>(0.4); // [rad], the move's largest: the tool leaves its place by its square

    ColVec<N, T> last_{};
    T            taken_{1};
};

} // namespace damp::kinematics::detail
