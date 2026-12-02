// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private: a public header that exports it provides its names

/**
 * @file estimate.hpp
 * @brief correct_estimate: the one path a filter's measurement update takes, so that its
 *        innovation and its correction read one stored estimate
 */

#include "damp/backend.hpp"

namespace damp::detail {

/**
 * @brief Whether correct_estimate() fences @p V in floating-point registers on this target: a
 *        float or double, or a vector of them, where the scalar has such a register
 */
template<typename V>
[[nodiscard]] consteval bool fences_in_register() {
    if constexpr (requires(V& v) { v.begin(); }) {
        return fences_in_register<damp::remove_cvref_t<decltype(*damp::declval<V&>().begin())>>();
    } else if constexpr (damp::is_same_v<V, float>) {
#if ((defined(__arm__) || defined(__thumb__)) && defined(__ARM_FP) && (__ARM_FP & 4)) || ((defined(__x86_64__) || defined(__i386__)) && defined(__SSE_MATH__)) || defined(__C29__)
        return true;
#else
        return false;
#endif
    } else if constexpr (damp::is_same_v<V, double>) {
#if ((defined(__arm__) || defined(__thumb__)) && defined(__ARM_FP) && (__ARM_FP & 8)) || ((defined(__x86_64__) || defined(__i386__)) && defined(__SSE2_MATH__))
        return true;
#else
        return false;
#endif
    } else {
        return false;
    }
}

/** @brief An empty asm that takes @p v in a floating-point register and hands it back: no instruction (fences_in_register() says where). */
template<typename S>
inline void fence_in_register(S& v) {
#if defined(__arm__) || defined(__thumb__)
    if constexpr (damp::is_same_v<S, float>) {
        asm("" : "+t"(v));
    } else {
        asm("" : "+w"(v));
    }
#elif defined(__x86_64__) || defined(__i386__)
    asm("" : "+x"(v));
#elif defined(__C29__)
    asm("" : "+M"(v));
#endif
}

/** @brief correct_estimate()'s fence in memory, where fences_in_register() is false. */
template<typename V, typename Correct>
auto correct_estimate_in_memory(V& xhat, const Correct& correct) {
#if defined(__clang__)
    // A local: only its address escapes, so a global law stays one LLVM's GlobalOpt splits into its fields.
    V x = xhat;
    asm volatile("" : "+m"(x)); // no instruction: x̂ is stored once here and reloaded after
    if constexpr (damp::is_same_v<decltype(correct(x)), void>) {
        correct(x);
        xhat = x;
    } else {
        const auto out = correct(x);
        xhat = x;
        return out;
    }
#else
    asm volatile("" : "+m"(xhat)); // no instruction: x̂ is stored once here and reloaded after
    return correct(xhat);
#endif
}

/**
 * @brief Run a filter's measurement update, @p correct(x̂), on the one stored value of @p xhat:
 *        the innovation it forms and the correction it adds read the same x̂.
 *
 * A filter is stable only as a whole. Its error contracts through the correction, as
 * @f$ (I - M C) A @f$ for a fixed gain M; the prediction alone, @f$ A \hat x + B u @f$, is the
 * model's open loop. Under `-ffast-math` the compiler may carry x̂ through an inlined loop of
 * ticks twice, a SIMD copy @f$ \hat x_a @f$ and a scalar one @f$ \hat x_b @f$ for the reads it left
 * scalar, each summed in its own order, form the innovation from one and add the correction to
 * both: @f$ \hat x_b \leftarrow A \hat x_b + B u + M (y - C \hat x_a - D u) @f$. The readings then
 * never reach the copies' last-bit gap, which grows as @f$ A^k @f$; a law reading
 * @f$ \hat x_b @f$ on a plant with an unstable pole diverges (g++ 14 and 15, an LQGI with an input
 * delay at `-O3 -ffast-math -march=x86-64-v3`, the gap growing by the plant's 1.2 per tick).
 *
 * The fence is an empty asm on each entry of x̂ in a floating-point register (`"+t"` for a float
 * and `"+w"` for a double on 32-bit ARM, `"+x"` on x86 with SSE math, `"+M"` for a float on C29):
 * the compiler hands it one value of the entry and every read after it reads the value the asm
 * hands back, so the copies are one again and a gap opened in a prediction lasts until the next
 * update. On Cortex-M4F and M7 (g++ and Clang), Cortex-R5F (tiarmclang) and C29 it costs no
 * instruction and no RAM, and a global law stays one Clang splits into its fields. On x86-64 it
 * was checked against #183's reproducer, not costed: an LQG tick there is at most five
 * instructions longer than with no fence. Constant evaluation is unaffected.
 *
 * Where the target has no such register for the scalar (a double on a single-precision FPU,
 * soft-float, AArch64 or RISC-V, not yet measured) or the estimate is not a vector of them
 * (SplitReal, InsState), the fence takes x̂ in memory: the compiler stores one value of x̂ before
 * it and every read after it reloads that value. It names x̂ alone (no `"memory"` clobber): the
 * cost is a store and a load per entry where x̂ was in registers. Under Clang that asm takes
 * a local copy of x̂, corrected there and stored back, so that the address of @p xhat does not
 * escape: LLVM's GlobalOpt then still splits a law at namespace scope into one global per field
 * and drops the fields only ever written (an LQG's Law on a Cortex-M: 12 bytes of RAM, not 76).
 * g++ splits no global, and there the copy would cost a stack frame, so it fences @p xhat itself. The callable captures
 * its readings by value: one it holds by reference, a reading built at the call, g++ keeps in a
 * stack slot across the asm (Cortex-M4, g++ 14: a store and an 8-byte frame per tick). So
 * captured, an ESO<2> tick on a global object costs three reloads and a KalmanFilter's none.
 *
 * A runtime that corrects its estimate with an innovation it forms from that estimate runs the
 * innovation and the correction through this, and nowhere else forms an innovation from x̂. Where
 * the update hands x̂ to a shared step (sqrt_measurement_update()), the call goes inside too. Where
 * the estimate is held in parts, x̂ is the part the innovation reads. The users:
 *
 * | Runtime | x̂ |
 * | ------- | -- |
 * | FixedGainObserver::update (LQG, LQGI, OFLQG, an MPC through a filter) | x̂ |
 * | KalmanFilter, every update (Law<kRes, T>::Recursive) | x̂ |
 * | ExtendedKalmanFilter::update, UnscentedKalmanFilter::update | x̂ |
 * | ESO::update (ADRCController) | ẑ |
 * | MHE's arrival step with a RecursiveArrival | the arrival prior x̄ |
 * | ErrorStateKalmanFilter::update_innovation | δx |
 * | ESKFOrientationFilter (eskf_apply_field) | the nominal q |
 * | ins_update_position, _velocity, _heading, _orientation (InsNavigator) | the nominal InsState |
 * | ComplementaryFilter on a quaternion, MadgwickFilter, MahonyFilter | q |
 * | SinglePhasePLL, ThreePhasePLL, DsogiPll | θ̂ |
 * | SOGI, MSTOGI (the PLLs' quadrature generators), SogiFll | the resonator state x |
 * | EncoderTracker::update, RobustExactDifferentiator::update | the position estimate, z₀ |
 * | RLS::update (FirstOrderPlantEstimator) | θ |
 *
 * An update that reads x̂ once needs none, since every copy then follows the closed loop: the scalar
 * ComplementaryFilter's blend α (x̂ + ẋ dt) + (1 − α) y, and MHE's steady-state arrival step, whose
 * A (I − M C) x̄ is precomputed. Neither does a DOB, whose innovation its caller forms.
 *
 * @param xhat The filter's stored estimate, or the part of it the innovation reads
 * @param correct Callable taking x̂ by reference: forms the innovation from it and adds the correction, reading x̂ through its argument alone (under Clang a local copy)
 * @return What @p correct returns
 */
template<typename V, typename Correct>
constexpr auto correct_estimate(V& xhat, const Correct& correct) {
    if (damp::is_constant_evaluated()) {
        return correct(xhat);
    }
    if constexpr (fences_in_register<V>()) {
        if constexpr (requires { xhat.begin(); }) {
            for (auto& e : xhat) {
                fence_in_register(e);
            }
        } else {
            fence_in_register(xhat);
        }
        return correct(xhat);
    } else {
        return correct_estimate_in_memory(xhat, correct);
    }
}

} // namespace damp::detail
