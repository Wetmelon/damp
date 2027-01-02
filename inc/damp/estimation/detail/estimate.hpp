// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private: a public header that exports it provides its names

/**
 * @file estimate.hpp
 * @brief EstimateFence: the one fence a filter's measurement update takes, so that its innovation
 *        and its correction read one stored estimate (correct_estimate() for an update written as a
 *        callable), entries_finite(), the innovation's finite test, and period_usable(), the measured
 *        period's
 */

#include "damp/backend.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/core.hpp"

namespace damp::detail {

/**
 * @brief Whether EstimateFence fences @p V in floating-point registers on this target (under Clang):
 *        a float or double, or a vector of them, where the scalar has such a register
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

/**
 * @brief The fence of a filter's measurement update, as a guard: built before the update forms its
 *        innovation from x̂, it hands the update one stored value of x̂ (estimate()), which the
 *        innovation and the correction both read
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
 * Under g++ the fence is an empty asm with x̂ as its one `"+m"` operand: g++ stores one value of x̂
 * before it and every read after it reloads that value. It names x̂ alone (no `"memory"` clobber).
 * Where x̂ lives in memory between ticks, as a law's member does, that is no instruction: the
 * LQG, Kalman and ESKF reference ticks of checks/codegen at GCC -O2 and -Os are as short as with
 * no fence, and shorter than with an asm per entry in a register, which g++ keeps in a loop there
 * (a load, a store and a branch per entry, #301). Where an inlined tick holds x̂ in registers it is
 * a store and a reload per entry (the LQG tick at GCC -O3: 12 instructions more than the asm per
 * entry; the Kalman update's, 19 fewer). g++ splits no global, so the fence takes the estimate
 * itself.
 *
 * Under Clang it is an empty asm on each entry of x̂ in a floating-point register (`"+t"` for a
 * float and `"+w"` for a double on 32-bit ARM, `"+x"` on x86 with SSE math, `"+M"` for a float on
 * C29): the compiler hands it one value of the entry and every read after it reads the value the
 * asm hands back, so the copies are one again and a gap opened in a prediction lasts until the next
 * update. The asms are a plain loop, which Clang unrolls at -O2 and -O3, where it costs no
 * instruction on Cortex-M33, M4F and M7, Cortex-R5F (tiarmclang) and C29, and keeps at -Os, the
 * smallest form there (written at constant indices, the fence went out of line: the LQG tick 17
 * instructions longer). A global law stays one Clang splits into its fields. Where the target has
 * no such register for the scalar (a double on a single-precision FPU, soft-float, AArch64 or
 * RISC-V, not yet measured) or the estimate is not a vector of them (SplitReal, INSState), Clang's
 * fence takes x̂ in memory as g++'s does, on a local copy of x̂, which the update corrects and the
 * guard stores back when it goes out of scope, so that the address of the estimate does not
 * escape: LLVM's GlobalOpt then still splits a law at namespace scope into one global per field
 * and drops the fields only ever written (an LQG's Law on a Cortex-M: 12 bytes of RAM, not 76).
 *
 * #183's reproducer is #174's commit (0add01e): tests/test_delayed_law.cpp built for x86-64-v3 at
 * -O3 -ffast-math, where g++ 14 diverges with no fence and holds with g++'s, the update written
 * in line as FixedGainObserver's is again; Clang holds there with none. The case stays in that
 * test, which make builds for x86-64-v3, but the code around it has since changed so that g++ 14
 * and 15 no longer carry x̂ twice there without a fence: it shows the fence harmless, not needed.
 * Nor does any other loop tried (#333). What fails without the fence is checks/fence/fence.cpp, one
 * update of each runtime below, whose generated code `make` reads for the asm (tools/fence_check.py).
 * Constant evaluation is unaffected.
 *
 * The update runs in the function that holds the guard, not in a callable: a callable that the
 * compiler leaves out of line (FixedGainObserver's, in every build tried, #301) reloads x̂ and every
 * capture from memory, and its caller stores them first.
 *
 * A runtime that corrects its estimate with an innovation it forms from that estimate fences it
 * here, and nowhere else forms an innovation from x̂: FixedGainObserver::update and
 * ErrorStateKalmanFilter::update_innovation with this guard, the others through correct_estimate(). Where the update hands x̂ to a shared step
 * (sqrt_measurement_update()), the call goes inside too. Where the estimate is held in parts, x̂ is
 * the part the innovation reads. The users:
 *
 * | Runtime | x̂ |
 * | ------- | -- |
 * | FixedGainObserver::update (LQG, LQGI, ADRC, an MPC through a filter) | x̂ |
 * | KalmanFilter, every update (Law<kRes, T>::Recursive) | x̂ |
 * | ExtendedKalmanFilter::update, UnscentedKalmanFilter::update | x̂ |
 * | ESO::update | ẑ |
 * | MHE's arrival step with a RecursiveArrival | the arrival prior x̄ |
 * | ErrorStateKalmanFilter::update_innovation | δx |
 * | ESKFOrientationFilter (eskf_apply_field) | the nominal q |
 * | ins_update_position, _velocity, _heading, _orientation (INSNavigator) | the nominal INSState |
 * | ComplementaryFilter on a quaternion, MadgwickFilter, MahonyFilter | q |
 * | SinglePhasePLL, ThreePhasePLL, DSOGIPLL | θ̂ |
 * | motor::FluxObserver, and the ThreePhasePLL in it | the flux, and θ̂ |
 * | SOGI, MSTOGI (the PLLs' quadrature generators), SOGIFLL | the resonator state x |
 * | EncoderTracker::update, ExactDifferentiator::step | the position estimate, z₀ |
 * | RLS::update (FirstOrderPlantEstimator) | θ |
 * | SerialArmPoseFilter::update_joint, ::update_position | q̂ |
 *
 * An update that reads x̂ once needs none, since every copy then follows the closed loop: the scalar
 * ComplementaryFilter's blend α (x̂ + ẋ dt) + (1 − α) y, and MHE's steady-state arrival step, whose
 * A (I − M C) x̄ is precomputed. Neither does an InnovationDOB, whose innovation its caller forms.
 *
 * @tparam V    The estimate's type: a float or double, a vector of them, or any other (in memory)
 * @tparam Site The update's own type, correct_estimate()'s callable, which tells one update's fence from another's in the check
 */
template<typename V, typename Site = V>
class EstimateFence {
public:
    /** @brief Fence `xhat`: from here to the guard's end the update reads and corrects estimate() alone. */
    constexpr explicit EstimateFence(V& xhat) : xhat_(&xhat) {
        if (damp::is_constant_evaluated()) {
            return;
        }
#if defined(__clang__)
        if constexpr (fences_in_register<V>()) {
            if constexpr (requires { xhat.begin(); }) {
                for (auto& e : xhat) {
                    fence_in_register(e);
                }
            } else {
                fence_in_register(xhat);
            }
        } else {
            local_ = xhat;
            asm volatile("" : "+m"(local_)); // no instruction: x̂ is stored once here and reloaded after
        }
#elif defined(DAMP_FENCE_SITE)
        asm volatile("" : "+m"(xhat) : "i"(DAMP_FENCE_SITE(Site))); // checks/fence/fence.cpp alone: the same fence, with its update's number in g++'s RTL dump
#else
        asm volatile("" : "+m"(xhat)); // no instruction: x̂ is stored once here and reloaded after
#endif
    }

    EstimateFence(const EstimateFence&) = delete;
    EstimateFence& operator=(const EstimateFence&) = delete;

    /** @brief Under Clang's memory fence, the corrected copy back into the estimate. */
    constexpr ~EstimateFence() {
        if constexpr (kLocalCopy) {
            if (!damp::is_constant_evaluated()) {
                *xhat_ = local_;
            }
        }
    }

    /** @brief The one stored value of x̂ the update reads and corrects: the estimate itself, or under Clang's memory fence its local copy. */
    [[nodiscard]] constexpr V& estimate() {
        if constexpr (kLocalCopy) {
            if (!damp::is_constant_evaluated()) {
                return local_;
            }
        }
        return *xhat_;
    }

private:
#if defined(__clang__)
    static constexpr bool kLocalCopy = !fences_in_register<V>(); ///< The memory fence on a local copy, so that the estimate's address does not escape
#else
    static constexpr bool kLocalCopy = false; ///< The memory fence on the estimate itself
#endif
    struct NoCopy {};

    V*                                                               xhat_{};  ///< The estimate
    [[no_unique_address]] damp::conditional_t<kLocalCopy, V, NoCopy> local_{}; ///< Its copy, under Clang's memory fence
};

/**
 * @brief Run a filter's measurement update written as a callable, @p correct(x̂), on the one stored
 *        value of @p xhat that EstimateFence hands it, and return what it returns
 *
 * The callable captures its readings by value: one it holds by reference, a reading built at the
 * call, g++ keeps in a stack slot across the asm (Cortex-M4, g++ 14: a store and an 8-byte frame per
 * tick). So captured, an ESO<2> tick on a global object costs three reloads and a KalmanFilter's
 * none. An update the compiler leaves out of line is better written in the function that holds an
 * EstimateFence (FixedGainObserver::update).
 *
 * @param xhat The filter's stored estimate, or the part of it the innovation reads
 * @param correct Callable taking x̂ by reference: forms the innovation from it and adds the correction, reading x̂ through its argument alone (under Clang's memory fence a local copy)
 * @return What @p correct returns
 */
template<typename V, typename Correct>
constexpr auto correct_estimate(V& xhat, const Correct& correct) {
    EstimateFence<V, Correct> fence{xhat};
    return correct(fence.estimate());
}

/**
 * @brief @p v as it stands, formed before anything that follows reads it: a difference of two large
 *        numbers (a reference less its value at an operating point), which fast-math would
 *        otherwise regroup with the small term next to it
 *
 * `δx̂ − (y_ref − y_op)` is free to become `(δx̂ + y_op) − y_ref` under -fassociative-math, and the sum
 * rounds δx̂ at y_op's resolution: at y_op = 4096 in float, 2.4e-4 where δx̂ carried 1e-9. The
 * fence is EstimateFence's, in the same form per compiler: under Clang an empty asm that takes the
 * value, or each entry of a vector, in a floating-point register, no instruction, or the value in
 * memory where the target has no such register; under g++ the value in memory, one store and its
 * reload, where a register fence per entry costs g++ more (see EstimateFence).
 *
 * Without an FPU the memory form costs little too: on a soft-float Cortex-M3 at GCC -O2 a point adds
 * 25 instructions to checks/codegen's LQG tick (825) and 47 to its MPC's (4064), the point's own
 * arithmetic included, against 26 and 37 on a Cortex-M33 (#402).
 *
 * @tparam V A float or double, a vector of them, or any other type (in memory)
 * @return @p v
 */
template<typename V>
[[nodiscard]] constexpr V formed(V v) {
    if (!damp::is_constant_evaluated()) {
#if defined(__clang__)
        if constexpr (fences_in_register<V>()) {
            if constexpr (requires { v.begin(); }) {
                for (auto& e : v) {
                    fence_in_register(e);
                }
            } else {
                fence_in_register(v);
            }
        } else {
            asm volatile("" : "+m"(v)); // no instruction: v is stored once here and reloaded after
        }
#else
        asm volatile("" : "+m"(v)); // g++: the memory form, as EstimateFence's (a register fence per entry costs g++ more)
#endif
    }
    return v;
}

/** @brief The bits of @p x that carry into its top bit where x is NaN or ±Inf: its exponent, plus one exponent step (opaque, as isfinite's). */
template<typename T>
[[nodiscard]] constexpr auto nonfinite_carry(T x) {
    if constexpr (damp::is_same_v<T, float>) {
        return opaque_bits(damp::bit_cast<uint32_t>(x) & 0x7f800000u) + 0x00800000u;
    } else {
        return opaque_bits(damp::bit_cast<uint64_t>(x) & 0x7ff0000000000000ull) + 0x0010000000000000ull;
    }
}

/** @brief nonfinite_carry of entries @p I of @p v, or-ed: the top bit set where one is NaN or ±Inf. */
template<size_t N, typename T, size_t... I>
[[nodiscard]] constexpr auto nonfinite_carries(const ColVec<N, T>& v, damp::index_sequence<I...> /*entries*/) {
    return (nonfinite_carry(v(I)) | ...);
}

/**
 * @brief Whether every entry of @p v is finite (damp::isfinite's test on the bits, so it holds under
 *        -ffast-math), with one branch for the whole vector
 *
 * An entry's exponent plus one exponent step carries into the top bit exactly when the exponent is
 * all ones, NaN or ±Inf: the entries' carries are or-ed without a branch, at constant indices up to
 * kConstantIndexEntries, and the top bit is tested once. A test per entry that stops at the first
 * (mat::all_of) branches once per entry, and at GCC -O2 spills a vector formed in registers to the
 * stack to index it (#301).
 */
template<size_t N, typename T>
[[nodiscard]] constexpr bool entries_finite(const ColVec<N, T>& v) {
    if constexpr (N == 0) {
        static_cast<void>(v);
        return true;
    } else if constexpr (!damp::is_same_v<T, float> && !damp::is_same_v<T, double>) {
        return mat::all_of(v, [](T e) { return damp::isfinite(e); });
    } else if constexpr (N <= kConstantIndexEntries) {
        using Bits = decltype(nonfinite_carry(T{}));
        constexpr Bits kTop = Bits{1} << ((sizeof(Bits) * 8) - 1);
        return (nonfinite_carries(v, damp::make_index_sequence<N>{}) & kTop) == Bits{0};
    } else {
        using Bits = decltype(nonfinite_carry(T{}));
        constexpr Bits kTop = Bits{1} << ((sizeof(Bits) * 8) - 1);
        Bits           carries{0};
        for (size_t i = 0; i < N; ++i) {
            carries |= nonfinite_carry(v(i));
        }
        return (carries & kTop) == Bits{0};
    }
}

/**
 * @brief Whether a filter or an estimator can run over a measured period @p dt [s]: finite and not
 *        negative
 *
 * The one rule of every tick that takes a measured period and does not divide by it. A period of 0
 * (two samples with one time stamp) is taken and moves nothing in time; any other that fails is
 * refused, the estimate held, and last_status() says so.
 */
template<typename T>
[[nodiscard]] constexpr bool period_usable(T dt) {
    return damp::finite_non_negative(dt);
}

} // namespace damp::detail

namespace damp::design::detail {

using ::damp::detail::formed; // fit_fopdt forms each sample's move from the record's first once

} // namespace damp::design::detail
