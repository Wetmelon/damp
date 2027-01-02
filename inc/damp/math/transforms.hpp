// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file transforms.hpp
 * @brief Transforms three-phase quantities between the abc, αβ, and dq frames (Clarke and Park), and gives their instantaneous power and symmetrical components.
 *
 * Clarke, Park, and their inverses map between the frames of field-oriented control (FOC) and of a
 * grid-tied converter's synchronization:
 *
 *   - abc, the three phases, a `ColVec<3, T>`;
 *   - αβ, two stationary axes, an `AlphaBeta`;
 *   - dq, two axes that turn with the rotor or the grid, a `DirectQuadrature`;
 *   - zero, the common mode of the three phases, a scalar (`zero_sequence`), which the inverse
 *     transforms take for a four-wire system.
 *
 * @par Example
 * @code
 * const ColVec i_abc{1.0f, -0.5f, -0.5f};                          // phase currents [A]
 * const float  theta = 0.3f;                                         // rotor electrical angle [rad]
 * const auto   i_dq = park_transform(clarke_transform(i_abc), theta); // abc → αβ → dq: i_dq.d, i_dq.q
 * const DirectQuadrature<float> v_dq{.d = 0.0f, .q = 2.0f};         // the current loops' command [V]
 * const ColVec v_abc = inverse_park_clarke_transform(v_dq, theta);  // dq → αβ → abc
 * @endcode
 *
 * `clarke_park_transform` does the first two steps in one call. Each Park transform takes the
 * angle in one of three forms: θ in radians, whose sine and cosine it takes with `damp::sincos`; a
 * `TurnPhase`, which it reduces exactly with `sincos_turns`; or a `SinCos` already taken, so a tick
 * that rotates its currents into dq and its voltages back takes one sine and cosine for both:
 * @code
 * const auto sc   = sincos_turns(theta.electrical(kPolePairs)); // TurnPhase<float> theta
 * const auto i_dq = clarke_park_transform(i_abc, sc);
 * const auto v_abc = inverse_park_clarke_transform(v_dq, sc);
 * @endcode
 *
 * The αβ and dq pairs are named structs, so their two components are never swapped, and each
 * behaves as a complex number, α + jβ or d + jq. The scaling convention, amplitude-invariant by
 * default or power-invariant, is part of their type: the compiler refuses to mix the two, so power
 * from a voltage and a current of different conventions does not compile, and
 * `power::modulation_duty_cycles` (damp/power/) takes amplitude-invariant volts only. A transform from abc takes
 * the convention as a template argument; everything after it deduces it from its operand.
 *
 * `instantaneous_power` gives p and q from αβ or dq voltages and currents, and
 * `symmetrical_components` resolves three phasors into their zero, positive, and negative
 * sequences, for an unbalanced grid or a fault.
 *
 * @see https://en.wikipedia.org/wiki/Alpha%E2%80%93beta_transformation
 * @see https://en.wikipedia.org/wiki/Direct-quadrature-zero_transformation
 */


#include "damp/backend.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/math/turns.hpp"
#include "damp/matrix/colvec.hpp"

namespace damp {

/**
 * @defgroup transforms Reference-Frame Transforms
 * @brief Groups the three-phase transforms of transforms.hpp: Clarke, Park, and their inverses.
 */

/**
 * @brief Selects the scaling of the Clarke and Park transforms, amplitude-invariant or power-invariant.
 * @ingroup transforms
 *
 * Amplitude-invariant, the default, scales Clarke by 2/3, so the length of αβ and of dq is the
 * phases' peak, and three-phase power is @f$ \tfrac{3}{2}(v_\alpha i_\alpha + v_\beta i_\beta) @f$.
 * Power-invariant (Concordia) scales it by √(2/3), which makes the transform orthonormal, so
 * power is @f$ v_\alpha i_\alpha + v_\beta i_\beta @f$ with no 3/2.
 *
 * @see https://en.wikipedia.org/wiki/Alpha%E2%80%93beta_transformation
 */
enum class Convention : uint8_t {
    AmplitudeInvariant, ///< Keeps the amplitude: |αβ| = |dq| = the phase peak; p = 3/2·(vα·iα + vβ·iβ).
    PowerInvariant,     ///< Keeps the power (Concordia): |αβ| = √(3/2) × the phase peak; p = vα·iα + vβ·iβ.
};

namespace detail {

template<typename T>
inline constexpr T sqrt_2_3 = damp::numbers::sqrt2_v<T> * damp::numbers::inv_sqrt3_v<T>; ///< √(2/3), the power-invariant Clarke scale

template<typename T, Convention C>
inline constexpr T power_scale = (C == Convention::PowerInvariant) ? T{1} : static_cast<T>(1.5); ///< k in p = k·(v·i): 1 power-invariant, 3/2 amplitude-invariant

template<typename T>
inline constexpr complex<T> rotation_a = {static_cast<T>(-0.5), damp::numbers::sqrt3_v<T> / T{2}}; ///< a = e^{j120°}, the symmetrical components' operator

template<typename T>
inline constexpr complex<T> rotation_a2 = {static_cast<T>(-0.5), -damp::numbers::sqrt3_v<T> / T{2}}; ///< a² = e^{−j120°}

} // namespace detail

/**
 * @brief Holds a quantity's d and q components, on axes that turn with the rotor or the grid.
 * @ingroup transforms
 *
 * It behaves as the complex number @f$ d + jq @f$: `abs()` and `arg()` give its polar form,
 * `conj()` and the product of two pairs treat it as a phasor, and addition and subtraction act on
 * each component. Its scaling convention @p C is part of the type, so dq quantities of different
 * conventions cannot be combined.
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
struct DirectQuadrature {
    T d{}; ///< d-axis (direct) component
    T q{}; ///< q-axis (quadrature) component

    /** @brief Names the scaling convention this quantity was produced with. */
    static constexpr Convention convention = C;

    /** @brief Returns the angle atan2(q, d) [rad]. */
    [[nodiscard]] constexpr T arg() const { return damp::atan2(q, d); }

    /** @brief Returns the magnitude √(d² + q²). */
    [[nodiscard]] constexpr T abs() const { return detail::plain_hypot(d, q); }

    /** @brief Adds @p o to each component in place. */
    constexpr DirectQuadrature& operator+=(const DirectQuadrature& o) {
        d += o.d;
        q += o.q;
        return *this;
    }

    /** @brief Subtracts @p o from each component in place. */
    constexpr DirectQuadrature& operator-=(const DirectQuadrature& o) {
        d -= o.d;
        q -= o.q;
        return *this;
    }

    /** @brief Scales both components by @p s in place. */
    constexpr DirectQuadrature& operator*=(T s) {
        d *= s;
        q *= s;
        return *this;
    }

    /** @brief Divides both components by @p s in place: one division, its reciprocal scaling both. */
    constexpr DirectQuadrature& operator/=(T s) {
        const T inv = T{1} / s;
        d *= inv;
        q *= inv;
        return *this;
    }

    /** @brief Negates both components, (−d, −q). */
    [[nodiscard]] constexpr DirectQuadrature operator-() const { return {-d, -q}; }

    /** @brief Returns the complex conjugate d − jq. */
    [[nodiscard]] constexpr DirectQuadrature conj() const { return {d, -q}; }

    /** @brief Adds two pairs, component by component. */
    [[nodiscard]] friend constexpr DirectQuadrature operator+(DirectQuadrature a, const DirectQuadrature& b) { return a += b; }
    /** @brief Subtracts two pairs, component by component. */
    [[nodiscard]] friend constexpr DirectQuadrature operator-(DirectQuadrature a, const DirectQuadrature& b) { return a -= b; }
    /** @brief Scales both components by @p s. */
    [[nodiscard]] friend constexpr DirectQuadrature operator*(DirectQuadrature v, T s) { return v *= s; }
    /** @brief Scales both components by @p s, on the left. */
    [[nodiscard]] friend constexpr DirectQuadrature operator*(T s, DirectQuadrature v) { return v *= s; }
    /** @brief Divides both components by @p s. */
    [[nodiscard]] friend constexpr DirectQuadrature operator/(DirectQuadrature v, T s) { return v /= s; }

    /** @brief Multiplies two pairs as the complex numbers d + jq. */
    [[nodiscard]] friend constexpr DirectQuadrature operator*(const DirectQuadrature& x, const DirectQuadrature& y) {
        return {
            (x.d * y.d) - (x.q * y.q),
            (x.d * y.q) + (x.q * y.d),
        };
    }

    /** @brief Compares both components exactly. */
    [[nodiscard]] friend constexpr bool operator==(const DirectQuadrature&, const DirectQuadrature&) = default;
};

/**
 * @brief Holds a quantity's α and β components, on two stationary axes.
 * @ingroup transforms
 *
 * It behaves as the complex number @f$ \alpha + j\beta @f$: `abs()` and `arg()` give its polar
 * form, `conj()` and the product of two pairs treat it as a phasor, and addition and subtraction act
 * on each component. Its scaling convention @p C is part of the type, so αβ quantities of different
 * conventions cannot be combined.
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
struct AlphaBeta {
    T alpha{}; ///< α-axis component (aligned with phase a)
    T beta{};  ///< β-axis component (leads α by 90°)

    /** @brief Names the scaling convention this quantity was produced with. */
    static constexpr Convention convention = C;

    /** @brief Returns the angle atan2(β, α) [rad]. */
    [[nodiscard]] constexpr T arg() const { return damp::atan2(beta, alpha); }

    /** @brief Returns the magnitude √(α² + β²). */
    [[nodiscard]] constexpr T abs() const { return detail::plain_hypot(alpha, beta); }

    /** @brief Adds @p o to each component in place. */
    constexpr AlphaBeta& operator+=(const AlphaBeta& o) {
        alpha += o.alpha;
        beta += o.beta;
        return *this;
    }
    /** @brief Subtracts @p o from each component in place. */
    constexpr AlphaBeta& operator-=(const AlphaBeta& o) {
        alpha -= o.alpha;
        beta -= o.beta;
        return *this;
    }
    /** @brief Scales both components by @p s in place. */
    constexpr AlphaBeta& operator*=(T s) {
        alpha *= s;
        beta *= s;
        return *this;
    }
    /** @brief Divides both components by @p s in place: one division, its reciprocal scaling both. */
    constexpr AlphaBeta& operator/=(T s) {
        const T inv = T{1} / s;
        alpha *= inv;
        beta *= inv;
        return *this;
    }

    /** @brief Negates both components, (−α, −β). */
    [[nodiscard]] constexpr AlphaBeta operator-() const { return {-alpha, -beta}; }

    /** @brief Returns the complex conjugate α − jβ. */
    [[nodiscard]] constexpr AlphaBeta conj() const { return {alpha, -beta}; }

    /** @brief Adds two pairs, component by component. */
    [[nodiscard]] friend constexpr AlphaBeta operator+(AlphaBeta a, const AlphaBeta& b) { return a += b; }
    /** @brief Subtracts two pairs, component by component. */
    [[nodiscard]] friend constexpr AlphaBeta operator-(AlphaBeta a, const AlphaBeta& b) { return a -= b; }
    /** @brief Scales both components by @p s. */
    [[nodiscard]] friend constexpr AlphaBeta operator*(AlphaBeta v, T s) { return v *= s; }
    /** @brief Scales both components by @p s, on the left. */
    [[nodiscard]] friend constexpr AlphaBeta operator*(T s, AlphaBeta v) { return v *= s; }
    /** @brief Divides both components by @p s. */
    [[nodiscard]] friend constexpr AlphaBeta operator/(AlphaBeta v, T s) { return v /= s; }

    /** @brief Multiplies two pairs as the complex numbers α + jβ. */
    [[nodiscard]] friend constexpr AlphaBeta operator*(const AlphaBeta& x, const AlphaBeta& y) {
        return {
            (x.alpha * y.alpha) - (x.beta * y.beta),
            (x.alpha * y.beta) + (x.beta * y.alpha),
        };
    }

    /** @brief Compares both components exactly. */
    [[nodiscard]] friend constexpr bool operator==(const AlphaBeta&, const AlphaBeta&) = default;
};

/**
 * @brief Returns the zero-sequence (common-mode) part of a three-phase set.
 * @ingroup transforms
 *
 * The projection onto the all-ones axis. Amplitude-invariant (default):
 * @f$ v_0 = (a + b + c) / 3 @f$. Power-invariant (Concordia):
 * @f$ v_0 = (a + b + c) / \sqrt{3} @f$.
 *
 * Equal bias on all three phases lands entirely here and cancels from αβ;
 * independent per-phase offsets still leak into αβ. For four-wire current
 * control, regulate this scalar next to @ref DirectQuadrature (Park does not
 * rotate it). Modulation zero-sequence injection is a separate scalar on the
 * pole commands — not this measurement.
 *
 * @tparam C  Scaling convention (default amplitude-invariant)
 * @param abc Phase quantities {a, b, c}
 * @return Zero-sequence component under convention @p C
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
[[nodiscard]] constexpr T zero_sequence(const ColVec<3, T>& abc) {
    if constexpr (C == Convention::PowerInvariant) {
        return (abc[0] + abc[1] + abc[2]) * damp::numbers::inv_sqrt3_v<T>;
    } else {
        return (abc[0] + abc[1] + abc[2]) * (T{1} / T{3});
    }
}

/**
 * @brief Transforms three phase quantities abc into the stationary αβ frame (Clarke).
 * @ingroup transforms
 *
 * A projection onto the plane orthogonal to the common mode. Amplitude-invariant by default:
 * @f[
 *   \alpha = \frac{2a - b - c}{3}, \qquad \beta = \frac{b - c}{\sqrt{3}}
 * @f]
 * Power-invariant (Concordia) uses orthonormal √(2/3) scaling on the αβ plane.
 * Common-mode content cancels from αβ; use @ref zero_sequence when the residual
 * is needed (four-wire, diagnostics).
 *
 * @note Compare with MATLAB®'s Clarke Transform block (Motor Control Blockset).
 *
 * @tparam C  Scaling convention (default amplitude-invariant)
 * @param abc Phase quantities {a, b, c}
 * @return αβ components tagged with convention @p C
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
[[nodiscard]] constexpr AlphaBeta<T, C> clarke_transform(const ColVec<3, T>& abc) {
    if constexpr (C == Convention::PowerInvariant) {
        constexpr T sqrt_2_3 = detail::sqrt_2_3<T>;
        return {
            .alpha = sqrt_2_3 * (abc[0] - ((abc[1] + abc[2]) / T{2})),
            .beta = (abc[1] - abc[2]) * damp::numbers::inv_sqrt2_v<T>,
        };
    } else {
        return {
            .alpha = ((T{2} * abc[0]) - abc[1] - abc[2]) * (T{1} / T{3}), // no division on a tick
            .beta = (abc[1] - abc[2]) * damp::numbers::inv_sqrt3_v<T>,
        };
    }
}

/**
 * @brief Transforms αβ quantities back into three phases abc (inverse Clarke).
 * @ingroup transforms
 *
 * Reconstructs three phases from αβ and an optional zero-sequence scalar
 * (default 0, three-wire). The convention is the αβ type's.
 * Amplitude-invariant adds @p zero to every phase; power-invariant uses the
 * transpose of the orthonormal forward matrix.
 *
 * @note Compare with MATLAB®'s Inverse Clarke Transform block (Motor Control Blockset).
 *
 * @param ab   αβ components
 * @param zero Zero-sequence under the same convention as @p ab (default 0)
 * @return Phase quantities {a, b, c}
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr ColVec<3, T> inverse_clarke_transform(const AlphaBeta<T, C>& ab, T zero = T{0}) {
    if constexpr (C == Convention::PowerInvariant) {
        constexpr T sqrt_2_3 = detail::sqrt_2_3<T>;
        constexpr T inv_sqrt2 = damp::numbers::inv_sqrt2_v<T>;
        constexpr T inv_sqrt6 = inv_sqrt2 * damp::numbers::inv_sqrt3_v<T>;
        const T     z = zero * damp::numbers::inv_sqrt3_v<T>;
        return {
            (sqrt_2_3 * ab.alpha) + z,
            (-inv_sqrt6 * ab.alpha) + (inv_sqrt2 * ab.beta) + z,
            (-inv_sqrt6 * ab.alpha) - (inv_sqrt2 * ab.beta) + z,
        };
    } else {
        const T half_sqrt3_beta = damp::numbers::sqrt3_v<T> * ab.beta / T{2};
        return {
            ab.alpha + zero,
            (-ab.alpha / T{2}) + half_sqrt3_beta + zero,
            (-ab.alpha / T{2}) - half_sqrt3_beta + zero,
        };
    }
}

/**
 * @brief Rotates αβ quantities into the dq frame at the electrical angle θ (Park).
 * @ingroup transforms
 *
 * Rotates the stationary αβ frame into the rotor-synchronous dq frame, at the cost of one
 * `damp::sincos` and four products. The rotation does not depend on the scaling, so the
 * convention passes through on the type:
 * @f[
 *   d =  \alpha\cos\theta + \beta\sin\theta, \qquad
 *   q = -\alpha\sin\theta + \beta\cos\theta
 * @f]
 *
 * @p theta is the electrical angle of the d-axis in the αβ plane: a pure
 * αβ space vector at angle @p theta maps to `(d, q) = (|v|, 0)`. The q-axis
 * leads d by +90° electrical (standard FOC / IEEE d–q). With
 * amplitude-invariant scaling, a constant positive @f$ q @f$ (and @f$ d = 0 @f$)
 * produces a positive-sequence abc set that leads the d-axis by 90° (for
 * θ = ωt, phase a = q·cos(ωt + 90°)).
 *
 * @note Compare with MATLAB®'s Park Transform block (Motor Control Blockset).
 *
 * @param ab    αβ components
 * @param theta Rotor / d-axis electrical angle [rad]
 * @return dq components (same convention as @p ab)
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
[[nodiscard]] constexpr DirectQuadrature<T, C> park_transform(const AlphaBeta<T, C>& ab, T theta) {
    return park_transform(ab, damp::sincos(theta));
}

/**
 * @brief Rotates αβ quantities into the dq frame at the angle whose sine and cosine are already taken (Park).
 * @ingroup transforms
 *
 * Four products and no trigonometry: take `sincos` or `sincos_turns` once per tick and pass it to
 * this and to `inverse_park_transform`, so the tick computes one sine and cosine for both.
 *
 * Only a named `SinCos` reaches it, from `sincos`, `sincos_turns`, or `SinCos{.sin = s, .cos = c}`:
 * bare braces, `park_transform(ab, {c, s})`, do not compile, so the sine and cosine are never read
 * in the wrong order. The other transforms that take a `SinCos` refuse them too.
 *
 * @code
 * const auto sc   = sincos_turns(theta.electrical(kPolePairs));
 * const auto i_dq = park_transform(clarke_transform(i_abc), sc);
 * // ... the current loops give v_dq
 * const auto v_ab = inverse_park_transform(v_dq, sc);
 * @endcode
 *
 * @note Compare with MATLAB®'s Park Transform block, which takes sin θ and cos θ by default.
 *
 * @param ab αβ components
 * @param sc The sine and cosine of the d-axis electrical angle, a named `SinCos` (bare braces do not compile)
 * @return dq components (same convention as @p ab)
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant, typename S>
    requires damp::same_as<S, SinCos<T>>
[[nodiscard]] constexpr DirectQuadrature<T, C> park_transform(const AlphaBeta<T, C>& ab, const S& sc) {
    return {
        .d = (ab.alpha * sc.cos) + (ab.beta * sc.sin),
        .q = (-ab.alpha * sc.sin) + (ab.beta * sc.cos),
    };
}

/**
 * @brief Rotates αβ quantities into the dq frame at an angle kept in turns (Park).
 * @ingroup transforms
 *
 * Takes the sine and cosine with `sincos_turns`, whose reduction of the angle is exact, so no 2π
 * is multiplied in and none rounds.
 *
 * @param ab    αβ components
 * @param theta Rotor / d-axis electrical angle, in turns
 * @return dq components (same convention as @p ab)
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
[[nodiscard]] constexpr DirectQuadrature<T, C> park_transform(const AlphaBeta<T, C>& ab, TurnPhase<T> theta) {
    return park_transform(ab, sincos_turns(theta));
}

/**
 * @brief Rotates dq quantities back into the stationary αβ frame (inverse Park).
 * @ingroup transforms
 *
 * The exact inverse of `park_transform`, under the same d-axis / +90° q-lead
 * convention:
 * @f[
 *   \alpha = d\cos\theta - q\sin\theta, \qquad
 *   \beta  = d\sin\theta + q\cos\theta
 * @f]
 *
 * @note Compare with MATLAB®'s Inverse Park Transform block (Motor Control Blockset).
 *
 * @param dq    dq components
 * @param theta Rotor / d-axis electrical angle [rad]
 * @return αβ components (same convention as @p dq)
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
[[nodiscard]] constexpr AlphaBeta<T, C> inverse_park_transform(const DirectQuadrature<T, C>& dq, T theta) {
    return inverse_park_transform(dq, damp::sincos(theta));
}

/**
 * @brief Rotates dq quantities back into the stationary αβ frame at the angle whose sine and cosine are already taken (inverse Park).
 * @ingroup transforms
 *
 * Four products and no trigonometry: pass the `sincos` that `park_transform` took in the same tick.
 *
 * @note Compare with MATLAB®'s Inverse Park Transform block, which takes sin θ and cos θ by default.
 *
 * @param dq dq components
 * @param sc The sine and cosine of the d-axis electrical angle, a named `SinCos` (bare braces do not compile)
 * @return αβ components (same convention as @p dq)
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant, typename S>
    requires damp::same_as<S, SinCos<T>>
[[nodiscard]] constexpr AlphaBeta<T, C> inverse_park_transform(const DirectQuadrature<T, C>& dq, const S& sc) {
    return {
        .alpha = (dq.d * sc.cos) - (dq.q * sc.sin),
        .beta = (dq.d * sc.sin) + (dq.q * sc.cos),
    };
}

/**
 * @brief Rotates dq quantities back into the stationary αβ frame at an angle kept in turns (inverse Park).
 * @ingroup transforms
 *
 * Takes the sine and cosine with `sincos_turns`, whose reduction of the angle is exact.
 *
 * @param dq    dq components
 * @param theta Rotor / d-axis electrical angle, in turns
 * @return αβ components (same convention as @p dq)
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
[[nodiscard]] constexpr AlphaBeta<T, C> inverse_park_transform(const DirectQuadrature<T, C>& dq, TurnPhase<T> theta) {
    return inverse_park_transform(dq, sincos_turns(theta));
}

/**
 * @brief Transforms three phase quantities abc into the dq frame, Clarke then Park.
 * @ingroup transforms
 *
 * Maps three-phase stationary quantities to the rotor frame: the measurement side of an FOC
 * loop.
 *
 * @tparam C  Scaling convention (default amplitude-invariant)
 * @param abc   Phase quantities {a, b, c}
 * @param theta Rotor electrical angle [rad]
 * @return dq components tagged with convention @p C
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
[[nodiscard]] constexpr DirectQuadrature<T, C> clarke_park_transform(const ColVec<3, T>& abc, T theta) {
    return park_transform(clarke_transform<T, C>(abc), theta);
}

/**
 * @brief Transforms three phase quantities abc into the dq frame at the angle whose sine and cosine are already taken, Clarke then Park.
 * @ingroup transforms
 *
 * @tparam C  Scaling convention (default amplitude-invariant)
 * @param abc Phase quantities {a, b, c}
 * @param sc  The sine and cosine of the rotor electrical angle, a named `SinCos` from `sincos` or `sincos_turns`
 * @return dq components tagged with convention @p C
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant, typename S>
    requires damp::same_as<S, SinCos<T>>
[[nodiscard]] constexpr DirectQuadrature<T, C> clarke_park_transform(const ColVec<3, T>& abc, const S& sc) {
    return park_transform(clarke_transform<T, C>(abc), sc);
}

/**
 * @brief Transforms three phase quantities abc into the dq frame at an angle kept in turns, Clarke then Park.
 * @ingroup transforms
 *
 * @tparam C  Scaling convention (default amplitude-invariant)
 * @param abc   Phase quantities {a, b, c}
 * @param theta Rotor electrical angle, in turns, its sine and cosine taken with `sincos_turns`
 * @return dq components tagged with convention @p C
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
[[nodiscard]] constexpr DirectQuadrature<T, C> clarke_park_transform(const ColVec<3, T>& abc, TurnPhase<T> theta) {
    return park_transform(clarke_transform<T, C>(abc), sincos_turns(theta));
}

/**
 * @brief Transforms dq quantities back into three phases abc, inverse Park then inverse Clarke.
 * @ingroup transforms
 *
 * Maps rotor-frame quantities to three phases: the command side of an FOC loop. The convention is
 * the input type's, and the optional @p zero is the same scalar as `inverse_clarke_transform`
 * takes (default 0).
 *
 * @param dq    dq components
 * @param theta Rotor electrical angle [rad]
 * @param zero  Zero-sequence under the same convention as @p dq (default 0)
 * @return Phase quantities {a, b, c}
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr ColVec<3, T> inverse_park_clarke_transform(
    const DirectQuadrature<T, C>& dq, T theta, T zero = T{0}
) {
    return inverse_clarke_transform(inverse_park_transform(dq, theta), zero);
}

/**
 * @brief Transforms dq quantities back into three phases abc at the angle whose sine and cosine are already taken, inverse Park then inverse Clarke.
 * @ingroup transforms
 *
 * @param dq   dq components
 * @param sc   The sine and cosine of the rotor electrical angle, a named `SinCos` from `sincos` or `sincos_turns`
 * @param zero Zero-sequence under the same convention as @p dq (default 0)
 * @return Phase quantities {a, b, c}
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant, typename S>
    requires damp::same_as<S, SinCos<T>>
constexpr ColVec<3, T> inverse_park_clarke_transform(const DirectQuadrature<T, C>& dq, const S& sc, T zero = T{0}) {
    return inverse_clarke_transform(inverse_park_transform(dq, sc), zero);
}

/**
 * @brief Transforms dq quantities back into three phases abc at an angle kept in turns, inverse Park then inverse Clarke.
 * @ingroup transforms
 *
 * @param dq    dq components
 * @param theta Rotor electrical angle, in turns, its sine and cosine taken with `sincos_turns`
 * @param zero  Zero-sequence under the same convention as @p dq (default 0)
 * @return Phase quantities {a, b, c}
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
constexpr ColVec<3, T> inverse_park_clarke_transform(const DirectQuadrature<T, C>& dq, TurnPhase<T> theta, T zero = T{0}) {
    return inverse_clarke_transform(inverse_park_transform(dq, sincos_turns(theta)), zero);
}

/**
 * @brief Holds the instantaneous active power p and reactive power q of a three-phase set.
 * @ingroup transforms
 *
 * `instantaneous_power` gives it from αβ or dq voltages and currents; `abs()`, `arg()`, and
 * `power_factor()` give the apparent power S, the angle φ, and cos φ. With amplitude-invariant
 * operands it is in true three-phase watts and VAr.
 */
template<typename T = float>
struct InstantaneousPower {
    T p = {}; ///< [W] Instantaneous active (real) power.
    T q = {}; ///< [VAr] Instantaneous reactive (Akagi imaginary) power, positive for an inductive load.

    /** @brief Returns the apparent power S = √(p² + q²) [VA], the complex power's magnitude. */
    [[nodiscard]] constexpr T abs() const { return detail::plain_hypot(p, q); }

    /** @brief Returns the power-factor angle φ = atan2(q, p) [rad]. */
    [[nodiscard]] constexpr T arg() const { return damp::atan2(q, p); }

    /** @brief Returns the power factor cos φ = p / S, in [−1, 1] (0 where S = 0). */
    [[nodiscard]] constexpr T power_factor() const {
        const T s = abs();
        return s > T{0} ? p / s : T{0};
    }
};

/**
 * @brief Computes the instantaneous active and reactive power of αβ voltages and currents (Akagi's p–q theory).
 * @ingroup transforms
 *
 * From the αβ voltage and current vectors:
 * @f[
 *   p = k\,(v_\alpha i_\alpha + v_\beta i_\beta), \qquad
 *   q = k\,(v_\beta i_\alpha - v_\alpha i_\beta)
 * @f]
 * @f$ p @f$ is the real power transferred; @f$ q @f$ is the (Akagi) imaginary
 * power that circulates between phases without net transfer. The scale factor
 * @f$ k @f$ is fixed by the operands' convention: @f$ 3/2 @f$ for
 * amplitude-invariant, so the result is true three-phase watts and VAr, and @f$ 1 @f$
 * for power-invariant. Voltage and current must share that convention, which their types
 * enforce.
 *
 * @f$ q @f$ has the complex-power sign @f$ \operatorname{Im}(V I^*) @f$, positive
 * for an inductive load. The 1984 paper defines @f$ q @f$ with the opposite sign;
 * the sign here is the one used by Akagi, Watanabe, and Aredes (2007).
 *
 * @param v αβ voltages
 * @param i αβ currents, of the same convention
 * @return p [W] and q [VAr]
 *
 * @see "Instantaneous Power Theory and Applications to Power Conditioning"
 *      (Akagi, Watanabe, Aredes, 2007)
 * @see "Instantaneous Reactive Power Compensators Comprising Switching Devices without Energy
 *      Storage Components" (Akagi, Kanazawa, Nabae, 1984), IEEE Trans. Ind. Appl. IA-20(3)
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
[[nodiscard]] constexpr InstantaneousPower<T> instantaneous_power(const AlphaBeta<T, C>& v, const AlphaBeta<T, C>& i) {
    constexpr T k = detail::power_scale<T, C>;
    // Complex power S = k · V · conj(I); real part is P, imaginary part is Q.
    const AlphaBeta<T, C> s = v * i.conj();
    return {.p = k * s.alpha, .q = k * s.beta};
}

/**
 * @brief Computes the instantaneous active and reactive power of dq voltages and currents.
 * @ingroup transforms
 *
 * The rotor-frame form of `instantaneous_power` on αβ:
 * @f[
 *   p = k\,(v_d i_d + v_q i_q), \qquad q = k\,(v_q i_d - v_d i_q)
 * @f]
 * Equivalent to the αβ form (both are frame-invariant scalars); use whichever
 * frame the signals are already in. Convention (hence @f$ k @f$) comes from the
 * operands' type.
 */
template<typename T = float, Convention C = Convention::AmplitudeInvariant>
[[nodiscard]] constexpr InstantaneousPower<T> instantaneous_power(const DirectQuadrature<T, C>& v, const DirectQuadrature<T, C>& i) {
    constexpr T k = detail::power_scale<T, C>;
    // Complex power S = k · V · conj(I); real part is P, imaginary part is Q.
    const DirectQuadrature<T, C> s = v * i.conj();
    return {.p = k * s.d, .q = k * s.q};
}

/**
 * @brief Holds the zero-, positive-, and negative-sequence phasors of a three-phase set.
 * @ingroup transforms
 *
 * The Fortescue decomposition resolves an unbalanced set of three complex phasors
 * into three balanced sets: zero, positive, and negative sequence. Used for
 * unbalanced-grid / fault analysis and for sequence-domain current control.
 *
 * @tparam T Scalar type
 */
template<typename T = float>
struct SequenceComponents {
    complex<T> zero = {};     ///< Zero-sequence phasor V₀ (co-phasal)
    complex<T> positive = {}; ///< Positive-sequence phasor V₁ (abc rotation)
    complex<T> negative = {}; ///< Negative-sequence phasor V₂ (acb rotation)
};

/**
 * @brief Resolves three phase phasors into their zero-, positive-, and negative-sequence components (Fortescue).
 * @ingroup transforms
 *
 * Decomposes three complex phase phasors into zero/positive/negative sequence
 * with the operator @f$ a = e^{j2\pi/3} @f$:
 * @f[
 *   \begin{bmatrix} V_0 \\ V_1 \\ V_2 \end{bmatrix}
 *   = \frac{1}{3}
 *   \begin{bmatrix} 1 & 1 & 1 \\ 1 & a & a^2 \\ 1 & a^2 & a \end{bmatrix}
 *   \begin{bmatrix} V_a \\ V_b \\ V_c \end{bmatrix}
 * @f]
 *
 * @param abc Three-phase phasors {Va, Vb, Vc}
 * @return Sequence components {zero, positive, negative}
 *
 * @see https://en.wikipedia.org/wiki/Symmetrical_components
 * @see "Method of Symmetrical Co-ordinates Applied to the Solution of Polyphase Networks"
 *      (Fortescue, 1918), Trans. AIEE 37(2)
 */
template<typename T = float>
[[nodiscard]] constexpr SequenceComponents<T> symmetrical_components(const ColVec<3, complex<T>>& abc) {
    constexpr complex<T> a = detail::rotation_a<T>;   // a = e^{j120°}
    constexpr complex<T> a2 = detail::rotation_a2<T>; // a² = e^{j240°} = e^{−j120°}

    return {
        .zero = (abc[0] + abc[1] + abc[2]) / T{3},
        .positive = (abc[0] + (a * abc[1]) + (a2 * abc[2])) / T{3},
        .negative = (abc[0] + (a2 * abc[1]) + (a * abc[2])) / T{3},
    };
}

/**
 * @brief Recombines zero-, positive-, and negative-sequence components into three phase phasors.
 * @ingroup transforms
 *
 * Recombines sequence components back into phase phasors:
 * @f[
 *   \begin{bmatrix} V_a \\ V_b \\ V_c \end{bmatrix}
 *   = \begin{bmatrix} 1 & 1 & 1 \\ 1 & a^2 & a \\ 1 & a & a^2 \end{bmatrix}
 *   \begin{bmatrix} V_0 \\ V_1 \\ V_2 \end{bmatrix}
 * @f]
 *
 * @param s Sequence components {zero, positive, negative}
 * @return Three-phase phasors {Va, Vb, Vc}
 *
 * @see https://en.wikipedia.org/wiki/Symmetrical_components
 */
template<typename T = float>
constexpr ColVec<3, complex<T>> inverse_symmetrical_components(const SequenceComponents<T>& s) {
    constexpr complex<T> a = detail::rotation_a<T>;
    constexpr complex<T> a2 = detail::rotation_a2<T>;

    return {
        s.zero + s.positive + s.negative,
        s.zero + (a2 * s.positive) + (a * s.negative),
        s.zero + (a * s.positive) + (a2 * s.negative),
    };
}

} // namespace damp
