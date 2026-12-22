// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file margins.hpp
 * @brief design::loop_margins and design::Require: a designed law's gain, phase, and delay margins,
 *        its peak sensitivity, disk margin, and bandwidth on its plant, on a fixed frequency grid
 *
 * The loop is the one the firmware runs: the plant at the law's period, with the design's delays,
 * closed with the law's tick (the result's to_state_space()), broken at the plant's inputs. A
 * design given a Require computes these margins, carries them on its result (WithMargins), and is
 * refused with DesignStatus::margins_not_met when the loop misses one, so `static_assert(kRes)`
 * fails where a change of the plant erodes them. A design without one computes nothing and
 * returns the result it had.
 */

#include "damp/backend.hpp"
#include "damp/design/detail/law_loop.hpp"
#include "damp/design/detail/shown_modes.hpp"
#include "damp/design/fopdt.hpp"
#include "damp/design/measurement_filter.hpp" // IWYU pragma: export
#include "damp/design/options.hpp"
#include "damp/design/plant_model.hpp"
#include "damp/design/status.hpp"
#include "damp/detail/law.hpp"
#include "damp/math/complex.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"
#include "damp/matrix/solve.hpp"
#include "damp/systems/detail/law_block.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::design {

/**
 * @brief Refuses a design whose loop misses the margins given, with DesignStatus::margins_not_met.
 *
 * The design computes its loop's margins (design::loop_margins) on the plant it was designed on,
 * carries them on its result as `margins` (a WithMargins), and fails where one is short:
 * `static_assert(kRes)` and `Law<kRes, T>` then do not compile, so a change of the plant in review
 * that erodes the margins fails the build. Each field left out asks for nothing. The gain margin
 * holds both ways, the loop gain rising and falling, and on a law with several inputs every margin
 * holds at each input, loop-at-a-time (LoopMarginsResult).
 *
 * @code
 * constexpr double kTs = 1e-3; // [s]
 * constexpr auto kPid = design::pid(kPlant, kTs, design::LoopShape{.crossover = 40.0, .phase_margin = 55.0},
 *                                   design::Require{.phase_margin = 45, .gain_margin_db = 6, .Ms = 1.6});
 * static_assert(kPid); // fails, and says margins_not_met, where the loop has less
 * static constinit Law<kPid, float> law;
 * @endcode
 *
 * The margins are read on a fixed grid (design::loop_margins says how), so a resonance narrower
 * than the grid's spacing can hide between two of its points. On a step test's FOPDT the dead time
 * is exact, however many periods it spans (design::loop_margins on an FOPDT says how). A design
 * that has no plant to close its loop on (gains you have, a spec alone, a PR law, LoopShape at an
 * Ultimate) refuses a Require at compile time. A field that is not finite, or negative, is refused
 * with DesignStatus::invalid_parameter.
 */
struct Require {
    using option_kind = kind::Require;              ///< Design option kind
    double phase_margin{0};                         ///< Smallest phase margin [deg], in [0, 180); default 0 asks for none
    double gain_margin_db{0};                       ///< Smallest gain margin [dB], the gain rising and falling alike, ≥ 0; default 0 asks for none
    double delay_margin{0};                         ///< Smallest delay margin [s], the extra delay the loop holds, ≥ 0; default 0 asks for none
    double Ms{damp::numeric_limits<double>::max()}; ///< Largest peak sensitivity max|S|, linear, > 0 (1.4 to 2 is usual); default: none
    double disk_margin{0};                          ///< Smallest balanced disk margin α, ≥ 0 (gain and phase varying together); default 0 asks for none
};

/**
 * @brief Holds one loop's margins, broken at one plant input: gain, phase, and delay margins, the
 *        peak sensitivity, the balanced disk margin, and the bandwidth.
 *
 * A margin no crossing bounds is `numeric_limits<T>::max()`: a loop whose gain never crosses 1 has
 * no phase margin to lose, and one whose phase never reaches −180° no gain margin. A frequency is
 * in rad/s, and 0 where the quantity it locates is unbounded.
 */
template<typename T = double>
struct LoopMargins {
    T gain_margin_db{0};           ///< How far the loop gain can rise before the loop is unstable [dB]; max() where no rise makes it so
    T gain_reduction_margin_db{0}; ///< How far the loop gain can fall before the loop is unstable [dB], ≥ 0; max() where it can fall to 0
    T phase_crossover{0};          ///< [rad/s] Where the smaller of the two gain margins is read, L real and negative there

    T phase_margin{0};   ///< Phase the loop holds at its gain crossover [deg]: 180° − |∠L| where |L| = 1, lag or lead, the smallest of the crossings
    T gain_crossover{0}; ///< [rad/s] Where the phase margin is read
    T delay_margin{0};   ///< Extra delay the loop holds [s]: the lag 180° + ∠L that puts a crossover on −1, over its frequency, the smallest of the crossings

    T Ms{0};           ///< Peak sensitivity max|S| = 1/min|1 + L|, linear: the inverse of the Nyquist curve's closest approach to −1
    T Ms_frequency{0}; ///< [rad/s] Where |S| peaks

    T disk_margin{0};         ///< Balanced disk margin α = 2/max|S − T|: what the loop holds of the gain and the phase varying together
    T disk_gain_margin_db{0}; ///< Gain margin the disk holds, either way [dB]: 20·log₁₀((2 + α)/(2 − α)); max() for α ≥ 2
    T disk_phase_margin{0};   ///< Phase margin the disk holds [deg], with the gain varying too: 2·atan(α/2)

    T bandwidth{0}; ///< [rad/s] Where |S| first rises past 1/√2, feedback's bandwidth ω_B; 0 where |S| starts above it
};

/**
 * @brief Holds a law's loop margins at each plant input, loop-at-a-time, the worst of them, and
 *        whether the closed loop is stable.
 *
 * channel[i] is the loop broken at input i with the other inputs' loops closed: its loop
 * @f$ L_i = 1/S_{ii} - 1 @f$, @f$ S = (I + L)^{-1} @f$ the sensitivity at the plant's inputs, so it
 * holds for a change in that input's channel alone. The fields of the result itself are the worst
 * over the channels: the smallest of each margin, the largest Ms, and their frequencies where that
 * channel has them. A SISO law has one channel, which they repeat. The simultaneous (multiloop)
 * margin of a MIMO loop, a change in every channel at once, is a μ problem and is not computed: it
 * can be much smaller than every loop-at-a-time margin.
 *
 * @tparam N The plant's inputs, the law's commands
 * @tparam T Scalar
 */
template<size_t N, typename T = double>
struct [[nodiscard]] LoopMarginsResult : LoopMargins<T> {
    damp::array<LoopMargins<T>, N> channel{};                           ///< The margins at each plant input, the other loops closed
    bool                           stable{false};                       ///< The closed loop is stable, but for a mode the law's readings do not show that is at rest
    bool                           success{false};                      ///< status == DesignStatus::ok
    DesignStatus                   status{DesignStatus::not_converged}; ///< ok, or why the margins were not computed

    /** @brief True when the margins were computed (success). */
    [[nodiscard]] constexpr explicit operator bool() const { return success; }

    /** @brief Whether the margins were computed and meet every margin @p req asks for, at every input. */
    [[nodiscard]] constexpr bool meets(const Require& req) const {
        return success && !(this->phase_margin < static_cast<T>(req.phase_margin)) && !(this->gain_margin_db < static_cast<T>(req.gain_margin_db))
            && !(this->gain_reduction_margin_db < static_cast<T>(req.gain_margin_db)) && !(this->delay_margin < static_cast<T>(req.delay_margin))
            && !(this->disk_margin < static_cast<T>(req.disk_margin)) && !(static_cast<double>(this->Ms) > req.Ms);
    }
};

/**
 * @brief Holds a design's result and the margins its Require checked, `margins`: what a design given
 *        a Require returns.
 *
 * It is the result, so it deploys as one: `Law<kRes, T>`, a runtime built from it, and
 * `static_assert(kRes)` read the result, and `kRes.as<U>()` gives the result alone, in U. A design
 * without a Require returns its result as it was, which carries no margins and computes none.
 *
 * @tparam Result The design's result
 * @tparam N      The plant's inputs
 * @tparam T      Scalar
 */
template<typename Result, size_t N, typename T>
struct [[nodiscard]] WithMargins : Result {
    LoopMarginsResult<N, T> margins{}; ///< The loop's margins on the plant the design was on, which its Require checked
};

namespace detail {

// ---- the grid ---------------------------------------------------------------------------

inline constexpr size_t kMarginGridPoints = 256; ///< Frequencies of the grid, log-spaced: 32 a decade
inline constexpr size_t kMarginGridDecades = 8;  ///< Decades it spans, below the Nyquist frequency (discrete) or its top (continuous)
inline constexpr size_t kMarginRefineSteps = 48; ///< Cap on the Illinois or golden-section steps that refine one crossing or one peak

/** @brief Whether every field of @p req is in its domain: finite, ≥ 0, the phase margin below 180°, and Ms above 0. */
[[nodiscard]] constexpr bool require_valid(const Require& req) {
    return damp::finite_non_negative(req.phase_margin) && req.phase_margin < 180.0 && damp::finite_non_negative(req.gain_margin_db)
        && damp::finite_non_negative(req.delay_margin) && damp::finite_positive(req.Ms) && damp::finite_non_negative(req.disk_margin);
}

/** @brief A law that reads its plant as it is: no model of its own among what it reads. */
struct NoPredictor {};

/**
 * @brief What a Smith predictor adds to its primary's reading, ŷ − ŷ_d = E(z) u, its delay a power of
 *        z and not states
 *
 * @f[
 *   E(z) = \frac{b - b_{\mathrm{fresh}} z^{-d} - b_{\mathrm{stale}} z^{-d-1}}{z - a}
 * @f]
 * It is formed on 1 − z^{−d}, which keeps its digits at low frequency, where the two models agree and
 * the primary's integral multiplies their difference.
 */
template<typename T>
struct PredictedReading {
    using Cplx = damp::complex<T>; ///< The response's scalar

    T      a{0};       ///< The models' pole
    T      b{0};       ///< The delay-free model's gain on u_k
    T      b_fresh{0}; ///< The delayed model's gain on u_{k−d}
    T      b_stale{0}; ///< Its gain on u_{k−d−1}
    size_t whole{0};   ///< d, the delay's whole periods

    /** @brief E at @p z, @p held z⁻¹ and @p late z^{−d}. */
    [[nodiscard]] constexpr Cplx at(Cplx z, Cplx held, Cplx late) const {
        const Cplx one{T{1}, T{0}};
        const Cplx moved = ((one - late) * b_fresh) + ((one - (late * held)) * b_stale);
        return (moved + ((b - b_fresh) - b_stale)) / (z - a);
    }
};

/** @brief What the winding count reads of a loop beside L (InputLoop::at_polar). */
template<typename T>
struct OpenLoop {
    damp::complex<T> det{T{1}, T{0}}; ///< det(I − A/z) of the plant times the law's, to a positive factor
    T                inner{0};        ///< |C E|, a predictor's own loop, which its delay turns as the plant's turns L; 0 on another law
};

/**
 * @brief The loop at a law's plant inputs as a function of frequency: the plant x⁺ = A x + B u (ẋ on
 *        a continuous loop), what the law reads of it, z = S x + F u, and the law's feedback path K
 *        from z to u
 *
 * At ω the loop is @f$ L = -K(z)\,(S (zI - A)^{-1} B + F z^{-1})\,z^{-d} @f$, z = e^{jωT_s}: a
 * discrete reading is taken before the tick's command, so a feedthrough is of the command before,
 * and d whole periods of input delay that the plant does not hold as states (`whole`, an FOPDT's
 * dead time) multiply it. On a continuous loop z = jω, the feedthrough is F, and d is 0.
 *
 * A Smith predictor's K is in closed form too: with C its primary's response, which A_K to D_K then
 * are, and E its models' (PredictedReading), u = C (y + E u) gives @f$ K = C/(1 - C E) @f$.
 *
 * @tparam Own What the law adds to its reading from its own commands: NoPredictor, or a PredictedReading
 */
template<size_t NX, size_t NU, size_t NZ, size_t NC, typename T, typename Own = NoPredictor>
struct InputLoop {
    using Cplx = damp::complex<T>; ///< The response's scalar

    static constexpr bool kPredicts = !damp::is_same_v<Own, NoPredictor>; ///< The law is a Smith predictor's

    Matrix<NX, NX, T>    A{};      ///< The plant's A
    Matrix<NX, NU, Cplx> B{};      ///< The plant's B
    Matrix<NZ, NX, Cplx> S{};      ///< What the law reads of the state
    Matrix<NZ, NU, Cplx> F{};      ///< What it reads of the command, through a feedthrough
    Matrix<NC, NC, T>    AK{};     ///< The law's A
    Matrix<NC, NZ, Cplx> BK{};     ///< The law's B on what it reads (its references' columns left out)
    Matrix<NU, NC, Cplx> CK{};     ///< The law's C
    Matrix<NU, NZ, Cplx> DK{};     ///< The law's D on what it reads
    T                    Ts{0};    ///< The law's period (0: a continuous loop)
    size_t               whole{0}; ///< Whole periods of input delay the plant does not hold as states, z^{−whole} (0 on a continuous loop)

    [[no_unique_address]] Own own{}; ///< What the law adds to its reading, a predictor's

    /** @brief L(ω), NU × NU, or nullopt where ω is a pole of the plant or of the law. */
    [[nodiscard]] constexpr damp::optional<Matrix<NU, NU, Cplx>> at(T w) const {
        if (Ts != T{0}) {
            return at_polar(T{1}, T{1}, T{1}, w * Ts);
        }
        const Cplx one{T{1}, T{0}};
        return response(Cplx{T{0}, w}, one, one, one, nullptr);
    }

    /**
     * @brief L at z = r·e^{jθ} on a discrete loop, NU × NU, or nullopt where z is a pole of the
     *        plant or of the law; @p fade is r^{−whole}, @p own_fade the same of a predictor's whole periods,
     *        and @p open, where given, is what the winding count reads beside L
     */
    [[nodiscard]] constexpr damp::optional<Matrix<NU, NU, Cplx>> at_polar(T r, T fade, T own_fade, T theta, OpenLoop<T>* open = nullptr) const {
        const auto [sn, cs] = damp::sincos(theta);
        const auto delayed = [&](size_t periods, T faded) { // z^{−periods}
            if (periods == 0) {
                return Cplx{T{1}, T{0}};
            }
            const auto [sd, cd] = damp::sincos(theta * static_cast<T>(periods));
            return Cplx{faded * cd, -faded * sd};
        };
        const Cplx late = delayed(whole, fade);
        Cplx       own_late = late;
        if constexpr (kPredicts) {
            if (own.whole != whole) {
                own_late = delayed(own.whole, own_fade);
            }
        }
        return response(Cplx{r * cs, r * sn}, Cplx{cs / r, -sn / r}, late, own_late, open);
    }

private:
    /** @brief (zI − M)⁻¹ R, or nullopt where z is an eigenvalue of M; @p open, where given, is multiplied by det(I − M/z), to a positive factor, @p held z⁻¹. */
    template<size_t N, size_t K>
    [[nodiscard]] static constexpr damp::optional<Matrix<N, K, Cplx>> resolved(const Matrix<N, N, T>& M, const Matrix<N, K, Cplx>& R, Cplx z, Cplx held, OpenLoop<T>* open) {
        if (open != nullptr) {
            for (size_t i = 0; i < N; ++i) {
                open->det = open->det * held; // det(I − M/z) = z⁻ᴺ·det(zI − M)
            }
        }
        return mat::detail::resolvent_solved(M, R, z, open != nullptr ? &open->det : nullptr);
    }

    /** @brief L at the point @p z, the command before held as @p held (z⁻¹) and the plant's whole periods of delay as @p late (z^{−whole}), a predictor's as @p own_late; @p open as at_polar's. */
    [[nodiscard]] constexpr damp::optional<Matrix<NU, NU, Cplx>> response(Cplx z, Cplx held, Cplx late, Cplx own_late, OpenLoop<T>* open) const {
        Matrix<NZ, NU, Cplx> G = F * held;
        if constexpr (NX > 0) {
            const auto X = resolved(A, B, z, held, open);
            if (!X) {
                return damp::nullopt;
            }
            G = G + (S * (*X));
        }
        G = G * late;
        Matrix<NZ, NU, Cplx> in = G; // what goes through the law's block: the reading, or 1 for a predictor's C
        if constexpr (kPredicts) {
            static_assert(NU == 1 && NZ == 1, "A predictor's law has one reading and one command.");
            in(0, 0) = Cplx{T{1}, T{0}};
        }
        Matrix<NU, NU, Cplx> KG = DK * in;
        if constexpr (NC > 0) {
            const auto Y = resolved(AK, Matrix<NC, NU, Cplx>(BK * in), z, held, open);
            if (!Y) {
                return damp::nullopt;
            }
            KG = KG + (CK * (*Y));
        }
        if constexpr (kPredicts) {
            const Cplx inner = KG(0, 0) * own.at(z, held, own_late);
            const Cplx back = Cplx{T{1}, T{0}} - inner;
            const T    size = damp::max(damp::abs(back.real()), damp::abs(back.imag()));
            if (!damp::finite_positive(size)) {
                return damp::nullopt; // a pole of the predictor
            }
            if (open != nullptr) { // the primary's poles are in det already: now the models' a, and the loop the primary closes on them
                open->det = open->det * (Cplx{T{1}, T{0}} - (held * own.a)) * (back / size);
                open->inner = damp::abs(inner);
            }
            KG(0, 0) = (KG(0, 0) * G(0, 0)) / back;
        }
        return Matrix<NU, NU, Cplx>(-KG);
    }
};

/**
 * @brief The loop at each input of @p L, the others closed: L itself for one input, else
 *        @f$ 1/S_{ii} - 1 @f$, S = (I + L)⁻¹; nullopt where I + L is singular or an entry is not finite
 */
template<size_t N, typename T>
[[nodiscard]] constexpr damp::optional<damp::array<damp::complex<T>, N>> channel_loops(const Matrix<N, N, damp::complex<T>>& L) {
    using Cplx = damp::complex<T>;
    damp::array<Cplx, N> out{};
    if constexpr (N == 1) {
        out[0] = L(0, 0);
    } else {
        const auto I = Matrix<N, N, Cplx>::identity();
        const auto S = mat::solve(Matrix<N, N, Cplx>(I + L), I);
        if (!S) {
            return damp::nullopt;
        }
        for (size_t i = 0; i < N; ++i) {
            if (damp::abs((*S)(i, i)) == T{0}) {
                return damp::nullopt;
            }
            out[i] = (Cplx{T{1}, T{0}} / (*S)(i, i)) - Cplx{T{1}, T{0}};
        }
    }
    for (const auto& l : out) {
        if (!damp::isfinite(l.real()) || !damp::isfinite(l.imag())) {
            return damp::nullopt;
        }
    }
    return out;
}

/** @brief The phase margin at a crossover where the loop is @p L [deg]: the smallest change of phase, lag or lead, that puts L on −1, 180° − |∠L|. */
template<typename T>
[[nodiscard]] constexpr T phase_margin_deg(const damp::complex<T>& L) {
    return T{180} - damp::abs(damp::arg(L) * T{180} / damp::numbers::pi_v<T>);
}

/** @brief The lag that puts the loop @p L on −1 [rad], in [0, 2π): what a delay adds, 180° + ∠L. */
template<typename T>
[[nodiscard]] constexpr T lag_to_critical(const damp::complex<T>& L) {
    const T lag = damp::numbers::pi_v<T> + damp::arg(L); // in (0, 2π]
    return lag < T{2} * damp::numbers::pi_v<T> ? lag : T{0};
}

/**
 * @brief The root of @p f between @p lo and @p hi, where it has the values @p f_lo and @p f_hi of
 *        opposite signs, by the Illinois method: at most kMarginRefineSteps steps, fewer once the
 *        bracket is within a few ulps of ω or a value is 0
 * @see "An improved Pegasus method for root finding" (Dowell & Jarratt, 1971), BIT 11: the Illinois
 *      variant of regula falsi, which halves the value kept at an end that stays twice
 */
template<typename T, typename F>
[[nodiscard]] constexpr T root_between(const F& f, T lo, T hi, T f_lo, T f_hi) {
    T   root = lo + ((hi - lo) / T{2});
    int kept = 0; // +1: lo was kept last, −1: hi was
    for (size_t step = 0; step < kMarginRefineSteps; ++step) {
        if (hi - lo <= T{4} * eps<T>() * hi) {
            break;
        }
        root = ((lo * f_hi) - (hi * f_lo)) / (f_hi - f_lo);
        if (!(root > lo && root < hi)) {
            root = lo + ((hi - lo) / T{2}); // rounding left the bracket: bisect
        }
        const auto f_root = f(root);
        if (!f_root || *f_root == T{0}) {
            break;
        }
        if ((*f_root > T{0}) == (f_hi > T{0})) {
            hi = root;
            f_hi = *f_root;
            if (kept == 1) {
                f_lo /= T{2};
            }
            kept = 1;
        } else {
            lo = root;
            f_lo = *f_root;
            if (kept == -1) {
                f_hi /= T{2};
            }
            kept = -1;
        }
    }
    return root;
}

/** @brief A peak of a function of frequency and where it is. */
template<typename T>
struct Peak {
    T value{0};     ///< The peak
    T frequency{0}; ///< [rad/s] Where it is
};

/**
 * @brief The largest value of @p g on [lo, hi] by golden-section search, at most kMarginRefineSteps
 *        steps, fewer once the bracket is within √ε of ω (the value, flat at its peak, is then within
 *        ε of it), or @p best where none it sees is larger
 */
template<typename T, typename G>
[[nodiscard]] constexpr Peak<T> golden_max(const G& g, T lo, T hi, Peak<T> best) {
    const T    inv_phi = (damp::sqrt(T{5}) - T{1}) / T{2};
    const T    tol = damp::sqrt(eps<T>()) * hi;
    T          a = lo;
    T          b = hi;
    T          c = b - (inv_phi * (b - a));
    T          d = a + (inv_phi * (b - a));
    const auto value = [&](T w) {
        const auto v = g(w);
        if (v && *v > best.value) {
            best = Peak<T>{*v, w};
        }
        return v ? *v : T{-1};
    };
    T gc = value(c);
    T gd = value(d);
    for (size_t step = 0; step < kMarginRefineSteps; ++step) {
        if (b - a <= tol) {
            break;
        }
        if (gc > gd) {
            b = d;
            d = c;
            gd = gc;
            c = b - (inv_phi * (b - a));
            gc = value(c);
        } else {
            a = c;
            c = d;
            gc = gd;
            d = a + (inv_phi * (b - a));
            gd = value(d);
        }
    }
    return best;
}

/** @brief One channel's scan of the grid: its margins so far, its peaks, and the last point. */
template<typename T>
struct ChannelScan {
    LoopMargins<T>   m{};               ///< The margins found so far
    Peak<T>          sensitivity{};     ///< max |S| on the grid
    Peak<T>          disk{};            ///< max |S − 1/2| on the grid
    T                rise_frequency{0}; ///< [rad/s] Where the gain-rise margin is read
    T                fall_frequency{0}; ///< [rad/s] Where the gain-fall margin is read
    bool             banded{false};     ///< The bandwidth is found, or |S| started above 1/√2
    damp::complex<T> last{};            ///< L at the last point
    T                last_w{0};         ///< [rad/s] The last point
    bool             started{false};    ///< A point has been seen
};

/** @brief |S| = 1/|1 + L| and |S − 1/2| = |1 − L|/(2|1 + L|) at the loop's value @p L; nullopt where 1 + L = 0. */
template<typename T>
[[nodiscard]] constexpr damp::optional<damp::pair<T, T>> sensitivities(const damp::complex<T>& L) {
    const T one_plus = damp::abs(L + T{1});
    if (!(one_plus > T{0})) {
        return damp::nullopt;
    }
    return damp::pair<T, T>{T{1} / one_plus, damp::abs(T{1} - L) / (T{2} * one_plus)};
}

/** @brief A point of the Nyquist curve on the negative real axis, L = @p L at @p w: the gain change that puts it on −1. */
template<typename T>
constexpr void gain_crossing(ChannelScan<T>& s, const damp::complex<T>& L, T w) {
    const T g = damp::abs(L);
    if (!(g > T{0}) || !damp::isfinite(g)) {
        return;
    }
    const T db = T{20} * damp::log10(g);
    if (db <= T{0} && -db < s.m.gain_margin_db) {
        s.m.gain_margin_db = -db; // a rise by 1/|L| reaches −1
        s.rise_frequency = w;
    }
    if (db >= T{0} && db < s.m.gain_reduction_margin_db) {
        s.m.gain_reduction_margin_db = db; // a fall by 1/|L| reaches −1
        s.fall_frequency = w;
    }
}

/** @brief The peaks of a channel with its |S| and |S − 1/2| at @p w, @p st (sensitivities; none on a closed-loop pole). */
template<typename T>
constexpr void peak_point(ChannelScan<T>& s, const damp::optional<damp::pair<T, T>>& st, T w) {
    if (st && st->first > s.sensitivity.value) {
        s.sensitivity = Peak<T>{st->first, w};
    }
    if (st && st->second > s.disk.value) {
        s.disk = Peak<T>{st->second, w};
    }
}

/**
 * @brief One grid point of channel @p i, its loop @p L at @p w: the crossings since the last point,
 *        each refined on @p at (the channel's loop at a frequency), and the peaks
 */
template<typename T, typename At>
constexpr void scan_point(ChannelScan<T>& s, const At& at, T w, const damp::complex<T>& L) {
    const auto st = sensitivities(L);
    if (!st) {
        return; // a closed-loop pole on the contour: no point here
    }
    const T kBand = T{1} / damp::sqrt(T{2});
    peak_point(s, st, w);
    if (!s.started) {
        s.banded = !(st->first < kBand); // |S| starts above 1/√2: feedback attenuates at no frequency of the grid
    } else {
        const auto mag = [&](T x) -> damp::optional<T> {
            const auto l = at(x);
            return l ? damp::optional<T>{damp::abs(*l) - T{1}} : damp::nullopt;
        };
        const auto im = [&](T x) -> damp::optional<T> {
            const auto l = at(x);
            return l ? damp::optional<T>{l->imag()} : damp::nullopt;
        };
        const T m_last = damp::abs(s.last) - T{1};
        if ((m_last >= T{0}) != (damp::abs(L) - T{1} >= T{0})) { // a gain crossover
            const T    wc = root_between(mag, s.last_w, w, m_last, damp::abs(L) - T{1});
            const auto Lc = at(wc);
            if (Lc) {
                const T pm = phase_margin_deg(*Lc);
                if (pm < s.m.phase_margin) {
                    s.m.phase_margin = pm;
                    s.m.gain_crossover = wc;
                }
                s.m.delay_margin = damp::min(s.m.delay_margin, lag_to_critical(*Lc) / wc);
            }
        }
        if ((s.last.imag() >= T{0}) != (L.imag() >= T{0})) { // the curve crosses the real axis
            const T    wp = root_between(im, s.last_w, w, s.last.imag(), L.imag());
            const auto Lp = at(wp);
            if (Lp && Lp->real() < T{0}) {
                gain_crossing(s, *Lp, wp);
            }
        }
        if (!s.banded && !(st->first < kBand)) { // |S| rises past 1/√2
            const auto band = [&](T x) -> damp::optional<T> {
                const auto l = at(x);
                const auto sx = l ? sensitivities(*l) : damp::nullopt;
                return sx ? damp::optional<T>{sx->first - kBand} : damp::nullopt;
            };
            const auto s_last = sensitivities(s.last);
            s.m.bandwidth = s_last ? root_between(band, s.last_w, w, s_last->first - kBand, st->first - kBand) : w;
            s.banded = true;
        }
    }
    s.last = L;
    s.last_w = w;
    s.started = true;
}

/**
 * @brief The margins of one channel once the grid is scanned: its peaks refined about their grid
 *        points (golden_max over the neighbours, @p ratio apart, within [lo, hi]), the disk's
 *        margins from its peak, and the frequency of the smaller gain margin
 */
template<typename T, typename At>
[[nodiscard]] constexpr LoopMargins<T> finish_channel(ChannelScan<T> s, const At& at, T lo, T hi, T ratio) {
    const auto around = [&](const Peak<T>& p, auto pick) {
        if (!(p.frequency > T{0})) {
            return p; // at ω = 0: nothing to refine
        }
        const auto g = [&](T x) -> damp::optional<T> {
            const auto l = at(x);
            const auto sx = l ? sensitivities(*l) : damp::nullopt;
            return sx ? damp::optional<T>{pick(*sx)} : damp::nullopt;
        };
        return golden_max(g, damp::max(lo, p.frequency / ratio), damp::min(hi, p.frequency * ratio), p);
    };
    const Peak<T>  ms = around(s.sensitivity, [](const damp::pair<T, T>& v) { return v.first; });
    const Peak<T>  dk = around(s.disk, [](const damp::pair<T, T>& v) { return v.second; });
    LoopMargins<T> m = s.m;
    m.Ms = ms.value;
    m.Ms_frequency = ms.frequency;
    constexpr T kMax = damp::numeric_limits<T>::max();
    m.disk_margin = dk.value > T{0} ? T{1} / dk.value : kMax;
    m.disk_gain_margin_db = m.disk_margin < T{2} ? T{20} * damp::log10((T{2} + m.disk_margin) / (T{2} - m.disk_margin)) : kMax;
    m.disk_phase_margin = m.disk_margin < kMax ? T{2} * damp::atan(m.disk_margin / T{2}) * T{180} / damp::numbers::pi_v<T> : T{180};
    m.phase_crossover = (m.gain_margin_db <= m.gain_reduction_margin_db) ? s.rise_frequency : s.fall_frequency;
    return m;
}

/**
 * @brief The margins of the loop @p loop (InputLoop) at each of its N inputs, on kMarginGridPoints
 *        frequencies log-spaced over the kMarginGridDecades up to @p w_hi, at ω = 0, and on a
 *        discrete loop at @p w_hi, z = −1
 *
 * L is real at z = −1, so a negative one is a crossing of the negative real axis, which the sign of
 * Im L, all rounding there, does not show: a pole leaves the unit circle at −1 at that gain. The
 * grid's last point is then √ε short of w_hi, near enough to leave no crossover between the two and
 * far enough for Im L to have its sign.
 *
 * Between two points of the grid a gain crossover (|L| crossing 1), a crossing of the negative real
 * axis (Im L changing sign with Re L < 0 there), and the bandwidth are each found by the Illinois
 * method (root_between), and
 * each peak, |S| and |S − 1/2|, is refined by golden-section search about its grid point: the work
 * is bounded by the grid and kMarginRefineSteps, whatever the loop. Each margin is the smallest of
 * the crossings, so a loop that crosses more than once reports its critical one. The result's own
 * fields are the worst over the channels. Its stability is the caller's.
 */
template<size_t N, typename T, typename Loop>
[[nodiscard]] constexpr LoopMarginsResult<N, T> margins_over(const Loop& loop, T w_hi) {
    using Cplx = damp::complex<T>;
    constexpr T                    kMax = damp::numeric_limits<T>::max();
    damp::array<ChannelScan<T>, N> scans{};
    for (auto& s : scans) {
        s.m.gain_margin_db = kMax;
        s.m.gain_reduction_margin_db = kMax;
        s.m.phase_margin = kMax;
        s.m.delay_margin = kMax;
    }
    const auto loops_at = [&](T w) -> damp::optional<damp::array<Cplx, N>> {
        const auto L = loop.at(w);
        return L ? channel_loops<N, T>(*L) : damp::nullopt;
    };

    //! A real L, at ω = 0 and at z = −1: on the negative axis a gain crossing, and the peaks' value there.
    const auto real_point = [&](T w) {
        const auto c = loops_at(w);
        for (size_t i = 0; c && i < N; ++i) {
            const Cplx L = (*c)[i];
            if (L.real() < T{0}) {
                gain_crossing(scans[i], Cplx{L.real(), T{0}}, w);
            }
            peak_point(scans[i], sensitivities(L), w);
        }
    };
    real_point(T{0});

    constexpr T ratio = static_cast<T>(damp::pow(10.0, kMarginGridDecades / static_cast<double>(kMarginGridPoints - 1)));
    const T     w_lo = w_hi * static_cast<T>(damp::pow(10.0, -static_cast<double>(kMarginGridDecades)));
    const bool  sampled = loop.Ts != T{0};
    const T     w_end = sampled ? w_hi * (T{1} - damp::sqrt(eps<T>())) : w_hi;
    T           w_k = w_lo;
    for (size_t k = 0; k < kMarginGridPoints; ++k, w_k *= ratio) {
        const T    w = (k + 1 == kMarginGridPoints) ? w_end : w_k;
        const auto c = loops_at(w);
        if (!c) {
            continue; // a pole on the contour: no point here
        }
        for (size_t i = 0; i < N; ++i) {
            const auto at = [&](T x) -> damp::optional<Cplx> {
                const auto l = loops_at(x);
                return l ? damp::optional<Cplx>{(*l)[i]} : damp::nullopt;
            };
            scan_point(scans[i], at, w, (*c)[i]);
        }
    }
    if (sampled) {
        real_point(w_hi);
    }

    LoopMarginsResult<N, T> out{};
    for (size_t i = 0; i < N; ++i) {
        const auto at = [&](T x) -> damp::optional<Cplx> {
            const auto l = loops_at(x);
            return l ? damp::optional<Cplx>{(*l)[i]} : damp::nullopt;
        };
        out.channel[i] = finish_channel(scans[i], at, w_lo, w_hi, ratio);
    }

    //! The worst channel of each.
    LoopMargins<T>& worst = out;
    worst = out.channel[0];
    for (size_t i = 1; i < N; ++i) {
        const LoopMargins<T>& c = out.channel[i];
        if (c.gain_margin_db < worst.gain_margin_db || c.gain_reduction_margin_db < worst.gain_reduction_margin_db) {
            worst.phase_crossover = c.phase_crossover;
        }
        worst.gain_margin_db = damp::min(worst.gain_margin_db, c.gain_margin_db);
        worst.gain_reduction_margin_db = damp::min(worst.gain_reduction_margin_db, c.gain_reduction_margin_db);
        if (c.phase_margin < worst.phase_margin) {
            worst.phase_margin = c.phase_margin;
            worst.gain_crossover = c.gain_crossover;
        }
        worst.delay_margin = damp::min(worst.delay_margin, c.delay_margin);
        if (c.Ms > worst.Ms) {
            worst.Ms = c.Ms;
            worst.Ms_frequency = c.Ms_frequency;
        }
        if (c.disk_margin < worst.disk_margin) {
            worst.disk_margin = c.disk_margin;
            worst.disk_gain_margin_db = c.disk_gain_margin_db;
            worst.disk_phase_margin = c.disk_phase_margin;
        }
        worst.bandwidth = damp::min(worst.bandwidth, c.bandwidth);
    }
    return out;
}

// ---- a loop with a dead time ------------------------------------------------------------

inline constexpr size_t kWindingEvaluations = 32768; ///< Cap on the loop's evaluations that count its encirclements
inline constexpr size_t kDeadPeriods = 1048576;      ///< Longest dead time, in periods, whose loop margins_on_fopdt measures

/**
 * @brief Whether the SISO discrete loop @p loop closes stable: nullopt where the count did not
 *        finish within kWindingEvaluations
 *
 * By the argument principle, on the circle |z| = r just outside the unit circle:
 * @f[
 *   f(z) = (1 + L(z))\,\det(I - A/z)\,\det(I - A_K/z) = \prod_i (1 - \lambda_i/z),
 * @f]
 * λᵢ the closed loop's poles, the delay's among them, winds about 0 clockwise once for each of them
 * outside the circle, so the closed loop is stable where f does not wind. The determinants cancel
 * the poles of 1 + L: neither those outside the circle, an unstable plant's, nor those on it, a
 * law's integrator or resonance, turn f, and none is counted. The solves of L give them. A mode
 * that L does not show is still among the λᵢ. A Smith predictor's determinant is its primary's times
 * (1 − a/z)(1 − C E), its models' pole and the loop the primary closes on them, its delay among that
 * loop's poles, so f counts every pole of the whole loop, the predictor's own included, though none
 * of the delay is a state. The second model repeats the pole a, which has to be inside. The radius,
 * @f$ r = 1 + 64\varepsilon @f$, puts a law's integrator inside the contour, so no indentation is
 * needed, and holds a closed-loop pole within 64ε of the unit circle as stable. The winding is
 * twice the phase f gains from θ = 0 to π, f real at both ends. The steps are log-spaced in θ,
 * 32 a decade from r − 1 to π; where |L| > 1/2, or a predictor's |C E|, at either end of a step the
 * delay's z^{−d} turns f by d·Δθ, and the step is cut so that it turns at most π/8, and a step over which f turns
 * more than a quarter turn is halved until it does not: past a pole at a distance δ from the
 * circle the steps shrink to about δ, so which side of the circle it is on is read, not guessed.
 *
 * @see "Feedback Systems" (Åström & Murray, 2008), §9.2 (the Nyquist criterion and the argument principle)
 */
template<size_t NX, size_t NU, size_t NZ, size_t NC, typename T, typename Own>
[[nodiscard]] constexpr damp::optional<bool> closes_stable(const InputLoop<NX, NU, NZ, NC, T, Own>& loop) {
    using Cplx = damp::complex<T>;
    struct Point {
        Cplx f{};          ///< f at a point of the contour, to a positive factor
        bool large{false}; ///< |L| > 1/2 there, or a predictor's own loop is
    };
    constexpr T pi = damp::numbers::pi_v<T>;
    constexpr T beyond = T{64} * eps<T>();
    constexpr T r = T{1} + beyond;
    const auto  faded = [](size_t periods) { return damp::exp(-static_cast<T>(periods) * beyond); }; // r^{−periods}
    const T     fade = faded(loop.whole);
    T           own_fade{1};
    size_t      longest = loop.whole;
    if constexpr (InputLoop<NX, NU, NZ, NC, T, Own>::kPredicts) {
        if (!(damp::abs(loop.own.a) < T{1})) {
            return false; // the delay-free model's pole, which the loop drives and does not hold
        }
        own_fade = faded(loop.own.whole);
        longest = damp::max(longest, loop.own.whole);
    }
    const auto point_at = [&](T theta) -> damp::optional<Point> {
        OpenLoop<T> open{};
        const auto  L = loop.at_polar(r, fade, own_fade, theta, &open);
        if (!L) {
            return damp::nullopt;
        }
        const Cplx back = Cplx{T{1}, T{0}} + (*L)(0, 0);
        const T    size = damp::max(damp::abs(back.real()), damp::abs(back.imag()));
        if (!damp::finite_positive(size)) {
            return damp::nullopt;
        }
        return Point{.f = (back / size) * open.det, .large = damp::abs((*L)(0, 0)) > T{0.5} || open.inner > T{0.5}};
    };
    auto prev = point_at(T{0});
    if (!prev) {
        return damp::nullopt;
    }
    constexpr T grid = static_cast<T>(damp::pow(10.0, 1.0 / 32.0) - 1.0); // of θ: 32 steps a decade
    const T     late = longest > 0 ? (pi / T{8}) / static_cast<T>(longest) : pi;
    T           theta{0};
    T           step = beyond;
    T           turned{0};
    for (size_t evaluations = 1; theta < pi; ++evaluations) {
        if (evaluations >= kWindingEvaluations) {
            return damp::nullopt;
        }
        const bool last = !(theta + step < pi);
        const T    to = last ? pi : theta + step;
        const auto next = point_at(to);
        if (!next) {
            return damp::nullopt;
        }
        if (next->large && step > late) {
            if (!(step / late < static_cast<T>(kWindingEvaluations))) {
                return damp::nullopt; // the delay's turns alone are past the cap
            }
            step = late;
            continue;
        }
        const T gained = damp::arg(next->f * damp::conj(prev->f));
        if (damp::abs(gained) > pi / T{2} && step > T{8} * eps<T>() * to) {
            step /= T{2};
            continue;
        }
        turned += gained;
        theta = to;
        prev = next;
        step = damp::min(T{2} * step, grid * theta);
        step = next->large ? damp::min(step, late) : step;
    }
    return damp::abs(turned) < pi / T{2}; // a multiple of π, −π for each pole outside
}

/** @brief The largest row sum of |M|, ‖M‖∞: a bound on the magnitude of its eigenvalues. */
template<size_t R, size_t C, typename T>
[[nodiscard]] constexpr T row_norm(const Matrix<R, C, T>& M) {
    T out{0};
    for (size_t i = 0; i < R; ++i) {
        T row{0};
        for (size_t j = 0; j < C; ++j) {
            row += damp::abs(M(i, j));
        }
        out = damp::max(out, row);
    }
    return out;
}

/** @brief What a law reads of its plant, z = S x + F u: the plant's state, or its outputs and their feedthrough. */
template<size_t NZ, size_t NX, size_t NU, typename T>
struct LoopReadings {
    Matrix<NZ, NX, T> S{}; ///< Of the state
    Matrix<NZ, NU, T> F{}; ///< Of the command, through a feedthrough
};

/** @brief What the law of the design @p R reads of the plant @p sys, @p NZ readings: the state where it reads its model's (InnerLaw::reads_state), else every output. */
template<typename R, size_t NZ, size_t NX, size_t NU, size_t NY, typename T>
[[nodiscard]] constexpr LoopReadings<NZ, NX, NU, T> loop_readings(const StateSpace<NX, NU, NY, T>& sys) {
    LoopReadings<NZ, NX, NU, T> out{};
    if constexpr (InnerLaw<R>::reads_state) {
        static_assert(NZ == NX, "The law reads the state of its model: give loop_margins the plant it was designed on and the same InputDelay.");
        out.S = Matrix<NZ, NX, T>::identity();
    } else {
        static_assert(NZ == NY, "The law reads another number of outputs than the plant has: give loop_margins the plant it was designed on.");
        out.S = sys.C;
        out.F = sys.D;
    }
    return out;
}

/** @brief A law as its loop's response takes it (loop_law): a block of states from [r; z] to u, and what it adds to its reading (InputLoop's Own). */
template<typename Block, typename Own>
struct LoopLaw {
    Block                     block{}; ///< The result's to_state_space(), or a predictor's primary's
    [[no_unique_address]] Own own{};   ///< NoPredictor, or a predictor's PredictedReading
};

/** @brief The law of the design @p res for its loop's response: its block, or a Smith predictor's primary and its models in closed form, whatever its delay. */
template<typename R>
[[nodiscard]] constexpr auto loop_law(const R& res) {
    if constexpr (predictor_result<R>) {
        using T = damp::remove_cvref_t<decltype(res.a)>;
        LoopLaw<damp::remove_cvref_t<decltype(res.pid.to_state_space())>, PredictedReading<T>> out{
            .block = res.pid.to_state_space(),
            .own = {.a = res.a, .b = res.b, .b_fresh = res.b_fresh, .b_stale = res.b_stale, .whole = res.delay_samples},
        };
        out.block.Ts = res.Ts;
        return out;
    } else {
        return LoopLaw<damp::remove_cvref_t<decltype(res.to_state_space())>, NoPredictor>{.block = res.to_state_space()};
    }
}

/** @brief The block of the law of @p res with every state it has, which a certificate by eigenvalues closes: @p law's own. */
template<typename R, typename Block>
[[nodiscard]] constexpr const Block& all_states(const R& /*res*/, const LoopLaw<Block, NoPredictor>& law) {
    return law.block;
}

/** @brief A Smith predictor's block with every state it has, its models and its delay among them. */
template<typename R, typename Block, typename T>
[[nodiscard]] constexpr auto all_states(const R& res, const LoopLaw<Block, PredictedReading<T>>& /*law*/) {
    return res.to_state_space();
}

/** @brief What margins_of_loop knows of its plant by its form. */
enum class LoopPlant : uint8_t {
    any, ///< Nothing: it may feed the command through, or have modes its reading does not show
    lag, ///< An FOPDT's sampled lag, a filter after it on a predictor's: no feedthrough, and no mode at rest that its reading does not show
};

/**
 * @brief The margins of the design @p res, its law @p law (loop_law, its first NR inputs its
 *        references), on the plant @p sys at the law's period, broken at the plant's inputs
 *
 * The law reads the plant's state where @p R reads its model's state (InnerLaw::reads_state), else
 * every output. Refused with not_stabilizable where the closed loop does not hold what the law
 * reads (holds_what_it_reads), and with invalid_parameter where a continuous loop reads an output
 * with a feedthrough, which forms an algebraic loop.
 */
template<LoopPlant Plant = LoopPlant::any, typename R, size_t NX, size_t NU, size_t NY, size_t NC, size_t NB, typename T, typename Own>
[[nodiscard]] constexpr LoopMarginsResult<NU, T>
margins_of_loop(const StateSpace<NX, NU, NY, T>& sys, const R& res, const LoopLaw<StateSpace<NC, NB, NU, T>, Own>& loop_block, size_t whole = 0) {
    using Out = LoopMarginsResult<NU, T>;
    using Cplx = damp::complex<T>;
    constexpr size_t NR = InnerLaw<R>::references;
    constexpr size_t NZ = NB - NR;
    const auto       readings = loop_readings<R, NZ>(sys);
    const auto&      S = readings.S;
    const auto&      F = readings.F;
    const auto&      law = loop_block.block;
    const bool       continuous = law.Ts == T{0};

    const InputLoop<NX, NU, NZ, NC, T, Own> loop{
        .A = sys.A,
        .B = damp::as<Cplx>(sys.B),
        .S = damp::as<Cplx>(S),
        .F = damp::as<Cplx>(F),
        .AK = law.A,
        .BK = damp::as<Cplx>(Matrix<NC, NZ, T>(mat::block<NC, NZ>(law.B, 0, NR))),
        .CK = damp::as<Cplx>(law.C),
        .DK = damp::as<Cplx>(Matrix<NU, NZ, T>(mat::block<NU, NZ>(law.D, 0, NR))),
        .Ts = law.Ts,
        .whole = whole,
        .own = loop_block.own,
    };

    //! Nominal stability: the closed loop, the last command a state where a reading feeds it through;
    //! with whole periods of delay outside the plant's states, or a predictor's on an FOPDT, the
    //! encirclements of −1.
    constexpr bool kCounted = Plant == LoopPlant::lag && predictor_result<R>;
    bool           stable = false;
    if (kCounted || whole > 0) {
        if constexpr (NU == 1) {
            const auto closes = closes_stable(loop);
            if (!closes) {
                return refused<Out>(DesignStatus::not_converged);
            }
            stable = *closes;
        } else {
            return refused<Out>(DesignStatus::invalid_parameter); // a dead time is an FOPDT's, one input
        }
    } else if constexpr (Plant == LoopPlant::lag) {
        stable = stability::detail::poles_within(closed_on<NR>(sys.A, sys.B, S, law).A, T{1});
    } else if (const bool fed = !mat::all_of(F, [](T v) { return v == T{0}; }); continuous) {
        if (fed || siso_law_result<R>) {
            return refused<Out>(DesignStatus::invalid_parameter);
        }
        if constexpr (!siso_law_result<R>) { // a SISO law has a period
            stable = holds_what_it_reads<HiddenModes::at_rest, NR, TimeDomain::continuous>(sys.A, sys.B, S, law);
        }
    } else if (!siso_law_result<R> && !fed) {
        stable = holds_what_it_reads<HiddenModes::at_rest, NR>(sys.A, sys.B, S, law);
    } else { // a SISO law's own certificate (held_command_certificate), so its design and its margins share one
        const auto held = held_command_model(StateSpace<NX, NU, NZ, T>{.A = sys.A, .B = sys.B, .C = S, .D = F, .Ts = law.Ts});
        stable = holds_what_it_reads<HiddenModes::at_rest, NR>(held.A, held.B, held.C, all_states(res, loop_block));
    }
    if (!stable) {
        return refused<Out>(DesignStatus::not_stabilizable);
    }

    //! The grid: up to the Nyquist frequency, or on a continuous loop a decade past a bound on its poles'.
    T w_hi = continuous ? T{0} : damp::numbers::pi_v<T> / law.Ts;
    if (continuous) {
        const auto closed = closed_on<NR>(sys.A, sys.B, S, law);
        w_hi = T{10} * damp::max(damp::max(row_norm(sys.A), row_norm(law.A)), row_norm(closed.A));
        if (!damp::finite_positive(w_hi)) {
            w_hi = T{1};
        }
    }
    Out out = margins_over<NU>(loop, w_hi);
    out.stable = true;
    set_status(out, DesignStatus::ok);
    return out;
}

/**
 * @brief The margins of the design @p res on the plant @p sys (a StateSpace), its delays and the
 *        filter on its reading among @p opts: sampled at the law's period, or as given for a continuous law on a continuous plant
 *
 * Refused with the design's status where it failed, with invalid_sample_time where the periods do
 * not agree (plant_at_inner_period) or a continuous law is given a discrete plant, a delay, or a filter,
 * and with margins_of_loop's statuses.
 */
template<typename R, size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename... Opts>
[[nodiscard]] constexpr LoopMarginsResult<NU, T> margins_on_plant(const StateSpace<NX, NU, NY, T, NW, NV>& sys, const R& res, const Opts&... opts) {
    using Out = LoopMarginsResult<NU, T>;
    if (!res.success) {
        return refused<Out>(res.status);
    }
    const auto law = loop_law(res);
    const T    Ts = law.block.Ts;
    if (Ts == T{0}) {
        constexpr bool kSampled = option_count<kind::InputDelay, Opts...> + option_count<kind::OutputDelay, Opts...> + option_count<kind::MeasurementFilter, Opts...> > 0;
        if (kSampled || sys.Ts != T{0}) {
            return refused<Out>(DesignStatus::invalid_sample_time);
        }
        return margins_of_loop(StateSpace<NX, NU, NY, T>{.A = sys.A, .B = sys.B, .C = sys.C, .D = sys.D, .Ts = sys.Ts}, res, law);
    }
    const auto sampled = plant_at_inner_period(sys, Ts, opts...);
    if (sampled.status != DesignStatus::ok) {
        return refused<Out>(sampled.status);
    }
    return margins_of_loop(sampled.law, res, law);
}

/** @brief The result a design with the options @p Opts returns for its result @p R on a plant of @p NU inputs: WithMargins with a Require among them, else R. */
template<typename R, size_t NU, typename T, typename... Opts>
using required_t = damp::conditional_t<(option_count<kind::Require, Opts...> > 0), WithMargins<R, NU, T>, R>;

/**
 * @brief The design @p res as its options @p opts ask: itself without a Require; with one, the
 *        margins @p measure returns carried, and the design refused with invalid_parameter for a
 *        Require out of its domain, the margins' status where they were not computed, or
 *        margins_not_met where the loop misses one
 */
template<size_t NU, typename T, typename R, typename Measure, typename... Opts>
[[nodiscard]] constexpr required_t<R, NU, T, Opts...> required_by(const R& res, const Measure& measure, const Opts&... opts) {
    if constexpr (option_count<kind::Require, Opts...> == 0) {
        static_cast<void>(measure);
        (static_cast<void>(opts), ...);
        return res;
    } else {
        WithMargins<R, NU, T> out{};
        static_cast<R&>(out) = res;
        if (!res.success) {
            return out;
        }
        const Require req = the<kind::Require>(opts...);
        if (!require_valid(req)) {
            set_status(out, DesignStatus::invalid_parameter);
            return out;
        }
        out.margins = measure();
        if (!out.margins.success) {
            set_status(out, out.margins.status);
        } else if (!out.margins.meets(req)) {
            set_status(out, DesignStatus::margins_not_met);
        }
        return out;
    }
}

/**
 * @brief The design @p res as its options @p opts ask (required_by), its margins measured on the
 *        plant @p sys with the delays among @p opts (margins_on_plant)
 */
template<size_t NX, size_t NU, size_t NY, typename T, size_t NW, size_t NV, typename R, typename... Opts>
[[nodiscard]] constexpr required_t<R, NU, T, Opts...> required(const StateSpace<NX, NU, NY, T, NW, NV>& sys, const R& res, const Opts&... opts) {
    if constexpr (option_count<kind::Require, Opts...> == 0) {
        static_cast<void>(sys);
        (static_cast<void>(opts), ...);
        return res;
    } else {
        constexpr size_t NZ = law_shape<R>::NU - InnerLaw<R>::references;
        constexpr bool   kFits = law_shape<R>::NY == NU && (InnerLaw<R>::reads_state || NZ == NY); // else the design refused its call at compile time
        if constexpr (!kFits) {
            WithMargins<R, NU, T> out{};
            static_cast<R&>(out) = res;
            return out;
        } else {
            return required_by<NU, T>(res, [&] { return margins_on_plant(sys, res, opts...); }, opts...);
        }
    }
}

/** @brief The lag of the FOPDT @p model without its dead time, K/(τs + 1), as a continuous StateSpace. */
template<typename T>
[[nodiscard]] constexpr StateSpace<1, 1, 1, T> fopdt_lag(const FOPDT<T>& model) {
    return StateSpace<1, 1, 1, T>{.A = Matrix<1, 1, T>{{T{-1} / model.tau}}, .B = Matrix<1, 1, T>{{model.K / model.tau}}, .C = Matrix<1, 1, T>{{T{1}}}};
}

/**
 * @brief The lag of the FOPDT @p model sampled at @p Ts by a zero-order hold, its input @p fraction
 *        of a period late: the state, then the command before, as discretize's InputDelay<1> samples
 *        fopdt_lag, in closed form, which needs no matrix exponential
 *
 * Over a period the input is u(k−1) until the fraction φ, then u(k): with
 * @f$ g(t) = 1 - e^{-t/\tau} @f$, x⁺ = (1 − g(Ts)) x + K (1 − g(Ts − φ)) g(φ) u(k−1) + K g(Ts − φ) u(k).
 */
template<typename T>
[[nodiscard]] constexpr StateSpace<2, 1, 1, T> sampled_lag(const FOPDT<T>& model, T Ts, T fraction) {
    const auto reach = [&](T t) { return (t / model.tau) * one_minus_exp_neg_over_x(t / model.tau); };
    const T    fresh = reach(Ts - fraction);
    return StateSpace<2, 1, 1, T>{
        .A = Matrix<2, 2, T>{{damp::exp(-Ts / model.tau), model.K * (T{1} - fresh) * reach(fraction)}, {T{0}, T{0}}},
        .B = Matrix<2, 1, T>{{model.K * fresh}, {T{1}}},
        .C = Matrix<1, 2, T>{{T{1}, T{0}}},
        .Ts = Ts,
    };
}

/**
 * @brief The margins of the design @p res on the FOPDT @p model behind the dead time @p dead [s]
 *        (its L and the loop's InputDelay), read through @p filter (NoFilter: none): K/(τs + 1) sampled at the law's period with the
 *        fraction of a period exact (sampled_lag, or filtered_model's InputDelay), and z^{−d} for the d whole periods
 *
 * The whole periods are no states of the loop, so a long dead time costs no larger matrices:
 * stability is counted by closes_stable. Refused with the design's status where it failed, with
 * invalid_parameter for a model or a dead time out of its domain or a dead time of more than
 * kDeadPeriods periods, and with margins_of_loop's statuses.
 */
template<typename R, typename T, typename Filter = NoFilter>
[[nodiscard]] constexpr LoopMarginsResult<1, T> margins_on_fopdt(const FOPDT<T>& model, T dead, const R& res, const Filter& filter = {}) {
    using Out = LoopMarginsResult<1, T>;
    if (!res.success) {
        return refused<Out>(res.status);
    }
    const auto law = loop_law(res);
    const T    Ts = law.block.Ts;
    if (!damp::finite_positive(Ts) || !damp::finite_non_negative(dead) || !damp::finite_positive(model.tau) || !damp::isfinite(model.K)) {
        return refused<Out>(DesignStatus::invalid_parameter);
    }
    const T periods = dead / Ts;
    if (!(periods < static_cast<T>(kDeadPeriods))) {
        return refused<Out>(DesignStatus::invalid_parameter);
    }
    T whole = damp::floor(periods);
    if (periods - whole > T{1} - (T{8} * eps<T>() * damp::max(periods, T{1}))) {
        whole += T{1}; // a few ulps short of a whole period is one
    }
    const T fraction = damp::min(damp::max(dead - (whole * Ts), T{0}), Ts);
    if constexpr (damp::is_same_v<Filter, NoFilter>) {
        return margins_of_loop<LoopPlant::lag>(sampled_lag(model, Ts, fraction), res, law, static_cast<size_t>(whole));
    } else {
        const auto sampled = filtered_model<Feedthrough::none>(fopdt_lag(model), Ts, Domain::sampled, InputDelay<1, T>{fraction}, filter);
        if (sampled.status != DesignStatus::ok) {
            return refused<Out>(sampled.status);
        }
        return margins_of_loop<predictor_result<R> ? LoopPlant::lag : LoopPlant::any>(sampled.law, res, law, static_cast<size_t>(whole));
    }
}

/** @brief The options design::loop_margins takes: the delays its design took, and the filter on its reading. */
using loop_margins_options = option_set<kind::InputDelay, kind::OutputDelay, kind::MeasurementFilter>;

/** @brief Whether the law @p R on a plant of @p NY outputs has a loop for the filter among @p Opts, if any: a filter is on one reading, which the law reads. */
template<typename R, size_t NY, typename... Opts>
inline constexpr bool filter_on_reading = option_count<kind::MeasurementFilter, Opts...> == 0 || (NY == 1 && !InnerLaw<R>::reads_state);

/** @brief The compile-time check of design::loop_margins' call: a law's design whose commands are the plant's inputs. */
template<typename P, typename R, typename... Opts>
consteval bool check_loop_margins() {
    if constexpr (!requires(const R& r) { r.to_state_space(); r.success; r.status; } || !(siso_law_result<R> || state_law_result<R>)) {
        static_assert(
            !damp::is_same_v<R, R>,
            "loop_margins(plant, res, opts...) takes a linear law's design: the result of design::pid, pr, lead_lag, adrc, smith_predictor, state_feedback or "
            "mpc, which has a to_state_space()."
        );
        return false;
    } else {
        constexpr bool kInputs = law_shape<R>::NY == plant_inputs<P>;
        constexpr bool kScalar = damp::is_same_v<typename law_shape<R>::T, plant_scalar_t<P>>;
        static_assert(kInputs, "The law commands the plant's inputs: its design and the plant given to loop_margins have the same number of them.");
        constexpr bool kFilter = filter_on_reading<R, plant_outputs<P>, Opts...>;
        static_assert(kScalar, "The design and the plant given to loop_margins are in the same scalar: convert one, res.as<U>() or the plant's.");
        static_assert(kFilter, "A MeasurementFilter is on one reading, which the law reads: loop_margins takes it with a law on the output of a plant with one, not a law on the state.");
        loop_margins_options::check<Opts...>();
        return kInputs && kScalar && kFilter;
    }
}

/**
 * @brief The seconds of the InputDelay and the OutputDelay among @p opts, summed, on a SISO loop
 *        either delays it alike: nullopt where one is negative or not finite
 */
template<typename T, typename... Opts>
[[nodiscard]] constexpr damp::optional<T> delay_seconds(const Opts&... opts) {
    T    out{0};
    bool valid = true;
    if constexpr (option_count<kind::InputDelay, Opts...> > 0) {
        const T in = channel_seconds<T>(the<kind::InputDelay>(opts...).seconds, 0);
        valid = valid && damp::finite_non_negative(in);
        out += in;
    }
    if constexpr (option_count<kind::OutputDelay, Opts...> > 0) {
        const T late = channel_seconds<T>(the<kind::OutputDelay>(opts...).seconds, 0);
        valid = valid && damp::finite_non_negative(late);
        out += late;
    }
    return valid ? damp::optional<T>{out} : damp::nullopt;
}

/** @brief The compile-time check of design::loop_margins' call on an FOPDT: a SISO law that reads the plant's output, in the model's scalar. */
template<typename T, typename R, typename... Opts>
consteval bool check_fopdt_margins() {
    if constexpr (!requires(const R& r) { r.to_state_space(); r.success; r.status; } || !siso_law_result<R>) {
        static_assert(
            !damp::is_same_v<R, R>,
            "loop_margins(FOPDT, res, opts...) takes a SISO law's design that reads the plant's output: the result of design::pid, pr, lead_lag, adrc, or "
            "smith_predictor."
        );
        return false;
    } else {
        constexpr bool kScalar = damp::is_same_v<typename law_shape<R>::T, T>;
        static_assert(kScalar, "The design and the FOPDT given to loop_margins are in the same scalar: convert one, res.as<U>() or the model's.");
        loop_margins_options::check<Opts...>();
        return kScalar;
    }
}

} // namespace detail

/**
 * @brief Measures a designed law's loop on its plant: gain, phase, and delay margins, the peak
 *        sensitivity Ms, the balanced disk margin, and the bandwidth, at each plant input.
 *
 * The loop is the one the firmware runs: the plant sampled at the law's period with the design's
 * delays and the filter on its reading (the same InputDelay, OutputDelay, and MeasurementFilter
 * among @p opts), closed with the law's tick (`res.to_state_space()`), every limit inactive, and
 * broken at the plant's inputs. A law on a continuous plant designed without a period (a continuous
 * LQ gain) closes on the continuous plant.
 * Give the plant the law was designed on for its own margins, or another, a plant with a changed
 * parameter, to see how the margins move with it: the result says whether the loop is still stable.
 *
 * @code
 * constexpr double kTs = 1e-3; // [s]
 * constexpr auto kLqr = design::state_feedback(kPlant, kTs, design::LQRCost{.Q = kQ, .R = kR});
 * constexpr auto kM = design::loop_margins(kPlant, kLqr);
 * static_assert(kM.phase_margin > 45.0 && kM.Ms < 2.0);
 * @endcode
 *
 * A design given a design::Require computes the same margins and carries them as its result's
 * `margins`.
 *
 * @par Algorithm
 * At each of 256 frequencies log-spaced over eight decades, up to the Nyquist frequency π/Ts (on a
 * continuous loop, up to ten times a bound on the closed loop's poles, its largest row sum), and at
 * ω = 0, the loop at the plant's inputs is
 * @f[
 *   L = -K(z)\,\bigl(S (zI - A)^{-1} B + F z^{-1}\bigr), \qquad z = e^{j\omega T_s},
 * @f]
 * with (A, B) the sampled plant, z = S x + F u what the law reads, and K(z) the law's response from
 * its readings to u. A reading is taken before the tick's command, so a feedthrough is of the
 * command before. At input i, the others closed, the loop is @f$ L_i = 1/S_{ii} - 1 @f$ with
 * @f$ S = (I + L)^{-1} @f$. Between two frequencies, a gain crossover (|L| crossing 1), a crossing
 * of the negative real axis, and the bandwidth (|S| rising past 1/√2) are found by bisection on
 * log ω, at most 48 steps each, and the peaks of |S| and |S − 1/2| are refined by golden-section
 * search about their grid points. At z = −1, π/Ts on a sampled loop, L is real as at ω = 0, and a
 * negative one is a crossing too: the gain that takes a closed-loop pole out at −1. The delay states
 * of a Smith predictor are none of A_K's: its law is @f$ K = C/(1 - C E) @f$, C its primary's
 * response and E its models', the delay's whole periods a factor @f$ z^{-d} @f$ of E, so a long
 * delay costs no more. Each margin is the smallest over the crossings: the gain margins
 * the factors that bring a real-axis crossing to −1, the phase margin 180° − |∠L| at a crossover
 * (the closed loop is stable, so the smallest change of phase, lag or lead, that puts L on −1), and
 * the delay margin the lag that does, 180° + ∠L, over its crossover. The disk margin is the balanced
 * one (skew 0),
 * @f$ \alpha = 1/\max_\omega |S - 1/2| @f$.
 *
 * The work is bounded by the grid and the step caps, so it runs on the device as well as at compile
 * time. The stability check that comes first is by the closed loop's eigenvalues in double, and in
 * float by squaring its matrix in double, which needs no eigenvalue solver in flash. A peak
 * narrower than the grid's spacing (32 points a decade: a resonance of damping below about 0.03)
 * can hide between two points, so Ms can read low and the disk margin high there. On the host,
 * analysis::norm_hinf and analysis::disk_margin find the peak to a tolerance, from the
 * Hamiltonian's eigenvalues.
 *
 * @param plant The plant the law closes on, a `StateSpace` or a linearization, continuous or at the law's period.
 * @param res   The law's design, any linear law's result: design::pid, pr, lead_lag, adrc, smith_predictor, state_feedback, or mpc's (its unconstrained law).
 * @param opts  Trailing options, in any order, at most one of each kind: the design's InputDelay, OutputDelay, and MeasurementFilter.
 * @return The margins at each plant input and the worst of them (@ref LoopMarginsResult).
 *
 * @par Errors
 * - The design's own status, where it failed.
 * - `invalid_sample_time`: the plant is discrete at another period than the law's, or a continuous law is given a discrete plant, a delay, or a filter. Also a `MeasurementFilter` at another period, or a continuous one on a discrete plant.
 * - `not_stabilizable`: the law does not hold the plant: the closed loop has a pole outside the stability boundary.
 * - `invalid_parameter`: a continuous law reads an output with a feedthrough, an algebraic loop.
 *
 * @note Compare with MATLAB®'s allmargin(L) and diskmargin(L), and python-control's
 *       stability_margins(L), on the loop L at the plant's input.
 * @see "Multivariable Feedback Control" (Skogestad & Postlethwaite, 2005), §2.4 (gain, phase, and
 *      delay margins, the peak sensitivity, and the bandwidth ω_B) and §9.3 (loop-at-a-time margins)
 * @see "An Introduction to Disk Margins" (Seiler, Packard & Gahinet, 2020), IEEE Control Systems
 *      Magazine 40(5)
 * @see analysis::disk_margin, analysis::loop_metrics for the host's analysis of a loop
 */
template<PlantModel P, typename R, typename... Opts>
[[nodiscard]] constexpr auto loop_margins(const P& plant, const R& res, const Opts&... opts) {
    using T = detail::plant_scalar_t<P>;
    constexpr size_t NU = detail::plant_inputs<P>;
    if constexpr (!detail::check_loop_margins<P, R, Opts...>()) {
        static_cast<void>(plant);
        static_cast<void>(res);
        (static_cast<void>(opts), ...);
        return LoopMarginsResult<NU, T>{}; // the message says why: nothing further
    } else {
        return detail::margins_on_plant(detail::plant_of(plant), res, opts...);
    }
}

/**
 * @brief Measures a designed law's loop on a step test's FOPDT, its dead time exact: the margins
 *        loop_margins gives on a plant.
 *
 * The plant is @f$K e^{-Ls}/(\tau s + 1)@f$ behind the delays among @p opts, sampled at the law's
 * period: the lag and the fraction of a period of the dead time exact, as `InputDelay` samples it,
 * and the whole periods a factor @f$z^{-d}@f$ of the loop, not states, so a dead time of many
 * periods costs no larger matrices. The closed loop's stability is counted by the encirclements of
 * −1 (the Nyquist criterion) in place of the eigenvalues of d delay states.
 *
 * @code
 * constexpr double kTs = 0.5; // [s]
 * constexpr auto kModel = design::FOPDT{.K = 2.5, .L = 4.0, .tau = 30.0};
 * constexpr auto kPi = design::pid(design::Parallel{.Kp = 1.2, .Ki = 0.04}, kTs);
 * constexpr auto kM = design::loop_margins(kModel, kPi);
 * static_assert(kM.phase_margin > 45.0);
 * @endcode
 *
 * @par Algorithm
 * The margins are read on loop_margins' grid. The winding count walks 1 + L(z) on the circle
 * @f$ |z| = 1 + 64\varepsilon @f$, which puts a law's integrator inside it, from θ = 0 to π: steps
 * log-spaced in θ, 32 a decade, cut where |L| > 1/2 so that @f$ z^{-d} @f$ turns 1 + L at most π/8
 * a step, and halved where the count turns more than a quarter turn. The phases of the plant's and
 * the law's determinants, which the loop's own solves give, are counted with 1 + L, so their poles
 * cancel, a law's integrator or resonance on the unit circle too, and the closed loop is stable
 * where the count is 0. A Smith predictor's determinant has the loop its primary closes on its own
 * models, so a pole that only the predictor holds is counted too. The walk evaluates the loop at most 32768 times, and a dead
 * time of more than 2²⁰ periods is refused.
 *
 * @param model The FOPDT the law closes on, a step test's fit: its K, its L, and its τ.
 * @param res   The law's design, a SISO law that reads the plant's output: design::pid, pr, lead_lag, adrc, or smith_predictor's.
 * @param opts  Trailing options, in any order, at most one of each kind: an InputDelay or an OutputDelay the loop adds to L, and the MeasurementFilter it reads through.
 * @return The margins of the loop (@ref LoopMarginsResult).
 *
 * @par Errors
 * - The design's own status, where it failed.
 * - `invalid_parameter`: the law has no period, the model's τ is not finite and positive or its K is not finite, or the dead time is negative, not finite, or longer than 2²⁰ periods.
 * - `not_stabilizable`: the law does not hold the plant.
 * - `not_converged`: the winding count did not finish in its 32768 evaluations of the loop.
 *
 * @note Compare with MATLAB®'s allmargin(L) on a loop with an InputDelay, which reads the delay's
 *       phase exactly, and its Stable field.
 * @see "Feedback Systems" (Åström & Murray, 2008), §9.2 (the Nyquist criterion)
 * @see "Computer-Controlled Systems" (Åström & Wittenmark, 1997): the sampling of a system with a
 *      time delay, a fraction of a period among its states
 */
template<typename T, typename R, typename... Opts>
[[nodiscard]] constexpr LoopMarginsResult<1, T> loop_margins(const FOPDT<T>& model, const R& res, const Opts&... opts) {
    if constexpr (!detail::check_fopdt_margins<T, R, Opts...>()) {
        static_cast<void>(model);
        static_cast<void>(res);
        (static_cast<void>(opts), ...);
        return LoopMarginsResult<1, T>{}; // the message says why: nothing further
    } else {
        const auto delayed = detail::delay_seconds<T>(opts...);
        return delayed ? detail::margins_on_fopdt(model, model.L + *delayed, res, detail::filter_of(opts...)) : detail::refused<LoopMarginsResult<1, T>>(DesignStatus::invalid_parameter);
    }
}

} // namespace damp::design

namespace damp::detail {

/** @brief A design with its margins deploys as its result: the type its runtime is looked up by. */
template<typename Result, size_t N, typename T>
struct design_type_of<design::WithMargins<Result, N, T>> {
    using type = Result; ///< The result
};

} // namespace damp::detail
