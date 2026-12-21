// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file noise.hpp
 * @brief Seeded random numbers that repeat on every toolchain, and an output map read with noise
 *
 * Host-only SIL helper, reachable from @ref workbench.hpp. The algorithm of
 * `std::normal_distribution` is the standard library's choice, so one seed gives another trace under
 * another library, and a SIL's bands hold for one of them. @ref damp::sim::RandomSource "RandomSource" is the library's own
 * generator and transform.
 */

#include <concepts>
#include <cstddef>
#include <cstdint>

#include "damp/backend.hpp"
#include "damp/math/constexpr_math.hpp" // its series, at run time too
#include "damp/math/math.hpp"
#include "damp/matrix/colvec.hpp"
#include "damp/matrix/matrix_traits.hpp"

namespace damp::sim {

/**
 * @brief A seeded source of uniform and Gaussian numbers, the same stream on every toolchain
 *
 * SplitMix64 gives the bits and the Box–Muller transform the Gaussian pairs, on the library's
 * series for the logarithm, sine, and cosine. The bits are the same everywhere; the values agree to
 * the rounding of the build's floating-point flags. For simulation, not for cryptography.
 *
 * @code
 * sim::RandomSource rng{2026};
 * const double reading = x + rng.normal(kStd);
 * const auto   gyro = w + rng.normal(ColVec{kStd, kStd, kStd});
 * @endcode
 *
 * @see "Fast Splittable Pseudorandom Number Generators" (Steele, Lea & Flood, 2014), fig. 16
 * @see "A Note on the Generation of Random Normal Deviates" (Box & Muller, 1958)
 */
class RandomSource {
public:
    /** @brief The stream of @p seed: the same seed, the same numbers. */
    constexpr explicit RandomSource(std::uint64_t seed) : state_(seed) {}

    /** @brief The next 64 random bits. */
    constexpr std::uint64_t bits() {
        state_ += 0x9e3779b97f4a7c15U;
        std::uint64_t z = state_;
        z = (z ^ (z >> 30U)) * 0xbf58476d1ce4e5b9U;
        z = (z ^ (z >> 27U)) * 0x94d049bb133111ebU;
        return z ^ (z >> 31U);
    }

    /** @brief The next number uniform on [0, 1). */
    constexpr double uniform() {
        constexpr double ulp = 1.0 / 9007199254740992.0; // 2⁻⁵³
        return static_cast<double>(bits() >> 11U) * ulp;
    }

    /** @brief The next number uniform on [lo, hi). */
    constexpr double uniform(double lo, double hi) { return lo + ((hi - lo) * uniform()); }

    /** @brief The next Gaussian number, mean 0 and standard deviation @p sigma (default 1). */
    constexpr double normal(double sigma = 1.0) {
        if (have_spare_) {
            have_spare_ = false;
            return sigma * spare_;
        }
        const double radius = detail::sqrt(-2.0 * detail::log(1.0 - uniform())); // 1 − u is in (0, 1]
        const double angle = 2.0 * numbers::pi_v<double> * uniform();
        spare_ = radius * detail::sin(angle);
        have_spare_ = true;
        return sigma * (radius * detail::cos(angle));
    }

    /** @brief The next Gaussian vector, entry i with mean 0 and standard deviation @p sigma(i), the entries independent. */
    template<std::size_t N, typename T>
    constexpr ColVec<N, T> normal(const ColVec<N, T>& sigma) {
        ColVec<N, T> out{};
        for (std::size_t i = 0; i < N; ++i) {
            out[i] = static_cast<T>(normal(static_cast<double>(sigma[i])));
        }
        return out;
    }

private:
    std::uint64_t state_{0};          ///< The generator's state, which each draw advances
    double        spare_{0.0};        ///< The second of a Box–Muller pair
    bool          have_spare_{false}; ///< spare_ is one not yet drawn
};

/**
 * @brief Reads an output map with Gaussian noise on each reading; `noisy` returns one.
 *
 * @tparam Output The output map, y = g(x) (or g(x, u))
 * @tparam S      The noise's standard deviation: a scalar, the same on every reading, or a ColVec, one per reading
 */
template<typename Output, typename S>
struct NoisyOutput {
    Output       map{};   ///< The output map without the noise
    S            sigma{}; ///< The standard deviation of each reading
    RandomSource rng{0};  ///< The noise's stream, which every reading advances

    /** @brief A reading: the map's output plus noise. */
    template<typename... Args>
        requires std::invocable<Output&, const Args&...>
    constexpr auto operator()(const Args&... args) {
        auto y = map(args...);
        if constexpr (MatrixLike<decltype(y)>) {
            using T = decltype(y)::value_type;
            for (std::size_t i = 0; i < decltype(y)::rows(); ++i) {
                if constexpr (damp::is_arithmetic_v<S>) {
                    y[i] += static_cast<T>(rng.normal(static_cast<double>(sigma)));
                } else {
                    static_assert(S::rows() == decltype(y)::rows(), "sim::noisy's sigma has one entry per reading, or is a scalar for all of them.");
                    y[i] += static_cast<T>(rng.normal(static_cast<double>(sigma[i])));
                }
            }
            return y;
        } else {
            return static_cast<decltype(y)>(y + static_cast<decltype(y)>(rng.normal(static_cast<double>(sigma))));
        }
    }
};

/**
 * @brief An output map read with Gaussian noise of standard deviation @p sigma per reading
 *
 * The readings' σ is the square root of the variance a filter's `KalmanNoise{.R}` takes, so one
 * constant feeds the design and the SIL; `damp::reading_variance` gives it from a datasheet's
 * density. The sampled simulations draw once per tick: the law reads the noisy value, which the
 * result keeps as `reading`, while its `y` stays the plant's output. The stream goes on from one run to the next;
 * a fresh `noisy` with the same seed repeats it.
 *
 * Give the simulation the `noisy` map itself. What comes after the noise, a @ref quantize to the
 * converter's codes or a filter in the sensor, goes in the tick, on its reading: inside a map of your
 * own the simulation cannot tell the noise from the plant, so `y` has it, and each recorded sample
 * draws from the stream.
 *
 * @code
 * const auto sim = simulate_sampled(plant, noisy(thermistor, kThermistorStd, 2026), tick, solver, kTs, x0, {0.0, 60.0});
 * @endcode
 *
 * @param output The output map y = g(x)
 * @param sigma  [units of y] The standard deviation: a scalar for every reading, or a ColVec, one per reading
 * @param seed   The noise's seed
 */
template<typename Output, typename S>
[[nodiscard]] constexpr NoisyOutput<damp::remove_cvref_t<Output>, S> noisy(Output&& output, const S& sigma, std::uint64_t seed) {
    return {damp::forward<Output>(output), sigma, RandomSource{seed}};
}

namespace detail {

/** @brief @p Output is what noisy returns. */
template<typename Output>
inline constexpr bool is_noisy = false;

template<typename Output, typename S>
inline constexpr bool is_noisy<NoisyOutput<Output, S>> = true;

} // namespace detail

} // namespace damp::sim
