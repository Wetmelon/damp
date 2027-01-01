// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file noise.hpp
 * @brief Adds noise to simulated readings, from random numbers that are the same on every compiler for one seed.
 *
 * A law on the target reads its sensors through noise and a converter, not the plant's exact
 * state. A SIL that reads what the sensor reads checks the law's filtering and its margins too:
 * `sim::noisy(output, sigma, seed)` adds Gaussian noise to each reading of an output map, and
 * `sim::quantize` rounds a reading to an ADC's codes and clamps it to its rails. Both are host only,
 * `#include <damp/workbench.hpp>`. A seed gives the same noise on every run and every toolchain,
 * so a SIL's bands hold everywhere; a Monte Carlo run is the same simulation under many seeds.
 *
 * @par Example
 * @code
 * // A motor's speed, held at 100 rad/s by a PI that reads it through a 12-bit converter
 * constexpr double kTs = 1e-3; // [s]
 * constexpr auto   kPi = design::pid(design::Parallel{.Kp = 0.05, .Ki = 1.0}, kTs);
 * const auto motor = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec{(-2.0 * x[0]) + (20.0 * u[0])}; };
 * const auto speed = [](const ColVec<1>& x) { return x; };
 * constexpr double lsb = 400.0 / 4096.0; // [rad/s] ±200 rad/s full scale
 *
 * // A Monte Carlo run: the same loop under 20 seeds of the sensor's noise, 0.5 rad/s per reading
 * for (std::uint64_t seed = 1; seed <= 20; ++seed) {
 *     PIController<double> pi{kPi};
 *     const auto tick = [&](double t, const ColVec<1>& y) {
 *         // the noisy reading, on the converter's grid
 *         const double code = sim::quantize(y[0], lsb, -2048.0 * lsb, 2047.0 * lsb);
 *         return pi.step(100.0, code);
 *     };
 *     const auto run = sim::simulate_sampled(
 *         motor, sim::noisy(speed, 0.5, seed), tick, sim::FixedStepSolver(sim::RK4<1>{}, kTs / 4.0),
 *         kTs, ColVec{0.0}, {0.0, 2.0});
 *
 *     // run.y is the plant's speed, without the noise; run.reading is what each tick read
 * }
 * @endcode
 *
 * The noise's σ is the square root of the variance a filter's `KalmanNoise{.R}` takes, so one
 * constant feeds the design and the SIL. `RandomSource` is the generator under `noisy`, for noise
 * of your own: a process disturbance, a gyro's bias. It is the library's own, where the numbers of
 * `std::normal_distribution` change from one standard library to the next.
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
 * @brief Draws seeded uniform and Gaussian numbers, the same stream on every toolchain.
 *
 * SplitMix64 gives the bits and the Box–Muller transform the Gaussian pairs, on the library's
 * series for the logarithm, sine, and cosine. The bits are the same everywhere; the values agree to
 * the rounding of the build's floating-point flags. For simulation, not for cryptography.
 *
 * @code
 * sim::RandomSource rng{2026};
 * constexpr double  kStd = 0.01;
 * const double      reading = 1.5 + rng.normal(kStd);                                 // one value with noise
 * const auto        gyro = ColVec{0.1, 0.0, -0.2} + rng.normal(ColVec{kStd, kStd, kStd}); // three, each with its own
 * @endcode
 *
 * @see "Fast Splittable Pseudorandom Number Generators" (Steele, Lea & Flood, 2014), fig. 16
 * @see "A Note on the Generation of Random Normal Deviates" (Box & Muller, 1958)
 */
class RandomSource {
public:
    /** @brief Constructs the stream of @p seed: the same seed, the same numbers. */
    constexpr explicit RandomSource(std::uint64_t seed) : state_(seed) {}

    /** @brief Returns the next 64 random bits. */
    constexpr std::uint64_t bits() {
        state_ += 0x9e3779b97f4a7c15U;
        std::uint64_t z = state_;
        z = (z ^ (z >> 30U)) * 0xbf58476d1ce4e5b9U;
        z = (z ^ (z >> 27U)) * 0x94d049bb133111ebU;
        return z ^ (z >> 31U);
    }

    /** @brief Returns the next number uniform on [0, 1). */
    constexpr double uniform() {
        constexpr double ulp = 1.0 / 9007199254740992.0; // 2⁻⁵³
        return static_cast<double>(bits() >> 11U) * ulp;
    }

    /** @brief Returns the next number uniform on [lo, hi). */
    constexpr double uniform(double lo, double hi) { return lo + ((hi - lo) * uniform()); }

    /** @brief Returns the next Gaussian number, mean 0 and standard deviation @p sigma (default 1). */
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

    /** @brief Returns the next Gaussian vector, entry i with mean 0 and standard deviation `sigma[i]`, the entries independent. */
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

    /** @brief Returns a reading: the map's output plus noise. */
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
 * @brief Returns the output map read with Gaussian noise of standard deviation @p sigma on each reading.
 *
 * The readings' σ is the square root of the variance a filter's `KalmanNoise{.R}` takes, so one
 * constant feeds the design and the SIL; `damp::reading_variance` gives it from a datasheet's
 * density. The sampled simulations draw once per tick: the law reads the noisy value, which the
 * result keeps as `reading`, while its `y` stays the plant's output. The stream goes on from one
 * run to the next; a fresh `noisy` with the same seed repeats it.
 *
 * Give the simulation the `noisy` map itself. What comes after the noise, a `quantize` to the
 * converter's codes or a filter in the sensor, goes in the tick, on its reading: inside a map of your
 * own the simulation cannot tell the noise from the plant, so `y` has it, and each recorded sample
 * draws from the stream.
 *
 * @code
 * // A tank's level, read with 2 cm of noise, under a proportional law every 0.1 s
 * const auto tank = [](const ColVec<1>& x, const ColVec<1>& u) { return ColVec{(-0.1 * x[0]) + u[0]}; };
 * const auto level = [](const ColVec<1>& x) { return x; };
 * const auto tick = [](double t, const ColVec<1>& y) { return 0.5 * (1.0 - y[0]); };
 * const auto run = sim::simulate_sampled(tank, sim::noisy(level, 0.02, 2026), tick,
 *                                         sim::FixedStepSolver(sim::RK4<1>{}, 0.01), 0.1, ColVec{0.0}, {0.0, 60.0});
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
