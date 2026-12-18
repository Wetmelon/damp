// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file handover_fade.hpp
 * @brief The fade a law designed with a design::Handover adds to its command after a track(): the
 *        LQ laws', the PID's, the PR's, and the lead-lag's, one machinery
 */
// IWYU pragma: private

#include "damp/backend.hpp"
#include "damp/detail/law.hpp"
#include "damp/math/math.hpp"

namespace damp::detail {

/**
 * @brief The fade of a law designed with a Handover: the mismatch its command carries after a
 *        track, and the factor it decays by each tick, held (@p Held) or a constant of the type on
 *        a `constexpr` design's Law (Off, in the slot @p Slot).
 *
 * @tparam V    The command: a ColVec of the inputs, or the scalar of a SISO law
 * @tparam T    Scalar
 * @tparam Held The factor is a member
 * @tparam Slot The family's slot for the factor where it is not held
 */
template<typename V, typename T, bool Held, auto Slot>
struct HandoverFade {
    using Decay = maybe<Held, T, Slot>;

    V                           offset{};       ///< While pending, the input tracked; then e, the mismatch the command carries
    [[no_unique_address]] Decay decay{};        ///< exp(−Ts/fade_time): e's factor per tick
    bool                        pending{false}; ///< A track since the last command: the next takes e = u_tracked − u_law

    /** @brief The mismatch the command @p u carries: e = u_tracked − @p u on the first after a track, then e decayed once per command by @p factor. */
    [[nodiscard]] constexpr V carried(const V& u, T factor) {
        if (pending) {
            offset = V(offset - u);
            pending = false;
        }
        const V e = offset;
        offset = V(e * factor);
        return e;
    }

    /** @brief A track handed over from @p from: the next command takes the mismatch with it. */
    constexpr void hand_over(const V& from) {
        offset = from;
        pending = true;
    }

    /** @brief No mismatch: the law's own command, with no fade. */
    constexpr void clear() {
        offset = V{};
        pending = false;
    }
};

/** @brief The handover fade's factor per tick of @p Ts, exp(−Ts/fade_time), @p fade_time > 0. */
template<typename T>
[[nodiscard]] constexpr T fade_decay(T Ts, T fade_time) {
    return damp::exp(-Ts / fade_time);
}

} // namespace damp::detail
