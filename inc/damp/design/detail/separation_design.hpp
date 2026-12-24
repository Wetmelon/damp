// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once
// IWYU pragma: private, include "damp/controllers/cascade.hpp"

/**
 * @file separation_design.hpp
 * @brief The check behind design::Separation: the bandwidths of a cascade's two loops, and their ratio.
 */

#include "damp/backend.hpp"
#include "damp/design/detail/law_loop.hpp"
#include "damp/design/detail/margins_design.hpp"
#include "damp/design/margins.hpp"
#include "damp/design/options.hpp"
#include "damp/design/separation.hpp"
#include "damp/design/status.hpp"
#include "damp/math/math.hpp"
#include "damp/systems/state_space.hpp"

namespace damp::design::detail {

/** @brief Whether the loop of the outer law @p Outer on the closed inner loop @p Loop can be measured: a linear law's design, its commands and its readings that loop's. */
template<typename Outer, typename Loop>
inline constexpr bool closes_on = [] {
    if constexpr (requires(const Outer& r) { r.to_state_space(); } && (siso_law_result<Outer> || state_law_result<Outer>)) {
        using Law = law_model_t<Outer>;
        return Law::outputs == Loop::inputs && Law::inputs - InnerLaw<Outer>::references == (InnerLaw<Outer>::reads_state ? Loop::states : Loop::outputs);
    } else {
        return false;
    }
}();

/** @brief Which commands of the law @p law its references @p driven reach through the law's own states and gains, not through the plant. */
template<size_t NF, size_t NC, size_t NB, size_t NU, typename T>
[[nodiscard]] constexpr damp::array<bool, NU> commands_reached(const StateSpace<NC, NB, NU, T>& law, const damp::array<size_t, NF>& driven) {
    damp::array<bool, NC> states{};
    damp::array<bool, NU> out{};
    for (const size_t r : driven) {
        for (size_t i = 0; i < NC; ++i) {
            states[i] = states[i] || law.B(i, r) != T{0};
        }
        for (size_t u = 0; u < NU; ++u) {
            out[u] = out[u] || law.D(u, r) != T{0};
        }
    }
    for (size_t pass = 1; pass < NC; ++pass) { // each reaches one state further
        for (size_t i = 0; i < NC; ++i) {
            for (size_t k = 0; k < NC; ++k) {
                states[i] = states[i] || (states[k] && law.A(i, k) != T{0});
            }
        }
    }
    for (size_t u = 0; u < NU; ++u) {
        for (size_t k = 0; k < NC; ++k) {
            out[u] = out[u] || (states[k] && law.C(u, k) != T{0});
        }
    }
    return out;
}

/** @brief The design @p res as its loop is measured on a plant in T: itself where it is in T. */
template<typename T, typename R>
[[nodiscard]] constexpr decltype(auto) in_scalar(const R& res) {
    if constexpr (damp::is_same_v<typename law_model_t<R>::scalar, T>) {
        return (res);
    } else {
        return damp::as<T>(res);
    }
}

/**
 * @brief The cascade @p res of the outer law @p outer on the closed inner loop @p inner as its options @p opts
 *        ask: itself without a Separation; with one, the ratio of the bandwidths carried, and the design
 *        refused with invalid_parameter for a ratio that is not one, the margins' status where the outer loop's were
 *        not computed, or margins_not_met where the inner loop is not that much faster
 *
 * Both bandwidths are loop_margins', on its grid. The inner loop's is on the plant at the
 * inner law's period, which close_loop kept (`inner_plant`).
 */
template<typename Result, typename Outer, typename Inner, typename... Opts>
[[nodiscard]] constexpr auto separated(const Result& res, const Outer& outer, const Inner& inner, const Opts&... opts) {
    if constexpr (option_count<kind::Separation, Opts...> == 0) {
        static_cast<void>(outer);
        static_cast<void>(inner);
        (static_cast<void>(opts), ...);
        return res;
    } else {
        using T = damp::remove_cvref_t<decltype(inner.loop)>::scalar;
        WithSeparation<Result, T> out{};
        static_cast<Result&>(out) = res;
        if (!res.success) {
            return out;
        }
        const double least = the<kind::Separation>(opts...).min_ratio;
        if (!damp::finite_positive(least)) {
            set_status(out, DesignStatus::invalid_parameter);
            return out;
        }
        const auto& outer_law = in_scalar<T>(outer);
        const auto  slow = margins_of_loop<LoopPlant::any, LoopScan::bandwidth>(inner.loop, outer_law, loop_law(outer_law));
        if (!slow.success) {
            set_status(out, slow.status);
            return out;
        }
        const auto& inner_law = in_scalar<T>(inner.inner);
        const auto  law = loop_law(inner_law);
        const auto  fast = margins_of_loop<LoopPlant::closed, LoopScan::bandwidth>(inner.inner_plant, inner_law, law);
        const auto  reached = commands_reached(law.block, inner.references);

        bool found = false; // an inner command that a driven reference reaches
        for (size_t i = 0; i < reached.size(); ++i) {
            if (reached[i]) {
                out.inner_bandwidth = found ? damp::min(out.inner_bandwidth, fast.channel[i].bandwidth) : fast.channel[i].bandwidth;
                found = true;
            }
        }
        for (const auto& channel : slow.channel) {
            out.outer_bandwidth = damp::max(out.outer_bandwidth, channel.bandwidth);
        }
        out.outer_bandwidth = (slow.bandwidth > T{0}) ? out.outer_bandwidth : T{0}; // the smallest: a command without one
        out.separation = (out.outer_bandwidth > T{0}) ? out.inner_bandwidth / out.outer_bandwidth : T{0};
        if (out.separation < static_cast<T>(least)) {
            set_status(out, DesignStatus::margins_not_met);
        }
        return out;
    }
}

} // namespace damp::design::detail
