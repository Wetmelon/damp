// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

// The smallest composite on the shared machinery (controllers/detail/composite.hpp, #430), for the
// tests: an outer part whose command moves an inner law's reference, both on one measurement,
//     u = inner(w·r + outer(r, y), y),
// w the operator's own data, checked positive. It is a SisoLaw, so it nests as either part.

#include "damp/backend.hpp"
#include "damp/concepts.hpp"
#include "damp/controllers/detail/composite.hpp"
#include "damp/detail/convert.hpp"
#include "damp/law.hpp"
#include "damp/math/math.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp::test {

/** @brief The design: both parts' results and the weight. */
template<typename T, typename Outer, typename Inner>
struct [[nodiscard]] ChainResult {
    static constexpr size_t parts = 2; ///< The outer part and the inner law

    Outer                outer{};                                         ///< The outer part's design, NoPart for none
    Inner                inner{};                                         ///< The inner law's design
    T                    weight{};                                        ///< w, the reference's own share
    bool                 success{false};                                  ///< status == DesignStatus::ok
    design::DesignStatus status{design::DesignStatus::invalid_parameter}; ///< ok, or why the design failed

    template<size_t I>
    [[nodiscard]] constexpr const auto& part() const {
        if constexpr (I == 0) {
            return outer;
        } else {
            return inner;
        }
    }

    template<typename U>
    [[nodiscard]] constexpr auto as() const {
        using Converted = ChainResult<U, decltype(outer.template as<U>()), decltype(inner.template as<U>())>;
        const Converted out = detail::convert<T, U>(*this);
        return out;
    }
};

/** @brief The design call: refused as its first failed part, or invalid_parameter for a weight that is not finite and positive. */
template<typename T, typename Outer, typename Inner>
[[nodiscard]] constexpr ChainResult<T, Outer, Inner> chain(const Outer& outer, const Inner& inner, T weight) {
    ChainResult<T, Outer, Inner> out{.outer = outer, .inner = inner, .weight = weight};
    detail::set_composite_status(out, damp::finite_positive(weight) ? design::DesignStatus::ok : design::DesignStatus::invalid_parameter);
    return out;
}

/** @brief The operator's data. */
template<typename T, detail::Checked C = detail::Checked::at_run_time>
struct ChainSet {
    static constexpr detail::Checked checked = C;

    T weight{};

    template<typename R>
    [[nodiscard]] static constexpr damp::optional<ChainSet> of(const R& res) {
        const T w = static_cast<T>(res.weight);
        return damp::finite_positive(w) ? damp::optional<ChainSet>{ChainSet{w}} : damp::optional<ChainSet>{};
    }
};

/** @brief The runtime. */
template<typename T, typename Store>
class Chain : public detail::CompositeCore<T, Store, 2> {
    using Core = detail::CompositeCore<T, Store, 2>;
    using OuterPart = damp::remove_cvref_t<decltype(damp::declval<Core&>().template part<0>())>;

    /** @brief The inner law's reference. */
    [[nodiscard]] constexpr T reference(T r, T y) {
        const T own = this->data().weight * r;
        if constexpr (damp::is_same_v<OuterPart, detail::NoPart>) {
            static_cast<void>(y);
            return own;
        } else if constexpr (SisoController<OuterPart, T>) {
            return own + outer().step(r, y);
        } else {
            return own + outer().step(ColVec<1, T>{y}); // a static state feedback
        }
    }

public:
    constexpr Chain() = default;

    template<detail::composite_result R>
    constexpr Chain(const R& result) // NOLINT(google-explicit-constructor): assign-from-design
        : Core(result) {}

    [[nodiscard]] constexpr T step(T r, T y) { return this->valid() ? inner().step(reference(r, y), y) : T{0}; }

    constexpr void track(T u, T r, T y) {
        if constexpr (SisoTracking<OuterPart, T>) {
            outer().track(y - (this->data().weight * r), r, y); // the inner reference at the measurement
            inner().track(u, y, y);
        } else {
            inner().track(u, reference(r, y), y);
        }
    }

    constexpr void back_calculate(T u_sat, T u_ff = T{0}) { inner().back_calculate(u_sat, u_ff); }

    [[nodiscard]] constexpr T              weight() const { return this->data().weight; }
    [[nodiscard]] constexpr decltype(auto) outer() { return this->template part<0>(); }
    [[nodiscard]] constexpr decltype(auto) outer() const { return this->template part<0>(); }
    [[nodiscard]] constexpr decltype(auto) inner() { return this->template part<1>(); }
    [[nodiscard]] constexpr decltype(auto) inner() const { return this->template part<1>(); }
};

template<typename T, typename Outer, typename Inner>
Chain(const ChainResult<T, Outer, Inner>&) -> Chain<T, detail::dense_composite_store_t<ChainResult<T, Outer, Inner>, T, ChainSet<T>>>;

} // namespace damp::test

/** @brief A chain deploys as Chain. */
template<typename U, typename Outer, typename Inner>
struct damp::detail::law_family<damp::test::ChainResult<U, Outer, Inner>> : composite_family {
    template<const auto& Res, typename T, typename Gains>
    using runtime = damp::test::Chain<T, composite_store_t<Res, T, Gains, damp::test::ChainSet<T>>>;
    template<const auto& Res, typename T>
    [[nodiscard]] static constexpr auto gain_set() {
        return damp::test::ChainSet<T, Checked::where_declared>::of(Res);
    }
};
