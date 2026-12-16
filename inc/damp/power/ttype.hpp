// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file ttype.hpp
 * @brief Single-phase 3-level T-type (TNPC) leg map (voltage command → 4 switch duties)
 *
 * Runtime: @c damp::power::TTypeMap, an alias of NpcMap — layer 3,
 * @c modulate only.
 *
 * Devices: S1 connects the pole to P, S4 to N; S2/S3 form the bidirectional
 * midpoint switch (S2 carries current from the midpoint out of the pole, S3 into
 * the midpoint). Switching states, same table as the diode NPC:
 *
 * - P: S1, S2
 * - O: S2, S3
 * - N: S3, S4
 *
 * Complementary pairs S1↔S3, S2↔S4: the inner device stays on through the
 * adjacent rail state, so on S1 turn-off a positive current commutates to the
 * midpoint (S2 + D3), not across the full bus through D4 (and mirrored for N).
 *
 * Current PI + voltage FF compose above (or via CurrentStage).
 *
 * @see "Design and Implementation of a Highly Efficient Three-Level T-Type
 *      Converter for Low-Voltage Applications" (Schweizer & Kolar, 2013)
 * @see multilevel.hpp
 * @see NpcMap
 * @see AnpcMap
 * @see CurrentStage
 */

#include "damp/power/npc.hpp" // IWYU pragma: export

namespace damp::power {

/**
 * @brief Single-phase T-type (TNPC) leg map — same state table and duties as NpcMap
 *
 * Duties {S1, S2, S3, S4} = {+rail, mid out, mid in, −rail}.
 */
template<typename T = float>
using TTypeMap = NpcMap<T>;

} // namespace damp::power
