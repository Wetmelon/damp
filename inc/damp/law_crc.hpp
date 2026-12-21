// Copyright Paul Guénette and Damp contributors.
// SPDX-License-Identifier: BSL-1.0
// Distributed under the Boost Software License, Version 1.0.
// (See accompanying file LICENSE or copy at http://www.boost.org/LICENSE_1_0.txt)

#pragma once

/**
 * @file law_crc.hpp
 * @brief Computes the CRC-32 of a design's values in the scalar its Law deploys in, the same on the
 *        host and on the target: law_crc<T>(kRes).
 */

#include "damp/backend.hpp"
#include "damp/detail/convert.hpp"
#include "damp/math/complex.hpp"
#include "damp/matrix/matrix.hpp"

namespace damp {

namespace detail {

/** @brief The table of CRC-32/ISO-HDLC, one entry per byte value: the reflected polynomial 0xEDB88320. */
[[nodiscard]] consteval damp::array<uint32_t, 256> crc32_table() {
    damp::array<uint32_t, 256> out{};
    for (uint32_t i = 0; i < 256U; ++i) {
        uint32_t c = i;
        for (int bit = 0; bit < 8; ++bit) {
            c = ((c & 1U) != 0U) ? (0xEDB88320U ^ (c >> 1U)) : (c >> 1U);
        }
        out[i] = c;
    }
    return out;
}

inline constexpr damp::array<uint32_t, 256> kCrc32Table = crc32_table(); ///< CRC-32/ISO-HDLC's table

/** @brief CRC-32/ISO-HDLC (zlib's crc32) over the bytes it is fed, and how many. */
struct Crc32 {
    uint32_t state{0xFFFFFFFFU}; ///< The register, its initial value all ones
    size_t   bytes{0};           ///< Bytes fed

    /** @brief Feeds one byte. */
    constexpr void byte(uint32_t b) {
        state = kCrc32Table[(state ^ b) & 0xFFU] ^ (state >> 8U);
        ++bytes;
    }

    /** @brief Feeds the @p n low bytes of @p v, least significant first. */
    constexpr void little_endian(uint64_t v, size_t n) {
        for (size_t i = 0; i < n; ++i) {
            byte(static_cast<uint32_t>((v >> (8U * i)) & 0xFFU));
        }
    }

    /** @brief The CRC of the bytes fed: the register less its final xor of all ones. */
    [[nodiscard]] constexpr uint32_t value() const { return state ^ 0xFFFFFFFFU; }
};

/** @brief CRC-32/ISO-HDLC of @p n bytes at @p data: 0xCBF43926 for the nine ASCII digits "123456789". */
[[nodiscard]] constexpr uint32_t crc32(const unsigned char* data, size_t n) {
    Crc32 c{};
    for (size_t i = 0; i < n; ++i) {
        c.byte(data[i]);
    }
    return c.value();
}

template<typename V>
constexpr void feed_constants(Crc32& crc, const V& v);

/** @brief feed_constants of each member of an aggregate, in order: what with_members calls. */
struct FeedMembers {
    Crc32* crc{nullptr}; ///< The CRC fed

    /** @brief Feeds each member. */
    template<typename... M>
    constexpr void operator()(const M&... m) const {
        (feed_constants(*crc, m), ...);
    }
};

/**
 * @brief Feeds @p v's bytes as law_crc defines them: a floating-point number its bit pattern, a
 *        matrix its size and then its entries row by row, an array and a complex number each part
 *        in order, a struct each member in declaration order, and any other scalar its value
 */
template<typename V>
constexpr void feed_constants(Crc32& crc, const V& v) {
    if constexpr (damp::is_floating_point_v<V>) {
        static_assert(sizeof(V) == 4 || sizeof(V) == 8, "law_crc: a floating-point value of 4 or 8 bytes, float or double");
        if constexpr (sizeof(V) == 4) {
            crc.little_endian(damp::bit_cast<uint32_t>(v), 4);
        } else {
            crc.little_endian(damp::bit_cast<uint64_t>(v), 8);
        }
    } else if constexpr (damp::is_integral_v<V> || __is_enum(V)) {
        crc.little_endian(static_cast<uint64_t>(static_cast<uint32_t>(v)), 4);
    } else if constexpr (damp::is_complex_v<V>) {
        feed_constants(crc, v.real());
        feed_constants(crc, v.imag());
    } else if constexpr (MatrixLike<V>) {
        crc.little_endian(V::rows(), 4);
        crc.little_endian(V::cols(), 4);
        for (size_t i = 0; i < V::rows(); ++i) {
            for (size_t j = 0; j < V::cols(); ++j) {
                feed_constants(crc, v(i, j));
            }
        }
    } else if constexpr (ArrayParts<V>::value) {
        for (size_t i = 0; i < ArrayParts<V>::size; ++i) {
            feed_constants(crc, v[i]);
        }
    } else if constexpr (requires { v.law_values(); }) {
        feed_constants(crc, v.law_values()); // a class whose members are private names them
    } else {
        detail::with_members(v, FeedMembers{&crc});
    }
}

/** @brief The CRC of @p res in @p T, with the count of bytes it covers: law_crc's, which the design report prints beside it. */
template<typename T, typename R>
[[nodiscard]] constexpr Crc32 law_crc_of(const R& res) {
    Crc32 crc{};
    feed_constants(crc, damp::as<T>(res));
    return crc;
}

} // namespace detail

/**
 * @brief Computes the CRC-32 of a design's values in `T`, the scalar its `Law<kRes, T>` deploys in,
 *        for firmware to report and a review to compare with the design report.
 *
 * A constexpr design folds into the firmware as constants of the type, and this checksum names
 * them: the same code computes it on the host, where analysis::write_report prints it beside the
 * gains, and in the firmware's own build, where it is one constant.
 *
 * @code
 * constexpr double kTs = 0.01; // [s]
 * constexpr auto kPi = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
 * static constinit Law<kPi, float> law;
 *
 * constexpr uint32_t kPiCrc = damp::law_crc<float>(kPi); // one constant in flash
 * static_assert(kPiCrc == 0x7715BB86U);                  // the reviewed value: a changed gain fails the build
 * @endcode
 *
 * Report it at boot, or pin it with a `static_assert` as above: either ties the binary to the
 * design report a reviewer signed off. It is computed from the design, not read back from flash, so
 * it is not an integrity check of the memory the constants sit in.
 *
 * @par The bytes it covers
 * The result converted to `T`, `kRes.as<T>()` (a result with margins converts to the result
 * alone), each member in declaration order, nested structs depth first. Each value gives:
 * - a floating-point number: its IEEE 754 bit pattern in its own type, 4 bytes for a `float` and 8
 *   for a `double`;
 * - a matrix or a vector: its rows and its columns, each 4 bytes, then its entries row by row;
 * - a complex number: its real part, then its imaginary part;
 * - an array: its elements in order;
 * - any other scalar, an index, a count, a flag, or an enumeration: its value, 4 bytes;
 * - a part the design leaves out: nothing.
 *
 * A class whose members are private gives them, in declaration order, from `law_values()`.
 *
 * Every multi-byte field is little-endian, whatever the machine's order, so a big-endian target
 * computes the same value. The checksum is CRC-32/ISO-HDLC, zlib's `crc32`: the reflected
 * polynomial 0xEDB88320, initial value and final xor 0xFFFFFFFF, check value 0xCBF43926.
 *
 * The bytes are every number of the result, so they cover what the design's `Law` is built from:
 * its gains, its limits, its period, its point, and its model, and also what the design reports
 * beside them (a Riccati solution, the poles). The constants a `Law` folds (a PID's Kᵢ·T_s, an LQ
 * law's folded target) are computed from these by Damp's code, so the checksum names them for a
 * given version of Damp.
 *
 * @tparam T The scalar the Law ticks in, such as `float`
 * @param res The design's result
 * @return The CRC-32 of its values in `T`.
 *
 * @see "A Painless Guide to CRC Error Detection Algorithms" (Williams, 1993), the reflected,
 *      table-driven CRC
 * @see analysis::write_report, which prints it with the design's gains, poles, and margins
 */
template<typename T, typename R>
[[nodiscard]] constexpr uint32_t law_crc(const R& res) {
    return detail::law_crc_of<T>(res).value();
}

} // namespace damp
