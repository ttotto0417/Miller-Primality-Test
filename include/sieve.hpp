#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace primality {

// ============================================================================
// Internal Helpers & Compile-Time {3, 5, 7} Pre-Sieve Wheel
// ============================================================================

namespace detail {

/// Exact integer square root `floor(sqrt(n))` for every 64-bit unsigned integer.
///
/// Dual-Path Implementation:
///   - Compile-time (`constexpr`): Monotone decreasing integer Newton-Raphson
///     starting from `x_0 = 2^{floor((bit_width(n) + 1) / 2)} > sqrt(n)` (shift
///     is at most `32 < 64`, overflow-free up to `UINT64_MAX`).
///   - Runtime: Hardware `long double` `std::sqrt` (~1 instruction) followed by
///     exact integer correction steps (`r > n / r` / `r + 1 <= n / (r + 1)`) so
///     rounding up to `2^32` near `UINT64_MAX` is corrected deterministically.
[[nodiscard]] constexpr uint64_t isqrt_u64(uint64_t n) noexcept {
    if (n < 2ULL) {
        return n;
    }
    if (std::is_constant_evaluated()) {
        uint64_t x = 1ULL << ((static_cast<unsigned int>(std::bit_width(n)) + 1U) / 2U);
        for (;;) {
            const uint64_t nx = (x + n / x) >> 1;
            if (nx >= x) {
                return x;
            }
            x = nx;
        }
    }
    uint64_t r = static_cast<uint64_t>(std::sqrt(static_cast<long double>(n)));
    while (r > 0ULL && r > n / r) {
        --r;
    }
    while ((r + 1ULL) <= n / (r + 1ULL)) {
        ++r;
    }
    return r;
}

/// Compile-time 105-word (`840`-byte) pre-sieve bitmask for multiples of `{3, 5, 7}`.
///
/// Algebraic Periodicity in Odd-Index Space:
///   - Odd-only bitset bijection: bit index `i` represents odd integer `v = 2*i + 1`
///     (`1` = composite, `0` = prime).
///   - Divisibility by an odd prime `p`:
///         2*i + 1 === 0 (mod p)  <=>  2*i === p - 1 (mod p)  <=>  i === (p - 1)/2 (mod p).
///   - Thus multiples of `3, 5, 7` form periodic arithmetic progressions in index space
///     with joint period `3 * 5 * 7 = 105` bits.
///   - Packing bits into 64-bit words (`uint64_t`): because `gcd(64, 105) = 1`, the word
///     pattern repeats every `lcm(64, 105) / 64 = 105` words (`6,720` odd integers = span
///     of `13,440` integers in just `840` bytes, permanently resident in L1d cache).
///   - Tiling `kWheel357` across each segment eliminates ~35% of all inner-loop bit writes
///     (for `p = 3, 5, 7`) via vectorized `memcpy`, leaving only primes `p >= 11`.
inline constexpr size_t kWheel357Words = 105U;

[[nodiscard]] consteval std::array<uint64_t, kWheel357Words>
build_wheel_357() noexcept {
    std::array<uint64_t, kWheel357Words> pat{};
    constexpr uint64_t total_bits = static_cast<uint64_t>(kWheel357Words) * 64ULL;
    for (uint64_t p : {3ULL, 5ULL, 7ULL}) {
        for (uint64_t i = (p - 1ULL) / 2ULL; i < total_bits; i += p) {
            pat[static_cast<size_t>(i >> 6)] |= (1ULL << (i & 63U));
        }
    }
    return pat;
}

inline constexpr std::array<uint64_t, kWheel357Words> kWheel357 =
    build_wheel_357();

/// Tiles `kWheel357` into `dst[0..word_count)` phase-aligned to `global_word_lo`.
/// When `global_word_lo == 0`, fixes the four smallest odd integers `{1, 3, 5, 7}`:
///   - Bit 0 (`1`): set to `1` (composite / non-prime).
///   - Bits 1, 2, 3 (`3, 5, 7`, bitmask `0x0E`): cleared to `0` (prime, since the
///     wheel marks every multiple `1*p` as well as `3*p, 5*p, ...`).
inline void fill_segment_with_wheel_357(uint64_t* dst, size_t word_count,
                                        size_t global_word_lo) noexcept {
    size_t phase = global_word_lo % kWheel357Words;
    size_t pos = 0;
    while (pos < word_count) {
        const size_t chunk = std::min(word_count - pos, kWheel357Words - phase);
        std::copy_n(kWheel357.data() + phase, chunk, dst + pos);
        pos += chunk;
        phase = 0;
    }
    if (global_word_lo == 0U && word_count > 0U) {
        dst[0] = (dst[0] & ~0x0EULL) | 1ULL;
    }
}

/// Compact odd-only bit-packed sieve returning odd primes in `[min_prime, limit]`.
/// Used internally to generate base primes up to `floor(sqrt(N))` (tiny footprint:
/// e.g. for `N = 10^8`, `sqrt(N) = 10^4` requires only `625` bytes!).
[[nodiscard]] inline std::vector<uint64_t>
simple_odd_primes_up_to(uint64_t limit, uint64_t min_prime = 3ULL) {
    std::vector<uint64_t> primes;
    if (limit < 3ULL || limit < min_prime) {
        return primes;
    }
    // Count of odd integers in [1, limit], overflow-safe even at UINT64_MAX.
    const uint64_t num_odds = (limit - 1ULL) / 2ULL + 1ULL;
    const size_t num_words = static_cast<size_t>((num_odds + 63ULL) / 64ULL);
    std::vector<uint64_t> is_comp(num_words, 0ULL);
    is_comp[0] |= 1ULL;  // Mark 1 (odd index 0) as non-prime.

    const uint64_t sqrt_lim = isqrt_u64(limit);
    const uint64_t max_i = (sqrt_lim >= 1ULL) ? (sqrt_lim - 1ULL) / 2ULL : 0ULL;

    for (uint64_t i = 1ULL; i <= max_i; ++i) {
        if ((is_comp[static_cast<size_t>(i >> 6)] & (1ULL << (i & 63U))) == 0ULL) {
            const uint64_t p = 2ULL * i + 1ULL;
            // Start striking off at p^2 (smaller odd multiples k*p have k < p already
            // sieved). Odd multiples step by +2p in value <=> +p in odd-index space!
            for (uint64_t j = (p * p - 1ULL) / 2ULL; j < num_odds; j += p) {
                is_comp[static_cast<size_t>(j >> 6)] |= (1ULL << (j & 63U));
            }
        }
    }

    // Pad unused high bits in the final 64-bit word with 1 (composite).
    const unsigned int rem = static_cast<unsigned int>(num_odds & 63ULL);
    if (rem != 0U) {
        is_comp.back() |= (~0ULL << rem);
    }

    // Rosser-Schoenfeld upper bound: pi(x) < 1.25506 * x / ln(x) for all x > 1.
    if (limit >= 17ULL) {
        const double est =
            1.26 * static_cast<double>(limit) / std::log(static_cast<double>(limit));
        primes.reserve(static_cast<size_t>(est));
    }

    // Extract surviving 0-bits via ~word + hardware tzcnt (`countr_zero`) + blsr (`m & (m - 1)`).
    for (size_t w = 0; w < num_words; ++w) {
        uint64_t prime_mask = ~is_comp[w];
        const uint64_t base_idx = static_cast<uint64_t>(w) << 6;
        while (prime_mask != 0ULL) {
            const unsigned int bit =
                static_cast<unsigned int>(std::countr_zero(prime_mask));
            const uint64_t p = 2ULL * (base_idx + bit) + 1ULL;
            if (p >= min_prime) {
                primes.push_back(p);
            }
            prime_mask &= (prime_mask - 1ULL);
        }
    }
    return primes;
}

}  // namespace detail

// ============================================================================
// Bit-Packed + Segmented Sieve of Eratosthenes (1..N Preprocessing + Bulk Query)
// ============================================================================

/// L1-cache-aware Segmented + Odd-Only Bit-Packed Sieve of Eratosthenes
/// with compile-time `{3, 5, 7}` wheel pre-sieving.
///
/// Storage Layout & Memory Footprint:
///   - Even integers `> 2` are elided (`(n & 1) == 0` handled in 1 cycle).
///   - Odd integer `n = 2*i + 1` maps to bit `i & 63` of `composite_bits_[i >> 6]`
///     (`0` = prime, `1` = composite).
///   - Total bitset size is `N / 16` bytes (`16` integers per byte, e.g., `6.25 MB` for `N = 10^8`).
///   - Immutable after construction: 100% thread-safe for concurrent read queries.
///
/// Why Segmented Construction Accelerates Bulk Bitset Building:
///   - A naive monolithic sieve over `N = 10^8` (`6.25 MB` bitset) sweeps the entire
///     array once per base prime `p`, causing millions of L2/L3 cache misses.
///   - Partitioning `composite_bits_` into `32 KiB` L1d-sized slices (`4,096` words =
///     `262,144` odd numbers = span of `524,288` integers) ensures every slice is
///     wheel-initialized and fully sieved while hot in L1 data cache, maintaining
///     `next_idx[k]` across segment boundaries with zero divisions or modulos.
///
/// Complexity (docs/theory.md Section 2.7):
///   - Preprocessing `[0, N]`: `O(N log log N)` time, `O(N)` bits (`N / 16` bytes) space.
///   - Single query `is_prime(n)`: `O(1)` time (single bit test).
///   - Bulk query over `K` integers: `O(K)` time (amortizes preprocessing when `K > K*(N)`).
class SieveOfEratosthenes {
public:
    /// Segment buffer size (`32 KiB`), fitting comfortably inside a typical `32-48 KiB` L1d cache.
    static constexpr size_t kDefaultSegmentBytes = 32768U;
    static constexpr size_t kSegmentWords = kDefaultSegmentBytes / sizeof(uint64_t);
    static constexpr uint64_t kSegmentBits = static_cast<uint64_t>(kSegmentWords) * 64ULL;

    /// Precomputes primality for all integers in `[0, limit]`.
    explicit SieveOfEratosthenes(uint64_t limit) : limit_(limit), num_odds_(0ULL) {
        if (limit_ == 0ULL) {
            return;
        }
        num_odds_ = (limit_ - 1ULL) / 2ULL + 1ULL;
        const size_t num_words = static_cast<size_t>((num_odds_ + 63ULL) / 64ULL);
        composite_bits_.resize(num_words);

        // Precompute odd base primes p in [11, floor(sqrt(limit))].
        // Multiples of 2 are omitted by odd-only packing; multiples of 3, 5, 7 are
        // pre-marked by `kWheel357`, so `11^2 = 121` is the smallest composite left!
        std::vector<uint64_t> base_primes;
        std::vector<uint64_t> next_idx;
        if (limit_ >= 121ULL) {
            const uint64_t sqrt_lim = detail::isqrt_u64(limit_);
            base_primes = detail::simple_odd_primes_up_to(sqrt_lim, 11ULL);
            next_idx.resize(base_primes.size());
            for (size_t k = 0; k < base_primes.size(); ++k) {
                const uint64_t p = base_primes[k];
                next_idx[k] = (p * p - 1ULL) / 2ULL;  // Odd bit index of p^2.
            }
        }

        // Process the bitset in contiguous 32 KiB L1-resident segments.
        for (size_t seg_word_lo = 0; seg_word_lo < num_words;
             seg_word_lo += kSegmentWords) {
            const size_t seg_word_hi = std::min(seg_word_lo + kSegmentWords, num_words);
            const size_t seg_word_cnt = seg_word_hi - seg_word_lo;
            const uint64_t seg_lo_bit = static_cast<uint64_t>(seg_word_lo) << 6;
            const uint64_t seg_hi_bit = std::min(seg_lo_bit + kSegmentBits, num_odds_);
            const uint64_t seg_max_val = 2ULL * (seg_hi_bit - 1ULL) + 1ULL;

            // Step 1: Stamp {3, 5, 7} composite wheel pattern into this 32 KiB slice.
            detail::fill_segment_with_wheel_357(
                composite_bits_.data() + seg_word_lo, seg_word_cnt, seg_word_lo);

            // Step 2: Advance each active base prime p >= 11 across [seg_lo_bit, seg_hi_bit).
            for (size_t k = 0; k < base_primes.size(); ++k) {
                const uint64_t p = base_primes[k];
                if (p * p > seg_max_val) {
                    break;  // Monotonicity of base_primes => all remaining p^2 exceed segment.
                }
                uint64_t idx = next_idx[k];
                while (idx < seg_hi_bit) {
                    composite_bits_[static_cast<size_t>(idx >> 6)] |=
                        (1ULL << (idx & 63U));
                    idx += p;
                }
                next_idx[k] = idx;
            }
        }

        // Mask trailing padding bits beyond `limit_` in the final word to 1 (composite)
        // so word-level `~word` operations (`popcount`, `countr_zero`) stay exact.
        const unsigned int rem = static_cast<unsigned int>(num_odds_ & 63ULL);
        if (rem != 0U) {
            composite_bits_.back() |= (~0ULL << rem);
        }
    }

    /// Checked `O(1)` primality query for `n in [0, limit()]`.
    /// Throws `std::out_of_range` if `n > limit()`.
    [[nodiscard]] bool is_prime(uint64_t n) const {
        if (n > limit_) [[unlikely]] {
            throw std::out_of_range(
                "SieveOfEratosthenes::is_prime: query exceeds precomputed limit");
        }
        return is_prime_unchecked(n);
    }

    /// Unchecked `O(1)` primality query for hot benchmark loops (precondition: `n <= limit()`).
    [[nodiscard]] bool is_prime_unchecked(uint64_t n) const noexcept {
        assert(n <= limit_);
        if (n < 2ULL) {
            return false;
        }
        if (n == 2ULL) {
            return true;
        }
        if ((n & 1ULL) == 0ULL) {
            return false;
        }
        const uint64_t idx = n >> 1;  // Odd n = 2*idx + 1 => bit index idx.
        return (composite_bits_[static_cast<size_t>(idx >> 6)] &
                (1ULL << (idx & 63U))) == 0ULL;
    }

    /// Checked bulk query: counts how many elements in `queries` are prime.
    /// Throws `std::out_of_range` if any `q > limit()`.
    [[nodiscard]] uint64_t
    count_primes_bulk(std::span<const uint64_t> queries) const {
        uint64_t prime_hits = 0ULL;
        for (uint64_t q : queries) {
            prime_hits += static_cast<uint64_t>(is_prime(q));
        }
        return prime_hits;
    }

    /// Unchecked `O(K)` bulk query throughput kernel for Phase 4 Track 1 benchmarks
    /// (precondition: every `q in queries` satisfies `q <= limit()`).
    [[nodiscard]] uint64_t
    count_primes_bulk_unchecked(std::span<const uint64_t> queries) const noexcept {
        uint64_t prime_hits = 0ULL;
        for (uint64_t q : queries) {
            prime_hits += static_cast<uint64_t>(is_prime_unchecked(q));
        }
        return prime_hits;
    }

    /// Upper bound `N` of this precomputed sieve.
    [[nodiscard]] uint64_t limit() const noexcept { return limit_; }

    /// Bitset memory footprint in bytes (`~= limit / 16`).
    [[nodiscard]] size_t memory_bytes() const noexcept {
        return composite_bits_.size() * sizeof(uint64_t);
    }

    /// Exact prime-counting function `pi(limit)` evaluated via hardware `popcount(~word)`.
    [[nodiscard]] uint64_t count_primes() const noexcept {
        if (limit_ < 2ULL) {
            return 0ULL;
        }
        uint64_t count = 1ULL;  // Account for the unique even prime 2.
        for (uint64_t word : composite_bits_) {
            count += static_cast<uint64_t>(std::popcount(~word));
        }
        return count;
    }

    /// Extracts all primes in `[2, limit()]` in strictly ascending order.
    [[nodiscard]] std::vector<uint64_t> extract_primes() const {
        std::vector<uint64_t> primes;
        if (limit_ < 2ULL) {
            return primes;
        }
        primes.reserve(static_cast<size_t>(count_primes()));
        primes.push_back(2ULL);
        for (size_t w = 0; w < composite_bits_.size(); ++w) {
            uint64_t prime_mask = ~composite_bits_[w];
            const uint64_t base_idx = static_cast<uint64_t>(w) << 6;
            while (prime_mask != 0ULL) {
                const unsigned int bit =
                    static_cast<unsigned int>(std::countr_zero(prime_mask));
                primes.push_back(2ULL * (base_idx + bit) + 1ULL);
                prime_mask &= (prime_mask - 1ULL);
            }
        }
        return primes;
    }

private:
    uint64_t limit_;
    uint64_t num_odds_;
    std::vector<uint64_t> composite_bits_;
};

// ============================================================================
// Streaming Low-Memory Segmented Prime Generator
// ============================================================================

/// Generates all primes `<= limit` in ascending order using a single reusable `32 KiB`
/// L1-resident segment buffer (`O(sqrt(limit) + 32 KiB)` working RAM excluding output)
/// and `{3, 5, 7}` wheel pre-sieving.
///
/// Powers Miller-GRH prime-base generation both for reusable `PrimeTable` builds
/// and for per-call sieve benchmarks (`B = floor(c * (ln n)^2)`).
[[nodiscard]] inline std::vector<uint64_t>
segmented_primes_up_to(uint64_t limit) {
    std::vector<uint64_t> primes;
    if (limit < 2ULL) {
        return primes;
    }

    if (limit >= 17ULL) {
        const double est =
            1.26 * static_cast<double>(limit) / std::log(static_cast<double>(limit));
        primes.reserve(static_cast<size_t>(est));
    }
    primes.push_back(2ULL);
    if (limit == 2ULL) {
        return primes;
    }

    const uint64_t num_odds = (limit - 1ULL) / 2ULL + 1ULL;
    const size_t total_words = static_cast<size_t>((num_odds + 63ULL) / 64ULL);

    std::vector<uint64_t> base_primes;
    std::vector<uint64_t> next_idx;
    if (limit >= 121ULL) {
        const uint64_t sqrt_lim = detail::isqrt_u64(limit);
        base_primes = detail::simple_odd_primes_up_to(sqrt_lim, 11ULL);
        next_idx.resize(base_primes.size());
        for (size_t k = 0; k < base_primes.size(); ++k) {
            const uint64_t p = base_primes[k];
            next_idx[k] = (p * p - 1ULL) / 2ULL;
        }
    }

    constexpr size_t kSegWords = SieveOfEratosthenes::kSegmentWords;
    constexpr uint64_t kSegBits = SieveOfEratosthenes::kSegmentBits;
    std::vector<uint64_t> seg(kSegWords);

    for (size_t seg_word_lo = 0; seg_word_lo < total_words;
         seg_word_lo += kSegWords) {
        const size_t seg_word_hi = std::min(seg_word_lo + kSegWords, total_words);
        const size_t seg_word_cnt = seg_word_hi - seg_word_lo;
        const uint64_t seg_lo_bit = static_cast<uint64_t>(seg_word_lo) << 6;
        const uint64_t seg_hi_bit = std::min(seg_lo_bit + kSegBits, num_odds);
        const uint64_t seg_len = seg_hi_bit - seg_lo_bit;
        const uint64_t seg_max_val = 2ULL * (seg_hi_bit - 1ULL) + 1ULL;

        detail::fill_segment_with_wheel_357(seg.data(), seg_word_cnt, seg_word_lo);

        for (size_t k = 0; k < base_primes.size(); ++k) {
            const uint64_t p = base_primes[k];
            if (p * p > seg_max_val) {
                break;
            }
            uint64_t idx = next_idx[k];
            while (idx < seg_hi_bit) {
                const uint64_t local = idx - seg_lo_bit;
                seg[static_cast<size_t>(local >> 6)] |= (1ULL << (local & 63U));
                idx += p;
            }
            next_idx[k] = idx;
        }

        const unsigned int rem = static_cast<unsigned int>(seg_len & 63ULL);
        if (rem != 0U) {
            seg[seg_word_cnt - 1U] |= (~0ULL << rem);
        }

        for (size_t w = 0; w < seg_word_cnt; ++w) {
            uint64_t prime_mask = ~seg[w];
            const uint64_t base_idx = seg_lo_bit + (static_cast<uint64_t>(w) << 6);
            while (prime_mask != 0ULL) {
                const unsigned int bit =
                    static_cast<unsigned int>(std::countr_zero(prime_mask));
                primes.push_back(2ULL * (base_idx + bit) + 1ULL);
                prime_mask &= (prime_mask - 1ULL);
            }
        }
    }

    return primes;
}

}  // namespace primality
