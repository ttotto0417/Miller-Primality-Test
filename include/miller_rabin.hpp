#pragma once

#include "modular_arith.hpp"

#include <array>
#include <cstdint>
#include <gmpxx.h>
#include <limits>
#include <stdexcept>

namespace primality {

// ============================================================================
// Unconditionally Deterministic 32-bit & 64-bit Miller-Rabin Primality Tests
// ============================================================================

/// Exhaustively verified deterministic Strong Probable Prime (SPRP) base sets
/// for fixed-width 32-bit and 64-bit unsigned integers (no GRH assumption needed).
///
/// Mathematical & Computational Provenance:
///   1. 32-bit (`kMrBasesU32`, 3 prime bases):
///      Gerhard Jaeschke (1993), "On strong pseudoprimes to several bases",
///      Math. Comp. 61(204), 915-926. The smallest odd composite SPRP to `{2, 7, 61}`
///      is `4,759,123,141 = 48781 * 97561 > 2^32 - 1`.
///   2. 64-bit (`kMrBasesSinclair64`, 7 composite/prime bases):
///      Jim Sinclair (2011), verified exhaustively against Jan Feitsma & William Galway's
///      (2010) complete database of all base-2 SPRPs `< 2^64` with zero counterexamples.
///   3. 64-bit (`kMrBasesPrimes12`, first 12 primes `{2..37}`):
///      Yupeng Jiang & Yingpu Deng (2014) / Jonathan Sorenson & Jonathan Webster (2015),
///      "Strong pseudoprimes to twelve prime bases", Math. Comp. 86(304), 989-1003.
///      The smallest odd composite SPRP to `{2, 3, ..., 37}` is
///      `318,665,857,834,031,151,167,461 > 3.18 * 10^23 > 2^64`.
inline constexpr std::array<uint64_t, 3> kMrBasesU32 = {2ULL, 7ULL, 61ULL};

inline constexpr std::array<uint64_t, 7> kMrBasesSinclair64 = {
    2ULL, 325ULL, 9375ULL, 28178ULL, 450775ULL, 9780504ULL, 1795265022ULL};

inline constexpr std::array<uint64_t, 12> kMrBasesPrimes12 = {
    2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL, 23ULL, 29ULL, 31ULL, 37ULL};

/// Unconditionally deterministic Miller-Rabin test for all `uint32_t` (`n < 2^32`)
/// using Jaeschke's 3-base set `{2, 7, 61}` over the shared `Montgomery64` kernel.
///
/// Exactness of `if (a >= n64) break;` for Sorted Prime Bases:
///   - Base `2` is always `< n64` for odd `n >= 5`, and the smallest odd composite
///     base-2 SPRP is `2047 = 23 * 89 >> 61`. Hence every odd composite `<= 61` is
///     already rejected by base `2` before reaching `a >= n64`.
///   - When `n` equals one of the prime bases (`7` or `61`), all smaller bases pass
///     by Fermat's Little Theorem and breaking at `a == n64` returns `true`.
[[nodiscard]] constexpr bool is_prime_mr_u32(uint32_t n) noexcept {
    if (n < 2U) {
        return false;
    }
    if (n == 2U || n == 3U) {
        return true;
    }
    if ((n & 1U) == 0U) {
        return false;
    }

    const uint64_t n64 = n;
    const Montgomery64 mont(n64);
    const auto [d, s] = decompose_n_minus_1(n64);

    for (uint64_t a : kMrBasesU32) {
        if (a >= n64) {
            break;
        }
        if (!is_sprp_u64(mont, d, s, a)) {
            return false;
        }
    }
    return true;
}

/// Unconditionally deterministic Miller-Rabin test for all `uint64_t` (`n < 2^64`)
/// using Jim Sinclair's 7-base set over the shared `Montgomery64` SPRP kernel.
///
/// Why We Must NOT Early-Break on `a >= n` Here (Unlike Prime-Base Sets):
///   Sinclair's bases reach `1,795,265,022`, while the smallest base-2 SPRP is `2047`.
///   For odd composites `n in [2047, 1795265022]`, bases `a >= n` must be reduced
///   modulo `n` (`a mod n` inside `is_sprp_u64`) rather than skipped!
///     - If `a mod n == 0` (i.e., `n | a`), `is_sprp_u64` skips `a` (`returns true`),
///       which is mandatory when `n` is a prime factor of `a` (e.g., `n = 13 | 325`)
///       and safe when `n` is a composite divisor of `a` because another Sinclair
///       base (starting with `2`) witnesses compositeness (exhaustively verified in tests).
///     - If `1 < gcd(a, n) < n` with `a mod n != 0`, `gcd(a^k mod n, n) > 1` persists
///       across all squarings, preventing `x == +-1 (mod n)` and rejecting `n` with zero `gcd` calls.
[[nodiscard]] constexpr bool is_prime_mr_u64_sinclair(uint64_t n) noexcept {
    if (n < 2ULL) {
        return false;
    }
    if (n == 2ULL || n == 3ULL) {
        return true;
    }
    if ((n & 1ULL) == 0ULL) {
        return false;
    }

    const Montgomery64 mont(n);
    const auto [d, s] = decompose_n_minus_1(n);

    for (uint64_t a : kMrBasesSinclair64) {
        if (!is_sprp_u64(mont, d, s, a)) {
            return false;
        }
    }
    return true;
}

/// Unconditionally deterministic Miller-Rabin test for all `uint64_t` (`n < 2^64`)
/// using the first 12 prime bases `{2, 3, ..., 37}` over `Montgomery64` arithmetic.
/// Early break on `a >= n` is exact because `{2..37}` are sorted primes `< 2047`.
[[nodiscard]] constexpr bool is_prime_mr_u64_primes12(uint64_t n) noexcept {
    if (n < 2ULL) {
        return false;
    }
    if (n == 2ULL || n == 3ULL) {
        return true;
    }
    if ((n & 1ULL) == 0ULL) {
        return false;
    }

    const Montgomery64 mont(n);
    const auto [d, s] = decompose_n_minus_1(n);

    for (uint64_t a : kMrBasesPrimes12) {
        if (a >= n) {
            break;
        }
        if (!is_sprp_u64(mont, d, s, a)) {
            return false;
        }
    }
    return true;
}

/// Adaptive 64-bit deterministic Miller-Rabin dispatcher:
/// uses 3 bases (`{2, 7, 61}`) when `n < 2^32` and Sinclair's 7 bases when `n >= 2^32`.
[[nodiscard]] constexpr bool is_prime_mr_u64(uint64_t n) noexcept {
    if (n <= std::numeric_limits<uint32_t>::max()) {
        return is_prime_mr_u32(static_cast<uint32_t>(n));
    }
    return is_prime_mr_u64_sinclair(n);
}

// ============================================================================
// Multi-Precision (GMP) Probabilistic k-Round Miller-Rabin
// ============================================================================

/// RAII wrapper around GMP's Mersenne Twister PRNG (`gmp_randstate_t`).
///
/// Reusing a persistent `MpzRng` across benchmark loops eliminates PRNG
/// initialization overhead and ensures deterministic, reproducible base streams.
/// Note: `MpzRng` mutates internal state on each draw; use one instance per thread.
class MpzRng {
public:
    explicit MpzRng(uint64_t seed = 0x9E3779B97F4A7C15ULL) noexcept {
        gmp_randinit_mt(state_);
        reseed(seed);
    }

    ~MpzRng() { gmp_randclear(state_); }

    MpzRng(const MpzRng&) = delete;
    MpzRng& operator=(const MpzRng&) = delete;
    MpzRng(MpzRng&&) = delete;
    MpzRng& operator=(MpzRng&&) = delete;

    /// Seeds the PRNG from a full 64-bit integer without Windows LLP64 32-bit truncation.
    void reseed(uint64_t seed) noexcept {
        mpz_t seed_mpz;
        mpz_init(seed_mpz);
        mpz_set_u64(seed_mpz, seed);
        gmp_randseed(state_, seed_mpz);
        mpz_clear(seed_mpz);
    }

    /// Draws an integer uniformly from `[0, upper_bound - 1]`.
    void urandomm(mpz_t rop, const mpz_t upper_bound) noexcept {
        mpz_urandomm(rop, state_, upper_bound);
    }

    [[nodiscard]] gmp_randstate_t& raw() noexcept { return state_; }

private:
    gmp_randstate_t state_;
};

/// Probabilistic `k`-round Miller-Rabin primality test for arbitrary-precision `mpz_class`.
///
/// Monier-Rabin Error Bound (Rabin 1980; Monier 1980):
///   - One-sided error (Monte Carlo `coRP`): Every prime returns `true` with probability `1`.
///   - Let `n >= 7` be an odd composite:
///       * For `n = 9`, the strong liar set in `(Z/9Z)*` is `{1, 8} = {+-1}`, both of
///         which lie outside `[2, n - 2] = [2, 7]`. Thus `0` out of `6` bases lie in `S(9)`.
///       * For every odd composite `n != 9`, Monier & Rabin proved `|S(n)| <= phi(n) / 4`.
///         Since `{1, n - 1}` are always trivial strong liars excluded from `[2, n - 2]`,
///         and every non-unit `a in [2, n - 2]` (`gcd(a, n) > 1`) fails SPRP, the number
///         of liars inside `[2, n - 2]` is at most `phi(n)/4 - 2 < (n - 3) / 4`.
///   - Sampling `k` independent uniform bases `a in [2, n - 2]` therefore bounds the
///     false-positive probability strictly below `4^{-k}` for EVERY odd composite:
///       * `k = 20`  =>  false-positive probability `< 4^{-20} ~= 9.09 * 10^{-13}`
///       * `k = 40`  =>  false-positive probability `< 4^{-40} ~= 8.27 * 10^{-25}`
///
/// Benchmark Purity Note:
///   No hidden small-prime trial-division filter is inserted before the `k`-round loop so
///   Phase 4 benchmarks measure pure `O(k * b * M(b))` SPRP scaling against Miller-GRH.
[[nodiscard]] inline bool
is_prime_mr_probabilistic(const mpz_class& n, unsigned int rounds, MpzRng& rng) {
    if (rounds == 0U) {
        throw std::invalid_argument(
            "is_prime_mr_probabilistic requires rounds >= 1");
    }
    if (n < 2) {
        return false;
    }
    if (n == 2 || n == 3 || n == 5) {
        return true;
    }
    if (mpz_even_p(n.get_mpz_t())) {
        return false;
    }

    // Odd n >= 7 => interval [2, n - 2] has cardinality (n - 3) >= 4.
    const MpzSprpContext ctx(n);

    mpz_t range;
    mpz_t base;
    mpz_init(range);
    mpz_init(base);
    // Draw u uniformly from [0, n - 4] and shift by +2 to sample uniformly from [2, n - 2].
    mpz_sub_ui(range, n.get_mpz_t(), 3UL);

    bool probably_prime = true;
    for (unsigned int i = 0; i < rounds; ++i) {
        rng.urandomm(base, range);
        mpz_add_ui(base, base, 2UL);
        if (!ctx.is_sprp(base)) {
            probably_prime = false;
            break;
        }
    }

    mpz_clear(base);
    mpz_clear(range);
    return probably_prime;
}

/// Convenience overload seeding a local deterministic `MpzRng` with `seed`.
[[nodiscard]] inline bool
is_prime_mr_probabilistic(const mpz_class& n, unsigned int rounds = 20U,
                          uint64_t seed = 0x9E3779B97F4A7C15ULL) {
    MpzRng rng(seed);
    return is_prime_mr_probabilistic(n, rounds, rng);
}

}  // namespace primality
