#pragma once

#include "sieve.hpp"

#include <cstddef>
#include <cstdint>
#include <gmpxx.h>
#include <string>
#include <vector>

namespace primality {

// ============================================================================
// Core Dataset Containers (64-bit & Multi-Precision GMP)
// ============================================================================

/// Four-category 64-bit primality benchmark dataset.
///
/// Categories reflect distinct algorithmic regimes:
///   - `primes`:      Worst case for SPRP-based tests (every witness base passes).
///   - `semiprimes`:  Balanced products `p * q` with no small prime factors (defeats
///                    small-prime trial division; tests early SPRP witness exit).
///   - `composites`:  Uniformly sampled odd composites (models typical average case).
///   - `adversarial`: Genuine Carmichael numbers, base-2 strong pseudoprimes (2-SPRPs),
///                    and Arnault multi-base strong pseudoprimes that fool initial bases.
struct Dataset64 {
    std::vector<uint64_t> primes;
    std::vector<uint64_t> semiprimes;
    std::vector<uint64_t> composites;
    std::vector<uint64_t> adversarial;
};

/// Four-category multi-precision (`mpz_class`) primality benchmark dataset.
struct DatasetBigInt {
    std::vector<mpz_class> primes;
    std::vector<mpz_class> semiprimes;
    std::vector<mpz_class> composites;
    std::vector<mpz_class> adversarial;
};

/// Configuration for generating a reproducible `Dataset64` at exact bit-width `bits`.
struct DatasetConfig64 {
    unsigned int bits = 64U;
    size_t num_primes = 2000U;
    size_t num_semiprimes = 2000U;
    size_t num_composites = 2000U;
    size_t num_carmichaels = 100U;
    size_t num_base2_sprps = 100U;
    size_t num_arnault_sprps = 20U;
    uint64_t seed = 0x20260417ULL;
};

/// Configuration for generating a reproducible `DatasetBigInt` at target bit-width `bits`.
struct DatasetConfigBigInt {
    unsigned int bits = 256U;
    size_t num_primes = 50U;
    size_t num_semiprimes = 50U;
    size_t num_composites = 50U;
    size_t num_carmichaels = 10U;
    size_t num_arnault_sprps = 10U;
    /// Prime bases `{2, 3, ...}` that generated Arnault SPRPs must fool simultaneously.
    /// Automatically trimmed if the CRT modulus would exceed the target bit length.
    std::vector<uint64_t> arnault_bases = {2ULL, 3ULL, 5ULL, 7ULL, 11ULL,
                                           13ULL, 17ULL, 19ULL, 23ULL, 29ULL};
    uint64_t seed = 0x20260417ULL;
};

/// Labeled catalog entry for famous 64-bit strong pseudoprimes & Carmichael numbers
/// (OEIS A014233 champions and classic Korselt examples).
struct NamedPseudoprime64 {
    std::string label;
    uint64_t value;
    size_t fooled_prime_prefix;  ///< Count of consecutive initial primes `{2, 3, ...}` fooled.
};

// ============================================================================
// Track 1: Sieve Range Bulk-Query Workload Generators (`[2, limit]`)
// ============================================================================

/// Generates `count` uniformly random integers in `[2, limit]` (with replacement).
[[nodiscard]] std::vector<uint64_t>
generate_sieve_queries_uniform(uint64_t limit, size_t count, uint64_t seed);

/// Generates `count` uniformly random odd integers in `[3, limit]` (with replacement).
/// Eliminates trivial 1-cycle even rejections so MR and Miller-GRH perform modular math.
[[nodiscard]] std::vector<uint64_t>
generate_sieve_queries_odd(uint64_t limit, size_t count, uint64_t seed);

/// Generates `count` uniformly sampled primes in `[2, sieve.limit()]` (with replacement).
/// Represents the worst-case query workload for MR and Miller-GRH in Track 1 break-even tests.
[[nodiscard]] std::vector<uint64_t>
generate_sieve_queries_primes(const SieveOfEratosthenes& sieve, size_t count,
                              uint64_t seed);

// ============================================================================
// Track 2: 64-bit Dataset Generators (Exact Bit-Width `bits in [16, 64]`)
// ============================================================================

/// Generates `count` distinct primes of exact bit-width `bits` (`[2^{bits-1}, 2^bits - 1]`).
[[nodiscard]] std::vector<uint64_t>
generate_primes_u64(unsigned int bits, size_t count, uint64_t seed);

/// Generates `count` distinct balanced semi-primes `n = p * q` (`p != q` odd primes)
/// of exact bit-width `bits`, guaranteeing `p, q >= 2^{bits/2 - 1}` (no small factors).
[[nodiscard]] std::vector<uint64_t>
generate_semiprimes_u64(unsigned int bits, size_t count, uint64_t seed);

/// Generates `count` distinct uniformly sampled odd composites of exact bit-width `bits`.
[[nodiscard]] std::vector<uint64_t>
generate_odd_composites_u64(unsigned int bits, size_t count, uint64_t seed);

/// Generates up to `count` distinct 3-factor Carmichael numbers of exact bit-width `bits`
/// using Chernick's universal form `(6m+1)(12m+1)(18m+1)` supplemented by generalized
/// Korselt 3-factor families `(2u+1)(2*k2*u+1)(2*k3*u+1)` for dense coverage at 32..64 bits.
[[nodiscard]] std::vector<uint64_t>
generate_carmichaels_u64(unsigned int bits, size_t count, uint64_t seed);

/// Generates up to `count` distinct base-2 Strong Pseudoprimes (2-SPRPs) of exact
/// bit-width `bits` from 2-factor families `p * (k*(p - 1) + 1)` verified via `is_sprp_u64`.
[[nodiscard]] std::vector<uint64_t>
generate_base2_sprps_u64(unsigned int bits, size_t count, uint64_t seed);

/// Generates up to `count` distinct multi-base strong pseudoprimes of exact
/// bit-width `bits` (`bits >= 32`): uses 3-factor Arnault (1995) constructions
/// (Carmichael + multi-base SPRP) for `bits >= 52`, supplemented by 2-factor
/// `{2, 3}`-SPRP constructions for `bits in [32, 51]` and top-ups.
[[nodiscard]] std::vector<uint64_t>
generate_arnault_sprps_u64(unsigned int bits, size_t count, uint64_t seed);

/// Returns curated famous 64-bit pseudoprimes: OEIS A014233 minimal SPRPs for prefixes
/// of `{2}` up to `{2..23}`, Jaeschke's 32-bit counterexample `4,759,123,141`, and
/// classic Carmichael numbers (`561`, `1105`, `1729`, ...).
[[nodiscard]] std::vector<NamedPseudoprime64> known_adversarial_catalog_u64();

/// Builds a complete four-category `Dataset64` according to `cfg`.
[[nodiscard]] Dataset64 generate_dataset_u64(const DatasetConfig64& cfg);

// ============================================================================
// Track 3 & 4: Multi-Precision GMP Generators (`bits >= 64`, up to 8192+ bits)
// ============================================================================

/// Generates `count` distinct primes of exact bit-width `bits` using deterministic `MpzRng`
/// and high-confidence BPSW + 40-round Miller-Rabin verification.
[[nodiscard]] std::vector<mpz_class>
generate_primes_mpz(unsigned int bits, size_t count, uint64_t seed);

/// Generates `count` distinct balanced semi-primes `n = p * q` (`p != q`) of exact
/// bit-width `bits`, with `p` and `q` each roughly `bits / 2` bits wide.
[[nodiscard]] std::vector<mpz_class>
generate_semiprimes_mpz(unsigned int bits, size_t count, uint64_t seed);

/// Generates `count` distinct uniformly sampled odd composites of exact bit-width `bits`.
[[nodiscard]] std::vector<mpz_class>
generate_odd_composites_mpz(unsigned int bits, size_t count, uint64_t seed);

/// Generates `count` distinct Chernick (1939) 3-factor Carmichael numbers
/// `N = (6m + 1)(12m + 1)(18m + 1)` of exact bit-width `bits` using small-prime
/// congruence pre-sieving for rapid generation even at 1024..2048+ bits.
[[nodiscard]] std::vector<mpz_class>
generate_chernick_carmichaels_mpz(unsigned int bits, size_t count, uint64_t seed);

/// Generates `count` distinct Arnault (1995) 3-factor multi-base strong pseudoprimes
/// `N = (2u + 1)(2*k2*u + 1)(2*k3*u + 1)` of exact bit-width `bits` that simultaneously
/// fool SPRP for EVERY prime base in `target_primes` (and satisfy Korselt's criterion).
[[nodiscard]] std::vector<mpz_class>
generate_arnault_sprps_mpz(unsigned int bits, size_t count,
                           const std::vector<uint64_t>& target_primes,
                           uint64_t seed);

/// Builds a complete four-category `DatasetBigInt` according to `cfg`.
[[nodiscard]] DatasetBigInt generate_dataset_mpz(const DatasetConfigBigInt& cfg);

}  // namespace primality
