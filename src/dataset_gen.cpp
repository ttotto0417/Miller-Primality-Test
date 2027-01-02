#include "dataset_gen.hpp"

#include "miller_rabin.hpp"
#include "modular_arith.hpp"

#include <algorithm>
#include <bit>
#include <cassert>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <unordered_set>

namespace primality {

namespace {

// ============================================================================
// Internal Helpers: Bit Ranges, Exact Bounds, & Congruence Pre-Sieving
// ============================================================================

struct Range64 {
    uint64_t lo;
    uint64_t hi;
};

[[nodiscard]] Range64 bit_range_u64(unsigned int bits) {
    if (bits < 16U || bits > 64U) {
        throw std::invalid_argument(
            "64-bit dataset generator requires bits in [16, 64]");
    }
    const uint64_t lo = 1ULL << (bits - 1U);
    const uint64_t hi = (bits == 64U) ? std::numeric_limits<uint64_t>::max()
                                      : ((1ULL << bits) - 1ULL);
    return {lo, hi};
}

void validate_bits_mpz(unsigned int bits) {
    if (bits < 64U) {
        throw std::invalid_argument(
            "Multi-precision dataset generator requires bits >= 64");
    }
}

[[nodiscard]] uint64_t random_odd_bits_u64(std::mt19937_64& rng,
                                           unsigned int bits) noexcept {
    const uint64_t mask = (bits == 64U) ? ~0ULL : ((1ULL << bits) - 1ULL);
    const uint64_t msb = 1ULL << (bits - 1U);
    return (rng() & mask) | msb | 1ULL;
}

/// Mixes a base seed with a category tag via SplitMix64 finalizer so each category
/// receives an independent deterministic PRNG stream.
[[nodiscard]] uint64_t derive_seed(uint64_t seed, uint64_t tag) noexcept {
    uint64_t z = seed + tag * 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/// Evaluates `N(u) = (2*k1*u + 1)(2*k2*u + 1)(2*k3*u + 1)` with exact 128-bit overflow check.
/// Returns `true` and stores product in `out` iff `N(u) <= UINT64_MAX`.
[[nodiscard]] bool eval_triple_u64(uint64_t u, uint64_t k1, uint64_t k2,
                                   uint64_t k3, uint64_t& out) noexcept {
    constexpr u128 kMax64 = std::numeric_limits<uint64_t>::max();
    const u128 p1 = static_cast<u128>(2ULL) * k1 * u + 1U;
    const u128 p2 = static_cast<u128>(2ULL) * k2 * u + 1U;
    const u128 p3 = static_cast<u128>(2ULL) * k3 * u + 1U;
    if (p1 > kMax64 || p2 > kMax64 || p3 > kMax64) {
        return false;
    }
    const u128 p12 = p1 * p2;
    if (p12 > kMax64 || p12 > kMax64 / p3) {
        return false;
    }
    out = static_cast<uint64_t>(p12 * p3);
    return true;
}

/// Finds exact integer range `[u_lo, u_hi]` such that
/// `N(u) = (2*k1*u + 1)(2*k2*u + 1)(2*k3*u + 1)` lies in `[lo, hi]`.
/// Returns `false` if no integer `u >= 1` falls inside `[lo, hi]`.
[[nodiscard]] bool find_triple_u_bracket(uint64_t lo, uint64_t hi, uint64_t k1,
                                         uint64_t k2, uint64_t k3,
                                         uint64_t& u_lo,
                                         uint64_t& u_hi) noexcept {
    const long double lead = 8.0L * static_cast<long double>(k1) *
                             static_cast<long double>(k2) *
                             static_cast<long double>(k3);
    uint64_t est_lo = static_cast<uint64_t>(
        std::cbrt(static_cast<long double>(lo) / lead));
    uint64_t est_hi = static_cast<uint64_t>(
        std::cbrt(static_cast<long double>(hi) / lead)) + 2ULL;

    uint64_t val = 0ULL;
    // Refine lower bound `u_lo`: smallest u >= 1 with N(u) >= lo.
    u_lo = (est_lo > 2ULL) ? (est_lo - 2ULL) : 1ULL;
    while (eval_triple_u64(u_lo, k1, k2, k3, val) && val < lo) {
        ++u_lo;
    }
    if (!eval_triple_u64(u_lo, k1, k2, k3, val) || val > hi) {
        return false;
    }

    // Refine upper bound `u_hi`: largest u >= u_lo with N(u) <= hi.
    u_hi = std::max(u_lo, est_hi);
    while (u_hi > u_lo && (!eval_triple_u64(u_hi, k1, k2, k3, val) || val > hi)) {
        --u_hi;
    }
    while (eval_triple_u64(u_hi + 1ULL, k1, k2, k3, val) && val <= hi) {
        ++u_hi;
    }
    return u_lo <= u_hi;
}

/// Computes Legendre symbol `(a / p)` for odd prime `p`.
[[nodiscard]] int legendre_symbol(uint64_t a, uint64_t p) noexcept {
    const uint64_t r = pow_mod_u64_direct(a % p, (p - 1ULL) / 2ULL, p);
    if (r == 0ULL) {
        return 0;
    }
    return (r == 1ULL) ? 1 : -1;
}

/// Generates a random odd `mpz_class` with exact bit-width `bits`.
void random_odd_bits_mpz(mpz_class& out, unsigned int bits, MpzRng& rng) {
    mpz_urandomb(out.get_mpz_t(), rng.raw(), bits);
    mpz_setbit(out.get_mpz_t(), bits - 1U);  // Force exact bit-width `bits`.
    mpz_setbit(out.get_mpz_t(), 0U);         // Force odd.
}

/// High-confidence primality oracle for multi-precision dataset generation:
/// GMP's Baillie-PSW (`mpz_probab_prime_p(..., 25)`) cross-checked by 40-round MR.
[[nodiscard]] bool is_verified_prime_mpz(const mpz_class& n, MpzRng& rng) {
    if (mpz_probab_prime_p(n.get_mpz_t(), 25) == 0) {
        return false;
    }
    return is_prime_mr_probabilistic(n, 40U, rng);
}

/// Exact integer range `[u_lo, u_hi]` for `mpz_class` triple
/// `N(u) = (2*k1*u + 1)(2*k2*u + 1)(2*k3*u + 1)` to lie in `[2^{bits-1}, 2^bits - 1]`.
void find_triple_u_bracket_mpz(unsigned int bits, uint64_t k1, uint64_t k2,
                               uint64_t k3, mpz_class& u_lo, mpz_class& u_hi) {
    const mpz_class lo = mpz_class(1) << (bits - 1U);
    const mpz_class hi = (mpz_class(1) << bits) - 1;
    const mpz_class lead =
        mpz_from_u64(8ULL) * mpz_from_u64(k1) * mpz_from_u64(k2) * mpz_from_u64(k3);

    auto eval_n = [&](const mpz_class& u) -> mpz_class {
        return (2 * mpz_from_u64(k1) * u + 1) *
               (2 * mpz_from_u64(k2) * u + 1) *
               (2 * mpz_from_u64(k3) * u + 1);
    };

    mpz_class q_lo = lo / lead;
    mpz_root(u_lo.get_mpz_t(), q_lo.get_mpz_t(), 3UL);
    if (u_lo < 1) {
        u_lo = 1;
    }
    while (u_lo > 1 && eval_n(u_lo - 1) >= lo) {
        --u_lo;
    }
    while (eval_n(u_lo) < lo) {
        ++u_lo;
    }

    mpz_class q_hi = hi / lead;
    mpz_root(u_hi.get_mpz_t(), q_hi.get_mpz_t(), 3UL);
    while (eval_n(u_hi + 1) <= hi) {
        ++u_hi;
    }
    while (u_hi > u_lo && eval_n(u_hi) > hi) {
        --u_hi;
    }
}

/// Checks if an odd integer `n >= 5` is a 64-bit base-2 Strong Probable Prime.
[[nodiscard]] bool is_base2_sprp_u64(uint64_t n) noexcept {
    if (n < 5ULL || (n & 1ULL) == 0ULL) {
        return false;
    }
    const Montgomery64 mont(n);
    const auto [d, s] = decompose_n_minus_1(n);
    return is_sprp_u64(mont, d, s, 2ULL);
}

/// Small-prime sieve table (odd primes in `[5, 1009]`) for accelerating 3-factor
/// multi-precision Carmichael & Arnault searches.
[[nodiscard]] const std::vector<uint64_t>& small_sieve_primes() {
    static const std::vector<uint64_t> kPrimes = []() {
        std::vector<uint64_t> all = segmented_primes_up_to(1009ULL);
        std::vector<uint64_t> filtered;
        filtered.reserve(all.size());
        for (uint64_t p : all) {
            if (p >= 5ULL) {
                filtered.push_back(p);
            }
        }
        return filtered;
    }();
    return kPrimes;
}

/// Pre-sieving descriptor for a single prime `r`: marks all step offsets `t` where
/// `r | (2 * k_i * (u_base + t * step) + 1)` for `i in {0, 1, 2}`.
struct TripleSieveRule {
    uint64_t r;
    uint64_t bad_t[3];
    unsigned int count;
};

[[nodiscard]] std::vector<TripleSieveRule>
build_triple_sieve_rules(const mpz_class& u_base, const mpz_class& step,
                         uint64_t k1, uint64_t k2, uint64_t k3) {
    std::vector<TripleSieveRule> rules;
    const auto& primes = small_sieve_primes();
    rules.reserve(primes.size());
    const uint64_t ks[3] = {k1, k2, k3};

    for (uint64_t r : primes) {
        const uint64_t step_mod =
            static_cast<uint64_t>(mpz_fdiv_ui(step.get_mpz_t(), static_cast<unsigned long>(r)));
        if (step_mod == 0ULL) {
            continue;
        }
        const uint64_t u0_mod =
            static_cast<uint64_t>(mpz_fdiv_ui(u_base.get_mpz_t(), static_cast<unsigned long>(r)));

        TripleSieveRule rule{r, {0ULL, 0ULL, 0ULL}, 0U};
        for (uint64_t k : ks) {
            const uint64_t k_mod = k % r;
            if (k_mod == 0ULL) {
                continue;
            }
            const uint64_t coeff = (2ULL * k_mod % r) * step_mod % r;
            const uint64_t cons = (2ULL * k_mod % r * u0_mod + 1ULL) % r;
            const uint64_t rhs = (cons == 0ULL) ? 0ULL : (r - cons);
            const uint64_t inv = pow_mod_u64_direct(coeff, r - 2ULL, r);
            const uint64_t t_bad = (rhs * inv) % r;

            bool dup = false;
            for (unsigned int j = 0U; j < rule.count; ++j) {
                if (rule.bad_t[j] == t_bad) {
                    dup = true;
                    break;
                }
            }
            if (!dup) {
                rule.bad_t[rule.count++] = t_bad;
            }
        }
        if (rule.count > 0U) {
            rules.push_back(rule);
        }
    }
    return rules;
}

/// Checks if two `mpz_class` strings/values are already in an unordered set via base-16 key.
[[nodiscard]] std::string mpz_key(const mpz_class& x) { return x.get_str(16); }

/// Selects the two smallest primes `p === 1 (mod 4)` strictly greater than `max_base`.
std::pair<uint64_t, uint64_t> select_arnault_multipliers(uint64_t max_base) {
    uint64_t k2 = 0ULL;
    uint64_t k3 = 0ULL;
    for (uint64_t p = max_base + 1ULL; ; ++p) {
        if ((p & 3ULL) == 1ULL && is_prime_mr_u64(p)) {
            if (k2 == 0ULL) {
                k2 = p;
            } else {
                k3 = p;
                break;
            }
        }
    }
    return {k2, k3};
}

}  // namespace

// ============================================================================
// Track 1: Sieve Range Bulk-Query Workload Generators
// ============================================================================

std::vector<uint64_t> generate_sieve_queries_uniform(uint64_t limit,
                                                     size_t count,
                                                     uint64_t seed) {
    if (limit < 2ULL) {
        throw std::invalid_argument(
            "generate_sieve_queries_uniform requires limit >= 2");
    }
    std::vector<uint64_t> queries(count);
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<uint64_t> dist(2ULL, limit);
    for (size_t i = 0U; i < count; ++i) {
        queries[i] = dist(rng);
    }
    return queries;
}

std::vector<uint64_t> generate_sieve_queries_odd(uint64_t limit, size_t count,
                                                 uint64_t seed) {
    if (limit < 3ULL) {
        throw std::invalid_argument(
            "generate_sieve_queries_odd requires limit >= 3");
    }
    const uint64_t max_idx = (limit - 1ULL) / 2ULL;  // Odd n = 2*idx + 1 in [3, limit].
    std::vector<uint64_t> queries(count);
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<uint64_t> dist(1ULL, max_idx);
    for (size_t i = 0U; i < count; ++i) {
        queries[i] = 2ULL * dist(rng) + 1ULL;
    }
    return queries;
}

std::vector<uint64_t>
generate_sieve_queries_primes(const SieveOfEratosthenes& sieve, size_t count,
                              uint64_t seed) {
    const std::vector<uint64_t> all_primes = sieve.extract_primes();
    if (all_primes.empty()) {
        throw std::invalid_argument(
            "generate_sieve_queries_primes requires sieve.limit() >= 2");
    }
    std::vector<uint64_t> queries(count);
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<size_t> dist(0U, all_primes.size() - 1U);
    for (size_t i = 0U; i < count; ++i) {
        queries[i] = all_primes[dist(rng)];
    }
    return queries;
}

// ============================================================================
// Track 2: 64-bit Dataset Generators
// ============================================================================

std::vector<uint64_t> generate_primes_u64(unsigned int bits, size_t count,
                                          uint64_t seed) {
    const Range64 range = bit_range_u64(bits);
    (void)range;
    std::vector<uint64_t> result;
    result.reserve(count);
    if (count == 0U) {
        return result;
    }

    std::mt19937_64 rng(seed);
    std::unordered_set<uint64_t> seen;
    seen.reserve(count * 2U);

    const size_t max_attempts = std::max<size_t>(count * 500U, 50'000U);
    for (size_t attempt = 0U; result.size() < count && attempt < max_attempts;
         ++attempt) {
        const uint64_t cand = random_odd_bits_u64(rng, bits);
        if (is_prime_mr_u64_sinclair(cand) && seen.insert(cand).second) {
            result.push_back(cand);
        }
    }
    return result;
}

std::vector<uint64_t> generate_semiprimes_u64(unsigned int bits, size_t count,
                                              uint64_t seed) {
    const Range64 range = bit_range_u64(bits);
    std::vector<uint64_t> result;
    result.reserve(count);
    if (count == 0U) {
        return result;
    }

    const unsigned int p_bits = bits / 2U;
    std::mt19937_64 rng(seed);
    std::unordered_set<uint64_t> seen;
    seen.reserve(count * 2U);

    const size_t max_attempts = std::max<size_t>(count * 500U, 50'000U);
    for (size_t attempt = 0U; result.size() < count && attempt < max_attempts;
         ++attempt) {
        // Sample random balanced odd prime `p` of exact bit-width `p_bits`.
        uint64_t p = random_odd_bits_u64(rng, p_bits);
        if (!is_prime_mr_u64_sinclair(p)) {
            continue;
        }

        // Compute exact `[q_lo, q_hi]` so `p * q in [range.lo, range.hi]` without overflow.
        const u128 lo_n = range.lo;
        const u128 hi_n = range.hi;
        uint64_t q_lo = static_cast<uint64_t>((lo_n + p - 1U) / p);
        uint64_t q_hi = static_cast<uint64_t>(hi_n / p);
        if ((q_lo & 1ULL) == 0ULL) {
            ++q_lo;
        }
        if ((q_hi & 1ULL) == 0ULL && q_hi > 0ULL) {
            --q_hi;
        }
        if (q_lo > q_hi) {
            continue;
        }

        std::uniform_int_distribution<uint64_t> dist(0ULL, (q_hi - q_lo) / 2ULL);
        uint64_t q = q_lo + 2ULL * dist(rng);
        // Probe a short window to avoid wasting a prime `p`.
        for (int probe = 0; probe < 64 && q <= q_hi; ++probe, q += 2ULL) {
            if (q != p && is_prime_mr_u64_sinclair(q)) {
                const uint64_t n = p * q;
                assert(std::bit_width(n) == static_cast<int>(bits));
                if (seen.insert(n).second) {
                    result.push_back(n);
                }
                break;
            }
        }
    }
    return result;
}

std::vector<uint64_t> generate_odd_composites_u64(unsigned int bits,
                                                  size_t count, uint64_t seed) {
    (void)bit_range_u64(bits);
    std::vector<uint64_t> result;
    result.reserve(count);
    if (count == 0U) {
        return result;
    }

    std::mt19937_64 rng(seed);
    std::unordered_set<uint64_t> seen;
    seen.reserve(count * 2U);

    const size_t max_attempts = std::max<size_t>(count * 100U, 20'000U);
    for (size_t attempt = 0U; result.size() < count && attempt < max_attempts;
         ++attempt) {
        const uint64_t cand = random_odd_bits_u64(rng, bits);
        if (!is_prime_mr_u64_sinclair(cand) && seen.insert(cand).second) {
            result.push_back(cand);
        }
    }
    return result;
}

std::vector<uint64_t> generate_carmichaels_u64(unsigned int bits, size_t count,
                                               uint64_t seed) {
    const Range64 range = bit_range_u64(bits);
    std::vector<uint64_t> result;
    result.reserve(count);
    if (count == 0U) {
        return result;
    }

    std::mt19937_64 rng(seed);
    std::unordered_set<uint64_t> seen;
    seen.reserve(count * 2U);

    // Part 1: Chernick (1939) universal 3-factor family `(6m + 1)(12m + 1)(18m + 1)`
    // (`k1 = 3, k2 = 6, k3 = 9` in `(2*k_i*m + 1)` notation).
    {
        uint64_t m_lo = 0ULL;
        uint64_t m_hi = 0ULL;
        if (find_triple_u_bracket(range.lo, range.hi, 3ULL, 6ULL, 9ULL, m_lo,
                                  m_hi)) {
            const uint64_t span = m_hi - m_lo + 1ULL;
            const uint64_t start_off = rng() % span;
            // Cap Chernick scan so we leave room for generalized families when needed.
            const uint64_t max_steps = std::min<uint64_t>(span, 300'000ULL);
            for (uint64_t s = 0ULL; s < max_steps && result.size() < count; ++s) {
                const uint64_t m = m_lo + ((start_off + s) % span);
                const uint64_t p1 = 6ULL * m + 1ULL;
                if (!is_prime_mr_u64_sinclair(p1)) {
                    continue;
                }
                const uint64_t p2 = 12ULL * m + 1ULL;
                if (!is_prime_mr_u64_sinclair(p2)) {
                    continue;
                }
                const uint64_t p3 = 18ULL * m + 1ULL;
                if (!is_prime_mr_u64_sinclair(p3)) {
                    continue;
                }
                uint64_t n = 0ULL;
                if (eval_triple_u64(m, 3ULL, 6ULL, 9ULL, n) && n >= range.lo &&
                    n <= range.hi) {
                    assert((n - 1ULL) % (p1 - 1ULL) == 0ULL &&
                           (n - 1ULL) % (p2 - 1ULL) == 0ULL &&
                           (n - 1ULL) % (p3 - 1ULL) == 0ULL);
                    if (seen.insert(n).second) {
                        result.push_back(n);
                    }
                }
            }
        }
    }

    // Part 2: Generalized 3-factor Korselt families `(2u + 1)(2*k2*u + 1)(2*k3*u + 1)`
    // for distinct coprime odd pairs `(k2, k3)`. Solves:
    //   2*k3*u + 1 + k3 === 0 (mod k2)  and  2*k2*u + 1 + k2 === 0 (mod k3),
    // which guarantees `(p_i - 1) | (N - 1)` for all three factors!
    static constexpr std::pair<uint64_t, uint64_t> kPairs[] = {
        {3ULL, 5ULL},   {3ULL, 7ULL},   {3ULL, 11ULL},  {3ULL, 13ULL},
        {3ULL, 17ULL},  {3ULL, 19ULL},  {5ULL, 7ULL},   {5ULL, 9ULL},
        {5ULL, 11ULL},  {5ULL, 13ULL},  {5ULL, 17ULL},  {5ULL, 19ULL},
        {7ULL, 9ULL},   {7ULL, 11ULL},  {7ULL, 13ULL},  {7ULL, 15ULL},
        {7ULL, 17ULL},  {7ULL, 19ULL},  {9ULL, 11ULL},  {9ULL, 13ULL},
        {11ULL, 13ULL}, {11ULL, 15ULL}, {11ULL, 17ULL}, {13ULL, 15ULL},
        {13ULL, 17ULL}, {13ULL, 19ULL}, {15ULL, 17ULL}, {17ULL, 19ULL},
    };

    for (const auto& [k2, k3] : kPairs) {
        if (result.size() >= count) {
            break;
        }
        const uint64_t mod = k2 * k3;
        uint64_t r0 = mod;
        for (uint64_t r = 0ULL; r < mod; ++r) {
            if (((2ULL * k3 * r + 1ULL + k3) % k2 == 0ULL) &&
                ((2ULL * k2 * r + 1ULL + k2) % k3 == 0ULL)) {
                r0 = r;
                break;
            }
        }
        if (r0 == mod) {
            continue;
        }

        uint64_t u_lo = 0ULL;
        uint64_t u_hi = 0ULL;
        if (!find_triple_u_bracket(range.lo, range.hi, 1ULL, k2, k3, u_lo, u_hi)) {
            continue;
        }

        // First `u >= u_lo` congruent to `r0 (mod mod)`.
        uint64_t u_first = u_lo - (u_lo % mod) + r0;
        if (u_first < u_lo) {
            u_first += mod;
        }
        if (u_first > u_hi) {
            continue;
        }

        const uint64_t num_slots = (u_hi - u_first) / mod + 1ULL;
        const uint64_t start_slot = rng() % num_slots;
        const uint64_t max_slots = std::min<uint64_t>(num_slots, 40'000ULL);

        for (uint64_t s = 0ULL; s < max_slots && result.size() < count; ++s) {
            const uint64_t u = u_first + ((start_slot + s) % num_slots) * mod;
            const uint64_t p1 = 2ULL * u + 1ULL;
            if (!is_prime_mr_u64_sinclair(p1)) {
                continue;
            }
            const uint64_t p2 = 2ULL * k2 * u + 1ULL;
            if (!is_prime_mr_u64_sinclair(p2)) {
                continue;
            }
            const uint64_t p3 = 2ULL * k3 * u + 1ULL;
            if (!is_prime_mr_u64_sinclair(p3)) {
                continue;
            }
            uint64_t n = 0ULL;
            if (eval_triple_u64(u, 1ULL, k2, k3, n) && n >= range.lo &&
                n <= range.hi) {
                assert((n - 1ULL) % (p1 - 1ULL) == 0ULL &&
                       (n - 1ULL) % (p2 - 1ULL) == 0ULL &&
                       (n - 1ULL) % (p3 - 1ULL) == 0ULL);
                if (seen.insert(n).second) {
                    result.push_back(n);
                }
            }
        }
    }

    return result;
}

std::vector<uint64_t> generate_base2_sprps_u64(unsigned int bits, size_t count,
                                               uint64_t seed) {
    const Range64 range = bit_range_u64(bits);
    std::vector<uint64_t> result;
    result.reserve(count);
    if (count == 0U) {
        return result;
    }

    std::mt19937_64 rng(seed);
    std::unordered_set<uint64_t> seen;
    seen.reserve(count * 2U);

    // 2-factor pseudoprime families `n = p1 * (k * (p1 - 1) + 1)`:
    //   n - 1 = (p1 - 1) * (k * p1 + 1), so `(p1 - 1) | (n - 1)` always holds.
    //   For `k = 2` with `p1 === 1 (mod 4)`, `p2 = 2*p1 - 1 === 1 (mod 8)` makes
    //   2 a quadratic residue mod `p2`, yielding high base-2 SPRP hit rates!
    static constexpr uint64_t kMultipliers[] = {
        2ULL, 3ULL, 4ULL, 5ULL, 6ULL, 8ULL, 9ULL, 10ULL, 12ULL, 15ULL, 16ULL, 18ULL};

    for (uint64_t k : kMultipliers) {
        if (result.size() >= count) {
            break;
        }
        // Solve `k * p1^2 - (k - 1) * p1 in [range.lo, range.hi]` approximately.
        uint64_t p_lo = static_cast<uint64_t>(
            std::sqrt(static_cast<long double>(range.lo) / static_cast<long double>(k)));
        uint64_t p_hi = static_cast<uint64_t>(
            std::sqrt(static_cast<long double>(range.hi) / static_cast<long double>(k))) + 2ULL;

        auto prod_u128 = [k](uint64_t p) noexcept -> u128 {
            return static_cast<u128>(p) * (static_cast<u128>(k) * (p - 1ULL) + 1U);
        };

        if (p_lo < 5ULL) {
            p_lo = 5ULL;
        }
        while (p_lo > 5ULL && prod_u128(p_lo - 1ULL) >= range.lo) {
            --p_lo;
        }
        while (prod_u128(p_lo) < range.lo) {
            ++p_lo;
        }
        while (p_hi > p_lo && prod_u128(p_hi) > range.hi) {
            --p_hi;
        }
        if ((p_lo & 1ULL) == 0ULL) {
            ++p_lo;
        }
        if ((p_hi & 1ULL) == 0ULL && p_hi > 0ULL) {
            --p_hi;
        }
        if (p_lo > p_hi) {
            continue;
        }

        const uint64_t num_odds = (p_hi - p_lo) / 2ULL + 1ULL;
        const uint64_t start_off = rng() % num_odds;
        const uint64_t max_steps = std::min<uint64_t>(num_odds, 200'000ULL);

        for (uint64_t s = 0ULL; s < max_steps && result.size() < count; ++s) {
            const uint64_t p1 = p_lo + 2ULL * ((start_off + s) % num_odds);
            if (!is_prime_mr_u64_sinclair(p1)) {
                continue;
            }
            const u128 p2_wide = static_cast<u128>(k) * (p1 - 1ULL) + 1U;
            if (p2_wide > std::numeric_limits<uint64_t>::max()) {
                continue;
            }
            const uint64_t p2 = static_cast<uint64_t>(p2_wide);
            if (!is_prime_mr_u64_sinclair(p2)) {
                continue;
            }
            const u128 n_wide = static_cast<u128>(p1) * p2;
            if (n_wide < range.lo || n_wide > range.hi) {
                continue;
            }
            const uint64_t n = static_cast<uint64_t>(n_wide);
            if (is_base2_sprp_u64(n) && seen.insert(n).second) {
                result.push_back(n);
            }
        }
    }

    return result;
}

std::vector<uint64_t> generate_arnault_sprps_u64(unsigned int bits,
                                                 size_t count, uint64_t seed) {
    const Range64 range = bit_range_u64(bits);
    std::vector<uint64_t> result;
    result.reserve(count);
    if (count == 0U || bits < 32U) {
        return result;
    }

    std::mt19937_64 rng(seed);
    std::unordered_set<uint64_t> seen;
    seen.reserve(count * 2U);

    // Part 1: 3-factor Arnault (1995) family `p1 = 2u+1, p2 = 2*k2*u+1, p3 = 2*k3*u+1`
    // (simultaneously Carmichael + multi-base SPRP). Effective for `bits >= 52` where
    // the cubic bracket `[u_lo, u_hi]` holds many CRT slots.
    if (bits >= 52U) {
        struct ArnaultSpec64 {
            uint64_t k2;
            uint64_t k3;
            std::vector<uint64_t> bases;
        };

        std::vector<ArnaultSpec64> specs;
        if (bits >= 60U) {
            specs.push_back({13ULL, 17ULL, {2ULL, 3ULL, 5ULL, 7ULL}});
            specs.push_back({13ULL, 17ULL, {2ULL, 3ULL, 5ULL}});
            specs.push_back({13ULL, 29ULL, {2ULL, 3ULL, 5ULL}});
            specs.push_back({17ULL, 29ULL, {2ULL, 3ULL, 5ULL}});
        }
        specs.push_back({5ULL, 13ULL, {2ULL, 3ULL}});
        specs.push_back({5ULL, 17ULL, {2ULL, 3ULL}});
        specs.push_back({13ULL, 17ULL, {2ULL, 3ULL}});
        specs.push_back({5ULL, 29ULL, {2ULL, 3ULL}});
        specs.push_back({13ULL, 29ULL, {2ULL, 3ULL}});
        specs.push_back({17ULL, 29ULL, {2ULL, 3ULL}});
        specs.push_back({5ULL, 37ULL, {2ULL, 3ULL}});

        for (const auto& spec : specs) {
            if (result.size() >= count) {
                break;
            }
            uint64_t u_lo = 0ULL;
            uint64_t u_hi = 0ULL;
            if (!find_triple_u_bracket(range.lo, range.hi, 1ULL, spec.k2,
                                       spec.k3, u_lo, u_hi)) {
                continue;
            }

            uint64_t base_rem = 1ULL;
            uint64_t base_mod = 4ULL;
            auto crt_u64 = [](uint64_t r1, uint64_t m1, uint64_t r2,
                              uint64_t m2) -> std::pair<uint64_t, uint64_t> {
                const uint64_t inv = pow_mod_u64_direct(m1 % m2, m2 - 2ULL, m2);
                const uint64_t diff = (r2 + m2 - (r1 % m2)) % m2;
                const uint64_t k = (diff * inv) % m2;
                return {r1 + m1 * k, m1 * m2};
            };

            const uint64_t lin =
                2ULL * (spec.k2 + spec.k3 + spec.k2 * spec.k3);
            const uint64_t con = 1ULL + spec.k2 + spec.k3;
            auto solve_mod = [&](uint64_t m) -> uint64_t {
                for (uint64_t u = 0ULL; u < m; ++u) {
                    if ((lin * u + con) % m == 0ULL) {
                        return u;
                    }
                }
                return 0ULL;
            };
            std::tie(base_rem, base_mod) =
                crt_u64(base_rem, base_mod, solve_mod(spec.k2), spec.k2);
            std::tie(base_rem, base_mod) =
                crt_u64(base_rem, base_mod, solve_mod(spec.k3), spec.k3);

            std::vector<std::pair<uint64_t, uint64_t>> crt_classes = {
                {base_rem, base_mod}};
            for (uint64_t q : spec.bases) {
                if (q == 2ULL) {
                    continue;
                }
                std::vector<uint64_t> good_u;
                for (uint64_t u = 0ULL; u < q; ++u) {
                    const uint64_t r1 = (2ULL * u + 1ULL) % q;
                    const uint64_t r2 = (2ULL * spec.k2 * u + 1ULL) % q;
                    const uint64_t r3 = (2ULL * spec.k3 * u + 1ULL) % q;
                    if (r1 == 0ULL || r2 == 0ULL || r3 == 0ULL) {
                        continue;
                    }
                    const int l1 = legendre_symbol(r1, q);
                    const int l2 = legendre_symbol(r2, q);
                    const int l3 = legendre_symbol(r3, q);
                    if (l1 == l2 && l2 == l3) {
                        good_u.push_back(u);
                    }
                }
                std::vector<std::pair<uint64_t, uint64_t>> next_classes;
                for (const auto& [r_prev, m_prev] : crt_classes) {
                    for (uint64_t gu : good_u) {
                        next_classes.push_back(crt_u64(r_prev, m_prev, gu, q));
                    }
                }
                crt_classes = std::move(next_classes);
                if (crt_classes.size() > 16U) {
                    crt_classes.resize(16U);
                }
            }

            std::shuffle(crt_classes.begin(), crt_classes.end(), rng);
            for (const auto& [rem, mod] : crt_classes) {
                if (result.size() >= count) {
                    break;
                }
                uint64_t u_first = u_lo - (u_lo % mod) + rem;
                if (u_first < u_lo) {
                    u_first += mod;
                }
                if (u_first > u_hi) {
                    continue;
                }
                const uint64_t num_slots = (u_hi - u_first) / mod + 1ULL;
                const uint64_t start_slot = rng() % num_slots;
                const uint64_t max_slots =
                    std::min<uint64_t>(num_slots, 20'000ULL);

                for (uint64_t s = 0ULL;
                     s < max_slots && result.size() < count; ++s) {
                    const uint64_t u =
                        u_first + ((start_slot + s) % num_slots) * mod;
                    const uint64_t p1 = 2ULL * u + 1ULL;
                    if (!is_prime_mr_u64_sinclair(p1)) {
                        continue;
                    }
                    const uint64_t p2 = 2ULL * spec.k2 * u + 1ULL;
                    if (!is_prime_mr_u64_sinclair(p2)) {
                        continue;
                    }
                    const uint64_t p3 = 2ULL * spec.k3 * u + 1ULL;
                    if (!is_prime_mr_u64_sinclair(p3)) {
                        continue;
                    }
                    uint64_t n = 0ULL;
                    if (!eval_triple_u64(u, 1ULL, spec.k2, spec.k3, n) ||
                        n < range.lo || n > range.hi) {
                        continue;
                    }
                    const Montgomery64 mont(n);
                    const auto [d, sv] = decompose_n_minus_1(n);
                    bool all_fooled = true;
                    for (uint64_t q : spec.bases) {
                        if (!is_sprp_u64(mont, d, sv, q)) {
                            all_fooled = false;
                            break;
                        }
                    }
                    if (all_fooled && seen.insert(n).second) {
                        result.push_back(n);
                    }
                }
            }
        }
    }

    // Part 2: 2-factor multi-base `{2, 3}` (and `{2, 3, 5}`) strong pseudoprimes
    // `n = p1 * (k * (p1 - 1) + 1)` — fills `bits in [32, 51]` (e.g., 32 & 48-bit)
    // and tops up larger ranges if needed.
    static constexpr uint64_t kTwoFactorMults[] = {
        2ULL, 3ULL, 4ULL, 5ULL, 6ULL, 8ULL, 9ULL, 10ULL, 12ULL};
    for (uint64_t k : kTwoFactorMults) {
        if (result.size() >= count) {
            break;
        }
        uint64_t p_lo = static_cast<uint64_t>(
            std::sqrt(static_cast<long double>(range.lo) /
                      static_cast<long double>(k)));
        uint64_t p_hi = static_cast<uint64_t>(
            std::sqrt(static_cast<long double>(range.hi) /
                      static_cast<long double>(k))) + 2ULL;

        auto prod_u128 = [k](uint64_t p) noexcept -> u128 {
            return static_cast<u128>(p) *
                   (static_cast<u128>(k) * (p - 1ULL) + 1U);
        };
        if (p_lo < 5ULL) {
            p_lo = 5ULL;
        }
        while (p_lo > 5ULL && prod_u128(p_lo - 1ULL) >= range.lo) {
            --p_lo;
        }
        while (prod_u128(p_lo) < range.lo) {
            ++p_lo;
        }
        while (p_hi > p_lo && prod_u128(p_hi) > range.hi) {
            --p_hi;
        }
        if ((p_lo & 1ULL) == 0ULL) {
            ++p_lo;
        }
        if ((p_hi & 1ULL) == 0ULL && p_hi > 0ULL) {
            --p_hi;
        }
        if (p_lo > p_hi) {
            continue;
        }

        const uint64_t num_odds = (p_hi - p_lo) / 2ULL + 1ULL;
        const uint64_t start_off = rng() % num_odds;
        const uint64_t max_steps = std::min<uint64_t>(num_odds, 250'000ULL);
        for (uint64_t s = 0ULL; s < max_steps && result.size() < count; ++s) {
            const uint64_t p1 = p_lo + 2ULL * ((start_off + s) % num_odds);
            if (!is_prime_mr_u64_sinclair(p1)) {
                continue;
            }
            const u128 p2_wide = static_cast<u128>(k) * (p1 - 1ULL) + 1U;
            if (p2_wide > std::numeric_limits<uint64_t>::max()) {
                continue;
            }
            const uint64_t p2 = static_cast<uint64_t>(p2_wide);
            if (!is_prime_mr_u64_sinclair(p2)) {
                continue;
            }
            const u128 n_wide = static_cast<u128>(p1) * p2;
            if (n_wide < range.lo || n_wide > range.hi) {
                continue;
            }
            const uint64_t n = static_cast<uint64_t>(n_wide);
            const Montgomery64 mont(n);
            const auto [d, sv] = decompose_n_minus_1(n);
            if (is_sprp_u64(mont, d, sv, 2ULL) &&
                is_sprp_u64(mont, d, sv, 3ULL) && seen.insert(n).second) {
                result.push_back(n);
            }
        }
    }

    return result;
}

std::vector<NamedPseudoprime64> known_adversarial_catalog_u64() {
    return {
        {"Carmichael_561", 561ULL, 0U},
        {"Carmichael_1105", 1105ULL, 0U},
        {"Carmichael_1729", 1729ULL, 0U},
        {"Carmichael_41041", 41041ULL, 0U},
        {"OEIS_A014233_a1_2", 2047ULL, 1U},
        {"OEIS_A014233_a2_2..3", 1373653ULL, 2U},
        {"OEIS_A014233_a3_2..5", 25326001ULL, 3U},
        {"OEIS_A014233_a4_2..7", 3215031751ULL, 4U},
        {"Jaeschke_u32_2_7_61", 4759123141ULL, 1U},
        {"OEIS_A014233_a5_2..11", 2152302898747ULL, 5U},
        {"OEIS_A014233_a6_2..13", 3474749660383ULL, 6U},
        {"OEIS_A014233_a7_2..17", 341550071728321ULL, 7U},
        {"OEIS_A014233_a9_2..23", 3825123056546413051ULL, 9U},
    };
}

Dataset64 generate_dataset_u64(const DatasetConfig64& cfg) {
    Dataset64 ds;
    ds.primes = generate_primes_u64(cfg.bits, cfg.num_primes,
                                    derive_seed(cfg.seed, 1ULL));
    ds.semiprimes = generate_semiprimes_u64(cfg.bits, cfg.num_semiprimes,
                                            derive_seed(cfg.seed, 2ULL));
    ds.composites = generate_odd_composites_u64(cfg.bits, cfg.num_composites,
                                                derive_seed(cfg.seed, 3ULL));

    // Combine diverse adversarial pseudoprimes (deduplicated):
    //   1. Arnault multi-base strong pseudoprimes (hardest),
    //   2. Base-2 strong pseudoprimes,
    //   3. 3-factor Carmichael numbers.
    std::unordered_set<uint64_t> seen_adv;
    auto append_unique = [&](const std::vector<uint64_t>& src) {
        for (uint64_t x : src) {
            if (seen_adv.insert(x).second) {
                ds.adversarial.push_back(x);
            }
        }
    };

    append_unique(generate_arnault_sprps_u64(cfg.bits, cfg.num_arnault_sprps,
                                             derive_seed(cfg.seed, 4ULL)));
    append_unique(generate_base2_sprps_u64(cfg.bits, cfg.num_base2_sprps,
                                           derive_seed(cfg.seed, 5ULL)));
    append_unique(generate_carmichaels_u64(cfg.bits, cfg.num_carmichaels,
                                           derive_seed(cfg.seed, 6ULL)));
    return ds;
}

// ============================================================================
// Track 3 & 4: Multi-Precision GMP Dataset Generators
// ============================================================================

std::vector<mpz_class> generate_primes_mpz(unsigned int bits, size_t count,
                                           uint64_t seed) {
    validate_bits_mpz(bits);
    std::vector<mpz_class> result;
    result.reserve(count);
    if (count == 0U) {
        return result;
    }

    MpzRng rng(seed);
    std::unordered_set<std::string> seen;
    seen.reserve(count * 2U);

    mpz_class cand;
    mpz_class prime;
    const mpz_class hi = (mpz_class(1) << bits) - 1;

    while (result.size() < count) {
        random_odd_bits_mpz(cand, bits, rng);
        // `mpz_nextprime` jumps rapidly to the next BPSW-verified prime;
        // we then double-check exact bit-width and 40-round MR.
        mpz_nextprime(prime.get_mpz_t(), cand.get_mpz_t());
        if (prime > hi) {
            continue;
        }
        assert(mpz_sizeinbase(prime.get_mpz_t(), 2) == bits);
        if (is_prime_mr_probabilistic(prime, 40U, rng) &&
            seen.insert(mpz_key(prime)).second) {
            result.push_back(prime);
        }
    }
    return result;
}

std::vector<mpz_class> generate_semiprimes_mpz(unsigned int bits, size_t count,
                                               uint64_t seed) {
    validate_bits_mpz(bits);
    std::vector<mpz_class> result;
    result.reserve(count);
    if (count == 0U) {
        return result;
    }

    MpzRng rng(seed);
    std::unordered_set<std::string> seen;
    seen.reserve(count * 2U);

    const unsigned int p_bits = bits / 2U;
    const mpz_class lo = mpz_class(1) << (bits - 1U);
    const mpz_class hi = (mpz_class(1) << bits) - 1;

    mpz_class seed_p, p, q_lo, q_hi, span, offset, seed_q, q;
    while (result.size() < count) {
        random_odd_bits_mpz(seed_p, p_bits, rng);
        mpz_nextprime(p.get_mpz_t(), seed_p.get_mpz_t());
        if (mpz_sizeinbase(p.get_mpz_t(), 2) > p_bits) {
            continue;
        }

        // Exact bracket for q so `p * q in [2^{bits-1}, 2^bits - 1]`.
        q_lo = (lo + p - 1) / p;
        q_hi = hi / p;
        if (q_lo >= q_hi) {
            continue;
        }
        span = q_hi - q_lo;
        rng.urandomm(offset.get_mpz_t(), span.get_mpz_t());
        seed_q = q_lo + offset;
        mpz_nextprime(q.get_mpz_t(), seed_q.get_mpz_t());
        if (q > q_hi || q == p) {
            continue;
        }

        const mpz_class n = p * q;
        if (mpz_sizeinbase(n.get_mpz_t(), 2) == bits &&
            seen.insert(mpz_key(n)).second) {
            result.push_back(n);
        }
    }
    return result;
}

std::vector<mpz_class> generate_odd_composites_mpz(unsigned int bits,
                                                   size_t count,
                                                   uint64_t seed) {
    validate_bits_mpz(bits);
    std::vector<mpz_class> result;
    result.reserve(count);
    if (count == 0U) {
        return result;
    }

    MpzRng rng(seed);
    std::unordered_set<std::string> seen;
    seen.reserve(count * 2U);

    mpz_class cand;
    while (result.size() < count) {
        random_odd_bits_mpz(cand, bits, rng);
        if (mpz_probab_prime_p(cand.get_mpz_t(), 25) == 0 &&
            seen.insert(mpz_key(cand)).second) {
            result.push_back(cand);
        }
    }
    return result;
}

std::vector<mpz_class> generate_chernick_carmichaels_mpz(unsigned int bits,
                                                         size_t count,
                                                         uint64_t seed) {
    validate_bits_mpz(bits);
    std::vector<mpz_class> result;
    result.reserve(count);
    if (count == 0U) {
        return result;
    }

    mpz_class m_lo, m_hi;
    find_triple_u_bracket_mpz(bits, 3ULL, 6ULL, 9ULL, m_lo, m_hi);
    if (m_lo > m_hi) {
        return result;
    }

    MpzRng rng(seed);
    std::unordered_set<std::string> seen;
    seen.reserve(count * 2U);

    const mpz_class span = m_hi - m_lo + 1;
    mpz_class start_off;
    rng.urandomm(start_off.get_mpz_t(), span.get_mpz_t());
    mpz_class m_block = m_lo + start_off;
    mpz_class scanned(0);

    constexpr size_t kBlockSize = 32768U;
    std::vector<uint8_t> eliminated(kBlockSize);
    const mpz_class unit_step(1);

    mpz_class m, p1, p2, p3;
    while (result.size() < count && scanned < span) {
        if (m_block > m_hi) {
            m_block = m_lo;
        }
        const mpz_class rem_to_hi = m_hi - m_block + 1;
        const mpz_class rem_total = span - scanned;
        const mpz_class rem_span =
            (rem_to_hi < rem_total) ? rem_to_hi : rem_total;
        const size_t blk =
            (mpz_cmp_u64(rem_span.get_mpz_t(), kBlockSize) < 0)
                ? static_cast<size_t>(mpz_get_u64(rem_span.get_mpz_t()))
                : kBlockSize;

        // Pre-sieve block `[m_block, m_block + blk)` modulo primes `r in [5, 1009]`.
        std::fill_n(eliminated.begin(), blk, uint8_t{0});
        const auto rules =
            build_triple_sieve_rules(m_block, unit_step, 3ULL, 6ULL, 9ULL);
        for (const auto& rule : rules) {
            for (unsigned int j = 0U; j < rule.count; ++j) {
                for (size_t d = static_cast<size_t>(rule.bad_t[j]); d < blk;
                     d += static_cast<size_t>(rule.r)) {
                    eliminated[d] = 1U;
                }
            }
        }

        for (size_t d = 0U; d < blk && result.size() < count; ++d) {
            if (eliminated[d] != 0U) {
                continue;
            }
            m = m_block + static_cast<unsigned long>(d);
            p1 = 6 * m + 1;
            if (mpz_probab_prime_p(p1.get_mpz_t(), 1) == 0) {
                continue;
            }
            p2 = 12 * m + 1;
            if (mpz_probab_prime_p(p2.get_mpz_t(), 1) == 0) {
                continue;
            }
            p3 = 18 * m + 1;
            if (mpz_probab_prime_p(p3.get_mpz_t(), 1) == 0) {
                continue;
            }
            // High-confidence verification of all three prime factors.
            if (is_verified_prime_mpz(p1, rng) &&
                is_verified_prime_mpz(p2, rng) &&
                is_verified_prime_mpz(p3, rng)) {
                const mpz_class n = p1 * p2 * p3;
                if (mpz_sizeinbase(n.get_mpz_t(), 2) == bits &&
                    seen.insert(mpz_key(n)).second) {
                    assert((n - 1) % (p1 - 1) == 0 && (n - 1) % (p2 - 1) == 0 &&
                           (n - 1) % (p3 - 1) == 0);
                    result.push_back(n);
                }
            }
        }

        m_block += static_cast<unsigned long>(blk);
        scanned += static_cast<unsigned long>(blk);
    }

    return result;
}

std::vector<mpz_class>
generate_arnault_sprps_mpz(unsigned int bits, size_t count,
                           const std::vector<uint64_t>& target_primes,
                           uint64_t seed) {
    validate_bits_mpz(bits);
    std::vector<mpz_class> result;
    result.reserve(count);
    if (count == 0U) {
        return result;
    }

    // Deduplicate and sort target prime bases; ensure `2` is always included and all are prime.
    std::vector<uint64_t> active_bases = target_primes;
    for (uint64_t q : active_bases) {
        if (!is_prime_mr_u64(q)) {
            throw std::invalid_argument(
                "generate_arnault_sprps_mpz: all target_primes must be prime");
        }
    }
    if (active_bases.empty()) {
        active_bases.push_back(2ULL);
    }
    std::sort(active_bases.begin(), active_bases.end());
    active_bases.erase(std::unique(active_bases.begin(), active_bases.end()),
                       active_bases.end());

    // Trim largest bases if the CRT modulus `4 * k2 * k3 * prod(odd q)` would leave
    // insufficient search space for exact bit-width `bits`.
    // Supporting up to 64 distinct Legendre-aligned CRT residue classes expands the
    // available candidate pool; at 128-bit with `count = 40` (Track 3), trimming
    // retains 6 bases (`{2..13}` pass SPRP, then rejected at base `17`).
    // Smaller `count` (e.g., `count = 3` in `test_dataset_gen.cpp`) may retain 7 bases due to the slot threshold.
    uint64_t k2 = 0ULL;
    uint64_t k3 = 0ULL;
    mpz_class u_lo, u_hi;
    mpz_class mod;
    std::vector<mpz_class> rems;

    auto build_crt = [&]() -> bool {
        const uint64_t max_base = active_bases.back();
        std::tie(k2, k3) = select_arnault_multipliers(max_base);
        find_triple_u_bracket_mpz(bits, 1ULL, k2, k3, u_lo, u_hi);
        if (u_lo > u_hi) {
            return false;
        }

        rems = {mpz_class(1)};
        mod = 4;  // u === 1 (mod 4) => p_i === 3 (mod 8) => (2/p_i) = -1.

        auto crt_merge_all = [&](const std::vector<uint64_t>& rs, uint64_t m) {
            const mpz_class m_z = mpz_from_u64(m);
            mpz_class inv;
            const int ok =
                mpz_invert(inv.get_mpz_t(), mod.get_mpz_t(), m_z.get_mpz_t());
            assert(ok != 0);
            (void)ok;

            std::vector<mpz_class> next_rems;
            next_rems.reserve(std::min<size_t>(rems.size() * rs.size(), 64U));
            for (const mpz_class& r_prev : rems) {
                for (uint64_t r : rs) {
                    mpz_class diff = (mpz_from_u64(r) - r_prev) % m_z;
                    if (diff < 0) {
                        diff += m_z;
                    }
                    const mpz_class k = (diff * inv) % m_z;
                    next_rems.push_back(r_prev + mod * k);
                    if (next_rems.size() >= 64U) {
                        break;
                    }
                }
                if (next_rems.size() >= 64U) {
                    break;
                }
            }
            rems = std::move(next_rems);
            mod *= m_z;
        };

        const uint64_t lin = 2ULL * (k2 + k3 + k2 * k3);
        const uint64_t con = 1ULL + k2 + k3;
        auto solve_linear = [&](uint64_t m) -> uint64_t {
            for (uint64_t u = 0ULL; u < m; ++u) {
                if ((lin * u + con) % m == 0ULL) {
                    return u;
                }
            }
            assert(false);
            return 0ULL;
        };
        crt_merge_all({solve_linear(k2)}, k2);
        crt_merge_all({solve_linear(k3)}, k3);

        for (uint64_t q : active_bases) {
            if (q == 2ULL) {
                continue;
            }
            std::vector<uint64_t> good_u;
            for (uint64_t u = 0ULL; u < q; ++u) {
                const uint64_t r1 = (2ULL * u + 1ULL) % q;
                const uint64_t r2 = (2ULL * k2 * u + 1ULL) % q;
                const uint64_t r3 = (2ULL * k3 * u + 1ULL) % q;
                if (r1 == 0ULL || r2 == 0ULL || r3 == 0ULL) {
                    continue;
                }
                const int l1 = legendre_symbol(r1, q);
                const int l2 = legendre_symbol(r2, q);
                const int l3 = legendre_symbol(r3, q);
                if (l1 == l2 && l2 == l3) {
                    good_u.push_back(u);
                }
            }
            if (good_u.empty()) {
                return false;
            }
            crt_merge_all(good_u, q);
        }

        // Combined candidate slots across all kept CRT residue classes.
        const mpz_class slots_per_class = (u_hi - u_lo) / mod;
        const mpz_class total_slots =
            slots_per_class * mpz_from_u64(rems.size());
        if (active_bases.size() <= 2U) {
            return slots_per_class >= 1 &&
                   total_slots >= mpz_from_u64(count);
        }
        return slots_per_class >= 8 &&
               total_slots >= mpz_from_u64(std::max<size_t>(count * 500U, 2048U));
    };

    while (!build_crt()) {
        if (active_bases.size() <= 2U) {
            throw std::runtime_error(
                "generate_arnault_sprps_mpz: insufficient search space for target bits");
        }
        active_bases.pop_back();
    }

    MpzRng rng(seed);
    std::mt19937_64 shuffle_rng(seed ^ 0xA5A55A5AULL);
    std::shuffle(rems.begin(), rems.end(), shuffle_rng);

    std::unordered_set<std::string> seen;
    seen.reserve(count * 2U);

    constexpr size_t kBlockSize = 16384U;
    std::vector<uint8_t> eliminated(kBlockSize);
    const mpz_class k2_z = mpz_from_u64(k2);
    const mpz_class k3_z = mpz_from_u64(k3);

    mpz_class u, p1, p2, p3;
    for (const mpz_class& rem : rems) {
        if (result.size() >= count) {
            break;
        }
        mpz_class u_first = u_lo - (u_lo % mod) + rem;
        if (u_first < u_lo) {
            u_first += mod;
        }
        if (u_first > u_hi) {
            continue;
        }
        const mpz_class num_slots = (u_hi - u_first) / mod + 1;
        mpz_class start_slot;
        rng.urandomm(start_slot.get_mpz_t(), num_slots.get_mpz_t());
        mpz_class u_block = u_first + start_slot * mod;
        mpz_class scanned_slots(0);

        while (result.size() < count && scanned_slots < num_slots) {
            if (u_block > u_hi) {
                u_block = u_first;
            }
            const mpz_class rem_to_hi = (u_hi - u_block) / mod + 1;
            const mpz_class rem_total = num_slots - scanned_slots;
            const mpz_class rem_slots =
                (rem_to_hi < rem_total) ? rem_to_hi : rem_total;
            const size_t blk =
                (mpz_cmp_u64(rem_slots.get_mpz_t(), kBlockSize) < 0)
                    ? static_cast<size_t>(mpz_get_u64(rem_slots.get_mpz_t()))
                    : kBlockSize;

            std::fill_n(eliminated.begin(), blk, uint8_t{0});
            const auto rules =
                build_triple_sieve_rules(u_block, mod, 1ULL, k2, k3);
            for (const auto& rule : rules) {
                for (unsigned int j = 0U; j < rule.count; ++j) {
                    for (size_t t = static_cast<size_t>(rule.bad_t[j]); t < blk;
                         t += static_cast<size_t>(rule.r)) {
                        eliminated[t] = 1U;
                    }
                }
            }

            for (size_t t = 0U; t < blk && result.size() < count; ++t) {
                if (eliminated[t] != 0U) {
                    continue;
                }
                u = u_block + static_cast<unsigned long>(t) * mod;
                p1 = 2 * u + 1;
                if (mpz_probab_prime_p(p1.get_mpz_t(), 1) == 0) {
                    continue;
                }
                p2 = 2 * k2_z * u + 1;
                if (mpz_probab_prime_p(p2.get_mpz_t(), 1) == 0) {
                    continue;
                }
                p3 = 2 * k3_z * u + 1;
                if (mpz_probab_prime_p(p3.get_mpz_t(), 1) == 0) {
                    continue;
                }
                if (is_verified_prime_mpz(p1, rng) &&
                    is_verified_prime_mpz(p2, rng) &&
                    is_verified_prime_mpz(p3, rng)) {
                    const mpz_class n = p1 * p2 * p3;
                    if (mpz_sizeinbase(n.get_mpz_t(), 2) != bits) {
                        continue;
                    }
                    // Confirm SPRP for every active prime base.
                    const MpzSprpContext ctx(n);
                    bool all_fooled = true;
                    for (uint64_t q : active_bases) {
                        if (!ctx.is_sprp_u64(q)) {
                            all_fooled = false;
                            break;
                        }
                    }
                    if (all_fooled && seen.insert(mpz_key(n)).second) {
                        result.push_back(n);
                    }
                }
            }

            u_block += static_cast<unsigned long>(blk) * mod;
            scanned_slots += static_cast<unsigned long>(blk);
        }
    }

    return result;
}

DatasetBigInt generate_dataset_mpz(const DatasetConfigBigInt& cfg) {
    DatasetBigInt ds;
    ds.primes = generate_primes_mpz(cfg.bits, cfg.num_primes,
                                    derive_seed(cfg.seed, 11ULL));
    ds.semiprimes = generate_semiprimes_mpz(cfg.bits, cfg.num_semiprimes,
                                            derive_seed(cfg.seed, 12ULL));
    ds.composites = generate_odd_composites_mpz(cfg.bits, cfg.num_composites,
                                                derive_seed(cfg.seed, 13ULL));

    std::unordered_set<std::string> seen_adv;
    auto append_unique = [&](const std::vector<mpz_class>& src) {
        for (const mpz_class& x : src) {
            if (seen_adv.insert(mpz_key(x)).second) {
                ds.adversarial.push_back(x);
            }
        }
    };

    append_unique(generate_arnault_sprps_mpz(cfg.bits, cfg.num_arnault_sprps,
                                             cfg.arnault_bases,
                                             derive_seed(cfg.seed, 14ULL)));
    append_unique(generate_chernick_carmichaels_mpz(
        cfg.bits, cfg.num_carmichaels, derive_seed(cfg.seed, 15ULL)));
    return ds;
}

}  // namespace primality
