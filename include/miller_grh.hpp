#pragma once

#include "modular_arith.hpp"
#include "sieve.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <gmpxx.h>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

namespace primality {

// ============================================================================
// GRH Witness Bounds & Base-Iteration Policies
// ============================================================================

/// Explicit GRH upper bound `B = floor(c * (ln n)^2)` on the least prime witness
/// outside a proper subgroup `G_n < (Z/nZ)*` (see docs/theory.md Section 4.3).
///
/// Complete Proof Chain (docs/theory.md):
///   1. Proper Subgroup Containment (Theorem 4.3):
///      For EVERY odd composite `n > 2` (including prime powers `p^e` and Carmichael
///      numbers), the strong liar set `S(n)` is contained inside a proper subgroup
///      `G_n = { a in (Z/nZ)* : a^{2^k * d} === +-1 (mod n) } != (Z/nZ)*`.
///   2. Character Separation via Pontryagin Duality (Theorem 2.8):
///      Because `(Z/nZ)* / G_n` is a non-trivial finite abelian group, pulling back
///      a non-trivial character of the quotient yields a non-principal Dirichlet
///      character `chi (mod n)` satisfying `chi(g) = 1` for all `g in G_n` (and `chi(a) = 0`
///      whenever `gcd(a, n) > 1`).
///   3. Reduction from Integer Bases to Prime Bases (Corollary 2.9):
///      Since `G_n` is closed under multiplication, if every prime `l <= B` satisfied
///      `l \nmid n` and `(l mod n) in G_n`, unique factorization would force every
///      integer `a <= B` into `G_n`. Hence testing primes `l <= B` is algebraically
///      equivalent to testing all integers `a <= B`.
///   4. Explicit Analytic Bounds under GRH (Theorem 2.13 / Section 4.3):
///      Assuming GRH for Dirichlet L-functions `L(s, chi)`, the Explicit Formula
///      balances main term `~ x` against zero sum `O(x^{1/2} ln n)`, forcing a prime
///      `l <= c * (ln n)^2` with `chi(l) != 1` (either `l | n` or `l notin S(n)`).
enum class GRHBound {
    /// Eric Bach (1990, Math. Comp. 55, Theorem 2):
    /// `B = floor(2 * (ln n)^2)`, valid unconditionally under GRH for all `n >= 3`.
    Bach,

    /// Youness Lamzouri, Xiannan Li, & Kannan Soundararajan (2015, Math. Comp. 84,
    /// Theorem 1.1; 2017 Corrigendum, Math. Comp. 86):
    /// `B = floor((ln n)^2)` for `n >= 3000`, PROVIDED `n` has no prime divisor `<= B`
    /// (so the prime-divisor correction term `B(n)` vanishes; our loop checks `l | n`
    /// as a fast single-limb composite early-exit before each SPRP test, while `is_sprp_u64`
    /// itself also rejects any prime divisor `l < n`).
    /// Automatically falls back to Bach's `2 * (ln n)^2` bound for `n < 3000`.
    LLS
};

/// Base iteration strategy for Miller's GRH test (see docs/theory.md Cor. 2.9 & Sec. 5.2).
enum class BaseMode {
    /// Test only prime bases `l <= min(n - 1, B)`.
    /// Shrinks base count by `~ ln(B)` from `Theta(log^2 n)` to `pi(B) = Theta(log^2 n / log log n)`,
    /// achieving worst-case bit complexity `O(log^4 n)` under `O(b log b)` multiplication.
    PrimesOnly,

    /// Test all consecutive integer bases `a in {2, 3, ..., min(n - 1, B)}`.
    /// Included to isolate and measure the empirical `Theta(log log n)` prime-base speedup.
    AllIntegers
};

/// Threshold `n >= 3000` above which LLS (2015/2017) applies with constant `c = 1`.
/// Note: For all `3 <= n < 3000`, Bach's fallback `floor(2 * (ln n)^2)` strictly exceeds
/// `sqrt(n)`, so trial divisibility up to `B` already factors every composite `< 3000`
/// unconditionally!
inline constexpr uint64_t kLlsMinThreshold = 3000ULL;

namespace detail {

/// Exact arbitrary-precision tie-breaker invoked ONLY on the `~10^{-16}`-measure boundary
/// band where outward-rounded `long double` interval endpoints straddle an integer.
///
/// Decides `c * (ln n)^2 >= m  <=>  n >= exp(sqrt(m / c))` (`m in [1, 2^64 - 1]`, `c in {1, 2}`).
///
/// Rigorous Dynamic Error Envelope & Lindemann-Weierstrass Termination Guarantee:
///   1. Because `m < 2^64`, `x = sqrt(m / c) < 2^{(bit_width(m) + 1)/2} <= 2^32`.
///      Argument halving `y = x / 2^k < 2^{-16}` performs `k <= k_max <= 48` halvings.
///   2. Evaluating `exp(y) = sum_{j=0}^{J} y^j / j!` at working precision `work_prec`
///      until `term < 2^{-(work_prec + 16)}` followed by `k` squarings has total
///      combined `sqrt` + halving + Taylor + squaring relative error strictly below
///      `8 * J * 2^k * 2^{-work_prec} <= 2^{k + bit_width(J) + 3} * 2^{-work_prec}`,
///      dominated by >8192x by `err := sum * 2^{-(work_prec - loss_bits)}` where
///      `loss_bits = k + bit_width(J) + 16` scales dynamically for ANY bit length.
///   3. By the Lindemann-Weierstrass Theorem (1882), `sqrt(m / c) > 0` is non-zero algebraic,
///      so `exp(sqrt(m / c))` is transcendental and can NEVER equal the integer `n`!
///      Hence `|n - exp(sqrt(m / c))| > 0` strictly, and adaptive precision doubling
///      (`extra_bits = 128, 256, 512, ...`) separates `n` from `exp(sqrt(m / c))` cleanly.
[[nodiscard]] inline bool
grh_bound_ge_mpf(const mpz_t n, uint64_t m, unsigned int coeff,
                 mp_bitcnt_t initial_extra_bits = 128UL,
                 size_t* iterations_out = nullptr) noexcept {
    assert(mpz_sgn(n) > 0);
    assert(coeff == 1U || coeff == 2U);
    assert(initial_extra_bits >= 8UL);
    if (m == 0ULL) {
        if (iterations_out != nullptr) {
            *iterations_out = 0U;
        }
        return true;
    }
    const mp_bitcnt_t n_bits = static_cast<mp_bitcnt_t>(mpz_sizeinbase(n, 2));
    const mp_bitcnt_t k_max = static_cast<mp_bitcnt_t>(
        (static_cast<unsigned int>(std::bit_width(m)) + 1U) / 2U + 16U);
    const mp_bitcnt_t max_extra_bits =
        std::max<mp_bitcnt_t>(4096UL, initial_extra_bits);

    mpz_t m_z;
    mpz_init(m_z);
    mpz_set_u64(m_z, m);

    bool decided = false;
    bool result = true;  // Conservative fallback: never underestimate GRH witness bound.
    size_t iters = 0U;

    for (mp_bitcnt_t extra_bits = initial_extra_bits;
         extra_bits <= max_extra_bits && !decided; extra_bits *= 2UL) {
        ++iters;
        const mp_bitcnt_t target_prec =
            std::max<mp_bitcnt_t>(64UL, n_bits + extra_bits);
        const mp_bitcnt_t loss_est =
            k_max + static_cast<mp_bitcnt_t>(std::bit_width(target_prec)) + 16UL;
        const mp_bitcnt_t work_prec = target_prec + loss_est;

        mpf_t x, y, sum, term, tol, nf, err, bound_hi, bound_lo;
        mpf_init2(x, work_prec);
        mpf_init2(y, work_prec);
        mpf_init2(sum, work_prec);
        mpf_init2(term, work_prec);
        mpf_init2(tol, work_prec);
        mpf_init2(nf, work_prec);
        mpf_init2(err, work_prec);
        mpf_init2(bound_hi, work_prec);
        mpf_init2(bound_lo, work_prec);

        mpf_set_z(x, m_z);  // Lossless because work_prec >= 64 + loss_est > 64.
        if (coeff == 2U) {
            mpf_div_2exp(x, x, 1U);
        }
        mpf_sqrt(x, x);

        // Halve x until y = x / 2^k < 2^{-16} (k <= k_max <= 48).
        mpf_set(y, x);
        unsigned int k = 0U;
        while (mpf_cmp_d(y, 1.0 / 65536.0) >= 0) {
            mpf_div_2exp(y, y, 1U);
            ++k;
        }

        // Taylor series exp(y) = sum_{j>=0} y^j / j! truncated at term < 2^{-(work_prec + 16)}.
        // Since 0 < y < 2^{-16}, each term shrinks by > 2^{16}, converging in < work_prec/16 + 2 steps.
        mpf_set_ui(sum, 1UL);
        mpf_set_ui(term, 1UL);
        mpf_set_ui(tol, 1UL);
        mpf_div_2exp(tol, tol, work_prec + 16U);

        const unsigned long max_terms =
            static_cast<unsigned long>(work_prec / 10U + 64U);
        unsigned long terms_used = 1UL;
        for (unsigned long j = 1UL; j <= max_terms; ++j) {
            terms_used = j;
            mpf_mul(term, term, y);
            mpf_div_ui(term, term, j);
            mpf_add(sum, sum, term);
            if (mpf_cmp(term, tol) < 0) {
                break;
            }
        }

        // Reconstruct exp(x) = exp(y)^{2^k} via k repeated squarings.
        for (unsigned int i = 0U; i < k; ++i) {
            mpf_mul(sum, sum, sum);
        }

        // Dynamic certified rounding envelope [sum - err, sum + err].
        // Soundness is guaranteed by this explicit conservative error margin (`loss_bits`) rather than IEEE directed rounding.
        const mp_bitcnt_t loss_bits =
            static_cast<mp_bitcnt_t>(k) +
            static_cast<mp_bitcnt_t>(std::bit_width(terms_used)) + 16UL;
        assert(work_prec > loss_bits);
        mpf_div_2exp(err, sum, work_prec - loss_bits);
        mpf_add(bound_hi, sum, err);
        mpf_sub(bound_lo, sum, err);

        mpf_set_z(nf, n);  // Lossless because work_prec > n_bits + extra_bits > n_bits.
        if (mpf_cmp(nf, bound_hi) >= 0) {
            result = true;
            decided = true;
        } else if (mpf_cmp(nf, bound_lo) <= 0) {
            result = false;
            decided = true;
        }

        mpf_clear(bound_lo);
        mpf_clear(bound_hi);
        mpf_clear(err);
        mpf_clear(nf);
        mpf_clear(tol);
        mpf_clear(term);
        mpf_clear(sum);
        mpf_clear(y);
        mpf_clear(x);
    }

    mpz_clear(m_z);
    if (iterations_out != nullptr) {
        *iterations_out = iters;
    }
    return result;
}

/// Resolves exact `floor(c * (ln n)^2)` when interval endpoints `[b_lo, b_hi]` disagree.
[[nodiscard]] inline uint64_t
resolve_grh_bound_boundary(const mpz_t n, uint64_t b_lo, uint64_t b_hi,
                           unsigned int coeff) noexcept {
    for (uint64_t candidate = b_hi; candidate > b_lo; --candidate) {
        if (grh_bound_ge_mpf(n, candidate, coeff)) {
            return candidate;
        }
    }
    return b_lo;
}

}  // namespace detail

/// Computes the exact GRH witness bound `B = floor(c * (ln n)^2)` for `uint64_t` `n`.
/// Returns `0` for `n < 3`. Primality tests clamp to `eff_bound = min(n - 1, B)`.
///
/// Two-Tier Certified Evaluation:
///   - Fast path (`> 99.999999999999%` of inputs): Outward-rounded `long double`
///     interval `[b_lo, b_hi]` agrees (`b_lo == b_hi`) in `O(1)` with zero allocations.
///   - Boundary path (`c * (ln n)^2` within `~10^{-16}` of an integer): Invokes
///     arbitrary-precision `grh_bound_ge_mpf` so a required prime witness is never dropped.
[[nodiscard]] inline uint64_t grh_bound_u64(uint64_t n,
                                            GRHBound bound) noexcept {
    if (n < 3ULL) {
        return 0ULL;
    }
    constexpr long double kEps = std::numeric_limits<long double>::epsilon();
    constexpr long double kLnMargin = 16.0L * kEps;
    constexpr long double kSqMargin = 4.0L * kEps;

    const unsigned int coeff_u =
        (bound == GRHBound::LLS && n >= kLlsMinThreshold) ? 1U : 2U;
    const long double coeff = static_cast<long double>(coeff_u);
    // Even on 53-bit IEEE binary64 `long double`, casting `uint64_t` (`n >= 3`) incurs
    // `<= 0.5 * kEps` relative error, contributing `< 0.5 * kEps / ln(3) < 0.46 * kEps`
    // to `ln(n)`, so combined conversion + `libm` error is `< 1.5 * kEps << 16 * kEps`.
    const long double ln_n = std::log(static_cast<long double>(n));
    const long double ln_lo = ln_n * (1.0L - kLnMargin);
    const long double ln_hi = ln_n * (1.0L + kLnMargin);

    const uint64_t b_lo =
        static_cast<uint64_t>(std::floor(coeff * ln_lo * ln_lo * (1.0L - kSqMargin)));
    const uint64_t b_hi =
        static_cast<uint64_t>(std::floor(coeff * ln_hi * ln_hi * (1.0L + kSqMargin)));
    if (b_lo == b_hi) [[likely]] {
        return b_hi;
    }

    mpz_t n_z;
    mpz_init(n_z);
    mpz_set_u64(n_z, n);
    const uint64_t exact =
        detail::resolve_grh_bound_boundary(n_z, b_lo, b_hi, coeff_u);
    mpz_clear(n_z);
    return exact;
}

/// Computes the exact GRH witness bound `B = floor(c * (ln n)^2)` for `mpz_class` `n`.
/// Returns `0` for `n < 3`. Combines `O(1)` `ln_mpz_interval` fast-path certification
/// with `grh_bound_ge_mpf` boundary tie-breaking for arbitrary bit lengths.
[[nodiscard]] inline uint64_t grh_bound_mpz(const mpz_class& n, GRHBound bound) {
    if (n < 3) {
        return 0ULL;
    }
    constexpr long double kSqMargin =
        4.0L * std::numeric_limits<long double>::epsilon();

    const LnInterval ln_iv = ln_mpz_interval(n);
    const bool use_lls =
        (bound == GRHBound::LLS &&
         mpz_cmp_u64(n.get_mpz_t(), kLlsMinThreshold) >= 0);
    const unsigned int coeff_u = use_lls ? 1U : 2U;
    const long double coeff = static_cast<long double>(coeff_u);

    const long double val_lo =
        std::floor(coeff * ln_iv.lo * ln_iv.lo * (1.0L - kSqMargin));
    const long double val_hi =
        std::floor(coeff * ln_iv.hi * ln_iv.hi * (1.0L + kSqMargin));
    // `ldexp(1.0L, 64) == 2^64` is exact in every IEEE binary floating-point format
    // (avoiding `static_cast<long double>(UINT64_MAX)`, which rounds up to 2^64 on 53-bit long double).
    if (val_hi >= std::ldexp(1.0L, 64)) {
        throw std::overflow_error("grh_bound_mpz: bound exceeds uint64_t");
    }

    const uint64_t b_lo = static_cast<uint64_t>(val_lo);
    const uint64_t b_hi = static_cast<uint64_t>(val_hi);
    if (b_lo == b_hi) [[likely]] {
        return b_hi;
    }
    return detail::resolve_grh_bound_boundary(n.get_mpz_t(), b_lo, b_hi, coeff_u);
}

// ============================================================================
// Reusable Precomputed Prime Table for Miller-GRH
// ============================================================================

/// Immutable-query ascending table of all primes `<= max_covered()`.
///
/// Benchmark Role (implementation_plan.md Phase 3 & Phase 4):
///   Decouples the `O(B log log B)` sieve cost of generating prime bases `l <= B`
///   from the `O(pi(B) * b * M(b))` modular exponentiation loop so Phase 4 can measure
///   both precomputed-table throughput and per-call-sieve latency cleanly.
///   Safe for concurrent multi-threaded reads whenever `ensure_covered` is not mutating it.
class PrimeTable {
public:
    PrimeTable() = default;

    explicit PrimeTable(uint64_t max_limit)
        : max_covered_(max_limit), primes_(segmented_primes_up_to(max_limit)) {}

    /// Expands table coverage lazily if `required_limit > max_covered()`.
    void ensure_covered(uint64_t required_limit) {
        if (required_limit > max_covered_) {
            primes_ = segmented_primes_up_to(required_limit);
            max_covered_ = required_limit;
        }
    }

    /// Returns `pi(limit)` = count of primes `<= limit` in `O(log pi(max_covered))` via binary search.
    /// Throws `std::out_of_range` if `limit > max_covered()`.
    [[nodiscard]] size_t count_up_to(uint64_t limit) const {
        if (limit > max_covered_) {
            throw std::out_of_range(
                "PrimeTable::count_up_to: limit exceeds table coverage");
        }
        const auto it = std::upper_bound(primes_.begin(), primes_.end(), limit);
        return static_cast<size_t>(it - primes_.begin());
    }

    [[nodiscard]] uint64_t max_covered() const noexcept { return max_covered_; }
    [[nodiscard]] std::span<const uint64_t> primes() const noexcept {
        return primes_;
    }
    [[nodiscard]] size_t size() const noexcept { return primes_.size(); }

private:
    uint64_t max_covered_ = 0ULL;
    std::vector<uint64_t> primes_;
};

// ============================================================================
// Refined Miller-GRH Deterministic Primality Test (64-bit, SPRP Formulation)
// ============================================================================

namespace detail {

/// Hot 64-bit Miller-GRH kernel iterating over sorted prime bases `l <= eff_bound < n`.
/// Worst-case cost (`n` prime): `pi(B)` SPRP tests = `O((log^3 n / log log n))` Montgomery multiplies.
[[nodiscard]] inline bool
miller_grh_u64_with_primes(uint64_t n, uint64_t eff_bound,
                           std::span<const uint64_t> primes) noexcept {
    const Montgomery64 mont(n);
    const auto [d, s] = decompose_n_minus_1(n);

    for (uint64_t l : primes) {
        if (l > eff_bound) {
            break;
        }
        // Step 5b (docs/theory.md Section 4.1 & 4.3):
        // Because `eff_bound <= n - 1`, every prime `l` here satisfies `2 <= l < n`.
        // `n % l == 0` serves as an early-exit composite filter (`is_sprp_u64` already
        // returns `false` for any prime divisor `l < n`).
        if (n % l == 0ULL) {
            return false;
        }
        if (!is_sprp_u64(mont, d, s, l)) {
            return false;
        }
    }
    return true;
}

}  // namespace detail

/// Deterministic Miller-GRH primality test (`uint64_t`) reusing a precomputed `PrimeTable`.
/// Throws `std::out_of_range` if `table.max_covered() < min(n - 1, B)` (never silently
/// truncates witness verification).
[[nodiscard]] inline bool is_prime_miller_grh(uint64_t n, GRHBound bound,
                                              const PrimeTable& table) {
    if (n < 2ULL) {
        return false;
    }
    if (n == 2ULL || n == 3ULL) {
        return true;
    }
    if ((n & 1ULL) == 0ULL) {
        return false;
    }

    // Clamping to `n - 1` handles tiny odd integers `n <= B` cleanly: any composite `n`
    // has its smallest prime factor `p <= sqrt(n) <= n - 1`, caught immediately by `n % l == 0`.
    const uint64_t eff_bound = std::min<uint64_t>(n - 1U, grh_bound_u64(n, bound));
    if (table.max_covered() < eff_bound) {
        throw std::out_of_range(
            "is_prime_miller_grh: PrimeTable does not cover required GRH bound");
    }
    return detail::miller_grh_u64_with_primes(n, eff_bound, table.primes());
}

/// Deterministic Miller-GRH primality test (`uint64_t`) with configurable `BaseMode`:
///   - `BaseMode::PrimesOnly`: generates primes `<= min(n - 1, B)` per call via
///     `segmented_primes_up_to` (measures standalone cost without precomputed table).
///   - `BaseMode::AllIntegers`: tests all integer bases `a in [2, min(n - 1, B)]`.
[[nodiscard]] inline bool
is_prime_miller_grh(uint64_t n, GRHBound bound = GRHBound::LLS,
                    BaseMode mode = BaseMode::PrimesOnly) {
    if (n < 2ULL) {
        return false;
    }
    if (n == 2ULL || n == 3ULL) {
        return true;
    }
    if ((n & 1ULL) == 0ULL) {
        return false;
    }

    const uint64_t eff_bound = std::min<uint64_t>(n - 1U, grh_bound_u64(n, bound));

    if (mode == BaseMode::PrimesOnly) {
        const std::vector<uint64_t> primes = segmented_primes_up_to(eff_bound);
        return detail::miller_grh_u64_with_primes(n, eff_bound, primes);
    }

    // BaseMode::AllIntegers: iterating a = 2, 3, ..., eff_bound visits any prime divisor
    // p <= eff_bound before any composite multiple of p, guaranteeing gcd(a, n) = 1
    // whenever `n % a != 0` and enforcing LLS's no-small-prime-factor condition.
    const Montgomery64 mont(n);
    const auto [d, s] = decompose_n_minus_1(n);

    for (uint64_t a = 2ULL; a <= eff_bound; ++a) {
        if (n % a == 0ULL) {
            return false;
        }
        if (!is_sprp_u64(mont, d, s, a)) {
            return false;
        }
    }
    return true;
}

// ============================================================================
// Refined Miller-GRH Deterministic Primality Test (Multi-Precision GMP)
// ============================================================================

namespace detail {

/// Computes `min(n - 1, raw_bound)` in `O(1)` with zero heap allocations for odd `n >= 5`.
[[nodiscard]] inline uint64_t
clamp_bound_to_n_minus_1(const mpz_class& n, uint64_t raw_bound) {
    if (mpz_cmp_u64(n.get_mpz_t(), raw_bound) <= 0) {
        return mpz_get_u64(n.get_mpz_t()) - 1ULL;
    }
    return raw_bound;
}

/// Hot multi-precision Miller-GRH loop over prime bases `l <= eff_bound < n`.
/// Worst-case bit complexity (`b`-bit prime): `O(pi(B) * b * M(b)) = O((b^3 / log b) * M(b))`,
/// which simplifies cleanly to `O(b^4) = O(log^4 n)` when `M(b) = O(b log b)`.
[[nodiscard]] inline bool
miller_grh_mpz_with_primes(const mpz_class& n, uint64_t eff_bound,
                           std::span<const uint64_t> primes) {
    const MpzSprpContext ctx(n);
    mpz_t div_scratch;
    mpz_init(div_scratch);

    bool is_prime = true;
    for (uint64_t l : primes) {
        if (l > eff_bound) {
            break;
        }
        // Step 5b: Fast single-limb exact divisibility check `l | n` (`2 <= l < n`),
        // acting as an early-exit composite filter (`is_sprp_u64` also rejects `l | n`)
        // and explicitly ruling out prime divisors `<= B` for LLS Theorem 1.1(2).
        if (mpz_is_divisible_u64(n.get_mpz_t(), l, div_scratch)) {
            is_prime = false;
            break;
        }
        if (!ctx.is_sprp_u64(l)) {
            is_prime = false;
            break;
        }
    }

    mpz_clear(div_scratch);
    return is_prime;
}

}  // namespace detail

/// Deterministic Miller-GRH primality test (`mpz_class`) reusing a precomputed `PrimeTable`.
/// Throws `std::out_of_range` if `table.max_covered() < min(n - 1, B)`.
[[nodiscard]] inline bool is_prime_miller_grh(const mpz_class& n,
                                              GRHBound bound,
                                              const PrimeTable& table) {
    if (n < 2) {
        return false;
    }
    if (n == 2 || n == 3) {
        return true;
    }
    if (mpz_even_p(n.get_mpz_t())) {
        return false;
    }

    const uint64_t eff_bound =
        detail::clamp_bound_to_n_minus_1(n, grh_bound_mpz(n, bound));
    if (table.max_covered() < eff_bound) {
        throw std::out_of_range(
            "is_prime_miller_grh(mpz): PrimeTable does not cover required GRH bound");
    }
    return detail::miller_grh_mpz_with_primes(n, eff_bound, table.primes());
}

/// Deterministic Miller-GRH primality test (`mpz_class`) with configurable `BaseMode`:
///   - `BaseMode::PrimesOnly`: runs per-call segmented sieve up to `min(n - 1, B)`.
///   - `BaseMode::AllIntegers`: tests all integer bases `a in [2, min(n - 1, B)]`.
[[nodiscard]] inline bool
is_prime_miller_grh(const mpz_class& n, GRHBound bound = GRHBound::LLS,
                    BaseMode mode = BaseMode::PrimesOnly) {
    if (n < 2) {
        return false;
    }
    if (n == 2 || n == 3) {
        return true;
    }
    if (mpz_even_p(n.get_mpz_t())) {
        return false;
    }

    const uint64_t eff_bound =
        detail::clamp_bound_to_n_minus_1(n, grh_bound_mpz(n, bound));

    if (mode == BaseMode::PrimesOnly) {
        const std::vector<uint64_t> primes = segmented_primes_up_to(eff_bound);
        return detail::miller_grh_mpz_with_primes(n, eff_bound, primes);
    }

    const MpzSprpContext ctx(n);
    mpz_t div_scratch;
    mpz_init(div_scratch);

    bool is_prime = true;
    for (uint64_t a = 2ULL; a <= eff_bound; ++a) {
        if (mpz_is_divisible_u64(n.get_mpz_t(), a, div_scratch)) {
            is_prime = false;
            break;
        }
        if (!ctx.is_sprp_u64(a)) {
            is_prime = false;
            break;
        }
    }

    mpz_clear(div_scratch);
    return is_prime;
}

// ============================================================================
// Small-Prime Pre-Filtered Miller-GRH Ablation (Track 3 Odd-Composite Analysis)
// ============================================================================
//
// In the baseline `is_prime_miller_grh` kernel above, divisibility `l | n` is checked
// interleavingly right before `is_sprp_u64(l)`. Consequently, any odd composite `n`
// passes `l = 2` divisibility and immediately pays a full `b`-bit `mpz_powm` on base `2`
// before `3 | n`, `5 | n`, `7 | n`, ... are ever inspected (keeping its pure-SPRP kernel
// strictly aligned with prefilter-free `is_prime_mr_probabilistic`).
//
// To isolate the effect of small-prime trial division (matching `mpz_probab_prime_p`'s
// internal pre-filter up to `~1000`), `is_prime_miller_grh_prefiltered` packs all 168 odd
// primes `3 <= p <= 1009` at compile time into 24 64-bit limb products and screens `n > 1009`
// via `mpn_mod_1` + `std::gcd` BEFORE allocating `MpzSprpContext` or entering `mpz_powm`.

namespace detail {

inline constexpr uint64_t kPreFilterMaxPrime = 1009ULL;

struct PreFilterChunkTable {
    std::array<uint64_t, 32> products{};
    size_t num_chunks = 0U;
};

consteval PreFilterChunkTable make_prefilter_chunks() {
    PreFilterChunkTable tbl{};
    uint64_t cur = 1ULL;
    for (uint64_t p = 3ULL; p <= kPreFilterMaxPrime; p += 2ULL) {
        bool prime = true;
        for (uint64_t d = 3ULL; d * d <= p; d += 2ULL) {
            if ((p % d) == 0ULL) {
                prime = false;
                break;
            }
        }
        if (!prime) {
            continue;
        }
        if (cur > std::numeric_limits<uint64_t>::max() / p) {
            tbl.products[tbl.num_chunks++] = cur;
            cur = p;
        } else {
            cur *= p;
        }
    }
    if (cur > 1ULL) {
        tbl.products[tbl.num_chunks++] = cur;
    }
    return tbl;
}

inline constexpr PreFilterChunkTable kPreFilterChunks = make_prefilter_chunks();
static_assert(kPreFilterChunks.num_chunks > 0U &&
              kPreFilterChunks.num_chunks <= 32U);

/// Returns `true` iff `n > kPreFilterMaxPrime` has an odd prime factor `p <= 1009`.
[[nodiscard]] inline bool has_small_odd_prime_factor_u64(uint64_t n) noexcept {
    assert(n > kPreFilterMaxPrime);
    for (size_t i = 0U; i < kPreFilterChunks.num_chunks; ++i) {
        const uint64_t prod = kPreFilterChunks.products[i];
        if (std::gcd(n % prod, prod) > 1ULL) {
            return true;
        }
    }
    return false;
}

/// Returns `true` iff `n > kPreFilterMaxPrime` has an odd prime factor `p <= 1009`
/// using zero-allocation single-limb `mpn_mod_1` scans (`GMP_NUMB_BITS == 64`).
[[nodiscard]] inline bool
has_small_odd_prime_factor_mpz(const mpz_t n) noexcept {
    const mp_limb_t* limbs = mpz_limbs_read(n);
    const mp_size_t nlimbs = static_cast<mp_size_t>(mpz_size(n));
    for (size_t i = 0U; i < kPreFilterChunks.num_chunks; ++i) {
        const uint64_t prod = kPreFilterChunks.products[i];
        const uint64_t rem = static_cast<uint64_t>(
            mpn_mod_1(limbs, nlimbs, static_cast<mp_limb_t>(prod)));
        if (std::gcd(rem, prod) > 1ULL) {
            return true;
        }
    }
    return false;
}

}  // namespace detail

/// Deterministic 64-bit Miller-GRH variant with packed small-prime pre-filtering (`p <= 1009`).
/// Preserves exact GRH witness coverage (`is_sprp_u64` is still verified for every prime
/// `2 <= l <= min(n - 1, B)` when no small divisor is present).
[[nodiscard]] inline bool
is_prime_miller_grh_prefiltered(uint64_t n, GRHBound bound,
                                const PrimeTable& table) {
    if (n < 2ULL) {
        return false;
    }
    if (n == 2ULL || n == 3ULL) {
        return true;
    }
    if ((n & 1ULL) == 0ULL) {
        return false;
    }
    const uint64_t eff_bound =
        std::min<uint64_t>(n - 1U, grh_bound_u64(n, bound));
    if (table.max_covered() < eff_bound) {
        throw std::out_of_range(
            "is_prime_miller_grh_prefiltered(u64): PrimeTable does not cover required GRH bound");
    }
    if (n <= detail::kPreFilterMaxPrime) {
        return detail::miller_grh_u64_with_primes(n, eff_bound, table.primes());
    }
    if (detail::has_small_odd_prime_factor_u64(n)) {
        return false;
    }

    const Montgomery64 mont(n);
    const auto [d, s] = decompose_n_minus_1(n);
    for (uint64_t l : table.primes()) {
        if (l > eff_bound) {
            break;
        }
        if (l > detail::kPreFilterMaxPrime && (n % l == 0ULL)) {
            return false;
        }
        if (!is_sprp_u64(mont, d, s, l)) {
            return false;
        }
    }
    return true;
}

/// Deterministic multi-precision Miller-GRH variant with packed `mpn_mod_1` small-prime
/// pre-filtering (`3 <= p <= 1009`) prior to `MpzSprpContext` and `mpz_powm`.
/// Isolates the exact impact of small-prime trial division on random odd composites
/// relative to `GMP_BPSW` (`mpz_probab_prime_p`) while keeping prime/semiprime behavior exact.
[[nodiscard]] inline bool
is_prime_miller_grh_prefiltered(const mpz_class& n, GRHBound bound,
                                const PrimeTable& table) {
    if (n < 2) {
        return false;
    }
    if (n == 2 || n == 3) {
        return true;
    }
    if (mpz_even_p(n.get_mpz_t())) {
        return false;
    }
    const uint64_t eff_bound =
        detail::clamp_bound_to_n_minus_1(n, grh_bound_mpz(n, bound));
    if (table.max_covered() < eff_bound) {
        throw std::out_of_range(
            "is_prime_miller_grh_prefiltered(mpz): PrimeTable does not cover required GRH bound");
    }
    if (mpz_cmp_u64(n.get_mpz_t(), detail::kPreFilterMaxPrime) <= 0) {
        return detail::miller_grh_mpz_with_primes(n, eff_bound, table.primes());
    }
    if (detail::has_small_odd_prime_factor_mpz(n.get_mpz_t())) {
        return false;
    }

    const MpzSprpContext ctx(n);
    mpz_t div_scratch;
    mpz_init(div_scratch);

    bool is_prime = true;
    for (uint64_t l : table.primes()) {
        if (l > eff_bound) {
            break;
        }
        if (l > detail::kPreFilterMaxPrime &&
            mpz_is_divisible_u64(n.get_mpz_t(), l, div_scratch)) {
            is_prime = false;
            break;
        }
        if (!ctx.is_sprp_u64(l)) {
            is_prime = false;
            break;
        }
    }

    mpz_clear(div_scratch);
    return is_prime;
}

// ============================================================================
// Zero-Overhead Witness Introspection & Diagnostic Reporting
// ============================================================================

/// Detailed witness trace of a Miller-GRH execution (kept separate from the hot
/// boolean functions so benchmark inner loops pay zero instrumentation cost).
///
/// Enables exact empirical verification of:
///   - Worst-case base count `bases_tested == pi(min(n - 1, B))` on primes,
///   - Expected `~1.33`-base early termination on semi-primes & random odd composites,
///   - First non-liar prime witness `l <= B` on OEIS A014233 & Arnault strong pseudoprimes.
struct MillerGRHReport {
    bool is_prime;                  ///< Deterministic primality verdict (under GRH).
    uint64_t raw_bound;             ///< Unclamped GRH bound `B = floor(c * (ln n)^2)`.
    uint64_t eff_bound;             ///< Effective loop bound `min(n - 1, B)` (`0` for trivial cases).
    size_t bases_tested;            ///< Number of prime bases inspected before termination.
    uint64_t witness_or_factor;     ///< Prime `l` that exposed compositeness (`2` if even `> 2`, `0` if prime).
    bool rejected_by_divisibility;  ///< `true` if rejected via `l | n`; `false` if rejected via SPRP witness.
};

/// Runs 64-bit Miller-GRH while recording the exact witness / base count trace.
[[nodiscard]] inline MillerGRHReport
inspect_miller_grh(uint64_t n, GRHBound bound, const PrimeTable& table) {
    if (n < 2ULL) {
        return {false, 0ULL, 0ULL, 0U, 0ULL, false};
    }
    const uint64_t raw_b = grh_bound_u64(n, bound);
    if (n == 2ULL || n == 3ULL) {
        return {true, raw_b, 0ULL, 0U, 0ULL, false};
    }
    if ((n & 1ULL) == 0ULL) {
        return {false, raw_b, 0ULL, 0U, 2ULL, true};
    }

    const uint64_t eff_b = std::min<uint64_t>(n - 1U, raw_b);
    if (table.max_covered() < eff_b) {
        throw std::out_of_range(
            "inspect_miller_grh(u64): PrimeTable does not cover required GRH bound");
    }

    const Montgomery64 mont(n);
    const auto [d, s] = decompose_n_minus_1(n);
    size_t tested = 0U;

    for (uint64_t l : table.primes()) {
        if (l > eff_b) {
            break;
        }
        ++tested;
        if (n % l == 0ULL) {
            return {false, raw_b, eff_b, tested, l, true};
        }
        if (!is_sprp_u64(mont, d, s, l)) {
            return {false, raw_b, eff_b, tested, l, false};
        }
    }
    return {true, raw_b, eff_b, tested, 0ULL, false};
}

/// Runs multi-precision Miller-GRH while recording the exact witness / base count trace.
[[nodiscard]] inline MillerGRHReport
inspect_miller_grh(const mpz_class& n, GRHBound bound, const PrimeTable& table) {
    if (n < 2) {
        return {false, 0ULL, 0ULL, 0U, 0ULL, false};
    }
    const uint64_t raw_b = grh_bound_mpz(n, bound);
    if (n == 2 || n == 3) {
        return {true, raw_b, 0ULL, 0U, 0ULL, false};
    }
    if (mpz_even_p(n.get_mpz_t())) {
        return {false, raw_b, 0ULL, 0U, 2ULL, true};
    }

    const uint64_t eff_b = detail::clamp_bound_to_n_minus_1(n, raw_b);
    if (table.max_covered() < eff_b) {
        throw std::out_of_range(
            "inspect_miller_grh(mpz): PrimeTable does not cover required GRH bound");
    }

    const MpzSprpContext ctx(n);
    mpz_t div_scratch;
    mpz_init(div_scratch);

    size_t tested = 0U;
    for (uint64_t l : table.primes()) {
        if (l > eff_b) {
            break;
        }
        ++tested;
        if (mpz_is_divisible_u64(n.get_mpz_t(), l, div_scratch)) {
            mpz_clear(div_scratch);
            return {false, raw_b, eff_b, tested, l, true};
        }
        if (!ctx.is_sprp_u64(l)) {
            mpz_clear(div_scratch);
            return {false, raw_b, eff_b, tested, l, false};
        }
    }

    mpz_clear(div_scratch);
    return {true, raw_b, eff_b, tested, 0ULL, false};
}

/// Standalone 64-bit convenience overload of `inspect_miller_grh` (builds a scoped `PrimeTable`).
[[nodiscard]] inline MillerGRHReport
inspect_miller_grh(uint64_t n, GRHBound bound = GRHBound::LLS) {
    if (n < 5ULL || (n & 1ULL) == 0ULL) {
        const PrimeTable empty;
        return inspect_miller_grh(n, bound, empty);
    }
    const uint64_t eff_b = std::min<uint64_t>(n - 1U, grh_bound_u64(n, bound));
    const PrimeTable table(eff_b);
    return inspect_miller_grh(n, bound, table);
}

/// Standalone multi-precision convenience overload of `inspect_miller_grh` (builds a scoped `PrimeTable`).
[[nodiscard]] inline MillerGRHReport
inspect_miller_grh(const mpz_class& n, GRHBound bound = GRHBound::LLS) {
    if (n < 5 || mpz_even_p(n.get_mpz_t())) {
        const PrimeTable empty;
        return inspect_miller_grh(n, bound, empty);
    }
    const uint64_t eff_b =
        detail::clamp_bound_to_n_minus_1(n, grh_bound_mpz(n, bound));
    const PrimeTable table(eff_b);
    return inspect_miller_grh(n, bound, table);
}

// ============================================================================
// Historical Reference: Gary L. Miller's Original 1976 Algorithm (64-bit & GMP)
// ============================================================================

namespace detail {

/// Exact 64-bit perfect-power detector: returns `true` iff `n = m^k` for integers `m >= 2, k >= 2`.
/// Implements Step 2 of Miller (1976) (eliminated in the modern SPRP refinement by Theorem 4.3,
/// which proves `S(n) <= G_n < (Z/nZ)*` even when `n = p^e` is an odd prime power!).
[[nodiscard]] inline bool is_perfect_power_u64(uint64_t n) noexcept {
    if (n < 4ULL) {
        return false;
    }
    // Any integer m >= 2 with m^k <= n satisfies k <= floor(log_2(n)) = bit_width(n) - 1.
    const unsigned int max_k = static_cast<unsigned int>(std::bit_width(n) - 1);
    for (unsigned int k = 2U; k <= max_k; ++k) {
        uint64_t lo = 2ULL;
        const unsigned int hi_bits = (64U + k - 1U) / k;
        uint64_t hi = (hi_bits >= 64U) ? std::numeric_limits<uint64_t>::max()
                                       : ((1ULL << hi_bits) - 1ULL);
        // Narrow search bracket around n^{1/k} using long double (+2 safety cushion:
        // even on 53-bit long double at k = 2, n <= 2^64, |pow(n, 1/k) - n^{1/k}| < 1e-4 << 1).
        const long double approx =
            std::pow(static_cast<long double>(n), 1.0L / static_cast<long double>(k));
        if (approx + 2.0L < static_cast<long double>(hi)) {
            hi = static_cast<uint64_t>(approx) + 2ULL;
        }

        while (lo <= hi) {
            const uint64_t mid = lo + (hi - lo) / 2ULL;
            // Compute mid^k in u128 with early saturation at `> n` (never overflows u128
            // because intermediate factors stay <= max(n, 2^32) < 2^64).
            u128 acc = 1;
            u128 cur = mid;
            unsigned int exp = k;
            bool exceeds = false;
            while (exp > 0U) {
                if (exp & 1U) {
                    acc *= cur;
                    if (acc > n) {
                        exceeds = true;
                        break;
                    }
                }
                exp >>= 1;
                if (exp > 0U) {
                    cur *= cur;
                    if (cur > n) {
                        exceeds = true;
                        break;
                    }
                }
            }
            if (!exceeds && acc == n) {
                return true;
            }
            if (exceeds) {
                hi = mid - 1ULL;
            } else {
                lo = mid + 1ULL;
            }
        }
    }
    return false;
}

}  // namespace detail

/// Controlled 64-bit ablation of Miller's Original 1976 Algorithm
/// (JCSS 13(3), pp. 300-317; see docs/theory.md Section 3.1, Theorem 3.1):
///   - Step 2:  Reject perfect powers `n = m^k` (`k >= 2`, Theorem 3.1 Case 1).
///   - Step 4a: Reject if `1 < gcd(a, n) < n`.
///   - Step 4b: Fermat test `x_s = a^{n-1} mod n == 1` (catches non-Carmichael composites, Subcase 2a).
///   - Step 4c: Factor extraction `1 < gcd(x_r - 1, n) < n` for `r = 0..s-1`
///              (splits Carmichael numbers via quadratic character disagreement, Subcase 2b).
///
/// Note on Controlled Base Set:
///   Shares the modern `GRHBound` (`LLS` / `Bach`) and prime-base `PrimeTable` rather than
///   1976's all-integer/Oesterle bound so benchmarks isolate the pure algebraic overhead of
///   Step 2 + Step 4c relative to the modern SPRP criterion (cross-validating Proposition 4.2).
[[nodiscard]] inline bool
is_prime_miller_original_1976_u64(uint64_t n, GRHBound bound,
                                  const PrimeTable& table) {
    if (n < 2ULL) {
        return false;
    }
    if (n == 2ULL || n == 3ULL) {
        return true;
    }
    if ((n & 1ULL) == 0ULL) {
        return false;
    }

    // Step 2: Explicit prime-power elimination.
    if (detail::is_perfect_power_u64(n)) {
        return false;
    }

    const uint64_t eff_bound = std::min<uint64_t>(n - 1U, grh_bound_u64(n, bound));
    if (table.max_covered() < eff_bound) {
        throw std::out_of_range(
            "is_prime_miller_original_1976_u64: PrimeTable too small");
    }

    const Montgomery64 mont(n);
    const auto [d, s] = decompose_n_minus_1(n);

    for (uint64_t a : table.primes()) {
        if (a > eff_bound) {
            break;
        }
        // Step 4a: Non-trivial divisor check gcd(a, n).
        const uint64_t g0 = std::gcd(a, n);
        if (g0 > 1ULL && g0 < n) {
            return false;
        }

        // Steps 4b & 4c: Evaluate x_r = a^{2^r * d} mod n for r = 0..s.
        uint64_t x_mont = mont.pow_mont(mont.to_mont_reduced(a), d);
        for (unsigned int r = 0U; r < s; ++r) {
            if (x_mont == mont.one()) {
                break;  // x_r == 1 implies x_{r'} == 1 for all r' >= r, including x_s.
            }
            const uint64_t x = mont.from_mont(x_mont);
            if (x > 1ULL && x != n - 1ULL) {  // Skip trivial gcd(n - 2, n) == 1 (odd n).
                const uint64_t g = std::gcd(x - 1ULL, n);
                if (g > 1ULL && g < n) {
                    return false;  // Non-trivial factor g | n extracted!
                }
            }
            x_mont = mont.sqr(x_mont);
        }
        if (x_mont != mont.one()) {
            return false;  // Fermat witness: a^{n-1} !== 1 (mod n).
        }
    }
    return true;
}

/// Multi-precision (`mpz_class`) controlled ablation of Miller's Original 1976 Algorithm
/// using GMP's `mpz_perfect_power_p` (Step 2) and `mpz_gcd` factor extraction (Step 4c)
/// over the shared `GRHBound` + `PrimeTable` prime-base set.
/// Enables empirical verification of Theorem 3.1 Subcase 2b and Proposition 4.2 on
/// 128..1024-bit Carmichael numbers and Arnault multi-base strong pseudoprimes.
[[nodiscard]] inline bool
is_prime_miller_original_1976_mpz(const mpz_class& n, GRHBound bound,
                                  const PrimeTable& table) {
    if (n < 2) {
        return false;
    }
    if (n == 2 || n == 3) {
        return true;
    }
    if (mpz_even_p(n.get_mpz_t())) {
        return false;
    }

    // Step 2: Reject perfect powers n = m^k (m >= 2, k >= 2).
    if (mpz_perfect_power_p(n.get_mpz_t()) != 0) {
        return false;
    }

    const uint64_t eff_bound =
        detail::clamp_bound_to_n_minus_1(n, grh_bound_mpz(n, bound));
    if (table.max_covered() < eff_bound) {
        throw std::out_of_range(
            "is_prime_miller_original_1976_mpz: PrimeTable too small");
    }

    const MpzSprpContext ctx(n);
    const mpz_srcptr mod_z = ctx.modulus();
    const mpz_srcptr d_z = ctx.odd_part();
    const mp_bitcnt_t s = ctx.two_valuation();

    mpz_t a_z, x_z, xm1_z, nm1_z, g_z;
    mpz_init(a_z);
    mpz_init(x_z);
    mpz_init(xm1_z);
    mpz_init(nm1_z);
    mpz_init(g_z);
    mpz_sub_ui(nm1_z, mod_z, 1UL);

    bool is_prime = true;
    for (uint64_t a : table.primes()) {
        if (a > eff_bound) {
            break;
        }
        mpz_set_u64(a_z, a);

        // Step 4a: 1 < gcd(a, n) < n.
        mpz_gcd(g_z, a_z, mod_z);
        if (mpz_cmp_ui(g_z, 1UL) > 0 && mpz_cmp(g_z, mod_z) < 0) {
            is_prime = false;
            break;
        }

        // Steps 4b & 4c: x_0 = a^d mod n, test gcd(x_r - 1, n) for r = 0..s-1, then x_s == 1.
        mpz_powm(x_z, a_z, d_z, mod_z);
        bool split_found = false;
        for (mp_bitcnt_t r = 0; r < s; ++r) {
            const int cmp_one = mpz_cmp_ui(x_z, 1UL);
            if (cmp_one == 0) {
                break;  // x_r == 1 implies x_{r'} == 1 for all r' >= r, including x_s.
            }
            if (cmp_one > 0 && mpz_cmp(x_z, nm1_z) != 0) {
                // Skip trivial gcd(n - 2, n) == 1 when x_r == n - 1 (odd n).
                mpz_sub_ui(xm1_z, x_z, 1UL);
                mpz_gcd(g_z, xm1_z, mod_z);
                if (mpz_cmp_ui(g_z, 1UL) > 0 && mpz_cmp(g_z, mod_z) < 0) {
                    split_found = true;
                    break;
                }
            }
            mpz_mul(x_z, x_z, x_z);
            mpz_tdiv_r(x_z, x_z, mod_z);
        }
        if (split_found || mpz_cmp_ui(x_z, 1UL) != 0) {
            is_prime = false;
            break;
        }
    }

    mpz_clear(g_z);
    mpz_clear(nm1_z);
    mpz_clear(xm1_z);
    mpz_clear(x_z);
    mpz_clear(a_z);
    return is_prime;
}

}  // namespace primality
