#include "miller_grh.hpp"
#include "miller_rabin.hpp"
#include "modular_arith.hpp"
#include "sieve.hpp"

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <gmpxx.h>
#include <iostream>
#include <limits>
#include <numbers>
#include <random>
#include <span>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using namespace primality;

#define REQUIRE(cond)                                                          \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": "      \
                      << #cond << "\n";                                        \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

#define REQUIRE_THROWS(expr, ex_type)                                          \
    do {                                                                       \
        bool caught = false;                                                   \
        try {                                                                  \
            (void)(expr);                                                      \
        } catch (const ex_type&) {                                             \
            caught = true;                                                     \
        }                                                                      \
        if (!caught) {                                                         \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__              \
                      << ": expected " << #ex_type << " from " << #expr        \
                      << "\n";                                                 \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

// ============================================================================
// 0. Compile-Time (`constexpr`) Verification via `static_assert`
// ============================================================================
// Proves that `Montgomery64` (including moduli > 2^63 where naive addition-REDC
// overflows), `detail::isqrt_u64` (including UINT64_MAX), and all 32/64-bit
// deterministic Miller-Rabin routines satisfy strict C++20 `constexpr` evaluation.
static_assert(detail::isqrt_u64(0ULL) == 0ULL);
static_assert(detail::isqrt_u64(1ULL) == 1ULL);
static_assert(detail::isqrt_u64(2ULL) == 1ULL);
static_assert(detail::isqrt_u64(3ULL) == 1ULL);
static_assert(detail::isqrt_u64(4ULL) == 2ULL);
static_assert(detail::isqrt_u64(15ULL) == 3ULL);
static_assert(detail::isqrt_u64(16ULL) == 4ULL);
static_assert(detail::isqrt_u64(4294967295ULL * 4294967295ULL - 1ULL) == 4294967294ULL);
static_assert(detail::isqrt_u64(4294967295ULL * 4294967295ULL) == 4294967295ULL);
static_assert(detail::isqrt_u64(std::numeric_limits<uint64_t>::max()) == 4294967295ULL);

static_assert(Montgomery64(18446744073709551557ULL).pow(2ULL, 18446744073709551556ULL) == 1ULL);
static_assert(Montgomery64(std::numeric_limits<uint64_t>::max()).pow(7ULL, 0ULL) == 1ULL);
static_assert(Montgomery64(65537ULL).pow(3ULL, 1ULL) == 3ULL);

static_assert(!is_prime_mr_u32(0U) && !is_prime_mr_u32(1U));
static_assert(is_prime_mr_u32(2U) && is_prime_mr_u32(3U) && is_prime_mr_u32(61U));
static_assert(!is_prime_mr_u32(561U) && !is_prime_mr_u32(2047U));
static_assert(is_prime_mr_u32(4294967291U));

static_assert(is_prime_mr_u64_sinclair(18446744073709551557ULL));
static_assert(is_prime_mr_u64_primes12(18446744073709551557ULL));
static_assert(is_prime_mr_u64(18446744073709551557ULL));
static_assert(!is_prime_mr_u64_sinclair(3825123056546413051ULL));
static_assert(!is_prime_mr_u64_primes12(3825123056546413051ULL));
static_assert(!is_prime_mr_u64(std::numeric_limits<uint64_t>::max()));

namespace {

/// Exact `6k +- 1` trial-division primality oracle for moderate 64-bit integers.
bool is_prime_trial_u64(uint64_t n) {
    if (n < 2ULL) return false;
    if (n == 2ULL || n == 3ULL) return true;
    if ((n & 1ULL) == 0ULL || n % 3ULL == 0ULL) return false;
    for (uint64_t d = 5ULL; d <= n / d; d += 6ULL) {
        if (n % d == 0ULL || n % (d + 2ULL) == 0ULL) return false;
    }
    return true;
}

// ----------------------------------------------------------------------------
// 1. Modular Arithmetic, Overflow-Free Montgomery64, & LLP64 GMP Helpers
// ----------------------------------------------------------------------------
void test_montgomery64_and_gmp_helpers() {
    std::cout << "[TEST] Montgomery64 (>2^63) & Windows LLP64 GMP helpers... ";

    const std::vector<uint64_t> moduli = {
        3ULL,
        5ULL,
        7ULL,
        9ULL,
        15ULL,
        17ULL,
        255ULL,
        257ULL,
        65537ULL,
        (1ULL << 32) - 5ULL,            // Largest 32-bit prime: 4294967291
        (1ULL << 48) - 59ULL,           // Prime near 2^48
        (1ULL << 62) + 135ULL,
        (1ULL << 63) + 1ULL,            // > 2^63 (naive addition-REDC overflows!)
        (1ULL << 63) + 29ULL,           // Prime > 2^63
        std::numeric_limits<uint64_t>::max() - 58ULL,  // 2^64 - 59 (largest u64 prime)
        std::numeric_limits<uint64_t>::max() - 2ULL,   // 2^64 - 3
        std::numeric_limits<uint64_t>::max()           // 2^64 - 1
    };

    std::mt19937_64 rng(0xC0FFEE123456789ULL);

    for (uint64_t n : moduli) {
        const Montgomery64 mont(n);
        REQUIRE(n * mont.n_inv == 1ULL);
        REQUIRE(mont.r1 == static_cast<uint64_t>((static_cast<u128>(1) << 64) % n));
        REQUIRE(mont.r2 ==
                static_cast<uint64_t>((static_cast<u128>(mont.r1) * mont.r1) % n));
        REQUIRE(mont.from_mont(mont.one()) == 1ULL);
        REQUIRE(mont.from_mont(mont.minus_one()) == n - 1ULL);

        const std::vector<uint64_t> edge_vals = {
            0ULL, 1ULL, 2ULL, n / 2ULL, n - 2ULL, n - 1ULL,
            std::numeric_limits<uint64_t>::max()};
        for (uint64_t a : edge_vals) {
            const uint64_t a_m = mont.to_mont(a);
            REQUIRE(a_m < n);
            REQUIRE(mont.from_mont(a_m) == a % n);
            for (uint64_t b : edge_vals) {
                const uint64_t prod = mont.from_mont(mont.mul(a_m, mont.to_mont(b)));
                REQUIRE(prod == mul_mod_u64(a % n, b % n, n));
            }
        }

        // Exercise small exponents (0, 1, 2, 3, 4, 8, n-1, UINT64_MAX) covering
        // trailing-zero stripping and MSB loop boundaries in optimized `pow_mont`.
        for (int i = 0; i < 200; ++i) {
            const uint64_t a = rng();
            const uint64_t b = rng();
            const uint64_t exp = (i < 10)  ? static_cast<uint64_t>(i)
                               : (i == 10) ? (n - 1ULL)
                               : (i == 11) ? std::numeric_limits<uint64_t>::max()
                                           : rng();
            const uint64_t got_mul =
                mont.from_mont(mont.mul(mont.to_mont(a), mont.to_mont(b)));
            REQUIRE(got_mul == mul_mod_u64(a % n, b % n, n));

            const uint64_t got_pow = mont.pow(a, exp);
            REQUIRE(got_pow == pow_mod_u64_direct(a, exp, n));
        }
    }

    // Direct randomized verification of inline-asm `compute_r2` vs portable `u128 % n`
    // across 1,000 random odd 64-bit moduli (explicitly forcing top bit > 2^63 on half),
    // plus exhaustive power-of-two / bit-pattern exponent sweep on `pow_mont`.
    for (int i = 0; i < 1000; ++i) {
        uint64_t odd_mod = rng() | 1ULL;
        if (i >= 500) {
            odd_mod |= (1ULL << 63);
        }
        if (odd_mod < 3ULL) {
            odd_mod = 3ULL;
        }
        const uint64_t r1_ref =
            static_cast<uint64_t>((static_cast<u128>(1) << 64) % odd_mod);
        const uint64_t r2_ref =
            static_cast<uint64_t>((static_cast<u128>(r1_ref) * r1_ref) % odd_mod);
        REQUIRE(Montgomery64::compute_r1(odd_mod) == r1_ref);
        REQUIRE(Montgomery64::compute_r2(odd_mod, r1_ref) == r2_ref);
    }
    {
        const uint64_t top_prime = std::numeric_limits<uint64_t>::max() - 58ULL;
        const Montgomery64 mont_top(top_prime);
        std::vector<uint64_t> bit_exps = {
            0ULL,
            0x5555555555555555ULL,
            0xAAAAAAAAAAAAAAAAULL,
            std::numeric_limits<uint64_t>::max(),
        };
        for (unsigned int k = 0U; k < 64U; ++k) {
            const uint64_t p2 = 1ULL << k;
            bit_exps.push_back(p2);
            bit_exps.push_back(p2 - 1ULL);
            bit_exps.push_back(p2 + 1ULL);
        }
        for (uint64_t exp : bit_exps) {
            const uint64_t base = rng();
            REQUIRE(mont_top.pow(base, exp) ==
                    pow_mod_u64_direct(base, exp, top_prime));
        }
    }

    // Explicitly exercise > UINT32_MAX paths on Windows LLP64 (where unsigned long is 32-bit).
    const uint64_t u32_max = std::numeric_limits<uint32_t>::max();
    const uint64_t big_p1 = 4294967311ULL;          // Smallest prime > 2^32
    const uint64_t big_p2 = (1ULL << 40) + 15ULL;   // 1099511627791 (prime > 2^40)
    const uint64_t u64_max = std::numeric_limits<uint64_t>::max();
    const mpz_class mp_p1 = mpz_from_u64(big_p1);
    const mpz_class mp_p2 = mpz_from_u64(big_p2);
    const mpz_class mp_u64_max = mpz_from_u64(u64_max);
    const mpz_class expected_max = (mpz_class(1) << 64) - 1;
    REQUIRE(mp_u64_max == expected_max);

    // Verify zero-allocation `mpz_fits_u64`, `mpz_get_u64`, and 2-arg `mpz_cmp_u64`.
    for (uint64_t v : std::initializer_list<uint64_t>{
             0ULL, 1ULL, u32_max, u32_max + 1ULL, big_p1, big_p2, u64_max}) {
        const mpz_class mv = mpz_from_u64(v);
        REQUIRE(mpz_fits_u64(mv.get_mpz_t()));
        REQUIRE(mpz_get_u64(mv.get_mpz_t()) == v);
        REQUIRE(mpz_cmp_u64(mv.get_mpz_t(), v) == 0);
        if (v > 0ULL) {
            REQUIRE(mpz_cmp_u64(mv.get_mpz_t(), v - 1ULL) > 0);
        }
        if (v < u64_max) {
            REQUIRE(mpz_cmp_u64(mv.get_mpz_t(), v + 1ULL) < 0);
        }
    }
    const mpz_class neg_z(-1);
    const mpz_class two_p64 = mpz_class(1) << 64;
    REQUIRE(!mpz_fits_u64(neg_z.get_mpz_t()));
    REQUIRE(!mpz_fits_u64(two_p64.get_mpz_t()));
    REQUIRE(mpz_cmp_u64(neg_z.get_mpz_t(), 0ULL) < 0);
    REQUIRE(mpz_cmp_u64(two_p64.get_mpz_t(), u64_max) > 0);
    REQUIRE_THROWS(mpz_get_u64(neg_z.get_mpz_t()), std::overflow_error);
    REQUIRE_THROWS(mpz_get_u64(two_p64.get_mpz_t()), std::overflow_error);

    mpz_t scratch;
    mpz_init(scratch);
    REQUIRE(mpz_cmp_u64(mp_p1.get_mpz_t(), big_p1, scratch) == 0);
    REQUIRE(mpz_cmp_u64(mp_p1.get_mpz_t(), big_p1 - 1ULL, scratch) > 0);
    REQUIRE(mpz_cmp_u64(mp_p1.get_mpz_t(), big_p1 + 1ULL, scratch) < 0);
    REQUIRE(mpz_cmp_u64(mp_u64_max.get_mpz_t(), u64_max, scratch) == 0);

    const mpz_class prod = mp_p1 * mp_p2;
    REQUIRE(mpz_is_divisible_u64(prod.get_mpz_t(), big_p1, scratch));
    REQUIRE(mpz_is_divisible_u64(prod.get_mpz_t(), big_p2, scratch));
    REQUIRE(!mpz_is_divisible_u64(prod.get_mpz_t(), big_p1 + 2ULL, scratch));
    mpz_clear(scratch);

    // Exercise MpzSprpContext::is_sprp_u64 with > 32-bit bases (including base == 0 & base >= n).
    const mpz_class m127 = (mpz_class(1) << 127) - 1;
    const MpzSprpContext ctx_m127(m127);
    REQUIRE(ctx_m127.is_sprp_u64(0ULL));       // n | 0 -> true (must match is_sprp(0))
    REQUIRE(ctx_m127.is_sprp(mpz_class(0)));
    REQUIRE(ctx_m127.is_sprp(mpz_class(-1)));
    REQUIRE(ctx_m127.is_sprp(-m127));
    REQUIRE(ctx_m127.is_sprp_u64(big_p1));
    REQUIRE(ctx_m127.is_sprp_u64(u64_max));
    const MpzSprpContext ctx_p1(mp_p1);
    REQUIRE(ctx_p1.is_sprp_u64(0ULL));         // base == 0 < n must return true!
    REQUIRE(ctx_p1.is_sprp_u64(big_p1));       // n | base -> true
    REQUIRE(ctx_p1.is_sprp_u64(2ULL * big_p1));// n | base -> true
    REQUIRE(ctx_p1.is_sprp_u64(u64_max));      // base > n, coprime to prime n -> true

    // Verify 64-bit & multi-precision base == 0 consistency on small prime n = 17.
    {
        const Montgomery64 m17(17ULL);
        const auto [d17, s17] = decompose_n_minus_1(17ULL);
        const MpzSprpContext ctx17(mpz_class(17));
        REQUIRE(is_sprp_u64(m17, d17, s17, 0ULL));
        REQUIRE(ctx17.is_sprp(mpz_class(0)));
        REQUIRE(ctx17.is_sprp_u64(0ULL));
    }

    std::cout << "PASSED\n";
}

// ----------------------------------------------------------------------------
// 2. GRH Bounds, ln_mpz (up to 2048-bit), & PrimeTable Coverage vs docs/theory.md
// ----------------------------------------------------------------------------
void test_grh_bounds_and_prime_table() {
    std::cout << "[TEST] GRH bounds, ln_mpz (up to 2048-bit), & PrimeTable... ";

    REQUIRE(grh_bound_u64(0, GRHBound::Bach) == 0);
    REQUIRE(grh_bound_u64(1, GRHBound::Bach) == 0);
    REQUIRE(grh_bound_u64(2, GRHBound::Bach) == 0);
    REQUIRE(grh_bound_mpz(mpz_class(-10), GRHBound::LLS) == 0);
    REQUIRE(grh_bound_mpz(mpz_class(2), GRHBound::LLS) == 0);

    // Verify LLS threshold transition at n = 3000.
    REQUIRE(grh_bound_u64(2999, GRHBound::LLS) == grh_bound_u64(2999, GRHBound::Bach));
    REQUIRE(grh_bound_u64(2999, GRHBound::LLS) == 128ULL);
    REQUIRE(grh_bound_u64(3000, GRHBound::LLS) == 64ULL);
    REQUIRE(grh_bound_u64(3000, GRHBound::Bach) == 128ULL);
    REQUIRE(grh_bound_mpz(mpz_class(2999), GRHBound::LLS) == 128ULL);
    REQUIRE(grh_bound_mpz(mpz_class(3000), GRHBound::LLS) == 64ULL);

    // High-precision ln_mpz & ln_mpz_interval check across limb boundaries (32..2048 bits).
    for (unsigned int bits : {32U, 64U, 65U, 128U, 512U, 1024U, 2048U}) {
        const mpz_class p2 = mpz_class(1) << bits;
        const long double exact =
            static_cast<long double>(bits) * std::numbers::ln2_v<long double>;
        const long double got = ln_mpz(p2);
        REQUIRE(std::fabsl(got - exact) < 1e-14L * exact);
        const LnInterval iv = ln_mpz_interval(p2);
        REQUIRE(iv.lo <= exact && exact <= iv.hi);

        // Also test p2 - 1 (all 1-bits across limbs, exercises hi_bits == 64 & has_lower_bits)
        // against independent analytic ground truth: ln(2^b - 1) = b*ln(2) + ln(1 - 2^{-b}).
        const long double delta = std::ldexp(1.0L, -static_cast<int>(bits));
        const long double true_m1_hi = exact + std::log1p(-delta);
        const long double true_m1_lo =
            exact - 2.0L * delta;  // Since ln(1 - x) >= -2x for 0 < x <= 0.5.
        const long double got_m1 = ln_mpz(p2 - 1);
        REQUIRE(std::fabsl(got_m1 - true_m1_hi) < 1e-8L);
        const LnInterval iv_m1 = ln_mpz_interval(p2 - 1);
        REQUIRE(iv_m1.lo <= true_m1_hi && true_m1_lo <= iv_m1.hi);

        // White-box verification of 53-bit IEEE binary64 `detail::ln_mpz_interval_as<double>`
        // (simulating ARM64 Windows/macOS & MSVC `sizeof(long double) == sizeof(double)`).
        const auto iv53 = detail::ln_mpz_interval_as<double>(p2);
        REQUIRE(static_cast<long double>(iv53.lo) <= exact &&
                exact <= static_cast<long double>(iv53.hi));
        const auto iv53_m1 = detail::ln_mpz_interval_as<double>(p2 - 1);
        REQUIRE(static_cast<long double>(iv53_m1.lo) <= true_m1_hi &&
                true_m1_lo <= static_cast<long double>(iv53_m1.hi));
    }

    // Targeted 64->53-bit ULP=2048 rounding-trap regression tests on `ln_mpz_interval_as<double>`:
    //   - `top64 = 2^63 + 1024` with all lower 64 bits = 1 (`double(top64) + 1.0 == 2^63` naively!)
    //   - 1-limb `2^63 + 1025` (which rounds UP by 1023 under naive `static_cast<double>`).
    {
        const uint64_t trap_hi = (1ULL << 63) + 1024ULL;
        const mpz_class trap_2limb =
            (mpz_from_u64(trap_hi) << 64) + ((mpz_class(1) << 64) - 1);
        const long double true_2limb =
            std::log(static_cast<long double>(trap_hi + 1ULL)) +
            64.0L * std::numbers::ln2_v<long double>;
        const auto iv53_2limb = detail::ln_mpz_interval_as<double>(trap_2limb);
        REQUIRE(static_cast<long double>(iv53_2limb.lo) <= true_2limb &&
                true_2limb <= static_cast<long double>(iv53_2limb.hi));

        const uint64_t trap_1limb_u64 = (1ULL << 63) + 1025ULL;
        const mpz_class trap_1limb = mpz_from_u64(trap_1limb_u64);
        const long double true_1limb =
            std::log(static_cast<long double>(trap_1limb_u64));
        const auto iv53_1limb = detail::ln_mpz_interval_as<double>(trap_1limb);
        REQUIRE(static_cast<long double>(iv53_1limb.lo) <= true_1limb &&
                true_1limb <= static_cast<long double>(iv53_1limb.hi));
    }

    // Cross-check ALL bounds AND prime counts against docs/theory.md Section 5.3 table!
    struct TheoryRow {
        unsigned int bits;
        uint64_t bach_bound;
        size_t bach_primes;
        uint64_t lls_bound;
        size_t lls_primes;
    };
    const std::vector<TheoryRow> rows = {
        {32U, 983ULL, 166U, 491ULL, 94U},
        {64U, 3935ULL, 546U, 1967ULL, 297U},
        {128U, 15743ULL, 1836U, 7871ULL, 993U},
        {256U, 62973ULL, 6316U, 31486ULL, 3388U},
        {512U, 251895ULL, 22194U, 125947ULL, 11816U},
        {1024U, 1007582ULL, 79060U, 503791ULL, 41816U},
    };

    // Test PrimeTable::ensure_covered lazy growth and count_up_to.
    PrimeTable growing_table(1000ULL);
    for (const auto& row : rows) {
        const mpz_class n = mpz_class(1) << row.bits;
        REQUIRE(grh_bound_mpz(n, GRHBound::Bach) == row.bach_bound);
        REQUIRE(grh_bound_mpz(n, GRHBound::LLS) == row.lls_bound);
        growing_table.ensure_covered(row.bach_bound);
        REQUIRE(growing_table.count_up_to(row.bach_bound) == row.bach_primes);
        REQUIRE(growing_table.count_up_to(row.lls_bound) == row.lls_primes);
    }
    REQUIRE_THROWS(growing_table.count_up_to(growing_table.max_covered() + 1ULL),
                   std::out_of_range);

    REQUIRE_THROWS(ln_mpz(mpz_class(0)), std::domain_error);
    REQUIRE_THROWS(ln_mpz(mpz_class(-7)), std::domain_error);
    REQUIRE_THROWS(ln_mpz_interval(mpz_class(0)), std::domain_error);
    REQUIRE(ln_mpz(mpz_class(1)) == 0.0L);
    const LnInterval iv1 = ln_mpz_interval(mpz_class(1));
    REQUIRE(iv1.lo == 0.0L && iv1.hi == 0.0L);
    const auto iv53_1 = detail::ln_mpz_interval_as<double>(mpz_class(1));
    REQUIRE(iv53_1.lo == 0.0 && iv53_1.hi == 0.0);

    // Default-constructed PrimeTable behavior.
    const PrimeTable empty_table;
    REQUIRE(empty_table.max_covered() == 0ULL);
    REQUIRE(empty_table.size() == 0U);
    REQUIRE(empty_table.count_up_to(0ULL) == 0U);
    REQUIRE(is_prime_miller_grh(2ULL, GRHBound::LLS, empty_table));
    REQUIRE(is_prime_miller_grh(3ULL, GRHBound::LLS, empty_table));
    REQUIRE_THROWS(is_prime_miller_grh(5ULL, GRHBound::LLS, empty_table),
                   std::out_of_range);

    // Adversarial GRH boundary test: test BOTH floor(exp(sqrt(p/c))) (exact = p - 1)
    // and ceil(exp(sqrt(p/c))) (exact = p) across 64..1025-bit integers to prove
    // zero floating-point underestimation or overestimation of prime witness bounds.
    auto exp_mpf_exact = [](uint64_t m, unsigned int coeff,
                            mp_bitcnt_t prec) -> mpz_class {
        mpf_t x, y, sum, term;
        mpf_init2(x, prec);
        mpf_init2(y, prec);
        mpf_init2(sum, prec);
        mpf_init2(term, prec);
        mpz_t mz;
        mpz_init(mz);
        mpz_set_u64(mz, m);
        mpf_set_z(x, mz);
        mpz_clear(mz);
        if (coeff == 2U) {
            mpf_div_2exp(x, x, 1U);
        }
        mpf_sqrt(x, x);
        mpf_set(y, x);
        unsigned int k = 0U;
        while (mpf_cmp_d(y, 1.0 / 65536.0) >= 0) {
            mpf_div_2exp(y, y, 1U);
            ++k;
        }
        mpf_set_ui(sum, 1UL);
        mpf_set_ui(term, 1UL);
        const unsigned long max_t = static_cast<unsigned long>(prec / 10U + 64U);
        for (unsigned long j = 1UL; j <= max_t; ++j) {
            mpf_mul(term, term, y);
            mpf_div_ui(term, term, j);
            mpf_add(sum, sum, term);
        }
        for (unsigned int i = 0U; i < k; ++i) {
            mpf_mul(sum, sum, sum);
        }
        mpz_class fl;
        mpz_set_f(fl.get_mpz_t(), sum);  // floor(exp(sqrt(m / coeff)))
        mpf_clear(term);
        mpf_clear(sum);
        mpf_clear(y);
        mpf_clear(x);
        return fl;
    };

    // 64-bit boundary cases (including Bach p=3917, 3931 that break naive floor(2*ln^2)).
    for (uint64_t p : {3917ULL, 3931ULL}) {
        const mpz_class fl = exp_mpf_exact(p, 2U, 512U);
        const mpz_class cl = fl + 1;
        const uint64_t fl_u64 = mpz_get_u64(fl.get_mpz_t());
        const uint64_t cl_u64 = mpz_get_u64(cl.get_mpz_t());
        REQUIRE(grh_bound_u64(fl_u64, GRHBound::Bach) == p - 1ULL);
        REQUIRE(grh_bound_u64(cl_u64, GRHBound::Bach) == p);
        REQUIRE(grh_bound_mpz(fl, GRHBound::Bach) == p - 1ULL);
        REQUIRE(grh_bound_mpz(cl, GRHBound::Bach) == p);
    }
    for (uint64_t p : {1907ULL, 1949ULL}) {
        const mpz_class fl = exp_mpf_exact(p, 1U, 512U);
        const mpz_class cl = fl + 1;
        const uint64_t fl_u64 = mpz_get_u64(fl.get_mpz_t());
        const uint64_t cl_u64 = mpz_get_u64(cl.get_mpz_t());
        REQUIRE(grh_bound_u64(fl_u64, GRHBound::LLS) == p - 1ULL);
        REQUIRE(grh_bound_u64(cl_u64, GRHBound::LLS) == p);
        REQUIRE(grh_bound_mpz(fl, GRHBound::LLS) == p - 1ULL);
        REQUIRE(grh_bound_mpz(cl, GRHBound::LLS) == p);
    }
    // Multi-precision boundary cases (129..1025-bit, including LLS p=7873, 125959, 503797).
    for (uint64_t p : {7873ULL, 31489ULL, 125959ULL, 503797ULL}) {
        const mpz_class fl = exp_mpf_exact(p, 1U, 1536U);
        const mpz_class cl = fl + 1;
        REQUIRE(grh_bound_mpz(fl, GRHBound::LLS) == p - 1ULL);
        REQUIRE(grh_bound_mpz(cl, GRHBound::LLS) == p);
    }
    for (uint64_t p : {15749ULL, 62977ULL}) {
        const mpz_class fl = exp_mpf_exact(p, 2U, 768U);
        const mpz_class cl = fl + 1;
        REQUIRE(grh_bound_mpz(fl, GRHBound::Bach) == p - 1ULL);
        REQUIRE(grh_bound_mpz(cl, GRHBound::Bach) == p);
    }

    // Exercise multi-iteration precision-doubling inside `detail::grh_bound_ge_mpf`:
    // Starting with `initial_extra_bits = 8` (`err ~= 2^{-11}`), scan `m >= 4000`
    // until `exp(sqrt(m))` lands within `err` of an integer, forcing iteration 1
    // to be undecided (`iters >= 2`) and proving exact Lindemann-Weierstrass separation.
    {
        size_t zero_iters = 99U;
        const mpz_class dummy_n(7);
        REQUIRE(detail::grh_bound_ge_mpf(
            dummy_n.get_mpz_t(), 0ULL, 1U, 8UL, &zero_iters));
        REQUIRE(zero_iters == 0U);

        // Regression test: `initial_extra_bits > 4096UL` must execute at least one
        // certified precision pass rather than skipping the loop and returning `true`.
        size_t high_prec_iters = 0U;
        const mpz_class three_n(3);
        REQUIRE(!detail::grh_bound_ge_mpf(
            three_n.get_mpz_t(), 1000ULL, 1U, 8192UL, &high_prec_iters));
        REQUIRE(high_prec_iters == 1U);

        bool multi_iter_exercised = false;
        for (uint64_t m = 4000ULL; m < 40000ULL; ++m) {
            const mpz_class fl = exp_mpf_exact(m, 1U, 384U);
            const mpz_class cl = fl + 1;
            size_t iters_fl = 0U;
            size_t iters_cl = 0U;
            const bool ge_fl = detail::grh_bound_ge_mpf(
                fl.get_mpz_t(), m, 1U, 8UL, &iters_fl);
            const bool ge_cl = detail::grh_bound_ge_mpf(
                cl.get_mpz_t(), m, 1U, 8UL, &iters_cl);
            REQUIRE(!ge_fl && ge_cl);
            if (iters_fl >= 2U || iters_cl >= 2U) {
                REQUIRE(grh_bound_mpz(fl, GRHBound::LLS) == m - 1ULL);
                REQUIRE(grh_bound_mpz(cl, GRHBound::LLS) == m);
                multi_iter_exercised = true;
                break;
            }
        }
        REQUIRE(multi_iter_exercised);
    }

    std::cout << "PASSED\n";
}

// ----------------------------------------------------------------------------
// 3. Bit-Packed + Segmented + {3,5,7}-Wheel Sieve & Bulk Query Verification
// ----------------------------------------------------------------------------
void test_sieve() {
    std::cout << "[TEST] Sieve of Eratosthenes (wheel, segments, bulk query)... ";

    // Runtime `isqrt_u64` edge verification around 2^32 - 1 and UINT64_MAX.
    REQUIRE(detail::isqrt_u64(0ULL) == 0ULL);
    REQUIRE(detail::isqrt_u64(1ULL) == 1ULL);
    REQUIRE(detail::isqrt_u64(2ULL) == 1ULL);
    REQUIRE(detail::isqrt_u64(3ULL) == 1ULL);
    REQUIRE(detail::isqrt_u64(4ULL) == 2ULL);
    constexpr uint64_t kMaxRoot = 4294967295ULL;
    REQUIRE(detail::isqrt_u64(kMaxRoot * kMaxRoot - 1ULL) == kMaxRoot - 1ULL);
    REQUIRE(detail::isqrt_u64(kMaxRoot * kMaxRoot) == kMaxRoot);
    REQUIRE(detail::isqrt_u64(kMaxRoot * kMaxRoot + 1ULL) == kMaxRoot);
    REQUIRE(detail::isqrt_u64(std::numeric_limits<uint64_t>::max()) == kMaxRoot);

    // Edge limits covering wheel word 0, p=11^2=121 threshold, and word boundaries.
    for (uint64_t lim : {0ULL, 1ULL, 2ULL, 3ULL, 4ULL, 5ULL, 6ULL, 7ULL, 8ULL,
                         9ULL, 10ULL, 11ULL, 15ULL, 16ULL, 17ULL, 63ULL, 64ULL,
                         65ULL, 119ULL, 120ULL, 121ULL, 122ULL, 127ULL, 128ULL,
                         129ULL, 13439ULL, 13440ULL, 13441ULL}) {
        SieveOfEratosthenes s(lim);
        const auto p1 = s.extract_primes();
        const auto p2 = segmented_primes_up_to(lim);
        REQUIRE(p1 == p2);
        REQUIRE(s.count_primes() == p1.size());
        std::vector<uint64_t> all_q(static_cast<size_t>(lim + 1ULL));
        for (uint64_t n = 0; n <= lim; ++n) {
            all_q[static_cast<size_t>(n)] = n;
            REQUIRE(s.is_prime(n) == is_prime_trial_u64(n));
        }
        REQUIRE(s.count_primes_bulk(all_q) == p1.size());
        REQUIRE(s.count_primes_bulk_unchecked(all_q) == p1.size());
        REQUIRE(s.count_primes_bulk({}) == 0ULL);
        REQUIRE_THROWS(s.is_prime(lim + 1ULL), std::out_of_range);
        const uint64_t bad_q[1] = {lim + 1ULL};
        REQUIRE_THROWS(s.count_primes_bulk(bad_q), std::out_of_range);
    }

    // Exact pi(10^k) counts for k = 1..7 and memory footprint check (~N / 16 bytes).
    struct PiCase {
        uint64_t n;
        uint64_t pi_n;
    };
    const std::vector<PiCase> pi_cases = {
        {10ULL, 4ULL},
        {100ULL, 25ULL},
        {1'000ULL, 168ULL},
        {10'000ULL, 1'229ULL},
        {100'000ULL, 9'592ULL},
        {1'000'000ULL, 78'498ULL},
        {10'000'000ULL, 664'579ULL},
    };
    for (const auto& pc : pi_cases) {
        SieveOfEratosthenes s(pc.n);
        REQUIRE(s.count_primes() == pc.pi_n);
        REQUIRE(s.memory_bytes() <= pc.n / 16ULL + 16ULL);
        if (pc.n <= 1'000'000ULL) {
            const auto sp = segmented_primes_up_to(pc.n);
            REQUIRE(sp.size() == pc.pi_n);
            REQUIRE(sp == s.extract_primes());
        }
    }

    // Segment boundary stress tests around 1x and 2x segment span (524,288).
    constexpr uint64_t seg_span = SieveOfEratosthenes::kSegmentBits * 2ULL;
    for (uint64_t lim : {seg_span - 2, seg_span - 1, seg_span, seg_span + 1,
                         seg_span + 2, seg_span + 3, 2 * seg_span - 1,
                         2 * seg_span, 2 * seg_span + 1}) {
        SieveOfEratosthenes s(lim);
        const auto p1 = s.extract_primes();
        const auto p2 = segmented_primes_up_to(lim);
        REQUIRE(p1 == p2);
        REQUIRE(s.count_primes() == p1.size());
        for (uint64_t x = lim - 100ULL; x <= lim; ++x) {
            REQUIRE(s.is_prime(x) == is_prime_mr_u32(static_cast<uint32_t>(x)));
        }
    }

    std::cout << "PASSED\n";
}

// ----------------------------------------------------------------------------
// 4. Exhaustive Cross-Validation for All n <= 1,000,000
// ----------------------------------------------------------------------------
void test_exhaustive_1e6() {
    std::cout << "[TEST] Exhaustive cross-validation on [0, 1,000,000]... ";

    constexpr uint64_t N = 1'000'000ULL;
    const SieveOfEratosthenes sieve(N);
    const PrimeTable table(grh_bound_u64(N, GRHBound::Bach));

    for (uint64_t n = 0; n <= N; ++n) {
        const bool truth = sieve.is_prime_unchecked(n);
        REQUIRE(is_prime_mr_u32(static_cast<uint32_t>(n)) == truth);
        REQUIRE(is_prime_mr_u64_sinclair(n) == truth);
        REQUIRE(is_prime_mr_u64_primes12(n) == truth);
        REQUIRE(is_prime_miller_grh(n, GRHBound::LLS, table) == truth);
        REQUIRE(is_prime_miller_grh(n, GRHBound::Bach, table) == truth);
    }

    // Cross-validate AllIntegers, per-call sieve (Bach & LLS), prefiltered GRH, and Miller 1976 on [0, 10,000].
    for (uint64_t n = 0; n <= 10'000ULL; ++n) {
        const bool truth = sieve.is_prime_unchecked(n);
        REQUIRE(is_prime_miller_grh(n, GRHBound::LLS, BaseMode::AllIntegers) == truth);
        REQUIRE(is_prime_miller_grh(n, GRHBound::LLS, BaseMode::PrimesOnly) == truth);
        REQUIRE(is_prime_miller_grh(n, GRHBound::Bach, BaseMode::PrimesOnly) == truth);
        REQUIRE(is_prime_miller_grh_prefiltered(n, GRHBound::LLS, table) == truth);
        REQUIRE(is_prime_miller_grh_prefiltered(n, GRHBound::Bach, table) == truth);
        REQUIRE(is_prime_miller_original_1976_u64(n, GRHBound::LLS, table) == truth);
        if (n <= 3'050ULL) {
            REQUIRE(is_prime_miller_grh(n, GRHBound::Bach, BaseMode::AllIntegers) == truth);
        }
    }

    // Cross-validate ALL mpz_class overloads (including prefiltered & Miller 1976 mpz) across [0, 3,050].
    MpzRng rng(42);
    for (uint64_t n = 0; n <= 3'050ULL; ++n) {
        const bool truth = sieve.is_prime_unchecked(n);
        const mpz_class m = mpz_from_u64(n);
        REQUIRE(is_prime_miller_grh(m, GRHBound::LLS, table) == truth);
        REQUIRE(is_prime_miller_grh(m, GRHBound::Bach, table) == truth);
        REQUIRE(is_prime_miller_grh_prefiltered(m, GRHBound::LLS, table) == truth);
        REQUIRE(is_prime_miller_grh_prefiltered(m, GRHBound::Bach, table) == truth);
        REQUIRE(is_prime_miller_original_1976_mpz(m, GRHBound::LLS, table) == truth);
        REQUIRE(is_prime_mr_probabilistic(m, 20, rng) == truth);
        if (n <= 400ULL || (n >= 2995ULL && n <= 3005ULL)) {
            REQUIRE(is_prime_miller_grh(m, GRHBound::LLS, BaseMode::PrimesOnly) == truth);
            REQUIRE(is_prime_miller_grh(m, GRHBound::LLS, BaseMode::AllIntegers) == truth);
        }
    }

    std::cout << "PASSED\n";
}

// ----------------------------------------------------------------------------
// 5. Sinclair 7-Base Divisor Exhaustion Test
// ----------------------------------------------------------------------------
void test_sinclair_divisors() {
    std::cout << "[TEST] Sinclair 7-base divisor exhaustion... ";
    for (uint64_t base : kMrBasesSinclair64) {
        for (uint64_t d = 1ULL; d <= base / d; ++d) {
            if (base % d == 0ULL) {
                const uint64_t q = base / d;
                REQUIRE(is_prime_mr_u64_sinclair(d) == is_prime_trial_u64(d));
                REQUIRE(is_prime_mr_u64_sinclair(q) == is_prime_trial_u64(q));
            }
        }
    }
    std::cout << "PASSED\n";
}

// ----------------------------------------------------------------------------
// 6. 64-bit Boundaries, Primes, Semi-Primes, Random Odd Composites, & Powers
// ----------------------------------------------------------------------------
void test_64bit_boundaries_and_powers() {
    std::cout << "[TEST] 64-bit boundaries, large primes, composites, & powers... ";

    // Direct unit tests of Miller 1976 perfect-power detector across 64-bit edge cases.
    REQUIRE(!detail::is_perfect_power_u64(0ULL));
    REQUIRE(!detail::is_perfect_power_u64(1ULL));
    REQUIRE(!detail::is_perfect_power_u64(2ULL));
    REQUIRE(!detail::is_perfect_power_u64(3ULL));
    REQUIRE(detail::is_perfect_power_u64(4ULL));     // 2^2
    REQUIRE(!detail::is_perfect_power_u64(6ULL));
    REQUIRE(detail::is_perfect_power_u64(8ULL));     // 2^3
    REQUIRE(detail::is_perfect_power_u64(9ULL));     // 3^2
    REQUIRE(detail::is_perfect_power_u64(1ULL << 63));
    REQUIRE(detail::is_perfect_power_u64(4294967291ULL * 4294967291ULL));  // p^2 near 2^64
    REQUIRE(detail::is_perfect_power_u64(2642245ULL * 2642245ULL * 2642245ULL));  // m^3
    REQUIRE(detail::is_perfect_power_u64(12157665459056928801ULL));  // 3^40
    REQUIRE(detail::is_perfect_power_u64(7450580596923828125ULL));   // 5^27
    REQUIRE(!detail::is_perfect_power_u64(4294967291ULL * 4294967279ULL));
    REQUIRE(!detail::is_perfect_power_u64(std::numeric_limits<uint64_t>::max()));
    REQUIRE(!detail::is_perfect_power_u64(std::numeric_limits<uint64_t>::max() - 58ULL));

    const PrimeTable table(grh_bound_u64(std::numeric_limits<uint64_t>::max(),
                                         GRHBound::Bach));

    const std::vector<uint64_t> known_primes = {
        2ULL,
        3ULL,
        5ULL,
        7ULL,
        37ULL,
        61ULL,
        2999ULL,
        3001ULL,
        65537ULL,
        2147483647ULL,              // M_31 = 2^31 - 1
        4294967291ULL,              // Largest prime < 2^32
        4294967311ULL,              // Smallest prime > 2^32
        281474976710597ULL,         // Largest prime < 2^48
        2305843009213693951ULL,     // M_61 = 2^61 - 1
        9223372036854775783ULL,     // Largest prime < 2^63
        9223372036854775837ULL,     // Smallest prime > 2^63
        18446744073709551557ULL     // 2^64 - 59 (largest 64-bit prime)
    };

    for (uint64_t p : known_primes) {
        REQUIRE(is_prime_mr_u64(p));
        REQUIRE(is_prime_mr_u64_sinclair(p));
        REQUIRE(is_prime_mr_u64_primes12(p));
        REQUIRE(is_prime_miller_grh(p, GRHBound::LLS, table));
        REQUIRE(is_prime_miller_grh(p, GRHBound::Bach, table));
        REQUIRE(is_prime_miller_original_1976_u64(p, GRHBound::LLS, table));

        // Verify witness introspection tests exact pi(eff_bound) bases on primes >= 5.
        const MillerGRHReport rep = inspect_miller_grh(p, GRHBound::LLS, table);
        REQUIRE(rep.is_prime);
        REQUIRE(rep.witness_or_factor == 0ULL);
        if (p >= 5ULL) {
            REQUIRE(rep.bases_tested == table.count_up_to(rep.eff_bound));
        }
        const MillerGRHReport rep_standalone = inspect_miller_grh(p, GRHBound::LLS);
        REQUIRE(rep_standalone.is_prime == rep.is_prime &&
                rep_standalone.raw_bound == rep.raw_bound &&
                rep_standalone.eff_bound == rep.eff_bound &&
                rep_standalone.bases_tested == rep.bases_tested &&
                rep_standalone.witness_or_factor == rep.witness_or_factor &&
                rep_standalone.rejected_by_divisibility ==
                    rep.rejected_by_divisibility);
    }

    // Verify standalone 2-arg `inspect_miller_grh` parity on composites & edge values (u64 & mpz).
    for (uint64_t v : {0ULL, 1ULL, 2ULL, 3ULL, 4ULL, 9ULL, 2047ULL, 5455590801ULL}) {
        const MillerGRHReport r1 = inspect_miller_grh(v, GRHBound::LLS, table);
        const MillerGRHReport r2 = inspect_miller_grh(v, GRHBound::LLS);
        REQUIRE(r1.is_prime == r2.is_prime && r1.raw_bound == r2.raw_bound &&
                r1.eff_bound == r2.eff_bound && r1.bases_tested == r2.bases_tested &&
                r1.witness_or_factor == r2.witness_or_factor &&
                r1.rejected_by_divisibility == r2.rejected_by_divisibility);

        const mpz_class mv = mpz_from_u64(v);
        const MillerGRHReport m1 = inspect_miller_grh(mv, GRHBound::LLS, table);
        const MillerGRHReport m2 = inspect_miller_grh(mv, GRHBound::LLS);
        REQUIRE(m1.is_prime == m2.is_prime && m1.raw_bound == m2.raw_bound &&
                m1.eff_bound == m2.eff_bound && m1.bases_tested == m2.bases_tested &&
                m1.witness_or_factor == m2.witness_or_factor &&
                m1.rejected_by_divisibility == m2.rejected_by_divisibility);
    }

    // Stress-test BaseMode::AllIntegers on high-bit (>2^63) 64-bit primes & composites.
    REQUIRE(is_prime_miller_grh(9223372036854775837ULL, GRHBound::LLS, BaseMode::AllIntegers));
    REQUIRE(is_prime_miller_grh(18446744073709551557ULL, GRHBound::LLS, BaseMode::AllIntegers));
    REQUIRE(is_prime_miller_grh(18446744073709551557ULL, GRHBound::Bach, BaseMode::AllIntegers));
    REQUIRE(!is_prime_miller_grh(std::numeric_limits<uint64_t>::max(), GRHBound::Bach, BaseMode::AllIntegers));
    REQUIRE(!is_prime_miller_grh(4294967291ULL * 4294967279ULL, GRHBound::LLS, BaseMode::AllIntegers));

    const std::vector<uint64_t> known_composites = {
        0ULL,
        1ULL,
        4ULL,
        9ULL,
        2047ULL,                     // 2^11 - 1 = 23 * 89
        8388607ULL,                  // 2^23 - 1 = 47 * 178481
        536870911ULL,                // 2^29 - 1 = 233 * 1103 * 2089
        137438953471ULL,             // 2^37 - 1 = 223 * 616318177
        4294967291ULL * 4294967291ULL,   // p^2 near 2^64
        4294967291ULL * 4294967279ULL,   // Semi-prime near 2^64
        2642245ULL * 2642245ULL * 2642245ULL,  // Perfect cube near 2^64
        12157665459056928801ULL,     // 3^40 (high prime power)
        std::numeric_limits<uint64_t>::max(),        // 2^64 - 1
        std::numeric_limits<uint64_t>::max() - 2ULL, // 2^64 - 3
        std::numeric_limits<uint64_t>::max() - 4ULL, // 2^64 - 5
        std::numeric_limits<uint64_t>::max() - 56ULL,// 2^64 - 57
        std::numeric_limits<uint64_t>::max() - 60ULL // 2^64 - 61
    };

    for (uint64_t c : known_composites) {
        REQUIRE(!is_prime_mr_u64(c));
        REQUIRE(!is_prime_mr_u64_sinclair(c));
        REQUIRE(!is_prime_mr_u64_primes12(c));
        REQUIRE(!is_prime_miller_grh(c, GRHBound::LLS, table));
        REQUIRE(!is_prime_miller_grh(c, GRHBound::Bach, table));
        REQUIRE(!is_prime_miller_original_1976_u64(c, GRHBound::LLS, table));
    }

    // Random 64-bit odd numbers (> 2^63 Included): cross-check all 64-bit deterministic variants.
    std::mt19937_64 rng64(0x64B17C0DE5EEDULL);
    for (int i = 0; i < 500; ++i) {
        const uint64_t x = rng64() | 1ULL;
        const bool expected = is_prime_mr_u64_sinclair(x);
        REQUIRE(is_prime_mr_u64_primes12(x) == expected);
        REQUIRE(is_prime_mr_u64(x) == expected);
        REQUIRE(is_prime_miller_grh(x, GRHBound::LLS, table) == expected);
        REQUIRE(is_prime_miller_grh(x, GRHBound::Bach, table) == expected);
        REQUIRE(is_prime_miller_original_1976_u64(x, GRHBound::LLS, table) == expected);
    }

    std::cout << "PASSED\n";
}

// ----------------------------------------------------------------------------
// 7. Adversarial Composites: Carmichael (64..1025-bit), OEIS A014233, & Arnault
// ----------------------------------------------------------------------------
/// Constructs a 3-factor François Arnault (1995) strong pseudoprime `n = p1 * p2 * p3`
/// (`p1 = 2u + 1`, `p2 = 2*k2*u + 1`, `p3 = 2*k3*u + 1`) via CRT + Quadratic Reciprocity
/// that passes SPRP for ALL prime bases in `target_primes` simultaneously.
mpz_class construct_arnault_sprp(const std::vector<uint64_t>& target_primes,
                                 unsigned int min_p1_bits) {
    constexpr uint64_t k2 = 37ULL;  // 1 (mod 4), > max(target_primes)
    constexpr uint64_t k3 = 41ULL;  // 1 (mod 4), > max(target_primes)

    auto legendre = [](uint64_t a, uint64_t p) -> int {
        const uint64_t r = pow_mod_u64_direct(a % p, (p - 1ULL) / 2ULL, p);
        if (r == 0ULL) return 0;
        return (r == 1ULL) ? 1 : -1;
    };

    mpz_class rem = 1;
    mpz_class mod = 4;  // u === 1 (mod 4) => p1, p2, p3 === 3 (mod 8) => (2/p_i) = -1.

    auto crt_merge = [&](uint64_t r, uint64_t m) {
        const mpz_class m_z = mpz_from_u64(m);
        mpz_class inv;
        const int ok = mpz_invert(inv.get_mpz_t(), mod.get_mpz_t(), m_z.get_mpz_t());
        REQUIRE(ok != 0);
        mpz_class diff = (mpz_from_u64(r) - rem) % m_z;
        if (diff < 0) diff += m_z;
        mpz_class k = (diff * inv) % m_z;
        rem += mod * k;
        mod *= m_z;
    };

    // Korselt divisibility condition: (p_i - 1) = 2*k_i*u | (p1*p2*p3 - 1).
    const uint64_t lin = 2ULL * (k2 + k3 + k2 * k3);
    const uint64_t con = 1ULL + k2 + k3;
    auto solve_linear = [&](uint64_t m) -> uint64_t {
        for (uint64_t u = 0ULL; u < m; ++u) {
            if ((lin * u + con) % m == 0ULL) return u;
        }
        REQUIRE(false);
        return 0ULL;
    };
    crt_merge(solve_linear(k2), k2);
    crt_merge(solve_linear(k3), k3);

    // Align Legendre symbols (q / p1) == (q / p2) == (q / p3) for every odd prime q.
    for (uint64_t q : target_primes) {
        if (q == 2ULL) continue;
        bool found = false;
        for (uint64_t u = 0ULL; u < q; ++u) {
            const uint64_t r1 = (2ULL * u + 1ULL) % q;
            const uint64_t r2 = (2ULL * k2 * u + 1ULL) % q;
            const uint64_t r3 = (2ULL * k3 * u + 1ULL) % q;
            if (r1 == 0ULL || r2 == 0ULL || r3 == 0ULL) continue;
            const int l1 = legendre(r1, q);
            const int l2 = legendre(r2, q);
            const int l3 = legendre(r3, q);
            if (l1 == l2 && l2 == l3) {
                crt_merge(u, q);
                found = true;
                break;
            }
        }
        REQUIRE(found);
    }

    mpz_class base_u(1);
    base_u <<= (min_p1_bits - 1U);
    mpz_class u = base_u - (base_u % mod) + rem;
    if (u < base_u) u += mod;

    mpz_class p1, p2, p3;
    for (int iter = 0; iter < 500000; ++iter) {
        p1 = 2 * u + 1;
        if (mpz_probab_prime_p(p1.get_mpz_t(), 25) > 0) {
            p2 = 2 * mpz_from_u64(k2) * u + 1;
            if (mpz_probab_prime_p(p2.get_mpz_t(), 25) > 0) {
                p3 = 2 * mpz_from_u64(k3) * u + 1;
                if (mpz_probab_prime_p(p3.get_mpz_t(), 25) > 0) {
                    return p1 * p2 * p3;
                }
            }
        }
        u += mod;
    }
    REQUIRE(false);
    return 0;
}

void test_adversarial_composites() {
    std::cout << "[TEST] Adversarial composites (Carmichael 64..1025b, OEIS, Arnault)... "
              << std::flush;

    const PrimeTable table(550'000ULL);
    MpzRng rng(1337);

    // 7a. Classic Carmichael numbers.
    const std::vector<uint64_t> carmichaels = {
        561ULL,    1105ULL,   1729ULL,   2465ULL,   2821ULL,   6601ULL,
        8911ULL,   10585ULL,  15841ULL,  29341ULL,  41041ULL,  46657ULL,
        52633ULL,  62745ULL,  63973ULL,  75361ULL,  101101ULL, 115921ULL,
        126217ULL, 162401ULL, 172081ULL, 188461ULL, 252601ULL, 278545ULL,
        294409ULL, 314821ULL, 334153ULL, 340561ULL, 399001ULL, 410041ULL,
        449065ULL, 488881ULL, 512461ULL};
    for (uint64_t c : carmichaels) {
        REQUIRE(!is_prime_mr_u32(static_cast<uint32_t>(c)));
        REQUIRE(!is_prime_mr_u64_sinclair(c));
        REQUIRE(!is_prime_mr_u64_primes12(c));
        REQUIRE(!is_prime_miller_grh(c, GRHBound::LLS, table));
        REQUIRE(!is_prime_miller_grh(c, GRHBound::Bach, table));
        REQUIRE(!is_prime_miller_original_1976_u64(c, GRHBound::LLS, table));
    }

    // 7b. Large 64-bit Chernick Carmichael number: (6m+1)(12m+1)(18m+1).
    uint64_t big_carmichael = 0ULL;
    for (uint64_t m = 100'000ULL; m < 200'000ULL; ++m) {
        const uint64_t p1 = 6ULL * m + 1ULL;
        const uint64_t p2 = 12ULL * m + 1ULL;
        const uint64_t p3 = 18ULL * m + 1ULL;
        if (is_prime_trial_u64(p1) && is_prime_trial_u64(p2) &&
            is_prime_trial_u64(p3)) {
            big_carmichael = p1 * p2 * p3;
            REQUIRE((big_carmichael - 1ULL) % (p1 - 1ULL) == 0ULL);
            REQUIRE((big_carmichael - 1ULL) % (p2 - 1ULL) == 0ULL);
            REQUIRE((big_carmichael - 1ULL) % (p3 - 1ULL) == 0ULL);
            break;
        }
    }
    REQUIRE(big_carmichael > (1ULL << 50));
    REQUIRE(!is_prime_mr_u64_sinclair(big_carmichael));
    REQUIRE(!is_prime_mr_u64_primes12(big_carmichael));
    REQUIRE(!is_prime_miller_grh(big_carmichael, GRHBound::LLS, table));
    REQUIRE(!is_prime_miller_grh(big_carmichael, GRHBound::Bach, table));
    REQUIRE(!is_prime_miller_original_1976_u64(big_carmichael, GRHBound::LLS, table));

    // 7c. Multi-precision Chernick Carmichael numbers at 128, 256, 512, and 1024-bit scales!
    // Each N = (6m + 1)(12m + 1)(18m + 1) is verified at runtime to satisfy Korselt's
    // Criterion (distinct prime factors p_i with (p_i - 1) | (N - 1)) and Fermat's
    // congruence a^{N - 1} === 1 (mod N), ensuring genuine Carmichael behavior.
    struct ChernickSpec {
        unsigned int min_bits;
        unsigned int m_shift;
        unsigned long delta;
    };
    const std::vector<ChernickSpec> chernick_specs = {
        {128U, 39U, 408UL},
        {256U, 82U, 1631UL},
        {512U, 167U, 293533UL},
        {1024U, 338U, 809752UL},
    };
    for (const auto& cs : chernick_specs) {
        const mpz_class m = (mpz_class(1) << cs.m_shift) + cs.delta;
        const mpz_class p1 = 6 * m + 1;
        const mpz_class p2 = 12 * m + 1;
        const mpz_class p3 = 18 * m + 1;
        REQUIRE(is_prime_miller_grh(p1, GRHBound::LLS, table));
        REQUIRE(is_prime_miller_grh(p2, GRHBound::LLS, table));
        REQUIRE(is_prime_miller_grh(p3, GRHBound::LLS, table));

        const mpz_class carm_n = p1 * p2 * p3;
        REQUIRE(mpz_sizeinbase(carm_n.get_mpz_t(), 2) >= cs.min_bits);
        REQUIRE((carm_n - 1) % (p1 - 1) == 0);
        REQUIRE((carm_n - 1) % (p2 - 1) == 0);
        REQUIRE((carm_n - 1) % (p3 - 1) == 0);

        // Confirm Fermat test is fooled (`2^{N-1} === 1 mod N`).
        mpz_class fermat_rem, two(2), nm1 = carm_n - 1;
        mpz_powm(fermat_rem.get_mpz_t(), two.get_mpz_t(), nm1.get_mpz_t(),
                 carm_n.get_mpz_t());
        REQUIRE(fermat_rem == 1);

        // All SPRP and Miller 1976 tests must defeat the Carmichael number!
        REQUIRE(!is_prime_miller_grh(carm_n, GRHBound::LLS, table));
        REQUIRE(!is_prime_mr_probabilistic(carm_n, 20, rng));
        REQUIRE(!is_prime_miller_original_1976_mpz(carm_n, GRHBound::LLS, table));
        if (cs.min_bits <= 512U) {
            REQUIRE(!is_prime_miller_grh(carm_n, GRHBound::Bach, table));
        }
    }

    // 7d. OEIS A014233: Smallest strong pseudoprimes to the first k prime bases (64-bit).
    struct SprpCase64 {
        uint64_t n;
        std::vector<uint64_t> fooled_bases;
    };
    const std::vector<SprpCase64> sprp64 = {
        {2047ULL, {2}},
        {1373653ULL, {2, 3}},
        {25326001ULL, {2, 3, 5}},
        {3215031751ULL, {2, 3, 5, 7}},
        {4759123141ULL, {2, 7, 61}},  // Minimal counterexample to 32-bit {2, 7, 61}!
        {2152302898747ULL, {2, 3, 5, 7, 11}},
        {3474749660383ULL, {2, 3, 5, 7, 11, 13}},
        {341550071728321ULL, {2, 3, 5, 7, 11, 13, 17}},
        {3825123056546413051ULL, {2, 3, 5, 7, 11, 13, 17, 19, 23}},
    };
    for (const auto& sc : sprp64) {
        const Montgomery64 mont(sc.n);
        const auto [d, s] = decompose_n_minus_1(sc.n);
        for (uint64_t a : sc.fooled_bases) {
            REQUIRE(is_sprp_u64(mont, d, s, a));
        }
        REQUIRE(!is_prime_mr_u64_sinclair(sc.n));
        REQUIRE(!is_prime_mr_u64_primes12(sc.n));
        REQUIRE(!is_prime_miller_grh(sc.n, GRHBound::LLS, table));
        REQUIRE(!is_prime_miller_grh(sc.n, GRHBound::Bach, table));
        REQUIRE(!is_prime_miller_original_1976_u64(sc.n, GRHBound::LLS, table));
    }

    // 7e. Multi-precision OEIS A014233 a(12) & a(13) + exact witness introspection!
    const mpz_class sprp12("318665857834031151167461");   // Fools primes 2..37 (first 12)
    const mpz_class sprp13("3317044064679887385961981");  // Fools primes 2..41 (first 13)
    {
        const MpzSprpContext ctx12(sprp12);
        for (uint64_t a : kMrBasesPrimes12) {
            REQUIRE(ctx12.is_sprp_u64(a));
        }
        REQUIRE(!is_prime_miller_grh(sprp12, GRHBound::LLS, table));
        REQUIRE(!is_prime_miller_grh(sprp12, GRHBound::Bach, table));
        REQUIRE(!is_prime_miller_original_1976_mpz(sprp12, GRHBound::LLS, table));
        REQUIRE(!is_prime_mr_probabilistic(sprp12, 20, rng));

        // Because sprp12 < sprp13 = a(13), sprp12 MUST fail at the 13th prime 41!
        const MillerGRHReport rep12 = inspect_miller_grh(sprp12, GRHBound::LLS, table);
        REQUIRE(!rep12.is_prime);
        REQUIRE(!rep12.rejected_by_divisibility);
        REQUIRE(rep12.bases_tested == 13U);
        REQUIRE(rep12.witness_or_factor == 41ULL);

        const MpzSprpContext ctx13(sprp13);
        for (uint64_t a : kMrBasesPrimes12) {
            REQUIRE(ctx13.is_sprp_u64(a));
        }
        REQUIRE(ctx13.is_sprp_u64(41ULL));
        REQUIRE(!is_prime_miller_grh(sprp13, GRHBound::LLS, table));
        REQUIRE(!is_prime_miller_grh(sprp13, GRHBound::Bach, table));
        REQUIRE(!is_prime_miller_original_1976_mpz(sprp13, GRHBound::LLS, table));
        REQUIRE(!is_prime_mr_probabilistic(sprp13, 20, rng));

        const MillerGRHReport rep13 = inspect_miller_grh(sprp13, GRHBound::LLS, table);
        REQUIRE(!rep13.is_prime);
        REQUIRE(rep13.bases_tested >= 14U);
        REQUIRE(rep13.witness_or_factor >= 43ULL &&
                rep13.witness_or_factor <= rep13.eff_bound);

        // Base-2 SPRP divisible by 3: `5,455,590,801 = 3 * 691 * 1481 * 1777` fools
        // base 2 (`2^d === -1 mod n`) and exercises the interior `l | n` divisibility
        // exit at `l = 3` (`bases_tested == 2`, `rejected_by_divisibility == true`)
        // in both 64-bit and multi-precision Miller-GRH!
        constexpr uint64_t kB2SprpDiv3 = 5455590801ULL;
        const Montgomery64 mont_div3(kB2SprpDiv3);
        const auto [d_div3, s_div3] = decompose_n_minus_1(kB2SprpDiv3);
        REQUIRE(is_sprp_u64(mont_div3, d_div3, s_div3, 2ULL));
        REQUIRE(kB2SprpDiv3 % 3ULL == 0ULL);

        const MillerGRHReport rep_d3_64 =
            inspect_miller_grh(kB2SprpDiv3, GRHBound::LLS, table);
        REQUIRE(!rep_d3_64.is_prime && rep_d3_64.rejected_by_divisibility &&
                rep_d3_64.bases_tested == 2U && rep_d3_64.witness_or_factor == 3ULL);

        const MillerGRHReport rep_d3_mpz =
            inspect_miller_grh(mpz_from_u64(kB2SprpDiv3), GRHBound::LLS, table);
        REQUIRE(!rep_d3_mpz.is_prime && rep_d3_mpz.rejected_by_divisibility &&
                rep_d3_mpz.bases_tested == 2U && rep_d3_mpz.witness_or_factor == 3ULL);
    }

    // 7f. Arnault (1995) multi-base strong pseudoprimes (~155-bit & ~250-bit, fool primes 2..29).
    const std::vector<uint64_t> arnault_bases = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29};
    for (unsigned int p1_bits : {48U, 80U}) {
        const mpz_class arnault_n = construct_arnault_sprp(arnault_bases, p1_bits);
        REQUIRE(mpz_sizeinbase(arnault_n.get_mpz_t(), 2) >= 3U * p1_bits);

        const MpzSprpContext ctx(arnault_n);
        for (uint64_t a : arnault_bases) {
            REQUIRE(ctx.is_sprp_u64(a));
        }
        REQUIRE(!is_prime_miller_grh(arnault_n, GRHBound::LLS, table));
        REQUIRE(!is_prime_miller_grh(arnault_n, GRHBound::Bach, table));
        REQUIRE(!is_prime_miller_original_1976_mpz(arnault_n, GRHBound::LLS, table));
        REQUIRE(!is_prime_mr_probabilistic(arnault_n, 20, rng));

        const MillerGRHReport rep_arn = inspect_miller_grh(arnault_n, GRHBound::LLS, table);
        REQUIRE(!rep_arn.is_prime);
        REQUIRE(rep_arn.bases_tested >= 11U);
        REQUIRE(rep_arn.witness_or_factor >= 31ULL &&
                rep_arn.witness_or_factor <= rep_arn.eff_bound);
    }

    std::cout << "PASSED\n";
}

// ----------------------------------------------------------------------------
// 8. Multi-Precision (128..1024-bit): Primes, Semi-Primes, Odd Composites, & Errors
// ----------------------------------------------------------------------------
void test_multiprecision_128_to_1024() {
    std::cout << "[TEST] Multi-precision (128..1024-bit) all categories & errors... "
              << std::flush;

    const PrimeTable table(520'000ULL);
    MpzRng rng(20260417ULL);

    // Negative & tiny values across boolean & inspect APIs.
    for (int v : {-101, -7, -2, -1, 0, 1, 4, 6, 9, 15}) {
        REQUIRE(!is_prime_miller_grh(mpz_class(v), GRHBound::LLS, table));
        REQUIRE(!is_prime_miller_original_1976_mpz(mpz_class(v), GRHBound::LLS, table));
        REQUIRE(!is_prime_mr_probabilistic(mpz_class(v), 20, rng));
        REQUIRE(!inspect_miller_grh(mpz_class(v), GRHBound::LLS, table).is_prime);
    }
    for (int v : {2, 3, 5, 7, 11, 13}) {
        REQUIRE(is_prime_miller_grh(mpz_class(v), GRHBound::LLS, table));
        REQUIRE(is_prime_miller_original_1976_mpz(mpz_class(v), GRHBound::LLS, table));
        REQUIRE(is_prime_mr_probabilistic(mpz_class(v), 20, rng));
        REQUIRE(inspect_miller_grh(mpz_class(v), GRHBound::LLS, table).is_prime);
    }

    // MpzRng determinism check via reseed() + convenience seed overload.
    {
        MpzRng r1(777ULL), r2(777ULL);
        mpz_class bound = mpz_class(1) << 128;
        mpz_t x1, x2;
        mpz_init(x1);
        mpz_init(x2);
        r1.urandomm(x1, bound.get_mpz_t());
        r2.urandomm(x2, bound.get_mpz_t());
        REQUIRE(mpz_cmp(x1, x2) == 0);
        r1.reseed(777ULL);
        r1.urandomm(x1, bound.get_mpz_t());
        REQUIRE(mpz_cmp(x1, x2) == 0);
        mpz_clear(x1);
        mpz_clear(x2);
    }

    // Error paths: rounds == 0 and undersized PrimeTable across all overloads.
    REQUIRE_THROWS(is_prime_mr_probabilistic(mpz_class(17), 0, rng),
                   std::invalid_argument);
    const PrimeTable tiny_table(10ULL);
    REQUIRE_THROWS(is_prime_miller_grh(1000003ULL, GRHBound::LLS, tiny_table),
                   std::out_of_range);
    REQUIRE_THROWS(is_prime_miller_grh(mpz_class(1000003), GRHBound::LLS, tiny_table),
                   std::out_of_range);
    REQUIRE_THROWS(inspect_miller_grh(1000003ULL, GRHBound::LLS, tiny_table),
                   std::out_of_range);
    REQUIRE_THROWS(inspect_miller_grh(mpz_class(1000003), GRHBound::LLS, tiny_table),
                   std::out_of_range);
    REQUIRE_THROWS(
        is_prime_miller_original_1976_u64(1000003ULL, GRHBound::LLS, tiny_table),
        std::out_of_range);
    REQUIRE_THROWS(
        is_prime_miller_original_1976_mpz(mpz_class(1000003), GRHBound::LLS, tiny_table),
        std::out_of_range);

    // Mersenne primes M_127 and M_521.
    const mpz_class m127 = (mpz_class(1) << 127) - 1;
    const mpz_class m521 = (mpz_class(1) << 521) - 1;
    REQUIRE(is_prime_miller_grh(m127, GRHBound::LLS, table));
    REQUIRE(is_prime_miller_grh(m127, GRHBound::Bach, table));
    REQUIRE(is_prime_miller_grh(m127, GRHBound::LLS, BaseMode::PrimesOnly));
    REQUIRE(is_prime_miller_original_1976_mpz(m127, GRHBound::LLS, table));
    REQUIRE(is_prime_mr_probabilistic(m127, 40, 12345ULL));

    REQUIRE(is_prime_miller_grh(m521, GRHBound::LLS, table));
    REQUIRE(is_prime_mr_probabilistic(m521, 40, rng));

    // Primes, semi-primes, prime powers, and general odd composites across 128..1024 bits.
    for (unsigned int bits : {128U, 256U, 512U, 1024U}) {
        // (1) Prime of `bits` bits.
        mpz_class seed_val(1);
        seed_val <<= (bits - 1U);
        seed_val += 123456789UL;
        mpz_class prime_n;
        mpz_nextprime(prime_n.get_mpz_t(), seed_val.get_mpz_t());
        REQUIRE(mpz_probab_prime_p(prime_n.get_mpz_t(), 50) > 0);

        REQUIRE(is_prime_mr_probabilistic(prime_n, 20, rng));
        REQUIRE(is_prime_mr_probabilistic(prime_n, 40, rng));
        REQUIRE(is_prime_miller_grh(prime_n, GRHBound::LLS, table));
        if (bits <= 256U) {
            REQUIRE(is_prime_miller_grh(prime_n, GRHBound::Bach, table));
            REQUIRE(is_prime_miller_original_1976_mpz(prime_n, GRHBound::LLS, table));
        }

        const MillerGRHReport prime_rep = inspect_miller_grh(prime_n, GRHBound::LLS, table);
        REQUIRE(prime_rep.is_prime);
        REQUIRE(prime_rep.bases_tested == table.count_up_to(prime_rep.eff_bound));

        // (2) Balanced semi-prime p * q of ~`bits` bits (no small prime factor!).
        mpz_class half_seed(1);
        half_seed <<= (bits / 2U - 1U);
        half_seed += 987654321UL;
        mpz_class p, q;
        mpz_nextprime(p.get_mpz_t(), half_seed.get_mpz_t());
        mpz_nextprime(q.get_mpz_t(), p.get_mpz_t());
        const mpz_class semiprime = p * q;
        REQUIRE(!is_prime_mr_probabilistic(semiprime, 20, rng));
        REQUIRE(!is_prime_miller_grh(semiprime, GRHBound::LLS, table));
        REQUIRE(!is_prime_miller_original_1976_mpz(semiprime, GRHBound::LLS, table));

        const MillerGRHReport sp_rep = inspect_miller_grh(semiprime, GRHBound::LLS, table);
        REQUIRE(!sp_rep.is_prime);
        REQUIRE(!sp_rep.rejected_by_divisibility);
        REQUIRE(sp_rep.bases_tested <= 5U);  // Early termination via SPRP witness!

        // (3) Odd prime square p^2 (exercises perfect-power elimination in Miller 1976
        //     and subgroup containment G_n in SPRP Miller-GRH).
        const mpz_class prime_sq = p * p;
        REQUIRE(!is_prime_mr_probabilistic(prime_sq, 20, rng));
        REQUIRE(!is_prime_miller_grh(prime_sq, GRHBound::LLS, table));
        REQUIRE(!is_prime_miller_original_1976_mpz(prime_sq, GRHBound::LLS, table));

        // (4) General odd & even composites:
        // For even `bits` in {128, 256, 512, 1024}, `2^bits - 1` has ord(2) = bits = 2^k,
        // while `d = 2^{bits - 1} - 1 === bits - 1 (mod bits)`, so `2^d === 2^{bits - 1} != +-1`
        // and the very first prime base `l = 2` rejects it via SPRP (`bases_tested == 1`).
        const mpz_class mersenne_comp = (mpz_class(1) << bits) - 1;
        REQUIRE(!is_prime_mr_probabilistic(mersenne_comp, 20, rng));
        REQUIRE(!is_prime_miller_grh(mersenne_comp, GRHBound::LLS, table));
        const MillerGRHReport mc_rep = inspect_miller_grh(mersenne_comp, GRHBound::LLS, table);
        REQUIRE(!mc_rep.is_prime && !mc_rep.rejected_by_divisibility &&
                mc_rep.bases_tested == 1U && mc_rep.witness_or_factor == 2ULL);

        const mpz_class even_comp = (mpz_class(1) << bits);
        const MillerGRHReport ev_rep = inspect_miller_grh(even_comp, GRHBound::LLS, table);
        REQUIRE(!ev_rep.is_prime && ev_rep.rejected_by_divisibility &&
                ev_rep.witness_or_factor == 2ULL);

        // Multi-factor odd composite with medium prime factor 101 (survives 2..97 divisibility,
        // rejected rapidly by base-2 SPRP!).
        const mpz_class odd_comp_101 = 101 * p * 103;
        REQUIRE(!is_prime_mr_probabilistic(odd_comp_101, 20, rng));
        REQUIRE(!is_prime_miller_grh(odd_comp_101, GRHBound::LLS, table));
        REQUIRE(!is_prime_miller_original_1976_mpz(odd_comp_101, GRHBound::LLS, table));
    }

    std::cout << "PASSED\n";
}

// ----------------------------------------------------------------------------
// 9. Performance & Scaling Sanity Check (Sieve 10^8 & Montgomery64 Speedup)
// ----------------------------------------------------------------------------
void test_performance_sanity() {
    std::cout << "[TEST] Perf sanity: Sieve(10^8) & Montgomery64 speedup... "
              << std::flush;

    // 9a. Segmented + {3,5,7}-wheel sieve up to N = 10^8: exact pi(10^8) = 5,761,455.
    const auto s0 = std::chrono::steady_clock::now();
    const SieveOfEratosthenes sieve_1e8(100'000'000ULL);
    const auto s1 = std::chrono::steady_clock::now();
    const double sieve_ms =
        std::chrono::duration<double, std::milli>(s1 - s0).count();
    REQUIRE(sieve_1e8.count_primes() == 5'761'455ULL);
    REQUIRE(sieve_1e8.is_prime(99'999'989ULL));   // Largest prime < 10^8
    REQUIRE(!sieve_1e8.is_prime(99'999'999ULL));

    // 9b. Montgomery64 vs direct u128 modular exponentiation sanity check.
    const uint64_t mod = std::numeric_limits<uint64_t>::max() - 58ULL;  // 2^64 - 59
    const uint64_t exp = mod - 1ULL;
    const Montgomery64 mont(mod);
    constexpr int kIters = 50'000;

    volatile uint64_t sink1 = 0ULL;
    const auto m0 = std::chrono::steady_clock::now();
    for (int i = 2; i < 2 + kIters; ++i) {
        sink1 ^= mont.pow(static_cast<uint64_t>(i), exp);
    }
    const auto m1 = std::chrono::steady_clock::now();

    volatile uint64_t sink2 = 0ULL;
    const auto d0 = std::chrono::steady_clock::now();
    for (int i = 2; i < 2 + kIters; ++i) {
        sink2 ^= pow_mod_u64_direct(static_cast<uint64_t>(i), exp, mod);
    }
    const auto d1 = std::chrono::steady_clock::now();

    REQUIRE(sink1 == sink2);
    const double mont_ms =
        std::chrono::duration<double, std::milli>(m1 - m0).count();
    const double direct_ms =
        std::chrono::duration<double, std::milli>(d1 - d0).count();
    const double speedup = direct_ms / mont_ms;

    std::cout << "PASSED (Sieve 10^8: " << sieve_ms
              << " ms; Mont64 vs u128: " << mont_ms << " ms vs " << direct_ms
              << " ms = " << speedup << "x)\n";
}

// ----------------------------------------------------------------------------
// 10. Multi-Threaded Concurrency & Thread-Isolation Stress Test
// ----------------------------------------------------------------------------
void test_multithreaded_concurrency() {
    std::cout << "[TEST] Multi-threaded concurrent Sieve/PrimeTable & per-thread GMP... "
              << std::flush;

    constexpr uint64_t kLimit = 200'000ULL;
    const SieveOfEratosthenes shared_sieve(kLimit);
    const PrimeTable shared_table(150'000ULL);

    const mpz_class m127 = (mpz_class(1) << 127) - 1;
    const mpz_class carm128 =
        (6 * ((mpz_class(1) << 39) + 408UL) + 1) *
        (12 * ((mpz_class(1) << 39) + 408UL) + 1) *
        (18 * ((mpz_class(1) << 39) + 408UL) + 1);
    mpz_class p256, q128_a, q128_b;
    mpz_nextprime(p256.get_mpz_t(), mpz_class(mpz_class(1) << 255).get_mpz_t());
    mpz_nextprime(q128_a.get_mpz_t(), mpz_class(mpz_class(1) << 127).get_mpz_t());
    mpz_nextprime(q128_b.get_mpz_t(), q128_a.get_mpz_t());
    const mpz_class semi256 = q128_a * q128_b;

    constexpr size_t kThreads = 4U;
    std::atomic<bool> all_ok{true};
    std::vector<std::thread> workers;
    workers.reserve(kThreads);

    for (size_t tid = 0U; tid < kThreads; ++tid) {
        workers.emplace_back([&, tid]() {
            MpzRng local_rng(0x9E3779B97F4A7C15ULL + static_cast<uint64_t>(tid) * 1337ULL);
            const MpzSprpContext local_ctx_prime(m127);
            const MpzSprpContext local_ctx_comp(semi256);

            const uint64_t chunk = (kLimit + 1ULL) / kThreads;
            const uint64_t lo = static_cast<uint64_t>(tid) * chunk;
            const uint64_t hi = (tid + 1U == kThreads) ? kLimit : (lo + chunk - 1ULL);

            std::vector<uint64_t> queries;
            queries.reserve(static_cast<size_t>(hi - lo + 1ULL));
            uint64_t expected_primes = 0ULL;
            for (uint64_t x = lo; x <= hi; ++x) {
                queries.push_back(x);
                const bool s_ans = shared_sieve.is_prime_unchecked(x);
                expected_primes += static_cast<uint64_t>(s_ans);
                if (is_prime_mr_u64(x) != s_ans ||
                    is_prime_miller_grh(x, GRHBound::LLS, shared_table) != s_ans) {
                    all_ok.store(false, std::memory_order_relaxed);
                    return;
                }
            }
            if (shared_sieve.count_primes_bulk_unchecked(queries) != expected_primes ||
                shared_sieve.count_primes_bulk(queries) != expected_primes) {
                all_ok.store(false, std::memory_order_relaxed);
                return;
            }

            for (unsigned int iter = 0U; iter < 8U; ++iter) {
                const uint64_t base = 2ULL + static_cast<uint64_t>(tid * 17U + iter * 3U);
                if (!local_ctx_prime.is_sprp_u64(base) ||
                    local_ctx_comp.is_sprp_u64(base)) {
                    all_ok.store(false, std::memory_order_relaxed);
                    return;
                }
                if (!is_prime_miller_grh(m127, GRHBound::LLS, shared_table) ||
                    !is_prime_miller_grh(p256, GRHBound::LLS, shared_table) ||
                    is_prime_miller_grh(carm128, GRHBound::LLS, shared_table) ||
                    is_prime_miller_grh(semi256, GRHBound::LLS, shared_table) ||
                    !is_prime_mr_probabilistic(p256, 20U, local_rng) ||
                    is_prime_mr_probabilistic(carm128, 20U, local_rng) ||
                    !inspect_miller_grh(m127, GRHBound::LLS, shared_table).is_prime ||
                    inspect_miller_grh(carm128, GRHBound::LLS, shared_table).is_prime) {
                    all_ok.store(false, std::memory_order_relaxed);
                    return;
                }
            }
        });
    }

    for (auto& th : workers) {
        th.join();
    }
    REQUIRE(all_ok.load());
    std::cout << "PASSED\n";
}

}  // namespace

#include "deterministic_baselines.hpp"

namespace {

void test_deterministic_baselines() {
    std::cout << "[11/11] Deterministic Baselines (Trial Division, AKS 2004, & APR-CL)... "
              << std::flush;

    // Boundary cases (n = 0, 1)
    REQUIRE(!primality::is_prime_trial_division_u64(0ULL));
    REQUIRE(!primality::is_prime_trial_division_u64(1ULL));
    REQUIRE(!primality::is_prime_aks(mpz_class(0)));
    REQUIRE(!primality::is_prime_aks(mpz_class(1)));
    REQUIRE(!primality::is_prime_aprcl(mpz_class(0)));
    REQUIRE(!primality::is_prime_aprcl(mpz_class(1)));
    REQUIRE(!primality::is_prime_aprcl_u64(0ULL));
    REQUIRE(!primality::is_prime_aprcl_u64(1ULL));

    // Required small & Fermat primes (including APR-CL special small primes 2, 3, 7, 11)
    for (uint64_t p : std::initializer_list<uint64_t>{
             2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 97ULL, 1009ULL, 1013ULL, 65537ULL}) {
        const mpz_class mp = primality::detail::aks_u64_to_mpz(p);
        REQUIRE(primality::is_prime_trial_division_u64(p));
        REQUIRE(primality::is_prime_aks(mp));
        REQUIRE(primality::is_prime_aprcl(mp));
        REQUIRE(primality::is_prime_aprcl_u64(p));
    }

    // Required composites
    for (uint64_t c : std::initializer_list<uint64_t>{4ULL, 9ULL, 15ULL, 221ULL, 1011ULL}) {
        const mpz_class mc = primality::detail::aks_u64_to_mpz(c);
        REQUIRE(!primality::is_prime_trial_division_u64(c));
        REQUIRE(!primality::is_prime_aks(mc));
        REQUIRE(!primality::is_prime_aprcl(mc));
        REQUIRE(!primality::is_prime_aprcl_u64(c));
    }

    // Required perfect powers (and higher prime powers, including 1009^2 & 1013^2)
    for (uint64_t pw : std::initializer_list<uint64_t>{
             121ULL, 169ULL, 343ULL, 8ULL, 27ULL, 125ULL, 65536ULL,
             1009ULL * 1009ULL, 1013ULL * 1013ULL}) {
        const mpz_class mpw = primality::detail::aks_u64_to_mpz(pw);
        REQUIRE(!primality::is_prime_trial_division_u64(pw));
        REQUIRE(!primality::is_prime_aks(mpw));
        REQUIRE(!primality::is_prime_aprcl(mpw));
    }

    // Required Carmichael numbers (and direct polynomial witness verification)
    for (uint64_t carm : std::initializer_list<uint64_t>{561ULL, 1105ULL, 1729ULL, 41041ULL}) {
        const mpz_class mc = primality::detail::aks_u64_to_mpz(carm);
        REQUIRE(!primality::is_prime_trial_division_u64(carm));
        REQUIRE(!primality::is_prime_aks(mc));
        REQUIRE(!primality::is_prime_aprcl(mc));
        REQUIRE(!primality::aks_check_poly_round(mc, 29ULL, 1ULL));
    }

    // Step 2 parameter & Step 5 polynomial-stage composite check (n = 311 * 313 = 97343 > r)
    const primality::AksParams p31 = primality::aks_find_r(mpz_class(31));
    REQUIRE(p31.r == 29ULL);
    REQUIRE(p31.phi_r == 28ULL);
    REQUIRE(p31.l_max == 26ULL);

    const uint64_t semi_step5 = 311ULL * 313ULL;
    const mpz_class m_semi = primality::detail::aks_u64_to_mpz(semi_step5);
    REQUIRE(primality::aks_find_r(m_semi).r < 311ULL);
    REQUIRE(!primality::is_prime_trial_division_u64(semi_step5));
    REQUIRE(!primality::is_prime_aks(m_semi));
    REQUIRE(!primality::is_prime_aprcl(m_semi));

    // Exhaustive cross-check across [0, 300] (AKS & APR-CL) and [0, 2000] (APR-CL vs TD)
    for (uint64_t n = 0ULL; n <= 300ULL; ++n) {
        const bool truth = primality::is_prime_trial_division_u64(n);
        const mpz_class mn = primality::detail::aks_u64_to_mpz(n);
        REQUIRE(primality::is_prime_aks(mn) == truth);
        REQUIRE(primality::is_prime_aprcl(mn) == truth);
    }
    for (uint64_t n = 301ULL; n <= 2000ULL; ++n) {
        REQUIRE(primality::is_prime_aprcl_u64(n) ==
                primality::is_prime_trial_division_u64(n));
    }
    REQUIRE(primality::is_prime_trial_division_u64(4294967291ULL));
    REQUIRE(!primality::is_prime_trial_division_u64(UINT64_MAX));
    REQUIRE(primality::is_prime_aprcl_u64(4294967291ULL));
    REQUIRE(primality::is_prime_aprcl_u64(18446744073709551557ULL));  // 2^64 - 59
    REQUIRE(!primality::is_prime_aprcl_u64(UINT64_MAX));
    REQUIRE(!primality::is_prime_aprcl_u64(4759123141ULL));           // Jaeschke
    REQUIRE(!primality::is_prime_aprcl_u64(3825123056546413051ULL));  // OEIS A014233 a(9)

    // Multi-precision APR-CL & Prefiltered Miller-GRH cross-check up to 1024-bit
    const PrimeTable big_table(600'000ULL);
    const mpz_class m127 = (mpz_class(1) << 127) - 1;  // Mersenne prime 2^127 - 1
    REQUIRE(primality::is_prime_aprcl(m127));
    REQUIRE(is_prime_miller_grh_prefiltered(m127, GRHBound::LLS, big_table));
    REQUIRE(!primality::is_prime_aprcl(m127 * m127));
    REQUIRE(!is_prime_miller_grh_prefiltered(m127 * m127, GRHBound::LLS, big_table));
    REQUIRE(!is_prime_miller_grh_prefiltered(m127 * 1009, GRHBound::LLS, big_table));
    REQUIRE(!is_prime_miller_grh_prefiltered(m127 * 1013, GRHBound::LLS, big_table));

    for (unsigned int bits : {256U, 512U, 1024U}) {
        mpz_class p_big, q_big;
        mpz_nextprime(p_big.get_mpz_t(),
                      mpz_class((mpz_class(1) << (bits - 1U)) + 12345).get_mpz_t());
        mpz_nextprime(q_big.get_mpz_t(),
                      mpz_class((mpz_class(1) << (bits / 2U - 1U)) + 6789).get_mpz_t());
        const mpz_class semi_big = q_big * q_big;
        const mpz_class mult_small = p_big * 997;
        REQUIRE(primality::is_prime_aprcl(p_big));
        REQUIRE(!primality::is_prime_aprcl(semi_big));
        REQUIRE(!primality::is_prime_aprcl(mult_small));
        REQUIRE(is_prime_miller_grh_prefiltered(p_big, GRHBound::LLS, big_table));
        REQUIRE(!is_prime_miller_grh_prefiltered(semi_big, GRHBound::LLS, big_table));
        REQUIRE(!is_prime_miller_grh_prefiltered(mult_small, GRHBound::LLS, big_table));
    }

    const mpz_class arn_1024 =
        construct_arnault_sprp({2, 3, 5, 7, 11, 13, 17, 19, 23, 29}, 340U);
    REQUIRE(!primality::is_prime_aprcl(arn_1024));
    REQUIRE(!is_prime_miller_grh_prefiltered(arn_1024, GRHBound::LLS, big_table));

    std::cout << "PASSED\n";
}

}  // namespace

int main() {
    const auto t0 = std::chrono::steady_clock::now();

    std::cout << "=== Phase 3 Primality Verification Suite (GMP " << gmp_version
              << ") ===\n";

    test_montgomery64_and_gmp_helpers();
    test_grh_bounds_and_prime_table();
    test_sieve();
    test_exhaustive_1e6();
    test_sinclair_divisors();
    test_64bit_boundaries_and_powers();
    test_adversarial_composites();
    test_multiprecision_128_to_1024();
    test_performance_sanity();
    test_multithreaded_concurrency();
    test_deterministic_baselines();

    const auto t1 = std::chrono::steady_clock::now();
    const double elapsed = std::chrono::duration<double>(t1 - t0).count();
    std::cout << "=== ALL TESTS PASSED in " << elapsed << " s ===\n";
    return 0;
}
