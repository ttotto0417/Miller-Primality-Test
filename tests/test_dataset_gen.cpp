#include "dataset_gen.hpp"
#include "miller_grh.hpp"
#include "miller_rabin.hpp"
#include "modular_arith.hpp"
#include "sieve.hpp"

#include <bit>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

using namespace primality;

namespace {

int g_failures = 0;

#define REQUIRE(cond)                                                          \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__              \
                      << " — condition failed: " #cond << "\n";                \
            ++g_failures;                                                      \
            return;                                                            \
        }                                                                      \
    } while (false)

#define REQUIRE_THROWS(expr, exc_type)                                         \
    do {                                                                       \
        bool caught = false;                                                   \
        try {                                                                  \
            (void)(expr);                                                      \
        } catch (const exc_type&) {                                            \
            caught = true;                                                     \
        }                                                                      \
        if (!caught) {                                                         \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__              \
                      << " — expected exception " #exc_type                    \
                         " not thrown for: " #expr                             \
                      << "\n";                                                 \
            ++g_failures;                                                      \
            return;                                                            \
        }                                                                      \
    } while (false)

bool is_fermat_pseudoprime_u64(uint64_t n) {
    if (is_prime_mr_u64_sinclair(n) || (n & 1ULL) == 0ULL || n < 9ULL) {
        return false;
    }
    const Montgomery64 mont(n);
    for (uint64_t a : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL}) {
        if (std::gcd(a, n) == 1ULL) {
            if (mont.pow(a, n - 1ULL) != 1ULL) {
                return false;
            }
        }
    }
    return true;
}

bool is_fermat_pseudoprime_mpz(const mpz_class& n) {
    mpz_class rem, exp = n - 1;
    for (unsigned long a : {2UL, 3UL, 5UL, 7UL, 11UL}) {
        if (mpz_divisible_ui_p(n.get_mpz_t(), a) == 0) {
            mpz_class base(a);
            mpz_powm(rem.get_mpz_t(), base.get_mpz_t(), exp.get_mpz_t(),
                     n.get_mpz_t());
            if (rem != 1) {
                return false;
            }
        }
    }
    return true;
}

void test_track1_query_generators() {
    std::cout << "[TEST] Track 1 sieve query generators... ";

    const SieveOfEratosthenes sieve(10'000ULL);
    const auto q_uni_1 = generate_sieve_queries_uniform(10'000ULL, 500U, 42ULL);
    const auto q_uni_2 = generate_sieve_queries_uniform(10'000ULL, 500U, 42ULL);
    REQUIRE(q_uni_1 == q_uni_2);
    REQUIRE(q_uni_1.size() == 500U);
    for (uint64_t q : q_uni_1) {
        REQUIRE(q >= 2ULL && q <= 10'000ULL);
    }

    const auto q_odd = generate_sieve_queries_odd(10'000ULL, 500U, 43ULL);
    REQUIRE(q_odd.size() == 500U);
    for (uint64_t q : q_odd) {
        REQUIRE(q >= 3ULL && q <= 10'000ULL && (q & 1ULL) == 1ULL);
    }

    const auto q_primes = generate_sieve_queries_primes(sieve, 500U, 44ULL);
    REQUIRE(q_primes.size() == 500U);
    for (uint64_t q : q_primes) {
        REQUIRE(sieve.is_prime(q));
    }

    REQUIRE(generate_sieve_queries_uniform(100ULL, 0U, 1ULL).empty());
    REQUIRE(generate_sieve_queries_odd(100ULL, 0U, 1ULL).empty());
    REQUIRE(generate_sieve_queries_primes(sieve, 0U, 1ULL).empty());

    REQUIRE_THROWS(generate_sieve_queries_uniform(1ULL, 10U, 1ULL),
                   std::invalid_argument);
    REQUIRE_THROWS(generate_sieve_queries_odd(2ULL, 10U, 1ULL),
                   std::invalid_argument);
    const SieveOfEratosthenes empty_sieve(1ULL);
    REQUIRE_THROWS(generate_sieve_queries_primes(empty_sieve, 10U, 1ULL),
                   std::invalid_argument);

    std::cout << "PASSED\n";
}

void test_64bit_dataset_generators() {
    std::cout << "[TEST] 64-bit dataset generators (32..64-bit, all 4 categories)... "
              << std::flush;

    const PrimeTable table(grh_bound_u64(std::numeric_limits<uint64_t>::max(),
                                         GRHBound::Bach));
    const std::vector<uint64_t> small_primes = segmented_primes_up_to(1000ULL);

    // Error paths & empty counts.
    REQUIRE_THROWS(generate_primes_u64(15U, 5U, 1ULL), std::invalid_argument);
    REQUIRE_THROWS(generate_primes_u64(65U, 5U, 1ULL), std::invalid_argument);
    REQUIRE(generate_primes_u64(32U, 0U, 1ULL).empty());
    REQUIRE(generate_semiprimes_u64(32U, 0U, 1ULL).empty());
    REQUIRE(generate_odd_composites_u64(32U, 0U, 1ULL).empty());
    REQUIRE(generate_carmichaels_u64(32U, 0U, 1ULL).empty());
    REQUIRE(generate_base2_sprps_u64(32U, 0U, 1ULL).empty());
    REQUIRE(generate_arnault_sprps_u64(31U, 10U, 1ULL).empty());  // < 32 bits => empty

    for (unsigned int bits : {32U, 48U, 60U, 63U, 64U}) {
        DatasetConfig64 cfg;
        cfg.bits = bits;
        cfg.num_primes = 100U;
        cfg.num_semiprimes = 100U;
        cfg.num_composites = 100U;
        cfg.num_carmichaels = (bits == 32U) ? 15U : 40U;
        cfg.num_base2_sprps = 40U;
        cfg.num_arnault_sprps = (bits >= 48U) ? 10U : 0U;
        cfg.seed = 0x12345678ULL + bits;

        const Dataset64 ds1 = generate_dataset_u64(cfg);
        const Dataset64 ds2 = generate_dataset_u64(cfg);

        // Determinism check.
        REQUIRE(ds1.primes == ds2.primes);
        REQUIRE(ds1.semiprimes == ds2.semiprimes);
        REQUIRE(ds1.composites == ds2.composites);
        REQUIRE(ds1.adversarial == ds2.adversarial);

        REQUIRE(ds1.primes.size() == cfg.num_primes);
        REQUIRE(ds1.semiprimes.size() == cfg.num_semiprimes);
        REQUIRE(ds1.composites.size() == cfg.num_composites);
        REQUIRE(ds1.adversarial.size() >= 30U);

        // Verify primes: exact bit width, distinct, prime.
        {
            std::unordered_set<uint64_t> uniq(ds1.primes.begin(), ds1.primes.end());
            REQUIRE(uniq.size() == ds1.primes.size());
            for (uint64_t p : ds1.primes) {
                REQUIRE(std::bit_width(p) == static_cast<int>(bits));
                REQUIRE(is_prime_mr_u64_sinclair(p));
                REQUIRE(is_prime_miller_grh(p, GRHBound::LLS, table));
            }
        }

        // Verify balanced semiprimes: exact bit width, distinct, composite, no small factor.
        {
            std::unordered_set<uint64_t> uniq(ds1.semiprimes.begin(),
                                              ds1.semiprimes.end());
            REQUIRE(uniq.size() == ds1.semiprimes.size());
            for (uint64_t n : ds1.semiprimes) {
                REQUIRE(std::bit_width(n) == static_cast<int>(bits));
                REQUIRE((n & 1ULL) == 1ULL);
                REQUIRE(!is_prime_mr_u64_sinclair(n));
                for (uint64_t sp : small_primes) {
                    REQUIRE(n % sp != 0ULL);
                }
            }
        }

        // Verify random odd composites.
        {
            std::unordered_set<uint64_t> uniq(ds1.composites.begin(),
                                              ds1.composites.end());
            REQUIRE(uniq.size() == ds1.composites.size());
            for (uint64_t n : ds1.composites) {
                REQUIRE(std::bit_width(n) == static_cast<int>(bits));
                REQUIRE((n & 1ULL) == 1ULL);
                REQUIRE(!is_prime_mr_u64_sinclair(n));
            }
        }

        // Verify adversarial sub-generators individually.
        const auto carms =
            generate_carmichaels_u64(bits, cfg.num_carmichaels, 1001ULL + bits);
        REQUIRE(!carms.empty());
        for (uint64_t c : carms) {
            REQUIRE(std::bit_width(c) == static_cast<int>(bits));
            REQUIRE(is_fermat_pseudoprime_u64(c));
            REQUIRE(!is_prime_miller_grh(c, GRHBound::LLS, table));
        }

        const auto sprps2 =
            generate_base2_sprps_u64(bits, cfg.num_base2_sprps, 2001ULL + bits);
        REQUIRE(sprps2.size() >= 15U);
        for (uint64_t s : sprps2) {
            REQUIRE(std::bit_width(s) == static_cast<int>(bits));
            REQUIRE(!is_prime_mr_u64_sinclair(s));
            const Montgomery64 mont(s);
            const auto [d, sv] = decompose_n_minus_1(s);
            REQUIRE(is_sprp_u64(mont, d, sv, 2ULL));
            REQUIRE(!is_prime_miller_grh(s, GRHBound::LLS, table));
        }

        if (bits >= 48U) {
            const auto arns =
                generate_arnault_sprps_u64(bits, 8U, 3001ULL + bits);
            REQUIRE(!arns.empty());
            for (uint64_t a : arns) {
                REQUIRE(std::bit_width(a) == static_cast<int>(bits));
                REQUIRE(!is_prime_mr_u64_sinclair(a));
                const Montgomery64 mont(a);
                const auto [d, sv] = decompose_n_minus_1(a);
                REQUIRE(is_sprp_u64(mont, d, sv, 2ULL));
                REQUIRE(is_sprp_u64(mont, d, sv, 3ULL));
                REQUIRE(!is_prime_miller_grh(a, GRHBound::LLS, table));
            }
        }
    }

    // Verify known OEIS A014233 & Carmichael catalog.
    const auto catalog = known_adversarial_catalog_u64();
    REQUIRE(catalog.size() >= 10U);
    const std::vector<uint64_t> first_primes = {2, 3, 5, 7, 11, 13, 17, 19, 23};
    for (const auto& entry : catalog) {
        REQUIRE(!is_prime_mr_u64_sinclair(entry.value));
        REQUIRE(!is_prime_miller_grh(entry.value, GRHBound::LLS, table));
        if (entry.fooled_prime_prefix > 0U) {
            const Montgomery64 mont(entry.value);
            const auto [d, sv] = decompose_n_minus_1(entry.value);
            for (size_t i = 0U; i < entry.fooled_prime_prefix; ++i) {
                REQUIRE(is_sprp_u64(mont, d, sv, first_primes[i]));
            }
        }
    }

    std::cout << "PASSED\n";
}

void test_mpz_dataset_generators() {
    std::cout << "[TEST] Multi-precision dataset generators (128..1024-bit)... "
              << std::flush;

    const PrimeTable table(550'000ULL);
    MpzRng rng(777ULL);

    // Error paths.
    REQUIRE_THROWS(generate_primes_mpz(63U, 5U, 1ULL), std::invalid_argument);
    REQUIRE_THROWS(generate_arnault_sprps_mpz(128U, 1U, {2ULL, 9ULL}, 1ULL),
                   std::invalid_argument);
    REQUIRE(generate_primes_mpz(128U, 0U, 1ULL).empty());
    REQUIRE(generate_chernick_carmichaels_mpz(128U, 0U, 1ULL).empty());
    REQUIRE(generate_arnault_sprps_mpz(128U, 0U, {2ULL, 3ULL}, 1ULL).empty());

    const std::vector<uint64_t> small_primes = segmented_primes_up_to(500ULL);

    for (unsigned int bits : {128U, 256U, 512U}) {
        DatasetConfigBigInt cfg;
        cfg.bits = bits;
        cfg.num_primes = 5U;
        cfg.num_semiprimes = 5U;
        cfg.num_composites = 5U;
        cfg.num_carmichaels = 3U;
        cfg.num_arnault_sprps = 3U;
        cfg.seed = 0xCAFE0000ULL + bits;

        const DatasetBigInt ds = generate_dataset_mpz(cfg);
        REQUIRE(ds.primes.size() == cfg.num_primes);
        REQUIRE(ds.semiprimes.size() == cfg.num_semiprimes);
        REQUIRE(ds.composites.size() == cfg.num_composites);
        REQUIRE(ds.adversarial.size() ==
                cfg.num_carmichaels + cfg.num_arnault_sprps);

        for (const mpz_class& p : ds.primes) {
            REQUIRE(mpz_sizeinbase(p.get_mpz_t(), 2) == bits);
            REQUIRE(is_prime_mr_probabilistic(p, 40U, rng));
            if (bits <= 256U) {
                REQUIRE(is_prime_miller_grh(p, GRHBound::LLS, table));
            }
        }

        for (const mpz_class& sp : ds.semiprimes) {
            REQUIRE(mpz_sizeinbase(sp.get_mpz_t(), 2) == bits);
            REQUIRE(!is_prime_mr_probabilistic(sp, 20U, rng));
            REQUIRE(!is_prime_miller_grh(sp, GRHBound::LLS, table));
            for (uint64_t q : small_primes) {
                REQUIRE(mpz_divisible_ui_p(sp.get_mpz_t(),
                                           static_cast<unsigned long>(q)) == 0);
            }
        }

        for (const mpz_class& c : ds.composites) {
            REQUIRE(mpz_sizeinbase(c.get_mpz_t(), 2) == bits);
            REQUIRE(mpz_odd_p(c.get_mpz_t()) != 0);
            REQUIRE(!is_prime_miller_grh(c, GRHBound::LLS, table));
        }

        // First `num_arnault_sprps` in `ds.adversarial` are Arnault SPRPs,
        // remaining `num_carmichaels` are Chernick Carmichaels; all are Carmichael!
        for (size_t i = 0U; i < ds.adversarial.size(); ++i) {
            const mpz_class& a = ds.adversarial[i];
            REQUIRE(mpz_sizeinbase(a.get_mpz_t(), 2) == bits);
            REQUIRE(is_fermat_pseudoprime_mpz(a));
            REQUIRE(!is_prime_miller_grh(a, GRHBound::LLS, table));
            REQUIRE(!is_prime_mr_probabilistic(a, 20U, rng));

            if (i < cfg.num_arnault_sprps) {
                // Arnault SPRPs must fool at least {2..17} (7 primes) at 128-bit
                // and full {2..29} (10 primes) at >=256-bit!
                const MpzSprpContext ctx(a);
                const std::vector<uint64_t> min_expected =
                    (bits >= 256U)
                        ? std::vector<uint64_t>{2, 3, 5, 7, 11, 13, 17, 19, 23, 29}
                        : std::vector<uint64_t>{2, 3, 5, 7, 11, 13, 17};
                for (uint64_t q : min_expected) {
                    REQUIRE(ctx.is_sprp_u64(q));
                }
                const MillerGRHReport rep =
                    inspect_miller_grh(a, GRHBound::LLS, table);
                REQUIRE(!rep.is_prime);
                REQUIRE(rep.bases_tested > min_expected.size());
            }
        }
    }

    // Verify 64-bit minimum boundary for multi-precision Arnault & Chernick generators.
    {
        const auto carm64 = generate_chernick_carmichaels_mpz(64U, 2U, 8801ULL);
        REQUIRE(carm64.size() == 2U);
        for (const mpz_class& c : carm64) {
            REQUIRE(mpz_sizeinbase(c.get_mpz_t(), 2) == 64U);
            REQUIRE(is_fermat_pseudoprime_mpz(c));
            REQUIRE(!is_prime_miller_grh(c, GRHBound::LLS, table));
        }

        const auto arn64 = generate_arnault_sprps_mpz(
            64U, 1U, {2, 3, 5, 7, 11}, 8802ULL);
        REQUIRE(arn64.size() == 1U);
        REQUIRE(mpz_sizeinbase(arn64[0].get_mpz_t(), 2) == 64U);
        const MpzSprpContext ctx64(arn64[0]);
        REQUIRE(ctx64.is_sprp_u64(2ULL));
        REQUIRE(ctx64.is_sprp_u64(3ULL));
        REQUIRE(!is_prime_miller_grh(arn64[0], GRHBound::LLS, table));
    }

    // Also verify 1024-bit generation (1 of each adversarial + primes/semiprimes/composites).
    {
        const auto p1024 = generate_primes_mpz(1024U, 2U, 9001ULL);
        const auto sp1024 = generate_semiprimes_mpz(1024U, 2U, 9002ULL);
        const auto c1024 = generate_odd_composites_mpz(1024U, 2U, 9003ULL);
        const auto carm1024 = generate_chernick_carmichaels_mpz(1024U, 1U, 9004ULL);
        const auto arn1024 = generate_arnault_sprps_mpz(
            1024U, 1U, {2, 3, 5, 7, 11, 13, 17, 19, 23, 29}, 9005ULL);

        REQUIRE(p1024.size() == 2U &&
                mpz_sizeinbase(p1024[0].get_mpz_t(), 2) == 1024U);
        REQUIRE(sp1024.size() == 2U &&
                mpz_sizeinbase(sp1024[0].get_mpz_t(), 2) == 1024U);
        REQUIRE(c1024.size() == 2U &&
                mpz_sizeinbase(c1024[0].get_mpz_t(), 2) == 1024U);
        REQUIRE(carm1024.size() == 1U &&
                mpz_sizeinbase(carm1024[0].get_mpz_t(), 2) == 1024U);
        REQUIRE(is_fermat_pseudoprime_mpz(carm1024[0]));
        REQUIRE(!is_prime_miller_grh(carm1024[0], GRHBound::LLS, table));

        REQUIRE(arn1024.size() == 1U &&
                mpz_sizeinbase(arn1024[0].get_mpz_t(), 2) == 1024U);
        const MpzSprpContext ctx(arn1024[0]);
        for (uint64_t q : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL,
                           23ULL, 29ULL}) {
            REQUIRE(ctx.is_sprp_u64(q));
        }
        REQUIRE(!is_prime_miller_grh(arn1024[0], GRHBound::LLS, table));
    }

    std::cout << "PASSED\n";
}

}  // namespace

int main() {
    const auto t0 = std::chrono::steady_clock::now();
    std::cout << "=== Dataset Generator Unit Test Suite (GMP " << gmp_version
              << ") ===\n";

    test_track1_query_generators();
    test_64bit_dataset_generators();
    test_mpz_dataset_generators();

    const auto t1 = std::chrono::steady_clock::now();
    const double secs = std::chrono::duration<double>(t1 - t0).count();

    if (g_failures == 0) {
        std::cout << "=== ALL DATASET TESTS PASSED in " << secs << " s ===\n";
        return 0;
    }
    std::cerr << "=== FAILED with " << g_failures << " failure(s) ===\n";
    return 1;
}
