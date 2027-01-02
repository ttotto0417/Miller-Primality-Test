#pragma once

#include "modular_arith.hpp"

#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <gmpxx.h>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <vector>

extern "C" {
#include "mpz_aprcl.h"
}

namespace primality {

static_assert(GMP_NUMB_BITS == 64,
              "deterministic_baselines.hpp assumes 64-bit GMP limbs");

// ============================================================================
// 1. O(sqrt(n)) Deterministic Trial Division Baseline (6k +/- 1 Wheel)
// ============================================================================

/// Unconditional deterministic primality test via `6k +/- 1` trial division.
/// Uses `u128` for `d * d <= n` so `d` never wraps around near `UINT64_MAX`.
[[nodiscard]] constexpr bool is_prime_trial_division_u64(uint64_t n) noexcept {
    if (n < 2ULL) {
        return false;
    }
    if (n == 2ULL || n == 3ULL) {
        return true;
    }
    if ((n % 2ULL) == 0ULL || (n % 3ULL) == 0ULL) {
        return false;
    }
    for (uint64_t d = 5ULL; static_cast<u128>(d) * d <= n; d += 6ULL) {
        if ((n % d) == 0ULL || (n % (d + 2ULL)) == 0ULL) {
            return false;
        }
    }
    return true;
}

// ============================================================================
// 2. Agrawal-Kayal-Saxena (AKS 2004) Unconditional Deterministic Test
// ============================================================================

/// Parameters selected in Step 2 & Step 5 of AKS (2004):
///   - `r`: smallest modulus with `gcd(n, r) == 1` and `ord_r(n) > (log2 n)^2`
///   - `phi_r`: Euler's totient `phi(r)`
///   - `l_max`: polynomial congruence bound `floor(sqrt(phi(r)) * log2(n))`
struct AksParams {
    uint64_t r = 0ULL;
    uint64_t phi_r = 0ULL;
    uint64_t l_max = 0ULL;
};

namespace detail {

/// LLP64-safe conversion from `uint64_t` to `mpz_class` (`unsigned long` is 32-bit on Windows).
[[nodiscard]] inline mpz_class aks_u64_to_mpz(uint64_t v) {
    mpz_class out;
    if (v != 0ULL) {
        mpz_import(out.get_mpz_t(), 1, 1, sizeof(uint64_t), 0, 0, &v);
    }
    return out;
}

/// LLP64-safe remainder `n mod m` for `n >= 0` and `m > 0`.
[[nodiscard]] inline uint64_t aks_mod_mpz_u64(const mpz_class& n, uint64_t m) {
    assert(m > 0ULL);
    if (m <= static_cast<uint64_t>(std::numeric_limits<unsigned long>::max())) {
        return static_cast<uint64_t>(
            mpz_fdiv_ui(n.get_mpz_t(), static_cast<unsigned long>(m)));
    }
    const mpz_class mod_mpz = aks_u64_to_mpz(m);
    mpz_class rem;
    mpz_fdiv_r(rem.get_mpz_t(), n.get_mpz_t(), mod_mpz.get_mpz_t());
    if (mpz_sgn(rem.get_mpz_t()) == 0) {
        return 0ULL;
    }
    return static_cast<uint64_t>(mpz_getlimbn(rem.get_mpz_t(), 0));
}

/// LLP64-safe three-way comparison between `mpz_class n` and `uint64_t v`.
[[nodiscard]] inline int aks_cmp_mpz_u64(const mpz_class& n,
                                         uint64_t v) noexcept {
    const int sgn = mpz_sgn(n.get_mpz_t());
    if (sgn < 0) {
        return -1;
    }
    if (sgn == 0) {
        return (v == 0ULL) ? 0 : -1;
    }
    const size_t limbs = mpz_size(n.get_mpz_t());
    if (limbs > 1U) {
        return 1;
    }
    const uint64_t limb0 =
        static_cast<uint64_t>(mpz_getlimbn(n.get_mpz_t(), 0));
    return (limb0 < v) ? -1 : ((limb0 > v) ? 1 : 0);
}

/// Exact integer square root `floor(sqrt(x))` for `u128`.
[[nodiscard]] constexpr uint64_t aks_isqrt_u128(u128 x) noexcept {
    if (x == 0U) {
        return 0ULL;
    }
    u128 r = static_cast<u128>(1ULL)
             << ((127U - static_cast<unsigned>(
                             x >> 64 ? std::countl_zero(static_cast<uint64_t>(x >> 64))
                                     : (64 + std::countl_zero(static_cast<uint64_t>(x))))) /
                 2U +
                 1U);
    while (true) {
        const u128 next = (r + x / r) >> 1;
        if (next >= r) {
            return static_cast<uint64_t>(r);
        }
        r = next;
    }
}

/// Overflow-free `log2(n)` in 80-bit `long double` from the top 64 significant bits of `n > 0`.
[[nodiscard]] inline long double aks_log2_mpz_ld(const mpz_class& n) noexcept {
    assert(mpz_sgn(n.get_mpz_t()) > 0);
    const size_t sz = mpz_size(n.get_mpz_t());
    const uint64_t hi =
        static_cast<uint64_t>(mpz_getlimbn(n.get_mpz_t(), sz - 1U));
    if (sz == 1U) {
        return std::log2(static_cast<long double>(hi));
    }
    const int lead = std::countl_zero(hi);
    const uint64_t lo =
        static_cast<uint64_t>(mpz_getlimbn(n.get_mpz_t(), sz - 2U));
    const uint64_t mant64 =
        (lead == 0) ? hi : ((hi << lead) | (lo >> (64 - lead)));
    const long double exp_offset = static_cast<long double>(
        (sz - 1U) * 64U - static_cast<size_t>(lead));
    return exp_offset + std::log2(static_cast<long double>(mant64));
}

/// Certified upper bound `log2_hi >= log2(n)` derived from `ln_mpz_interval(n)`.
/// Avoids 53-bit `long double` precision loss when computing conservative AKS bounds.
[[nodiscard]] inline long double aks_log2_upper_mpz_ld(const mpz_class& n) {
    constexpr long double kEps = std::numeric_limits<long double>::epsilon();
    constexpr long double kLn2Lo =
        std::numbers::ln2_v<long double> * (1.0L - 4.0L * kEps);
    const long double ln_hi = ln_mpz_interval(n).hi;
    return std::nextafter(ln_hi / kLn2Lo,
                          std::numeric_limits<long double>::infinity());
}

/// Euler's totient `phi(r)` via `O(sqrt(r))` factorization.
[[nodiscard]] constexpr uint64_t aks_euler_totient_u64(uint64_t r) noexcept {
    if (r <= 1ULL) {
        return r;
    }
    uint64_t result = r;
    uint64_t tmp = r;
    if ((tmp % 2ULL) == 0ULL) {
        result -= result / 2ULL;
        while ((tmp % 2ULL) == 0ULL) {
            tmp /= 2ULL;
        }
    }
    for (uint64_t p = 3ULL; static_cast<u128>(p) * p <= tmp; p += 2ULL) {
        if ((tmp % p) == 0ULL) {
            result -= result / p;
            while ((tmp % p) == 0ULL) {
                tmp /= p;
            }
        }
    }
    if (tmp > 1ULL) {
        result -= result / tmp;
    }
    return result;
}

/// In-place symmetric squaring `poly <- poly^2 mod (X^r - 1, n)` using pre-allocated `acc`.
inline void aks_poly_square_mod(std::vector<mpz_class>& poly,
                                std::vector<mpz_class>& acc,
                                mpz_class& two_pi, const mpz_class& n,
                                size_t r) {
    for (size_t k = 0U; k < r; ++k) {
        mpz_set_ui(acc[k].get_mpz_t(), 0UL);
    }
    for (size_t i = 0U; i < r; ++i) {
        if (mpz_sgn(poly[i].get_mpz_t()) == 0) {
            continue;
        }
        const size_t idx_diag = (i + i >= r) ? (i + i - r) : (i + i);
        mpz_addmul(acc[idx_diag].get_mpz_t(), poly[i].get_mpz_t(),
                   poly[i].get_mpz_t());
        if (i + 1U < r) {
            mpz_mul_2exp(two_pi.get_mpz_t(), poly[i].get_mpz_t(), 1U);
            size_t idx = idx_diag;
            for (size_t j = i + 1U; j < r; ++j) {
                if (++idx == r) {
                    idx = 0U;
                }
                if (mpz_sgn(poly[j].get_mpz_t()) != 0) {
                    mpz_addmul(acc[idx].get_mpz_t(), two_pi.get_mpz_t(),
                               poly[j].get_mpz_t());
                }
            }
        }
    }
    for (size_t k = 0U; k < r; ++k) {
        mpz_mod(poly[k].get_mpz_t(), acc[k].get_mpz_t(), n.get_mpz_t());
    }
}

/// In-place linear multiplication `poly <- poly * (X + a_mod) mod (X^r - 1, n)` in `O(r)`.
inline void aks_poly_mul_linear_mod(std::vector<mpz_class>& poly,
                                    mpz_class& saved_last,
                                    const mpz_class& a_mod,
                                    const mpz_class& n, size_t r) {
    if (r == 1U) {
        mpz_add_ui(saved_last.get_mpz_t(), a_mod.get_mpz_t(), 1UL);
        mpz_mul(poly[0].get_mpz_t(), poly[0].get_mpz_t(),
                saved_last.get_mpz_t());
        mpz_mod(poly[0].get_mpz_t(), poly[0].get_mpz_t(), n.get_mpz_t());
        return;
    }
    saved_last = poly[r - 1U];
    for (size_t k = r - 1U; k >= 1U; --k) {
        mpz_mul(poly[k].get_mpz_t(), poly[k].get_mpz_t(), a_mod.get_mpz_t());
        mpz_add(poly[k].get_mpz_t(), poly[k].get_mpz_t(),
                poly[k - 1U].get_mpz_t());
        mpz_mod(poly[k].get_mpz_t(), poly[k].get_mpz_t(), n.get_mpz_t());
    }
    mpz_mul(poly[0].get_mpz_t(), poly[0].get_mpz_t(), a_mod.get_mpz_t());
    mpz_add(poly[0].get_mpz_t(), poly[0].get_mpz_t(), saved_last.get_mpz_t());
    mpz_mod(poly[0].get_mpz_t(), poly[0].get_mpz_t(), n.get_mpz_t());
}

}  // namespace detail

/// Finds the smallest modulus `r` with `gcd(n, r) == 1` and `ord_r(n) > (log2 n)^2`,
/// along with `phi(r)` and `l_max = floor(sqrt(phi(r)) * log2(n))` (AKS 2004 Step 2).
[[nodiscard]] inline AksParams aks_find_r(const mpz_class& n) {
    if (n < 2) {
        return AksParams{};
    }

    const bool is_pow2 = (mpz_popcount(n.get_mpz_t()) == 1U);
    const uint64_t exact_exp =
        is_pow2 ? static_cast<uint64_t>(mpz_sizeinbase(n.get_mpz_t(), 2) - 1U)
                : 0ULL;
    constexpr long double kInf = std::numeric_limits<long double>::infinity();
    const long double lg2_hi =
        is_pow2 ? static_cast<long double>(exact_exp)
                : detail::aks_log2_upper_mpz_ld(n);

    // `ord_r(n) > (log2 n)^2` iff `n^k != 1 (mod r)` for all `1 <= k <= max_k`.
    // When `n` is not a power of 2, `(log2 n)^2` is transcendental by Gelfond-Schneider;
    // outward upward rounding via `ln_mpz_interval` prevents 53-bit `long double` underestimation.
    const uint64_t max_k =
        is_pow2 ? (exact_exp * exact_exp)
                : static_cast<uint64_t>(
                      std::floor(std::nextafter(lg2_hi * lg2_hi, kInf)));

    // Since `ord_r(n) <= phi(r) <= r - 1`, any `r <= max_k + 1` cannot satisfy `ord_r(n) > max_k`.
    for (uint64_t r = max_k + 2ULL;; ++r) {
        const uint64_t rem = detail::aks_mod_mpz_u64(n, r);
        if (std::gcd(rem, r) != 1ULL) {
            continue;
        }
        bool order_exceeds = true;
        uint64_t cur = rem;  // `n^1 mod r`
        for (uint64_t k = 1ULL; k <= max_k; ++k) {
            if (cur == 1ULL) {
                order_exceeds = false;
                break;
            }
            if (k < max_k) {
                cur = mul_mod_u64(cur, rem, r);
            }
        }
        if (order_exceeds) {
            const uint64_t phi_r = detail::aks_euler_totient_u64(r);
            const long double phi_hi =
                std::nextafter(static_cast<long double>(phi_r), kInf);
            const long double sqrt_phi_hi =
                std::nextafter(std::sqrt(phi_hi), kInf);
            const uint64_t l_max =
                is_pow2
                    ? detail::aks_isqrt_u128(static_cast<u128>(phi_r) *
                                             exact_exp * exact_exp)
                    : static_cast<uint64_t>(
                          std::floor(std::nextafter(sqrt_phi_hi * lg2_hi, kInf)));
            return AksParams{r, phi_r, l_max};
        }
    }
}

/// Evaluates one AKS polynomial round: tests `(X + a)^n == X^n + a` in `(Z/nZ)[X]/(X^r - 1)`
/// using a `std::vector<mpz_class>` coefficient representation across all bit-widths
/// (benefiting from GMP's single-limb `mpn_addmul_1` fast path when `n < 2^64` and transitioning
/// to multi-limb arithmetic when `n >= 2^64`).
[[nodiscard]] inline bool aks_check_poly_round(const mpz_class& n, uint64_t r,
                                               uint64_t a) {
    if (n < 2 || r == 0ULL) {
        return false;
    }
    const size_t deg = static_cast<size_t>(r);
    mpz_class a_mod = detail::aks_u64_to_mpz(a);
    mpz_mod(a_mod.get_mpz_t(), a_mod.get_mpz_t(), n.get_mpz_t());

    std::vector<mpz_class> poly(deg, mpz_class(0));
    std::vector<mpz_class> acc(deg, mpz_class(0));
    mpz_class scratch;

    // Initialize `poly(X) = (X + a) mod (X^r - 1, n)` for the leading MSB of `n`.
    if (deg == 1U) {
        mpz_add_ui(poly[0].get_mpz_t(), a_mod.get_mpz_t(), 1UL);
        mpz_mod(poly[0].get_mpz_t(), poly[0].get_mpz_t(), n.get_mpz_t());
    } else {
        poly[0] = a_mod;
        poly[1] = 1;
    }

    const size_t num_bits = mpz_sizeinbase(n.get_mpz_t(), 2);
    for (size_t bit = num_bits - 1U; bit-- > 0U;) {
        detail::aks_poly_square_mod(poly, acc, scratch, n, deg);
        if (mpz_tstbit(n.get_mpz_t(), static_cast<mp_bitcnt_t>(bit)) != 0) {
            detail::aks_poly_mul_linear_mod(poly, scratch, a_mod, n, deg);
        }
    }

    // Compare against canonical `X^(n mod r) + a mod (X^r - 1, n)`.
    const size_t target_deg =
        static_cast<size_t>(detail::aks_mod_mpz_u64(n, r));
    if (target_deg == 0U) {
        mpz_add_ui(scratch.get_mpz_t(), a_mod.get_mpz_t(), 1UL);
        mpz_mod(scratch.get_mpz_t(), scratch.get_mpz_t(), n.get_mpz_t());
        if (poly[0] != scratch) {
            return false;
        }
        for (size_t k = 1U; k < deg; ++k) {
            if (mpz_sgn(poly[k].get_mpz_t()) != 0) {
                return false;
            }
        }
        return true;
    }

    if (poly[0] != a_mod || poly[target_deg] != 1) {
        return false;
    }
    for (size_t k = 1U; k < deg; ++k) {
        if (k != target_deg && mpz_sgn(poly[k].get_mpz_t()) != 0) {
            return false;
        }
    }
    return true;
}

/// Complete 6-step Agrawal-Kayal-Saxena (AKS 2004) unconditional deterministic primality test.
[[nodiscard]] inline bool is_prime_aks(const mpz_class& n) {
    if (n < 2) {
        return false;
    }
    // Step 1: Reject perfect powers `n = a^b` (`a >= 2, b >= 2`).
    if (mpz_perfect_power_p(n.get_mpz_t()) != 0) {
        return false;
    }
    // Step 2: Find smallest `r` such that `ord_r(n) > (log2 n)^2`.
    const AksParams params = aks_find_r(n);

    // Step 3: Check `1 < gcd(a, n) < n` for all `2 <= a <= r`.
    for (uint64_t a = 2ULL; a <= params.r; ++a) {
        const uint64_t g = std::gcd(detail::aks_mod_mpz_u64(n, a), a);
        if (g > 1ULL && detail::aks_cmp_mpz_u64(n, g) > 0) {
            return false;
        }
    }
    // Step 4: If `n <= r`, `n` is prime.
    if (detail::aks_cmp_mpz_u64(n, params.r) <= 0) {
        return true;
    }
    // Step 5: Verify `(X + a)^n == X^n + a (mod X^r - 1, n)` for `a = 1 .. l_max`.
    for (uint64_t a = 1ULL; a <= params.l_max; ++a) {
        if (!aks_check_poly_round(n, params.r, a)) {
            return false;
        }
    }
    // Step 6: Output PRIME.
    return true;
}

// ============================================================================
// 3. Adleman-Pomerance-Rumely -- Cohen-Lenstra (APR-CL) Unconditional Prover
// ============================================================================

/// Unconditional deterministic primality proof via cyclotomic-field Jacobi sums
/// (Adleman-Pomerance-Rumely 1983; Cohen-Lenstra 1984/1987, implemented in C/GMP
/// by David Cleaver's `mpz_aprcl` v1.2, dynamically linked under LGPLv3).
///
/// Asymptotic bit complexity: `(ln n)^{O(ln ln ln n)}` (effectively quasi-polynomial
/// with small practical exponent across `24..16,384` bits).
///
/// Guarantees:
///   - Unconditionally proves primality (`APRTCLE_PRIME`) or compositeness (`APRTCLE_COMPOSITE`)
///     up to the precomputed table bound `S^2 ≈ 5.58 * 10^{6021}` (~6,022 decimal digits;
///     `floor(log10(S^2)) + 1 = 6022`, 20,003.8 bits; upstream also enforces an outer
///     7,000-digit BPSW fallback guard) with zero probabilistic fallback.
///   - Throws `std::domain_error` if `mpz_aprcl` ever returns `APRTCLE_PRP` or `APRTCLE_ERROR`
///     above its precomputed Jacobi-sum table limit, so a probable-prime verdict is never
///     silently reported as an unconditional proof.
///   - Note: Upstream `mpz_aprcl` uses file-scope static GMP workspace variables and is
///     therefore intended for single-threaded invocation.
[[nodiscard]] inline bool is_prime_aprcl(const mpz_class& n) {
    if (n < 2) {
        return false;
    }
    mpz_class tmp(n);
    const int verdict = ::mpz_aprcl(tmp.get_mpz_t());
    if (verdict == APRTCLE_PRIME) {
        return true;
    }
    if (verdict == APRTCLE_COMPOSITE) {
        return false;
    }
    throw std::domain_error(
        "is_prime_aprcl: input exceeds unconditional APR-CL proof table");
}

/// LLP64-safe `uint64_t` convenience overload for `is_prime_aprcl`.
[[nodiscard]] inline bool is_prime_aprcl_u64(uint64_t n) {
    if (n < 2ULL) {
        return false;
    }
    return is_prime_aprcl(detail::aks_u64_to_mpz(n));
}

}  // namespace primality
