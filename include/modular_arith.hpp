#pragma once

#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <gmpxx.h>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <type_traits>

namespace primality {

#if !defined(__SIZEOF_INT128__)
#error "unsigned __int128 is required; please compile with a 64-bit GCC or Clang toolchain."
#endif

/// 128-bit unsigned integer type (GCC/Clang extension; `__extension__` keeps `-Wpedantic` clean).
__extension__ using u128 = unsigned __int128;
static_assert(GMP_NUMB_BITS == 64, "64-bit GMP limb (GMP_NUMB_BITS == 64) is required.");

// ============================================================================
// 64-bit Reference Modular Arithmetic & Overflow-Free Montgomery Multiplication
// ============================================================================

/// Exact 64-bit modular multiplication: `(a * b) mod mod` via a 128-bit product.
/// Since `(2^64 - 1)^2 < 2^128`, the product `a * b` never overflows `u128`.
/// Primarily serves as a ground-truth reference oracle and fallback for even moduli.
[[nodiscard]] constexpr uint64_t mul_mod_u64(uint64_t a, uint64_t b,
                                             uint64_t mod) noexcept {
    assert(mod > 0ULL);
    return static_cast<uint64_t>((static_cast<u128>(a) * b) % mod);
}

/// Direct binary modular exponentiation (`base^exp mod mod`) using `u128` division.
/// Works for every modulus `mod >= 1` (even or odd); serves as a ground-truth
/// reference oracle for verifying `Montgomery64` and quantifying REDC speedup.
[[nodiscard]] constexpr uint64_t pow_mod_u64_direct(uint64_t base, uint64_t exp,
                                                    uint64_t mod) noexcept {
    assert(mod > 0ULL);
    if (mod == 1ULL) {
        return 0ULL;
    }
    uint64_t result = 1ULL;
    uint64_t cur = base % mod;
    while (exp > 0ULL) {
        if (exp & 1ULL) {
            result = mul_mod_u64(result, cur, mod);
        }
        cur = mul_mod_u64(cur, cur, mod);
        exp >>= 1;
    }
    return result;
}

/// Montgomery arithmetic context for an odd 64-bit modulus `n` in `[3, 2^64 - 1]`.
///
/// Algebraic Principle (Montgomery, 1985):
///   Choose the hardware word radix `R = 2^64`. Because `n` is odd, `gcd(R, n) = 1`,
///   so `R` is a unit in the ring `Z/nZ`. Map every residue `x` in `Z/nZ` to its
///   Montgomery representative:
///       x_bar := (x * R) mod n   in [0, n - 1].
///   Ring addition and subtraction are preserved (`(x +- y)_bar = (x_bar +- y_bar) mod n`),
///   while modular multiplication becomes Montgomery reduction (`REDC`):
///       REDC(a_bar * b_bar) = (a_bar * b_bar * R^{-1}) mod n
///                           = (a * b * R) mod n = (a * b)_bar.
///   This replaces slow 128-bit hardware divisions inside exponentiation loops with
///   two fast 64x64->128 integer multiplications plus bit shifts.
///
/// Why Subtraction-REDC (Overflow-Free for ALL Odd `n < 2^64`, Including `n >= 2^63`):
///   Textbook addition-REDC computes `(t + m * n) / R`. When `n >= 2^63` (the top half
///   of `uint64_t`), `t < n^2 < 2^128` and `m * n < R * n < 2^128` can sum to nearly
///   `2^129`, overflowing `u128` unless extra carry-tracking branches are added.
///
///   Instead, we precompute `n_inv := n^{-1} mod R` (positive inverse, `n * n_inv == 1 mod 2^64`)
///   and evaluate subtraction-REDC on any `0 <= t < n * R`:
///     1. Split `t = t_hi * R + t_lo` with `0 <= t_lo < R` and `0 <= t_hi < n`.
///     2. Set `m := (t_lo * n_inv) mod R`. Then `(m * n) mod R == t_lo`. Because both
///        `t_lo` and `(m * n) mod R` lie in `[0, R - 1]`, the low 64 bits of `m * n`
///        equal `t_lo` identically (zero borrow from the low word!):
///            m * n = q * R + t_lo,   where q := floor((m * n) / R).
///     3. Since `0 <= m <= R - 1`, we have `0 <= m * n <= (R - 1) * n < n * R`,
///        hence `0 <= q <= n - 1`.
///     4. Subtracting gives an exact multiple of `R`:
///            (t - m * n) / R = t_hi - q  ===  t * R^{-1} (mod n),
///        with `-(n - 1) <= t_hi - q <= n - 1`.
///     5. If `t_hi >= q`, `t_hi - q` is already in `[0, n - 1]`.
///        If `t_hi < q`, unsigned 64-bit subtraction `diff = t_hi - q` yields
///        `2^64 + t_hi - q`, and `diff + n` wraps modulo `2^64` cleanly back to
///        `t_hi - q + n` in `[1, n - 1]` (compiles to branchless `sub + add + cmovb`).
struct Montgomery64 {
    uint64_t n;        ///< Odd modulus `n` in `[3, 2^64 - 1]`.
    uint64_t n_inv;    ///< Multiplicative inverse `n^{-1} mod 2^64` (`n * n_inv == 1`).
    uint64_t r1;       ///< `R mod n = 2^64 mod n` (Montgomery form of multiplicative identity `+1`).
    uint64_t r2;       ///< `R^2 mod n = 2^128 mod n` (converts standard residue -> Montgomery form).
    uint64_t neg_one;  ///< `(-1) * R mod n = n - r1` (Montgomery form of `-1`, i.e., `n - 1`).

    /// Precomputes Montgomery constants for an odd modulus `mod >= 3`.
    constexpr explicit Montgomery64(uint64_t mod) noexcept
        : n(mod), n_inv(compute_inv_mod_2p64(mod)), r1(compute_r1(mod)),
          r2(compute_r2(mod, r1)), neg_one(mod - r1) {}

    /// Computes `n^{-1} mod 2^64` via 2-adic Hensel lifting (Newton-Raphson in `Z / 2^64 Z`).
    ///
    /// Proof of 5-Step Convergence:
    ///   - Base case: Every odd integer `n = 2k + 1` satisfies `n^2 = 4k(k + 1) + 1 === 1 (mod 8)`
    ///     because `k(k + 1)` is even. Thus `inv_0 = n` is already accurate to `3` bits (`mod 2^3`).
    ///   - Quadratic step: If `n * x === 1 (mod 2^m)`, write `n * x = 1 + c * 2^m`. Then
    ///         n * x * (2 - n * x) = 1 - (1 - n * x)^2 = 1 - c^2 * 2^{2m} === 1 (mod 2^{2m}),
    ///     doubling 2-adic precision every iteration: `3 -> 6 -> 12 -> 24 -> 48 -> 96 >= 64` bits.
    [[nodiscard]] static constexpr uint64_t
    compute_inv_mod_2p64(uint64_t mod) noexcept {
        assert((mod & 1ULL) == 1ULL && mod >= 3ULL);
        uint64_t inv = mod;  // Accurate modulo 2^3 = 8.
        for (int i = 0; i < 5; ++i) {
            inv *= 2ULL - mod * inv;
        }
        return inv;
    }

    /// Computes `R mod n = 2^64 mod n` using a single 64-bit remainder:
    ///   Write `2^64 = q * mod + r` with `0 <= r < mod` (`q >= 1` since `mod < 2^64`).
    ///   In `uint64_t` arithmetic, `0ULL - mod` equals `2^64 - mod = (q - 1) * mod + r`,
    ///   whose remainder modulo `mod` is identically `r = 2^64 mod mod` (strictly in `[1, mod - 1]`).
    [[nodiscard]] static constexpr uint64_t compute_r1(uint64_t mod) noexcept {
        assert(mod >= 2ULL);
        return (0ULL - mod) % mod;
    }

    /// Computes `R^2 mod n = (r1 * r1) mod n` without calling libgcc's software `__umodti3`.
    ///
    /// Hardware `divq` Safety Proof:
    ///   Since `0 < r1 < mod < 2^64`, the 128-bit square `prod = r1^2` satisfies
    ///   `prod < mod * (mod - 1) < mod * 2^64`, so its high 64-bit limb `hi = prod >> 64`
    ///   is strictly less than `mod`. Thus x86-64 `divq` (`(hi:lo) / mod`) can never
    ///   trigger `#DE` quotient overflow and executes in a single hardware instruction.
    ///   Uses `{att|intel}` dialect alternatives so both default AT&T and `-masm=intel`
    ///   builds assemble cleanly without suffix warnings. During `constexpr` evaluation,
    ///   on non-x86_64 targets, or when `PRIMALITY_FORCE_PORTABLE_FALLBACK` is defined,
    ///   falls back cleanly to portable `u128 % mod`.
    [[nodiscard]] static constexpr uint64_t compute_r2(uint64_t mod,
                                                       uint64_t r1_val) noexcept {
        assert(mod >= 2ULL && r1_val < mod);
        const u128 prod = static_cast<u128>(r1_val) * r1_val;
#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__)) &&        \
    !defined(PRIMALITY_FORCE_PORTABLE_FALLBACK)
        if (!std::is_constant_evaluated()) {
            uint64_t lo = static_cast<uint64_t>(prod);
            uint64_t hi = static_cast<uint64_t>(prod >> 64);
            __asm__("{divq %[d]|div %[d]}"
                    : "+a"(lo), "+d"(hi)
                    : [d] "r"(mod)
                    : "cc");
            return hi;  // x86-64 `div` places the remainder in RDX (`hi`).
        }
#endif
        return static_cast<uint64_t>(prod % mod);
    }

    /// Subtraction-REDC: maps any `0 <= t < n * 2^64` to `(t * R^{-1}) mod n` in `[0, n - 1]`.
    [[nodiscard]] constexpr uint64_t reduce(u128 t) const noexcept {
        const uint64_t t_lo = static_cast<uint64_t>(t);
        const uint64_t t_hi = static_cast<uint64_t>(t >> 64);
        assert(t_hi < n);

        // Choose m = (t_lo * n_inv) mod 2^64 so low64(m * n) == t_lo identically.
        const uint64_t m = t_lo * n_inv;
        const uint64_t q = static_cast<uint64_t>((static_cast<u128>(m) * n) >> 64);

        // Unsigned diff = (t_hi - q) mod 2^64; adding n when t_hi < q restores [1, n - 1].
        const uint64_t diff = t_hi - q;
        return (t_hi < q) ? (diff + n) : diff;
    }

    /// Montgomery multiplication: `(a_mont * b_mont * R^{-1}) mod n`.
    /// Precondition: `a_mont, b_mont in [0, n - 1]` (guarantees `product < n^2 < n * R`).
    [[nodiscard]] constexpr uint64_t mul(uint64_t a_mont,
                                         uint64_t b_mont) const noexcept {
        assert(a_mont < n && b_mont < n);
        return reduce(static_cast<u128>(a_mont) * b_mont);
    }

    /// Montgomery squaring: `(a_mont^2 * R^{-1}) mod n`.
    [[nodiscard]] constexpr uint64_t sqr(uint64_t a_mont) const noexcept {
        assert(a_mont < n);
        return reduce(static_cast<u128>(a_mont) * a_mont);
    }

    /// Converts a pre-reduced residue `x in [0, n - 1]` into Montgomery form:
    ///   `REDC(x * (R^2 mod n)) = x * R^2 * R^{-1} mod n = (x * R) mod n`.
    [[nodiscard]] constexpr uint64_t to_mont_reduced(uint64_t x) const noexcept {
        assert(x < n);
        return mul(x, r2);
    }

    /// Converts an arbitrary `uint64_t` `x` into Montgomery form `((x mod n) * R) mod n`.
    [[nodiscard]] constexpr uint64_t to_mont(uint64_t x) const noexcept {
        return mul(x >= n ? (x % n) : x, r2);
    }

    /// Converts from Montgomery form back to canonical standard residue in `[0, n - 1]`:
    ///   `REDC(x_mont) = (x * R) * R^{-1} mod n = x mod n`.
    [[nodiscard]] constexpr uint64_t from_mont(uint64_t x_mont) const noexcept {
        assert(x_mont < n);
        return reduce(static_cast<u128>(x_mont));
    }

    /// Optimized right-to-left binary exponentiation inside the Montgomery domain.
    ///
    /// Saves 2 Montgomery multiplications per call compared to naive `result = 1` loops:
    ///   1. Squares `cur` across any trailing zero bits of `exp`, then initializes
    ///      `result = cur` directly on the lowest set bit (avoiding `mul(r1, cur)`).
    ///   2. Squares `cur` BEFORE testing each remaining bit of `exp >> 1`, avoiding
    ///      the dead trailing `sqr(cur)` after the most-significant bit is consumed.
    [[nodiscard]] constexpr uint64_t pow_mont(uint64_t base_mont,
                                              uint64_t exp) const noexcept {
        assert(base_mont < n);
        if (exp == 0ULL) {
            return r1;  // Multiplicative identity 1 in Montgomery form.
        }
        uint64_t cur = base_mont;
        while ((exp & 1ULL) == 0ULL) {
            cur = sqr(cur);
            exp >>= 1;
        }
        uint64_t result = cur;
        exp >>= 1;
        while (exp > 0ULL) {
            cur = sqr(cur);
            if (exp & 1ULL) {
                result = mul(result, cur);
            }
            exp >>= 1;
        }
        return result;
    }

    /// Standard modular exponentiation (`base^exp mod n`) accelerated by `Montgomery64`.
    [[nodiscard]] constexpr uint64_t pow(uint64_t base,
                                         uint64_t exp) const noexcept {
        return from_mont(pow_mont(to_mont(base), exp));
    }

    /// Montgomery representative of `+1` (`R mod n`).
    [[nodiscard]] constexpr uint64_t one() const noexcept { return r1; }

    /// Montgomery representative of `-1` (`(n - 1) * R mod n = n - r1`).
    [[nodiscard]] constexpr uint64_t minus_one() const noexcept { return neg_one; }
};

// ============================================================================
// Shared 64-bit Strong Probable Prime (SPRP) Kernel
// ============================================================================

/// Unique 2-adic factorization `n - 1 = 2^s * d` with `d` odd and `s = v_2(n - 1) >= 1`.
struct TwoAdicDecomp64 {
    uint64_t d;      ///< Odd part `(n - 1) / 2^s`.
    unsigned int s;  ///< 2-adic valuation `v_2(n - 1) >= 1`.
};

/// Extracts `s = v_2(n - 1)` via hardware trailing-zero count (`tzcnt`) and `d = (n - 1) >> s`.
[[nodiscard]] constexpr TwoAdicDecomp64
decompose_n_minus_1(uint64_t n) noexcept {
    assert((n & 1ULL) == 1ULL && n >= 3ULL);
    uint64_t d = n - 1ULL;
    const unsigned int s = static_cast<unsigned int>(std::countr_zero(d));
    d >>= s;
    return {d, s};
}

/// Tests whether odd `n >= 3` is a Strong Probable Prime (SPRP) to base `base`.
///
/// Algebraic Definition (docs/theory.md Def. 4.1 & Prop. 4.2):
///   Write `n - 1 = 2^s * d` (`d` odd, `s >= 1`). An integer `a` coprime to `n`
///   is an SPRP base (a *strong liar* if `n` is composite) iff:
///     (i)  `a^d === +1 (mod n)`, OR
///     (ii) `a^{2^r * d} === -1 (mod n)` for some `r in {0, 1, ..., s - 1}`.
///   Because `x -> x * R mod n` is a bijection on `Z/nZ`, all equality checks
///   against `+1` and `-1` are executed directly in the Montgomery domain against
///   `mont.one()` and `mont.minus_one()` with zero `from_mont` conversions.
///
/// Shared Kernel Invariant:
///   Every 64-bit primality test in this codebase (3-base u32 MR, Sinclair 7-base MR,
///   12-prime MR, and Miller-GRH) invokes this exact function so Phase 4 benchmarks
///   compare pure base-count / algorithmic behavior on identical arithmetic hardware.
///
/// Edge Cases & Early-Exit Soundness:
///   - `base % n == 0` (i.e., `n | base`): returns `true` (a multiple of `n` carries no
///     unit witness; prime-base Miller-GRH checks `n % l == 0` beforehand, while fixed
///     composite-base sets like Sinclair's rely on accompanying bases such as `2`).
///   - `1 < gcd(base, n) < n` with `base % n != 0`: let `g = gcd(base, n) > 1`. Then
///     `g | x_r` for every `r >= 0`. If `x_r === +-1 (mod n)`, `g` would divide both `n`
///     and `x_r -+ 1`, forcing `g | 1`, impossible. Thus `is_sprp_u64` rejects `n`
///     automatically without a separate `gcd` call!
///   - Early exit on `x == mont.one()` inside the squaring loop: the preceding value `y`
///     satisfied `y !== +-1 (mod n)` yet `y^2 === 1 (mod n)`, so `n | (y - 1)(y + 1)`
///     while `n` divides neither factor — `gcd(y - 1, n)` is a non-trivial divisor of `n`,
///     certifying immediately that `n` is composite.
[[nodiscard]] constexpr bool is_sprp_u64(const Montgomery64& mont, uint64_t d,
                                         unsigned int s,
                                         uint64_t base) noexcept {
    assert((d & 1ULL) == 1ULL && s >= 1U);
    const uint64_t a = (base >= mont.n) ? (base % mont.n) : base;
    if (a == 0ULL) {
        return true;
    }

    // Step r = 0: compute x_0 = a^d mod n (in Montgomery form).
    uint64_t x = mont.pow_mont(mont.to_mont_reduced(a), d);
    if (x == mont.one() || x == mont.minus_one()) {
        return true;
    }

    // Steps r = 1, ..., s - 1: square repeatedly x_r = (x_{r-1})^2 mod n.
    for (unsigned int r = 1U; r < s; ++r) {
        x = mont.sqr(x);
        if (x == mont.minus_one()) {
            return true;
        }
        if (x == mont.one()) {
            return false;  // Non-trivial square root of 1 (mod n) => composite.
        }
    }
    return false;
}

// ============================================================================
// Multi-Precision (GMP) Shared Utilities, LLP64 Helpers, & SPRP Kernel
// ============================================================================
//
// Windows LLP64 ABI Note:
//   On 64-bit Windows (including MSYS2 UCRT64), `unsigned long` is only 32 bits wide
//   even though `mp_limb_t` and `uint64_t` are 64 bits wide (`GMP_NUMB_BITS == 64`).
//   Consequently, GMP's `*_ui` functions (`mpz_set_ui`, `mpz_cmp_ui`, `mpz_get_ui`)
//   silently truncate 64-bit arguments above `UINT32_MAX` on Windows! The helpers
//   below provide zero-truncation, zero-allocation 64-bit interoperability across
//   both Windows LLP64 and Unix LP64 ABIs.

/// Loads a full 64-bit unsigned integer into `dst` safely across LLP64 and LP64 ABIs.
inline void mpz_set_u64(mpz_t dst, uint64_t val) noexcept {
    if (val <= static_cast<uint64_t>(std::numeric_limits<unsigned long>::max())) {
        mpz_set_ui(dst, static_cast<unsigned long>(val));
    } else {
        mpz_import(dst, 1, 1, sizeof(uint64_t), 0, 0, &val);
    }
}

/// Constructs an `mpz_class` from any `uint64_t` safely on Windows LLP64
/// (where `mpz_class(uint64_t)` fails to compile due to `long` / `double` overload ambiguity).
[[nodiscard]] inline mpz_class mpz_from_u64(uint64_t val) {
    mpz_class res;
    mpz_set_u64(res.get_mpz_t(), val);
    return res;
}

/// Returns `true` iff `z` lies in `[0, UINT64_MAX]` (zero heap allocations).
[[nodiscard]] inline bool mpz_fits_u64(const mpz_t z) noexcept {
    if (mpz_sgn(z) < 0) {
        return false;
    }
#if GMP_NUMB_BITS == 64 && !defined(PRIMALITY_FORCE_PORTABLE_FALLBACK)
    return mpz_size(z) <= 1U;
#elif GMP_NUMB_BITS == 32 && !defined(PRIMALITY_FORCE_PORTABLE_FALLBACK)
    return mpz_size(z) <= 2U;
#else
    return mpz_sizeinbase(z, 2) <= 64U;
#endif
}

/// Extracts `z` as `uint64_t` without unsafe raw `mpz_export` stack-overflow risk.
/// Throws `std::overflow_error` if `z < 0` or `z > UINT64_MAX`.
[[nodiscard]] inline uint64_t mpz_get_u64(const mpz_t z) {
    if (!mpz_fits_u64(z)) {
        throw std::overflow_error("mpz_get_u64: value outside [0, UINT64_MAX]");
    }
#if GMP_NUMB_BITS == 64 && !defined(PRIMALITY_FORCE_PORTABLE_FALLBACK)
    return (mpz_size(z) == 0U) ? 0ULL : static_cast<uint64_t>(mpz_getlimbn(z, 0));
#elif GMP_NUMB_BITS == 32 && !defined(PRIMALITY_FORCE_PORTABLE_FALLBACK)
    const size_t sz = mpz_size(z);
    if (sz == 0U) {
        return 0ULL;
    }
    uint64_t val = static_cast<uint64_t>(mpz_getlimbn(z, 0));
    if (sz == 2U) {
        val |= (static_cast<uint64_t>(mpz_getlimbn(z, 1)) << 32);
    }
    return val;
#else
    uint64_t out = 0ULL;
    size_t count = 0U;
    mpz_export(&out, &count, 1, sizeof(uint64_t), 0, 0, z);
    return out;
#endif
}

/// Compares an `mpz_t` against any `uint64_t` (`< 0`, `0`, or `> 0`) in O(1) time
/// with zero heap allocations across LLP64 and LP64 ABIs.
[[nodiscard]] inline int mpz_cmp_u64(const mpz_t n, uint64_t v) noexcept {
    if (mpz_sgn(n) < 0) {
        return -1;
    }
#if GMP_NUMB_BITS == 64 && !defined(PRIMALITY_FORCE_PORTABLE_FALLBACK)
    const size_t sz = mpz_size(n);
    if (sz > 1U) {
        return 1;  // n >= 2^64 > v.
    }
    const uint64_t n0 = (sz == 0U) ? 0ULL : static_cast<uint64_t>(mpz_getlimbn(n, 0));
    return (n0 < v) ? -1 : ((n0 > v) ? 1 : 0);
#elif GMP_NUMB_BITS == 32 && !defined(PRIMALITY_FORCE_PORTABLE_FALLBACK)
    const size_t sz = mpz_size(n);
    if (sz > 2U) {
        return 1;
    }
    uint64_t n0 = (sz >= 1U) ? static_cast<uint64_t>(mpz_getlimbn(n, 0)) : 0ULL;
    if (sz == 2U) {
        n0 |= (static_cast<uint64_t>(mpz_getlimbn(n, 1)) << 32);
    }
    return (n0 < v) ? -1 : ((n0 > v) ? 1 : 0);
#else
    if (v <= static_cast<uint64_t>(std::numeric_limits<unsigned long>::max())) {
        return mpz_cmp_ui(n, static_cast<unsigned long>(v));
    }
    mpz_t tmp;
    mpz_init(tmp);
    mpz_set_u64(tmp, v);
    const int cmp = mpz_cmp(n, tmp);
    mpz_clear(tmp);
    return cmp;
#endif
}

/// Three-argument compatibility overload of `mpz_cmp_u64` (ignores `scratch` on 32/64-bit limbs).
[[nodiscard]] inline int mpz_cmp_u64(const mpz_t n, uint64_t v,
                                     mpz_t /*scratch*/) noexcept {
    return mpz_cmp_u64(n, v);
}

/// Checks whether `n` is divisible by a 64-bit unsigned integer `d > 0`.
/// Uses GMP's fast single-limb scan `mpz_divisible_ui_p` whenever `d` fits in
/// `unsigned long`, falling back to `mpz_divisible_p` for `d > ULONG_MAX` on LLP64.
[[nodiscard]] inline bool mpz_is_divisible_u64(const mpz_t n, uint64_t d,
                                               mpz_t scratch) noexcept {
    assert(d > 0ULL);
    if (d <= static_cast<uint64_t>(std::numeric_limits<unsigned long>::max())) {
        return mpz_divisible_ui_p(n, static_cast<unsigned long>(d)) != 0;
    }
    mpz_set_u64(scratch, d);
    return mpz_divisible_p(n, scratch) != 0;
}

/// Certified outward-rounded floating-point bracket `[lo, hi]` enclosing exact `ln(n)`.
struct LnInterval {
    long double lo;  ///< Guaranteed lower bound: `lo <= ln(n)`.
    long double hi;  ///< Guaranteed upper bound: `ln(n) <= hi`.
};

namespace detail {

template <typename FloatT>
struct BasicLnInterval {
    FloatT lo;
    FloatT hi;
};

/// Architecture-independent certified interval `[lo, hi]` enclosing `ln(n)` in `FloatT`
/// (`FloatT = long double` in production; `FloatT = double` allows direct white-box
/// verification of 53-bit IEEE binary64 `long double` targets such as ARM64 Windows/macOS & MSVC).
///
/// Numerical Design:
///   1. Overflow immunity & exact significand budgeting:
///      `mpz_get_d` overflows to `+inf` at `n = 2^1024` (`DBL_MAX`). Instead, on 64-bit
///      GMP limbs we extract the normalized leading `kSigBits = min(64, digits(FloatT))`
///      bits `sig_lo in [2^{kSigBits-1}, 2^{kSigBits}-1]` and exact bit shift `shift_bits`:
///          sig_lo * 2^{shift_bits}  <=  n  <  (sig_lo + 1) * 2^{shift_bits}.
///      Crucially, capping to `kSigBits` (`53` for binary64, `64` for x87-80 / binary128)
///      guarantees that BOTH `sig_lo` and `sig_lo + 1 <= 2^{kSigBits}` convert to `FloatT`
///      with ZERO rounding (avoiding the 64->53-bit ULP=2048 trap where `double(top64) + 1.0`
///      collapses to `double(top64)`).
///   2. Exact truncation detection: `mpz_scan1(z, 0) < shift_bits` checks in `O(1)` limb
///      scans whether ANY bit below `2^{shift_bits}` is nonzero. If all lower bits are `0`,
///      `n == sig_lo * 2^{shift_bits}` is exact (`ln_hi_raw = ln_lo_raw`); otherwise we
///      bracket above by `ln(sig_lo + 1) + shift_bits * ln(2)`.
///   3. Outward rounding cushion: both positive summands avoid cancellation, so combined
///      `libm` + addition rounding error is `< 3` ULP of `FloatT`; widening outward by
///      `16 * epsilon(FloatT)` yields an airtight certified interval in `O(1)`.
template <typename FloatT>
[[nodiscard]] inline BasicLnInterval<FloatT>
ln_mpz_interval_as(const mpz_class& n) {
    static_assert(std::is_floating_point_v<FloatT>);
    if (n <= 0) {
        throw std::domain_error("ln_mpz_interval requires n >= 1");
    }
    if (n == 1) {
        return {FloatT{0}, FloatT{0}};
    }

    const mpz_srcptr z = n.get_mpz_t();
#if GMP_NUMB_BITS == 64 && !defined(PRIMALITY_FORCE_PORTABLE_FALLBACK)
    constexpr FloatT kEps = std::numeric_limits<FloatT>::epsilon();
    constexpr FloatT kMargin = FloatT{16} * kEps;
    constexpr unsigned int kSigBits = std::min<unsigned int>(
        64U, static_cast<unsigned int>(std::numeric_limits<FloatT>::digits));

    const size_t limbs = mpz_size(z);
    if (limbs == 1U) {
        const uint64_t val = static_cast<uint64_t>(mpz_getlimbn(z, 0));
        if constexpr (kSigBits < 64U) {
            const unsigned int bw = static_cast<unsigned int>(std::bit_width(val));
            if (bw > kSigBits) {
                const unsigned int drop = bw - kSigBits;
                const uint64_t sig_lo = val >> drop;
                const bool has_dropped = (val & ((1ULL << drop) - 1ULL)) != 0ULL;
                const FloatT shift_term =
                    static_cast<FloatT>(drop) * std::numbers::ln2_v<FloatT>;
                const FloatT ln_lo_raw =
                    std::log(static_cast<FloatT>(sig_lo)) + shift_term;
                const FloatT ln_hi_raw =
                    has_dropped ? (std::log(static_cast<FloatT>(sig_lo) + FloatT{1}) +
                                   shift_term)
                                : ln_lo_raw;
                return {ln_lo_raw * (FloatT{1} - kMargin),
                        ln_hi_raw * (FloatT{1} + kMargin)};
            }
        }
        const FloatT approx = std::log(static_cast<FloatT>(val));
        return {approx * (FloatT{1} - kMargin), approx * (FloatT{1} + kMargin)};
    }

    // limbs >= 2: assemble normalized leading 64 bits from the top two 64-bit limbs.
    const uint64_t hi =
        static_cast<uint64_t>(mpz_getlimbn(z, static_cast<mp_size_t>(limbs - 1U)));
    const uint64_t lo =
        static_cast<uint64_t>(mpz_getlimbn(z, static_cast<mp_size_t>(limbs - 2U)));
    const unsigned int lead_zeros = static_cast<unsigned int>(std::countl_zero(hi));
    const unsigned int hi_bits = 64U - lead_zeros;  // Strictly in [1, 64].

    uint64_t top64 = hi;
    uint64_t shift_bits = static_cast<uint64_t>(limbs - 1U) * 64ULL;
    if (hi_bits < 64U) {
        top64 = (hi << lead_zeros) | (lo >> hi_bits);
        shift_bits -= lead_zeros;
    }

    uint64_t sig_lo = top64;
    if constexpr (kSigBits < 64U) {
        constexpr unsigned int kDrop = 64U - kSigBits;
        sig_lo = top64 >> kDrop;
        shift_bits += kDrop;
    }

    // Check whether any bit strictly below index `shift_bits` is 1.
    const bool has_lower_bits =
        (shift_bits > 0ULL) &&
        (mpz_scan1(z, 0) < static_cast<mp_bitcnt_t>(shift_bits));
    const FloatT shift_term =
        static_cast<FloatT>(shift_bits) * std::numbers::ln2_v<FloatT>;
    const FloatT ln_lo_raw =
        std::log(static_cast<FloatT>(sig_lo)) + shift_term;
    const FloatT ln_hi_raw =
        has_lower_bits
            ? (std::log(static_cast<FloatT>(sig_lo) + FloatT{1}) + shift_term)
            : ln_lo_raw;
    return {ln_lo_raw * (FloatT{1} - kMargin), ln_hi_raw * (FloatT{1} + kMargin)};
#else
    // Portable fallback for non-64-bit limb builds: mpz_get_d_2exp truncates toward 0
    // into [0.5, 1.0), so [mantissa, nextafter(mantissa, 2.0)] rigorously brackets z * 2^{-exp2}.
    constexpr FloatT kMargin =
        FloatT{16} * std::numeric_limits<FloatT>::epsilon();
    signed long exp2 = 0;
    const double mantissa_lo = mpz_get_d_2exp(&exp2, z);
    const double mantissa_hi = std::nextafter(mantissa_lo, 2.0);
    const FloatT exp_term =
        static_cast<FloatT>(exp2) * std::numbers::ln2_v<FloatT>;
    const FloatT raw_lo =
        std::log(static_cast<FloatT>(mantissa_lo)) + exp_term;
    const FloatT raw_hi =
        std::log(static_cast<FloatT>(mantissa_hi)) + exp_term;
    return {raw_lo * (FloatT{1} - kMargin), raw_hi * (FloatT{1} + kMargin)};
#endif
}

}  // namespace detail

/// Computes a rigorous interval `[lo, hi]` guaranteed to enclose `ln(n)` for any `n >= 1`.
[[nodiscard]] inline LnInterval ln_mpz_interval(const mpz_class& n) {
    const auto iv = detail::ln_mpz_interval_as<long double>(n);
    return {iv.lo, iv.hi};
}

/// Computes high-precision natural logarithm `ln(n)` (~64-bit significand on x86_64)
/// for any `mpz_class` `n >= 1` with zero heap allocations and no overflow at `2^1024`.
[[nodiscard]] inline long double ln_mpz(const mpz_class& n) {
    if (n <= 0) {
        throw std::domain_error("ln_mpz requires n >= 1");
    }
    if (n == 1) {
        return 0.0L;
    }

    const mpz_srcptr z = n.get_mpz_t();
#if GMP_NUMB_BITS == 64 && !defined(PRIMALITY_FORCE_PORTABLE_FALLBACK)
    const size_t limbs = mpz_size(z);
    if (limbs == 1U) {
        const uint64_t val = static_cast<uint64_t>(mpz_getlimbn(z, 0));
        return std::log(static_cast<long double>(val));
    }
    const uint64_t hi =
        static_cast<uint64_t>(mpz_getlimbn(z, static_cast<mp_size_t>(limbs - 1U)));
    const uint64_t lo =
        static_cast<uint64_t>(mpz_getlimbn(z, static_cast<mp_size_t>(limbs - 2U)));
    const unsigned int lead_zeros = static_cast<unsigned int>(std::countl_zero(hi));
    const unsigned int hi_bits = 64U - lead_zeros;

    uint64_t top64 = hi;
    uint64_t shift_bits = static_cast<uint64_t>(limbs - 1U) * 64ULL;
    if (hi_bits < 64U) {
        top64 = (hi << lead_zeros) | (lo >> hi_bits);
        shift_bits -= lead_zeros;
    }
    return std::log(static_cast<long double>(top64)) +
           static_cast<long double>(shift_bits) * std::numbers::ln2_v<long double>;
#else
    signed long exp2 = 0;
    const double mantissa = mpz_get_d_2exp(&exp2, z);
    return std::log(static_cast<long double>(mantissa)) +
           static_cast<long double>(exp2) * std::numbers::ln2_v<long double>;
#endif
}

/// Reusable RAII context for multi-precision Strong Probable Prime (SPRP) checks.
///
/// Engineering Rationale:
///   1. Zero per-base heap traffic: For a 1024-bit prime, Miller-GRH runs up to
///      79,060 (Bach) or 41,816 (LLS) SPRP tests. Factoring `n - 1 = 2^s * d` once
///      and reusing pre-grown `a_scratch_` and `x_scratch_` limb buffers eliminates
///      tens of thousands of `malloc`/`free` calls.
///   2. Shared `mpz_powm` arithmetic kernel: Both multi-precision Miller-Rabin and
///      Miller-GRH delegate `a^d mod n` to GMP's `mpz_powm` (which automatically
///      selects sliding-window exponentiation + Montgomery REDC + Karatsuba/Toom/FFT
///      multiplication according to bit length), ensuring an apples-to-apples comparison.
///   3. Lifetime & concurrency safety: Owns a private copy of `n` (safe when constructed
///      from temporary expressions like `p * q`). Not copyable or movable; create one
///      instance per thread when parallelizing.
class MpzSprpContext {
public:
    /// Owns a copy of odd `n >= 3`, precomputes `n - 1 = 2^s * d` (`d` odd, `s >= 1`),
    /// and pre-sizes `mutable` scratch limbs (`x_scratch_` up to `2 * bitlen(n) + 64` bits)
    /// so repeated squarings never reallocate mid-loop.
    explicit MpzSprpContext(const mpz_class& n) : s_(0) {
        assert(n >= 3 && mpz_odd_p(n.get_mpz_t()));
        const mp_bitcnt_t n_bits =
            static_cast<mp_bitcnt_t>(mpz_sizeinbase(n.get_mpz_t(), 2));
        mpz_init_set(n_, n.get_mpz_t());
        mpz_init2(n_minus_1_, n_bits + 64U);
        mpz_init2(d_, n_bits + 64U);
        mpz_init2(a_scratch_, n_bits + 64U);
        mpz_init2(x_scratch_, 2U * n_bits + 64U);

        mpz_sub_ui(n_minus_1_, n_, 1UL);
        // mpz_scan1(z, 0) finds the index of the least-significant 1-bit = v_2(n - 1) = s.
        s_ = mpz_scan1(n_minus_1_, 0);
        // Right-shift by s bits to isolate the odd cofactor d = (n - 1) / 2^s.
        mpz_tdiv_q_2exp(d_, n_minus_1_, s_);
    }

    ~MpzSprpContext() {
        mpz_clear(x_scratch_);
        mpz_clear(a_scratch_);
        mpz_clear(d_);
        mpz_clear(n_minus_1_);
        mpz_clear(n_);
    }

    MpzSprpContext(const MpzSprpContext&) = delete;
    MpzSprpContext& operator=(const MpzSprpContext&) = delete;
    MpzSprpContext(MpzSprpContext&&) = delete;
    MpzSprpContext& operator=(MpzSprpContext&&) = delete;

    /// Tests whether `n` is an SPRP to an arbitrary (possibly negative or `>= n`) `mpz_t` base.
    /// Note: `const`-qualified for logical immutability of modulus `n`, but mutates internal
    /// `mutable` scratch limbs (`a_scratch_`, `x_scratch_`); use one `MpzSprpContext` per thread.
    [[nodiscard]] bool is_sprp(const mpz_t base) const noexcept {
        // `mpz_mod` always produces a canonical non-negative residue in [0, n - 1].
        mpz_mod(a_scratch_, base, n_);
        if (mpz_sgn(a_scratch_) == 0) {
            return true;  // n | base
        }
        return run_sprp_on_reduced_scratch();
    }

    [[nodiscard]] bool is_sprp(const mpz_class& base) const noexcept {
        return is_sprp(base.get_mpz_t());
    }

    /// Tests whether `n` is an SPRP to a 64-bit unsigned base (hot path for Miller-GRH).
    [[nodiscard]] bool is_sprp_u64(uint64_t base) const noexcept {
        if (base == 0ULL) {
            return true;  // n | 0 (consistent with is_sprp(0) and 64-bit is_sprp_u64).
        }
        mpz_set_u64(a_scratch_, base);
        if (mpz_cmp(a_scratch_, n_) >= 0) {
            mpz_tdiv_r(a_scratch_, a_scratch_, n_);
            if (mpz_sgn(a_scratch_) == 0) {
                return true;
            }
        }
        return run_sprp_on_reduced_scratch();
    }

    [[nodiscard]] mpz_srcptr modulus() const noexcept { return n_; }
    [[nodiscard]] mpz_srcptr n_minus_1() const noexcept { return n_minus_1_; }
    [[nodiscard]] mpz_srcptr odd_part() const noexcept { return d_; }
    [[nodiscard]] mp_bitcnt_t two_valuation() const noexcept { return s_; }

private:
    /// Executes the SPRP sequence given `0 < a_scratch_ < n_`.
    [[nodiscard]] bool run_sprp_on_reduced_scratch() const noexcept {
        // Step r = 0: compute x_0 = a^d mod n via GMP's sliding-window + REDC mpz_powm.
        mpz_powm(x_scratch_, a_scratch_, d_, n_);

        if (mpz_cmp_ui(x_scratch_, 1UL) == 0 ||
            mpz_cmp(x_scratch_, n_minus_1_) == 0) {
            return true;
        }

        // Steps r = 1, ..., s - 1: repeated modular squaring x_r = (x_{r-1})^2 mod n.
        // Note: Passing identical source pointers to `mpz_mul(x, x, x)` dispatches
        // internally to GMP's dedicated squaring routine (`mpn_sqr`), and `mpz_tdiv_r`
        // skips negative-dividend checks because `x_scratch_^2 >= 0` always.
        for (mp_bitcnt_t r = 1; r < s_; ++r) {
            mpz_mul(x_scratch_, x_scratch_, x_scratch_);
            mpz_tdiv_r(x_scratch_, x_scratch_, n_);
            if (mpz_cmp(x_scratch_, n_minus_1_) == 0) {
                return true;
            }
            if (mpz_cmp_ui(x_scratch_, 1UL) == 0) {
                return false;  // Non-trivial square root of 1 (mod n) => composite.
            }
        }
        return false;
    }

    mpz_t n_;
    mpz_t n_minus_1_;
    mpz_t d_;
    mp_bitcnt_t s_;
    mutable mpz_t a_scratch_;
    mutable mpz_t x_scratch_;
};

}  // namespace primality
