# Empirical Complexity and Constant-Factor Analysis of Miller's Deterministic Primality Test under GRH

This repository provides a C++20/GMP implementation and five-track empirical benchmark suite evaluating Gary L. Miller's deterministic primality test under the Generalized Riemann Hypothesis (GRH) across input sizes from $N = 10^5$ to $16{,}384$-bit integers. Assuming GRH as a standing premise, the work addresses a concrete question in computational number theory: **how do the sharpest known explicit witness bounds, prime-base reduction, and modern multi-precision arithmetic translate into wall-clock performance relative to sieving, fixed-base deterministic tests, probabilistic compositeness tests, trial division, AKS, and unconditional cyclotomic APR-CL?**

Full proofs and derivations are documented in [`docs/theory.md`](docs/theory.md); granular tables and statistical diagnostics appear in [`docs/benchmark_report.md`](docs/benchmark_report.md).

The concept, experimental design, and overall direction of this project were conceived and guided by a human author(myself). The implementation, analysis scripts, and written documentation were authored by Gemini 4 Neon/Carbon and Google Antigravity following those instructions.

---

## 1. Theoretical Framework & Algorithmic Variants

Let $n > 2$ be an odd integer with $n - 1 = 2^s d$, $2 \nmid d$. For a base $a \in (\mathbb{Z}/n\mathbb{Z})^{\times}$, write the **strong probable prime (SPRP)** predicate $\mathrm{SPRP}(n, a)$ for the condition that $a^d \equiv 1 \pmod n$ or $a^{2^r d} \equiv -1 \pmod n$ for some $0 \le r < s$. For composite $n$, the strong-liar set $S(n) = \lbrace a \in (\mathbb{Z}/n\mathbb{Z})^{\times} : \mathrm{SPRP}(n, a) \rbrace$ is **not** in general a subgroup of $(\mathbb{Z}/n\mathbb{Z})^{\times}$, as demonstrated empirically by Jaeschke's pseudoprime $4{,}759{,}123{,}141$ where $3, 5 \notin S(n)$ yet $3 \cdot 5^5 = 9375 \in S(n)$. However, Miller's original criterion (and the modern SPRP refinement for all odd composites) exhibits a **proper subgroup** $G_n \subsetneq (\mathbb{Z}/n\mathbb{Z})^{\times}$ containing $S(n)$ (with $`\lvert G_n \rvert \le \frac{1}{2}\varphi(n)`$). Consequently, by multiplicative generation, it suffices to verify $\mathrm{SPRP}(n, \ell)$ only on **prime bases** $\ell \le B(n)$ rather than all integers $a \in [2, B(n)]$, yielding a theoretical base-count reduction of $\Theta(\ln\ln n)$.

Two explicit GRH-conditional bounds are implemented and contrasted:

| Variant | Explicit Witness Bound $B(n)$ | Base Set Tested | Base Count Asymptotics |
|---|---|---|---|
| **Bach (1990)** | $\lfloor 2(\ln n)^2 \rfloor$ | All integers $a \le B$ or primes $\ell \le B$ | $\Theta((\ln n)^2)$ / $\Theta\!\big((\ln n)^2 / \ln\ln n\big)$ |
| **Lamzouri–Li–Soundararajan (LLS, 2015/2017)** | $\lfloor (\ln n)^2 \rfloor$ (for $n \ge 3000$)* | Primes $\ell \le B$ (ablation: all integers) | $\pi\big(\lfloor(\ln n)^2\rfloor\big) \sim \frac{(\ln n)^2}{2\ln\ln n}$ |

\* From Theorem 1.1(1)–(2) of Lamzouri, Li, & Soundararajan (*Math. Comp.* 84, 2015; Corrigendum *Math. Comp.* 86(307), 2017, fixing Lemma 6.1 for asymptotic Theorems 1.2–1.3 while leaving explicit Theorem 1.1 for $q \ge 3000$ intact). Note that the auxiliary term $A(q) = \max\!\big(0, 2\ln\ln q - \frac{8}{5} - \sum_{p \mid q}\frac{\ln p}{p-1}\big)$ is incorporated in [`docs/theory.md`](docs/theory.md) §4.3.

**Certified Bound Evaluation.** Floating-point truncation of $(\ln n)^2$ could silently under-test the witness range near an integer boundary. Both `grh_bound_u64` and `grh_bound_mpz` in [`include/miller_grh.hpp`](include/miller_grh.hpp) therefore employ an outward-rounded `long double` interval (`ln_mpz_interval`) as a fast path, falling back near boundary ambiguities ($\sim 10^{-16}$) to an adaptive-precision `mpf_t` tie-breaker (`grh_bound_ge_mpf`) with explicit error margin tracking (`loss_bits`), guaranteed to terminate by the Lindemann–Weierstrass theorem.

**Asymptotic Bit Complexity.** Letting $b = \log_2 n$ and denoting the cost of $b$-bit integer multiplication by $M(b)$, the worst-case (prime input) runtime of prime-base Miller–GRH satisfies
```math
T_{\mathrm{GRH}}(n) = \Theta\!\left(\pi\big((\ln n)^2\big) \cdot b \cdot M(b)\right) = \begin{cases} O\!\left(\dfrac{(\ln n)^5}{\ln\ln n}\right), & M(b) = O(b^2) \text{ (schoolbook)}, \\[10pt] O\!\big((\ln n)^4\big), & M(b) = O(b \log b) \text{ (FFT)}. \end{cases}
```
The $\ln\ln n$ factor from the Prime Number Theorem denominator cancels against the $\log b$ factor of FFT-based integer multiplication only in the asymptotic FFT regime.

---

## 2. Implementation Architecture & Methodology

All benchmarks were executed on an **AMD Ryzen 5 7500F** (`Zen 4`, 6C/12T, `3.7–5.0 GHz`; `32 KiB` L1d + `1 MiB` L2 per core, `32 MiB` shared L3) under Windows MSYS2 UCRT64 `g++ 16.2.0` (`-std=c++20 -O3 -march=native`) against **GMP 6.3.0** (`GMP_NUMB_BITS == 64`):

- **64-bit Kernel (`include/modular_arith.hpp`).** Branchless `Montgomery64` subtraction-REDC with inline x86-64 `div` for $R^2 \bmod n$ ($5.24\times$ faster than direct `__uint128_t` exponentiation), shared identically across `MR_u32`, `MR_Sinclair7`, `MR_Primes12`, `MillerGRH_*`, and `Miller_1976_Original_*` (a controlled ablation running Miller's 1976 Step 2 perfect-power + Step 4c GCD checks over the shared LLS prime-base table).
- **Multi-Precision Kernel & Pre-Filter Ablation (`include/modular_arith.hpp`, `include/miller_grh.hpp`).** `MpzSprpContext` precomputes $n - 1 = 2^s d$ and reuses scratch `mpz_t` registers with zero per-base heap allocations. To isolate trial-division effects against `GMP_BPSW`, `is_prime_miller_grh_prefiltered` adds a compile-time-packed 24-chunk `mpn_mod_1` pre-filter over all 168 odd primes $3 \le p \le 1009$ while keeping the baseline `is_prime_miller_grh` pure-SPRP.
- **Segmented Sieve (`include/sieve.hpp`).** Odd-only `32 KiB` L1d-resident segmented bitset sieve with a $\lbrace 3, 5, 7 \rbrace$ pre-sieve wheel.
- **Deterministic Baselines (`include/deterministic_baselines.hpp`, `third_party/mpz_aprcl/`).** `6k ± 1` trial division ($O(\sqrt{n})$), Schoolbook AKS (`64`-bit integer order search `aks_find_r` + `std::vector<mpz_class>` polynomial ring $(\mathbb{Z}/n\mathbb{Z})[X]/(X^r - 1)$ across all bit-widths), and unconditional **APR-CL** Jacobi-sum primality proving (`is_prime_aprcl`, dynamically linked via David Cleaver's `mpz_aprcl` v1.2 under LGPLv3).
- **Measurement Discipline (`src/benchmark.cpp`).** PRNG initialization (`MpzRng`) is hoisted outside timed lambdas; sub-`15 ms` batches automatically scale repetition counts; a `> 10%` relative IQR guard triggers re-measurement; `do_not_optimize` / `opaque_input` barriers prevent dead-code elimination and LICM. Datasets use deterministic SplitMix64-seeded generation (`src/dataset_gen.cpp`).

---

## 3. Empirical Results Across Five Benchmark Tracks

### 3.1 Track 1 — Segmented Sieve vs. Point Primality Tests ($N \le 10^8$)

![Track 1 Sieve Break-Even Analysis](docs/figures/track1_sieve_breakeven.svg)

At $N = 10^8$, preprocessing takes **`22.39 ms`** and **`5.96 MiB`** RAM. Query latency reflects both the cache hierarchy (`0.70–0.78 ns` L1/L2-resident for $N \le 10^7$ vs. `1.43–1.45 ns` L3-resident at $N = 10^8$ on `odd`/`primes`) and maximum-entropy parity branch misprediction (`2.54–2.58 ns` on `uniform` random inputs). The break-even query count $K^{\ast}(N) = \lceil T_{\mathrm{build}} / (t_{\mathrm{algo}} - t_{\mathrm{sieve}}) \rceil$ at $N = 10^8$ (`uniform / odd / primes`) is **`474,011 / 237,019 / 99,813`** against `MR_u32` and **`76,999 / 38,635 / 5,316`** against `MillerGRH_LLS`.

### 3.2 Track 2 — 64-bit Algorithms & Adversarial Witness Traces ($32..64$-bit)

![Track 2 64-bit Comparison](docs/figures/track2_64bit_comparison.svg)

On 64-bit primes ($n = 2{,}000$), `MillerGRH_LLS_Table` requires **`50.331 µs`** (mean `294.99` prime bases, max `297`), which is **`41.42×`** slower than the unconditionally deterministic 7-base `MR_Sinclair7` (**`1.215 µs`**), matching the base-count ratio $294.99/7 = 42.14\times$ within $1.7\%$. Prime-base reduction accelerates 64-bit primes by **`6.54×`** over `AllIntegers` (`328.94 µs`, matching $(1937-1)/295 = 6.56\times$). Compared to `Miller_1976_Original_LLS` (`76.082 µs` primes, `6.56–6.65 µs` composites due to fixed `is_perfect_power_u64` cost), the modern SPRP refinement is **`1.51×`** faster on primes and **`31.2×`** faster on composites.

![Track 2 Adversarial OEIS Trace](docs/figures/track2_adversarial_oeis.svg)

On adversarial inputs (`results/track2_adversarial_detail.csv`), classic Carmichael numbers (`561, 1105, 1729, 41041`) are rejected at base `2` by all variants. On Jaeschke's `4,759,123,141`, sequential prime-base tests reject at `p = 3`, whereas `MR_Sinclair7` passes composite base `9375 = 3·5^5` before rejecting at `28178`—directly witnessing that $S(n)$ is not closed under multiplication. On the 62-bit OEIS A014233 prefix-fooling pseudoprime $a(9) = 3{,}825{,}123{,}056{,}546{,}413{,}051$, sequential tests reject at `p = 37` (`~2.0 µs`), while `MR_Sinclair7` exits earlier at `28178` (`0.648 µs`).

### 3.3 Track 3 — Multi-Precision GMP Comparison ($128..1024$-bit)

![Track 3 Multi-Precision Comparison](docs/figures/track3_bigint_comparison.svg)

At `1024`-bit across five input classes (`results/track3_bigint.csv`):

| Category ($n$) | `GMP_BPSW` | `MR_Prob_k40` | `GRH_LLS` (Table) | `GRH_LLS_PreFilter` | `GRH_Bach` (Table) | Key Mechanism |
|---|---:|---:|---:|---:|---:|---|
| **Primes** (`3`; PF/Bach `1`) | **`1.219 ms`** | `12.083 ms` | `12,301 ms` | `12,327 ms` | `23,472 ms` | `GRH_LLS` traverses `41,808` bases (`1,018×` vs `MR_40`, `10,094×` vs `GMP_BPSW`) |
| **Semiprimes** (`50`) | `0.244 ms` | `0.290 ms` | **`0.237 ms`** | `0.250 ms` | `0.242 ms` | Single-limb base `2` avoids full-width RNG & window setup (`18%` faster than `MR_40`) |
| **Odd Composites** (`50`) | **`0.0288 ms`** | `0.279 ms` | `0.236 ms` | `0.0303 ms` | `0.237 ms` | Packed `p ≤ 1009` pre-filter speeds up `GRH_LLS` by **`7.80×`**, matching `GMP_BPSW` |
| **Chernick Carmichael** (`8`) | `0.332 ms` | `0.345 ms` | **`0.278 ms`** | `0.289 ms` | `0.416 ms` | Monier bound $\lvert S(n) \rvert/\varphi(n) \le 1/8$; `1.13` mean bases (`20%` faster than `MR_40`) |
| **Arnault 10-SPRP** (`10`) | `0.963 ms` | **`0.388 ms`** | `3.451 ms` | `3.477 ms` | `3.363 ms` | Sequential bases `{2..29}` fooled (`12.3` mean bases; `8.9×` slower than `MR_40`) |

The ablation on `AllIntegers` vs. `PrimesOnly` confirms the growing $\Theta(\ln\ln n)$ gain of prime-base reduction: **`6.54×`** (64b) → **`8.81×`** (128b) → **`9.19×`** (256b). Likewise, `GRH_LLS_PreFilter` closes the `~8×` random-composite gap against `GMP_BPSW` across `128..1024`-bit (`0.00057`, `0.00177`, `0.00771`, `0.0303 ms`), proving that the baseline composite gap reflects pre-filtering rather than Miller–GRH itself.

### 3.4 Track 4 — Empirical Verification of $O((\ln n)^4)$ Scaling ($64..16{,}384$-bit)

![Track 4 Scaling Verification](docs/figures/track4_scaling_ln4.svg)

Across the dense multi-limb prime ladder (`128..1536`-bit, `results/track4_scaling.csv`), ordinary least squares (OLS) yields an exact additive decomposition:
```math
\alpha_{\mathrm{GRH}} = \mathbf{4.2470}\;(R^2 = 0.9980) \;=\; \underbrace{\alpha_\pi}_{1.8043\,(R^2 = 0.9999)} \;+\; \underbrace{\alpha_{\mathrm{base}}}_{2.4428\,(R^2 = 0.9949)},
```
where $\alpha_\pi = 1.8043$ matches the PNT logarithmic derivative $2 - 1/\ln\ln n \in [1.78, 1.86]$, and $\alpha_{\mathrm{base}}$ agrees with fixed-$k$ `MR_Prob_k40` ($\alpha = 2.4251$).

Normalized ratios sandwich the true pre-FFT growth rate from both sides:
- $T / \big((\ln n)^5 / \ln\ln n\big)$ decreases monotonically from **`2.708 ps`** (96b) to **`0.395 ps`** (1536b) and **`0.151 ps`** (16,384b projected), confirming $o(\ln^5 n / \ln\ln n)$.
- $T / (\ln n)^4$ rises monotonically past 256-bit (**`0.0288 ns`** → **`0.0603 ns`** at 1536b → **`0.184 ns`** at 16,384b projected), confirming that GMP remains pre-FFT in this range.

Extending to `2048..16,384`-bit (`results/track4_very_large.csv`), calibrated prime projections (cross-checked against live `MR_Prob_k40 / 40` within `0.13%–3.15%`) reveal three physical `mpz_powm` regimes: limb quantization and overhead amortization (`96–384`b), near-quadratic Montgomery `mpn_redc_1/2` (`768–4096`b, $\gamma_{\mathrm{eff}} \in [1.54, 1.97]$), and the onset of sub-quadratic `mpn_redc_n` + Toom-3 (`8192–16384`b, $\gamma_{\mathrm{eff}}$ dropping to **`1.41–1.56`**). Projected worst-case prime runtimes reach **`2.02 hr`** (`4096`-bit) and **`35.3 d`** (`16,384`-bit), whereas live prime squares $p^2$ and composites exit on base `2` in `5.03–368.4 ms`.

### 3.5 Track 5 — Deterministic-vs-Deterministic Comparison ($24..1024$-bit)

![Track 5 Deterministic Comparison](docs/figures/track5_deterministic_comparison.svg)

Restricting strictly to deterministic algorithms (`results/track5_deterministic.csv`, 42 rows, total runtime `545.08 s`, 0 rows with relative IQR $> 10\%$, max relative IQR `8.30%`):

| Bits | `MR_Sinclair7` | `MillerGRH_LLS` | `APR_CL` (`mpz_aprcl`) | `Trial_Division` | `AKS` Total (Mode) | `GRH` vs. `APR_CL` / `AKS` |
|---:|---:|---:|---:|---:|---:|---:|
| **24** | `0.00041 ms` | `0.00339 ms` | `0.02145 ms` | `0.00165 ms` (`meas.`) | `11.56 s` (`meas.`) | **`6.33×` faster** / **`3.41e6×`** |
| **32** | `0.00052 ms` | `0.00678 ms` | `0.04192 ms` | `0.02402 ms` (`meas.`) | `98.24 s` (`meas.`*) | **`6.19×` faster** / **`1.45e7×`** |
| **40** | `0.00070 ms` | `0.01402 ms` | `0.14643 ms` | `0.44436 ms` (`meas.`) | `9.21 min` (`proj.`) | **`10.44×` faster** / **`3.94e7×`** |
| **48** | `0.00084 ms` | `0.02351 ms` | `0.11048 ms` | `7.007 ms` (`meas.`) | `32.71 min` (`proj.`) | **`4.70×` faster** / **`8.35e7×`** |
| **56** | `0.00098 ms` | `0.03505 ms` | `0.16712 ms` | `104.39 ms` (`meas.`) | `1.65 hr` (`proj.`) | **`4.77×` faster** / **`1.69e8×`** |
| **64** | `0.00113 ms` | `0.05128 ms` | `0.29851 ms` | `1.69 s` (`proj.`) | `4.79 hr` (`proj.`) | **`5.82×` faster** / **`3.37e8×`** |
| **96** | N/A ($>2^{64}$) | **`0.814 ms`** | `0.893 ms` | N/A | `5.13 d` (`proj.`*) | **`1.10×` faster** / **`5.45e8×`** |
| **128** | N/A ($>2^{64}$) | `2.211 ms` | **`1.786 ms`** | N/A | `48.09 d` (`proj.`*) | `0.81×` (**APR `1.24×`**) / **`1.88e9×`** |
| **256** | N/A | `27.76 ms` | **`12.22 ms`** | N/A | — | `0.44×` (**APR `2.27×` faster**) |
| **512** | N/A | `550.41 ms` | **`107.75 ms`** | N/A | — | `0.20×` (**APR `5.11×` faster**) |
| **1024** | N/A | `12.13 s` | **`1.502 s`** | N/A | — | `0.12×` (**APR `8.07×` faster**) |

\* Single-trial AKS measurements (`iqr_ms = 0` in CSV): `32-bit AKS` (`r=1009, l_max=994, 98.83 ms/round`, total `98.24 s`), `96-bit AKS` (`r=9137, l_max=9123, 48.59 s/round`), and `128-bit AKS` (`r=16333, l_max=16325, 254.53 s/round`). At `64`-bit, `MillerGRH_LLS` beats `Trial_Division` by **`32,886×`**.

- **APR-CL Crossover (~105 bits).** Below `~105` bits (interpolated between `96`b and `128`b: `104.8`b log-log / `105.7`b log-linear), `MillerGRH_LLS` outperforms unconditional `APR_CL` (`4.7×–10.4×` at `24..64`-bit, `1.10×` at `96`-bit) because it avoids cyclotomic-ring and Jacobi-sum table setup. Above `~105` bits, `APR_CL`'s $(\ln n)^{O(\ln\ln\ln n)}$ scaling decisively overtakes `MillerGRH_LLS`, reaching **`8.07×` speedup at `1024`-bit** (`1.50 s` vs. `12.13 s`) without assuming GRH.
- **Schoolbook AKS Complexity & GMP Limb Transition.** Every selected $r \in \lbrace 569, 1009, 1613, 2293, 3119, 4057, 9137, 16333 \rbrace$ is prime following the empirical prime-order scaling $r \propto b^{2.003}$ ($r = \Theta(b^2)$ empirically, vs. unconditional $r = O(b^5)$ in AKS 2004 or $O(b^3)$ via Lenstra–Pomerance). Under $r = \Theta(b^2)$, schoolbook AKS performs $\ell_{\max} \cdot O(b) \cdot O(r^2) = O((\ln n)^7)$ **ring operations** in $\mathbb{Z}/n\mathbb{Z}$ (and $O((\ln n)^9)$ or $\tilde{O}((\ln n)^8)$ asymptotic **bit operations** once multi-precision $M(b)$ is included). Across `24..128`-bit, `aks_check_poly_round` uses `std::vector<mpz_class>` uniformly: the total scaling exponent $\alpha_{\mathrm{AKS}} \approx 7.64$ ($R^2 = 0.9995$) reflects the `O((ln n)^7)` ring-operation count plus the internal GMP shift of normalized round cost $t_{\mathrm{round}} / (b \cdot r^2)$ from `2.64–4.04 ns` (`≤ 64`-bit single-limb `mpn_addmul_1`) to `6.06 ns` (`96`-bit) and `7.45 ns` (`128`-bit) upon crossing into 2-limb `mpz_class` coefficients.
- **Trial Division Step Ratio.** Trial division exhibits step ratios of `14.55× / 18.50× / 15.77× / 14.90× / 16.15×` per `+8`-bit step (theory: $2^4 = 16\times$).

---

## 4. Positioning on the Algorithmic Pareto Frontier

Track 5 directly quantifies where Miller–GRH sits among deterministic provers. Unconditional cyclotomic **APR-CL** (`mpz_aprcl`, ~2,800 lines of C plus `300 KiB` of precomputed Jacobi-sum tables; no certificate) and external **ECPP** provers (heuristic $\tilde{O}((\ln n)^4)$ with independently verifiable primality certificates; `Primo`, `FLINT`) dominate large-prime unconditional proving—with `APR_CL` overtaking Miller–GRH past `~105` bits and running **`8.07×` faster at `1024`-bit** (`1.50 s` vs. `12.13 s`). Conversely, on `≤ 64`-bit inputs, fixed-base `MR_Sinclair7` is `8.3×–45.5×` faster unconditionally. Miller–GRH therefore occupies a narrow, well-defined niche on the **simplicity-versus-speed Pareto frontier**: a few dozen lines of elementary modular exponentiation (faster than `APR_CL` only in the `(64, 105)`-bit band above `MR_Sinclair7`, and `1.88×10^9×` faster than schoolbook AKS at `128`-bit), serving primarily as a transparent quantitative benchmark for why even a full proof of GRH does not displace `GMP_BPSW`/`MR_Prob` in cryptography or `APR-CL`/`ECPP` in large-prime certification.

---

## 5. Repository Layout & Reproduction

```text
.
├── CMakeLists.txt
├── LICENSE                          # MIT License for project source code
├── THIRD_PARTY_LICENSES.md          # LGPLv3 dynamic-linking notices (GMP & mpz_aprcl)
├── include/
│   ├── sieve.hpp                    # L1d-segmented odd-only bitset sieve ({3,5,7} wheel)
│   ├── modular_arith.hpp            # Montgomery64 + zero-alloc MpzSprpContext
│   ├── miller_rabin.hpp             # Fixed-base (u32, Sinclair7, Primes12) & random MR
│   ├── miller_grh.hpp               # Certified LLS/Bach bounds, pre-filter & 1976 ablation
│   ├── deterministic_baselines.hpp  # Trial division, GMP Schoolbook AKS & APR-CL wrapper
│   └── dataset_gen.hpp              # Deterministic SplitMix64 dataset interfaces
├── third_party/
│   └── mpz_aprcl/                   # David Cleaver's C/GMP APR-CL v1.2 (LGPLv3 shared lib)
├── src/
│   ├── dataset_gen.cpp              # Primes, semiprimes, Carmichael, Arnault SPRPs
│   └── benchmark.cpp                # CLI tracks: --track=1/2/3/4a/4b/5 [--quick]
├── tests/
│   ├── test_primality.cpp           # 11 mathematical correctness test suites
│   └── test_dataset_gen.cpp         # 3 dataset generator validation suites
├── scripts/
│   ├── plot_results.py              # Zero-dependency SVG generator (6 SVGs for Tracks 1–5)
│   ├── plot_freshmen_figs.py        # Reproducible PNG generator for fig3 & fig5 (Windows .NET)
│   └── plot_freshmen_figs_124.py    # Reproducible PNG generator for fig1, fig2 & fig4
├── licenses/                        # Third-party license texts (COPYING, COPYING.LESSER)
├── results/                         # Raw benchmark CSVs
└── docs/
    ├── theory.md                                  # Algebraic proofs & explicit GRH bounds
    ├── benchmark_report.md                        # Complete five-track empirical report
    ├── miller_primality_guide_for_freshmen.md     # Introductory guide for freshmen (Korean)
    └── figures/                                   # Track 1–5 SVGs & fig1..5_freshmen.png
```

### Quick Start (GitHub Releases — No Build Required)

Prebuilt release archives are available on **GitHub Releases**. Download and extract the archive for your OS to run the benchmark directly without building from source:

- **Linux / macOS**:
  ```bash
  ./benchmark --quick
  ./benchmark --track=1          # Run a specific track (--track=1..5, including 4a and 4b)
  ```
- **Windows (PowerShell / CMD)**:
  ```powershell
  .\benchmark.exe --quick        # Or run .\run_quick.bat
  .\benchmark.exe --track=1      # Run a specific track (--track=1..5, including 4a and 4b)
  ```

### Build from Source (Cross-Platform)

1. **Install Prerequisites** (C++20 compiler, CMake 3.20+, GMP, Python 3):
   - **Linux (Ubuntu / Debian)**:
     ```bash
     sudo apt-get update && sudo apt-get install -y build-essential cmake libgmp-dev python3
     ```
   - **macOS (Homebrew)**:
     ```bash
     brew install cmake gmp python3
     ```
   - **Windows (MSYS2 UCRT64 / WSL)**:
     - *MSYS2 UCRT64 shell*:
       ```bash
       pacman -S mingw-w64-ucrt-x86_64-toolchain mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja mingw-w64-ucrt-x86_64-gmp
       ```
     - *WSL (Ubuntu)*: use the Ubuntu/Debian `apt-get` command above.

2. **Build, Test, Run & Plot**:
   ```bash
   # Configure, build (Release), and run unit tests
   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
   cmake --build build
   ctest --test-dir build --output-on-failure

   # Execute benchmarks (use .\build\benchmark.exe on native Windows; append --quick for fast smoke runs)
   ./build/benchmark --quick
   ./build/benchmark --track=1 --track=2
   ./build/benchmark --track=3
   ./build/benchmark --track=4a
   ./build/benchmark --track=4b
   ./build/benchmark --track=5

   # Regenerate the 6 SVG figures for Tracks 1–5 (Python 3 standard library only)
   python3 scripts/plot_results.py
   ```

---

## 6. References

1. G. L. Miller, *Riemann's hypothesis and tests for primality*, J. Comput. System Sci. **13** (1976), 300–317.
2. M. O. Rabin, *Probabilistic algorithm for testing primality*, J. Number Theory **12** (1980), 128–138.
3. L. Monier, *Evaluation and comparison of two efficient probabilistic primality testing algorithms*, Theoret. Comput. Sci. **12** (1980), 97–108.
4. L. M. Adleman, C. Pomerance, and R. S. Rumely, *On distinguishing prime numbers from composite numbers*, Ann. of Math. **117** (1983), 173–206; H. Cohen and A. K. Lenstra, Jr., *Implementation of a new primality test*, Math. Comp. **48** (1987), 103–121.
5. E. Bach, *Explicit bounds for primality testing and related problems*, Math. Comp. **55** (1990), 355–380.
6. F. Arnault, *Constructing Carmichael numbers which are strong pseudoprimes to several bases*, J. Symbolic Comput. **20** (1995), 151–161.
7. M. Agrawal, N. Kayal, and N. Saxena, *PRIMES is in P*, Ann. of Math. **160** (2004), 781–793.
8. Y. Lamzouri, X. Li, and K. Soundararajan, *Conditional bounds for the least quadratic non-residue and related problems*, Math. Comp. **84** (2015), 2391–2412; Corrigendum, Math. Comp. **86**(307) (2017), 2551–2554 ([arXiv:1309.3595v3](https://arxiv.org/abs/1309.3595)).

---

## 7. Contact

For inquiries, feedback, or bug reports: [ttotto0417@gmail.com](mailto:ttotto0417@gmail.com)
