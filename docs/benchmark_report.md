# Empirical Benchmark Report: Sieve of Eratosthenes vs. Miller–Rabin vs. Miller's Deterministic Test (under GRH)

본 보고서는 Phase 3에서 구현·검증한 C++20/GMP primality testing 커널을 대상으로, Phase 4의 5개 실험 트랙($N = 10^5 \sim 10^8$ bulk range query부터 $16{,}384\text{-bit}$ multi-precision integer까지)에서 수집한 실측 데이터를 분석하고 [docs/theory.md](theory.md)의 대수적 정리 및 asymptotic bit complexity 예측과 정량 대조합니다.

---

## Executive Summary

1. **Sieve of Eratosthenes vs. Point Primality Tests (Track 1)**:
   - `{3, 5, 7}` pre-sieve wheel + `32 KiB` L1d-segmented odd-only bitset sieve([include/sieve.hpp](../include/sieve.hpp))는 $N = 10^8$ 구간을 **`22.39 ms` / `5.96 MiB`**에 전처리하며, 질의당 `0.70–0.78 ns`($N \le 10^7$, `odd`/`primes`, L1/L2 resident), `1.43–1.45 ns`($N = 10^8$, `odd`/`primes`, L3 resident), `2.54–2.58 ns`(`uniform`, 50/50 parity branch-misprediction floor)에 응답합니다.
   - $N = 10^8$에서 전처리 비용이 상각되는 **break-even query count $K^*(N)$**는 `MR_u32` 대비 **`474,011`(`uniform`) / `99,813`(`primes`)**, `Miller-GRH (LLS)` 대비 **`76,999`(`uniform`) / `5,316`(`primes`)**입니다.
2. **64-bit Worst-Case (Primes) vs. Early Exit (Composites & Pseudoprimes) (Track 2)**:
   - 64-bit primes($n = 2{,}000$)에서 `MillerGRH_LLS_Table`은 **`50.33 µs`**(relative IQR `0.65%`, 평균 `294.99`개 prime bases, `max = 297`)로 `MR_Sinclair7`(`1.22 µs`, 7 bases) 대비 **`41.42×`** 느리며, 실제 기저 수 비율 $294.99 / 7 = 42.14\times$와 `1.7%` 이내로 일치합니다.
   - 반면 semiprimes·random odd composites(`0.21 µs`, 평균 `1.00` base)와 265개 adversarial pseudoprimes(`0.33 µs`, 평균 `1.88` bases)에서는 early exit으로 `MR_Sinclair7`(`0.18–0.29 µs`)과 사실상 동등한 처리량을 보입니다.
   - **Reduction to Prime Bases**([docs/theory.md](theory.md) Corollary 2.9)는 64-bit primes에서 **`6.54×`**(`328.94 µs` vs. `50.33 µs`, 이론 비 $1936 / 295 = 6.56\times$) 가속을 제공하며, 현대 **SPRP refinement**(Proposition 4.2 & Theorem 4.3)는 최적화된 Miller(1976) 원형 대비 primes에서 **`1.51×`**, composites에서 **`31.2×`** 빠릅니다.
3. **128–1024-bit Multi-Precision: `GMP_BPSW`, Composite Advantage & Arnault SPRP Trap (Track 3)**:
   - 1024-bit primes에서는 `MillerGRH_LLS_Table`이 **`12.42 s`**(`41,808` prime bases)로 `MR_Prob_k40`(`11.15 ms`, error $\le 4^{-40}$) 대비 **`1,114×`**(이론 기저 비 $41{,}808 / 40 = 1{,}045\times$), 실무 대조군인 **`GMP_BPSW`**(`mpz_probab_prime_p(n, 25)`, **`1.15 ms`**) 대비 **`10,777×`** 느립니다. 또한 prime-base reduction 가속비는 **`6.54×`(64b) → `7.90×`(128b) → `9.39×`(256b)**로 증가하여 $\Theta(\ln\ln n)$ 예측을 정밀 재현합니다.
   - `MpzRng` 초기화 비용을 타이밍 구간 밖으로 분리한 후, `128–256`-bit 합성수·카마이클 수에서는 `Miller-GRH`와 `MR_Prob`가 거의 동등(`0.0025–0.0105 ms`)하며, limb 수가 커지는 `512–1024`-bit semiprimes·composites·Chernick Carmichael numbers에서는 1-limb 작은 기저부터 검사하는 `Miller-GRH`(`1024b`: `0.239–0.279 ms`)가 full-width random base를 생성·전처리하는 `MR_Prob_k40`(`0.286–0.337 ms`)보다 **`9–17%` 더 빠릅니다**(한편 `GMP_BPSW`는 내장 소인수 trial division으로 random odd composites를 **`0.0295 ms`**, 즉 `8–10×` 더 빠르게 걸러냅니다).
   - 그러나 10개 소수 기저 `{2..29}`를 모두 속이도록 구성한 1024-bit **Arnault 10-SPRP**에서는 `MR_Prob_k40`(`0.381 ms`)이 첫 무작위 기저에서, `GMP_BPSW`(`0.953 ms`)가 Lucas 단계에서 즉시 기각하는 반면, `Miller-GRH`(`3.449 ms`, 평균 `12.3` bases)는 함정 구간을 전부 통과하느라 `MR_Prob_k40` 대비 **`9.1×`** 역전됩니다.
4. **$O((\ln n)^4)$ Complexity Verification & GMP `mpz_powm` Regimes up to 16,384-bit (Track 4)**:
   - `128–1536`-bit 실측 prime ladder의 log-log OLS 회귀 지수는 **$\alpha = 4.2470$ ($R^2 = 0.9980$)**이며, prime base 개수 기울기 **$\alpha_\pi = 1.8043$**($R^2 = 0.9999$, PNT 이론치 $2 - \frac{1}{\ln\ln n} \in [1.78, 1.86]$) + 기저당 SPRP 기울기 **$\alpha_{\text{base}} = 2.4428$**($R^2 = 0.9949$)로 정확히 분해됩니다.
   - Multi-limb 전 구간(`96–16,384`-bit)에서 엄격히 단조 감소하는 $T / \big((\ln n)^5 / \ln\ln n\big)$ (`2.708 → 0.148 ps`, 즉 `0.00271 → 0.00015 ns`)과 `256`-bit 이후 Pre-FFT 구간에서 단조 상승하는 $T / (\ln n)^4$ (`0.0288 → 0.180 ns`)는 실측 복잡도가 classical schoolbook 상한 $o(\ln^5 n / \ln\ln n)$ 아래, asymptotic FFT 하한 $\Omega((\ln n)^4)$ 위에 놓임을 양방향에서 입증합니다.
   - `mean_ln_n` 기준으로 통일한 국소 기울기 분석에서, `4,096 → 8,192–16,384`-bit(`64 → 128–256` limbs) 구간에 진입할 때 GMP `mpz_powm`이 quadratic Montgomery REDC(`mpn_redc_1/2`) 임계값을 넘어 sub-quadratic `mpn_redc_n` + Karatsuba/Toom-3 영역으로 전환되면서 유효 모듈러 곱셈 지수 $\gamma_{\text{eff}}$가 `1.66–1.87`에서 **`1.43–1.52`**로 하락하고, 전체 투영 지수도 `4.53–4.72`에서 **`4.30–4.40`**으로 낮아집니다.
5. **Deterministic-vs-Deterministic Comparison: Trial Division, Fixed-Base MR, Miller–GRH & AKS (Track 5)**:
   - Deterministic 알고리즘 간 비교(`24..128`-bit)에서 `MillerGRH_LLS_Table`은 `32-bit`부터 `Trial_Division`을 추월해 `64-bit`에서 **`33,032`배**(`33,032×`), Unconditional Polynomial-Time인 `AKS` 대비 `24-bit` **`3.12×10^6`배** ~ `128-bit` **`1.87×10^9`배** 우위를 보입니다(단, `64-bit` 이하에서는 고정 Base 테이블인 `MR_Sinclair7`이 **`8.5~45.7`배** 빠름).

---

## 1. Experimental Environment & Methodology

| 항목 | 구성 및 검증 세부 사항 |
|---|---|
| **Compiler & Flags** | MSYS2 UCRT64 `g++ 16.2.0` (`-std=c++20 -O3 -march=native`) |
| **Multi-Precision Kernel** | GMP `6.3.0` (`GMP_NUMB_BITS == 64`); `MpzSprpContext`가 $n - 1 = 2^s d$ 분해 및 scratch `mpz_t`를 재사용하여 per-base heap allocation `0`건 유지([include/modular_arith.hpp](../include/modular_arith.hpp)) |
| **64-bit Arithmetic Kernel** | `Montgomery64` (branchless subtraction-REDC + inline x86-64 `div` $R^2 \bmod n$, direct `__uint128_t` modexp 대비 **`5.24×`** 가속) — 모든 64-bit MR 및 Miller–GRH 변형이 동일 커널 공유 |
| **Certified GRH Bound** | `grh_bound_u64` / `grh_bound_mpz`: outward-rounded `long double` interval(`ln_mpz_interval`) 빠른 경로 + 경계(`~10⁻¹⁶`)에서 명시적 보수 오차 한계(`loss_bits`) 기반 Lindemann–Weierstrass 보장 적응형 정밀도 `mpf_t` tie-breaker(`grh_bound_ge_mpf`, [include/miller_grh.hpp](../include/miller_grh.hpp)) |
| **Timing & Dispersion** | PRNG(`MpzRng`) 초기화를 타이밍 구간 밖으로 분리하고 `15 ms` 미만 소규모 배치 자동 반복 확대 및 상대 IQR `> 10%` 재측정 가드를 적용한 `std::chrono::steady_clock` 다중 반복 측정([src/benchmark.cpp](../src/benchmark.cpp)); 트랙별 중앙 relative IQR(`IQR / median`)은 **`0.35%–0.93%`**(Track 1 $K = 10^6$ 기준 **`0.93%`**, Track 2–4A **`0.35%–0.83%`**)로 측정 노이즈가 매우 낮음 |
| **Anti-Optimization** | 배치 합산 결과에 `do_not_optimize` 메모리 배리어 + ground-truth hit count 일치 검증 적용; 단건 반복 측정(Track 2 catalog)에 `opaque_input` read-write 레지스터 배리어로 LICM 차단 |
| **Reproducibility** | SplitMix64 파생 고정 시드 데이터셋([src/dataset_gen.cpp](../src/dataset_gen.cpp)), 단위 테스트 `test_primality` 10/10 및 `test_dataset_gen` 3/3 통과, raw CSV(`results/*.csv`) 및 zero-dependency SVG 생성기([scripts/plot_results.py](../scripts/plot_results.py)) 포함 |

---

## 2. Track 1 — Sieve of Eratosthenes vs. Point Primality Tests

Sieve of Eratosthenes는 $[0, N]$ 구간을 $O(N \log\log N)$ 시간·$N/16\text{ bytes}$ 공간에 전처리한 뒤 $O(1)$ bit lookup을 제공하고, point primality test(`MR_u32`, `MR_Sinclair7`, `Miller-GRH`)는 전처리 없이 질의당 $O(\text{polylog } N)$을 소모합니다. 총 소요 시간
$$T_{\text{Sieve}}(N, K) = T_{\text{build}}(N) + K \cdot t_{\text{sieve}}(N), \qquad T_{\text{algo}}(N, K) = K \cdot t_{\text{algo}}(N)$$
이 교차하는 **break-even query count**
$$K^*(N) = \left\lceil \frac{T_{\text{build}}(N)}{t_{\text{algo}}(N) - t_{\text{sieve}}(N)} \right\rceil$$
를 $K = 10^6$ 실측 per-query latency로부터 산출했습니다(원본 데이터: `results/track1_sieve.csv`, `results/track1_breakeven.csv`; $K = 10^6$ 구간 중앙 query relative IQR `0.93%`).

![Track 1 Sieve Crossover & Break-Even K*(N)](figures/track1_sieve_breakeven.svg)

### Break-Even Query Count $K^*(N)$ (`uniform / odd / primes`)

| Range $N$ | Sieve Build | Bitset RAM | Sieve Lookup (`uniform / odd / primes`) | $K^*$ vs `MR_u32` | $K^*$ vs `MR_Sinclair7` | $K^*$ vs `GRH_LLS` | $K^*$ vs `GRH_Bach` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $10^5$ | `0.0139 ms` | `6.11 KiB` | `2.54 / 0.70 / 0.71 ns` | 403 / 204 / 99 | 252 / 130 / 44 | 93 / 47 / 12 | 62 / 31 / 7 |
| $10^6$ | `0.1865 ms` | `61.0 KiB` | `2.56 / 0.76 / 0.74 ns` | 4,845 / 2,455 / 1,107 | 3,346 / 1,660 / 489 | 1,001 / 495 / 98 | 635 / 315 / 57 |
| $10^7$ | `1.9161 ms` | `610 KiB` | `2.55 / 0.78 / 0.77 ns` | 44,513 / 22,113 / 9,768 | 31,364 / 15,935 / 4,292 | 8,064 / 4,051 / 659 | 5,033 / 2,506 / 375 |
| $10^8$ | `22.394 ms` | `5.96 MiB` | `2.58 / 1.43 / 1.45 ns` | 474,011 / 237,019 / 99,813 | 349,567 / 172,970 / 44,773 | 76,999 / 38,635 / 5,316 | 47,069 / 23,572 / 3,012 |

### Microarchitectural & Algorithmic Analysis
1. **Cache Hierarchy vs. 50/50 Parity Branch Misprediction**:
   - `odd` 및 `primes` 워크로드에서는 `is_prime_unchecked(n)` 내부의 짝수 분기 `(n & 1) == 0`가 **0% taken**(100% 예측 성공)이므로 순수 메모리 계층 지연만 노출됩니다. Bitset이 L1/L2 캐시에 상주하는 $N \le 10^7$($\le 610\text{ KiB}$)에서는 `0.70–0.78 ns/query`(~1.3–1.4B queries/s)를 유지하다가, L3 캐시 영역인 $N = 10^8$(`5.96 MiB`)에서 `1.43–1.45 ns/query`로 약 `1.8–2.0×` 증가합니다.
   - 반면 `uniform` 워크로드에서는 짝수가 bitset 메모리를 전혀 읽지 않고 즉시 반환됨에도 질의당 `2.54–2.58 ns`로 $N$과 무관하게 약 `3.6×`($N = 10^5$ 기준) 더 느립니다. 이는 균등 난수 입력에서 `(n & 1) == 0`가 확률 $p = 0.5$의 최대 엔트로피 분기가 되어 약 50%의 질의마다 CPU **branch misprediction penalty**(~12–15 cycles)를 유발하기 때문입니다.
2. **Workload Distribution Effect on $K^*(N)$**:
   - `uniform → odd` 전환 시 point test에서 50% 짝수 즉시 기각이 사라져 평균 판정 시간이 약 `1.92–1.98×`(짝수 분기 루프 오버헤드 제외 시 이론치 `2×`) 증가하고 체 조회 지연도 `2.58 → 1.43 ns`로 낮아지므로, 모든 비교 알고리즘에서 $K^*$가 거의 정확히 절반(`474,011 → 237,019`, `1.98–2.02×` 감소)으로 줄어듭니다.
   - `primes` 워크로드는 모든 witness base를 끝까지 순회하는 worst case이므로 $N = 10^8$에서 `MillerGRH_LLS_Table`(`4.214 µs/prime`)은 단 **`5,316`회**(`0.0053%` of $N$) 질의만으로 체 전처리 시간(`22.39 ms`)을 넘어섭니다.
3. **Space-Time Asymptotic Boundary**:
   - $K^*(N) = \Theta\!\big(\frac{N \log\log N}{\text{polylog } N}\big)$으로 $N$에 거의 선형 비례해 커지며, 체의 메모리 또한 $N / 16\text{ bytes}$로 증가합니다. $N \gtrsim 10^{10}$($\ge 596\text{ MiB}$ RAM, 구축 수 초)부터는 체 구축 자체가 비실용적이므로 point primality test가 유일한 해법이 됩니다.

---

## 3. Track 2 — 64-bit Primality Algorithms (`32..64`-bit)

`32, 48, 60, 63, 64`-bit 다섯 구간에서 primes(`n = 2,000`, `AllIntegers`/`Miller_1976`은 `n = 500`), balanced semiprimes $p \cdot q$(`n = 2,000`), random odd composites(`n = 2,000`), adversarial pseudoprimes(`n = 126..265`: 3-factor Carmichael + base-2 SPRP + Arnault multi-base SPRP)를 공통 `Montgomery64` 커널 위에서 측정했습니다(원본 데이터: `results/track2_64bit.csv`).

![Track 2 64-bit Comparison](figures/track2_64bit_comparison.svg)

### 64-bit Per-Item Median Latency (`µs`, $n \in [2^{63}, 2^{64}-1]$)

| Algorithm | Primes (`µs`) | Prime Rel. IQR | Semiprimes (`µs`) | Odd Composites (`µs`) | Adversarial (`µs`, $n=265$) | 64-bit Prime Ratio |
|---|---:|---:|---:|---:|---:|---:|
| `MR_Sinclair7` (7 deterministic bases) | `1.215` | `0.05%` | `0.183` | `0.185` | `0.285` | `1.00×` |
| `MR_Primes12` (`{2..37}`, 12 primes) | `2.060` | `0.07%` | `0.186` | `0.183` | `0.312` | `1.70×` |
| `MillerGRH_LLS_Table` (mean `295.0` primes) | `50.331` | `0.65%` | `0.210` | `0.211` | `0.333` | **`41.42×`** |
| `MillerGRH_LLS_PerCallSieve` | `50.927` | `0.37%` | `1.237` | `1.218` | `1.314` | `41.91×` |
| `MillerGRH_Bach_Table` (mean `~538` primes) | `91.819` | `1.05%` | `0.208` | `0.208` | `0.333` | `75.56×` |
| `Miller_1976_Original_LLS` (PerfPow + GCD) | `76.082` | `0.09%` | `6.653` | `6.558` | `6.603` | `62.61×` |
| `MillerGRH_LLS_AllIntegers` (`~1,936` ints) | `328.944` | `0.87%` | `0.214` | `0.214` | `0.384` | `270.69×` |
| `MillerGRH_Bach_AllIntegers` (`~3,873` ints) | `656.697` | `0.27%` | `0.319` | `0.315` | `0.497` | `540.39×` |

*(참고: 32-bit 구간 $n \in [2^{31}, 2^{32}-1]$에서는 전용 3-base `MR_u32` `{2, 7, 61}`가 소수당 **`0.270 µs`**로 `MR_Sinclair7` `0.614 µs` 대비 `2.27×`, `MillerGRH_LLS_Table` `7.685 µs` [평균 `91.6` bases] 대비 `28.5×` 빠릅니다.)*

### Quantitative Verification Against Theory
1. **Linear Base-Count Proportionality**: 64-bit 구간 $n \in [2^{63}, 2^{64}-1]$에서 $B_{\text{LLS}} = \lfloor(\ln n)^2\rfloor \in [1906, 1967]$이므로 $\pi(B_{\text{LLS}}) \in [291, 297]$이며 표본 평균은 **`294.99`개**입니다. 실측 시간비 `50.331 / 1.215 = 41.42×`는 평균 기저 수 비율 `294.99 / 7 = 42.14×`와 **`1.7%` 이내**로 정합합니다(`MR_Primes12 / MR_Sinclair7 = 1.696×` 역시 $12 / 7 = 1.714\times$와 `1.1%` 이내 일치).
2. **Bach vs. LLS (`1.824×`, Sub-2× Density Effect)**: $B_{\text{Bach}} = \lfloor 2(\ln n)^2 \rfloor \in [3813, 3935]$는 상한이 정확히 2배이지만, Prime Number Theorem에 의해 $\ln(2B) > \ln B$만큼 소수 밀도가 완만히 감소하여 $\pi(B_{\text{Bach}}) \in [529, 546]$(중앙 `538`개)이 됩니다. 이론 기저 비 `538 / 295 = 1.824×`는 실측 지연 비 `91.819 / 50.331 = 1.824×`를 **0.1% 미만 오차**로 설명합니다.
3. **Prime-Base Reduction Speedup (Corollary 2.9)**: 모든 정수 $a \in [2, B]$를 검사하는 `AllIntegers` 대비 소수 $\ell \le B$만 검사하는 `PrimesOnly` 가속비는 `328.944 / 50.331 = 6.536×`로, 이론 기저 비율 $(1937 - 1) / 295 = 6.563\times$ ($\Theta(\ln\ln n)$)와 `0.4%` 이내로 일치합니다.
4. **Shared `PrimeTable` vs. `PerCallSieve`**: 64-bit 소수에서는 호출당 세그먼트 체 비용(`0.60 µs`)이 전체 `50.9 µs`의 `1.2%`에 불과하지만, 1기저 조기 종료가 일어나는 합성수·반소수에서는 체 구축 비용이 SPRP 본 연산(`0.21 µs`)보다 약 5배 커져 `1.22–1.24 µs`(**`5.8–5.9×` 지연 증가**)를 초래합니다.
5. **SPRP Refinement vs. Miller (1976) Original (Proposition 4.2 & Theorem 4.3)**: `x_r == n - 1` 시 `gcd` 생략 및 `x_r == 1` 조기 종료를 반영한 Miller(1976) 원형은 합성수에서도 Step 2 선행 `is_perfect_power_u64`($k = 2..63$ 이진 탐색) 비용 `~6.3 µs`를 고정 지불하여 **`31.2–31.6×`** 느리며, 소수에서도 매 제곱 단계의 `from_mont` + `std::gcd(x_r - 1, n)` 호출로 인해 **`1.51×`** 느립니다.

### Curated Adversarial Trace: Carmichael, Jaeschke & OEIS A014233

![Track 2 Adversarial OEIS Trace](figures/track2_adversarial_oeis.svg)

`results/track2_adversarial_detail.csv`(항목당 `5,000`회 `opaque_input` 반복 중앙값)는 결정론적 기저 선택의 대수적 미묘함을 세 가지로 보여 줍니다:
- **Classic Carmichael Numbers (`561, 1105, 1729, 41041`)**: 모든 서로소 기저에 대해 Fermat 판정 $a^{n-1} \equiv 1 \pmod n$을 통과하지만, 2-adic square-root 검사(SPRP)에서는 세 알고리즘 모두 **첫 번째 기저 `2` (`#1`)**에서 즉시 기각합니다(`MR`: `21–39 ns`; `GRH-LLS`: `grh_bound_u64`의 `std::log` 계산 포함 `57–81 ns`).
- **Jaeschke's 32-bit Pseudoprime `4,759,123,141` (`= 48781 × 97561`) — Empirical Proof that $S(n)$ Is Not a Subgroup**:
  `MR_u32`의 `{2, 7, 61}`을 속이는 최소 홀수 합성수인 이 표본에서 소수 기저를 순서대로 쓰는 `MR_Primes12`(`169.4 ns`)와 `MillerGRH_LLS`(`207.0 ns`)는 **2번째 기저 `p = 3`**에서 즉시 합성수로 판정합니다($3 \notin S(n)$). 반면 `MR_Sinclair7`(`316.6 ns`)은 `2`, `325 = 5²·13`뿐 아니라 **3의 배수인 합성 기저 `9375 = 3·5⁴`까지 strong liar로 통과**한 뒤 **4번째 기저 `28178`**에서야 기각합니다! 즉 $3 \notin S(n)$임에도 $3 \cdot 5^4 \in S(n)$이 성립하며, 이는 strong liar 집합 $S(n)$ 자체가 곱셈에 닫힌 부분군이 아니라는 [docs/theory.md](theory.md) §4.2 Remark(단, 진부분군 $G_n \supseteq S(n)$ 안에 포함되므로 소수 기저 환원은 항상 안전함)의 생생한 실증 사례입니다.
- **OEIS A014233 Prefix-Fooling Progression (`a1..a9`)**:
  초기 9개 소수 `{2..23}`을 모두 속이는 62-bit `a(9) = 3,825,123,056,546,413,051`은 우연히 10·11번째 소수 `29, 31`까지 동시에 속이므로($A014233(9) = A014233(10) = A014233(11)$), `MillerGRH_LLS`(`1,977 ns`)와 `MR_Primes12`(`2,008 ns`) 모두 **12번째 소수 `p = 37`**에서 약 `2.0 µs` 만에 합성수로 확정합니다(마찬가지로 `a(7) = a(8) = 341,550,071,728,321`은 `19`도 속여 9번째 소수 `p = 23`에서 `1,047–1,060 ns`에 기각). 반면 `MR_Sinclair7`은 큰 비순차 기저 `28178`(`#4`) 덕분에 `648 ns`에 조기 기각합니다.

---

## 4. Track 3 — Multi-Precision GMP Comparison (`128..1024`-bit)

64-bit를 초과하면 전수 검증된 소규모 고정 기저표가 존재하지 않으므로, 실무 표준인 **GMP Baillie–PSW**(`GMP_BPSW`: `mpz_probab_prime_p(n, 25)` — 소인수 trial division + base-2 SPRP + Selfridge Lucas + 추가 MR 1회), **Probabilistic Miller–Rabin**($k = 20$: false-positive $\le 4^{-20} \approx 9.1 \times 10^{-13}$, $k = 40$: $\le 4^{-40} \approx 8.3 \times 10^{-25}$), 그리고 **Deterministic Miller–GRH**를 `128, 256, 512, 1024`-bit 5개 입력 클래스에서 비교했습니다(원본 데이터: `results/track3_bigint.csv`).

![Track 3 Multi-Precision Comparison](figures/track3_bigint_comparison.svg)

### 4.1 Core Multi-Precision Per-Item Median Latency (`ms`)

| Bit-Width | Category (Sample Size $n$) | `GMP_BPSW` | `MR_Prob_k20` | `MR_Prob_k40` | `GRH_LLS` (Table) | `GRH_Bach` (Table) | `GRH_LLS` Mean / Max Bases |
|---:|---|---:|---:|---:|---:|---:|---:|
| **128-bit** | Primes (`150`) | **`0.0146 ms`** | `0.0451 ms` | `0.0905 ms` | `2.149 ms` | `3.952 ms` | `988.1 / 993` |
| | Semiprimes (`200`) | **`0.0024 ms`** | `0.0026 ms` | `0.0025 ms` | `0.0025 ms` | `0.0026 ms` | `1.00 / 1` |
| | Odd Composites (`200`) | **`0.00045 ms`** | `0.0025 ms` | `0.0025 ms` | `0.0026 ms` | `0.0026 ms` | `1.00 / 1` |
| | Chernick Carmichael (`40`) | `0.0038 ms` | `0.0026 ms` | `0.0026 ms` | **`0.0025 ms`** | `0.0028 ms` | `1.13 / 2` |
| | Arnault 6-SPRP (`40`)* | `0.0149 ms` | **`0.0033 ms`** | **`0.0033 ms`** | `0.0154 ms` | `0.0157 ms` | `7.00 / 7` |
| **256-bit** | Primes (`60`) | **`0.0511 ms`** | `0.1695 ms` | `0.3243 ms` | `27.874 ms` | `52.865 ms` | `3,379.4 / 3,388` |
| | Semiprimes (`100`) | `0.0086 ms` | `0.0086 ms` | `0.0086 ms` | **`0.0084 ms`** | `0.0083 ms` | `1.00 / 1` |
| | Odd Composites (`100`) | **`0.0017 ms`** | `0.0088 ms` | `0.0089 ms` | `0.0098 ms` | `0.0084 ms` | `1.00 / 1` |
| | Chernick Carmichael (`25`) | `0.0184 ms` | `0.0098 ms` | **`0.0096 ms`** | `0.0105 ms` | `0.0104 ms` | `1.28 / 3` |
| | Arnault 10-SPRP (`25`) | `0.0495 ms` | **`0.0107 ms`** | `0.0110 ms` | `0.0948 ms` | `0.0948 ms` | `12.00 / 15` |
| **512-bit** | Primes (`15`) | **`0.3106 ms`** | `0.8751 ms` | `1.7547 ms` | `529.63 ms` | `991.43 ms` | `11,807 / 11,807` |
| | Semiprimes (`100`) | `0.0399 ms` | `0.0463 ms` | `0.0448 ms` | **`0.0389 ms`** | `0.0390 ms` | `1.00 / 1` |
| | Odd Composites (`100`) | **`0.0069 ms`** | `0.0442 ms` | `0.0441 ms` | `0.0386 ms` | `0.0387 ms` | `1.00 / 1` |
| | Chernick Carmichael (`15`) | `0.0586 ms` | `0.0502 ms` | `0.0487 ms` | **`0.0442 ms`** | `0.0440 ms` | `1.13 / 2` |
| | Arnault 10-SPRP (`15`) | `0.1906 ms` | **`0.0591 ms`** | `0.0601 ms` | `0.5370 ms` | `0.5414 ms` | `12.20 / 14` |
| **1024-bit** | Primes (`3`, Bach `1`) | **`1.153 ms`** | `5.570 ms` | `11.149 ms` | **`12,421 ms`** | `23,387 ms` | `41,808 / 41,808` |
| | Semiprimes (`50`) | `0.248 ms` | `0.287 ms` | `0.287 ms` | **`0.245 ms`** | `0.243 ms` | `1.00 / 1` |
| | Odd Composites (`50`) | **`0.0295 ms`** | `0.286 ms` | `0.286 ms` | `0.239 ms` | `0.239 ms` | `1.00 / 1` |
| | Chernick Carmichael (`8`) | `0.330 ms` | `0.315 ms` | `0.337 ms` | **`0.279 ms`** | `0.276 ms` | `1.13 / 2` |
| | Arnault 10-SPRP (`10`) | `0.953 ms` | `0.401 ms` | **`0.381 ms`** | `3.449 ms` | `3.462 ms` | `12.30 / 15` |

\* `128-bit`에서는 3-factor Arnault 구성 $N = (2u+1)(2k_2 u+1)(2k_3 u+1)$의 CRT 주기 $4 k_2 k_3 \prod q$가 $2^{128/3}$ 탐색 폭을 초과하지 않도록 생성기([src/dataset_gen.cpp](../src/dataset_gen.cpp))가 목표 기저를 상위 소수부터 자동 절삭하여 6개 소수 `{2, 3, 5, 7, 11, 13}`을 속이는 **6-SPRP**를 생성하며, 따라서 모든 표본이 정확히 7번째 소수 `17`(`#7`)에서 기각됩니다(`256–2048`-bit는 `{2..29}` 10개 소수를 전부 속이는 **10-SPRP**).

### 4.2 Ablation Study: `AllIntegers` ($\Theta(\ln\ln n)$), `PerCallSieve`, & Miller 1976 (`128..1024`-bit)

| Bit-Width | `GRH_LLS` Table (Primes) | `GRH_LLS` AllIntegers (Primes) | Corollary 2.9 Speedup (Theory $(B-1)/\pi(B)$) | `GRH_LLS` PerCallSieve (Primes / Comp.) | `Miller_1976` Original (Primes / Arnault) |
|---:|---:|---:|---:|---:|---:|
| **64-bit** | `0.0503 ms` | `0.3289 ms` | **`6.54×`** (`6.56×`) | `0.0509 ms` (`+1.2%`) / `0.00122 ms` (`5.8×`) | `0.0761 ms` (`1.51×`) / `0.0066 ms` (`19.8×`) |
| **128-bit** | `2.149 ms` | `16.967 ms` | **`7.90×`** (`7.93×`) | `2.158 ms` (`+0.4%`) / `0.0047 ms` (`1.8×`) | `2.259 ms` (`1.05×`) / `0.0166 ms` (`1.08×`) |
| **256-bit** | `27.874 ms` | `261.833 ms` | **`9.39×`** (`9.29×`) | `28.524 ms` (`+2.3%`) / `0.0158 ms` (`1.6×`) | `30.332 ms` (`1.09×`) / `0.0964 ms` (`1.02×`) |
| **512-bit** | `529.63 ms` | — | *(10.7× theory)* | `527.33 ms` (`-0.4%`*) / `0.0735 ms` (`1.9×`) | — |
| **1024-bit** | `12,421 ms` | — | *(12.0× theory)* | `12,323 ms` (`-0.8%`*) / — | — |

\* `512..1024`-bit 소수에서는 호출당 세그먼트 체 비용(`B ≤ 5.0×10⁵`, `< 0.1 ms`)이 전체 `mpz_powm` 실행 시간의 `0.01%` 미만이어서 trial 간 측정 분산 범위 안에 흡수됩니다(반면 1기저 조기 종료되는 composites에서는 체 비용이 직접 노출되어 `1.6×–1.9×` 느려짐). 또한 `Miller_1976` 원형에 `x_r == n - 1` 시 `gcd` 생략 및 `x_r == 1` 조기 종료를 적용하면 `128..256`-bit에서는 `is_perfect_power_mpz`와 소수 회의 `mpz_gcd` 오버헤드만 남아 `GRH_LLS` 대비 `1.02×–1.09×` 수준으로 수렴합니다.

### Four Key Algebraic & Performance Insights
1. **Growing $\Theta(\ln\ln n)$ Gain of Prime-Base Reduction**: `AllIntegers / PrimesOnly` 실측 가속비가 `64b (6.54×) → 128b (7.90×) → 256b (9.39×)`로 단조 증가하여, $\ln B \approx 2\ln\ln n$에 비례해 정수 기저 대비 소수 기저 절감폭이 커진다는 PNT + Corollary 2.9 예측(`6.56× → 7.93× → 9.29× → 10.66× → 12.05×`)을 정량적으로 확증합니다.
2. **Composite & Chernick Carmichael Scaling After Isolating `MpzRng` Setup (`Parity at 128–256b → 9–17% Advantage at 512–1024b`)**:
   - **Semiprimes & Odd Composites (`13–16%` faster at 512–1024-bit)**: `MpzRng` 초기화 비용을 타이밍 루프 밖으로 이동한 후 `128–256`-bit(`2–4` limbs)에서는 두 알고리즘이 거의 동등(`128b`: `0.0025–0.0026 ms`)하나, `512–1024`-bit(`8–16` limbs)로 갈수록 첫 라운드(`1.00` base)에서 즉시 기각하는 `Miller-GRH`(`1024b`: `0.239–0.245 ms`)가 `MR_Prob_k40`(`0.286–0.287 ms`)보다 `15–16%` 빠릅니다. 이는 `MR_Prob`가 라운드마다 full-width 난수 생성(`mpz_urandomm`)과 $L$-limb 기저에 대한 `mpz_powm` odd-power 윈도우 전처리 비용을 지불하는 반면, `Miller-GRH`의 첫 기저 `2`는 1-limb 상수이기 때문입니다.
   - **Chernick Carmichael Numbers $n = (6m+1)(12m+1)(18m+1)$ (`~4%` diff at 128b, `9–17%` faster at 512–1024b)**: $t := v_2(m) \ge 0$으로 두면 세 소인수의 2-adic valuation은
     $$v_2(p_2 - 1) = v_2(12m) = t + 2 \;>\; v_2(p_1 - 1) = v_2(p_3 - 1) = t + 1$$
     입니다. Monier(1980)의 strong-liar 계수 공식에 의해 Carmichael 수 $n = p_1 p_2 p_3$($k_{\min} = t + 1$)의 strong liar 비율은 정확히
     $$\frac{|S(n)|}{\varphi(n)} = \frac{1 + \dfrac{2^{3(t+1)} - 1}{2^3 - 1}}{2^{(t+1)+(t+2)+(t+1)}} = \frac{8^{t+1} + 6}{14 \cdot 8^{t+1}} = \frac{1}{14} + \frac{3}{7 \cdot 8^{t+1}} \le \frac{1}{8}$$
     입니다($t = 0$일 때 $1/8 = 12.5\%$, $t = 1$일 때 $5/64 \approx 7.81\%$, $t \to \infty$일 때 $1/14 \approx 7.14\%$). 따라서 균등 무작위 기저를 뽑는 `MR_Prob`의 기대 라운드 수는 **$\approx 1.08\text{–}1.14$회**이며, 결정론적 첫 기저 `2` 또한 (a) $m$이 홀수($t = 0$, 표본의 $\sim 50\%$)이면 $p_2 = 12m + 1 \equiv 5 \pmod 8 \implies \left(\frac{2}{p_2}\right) = -1$에 의해 $\mathrm{ord}_{p_2}(2^d) = 4 \nmid 2 \ge \mathrm{ord}_{p_{1,3}}(2^d)$가 되어 **100% 첫 기저에서 탈락**하고, (b) $2 \parallel m$($t = 1$, 표본의 $\sim 25\%$)일 때만 $p_{1,3} \equiv 5 \pmod 8$(위수 $4$) 및 $p_2 \equiv 1 \pmod 8$ 중 $2^{(p_2-1)/4} \equiv -1 \pmod{p_2}$인 절반($\sim 1/8$, $4 \mid m$ 고차 일치 소량 포함)이 기저 `3`으로 넘어가 실측 평균 기저 수가 **`1.125–1.28`개**에 머뭅니다. 여기서 Carmichael 수는 서로소인 `MR_Prob` 랜덤 기저와 `Miller-GRH`의 기저 $a = 2$ **모두** $a^{n-1} \equiv 1 \pmod n$($s = v_2(n-1) \ge 3$)을 만족하여 동일한 post-`powm` 반복 제곱 루프를 수행하므로(두 알고리즘 모두 일반 반소수 대비 `~10–17%` 지연 증가), 두 알고리즘 **사이의** 속도 비율은 일반 반소수와 동일하게 순수 기저 샘플링·윈도우 전처리 비용과 표본별 평균 기저 수에 의해서만 결정됩니다: 실제로 `MpzRng` 수정 후 `128`-bit에서는 `0.0025` vs `0.0026 ms`로 사실상 동등하고, `256`-bit에서는 평균 `1.28` 기저를 소모한 `Miller-GRH`(`0.0105 ms`)가 `MR_Prob`(`0.0096–0.0098 ms`)보다 소폭 느리며, multi-limb 윈도우 전처리 비중이 커지는 `512–1024`-bit(평균 `1.13` 기저)에서는 `Miller-GRH`가 **`9–17%`**(`1024b`: `0.279` vs `0.315–0.337 ms`) 우위를 보입니다.
3. **Counter-Inversion on Arnault 6/10-SPRP (`4.7–9.1×` Advantage for Randomization)**:
   `{2..13}`(128b) 또는 `{2..29}`(256–1024b)의 모든 Legendre symbol을 일치시켜 구성한 Arnault SPRP 앞에서는 고정 소수 순서를 따르는 `Miller-GRH`가 `7`개(128b, `0.0154 ms`) 또는 평균 `12.0–12.3`개(256–1024b, 1024b `3.449 ms`)의 기저를 강제로 소모하지만, `[2, n - 2]`에서 무작위로 뽑는 `MR_Prob_k40`(`128b`: `0.0033 ms`, `1024b`: `0.381 ms`)은 적대적 함정을 첫 라운드에서 무력화합니다.
4. **`GMP_BPSW` (`mpz_probab_prime_p(n, 25)`) Baseline Behavior Across All Five Classes**:
   GMP `6.3.0`의 `mpz_probab_prime_p(n, 25)`는 소규모 소인수 trial division 후 Baillie–PSW(base-2 SPRP + Selfridge Lucas)와 추가 MR `1`회(`reps - 24`)만 수행하므로, 1024-bit **소수**에서 약 4회 modexp 상당인 **`1.153 ms`**(`MR_Prob_k40` 대비 **`9.7×`**, `GRH_LLS` 대비 **`10,777×`** 고속)에 완료됩니다. 또한 **random odd composites**에서는 내장 trial division이 `mpz_powm` 진입 전에 대부분을 걸러내 **`0.0295 ms`**(`GRH_LLS` 대비 `8.1×` 고속)를 기록하고, 작은 소인수가 없는 **semiprimes**에서는 base-2 기각 경로를 타므로 `GRH_LLS`와 거의 일치(`0.248` vs `0.245 ms`)하며, base-2를 속이는 **Arnault 10-SPRP**는 직후 Selfridge Lucas 단계에서 **`0.953 ms`**(`GRH_LLS` 대비 `3.6×` 고속)에 확정 기각합니다.

---

## 5. Track 4 — Empirical Verification of $O((\ln n)^4)$ Scaling & Very Large Numbers (`64..16,384`-bit)

[docs/theory.md](theory.md) §5.2에 의해 worst-case(소수 입력) 소수 기저 `Miller-GRH`의 비트 시간 복잡도는
$$T_{\text{GRH}}(n) = \Theta\!\Big(\underbrace{\pi\big((\ln n)^2\big)}_{\Theta(\ln^2 n / \ln\ln n)} \cdot \underbrace{b}_{\Theta(\ln n)} \cdot M(b)\Big)$$
입니다. 구간별 유효 모듈러 곱셈 비용을 $M_{\text{eff}}(b) \sim b^{\gamma_{\text{eff}}(b)}$로 두면 전체 log-log 기울기 $\alpha(b)$는 정확히 다음 합으로 분해됩니다:
$$\alpha(b) := \frac{d \ln T_{\text{GRH}}}{d \ln(\ln n)} = \underbrace{\alpha_{\pi}(b)}_{\approx\, 2 - 1/\ln\ln n} + \underbrace{1}_{\text{exponent bits}} + \underbrace{\gamma_{\text{eff}}(b)}_{\text{effective mod-mul exponent}}.$$

![Track 4 O((ln n)^4) Scaling Verification](figures/track4_scaling_ln4.svg)

### 5.1 Dense Measured Prime Scaling Ladder (`64..1536`-bit, `results/track4_scaling.csv`)

| Bits $b$ (Limbs) | Sample $n$ | Mean $\ln n$ | $\pi(B_{\text{LLS}})$ | `GRH_LLS` Median (`ms`, Rel. IQR) | `MR_40` Median (`ms`) | `GRH` / Base (`µs`) | $T / (\ln n)^4$ (`ns`) | $T / \frac{(\ln n)^5}{\ln\ln n}$ (`ps`) | Local $\alpha_{\text{GRH}}$ | Local $\gamma_{\text{eff}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `64` (`1`) | `50` | `44.03` | `295` | `0.0872` (`0.29%`) | `0.0130` | `0.296` | `0.0232` | `1.995` | — | — |
| `96` (`2`) | `40` | `66.19` | `599` | `0.8205` (`0.16%`) | `0.0579` | `1.370` | `0.0427` | `2.708` | `5.50`* | `2.76`* |
| `128` (`2`) | `30` | `88.46` | `992` | `2.1554` (`1.11%`) | `0.0896` | `2.173` | `0.0352` | `1.784` | `3.33` | `0.59`† |
| `192` (`3`) | `20` | `132.82` | `2,032` | `8.9897` (`0.12%`) | `0.1793` | `4.424` | `0.0289` | `1.063` | `3.51` | `0.75`† |
| `256` (`4`) | `15` | `177.21` | `3,385` | `28.381` (`0.41%`) | `0.3401` | `8.384` | `0.0288` | `0.841` | `3.99` | `1.22` |
| `384` (`6`) | `8` | `265.83` | `7,003` | `148.26` (`0.72%`) | `0.8637` | `21.17` | `0.0297` | `0.624` | `4.08` | `1.28` |
| `512` (`8`) | `6` | `354.64` | `11,799` | `522.56` (`0.50%`) | `1.7568` | `44.29` | `0.0330` | `0.547` | `4.37` | `1.56` |
| `768` (`12`) | `3` | `532.00` | `24,681` | `3,066.2` (`1.13%`) | `4.9480` | `124.2` | `0.0383` | `0.452` | `4.36` | `1.54` |
| `1024` (`16`) | `2` | `709.40` | `41,780` | `12,203` (`0.28%`) | `11.694` | `292.1` | `0.0482` | `0.446` | `4.80` | `1.97` |
| `1536` (`24`) | `1` | `1063.98` | `88,036` | `77,332` (`0.15%`) | `34.322` | `878.4` | `0.0603` | `0.395` | `4.55` | `1.72` |

\* `64 → 96`-bit는 1-limb → 2-limb GMP 전환 고정비가 포함되므로 OLS 회귀는 multi-limb 구간 `128..1536`-bit에서 수행했습니다.
† `96 → 128`-bit는 둘 다 정확히 **2개의 64-bit limb**(`GMP_NUMB_BITS == 64`)를 사용하므로 limb 수가 증가하지 않고, `mpz_powm` 호출당 고정 오버헤드(`~0.8 µs`)가 $b$에 상각되면서 겉보기 국소 기울기 $\gamma_{\text{eff}}$가 일시적으로 `1.0` 미만(`0.59, 0.75`)으로 나타나는 **limb-quantization & setup-amortization 효과**입니다(정보이론적 곱셈 하한 $\gamma \ge 1$ 위배가 아님).

- **Exact Additive OLS Decomposition (`128..1536`-bit)**:
  - **`Miller-GRH (LLS)` Total**: $\alpha = \mathbf{4.2470}$ ($R^2 = \mathbf{0.9980}$)
  - **Prime Base Count $\pi((\ln n)^2)$**: $\alpha_\pi = \mathbf{1.8043}$ ($R^2 = \mathbf{0.9999}$) — 해석적 기울기 $\frac{d \ln(x / \ln x)}{d \ln(\ln n)} \approx 2 - \frac{1}{\ln\ln n} \in [1.78, 1.86]$과 소수점 둘째 자리까지 일치
  - **Per-Base SPRP Cost**: $\alpha_{\text{base}} = \mathbf{2.4428}$ ($R^2 = \mathbf{0.9949}$, 평균 $\gamma_{\text{eff}} = 1.4428$) $\implies \alpha_\pi + \alpha_{\text{base}} = 1.8043 + 2.4428 \approx \mathbf{4.2470}$
  - **`MR_Prob_k40` Total**: $\alpha_{\text{MR40}} = \mathbf{2.4251}$ ($R^2 = \mathbf{0.9948}$) — 고정 $k = 40$ 기저이므로 $\alpha_{\text{base}}$와 일치하며, `Miller-GRH`와의 차수 격차 `4.2470 - 2.4251 = 1.8219`가 정확히 $\pi(B)$ 증가분입니다.
  - **Dual-Bound Sandwich**: 표 5.1의 두 정규화 열을 보면 classical schoolbook 정규화 값 $T / \big((\ln n)^5 / \ln\ln n\big)$(`ps` = $10^{-3}\text{ ns}$)은 `96`-bit 이후 **`2.708 → 0.395 ps`**(표 5.2의 `16,384`-bit까지 **`0.148 ps`**)로 엄격히 단조 감소하여 점근 복잡도가 $o(\ln^5 n / \ln\ln n)$임을 실증합니다. 반면 $T / (\ln n)^4$는 초기 limb 전환·고정비 상각 구간(`96 → 256`-bit: `0.0427 → 0.0288 ns`)을 지나 `256`-bit 이후 Pre-FFT 구간에서 $\gamma_{\text{eff}} > 1$에 의해 **`0.0288 → 0.0603 ns`**(`16,384`-bit 투영 **`0.180 ns`**)로 단조 상승하며, 곱셈 비용이 $M(b) = \Theta(b \log b)$에 도달해 $\ln\ln n$ 인자가 상쇄되는 수만 bit 이상의 FFT 영역 진입 전까지는 상수로 수렴하지 않습니다.

### 5.2 Very Large Numbers & Three-Regime `mpz_powm` Analysis (`2048..16,384`-bit, `results/track4_very_large.csv`)

`2048..16,384`-bit에서는 `MR_Prob_k20/40` 전 카테고리와 semiprimes·composites·prime squares $p^2$·2048-bit Carmichael/Arnault SPRP에 대한 `Miller-GRH (LLS)`를 **전부 실측(live)**하고, 수 시간~수십 일이 소요되는 소수 최악 실행 시간은 `large_table`에서 등간격 샘플링한 소수 기저의 실측 비용(`mpz_is_divisible_u64` + single-limb SPRP `per_base_us`)에 정확한 $\pi(\lfloor(\ln n)^2\rfloor)$를 곱해 산출했습니다(국소 기울기 기준 역시 Track 4A와 동일한 `mean_ln_n`으로 통일).

| Bits $b$ (Limbs) | $\pi(B_{\text{LLS}})$ | `MR_40` Primes (Live) | `GRH_LLS` Live Non-Primes (Semiprimes / Comp. / $p^2$) | `GRH` / Base (`per_base_us`) | `MR_40` / Base (Cross-Check) | `GRH_LLS` Primes (Projected) | $T / \frac{(\ln n)^5}{\ln\ln n}$ (`ps`) | Local $\gamma_{\text{eff}}$ | Local $\alpha_{\text{GRH}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **2048** (`32`) | `149,854` | `76.21 ms` | `1.61–1.69 ms` (`1`b, incl. Carm.); Arnault: `20.68 ms` (`11`b) | `1.915 ms` | `1.905 ms` (`0.5%`) | `287.0 s` (`4.8 min`) | `0.362` | `1.71`* | `4.56`* |
| **3072** (`48`) | `317,976` | `238.1 ms` | `4.98–5.28 ms` (`1` base, incl. $p^2$) | `6.132 ms` | `5.952 ms` (`2.9%`) | `1,950 s` (`32.5 min`) | `0.342` | `1.87` | `4.72` |
| **4096** (`64`) | `543,549` | `553.2 ms` | `11.39–12.58 ms` (`1` base, incl. $p^2$) | `13.19 ms` | `13.83 ms` (`4.8%`) | `7,171 s` (`1.99 hr`) | `0.309` | `1.66` | `4.53` |
| **8192** (`128`) | `1,987,672` | `2.783 s` | `61.35–64.65 ms` (`1` base, incl. $p^2$) | `71.16 ms` | `69.57 ms` (`2.2%`) | `141,445 s` (`39.3 hr`) | **`0.207`** | **`1.43`** | **`4.30`** |
| **16384** (`256`) | `7,322,816` | `16.35 s` | `352.7–359.8 ms` (`1` base, incl. $p^2$) | `409.0 ms` | `408.7 ms` (`0.1%`) | `3.00 × 10⁶ s` (`34.7 d`) | **`0.148`** | **`1.52`** | **`4.40`** |

\* `2048`-bit의 국소 $\gamma_{\text{eff}} = 1.71, \alpha_{\text{GRH}} = 4.56$은 `1536`-bit 실측값(`878.4 µs/base`, `77.33 s`)과 `2048`-bit 구간 사이의 `mean_ln_n` 기준 연결 기울기입니다.

1. **Projection Calibration (`0.07%–4.83%` Cross-Kernel Discrepancy)**:
   독립적으로 실측된 `MR_Prob_k40`의 기저당 시간(`MR_40 / 40`)과 `Miller-GRH` 투영에 사용된 등간격 샘플링 기저당 시간(`mpz_is_divisible_u64` + `is_sprp_u64`)은 `2048..16,384`-bit 전 구간에서 **`0.07%–4.83%` 이내**(`16,384`-bit에서 `0.07%`)로 일치합니다. 또한 `3072..16,384`-bit **prime squares $n = p^2$**가 별도의 완전거듭제곱 판별 없이 모두 첫 기저 `2`에서 `5.28–359.8 ms` 만에 즉시 기각되어 Theorem 4.3 Case A(비제곱인수 합성수의 $G_n \subsetneq (\mathbb{Z}/n\mathbb{Z})^*$ 포함성)를 초대형 구간에서도 실증했습니다.
2. **Three Physical Regimes of GMP `mpz_powm` Scaling**:
   - **Regime I (`96–384` bits, `2–6` limbs)**: 64-bit limb 양자화(`96b`와 `128b` 모두 `2` limbs)와 `mpz_powm` 고정 진입 오버헤드 상각으로 인해 국소 $\gamma_{\text{eff}}$가 `0.59 → 1.28`로 상승합니다.
   - **Regime II (`768–4096` bits, `12–64` limbs)**: 순수 `mpz_mul`은 ~20–24 limbs 부근에서 Karatsuba($\gamma \approx 1.585$)로 진입하지만, `mpz_powm` 내부의 Montgomery reduction이 `REDC_2_TO_REDC_N_THRESHOLD` 이전까지 **quadratic `mpn_redc_1` / `mpn_redc_2` ($O(L^2)$)**를 사용하므로 유효 지수가 $\gamma_{\text{eff}} \in [1.54, 1.97]$, $\alpha \in [4.36, 4.80]$의 준이차(near-quadratic) 고원을 형성합니다.
   - **Regime III (`8192–16384` bits, `128–256` limbs)**: `4096 → 8192`-bit(`64 → 128` limbs) 경계에서 Montgomery reduction이 **sub-quadratic `mpn_redc_n`**(Mulders/Toom 기반)으로 전환되고 Toom-3 다항식 곱셈 및 더 넓은 $k$-ary sliding window가 결합되면서 $\gamma_{\text{eff}}$가 **`1.43–1.52`**(2-octave 평균 `1.48`), 전체 $\alpha$가 **`4.30–4.40`**(2-octave 평균 `4.35`)로 뚜렷하게 하락하며 $T / (\ln^5 n / \ln\ln n)$도 `0.309 → 0.148 ps`로 절반 이하로 떨어집니다. 수만 비트 이상의 Schönhage–Strassen / Harvey–van der Hoeven FFT 영역($\gamma \to 1^+$)에서 $\log b$와 $\frac{1}{\ln\ln n}$이 상쇄되어 순수 $O((\ln n)^4)$($\alpha \to 4$)에 수렴하는 메커니즘과 완전히 부합합니다.

---

## 6. Track 5 — Deterministic-vs-Deterministic Comparison (24..128-bit)

확률적 오차가 없는 **Deterministic** 소수 판정 알고리즘 사이의 실증적 위치 관계를 규명하기 위해, `24, 32, 40, 48, 56, 64, 96, 128`-bit 전 구간의 소수 입력에서 고정 기저 `MR_Sinclair7`($n < 2^{64}$ 무조건적 결정론), GRH 조건부 다항 시간 `MillerGRH_LLS_Table`, 무조건적 지수 시간 `Trial_Division`($O(\sqrt{n})$), 무조건적 다항 시간 Schoolbook `AKS`를 동일 환경에서 비교했습니다(원본 데이터: `results/track5_deterministic.csv` `28`행, 실행 로그: `results/bench_track5_log.txt` — 총 실행 시간 **`450.92 s`**, 경고 **`0`건**, 상대 IQR `> 10%` 행 **`0`건**, 최대 상대 IQR `128-bit MillerGRH_LLS_Table` **`9.07%`**).

| Bit-Width | `MR_Sinclair7` (`vs. GRH`) | `MillerGRH_LLS_Table` | `Trial_Division` (`Mode`, `vs. GRH`) | `AKS` Total (`Mode`) | `AKS` `(r, l_max, per_round_ms)` | `Miller-GRH` vs. `AKS` |
|---:|---:|---:|---:|---:|---:|---:|
| **24-bit** | `0.00041 ms` (`8.50×` 빠름) | `0.00347 ms` | `0.00173 ms` (`measured`, TD `2.00×` 빠름) | `10.83 s` (`measured`) | `r=569, l_max=563, 19.23 ms/round` | **`3.12×10^6×`** 우위 |
| **32-bit** | `0.00052 ms` (`13.15×` 빠름) | `0.00679 ms` | `0.02401 ms` (`measured`, GRH **`3.54×`** 우위) | `88.52 s` (`measured`*) | `r=1009, l_max=994, 89.05 ms/round` | **`1.30×10^7×`** 우위 |
| **40-bit** | `0.00070 ms` (`20.49×` 빠름) | `0.01436 ms` | `0.44517 ms` (`measured`, GRH **`31.0×`** 우위) | `9.21 min` (`projected`) | `r=1613, l_max=1598, 345.89 ms/round` | **`3.85×10^7×`** 우위 |
| **48-bit** | `0.00084 ms` (`28.06×` 빠름) | `0.02364 ms` | `7.102 ms` (`measured`, GRH **`300.5×`** 우위) | `33.0 min` (`projected`) | `r=2293, l_max=2289, 864.77 ms/round` | **`8.37×10^7×`** 우위 |
| **56-bit** | `0.00098 ms` (`36.48×` 빠름) | `0.03578 ms` | `104.77 ms` (`measured`, GRH **`2,928×`** 우위) | `1.66 hr` (`projected`) | `r=3119, l_max=3109, 1,926.29 ms/round` | **`1.67×10^8×`** 우위 |
| **64-bit** | `0.00113 ms` (`45.70×` 빠름) | `0.05144 ms` | `1.70 s` (`projected`, GRH **`33,032×`** 우위) | `4.80 hr` (`projected`) | `r=4057, l_max=4052, 4,263.33 ms/round` | **`3.36×10^8×`** 우위 |
| **96-bit** | N/A (`>2^64`) | `0.823 ms` | N/A | `5.12 days` (`projected`*) | `r=9137, l_max=9123, 48,526.30 ms/round` | **`5.38×10^8×`** 우위 |
| **128-bit** | N/A (`>2^64`) | `2.224 ms` | N/A | `48.12 days` (`projected`*) | `r=16333, l_max=16325, 254,657.04 ms/round` | **`1.87×10^9×`** 우위 |

\* `32-bit AKS`(전수 실측 `88.5 s`), `96-bit AKS`(1라운드 실측 `48.5 s`), `128-bit AKS`(1라운드 실측 `254.7 s`)는 실행 시간상 single-trial로 측정되어 CSV(`results/track5_deterministic.csv`)에 `iqr_ms = 0`으로 기록되었습니다(표의 AKS `projected`는 CSV의 `projected_from_poly_round`, 즉 다항식 합동 1라운드 실측 비용 $\times\, \ell_{\max}$ 투영입니다).

### 6.1 Scaling & Cross-Track Verification
1. **Schoolbook AKS Scaling ($O((\ln n)^7)$ & `mpz_t` Transition)**:
   - $\mathrm{ord}_r(n) > (\log_2 n)^2$ 조건으로 선정된 $r \in \{569, 1009, 1613, 2293, 3119, 4057, 9137, 16333\}$은 전 구간에서 모두 **Prime Number**($\varphi(r) = r - 1$)이며 $r \propto b^{2.006}$으로 증가합니다.
   - `24..64`-bit 총시간의 log-log 회귀 지수는 **$\alpha_{\text{AKS}} \approx 7.51$**로, $\ell_{\max} = \lfloor \sqrt{\varphi(r)} \log_2 n \rfloor = \Theta(b^2)$ 라운드 $\times$ $O(b)$ 거듭제곱 단계 $\times$ 차수 $r$ 다항식 링의 이차 곱셈 $O(r^2) = O(b^4)$이 결합된 Schoolbook AKS 이론 복잡도 $O((\ln n)^7)$에 부합합니다.
   - 정규화 라운드 비용 `per_round_ms / (b · r^2)`는 `24..64`-bit에서 **`2.48~4.05 ns`**를 유지하다가 `96-bit` **`6.05 ns`**, `128-bit` **`7.46 ns`**로 상승하여, 64-bit 경계를 넘어 `mpz_t` 다배장 연산으로 전환되는 코드 경로와 정확히 일치합니다.
2. **Trial Division Step Ratio (`16.0×` per `+8`-bit)**:
   - 비트 폭이 `+8`-bit 늘어날 때 $\sqrt{n}$ 상한 증가에 따른 이론 비율 `16.0×` 대비, `24 → 32 → 40 → 48 → 56 → 64`-bit 실측/투영 단계별 비율은 **`13.87× / 18.54× / 15.95× / 14.75× / 16.22×`**로 일치합니다.
3. **Track 2/3 Cross-Track Verification**:
   - 독립 측정된 Track 5의 `MillerGRH_LLS_Table` 중앙값은 Track 2/3 대비 `48-bit` **`+2.8%`**, `64-bit` **`+2.2%`**(`51.44 µs` vs. `50.33 µs`), `128-bit` **`+3.5%`**(`2.224 ms` vs. `2.149 ms`) 편차로 오차 범위 내에서 일치합니다.

### 6.2 Positioning vs. Modern Unconditional Provers (APR-CL & ECPP)

본 벤치마크 범위 밖의 현대 Unconditional Prover로는 **APR-CL**(복잡도 $(\ln n)^{O(\ln\ln\ln n)}$, Cyclotomic Field 연산 필요, Certificate 없음; 대표 구현체 `PARI/GP`·`FLINT`·`mpz_aprcl`)과 **ECPP**(경험적 복잡도 Heuristic $\tilde{O}((\ln n)^4)$, Elliptic Curve 및 Class Polynomial 계산 필요, 독립 검증 가능한 Primality Certificate 출력; 대표 구현체 `Primo`·`FLINT`)가 존재합니다. 이들은 Schoolbook `AKS`와 달리 큰 비트 영역에서도 실용적인 시간 안에 무조건적 소수성 증명을 완료하지만, 고도의 대수적 수체·타원곡선 산술 스택과 수천 줄 이상의 복잡한 구현을 필요로 합니다. 따라서 본 프로젝트에서 `Miller-GRH`가 갖는 의의는 "세계 최고속 Primality Test"가 아니라, (1) 핵심 로직 수십 줄의 극단적 구현 단순성과 속도 사이의 **Pareto Frontier**를 규명하고, (2) 2026년 GRH 증명 이후 반세기 묵은 실용성 질문에 대한 재현 가능한 정량적 실증을 제시하는 데 있습니다.

---

## 7. Practical Decision Matrix, Limitations & Reproduction

### 7.1 Algorithm Selection Guide

| Target Scenario | Recommended Algorithm | Empirical & Theoretical Rationale |
|---|---|---|
| $[0, N]$ ($N \le 10^8$) 대량 반복 질의 ($K > K^*(N)$) | **Segmented Bitset Sieve** | $N = 10^8$ 전처리 `22.39 ms` / `5.96 MiB`, 이후 질의당 `0.70–2.58 ns` (`3.9×10⁸ – 1.4×10⁹` q/s) |
| $n < 2^{64}$ 단건/소량 판정 ($n < 2^{32}$ 포함) | **Deterministic MR** (`MR_u32` / `MR_Sinclair7`) | GRH 가정 없이 **100% 무조건적 결정론적** 보장; 32-bit 소수 `0.27 µs`, 64-bit 소수 `1.22 µs` |
| $128 \sim 16{,}384$-bit 암호학·대수 실무 판정 | **`GMP_BPSW` / Probabilistic MR ($k = 40$)** | 1024-bit 소수에서 `GMP_BPSW` `1.15 ms`(`GRH` 대비 `10,777×`), `MR_Prob_k40` `11.1 ms`(오차 $\le 4^{-40} < 10^{-24}$, Arnault 함정 면역) |
| GRH 하에서 **결정론적 다항 시간 증명**이 필요한 연구·검증 | **Miller–GRH (`LLS` + `PrimeTable`)** | Worst-case $O((\ln n)^4)$ 보장(무조건적 AKS $\tilde{O}(\ln^6 n)$ 대비 2차수 우위); `512+`-bit 일반 합성수·카마이클 수는 1-limb 기저 조기 기각으로 `MR_Prob`보다 `9–17%` 고속 |

### 7.2 Methodological Caveats & Threats to Validity
1. **High-Bit Prime Sample Size**: `1024-bit Bach`(`23.4 s/prime`)와 `1536-bit LLS`(`77.3 s/prime`, `warmups = 1, trials = 3`)는 실행 시간 제약상 $n = 1$로 측정되었습니다. 단, 소수 입력은 조기 종료 없이 항상 정확히 $\pi(B)$개의 기저를 순회하므로 입력 소수 간 연산량 분산이 본질적으로 매우 작습니다(실제 relative IQR `0.08%–0.28%`).
2. **Projected Prime Runtime at `2048–16,384`-bit**: 소수 최악 실행 시간은 `large_table`에서 $B_{\text{LLS}}$까지 등간격 표본화한 소수 기저들의 실측(`mpz_is_divisible_u64` + `is_sprp_u64`) 중앙값 $\times \pi(B)$ 투영치입니다. 큰 기저 $\ell \le B \le 1.29 \times 10^8$에서도 $\ell$은 여전히 단일 64-bit limb이므로 연산 경로가 동일하며, full-width 기저를 쓰는 실측 `MR_Prob_k40 / 40`과의 교차 오차는 전 구간 `0.07%–4.83%`(`16,384`-bit `0.07%`)로 검증되었습니다.
3. **Sub-10 µs Timer & Scheduling Jitter**: `15 ms` 미만 소규모 배치에는 자동 반복 확대 및 상대 IQR `> 10%` 재측정 가드를 적용했으며, $K = 1{,}000$ 단발 체 조회(`~1 µs`)의 잔여 스케줄링 노이즈를 배제하기 위해 모든 $K^*(N)$ 도출은 $K = 10^6$(중앙 query relative IQR `0.93%`) 점근 처리율을 기준으로 수행했습니다.

### 7.3 Reproduction Commands
```bash
# 1. Release 빌드 및 정확성 단위 테스트 (10 + 3 suites; 사전 요구사항: C++20 컴파일러, CMake, GMP)
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure

# 2. 벤치마크 실행 (results/*.csv 생성; Windows 네이티브는 .\build\benchmark.exe 사용)
./build/benchmark --quick                    # 전 트랙 빠른 스모크 검증 (~3.4분 [205 s])
./build/benchmark --track=1 --track=2
./build/benchmark --track=3
./build/benchmark --track=4a
./build/benchmark --track=4b
./build/benchmark --track=5

# 3. Track 1–5의 SVG 벡터 그래프 6종 재생성 및 자동 XML/레이아웃 충돌 검증 (Python 3 표준 라이브러리 전용)
python3 scripts/plot_results.py
```
