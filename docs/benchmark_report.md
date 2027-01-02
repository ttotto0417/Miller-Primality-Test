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
3. **128–1024-bit Multi-Precision: `GMP_BPSW`, Small-Prime Pre-Filter Ablation & Arnault SPRP Trap (Track 3)**:
   - 1024-bit primes에서는 `MillerGRH_LLS_Table`이 **`12.30 s`**(`41,808` prime bases)로 `MR_Prob_k40`(`12.08 ms`, error $\le 4^{-40}$) 대비 **`1,018×`**(이론 기저 비 $41{,}808 / 40 = 1{,}045\times$), 실무 대조군인 **`GMP_BPSW`**(`mpz_probab_prime_p(n, 25)`, **`1.22 ms`**) 대비 **`10,094×`** 느립니다. 또한 prime-base reduction 가속비는 **`6.54×`(64b) → `8.81×`(128b) → `9.19×`(256b)**로 증가하여 $\Theta(\ln\ln n)$ 예측을 재현합니다.
   - `MpzRng` 초기화 비용을 타이밍 구간 밖으로 분리한 후, `512–1024`-bit semiprimes·composites·Chernick Carmichael numbers에서 1-limb 작은 기저부터 검사하는 순수 `Miller-GRH`(`1024b`: `0.236–0.278 ms`)가 full-width random base를 생성·전처리하는 `MR_Prob_k40`(`0.279–0.345 ms`)보다 **`3.2–19.5%`**(`512b`: `3.2–13.4%`, `1024b`: `15.3–19.5%`) 더 빠릅니다. 나아가 $3 \le p \le 1009$ 168개 홀수 소수를 24개 64-bit limb 곱으로 묶어 `mpn_mod_1` 사전 필터를 둔 **`MillerGRH_LLS_PreFilter`**는 1024-bit random odd composites 지연을 `0.236 ms →` **`0.0303 ms` (`7.80×` 단축)**로 끌어내려 `GMP_BPSW`(**`0.0288 ms`**)와 동등한 수준으로 수렴시키며, 기존 `~8×` 격차가 알고리즘 한계가 아닌 소인수 사전 필터 유무였음을 실증합니다.
   - 그러나 10개 소수 기저 `{2..29}`를 모두 속이도록 구성한 1024-bit **Arnault 10-SPRP**에서는 `MR_Prob_k40`(`0.388 ms`)이 첫 무작위 기저에서, `GMP_BPSW`(`0.963 ms`)가 Lucas 단계에서 즉시 기각하는 반면, `Miller-GRH`(`3.451 ms`, 평균 `12.3` bases)는 함정 구간을 전부 통과하느라 `MR_Prob_k40` 대비 **`8.9×`** 역전됩니다.
4. **$O((\ln n)^4)$ Complexity Verification & GMP `mpz_powm` Regimes up to 16,384-bit (Track 4)**:
   - `128–1536`-bit 실측 prime ladder의 log-log OLS 회귀 지수는 **$\alpha = 4.2470$ ($R^2 = 0.9980$)**이며, prime base 개수 기울기 **$\alpha_\pi = 1.8043$**($R^2 = 0.9999$, PNT 이론치 $2 - \frac{1}{\ln\ln n} \in [1.78, 1.86]$) + 기저당 SPRP 기울기 **$\alpha_{\text{base}} = 2.4428$**($R^2 = 0.9949$)로 정확히 분해됩니다.
   - Multi-limb 전 구간(`96–16,384`-bit)에서 엄격히 단조 감소하는 $T / \big((\ln n)^5 / \ln\ln n\big)$ (`2.708 → 0.151 ps`, 즉 `0.00271 → 0.00015 ns`)과 `256`-bit 이후 Pre-FFT 구간에서 단조 상승하는 $T / (\ln n)^4$ (`0.0288 → 0.184 ns`)는 실측 복잡도가 classical schoolbook 상한 $o(\ln^5 n / \ln\ln n)$ 아래, asymptotic FFT 하한 $\Omega((\ln n)^4)$ 위에 놓임을 양방향에서 입증합니다.
   - `mean_ln_n` 기준으로 통일한 국소 기울기 분석에서, `4,096 → 8,192–16,384`-bit(`64 → 128–256` limbs) 구간에 진입할 때 GMP `mpz_powm`이 quadratic Montgomery REDC(`mpn_redc_1/2`) 임계값을 넘어 sub-quadratic `mpn_redc_n` + Karatsuba/Toom-3 영역으로 전환되면서 유효 모듈러 곱셈 지수 $\gamma_{\text{eff}}$가 `1.69–1.81`에서 **`1.41–1.56`**으로 하락하고, 전체 투영 지수도 `4.53–4.67`에서 **`4.28–4.44`**로 낮아집니다.
5. **Deterministic-vs-Deterministic Comparison: Trial Division, Fixed-Base MR, Miller–GRH, AKS & APR-CL (Track 5)**:
   - Deterministic 알고리즘 간 비교(`24..1024`-bit)에서 `MillerGRH_LLS_Table`은 `32-bit`부터 `Trial_Division`을 추월해 `64-bit`에서 **`32,886×`**, Schoolbook `AKS` 대비 `24-bit` **`3.41×10^6×`** ~ `128-bit` **`1.88×10^9×`** 빠릅니다(단, `64-bit` 이하에서는 고정 7-base `MR_Sinclair7`이 **`8.29–45.5×`** 우위).
   - 무조건적 Cyclotomic Jacobi-sum 증명기인 **`APR_CL`**(`mpz_aprcl`)과의 정면 대결에서는 초기화 오버헤드가 없는 `MillerGRH_LLS`가 `24..96`-bit에서 **`1.10×–10.4×`** 앞서지만, **`~105`-bit 부근에서 역전**되어 `128-bit` **`1.24×`**(`1.79 ms` vs. `2.21 ms`) → `256-bit` **`2.27×`** → `512-bit` **`5.11×`** → `1024-bit` **`8.07×`**(**`1.50 s`** vs. `12.13 s`)로 무조건적 `APR_CL`이 GRH 조건부 Miller 판정법을 압도합니다.

---

## 1. Experimental Environment & Methodology

| 항목 | 구성 및 검증 세부 사항 |
|---|---|
| **Host CPU & Cache Hierarchy** | **AMD Ryzen 5 7500F** (`Zen 4`, 6 Cores / 12 Threads, `3.7 GHz` base / up to `5.0 GHz` boost; 코어당 **`32 KiB` L1d + `1 MiB` L2**, 공유 **`32 MiB` L3**; Windows 11 x86-64) |
| **Compiler & Flags** | MSYS2 UCRT64 `g++` / `gcc 16.2.0` (`-std=c++20` / `-std=c11`, `-O3 -march=native`) |
| **Multi-Precision & APR-CL Kernels** | GMP `6.3.0` (`GMP_NUMB_BITS == 64`); `MpzSprpContext`가 $n - 1 = 2^s d$ 분해 및 scratch `mpz_t`를 재사용하여 per-base heap allocation `0`건 유지([include/modular_arith.hpp](../include/modular_arith.hpp)); `APR_CL`은 David Cleaver의 `mpz_aprcl` v1.2([third_party/mpz_aprcl/](../third_party/mpz_aprcl/))를 LGPLv3 공유 라이브러리(`libmpz_aprcl`)로 동적 링크 |
| **64-bit Arithmetic Kernel** | `Montgomery64` (branchless subtraction-REDC + inline x86-64 `div` $R^2 \bmod n$, direct `__uint128_t` modexp 대비 **`5.24×`** 가속) — 모든 64-bit MR 및 Miller–GRH 변형이 동일 커널 공유 |
| **Certified GRH Bound** | `grh_bound_u64` / `grh_bound_mpz`: outward-rounded `long double` interval(`ln_mpz_interval`) 빠른 경로 + 경계(`~10⁻¹⁶`)에서 명시적 보수 오차 한계(`loss_bits`) 기반 Lindemann–Weierstrass 보장 적응형 정밀도 `mpf_t` tie-breaker(`grh_bound_ge_mpf`, [include/miller_grh.hpp](../include/miller_grh.hpp)) |
| **Timing & Dispersion** | PRNG(`MpzRng`) 초기화를 타이밍 구간 밖으로 분리하고 `15 ms` 미만 소규모 배치 자동 반복 확대 및 상대 IQR `> 10%` 재측정 가드를 적용한 `std::chrono::steady_clock` 다중 반복 측정([src/benchmark.cpp](../src/benchmark.cpp)); 트랙별 중앙 relative IQR(`IQR / median`)은 **`0.35%–2.59%`**(`Track 1 K = 10^6`: **`0.93%`**, `Track 2`: **`0.51%`**, `Track 3`: **`2.59%`** [최대 `9.28%`, `128b composites MR_Prob_k40`: `0.5270 ms` / `iqr 0.0153 ms` = **`2.90%`**], `Track 4A`: **`0.35%`**, `Track 5`: 전체 42행 **`0.43%`** / 단일 실행 `iqr_ms = 0` AKS 3행 제외 다중 회차 39행 **`0.50%`**) |
| **Anti-Optimization** | 배치 합산 결과에 `do_not_optimize` 메모리 배리어 + ground-truth hit count 일치 검증 적용; 단건 반복 측정(Track 2 catalog)에 `opaque_input` read-write 레지스터 배리어로 LICM 차단 |
| **Reproducibility** | SplitMix64 파생 고정 시드 데이터셋([src/dataset_gen.cpp](../src/dataset_gen.cpp)), 단위 테스트 `test_primality` 11/11 및 `test_dataset_gen` 3/3 통과, raw CSV(`results/*.csv`) 및 zero-dependency SVG 생성기([scripts/plot_results.py](../scripts/plot_results.py)) 포함 |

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
   - `odd` 및 `primes` 워크로드에서는 `is_prime_unchecked(n)` 내부의 짝수 분기 `(n & 1) == 0`가 **0% taken**(100% 예측 성공)이므로 순수 메모리 계층 지연만 노출됩니다. Zen 4 코어당 `32 KiB` L1d 및 **`1 MiB` L2 캐시** 덕분에 bitset이 L1/L2에 완전히 상주하는 $N \le 10^7$($\le 610\text{ KiB}$)에서는 `0.70–0.78 ns/query`(~1.3–1.4B queries/s)를 유지하다가, `32 MiB` 공유 L3 캐시 영역인 $N = 10^8$(`5.96 MiB`)에서 `1.43–1.45 ns/query`로 약 `1.8–2.0×` 증가합니다.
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
| `MillerGRH_LLS_AllIntegers` (`~1,936` ints) | `328.944` | `0.87%` | `0.214` | `0.214` | `0.384` | `270.68×` |
| `MillerGRH_Bach_AllIntegers` (`~3,873` ints) | `656.697` | `0.27%` | `0.319` | `0.315` | `0.497` | `540.39×` |

*(참고: 32-bit 구간 $n \in [2^{31}, 2^{32}-1]$에서는 전용 3-base `MR_u32` `{2, 7, 61}`가 소수당 **`0.270 µs`**로 `MR_Sinclair7` `0.614 µs` 대비 `2.27×`, `MillerGRH_LLS_Table` `7.685 µs` [평균 `91.6` bases] 대비 `28.5×` 빠릅니다.)*

### Quantitative Verification Against Theory
1. **Linear Base-Count Proportionality**: 64-bit 구간 $n \in [2^{63}, 2^{64}-1]$에서 $B_{\text{LLS}} = \lfloor(\ln n)^2\rfloor \in [1906, 1967]$이므로 $\pi(B_{\text{LLS}}) \in [291, 297]$이며 표본 평균은 **`294.99`개**입니다. 실측 시간비 `50.331 / 1.215 = 41.42×`는 평균 기저 수 비율 `294.99 / 7 = 42.14×`와 **`1.7%` 이내**로 정합합니다(`MR_Primes12 / MR_Sinclair7 = 1.696×` 역시 $12 / 7 = 1.714\times$와 `1.1%` 이내 일치).
2. **Bach vs. LLS (`1.824×`, Sub-2× Density Effect)**: $B_{\text{Bach}} = \lfloor 2(\ln n)^2 \rfloor \in [3813, 3935]$는 상한이 정확히 2배이지만, Prime Number Theorem에 의해 $\ln(2B) > \ln B$만큼 소수 밀도가 완만히 감소하여 $\pi(B_{\text{Bach}}) \in [529, 546]$(중앙 `538`개)이 됩니다. 이론 기저 비 `538 / 295 = 1.824×`는 실측 지연 비 `91.819 / 50.331 = 1.824×`를 **0.1% 미만 오차**로 설명합니다.
3. **Prime-Base Reduction Speedup (Corollary 2.9)**: 모든 정수 $a \in [2, B]$를 검사하는 `AllIntegers` 대비 소수 $\ell \le B$만 검사하는 `PrimesOnly` 가속비는 `328.944 / 50.331 = 6.536×`로, 이론 기저 비율 $(1937 - 1) / 295 = 6.563\times$ ($\Theta(\ln\ln n)$)와 `0.4%` 이내로 일치합니다.
4. **Shared `PrimeTable` vs. `PerCallSieve`**: 64-bit 소수에서는 호출당 세그먼트 체 비용(`0.60 µs`)이 전체 `50.9 µs`의 `1.2%`에 불과하지만, 1기저 조기 종료가 일어나는 합성수·반소수에서는 체 구축 비용이 SPRP 본 연산(`0.21 µs`)보다 약 5배 커져 `1.22–1.24 µs`(**`5.8–5.9×` 지연 증가**)를 초래합니다.
5. **SPRP Refinement vs. Miller (1976) Original Controlled Ablation (Proposition 4.2 & Theorem 4.3)**: `Miller_1976_Original_LLS`는 1976년 원논문의 전체 정수/Oesterlé 기저가 아니라 **동일한 `LLS` 소수 기저 집합(`PrimeTable`)을 공유**함으로써 Step 2 완전거듭제곱 판별과 Step 4c 반복 `gcd` 인수 추출의 순수 대수적 오버헤드만 분리한 통제 대조군입니다. `x_r == n - 1` 시 `gcd` 생략 및 `x_r == 1` 조기 종료를 반영한 상태에서도 합성수에서 Step 2 선행 `is_perfect_power_u64`($k = 2..63$ 이진 탐색) 비용 `~6.3 µs`를 고정 지불하여 **`31.2–31.6×`** 느리며, 소수에서도 매 제곱 단계의 `from_mont` + `std::gcd(x_r - 1, n)` 호출로 인해 **`1.51×`** 느립니다.

### Curated Adversarial Trace: Carmichael, Jaeschke & OEIS A014233

![Track 2 Adversarial OEIS Trace](figures/track2_adversarial_oeis.svg)

`results/track2_adversarial_detail.csv`(항목당 `5,000`회 `opaque_input` 반복 중앙값)는 결정론적 기저 선택의 대수적 미묘함을 세 가지로 보여 줍니다:
- **Classic Carmichael Numbers (`561, 1105, 1729, 41041`)**: 모든 서로소 기저에 대해 Fermat 판정 $a^{n-1} \equiv 1 \pmod n$을 통과하지만, 2-adic square-root 검사(SPRP)에서는 세 알고리즘 모두 **첫 번째 기저 `2` (`#1`)**에서 즉시 기각합니다(`MR`: `21–39 ns`; `GRH-LLS`: `grh_bound_u64`의 `std::log` 계산 포함 `57–81 ns`).
- **Jaeschke's 32-bit Pseudoprime `4,759,123,141` (`= 48781 × 97561`) — Empirical Proof that $S(n)$ Is Not a Subgroup**:
  `MR_u32`의 `{2, 7, 61}`을 속이는 최소 홀수 합성수인 이 표본에서 소수 기저를 순서대로 쓰는 `MR_Primes12`(`169.4 ns`)와 `MillerGRH_LLS`(`207.0 ns`)는 **2번째 기저 `p = 3`**에서 즉시 합성수로 판정합니다($3 \notin S(n)$). 반면 `MR_Sinclair7`(`316.6 ns`)은 `2`, `325 = 5²·13`뿐 아니라 **3과 5의 배수인 합성 기저 `9375 = 3·5⁵`까지 strong liar로 통과**한 뒤 **4번째 기저 `28178`**에서야 기각합니다! 즉 $3, 5 \notin S(n)$임에도 $3 \cdot 5^5 \in S(n)$이 성립하며, 이는 strong liar 집합 $S(n)$ 자체가 곱셈에 닫힌 부분군이 아니라는 [docs/theory.md](theory.md) §4.2 Remark(단, 진부분군 $G_n \supseteq S(n)$ 안에 포함되므로 소수 기저 환원은 항상 안전함)의 생생한 실증 사례입니다.
- **OEIS A014233 Prefix-Fooling Progression (`a1..a9`)**:
  초기 9개 소수 `{2..23}`을 모두 속이는 62-bit `a(9) = 3,825,123,056,546,413,051`은 우연히 10·11번째 소수 `29, 31`까지 동시에 속이므로($A014233(9) = A014233(10) = A014233(11)$), `MillerGRH_LLS`(`1,977 ns`)와 `MR_Primes12`(`2,008 ns`) 모두 **12번째 소수 `p = 37`**에서 약 `2.0 µs` 만에 합성수로 확정합니다(마찬가지로 `a(7) = a(8) = 341,550,071,728,321`은 `19`도 속여 9번째 소수 `p = 23`에서 `1,047–1,060 ns`에 기각). 반면 `MR_Sinclair7`은 큰 비순차 기저 `28178`(`#4`) 덕분에 `648 ns`에 조기 기각합니다.

---

## 4. Track 3 — Multi-Precision GMP Comparison (`128..1024`-bit)

64-bit를 초과하면 전수 검증된 소규모 고정 기저표가 존재하지 않으므로, 실무 표준인 **GMP Baillie–PSW**(`GMP_BPSW`: `mpz_probab_prime_p(n, 25)` — 소인수 trial division + base-2 SPRP + Selfridge Lucas + 추가 MR 1회), **Probabilistic Miller–Rabin**($k = 20$: false-positive $\le 4^{-20} \approx 9.1 \times 10^{-13}$, $k = 40$: $\le 4^{-40} \approx 8.3 \times 10^{-25}$), 그리고 **Deterministic Miller–GRH**를 `128, 256, 512, 1024`-bit 5개 입력 클래스에서 비교했습니다(원본 데이터: `results/track3_bigint.csv`).

![Track 3 Multi-Precision Comparison](figures/track3_bigint_comparison.svg)

### 4.1 Core Multi-Precision Per-Item Median Latency (`ms`)

| Bit-Width | Category (Sample Size $n$) | `GMP_BPSW` | `MR_Prob_k20` | `MR_Prob_k40` | `GRH_LLS` (Table) | `GRH_LLS_PreFilter` | `GRH_Bach` (Table) | `GRH_LLS` Mean / Max Bases |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| **128-bit** | Primes (`150`) | **`0.0144 ms`** | `0.0436 ms` | `0.0863 ms` | `2.137 ms` | `2.090 ms` | `3.830 ms` | `988.1 / 993` |
| | Semiprimes (`200`) | **`0.0025 ms`** | `0.0026 ms` | `0.0027 ms` | `0.0026 ms` | `0.0055 ms` | `0.0027 ms` | `1.00 / 1` |
| | Odd Composites (`200`) | **`0.00047 ms`** | `0.0025 ms` | `0.0026 ms` | `0.0027 ms` | `0.00057 ms` | `0.0025 ms` | `1.00 / 1` |
| | Chernick Carmichael (`40`) | `0.0041 ms` | **`0.0027 ms`** | `0.0040 ms` | `0.0027 ms` | `0.0037 ms` | `0.0031 ms` | `1.13 / 2` |
| | Arnault 6-SPRP (`40`)* | `0.0150 ms` | **`0.0034 ms`** | `0.0049 ms` | `0.0157 ms` | `0.0188 ms` | `0.0187 ms` | `7.00 / 7` |
| **256-bit** | Primes (`60`) | **`0.0523 ms`** | `0.1755 ms` | `0.3273 ms` | `28.683 ms` | `29.511 ms` | `53.874 ms` | `3,379.3 / 3,388` |
| | Semiprimes (`100`) | **`0.0085 ms`** | `0.0087 ms` | `0.0090 ms` | `0.0086 ms` | `0.0112 ms` | `0.0087 ms` | `1.00 / 1` |
| | Odd Composites (`100`) | **`0.0017 ms`** | `0.0085 ms` | `0.0085 ms` | `0.0085 ms` | `0.0018 ms` | `0.0083 ms` | `1.00 / 1` |
| | Chernick Carmichael (`25`) | `0.0181 ms` | `0.0099 ms` | **`0.0096 ms`** | `0.0104 ms` | `0.0120 ms` | `0.0103 ms` | `1.28 / 3` |
| | Arnault 10-SPRP (`25`) | `0.0482 ms` | **`0.0104 ms`** | `0.0116 ms` | `0.0922 ms` | `0.0943 ms` | `0.0921 ms` | `12.00 / 15` |
| **512-bit** | Primes (`15`) | **`0.2328 ms`** | `0.8597 ms` | `1.7041 ms` | `525.45 ms` | `532.49 ms` | `991.47 ms` | `11,807 / 11,807` |
| | Semiprimes (`100`) | `0.0404 ms` | `0.0451 ms` | `0.0460 ms` | **`0.0399 ms`** | `0.0422 ms` | `0.0400 ms` | `1.00 / 1` |
| | Odd Composites (`100`) | **`0.0071 ms`** | `0.0434 ms` | `0.0429 ms` | `0.0416 ms` | `0.0077 ms` | `0.0393 ms` | `1.00 / 1` |
| | Chernick Carmichael (`15`) | `0.0609 ms` | `0.0513 ms` | `0.0482 ms` | `0.0436 ms` | `0.0444 ms` | **`0.0429 ms`** | `1.13 / 2` |
| | Arnault 10-SPRP (`15`) | `0.1925 ms` | **`0.0582 ms`** | `0.0605 ms` | `0.5344 ms` | `0.5329 ms` | `0.5615 ms` | `12.20 / 14` |
| **1024-bit** | Primes (`3`, PF/Bach `1`) | **`1.219 ms`** | `5.898 ms` | `12.083 ms` | `12,301 ms` | `12,327 ms` | `23,472 ms` | `41,808 / 41,808` |
| | Semiprimes (`50`) | `0.244 ms` | `0.291 ms` | `0.290 ms` | **`0.237 ms`** | `0.250 ms` | `0.242 ms` | `1.00 / 1` |
| | Odd Composites (`50`) | **`0.0288 ms`** | `0.288 ms` | `0.279 ms` | `0.236 ms` | `0.0303 ms` | `0.237 ms` | `1.00 / 1` |
| | Chernick Carmichael (`8`) | `0.332 ms` | `0.324 ms` | `0.345 ms` | **`0.278 ms`** | `0.289 ms` | `0.416 ms` | `1.13 / 2` |
| | Arnault 10-SPRP (`10`) | `0.963 ms` | **`0.377 ms`** | `0.388 ms` | `3.451 ms` | `3.477 ms` | `3.363 ms` | `12.30 / 15` |

\* `128-bit`에서는 3-factor Arnault 구성 $N = (2u+1)(2k_2 u+1)(2k_3 u+1)$의 CRT 주기 $4 k_2 k_3 \prod q$가 $2^{128/3}$ 탐색 폭을 초과하지 않도록 생성기([src/dataset_gen.cpp](../src/dataset_gen.cpp))가 목표 기저를 상위 소수부터 자동 절삭하여 6개 소수 `{2, 3, 5, 7, 11, 13}`을 속이는 **6-SPRP**를 생성하며, 따라서 모든 표본이 정확히 7번째 소수 `17`(`#7`)에서 기각됩니다(`256–2048`-bit는 `{2..29}` 10개 소수를 전부 속이는 **10-SPRP**).

### 4.2 Ablation Study: `AllIntegers` ($\Theta(\ln\ln n)$), `PreFilter`, `PerCallSieve`, & Miller 1976 (`128..1024`-bit)

| Bit-Width | `GRH_LLS` Table (Primes) | `GRH_LLS` AllIntegers (Primes) | Corollary 2.9 Speedup (Theory $(B-1)/\pi(B)$) | `GRH_LLS` PreFilter (Odd Comp. vs. `BPSW`) | `GRH_LLS` PerCallSieve (Primes / Comp.) | `Miller_1976` Ablation (Primes / Arnault) |
|---:|---:|---:|---:|---:|---:|---:|
| **64-bit** | `0.0503 ms` | `0.3289 ms` | **`6.54×`** (`6.56×`) | — | `0.0509 ms` (`+1.2%`) / `0.00122 ms` (`5.8×`) | `0.0761 ms` (`1.51×`) / `0.0066 ms` (`19.8×`) |
| **128-bit** | `2.137 ms` | `18.825 ms` | **`8.81×`** (`7.93×`) | **`0.00057 ms`** vs `0.00047 ms` (**`4.71×`** vs Table) | `2.176 ms` (`+1.8%`*) / `0.0049 ms` (`1.8×`) | `2.573 ms` (`1.20×`) / `0.0166 ms` (`1.06×`) |
| **256-bit** | `28.683 ms` | `263.697 ms` | **`9.19×`** (`9.29×`) | **`0.00177 ms`** vs `0.00165 ms` (**`4.81×`** vs Table) | `28.608 ms` (`-0.3%`*) / `0.0153 ms` (`1.8×`) | `29.455 ms` (`1.03×`) / `0.0965 ms` (`1.05×`) |
| **512-bit** | `525.45 ms` | — | *(10.7× theory)* | **`0.00771 ms`** vs `0.00706 ms` (**`5.39×`** vs Table) | `529.36 ms` (`+0.7%`*) / `0.1164 ms` (`2.8×`) | — |
| **1024-bit** | `12,301 ms` | — | *(12.1× theory)* | **`0.03026 ms`** vs `0.02882 ms` (**`7.80×`** vs Table) | `12,302 ms` (`+0.0%`*) / — | — |

\* `128..1024`-bit 소수에서는 호출당 세그먼트 체 비용(`B ≤ 5.0×10⁵`, `< 0.1 ms`)이 전체 `mpz_powm` 실행 시간의 일부에 불과해 trial 간 측정 분산 안에 흡수됩니다(반면 1기저 조기 종료되는 composites에서는 체 비용이 직접 노출되어 `1.8×–2.8×` 느려짐). 또한 동일 `LLS` 소수 기저표를 공유하는 `Miller_1976_Original_LLS` 통제 대조군에 `x_r == n - 1` 시 `gcd` 생략 및 `x_r == 1` 조기 종료를 적용하면 `128..256`-bit에서는 `mpz_perfect_power_p`와 소수 회의 `mpz_gcd` 오버헤드만 남아 `GRH_LLS` 대비 `1.03×–1.20×`(Arnault SPRP `1.05×–1.06×`) 수준으로 수렴합니다. 재실측 `results/track3_bigint.csv`의 `128-bit composites MR_Prob_k40`는 `0.5270 ms` (`0.00264 ms/item`, `iqr = 0.0153 ms`, 상대 IQR **`2.90%`**)로 `10%` 가드 이내입니다.

### Four Key Algebraic & Performance Insights
1. **Growing $\Theta(\ln\ln n)$ Gain of Prime-Base Reduction**: `AllIntegers / PrimesOnly` 실측 가속비가 `64b (6.54×) → 128b (8.81×) → 256b (9.19×)`로 단조 증가하여, $\ln B \approx 2\ln\ln n$에 비례해 정수 기저 대비 소수 기저 절감폭이 커진다는 PNT + Corollary 2.9 예측(`6.56× → 7.93× → 9.29× → 10.66× → 12.05×`)을 정량적으로 확증합니다.
2. **Composite & Chernick Carmichael Scaling After Isolating `MpzRng` Setup (`Parity at 128–256b → 3.2–19.5% Advantage at 512–1024b`)**:
   - **Semiprimes & Odd Composites (`512b: 3.2–13.4%`, `1024b: 15.3–18.3%` faster)**: `MpzRng` 초기화 비용을 타이밍 루프 밖으로 이동한 후 `128–256`-bit(`2–4` limbs)에서는 두 알고리즘이 거의 동등(`128b`: `0.0026–0.0027 ms`, `MR_Prob_k40` composites `0.00264 ms`, `rIQR = 2.90%`)하나, `512–1024`-bit(`8–16` limbs)로 갈수록 첫 라운드(`1.00` base)에서 즉시 기각하는 `Miller-GRH`(`1024b`: `0.236–0.237 ms`)가 `MR_Prob_k40`(`0.279–0.290 ms`)보다 `1024b`에서 `15.3–18.3%`(`512b`: semiprimes `13.4%`, composites `3.2%`) 빠릅니다. 이는 `MR_Prob`가 라운드마다 full-width 난수 생성(`mpz_urandomm`)과 $L$-limb 기저에 대한 `mpz_powm` odd-power 윈도우 전처리 비용을 지불하는 반면, `Miller-GRH`의 첫 기저 `2`는 1-limb 상수이기 때문입니다.
   - **Chernick Carmichael Numbers $n = (6m+1)(12m+1)(18m+1)$ (`512b: 9.5%`, `1024b: 19.5%` faster)**: $t := v_2(m) \ge 0$으로 두면 세 소인수의 2-adic valuation은
     $$v_2(p_2 - 1) = v_2(12m) = t + 2 \;>\; v_2(p_1 - 1) = v_2(p_3 - 1) = t + 1$$
     입니다. Monier(1980)의 strong-liar 계수 공식에 의해 Carmichael 수 $n = p_1 p_2 p_3$($k_{\min} = t + 1$)의 strong liar 비율은 정확히
     $$\frac{|S(n)|}{\varphi(n)} = \frac{1 + \dfrac{2^{3(t+1)} - 1}{2^3 - 1}}{2^{(t+1)+(t+2)+(t+1)}} = \frac{8^{t+1} + 6}{14 \cdot 8^{t+1}} = \frac{1}{14} + \frac{3}{7 \cdot 8^{t+1}} \le \frac{1}{8}$$
     입니다($t = 0$일 때 $1/8 = 12.5\%$, $t = 1$일 때 $5/64 \approx 7.81\%$, $t \to \infty$일 때 $1/14 \approx 7.14\%$). 따라서 균등 무작위 기저를 뽑는 `MR_Prob`의 기대 라운드 수는 **$\approx 1.08\text{–}1.14$회**이며, 결정론적 첫 기저 `2` 또한 (a) $m$이 홀수($t = 0$, 표본의 $\sim 50\%$)이면 $p_2 = 12m + 1 \equiv 5 \pmod 8 \implies \left(\frac{2}{p_2}\right) = -1$에 의해 $\mathrm{ord}_{p_2}(2^d) = 4 \nmid 2 \ge \mathrm{ord}_{p_{1,3}}(2^d)$가 되어 **100% 첫 기저에서 탈락**하고, (b) $2 \parallel m$($t = 1$, 표본의 $\sim 25\%$)일 때만 $p_{1,3} \equiv 5 \pmod 8$(위수 $4$) 및 $p_2 \equiv 1 \pmod 8$ 중 $2^{(p_2-1)/4} \equiv -1 \pmod{p_2}$인 절반($\sim 1/8$, $4 \mid m$ 고차 일치 소량 포함)이 기저 `3`으로 넘어가 실측 평균 기저 수가 **`1.125–1.28`개**에 머뭅니다. 여기서 Carmichael 수는 서로소인 `MR_Prob` 랜덤 기저와 `Miller-GRH`의 기저 $a = 2$ **모두** $a^{n-1} \equiv 1 \pmod n$($s = v_2(n-1) \ge 3$)을 만족하여 동일한 post-`powm` 반복 제곱 루프를 수행하므로, 두 알고리즘 사이의 속도 비율은 순수 기저 샘플링·윈도우 전처리 비용과 표본별 평균 기저 수에 의해서만 결정되어 `512–1024`-bit(평균 `1.13` 기저)에서 `Miller-GRH`가 **`9.5–19.5%`**(`512b`: `0.0436` vs `0.0482 ms`, `1024b`: `0.2778` vs `0.3452 ms`) 우위를 보입니다.
3. **Counter-Inversion on Arnault 6/10-SPRP (`3.2–8.9×` Advantage for Randomization)**:
   `{2..13}`(128b) 또는 `{2..29}`(256–1024b)의 모든 Legendre symbol을 일치시켜 구성한 Arnault SPRP 앞에서는 고정 소수 순서를 따르는 `Miller-GRH`가 `7`개(128b, `0.0157 ms`) 또는 평균 `12.0–12.3`개(256–1024b, 1024b `3.451 ms`)의 기저를 강제로 소모하지만, `[2, n - 2]`에서 무작위로 뽑는 `MR_Prob_k40`(`128b`: `0.0049 ms`, `1024b`: `0.388 ms`)은 적대적 함정을 첫 라운드에서 무력화합니다.
4. **`GMP_BPSW` vs. `MillerGRH_LLS_PreFilter` — Resolving the Random-Composite Gap**:
   GMP `6.3.0`의 `mpz_probab_prime_p(n, 25)`는 소규모 소인수 trial division 후 Baillie–PSW(base-2 SPRP + Selfridge Lucas)와 추가 MR `1`회(`reps - 24`)만 수행하므로, 1024-bit **소수**에서 **`1.219 ms`**(`MR_Prob_k40` 대비 **`9.9×`**, `GRH_LLS` 대비 **`10,094×`** 고속)에 완료됩니다. 순수 SPRP 통제 대조군인 기본 `GRH_LLS`는 `l = 2` 나눗셈 직후 곧바로 `mpz_powm`(base 2)을 실행해 1024-bit **random odd composites**에서 `0.236 ms`가 걸리는 반면, $3 \le p \le 1009$ 소인수 168개를 24개 64-bit limb 곱으로 묶어 `mpn_mod_1` 사전 필터를 수행하는 **`GRH_LLS_PreFilter`**([include/miller_grh.hpp](../include/miller_grh.hpp))는 `MpzSprpContext` 생성 전 `~3 µs` 이내에 홀수 합성수의 `83.8%`를 걸러내 **`0.0303 ms` (`7.80×` 가속)**를 기록합니다. 이는 `GMP_BPSW`(**`0.0288 ms`**)와 사실상 일치하며, semiprimes(`0.250` vs `0.237 ms`)·Arnault SPRP(`3.477` vs `3.451 ms`)·primes(`+0.2%`)에는 오버헤드가 거의 없습니다.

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
  - **Dual-Bound Sandwich**: 표 5.1의 두 정규화 열을 보면 classical schoolbook 정규화 값 $T / \big((\ln n)^5 / \ln\ln n\big)$(`ps` = $10^{-3}\text{ ns}$)은 `96`-bit 이후 **`2.708 → 0.395 ps`**(표 5.2의 `16,384`-bit까지 **`0.151 ps`**)로 엄격히 단조 감소하여 점근 복잡도가 $o(\ln^5 n / \ln\ln n)$임을 실증합니다. 반면 $T / (\ln n)^4$는 초기 limb 전환·고정비 상각 구간(`96 → 256`-bit: `0.0427 → 0.0288 ns`)을 지나 `256`-bit 이후 Pre-FFT 구간에서 $\gamma_{\text{eff}} > 1$에 의해 **`0.0288 → 0.0603 ns`**(`16,384`-bit 투영 **`0.184 ns`**)로 단조 상승하며, 곱셈 비용이 $M(b) = \Theta(b \log b)$에 도달해 $\ln\ln n$ 인자가 상쇄되는 수만 bit 이상의 FFT 영역 진입 전까지는 상수로 수렴하지 않습니다.

### 5.2 Very Large Numbers & Three-Regime `mpz_powm` Analysis (`2048..16,384`-bit, `results/track4_very_large.csv`)

`2048..16,384`-bit에서는 `MR_Prob_k20/40` 전 카테고리와 semiprimes·composites·prime squares $p^2$·2048-bit Carmichael/Arnault SPRP에 대한 `Miller-GRH (LLS)`를 **전부 실측(live)**하고, 수 시간~수십 일이 소요되는 소수 최악 실행 시간은 `large_table`에서 등간격 샘플링한 소수 기저의 실측 비용(`mpz_is_divisible_u64` + single-limb SPRP `per_base_us`)에 정확한 $\pi(\lfloor(\ln n)^2\rfloor)$를 곱해 산출했습니다(국소 기울기 기준 역시 Track 4A와 동일한 `mean_ln_n`으로 통일).

| Bits $b$ (Limbs) | $\pi(B_{\text{LLS}})$ | `MR_40` Primes (Live) | `GRH_LLS` Live Non-Primes (Semiprimes / Comp. / $p^2$) | `GRH` / Base (`per_base_us`) | `MR_40` / Base (Cross-Check) | `GRH_LLS` Primes (Projected) | $T / \frac{(\ln n)^5}{\ln\ln n}$ (`ps`) | Local $\gamma_{\text{eff}}$ | Local $\alpha_{\text{GRH}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **2048** (`32`) | `149,854` | `76.06 ms` | `1.59–1.60 ms` (`1`b, incl. Carm.); Arnault: `20.47 ms` (`11`b) | `1.905 ms` | `1.902 ms` (`0.2%`) | `285.4 s` (`4.8 min`) | `0.360` | `1.69`* | `4.53`* |
| **3072** (`48`) | `317,976` | `235.98 ms` | `5.03 ms` (`1` base, incl. $p^2$) | `5.953 ms` | `5.900 ms` (`0.9%`) | `1,893 s` (`31.6 min`) | `0.332` | `1.81` | `4.67` |
| **4096** (`64`) | `543,549` | `551.52 ms` | `11.37–12.31 ms` (`1` base, incl. $p^2$) | `13.35 ms` | `13.79 ms` (`3.2%`) | `7,258 s` (`2.02 hr`) | `0.313` | `1.81` | `4.67` |
| **8192** (`128`) | `1,987,672` | `2.837 s` | `60.22–61.30 ms` (`1` base, incl. $p^2$) | `70.83 ms` | `70.93 ms` (`0.1%`) | `140,795 s` (`39.1 hr`) | **`0.206`** | **`1.41`** | **`4.28`** |
| **16384** (`256`) | `7,322,816` | `16.93 s` | `367.3–369.0 ms` (`1` base, incl. $p^2$) | `416.9 ms` | `423.3 ms` (`1.5%`) | `3.05 × 10⁶ s` (`35.3 d`) | **`0.151`** | **`1.56`** | **`4.44`** |

\* `2048`-bit의 국소 $\gamma_{\text{eff}} = 1.69, \alpha_{\text{GRH}} = 4.53$은 `1536`-bit 실측값(`878.4 µs/base`, `77.33 s`)과 `2048`-bit 구간 사이의 `mean_ln_n` 기준 연결 기울기입니다.

1. **Projection Calibration (`0.13%–3.15%` Cross-Kernel Discrepancy)**:
   독립적으로 실측된 `MR_Prob_k40`의 기저당 시간(`MR_40 / 40`)과 `Miller-GRH` 투영에 사용된 등간격 샘플링 기저당 시간(`mpz_is_divisible_u64` + `is_sprp_u64`)은 `2048..16,384`-bit 전 구간에서 live `MR_40 / 40` 기준 **`0.13%–3.15%` 이내**(`8,192`-bit에서 `0.13%`, `16,384`-bit에서 `1.51%`)로 일치합니다. 또한 `3072..16,384`-bit **prime squares $n = p^2$**가 별도의 완전거듭제곱 판별 없이 모두 첫 기저 `2`에서 `5.03–368.4 ms` 만에 즉시 기각되어 Theorem 4.3 Case A(비제곱인수 합성수의 $G_n \subsetneq (\mathbb{Z}/n\mathbb{Z})^*$ 포함성)를 초대형 구간에서도 실증했습니다.
2. **Three Physical Regimes of GMP `mpz_powm` Scaling**:
   - **Regime I (`96–384` bits, `2–6` limbs)**: 64-bit limb 양자화(`96b`와 `128b` 모두 `2` limbs)와 `mpz_powm` 고정 진입 오버헤드 상각으로 인해 국소 $\gamma_{\text{eff}}$가 `0.59 → 1.28`로 상승합니다.
   - **Regime II (`768–4096` bits, `12–64` limbs)**: 순수 `mpz_mul`은 ~20–24 limbs 부근에서 Karatsuba($\gamma \approx 1.585$)로 진입하지만, `mpz_powm` 내부의 Montgomery reduction이 `REDC_2_TO_REDC_N_THRESHOLD` 이전까지 **quadratic `mpn_redc_1` / `mpn_redc_2` ($O(L^2)$)**를 사용하므로 유효 지수가 $\gamma_{\text{eff}} \in [1.54, 1.97]$, $\alpha \in [4.36, 4.80]$의 준이차(near-quadratic) 고원을 형성합니다.
   - **Regime III (`8192–16384` bits, `128–256` limbs)**: `4096 → 8192`-bit(`64 → 128` limbs) 경계에서 Montgomery reduction이 **sub-quadratic `mpn_redc_n`**(Mulders/Toom 기반)으로 전환되고 Toom-3 다항식 곱셈 및 더 넓은 $k$-ary sliding window가 결합되면서 $\gamma_{\text{eff}}$가 **`1.41–1.56`**(2-octave 평균 `1.48`), 전체 $\alpha$가 **`4.28–4.44`**(2-octave 평균 `4.36`)로 뚜렷하게 하락하며 $T / (\ln^5 n / \ln\ln n)$도 `0.313 → 0.151 ps`로 절반 이하로 떨어집니다. 수만 비트 이상의 Schönhage–Strassen / Harvey–van der Hoeven FFT 영역($\gamma \to 1^+$)에서 $\log b$와 $\frac{1}{\ln\ln n}$이 상쇄되어 순수 $O((\ln n)^4)$($\alpha \to 4$)에 수렴하는 메커니즘과 완전히 부합합니다.

---

## 6. Track 5 — Deterministic-vs-Deterministic Comparison (24..1024-bit)

확률적 오차가 없는 **Deterministic** 소수 판정 알고리즘 사이의 실제 위계를 규명하기 위해, `24..1024`-bit `11`개 구간의 소수 입력에서 고정 기저 `MR_Sinclair7`($n < 2^{64}$ 무조건적 결정론), GRH 조건부 다항 시간 `MillerGRH_LLS_Table`, 무조건적 Cyclotomic Jacobi-sum 증명기 **`APR_CL`**(`mpz_aprcl`), 무조건적 지수 시간 `Trial_Division`($O(\sqrt{n})$), 무조건적 다항 시간 Schoolbook `AKS`를 동일 환경에서 정면 비교했습니다(원본 데이터: `results/track5_deterministic.csv` `42`행, 총 실행 시간 **`545.08 s`**, 상대 IQR `> 10%` 행 **`0`건**, 최대 상대 IQR **`8.30%`**).

![Track 5 Deterministic Comparison](figures/track5_deterministic_comparison.svg)

| Bit-Width | `MR_Sinclair7` (`vs. GRH`) | `MillerGRH_LLS` | `APR_CL` (`mpz_aprcl`, `vs. GRH`) | `Trial_Division` (`Mode`, `vs. GRH`) | `AKS` Total (`Mode`, `r, l_max, t_round`) | `GRH` vs. `AKS` |
|---:|---:|---:|---:|---:|---:|---:|
| **24-bit** | `0.00041 ms` (`8.29×` 빠름) | `0.00339 ms` | `0.02145 ms` (GRH **`6.33×`** 우위) | `0.00165 ms` (`meas.`, TD `2.05×` 빠름) | `11.56 s` (`meas.`, `569, 563, 20.53 ms`) | **`3.41×10^6×`** |
| **32-bit** | `0.00052 ms` (`13.09×` 빠름) | `0.00678 ms` | `0.04192 ms` (GRH **`6.19×`** 우위) | `0.02402 ms` (`meas.`, GRH **`3.54×`**) | `98.24 s` (`meas.`*, `1009, 994, 98.83 ms`) | **`1.45×10^7×`** |
| **40-bit** | `0.00070 ms` (`20.00×` 빠름) | `0.01402 ms` | `0.14643 ms` (GRH **`10.44×`** 우위) | `0.44436 ms` (`meas.`, GRH **`31.7×`**) | `9.21 min` (`proj.`, `1613, 1598, 345.76 ms`) | **`3.94×10^7×`** |
| **48-bit** | `0.00084 ms` (`27.90×` 빠름) | `0.02351 ms` | `0.11048 ms` (GRH **`4.70×`** 우위) | `7.007 ms` (`meas.`, GRH **`298.1×`**) | `32.71 min` (`proj.`, `2293, 2289, 857.42 ms`) | **`8.35×10^7×`** |
| **56-bit** | `0.00098 ms` (`35.70×` 빠름) | `0.03505 ms` | `0.16712 ms` (GRH **`4.77×`** 우위) | `104.39 ms` (`meas.`, GRH **`2,978×`**) | `1.65 hr` (`proj.`, `3119, 3109, 1,909.40 ms`) | **`1.69×10^8×`** |
| **64-bit** | `0.00113 ms` (`45.52×` 빠름) | `0.05128 ms` | `0.29851 ms` (GRH **`5.82×`** 우위) | `1.69 s` (`proj.`, GRH **`32,886×`**) | `4.79 hr` (`proj.`, `4057, 4052, 4,259.60 ms`) | **`3.37×10^8×`** |
| **96-bit** | N/A (`>2^64`) | **`0.814 ms`** | `0.893 ms` (GRH **`1.10×`** 우위) | N/A | `5.13 days` (`proj.`*, `9137, 9123, 48.59 s`) | **`5.45×10^8×`** |
| **128-bit** | N/A (`>2^64`) | `2.211 ms` | **`1.786 ms`** (**APR `1.24×` 빠름**) | N/A | `48.09 days` (`proj.`*, `16333, 16325, 254.53 s`) | **`1.88×10^9×`** |
| **256-bit** | N/A | `27.76 ms` | **`12.22 ms`** (**APR `2.27×` 빠름**) | N/A | — | — |
| **512-bit** | N/A | `550.41 ms` | **`107.75 ms`** (**APR `5.11×` 빠름**) | N/A | — | — |
| **1024-bit** | N/A | `12.13 s` | **`1.502 s`** (**APR `8.07×` 빠름**) | N/A | — | — |

\* `32-bit AKS`(전수 실측 `98.2 s`, `r=1009, l_max=994, 98.83 ms/round`), `96-bit AKS`(1라운드 실측 `48.6 s`), `128-bit AKS`(1라운드 실측 `254.5 s`)는 실행 시간상 single-trial로 측정되어 CSV(`results/track5_deterministic.csv`)에 `iqr_ms = 0`으로 기록되었습니다(표의 AKS `proj.`는 CSV의 `projected_from_poly_round`, 즉 다항식 합동 1라운드 실측 비용 $\times\, \ell_{\max}$ 투영입니다).
† Track 5의 `512/1024-bit` 표본 수는 `MillerGRH_LLS_Table`이 `n = 2 / 1`, `APR_CL`이 `n = 4`로 상이합니다(실행 시간 제약에 따른 설정).

### 6.1 Scaling, Limb Transitions & APR-CL Crossover Analysis
1. **Unconditional `APR_CL` vs. Conditional `Miller-GRH` Crossover (`~105`-bit)**:
   - `24..96`-bit 구간에서는 Cyclotomic 환 및 Jacobi-sum 테이블 초기화 고정비가 없는 `MillerGRH_LLS`가 `APR_CL`보다 **`1.10×–10.44×`** 빠릅니다(`24..64`-bit 표본은 모두 초기 레벨 `LEVELnow = 0`, `aiT[0] = 60` [$e(60)^2 \approx 4.64\times 10^{19} > 2^{64}$]으로 시작하며, `40-bit` 평균이 `0.146 ms`로 `48-bit` `0.110 ms`보다 높게 나온 것은 표본 4개 중 `896114102159` 1건이 `SW` 조건 미달에 따른 `Q` 재시도(`31, 61`)로 `aiNQ[0]=8`을 소진하고 **런타임에 `aiT[1] = 5040`으로 승격**되어 5회 추가 재시도를 수행한 반면 `48-bit` 4건은 전원 `LEVELnow = 0`에서 재시도 없이 종료했기 때문입니다. `64-bit`의 `11543548166992924651` 1건도 동일한 런타임 승격을 거칩니다). 특히 `MR_Sinclair7`의 보장 범위($2^{64}$)를 막 벗어난 **`(64, 105)`-bit 대역**에서는 `MillerGRH_LLS`가 `APR_CL`보다 빠른 구간이 실제로 존재합니다(`96-bit`: `0.814 ms` vs. `0.893 ms`).
   - 그러나 **`~105`-bit를 넘어서는 순간**(`96..128`-bit 보간: log-log `104.8b`, log-linear `105.7b`) 준-다항 복잡도 $(\ln n)^{O(\ln\ln\ln n)}$를 갖는 무조건적 `APR_CL`이 $\Theta(\pi((\ln n)^2) \cdot b \cdot M(b))$로 증가하는 `MillerGRH_LLS`를 역전하며, 격차는 `128-bit` **`1.24×`**(`1.79` vs. `2.21 ms`) → `256-bit` **`2.27×`**(`12.22` vs. `27.76 ms`) → `512-bit` **`5.11×`**(`107.8` vs. `550.4 ms`) → `1024-bit` **`8.07×`**(**`1.50 s`** vs. `12.13 s`)로 단조 확대됩니다.
2. **Schoolbook AKS Complexity Units (Ring Operations vs. Bit Complexity) & GMP Limb Transition**:
   - $\mathrm{ord}_r(n) > (\log_2 n)^2$ 조건으로 선정된 $r \in \{569, 1009, 1613, 2293, 3119, 4057, 9137, 16333\}$은 전 구간에서 모두 **Prime Number**($\varphi(r) = r - 1$)이며 $r \propto b^{2.003}$으로 증가합니다. 여기서 $r = \Theta(b^2)$은 소수 위수 분포에 따른 **경험적(empirical/heuristic) 스케일링**입니다(무조건적 증명 상한은 AKS 2004 원논문 기준 $r = O(b^5)$, Lenstra–Pomerance 개선 기준 $r = O(b^3)$).
   - 경험적 $r = \Theta(b^2)$ 하에서 $\ell_{\max} = \lfloor \sqrt{\varphi(r)} \log_2 n \rfloor = \Theta(b^2)$ 라운드 $\times$ $O(b)$ 거듭제곱 단계 $\times$ 차수 $r$ 다항식 링의 이차 곱셈 $O(r^2) = O(b^4)$을 곱한 $O((\ln n)^7)$은 $\mathbb{Z}/n\mathbb{Z}$ 원소 곱셈 횟수 기준의 **환 연산 복잡도(ring-operation complexity)**입니다. 피연산자가 단일 64-bit limb 안에 머무는 구간에서는 1회 계수 연산이 $O(1)$ word 연산이므로 실제 시간 스케일링을 지배하지만, 일반 다배장 **비트 복잡도(bit complexity)** 기준으로는 여기에 $M(b)$가 곱해져 $O((\ln n)^9)$(schoolbook 정수 곱셈) 또는 $\tilde{O}((\ln n)^8)$(FFT 정수 곱셈)이 됩니다.
   - 구현상 [include/deterministic_baselines.hpp](../include/deterministic_baselines.hpp)의 `aks_check_poly_round`는 별도의 64-bit 다항식 분기 없이 `24..128`-bit 전 구간에서 동일하게 `std::vector<mpz_class>`를 사용합니다(64-bit 정수 연산은 Step 2 `aks_find_r`에만 사용). Step B3 재실측 기준 `24-bit AKS`는 **`11,560.24 ms`**(`iqr_ms = 57.51 ms`, `(r, l_max) = (569, 563)`, `per_round_ms = 20.53 ms`, `t_round / (b · r^2) = 2.64 ns`), `32-bit AKS`는 **`98,240.13 ms`**(`iqr_ms = 0`, `(r, l_max) = (1009, 994)`, `per_round_ms = 98.83 ms`, `t_round / (b · r^2) = 3.03 ns`)입니다. 정규화 라운드 비용 `per_round_ms / (b · r^2)`가 `24..64`-bit에서 **`2.64~4.04 ns`**를 유지하다가 `96-bit` **`6.06 ns`**, `128-bit` **`7.45 ns`**로 상승하는 현상은 C++ 코드 경로 전환이 아니라, 다항식 계수 `poly[i] < n`이 **GMP 내부 단일 limb(`mpz_size == 1`, `mpn_addmul_1` 빠른 경로)에서 2-limb(`mpz_size == 2`, 다중 limb 곱셈 및 다중 limb 제수 `mpz_mod`)로 넘어가는 다배장 오버헤드**이며, 이로 인해 `24..128`-bit 전체 OLS 기울기가 $\alpha_{\text{AKS}} = \mathbf{7.636}$ ($R^2 = 0.9995$)로 측정됩니다.
3. **Trial Division Step Ratio (`16.0×` per `+8`-bit) & Cross-Track Consistency**:
   - 비트 폭이 `+8`-bit 늘어날 때 $\sqrt{n}$ 상한 증가에 따른 이론 비율 `16.0×` 대비, `24 → 32 → 40 → 48 → 56 → 64`-bit 단계별 비율은 재실측 CSV 기준 **`14.55× / 18.50× / 15.77× / 14.90× / 16.15×`**로 일치합니다.
   - 독립 측정된 Track 5의 `MillerGRH_LLS_Table` 중앙값(`64b`: `51.28 µs`, `128b`: `2.211 ms`, `256b`: `27.76 ms`, `512b`: `550.4 ms`, `1024b`: `12.13 s`)은 Track 2–4 실측값과 전 구간 `~5%`(`1.4–4.8%`) 이내에서 정합합니다.

### 6.2 Positioning vs. APR-CL & Certificate-Generating ECPP

Track 5에 `APR_CL`(`mpz_aprcl`, 약 `2,800`줄의 C 코드 + `300 KiB` 사전 계산 Jacobi-sum 테이블)을 직접 통합함으로써 **교과서적 무조건 다항 시간(`AKS`) — 극단적 단순 구현의 조건부 다항 시간(`Miller-GRH`) — 현대 실용 무조건 증명기(`APR-CL`)** 사이의 정량적 위계가 한 표 안에서 완성되었습니다. 여기에 더해 본 스위트 외부의 **ECPP**(경험적 복잡도 Heuristic $\tilde{O}((\ln n)^4)$, 대표 구현체 `Primo`·`FLINT`)는 타원곡선 및 Hilbert/Weber class polynomial 스택을 요구하는 대신 `APR-CL`에는 없는 **독립 검증 가능한 Primality Certificate**를 출력하며 수천 비트 이상에서 더욱 유리한 점근 스케일링을 제공합니다. 결국 본 실증은 "GRH가 증명되더라도 `Miller-GRH`가 실무 암호학(`GMP_BPSW`/`MR_Prob`)이나 대형 소수 무조건 증명(`APR-CL`/`ECPP`)을 대체하지 못하는 정량적 이유"와, 그럼에도 "단 수십 줄의 모듈러 거듭제곱만으로 구현 가능한 결정론적 다항 시간 기준점"이라는 파레토 프런티어상의 정확한 좌표를 동시에 제시합니다.

---

## 7. Practical Decision Matrix, Limitations & Reproduction

### 7.1 Algorithm Selection Guide

| Target Scenario | Recommended Algorithm | Empirical & Theoretical Rationale |
|---|---|---|
| $[0, N]$ ($N \le 10^8$) 대량 반복 질의 ($K > K^*(N)$) | **Segmented Bitset Sieve** | $N = 10^8$ 전처리 `22.39 ms` / `5.96 MiB`, 이후 질의당 `0.70–2.58 ns` (`3.9×10⁸ – 1.4×10⁹` q/s) |
| $n < 2^{64}$ 단건/소량 판정 ($n < 2^{32}$ 포함) | **Deterministic MR** (`MR_u32` / `MR_Sinclair7`) | GRH 가정 없이 **100% 무조건적 결정론적** 보장; 32-bit 소수 `0.27 µs`, 64-bit 소수 `1.13–1.22 µs` |
| $128 \sim 16{,}384$-bit 암호학·대수 실무 판정 | **`GMP_BPSW` / Probabilistic MR ($k = 40$)** | 1024-bit 소수에서 `GMP_BPSW` `1.22 ms`(`GRH` 대비 `10,094×`), `MR_Prob_k40` `12.1 ms`(오차 $\le 4^{-40} < 10^{-24}$, Arnault 함정 면역) |
| `> 64`-bit **무조건적 결정론적 소수 증명** | **`APR-CL` (`is_prime_aprcl`) / `ECPP`** | GRH 가정 불필요; `128-bit` `1.79 ms`, `1024-bit` **`1.50 s`**(`Miller-GRH` 대비 `8.07×` 고속; 인증서 필요 시 `ECPP`) |
| 최소 코드 교육·검증용 조건부 다항 시간 기준점 | **Miller–GRH (`LLS` + `PreFilter`)** | 수십 줄의 모듈러 거듭제곱으로 $O((\ln n)^4)$ 달성; `(64, 105)`-bit 소수에서 `APR-CL`보다 소폭 빠르며 `PreFilter` 결합 시 합성수 `0.030 ms` |

### 7.2 Methodological Caveats & Threats to Validity
1. **High-Bit Prime Sample Size**: `1024-bit` 일부 대조군(`Bach`, `PreFilter`, `PerCallSieve`, Track 5 `GRH_LLS`)과 `1536-bit LLS`(`77.3 s/prime`, `warmups = 1, trials = 3`)는 실행 시간 제약상 $n = 1$로 측정되었습니다. 단, `n = 1`에 기록된 trial 상대 IQR(Track 3 `1024b` `n = 1`: `Bach_Table` **`0.18%`**, `PreFilter` **`0.59%`**, `PerCallSieve` **`0.02%`**; Track 4A `1536b` `n = 1`: **`0.15%`**; Track 5 `1024b`: `GRH_LLS` **`0.96%`**, `APR_CL` **`0.37%`**)은 **단일 표본 반복 실행의 타이밍 안정성 지표**일 뿐, **서로 다른 소수 입력 간 분산 측정치가 아닙니다**(소수 입력은 조기 종료 없이 정확히 $\pi(B)$개 기저를 순회하므로 연산량 구조상 입력 간 변동이 작을 것으로 기대되나, $n = 1$에서는 입력 간 분포를 직접 추정할 수 없음).
2. **Projected Runtimes & Sustained Thermal Throttling**: `2048–16,384`-bit `Miller-GRH` 소수 실행 시간(`large_table` 등간격 기저 샘플링 $\times \pi(B)$, `MR_40 / 40` 교차 오차 `0.13%–3.15%`)과 `40–128`-bit `AKS` 실행 시간(1라운드 실측 $\times \ell_{\max}$; 단일 실행 `iqr_ms = 0` 행은 `32-bit` 전수 실측 및 `96/128-bit` 투영)은 단기 부스트 클럭 구간의 라운드 중앙값을 선형 외삽한 값입니다. 실제 수 시간~수십 일 연속 실행 시에는 CPU 전력 한계 및 열 스로틀링(boost-clock decay)으로 인해 벽시계 시간이 투영치보다 약 `10–25%` 길어질 수 있습니다.
3. **Sub-10 µs Timer Jitter & Single-Host Microarchitectural Specificity**: `15 ms` 미만 배치에는 자동 반복 확대 및 상대 IQR `> 10%` 재측정 가드를 적용했고 $K^*(N)$은 $K = 10^6$ 점근 처리율로 산출했습니다. 재실측 `results/track3_bigint.csv`에서는 `128-bit composites MR_Prob_k40`의 상대 IQR이 **`2.90%`**(`0.5270 ms`, `iqr = 0.0153 ms`)로 측정되어 Track 3 전 156행이 `10%` 가드 이내에 들어옵니다(최대 `9.28%`, `256b arnault_sprp MR_Prob_k40`). 모든 수치는 단일 호스트(`AMD Ryzen 5 7500F` Zen 4: `32 KiB` L1d / `1 MiB` L2 / `32 MiB` L3, `g++ 16.2.0 -march=native`, `GMP 6.3.0`) 기준이므로 캐시 경계($K^*(N)$)와 GMP Karatsuba/Toom/`mpn_redc_n` 전환 비트 폭은 타 마이크로아키텍처(예: Apple Silicon M-series, Intel Xeon)에서 달라질 수 있습니다.

### 7.3 Reproduction Commands (Windows MSYS2 UCRT64)
```powershell
# 1. Release 빌드 및 정확성 단위 테스트 (11 + 3 suites)
cmake -S . -B build -G Ninja -DCMAKE_C_COMPILER=C:/msys64/ucrt64/bin/gcc.exe -DCMAKE_CXX_COMPILER=C:/msys64/ucrt64/bin/g++.exe -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure

# 2. 벤치마크 실행 (results/*.csv 생성; --quick 추가 시 전 트랙 빠른 검증 가능)
.\build\benchmark.exe --track=1 --track=2
.\build\benchmark.exe --track=3
.\build\benchmark.exe --track=4a
.\build\benchmark.exe --track=4b
.\build\benchmark.exe --track=5

# 3. 6개 SVG 벡터 그래프 재생성 및 자동 XML/레이아웃 충돌 검증 (외부 Python 패키지 불필요)
C:\msys64\ucrt64\bin\python.exe scripts/plot_results.py
```
