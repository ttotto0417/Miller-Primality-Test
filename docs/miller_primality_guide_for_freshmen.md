# Miller's Deterministic Primality Test 프로젝트 해설서

> **대상 독자**: **Calculus I, II** 및 **Linear Algebra I, II**를 이수한 대학교 1학년 신입생
>
> **표기 원칙**: 모든 수학·전산학 전문 용어는 원어(English)로 표기하여 향후 전공 서적과 논문을 바로 읽을 수 있도록 구성했습니다.

## 1. 들어가며: 이 프로젝트는 왜 만들어졌을까?

인터넷 뱅킹, HTTPS 보안 접속, 블록체인 지갑의 핵심에는 **RSA Cryptography** 같은 공개키 암호가 있습니다. RSA 암호를 만들려면 **300자리(약 1024-bit) 이상의 거대한 Prime Number(소수)** 두 개를 빠르게 찾아내야 합니다.

그런데 어떤 거대한 정수 $n$이 Prime Number인지 Composite Number(합성수)인지 어떻게 판별할까요?

* **가장 단순한 방법 (Trial Division)**: $2$부터 $\sqrt{n}$까지 직접 나누어 봅니다. 300자리 수라면 약 $10^{150}$번 나누어야 하므로, 전 세계 슈퍼컴퓨터를 다 합쳐도 우주의 나이(약 $1.38 \times 10^{10}$년) 안에 끝나지 않습니다.

* **실무의 표준 (Miller–Rabin Probabilistic Test)**: 무작위 숫자(Random Base) $k$개를 뽑아 검사합니다. 단 $k=40$번만 검사해도 오답 확률이 $4^{-40} < 10^{-24}$보다 작아져 실무에서는 사실상 완벽하지만, 수학적으로는 여전히 **"확률적(Probabilistic)"** 알고리즘입니다.

* **1976년 Gary Miller의 꿈 (Deterministic Primality Test)**: 컴퓨터 과학자 Gary L. Miller는 수학계 최대의 난제 중 하나인 Generalized Riemann Hypothesis (GRH)가 참이라고 가정하면, 무작위 뽑기 없이도 **100% 확실하게(Deterministic)** 그리고 **Polynomial Time** $O((\ln n)^4)$ 안에 소수를 판별할 수 있음을 증명했습니다.

> [!NOTE]
> **프로젝트의 출발점 (2026년 11월의 충격)**
>
> 2026년 11월, 수학자 Levent Alpöge가 AI(Claude)와 협업하여 **Riemann Hypothesis (RH)** 및 Dirichlet $L$-function에 대한 **GRH**의 형식 증명(Lean Formal Proof)을 공개하면서 수학계에 큰 화제가 되었습니다(인간 수학계의 동료 심사 및 Clay Mathematics Institute의 검증 절차는 진행 중).
>
> 이 프로젝트는 "만약 GRH가 참이라면, 50년 동안 이론 속에만 머물렀던 Miller의 Deterministic Algorithm을 현대 C++와 고정밀 연산 라이브러리(GMP)로 직접 구현했을 때 실제로 얼마나 빠를까?"라는 질문에 답하기 위해 제작되었습니다.

## 2. 소수 판별의 핵심 원리: 시계 산술과 Strong Probable Prime (SPRP)

### 2.1 Modular Arithmetic과 Fermat's Little Theorem

정수론의 기본 언어는 시계처럼 나머지만 따지는 Modular Arithmetic(합동식)입니다. 두 정수 $x, y$를 $n$으로 나눈 나머지가 같을 때 $x \equiv y \pmod n$이라고 씁니다.

17세기 수학자 Pierre de Fermat는 모든 Prime Number $p$가 만족하는 놀라운 성질(**Fermat's Little Theorem**)을 발견했습니다.

$$
p\text{가 Prime이고 } \gcd(a, p) = 1 \text{ 이면, } \quad a^{p-1} \equiv 1 \pmod p
$$

이 성질을 뒤집어 생각하면, 어떤 수 $n$에 대해 $a^{n-1} \not\equiv 1 \pmod n$이라면 $n$은 **100% Composite Number**입니다! 이때 $a$를 합성수임을 폭로하는 Witness(증인)라고 부릅니다.

### 2.2 위장 합성수(Carmichael Number)와 SPRP 테스트

안타깝게도 역은 성립하지 않습니다. 예를 들어 $n = 561 = 3 \times 11 \times 17$은 Composite Number임에도, $561$과 서로소인 **모든** $a$에 대해 $a^{560} \equiv 1 \pmod{561}$을 만족합니다. 이런 교묘한 합성수를 **Carmichael Number**라고 합니다.

이를 해결하기 위해 Miller는 **Square Root of Unity(1의 제곱근)** 성질을 추가했습니다.
$n$이 Prime Number라면 방정식 $x^2 \equiv 1 \pmod n$의 해는 오직 $x \equiv 1$ 또는 $x \equiv -1 \pmod n$ 두 개뿐입니다(마치 실수에서 $x^2 = 1$의 해가 $\pm 1$뿐인 것과 같습니다). 하지만 Composite Number는 그 외의 **Non-trivial Square Root**를 가집니다.

따라서 홀수 $n > 2$에 대해 $n - 1 = 2^s \cdot d$ ($d$는 홀수)로 분해한 뒤, 주어진 Base $a$에 대해 다음 두 조건 중 하나를 만족하는지 검사합니다.

1. $a^d \equiv 1 \pmod n$, 또는

2. 어떤 $r \in \{0, 1, \dots, s-1\}$에 대해 $a^{2^r d} \equiv -1 \pmod n$

이 조건을 통과하는 수 $n$을 Base $a$에 대한 Strong Probable Prime (SPRP)이라고 부르며, 통과하지 못하면 $n$은 확실한 **Composite Number**입니다.

```mermaid
flowchart TD
    A["입력: 홀수 정수 n >= 3"] --> B["n - 1 = 2^s * d 분해 (d는 홀수)"]
    B --> C["GRH Bound 계산: B = floor( (ln n)^2 )"]
    C --> D["다음 Prime Base a <= B 선택"]
    D --> E{"a가 n을 나누는가? (n mod a == 0)"}
    E -- "Yes (단, a < n)" --> Z["결과: Composite Number (확정)"]
    E -- "No" --> F["x = a^d mod n 계산"]
    F --> G{"x == 1 또는 x == n - 1 ?"}
    G -- "Yes (Base a 통과)" --> K{"검사할 Prime Base가 남았는가?"}
    G -- "No" --> H["최대 s - 1번 반복: x = x^2 mod n"]
    H --> I{"반복 중 x == n - 1 도달?"}
    I -- "Yes (Base a 통과)" --> K
    I -- "No (Witness 발견!)" --> Z
    K -- "Yes" --> D
    K -- "No (모든 Base 통과)" --> P["결과: Prime Number (GRH 하에서 100% 확정)"]





```

## 3. Linear Algebra와 Calculus II로 이해하는 GRH의 마법

> [!TIP]
> **신입생이 가장 궁금해하는 질문**: *"도대체 Base* $a$*를 몇 개까지 검사해야 100% Prime Number라고 확신할 수 있나요?"*

### 3.1 Linear Algebra의 Subspace로 이해하는 Strong Liar

$n$과 서로소인 나머지들의 집합을 $(\mathbb{Z}/n\mathbb{Z})^*$라고 부릅니다. $n$이 Composite Number일 때, SPRP 테스트를 운 좋게 통과시켜 버리는 "거짓말쟁이 Base"들을 **Strong Liar**라고 합니다.

수학적으로 이 거짓말쟁이들은 $(\mathbb{Z}/n\mathbb{Z})^*$ 안에서 **Proper Subgroup(진부분군)** $H$ 안에 갇혀 있습니다. 아직 Abstract Algebra를 배우지 않았다면, **Linear Algebra I**에서 배운 Proper Subspace(진부분공간)를 떠올려 보세요!

* 3차원 벡터 공간 $\mathbb{R}^3$ 안에 놓인 2차원 평면(Proper Subspace) $W$를 생각해 봅시다.

* 평면 $W$는 $\mathbb{R}^3$ 전체에 비해 크기가 아주 작습니다.

* 마찬가지로 Composite Number $n$에 대해 Strong Liar들이 속한 집합의 크기는 전체의 **최대** $\frac{1}{4}$ **이하**입니다(Rabin의 정리).

여기서 두 알고리즘의 운명이 갈립니다.

* **Probabilistic Miller–Rabin**: $\mathbb{R}^3$ 공간에 무작위로 화살을 $40$번 던집니다. 화살이 $40$번 연속으로 좁은 평면 $W$ 안에만 꽂힐 확률은 $(1/4)^{40} \approx 8.27 \times 10^{-25}$ 이하입니다.

* **Deterministic Miller–GRH**: 무작위로 던지지 않고, $a = 2, 3, 5, 7, 11, \dots$ 순서대로 차근차근 검사합니다. 이때 "도대체 얼마나 멀리까지 가야 반드시 평면 $W$ 바깥에 있는 Witness를 하나 이상 만나는가?"를 보장해 주는 정리(Theorem)가 바로 **GRH**에서 나옵니다.

### 3.2 Calculus II의 $p$-series에서 GRH까지

**Calculus II**에서 배운 무한급수 $p$**-series**를 기억하시나요?

$$
\zeta(s) = \sum_{k=1}^{\infty} \frac{1}{k^s} = 1 + \frac{1}{2^s} + \frac{1}{3^s} + \frac{1}{4^s} + \cdots \quad (s > 1)
$$

이 함수의 변수 $s$를 복소수(Complex Number)로 확장한 것이 **Riemann Zeta Function** $\zeta(s)$입니다. 여기에 **Dirichlet Character** $\chi(k)$라는 주기적 가중치(Linear Algebra의 **Linear Functional**처럼 곱셈 구조를 보존하며 복소수로 보내는 함수)를 곱한 것이 **Dirichlet** $L$**-function**입니다.

$$
L(s, \chi) = \sum_{k=1}^{\infty} \frac{\chi(k)}{k^s}
$$

Generalized Riemann Hypothesis (GRH)는 모든 Dirichlet $L$-function의 비자명한 영점($L(s, \chi) = 0$)이 복소평면의 직선 $\mathrm{Re}(s) = \frac{1}{2}$ 위에만 놓여 있다는 명제입니다. 이것이 참이면 Prime Number들의 분포가 극도로 규칙적이 되며, 다음과 같은 강력한 상한(Bound)이 성립합니다.

* **Bach's Bound (1990)**: $a \le \lfloor 2(\ln n)^2 \rfloor$ 범위의 **모든 정수**를 검사하면 충분합니다.

* **Lamzouri–Li–Soundararajan (LLS, 2015)**: $n \ge 3000$에 대해 $a \le \lfloor (\ln n)^2 \rfloor$ 범위의 **Prime Number만** 검사해도 충분합니다!

### 3.3 Calculus II 적분으로 계산하는 Base의 개수: Prime Number Theorem (PNT)

그렇다면 $B = (\ln n)^2$ 이하의 Prime Number는 몇 개나 될까요? Prime Number Theorem (PNT)에 따르면 $x$ 이하의 소수 개수 $\pi(x)$는 다음과 같이 근사됩니다(Calculus II의 **Logarithmic Integral**!).

$$
\pi(x) \sim \int_2^x \frac{dt}{\ln t} \sim \frac{x}{\ln x}
$$

여기에 $x = (\ln n)^2$을 대입하면 우리가 검사해야 할 Prime Base의 개수를 얻습니다.

$$
\pi\big((\ln n)^2\big) \sim \frac{(\ln n)^2}{\ln\big((\ln n)^2\big)} = \frac{(\ln n)^2}{2 \ln\ln n}
$$

## 4. $O((\ln n)^4)$는 어디서 나왔는가? (Calculus I으로 읽는 시간복잡도)

알고리즘의 속도를 분석할 때는 입력 정수 $n$의 값 자체가 아니라 **자릿수(Bit-Length)** $b = \log_2 n = \frac{\ln n}{\ln 2}$에 대한 함수로 따집니다.

* **Trial Division**: $\sqrt{n} = 2^{b/2}$ → 자릿수 $b$에 대한 **Exponential Time** (지속 불가능)

* **Miller–GRH**: $\ln n$의 다항식 → **Polynomial Time**

Miller–GRH의 총 연산 시간 $T(n)$은 다음 두 항의 곱으로 결정됩니다.

$$
T(n) = \underbrace{\pi\big((\ln n)^2\big)}_{\text{검사할 Prime Base 수}} \times \underbrace{O(\ln n) \cdot M(\ln n)}_{\text{Base 1개당 Modular Exponentiation 비용}}
$$

여기서 $M(b)$는 $b$-bit 정수 두 개를 곱하는 시간입니다.

**1. 초등학생 방식 (Schoolbook Multiplication)**: $M(b) = O(b^2)$이면,

$$
T(n) = O\left(\frac{(\ln n)^2}{\ln\ln n} \cdot \ln n \cdot (\ln n)^2\right) = O\left(\frac{(\ln n)^5}{\ln\ln n}\right)
$$

**2. 초고속 FFT 곱셈 (Schönhage–Strassen / Harvey–van der Hoeven)**: $M(b) = O(b \ln b)$이면,

$$
T(n) = O\left(\frac{(\ln n)^2}{\ln\ln n} \cdot \ln n \cdot (\ln n \cdot \ln\ln n)\right) = O\big((\ln n)^4\big)
$$

놀랍게도 $\pi(B)$의 분모에 있던 $\ln\ln n$과 FFT 곱셈의 $\ln\ln n$이 정확히 약분되면서 깔끔한 $O((\ln n)^4)$가 탄생합니다!

![그래프 1: 이론적 시간복잡도 성장 비교 및 GRH Bound별 Base 개수](figures/fig1_freshmen.png)

> **그래프 1 해석**: 왼쪽(1A)은 자릿수 $b$가 커질 때 Trial Division($2^{b/2}$)이 얼마나 폭발적으로 치솟는지를 보여줍니다. 오른쪽(1B)은 본 프로젝트의 실측 데이터를 바탕으로 GRH Bound별 Base 개수를 비교한 것입니다. LLS(2015) 정리를 적용하면 Bach의 전체 정수 검사 대비 **1024-bit 기준 약 24배** Base 수가 줄어들지만, 여전히 `41,780개`를 검사해야 하므로 Miller–Rabin($k=40$)보다 **1,045배** 많은 Base를 돌려야 합니다.

## 5. 실제 C++ 벤치마크 결과로 확인하는 4가지 반전

이론적 복잡도만 봐서는 알 수 없는 현실 컴퓨터(CPU Cache, GMP 곱셈 알고리즘 전환, 입력 분포)의 세계를 본 프로젝트의 C++ 벤치마크 CSV 데이터로 확인해 봅시다.

### 반전 1: 작은 수($N \le 10^8$)에서는 고대 그리스 알고리즘(Sieve)과의 싸움

$N = 10^8$ 이하의 수들을 수만 번 이상 판별해야 한다면, 기원전 3세기에 발명된 Sieve of Eratosthenes(에라토스테네스의 체)로 소수 표를 미리 만들어 두는 것이 유리할 수 있습니다. 본 프로젝트는 Sieve의 초기 구축 비용($22.39\text{ ms}$, 메모리 `5.96 MiB`)과 1회 조회 비용(`1.45 ns`)을 측정하여 손익분기점(Break-Even Point) $K^*(N)$을 계산했습니다.

![그래프 2: Sieve of Eratosthenes vs. Point Primality Tests 손익분기점](figures/fig2_freshmen.png)

> **그래프 2 해석**: 왼쪽(2A)에서 $N=10^8$의 Prime들만 물어볼 때, 쿼리 수 $K$가 $5,316$**번**을 넘는 순간 Sieve의 누적 시간이 Miller–GRH(LLS)를 역전합니다. 오른쪽(2B)을 보면 질문하는 숫자의 분포가 `Primes Only`인지 `Uniform Random`인지에 따라 손익분기점이 $5,316$**에서** $76,999$**로 14배 이상** 달라집니다. 일반 무작위 숫자에는 짝수와 작은 합성수가 많아 Miller–GRH가 첫 단계에서 즉시 끝나버리기 때문입니다.

### 반전 2: 1024-bit에서의 극단적 비대칭성과 'Arnault 함정'

암호학에서 실제로 쓰이는 **1024-bit (약 309자리)** 정수에 대해, 입력 유형을 5가지(`Primes`, `Semiprimes`, `Composites`, `Carmichael`, `Arnault 10-SPRP`)로 나누어 `Miller–Rabin (k=40)`과 `Miller–GRH (LLS)`의 속도를 비교했습니다.

![그래프 3: 1024-bit 입력 유형별 Miller–Rabin vs. Miller–GRH 비교](figures/fig3_freshmen.png)

> **그래프 3 해석**:
>
> * **Prime Number에서는 참패**: `Miller–GRH`는 `41,808개`의 Base를 모두 통과해야만 소수라고 말할 수 있어 `12.42초`가 걸린 반면, `Miller–Rabin (k=40)`은 **`0.0111초`** 만에 끝나 **1,114배** 차이가 납니다.
>
> * **일반 Composite / Carmichael Number에서는 역전 승리**: 합성수는 Base $a = 2$ 하나만 검사해도 거의 즉시 탈락합니다. `Miller–GRH`는 고정된 작은 소수 $2$로 바로 시작하기 때문에, 매번 거대한 1024-bit 랜덤 Base를 뽑는 `Miller–Rabin`보다 오히려 **15\~17% 더 빠릅니다**.
>
> * **Arnault Pseudoprime 함정**: 앞선 10개의 작은 소수 Base $\{2, 3, 5, \dots, 29\}$를 모두 속이도록 특수 제작된 적대적 합성수 앞에서는, 순차적으로 검사하는 `Miller–GRH`가 10번 넘게 속아 넘어가며 `Miller–Rabin`보다 **9.1배 느려집니다**.

### 반전 3: Linear Algebra의 OLS와 Calculus의 극한으로 검증한 "$O((\ln n)^4)$의 진실"

이 프로젝트에서 가장 흥미로운 실험(Track 4)은 "실제 실행 시간 $T(n)$이 정말 $(\ln n)^4$에 비례하는가?"를 검증한 것입니다.

만약 $T(n) \approx C \cdot (\ln n)^\alpha$라면, 양변에 자연로그를 취해 직선 방정식으로 바꿀 수 있습니다.

$$
\ln T(n) = \ln C + \alpha \cdot \ln(\ln n)
$$

**Linear Algebra II**에서 배운 **Ordinary Least Squares (OLS)** 공식 $\hat{\beta} = (X^T X)^{-1} X^T y$를 사용해 $128\text{–}1536\text{-bit}$ 실측 데이터의 기울기 $\alpha$를 구하면 $\alpha = 4.247$ ($R^2 = 0.9980$)이 나옵니다. 언뜻 보면 $4$와 꽤 비슷해 보입니다!

하지만 **Calculus I의 극한(Limit)** 관점으로 한 단계 더 깊게 검증해 봅시다. 만약 $T(n) = \Theta((\ln n)^4)$ 구간에 정말 도달했다면, 비율 $\frac{T(n)}{(\ln n)^4}$는 $n$이 커질수록 일정한 상수로 수렴(평평해짐)해야 합니다.

![그래프 4: O((ln n)^4) 스케일링 OLS 검증 및 정규화 곡선](figures/fig4_freshmen.png)

> **그래프 4 해석**: 오른쪽(4B)의 빨간색 곡선 $T(n) / (\ln n)^4$를 보세요! 평평해지기는커녕 256-bit에서 1536-bit로 갈수록 **2.09배나 가파르게 상승**하고 있습니다(추정치 기준 16,384-bit에서는 6.3배 상승). 반면 파란색 곡선 $T(n) / ((\ln n)^5 / \ln\ln n)$은 계속 하락합니다.
>
> **이유는 명확합니다.** 4장에서 보았듯 순수 $O((\ln n)^4)$가 나오려면 곱셈 비용 $M(b)$가 **FFT 곱셈** $O(b \ln b)$ 영역에 진입해야 합니다. 하지만 GMP 라이브러리는 $128\text{–}1536\text{-bit}$ 구간에서 **Karatsuba / Toom-Cook** 곱셈($M(b) \approx b^{1.4 \sim 1.6}$)을 사용하며, FFT 곱셈은 보통 수만 bit 이상에서야 켜지기 때문입니다.

### 반전 4: Deterministic 알고리즘끼리만 붙으면? — Trial Division & AKS 압도 (Track 5)

앞선 반전 2에서는 확률론적 `Miller–Rabin`에 비해 `Miller–GRH`가 1,114배 느렸습니다. 그렇다면 **"확률적 오류를 전혀 허용하지 않는 Deterministic 알고리즘끼리만"** 공정하게 대결하면 어떨까요? Track 5에서는 `24-bit`부터 `128-bit`까지 4가지 결정론적 알고리즘을 정면 비교했습니다.

| 자릿수 (Bits) | `MR_Sinclair7` (고정 7 Base) | `Miller–GRH (LLS)` | `Trial Division` ($O(\sqrt{n})$) | `AKS` (Unconditional Poly-Time) | `Miller–GRH` 우위 (`vs TrialDiv` / `vs AKS`) | 
| ----- | ----- | ----- | ----- | ----- | ----- | 
| **24-bit** | `0.00041 ms` | **`0.00347 ms`** | `0.00173 ms` | `10.83초` *(실측)* | `0.50×` (TD 우위) / **`312만 배`** | 
| **32-bit** | `0.00052 ms` | **`0.00679 ms`** | `0.02401 ms` | `88.52초` *(실측)* | **`3.54×`** / **`1,300만 배`** | 
| **48-bit** | `0.00084 ms` | **`0.02364 ms`** | `7.102 ms` | `33.0분` *(투영)* | **`300.5×`** / **`8,370만 배`** | 
| **64-bit** | `0.00113 ms` | **`0.05144 ms`** | `1.70초` *(투영)* | `4.80시간` *(투영)* | **`33,032×`** / **`3.36억 배`** | 
| **96-bit** | 사용 불가 ($>2^{64}$) | **`0.823 ms`** | 사실상 불가 | `5.12일` *(투영)* | N/A / **`5.38억 배`** | 
| **128-bit** | 사용 불가 ($>2^{64}$) | **`2.224 ms`** | 사실상 불가 | `48.12일` *(투영)* | N/A / **`18.7억 배`** | 

![그래프 5: Deterministic 소수 판별 알고리즘 정면 비교 (24–128 bit)](figures/fig5_freshmen.png)

> **그래프 5 해석**: 왼쪽(5A)은 4가지 Deterministic 알고리즘의 실행 시간(ms, 로그 스케일)을 보여줍니다. 빨간색 `Trial Division`이 26-bit 부근에서 파란색 `Miller–GRH`를 추월당하며 수직에 가깝게 치솟고, 초록색 `MR_Sinclair7`은 $2^{64}$ 벽에서 종료됩니다. 오른쪽(5B)의 막대그래프는 `Miller–GRH`가 `Trial Division` 대비 최대 **3.3만 배(64-bit)**, `AKS` 대비 최대 **18.7억 배(128-bit)** 빠름을 한눈에 보여줍니다.

* **구간별 승자의 교체**: `24-bit`처럼 아주 작은 수에서는 단순 나눗셈인 `Trial Division`이 2배 빠르지만, 자릿수가 `8-bit` 늘 때마다 실행 시간이 정확히 `16배`씩 폭증하여 `32-bit`부터 `Miller–GRH`가 역전하고 `64-bit`에서는 **33,032배** 격차로 벌어집니다.

* **64-bit의 특수 왕자 `MR_Sinclair7`**: 64-bit 이하에서는 컴퓨터 전수 검증으로 찾아낸 단 7개의 Base만 쓰는 `MR_Sinclair7`이 가장 빠르지만(8.5\~45.7배 우위), $2^{64}$를 넘는 순간 결정론적 보장이 사라집니다.

* **유명한 AKS 알고리즘과의 압도적 격차**: 2002년 "소수 판별은 무조건적 Polynomial Time으로 풀린다($\mathbf{PRIMES \in P}$)"를 최초로 증명해 전 세계를 놀라게 한 **AKS Algorithm**은 다항식 링(Polynomial Ring) 연산의 숨겨진 상수가 너무 커서(Schoolbook 기준 $O((\ln n)^7)$, 실측 지수 $\alpha_{\text{AKS}} \approx 7.51$), `128-bit` 소수 하나를 판별하는 데 무려 **48.1일**이 걸립니다. 반면 `Miller–GRH`는 같은 수를 단 **`2.22 ms`** 만에 끝내 **18.7억 배** 빠릅니다.

> [!NOTE]
> **더 큰 세계: 현대 Unconditional Prover (`APR-CL`과 `ECPP`)**
>
> 실제 수학 소프트웨어(`PARI/GP`, `FLINT`, `Primo` 등)에서는 100자리 이상의 소수를 무조건적으로 증명할 때 `AKS` 대신 **APR-CL** (Cyclotomic Field 연산)이나 **ECPP** (Elliptic Curve 기반 Primality Certificate 생성)를 사용합니다. 이들은 `Miller–GRH`보다도 훨씬 빠르지만, 고급 대수적 정수론과 수천 줄 이상의 복잡한 코드가 필요합니다. 결국 `Miller–GRH`의 진짜 매력은 "단 수십 줄의 Modular Exponentiation만으로 100% Deterministic Polynomial Time을 구현할 수 있는 극단적 단순성"에 있습니다.

## 6. 한눈에 보는 요약 및 신입생을 위한 다음 학습 로드맵

| 항목 | Probabilistic Miller–Rabin ($k=40$) | Deterministic Miller–GRH (LLS, 2015) | 
| ----- | ----- | ----- | 
| **수학적 보장** | 오류 확률 $< 4^{-40} \approx 10^{-24}$ | **GRH가 참이면 오류 0% (Deterministic)** | 
| **이론적 시간복잡도** | $O(k (\ln n)^3)$ (Schoolbook) / $\tilde{O}(k (\ln n)^2)$ (FFT) | $O((\ln n)^5 / \ln\ln n)$ (Schoolbook) / $O((\ln n)^4)$ **(FFT)** | 
| **Deterministic 경쟁력 (128-bit)** | (확률론적 알고리즘) | **`2.22 ms`** (`AKS` 48.1일 대비 **18.7억 배** 고속) | 
| **1024-bit Prime 판별** | **0.0111초** (40 bases) *(참고: GMP Baillie–PSW `0.00115초`)* | **12.42초** (41,808 bases, 1,114배 느림) | 
| **1024-bit 일반 합성수** | 0.286 ms | **0.239 ms** (16% 빠름, $a=2$ 조기 탈출) | 
| **4096-bit Prime (추정)** | **0.55초** | **약 2시간** (7,171초) | 
| **실무적 의의** | RSA/TLS 등 현대 암호학의 절대 표준 | 단순 구현 Deterministic 영역의 압도적 승자이자 GRH의 실증적 이정표 | 

> [!IMPORTANT]
> **이 프로젝트가 주는 가장 큰 교훈**
>
> **Polynomial Time** 알고리즘이라고 해서 모두 실용적으로 빠른 것은 아닙니다. Asymptotic Notation(Big-O)은 $n \to \infty$ 극한에서의 성장률만 말해줄 뿐, 현실의 자릿수(24\~4096-bit)에서는 숨겨진 상수(Constant Factor), 곱셈 알고리즘의 전환 임계점(Karatsuba → Toom → FFT), 그리고 구현 단순성과 속도 사이의 트레이드오프(Pareto Frontier)가 실제 승패를 가릅니다.

### 더 공부해 보고 싶다면? (전공 과목 로드맵)

1. **Elementary Number Theory (초등정수론)**: Modular Arithmetic, Fermat's Little Theorem, Euler's Totient Function $\varphi(n)$, Quadratic Reciprocity를 엄밀하게 배웁니다.

2. **Abstract Algebra (현대대수학)**: 본 문서에서 Linear Algebra의 Subspace로 비유했던 **Group**, **Subgroup**, **Lagrange's Theorem**을 배우면 Strong Liar의 개수가 왜 최대 $1/4$인지 직접 증명할 수 있습니다.

3. **Algorithms & Complexity (알고리즘)**: Big-O Notation, Divide-and-Conquer(Karatsuba 곱셈), Fast Fourier Transform (FFT), 그리고 **P vs. BPP** 같은 복잡도 이론을 깊이 다룹니다.
