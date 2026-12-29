# 12장 — 선형계의 반복법

[레포지토리 안내](../../README.ko.md) | [English](Concepts_Lecture.md) | [한국어](Concepts_Lecture.ko.md)

> **최종 수정일:** 2026-12-29
>
> Applied Numerical Methods with Python for Engineers and Scientists, Chapra and Clough, Ch 12

> **학습 목표:**
> 1. Gauss-Seidel 방법과 Jacobi 방법으로 선형계를 반복해서 풀 수 있다
> 2. 대각 우위를 판정하고 수렴 조건으로서의 의미를 설명할 수 있다
> 3. 완화법이 반복법의 수렴을 어떻게 개선하는지 설명하고 적용할 수 있다
> 4. 전처리기와 반복 행렬의 스펙트럼 반경으로 반복법의 수렴을 분석할 수 있다
> 5. 대각 우위에서 반복 행렬의 노름이 1보다 작음을 보이고 완화 계수에 따른 수렴 속도를 비교할 수 있다
> 6. 연속 대입과 Newton-Raphson법으로 비선형 연립 방정식을 풀 수 있다

---

<br>

## 목차

- [1. 반복법 소개](#1-반복법-소개)
- [2. Gauss-Seidel 방법(Gauss-Seidel Method)](#2-gauss-seidel-방법gauss-seidel-method)
  - [2.1 문제 설정](#21-문제-설정)
  - [2.2 3x3 시스템에 대한 유도](#22-3x3-시스템에-대한-유도)
  - [2.3 위첨자를 사용한 반복 스킴](#23-위첨자를-사용한-반복-스킴)
  - [2.4 수렴 판정 기준](#24-수렴-판정-기준)
  - [2.5 예제 12.1: Gauss-Seidel 반복](#25-예제-121-gauss-seidel-반복)
- [3. 수렴과 대각 우위(Diagonal Dominance)](#3-수렴과-대각-우위diagonal-dominance)
  - [3.1 대각 우위 조건](#31-대각-우위-조건)
  - [3.2 예제: 3x3 대각 우위 검사](#32-예제-3x3-대각-우위-검사)
  - [3.3 충분 조건 vs. 필요 조건](#33-충분-조건-vs-필요-조건)
  - [3.4 대각 우위가 수렴을 보장하는 이유](#34-대각-우위가-수렴을-보장하는-이유)
- [4. Gauss-Seidel 방법의 행렬 형식](#4-gauss-seidel-방법의-행렬-형식)
  - [4.1 행렬 분할: L, D, U 분해](#41-행렬-분할-l-d-u-분해)
  - [4.2 반복의 행렬 형식](#42-반복의-행렬-형식)
- [5. Jacobi 반복법(Jacobi Iteration)](#5-jacobi-반복법jacobi-iteration)
  - [5.1 Gauss-Seidel과의 비교](#51-gauss-seidel과의-비교)
  - [5.2 성분 형식](#52-성분-형식)
  - [5.3 행렬 형식](#53-행렬-형식)
  - [5.4 Jacobi 반복의 예제](#54-jacobi-반복의-예제)
- [6. 완화법(Relaxation Method)](#6-완화법relaxation-method)
  - [6.1 완화 공식](#61-완화-공식)
  - [6.2 완화의 종류](#62-완화의-종류)
  - [6.3 3x3 시스템에 적용한 완화법](#63-3x3-시스템에-적용한-완화법)
  - [6.4 완화법의 행렬 형식 (SOR)](#64-완화법의-행렬-형식-sor)
  - [6.5 예제 12.2: lambda = 1.2인 완화법](#65-예제-122-lambda--12인-완화법)
  - [6.6 완화 계수와 수렴 속도](#66-완화-계수와-수렴-속도)
- [7. 전처리(Preconditioning)](#7-전처리preconditioning)
  - [7.1 일반 프레임워크](#71-일반-프레임워크)
  - [7.2 각 방법의 전처리기](#72-각-방법의-전처리기)
  - [7.3 오차 분석과 수렴](#73-오차-분석과-수렴)
  - [7.4 스펙트럼 반경(Spectral Radius)](#74-스펙트럼-반경spectral-radius)
  - [7.5 I - A의 고유값 관계](#75-i---a의-고유값-관계)
- [8. Python 구현](#8-python-구현)
  - [8.1 Gauss-Seidel 방법](#81-gauss-seidel-방법)
  - [8.2 Jacobi 방법](#82-jacobi-방법)
  - [8.3 완화법 (SOR)](#83-완화법-sor)
  - [8.4 대각 우위 검사](#84-대각-우위-검사)
- [9. 비선형 연립 방정식](#9-비선형-연립-방정식)
  - [9.1 연속 대입](#91-연속-대입)
  - [9.2 Newton-Raphson법](#92-newton-raphson법)
  - [9.3 Newton-Raphson법의 예제](#93-newton-raphson법의-예제)
  - [9.4 scipy.optimize.root](#94-scipyoptimizeroot)
  - [9.5 수렴 판정과 오차 추정](#95-수렴-판정과-오차-추정)
- [10. 흔한 실수](#10-흔한-실수)
- [요약](#요약)
- [점검 문제](#점검-문제)
- [참고 문헌](#참고-문헌)

---

<br>

## 1. 반복법 소개

반복법은 다음과 같이 근사해의 수열을 생성하여 선형계 $`[A]\{x\} = \{b\}`$를 푼다.

```math
\mathbf{x}^{k+1} := \Psi(\mathbf{x}^k), \quad k \geq 0
```

초기 추측 $`\mathbf{x}^0`$에서 시작하여 참해에 수렴할 때까지 매핑 $`\Psi`$를 반복해서 적용한다. 직접법(Gauss 소거법, LU 분해)은 반올림 오차를 무시하면 유한 번의 연산으로 정확한 답을 내지만, 반복법은 해에 점진적으로 접근하며 근사가 충분히 정확해지면 중단할 수 있다.

> **참고:** **직접법과 반복법의 비용.** 직접법은 $`O(n^3)`$의 비용이 들며 소규모에서 중규모 시스템에 잘 작동한다. 공학과 과학 계산에서 흔한 매우 크고 희소한 시스템에서는 반복법이 행렬-벡터 곱 수준의 연산만 필요하고 희소성을 활용할 수 있으므로 훨씬 효율적인 경우가 많다.

---

<br>

## 2. Gauss-Seidel 방법(Gauss-Seidel Method)

### 2.1 문제 설정

다음과 같은 표준 형식의 방정식 $`n`$개가 주어졌다고 가정한다.

```math
[A]_{n \times n} \{x\}_{n \times 1} = \{b\}_{n \times 1}
```

여기서 $`[A]`$는 계수 행렬, $`\{x\}`$는 미지 벡터, $`\{b\}`$는 우변 벡터이다.

### 2.2 3x3 시스템에 대한 유도

간단하게 $`3 \times 3`$ 시스템을 생각한다.

```math
\begin{bmatrix} a_{11} & a_{12} & a_{13} \\ a_{21} & a_{22} & a_{23} \\ a_{31} & a_{32} & a_{33} \end{bmatrix} \begin{Bmatrix} x_1 \\ x_2 \\ x_3 \end{Bmatrix} = \begin{Bmatrix} b_1 \\ b_2 \\ b_3 \end{Bmatrix}
```

각 행을 전개하면 다음과 같다.

```math
a_{11} x_1 = b_1 - a_{12} x_2 - a_{13} x_3
```

```math
a_{22} x_2 = b_2 - a_{21} x_1 - a_{23} x_3
```

```math
a_{33} x_3 = b_3 - a_{31} x_1 - a_{32} x_2
```

각 방정식을 대각 위치의 미지수에 대해 풀면 다음과 같다.

```math
x_1 = \frac{b_1 - a_{12} x_2 - a_{13} x_3}{a_{11}}
```

```math
x_2 = \frac{b_2 - a_{21} x_1 - a_{23} x_3}{a_{22}}
```

```math
x_3 = \frac{b_3 - a_{31} x_1 - a_{32} x_2}{a_{33}}
```

### 2.3 위첨자를 사용한 반복 스킴

Gauss-Seidel 방법은 반복 인덱스를 도입한다. 반복 $`j`$에서는 다음을 계산한다.

```math
x_1^{j} = \frac{b_1 - a_{12} x_2^{j-1} - a_{13} x_3^{j-1}}{a_{11}}
```

```math
x_2^{j} = \frac{b_2 - a_{21} x_1^{j} - a_{23} x_3^{j-1}}{a_{22}}
```

```math
x_3^{j} = \frac{b_3 - a_{31} x_1^{j} - a_{32} x_2^{j}}{a_{33}}
```

Gauss-Seidel의 핵심 특징은 **가장 최근에 계산된 값을 사용 가능한 즉시 사용**한다는 것이다. $`x_2^{j}`$를 계산할 때는 $`x_1^{j-1}`$이 아니라 현재 반복에서 방금 계산한 $`x_1^{j}`$를 사용한다. 마찬가지로 $`x_3^{j}`$를 계산할 때는 $`x_1^{j}`$와 $`x_2^{j}`$를 모두 사용한다.

> **참고:** **순차 갱신.** 새로 계산한 값을 같은 반복 안에서 바로 쓰는 이 성질이 Gauss-Seidel을 Jacobi 방법과 구분한다. 새로운 정보가 즉시 반영되므로 일반적으로 더 빠르게 수렴하지만, 계산이 본질적으로 순차적이어서 $`x_2^j`$는 $`x_1^j`$가 알려질 때까지 계산할 수 없다.

### 2.4 수렴 판정 기준

참해로 수렴할 때까지 절차를 반복한다. 각 변수의 **근사 상대 오차**는 다음과 같다.

```math
\varepsilon_{a,i} = \left| \frac{x_i^{j} - x_i^{j-1}}{x_i^{j}} \right| \times 100\%
```

**모든** 변수에 대해 $`\varepsilon_{a,i} \leq \varepsilon_s`$이면 반복을 멈춘다. 여기서 $`\varepsilon_s`$는 사용자가 지정한 허용 오차이다.

### 2.5 예제 12.1: Gauss-Seidel 반복

**주어진 시스템:**

```math
3x_1 - 0.1x_2 - 0.2x_3 = 7.85
```

```math
0.1x_1 + 7x_2 - 0.3x_3 = -19.3
```

```math
0.3x_1 - 0.2x_2 + 10x_3 = 71.4
```

**단계 1 (재배열):** 각 방정식을 대각 위치의 미지수에 대해 정리한다.

```math
x_1 = \frac{7.85 + 0.1x_2 + 0.2x_3}{3}
```

```math
x_2 = \frac{-19.3 - 0.1x_1 + 0.3x_3}{7}
```

```math
x_3 = \frac{71.4 - 0.3x_1 + 0.2x_2}{10}
```

**단계 2 (첫 번째 반복):** 초기 추측 $`\{x\}^0 = \{0, 0, 0\}`$에서 $`j = 1`$의 값을 계산한다.

```math
x_1^1 = \frac{7.85 + 0.1(0) + 0.2(0)}{3} = 2.616667
```

```math
x_2^1 = \frac{-19.3 - 0.1(2.616667) + 0.3(0)}{7} = -2.794524
```

```math
x_3^1 = \frac{71.4 - 0.3(2.616667) + 0.2(-2.794524)}{10} = 7.005610
```

$`x_2^1`$을 계산할 때 $`x_1^1`$을 바로 사용했고, $`x_3^1`$을 계산할 때 $`x_1^1`$과 $`x_2^1`$을 모두 사용했다는 점에 주목할 필요가 있다.

**단계 3 (두 번째 반복):** $`j = 2`$의 값을 계산한다.

```math
x_1^2 = \frac{7.85 + 0.1(-2.794524) + 0.2(7.005610)}{3} = 2.990557
```

```math
x_2^2 = \frac{-19.3 - 0.1(2.990557) + 0.3(7.005610)}{7} = -2.499625
```

```math
x_3^2 = \frac{71.4 - 0.3(2.990557) + 0.2(-2.499625)}{10} = 7.000291
```

**단계 4 (상대 오차 계산):** 반복 2의 상대 오차를 계산한다.

```math
\varepsilon_{a,1}^2 = \left| \frac{2.990557 - 2.616667}{2.990557} \right| \times 100\% = 12.5\%
```

$`x_2`$와 $`x_3`$의 상대 오차는 각각 $`11.8\%`$와 $`0.0760\%`$이다.

**모든** 상대 오차가 사용자 지정 허용 오차 $`\varepsilon_s`$보다 작아질 때까지 이 절차를 반복한다. 세 번째 반복의 값은 $`x_1 = 3.000032`$, $`x_2 = -2.499988`$, $`x_3 = 6.999999`$이며, 참해는 $`x_1 = 3`$, $`x_2 = -2.5`$, $`x_3 = 7`$이다.

---

<br>

## 3. 수렴과 대각 우위(Diagonal Dominance)

### 3.1 대각 우위 조건

Gauss-Seidel 방법은 일부 시스템에서 **발산할 수 있다**. 그러나 시스템이 **대각 우위(diagonally dominant)** 이면 **반드시 수렴한다**.

행렬이 대각 우위라는 것은 모든 행 $`i`$에 대해 다음이 성립한다는 뜻이다.

```math
|a_{ii}| > \sum_{\substack{j=1 \\ j \neq i}}^{n} |a_{ij}|
```

즉, 각 대각 원소의 절댓값이 해당 행의 다른 모든 원소의 절댓값 합보다 **엄격하게 크다**. 이 조건을 엄밀한 대각 우위(strict diagonal dominance)라고도 하며, 이 장에서 대각 우위는 이 엄밀한 조건을 뜻한다.

### 3.2 예제: 3x3 대각 우위 검사

$`3 \times 3`$ 시스템을 생각한다.

```math
\begin{bmatrix} a_{11} & a_{12} & a_{13} \\ a_{21} & a_{22} & a_{23} \\ a_{31} & a_{32} & a_{33} \end{bmatrix} \begin{Bmatrix} x_1 \\ x_2 \\ x_3 \end{Bmatrix} = \begin{Bmatrix} b_1 \\ b_2 \\ b_3 \end{Bmatrix}
```

검증할 세 가지 조건은 다음과 같다.

```math
|a_{11}| > |a_{12}| + |a_{13}|
```

```math
|a_{22}| > |a_{21}| + |a_{23}|
```

```math
|a_{33}| > |a_{31}| + |a_{32}|
```

예제 12.1에서는 $`|3| > |-0.1| + |-0.2|`$, $`|7| > |0.1| + |-0.3|`$, $`|10| > |0.3| + |-0.2|`$이다. 모든 조건이 성립하므로 수렴이 보장된다.

### 3.3 충분 조건 vs. 필요 조건

대각 우위는 수렴의 **충분 조건**이지만 **필요 조건은 아니다**.

- 행렬이 대각 우위이면 수렴이 보장된다.
- 행렬이 대각 우위가 **아니어도** 방법이 **수렴할 수 있다** (다만 보장되지는 않는다).
- Gauss-Seidel 방법은 **대칭 양정치(symmetric positive definite)** 행렬에서도 수렴한다.

> **참고:** **행 교환으로 대각 우위 만들기.** 원래 형태에서 대각 우위가 아닌 시스템도 행을 교환(피봇팅)하면 대각 우위가 되는 경우가 있다. 6.5절의 예제 12.2가 이 전략을 사용한다.

### 3.4 대각 우위가 수렴을 보장하는 이유

Jacobi 방법의 반복 행렬 $`M_J = -\tilde{D}^{-1}(\tilde{L} + \tilde{U})`$(4절, 7절)는 대각 성분이 0이고, 비대각 성분이 $`(M_J)_{ij} = -a_{ij}/a_{ii}`$이다. 따라서 $`i`$행의 절댓값 합은 다음과 같다.

```math
\sum_{j \neq i}\left|\frac{a_{ij}}{a_{ii}}\right| = \frac{\sum_{j \neq i}|a_{ij}|}{|a_{ii}|}
```

계수 행렬이 엄격한 대각 우위이면 모든 행에서 이 값이 1보다 작으므로, 행합 노름(11장)으로 $`\|M_J\|_\infty < 1`$이다. 한편 어떤 유도 노름에 대해서도 고유값은 노름을 넘지 못한다. $`M\mathbf{v} = \mu\mathbf{v}`$이면 $`|\mu|\,\|\mathbf{v}\| = \|M\mathbf{v}\| \leq \|M\|\,\|\mathbf{v}\|`$이기 때문이다. 따라서 $`\rho(M_J) \leq \|M_J\|_\infty < 1`$이고, 7.4절의 조건에 의해 Jacobi 방법은 어떤 초기 추측에서도 수렴한다. 이 부등식은 오차가 매 반복 적어도 $`\|M_J\|_\infty`$배로 줄어든다는 정량적 보장, 즉 $`\|\mathbf{e}^{k+1}\|_\infty \leq \|M_J\|_\infty\,\|\mathbf{e}^k\|_\infty`$도 준다.

예제 12.1의 행렬에서는 행마다 $`0.3/3 = 0.1`$, $`0.4/7 \approx 0.057`$, $`0.5/10 = 0.05`$이므로 $`\|M_J\|_\infty = 0.1`$이다. 오차는 반복마다 적어도 10분의 1로 줄어들며, 실제 스펙트럼 반경은 $`\rho(M_J) \approx 0.048`$로 이 한계보다 더 작다.

Gauss-Seidel 방법에 대해서도 비슷한 논증이 성립한다. $`i`$행에서 대각 앞쪽과 뒤쪽 성분의 상대 크기를 $`\alpha_i = \sum_{j<i}|a_{ij}|/|a_{ii}|`$, $`\beta_i = \sum_{j>i}|a_{ij}|/|a_{ii}|`$라 하면, 앞쪽 성분에 새 값이 쓰이므로 $`|e_i^{k+1}| \leq \alpha_i\|\mathbf{e}^{k+1}\|_\infty + \beta_i\|\mathbf{e}^k\|_\infty`$이다. 이 부등식을 오차의 최대 성분이 나타나는 행에서 정리하면 $`\|\mathbf{e}^{k+1}\|_\infty \leq \max_i \frac{\beta_i}{1 - \alpha_i}\,\|\mathbf{e}^k\|_\infty`$를 얻는다. 엄격한 대각 우위이면 $`\alpha_i + \beta_i < 1`$이므로 $`\beta_i/(1 - \alpha_i) < 1`$이 되어 Gauss-Seidel 방법도 수렴한다. 예제 12.1에서는 이 값이 행마다 0.1, 0.0435, 0이어서 한계는 0.1이고, 실제 $`\rho(M_{GS}) \approx 0.0065`$이다.

지금까지의 결과를 조건과 함께 정리하면 다음과 같다. 교재도 대각 우위를 Gauss-Seidel 방법이 수렴하기 위한 충분 조건으로 제시한다.

**정리.** 계수 행렬 $`A`$가 엄격한 행 대각 우위, 즉 모든 $`i`$에 대해 $`|a_{ii}| > \sum_{j \neq i}|a_{ij}|`$이면 Jacobi 방법과 Gauss-Seidel 방법은 어떤 초기 추측에서 시작해도 $`A\mathbf{x} = \mathbf{b}`$의 유일한 해로 수렴한다. 또 $`A`$가 대칭 양정치이면 대각 우위가 아니어도 Gauss-Seidel 방법은 수렴한다.

이 정리에서 주의할 조건은 세 가지이다. 첫째, 부등식이 등호 없이 모든 행에서 성립해야 한다(6.6절의 행렬처럼 등호인 행이 있는 약한 대각 우위는 추가 조건 없이는 수렴을 보장하지 않는다). 둘째, 조건은 충분 조건이므로 정리를 만족하지 않는 행렬도 3.3절처럼 수렴할 수 있다. 셋째, 대칭 양정치 조건은 Gauss-Seidel 방법에 대한 것이며, 같은 조건에서 Jacobi 방법은 수렴하지 않을 수 있다. 엄격한 대각 우위 행렬은 대각 성분이 0이 아니므로 반복식의 나눗셈이 항상 정의되고, 정칙 행렬이어서 해가 유일하다는 점도 이 정리에 들어 있다.

---

<br>

## 4. Gauss-Seidel 방법의 행렬 형식

### 4.1 행렬 분할: L, D, U 분해

계수 행렬 $`[A]`$는 다음과 같이 분해할 수 있다.

```math
[A] = \tilde{L} + \tilde{D} + \tilde{U}
```

여기서 각 행렬은 다음과 같다.

- $`\tilde{L}`$은 $`[A]`$의 **엄밀 하삼각** 부분이다 (대각선 아래 원소만 남기고 대각선과 그 위는 0).
- $`\tilde{D}`$는 $`[A]`$의 **대각** 행렬이다 (대각 원소만).
- $`\tilde{U}`$는 $`[A]`$의 **엄밀 상삼각** 부분이다 (대각선 위 원소만 남기고 대각선과 그 아래는 0).

$`3 \times 3`$ 경우는 다음과 같다.

```math
\tilde{L} = \begin{bmatrix} 0 & 0 & 0 \\ a_{21} & 0 & 0 \\ a_{31} & a_{32} & 0 \end{bmatrix}, \quad \tilde{D} = \begin{bmatrix} a_{11} & 0 & 0 \\ 0 & a_{22} & 0 \\ 0 & 0 & a_{33} \end{bmatrix}, \quad \tilde{U} = \begin{bmatrix} 0 & a_{12} & a_{13} \\ 0 & 0 & a_{23} \\ 0 & 0 & 0 \end{bmatrix}
```

> **참고:** **LU 분해와의 차이.** 이 $`\tilde{L} + \tilde{D} + \tilde{U}`$ 분할은 10장의 LU 분해와 다르다. 여기서 $`\tilde{L}`$, $`\tilde{D}`$, $`\tilde{U}`$는 원래 행렬 $`A`$의 부분을 그대로 떼어 낸 것이며 소거를 수행하지 않는다. LU 인수와 구별하기 위해 틸데 표기를 사용한다.

### 4.2 반복의 행렬 형식

Gauss-Seidel 방정식을 행렬 형식으로 재배열하면 다음과 같다.

```math
[\tilde{L} + \tilde{D}]\{x\}^{j} = \{b\} - [\tilde{U}]\{x\}^{j-1}
```

$`\tilde{L}_* = \tilde{L} + \tilde{D}`$($`A`$의 대각선을 포함한 하삼각 부분)로 놓으면 행렬-벡터 형식은 다음과 같다.

```math
\{x\}^{j} = (\tilde{L}_*)^{-1}\left(\{b\} - [\tilde{U}]\{x\}^{j-1}\right)
```

좌변은 **하삼각** 시스템이므로 **전진 대입**으로 효율적으로 풀 수 있으며, 역행렬을 명시적으로 구할 필요가 없다.

---

<br>

## 5. Jacobi 반복법(Jacobi Iteration)

### 5.1 Gauss-Seidel과의 비교

**Jacobi 반복법**은 Gauss-Seidel 방법과 비슷하지만, $`j`$번째 반복의 모든 변수를 **오직** $`(j-1)`$번째 반복 값만으로 갱신한다. 같은 반복 안에서 새로 계산한 값은 사용하지 않는다.

| 특성 | Gauss-Seidel | Jacobi |
|---|---|---|
| 갱신 전략 | 최신 값을 즉시 사용 | 이전 반복 값만 사용 |
| 병렬성 | 순차적 (갱신 순서에 의존) | **자연적으로 병렬** (모든 갱신이 독립) |
| 수렴 속도 | 일반적으로 빠름 | 일반적으로 느림 |
| 저장 공간 | 해 벡터 1개 | 2개 필요 (이전 값과 새 값) |

*표 1. Gauss-Seidel 방법과 Jacobi 방법의 비교*

Jacobi 방법도 $`[A]`$가 대각 우위이면 참해로 수렴한다.

### 5.2 성분 형식

$`3 \times 3`$ 시스템에서 Jacobi 반복은 다음을 계산한다.

```math
x_1^{j} = \frac{b_1 - a_{12} x_2^{j-1} - a_{13} x_3^{j-1}}{a_{11}}
```

```math
x_2^{j} = \frac{b_2 - a_{21} x_1^{j-1} - a_{23} x_3^{j-1}}{a_{22}}
```

```math
x_3^{j} = \frac{b_3 - a_{31} x_1^{j-1} - a_{32} x_2^{j-1}}{a_{33}}
```

우변의 **모든** 값이 위첨자 $`j-1`$을 사용한다는 점에 주목할 필요가 있다. 따라서 각 $`x_i^j`$를 **독립적으로** 계산할 수 있으며, 이것이 Jacobi 방법이 병렬 계산에 적합한 이유이다.

### 5.3 행렬 형식

```math
[\tilde{D}]\{x\}^{j} = \{b\} - [\tilde{L} + \tilde{U}]\{x\}^{j-1}
```

```math
\{x\}^{j} = [\tilde{D}]^{-1}\left(\{b\} - [\tilde{L} + \tilde{U}]\{x\}^{j-1}\right)
```

$`\tilde{D}`$가 대각 행렬이므로 역행렬은 대각 원소의 역수 $`[\tilde{D}]^{-1}_{ii} = 1/a_{ii}`$로 바로 얻는다.

### 5.4 Jacobi 반복의 예제

예제 12.1의 시스템을 같은 초기 추측 $`\{x\}^0 = \{0, 0, 0\}`$에서 Jacobi 방법으로 푼다. 첫 반복은 이전 값이 모두 0이므로 $`x_1^1 = 7.85/3 = 2.616667`$, $`x_2^1 = -19.3/7 = -2.757143`$, $`x_3^1 = 71.4/10 = 7.14`$이다. Gauss-Seidel 방법과 달리 $`x_2^1`$에 $`x_1^1`$을 쓰지 않으므로 $`x_2^1`$이 $`-2.794524`$가 아니다. 둘째 반복부터도 직전 반복의 값만 쓴다.

반복을 이어 가며 참해 $`(3,\ -2.5,\ 7)`$과의 최대 오차를 Gauss-Seidel 방법과 비교하면 다음과 같다.

| $`k`$ | Jacobi $`x_1^k`$ | Jacobi $`x_2^k`$ | Jacobi $`x_3^k`$ | Jacobi 최대 오차 | Gauss-Seidel 최대 오차 |
|-----:|-----:|-----:|-----:|-----:|-----:|
| 1 | 2.616667 | -2.757143 | 7.140000 | $`3.83 \times 10^{-1}`$ | $`3.83 \times 10^{-1}`$ |
| 2 | 3.000762 | -2.488524 | 7.006357 | $`1.15 \times 10^{-2}`$ | $`9.44 \times 10^{-3}`$ |
| 3 | 3.000806 | -2.499738 | 7.000207 | $`8.06 \times 10^{-4}`$ | $`3.19 \times 10^{-5}`$ |
| 4 | 3.000022 | -2.500003 | 6.999981 | $`2.25 \times 10^{-5}`$ | $`3.52 \times 10^{-7}`$ |
| 5 | 2.999999 | -2.500001 | 6.999999 | $`1.35 \times 10^{-6}`$ | - |
| 6 | 3.000000 | -2.500000 | 7.000000 | $`8.63 \times 10^{-8}`$ | - |

*표 2. 예제 12.1의 Jacobi 반복값과 두 방법의 최대 오차*

Jacobi 방법은 오차가 반복마다 대략 $`\rho(M_J) \approx 0.048`$배, Gauss-Seidel 방법은 $`\rho(M_{GS}) \approx 0.0065`$배로 줄어든다. 한 반복에 얻는 정확한 자릿수는 $`-\log_{10}\rho`$이므로 각각 약 1.3자리와 2.2자리이고, 같은 정확도에 Gauss-Seidel 방법이 반복을 약 60%만 쓴다. 대신 Jacobi 방법은 한 반복 안의 계산이 서로 독립이어서 병렬로 처리할 수 있다.

---

<br>

## 6. 완화법(Relaxation Method)

### 6.1 완화 공식

완화법은 **수렴을 향상**시키기 위해 Gauss-Seidel 방법을 약간 수정한 것이다. 이전 값과 새로 계산한 Gauss-Seidel 값을 가중 인수로 결합하는 것이 핵심 아이디어이다.

```math
x_i^{\text{new}} = \lambda \, x_i^{\text{new(GS)}} + (1 - \lambda) \, x_i^{\text{old}}
```

여기서 $`\lambda`$는 $`0`$과 $`2`$ 사이의 값을 갖는 가중 인수이고, $`x_i^{\text{new(GS)}}`$는 표준 Gauss-Seidel 방법이 계산할 값이다.

### 6.2 완화의 종류

| $`\lambda`$ 범위 | 명칭 | 효과 |
|---|---|---|
| $`\lambda = 1`$ | 수정 없음 | 표준 Gauss-Seidel 방법 |
| $`0 < \lambda < 1`$ | **부족 완화(Under-relaxation)** | 진동을 감쇠; 비수렴 시스템에 도움이 될 수 있음 |
| $`1 < \lambda < 2`$ | **과완화(Over-relaxation)** (SOR) | Gauss-Seidel이 느릴 때 수렴을 가속 |

*표 3. 완화 계수의 범위에 따른 완화의 종류*

> **참고:** **최적 완화 계수.** $`\lambda`$의 최적값은 문제에 따라 다르며 일반적으로 미리 알 수 없다. SOR(연속 과완화) 방법에는 특수한 행렬 구조(예: 삼중 대각 시스템)에 대한 이론적 결과가 있지만, 실제로는 $`\lambda`$를 실험적으로 정하는 경우가 많다. $`\lambda`$가 $`0 < \lambda < 2`$를 벗어나면 SOR 반복은 수렴하지 않는다.

### 6.3 3x3 시스템에 적용한 완화법

$`3 \times 3`$ 시스템의 완화 갱신은 다음과 같다.

```math
x_1^{\text{new}} = \frac{b_1 - a_{12} x_2^{\text{old}} - a_{13} x_3^{\text{old}}}{a_{11}} \cdot \lambda + (1 - \lambda) \, x_1^{\text{old}}
```

```math
x_2^{\text{new}} = \frac{b_2 - a_{21} x_1^{\text{new}} - a_{23} x_3^{\text{old}}}{a_{22}} \cdot \lambda + (1 - \lambda) \, x_2^{\text{old}}
```

```math
x_3^{\text{new}} = \frac{b_3 - a_{31} x_1^{\text{new}} - a_{32} x_2^{\text{new}}}{a_{33}} \cdot \lambda + (1 - \lambda) \, x_3^{\text{old}}
```

Gauss-Seidel 패턴이 유지된다는 점에 주목할 필요가 있다. $`x_1^{\text{new}}`$은 $`x_2^{\text{new}}`$ 계산에 쓰이고, 둘 다 $`x_3^{\text{new}}`$ 계산에 쓰인다.

### 6.4 완화법의 행렬 형식 (SOR)

성분 형식을 전개하고 항을 정리하면 완화법의 행렬 형식은 다음과 같다.

```math
[\tilde{D} + \lambda \tilde{L}]\{x\}^{\text{new}} = \lambda\{b\} - \left(\lambda[\tilde{U}] + (\lambda - 1)[\tilde{D}]\right)\{x\}^{\text{old}}
```

**유도 개요:**

성분 형식에서 출발하여 양변에 $`a_{ii}`$를 곱하면 다음과 같다.

```math
a_{ii} x_i^{\text{new}} = \left(b_i - \sum_{k<i} a_{ik} x_k^{\text{new}} - \sum_{k>i} a_{ik} x_k^{\text{old}}\right) \lambda + (1-\lambda) \, a_{ii} \, x_i^{\text{old}}
```

전개하고 재배열하면 다음과 같다.

```math
a_{ii} x_i^{\text{new}} = \lambda b_i - \lambda \sum_{k>i} a_{ik} x_k^{\text{old}} + (1-\lambda) a_{ii} x_i^{\text{old}} - \lambda \sum_{k<i} a_{ik} x_k^{\text{new}}
```

위첨자가 new인 항을 좌변으로, old인 항을 우변으로 옮기고 행렬 표기로 모으면 최종 행렬 형식이 된다.

### 6.5 예제 12.2: lambda = 1.2인 완화법

$`\lambda = 1.2`$, 중지 기준 $`\varepsilon_s = 10\%`$로 다음 시스템을 푼다.

```math
-3x_1 + 12x_2 = 9, \qquad 10x_1 - 2x_2 = 8
```

이 순서로는 대각 우위가 아니므로 두 행을 바꾸어 $`10x_1 - 2x_2 = 8`$, $`-3x_1 + 12x_2 = 9`$로 쓴다. 그러면 $`|10| > |-2|`$이고 $`|12| > |-3|`$이어서 시스템이 대각 우위가 된다. 각 식을 대각 위치의 미지수에 대해 정리한 Gauss-Seidel 갱신식은 다음과 같다.

```math
x_1^{j} = \frac{8 + 2x_2^{j-1}}{10}, \quad x_2^{j} = \frac{9 + 3x_1^{j}}{12}
```

반복 1은 초기 추측 $`x_1^0 = x_2^0 = 0`$에서 시작한다. Gauss-Seidel 값 $`x_1^1 = 0.8`$에 6.1절의 완화를 적용하면 $`x_1^{\text{new}} = 1.2(0.8) + (-0.2)(0) = 0.96`$이다. 6.3절처럼 이 완화된 값으로 $`x_2^1 = (9 + 3(0.96))/12 = 0.99`$를 계산한 뒤 다시 완화하면 $`x_2^{\text{new}} = 1.2(0.99) + (-0.2)(0) = 1.188`$이다. 같은 갱신을 이어 가면 완화 후의 값과 근사 상대 오차 $`\varepsilon_{a,i} = |(x_i^{\text{new}} - x_i^{\text{old}})/x_i^{\text{new}}| \times 100\%`$는 다음과 같다.

- 반복 1: $`(x_1, x_2) = (0.96,\ 1.188)`$
- 반복 2: $`(x_1, x_2) = (1.05312,\ 0.978336)`$, $`\varepsilon_{a,1} = 8.84\%`$, $`\varepsilon_{a,2} = 21.43\%`$
- 반복 3: $`(x_1, x_2) = (0.984177,\ 0.999586)`$, $`\varepsilon_{a,1} = 7.01\%`$, $`\varepsilon_{a,2} = 2.13\%`$

반복 2에서는 $`\varepsilon_{a,2} > \varepsilon_s = 10\%`$이므로 반복을 계속하고, 반복 3에서 두 오차가 모두 $`10\%`$ 미만이 되어 멈춘다. 참해는 $`x_1 = 1`$, $`x_2 = 1`$이다. $`x_1`$이 0.96, 1.053, 0.984로 참해의 양쪽을 오가는 것은 $`\lambda > 1`$의 과완화가 Gauss-Seidel 값보다 한 걸음 더 나아가기 때문이다.

### 6.6 완화 계수와 수렴 속도

완화 계수가 수렴 속도에 미치는 영향은 큰 문제에서 분명하게 드러난다. 대각 성분이 2, 상대각선과 하대각선 성분이 $`-1`$인 $`20 \times 20`$ 삼중 대각 행렬(9장)을 계수로 하고 해가 모두 1이 되도록 $`b`$를 정한 뒤, 초기 추측 0에서 최대 오차가 $`10^{-6}`$보다 작아질 때까지 반복한다. 이 행렬은 대각 성분이 비대각 성분의 합과 같은 약한 대각 우위여서 반복이 수렴하기는 하지만 느리다.

| 방법 | 스펙트럼 반경 $`\rho(M)`$ | 반복 횟수 |
|:-----|-----:|-----:|
| Jacobi | 0.9888 | 1252 |
| Gauss-Seidel ($`\lambda = 1`$) | 0.9778 | 627 |
| SOR, $`\lambda = 1.2`$ | 0.9666 | 416 |
| SOR, $`\lambda = 1.5`$ | 0.9317 | 201 |
| SOR, $`\lambda = 1.7`$ | 0.8479 | 90 |
| SOR, $`\lambda = 1.7406`$ (최적) | 0.7406 | 61 |
| SOR, $`\lambda = 1.9`$ | 0.9000 | 127 |

*표 4. 20x20 삼중 대각 문제에서 완화 계수에 따른 스펙트럼 반경과 반복 횟수*

![그림 1. 20x20 삼중 대각 문제의 오차 이력과 완화 계수에 따른 SOR 반복 행렬의 스펙트럼 반경](../../images/Ch12_SOR-Convergence.png)

*그림 1. 20x20 삼중 대각 문제의 오차 이력과 완화 계수에 따른 SOR 반복 행렬의 스펙트럼 반경*

오차를 $`10^{-6}`$배로 줄이는 데 필요한 반복 횟수는 $`k \approx \log(10^{-6})/\log\rho`$이므로, $`\rho`$가 1에 가까울수록 반복 횟수가 급격히 늘어난다. Jacobi 방법의 $`\rho = 0.9888`$에서는 $`6/0.00488 \approx 1230`$회, 최적 SOR의 $`\rho = 0.7406`$에서는 $`6/0.130 \approx 46`$회로 예측되며, 실제 횟수(1252회, 61회)는 초기 오차의 크기와 반복 초반의 과도 현상 때문에 이보다 조금 많다. Gauss-Seidel 방법의 스펙트럼 반경은 Jacobi 방법의 제곱($`0.9888^2 = 0.9778`$)이어서 반복 횟수가 정확히 절반에 가깝다.

그림 1의 오른쪽에서 $`\rho(M)`$은 $`\lambda`$가 커지면서 천천히 줄다가 최적값 근처에서 뾰족한 최솟값을 가지고, 그 뒤로는 $`\rho = \lambda - 1`$로 직선을 따라 커진다($`\lambda = 1.9`$에서 0.9). 최적값보다 조금 작게 고르면 수렴이 크게 느려지고 조금 크게 고르면 덜 느려지므로, 정확한 최적값을 모를 때는 약간 크게 추정하는 편이 안전하다.

> **참고:** **삼중 대각 행렬의 최적 완화 계수.** 이 예제처럼 블록 삼중 대각 구조를 가진 행렬(일관 순서 행렬)에서는 Jacobi 방법의 스펙트럼 반경 $`\rho_J`$로 최적 완화 계수를 미리 계산할 수 있다는 고전적인 결과가 있다. 그 값은 $`\lambda_{opt} = 2/\bigl(1 + \sqrt{1 - \rho_J^2}\bigr)`$이고, 이때 $`\rho(M) = \lambda_{opt} - 1`$이다. 이 예제의 $`\rho_J = \cos(\pi/21) \approx 0.98883`$을 넣으면 $`\lambda_{opt} \approx 1.7406`$, $`\rho \approx 0.7406`$으로 표 4와 일치한다. 일반 행렬에는 이런 공식이 없어 6.2절의 참고처럼 실험으로 정한다.

---

<br>

## 7. 전처리(Preconditioning)

### 7.1 일반 프레임워크

Gauss-Seidel, Jacobi, 완화법의 세 반복법은 모두 선형계 $`A\mathbf{x} = \mathbf{b}`$를 풀기 위한 **전통적 반복법**이며, 이 선형계를 식 (1)이라 한다.

$`A`$의 근사인 **전처리기(preconditioner)** $`P`$를 도입한다. $`A\mathbf{x} = \mathbf{b}`$의 양변에 $`P\mathbf{x}`$를 더하고 정리하면 다음과 같다.

```math
P\mathbf{x} + A\mathbf{x} = P\mathbf{x} + \mathbf{b}
```

```math
P\mathbf{x} = (P - A)\mathbf{x} + \mathbf{b} \quad \cdots (2)
```

해 $`\mathbf{x}^{k+1}`$을 반복해서 갱신하면 다음과 같다.

```math
P\mathbf{x}^{k+1} = (P - A)\mathbf{x}^k + \mathbf{b} \quad \cdots (3)
```

목표는 식 (3)이 식 (1)보다 **풀기 쉬운** 것이다. $`P`$를 적은 비용으로 풀 수 있는 행렬(예: 삼각 행렬 또는 대각 행렬)로 고르기 때문이다.

### 7.2 각 방법의 전처리기

각 반복법은 전처리기 $`P`$를 특정하게 고른 경우에 해당한다.

| 방법 | 전처리기 $`P`$ | $`P - A`$ |
|---|---|---|
| **Gauss-Seidel** | $`P = \tilde{L} + \tilde{D}`$ | $`P - A = -\tilde{U}`$ |
| **Jacobi** | $`P = \tilde{D}`$ | $`P - A = -\tilde{L} - \tilde{U}`$ |
| **완화법 (SOR)** | $`P = \frac{1}{\lambda}(\tilde{D} + \lambda\tilde{L})`$ | $`P - A = \frac{1-\lambda}{\lambda}\tilde{D} - \tilde{U}`$ |

*표 5. 각 반복법에 해당하는 전처리기와 P - A*

완화법의 $`P`$에 붙은 $`1/\lambda`$는 반복식 $`P\mathbf{x}^{k+1} = (P - A)\mathbf{x}^k + \mathbf{b}`$의 양변에 $`\lambda`$를 곱했을 때 6.4절의 행렬 형식이 그대로 나오게 한다.

결과 반복 방정식은 다음과 같다.

- **Gauss-Seidel:** $`[\tilde{L} + \tilde{D}]\{x\}^j = \{b\} - [\tilde{U}]\{x\}^{j-1}`$
- **Jacobi:** $`[\tilde{D}]\{x\}^j = \{b\} - [\tilde{L} + \tilde{U}]\{x\}^{j-1}`$
- **완화법:** $`[\tilde{D} + \lambda\tilde{L}]\{x\}^{\text{new}} = \lambda\{b\} - (\lambda[\tilde{U}] + (\lambda-1)[\tilde{D}])\{x\}^{\text{old}}`$

### 7.3 오차 분석과 수렴

반복 $`k`$에서의 오차를 다음과 같이 정의한다.

```math
\mathbf{e}^k = \mathbf{x} - \mathbf{x}^k
```

여기서 $`\mathbf{x}`$는 참해이다. 식 (2)에서 식 (3)을 빼면 다음과 같다.

```math
P(\mathbf{x} - \mathbf{x}^{k+1}) = (P - A)(\mathbf{x} - \mathbf{x}^k)
```

```math
P\mathbf{e}^{k+1} = (P - A)\mathbf{e}^k
```

```math
\mathbf{e}^{k+1} = (I - P^{-1}A)\mathbf{e}^k
```

**반복 행렬(iteration matrix)** 을 다음과 같이 정의한다.

```math
M = I - P^{-1}A
```

그러면 각 단계는 오차 벡터에 $`M`$을 곱한다.

```math
\mathbf{e}^{k+1} = M\mathbf{e}^k
```

수렴은 **$`M`$의 고유값**이 결정한다. 임의의 초기 추측에서 수렴하려면 $`M`$의 모든 고유값이 $`|\lambda(M)| < 1`$을 만족해야 한다.

### 7.4 스펙트럼 반경(Spectral Radius)

$`M`$의 고유값 절댓값 중 가장 큰 값을 **스펙트럼 반경**이라 한다.

```math
\rho(M) = \max(|\lambda(M)|)
```

**수렴을 위한 필요충분조건:**

```math
\rho(M) < 1
```

오차 벡터가 $`M`$의 고유벡터이면 다음 단계의 오차는 다음과 같다.

```math
\mathbf{e}^{k+1} = M\mathbf{e}^k = \lambda \mathbf{e}^k
```

```math
\Rightarrow \mathbf{e}^k = \lambda^k \mathbf{e}^0
```

따라서 오차는 $`\lambda^k`$에 비례하여 기하급수적으로 감소한다. $`\rho(M)`$이 작을수록 수렴이 빠르다.

> **[선형대수학]** 반복 행렬 $`M`$이 대각화 가능하면 고유벡터 $`\mathbf{v}_1, \ldots, \mathbf{v}_n`$이 기저를 이루므로, 임의의 초기 오차를 $`\mathbf{e}^0 = \sum_i c_i \mathbf{v}_i`$로 전개할 수 있고 $`\mathbf{e}^k = \sum_i c_i \lambda_i^k \mathbf{v}_i`$가 된다. 따라서 오차의 각 성분은 자기 고유값의 거듭제곱으로 줄어들고, 가장 느리게 줄어드는 성분이 한 반복에 줄어드는 비율인 $`\rho(M)`$이 전체 수렴 속도를 결정한다.

> **참고:** **대각 우위와 스펙트럼 반경.** 대각 우위가 수렴을 보장하는 근본적인 이유가 여기에 있다. 대각 우위 행렬에서는 Gauss-Seidel 방법과 Jacobi 방법의 반복 행렬 $`M`$의 스펙트럼 반경이 1보다 작다. SOR에서 $`\lambda`$를 고르는 목적은 $`\rho(M)`$을 최소화하는 것이다.

### 7.5 I - A의 고유값 관계

전처리기를 사용하지 않으면($`P = I`$) $`M = I - A`$이다.

**정리:** $`[A]`$의 고유값이 $`\lambda_1, \lambda_2, \ldots, \lambda_n`$이면, $`[I - A]`$의 고유값은 $`1 - \lambda_1, 1 - \lambda_2, \ldots, 1 - \lambda_n`$이다.

**증명:**

$`A\mathbf{v} = \lambda\mathbf{v}`$($`\mathbf{v}`$는 고유벡터)이면 다음이 성립한다.

```math
(I - A)\mathbf{v} = \mathbf{v} - A\mathbf{v} = \mathbf{v} - \lambda\mathbf{v} = (1 - \lambda)\mathbf{v}
```

따라서 $`(1 - \lambda)`$는 같은 고유벡터 $`\mathbf{v}`$를 갖는 $`[I - A]`$의 고유값이다.

**결론:** 전처리를 하지 않으면, 반복이 수렴하기 위해 $`A`$의 모든 고유값이 복소평면에서 1을 중심으로 하는 단위원 안에 있어야 한다.

> **보충:** **Krylov 부분 공간 방법과 켤레 기울기법.** 식 (3)의 반복은 매 단계 같은 $`P`$와 같은 갱신 규칙을 쓰는 정상 반복법이다. 대규모 희소 선형계에서 널리 쓰는 **켤레 기울기법(conjugate gradient method, CG)** 은 잔차에 $`A`$를 거듭 곱해 만든 Krylov 부분 공간 $`\mathrm{span}\{\mathbf{r}_0, A\mathbf{r}_0, \ldots, A^{k-1}\mathbf{r}_0\}`$ 안에서 반복마다 갱신 방향과 보폭을 새로 정하는 방법으로, $`A`$가 대칭 양의 정부호일 때 쓴다 [2]. SciPy의 `scipy.sparse.linalg.cg`는 $`A`$를 행렬 대신 곱 $`A\mathbf{x}`$를 계산하는 선형 연산자로도 받으며, 전처리기 `M`에는 $`A^{-1}`$을 근사하는 대칭 양의 정부호 행렬을 넘긴다. 좋은 전처리기는 `M @ A`의 조건수를 $`A`$보다 작게 하여 주어진 허용 오차에 이르는 반복 횟수를 줄인다 [2]. 7.1절의 $`P`$가 $`A`$를 근사하므로 `M`은 $`P^{-1}`$을 곱하는 일, 즉 $`P`$로 연립 방정식을 푸는 일에 해당한다.

---

<br>

## 8. Python 구현

### 8.1 Gauss-Seidel 방법

각 반복에서 `x[i]`를 제자리에서 갱신하므로 같은 반복에서 새로 계산한 값을 바로 쓴다. 허용 오차 `tol`은 퍼센트 단위이며, 예제 12.1에 `tol=0.1`을 적용하면 4번 반복 후 해 $`[3.00000035, -2.50000004, 6.99999999]`$를 얻는다.

```python
import numpy as np

def gauss_seidel(A, b, x0=None, tol=1e-6, max_iter=100):
    """Gauss-Seidel iterative method for solving Ax = b."""
    n = len(b)
    x = np.zeros(n) if x0 is None else np.array(x0, dtype=float)

    for iteration in range(1, max_iter + 1):
        x_old = x.copy()

        for i in range(n):
            sigma = sum(A[i][j] * x[j] for j in range(n) if j != i)
            x[i] = (b[i] - sigma) / A[i][i]

        # Check convergence (max approximate relative error)
        errors = [abs((x[i] - x_old[i]) / x[i]) * 100
                  for i in range(n) if x[i] != 0]
        if max(errors) < tol:
            return x, iteration

    return x, max_iter


# Example 12.1
A = np.array([[3, -0.1, -0.2],
              [0.1, 7, -0.3],
              [0.3, -0.2, 10]], dtype=float)
b = np.array([7.85, -19.3, 71.4], dtype=float)

x, iters = gauss_seidel(A, b, tol=0.1)
print(f"Solution: {x}")
print(f"Iterations: {iters}")
```

### 8.2 Jacobi 방법

새 값을 별도 배열 `x_new`에 모았다가 반복이 끝난 뒤 한꺼번에 바꾸므로, 모든 갱신이 이전 반복의 값만 사용한다.

```python
def jacobi(A, b, x0=None, tol=1e-6, max_iter=100):
    """Jacobi iterative method for solving Ax = b."""
    n = len(b)
    x = np.zeros(n) if x0 is None else np.array(x0, dtype=float)

    for iteration in range(1, max_iter + 1):
        x_new = np.zeros(n)

        for i in range(n):
            sigma = sum(A[i][j] * x[j] for j in range(n) if j != i)
            x_new[i] = (b[i] - sigma) / A[i][i]

        # Check convergence
        errors = [abs((x_new[i] - x[i]) / x_new[i]) * 100
                  for i in range(n) if x_new[i] != 0]
        if max(errors) < tol:
            return x_new, iteration

        x = x_new

    return x, max_iter
```

### 8.3 완화법 (SOR)

각 원소의 Gauss-Seidel 값 `x_gs`를 구한 뒤 이전 값 `x_old[i]`와 가중 평균한다. 예제 12.2에 `lam=1.2`, `tol=10`을 적용하면 3번 반복 후 $`[0.98417664, 0.99958579]`$를 얻으며, 6.5절의 손 계산과 일치한다.

```python
def sor(A, b, lam=1.2, x0=None, tol=1e-6, max_iter=100):
    """Successive Over-Relaxation (SOR) method for solving Ax = b."""
    n = len(b)
    x = np.zeros(n) if x0 is None else np.array(x0, dtype=float)

    for iteration in range(1, max_iter + 1):
        x_old = x.copy()

        for i in range(n):
            sigma = sum(A[i][j] * x[j] for j in range(n) if j != i)
            x_gs = (b[i] - sigma) / A[i][i]          # Gauss-Seidel value
            x[i] = lam * x_gs + (1 - lam) * x_old[i]  # Relaxation

        # Check convergence
        errors = [abs((x[i] - x_old[i]) / x[i]) * 100
                  for i in range(n) if x[i] != 0]
        if max(errors) < tol:
            return x, iteration

    return x, max_iter


# Example 12.2
A2 = np.array([[10, -2],
               [-3, 12]], dtype=float)
b2 = np.array([8, 9], dtype=float)

x2, iters2 = sor(A2, b2, lam=1.2, tol=10)
print(f"Solution: {x2}")
print(f"Iterations: {iters2}")
```

### 8.4 대각 우위 검사

각 행에서 대각 원소의 절댓값이 나머지 원소의 절댓값 합보다 엄격하게 큰지 검사하며, 예제 12.1의 행렬에 대해 `True`를 출력한다.

```python
def is_diagonally_dominant(A):
    """Check if a matrix is strictly diagonally dominant."""
    n = len(A)
    for i in range(n):
        diag = abs(A[i][i])
        off_diag_sum = sum(abs(A[i][j]) for j in range(n) if j != i)
        if diag <= off_diag_sum:
            return False
    return True


# Check Example 12.1
print(is_diagonally_dominant(A))   # True
```

---

<br>

## 9. 비선형 연립 방정식

반복의 발상은 비선형 연립 방정식에도 그대로 쓰인다. 미지수 $`n`$개에 대한 방정식 $`n`$개 $`f_1(\mathbf{x}) = 0, \ldots, f_n(\mathbf{x}) = 0`$을 벡터로 $`\mathbf{f}(\mathbf{x}) = \mathbf{0}`$이라 쓴다. 선형계와 달리 해를 한 번에 구하는 직접법이 없으므로 반복법이 유일한 일반적인 방법이다. 이 절에서는 다음 시스템을 예로 쓴다.

```math
f_1(x, y) = 10x - y^2 - 2 = 0, \qquad f_2(x, y) = 10y - x^2 - 3 = 0
```

두 곡선은 원점 근처의 $`(0.209265,\ 0.304379)`$와 멀리 떨어진 $`(9.726429,\ 9.760343)`$에서 만난다.

### 9.1 연속 대입

**연속 대입(successive substitution)** 은 각 방정식을 한 미지수에 대해 정리하여 $`x = g_1(x, y)`$, $`y = g_2(x, y)`$ 꼴로 만든 뒤, Gauss-Seidel 방법처럼 새 값을 바로 써 가며 반복한다. 6장의 고정점 반복을 연립 방정식으로 넓힌 것이다. 예제에서는 $`f_1`$을 $`x`$에 대해, $`f_2`$를 $`y`$에 대해 정리한다.

```math
x^{k+1} = \frac{(y^k)^2 + 2}{10}, \qquad y^{k+1} = \frac{(x^{k+1})^2 + 3}{10}
```

$`(0, 0)`$에서 시작하면 $`x^1 = 0.2`$, $`y^1 = (0.04 + 3)/10 = 0.304`$이고, 계속하면 다음과 같다.

| $`k`$ | $`x^k`$ | $`y^k`$ | 최대 오차 |
|-----:|-----:|-----:|-----:|
| 1 | 0.20000000 | 0.30400000 | $`9.26 \times 10^{-3}`$ |
| 2 | 0.20924160 | 0.30437820 | $`2.31 \times 10^{-5}`$ |
| 3 | 0.20926461 | 0.30437917 | $`5.88 \times 10^{-8}`$ |
| 4 | 0.20926467 | 0.30437917 | $`1.50 \times 10^{-10}`$ |

*표 6. 연속 대입의 반복값과 최대 오차*

오차는 반복마다 약 400분의 1로 일정하게 줄어드는 1차 수렴이다. 수렴 여부는 정리하는 방식에 달려 있다. 해 근처에서 다음 조건이 성립하면 수렴이 보장된다.

```math
\left|\frac{\partial g_1}{\partial x}\right| + \left|\frac{\partial g_1}{\partial y}\right| < 1, \qquad \left|\frac{\partial g_2}{\partial x}\right| + \left|\frac{\partial g_2}{\partial y}\right| < 1
```

이 조건은 $`\mathbf{g}`$의 Jacobian 행렬의 행합 노름이 1보다 작다는 뜻으로, 3.4절의 $`\|M_J\|_\infty < 1`$과 같은 구조이다. 예제의 정리 방식에서는 $`\partial g_1/\partial y = y/5 \approx 0.061`$, $`\partial g_2/\partial x = x/5 \approx 0.042`$이고 나머지 편도함수가 0이어서 조건이 넉넉히 성립한다. 반대로 $`y = \sqrt{10x - 2}`$, $`x = \sqrt{10y - 3}`$으로 정리하면 해에서 편도함수가 각각 약 16.4와 23.9가 되어 조건이 깨진다. 실제로 해에서 $`x`$를 0.001만 옮긴 $`(0.210265,\ 0.304379)`$에서 출발해도 반복값이 $`(0.4516,\ 0.3204)`$, $`(3.586,\ 1.586)`$, $`(7.429,\ 5.819)`$로 해에서 멀어진다.

### 9.2 Newton-Raphson법

Newton-Raphson법은 각 $`f_i`$를 현재 점 $`\mathbf{x}^k`$에서 1차 Taylor 전개로 근사하고, 그 근사가 0이 되는 점을 다음 점으로 삼는다. 두 미지수의 경우 $`\Delta x = x^{k+1} - x^k`$, $`\Delta y = y^{k+1} - y^k`$에 대해 다음과 같다.

```math
f_i(x^{k+1}, y^{k+1}) \approx f_i(x^k, y^k) + \frac{\partial f_i}{\partial x}\Delta x + \frac{\partial f_i}{\partial y}\Delta y = 0, \qquad i = 1, 2
```

편도함수를 모은 행렬을 **Jacobian 행렬(Jacobian matrix)** $`J`$라 하면 이 두 식은 선형계 하나가 된다.

```math
J(\mathbf{x}^k)\,\Delta\mathbf{x} = -\mathbf{f}(\mathbf{x}^k), \qquad J = \begin{bmatrix} \partial f_1/\partial x & \partial f_1/\partial y \\ \partial f_2/\partial x & \partial f_2/\partial y \end{bmatrix}, \qquad \mathbf{x}^{k+1} = \mathbf{x}^k + \Delta\mathbf{x}
```

즉 Newton-Raphson법은 비선형 문제를 매 반복 선형계 하나로 바꾸어 푸는 방법이며, 그 선형계는 9장과 10장의 방법으로 푼다. $`2 \times 2`$에서는 Cramer 법칙으로 다음과 같이 쓸 수 있다.

```math
\Delta x = \frac{-f_1\,\dfrac{\partial f_2}{\partial y} + f_2\,\dfrac{\partial f_1}{\partial y}}{\det J}, \qquad \Delta y = \frac{-f_2\,\dfrac{\partial f_1}{\partial x} + f_1\,\dfrac{\partial f_2}{\partial x}}{\det J}
```

해에서 $`J`$가 정칙이고 초기 추측이 해에 충분히 가까우면 오차가 반복마다 대략 제곱되는 2차 수렴을 한다. 반면 $`\det J`$가 0에 가까우면 $`\Delta\mathbf{x}`$가 매우 커져 반복이 튀어 나가고, 초기 추측이 멀면 발산하거나 다른 해로 수렴할 수 있다. 미지수가 $`n`$개이면 매 반복에 편도함수 $`n^2`$개를 계산하고 $`O(n^3)`$의 선형계를 풀어야 한다는 비용도 있다.

### 9.3 Newton-Raphson법의 예제

예제 시스템의 Jacobian 행렬은 $`J = \begin{bmatrix} 10 & -2y \\ -2x & 10 \end{bmatrix}`$이다. $`(0, 0)`$에서 시작한다.

**첫 반복.** $`\mathbf{f}(0, 0) = (-2,\ -3)`$, $`J = 10I`$이므로 $`\Delta\mathbf{x} = (0.2,\ 0.3)`$이고 $`\mathbf{x}^1 = (0.2,\ 0.3)`$이다.

**둘째 반복.** $`\mathbf{f}(0.2, 0.3) = (2 - 0.09 - 2,\ 3 - 0.04 - 3) = (-0.09,\ -0.04)`$, $`J = \begin{bmatrix} 10 & -0.6 \\ -0.4 & 10 \end{bmatrix}`$, $`\det J = 100 - 0.24 = 99.76`$이다. Cramer 공식으로 다음을 얻는다.

```math
\Delta x = \frac{0.09 \times 10 + (-0.04)(-0.6)}{99.76} = 0.0092622, \qquad \Delta y = \frac{0.04 \times 10 + (-0.09)(-0.4)}{99.76} = 0.0043705
```

따라서 $`\mathbf{x}^2 = (0.2092622,\ 0.3043705)`$이다. 반복을 이어 가면 다음과 같다.

| $`k`$ | $`x^k`$ | $`y^k`$ | 최대 오차 |
|-----:|-----:|-----:|-----:|
| 1 | 0.2000000000 | 0.3000000000 | $`9.26 \times 10^{-3}`$ |
| 2 | 0.2092622294 | 0.3043704892 | $`8.68 \times 10^{-6}`$ |
| 3 | 0.2092646679 | 0.3043791701 | $`7.59 \times 10^{-12}`$ |
| 4 | 0.2092646679 | 0.3043791701 | $`1.60 \times 10^{-17}`$ |

*표 7. Newton-Raphson법의 반복값과 최대 오차*

오차가 $`9.3 \times 10^{-3} \to 8.7 \times 10^{-6} \to 7.6 \times 10^{-12}`$으로 매번 대략 제곱되어(지수가 두 배), 세 번의 반복으로 배정밀도에 가까운 정확도에 이른다. 같은 출발점의 연속 대입(표 6)은 지수가 반복마다 약 2.6씩만 늘어난다. 이 예제의 연속 대입은 편도함수가 작아서 빠른 편이지만, 일반적으로는 Newton-Raphson법의 2차 수렴이 반복 횟수에서 크게 앞선다.

### 9.4 scipy.optimize.root

SciPy의 `scipy.optimize.root`는 비선형 연립 방정식을 푸는 범용 함수이다. 기본 방법 `'hybr'`는 MINPACK에 구현된 Powell 하이브리드 방법의 변형을 쓰며, `jac`에 Jacobian 행렬을 계산하는 함수를 넘기면 그것을 쓰고, 넘기지 않으면 Jacobian 행렬을 수치적으로 추정한다 [1].

```python
import numpy as np
from scipy.optimize import root

def f(v):
    x, y = v
    return [10 * x - y**2 - 2, 10 * y - x**2 - 3]

def jac(v):
    x, y = v
    return [[10, -2 * y], [-2 * x, 10]]

sol = root(f, [0, 0], jac=jac)
print(sol.success, sol.x)
print(root(f, [10, 10], jac=jac).x)
```

```text
True [0.20926467 0.30437917]
[9.72642943 9.76034294]
```

반환값의 `x`는 해, `success`는 수렴 여부이다 [1]. 둘째 호출처럼 초기 추측을 바꾸면 다른 해를 얻으므로, 비선형 연립 방정식에서는 그래프나 물리적 의미로 원하는 해 근처의 초기 추측을 정하는 일이 중요하다.

### 9.5 수렴 판정과 오차 추정

비선형 연립 방정식의 반복은 참해를 모르는 상태에서 멈춰야 하므로, 계산할 수 있는 두 양을 판정에 쓴다. 하나는 보정량의 크기 $`\|\Delta\mathbf{x}^{(k)}\|`$(또는 2.4절처럼 성분별 상대 변화)이고, 다른 하나는 방정식의 잔차 $`\|\mathbf{f}(\mathbf{x}^{(k)})\|`$이다. 9.3절의 Newton-Raphson 반복에서 두 양과 실제 오차를 비교하면 다음과 같다($`L_\infty`$ 노름).

| $`k`$ | $`\Vert\mathbf{f}(\mathbf{x}^{(k-1)})\Vert`$ | $`\Vert\Delta\mathbf{x}^{(k)}\Vert`$ | $`\Vert\mathbf{f}(\mathbf{x}^{(k)})\Vert`$ | 실제 오차 $`\Vert\mathbf{x}^{(k)} - \mathbf{x}^*\Vert`$ |
|-----:|-----:|-----:|-----:|-----:|
| 1 | $`3.00 \times 10^{0}`$ | $`3.00 \times 10^{-1}`$ | $`9.00 \times 10^{-2}`$ | $`9.26 \times 10^{-3}`$ |
| 2 | $`9.00 \times 10^{-2}`$ | $`9.26 \times 10^{-3}`$ | $`8.58 \times 10^{-5}`$ | $`8.68 \times 10^{-6}`$ |
| 3 | $`8.58 \times 10^{-5}`$ | $`8.68 \times 10^{-6}`$ | $`7.54 \times 10^{-11}`$ | $`7.59 \times 10^{-12}`$ |
| 4 | $`7.54 \times 10^{-11}`$ | $`7.59 \times 10^{-12}`$ | $`2.22 \times 10^{-16}`$ | $`1.60 \times 10^{-17}`$ |

*표 8. Newton-Raphson 반복의 보정량, 잔차, 실제 오차*

$`k`$번째 보정량은 바로 앞 반복값 $`\mathbf{x}^{(k-1)}`$의 실제 오차와 거의 같다(예: $`\Vert\Delta\mathbf{x}^{(2)}\Vert = 9.26 \times 10^{-3}`$은 $`\mathbf{x}^{(1)}`$의 오차와 같다). 2차 수렴에서는 새 반복값의 오차가 보정량보다 훨씬 작으므로, 보정량은 방금 버린 점의 오차를 알려 주는 보수적인 추정이 된다. 따라서 $`\Vert\Delta\mathbf{x}^{(k)}\Vert \leq \varepsilon_s`$에서 멈추면 실제 오차는 대개 그보다 훨씬 작다. 잔차만으로 판정하면 안 되는 이유는 11장에서 본 것과 같다. Jacobian 행렬이 악조건이면 잔차가 작아도 오차가 클 수 있으므로, 실무에서는 두 기준을 함께 쓰고 반복 횟수의 상한을 둔다.

---

<br>

## 10. 흔한 실수

반복법을 쓸 때 자주 나오는 실수는 다음과 같다.

1. **대각 우위를 확인하지 않고 반복을 시작하는 실수.** 예제 12.2처럼 행의 순서만 바꾸어도 대각 우위가 되는 경우가 있으므로, 반복 전에 행 순서를 점검한다.
2. **대각 우위가 아니면 반드시 발산한다고 생각하는 실수.** 대각 우위는 충분 조건일 뿐이다. 수렴의 필요충분조건은 $`\rho(M) < 1`$이다.
3. **Gauss-Seidel 방법과 Jacobi 방법을 구현에서 뒤바꾸는 실수.** 새 값을 별도 배열에 모아 두었다가 한꺼번에 바꾸면 Gauss-Seidel 코드가 사실상 Jacobi 방법이 되고, 같은 배열을 제자리에서 갱신하면 Jacobi 코드가 Gauss-Seidel 방법이 된다.
4. **해의 성분이 0에 가까울 때 상대 오차로 판정하는 실수.** $`\varepsilon_{a,i}`$의 분모 $`x_i^j`$가 0에 가까우면 판정이 의미를 잃는다. 이런 경우에는 절대 오차나 벡터 노름의 상대 변화 $`\|\mathbf{x}^{j} - \mathbf{x}^{j-1}\|/\|\mathbf{x}^{j}\|`$를 쓴다.
5. **반복 횟수의 상한을 두지 않는 실수.** 발산하거나 매우 느리게 수렴하면 반복이 끝나지 않으므로 `max_iter`를 두고 그 도달 여부를 알린다.
6. **완화 계수를 $`0 < \lambda < 2`$ 밖에서 고르는 실수.** 이 범위 밖에서는 SOR이 수렴하지 않으며, 범위 안이라도 최적값에서 멀면 6.6절처럼 수렴이 크게 느려진다.
7. **Newton-Raphson법에서 우변의 부호를 빠뜨리는 실수.** 갱신식은 $`J\,\Delta\mathbf{x} = -\mathbf{f}`$이다. 부호를 빠뜨리면 해에서 멀어지는 방향으로 이동한다.

---

<br>

## 요약

| 개념 | 핵심 요약 |
|---|---|
| 일반 반복 | 초기 추측에서 출발해 $`\mathbf{x}^{k+1} := \Psi(\mathbf{x}^k)`$ ($`k \geq 0`$)를 반복하며 근사해의 수열을 만든다. |
| Gauss-Seidel | $`x_i^j = \frac{1}{a_{ii}}\left(b_i - \sum_{k<i} a_{ik} x_k^j - \sum_{k>i} a_{ik} x_k^{j-1}\right)`$로 갱신하며, 같은 반복에서 새로 계산한 값을 바로 사용한다. |
| Gauss-Seidel (행렬) | 행렬 형식은 $`[\tilde{L} + \tilde{D}]\{x\}^j = \{b\} - [\tilde{U}]\{x\}^{j-1}`$이며 전진 대입으로 푼다. |
| Jacobi | $`x_i^j = \frac{1}{a_{ii}}\left(b_i - \sum_{k \neq i} a_{ik} x_k^{j-1}\right)`$로 갱신하며, 모든 값을 이전 반복에서 가져오므로 병렬 계산이 가능하다. |
| Jacobi (행렬) | 행렬 형식은 $`[\tilde{D}]\{x\}^j = \{b\} - [\tilde{L} + \tilde{U}]\{x\}^{j-1}`$이다. |
| 완화법 (SOR) | $`x_i^{\text{new}} = \lambda \, x_i^{\text{GS}} + (1-\lambda) \, x_i^{\text{old}}`$로 Gauss-Seidel 값과 이전 값을 가중 평균하며, $`0 < \lambda < 1`$은 부족 완화, $`1 < \lambda < 2`$는 과완화이다. |
| 완화법 (행렬) | 행렬 형식은 $`[\tilde{D} + \lambda\tilde{L}]\{x\}^{\text{new}} = \lambda\{b\} - (\lambda[\tilde{U}] + (\lambda-1)[\tilde{D}])\{x\}^{\text{old}}`$이다. |
| 대각 우위 | 모든 행에서 $`\vert a_{ii}\vert > \sum_{j \neq i} \vert a_{ij}\vert`$이면 Gauss-Seidel 방법과 Jacobi 방법이 수렴하며, 이 조건은 충분 조건이지만 필요 조건은 아니다. |
| 수렴 판정 기준 | 모든 $`i`$에 대해 $`\varepsilon_{a,i} = \left\vert\frac{x_i^j - x_i^{j-1}}{x_i^j}\right\vert \times 100\% \leq \varepsilon_s`$이면 반복을 멈춘다. |
| 전처리 | 반복식 $`P\mathbf{x}^{k+1} = (P-A)\mathbf{x}^k + \mathbf{b}`$에서 오차는 단계마다 반복 행렬 $`M = I - P^{-1}A`$가 곱해진다. |
| 스펙트럼 반경 | $`\rho(M) = \max\vert\lambda(M)\vert < 1`$은 수렴의 필요충분조건이며, $`\rho(M)`$이 작을수록 빨리 수렴한다. |
| I - A의 고유값 | $`A`$의 고유값이 $`\lambda_i`$이면 $`I-A`$의 고유값은 $`1-\lambda_i`$이다. |
| 대각 우위와 수렴 | 엄격한 대각 우위이면 $`\Vert M_J \Vert_\infty < 1`$이고 고유값은 노름을 넘지 못하므로 $`\rho(M_J) < 1`$이 되어 수렴한다. |
| 완화 계수의 선택 | 반복 횟수는 약 $`\log(\text{tol})/\log\rho`$이며, 삼중 대각 문제에서 최적 $`\lambda`$를 쓰면 Jacobi 방법보다 수십 배 적은 반복으로 수렴한다. |
| 연속 대입 | $`x = g_1(x, y)`$, $`y = g_2(x, y)`$로 정리해 반복하며, $`\mathbf{g}`$의 Jacobian 행렬의 행합 노름이 1보다 작으면 수렴한다. |
| Newton-Raphson법 | 매 반복 $`J\,\Delta\mathbf{x} = -\mathbf{f}`$를 풀어 갱신하며, 해 근처에서 2차 수렴한다. |

---

<br>

## 점검 문제

1. **대각 우위와 행 교환:** 계수 행렬이 $`\begin{bmatrix} 2 & 5 \\ 6 & 1 \end{bmatrix}`$인 연립 방정식은 대각 우위인가? 아니라면 Gauss-Seidel 방법의 수렴을 보장하려면 어떻게 해야 하는가?

   <details>
   <summary>정답</summary>

   대각 우위가 아니다. 첫째 행은 $`|2| < |5|`$, 둘째 행은 $`|1| < |6|`$이다. 두 행을 바꾸면 계수 행렬이 $`\begin{bmatrix} 6 & 1 \\ 2 & 5 \end{bmatrix}`$가 되고 $`|6| > |1|`$, $`|5| > |2|`$이므로 대각 우위가 되어 수렴이 보장된다.

   </details>

2. **Jacobi 반복:** 예제 12.1의 시스템에 초기 추측 $`\{x\}^0 = \{0, 0, 0\}`$으로 Jacobi 방법을 한 번 적용하여 $`\{x\}^1`$을 구하고, Gauss-Seidel 방법의 $`x_2^1`$과 값이 다른 이유를 설명하라.

   <details>
   <summary>정답</summary>

   Jacobi 방법은 우변에 $`\{x\}^0`$만 쓰므로 $`x_1^1 = 7.85/3 = 2.616667`$, $`x_2^1 = -19.3/7 = -2.757143`$, $`x_3^1 = 71.4/10 = 7.140000`$이다. Gauss-Seidel 방법은 $`x_2^1`$을 계산할 때 방금 구한 $`x_1^1 = 2.616667`$을 바로 쓰므로 $`x_2^1 = -2.794524`$가 된다.

   </details>

3. **반복 행렬과 스펙트럼 반경:** $`A = \begin{bmatrix} 4 & 1 \\ 2 & 5 \end{bmatrix}`$에 Jacobi 방법을 적용할 때 반복 행렬 $`M = I - \tilde{D}^{-1}A`$와 스펙트럼 반경을 구하고, 수렴 여부를 판정하라.

   <details>
   <summary>정답</summary>

   $`\tilde{D}^{-1}A = \begin{bmatrix} 1 & 1/4 \\ 2/5 & 1 \end{bmatrix}`$이므로 $`M = \begin{bmatrix} 0 & -1/4 \\ -2/5 & 0 \end{bmatrix}`$이다. 특성 방정식 $`\mu^2 - 1/10 = 0`$에서 고유값은 $`\mu = \pm 1/\sqrt{10} \approx \pm 0.316`$이므로 $`\rho(M) \approx 0.316 < 1`$이고 반복은 수렴한다. 오차는 대략 반복마다 0.316배로 줄어든다. 이 행렬은 대각 우위($`4 > 1`$, $`5 > 2`$)이므로 3.1절의 결과와도 일치한다.

   </details>

4. **전처리 없는 반복:** 전처리기 없이($`P = I`$) 반복할 때 $`A`$의 고유값이 0.5와 1.8이면 반복은 수렴하는가? 고유값 1.8이 2.5로 바뀌면 어떻게 되는가?

   <details>
   <summary>정답</summary>

   $`M = I - A`$의 고유값은 $`1 - 0.5 = 0.5`$와 $`1 - 1.8 = -0.8`$이므로 $`\rho(M) = 0.8 < 1`$이고 반복은 수렴한다. 1.8이 2.5로 바뀌면 $`M`$의 고유값 $`1 - 2.5 = -1.5`$가 생겨 $`\rho(M) = 1.5 > 1`$이므로 반복은 발산한다. 2.5는 1을 중심으로 하는 단위원 밖에 있다.

   </details>

5. **완화 계수:** 예제 12.2의 행을 교환한 시스템에서 초기 추측 0으로 $`\lambda = 1`$일 때 첫 반복의 $`x_1`$, $`x_2`$를 구하고, $`\lambda = 1.2`$일 때(6.5절)와 비교하라. $`0 < \lambda < 1`$은 어떤 경우에 쓰는가?

   <details>
   <summary>정답</summary>

   $`\lambda = 1`$이면 표준 Gauss-Seidel 방법이므로 $`x_1 = (8 + 2(0))/10 = 0.8`$, $`x_2 = (9 + 3(0.8))/12 = 0.95`$이다. $`\lambda = 1.2`$이면 각 갱신을 더 크게 움직이는 과완화가 일어나 $`x_1 = 0.96`$, $`x_2 = 1.188`$이 된다. $`0 < \lambda < 1`$인 부족 완화는 진동을 감쇠하여 수렴하지 않는 시스템을 수렴시키거나 수렴을 돕는 데 쓴다.

   </details>

6. **수렴 속도의 보장:** $`A = \begin{bmatrix} 5 & 1 & 1 \\ 1 & 4 & 2 \\ 0 & 1 & 3 \end{bmatrix}`$에 Jacobi 방법을 쓸 때 $`\|M_J\|_\infty`$를 구하고, 초기 오차를 $`10^{-6}`$배로 줄이는 데 필요한 반복 횟수의 상한을 구하라.

   <details>
   <summary>정답</summary>

   행마다 $`(1 + 1)/5 = 0.4`$, $`(1 + 2)/4 = 0.75`$, $`(0 + 1)/3 \approx 0.333`$이므로 $`\|M_J\|_\infty = 0.75`$이다. $`0.75^k \leq 10^{-6}`$이려면 $`k \geq \log(10^{-6})/\log 0.75 \approx 48.02`$이므로 49회면 충분하다. 실제 스펙트럼 반경은 0.5여서 수렴은 이보다 빠르다.

   </details>

7. **반복 횟수의 추정:** 스펙트럼 반경이 0.95인 방법과 0.75인 방법으로 오차를 $`10^{-6}`$배로 줄이려면 각각 대략 몇 번 반복해야 하는가?

   <details>
   <summary>정답</summary>

   $`k \approx \log(10^{-6})/\log\rho`$이므로 0.95에서는 $`-13.82/-0.0513 \approx 269`$회, 0.75에서는 $`-13.82/-0.288 \approx 48`$회이다. 스펙트럼 반경이 1에 가까우면 작은 차이도 반복 횟수를 크게 바꾼다.

   </details>

8. **Newton-Raphson 한 단계:** $`f_1 = x^2 + y^2 - 4`$, $`f_2 = xy - 1`$에 대해 $`(x, y) = (2,\ 0.5)`$에서 Newton-Raphson법을 한 번 적용하라.

   <details>
   <summary>정답</summary>

   $`\mathbf{f} = (4 + 0.25 - 4,\ 1 - 1) = (0.25,\ 0)`$, $`J = \begin{bmatrix} 2x & 2y \\ y & x \end{bmatrix} = \begin{bmatrix} 4 & 1 \\ 0.5 & 2 \end{bmatrix}`$, $`\det J = 8 - 0.5 = 7.5`$이다. $`\Delta x = (-0.25 \times 2 + 0 \times 1)/7.5 = -0.066667`$, $`\Delta y = (-0 \times 4 + 0.25 \times 0.5)/7.5 = 0.016667`$이므로 새 점은 $`(1.933333,\ 0.516667)`$이다. 참해 $`(1.931852,\ 0.517638)`$에 한 번에 크게 가까워졌다.

   </details>

---

<br>

## 참고 문헌

1. SciPy Developers, "scipy.optimize.root," *SciPy Documentation*. [Online]. Available: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.root.html
2. SciPy Developers, "scipy.sparse.linalg.cg," *SciPy Documentation*. [Online]. Available: https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.cg.html
