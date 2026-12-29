# 26장 — 경사 하강법의 변형과 quasi-Newton 방법

[레포지토리 안내](../../README.ko.md) | [English](Concepts_Lecture.md) | [한국어](Concepts_Lecture.ko.md)

> **최종 수정일:** 2026-12-29

> **학습 목표:**
> 1. 이차 함수에서 고정 스텝 경사 하강법의 수렴 조건과 수렴률을 Hessian 행렬의 고유값과 조건수로 나타낼 수 있다
> 2. Armijo 조건과 곡률 조건의 의미를 설명하고 역추적 직선 탐색을 구현할 수 있다
> 3. heavy ball 방법과 Nesterov 가속 경사법의 갱신 규칙을 쓰고, 필요한 반복 횟수가 조건수의 제곱근에 비례하는 이유를 설명할 수 있다
> 4. 미니 배치 확률적 경사 하강법과 Adam의 갱신 규칙을 쓰고 학습률 일정과 편향 보정의 역할을 설명할 수 있다
> 5. 할선 조건에서 BFGS 갱신의 성질을 보이고 L-BFGS가 행렬 없이 탐색 방향을 계산하는 방법을 설명할 수 있다
> 6. SciPy `minimize`의 결과에서 `nit`, `nfev`, `njev`를 해석하여 최적화 방법을 비교할 수 있다

---

<br>

## 목차

- [1. 경사 하강법과 조건수](#1-경사-하강법과-조건수)
  - [1.1 이차 모델과 고정 스텝 갱신](#11-이차-모델과-고정-스텝-갱신)
  - [1.2 수렴 조건과 수렴률](#12-수렴-조건과-수렴률)
  - [1.3 기울기 흐름과 전진 Euler 방법](#13-기울기-흐름과-전진-euler-방법)
  - [1.4 스텝 크기에 따른 반복 횟수](#14-스텝-크기에-따른-반복-횟수)
- [2. 부정확한 직선 탐색](#2-부정확한-직선-탐색)
  - [2.1 정확한 직선 탐색의 비용](#21-정확한-직선-탐색의-비용)
  - [2.2 Armijo 조건과 역추적 직선 탐색](#22-armijo-조건과-역추적-직선-탐색)
  - [2.3 곡률 조건과 Wolfe 조건](#23-곡률-조건과-wolfe-조건)
  - [2.4 역추적 직선 탐색의 계산 예](#24-역추적-직선-탐색의-계산-예)
- [3. 모멘텀과 가속](#3-모멘텀과-가속)
  - [3.1 heavy ball 방법](#31-heavy-ball-방법)
  - [3.2 이차 함수에서의 수렴률](#32-이차-함수에서의-수렴률)
  - [3.3 Nesterov 가속 경사법](#33-nesterov-가속-경사법)
  - [3.4 세 방법의 수치 비교](#34-세-방법의-수치-비교)
- [4. 확률적 경사 하강법](#4-확률적-경사-하강법)
  - [4.1 유한합 목적 함수](#41-유한합-목적-함수)
  - [4.2 미니 배치 기울기와 분산](#42-미니-배치-기울기와-분산)
  - [4.3 학습률 일정과 Robbins-Monro 조건](#43-학습률-일정과-robbins-monro-조건)
  - [4.4 선형 회귀의 계산 예](#44-선형-회귀의-계산-예)
- [5. 적응적 학습률 방법](#5-적응적-학습률-방법)
  - [5.1 AdaGrad와 RMSProp](#51-adagrad와-rmsprop)
  - [5.2 Adam과 편향 보정](#52-adam과-편향-보정)
  - [5.3 AdamW와 분리된 가중치 감쇠](#53-adamw와-분리된-가중치-감쇠)
  - [5.4 곡률이 다른 두 좌표의 계산 예](#54-곡률이-다른-두-좌표의-계산-예)
- [6. quasi-Newton 방법](#6-quasi-newton-방법)
  - [6.1 Newton 방법의 비용](#61-newton-방법의-비용)
  - [6.2 할선 조건](#62-할선-조건)
  - [6.3 BFGS 갱신과 그 성질](#63-bfgs-갱신과-그-성질)
  - [6.4 Rosenbrock 함수의 계산 예](#64-rosenbrock-함수의-계산-예)
  - [6.5 L-BFGS와 두 루프 재귀](#65-l-bfgs와-두-루프-재귀)
  - [6.6 SciPy의 BFGS와 L-BFGS-B](#66-scipy의-bfgs와-l-bfgs-b)
- [7. 신뢰 영역 방법](#7-신뢰-영역-방법)
  - [7.1 신뢰 영역 부분 문제](#71-신뢰-영역-부분-문제)
  - [7.2 반경의 조절](#72-반경의-조절)
  - [7.3 Levenberg-Marquardt 방법과의 관계](#73-levenberg-marquardt-방법과의-관계)
  - [7.4 방법의 비교](#74-방법의-비교)
- [개념 적용](#개념-적용)
- [요약](#요약)
- [점검 문제](#점검-문제)
- [참고 문헌](#참고-문헌)

---

<br>

## 1. 경사 하강법과 조건수

7장 10절의 최급 하강법은 음의 기울기 방향으로 내려가며 스텝 크기를 정확한 직선 탐색으로 정했고, 10.5절은 Hessian 행렬의 조건수가 크면 수렴이 매우 느려진다는 것을 보였다. 이 장은 그 한계를 넘는 두 갈래의 방법을 다룬다. 첫째 갈래는 기울기만 쓰면서 스텝을 정하는 방식을 바꾸는 방법으로, 부정확한 직선 탐색(2절), 모멘텀(3절), 확률적 기울기(4절), 적응적 학습률(5절)이 여기에 속한다. 둘째 갈래는 곡률 정보를 근사해 Newton 방법에 가까워지는 방법으로, quasi-Newton 방법(6절)과 신뢰 영역 방법(7절)이 여기에 속한다. 신경망 학습은 주로 첫째 갈래를 쓰고, SciPy의 범용 최소화 함수는 주로 둘째 갈래를 쓴다.

### 1.1 이차 모델과 고정 스텝 갱신

분석의 기준이 되는 목적 함수는 대칭 양의 정부호 행렬 $`A`$로 정의한 이차 함수이다.

```math
f(\mathbf{x}) = \frac{1}{2}\mathbf{x}^T A \mathbf{x} - \mathbf{b}^T\mathbf{x} + c, \qquad \nabla f(\mathbf{x}) = A\mathbf{x} - \mathbf{b}
```

Hessian 행렬은 $`A`$ 자체이고, 최소점 $`\mathbf{x}^*`$는 $`A\mathbf{x}^* = \mathbf{b}`$의 해이다. 7장 10.4절의 예 $`f = 3x^2 - 10x - 4xy + 2y^2 - 5y + 18`$은 $`A = \begin{bmatrix} 6 & -4 \\ -4 & 4 \end{bmatrix}`$, $`\mathbf{b} = (10, 5)`$, $`c = 18`$인 경우이다. 매끄러운 함수는 극소점 근처에서 2차 Taylor 다항식으로 잘 근사되므로(7장 11.3절), 이차 함수에서 얻은 결론은 일반 함수의 극소점 근처에서도 근사적으로 성립한다.

스텝 크기를 상수 $`\alpha > 0`$로 고정한 경사 하강법은 다음과 같다.

```math
\mathbf{x}_{k+1} = \mathbf{x}_k - \alpha \nabla f(\mathbf{x}_k)
```

> **용어 정의:** **학습률(learning rate).** 경사 하강법의 스텝 크기 $`\alpha`$를 기계학습에서 부르는 이름이다. 이 장에서는 스텝 크기와 학습률을 같은 뜻으로 쓴다.

오차를 $`\mathbf{e}_k = \mathbf{x}_k - \mathbf{x}^*`$로 두면 $`\nabla f(\mathbf{x}_k) = A\mathbf{x}_k - A\mathbf{x}^* = A\mathbf{e}_k`$이므로 다음이 성립한다.

```math
\mathbf{e}_{k+1} = (I - \alpha A)\,\mathbf{e}_k
```

이 식은 12장 7.3절의 반복 행렬 $`M = I - P^{-1}A`$에서 전처리기를 $`P = \frac{1}{\alpha}I`$로 고른 경우와 같다. 갱신식을 $`\mathbf{x}_{k+1} = \mathbf{x}_k + \alpha(\mathbf{b} - A\mathbf{x}_k)`$로 다시 쓰면 잔차 방향으로 일정한 비율만큼 움직이는 선형계의 반복법이 되며, 이 반복법을 **Richardson 반복(Richardson iteration)** 이라 한다. 이차 함수의 경사 하강법은 $`A\mathbf{x} = \mathbf{b}`$를 푸는 전통적 반복법(12장 7.1절)과 같은 꼴이므로 12장의 수렴 이론을 그대로 쓸 수 있다.

### 1.2 수렴 조건과 수렴률

$`A`$는 대칭이므로 고유값 $`0 < \lambda_{\min} = \lambda_1 \le \cdots \le \lambda_n = \lambda_{\max}`$이 모두 실수이고 고유벡터를 정규 직교 기저로 고를 수 있다(13장 12.1절). $`I - \alpha A`$는 같은 고유벡터를 가지며 고유값은 $`1 - \alpha\lambda_i`$이다. 12장 7.4절에 따라 임의의 시작점에서 수렴할 필요충분조건은 스펙트럼 반경이 1보다 작은 것이다.

```math
\rho(I - \alpha A) = \max\left(|1 - \alpha\lambda_{\min}|,\ |1 - \alpha\lambda_{\max}|\right) < 1 \iff 0 < \alpha < \frac{2}{\lambda_{\max}}
```

스텝 크기의 상한은 가장 큰 곡률 $`\lambda_{\max}`$가 정한다. 그런데 오차의 각 고유 성분은 한 반복에 $`|1 - \alpha\lambda_i|`$배가 되므로, $`\lambda_{\min}`$ 방향의 성분은 $`\alpha`$가 상한에 가까워도 한 반복에 약 $`1 - 2\lambda_{\min}/\lambda_{\max}`$배로만 줄어든다. 스펙트럼 반경을 가장 작게 하는 $`\alpha`$는 두 끝의 크기 $`|1 - \alpha\lambda_{\min}|`$과 $`|1 - \alpha\lambda_{\max}|`$를 같게 만드는 값이며, $`1 - \alpha\lambda_{\min} = -(1 - \alpha\lambda_{\max})`$에서 다음을 얻는다.

```math
\alpha^* = \frac{2}{\lambda_{\min} + \lambda_{\max}}, \qquad \rho^* = \frac{\lambda_{\max} - \lambda_{\min}}{\lambda_{\max} + \lambda_{\min}} = \frac{\kappa - 1}{\kappa + 1}, \qquad \kappa = \frac{\lambda_{\max}}{\lambda_{\min}}
```

$`\kappa`$는 11장 7절의 조건수이며, 대칭 양의 정부호 행렬에서는 $`\kappa_2`$와 같다. 목적 함수의 오차는 $`f(\mathbf{x}_k) - f^* = \frac{1}{2}\mathbf{e}_k^T A\,\mathbf{e}_k = \frac{1}{2}\sum_i \lambda_i c_i^2`$($`c_i`$는 $`\mathbf{e}_k`$의 고유 성분)이므로, 각 성분이 $`\rho^*`$배 이하가 되면 $`f - f^*`$는 $`(\rho^*)^2`$배 이하가 된다. 이것은 7장 10.5절이 정확한 직선 탐색에 대해 제시한 상한 $`\left(\frac{\kappa - 1}{\kappa + 1}\right)^2`$과 같다. 최악의 시작점을 기준으로 하면 매 반복 정확한 직선 탐색을 하는 것과 가장 좋은 고정 스텝의 속도가 같다. 다만 고정 스텝을 쓰려면 $`\lambda_{\min}`$과 $`\lambda_{\max}`$를 미리 알아야 한다.

오차를 $`\varepsilon`$배로 줄이는 데 필요한 반복 횟수는 $`(\rho^*)^k \le \varepsilon`$에서 $`k \ge \ln(1/\varepsilon)/(-\ln\rho^*)`$이다. $`\kappa`$가 크면 $`-\ln\frac{\kappa - 1}{\kappa + 1} = \ln\frac{1 + 1/\kappa}{1 - 1/\kappa} \approx \frac{2}{\kappa}`$이므로 다음과 같다.

```math
k \approx \frac{\kappa}{2}\ln\frac{1}{\varepsilon}
```

$`\kappa = 100`$, $`\varepsilon = 10^{-8}`$이면 약 921번이고, $`\kappa = 10^4`$이면 약 92,100번이다. 3절의 모멘텀은 이 식의 $`\kappa`$를 $`\sqrt{\kappa}`$로 바꾼다.

> **핵심:** 고정 스텝 경사 하강법은 $`0 < \alpha < 2/\lambda_{\max}`$에서만 수렴하고, 최적의 고정 스텝에서도 오차가 매 반복 $`(\kappa - 1)/(\kappa + 1)`$배로 줄어 필요한 반복 횟수가 조건수 $`\kappa`$에 비례한다.

### 1.3 기울기 흐름과 전진 Euler 방법

경사 하강법은 미분 방정식의 수치 해법으로도 읽을 수 있다. 시작점에서 항상 음의 기울기 방향으로 움직이는 곡선 $`\mathbf{x}(t)`$는 다음 상미분 방정식을 만족하며, 이 곡선을 **기울기 흐름(gradient flow)** 이라 한다.

```math
\frac{d\mathbf{x}}{dt} = -\nabla f(\mathbf{x})
```

이 방정식에 스텝 크기 $`h`$의 전진 Euler 방법(22장 2.1절)을 쓰면 $`\mathbf{x}_{k+1} = \mathbf{x}_k - h\nabla f(\mathbf{x}_k)`$가 되어 $`\alpha = h`$인 경사 하강법과 같다 [1]. 기계학습에서 부르는 학습률이 이 시간 스텝이다 [1]. 이차 함수에서는 $`d\mathbf{e}/dt = -A\mathbf{e}`$이고, 고유 성분으로 나누면 각 성분이 22장 8.1절의 모델 문제 $`y' = \lambda y`$에 $`\lambda = -\lambda_i`$를 넣은 방정식이 된다. 22장 8.4절에 따르면 전진 Euler 방법은 $`h \le 2/|\lambda|`$에서만 안정하므로, 모든 성분이 안정하려면 $`h \le 2/\lambda_{\max}`$이어야 하며 1.2절의 수렴 조건과 같다. 정확해에서 가장 느린 성분은 시간이 $`1/\lambda_{\min}`$ 정도 지나야 줄어드는데 스텝 크기는 $`2/\lambda_{\max}`$보다 작아야 하므로, 필요한 스텝 수가 $`\lambda_{\max}/\lambda_{\min} = \kappa`$에 비례한다. 조건수가 큰 최적화 문제는 강성 ODE와 같은 구조이다. 22장 8.5절의 후진 Euler 방법 같은 음적 방법을 기울기 흐름에 쓰면 큰 스텝도 안정하지만, 매 스텝 비선형 방정식을 풀어야 하는 비용이 따른다 [1].

### 1.4 스텝 크기에 따른 반복 횟수

7장 10.4절의 예에서 $`A`$의 고유값은 0.8769와 9.1231이다. 두 고유값의 합은 대각합 10이므로 $`\alpha^* = 2/10 = 0.2`$이고 $`\rho^* = 8.2462/10 = 0.8246`$이다. 같은 시작점 $`(-2, 3)`$에서 여러 고정 스텝으로 기울기의 크기가 $`10^{-8}`$보다 작아질 때까지 반복한다.

```python
import numpy as np

H = np.array([[6.0, -4.0], [-4.0, 4.0]])
b = np.array([10.0, 5.0])
grad = lambda x: H @ x - b
lam = np.linalg.eigvalsh(H)
print("eigenvalues", lam.round(4), "2/lmax", round(2/lam[-1], 4))

for alpha in (0.05, 0.1, 0.2, 0.21, 0.22):
    x = np.array([-2.0, 3.0])
    for k in range(1, 5001):
        x = x - alpha * grad(x)
        g = np.linalg.norm(grad(x))
        if g < 1e-8 or g > 1e8:
            break
    rho = max(abs(1 - alpha * lam))
    print(f"alpha={alpha:4.2f} rho={rho:.4f} k={k:4d} "
          f"|g|={g:.1e}")
```

```text
eigenvalues [0.8769 9.1231] 2/lmax 0.2192
alpha=0.05 rho=0.9562 k= 461 |g|=9.6e-09
alpha=0.10 rho=0.9123 k= 225 |g|=9.8e-09
alpha=0.20 rho=0.8246 k= 115 |g|=8.7e-09
alpha=0.21 rho=0.9159 k= 251 |g|=9.4e-09
alpha=0.22 rho=1.0071 k=2102 |g|=1.0e+08
```

$`\alpha = 0.2`$에서 반복 횟수가 가장 적고, 스텝이 그보다 작거나 크면 $`\rho`$가 커져 반복이 늘어난다. $`\alpha = 0.22`$는 상한 $`2/\lambda_{\max} = 0.2192`$를 넘으므로 $`\rho = 1.0071 > 1`$이 되어 발산한다. 한 반복에 0.7%씩 커지므로 기울기의 크기가 $`10^8`$에 이르기까지 2,102번이 걸렸다. 상한 바로 아래의 $`\alpha = 0.21`$도 $`\alpha = 0.1`$보다 느리므로, 스텝 크기는 상한에 가까울수록 좋은 것이 아니다. 최적 고정 스텝의 115번은 7장 10.5절의 정확한 직선 탐색이 같은 허용값에 쓴 39번보다 많다. 1.2절의 비교는 최악의 시작점을 기준으로 한 것이고, 정확한 직선 탐색은 이 시작점에서 매 반복 $`f - f^*`$를 0.324배로 줄여 상한 0.68보다 빨랐기 때문이다. $`\alpha = 0.2`$의 고정 스텝은 두 성분을 모두 0.8246배로 줄이므로 $`f - f^*`$는 매 반복 정확히 $`0.8246^2 \approx 0.68`$배가 된다.

---

<br>

## 2. 부정확한 직선 탐색

### 2.1 정확한 직선 탐색의 비용

7장 10.2절은 매 반복 $`\phi(\alpha) = f(\mathbf{x}_k - \alpha\nabla f(\mathbf{x}_k))`$를 황금 분할 탐색으로 최소화했다. 일반 함수에서 이 1차원 최소화는 반복마다 여러 번의 함수 평가를 요구하며, 7장 12.1절의 예에서 황금 분할 탐색은 한 번의 1차원 최소화에 44번의 함수 평가를 썼다. 정확한 직선 탐색은 1차원 최소화의 비용이 탐색 방향을 계산하는 비용보다 작을 때에만 쓰이고 [2], 대개는 추가로 드는 계산만큼의 이득이 없다 [3]. 7장 10.3절의 지그재그가 보여 주듯이, 방향이 나쁘면 그 방향의 최소점을 정확히 찾아도 수렴은 느리다. 반대로 고정 스텝은 함수 평가가 필요 없지만 1.2절처럼 $`\lambda_{\max}`$를 알아야 하고, 일반 함수에서는 곡률이 위치에 따라 바뀐다. 실용적인 방법은 그 사이에 있다. 매 반복 몇 번의 함수 평가로, 함수값이 충분히 줄면서 지나치게 짧지 않은 스텝 크기를 고른다. 이를 **부정확한 직선 탐색(inexact line search)** 이라 한다.

### 2.2 Armijo 조건과 역추적 직선 탐색

현재 점 $`\mathbf{x}`$에서 하강 방향 $`\mathbf{d}`$, 즉 $`\nabla f(\mathbf{x})^T\mathbf{d} < 0`$인 방향을 따라 $`\phi(t) = f(\mathbf{x} + t\mathbf{d})`$를 생각한다. $`\phi'(0) = \nabla f(\mathbf{x})^T\mathbf{d}`$이므로 $`t`$가 작을 때 $`\phi(t) \approx \phi(0) + t\,\nabla f(\mathbf{x})^T\mathbf{d}`$이다.

> **용어 정의:** **Armijo 조건(Armijo condition).** 상수 $`0 < c_1 < 1`$에 대해 스텝 크기 $`t`$가 $`f(\mathbf{x} + t\mathbf{d}) \le f(\mathbf{x}) + c_1 t\,\nabla f(\mathbf{x})^T\mathbf{d}`$를 만족하는 것이다. 1차 근사가 예측한 감소량의 $`c_1`$배 이상을 실제로 줄이라는 뜻이며, 충분 감소 조건(sufficient decrease condition)이라고도 한다.

> **용어 정의:** **역추적 직선 탐색(backtracking line search).** $`t = 1`$에서 시작해 Armijo 조건이 성립할 때까지 $`t`$에 상수 $`\beta \in (0, 1)`$를 곱해 줄이는 직선 탐색이다.

$`c_1`$은 1차 근사가 예측한 감소량 가운데 실제로 요구하는 비율이다. Boyd와 Vandenberghe는 $`c_1`$을 0.01\~0.3, $`\beta`$를 0.1\~0.8에서 고르는 것이 보통이라 하고 [2], Bindel은 $`c_1 = 10^{-4}`$과 $`\beta = 0.5`$를 흔한 값으로 든다 [3]. $`\nabla f^T\mathbf{d} < 0`$이고 $`c_1 < 1`$이므로 충분히 작은 $`t`$에서는 $`\phi(t) \approx \phi(0) + t\nabla f^T\mathbf{d} < \phi(0) + c_1 t\nabla f^T\mathbf{d}`$가 되어 조건이 성립하고, 따라서 역추적은 반드시 끝난다 [2]. 조건이 성립하는 구간이 $`(0, t_0]`$이면 역추적의 결과는 $`t = 1`$이거나 $`t \in (\beta t_0, t_0]`$이다 [2]. 즉 $`t \ge \min(1, \beta t_0)`$이어서, 받아들일 수 있는 가장 긴 스텝보다 $`\beta`$배 넘게 짧아지지 않는다. 6절의 quasi-Newton 방법에서는 $`t = 1`$이 자연스러운 첫 시도이다.

![그림 1. 7장 10.4절의 예에서 시작점의 음의 기울기 방향을 따른 목적 함수와 Armijo 조건의 기준선](../../images/Ch26_Armijo-Condition.png)

*그림 1. 7장 10.4절의 예에서 시작점의 음의 기울기 방향을 따른 목적 함수와 Armijo 조건의 기준선*

그림 1은 7장 10.4절의 예에서 시작점 $`(-2, 3)`$의 음의 기울기 $`\mathbf{d} = (34, -15)`$ 방향으로 자른 $`\phi(t)`$(검은 실선)와 기준선들이다. 파란 파선은 접선 $`\phi(0) + t\phi'(0)`$이고 $`\phi'(0) = -\|\nabla f\|^2 = -1381`$이다. 빨간 일점쇄선($`c_1 = 0.3`$)과 녹색 점선($`c_1 = 10^{-4}`$) 아래에 $`\phi(t)`$가 있는 $`t`$가 각각의 조건을 만족하며, $`c_1`$이 작을수록 기준선이 수평에 가까워 긴 스텝도 받아들인다. 역추적은 $`t = 1, 0.5, 0.25`$에서 $`\phi = 4654, 876, 104.1`$이 모두 $`\phi(0) = 77`$보다 커서 거절하고, $`t = 0.125`$에서 $`\phi = -2.53`$이 두 기준선 아래에 있어 받아들인다. 정확한 직선 탐색의 최소점은 $`t = 0.1159`$(7장 10.5절)이므로, 네 번의 함수 평가로 그 근처의 스텝을 얻었다.

### 2.3 곡률 조건과 Wolfe 조건

Armijo 조건은 충분히 작은 모든 $`t`$에서 성립하므로 그것만으로는 지나치게 짧은 스텝을 막지 못한다. 역추적은 큰 $`t`$부터 줄여 가므로 이 문제가 없지만, 스텝을 늘리기도 하는 탐색이나 quasi-Newton 방법에서는 다음 조건을 함께 요구한다.

> **용어 정의:** **곡률 조건(curvature condition).** 상수 $`c_1 < c_2 < 1`$에 대해 $`\nabla f(\mathbf{x} + t\mathbf{d})^T\mathbf{d} \ge c_2\,\nabla f(\mathbf{x})^T\mathbf{d}`$를 만족하는 것이다. Armijo 조건과 곡률 조건을 함께 Wolfe 조건(Wolfe conditions)이라 한다 [3].

새 점에서의 방향 도함수 $`\phi'(t)`$가 처음의 $`\phi'(0) < 0`$보다 충분히 커져야 한다는 뜻이다. $`\phi`$가 아직 가파르게 내려가는 중이면 더 갈 수 있으므로 그 스텝은 거절된다. SciPy의 `minimize(method='BFGS')`는 두 조건의 상수를 `c1`(기본값 $`10^{-4}`$)과 `c2`(기본값 0.9)로 받으며 $`0 < c_1 < c_2 < 1`$을 요구한다 [4]. 곡률 조건은 6절의 quasi-Newton 방법에 필요한 성질을 보장한다. 스텝 $`\mathbf{s} = t\mathbf{d}`$와 기울기의 변화 $`\mathbf{y} = \nabla f(\mathbf{x} + \mathbf{s}) - \nabla f(\mathbf{x})`$에 대해 다음이 성립한다.

```math
\mathbf{y}^T\mathbf{s} = t\left(\nabla f(\mathbf{x} + t\mathbf{d})^T\mathbf{d} - \nabla f(\mathbf{x})^T\mathbf{d}\right) \ge t\,(c_2 - 1)\,\nabla f(\mathbf{x})^T\mathbf{d} > 0
```

마지막 부등식은 $`c_2 < 1`$이고 $`\nabla f(\mathbf{x})^T\mathbf{d} < 0`$이기 때문이다. 6.3절에서 보이듯이 $`\mathbf{y}^T\mathbf{s} > 0`$이면 BFGS 갱신이 양의 정부호를 유지한다.

### 2.4 역추적 직선 탐색의 계산 예

7장 10.4절의 예에 최급 하강 방향과 역추적 직선 탐색($`c_1 = 10^{-4}`$, $`\beta = 0.5`$)을 쓴다. 받아들인 스텝의 함수값을 다음 반복의 $`f(\mathbf{x})`$로 다시 쓰므로, 한 반복의 함수 평가 횟수는 시도한 스텝의 개수와 같다.

```python
import numpy as np

H = np.array([[6.0, -4.0], [-4.0, 4.0]])
b = np.array([10.0, 5.0])
nfev = 0

def f(x):
    global nfev
    nfev += 1
    return 0.5 * x @ H @ x - b @ x + 18

grad = lambda x: H @ x - b

def backtracking(x, fx, g, d, c1=1e-4, beta=0.5):
    """Shrink t from 1 until the Armijo condition holds."""
    t = 1.0
    while True:
        f_new = f(x + t * d)
        if f_new <= fx + c1 * t * (g @ d):
            return t, f_new
        t *= beta

x = np.array([-2.0, 3.0])
fx = f(x)
for k in range(1, 1001):
    g = grad(x)
    t, fx = backtracking(x, fx, g, -g)
    x = x - t * g
    if k <= 3:
        print(k, t, x)
    if np.linalg.norm(grad(x)) < 1e-6:
        break
print("iterations", k, "f evaluations", nfev)
print("x =", x.round(6), "f =", round(fx, 6))
```

```text
1 0.125 [2.25  1.125]
2 0.5 [2.75  5.875]
3 0.125 [4.875  4.9375]
iterations 49 f evaluations 149
x = [7.5  8.75] f = -41.375
```

첫 반복의 점 $`(2.25, 1.125)`$는 그림 1에서 받아들인 $`t = 0.125`$의 결과이다. 49번의 반복 동안 스텝은 0.125(25번)와 0.5(24번)를 번갈아 가므로, 함수 평가는 $`25 \times 4 + 24 \times 2`$에 시작점의 1번을 더한 149번이다. 정확한 직선 탐색은 반복 횟수가 더 적지만, 7장 12.1절처럼 1차원 최소화 한 번에 수십 번의 함수 평가가 들면 전체 평가 횟수는 그보다 훨씬 많다. 비용을 비교할 때는 반복 횟수가 아니라 함수 평가의 총수를 본다.

> **주의:** **함수값 비교의 한계.** 위 코드에서 허용값을 $`10^{-8}`$로 줄이면 1,000번의 반복과 23,968번의 함수 평가 뒤에도 멈추지 않는다. 극소점 근처에서 $`f - f^* = \frac{1}{2}\mathbf{e}^T A\,\mathbf{e}`$는 오차의 제곱에 비례하므로, 기울기의 크기가 $`10^{-7}`$ 정도이면 $`f - f^*`$는 $`10^{-15}`$ 정도가 되어 41.375 근처에서 이웃한 배정밀도 수의 간격 $`7.1 \times 10^{-15}`$(4장 5.4절)보다 작아진다. 그러면 Armijo 조건의 비교가 반올림 오차로 결정되어 기울기가 더 줄지 않는다. 함수값의 차이로 판정하는 조건은 $`f - f^*`$가 $`|f|`$의 머신 엡실론 배 정도에 이르면 더 이상 쓸 수 없다.

---

<br>

## 3. 모멘텀과 가속

### 3.1 heavy ball 방법

7장 10.3절에서 본 대로 정확한 직선 탐색의 연속한 방향은 서로 직교하여 경로가 지그재그를 그린다. 길고 좁은 골짜기에서 기울기 가운데 골짜기를 가로지르는 성분은 반복마다 부호가 바뀌고, 골짜기를 따라가는 성분은 부호가 유지된다. 지난 스텝들을 누적하면 부호가 바뀌는 성분은 서로 상쇄되고 유지되는 성분은 쌓인다. 고전적 모멘텀(classical momentum)은 이 발상을 속도 벡터 $`\mathbf{v}`$로 구현한다 [5].

```math
\mathbf{v}_{k+1} = \mu\,\mathbf{v}_k - \alpha\nabla f(\mathbf{x}_k), \qquad \mathbf{x}_{k+1} = \mathbf{x}_k + \mathbf{v}_{k+1}
```

$`\mathbf{v}_{k+1} = \mathbf{x}_{k+1} - \mathbf{x}_k`$이므로 속도를 지우면 기울기 스텝에 직전 스텝의 $`\mu`$배를 더하는 꼴이 된다 [6]. $`0 \le \mu < 1`$을 **모멘텀 계수(momentum coefficient)** 라 한다.

```math
\mathbf{x}_{k+1} = \mathbf{x}_k - \alpha\nabla f(\mathbf{x}_k) + \mu\,(\mathbf{x}_k - \mathbf{x}_{k-1})
```

> **용어 정의:** **heavy ball 방법(heavy ball method).** $`\alpha`$와 $`\mu`$를 상수로 두고 위 식으로 반복하는 Polyak의 모멘텀 방법이다. $`\mu = 0`$이면 고정 스텝 경사 하강법이 된다.

이름은 마찰이 있는 면 위를 굴러가는 무거운 공에서 왔다. 공은 지금 위치의 기울기만이 아니라 지금까지 얻은 속도로도 움직이며, 마찰이 속도를 매 스텝 $`\mu`$배로 줄인다. 기울기 흐름(1.3절)이 1계 ODE였다면 모멘텀 방법은 Newton의 운동 제2법칙에서 동기를 얻은 2계 ODE를 이산화한 것으로 볼 수 있다 [1]. 식을 펼치면 $`\mathbf{x}_{k+1} - \mathbf{x}_k`$는 지난 기울기들에 $`\mu`$의 거듭제곱을 가중치로 곱한 합이므로, 지속되는 하강 방향의 기여는 쌓이고 진동하는 방향의 기여는 상쇄된다 [6].

### 3.2 이차 함수에서의 수렴률

이차 함수에서 오차 $`\mathbf{e}_k`$의 고유 성분 $`e_k`$(고유값 $`\lambda`$)는 heavy ball 식에서 다음 점화식을 만족한다.

```math
e_{k+1} = (1 + \mu - \alpha\lambda)\,e_k - \mu\,e_{k-1}
```

이것은 상수 계수 2차 선형 동차 점화식이고, 특성 방정식은 $`r^2 - (1 + \mu - \alpha\lambda)\,r + \mu = 0`$이다. 두 근의 곱이 $`\mu`$이므로 근이 복소수(또는 중근)이면 두 근의 절댓값이 모두 $`\sqrt{\mu}`$이다. 근이 서로 다른 실수가 아닐 조건은 판별식이 0 이하인 것이며, 정리하면 다음과 같다.

```math
(1 - \sqrt{\mu})^2 \le \alpha\lambda \le (1 + \sqrt{\mu})^2
```

> **[이산수학]** 상수 계수 2차 선형 동차 점화식 $`a_k = A a_{k-1} + B a_{k-2}`$의 해는 특성 방정식 $`t^2 - At - B = 0`$의 두 근 $`r \ne s`$로 $`a_k = C r^k + D s^k`$이고, 중근 $`r`$이면 $`a_k = (C + Dk)\,r^k`$이다. 복소 근에서도 같은 꼴이 성립하므로, 수열이 0으로 가는 속도는 절댓값이 큰 근이 정한다.

이 구간이 $`[\lambda_{\min}, \lambda_{\max}]`$ 전체를 덮으면 모든 성분이 같은 비율 $`\sqrt{\mu}`$로 줄어든다. 양 끝을 등호로 맞춘 $`(1 - \sqrt{\mu})^2 = \alpha\lambda_{\min}`$, $`(1 + \sqrt{\mu})^2 = \alpha\lambda_{\max}`$를 나누면 $`(1 + \sqrt{\mu})/(1 - \sqrt{\mu}) = \sqrt{\kappa}`$이고, 이로부터 다음을 얻는다.

```math
\alpha = \left(\frac{2}{\sqrt{\lambda_{\min}} + \sqrt{\lambda_{\max}}}\right)^2, \qquad \mu = \left(\frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1}\right)^2, \qquad |r| = \sqrt{\mu} = \frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1}
```

이 값은 Goh가 정리한 heavy ball 방법의 최적 매개변수와 같고 [7], 수렴률은 Bottou 등이 경사 하강법의 $`(\kappa - 1)/(\kappa + 1)`$과 대비해 제시한 $`(\sqrt{\kappa} - 1)/(\sqrt{\kappa} + 1)`$이다 [6]. 1.2절과 같은 계산으로 반복 횟수는 $`k \approx \frac{\sqrt{\kappa}}{2}\ln\frac{1}{\varepsilon}`$이어서 경사 하강법보다 약 $`\sqrt{\kappa}`$배 적다. 조건수가 $`R`$일 때 모멘텀 방법이 최급 하강법보다 $`\sqrt{R}`$배 적은 반복으로 같은 정확도에 이른다는 Polyak의 결과가 이것이다 [5]. 매 반복 $`\alpha`$와 $`\mu`$를 목적 함수가 가장 작아지도록 다시 고르면 heavy ball 식은 선형 공액 기울기법과 같아진다 [6]. 양 끝 $`\lambda_{\min}`$과 $`\lambda_{\max}`$에서는 판별식이 0이어서 중근이 되고, 그 성분은 $`(C + Dk)\,r^k`$ 꼴로 줄어든다. 인수 $`k`$ 때문에 처음 몇 반복 동안은 오차가 오히려 커질 수 있으며, 3.4절의 그림 2에서 이 현상이 보인다.

### 3.3 Nesterov 가속 경사법

**Nesterov 가속 경사법(Nesterov's accelerated gradient, NAG)** 은 직전 스텝만큼 먼저 이동한 점에서 기울기를 계산한다 [6].

```math
\mathbf{y}_k = \mathbf{x}_k + \mu\,(\mathbf{x}_k - \mathbf{x}_{k-1}), \qquad \mathbf{x}_{k+1} = \mathbf{y}_k - \alpha\nabla f(\mathbf{y}_k)
```

속도로 쓰면 $`\mathbf{v}_{k+1} = \mu\mathbf{v}_k - \alpha\nabla f(\mathbf{x}_k + \mu\mathbf{v}_k)`$이며, heavy ball 방법과 다른 점은 기울기를 $`\mathbf{x}_k`$가 아니라 먼저 이동한 점 $`\mathbf{x}_k + \mu\mathbf{v}_k`$에서 계산한다는 것뿐이다 [5]. 먼저 이동한 결과 목적 함수가 커지면 그 점의 기울기가 되돌아오는 방향을 더 강하게 가리키므로 속도를 더 빨리 바로잡는다 [5].

강볼록이 아닌 매끄러운 볼록 함수와 정확한 기울기에서 NAG의 $`f - f^*`$는 $`O(1/k^2)`$로 줄어들어 경사 하강법의 $`O(1/k)`$보다 빠르며 [5], 이것은 기울기만 쓰는 방법이 얻을 수 있는 가장 좋은 속도이다 [6]. 그러나 두 모멘텀 방법의 수렴 이론은 잡음 없는 기울기를 가정하고, 확률적 기울기(4절)를 쓰면 점근적 수렴 속도의 이점은 사라지며 상수만 개선될 수 있다 [5], [6]. 그래도 Sutskever 등은 신경망 학습에서 감소 방향이 여러 스텝에 걸쳐 유지되는 초기 구간에서는 모멘텀이 큰 효과를 낸다고 보고했다 [5].

### 3.4 세 방법의 수치 비교

$`A = \text{diag}(1, \kappa)`$인 이차 함수를 $`(1, 1)`$에서 시작해 오차가 처음의 $`10^{-8}`$배가 될 때까지 반복한다. 경사 하강법은 1.2절의 최적 고정 스텝을, heavy ball 방법은 3.2절의 최적 매개변수를 쓰고, NAG는 $`\alpha = 1/\lambda_{\max}`$와 $`\mu = (\sqrt{\kappa} - 1)/(\sqrt{\kappa} + 1)`$을 쓴다.

```python
import numpy as np

def run(kappa, method, tol=1e-8, kmax=100000):
    lam = np.array([1.0, kappa])          # A = diag(1, kappa)
    grad = lambda x: lam * x
    x_old = x = np.array([1.0, 1.0])
    r = np.sqrt(kappa)
    for k in range(1, kmax):
        if method == "GD":
            x_new = x - 2 / (1 + kappa) * grad(x)
        elif method == "HB":              # Polyak heavy ball
            a = 4 / (1 + r)**2
            beta = ((r - 1) / (r + 1))**2
            x_new = x - a * grad(x) + beta * (x - x_old)
        else:                             # Nesterov
            beta = (r - 1) / (r + 1)
            y = x + beta * (x - x_old)
            x_new = y - grad(y) / kappa
        x_old, x = x, x_new
        if np.linalg.norm(x) < tol * np.sqrt(2):
            return k

print(" kappa    GD    HB  NAG")
for kappa in (10, 100, 1000, 10000):
    ks = [run(kappa, m) for m in ("GD", "HB", "NAG")]
    print(f"{kappa:6d} {ks[0]:5d} {ks[1]:5d} {ks[2]:4d}")
```

```text
 kappa    GD    HB  NAG
    10    92    34   56
   100   922   117  201
  1000  9211   391  659
 10000 92104  1297 2107
```

$`\kappa`$가 10배가 될 때 경사 하강법의 반복 횟수는 10배씩 늘고, heavy ball 방법과 NAG는 3.2\~3.6배씩 늘어난다($`\sqrt{10} \approx 3.16`$). $`\kappa = 100`$에서 경사 하강법의 922번은 1.2절의 예측 921번과 맞는다. heavy ball 방법의 117번은 3.2절의 식이 예측하는 $`\frac{10}{2}\ln 10^8 \approx 92`$번보다 많은데, 시작점의 두 성분이 모두 중근을 갖는 양 끝 고유값에 있어 오차가 $`k\,r^k`$ 꼴로 줄기 때문이다.

![그림 2. 경사 하강법, heavy ball 방법, NAG의 처음 25번 반복과 오차의 감소](../../images/Ch26_Momentum-Comparison.png)

*그림 2. 경사 하강법, heavy ball 방법, NAG의 처음 25번 반복과 오차의 감소*

그림 2의 왼쪽은 $`\kappa = 25`$에서 $`(-1, 0.4)`$에서 시작한 세 방법의 처음 25번 반복을 등고선 위에 그린 것이다. 경사 하강법(파랑)은 골짜기를 가로지르며 지그재그로 나아가고, heavy ball 방법(빨강)은 더 크게 출렁이지만 같은 반복 동안 골짜기를 따라 더 멀리 간다. NAG(초록)는 첫 스텝에 $`y`$ 성분이 0이 되어 축을 따라 곧게 간다. $`\alpha = 1/\lambda_{\max}`$이면 곡률이 $`\lambda_{\max}`$인 성분이 기울기 스텝 한 번에 $`1 - \alpha\lambda_{\max} = 0`$배가 되기 때문이며, 고유벡터가 좌표축과 일치하는 이 예에서만 나타나는 결과이다. 오른쪽은 $`\kappa = 100`$에서 $`(1, 1)`$에서 시작한 오차를 로그 눈금으로 그린 것으로, 선의 기울기가 가파를수록 수렴이 빠르다. heavy ball 방법의 오차는 처음 몇 반복 동안 커졌다가 가장 빠르게 줄어든다.

---

<br>

## 4. 확률적 경사 하강법

### 4.1 유한합 목적 함수

기계학습의 목적 함수는 대개 데이터 점마다의 손실 $`f_i`$의 평균이다.

```math
F(\mathbf{w}) = \frac{1}{n}\sum_{i=1}^{n} f_i(\mathbf{w})
```

14장 4절의 최소제곱 회귀에서 $`f_i(\mathbf{w}) = (\mathbf{x}_i^T\mathbf{w} - y_i)^2`$로 두면 $`F`$는 오차 제곱합을 $`n`$으로 나눈 것이다. $`\nabla F = \frac{1}{n}\sum_i \nabla f_i`$를 계산하려면 모든 데이터 점을 한 번씩 거쳐야 하므로, $`n`$이 수백만이면 경사 하강법의 한 스텝이 데이터 전체를 읽는 일이 된다. 한 스텝의 기울기에 쓰는 데이터의 양에 따라 방법의 이름이 표 1처럼 나뉜다 [8]. Bottou 등은 미니 배치 방법도 확률적 경사 방법의 틀 안에서 다루며 [6], 이 장에서도 미니 배치를 쓰는 경우를 SGD라 부른다.

| 이름 | 한 스텝의 기울기에 쓰는 데이터 |
|:-----|:-----|
| 배치 경사 하강법(batch gradient descent) | 데이터 전체 |
| 미니 배치 경사 하강법(mini-batch gradient descent) | 무작위로 고른 작은 부분 집합 |
| 확률적 경사 하강법(stochastic gradient descent, SGD) | 무작위로 고른 데이터 점 하나 |

*표 1. 기울기에 쓰는 데이터의 양에 따른 경사 하강법의 이름*

### 4.2 미니 배치 기울기와 분산

반복 $`k`$에서 무작위로 고른 첨자 집합 $`S_k`$로 기울기를 추정한다 [6].

```math
\mathbf{g}_k = \frac{1}{|S_k|}\sum_{i \in S_k} \nabla f_i(\mathbf{w}_k), \qquad \mathbf{w}_{k+1} = \mathbf{w}_k - \alpha_k\,\mathbf{g}_k
```

$`S_k`$의 원소를 $`\{1, \ldots, n\}`$에서 균등하게 뽑으면 $`E[\nabla f_i(\mathbf{w})] = \frac{1}{n}\sum_i \nabla f_i(\mathbf{w}) = \nabla F(\mathbf{w})`$이므로 $`\mathbf{g}_k`$는 $`\nabla F(\mathbf{w}_k)`$의 불편 추정량이다. 미니 배치의 크기를 $`n_{mb}`$로 하면 한 스텝의 비용은 데이터 점 하나를 쓸 때의 $`n_{mb}`$배이고, 그 대가로 추정량의 분산은 $`1/n_{mb}`$배가 된다 [6].

> **[확률및통계]** 서로 독립이고 분산이 $`\sigma^2`$인 확률 변수 $`m`$개의 표본 평균은 기댓값이 같고 분산이 $`\sigma^2/m`$이다. 표준 편차는 $`1/\sqrt{m}`$배로만 줄어들므로, 미니 배치를 100배 키워도 기울기 추정의 잡음 크기는 10배만 줄어든다.

데이터 전체를 한 번 거치는 단위를 **에폭(epoch)** 이라 한다 [1]. 흔한 구현은 에폭마다 데이터의 순서를 섞은 뒤 앞에서부터 $`n_{mb}`$개씩 잘라 쓰며, 3장 실습 11.3절의 `batch_generator`를 섞은 첨자 배열에 적용한 것과 같다. 이렇게 하면 한 에폭 안에서는 같은 데이터 점을 두 번 쓰지 않는다.

### 4.3 학습률 일정과 Robbins-Monro 조건

학습률을 상수 $`\bar{\alpha}`$로 고정하면, 기울기에 잡음이 있으므로 목적 함수의 기댓값은 최적값 근처의 어떤 영역까지만 선형으로 수렴하고 그 뒤로는 잡음 때문에 더 나아가지 못한다 [6]. 그 영역의 크기는 $`\bar{\alpha}`$에 비례하므로, 학습률을 줄이면 최적값에 더 가까이 가지만 수렴 속도가 느려진다 [6]. 잡음이 없는 배치 경사 하강법은 1.2절처럼 최적값으로 선형 수렴한다.

최적값으로 수렴하려면 학습률을 줄여 가야 하며, Robbins와 Monro의 확률적 근사 이론에서 온 조건은 다음과 같다 [6].

```math
\sum_{k=1}^{\infty} \alpha_k = \infty, \qquad \sum_{k=1}^{\infty} \alpha_k^2 < \infty
```

첫째 조건은 학습률의 합이 발산해야 시작점이 아무리 멀어도 최적점까지 갈 수 있다는 뜻이다. 둘째 조건은 잡음이 쌓여 생기는 흔들림이 유한하게 남도록 학습률이 충분히 빨리 줄어야 한다는 뜻이다. $`\alpha_k = \beta/(\gamma + k)`$ 꼴은 두 조건을 모두 만족하며, 강볼록 함수에서 적절한 $`\beta`$와 $`\gamma`$를 쓰면 $`E[F(\mathbf{w}_k) - F^*] = O(1/k)`$이다 [6]. 실무에서는 진전이 멈추면 학습률을 절반으로 줄이는 계단식 일정도 쓰며, 학습률을 절반으로 줄일 때마다 그 학습률을 두 배 길게 유지하면 결과적으로 $`O(1/k)`$의 속도가 된다 [6].

$`O(1/k)`$는 배치 경사 하강법의 선형 수렴보다 느리다. 그런데도 SGD가 기계학습에서 쓰이는 이유는 두 가지이다. 한 스텝의 비용이 데이터의 크기 $`n`$과 무관하므로 데이터를 한 번 읽는 동안 많은 스텝을 진행할 수 있다. 또 모델의 매개변수는 잡음이 있는 데이터에서 추정한 값이므로 통계적 오차보다 훨씬 정밀하게 최적화해도 참값에 대한 정확도는 거의 나아지지 않는다. 4.4절에서 이 두 점을 확인한다.

### 4.4 선형 회귀의 계산 예

$`y = 2 + 3x + \varepsilon`$($`\varepsilon \sim N(0, 0.5^2)`$)에서 1,000개의 점을 만들고, 평균 제곱 오차의 절반 $`F(\mathbf{w}) = \frac{1}{2n}\|X\mathbf{w} - \mathbf{y}\|^2`$를 세 방법으로 최소화한다. 기준은 14장 4.7절의 정규 방정식과 같은 최소제곱 해 $`\mathbf{w}_{LS}`$이며 `np.linalg.lstsq`로 구한다. 세 방법 모두 에폭마다 데이터를 한 번 거치므로, 같은 에폭에서 기울기의 계산량이 같다.

```python
import numpy as np

rng = np.random.default_rng(0)
n = 1000
x = rng.uniform(0, 1, n)
y = 2.0 + 3.0 * x + 0.5 * rng.standard_normal(n)
X = np.column_stack([np.ones(n), x])
w_ls = np.linalg.lstsq(X, y, rcond=None)[0]

def grad(w, idx):
    """Gradient of half the mean squared error on rows idx."""
    Xi, yi = X[idx], y[idx]
    return Xi.T @ (Xi @ w - yi) / len(idx)

def train(batch, lr, epochs, decay=0.0):
    rng = np.random.default_rng(1)
    w, step, hist = np.zeros(2), 0, []
    for ep in range(epochs):
        perm = rng.permutation(n)
        for s in range(0, n, batch):
            a = lr / (1 + decay * step)
            w = w - a * grad(w, perm[s:s + batch])
            step += 1
        hist.append(np.linalg.norm(w - w_ls))
    return hist

print("w_ls =", w_ls.round(4), "distance to (2, 3):",
      round(np.linalg.norm(w_ls - [2.0, 3.0]), 4))
print("eigenvalues of X^T X / n:",
      np.linalg.eigvalsh(X.T @ X / n).round(3))
runs = {"full GD": train(n, 1.0, 100),
        "SGD const": train(10, 0.1, 100),
        "SGD decay": train(10, 0.2, 100, decay=0.003)}
for name, h in runs.items():
    e = (0, 4, 19, 49, 99)
    print(f"{name:9s}", " ".join(f"{h[i]:.1e}" for i in e))
```

```text
w_ls = [1.9994 2.9896] distance to (2, 3): 0.0104
eigenvalues of X^T X / n: [0.063 1.285]
full GD   1.8e+00 1.2e+00 4.5e-01 6.4e-02 2.5e-03
SGD const 8.5e-01 8.5e-02 2.2e-02 3.4e-02 9.0e-03
SGD decay 5.2e-01 5.4e-02 1.2e-02 3.9e-03 1.2e-03
```

마지막 세 행은 1, 5, 20, 50, 100에폭 뒤의 $`\|\mathbf{w} - \mathbf{w}_{LS}\|`$이다. 배치 경사 하강법은 에폭마다 한 스텝만 가므로 100에폭 뒤에야 $`2.5 \times 10^{-3}`$에 이른다. $`X^TX/n`$의 고유값은 0.063과 1.285여서 $`\kappa \approx 20`$이고, 학습률 1.0은 상한 $`2/1.285 \approx 1.56`$ 안에 있다. 크기 10의 미니 배치를 쓰는 SGD는 한 에폭에 100스텝을 가므로 5에폭 만에 오차가 $`8.5 \times 10^{-2}`$로 떨어지지만, 상수 학습률 0.1에서는 그 뒤로 더 줄지 않고 흔들린다. 4.3절의 잡음 영역이다. 학습률을 $`\alpha_k = 0.2/(1 + 0.003k)`$($`k`$는 스텝 번호)로 줄인 경우는 $`\beta/(\gamma + k)`$ 꼴이어서 Robbins-Monro 조건을 만족하며, 흔들림이 점점 작아져 100에폭 뒤 $`1.2 \times 10^{-3}`$에 이른다.

![그림 3. 선형 회귀에서 배치 경사 하강법과 미니 배치 SGD의 에폭별 오차](../../images/Ch26_SGD-Convergence.png)

*그림 3. 선형 회귀에서 배치 경사 하강법과 미니 배치 SGD의 에폭별 오차*

그림 3은 세 방법의 오차를 매 에폭 로그 눈금으로 그린 것이다. 상수 학습률의 SGD(빨강)는 처음 몇 에폭에 빠르게 내려간 뒤 $`10^{-3}`$과 $`10^{-1}`$ 사이에서 오르내리고, 학습률을 줄인 SGD(초록)는 오르내림이 점점 작아진다. 회색 점선은 $`\mathbf{w}_{LS}`$와 데이터를 만든 참값 $`(2, 3)`$의 거리 $`1.0 \times 10^{-2}`$이다. 최적화 오차를 이보다 훨씬 작게 줄여도 참값과의 거리는 크게 줄지 않으므로, 이 문제에서는 SGD가 몇 에폭 만에 도달한 정밀도로 충분하다.

---

<br>

## 5. 적응적 학습률 방법

### 5.1 AdaGrad와 RMSProp

1절의 어려움은 곡률이 방향마다 다른데 학습률은 하나라는 데서 왔다. Newton 방법은 Hessian 행렬의 역행렬로 방향마다 스텝을 조정하지만, 확률적 기울기와 비볼록 함수에서는 곡률을 정확히 근사하기 어렵다. 그래서 매개변수의 각 성분마다 기울기 크기의 이력으로 학습률을 따로 조정하는 대각 스케일링 방법이 쓰인다 [6]. 아래 식에서 제곱, 제곱근, 나눗셈은 성분별로 계산하고, $`\delta`$는 0으로 나누는 것을 막는 작은 양수이다.

**AdaGrad**는 기울기 제곱의 합을 누적해 그 제곱근으로 나눈다 [6].

```math
\mathbf{r}_k = \mathbf{r}_{k-1} + \mathbf{g}_k^2, \qquad \mathbf{w}_{k+1} = \mathbf{w}_k - \frac{\alpha}{\sqrt{\mathbf{r}_k + \delta}}\,\mathbf{g}_k
```

기울기가 자주 큰 성분은 학습률이 빨리 줄고, 기울기가 작은 성분은 학습률이 크게 남는다. 그러나 $`\mathbf{r}_k`$는 계속 커지므로 학습률이 단조롭게 줄어 0으로 가며 학습이 멈출 수 있고 [1], 학습 초기에 학습률이 지나치게 빨리 줄어드는 경우가 많다 [6]. **RMSProp**은 합 대신 지수 이동 평균을 써서 오래된 기울기의 영향을 줄이므로 학습률이 0으로 가지 않는다 [1], [6].

```math
\mathbf{r}_k = \gamma\,\mathbf{r}_{k-1} + (1 - \gamma)\,\mathbf{g}_k^2, \qquad \mathbf{w}_{k+1} = \mathbf{w}_k - \frac{\alpha}{\sqrt{\mathbf{r}_k + \delta}}\,\mathbf{g}_k
```

$`\sqrt{\mathbf{r}_k}`$는 각 성분의 최근 기울기 크기를 추정하므로, 나눈 뒤의 기울기는 각 성분의 크기가 1 정도가 된다 [6]. 곡률이 큰 방향은 기울기도 커서 스텝이 줄고, 곡률이 작은 방향은 스텝이 커진다. 1.2절의 조건수 문제를 좌표축 방향에 한해 완화한다.

> **주의:** 대각 스케일링은 좌표축 방향의 곡률 차이만 보정한다. 7장 10.4절의 예처럼 Hessian 행렬의 고유벡터가 좌표축과 어긋나 있으면 성분별 스케일링으로 없앨 수 없는 조건수가 남는다. 고유벡터 방향까지 보정하려면 6절처럼 행렬 전체를 근사해야 한다.

### 5.2 Adam과 편향 보정

**Adam**은 모멘텀처럼 기울기의 이동 평균(1차 모멘트)을 방향으로 쓰고, RMSProp처럼 기울기 제곱의 이동 평균(2차 모멘트)으로 성분별 스텝을 조정한다 [1]. Kingma와 Ba의 알고리즘은 다음과 같다 [9].

```math
\mathbf{m}_t = \beta_1\mathbf{m}_{t-1} + (1 - \beta_1)\,\mathbf{g}_t, \qquad \mathbf{v}_t = \beta_2\mathbf{v}_{t-1} + (1 - \beta_2)\,\mathbf{g}_t^2
```

```math
\hat{\mathbf{m}}_t = \frac{\mathbf{m}_t}{1 - \beta_1^t}, \qquad \hat{\mathbf{v}}_t = \frac{\mathbf{v}_t}{1 - \beta_2^t}, \qquad \mathbf{w}_t = \mathbf{w}_{t-1} - \alpha\,\frac{\hat{\mathbf{m}}_t}{\sqrt{\hat{\mathbf{v}}_t} + \epsilon}
```

$`\mathbf{m}_0 = \mathbf{v}_0 = \mathbf{0}`$에서 시작하고, $`\beta_1^t`$는 $`\beta_1`$의 $`t`$제곱이다. 논문이 권하는 기본값은 $`\alpha = 0.001`$, $`\beta_1 = 0.9`$, $`\beta_2 = 0.999`$, $`\epsilon = 10^{-8}`$이다 [9].

**편향 보정.** 이동 평균을 0에서 시작하면 초기 추정값이 0 쪽으로 치우친다. 점화식을 펼치면 $`\mathbf{v}_t = (1 - \beta_2)\sum_{i=1}^{t}\beta_2^{t-i}\,\mathbf{g}_i^2`$이고, 기울기 제곱의 기댓값이 일정하면 등비수열의 합에서 다음을 얻는다 [9].

```math
E[\mathbf{v}_t] = E[\mathbf{g}_t^2]\,(1 - \beta_2)\sum_{i=1}^{t}\beta_2^{t-i} = E[\mathbf{g}_t^2]\,(1 - \beta_2^t)
```

따라서 $`1 - \beta_2^t`$로 나누면 치우침이 없어지고, $`\mathbf{m}_t`$도 같은 방식으로 보정한다. 보정하지 않으면 첫 스텝에서 $`\mathbf{m}_1 = 0.1\,\mathbf{g}_1`$, $`\sqrt{\mathbf{v}_1} = \sqrt{0.001}\,|\mathbf{g}_1| \approx 0.0316\,|\mathbf{g}_1|`$이므로 스텝의 크기가 $`0.1/0.0316 \approx 3.16`$배, 즉 $`3.16\alpha`$가 된다. 보정하면 $`\hat{\mathbf{m}}_1 = \mathbf{g}_1`$, $`\hat{\mathbf{v}}_1 = \mathbf{g}_1^2`$이어서, $`\epsilon`$을 무시하면 각 성분이 정확히 $`\alpha`$만큼 움직인다. Kingma와 Ba도 보정이 없으면 초기 스텝이 훨씬 커질 수 있다고 지적한다 [9].

**스텝 크기의 성질.** $`\epsilon`$을 무시하면 스텝 $`\alpha\,\hat{\mathbf{m}}_t/\sqrt{\hat{\mathbf{v}}_t}`$의 각 성분은 크기가 대략 $`\alpha`$ 이하이다 [9]. 또 기울기의 각 성분에 서로 다른 양의 상수를 곱해도 $`\hat{\mathbf{m}}_t`$와 $`\sqrt{\hat{\mathbf{v}}_t}`$가 같은 배수로 바뀌어 비가 변하지 않으므로, 스텝은 기울기의 대각 스케일링에 불변이다 [9]. 그래서 $`\alpha`$는 매개변수 공간에서 한 스텝에 움직일 거리의 상한처럼 정할 수 있다.

### 5.3 AdamW와 분리된 가중치 감쇠

과적합을 줄이려고 목적 함수에 $`\frac{\lambda'}{2}\|\mathbf{w}\|^2`$를 더하는 L2 정칙화와, 매 스텝 가중치를 일정 비율로 줄이는 가중치 감쇠 $`\mathbf{w}_{t+1} = (1 - \lambda)\mathbf{w}_t - \alpha\nabla f_t(\mathbf{w}_t)`$는 SGD에서 $`\lambda' = \lambda/\alpha`$로 두면 같은 반복이 된다 [10]. 그러나 Adam처럼 기울기를 성분별로 나누는 방법에서는 두 방식이 다르다 [10]. L2 정칙화의 기울기 $`\lambda'\mathbf{w}`$도 $`\sqrt{\hat{\mathbf{v}}_t}`$로 나뉘므로, 기울기 이력이 큰 성분일수록 상대적으로 약하게 정칙화되기 때문이다 [10].

**AdamW**는 감쇠를 적응적 스케일링에서 떼어 내어 갱신에 따로 더한다 [10].

```math
\mathbf{w}_t = \mathbf{w}_{t-1} - \eta_t\left(\alpha\,\frac{\hat{\mathbf{m}}_t}{\sqrt{\hat{\mathbf{v}}_t} + \epsilon} + \lambda\,\mathbf{w}_{t-1}\right)
```

여기서 $`\hat{\mathbf{m}}_t`$와 $`\hat{\mathbf{v}}_t`$는 손실의 기울기만으로 계산하고, $`\eta_t`$는 학습률 일정(4.3절)을 담는 배수이다 [10]. Loshchilov와 Hutter는 이렇게 분리하면 가중치 감쇠 계수의 최적값이 학습률의 설정과 분리된다고 보고했다 [10].

### 5.4 곡률이 다른 두 좌표의 계산 예

$`f(x, y) = \frac{1}{2}(x^2 + 10^4 y^2)`$는 Hessian 행렬이 $`\text{diag}(1, 10^4)`$이어서 $`\kappa = 10^4`$이고 고유벡터가 좌표축과 일치한다. 경사 하강법은 안정 상한 $`2 \times 10^{-4}`$ 바로 아래의 $`\alpha = 1.9 \times 10^{-4}`$를 쓰고, Adam은 $`\alpha = 0.01`$과 기본값의 $`\beta_1`$, $`\beta_2`$, $`\epsilon`$을 쓴다.

```python
import numpy as np

lam = np.array([1.0, 1e4])               # f = (x^2 + 1e4 y^2) / 2
grad = lambda w: lam * w

def gd(alpha, steps):
    w = np.array([1.0, 1.0])
    for _ in range(steps):
        w = w - alpha * grad(w)
    return w

def adam(alpha, steps, b1=0.9, b2=0.999, eps=1e-8):
    w = np.array([1.0, 1.0])
    m, v = np.zeros(2), np.zeros(2)
    for t in range(1, steps + 1):
        g = grad(w)
        m = b1 * m + (1 - b1) * g
        v = b2 * v + (1 - b2) * g**2
        m_hat = m / (1 - b1**t)          # bias correction
        v_hat = v / (1 - b2**t)
        w = w - alpha * m_hat / (np.sqrt(v_hat) + eps)
    return w

for steps in (1, 10, 100, 300):
    print(f"{steps:3d}  GD {gd(1.9e-4, steps).round(4)}"
          f"  Adam {adam(0.01, steps).round(4)}")
```

```text
  1  GD [ 0.9998 -0.9   ]  Adam [0.99 0.99]
 10  GD [0.9981 0.3487]  Adam [0.9003 0.9003]
100  GD [0.9812 0.    ]  Adam [0.2244 0.2244]
300  GD [0.9446 0.    ]  Adam [0.0002 0.0002]
```

경사 하강법에서 $`y`$는 한 스텝에 $`1 - 1.9 = -0.9`$배가 되어 진동하며 빠르게 줄지만, $`x`$는 $`1 - 1.9 \times 10^{-4}`$배씩만 줄어 300스텝 뒤에도 0.9446이다($`(1 - 1.9 \times 10^{-4})^{300} \approx e^{-0.057}`$). 1.2절의 조건수 문제이다. Adam에서는 두 좌표가 똑같이 움직인다. 두 성분의 기울기 $`x`$와 $`10^4 y`$는 크기가 $`10^4`$배 다르지만, 5.2절의 대각 스케일링 불변성 때문에 스텝이 같다. 첫 스텝에서 두 좌표가 모두 정확히 $`\alpha = 0.01`$만큼 움직인 것(0.99)은 편향 보정의 결과이다. 반대로 한 스텝에 대략 $`\alpha`$ 이하만 움직이므로 거리 1을 가려면 적어도 100스텝이 필요하며, $`\alpha`$가 너무 작으면 느리다.

> **참고:** Adam은 신경망 학습에서 널리 쓰이지만 항상 더 나은 것은 아니다. 모멘텀을 쓴 SGD보다 빨리 수렴하더라도 더 나쁜 해에 이를 때가 있어 SGD를 선호하는 실무자도 있다 [1].

---

<br>

## 6. quasi-Newton 방법

### 6.1 Newton 방법의 비용

7장 11.3절의 다차원 Newton 방법은 $`H(\mathbf{x}_k)\,\mathbf{p}_k = -\nabla f(\mathbf{x}_k)`$를 풀어 $`\mathbf{x}_{k+1} = \mathbf{x}_k + \mathbf{p}_k`$로 간다. 극소점 근처에서 이차 수렴하지만 세 가지 부담이 있다. 첫째, $`n(n+1)/2`$개의 2계 편도함수가 필요하다. 유한 차분으로 근사하면(21장 7절) 함수 평가가 많아지고, 절단 오차와 반올림 오차의 균형(21장 2.4절) 때문에 정확도에도 한계가 있다. 둘째, 매 반복 $`n \times n`$ 선형계를 풀어야 하며 LU 분해(10장)로 $`O(n^3)`$의 연산이 든다. 셋째, 극소점에서 멀면 $`H`$가 양의 정부호가 아닐 수 있어 Newton 방향이 하강 방향이라는 보장이 없고, 스텝 크기 1이 지나칠 수도 있다.

Rosenbrock 함수 $`f(x, y) = (1 - x)^2 + 100(y - x^2)^2`$는 최소점 $`(1, 1)`$로 가는 길이 휘어진 좁은 골짜기여서 최적화 방법의 시험에 흔히 쓰인다. SciPy의 `rosen`, `rosen_der`, `rosen_hess`는 이 함수와 그 기울기, Hessian 행렬이다. $`(-1.2, 1)`$에서 직선 탐색 없이 Newton 스텝만 쓰면 다음과 같다.

```python
import numpy as np
from scipy.optimize import rosen, rosen_der, rosen_hess

x = np.array([-1.2, 1.0])
for k in range(1, 7):
    p = np.linalg.solve(rosen_hess(x), -rosen_der(x))
    x = x + p                            # pure Newton step
    print(k, x.round(6), f"{rosen(x):.3e}")
```

```text
1 [-1.175281  1.380674] 4.732e+00
2 [ 0.763115 -3.175034] 1.412e+03
3 [0.76343  0.582825] 5.597e-02
4 [0.999995 0.944027] 3.132e-01
5 [0.999996 0.999991] 1.853e-11
6 [1. 1.] 3.433e-20
```

둘째 반복에서 함수값이 4.7에서 1,412로 크게 커진다. 그 뒤 골짜기로 돌아와 극소점 근처에 들어서면 이차 수렴이 나타나 6번째 반복에서 $`f = 3.4 \times 10^{-20}`$에 이른다. 직선 탐색이나 신뢰 영역(7절)은 둘째 반복 같은 큰 증가를 막아 준다. quasi-Newton 방법은 Hessian 행렬을 계산하지 않고 매 반복의 기울기 변화로 그 근사를 갱신한다. 대개 역행렬을 직접 근사하므로 선형계도 풀지 않는다.

### 6.2 할선 조건

6장 6.1절의 할선법은 Newton-Raphson법의 도함수 $`f'(x_i)`$를 두 점의 차분 몫으로 바꾸었다. 최소화에서는 $`f'`$의 근을 찾으므로 $`f''`$를 $`f'`$의 차분 몫으로 바꾼다. 이 생각을 $`n`$차원으로 옮기면 두 반복 사이의 이동과 기울기 변화로 정의한 다음 두 벡터가 기본이 된다.

```math
\mathbf{s}_k = \mathbf{x}_{k+1} - \mathbf{x}_k, \qquad \mathbf{y}_k = \nabla f(\mathbf{x}_{k+1}) - \nabla f(\mathbf{x}_k)
```

Taylor 전개에서 $`\mathbf{y}_k \approx H(\mathbf{x}_k)\,\mathbf{s}_k`$이고, 이차 함수에서는 정확히 $`\mathbf{y}_k = A\mathbf{s}_k`$이다.

> **용어 정의:** **할선 조건(secant condition).** 새 Hessian 근사 $`B_{k+1}`$가 $`B_{k+1}\mathbf{s}_k = \mathbf{y}_k`$를 만족하는 것이다. 역행렬의 근사 $`H_{k+1} = B_{k+1}^{-1}`$로 쓰면 $`H_{k+1}\mathbf{y}_k = \mathbf{s}_k`$이며, 할선 방정식(secant equation)이라고도 한다.

1차원에서 할선 조건은 $`B_{k+1} = (f'(x_{k+1}) - f'(x_k))/(x_{k+1} - x_k)`$로 근사를 하나로 정하며, $`f'`$에 대한 6장 6.1절의 할선법과 같다. 다차원의 할선 조건은 1차원 할선 조건의 자연스러운 일반화이지만, $`n > 1`$이면 $`n^2`$개의 원소에 대한 $`n`$개의 식이어서 행렬이 하나로 정해지지 않는다 [11]. 그래서 이전 근사에서 가능한 한 적게 바꾸는 갱신을 고른다. 12장 9절의 연립 비선형 방정식에서 Jacobian 행렬에 같은 할선 조건을 두는 Broyden 방법이 이런 갱신의 예로, 할선 조건을 만족하는 행렬 가운데 이전 근사와 Frobenius 노름으로 가장 가까운 것을 고르며 좋은 시작점에서 도함수 없이 초선형 수렴한다 [11].

### 6.3 BFGS 갱신과 그 성질

가장 널리 쓰이는 quasi-Newton 방법인 **BFGS 방법(BFGS method)** 은 Broyden, Fletcher, Goldfarb, Shanno의 이름을 딴 것으로, 역Hessian의 근사 $`H_k`$를 다음과 같이 갱신한다 [6].

```math
H_{k+1} = \left(I - \rho_k\,\mathbf{s}_k\mathbf{y}_k^T\right) H_k \left(I - \rho_k\,\mathbf{y}_k\mathbf{s}_k^T\right) + \rho_k\,\mathbf{s}_k\mathbf{s}_k^T, \qquad \rho_k = \frac{1}{\mathbf{y}_k^T\mathbf{s}_k}
```

탐색 방향은 $`\mathbf{d}_k = -H_k\nabla f(\mathbf{x}_k)`$이고, 직선 탐색으로 정한 스텝 크기 $`t_k`$로 $`\mathbf{x}_{k+1} = \mathbf{x}_k + t_k\mathbf{d}_k`$이다. 첫 근사로는 대개 $`H_0 = I`$를 쓴다. 갱신식에서 다음 성질이 나온다.

1. **대칭성.** $`V = I - \rho_k\mathbf{y}_k\mathbf{s}_k^T`$로 두면 $`H_{k+1} = V^T H_k V + \rho_k\mathbf{s}_k\mathbf{s}_k^T`$이므로, $`H_k`$가 대칭이면 $`H_{k+1}`$도 대칭이다.
2. **할선 조건.** $`V\mathbf{y}_k = \mathbf{y}_k - \rho_k\mathbf{y}_k(\mathbf{s}_k^T\mathbf{y}_k) = \mathbf{0}`$이므로 $`H_{k+1}\mathbf{y}_k = \rho_k\mathbf{s}_k(\mathbf{s}_k^T\mathbf{y}_k) = \mathbf{s}_k`$이다.
3. **양의 정부호.** $`H_k`$가 양의 정부호이고 $`\mathbf{y}_k^T\mathbf{s}_k > 0`$이면 $`H_{k+1}`$도 양의 정부호이다. $`\mathbf{z} \ne \mathbf{0}`$에 대해 $`\mathbf{z}^T H_{k+1}\mathbf{z} = (V\mathbf{z})^T H_k (V\mathbf{z}) + \rho_k(\mathbf{s}_k^T\mathbf{z})^2`$의 두 항은 모두 0 이상이다. 둘 다 0이면 $`\mathbf{s}_k^T\mathbf{z} = 0`$이고, 그러면 $`V\mathbf{z} = \mathbf{z} - \rho_k\mathbf{y}_k(\mathbf{s}_k^T\mathbf{z}) = \mathbf{z} \ne \mathbf{0}`$이어서 첫 항이 양수이므로 모순이다.
4. **비용.** 갱신은 행렬과 벡터의 곱과 외적으로 $`O(n^2)`$이고 선형계를 풀지 않는다. Newton 방법은 매 반복 $`O(n^3)`$이다.

$`H_k`$가 양의 정부호이면 $`\nabla f^T\mathbf{d}_k = -\nabla f^T H_k\nabla f < 0`$이므로 BFGS 방향은 하강 방향이다. 2.3절의 곡률 조건을 만족하는 직선 탐색을 쓰면 $`\mathbf{y}_k^T\mathbf{s}_k > 0`$이 보장되고, Armijo 조건만 쓰는 구현은 $`\mathbf{y}_k^T\mathbf{s}_k`$가 충분히 크지 않을 때 갱신을 건너뛴다.

> **핵심:** BFGS 갱신은 할선 조건 $`H_{k+1}\mathbf{y}_k = \mathbf{s}_k`$를 만족하고 $`\mathbf{y}_k^T\mathbf{s}_k > 0`$이면 대칭 양의 정부호를 유지한다. 1계 도함수만 쓰고 선형계를 풀지 않으면서도 극소점 근처에서 초선형 수렴한다 [6].

### 6.4 Rosenbrock 함수의 계산 예

같은 역추적 직선 탐색($`c_1 = 10^{-4}`$, $`\beta = 0.5`$)에 방향만 바꾸어 최급 하강 방향과 BFGS 방향을 비교한다. 코드는 $`\mathbf{y}^T\mathbf{s}`$가 충분히 크지 않으면 갱신을 건너뛴다.

```python
import numpy as np

def f(v):
    x, y = v
    return (1 - x)**2 + 100 * (y - x**2)**2

def grad(v):
    x, y = v
    return np.array([-2 * (1 - x) - 400 * x * (y - x**2),
                     200 * (y - x**2)])

def descent(x, quasi=True, tol=1e-6, kmax=50000):
    n = len(x)
    Hinv = np.eye(n)
    g = grad(x)
    err = []
    for k in range(1, kmax + 1):
        d = -Hinv @ g if quasi else -g
        t, fx = 1.0, f(x)
        while f(x + t * d) > fx + 1e-4 * t * (g @ d):
            t *= 0.5                     # backtracking (Armijo)
        s = t * d
        g_new = grad(x + s)
        y = g_new - g
        if quasi and y @ s > 1e-12:      # skip if curvature fails
            rho = 1.0 / (y @ s)
            V = np.eye(n) - rho * np.outer(s, y)
            Hinv = V @ Hinv @ V.T + rho * np.outer(s, s)
        x, g = x + s, g_new
        err.append(np.linalg.norm(x - 1.0))
        if np.linalg.norm(g) < tol:
            return x, k, Hinv, err

x0 = np.array([-1.2, 1.0])
x, k, _, _ = descent(x0, quasi=False)
print("gradient descent:", k, "iterations", x.round(6))
x, k, Hinv, err = descent(x0)
print("BFGS:", k, "iterations", x.round(6))
print("last errors:", " ".join(f"{e:.1e}" for e in err[-5:]))
H_true = np.array([[802.0, -400.0], [-400.0, 200.0]])
ratio = Hinv / np.linalg.inv(H_true)
print("Hinv / true inverse Hessian:", ratio.round(3).ravel())
lam = np.linalg.eigvalsh(H_true)
print(f"eigenvalues: {lam[0]:.4f} {lam[1]:.1f}")
```

```text
gradient descent: 13756 iterations [0.999999 0.999998]
BFGS: 34 iterations [1. 1.]
last errors: 5.1e-03 1.6e-03 2.5e-05 7.9e-07 1.1e-08
Hinv / true inverse Hessian: [0.99  0.989 0.989 0.989]
eigenvalues: 0.3994 1001.6
```

기울기의 크기가 $`10^{-6}`$보다 작아질 때까지 최급 하강 방향은 13,756번 반복하고 BFGS는 34번 반복한다. 최소점의 Hessian 행렬은 고유값이 0.3994와 1001.6이어서 $`\kappa \approx 2508`$이며, 1.2절에 따라 최급 하강 방향이 느린 이유이다. BFGS의 마지막 다섯 반복에서 오차가 한 반복에 줄어드는 비율은 처음 0.3 정도에서 0.01\~0.03으로 작아지며, 비율이 일정한 선형 수렴보다 빠른 초선형 수렴을 보인다. 끝에서 $`H_k`$의 각 원소는 최소점의 참 역Hessian의 원소와 약 1% 차이로 가깝다. 할선 조건이 매 반복 최근 이동 방향의 곡률을 맞춰 온 결과이다.

### 6.5 L-BFGS와 두 루프 재귀

BFGS의 $`H_k`$는 Hessian 행렬이 희소해도 밀집 행렬이 되므로 $`n^2`$개의 원소를 저장해야 한다 [6]. $`n = 10^6`$이면 원소가 $`10^{12}`$개로, 8바이트 배정밀도로 8 TB이다. **L-BFGS(limited-memory BFGS)** 는 행렬을 만들지 않고 최근 $`m`$개의 쌍 $`(\mathbf{s}_i, \mathbf{y}_i)`$만 저장해 곱 $`H_k\nabla f(\mathbf{x}_k)`$를 직접 계산한다 [6]. 반복 하나의 비용은 $`O(n)`$이고 곱 하나에 약 $`4mn`$번의 연산이 들며, $`m = 5`$ 정도가 흔하다 [6]. 수렴 속도는 선형으로만 증명되어 있지만 실제 성능은 경사 하강법보다 훨씬 좋다 [6].

곱은 **두 루프 재귀(two-loop recursion)** 로 계산한다 [6]. $`H_0 = \gamma I`$에서 시작해 저장된 쌍으로 BFGS 갱신을 차례로 한 행렬을 $`H`$로 나타낸다. 첫 루프는 $`\mathbf{q} = \mathbf{g}`$에서 시작해 최근 쌍부터 거꾸로 $`a_i = \rho_i\mathbf{s}_i^T\mathbf{q}`$, $`\mathbf{q} \leftarrow \mathbf{q} - a_i\mathbf{y}_i`$를 계산한다. 둘째 루프는 $`\mathbf{z} = \gamma\mathbf{q}`$에서 시작해 오래된 쌍부터 $`b_i = \rho_i\mathbf{y}_i^T\mathbf{z}`$, $`\mathbf{z} \leftarrow \mathbf{z} + \mathbf{s}_i(a_i - b_i)`$를 계산하며, 결과 $`\mathbf{z}`$가 $`H\mathbf{g}`$이다. 각 루프는 길이 $`n`$인 벡터의 내적과 덧셈을 $`m`$번씩 하므로 $`O(mn)`$이다. 아래 코드는 두 루프 재귀의 결과를 같은 쌍으로 행렬을 직접 갱신한 BFGS의 결과와 비교한다. 초기 배율 $`\gamma = \mathbf{s}^T\mathbf{y}/\mathbf{y}^T\mathbf{y}`$(가장 최근 쌍)는 이 예에서 고른 값이다.

```python
import numpy as np

def two_loop(g, S, Y):
    """Return H g from the stored pairs (oldest first)."""
    q = g.copy()
    rho = [1.0 / (y @ s) for s, y in zip(S, Y)]
    alpha = []
    for s, y, r in reversed(list(zip(S, Y, rho))):
        a = r * (s @ q)
        q -= a * y
        alpha.append(a)
    gamma = (S[-1] @ Y[-1]) / (Y[-1] @ Y[-1])
    z = gamma * q                        # H0 = gamma I
    for (s, y, r), a in zip(zip(S, Y, rho), reversed(alpha)):
        b = r * (y @ z)
        z += s * (a - b)
    return z

rng = np.random.default_rng(0)
n, m = 50, 5
Q = rng.standard_normal((n, n))
A = Q @ Q.T + n * np.eye(n)              # SPD "Hessian"
S = [rng.standard_normal(n) for _ in range(m)]
Y = [A @ s for s in S]                   # y = A s
g = rng.standard_normal(n)

gamma = (S[-1] @ Y[-1]) / (Y[-1] @ Y[-1])
H = gamma * np.eye(n)                    # explicit BFGS updates
for s, y in zip(S, Y):
    r = 1.0 / (y @ s)
    V = np.eye(n) - r * np.outer(s, y)
    H = V @ H @ V.T + r * np.outer(s, s)

z = two_loop(g, S, Y)
print("difference:", np.linalg.norm(z - H @ g))
print("secant check:", np.linalg.norm(H @ Y[-1] - S[-1]))
```

```text
difference: 2.6840519142612484e-17
secant check: 1.4851826706862361e-15
```

두 결과의 차이가 $`2.7 \times 10^{-17}`$로 반올림 오차 수준이므로, 두 루프 재귀는 $`n \times n`$ 행렬 없이 같은 곱을 계산한다. 둘째 줄은 갱신한 행렬이 가장 최근 쌍의 할선 조건 $`H\mathbf{y}_m = \mathbf{s}_m`$을 만족함을 확인한다. SciPy의 `minimize(method='L-BFGS-B')`에서 저장하는 쌍의 개수 $`m`$은 `maxcor` 옵션이며, 문서는 이를 제한 메모리 행렬을 정의하는 가변 계량 보정(variable metric correction)의 최대 개수라고 설명한다 [12]. 이름의 B는 변수의 경계(bound) 제약을 다룬다는 뜻이다 [13].

### 6.6 SciPy의 BFGS와 L-BFGS-B

`scipy.optimize.minimize`는 `method`를 주지 않으면 제약과 경계가 있는지에 따라 BFGS, L-BFGS-B, SLSQP 가운데 하나를 쓰고, `jac`를 주지 않으면 기울기를 2점 유한 차분으로 근사한다 [13]. 결과 객체 `OptimizeResult`의 `nit`는 반복 횟수이고, `nfev`, `njev`, `nhev`는 목적 함수, Jacobian(기울기), Hessian 행렬의 평가 횟수이다 [14]. 7장 12.2절은 2차원 이차 함수에서 BFGS와 Nelder-Mead 방법을 비교했다. 여기서는 SciPy의 `rosen`이 정의하는 10차원 Rosenbrock 함수 $`f(\mathbf{x}) = \sum_{i=1}^{9}\left[100(x_{i+1} - x_i^2)^2 + (1 - x_i)^2\right]`$로 비교한다.

```python
import numpy as np
from scipy.optimize import minimize, rosen, rosen_der

x0 = np.full(10, -1.0)
x0[::2] = -1.2                           # (-1.2, -1, -1.2, ...)
cases = [("BFGS", rosen_der), ("BFGS", None),
         ("L-BFGS-B", rosen_der), ("Nelder-Mead", None)]
for method, jac in cases:
    r = minimize(rosen, x0, method=method, jac=jac,
                 options={"maxiter": 20000})
    print(f"{method:11s} jac={jac is not None!s:5s} "
          f"nit={r.nit:5d} nfev={r.nfev:5d} "
          f"njev={r.get('njev', 0):4d} f={r.fun:.1e}")
```

```text
BFGS        jac=True  nit=   96 nfev=  110 njev= 110 f=3.5e-14
BFGS        jac=False nit=   95 nfev= 1210 njev= 110 f=6.2e-11
L-BFGS-B    jac=True  nit=   69 nfev=   83 njev=  83 f=5.2e-11
Nelder-Mead jac=False nit= 3688 nfev= 5096 njev=   0 f=5.7e-09
```

기울기를 준 BFGS는 96번의 반복에 함수 평가가 110번이다. 반복보다 평가가 많은 것은 일부 반복에서 직선 탐색이 스텝을 두 번 이상 시험했기 때문이다. `jac`를 주지 않으면 반복 횟수는 95번으로 거의 같지만 `nfev`가 1,210번으로 11배가 된다. 기울기 한 번(`njev` 110번)마다 성분별 차분에 함수 평가가 10번 더 들기 때문이다($`110 \times 11 = 1210`$). 최종 $`f`$도 $`3.5 \times 10^{-14}`$에서 $`6.2 \times 10^{-11}`$로 나빠지는데, 유한 차분 기울기의 오차(21장 2.4절) 때문이다. 차원이 $`n`$이면 기울기 한 번에 함수 평가가 $`n`$번 더 들므로, 차원이 큰 문제에서는 기울기를 해석적으로 구하거나 21장 9절의 자동 미분으로 구해 `jac`로 넘긴다. L-BFGS-B는 69번의 반복과 83번의 평가로 이 예에서는 BFGS보다 적었다. Nelder-Mead 방법은 기울기를 쓰지 않으므로 3,688번의 반복과 5,096번의 평가가 필요했으며, 7장 12.2절의 2차원 예(95번 대 6번)보다 차이가 훨씬 벌어졌다. 15장 6.2절에서 L-BFGS-B가 Antoine 방정식의 적합을 일찍 멈춘 것도 이 판정과 관련이 있다. L-BFGS-B는 사영된 기울기의 가장 큰 성분이 `gtol` 이하가 되면 멈추므로 [12], 매개변수의 크기가 크게 다르거나 골짜기가 좁고 길면 기울기가 작은 곳에서 너무 일찍 멈출 수 있다.

---

<br>

## 7. 신뢰 영역 방법

### 7.1 신뢰 영역 부분 문제

직선 탐색 방법은 방향을 먼저 정하고 거리를 고른다. **신뢰 영역 방법(trust region method)** 은 거꾸로, 이차 모델을 믿을 수 있는 반경 $`\Delta`$를 먼저 정하고 그 안에서 모델을 최소화하는 스텝을 고른다 [15].

```math
\min_{\mathbf{p}}\ m(\mathbf{p}) = \mathbf{g}^T\mathbf{p} + \frac{1}{2}\mathbf{p}^T B\,\mathbf{p}, \qquad \text{조건: } \|\mathbf{p}\| \le \Delta
```

$`\mathbf{g}`$는 현재 점의 기울기, $`B`$는 Hessian 행렬이나 그 근사이며, 상수항 $`f(\mathbf{x}_k)`$는 최소점에 영향을 주지 않으므로 뺐다 [15]. $`B`$가 양의 정부호이고 Newton 스텝 $`-B^{-1}\mathbf{g}`$가 영역 안에 있으면 그것이 해이다. 그렇지 않으면 해는 $`\mathbf{p} = -(B + \lambda I)^{-1}\mathbf{g}`$ 꼴이고, $`\lambda > 0`$은 $`\|\mathbf{p}\| = \Delta`$이고 $`B + \lambda I`$가 양의 준정부호가 되도록 정한다 [15]. $`\lambda I`$를 더하면 $`B`$의 고유값이 모두 $`\lambda`$만큼 커지므로, $`B`$가 양의 정부호가 아닌 곳에서도 스텝이 잘 정의된다. 부분 문제를 정확히 푸는 방법 외에 dogleg 방법이나 공액 기울기법을 쓰는 Steihaug 방법 같은 근사 해법이 있다 [15].

### 7.2 반경의 조절

스텝을 받아들일지와 다음 반경은 실제 감소량과 모델이 예측한 감소량의 비로 정한다 [15].

```math
r_k = \frac{f(\mathbf{x}_k) - f(\mathbf{x}_k + \mathbf{p}_k)}{m(\mathbf{0}) - m(\mathbf{p}_k)}
```

$`r_k`$가 1에 가까우면 모델이 잘 맞은 것이다. 스텝은 $`r_k`$가 상수 $`\eta \in [0, 1/4)`$보다 크면 받아들이고, 그렇지 않으면 $`\mathbf{x}_k`$에 머문다 [15]. 반경은 Nocedal과 Wright의 전략에 따라 다음과 같이 바꾼다 [15].

| 조건 | 다음 반경 |
|:-----|:-----|
| $`r_k < 1/4`$ | $`\Delta_{k+1} = \Delta_k/4`$ |
| $`r_k > 3/4`$이고 $`\Vert\mathbf{p}_k\Vert = \Delta_k`$ | $`\Delta_{k+1} = \min(2\Delta_k, \Delta_{\max})`$ |
| 그 밖의 경우 | $`\Delta_{k+1} = \Delta_k`$ |

*표 2. 이득 비에 따른 신뢰 영역 반경의 조절*

이 방식은 23장 1.2절과 3.3절의 적응적 스텝 크기 제어와 같은 발상이다. 그곳에서는 두 근사의 차이로 국소 오차를 추정해 스텝 크기를 줄이거나 늘렸고, 여기서는 모델의 예측이 맞은 정도로 반경을 줄이거나 늘린다. SciPy의 `minimize`는 `trust-ncg`, `trust-krylov`, `trust-exact` 같은 신뢰 영역 방법을 제공한다 [13]. 이런 방법은 반복 하나에 부분 문제를 푸는 비용이 들므로, 반복 횟수만으로 다른 방법과 비교할 수 없다.

### 7.3 Levenberg-Marquardt 방법과의 관계

15장 6.3절의 Levenberg-Marquardt 방법은 Gauss-Newton 방법의 정규 방정식에 $`\mu I`$를 더한 $`(Z^TZ + \mu I)\,\Delta\mathbf{a} = Z^T\mathbf{d}`$를 풀었다. 이 스텝은 잔차의 선형 근사에 벌점을 더한 $`\|\mathbf{d} - Z\Delta\mathbf{a}\|^2 + \mu\|\Delta\mathbf{a}\|^2`$의 최소점이다. 같은 선형 근사를 $`\|\Delta\mathbf{a}\| \le \Delta`$에서 최소화하는 신뢰 영역 부분 문제와 정류 조건이 같고, 그때의 라그랑주 승수가 감쇠 계수 $`\mu`$의 역할을 한다 [15]. $`\mu`$가 클수록 신뢰 반경이 작은 것에 해당하므로, Levenberg-Marquardt 방법은 Gauss-Newton 모델을 쓰고 반경을 감쇠 계수로 간접 조절하는 신뢰 영역 방법이다 [15].

두 극한에서 이 관계가 드러난다. $`\mu \to 0`$이면 Gauss-Newton 스텝이 된다. $`\mu`$가 크면 $`\Delta\mathbf{a} \approx Z^T\mathbf{d}/\mu`$이고, 오차 제곱합의 기울기가 $`-2Z^T\mathbf{d}`$이므로 이것은 음의 기울기 방향으로 짧게 가는 최급 하강 스텝이다. 15장 6.3절에서 Levenberg-Marquardt 방법이 Gauss-Newton 방법과 최급 하강법 사이를 오간다고 한 것이 이 뜻이다. 15장 6.6절의 `least_squares`가 기본으로 쓰는 `'trf'`도 이름 그대로 신뢰 영역(trust region) 방법이다.

### 7.4 방법의 비교

| 방법 | 쓰는 정보 | 반복 하나의 비용 | 수렴과 특징 |
|:-----|:-----|:-----|:-----|
| 경사 하강법 | 기울기 | 기울기 계산과 $`O(n)`$ | 선형, 반복 횟수가 $`\kappa`$에 비례 (1.2절) |
| heavy ball, NAG | 기울기 | 기울기 계산과 $`O(n)`$ | 이차 함수에서 반복 횟수가 $`\sqrt{\kappa}`$에 비례 (3.2절) |
| SGD | 미니 배치 기울기 | 미니 배치 기울기 계산과 $`O(n)`$ | 학습률을 줄여 가면 $`O(1/k)`$ (4.3절) |
| Adam | 미니 배치 기울기 | 미니 배치 기울기 계산과 $`O(n)`$ | 스텝이 기울기의 대각 스케일링에 불변 (5.2절) |
| Newton | 기울기, Hessian 행렬 | Hessian 행렬 계산과 $`O(n^3)`$ | 극소점 근처에서 이차 수렴 (7장 11절) |
| BFGS | 기울기 | 기울기 계산과 $`O(n^2)`$ | 극소점 근처에서 초선형 수렴 (6.3절) |
| L-BFGS | 기울기 | 기울기 계산과 $`O(mn)`$ | 선형으로 증명, 실제로는 경사 하강법보다 빠름 (6.5절) |
| 신뢰 영역 | 기울기, Hessian 행렬이나 근사 | 부분 문제의 풀이 | 모델이 맞지 않으면 반경을 줄여 진행 (7.2절) |

*표 3. 이 장에서 다룬 최적화 방법의 비교*

데이터가 크고 기울기에 잡음이 있는 신경망 학습에서는 SGD, 모멘텀, Adam 계열이 쓰인다. 기울기를 정확히 계산할 수 있으면 BFGS 행렬을 저장할 수 있는 크기의 문제에는 BFGS를, 그보다 큰 문제에는 L-BFGS를 쓴다. 잔차 제곱합을 최소화하는 문제에는 그 구조를 쓰는 15장의 Gauss-Newton 방법과 Levenberg-Marquardt 방법이 유리하다.

---

<br>

## 개념 적용

**T/F 점검:**

| 문장 | 판단과 근거 |
|:-----|:-----|
| 고정 스텝 경사 하강법은 스텝 크기가 클수록 빨리 수렴한다. | **F.** $`\alpha \ge 2/\lambda_{\max}`$이면 스펙트럼 반경이 1 이상이 되어 발산한다. 1.4절의 예에서 $`\alpha = 0.22`$는 발산하고, 상한 바로 아래의 $`\alpha = 0.21`$도 최적값 0.2보다 두 배 이상 느리다. |
| Armijo 조건만으로는 지나치게 짧은 스텝을 막을 수 없다. | **T.** 하강 방향에서는 충분히 작은 모든 $`t`$가 Armijo 조건을 만족한다(2.2절). 역추적은 $`t = 1`$에서 줄여 가는 방식으로, 그 밖의 탐색은 곡률 조건으로 이를 막는다(2.3절). |
| 최적 매개변수의 heavy ball 방법은 이차 함수의 오차를 매 반복 줄인다. | **F.** 고유값의 양 끝에서 특성 방정식이 중근을 가져 오차가 $`(C + Dk)\,r^k`$ 꼴이 되므로 처음 몇 반복 동안 커질 수 있다(3.2절, 그림 2). |
| 미니 배치 기울기는 불편 추정량이므로 상수 학습률의 SGD도 최소점으로 수렴한다. | **F.** 불편이어도 분산이 있어 상수 학습률에서는 최적값 근처의 영역까지만 간다(4.3절). 그림 3의 상수 학습률 SGD는 $`10^{-3}`$과 $`10^{-1}`$ 사이에서 오르내린다. |
| Adam의 첫 스텝에서 각 성분은 기울기의 크기와 관계없이 약 $`\alpha`$만큼 움직인다. | **T.** 편향 보정 뒤 $`\hat{\mathbf{m}}_1 = \mathbf{g}_1`$, $`\hat{\mathbf{v}}_1 = \mathbf{g}_1^2`$이어서 스텝이 $`\alpha\,\mathbf{g}_1/(\vert\mathbf{g}_1\vert + \epsilon)`$이다(5.2절, 5.4절). |
| $`\mathbf{y}_k^T\mathbf{s}_k < 0`$이어도 BFGS 갱신은 양의 정부호를 유지한다. | **F.** $`\mathbf{z} = \mathbf{y}_k`$로 두면 $`V\mathbf{y}_k = \mathbf{0}`$이므로 $`\mathbf{z}^T H_{k+1}\mathbf{z} = \rho_k(\mathbf{s}_k^T\mathbf{y}_k)^2 = \mathbf{y}_k^T\mathbf{s}_k < 0`$이다. 그래서 곡률 조건을 쓰거나 갱신을 건너뛴다(2.3절, 6.3절). |
| `jac`를 주지 않으면 BFGS의 반복 횟수가 크게 늘어난다. | **F.** 10차원 Rosenbrock 함수에서 반복 횟수는 96번과 95번으로 거의 같고, 유한 차분 때문에 함수 평가가 110번에서 1,210번으로 늘어난다(6.6절). |

---

<br>

## 요약

| 개념 | 핵심 요약 |
|:-----|:-----|
| 고정 스텝 경사 하강법 | 이차 함수에서 $`\mathbf{e}_{k+1} = (I - \alpha A)\mathbf{e}_k`$이며 $`0 < \alpha < 2/\lambda_{\max}`$에서 수렴한다. 최적 스텝 $`2/(\lambda_{\min} + \lambda_{\max})`$에서 수렴률은 $`(\kappa - 1)/(\kappa + 1)`$이고 반복 횟수는 $`\kappa`$에 비례한다. |
| 기울기 흐름 | 경사 하강법은 $`d\mathbf{x}/dt = -\nabla f`$의 전진 Euler 방법이고, 학습률의 상한은 전진 Euler 방법의 안정 조건과 같다. 조건수가 큰 문제는 강성 ODE와 같은 구조이다. |
| Armijo 조건 | $`f(\mathbf{x} + t\mathbf{d}) \le f(\mathbf{x}) + c_1 t\nabla f^T\mathbf{d}`$로, 1차 근사가 예측한 감소의 일부를 요구한다. 충분히 작은 $`t`$에서 항상 성립한다. |
| 역추적 직선 탐색 | $`t = 1`$에서 시작해 Armijo 조건이 성립할 때까지 $`\beta`$배씩 줄인다. 적은 함수 평가로 지나치게 짧지 않은 스텝을 얻는다. |
| 곡률 조건과 Wolfe 조건 | $`\nabla f(\mathbf{x} + t\mathbf{d})^T\mathbf{d} \ge c_2\nabla f(\mathbf{x})^T\mathbf{d}`$로 짧은 스텝을 막고 $`\mathbf{y}^T\mathbf{s} > 0`$을 보장한다. Armijo 조건과 함께 Wolfe 조건이라 한다. |
| heavy ball 방법 | 기울기 스텝에 직전 스텝의 $`\mu`$배를 더한다. 이차 함수에서 최적 매개변수의 수렴률은 $`(\sqrt{\kappa} - 1)/(\sqrt{\kappa} + 1)`$이어서 반복 횟수가 $`\sqrt{\kappa}`$에 비례한다. |
| Nesterov 가속 경사법 | 직전 스텝만큼 먼저 이동한 점에서 기울기를 계산한다. 매끄러운 볼록 함수에서 $`O(1/k^2)`$이고, 확률적 기울기에서는 점근적 이점이 사라진다. |
| 미니 배치 SGD | 무작위 부분 집합의 평균 기울기는 불편 추정량이고 분산은 배치 크기에 반비례한다. 상수 학습률은 최적값 근처의 영역까지만 가므로 학습률을 줄여 간다. |
| Robbins-Monro 조건 | $`\sum\alpha_k = \infty`$이고 $`\sum\alpha_k^2 < \infty`$이다. $`\alpha_k = \beta/(\gamma + k)`$가 대표적인 예이다. |
| AdaGrad와 RMSProp | 성분별로 기울기 제곱의 합이나 이동 평균의 제곱근으로 나눈다. AdaGrad의 학습률은 0으로 줄 수 있고, RMSProp은 오래된 기울기의 영향을 줄인다. |
| Adam | 1차와 2차 모멘트의 이동 평균을 쓰고 $`1 - \beta^t`$로 편향을 보정한다. 스텝은 기울기의 대각 스케일링에 불변이고 크기가 대략 $`\alpha`$ 이하이다. |
| AdamW | 가중치 감쇠를 적응적 스케일링에서 분리해 갱신에 따로 더한다. Adam에서는 L2 정칙화와 가중치 감쇠가 같지 않기 때문이다. |
| 할선 조건 | $`B_{k+1}\mathbf{s}_k = \mathbf{y}_k`$ 또는 $`H_{k+1}\mathbf{y}_k = \mathbf{s}_k`$이다. 1차원 할선법의 다차원 일반화이며 $`n > 1`$에서는 행렬을 하나로 정하지 않는다. |
| BFGS 갱신 | $`H_{k+1} = (I - \rho\mathbf{s}\mathbf{y}^T)H_k(I - \rho\mathbf{y}\mathbf{s}^T) + \rho\mathbf{s}\mathbf{s}^T`$이다. 대칭이고 할선 조건을 만족하며 $`\mathbf{y}^T\mathbf{s} > 0`$이면 양의 정부호를 유지하고, 극소점 근처에서 초선형 수렴한다. |
| L-BFGS | 최근 $`m`$개의 쌍만 저장해 두 루프 재귀로 $`H\mathbf{g}`$를 $`O(mn)`$에 계산한다. SciPy의 L-BFGS-B에서는 `maxcor`가 $`m`$이다. |
| SciPy 결과의 해석 | `nit`는 반복 횟수, `nfev`와 `njev`는 함수와 기울기의 평가 횟수이다. `jac`가 없으면 기울기 한 번에 함수 평가가 $`n`$번 더 든다. |
| 신뢰 영역 방법 | 반경 안에서 이차 모델을 최소화하고, 실제 감소와 예측 감소의 비로 스텝의 수락과 반경을 정한다. Levenberg-Marquardt 방법은 반경을 감쇠 계수로 조절하는 신뢰 영역 방법이다. |

---

<br>

## 점검 문제

1. **고정 스텝의 범위와 최적값:** $`f(\mathbf{x}) = \frac{1}{2}\mathbf{x}^T A\mathbf{x}`$, $`A = \text{diag}(2, 18)`$에 고정 스텝 경사 하강법을 쓴다. 수렴하는 $`\alpha`$의 범위, 최적 고정 스텝, 그때의 수렴률을 구하고, 오차를 $`10^{-6}`$배로 줄이는 데 필요한 반복 횟수를 어림하라.

   <details>
   <summary>정답</summary>

   고유값이 2와 18이므로 $`0 < \alpha < 2/18 \approx 0.111`$에서 수렴한다. 최적 고정 스텝은 $`\alpha^* = 2/(2 + 18) = 0.1`$이고, 이때 $`|1 - 0.1 \cdot 2| = |1 - 0.1 \cdot 18| = 0.8`$이므로 수렴률은 $`0.8 = (9 - 1)/(9 + 1)`$이다($`\kappa = 9`$). 필요한 반복 횟수는 $`k \ge \ln 10^6/(-\ln 0.8) = 13.82/0.2231 \approx 61.9`$에서 62번이다.

   </details>

2. **역추적 직선 탐색:** $`f(x) = x^2`$의 $`x = 1`$에서 최급 하강 방향 $`d = -f'(1) = -2`$로 역추적 직선 탐색($`c_1 = 10^{-4}`$, $`\beta = 0.5`$)을 한다. 각 시도의 $`f(x + td)`$와 Armijo 조건의 오른쪽 값을 계산하고 받아들이는 $`t`$를 구하라.

   <details>
   <summary>정답</summary>

   $`f(1) = 1`$이고 $`f'(1)\,d = 2 \cdot (-2) = -4`$이다. $`t = 1`$이면 $`x + td = -1`$, $`f = 1`$이고 오른쪽 값은 $`1 + 10^{-4} \cdot 1 \cdot (-4) = 0.9996`$이므로 $`1 > 0.9996`$이어서 거절한다. 함수값이 줄지 않고 최소점 반대편의 같은 높이로 건너뛴 것이다. $`t = 0.5`$이면 $`x + td = 0`$, $`f = 0`$이고 오른쪽 값은 $`1 - 0.0002 = 0.9998`$이므로 받아들인다. 결과 $`x = 0`$은 정확한 최소점이다.

   </details>

3. **곡률 조건과 BFGS:** 곡률 조건을 만족하는 스텝에서는 $`\mathbf{y}^T\mathbf{s} > 0`$임을 보이고, 이 부등식이 BFGS 갱신에 필요한 이유를 설명하라.

   <details>
   <summary>정답</summary>

   $`\mathbf{s} = t\mathbf{d}`$이므로 $`\mathbf{y}^T\mathbf{s} = t(\nabla f(\mathbf{x} + t\mathbf{d})^T\mathbf{d} - \nabla f(\mathbf{x})^T\mathbf{d})`$이다. 곡률 조건에서 괄호 안은 $`(c_2 - 1)\nabla f(\mathbf{x})^T\mathbf{d}`$ 이상이고, $`c_2 < 1`$이며 하강 방향에서 $`\nabla f(\mathbf{x})^T\mathbf{d} < 0`$이므로 양수이다. BFGS 갱신은 $`\rho = 1/(\mathbf{y}^T\mathbf{s})`$로 나누고, $`\mathbf{y}^T\mathbf{s} > 0`$일 때 $`\mathbf{z}^T H_{k+1}\mathbf{z} = (V\mathbf{z})^T H_k (V\mathbf{z}) + \rho(\mathbf{s}^T\mathbf{z})^2 > 0`$이 되어 양의 정부호가 유지된다. $`\mathbf{y}^T\mathbf{s} < 0`$이면 $`\mathbf{z} = \mathbf{y}`$에서 이 값이 음수가 되어, 다음 방향이 하강 방향이라는 보장이 깨진다.

   </details>

4. **모멘텀의 이득:** $`\kappa = 100`$인 이차 함수에서 최적 고정 스텝의 경사 하강법과 최적 매개변수의 heavy ball 방법의 수렴률을 구하고, 오차를 $`10^{-8}`$배로 줄이는 반복 횟수를 각각 어림하라.

   <details>
   <summary>정답</summary>

   경사 하강법은 $`(100 - 1)/(100 + 1) = 0.9802`$이고 $`-\ln 0.9802 = 0.0200`$이므로 $`\ln 10^8/0.0200 = 18.42/0.0200 \approx 921`$번이다. heavy ball 방법은 $`(10 - 1)/(10 + 1) = 0.8182`$이고 $`-\ln 0.8182 = 0.2007`$이므로 $`18.42/0.2007 \approx 92`$번이다. 비가 약 $`10 = \sqrt{\kappa}`$이다. 3.4절의 실험에서 경사 하강법은 922번으로 예측과 맞고, heavy ball 방법은 중근의 인수 $`k`$ 때문에 117번으로 예측보다 조금 많다.

   </details>

5. **Adam의 편향 보정:** $`\beta_1 = 0.9`$이고 기울기가 매 스텝 $`g = 2`$로 일정할 때 $`m_1`$, $`m_2`$, $`\hat{m}_2`$를 구하라. 보정하지 않은 $`m_2`$가 $`g`$보다 작은 이유를 설명하라.

   <details>
   <summary>정답</summary>

   $`m_1 = 0.9 \cdot 0 + 0.1 \cdot 2 = 0.2`$, $`m_2 = 0.9 \cdot 0.2 + 0.1 \cdot 2 = 0.38`$이고 $`\hat{m}_2 = 0.38/(1 - 0.9^2) = 0.38/0.19 = 2`$이다. 기울기가 일정하면 $`m_t = (1 - \beta_1^t)\,g`$이다. 처음 값 $`m_0 = 0`$에 남은 가중치 $`\beta_1^t`$만큼 0 쪽으로 치우치므로 $`m_2 = 0.19 \cdot 2 = 0.38`$이 $`g`$보다 작고, $`1 - \beta_1^t`$로 나누면 치우침이 없어진다.

   </details>

6. **1차원의 BFGS:** $`n = 1`$이면 BFGS 갱신이 $`H_{k+1} = s_k/y_k`$가 됨을 보이고, 스텝 크기 1의 BFGS 반복이 $`f'`$에 대한 6장 6.1절의 할선법과 같음을 설명하라.

   <details>
   <summary>정답</summary>

   $`n = 1`$이면 $`1 - \rho_k s_k y_k = 1 - 1 = 0`$이므로 첫 항이 사라지고 $`H_{k+1} = \rho_k s_k^2 = s_k^2/(y_k s_k) = s_k/y_k`$이다. 다음 반복은 $`x_{k+2} = x_{k+1} - H_{k+1} f'(x_{k+1}) = x_{k+1} - f'(x_{k+1})\,\frac{x_{k+1} - x_k}{f'(x_{k+1}) - f'(x_k)}`$이고, 이것은 함수 $`f'`$의 근을 최근 두 점으로 찾는 할선법의 식이다. 1차원에서는 할선 조건이 근사를 하나로 정하므로 BFGS가 할선법 자체가 된다.

   </details>

7. **SciPy 결과의 해석:** 6.6절에서 `jac`를 주지 않은 BFGS의 `nfev`가 1,210인 이유를 `njev`와 차원으로 설명하라. 같은 방식으로 100차원 문제를 풀어 `njev`가 200이었다면 `nfev`는 대략 얼마로 예상되는가? 직선 탐색의 함수 평가는 `njev`와 같은 횟수라고 가정한다.

   <details>
   <summary>정답</summary>

   2점 유한 차분은 기울기 한 번에 성분마다 함수 평가가 한 번씩 더 들어 10차원에서는 10번이다. 기울기 계산 110번에 $`110 \times 10 = 1100`$번, 직선 탐색에서 계산한 함수값 110번을 더하면 1,210번이다. 100차원에서 `njev`가 200이면 $`200 \times 100 + 200 = 20{,}200`$번 정도로 예상된다. 차원이 크면 함수 평가의 대부분이 유한 차분에 쓰이므로 기울기를 직접 넘기는 것이 중요하다.

   </details>

8. **신뢰 영역 반경:** 반경 $`\Delta_k = 1`$에서 구한 스텝 $`\|\mathbf{p}_k\| = 1`$의 예측 감소량이 0.5, 실제 감소량이 0.1이다. $`\eta = 0.1`$일 때 스텝을 받아들이는지와 다음 반경을 구하라. 실제 감소량이 0.45이면 어떻게 되는가? $`\Delta_{\max} = 10`$이다.

   <details>
   <summary>정답</summary>

   $`r_k = 0.1/0.5 = 0.2`$이다. $`0.2 > \eta = 0.1`$이므로 스텝을 받아들이지만, $`r_k < 1/4`$이므로 다음 반경은 $`\Delta_{k+1} = 1/4 = 0.25`$로 줄인다. 실제 감소량이 0.45이면 $`r_k = 0.9 > 3/4`$이고 스텝이 경계에 닿아 있으므로($`\|\mathbf{p}_k\| = \Delta_k`$) 스텝을 받아들이고 반경을 $`\min(2, 10) = 2`$로 늘린다.

   </details>

---

<br>

## 참고 문헌

1. R. Fedkiw, "Momentum methods," class lecture, CS 205L, unit 20, Stanford Univ., Stanford, CA, USA. [Online]. Available: https://web.stanford.edu/class/cs205l/assets/unit_20_momentum_methods.pdf
2. S. Boyd and L. Vandenberghe, *Convex Optimization*. Cambridge, U.K.: Cambridge Univ. Press, 2004, ch. 9. [Online]. Available: https://web.stanford.edu/~boyd/cvxbook/
3. D. Bindel, "Line search and globalization," CS 4220 lecture notes, Cornell Univ., Ithaca, NY, USA, Apr. 2026. [Online]. Available: https://www.cs.cornell.edu/courses/cs4220/2026sp/lec/2026-04-17.html
4. SciPy Developers, "minimize(method='BFGS')," *SciPy Reference Guide*. [Online]. Available: https://docs.scipy.org/doc/scipy/reference/optimize.minimize-bfgs.html
5. I. Sutskever, J. Martens, G. Dahl, and G. Hinton, "On the importance of initialization and momentum in deep learning," in *Proc. 30th Int. Conf. Mach. Learn.*, ser. Proc. Mach. Learn. Res., vol. 28, no. 3, 2013, pp. 1139-1147. [Online]. Available: https://proceedings.mlr.press/v28/sutskever13.html
6. L. Bottou, F. E. Curtis, and J. Nocedal, "Optimization methods for large-scale machine learning," arXiv:1606.04838v3, 2018. [Online]. Available: https://arxiv.org/abs/1606.04838
7. G. Goh, "Why momentum really works," *Distill*, 2017, doi: 10.23915/distill.00006.
8. R. Fedkiw, "Descent methods," class lecture, CS 205L, unit 19, Stanford Univ., Stanford, CA, USA. [Online]. Available: https://web.stanford.edu/class/cs205l/assets/unit_19_descent_methods.pdf
9. D. P. Kingma and J. Ba, "Adam: A method for stochastic optimization," in *Proc. 3rd Int. Conf. Learn. Represent. (ICLR)*, 2015. [Online]. Available: https://arxiv.org/abs/1412.6980
10. I. Loshchilov and F. Hutter, "Decoupled weight decay regularization," in *Proc. 7th Int. Conf. Learn. Represent. (ICLR)*, 2019. [Online]. Available: https://arxiv.org/abs/1711.05101
11. D. Bindel, "Quasi-Newton and other iterations," CS 4220 lecture notes, Cornell Univ., Ithaca, NY, USA, Apr. 2026. [Online]. Available: https://www.cs.cornell.edu/courses/cs4220/2026sp/lec/2026-04-15.html
12. SciPy Developers, "minimize(method='L-BFGS-B')," *SciPy Reference Guide*. [Online]. Available: https://docs.scipy.org/doc/scipy/reference/optimize.minimize-lbfgsb.html
13. SciPy Developers, "scipy.optimize.minimize," *SciPy Reference Guide*. [Online]. Available: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.minimize.html
14. SciPy Developers, "scipy.optimize.OptimizeResult," *SciPy Reference Guide*. [Online]. Available: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.OptimizeResult.html
15. D. Bindel, "Trust regions," CS 4220 lecture notes, Cornell Univ., Ithaca, NY, USA, Apr. 2026. [Online]. Available: https://www.cs.cornell.edu/courses/cs4220/2026sp/lec/2026-04-20.html
