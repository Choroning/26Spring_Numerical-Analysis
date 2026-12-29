# HW7 과제 해설 — 최적화 방법

[레포지토리 안내](../../README.ko.md) | [English](Assignment-Explanation.md) | [한국어](Assignment-Explanation.ko.md)

> **최종 수정일:** 2026-12-29
>
> Applied Numerical Methods with Python for Engineers and Scientists, Chapra and Clough, Ch 7

> **학습 목표:**
> 1. 황금 분할 탐색에서 구간과 내부 점을 갱신하고, 이전 내부 점을 재사용할 수 있는 이유를 황금비의 성질로 설명할 수 있다
> 2. 세 점을 지나는 포물선의 꼭짓점으로 최솟값을 추정하고 황금 분할 탐색과 수렴 속도를 비교할 수 있다
> 3. 음의 기울기 방향으로 움직이는 최급 하강법의 갱신 식을 완성하고 반복이 멈추지 않은 원인을 부동소수점 한계로 설명할 수 있다
> 4. 고정 스텝 크기의 최급 하강법이 수렴하는 조건을 Hessian 행렬의 고유값으로 설명할 수 있다

---

## 목차

- [1. 과제 개요](#1-과제-개요)
- [2. 요구 사항](#2-요구-사항)
- [3. 문제 1: 황금 분할 탐색](#3-문제-1-황금-분할-탐색)
  - [3.1 풀이 방법](#31-풀이-방법)
  - [3.2 작성한 코드](#32-작성한-코드)
  - [3.3 실행 결과와 검증](#33-실행-결과와-검증)
- [4. 문제 2: 포물선 보간](#4-문제-2-포물선-보간)
  - [4.1 풀이 방법](#41-풀이-방법)
  - [4.2 작성한 코드](#42-작성한-코드)
  - [4.3 실행 결과와 검증](#43-실행-결과와-검증)
- [5. 문제 3: 최급 하강법](#5-문제-3-최급-하강법)
  - [5.1 풀이 방법](#51-풀이-방법)
  - [5.2 작성한 코드](#52-작성한-코드)
  - [5.3 실행 결과와 검증](#53-실행-결과와-검증)
- [6. 노트북의 추가 연습 문제](#6-노트북의-추가-연습-문제)
  - [6.1 연습 A: 국소 최솟값](#61-연습-a-국소-최솟값)
  - [6.2 연습 B: 고정 스텝 크기의 최급 하강법](#62-연습-b-고정-스텝-크기의-최급-하강법)

---

<br>

## 1. 과제 개요

> **풀어 보기:** 이 문서는 정답과 풀이를 담고 있다. 먼저 [과제 안내문](Original/Assignment.ko.md)의 문제를 직접 풀어 본 뒤 읽는다.

과제는 교수자가 배포한 실습 노트북 `Lab08-Optimization.ipynb`의 빈칸 3곳을 채워 실행하는 것이다. 노트북은 예제 함수 $`f(x) = x^2/10 - 2\sin(x)`$와 2차원 이차 함수로 황금 분할 탐색, 포물선 보간, 최급 하강법을 구현한 뒤 `scipy.optimize`와 공학 응용으로 넘어가며, 빈칸은 세 방법의 함수마다 하나씩 있다. 노트북에는 코드 셀이 비어 있는 Exercise도 두 개 있는데, 완성한 노트북에서는 이 셀들이 비어 있으므로 6절에서 완성한 함수로 따로 푼다. 문제 원문은 [과제 안내문](Original/Assignment.ko.md)에, 배포된 빈 노트북은 [Original/Lab08-Optimization.ipynb](Original/Lab08-Optimization.ipynb)에, 빈칸을 채워 실행한 노트북은 [Solution/Lab08-Optimization_Completed.ipynb](Solution/Lab08-Optimization_Completed.ipynb)에 있다.

| 문제 | 노트북 절 | 채울 빈칸 |
|:-----|:-----|:-----|
| 문제 1 | 2.1~2.3 황금 분할 탐색 | 함수 `goldmin`의 두 분기의 `x1`, `x2` |
| 문제 2 | 3.1~3.3 포물선 보간 | 함수 `parabolic`의 `x4` |
| 문제 3 | 4.1~4.4 최급 하강법 | 함수 `steepest_descent`의 `x` |

*표 1. 과제를 이루는 세 빈칸*

황금 분할 탐색, 포물선 보간, 최급 하강법은 [7장 강의 노트](../../Lecture-Notes/Ch07_Optimization/Concepts_Lecture.ko.md)의 6, 7, 10절에 정리되어 있다. 이 문서는 풀이에 필요한 범위만 다시 설명한다.

---

<br>

## 2. 요구 사항

빈칸을 채운 노트북은 다음 요구를 만족해야 한다. 각 셀의 나머지 코드(출력 형식, 반복 구조, 그림)는 배포된 그대로 두고 빈칸만 채운다.

1. **문제 1:** 구간을 줄인 뒤 새로 필요한 내부 점 하나만 계산해야 한다. $`f(x_1) < f(x_2)`$인 분기에서는 새 오른쪽 내부 점 `x1`을, 그렇지 않은 분기에서는 새 왼쪽 내부 점 `x2`를 갱신된 구간에서 구한다.
2. **문제 2:** `x4`는 세 점 `x1`, `x2`, `x3`을 지나는 포물선의 꼭짓점이어야 하며, 계산해 둔 `num`, `den`을 쓴다.
3. **문제 3:** `x`는 현재 점에서 기울기 `g`의 반대 방향으로 백트래킹 선 탐색이 정한 스텝 크기 `alpha`만큼 움직인 점이어야 한다.

---

<br>

## 3. 문제 1: 황금 분할 탐색

### 3.1 풀이 방법

$`f(x_1) < f(x_2)`$이면 새 구간은 $`[x_2, x_u]`$이고, 코드는 이미 `xl = x2`, `x2 = x1`로 왼쪽 끝과 왼쪽 내부 점을 옮겨 두었다. 남은 일은 갱신된 구간에서 새 오른쪽 내부 점 $`x_1 = x_l + (\varphi - 1)(x_u - x_l)`$을 구하는 것이다. 반대 분기에서는 새 구간 $`[x_l, x_1]`$에서 새 왼쪽 내부 점 $`x_2 = x_u - (\varphi - 1)(x_u - x_l)`$을 구한다. 두 식 모두 이미 바뀐 `xl` 또는 `xu`를 써야 한다.

이전 내부 점을 그대로 재사용할 수 있는 것은 $`r = \varphi - 1 \approx 0.618`$이 $`r^2 = 1 - r`$을 만족하기 때문이다. 예를 들어 $`[x_l, x_u]`$에서 $`[x_l, x_1]`$로 줄이면 새 폭은 $`rL`$($`L = x_u - x_l`$)이고, 새 오른쪽 내부 점은 $`x_l + r \cdot rL = x_l + (1 - r)L = x_u - rL`$로 이전의 $`x_2`$와 정확히 같다. 그래서 반복마다 함수를 한 번만 계산한다. 황금 분할 탐색은 [7장 강의 노트](../../Lecture-Notes/Ch07_Optimization/Concepts_Lecture.ko.md)의 6절에서 다룬다.

### 3.2 작성한 코드

```python
            x1 = xl + (phi - 1) * (xu - xl)     # — new right interior point
```

```python
            x2 = xu - (phi - 1) * (xu - xl)     # — new left interior point
```

### 3.3 실행 결과와 검증

```text
Minimum found : x* = 1.4275517674
f(x*)         : -1.7757256531
True minimum  : 1.4275517797
|error|       : 1.229e-08
Iterations    : 45
```

반복 표는 배포 노트북의 출력과 같으므로 [과제 안내문](Original/Assignment.ko.md)의 문제 1을 참고한다. 결과는 다음과 같이 확인한다.

- **첫 단계:** $`[0, 4]`$에서 $`d = 0.618 \times 4 = 2.4721`$이므로 $`x_1 = 2.4721`$, $`x_2 = 1.5279`$이다. $`f(x_1) = -0.630 \geq f(x_2) = -1.765`$이므로 새 구간은 $`[0, 2.4721]`$이고, 표의 첫 행의 구간 폭 2.472136과 같다. 새 오른쪽 내부 점은 $`0 + 0.618 \times 2.4721 = 1.5279`$로 이전 $`x_2`$와 같다.
- **반복 횟수:** 반복 $`i`$의 `xint`는 $`4 \times 0.618^{i-1}`$이므로 $`\varepsilon_a = 0.382 \times 4 \times 0.618^{i-1} / 1.4276`$이다. 이 식은 반복 40의 $`7.568 \times 10^{-9}`$, 반복 43의 $`1.787 \times 10^{-9}`$을 그대로 재현하고, 반복 45에서 $`6.8 \times 10^{-10} < 10^{-9}`$이 되어 멈춘다.
- **오차가 $`10^{-8}`$ 근처에서 멈추는 이유:** 최솟값 근처에서는 $`f(x) - f(x^*) \approx \frac{1}{2}f''(x^*)(x - x^*)^2`$이므로, 이 차가 $`f`$ 값의 반올림 오차 $`\varepsilon_{\text{mach}}|f(x^*)|`$보다 작으면 두 점의 함숫값을 구별할 수 없다. $`f''(x^*) = 0.2 + 2\sin(x^*) = 2.18`$, $`|f(x^*)| = 1.776`$을 넣으면 구별할 수 있는 한계는 $`|x - x^*| \approx \sqrt{2\varepsilon_{\text{mach}}|f^*|/f''} \approx 1.9 \times 10^{-8}`$이고, 실제 오차 $`1.229 \times 10^{-8}`$은 이 한계와 같은 크기이다. 이어지는 셀에서 허용 오차를 $`10^{-10}`$으로 줄여 49회 반복해도 오차가 그대로인 것도 같은 이유이다.

---

<br>

## 4. 문제 2: 포물선 보간

### 4.1 풀이 방법

노트북 3.1절의 꼭짓점 공식에서 분자와 분모를 코드가 `num`, `den`으로 이미 계산해 두었으므로 $`x_4 = x_2 - \frac{1}{2} \cdot \text{num}/\text{den}`$이다. 분모가 0에 가까운지는 바로 앞에서 확인한다. 포물선 보간은 [7장 강의 노트](../../Lecture-Notes/Ch07_Optimization/Concepts_Lecture.ko.md)의 7절에서 다룬다.

### 4.2 작성한 코드

```python
        x4 = x2 - 0.5 * num / den
```

### 4.3 실행 결과와 검증

```text
Golden-Section:          49 iterations,  final |error| = 1.229e-08
Parabolic Interpolation:  9 iterations,  final |error| = 2.222e-09

Note: Parabolic converges faster when f is smooth near the minimum.

Use: curvature information of a function
```

출력은 배포 노트북의 출력과 같다. 결과는 다음과 같이 확인한다.

- **첫 단계:** 세 점 0, 1, 4에서 꼭짓점은 1.505535이며, 노트북 3.1절의 시각화 셀이 출력한 값과 같다.
- **수렴 속도:** 포물선 보간의 오차는 $`7.8 \times 10^{-2}`$, $`5.3 \times 10^{-2}`$, $`1.8 \times 10^{-3}`$, $`6.6 \times 10^{-5}`$, $`1.9 \times 10^{-6}`$, $`3.5 \times 10^{-9}`$로 줄어, 단계마다 0.618배씩 주는 황금 분할 탐색보다 훨씬 빠르다. 함수의 곡률 정보를 쓰기 때문이다.
- **9번째 반복:** 기록된 추정값은 8개인데 반복 횟수는 9로 나온다. 9번째 반복에서 세 점의 함숫값이 부동소수점으로 같아져 `den`이 정확히 0이 되었고, 함수가 분모 확인에서 멈춘 뒤 8번째 추정값을 돌려주었기 때문이다. 오차가 $`10^{-9}`$ 근처에서 더 줄지 않는 것도 3.3절과 같은 반올림의 한계이다.

---

<br>

## 5. 문제 3: 최급 하강법

### 5.1 풀이 방법

알고리즘의 3단계 $`\mathbf{x}^{(k+1)} = \mathbf{x}^{(k)} - \alpha^{(k)} \mathbf{g}^{(k)}`$를 그대로 옮긴다. 바로 위 줄에서 `backtrack_linesearch`가 $`f(\mathbf{x} - \alpha\mathbf{g}) < f(\mathbf{x})`$가 될 때까지 $`\alpha`$를 절반씩 줄여 정해 두므로, 빈칸은 그 $`\alpha`$로 기울기의 반대 방향으로 움직이기만 하면 된다. `x`와 `g`는 NumPy 배열이므로 한 줄로 두 좌표를 함께 갱신한다. 최급 하강법은 [7장 강의 노트](../../Lecture-Notes/Ch07_Optimization/Concepts_Lecture.ko.md)의 10절에서 다룬다.

### 5.2 작성한 코드

```python
        x = x - alpha * g                       # x - alpha * g  # — steepest descent step
```

### 5.3 실행 결과와 검증

```text
Starting point    : [-2.  3.]
Minimizer found   : [-1.00000001  1.50000001]
True minimum      : [-1.   1.5]
f(minimizer)      : 0.7500000000
f(true min)       : 0.7500000000
|error|           : 2.107e-08
Iterations        : 200
```

출력은 배포 노트북의 출력과 같다. 최솟값 $`(-1, 1.5)`$와의 거리는 $`2.1 \times 10^{-8}`$이지만 반복은 최대 횟수 200까지 갔다. 완성한 함수로 반복 기록을 살펴보면 그 원인을 알 수 있다.

- 기울기 노름은 반복 10에서 $`3.1 \times 10^{-2}`$, 반복 30에서 $`3.1 \times 10^{-5}`$, 반복 48에서 $`6.0 \times 10^{-8}`$으로 줄다가, 반복 50부터 $`2.98 \times 10^{-8}`$에 멈춘다. 이 값은 허용 오차 $`10^{-8}`$보다 커서 중지 조건이 만족되지 않는다.
- 반복 50 이후에는 $`f(\mathbf{x}) - 0.75`$가 부동소수점으로 0이 되어 $`f(\mathbf{x} - \alpha\mathbf{g}) < f(\mathbf{x})`$를 만족하는 $`\alpha`$가 없다. 선 탐색은 50번 절반으로 줄인 $`\alpha = 0.5^{50} = 8.9 \times 10^{-16}`$을 돌려주고, 점은 거의 움직이지 않는다.

즉 함숫값의 차로 감소를 판정하는 백트래킹은 $`f`$ 값의 반올림 오차보다 작은 개선을 볼 수 없으므로, 기울기 노름의 허용 오차를 이 한계보다 작게 잡으면 반복이 끝나지 않는다. 노트북의 기울기 노름 그래프가 반복 50 부근부터 수평인 것이 이 현상이다.

---

<br>

## 6. 노트북의 추가 연습 문제

완성한 노트북에서는 두 Exercise의 코드 셀이 비어 있다. 아래 코드는 이 해설을 위해 작성한 것으로, 빈칸을 채워 완성한 `goldmin`과 `steepest_descent`를 그대로 호출한다.

### 6.1 연습 A: 국소 최솟값

$`f(x) = x^2/10 - 2\sin(x)`$는 $`[5, 8]`$에서 단봉이므로 `goldmin`을 이 구간에 그대로 적용할 수 있다.

```python
# Written for this explanation: the completed notebook leaves this cell empty.
xopt_loc, fopt_loc, ea_loc, n_loc, _ = goldmin(f1d, xl=5.0, xu=8.0, es=1e-9, maxit=100)
print(f'Local minimum : x* = {xopt_loc:.8f},  f(x*) = {fopt_loc:.8f}  ({n_loc} iterations)')
print(f'Global minimum: x* = {xopt:.8f},  f(x*) = {fopt:.8f}')
```

```text
Local minimum : x* = 7.06889124,  f(x*) = 3.58227359  (41 iterations)
Global minimum: x* = 1.42755177,  f(x*) = -1.77572565
```

국소 최솟값 $`f(7.0689) = 3.582`$는 전역 최솟값 $`-1.776`$보다 5.36만큼 크다. 황금 분할 탐색은 주어진 구간 안의 최솟값만 찾으므로, 시작 구간이 전역 최솟값을 포함하지 않으면 국소 최솟값에 머문다.

### 6.2 연습 B: 고정 스텝 크기의 최급 하강법

힌트대로 선 탐색을 상수로 바꾸되, `steepest_descent` 안의 코드를 고치지 않도록 이름 `backtrack_linesearch`를 상수를 돌려주는 함수로 잠시 바꿔 놓고 호출한다.

```python
# Written for this explanation: the completed notebook leaves this cell empty.
backtrack_original = backtrack_linesearch
x0 = np.array([-2.0, 3.0])
for alpha_fixed in [0.01, 0.1, 0.5]:
    backtrack_linesearch = lambda f, x, grad, a=alpha_fixed: a   # constant step instead of backtracking
    xk, fk, nk, hk = steepest_descent(f2d, grad_f2d, x0, tol=1e-8, maxit=200)
    print(f'alpha = {alpha_fixed:<4}  iterations = {nk:>3}  '
          f'||grad|| = {np.linalg.norm(grad_f2d(xk)):.3e}  |x - x*| = {np.linalg.norm(xk - x2_true):.3e}')
backtrack_linesearch = backtrack_original
```

```text
alpha = 0.01  iterations = 200  ||grad|| = 2.969e-01  |x - x*| = 3.887e-01
alpha = 0.1   iterations = 200  ||grad|| = 1.723e-07  |x - x*| = 2.255e-07
alpha = 0.5   iterations = 200  ||grad|| = 2.038e+41  |x - x*| = 3.893e+40
```

$`f`$는 이차 함수이고 Hessian 행렬은 $`H = \begin{bmatrix} 4 & 2 \\ 2 & 2 \end{bmatrix}`$이므로, 고정 스텝 크기에서는 오차가 반복마다 $`I - \alpha H`$를 곱한 만큼 변한다. $`H`$의 고유값은 $`3 \pm \sqrt{5}`$, 곧 0.764와 5.236이므로 오차의 감소 비율은 $`\max_i |1 - \alpha\lambda_i|`$이다.

| $`\alpha`$ | $`\max_i \vert 1 - \alpha\lambda_i \vert`$ | 결과 |
|:-----|:-----|:-----|
| 0.01 | 0.992 | 수렴하지만 200회 뒤에도 $`\lVert\mathbf{x} - \mathbf{x}^*\rVert = 0.39`$로 느리다 |
| 0.1 | 0.924 | 200회 뒤 $`2.3 \times 10^{-7}`$까지 수렴한다 |
| 0.5 | 1.618 | 비율이 1보다 커서 발산한다 |

*표 2. 고정 스텝 크기에 따른 오차의 감소 비율*

고정 스텝 크기는 $`\alpha < 2/\lambda_{\max} = 0.382`$일 때만 수렴한다. 너무 작으면 느리고 너무 크면 발산하므로, 백트래킹처럼 반복마다 스텝 크기를 정하는 선 탐색이 필요하다.
