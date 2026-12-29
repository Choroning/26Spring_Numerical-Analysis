# 25장 — 자동 미분

[레포지토리 안내](../../README.ko.md) | [English](Concepts_Lecture.md) | [한국어](Concepts_Lecture.ko.md)

> **최종 수정일:** 2026-12-29

> **학습 목표:**
> 1. 기호 미분, 수치 미분, 자동 미분이 도함수를 구하는 방식과 오차, 비용의 차이를 설명할 수 있다
> 2. 함수의 평가 추적과 계산 그래프를 쓰고, 전진 모드로 접선을 전파하여 편도함수를 구할 수 있다
> 3. 이중수의 산술로 전진 모드를 구현하고 Newton-Raphson법과 Jacobian 계산에 쓸 수 있다
> 4. 역방향 모드로 수반 변수를 거꾸로 전파하여 기울기 전체를 한 번의 역방향 계산으로 구할 수 있다
> 5. 입력과 출력의 개수로 두 모드의 비용을 비교하고, 역방향 모드의 메모리 비용을 설명할 수 있다
> 6. 자동 미분이 수식이 아니라 프로그램을 미분한다는 점에서 생기는 한계를 예로 설명할 수 있다

---

<br>

## 목차

- [1. 도함수를 구하는 세 가지 방법](#1-도함수를-구하는-세-가지-방법)
  - [1.1 기호 미분과 수치 미분의 한계](#11-기호-미분과-수치-미분의-한계)
  - [1.2 자동 미분의 발상](#12-자동-미분의-발상)
- [2. 평가 추적과 계산 그래프](#2-평가-추적과-계산-그래프)
- [3. 전진 모드](#3-전진-모드)
  - [3.1 접선의 전파](#31-접선의-전파)
  - [3.2 이중수](#32-이중수)
  - [3.3 이중수의 Python 구현](#33-이중수의-python-구현)
  - [3.4 Jacobian-벡터 곱](#34-jacobian-벡터-곱)
- [4. 역방향 모드](#4-역방향-모드)
  - [4.1 수반 변수의 역전파](#41-수반-변수의-역전파)
  - [4.2 역방향 모드의 Python 구현](#42-역방향-모드의-python-구현)
  - [4.3 벡터-Jacobian 곱과 역전파](#43-벡터-jacobian-곱과-역전파)
  - [4.4 메모리 비용과 체크포인팅](#44-메모리-비용과-체크포인팅)
- [5. 두 모드의 비용 비교](#5-두-모드의-비용-비교)
- [6. 유한 차분과의 정확도 비교](#6-유한-차분과의-정확도-비교)
- [7. 수치 방법에서의 쓰임](#7-수치-방법에서의-쓰임)
  - [7.1 Newton-Raphson법의 도함수](#71-newton-raphson법의-도함수)
  - [7.2 비선형 연립 방정식의 Jacobian](#72-비선형-연립-방정식의-jacobian)
  - [7.3 반복 알고리즘을 통과하는 미분](#73-반복-알고리즘을-통과하는-미분)
- [8. 자동 미분의 한계](#8-자동-미분의-한계)
- [9. 라이브러리의 자동 미분](#9-라이브러리의-자동-미분)
- [개념 적용](#개념-적용)
- [요약](#요약)
- [점검 문제](#점검-문제)
- [참고 문헌](#참고-문헌)

---

<br>

## 1. 도함수를 구하는 세 가지 방법

컴퓨터로 도함수를 구하는 방법은 크게 세 가지이다. 함수의 식을 미분 규칙으로 변형하는 **기호 미분(symbolic differentiation)**, 21장의 유한 차분처럼 함수값의 차이로 도함수를 근사하는 **수치 미분(numerical differentiation)**, 그리고 이 장에서 다루는 **자동 미분**이다.

> **용어 정의:** **자동 미분(automatic differentiation, AD).** 프로그램이 실행하는 기본 연산마다 그 도함수를 함께 계산하고 연쇄 법칙으로 이어 붙여, 프로그램이 나타내는 함수의 도함수를 계산하는 방법이다. 알고리즘 미분(algorithmic differentiation)이라고도 한다 [1].

### 1.1 기호 미분과 수치 미분의 한계

기호 미분은 정확한 도함수의 식을 주지만, 식을 그대로 미분하면 $`f`$와 $`f'`$에 공통으로 들어 있는 부분식이 거듭 복제되어 식의 길이가 지수적으로 커질 수 있다. 이를 **식 팽창(expression swell)** 이라 한다 [1]. 또 기호 미분은 닫힌 식을 입력으로 받으므로, 반복문과 조건문과 함수 호출로 이루어진 프로그램을 그대로 미분하지 못한다.

수치 미분은 함수를 블랙박스로 보고 값만 쓰므로 어떤 프로그램에도 적용할 수 있다. 그러나 21장 2.4절에서 본 것처럼 절단 오차와 반올림 오차가 스텝 크기 $`h`$를 두고 서로 맞서므로, 배정밀도에서 전진 차분은 약 8자리, 중심 차분은 약 10\~11자리가 정확도의 한계이다. 비용도 문제이다. 입력이 $`n`$개인 함수의 기울기를 전진 차분으로 구하려면 좌표 방향마다 한 번씩, 함수를 모두 $`n + 1`$번 평가해야 한다.

```math
\frac{\partial f}{\partial x_i}(\mathbf{x}) \approx \frac{f(\mathbf{x} + h\mathbf{e}_i) - f(\mathbf{x})}{h}, \qquad i = 1, \ldots, n
```

신경망처럼 매개변수가 수백만 개를 넘는 모형에서는 이 $`O(n)`$ 비용이 수치 미분을 쓸 수 없게 만드는 가장 큰 걸림돌이다 [1].

### 1.2 자동 미분의 발상

어떤 프로그램이든 결국 덧셈, 곱셈, $`\sin`$, $`\exp`$, $`\ln`$ 같은 기본 연산을 차례로 실행한다. 각 기본 연산의 도함수는 미리 알고 있으므로, 프로그램을 실행하면서 중간값마다 그 도함수의 값을 함께 계산하고 연쇄 법칙으로 이어 붙이면 프로그램 전체의 도함수를 얻는다. 자동 미분은 식을 만들지 않고 수치값만 다루므로 식 팽창이 없고, 차분을 쓰지 않으므로 절단 오차가 없다. 남는 오차는 각 연산의 부동소수점 반올림뿐이다.

> **[미적분학]** **다변수 연쇄 법칙.** $`y`$가 중간 변수 $`u_1, \ldots, u_k`$를 거쳐 $`x`$에 의존하면 $`\dfrac{\partial y}{\partial x} = \sum_{j=1}^{k} \dfrac{\partial y}{\partial u_j}\dfrac{\partial u_j}{\partial x}`$이다. 자동 미분의 두 모드는 이 곱의 사슬을 입력 쪽부터 계산하느냐(전진 모드), 출력 쪽부터 계산하느냐(역방향 모드)의 차이이다.

| 방법 | 입력 | 도함수의 오차 | 입력이 $`n`$개인 함수의 기울기 비용 |
|:-----|:-----|:-----|:-----|
| 기호 미분 | 닫힌 식 | 없음 (식이 정확) | 식 팽창의 정도에 따라 다름 |
| 수치 미분 (전진 차분) | 함수값 | 절단 오차와 반올림 오차 | 함수 평가 $`n + 1`$번 |
| 자동 미분 | 프로그램 | 반올림 오차만 | 전진 모드 $`n`$번, 역방향 모드 1번의 계산 (5절) |

*표 1. 도함수를 구하는 세 가지 방법의 비교*

---

<br>

## 2. 평가 추적과 계산 그래프

이 장 전체에서 다음 함수를 예로 쓴다 [1].

```math
y = f(x_1, x_2) = \ln x_1 + x_1 x_2 - \sin x_2, \qquad (x_1, x_2) = (2, 5)
```

> **용어 정의:** **평가 추적(evaluation trace).** 함수를 계산하는 과정을 기본 연산 하나씩으로 나누어, 각 연산의 결과를 중간 변수 $`v_i`$에 담아 실행 순서대로 적은 목록이다.

표 2는 이 함수의 평가 추적이다. 각 줄은 기본 연산 하나이며, 위에서 아래로 실행하면 함수값 $`y = 11.652`$를 얻는다.

| 중간 변수 | 연산 | 값 |
|:-----|:-----|-----:|
| $`v_1`$ | $`\ln x_1`$ | 0.693 |
| $`v_2`$ | $`x_1 x_2`$ | 10.000 |
| $`v_3`$ | $`\sin x_2`$ | -0.959 |
| $`v_4`$ | $`v_1 + v_2`$ | 10.693 |
| $`v_5`$ | $`v_4 - v_3`$ | 11.652 |
| $`y`$ | $`v_5`$ | 11.652 |

*표 2. 예제 함수의 평가 추적*

> **용어 정의:** **계산 그래프(computational graph).** 평가 추적의 입력과 중간 변수를 노드로, "이 값이 저 연산의 입력으로 쓰인다"는 관계를 방향 있는 간선으로 나타낸 방향 비순환 그래프이다.

그림 1은 표 2의 계산 그래프이다. 입력 $`x_1`$은 $`v_1`$과 $`v_2`$의 두 연산에 쓰이고 $`x_2`$는 $`v_2`$와 $`v_3`$의 두 연산에 쓰이므로, 각각 간선이 두 개씩 나간다. 한 변수가 여러 곳에 쓰이면 그 변수에 대한 도함수는 각 경로의 기여를 더한 것이 된다. 이것이 연쇄 법칙의 합이다.

```mermaid
flowchart LR
    x1["x_1 = 2"] --> v1["v_1 = ln x_1"]
    x1 --> v2["v_2 = x_1 x_2"]
    x2["x_2 = 5"] --> v2
    x2 --> v3["v_3 = sin x_2"]
    v1 --> v4["v_4 = v_1 + v_2"]
    v2 --> v4
    v4 --> v5["v_5 = v_4 - v_3"]
    v3 --> v5
    v5 --> y["y = v_5"]
```

*그림 1. 예제 함수의 계산 그래프*

---

<br>

## 3. 전진 모드

### 3.1 접선의 전파

> **용어 정의:** **접선(tangent).** 전진 모드에서 중간 변수 $`v_i`$가 선택한 입력 방향으로 변하는 비율 $`\dot{v}_i`$이다. 입력 $`x_1`$에 대한 편도함수를 구할 때는 $`\dot{v}_i = \partial v_i / \partial x_1`$이다.

**전진 모드(forward mode)** 는 평가 추적의 각 줄을 실행할 때 그 줄의 접선도 함께 계산한다. $`v_i = \phi(v_j, v_k)`$이면 연쇄 법칙에 의해 다음과 같다.

```math
\dot{v}_i = \frac{\partial \phi}{\partial v_j}\dot{v}_j + \frac{\partial \phi}{\partial v_k}\dot{v}_k
```

입력의 접선을 $`\dot{x}_1 = 1`$, $`\dot{x}_2 = 0`$으로 정하면(이 값을 **씨앗(seed)** 이라 한다) 모든 $`\dot{v}_i`$가 $`x_1`$에 대한 편도함수가 되고, 마지막 $`\dot{y}`$가 $`\partial y / \partial x_1`$이다. 표 3은 표 2의 각 줄 옆에 접선을 붙인 것이다.

| 중간 변수 | 값 | 접선 | 접선의 값 |
|:-----|-----:|:-----|-----:|
| $`v_1 = \ln x_1`$ | 0.693 | $`\dot{v}_1 = \dot{x}_1 / x_1`$ | 0.5 |
| $`v_2 = x_1 x_2`$ | 10.000 | $`\dot{v}_2 = \dot{x}_1 x_2 + x_1 \dot{x}_2`$ | 5 |
| $`v_3 = \sin x_2`$ | -0.959 | $`\dot{v}_3 = \cos(x_2)\,\dot{x}_2`$ | 0 |
| $`v_4 = v_1 + v_2`$ | 10.693 | $`\dot{v}_4 = \dot{v}_1 + \dot{v}_2`$ | 5.5 |
| $`v_5 = v_4 - v_3`$ | 11.652 | $`\dot{v}_5 = \dot{v}_4 - \dot{v}_3`$ | 5.5 |

*표 3. 씨앗 (1, 0)으로 계산한 전진 모드의 접선*

따라서 $`\partial y / \partial x_1 = 5.5`$이고, 손으로 미분한 $`1/x_1 + x_2 = 0.5 + 5`$와 같다. $`\partial y / \partial x_2`$를 얻으려면 씨앗을 $`(0, 1)`$로 바꾸어 전진 계산을 한 번 더 해야 한다. 즉 전진 모드는 한 번의 계산으로 입력 하나에 대한 모든 출력의 도함수를 준다. 함수값과 접선을 같은 순서로 나란히 계산하므로 중간값을 따로 저장할 필요가 없다.

### 3.2 이중수

전진 모드는 이중수의 산술로 간결하게 표현된다 [1].

> **용어 정의:** **이중수(dual number).** $`a + b\varepsilon`$ 꼴의 수이다. 여기서 $`a, b`$는 실수이고 $`\varepsilon`$은 $`\varepsilon \neq 0`$이지만 $`\varepsilon^2 = 0`$인 기호이다. $`a`$를 값(primal), $`b`$를 접선이라 부른다.

$`\varepsilon^2 = 0`$이므로 덧셈과 곱셈은 다음과 같다.

```math
(a + b\varepsilon) + (c + d\varepsilon) = (a + c) + (b + d)\varepsilon, \qquad (a + b\varepsilon)(c + d\varepsilon) = ac + (ad + bc)\varepsilon
```

곱의 $`\varepsilon`$ 계수 $`ad + bc`$는 곱의 미분 법칙과 같은 모양이다. 매끄러운 함수 $`g`$는 Taylor 전개에서 $`\varepsilon^2`$ 이상의 항이 모두 사라지므로 다음과 같이 정의한다.

```math
g(a + b\varepsilon) = g(a) + g'(a)\,b\,\varepsilon
```

이 규칙을 두 번 적용하면 $`h(g(a + \varepsilon)) = h(g(a)) + h'(g(a))\,g'(a)\,\varepsilon`$이 되어, $`\varepsilon`$ 계수가 합성 함수의 도함수가 된다. 따라서 프로그램에 $`x = a + 1\varepsilon`$을 넣어 실행하면 결과의 $`\varepsilon`$ 계수가 곧 $`f'(a)`$이다.

예를 들어 $`f(x) = x^2 + 3x`$를 $`x = 2 + \varepsilon`$에서 계산하면 $`(2 + \varepsilon)^2 + 3(2 + \varepsilon) = 4 + 4\varepsilon + 6 + 3\varepsilon = 10 + 7\varepsilon`$이므로 $`f(2) = 10`$, $`f'(2) = 7`$이다.

이중수는 $`i^2 = -1`$ 대신 $`\varepsilon^2 = 0`$을 쓰는 복소수와 비슷한 구조이다. 컴퓨터가 복소수를 실수 두 개의 쌍으로 저장하듯, 이중수는 (값, 접선)의 쌍으로 저장한다 [1].

### 3.3 이중수의 Python 구현

Python의 특수 메서드(3장 실습 9절)로 산술 연산자를 다시 정의하면, 같은 함수 코드에 실수 대신 이중수를 넣어 도함수를 계산할 수 있다. 이렇게 연산자를 다시 정의하여 자동 미분을 구현하는 방식을 **연산자 오버로딩(operator overloading)** 이라 한다 [1].

```python
import math

class Dual:
    """Dual number val + dot*eps with eps**2 = 0."""
    def __init__(self, val, dot=0.0):
        self.val, self.dot = val, dot

    def __add__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.val + o.val, self.dot + o.dot)
    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.val - o.val, self.dot - o.dot)

    def __rsub__(self, o):
        return Dual(o) - self

    def __mul__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        return Dual(self.val * o.val,
                    self.val * o.dot + self.dot * o.val)
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = o if isinstance(o, Dual) else Dual(o)
        q = self.val / o.val
        return Dual(q, (self.dot - q * o.dot) / o.val)

    def __rtruediv__(self, o):
        return Dual(o) / self

    def __neg__(self):
        return Dual(-self.val, -self.dot)

def log(x):
    return Dual(math.log(x.val), x.dot / x.val)

def sin(x):
    return Dual(math.sin(x.val), math.cos(x.val) * x.dot)

def exp(x):
    e = math.exp(x.val)
    return Dual(e, e * x.dot)
```

- 각 연산은 값과 함께 그 연산의 미분 법칙으로 접선을 계산한다. 나눗셈은 몫의 법칙 $`(u/w)' = (u' - (u/w)\,w')/w`$를 쓴다.
- 상수와의 연산은 상수를 접선이 0인 이중수로 바꾸어 처리한다.
- `log`, `sin`, `exp`는 $`g(a + b\varepsilon) = g(a) + g'(a)\,b\,\varepsilon`$을 그대로 옮긴 것이다.

표 3의 계산을 이 클래스로 하면 다음과 같다.

```python
def f(x1, x2):
    return log(x1) + x1 * x2 - sin(x2)

y = f(Dual(2.0, 1.0), Dual(5.0, 0.0))     # seed x1
print(f"y = {y.val:.6f}, dy/dx1 = {y.dot:.6f}")
y = f(Dual(2.0, 0.0), Dual(5.0, 1.0))     # seed x2
print(f"dy/dx2 = {y.dot:.6f}")
```

```text
y = 11.652071, dy/dx1 = 5.500000
dy/dx2 = 1.716338
```

두 편도함수를 얻으려고 씨앗을 바꾸어 함수를 두 번 실행했다. $`\partial y/\partial x_2 = x_1 - \cos x_2 = 2 - 0.283662 = 1.716338`$로 손 계산과 같다.

### 3.4 Jacobian-벡터 곱

출력이 여러 개인 함수 $`\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^m`$에서 씨앗을 $`\dot{\mathbf{x}} = \mathbf{e}_j`$로 정하면, 전진 계산 한 번이 Jacobian 행렬의 $`j`$번째 열 $`\partial \mathbf{f}/\partial x_j`$를 준다. 따라서 $`m \times n`$ Jacobian 전체에는 전진 계산 $`n`$번이 필요하다 [1].

> **용어 정의:** **Jacobian-벡터 곱(Jacobian-vector product, JVP).** Jacobian 행렬 $`J`$와 벡터 $`\mathbf{r}`$의 곱 $`J\mathbf{r}`$이다.

씨앗을 임의의 벡터 $`\dot{\mathbf{x}} = \mathbf{r}`$로 정하면, 연쇄 법칙이 접선에 대해 선형이므로 전진 계산 한 번의 결과가 $`J\mathbf{r}`$이 된다. $`J`$를 만들지 않고 곱만 얻으므로 행렬 없는(matrix-free) 계산이다 [1]. 출력이 하나이면 $`J\mathbf{r} = \nabla f \cdot \mathbf{r}`$은 7장 10.1절의 방향 도함수이다.

---

<br>

## 4. 역방향 모드

### 4.1 수반 변수의 역전파

> **용어 정의:** **수반 변수(adjoint).** 역방향 모드에서 출력 $`y`$가 중간 변수 $`v_i`$의 변화에 얼마나 민감한지를 나타내는 값 $`\bar{v}_i = \partial y / \partial v_i`$이다.

**역방향 모드(reverse mode)** 는 두 단계로 이루어진다. 먼저 평가 추적을 위에서 아래로 실행하며 중간값을 기록하고(전진 단계), 그다음 $`\bar{y} = 1`$에서 출발하여 추적을 아래에서 위로 거슬러 올라가며 수반 변수를 계산한다(역방향 단계). $`v_j`$가 여러 연산의 입력으로 쓰였으면 연쇄 법칙에 의해 다음과 같다.

```math
\bar{v}_j = \sum_{i:\, v_j \to v_i} \bar{v}_i \, \frac{\partial v_i}{\partial v_j}
```

합은 그림 1에서 $`v_j`$에서 나가는 간선 전체에 대한 것이다. 표 4는 예제 함수의 역방향 단계이다.

| 순서 | 수반 변수 | 계산 | 값 |
|-----:|:-----|:-----|-----:|
| 1 | $`\bar{v}_5`$ | $`\bar{y}`$ | 1 |
| 2 | $`\bar{v}_4`$ | $`\bar{v}_5 \cdot 1`$ | 1 |
| 3 | $`\bar{v}_3`$ | $`\bar{v}_5 \cdot (-1)`$ | -1 |
| 4 | $`\bar{v}_2`$ | $`\bar{v}_4 \cdot 1`$ | 1 |
| 5 | $`\bar{v}_1`$ | $`\bar{v}_4 \cdot 1`$ | 1 |
| 6 | $`\bar{x}_2`$ | $`\bar{v}_2 x_1 + \bar{v}_3 \cos x_2`$ | 1.716 |
| 7 | $`\bar{x}_1`$ | $`\bar{v}_1 / x_1 + \bar{v}_2 x_2`$ | 5.5 |

*표 4. 예제 함수의 역방향 단계*

$`x_2`$는 $`v_2`$와 $`v_3`$ 두 곳에 쓰였으므로 두 경로의 기여 $`1 \times 2 = 2`$와 $`(-1) \times \cos 5 = -0.284`$를 더한다. 한 번의 역방향 단계로 $`\partial y/\partial x_1 = 5.5`$와 $`\partial y/\partial x_2 = 1.716`$을 모두 얻었다. 출력이 하나이면 입력이 몇 개이든 역방향 계산 한 번으로 기울기 전체를 얻는다는 것이 역방향 모드의 가장 큰 장점이다.

> **핵심:** 전진 모드는 입력 하나에 대한 모든 출력의 도함수를, 역방향 모드는 출력 하나에 대한 모든 입력의 도함수를 한 번의 계산으로 준다.

### 4.2 역방향 모드의 Python 구현

역방향 모드를 구현하려면 전진 단계에서 각 연산의 입력과 국소 도함수 $`\partial v_i / \partial v_j`$를 기록해 두어야 한다. 다음 코드는 각 노드가 부모 노드와 국소 도함수의 쌍을 기억하는 작은 계산 그래프를 만들고, `backward`가 그래프를 출력에서 입력 쪽으로 거슬러 올라가며 수반 변수를 누적한다.

```python
import math

class Var:
    """Node of a computational graph for reverse mode."""
    def __init__(self, val, parents=()):
        self.val = val
        self.parents = parents   # pairs (node, local derivative)
        self.bar = 0.0           # adjoint dy/dv

    def __add__(self, o):
        return Var(self.val + o.val, ((self, 1.0), (o, 1.0)))

    def __sub__(self, o):
        return Var(self.val - o.val, ((self, 1.0), (o, -1.0)))

    def __mul__(self, o):
        return Var(self.val * o.val,
                   ((self, o.val), (o, self.val)))

def vlog(x):
    return Var(math.log(x.val), ((x, 1.0 / x.val),))

def vsin(x):
    return Var(math.sin(x.val), ((x, math.cos(x.val)),))

def backward(y):
    order, seen = [], set()
    def visit(v):                # inputs before outputs
        if id(v) not in seen:
            seen.add(id(v))
            for p, _ in v.parents:
                visit(p)
            order.append(v)
    visit(y)
    y.bar = 1.0
    for v in reversed(order):    # outputs before inputs
        for p, d in v.parents:
            p.bar += v.bar * d

x1, x2 = Var(2.0), Var(5.0)
y = vlog(x1) + x1 * x2 - vsin(x2)
backward(y)
print(f"y = {y.val:.6f}")
print(f"dy/dx1 = {x1.bar:.6f}, dy/dx2 = {x2.bar:.6f}")
```

```text
y = 11.652071
dy/dx1 = 5.500000, dy/dx2 = 1.716338
```

- `visit`는 그래프를 깊이 우선으로 탐색하여, 모든 노드가 그 입력 노드들보다 뒤에 오는 순서(위상 순서)로 `order`에 넣는다.
- 역방향 단계는 `order`를 거꾸로 돌며 `p.bar += v.bar * d`로 각 간선의 기여를 더한다. 이 `+=`가 4.1절 식의 합이다.
- 전진 계산 한 번과 역방향 계산 한 번으로 두 편도함수를 모두 얻었다. 3.3절의 전진 모드는 같은 결과를 얻으려고 함수를 두 번 실행했다.

> **[알고리즘]** **위상 정렬(topological sort).** 방향 비순환 그래프의 노드를, 모든 간선이 앞의 노드에서 뒤의 노드로 향하도록 일렬로 늘어놓는 것이다. 깊이 우선 탐색에서 노드의 탐색이 끝나는 순서로 얻을 수 있다. 역방향 단계가 이 순서를 거꾸로 따라가야, 어떤 노드의 수반 변수를 쓰기 전에 그 노드에서 나가는 모든 간선의 기여가 더해져 있다.

### 4.3 벡터-Jacobian 곱과 역전파

> **용어 정의:** **벡터-Jacobian 곱(vector-Jacobian product, VJP).** 벡터 $`\mathbf{r}`$와 Jacobian 행렬 $`J`$의 곱 $`\mathbf{r}^{\mathsf{T}} J`$, 즉 $`J^{\mathsf{T}}\mathbf{r}`$이다.

$`\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^m`$에서 출력의 수반 변수를 $`\bar{\mathbf{y}} = \mathbf{r}`$로 정하고 역방향 계산을 한 번 하면 $`J^{\mathsf{T}}\mathbf{r}`$을 얻는다 [1]. $`\mathbf{r} = \mathbf{e}_i`$이면 그 결과는 Jacobian의 $`i`$번째 행이므로, $`m \times n`$ Jacobian 전체에는 역방향 계산 $`m`$번이 필요하다.

> **[딥러닝]** **역전파(backpropagation).** 신경망의 오차를 가중치의 함수로 보고 역방향 모드를 적용한 것이 역전파이다. 즉 역전파는 자동 미분의 역방향 모드의 특수한 경우이다 [1]. 출력(손실)이 하나이고 입력(가중치)이 매우 많으므로 역방향 모드가 알맞다.

### 4.4 메모리 비용과 체크포인팅

역방향 단계는 전진 단계의 중간값($`x_1`$, $`\cos x_2`$처럼 국소 도함수에 필요한 값)을 거꾸로 쓰므로, 전진 단계 동안 그 값들을 모두 기록해 두어야 한다. 이 기록을 **테이프(tape)** 라 부르며, 필요한 저장 공간은 최악의 경우 함수가 실행하는 연산의 수에 비례하여 늘어난다 [1]. JAX 문서도 역방향 모드의 메모리가 계산의 깊이에 따라 늘어나고, 전진 모드의 메모리는 깊이와 무관하다고 설명한다 [2].

**체크포인팅(checkpointing)** 은 테이프 전체를 저장하지 않고 일부 지점(체크포인트)의 값만 저장했다가, 역방향 단계에서 필요할 때 가까운 체크포인트부터 전진 계산을 다시 실행하여 중간값을 복원하는 방법이다. 계산 시간을 조금 더 쓰는 대신 메모리를 줄이는 교환이며, 메모리가 제한된 GPU에서 큰 모형을 학습할 때 중요하다 [1].

> **주의:** 역방향 모드가 빠르다는 말은 연산 횟수에 대한 것이다. 반복이 많은 시뮬레이션이나 긴 시계열을 역방향 모드로 미분하면 연산 수에 비례하는 메모리 때문에 계산이 불가능해질 수 있으므로, 체크포인팅이나 전진 모드를 함께 고려해야 한다.

---

<br>

## 5. 두 모드의 비용 비교

함수 $`\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^m`$을 한 번 계산하는 연산 수를 $`\mathrm{ops}(f)`$라 하면, $`m \times n`$ Jacobian을 전진 모드로 구하는 시간은 $`n\,c\,\mathrm{ops}(f)`$, 역방향 모드로 구하는 시간은 $`m\,c\,\mathrm{ops}(f)`$이다. 여기서 $`c`$는 $`c < 6`$이 보장되고 보통 2\~3 정도인 상수이다 [1]. JAX 문서도 JVP와 VJP 한 번의 비용을 함수 계산의 약 3배로 설명한다 [2].

| 방법 | 기울기 ($`m = 1`$) | Jacobian ($`m \times n`$) | 도함수의 오차 | 추가 메모리 |
|:-----|:-----|:-----|:-----|:-----|
| 전진 차분 | 함수 평가 $`n + 1`$번 | 함수 평가 $`n + 1`$번 | 절단과 반올림, 약 8자리 | 거의 없음 |
| 중심 차분 | 함수 평가 $`2n`$번 | 함수 평가 $`2n`$번 | 절단과 반올림, 약 10\~11자리 | 거의 없음 |
| 전진 모드 | 전진 계산 $`n`$번 | 전진 계산 $`n`$번 | 반올림만 | 계산 깊이와 무관 |
| 역방향 모드 | 역방향 계산 1번 | 역방향 계산 $`m`$번 | 반올림만 | 연산 수에 비례할 수 있음 |

*표 5. 유한 차분과 자동 미분의 비용과 오차*

표 5에서 모드를 고르는 기준은 입력과 출력의 개수이다. 입력보다 출력이 많은 세로로 긴(tall) Jacobian에는 전진 모드가, 출력보다 입력이 많은 가로로 넓은(wide) Jacobian에는 역방향 모드가 효율적이다 [2]. 최적화의 목적 함수나 신경망의 손실처럼 출력이 하나인 함수의 기울기에는 역방향 모드가 알맞다. 반대로 매개변수 하나에 대한 시뮬레이션 결과 전체의 민감도처럼 입력이 적고 출력이 많으면 전진 모드가 알맞다.

두 모드를 겹쳐 쓸 수도 있다. 전진 모드로 방향 도함수 $`\nabla f \cdot \mathbf{v}`$를 계산하는 코드에 역방향 모드를 적용하면, $`n \times n`$ Hessian 행렬을 만들지 않고 $`H\mathbf{v}`$를 $`O(n)`$의 비용으로 얻는다. 이는 대규모 문제에서 Newton 계열 방법(7장 11.3절)을 쓸 수 있게 한다 [1].

---

<br>

## 6. 유한 차분과의 정확도 비교

21장 2.4절의 실험을 $`g(x) = e^{\sin x}`$의 도함수 $`g'(1) = \cos(1)\,e^{\sin 1}`$에 대해 되풀이하고, 3.3절의 이중수로 구한 값과 비교한다. 이 코드의 `Dual`, `sin`, `exp`는 3.3절의 것이다.

```python
import math

def g(x):
    return math.exp(math.sin(x))

x0 = 1.0
exact = math.cos(1.0) * math.exp(math.sin(1.0))
print("     h      forward error   central error")
for k in range(1, 15, 2):
    h = 10.0 ** (-k)
    fwd = (g(x0 + h) - g(x0)) / h
    cen = (g(x0 + h) - g(x0 - h)) / (2 * h)
    print(f"  1e-{k:02d}   {abs(fwd - exact):12.3e}"
          f"    {abs(cen - exact):12.3e}")
ad = exp(sin(Dual(x0, 1.0))).dot      # forward mode AD
print(f"AD derivative {ad:.16f}")
print(f"AD error      {abs(ad - exact):.3e}")
```

```text
     h      forward error   central error
  1e-01      7.043e-02       6.733e-03
  1e-03      6.381e-04       6.753e-07
  1e-05      6.374e-06       7.479e-11
  1e-07      6.160e-08       5.691e-10
  1e-09      1.871e-07       3.496e-08
  1e-11      1.662e-05       5.586e-06
  1e-13      1.049e-03       1.049e-03
AD derivative 1.2533807674934470
AD error      0.000e+00
```

- 유한 차분의 오차는 21장과 같은 모양이다. 전진 차분은 $`h = 10^{-7}`$ 근처에서 약 $`6 \times 10^{-8}`$, 중심 차분은 $`h = 10^{-5}`$ 근처에서 약 $`7 \times 10^{-11}`$이 최소이고, $`h`$를 더 줄이면 반올림 오차 때문에 오히려 커진다.
- 이중수로 구한 값은 손으로 미분한 식 $`\cos(1)\,e^{\sin 1}`$을 부동소수점으로 계산한 값과 정확히 같다. 이중수의 계산이 그 식과 같은 연산을 같은 순서로 하기 때문이다. 40자리 정밀도로 계산한 참값 $`1.25338076749344684\ldots`$와 비교하면 두 값의 오차는 모두 $`1.2 \times 10^{-16}`$으로, 마지막 자리의 반올림 하나 정도이다.

그림 2는 $`h`$를 연속적으로 바꾸며 그린 유한 차분의 오차와, 스텝 크기가 없는 자동 미분의 오차(점선)를 함께 보여 준다. 유한 차분의 곡선은 오른쪽의 절단 오차 구간과 왼쪽의 반올림 오차 구간이 만나는 V자 모양이고, 어떤 $`h`$를 골라도 점선에 닿지 못한다.

![그림 2. 스텝 크기에 따른 유한 차분의 오차와 자동 미분의 오차](../../images/Ch25_AD-versus-Finite-Differences.png)

*그림 2. 스텝 크기에 따른 유한 차분의 오차와 자동 미분의 오차*

정리하면, 자동 미분의 결과는 정확한 도함수 식을 부동소수점으로 계산한 것과 같다. 스텝 크기를 고를 필요가 없고, 남는 오차는 4장의 반올림 오차 분석으로 다룬다.

---

<br>

## 7. 수치 방법에서의 쓰임

앞 장들의 여러 방법은 도함수를 사용자가 따로 넘겨 주어야 했다. 6장의 Newton-Raphson법은 $`f'`$을, 12장 9.2절의 비선형 연립 방정식과 23장 5.7절의 음적 방법은 Jacobian을, 7장 10절의 최급 하강법은 기울기를 쓴다. 자동 미분은 이 도함수들을 함수 코드만으로 정확하게 계산해 준다.

### 7.1 Newton-Raphson법의 도함수

6장 5.7절의 $`f(x) = e^{-x} - x`$에 Newton-Raphson법을 적용하되, $`f'`$을 손으로 구하지 않고 이중수로 계산한다. $`x`$ 대신 $`x + 1\varepsilon`$을 넣으면 $`f(x)`$와 $`f'(x)`$를 한 번의 계산으로 함께 얻는다.

```python
def newton_ad(f, x, tol=1e-12, max_iter=50):
    """Newton-Raphson with f' from forward mode AD."""
    for i in range(1, max_iter + 1):
        y = f(Dual(x, 1.0))          # f(x) and f'(x) together
        dx = -y.val / y.dot
        x += dx
        if abs(dx) < tol:
            return x, i
    return x, max_iter

root, n = newton_ad(lambda x: exp(-x) - x, 0.0)
print(f"root = {root:.15f} after {n} iterations")
```

```text
root = 0.567143290409784 after 5 iterations
```

반복값은 6장 표 7과 같고, 다섯째 반복에서 수정량이 $`10^{-12}`$보다 작아져 멈춘다. 6장 6.1절의 할선법은 해석적 도함수를 구할 수 없을 때 도함수를 차분으로 바꾼 방법이었는데, 자동 미분을 쓰면 차분 없이 정확한 도함수로 Newton-Raphson법의 이차 수렴을 그대로 얻는다.

### 7.2 비선형 연립 방정식의 Jacobian

12장 9절의 시스템 $`f_1 = 10x - y^2 - 2`$, $`f_2 = 10y - x^2 - 3`$의 Jacobian을 3.4절처럼 열마다 전진 계산 한 번으로 구하고, 12장 9.2절의 Newton-Raphson법에 넣는다.

```python
import numpy as np

def F(x, y):
    return [10 * x - y * y - 2, 10 * y - x * x - 3]

def jacobian_fwd(F, x):
    """One forward pass per input variable (column)."""
    n = len(x)
    J = np.zeros((n, n))
    for j in range(n):
        args = [Dual(x[k], 1.0 if k == j else 0.0)
                for k in range(n)]
        J[:, j] = [fi.dot for fi in F(*args)]
    return J

print(jacobian_fwd(F, [0.2, 0.3]))
x = np.array([0.0, 0.0])
for k in range(1, 5):
    J = jacobian_fwd(F, x)
    x = x + np.linalg.solve(J, -np.array(F(*x)))
    print(f"{k}  x = {x[0]:.10f}  y = {x[1]:.10f}")
```

```text
[[10.  -0.6]
 [-0.4 10. ]]
1  x = 0.2000000000  y = 0.3000000000
2  x = 0.2092622294  y = 0.3043704892
3  x = 0.2092646679  y = 0.3043791701
4  x = 0.2092646679  y = 0.3043791701
```

$`(0.2, 0.3)`$에서의 Jacobian은 12장 9.3절에서 손으로 구한 $`\begin{bmatrix} 10 & -0.6 \\ -0.4 & 10 \end{bmatrix}`$과 같고, 반복값은 12장 표 7과 같다. 미지수가 $`n`$개이면 전진 계산 $`n`$번으로 Jacobian 전체를 얻으므로, 12장 9.2절에서 말한 편도함수 $`n^2`$개를 손으로 유도할 필요가 없다.

### 7.3 반복 알고리즘을 통과하는 미분

자동 미분은 반복문이 있는 프로그램도 그대로 미분한다. 다음 코드는 $`\sqrt{a}`$를 Newton-Raphson법($`f(s) = s^2 - a`$)으로 계산하는 반복 $`s \leftarrow (s + a/s)/2`$에 $`a = 2 + 1\varepsilon`$을 넣어, 반복의 결과를 $`a`$에 대해 미분한다.

```python
def babylonian_sqrt(a, iters):
    s = a
    for _ in range(iters):
        s = 0.5 * (s + a / s)
    return s

for iters in (1, 2, 3, 4, 5):
    r = babylonian_sqrt(Dual(2.0, 1.0), iters)
    print(f"{iters}  s = {r.val:.12f}  ds/da = {r.dot:.12f}")
print(f"exact      {2 ** 0.5:.12f}          {0.5 / 2 ** 0.5:.12f}")
```

```text
1  s = 1.500000000000  ds/da = 0.500000000000
2  s = 1.416666666667  ds/da = 0.361111111111
3  s = 1.414215686275  ds/da = 0.353565936178
4  s = 1.414213562375  ds/da = 0.353553390612
5  s = 1.414213562373  ds/da = 0.353553390593
exact      1.414213562373          0.353553390593
```

반복이 진행되면 값이 $`\sqrt{2}`$로, 도함수가 $`d\sqrt{a}/da = 1/(2\sqrt{2}) = 0.353553`$으로 함께 수렴한다. 그러나 반복 횟수가 적을 때의 도함수(1번 반복에서 0.5)는 참 도함수가 아니라 그 반복 횟수로 끊은 프로그램의 도함수이다. 자동 미분은 수학적 함수 $`\sqrt{a}`$가 아니라 그것을 근사하는 프로그램을 미분한다.

---

<br>

## 8. 자동 미분의 한계

자동 미분이 미분하는 것은 실행된 연산의 순서이므로, 프로그램과 수학적 함수가 어긋나는 곳에서는 기대와 다른 결과가 나온다.

**분기.** 조건문은 실행된 쪽의 연산만 기록된다. 다음 함수는 모든 $`x`$에서 $`x^2`$과 같은 값을 돌려주지만, $`x = 1`$에서는 상수를 돌려주는 분기를 타므로 도함수가 2가 아니라 0이 된다.

```python
def square(x):
    if x.val == 1.0:        # special case written by hand
        return Dual(1.0)    # right value, but tangent 0
    return x * x

print(square(Dual(0.999, 1.0)).dot)
print(square(Dual(1.0, 1.0)).dot)
```

```text
1.998
0.0
```

**미분 불가능한 점.** $`|x|`$의 $`x = 0`$이나 ReLU $`\max(0, x)`$의 $`x = 0`$처럼 도함수가 없는 점에서도 자동 미분은 어떤 값을 돌려준다. 예를 들어 PyTorch는 함수가 그 점에서 볼록하면 노름이 가장 작은 부분 기울기(subgradient)를 쓰고, 함수가 정의되지만 미분 불가능하면 연속성으로 값을 정하며(`sqrt`의 0에서는 `inf`가 될 수 있다), 함수가 정의되지 않으면 대개 `NaN`을 쓴다 [3]. 그래서 $`|x|`$의 0에서는 부분 기울기의 범위 $`[-1, 1]`$ 가운데 노름이 가장 작은 0을 돌려준다.

**근사의 미분.** 7.3절처럼 반복을 정해진 횟수에서 끊거나 함수를 급수의 앞부분으로 근사한 프로그램을 미분하면, 근사식의 도함수를 얻는다. 근사식의 값이 정확해도 그 도함수가 같은 정도로 정확하다는 보장은 없다.

**반올림 오차.** 자동 미분에는 절단 오차가 없지만 도함수 계산도 부동소수점 연산이므로, 4장의 반올림 오차 분석이 그대로 적용된다. 함수 계산에서 뺄셈 소거(4장 6.1절)가 일어나는 곳에서는 도함수 계산도 정확도를 잃을 수 있다.

> **주의:** 자동 미분의 결과를 처음 쓸 때는 몇 점에서 중심 차분과 비교하여 크게 어긋나지 않는지 확인하는 것이 좋다. 두 값이 중심 차분의 정확도(약 10자리) 안에서 맞으면 구현이 맞을 가능성이 높고, 크게 다르면 분기, 미분 불가능한 점, 사용자가 직접 정의한 연산의 도함수를 의심한다.

---

<br>

## 9. 라이브러리의 자동 미분

실제로는 자동 미분을 직접 구현하지 않고 라이브러리를 쓴다. 21장 9절에서 소개한 PyTorch와 JAX가 대표적이다.

**PyTorch.** PyTorch의 `autograd`는 역방향 모드를 기본으로 한다. 연산을 실행하는 동안 입력 텐서를 잎(leaf), 출력 텐서를 뿌리(root)로 하는 방향 비순환 그래프를 기록하고, `backward()`를 호출하면 뿌리에서 잎으로 그래프를 따라가며 연쇄 법칙으로 기울기를 계산한다 [3]. 그래프는 반복마다 처음부터 새로 만들어지므로 Python의 조건문과 반복문을 자유롭게 쓸 수 있다 [3]. 4.2절의 `Var`와 같은 구조이다.

```python
import torch

x = torch.tensor([2.0, 5.0], dtype=torch.float64,
                 requires_grad=True)
y = torch.log(x[0]) + x[0] * x[1] - torch.sin(x[1])
y.backward()                  # reverse mode from y
print(x.grad)
```

```text
tensor([5.5000, 1.7163], dtype=torch.float64)
```

전진 모드는 `torch.autograd.forward_ad`가 제공한다. `make_dual`이 값과 접선을 묶어 이중수와 같은 이중 텐서(dual tensor)를 만들고, `unpack_dual`이 결과에서 값과 접선을 꺼내며, 모든 전진 모드 계산은 `dual_level` 문맥 안에서 해야 한다. 이 API는 PyTorch 2.16 문서에서 베타(beta)로 표시되어 있다 [4].

```python
import torch
import torch.autograd.forward_ad as fwAD

f64 = torch.float64
x1 = torch.tensor(2.0, dtype=f64)
x2 = torch.tensor(5.0, dtype=f64)
with fwAD.dual_level():
    d1 = fwAD.make_dual(x1, torch.ones((), dtype=f64))
    y = torch.log(d1) + d1 * x2 - torch.sin(x2)
    print(fwAD.unpack_dual(y).tangent)   # dy/dx1
```

```text
tensor(5.5000, dtype=torch.float64)
```

**JAX.** JAX는 함수를 받아 함수를 돌려주는 변환으로 자동 미분을 제공한다. `jax.grad(f)`는 $`f`$의 기울기를 계산하는 함수를 돌려주고, `jax.jvp`와 `jax.vjp`는 각각 Jacobian-벡터 곱과 벡터-Jacobian 곱을 계산한다. Jacobian 전체는 `jax.jacfwd`(전진 모드)와 `jax.jacrev`(역방향 모드)로 구하며, 문서는 세로로 긴 Jacobian에는 `jacfwd`, 가로로 넓은 Jacobian에는 `jacrev`가 효율적이라고 설명한다 [2].

> **참고:** **SciPy에 도함수 넘기기.** `scipy.optimize.minimize`는 `jac`를 주지 않으면 기울기를 2점 유한 차분으로 추정하고 [5], `scipy.optimize.root`도 `jac`가 없으면 Jacobian을 수치적으로 추정한다(12장 9.4절). 자동 미분으로 구한 도함수를 `jac`로 넘기면 6절의 정확도 차이를 그대로 얻는다.

---

<br>

## 개념 적용

**T/F 점검:**

| 문장 | 판단과 근거 |
|:-----|:-----|
| 자동 미분도 유한 차분처럼 스텝 크기를 잘 골라야 정확하다. | **F.** 자동 미분은 차분을 쓰지 않으므로 스텝 크기가 없고 절단 오차도 없다(6절). |
| 출력이 하나이고 입력이 $`n`$개인 함수의 기울기는 역방향 계산 한 번으로 얻는다. | **T.** 역방향 계산 한 번이 Jacobian의 한 행을 주며, 출력이 하나이면 그 행이 기울기 전체이다(4.1절, 4.3절). |
| $`m \times n`$ Jacobian 전체를 전진 모드로 구하려면 전진 계산이 $`m`$번 필요하다. | **F.** 전진 계산 한 번이 한 열을 주므로 $`n`$번이 필요하다. $`m`$번이 필요한 것은 역방향 모드이다(3.4절, 4.3절). |
| 역방향 모드는 전진 단계의 중간값을 기록해야 하므로 메모리가 연산 수에 비례하여 늘 수 있다. | **T.** 최악의 경우 저장 공간이 연산 수에 비례하며, 체크포인팅으로 계산 시간과 맞바꾸어 줄일 수 있다(4.4절). |
| 자동 미분의 결과에는 반올림 오차가 전혀 없다. | **F.** 도함수 계산도 부동소수점 연산이므로 반올림 오차가 있다. 없는 것은 절단 오차이다(6절, 8절). |
| 같은 값을 돌려주는 두 프로그램은 자동 미분의 결과도 항상 같다. | **F.** 자동 미분은 실행된 연산을 미분하므로, 8절의 분기 예처럼 값이 같아도 도함수가 다를 수 있다. |

---

<br>

## 요약

| 개념 | 핵심 요약 |
|:-----|:------------|
| 자동 미분 | 프로그램의 기본 연산마다 도함수를 계산하고 연쇄 법칙으로 이어 붙여, 절단 오차 없이 반올림 오차만으로 도함수를 계산한다. |
| 평가 추적과 계산 그래프 | 함수를 기본 연산의 차례로 나눈 목록과, 값의 쓰임을 간선으로 나타낸 방향 비순환 그래프이다. |
| 전진 모드 | 씨앗을 정해 접선을 값과 나란히 전파하며, 한 번의 계산으로 Jacobian의 한 열 또는 Jacobian-벡터 곱을 얻는다. |
| 이중수 | $`\varepsilon^2 = 0`$인 수 $`a + b\varepsilon`$의 산술로, $`g(a + b\varepsilon) = g(a) + g'(a)\,b\,\varepsilon`$이 전진 모드를 구현한다. |
| 역방향 모드 | 전진 단계의 중간값을 기록한 뒤 수반 변수를 출력에서 입력으로 전파하며, 한 번의 계산으로 Jacobian의 한 행 또는 벡터-Jacobian 곱을 얻는다. |
| 비용 | $`m \times n`$ Jacobian에 전진 모드는 $`n\,c\,\mathrm{ops}(f)`$, 역방향 모드는 $`m\,c\,\mathrm{ops}(f)`$가 들며 $`c`$는 보통 2\~3이다. |
| 메모리 | 역방향 모드의 저장 공간은 최악의 경우 연산 수에 비례하며, 체크포인팅으로 계산 시간과 맞바꾼다. |
| 수치 방법에서의 쓰임 | Newton-Raphson법의 도함수, 비선형 연립 방정식의 Jacobian, 최적화의 기울기를 함수 코드만으로 정확하게 계산한다. |
| 한계 | 자동 미분은 수식이 아니라 실행된 프로그램을 미분하므로 분기, 미분 불가능한 점, 근사식에서 기대와 다른 도함수가 나올 수 있다. |

---

<br>

## 점검 문제

1. **전진 모드의 접선:** $`f(x_1, x_2) = x_1 x_2 + \sin x_1`$을 $`(x_1, x_2) = (0, 3)`$에서 평가 추적 $`v_1 = x_1 x_2`$, $`v_2 = \sin x_1`$, $`y = v_1 + v_2`$로 나누었다. 씨앗 $`(\dot{x}_1, \dot{x}_2) = (1, 0)`$으로 접선 $`\dot{v}_1`$, $`\dot{v}_2`$, $`\dot{y}`$를 구하라.

   <details>
   <summary>정답</summary>

   $`\dot{v}_1 = \dot{x}_1 x_2 + x_1 \dot{x}_2 = 1 \times 3 + 0 \times 0 = 3`$, $`\dot{v}_2 = \cos(x_1)\,\dot{x}_1 = 1`$, $`\dot{y} = \dot{v}_1 + \dot{v}_2 = 4`$이다. 손으로 미분한 $`\partial f/\partial x_1 = x_2 + \cos x_1 = 3 + 1`$과 같다.

   </details>

2. **이중수 계산:** $`f(x) = x^3 - 2x`$를 $`x = 2 + \varepsilon`$에서 이중수로 계산하여 $`f(2)`$와 $`f'(2)`$를 구하라.

   <details>
   <summary>정답</summary>

   $`\varepsilon^2 = 0`$이므로 $`(2 + \varepsilon)^2 = 4 + 4\varepsilon`$, $`(2 + \varepsilon)^3 = (4 + 4\varepsilon)(2 + \varepsilon) = 8 + 12\varepsilon`$이다. $`-2(2 + \varepsilon) = -4 - 2\varepsilon`$을 더하면 $`4 + 10\varepsilon`$이므로 $`f(2) = 4`$, $`f'(2) = 10`$이다. $`f'(x) = 3x^2 - 2`$에 $`x = 2`$를 넣은 값과 같다.

   </details>

3. **역방향 모드의 수반 변수:** 1번의 함수와 점에서 역방향 모드로 $`\bar{v}_1`$, $`\bar{v}_2`$, $`\bar{x}_1`$, $`\bar{x}_2`$를 구하라.

   <details>
   <summary>정답</summary>

   $`\bar{y} = 1`$에서 $`y = v_1 + v_2`$이므로 $`\bar{v}_1 = \bar{v}_2 = 1`$이다. $`x_1`$은 $`v_1`$과 $`v_2`$에 쓰였으므로 $`\bar{x}_1 = \bar{v}_1 x_2 + \bar{v}_2 \cos x_1 = 3 + 1 = 4`$이고, $`x_2`$는 $`v_1`$에만 쓰였으므로 $`\bar{x}_2 = \bar{v}_1 x_1 = 0`$이다. 한 번의 역방향 계산으로 기울기 $`(4, 0)`$ 전체를 얻는다.

   </details>

4. **모드의 선택:** (가) 가중치가 $`10^6`$개인 신경망의 손실(출력 1개)의 기울기, (나) 매개변수 2개로 정해지는 시뮬레이션이 내놓는 500개 시각의 값(출력 500개)의 Jacobian을 구할 때, 각각 어느 모드가 알맞은지 필요한 계산 횟수와 함께 답하라.

   <details>
   <summary>정답</summary>

   (가)는 역방향 모드이다. 역방향 계산 1번이면 되고, 전진 모드로는 전진 계산이 $`10^6`$번 필요하다. (나)는 전진 모드이다. 전진 계산 2번이면 되고, 역방향 모드로는 역방향 계산이 500번 필요하다. 5절의 기준대로 출력이 적으면 역방향 모드, 입력이 적으면 전진 모드가 유리하다.

   </details>

5. **스텝 크기:** 중심 차분은 $`h`$를 $`10^{-13}`$까지 줄이면 오차가 커지지만, 이중수로 구한 도함수에는 이런 현상이 없다. 그 이유를 설명하라.

   <details>
   <summary>정답</summary>

   유한 차분의 오차는 $`h`$와 함께 줄어드는 절단 오차와, 거의 같은 두 함수값의 뺄셈을 $`h`$로 나누어 커지는 반올림 오차의 합이므로 $`h`$를 줄이면 반올림 오차가 지배한다(21장 2.4절). 이중수는 차분을 쓰지 않고 각 연산의 정확한 도함수 식을 계산하므로 절단 오차가 없고 $`h`$도 없다. 남는 것은 각 연산의 반올림 오차뿐이어서, 6절의 예에서 오차가 $`1.2 \times 10^{-16}`$이었다.

   </details>

6. **반복의 미분:** 7.3절의 반복 $`s \leftarrow (s + a/s)/2`$를 $`s_0 = a`$에서 한 번만 실행하는 프로그램을 $`a = 2`$에서 자동 미분하면 0.5가 나온다. 이 값을 손으로 확인하고, 참 도함수 $`1/(2\sqrt{2}) \approx 0.354`$와 다른 이유를 설명하라.

   <details>
   <summary>정답</summary>

   한 번 반복한 결과는 $`s_1 = (a + a/a)/2 = (a + 1)/2`$이므로 $`ds_1/da = 0.5`$이다. 자동 미분은 이 프로그램, 즉 $`\sqrt{a}`$의 근사식 $`(a + 1)/2`$을 정확히 미분했다. 근사식의 도함수는 반복이 수렴해야 참 도함수에 다가가며, 7.3절에서는 4번 반복하면 0.353553으로 같아진다.

   </details>

---

<br>

## 참고 문헌

1. A. G. Baydin, B. A. Pearlmutter, A. A. Radul, and J. M. Siskind, "Automatic differentiation in machine learning: A survey," *Journal of Machine Learning Research*, vol. 18, no. 153, pp. 1-43, 2018. [Online]. Available: https://jmlr.org/papers/v18/17-468.html
2. JAX Authors, "The Autodiff Cookbook," *JAX Documentation*. [Online]. Available: https://docs.jax.dev/en/latest/notebooks/autodiff_cookbook.html
3. PyTorch Contributors, "Autograd mechanics," *PyTorch 2.16 Documentation*. [Online]. Available: https://docs.pytorch.org/docs/2.16/notes/autograd.html
4. PyTorch Contributors, "Automatic differentiation package - torch.autograd," *PyTorch 2.16 Documentation*. [Online]. Available: https://docs.pytorch.org/docs/2.16/autograd.html
5. SciPy Developers, "scipy.optimize.minimize," *SciPy Documentation*. [Online]. Available: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.minimize.html
