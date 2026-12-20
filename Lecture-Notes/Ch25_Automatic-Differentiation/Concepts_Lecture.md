# Chapter 25 — Automatic Differentiation

[Repository Guide](../../README.md) | [English](Concepts_Lecture.md) | [한국어](Concepts_Lecture.ko.md)

> **Last Updated:** 2026-12-20

> **Learning Objectives:**
> 1. Explain how symbolic, numerical, and automatic differentiation obtain derivatives and how they differ in error and cost
> 2. Write the evaluation trace and computational graph of a function and obtain partial derivatives by propagating tangents in forward mode
> 3. Implement forward mode with dual-number arithmetic and use it for Newton-Raphson and Jacobian computations
> 4. Obtain the whole gradient with one reverse sweep by propagating adjoints backward in reverse mode
> 5. Compare the cost of the two modes by the numbers of inputs and outputs and explain the memory cost of reverse mode
> 6. Explain with examples the limits that arise because automatic differentiation differentiates a program rather than a formula

---

<br>

## Table of Contents

- [1. Three Ways to Obtain Derivatives](#1-three-ways-to-obtain-derivatives)
  - [1.1 Limits of Symbolic and Numerical Differentiation](#11-limits-of-symbolic-and-numerical-differentiation)
  - [1.2 The Idea of Automatic Differentiation](#12-the-idea-of-automatic-differentiation)
- [2. Evaluation Trace and Computational Graph](#2-evaluation-trace-and-computational-graph)
- [3. Forward Mode](#3-forward-mode)
  - [3.1 Propagating Tangents](#31-propagating-tangents)
  - [3.2 Dual Numbers](#32-dual-numbers)
  - [3.3 Dual Numbers in Python](#33-dual-numbers-in-python)
  - [3.4 Jacobian-Vector Products](#34-jacobian-vector-products)
- [4. Reverse Mode](#4-reverse-mode)
  - [4.1 Propagating Adjoints Backward](#41-propagating-adjoints-backward)
  - [4.2 Reverse Mode in Python](#42-reverse-mode-in-python)
  - [4.3 Vector-Jacobian Products and Backpropagation](#43-vector-jacobian-products-and-backpropagation)
  - [4.4 Memory Cost and Checkpointing](#44-memory-cost-and-checkpointing)
- [5. Cost of the Two Modes](#5-cost-of-the-two-modes)
- [6. Accuracy Compared with Finite Differences](#6-accuracy-compared-with-finite-differences)
- [7. Uses in Numerical Methods](#7-uses-in-numerical-methods)
  - [7.1 Derivatives for the Newton-Raphson Method](#71-derivatives-for-the-newton-raphson-method)
  - [7.2 Jacobians of Nonlinear Systems](#72-jacobians-of-nonlinear-systems)
  - [7.3 Differentiating Through an Iterative Algorithm](#73-differentiating-through-an-iterative-algorithm)
- [8. Limits of Automatic Differentiation](#8-limits-of-automatic-differentiation)
- [9. Automatic Differentiation in Libraries](#9-automatic-differentiation-in-libraries)
- [Concept Applications](#concept-applications)
- [Summary](#summary)
- [Self-Check Questions](#self-check-questions)
- [References](#references)

---

<br>

## 1. Three Ways to Obtain Derivatives

There are three broad ways to obtain derivatives on a computer: **symbolic differentiation**, which transforms the formula of a function with the rules of differentiation; **numerical differentiation**, which approximates a derivative from differences of function values like the finite differences of Chapter 21; and **automatic differentiation**, the subject of this chapter.

> **Definition:** **Automatic differentiation (AD).** A method that computes the derivative of the function a program represents by computing the derivative of every elementary operation the program executes and joining them with the chain rule. It is also called algorithmic differentiation [1].

### 1.1 Limits of Symbolic and Numerical Differentiation

Symbolic differentiation gives an exact formula for the derivative, but differentiating a formula as it stands keeps duplicating the subexpressions common to $`f`$ and $`f'`$, so the length of the formula can grow exponentially. This is called **expression swell** [1]. Symbolic differentiation also takes a closed-form formula as input, so it cannot differentiate a program made of loops, conditionals, and function calls as it stands.

Numerical differentiation treats the function as a black box and uses only its values, so it applies to any program. As seen in Section 2.4 of Chapter 21, however, truncation error and roundoff error pull against each other over the step size $`h`$, so in double precision the forward difference is limited to about 8 digits and the central difference to about 10-11 digits. Cost is a problem too. To obtain the gradient of a function of $`n`$ inputs with the forward difference, the function must be evaluated once per coordinate direction, $`n + 1`$ times in all.

```math
\frac{\partial f}{\partial x_i}(\mathbf{x}) \approx \frac{f(\mathbf{x} + h\mathbf{e}_i) - f(\mathbf{x})}{h}, \qquad i = 1, \ldots, n
```

In models with millions of parameters or more, such as neural networks, this $`O(n)`$ cost is the main obstacle that makes numerical differentiation unusable [1].

### 1.2 The Idea of Automatic Differentiation

Any program ultimately executes elementary operations such as addition, multiplication, $`\sin`$, $`\exp`$, and $`\ln`$ one after another. The derivative of each elementary operation is known in advance, so computing the value of that derivative alongside each intermediate value while the program runs, and joining the values with the chain rule, gives the derivative of the whole program. Automatic differentiation handles only numerical values and builds no formula, so it has no expression swell, and it uses no differences, so it has no truncation error. The only error left is the floating-point rounding of each operation.

> **[Calculus]** **The multivariable chain rule.** If $`y`$ depends on $`x`$ through intermediate variables $`u_1, \ldots, u_k`$, then $`\dfrac{\partial y}{\partial x} = \sum_{j=1}^{k} \dfrac{\partial y}{\partial u_j}\dfrac{\partial u_j}{\partial x}`$. The two modes of automatic differentiation differ in whether this chain of products is computed from the input side (forward mode) or from the output side (reverse mode).

| Method | Input | Error of the derivative | Cost of the gradient of a function of $`n`$ inputs |
|:-----|:-----|:-----|:-----|
| Symbolic differentiation | Closed-form formula | None (the formula is exact) | Depends on the degree of expression swell |
| Numerical differentiation (forward difference) | Function values | Truncation and roundoff error | $`n + 1`$ function evaluations |
| Automatic differentiation | Program | Roundoff error only | $`n`$ sweeps in forward mode, 1 sweep in reverse mode (Section 5) |

*Table 1. Comparison of three ways to obtain derivatives*

---

<br>

## 2. Evaluation Trace and Computational Graph

This chapter uses the following function as its example throughout [1].

```math
y = f(x_1, x_2) = \ln x_1 + x_1 x_2 - \sin x_2, \qquad (x_1, x_2) = (2, 5)
```

> **Definition:** **Evaluation trace.** A list that breaks the computation of a function into single elementary operations and records the result of each in an intermediate variable $`v_i`$, in execution order.

Table 2 is the evaluation trace of this function. Each row is one elementary operation, and executing the rows from top to bottom gives the function value $`y = 11.652`$.

| Intermediate variable | Operation | Value |
|:-----|:-----|-----:|
| $`v_1`$ | $`\ln x_1`$ | 0.693 |
| $`v_2`$ | $`x_1 x_2`$ | 10.000 |
| $`v_3`$ | $`\sin x_2`$ | -0.959 |
| $`v_4`$ | $`v_1 + v_2`$ | 10.693 |
| $`v_5`$ | $`v_4 - v_3`$ | 11.652 |
| $`y`$ | $`v_5`$ | 11.652 |

*Table 2. Evaluation trace of the example function*

> **Definition:** **Computational graph.** A directed acyclic graph whose nodes are the inputs and intermediate variables of an evaluation trace and whose directed edges represent the relation "this value is used as an input of that operation."

Figure 1 is the computational graph of Table 2. The input $`x_1`$ is used in the two operations $`v_1`$ and $`v_2`$, and $`x_2`$ in the two operations $`v_2`$ and $`v_3`$, so two edges leave each of them. When a variable is used in several places, the derivative with respect to that variable is the sum of the contributions of the paths. This is the sum in the chain rule.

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

*Figure 1. Computational graph of the example function*

---

<br>

## 3. Forward Mode

### 3.1 Propagating Tangents

> **Definition:** **Tangent.** In forward mode, the rate $`\dot{v}_i`$ at which an intermediate variable $`v_i`$ changes in a chosen input direction. When the partial derivative with respect to the input $`x_1`$ is sought, $`\dot{v}_i = \partial v_i / \partial x_1`$.

**Forward mode** computes the tangent of each row of the evaluation trace together with the row itself. If $`v_i = \phi(v_j, v_k)`$, the chain rule gives the following.

```math
\dot{v}_i = \frac{\partial \phi}{\partial v_j}\dot{v}_j + \frac{\partial \phi}{\partial v_k}\dot{v}_k
```

Setting the tangents of the inputs to $`\dot{x}_1 = 1`$, $`\dot{x}_2 = 0`$ (this choice is called the **seed**) makes every $`\dot{v}_i`$ the partial derivative with respect to $`x_1`$, and the last $`\dot{y}`$ is $`\partial y / \partial x_1`$. Table 3 attaches the tangent to each row of Table 2.

| Intermediate variable | Value | Tangent | Value of the tangent |
|:-----|-----:|:-----|-----:|
| $`v_1 = \ln x_1`$ | 0.693 | $`\dot{v}_1 = \dot{x}_1 / x_1`$ | 0.5 |
| $`v_2 = x_1 x_2`$ | 10.000 | $`\dot{v}_2 = \dot{x}_1 x_2 + x_1 \dot{x}_2`$ | 5 |
| $`v_3 = \sin x_2`$ | -0.959 | $`\dot{v}_3 = \cos(x_2)\,\dot{x}_2`$ | 0 |
| $`v_4 = v_1 + v_2`$ | 10.693 | $`\dot{v}_4 = \dot{v}_1 + \dot{v}_2`$ | 5.5 |
| $`v_5 = v_4 - v_3`$ | 11.652 | $`\dot{v}_5 = \dot{v}_4 - \dot{v}_3`$ | 5.5 |

*Table 3. Forward-mode tangents computed with the seed (1, 0)*

Therefore $`\partial y / \partial x_1 = 5.5`$, the same as $`1/x_1 + x_2 = 0.5 + 5`$ obtained by hand. To obtain $`\partial y / \partial x_2`$, the seed must be changed to $`(0, 1)`$ and the forward sweep run once more. That is, one forward sweep gives the derivatives of all outputs with respect to one input. Since function values and tangents are computed side by side in the same order, no separate storage of intermediate values is needed.

### 3.2 Dual Numbers

Forward mode is expressed concisely by the arithmetic of dual numbers [1].

> **Definition:** **Dual number.** A number of the form $`a + b\varepsilon`$, where $`a, b`$ are real and $`\varepsilon`$ is a symbol with $`\varepsilon \neq 0`$ but $`\varepsilon^2 = 0`$. $`a`$ is called the value (primal) and $`b`$ the tangent.

Since $`\varepsilon^2 = 0`$, addition and multiplication are as follows.

```math
(a + b\varepsilon) + (c + d\varepsilon) = (a + c) + (b + d)\varepsilon, \qquad (a + b\varepsilon)(c + d\varepsilon) = ac + (ad + bc)\varepsilon
```

The $`\varepsilon`$ coefficient $`ad + bc`$ of the product has the same form as the product rule of differentiation. For a smooth function $`g`$, every term of order $`\varepsilon^2`$ and higher in the Taylor expansion vanishes, so it is defined as follows.

```math
g(a + b\varepsilon) = g(a) + g'(a)\,b\,\varepsilon
```

Applying this rule twice gives $`h(g(a + \varepsilon)) = h(g(a)) + h'(g(a))\,g'(a)\,\varepsilon`$, so the $`\varepsilon`$ coefficient is the derivative of the composition. Therefore, running a program with $`x = a + 1\varepsilon`$ makes the $`\varepsilon`$ coefficient of the result equal to $`f'(a)`$.

For example, evaluating $`f(x) = x^2 + 3x`$ at $`x = 2 + \varepsilon`$ gives $`(2 + \varepsilon)^2 + 3(2 + \varepsilon) = 4 + 4\varepsilon + 6 + 3\varepsilon = 10 + 7\varepsilon`$, so $`f(2) = 10`$ and $`f'(2) = 7`$.

Dual numbers have a structure similar to complex numbers, with $`\varepsilon^2 = 0`$ in place of $`i^2 = -1`$. Just as a computer stores a complex number as a pair of reals, it stores a dual number as the pair (value, tangent) [1].

### 3.3 Dual Numbers in Python

Redefining the arithmetic operators with Python's special methods (Section 9 of the Chapter 3 lab) lets the same function code compute derivatives when given dual numbers instead of reals. Implementing automatic differentiation by redefining operators in this way is called **operator overloading** [1].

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

- Each operation computes the tangent from the differentiation rule of that operation together with the value. Division uses the quotient rule $`(u/w)' = (u' - (u/w)\,w')/w`$.
- An operation with a constant converts the constant into a dual number with tangent 0.
- `log`, `sin`, and `exp` transcribe $`g(a + b\varepsilon) = g(a) + g'(a)\,b\,\varepsilon`$ directly.

Doing the computation of Table 3 with this class gives the following.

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

To obtain the two partial derivatives, the function was run twice with different seeds. $`\partial y/\partial x_2 = x_1 - \cos x_2 = 2 - 0.283662 = 1.716338`$, which agrees with the hand computation.

### 3.4 Jacobian-Vector Products

For a function with several outputs $`\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^m`$, setting the seed to $`\dot{\mathbf{x}} = \mathbf{e}_j`$ makes one forward sweep give the $`j`$-th column $`\partial \mathbf{f}/\partial x_j`$ of the Jacobian matrix. The whole $`m \times n`$ Jacobian therefore needs $`n`$ forward sweeps [1].

> **Definition:** **Jacobian-vector product (JVP).** The product $`J\mathbf{r}`$ of a Jacobian matrix $`J`$ and a vector $`\mathbf{r}`$.

Setting the seed to an arbitrary vector $`\dot{\mathbf{x}} = \mathbf{r}`$ makes the result of one forward sweep equal to $`J\mathbf{r}`$, because the chain rule is linear in the tangents. Only the product is obtained without forming $`J`$, so this is a matrix-free computation [1]. When there is one output, $`J\mathbf{r} = \nabla f \cdot \mathbf{r}`$ is the directional derivative of Section 10.1 of Chapter 7.

---

<br>

## 4. Reverse Mode

### 4.1 Propagating Adjoints Backward

> **Definition:** **Adjoint.** In reverse mode, the value $`\bar{v}_i = \partial y / \partial v_i`$ that measures how sensitive the output $`y`$ is to changes in the intermediate variable $`v_i`$.

**Reverse mode** consists of two phases. It first executes the evaluation trace from top to bottom, recording the intermediate values (the forward phase), and then starts from $`\bar{y} = 1`$ and climbs the trace from bottom to top, computing the adjoints (the reverse phase). If $`v_j`$ was used as an input of several operations, the chain rule gives the following.

```math
\bar{v}_j = \sum_{i:\, v_j \to v_i} \bar{v}_i \, \frac{\partial v_i}{\partial v_j}
```

The sum runs over all edges leaving $`v_j`$ in Figure 1. Table 4 is the reverse phase of the example function.

| Step | Adjoint | Computation | Value |
|-----:|:-----|:-----|-----:|
| 1 | $`\bar{v}_5`$ | $`\bar{y}`$ | 1 |
| 2 | $`\bar{v}_4`$ | $`\bar{v}_5 \cdot 1`$ | 1 |
| 3 | $`\bar{v}_3`$ | $`\bar{v}_5 \cdot (-1)`$ | -1 |
| 4 | $`\bar{v}_2`$ | $`\bar{v}_4 \cdot 1`$ | 1 |
| 5 | $`\bar{v}_1`$ | $`\bar{v}_4 \cdot 1`$ | 1 |
| 6 | $`\bar{x}_2`$ | $`\bar{v}_2 x_1 + \bar{v}_3 \cos x_2`$ | 1.716 |
| 7 | $`\bar{x}_1`$ | $`\bar{v}_1 / x_1 + \bar{v}_2 x_2`$ | 5.5 |

*Table 4. Reverse phase of the example function*

Since $`x_2`$ is used in both $`v_2`$ and $`v_3`$, the contributions of the two paths, $`1 \times 2 = 2`$ and $`(-1) \times \cos 5 = -0.284`$, are added. One reverse phase gave both $`\partial y/\partial x_1 = 5.5`$ and $`\partial y/\partial x_2 = 1.716`$. The greatest advantage of reverse mode is that, when there is one output, one reverse sweep gives the whole gradient however many inputs there are.

> **Key Point:** One sweep of forward mode gives the derivatives of all outputs with respect to one input, and one sweep of reverse mode gives the derivatives of one output with respect to all inputs.

### 4.2 Reverse Mode in Python

To implement reverse mode, the inputs and the local derivative $`\partial v_i / \partial v_j`$ of each operation must be recorded during the forward phase. The following code builds a small computational graph in which each node remembers pairs of a parent node and a local derivative, and `backward` climbs the graph from the output toward the inputs, accumulating the adjoints.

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

- `visit` searches the graph depth first and puts the nodes into `order` so that every node comes after its input nodes (topological order).
- The reverse phase walks `order` backward and adds the contribution of each edge with `p.bar += v.bar * d`. This `+=` is the sum in the formula of Section 4.1.
- One forward sweep and one reverse sweep gave both partial derivatives. The forward mode of Section 3.3 ran the function twice to obtain the same result.

> **[Algorithms]** **Topological sort.** Arranging the nodes of a directed acyclic graph in a line so that every edge points from an earlier node to a later node. It can be obtained from the order in which a depth-first search finishes its nodes. Only when the reverse phase follows this order backward have the contributions of all edges leaving a node been added before the adjoint of that node is used.

### 4.3 Vector-Jacobian Products and Backpropagation

> **Definition:** **Vector-Jacobian product (VJP).** The product $`\mathbf{r}^{\mathsf{T}} J`$ of a vector $`\mathbf{r}`$ and a Jacobian matrix $`J`$, that is, $`J^{\mathsf{T}}\mathbf{r}`$.

For $`\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^m`$, setting the adjoint of the outputs to $`\bar{\mathbf{y}} = \mathbf{r}`$ and running one reverse sweep gives $`J^{\mathsf{T}}\mathbf{r}`$ [1]. When $`\mathbf{r} = \mathbf{e}_i`$ the result is the $`i`$-th row of the Jacobian, so the whole $`m \times n`$ Jacobian needs $`m`$ reverse sweeps.

> **[Deep Learning]** **Backpropagation.** Backpropagation is reverse mode applied to the error of a neural network viewed as a function of its weights. That is, backpropagation is a special case of reverse-mode automatic differentiation [1]. There is one output (the loss) and a great many inputs (the weights), so reverse mode is the right choice.

### 4.4 Memory Cost and Checkpointing

The reverse phase uses the intermediate values of the forward phase (values needed by local derivatives, such as $`x_1`$ and $`\cos x_2`$) in reverse order, so all of them must be recorded during the forward phase. This record is called the **tape**, and the storage it needs grows, in the worst case, in proportion to the number of operations the function executes [1]. The JAX documentation likewise explains that the memory of reverse mode grows with the depth of the computation, while the memory of forward mode is independent of the depth [2].

**Checkpointing** stores the values at only some points (checkpoints) instead of the whole tape and, when the reverse phase needs an intermediate value, recovers it by re-running the forward computation from the nearest checkpoint. It is a trade that spends a little more computation time to reduce memory, and it matters when training large models on GPUs with limited memory [1].

> **Caution:** Saying that reverse mode is fast refers to the operation count. Differentiating a simulation with many iterations or a long time series in reverse mode can become impossible because of memory proportional to the number of operations, so checkpointing or forward mode should be considered as well.

---

<br>

## 5. Cost of the Two Modes

If $`\mathrm{ops}(f)`$ denotes the operation count of one evaluation of a function $`\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^m`$, the time to obtain the $`m \times n`$ Jacobian is $`n\,c\,\mathrm{ops}(f)`$ in forward mode and $`m\,c\,\mathrm{ops}(f)`$ in reverse mode. Here $`c`$ is a constant guaranteed to satisfy $`c < 6`$ and typically about 2-3 [1]. The JAX documentation likewise describes the cost of one JVP or VJP as about 3 times that of evaluating the function [2].

| Method | Gradient ($`m = 1`$) | Jacobian ($`m \times n`$) | Error of the derivative | Extra memory |
|:-----|:-----|:-----|:-----|:-----|
| Forward difference | $`n + 1`$ function evaluations | $`n + 1`$ function evaluations | Truncation and roundoff, about 8 digits | Almost none |
| Central difference | $`2n`$ function evaluations | $`2n`$ function evaluations | Truncation and roundoff, about 10-11 digits | Almost none |
| Forward mode | $`n`$ forward sweeps | $`n`$ forward sweeps | Roundoff only | Independent of the depth of the computation |
| Reverse mode | 1 reverse sweep | $`m`$ reverse sweeps | Roundoff only | May grow with the number of operations |

*Table 5. Cost and error of finite differences and automatic differentiation*

The criterion for choosing a mode in Table 5 is the number of inputs and outputs. Forward mode is efficient for tall Jacobians, with more outputs than inputs, and reverse mode for wide Jacobians, with more inputs than outputs [2]. For the gradient of a function with one output, such as an optimization objective or the loss of a neural network, reverse mode is the right choice. Conversely, when there are few inputs and many outputs, as in the sensitivity of a whole simulation result to one parameter, forward mode is the right choice.

The two modes can also be combined. Applying reverse mode to code that computes the directional derivative $`\nabla f \cdot \mathbf{v}`$ in forward mode gives $`H\mathbf{v}`$ at $`O(n)`$ cost without forming the $`n \times n`$ Hessian matrix. This makes Newton-type methods (Section 11.3 of Chapter 7) usable for large problems [1].

---

<br>

## 6. Accuracy Compared with Finite Differences

This section repeats the experiment of Section 2.4 of Chapter 21 for the derivative $`g'(1) = \cos(1)\,e^{\sin 1}`$ of $`g(x) = e^{\sin x}`$ and compares it with the value obtained from the dual numbers of Section 3.3. `Dual`, `sin`, and `exp` in this code are those of Section 3.3.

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

- The error of the finite differences has the same shape as in Chapter 21. The forward difference reaches its minimum of about $`6 \times 10^{-8}`$ near $`h = 10^{-7}`$ and the central difference its minimum of about $`7 \times 10^{-11}`$ near $`h = 10^{-5}`$, and reducing $`h`$ further makes the error grow because of roundoff.
- The value from the dual numbers is exactly the floating-point value of the hand-derived formula $`\cos(1)\,e^{\sin 1}`$, because the dual-number computation performs the same operations in the same order as that formula. Compared with the true value $`1.25338076749344684\ldots`$ computed to 40 digits, both values have an error of $`1.2 \times 10^{-16}`$, about one rounding in the last digit.

Figure 2 shows the error of the finite differences, drawn with $`h`$ varied continuously, together with the error of automatic differentiation, which has no step size (dashed line). The finite-difference curves are V-shaped, where the truncation-error region on the right meets the roundoff-error region on the left, and no choice of $`h`$ reaches the dashed line.

![Figure 2. Error of finite differences versus step size and error of automatic differentiation](../../images/Ch25_AD-versus-Finite-Differences.png)

*Figure 2. Error of finite differences versus step size and error of automatic differentiation*

In short, the result of automatic differentiation is the same as evaluating the exact derivative formula in floating point. There is no step size to choose, and the remaining error is handled by the roundoff analysis of Chapter 4.

---

<br>

## 7. Uses in Numerical Methods

Many methods of the earlier chapters required the user to supply derivatives separately. The Newton-Raphson method of Chapter 6 uses $`f'`$, the nonlinear systems of Section 9.2 of Chapter 12 and the implicit methods of Section 5.7 of Chapter 23 use Jacobians, and the steepest descent method of Section 10 of Chapter 7 uses gradients. Automatic differentiation computes these derivatives exactly from the function code alone.

### 7.1 Derivatives for the Newton-Raphson Method

The Newton-Raphson method is applied to $`f(x) = e^{-x} - x`$ of Section 5.7 of Chapter 6, but $`f'`$ is computed with dual numbers instead of by hand. Passing $`x + 1\varepsilon`$ in place of $`x`$ gives $`f(x)`$ and $`f'(x)`$ together in one evaluation.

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

The iterates are the same as in Table 7 of Chapter 6, and the iteration stops at the fifth step, when the correction falls below $`10^{-12}`$. The secant method of Section 6.1 of Chapter 6 replaced the derivative with a difference for when the analytic derivative is unavailable; with automatic differentiation, the quadratic convergence of the Newton-Raphson method is kept with an exact derivative and no difference.

### 7.2 Jacobians of Nonlinear Systems

The Jacobian of the system $`f_1 = 10x - y^2 - 2`$, $`f_2 = 10y - x^2 - 3`$ of Section 9 of Chapter 12 is obtained with one forward sweep per column as in Section 3.4 and passed to the Newton-Raphson method of Section 9.2 of Chapter 12.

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

The Jacobian at $`(0.2, 0.3)`$ equals $`\begin{bmatrix} 10 & -0.6 \\ -0.4 & 10 \end{bmatrix}`$ obtained by hand in Section 9.3 of Chapter 12, and the iterates are the same as in Table 7 of Chapter 12. With $`n`$ unknowns, $`n`$ forward sweeps give the whole Jacobian, so the $`n^2`$ partial derivatives mentioned in Section 9.2 of Chapter 12 need not be derived by hand.

### 7.3 Differentiating Through an Iterative Algorithm

Automatic differentiation differentiates programs with loops as they stand. The following code passes $`a = 2 + 1\varepsilon`$ to the iteration $`s \leftarrow (s + a/s)/2`$, which computes $`\sqrt{a}`$ by the Newton-Raphson method ($`f(s) = s^2 - a`$), and differentiates the result of the iteration with respect to $`a`$.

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

As the iteration proceeds, the value converges to $`\sqrt{2}`$ and the derivative to $`d\sqrt{a}/da = 1/(2\sqrt{2}) = 0.353553`$ together. With few iterations, however, the derivative (0.5 after one iteration) is not the true derivative but the derivative of the program cut off at that number of iterations. Automatic differentiation differentiates not the mathematical function $`\sqrt{a}`$ but the program that approximates it.

---

<br>

## 8. Limits of Automatic Differentiation

What automatic differentiation differentiates is the sequence of executed operations, so it gives unexpected results where the program and the mathematical function disagree.

**Branches.** A conditional records only the operations of the branch taken. The following function returns the same value as $`x^2`$ for every $`x`$, but at $`x = 1`$ it takes the branch that returns a constant, so the derivative is 0 instead of 2.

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

**Non-differentiable points.** Even at points where no derivative exists, such as $`x = 0`$ of $`|x|`$ or $`x = 0`$ of the ReLU $`\max(0, x)`$, automatic differentiation returns some value. For example, PyTorch uses the subgradient of minimum norm if the function is convex at the point, defines the value by continuity if the function is defined but not differentiable (it can be `inf` at 0 of `sqrt`), and mostly uses `NaN` if the function is undefined [3]. So at 0 of $`|x|`$ it returns 0, the element of minimum norm in the range of subgradients $`[-1, 1]`$.

**Differentiating approximations.** Differentiating a program that cuts an iteration off after a fixed number of steps, as in Section 7.3, or that approximates a function by the first terms of a series gives the derivative of the approximation. Even when the value of the approximation is accurate, there is no guarantee that its derivative is equally accurate.

**Roundoff error.** Automatic differentiation has no truncation error, but the derivative computation is floating-point arithmetic too, so the roundoff analysis of Chapter 4 applies as it stands. Where the function computation suffers subtractive cancellation (Section 6.1 of Chapter 4), the derivative computation can lose accuracy as well.

> **Caution:** When first using a result of automatic differentiation, it is good practice to compare it with the central difference at a few points and check that they do not disagree badly. If the two values agree within the accuracy of the central difference (about 10 digits), the implementation is probably right; if they differ greatly, suspect branches, non-differentiable points, and the derivatives of operations the user defined directly.

---

<br>

## 9. Automatic Differentiation in Libraries

In practice, automatic differentiation is not implemented by hand but taken from a library. PyTorch and JAX, introduced in Section 9 of Chapter 21, are the leading examples.

**PyTorch.** PyTorch's `autograd` uses reverse mode by default. While the operations run, it records a directed acyclic graph whose leaves are the input tensors and whose roots are the output tensors, and calling `backward()` traces the graph from the roots to the leaves and computes the gradients with the chain rule [3]. The graph is recreated from scratch at every iteration, so Python's conditionals and loops can be used freely [3]. This is the same structure as `Var` in Section 4.2.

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

Forward mode is provided by `torch.autograd.forward_ad`. `make_dual` combines a value and a tangent into a dual tensor, the counterpart of a dual number, `unpack_dual` extracts the value and the tangent from a result, and all forward-mode computation must take place inside the `dual_level` context. This API is marked beta in the PyTorch 2.16 documentation [4].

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

**JAX.** JAX provides automatic differentiation as transformations that take a function and return a function. `jax.grad(f)` returns a function that computes the gradient of $`f`$, and `jax.jvp` and `jax.vjp` compute Jacobian-vector and vector-Jacobian products, respectively. Whole Jacobians are obtained with `jax.jacfwd` (forward mode) and `jax.jacrev` (reverse mode), and the documentation explains that `jacfwd` is efficient for tall Jacobians and `jacrev` for wide ones [2].

> **Note:** **Passing derivatives to SciPy.** Without `jac`, `scipy.optimize.minimize` estimates the gradient with a 2-point finite difference [5], and `scipy.optimize.root` likewise estimates the Jacobian numerically (Section 9.4 of Chapter 12). Passing a derivative obtained by automatic differentiation as `jac` brings the accuracy difference of Section 6 with it.

---

<br>

## Concept Applications

**True/False Check:**

| Statement | Judgment and Reason |
|:-----|:-----|
| Like finite differences, automatic differentiation is accurate only with a well-chosen step size. | **F.** Automatic differentiation uses no differences, so it has no step size and no truncation error (Section 6). |
| The gradient of a function with one output and $`n`$ inputs is obtained with one reverse sweep. | **T.** One reverse sweep gives one row of the Jacobian, and with one output that row is the whole gradient (Sections 4.1 and 4.3). |
| Obtaining a whole $`m \times n`$ Jacobian in forward mode needs $`m`$ forward sweeps. | **F.** One forward sweep gives one column, so $`n`$ sweeps are needed. It is reverse mode that needs $`m`$ sweeps (Sections 3.4 and 4.3). |
| Reverse mode must record the intermediate values of the forward phase, so its memory can grow with the number of operations. | **T.** In the worst case the storage is proportional to the number of operations, and checkpointing can reduce it in exchange for computation time (Section 4.4). |
| The result of automatic differentiation has no roundoff error at all. | **F.** The derivative computation is floating-point arithmetic too, so it has roundoff error. What it lacks is truncation error (Sections 6 and 8). |
| Two programs that return the same values always give the same automatic derivatives. | **F.** Automatic differentiation differentiates the executed operations, so the derivatives can differ even when the values agree, as in the branch example of Section 8. |

---

<br>

## Summary

| Concept | Key Summary |
|:------|:------------|
| Automatic differentiation | It computes the derivative of every elementary operation of a program and joins them with the chain rule, obtaining derivatives with roundoff error only and no truncation error. |
| Evaluation trace and computational graph | They are the list of a function broken into a sequence of elementary operations and the directed acyclic graph whose edges show where each value is used. |
| Forward mode | It chooses a seed and propagates tangents alongside values, obtaining one column of the Jacobian or a Jacobian-vector product per sweep. |
| Dual numbers | The arithmetic of numbers $`a + b\varepsilon`$ with $`\varepsilon^2 = 0`$, with $`g(a + b\varepsilon) = g(a) + g'(a)\,b\,\varepsilon`$, implements forward mode. |
| Reverse mode | It records the intermediate values of the forward phase and then propagates adjoints from the output to the inputs, obtaining one row of the Jacobian or a vector-Jacobian product per sweep. |
| Cost | An $`m \times n`$ Jacobian costs $`n\,c\,\mathrm{ops}(f)`$ in forward mode and $`m\,c\,\mathrm{ops}(f)`$ in reverse mode, where $`c`$ is typically 2-3. |
| Memory | The storage of reverse mode is proportional to the number of operations in the worst case, and checkpointing trades it for computation time. |
| Uses in numerical methods | It computes the derivative for the Newton-Raphson method, the Jacobian of a nonlinear system, and the gradient for optimization exactly from the function code alone. |
| Limits | Automatic differentiation differentiates the executed program rather than a formula, so branches, non-differentiable points, and approximations can give unexpected derivatives. |

---

<br>

## Self-Check Questions

1. **Forward-mode tangents:** $`f(x_1, x_2) = x_1 x_2 + \sin x_1`$ at $`(x_1, x_2) = (0, 3)`$ is broken into the evaluation trace $`v_1 = x_1 x_2`$, $`v_2 = \sin x_1`$, $`y = v_1 + v_2`$. With the seed $`(\dot{x}_1, \dot{x}_2) = (1, 0)`$, find the tangents $`\dot{v}_1`$, $`\dot{v}_2`$, and $`\dot{y}`$.

   <details>
   <summary>Answer</summary>

   $`\dot{v}_1 = \dot{x}_1 x_2 + x_1 \dot{x}_2 = 1 \times 3 + 0 \times 0 = 3`$, $`\dot{v}_2 = \cos(x_1)\,\dot{x}_1 = 1`$, and $`\dot{y} = \dot{v}_1 + \dot{v}_2 = 4`$. This agrees with $`\partial f/\partial x_1 = x_2 + \cos x_1 = 3 + 1`$ obtained by hand.

   </details>

2. **Dual-number computation:** Evaluate $`f(x) = x^3 - 2x`$ with dual numbers at $`x = 2 + \varepsilon`$ to find $`f(2)`$ and $`f'(2)`$.

   <details>
   <summary>Answer</summary>

   Since $`\varepsilon^2 = 0`$, $`(2 + \varepsilon)^2 = 4 + 4\varepsilon`$ and $`(2 + \varepsilon)^3 = (4 + 4\varepsilon)(2 + \varepsilon) = 8 + 12\varepsilon`$. Adding $`-2(2 + \varepsilon) = -4 - 2\varepsilon`$ gives $`4 + 10\varepsilon`$, so $`f(2) = 4`$ and $`f'(2) = 10`$. This equals $`f'(x) = 3x^2 - 2`$ at $`x = 2`$.

   </details>

3. **Reverse-mode adjoints:** For the function and point of Question 1, find $`\bar{v}_1`$, $`\bar{v}_2`$, $`\bar{x}_1`$, and $`\bar{x}_2`$ in reverse mode.

   <details>
   <summary>Answer</summary>

   From $`\bar{y} = 1`$ and $`y = v_1 + v_2`$, $`\bar{v}_1 = \bar{v}_2 = 1`$. Since $`x_1`$ is used in $`v_1`$ and $`v_2`$, $`\bar{x}_1 = \bar{v}_1 x_2 + \bar{v}_2 \cos x_1 = 3 + 1 = 4`$, and since $`x_2`$ is used only in $`v_1`$, $`\bar{x}_2 = \bar{v}_1 x_1 = 0`$. One reverse sweep gives the whole gradient $`(4, 0)`$.

   </details>

4. **Choosing a mode:** For (a) the gradient of the loss (1 output) of a neural network with $`10^6`$ weights and (b) the Jacobian of the values at 500 times (500 outputs) produced by a simulation determined by 2 parameters, state which mode is appropriate in each case, with the number of sweeps needed.

   <details>
   <summary>Answer</summary>

   (a) Reverse mode. One reverse sweep suffices, while forward mode would need $`10^6`$ forward sweeps. (b) Forward mode. Two forward sweeps suffice, while reverse mode would need 500 reverse sweeps. As the criterion of Section 5 says, reverse mode wins when there are few outputs and forward mode wins when there are few inputs.

   </details>

5. **Step size:** The error of the central difference grows when $`h`$ is reduced to $`10^{-13}`$, but the derivative obtained from dual numbers shows no such behavior. Explain why.

   <details>
   <summary>Answer</summary>

   The error of a finite difference is the sum of the truncation error, which shrinks with $`h`$, and the roundoff error, which grows because the subtraction of two nearly equal function values is divided by $`h`$, so roundoff dominates as $`h`$ shrinks (Section 2.4 of Chapter 21). Dual numbers use no differences and evaluate the exact derivative formula of each operation, so there is no truncation error and no $`h`$ at all. Only the roundoff error of each operation remains, which is why the error in the example of Section 6 was $`1.2 \times 10^{-16}`$.

   </details>

6. **Differentiating an iteration:** Automatic differentiation at $`a = 2`$ of a program that runs the iteration $`s \leftarrow (s + a/s)/2`$ of Section 7.3 only once from $`s_0 = a`$ gives 0.5. Check this value by hand and explain why it differs from the true derivative $`1/(2\sqrt{2}) \approx 0.354`$.

   <details>
   <summary>Answer</summary>

   The result of one iteration is $`s_1 = (a + a/a)/2 = (a + 1)/2`$, so $`ds_1/da = 0.5`$. Automatic differentiation differentiated this program exactly, that is, the approximation $`(a + 1)/2`$ of $`\sqrt{a}`$. The derivative of the approximation approaches the true derivative only as the iteration converges, and in Section 7.3 it agrees with 0.353553 after 4 iterations.

   </details>

---

<br>

## References

1. A. G. Baydin, B. A. Pearlmutter, A. A. Radul, and J. M. Siskind, "Automatic differentiation in machine learning: A survey," *Journal of Machine Learning Research*, vol. 18, no. 153, pp. 1-43, 2018. [Online]. Available: https://jmlr.org/papers/v18/17-468.html
2. JAX Authors, "The Autodiff Cookbook," *JAX Documentation*. [Online]. Available: https://docs.jax.dev/en/latest/notebooks/autodiff_cookbook.html
3. PyTorch Contributors, "Autograd mechanics," *PyTorch 2.16 Documentation*. [Online]. Available: https://docs.pytorch.org/docs/2.16/notes/autograd.html
4. PyTorch Contributors, "Automatic differentiation package - torch.autograd," *PyTorch 2.16 Documentation*. [Online]. Available: https://docs.pytorch.org/docs/2.16/autograd.html
5. SciPy Developers, "scipy.optimize.minimize," *SciPy Documentation*. [Online]. Available: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.minimize.html
