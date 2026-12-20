# Chapter 26 — Gradient Descent Variants and Quasi-Newton Methods

[Repository Guide](../../README.md) | [English](Concepts_Lecture.md) | [한국어](Concepts_Lecture.ko.md)

> **Last Updated:** 2026-12-20

> **Learning Objectives:**
> 1. Express the convergence condition and convergence rate of fixed-step gradient descent on a quadratic function through the eigenvalues and condition number of the Hessian matrix
> 2. Explain the meaning of the Armijo condition and the curvature condition and implement backtracking line search
> 3. Write the update rules of the heavy ball method and Nesterov's accelerated gradient method and explain why the required number of iterations grows with the square root of the condition number
> 4. Write the update rules of mini-batch stochastic gradient descent and Adam and explain the roles of learning rate schedules and bias correction
> 5. Derive the properties of the BFGS update from the secant condition and explain how L-BFGS computes the search direction without a matrix
> 6. Compare optimization methods by interpreting `nit`, `nfev`, and `njev` in the result of SciPy `minimize`

---

<br>

## Table of Contents

- [1. Gradient Descent and the Condition Number](#1-gradient-descent-and-the-condition-number)
  - [1.1 Quadratic Model and Fixed-Step Update](#11-quadratic-model-and-fixed-step-update)
  - [1.2 Convergence Condition and Convergence Rate](#12-convergence-condition-and-convergence-rate)
  - [1.3 Gradient Flow and the Forward Euler Method](#13-gradient-flow-and-the-forward-euler-method)
  - [1.4 Iteration Counts for Different Step Sizes](#14-iteration-counts-for-different-step-sizes)
- [2. Inexact Line Search](#2-inexact-line-search)
  - [2.1 Cost of Exact Line Search](#21-cost-of-exact-line-search)
  - [2.2 Armijo Condition and Backtracking Line Search](#22-armijo-condition-and-backtracking-line-search)
  - [2.3 Curvature Condition and Wolfe Conditions](#23-curvature-condition-and-wolfe-conditions)
  - [2.4 Worked Example of Backtracking Line Search](#24-worked-example-of-backtracking-line-search)
- [3. Momentum and Acceleration](#3-momentum-and-acceleration)
  - [3.1 Heavy Ball Method](#31-heavy-ball-method)
  - [3.2 Convergence Rate on a Quadratic Function](#32-convergence-rate-on-a-quadratic-function)
  - [3.3 Nesterov's Accelerated Gradient Method](#33-nesterovs-accelerated-gradient-method)
  - [3.4 Numerical Comparison of the Three Methods](#34-numerical-comparison-of-the-three-methods)
- [4. Stochastic Gradient Descent](#4-stochastic-gradient-descent)
  - [4.1 Finite-Sum Objective Functions](#41-finite-sum-objective-functions)
  - [4.2 Mini-Batch Gradients and Variance](#42-mini-batch-gradients-and-variance)
  - [4.3 Learning Rate Schedules and the Robbins-Monro Conditions](#43-learning-rate-schedules-and-the-robbins-monro-conditions)
  - [4.4 Worked Example of Linear Regression](#44-worked-example-of-linear-regression)
- [5. Adaptive Learning Rate Methods](#5-adaptive-learning-rate-methods)
  - [5.1 AdaGrad and RMSProp](#51-adagrad-and-rmsprop)
  - [5.2 Adam and Bias Correction](#52-adam-and-bias-correction)
  - [5.3 AdamW and Decoupled Weight Decay](#53-adamw-and-decoupled-weight-decay)
  - [5.4 Worked Example with Two Coordinates of Different Curvature](#54-worked-example-with-two-coordinates-of-different-curvature)
- [6. Quasi-Newton Methods](#6-quasi-newton-methods)
  - [6.1 Cost of Newton's Method](#61-cost-of-newtons-method)
  - [6.2 Secant Condition](#62-secant-condition)
  - [6.3 BFGS Update and Its Properties](#63-bfgs-update-and-its-properties)
  - [6.4 Worked Example on the Rosenbrock Function](#64-worked-example-on-the-rosenbrock-function)
  - [6.5 L-BFGS and the Two-Loop Recursion](#65-l-bfgs-and-the-two-loop-recursion)
  - [6.6 BFGS and L-BFGS-B in SciPy](#66-bfgs-and-l-bfgs-b-in-scipy)
- [7. Trust Region Methods](#7-trust-region-methods)
  - [7.1 Trust Region Subproblem](#71-trust-region-subproblem)
  - [7.2 Radius Adjustment](#72-radius-adjustment)
  - [7.3 Relation to the Levenberg-Marquardt Method](#73-relation-to-the-levenberg-marquardt-method)
  - [7.4 Comparison of Methods](#74-comparison-of-methods)
- [Concept Applications](#concept-applications)
- [Summary](#summary)
- [Self-Check Questions](#self-check-questions)
- [References](#references)

---

<br>

## 1. Gradient Descent and the Condition Number

The steepest descent method of Section 10 of Chapter 7 moves along the negative gradient and chooses the step size by exact line search, and Section 10.5 of that chapter showed that convergence becomes very slow when the condition number of the Hessian matrix is large. This chapter covers two families of methods that go beyond that limit. The first family uses only gradients but changes how the step is chosen: inexact line search (Section 2), momentum (Section 3), stochastic gradients (Section 4), and adaptive learning rates (Section 5). The second family approximates curvature information to come closer to Newton's method: quasi-Newton methods (Section 6) and trust region methods (Section 7). Neural network training mostly uses the first family, and the general-purpose minimizers of SciPy mostly use the second.

### 1.1 Quadratic Model and Fixed-Step Update

The reference objective for the analysis is a quadratic function defined by a symmetric positive definite matrix $`A`$.

```math
f(\mathbf{x}) = \frac{1}{2}\mathbf{x}^T A \mathbf{x} - \mathbf{b}^T\mathbf{x} + c, \qquad \nabla f(\mathbf{x}) = A\mathbf{x} - \mathbf{b}
```

The Hessian matrix is $`A`$ itself, and the minimizer $`\mathbf{x}^*`$ is the solution of $`A\mathbf{x}^* = \mathbf{b}`$. The example $`f = 3x^2 - 10x - 4xy + 2y^2 - 5y + 18`$ of Section 10.4 of Chapter 7 is the case $`A = \begin{bmatrix} 6 & -4 \\ -4 & 4 \end{bmatrix}`$, $`\mathbf{b} = (10, 5)`$, $`c = 18`$. A smooth function is well approximated near a minimizer by its second-order Taylor polynomial (Section 11.3 of Chapter 7), so conclusions drawn for quadratic functions hold approximately near the minimizer of a general function.

Gradient descent with the step size fixed at a constant $`\alpha > 0`$ is as follows.

```math
\mathbf{x}_{k+1} = \mathbf{x}_k - \alpha \nabla f(\mathbf{x}_k)
```

> **Definition:** **Learning rate.** The name used in machine learning for the step size $`\alpha`$ of gradient descent. In this chapter, step size and learning rate mean the same thing.

With the error $`\mathbf{e}_k = \mathbf{x}_k - \mathbf{x}^*`$, $`\nabla f(\mathbf{x}_k) = A\mathbf{x}_k - A\mathbf{x}^* = A\mathbf{e}_k`$, so the following holds.

```math
\mathbf{e}_{k+1} = (I - \alpha A)\,\mathbf{e}_k
```

This equation is the iteration matrix $`M = I - P^{-1}A`$ of Section 7.3 of Chapter 12 with the preconditioner chosen as $`P = \frac{1}{\alpha}I`$. Rewriting the update as $`\mathbf{x}_{k+1} = \mathbf{x}_k + \alpha(\mathbf{b} - A\mathbf{x}_k)`$ gives an iterative method for a linear system that moves a fixed fraction along the residual, and this method is called **Richardson iteration**. Gradient descent on a quadratic function has the same form as the classical iterative methods for $`A\mathbf{x} = \mathbf{b}`$ (Section 7.1 of Chapter 12), so the convergence theory of Chapter 12 applies directly.

### 1.2 Convergence Condition and Convergence Rate

Because $`A`$ is symmetric, its eigenvalues $`0 < \lambda_{\min} = \lambda_1 \le \cdots \le \lambda_n = \lambda_{\max}`$ are all real and its eigenvectors can be chosen as an orthonormal basis (Section 12.1 of Chapter 13). The matrix $`I - \alpha A`$ has the same eigenvectors with eigenvalues $`1 - \alpha\lambda_i`$. By Section 7.4 of Chapter 12, the iteration converges from every starting point if and only if the spectral radius is less than 1.

```math
\rho(I - \alpha A) = \max\left(|1 - \alpha\lambda_{\min}|,\ |1 - \alpha\lambda_{\max}|\right) < 1 \iff 0 < \alpha < \frac{2}{\lambda_{\max}}
```

The upper limit on the step size is set by the largest curvature $`\lambda_{\max}`$. Each eigencomponent of the error, however, is multiplied by $`|1 - \alpha\lambda_i|`$ per iteration, so the component along $`\lambda_{\min}`$ shrinks only by a factor of about $`1 - 2\lambda_{\min}/\lambda_{\max}`$ per iteration even when $`\alpha`$ is close to the limit. The $`\alpha`$ that minimizes the spectral radius makes the two end values $`|1 - \alpha\lambda_{\min}|`$ and $`|1 - \alpha\lambda_{\max}|`$ equal, and $`1 - \alpha\lambda_{\min} = -(1 - \alpha\lambda_{\max})`$ gives the following.

```math
\alpha^* = \frac{2}{\lambda_{\min} + \lambda_{\max}}, \qquad \rho^* = \frac{\lambda_{\max} - \lambda_{\min}}{\lambda_{\max} + \lambda_{\min}} = \frac{\kappa - 1}{\kappa + 1}, \qquad \kappa = \frac{\lambda_{\max}}{\lambda_{\min}}
```

Here $`\kappa`$ is the condition number of Section 7 of Chapter 11, which equals $`\kappa_2`$ for a symmetric positive definite matrix. The error in the objective is $`f(\mathbf{x}_k) - f^* = \frac{1}{2}\mathbf{e}_k^T A\,\mathbf{e}_k = \frac{1}{2}\sum_i \lambda_i c_i^2`$ (where $`c_i`$ are the eigencomponents of $`\mathbf{e}_k`$), so when every component shrinks by at least $`\rho^*`$, $`f - f^*`$ shrinks by at least $`(\rho^*)^2`$. This equals the bound $`\left(\frac{\kappa - 1}{\kappa + 1}\right)^2`$ that Section 10.5 of Chapter 7 gave for exact line search. Measured against the worst starting point, the best fixed step is as fast as performing exact line search at every iteration. Using a fixed step, however, requires knowing $`\lambda_{\min}`$ and $`\lambda_{\max}`$ in advance.

The number of iterations needed to reduce the error by a factor $`\varepsilon`$ follows from $`(\rho^*)^k \le \varepsilon`$ as $`k \ge \ln(1/\varepsilon)/(-\ln\rho^*)`$. For large $`\kappa`$, $`-\ln\frac{\kappa - 1}{\kappa + 1} = \ln\frac{1 + 1/\kappa}{1 - 1/\kappa} \approx \frac{2}{\kappa}`$, so the following holds.

```math
k \approx \frac{\kappa}{2}\ln\frac{1}{\varepsilon}
```

With $`\kappa = 100`$ and $`\varepsilon = 10^{-8}`$ this is about 921 iterations, and with $`\kappa = 10^4`$ it is about 92,100. The momentum methods of Section 3 replace $`\kappa`$ in this formula by $`\sqrt{\kappa}`$.

> **Key Point:** Fixed-step gradient descent converges only for $`0 < \alpha < 2/\lambda_{\max}`$, and even with the optimal fixed step the error shrinks by $`(\kappa - 1)/(\kappa + 1)`$ per iteration, so the number of iterations required is proportional to the condition number $`\kappa`$.

### 1.3 Gradient Flow and the Forward Euler Method

Gradient descent can also be read as a numerical method for a differential equation. The curve $`\mathbf{x}(t)`$ that always moves along the negative gradient from the starting point satisfies the following ordinary differential equation, and this curve is called the **gradient flow**.

```math
\frac{d\mathbf{x}}{dt} = -\nabla f(\mathbf{x})
```

Applying the forward Euler method (Section 2.1 of Chapter 22) with step size $`h`$ to this equation gives $`\mathbf{x}_{k+1} = \mathbf{x}_k - h\nabla f(\mathbf{x}_k)`$, which is gradient descent with $`\alpha = h`$ [1]. The learning rate of machine learning is this time step [1]. For a quadratic function, $`d\mathbf{e}/dt = -A\mathbf{e}`$, and splitting into eigencomponents turns each component into the model problem $`y' = \lambda y`$ of Section 8.1 of Chapter 22 with $`\lambda = -\lambda_i`$. By Section 8.4 of Chapter 22, the forward Euler method is stable only for $`h \le 2/|\lambda|`$, so all components are stable only when $`h \le 2/\lambda_{\max}`$, which is the convergence condition of Section 1.2. In the exact solution the slowest component needs time of order $`1/\lambda_{\min}`$ to decay, while the step size must stay below $`2/\lambda_{\max}`$, so the number of steps required is proportional to $`\lambda_{\max}/\lambda_{\min} = \kappa`$. An ill-conditioned optimization problem has the same structure as a stiff ODE. Applying an implicit method such as the backward Euler method of Section 8.5 of Chapter 22 to the gradient flow keeps large steps stable, but at the cost of solving a nonlinear equation at every step [1].

### 1.4 Iteration Counts for Different Step Sizes

In the example of Section 10.4 of Chapter 7, the eigenvalues of $`A`$ are 0.8769 and 9.1231. Their sum is the trace 10, so $`\alpha^* = 2/10 = 0.2`$ and $`\rho^* = 8.2462/10 = 0.8246`$. From the same starting point $`(-2, 3)`$, the iteration runs with several fixed steps until the gradient norm falls below $`10^{-8}`$.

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

The iteration count is smallest at $`\alpha = 0.2`$, and a smaller or larger step increases $`\rho`$ and the number of iterations. Since $`\alpha = 0.22`$ exceeds the limit $`2/\lambda_{\max} = 0.2192`$, $`\rho = 1.0071 > 1`$ and the iteration diverges. It grows by 0.7% per iteration, so it took 2,102 iterations for the gradient norm to reach $`10^8`$. Even $`\alpha = 0.21`$, just below the limit, is slower than $`\alpha = 0.1`$, so a step size closer to the limit is not better. The 115 iterations of the optimal fixed step are more than the 39 that exact line search used for the same tolerance in Section 10.5 of Chapter 7. The comparison of Section 1.2 is against the worst starting point, and from this starting point exact line search reduced $`f - f^*`$ by 0.324 per iteration, faster than the bound 0.68. The fixed step $`\alpha = 0.2`$ shrinks both components by 0.8246, so $`f - f^*`$ shrinks by exactly $`0.8246^2 \approx 0.68`$ per iteration.

---

<br>

## 2. Inexact Line Search

### 2.1 Cost of Exact Line Search

Section 10.2 of Chapter 7 minimized $`\phi(\alpha) = f(\mathbf{x}_k - \alpha\nabla f(\mathbf{x}_k))`$ by golden-section search at every iteration. For a general function this one-dimensional minimization needs several function evaluations per iteration, and in the example of Section 12.1 of Chapter 7 golden-section search used 44 function evaluations for one one-dimensional minimization. Exact line search is used only when the cost of the one-dimensional minimization is low compared with the cost of computing the search direction [2], and usually the extra computation does not pay off [3]. As the zigzag of Section 10.3 of Chapter 7 shows, when the direction is poor, finding the exact minimizer along it still leaves convergence slow. A fixed step, on the other hand, needs no function evaluations but requires knowing $`\lambda_{\max}`$ as in Section 1.2, and for a general function the curvature changes from place to place. Practical methods lie in between. With a few function evaluations per iteration, they choose a step size that reduces the function value sufficiently without being too short. This is called **inexact line search**.

### 2.2 Armijo Condition and Backtracking Line Search

At the current point $`\mathbf{x}`$, take a descent direction $`\mathbf{d}`$, that is, a direction with $`\nabla f(\mathbf{x})^T\mathbf{d} < 0`$, and consider $`\phi(t) = f(\mathbf{x} + t\mathbf{d})`$ along it. Since $`\phi'(0) = \nabla f(\mathbf{x})^T\mathbf{d}`$, for small $`t`$, $`\phi(t) \approx \phi(0) + t\,\nabla f(\mathbf{x})^T\mathbf{d}`$.

> **Definition:** **Armijo condition.** For a constant $`0 < c_1 < 1`$, a step size $`t`$ satisfies $`f(\mathbf{x} + t\mathbf{d}) \le f(\mathbf{x}) + c_1 t\,\nabla f(\mathbf{x})^T\mathbf{d}`$. It requires an actual decrease of at least $`c_1`$ times the decrease predicted by the first-order approximation, and it is also called the sufficient decrease condition.

> **Definition:** **Backtracking line search.** A line search that starts at $`t = 1`$ and multiplies $`t`$ by a constant $`\beta \in (0, 1)`$ until the Armijo condition holds.

The constant $`c_1`$ is the fraction of the decrease predicted by the first-order approximation that is actually required. Boyd and Vandenberghe state that $`c_1`$ is typically chosen between 0.01 and 0.3 and $`\beta`$ between 0.1 and 0.8 [2], and Bindel gives $`c_1 = 10^{-4}`$ and $`\beta = 0.5`$ as common values [3]. Since $`\nabla f^T\mathbf{d} < 0`$ and $`c_1 < 1`$, for small enough $`t`$, $`\phi(t) \approx \phi(0) + t\nabla f^T\mathbf{d} < \phi(0) + c_1 t\nabla f^T\mathbf{d}`$, so the condition holds and backtracking always terminates [2]. If the condition holds on the interval $`(0, t_0]`$, backtracking returns either $`t = 1`$ or $`t \in (\beta t_0, t_0]`$ [2]. That is, $`t \ge \min(1, \beta t_0)`$, so the step is never shorter than $`\beta`$ times the longest acceptable step. For the quasi-Newton methods of Section 6, $`t = 1`$ is the natural first trial.

![Figure 1. Objective along the negative gradient from the starting point and the reference lines of the Armijo condition for the example of Section 10.4 of Chapter 7](../../images/Ch26_Armijo-Condition.png)

*Figure 1. Objective along the negative gradient from the starting point and the reference lines of the Armijo condition for the example of Section 10.4 of Chapter 7*

Figure 1 shows $`\phi(t)`$ (black solid line) cut along the negative gradient $`\mathbf{d} = (34, -15)`$ at the starting point $`(-2, 3)`$ of the example of Section 10.4 of Chapter 7, together with the reference lines. The blue dashed line is the tangent $`\phi(0) + t\phi'(0)`$ with $`\phi'(0) = -\|\nabla f\|^2 = -1381`$. The values of $`t`$ where $`\phi(t)`$ lies below the red dash-dot line ($`c_1 = 0.3`$) or the green dotted line ($`c_1 = 10^{-4}`$) satisfy the respective condition, and the smaller $`c_1`$ is, the flatter the reference line and the longer the steps it accepts. Backtracking rejects $`t = 1, 0.5, 0.25`$ because $`\phi = 4654, 876, 104.1`$ all exceed $`\phi(0) = 77`$, and accepts $`t = 0.125`$ because $`\phi = -2.53`$ lies below both reference lines. The minimizer of exact line search is $`t = 0.1159`$ (Section 10.5 of Chapter 7), so four function evaluations gave a step near it.

### 2.3 Curvature Condition and Wolfe Conditions

The Armijo condition holds for every sufficiently small $`t`$, so on its own it cannot prevent steps that are too short. Backtracking avoids the problem by shrinking from a large $`t`$, but searches that may also lengthen the step, and quasi-Newton methods, additionally require the following condition.

> **Definition:** **Curvature condition.** For a constant $`c_1 < c_2 < 1`$, the step satisfies $`\nabla f(\mathbf{x} + t\mathbf{d})^T\mathbf{d} \ge c_2\,\nabla f(\mathbf{x})^T\mathbf{d}`$. The Armijo condition and the curvature condition together are called the Wolfe conditions [3].

It requires the directional derivative $`\phi'(t)`$ at the new point to be sufficiently larger than the initial $`\phi'(0) < 0`$. If $`\phi`$ is still descending steeply, the search can go further, so that step is rejected. SciPy `minimize(method='BFGS')` takes the constants of the two conditions as `c1` (default $`10^{-4}`$) and `c2` (default 0.9) and requires $`0 < c_1 < c_2 < 1`$ [4]. The curvature condition guarantees a property that the quasi-Newton methods of Section 6 need. For the step $`\mathbf{s} = t\mathbf{d}`$ and the change of gradient $`\mathbf{y} = \nabla f(\mathbf{x} + \mathbf{s}) - \nabla f(\mathbf{x})`$, the following holds.

```math
\mathbf{y}^T\mathbf{s} = t\left(\nabla f(\mathbf{x} + t\mathbf{d})^T\mathbf{d} - \nabla f(\mathbf{x})^T\mathbf{d}\right) \ge t\,(c_2 - 1)\,\nabla f(\mathbf{x})^T\mathbf{d} > 0
```

The last inequality holds because $`c_2 < 1`$ and $`\nabla f(\mathbf{x})^T\mathbf{d} < 0`$. As Section 6.3 shows, $`\mathbf{y}^T\mathbf{s} > 0`$ makes the BFGS update preserve positive definiteness.

### 2.4 Worked Example of Backtracking Line Search

The steepest descent direction with backtracking line search ($`c_1 = 10^{-4}`$, $`\beta = 0.5`$) is applied to the example of Section 10.4 of Chapter 7. The function value of the accepted step is reused as $`f(\mathbf{x})`$ in the next iteration, so the number of function evaluations in an iteration equals the number of steps tried.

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

The point $`(2.25, 1.125)`$ of the first iteration is the result of the step $`t = 0.125`$ accepted in Figure 1. Over the 49 iterations the step alternates between 0.125 (25 times) and 0.5 (24 times), so the function evaluations number $`25 \times 4 + 24 \times 2`$ plus 1 at the starting point, 149 in total. Exact line search needs fewer iterations, but when one one-dimensional minimization costs dozens of function evaluations as in Section 12.1 of Chapter 7, its total number of evaluations is far larger. When comparing costs, look at the total number of function evaluations rather than the number of iterations.

> **Caution:** **Limits of comparing function values.** If the tolerance in the code above is reduced to $`10^{-8}`$, the iteration does not stop even after 1,000 iterations and 23,968 function evaluations. Near the minimizer, $`f - f^* = \frac{1}{2}\mathbf{e}^T A\,\mathbf{e}`$ is proportional to the square of the error, so with a gradient norm of about $`10^{-7}`$, $`f - f^*`$ is about $`10^{-15}`$, smaller than the spacing $`7.1 \times 10^{-15}`$ between adjacent double-precision numbers near 41.375 (Section 5.4 of Chapter 4). The comparison in the Armijo condition is then decided by roundoff error, and the gradient does not decrease further. A test based on differences of function values becomes unusable once $`f - f^*`$ reaches about machine epsilon times $`|f|`$.

---

<br>

## 3. Momentum and Acceleration

### 3.1 Heavy Ball Method

As seen in Section 10.3 of Chapter 7, successive directions of exact line search are orthogonal and the path zigzags. In a long, narrow valley, the component of the gradient across the valley changes sign from iteration to iteration, while the component along the valley keeps its sign. Accumulating past steps makes the sign-changing components cancel and the persistent component build up. Classical momentum implements this idea with a velocity vector $`\mathbf{v}`$ [5].

```math
\mathbf{v}_{k+1} = \mu\,\mathbf{v}_k - \alpha\nabla f(\mathbf{x}_k), \qquad \mathbf{x}_{k+1} = \mathbf{x}_k + \mathbf{v}_{k+1}
```

Since $`\mathbf{v}_{k+1} = \mathbf{x}_{k+1} - \mathbf{x}_k`$, eliminating the velocity gives a gradient step plus $`\mu`$ times the previous step [6]. The value $`0 \le \mu < 1`$ is called the **momentum coefficient**.

```math
\mathbf{x}_{k+1} = \mathbf{x}_k - \alpha\nabla f(\mathbf{x}_k) + \mu\,(\mathbf{x}_k - \mathbf{x}_{k-1})
```

> **Definition:** **Heavy ball method.** Polyak's momentum method that iterates the formula above with constant $`\alpha`$ and $`\mu`$. With $`\mu = 0`$ it reduces to fixed-step gradient descent.

The name comes from a heavy ball rolling on a surface with friction. The ball moves not only by the gradient at its current position but also by the velocity it has gained, and friction reduces the velocity by a factor $`\mu`$ at every step. Whereas the gradient flow (Section 1.3) is a first-order ODE, the momentum method can be viewed as a discretization of a second-order ODE motivated by Newton's second law of motion [1]. Expanding the formula shows that $`\mathbf{x}_{k+1} - \mathbf{x}_k`$ is a sum of past gradients weighted by powers of $`\mu`$, so contributions along persistent descent directions build up and contributions along oscillating directions cancel [6].

### 3.2 Convergence Rate on a Quadratic Function

On a quadratic function, an eigencomponent $`e_k`$ (eigenvalue $`\lambda`$) of the error $`\mathbf{e}_k`$ satisfies the following recurrence under the heavy ball formula.

```math
e_{k+1} = (1 + \mu - \alpha\lambda)\,e_k - \mu\,e_{k-1}
```

This is a second-order linear homogeneous recurrence with constant coefficients, and its characteristic equation is $`r^2 - (1 + \mu - \alpha\lambda)\,r + \mu = 0`$. The product of the two roots is $`\mu`$, so when the roots are complex (or a double root), both have modulus $`\sqrt{\mu}`$. The roots are not distinct reals when the discriminant is at most 0, which simplifies to the following.

```math
(1 - \sqrt{\mu})^2 \le \alpha\lambda \le (1 + \sqrt{\mu})^2
```

> **[Discrete Mathematics]** The solution of the second-order linear homogeneous recurrence with constant coefficients $`a_k = A a_{k-1} + B a_{k-2}`$ is $`a_k = C r^k + D s^k`$ in terms of the two roots $`r \ne s`$ of the characteristic equation $`t^2 - At - B = 0`$, and $`a_k = (C + Dk)\,r^k`$ for a double root $`r`$. The same form holds for complex roots, so the root of larger modulus determines how fast the sequence goes to 0.

If this interval covers all of $`[\lambda_{\min}, \lambda_{\max}]`$, every component shrinks at the same rate $`\sqrt{\mu}`$. Dividing the two end conditions $`(1 - \sqrt{\mu})^2 = \alpha\lambda_{\min}`$ and $`(1 + \sqrt{\mu})^2 = \alpha\lambda_{\max}`$ gives $`(1 + \sqrt{\mu})/(1 - \sqrt{\mu}) = \sqrt{\kappa}`$, from which the following follows.

```math
\alpha = \left(\frac{2}{\sqrt{\lambda_{\min}} + \sqrt{\lambda_{\max}}}\right)^2, \qquad \mu = \left(\frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1}\right)^2, \qquad |r| = \sqrt{\mu} = \frac{\sqrt{\kappa} - 1}{\sqrt{\kappa} + 1}
```

These values agree with the optimal heavy ball parameters given by Goh [7], and the convergence rate is the $`(\sqrt{\kappa} - 1)/(\sqrt{\kappa} + 1)`$ that Bottou et al. contrast with the $`(\kappa - 1)/(\kappa + 1)`$ of gradient descent [6]. The same calculation as in Section 1.2 gives $`k \approx \frac{\sqrt{\kappa}}{2}\ln\frac{1}{\varepsilon}`$ iterations, about $`\sqrt{\kappa}`$ times fewer than gradient descent. This is Polyak's result that, for condition number $`R`$, the momentum method reaches the same accuracy as steepest descent in $`\sqrt{R}`$ times fewer iterations [5]. If $`\alpha`$ and $`\mu`$ are re-chosen at every iteration to minimize the objective, the heavy ball formula becomes the linear conjugate gradient method [6]. At the two ends $`\lambda_{\min}`$ and $`\lambda_{\max}`$ the discriminant is 0, giving a double root, and that component decays as $`(C + Dk)\,r^k`$. Because of the factor $`k`$, the error can grow during the first few iterations, as Figure 2 of Section 3.4 shows.

### 3.3 Nesterov's Accelerated Gradient Method

**Nesterov's accelerated gradient (NAG)** method computes the gradient at the point reached by first moving by the previous step [6].

```math
\mathbf{y}_k = \mathbf{x}_k + \mu\,(\mathbf{x}_k - \mathbf{x}_{k-1}), \qquad \mathbf{x}_{k+1} = \mathbf{y}_k - \alpha\nabla f(\mathbf{y}_k)
```

In velocity form this is $`\mathbf{v}_{k+1} = \mu\mathbf{v}_k - \alpha\nabla f(\mathbf{x}_k + \mu\mathbf{v}_k)`$, and the only difference from the heavy ball method is that the gradient is computed at the look-ahead point $`\mathbf{x}_k + \mu\mathbf{v}_k`$ instead of at $`\mathbf{x}_k`$ [5]. If the look-ahead move increases the objective, the gradient there points back more strongly, so the velocity is corrected sooner [5].

For smooth convex functions that are not strongly convex and with exact gradients, NAG reduces $`f - f^*`$ as $`O(1/k^2)`$, faster than the $`O(1/k)`$ of gradient descent [5], and this is the best rate a method using only gradients can achieve [6]. The convergence theory of both momentum methods, however, assumes noiseless gradients, and with stochastic gradients (Section 4) the advantage in the asymptotic rate disappears and only the constants can improve [5], [6]. Even so, Sutskever et al. reported that in neural network training momentum is highly effective in the early phase, when the decrease direction persists over many steps [5].

### 3.4 Numerical Comparison of the Three Methods

A quadratic function with $`A = \text{diag}(1, \kappa)`$ is iterated from $`(1, 1)`$ until the error falls to $`10^{-8}`$ of its initial value. Gradient descent uses the optimal fixed step of Section 1.2, the heavy ball method uses the optimal parameters of Section 3.2, and NAG uses $`\alpha = 1/\lambda_{\max}`$ and $`\mu = (\sqrt{\kappa} - 1)/(\sqrt{\kappa} + 1)`$.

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

Each tenfold increase of $`\kappa`$ multiplies the iteration count of gradient descent by 10 and those of the heavy ball method and NAG by 3.2-3.6 ($`\sqrt{10} \approx 3.16`$). At $`\kappa = 100`$, the 922 iterations of gradient descent match the prediction of 921 in Section 1.2. The 117 iterations of the heavy ball method exceed the $`\frac{10}{2}\ln 10^8 \approx 92`$ predicted by the formula of Section 3.2, because both components of the starting point lie at the end eigenvalues with double roots, so the error decays as $`k\,r^k`$.

![Figure 2. First 25 iterates and error decrease of gradient descent, the heavy ball method, and NAG](../../images/Ch26_Momentum-Comparison.png)

*Figure 2. First 25 iterates and error decrease of gradient descent, the heavy ball method, and NAG*

The left panel of Figure 2 plots the first 25 iterates of the three methods for $`\kappa = 25`$, starting from $`(-1, 0.4)`$, over the contours. Gradient descent (blue) zigzags across the valley, and the heavy ball method (red) oscillates more widely but travels farther along the valley in the same number of iterations. NAG (green) sets the $`y`$ component to 0 in the first step and then moves straight along the axis. With $`\alpha = 1/\lambda_{\max}`$, one gradient step multiplies the component with curvature $`\lambda_{\max}`$ by $`1 - \alpha\lambda_{\max} = 0`$, a result that appears only in this example, where the eigenvectors coincide with the coordinate axes. The right panel plots the error for $`\kappa = 100`$, starting from $`(1, 1)`$, on a logarithmic scale, where a steeper line means faster convergence. The error of the heavy ball method grows during the first few iterations and then decreases fastest.

---

<br>

## 4. Stochastic Gradient Descent

### 4.1 Finite-Sum Objective Functions

The objective in machine learning is usually the average of a loss $`f_i`$ per data point.

```math
F(\mathbf{w}) = \frac{1}{n}\sum_{i=1}^{n} f_i(\mathbf{w})
```

With $`f_i(\mathbf{w}) = (\mathbf{x}_i^T\mathbf{w} - y_i)^2`$ in the least-squares regression of Section 4 of Chapter 14, $`F`$ is the sum of squared errors divided by $`n`$. Computing $`\nabla F = \frac{1}{n}\sum_i \nabla f_i`$ requires visiting every data point once, so with $`n`$ in the millions, one step of gradient descent means reading the whole data set. Methods are named by the amount of data used for the gradient of one step, as in Table 1 [8]. Bottou et al. treat mini-batch methods within the framework of stochastic gradient methods [6], and this chapter also calls the mini-batch case SGD.

| Name | Data used for the gradient of one step |
|:-----|:-----|
| Batch gradient descent | The whole data set |
| Mini-batch gradient descent | A small randomly chosen subset |
| Stochastic gradient descent (SGD) | One randomly chosen data point |

*Table 1. Names of gradient descent by the amount of data used for the gradient*

### 4.2 Mini-Batch Gradients and Variance

At iteration $`k`$, the gradient is estimated with a randomly chosen index set $`S_k`$ [6].

```math
\mathbf{g}_k = \frac{1}{|S_k|}\sum_{i \in S_k} \nabla f_i(\mathbf{w}_k), \qquad \mathbf{w}_{k+1} = \mathbf{w}_k - \alpha_k\,\mathbf{g}_k
```

If the elements of $`S_k`$ are drawn uniformly from $`\{1, \ldots, n\}`$, then $`E[\nabla f_i(\mathbf{w})] = \frac{1}{n}\sum_i \nabla f_i(\mathbf{w}) = \nabla F(\mathbf{w})`$, so $`\mathbf{g}_k`$ is an unbiased estimator of $`\nabla F(\mathbf{w}_k)`$. With mini-batch size $`n_{mb}`$, one step costs $`n_{mb}`$ times as much as with a single data point, and in return the variance of the estimator falls by a factor $`1/n_{mb}`$ [6].

> **[Probability and Statistics]** The sample mean of $`m`$ independent random variables with variance $`\sigma^2`$ has the same expected value and variance $`\sigma^2/m`$. The standard deviation shrinks only by $`1/\sqrt{m}`$, so making the mini-batch 100 times larger reduces the noise level of the gradient estimate by only a factor of 10.

One pass over the whole data set is called an **epoch** [1]. A common implementation shuffles the data at each epoch and then takes $`n_{mb}`$ items at a time from the front, which is the `batch_generator` of Chapter 3 Lab, Section 11.3 applied to a shuffled index array. This way no data point is used twice within one epoch.

### 4.3 Learning Rate Schedules and the Robbins-Monro Conditions

With the learning rate fixed at a constant $`\bar{\alpha}`$, the gradient is noisy, so the expected objective converges linearly only to some region around the optimal value and then cannot progress further because of the noise [6]. The size of that region is proportional to $`\bar{\alpha}`$, so a smaller learning rate gets closer to the optimal value but converges more slowly [6]. Noiseless batch gradient descent converges linearly to the optimal value as in Section 1.2.

To converge to the optimal value, the learning rate must decrease, and the conditions that come from the stochastic approximation theory of Robbins and Monro are as follows [6].

```math
\sum_{k=1}^{\infty} \alpha_k = \infty, \qquad \sum_{k=1}^{\infty} \alpha_k^2 < \infty
```

The first condition means the sum of learning rates must diverge so that the iterates can reach the optimum however far the starting point is. The second means the learning rate must decrease fast enough that the fluctuation caused by accumulated noise stays finite. The form $`\alpha_k = \beta/(\gamma + k)`$ satisfies both conditions, and for a strongly convex function with suitable $`\beta`$ and $`\gamma`$, $`E[F(\mathbf{w}_k) - F^*] = O(1/k)`$ [6]. In practice a step schedule that halves the learning rate when progress stalls is also used, and if each halved learning rate is kept twice as long, the overall rate is $`O(1/k)`$ [6].

The rate $`O(1/k)`$ is slower than the linear convergence of batch gradient descent. SGD is still used in machine learning for two reasons. The cost of one step does not depend on the data size $`n`$, so many steps can be taken while the data is read once. Also, model parameters are estimated from noisy data, so optimizing far more precisely than the statistical error barely improves accuracy with respect to the true values. Section 4.4 confirms both points.

### 4.4 Worked Example of Linear Regression

From $`y = 2 + 3x + \varepsilon`$ ($`\varepsilon \sim N(0, 0.5^2)`$), 1,000 points are generated, and half the mean squared error $`F(\mathbf{w}) = \frac{1}{2n}\|X\mathbf{w} - \mathbf{y}\|^2`$ is minimized by three methods. The reference is the least-squares solution $`\mathbf{w}_{LS}`$, the same as from the normal equations of Section 4.7 of Chapter 14, computed with `np.linalg.lstsq`. All three methods pass over the data once per epoch, so the amount of gradient computation is the same at the same epoch.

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

The last three rows give $`\|\mathbf{w} - \mathbf{w}_{LS}\|`$ after 1, 5, 20, 50, and 100 epochs. Batch gradient descent takes only one step per epoch, so it reaches $`2.5 \times 10^{-3}`$ only after 100 epochs. The eigenvalues of $`X^TX/n`$ are 0.063 and 1.285, so $`\kappa \approx 20`$, and the learning rate 1.0 is within the limit $`2/1.285 \approx 1.56`$. SGD with mini-batches of size 10 takes 100 steps per epoch, so its error drops to $`8.5 \times 10^{-2}`$ in 5 epochs, but with the constant learning rate 0.1 it fluctuates afterward without decreasing further. This is the noise region of Section 4.3. The learning rate $`\alpha_k = 0.2/(1 + 0.003k)`$ ($`k`$ is the step number) has the form $`\beta/(\gamma + k)`$ and satisfies the Robbins-Monro conditions, so the fluctuation gradually shrinks and the error reaches $`1.2 \times 10^{-3}`$ after 100 epochs.

![Figure 3. Error per epoch of batch gradient descent and mini-batch SGD in linear regression](../../images/Ch26_SGD-Convergence.png)

*Figure 3. Error per epoch of batch gradient descent and mini-batch SGD in linear regression*

Figure 3 plots the error of the three methods at every epoch on a logarithmic scale. SGD with the constant learning rate (red) drops quickly in the first few epochs and then fluctuates between $`10^{-3}`$ and $`10^{-1}`$, while SGD with the decreasing learning rate (green) fluctuates less and less. The gray dotted line is the distance $`1.0 \times 10^{-2}`$ between $`\mathbf{w}_{LS}`$ and the true value $`(2, 3)`$ that generated the data. Reducing the optimization error far below this barely reduces the distance to the true value, so for this problem the precision SGD reached in a few epochs is sufficient.

---

<br>

## 5. Adaptive Learning Rate Methods

### 5.1 AdaGrad and RMSProp

The difficulty of Section 1 came from the curvature differing by direction while there is only one learning rate. Newton's method adjusts the step in every direction with the inverse of the Hessian matrix, but with stochastic gradients and nonconvex functions the curvature is hard to approximate accurately. Diagonal scaling methods are therefore used, which adjust the learning rate separately for each component of the parameters from the history of gradient magnitudes [6]. In the formulas below, squares, square roots, and divisions are computed componentwise, and $`\delta`$ is a small positive number that prevents division by zero.

**AdaGrad** accumulates the sum of squared gradients and divides by its square root [6].

```math
\mathbf{r}_k = \mathbf{r}_{k-1} + \mathbf{g}_k^2, \qquad \mathbf{w}_{k+1} = \mathbf{w}_k - \frac{\alpha}{\sqrt{\mathbf{r}_k + \delta}}\,\mathbf{g}_k
```

Components whose gradients are often large see their learning rates fall quickly, and components with small gradients keep large learning rates. However, $`\mathbf{r}_k`$ keeps growing, so the learning rates decrease monotonically toward 0 and learning can stall [1], and the learning rates often decrease too aggressively early in training [6]. **RMSProp** uses an exponential moving average instead of the sum, reducing the influence of old gradients, so the learning rate is not driven to 0 [1], [6].

```math
\mathbf{r}_k = \gamma\,\mathbf{r}_{k-1} + (1 - \gamma)\,\mathbf{g}_k^2, \qquad \mathbf{w}_{k+1} = \mathbf{w}_k - \frac{\alpha}{\sqrt{\mathbf{r}_k + \delta}}\,\mathbf{g}_k
```

Since $`\sqrt{\mathbf{r}_k}`$ estimates the recent gradient magnitude of each component, each component of the divided gradient has magnitude about 1 [6]. Directions of large curvature also have large gradients and get smaller steps, and directions of small curvature get larger steps. This mitigates the condition number problem of Section 1.2, but only along the coordinate axes.

> **Caution:** Diagonal scaling corrects only differences in curvature along the coordinate axes. When the eigenvectors of the Hessian matrix are not aligned with the coordinate axes, as in the example of Section 10.4 of Chapter 7, a condition number remains that componentwise scaling cannot remove. Correcting along the eigenvector directions as well requires approximating the whole matrix, as in Section 6.

### 5.2 Adam and Bias Correction

**Adam** uses a moving average of the gradient (first moment) as the direction, like momentum, and adjusts the step of each component with a moving average of the squared gradient (second moment), like RMSProp [1]. The algorithm of Kingma and Ba is as follows [9].

```math
\mathbf{m}_t = \beta_1\mathbf{m}_{t-1} + (1 - \beta_1)\,\mathbf{g}_t, \qquad \mathbf{v}_t = \beta_2\mathbf{v}_{t-1} + (1 - \beta_2)\,\mathbf{g}_t^2
```

```math
\hat{\mathbf{m}}_t = \frac{\mathbf{m}_t}{1 - \beta_1^t}, \qquad \hat{\mathbf{v}}_t = \frac{\mathbf{v}_t}{1 - \beta_2^t}, \qquad \mathbf{w}_t = \mathbf{w}_{t-1} - \alpha\,\frac{\hat{\mathbf{m}}_t}{\sqrt{\hat{\mathbf{v}}_t} + \epsilon}
```

The iteration starts from $`\mathbf{m}_0 = \mathbf{v}_0 = \mathbf{0}`$, and $`\beta_1^t`$ is $`\beta_1`$ to the power $`t`$. The default values recommended in the paper are $`\alpha = 0.001`$, $`\beta_1 = 0.9`$, $`\beta_2 = 0.999`$, and $`\epsilon = 10^{-8}`$ [9].

**Bias correction.** A moving average started at 0 gives initial estimates biased toward 0. Expanding the recurrence gives $`\mathbf{v}_t = (1 - \beta_2)\sum_{i=1}^{t}\beta_2^{t-i}\,\mathbf{g}_i^2`$, and if the expected squared gradient is constant, the geometric sum gives the following [9].

```math
E[\mathbf{v}_t] = E[\mathbf{g}_t^2]\,(1 - \beta_2)\sum_{i=1}^{t}\beta_2^{t-i} = E[\mathbf{g}_t^2]\,(1 - \beta_2^t)
```

Dividing by $`1 - \beta_2^t`$ therefore removes the bias, and $`\mathbf{m}_t`$ is corrected the same way. Without correction, the first step has $`\mathbf{m}_1 = 0.1\,\mathbf{g}_1`$ and $`\sqrt{\mathbf{v}_1} = \sqrt{0.001}\,|\mathbf{g}_1| \approx 0.0316\,|\mathbf{g}_1|`$, so the step size is $`0.1/0.0316 \approx 3.16`$ times larger, that is, $`3.16\alpha`$. With correction, $`\hat{\mathbf{m}}_1 = \mathbf{g}_1`$ and $`\hat{\mathbf{v}}_1 = \mathbf{g}_1^2`$, so ignoring $`\epsilon`$ each component moves by exactly $`\alpha`$. Kingma and Ba also point out that without the correction the initial steps can be much larger [9].

**Properties of the step size.** Ignoring $`\epsilon`$, each component of the step $`\alpha\,\hat{\mathbf{m}}_t/\sqrt{\hat{\mathbf{v}}_t}`$ has magnitude approximately bounded by $`\alpha`$ [9]. Also, multiplying each component of the gradient by a different positive constant changes $`\hat{\mathbf{m}}_t`$ and $`\sqrt{\hat{\mathbf{v}}_t}`$ by the same factor and leaves their ratio unchanged, so the step is invariant to diagonal rescaling of the gradient [9]. The value of $`\alpha`$ can therefore be set like an upper bound on the distance moved in parameter space in one step.

### 5.3 AdamW and Decoupled Weight Decay

L2 regularization, which adds $`\frac{\lambda'}{2}\|\mathbf{w}\|^2`$ to the objective to reduce overfitting, and weight decay, which shrinks the weights by a fixed fraction at every step as $`\mathbf{w}_{t+1} = (1 - \lambda)\mathbf{w}_t - \alpha\nabla f_t(\mathbf{w}_t)`$, give the same iteration in SGD when $`\lambda' = \lambda/\alpha`$ [10]. In methods such as Adam that divide the gradient componentwise, however, the two differ [10]. The gradient $`\lambda'\mathbf{w}`$ of the L2 term is also divided by $`\sqrt{\hat{\mathbf{v}}_t}`$, so components with a larger gradient history are regularized relatively less [10].

**AdamW** separates the decay from the adaptive scaling and adds it to the update on its own [10].

```math
\mathbf{w}_t = \mathbf{w}_{t-1} - \eta_t\left(\alpha\,\frac{\hat{\mathbf{m}}_t}{\sqrt{\hat{\mathbf{v}}_t} + \epsilon} + \lambda\,\mathbf{w}_{t-1}\right)
```

Here $`\hat{\mathbf{m}}_t`$ and $`\hat{\mathbf{v}}_t`$ are computed from the gradient of the loss alone, and $`\eta_t`$ is a multiplier that carries the learning rate schedule (Section 4.3) [10]. Loshchilov and Hutter reported that this decoupling makes the optimal weight decay factor independent of the learning rate setting [10].

### 5.4 Worked Example with Two Coordinates of Different Curvature

The function $`f(x, y) = \frac{1}{2}(x^2 + 10^4 y^2)`$ has Hessian matrix $`\text{diag}(1, 10^4)`$, so $`\kappa = 10^4`$, and its eigenvectors coincide with the coordinate axes. Gradient descent uses $`\alpha = 1.9 \times 10^{-4}`$, just below the stability limit $`2 \times 10^{-4}`$, and Adam uses $`\alpha = 0.01`$ with the default $`\beta_1`$, $`\beta_2`$, and $`\epsilon`$.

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

In gradient descent, $`y`$ is multiplied by $`1 - 1.9 = -0.9`$ per step and shrinks quickly while oscillating, but $`x`$ shrinks only by $`1 - 1.9 \times 10^{-4}`$ per step and is still 0.9446 after 300 steps ($`(1 - 1.9 \times 10^{-4})^{300} \approx e^{-0.057}`$). This is the condition number problem of Section 1.2. In Adam the two coordinates move identically. The gradients $`x`$ and $`10^4 y`$ of the two components differ in magnitude by a factor of $`10^4`$, but the diagonal rescaling invariance of Section 5.2 makes the steps equal. That both coordinates moved by exactly $`\alpha = 0.01`$ in the first step (0.99) is the effect of bias correction. Conversely, each step moves by roughly at most $`\alpha`$, so covering a distance of 1 takes at least 100 steps, and a too small $`\alpha`$ is slow.

> **Note:** Adam is widely used in neural network training but is not always better. It can converge faster than SGD with momentum yet reach a worse solution, and some practitioners prefer SGD for this reason [1].

---

<br>

## 6. Quasi-Newton Methods

### 6.1 Cost of Newton's Method

The multidimensional Newton's method of Section 11.3 of Chapter 7 solves $`H(\mathbf{x}_k)\,\mathbf{p}_k = -\nabla f(\mathbf{x}_k)`$ and moves to $`\mathbf{x}_{k+1} = \mathbf{x}_k + \mathbf{p}_k`$. It converges quadratically near a minimizer but has three burdens. First, it needs $`n(n+1)/2`$ second partial derivatives. Approximating them by finite differences (Section 7 of Chapter 21) costs many function evaluations, and the balance between truncation error and roundoff error (Section 2.4 of Chapter 21) also limits the accuracy. Second, every iteration must solve an $`n \times n`$ linear system, which takes $`O(n^3)`$ operations with LU factorization (Chapter 10). Third, far from a minimizer $`H`$ may not be positive definite, so there is no guarantee that the Newton direction is a descent direction, and the step size 1 may be too large.

The Rosenbrock function $`f(x, y) = (1 - x)^2 + 100(y - x^2)^2`$ is a common test for optimization methods because its path to the minimizer $`(1, 1)`$ is a curved, narrow valley. SciPy's `rosen`, `rosen_der`, and `rosen_hess` are this function, its gradient, and its Hessian matrix. Using pure Newton steps from $`(-1.2, 1)`$ without line search gives the following.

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

In the second iteration the function value jumps from 4.7 to 1,412. The iterates then return to the valley, and once they are near the minimizer quadratic convergence appears, reaching $`f = 3.4 \times 10^{-20}`$ at the 6th iteration. Line search or a trust region (Section 7) prevents large increases like the one in the second iteration. Quasi-Newton methods do not compute the Hessian matrix and instead update an approximation of it from the change of gradient at each iteration. They usually approximate the inverse directly, so they do not solve a linear system either.

### 6.2 Secant Condition

The secant method of Section 6.1 of Chapter 6 replaced the derivative $`f'(x_i)`$ of the Newton-Raphson method with a difference quotient of two points. In minimization the root of $`f'`$ is sought, so $`f''`$ is replaced with a difference quotient of $`f'`$. Carrying this idea to $`n`$ dimensions, the following two vectors defined by the move and the gradient change between two iterates are the basic ingredients.

```math
\mathbf{s}_k = \mathbf{x}_{k+1} - \mathbf{x}_k, \qquad \mathbf{y}_k = \nabla f(\mathbf{x}_{k+1}) - \nabla f(\mathbf{x}_k)
```

By Taylor expansion, $`\mathbf{y}_k \approx H(\mathbf{x}_k)\,\mathbf{s}_k`$, and for a quadratic function exactly $`\mathbf{y}_k = A\mathbf{s}_k`$.

> **Definition:** **Secant condition.** The new Hessian approximation $`B_{k+1}`$ satisfies $`B_{k+1}\mathbf{s}_k = \mathbf{y}_k`$. Written with the inverse approximation $`H_{k+1} = B_{k+1}^{-1}`$, it reads $`H_{k+1}\mathbf{y}_k = \mathbf{s}_k`$, and it is also called the secant equation.

In one dimension the secant condition determines the approximation uniquely as $`B_{k+1} = (f'(x_{k+1}) - f'(x_k))/(x_{k+1} - x_k)`$, which is the secant method of Section 6.1 of Chapter 6 applied to $`f'`$. The multidimensional secant condition is the natural generalization of the one-dimensional secant condition, but for $`n > 1`$ it gives $`n`$ equations for $`n^2`$ entries and does not determine the matrix uniquely [11]. An update is therefore chosen that changes the previous approximation as little as possible. Broyden's method, which imposes the same secant condition on the Jacobian matrix for the systems of nonlinear equations of Section 9 of Chapter 12, is an example of such an update: among the matrices satisfying the secant condition it picks the one closest to the previous approximation in the Frobenius norm, and it converges superlinearly from a good starting point without derivatives [11].

### 6.3 BFGS Update and Its Properties

The most widely used quasi-Newton method, the **BFGS method**, is named after Broyden, Fletcher, Goldfarb, and Shanno, and updates the approximation $`H_k`$ of the inverse Hessian as follows [6].

```math
H_{k+1} = \left(I - \rho_k\,\mathbf{s}_k\mathbf{y}_k^T\right) H_k \left(I - \rho_k\,\mathbf{y}_k\mathbf{s}_k^T\right) + \rho_k\,\mathbf{s}_k\mathbf{s}_k^T, \qquad \rho_k = \frac{1}{\mathbf{y}_k^T\mathbf{s}_k}
```

The search direction is $`\mathbf{d}_k = -H_k\nabla f(\mathbf{x}_k)`$, and with the step size $`t_k`$ chosen by line search, $`\mathbf{x}_{k+1} = \mathbf{x}_k + t_k\mathbf{d}_k`$. The first approximation is usually $`H_0 = I`$. The update formula yields the following properties.

1. **Symmetry.** With $`V = I - \rho_k\mathbf{y}_k\mathbf{s}_k^T`$, $`H_{k+1} = V^T H_k V + \rho_k\mathbf{s}_k\mathbf{s}_k^T`$, so if $`H_k`$ is symmetric, so is $`H_{k+1}`$.
2. **Secant condition.** Since $`V\mathbf{y}_k = \mathbf{y}_k - \rho_k\mathbf{y}_k(\mathbf{s}_k^T\mathbf{y}_k) = \mathbf{0}`$, it follows that $`H_{k+1}\mathbf{y}_k = \rho_k\mathbf{s}_k(\mathbf{s}_k^T\mathbf{y}_k) = \mathbf{s}_k`$.
3. **Positive definiteness.** If $`H_k`$ is positive definite and $`\mathbf{y}_k^T\mathbf{s}_k > 0`$, then $`H_{k+1}`$ is positive definite. For $`\mathbf{z} \ne \mathbf{0}`$, both terms of $`\mathbf{z}^T H_{k+1}\mathbf{z} = (V\mathbf{z})^T H_k (V\mathbf{z}) + \rho_k(\mathbf{s}_k^T\mathbf{z})^2`$ are nonnegative. If both were 0, then $`\mathbf{s}_k^T\mathbf{z} = 0`$, so $`V\mathbf{z} = \mathbf{z} - \rho_k\mathbf{y}_k(\mathbf{s}_k^T\mathbf{z}) = \mathbf{z} \ne \mathbf{0}`$ and the first term would be positive, a contradiction.
4. **Cost.** The update uses matrix-vector products and outer products, costs $`O(n^2)`$, and solves no linear system. Newton's method costs $`O(n^3)`$ per iteration.

If $`H_k`$ is positive definite, $`\nabla f^T\mathbf{d}_k = -\nabla f^T H_k\nabla f < 0`$, so the BFGS direction is a descent direction. A line search that satisfies the curvature condition of Section 2.3 guarantees $`\mathbf{y}_k^T\mathbf{s}_k > 0`$, and implementations that use only the Armijo condition skip the update when $`\mathbf{y}_k^T\mathbf{s}_k`$ is not large enough.

> **Key Point:** The BFGS update satisfies the secant condition $`H_{k+1}\mathbf{y}_k = \mathbf{s}_k`$ and keeps the approximation symmetric positive definite when $`\mathbf{y}_k^T\mathbf{s}_k > 0`$. It uses only first derivatives and solves no linear system, yet converges superlinearly near a minimizer [6].

### 6.4 Worked Example on the Rosenbrock Function

The same backtracking line search ($`c_1 = 10^{-4}`$, $`\beta = 0.5`$) is used with only the direction changed, comparing the steepest descent direction with the BFGS direction. The code skips the update when $`\mathbf{y}^T\mathbf{s}`$ is not large enough.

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

Until the gradient norm falls below $`10^{-6}`$, the steepest descent direction takes 13,756 iterations and BFGS takes 34. The Hessian matrix at the minimizer has eigenvalues 0.3994 and 1001.6, so $`\kappa \approx 2508`$, which by Section 1.2 is why the steepest descent direction is slow. Over the last five BFGS iterations, the factor by which the error shrinks per iteration falls from about 0.3 to 0.01-0.03, showing superlinear convergence, faster than linear convergence with a constant factor. At the end, each entry of $`H_k`$ is within about 1% of the corresponding entry of the true inverse Hessian at the minimizer. This results from the secant condition matching the curvature along the recent direction of motion at every iteration.

### 6.5 L-BFGS and the Two-Loop Recursion

The $`H_k`$ of BFGS is a dense matrix even when the Hessian matrix is sparse, so $`n^2`$ entries must be stored [6]. With $`n = 10^6`$ there are $`10^{12}`$ entries, 8 TB in 8-byte double precision. **L-BFGS (limited-memory BFGS)** stores only the most recent $`m`$ pairs $`(\mathbf{s}_i, \mathbf{y}_i)`$ and computes the product $`H_k\nabla f(\mathbf{x}_k)`$ directly without forming the matrix [6]. One iteration costs $`O(n)`$, one product takes about $`4mn`$ operations, and $`m = 5`$ is common [6]. Its convergence is proved only to be linear, but in practice it performs much better than gradient descent [6].

The product is computed by the **two-loop recursion** [6]. Let $`H`$ denote the matrix obtained from $`H_0 = \gamma I`$ by applying the BFGS updates with the stored pairs in order. The first loop starts with $`\mathbf{q} = \mathbf{g}`$ and goes backward from the most recent pair, computing $`a_i = \rho_i\mathbf{s}_i^T\mathbf{q}`$ and $`\mathbf{q} \leftarrow \mathbf{q} - a_i\mathbf{y}_i`$. The second loop starts with $`\mathbf{z} = \gamma\mathbf{q}`$ and goes forward from the oldest pair, computing $`b_i = \rho_i\mathbf{y}_i^T\mathbf{z}`$ and $`\mathbf{z} \leftarrow \mathbf{z} + \mathbf{s}_i(a_i - b_i)`$, and the result $`\mathbf{z}`$ is $`H\mathbf{g}`$. Each loop performs $`m`$ inner products and additions of vectors of length $`n`$, so it costs $`O(mn)`$. The code below compares the result of the two-loop recursion with that of BFGS updating the matrix explicitly with the same pairs. The initial scaling $`\gamma = \mathbf{s}^T\mathbf{y}/\mathbf{y}^T\mathbf{y}`$ (most recent pair) is the value chosen for this example.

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

The two results differ by $`2.7 \times 10^{-17}`$, at the level of roundoff error, so the two-loop recursion computes the same product without an $`n \times n`$ matrix. The second line confirms that the updated matrix satisfies the secant condition $`H\mathbf{y}_m = \mathbf{s}_m`$ of the most recent pair. In SciPy `minimize(method='L-BFGS-B')`, the number of stored pairs $`m`$ is the `maxcor` option, which the documentation describes as the maximum number of variable metric corrections used to define the limited memory matrix [12]. The B in the name means that the method handles bound constraints on the variables [13].

### 6.6 BFGS and L-BFGS-B in SciPy

When `method` is not given, `scipy.optimize.minimize` uses one of BFGS, L-BFGS-B, and SLSQP depending on whether there are constraints and bounds, and when `jac` is not given, it approximates the gradient by 2-point finite differences [13]. In the result object `OptimizeResult`, `nit` is the number of iterations, and `nfev`, `njev`, and `nhev` are the numbers of evaluations of the objective, the Jacobian (gradient), and the Hessian matrix [14]. Section 12.2 of Chapter 7 compared BFGS and the Nelder-Mead method on a two-dimensional quadratic function. Here the comparison uses the 10-dimensional Rosenbrock function $`f(\mathbf{x}) = \sum_{i=1}^{9}\left[100(x_{i+1} - x_i^2)^2 + (1 - x_i)^2\right]`$ defined by SciPy's `rosen`.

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

BFGS with the gradient supplied uses 110 function evaluations for 96 iterations. There are more evaluations than iterations because in some iterations the line search tried more than one step. Without `jac`, the iteration count is almost the same at 95, but `nfev` becomes 1,210, 11 times as many. Each gradient (110 in `njev`) needs 10 more function evaluations for the componentwise differences ($`110 \times 11 = 1210`$). The final $`f`$ also worsens from $`3.5 \times 10^{-14}`$ to $`6.2 \times 10^{-11}`$, because of the error of the finite-difference gradient (Section 2.4 of Chapter 21). In dimension $`n`$ each gradient needs $`n`$ more function evaluations, so for high-dimensional problems the gradient is obtained analytically or by the automatic differentiation of Section 9 of Chapter 21 and passed as `jac`. L-BFGS-B used 69 iterations and 83 evaluations, fewer than BFGS in this example. The Nelder-Mead method uses no gradients, so it needed 3,688 iterations and 5,096 evaluations, a much wider gap than in the two-dimensional example of Section 12.2 of Chapter 7 (95 versus 6). The early stop of L-BFGS-B on the Antoine equation fit in Section 6.2 of Chapter 15 is also related to this test. L-BFGS-B stops when the largest component of the projected gradient falls to `gtol` or below [12], so when parameter magnitudes differ greatly or the valley is long and narrow, it can stop too early where the gradient is small.

---

<br>

## 7. Trust Region Methods

### 7.1 Trust Region Subproblem

Line search methods first fix a direction and then choose a distance. A **trust region method** does the reverse: it first fixes a radius $`\Delta`$ within which the quadratic model can be trusted, and then chooses the step that minimizes the model within it [15].

```math
\min_{\mathbf{p}}\ m(\mathbf{p}) = \mathbf{g}^T\mathbf{p} + \frac{1}{2}\mathbf{p}^T B\,\mathbf{p}, \qquad \text{subject to } \|\mathbf{p}\| \le \Delta
```

Here $`\mathbf{g}`$ is the gradient at the current point and $`B`$ is the Hessian matrix or an approximation of it, and the constant term $`f(\mathbf{x}_k)`$ is omitted because it does not affect the minimizer [15]. If $`B`$ is positive definite and the Newton step $`-B^{-1}\mathbf{g}`$ lies inside the region, it is the solution. Otherwise the solution has the form $`\mathbf{p} = -(B + \lambda I)^{-1}\mathbf{g}`$, where $`\lambda > 0`$ is chosen so that $`\|\mathbf{p}\| = \Delta`$ and $`B + \lambda I`$ is positive semidefinite [15]. Adding $`\lambda I`$ raises every eigenvalue of $`B`$ by $`\lambda`$, so the step is well defined even where $`B`$ is not positive definite. Besides solving the subproblem exactly, there are approximate solvers such as the dogleg method and Steihaug's method, which uses conjugate gradients [15].

### 7.2 Radius Adjustment

Whether to accept the step and what the next radius is are decided by the ratio of the actual reduction to the reduction predicted by the model [15].

```math
r_k = \frac{f(\mathbf{x}_k) - f(\mathbf{x}_k + \mathbf{p}_k)}{m(\mathbf{0}) - m(\mathbf{p}_k)}
```

A value of $`r_k`$ near 1 means the model fit well. The step is accepted if $`r_k`$ exceeds a constant $`\eta \in [0, 1/4)`$, and otherwise the iterate stays at $`\mathbf{x}_k`$ [15]. The radius is changed as follows, following the strategy of Nocedal and Wright [15].

| Condition | Next radius |
|:-----|:-----|
| $`r_k < 1/4`$ | $`\Delta_{k+1} = \Delta_k/4`$ |
| $`r_k > 3/4`$ and $`\Vert\mathbf{p}_k\Vert = \Delta_k`$ | $`\Delta_{k+1} = \min(2\Delta_k, \Delta_{\max})`$ |
| Otherwise | $`\Delta_{k+1} = \Delta_k`$ |

*Table 2. Adjustment of the trust region radius by the gain ratio*

This is the same idea as the adaptive step size control of Sections 1.2 and 3.3 of Chapter 23. There the local error was estimated from the difference of two approximations to shrink or grow the step size, and here the radius shrinks or grows according to how well the model's prediction held. SciPy `minimize` provides trust region methods such as `trust-ncg`, `trust-krylov`, and `trust-exact` [13]. These methods spend the cost of solving a subproblem in each iteration, so they cannot be compared with other methods by iteration counts alone.

### 7.3 Relation to the Levenberg-Marquardt Method

The Levenberg-Marquardt method of Section 6.3 of Chapter 15 added $`\mu I`$ to the normal equations of the Gauss-Newton method and solved $`(Z^TZ + \mu I)\,\Delta\mathbf{a} = Z^T\mathbf{d}`$. This step minimizes the linearized residual plus a penalty, $`\|\mathbf{d} - Z\Delta\mathbf{a}\|^2 + \mu\|\Delta\mathbf{a}\|^2`$. It has the same stationarity condition as the trust region subproblem that minimizes the same linearization subject to $`\|\Delta\mathbf{a}\| \le \Delta`$, with the Lagrange multiplier playing the role of the damping factor $`\mu`$ [15]. A larger $`\mu`$ corresponds to a smaller trust radius, so the Levenberg-Marquardt method is a trust region method that uses the Gauss-Newton model and controls the radius indirectly through the damping factor [15].

The two limits make this relation visible. As $`\mu \to 0`$ the step becomes the Gauss-Newton step. For large $`\mu`$, $`\Delta\mathbf{a} \approx Z^T\mathbf{d}/\mu`$, and since the gradient of the sum of squared errors is $`-2Z^T\mathbf{d}`$, this is a short steepest descent step along the negative gradient. This is what Section 6.3 of Chapter 15 meant by saying that the Levenberg-Marquardt method moves between the Gauss-Newton method and steepest descent. The `'trf'` method that `least_squares` uses by default in Section 6.6 of Chapter 15 is also, as its name says, a trust region method.

### 7.4 Comparison of Methods

| Method | Information used | Cost per iteration | Convergence and features |
|:-----|:-----|:-----|:-----|
| Gradient descent | Gradient | Gradient evaluation and $`O(n)`$ | Linear, iterations proportional to $`\kappa`$ (Section 1.2) |
| Heavy ball, NAG | Gradient | Gradient evaluation and $`O(n)`$ | On quadratics, iterations proportional to $`\sqrt{\kappa}`$ (Section 3.2) |
| SGD | Mini-batch gradient | Mini-batch gradient evaluation and $`O(n)`$ | $`O(1/k)`$ with a decreasing learning rate (Section 4.3) |
| Adam | Mini-batch gradient | Mini-batch gradient evaluation and $`O(n)`$ | Step invariant to diagonal rescaling of the gradient (Section 5.2) |
| Newton | Gradient, Hessian matrix | Hessian evaluation and $`O(n^3)`$ | Quadratic near a minimizer (Section 11 of Chapter 7) |
| BFGS | Gradient | Gradient evaluation and $`O(n^2)`$ | Superlinear near a minimizer (Section 6.3) |
| L-BFGS | Gradient | Gradient evaluation and $`O(mn)`$ | Proved linear, faster than gradient descent in practice (Section 6.5) |
| Trust region | Gradient, Hessian matrix or approximation | Solving the subproblem | Shrinks the radius and proceeds when the model fits poorly (Section 7.2) |

*Table 3. Comparison of the optimization methods covered in this chapter*

Neural network training, with large data and noisy gradients, uses SGD, momentum, and the Adam family. When gradients can be computed exactly, BFGS is used for problems small enough to store the BFGS matrix and L-BFGS for larger ones. For problems that minimize a sum of squared residuals, the Gauss-Newton and Levenberg-Marquardt methods of Chapter 15, which exploit that structure, have the advantage.

---

<br>

## Concept Applications

**True/False Check:**

| Statement | Judgment and Reason |
|:-----|:-----|
| Fixed-step gradient descent converges faster with a larger step size. | **F.** For $`\alpha \ge 2/\lambda_{\max}`$ the spectral radius is at least 1 and the iteration diverges. In the example of Section 1.4, $`\alpha = 0.22`$ diverges, and even $`\alpha = 0.21`$, just below the limit, is more than twice as slow as the optimum 0.2. |
| The Armijo condition alone cannot prevent steps that are too short. | **T.** Along a descent direction, every sufficiently small $`t`$ satisfies the Armijo condition (Section 2.2). Backtracking prevents this by shrinking from $`t = 1`$, and other searches by the curvature condition (Section 2.3). |
| The heavy ball method with optimal parameters reduces the error of a quadratic function at every iteration. | **F.** At the ends of the spectrum the characteristic equation has a double root, so the error has the form $`(C + Dk)\,r^k`$ and can grow during the first few iterations (Section 3.2, Figure 2). |
| Since the mini-batch gradient is unbiased, SGD with a constant learning rate also converges to the minimizer. | **F.** Even unbiased, it has variance, so with a constant learning rate it only reaches a region around the optimal value (Section 4.3). The constant learning rate SGD of Figure 3 fluctuates between $`10^{-3}`$ and $`10^{-1}`$. |
| In the first step of Adam, each component moves by about $`\alpha`$ regardless of the gradient magnitude. | **T.** After bias correction $`\hat{\mathbf{m}}_1 = \mathbf{g}_1`$ and $`\hat{\mathbf{v}}_1 = \mathbf{g}_1^2`$, so the step is $`\alpha\,\mathbf{g}_1/(\vert\mathbf{g}_1\vert + \epsilon)`$ (Sections 5.2 and 5.4). |
| The BFGS update preserves positive definiteness even when $`\mathbf{y}_k^T\mathbf{s}_k < 0`$. | **F.** With $`\mathbf{z} = \mathbf{y}_k`$, $`V\mathbf{y}_k = \mathbf{0}`$, so $`\mathbf{z}^T H_{k+1}\mathbf{z} = \rho_k(\mathbf{s}_k^T\mathbf{y}_k)^2 = \mathbf{y}_k^T\mathbf{s}_k < 0`$. This is why the curvature condition is used or the update is skipped (Sections 2.3 and 6.3). |
| Without `jac`, the number of BFGS iterations increases greatly. | **F.** On the 10-dimensional Rosenbrock function the iteration counts are 96 and 95, almost the same, while the function evaluations rise from 110 to 1,210 because of finite differences (Section 6.6). |

---

<br>

## Summary

| Concept | Key Summary |
|:-----|:-----|
| Fixed-step gradient descent | On a quadratic function $`\mathbf{e}_{k+1} = (I - \alpha A)\mathbf{e}_k`$, and it converges for $`0 < \alpha < 2/\lambda_{\max}`$. With the optimal step $`2/(\lambda_{\min} + \lambda_{\max})`$ the rate is $`(\kappa - 1)/(\kappa + 1)`$ and the number of iterations is proportional to $`\kappa`$. |
| Gradient flow | Gradient descent is the forward Euler method for $`d\mathbf{x}/dt = -\nabla f`$, and the upper limit on the learning rate equals the stability condition of the forward Euler method. An ill-conditioned problem has the same structure as a stiff ODE. |
| Armijo condition | $`f(\mathbf{x} + t\mathbf{d}) \le f(\mathbf{x}) + c_1 t\nabla f^T\mathbf{d}`$, requiring part of the decrease predicted by the first-order approximation. It always holds for sufficiently small $`t`$. |
| Backtracking line search | Starts at $`t = 1`$ and shrinks by $`\beta`$ until the Armijo condition holds. It obtains a step that is not too short with few function evaluations. |
| Curvature and Wolfe conditions | $`\nabla f(\mathbf{x} + t\mathbf{d})^T\mathbf{d} \ge c_2\nabla f(\mathbf{x})^T\mathbf{d}`$ prevents short steps and guarantees $`\mathbf{y}^T\mathbf{s} > 0`$. Together with the Armijo condition it forms the Wolfe conditions. |
| Heavy ball method | Adds $`\mu`$ times the previous step to the gradient step. On a quadratic function the rate with optimal parameters is $`(\sqrt{\kappa} - 1)/(\sqrt{\kappa} + 1)`$, so the number of iterations is proportional to $`\sqrt{\kappa}`$. |
| Nesterov's accelerated gradient | Computes the gradient at the point reached by first moving by the previous step. It achieves $`O(1/k^2)`$ on smooth convex functions, and the asymptotic advantage disappears with stochastic gradients. |
| Mini-batch SGD | The average gradient over a random subset is unbiased with variance inversely proportional to the batch size. A constant learning rate only reaches a region around the optimal value, so the learning rate is decreased. |
| Robbins-Monro conditions | $`\sum\alpha_k = \infty`$ and $`\sum\alpha_k^2 < \infty`$. A typical example is $`\alpha_k = \beta/(\gamma + k)`$. |
| AdaGrad and RMSProp | Divide each component by the square root of the sum or moving average of squared gradients. AdaGrad's learning rates can shrink to 0, and RMSProp reduces the influence of old gradients. |
| Adam | Uses moving averages of the first and second moments and corrects the bias with $`1 - \beta^t`$. The step is invariant to diagonal rescaling of the gradient and roughly bounded by $`\alpha`$. |
| AdamW | Separates weight decay from the adaptive scaling and adds it to the update on its own. This is needed because L2 regularization and weight decay are not equivalent in Adam. |
| Secant condition | $`B_{k+1}\mathbf{s}_k = \mathbf{y}_k`$ or $`H_{k+1}\mathbf{y}_k = \mathbf{s}_k`$. It generalizes the one-dimensional secant method to many dimensions and does not determine the matrix uniquely for $`n > 1`$. |
| BFGS update | $`H_{k+1} = (I - \rho\mathbf{s}\mathbf{y}^T)H_k(I - \rho\mathbf{y}\mathbf{s}^T) + \rho\mathbf{s}\mathbf{s}^T`$. It is symmetric, satisfies the secant condition, stays positive definite when $`\mathbf{y}^T\mathbf{s} > 0`$, and converges superlinearly near a minimizer. |
| L-BFGS | Stores only the most recent $`m`$ pairs and computes $`H\mathbf{g}`$ in $`O(mn)`$ by the two-loop recursion. In SciPy's L-BFGS-B, `maxcor` is $`m`$. |
| Interpreting SciPy results | `nit` is the number of iterations, and `nfev` and `njev` are the numbers of function and gradient evaluations. Without `jac`, each gradient costs $`n`$ more function evaluations. |
| Trust region method | Minimizes a quadratic model within a radius and decides acceptance and the radius by the ratio of actual to predicted reduction. The Levenberg-Marquardt method is a trust region method that controls the radius through the damping factor. |

---

<br>

## Self-Check Questions

1. **Range and optimum of the fixed step:** Fixed-step gradient descent is applied to $`f(\mathbf{x}) = \frac{1}{2}\mathbf{x}^T A\mathbf{x}`$ with $`A = \text{diag}(2, 18)`$. Find the range of $`\alpha`$ for convergence, the optimal fixed step, and the convergence rate at that step, and estimate the number of iterations needed to reduce the error by a factor of $`10^{-6}`$.

   <details>
   <summary>Answer</summary>

   The eigenvalues are 2 and 18, so the iteration converges for $`0 < \alpha < 2/18 \approx 0.111`$. The optimal fixed step is $`\alpha^* = 2/(2 + 18) = 0.1`$, where $`|1 - 0.1 \cdot 2| = |1 - 0.1 \cdot 18| = 0.8`$, so the convergence rate is $`0.8 = (9 - 1)/(9 + 1)`$ ($`\kappa = 9`$). The number of iterations follows from $`k \ge \ln 10^6/(-\ln 0.8) = 13.82/0.2231 \approx 61.9`$, so 62 iterations.

   </details>

2. **Backtracking line search:** Backtracking line search ($`c_1 = 10^{-4}`$, $`\beta = 0.5`$) is applied to $`f(x) = x^2`$ at $`x = 1`$ along the steepest descent direction $`d = -f'(1) = -2`$. Compute $`f(x + td)`$ and the right-hand side of the Armijo condition for each trial and find the accepted $`t`$.

   <details>
   <summary>Answer</summary>

   Here $`f(1) = 1`$ and $`f'(1)\,d = 2 \cdot (-2) = -4`$. For $`t = 1`$, $`x + td = -1`$ and $`f = 1`$, and the right-hand side is $`1 + 10^{-4} \cdot 1 \cdot (-4) = 0.9996`$, so $`1 > 0.9996`$ and the step is rejected. The function value did not decrease; the step jumped to the same height on the opposite side of the minimizer. For $`t = 0.5`$, $`x + td = 0`$ and $`f = 0`$, and the right-hand side is $`1 - 0.0002 = 0.9998`$, so the step is accepted. The result $`x = 0`$ is the exact minimizer.

   </details>

3. **Curvature condition and BFGS:** Show that $`\mathbf{y}^T\mathbf{s} > 0`$ for a step satisfying the curvature condition, and explain why this inequality is needed for the BFGS update.

   <details>
   <summary>Answer</summary>

   Since $`\mathbf{s} = t\mathbf{d}`$, $`\mathbf{y}^T\mathbf{s} = t(\nabla f(\mathbf{x} + t\mathbf{d})^T\mathbf{d} - \nabla f(\mathbf{x})^T\mathbf{d})`$. By the curvature condition the parenthesis is at least $`(c_2 - 1)\nabla f(\mathbf{x})^T\mathbf{d}`$, which is positive because $`c_2 < 1`$ and $`\nabla f(\mathbf{x})^T\mathbf{d} < 0`$ along a descent direction. The BFGS update divides by $`\rho = 1/(\mathbf{y}^T\mathbf{s})`$, and when $`\mathbf{y}^T\mathbf{s} > 0`$, $`\mathbf{z}^T H_{k+1}\mathbf{z} = (V\mathbf{z})^T H_k (V\mathbf{z}) + \rho(\mathbf{s}^T\mathbf{z})^2 > 0`$, so positive definiteness is preserved. If $`\mathbf{y}^T\mathbf{s} < 0`$, this value is negative at $`\mathbf{z} = \mathbf{y}`$, and the guarantee that the next direction is a descent direction is lost.

   </details>

4. **Gain from momentum:** For a quadratic function with $`\kappa = 100`$, find the convergence rates of gradient descent with the optimal fixed step and of the heavy ball method with optimal parameters, and estimate for each the number of iterations needed to reduce the error by a factor of $`10^{-8}`$.

   <details>
   <summary>Answer</summary>

   For gradient descent, $`(100 - 1)/(100 + 1) = 0.9802`$ and $`-\ln 0.9802 = 0.0200`$, so $`\ln 10^8/0.0200 = 18.42/0.0200 \approx 921`$ iterations. For the heavy ball method, $`(10 - 1)/(10 + 1) = 0.8182`$ and $`-\ln 0.8182 = 0.2007`$, so $`18.42/0.2007 \approx 92`$ iterations. The ratio is about $`10 = \sqrt{\kappa}`$. In the experiment of Section 3.4, gradient descent took 922 iterations, matching the prediction, and the heavy ball method took 117, slightly more than predicted because of the factor $`k`$ from the double roots.

   </details>

5. **Bias correction in Adam:** With $`\beta_1 = 0.9`$ and a constant gradient $`g = 2`$ at every step, find $`m_1`$, $`m_2`$, and $`\hat{m}_2`$. Explain why the uncorrected $`m_2`$ is smaller than $`g`$.

   <details>
   <summary>Answer</summary>

   The values are $`m_1 = 0.9 \cdot 0 + 0.1 \cdot 2 = 0.2`$, $`m_2 = 0.9 \cdot 0.2 + 0.1 \cdot 2 = 0.38`$, and $`\hat{m}_2 = 0.38/(1 - 0.9^2) = 0.38/0.19 = 2`$. With a constant gradient, $`m_t = (1 - \beta_1^t)\,g`$. The weight $`\beta_1^t`$ left on the initial value $`m_0 = 0`$ biases it toward 0, so $`m_2 = 0.19 \cdot 2 = 0.38`$ is smaller than $`g`$, and dividing by $`1 - \beta_1^t`$ removes the bias.

   </details>

6. **BFGS in one dimension:** Show that for $`n = 1`$ the BFGS update becomes $`H_{k+1} = s_k/y_k`$, and explain why BFGS iteration with step size 1 is the secant method of Section 6.1 of Chapter 6 applied to $`f'`$.

   <details>
   <summary>Answer</summary>

   For $`n = 1`$, $`1 - \rho_k s_k y_k = 1 - 1 = 0`$, so the first term vanishes and $`H_{k+1} = \rho_k s_k^2 = s_k^2/(y_k s_k) = s_k/y_k`$. The next iterate is $`x_{k+2} = x_{k+1} - H_{k+1} f'(x_{k+1}) = x_{k+1} - f'(x_{k+1})\,\frac{x_{k+1} - x_k}{f'(x_{k+1}) - f'(x_k)}`$, which is the formula of the secant method that finds a root of the function $`f'`$ from the two most recent points. In one dimension the secant condition determines the approximation uniquely, so BFGS is the secant method itself.

   </details>

7. **Interpreting SciPy results:** Explain with `njev` and the dimension why `nfev` is 1,210 for BFGS without `jac` in Section 6.6. If the same approach on a 100-dimensional problem gave `njev` of 200, what would `nfev` be approximately? Assume that the line search uses as many function evaluations as `njev`.

   <details>
   <summary>Answer</summary>

   A 2-point finite difference needs one more function evaluation per component for each gradient, which is 10 in 10 dimensions. The 110 gradient computations take $`110 \times 10 = 1100`$ evaluations, and adding the 110 function values computed by the line search gives 1,210. In 100 dimensions with `njev` of 200, about $`200 \times 100 + 200 = 20{,}200`$ evaluations are expected. In high dimensions most function evaluations go to finite differences, so passing the gradient directly matters.

   </details>

8. **Trust region radius:** A step with $`\|\mathbf{p}_k\| = 1`$ found with radius $`\Delta_k = 1`$ has predicted reduction 0.5 and actual reduction 0.1. With $`\eta = 0.1`$, decide whether the step is accepted and find the next radius. What happens if the actual reduction is 0.45? Take $`\Delta_{\max} = 10`$.

   <details>
   <summary>Answer</summary>

   The gain ratio is $`r_k = 0.1/0.5 = 0.2`$. Since $`0.2 > \eta = 0.1`$, the step is accepted, but $`r_k < 1/4`$, so the next radius shrinks to $`\Delta_{k+1} = 1/4 = 0.25`$. If the actual reduction is 0.45, then $`r_k = 0.9 > 3/4`$ and the step touches the boundary ($`\|\mathbf{p}_k\| = \Delta_k`$), so the step is accepted and the radius grows to $`\min(2, 10) = 2`$.

   </details>

---

<br>

## References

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
