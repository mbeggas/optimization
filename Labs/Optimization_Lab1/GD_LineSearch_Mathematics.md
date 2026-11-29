# Mathematical Reference — Lab 1: Gradient Descent and Line Search

**Course:** Optimization  
**Companion:** [`GD_LineSearch_Lab1_Compact.ipynb`](GD_LineSearch_Lab1_Compact.ipynb)  
**Scope:** Fixed-step gradient descent, exact line search, Armijo/Wolfe, and computational cost. **Conditioning and Newton's method are reserved for a separate lab.**

This document develops the mathematical models and their geometric interpretation. It intentionally **does not provide solutions to the notebook's assessed questions**. Read the relevant section when necessary, then make predictions in the notebook *before running the corresponding experiment*.

## 1. Linear-regression objective: model, gradient, Hessian

### 1.1 The optimization problem

We observe $n$ feature vectors $x_i\in\mathbb R^p$ with scalar targets $y_i$. A linear model predicts $\widehat y_i=x_i^\top w$. We want one parameter vector $w\in\mathbb R^p$ whose predictions fit the observations.

Define the design matrix $X\in\mathbb R^{n\times p}$ with row $i$ equal to $x_i^\top$, the target vector $y\in\mathbb R^n$, and the residual $r(w)=Xw-y$. We minimize

$$
f(w)=\frac{1}{2n}\|Xw-y\|_2^2
=\frac{1}{2n}\sum_{i=1}^n(x_i^\top w-y_i)^2.
$$

The factor $1/2$ simplifies differentiation; minimizing this is equivalent to minimizing the mean squared error.

### 1.2 From residuals to the gradient

The derivative of the $i$-th residual with respect to $w_j$ is $x_{ij}$. By the chain rule,

$$
\frac{\partial f}{\partial w_j}=\frac1n\sum_{i=1}^n(x_i^\top w-y_i)x_{ij}.
$$

Collecting the $p$ derivatives,

$$\boxed{g(w)=\nabla f(w)=\frac1n X^\top(Xw-y).}$$

The gradient combines the prediction errors, weighted by the features responsible for them. In Euclidean geometry, $-g$ is the direction of steepest local decrease.

### 1.3 Hessian and minimizer

Differentiating once more yields

$$\boxed{H=\nabla^2f(w)=\frac1nX^\top X.}$$

The Hessian is independent of $w$: the objective is quadratic. If $X$ has full column rank, $H$ is positive definite and the unique minimizer $w^\star$ satisfies

$$Hw^\star=\frac1nX^\top y.$$

Using $g(w^\star)=0$ and the exact quadratic expansion,

$$\boxed{f(w)-f(w^\star)=\frac12(w-w^\star)^\top H(w-w^\star),\qquad g(w)=H(w-w^\star).}$$

**Geometric meaning:** level sets are ellipsoids in parameter space; the Hessian determines their curvature. In this lab, the Hessian is used to characterize a quadratic line function, not to construct a Newton step.

## 2. Fixed-step gradient descent

### 2.1 One direction, one step size

A gradient-descent iteration chooses $d_k=-g_k$ and a step size $\alpha>0$:

$$\boxed{w_{k+1}=w_k-\alpha g_k.}$$

For a smooth function, the first-order approximation is

$$f(w_k-\alpha g_k)\approx f(w_k)-\alpha\|g_k\|_2^2.$$

It suggests that a sufficiently small positive step decreases the objective locally. It does **not** say that every positive step decreases it: the linear approximation becomes inaccurate for larger displacements.

### 2.2 Exact error iteration for a quadratic

Let $e_k=w_k-w^\star$. Because $g_k=He_k$,

$$\boxed{e_{k+1}=(I-\alpha H)e_k.}$$

In one dimension, $f(x)=\frac12\lambda(x-x^\star)^2$ gives

$$e_{k+1}=(1-\alpha\lambda)e_k.$$

The multiplier controls successive errors. A magnitude smaller than one contracts the error; a negative multiplier reverses its sign; a magnitude larger than one amplifies it. A sign change of the parameter error does not necessarily mean the *loss* oscillates upward and downward.

### 2.3 General quadratic: stability boundary

For symmetric positive-definite $H$, choose orthonormal eigenvectors $q_i$ with $Hq_i=\lambda_iq_i$ and express $e_k=\sum_i c_{i,k}q_i$. Then

$$c_{i,k+1}=(1-\alpha\lambda_i)c_{i,k}.$$

Thus convergence **for every initial point** requires every factor to have magnitude below one:

$$|1-\alpha\lambda_i|<1\quad\forall i
\quad\Longleftrightarrow\quad
\boxed{0<\alpha<\frac{2}{L}},\qquad L=\lambda_{\max}(H).$$

This eigenvalue statement is a *theoretical explanation of the safe-step boundary*. The notebook applies the scalar $\alpha$ in the **original coordinates**. A full investigation of rotated Hessians and the eigenbasis belongs to Lab 2.

## 3. Exact line search

### 3.1 Turn the vector problem into a one-dimensional problem

At a current point $w$, choose a direction $d$ and inspect the line

$$\phi(\alpha)=f(w+\alpha d).$$

Exact line search chooses $\alpha^\star$ minimizing $\phi$ for $\alpha\ge 0$. This solves the problem *along this line only*; it does not choose a different direction.

For the quadratic regression objective,

$$\phi(\alpha)=f(w)+\alpha g^\top d+\frac{\alpha^2}{2}d^\top Hd,$$

so

$$\phi'(\alpha)=g^\top d+\alpha d^\top Hd.$$

If $d$ is a nonzero descent direction and $H\succ0$, setting the derivative to zero yields

$$\boxed{\alpha^\star=-\frac{g^\top d}{d^\top Hd}.}$$

For steepest descent $d=-g$,

$$\boxed{\alpha^\star=\frac{g^\top g}{g^\top Hg}.}$$

Without explicitly forming $H$, the denominator is

$$g^\top Hg=\frac1n\|Xg\|^2.$$

### 3.2 Geometric interpretation

The scalar parabola $\phi(\alpha)$ has its minimum where the derivative along the search direction vanishes. At the new point,

$$0=\phi'(\alpha^\star)=g_{k+1}^\top d_k.$$

For $d_k=-g_k$,

$$\boxed{g_{k+1}^\top g_k=0.}$$

This is a statement about **successive gradients**, not about the gradient being zero after one step. The current line can be optimally searched without passing through $w^\star$.

### 3.3 Compare methods fairly

To compare fixed-step and exact-search GD, start at the same $w_0$ and stop at the same target relative suboptimality

$$\frac{f(w_k)-f(w^\star)}{f(w_0)-f(w^\star)}\le\varepsilon.$$

A per-iteration comparison and a computational-cost comparison answer different questions.

## 4. Armijo and Wolfe conditions

### 4.1 Why accept an approximate step?

Finding the exact minimum of $\phi$ may take many function/derivative evaluations on a general model. Line-search rules can instead accept a step that meets mathematical quality criteria.

Assume $d$ is a descent direction: $\phi'(0)=g^\top d<0$.

**Armijo sufficient decrease** requires

$$\boxed{\phi(\alpha)\le\phi(0)+c_1\alpha\phi'(0)},\qquad 0<c_1<1.$$

The right-hand side is a line with a negative slope smaller in magnitude than the tangent at zero. It asks for an actual decrease proportional to the initial slope and the step length. Armijo does **not** require the best possible step.

### 4.2 Backtracking

Choose an initial trial $\alpha_0>0$ and shrinkage $\beta\in(0,1)$. Evaluate the trials

$$\alpha_0,\ \alpha_0\beta,\ \alpha_0\beta^2,\ldots$$

until Armijo holds. If no acceptable step is found within the allowed trials, the implementation should report failure rather than silently returning an unverified step.

For a strictly convex quadratic line function, write

$$\phi(\alpha)=\phi(0)+\alpha\phi'(0)+\frac{h}{2}\alpha^2,\qquad h>0.$$

Using $\alpha^\star=-\phi'(0)/h$, the Armijo condition reduces to

$$\boxed{0<\alpha\le 2(1-c_1)\alpha^\star.}$$

The accepted interval need not stop at $\alpha^\star$: sufficient decrease and exact minimization are different criteria.

### 4.3 Wolfe conditions

The **weak Wolfe curvature condition** is

$$\boxed{\phi'(\alpha)\ge c_2\phi'(0)},\qquad c_1<c_2<1.$$

The **strong Wolfe curvature condition** is

$$\boxed{|\phi'(\alpha)|\le c_2|\phi'(0)|.}$$

A weak Wolfe step satisfies both Armijo and weak curvature; a strong Wolfe step satisfies both Armijo and strong curvature. The curvature conditions reject steps that retain too steep a slope or, for strong Wolfe, overshoot with too large a slope in the opposite direction.

For a quadratic, $\phi'(\alpha)=h(\alpha-\alpha^\star)$; this equation is enough to derive acceptance intervals and compare them graphically.

### 4.4 A common implementation mistake

The Armijo threshold contains the product **$c_1\alpha\phi'(0)$**. Omitting $\alpha$ changes the condition as the trial step shrinks, potentially making an apparently harmless implementation behave incorrectly. Compare code term-by-term with the mathematical inequality.

## 5. Computational cost and a one-probe Taylor estimate

### 5.1 Evaluating a line function can be expensive

In a black-box line-search setting, $\phi(\alpha)$ is evaluated by running the underlying model. The notebook uses a simple, **idealized** cost model measured in data passes:

| Operation | Idealized passes |
|---|---:|
| Evaluate $\phi(\alpha)$ | 1 |
| Evaluate $\phi'(\alpha)$ via a gradient | 2 |
| Evaluate the gradient at the current iterate | 2 |

The notebook's reported total counts use this idealized model; the demonstration driver separately evaluates the baseline loss, which can add computational work in the literal implementation. Therefore, treat the tally as a **model-based comparison**, not a hardware runtime benchmark.

**Numerical exact search** can bracket a root of $\phi'$ and then bisect until a numerical tolerance is reached. **Armijo** evaluates successive candidate $\phi$ values. The **Taylor rule** uses the known $\phi(0)$ and $\phi'(0)$ plus one probe $\phi(h)$.

### 5.2 Estimate the curvature from one probe

The second-order Taylor model at $\alpha=0$ is

$$\phi(h)\approx\phi(0)+h\phi'(0)+\frac{h^2}{2}\phi''(0).$$

Rearranging,

$$\boxed{\widehat{\phi''(0)}=\frac{2[\phi(h)-\phi(0)-h\phi'(0)]}{h^2}.}$$

Minimize the quadratic model to obtain

$$\boxed{\alpha_{\mathrm{Taylor}}=-\frac{\phi'(0)}{\widehat{\phi''(0)}}.}$$

For this lab's quadratic objective, the Taylor expansion is exact, so the one-probe curvature estimate is mathematically exact (up to numerical rounding). For a non-quadratic objective, its quality depends on local smoothness and the probe length; a practical implementation needs safeguards for nonpositive or inaccurate curvature.

### 5.3 What is the right notion of efficiency?

Distinguish (i) decrease on the current step, (ii) iterations to a common tolerance, (iii) objective/gradient evaluation cost, and (iv) wall-clock time. These quantities can rank methods differently. The lab asks you to observe and explain these differences rather than assume a universally best line-search method.

---

## Notation summary

| Symbol | Meaning |
|---|---|
| $w\in\mathbb R^p$ | regression parameters |
| $X\in\mathbb R^{n\times p},\ y\in\mathbb R^n$ | feature matrix and targets |
| $f(w)$ | half mean squared residual |
| $g=\nabla f(w)$ | gradient |
| $H=X^\top X/n$ | Hessian |
| $d=-g$ | steepest-descent search direction |
| $\phi(\alpha)=f(w+\alpha d)$ | one-dimensional line function |
| $\alpha^\star$ | exact line-search minimizer |
| $c_1,c_2,\beta$ | Armijo/Wolfe and backtracking parameters |
| $L$ | largest Hessian eigenvalue |

**For Lab 2:** eigenbasis analysis of non-diagonal Hessians, conditioning, curvature-corrected directions, and the Newton step.
