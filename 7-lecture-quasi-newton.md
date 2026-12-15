# Quasi-Newton methods for optimization

## 1. Why avoid the Hessian Computation?

**Goal.** Motivate replacing the exact Hessian by a cheaper approximation.

Newton's step for optimization uses second-order curvature. That makes each step strong. However, computing and working with the exact Hessian can be expensive:

* **Forming it:** Computing second-order partial derivatives takes up to $n^2$ derivatives. Using symmetry still leaves $n(n+1)/2$ unique entries, which is $O(n^2)$.
* **Storing it:** Holding a dense $n \times n$ matrix in memory takes $O(n^2)$ space.
* **Solving with it:** Solving the step system at each iteration typically costs $O(n^3)$ operations.
* **Availability:** Exact second derivatives are often unavailable analytically or too costly to evaluate repeatedly.

**Idea.** *Learn* curvature from what happens during the search, instead of computing second derivatives.

* Gradient descent is already a crude Newton-like step using the identity matrix $I$ (or $\tfrac{1}{\alpha}I$) in place of curvature. It treats curvature the same in every direction.
Gradient descent step:
$$x_{k+1} = x_k + \alpha_k p_k, \qquad p_k = -g_k$$
Written with the identity matrix 
$I$:$$x_{k+1} = x_k + \alpha_k I p_k = x_k - \alpha_k I g_k$$
View as a damped Newton step:
$$x_{k+1} = x_k - \alpha_k H_k^{-1} g_k \quad \text{with } H_k = I$$
* Quasi-Newton methods aim higher at modest cost. They build a richer picture of curvature from the steps you take and how the gradient shifts along the way.
* Next, we see how this starts in one dimension before extending it to higher dimensions.

## 2. The Secant Method in One-Dimensional Optimization

Consider a scalar optimization problem

$$
f:\mathbb{R}\rightarrow\mathbb{R}.
$$

At a local minimum $x^*$, we have

$$
f'(x^*)=0.
$$

Newton's method for optimization uses

$$
x_{k+1}
=
x_k-\frac{f'(x_k)}{f''(x_k)}.
$$

Equivalently, the Newton step is

$$
p_k
=
-\frac{f'(x_k)}{f''(x_k)},
\qquad
x_{k+1}=x_k+p_k.
$$

The difficulty is that Newton requires the second derivative

$$
f''(x_k),
$$

which may be expensive or unavailable.

The secant idea is to estimate this curvature using only gradients that have already been observed.

---

### 2.1 What does $f''(x)$ represent?

The second derivative measures how the first derivative changes with position:

$$
f''(x)
=
\frac{d f'(x)}{dx}.
$$

Suppose we have already visited two consecutive points

$$
x_{k-1}
\qquad\text{and}\qquad
x_k,
$$

and have computed their gradients

$$
f'(x_{k-1})
\qquad\text{and}\qquad
f'(x_k).
$$

Instead of calculating $f''(x_k)$ analytically, we approximate the derivative of $f'$ by the slope between these two observations:

$$
\boxed{
f''(x_k)
\approx
\frac{
f'(x_k)-f'(x_{k-1})
}{
x_k-x_{k-1}
}.
}
$$

This is the central secant approximation.

The derivative $f'$ is itself a function of $x$. The secant method estimates the slope of this function using two previously observed points.

---

### 2.2 Displacement and gradient change

Define the displacement

$$
\boxed{s_{k-1}=x_k-x_{k-1}}
$$

and the observed change in gradient

$$
\boxed{
y_{k-1}
=
f'(x_k)-f'(x_{k-1})
}
$$

Then the curvature approximation becomes

$$
\boxed{
f''(x_k)
\approx
\frac{y_{k-1}}{s_{k-1}}.
}
$$

Thus, instead of computing curvature from second derivatives, we infer it from what happened during the previous movement:

$$
\boxed{
\text{displacement}
+
\text{change in gradient}
\Longrightarrow
\text{curvature information}.
}
$$

---

### 2.3 Insert the approximation into Newton's method

Newton's step is

$$
p_k
=
-\frac{f'(x_k)}{f''(x_k)}.
$$

Replacing $f''(x_k)$ by the secant approximation gives

$$
p_k
\approx
-f'(x_k)
\frac{s_{k-1}}{y_{k-1}}.
$$

Therefore

$$
\boxed{
p_k
=
-f'(x_k)
\frac{x_k-x_{k-1}}
{f'(x_k)-f'(x_{k-1})}
}
$$

and

$$
\boxed{
x_{k+1}
=
x_k-
f'(x_k)
\frac{x_k-x_{k-1}}
{f'(x_k)-f'(x_{k-1})}.
}
$$

This is the secant method applied directly to optimization.

---

### 2.4 Numerical Example

Consider

$$
\boxed{
f(x)=\frac14x^4-\frac12x^2.
}
$$

Its first and second derivatives are

$$
f'(x)=x^3-x,
$$

and

$$
f''(x)=3x^2-1.
$$

The stationary points satisfy

$$
x^3-x=0,
$$

so

$$
x(x^2-1)=0,
$$

giving

$$
x=-1,\qquad x=0,\qquad x=1.
$$

The points

$$
x=\pm1
$$

are local minima, while $x=0$ is a local maximum.

Suppose we are moving toward the minimum at

$$
x^*=1.
$$

Assume that two consecutive iterates are

$$
x_0=1.5,
\qquad
x_1=1.2.
$$

We will use these two observations to construct the next step.



#### Step 1 — Compute the gradients at the two points

At $x_0=1.5$,

$$
f'(1.5)
=
1.5^3-1.5
=
3.375-1.5
=
1.875.
$$

At $x_1=1.2$,

$$
f'(1.2)
=
1.2^3-1.2
=
1.728-1.2
=
0.528.
$$

Therefore

$$
g_0=1.875,
\qquad
g_1=0.528.
$$

---

#### Step 2 — Calculate the displacement

The previous displacement is

$$
s_0=x_1-x_0.
$$

Thus

$$
s_0
=
1.2-1.5
=
-0.3.
$$

So

$$
\boxed{s_0=-0.3.}
$$

---

#### Step 3 — Calculate the change in gradient

The observed gradient change is

$$
y_0=g_1-g_0.
$$

Therefore

$$
y_0
=
0.528-1.875
=
-1.347.
$$

Hence

$$
\boxed{y_0=-1.347.}
$$

---

#### Step 4 — Estimate the curvature

The secant approximation gives

$$
f''(x_1)
\approx
\frac{y_0}{s_0}.
$$

Therefore

$$
f''(x_1)
\approx
\frac{-1.347}{-0.3}
=
4.49.
$$

Thus the secant method estimates the local curvature as

$$
\boxed{B_1\approx4.49.}
$$

Notice what happened:

$$
x_0\rightarrow x_1
$$

produced a displacement of

$$
-0.3,
$$

while the gradient changed by

$$
-1.347.
$$

From these two observations, the algorithm inferred the curvature.

---

#### Step 5 — Compute the secant step

Using the estimated curvature,

$$
p_1^{\text{sec}}
=
-\frac{f'(x_1)}{B_1}.
$$

Thus

$$
p_1^{\text{sec}}
=
-\frac{0.528}{4.49}
\approx
-0.1176.
$$

Therefore

$$
x_2^{\text{sec}}
=
x_1+p_1^{\text{sec}}
$$

gives

$$
x_2^{\text{sec}}
=
1.2-0.1176
=
1.0824.
$$

Hence

$$
\boxed{
x_2^{\text{sec}}
\approx1.0824.
}
$$

The method has moved closer to the minimum $x^*=1$ without evaluating the second derivative.

---

### 2.5 Comparison with the Exact Newton Step

Because this is an illustrative example, we know the exact second derivative:

$$
f''(x)=3x^2-1.
$$

At

$$
x_1=1.2,
$$

the exact curvature is

$$
f''(1.2)
=
3(1.2)^2-1
=
3(1.44)-1
=
3.32.
$$

Newton therefore uses

$$
p_1^{N}
=
-\frac{f'(1.2)}{f''(1.2)}
=
-\frac{0.528}{3.32}
\approx
-0.1590.
$$

So

$$
x_2^{N}
=
1.2-0.1590
=
1.0410.
$$

Therefore

$$
\boxed{
x_2^{N}\approx1.0410.
}
$$

Compare the two methods:

| Method | Curvature used | Step | New point |
|---|---:|---:|---:|
| Exact Newton | $f''(1.2)=3.32$ | $-0.1590$ | $1.0410$ |
| Secant | $B_1=4.49$ | $-0.1176$ | $1.0824$ |

Newton takes the more accurate step because it uses the instantaneous curvature at $x_1$.

The secant method uses curvature inferred from the interval between $x_0$ and $x_1$.

This distinction is important:

$$
\boxed{
\text{Newton uses instantaneous local curvature.}
}
$$

while

$$
\boxed{
\text{Secant uses curvature inferred from observed gradient change.}
}
$$

![alt text](<figures/Annotated Quartic Double-Well Optimization Plot.png>)

![alt text](<figures/Derivative Curve with Secant and Newton Tangent.png>)

---

### 2.6 Why are the two curvature values different?

The exact Newton curvature is

$$
f''(1.2)=3.32.
$$

The secant approximation gave

$$
B_1=4.49.
$$

This does not mean that the secant approximation is incorrect.

By the mean value theorem, there exists some point

$$
\xi\in(1.2,1.5)
$$

such that

$$
\frac{f'(1.5)-f'(1.2)}
{1.5-1.2}
=
f''(\xi).
$$

Therefore $4.49$ represents the curvature at some intermediate point between the two observations.

The secant method is therefore estimating curvature from the behavior of the function over the previous displacement rather than evaluating the curvature exactly at the current point.

As the iterates become closer,

$$
x_{k-1}\rightarrow x_k,
$$

the secant slope becomes increasingly local, so we expect

$$
\frac{
f'(x_k)-f'(x_{k-1})
}{
x_k-x_{k-1}
}
\rightarrow
f''(x_k).
$$

This explains why the approximation can improve as the optimization progresses.

---

# 3. Multidimensional Secant Relation and Broyden Update

## 3.1 From the 1D Secant Relation to Several Dimensions

Consider

```math
f:\mathbb{R}^n\rightarrow\mathbb{R}.
```

At iteration `k`, let

```math
g_k=\nabla f(x_k).
```

Suppose the algorithm moves from

```math
x_k
```

to

```math
x_{k+1}.
```

Define the displacement

```math
s_k=x_{k+1}-x_k
```

and the corresponding change in gradient

```math
y_k=g_{k+1}-g_k.
```

Using a first-order Taylor expansion of the gradient,

```math
\nabla f(x_k+s_k)
\approx
\nabla f(x_k)+H_k s_k,
```

where

```math
H_k=\nabla^2 f(x_k)
```

is the Hessian.

Since

```math
x_{k+1}=x_k+s_k,
```

we obtain

```math
g_{k+1}
\approx
g_k+H_k s_k.
```

Therefore,

```math
y_k
=
g_{k+1}-g_k
\approx
H_k s_k.
```

Hence,

```math
\boxed{
y_k\approx H_k s_k
}
```

This is the multidimensional analogue of the one-dimensional relation

```math
\Delta f'
\approx
f''\,\Delta x.
```

In one dimension, we can divide by the displacement:

```math
f''(x_k)
\approx
\frac{y_k}{s_k}.
```

In several dimensions, however, `s_k` and `y_k` are vectors, so we cannot divide one by the other.

Instead, we look for a matrix that maps the observed displacement `s_k` into the observed gradient change `y_k`.

---

## 3.2 The Multidimensional Secant Equation

Let

```math
H_k
```

denote an approximation of the true Hessian.

We require the new approximation to reproduce the latest observed curvature information:

```math
\boxed{
H_k s_k=y_k.
}
```

This is the **multidimensional secant equation**.

Its meaning is:

> When the Hessian approximation is applied to the displacement that actually occurred, it should reproduce the gradient change that was actually observed.

Thus,

```math
\boxed{
s_k
\quad
\xrightarrow{\;H_k\;}
\quad
y_k.
}
```

The displacement `s_k` tells us how we moved, while `y_k` tells us how the gradient changed because of that movement.

Therefore, the pair

```math
(s_k,y_k)
```

contains curvature information.

---

## 3.3 Why the Secant Equation Is Underdetermined

In one dimension,

```math
Hs=y
```

uniquely gives

```math
H=\frac{y}{s}.
```

In several dimensions, `H` is a matrix.

For example, in two dimensions,

```math
H_k=
\begin{pmatrix}
h_{11} & h_{12}\\
h_{21} & h_{22}
\end{pmatrix}.
```

Let

```math
s_k=
\begin{pmatrix}
s_1\\
s_2
\end{pmatrix},
\qquad
y_k=
\begin{pmatrix}
y_1\\
y_2
\end{pmatrix}.
```

The secant equation

```math
H_k s_k=y_k
```

becomes

```math
\begin{pmatrix}
h_{11} & h_{12}\\
h_{21} & h_{22}
\end{pmatrix}
\begin{pmatrix}
s_1\\
s_2
\end{pmatrix}
=
\begin{pmatrix}
y_1\\
y_2
\end{pmatrix}.
```

Therefore,

```math
\begin{cases}
h_{11}s_1+h_{12}s_2=y_1,\\
h_{21}s_1+h_{22}s_2=y_2.
\end{cases}
```

There are only two equations, but four unknown matrix entries.

More generally, in `n` dimensions:

- `H_k` contains `n^2` entries,
- the secant equation provides only `n` equations.

Therefore,

```math
\boxed{
H_k s_k=y_k
}
```

is an **underdetermined system**.

There are infinitely many matrices `H_k` satisfying the latest secant equation.

We therefore need an additional principle to choose one particular matrix.

---

## 3.4 Broyden's Idea: Update the Previous Approximation

Suppose that from the previous iteration we already have a Hessian approximation

```math
H_{k-1}.
```

Instead of constructing a completely new matrix, Broyden proposes to improve the previous approximation.

Write

```math
\boxed{
H_k=H_{k-1}+\Delta H_k.
}
```

Here,

```math
\Delta H_k
```

is the correction applied to the previous approximation.

The new matrix must satisfy the latest secant equation:

```math
H_k s_k=y_k.
```

Substituting

```math
H_k=H_{k-1}+\Delta H_k
```

gives

```math
(H_{k-1}+\Delta H_k)s_k=y_k.
```

Expanding,

```math
H_{k-1}s_k+\Delta H_k s_k=y_k.
```

Therefore,

```math
\boxed{
\Delta H_k s_k
=
y_k-H_{k-1}s_k.
}
```

---

## 3.5 Interpretation: Correcting the Prediction Error

The previous approximation predicts that the gradient should change by

```math
H_{k-1}s_k.
```

But the actual observed gradient change is

```math
y_k.
```

Therefore,

```math
\boxed{
y_k-H_{k-1}s_k
}
```

is the prediction error of the old Hessian approximation.

Hence,

```math
\boxed{
\Delta H_k s_k
=
\text{observed gradient change}
-
\text{predicted gradient change}.
}
```

In other words,

```math
\boxed{
\Delta H_k s_k
=
\text{prediction error}.
}
```

The role of $\Delta H_k$ is therefore to correct the old curvature model so that it becomes consistent with the latest observation.

However, this equation is still underdetermined: many matrices `\Delta H_k` could correct the prediction error.

Broyden therefore introduces one additional requirement.

---

## 3.6 Minimal Modification Principle

Broyden's principle is:

> Among all matrices satisfying the latest secant equation, choose the one that modifies the previous approximation as little as possible.

Mathematically,

```math
\boxed{
\min_{H_k}
\|H_k-H_{k-1}\|_F
}
```

subject to

```math
\boxed{
H_k s_k=y_k.
}
```

Equivalently, using

```math
H_k=H_{k-1}+\Delta H_k,
```

we can write

```math
\boxed{
\min_{\Delta H_k}
\|\Delta H_k\|_F
}
```

subject to

```math
\boxed{
\Delta H_k s_k
=
y_k-H_{k-1}s_k.
}
```

Here,

```math
\|A\|_F
```

is the **Frobenius norm** of a matrix:

```math
\boxed{
\|A\|_F
=
\sqrt{
\sum_{i,j} a_{ij}^2
}.
}
```

Therefore, minimizing

```math
\|H_k-H_{k-1}\|_F
```

means choosing the matrix whose entries change the least overall.

The goal is to preserve as much as possible of the previously learned curvature information while incorporating the newest observation.

---

## 3.7 Broyden's Rank-One Update

The solution of the minimal-modification problem is

```math
\boxed{
H_k
=
H_{k-1}
+
\frac{
\left(y_k-H_{k-1}s_k\right)s_k^T
}{
s_k^Ts_k
}.
}
```

This can be written as

```math
\boxed{
\text{new approximation}
=
\text{old approximation}
+
\text{correction}.
}
```

where the correction is

```math
\boxed{
\Delta H_k
=
\frac{
\left(y_k-H_{k-1}s_k\right)s_k^T
}{
s_k^Ts_k
}.
}
```

The term

```math
y_k-H_{k-1}s_k
```

is the prediction error, while

```math
\frac{s_k^T}{s_k^Ts_k}
```

determines how this correction is applied along the observed displacement direction.

---

## 3.8 Verifying the Secant Equation

We can verify that the Broyden update satisfies

```math
H_k s_k=y_k.
```

Starting from

```math
H_k
=
H_{k-1}
+
\frac{
\left(y_k-H_{k-1}s_k\right)s_k^T
}{
s_k^Ts_k
},
```

multiply by `s_k`:

```math
H_k s_k
=
H_{k-1}s_k
+
\frac{
\left(y_k-H_{k-1}s_k\right)s_k^Ts_k
}{
s_k^Ts_k
}.
```

The scalar `s_k^Ts_k` cancels:

```math
H_k s_k
=
H_{k-1}s_k
+
y_k
-
H_{k-1}s_k.
```

Therefore,

```math
\boxed{
H_k s_k=y_k.
}
```

Thus the new approximation exactly reproduces the latest observed gradient change.

---

## 3.9 Why Is It Called a Rank-One Update?

The correction term is

```math
\Delta H_k
=
\frac{
\left(y_k-H_{k-1}s_k\right)s_k^T
}{
s_k^Ts_k
}.
```

It has the form

```math
uv^T,
```

where

```math
u=y_k-H_{k-1}s_k
```

and

```math
v=
\frac{s_k}{s_k^Ts_k}.
```

The outer product of two vectors has rank at most one.

Therefore,

```math
\boxed{
H_k=H_{k-1}+\text{rank-one correction}.
}
```

Each new step provides curvature information along one new displacement direction, so Broyden incorporates that information through a rank-one modification.

---

### 3.10 Numerical Example in Two Dimensions

Suppose the current Hessian approximation is

$$
B_k=I
=
\begin{pmatrix}
1&0\\
0&1
\end{pmatrix}.
$$

Assume that the algorithm has moved by

$$
s_k=
\begin{pmatrix}
1\\
1
\end{pmatrix}.
$$

The current approximation predicts the gradient change

$$
B_ks_k
=
\begin{pmatrix}
1&0\\
0&1
\end{pmatrix}
\begin{pmatrix}
1\\
1
\end{pmatrix}
=
\begin{pmatrix}
1\\
1
\end{pmatrix}.
$$

Suppose that the actual observed gradient change is

$$
y_k=
\begin{pmatrix}
3\\
2
\end{pmatrix}.
$$

The prediction error is therefore

$$
r_k=y_k-B_ks_k
$$

so

$$
r_k
=
\begin{pmatrix}
3\\
2
\end{pmatrix}
-
\begin{pmatrix}
1\\
1
\end{pmatrix}
=
\begin{pmatrix}
2\\
1
\end{pmatrix}.
$$

Also,

$$
s_k^Ts_k
=
1^2+1^2
=
2.
$$

The Broyden update is

$$
B_{k+1}
=
I
+
\frac{1}{2}
\begin{pmatrix}
2\\
1
\end{pmatrix}
\begin{pmatrix}
1&1
\end{pmatrix}.
$$

The outer product is

$$
\begin{pmatrix}
2\\
1
\end{pmatrix}
\begin{pmatrix}
1&1
\end{pmatrix}
=
\begin{pmatrix}
2&2\\
1&1
\end{pmatrix}.
$$

Therefore,

$$
B_{k+1}
=
\begin{pmatrix}
1&0\\
0&1
\end{pmatrix}
+
\frac12
\begin{pmatrix}
2&2\\
1&1
\end{pmatrix}.
$$

Hence,

$$
\boxed{
B_{k+1}
=
\begin{pmatrix}
2&1\\
0.5&1.5
\end{pmatrix}.
}
$$

Now verify the new secant condition:

$$
B_{k+1}s_k
=
\begin{pmatrix}
2&1\\
0.5&1.5
\end{pmatrix}
\begin{pmatrix}
1\\
1
\end{pmatrix}.
$$

Thus,

$$
B_{k+1}s_k
=
\begin{pmatrix}
3\\
2
\end{pmatrix}
=
y_k.
$$

Therefore,

$$
\boxed{
B_{k+1}s_k=y_k.
}
$$

The new matrix exactly reproduces the latest observed gradient change.



## 3.11 Limitation of Broyden for Optimization

Broyden's update successfully satisfies the secant equation while minimally changing the previous approximation.

However, for optimization we want `H_k` to approximate a true Hessian.

A true Hessian satisfies

```math
\boxed{
H=H^T.
}
```

It is symmetric.

The Broyden update does not necessarily preserve symmetry.

Even if

```math
H_{k-1}=H_{k-1}^T,
```

the new matrix

```math
H_k
```

may no longer be symmetric.

Near a strict local minimum, we also want

```math
\boxed{
H\succ0.
}
```

because positive definiteness ensures that the quadratic model is locally convex and that the Newton-like direction is a descent direction.

Broyden's update does not guarantee preservation of positive definiteness either.

Therefore, Broyden solves the problem

```math
\boxed{
\text{How can we incorporate the newest secant information with minimal modification?}
}
```

but for optimization we need additional structure.

We would like the Hessian approximation to satisfy

```math
\boxed{
H_k s_k=y_k
}
```

while also preserving

```math
\boxed{
H_k=H_k^T
}
```

and, when possible,

```math
\boxed{
H_k\succ0.
}
```

This motivates the **BFGS method**.

---

## 3.12 From Broyden to BFGS

The progression is therefore

```math
\boxed{
\begin{array}{c}
\text{1D secant relation}\\
f''\approx y/s
\\[4mm]
\Downarrow
\\[4mm]
\text{Multidimensional relation}\\
y_k\approx H_k s_k
\\[4mm]
\Downarrow
\\[4mm]
\text{Secant equation}\\
H_k s_k=y_k
\\[4mm]
\Downarrow
\\[4mm]
\text{Underdetermined system}
\\[4mm]
\Downarrow
\\[4mm]
\text{Use previous approximation }H_{k-1}
\\[4mm]
\Downarrow
\\[4mm]
H_k=H_{k-1}+\Delta H_k
\\[4mm]
\Downarrow
\\[4mm]
\Delta H_k s_k
=
y_k-H_{k-1}s_k
\\[4mm]
\Downarrow
\\[4mm]
\text{Choose the smallest correction}
\\[4mm]
\Downarrow
\\[4mm]
\text{Broyden rank-one update}
\\[4mm]
\Downarrow
\\[4mm]
\text{Symmetry and positive definiteness are not guaranteed}
\\[4mm]
\Downarrow
\\[4mm]
\text{BFGS}
\end{array}
}
```
# 4. BFGS: Preserving Hessian Structure

Broyden's update gives a matrix approximation that satisfies the new secant information

```math
H_k s_k=y_k.
```

However, for optimization, the matrix is intended to approximate a Hessian.

A true Hessian has additional structure:

```math
H=H^T
```

and, near a strict local minimum,

```math
H\succ0.
```

The ordinary Broyden update does not necessarily preserve these properties.

This motivates BFGS.

The central question is:

> Can we update the Hessian approximation using the same secant information while preserving symmetry and positive definiteness?

---

## 4.1 Desired Properties of the New Hessian Approximation

We want the new approximation $H_k$ to satisfy three properties.

### 1. Secant information

The new approximation must reproduce the latest observed gradient change:

```math
\boxed{
H_k s_k=y_k.
}
```

This keeps the same principle introduced in the multidimensional secant method.

### 2. Symmetry

Because a Hessian is symmetric,

```math
\boxed{
H_k=H_k^T.
}
```

### 3. Positive definiteness

Near a local minimum, we also want

```math
\boxed{
H_k\succ0.
}
```

This is important because the quasi-Newton direction is

```math
p_k=-H_k^{-1}g_k.
```

If

```math
H_k\succ0,
```

then

```math
g_k^Tp_k
=
-g_k^TH_k^{-1}g_k<0,
```

so $p_k$ is a descent direction.

Thus BFGS aims to preserve

```math
\boxed{
\text{secant information}
+
\text{symmetry}
+
\text{positive definiteness}.
}
```

---

## 4.2 The Curvature Condition

From the secant relation,

```math
H_k s_k=y_k.
```

Multiply by `s_k^T`:

```math
s_k^TH_k s_k
=
s_k^Ty_k.
```

If

```math
H_k\succ0,
```

then for every nonzero `s_k`,

```math
s_k^TH_k s_k>0.
```

Therefore,

```math
\boxed{
s_k^Ty_k>0.
}
```

This is called the **curvature condition**.

Using the local relation

```math
y_k\approx H_k s_k,
```

we obtain

```math
s_k^Ty_k
\approx
s_k^TH_k s_k.
```

The quantity

```math
s_k^TH_k s_k
```

is the curvature of the objective along the direction `s_k`.

Therefore,

```math
\boxed{
s_k^Ty_k>0
}
```

means that the latest observed displacement is consistent with positive curvature.

---

## 4.3 BFGS Hessian Update

We start from the previous approximation $H_{k-1}$ and want a new approximation $H_k$.
The essential requirement is the secant equation:
```math
\boxed{
H_k s_k=y_k.
}
```
Since $H_k$ is approximating a Hessian, we also require symmetry:
```math
\boxed{
H_k=H_k^T.
}
```
But these conditions alone do not uniquely determine $H_k$. There are infinitely many symmetric matrices satisfying the secant equation.

So we add a least-change principle:
```math
\boxed{
H_k \text{ should remain as close as possible to }H_{k-1}.
}
```
Formally, BFGS can be obtained from an appropriate weighted matrix-norm minimization of the form
```math
\boxed{
\begin{aligned}
\min_H\quad & \|H-H_{k-1}\|_{\text{weighted}}\\
\text{subject to}\quad
&Hs_k=y_k,\\
&H=H^T.
\end{aligned}
}
```

The solution of this problem gives the BFGS update of the Hessian approximation:

```math
\boxed{
H_k=
H_{k-1}
-
\frac{
H_{k-1}s_ks_k^TH_{k-1}
}{
s_k^TH_{k-1}s_k
}
+
\frac{
y_ky_k^T
}{
y_k^Ts_k
}.
}
```
With BFGS-compatible weighting: Minimum-change projection gives this exact BFGS formula, which preserves positive definiteness ($H_k \succ 0$) whenever $H_{k-1} \succ 0$ and the curvature condition $s_k^T y_k > 0$ holds.
The full derivation is omitted here.

Its structure is more important:

```math
\boxed{
\text{new approximation}
=
\text{old approximation}
-
\text{remove what is predicted from } H_{k-1} \text{along }s_k
+
\text{insert what is newly observed}.
}
```

The term

```math
\frac{
H_{k-1}s_ks_k^TH_{k-1}
}{
s_k^TH_{k-1}s_k
}
```

removes the previous curvature information associated with the latest displacement direction $s_k$.

Why? Because when this term acts on $s_k$,
```math
\frac{
H_{k-1}s_ks_k^TH_{k-1}
}{
s_k^TH_{k-1}s_k
}s_k
=
H_{k-1}s_k.
```
So

```math
\left(
H_{k-1}
-
\frac{
H_{k-1}s_ks_k^TH_{k-1}
}{
s_k^TH_{k-1}s_k
}
\right)s_k
=
0.
```

Geometrically:

```math
\boxed{
\text{the old curvature model along }s_k\text{ is erased}.
}
```

But we have now observed what really happened.

The actual gradient change is

```math
y_k=g_k-g_{k-1}.
```
So the third term,

```math
\frac{
y_ky_k^T
}{
y_k^Ts_k
}
```

inserts the newly observed curvature information.

Indeed, when this term acts on $s_k$,
```math
\frac{
y_ky_k^T
}{
y_k^Ts_k
}s_k
=
y_k.
```

So after adding it, ehe result satisfies:

```math
\boxed{
H_k s_k=y_k.
}
```

Both correction terms are symmetric.

Therefore, if

```math
H_{k-1}=H_{k-1}^T,
```

then

```math
\boxed{
H_k=H_k^T.
}
```

Furthermore, if

```math
H_{k-1}\succ0
```

and

```math
y_k^Ts_k>0,
```

then BFGS preserves positive definiteness:

```math
\boxed{
H_k\succ0.
}
```

---

## 4.4 Why Approximate the Inverse Hessian Directly?

Newton's direction is

```math
p_k=-H_k^{-1}g_k.
```

If `H_k` denotes the Hessian approximation, then

```math
H_kp_k=-g_k.
```

We would need to solve this linear system at every iteration.

Instead, define

```math
\boxed{
W_k=H_k^{-1}.
}
```

Then the direction becomes

```math
\boxed{
p_k=-W_kg_k.
}
```

Thus the search direction is obtained directly by a matrix-vector multiplication.

The matrix `W_k` is called the **inverse Hessian approximation**.

---

## 4.5 Inverse Secant Condition

The Hessian approximation satisfies

```math
H_k s_k=y_k.
```

Multiplying by `H_k^{-1}` gives

```math
s_k
=
H_k^{-1}y_k.
```

Since

```math
W_k=H_k^{-1},
```

we obtain

```math
\boxed{
W_k y_k=s_k.
}
```

This is the **inverse secant condition**.

It has a direct geometric interpretation.

The Hessian maps displacement into gradient change:

```math
\boxed{
H:
s_k
\longrightarrow
y_k.
}
```

The inverse Hessian performs the opposite transformation:

```math
\boxed{
H^{-1}:
y_k
\longrightarrow
s_k.
}
```

Therefore BFGS learns an approximation `W_k` that correctly maps the most recently observed gradient change back to the displacement that produced it.

---

## 4.6 BFGS Inverse Update

Define

```math
\boxed{
\rho_k
=
\frac{1}{y_k^Ts_k}.
}
```

The BFGS inverse update is

```math
\boxed{
W_k
=
(I-\rho_k s_k y_k^T)
W_{k-1}
(I-\rho_k y_k s_k^T)
+
\rho_k s_k s_k^T.
}
```

This formula satisfies

```math
\boxed{
W_k y_k=s_k.
}
```

It also preserves symmetry.

If

```math
W_{k-1}\succ0
```

and

```math
y_k^Ts_k>0,
```

then

```math
\boxed{
W_k\succ0.
}
```

Thus the next direction

```math
p_k
=
-W_kg_k
```

remains a descent direction.

---

## 4.7 Geometric Interpretation of BFGS

Suppose the true objective has elongated elliptical level sets.

At the beginning, we commonly choose

```math
W_0=I.
```

This means that initially we have no information about directional curvature.

The first search direction is therefore

```math
p_0=-g_0.
```

So BFGS initially behaves like gradient descent.

After taking a step, the algorithm observes

```math
s_k=x_k-x_{k-1}
```

and

```math
y_k=g_k-g_{k-1}.
```

The pair

```math
(s_k,y_k)
```

reveals how strongly the gradient reacts to movement along the explored direction.

If a relatively small displacement produces a large gradient change, the curvature is high.

If a relatively large displacement produces only a small gradient change, the curvature is low.

BFGS uses these observations to modify `W_{k-1}` into `W_k`.

Thus,

```math
\boxed{
I
\rightarrow
W_1
\rightarrow
W_2
\rightarrow
\cdots
\rightarrow
H^{-1}.
}
```

The method gradually moves from gradient-descent-like behavior toward Newton-like behavior.

---

## 4.8 Numerical Example: Learning the Curvature

Consider

```math
\boxed{
f(x,y)
=
\frac12x^2+2y^2.
}
```

Its gradient is

```math
\nabla f(x,y)
=
\begin{pmatrix}
x\\
4y
\end{pmatrix}.
```

The exact Hessian is

```math
H=
\begin{pmatrix}
1&0\\
0&4
\end{pmatrix}.
```

Hence,

```math
H^{-1}
=
\begin{pmatrix}
1&0\\
0&1/4
\end{pmatrix}.
```

The curvature in the `y` direction is four times larger than in the `x` direction.

Suppose BFGS does not know this Hessian.

Start from

```math
x_0=
\begin{pmatrix}
2\\
1
\end{pmatrix}
```

with

```math
W_0=I.
```

---

### Step 1 — Compute the Initial Gradient

At `x_0`,

```math
g_0
=
\begin{pmatrix}
2\\
4
\end{pmatrix}.
```

Since

```math
W_0=I,
```

the first BFGS direction is

```math
p_0
=
-W_0g_0
=
-\begin{pmatrix}
2\\
4
\end{pmatrix}.
```

Therefore,

```math
\boxed{
p_0
=
\begin{pmatrix}
-2\\
-4
\end{pmatrix}.
}
```

### Geometric intuition

Initially, BFGS has not learned the different curvatures.

It treats the two coordinate directions equally.

The first direction is therefore exactly the negative gradient.

---

### Step 2 — Take a Step

For illustration, choose

```math
\alpha_0=\frac14.
```

Then

```math
x_1=x_0+\alpha_0p_0.
```

Thus,

```math
x_1
=
\begin{pmatrix}
2\\
1
\end{pmatrix}
+
\frac14
\begin{pmatrix}
-2\\
-4
\end{pmatrix}
=
\begin{pmatrix}
1.5\\
0
\end{pmatrix}.
```

The displacement is therefore

```math
\boxed{
s_1
=
x_1-x_0
=
\begin{pmatrix}
-0.5\\
-1
\end{pmatrix}.
}
```

### Geometric intuition

The vector `s_1` records the direction that has just been explored.

---

### Step 3 — Observe the Gradient Change

At `x_1=(1.5,0)`,

```math
g_1
=
\begin{pmatrix}
1.5\\
0
\end{pmatrix}.
```

Therefore,

```math
y_1
=
g_1-g_0.
```

Hence,

```math
\boxed{
y_1
=
\begin{pmatrix}
-0.5\\
-4
\end{pmatrix}.
}
```

Compare the displacement

```math
s_1=
\begin{pmatrix}
-0.5\\
-1
\end{pmatrix}
```

with the gradient change

```math
y_1=
\begin{pmatrix}
-0.5\\
-4
\end{pmatrix}.
```

Along the first coordinate,

```math
-0.5
\rightarrow
-0.5.
```

Along the second coordinate,

```math
-1
\rightarrow
-4.
```

The gradient changes much more strongly in the second direction.

### Geometric intuition

BFGS has just observed that the second direction has much larger curvature.

This agrees with

```math
H=
\begin{pmatrix}
1&0\\
0&4
\end{pmatrix}.
```

---

### Step 4 — Check the Curvature Condition

Compute

```math
s_1^Ty_1.
```

We obtain

```math
s_1^Ty_1
=
(-0.5)(-0.5)
+
(-1)(-4).
```

Therefore,

```math
\boxed{
s_1^Ty_1
=
4.25>0.
}
```

The curvature condition is satisfied.

---

### Step 5 — Update the Inverse Hessian Approximation

Compute

```math
\rho_1
=
\frac1{s_1^Ty_1}.
```

Thus,

```math
\boxed{
\rho_1
=
\frac1{4.25}
\approx0.2353.
}
```

Using the BFGS inverse update gives approximately

```math
\boxed{
W_1
\approx
\begin{pmatrix}
1.1073&-0.0138\\
-0.0138&0.2517
\end{pmatrix}.
}
```


Compare this with the exact inverse Hessian

```math
H^{-1}
=
\begin{pmatrix}
1&0\\
0&0.25
\end{pmatrix}.
```
And look at how the initial matrix is changed

```math
W_0
=
\begin{pmatrix}
1&0\\
0&1
\end{pmatrix}
```
The most significant change is

```math
1
\rightarrow
0.2517
```

in the second diagonal entry.

### Geometric intuition

BFGS has learned that movement associated with the second coordinate should be strongly reduced because that direction has high curvature.

The learned scaling is already close to the exact Newton scaling

```math
\frac14.
```

---

### Step 6 — Verify the Learned Relation

The inverse secant condition requires

```math
W_1y_1=s_1.
```

Indeed,

```math
W_1
\begin{pmatrix}
-0.5\\
-4
\end{pmatrix}
\approx
\begin{pmatrix}
-0.5\\
-1
\end{pmatrix}.
```

Therefore,

```math
\boxed{
W_1y_1=s_1.
}
```

The updated matrix has learned the mapping

```math
\boxed{
\begin{pmatrix}
-0.5\\
-4
\end{pmatrix}
\longrightarrow
\begin{pmatrix}
-0.5\\
-1
\end{pmatrix}.
}
```

---

## 4.9 Complete BFGS Iteration

A BFGS iteration can now be summarized as follows.

### Step 1 — Compute the gradient

At the current point `x_{k-1}`,

```math
g_{k-1}=\nabla f(x_{k-1}).
```

### Step 2 — Compute the search direction

```math
\boxed{
p_{k-1}=-W_{k-1}g_{k-1}.
}
```

### Step 3 — Choose a step length

Use a line search and set

```math
x_k
=
x_{k-1}+\alpha_{k-1}p_{k-1}.
```

A Wolfe line search is commonly used because it helps guarantee

```math
y_k^Ts_k>0.
```

### Step 4 — Measure the displacement

```math
\boxed{
s_k=x_k-x_{k-1}.
}
```

### Step 5 — Measure the gradient change

Compute

```math
g_k=\nabla f(x_k)
```

and

```math
\boxed{
y_k=g_k-g_{k-1}.
}
```

### Step 6 — Update the inverse Hessian approximation

```math
\rho_k
=
\frac1{y_k^Ts_k}
```

and

```math
\boxed{
W_k
=
(I-\rho_k s_k y_k^T)
W_{k-1}
(I-\rho_k y_k s_k^T)
+
\rho_k s_k s_k^T.
}
```

Then repeat.
