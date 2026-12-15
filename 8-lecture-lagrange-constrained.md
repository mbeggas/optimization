# Constrained Optimization with Equality Constraints: Lagrange Multipliers

## 1. From unconstrained to constrained optimization

Consider first the unconstrained problem

```math
\min_{x\in\mathbb{R}^n} f(x).
```

At a differentiable local minimum $x^*$, the first-order necessary condition is

```math
\nabla f(x^*)=0.
```

This condition has a clear geometric meaning: if motion is allowed in every direction, then at a local minimum there can be no first-order descent direction.

Two classical numerical methods are built around this condition.

### Gradient descent

Gradient descent uses

```math
x_{k+1}=x_k-\alpha_k \nabla f(x_k),
```

because $-\nabla f(x_k)$ is the direction of steepest local decrease.

### Newton's method

Newton's method can be interpreted as applying Newton root finding to

```math
\nabla f(x)=0.
```

Thus

```math
x_{k+1}
=
x_k-
\left[\nabla^2 f(x_k)\right]^{-1}\nabla f(x_k).
```

The central question of this lecture is:

> What changes when the variable $x$ is not free to move in every direction?

We now impose an equality constraint

```math
g(x)=0.
```

The problem becomes

```math
\boxed{
\min_x f(x)
\qquad
\text{subject to}
\qquad
g(x)=0.
}
```

---

# 2. Geometry of objective level sets and the constraint

In two dimensions, write

```math
x=
\begin{pmatrix}
x\\
y
\end{pmatrix}.
```

The objective has level sets

```math
f(x,y)=c.
```

The equality constraint

```math
g(x,y)=0
```

defines a curve.

The constrained optimizer must lie on that curve.

The geometric idea is simple:

> Move through the level sets of $f$ while remaining on the constraint.  
> At a constrained extremum, the objective level set is tangent to the constraint curve.

At a regular point of a level set,

```math
\nabla f(x,y)
```

is normal to the level set $f(x,y)=c$, while

```math
\nabla g(x,y)
```

is normal to the constraint curve $g(x,y)=0$.

Therefore, if the two curves are tangent at $x^*$, their normals are parallel:

```math
\nabla f(x^*) \parallel \nabla g(x^*).
```

Hence there exists a scalar $\lambda^*$ such that

```math
\boxed{
\nabla f(x^*)+\lambda^*\nabla g(x^*)=0.
}
```

This is the basic Lagrange multiplier condition.

---

## 2.1 Three useful geometric examples

### Geometry figure A: linear level sets and a circle

![Linear level sets and circle](figures-lagrange/geometry_linear_circle.png)

### Geometry figure B: curved objective level sets and a curved constraint

![Quadratic level sets and parabola](figures-lagrange/geometry_quadratic_parabola.svg)

### Geometry figure C: horizontal level sets and an ellipse

![Horizontal level sets and ellipse](figures-lagrange/geometry_horizontal_ellipse.svg)

### Example A: linear objective level sets and a circle

Let

```math
f(x,y)=x+y,
```

with constraint

```math
x^2+y^2=1.
```

The level sets of $f$ are parallel lines

```math
x+y=c.
```

There are two tangent level lines to the circle:

- one gives the constrained minimum,
- one gives the constrained maximum.

This is important:

> Tangency gives candidate constrained extrema.  
> Tangency alone does not tell us whether the point is a minimum or a maximum.

### Example B: curved level sets and a curved constraint

Take an objective such as

```math
f(x,y)=(x-a)^2+(y-b)^2,
```

and a smooth nonlinear constraint such as

```math
y=x^2-1.
```

The objective level sets are circles centered at $(a,b)$. At a constrained extremum, one circle touches the constraint curve tangentially.

### Example C: horizontal level sets and an ellipse

Let

```math
f(x,y)=y,
```

subject to

```math
\frac{x^2}{4}+y^2=1.
```

The level sets are horizontal lines

```math
y=c.
```

The lowest horizontal line touching the ellipse gives the constrained minimum.

---

# 3. Analytical derivation in 2D using a parametrized constraint curve

<!-- ![Tangency geometry with r(t)](figures-lagrange/rt_tangency_geometry.svg) -->

The geometric tangency condition can be derived analytically.

Let the constraint $g(x,y)=0$ define a curve in the plane. We describe points on this curve by a parameter $t$:

```math
r(t)=
\begin{pmatrix}
x(t)\\
y(t)
\end{pmatrix},
```

So:

```math
g(r(t))=0.
```
As $t$ varies, the point $r(t)$ moves along the constraint curve.

Assume that

```math
x^*=r(t^*)
```

is a constrained local extremum.

## Step 1: restrict the objective to the constraint

Define

```math
\phi(t)=f(r(t)).
```

Since $x^*=r(t^*)$ is a constrained extremum, $t^*$ is a one-dimensional extremum of $\phi$. Therefore,

```math
\phi'(t^*)=0.
```

By the chain rule,

```math
\phi'(t)
=
\nabla f(r(t))^T r'(t).
```

Hence

```math
\boxed{
\nabla f(x^*)^T r'(t^*)=0.
}
```

So $\nabla f(x^*)$ is orthogonal to the tangent vector $r'(t^*)$.

## Step 2: differentiate the constraint

Because

```math
g(r(t))=0
```

for all $t$,

```math
\frac{d}{dt}g(r(t))
=
\nabla g(r(t))^T r'(t)=0.
```

At $t=t^*$,

```math
\boxed{
\nabla g(x^*)^T r'(t^*)=0.
}
```

Thus $\nabla g(x^*)$ is also orthogonal to the same tangent direction.

In two dimensions, two nonzero vectors orthogonal to the same tangent line must be parallel:

```math
\nabla f(x^*)=\mu \nabla g(x^*).
```

Equivalently,

```math
\boxed{
\nabla f(x^*)+\lambda^*\nabla g(x^*)=0.
}
```

This is the analytical origin of the Lagrange multiplier condition.

---

# 4. General case in $\mathbb{R}^n$

Consider

```math
\min_{x\in\mathbb{R}^n} f(x)
\qquad
\text{subject to}
\qquad
g(x)=0.
```

At a regular point $x^*$, the tangent space to the constraint is

```math
T_{x^*}
=
\left\{
d\in\mathbb{R}^n:
\nabla g(x^*)^T d=0
\right\}.
```

At a constrained local extremum, the first-order change of $f$ must vanish along every feasible tangent direction:

```math
\nabla f(x^*)^T d=0
\qquad
\forall d\in T_{x^*}.
```

Therefore $\nabla f(x^*)$ is orthogonal to the tangent space.

But $\nabla g(x^*)$ is also orthogonal to the tangent space.

Hence

```math
\nabla f(x^*)
\in
\mathrm{span}\{\nabla g(x^*)\}.
```

Thus,

```math
\boxed{
\nabla f(x^*)+\lambda^*\nabla g(x^*)=0.
}
```

---

# 5. The Lagrangian

Define the Lagrangian

```math
\boxed{
L(x,\lambda)=f(x)+\lambda g(x).
}
```

Then

```math
\nabla_x L(x,\lambda)
=
\nabla f(x)+\lambda\nabla g(x).
```

The first-order Lagrange equations are therefore

```math
\boxed{
\begin{cases}
\nabla_x L(x,\lambda)=0,\\[1mm]
g(x)=0.
\end{cases}
}
```

Equivalently,

```math
\boxed{
\begin{cases}
\nabla f(x)+\lambda\nabla g(x)=0,\\
g(x)=0.
\end{cases}
}
```

The unknown is no longer only $x$.

If

```math
x\in\mathbb{R}^n,
```

then we solve for

```math
\boxed{
(x^*,\lambda^*)\in\mathbb{R}^{n+1}.
}
```

One equality constraint introduces one extra scalar unknown.

---

# 6. Direct analytical solution as a system of equations

![Direct Lagrange system solution](figures-lagrange/geometry_linear_circle.png)

Before introducing numerical methods, it is useful to solve a simple Lagrange system exactly.

Consider

```math
\min_{x,y} x+y
```

subject to

```math
x^2+y^2=1.
```

Define

```math
g(x,y)=x^2+y^2-1.
```

The Lagrangian is

```math
L(x,y,\lambda)
=
x+y+\lambda(x^2+y^2-1).
```

The first-order equations are

```math
\frac{\partial L}{\partial x}
=
1+2\lambda x=0,
```

```math
\frac{\partial L}{\partial y}
=
1+2\lambda y=0,
```

and

```math
\frac{\partial L}{\partial \lambda}
=
x^2+y^2-1=0.
```

Therefore,

```math
\boxed{
\begin{cases}
1+2\lambda x=0,\\
1+2\lambda y=0,\\
x^2+y^2=1.
\end{cases}
}
```

From the first two equations,

```math
x=y.
```

The constraint gives

```math
2x^2=1,
```

so

```math
x=y=\pm\frac{1}{\sqrt2}.
```

The two stationary points are

```math
\left(
\frac1{\sqrt2},
\frac1{\sqrt2}
\right)
```

and

```math
\left(
-\frac1{\sqrt2},
-\frac1{\sqrt2}
\right).
```

The corresponding objective values are

```math
f=\sqrt2
```

and

```math
f=-\sqrt2.
```

Hence

```math
\boxed{
\left(
-\frac1{\sqrt2},
-\frac1{\sqrt2}
\right)
}
```

is the constrained minimum and

```math
\boxed{
\left(
\frac1{\sqrt2},
\frac1{\sqrt2}
\right)
}
```

is the constrained maximum.

The corresponding multipliers are found from

```math
1+2\lambda x=0.
```

Thus,

```math
\lambda^*=\frac1{\sqrt2}
```

at the minimum, and

```math
\lambda^*=-\frac1{\sqrt2}
```

at the maximum.

This example illustrates an important point:

> The Lagrange equations produce stationary candidates.  
> Additional information is needed to classify them as minima or maxima.

---

# 7. Numerical resolution I: projected / tangent gradient descent

![Projected gradient descent on the constraint](figures-lagrange/projected_gradient_descent.svg)

The direct system may be difficult to solve analytically.

A first numerical viewpoint comes from gradient descent.

Suppose $x_k$ satisfies

```math
g(x_k)=0.
```

Ordinary gradient descent would move in direction

```math
-\nabla f(x_k).
```

But this direction generally has a component normal to the constraint and therefore leaves the feasible curve or surface.

## 7.1 Tangent-normal decomposition

Decompose

```math
-\nabla f
=
d_T+d_N,
```

where

- $d_T$ is tangent to the constraint,
- $d_N$ is normal to the constraint.

Since the normal space is generated by $\nabla g$,

```math
d_N=\beta \nabla g.
```

Thus,

```math
d_T
=
-\nabla f-\beta\nabla g.
```

To make $d_T$ tangent, impose

```math
\nabla g^T d_T=0.
```

Hence

```math
\nabla g^T
\left(
-\nabla f-\beta\nabla g
\right)
=0.
```

Therefore,

```math
-\nabla g^T\nabla f
-
\beta\|\nabla g\|^2
=0,
```

so

```math
\boxed{
\beta
=
-\frac{\nabla g^T\nabla f}
{\|\nabla g\|^2}.
}
```

The tangent descent direction is

```math
\boxed{
d_T
=
-\nabla f
+
\frac{\nabla g^T\nabla f}
{\|\nabla g\|^2}\nabla g.
}
```

This is the projection of $-\nabla f$ onto the tangent space.

## 7.2 One projected-gradient step

A basic iteration is

```math
\tilde x_{k+1}
=
x_k+\alpha_k d_T.
```

Because the constraint can be curved, this tangent step preserves feasibility only to first order.

Therefore one may project back to the constraint:

```math
\boxed{
x_{k+1}
=
\Pi_{\{g=0\}}(\tilde x_{k+1}).
}
```

For a unit-circle constraint,

```math
\|x\|=1,
```

the projection is simply

```math
x_{k+1}
=
\frac{\tilde x_{k+1}}
{\|\tilde x_{k+1}\|}.
```

## 7.3 Why the Lagrange condition appears at convergence

At the constrained optimum, there is no remaining tangent descent direction:

```math
d_T=0.
```

Therefore,

```math
-\nabla f-\lambda\nabla g=0,
```

or

```math
\boxed{
\nabla f+\lambda\nabla g=0.
}
```

Hence:

```math
\boxed{
\text{Lagrange stationarity}
=
\text{zero projected gradient}.
}
```

---
# 8. Numerical resolution II: primal-dual gradient method

<!-- ![Primal-dual gradient residuals](figures-lagrange/primal_dual_residuals.svg) -->

A second strategy is to evolve both $x$ and $\lambda$.

Recall

```math
L(x,\lambda)
=
f(x)+\lambda g(x).
```

Here, both $x$ and $\lambda$ are unknown variables that must be found.

However, $\alpha_k$ and $\beta_k$ are different: they are algorithmic step sizes chosen to control how much $x$ and $\lambda$ are changed at each iteration.

Thus,

```math
\boxed{
x,\lambda
=
\text{variables to solve for},
\qquad
\alpha_k,\beta_k
=
\text{step sizes}.
}
```

## 8.1 Update of the primal variable $x$

The primal variable $x$ is updated by gradient descent with respect to $x$:

```math
\boxed{
x_{k+1}
=
x_k-\alpha_k\nabla_xL(x_k,\lambda_k).
}
```

Since

```math
\nabla_xL
=
\nabla f+\lambda\nabla g,
```

this becomes

```math
\boxed{
x_{k+1}
=
x_k
-
\alpha_k
\left[
\nabla f(x_k)
+
\lambda_k\nabla g(x_k)
\right].
}
```

Geometrically, $\lambda_k$ controls the magnitude of the correction in the normal direction $\nabla g(x_k)$.

The algorithm does not know the correct value of $\lambda$ in advance, so $\lambda$ must also be updated.

## 8.2 Update of the multiplier $\lambda$

Since $\lambda$ is also an unknown variable, we examine how the Lagrangian changes with respect to $\lambda$.

Differentiate:

```math
\frac{\partial L}{\partial\lambda}
=
g(x).
```

Therefore, the gradient of the Lagrangian with respect to $\lambda$ is exactly the constraint residual.

For the equality constraint,

```math
g(x)=0,
```

the quantity

```math
g(x_k)
```

measures how far the current iterate is from satisfying the constraint.

The multiplier is updated by gradient ascent with respect to $\lambda$:

```math
\boxed{
\lambda_{k+1}
=
\lambda_k
+
\beta_k
\frac{\partial L}{\partial\lambda}(x_k,\lambda_k).
}
```

Since

```math
\frac{\partial L}{\partial\lambda}
=
g(x),
```

we obtain

```math
\boxed{
\lambda_{k+1}
=
\lambda_k+\beta_k g(x_k).
}
```

Thus, $\beta_k$ plays for the $\lambda$-update the same algorithmic role that $\alpha_k$ plays for the $x$-update.

But $\lambda$ itself is not a step size.

It is an unknown multiplier whose value is progressively adjusted until the correct normal correction is obtained.

Geometrically,

```math
\lambda_k\nabla g(x_k)
```

is the current normal correction.

The residual

```math
g(x_k)
```

provides the feedback used to adjust its scaling coefficient $\lambda_k$.

Therefore,

```math
\boxed{
g(x_k)
\longrightarrow
\text{adjust }\lambda_k
\longrightarrow
\text{adjust the magnitude of }\lambda_k\nabla g(x_k).
}
```

This gives the feedback mechanism

```math
x_k
\longrightarrow
g(x_k)
\longrightarrow
\lambda_{k+1}
\longrightarrow
\text{new normal correction}
\longrightarrow
x_{k+1}.
```

At equilibrium,

```math
x_{k+1}=x_k
```

implies

```math
\nabla_xL(x^*,\lambda^*)=0,
```

while

```math
\lambda_{k+1}=\lambda_k
```

implies

```math
g(x^*)=0.
```

Thus the fixed point satisfies the Lagrange equations:

```math
\boxed{
\begin{cases}
\nabla f(x^*)+\lambda^*\nabla g(x^*)=0,\\
g(x^*)=0.
\end{cases}
}
```

The primal-dual method can therefore be viewed as simultaneously learning

- the constrained point $x^*$,
- and the multiplier $\lambda^*$ that scales the constraint normal so that it balances the objective gradient.

A useful conceptual distinction is:

- projected gradient descent eliminates the normal component geometrically and tries to remain on the constraint,
- primal-dual gradient descent treats both $x$ and $\lambda$ as unknown variables and updates them iteratively.

# 9. Newton's method for the Lagrange system

The Lagrange equations form a nonlinear root-finding problem.

Define

```math
z=
\begin{pmatrix}
x\\
\lambda
\end{pmatrix}
```

and

```math
\boxed{
F(z)
=
F(x,\lambda)
=
\begin{pmatrix}
\nabla_xL(x,\lambda)\\
g(x)
\end{pmatrix}.
}
```

The desired pair satisfies

```math
\boxed{
F(x^*,\lambda^*)=0.
}
```

This is the correct viewpoint:

> Newton is applied here as a root-finding method for the Lagrange equations.

It is not directly minimizing the Lagrangian with respect to both $x$ and $\lambda$.

## 9.1 Newton linearization

At the current iterate $z_k$,

```math
F(z_k+\Delta z)
\approx
F(z_k)+J_F(z_k)\Delta z.
```

We choose $\Delta z$ so that the linear approximation is zero:

```math
F(z_k)+J_F(z_k)\Delta z=0.
```

Hence

```math
\boxed{
J_F(z_k)\Delta z=-F(z_k).
}
```

Write

```math
\Delta z
=
\begin{pmatrix}
\Delta x\\
\Delta\lambda
\end{pmatrix}.
```

Since

```math
\nabla_xL(x,\lambda)
=
\nabla f(x)+\lambda\nabla g(x),
```

we have

```math
\nabla_{xx}^2L
=
\nabla^2 f+\lambda\nabla^2 g.
```

Therefore,

```math
\boxed{
J_F(x,\lambda)
=
\begin{pmatrix}
\nabla_{xx}^2L(x,\lambda) & \nabla g(x)\\
\nabla g(x)^T & 0
\end{pmatrix}.
}
```

The Newton step is

```math
\boxed{
\begin{pmatrix}
\nabla_{xx}^2L(x_k,\lambda_k) & \nabla g(x_k)\\
\nabla g(x_k)^T & 0
\end{pmatrix}
\begin{pmatrix}
\Delta x\\
\Delta\lambda
\end{pmatrix}
=
-
\begin{pmatrix}
\nabla_xL(x_k,\lambda_k)\\
g(x_k)
\end{pmatrix}.
}
```

Then update

```math
\boxed{
x_{k+1}=x_k+\Delta x,
\qquad
\lambda_{k+1}=\lambda_k+\Delta\lambda.
}
```

The first block row corrects stationarity.

The second block row corrects feasibility.

---

# 10. Newton example in 2D

![Newton path on level sets](figures-lagrange/newton_levelsets_path.svg)

![Newton residual convergence](figures-lagrange/newton_residual.svg)

Consider

```math
\boxed{
\min_{x,y}
f(x,y)
=
(x-2)^2+(y-0.5)^2
}
```

subject to

```math
\boxed{
x^2+y^2=1.
}
```

Geometrically, this asks for the point on the unit circle closest to

```math
(2,0.5).
```

The objective level sets are circles centered at $(2,0.5)$.

The constrained minimum is the first objective level set that touches the unit circle.

## 10.1 Lagrangian

Let

```math
g(x,y)=x^2+y^2-1.
```

Then

```math
L(x,y,\lambda)
=
(x-2)^2+(y-0.5)^2
+
\lambda(x^2+y^2-1).
```

The stationarity equations are

```math
2(x-2)+2\lambda x=0,
```

```math
2(y-0.5)+2\lambda y=0,
```

and

```math
x^2+y^2-1=0.
```

Define

```math
F(x,y,\lambda)
=
\begin{pmatrix}
2(x-2)+2\lambda x\\
2(y-0.5)+2\lambda y\\
x^2+y^2-1
\end{pmatrix}.
```

The Jacobian is

```math
\boxed{
J_F(x,y,\lambda)
=
\begin{pmatrix}
2+2\lambda & 0 & 2x\\
0 & 2+2\lambda & 2y\\
2x & 2y & 0
\end{pmatrix}.
}
```

Newton solves

```math
J_F
\begin{pmatrix}
\Delta x\\
\Delta y\\
\Delta\lambda
\end{pmatrix}
=
-F.
```

Starting, for example, from

```math
(x_0,y_0,\lambda_0)
=
(0.7,0.7,0),
```

Newton converges to approximately

```math
\boxed{
x^*=0.9701425,
\qquad
y^*=0.2425356,
\qquad
\lambda^*=1.0615528.
}
```

The Newton residual

```math
\|F(x_k,y_k,\lambda_k)\|
```

rapidly converges to zero.

---

# 11. Newton finds a stationary point — how do we know it is a minimum?

![Objective restricted to the circle](figures-lagrange/restricted_objective_minmax.svg)

Newton solves

```math
F(x,\lambda)=0.
```

Therefore Newton finds a constrained stationary point.

It does **not** automatically guarantee that the stationary point is a minimum.

We need a second-order test.

## 11.1 Tangent-direction curvature

At a stationary point $x^*$, feasible first-order directions satisfy

```math
\nabla g(x^*)^T d=0.
```

For a strict constrained local minimum, we require

```math
\boxed{
d^T
\nabla_{xx}^2L(x^*,\lambda^*)
d
>
0
}
```

for every nonzero feasible tangent direction $d$.

Only curvature along feasible directions matters.

---

## 11.2 Minimum verification for the 2D example

For

```math
g(x,y)=x^2+y^2-1,
```

we have

```math
\nabla g(x,y)
=
\begin{pmatrix}
2x\\
2y
\end{pmatrix}.
```

A tangent vector to the circle at $(x,y)$ is

```math
\boxed{
d=
\begin{pmatrix}
-y\\
x
\end{pmatrix}.
}
```

Indeed,

```math
\nabla g^T d
=
(2x,2y)
\begin{pmatrix}
-y\\
x
\end{pmatrix}
=
-2xy+2xy
=
0.
```

Now compute the Hessian of the Lagrangian with respect to $x,y$:

```math
\nabla_{xx}^2L
=
\begin{pmatrix}
2+2\lambda & 0\\
0 & 2+2\lambda
\end{pmatrix}
=
2(1+\lambda)I.
```

At the Newton solution,

```math
\lambda^*\approx1.0615528.
```

Thus

```math
\nabla_{xx}^2L(x^*,\lambda^*)
\approx
4.1231056\,I.
```

Therefore,

```math
d^T
\nabla_{xx}^2L
d
=
4.1231056\,\|d\|^2
>
0.
```

Hence

```math
\boxed{
(x^*,y^*)
\text{ is a strict constrained local minimum.}
}
```

---

## 11.3 The opposite stationary point

The opposite point on the circle is

```math
(-0.9701425,-0.2425356),
```

with multiplier approximately

```math
\lambda^*\approx-3.0615528.
```

Then

```math
2(1+\lambda^*)<0.
```

Therefore,

```math
d^T
\nabla_{xx}^2L
d
<
0,
```

so the point is a constrained local maximum.

This shows clearly that:

> Newton finds a stationary solution of the Lagrange system.  
> The reduced curvature test classifies that stationary solution.

---

# 12. General reduced-Hessian test

In higher dimensions, let the columns of $Z$ form a basis for the tangent space

```math
\left\{
d:
\nabla g(x^*)^T d=0
\right\}.
```

Every tangent direction can be written as

```math
d=Zv.
```

Then

```math
d^T
\nabla_{xx}^2L
d
=
v^T
\left(
Z^T\nabla_{xx}^2LZ
\right)
v.
```

The matrix

```math
\boxed{
H_{\text{red}}
=
Z^T
\nabla_{xx}^2L(x^*,\lambda^*)
Z
}
```

is called the reduced Hessian.

A sufficient second-order condition for a strict constrained local minimum is

```math
\boxed{
H_{\text{red}}\succ0.
}
```

Similarly,

```math
H_{\text{red}}\prec0
```

indicates a strict constrained local maximum.

---

# 13. Final synthesis

The complete progression is

```math
\boxed{
\text{geometry}
\rightarrow
\text{analytical tangency}
\rightarrow
\text{Lagrange equations}
\rightarrow
\text{direct system solution}
\rightarrow
\text{numerical methods}
}
```

with three complementary numerical viewpoints.

## Direct analytical solution

Solve

```math
\begin{cases}
\nabla_xL=0,\\
g=0.
\end{cases}
```

exactly when possible.

## Projected gradient descent

Move only along the tangent component of the negative gradient.

At convergence,

```math
P_T\nabla f=0.
```

This is equivalent to

```math
\nabla f+\lambda\nabla g=0.
```

## Primal-dual gradient method

Evolve

```math
(x,\lambda)
```

simultaneously:

```math
x_{k+1}
=
x_k-\alpha_k\nabla_xL,
```

```math
\lambda_{k+1}
=
\lambda_k+\beta_k g(x_k).
```

## Newton's method

Solve the enlarged nonlinear system

```math
\boxed{
\begin{pmatrix}
\nabla_xL\\
g
\end{pmatrix}
=0
}
```

using Newton root finding.

Then classify the stationary point using curvature along feasible tangent directions:

```math
\boxed{
d^T\nabla_{xx}^2L\,d>0
}
```

for every nonzero tangent direction $d$.

The key conceptual distinction is:

```math
\boxed{
\text{Unconstrained minimum: }
\nabla f(x^*)=0
}
```

whereas

```math
\boxed{
\text{Equality-constrained minimum: }
\text{the tangent component of }\nabla f(x^*)\text{ is zero.}
}
```

Equivalently,

```math
\boxed{
\nabla f(x^*)+\lambda^*\nabla g(x^*)=0.
}
```
