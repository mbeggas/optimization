# Lagrange Multipliers, KKT Conditions, and Trust-Region Methods — Exercises

## Exercise 1 — Classifying stationary points on a parabola

We want to minimize the objective function

```math
f(x,y)=x^2+(y-1)^2
```

subject to the equality constraint

```math
g(x,y)=y-x^2=0.
```

Geometrically, $f(x,y)$ is the squared distance from $(x,y)$ to $A=(0,1)$, and the constraint restricts $(x,y)$ to the parabola $y=x^2$.

1. **Geometry.** Sketch the parabola and several level sets of $f$. At the vertex $(0,0)$, compare the tangent to the parabola with the tangent to the level set through that point. Predict what happens to $f$ when you move slightly to either side of the vertex along the parabola.

2. **Lagrange multipliers and classification.** Form the Lagrangian $L(x,y,\lambda)=f(x,y)+\lambda g(x,y)$. Find all constrained stationary points and their corresponding multipliers. At each point, use the tangent direction $d=(1,2x)^T$ to evaluate $d^T\nabla^2_{(x,y)}L\,d$ and classify the point.

3. **Verification along the curve.** Parametrize the parabola by $r(t)=(t,t^2)$ and compute $\phi(t)=f(r(t))$. Compare the signs of $\phi''(t)$ at the stationary points with your results in Question 2. Complete the square in $\phi(t)$ to identify all global minima on the parabola.

## Exercise 2 — When does an inequality constraint become active?

A target point $A=(a,0)$ moves along the positive $x$-axis. Find the closest point to $A$ in the unit disk by minimizing

```math
f_a(x,y)=\frac12\big[(x-a)^2+y^2\big]
```

subject to

```math
g(x,y)=\frac12(x^2+y^2-1)\le 0.
```

1. **Geometry.** Sketch the disk and mark the targets $a=\frac12,\ 1,\ 2$. For each target, predict the closest feasible point and state whether the constraint is active there.
2. **KKT conditions.** Form the Lagrangian and write the four KKT conditions. Find the optimizer and the multiplier $\lambda$ for each of the three targets.
3. **Interpreting the multiplier.** For $a=1$ and $a=2$, evaluate $-\nabla f_a$ and $\nabla g$ at the optimizer. Explain how the constraint can be active in both cases while the multipliers differ. Then derive $x^*(a)$, $y^*(a)$, and $\lambda^*(a)$ for any $a\ge 0$.

## Exercise 3 — When does the trust region change the Newton step?

At the current iterate, consider the quadratic model in the step $p\in\mathbb R^2$:

```math
m(p)=g^Tp+\frac12p^THp,
\qquad
g=\begin{pmatrix}
-3\\
-6
\end{pmatrix},
\qquad
H=\begin{pmatrix}
1&0\\
0&4
\end{pmatrix}.
```

The trust-region method minimizes $m(p)$ subject to $\|p\|\le \Delta$. Writing $p=(p_1,p_2)^T$, we obtain

```math
m(p)=-3p_1-6p_2+\frac12p_1^2+2p_2^2,
\qquad
p_1^2+p_2^2\le \Delta^2.
```

1. **Newton step inside the region.** Take $\Delta=4$. Compute the unconstrained Newton step $p_N=-H^{-1}g$. Check whether it lies inside the trust region and determine the trust-region solution and its multiplier.
2. **Step on the boundary.** Take $\Delta=\sqrt 2$. Write the KKT stationarity equation using the constraint $\frac12(\|p\|^2-\Delta^2)\le 0$. Express $p$ in terms of the multiplier $\lambda$. Try $\lambda=2$, verify the KKT conditions, and explain why the resulting step minimizes the model over the disk.
3. **Comparison with a shortened Newton step.** Scale $p_N$ by a single positive factor so that the resulting step has length $\sqrt 2$. Compare its direction and model value with those of the trust-region step from Question 2. Using $H+\lambda I$, explain why the trust-region step scales the two coordinates of $p_N$ by different factors.
