# Quasi-Newton Exercises

## Exercise 01 — Secant approximation in one dimension

Consider the objective and the two successive iterates

```math
f(x)=\frac14 x^4-\frac12 x^2,
\qquad x_0=1.4,\qquad x_1=1.1.
```

1. Compute the gradients and their change along the step.

   ```math
   g_0=f'(x_0),\qquad g_1=f'(x_1),\qquad
   s_1=x_1-x_0,\qquad y_1=g_1-g_0.
   ```

2. Estimate the curvature with the secant equation, then compute the quasi-Newton direction and the next iterate using a unit step length.

   ```math
   B_1=\frac{y_1}{s_1},\qquad
   p_1=-\frac{g_1}{B_1},\qquad x_2=x_1+p_1.
   ```

3. Compute the exact Newton direction at $x_1$.

   ```math
   p_1^{\mathrm N}=-\frac{f'(x_1)}{f''(x_1)}.
   ```

   Compare the two directions and explain why the exact curvature $f''(x_1)$ and the secant estimate $B_1$ differ.

## Exercise 02 — From the multidimensional secant equation to Broyden and BFGS

Consider the objective and its gradient.

```math
f(x,y)=\frac12 x^2+2y^2,\qquad
\nabla f(x,y)=\begin{pmatrix}x\\4y\end{pmatrix}.
```

The successive iterates and the initial Hessian approximation are

```math
x_0=\begin{pmatrix}2\\1\end{pmatrix},\qquad
x_1=\begin{pmatrix}1\\0.5\end{pmatrix},\qquad H_0=I.
```

### Part A — The multidimensional secant equation

1. Compute $g_0=\nabla f(x_0)$ and $g_1=\nabla f(x_1)$, then compute the secant pair.

   ```math
   s_1=x_1-x_0,\qquad y_1=g_1-g_0.
   ```

2. For the matrix below, write the secant equation $Hs_1=y_1$ as scalar equations.

   ```math
   H=\begin{pmatrix}
   h_{11}&h_{12}\\
   h_{21}&h_{22}
   \end{pmatrix}.
   ```

3. Count the scalar equations and unknowns. Explain why the secant equation admits more than one matrix $H$.

### Part B — Broyden's rank-one update

1. Compute $H_0s_1$ and compare it with $y_1$. Compute the residual below and explain what it measures.

   ```math
   r_1=y_1-H_0s_1.
   ```

2. Compute the updated Hessian approximation using Broyden's formula.

   ```math
   H_1=H_0+\frac{r_1s_1^\top}{s_1^\top s_1}.
   ```

3. Verify that $H_1s_1=y_1$.

### Part C — Why move from Broyden to BFGS?

1. Check whether $H_1$ is symmetric.
2. Compute $s_1^\top y_1$.
3. Explain why symmetry and positive definiteness are desirable when a quasi-Newton matrix serves as a Hessian approximation.

   ```math
   H_1=H_1^\top,\qquad H_1\succ 0.
   ```

4. Use your results to explain why BFGS aims to satisfy the secant equation while preserving these Hessian approximation properties.

## Exercise 03 — One complete BFGS iteration

Consider the objective and its gradient.

```math
f(x,y)=\frac12 x^2+2y^2,\qquad
\nabla f(x,y)=\begin{pmatrix}x\\4y\end{pmatrix}.
```

Start from the following point, inverse Hessian approximation, and step length.

```math
x_0=\begin{pmatrix}2\\1\end{pmatrix},\qquad
W_0=I,\qquad \alpha_0=\frac14.
```

### Part A — The first step

Compute the initial gradient, search direction, and new iterate.

```math
g_0=\nabla f(x_0),\qquad
p_0=-W_0g_0,\qquad x_1=x_0+\alpha_0p_0.
```

### Part B — Updating the inverse Hessian approximation

1. Compute $g_1=\nabla f(x_1)$ and the secant pair. Verify the curvature condition.

   ```math
   s_1=x_1-x_0,\qquad y_1=g_1-g_0,\qquad s_1^\top y_1>0.
   ```

2. Compute $\rho_1$ and use the inverse BFGS formula to find $W_1$.

   ```math
   \rho_1=\frac{1}{y_1^\top s_1}.
   ```

   ```math
   W_1=
   \bigl(I-\rho_1s_1y_1^\top\bigr)W_0
   \bigl(I-\rho_1y_1s_1^\top\bigr)
   +\rho_1s_1s_1^\top.
   ```

3. Verify the inverse secant equation $W_1y_1=s_1$.

### Part C — The next search direction

Compute the next BFGS direction and compare it with steepest descent.

```math
p_1=-W_1g_1,\qquad p_1^{\mathrm{SD}}=-g_1.
```

Explain what curvature information BFGS learned from the first step and how it changes the next search direction.
