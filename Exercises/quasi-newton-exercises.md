# Quasi-Newton Exercises

## Exercise 1 — Secant approximation in one dimension

Consider

```math
f(x)=\frac14x^4-\frac12x^2
```

with two consecutive iterates

```math
x_0=1.4,
\qquad
x_1=1.1.
```

1. Compute

   ```math
   g_0=f'(x_0),
   \qquad
   g_1=f'(x_1),
   ```

   then

   ```math
   s_1=x_1-x_0,
   \qquad
   y_1=g_1-g_0.
   ```

2. Estimate the curvature using

   ```math
   B_1=\frac{y_1}{s_1}.
   ```

   Then compute the quasi-Newton step

   ```math
   p_1=-\frac{g_1}{B_1}
   ```

   and the next point

   ```math
   x_2=x_1+p_1.
   ```

3. Compute the exact Newton step at $x_1$,

   ```math
   p_1^N=-\frac{f'(x_1)}{f''(x_1)},
   ```

   and compare it with the quasi-Newton step.

Explain briefly why the exact and secant curvature estimates are different.

---

## Exercise 2 — From the multidimensional secant equation to Broyden and BFGS

Consider

```math
f(x,y)=\frac12x^2+2y^2,
```

with

```math
\nabla f(x,y)=
\begin{pmatrix}
x\\
4y
\end{pmatrix}.
```

Let

```math
x_0=
\begin{pmatrix}
2\\
1
\end{pmatrix},
\qquad
x_1=
\begin{pmatrix}
1\\
0.5
\end{pmatrix},
```

and start from

```math
H_0=I.
```

### Part A — Multidimensional secant information

1. Compute

   ```math
   g_0=\nabla f(x_0),
   \qquad
   g_1=\nabla f(x_1),
   ```

   then

   ```math
   s_1=x_1-x_0,
   \qquad
   y_1=g_1-g_0.
   ```

2. Let

   ```math
   H=
   \begin{pmatrix}
   h_{11}&h_{12}\\
   h_{21}&h_{22}
   \end{pmatrix}.
   ```

   Write explicitly the secant equation

   ```math
   Hs_1=y_1.
   ```

   How many equations and how many unknowns does this give? Explain why the secant equation alone does not determine $H$ uniquely.

### Part B — Broyden update as prediction-error correction

1. Compute the gradient change predicted by the current approximation,

   ```math
   H_0s_1,
   ```

   and compare it with the observed gradient change $y_1$.

2. Compute the prediction error

   ```math
   r_1=y_1-H_0s_1.
   ```

   Interpret this vector.

3. Compute the Broyden update

   ```math
   H_1=H_0+\frac{r_1s_1^T}{s_1^Ts_1}.
   ```

4. Verify that the updated matrix satisfies

   ```math
   H_1s_1=y_1.
   ```

### Part C — Why move from Broyden to BFGS?

1. Check whether $H_1$ is symmetric.
2. Compute

   ```math
   s_1^Ty_1.
   ```

3. Explain why, when a quasi-Newton matrix is used as a Hessian approximation, it is desirable to preserve

   ```math
   H_1=H_1^T
   ```

   and

   ```math
   H_1\succ0.
   ```

4. Explain why the ordinary Broyden update motivates the use of BFGS, which seeks to preserve the secant information while maintaining the structure expected from a Hessian approximation.

---

## Exercise 3 — One complete BFGS iteration

Consider

```math
f(x,y)=\frac12x^2+2y^2,
```

with gradient

```math
\nabla f(x,y)=
\begin{pmatrix}
x\\
4y
\end{pmatrix}.
```

Start from

```math
x_0=
\begin{pmatrix}
2\\
1
\end{pmatrix},
\qquad
W_0=I,
```

where $W_0$ is the initial inverse Hessian approximation.

Use the step size

```math
\alpha_0=\frac14.
```

### Part A — First search direction and step

1. Compute

   ```math
   g_0=\nabla f(x_0).
   ```

2. Compute the initial BFGS direction

   ```math
   p_0=-W_0g_0.
   ```

3. Compute

   ```math
   x_1=x_0+\alpha_0p_0.
   ```

### Part B — Curvature information and BFGS update

1. Compute

   ```math
   g_1=\nabla f(x_1),
   ```

   then

   ```math
   s_1=x_1-x_0,
   \qquad
   y_1=g_1-g_0.
   ```

2. Check the curvature condition

   ```math
   s_1^Ty_1>0.
   ```

3. Compute

   ```math
   \rho_1=\frac1{y_1^Ts_1}.
   ```

4. Compute the inverse BFGS update

   ```math
   W_1
   =
   (I-\rho_1s_1y_1^T)
   W_0
   (I-\rho_1y_1s_1^T)
   +
   \rho_1s_1s_1^T.
   ```

5. Verify the inverse secant condition

   ```math
   W_1y_1=s_1.
   ```

### Part C — Effect of the learned curvature

1. Compute the next BFGS direction

   ```math
   p_1=-W_1g_1.
   ```

2. Compare it with the steepest-descent direction

   ```math
   -g_1.
   ```

3. Explain what curvature information BFGS has learned after the first step and how this information changes the next search direction.
