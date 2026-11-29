## Exercise 05 — Damped Newton and Armijo Line Search in 2D

**Aim:** Understand why the full Newton step can fail even when the Hessian is positive definite and the Newton direction is a descent direction, and how Armijo backtracking corrects the **step length** without changing the Newton direction.

Consider

```math
f(x,y)=\sqrt{1+x^2}+\sqrt{1+y^2}.
```

Starting from

```math
x_0=
\begin{pmatrix}
2\\
1
\end{pmatrix},
```

use damped Newton with Armijo backtracking.

The gradient is

```math
\nabla f(x,y)=
\begin{pmatrix}
\dfrac{x}{\sqrt{1+x^2}}\\[6pt]
\dfrac{y}{\sqrt{1+y^2}}
\end{pmatrix},
```

and the Hessian is

```math
H(x,y)=
\begin{pmatrix}
\dfrac{1}{(1+x^2)^{3/2}} & 0\\[8pt]
0 & \dfrac{1}{(1+y^2)^{3/2}}
\end{pmatrix}.
```

The Newton direction $p_k$ is obtained from

```math
H_k p_k=-g_k,
```

and the damped update is

```math
x_{k+1}=x_k+\alpha_k p_k.
```

Use Armijo backtracking with

```math
c_1=10^{-4},
\qquad
\rho=\frac12.
```

### Part A — Compute the Newton direction

1. Evaluate the gradient at $x_0$:

```math
g_0=\nabla f(x_0).
```

2. Evaluate the Hessian at $x_0$:

```math
H_0=H(x_0).
```

3. Verify that $H_0$ is positive definite.

4. Solve

```math
H_0p_0=-g_0
```

and show that

```math
p_0=
\begin{pmatrix}
-10\\
-2
\end{pmatrix}.
```

5. Compute

```math
g_0^Tp_0.
```

Verify that

```math
g_0^Tp_0<0.
```

What does this tell us about the Newton direction $p_0$?

---

### Part B — Why the full Newton step fails

6. Compute the full Newton iterate

```math
x_0+p_0.
```

7. Using

```math
f(x_0)\approx 3.6503,
```

and

```math
f(x_0+p_0)\approx 9.4765,
```

compare the two objective values.

Does the full Newton step decrease the objective?

8. We have found that $p_0$ is a descent direction because

```math
g_0^Tp_0<0,
```

but the full step with $\alpha=1$ increases the objective.

Explain why there is no contradiction.

In particular, distinguish between:

- a **descent direction**;
- an appropriate **step length**.

---

### Part C — Armijo backtracking

The Armijo condition is

```math
f(x_0+\alpha p_0)
\le
f(x_0)+c_1\alpha g_0^Tp_0.
```

For this iteration,

```math
f(x_0)\approx 3.6503,
```

and

```math
g_0^Tp_0\approx -10.358.
```

The required numerical values are already provided in the following table.

| $\alpha$ | $x_0+\alpha p_0$ | $f(x_0+\alpha p_0)$ | $f(x_0)+c_1\alpha g_0^Tp_0$ | Decision |
|---:|---:|---:|---:|---|
| $1$ | $(-8,-1)$ | $9.4765$ | $3.6493$ | ? |
| $\frac12$ | $(-3,0)$ | $4.1623$ | $3.6498$ | ? |
| $\frac14$ | $(-0.5,0.5)$ | $2.2361$ | $3.6500$ | ? |

9. For each row, compare the two sides of the Armijo inequality and decide whether the step is **accepted** or **rejected**.

10. Determine the first accepted step size $\alpha_0$.

11. Compute the accepted iterate

```math
x_1=x_0+\alpha_0p_0.
```

12. Verify that

```math
f(x_1)<f(x_0).
```

13. Compare $p_0$ and $\alpha_0p_0$.

Does damping modify the Newton direction, the step length, or both?

---

### Part D — From damped Newton back to pure Newton

14. At the accepted point $x_1$, compute

```math
g_1=\nabla f(x_1),
```

and

```math
H_1=H(x_1).
```

15. Solve

```math
H_1p_1=-g_1.
```

16. Test whether the full step $\alpha=1$ satisfies the Armijo condition at $x_1$.

17. Explain the two phases of damped Newton:

- **far from the minimizer:** the Newton direction may be useful, but the full step can be too long, so $\alpha_k<1$ is needed;
- **near the minimizer:** the quadratic model becomes more accurate and $\alpha_k=1$ is eventually accepted.

### Final conceptual question

Suppose instead that

```math
g_k^Tp_k>0.
```

Can reducing $\alpha$ make $p_k$ into a descent direction?

Use the first-order approximation

```math
f(x_k+\alpha p_k)
\approx
f(x_k)+\alpha g_k^Tp_k
```

to justify your answer.

What limitation of damped Newton does this reveal, and why does it motivate **Hessian modification**?
**Aim:** Understand why a full Newton step may fail even when the Newton direction is a descent direction, and how line search repairs the **step length without changing the direction**.

## Exercise 06 — Hessian Modification in 2D

**Aim:** Understand why ordinary Newton can fail far from the minimizer when the local Hessian is indefinite, and how Hessian modification repairs the local quadratic model and the search direction.

Consider

```math
f(x,y)=\frac{1}{4}x^4-\frac{1}{2}x^2+\frac{1}{2}x+\frac{1}{2}y^2,
```

with starting point

```math
x_0=\begin{pmatrix}0.3\\ 1\end{pmatrix}.
```

The gradient is

```math
\nabla f(x,y)=\begin{pmatrix}x^3-x+\frac12\\ y\end{pmatrix},
```

and the Hessian is

```math
H(x,y)=\begin{pmatrix}3x^2-1 & 0\\ 0 & 1\end{pmatrix}.
```

The unique minimizer is approximately

```math
x^*\approx\begin{pmatrix}-1.1915\\ 0\end{pmatrix}.
```

At the starting point,

```math
g_0=\begin{pmatrix}0.227\\ 1\end{pmatrix},
\qquad
H_0=\begin{pmatrix}-0.73 & 0\\ 0 & 1\end{pmatrix}.
```

---

### Part A — Ordinary Newton and the local curvature problem

1. Using the eigenvalues of $H_0$, determine whether the local quadratic model is convex or indefinite. Interpret the curvature in the $x$- and $y$-directions.
2. Solve the ordinary Newton system

   ```math
   H_0p_N=-g_0
   ```

   and compare the $x$-component of $p_N$ with the position of the minimizer $x^*$.
3. Using the provided level-set plot, explain why the Newton direction is geometrically suspicious and relate this behavior to the negative curvature in the $x$-direction.

---

### Part B — Determine the Hessian modification

We modify the Hessian by

```math
\widetilde H_0=H_0+\lambda I.
```

1. Write the eigenvalues of $\widetilde H_0$ and determine the condition on $\lambda$ such that

   ```math
   \widetilde H_0\succeq 0.
   ```

   What happens if $\lambda$ is chosen exactly at the smallest admissible value?

2. Deduce the condition on $\lambda$ such that

   ```math
   \widetilde H_0\succ 0.
   ```

   Express the result using

   ```math
   \lambda>-\lambda_{\min}(H_0).
   ```

3. Choose the simple admissible value $\lambda=1$, compute $H_0+I$, and explain how the two directional curvatures have changed.

---

### Part C — Modified Newton direction

1. Using $\lambda=1$, solve

   ```math
   (H_0+I)p_M=-g_0.
   ```

2. Compare the ordinary Newton direction $p_N$ and the modified Newton direction $p_M$:
   - compare the signs of their $x$-components;
   - determine which one points toward the minimizer.
3. Compute

   ```math
   g_0^Tp_M
   ```

   and verify that

   ```math
   g_0^Tp_M<0.
   ```

   Explain what this tells us about the modified Newton direction.

---

### Part D — Hessian modification versus damping

1. Compare

   ```math
   (H_k+\lambda I)p_k=-g_k
   ```

   with

   ```math
   x_{k+1}=x_k+\alpha p_k.
   ```

   Explain the different roles of $\lambda$ and $\alpha$.

2. Which parameter changes the local curvature model and can therefore change the search direction? Which parameter changes only how far we move along an already chosen direction?
3. Explain why damping alone cannot repair a Newton direction generated by an indefinite Hessian.

## Exercise 07 — Robust Newton: Hessian Modification + Line Search

**Aim:** Understand why practical Newton methods often need both safeguards: Hessian modification to obtain a descent direction and line search to control its length.

Consider the nonconvex objective

```math

f(x,y)
=
(x^2-1)^2+2y^2

```

with starting point

```math

(x_0,y_0)=(0.2,1).

```

The function has two minima,

```math

(-1,0)
\qquad\text{and}\qquad
(1,0),

```

and a stationary point at the origin.

---

### Part A — Ordinary Newton

1. Compute the gradient

```math

\nabla f(x,y)

```

and Hessian

```math

H(x,y).

```

2. Evaluate them at $(x_0,y_0)$.

3. Determine the eigenvalues of $H(x_0,y_0)$.

Is the local quadratic model convex?

4. Solve

```math

H_0p_N=-g_0

```

and compute the full Newton iterate

```math

(x_0,y_0)+p_N.

```

5. Observe where the $x$-coordinate moves.

Is ordinary Newton moving toward the nearby minimum $(1,0)$, or toward the stationary point near the origin?

6. Compute the Newton direction again at the new point and evaluate

```math

g^Tp_N.

```

What difficulty begins to appear as Newton approaches the saddle?

---

### Part B — Modify the Hessian

Return to

```math

(x_0,y_0)=(0.2,1).

```

Use the modified Hessian

```math

\widetilde H=H+4I.

```

7. Verify that $\widetilde H\succ0$.

8. Solve

```math

(H+4I)p=-g.

```

9. Verify that

```math

g^Tp<0.

```

The Hessian modification has therefore repaired the direction.

---

### Part C — But is the full modified step safe?

10. Compute the point obtained with

```math

\alpha=1.

```

Evaluate the objective there.

Does the full modified Newton step decrease $f$?

11. Now test

```math

\alpha=\frac12.

```

Compute

```math

(x_0,y_0)+\frac12p

```

and evaluate the objective.

12. Using Armijo backtracking with $c_1=10^{-4}$, determine whether $\alpha=\frac12$ is accepted.

---

### Part D — Synthesis

13. Complete the following interpretation:

- Ordinary Newton uses the curvature but the indefinite Hessian can give a poor direction.
- Damping alone can only __________.
- Hessian modification makes the quadratic model __________ and produces a __________ direction.
- A shift just above the positive-definiteness threshold can still produce a very __________ step.
- Line search then controls the __________ of this corrected direction.

14. Explain why the robust iteration

```math

\boxed{
(H_k+\lambda_k I)p_k=-g_k,
\qquad
x_{k+1}=x_k+\alpha_kp_k
}

```

contains two different controls:

```math

\lambda_k
\quad\text{controls the local curvature model/direction},

```

whereas

```math

\alpha_k
\quad\text{controls how far we move along that direction}.

```

### Final conceptual question

Near a strict local minimizer, suppose

```math

H(x^*)\succ0

```

and the quadratic model becomes accurate.

Explain why a well-designed modified/damped Newton method should eventually obtain

```math

\lambda_k\rightarrow0,
\qquad
\alpha_k\rightarrow1,

```

and therefore recover ordinary Newton's fast local convergence.....


