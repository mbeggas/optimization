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

Consider

$$

f(x)=\sqrt{1+x^2},

$$

starting from

$$

x_0=2.

$$

Use Armijo backtracking with

$$

c_1=10^{-4},
\qquad
\rho=\frac12.

$$

### Part A — The full Newton step

1. Compute $f'(x)$ and $f''(x)$.

2. Show that the one-dimensional Newton direction can be written as

$$

p_N(x)
=
-\frac{f'(x)}{f''(x)}
=
-x(1+x^2).

$$

3. Compute the Newton direction $p_0$ at $x_0=2$.

4. Compute the point obtained using the full Newton step,

$$

x_0+p_0,

$$

and compare

$$

f(x_0+p_0)
\qquad\text{with}\qquad
f(x_0).

$$

Does the full Newton step decrease the objective?

5. Compute

$$

f'(x_0)p_0.

$$

Is $p_0$ nevertheless a descent direction?

Explain why there is no contradiction between the answers to Questions 4 and 5.

---

### Part B — Armijo backtracking

The Armijo condition is

$$

f(x_k+\alpha p_k)
\le
f(x_k)+c_1\alpha f'(x_k)p_k.

$$

Starting with $\alpha=1$, test successively

$$

\alpha=1,\qquad
\frac12,\qquad
\frac14,\qquad\ldots

$$

6. For $\alpha=1$, compute both sides of the Armijo inequality. Is the step accepted?

7. Repeat for

$$

\alpha=\frac12.

$$

8. Repeat for

$$

\alpha=\frac14.

$$

9. Determine the first accepted value of $\alpha$, and calculate the new iterate $x_1$.

---

### Part C — What damping actually changes

10. Compare the vectors $p_0$ and $\alpha p_0$.

What has changed?

- the direction,
- the length,
- or both?

11. Starting from the accepted point $x_1$, compute the new Newton direction and test whether the full step $\alpha=1$ satisfies Armijo.

12. Explain the two phases of damped Newton:

- the **damped phase**, far from the minimizer;
- the **pure Newton phase**, near the minimizer.

### Conceptual question

Suppose the Newton direction satisfies

$$

\nabla f(x_k)^Tp_k>0.

$$

Can reducing $\alpha$ transform $p_k$ into a descent direction?

Explain why line search controls how **far** we move but does not repair a fundamentally incorrect Newton direction.

---

## Exercise 06 — When Damping Is Not Enough: Hessian Modification

**Aim:** Understand how an indefinite Hessian can make the Newton direction point uphill, and how adding $\lambda I$ repairs the local quadratic model.

At some iteration $x_k$, suppose the gradient and Hessian are

$$

g=
\begin{pmatrix}
1\\
-2
\end{pmatrix},
\qquad
H=
\begin{pmatrix}
0&2\\
2&0
\end{pmatrix}.

$$

### Part A — Diagnose the Newton direction

1. Verify that $H$ is symmetric.

2. Find the eigenvalues and normalized eigenvectors of $H$.

3. Is $H$

- positive definite,
- negative definite,
- or indefinite?

Give both an algebraic and geometric interpretation.

4. Solve the ordinary Newton system

$$

Hp_N=-g.

$$

5. Compute

$$

g^Tp_N.

$$

Is the Newton direction a descent direction?

6. Explain in the eigenbasis why one component of the Newton step has the wrong orientation.

---

### Part B — Why damping cannot solve this problem

Suppose we try

$$

x_{k+1}=x_k+\alpha p_N,
\qquad
\alpha>0.

$$

7. Using the first-order approximation

$$

f(x_k+\alpha p_N)
\approx
f(x_k)+\alpha g^Tp_N,

$$

explain what happens for sufficiently small positive $\alpha$.

8. Why can Armijo backtracking not repair the Newton direction simply by repeatedly decreasing $\alpha$?

9. State clearly the distinction:

$$

\boxed{\text{line search modifies the step length}}

$$

whereas

$$

\boxed{\text{Hessian modification changes the direction itself.}}

$$

---

### Part C — Modify the Hessian

Consider

$$

\widetilde H(\lambda)=H+\lambda I.

$$

10. Show that the eigenvectors of $H$ are unchanged and that the eigenvalues become

$$

2+\lambda,
\qquad
-2+\lambda.

$$

11. Determine the condition on $\lambda$ such that

$$

H+\lambda I\succ0.

$$

12. What happens at exactly

$$

\lambda=2?

$$

Why is choosing the shift exactly at the threshold a bad idea?

---

### Part D — Modified Newton directions

For each of the following values,

$$

\lambda=2.1,\qquad
\lambda=3,\qquad
\lambda=10,

$$

solve

$$

(H+\lambda I)p(\lambda)=-g.

$$

For each value:

13. Compute $p(\lambda)$.

14. Compute

$$

g^Tp(\lambda).

$$

Verify that the direction is now a descent direction.

15. Compute $\|p(\lambda)\|_2$.

What happens to the step length as $\lambda$ increases?

16. Explain why the step for $\lambda=2.1$ can be very large even though the modified Hessian is already positive definite.

Relate this to the eigenvalue

$$

-2+\lambda.

$$

---

### Part E — Transition toward gradient descent

17. Show algebraically that

$$

p(\lambda)
=
-(H+\lambda I)^{-1}g

$$

satisfies

$$

p(\lambda)
\approx
-\frac1\lambda g

$$

when $\lambda$ is very large.

18. Compare the direction obtained for $\lambda=10$ with the negative-gradient direction $-g$.

### Conceptual question

Explain the three simultaneous effects of increasing $\lambda$:

1. negative curvature is shifted toward positive curvature;
2. the direction moves toward the negative gradient;
3. the step becomes shorter.

Why can $\lambda$ therefore be interpreted as a parameter controlling **how much we trust the Hessian**?

---

## Exercise 07 — Robust Newton: Hessian Modification + Line Search

**Aim:** Understand why practical Newton methods often need both safeguards: Hessian modification to obtain a descent direction and line search to control its length.

Consider the nonconvex objective

$$

f(x,y)
=
(x^2-1)^2+2y^2

$$

with starting point

$$

(x_0,y_0)=(0.2,1).

$$

The function has two minima,

$$

(-1,0)
\qquad\text{and}\qquad
(1,0),

$$

and a stationary point at the origin.

---

### Part A — Ordinary Newton

1. Compute the gradient

$$

\nabla f(x,y)

$$

and Hessian

$$

H(x,y).

$$

2. Evaluate them at $(x_0,y_0)$.

3. Determine the eigenvalues of $H(x_0,y_0)$.

Is the local quadratic model convex?

4. Solve

$$

H_0p_N=-g_0

$$

and compute the full Newton iterate

$$

(x_0,y_0)+p_N.

$$

5. Observe where the $x$-coordinate moves.

Is ordinary Newton moving toward the nearby minimum $(1,0)$, or toward the stationary point near the origin?

6. Compute the Newton direction again at the new point and evaluate

$$

g^Tp_N.

$$

What difficulty begins to appear as Newton approaches the saddle?

---

### Part B — Modify the Hessian

Return to

$$

(x_0,y_0)=(0.2,1).

$$

Use the modified Hessian

$$

\widetilde H=H+4I.

$$

7. Verify that $\widetilde H\succ0$.

8. Solve

$$

(H+4I)p=-g.

$$

9. Verify that

$$

g^Tp<0.

$$

The Hessian modification has therefore repaired the direction.

---

### Part C — But is the full modified step safe?

10. Compute the point obtained with

$$

\alpha=1.

$$

Evaluate the objective there.

Does the full modified Newton step decrease $f$?

11. Now test

$$

\alpha=\frac12.

$$

Compute

$$

(x_0,y_0)+\frac12p

$$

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

$$

\boxed{
(H_k+\lambda_k I)p_k=-g_k,
\qquad
x_{k+1}=x_k+\alpha_kp_k
}

$$

contains two different controls:

$$

\lambda_k
\quad\text{controls the local curvature model/direction},

$$

whereas

$$

\alpha_k
\quad\text{controls how far we move along that direction}.

$$

### Final conceptual question

Near a strict local minimizer, suppose

$$

H(x^*)\succ0

$$

and the quadratic model becomes accurate.

Explain why a well-designed modified/damped Newton method should eventually obtain

$$

\lambda_k\rightarrow0,
\qquad
\alpha_k\rightarrow1,

$$

and therefore recover ordinary Newton's fast local convergence.