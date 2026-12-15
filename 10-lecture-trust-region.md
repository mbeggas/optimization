# Trust-Region Methods for Newton Optimization

## 1. Motivation: why another globalization strategy?

Newton's method builds a local quadratic model of the objective around the current iterate $x_k$:

~~~math
m_k(p)
=
f(x_k)
+
\nabla f(x_k)^T p
+
\frac12 p^T \nabla^2 f(x_k) p.
~~~

Using

~~~math
g_k=\nabla f(x_k),
\qquad
H_k=\nabla^2 f(x_k),
~~~

the model becomes

~~~math
m_k(p)
=
f(x_k)+g_k^T p+\frac12 p^T H_k p.
~~~

If $H_k$ is positive definite, minimizing this quadratic model without any restriction gives

~~~math
H_kp_N=-g_k,
~~~

Hence the Newton step

~~~math
\boxed{
p_N=-H_k^{-1}g_k.
}
~~~

The new iterate is

~~~math
x_{k+1}=x_k+p_N.
~~~

Close to a nondegenerate local minimizer, this can be extremely effective. Farther away, however, two different difficulties can appear.

### 1.1 The direction can be unreliable -> Hassein Modification

If $H_k$ is indefinite, singular, or nearly singular, the Newton direction can fail to be a descent direction or can become excessively large.

A common safeguard is **Hessian modification**:

~~~math
H_k
\longrightarrow
H_k+\tau I,
~~~

leading to

~~~math
p_k=-(H_k+\tau I)^{-1}g_k.
~~~

The purpose is to repair the local curvature information and obtain a more reliable direction.

### 1.2 The direction can be good but the full step can be too large -> Dumped newton method

Even when $H_k\succ0$, the quadratic Taylor model is only a local approximation of the true function.

A common safeguard is therefore **damped Newton**:

~~~math
x_{k+1}=x_k+\alpha_kp_N,
\qquad
0<\alpha_k\le1.
~~~

The direction is kept, while the step length is reduced.

Line-search methods choose $\alpha_k$ by checking the behavior of the true objective along the Newton direction.

---

## 2. Why introduce a trust region if damping and Hessian modification already exist?

Damping and Hessian modification address two important failures:

~~~math
\boxed{
\text{damping controls step length}
}
~~~

and

~~~math
\boxed{
\text{Hessian modification repairs curvature and direction}.
}
~~~

However, they do so as separate corrections.

In damped Newton, a direction is first computed and then its length is adjusted.

In Hessian modification, the curvature model is first altered and then an unrestricted direction is computed from the modified model.

A trust-region method starts from a different question:

> Instead of first computing an unrestricted step and repairing it afterward, why not restrict from the beginning the region in which the local quadratic model is allowed to choose a step?

The central idea is therefore

~~~math
\boxed{
\text{use the quadratic model only inside a neighborhood where it is trusted}.
}
~~~

This neighborhood is the **trust region**.

---

## 3. What can a trust region handle more naturally?

### 3.1 A Newton step that is too long

Suppose $H_k\succ0$, so the Newton direction is meaningful, but

~~~math
\|p_N\|
~~~

is very large.

A line search says:

> Keep this direction and reduce its length.

A trust-region method says:

> Do not allow the quadratic model to search beyond a prescribed neighborhood.

Thus the restriction is imposed directly on the local model.

### 3.2 A nearly singular Hessian

If $H_k$ has a very small eigenvalue, the corresponding component of

~~~math
H_k^{-1}g_k
~~~

can become very large.

The trust-region constraint directly prevents an arbitrarily large step.

### 3.3 An indefinite Hessian

Suppose $H_k$ has a negative eigenvalue.

Then the quadratic model

~~~math
g_k^Tp+\frac12p^TH_kp
~~~

may be unbounded below over all $p$.

The unrestricted quadratic minimization problem may therefore have no minimum.

If the search is restricted to

~~~math
\|p\|\le\Delta_k,
~~~

the feasible set is bounded, and the quadratic model has a finite minimum inside the region.

This is a major advantage of the trust-region viewpoint:

~~~math
\boxed{
\text{the original curvature information can be retained while the step remains controlled}.
}
~~~

### 3.4 Direction and length can change together

Damped Newton uses

~~~math
p_{\mathrm{damped}}=\alpha_kp_N.
~~~

Therefore the direction is fixed.

A trust-region method instead minimizes the model over an entire ball. The resulting step can have both a different length and a different direction.

Thus

~~~math
\boxed{
\text{line search chooses how far to go along a chosen direction}
}
~~~

whereas

~~~math
\boxed{
\text{trust region chooses the best step inside a trusted neighborhood}.
}
~~~

---

## 4. The trust-region subproblem

Choose a radius

~~~math
\Delta_k>0.
~~~

The step $p$ is required to satisfy

~~~math
\boxed{
\|p\|\le\Delta_k.
}
~~~

The trust-region subproblem is

~~~math
\boxed{
\min_{\|p\|\le\Delta_k}
\;
g_k^Tp+\frac12p^TH_kp.
}
~~~

The constant term $f(x_k)$ is omitted because it does not affect the minimizer with respect to $p$.

The central interpretation is

~~~math
\boxed{
\text{the trust region limits where we trust the quadratic model, not whether we use curvature}.
}
~~~

---

## 5. Relationship with the ordinary Newton step

Assume first that $H_k\succ0$.

The unconstrained quadratic minimizer is

~~~math
p_N=-H_k^{-1}g_k.
~~~

Two cases arise.

### Case 1: Newton step inside the region

If

~~~math
\|p_N\|\le\Delta_k,
~~~

the trust-region constraint does not restrict the solution.

Therefore

~~~math
\boxed{
p_{\mathrm{TR}}=p_N.
}
~~~

Trust-region Newton reduces exactly to ordinary Newton.

### Case 2: Newton step outside the region

If

~~~math
\|p_N\|>\Delta_k,
~~~

the unrestricted model minimizer is not feasible.

The constrained minimizer must therefore be found on or inside the trust-region boundary.

For the usual nondegenerate active case,

~~~math
\boxed{
\|p_{\mathrm{TR}}\|=\Delta_k.
}
~~~

Importantly, this point is generally not obtained by simply scaling $p_N$.

---

## 6. Trust region versus damped Newton

Damped Newton uses

~~~math
p_D=\alpha p_N.
~~~

Thus every possible damped step lies on the ray

~~~math
\{\alpha p_N:\alpha\ge0\}.
~~~

Trust-region optimization searches over the full ball

~~~math
\{p:\|p\|\le\Delta_k\}.
~~~

This means that the trust-region solution can change direction.

To see this algebraically, write the eigendecomposition

~~~math
H_k=Q\Lambda Q^T,
~~~

with eigenvalues $\mu_i$, and expand

~~~math
g_k=\sum_i\gamma_iq_i.
~~~

The Newton step is

~~~math
p_N
=
-\sum_i\frac{\gamma_i}{\mu_i}q_i.
~~~

Damped Newton gives

~~~math
p_D
=
-\sum_i\frac{\alpha\gamma_i}{\mu_i}q_i.
~~~

Every component is multiplied by the same scalar $\alpha$, so the direction is preserved.

For the active trust-region solution we will obtain

~~~math
p_{\mathrm{TR}}
=
-\sum_i
\frac{\gamma_i}{\mu_i+\lambda}q_i.
~~~

Each curvature direction is changed differently. Therefore the direction generally changes.

---

## 7. KKT derivation of the trust-region step

The trust-region problem is

~~~math
\min_p
\quad
g_k^Tp+\frac12p^TH_kp
~~~

subject to

~~~math
\|p\|\le\Delta_k.
~~~

It is convenient to square the norm:

~~~math
p^Tp-\Delta_k^2\le0.
~~~

Define

~~~math
c(p)=p^Tp-\Delta_k^2.
~~~

The Lagrangian is

~~~math
\boxed{
\mathcal L(p,\lambda)
=
g_k^Tp
+
\frac12p^TH_kp
+
\frac{\lambda}{2}
\left(p^Tp-\Delta_k^2\right).
}
~~~

The factor $1/2$ multiplying the constraint term is introduced only to simplify differentiation.

### 7.1 Stationarity

Differentiate with respect to $p$.

~~~math
\nabla_p(g_k^Tp)=g_k.
~~~

Since $H_k$ is symmetric,

~~~math
\nabla_p
\left(
\frac12p^TH_kp
\right)
=
H_kp.
~~~

Also,

~~~math
\nabla_p
\left(
\frac{\lambda}{2}p^Tp
\right)
=
\lambda p.
~~~

Therefore stationarity gives

~~~math
g_k+H_kp+\lambda p=0.
~~~

Hence

~~~math
\boxed{
(H_k+\lambda I)p=-g_k.
}
~~~

If $H_k+\lambda I$ is nonsingular,

~~~math
\boxed{
p(\lambda)
=
-(H_k+\lambda I)^{-1}g_k.
}
~~~

### 7.2 Primal feasibility

~~~math
\boxed{
\|p\|\le\Delta_k.
}
~~~

### 7.3 Dual feasibility

~~~math
\boxed{
\lambda\ge0.
}
~~~

### 7.4 Complementary slackness

~~~math
\boxed{
\lambda
\left(
\|p\|^2-\Delta_k^2
\right)=0.
}
~~~

Therefore either

~~~math
\lambda=0
~~~

or

~~~math
\|p\|=\Delta_k.
~~~

This produces the two fundamental cases.

---

## 8. Interior solution: recovery of ordinary Newton

Suppose

~~~math
\|p\|<\Delta_k.
~~~

Then the constraint is inactive. Complementary slackness gives

~~~math
\lambda=0.
~~~

Stationarity becomes

~~~math
H_kp=-g_k.
~~~

Hence

~~~math
\boxed{
p=-H_k^{-1}g_k=p_N.
}
~~~

Thus an interior trust-region solution is simply the Newton step.

---

## 9. Active solution: the multiplier controls the step

Suppose the constraint is active.

Then

~~~math
\boxed{
\|p\|=\Delta_k
}
~~~

and, in the usual active case,

~~~math
\lambda>0.
~~~

From stationarity,

~~~math
p(\lambda)
=
-(H_k+\lambda I)^{-1}g_k.
~~~

The multiplier must be chosen so that

~~~math
\boxed{
\|p(\lambda)\|=\Delta_k.
}
~~~

Therefore $\lambda$ is not arbitrary. It is determined jointly by stationarity and the boundary condition.

---

## 10. Why is $H_k+\lambda I\succeq0$ also required?

The KKT stationarity equation

~~~math
(H_k+\lambda I)p=-g_k
~~~

only identifies a stationary candidate.

Stationarity alone does not guarantee that this candidate minimizes the quadratic model.

Differentiate the Lagrangian a second time with respect to $p$:

~~~math
\nabla_{pp}^2\mathcal L(p,\lambda)
=
H_k+\lambda I.
~~~

For the classical quadratic trust-region subproblem, the global minimizer is characterized by the existence of a multiplier satisfying

~~~math
\boxed{
H_k+\lambda I\succeq0.
}
~~~

The complete optimality characterization is

~~~math
\boxed{
\begin{aligned}
&(H_k+\lambda I)p=-g_k,\\
&H_k+\lambda I\succeq0,\\
&\lambda\ge0,\\
&\|p\|\le\Delta_k,\\
&\lambda(\|p\|-\Delta_k)=0.
\end{aligned}
}
~~~

Equivalently, complementary slackness may be written as

~~~math
\lambda
\left(
\|p\|^2-\Delta_k^2
\right)=0.
~~~

The important distinction is

~~~math
\boxed{
\text{first-order KKT conditions identify stationary candidates},
}
~~~

while

~~~math
\boxed{
H_k+\lambda I\succeq0
\text{ selects the correct curvature for the global model minimum}.
}
~~~

### 10.1 Why adding $\lambda I$ changes curvature

Suppose

~~~math
H_k=Q\Lambda Q^T
~~~

with eigenvalues

~~~math
\mu_1,\ldots,\mu_n.
~~~

Then

~~~math
H_k+\lambda I
=
Q(\Lambda+\lambda I)Q^T.
~~~

Its eigenvalues are

~~~math
\boxed{
\mu_i+\lambda.
}
~~~

Thus increasing $\lambda$ shifts every Hessian eigenvalue upward.

If $H_k$ contains negative curvature, sufficiently large $\lambda$ can make

~~~math
H_k+\lambda I\succeq0.
~~~

This resembles Hessian modification, but here $\lambda$ arises from the constrained optimization problem itself.

---

## 11. Analytical example: active trust-region constraint

Consider

~~~math
H=
\begin{pmatrix}
2&0\\
0&1
\end{pmatrix},
\qquad
g=
\begin{pmatrix}
4\\
0
\end{pmatrix},
\qquad
\Delta=1.
~~~

The ordinary Newton step is

~~~math
p_N=-H^{-1}g.
~~~

Since

~~~math
H^{-1}
=
\begin{pmatrix}
1/2&0\\
0&1
\end{pmatrix},
~~~

we obtain

~~~math
p_N=
\begin{pmatrix}
-2\\
0
\end{pmatrix}.
~~~

Its norm is

~~~math
\|p_N\|=2>1.
~~~

The Newton step lies outside the trust region, so the constraint is active.

From

~~~math
(H+\lambda I)p=-g,
~~~

we obtain

~~~math
p(\lambda)
=
\begin{pmatrix}
-\dfrac{4}{2+\lambda}\\
0
\end{pmatrix}.
~~~

The active boundary condition requires

~~~math
\|p(\lambda)\|=1.
~~~

Therefore

~~~math
\frac{4}{2+\lambda}=1,
~~~

so

~~~math
\boxed{
\lambda=2.
}
~~~

The trust-region step is

~~~math
\boxed{
p^*
=
\begin{pmatrix}
-1\\
0
\end{pmatrix}.
}
~~~

Finally,

~~~math
H+\lambda I
=
\begin{pmatrix}
4&0\\
0&3
\end{pmatrix}
\succ0.
~~~

Thus the curvature condition is satisfied.

---

## 12. Why the boundary condition alone is not sufficient

Consider an indefinite Hessian:

~~~math
H=
\begin{pmatrix}
-2&0\\
0&1
\end{pmatrix},
\qquad
g=
\begin{pmatrix}
1\\
0
\end{pmatrix},
\qquad
\Delta=1.
~~~

The quadratic model is

~~~math
q(p_1,p_2)
=
p_1-p_1^2+\frac12p_2^2.
~~~

From stationarity,

~~~math
(H+\lambda I)p=-g.
~~~

Thus

~~~math
p_1=-\frac{1}{\lambda-2},
\qquad
p_2=0.
~~~

The active boundary condition gives

~~~math
|p_1|=1.
~~~

Therefore

~~~math
\left|
\frac{1}{\lambda-2}
\right|
=1,
~~~

which produces

~~~math
\boxed{
\lambda=1
\quad\text{or}\quad
\lambda=3.
}
~~~

### Candidate 1: $\lambda=1$

~~~math
p=
\begin{pmatrix}
1\\
0
\end{pmatrix},
\qquad
\|p\|=1.
~~~

The boundary condition is satisfied, but

~~~math
H+\lambda I
=
\begin{pmatrix}
-1&0\\
0&2
\end{pmatrix}
~~~

is indefinite.

The model value is

~~~math
q(1,0)=0.
~~~

### Candidate 2: $\lambda=3$

~~~math
p=
\begin{pmatrix}
-1\\
0
\end{pmatrix},
\qquad
\|p\|=1.
~~~

Now

~~~math
H+\lambda I
=
\begin{pmatrix}
1&0\\
0&4
\end{pmatrix}
\succ0.
~~~

The model value is

~~~math
q(-1,0)=-2.
~~~

Thus

~~~math
q(-1,0)<q(1,0).
~~~

Both candidates satisfy the boundary condition, but only the second satisfies the curvature condition.

Therefore

~~~math
\boxed{
\|p\|=\Delta
\text{ alone does not identify the model minimizer}.
}
~~~

---

## 13. Finding the multiplier numerically

For an active trust-region constraint,

~~~math
p(\lambda)
=
-(H+\lambda I)^{-1}g.
~~~

We need

~~~math
\|p(\lambda)\|=\Delta.
~~~

Define the scalar function

~~~math
\boxed{
\phi(\lambda)
=
\|p(\lambda)\|-\Delta.
}
~~~

Then the multiplier can be found by solving

~~~math
\phi(\lambda)=0.
~~~

When $H+\lambda I\succ0$, increasing $\lambda$ decreases the size of the step.

In the Hessian eigenbasis,

~~~math
p(\lambda)
=
-\sum_i
\frac{\gamma_i}{\mu_i+\lambda}q_i.
~~~

As $\lambda$ increases, the denominators increase and the step components shrink.

This makes scalar root-finding methods such as bisection convenient.

---

## 14. Iterative example using bisection

Consider

~~~math
H=
\begin{pmatrix}
1&0\\
0&4
\end{pmatrix},
\qquad
g=
\begin{pmatrix}
2\\
4
\end{pmatrix},
\qquad
\Delta=0.8.
~~~

The Newton step is

~~~math
p_N
=
-H^{-1}g
=
\begin{pmatrix}
-2\\
-1
\end{pmatrix}.
~~~

Its norm is

~~~math
\|p_N\|
=
\sqrt5
\approx2.236.
~~~

Since

~~~math
2.236>0.8,
~~~

the constraint is active.

From KKT stationarity,

~~~math
p(\lambda)
=
\begin{pmatrix}
-\dfrac{2}{1+\lambda}\\[3mm]
-\dfrac{4}{4+\lambda}
\end{pmatrix}.
~~~

Therefore

~~~math
\|p(\lambda)\|
=
\sqrt{
\frac{4}{(1+\lambda)^2}
+
\frac{16}{(4+\lambda)^2}
}.
~~~

We seek

~~~math
\|p(\lambda)\|=0.8.
~~~

### Initial bracket

At

~~~math
\lambda=0,
~~~

~~~math
\|p(0)\|=2.236>0.8.
~~~

At

~~~math
\lambda=4,
~~~

~~~math
p(4)
=
\begin{pmatrix}
-0.4\\
-0.5
\end{pmatrix},
~~~

and

~~~math
\|p(4)\|
\approx0.640<0.8.
~~~

Therefore

~~~math
0<\lambda^*<4.
~~~

### Bisection iterations

| Iteration | $\lambda$ | $\|p(\lambda)\|$ | Decision |
|---:|---:|---:|---|
| 1 | $2$ | $0.943$ | too large: increase $\lambda$ |
| 2 | $3$ | $0.759$ | too small: decrease $\lambda$ |
| 3 | $2.5$ | $0.840$ | too large |
| 4 | $2.75$ | $0.797$ | slightly too small |
| 5 | $2.625$ | $0.818$ | too large |
| 6 | $2.6875$ | $0.807$ | too large |
| 7 | $2.71875$ | $0.802$ | very close |

Continuing gives approximately

~~~math
\boxed{
\lambda^*\approx2.73.
}
~~~

The corresponding step is approximately

~~~math
\boxed{
p^*
\approx
\begin{pmatrix}
-0.536\\
-0.594
\end{pmatrix},
}
~~~

with

~~~math
\boxed{
\|p^*\|\approx0.8.
}
~~~

The numerical rule is

~~~math
\boxed{
\|p(\lambda)\|>\Delta
\quad\Longrightarrow\quad
\lambda\text{ is too small},
}
~~~

and

~~~math
\boxed{
\|p(\lambda)\|<\Delta
\quad\Longrightarrow\quad
\lambda\text{ is too large}.
}
~~~

---

## 15. Minimizing the model does not guarantee improvement of the true function

The trust-region subproblem finds a step that minimizes the local model inside the trusted region.

However,

~~~math
m_k(p)
~~~

is only an approximation of

~~~math
f(x_k+p).
~~~

Therefore minimizing $m_k$ does not automatically guarantee that the true objective behaves as predicted.

The candidate step must be tested using the real function.

### 15.1 Predicted reduction

The model predicts a decrease of

~~~math
\boxed{
m_k(0)-m_k(p_k).
}
~~~

Because

~~~math
m_k(0)=f(x_k),
~~~

this is the reduction predicted by the quadratic approximation.

### 15.2 Actual reduction

Evaluate the true objective at

~~~math
x_k+p_k.
~~~

The actual reduction is

~~~math
\boxed{
f(x_k)-f(x_k+p_k).
}
~~~

---

## 16. The trust ratio

Compare actual and predicted reduction using

~~~math
\boxed{
\rho_k
=
\frac{
f(x_k)-f(x_k+p_k)
}{
m_k(0)-m_k(p_k)
}.
}
~~~

This ratio measures how well the quadratic model predicted the behavior of the true objective over the proposed step.

### If $\rho_k\approx1$

The model prediction is accurate. The quadratic model can be trusted over approximately this distance.

### If $0<\rho_k\ll1$

The objective decreased, but much less than the model predicted.

### If $\rho_k\le0$

The model predicted a reduction, but the true objective did not improve.

Thus

~~~math
\boxed{
\text{the model proposes the step, while the true function validates the model}.
}
~~~

---

## 17. Accepting or rejecting the step

If the agreement between the model and the real objective is sufficiently good, accept the trial step:

~~~math
\boxed{
x_{k+1}=x_k+p_k.
}
~~~

If the agreement is poor, reject it:

~~~math
\boxed{
x_{k+1}=x_k.
}
~~~

The precise numerical thresholds are implementation choices.

Conceptually,

~~~math
\rho_k\text{ sufficiently positive}
\quad\Longrightarrow\quad
\text{accept},
~~~

while poor or negative agreement suggests rejection.

---

## 18. Updating the trust-region radius

If the model was inaccurate, shrink the region:

~~~math
\boxed{
\Delta_{k+1}<\Delta_k.
}
~~~

If the model was accurate, keep or enlarge the region:

~~~math
\boxed{
\Delta_{k+1}\ge\Delta_k.
}
~~~

Thus the algorithm learns how far the local quadratic approximation can currently be trusted.

A qualitative policy is

~~~math
\boxed{
\begin{array}{ccl}
\rho_k\text{ poor}
&\Longrightarrow&
\text{shrink }\Delta_k,\\[2mm]
\rho_k\text{ acceptable}
&\Longrightarrow&
\text{accept and keep }\Delta_k,\\[2mm]
\rho_k\approx1
&\Longrightarrow&
\text{accept and possibly enlarge }\Delta_k.
\end{array}
}
~~~

---

## 19. Complete trust-region iteration

At iteration $k$:

1. Compute

~~~math
g_k=\nabla f(x_k),
\qquad
H_k=\nabla^2 f(x_k).
~~~

2. Construct

~~~math
m_k(p)
=
f(x_k)+g_k^Tp+\frac12p^TH_kp.
~~~

3. Choose a trust-region radius

~~~math
\Delta_k>0.
~~~

4. Solve

~~~math
p_k
\approx
\arg\min_{\|p\|\le\Delta_k}
m_k(p).
~~~

5. Compute the predicted reduction

~~~math
m_k(0)-m_k(p_k).
~~~

6. Compute the actual reduction

~~~math
f(x_k)-f(x_k+p_k).
~~~

7. Form

~~~math
\rho_k
=
\frac{
f(x_k)-f(x_k+p_k)
}{
m_k(0)-m_k(p_k)
}.
~~~

8. Accept or reject the trial point according to $\rho_k$.

9. Shrink, keep, or enlarge $\Delta_k$.

10. Repeat.

---

## 20. Conceptual summary

Newton's method asks

~~~math
\boxed{
\text{Where is the minimum of the local quadratic model?}
}
~~~

Damped Newton asks

~~~math
\boxed{
\text{How far should we move along the Newton direction?}
}
~~~

Hessian modification asks

~~~math
\boxed{
\text{How should the curvature model be repaired to produce a reliable direction?}
}
~~~

Trust-region methods ask

~~~math
\boxed{
\text{What is the best step inside the neighborhood where the model is trusted?}
}
~~~

The complete trust-region philosophy is

~~~math
\boxed{
\text{local model}
\;\longrightarrow\;
\text{constrained model minimization}
\;\longrightarrow\;
\text{trial step}
\;\longrightarrow\;
\text{comparison with }f
\;\longrightarrow\;
\text{adapt the trusted region}.
}
~~~

The method therefore combines

~~~math
\boxed{
\text{curvature information}
+
\text{step control}
+
\text{continuous validation of the local model}.
}
~~~
