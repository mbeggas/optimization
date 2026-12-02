# Part I — Globalization: making Newton reliable far from the solution

## 1. Why can the full Newton step fail?

**Goal.** See, on one clean example, that even for a strictly convex function the full step can diverge.

The Newton step minimizes the **model**. That tells us nothing about how well the model approximates $f$ at distance $\lVert p\rVert$.

**The counterexample.** $f(x)=\sqrt{1+x^2}$ is smooth, strictly convex ($f''>0$ everywhere) with unique minimizer $x^{\ast}=0$.
$$f'(x)=\frac{x}{\sqrt{1+x^2}},\qquad f''(x)=\frac1{(1+x^2)^{3/2}} .$$
The Newton step is
$$p_k=-\frac{f'}{f''}=-x(1+x^2), \qquad p_{k}=-x_{k}(1+x_{k}^{2})^{1}=-x_{k}-x_{k}^{3}, \qquad\boxed{x_{k+1}=-x_k^3}$$

| $\lvert x_0\rvert$ | behaviour |
|---|---|
| $<1$ | converges to 0 (cubically) |
| $=1$ | oscillates $\pm1$ forever |
| $>1$ | diverges |

From $x_0=3$: $3\to-27\to1.97\times10^{4}\to-7.6\times10^{12}$, and $f(3)=3.162$ while $f(-27)=27.02$. One iteration made the objective 8.5 times larger.

![sqrt counterexample](figures/fig07_sqrt_counterexample.png)
![sqrt counterexample](figures/fig07_bis_osculating-parbola.png)

**What to look at.** Left: the cobweb of $x\mapsto-x^3$. The green path from $x_0=0.9$ spirals into $0$, and the red path from $x_0=1.05$ spirals out. Right: far from the minimizer $f$ is almost a straight line ($f\approx\lvert x\rvert$), so the model sees tiny curvature and proposes a gigantic step to the vertex of a very wide parabola, far past the minimizer.

$$
x_1=-(0.9)^3=-0.729,\\\\
x_2=-(-0.729)^3\approx0.3874,\\\\
x_3\approx-0.0581,\\\\
x_4\approx0.000196.\\\\
$$

The sequence alternates between positive and negative values, but its magnitude decreases:
$$
0.9\to0.729\to0.3874\to0.0581\to0.000196.
$$
**Taxonomy of failures and their cures.**

| Failure | Cause | Remedy |
|---|---|---|
| Converges to a saddle or maximizer | $H\not\succ0$ | Hessian modification (§10) |
| Ascent direction | $g^TH^{-1}g\le0$ | Hessian modification (§10) |
| Huge step, near-singular $H$ | $\lambda_{\min}\approx0$ | Hessian modification (§10) |
| Step too long though $H\succ0$ | model invalid far away | damping (§9), trust region (§11) |

## 2. Damped Newton and line search

**Definition.** A globalization strategy for Newton's method that scales the Newton step $p_k = -H_k^{-1} g_k$ by a step size (damping factor) $\alpha \in ]0, 1]$:
$$x_{k+1} = x_k + \alpha p_k$$
where $\alpha$ is chosen via line search (e.g., Armijo backtracking) to guarantee a sufficient decrease in $f(x_k)$.

* **Damped phase (far from $x^*$):** Where the local quadratic model poorly reflects global curvature, the full step ($\alpha = 1$) can overshoot or diverge. Choosing $\alpha < 1$ shrinks the jump to ensure steady descent while preserving the Newton direction $p_k$.
* **Pure Newton phase (near $x^*$):** Always testing $\alpha = 1$ first (with $c_1 \in \left]0, \frac{1}{2}\right[$) allows the method to automatically accept $\alpha = 1$ near the minimum, recovering fast local convergence.

**Idea.** Keep the Newton direction $p_k$, and take $x_{k+1}=x_k+\alpha p_k$ with $0<\alpha\le1$, always trying $\alpha=1$ first.

**Recall: Armijo (sufficient decrease).** Accept $\alpha$ if
$$f(x_k+\alpha p_k)\le f(x_k)+c_1\alpha\,g_k^Tp_k,\qquad c_1\in(0,\tfrac12).$$
**Backtracking:** start at $\alpha=1$ and multiply by $\rho=\tfrac12$ until the condition holds. 

The backtracking loop terminates to an accepted step size $\alpha_k > 0$ if and only if $p_{k}$⁠ is a direction of local decrease, ie **only if $g_k^Tp_k<0$**.

**Example.** $f=\sqrt{1+x^2}$ from $x_0=3$, $p=-30$, $c_1=10^{-4}$:

| $\alpha$ | $f(x_0+\alpha p)$ | Armijo bound | |
|---|---|---|---|
| 1 | 27.0185 | 3.1594 | reject |
| 1/2 | 12.0416 | 3.1609 | reject |
| 1/4 | 4.6098 | 3.1616 | reject |
| 1/8 | 1.2500 | 3.1619 | **accept** |

The new point is $x_1=3-30/8=-0.75$, inside the region $|x|<1$ where pure Newton converges cubically ($x_2=-x_1^3=0.42$).

![Armijo](figures/fig08_armijo.png)

**What to look at.** $\phi(\alpha)=f(x_0+\alpha p)$ is the black curve. A step is accepted when $\phi$ lies **below** the dashed Armijo line. Only $\alpha=1/8$ (green) qualifies.





**The limitation.** Damping needs a descent direction. It cannot repair $H_k$ indefinite or singular. For that we must change the direction.



## 3. Hessian modification — the cornerstone

**Goal.** Repair the *direction* when $H_k$ is not positive definite, and understand why one scalar $\lambda$ also controls the step length.

### 3.1 The Idea: Artificially Introduce Positive Curvature

Suppose we modify the quadratic model by adding a simple quadratic function:

$$
\boxed{
m_\lambda(p) = m(p) + \frac{\lambda}{2}\|p\|^2
}
$$

Expanding:

$$
m_\lambda(p) = f(x) + g^T p + \frac{1}{2}p^T H p + \frac{\lambda}{2}p^T p.
$$

Since

$$
p^T p = p^T I p,
$$

we obtain

$$
m_\lambda(p) = f(x) + g^T p + \frac{1}{2}p^T (H + \lambda I)p.
$$

The modified Hessian is therefore:

$$
\boxed{\widetilde{H} = H + \lambda I}
$$

Do not change the objective. Change the model's Hessian so that the model has a well-defined minimizer:
$$\boxed{(H_k+\lambda I)\,p=-g_k,\qquad \lambda\ge0.}$$
If $H_k+\lambda I\succ0$ then $g^Tp=-g^T(H_k+\lambda I)^{-1}g<0$ for every $g\ne0$: **always a descent direction**.
#### 3.1.1 Geometric Intuition: Adding Curvature in Every Direction

To understand how modifying the Hessian changes the shape of our local quadratic model, consider the modified Hessian:
$$\widetilde{H} = H + \lambda I$$

For any **unit direction** $v$ (meaning $\|v\| = 1$, or $v^T v = 1$), the original directional curvature of the function is given by:
$$c(v) = v^T H v$$

When we replace $H$ with $\widetilde{H}$, the new directional curvature along $v$ becomes:
$$\begin{aligned}
\widetilde{c}(v) &= v^T(H + \lambda I)v \\
&= v^T H v + \lambda v^T v \\
&= v^T H v + \lambda \quad \text{(since } v^T v = 1\text{)}
\end{aligned}$$

Therefore:
$$\boxed{\widetilde{c}(v) = c(v) + \lambda}$$

> **Key Takeaway:** Adding $\lambda I$ shifts the curvature upward by **exactly $\lambda$ in every single direction** simultaneously—not just along the coordinate axes or eigenvectors. For example, if the steepest downward curve (smallest directional curvature) is $-5$, adding any $\lambda > 5$ lifts all curvatures strictly above zero, turning a saddle or hill into a bowl.

---

#### 3.1.2 Mathematical Explanation Using Eigenvalues

We can confirm this geometric intuition algebraically by looking at the eigenvalues of $H$. Suppose $(\mu_i, v_i)$ is an eigenpair of $H$, meaning:
$$H v_i = \mu_i v_i$$

Applying the modified Hessian $\widetilde{H} = H + \lambda I$ to the same eigenvector $v_i$ gives:
$$\begin{aligned}
(H + \lambda I)v_i &= H v_i + \lambda I v_i \\
&= \mu_i v_i + \lambda v_i \\
&= (\mu_i + \lambda)v_i
\end{aligned}$$

This reveals two crucial properties of $\widetilde{H}$:
1. **Unchanged principal axes:** $\widetilde{H}$ has the **exact same eigenvectors** $v_i$ as $H$.
2. **Shifted eigenvalues:** Each eigenvalue is simply increased by $\lambda$, so $\widetilde{\mu}_i = \mu_i + \lambda$.

##### Condition for Positive Definiteness
A symmetric matrix $\widetilde{H}$ is strictly positive definite ($\widetilde{H} \succ 0$) if and only if all of its eigenvalues are strictly positive:
$$\widetilde{\mu}_i = \mu_i + \lambda > 0, \qquad \forall i$$

Because adding $\lambda$ shifts all eigenvalues equally, we only need to ensure the **smallest eigenvalue** $\mu_{\min}(H)$ becomes strictly positive:
$$\boxed{\lambda > -\mu_{\min}(H)}$$

*(Note: If $H$ is already positive definite, $\mu_{\min}(H) > 0$, so we simply choose $\lambda = 0$.)*

---

#### 3.1.3 Numerical Example: Transforming a Saddle Surface

Consider a 2D point where the Hessian is indefinite (a saddle point):
$$H = \begin{pmatrix} -5 & 0 \\ 0 & 3 \end{pmatrix}$$

Here, the eigenvalues are $\mu_1 = -5$ and $\mu_2 = 3$, so $\mu_{\min}(H) = -5$. Applying our rule, we need $\lambda > -(-5) = 5$ to make the model strictly convex.

The modified Hessian is:
$$\widetilde{H} = H + \lambda I = \begin{pmatrix} -5 + \lambda & 0 \\ 0 & 3 + \lambda \end{pmatrix}$$

Observe how the quadratic model $m_\lambda(p) = \frac{1}{2}p^T \widetilde{H} p$ (with $p = (x, y)^T$) evolves as we increase $\lambda$:

| Damping Shift ($\lambda$) | Modified Hessian ($\widetilde{H}$) | Resulting Quadratic Model $m_\lambda(x, y)$ | Geometric Shape |
| :--- | :--- | :--- | :--- |
| **$\lambda = 0$** | $\begin{pmatrix} -5 & 0 \\ 0 & 3 \end{pmatrix}$ | $\frac{1}{2}(-5x^2 + 3y^2)$ | **Saddle surface** (curves down along $x$, up along $y$) |
| **$\lambda = 5$** | $\begin{pmatrix} 0 & 0 \\ 0 & 8 \end{pmatrix}$ | $4y^2$ | **Cylindrical trough** (completely flat along $x$; singular $\widetilde{H}$) |
| **$\lambda = 6$** | $\begin{pmatrix} 1 & 0 \\ 0 & 9 \end{pmatrix}$ | $\frac{1}{2}(x^2 + 9y^2)$ | **Strictly convex bowl** ($\widetilde{H} \succ 0$; unique minimizer exists) |



|![alt text](figures/newton-fig/saddle-point.jpg) | ![alt text](figures/newton-fig/flat-on-direction.jpg)| ![alt text](figures/newton-fig/convex.jpg)|
| :---: | :---: | :---: |
| **$\lambda = 0$**<br>$\frac{1}{2}(-5x^2 + 3y^2)$<br>Saddle surface | **$\lambda = 5$**<br>$4y^2$<br>Flat along one direction | **$\lambda = 6$**<br>$\frac{1}{2}(x^2 + 9y^2)$<br>Strictly convex surface |

### 3.2 Understanding Hessian Modification Through Eigendecomposition

#### A. Eigendecomposition of the Hessian

Since the Hessian $H$ is a real symmetric matrix, it admits an eigendecomposition:

$$
\boxed{H = Q\Lambda Q^T}
$$

where

$$
Q = \begin{pmatrix}

| & | & & | \\
v_1 & v_2 & \cdots & v_n \\

| & | & & |
\end{pmatrix}, \qquad
\Lambda = \begin{pmatrix}
\mu_1 & 0 & \cdots & 0 \\
0 & \mu_2 & \cdots & 0 \\
\vdots & \vdots & \ddots & \vdots \\
0 & 0 & \cdots & \mu_n
\end{pmatrix}.
$$

The columns of $Q$ are the orthonormal eigenvectors of the Hessian, and the diagonal elements of $\Lambda$ are their corresponding eigenvalues.

Geometrically:
* $Q$ defines the principal curvature directions.
* $\Lambda$ describes the amount of curvature along each of these directions.
* $Q^T$ transforms a vector from the original coordinate system into the eigenbasis.
* $Q$ transforms a vector from the eigenbasis back into the original coordinate system.

Since the eigenvectors are orthonormal,

$$
Q^T Q = Q Q^T = I.
$$

---

#### B. Newton's Method in the Eigenbasis

Recall the Newton direction:

$$
p_N = -H^{-1}g.
$$

Using the eigendecomposition,

$$
H^{-1} = (Q\Lambda Q^T)^{-1} = Q\Lambda^{-1}Q^T.
$$

Therefore,

$$
\boxed{p_N = -Q\Lambda^{-1}Q^T g.}
$$

This expression reveals the three geometric operations performed by Newton's method:

| Step | Operator | Resulting Vector | Geometric Interpretation |
| :--- | :--- | :--- | :--- |
| **1. Initial slope** | $-g$ | $-g$ | Negative gradient in the original coordinate system |
| **2. Change of basis** | $Q^T(-g)$ | $-\begin{pmatrix} \gamma_1 \\ \vdots \\ \gamma_n \end{pmatrix}$ | Express the gradient along the principal curvature directions |
| **3. Curvature correction** | $\Lambda^{-1}(-Q^T g)$ | $-\begin{pmatrix} \gamma_1/\mu_1 \\ \vdots \\ \gamma_n/\mu_n \end{pmatrix}$ | Scale each component according to its corresponding curvature |
| **4. Return to original basis** | $Q\left(-\Lambda^{-1}Q^T g\right)$ | $p_N = -\sum_{i=1}^n \frac{\gamma_i}{\mu_i} v_i$ | Transform the scaled step back into the original coordinate system |




More explicitly, let

$$
\gamma = Q^T g = \begin{pmatrix}
\gamma_1 \\
\vdots \\
\gamma_n
\end{pmatrix}.
$$

Then the gradient can be expressed as

$$
g = Q\gamma = \sum_{i=1}^{n} \gamma_i v_i.
$$

The Newton direction becomes

$$
\boxed{p_N = -\sum_{i=1}^{n} \frac{\gamma_i}{\mu_i} v_i.}
$$

Thus, Newton's method corrects the gradient by dividing each of its components by the corresponding curvature. However, this operation becomes problematic when an eigenvalue is negative or close to zero.

---

#### C. Eigendecomposition of the Modified Hessian

Consider the modified Hessian:

$$
\widetilde{H} = H + \lambda I.
$$

Using the eigendecomposition of $H$,

$$
\widetilde{H} = Q\Lambda Q^T + \lambda I.
$$

Since $I = QQ^T$, we obtain

$$
\begin{aligned}
\widetilde{H} &= Q\Lambda Q^T + \lambda QQ^T \\
&= Q\Lambda Q^T + Q(\lambda I)Q^T \\
&= Q(\Lambda + \lambda I)Q^T.
\end{aligned}
$$

Therefore,

$$
\boxed{\widetilde{H} = Q(\Lambda + \lambda I)Q^T}
$$

where

$$
\Lambda + \lambda I = \begin{pmatrix}
\mu_1 + \lambda & 0 & \cdots & 0 \\
0 & \mu_2 + \lambda & \cdots & 0 \\
\vdots & \vdots & \ddots & \vdots \\
0 & 0 & \cdots & \mu_n + \lambda
\end{pmatrix}.
$$

This result reveals the geometric meaning of Hessian modification: **the principal curvature directions remain unchanged, but the curvature along each direction increases by the same amount $\lambda$.**

Consequently, the modified Newton direction is

$$
p(\lambda) = -(H + \lambda I)^{-1}g = -Q(\Lambda + \lambda I)^{-1}Q^T g.
$$

Hence,

$$
\boxed{p(\lambda) = -\sum_{i=1}^{n} \frac{\gamma_i}{\mu_i + \lambda} v_i.}
$$

Comparing the two methods,

$$
\begin{aligned}
\text{Newton:} \qquad & p_N = -\sum_{i=1}^{n} \frac{\gamma_i}{\mu_i} v_i, \\[6pt]
\text{Modified Newton:} \qquad & p(\lambda) = -\sum_{i=1}^{n} \frac{\gamma_i}{\mu_i + \lambda} v_i.
\end{aligned}
$$

The only difference is that each gradient component is divided by a modified curvature rather than the actual curvature.

---

#### D. How the Modification Corrects Problematic Curvatures

Consider three possible situations:

1. **Negative curvature ($\mu_i < 0$):** In ordinary Newton, dividing by a negative eigenvalue reverses the orientation of the negative gradient component. By choosing $\lambda > |\mu_i|$, we obtain $\mu_i + \lambda > 0$, so the modified Newton component now points in the descent orientation along $v_i$.
2. **Near-zero curvature ($\mu_i \approx 0$):** Dividing by a very small eigenvalue produces an excessively large displacement ($|\gamma_i / \mu_i| \gg 1$). Provided $\lambda \gg |\mu_i|$, we have $\frac{\gamma_i}{\mu_i + \lambda} \approx \frac{\gamma_i}{\lambda}$, preventing excessive amplification of the gradient component.
3. **Large positive curvature ($\mu_i \gg \lambda$):** In this case, $\mu_i + \lambda \approx \mu_i$, so $\frac{\gamma_i}{\mu_i + \lambda} \approx \frac{\gamma_i}{\mu_i}$. The original Newton correction is approximately preserved.

For example, consider the following eigenvalues and choose $\lambda = 4$:

| Original curvature $\mu_i$ | Modified curvature $\mu_i + \lambda$ | Original scaling $1/\mu_i$ | Modified scaling $1/(\mu_i + \lambda)$ |
| :---: | :---: | :---: | :---: |
| $-3$ | $1$ | $-0.333$ | $1.000$ |
| $0.01$ | $4.01$ | $100.000$ | $0.249$ |
| $10$ | $14$ | $0.100$ | $0.071$ |
| $100$ | $104$ | $0.010$ | $0.0096$ |

To guarantee that every modified curvature is positive, we choose

$$
\boxed{\lambda > -\mu_{\min}(H), \qquad \lambda \geq 0.}
$$

---



 -->
### 3.3 Geometric reading: a bowl added to the model

The modified step solves
$$\min_p\ m(p)+\tfrac\lambda2\lVert p\rVert^2 .$$
The shift adds a bowl centred at $x_k$ that **penalizes long steps** and turns a downward-opening parabola upward.

![Shift geometry](figures/fig10_shift_geometry.png)

**What to look at.** $f=x^4/4-x^2/2$ at $x_k=0.3$. The red model opens downward ($f''=-0.73$), so Newton (red triangle) jumps to $x=-0.074$, **toward the local maximum**. The blue curve is the model plus $\tfrac\lambda2p^2$ with $\lambda=1.5$. It opens upward, its vertex is at $x=0.655$, and the step goes **toward the minimizer** $x=1$.
