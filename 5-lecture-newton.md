# Newton and Quasi-Newton Optimization Methods



**Notation.** $f:\mathbb R^n\to\mathbb R$ is the objective, $g_k=\nabla f(x_k)$, $H_k=\nabla^2f(x_k)$ (symmetric), $p_k$ is the step, $x_{k+1}=x_k+\alpha_kp_k$. For root finding, $F:\mathbb R^n\to\mathbb R^n$ and $J$ is its Jacobian. $\kappa=\lambda_{\max}/\lambda_{\min}$ is the condition number.

**Roadmap.**

| Part | Question |
|---|---|
| 0 | What is wrong with gradient descent? |
| I | How do we solve $F(x)=0$ by linearization? |
| II | What happens if $F=\nabla f$, and why does it fix gradient descent? |
| III | Why can the Newton step fail, and how do we repair it? |
| IV | Can we avoid computing the Jacobian? |
| V | Can we avoid computing the Hessian (BFGS)? |

---

# Part 0 — The problem: gradient descent zigzags

**Goal.** See, with numbers, the failure we want to cure. Parts I–II will then show how Newton cures it.

We use a **rotated** ellipse, so that nothing can be explained away as "just rescale the coordinates":

$$f(x)=\tfrac12x^TAx,\qquad A=\begin{pmatrix}50.5&49.5\\\\49.5&50.5\end{pmatrix}.$$

Its eigenvalues are $1$ (eigenvector $(1,-1)/\sqrt2$) and $100$ (eigenvector $(1,1)/\sqrt2$), so $\kappa=100$. The minimizer is $x^{\ast}=0$ and the valley runs along $(1,-1)$.

![GD zigzag](figures/fig00_gd_zigzag.png)

**What to look at.** The red path is gradient descent with *exact* line search from $x_0=(0.6,-0.4)$. It bounces between the two walls of the valley with right-angle turns, while progress along the valley is slow. It needs 41 iterations to reach $\lVert\nabla f\rVert<10^{-8}$ even from this friendly start.

**Why the turns are right angles.** With exact line search, $\phi(\alpha)=f(x_k-\alpha g_k)$ is minimized when $\phi'(\alpha)=-\nabla f(x_{k+1})^Tg_k=0$. So consecutive gradients are orthogonal: $g_{k+1}^Tg_k=0$. In a narrow valley, a path of mutually orthogonal steps must zigzag. The notebook prints these inner products (all $\approx10^{-14}$ or smaller).

> **The promise.** By the end of Part II you will be able to explain exactly why this happens, and Newton's method will solve this problem in **one** step.

---

# Part I — Newton's method for root finding

## 1. The root-finding problem

**Goal.** Fix the vocabulary and separate two problems that are easily confused.

- **Root finding:** given $F:\mathbb R^n\to\mathbb R^n$, find $x$ with $F(x)=0$.
- **Optimization:** given $f:\mathbb R^n\to\mathbb R$, find $x$ minimizing $f$.

They are different problems. A root of some function is not automatically a minimum or a maximum of anything. The two meet in one place: at a local minimizer of a differentiable $f$ we have $\nabla f(x^{\ast})=0$, which is a root-finding problem for $F=\nabla f$ (Part II).

## 2. Newton–Raphson in one dimension

**Goal.** Derive the update and understand it geometrically.

**Idea.** Replace $F$ near the current point by its tangent line, and jump to where that line crosses zero.

**Derivation.** The first-order Taylor approximation is
$$F(x_k+p)\approx F(x_k)+F'(x_k)\,p .$$
Choose $p_k$ so that the *approximation* equals zero:
$$F(x_k)+F'(x_k)p_k=0\quad\Longrightarrow\quad p_k=-\frac{F(x_k)}{F'(x_k)},$$
$$\boxed{x_{k+1}=x_k-\frac{F(x_k)}{F'(x_k)}}$$
Newton replaces one hard nonlinear problem by a sequence of easy linear ones.

**Example: $\sqrt2$.** Solve $F(x)=x^2-2=0$ from $x_0=2$ (the notebook prints these):

| $k$ | $x_k$ | error $\lvert x_k-\sqrt2\rvert$ |
|---|---|---|
| 0 | 2.000000000000000 | $5.86\times10^{-1}$ |
| 1 | 1.500000000000000 | $8.58\times10^{-2}$ |
| 2 | 1.416666666666667 | $2.45\times10^{-3}$ |
| 3 | 1.414215686274510 | $2.12\times10^{-6}$ |
| 4 | 1.414213562374690 | $1.59\times10^{-12}$ |

The error is roughly **squared** at each step ($10^{-1}\to10^{-3}\to10^{-6}\to10^{-12}$): the number of correct digits doubles. This is *quadratic convergence*.



**Conditions for local convergence.** $F'(x^{\ast})\neq0$ (otherwise we divide by something small), $F''$ bounded near $x^{\ast}$, and $x_0$ close enough to $x^{\ast}$.

![Newton in 1D](figures/fig01_newton_root_1d.png)

**What to look at.** Left: each red segment is a tangent line; its zero is the next iterate. Middle: for $x^3-2x+2$ started at $0$, the tangent at $0$ sends us to $1$, and the tangent at $1$ sends us back to $0$ — a **cycle**. Right: for $\arctan x$ started at $1.5$, the tangent is so flat that we overshoot further each time — **divergence**.

**Limitations to remember:** poor initial point, $F'\approx0$ (huge step), cycling, divergence. (In the notebook, 🔧 try `x0=0.5` for $x^3-2x+2$: it converges, but only after wandering to $-2.1$ first.)

> **Forward pointer.** If $F=f'$ then $p=-f'/f''$. Curvature $f''$ sets the step length: flat means a long step, steep means a short one. Gradient descent with a fixed $\alpha$ has no such information.

<details><summary><b>Check yourself</b></summary>

1. *Why does Newton for $F(x)=x^3$ converge only linearly?* Because $F'(x^{\ast})=0$ at the root, so the hypothesis of the quadratic-convergence argument fails ($x_{k+1}=\tfrac23x_k$).
2. *Why can Newton cycle?* The tangent line is only a local model; far from the root it can point to a place whose own tangent points back.
</details>

## 3. Systems of equations

### 3.1. From a scalar equation to a system of equations

So far, we have considered Newton's method for solving a scalar nonlinear equation:

$$
F(x)=0,\qquad F:\mathbb{R}\rightarrow\mathbb{R}.
$$

At each iteration, we approximate the nonlinear function by its tangent line and find where this linear approximation crosses zero.

The Newton iteration is:

$$
x_{k+1}=x_k-\frac{F(x_k)}{F'(x_k)}.
$$

Now, suppose that we want to solve several nonlinear equations simultaneously. We have a system:

$$
F(x)=0,\qquad F:\mathbb{R}^n\rightarrow\mathbb{R}^n,
$$

where

$$
x=
\begin{pmatrix}
x_1\\\\
x_2\\\\
\vdots\\\\
x_n
\end{pmatrix},
\qquad
F(x)=
\begin{pmatrix}
F_1(x)\\\\
F_2(x)\\\\
\vdots\\\\
F_n(x)
\end{pmatrix}.
$$

We are looking for a point $x^{\ast}$ at which **all the equations are satisfied simultaneously**:

$$
F_1(x^{\ast})=F_2(x^{\ast})=\cdots=F_n(x^{\ast})=0.
$$

The principle of Newton's method remains exactly the same:

**Approximate the nonlinear function locally by a linear function, then solve the linearized problem.**

The difference is that we now work with vectors and matrices instead of scalars.

### 3.2. The Jacobian: the multidimensional derivative

For a scalar function, the derivative $F'(x)$ tells us how the function changes when we move along the input axis.

For a vector-valued function, we need to describe how *each output component* changes with respect to *each input variable*.

This information is collected in the **Jacobian matrix**:

$$
J(x)=
\begin{pmatrix}
\frac{\partial F_1}{\partial x_1}
&
\frac{\partial F_1}{\partial x_2}
&
\cdots
&
\frac{\partial F_1}{\partial x_n}
\\\\
\frac{\partial F_2}{\partial x_1}
&
\frac{\partial F_2}{\partial x_2}
&
\cdots
&
\frac{\partial F_2}{\partial x_n}
\\\\
\vdots & \vdots & \ddots & \vdots\\\\
\frac{\partial F_n}{\partial x_1}
&
\frac{\partial F_n}{\partial x_2}
&
\cdots
&
\frac{\partial F_n}{\partial x_n}
\end{pmatrix}.
$$

The Jacobian is the matrix representation of the derivative of $F$.

Its geometric meaning is important: **the Jacobian describes the best local linear approximation of how the entire vector $F(x)$ changes when we move away from $x$.**

For a small displacement vector $p$, we have the first-order Taylor approximation:

$$
F(x+p)\approx F(x)+J(x)p.
$$

Notice the correspondence with the scalar case:

| Scalar Newton | Multidimensional Newton |
|---|---|
| $F'(x)$ | $J(x)$ |
| Scalar displacement $p$ | Vector displacement $p$ |
| $F(x+p)\approx F(x)+F'(x)p$ | $F(x+p)\approx F(x)+J(x)p$ |

### 3.3. Deriving the Newton iteration

We want to find a displacement $p_k$ that takes us from the current point $x_k$ toward a solution.

At the next point, we want:

$$
F(x_k+p_k)=0.
$$

However, solving this nonlinear equation directly is the original problem. Instead, we replace it with its local linear approximation:

$$
F(x_k+p_k)\approx F(x_k)+J(x_k)p_k.
$$

We now impose the condition that this approximation should be zero:

$$
F(x_k)+J(x_k)p_k=0.
$$

Rearranging gives:

$$
\boxed{J(x_k)p_k=-F(x_k)}
$$

This is the **Newton linear system**.

Once we have solved it, we update our current point:

$$
\boxed{x_{k+1}=x_k+p_k}
$$

Therefore, each Newton iteration consists of two operations:

1. Solve the linear system $J(x_k)p_k=-F(x_k)$ to find the correction vector.
2. Update the current point using $x_{k+1}=x_k+p_k$.

**A practical implementation does not explicitly calculate $J(x_k)^{-1}$.** It solves the linear system directly.
 

### 3.4. Geometric interpretation in two dimensions

Consider a system with two equations and two unknowns:

$$
F(x,y)=
\begin{pmatrix}
F_1(x,y)\\\\
F_2(x,y)
\end{pmatrix} =
\begin{pmatrix}
0\\\\
0
\end{pmatrix}.
$$

Each equation defines a curve in the $(x,y)$ plane:

- $F_1(x,y)=0$ defines the first curve (level set for all $(x, y)$ making $F_1(x,y)=0$).
- $F_2(x,y)=0$ defines the second curve (level set for all $(x, y)$ making $F_2(x,y)=0$) .

A solution of the system is an **intersection point of these two curves**.

At the current point $(x_k,y_k)$, Newton's method constructs a local linear approximation of both equations. It then finds the point where these two linear approximations are simultaneously zero.

That intersection determines the next Newton iterate.

The process is repeated until the two equations are approximately satisfied.

In other words:

- The original problem is to find the intersection of two nonlinear curves.
- Newton's method replaces the curves locally by their tangent-line approximations.
- The intersection of these local approximations gives the next iterate.

This is the geometric meaning of solving the Newton linear system.

### 3.5. Numerical example: intersection of a circle and a hyperbola

Consider the following system:

$$
\begin{cases}
x^2+y^2-4=0\\\\
xy-1=0
\end{cases}
$$

The first equation represents a circle centered at the origin with radius $2$:

$$
x^2+y^2=4.
$$

The second equation represents a hyperbola:

$$
xy=1.
$$

We want to find their intersection points.

Define:

$$
F(x,y)=
\begin{pmatrix}
x^2+y^2-4\\\\
xy-1
\end{pmatrix}.
$$

#### Step 1: Calculate the Jacobian

The Jacobian is:

$$
J(x,y)=
\begin{pmatrix}
\frac{\partial F_1}{\partial x} &
\frac{\partial F_1}{\partial y}\\\\
\frac{\partial F_2}{\partial x} &
\frac{\partial F_2}{\partial y}
\end{pmatrix}.
$$

Calculating the partial derivatives gives:

$$
\boxed{
J(x,y)=
\begin{pmatrix}
2x & 2y\\\\
y & x
\end{pmatrix}
}
$$

#### Step 2: Write the Newton system

At iteration $k$, let the current point be:

$$
(x_k,y_k).
$$

The Newton correction is obtained by solving:

$$
\begin{pmatrix}
2x_k & 2y_k\\\\
y_k & x_k
\end{pmatrix}
\begin{pmatrix}
p_1\\\\
p_2
\end{pmatrix}=
-\begin{pmatrix}
x_k^2+y_k^2-4\\\\
x_ky_k-1
\end{pmatrix}.
$$

After solving this system, we update:

$$
\begin{cases}
x_{k+1}=x_k+p_1\\\\
y_{k+1}=y_k+p_2
\end{cases}
$$

#### Step 3: Iterations

We start from:

$$
(x_0,y_0)=(2,0.8).
$$

First, evaluate the function:

$$
F(2,0.8)=
\begin{pmatrix}
2^2+0.8^2-4\\\\
2(0.8)-1
\end{pmatrix} =
\begin{pmatrix}
0.64\\\\
0.60
\end{pmatrix}.
$$

Next, evaluate the Jacobian:

$$
J(2,0.8)=
\begin{pmatrix}
4 & 1.6\\\\
0.8 & 2
\end{pmatrix}.
$$

The Newton system is:

$$
\begin{pmatrix}
4 & 1.6\\\\
0.8 & 2
\end{pmatrix}
\begin{pmatrix}
p_1\\\\
p_2
\end{pmatrix} =
\begin{pmatrix}
-0.64\\\\
-0.60
\end{pmatrix}.
$$

Solving this system gives:

$$
p=
\begin{pmatrix}
-0.047619\\\\
-0.280952
\end{pmatrix}.
$$

Therefore:

$$
\begin{aligned}
x_1&=2-0.047619=1.952381,\\\\
y_1&=0.8-0.280952=0.519048.
\end{aligned}
$$

Thus:

$$
\boxed{(x_1,y_1)\approx(1.952381,0.519048)}
$$

Notice that the correction is a vector: it changes both coordinates simultaneously.

**Continue the iterations**

Repeating the same procedure gives:

| Iteration $k$ | Current point $(x_k,y_k)$ | Residual norm $\|F(x_k)\|_2$ |
|---:|---:|---:|
| 0 | $(2.000000,\;0.800000)$ | $8.77\times10^{-1}$ |
| 1 | $(1.952381,\;0.519048)$ | $8.23\times10^{-2}$ |
| 2 | $(1.931964,\;0.517623)$ | $4.20\times10^{-4}$ |
| 3 | $(1.931852,\;0.517638)$ | $1.30\times10^{-8}$ |

We can see that the residual decreases rapidly. After only three Newton updates, we are already extremely close to a solution.

The approximate solution is:

$$
\boxed{(x^{\ast},y^{\ast})\approx(1.931852,\;0.517638)}
$$

For this simple example, the exact positive solution can also be obtained algebraically:

$$
x^2+y^2=4,\qquad xy=1.
$$

Adding and subtracting the equations after using $(x+y)^2$ and $(x-y)^2$ gives:

$$
(x+y)^2=6,\qquad (x-y)^2=2.
$$

Hence, in the first quadrant:

$$
x^{\ast}=\frac{\sqrt{6}+\sqrt{2}}{2}\approx 1.93185165,
\qquad
y^{\ast}=\frac{\sqrt{6}-\sqrt{2}}{2}\approx 0.51763805.
$$


![Newton system](figures/fig02_bis_newton_system.png)
![Newton system](figures/fig02_newton_system.png)

**What to look at.** Blue is the curve $F_1=0$, green is $F_2=0$. The dashed lines are their **tangent lines at $x_0$**. The next iterate $x_1$ is exactly where the two tangent lines cross. Each Newton step replaces two curves by two lines and intersects them.

> **Forward pointer for §7.** When $F=\nabla f$, the curves are $\partial_1f=0$ and $\partial_2f=0$. They intersect at **every** stationary point: minima, maxima and saddles alike. Root finding cannot tell them apart.

<details><summary><b>Check yourself</b></summary>

*What does $J(x_k)p=-F(x_k)$ say in words?* "Find the displacement whose linear effect, $Jp$, cancels the current residual $F(x_k)$."
</details>

---
# Part II — Newton's method for optimization

## 4. Optimization as root finding

At a local minimizer of a differentiable function $f$, the first-order necessary condition is:

$$
\nabla f(x^{\ast})=0.
$$

Points satisfying this condition are called **stationary points**. It is a necessary condition for a minimizer, not a definition of one.

We can therefore transform optimization into a root-finding problem by defining:

$$
F(x)=\nabla f(x).
$$

The Jacobian of this new function is:

$$
J_F(x)=\nabla^2f(x)=H(x).
$$

The **Hessian is the Jacobian of the gradient**.

Applying Newton's root-finding method gives:

$$
\boxed{
H(x_k)p_k=-\nabla f(x_k),
\qquad
x_{k+1}=x_k+p_k.
}
$$

**Important property.** The Hessian is symmetric (assuming $f$ is twice continuously differentiable). A general Jacobian need not be symmetric. This symmetry allows us to interpret Newton's step through a scalar quadratic model, as we will see in the next section.

### 4.1. Gradient descent as a simplified Newton-like method

Recall the gradient descent update:

$$
x_{k+1}=x_k-\alpha\nabla f(x_k).
$$

We can rewrite it as:

$$
x_{k+1}
=
x_k-
\left(\frac{1}{\alpha}I\right)^{-1}
\nabla f(x_k).
$$

Compare this with Newton's update:

$$
x_{k+1}=x_k-H_k^{-1}\nabla f(x_k).
$$

Gradient descent can be interpreted as replacing the Hessian by a scalar multiple of the identity:

$$
H_k\approx\frac{1}{\alpha}I.
$$

This approximation treats all directions as having the same curvature.

**The key difference:**

- Gradient descent uses one scalar step size for every direction.
- Newton uses the Hessian to account for the different curvatures of different directions.

Gradient descent therefore discards the directional curvature information contained in the Hessian. This difference will explain the zigzagging behavior of gradient descent.

---

## 5. Newton's method from the second-order model

### 5.1 The local quadratic approximation

The Hessian is not simply a matrix that appears in Newton's formula. It describes how the function curves around the current point.

To understand its role, consider the second-order Taylor approximation of $f$ around $x_k$:

$$
\boxed{
m_k(p)=
f(x_k)+g_k^Tp+\frac12p^TH_kp
}
$$

where:

- $g_k=\nabla f(x_k)$ is the gradient.
- $H_k=\nabla^2f(x_k)$ is the Hessian.
- $p$ is a displacement from the current point.

The three terms have different meanings:

| Term | Meaning |
|---|---|
| $f(x_k)$ | Current function value |
| $g_k^Tp$ | First-order change: slope |
| $\frac12p^TH_kp$ | Second-order change: curvature |

The model combines the local slope and curvature to predict how the function changes when we move from $x_k$ by $p$.

### 5.2 Finding the minimum of the quadratic model

Newton's idea is to minimize this local quadratic model rather than directly minimizing the original nonlinear function.

Differentiate with respect to $p$:

$$
\nabla_p m_k(p)=g_k+H_kp.
$$

Setting the gradient to zero gives:

$$
g_k+H_kp_k=0.
$$

Therefore:

$$
\boxed{H_kp_k=-g_k.}
$$

This is exactly the Newton equation obtained from the root-finding interpretation.

**Important distinction.** Setting the gradient to zero finds a stationary point of the quadratic model. It is a minimum only if $H_k\succ0$.

If the Hessian is indefinite, the stationary point may be a saddle. If it is negative definite, it is a maximum.

![Second-order Taylor models: upward and downward parabolas](figures/fig04_model_parabola.png)

**What to look at.**

- Left: for $f=\sqrt{1+x^2}$ at $x_k=1$, $f''>0$. The quadratic model opens upward, and its stationary point is a minimum.
- Right: for $f=x^4/4-x^2/2$ at $x_k=0.3$, we have $f''(0.3)=-0.73<0$. The quadratic model opens downward, and its stationary point is a maximum. Newton moves to approximately $-0.074$, toward the local maximum of $f$ at $0$, away from the minimizers $x=\pm1$.


## 6. Why does Newton correct the gradient direction?

**Central question: Why can the gradient point almost perpendicular to the direction toward the minimizer?**

We will use a quadratic function to understand the answer.

### 6.1 The gradient is a curvature-weighted displacement

Consider:

$$
f(x)=\frac12(x-x^{\ast})^TA(x-x^{\ast}),
$$

where $A$ is symmetric positive definite.

We know that:

$$
\nabla f(x)=A(x-x^{\ast}).
$$

Let:

$$
e=x-x^{\ast}.
$$

Then:

$$
\boxed{g=Ae.}
$$

This equation is the key to understanding the difference between gradient descent and Newton's method.

The vector $e$ describes our actual displacement from the minimizer. But the gradient is not simply this displacement: it is the displacement after being transformed by the Hessian.

In other words:

$$
\underbrace{x-x^{\ast}}_{\text{actual displacement}}
\quad\xrightarrow{\ A\ }\quad
\underbrace{\nabla f(x)}_{\text{gradient}}.
$$

The Hessian changes the relative contributions of different directions according to their curvature.

**Intuition.** The gradient tells us how steep the function is, but its direction is also influenced by how rapidly the function curves in different directions.

This is why the negative gradient does not necessarily point directly toward the minimizer.

### 6.2 A numerical example: the gradient can be misleading

At the point:

$$
x_0=(0.6,-0.4),
$$

we have:

$$
g_0=Ax_0=(10.5,9.5).
$$

The direction toward the minimizer $x^{\ast}=0$ is:

$$
d^{\ast}=x^{\ast}-x_0=(-0.6,0.4).
$$

Gradient descent chooses the negative gradient direction:

$$
d_{GD}=-g_0=(-10.5,-9.5).
$$

The angle between these two directions is:

$$
\cos\theta=
\frac{d_{GD}^Td^{\ast}}
{\|d_{GD}\|\|d^{\ast}\|}.
$$

Substituting:

$$
\cos\theta=
\frac{(-10.5)(-0.6)+(-9.5)(0.4)}
{\sqrt{10.5^2+9.5^2}\sqrt{0.6^2+0.4^2}}.
$$

Therefore:

$$
\boxed{\theta\approx75.8^\circ.}
$$

The negative gradient points almost perpendicular to the direction toward the minimizer!

![Gradient descent and Newton directions at the same starting point](figures/fig03_gd_vs_newton_direction.png)

**What to look at.**

- The red arrow (negative gradient) points almost across the valley.
- The green arrow (Newton direction) points directly toward the minimizer.

The steepest descent direction is the direction of maximum instantaneous decrease. It is not necessarily the direction that minimizes the distance to the solution.

### 6.3 Why does curvature distort the gradient?

To understand the mechanism, consider the eigenvectors of the Hessian.

Since $A$ is symmetric positive definite, it has an eigendecomposition:

$$
A=Q\Lambda Q^T,
$$

where:

$$
\Lambda=
\begin{pmatrix}
\lambda_1&0\\\\
0&\lambda_2
\end{pmatrix}.
$$

The eigenvectors $q_1,q_2$ define the principal directions of curvature:

- A large eigenvalue means high curvature.
- A small eigenvalue means low curvature.

The following figure connects these directions to the shape of the quadratic function.

![Principal directions of curvature on elliptical level sets](figures/fig07_principal_curvature.jpg)

**What to look at.** The narrow direction of the ellipse corresponds to high curvature, while the long direction corresponds to low curvature. The eigenvectors identify these two directions.

Express the displacement in these directions:

$$
e=c_1q_1+c_2q_2.
$$

The gradient becomes:

$$
g=Ae=c_1Aq_1+c_2Aq_2
=\lambda_1c_1q_1+\lambda_2c_2q_2.
$$

Compare the two vectors:

| Direction | Displacement component | Gradient component |
|---|---|---|
| $q_1$ | $c_1$ | $\lambda_1c_1$ |
| $q_2$ | $c_2$ | $\lambda_2c_2$ |

Suppose $\lambda_1$ is much larger than $\lambda_2$.

Even if the displacement has comparable components along both directions, the gradient will be dominated by the high-curvature direction.

**The Hessian amplifies the high-curvature components and gives less weight to the low-curvature components.**

Consequently, the gradient can point in a very different direction from the actual displacement.

**Eigenvectors and Eigenvalues**
![alt text](figures/fig09b_eignevalue_eignencector.jpg)

Eigenvectors describe the directions along which the transformation acts by pure scaling.

Eigenvalues describe the scaling factors along those directions.

### 6.4 Newton's method: undoing the curvature distortion

Newton's method computes:

$$
p_N=-A^{-1}g.
$$

Substituting $g=Ae$:

$$
\begin{aligned}
p_N
&=-A^{-1}Ae\\\\
&=-e\\\\
&=x^{\ast}-x.
\end{aligned}
$$

Therefore:

$$
\boxed{p_N=x^{\ast}-x.}
$$

Newton recovers the actual direction toward the minimizer.

In the eigenvector coordinates:

$$
\begin{aligned}
A^{-1}g
&=
\frac{\lambda_1c_1}{\lambda_1}q_1
+
\frac{\lambda_2c_2}{\lambda_2}q_2\\\\
&=c_1q_1+c_2q_2\\\\
&=e.
\end{aligned}
$$

The inverse Hessian removes the unequal curvature weighting introduced by the Hessian.

**Important distinction:** $A^{-1}$ does not simply rotate the gradient. It rescales its components along the principal curvature directions. This rescaling changes the overall direction of the vector.

![Curvature correction: displacement, Hessian transformation, and inverse Hessian](figures/fig08_curvature_correction.png)

**What to look at.** The displacement is transformed by $A$ into the gradient. The high-curvature component becomes relatively larger. Applying $A^{-1}$ reverses this unequal scaling and recovers the original displacement.

For our numerical example:

$$
p_N=-A^{-1}g_0=(-0.6,0.4).
$$

Newton points exactly toward the minimizer.

**The central interpretation:**

$$
\boxed{
\text{Displacement}
\xrightarrow{\ H\ }
\text{Gradient}
\xrightarrow{\ H^{-1}\ }
\text{Displacement}
}
$$

The gradient is a curvature-weighted displacement. Newton uses the inverse Hessian to correct that weighting.

### 6.5 Why does gradient descent zigzag?

Now we can understand the behavior of gradient descent on an elongated quadratic valley.

Consider again:

$$
f(x)=\frac12x^TAx,
$$

with minimizer $x^{\ast}=0$.

A gradient descent step gives:

$$
x_{k+1}=x_k-\alpha Ax_k.
$$

Therefore:

$$
\boxed{x_{k+1}=(I-\alpha A)x_k.}
$$

In the eigenvector coordinates, each component evolves independently:

$$
\boxed{
c_i^{(k+1)} =
(1-\alpha\lambda_i)c_i^{(k)}.
}
$$

Each direction has its own contraction factor.

- **Stiff modes (large $\lambda_i$):** The factor can be negative, causing the component to change sign at every iteration. This produces overshooting across the narrow valley.
- **Soft modes (small $\lambda_i$):** The factor is positive and close to one. The component decreases very slowly.

Thus, gradient descent faces two conflicting requirements:

- A small step size is needed to avoid overshooting in high-curvature directions.
- A large step size is needed to make progress in low-curvature directions.

A single scalar step size cannot handle both directions efficiently.



**What to look at.** Gradient descent repeatedly crosses the narrow valley while making slow progress along its long axis. Newton compensates for the different curvatures and, for this quadratic function, reaches the minimizer directly.





## 7. Does Newton find a minimum?

Newton's method finds stationary points. It does not automatically distinguish minima from maxima or saddle points.

At a stationary point $x^{\ast}$, the Hessian provides the second-order classification:

| Hessian at $x^{\ast}$ | Classification |
|---|---|
| $H(x^{\ast})\succ0$ | Strict local minimum |
| $H(x^{\ast})\prec0$ | Strict local maximum |
| $H(x^{\ast})$ indefinite | Saddle point |
| $H(x^{\ast})\succeq0$ but singular | Inconclusive |

Newton jumps to the stationary point of the local quadratic model, whatever its type.

![Newton steps toward minimum, maximum, and saddle stationary points](figures/fig06_stationary_points.png)

**What to look at.** From the same start $(1,0.6)$, one Newton step lands exactly on the stationary point in all three cases: the minimum of $x^2+y^2$, the maximum of $-x^2-y^2$, and the saddle of $x^2-y^2$. The titles show $g^Tp$: negative means descent, positive means ascent.

### 7.1 Descent property

The directional derivative along the Newton step is:

$$
g_k^Tp_k=-g_k^TH_k^{-1}g_k.
$$

- If $H_k\succ0$, then $H_k^{-1}\succ0$ and $g_k^Tp_k<0$: **Newton is a descent direction**.
- Otherwise, the sign is not controlled and the step can point uphill.

**Example.** For $f=x^2-y^2$ at $(1,2)$:

$$
g=(2,-4),\qquad H=\mathrm{diag}(2,-2).
$$

The Newton step is:

$$
p=(-1,-2).
$$

Therefore:

$$
g^Tp=(-2)+8=+6>0.
$$

The Newton step is an **ascent** direction, so no line search along it can succeed.

This is not an independent failure. It is the same loss of positive definiteness seen through the sign of $g^Tp$.

### 7.2 Singular and near-singular Hessians

If $H_k$ is singular, the system:

$$
H_kp_k=-g_k
$$

may have no solution or infinitely many solutions.

If $\lambda_{\min}(H_k)>0$ is very small, then the inverse Hessian can amplify the corresponding gradient component substantially. The resulting Newton step may be enormous.

This is another reason why an undamped Newton step can be unreliable far from a minimizer.
