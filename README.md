# Optimization Methods

Lecture notes and exercises for the Optimization course.

The course develops optimization methods progressively from the geometry of derivatives and curvature to first- and second-order iterative optimization algorithms.

## Course Lectures

### Foundations

**[Lecture 01 — Reminder: Derivative, Second Derivative, Gradient, and Hessian](./1-reminder-gradient-hassein.md)**

Review of first- and second-order derivatives in one and several variables, with emphasis on the gradient and Hessian.

**[Lecture 02 — Directions, Directional Curvature and the Hessian: A View for Optimization](./2-Directions-Directional_Curvature-and-Hessian.md)**

Introduces directional derivatives and directional curvature and develops the geometric interpretation of the Hessian.

**[Lecture 03 — Taylor Approximation: From Derivatives to Optimization](./3-taylor-approximation-for-optimization.md)**

Develops first- and second-order Taylor models and connects local approximation to optimization algorithms.

---

### First-Order Optimization

**[Lecture 04 — Gradient Descent, Line Search, and Approximate Line-Search Methods](./4-Gradient-Descent-with-line-search.md)**

Introduces gradient descent as an iterative optimization method, the choice of search direction and step size, and line-search strategies.

**Exercises and practical work**

- [Gradient Descent and Line Search — Exercises](./Exercises/line_search_exercises.md)
- [Gradient Descent and Line Search — TD Notebook](./Notebooks/line_search_exercises.ipynb)
- [Open the notebook in Google Colab](https://colab.research.google.com/drive/1y-pICSl1bYS2rhVwazd0pW2rnlRLj5Vt)

---

### Second-Order Optimization

**[Lecture 05 — Newton Optimization Methods](./5-lecture-newton.md)**

Develops Newton's method from root finding to optimization, introduces the Hessian-based Newton direction, and studies how curvature corrects the gradient direction.

**Exercises**

- [Newton's Method — Exercises](./Exercises/newton_exercises.md)

The exercises cover Newton for nonlinear systems, directional curvature and positive definiteness, gradient descent versus Newton, and conditions under which a Newton step corresponds to minimization.

---

**[Lecture 06 — Globalization of Newton's Method](./6-lecture-newton-globalization.md)**

Studies why the pure Newton step can fail away from a minimizer and introduces strategies that make Newton's method more robust, including damped Newton, line search, and Hessian modification.

**Exercises**
- [Newton Globalization — Exercises](Exercises/newton_generalization_exercies.md)
   
  Damped Newton and Armijo line search, Hessian modification, and robust Newton combining Hessian modification with line search.

---

### Quasi-Newton Optimization

**[Lecture 07 — Quasi-Newton Methods for Optimization](./7-lecture-quasi-newton.md)**

Develops curvature approximation without explicitly computing the Hessian, beginning with the one-dimensional secant idea and extending it to multidimensional secant relations, Broyden updates, and BFGS.

---

### Constrained Optimization and Trust Regions

**[Lecture 08 — Constrained Optimization with Equality Constraints: Lagrange Multipliers](./8-lecture-lagrange-constrained.md)**

**[Lecture 09 — KKT Conditions: Geometry First, Then Numerical Solution](./9-lecture-kkt-conditions.md)**

**[Lecture 10 — Trust-Region Methods for Newton Optimization](./10-lecture-trust-region.md)**

- [Lagrange, KKT and Trust Region — Exercises](./Exercises/lagrangian-kkt-trust-region-exercises.md)
