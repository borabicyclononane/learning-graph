---
id: ccsa-conservative-approximation
title: Conservative convex separable approximations (CCSA/MMA): trust a convex model, solve it through its dual
areas: [18.335, inverse-problems]
prereqs: [lagrangian-duality, kkt-conditions, adjoint-method]
confusable: [line-search-globalization]
shares_idea: [line-search-globalization, lagrangian-duality, broyden-secant]
sources: [sources/18.335/course-pages.txt#lec28, sources/18.335/lec25.pdf#p12, sources/18.335/lec25.pdf#p13, Svanberg SIAM J. Optim. 12 (2002) pp. 1-10 (not local)]
---

## Statement

The move: for an inequality-constrained NLP $\min f_0(x)$ s.t. $f_i(x)\le0$, $i=1..I$ (typical of adjoint-based design and topology optimisation, where each $f_i$ and its gradient cost one forward and one adjoint solve, [[adjoint-method]]), replace the functions at the current feasible point $x^k$ by **convex, separable, conservative** models $g_i$ inside a trust box, solve that easy subproblem through its Lagrange dual, and accept the step only if every model was *conservative* ($g_i\ge f_i$ at the candidate); otherwise make the models more conservative and re-solve (inner iteration), else move on (outer iteration) (course-pages.txt#lec28).

A model of the type used (Svanberg 2002, "linear and separable quadratic approximation"; **the exact form is from memory of Svanberg and unverified**, the paper is not local and the course gives no handout):
$$g_i(x)=f_i(x^k)+\nabla f_i(x^k)^T(x-x^k)+\frac{\rho_i}2\sum_j\frac{(x_j-x_j^k)^2}{\sigma_j^2},\qquad |x_j-x_j^k|\le\sigma_j,\ \rho_i>0 .$$
$$\boxed{g_i(\hat x)\ge f_i(\hat x)\ \ \forall i=0,\dots,I\ \Longrightarrow\ \hat x\ \text{feasible (if } g_i(\hat x)\le0)\ \text{and}\ f_0(\hat x)\le f_0(x^k)}$$

Read it as: never trust an approximation further than you can prove it is pessimistic. Pessimistic (conservative) models keep every iterate feasible, so you can stop at any time with a usable design ("99% of optimal is fine, but feasibility is essential", course-pages.txt#lec28).

Level: vocab / basic idea (target 2). **Builds on:** [[lagrangian-duality]] (the dual of a separable convex problem) and [[line-search-globalization]] (the generic approximate / optimise-in-a-trust-region / accept-or-shrink loop); the new element is making each model an upper bound so that acceptance also certifies feasibility.

## Why it works

**1. The generic trust-region loop** (course-pages.txt#lec28). Locally approximate objective and constraints by simple functions that are easy to optimise, optimise them in a region around $x$ to get a candidate $y$, then take the step if it improves, and/or update the approximation and the region if it did not or if approximation and truth differ greatly. "Global convergence" means convergence to a *local* optimum from any *feasible* start; finding a feasible point from an infeasible start is, in general, as hard as global optimisation, which is why feasible iterates matter.

**2. Conservative models give feasibility and descent** (taught directly; the two inequalities below are the point of the definition). Suppose $x^k$ is feasible and $\hat x$ solves $\min g_0$ s.t. $g_i\le0$ in the box. (i) $\hat x$ is feasible for the true problem: $f_i(\hat x)\le g_i(\hat x)\le0$. (ii) $f_0(\hat x)\le g_0(\hat x)\le g_0(x^k)=f_0(x^k)$, because $x^k$ is itself feasible for the model problem ($g_i(x^k)=f_i(x^k)\le0$) and $\hat x$ minimises $g_0$. So an accepted step is feasible and does not increase the objective: monotone and feasible. If the test $g_i(\hat x)\ge f_i(\hat x)$ fails for some $i$, increase $\rho_i$ (a more curved model is more pessimistic: larger $\rho_i$ raises $g_i$ away from $x^k$) and re-solve; the update rule is Svanberg's (not read here). Convergence to a KKT point ([[kkt-conditions]]) is Svanberg's theorem (cited, not verified).

**3. Convex plus separable makes the dual trivial** (taught directly; derivation). The model problem is convex, so strong duality holds ([[lagrangian-duality]]). The Lagrangian for $\lambda\in\mathbb R^I_{\ge0}$ is $\ell(x,\lambda)=g_0(x)+\sum_i\lambda_ig_i(x)$, which separates over coordinates because each $g_i$ does. Writing $q_j=\partial_jf_0(x^k)+\sum_i\lambda_i\partial_jf_i(x^k)$ and $R(\lambda)=\rho_0+\sum_i\lambda_i\rho_i$, the $j$-th term is the one-variable quadratic $q_j(x_j-x_j^k)+\frac{R}{2\sigma_j^2}(x_j-x_j^k)^2$ on $[x_j^k-\sigma_j,x_j^k+\sigma_j]$, minimised in closed form:
$$x_j(\lambda)=\mathrm{clip}\Big(x_j^k-\frac{\sigma_j^2q_j}{R(\lambda)},\ x_j^k-\sigma_j,\ x_j^k+\sigma_j\Big).$$
The dual function $\lambda\mapsto\min_x\ell(x,\lambda)$ is concave in only $I$ variables (the number of constraints, often small), with $\nabla_\lambda=(g_i(x(\lambda)))_i$ by the envelope argument; maximise it over $\lambda\ge0$, then recover $x(\lambda^*)$. The cost of a subproblem is $O(nI)$ per dual evaluation: negligible next to the expensive forward/adjoint solves, which is why the inner iteration is cheap.

## Variants and scaling up

- **MMA** (Method of Moving Asymptotes, Svanberg 1987) is the ancestor: convex separable models with moving asymptotes; CCSA is its globally convergent refinement (from memory).
- **Other model types**: linear, quadratic, or Hessian-based models in a spherical trust region (strong duality for the trust-region subproblem, Boyd §5.2 footnote) differ in what they approximate and how the region is updated (course-pages.txt#lec28; lec30.pdf#p1-p2 in [[line-search-globalization]]).
- **Derivative-free** relatives (NEWUOA/BOBYQA) use quadratic models solved through a dual QP (course-pages.txt#lec32, [[broyden-secant]]).
- The implementation is small: "the NLopt implementation is only 300 lines of C code" (course-pages.txt#lec28).

## Recognition

- Many (thousands of) design variables, few constraints, gradients by adjoint, and feasibility of every iterate matters: CCSA/MMA (topology optimisation, sources/18.335/lec25.pdf#p12-p13).
- A trust-region method whose model is an upper bound of the true functions: the conservative idea.
- A convex separable subproblem with a few coupling constraints: solve by the dual, coordinatewise primal recovery.

## Applications

- Generic trust-region loop, global convergence, feasibility, CCSA inner/outer structure, feasible iterates, convex plus separable gives a trivial dual, NLopt implementation (sources/18.335/course-pages.txt#lec28).
- Topology optimisation as the motivating application (sources/18.335/lec25.pdf#p12-p13); adjoint gradients of $f_i$ ([[adjoint-method]]).
- Dual of the separable subproblem via Boyd ch. 5; Lagrangians and KKT (course-pages.txt#lec28-#lec29; [[lagrangian-duality]]).
- Not in the 2019 materials: no CCSA handout exists; the assigned reading is Svanberg, "A class of globally convergent optimization methods based on conservative convex separable approximations", SIAM J. Optim. 12 (2002) pp. 1-10 (not local, not read).

Note (errata): the model formula and the $\rho$ update are unverified (Svanberg not read); the feasibility/descent argument (step 2) and the dual solve (step 3) are derived here from the definition and do not depend on Svanberg's details.

## Facets

- statement
- derivation
- recognition
- applications
- trust-region-loop
- conservative-model
- feasibility-preserved
- separable-dual
- inner-outer-rho-update

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
