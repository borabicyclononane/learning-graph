---
id: kkt-conditions
title: KKT conditions: from the normal-cone condition to multipliers, solved by active-set cases
areas: [6.7220]
prereqs: [tangent-normal-cone-optimality, constraint-qualifications, convex-separation-farkas, convex-function-characterizations]
confusable: [lagrangian-derivation, tangent-normal-cone-optimality, lagrangian-duality]
shares_idea: [lagrangian-derivation, lagrangian-duality, adjoint-method, interior-point-barrier, augmented-lagrangian-admm, mirror-descent-bregman, edge-of-stability-central-flows]
sources: [sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p1, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p3, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p5, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p6, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p7, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p8, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p5, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p6, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p7, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p4, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p7, sources/6.7220/rec04.pdf#p2, sources/6.7220/rec04-sol.pdf#p2, sources/6.7220/rec04-sol.pdf#p3, sources/6.7220/rec04-sol.pdf#p4, sources/6.7220/rec04-sol.pdf#p5, sources/6.7220/rec04-sol.pdf#p6, sources/6.7220/pset2.pdf#p3, sources/6.7220/pset2.pdf#p4, sources/6.7220/pset2-sol.pdf#p4, sources/6.7220/pset2-sol.pdf#p10, sources/6.7220/pset2-sol.pdf#p11, sources/6.7220/pset2-sol.pdf#p12, sources/6.7220/pset2-sol.pdf#p13, sources/6.7220/pset3-sol.pdf#p1, sources/6.7220/pset3-sol.pdf#p2, sources/6.7220/midterm-2026-sol.pdf#p2, sources/6.7220/midterm-2026-sol.pdf#p3, sources/6.7220/midterm-statistics.pdf#p1, sources/6.7220/lec12-midterm-review.pdf#p21, sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p2, sources/6.7220/lec20-mirror-descent.pdf#p4, sources/6.7220/lec20-mirror-descent.pdf#p7, sources/C6.4/farrell-notes.pdf#p134, sources/C6.4/farrell-notes.pdf#p135, sources/C6.4/farrell-notes.pdf#p136, https://arxiv.org/pdf/2410.24206]
---

## Statement

The move: to characterize or solve a smooth constrained problem, **write the KKT system and solve it by case analysis on which inequalities are active**. Use **necessity** (needs a constraint qualification) to rule candidates out; use **sufficiency** (convex $f,g_i$, affine $h_j$; no CQ) to certify a global minimum.

Problem: $\min f(x)$ s.t. $g_i(x)\le0$ ($i\in[m]$), $h_j(x)=0$ ($j\in[p]$). Lagrangian $L(x,\lambda,\mu)=f(x)+\sum_i\lambda_ig_i(x)+\sum_j\mu_jh_j(x)$. KKT conditions at $(x^*,\lambda^*,\mu^*)$ (lec06 Thm 4.1 (15)-(18); equality version pset2 P3.2):
$$\boxed{\nabla f(x^*)+\sum_i\lambda_i^*\nabla g_i(x^*)+\sum_j\mu_j^*\nabla h_j(x^*)=0,\quad\lambda^*\ge0,\ \mu^*\ \text{free},\quad\lambda_i^*g_i(x^*)=0,\quad g(x^*)\le0,\ h(x^*)=0}$$
(stationarity; dual feasibility; complementary slackness; primal feasibility).

- **Necessity** (lec06 Thm 4.1): if $x^*$ is a local min, $f,g_i$ are differentiable, and $T_\Omega(x^*)=F_\Omega(x^*)$ (e.g. LICQ, MFCQ, linear constraints, or Slater for convex $g_i$), then multipliers exist.
- **Sufficiency** (lec06 Thm 4.8): if $f,g_i$ are convex and differentiable (and $h_j$ affine) and $(x^*,\lambda^*,\mu^*)$ satisfies KKT, then $x^*$ is a global min. No CQ is used.

Read it as: $-\nabla f(x^*)$ must be a nonnegative combination of the gradients of the constraints that are pushing back (the active ones), plus any combination of equality gradients. An inactive constraint pushes with force zero.

## Why it works

**Necessity, in three steps** (lec06 (19)-(21)):
1. Geometric condition: $x^*$ local min ⇒ $-\nabla f(x^*)\in N_\Omega(x^*)=[T_\Omega(x^*)]^\circ$ ([[tangent-normal-cone-optimality]]).
2. CQ: $T_\Omega(x^*)=F_\Omega(x^*)$, so $-\nabla f(x^*)\in[F_\Omega(x^*)]^\circ$ ([[constraint-qualifications]]).
3. Polar cone formula: $[F_\Omega(x^*)]^\circ=\mathrm{cone}\{\nabla g_i(x^*):i\in I(x^*)\}+\mathrm{span}\{\nabla h_j(x^*)\}$ (lec06 Cor 2.3; equalities via generalized Farkas, pset2 P3.1) ([[convex-separation-farkas]]). So $-\nabla f(x^*)=\sum_{i\in I(x^*)}\lambda_i\nabla g_i(x^*)+\sum_j\mu_j\nabla h_j(x^*)$ with $\lambda_i\ge0$. Extend by $\lambda_i=0$ for inactive $i$; that convention *is* complementary slackness.

Step 2 is what is "lost in translation": the geometric condition always holds, KKT only under a CQ (lec06 p5).

**Sufficiency** (lec06 (24)-(27)). Since $\lambda^*\ge0$, $L(\cdot,\lambda^*)$ is convex; stationarity says $\nabla_xL(x^*,\lambda^*)=0$, so $x^*$ is a global minimizer of $L(\cdot,\lambda^*)$ over $\mathbb R^n$. For any feasible $x$:
$$f(x)\ \ge\ f(x)+\sum_i\lambda_i^*g_i(x)\ =\ L(x,\lambda^*)\ \ge\ L(x^*,\lambda^*)\ =\ f(x^*)+\sum_i\lambda_i^*g_i(x^*)\ =\ f(x^*).$$
The first inequality uses $\lambda^*\ge0$, $g(x)\le0$; the last equality is complementary slackness. Nothing used $T=F$, which answers lec06 Remark 4.9 ("why does sufficiency need no CQ?").

**Relation to duality** (lec07 §2, lec08 §2). For convex problems with a KKT pair, the same sandwich shows $\lambda^*$ is dual optimal and $p^*=d^*$; conversely strong duality with both optima attained implies KKT, with no convexity (lec07 Thm 2.4). In saddle-point form: stationarity is "$x^*$ minimizes $L(\cdot,\lambda^*)$" and complementary slackness is "$\lambda^*$ maximizes $L(x^*,\cdot)$ over $\lambda\ge0$" (lec08 p4) ([[lagrangian-duality]]).

## Variants and scaling up

- **Solving by active-set cases.** Each subset $A\subseteq[m]$ of guessed-active constraints gives equations ($g_i=0$ for $i\in A$, $\lambda_i=0$ otherwise, stationarity). Keep solutions with $\lambda_A\ge0$ and $g_{A^c}\le0$. For convex problems the first valid case is the answer.
- **Multipliers need not be unique** when LICQ fails: pset2 P1.5 has $\lambda_2-\lambda_1=2$, a whole ray of multipliers.
- **Equality multipliers are free; inequality multipliers have a sign.** For $\min f$ s.t. $g\le0$ with $+\lambda g$ in $L$: $\lambda\ge0$. A max problem, a $\ge$ constraint, or $-\lambda g$ in $L$ flips it (lec06 Ex 4.11 switches the sign of $\lambda$ for LP).
- **Nonconvex cautions.** Under a CQ, KKT is only necessary: a KKT point can be a local max or a saddle ($x=0$ for $(x^2-1)^2$ on $[-5,5]$), and KKT can hold at the global min while the Lagrangian dual is useless ($\min-x^2$ on $[0,1]$: $\lambda_1^*=2$, $d^*=-\infty$).
- **Multiplier = price.** $\lambda^*$ is (minus) a subgradient of the optimal value with respect to the constraint level, $-\lambda^*\in\partial\phi(0)$ (lec10 Thm 3.4): relaxing $g_i\le0$ to $g_i\le\delta$ improves the optimum by about $\lambda_i^*\delta$ ([[value-function-perturbation]]).
- **Nonsmooth / set constraints.** With $\partial\delta_C=N_C$ (lec18 Ex 1.6), the condition becomes $0\in\partial f(x^*)+N_C(x^*)$, a variational inequality. Constrained mirror descent's step condition is of this form (lec20 (10), §7.2; [[mirror-descent-bregman]]).
- **Infinite dimensions (C6.4, cross-course).** The obstacle problem $\min J(v)$ over $K=\{v\ge\psi\}$: optimality is the VI $J'(u;v-u)\ge0\ \forall v\in K$ (Farrell Thm A.3.1), its strong form has $(-\nabla^2u-f)(u-\psi)=0$ (A.3.19), and with $\lambda$ the unknown contact force (a Lagrange multiplier) the system is $u-\psi\ge0$, $\lambda\ge0$, $\lambda(u-\psi)=0$ (A.3.20): complementarity as in KKT, solved there by semismooth Newton on $\sqrt{a^2+b^2}-a-b=0$.
- **Algorithms.** Interior-point methods follow the central path, a perturbed complementary slackness $\lambda_ig_i=-t$ ([[interior-point-barrier]]); augmented-Lagrangian/ADMM multiplier updates drive the KKT residual to zero ([[augmented-lagrangian-admm]]). The adjoint equation of a PDE-constrained problem is stationarity of the Lagrangian in the state variable, with a free multiplier for the state equation ([[adjoint-method]]).
- **Edge of stability (from paper: arXiv 2410.24206 §3, as summarized in the U08 proposal; not re-read here).** The central flow keeps the sharpness at $S(w)\le2/\eta$ with a multiplier $\frac12\sigma^2\ge0$ and complementarity $\sigma^2(S-2/\eta)=0$, a KKT-like structure ([[edge-of-stability-central-flows]]).
- **Contrast with [[lagrangian-derivation]] (6.7810).** There the multipliers are on equalities, their sign is immaterial, and dropping $q\ge0$ is justified because an interior solution makes those constraints inactive, so complementary slackness gives them zero multipliers. Here inequality multipliers carry a sign and complementary slackness is a condition to impose.

## Recognition

- "Find the minimizer of a smooth function subject to a few inequalities": KKT plus active-set cases.
- "Is this point optimal?" for a convex problem: exhibit multipliers (sufficiency, no CQ). "Can this point be optimal?": show no multipliers exist and cite a CQ (necessity).
- A multiplier that turns out to be a known parameter (regularization weight, price, force, pressure): the constrained and penalized problems are linked through KKT.
- A closed-form projection or a constrained least-squares fix: stationarity gives the correction direction, the active constraint fixes its size.

## Applications

- **Ball-constrained linear objective** (lec06 Ex 4.10): $\min c^\top x$ s.t. $\frac12\|x\|^2\le\frac12$; Slater holds and the minimizer exists by compactness, so KKT holds: $c+\lambda^*x^*=0$; $c\ne0$ forces $\lambda^*\ne0$, so the constraint is active, $\lambda^*=\|c\|$, $x^*=-c/\|c\|$ (sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p7). [rec] rec04 Ex 1.7 (official solution) adds uniqueness and the dual $L_D(\lambda)=-\frac\lambda2-\frac{\|c\|^2}{2\lambda}$, $\lambda^*=\|c\|$, $d^*=-\|c\|=p^*$ (sources/6.7220/rec04-sol.pdf#p2, sources/6.7220/rec04-sol.pdf#p3).
- **LP optimality and duality from KKT** (lec06 Ex 4.11): $c+A^\top\lambda=0$, $\lambda\ge0$, CS; flipping the sign of $\lambda$ gives weak and strong LP duality (sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p7, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p8).
- **[exam] midterm P2.1-2.3** (30 pt, official solution): $\min(x-2)^2+(y-2)^2$ s.t. $x+y\le1$. KKT: $2(x-2)+\lambda=0$, $2(y-2)+\lambda=0$, $\lambda(x+y-1)=0$. $(\frac12,\frac12,3)$ satisfies KKT, so it is optimal (sufficiency). $(0,0)$ is excluded by necessity: the single linear constraint gives Abadie; CS forces $\lambda=0$, and then stationarity fails. Item 2.3 was the class's weakest (mean 69%) (sources/6.7220/midterm-2026-sol.pdf#p2, sources/6.7220/midterm-2026-sol.pdf#p3, sources/6.7220/midterm-statistics.pdf#p1).
- **[pset] pset2 P4, fair least squares** (25 pt, official solution): with $c^\top w=0$, $w_{\rm Fair}=w_{\rm OLS}-\frac{c^\top w_{\rm OLS}}{c^\top(X^\top X)^{-1}c}(X^\top X)^{-1}c$ and $\mathrm{sign}(\mu)=\mathrm{sign}(c^\top w_{\rm OLS})$; with tolerance $|c^\top w|\le\delta$, active-set cases: $w^*=w_{\rm OLS}$ if $|c^\top w_{\rm OLS}|\le\delta$, else $w^*=w_{\rm OLS}-\frac{c^\top w_{\rm OLS}\mp\delta}{D}(X^\top X)^{-1}c$, $D=c^\top(X^\top X)^{-1}c$ (sources/6.7220/pset2-sol.pdf#p11, sources/6.7220/pset2-sol.pdf#p12, sources/6.7220/pset2-sol.pdf#p13).
- **[pset] pset3 P1.5, constrained ridge** $\min\|Xw-y\|^2$ s.t. $\|w\|^2\le t$ (official solution): stationarity $(X^\top X+\lambda^*I)w^*=X^\top y$; $\lambda^*=0$ iff $\|w_{\rm OLS}\|^2\le t$; otherwise the constraint is active and the multiplier is the ridge regularization parameter (sources/6.7220/pset3-sol.pdf#p1, sources/6.7220/pset3-sol.pdf#p2).
- **[pset] pset2 P3.2, KKT with equalities** (official solution): via generalized Farkas, the $\mu_j$ are free (sources/6.7220/pset2-sol.pdf#p10). **pset2 P1.5**: at a point where LICQ and MFCQ fail but Abadie holds, KKT holds with every $\lambda\ge0$ satisfying $\lambda_2-\lambda_1=2$ (sources/6.7220/pset2-sol.pdf#p4).
- **[rec] Nonconvex cautions** (rec04 Ex 2.3, 3.1, official solution): $x=0$ is a KKT point of $(x^2-1)^2$ on $[-5,5]$ but $f(0)=1>0=f(1)$; KKT at the global min of $-x^2$ on $[0,1]$ with $\lambda_1^*=2$ yet $d^*=-\infty$ (sources/6.7220/rec04-sol.pdf#p4, sources/6.7220/rec04-sol.pdf#p5, sources/6.7220/rec04-sol.pdf#p6; lec07 Ex 2.5, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p7).
- **Slater ⇒ KKT necessary for convex problems** (lec06 Prop 4.6, Thm 4.7, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p6; rec04 Prop 1.6, sources/6.7220/rec04.pdf#p2).
- **KKT ⇔ strong duality with attainment** (lec07 Thm 2.1-2.4, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p5, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p6, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p7); KKT as saddle inequalities in coordinates (sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p4); shadow prices (sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p7).
- **Normal cone of an indicator** $\partial\delta_{[0,1]}(0)=(-\infty,0]$ (lec18 Ex 1.6, sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p2); **mirror-descent step optimality** (sources/6.7220/lec20-mirror-descent.pdf#p4, sources/6.7220/lec20-mirror-descent.pdf#p7).
- **Obstacle problem** (C6.4, Farrell App A.3; sources/C6.4/farrell-notes.pdf#p134, sources/C6.4/farrell-notes.pdf#p135, sources/C6.4/farrell-notes.pdf#p136).
- Review slide with the three-line derivation (sources/6.7220/lec12-midterm-review.pdf#p21).

Note (errata): midterm-sol P2.4 eq (10) writes $-x(4-\lambda)$ inside the $y$-minimization (should be $-y(4-\lambda)$). pset3-sol P1.5(c) writes "since $\lambda<0$" where it means $\lambda^*>0$. rec04-sol Ex 3.1(5) eqs (20)-(22) write $\lambda\epsilon$ and $t\le\epsilon$ for $\lambda\epsilon^2$ and $t\le\epsilon^2$.

## Facets

- statement
- derivation
- recognition
- applications
- stationarity
- complementary-slackness
- dual-feasibility-sign
- active-set-case-analysis
- necessity-needs-cq
- sufficiency-needs-no-cq
- kkt-point-not-min-when-nonconvex
- nonunique-multipliers
- free-equality-multipliers
- lp-duality-from-kkt
- sign-conventions-min-vs-max
- lost-in-translation-geometric-vs-kkt
- multiplier-as-price
- kkt-as-saddle-in-coordinates
- normal-cone-form-for-set-constraints

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
