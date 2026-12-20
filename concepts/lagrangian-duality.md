---
id: lagrangian-duality
title: Lagrangian duality: dual function, weak/strong duality, saddle points
areas: [6.7220]
prereqs: [kkt-conditions, convexity-calculus]
confusable: [kkt-conditions, lagrangian-derivation]
shares_idea: [value-function-perturbation, lagrangian-derivation, bethe-sum-product, moment-matching, augmented-lagrangian-admm, pdhg-preconditioned-ppm, interior-point-barrier, adjoint-method, inf-sup-babuska-brezzi, tikhonov-regularization]
sources: [sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p1, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p2, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p3, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p4, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p5, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p6, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p7, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p1, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p2, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p3, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p4, sources/6.7220/lec12-midterm-review.pdf#p5, sources/6.7220/lec12-midterm-review.pdf#p23, sources/6.7220/lec12-midterm-review.pdf#p24, sources/6.7220/lec12-midterm-review.pdf#p25, sources/6.7220/lec12-midterm-review.pdf#p26, sources/6.7220/rec04-sol.pdf#p2, sources/6.7220/rec04-sol.pdf#p3, sources/6.7220/rec04-sol.pdf#p4, sources/6.7220/rec04-sol.pdf#p5, sources/6.7220/rec04-sol.pdf#p6, sources/6.7220/rec04-sol.pdf#p7, sources/6.7220/rec05.pdf#p2, sources/6.7220/rec05.pdf#p3, sources/6.7220/rec05.pdf#p4, sources/6.7220/rec05.pdf#p5, sources/6.7220/rec05-sol.pdf#p2, sources/6.7220/rec05-sol.pdf#p3, sources/6.7220/rec06-sol.pdf#p2, sources/6.7220/rec07-sol.pdf#p3, sources/6.7220/pset3-sol.pdf#p1, sources/6.7220/pset3-sol.pdf#p2, sources/6.7220/pset3-sol.pdf#p3, sources/6.7220/pset3-sol.pdf#p9, sources/6.7220/pset3-sol.pdf#p10, sources/6.7220/midterm-2026-sol.pdf#p2, sources/6.7220/midterm-2026-sol.pdf#p3, sources/6.7220/midterm-statistics.pdf#p1, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p1, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p2, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p3, sources/6.7220/rec11-sol.pdf#p3, sources/C6.4/farrell-notes.pdf#p119, sources/18.335/course-pages.txt#L923, sources/18.335/lec30.pdf#p4, sources/18.335/lec30.pdf#p5]
---

## Statement

The move: to bound or certify a constrained problem, **price the constraints**. Form $L=f+\lambda^\top g+\mu^\top h$, minimize over $x$ (which turns the hidden constraints of the dual function into explicit ones), and maximize the concave dual over $\lambda\ge0$. Use weak duality for certificates; use KKT or a saddle point to show the bound is tight and to read off complementary slackness.

Definitions (lec07 Def 1.1, 1.7, 1.14). For $p^*=\inf\{f(x):g_i(x)\le0,\ h_j(x)=0\}$:
- Lagrangian $L(x,\lambda,\mu)=f(x)+\sum_i\lambda_ig_i(x)+\sum_j\mu_jh_j(x)$;
- dual function $L_D(\lambda,\mu)=\inf_{x\in\mathbb R^n}L(x,\lambda,\mu)$ (extended-real-valued, may be $-\infty$);
- dual problem $d^*=\sup_{(\lambda,\mu)\in\Lambda}L_D(\lambda,\mu)$ with $\Lambda=\mathbb R^m_+\times\mathbb R^p$ (equality multipliers free).

Core results:
- **$L_D$ is concave** (and $<+\infty$) for any $f,g,h$: an infimum of functions affine in $(\lambda,\mu)$ (lec07 Lemma 1.8).
- **Weak duality** $d^*\le p^*$ (lec07 Thm 1.15).
- **Convex + Slater + KKT pair ⇒ strong duality**, and the KKT multiplier is dual optimal (lec07 Thm 2.2).
- **Strong duality with both optima attained ⇒ KKT**, no convexity needed (lec07 Thm 2.4).
- **Saddle point ⇔ Level 3** (lec08 Thm 2.5; no convexity, smoothness or CQ). With $L_P(x)=\sup_{\lambda\ge0}L(x,\lambda)=f(x)+i_\Omega(x)$:
$$\boxed{d^*=\sup_{\lambda\ge0}\inf_xL(x,\lambda)\ \le\ \inf_x\sup_{\lambda\ge0}L(x,\lambda)=p^*,\qquad L(x^*,\lambda)\le L(x^*,\lambda^*)\le L(x,\lambda^*)\ \forall x,\lambda\ge0\iff x^*,\lambda^*\text{ optimal and }p^*=d^*}$$

Read it as: each $\lambda\ge0$ is a price for violating constraints; the dual asks for the best lower bound obtainable by pricing. Swapping $\inf$ and $\sup$ can only lose (weak duality); a saddle point is exactly when it loses nothing and both sides are attained.

## Why it works

1. **Concavity** (lec07 Lemma 1.8). For each fixed $x$, $(\lambda,\mu)\mapsto L(x,\lambda,\mu)$ is affine; a pointwise infimum of affine functions is concave ([[convexity-calculus]]). Also $L_D\le L(x,\cdot)<\infty$.
2. **Weak duality** (lec07 Lemma 1.13). For feasible $x$ and $\lambda\ge0$: $\lambda_ig_i(x)\le0$ and $\mu_jh_j(x)=0$, so $f(x)\ge L(x,\lambda,\mu)\ge\inf_{x'}L(x',\lambda,\mu)=L_D(\lambda,\mu)$. Take $\inf$ over feasible $x$. If the primal is infeasible, $p^*=+\infty$ and the inequality is trivial.
3. **KKT ⇒ strong duality, the sandwich** (lec07 (29)-(33)). For a KKT pair of a convex problem, $L(\cdot,\lambda^*)$ is convex with zero gradient at $x^*$, so $x^*$ minimizes it:
   $$d^*\ \ge\ L_D(\lambda^*)\ =\ f(x^*)+\lambda^{*\top}g(x^*)\ =\ f(x^*)\ \ge\ d^*.$$
   The middle equality is complementary slackness; the last step is weak duality. So all are equal and $\lambda^*$ is dual optimal.
4. **Strong duality + attainment ⇒ KKT** (lec07 (34)-(37)). $f(x^*)=L_D(\lambda^*)=\inf_xL(x,\lambda^*)\le L(x^*,\lambda^*)=f(x^*)+\lambda^{*\top}g(x^*)\le f(x^*)$. Equality throughout: $\lambda^{*\top}g(x^*)=0$, and each term is $\le0$, so each $\lambda_i^*g_i(x^*)=0$ (CS); and $x^*$ minimizes $L(\cdot,\lambda^*)$, so $\nabla_xL=0$ if smooth (stationarity).
5. **Primal function encodes feasibility** (lec08 (3)-(5)). $\sup_{\lambda\ge0}\{f(x)+\lambda^\top g(x)\}$ is $f(x)$ if $g(x)\le0$ (take $\lambda=0$) and $+\infty$ otherwise (send the $\lambda_i$ of a violated constraint to $\infty$). So $p^*=\inf_x\sup_{\lambda\ge0}L$, and the primal and dual differ only by the order of $\inf$ and $\sup$. The minimax inequality $\sup\inf\le\inf\sup$ is weak duality again.
6. **Saddle point ⇔ Level 3** (lec08 Thm 2.5). (⇒) The left inequality makes $L(x^*,\lambda^*)=L_P(x^*)<\infty$, so $x^*$ is feasible and $L_P(x^*)=f(x^*)$; the right one gives $f(x^*)=L(x^*,\lambda^*)\le f(x)+\lambda^{*\top}g(x)\le f(x)$ for feasible $x$. Symmetrically $L(x^*,\lambda^*)=L_D(\lambda^*)\ge L(x^*,\lambda)\ge L_D(\lambda)$. (⇐) $L_P(x^*)=p^*=d^*=L_D(\lambda^*)$ gives $\sup_\lambda L(x^*,\lambda)=\inf_xL(x,\lambda^*)$, and $L(x^*,\lambda^*)$ is squeezed between them.
7. **Saddle inequalities in coordinates** (lec08 p4). Right inequality: $x^*$ minimizes $L(\cdot,\lambda^*)$, i.e. stationarity (for convex smooth $f,g_i$). Left inequality: $\lambda\mapsto f(x^*)+\lambda^\top g(x^*)$ is linear with coefficients $g_i(x^*)\le0$, maximized over $\lambda\ge0$ at value $f(x^*)$ exactly when $\lambda_i^*g_i(x^*)=0$, i.e. complementary slackness.

## Variants and scaling up

- **Hidden constraints.** $L_D=-\infty$ off a set (e.g. $A^\top\lambda=c$ for LP); making that set explicit is how one writes the dual problem (lec07 Ex 1.16).
- **Separable duals.** If $f$ and the constraints are sums over blocks, $\inf_x L$ splits into independent small problems (lec07 (7)-(8)): the basis of dual decomposition and of the "Lagrangian method" (lec23 §1.1).
- **Formulation matters.** The same feasible set described differently can have different duals and different gaps (rec04 Ex 3.1(4)-(5), rec06 Ex 1.4).
- **When Level 3 fails**: Level 1 or 2 can still hold; reading these off the value function is [[value-function-perturbation]].
- **Dual ascent and the augmented Lagrangian** (lec23 §1). A supergradient of $d(y)=\inf_xL(x,y)$ is the constraint residual $Ax^*(y)-b$ ("Prove this!"). Filled in (taught directly): $d(y')\le L(x^*(y),y')=L(x^*(y),y)+\langle y'-y,Ax^*(y)-b\rangle=d(y)+\langle y'-y,Ax^*(y)-b\rangle$. The augmented Lagrangian method is the proximal point method on the dual, after swapping $\max$ and $\inf$ (justified under strong duality; rec11 cites Sion) ([[augmented-lagrangian-admm]]). The saddle operator $T=[\partial_xL;-\partial_yL]$ is what PDHG works with ([[pdhg-preconditioned-ppm]]).
- **Game reading** (rec05 §2): a saddle point is a Nash equilibrium of the zero-sum game with payoff $L$; $\inf\sup$ means the primal player moves first; weak duality is the second-mover advantage; infeasible $x$ is punished by $\lambda_i\to\infty$. (Not examined, lec12 p5.)
- **Cross-course.**
  - 6.7810: the max-entropy dual is exponential-family maximum likelihood ([[moment-matching]]); Bethe free energy with a partial Lagrangian keeping some constraints explicit ([[bethe-sum-product]]); multipliers as natural parameters/messages ([[lagrangian-derivation]], where only equalities appear and signs don't matter).
  - C6.4 (Farrell §14.2): Stokes is the saddle-point system of the Dirichlet energy under $\nabla\cdot v=0$, with $L(u,p)=\frac12\int\nabla u:\nabla u-\int f\cdot u-\int p\nabla\cdot u$ and the pressure as the multiplier; the saddle inequality $L(u,q)\le L(u,p)\le L(v,p)$ (14.2.10) holds only for symmetric coercive $a$ (Remark 14.2.1) ([[inf-sup-babuska-brezzi]]).
  - 18.335 (Johnson): Lagrange multipliers as a "force" normal to the constraint surface (Lecture 29); the BFGS update derived as the solution of an equality-constrained QP through its Lagrangian/KKT system (lec30 p4-5).
  - Constrained vs penalized regression: the multiplier of a norm budget is the Tikhonov parameter (pset3 P1; [[tikhonov-regularization]]). The adjoint variable is the multiplier of the state equation ([[adjoint-method]]). The LP duality gap on the central path drives interior-point methods ([[interior-point-barrier]]).

## Recognition

- "Find a lower bound" / "certify that this feasible point is optimal": write a dual feasible $\lambda$ with $L_D(\lambda)=f(x)$.
- A problem whose constraints couple otherwise separate pieces: dualize the coupling constraints to decompose.
- "Derive the dual of ...": minimize $L$ over $x$ case by case, record the region where the inf is finite as explicit constraints.
- "Does strong duality hold / is there a saddle point?": check KKT (convex, smooth), a saddle pair directly, or go to the value function when attainment fails.
- A multiplier that equals a physical or statistical parameter (price, pressure, regularization weight): duality is the bridge.

## Applications

- **LP dual** (lec07 Ex 1.2, 1.10, 1.16): for $\min c^\top x$ s.t. $Ax\ge b$, $L_D(\lambda)=\lambda^\top b$ if $A^\top\lambda=c$, else $-\infty$, giving $\max b^\top\lambda$ s.t. $A^\top\lambda=c$, $\lambda\ge0$ (sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p1, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p2, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p3, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p4, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p5). [rec] Same dual from the conic form (rec07 Ex 2.1(b), official solution, sources/6.7220/rec07-sol.pdf#p3).
- **Worked saddle point** (lec08 Ex 2.6): $\min x^2$ s.t. $x\ge1$: $L=x^2-\lambda(x-1)$, $L_D(\lambda)=\lambda-\lambda^2/4$, $\lambda^*=2$, $d^*=1=p^*$, saddle point $(1,2)$ (sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p4).
- **[rec] rec05 Ex 0.2(a)-(d)** (official solution): $\min x_1^2+x_2^2$ s.t. $x_1+x_2\ge1$: $L_D=\lambda-\lambda^2/2$, $\lambda^*=1$, $d^*=\frac12=p^*$; the right saddle inequality is stationarity, the left is constant in $\lambda$, which is CS (sources/6.7220/rec05-sol.pdf#p2, sources/6.7220/rec05-sol.pdf#p3).
- **KKT without strong duality** (lec07 Ex 2.5): $\min-x^2$ on $[0,1]$: linear constraints give KKT with $\lambda^*=(2,0)$, but $L_D\equiv-\infty$ and the gap is infinite (sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p7); [rec] rec04 Ex 2.3 (sources/6.7220/rec04-sol.pdf#p4).
- **[rec] rec04 Ex 1.7** (official solution): $\min c^\top x$ s.t. $\frac12\|x\|^2\le\frac12$: $L_D=-\frac\lambda2-\frac{\|c\|^2}{2\lambda}$, $\lambda^*=\|c\|$, $d^*=-\|c\|=p^*$ (sources/6.7220/rec04-sol.pdf#p2, sources/6.7220/rec04-sol.pdf#p3).
- **[rec] Formulation matters** (rec04 Ex 3.1, official solution): $(x^2-1)^2$ on $[-\epsilon,\epsilon]$, $\epsilon<1$: $L_D\le-|\lambda_2-\lambda_1|-\epsilon(\lambda_1+\lambda_2)$, so $d^*=0<(\epsilon^2-1)^2=p^*$; written as $x^2\le\epsilon^2$ it becomes convex in $t=x^2$ with Slater, and the gap closes (sources/6.7220/rec04-sol.pdf#p5, sources/6.7220/rec04-sol.pdf#p6, sources/6.7220/rec04-sol.pdf#p7).
- **No saddle point** [rec, pset] (official solutions): $L=x+\lambda x^2$, by cases $\lambda^*=0$ and $\lambda^*>0$ (rec06 Ex 1.2, sources/6.7220/rec06-sol.pdf#p2); $e^{-x}+\lambda x^2/y$ (pset3 P3.6, sources/6.7220/pset3-sol.pdf#p9, sources/6.7220/pset3-sol.pdf#p10).
- **[pset] pset3 P1, constrained ridge** (30 pt, official solution): $w(\lambda)=(X^\top X+\lambda I)^{-1}X^\top y$, so the multiplier is the regularization parameter; Slater at $w=0$ plus attainment gives Level 3; 1-D dual via the SVD, $\max_{\lambda\ge0}\sum_{j\le d}\frac{\lambda}{\sigma_j^2+\lambda}\tilde d_j^2+\sum_{j>d}\tilde d_j^2-\lambda t$ (sources/6.7220/pset3-sol.pdf#p1, sources/6.7220/pset3-sol.pdf#p2, sources/6.7220/pset3-sol.pdf#p3).
- **[exam] midterm P2.4** (10 pt, official solution): for $\min(x-2)^2+(y-2)^2$ s.t. $x+y\le1$, $L_D(\lambda)=8-\lambda-\frac{(4-\lambda)^2}2=3\lambda-\frac{\lambda^2}2$, maximized at $\lambda^*=3$ with $d^*=\frac92=p^*$ (mean 78%) (sources/6.7220/midterm-2026-sol.pdf#p3, sources/6.7220/midterm-statistics.pdf#p1).
- **[rec] Game interpretation** (rec05 §2, sources/6.7220/rec05.pdf#p3, sources/6.7220/rec05.pdf#p4, sources/6.7220/rec05.pdf#p5).
- **Dual ascent, AL = PPM on the dual, saddle operator** (lec23 §1-2, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p1, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p2, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p3; [rec] rec11 Ex 2.2, sources/6.7220/rec11-sol.pdf#p3).
- **Stokes saddle point** (C6.4, sources/C6.4/farrell-notes.pdf#p119); **18.335** Lagrange multipliers and BFGS via KKT (sources/18.335/course-pages.txt#L923, sources/18.335/lec30.pdf#p4, sources/18.335/lec30.pdf#p5).
- Review slides on the dual and saddle points (sources/6.7220/lec12-midterm-review.pdf#p23, sources/6.7220/lec12-midterm-review.pdf#p24, sources/6.7220/lec12-midterm-review.pdf#p25, sources/6.7220/lec12-midterm-review.pdf#p26).

Note (errata): lec07 Thm 2.2's proof says "$p^*$ is finite. Thus the problem has an optimal primal solution"; finiteness does not give attainment (e.g. $\inf e^{-x}$ s.t. $-x\le0$ satisfies Slater but has no minimizer), so the KKT route proves only the attained case; the general Slater case is the value-function argument of [[value-function-perturbation]]. lec08 Ex 2.2 asks to show $L_P$ is convex, which needs $f,g_i$ convex ($L_P=f+i_\Omega$). lec08 Thm 2.5's proof writes "$x\in\mathbb R^m$" for $\mathbb R^n$. midterm-sol eq (10) writes $-x(4-\lambda)$ inside the $y$-minimization. pset3-sol P1.5(c) writes "since $\lambda<0$" for $\lambda^*>0$. rec04-sol Ex 3.1(5) eqs (20)-(22) write $\lambda\epsilon$ and $t\le\epsilon$ for $\lambda\epsilon^2$ and $t\le\epsilon^2$.

## Facets

- statement
- derivation
- recognition
- applications
- dual-function-concave
- extended-real-values-and-hidden-constraints
- infeasible-is-plus-infinity
- weak-duality-one-liner
- lp-dual
- separable-dual-decomposition
- kkt-implies-strong-duality-sandwich
- strong-duality-implies-kkt
- kkt-without-strong-duality-nonconvex
- primal-function-encodes-feasibility
- minimax-inequality
- saddle-point-iff-level3
- kkt-as-saddle-in-coordinates
- game-interpretation
- formulation-dependence
- multiplier-as-regularization-parameter
- dual-supergradient-is-constraint-residual

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
