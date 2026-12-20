---
id: augmented-lagrangian-admm
title: Augmented Lagrangian = proximal point on the dual; ADMM = one Gauss-Seidel sweep of it
areas: [6.7220]
prereqs: [proximal-point-resolvent, lagrangian-duality]
confusable: [pdhg-preconditioned-ppm, lagrangian-derivation, interior-point-barrier]
shares_idea: [kkt-conditions, lagrangian-derivation, stationary-iterations-splitting, inf-sup-babuska-brezzi, pinn-residual-training, conditioning-condition-number]
sources: [sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p1, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p2, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p3, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p4, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p5, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p6, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p1, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p3, sources/6.7220/rec11.pdf#p1, sources/6.7220/rec11.pdf#p2, sources/6.7220/rec11.pdf#p3, sources/6.7220/rec11-sol.pdf#p3, sources/6.7220/rec11-sol.pdf#p4, sources/6.7220/lec26-final-review.pdf#p23]
---

## Statement

The move: for $\min_xf(x)$ s.t. $Ax=b$, do not run plain dual ascent; **run proximal point on the concave dual** $d(y)=\inf_x\{f(x)+\langle y,Ax-b\rangle\}$. Swap the max and the inf, solve the inner concave quadratic in $y$ in closed form, and substitute back: what remains to minimize in $x$ is the augmented Lagrangian. When the objective splits, $g(x_1)+h(x_2)$, replace the joint $x$-minimization by one Gauss-Seidel sweep ($x_1$, then $x_2$): ADMM.

Lagrangian method = (super)gradient ascent on $d$ (L23 (2)-(3)): $x_{t+1}\in\arg\min_xL(x,y_t)$, $y_{t+1}=y_t+\rho(Ax_{t+1}-b)$, using $\partial d(y)=\{Ax^*(y)-b:x^*(y)\in\arg\min_xL(x,y)\}$.

Augmented Lagrangian method (L23 (4)-(5)), with $L_\rho(x,y)=f(x)+\langle y,Ax-b\rangle+\frac\rho2\|Ax-b\|^2$:
$$\boxed{x_{t+1}\in\arg\min_xL_\rho(x,y_t),\qquad y_{t+1}=y_t+\rho(Ax_{t+1}-b)\quad\Longleftrightarrow\quad y_{t+1}=\arg\max_y\Big\{d(y)-\tfrac1{2\rho}\|y-y_t\|^2\Big\}}$$

ADMM (L23 (6)-(8)) for $\min g(x_1)+h(x_2)$ s.t. $A_1x_1+A_2x_2=b$:
$$x_1^{t+1}=\arg\min_{x_1}L_\rho(x_1,x_2^t,y_t),\quad x_2^{t+1}=\arg\min_{x_2}L_\rho(x_1^{t+1},x_2,y_t),\quad y_{t+1}=y_t+\rho(A_1x_1^{t+1}+A_2x_2^{t+1}-b).$$

Read it as: $\rho$ is simultaneously the prox step on the dual and the penalty weight (Remark 1.1), so AL inherits PPM's unconditional stability and $O(1/T)$ rate without any smoothness of $d$; the quadratic penalty is not a heuristic, it is what the dual prox term becomes after eliminating $y$. ADMM is the same step solved inexactly, and (taught beyond the notes) it is exactly Douglas-Rachford splitting on the dual.

## Why it works

**1. PPM on the dual (L23 §1.3; rec11 Ex 2.2).** Start from $y_{t+1}=\arg\max_y\{d(y)-\frac1{2\rho}\|y-y_t\|^2\}$ and substitute $d$:
$$\max_y\inf_x\Big\{f(x)+\langle y,Ax-b\rangle-\tfrac1{2\rho}\|y-y_t\|^2\Big\}.$$
The bracket is convex in $x$ and strongly concave in $y$; swap to $\inf_x\sup_y$ (the notes: "justified when strong duality holds"; rec11 cites Sion's minimax theorem).

**2. Inner max in closed form.** For fixed $x$ the $y$-objective is a concave quadratic; its gradient $Ax-b-\frac1\rho(y-y_t)=0$ gives $y^*(x)=y_t+\rho(Ax-b)$.

**3. Substitute back.** $\langle y_t+\rho(Ax-b),Ax-b\rangle-\frac1{2\rho}\|\rho(Ax-b)\|^2=\langle y_t,Ax-b\rangle+\rho\|Ax-b\|^2-\frac\rho2\|Ax-b\|^2=\langle y_t,Ax-b\rangle+\frac\rho2\|Ax-b\|^2$. So the outer problem is $\inf_xL_\rho(x,y_t)$, giving the $x$-update; the dual update is $y_{t+1}=y^*(x_{t+1})$.

**4. Consequences (Remark 1.1; rec11 p2).** By [[proximal-point-resolvent]] applied to the concave $d$, AL is stable for every $\rho>0$ and converges at $O(1/T)$ in dual value, with no smoothness of $d$ needed (dual ascent would need it). rec11 adds: AL converges whenever the dual is well posed; Slater is needed for strong duality (the swap), not for convergence.

**5. Why dual ascent is fragile (L23 §1.1).** The Lagrangian method is the forward (explicit) step on $d$; like gradient descent it needs a step matched to the smoothness of $d$, which typically does not exist ($d$ is nonsmooth). "It usually suffers from stability issues and slow convergence in practice." Its virtue: relaxing $Ax=b$ may make $\min_xL(x,y)$ decompose.

**6. ADMM as inexact AL (L23 §1.4.2).** The AL $x$-step jointly minimizes over $(x_1,x_2)$, coupled through $\frac\rho2\|A_1x_1+A_2x_2-b\|^2$. ADMM performs one block Gauss-Seidel sweep instead, so each subproblem involves only $g$ or only $h$.

**7. ADMM = Douglas-Rachford on the dual (taught directly; derivation done here, the result is Gabay 1983 / Eckstein-Bertsekas 1992).** The dual is $\min_yF(y)+G(y)$ with $F(y)=g^*(-A_1^\top y)+b^\top y$ and $G(y)=h^*(-A_2^\top y)$. Two prox identities (from the optimality conditions, using $x\in\partial g^*(w)\iff w\in\partial g(x)$):
- $\mathrm{prox}_{\rho F}(u)=u+\rho(A_1\hat x_1-b)$ with $\hat x_1=\arg\min_{x_1}g(x_1)+\langle u,A_1x_1-b\rangle+\frac\rho2\|A_1x_1-b\|^2$;
- $\mathrm{prox}_{\rho G}(u)=u+\rho A_2\hat x_2$ with $\hat x_2=\arg\min_{x_2}h(x_2)+\langle u,A_2x_2\rangle+\frac\rho2\|A_2x_2\|^2$.

Douglas-Rachford: $w^{1/2}=\mathrm{prox}_{\rho G}(z^k)$, $w^1=\mathrm{prox}_{\rho F}(2w^{1/2}-z^k)$, $z^{k+1}=z^k+w^1-w^{1/2}$. Put $z^k=y_{k-1}+\rho(A_1x_1^k-b)$. Then $\hat x_2=x_2^k$ (the ADMM $x_2$-step, after expanding the square) and $w^{1/2}=y_{k-1}+\rho(A_1x_1^k+A_2x_2^k-b)=y_k$. Next $2w^{1/2}-z^k=y_k+\rho A_2x_2^k$, so $\hat x_1=x_1^{k+1}$ (the ADMM $x_1$-step), and $z^{k+1}=y_k+\rho(A_1x_1^{k+1}-b)$, matching the definition. DRS is $z^{k+1}=\frac12(I+R_FR_G)z^k$ with reflections $R=2\,\mathrm{prox}-I$, which are nonexpansive because prox is firmly nonexpansive; an average of $I$ and a nonexpansive map converges to a fixed point whenever one exists (Krasnosel'skii-Mann). Hence ADMM converges for every $\rho>0$ when the problem has a KKT point.

## Variants and scaling up

- **Remark 2.2 (L24 p3).** ADMM is also an *exact* preconditioned PPM on the primal-dual problem: "there is an intimate connection between splitting methods and preconditioning" (stated in the notes, not shown). Compare [[pdhg-preconditioned-ppm]].
- **Scaled form (taught directly).** With $u=y/\rho$ the updates read $x_1^{t+1}=\arg\min g(x_1)+\frac\rho2\|A_1x_1+A_2x_2^t-b+u_t\|^2$, likewise for $x_2$, and $u_{t+1}=u_t+A_1x_1^{t+1}+A_2x_2^{t+1}-b$ (the running sum of residuals).
- **AL vs quadratic penalty (taught directly).** Pure penalty minimizes $f+\frac\rho2\|Ax-b\|^2$ and is exact only as $\rho\to\infty$, where its Hessian's conditioning grows like $\rho$ ([[conditioning-condition-number]]). AL with $y_t\to y^*$ is exact at finite $\rho$ (see the worked example). Interior (barrier, [[interior-point-barrier]]) vs exterior (penalty, AL) is the other telling-apart.
- **Uzawa (taught directly).** For Stokes / mixed saddle systems, Uzawa's method is the Lagrangian method (dual ascent on the pressure) and AL-Uzawa is PPM on the dual ([[inf-sup-babuska-brezzi]]). ADMM itself came from finite elements for nonlinear elliptic problems (Glowinski-Marrocco 1975, Gabay-Mercier 1976), and Douglas-Rachford began as an ADI scheme for the heat equation (Douglas-Rachford 1956): block splitting as in [[stationary-iterations-splitting]].
- **Hard constraints in PINNs.** The soft-constraint PINN loss is the quadratic-penalty method; hPINN imposes hard PDE / design constraints by penalty and by AL (Lu, Pestourie, Yao, Wang, Verdugo, Johnson, SIAM J. Sci. Comput. 43(6), 2021, arXiv 2102.04626; existence confirmed by the U07 proposal's search, paper not read) ([[pinn-residual-training]]).
- **Not to be confused with [[lagrangian-derivation]].** That move solves stationarity of a Lagrangian once to get closed forms or fixed-point updates; the Lagrangian method here iterates the multipliers. Its partial-Lagrangian facet (dualize only the coupling constraints so the problem splits) is exactly the motivation of dual decomposition (L23 §1.1).

## Recognition

- Equality-coupled separable objective, $g(x_1)+h(x_2)$ s.t. $A_1x_1+A_2x_2=b$, with cheap separate minimizations: ADMM.
- "Dual ascent is unstable / needs a tiny step": switch to the AL (prox on the dual).
- Need a constrained solve using only unconstrained subproblems, with finite penalty.
- "Show the augmented Lagrangian is PPM on the dual" / "PPM on dual → augmented Lagrangian" (FR p23).
- Multiplier updates $y\leftarrow y+\rho\cdot(\text{constraint residual})$: AL family; they drive the KKT residual to zero ([[kkt-conditions]]).

## Applications

- **Lagrangian method, dual supergradient = residual ("Prove this!")** (sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p1; duplicate sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p5). The proof is a facet of [[lagrangian-duality]].
- **AL method, derivation, Remark 1.1** (sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p1, #p2; duplicate sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p5, #p6). [exam review] "PPM on dual → Augmented Lagrangian", "Key idea: splitting a hard problem into simpler subproblems" (sources/6.7220/lec26-final-review.pdf#p23).
- [rec] **rec11 Ex 2.2 (i)-(iii)**: derive AL from PPM on the dual with Sion's swap; "the penalty parameter $\rho$ in AL is the same object as the prox stepsize $h$ in PPM" (sources/6.7220/rec11.pdf#p3; sources/6.7220/rec11-sol.pdf#p3, #p4; official solution).
- [rec] **AL and ADMM at a glance** (sources/6.7220/rec11.pdf#p1, #p2).
- **ADMM (6)-(8) as inexact AL** (sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p2, #p3); dual branch of the family tree (sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p1 Fig 1); Remark 2.2 (sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p3).
- **Worked example: AL vs dual ascent vs penalty** (taught directly). $\min\frac12x^2$ s.t. $x=1$; KKT point $x^*=1$, $y^*=-1$. AL: $x_{t+1}=\frac{\rho-y_t}{1+\rho}$, $y_{t+1}+1=\frac{y_t+1}{1+\rho}$: dual error contracts by $\frac1{1+\rho}$ for every $\rho>0$, the PPM factor on $d(y)=-\frac12y^2-y$. Dual ascent: $x=-y_t$, $y_{t+1}+1=(1-\rho)(y_t+1)$: diverges for $\rho>2$ (forward-step factor). Pure penalty: $x=\frac\rho{1+\rho}$, error $\frac1{1+\rho}$ forever, so it needs $\rho\to\infty$.
- **Worked example: ADMM consensus** (taught directly). $\min\frac12(x_1-1)^2+\frac12(x_2+1)^2$ s.t. $x_1-x_2=0$, $\rho=1$, start $x_2^0=0$, $y_0=0$; solution $x^*=0$, $y^*=1$. Updates $x_1=\frac{1-y+x_2}2$, $x_2=\frac{-1+y+x_1}2$, $y\leftarrow y+(x_1-x_2)$. Iterates $(x_1,x_2,y)$: $(0.5,-0.25,0.75)$, $(0,-0.125,0.875)$, $(0,-0.0625,0.9375)$: the error halves each sweep.
- No pset problem covers AL or ADMM; rec11 Ex 2.2 is the only exercise (generate more: lasso by ADMM with $x_2=z$, $x_1-z=0$; consensus averaging).

Note (errata): lec22 §3 duplicates lec23 §1 almost verbatim (same equations, renumbered (17)-(24)). The notes justify the max-inf swap only by "when strong duality holds"; rec11 names Sion. rec11 p1 writes ADMM with $f(x)+g(z)$, $Ax+Bz=c$, while the lecture uses $g(x_1)+h(x_2)$, $A_1x_1+A_2x_2=b$.

## Facets

- statement
- derivation
- recognition
- applications
- lagrangian-method-dual-ascent
- dual-supergradient-is-residual
- dual-ascent-instability
- augmented-lagrangian-definition
- ppm-on-dual-derivation
- minimax-swap-sion
- inner-y-quadratic-closed-form
- rho-is-prox-step-and-penalty
- al-inherits-ppm-rate
- admm-algorithm
- admm-gauss-seidel-sweep
- admm-inexact-ppm
- admm-exact-pppm-remark
- admm-is-drs-on-dual
- drs-averaged-map
- scaled-form
- al-vs-quadratic-penalty
- uzawa-stokes

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
