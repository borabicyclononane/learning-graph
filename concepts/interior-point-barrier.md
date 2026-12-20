---
id: interior-point-barrier
title: Barrier / path-following interior-point method
areas: [6.7220]
prereqs: [self-concordance, lagrangian-duality]
confusable: [augmented-lagrangian-admm]
shares_idea: [kkt-conditions, constraint-qualifications, continuation-homotopy, sdp-relaxation]
sources: [sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p1, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p3, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p4, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p9, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p10, sources/6.7220/rec12-sol.pdf#p3, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p6, sources/6.7220/lec26-final-review.pdf#p30]
---

## Statement

The move: **replace the constraints by a self-concordant barrier** $\phi$ that blows up at the boundary, minimize $f_\eta=\eta c^\top x+\phi(x)$, and follow the minimizers $x^*(\eta)$ (the central path) as $\eta\to\infty$ in short multiplicative steps, one Newton step per step, keeping the Newton decrement below a fixed threshold. A dual certificate with gap $m/\eta$ comes for free from the barrier's gradient.

Setup (L25 §3). LP $\min c^\top x$ s.t. $a_i^\top x\ge b_i$, $i=1,\dots,m$; slacks $s_i(x)=a_i^\top x-b_i$; interior $\Omega=\{s_i>0\ \forall i\}$ (assumed nonempty); log barrier $\phi(x)=-\sum_i\log(a_i^\top x-b_i)$; barrier problem $\min_{x\in\Omega}f_\eta(x)=\eta c^\top x+\phi(x)$ (22). Central path $\eta\mapsto x^*(\eta)$; analytic center $x^*(0)$ (Def 3.1).

$\nu$-self-concordant barrier (Def 7.1): $\phi$ self-concordant on $\Omega$, $\phi\to\infty$ at $\partial\Omega$, and $\|\nabla\phi(x)\|_{x,*}\le\sqrt\nu$. The polyhedral log barrier has $\nu=m$.

Short-step algorithm and Thm 7.2 (L25 §7.2): maintain $\lambda(x_k;f_{\eta_k})\le\frac19$; each outer iteration sets $\eta_{k+1}=\big(1+\frac1{8\sqrt\nu}\big)\eta_k$ and takes one Newton step on $f_{\eta_{k+1}}$ from $x_k$. With $\nu\ge1$ the invariant $\lambda\le\frac19$ is preserved.

$$\boxed{O\big(\sqrt\nu\log(1/\epsilon)\big)\ \text{Newton steps};\quad \nu=m\ \text{for LP};\qquad c^\top x^*(\eta)-b^\top\hat y(\eta)=\frac m\eta}\qquad(\text{Cor 7.3; L25 p10})$$

Read it as: the barrier turns a constrained problem into a family of smooth ones; self-concordance makes "close to the path" a statement in local units that does not degrade near the boundary, so a fixed fractional increase of $\eta$ costs one Newton step forever. The $\sqrt\nu$ is the path's length in its own geometry.

## Why it works

**1. The local norm does not depend on $\eta$.** $\nabla^2f_\eta=\nabla^2\phi$ because $\eta c^\top x$ is linear. So $\|\cdot\|_x$ and $\|\cdot\|_{x,*}$ are the same for every $f_\eta$, and $f_\eta$ is self-concordant whenever $\phi$ is.

**2. Re-centering cost (Thm 7.2 sketch, filled in).** Let $\alpha=1+\frac1{8\sqrt\nu}$. Then $\nabla f_{\eta_{k+1}}(x_k)=\alpha\eta_kc+\nabla\phi(x_k)=(\alpha-1)\eta_kc+\nabla f_{\eta_k}(x_k)$. Since $\eta_kc=\nabla f_{\eta_k}(x_k)-\nabla\phi(x_k)$, the triangle inequality and the barrier bound give $\|\eta_kc\|_{x_k,*}\le\lambda(x_k;f_{\eta_k})+\sqrt\nu\le\frac19+\sqrt\nu$. Hence
$$\lambda(x_k;f_{\eta_{k+1}})\le\tfrac1{8\sqrt\nu}\big(\tfrac19+\sqrt\nu\big)+\tfrac19=\tfrac18+\tfrac19+\tfrac1{72\sqrt\nu}\le\tfrac18+\tfrac19+\tfrac1{72}=\tfrac14 .$$

**3. One Newton step restores the invariant.** By [[self-concordance]] Thm 6.10, $\lambda\le\big(\frac{1/4}{3/4}\big)^2=\frac19$.

**4. Speed limit of the central path (L25 p9).** Differentiate $\eta c+\nabla\phi(x^*(\eta))=0$: $c+\nabla^2\phi\,\frac{dx^*}{d\eta}=0$, so $\|\frac{dx^*}{d\eta}\|_{x^*}=\|c\|_{x^*,*}=\frac{\|\nabla\phi(x^*)\|_{x^*,*}}\eta\le\frac{\sqrt\nu}\eta$. The total local-norm length from $\eta_0$ to $\eta_K$ is at most $\sqrt\nu\log(\eta_K/\eta_0)$; with a step of fixed local length per iteration this is why $\eta$ can grow only by $1+O(1/\sqrt\nu)$ and why the count is $O(\sqrt\nu\log)$.

**5. Duality gap (L25 p10).** At $x^*(\eta)$: $\eta c=-\nabla\phi(x^*)=\sum_ia_i/s_i^*$. Put $\hat y_i=\frac1{\eta s_i^*}>0$: then $A^\top\hat y=c$, so $\hat y$ is feasible for the dual $\max b^\top y$ s.t. $A^\top y=c$, $y\ge0$ ([[lagrangian-duality]]). Gap: $c^\top x^*-b^\top\hat y=\hat y^\top(Ax^*-b)=\sum_i\hat y_is_i^*=\frac m\eta$. Read it as perturbed complementary slackness $s_i\hat y_i=\frac1\eta$: the central path is the KKT system with complementarity relaxed to $1/\eta$ ([[kkt-conditions]]). To reach gap $\epsilon$ needs $\eta\approx m/\epsilon$, i.e. $O(\sqrt\nu\log(m/(\eta_0\epsilon)))$ iterations.

**6. The polyhedral barrier is an $m$-SC barrier (L25 p9; hint corrected, taught directly).** With $z_i=a_i^\top h/s_i$: $D^2\phi[h,h]=\sum z_i^2$, $D^3\phi[h,h,h]=-2\sum z_i^3$, and $|\sum z_i^3|\le\max_j|z_j|\sum_jz_j^2\le(\sum_jz_j^2)^{3/2}$, so $\phi$ is SC. Barrier parameter: $|\langle\nabla\phi,h\rangle|=|\sum_iz_i|\le\sqrt m\big(\sum z_i^2\big)^{1/2}=\sqrt m\|h\|_x$ (Cauchy-Schwarz), so $\|\nabla\phi\|_{x,*}\le\sqrt m$.

## Variants and scaling up

- **Conic barriers (L25 §7.3).** Orthant $-\sum\log x_i$ ($\nu=n$); second-order cone $-\log(t^2-\|x\|_2^2)$ ($\nu=2$); PSD cone $-\log\det X$ ($\nu=n$). $\nu$ is the logarithmic homogeneity degree, $\phi(\lambda x)=\phi(x)-\nu\log\lambda$, and adds across cone factors: $m$ inequalities, $k$ SOC constraints and one $p\times p$ SDP block give $\nu=m+2k+p$. CVXPY / JuMP reformulate into this catalog and call a conic IPM (Mosek, Clarabel, ECOS) ([[sdp-relaxation]]).
- **Path following = continuation (taught directly).** The IPM is continuation in $\eta$ with one Newton corrector per step and a step limited by the $\sqrt\nu$ speed limit, i.e. an affine-invariant step rule ([[continuation-homotopy]]).
- **Barrier vs penalty vs AL.** Barrier: interior, needs a strictly feasible start (Slater-type nonempty interior, [[constraint-qualifications]]), exact only as $\eta\to\infty$ but with well-controlled Newton steps. Quadratic penalty: exterior, $\rho\to\infty$, ill-conditioned. Augmented Lagrangian: exterior, finite $\rho$, multiplier updates ([[augmented-lagrangian-admm]]).
- **IPM vs first-order LP.** IPMs need a matrix factorization per step; PDLP needs only matrix-vector products and wins at huge scale and low accuracy (L23 p6; [[pdhg-preconditioned-ppm]]).
- **Not in the notes.** Primal-dual and Mehrotra predictor-corrector IPMs, long-step methods, phase I (finding a strictly feasible start). Boyd-Vandenberghe ch. 11 and Nesterov (2018) ch. 5 if wanted (not read).

## Recognition

- Inequality-constrained convex problem (LP, SOCP, SDP) needing high accuracy with a modest number of expensive iterations.
- "Polynomial-time LP", "central path", "analytic center", "$-\log$ barrier", "$\mu\to0$" or "$\eta\to\infty$".
- A KKT system with complementarity $s_iy_i=0$ that is hard to treat directly: relax it to $s_iy_i=1/\eta$.
- Parameter constraints such as positivity in an inverse problem: a log barrier with a step-length rule that keeps the iterate strictly feasible.

## Applications

- **Log barrier for LP, barrier problem, central path, analytic center; the intuitive IPM and its two design questions** (how fast to raise $\eta$, how many Newton steps) (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p3, #p4; sources/6.7220/lec26-final-review.pdf#p30).
- **Def 7.1 and examples**: $-\log x$ is a 1-SC barrier (saturates both inequalities); $x^2/2$ is SC but not a barrier; the polyhedral barrier is $m$-SC (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p9).
- **Speed limit, algorithm, Thm 7.2, duality gap, Cor 7.3** (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p9, #p10).
- **Conic barrier catalog** (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p10).
- [rec] **rec12 Ex 3.1(d)**: 1D LP $\min_{x\in[0,1]}cx$, $c>0$; barrier subproblem $\eta cx-\log x-\log(1-x)$; central-path equation $\eta c-\frac1{x^*}+\frac1{1-x^*}=0$; the path runs from the analytic center $\frac12$ ($\eta=0$) to the optimum $0$ ($\eta\to\infty$), followed with the $(1+\frac1{8\sqrt\nu})$ schedule (sources/6.7220/rec12-sol.pdf#p3; official solution).
- **Worked example** (taught directly; extends rec12 Ex 3.1(d)). With $c=1$ the central-path equation is $\eta x^2-(\eta+2)x+1=0$, so $x^*(\eta)=\frac{(\eta+2)-\sqrt{\eta^2+4}}{2\eta}$: $x^*(1)\approx0.382$, $x^*(10)\approx0.090$, and $x^*(\eta)\approx1/\eta$ for large $\eta$. Here $m=2$, so the gap bound is $2/\eta$, while the true gap $c\,x^*(\eta)-0$ is about $1/\eta$; $\nu=2$ gives the schedule factor $1+\frac1{8\sqrt2}\approx1.088$ per Newton step.
- **Contrast with PDLP** (sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p6).
- **Inverse problems (pointer)**: a bound constraint $a>a_0$ on a coefficient handled by a log barrier, with a step-length rule keeping $a-a_0>0$; the difficulty of choosing the barrier parameter; active-set methods as the alternative (Petra-Stadler, ICES Report 11-05, §2.5, eq. 2.15, as read by U16; not re-read here).

Note (errata): the Thm 7.2 sketch (L25 p10) cites "(B3)" and "$\beta$", which the notes never define: read $\beta=\frac19$ (the maintained bound) and (B3) as the barrier-gradient bound $\|\nabla\phi\|_{x,*}\le\sqrt\nu$; it also writes $\|\eta_kc\|_{x_k,*}$ for the dual norm, without the star in one place. The polyhedral SC hint on L25 p9 is garbled in the text layer; the intended inequality is $|\sum_iz_i^3|\le\max_j|z_j|\sum_jz_j^2\le(\sum_jz_j^2)^{3/2}$ with $z_i=a_i^\top h/s_i$. Only the primal short-step barrier method is in the notes.

## Facets

- statement
- derivation
- recognition
- applications
- barrier-reformulation
- log-barrier-lp
- central-path
- analytic-center
- sc-barrier-parameter-nu
- barrier-gradient-bound-sqrt-nu
- polyhedral-barrier-is-m-sc
- central-path-speed-limit
- hessian-independent-of-eta
- short-step-schedule
- one-newton-step-per-update
- invariant-lambda-le-1-9
- duality-gap-m-over-eta
- perturbed-complementarity
- sqrt-nu-log-complexity
- conic-barrier-catalog
- path-following-is-continuation
- barrier-vs-penalty-vs-al

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
