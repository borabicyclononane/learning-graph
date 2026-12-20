---
id: gauss-newton-least-squares
title: Gauss-Newton and Levenberg-Marquardt: drop the residual-curvature term
areas: [inverse-problems, nonlinear-solvers]
prereqs: [newton-local-convergence, qr-least-squares]
confusable: [adjoint-hessian-action, tikhonov-regularization, broyden-secant]
shares_idea: [adjoint-hessian-action, ntk-linearization, score-function-identities, proximal-point-resolvent, pseudo-transient-continuation, tikhonov-regularization, inexact-newton-forcing, line-search-globalization]
sources: [sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p13, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p49-p50, sources/inverse-problems/assignment5.pdf#p2, sources/inverse-problems/assignment2.pdf#p1-p2, sources/inverse-problems/numopt.pdf#p7-p12, sources/inverse-problems/syllabus-f15.pdf#p2, https://github.com/hippylib/hippylib/blob/0a3a7e3/tutorial/2_PoissonDeterministic.ipynb#cell14, https://github.com/hippylib/hippylib/blob/0a3a7e3/hippylib/algorithms/NewtonCG.py#L57, https://courant.nyu.edu/~stadler/papers/PetraStadler11.pdf#sec2.2-2.4]
---

## Statement

The move: for a least-squares objective $\Phi(m)=\frac12\|F(m)-d\|^2(+\text{reg})$, the Hessian splits into a first-derivative part and a part weighted by the residual:
$$\nabla^2\Phi=J^TJ+\sum_ir_i\nabla^2F_i\ (+R),\qquad r=F(m)-d,\ J=F'(m).$$
**Drop the second term.** The Gauss-Newton matrix $J^TJ+R$ needs only first derivatives, is always positive semidefinite (definite with regularization), and each step solves a linear least-squares problem $\min_\Delta\|J\Delta+r\|^2(+\text{reg})$. When the linearization is not trusted, add damping: **Levenberg-Marquardt** $(J^TJ+\mu I)\Delta=-J^Tr$.

In the adjoint formulation the dropped terms are exactly those that carry the adjoint $p$. The adjoint's only source is the misfit, so $p$ is proportional to the residual. **GN = Newton with $p=0$ in the second-order terms** (GW p49; A5 footnote 2: GN "drops all terms that depend on the adjoint variable $p$"). PDE form (hIPPYlib tut2 cell 14; Petra-Stadler eq 2.13):
$$\hat u=-A^{-1}C\hat m,\quad \hat p=-A^{-T}W_{uu}\hat u,\quad \boxed{H_{GN}\hat m=R\hat m+C^T\hat p,\ \text{i.e. } H_{GN}=R+C^TA^{-T}W_{uu}A^{-1}C}$$

Read it as: Newton's model curvature minus the part that is only there because you are not yet fitting the data. Near a zero-residual fit it is Newton; with large residual it is a different (linearly convergent) method.

## Why it works

1. **Hessian split** (taught directly). $\nabla\Phi=J^Tr$. Differentiate again: $\nabla^2\Phi=J^TJ+\sum_ir_i\nabla^2F_i$. The second term is weighted by the residual, so it vanishes at a zero-residual solution.
2. **GN step = linearize then solve least squares.** $F(m+\Delta)\approx F(m)+J\Delta$, and minimizing $\frac12\|r+J\Delta\|^2$ gives $J^TJ\Delta=-J^Tr$ (normal equations; solve by QR in small problems ([[qr-least-squares]]), by CG on $J^TJ$ actions in PDE problems). $J^TJ\succeq0$, so $\Delta^T\nabla\Phi=-\|J\Delta\|^2\le0$: always a descent direction when $J\Delta\ne0$.
3. **Convergence** (taught directly; GW p49 states the two regimes). At the solution $m^\star$, the GN iteration map has derivative $-(J^TJ)^{-1}S$ with $S=\sum_ir_i\nabla^2F_i$. So GN is locally linear with rate $\approx\rho((J^TJ)^{-1}S)$: quadratic if $r(m^\star)=0$ (GW: "quadratic convergence to the solution can be expected"), fast linear for small residual, divergent if the rate exceeds 1 (large residual or strong curvature).
4. **PDE form** (from [[adjoint-hessian-action]]). The full action is $(R+W_{mm})\hat m+C^T\hat p+W_{mu}\hat u$ with $\hat p=-A^{-T}(W_{uu}\hat u+W_{um}\hat m)$. Every $W$ is a second derivative of $J+p^T r$. Dropping the $p$-dependent parts leaves $W_{uu}\to$ the misfit's own second derivative ($B^*\Gamma^{-1}B$), $W_{um},W_{mu}\to0$, $W_{mm}\to R$. With observation $B$ and $J_F=-BA^{-1}C$ (the Jacobian of $m\mapsto Bu(m)$), $H_{GN}=R+J_F^T\Gamma^{-1}J_F$ ($=R+J_F^TJ_F$ for an unweighted misfit, $\Gamma=I$): the PDE version of $J^TJ$.
5. **LM** (taught directly). $(J^TJ+\mu I)\Delta=-J^Tr$ minimizes $\frac12\|r+J\Delta\|^2+\frac\mu2\|\Delta\|^2$. $\mu\to0$ gives GN; $\mu\to\infty$ gives $\Delta\approx-\frac1\mu J^Tr$, a short gradient step. Equivalent to a trust region on $\|\Delta\|$ (with $\mu$ the multiplier of the trust-region constraint), and to one linearized proximal-point step on $\Phi$ ([[proximal-point-resolvent]]).

## Variants and scaling up

- **GN first, then Newton** (hIPPYlib: `GN_iter = 5`, NewtonCG.py l.57). GN is PD everywhere (with regularization) and buys descent far from the solution. Newton gives the fast local rate. GW p49-50 point out that Newton-CG's negative-curvature exit already guarantees descent, so GN's real advantage in PDE problems is **cost**: no adjoint solve inside the Hessian action (5 instead of 6 solves nonlinear-transient; 4 if the forward problem is linear).
- **Noise level decides** (A5 II.3). More noise means a larger residual at the optimum, so a larger dropped term and slower GN. The assignment asks you to compare Newton and GN iteration counts at noise 0.01 vs 0.1.
- **Linear inverse problems**: $F$ is linear, $S=0$, GN = Newton, exact in one step (GW p50: the ADR problem with $c=0$ inverting for $m_0$ only).
- **Mesh-independence** of GN-CG vs mesh-dependence of steepest descent (from paper: Petra-Stadler Table 2.1, via WebFetch). $\gamma=10^{-9}$, 1% noise: 10×10: SD 68 vs GN 10 (30 CG); 20×20: 97 vs 10 (22); 40×40: 267 vs 11 (27); 80×80: >1000 vs 12 (31).
- **Generalized GN** for non-quadratic losses $\ell(F(m))$: $J^T\nabla^2\ell\,J$ (taught directly). For exponential-family / cross-entropy losses this is the Fisher information, so natural gradient = generalized GN ([[score-function-identities]] for the Fisher identity).
- **NTK duality** (taught directly). GN uses $J^TJ$ (parameter space), the NTK is $JJ^T$ (function space). Same nonzero spectrum, so GN's conditioning in parameter space is the NTK's conditioning in function space ([[ntk-linearization]]).
- **Approximate-Newton family** (course 09/30: BFGS / L-BFGS, LM, modified Cholesky, GN; syllabus-f15.pdf#p2 lists "Gauss-Newton method"). Quasi-Newton builds curvature from gradient differences instead ([[broyden-secant]]). GN builds it from the model's Jacobian.

## Recognition

- Objective is a sum of squared residuals (data misfit, PINN residual loss, curve fitting), and Newton's Hessian is expensive or indefinite: GN.
- Steps blow up or the linearization is untrustworthy: LM damping or a trust region.
- In an adjoint-based Hessian action: "set $p=0$" is GN. Ask whether the residual at the solution is small.
- Distinguish from Tikhonov: LM damping regularizes the **step** and leaves the minimizer alone; Tikhonov changes the **problem** and its minimizer ([[tikhonov-regularization]]).

## Applications

- **Worked example (computed here (taught directly)): residual size sets the rate.** Scalar $m$, $F(m)=(m,\ m^2)^T$, $d=(0,s)^T$ with $0<s$. $\Phi=\frac12[m^2+(m^2-s)^2]$, $\nabla\Phi=m(1+2m^2-2s)$, so $m^\star=0$ is a minimizer for $s<\frac12$, with residual $(0,-s)$. $J=(1,2m)^T$, $J^TJ=1+4m^2$, $S=(m^2-s)\cdot2$. Full Hessian at 0: $1-2s$; GN matrix at 0: $1$. GN map: $m_+=m-\frac{m(1+2m^2-2s)}{1+4m^2}\approx2s\,m$. Linear convergence with rate $2s=|S|/J^TJ$. Quadratic only if $s=0$ (zero residual). For $s>\frac12$, $m=0$ is a local max of $\Phi$ along this line and GN (rate $>1$) is repelled from it.
- **hIPPYlib Poisson** (tut2 cell 14). GN Hessian apply drops $W_{um}\hat m$, $W_{mm}\hat m$, $W_{mu}\hat u$; 5 GN iterations, then Newton.
- **[assignment, no official solution] A5 II.2-3** (sources/inverse-problems/assignment5.pdf#p2). GN and total CG counts under refinement 10×10 to 80×80 (advection $\mathbf v=(30,0)$, log-diffusivity); then Newton vs GN at noise 0.01 vs 0.1 on 40×40, "draw conclusions ... as a function of the noise level".
- **Why not plain Newton** (motivation). [assignment, no official solution] A2 P1 (assignment2.pdf#p1): $f=-\cos x\cos(y/10)$; Newton with line search converges only from starts where the Hessian is PD. Handout numopt.pdf#p7-p12: Newton on $f=\frac12x^2-\frac13x^3$ (step $x_{k+1}=x_k^2/(2x_k-1)$) converges to the **maximum** $x=1$ from $x_0=20$ and $0.501$, to the minimum from $-20$ and $0.499$, and the step is undefined at $0.5$ (singular Hessian). Only linear convergence for $x^4/4$ (singular Hessian at the minimizer). Divergence on $-\mathrm{sech}\,x$ from $x_0\ge0.6$ (concave there). GN's PSD model never steers to a maximum of the misfit.
- **Ill-posedness through $J^TJ$** (GW §2.4, p13). Linearizing the coefficient problem gives the GN Hessian $F^*F$, whose eigenvalues are the squared singular values $\sigma_j^2$, with $\sigma_j^{full}=(u_L-u_0)/(j\pi)$. The GN matrix is where the spectral analysis of [[tikhonov-regularization]] lives for nonlinear problems.
- Contributions: GN-Newton on PINN losses (energy natural gradient) belongs with [[pinn-residual-training]] (taught directly; not in the inverse-problems sources).

## Facets

- statement
- derivation
- recognition
- applications
- gn-hessian-drops-residual-curvature
- always-psd-descent
- gn-step-is-linear-least-squares
- gn-as-newton-with-zero-adjoint
- small-vs-large-residual-rate
- noise-level-and-gn
- lm-damping
- lm-as-trust-region
- gn-then-newton-switch
- gn-saves-the-adjoint-solve
- ntk-vs-gn-duality
- fisher-equals-ggn
- lm-vs-tikhonov

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
