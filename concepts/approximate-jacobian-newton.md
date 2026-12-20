---
id: approximate-jacobian-newton
title: Perturbed Newton: Jacobian and function errors (chord, Shamanskii, differences, mixed precision)
areas: [nonlinear-solvers]
prereqs: [newton-local-convergence, floating-point-backward-stability]
confusable: [inexact-newton-forcing, broyden-secant]
shares_idea: [inexact-newton-forcing, contraction-mapping, stationary-iterations-splitting, ode-stability-regions-stiffness]
sources: [sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell9, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell11, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell13, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell16, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell32, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell33, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1s.ipynb#cell56, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell6, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell10, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell12, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell14, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell16, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell18, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell22, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell26, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell40, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell43, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2s.ipynb#cell19, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2s.ipynb#cell24, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2s.ipynb#cell26, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2s.ipynb#cell36, sources/nonlinear-solvers/kelley-notebooks/Images/A22.pdf, sources/nonlinear-solvers/kelley-notebooks/Images/A23.pdf, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell7]
---

## Statement

The move: **make each Newton step cheap by deliberately using a worse Jacobian** (factored once, every $m$ steps, by forward differences, in single precision) and predict the price from one error recursion: Jacobian error only slows the rate, function error only sets the floor where the iteration stagnates. If the Jacobian error is about the square root of the function error, you pay nothing visible.

Kelley's notation: standard assumptions as in [[newton-local-convergence]], $e=x-x^*$.

- **Theorem 1.2.** Let the standard assumptions hold, and let $\Delta(x)$ (matrix) and $\epsilon(x)$ (vector) satisfy $\|\Delta(x)\|<\delta_J$, $\|\epsilon(x)\|<\epsilon_F$ near $x^*$. If $x_0$ is near $x^*$ and $\delta_J,\epsilon_F$ are small, the iteration $x_{n+1}=x_n-(F'(x_n)+\Delta(x_n))^{-1}(F(x_n)+\epsilon(x_n))$ is defined and
$$\boxed{\|e_{n+1}\|\le\bar K\big(\|e_n\|^2+\|\Delta(x_n)\|\,\|e_n\|+\|\epsilon(x_n)\|\big)}$$
- **Corollary 1.3.** If $\delta_J=O(\sqrt{\epsilon_F})$ then $\|e_{n+1}\|=O(\|e_n\|^2+\epsilon_F)$.
- **Rates of the classical variants** (§1.3, §2.4): chord ($\Delta_n=O(\|e_0\|)$) is q-linear with q-factor proportional to $\|e_0\|$; Shamanskii (refactor every $m$ steps) has q-order $m+1$ per refactorization; scalar secant ($\Delta_n=O(\|e_{n-1}\|)$) is q-superlinear.

Read it as: three terms, three meanings. $\|e\|^2$ is Newton. $\|\Delta\|\|e\|$ is a *linear* term: a stale or approximate Jacobian degrades quadratic to linear (or superlinear if $\Delta\to0$), but never stops convergence. $\|\epsilon\|$ is a *constant* term: you cannot get the error below the accuracy with which you evaluate $F$, which is why Newton stagnates at roundoff.

## Why it works

1. **Theorem 1.2** (Kelley states it without proof; one-line proof taught directly). Write $\tilde J=F'(x)+\Delta$. Then
$$e_+=e-\tilde J^{-1}(F+\epsilon)=\tilde J^{-1}\big[(F'(x)e-F(x))+\Delta e-\epsilon\big].$$
Taylor about $x$: $0=F(x^*)=F(x)-F'(x)e+O(\gamma\|e\|^2)$, so $\|F'(x)e-F(x)\|\le\gamma\|e\|^2/2$. For $x$ near $x^*$ and $\delta_J$ small, $\|\tilde J^{-1}\|\le2\|F'(x^*)^{-1}\|$ (Banach lemma). Collect constants into $\bar K$.
2. **Corollary 1.3** is AM-GM: $\|\Delta\|\|e\|\le C\sqrt{\epsilon_F}\|e\|\le\frac C2(\|e\|^2+\epsilon_F)$, so the middle term is absorbed by the other two.
3. **Chord** (taught directly). $\Delta_n=F'(x_0)-F'(x_n)$, $\|\Delta_n\|\le\gamma(\|e_0\|+\|e_n\|)\le2\gamma\|e_0\|$, so $\|e_{n+1}\|\le\bar K(\|e_n\|+2\gamma\|e_0\|)\|e_n\|$: q-linear with factor $O(\|e_0\|)$. Equivalently, chord is Picard iteration on $G(x)=x-F'(x_0)^{-1}F(x)$, with $\|G'(x^*)\|=\|I-F'(x_0)^{-1}F'(x^*)\|=O(\|e_0\|)$ (Cor 4.5; [[contraction-mapping]]).
4. **Shamanskii, q-order $m+1$** (taught directly). Within one cycle starting at $x_0$, every sub-step has $\|\Delta_j\|\le2\gamma\|e_0\|$, so $\|e_{j+1}\|\le C\|e_0\|\|e_j\|$ (the $\|e_j\|^2$ term is smaller). After $m$ sub-steps $\|e_m\|\le C^m\|e_0\|^{m+1}$. $m=1$ is Newton.
5. **Secant, order $(1+\sqrt5)/2$** (taught directly). In 1-D, $\Delta_n=O(\|e_{n-1}\|)$ gives $|e_{n+1}|\approx C|e_n||e_{n-1}|$; trying $|e_{n+1}|\sim|e_n|^p$ gives $p=1+1/p$, $p=(1+\sqrt5)/2$.
6. **Forward-difference Jacobian** (§2.3; error analysis taught directly). Column $j$ is $(F(x+he_j)-F(x))/h$ with $h=\|x\|\,dx$ ($h=dx$ if $x=0$), $dx\approx\sqrt{\text{error in }F}$, default $10^{-7}$; cost $N$ evaluations of $F$. Truncation error is $O(h)$ and the evaluation error is amplified to $O(\epsilon_F/h)$; balancing gives $h\sim\sqrt{\epsilon_F}$ and $\|\Delta\|=O(\sqrt{\epsilon_F})$, which is exactly Corollary 1.3's hypothesis. Scaling by $\|x\|$ perturbs the right low-order bits of $x$.
7. **Single-precision Jacobian** is the same corollary: single-precision unit roundoff is about the square root of double-precision roundoff, so storing and factoring $F'$ in Float32 is a $\delta_J=O(\sqrt{\epsilon_F})$ perturbation, for half the LU cost and storage (§1.2.1, §2.1).

**Worked example (computed here).** Chord on $f(x)=x^2-2$ from $x_0=1.5$, so $f'(x_0)=3$, $x^*=1.41421356$, $e_0=0.08578644$. Since $f(x^*+e)=2x^*e+e^2$, the chord step gives $e_{n+1}=e_n\big(1-(2x^*+e_n)/3\big)$:
- $e_1=e_0(1-2.91421356/3)=0.0285955\,e_0=0.00245311$ (check: $x_1=1.5-0.25/3=1.41666667$);
- $e_2=e_1(1-2.83088023/3)=0.0563733\,e_1=0.00013829$;
- the factor tends to $1-2x^*/3=2e_0/3=0.0571910$: q-linear, with q-factor proportional to $\|e_0\|$, exactly what Theorem 1.2 predicts with $\Delta_n=O(\|e_0\|)$.

## Variants and scaling up

- **Stagnation** is all but certain in floating point; it is benign when $F'(x^*)$ is well conditioned (the result is as accurate as $F$). Example: Newton on $\tan x-x$, $x_0=4.5$, goes $1.4\times10^{-1},4.1\times10^{-3},4.0\times10^{-6},5.6\times10^{-12}$ (the exponent roughly doubles) and then sticks at $|f|=8.9\times10^{-16}$ (Table 1.1, §1.2.1).
- **Reading residual plots** (§1.3): a straight line on a semilog plot with slope about $\log\rho$ is q-linear with q-factor $\rho$; a concave-down curve is superlinear.
- **Jacobian refresh rules** in `nsol`: default `sham=5`; refresh when the line search was active or the residual reduction ratio exceeds `resdec=0.1`; `sham=Inf` (only refresh on slow progress) is Kelley's favourite (§2.5, §2.7, §2.8).
- **Centered differences** are not worth twice the cost for the nonlinear iteration; the **complex step** $\mathrm{Im}\,F(x+ihu)/h=F'(x)u+O(h^2)$ gives second-order accuracy from one complex evaluation, if $F$ accepts complex input (§2.5.2). AD gives exact Jacobians ([[implicit-differentiation]] territory).
- **Sparse differencing** (vocabulary): group structurally orthogonal columns (Curtis-Powell-Reid, Coleman-Moré colouring) so one extra $F$-evaluation gives several columns (§2.5.4).
- **Mixed precision fails when $\kappa(F')$ is large**: for the two-point BVP at $N=10^5$, $\kappa(F')=O(N)$ and the single-precision solve visibly changes the iteration, with no speed benefit since the banded solve is $O(N)$ (§2.8.3).
- **Newton inside stiff time stepping** (§2.7.4): each implicit-Euler step solves $F(w)=w-u^{n-1}-\delta_tG(w)=0$ with a chord iteration, predictor initial iterate $u^{n-1}$ or $2u^{n-1}-u^{n-2}$, small-step termination, and a Jacobian reused across steps; a good initial iterate is what makes the chord method safe ([[ode-stability-regions-stiffness]]).
- **Singular root**: $f(x)=x^2$ gives $x_+=x/2$, q-linear with factor $1/2$; the step $x_+=x-2f/f'$ restores fast convergence (§1.9, §1.11 project).
- **Nested iteration / grid sequencing** (vocabulary): solve on a coarse mesh, interpolate as the initial iterate on the fine mesh, so chord-like methods start inside the local basin (§1.8, §2.9 project).
- **Approximate Jacobians and globalization do not mix far from the root**: a poor Jacobian gives a direction the line search may reject (§1.6.2, §2.5.1), see [[line-search-globalization]]. Treat chord and Shamanskii as local methods switched on after Newton-Armijo has done the global work.

## Recognition

- "Factor once and reuse", "update the Jacobian every few steps", "difference Jacobian", "Jacobian in single precision": all are $\Delta\neq0$; read the rate off the middle term.
- Newton stalls at $10^{-15}$ or at the accuracy of a table lookup / inner solver: the $\|\epsilon\|$ term, not a bug.
- Choosing a difference increment: $h\approx\sqrt{\text{error in }F}$, scaled by $\|x\|$.
- An implicit time step or a continuation step with a good predictor: chord is attractive because the initial iterate is good.

## Applications

- **Standard assumptions, Theorem 1.1, stagnation (Table 1.1), Theorem 1.2, Corollary 1.3**, the forward-difference and single-precision examples (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell9, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell11).
- **Chord, secant and q-order definitions; Fig 1.3 (Newton vs chord vs secant on $\tan x-x$, secant halts by division by zero at iteration 6)** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell13).
- **Termination: small-step tests** $\|s_n\|^2/\|s_{n-1}\|<\tau$ (superlinear) and $\|s_n\|\le\tau(1-\rho)/\rho$ with an overestimated $\rho$ (linear) (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell16).
- **Algorithms chord (2.2) and shamanskii (2.3), q-order $m+1$** (sources/nonlinear-solvers/kelley-notebooks/Images/A22.pdf, sources/nonlinear-solvers/kelley-notebooks/Images/A23.pdf, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell12).
- **Forward-difference Jacobian with scaled increment, cost $N$ evaluations** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell10); centered differences, complex step, AD (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell18).
- **Mixed precision halves the LU cost** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell6); H-equation benchmark: `sham=5` + analytic Jacobian + single precision is 19 times faster than Newton + difference Jacobian + double (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2s.ipynb#cell24, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2s.ipynb#cell26); fails to help on the BVP with $\kappa=O(N)$ (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2s.ipynb#cell36).
- **Refresh rules** `sham`, `resdec` (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell14, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell26, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2s.ipynb#cell19).
- **Convection-diffusion: Shamanskii ($m=5$) factors the sparse Jacobian twice and needs only two more iterations than Newton** (Fig 2.6) (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell43).
- **Sparse Jacobians: pivoting, fill-in, sparse differencing** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell22; [[sparse-direct-fill-in]]).
- **Backward Euler for $u_t=u_{xx}+\lambda\sin u$ with a chord iteration per time step**, $\delta_t=0.01$, $\delta_x=1/64$ (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell40).
- **Initial iterates, predictors and nested iteration** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell32).
- **Singular Jacobian at the root, $x^2=0$**, q-factor $1/2$; project with $x_+=x-2f/f'$ (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell33, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1s.ipynb#cell56) [project, no official solution].
- **Chord as Picard with an approximate inverse** (Cor 4.5) (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell7).

Note (errata): §2.7.4 (cell 40) writes the backward-Euler residual for $u_t=u_{xx}+\lambda\sin u$ as $w_i-u_i^{n-1}+\delta_t(\lambda\sin w_i+(D_2w)_i)$ with $D_2=\mathrm{tridiag}(1,-2,1)$; consistent with its own general form $F(w)=w-u^{n-1}-\delta_tG(w)$ it should read $w-u^{n-1}-\delta_t(\lambda\sin w+D_2w/\delta_x^2)$. §1.3 says the systems generalisation of the secant method is discussed "in Chapter 5"; the book does not cover it (§1.8 says quasi-Newton methods are omitted; see [[broyden-secant]]). §1.9's "Slow Convergence" cites "Theorem 1.3", meaning Theorem 1.4. §2.5.1 (notebook) says the Jacobian is refreshed if "the line search is activated", the print page says "fails".

## Facets

- statement
- derivation
- recognition
- applications
- perturbed-newton-recursion
- jacobian-error-slows-rate
- function-error-sets-floor
- sqrt-eps-rule-amgm
- chord-linear-rate-proportional-to-e0
- chord-as-picard
- shamanskii-order-m-plus-1
- secant-golden-ratio
- jacobian-refresh-rules
- fd-jacobian-increment-scaling
- complex-step
- mixed-precision-jacobian
- mixed-precision-fails-ill-conditioned
- stagnation
- semilog-plot-reading
- small-step-termination
- singular-root-linear-convergence
- newton-inside-implicit-time-step
- sparse-differencing-colouring (vocab)
- nested-iteration-grid-sequencing (vocab)

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
