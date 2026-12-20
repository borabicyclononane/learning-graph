---
id: natural-monotonicity-damping
title: Error-oriented global Newton: natural monotonicity test and adaptive damping
areas: [nonlinear-solvers]
prereqs: [line-search-globalization, affine-invariant-newton]
confusable: [line-search-globalization, pseudo-transient-continuation]
shares_idea: [continuation-homotopy, preconditioning, self-concordance, pseudo-transient-continuation]
sources: [sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell17, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell39, Deuflhard, Newton Methods for Nonlinear Problems (SSCM 35), ch. 3 (taught directly, see Note), Bock-Kostina-Schloeder, On the role of natural level functions to achieve global convergence for damped Newton methods (2000) (taught directly, see Note)]
---

## Statement

Builds on: [[line-search-globalization]] (damped Newton $x+\lambda s$ with $\lambda$ chosen by a test) and [[affine-invariant-newton]] (the Kantorovich quantity $h_k$ and the simplified correction). This is the same damped step with a different test quantity.

The move: **globalize Newton without changing its direction, but test progress with the Newton correction instead of the residual.** For the damped step $x^k+\lambda\Delta x^k$, accept $\lambda$ only if the *simplified* correction $\overline{\Delta x}^{k+1}(\lambda)=-F'(x^k)^{-1}F(x^k+\lambda\Delta x^k)$ is shorter than $\|\Delta x^k\|$ (the **natural monotonicity test**), and choose $\lambda$ from the affine-covariant model of nonlinearity.

With $h_k=\omega\|\Delta x^k\|$ as in [[affine-invariant-newton]] the model gives (taught directly, Deuflhard / Bock-Kostina-Schloeder as I recall them, not re-read)

$$\|\overline{\Delta x}^{k+1}(\lambda)\|\le\Big(1-\lambda+\tfrac12\lambda^2h_k\Big)\|\Delta x^k\|,\qquad\boxed{\lambda_k^{opt}=\min\Big(1,\frac1{h_k}\Big)}$$

Full steps when $h_k<1$; otherwise contraction factor $1-\frac1{2h_k}$. Reading the bound backwards at a trial step gives an estimate of the unknown $h_k$:
$$[h_k]=\frac{2\,\|\overline{\Delta x}^{k+1}-(1-\lambda)\Delta x^k\|}{\lambda^2\|\Delta x^k\|}.$$

Read it as: the quantity being decreased is $\|F'(x^k)^{-1}F(x)\|$, the residual after *ideal left preconditioning* by the current Jacobian. Newton's direction is the steepest-descent direction of this "natural level function" at $x^k$, so a short enough step always decreases it, whatever the conditioning of $F'$.

## Why it works

1. **Why not decrease $\|F\|$?** Newton's direction is a descent direction for $\tfrac12\|AF(x)\|^2$ for every invertible $A$ (its directional derivative at $x^k$ is $-\|AF(x^k)\|^2$), but with $A=I$ the *angle* between $\Delta x$ and the steepest-descent direction can be nearly $90^\circ$ when $\kappa(F')$ is large (the cosine is $\frac{\|F\|^2}{\|F'^TF\|\,\|F'^{-1}F\|}\ge1/\kappa(F')$, and this lower bound can be nearly attained), forcing tiny steps although the full Newton step is fine. The natural choice $A=F'(x^k)^{-1}$ makes Newton's direction the steepest descent direction itself, and it is affine invariant. The price: the level function changes at each iterate, so the classical descent proof does not apply directly (cycling is possible for general tests, hence the restricted test below).
2. **Expansion and bound (taught directly).** $F'(x^k)^{-1}F(x^k+\lambda\Delta x^k)=-(1-\lambda)\Delta x^k+F'(x^k)^{-1}\int_0^\lambda\big(F'(x^k+s\Delta x^k)-F'(x^k)\big)\Delta x^k\,ds$, since $F(x^k)+\lambda F'(x^k)\Delta x^k=(1-\lambda)F(x^k)$. The first term has norm $(1-\lambda)\|\Delta x^k\|$ and the second, by the affine-covariant Lipschitz condition, is at most $\tfrac12\lambda^2\omega\|\Delta x^k\|^2$. That is the stated bound.
3. **Minimizing over $\lambda$.** $q(\lambda)=1-\lambda+\tfrac12\lambda^2h$ has $q'=-1+\lambda h$, so the minimizer is $1/h$ if $h\ge1$ (value $1-\frac1{2h}<1$) and the endpoint $\lambda=1$ otherwise (value $\tfrac12h<1$ iff $h<2$).
4. **Predictor / corrector for $\lambda$ (taught directly).** Before the trial, predict $\lambda$ from the last step's data (a model of how $h$ changes between iterates). After the trial, compute $[h_k]$ from the formula above and the test; if the test fails, reject and set $\lambda\leftarrow\min(\lambda_{corrected},\lambda/2)$; if the correction suggests a much larger step ($\ge4\lambda$), retry with it. Stop with failure if $\lambda$ falls below a minimum, which signals a (nearly) singular Jacobian. A **restricted** test, $\|\overline{\Delta x}^{k+1}\|\le(1-\lambda/4)\|\Delta x^k\|$, prevents two-cycles and is what production codes use (NLEQ-ERR).
5. **Newton path (taught directly).** $\{x:F(x)=(1-\mu)F(x^0)\}$ is the Newton path; its tangent at $x^0$ is $\Delta x^0$ ("direction right, step possibly too long"); it solves the Davidenko ODE $\dot x=-F'(x)^{-1}F(x)$, and damped Newton is explicit Euler on it. This is the shared object with [[continuation-homotopy]].

**Worked example (computed here).** $F(x)=\arctan x$, $x^0=2$. $F=1.1071$, $F'=0.2$, $\Delta x^0=-5.5357$. Full Newton step: $x=-3.5357$, $F=-1.2952$, so $\overline{\Delta x}=1.2952/0.2=6.476>5.536$: the natural test fails (and the iteration would diverge, since $|\arctan x|$ grows with $|x|$ in the Newton map). Estimate $[h]=2\cdot6.476/5.536=2.34$, so $\lambda=1/[h]=0.427$. Trial: $x=2-0.427\cdot5.5357=-0.366$, $F=-0.351$, $\overline{\Delta x}=1.755$, ratio $\|\overline{\Delta x}\|/\|\Delta x^0\|=0.317<1$: accepted. From $x=-0.366$ full Newton steps converge (cubically, since $f''(0)=0$).

## Variants and scaling up

- **Residual-oriented twin (NLEQ-RES, taught directly).** Same template in the contravariant class: test $\|F(x^{k+1})\|\le\theta\|F(x^k)\|$ with a model-based $\lambda$ and pair it with GMRES inner solves. Kelley's Armijo test ([[line-search-globalization]]) is the plain version without the model-based $\lambda$.
- **Conjugate twin for convex minimization (taught directly, unverified formulas).** Test descent of $f$; the damped step $2/(1+\sqrt{1+2h})$ plays the role of the self-concordant damped Newton step $1/(1+\lambda(x))$ ([[self-concordance]]).
- **Trust region view.** The damping parameter plays the role of an adaptive trust-region radius (vocabulary only).
- **Cost versus basin.** Reported field experience: the error-oriented test gives the cleanest basins near the singular-Jacobian curve but costs more $F$-evaluations; it does not converge faster than residual-based damping on easy problems.
- **Differs from [[pseudo-transient-continuation]]:** both tame early Newton steps with an adaptive scalar, but damping shortens the step along a fixed direction to enforce monotone decrease, while $\Psi$tc changes the linearized equation (adds $\delta^{-1}V$) to follow dynamics to a *particular* steady state.

## Recognition

- Newton's method with line search fails or crawls although the full Newton step looks reasonable: ill-conditioned Jacobian, so residual descent is the wrong test.
- You are solving a PDE or a large system and want a globalization invariant to scaling of equations and unknowns.
- You can afford one extra solve with the existing factorization (the simplified correction costs a back-substitution) to monitor progress: error-oriented monotonicity test.

## Applications

- Damped Newton through the Armijo test on $\|F\|$, the baseline (NB/SIAMFANLCh1.ipynb cell 17; [[line-search-globalization]]).
- Left preconditioning changes which monitor sees progress: nonlinear left preconditioning $F\to PF$ keeps Newton's steps but changes the merit function (NB/SIAMFANLCh3.ipynb cells 39-41; [[preconditioning]]).
- Worked example above: $\arctan x$ from $x^0=2$, where undamped Newton diverges [exercise, worked here].
- Deuflhard's NLEQ-ERR / NLEQ-RES codes (NLEQ1) as the reference implementations; the global convergence theorem for the restricted test is in Deuflhard's book (taught directly; not read) [reference].
- A Rosenbrock-type 2-D system with $\kappa(F')\approx50$, $x^0=(50,1)$ where the full Newton step is fine but residual descent forces $\lambda\approx0.077$ (from Bock-Kostina-Schloeder as summarized in the U15 proposal; not verified).

Note (errata): The Deuflhard book (SSCM 35) and the Bock-Kostina-Schloeder paper were not read first-hand; the bound, $\lambda^{opt}$, the estimate $[h_k]$ and the algorithmic details are derived above from the Lipschitz condition (steps 2-3 are checked algebraically) and labelled "taught directly"; the $\arctan$ numbers are computed here. The "conjugate twin" formulas and the trust-region remark are unverified. U15 proposal notes that some equations in the Bock-Kostina-Schloeder extraction were garbled.

## Facets

- statement
- derivation
- recognition
- applications
- level-function-family
- residual-test-ill-conditioning
- natural-level-function
- newton-path-davidenko
- natural-monotonicity-test
- damping-bound-quadratic-in-lambda
- lambda-min-1-over-h
- prediction-strategy
- correction-strategy
- restricted-test-1-minus-lambda-over-4
- cycling-caveat
- nleq-res-twin
- affine-conjugate-damping
- damping-as-trust-region

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
