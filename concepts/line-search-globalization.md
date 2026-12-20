---
id: line-search-globalization
title: Globalizing Newton: Armijo line search on the residual norm
areas: [nonlinear-solvers]
prereqs: [inexact-newton-forcing, newton-local-convergence]
confusable: [pseudo-transient-continuation, natural-monotonicity-damping, descent-lemma-rate-hierarchy]
shares_idea: [descent-lemma-rate-hierarchy, ccsa-conservative-approximation]
sources: [sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell8, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell18, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell20, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell22, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell23, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell26, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell33, sources/nonlinear-solvers/kelley-notebooks/Images/Alg1dot1.png, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell14, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell28, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell37, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell40, sources/nonlinear-solvers/SIAMFANLEquations/src/Tools/armijo.jl, sources/C6.4/farrell-notes.pdf#p98, sources/C6.4/farrell-notes.pdf#p103, sources/18.335/lec30.pdf#p1, sources/18.335/lec30.pdf#p2, sources/inverse-problems/assignment2.pdf#p1]
---

## Statement

The move: **keep the Newton direction, shorten the step.** Far from a root the Newton direction $d$ still points the right way, but the full step can overshoot wildly. Accept $x+\lambda d$ only when the residual norm drops by a fixed small fraction of what the linear model promises, $\|F(x+\lambda d)\|<(1-\alpha\lambda)\|F(x)\|$, and cut $\lambda$ by a safeguarded factor in $[1/10,1/2]$ until it does. Near the root $\lambda=1$ is always accepted, so the local theory is untouched.

Kelley's Algorithm 1.1 (`nsolg`), the template for every solver in his Chapters 2-3: find $d$ with $\|F'(x)d+F(x)\|\le\eta\|F(x)\|$; set $\lambda=1$; while $\|F(x+\lambda d)\|>(1-\alpha\lambda)\|F(x)\|$, set $\lambda\leftarrow\sigma\lambda$ with $\sigma\in[1/10,1/2]$ from a polynomial model of $\|F(x+\lambda d)\|^2$; then $x\leftarrow x+\lambda d$. $\alpha=10^{-4}$.

- **Theorem 1.5.** Let $F$ be Lipschitz continuously differentiable, $\alpha\in(0,1)$, $\{\eta_n\}\subset(0,\bar\eta]\subset(0,1-\alpha)$, and suppose $\{x_n\}$ and $\{\|F'(x_n)^{-1}\|\}$ are bounded. Then $x_n\to x^*$, a root where the standard assumptions hold; full steps are taken for $n$ large; and the final phase is the local inexact Newton behaviour (Theorem 1.4).
- **The trichotomy** (§1.6.1): for smooth $F$, Newton-Armijo either converges to a root with the standard assumptions, or $\{x_n\}$ is unbounded, or $\limsup\|F'(x_n)^{-1}\|=\infty$.
- **Engine** (taught directly; Kelley states Thm 1.5 without proof):
$$\boxed{\|F(x+\lambda d)\|\le\big(1-\lambda(1-\eta)\big)\|F(x)\|+\tfrac{\gamma}{2}\lambda^2\|d\|^2\ \Longrightarrow\ \text{sufficient decrease for all }\lambda\le\frac{2(1-\eta-\alpha)\|F(x)\|}{\gamma\|d\|^2}}$$

Read it as: the linear model promises a reduction proportional to $\lambda(1-\eta)$; nonlinearity costs at most a $\lambda^2$ term. For small enough $\lambda$ the promise wins, and the threshold stays bounded below as long as $F'^{-1}$ and $F$ stay bounded, which is why the only ways to fail are blow-up or a singular Jacobian.

## Why it works

1. **The linear model decreases.** $F(x)+\lambda F'(x)d=(1-\lambda)F(x)+\lambda\big(F(x)+F'(x)d\big)$, so $\|F+\lambda F'd\|\le(1-\lambda)\|F\|+\lambda\eta\|F\|=(1-\lambda(1-\eta))\|F\|$.
2. **Nonlinearity is second order.** $F(x+\lambda d)-F(x)-\lambda F'(x)d=\int_0^\lambda\big(F'(x+td)-F'(x)\big)d\,dt$, of norm $\le\gamma\lambda^2\|d\|^2/2$. Adding gives the boxed inequality.
3. **When is it sufficient decrease?** Need $(1-\lambda(1-\eta))\|F\|+\frac\gamma2\lambda^2\|d\|^2\le(1-\alpha\lambda)\|F\|$, i.e. $\frac\gamma2\lambda\|d\|^2\le(1-\eta-\alpha)\|F\|$. This needs $\eta<1-\alpha$: that is where Thm 1.5's hypothesis $\bar\eta<1-\alpha$ comes from.
4. **The threshold is bounded below.** $\|d\|\le\|F'(x)^{-1}\|\big(\|F'd+F\|+\|F\|\big)\le(1+\eta)\|F'(x)^{-1}\|\|F(x)\|$, so the threshold is at least $\bar\lambda=\dfrac{2(1-\eta-\alpha)}{\gamma(1+\eta)^2\|F'(x)^{-1}\|^2\|F(x)\|}$. Backtracking by factors $\ge1/10$ accepts some $\lambda\ge\min(1,\bar\lambda/10)$.
5. **Global phase.** With $\|F'(x_n)^{-1}\|\le M$ and $\|F(x_n)\|\le\|F(x_0)\|$ (monotone), $\lambda_n\ge\lambda_{min}>0$, hence $\|F(x_{n+1})\|\le(1-\alpha\lambda_{min})\|F(x_n)\|$: geometric decrease to 0.
6. **Local phase.** As $\|F(x_n)\|\to0$, $\bar\lambda\to\infty$, so $\lambda=1$ passes and Theorem 1.4 takes over. Bounded iterates have a limit point $x^*$ with $F(x^*)=0$ and $F'(x^*)$ nonsingular (bounded inverse), and the local theory makes the whole sequence converge.
7. **Why the Newton direction is a descent direction for the merit $\frac12\|F\|^2$**: its gradient is $F'^TF$, and $(F'^TF)^Td=F^TF'd=-\|F\|^2<0$ for the exact Newton direction (and $\le-(1-\eta)\|F\|^2$ for an inexact one). A poor Jacobian breaks this, which is the warning in §1.6.2.
8. **Parabolic backtracking** (§1.6; `parab3p`). First failure: halve. Then fit $p(\lambda)$ to $\phi(\lambda)=\|F(x+\lambda d)\|^2$ at $0$ and the two most recent $\lambda$'s; if the fit has negative curvature take $\lambda=0.1\lambda_c$, otherwise minimise it and clamp to $[0.1\lambda_c,0.5\lambda_c]$. Squaring the norm makes $\phi$ smooth enough to model by a quadratic.

**Worked example (Kelley's data, Armijo arithmetic computed here).** $f=\arctan$, $x_0=10$. Plain Newton: $s=-f/f'\approx-1.5/0.01\approx-150$; iterates $10,-138,2.9\times10^4,-1.5\times10^9,9.9\times10^{17}$ (right direction, ever larger overshoot). Armijo with pure halving: $f(10)=1.47113$, $d=-1.47113\cdot101=-148.58$.
- $\lambda=1$: $x=-138.6$, $|f|=1.5636$, rejected.
- $\lambda=1/2$: $x=-64.3$, $|f|=1.5552$, rejected.
- $\lambda=1/4$: $x=-27.1$, $|f|=1.5340$, rejected.
- $\lambda=1/8$: $x=-8.57$, $|f|=1.4547<(1-\alpha/8)\,1.47113$, accepted ($m=3$).
The iterate crossed the root but reduced $|f|$, and later steps are full Newton steps.

## Variants and scaling up

- **Trust region** (vocabulary in Kelley: Powell dogleg; MINPACK's globalization; used more in optimization). 18.335 adds the spherical trust-region subproblem and generic loop ([[ccsa-conservative-approximation]] is the conservative-model cousin).
- **Optimization line searches** (contrast, [[descent-lemma-rate-hierarchy]]): Armijo there is $f(x+\alpha p)\le f(x)+c_1\alpha\nabla f^Tp$ on the objective, usually with the curvature (Wolfe) condition $c_2=0.9$, $c_1=10^{-4}$ (18.335 lec30). Newton-Armijo for equations uses the merit $\|F\|$ and the factor $(1-\alpha\lambda)$, with no curvature condition.
- **Affine invariance is lost.** Newton's steps are unchanged by $F\to AF$, but the test on $\|F\|$ is not: rescaling equations changes which $\lambda$ is accepted. Deuflhard's natural monotonicity test fixes this ([[natural-monotonicity-damping]]); Farrell's notes make the same point (residual norms can be made anything by a clever $A$). It also explains why nonlinear left preconditioning ($F\to PF$, same Newton steps) changes line-search behaviour in Fig 3.3.
- **Alternatives when Armijo fails**: pseudo-transient continuation (dynamically stable roots, [[pseudo-transient-continuation]]), homotopy / continuation ([[continuation-homotopy]]).
- **Failure signatures** (§1.9): $f=x^2+1$ (no root) converges to the minimiser of $|f|$; $f=e^{-x}$ diverges; a line search that drives $\lambda\to0$ with $F'$ not singular means a poor direction (bad Jacobian, loss of orthogonality in GMRES, too large $\eta$).
- **Damped Newton in optimization courses**: 6.7220's self-concordant damped step $1/(1+\lambda(x))$ is a fixed step rule from a different (affine-invariant) theory, see [[self-concordance]].

## Recognition

- Newton diverges or oscillates from a poor initial iterate, but the direction looks right: add a line search before anything fancier.
- A convergence proof for Newton from any start: look for bounded iterates and bounded $\|F'^{-1}\|$, then the trichotomy.
- The iteration "converges" with tiny steps but $\|F\|$ is not small: stagnation at a local minimum of $\|F\|$ where $F'$ is singular. Always check $\|F\|$, not just the step.
- The line search activates often with a chord or difference Jacobian far from the root: refresh the Jacobian.

## Applications

- **Step-length control is essential; do not write a solver without it** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell8).
- **atan from $x_0=10$, Newton direction vs step, sufficient decrease, Armijo rule (Fig 1.4)** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell18).
- **Parabolic line search, safeguard $[1/10,1/2]$, three-point parabola, fewer function evaluations (Fig 1.5)** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell20); code: `armijosc`, `parab3p` with `sigma0=.1`, `sigma1=.5`, negative-curvature check, and Kelley's note that his old MATLAB version got that case wrong (sources/nonlinear-solvers/SIAMFANLEquations/src/Tools/armijo.jl).
- **Algorithm nsolg (Alg 1.1), Theorem 1.5, the trichotomy, trust region / Ψtc / homotopy as alternatives** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell22, sources/nonlinear-solvers/kelley-notebooks/Images/Alg1dot1.png).
- **Warning: global theory needs an accurate Jacobian; chord or secant far from the root may fail; directional differences in natural directions are usually accurate** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell23).
- **Ψtc lets $\|F\|$ increase on purpose; insisting on decrease can converge to an unstable steady state or stagnate at a local minimum of $\|F\|$** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell26).
- **Failure catalogue: no solution, singular Jacobian, line-search failure, difference increment** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell33).
- **2-D example $F=(x_1^2+x_2^2-2,\ e^{x_1-1}+x_2^2-2)$**: from $(2,0.5)$ two step reductions then full steps; from $(3,5)$ stagnation near the $x_1$-axis where $F'$ is singular, converging but not to a root (Fig 2.1) (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell28).
- **Approximate Jacobians: refresh when the line search activates** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell14).
- **Large forcing term makes the line search work harder; left preconditioning keeps the iteration in the line search** (Figs 3.2-3.3) (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell37, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell40).
- **FEM Newton damping $u_{n+1}=u_n+\mu\,\delta u$, small $\mu$ far away and $\mu=1$ near the root; affine covariance is what sensible globalization should respect** (sources/C6.4/farrell-notes.pdf#p103, sources/C6.4/farrell-notes.pdf#p98).
- **Line searches and Wolfe conditions for quasi-Newton optimization** (sources/18.335/lec30.pdf#p1, sources/18.335/lec30.pdf#p2).
- **Newton with and without line search on $f=-\cos x\cos(y/10)$** [assignment]: with an exact line search Newton converges to the minimum only from points where the Hessian is positive definite, without it the radius is smaller still; no official solution (sources/inverse-problems/assignment2.pdf#p1).

Note (errata): Kelley's §1.9 "Failure to Converge" says the theory "as stated in Theorem 1.4" implies the trichotomy; it is Theorem 1.5 (§1.6.1 likewise says "Theorem 1.4 states this precisely" just before stating Theorem 1.5). Kelley's package comment: his old MATLAB `parab3p` handled the negative-curvature case wrongly.

## Facets

- statement
- derivation
- recognition
- applications
- direction-vs-step
- sufficient-decrease
- alpha-1e-4
- linear-model-decrease-1-minus-lambda-1-minus-eta
- lambda-lower-bound
- eta-bar-below-1-minus-alpha
- global-trichotomy
- full-steps-eventually
- newton-direction-descends-norm-F
- backtracking-safeguards
- three-point-parabola
- negative-curvature-check
- local-min-of-norm-F-trap
- check-F-not-just-step
- not-affine-invariant
- trust-region-dogleg (vocab)
- wolfe-conditions-optimization-contrast

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
