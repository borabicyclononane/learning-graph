---
id: continuation-homotopy
title: Continuation: natural-parameter and pseudo-arclength path following through folds
areas: [nonlinear-solvers]
prereqs: [newton-local-convergence, implicit-differentiation]
confusable: [pseudo-transient-continuation, natural-monotonicity-damping]
shares_idea: [pseudo-transient-continuation, natural-monotonicity-damping, interior-point-barrier, implicit-differentiation, gaussian-elimination-schur, affine-invariant-newton]
sources: [sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell13, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell14, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell15, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell16, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell19, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell45, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p9, sources/C6.4/farrell-notes.pdf#p93, sources/C6.4/farrell-notes.pdf#p103]
---

## Statement

The move: **to follow solutions of $F(x,\lambda)=0$ as a parameter moves (or to reach a hard problem from an easy one), trace the solution arc: predict along its tangent, correct with Newton, and parametrize the arc by (pseudo-)arclength instead of by $\lambda$ so that turning points do not stop you.**

Kelley, Ch5 section 5.2 (NB/SIAMFANLCh5.ipynb cells 13-16). The object is the solution arc $\{(x(\lambda),\lambda):F(x(\lambda),\lambda)=0\}$.

- **Natural parameter continuation** (Algorithm 5.1, `ParamCont`): increment $\lambda$ by $d_\lambda$, solve for $x$ by any iterative method, initial iterate = a predictor. With two solutions in hand, Kelley uses the linear (secant) predictor $x_0(\lambda+d_\lambda)=2x(\lambda)-x(\lambda-d_\lambda)$. It cannot pass a fold: it must fail once $\lambda$ exceeds the fold value because no solution exists there (cell 15).
- **Regular arc.** The arc is regular if $\mathrm{Rank}[F'_x,F'_\lambda]=N$ along it. Lemma (Keller, Lemma 4.2 as quoted by Kelley): this holds iff either $F'_x$ is nonsingular, or $\dim\mathcal N(F'_x)=1$ and $F'_\lambda\notin\mathcal R(F'_x)$ (the **simple fold**).
- **Pseudo-arclength continuation.** Introduce an arc parameter $s$ and solve, for $(x(s+ds),\lambda(s+ds))$, the augmented system
$$\hat F(x,\lambda,s)=\begin{pmatrix}F(x,\lambda)\\ N(x,\lambda,s)\end{pmatrix}=0,\qquad N=\nu\,\dot x(s)^T(x-x(s))+\dot\lambda(s)(\lambda-\lambda(s))-ds,$$
with $\dot x,\dot\lambda$ cheap approximations of $dx/ds,d\lambda/ds$ (difference quotients of the last two points). The Jacobian of the augmented system is the **bordered matrix**
$$\boxed{\hat F'=\begin{pmatrix}F'_x&F'_\lambda\\ \nu\dot x^T&\dot\lambda\end{pmatrix}}$$
which is nonsingular on a regular arc, even at a simple fold where $F'_x$ is singular (Keller Lemma 4.9, cell 16). $\nu$ weights $x$ against $\lambda$ ($\nu=100/N$, $ds=1/100$ for the $H$-equation).

Read it as: the extra equation is a hyperplane orthogonal to the predicted tangent at distance $ds$; the path is cut by a plane instead of by the line $\lambda=$ const, and a plane can cut a curve that turns back in $\lambda$.

## Why it works

1. **Why natural continuation fails (cells 14-15).** For the $H$-equation, averaging the two forms of the equation gives $\|H\|_1=1+\tfrac c4\|H\|_1^2$, so $\|H\|_1=(1\pm\sqrt{1-c})/(c/2)$: two branches for $0<c<1$, none for $c>1$, meeting at the fold $c=1$ where $F'$ is singular. Starting from $c_0=0$, $H\equiv1$, the corrector must fail as soon as $c+d_c>1$. The arc itself continues, turning back into the upper branch.
2. **Bordering removes the singularity (Keller).** If $F'_x$ is singular with a one-dimensional null space and $F'_\lambda\notin\mathcal R(F'_x)$, then the first $N$ rows of $\hat F'$ have rank $N$ (the extra column $F'_\lambda$ supplies the missing direction), and the last row $(\nu\dot x^T,\dot\lambda)$ is nonzero and not in their span because it is aligned with the tangent, which is the null direction of the first $N$ rows (taught directly; Keller's proof is quoted in cell 16 without being reproduced).
3. **The tangent is implicit differentiation (taught directly).** Differentiating $F(x(s),\lambda(s))=0$ gives $F'_x\dot x+F'_\lambda\dot\lambda=0$, i.e. $\dot x=-F'_x{}^{-1}F'_\lambda\,\dot\lambda$ where $F'_x$ is invertible: the same linear solve as in [[implicit-differentiation]], normalized by $\|\dot x\|^2+\dot\lambda^2=1$. Predictor and corrector are Euler step plus Newton: the corrector contracts quadratically if the predictor is good enough ([[newton-local-convergence]]).
4. **Linear solves.** The bordered system can be solved by block elimination: solve $F'_xy=-F$, $F'_xz=-F'_\lambda$ and set $\delta\lambda$ from the scalar pivot $\dot\lambda-\nu\dot x^Tz$ (a Schur complement, [[gaussian-elimination-schur]], taught directly; fails exactly where $F'_x$ is singular). Kelley instead applies `nsoli` (Newton-GMRES, [[newton-krylov-jfnk]]) to the augmented system to avoid forming $F'$ (cell 16).

**Worked example (computed here).** $F(x,\lambda)=x^2+\lambda-1$. Solutions $x=\pm\sqrt{1-\lambda}$, a fold at $(0,1)$, $F'_x=2x$, $F'_\lambda=1$. At the fold $F'_x=0$ is singular but $F'_\lambda=1\notin\mathcal R(F'_x)=\{0\}$, so it is a simple fold; the tangent is $(\dot x,\dot\lambda)=(\mp1,0)$ and $\hat F'=\begin{pmatrix}0&1\\ \dot x&0\end{pmatrix}$ has $\det=-\dot x=\pm1\ne0$ (take $\nu=1$). Natural continuation in $\lambda$ stops at $\lambda=1$. Now one pseudo-arclength step from $(x,\lambda)=(0.6,0.64)$ (on the arc), orientation toward the fold: tangent $(\dot x,\dot\lambda)=(-0.6402,0.7682)$ (from $1.2\dot x+\dot\lambda=0$ and unit length). With $ds=0.2$ the predictor is $(0.4720,0.7936)$ with $F=0.0164$. One Newton step on $(F,N)$ with the bordered matrix $\begin{pmatrix}0.944&1\\-0.6402&0.7682\end{pmatrix}$ gives $(0.4627,0.7860)$ with $F\approx9\times10^{-5}$ (quadratic reduction) and $N=0$.

## Variants and scaling up

- **Choosing $\nu$, $ds$, predictor.** Larger $ds$ or a poor predictor makes the corrector fail (Kelley's $H$-equation run uses fixed $ds=1/100$ until the predictor no longer gives an initial iterate from which `nsoli` converges in 20 iterations; a smaller $ds$ or a higher-order predictor extends the run). Practical codes adapt $ds$ from the corrector's iteration count or contraction rate (taught directly: e.g. shrink after a slow or failed correction, grow after fast convergence; Deuflhard's affine-covariant step rule bounds the step through the contraction factor of the first corrector step).
- **Tangent orientation.** Choose the sign of $(\dot x,\dot\lambda)$ so that the arc is traversed in one direction (positive inner product with the previous tangent), else the method turns around.
- **Newton homotopy / Davidenko path (taught directly).** Embed $F(x)=0$ as $H(x,\lambda)=F(x)-(1-\lambda)F(x^0)$; the path satisfies $F'(x)\dot x=-F(x^0)$, equivalently the Davidenko ODE $\dot x=-F'(x)^{-1}F(x)$ in a rescaled parameter, and explicit Euler on it is damped Newton ([[natural-monotonicity-damping]]). Relation to [[pseudo-transient-continuation]]: $\Psi$tc marches pseudo-*time* on $\dot x=-F(x)$ to one steady state, it does not follow a family in a physical parameter.
- **Vocabulary only.** A **simple fold** (turning point) is $\dim\mathcal N(F'_x)=1$, $F'_\lambda\notin\mathcal R(F'_x)$ and the arc stays regular. A **bifurcation** (pitchfork, as for $x^3-\lambda x$ or the buckling beam with $\lambda_c=\pi^2$) has $F'_\lambda\in\mathcal R(F'_x)$ and crossing arcs; detecting and switching branches is beyond Kelley's book, which points to BifurcationKit.jl (cells 13, 19). Polynomial homotopy methods (Bertini, HomotopyContinuation.jl) find all roots.
- **Interior-point methods are continuation (6.7220 lec25 §7.2, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p9; the "continuation" reading is taught directly).** The central path $\{x(\eta)\}$ is followed in the barrier parameter $\eta$ by Newton corrections with a step rule $\eta_{k+1}=(1+\tfrac1{8\sqrt\nu})\eta_k$; see [[interior-point-barrier]].

## Recognition

- A solver fails to converge from a given initial guess, but an easy version of the problem is available: homotopy $G(x,\lambda)=(1-\lambda)G_0(x)+\lambda F(x)$.
- You want the solution as a function of a parameter, or all solutions up to a parameter value, and the solution count changes (fold) or $F'_x$ becomes singular at some parameter value: use arclength, not the parameter.
- The residual of a Newton solve for the next parameter value stalls just as a parameter approaches a critical value (limit load, critical coupling $c=1$, Bratu's fold): the arc is turning.
- "Solve a sequence of easier problems, each warm-started from the last" in training (penalty / coefficient curricula) is continuation in a coefficient.

## Applications

- $H$-equation: structure of the two branches, the fold at $c=1$ with eigenfunction $\mu H(\mu)$ (taught directly beyond the notebook), natural continuation failing at $c=1$, regular-arc lemma, pseudo-arclength run on the upper branch with $\nu=100/N$, $ds=1/100$ (NB/SIAMFANLCh5.ipynb cells 13-16) [Kelley notebook, no official solution].
- Pitchfork examples: the cubic $x^3-\lambda x$ (Ch1) and the buckling beam (Ch2-3) as bifurcation diagrams (NB/SIAMFANLCh5.ipynb cell 13; NB/SIAMFANLCh1s.ipynb cells 45-47).
- Project: explore the $H$-equation and the buckling beam with BifurcationKit.jl (NB/SIAMFANLCh5.ipynb cell 19) [project].
- Fold of the Bratu problem: solutions only for $\lambda\le\lambda^*\approx3.5138$ (12.0.2) (sources/C6.4/farrell-notes.pdf#p93; see [[newton-kantorovich]] for the min/max erratum), and globalisation of Newton by continuation, "the computation of the bifurcation diagram of $F:V\times\mathbb R$" (§12.7, (12.7.3)) (sources/C6.4/farrell-notes.pdf#p103).
- Interior-point path following and its $\sqrt\nu$ step rule (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf p9-p10; sources/6.7220/rec12-sol.pdf p3 Ex 3.1(d); [[interior-point-barrier]]).
- Exercise: for $F=x^2+\lambda-1$ compute the tangent at $(0.6,0.64)$ and show $\det\hat F'\neq0$ at the fold while $\det F'_x=0$ [exercise, worked above].

Note (errata): Kelley Ch5 section 5.2.1 says the arc is singular "only if 0 is an eigenvector"; it should say eigenvalue. The displayed bordered Jacobian in section 5.2.3 omits the factor $\nu$ in its last row (the normalization equation $N$ has it); the version above includes it. Keller's *Lectures on Numerical Methods in Bifurcation Problems* (TIFR 1987) and Deuflhard's step-size theory were not read directly; the tangent, bordering and step-size remarks outside Kelley's notebook are labelled "taught directly".

## Facets

- statement
- derivation
- recognition
- applications
- embedding-homotopy
- natural-parameter-continuation
- secant-predictor
- tangent-predictor-implicit-diff
- newton-corrector
- regular-arc-rank-condition
- simple-fold-definition
- pseudo-arclength-constraint
- bordered-jacobian-nonsingular-at-fold
- bordering-algorithm-schur
- tangent-orientation
- newton-homotopy-davidenko
- euler-on-davidenko-is-newton
- step-size-from-contraction
- ipm-as-path-following
- fold-vs-bifurcation-vocab

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
