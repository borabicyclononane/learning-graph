---
id: affine-invariant-newton
title: Affine-invariant Newton analysis: constants in the problem's own norm
areas: [nonlinear-solvers]
prereqs: [newton-local-convergence, newton-kantorovich, self-concordance]
confusable: [newton-kantorovich, self-concordance]
shares_idea: [self-concordance, newton-kantorovich, conditioning-condition-number, preconditioning, broyden-secant]
sources: [sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p1-p10, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p5-p9, sources/6.7220/rec12-sol.pdf#p1-p3, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell39, Deuflhard, Newton Methods for Nonlinear Problems (SSCM 35) and Weiser-Schiela-Deuflhard, SINUM 42 (2005) (taught directly, see Note)]
---

## Statement

Builds on: [[newton-kantorovich]] (the Newton-Kantorovich convergence theorem) and [[self-concordance]] (Newton's method measured in the Hessian's own norm). This concept is the common idea behind both, taught as an extension of them: **measure the nonlinearity of $F$ only in quantities that Newton's method itself does not see.**

The move: Newton's iterates do not change if you replace $F$ by $AF$ for any invertible matrix $A$ (**affine covariance**), or change variables $x=By+b$ (**contravariance** of the iterates). A convergence theory should therefore not depend on constants (like $\|F'^{-1}\|$ and the Lipschitz constant of $F'$) that do change under these operations. Put $F'^{-1}$ inside the Lipschitz condition:

$$\|F'(z)^{-1}\big(F'(y)-F'(x)\big)v\|\le\omega\,\|y-x\|\,\|v\|\quad\text{(for collinear }x,y,z\text{)}.$$

Then $A$ cancels, one constant $\omega$ describes the problem, and with the correction $\Delta x^k=-F'(x^k)^{-1}F(x^k)$ the computable **Kantorovich quantity** $h_k=\omega\|\Delta x^k\|$ obeys

$$\boxed{h_{k+1}\le\tfrac12h_k^2},$$

so Newton converges from $x^0$ when $h_0<2$ (affine-covariant Newton-Mysovskikh theorem, taught directly from Weiser-Schiela-Deuflhard's statement of it as I recall it; not checked against the paper). Read it as: the only thing that matters is how large a step Newton proposes *in units of how fast the Jacobian changes*.

## Why it works

1. **Newton ignores $A$ (taught directly).** For $G(y)=AF(By+b)$: $G'(y)=AF'B$ and the Newton step in $y$ is $-(AF'B)^{-1}AF=-B^{-1}F'^{-1}F$, so $x=By+b$ moves by $B\cdot(\text{step in }y)=-F'^{-1}F$: identical. Newton is both covariant and contravariant, which few methods are (good Broyden is only covariant, bad Broyden only contravariant, see [[broyden-secant]]).
2. **$A$ cancels in the Lipschitz condition.** $(AF'(z))^{-1}\big(AF'(y)-AF'(x)\big)=F'(z)^{-1}(F'(y)-F'(x))$. So $\omega$, $h_k$, $\|\Delta x^k\|$ and the theorem are all invariant under $F\to AF$. In contrast, Kelley's Armijo test and residual-based termination (relative residual $\|F\|\le\tau_r\|F(x_0)\|+\tau_a$) change with $A$; nonlinear left preconditioning $F\to PF$ keeps Newton's steps but changes the merit function (NB/SIAMFANLCh3.ipynb cells 18-21, 39-41; [[line-search-globalization]]).
3. **The one-step majorant (taught directly).** $F(x^{k+1})=\int_0^1\big(F'(x^k+s\Delta x^k)-F'(x^k)\big)\Delta x^k\,ds$ because $F(x^k)+F'(x^k)\Delta x^k=0$. Apply $F'(x^{k+1})^{-1}$ and the Lipschitz condition (the argument $x^k+s\Delta x^k$ is collinear with $x^k,x^{k+1}$):
$$\|\Delta x^{k+1}\|=\|F'(x^{k+1})^{-1}F(x^{k+1})\|\le\int_0^1\omega s\|\Delta x^k\|^2ds=\tfrac12\omega\|\Delta x^k\|^2,$$
and multiplying by $\omega$ gives $h_{k+1}\le\tfrac12h_k^2$. If $h_0<2$, $h_k$ decreases quadratically and the corrections are summable (a geometric-type bound, with $\|x^k-x^*\|\le\|\Delta x^k\|/(1-h_k/2)$ in the standard form).
4. **Why $\omega$ is the right constant (taught directly).** Classically $\|F'^{-1}\|\,\mathrm{Lip}(F')=\beta\gamma$ and $\omega\le\beta\gamma$, but the product can be far larger than $\omega$. For the discretization of a PDE, $\beta_j,\gamma_j$ individually blow up as the mesh is refined while $\omega_j$ stays bounded, which gives mesh-independent Newton iteration counts (Weiser-Schiela-Deuflhard; stated, not re-derived here). The Euclidean proof in 6.7220 bounds $\|[\nabla^2f]^{-1}\|$ and $\|\tilde H_t\|$ separately (lec25 p2-p3), which is the $\beta\gamma$ route.
5. **Estimating $\omega$ from the iteration (taught directly).** Solve the *simplified* Newton system with the old Jacobian and the new residual, $F'(x^k)\overline{\Delta x}^{k+1}=-F(x^{k+1})$. Since $\overline{\Delta x}^{k+1}\approx\Delta x^{k+1}$ to the order of the Jacobian change, the contraction $\Theta_k=\|\overline{\Delta x}^{k+1}\|/\|\Delta x^k\|\approx\tfrac12h_k$ is a computable estimate. This is exactly the quantity the natural monotonicity test inspects ([[natural-monotonicity-damping]]).

**Worked example (computed here, after lec25 section 4 / rec12-sol Ex 2.1).** $f_\eta(x)=\eta x-\log x$, $F=f_\eta'=\eta-1/x$, $F'=1/x^2$, minimizer $x^*=1/\eta$. Newton: $\Delta x=-x^2(\eta-1/x)=x-\eta x^2$, so $x^+=2x-\eta x^2$ and $1-\eta x^+=(1-\eta x)^2$. Quadratic convergence holds iff $|1-\eta x_0|<1$, i.e. $x_0\in(0,2/\eta)$: the exact basin. Affine-covariantly, $\omega=2/x$ locally (since $x^2(1/y^2-1/x^2)/(y-x)\to-2/x$), $\|\Delta x^0\|=x_0|1-\eta x_0|$, so $h_0=2|1-\eta x_0|$ and $h_0<2$ recovers the whole basin. It is scale-free ($x\to cx$, $\eta\to\eta/c$ leaves $h_0$ unchanged), whereas the Euclidean radius from lec24 Thm 4.6 is $r_0<\frac{2\mu}{3M}$; with $\mu=f''(x^*)=1/x^{*2}$ and $M\approx|f'''(x^*)|=2/x^{*3}$ this is about $x^*/3$, a fraction of the true basin and an artefact of the ruler. The same interval is the Dikin ball around $x^*$ in the Hessian's norm ($\|x-x^*\|_{x^*}=|1-\eta x|$), which is the bridge to self-concordance.

## Variants and scaling up

- **Kantorovich form (taught directly).** With the Lipschitz condition only relative to $F'(x^0)$ and $h_0=\omega\|\Delta x^0\|\le\tfrac12$ Newton converges to a root $x^*$ within $r^*=(1-\sqrt{1-2h_0})/\omega$ of $x^0$, unique within $r^{**}=(1+\sqrt{1-2h_0})/\omega$. This is the affine-invariant version of the theorem in [[newton-kantorovich]]. Distinguish the two: Kantorovich needs data at $x^0$ only and proves existence ($h_0\le\tfrac12$); Mysovskikh needs $F'(z)^{-1}$ along the whole region and allows $h_0<2$.
- **Four invariance classes (taught directly).** (i) Covariance $G=AF$: natural norm for errors and corrections, $\|\Delta x\|$. (ii) Contravariance $x=By$, $G(y)=F(By)$: natural norm for residuals, $\|F\|$. (iii) Conjugacy for minimization, $g(y)=f(By)$: the energy norm $\|f''(x)^{1/2}\cdot\|$. (iv) Similarity, $G=B^{-1}F(B\cdot)$: steady-state problems, the home of [[pseudo-transient-continuation]]. The class should decide the norm in a stopping test, a line search, and the inner linear solver (GMRES minimizes residuals, CG minimizes energy error).
- **Bridge to self-concordance.** In the conjugate (optimization) class the energy norm is the local norm of [[self-concordance]], and $\|\Delta x^k\|_{x^k}^2=\Delta x^{kT}\nabla^2f\,\Delta x^k=\nabla f^T\nabla^2f^{-1}\nabla f=\lambda(x^k)^2$ is the Newton decrement. Self-concordance says "the Hessian is Lipschitz with a universal constant in its own local norm", so the constant $\omega$ is fixed at the start; the cost of changing the base point of the norm (the factor $1/(1-\lambda)$ in the self-concordant proofs, pset 6 Problem 2.2 vs 2.3) is what the covariant theory avoids by keeping the norm fixed and putting $F'^{-1}$ inside $\omega$.
- **Limits.** $\omega$ is a *local* constant; the estimate in step 5 is an estimate (can be too small), not a guarantee.

## Recognition

- A Newton or damped-Newton analysis in which a result must not depend on how the equations are scaled or ordered (scaling of unknowns, rescaling the residual, a preconditioner applied on the left): reach for the affine-invariant formulation.
- A convergence radius that shrinks with the mesh in the classical theory but not in practice: the classical constants $\beta,\gamma$ are non-invariant; use $\omega$.
- Choosing between norms for a stopping test or a monitor: residual (contravariant), correction (covariant), energy (conjugate).

## Applications

- The reciprocal / log barrier example above: exact basin $(0,2/\eta)$ from $h_0<2$ (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf p4; sources/6.7220/rec12-sol.pdf p1-p3) [rec, solution exists].
- Contrast: Euclidean Newton analysis with $\mu$ and $M$ (sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf p5-p9) [lecture].
- Affine invariance and the failure of residual-based globalization: Kelley's Armijo test is not affine invariant (NB/SIAMFANLCh3.ipynb cells 18-21, 39-41; [[line-search-globalization]]).
- Mesh independence of Newton iteration counts for discretized PDEs, also a theme in Kelley's Ch3 projects (NB/SIAMFANLCh3s.ipynb section 3.9).
- Drill list: derive $h_{k+1}\le\tfrac12h_k^2$ in three lines; show $A$ cancels; compute $h_0$ for $\eta x-\log x$; state Kantorovich ($\le\tfrac12$, existence) versus Mysovskikh ($<2$); explain $\omega\le\beta\gamma$ and mesh independence in one sentence.

Note (errata): The Deuflhard book and the Weiser-Schiela-Deuflhard paper were not read in full (book paywalled; only a proposal summary of the paper); every statement about them above is labelled "taught directly" and the constants (Mysovskikh $h<2$, $r^*$, $r^{**}$) should be checked against Deuflhard before being relied on. In the 6.7220 anchors, lec24 eq (31) has a stray $(x_t-x^*)$ inside $H_t$, and lec24 Thm 4.6 / lec25 Thm 2.2 write $f$ for $\nabla f$ in the Newton step (noted by U07).

## Facets

- statement
- derivation
- recognition
- applications
- newton-iterates-invariant
- four-invariance-classes
- affine-covariant-lipschitz-omega
- kantorovich-quantity-h
- majorant-h-half-h-squared
- mysovskikh-vs-kantorovich
- simplified-newton-correction
- contraction-theta-estimate
- omega-le-beta-gamma
- mesh-independence
- energy-norm-newton-decrement
- reciprocal-iteration-example
- broyden-good-bad-invariance

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
