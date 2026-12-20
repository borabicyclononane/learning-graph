---
id: newton-local-convergence
title: Newton's method: error recursion and local quadratic convergence
areas: [6.7220, nonlinear-solvers]
prereqs: [descent-lemma-rate-hierarchy]
confusable: [newton-kantorovich]
shares_idea: [newton-kantorovich, affine-invariant-newton, gd-quadratic-stability, preconditioning, conditioning-condition-number, estimating-equation-asymptotics, mirror-descent-bregman, pdhg-preconditioned-ppm]
sources: [sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p4, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p5, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p6, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p7, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p8, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p9, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p1, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p2, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p3, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p4, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p5, sources/6.7220/lec26-final-review.pdf#p7, sources/6.7220/lec26-final-review.pdf#p27, sources/6.7220/lec26-final-review.pdf#p28, sources/6.7220/lec26-final-review.pdf#p30, sources/18.335/lec1.pdf#p2, sources/18.335/lec1.pdf#p3, sources/18.335/pset1.pdf#p1, sources/18.335/exam19.pdf#p2, sources/18.335/exam19sol.pdf#p2, sources/18.335/exam19sol.pdf#p3, sources/18.335/github-fall2025/psets/pset3.pdf#p1, sources/C6.4/farrell-notes.pdf#p95, sources/C6.4/farrell-notes.pdf#p96, sources/C6.4/farrell-notes.pdf#p97, sources/inverse-problems/numopt.pdf#p7, sources/inverse-problems/numopt.pdf#p8, sources/inverse-problems/numopt.pdf#p9, sources/inverse-problems/numopt.pdf#p10, sources/inverse-problems/numopt.pdf#p11, sources/inverse-problems/numopt.pdf#p12, sources/inverse-problems/assignment2.pdf#p1, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell9]
---

## Statement

The move: to show Newton converges fast near a nondegenerate minimizer, **write the error recursion with the integral-averaged Hessian** and bound its two factors separately. With $\tilde H_t=\int_0^1\big(\nabla^2f(x_t)-\nabla^2f(x^*+\tau(x_t-x^*))\big)d\tau$,
$$x_{t+1}-x^*=[\nabla^2f(x_t)]^{-1}\tilde H_t\,(x_t-x^*),$$
bound $\|[\nabla^2f(x_t)]^{-1}\|_2\le(\mu-Mr_t)^{-1}$ by the Hessian-Lipschitz sandwich and $\|\tilde H_t\|_2\le Mr_t/2$, then induct inside the basin.

Standard assumptions (L24 (47)-(48); L25 (1)-(2)): $\|\nabla^2f(x)-\nabla^2f(y)\|_2\le M\|x-y\|_2$ for all $x,y$; a local minimum $x^*$ with $\nabla^2f(x^*)\succeq\mu I$, $\mu>0$; $x_0$ close to $x^*$. Write $r_t=\|x_t-x^*\|_2$.

**Theorem 4.6 / Theorem 2.2 (local quadratic convergence).** If $r_0<\frac{2\mu}{3M}$, Newton's iterates $x_{t+1}=x_t-[\nabla^2f(x_t)]^{-1}\nabla f(x_t)$ satisfy
$$\boxed{r_{t+1}\le\frac{Mr_t^2}{2(\mu-Mr_t)}\le\frac{3M}{2\mu}r_t^2,\qquad s_t:=\tfrac{3M}{2\mu}r_t\ \Rightarrow\ s_{t+1}\le s_t^2,\ \ s_t\le s_0^{2^t}}\qquad(\text{L24 (62)-(65); L25 (4)-(5)})$$

Newton lemma (Thm 4.2), for damped Newton $x_{t+1}=x_t-h[\nabla^2f(x_t)]^{-1}\nabla f(x_t)$: $x_{t+1}-x^*=(I-hH_t)(x_t-x^*)$ with $H_t=[\nabla^2f(x_t)]^{-1}\int_0^1\nabla^2f(x^*+\tau(x_t-x^*))\,d\tau$; gradient descent has the same recursion with $G_t=\int_0^1\nabla^2f(x^*+\tau(x_t-x^*))d\tau$ in place of $H_t$ (Remark 4.3).

Read it as: Newton's error map is $I-H_t$, and $H_t$ is the identity up to the Hessian's variation along the segment, which is $O(Mr_t)$ relative to $\mu$. So the contraction factor is itself proportional to the error: digits double. Gradient descent's map $I-hG_t$ has factor about $1-\mu/L$ no matter how close you are.

## Why it works

**1. FTC for gradients (Lemma 4.1, L24 (28)-(29)).** $g(\tau)=\nabla f(y+\tau(x-y))$ has $g'(\tau)=\nabla^2f(y+\tau(x-y))(x-y)$, so $\nabla f(x)-\nabla f(y)=\int_0^1\nabla^2f(y+\tau(x-y))(x-y)\,d\tau$.

**2. Newton lemma (Thm 4.2, (32)-(35)).** Subtract $\nabla f(x^*)=0$ inside the Newton step and apply step 1 with $x=x_t$, $y=x^*$: $x_{t+1}-x^*=x_t-x^*-h[\nabla^2f(x_t)]^{-1}\int_0^1\nabla^2f(x^*+\tau(x_t-x^*))d\tau\,(x_t-x^*)=(I-hH_t)(x_t-x^*)$.

**3. Rewrite for $h=1$ ((51)-(53)).** $I-H_t=[\nabla^2f(x_t)]^{-1}\big(\nabla^2f(x_t)-\int_0^1\nabla^2f(x^*+\tau(x_t-x^*))d\tau\big)=[\nabla^2f(x_t)]^{-1}\tilde H_t$. Then $r_{t+1}\le\|[\nabla^2f(x_t)]^{-1}\|_2\,\|\tilde H_t\|_2\,r_t$ ((54)-(57)).

**4. Spectral norm (Lemma 4.4).** $\|A\|_2=\sigma_{\max}(A)=\sqrt{\lambda_{\max}(A^\top A)}$ (diagonalize $A^\top A$ and maximize $\sum\lambda_iy_i^2$ on the unit sphere); for symmetric $A$, $\|A\|_2=\max_i|\lambda_i(A)|$. So $\|H\|_2\le rM$ is the same as the sandwich $-rMI\preceq H\preceq rMI$ (Cor 4.5, (49)).

**5. First factor.** Cor 4.5 with $\|x_t-x^*\|=r_t$: $\nabla^2f(x_t)\succeq\nabla^2f(x^*)-r_tMI\succeq(\mu-r_tM)I$. If $r_t<\mu/M$ the Hessian is positive definite and $\|[\nabla^2f(x_t)]^{-1}\|_2\le(\mu-r_tM)^{-1}$.

**6. Second factor ((58)-(61)).** $\|\tilde H_t\|_2\le\int_0^1\|\nabla^2f(x_t)-\nabla^2f(x^*+\tau(x_t-x^*))\|_2d\tau\le\int_0^1M(1-\tau)r_t\,d\tau=Mr_t/2$, since $x_t-(x^*+\tau(x_t-x^*))=(1-\tau)(x_t-x^*)$.

**7. Induction ((62)-(65)).** Together $r_{t+1}\le\frac{Mr_t^2}{2(\mu-Mr_t)}$. The factor $\frac{Mr_t}{2(\mu-Mr_t)}<1\iff r_t<\frac{2\mu}{3M}$ (63), so $r_0<\frac{2\mu}{3M}$ keeps every $r_t$ below it (and below $\mu/M$, so every Hessian is invertible). On that range $\frac M{2(\mu-Mr_t)}<\frac M{2(\mu-2\mu/3)}=\frac{3M}{2\mu}$, so $r_{t+1}\le\frac{3M}{2\mu}r_t^2$; multiply by $\frac{3M}{2\mu}$: $s_{t+1}\le s_t^2$, hence $s_t\le s_0^{2^t}$ with $s_0<1$.

## Variants and scaling up

- **Two readings of the step (L24 §4.1-4.2; FR p27).** (i) Preconditioned gradient descent: $P_t(x_t-x_{t+1})\in T(x_t)$ with $P_t=\nabla^2f(x_t)$; $P=\frac1hI$ gives GD, $P_t=\frac1h\nabla^2f(x_t)$ gives damped Newton (Table 2; also L23 Remark 2.1, the forward-step twin of [[pdhg-preconditioned-ppm]]). (ii) Minimizing the exact second-order Taylor model (26), vs GD minimizing the global upper bound $f(x_t)+\langle\nabla f(x_t),x-x_t\rangle+\frac L2\|x-x_t\|^2$ (27) that replaces $\nabla^2f$ by $LI\succeq\nabla^2f$: "this seemingly small difference makes all the big difference" ([[descent-lemma-rate-hierarchy]]).
- **Spectral view of any iteration (L24 (46)).** $\|x_{t+1}-x^*\|\le\max_i|\lambda_i(I-hH_t)|\,\|x_t-x^*\|$: contraction iff the spectrum of $I-hH_t$ sits in $(-1,1)$, the same arithmetic as [[gd-quadratic-stability]].
- **Condition-number free (L25 §5).** The Newton step rescales the gradient by $[\nabla^2f]^{-1}$: small steps in stiff directions, large in flat ones, so its local rate does not depend on $\kappa$, unlike GD ([[conditioning-condition-number]], [[preconditioning]]; Newton is GD with the ideal preconditioner).
- **Affine covariance of the iterates (taught directly).** For $g(y)=f(Ay+b)$ with $A$ invertible, $\nabla g=A^\top\nabla f$, $\nabla^2g=A^\top\nabla^2fA$, so the Newton step in $y$ is $A^{-1}$ times the Newton step in $x$: the iterates satisfy $x_t=Ay_t+b$. The basin constant $\frac{2\mu}{3M}$ is not invariant (rescaling $x$ changes $\mu$ and $M$ differently), which is the defect [[self-concordance]] and [[affine-invariant-newton]] repair.
- **Failure mode: the Euclidean basin collapses (L25 §4; FR p28, p30).** For $f_\eta(x)=\eta x-\log x$: $f''=1/x^2$, $|f'''|=2/x^3$, so $\mu(x)/M(x)=x/2\to0$ as the central path approaches the boundary. Newton itself is fine there; the analysis used the wrong ruler.
- **Root finding and nonsymmetric Jacobians (taught directly; the theorem statement is Kelley's).** For $F(x)=0$ under the standard assumptions (a solution $x^*$, $F'$ Lipschitz near $x^*$, $F'(x^*)$ nonsingular), $\|e_{n+1}\|\le K\|e_n\|^2$ near $x^*$ (Kelley 2022 Thm 1.1, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb cell 9). The same proof works with $\mu$ replaced by $\|F'(x^*)^{-1}\|^{-1}$ and the symmetric sandwich replaced by a perturbation (Banach lemma) bound. Inexact Newton perturbs the recursion by the linear-solve residual ([[inexact-newton-forcing]]).
- **Local vs semilocal.** This theorem assumes a nondegenerate $x^*$ exists; Newton-Kantorovich assumes only data at $x_0$ and proves existence ([[newton-kantorovich]]). The affine-covariant majorant $h_{k+1}\le\frac12h_k^2$ is the invariant version of $s_{t+1}\le s_t^2$, and $\omega\le\beta\gamma$ explains why $\frac{2\mu}{3M}$ can be needlessly small ([[affine-invariant-newton]], taught directly).
- **Statistics (same move).** Linearizing $\nabla=0$ around the target with the averaged Hessian and inverting it is the one-step Newton estimator ([[estimating-equation-asymptotics]]).
- **Globalization is elsewhere.** Damped Newton is only defined here (Table 2), with no step-size theory; line search and trust regions are [[line-search-globalization]].

## Recognition

- "Show Newton converges quadratically near $x^*$": FTC on $\nabla f$, averaged Hessian, two norm bounds, induction.
- "Digits double each iteration", "the exponent of $\|F\|$ doubles" (Kelley): quadratic convergence observed.
- A recursion $e_{t+1}=B_te_t$ with $\|B_t\|\lesssim\|e_t\|$: square it up into $s_{t+1}\le s_t^2$.
- Convergence slows to linear: suspect a singular Hessian at the solution or a non-Lipschitz second derivative.
- Basin estimate depends on coordinates / blows up near a boundary: switch to the local norm ([[self-concordance]]).

## Applications

- **Newton as preconditioned GD; damped Newton** (sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p4, #p5 Table 2; sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p5 Remark 2.1; sources/6.7220/lec26-final-review.pdf#p27).
- **Newton as Taylor-model minimization vs GD's upper bound** (sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p5).
- **Newton lemma and GD comparison, spectral-norm lemma** (sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p6, #p7).
- **Thm 4.6 full proof** (sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p7, #p8, #p9; repeated as Thm 2.2, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p1, #p2, #p3).
- **Basin collapse for the log barrier; Newton adapts to local geometry** (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p4; sources/6.7220/lec26-final-review.pdf#p28, #p30).
- [exam review] "Write down the iterates of ... Newton's method for a particular problem" (sources/6.7220/lec26-final-review.pdf#p7); no official solution.
- **Worked example: the bound is attained** (taught directly). $f(x)=\frac{x^2}2+\frac{x^3}6$ on $x>-1$: $f''=1+x$, $f'''=1$, so $M=1$, $x^*=0$, $\mu=1$, basin $r_0<\frac23$. Newton: $x_+=x-\frac{x+x^2/2}{1+x}=\frac{x^2/2}{1+x}$. From $x=-r$ ($0<r<1$): $|x_+|=\frac{r^2}{2(1-r)}=\frac{Mr^2}{2(\mu-Mr)}$, equality in (62). From $x_0=-0.5$: $x_1=0.25$, $x_2=0.025$, $x_3\approx3.05\times10^{-4}$; $s_t=1.5r_t$: $0.75,0.375,0.0375,4.6\times10^{-4}$, each at most the square of the previous.
- **Babylonian square root** (18.335): Newton on $x^2-a$, relative error $\delta_{n+1}=\delta_n^2/2+O(\delta_n^3)$, digits double (sources/18.335/lec1.pdf#p2, #p3). For $a=2$, $x_0=1$: $1.5$, $1.41667$, $1.414216$ (relative errors about $6\times10^{-2}$, $1.7\times10^{-3}$, $1.5\times10^{-6}$). Terminology: quadratic convergence of an iteration is not second-order accuracy of a discretization (sources/18.335/lec1.pdf#p3).
- [pset] **18.335 pset1 P3**: a Newton-like step using $f''$ from the second-order Taylor model, cubic convergence; rarely used in $n$ dimensions because $f''$ is a 3-tensor (sources/18.335/pset1.pdf#p1; worked answer in sources/18.335/github-spring19/psets/pset1sol.ipynb cells 32-39, other semester).
- [exam] **18.335 exam 2019 P4**: Newton on $\det(A-zI)$ via tridiagonalization and an $O(m)$ recurrence (sources/18.335/exam19.pdf#p2; official solution sources/18.335/exam19sol.pdf#p2, #p3).
- [pset] **18.335 Fall 2025 pset3 P2**: Newton for the eigenproblem $Ax=\lambda x$, $x^\top x=1$, compared with Rayleigh quotient iteration (sources/18.335/github-fall2025/psets/pset3.pdf#p1; other semester).
- **Newton in $\mathbb R$ (C6.4)**: poor global convergence ($x^3-2x+2$ from $x_0=0$ gives $x_1=1$ and a 2-cycle) excellent local convergence, and only linear convergence at a degenerate root $f'(x^*)=0$ (Remarks 12.3.3-12.3.5) (sources/C6.4/farrell-notes.pdf#p95, #p96, #p97, §12.3).
- **Convergence examples (Ghattas / inverse problems)**: Newton on $\frac12x^2-\frac13x^3$ converges to the max from $20$ and $0.501$, to the min from $-20$ and $0.499$, fails at $0.5$ (singular Hessian); only linear convergence on $x^4/4$ (singular Hessian at the minimum); $-\mathrm{sech}\,x$ diverges from starting points where $f$ is concave (sources/inverse-problems/numopt.pdf#p7-#p12). [assignment] Assignment 2 P1: observed rates and the positive-definite-Hessian region (sources/inverse-problems/assignment2.pdf#p1; no official solution).
- **Kelley's local theory**: standard assumptions, Thm 1.1, quadratic convergence seen as the exponent of $\|F\|$ doubling when $F'(x^*)$ is well conditioned (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb §1.2.1, cell 9); see the U14 concepts [[inexact-newton-forcing]], [[newton-krylov-jfnk]].
- **PINNs and PBDL (pointers)**: for a linear model the (Gauss-)Newton matrix is the operator $A$ itself, the perfect preconditioner (De Ryck-Bonnet-Mishra-de Bezenac, arXiv 2310.05801, eq. B.21, as read by U17); Newton and Gauss-Newton as the "inverted" updates of PBDL's scale-invariance argument ([[scale-invariant-physics-updates]], [[gauss-newton-least-squares]]).

Note (errata): L24 (31) and Remark 4.3 put a stray $(x_t-x^*)$ inside the integrals defining the matrices $H_t$ and $G_t$; they should be $H_t=[\nabla^2f(x_t)]^{-1}\int_0^1\nabla^2f(x^*+\tau(x_t-x^*))d\tau$ and $G_t=\int_0^1\nabla^2f(x^*+\tau(x_t-x^*))d\tau$. L24 Thm 4.6, L25 Thm 2.2 and the slide FR p27 write $x_{t+1}=x_t-[\nabla^2f(x_t)]^{-1}f(x_t)$; it is $\nabla f(x_t)$. L24 (27) has $\|z-x_t\|_2^2$ for $\|x-x_t\|_2^2$. L25 p1 cites "Lemma (??)" (it is L24 Lemma 4.4). numopt.pdf (6) prints $f(x)=x^2-x^3$, but its Newton map $x_{k+1}=x_k^2/(2x_k-1)$ and the maximum at $x=1$ belong to $f(x)=\frac12x^2-\frac13x^3$.

## Facets

- statement
- derivation
- recognition
- applications
- newton-as-preconditioned-gd
- damped-newton
- newton-as-taylor-model
- taylor-vs-L-smooth-upper-bound
- ftc-for-gradients
- newton-error-recursion
- gd-error-recursion-comparison
- spectral-norm-symmetric
- hessian-lipschitz-sandwich
- inverse-hessian-bound-mu-minus-Mr
- integral-bound-Mr-over-2
- basin-radius-2mu-over-3M
- doubly-exponential-s_t
- euclidean-basin-collapse
- condition-number-free
- affine-covariance-of-iterates
- root-finding-standard-assumptions
- local-vs-semilocal
- singular-hessian-linear-rate

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
