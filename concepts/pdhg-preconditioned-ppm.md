---
id: pdhg-preconditioned-ppm
title: PDHG as preconditioned proximal point on the saddle operator
areas: [6.7220]
prereqs: [proximal-point-resolvent, proximal-gradient, lagrangian-duality, convex-conjugate-duality]
confusable: [augmented-lagrangian-admm]
shares_idea: [preconditioning, mirror-descent-bregman, newton-local-convergence, ode-stability-regions-stiffness, staggered-leapfrog-scheme]
sources: [sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p3, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p4, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p5, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p6, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p1, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p2, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p3, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p4, sources/6.7220/lec26-final-review.pdf#p24, sources/6.7220/lec26-final-review.pdf#p25, sources/6.7220/lec26-final-review.pdf#p26]
---

## Statement

The move: for $\min_xf(x)+g(Ax)$, pass to the saddle form $\min_x\max_\lambda f(x)+\langle\lambda,Ax\rangle-g^*(\lambda)$, whose optimality operator $T$ is monotone but not a gradient. The exact proximal point step couples $x_{t+1}$ and $\lambda_{t+1}$. **Change the metric of the backward step** from $\frac1hI$ to a block matrix $P$ chosen so that the coupling term cancels: the step becomes two prox evaluations and two matrix-vector products.

Saddle form (L23 (16)-(21); L24 (5)-(10)): $y=Ax$, dualize the constraint, $\min_y\{g(y)-\langle\lambda,y\rangle\}=-g^*(\lambda)$, so
$$\max_\lambda\min_x\{f(x)+\langle\lambda,Ax\rangle-g^*(\lambda)\},\qquad 0\in T(x,\lambda):=\begin{pmatrix}\partial f(x)+A^\top\lambda\\ \partial g^*(\lambda)-Ax\end{pmatrix}.$$
Preconditioned PPM (L23 (27); L24 (3)): $P(z_t-z_{t+1})\in T(z_{t+1})$, with
$$P=\begin{pmatrix}\frac1hI&-A^\top\\-A&\frac1hI\end{pmatrix}\qquad(\text{L23 (30); L24 (15)}).$$
PDHG (L23 Table 2; L24 Table 1):
$$\boxed{x_{t+1}=\mathrm{prox}_{hf}(x_t-hA^\top\lambda_t),\qquad \lambda_{t+1}=\mathrm{prox}_{hg^*}\big(\lambda_t+hA(2x_{t+1}-x_t)\big)}$$
Step condition (taught directly; the notes never state it): $P\succ0\iff h\|A\|_2<1$, and under it PDHG converges whenever a saddle point exists.

Read it as: $T$ has a skew part ($\pm A$) that makes the exact backward step implicit in both blocks at once. Adding $-A^\top(\lambda_t-\lambda_{t+1})$ to the $x$-row removes $\lambda_{t+1}$ from it; symmetry of $P$ then forces the matching term in the $\lambda$-row, which is where the extrapolation $2x_{t+1}-x_t$ comes from. "PDHG: why is it almost inevitable?" (FR p24) is answered by this: it is the simplest symmetric preconditioner that decouples the step.

## Why it works

**1. The saddle operator (L23 (10)).** For $L(x,y)$ convex in $x$ and concave in $y$, optimality is $0\in T(x,y)=[\partial_xL;-\partial_yL]$; the minus sign makes $T$ monotone (taught directly: for $L$ convex-concave, $T$ is maximal monotone). For a bilinear coupling the part $\begin{pmatrix}0&A^\top\\-A&0\end{pmatrix}$ is skew-symmetric, so $T$ is not the gradient of anything; this is why gradient descent-ascent (the forward step) can fail.

**2. Exact PPM couples the blocks (L23 (22)-(23); L24 (11)-(12)).** $\frac1h(x_t-x_{t+1})\in\partial f(x_{t+1})+A^\top\lambda_{t+1}$ and $\frac1h(\lambda_t-\lambda_{t+1})\in\partial g^*(\lambda_{t+1})-Ax_{t+1}$: both unknowns on both right-hand sides; equivalently the min-max prox problem (15).

**3. Cancel the coupling (L23 (28)).** Subtract $A^\top(\lambda_t-\lambda_{t+1})$ on the left of the $x$-row: $\frac1h(x_t-x_{t+1})-A^\top(\lambda_t-\lambda_{t+1})\in\partial f(x_{t+1})+A^\top\lambda_{t+1}$, i.e. $\frac1h(x_t-x_{t+1})\in\partial f(x_{t+1})+A^\top\lambda_t$. That is the optimality condition of $\min_xf(x)+\lambda_t^\top Ax+\frac1{2h}\|x-x_t\|^2$, so $x_{t+1}=\mathrm{prox}_{hf}(x_t-hA^\top\lambda_t)$: the Arrow-Hurwicz $x$-step (24)-(25).

**4. Symmetrize (L23 (29), (31), corrected).** For $P$ to be symmetric, the $\lambda$-row gets $-A(x_t-x_{t+1})$: $-A(x_t-x_{t+1})+\frac1h(\lambda_t-\lambda_{t+1})\in\partial g^*(\lambda_{t+1})-Ax_{t+1}$. Rearranged, $0\in\partial g^*(\lambda_{t+1})-A(2x_{t+1}-x_t)+\frac1h(\lambda_{t+1}-\lambda_t)$, the optimality condition of $\min_\lambda g^*(\lambda)-\lambda^\top A(2x_{t+1}-x_t)+\frac1{2h}\|\lambda-\lambda_t\|^2$, giving the $\lambda$-step (33).

**5. Why $P\succ0$, and the step condition (taught directly; own derivation, matching Chambolle-Pock 2011 / He-Yuan 2012 with $\tau=\sigma=h$).** If $P\succ0$, the update is $z_{t+1}=(P+T)^{-1}Pz_t=(I+P^{-1}T)^{-1}z_t$, the resolvent of $P^{-1}T$. In the inner product $\langle u,v\rangle_P=u^\top Pv$, the operator $P^{-1}T$ is monotone: $\langle P^{-1}a-P^{-1}b,x-y\rangle_P=\langle a-b,x-y\rangle\ge0$. So every PPM fact (firm nonexpansiveness, Fejér monotonicity, convergence to a zero; see [[proximal-point-resolvent]]) holds verbatim in $\|\cdot\|_P$. By the Schur complement, $P\succ0\iff\frac1hI-A(hI)A^\top\succ0\iff I-h^2AA^\top\succ0\iff h\|A\|_2<1$. The notes' "positive semidefinite" (L23 (27), L24 (3)) is not enough: a singular $P$ gives no norm, and $P\succeq0$ alone does not make the update well defined.

## Variants and scaling up

- **Arrow-Hurwicz (L23 Table 1).** The splitting route: Gauss-Seidel on the saddle PPM, $x$ with $\lambda_t$, then $\lambda$ with $x_{t+1}$ (no extrapolation): $\lambda_{t+1}=\mathrm{prox}_{hg^*}(\lambda_t+hAx_{t+1})$. Not PPM in any metric; it can cycle (worked example).
- **The generalization chain (L24 §2-3, Fig 2; FR p26).** Euclidean PPM ($\frac1hI$) → preconditioned PPM ($\frac12\|z-z_t\|_P^2$, L24 (4)) → Bregman PPM ($\frac1hD_\phi$, a nonlinear preconditioner; the Bregman resolvent $(\nabla\phi+hT)^{-1}\nabla\phi$, L24 (22)), which generalizes mirror descent and Bregman proximal gradient ([[mirror-descent-bregman]]).
- **Preconditioning a forward step gives Newton (L23 Remark 2.1; L24 (24)).** $P_t(z_t-z_{t+1})\in T(z_t)$ with $P_t=\nabla^2f(z_t)$ is $z_{t+1}=z_t-[\nabla^2f]^{-1}\nabla f$ ([[newton-local-convergence]], [[preconditioning]]).
- **Splitting vs preconditioning (L24 Remark 2.2).** ADMM, derived as a splitting of PPM on the dual, is also an exact preconditioned PPM on the primal-dual problem ([[augmented-lagrangian-admm]]).
- **Naming (taught directly).** The lecture's "PDHG" is Chambolle-Pock with $\theta=1$ (separate primal and dual steps $\tau,\sigma$ with $\tau\sigma\|A\|^2<1$ is the general form). Zhu-Chan's original PDHG is essentially Arrow-Hurwicz and needs extra assumptions (He-You-Yuan 2014; cited, not read).
- **Stretch (not in the course).** Extragradient and optimistic gradient descent-ascent are other fixes for the skew part (GAN training); learned primal-dual unrolls PDHG.

## Recognition

- $f(x)+g(Ax)$ with cheap $\mathrm{prox}_f$ and $\mathrm{prox}_{g^*}$ (or $\mathrm{prox}_g$, via Moreau decomposition), but $g\circ A$ has no cheap prox: TV denoising, LP, basis pursuit.
- A saddle problem where gradient descent-ascent oscillates or diverges.
- Huge LP where only matrix-vector products are affordable (no factorization): PDLP.
- "Show this primal-dual algorithm is PPM in disguise": find $P$ with $P(z_t-z_{t+1})\in T(z_{t+1})$, check $P\succ0$.

## Applications

- **PPM on a convex-concave saddle problem**: $T=[\partial_xL;-\partial_yL]$, resolvent step (11)-(14), min-max prox problem (15) (sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p3; sources/6.7220/lec26-final-review.pdf#p24).
- **$f(x)+g(Ax)$ → saddle form → $T$ (21)** (sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p4; sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p2).
- **Arrow-Hurwicz, Table 1** (sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p4).
- **PDHG via preconditioning** (sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p4, #p5; sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p2, #p3). [exam review] "PDHG: why is it almost inevitable?" and the preconditioned PPM with $P\succ0$ (sources/6.7220/lec26-final-review.pdf#p24); no official solution.
- **PDLP: PDHG for LP** $\min c^\top x$ s.t. $Ax=b$, $x\ge0$: $f(x)=c^\top x+\delta_{\ge0}(x)$, $g^*(\lambda)=b^\top\lambda$, $\mathrm{prox}_{hf}(v)=[v-hc]_+$, $\mathrm{prox}_{hg^*}(v)=v-hb$ (37)-(38). Matrix-vector products only, GPU-friendly, most competitive at low to medium accuracy on problems too large for one IPM factorization (sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p6; sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p3 Remark 2.1). Contrast with [[interior-point-barrier]].
- **Family tree and Bregman generalization** (sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p1 Fig 1, #p4 Fig 2; sources/6.7220/lec26-final-review.pdf#p25, #p26).
- **Worked example: one bilinear saddle, four discretizations** (taught directly; own computation). $\min_x\max_\lambda x\lambda$ ($f=g^*=0$, $A=1$), $T(z)=Jz$ with $J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$, eigenvalues $\pm i$, unique saddle $0$.
  - GDA (forward step) $z\leftarrow(I-hJ)z$: $|\mu|=\sqrt{1+h^2}>1$, diverges for every $h$.
  - PPM (backward step) $z\leftarrow(I+hJ)^{-1}z$: $|\mu|=1/\sqrt{1+h^2}<1$, converges for every $h$.
  - Arrow-Hurwicz: $x\leftarrow x-h\lambda$, then $\lambda\leftarrow\lambda+hx_{new}$, matrix $\begin{pmatrix}1&-h\\h&1-h^2\end{pmatrix}$, $\det=1$. For $h<2$ the eigenvalues lie on the unit circle: no decay, the iterates circle forever (at $h=1$, a 6-cycle). This is symplectic Euler, the staggered leapfrog of [[staggered-leapfrog-scheme]].
  - PDHG: $\lambda\leftarrow\lambda+h(2x_{new}-x)$, matrix $\begin{pmatrix}1&-h\\h&1-2h^2\end{pmatrix}$, $\det=1-h^2$, trace $2-2h^2$. For $h<1$ the eigenvalues are a complex pair of modulus $\sqrt{1-h^2}<1$: converges. The theory's condition $h\|A\|<1$ is sufficient, not necessary: here the spectral radius stays below 1 up to $h=2/\sqrt3$ (an eigenvalue reaches $-1$ when $4-3h^2=0$).
  - Time-stepping reading: forward Euler is unstable on a purely imaginary spectrum (like FTCS for advection), backward Euler is dissipative, symplectic Euler preserves a quadratic invariant ([[ode-stability-regions-stiffness]]).
- No rec or pset problem in the course; generate: the bilinear 2×2 above, PDLP on a two-variable LP, TV denoising (the prox of $g^*$ for $g=\lambda\|\cdot\|_1$ is projection onto the $\ell_\infty$ ball of radius $\lambda$).

Note (errata): L23 (29)-(30) and L24 (14)-(15) write $\partial g^*(\lambda_{t+1})-A^\top x_{t+1}$; it should be $-Ax_{t+1}$ (cf. L23 (23), L24 (12)). L23 (31) and L24 (16) write $-A^\top(2x_{t+1}-x_t)$; it should be $-A(2x_{t+1}-x_t)$ (cf. (33), (18)). L23 (39) writes $[x_t-h(A^\top\lambda_t-c)]_+$; from (37) it is $[x_t-h(A^\top\lambda_t+c)]_+$. L23 (40) writes $\lambda_t+hA(\bar x_{t+1}-b)$; it should be $\lambda_t+h(A\bar x_{t+1}-b)$. L23 (27) and L24 (3) ask only $P_t\succeq0$; the step needs $P\succ0$, as FR p24 says, and the notes never state $h\|A\|<1$. L24 (4) writes $f(z)$ for a general $T$ (it is the $T=\partial f$ case). L23 p6 "prima-dual".

## Facets

- statement
- derivation
- recognition
- applications
- saddle-kkt-operator
- monotone-not-a-gradient
- saddle-ppm-coupled-step
- f-plus-g-of-Ax-to-saddle
- arrow-hurwicz-splitting
- preconditioned-ppm-P-norm
- coupling-cancellation-trick
- extrapolation-2x-minus-x
- resolvent-of-P-inverse-T
- step-condition-h-norm-A
- schur-complement-check
- pdlp-closed-form-proxes
- matvec-only-gpu
- ppm-generalization-chain
- newton-as-preconditioned-forward-step
- splitting-vs-preconditioning
- bilinear-four-discretizations

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
