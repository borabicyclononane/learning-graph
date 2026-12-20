---
id: preconditioning
title: Preconditioning: change the problem so its spectrum is clustered, using a cheap approximate inverse
areas: [18.335, nonlinear-solvers]
prereqs: [krylov-polynomial-argument, conjugate-gradient, stationary-iterations-splitting, conditioning-condition-number]
confusable: [multigrid-two-grid]
shares_idea: [newton-local-convergence, mirror-descent-bregman, pdhg-preconditioned-ppm, riesz-map-dual-space, pinn-operator-preconditioning, mup-width-scaling, sgd-noisy-quadratic, kronecker-sum-separable-operators, newton-krylov-jfnk, inexact-newton-forcing, gmres, gd-quadratic-stability, adjoint-method]
sources: [sources/18.335/course-pages.txt#lec17, sources/18.335/course-pages.txt#lec20, sources/18.335/course-pages.txt#lec21, sources/18.335/course-pages.txt#lec23, sources/18.335/exam15.pdf#p1, sources/18.335/exam15sol.pdf#p2, sources/18.335/lec26.pdf#p2, sources/18.335/lec26.pdf#p5, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p10, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture19.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture19.pdf#p2, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture19.pdf#p3, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture19.pdf#p4]
---

## Statement

The move: Krylov convergence is governed by the spectrum of the operator the method sees ([[krylov-polynomial-argument]]), so replace $Ax=b$ by an equivalent system whose operator has **clustered eigenvalues** and is not nearly defective, using a cheap approximate inverse $M\approx A^{-1}$ (equivalently, the inverse of a crude approximation of $A$ that is easy to invert, course-pages.txt#lec21):
- left: $MAx=Mb$; right: $AMy=b$, $x=My$; split (for $M=S^TS$): $SAS^T\hat x=Sb$, $x=S^T\hat x$.

For HPD $A$ and HPD $M=S^TS$, run CG on the split system. The change of variables $r'=Sr$, $x'=S^{-T}x$, $d'=S^{-T}d$ (F25 Lecture19#p1-p2) gives **preconditioned CG**:
$$\boxed{d_0=Mr_0,\ \ \alpha_{k-1}=\frac{r_{k-1}^TMr_{k-1}}{d_{k-1}^TAd_{k-1}},\ \ x_k=x_{k-1}+\alpha_{k-1}d_{k-1},\ \ r_k=r_{k-1}-\alpha_{k-1}Ad_{k-1},\ \ \beta_k=\frac{r_k^TMr_k}{r_{k-1}^TMr_{k-1}},\ \ d_k=Mr_k+\beta_kd_{k-1}}$$
with $\|e_k\|_A\le2\big(\frac{\sqrt{\kappa(MA)}-1}{\sqrt{\kappa(MA)}+1}\big)^k\|e_0\|_A$, $\kappa(MA)=\kappa(SAS^T)$. Only a solve with $M$ (an application of $M$) is needed, never $S$ itself.

Read it as: a preconditioner is the inverse of a *model* of $A$; the Krylov method then only has to correct the model. Extremes: $M=A^{-1}$ (one step, but costs a full solve) and $M=I$ (nothing gained). Everything in practice lies between, trading cost per application against the clustering of $MA$.

Notation flag: the 2019 lectures switch between $M^{-1}A$ with $M\approx A$ (course-pages.txt#lec20) and $MA$ with $M\approx A^{-1}$ (#lec21); F25 uses $MA$; Saad uses $M^{-1}A$. Here $M\approx A^{-1}$.

## Why it works

**1. The apparent problem: $MA$ is not Hermitian.** CG needs a symmetric operator, and even for HPD $A,M$ the product $MA$ is generally not Hermitian. Resolution (**[exam] Spring 2015 P3**, exam15sol.pdf#p2, with $B=M^{-1}$): if $A=A^*$ and $B$ is HPD then the eigenvalues of $B^{-1}A$ are real and eigenvectors for distinct eigenvalues are $B$-orthogonal. Proof (a): $x^*Ax=\lambda x^*Bx$ and also $=(Ax)^*x=\bar\lambda x^*Bx$, and $x^*Bx>0$, so $\lambda$ is real; for $\lambda_i\ne\lambda_j$, $x_i^*Ax_j=\lambda_jx_i^*Bx_j=\lambda_ix_i^*Bx_j$ gives $x_i^*Bx_j=0$. Cleanest proof: Cholesky $B=LL^*$ and change basis $x'=L^*x$, in which $x'^*y'=x^*By$ and $B^{-1}A$ becomes $L^*(B^{-1}A)L^{-*}=L^{-1}AL^{-*}$, which is Hermitian. Equivalently $MA$ is self-adjoint in the $M^{-1}$-inner product $\langle x,y\rangle=x^*M^{-1}y$: $\langle MAx,y\rangle=x^*A^*M^*M^{-1}y=\langle x,MAy\rangle$. This is exactly why CG in that inner product works.

**2. PCG from the split system, step by step** (Lecture19#p1-p2). Let $M=S^TS$, $\hat A=SAS^T$, $\hat b=Sb$, $\hat x=S^{-T}x$. CG on $\hat A\hat x=\hat b$ uses $\hat r=\hat b-\hat A\hat x=S(b-Ax)=Sr$, directions $\hat d$, and
$\hat\alpha=\frac{\hat r^T\hat r}{\hat d^T\hat A\hat d}$, $\hat\beta=\frac{\hat r_k^T\hat r_k}{\hat r_{k-1}^T\hat r_{k-1}}$. Set $d=S^T\hat d$ (so $\hat d=S^{-T}d$, and $\hat x_k=\hat x_{k-1}+\alpha\hat d$ becomes $x_k=x_{k-1}+\alpha d$). Then $\hat r^T\hat r=r^TS^TSr=r^TMr$; $\hat d^T\hat A\hat d=d^TS^{-1}SAS^TS^{-T}d=d^TAd$; and $\hat d_k=\hat r_k+\hat\beta\hat d_{k-1}$ becomes $d_k=S^TSr_k+\hat\beta d_{k-1}=Mr_k+\beta_kd_{k-1}$. Those are the boxed formulas. Only $M=S^TS$ enters.

**3. Why the spectrum is the right target.** $SAS^T=S^{-T}(S^TSA)S^T=S^{-T}(MA)S^T$ is similar to $MA$, so the Krylov polynomial argument bounds the error by $\min_{p(0)=1}\max_{\lambda\in\sigma(MA)}|p|$: all that matters is where the eigenvalues of $MA$ sit. For the full interval bound this is $\kappa(MA)$; but clusters and a few outliers help far more than $\kappa$ says (a root per outlier, a few roots per cluster; course-pages.txt#lec20, #lec22). So the goal is "clustered and away from 0", not only "small $\kappa$".

**4. Worked example (computed).** $A=\begin{pmatrix}100&1\\1&1\end{pmatrix}$: eigenvalues $\frac{101\pm\sqrt{9805}}2\approx100.01,\ 0.99$, $\kappa\approx101$. Jacobi preconditioner $M=D^{-1}=\mathrm{diag}(\frac1{100},1)$, $S=D^{-1/2}$: $SAS^T=\begin{pmatrix}1&0.1\\0.1&1\end{pmatrix}$ with eigenvalues $0.9,1.1$, $\kappa=\frac{11}9\approx1.22$. The preconditioner only fixed the bad scaling, which is the whole job of diagonal preconditioning.

**5. Every splitting is a preconditioner.** A stationary iteration $x_{k+1}=x_k+C^{-1}(b-Ax_k)$ ([[stationary-iterations-splitting]]) is Richardson with step 1 on $C^{-1}Ax=C^{-1}b$, so $M=C^{-1}$, and $\rho(I-C^{-1}A)<1$ says (in some sense) that $C^{-1}\approx A^{-1}$. In F25's convention $A=L+D+U$: $C_J=D$, $C_{GS}=D+L$, $C_{SOR}=\frac1\omega(D+\omega L)$. Symmetric Gauss-Seidel (a forward then a backward sweep) has $M=C^{-1}=(D+U)^{-1}D(D+L)^{-1}$; for symmetric $A$, $U=L^T$, so $M=S^TS$ with $S=D^{1/2}(D+L)^{-1}$ is HPD and PCG applies (Lecture19#p3). Matrix-free: $C^{-1}Ax=[I-C^{-1}(C-A)]x$ costs one product with $C-A$ and one solve with $C$ (useful when $C-A$ is cheaper to apply than $A$).

**6. Preconditioned steepest descent is approximate Newton** (course-pages.txt#lec23). For $f=\frac12x^TAx-b^Tx$ the Newton step is $-A^{-1}\nabla f$; $d=Mr=-M\nabla f$ with $M\approx A^{-1}$ is Newton with an approximate Hessian inverse. Same statement for gradient descent with preconditioner $P$: $x_{t+1}=x_t-P^{-1}\nabla f$ has rate set by $\kappa(P^{-1/2}QP^{-1/2})$, $P=\frac1hI$ is GD, $P=\frac1h\nabla^2f$ is damped Newton (6.7220 L24#p4-p5; [[newton-local-convergence]]).

## Variants and scaling up

- **Left vs right vs split** (taught directly): GMRES with left preconditioning minimises $\|M(b-Ax)\|$ (the preconditioned residual), right preconditioning minimises the true $\|b-Ax\|$ and has the same operator spectrum ($AM$ vs $MA$ are similar); PCG needs the symmetric split form or the $M^{-1}$-inner product.
- **Choices** (course-pages.txt#lec21): Jacobi / block Jacobi (short-range, so poor for grid discretisations where $\kappa$ comes from long wavelengths, good for diagonally dominant matrices from spectral and integral-equation methods); incomplete LU / incomplete Cholesky (drop fill from [[sparse-direct-fill-in]] by a threshold or a pattern); multigrid ([[multigrid-two-grid]]); fast Kronecker-sum / FFT solvers as preconditioners for variable-coefficient problems ([[kronecker-sum-separable-operators]]); randomised/sketching preconditioners (vocab).
- **Operator (Riesz-map) preconditioning**: on a FE discretisation the iteration count grows like $\sqrt\kappa=O(h^{-1})$ for CG unless $M$ is the inverse of the Gram matrix of the right norm, giving mesh-independent counts ([[riesz-map-dual-space]]; C6.4 Rem 4.2.6, §9.5; [[pinn-operator-preconditioning]] for the PINN analogue).
- **Optimisation preconditioners**: mirror descent with a quadratic mirror map is preconditioned GD; AdaGrad/Adam are diagonal adaptive preconditioners, and Adam's edge of stability is set by the preconditioned sharpness $\lambda_1(P^{-1}H)$ ([[mirror-descent-bregman]]; [[edge-of-stability-central-flows]]); $\mu$P per-layer learning rates are a block-diagonal preconditioner chosen for width invariance ([[mup-width-scaling]]); a noise-matched preconditioner raises the critical batch size ([[sgd-noisy-quadratic]]); PDHG is a preconditioned proximal point method ([[pdhg-preconditioned-ppm]]).
- **Adjoint problems reuse the forward preconditioner**: $A^T$ has the same spectrum and condition number as $A$ (lec26.pdf#p2; [[adjoint-method]]).
- **Quality vs cost**: a preconditioner is worthwhile only if applying $M$ is cheap relative to the Krylov iterations saved. Johnson's warning (course-pages.txt#lec17): there is no bulletproof iterative method, and preconditioning is "even more problem-dependent", often trial and error.

## Recognition

- GMRES($k$) stalls, CG takes iteration counts that grow with the mesh, or $\kappa$ is huge from scaling: look for $M$.
- A structured part of $A$ (diagonal, a constant-coefficient operator, a coarse grid, an incomplete factorisation) that can be inverted cheaply: that is the preconditioner.
- "Newton with an approximate Hessian", "adaptive step sizes per coordinate", "the right norm for the residual": preconditioning in disguise.
- Eigenvalues of $MA$ real and $M^{-1}$-orthogonal eigenvectors: HPD $M$ and Hermitian $A$ (exam15 P3).

## Applications

- Need for preconditioning: GMRES($k$) failing to converge; find an easy-to-invert $M$ with $M^{-1}A$ clustered and not nearly defective (sources/18.335/course-pages.txt#lec20); left/right preconditioning, the list of ideas, Jacobi's short range (#lec21); PCG derivation, approximate Newton view, solver rules (#lec23); "no bulletproof method" (#lec17).
- **[exam] Spring 2015 midterm P3** (sources/18.335/exam15.pdf#p1-p2; official solution sources/18.335/exam15sol.pdf#p2): $B^{-1}A$ has real eigenvalues and $B$-orthogonal eigenvectors; $B$-inner-product MGS ("SR" factorisation) in $\Theta(m^3)$ by cancelling $B^{-1}$ against the $B$ in the dot product; Cholesky change of basis; the solution notes "Lanczos-like algorithms for $Ax=\lambda Bx$"; (c) SR iteration on $B^{-1}A$ converges to the $B$-orthonormal eigenvectors.
- PCG derived with $M=S^TS$, symmetric GS as split form $S=D^{1/2}(D+L)^{-1}$; stationary iterations as preconditioners, matvec trick $C^{-1}Ax=[I-C^{-1}(C-A)]x$ (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture19.pdf#p1-p4; sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p10) [F25 only].
- The adjoint's preconditioner and the inverse-design example's slow unpreconditioned CG ("could be improved if we found a good preconditioner"; sources/18.335/lec26.pdf#p2, #p5).
- Inside Newton-Krylov: the linear solves for $F'(x)s=-F(x)$ are preconditioned GMRES ([[newton-krylov-jfnk]], [[inexact-newton-forcing]]).
- Cross-course instances (homed elsewhere): Newton as the Hessian preconditioner and preconditioned GD rate $\kappa(P^{-1/2}QP^{-1/2})$ (6.7220 L24 Table 2); mirror descent / AdaGrad (6.7220 R10S#p3-p4); PDHG as preconditioned PPM (6.7220 L23#p4-p5, L24#p2-p3); $\mu$P and Adam's preconditioned sharpness (18.S995); Riesz-map operator preconditioning (C6.4); PINN ill-conditioning (AISE).

Note (errata): Fall_18.335_Lecture10.pdf#p10 prints $C_{GS}=D-L$ and $C_{SOR}=\frac1\omega(D-\omega L)$, Saad's sign convention ($A=D-E-F$); in F25's own $A=L+D+U$ convention these are $D+L$ and $\frac1\omega(D+\omega L)$ (used above).

## Facets

- statement
- derivation
- recognition
- applications
- left-vs-right
- cluster-not-just-kappa
- pcg-m-inner-product
- split-preconditioning-SAS*
- cholesky-change-of-basis
- stationary-iteration-as-preconditioner
- jacobi-block-jacobi
- ilu-ic
- multigrid-preconditioner
- approximate-newton-view
- cost-vs-quality-tradeoff
- problem-dependence

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
