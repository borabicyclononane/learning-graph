---
id: conjugate-gradient
title: Conjugate gradient: minimise the energy over the whole Krylov space with a short recurrence
areas: [18.335]
prereqs: [krylov-polynomial-argument, arnoldi-lanczos, descent-lemma-rate-hierarchy, conditioning-condition-number, min-max-rayleigh]
confusable: [nesterov-acceleration, momentum-heavy-ball, gmres, chebyshev-acceleration]
shares_idea: [galerkin-cea-quasioptimality, nesterov-acceleration, momentum-heavy-ball, chebyshev-acceleration, gaussian-quadrature-orthogonal-polynomials, broyden-secant, anderson-acceleration, adjoint-hessian-action, differentiable-physics-training, weak-formulation-lax-milgram, riesz-map-dual-space]
sources: [sources/18.335/course-pages.txt#lec21, sources/18.335/course-pages.txt#lec22, sources/18.335/course-pages.txt#lec23, sources/18.335/course-pages.txt#lec25, sources/18.335/exam08.pdf#p1, sources/18.335/exam08.pdf#p2, sources/18.335/exam08sol.pdf#p2, sources/18.335/lec26.pdf#p3, sources/18.335/lec26.pdf#p4, sources/18.335/lec26.pdf#p5, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture16.pdf#p6, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture16.pdf#p7, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture17.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture17.pdf#p9, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p2, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p3, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p4, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p5, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p6, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p7, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p8, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p9, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p10, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p11, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture19.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture19.pdf#p2, sources/18.335/github-fall2025/notes/painless-conjugate-gradient.pdf#p12, sources/18.335/github-fall2025/notes/painless-conjugate-gradient.pdf#p36, sources/18.335/github-fall2025/notes/painless-conjugate-gradient.pdf#p42, sources/18.335/github-fall2025/notes/painless-conjugate-gradient.pdf#p47, sources/18.335/github-fall2025/psets/pset3.pdf, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell10, sources/sciml/pbdl-book/diffphys.md]
---

## Statement

The move: for Hermitian positive definite $A$, turn $Ax=b$ into **minimising the energy** $f(x)=\frac12x^TAx-b^Tx$ (F25; 2019 uses $f(x)=x^*Ax-x^*b-b^*x$, course-pages.txt#lec21), equivalently $\|x-x_*\|_A^2$ up to a constant. Steepest descent minimises along one direction at a time and zig-zags in $O(\kappa)$ steps. CG asks each step to minimise over the **whole** Krylov space $x_0+\mathcal K_k$; that forces the search directions to be $A$-conjugate, which Gram-Schmidt on the residuals would enforce, and then a "Lanczos-like miracle" kills all but one Gram-Schmidt coefficient, leaving a two-term update with one matvec and $O(n)$ memory per step.

F25 algorithm (Lecture18#p7): $r_0=b-Ax_0$, $d_0=r_0$; for $k=1,2,\dots$: $w_{k-1}=Ad_{k-1}$,
$$\boxed{\alpha_{k-1}=\frac{r_{k-1}^Tr_{k-1}}{d_{k-1}^Tw_{k-1}},\ x_k=x_{k-1}+\alpha_{k-1}d_{k-1},\ r_k=r_{k-1}-\alpha_{k-1}w_{k-1},\ \beta_k=\frac{r_k^Tr_k}{r_{k-1}^Tr_{k-1}},\ d_k=r_k+\beta_kd_{k-1}}$$
(the first $\alpha$ is printed as $d_{k-1}^Tr_{k-1}/d_{k-1}^Tw_{k-1}$, equal by $d_{k-1}^Tr_{k-1}=r_{k-1}^Tr_{k-1}$). 2019 indexing (exam08.pdf#p1): $x_0=0,r_0=b,d_0=r_0$; $\alpha_n=\frac{r_{n-1}^*r_{n-1}}{d_{n-1}^*Ad_{n-1}}$, $x_n=x_{n-1}+\alpha_nd_{n-1}$, $r_n=r_{n-1}-\alpha_nAd_{n-1}$, $d_n=r_n+d_{n-1}\frac{r_n^*r_n}{r_{n-1}^*r_{n-1}}$.

Key facts: $\mathrm{span}\{d_0..d_{k-1}\}=\mathrm{span}\{r_0..r_{k-1}\}=\mathcal K_k(A,r_0)$; $r_i\perp r_k$; $d_i^TAd_k=0$ ($i\ne k$); $\|x_k-x_*\|_A=\min_{x\in x_0+\mathcal K_k}\|x-x_*\|_A\le2\big(\frac{\sqrt\kappa-1}{\sqrt\kappa+1}\big)^k\|x_0-x_*\|_A$.

Read it as: CG is the Galerkin method on Krylov spaces in the energy inner product, run as a short recurrence; it automatically adapts to the spectrum (clusters, outliers) with no parameters.

## Why it works

**0. Energy and line search** (Lecture18#p1-p3). $\nabla f=Ax-b=-r$, and $f(x+\alpha y)=f(x)+\alpha y^T(Ax-b)+\frac{\alpha^2}2y^TAy$, so the exact line search along $d$ is $\alpha=\frac{d^Tr}{d^TAd}$, and the new residual $r_{k}=r_{k-1}-\alpha Ad_{k-1}$ satisfies $d_{k-1}^Tr_k=0$. Steepest descent ($d=r$): consecutive residuals are orthogonal (zig-zag), and with the best fixed step $\|x_k-x_*\|_A\le(\frac{\kappa-1}{\kappa+1})^k\|x_0-x_*\|_A$, i.e. $O(\kappa\log\frac1\varepsilon)$ steps (Lecture18#p4-p5; course-pages.txt#lec21: "the number of steps is proportional to $\kappa(A)$"; Shewchuk §4, §6, painless-conjugate-gradient.pdf#p12-p26).

**1. Global optimality forces conjugacy** (Lecture18#p5-p6). After $k$ one-dimensional steps $x_k=x_0+\sum_{i<k}\alpha_id_i$. Demand $f(x_k)=\min_{x_0+\mathrm{span}\{d_i\}}f$: $\partial_{\alpha_j}f=d_j^T(Ax_k-b)=-d_j^Tr_k=0$ for all $j<k$ (property ★). Expanding $d_j^T(Ax_k-b)=d_j^T(Ax_{j+1}-b)+\sum_{i=j+1}^{k-1}\alpha_id_j^TAd_i$, and the first term is $-d_j^Tr_{j+1}=0$ by the $j$-th line search. So the *local* line searches are *globally* optimal iff $d_j^TAd_i=0$ for $j<i$: **$A$-conjugate directions**.

**2. Build them by Gram-Schmidt on residuals in the $A$-inner product:** $d_k=r_k-\sum_{i<k}\frac{d_i^TAr_k}{d_i^TAd_i}d_i$ (needs all old $d_i$: "not a great idea").

**3. The miracle** (Lecture18#p6-p7). (a) $d_j^Tr_k=0$, $j<k$: that is ★. (b) $r_i^Tr_k=0$, $i<k$: $r_i=d_i+\sum_{j<i}(\cdot)d_j$, and each $d_j\perp r_k$. (c) $d_i^TAr_k=0$ for $i\le k-2$: from $r_{i+1}=r_i-\alpha_iAd_i$, $Ad_i=(r_i-r_{i+1})/\alpha_i$, so $d_i^TAr_k=(r_i-r_{i+1})^Tr_k/\alpha_i=0$ by (b) when $i+1<k$. Only the $i=k-1$ Gram-Schmidt term survives: $d_k=r_k+\beta_kd_{k-1}$ with $\beta_k=-\frac{d_{k-1}^TAr_k}{d_{k-1}^TAd_{k-1}}=\frac{(r_k-r_{k-1})^Tr_k}{\alpha_{k-1}d_{k-1}^TAd_{k-1}}=\frac{r_k^Tr_k}{d_{k-1}^Tr_{k-1}}=\frac{r_k^Tr_k}{r_{k-1}^Tr_{k-1}}$ (using (b), the definition of $\alpha_{k-1}$, and $d_{k-1}^Tr_{k-1}=r_{k-1}^Tr_{k-1}$ from (a)).

**4. It is a Krylov method** (Lecture18#p7). Induction: if $\mathrm{span}\{d_0..d_{k-1}\}=\mathcal K_k$ then $r_k=r_{k-1}-\alpha_{k-1}Ad_{k-1}\in\mathcal K_{k+1}$ and $d_k\in\mathcal K_{k+1}$; the $r_i$ are mutually orthogonal and nonzero (until convergence), hence independent, so $\mathcal K_{k+1}=\mathrm{span}\{r_0..r_k\}=\mathrm{span}\{d_0..d_k\}$. Therefore $\|x_k-x_*\|_A=\min_{x_0+\mathcal K_k}\|x-x_*\|_A=\min_{q(0)=1}\|q(A)e_0\|_A$, and the Chebyshev polynomial gives $2(\frac{\sqrt\kappa-1}{\sqrt\kappa+1})^k$: $k=O(\sqrt\kappa\log\frac1\varepsilon)$ (Lecture18#p8-p9; Shewchuk eqs. (51)-(52), painless-conjugate-gradient.pdf#p42; full derivation in [[krylov-polynomial-argument]]).

**5. Galerkin / Lanczos view** (Lecture17#p1; Lecture18#p10 Remark 2; Lecture16#p6-p7). Minimising $\|e\|_A$ over $x_0+\mathcal K_k$ $\iff$ $e_k\perp_A\mathcal K_k$ $\iff$ $r_k\perp\mathcal K_k$: the FOM / Galerkin condition with $\mathcal L=\mathcal K$, which for HPD $A$ is Lanczos: $T_ky_k=\beta e_1$, $x_k=x_0+Q_ky_k$, and $T_k$ is guaranteed invertible (Lecture16#p6, "FOM is mathematically equivalent to CG for Hermitian A"). CG is this solve done by an LU factorisation of the tridiagonal $T_k$, updated one row at a time (F25 pset3 P3). Céa holds with constant 1 in the energy norm ([[galerkin-cea-quasioptimality]]).

## Variants and scaling up

- **Preconditioned CG** (Lecture19#p1-p2; course-pages.txt#lec23). $MA$ is not symmetric, but for $M=S^TS$ HPD, run CG on $SAS^T(S^{-T}x)=Sb$ and change variables back ($r'=Sr$, $x'=S^{-T}x$, $d'=S^{-T}d$): only $d_k=Mr_k+\beta_kd_{k-1}$, $\beta_k=\frac{r_k^TMr_k}{r_{k-1}^TMr_{k-1}}$, $d_0=Mr_0$ and the $\alpha$ numerator change. Equivalently CG in the $M^{-1}$-inner product, where $MA$ is self-adjoint ("the apparent non-Hermitian-ness of $MA$ is not actually a problem as long as $M$ is Hermitian positive-definite"). Rate set by $\kappa(MA)$. $d=Mr$ alone is preconditioned steepest descent = approximate Newton ([[preconditioning]]).
- **CG on the normal equations** (Lecture18#p10-p11; Shewchuk §13, painless-conjugate-gradient.pdf#p47). GMRES minimises $\|x-x_*\|_{A^TA}$; applying CG to $A^TAx=A^Tb$ (CGN/CGNR) squares the condition number, rate only $O((1-1/\kappa(A))^k)$; CGNE solves $AA^Tz=b$, $x=A^Tz$. Both need $A^Tv$, so they are not matrix-free with finite-difference Jacobians (Kelley, SIAMFANLCh3.ipynb#cell10).
- **Singular PSD, consistent $b$** (exam08 P3): residuals and directions stay $\perp\mathcal N(A)$, so CG never touches the null-space component of $x$; it is CG on $A$ restricted to its range, converging to $\sum_{i>k}\frac{\beta_i}{\lambda_i}q_i$ (from $x_0=0$) in $O(\sqrt{\lambda_m/\lambda_{k+1}})$ iterations; a nonzero $x_0$ keeps its null-space part; $b=0$ with random $x_0$ converges to a null vector.
- **Nonlinear CG** (course-pages.txt#lec25): $r=-\nabla f$, numerical line minimisation, Polak-Ribière with resets; near a minimum $f$ is nearly quadratic so CG accelerates. Used as the optimiser in Johnson's adjoint inverse-design example (lec26.pdf#p4-p5: 500-5000 cg iterations; "could be improved if we found a good preconditioner").
- **BiCG** (course-pages.txt#lec23): PCG on the Hermitian indefinite $B=\begin{pmatrix}0&A\\A^*&0\end{pmatrix}$ with "preconditioner" $\begin{pmatrix}0&I\\I&0\end{pmatrix}$: still conjugacy and a Krylov method, but a saddle point, so it can break down when $d^*Bd=0$; "almost never use plain biCG"; stabilised descendants BiCGSTAB($\ell$), QMR ([[gmres]]).
- **MINRES / SYMMLQ** (vocab): Hermitian indefinite; MINRES is GMRES with Lanczos (Lecture17#p9; course-pages.txt#lec21 further reading).
- **Truncated CG (Steihaug)**: in Newton-CG, stop on negative curvature $d^THd\le0$ and keep a descent direction; CG preconditioned by the regularisation (prior) operator gives mesh-independent iteration counts set by the number of prior-preconditioned Hessian eigenvalues above 1 (U16: hIPPYlib, https://github.com/hippylib/hippylib, hippylib/algorithms/cgsolverSteihaug.py; Petra-Stadler 2011 §4; [[adjoint-hessian-action]]).
- **Differentiable physics**: the pressure solve $(\nabla^2)^{-1}b$ is done by CG; since $\nabla^2$ is symmetric, the backward pass reuses the same CG solver instead of storing its iterates; NNs can learn CG initial guesses (sources/sciml/pbdl-book/diffphys.md, lines 421-440; [[differentiable-physics-training]]).
- **Mesh independence**: on FE discretisations CG counts grow like $\sqrt\kappa=O(h^{-1})$ unless preconditioned by the Riesz map (sources/C6.4/farrell-notes.pdf §9.5, printed p75; [[riesz-map-dual-space]]).
- Bridges (taught directly, memory-sourced): BFGS with exact line search on a convex quadratic generates the CG directions (Nocedal-Wright ch. 6; 18.335 lec30.pdf#p3 only states quadratic termination in $n$ steps) ([[broyden-secant]]); CG/Lanczos coefficients are the Gauss quadrature of the spectral measure of $r_0$ (Golub-Meurant) ([[gaussian-quadrature-orthogonal-polynomials]]).

## Recognition

- HPD (SPD) system, large, sparse or matrix-free: CG, preconditioned if $\kappa$ grows with refinement.
- Symmetric but indefinite: not CG (MINRES); non-symmetric: GMRES / BiCGSTAB, or CGNR only if $A^T$ is cheap and $\kappa$ small.
- "Minimise a convex quadratic with only Hessian-vector products": CG (Newton-CG, Gauss-Newton, Hessian actions by adjoints).
- Versus [[nesterov-acceleration]] / [[momentum-heavy-ball]]: all reach $\sqrt\kappa$; CG needs no $\mu,L$ and is optimal over Krylov spaces, but only for quadratics and needs inner products; Nesterov works for smooth strongly convex $f$ with known parameters; Chebyshev needs the interval but no inner products ([[chebyshev-acceleration]]).
- A residual that stalls then drops fast: outliers being removed one step each, or a cluster being resolved.

## Applications

- Steepest descent, zig-zag, $O(\kappa)$ steps; CG derived by demanding optimality over the Krylov space; the three-term recurrence; convergence: exact in $m$ steps (useless), $\sqrt\kappa$ (pessimistic), superlinear for clusters (sources/18.335/course-pages.txt#lec21, #lec22).
- Full step-by-step derivation, properties 1)-3), span equalities, convergence (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p1-p11) [F25 only]; Shewchuk §7-8 (painless-conjugate-gradient.pdf#p27-p37).
- **[exam] Fall 2008 midterm P3(a)-(d)**: CG on a PSD matrix (sources/18.335/exam08.pdf#p1-p2; official solution sources/18.335/exam08sol.pdf#p2).
- CG on a singular projected system in practice: the eigenvalue-adjoint equation solved by unpreconditioned `pcg` on singular $A-E$ with right-hand side projected into the range (sources/18.335/lec26.pdf#p3-p5): the exam08 P3 situation in a real calculation.
- **[pset] F25 pset3 P3**: derive CG from the FOM/Lanczos recurrence by LU of $T_k$ (sources/18.335/github-fall2025/psets/pset3.pdf) [F25 only]; no official solution.
- PCG derivation via $M=S^TS$ (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture19.pdf#p1-p2) [F25 only]; 2019 statement (course-pages.txt#lec23).
- CGN/CGNR rate (Lecture18#p10-p11); Kelley on CGNR/CGNE (SIAMFANLCh3.ipynb#cell10).
- Nonlinear CG and LOBPCG (course-pages.txt#lec25); nonlinear CG in adjoint inverse design (lec26.pdf#p4-p5).
- BiCG as augmented PCG (course-pages.txt#lec23).
- 1D Poisson: $\kappa(K)=\cot^2(\pi h/2)\approx4/(\pi^2h^2)$, so $O(N)$ CG iterations (U9; [[discrete-laplacian-spectrum]]).
- CG is Galerkin/Ritz on Krylov spaces, $O(N)$ per iteration for sparse $A$ (sources/C6.4/farrell-notes.pdf §9.5, printed p75; U13).
- Steihaug truncation and prior-preconditioned CG in Newton-CG for inverse problems (U16, hIPPYlib).
- Reusing the forward CG solver in the backward pass (sources/sciml/pbdl-book/diffphys.md; U18).

## Facets

- statement
- derivation
- recognition
- applications
- quadratic-energy-equivalence
- exact-line-search-alpha
- steepest-descent-zigzag-kappa
- global-optimality-forces-conjugacy
- a-conjugacy
- line-search-orthogonality
- residual-orthogonality
- gram-schmidt-miracle
- cg-recurrence
- krylov-span-equalities
- cg-is-galerkin-energy-norm
- cg-from-lanczos-lu
- pcg-change-of-variables
- cg-on-psd-null-space
- cgne-squares-kappa
- nonlinear-cg-polak-ribiere
- bicg-as-augmented-pcg
- steihaug-truncation
- minres-symmlq (vocab)

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
