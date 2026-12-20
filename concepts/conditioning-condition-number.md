---
id: conditioning-condition-number
title: Conditioning: condition numbers, norms and perturbation bounds
areas: [18.335]
prereqs: [svd-low-rank-approximation, min-max-rayleigh]
confusable: [eigenvalue-perturbation-nonnormality, descent-lemma-rate-hierarchy]
shares_idea: [tikhonov-regularization, newton-local-convergence, augmented-lagrangian-admm, gd-quadratic-stability, pinn-operator-preconditioning, inexact-newton-forcing, inf-sup-babuska-brezzi]
sources: [sources/18.335/course-pages.txt#lec4, sources/18.335/course-pages.txt#lec5, sources/18.335/lec4.pdf#p1-p2, sources/18.335/lec3-1.pdf#p1, sources/18.335/pset2.pdf#p1, sources/18.335/pset2sol.pdf#p3-p4, sources/18.335/exam19.pdf#p1, sources/18.335/exam19sol.pdf#p1, sources/18.335/exam11sol.pdf#p2, sources/18.335/exam12sol.pdf#p1, sources/18.335/exam13sol.pdf#p1-p2, sources/18.335/exam15sol.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture3.pdf#p3-p7, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture4.pdf#p1-p8, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture5.pdf#p1-p7, sources/18.335/github-fall2025/psets/pset1.pdf#p2, sources/18.335/github-fall2025/psets/pset2.pdf#p2, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell16, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p4]
---

## Statement

The move: before blaming an algorithm for an inaccurate answer, measure the *problem*. Linearize it and compute its relative condition number, the worst-case amplification of a relative input perturbation into a relative output perturbation. A backward-stable algorithm then loses about $\log_{10}\kappa$ digits and no more; if the answer is worse than that, the algorithm is at fault.

Definitions (course-pages L5; TB 12):
$$\kappa(x)=\lim_{\delta\to0}\sup_{\|\delta x\|\le\delta}\frac{\|\delta f\|/\|f(x)\|}{\|\delta x\|/\|x\|}=\frac{\|J(x)\|\,\|x\|}{\|f(x)\|}\quad(f\text{ differentiable, }J\text{ its Jacobian, induced norm}).$$
- For $f(x)=Ax$: $\kappa=\|A\|\|x\|/\|Ax\|\le\kappa(A)$, where $\kappa(A)=\|A\|\|A^{-1}\|$; the same bound covers $x=A^{-1}b$.
- In the 2-norm, $\kappa_2(A)=\sigma_1/\sigma_n$. For non-square A, $\kappa(A)=\sup_x\frac{\|Ax\|}{\|x\|}\cdot\sup_x\frac{\|x\|}{\|Ax\|}$.

Perturbation theorem (F25 Lecture4 p3-p4): if $(A+\Delta A)\hat x=b+\Delta b$ with $\|\Delta A\|\le\varepsilon\|A\|$, $\|\Delta b\|\le\varepsilon\|b\|$ and $\varepsilon\kappa(A)<1$, then
$$\boxed{\frac{\|\hat x-x\|}{\|x\|}\le\frac{\kappa(A)}{1-\kappa(A)\|\Delta A\|/\|A\|}\Big(\frac{\|\Delta A\|}{\|A\|}+\frac{\|\Delta b\|}{\|b\|}\Big),\qquad\text{forward error}\lesssim\kappa\times\text{backward error}.}$$
Residual bound: $\frac1{\kappa(A)}\frac{\|r\|}{\|b\|}\le\frac{\|\hat x-x\|}{\|x\|}\le\kappa(A)\frac{\|r\|}{\|b\|}$, where $r=b-A\hat x$.

Read it as: $\kappa$ belongs to the exact mathematical problem, not to roundoff (course-pages L5). Backward stability makes the backward error $O(\epsilon_{machine})$, and $\kappa$ converts that into the forward error.

## Why it works

**Jacobian formula** (course-pages L5). To first order $\delta f=J\delta x$, so the sup of $\|\delta f\|/\|\delta x\|$ is the induced norm $\|J\|$. Multiply by $\|x\|/\|f\|$ to make both errors relative.

**Forward error ≤ κ × backward error** (course-pages L5). If $\tilde f(x)=f(\tilde x)$ with $\|\tilde x-x\|/\|x\|=\eta$, then by the definition of $\kappa$, $\|\tilde f(x)-f(x)\|/\|f(x)\|\le\kappa\,\eta+o(\eta)$. For a backward-stable algorithm $\eta=O(\epsilon_{machine})$ ([[floating-point-backward-stability]]).

**Matrix-vector product.** $J=A$, so $\kappa=\|A\|\|x\|/\|Ax\|$. Writing $x=A^{-1}(Ax)$ gives $\|x\|\le\|A^{-1}\|\|Ax\|$, hence $\kappa\le\|A\|\|A^{-1}\|$. Solving $Ax=b$ is the product $A^{-1}b$, so the same bound applies with A and $A^{-1}$ swapped.

**2-norm via Rayleigh quotients** (course-pages L5). $\|Ax\|^2/\|x\|^2=x^*A^*Ax/x^*x$ is a Rayleigh quotient of the Hermitian PSD matrix $A^*A$, so it lies between $\lambda_{min}(A^*A)$ and $\lambda_{max}(A^*A)$ ([[min-max-rayleigh]]). Hence $\|A\|_2=\sqrt{\lambda_{max}(A^*A)}=\sigma_1$ and $\sup\|x\|/\|Ax\|=1/\sqrt{\lambda_{min}(A^*A)}=1/\sigma_n$ ([[svd-low-rank-approximation]]). This also gives $\kappa_2(A^*A)=\kappa_2(A)^2$, why normal equations are dangerous.

**Neumann lemma** (F25 pset1 P3b; F25 Lecture4 p3). For any submultiplicative matrix norm with $\|I\|=1$ and $\|B\|<1$: $I+B$ is invertible, $(I+B)^{-1}=\sum_{k\ge0}(-B)^k$, and $\|(I+B)^{-1}\|\le\sum\|B\|^k=\frac1{1-\|B\|}$.

**Perturbation theorem** (F25 Lecture4 p3-p4), step by step.
1. Factor $A+\Delta A=A(I+A^{-1}\Delta A)$. Here $\|A^{-1}\Delta A\|\le\|A^{-1}\|\|\Delta A\|=\kappa\|\Delta A\|/\|A\|<1$, so by Neumann $\|(A+\Delta A)^{-1}\|\le\frac{\|A^{-1}\|}{1-\kappa\|\Delta A\|/\|A\|}$.
2. Subtract $Ax=b$ from the perturbed system: $(A+\Delta A)(\hat x-x)=\Delta b-\Delta A\,x$.
3. Take norms: $\|\hat x-x\|\le\frac{\|A^{-1}\|}{1-\kappa\|\Delta A\|/\|A\|}(\|\Delta b\|+\|\Delta A\|\|x\|)$.
4. Divide by $\|x\|$ and use $\|b\|\le\|A\|\|x\|$, i.e. $\frac{\|\Delta b\|}{\|x\|}\le\|A\|\frac{\|\Delta b\|}{\|b\|}$. Factor out $\|A\|\|A^{-1}\|=\kappa$ to get the boxed bound.

**Residual bound** (F25 Lecture4 p3). $r=A(x-\hat x)$. Upper: $\|x-\hat x\|\le\|A^{-1}\|\|r\|$ and $1/\|x\|\le\|A\|/\|b\|$. Lower: $\|r\|\le\|A\|\|x-\hat x\|$ and $\|x\|\le\|A^{-1}\|\|b\|$. A small residual therefore proves a small error only when $\kappa$ is modest.

**Norm equivalence** (lec4 p1-p2). On a finite-dimensional space, compare any norm with $\|\cdot\|_1$: the norm is continuous, the $\|\cdot\|_1$ unit sphere is compact, so by the extreme value theorem $c_1\|x\|_1\le\|x\|\le c_2\|x\|_1$. Consequently conditioning and stability statements with $O(\cdot)$ constants do not depend on the choice of norm.

**Worked example.** $A=\begin{psmallmatrix}1&1\\1&1.0001\end{psmallmatrix}$, $b=(2,2.0001)$, so $x=(1,1)$. $A^{-1}=10^4\begin{psmallmatrix}1.0001&-1\\-1&1\end{psmallmatrix}$, so in the $\infty$-norm (max row sum) $\kappa_\infty=2.0001\times2.0001\cdot10^4\approx4\times10^4$. Change $b_2$ to $2.0002$, a relative change of $5\times10^{-5}$. The new solution is $\hat x=10^4(2.0002-2.0002,\,-2+2.0002)=(0,2)$, a relative change of 1. The amplification is $2\times10^4\le\kappa_\infty$: about 4-5 digits are lost, and no algorithm can avoid it.

## Variants and scaling up

- **Two meanings of κ.** Here $\kappa$ is *sensitivity*. In gradient descent, Chebyshev and CG it is an *iteration count* ($\kappa\log\frac1\epsilon$ vs $\sqrt\kappa\log\frac1\epsilon$; [[descent-lemma-rate-hierarchy]], [[gd-quadratic-stability]]). For an SPD quadratic the two numbers coincide, $\kappa_2(H)=L/\mu$. For least squares $f=\frac12\|Ax-b\|^2$ the iteration count sees $\kappa(A)^2$. Newton's rate does not depend on $\kappa$ because it rescales by the inverse Hessian (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p4; [[newton-local-convergence]]). A large quadratic-penalty weight $\rho$ makes the Hessian's $\kappa\sim\rho$, which motivates augmented Lagrangians ([[augmented-lagrangian-admm]]).
- **Nonlinear residual vs error** (Kelley): near a root, $\frac{\|e\|}{4\|e_0\|\kappa(F'(x^*))}\le\frac{\|F(x)\|}{\|F(x_0)\|}\le\frac{4\kappa(F'(x^*))\|e\|}{\|e_0\|}$, so a relative-residual stopping test is trustworthy only when the Jacobian is well conditioned (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell16). The same factor appears in the inexact-Newton error recursion ([[inexact-newton-forcing]]).
- **Least-squares sensitivity** (Wedin 1973, stated in F25 Lecture5 p6-p7 with proof deferred to Higham Thm 20.1) **[F25 only]**: for full-column-rank $A$, $A+\Delta A$ with relative perturbations $\le\varepsilon$ and $\kappa_2\varepsilon<1$, $\frac{\|\hat x-x\|_2}{\|x\|_2}\le\frac{\kappa_2\varepsilon}{1-\kappa_2\varepsilon}\big(2+(\kappa_2+1)\frac{\|r\|_2}{\|A\|_2\|x\|_2}\big)$ and $\frac{\|r-s\|_2}{\|b\|_2}\le(1+2\kappa_2)\varepsilon$, where $r=b-Ax$ and $s$ is the residual of the perturbed problem. So the sensitivity is $\kappa$ when the residual is small and $\kappa^2$ otherwise ([[qr-least-squares]]).
- **Distance to singularity**: $1/\kappa_2(A)=\min\{\|\Delta A\|_2/\|A\|_2:A+\Delta A\text{ singular}\}$, attained by removing $\sigma_n u_nv_n^*$ (optional depth: Trefethen & Bau Lecture 12; it follows from Eckart-Young with $k=n-1$).
- **Regularization trade-off** (F25 Lecture4 p7-p8, Lecture5 p1-p2) **[F25 only]**: for SPD A, $(A+\alpha I)\hat x=b$ has conditioning $\frac{\lambda_1+\alpha}{\lambda_n+\alpha}$ but bias of relative size about $\frac\alpha{\lambda_n+\alpha}$; balancing bias against roundoff gives $\alpha\sim\lambda_1\epsilon_{mach}$ ([[tikhonov-regularization]]).
- **Eigenvalues are a different problem.** $\kappa(A)$ governs $Ax=b$; the sensitivity of eigenvalues is governed by $\kappa(V)$ of the eigenvector matrix (Bauer-Fike, [[eigenvalue-perturbation-nonnormality]]). A Hermitian matrix can have enormous $\kappa(A)$ and perfectly conditioned eigenvalues.
- **Continuous analogues.** In Galerkin/FEM theory the "condition number" is a stability constant measured in the problem's own norms ($V$ and its dual), not the Euclidean $\kappa$ of the stiffness matrix, which grows like $h^{-2}$ (see [[inf-sup-babuska-brezzi]] for the C6.4 source). For PINNs the residual-to-error bound $\|u-u_\theta\|\le C\|R_\theta\|$ plays the role of the residual bound, and the training Gram matrix's $\kappa$ controls GD (see [[pinn-operator-preconditioning]]).

## Recognition

- An answer is inaccurate and you must decide whether the method or the problem is to blame: compute $\kappa$ first.
- The output involves a difference of nearly equal quantities, a root, an eigenvalue or a minimizer: expect large $\kappa$ (cancellation, $|x\cos x/\sin x|$, polynomial roots, flat minima).
- "Is a small residual good enough?": the residual bound, with its factor $\kappa$ either way.
- A method forms $A^*A$, or squares the operator: conditioning squares.
- A rate depends on $L/\mu$ or on "the condition number": decide whether it is sensitivity or iteration count.
- Adding columns, constraints or polynomial degree: $\kappa$ can only grow (subset-of-columns argument).

## Applications

- Examples: $\kappa(\sqrt x)=\tfrac12$; summation has $\kappa=\sum|x_i|/|\sum x_i|$, the bracket in the naive-summation error bound (sources/18.335/lec3-1.pdf#p1); matrix-vector products and $A^{-1}b$ (sources/18.335/course-pages.txt#lec5; TB 12).
- [pset] $g(A)=Ax$ with the Frobenius norm on inputs: the Jacobian with respect to the row-stacked entries is block-diagonal with blocks $x^T$, so $\|J\|=\|x\|_2$ and $\kappa=\|x\|_2\|A\|_F/\|Ax\|_2$; this differs from the $f(x)=Ax$ case only by a constant, by norm equivalence (sources/18.335/pset2.pdf#p1 P3; sources/18.335/pset2sol.pdf#p3-p4). Official solution. [exam] The same comparison, $f(x)=Ax$ vs $f(A)=Ax$ (sources/18.335/exam13.pdf#p1 P2b; sources/18.335/exam13sol.pdf#p1-p2). Official solution.
- [pset] Induced-norm formulas: $\|A\|_\infty$ is the max row sum (TB 3.10), and a submatrix has no larger p-norm, by deletion matrices with $\|D_S\|_p\le1$ (TB 3.4) (sources/18.335/pset2.pdf#p1 P2; sources/18.335/pset2sol.pdf#p3). Official solution.
- [exam] If A is a subset of B's columns then $\kappa(A)\le\kappa(B)$: zero-pad x and use the rectangular sup-sup definition (sources/18.335/exam19.pdf#p1 P1; sources/18.335/exam19sol.pdf#p1; same problem sources/18.335/exam11.pdf#p1 P3a(i); sources/18.335/exam11sol.pdf#p2). Official solutions.
- [exam] Consequence for data fitting: raising the polynomial degree adds columns, so the sensitivity of the fit coefficients can only grow (sources/18.335/exam11.pdf#p1 P3a(ii); sources/18.335/exam11sol.pdf#p2). Official solution.
- [exam] $\sin x$ is well conditioned near 0, but $\kappa(x)=|x\cos x/\sin x|\to\infty$ near $2\pi$; a small forward error there needs $x-2\pi$ computed exactly (sources/18.335/exam12.pdf#p1 P1a; sources/18.335/exam12sol.pdf#p1). Official solution.
- [exam] Locating a minimizer by exhaustive search with a forward-stable $\tilde f$ is accurate only to $O(\sqrt\epsilon)$, because $f(x_{min}+\delta)=f(x_{min})+O(\delta^2)$ (sources/18.335/exam15.pdf#p1 P1a; sources/18.335/exam15sol.pdf#p1). Official solution.
- Norm axioms; the Frobenius norm as $\sqrt{\sum\sigma_i^2}$; any induced norm is bounded below by the largest eigenvalue magnitude, $\rho(A)\le\|A\|$ (since $\|Ax\|=|\lambda|\|x\|$ for an eigenvector), and is submultiplicative; unitary matrices preserve the Frobenius and induced 2-norms (sources/18.335/course-pages.txt#lec4).
- Norm equivalence by compactness, so stability in one norm is stability in all (sources/18.335/lec4.pdf#p1-p2; sources/18.335/course-pages.txt#lec4).
- Perturbation theorem and residual bound via the Neumann lemma (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture4.pdf#p3-p4) **[F25 only]**. [pset F25] Prove the Neumann lemma for any submultiplicative norm with $\|I\|=1$ (sources/18.335/github-fall2025/psets/pset1.pdf#p2 P3b) **[F25 only]**. No posted solution.
- Normal equations square the condition number, $\kappa(A^*A)=\kappa(A)^2$ (sources/18.335/course-pages.txt#lec5, #lec9). Monomial least squares tends to the Hilbert matrix ($\frac1mA^*A\to H_n$), with $\kappa_2(H_n)$ growing like $(1+\sqrt2)^{4n}/\sqrt n\approx34^n/\sqrt n$ up to a constant; the exact value at $n=20$ is $\approx2.5\times10^{28}$ (computed here from the exact integer inverse; the notes say $10^{29}$), far beyond $1/\epsilon_{mach}$ (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture4.pdf#p4; sources/18.335/github-fall2025/notes/Fall_18.335_Lecture5.pdf#p4-p5) **[F25 only]**. [pset F25] (sources/18.335/github-fall2025/psets/pset2.pdf#p2 P4b) **[F25 only]**. No posted solution.
- Wedin's least-squares bound (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture5.pdf#p6-p7) **[F25 only]**.
- Regularizing $(A+\alpha I)\hat x=b$ with $\alpha\sim\lambda_1\epsilon_{mach}$ (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture4.pdf#p7-p8; sources/18.335/github-fall2025/notes/Fall_18.335_Lecture5.pdf#p1-p2) **[F25 only]**.
- Polynomial roots are ill-conditioned functions of the coefficients (Wilkinson's polynomial), so eigenvalues are never computed through the characteristic polynomial (sources/18.335/course-pages.txt#lec15; sources/18.335/exam19.pdf#p2 P4a; TB 12, 25); [[eigenvalue-algorithms-qr-iteration]].
- Relative residual vs relative error within $4\kappa(F'(x^*))$ for Newton termination (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell16).
- GD's rate depends on $\kappa$, Newton's does not (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p4).

Note (errata): F25 Lecture3 p4 writes $\|A\|_2=\lambda_{max}(A^*A)$, dropping the square root. F25 Lecture4 p4 writes $\kappa_2(H_n)\approx(1+\sqrt2)^{4n}/\sqrt n$ and $\approx10^{29}$ at $n=20$; the asymptotic form has a constant factor $<1$ in front, and the true $\kappa_2(H_{20})\approx2.5\times10^{28}$ (same conclusion). F25 Lecture5 p6 writes the Wedin residual bound with $\epsilon_{mach}$ where the hypothesis uses $\varepsilon$; read $\varepsilon$.

## Facets

- statement
- derivation
- recognition
- applications
- jacobian-formula
- relative-vs-absolute-error
- norm-axioms
- induced-norm-1-inf-2
- frobenius-unitary-invariance
- submultiplicativity
- norm-equivalence-compactness
- kappa-sigma-ratio
- kappa-rectangular-sup-sup
- kappa-normal-eigenvalue-ratio
- spectral-radius-le-norm
- distance-to-singular
- neumann-series-bound
- perturbation-theorem
- residual-bound
- forward-le-kappa-backward
- kappa-AstarA-squares
- hilbert-matrix
- digits-lost-log-kappa
- regularization-tradeoff
- ill-conditioned-polynomial-roots
- ill-conditioned-minimizer-sqrt-eps
- two-meanings-of-kappa
- nonlinear-residual-error-4kappa

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
