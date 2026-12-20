---
id: arnoldi-lanczos
title: Arnoldi and Lanczos: orthonormalise the Krylov sequence, project, read off Ritz values
areas: [18.335]
prereqs: [qr-least-squares, power-inverse-rayleigh-iteration, min-max-rayleigh]
confusable: [eigenvalue-algorithms-qr-iteration, power-inverse-rayleigh-iteration]
shares_idea: [gaussian-quadrature-orthogonal-polynomials, eigenvalue-algorithms-qr-iteration, krylov-polynomial-argument, galerkin-cea-quasioptimality, min-max-rayleigh, vector-extrapolation, qr-least-squares, power-inverse-rayleigh-iteration, eigenvalue-perturbation-nonnormality, chebyshev-acceleration, sparse-direct-fill-in, conjugate-gradient]
sources: [sources/18.335/course-pages.txt#lec18, sources/18.335/course-pages.txt#lec19, sources/18.335/course-pages.txt#lec20, sources/18.335/course-pages.txt#lec25, sources/18.335/course-pages.txt#lec36, sources/18.335/lec19.pdf#p1, sources/18.335/lec19.pdf#p2, sources/18.335/lec19.pdf#p3, sources/18.335/pset4.pdf#p1, sources/18.335/pset4sol.pdf#p1, sources/18.335/pset4sol.pdf#p2, sources/18.335/exam09.pdf#p2, sources/18.335/exam10.pdf#p1, sources/18.335/exam10sol.pdf#p2, sources/18.335/github-spring19/notes/Arnoldi.ipynb, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture14.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture14.pdf#p2, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture14.pdf#p3, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture14.pdf#p4, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture14.pdf#p5, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p2, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p3, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p4, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p5, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p6, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p7, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture19.pdf#p4, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture19.pdf#p5, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture19.pdf#p6, sources/18.335/github-fall2025/notes/restarting-arnoldi.pdf, sources/18.335/github-fall2025/psets/pset3.pdf]
---

## Statement

The move: the power method keeps only $A^nb$ and throws away its history. **Keep the whole Krylov space** $\mathcal K_n=\mathrm{span}\{b,Ab,\dots,A^{n-1}b\}=\{p(A)b:\deg p\le n-1\}$, build an orthonormal basis for it **by Gram-Schmidt on $Aq_j$** (not on $A^jb$, which is ill-conditioned), and solve the small projected problem. The Gram-Schmidt coefficients *are* the projection $H_n=Q_n^*AQ_n$, which is upper Hessenberg; for Hermitian $A$ it is tridiagonal and the process collapses to a three-term recurrence (Lanczos).

Arnoldi (2019 notation, $A$ is $m\times m$; F25 uses $k$ steps on $n\times n$, Lecture14#p4):
$q_1=b/\|b\|$; for $n=1,2,\dots$: $v=Aq_n$; for $j=1..n$: $h_{jn}=q_j^*v$, $v\leftarrow v-h_{jn}q_j$; $h_{n+1,n}=\|v\|$, $q_{n+1}=v/h_{n+1,n}$.

$$\boxed{AQ_n=Q_nH_n+h_{n+1,n}q_{n+1}e_n^*=Q_{n+1}\tilde H_n,\qquad H_n=Q_n^*AQ_n,\qquad \|Ax-\theta x\|=|h_{n+1,n}|\,|e_n^*y|\ \text{ for }H_ny=\theta y,\ x=Q_ny}$$

Lanczos ($A=A^*$, exam09.pdf#p2 pseudocode): $\beta_0=0$, $q_0=0$, $q_1=b/\|b\|$; $v=Aq_n$, $\alpha_n=q_n^*v$, $v\leftarrow v-\beta_{n-1}q_{n-1}-\alpha_nq_n$, $\beta_n=\|v\|$, $q_{n+1}=v/\beta_n$; $T_n$ = tridiagonal with diagonal $\alpha$, off-diagonals $\beta$.

Read it as: $n$ steps of Arnoldi are a partial Hessenberg reduction of $A$ driven by one vector; Ritz values (eigenvalues of $H_n$) are the best eigenvalue estimates the subspace allows, and the last entry of the small eigenvector tells you, for free, how good each one is.

## Why it works

**1. It is Gram-Schmidt on the Krylov sequence** (course-pages.txt#lec18; Lecture14#p3). Induction: if $\mathrm{span}\{q_1..q_n\}=\mathcal K_n$ then $Aq_n\in\mathcal K_{n+1}$, and $Aq_n$ has a component along $A^nb$ (because $q_n$ has a nonzero $A^{n-1}b$ coefficient), so orthogonalising it against $q_1..q_n$ gives $q_{n+1}$ with $\mathrm{span}\{q_1..q_{n+1}\}=\mathcal K_{n+1}$. Equivalently $[b,Ab,\dots,A^{n-1}b]=Q_nR_n$: Arnoldi is a QR factorisation of the Krylov matrix done stably (Lecture14#p4).

**2. The Arnoldi relation.** Rearranging the loop, $Aq_j=\sum_{i=1}^{j+1}h_{ij}q_i$; stacking columns gives $AQ_n=Q_{n+1}\tilde H_n$ with $\tilde H_n$ the $(n+1)\times n$ upper-Hessenberg matrix; drop the last row to get $AQ_n=Q_nH_n+h_{n+1,n}q_{n+1}e_n^*$, and multiply by $Q_n^*$ ($Q_n^*q_{n+1}=0$): $H_n=Q_n^*AQ_n$ (Lecture14#p5).

**3. Rayleigh-Ritz is a Galerkin condition** (course-pages.txt#lec18; Lecture14#p2). Seek $x=Q_ny\in\mathcal K_n$, $\theta$ with $Ax-\theta x\perp\mathcal K_n$: $Q_n^*(AQ_ny-\theta Q_ny)=0\iff H_ny=\theta y$. Residual: $Ax-\theta x=Q_n(H_ny-\theta y)+h_{n+1,n}(e_n^*y)q_{n+1}=h_{n+1,n}y_nq_{n+1}$. So the Ritz pair is an exact eigenpair of $A+E$ with $E=-h_{n+1,n}y_nq_{n+1}x^*$, $\|E\|_2=|h_{n+1,n}||y_n|$, and Bauer-Fike gives $\min_i|\lambda_i-\theta|\le\kappa(V)|h_{n+1,n}||y_n|$ (Arnoldi, $A=V\Lambda V^{-1}$) or $\le|\beta_n||y_n|$ (Lanczos) (Lecture15#p3; [[eigenvalue-perturbation-nonnormality]]).

**4. Hermitian $\Rightarrow$ tridiagonal $\Rightarrow$ three terms.** $H_n=Q_n^*AQ_n$ is Hermitian and upper Hessenberg, so tridiagonal: $h_{jn}=0$ for $j<n-1$, and $h_{n-1,n}=\overline{h_{n,n-1}}=\beta_{n-1}$ (real). The inner loop shrinks to two dot products. Cost: Arnoldi $\Theta(mn^2)$ work and $\Theta(mn)$ storage; Lanczos eigenvalues only $\Theta(mn)$ work and $\Theta(m+n)$ storage (course-pages.txt#lec18), plus $n$ matvecs either way.

**5. Extreme Ritz values via min-max** (course-pages.txt#lec18; [[min-max-rayleigh]]). $\theta_{max}(T_n)=\max_{y}\frac{y^*T_ny}{y^*y}=\max_{w\in\mathcal K_n}\frac{w^*Aw}{w^*w}$. The spaces are nested, so $\theta^{(n)}_{max}$ increases monotonically to $\lambda_{max}$ from inside (and $\theta_{min}$ decreases to $\lambda_{min}$).

**6. How fast: Kaniel-Paige-Saad** (Lecture15#p4-p5, Hermitian, $\lambda_1\ge\dots\ge\lambda_n$, $\|x_0\|=1$, $\cos\phi_1=x_0^*v_1$). Write $\mathcal K_k=\{p(A)x_0:\deg p\le k-1\}$ and $x_0=\sum d_iv_i$:
$$\theta_1=\max_{p}\frac{\sum d_i^2p(\lambda_i)^2\lambda_i}{\sum d_i^2p(\lambda_i)^2}\ge\lambda_1-(\lambda_1-\lambda_n)\frac{\sum_{i\ge2}d_i^2p(\lambda_i)^2}{d_1^2p(\lambda_1)^2}.$$
Choose $p(x)=C_{k-1}\!\big(-1+2\frac{x-\lambda_n}{\lambda_2-\lambda_n}\big)$: it maps $[\lambda_n,\lambda_2]$ (not $[\lambda_n,\lambda_1]$) onto $[-1,1]$, so $|p(\lambda_i)|\le1$ for $i\ge2$, while $p(\lambda_1)=C_{k-1}(1+2\rho_1)$, $\rho_1=\frac{\lambda_1-\lambda_2}{\lambda_2-\lambda_n}$, is huge because Chebyshev polynomials grow fast outside $[-1,1]$. With $\sum_{i\ge2}d_i^2=1-d_1^2$ and $\tan^2\phi_1=(1-d_1^2)/d_1^2$:
$$\boxed{\lambda_1\ge\theta_1\ge\lambda_1-(\lambda_1-\lambda_n)\Big(\frac{\tan\phi_1}{C_{k-1}(1+2\rho_1)}\Big)^2}$$
The power method corresponds to $p(x)=x^{k-1}$ and gives $\tan^2\phi_1(\lambda_2/\lambda_1)^{2(k-1)}$ (Lecture15#p6). Since $C_{k-1}(1+2\rho_1)\approx\frac12e^{2(k-1)\sqrt{\rho_1}}$ for small gaps, Lanczos needs $O(1/\sqrt{\text{gap}})$ steps where power needs $O(1/\text{gap})$: the same $\sqrt{\ }$ gain as CG over steepest descent ([[krylov-polynomial-argument]]). Edge eigenvalues converge fast, interior ones slowly; for non-Hermitian $A$, eigenvalues "separable by a circle" from the rest behave similarly (Lecture15#p6).

**7. Breakdown is an invariant subspace** (pset4 P4 = TB 33.2, pset4sol.pdf#p2). If $h_{n+1,n}=0$: $AQ_n=Q_nH_n$, so (a) the full Hessenberg form is block upper triangular $\begin{pmatrix}H_n&B\\0&H'\end{pmatrix}$ ($B=0$ only for Hermitian $A$); (b) $A\mathcal K_n\subseteq\mathcal K_n$; (c) $\mathcal K_\ell=\mathcal K_n$ for all $\ell\ge n$; (d) every Ritz pair is an exact eigenpair; (e) for nonsingular $A$, $A^{-1}b=Q_nH_n^{-1}e_1\|b\|\in\mathcal K_n$ ("lucky breakdown"; Lecture14#p5).

**8. Polynomial view.** Arnoldi's $n$-th step minimises $\|p(A)b\|$ over **monic** $p$ of degree $n$ (minimiser: the characteristic polynomial of $H_n$); GMRES uses $p(0)=1$ instead (course-pages.txt#lec20, which follows TB 34; the proof that the minimiser is $\det(zI-H_n)$ is optional depth: Trefethen-Bau Lecture 34, not local). Taught-directly sketch: monic $p(A)b=A^nb-Q_nc$ for some $c$, so minimising means $p(A)b\perp\mathcal K_n$; and $p_n(A)b$ with $p_n=\det(zI-H_n)$ satisfies this because $Q_n^*p_n(A)Q_ne_1=p_n(H_n)e_1=0$ (Cayley-Hamilton; $Q_n^*A^jQ_ne_1=H_n^je_1$ for $j\le n$). Monic polynomials are shift-invariant ($p(z)\mapsto p(z-\mu)$), so **Arnoldi on $A$ and $A+\mu I$ behave identically** (absolute errors; relative errors are not shift-invariant) (course-pages.txt#lec20; sources/18.335/github-spring19/notes/Arnoldi.ipynb#cell3-#cell23).

## Variants and scaling up

- **Ghost eigenvalues.** In floating point Lanczos loses orthogonality of the $q_j$ once a Ritz value converges, and converged extremal eigenvalues reappear as spurious copies. Remedies: re-orthogonalisation (full or selective) or restarting (course-pages.txt#lec19; Arnoldi.ipynb#cell36-#cell42: Lanczos tracks Arnoldi at first, then the max eigenvalue reappears). F25: "single $\lambda$ could repeat many times" (Lecture15#p7). Householder Arnoldi costs $\approx4k^2n-\frac43k^3$; selective reorthogonalisation + MGS is usually enough (Lecture14#p5).
- **Restarting** (lec19.pdf#p1-p3). Keep a $k$-dimensional subspace and continue. $k=1$ every step is essentially the power method (converges, $k>1$ faster; course-pages.txt#lec19). Naive restart with $\hat Q_k=Q_n\hat Q$, $\hat Q$ from QR of the wanted Ritz vectors $\hat Z=\hat Q\hat R$: then $\hat H_k=\hat Q^*H_n\hat Q=\hat R\hat\Lambda\hat R^{-1}$ is upper triangular (diagonal for Lanczos) and $\hat Q_\perp^*H_n\hat Q=0$, but the remainder $r_ne_n^*\hat Q=r_n\cdot(\text{last row of }\hat Q)$ is not a multiple of $e_k^*$, so $AQ=QH+re^*$ breaks. Fix: exactly $n-k$ steps of shifted QR on $H_n$ (implicitly restarted Arnoldi, ARPACK); the naive choice was "too good" (triangular, $r\perp\mathcal K_n$), and giving that up buys the right last row. Which shifts to use (the unwanted Ritz values, "exact shifts") is not in the handout (taught directly; [[eigenvalue-algorithms-qr-iteration]]).
- **Interior eigenvalues near $\mu$** (exam10 P3(b), sol #p2): Lanczos on $(A-\mu I)^2$ is cheap per step but squares the condition number, roughly doubling iterations and worsening ghosts; Lanczos on $(A-\mu I)^{-1}$ (shift-invert) converges fast with no squaring but needs a solve per step: factor once by sparse direct ([[sparse-direct-fill-in]]) or pay an inner GMRES each step. "Computing interior eigenvalues is tricky."
- **Non-Hermitian Lanczos (biorthogonalisation)** (Lecture19#p4-p6): bases $V_k$ of $\mathcal K_k(A,v_1)$ and $W_k$ of $\mathcal K_k(A^*,w_1)$ with $W_k^*V_k=I$ and $W_k^*AV_k=T_k$ tridiagonal (not Hermitian): $AV_k=V_kT_k+\delta_{k+1}v_{k+1}e_k^T$, $A^*W_k=W_kT_k^*+\beta_{k+1}w_{k+1}e_k^T$; $\alpha_j=w_j^*Av_j$, $\hat v_{j+1}=Av_j-\beta_jv_{j-1}-\alpha_jv_j$, $\hat w_{j+1}=A^*w_j-\bar\delta_jw_{j-1}-\bar\alpha_jw_j$, $\delta_{j+1}=\sqrt{|\hat w_{j+1}^*\hat v_{j+1}|}$, $\beta_{j+1}=\hat w_{j+1}^*\hat v_{j+1}/\delta_{j+1}$. Breaks down if $\hat w^*\hat v=0$. Basis of BiCG, QMR. Two-sided Rayleigh-Ritz $W^*AVw=\lambda W^*Vw$ (GitHub spring23 midterm P2, not local).
- **Generalised problems** $Ax=\lambda Bx$ with $B\succ0$: work in the $B$-inner product, "Lanczos-like algorithms" (exam15sol.pdf#p2; [[preconditioning]]).
- **Rayleigh-quotient minimisation** with nonlinear CG, using Ritz vectors to shortcut conjugacy and line search; generalised to LOBPCG (vocab; course-pages.txt#lec25).
- **Gaussian quadrature**: Gram-Schmidt of $\{1,x,x^2,\dots\}$ in $\int w\,pq$ is Lanczos on the operator $x$; the tridiagonal eigenvalues are the Gauss nodes and the eigenvectors give the weights (Golub-Welsch) (course-pages.txt#lec36; [[gaussian-quadrature-orthogonal-polynomials]]). The converse reading, that $n$ Lanczos steps on $(A,b)$ compute the $n$-point Gauss rule for the spectral measure $\sum_i|v_i^*b|^2\delta_{\lambda_i}$, is taught directly (memory-sourced: Golub-Meurant).

## Recognition

- A few extreme eigenvalues of a large sparse or matrix-free operator: Lanczos (Hermitian) / Arnoldi (general), with restarting (ARPACK, `eigs`).
- "The Krylov space stops growing" / "$h_{n+1,n}=0$" / "$A^nb\in\mathcal K_n$": invariant subspace, exact eigenvalues, exact solve.
- A starting vector orthogonal to an eigenvector: that eigenvalue can never appear (exam09 P2).
- Need an orthonormal basis of $\mathcal K_n$ for any Krylov method (GMRES, FOM, MINRES, CG via Lanczos): this is the engine.
- "Is my Ritz value converged?": $|h_{n+1,n}||y_n|$, no extra matvec.
- Interior eigenvalue: shift-invert, and weigh factorisation cost against inner iterations.

## Applications

- Arnoldi derivation as MGS, proof that it spans $\mathcal K_n$, partial Hessenberg factorisation, Rayleigh-Ritz as Galerkin, min-max for extreme Ritz values, costs (sources/18.335/course-pages.txt#lec18; sources/18.335/github-fall2025/notes/Fall_18.335_Lecture14.pdf#p2-p5) .
- **[pset] 2019 pset4 P4** (TB 33.2 (a)-(e)): breakdown $\Rightarrow$ block Schur form, $\mathcal K_\ell=\mathcal K_n$, exact eigenpairs, $A^{-1}b\in\mathcal K_n$ (sources/18.335/pset4.pdf#p1; official solution sources/18.335/pset4sol.pdf#p2).
- **[pset] 2019 pset4 P2** (and identical **[exam] Fall 2011 midterm P1**): $|\lambda_1|=|\lambda_2|$, $\lambda_1\ne\lambda_2$ defeats the power method; keep the previous iterate and do a $2\times2$ Rayleigh-Ritz on $\{x,Ax\}$, a two-vector Krylov warm-up (sources/18.335/pset4sol.pdf#p1-p2, official solution; sources/18.335/exam11sol.pdf#p1).
- **[exam] Fall 2009 midterm P2** (sources/18.335/exam09.pdf#p2; no official solution in the download). Answer key (written here): $b\perp\hat q_i$ gives $A^jb=\sum_{k\ne i}\lambda_k^jc_k\hat q_k$, so every Krylov space lies in the $(m-1)$-dimensional invariant subspace $\hat q_i^\perp$; its dimension cannot reach $m$, so $\beta_n=0$ for some $n\le m-1$. At breakdown $AQ_n=Q_nT_n$, so an eigenpair $(\lambda_i,y)$ of $T_n$ would make $Q_ny\in\hat q_i^\perp$ an eigenvector of $A$ for $\lambda_i$; simplicity forces $Q_ny\parallel\hat q_i$, contradiction.
- **[exam] Fall 2010 midterm P3(b)**: $(A-\mu I)^2$ vs $(A-\mu I)^{-1}$ for the eigenvalue nearest $\mu$ (sources/18.335/exam10.pdf#p1; official solution sources/18.335/exam10sol.pdf#p2).
- Ghosts and restarting: notebook demo and handout (sources/18.335/github-spring19/notes/Arnoldi.ipynb#cell36-#cell42; sources/18.335/lec19.pdf#p1-p3).
- Shift-invariance demo: non-Hermitian $A$ with eigenvalues log-spaced in $[10^{-2},10^3]$, Arnoldi vs power method $|\lambda_2/\lambda_1|^n$ (Arnoldi.ipynb#cell3-#cell23).
- Kaniel-Paige-Saad bound and the power-method comparison (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p4-p6) [F25 only].
- Bauer-Fike error bound for Ritz values (Lecture15#p3) [F25 only].
- **[pset] F25 pset3 P4** (TB 34.3): Arnoldi Ritz values vs pseudospectra of $H_k$ (sources/18.335/github-fall2025/psets/pset3.pdf) [F25 only]; no official solution.
- Biorthogonal Lanczos derivation and algorithm (Fall_18.335_Lecture19.pdf#p4-p6) [F25 only].
- Golub-Welsch: Gauss nodes and weights from the Lanczos tridiagonal (sources/18.335/course-pages.txt#lec36).
- LOBPCG / nonlinear CG on the Rayleigh quotient (course-pages.txt#lec25).
- Arnoldi supplies GMRES's basis and Lanczos supplies CG's ([[gmres]], [[conjugate-gradient]]).

Note (errata): Lecture15#p5 ends the Kaniel-Paige proof with $\frac{1-d_1^2}{d_1^2}\frac1{C_{k-1}(1+2\rho_1)}$; the Chebyshev factor should be squared, as in the theorem on #p4. lec19.pdf#p2 (and the identical 2019 restarting-arnoldi.pdf) prints the middle block of the expansion of $AQ_n\hat Q$ as $(\hat Q_k\ \ A\hat Q_\perp)$ and the second term as $A\hat Q_\perp\hat Q_\perp^*H_n\hat Q$; both should read $Q_n\hat Q_\perp$ (corrected in the April 2020 copy, sources/18.335/github-fall2025/notes/restarting-arnoldi.pdf). course-pages.txt#lec25 calls Rayleigh-quotient minimisation "convex"; the Rayleigh quotient is not convex, it only has no spurious local minima.

## Facets

- statement
- derivation
- recognition
- applications
- krylov-subspace-definition
- arnoldi-as-mgs
- krylov-matrix-qr
- arnoldi-relation-hessenberg
- rayleigh-ritz-galerkin
- ritz-residual-formula
- ritz-bauer-fike-bound
- lanczos-three-term
- arnoldi-vs-lanczos-cost
- extreme-ritz-values-min-max
- kaniel-paige-chebyshev-bound
- lucky-breakdown-invariant-subspace
- breakdown-when-b-misses-an-eigenvector
- arnoldi-monic-polynomial
- shift-invariance
- ghost-eigenvalues
- restart-why-nontrivial
- implicit-restart (vocab)
- shift-invert-vs-squared-operator
- biorthogonal-lanczos
- two-sided-rayleigh-ritz
- lanczos-gauss-quadrature
- lobpcg (vocab)

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
