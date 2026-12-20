---
id: eigenvalue-perturbation-nonnormality
title: Eigenvalue sensitivity: Schur form, normality, Bauer-Fike, Gershgorin
areas: [18.335]
prereqs: [conditioning-condition-number, svd-low-rank-approximation]
confusable: [conditioning-condition-number]
shares_idea: [gmres, stationary-iterations-splitting, fd-stability-von-neumann, eigenvalue-perturbation-hellmann-feynman]
sources: [sources/18.335/course-pages.txt#lec14, sources/18.335/course-pages.txt#lec15, sources/18.335/pset3.pdf#p1, sources/18.335/pset3sol.pdf#p2-p3, sources/18.335/exam08.pdf#p1, sources/18.335/exam08sol.pdf#p1, sources/18.335/exam19.pdf#p1, sources/18.335/exam19sol.pdf#p1, sources/18.335/lec16_reading2.pdf#p8, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture11.pdf#p1-p9, sources/18.335/github-fall2025/psets/pset3.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p3]
---

## Statement

The move: to judge whether computed eigenvalues, or a matrix function $f(A)=Xf(\Lambda)X^{-1}$, can be trusted, triangularize unitarily ($A=QTQ^*$, Schur) and measure how far A is from normal.
- Normal A: eigenvalues move by at most $\|E\|_2$ under a perturbation E.
- Diagonalizable A: by at most $\kappa(V)\|E\|$ (Bauer-Fike).
- Nearly defective A: possibly by $\|E\|^{1/p}$; look at pseudospectra.
To localize eigenvalues cheaply, use Gershgorin disks. Use the Schur form itself as a tool: it turns matrix equations into triangular (back-substitution) solves.

Bauer-Fike (TB 26; F25 Lecture11 p8-p9): if $A=VDV^{-1}$ and $\mu$ is an eigenvalue of $A+E$, then
$$\boxed{\min_i|\lambda_i-\mu|\le\kappa_p(V)\,\|E\|_p,\qquad\kappa_p(V)=\|V\|_p\|V^{-1}\|_p;\quad\text{normal A: }\kappa_2(V)=1.}$$

Gershgorin (TB 24 exercise; F25 Lecture11 p7): every eigenvalue lies in $\bigcup_i\{z:|z-a_{ii}|\le\sum_{j\ne i}|a_{ij}|\}$.

Read it as: the eigenvalue problem has its own condition number, $\kappa(V)$, which has nothing to do with $\kappa(A)$ for $Ax=b$ ([[conditioning-condition-number]]). Unitary (normal) eigenbases are perfectly conditioned; ill-conditioned eigenbases amplify perturbations.

## Why it works

**Schur form, by induction** (course-pages L14). Take a unit eigenvector $q_1$ ($Aq_1=\lambda_1q_1$) and complete it to a unitary $Q_1=[q_1\ \tilde Q]$. Then $Q_1^*AQ_1=\begin{psmallmatrix}\lambda_1&*\\0&\tilde Q^*A\tilde Q\end{psmallmatrix}$; recurse on the $(m-1)\times(m-1)$ block. Every square matrix is unitarily similar to an upper-triangular T with the eigenvalues on its diagonal.

**Normal ⇔ unitarily diagonalizable** (pset3sol p2-p3). If $A^*A=AA^*$ then $T=Q^*AQ$ is normal too. Compare the (1,1) entries of $T^*T$ and $TT^*$: $|t_{11}|^2=\sum_j|t_{1j}|^2$, so the rest of row 1 is zero. Repeat row by row: T is diagonal.

**Bauer-Fike** (F25 Lecture11 p8-p9) **[F25 only]**. If $\mu$ is not an eigenvalue of A, then $A+E-\mu I=V(D-\mu I)\big[I+(D-\mu I)^{-1}V^{-1}EV\big]V^{-1}$ is singular, so the bracket is singular and $1\le\|(D-\mu I)^{-1}V^{-1}EV\|_p\le\frac{\kappa_p(V)\|E\|_p}{\min_i|\lambda_i-\mu|}$ (the Neumann argument in reverse).

**Gershgorin** (F25 Lecture11 p7) **[F25 only]**. Split $A=D+N$ (diagonal plus off-diagonal). If $\lambda$ is an eigenvalue and not a diagonal entry, $(D-\lambda I)+N$ is singular, so $I+(D-\lambda I)^{-1}N$ is singular and $1\le\|(D-\lambda I)^{-1}N\|_\infty=\max_i\frac{\sum_{j\ne i}|a_{ij}|}{|a_{ii}-\lambda|}$: $\lambda$ lies in some disk. A union of k disks disjoint from the others contains exactly k eigenvalues (a continuity argument; remark only). A diagonal similarity $B^{-1}AB$ changes the radii but not the eigenvalues, which can sharpen the bounds.

**Worked example** (nearly defective; F25 Lecture11 p3-p5 has the same matrix) **[F25 only]**. $A=\begin{psmallmatrix}1+\epsilon&1\\0&1-\epsilon\end{psmallmatrix}$ has eigenvalues $1\pm\epsilon$ with eigenvectors $(1,0)$ and $(1,-2\epsilon)$, so $V=\begin{psmallmatrix}1&1\\0&-2\epsilon\end{psmallmatrix}$, $\|V^{-1}\|=O(1/\epsilon)$ and $\kappa(V)=O(1/\epsilon)$. Perturb the (2,1) entry by $\delta$ (this part taught directly): the characteristic polynomial becomes $(1+\epsilon-\lambda)(1-\epsilon-\lambda)-\delta$, so $\lambda=1\pm\sqrt{\epsilon^2+\delta}$. At $\epsilon=0$ (defective) a perturbation of size $\delta=10^{-16}$ moves the eigenvalues by $10^{-8}$. Contrast the symmetric $\begin{psmallmatrix}1&\delta\\\delta&1\end{psmallmatrix}$, whose eigenvalues $1\pm\delta$ move only by $\delta$.

## Variants and scaling up

- **Defective vs nearly defective**: algebraic multiplicity can exceed geometric multiplicity; defective matrices have measure zero, but nearly defective ones are common and dangerous (F25 Lecture11 p3-p5; exam19sol p1).
- **Schur-based bound for non-normal A** (F25 Lecture11 p9) **[F25 only]**: write $T=D+N$ with N strictly upper triangular and nilpotent ($N^p=0$); then for any eigenvalue $\mu$ of $A+E$, $\min_i|\lambda_i-\mu|\le\max(\theta,\theta^{1/p})$ with $\theta=\|E\|_2\sum_{k=0}^{p-1}\|N\|_2^k$. The $1/p$ power is the defective behaviour seen in the example.
- **Pseudospectra**: $\sigma_\epsilon(A)=\{z:\|(zI-A)^{-1}\|\ge1/\epsilon\}$, equivalently the eigenvalues of all $A+E$ with $\|E\|\le\epsilon$, or the z with $\sigma_{min}(zI-A)\le\epsilon$ ([pset F25] four equivalent definitions, TB 26.1). The theory beyond these definitions is optional depth: Trefethen & Bau Lecture 26.
- **Backward-stable eigensolvers on normal matrices**: QR with Hessenberg reduction is backward stable, and normality gives $|\tilde\lambda_j-\lambda_j|\le\|\delta A\|_2=O(\epsilon\|A\|)$ (lec16_reading2 p8; [[eigenvalue-algorithms-qr-iteration]]).
- **Transient growth**: for non-normal iteration matrices, $\|A^k\|$ can grow for a long time even when $\rho(A)<1$, with a factor up to $\kappa(V)$; this is why GMRES bounds carry $\kappa(V)$ ([[gmres]]), why spectral radius alone does not settle stability of non-normal time-stepping schemes ([[fd-stability-von-neumann]]), and why Gershgorin plus diagonal dominance is the standard convergence certificate for Jacobi/Gauss-Seidel ([[stationary-iterations-splitting]]).
- **Circulant (periodic constant-coefficient) difference matrices are normal**, with unitary Fourier eigenvectors and $\|V\|\|V^{-1}\|=1$, so the eigenvalue bound is the whole story there (sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p3 **[other semester of 18.303]**; [[fft-dft]]).
- **Derivatives of a simple eigenvalue** (Hellmann-Feynman) are the first-order version of the same sensitivity question ([[eigenvalue-perturbation-hellmann-feynman]]).

## Recognition

- "Can I trust these eigenvalues / this $Xf(\Lambda)X^{-1}$?": check normality and $\kappa(V)$.
- A matrix equation $AX-XB=C$, $f(A)$, or many shifted solves $(A-\mu I)^{-1}$: Schur-factor once, then work with triangular matrices.
- A quick bound on where eigenvalues lie, or a proof of invertibility or definiteness: Gershgorin (diagonal dominance).
- An iteration with $\rho<1$ that still grows before decaying, or GMRES stalling: non-normality.
- A Jordan block or a strongly upper-triangular part: expect $\|E\|^{1/p}$ sensitivity.

## Applications

- [pset] Normal matrices are unitarily diagonalizable, via Schur. From a Schur form, all eigenvectors cost $\tfrac43m^3$ flops: split $T-t_{ii}I$, set $x_2=0$ and $\alpha=1$, back-substitute $T_1x_1=-u$, then form $Qx$ (sources/18.335/pset3.pdf#p1 P2; sources/18.335/pset3sol.pdf#p2-p3). Official solution.
- [exam] Sylvester equation $AX-XB=C$: with Schur forms of A and B, $X'=Q_A^*XQ_B$ solves a triangular system one row (or column) at a time from the bottom, each an $O(n^2)$ triangular solve; total $O(m^2n+mn^2)$ beyond the Schur factorizations (sources/18.335/exam08.pdf#p1 P1; sources/18.335/exam08sol.pdf#p1). Official solution.
- [exam] The matrix square root $X\Lambda^{1/2}X^{-1}$ is inaccurate when A is nearly defective, since X is ill-conditioned; it is safe for Hermitian or skew-Hermitian A, where X can be unitary (sources/18.335/exam19.pdf#p1 P2; sources/18.335/exam19sol.pdf#p1). Official solution.
- Backward-stable QR plus normality gives $O(\epsilon\|A\|)$ eigenvalue errors (sources/18.335/lec16_reading2.pdf#p8). The companion matrix turns polynomial root-finding into an eigenproblem (sources/18.335/course-pages.txt#lec15).
- Schur factorization, defectiveness and normality in the 2019 lectures (sources/18.335/course-pages.txt#lec14).
- Nearly defective $2\times2$ example (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture11.pdf#p3-p5) **[F25 only]**.
- Gershgorin disks on a $3\times3$ example, and the diagonal scaling $B=\mathrm{diag}(1,1,0.1)$ that isolates a real eigenvalue (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture11.pdf#p7-p8) **[F25 only]**.
- Bauer-Fike and the Schur-based non-normal bound (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture11.pdf#p8-p9) **[F25 only]**.
- [pset F25] Four equivalent definitions of the $\epsilon$-pseudospectrum (TB 26.1) (sources/18.335/github-fall2025/psets/pset3.pdf#p1 P1) **[F25 only]**. No posted solution.

Note (errata): F25 Lecture11 p9 writes "$|N|^p=0$" for the nilpotency index p; read $N^p=0$.

## Facets

- statement
- derivation
- recognition
- applications
- schur-existence-induction
- normal-iff-unitarily-diagonalizable
- triangular-normal-is-diagonal
- eigenvectors-from-schur-4-3-m3
- schur-for-matrix-equations-sylvester
- algebraic-vs-geometric-multiplicity
- defective-vs-nearly-defective
- diagonalizable-matrices-dense
- bauer-fike
- schur-based-nonnormal-bound
- gershgorin-disks
- gershgorin-diagonal-scaling
- diagonal-dominance-to-PD
- pseudospectra-definitions
- f(A)-via-eigendecomposition-risk
- kappa-A-vs-kappa-V
- transient-growth-nonnormal

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
