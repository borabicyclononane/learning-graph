---
id: eigenvalue-algorithms-qr-iteration
title: The shifted QR algorithm
areas: [18.335]
prereqs: [power-inverse-rayleigh-iteration, qr-least-squares, eigenvalue-perturbation-nonnormality]
confusable: []
shares_idea: [arnoldi-lanczos, svd-low-rank-approximation]
sources: [sources/18.335/course-pages.txt#lec15, sources/18.335/course-pages.txt#lec16, sources/18.335/course-pages.txt#lec17, sources/18.335/lec15.pdf#p1, sources/18.335/lec16_reading.pdf#p1-p3, sources/18.335/lec16_reading2.pdf#p2-p8, sources/18.335/lec19.pdf#p3, sources/18.335/pset3.pdf#p1, sources/18.335/pset3sol.pdf#p1-p2, sources/18.335/exam12.pdf#p1, sources/18.335/exam12sol.pdf#p3, sources/18.335/exam15.pdf#p2, sources/18.335/exam15sol.pdf#p2-p3, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture12.pdf#p7-p9, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture13.pdf#p1-p11]
---

## Statement

Builds on: simultaneous power iteration and inverse iteration with Rayleigh-quotient shifts ([[power-inverse-rayleigh-iteration]]), run on a whole orthonormal basis at once and kept orthonormal by QR factorizations ([[qr-least-squares]]); stability is judged by [[eigenvalue-perturbation-nonnormality]].

The move: compute all eigenvalues of a dense matrix in two phases, never through the characteristic polynomial.
1. A finite, backward-stable unitary reduction to Hessenberg form (tridiagonal if Hermitian): Householder reflectors applied on both sides, $\tfrac{10}3m^3$ flops ($\tfrac43m^3$ Hermitian) (lec15 p1).
2. Shifted QR steps on that matrix (lec16_reading2 p4, p7):
$$\boxed{A^{(k-1)}-\mu^{(k)}I=Q^{(k)}R^{(k)},\qquad A^{(k)}=R^{(k)}Q^{(k)}+\mu^{(k)}I=(Q^{(k)})^TA^{(k-1)}Q^{(k)}}$$
with the Wilkinson shift, and deflation (split the matrix) whenever an off-diagonal entry is negligible. The iterates converge to Schur form (diagonal for symmetric A).

Wilkinson shift (lec16_reading2 p6), from the lower-right $2\times2$ block $\begin{psmallmatrix}a_{m-1}&b_{m-1}\\b_{m-1}&a_m\end{psmallmatrix}$ of $A^{(k)}$, with $\delta=(a_{m-1}-a_m)/2$:
$$\mu=a_m-\frac{\mathrm{sign}(\delta)\,b_{m-1}^2}{|\delta|+\sqrt{\delta^2+b_{m-1}^2}}\quad\text{(the eigenvalue of that block closer to }a_m).$$
It always converges, in the worst case quadratically (almost always cubically, F25 Lecture13 p8).

Read it as: QR is power iteration on all columns at once (the first column) and inverse iteration in disguise (the last column); shifting the last column's inverse iteration by its Rayleigh quotient gives RQI's fast convergence, one eigenvalue at a time from the bottom.

## Why it works

- **Similarity.** $R^{(k)}=(Q^{(k)})^T(A^{(k-1)}-\mu I)$, so $R^{(k)}Q^{(k)}+\mu I=(Q^{(k)})^TA^{(k-1)}Q^{(k)}$: every step preserves the eigenvalues (and symmetry).
- **Unshifted QR = simultaneous iteration from I** (lec16_reading p2-p3). With $\underline Q^{(k)}=Q^{(1)}\cdots Q^{(k)}$ and $\underline R^{(k)}=R^{(k)}\cdots R^{(1)}$, one gets $A^k=\underline Q^{(k)}\underline R^{(k)}$: the accumulated Q is the orthonormalized power iteration $A^kI$. Its first column converges to $q_1$ at rate $|\lambda_2/\lambda_1|$, and in general column j converges at rate $\max_k|\lambda_{k+1}/\lambda_k|$.
- **Last column = inverse iteration** (lec16_reading2 p2-p3). Inverting, $A^{-k}=\underline Q^{(k)}(\underline R^{(k)})^{-T}$ for symmetric A, and with the flip permutation P, $A^{-k}P=[\underline Q^{(k)}P][P(\underline R^{(k)})^{-T}P]$ is a QR factorization. So the last column of $\underline Q^{(k)}$ does inverse iteration.
- **Shifts** (lec16_reading2 p4-p5). With shifts, $\prod_j(A-\mu^{(j)}I)=\underline Q^{(k)}\underline R^{(k)}$. The Rayleigh quotient of the last column is just the entry $A^{(k)}_{mm}$, so $\mu^{(k)}=A^{(k)}_{mm}$ is RQI on the last column (cubic). It can stall when two eigenvalues are symmetric about the shift, and the Wilkinson shift breaks that symmetry.
- **Why Hessenberg first** (course-pages L15; lec15 p1). Abel-Ruffini plus the companion matrix show no finite algorithm can give eigenvalues, so Schur form needs iteration. Unitary similarities cannot reach triangular form in finitely many steps (right-multiplication refills the zeros), but they can reach Hessenberg form. QR steps preserve Hessenberg form, cutting each step from $O(m^3)$ to $O(m^2)$, or $O(m)$ for tridiagonal (pset3 P1c).

**Worked example.** $A=\begin{psmallmatrix}2&1\\1&2\end{psmallmatrix}$, eigenvalues 3 and 1.
- Unshifted step: $a_1=(2,1)$ gives $q_1=(2,1)/\sqrt5$, $r_{12}=4/\sqrt5$, $q_2=(-1,2)/\sqrt5$, $R=\begin{psmallmatrix}\sqrt5&4/\sqrt5\\0&3/\sqrt5\end{psmallmatrix}$, and $RQ=\tfrac15\begin{psmallmatrix}14&3\\3&6\end{psmallmatrix}$. The trace stays 4, the off-diagonal entry shrinks from 1 to 0.6, and $A^{(1)}_{11}=2.8$ is exactly the Rayleigh quotient of one power-iteration step from $e_1$.
- Rayleigh shift $\mu=a_{22}=2$: $A-2I=\begin{psmallmatrix}0&1\\1&0\end{psmallmatrix}$ has $Q=A-2I$, $R=I$, so $RQ+2I=A$. Nothing moves: the eigenvalues $3,1$ are symmetric about the shift, the failure case.
- Wilkinson shift: $\delta=0$, so $\mu=2-1/1=1$ (taking $\mathrm{sign}(0)=1$), an exact eigenvalue. $A-I=\begin{psmallmatrix}1&1\\1&1\end{psmallmatrix}=QR$ with $q_1=(1,1)/\sqrt2$, $R=\begin{psmallmatrix}\sqrt2&\sqrt2\\0&0\end{psmallmatrix}$, and $RQ+I=\begin{psmallmatrix}3&0\\0&1\end{psmallmatrix}$: converged and deflated in one step.

## Variants and scaling up

- **Practical algorithm** (lec16_reading2 p7): tridiagonalize, shift, QR, recombine, and deflate when $A_{j,j+1}\approx0$, then recurse on the two blocks.
- **Accuracy** (lec16_reading2 p8): QR with Hessenberg reduction is backward stable, $\tilde Q\tilde\Lambda\tilde Q^T=A+\delta A$ with $\|\delta A\|/\|A\|=O(\epsilon)$, so for normal A the eigenvalues are accurate to $O(\epsilon\|A\|)$.
- **Non-symmetric real A**: Francis double shifts keep the arithmetic real with complex-conjugate shifts; the implicit-Q theorem lets the shifted step be done by "bulge chasing" (vocabulary).
- **Divide-and-conquer** for symmetric tridiagonal matrices (vocabulary).
- **SVD**: Golub-Kahan bidiagonalization (left and right Householder, about $2(2mn^2-\tfrac23n^3)$ flops, cheaper after a QR when $m\gg n$), then implicit QR on $B^*B$ without forming it (F25 Lecture13 p9-p11) **[F25 only]**; [[svd-low-rank-approximation]].
- **Large sparse problems** use Krylov methods instead; implicit restarting of Arnoldi applies shifted QR steps to the small Hessenberg matrix $H_n$ (lec19 p3; [[arnoldi-lanczos]]).
- In practice: "you are always just going to call LAPACK" for dense problems (course-pages L17).

## Recognition

- All eigenvalues of a small or medium dense matrix are needed: Hessenberg plus shifted QR (i.e. LAPACK).
- A question about why QR converges, or at what rate, or to what: translate to simultaneous power iteration (first columns) or inverse iteration (last column).
- A proof that an iteration on factorizations ($A^k=QR$, $(B^{-1}A)^k=SR$) converges to eigenvectors or a Schur form: the simultaneous-iteration induction.
- Stagnation of an unshifted or Rayleigh-shifted iteration on a symmetric pair of eigenvalues: switch to the Wilkinson shift.

## Applications

- [pset] QR and RQ are similar. Iterating on a random symmetric $5\times5$, the diagonal converges to the eigenvalues in descending order and $Q_1Q_2\cdots$ to the eigenvectors (sources/18.335/pset3.pdf#p1 P1b; sources/18.335/pset3sol.pdf#p1). Official solution.
- [pset] QR of a symmetric tridiagonal matrix costs O(m) by Givens and RQ stays tridiagonal (sources/18.335/pset3.pdf#p1 P1c; sources/18.335/pset3sol.pdf#p1-p2). Official solution.
- [exam] For non-Hermitian A with distinct $|\lambda_k|$, unshifted QR converges to Schur form: by induction $q_k\in\mathrm{span}\{x_1,\dots,x_k\}$, since Gram-Schmidt on $A^ne_k$ cancels the larger-$|\lambda|$ terms (sources/18.335/exam12.pdf#p1 P3; sources/18.335/exam12sol.pdf#p3). Official solution. A level-4 stretch question.
- [exam] The generalized-eigenproblem analogue: the SR factorization of $(B^{-1}A)^k$ converges to the eigenvectors, $S\to X\Phi$, because the B-inner product makes them orthogonal; ordinary QR would give Schur factors instead (sources/18.335/exam15.pdf#p2 P3c; sources/18.335/exam15sol.pdf#p2-p3). Official solution.
- Abel-Ruffini and the companion matrix: eigensolvers must be iterative; why Hessenberg and not Schur by finite similarities (sources/18.335/course-pages.txt#lec15; sources/18.335/lec15.pdf#p1).
- Householder Hessenberg reduction, $\tfrac{10}3m^3$ flops, backward stable (sources/18.335/lec15.pdf#p1).
- QR = simultaneous iteration; inverse iteration in the last column; Rayleigh and Wilkinson shifts; deflation; backward stability (sources/18.335/lec16_reading.pdf#p2-p3; sources/18.335/lec16_reading2.pdf#p2-p8; sources/18.335/course-pages.txt#lec16, #lec17).
- Rayleigh-shift failure on $\begin{psmallmatrix}0&1\\1&0\end{psmallmatrix}$ with $\mu=0$ ($RQ=A$); F25's Wilkinson shift "globally convergent, at least locally quadratically, almost always cubically"; one-step exact-shift lemma for unreduced Hessenberg H (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture13.pdf#p7-p8) **[F25 only]**; TB 29.
- Golub-Kahan SVD (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture13.pdf#p9-p11) **[F25 only]**.
- Implicit restarting of Arnoldi as shifted QR on $H_n$ (sources/18.335/lec19.pdf#p3).

## Facets

- statement
- derivation
- recognition
- applications
- two-phase-structure
- no-finite-eigensolver-abel
- why-hessenberg-not-schur
- qr-step-is-similarity
- qr-equals-simultaneous-iteration
- last-column-is-inverse-iteration
- rayleigh-vs-wilkinson-shift
- deflation
- hessenberg-preserved-cost-per-step
- nonhermitian-qr-to-schur
- francis-double-shift (vocab)
- divide-and-conquer (vocab)
- golub-kahan-bidiagonalization

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
