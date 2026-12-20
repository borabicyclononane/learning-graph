---
id: lu-cholesky-pivoting
title: Gaussian elimination as PA = LU: pivoting, growth, Cholesky
areas: [18.335]
prereqs: [gaussian-elimination-schur, floating-point-backward-stability, conditioning-condition-number]
confusable: [qr-least-squares]
shares_idea: [gaussian-elimination-schur, sparse-direct-fill-in, elimination-graph-chordality, adjoint-method]
sources: [sources/18.335/course-pages.txt#lec13, sources/18.335/course-pages.txt#lec14, sources/18.335/exam19.pdf#p2, sources/18.335/exam19sol.pdf#p2-p3, sources/18.335/exam15sol.pdf#p2, sources/18.335/exam08sol.pdf#p3, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture7.pdf#p4-p8, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture8.pdf#p1-p8, sources/18.335/github-fall2025/notes/Is-Gaussian-Elimination-Unstable.ipynb, sources/18.335/github-fall2025/psets/pset2.pdf#p1-p2, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell6]
---

## Statement

The move: solve $Ax=b$ by factoring $PA=LU$ once, then doing two triangular solves ($Ly=Pb$, $Ux=y$) for each right-hand side. Never form $A^{-1}$.
- Row operations are left-multiplications by $L_k=I-\ell_ke_k^*$, and their inverses just collect the multipliers into L.
- Pivot (swap in the row with the largest $|a_{jk}|$) so that $|\ell_{jk}|\le1$, which keeps element growth in check.
- Exploit structure: SPD means Cholesky $A=R^*R$ (or $LL^*$) with no pivoting at half the cost; banded or tridiagonal means linear time.

Cost: $\sim\tfrac23m^3$ flops for the factorization (TB 20 count; Kelley's $N^3/3$ counts a multiply-add pair as one flop, SIAMFANLCh2 cell6), $\sim m^2$ per pair of triangular solves; Cholesky $\sim\tfrac13m^3$.

Stability (F25 Lecture7 p8, Lecture8 p1, p4-p5; course-pages L13), with growth factor $\rho$:
$$\boxed{(A+\Delta A)\hat x=b,\quad|\Delta A|\le\gamma_{3n}|\hat L||\hat U|,\qquad\|\Delta A\|_\infty\le n^2\gamma_{3n}\rho_n\|A\|_\infty,\quad\rho_n\le2^{n-1}\ \text{(partial pivoting).}}$$

Read it as: GE with partial pivoting is backward stable *exactly when U does not grow*. The worst case $2^{n-1}$ is attained, so in the formal sense GEPP is not backward stable, yet large growth essentially never occurs for matrices met in practice. Cholesky has no growth at all.

## Why it works

**Elimination as a factorization** (TB 20; F25 Lecture7 p4-p5). Step k subtracts $\ell_{jk}=a_{jk}/a_{kk}$ times row k from row j. That is $L_k=I-\ell_ke_k^*$ with $\ell_k$ zero in its first k entries, and $L_k^{-1}=I+\ell_ke_k^*$. Products of these inverses simply place the multipliers below the diagonal, since $e_k^*\ell_j=0$ for $j>k$. So $L_{m-1}\cdots L_1A=U$ gives $A=LU$ with unit lower-triangular L.

**After k steps the trailing block is the Schur complement** $A_{22}-A_{21}A_{11}^{-1}A_{12}$ ([[gaussian-elimination-schur]]); the scalar pivot recurrence for tridiagonal matrices below is that Schur complement in scalar form.

**Why pivot** (TB 21; F25 Lecture8 p1-p2) **[F25 only]**. $A=\begin{psmallmatrix}\epsilon&1\\1&1\end{psmallmatrix}$ without pivoting gives $\ell_{21}=1/\epsilon$ and $u_{22}=1-1/\epsilon$, which rounds to $-1/\epsilon$. Then $\hat L\hat U=\begin{psmallmatrix}\epsilon&1\\1&0\end{psmallmatrix}$: an $O(1)$ backward error, although A is perfectly conditioned. Swapping the rows first gives $|\ell|=\epsilon\le1$ and an accurate factorization. LU without pivoting need not even exist ($\begin{psmallmatrix}0&1\\1&0\end{psmallmatrix}$).

**Backward error and growth** (F25 Lecture7 p8, Lecture8 p1, p4-p5) **[F25 only]**. The computed factors satisfy $\hat L\hat U=A+\delta A$ with $|\delta A|$ a small multiple of $\epsilon|\hat L||\hat U|$, and each triangular solve is backward stable ([[floating-point-backward-stability]]). Together, $|\Delta A|\le\gamma_{3n}|\hat L||\hat U|$. With partial pivoting $|\ell_{ij}|\le1$, so the size of $|\hat L||\hat U|$ is controlled by $\max|u_{ij}|$. By induction each elimination step at most doubles the largest entry, $|u_{ij}|\le2^{i-1}\max|a_{ij}|$, giving $\rho_n\le2^{n-1}$. The matrix with 1 on the diagonal, $-1$ below it and 1 in the last column attains it. For Gaussian random A, typically $\rho_n=O(\sqrt n)$.

**Cholesky** (TB 23; F25 Lecture8 p6-p7) **[F25 only]** for the bounds. For Hermitian positive definite A, $A=LDU$ with $U=L^*$ by symmetry and uniqueness, and $D>0$, giving $A=(LD^{1/2})(LD^{1/2})^*$. The backward error is $|\Delta A|\le\gamma_{3n+1}|\hat L^T||\hat L|$ and there is no growth, because $\|\,|L^*||L|\,\|_2\le n\|A\|_2$ (taught directly: $\|\,|L^*||L|\,\|_2\le\|L\|_F^2=\mathrm{tr}A\le n\|A\|_2$, since $a_{ii}=\sum_j|\ell_{ij}|^2$). No pivoting is needed.

**Worked example** (TB 20; F25 Lecture7 p5). $A=\begin{psmallmatrix}2&1&1\\4&3&3\\8&7&9\end{psmallmatrix}$. Step 1: multipliers 2 and 4 give rows $(0,1,1)$ and $(0,3,5)$. Step 2: multiplier 3 gives $(0,0,2)$. So
$$L=\begin{psmallmatrix}1&&\\2&1&\\4&3&1\end{psmallmatrix},\qquad U=\begin{psmallmatrix}2&1&1\\&1&1\\&&2\end{psmallmatrix},$$
and $\det A=2\cdot1\cdot2=4$. (With partial pivoting the first pivot would be 8, from row 3.)

## Variants and scaling up

- LU without pivoting exists (with nonzero pivots) exactly when the leading principal minors of A are nonzero (taught directly; TB 20).
- Complete pivoting (rows and columns) has much smaller worst-case growth but is rarely worth the search cost.
- $LDL^*$ for symmetric indefinite matrices, with symmetric pivoting (TB 20-23; F25 Lecture8 p7) **[F25 only]**.
- Tridiagonal (Thomas algorithm) in O(n); band LU keeps the lower bandwidth $b_l$, while partial pivoting widens U's bandwidth from $b_u$ to $b_u+b_l$ (F25 Lecture8 p7-p8) **[F25 only]**; [[sparse-direct-fill-in]] for general sparsity, where fill-in is the chordal completion of the elimination graph ([[elimination-graph-chordality]]).
- Cholesky as a change of basis: with $B=LL^*$, the B-inner product becomes the standard one in the variable $L^*x$; this turns weighted least squares and generalized eigenproblems into standard ones.
- QR solves square systems backward stably with no growth caveat, at twice the cost ([[qr-least-squares]]).
- A factorization, once computed, also solves the transposed (adjoint) system for free, which is what makes adjoint sensitivities cheap ([[adjoint-method]]).

## Recognition

- Many right-hand sides, or repeated solves with one matrix (inverse iteration, chord/Newton steps, adjoints): factor once.
- An expression containing $A^{-1}$: rewrite as a solve.
- SPD (stiffness matrices, Gram matrices, covariance, $A^*A+\alpha I$): Cholesky.
- Tridiagonal or banded (1D discretizations, Hessenberg/tridiagonal reduced eigenproblems): linear-time elimination.
- A tiny pivot, or a backward error far above $\epsilon\|A\|$: pivoting or growth is the issue, not conditioning.

## Applications

- Course framing: GE gives A = LU; triangular solves cost the same as a matvec, so forming $A^{-1}$ wastes work and accuracy; partial pivoting as PA = LU; the exponentially growing U example shows the bound is "practically useless" and that GE works because of the matrices met in practice (sources/18.335/course-pages.txt#lec13).
- Specialized solvers: Cholesky (half the time and memory), tridiagonal and banded in linear time, triangular, sparse (sources/18.335/course-pages.txt#lec14).
- [exam] Newton on $\det(A-zI)$ for Hermitian A: reduce once to tridiagonal $H=Q^*AQ$, then evaluate $\det(H-zI)$ in $\Theta(m)$ by the pivot recurrence $d_{k+1}=(a_{k+1}-z)-|b_k|^2/d_k$ (the solution writes it for $\det H$, $z=0$, then shifts), rewritten as the continuant $p_{k+1}=p_k(a_{k+1}-z)-p_{k-1}|b_k|^2$ to avoid division by zero (or by Givens QR) (sources/18.335/exam19.pdf#p2 P4; sources/18.335/exam19sol.pdf#p2-p3; TB 30.9). Official solution.
- [exam] Hermitian-definite generalized eigenproblem $Ax=\lambda Bx$: real $\lambda$ and B-orthogonal eigenvectors; an "SR" factorization $B^{-1}A=SR$ with $S^*BS=I$, either by MGS in the B-inner product (cancel $B^{-1}$ against B to stay $\Theta(m^3)$) or by Cholesky $B=LL^*$, QR of $L^{-1}A$, $S=L^{-*}Q$ (sources/18.335/exam15.pdf#p1-p2 P3a-b; sources/18.335/exam15sol.pdf#p2). Official solution.
- [exam] Cholesky of a weight matrix turns weighted least squares into ordinary least squares (sources/18.335/exam08sol.pdf#p3; [[qr-least-squares]]). Official solution.
- The 3x3 factorization above and the why-pivot example (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture7.pdf#p5; Fall_18.335_Lecture8.pdf#p1-p2) **[F25 only]**.
- The $2^{n-1}$ growth matrix (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture8.pdf#p5) and the notebook "Is GE unstable?": for that integer matrix the computed $\hat L\hat U$ has zero backward error, yet the solve loses accuracy as m grows; it samples $\rho=\|U\|/\|A\|$ over random matrices and asks the reader to bring the bad case to life (TB 22.2) (sources/18.335/github-fall2025/notes/Is-Gaussian-Elimination-Unstable.ipynb#cell2-#cell11) **[F25 only]**.
- [pset F25] Hilbert systems with your own GEPP and Cholesky, then regularize (sources/18.335/github-fall2025/psets/pset2.pdf#p2 P4a,c); a Hermitian matrix with positive diagonal that is strictly or irreducibly diagonally dominant is PD, and $\|x\|_A$ is a norm via Cholesky (#p1 P1b-c); solve $(U_1U_2-\lambda I)x=b$ in $O(n^2)$ (#p1 P2) **[F25 only]**. No posted solutions.
- Kelley's Newton solvers factor the Jacobian in place, $A=PLU$ via `lu!`, at $N^3/3+O(N^2)$ flops for the factorization and $N^2+O(N)$ for the two triangular solves, and may store and factor it in single precision (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell6).

Note: growth-factor conventions differ. F25 Lecture8 p2 uses $\max(\|L\|_\infty,\|U\|_\infty)/\|A\|_\infty$ and remarks that $\|\,|L||U|\,\|$ is the right quantity; TB 22 uses $\max|u_{ij}|/\max|a_{ij}|$. The 2019 term has no notes or pset on LU (L13-L14 are summary-only); mechanics and bounds come from F25 and TB 20-23.

## Facets

- statement
- derivation
- recognition
- applications
- elimination-matrices-collect-multipliers
- two-triangular-solves
- factor-once-many-rhs
- never-form-inverse
- lu-existence-leading-minors
- backward-error-abs-L-abs-U
- growth-factor
- partial-pivoting-bounded-multipliers
- wilkinson-2-to-n-worst-case
- growth-rare-in-practice
- complete-pivoting
- cholesky-no-pivoting-half-cost
- cholesky-as-change-of-basis
- ldlt-symmetric-indefinite
- tridiagonal-thomas
- tridiagonal-determinant-continuant
- banded-bandwidth-under-pivoting
- trailing-block-is-schur-complement
- flop-conventions

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
