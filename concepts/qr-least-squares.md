---
id: qr-least-squares
title: QR factorization (Householder, Givens, Gram-Schmidt) for least squares
areas: [18.335]
prereqs: [conditioning-condition-number, floating-point-backward-stability, svd-low-rank-approximation]
confusable: [lu-cholesky-pivoting]
shares_idea: [arnoldi-lanczos, gaussian-quadrature-orthogonal-polynomials, eigenvalue-algorithms-qr-iteration, tangent-normal-cone-optimality, galerkin-cea-quasioptimality, pinn-operator-preconditioning, gauss-newton-least-squares]
sources: [sources/18.335/course-pages.txt#lec9, sources/18.335/course-pages.txt#lec10, sources/18.335/course-pages.txt#lec11, sources/18.335/lec9_reading.pdf#p1-p2, sources/18.335/lec10.pdf#p2-p12, sources/18.335/pset2sol.pdf#p2, sources/18.335/pset3.pdf#p1, sources/18.335/pset3sol.pdf#p1-p2, sources/18.335/exam08sol.pdf#p3, sources/18.335/exam10sol.pdf#p1-p2, sources/18.335/exam13sol.pdf#p1-p3, sources/18.335/exam15sol.pdf#p1-p2, sources/18.335/github-spring19/notes/Gram-Schmidt.ipynb, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture5.pdf#p3-p8, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture6.pdf#p1-p9, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture7.pdf#p2-p3, sources/18.335/github-fall2025/notes/Three-Ways-To-Solve-Least-Squares.ipynb, sources/18.335/github-fall2025/psets/pset2.pdf#p1, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell34]
---

## Statement

The move: solve least squares, and orthogonalize anything, with orthogonal transformations instead of the normal equations. Factor $A=QR$ (reduced: $Q\in\mathbb C^{m\times n}$ with $Q^*Q=I$, R upper triangular), then solve $R\hat x=Q^*b$ by back substitution. Build the factorization by orthogonal triangularization (Householder reflectors, or Givens rotations when the matrix is sparse or structured) or by modified Gram-Schmidt. Never use classical Gram-Schmidt when the columns are nearly dependent.

Least squares $\min_x\|Ax-b\|_2$ for full-column-rank $A\in\mathbb C^{m\times n}$, $m\ge n$:
$$\boxed{\hat x\ \text{solves}\ \min\|Ax-b\|_2\iff r=b-A\hat x\perp\mathrm{range}(A)\iff A^*A\hat x=A^*b\iff R\hat x=Q^*b.}$$

Cost and accuracy (F25 Lecture6 p9; TB 11, 19): by cost, normal equations < Householder (implicit Q, $2mn^2-\tfrac23n^3$) < MGS on $[A\ b]$ ($2mn^2$) < SVD (about $4mn^2$). By rounding error, normal equations give $O(\kappa^2\epsilon)$ and the other three $O(\kappa\epsilon)$ (when the residual is small).

Read it as: orthogonal maps do not amplify errors, so working with Q keeps the conditioning at $\kappa(A)$, while forming $A^*A$ squares it ([[conditioning-condition-number]]).

## Why it works

**Orthogonality condition** (course-pages L9). For any x, $\|b-Ax\|^2=\|r\|^2+\|A(\hat x-x)\|^2$ when $r\perp\mathrm{range}(A)$ (Pythagoras), so $\hat x$ is optimal exactly when $A^*r=0$. With $A=QR$: $A^*r=R^*(Q^*b-R\hat x)=0$ and R is invertible, so $R\hat x=Q^*b$. No $A^*A$ is ever formed.

**Two ways to triangularize** (lec10 p2; course-pages L10).
- Gram-Schmidt is *triangular orthogonalization*: it multiplies A on the right by triangular matrices, $AR_1R_2\cdots=\hat Q$. Those triangular factors can be ill-conditioned, so errors get amplified.
- Householder is *orthogonal triangularization*: it multiplies A on the left by unitary reflectors, $Q_n\cdots Q_1A=R$. Each $Q_k$ preserves norms, and a product of unitary maps is backward stable (pset2sol p2), so Householder QR is backward stable.

**Householder reflector** (lec10 p3-p8). To map x to a multiple of $e_1$, use $F=I-2\frac{vv^*}{v^*v}$ with $v=\mathrm{sign}(x_1)\|x\|e_1+x$. F is a reflection across the hyperplane orthogonal to v, so $Fx=-\mathrm{sign}(x_1)\|x\|e_1$. The sign is chosen so that $x_1$ and $\mathrm{sign}(x_1)\|x\|$ add rather than cancel. Q is never formed: store the $v_k$ and apply $Q^*b$ forward and $Qx$ backward (lec10 p9-p10).

**Classical vs modified Gram-Schmidt** (lec9_reading p1-p2). Both compute $q_j=P_ja_j/\|P_ja_j\|$ with $P_j$ the projector onto the complement of $q_1,\dots,q_{j-1}$. CGS applies $P_j=I-\hat Q_{j-1}\hat Q_{j-1}^*$ at once, dotting each $q_i$ against the *original* $a_j$. MGS applies $P_j=P_{\perp q_{j-1}}\cdots P_{\perp q_1}$ one projector at a time, dotting against the *partially orthogonalized* vector, so each projection removes the error left by the previous one. Exact arithmetic gives the same result; floating point does not.

**Worked example** (lec9_reading p1-p2). $a_1=(1,\epsilon,0,0)$, $a_2=(1,0,\epsilon,0)$, $a_3=(1,0,0,\epsilon)$, with $\epsilon$ so small that $1+\epsilon^2$ rounds to 1. Then $q_1=a_1$.
- CGS: $v_2=a_2-(q_1^*a_2)q_1=(0,-\epsilon,\epsilon,0)$, so $q_2=(0,-1,1,0)/\sqrt2$. Next $v_3=a_3-(q_1^*a_3)q_1-(q_2^*a_3)q_2=(0,-\epsilon,0,\epsilon)$, so $q_3=(0,-1,0,1)/\sqrt2$, and $q_2^*q_3=\tfrac12$. Orthogonality is lost completely.
- MGS: after removing $q_1$, $v_3=(0,-\epsilon,0,\epsilon)$; now dot *this* with $q_2$: $q_2^*v_3=\epsilon/\sqrt2$, and $v_3-\frac\epsilon{\sqrt2}q_2=(0,-\tfrac\epsilon2,-\tfrac\epsilon2,\epsilon)$, so $q_3=(0,-1,-1,2)/\sqrt6$ and $q_2^*q_3=0$.

## Variants and scaling up

- **MGS stability** (Higham Thm 19.13, quoted in F25 Lecture6 p4) **[F25 only]**: $\|\hat Q^*\hat Q-I\|_2\le\frac{c\,\epsilon\kappa_2(A)}{1-c'\epsilon\kappa_2(A)}$, so orthogonality degrades with $\kappa$. But the product $\hat Q\hat R$ is backward stable, and MGS equals Householder applied to A padded with zeros, which is why least squares by MGS on the augmented matrix $[A\ b]$ is accurate (course-pages L10; exam15sol p1).
- **Givens rotations** (lec10 p11-p12): zero one entry at a time by a 2x2 rotation; $3mn^2-n^3$ flops, 50% more than Householder, but they skip existing zeros, so they suit Hessenberg, tridiagonal and updated matrices.
- **Square systems**: Householder QR costs $\tfrac43n^3$ and is backward stable, twice LU's cost without LU's growth-factor caveat (F25 Lecture7 p2-p3) **[F25 only]**; [[lu-cholesky-pivoting]].
- **Rank-deficient or ill-posed problems**: use the SVD or column pivoting ([[svd-low-rank-approximation]]); for nonlinear least squares each Gauss-Newton step is one of these linear problems ([[gauss-newton-least-squares]]).
- **Arnoldi** is MGS applied to Krylov vectors, and GMRES's small least-squares problem is solved by Givens rotations on a Hessenberg matrix ([[arnoldi-lanczos]], [[gmres]]).
- **Projection = orthogonality of the residual** is the same idea as Galerkin orthogonality and the normal cone of a subspace ([[galerkin-cea-quasioptimality]], [[tangent-normal-cone-optimality]]).

## Recognition

- An overdetermined or least-squares fit, a projection onto a subspace, or "orthonormalize these vectors".
- Someone proposes $A^*A$ (normal equations, a squared operator such as a PINN-style least-squares loss): conditioning squares, so prefer QR on A itself ([[pinn-operator-preconditioning]]).
- Nearly dependent columns (monomial or Vandermonde bases, Krylov vectors): CGS will fail; use MGS, Householder, or a better basis.
- A matrix with structure to keep (Hessenberg, tridiagonal, banded, a rank-1 update of a factored matrix): Givens.
- A weighted or generalized least-squares problem: change variables with a Cholesky or LU factor first, then QR.

## Applications

- CGS vs MGS by hand; the projector form; MGS costs $\sim2mn^2$ (sources/18.335/lec9_reading.pdf#p1-p2).
- Parenthesization: $q(q^*a)$ is $O(m)$, $(qq^*)a$ is $O(m^2)$ (sources/18.335/course-pages.txt#lec9).
- Householder details: the sign choice, implicit Q, cost $2mn^2-\tfrac23n^3$ (sources/18.335/lec10.pdf#p5-p10; sources/18.335/course-pages.txt#lec11).
- Givens QR bottom-up, $3mn^2-n^3$ flops (sources/18.335/lec10.pdf#p11-p12).
- [pset] Givens vs Householder (TB 10.4): a Givens rotation is a reflection through the axis rotated by $\theta/2$; 6 vs 4 flops per entry; Givens can skip zeros (sources/18.335/pset3.pdf#p1 P1a; sources/18.335/pset3sol.pdf#p1). Official solution.
- [pset] QR of a symmetric tridiagonal matrix (TB 28.2): R has two superdiagonals, Q is upper Hessenberg, RQ is tridiagonal, and the cost is O(m) via Givens (sources/18.335/pset3.pdf#p1 P1c; sources/18.335/pset3sol.pdf#p1-p2). Official solution.
- [exam] QR updating: factor $A+uv^*$ in $O(m^2)$: $z=Q^*u$; Givens rotations bottom-up reduce z to a multiple of $e_1$, turning $R+zv^*$ upper Hessenberg; one more Givens per column restores triangular form (sources/18.335/exam13.pdf#p1-p2 P3; sources/18.335/exam13sol.pdf#p2-p3). Official solution.
- [exam] Augmented matrix $(A,b)$: reading $\hat Q^*b$ off the last column of $\breve R$ changes nothing for CGS or implicit-Q Householder, but matters for MGS, which subtracts the $q_i$ components from b before dotting with $q_{i+1}$ (sources/18.335/exam15.pdf#p1 P2; sources/18.335/exam15sol.pdf#p1-p2). Official solution.
- [exam] Entries of $(A^*A)^{-1}$ without squaring $\kappa$: $C_{ij}=(\hat R^{-1}e_i)^*(\hat R^{-1}e_j)$ by back substitution (sources/18.335/exam13.pdf#p1 P2a; sources/18.335/exam13sol.pdf#p1). Official solution.
- [exam] Weighted least squares $\min\|Ax-b\|_W$: Cholesky $W=R^*R$, then QR of $RA$ (normal equations or $\sqrt W$ by eigendecomposition are worse) (sources/18.335/exam08.pdf#p2 P6; sources/18.335/exam08sol.pdf#p3). Official solution.
- [exam] $\min\|B^{-1}(Ax-b)\|_2$: LU of B, then Householder QR of $B^{-1}A$ (or LAPACK's generalized QR), rather than the normal equations $A^*B^{-*}B^{-1}Ax=A^*B^{-*}B^{-1}b$ (sources/18.335/exam10.pdf#p1 P2; sources/18.335/exam10sol.pdf#p1-p2). Official solution.
- Degree-14 polynomial fit to 100 points of $e^{\sin4x}$ ($\kappa_{A\to c}\approx10^{10}$): normal equations give 0 correct digits, SVD 7, plain MGS poor, MGS on $[A\ b]$ 7, Householder 6; a Chebyshev basis at Chebyshev points removes the ill-conditioning (sources/18.335/github-fall2025/notes/Three-Ways-To-Solve-Least-Squares.ipynb#cell0-#cell19) **[F25 only]**; TB 19.
- CGS vs MGS on a matrix with singular values graded from $2^{-1}$ to $2^{-80}$ (TB 9): CGS's $r_{jj}$ errors sit at $\sqrt\epsilon$, MGS's at $\epsilon$; both give a far-from-orthogonal Q, Householder an orthogonal one (sources/18.335/github-spring19/notes/Gram-Schmidt.ipynb#cell1-#cell21) **[S19 GitHub only]**.
- [pset F25] Hadamard's inequality $|\det A|^2\le\prod_i\sum_j|a_{ij}|^2$ via QR (sources/18.335/github-fall2025/psets/pset2.pdf#p1 P1a) **[F25 only]**. No posted solution.
- Summary of methods by cost and error (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture6.pdf#p9; least squares via SVD and its cost in Lecture5.pdf#p5-p7) **[F25 only]**.
- Kelley's banded two-point BVP: the Newton step uses a banded QR, with A padded by two extra upper bands, because QR supported single-precision factorization when LU did not (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell34).

Note (errata): sources/18.335/pset3sol.pdf#p1 writes "$s_2=\cos(\theta/2)$" where $\sin(\theta/2)$ is meant, and heads Problem 1 as "Problem 2". sources/18.335/exam13sol.pdf#p3 (P3c) says "restore tridiagonal form"; it should be upper-triangular form.

## Facets

- statement
- derivation
- recognition
- applications
- residual-perp-range
- normal-equations-kappa-squared
- triangular-orthogonalization-vs-orthogonal-triangularization
- projector-form-of-gs
- cgs-vs-mgs
- mgs-orthogonality-loss-kappa-eps
- mgs-QR-product-backward-stable
- augmented-mgs-trick
- householder-reflector-sign-choice
- implicit-Q
- givens-rotations
- qr-rank-1-update
- weighted-least-squares-by-cholesky
- flop-counts
- qr-for-square-systems
- parenthesization-q(qTa)

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
