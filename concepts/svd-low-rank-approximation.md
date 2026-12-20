---
id: svd-low-rank-approximation
title: The SVD and best low-rank approximation
areas: [18.335, math-foundations]
prereqs: [min-max-rayleigh]
confusable: [eigenvalue-perturbation-nonnormality]
shares_idea: [eigenvalue-algorithms-qr-iteration, qr-least-squares, tikhonov-regularization, bayesian-inversion-laplace, scale-invariant-physics-updates]
sources: [sources/18.335/course-pages.txt#lec5, sources/18.335/course-pages.txt#lec7, sources/18.335/course-pages.txt#lec8, sources/18.335/pset2.pdf#p1, sources/18.335/pset2sol.pdf#p4-p5, sources/18.335/exam08.pdf#p2, sources/18.335/exam08sol.pdf#p2-p3, sources/18.335/exam10sol.pdf#p1, sources/18.335/exam11sol.pdf#p2, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture4.pdf#p5-p8, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture5.pdf#p2-p7, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture13.pdf#p9-p11, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture23.pdf#p1-p8, sources/18.335/github-fall2025/psets/pset1.pdf#p2, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p32, sources/sciml/pbdl-book/physgrad-hig.md]
---

## Statement

The move: write any matrix as a rotation, an axis scaling and a rotation, $A=U\Sigma V^*$, and read every 2-norm question off the singular values $\sigma_1\ge\sigma_2\ge\dots\ge0$. In particular, the best rank-$k$ approximation is obtained by cutting the sum $\sum_i\sigma_iu_iv_i^*$ after $k$ terms, and the error is exactly the discarded singular values.

For $A\in\mathbb C^{m\times n}$ (F25 Lecture4 p5-p7): $U=[u_1\cdots u_m]$ and $V=[v_1\cdots v_n]$ are unitary (left and right singular vectors), and $\Sigma\in\mathbb R^{m\times n}$ is diagonal with $\sigma_1\ge\dots\ge\sigma_p\ge0$, $p=\min\{m,n\}$. With $r=\mathrm{rank}\,A$:
- $r$ is the number of nonzero $\sigma_i$; $\mathrm{range}(A)=\mathrm{span}\{u_1,\dots,u_r\}$ and $\mathrm{null}(A)=\mathrm{span}\{v_{r+1},\dots,v_n\}$;
- $\|A\|_2=\sigma_1$, $\|A\|_F^2=\sum\sigma_i^2$, and for invertible square A, $\kappa_2(A)=\sigma_1/\sigma_n$;
- $A=\sum_{i=1}^r\sigma_iu_iv_i^*$ (outer-product expansion); the pseudoinverse is $A^+=V\Sigma^+U^*$.

Eckart-Young (1936), with $A_k=\sum_{i=1}^k\sigma_iu_iv_i^*$ (F25 Lecture4 p7):
$$\boxed{\min_{\mathrm{rank}B\le k}\|A-B\|_2=\|A-A_k\|_2=\sigma_{k+1},\qquad\min_{\mathrm{rank}B\le k}\|A-B\|_F=\|A-A_k\|_F=\Big(\sum_{i>k}\sigma_i^2\Big)^{1/2}.}$$

Read it as: A maps the orthonormal basis $v_i$ to the orthogonal vectors $\sigma_iu_i$. The $\sigma_i$ say how much A stretches each direction, so norms, rank, conditioning and the best compression all depend only on them.

## Why it works

**Existence** (F25 Lecture4 p6; also the course-pages L5 motivation).
1. $A^*A$ is Hermitian positive semidefinite, so $A^*A=V\,\mathrm{diag}(\sigma_1^2,\dots,\sigma_n^2)\,V^*$ with orthonormal $v_i$ and $\sigma_i\ge0$ ([[min-max-rayleigh]] for the real, nonnegative spectrum).
2. $\mathrm{rank}(A^*A)=\mathrm{rank}(A)=r$, so $\sigma_1\ge\dots\ge\sigma_r>0=\sigma_{r+1}=\dots$.
3. Set $u_i=Av_i/\sigma_i$ for $i\le r$. These are orthonormal: $u_i^*u_j=v_i^*A^*Av_j/(\sigma_i\sigma_j)=\sigma_j^2\delta_{ij}/(\sigma_i\sigma_j)=\delta_{ij}$.
4. $Av_i=\sigma_iu_i$ for $i\le r$ by definition, and $Av_i=0$ for $i>r$ (those $v_i$ span the null space). Complete $u_1,\dots,u_r$ to an orthonormal basis of $\mathbb C^m$. Then $AV=U\Sigma$.

**Reading off the facts** (F25 Lecture4 p7). Unitary factors do not change 2-norms, so $\|A\|_2=\|\Sigma\|_2=\sqrt{\lambda_{max}(\Sigma^T\Sigma)}=\sigma_1$; similarly $\|A^{-1}\|_2=1/\sigma_n$, giving $\kappa_2=\sigma_1/\sigma_n$. Rank, range and null space come from $Av_i=\sigma_iu_i$.

**Eckart-Young, 2-norm** (optional depth: Trefethen & Bau Lecture 5; F25 states it without proof).
1. $A_k$ achieves it: $A-A_k=\sum_{i>k}\sigma_iu_iv_i^*$ has largest singular value $\sigma_{k+1}$.
2. Nothing does better. Suppose $\mathrm{rank}B\le k$ and $\|A-B\|_2<\sigma_{k+1}$. Then $\dim\mathrm{null}(B)\ge n-k$, and $\mathrm{span}\{v_1,\dots,v_{k+1}\}$ has dimension $k+1$. The dimensions add to more than n, so the two subspaces share a unit vector w.
3. For that w, $\|(A-B)w\|=\|Aw\|$ since $Bw=0$, and $\|Aw\|\ge\sigma_{k+1}$ since w is a unit combination of $v_1,\dots,v_{k+1}$. This contradicts $\|A-B\|_2<\sigma_{k+1}$.

**Eckart-Young, Frobenius** (taught directly; F25 states it). Weyl's inequality $\sigma_{i+j-1}(X+Y)\le\sigma_i(X)+\sigma_j(Y)$ follows from the 2-norm argument: $\sigma_i(X)$ is the distance from X to rank $i-1$ matrices, and the sum of a rank-$(i-1)$ and a rank-$(j-1)$ approximation has rank at most $i+j-2$. Take $X=A-B$ and $Y=B$ with $\mathrm{rank}B\le k$, so $\sigma_{k+1}(B)=0$. Then $\sigma_{i+k}(A)\le\sigma_i(A-B)$ for each i, and summing squares gives $\|A-B\|_F^2\ge\sum_i\sigma_{i+k}(A)^2=\sum_{i>k}\sigma_i^2$.

**Why not compute it from $A^*A$** (course-pages L5). Forming $A^*A$ squares the condition number, $\kappa(A^*A)=\kappa(A)^2$, so small singular values drown in roundoff. Example: $A=\begin{psmallmatrix}1&1\\\sqrt\epsilon&0\\0&\sqrt\epsilon\end{psmallmatrix}$ is full rank, but $\mathrm{fl}(A^*A)=\begin{psmallmatrix}1&1\\1&1\end{psmallmatrix}$ is singular (F25 Lecture13 p10). Practical SVDs bidiagonalize A directly (Golub-Kahan; [[eigenvalue-algorithms-qr-iteration]]).

**Worked example.** $A=\begin{psmallmatrix}3&0\\4&5\end{psmallmatrix}$. $A^TA=\begin{psmallmatrix}25&20\\20&25\end{psmallmatrix}$ has eigenvalues 45 and 5 with eigenvectors $(1,1)/\sqrt2$ and $(1,-1)/\sqrt2$, so $\sigma_1=3\sqrt5$, $\sigma_2=\sqrt5$, $\kappa_2=3$. Then $u_1=Av_1/\sigma_1=(3,9)/(\sqrt2\cdot3\sqrt5)=(1,3)/\sqrt{10}$. The best rank-1 approximation is $A_1=\sigma_1u_1v_1^T=\tfrac32\begin{psmallmatrix}1&1\\3&3\end{psmallmatrix}$, and $A-A_1=\tfrac12\begin{psmallmatrix}3&-3\\-1&1\end{psmallmatrix}$ has 2-norm $\tfrac12\sqrt{20}=\sqrt5=\sigma_2$ (and Frobenius norm $\sqrt5$ too, since only one $\sigma$ is discarded). Check: $\|A\|_F^2=50=45+5$.

## Variants and scaling up

- Reduced SVD $A=\hat U\hat\Sigma V^*$ with $\hat U\in\mathbb C^{m\times n}$ for $m\ge n$; full vs reduced only differ by a basis of the orthogonal complement of the range.
- Hermitian dilation: $\begin{psmallmatrix}0&A^*\\A&0\end{psmallmatrix}$ has eigenvalues $\pm\sigma_i$ with eigenvectors $(v_i;\pm u_i)/\sqrt2$, which turns SVD questions into Hermitian eigenproblems (pset2 P4c below). It is also the starting point of Golub-Kahan (F25 Lecture5 p3) and of BiCG viewed as CG on $[0,A;A^*,0]$ (course-pages L23).
- For a normal matrix the singular values are the $|\lambda_i|$; in general they differ, and for non-normal A the eigenvalues say little about $\|A^k\|$ ([[eigenvalue-perturbation-nonnormality]]).
- Pseudoinverse and least squares: $\hat x=A^+b=V\Sigma^+U^*b$ is the minimum-norm least-squares solution; via the SVD it costs about $4mn^2$ and is backward stable (F25 Lecture5 p5-p7; [[qr-least-squares]]).
- Truncated SVD and Tikhonov are two filters on the same expansion $\sum_i\frac{u_i^*b}{\sigma_i}v_i$: truncation drops terms with small $\sigma_i$, Tikhonov multiplies them by $\sigma_i^2/(\sigma_i^2+\alpha)$ (taught directly; [[tikhonov-regularization]]).
- Randomized SVD (F25 Lecture23 p4): draw a Gaussian $\Omega\in\mathbb R^{n\times(k+p)}$ with oversampling p, form $Y=A\Omega$, take $Y=\hat Q_{k+p}R$, then compute the small SVD of $B=\hat Q_{k+p}^TA$ and lift its left vectors by $\hat Q_{k+p}$. The perturbation lemma $\|(I-P_Y)A\|^2\le\|\bar\Sigma\|^2+\|\bar\Sigma\,\Omega_2\Omega_1^+\|^2$ (with $\Omega_1=V_k^T\Omega$, $\Omega_2=\bar V^T\Omega$) gives $\mathbb E\|(I-P_Y)A\|_F^2\le(1+\frac k{p-1})\sum_{j>k}\sigma_j^2$ (F25 Lecture23 p6) **[F25 only]**. Only products with A are needed, which is what matrix-free Hessian methods use (applications below).
- Stable rank $\|A\|_F^2/\|A\|_2^2$ lies between 1 and $\mathrm{rank}A$ (F25 pset1 P4).

## Recognition

- Any question about $\|A\|_2$, $\kappa_2$, rank, numerical rank, or distance to rank-deficiency: go to singular values.
- "Best approximation by something of rank k" (compression, PCA, POD bases, low-rank Hessians): truncate the SVD.
- A block matrix built from A and $A^*$ ($\begin{psmallmatrix}0&A^*\\A&0\end{psmallmatrix}$, $\begin{psmallmatrix}I&B\\B^*&I\end{psmallmatrix}$, $\begin{psmallmatrix}\alpha I&A^*\\A&\alpha I\end{psmallmatrix}$): build its eigenvectors from $(v_i;\pm u_i)$.
- A step that would form $A^*A$ or $AA^*$: ask whether the conditioning can afford squaring.
- A rank-deficient or ill-conditioned least-squares or inverse problem: pseudoinverse with a cutoff, or a Tikhonov filter.

## Applications

- [pset] A real matrix has a real SVD: the real or imaginary parts of the eigenvectors of the real-symmetric $A^*A$ are eigenvectors too, and repeated $\sigma$'s are handled by re-orthonormalizing (TB 4.5) (sources/18.335/pset2.pdf#p1 P4a; sources/18.335/pset2sol.pdf#p4). Official solution.
- [pset] Full-rank matrices are dense: raise the zero singular values to $\epsilon/2$ and use $\|A-B\|_2=\sigma_{r+1}$ (TB 5.2) (sources/18.335/pset2.pdf#p1 P4b; sources/18.335/pset2sol.pdf#p5). Official solution.
- [pset] The Hermitian dilation $\begin{psmallmatrix}0&A^*\\A&0\end{psmallmatrix}=Q\begin{psmallmatrix}\Sigma&\\&-\Sigma\end{psmallmatrix}Q^*$ with $Q=\begin{psmallmatrix}V&V\\U&-U\end{psmallmatrix}/\sqrt2$ (TB 5.4) (sources/18.335/pset2.pdf#p1 P4c; sources/18.335/pset2sol.pdf#p5). Official solution.
- [exam] $\kappa_2\begin{psmallmatrix}I&B\\B^*&I\end{psmallmatrix}=\frac{1+\|B\|_2}{1-\|B\|_2}$ for $\|B\|_2<1$: the columns of $X_\pm=\begin{psmallmatrix}U\\\pm V\end{psmallmatrix}$ are eigenvectors with eigenvalues $1\pm\sigma_i$; pad V with zero columns when B is not square (sources/18.335/exam08.pdf#p2 P5; sources/18.335/exam08sol.pdf#p2-p3). Official solution.
- [exam] $\kappa(A)=1$ forces $A=cQ$ with $Q^*Q=I$: all singular values are equal, so $A=\sigma\hat U\hat V^*$ (sources/18.335/exam11.pdf#p1 P3b; sources/18.335/exam11sol.pdf#p2). Official solution.
- [exam] The SVD as a map $A\mapsto(U,\Sigma,V)$ cannot be backward stable, because the computed $\tilde U$ is never exactly unitary; practical algorithms are stable (sources/18.335/exam10.pdf#p1 P1; sources/18.335/exam10sol.pdf#p1; [[floating-point-backward-stability]]). Official solution.
- [pset F25] $\|C\|_2$ and $\kappa_2(C)$ for $C=\begin{psmallmatrix}\alpha I&A^*\\A&\alpha I\end{psmallmatrix}$, and the stable-rank bounds (sources/18.335/github-fall2025/psets/pset1.pdf#p2 P4) **[F25 only]**. No posted solution.
- Course framing: the L2 norm of A is $\sqrt{\lambda_{max}(A^*A)}$ by the min-max theorem, and the SVD is introduced to avoid solving two eigenproblems and squaring $\kappa$ (sources/18.335/course-pages.txt#lec5); the guest lectures covered the SVD, PCA, the GSVD and least squares via QR or SVD (sources/18.335/course-pages.txt#lec7, #lec8; no notes posted).
- Existence proof and facts 1-4 (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture4.pdf#p5-p7) **[F25 only]**; Eckart-Young in both norms, stated (#p7).
- Regularizing ill-conditioned problems follows the SVD in F25 (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture4.pdf#p7-p8) **[F25 only]**; [[tikhonov-regularization]], [[conditioning-condition-number]].
- Least squares via the SVD, its cost and stability (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture5.pdf#p5-p7) **[F25 only]**; normal equations lose all digits on the degree-14 Vandermonde fit while the SVD keeps 7 (sources/18.335/github-fall2025/notes/Three-Ways-To-Solve-Least-Squares.ipynb#cell6-#cell15) **[F25 only]**.
- Golub-Kahan bidiagonalization computes the SVD without forming $A^*A$ (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture13.pdf#p9-p11) **[F25 only]**; [[eigenvalue-algorithms-qr-iteration]].
- Randomized SVD and its error bounds; PCA is the same low-rank problem for centred data (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture23.pdf#p1-p8) **[F25 only]**.
- Bayesian inverse problems: the data-misfit Hessian is low-rank; its dominant eigenpairs come from a randomized eigensolver that needs only Hessian actions, $O(r)$ of them (r plus a few oversampling products), each costing a linearized forward and adjoint PDE solve, with r independent of the mesh (sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p32); [[bayesian-inversion-laplace]], [[adjoint-hessian-action]].
- Half-inverse gradients (HIG) in physics-based deep learning: the update uses $A^{-1/2}=V\Lambda^{-1/2}U^T$ computed by an SVD of the stacked Jacobian, with small singular values truncated (sources/sciml/pbdl-book/physgrad-hig.md); [[scale-invariant-physics-updates]].

Note (errata): F25 Lecture4 p6 calls $A^*A$ "positive-definite"; it is only semidefinite (the same page uses rank r). F25 Lecture4 p7 writes Eckart-Young as "$\min_{\mathrm{rank}B\le r}$"; it should be $\le k$.

## Facets

- statement
- derivation
- recognition
- applications
- existence-via-AstarA
- reduced-vs-full-svd
- norm-equals-sigma1
- frobenius-sum-of-squares
- kappa-sigma-ratio
- rank-range-null-from-svd
- outer-product-expansion
- pseudoinverse-min-norm-least-squares
- eckart-young-2-norm-proof
- eckart-young-frobenius-weyl
- hermitian-dilation
- dont-form-AstarA
- truncated-svd-vs-tikhonov-filter
- randomized-range-finder
- stable-rank
- real-svd-of-real-matrix
- full-rank-dense

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
