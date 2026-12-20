---
id: pde-operators-as-linear-algebra
title: Transposing differential operators: adjoints, self-adjointness and definiteness by integration by parts
areas: [18.303]
prereqs: []
confusable: [wave-equation-energy]
shares_idea: [finite-difference-operators, integration-by-parts-trick, reversibility-detailed-balance, spectral-contraction, dirichlet-form-poincare, weak-formulation-lax-milgram, adjoint-method, eigenfunction-expansion, min-max-rayleigh]
sources: [sources/18.303/Lec1.pdf#p2, sources/18.303/Lecture3.pdf#p1, sources/18.303/Lecture4.pdf#p1, sources/18.303/Lecture4.pdf#p2, sources/18.303/Lecture5.pdf#p1, sources/18.303/Lecture6.pdf#p1, sources/18.303/Lecture7.pdf#p1, sources/18.303/Lecture10.pdf#p1, sources/18.303/Lecture10.pdf#p2, sources/18.303/Lec6.pdf#p1, sources/18.303/Lec6.pdf#p2, sources/18.303/Lec6.pdf#p5, sources/18.303/Lec6.pdf#p6, sources/18.303/Lec7.pdf#p1, sources/18.303/Lec7.pdf#p2, sources/18.303/Lec7.pdf#p3, sources/18.303/Lec7.pdf#p4, sources/18.303/Lec7.pdf#p5, sources/18.303/Lec7.pdf#p6, sources/18.303/pset1.pdf#p2, sources/18.303/pset1sol.pdf#p1, sources/18.303/pset1sol.pdf#p2, sources/18.303/pset1sol.pdf#p4, sources/18.303/pset2.pdf#p1, sources/18.303/pset2.pdf#p2, sources/18.303/pset2.pdf#p3, sources/18.303/pset2sol.pdf#p1, sources/18.303/pset2sol.pdf#p3, sources/18.303/pset2sol.pdf#p4, sources/18.303/pset2sol.pdf#p5, sources/18.303/pset3.pdf#p1, sources/18.303/pset3sol.pdf#p1, sources/18.303/pset3sol.pdf#p2, sources/18.303/pset4.pdf#p1, sources/18.303/pset4sol.pdf#p1, sources/18.303/midterm.pdf#p1, sources/18.303/midtermsol.pdf#p1, sources/18.303/Lecture23.pdf#p1, sources/18.303/Lecture34.pdf#p1, sources/18.303/Lecture34.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_4.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_4.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_4.pdf#p5, sources/18.303/github-2023/lecture_notes/lecture_4.pdf#p6, sources/18.303/github-2023/lecture_notes/lecture_5.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_5.pdf#p8, sources/18.303/github-2023/lecture_notes/lecture_5.pdf#p9, sources/18.303/github-2023/lecture_notes/lecture_5.pdf#p10, sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p1, sources/6.7720/lec20.pdf#p2, sources/6.7720/lec20.pdf#p3, sources/C6.4/farrell-notes.pdf]
---

## Statement

The move: before solving a linear PDE, **transpose its operator**. Pick an inner product, integrate by parts (divergence theorem) until $\langle u,\hat Av\rangle=\langle\hat A^*u,v\rangle$, and read off three things: whether $\hat A=\hat A^*$ (self-adjoint: depends on the operator, the inner product **and** the boundary conditions), whether it is definite (look at the half-way "energy" $\langle u,\hat Au\rangle$), and what the boundary terms force on $\hat A^*$'s domain. Then import every 18.06 fact about Hermitian matrices: real eigenvalues, orthogonal eigenvectors, uniqueness, decay vs oscillation.

Notation (SGJ): $\langle u,v\rangle$ is conjugate-linear in the **first** slot, $\langle u,v\rangle=\overline{\langle v,u\rangle}$, $\|u\|^2=\langle u,u\rangle>0$ for $u\ne0$; the default for functions is $\int\bar uv$. The adjoint $\hat A^*$ is "whatever we have to do to move $\hat A$ to the other side": $\langle u,\hat Av\rangle=\langle\hat A^*u,v\rangle$ for all $u,v$ (sources/18.303/Lecture4.pdf#p1).

Core statement (Sturm-Liouville form, sources/18.303/Lecture7.pdf#p1, sources/18.303/Lec7.pdf#p1-p4). On a domain $\Omega$ with $u|_{\partial\Omega}=0$, $\hat A=w^{-1}[-\nabla\cdot(c\nabla)+p]$ with real $c,p$ and $w>0$ is self-adjoint under $\langle u,v\rangle=\int_\Omega w\,\bar uv$, and
$$\boxed{\langle u,\hat Au\rangle=\int_\Omega c|\nabla u|^2+p|u|^2\ >0\quad(c>0,\ p\ge0,\ u\ne0)}$$
so $\hat A$ is positive-definite ("elliptic"). Discrete twin: $\frac{d^2}{dx^2}\approx-D^TD$ with $D$ the $(M+1)\times M$ forward-difference matrix, so $u^T(-D^TD)u=-\|Du\|^2<0$ for $u\ne0$ (sources/18.303/Lecture3.pdf#p1, sources/18.303/Lecture4.pdf#p1).

Read it as: integration by parts is transposition. Moving one derivative across turns $\langle u,\hat Au\rangle$ into a sum of squares (an energy), and the boundary conditions decide whether the boundary terms vanish. The **energy inner product** $\langle u,v\rangle_A=\langle u,\hat Av\rangle$ (with half the derivatives moved onto $u$) is a genuine inner product exactly when $\hat A$ is self-adjoint and positive-definite, and its norm $\|u\|_A$ is the "energy norm" used by Galerkin/FEM (sources/18.303/Lecture34.pdf#p1-p2).

## Why it works

1. **Transpose by integration by parts (1D, $\hat A=d^2/dx^2$ on $[0,L]$, $u(0)=u(L)=0$).** $\langle u,v''\rangle=\int_0^L\bar uv''=[\bar uv']_0^L-\int_0^L\bar u'v'=[\bar uv'-\bar u'v]_0^L+\int_0^L\bar u''v$. Both boundary brackets vanish because $u$ and $v$ vanish at $0,L$, so $\langle u,\hat Av\rangle=\langle\hat Au,v\rangle$: self-adjoint (sources/18.303/Lecture4.pdf#p1-p2).
2. **Stop half-way for definiteness.** After one integration, $\langle u,u''\rangle=-\int|u'|^2\le0$; equality forces $u'=0$, so $u$ is constant, so $u=0$ by the BCs. Hence $d^2/dx^2$ is negative-definite (sources/18.303/Lecture4.pdf#p2, sources/18.303/Lecture5.pdf#p1).
3. **General $d$-dimensional case.** With $\hat A=w^{-1}[-\nabla\cdot(c\nabla)+p]$ and weight $w$, the $w$ cancels: $\langle u,\hat Av\rangle=\int\bar u[-\nabla\cdot(c\nabla v)+pv]$. The product rule $\nabla\cdot(\bar uc\nabla v)=c\nabla\bar u\cdot\nabla v+\bar u\nabla\cdot(c\nabla v)$ and the divergence theorem give $\langle u,\hat Av\rangle=\int_\Omega(c\nabla\bar u\cdot\nabla v+p\bar uv)-\oint_{\partial\Omega}\bar uc\nabla v\cdot d\mathbf A$. The surface term dies for $u|_{\partial\Omega}=0$. The volume term is symmetric under swapping $u,v$ (with conjugation, $c,p$ real), so $\langle u,\hat Av\rangle=\langle\hat Au,v\rangle$. Put $v=u$: the boxed energy identity. If $c>0,p\ge0$ and the energy is $0$, then $\nabla u=0$, $u$ constant, $u=0$ (sources/18.303/Lec7.pdf#p2, #p4).
4. **Import the matrix proofs verbatim** (sources/18.303/Lecture4.pdf#p2). Real eigenvalues: $\lambda\langle u,u\rangle=\langle u,\hat Au\rangle=\langle\hat Au,u\rangle=\bar\lambda\langle u,u\rangle$. Orthogonality: $\lambda_m\langle u_n,u_m\rangle=\langle u_n,\hat Au_m\rangle=\langle\hat Au_n,u_m\rangle=\lambda_n\langle u_n,u_m\rangle$, so $\langle u_n,u_m\rangle=0$ when $\lambda_n\ne\lambda_m$. Sign: $\langle u,\hat Au\rangle=\lambda\|u\|^2$, so definiteness fixes the sign of every $\lambda$. Uniqueness: $N(\hat A)=\{0\}$. What does **not** carry over is diagonalizability (the matrix proof inducts on dimension); 18.303 assumes completeness (the "spectral theorem") and studies its consequences (sources/18.303/Lecture5.pdf#p1).
5. **Discrete version is the same computation.** Writing the second difference as "difference of differences": $Du$ has entries $(u_{m+1}-u_m)/\Delta x$ at the half-points $m+\frac12$ (with $u_0=u_{M+1}=0$), and the second differencing step is $-D^T$, so $A=-D^TD$. Transposing $D$ is summation by parts. $u^TAu=-\|Du\|^2\le0$, and equality forces $Du=0$; $D$ has full column rank ($Du=0$ forces $u_1=u_0=0$, then $u_2=u_1=0$, and so on: the first $M$ rows of $D$ form a triangular matrix with nonzero diagonal), so $u=0$ and $A$ is negative-definite (sources/18.303/Lecture4.pdf#p1; $D$ drawn in sources/18.303/Lec6.pdf#p2).
6. **Solvability and conservation from $N(\hat A^*)$** (taught directly for the general form; the sources show the periodic case and the conservation law). If $\hat Au=f$ and $\hat A^*v=0$, then $\langle v,f\rangle=\langle v,\hat Au\rangle=\langle\hat A^*v,u\rangle=0$: $f\perp N(\hat A^*)$ is necessary (sufficient in finite dimensions; for operators this is the Fredholm alternative, optional depth: Courant-Hilbert vol. 1). For $\partial_tu=\hat Au$: $\partial_t\langle v,u\rangle=\langle\hat A^*v,u\rangle=0$, so every $v\in N(\hat A^*)$ gives a conserved quantity (sources/18.303/Lecture10.pdf#p1-p2).

## Variants and scaling up

- **Weighted inner products** make non-symmetric-looking operators self-adjoint: $c(x)\frac{d^2}{dx^2}$ under $\int\bar uv/c$, since $\langle u,cv''\rangle_{1/c}=\int\bar uv''=\int\bar u''v=\langle cu'',v\rangle_{1/c}$ (sources/18.303/Lecture5.pdf#p1). The weight usually "falls out of" $\hat A$. Matrix version: $B^{-1}A$ ($A=A^*$, $B$ Hermitian positive-definite) is self-adjoint under $(x,y)_B=x^*By$ (pset 2 P1). Same move as detailed balance: $DP=P^TD$ says $P$ is self-adjoint in $L^2(\pi)$ ([[reversibility-detailed-balance]], [[spectral-contraction]]).
- **Boundary conditions set the adjoint.** Dirichlet or Neumann kill each boundary term separately; periodic BCs make the two ends **cancel** (still self-adjoint, now semidefinite since constants are allowed); a BC on one end of a first-order operator puts the adjoint BC on the other end (2023 HW1 P1). Mirror symmetry is a Neumann condition on the mirror plane, antisymmetry a Dirichlet one (sources/18.303/Lecture10.pdf#p1-p2).
- **Symmetric vs self-adjoint.** Strictly, "self-adjoint" also needs $\hat A$ and $\hat A^*$ to have the same domain (and $\hat A$ densely defined); 18.303 mentions this and works with "symmetric" in practice. The domain is the Sobolev space where $\langle u,\hat Au\rangle$ is finite (sources/18.303/Lecture4.pdf#p1-p2).
- **Classification by definiteness, not conic sections**: $\hat Au=f$ elliptic (definite), $\hat Au=\partial_tu$ parabolic ($\hat A$ negative (semi)definite: decay), $\hat Au=\partial_t^2u$ hyperbolic ($\hat A$ negative (semi)definite: oscillation) (sources/18.303/Lecture7.pdf#p1).
- **Anti-Hermitian** $\hat A^*=-\hat A$: imaginary eigenvalues, $\|w\|$ conserved; the first-order wave system is the example ([[wave-equation-energy]], sources/18.303/Lecture23.pdf#p1). Skew-adjoint $d/dx$ with periodic BCs vs self-adjoint $d^2/dx^2$ (sources/18.303/github-2023/lecture_notes/lecture_5.pdf#p4, #p8-p10).
- **Non-normal operators**: $L^\dagger L\ne LL^\dagger$ (2023 HW1 P1); the eigenvector-based picture can then mislead (see [[eigenvalue-perturbation-nonnormality]] for the matrix side).
- **Inhomogeneous BCs** do not form a vector space: lift $u=v+g$ with $g$ matching the boundary data; $v$ has zero BCs and the forcing picks up $\hat Ag$ (and $\partial_t^2g$) terms. Discretely, known boundary values move to the right-hand side of the first and last rows (sources/18.303/Lecture10.pdf#p1).
- **Galerkin preserves structure**: self-adjoint $\hat A$ gives Hermitian $A_{mn}=\langle b_m,b_n\rangle_A$, definite gives definite (sources/18.303/Lecture34.pdf#p2). This is where [[weak-formulation-lax-milgram]] starts: the half-way energy is the bilinear form $a(u,v)$.

## Recognition

- "Without solving, show the solution is unique / decays / oscillates / the eigenfunctions are orthogonal": transpose the operator, then check definiteness.
- A variable coefficient sits outside the derivative ($c\,u''$, $\frac{d^2}{dx^2}(cu)$): look for a weight that makes it self-adjoint.
- A difference matrix that "should" be symmetric: write it as $-D^TCD$.
- Conservation law or solvability condition wanted: compute $N(\hat A^*)$.
- Boundary data nonzero: lift first, then use the linear-algebra picture.
- Markov chain, graph Laplacian, FEM stiffness, Hessian of a quadratic energy: the same "self-adjoint in the right inner product + definite" check.

## Applications

- **$d^2/dx^2$ with Dirichlet BCs**: Hermitian and negative-definite; the 18.06 proofs carry over (sources/18.303/Lecture4.pdf#p1-p2, sources/18.303/Lecture5.pdf#p1); the 18.06-vs-18.303 dictionary (sources/18.303/Lec1.pdf#p2).
- **$-D^TD$ factorization**: discrete Laplacian negative-definite, $D$ full column rank (triangular after dropping its last row) (sources/18.303/Lecture3.pdf#p1, sources/18.303/Lecture4.pdf#p1).
- **Masses and springs to the wave equation**: $\ddot u=-(k/m)\Delta x^2D^TDu$; with $m=\rho\Delta x$, $k=c/\Delta x$ the limit is $u_{tt}=(c/\rho)u_{xx}$. Unequal masses and springs: $A=-\Delta x^2M^{-1}D^TKD$, self-adjoint under $u^TMv$, with limit $\frac1\rho\partial_x(c\partial_x)$, self-adjoint under $\int\rho\bar uv$ (sources/18.303/Lec6.pdf#p1-p2, #p5-p6; sources/18.303/Lecture6.pdf#p1).
- **Sturm-Liouville in 1D and $d$ dims**; elliptic/parabolic/hyperbolic by definiteness (sources/18.303/Lec7.pdf#p1-p6, sources/18.303/Lecture7.pdf#p1).
- **Weighted inner products**: $c\,d^2/dx^2$ under $\int\bar uv/c$ (sources/18.303/Lecture5.pdf#p1); [exam] **midterm P1**: $\frac{d^2}{dx^2}(cu)$ is self-adjoint under $(u,v)_c=\int c\bar uv$, since $(u,\hat Av)_c=(cu,(cv)'')=((cu)'',cv)=(\hat Au,v)_c$; official solution exists (sources/18.303/midterm.pdf#p1, sources/18.303/midtermsol.pdf#p1).
- [pset] **pset 2 P1(a-c)**: $(x,y)=x^*By$ is an inner product for $B$ Hermitian positive-definite; the adjoint of $M$ is $M^\dagger=B^{-1}M^*B$, so $B^{-1}A$ ($A=A^*$) is self-adjoint under it; official solution (sources/18.303/pset2.pdf#p1, sources/18.303/pset2sol.pdf#p1).
- [pset] **pset 1 P1(a,b)**: $\sqrt B$; $B^{-1}A$ is similar to $B^{-1/2}AB^{-1/2}$ (real eigenvalues); eigenvectors not orthogonal but $X^TBX$ diagonal; official solution (sources/18.303/pset1sol.pdf#p1-p2).
- [pset] **pset 2 P3**: heat conduction through $N$ pieces gives the insulated (Neumann) matrix $-(\kappa/c\rho)DD^T$, semidefinite; variable $\kappa(x)\to\frac1{c\rho}\partial_x\kappa\partial_x$; 2D plate $\to\nabla\cdot\kappa\nabla$; official solution (sources/18.303/pset2.pdf#p2-p3, sources/18.303/pset2sol.pdf#p3-p5).
- **Neumann from the flux** $-c\nabla u$, conserved total mass from $1\in N(\hat A^*)$; periodic BCs self-adjoint because the two boundary terms cancel (sources/18.303/Lecture10.pdf#p1-p2).
- [pset] **pset 1 P2(b,c)**: $\{v:v(0)=v(L)+1\}$ is not a vector space; shift $u=v+q$ with $q(L)-q(0)=1$, simplest $q=x/L$, giving $u''=g+q''$ with periodic $u$; official solution (sources/18.303/pset1.pdf#p2, sources/18.303/pset1sol.pdf#p4). 2023: replacing the zero row of the $d/dx$ matrix on polynomials by a boundary row makes it invertible, inverse $=\int_{-1}^x$ (sources/18.303/github-2023/lecture_notes/lecture_4.pdf#p3-p6).
- [pset] **pset 4 P1(a)**: $-c(x)\nabla^2$ in 2D with Dirichlet BCs is self-adjoint under $\int\bar uv/c$, so its eigenfunctions are orthogonal in that weight (not normalized); official solution (sources/18.303/pset4.pdf#p1, sources/18.303/pset4sol.pdf#p1).
- [pset] **pset 3 P1**: curl: $\langle u,\nabla\times v\rangle=\langle\nabla\times u,v\rangle+\oint(\bar u\times v)\cdot d\mathbf S$; self-adjoint if $u\times n|_{\partial\Omega}=0$; $\nabla\times\nabla\times$ positive semidefinite with nullspace the gradients, so a metal microwave cavity oscillates; official solution (sources/18.303/pset3.pdf#p1, sources/18.303/pset3sol.pdf#p1-p2).
- [pset] **2023 HW1 P1(a,b)**: $L=d/dx+x$ on $[-1,1]$ with $u(-1)=0$: nullspace $e^{-x^2/2}$ before the BC; $L^\dagger=-d/dx+x$ with $v(1)=0$ (the adjoint BC sits at the other end); $L^\dagger L=-\partial_x^2+x^2-1\ne LL^\dagger=-\partial_x^2+x^2+1$; official solution (sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p1).
- **Energy inner product and Galerkin**: $\langle u,v\rangle_A$ and $\|u\|_A$; Galerkin preserves Hermitian and definite (sources/18.303/Lecture34.pdf#p1-p2). C6.4: symmetric coercive bilinear form gives an SPD stiffness matrix and the energy inner product $a(\cdot,\cdot)$ (C6.4 notes Lemmas 7.1.2-7.1.3, Thm 4.1.1, sources/C6.4/farrell-notes.pdf; contributed by U13).
- **Markov chains (6.7720)**: $I-P$ is self-adjoint and positive semidefinite in $\langle\cdot,\cdot\rangle_\mu$ for reversible $P$, and the Dirichlet form is $\langle f,(I-P)f\rangle_\mu$, "the Laplacian" (sources/6.7720/lec20.pdf#p2-p3; [[dirichlet-form-poincare]]).
- **Adjoint method**: the adjoint operator and adjoint BCs come from this integration by parts ([[adjoint-method]]); 2023 HW1 P1 is the cleanest example.

Note (errata): sources/18.303/Lecture5.pdf#p1 calls $\frac d{dx}[c(x)\frac d{dx}]$ "real-symmetric positive definite if c(x)>0" (it is negative-definite; $-\frac d{dx}c\frac d{dx}$ is the positive one, sources/18.303/Lec7.pdf#p2). The definiteness conditions differ between sources: the handwritten notes (sources/18.303/Lec7.pdf#p2, #p4) use $c>0,p\ge0$, the summary sources/18.303/Lecture7.pdf#p1 says $c\ge0,p>0$ (both suffice; this file uses the notes' version). sources/18.303/Lecture6.pdf#p1 writes $A=(k/m)(-D^TD^T)\Delta x^2$ (should be $-D^TD$, as in sources/18.303/Lec6.pdf#p2). The 2014 pset 2 labels its first problem "Problem 2", and its statement and solution 2(c) say "matrix A from part (d)" for part (b). The pset 1 solution P2(c) says "$q(L)-q(0)=-1$" and "$[v(L)-v(0)]=1$" (both signs flipped; its example $q=x/L$ is right). The pset 2 solution P3(f) writes the $y$-difference as $T_{m,n+1}-2T_{m,n}+T_{m,n+1}$ (the second should be $T_{m,n-1}$).

## Facets

- statement
- derivation
- recognition
- applications
- inner-product-axioms
- hilbert-space-finite-norm
- adjoint-by-integration-by-parts
- boundary-terms-set-the-adjoint
- adjoint-boundary-conditions
- symmetric-vs-self-adjoint-domain
- energy-identity
- energy-inner-product-norm
- real-eigenvalues-orthogonal-eigenfunctions-proof
- minus-DtD-factorization
- summation-by-parts
- weighted-inner-product
- generalized-hermitian-B-inverse-A
- sturm-liouville-form
- elliptic-parabolic-hyperbolic-by-definiteness
- continuum-limit-scaling
- conservation-from-left-nullspace
- periodic-boundary-cancellation
- lifting-inhomogeneous-bcs
- solvability-f-perp-null-adjoint
- anti-hermitian-conservation
- non-normal-operators
- galerkin-preserves-self-adjointness

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
