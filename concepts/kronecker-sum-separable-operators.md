---
id: kronecker-sum-separable-operators
title: Multi-D grids by Kronecker products: assembly, vec trick, Kronecker-sum spectra, fast solvers
areas: [18.303]
prereqs: [finite-difference-operators]
confusable: []
shares_idea: [separation-of-variables, fft-dft, sparse-direct-fill-in, preconditioning, discrete-laplacian-spectrum]
sources: [sources/18.303/Lecture11.pdf#p1, sources/18.303/Lecture11.pdf#p2, sources/18.303/Lecture12.pdf#p1, sources/18.303/Lec11.pdf#p1, sources/18.303/Lec11.pdf#p2, sources/18.303/Lec11.pdf#p3, sources/18.303/Lec11.pdf#p4, sources/18.303/Lec11.pdf#p5, sources/18.303/github-fall14/lecture-10.ipynb#cell6-cell26, sources/18.303/pset4.pdf#p1, sources/18.303/pset4.pdf#p2, sources/18.303/github-fall14/pset4-f14.ipynb#cell17, sources/18.303/github-2023/lecture_notes/lecture_8.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_8.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_8.pdf#p5, sources/18.303/github-2023/lecture_notes/lecture_8.pdf#p6, sources/18.303/github-2023/lecture_notes/lecture_8.pdf#p7, sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p5, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p5, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p6, sources/18.303/github-2023/problem_sets/hw4.pdf#p1, https://math.mit.edu/classes/18.086/2006/am35.pdf]
---

## Statement

The move: **build and analyze multi-D grid operators from 1D ones.** Flatten the grid column-major, write the operator as a Kronecker sum of 1D matrices, turn matrix equations into vector equations with the vec identity, and diagonalize one dimension at a time (the discrete separation of variables, and the basis of fast Poisson solvers).

Engines (sources/18.303/Lecture11.pdf#p1, sources/18.303/Lec11.pdf#p1-p5):
- Column-major flattening: $u_{n_x,n_y}\mapsto u_n$, $n=n_x+N_x(n_y-1)$ (contiguous $x$-columns stacked).
- $A\otimes B$ = the block matrix $[a_{ij}B]$ ("multiply the entries of $A$ by the matrix $B$"). Then $\partial_x^2\approx I_y\otimes A_x$ (block diagonal: $A_x$ repeated $N_y$ times) and $\partial_y^2\approx A_y\otimes I_x$, so
$$\boxed{A_{2D}=I_y\otimes A_x+A_y\otimes I_x,\qquad A_{2D}(v_j\otimes u_i)=(\lambda_i+\mu_j)(v_j\otimes u_i)}$$
for $A_xu_i=\lambda_iu_i$, $A_yv_j=\mu_jv_j$: eigenvalues of a Kronecker **sum** add (of a Kronecker product they multiply).
- vec identity: $\mathrm{vec}(AXB)=(B^T\otimes A)\,\mathrm{vec}X$, so $D_xU+UD_y^T=F\iff(I\otimes D_x+D_y\otimes I)\,\mathrm{vec}\,U=\mathrm{vec}\,F$ (a Sylvester equation).

Read it as: on a tensor-product grid the 2D operator is "apply the 1D operator along every column, plus along every row". Everything about the 1D matrices (eigenvectors, fast transforms, factorizations) lifts to 2D for free, which is the matrix form of [[separation-of-variables]].

(The Kronecker-sum eigenpairs, the mixed-product rule and the fast-diagonalization solver are taught directly; SGJ's notebook confirms the eigenvalues numerically. Optional depth: Strang, *CSE* §3.5, https://math.mit.edu/classes/18.086/2006/am35.pdf, not locally verified.)

## Why it works

1. **Why $I_y\otimes A_x$ differentiates in $x$.** In column-major order, $\mathrm{vec}\,U$ is the $x$-columns $U_{:,1},U_{:,2},\dots$ stacked. $I_y\otimes A_x=\mathrm{diag}(A_x,\dots,A_x)$ applies $A_x$ to each column separately: $\partial_x^2$ on each line of constant $y$.
2. **Why $A_y\otimes I_x$ differentiates in $y$.** Block $(j,j')$ of $A_y\otimes I_x$ is $(A_y)_{jj'}I_x$, so output column $j$ is $\sum_{j'}(A_y)_{jj'}U_{:,j'}$: the 1D stencil applied across whole columns, i.e. along $y$ at every fixed $x$ (sources/18.303/Lecture11.pdf#p1).
3. **vec identity.** Column $j$ of $AXB$ is $AXB_{:,j}=\sum_kB_{kj}AX_{:,k}$, which is block row $j$ of $(B^T\otimes A)\mathrm{vec}X$. With it, $A_xU+UA_y^T=\mathrm{vec}^{-1}[(I\otimes A_x+A_y\otimes I)\mathrm{vec}U]$, so $A_{2D}\mathrm{vec}U$ is just $A_xU+UA_y^T$ (sources/18.303/github-2023/lecture_notes/lecture_8.pdf#p3-p7, written there as $\mathrm{vec}(BXA)=(A^T\otimes B)\mathrm{vec}X$).
4. **Mixed-product rule and eigenpairs.** $(A\otimes B)(C\otimes D)=AC\otimes BD$ (check block by block). Hence $(I\otimes A_x)(v\otimes u)=v\otimes A_xu=\lambda(v\otimes u)$ and $(A_y\otimes I)(v\otimes u)=\mu(v\otimes u)$; add. In grid form the eigenvector is $U=u\,v^T$, a product of 1D modes, i.e. a separable eigenfunction sampled on the grid.
5. **Fast diagonalization solver.** Let $A_x=S_x\Lambda_xS_x^{-1}$, $A_y=S_y\Lambda_yS_y^{-1}$. Then $A_xU+UA_y^T=F$ becomes, with $\tilde U=S_x^{-1}US_y^{-T}$ and $\tilde F=S_x^{-1}FS_y^{-T}$, $\Lambda_x\tilde U+\tilde U\Lambda_y=\tilde F$, i.e. $\tilde U_{ij}=\tilde F_{ij}/(\lambda_i+\mu_j)$. For the Dirichlet Laplacian $S$ is the sine transform, applied by FFT in $O(N\log N)$ per line, so the 2D solve costs $O(N^2\log N)$ on an $N\times N$ grid (Strang quotes $\approx2N^2\log_2N$).
6. **Cost of not doing this** (sources/18.303/Lecture11.pdf#p1-p2). Dense storage $8N^2$ bytes and $\sim N^3$ elimination for $N=N_xN_y$ unknowns: $N_x=N_y=100$ already means $\sim$1 GB and $\sim$20 minutes. The 5-point matrix has fewer than $5N$ nonzeros, so sparse storage and sparse solvers (`A\b`, `eigs`) change everything. Banded elimination on an $N_x\times N_x$ grid has bandwidth $N_x$ and fills the band: $\sim N_x^4$ work in 2D, $\sim N_x^7$ in 3D (taught directly; optional depth: Strang §3.5; [[sparse-direct-fill-in]]).

**Worked example** (computed here): $N_x=N_y=2$ with the unscaled $K=\begin{psmallmatrix}2&-1\\-1&2\end{psmallmatrix}$ (eigenvalues $1,3$). $I\otimes K+K\otimes I=\begin{psmallmatrix}4&-1&-1&0\\-1&4&0&-1\\-1&0&4&-1\\0&-1&-1&4\end{psmallmatrix}$, the 5-point stencil (4 on the diagonal, $-1$ for each neighbour). Its eigenvalues are the sums $1+1=2$, $1+3=4$ (twice), $3+3=6$; e.g. $(1,1,1,1)$ gives $4-1-1=2$. The double eigenvalue $4$ is the square's $(1,2)/(2,1)$ degeneracy.

## Variants and scaling up

- **3D and beyond**: $I_z\otimes I_y\otimes A_x+I_z\otimes A_y\otimes I_x+A_z\otimes I_y\otimes I_x$; eigenvalues are triple sums.
- **Variable and mixed terms** (2023): $D_2U+UD_2+D_1UD_1+M_xUM_{y^2}$ for $x^2y^2$-type coefficients; a general $v(x,y)u$ term is $\mathrm{diag}(\mathrm{vec}V)$, which is **not** a Kronecker sum, so the fast solver no longer applies directly (sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p1-p2, #p5). Then the fast Kronecker-sum solver becomes a **preconditioner** for the variable-coefficient problem (taught directly; [[preconditioning]]).
- **Nonzero BCs** fold into the right-hand side $\tilde F$ (2023 HW2 P2).
- **Staggered gradients in 2D**: $G=[I_y\otimes D_x;\ D_y\otimes I_x]$ with the $(N+1)\times N$ difference matrices, and $\nabla\cdot c\nabla\approx-G^TC_gG$ (pset 4 P2(b)).
- **Irregular domains**: build on the bounding box, then keep the rows/columns inside $\Omega$ (loses the Kronecker structure; [[finite-difference-operators]]).
- **Beyond PDEs** (taught directly): Kronecker-factored curvature approximations (K-FAC, Shampoo) invert $A\otimes B$ via $A^{-1}\otimes B^{-1}$ and apply it with the vec identity; same algebra, an optimization-stream transfer question.

## Recognition

- A 2D/3D grid operator to assemble or analyze, given the 1D one.
- A matrix equation $AX+XB=C$ (Sylvester/Lyapunov) or $AXB=C$: vectorize with the vec identity, or diagonalize $A$ and $B$ separately.
- "Eigenvalues of the 2D FD Laplacian on a box": add the 1D ones ([[discrete-laplacian-spectrum]]).
- Constant coefficients on a box and a need for speed: fast diagonalization (sine/cosine/Fourier transforms).
- A matrix of the form $A\otimes B$: inverse, eigenvalues, determinant all from the factors.

## Applications

- **5-point stencil**, column-major flattening, $\partial_x^2=I_y\otimes A_x$, $\partial_y^2=A_y\otimes I_x$ (sources/18.303/Lec11.pdf#p1-p5; sources/18.303/Lecture11.pdf#p1-p2).
- **Sparse assembly** `kron(speye(Ny),Ax)+kron(Ay,speye(Nx))`, spy pattern, `eigs` for a few smallest modes, `reshape(u,Nx,Ny)` to plot, check against the separable sines: OCW summary on $N_x=10$, $N_y=15$, $L_x=1$, $L_y=1.5$ (sources/18.303/Lecture12.pdf#p1); the notebook builds `Ax`$=D_x^TD_x$, spies `Laplacian(10,10,1,1)` and runs `eigs` on $N_x=50$, $N_y=100$, $L_x=1$, $L_y=2$ (sources/18.303/github-fall14/lecture-10.ipynb#cell6-cell18).
- **Cost**: dense $8N^2$ bytes and $\sim N^3$ elimination; $<5N$ nonzeros; "~minutes for $N=10^4$, ~years for $N=10^6$" (sources/18.303/Lecture11.pdf#p1-p2, sources/18.303/Lec11.pdf#p5); band fill-in $\sim N^4$ in 2D, $N^7$ in 3D (Strang §3.5; taught directly).
- **vec-identity solve** of $D_2U+UD_2=F$ (sources/18.303/github-2023/lecture_notes/lecture_8.pdf#p3-p7); [pset] **2023 HW2 P2(a-d)**: nonhomogeneous BCs folded into $\tilde F$, $A=I\otimes D_2+D_2\otimes I$; official solution (sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p5-p6).
- **Mixed and variable terms**; 2D Fourier spectral system with diagonal $D_2$ (sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p1-p2, #p5).
- **Fast Poisson** by diagonalizing each dimension: sine transform, divide by $\lambda_i+\mu_j$, inverse transform (taught directly; Strang §3.5; [[fft-dft]]).
- [pset] **pset 4 P2(b)**: the staggered 2D gradient stacks the $x$- and $y$-difference matrices (`[M1; M2]` in Julia, sources/18.303/pset4.pdf#p1-p2); the solution notebook builds exactly `G = [kron(speye(Ny),Dx); kron(Dy,speye(Nx))]`, i.e. $G=[I_y\otimes D_x;\ D_y\otimes I_x]$, with $c(r)=r^2+1$ on the two staggered grids, $A_0=-G^TC_gG$, then restricted to the disk by `A0[i,i]` (solved only in sources/18.303/github-fall14/pset4-f14.ipynb#cell17).
- [pset] **2023 HW4 P2(a)**: the 2D wave operator assembled the same way, then time-stepped by leapfrog (U10) (sources/18.303/github-2023/problem_sets/hw4.pdf#p1; no solutions posted).

Note (errata): sources/18.303/Lec11.pdf#p3 labels the third column $n_y+1$ (should be $n_y-1$). The 2023 notes write the identity with the letters swapped, $\mathrm{vec}(BXA)=(A^T\otimes B)\mathrm{vec}X$ (same identity).

## Facets

- statement
- derivation
- recognition
- applications
- column-major-flattening
- kronecker-product-definition
- why-I-kron-A-is-x-derivative
- mixed-product-rule
- vec-identity
- sylvester-form-DU-plus-UD
- kronecker-sum-assembly
- kronecker-sum-eigenpairs
- sums-vs-products-of-eigenvalues
- eigenvector-is-outer-product
- fast-diagonalization-solver
- fast-solver-as-preconditioner
- sparsity-and-cost
- band-fill-in-scaling
- eigs-for-few-modes
- reshape-for-plotting
- staggered-2d-gradient

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
