---
id: fe-construction-assembly
title: Building finite element spaces and assembling the system
areas: [C6.4]
prereqs: [galerkin-cea-quasioptimality, sobolev-weak-derivatives]
confusable: []
shares_idea: [discrete-laplacian-spectrum, finite-difference-operators, sparse-direct-fill-in, gaussian-quadrature-orthogonal-polynomials]
sources: [sources/C6.4/farrell-notes.pdf#p12, sources/C6.4/farrell-notes.pdf#p13, sources/C6.4/farrell-notes.pdf#p61, sources/C6.4/farrell-notes.pdf#p62, sources/C6.4/farrell-notes.pdf#p63, sources/C6.4/farrell-notes.pdf#p64, sources/C6.4/farrell-notes.pdf#p65, sources/C6.4/farrell-notes.pdf#p66, sources/C6.4/farrell-notes.pdf#p68, sources/C6.4/farrell-notes.pdf#p69, sources/C6.4/farrell-notes.pdf#p70, sources/C6.4/farrell-notes.pdf#p71, sources/C6.4/farrell-notes.pdf#p72, sources/C6.4/farrell-notes.pdf#p73, sources/C6.4/farrell-notes.pdf#p74, sources/C6.4/farrell-notes.pdf#p75, sources/C6.4/farrell-notes.pdf#p76, sources/C6.4/farrell-notes.pdf#p79, sources/C6.4/farrell-notes.pdf#p80, sources/C6.4/farrell-notes.pdf#p81, sources/C6.4/farrell-notes.pdf#p82, sources/C6.4/farrell-notes.pdf#p83, sources/C6.4/farrell-notes.pdf#p84, sources/C6.4/farrell-notes.pdf#p130, sources/18.303/Lecture34.pdf#p1, sources/18.303/Lecture35.pdf#p1]
---

## Statement

The move: **build $V_h$ cell by cell.** On each cell specify a Ciarlet triple $(K,\mathcal V,\mathcal L)$, prove unisolvence, take the nodal basis dual to the degrees of freedom, and glue cells through a local-to-global map: shared dofs give continuity, hence conformity. **Assemble in one loop over cells**: compute a small local tensor on each cell by pulling back to a reference cell ($J_K^{-T}\nabla$, $|\det J_K|$, quadrature) and scatter-add it into the global matrix.

- **Def 8.1.1 (finite element).** $(K,\mathcal V,\mathcal L)$: $K\subset\mathbb R^n$ a bounded closed cell, $\mathcal V$ a $d$-dimensional function space on $K$, $\mathcal L=\{\ell_1,\dots,\ell_d\}$ a basis of $\mathcal V^*$ (the dofs).
- **Lemma 8.1.4 (unisolvence).** For $\dim\mathcal V=d=|\mathcal L|$: $\mathcal L$ is a basis of $\mathcal V^*$ $\iff$ ($\ell_i(v)=0\ \forall i\Rightarrow v\equiv0$).
- **Nodal basis** (Def 8.1.7): $\ell_i(\phi_j)=\delta_{ij}$; local interpolant $I_Ku=\sum_i\ell_i(u)\phi_i$ (8.2.2), defined by $\ell_i(I_Ku)=\ell_i(u)$ (8.2.1).
- **Local-to-global map** (8.3.2-8.3.3): $\iota_K:\{1,\dots,d(K)\}\to\{1,\dots,N\}$, $\ell_{\iota_K(i)}(v)=\ell_i^K(v|_K)$. Matching dofs on a shared facet mapped to the same global dof give $C^0$ continuity, so $V_h\subset H^1$ (conforming, Def 8.3.2).
- **Algorithm 9.1.2 (assembly):** for each $K$: fetch $\iota_K$, compute $(A_K)_{ji}=a(\phi_i^K,\phi_j^K)$ on $K$, add $A_{\iota_K,\iota_K}\mathrel{+}=A_K$.

$$\boxed{A_{\iota_K,\iota_K}\mathrel{+}=A_K,\qquad \int_K\nabla_x\phi_i\cdot\nabla_x\phi_j\,dx=\int_{\hat K}(J_K^{-T}\nabla_{\hat x}\hat\phi_i)\cdot(J_K^{-T}\nabla_{\hat x}\hat\phi_j)\,|J_K|\,d\hat x\ (9.2.13)}$$

Read it as: all the geometry lives in one affine map per cell; everything else (basis functions, their gradients at quadrature points, quadrature weights) is tabulated once on the reference cell.

## Why it works

**Lemma 8.1.4 proof.** Pick a basis $\{\phi_j\}$ of $\mathcal V$. (a) says every $\ell\in\mathcal V^*$ is $\sum\alpha_j\ell_j$, i.e. $B\alpha=y$ is always solvable with $B_{ij}=\ell_j(\phi_i)$ (8.1.7-8.1.8): $B$ invertible. (b) says $\sum_j\beta_j\ell_i(\phi_j)=0\ \forall i\Rightarrow\beta=0$, i.e. $C=B^\top$ ($C_{ij}=\ell_i(\phi_j)$) has trivial kernel. A square matrix is invertible iff its transpose is. So one only has to check: "all dofs zero ⇒ function zero".

**Why dofs determine values everywhere** (8.1.4-8.1.5): point evaluation $\ell_x$ is a linear functional on $\mathcal V$, so it is a combination of the $\ell_i$; knowing $\ell_i(v)$ fixes $v(x)$ for every $x\in K$.

**Pullback** (§9.2). With $K=F_K(\hat K)$ and $\phi^K_i=\hat\phi_i\circ F_K^{-1}$, the nodal property transfers: $\ell^K_j(\phi^K_i)=\hat\ell_j(\hat\phi_i)=\delta_{ij}$ (9.2.5) for affine-equivalent elements. Change of variables gives $\int_K\phi_i\phi_j=\int_{\hat K}\hat\phi_i\hat\phi_j|J_K|$ (9.2.7) (mass matrix); the chain rule $\partial\phi/\partial x_k=\sum_l\frac{\partial\hat x_l}{\partial x_k}\frac{\partial\phi}{\partial\hat x_l}$ (9.2.11) gives $\nabla_x=J_K^{-T}\nabla_{\hat x}$ (9.2.12) and the stiffness formula (9.2.13). For simplices with a linear coordinate field, $F_K(\hat x)=J_K\hat x+b_K$ (9.4.2) and $J_K$ is constant.

**Why the cell loop beats the naive loop** (§9.1): Alg 9.1.1 computes all $N^2$ pairs (most zero by local support) and revisits each cell many times; Alg 9.1.2 visits each cell once and touches only nonzero entries.

## Variants and scaling up

- **Lagrange $CG_q$** (Def 8.1.10): simplex, $\mathcal V=P_q(K)$, point evaluations; vector version $CG^k_q$ (Def 9.3.1), scalar dofs for each component.
- **Barycentric coordinates** (§10.1): $p=\lambda_1r_1+\lambda_2r_2+\lambda_3r_3$; $\lambda_i$ is the linear function that is 1 at $r_i$ and 0 on the opposite edge. A polynomial vanishing on the edge $\lambda_i=0$ has $\lambda_i$ as a factor; vanishing with its normal derivative gives $\lambda_i^2$.
- **Hermite cubic** (§10.2): $P_3$ with vertex values, vertex gradients and the barycentre value. Unisolvent (Lemma 10.2.1: zero dofs ⇒ zero on each edge ⇒ $u=c\lambda_1\lambda_2\lambda_3$ ⇒ $c=0$), but **not $C^1$** in 2D: $\nabla u\cdot n$ is quadratic on an edge and only its two endpoint values are dofs; counterexample $p=\lambda_1\lambda_2\lambda_3$ on $K_1$, $0$ on $K_2$ (10.2.12). In 1D the Hermite element is $C^1$.
- **Argyris** (vocab): $P_5$, 21 dofs (values, first and second derivatives at vertices, normal derivatives at edge midpoints), the minimal $C^1$ element; unisolvent because a $P_5$ divisible by $\lambda_1^2\lambda_2^2\lambda_3^2$ (degree 6) is zero (Lemma 10.2.2).
- **Isoparametric / curved cells** (§9.4): the coordinate field is itself an FE function, $x=\sum x_i\hat\psi_i(\hat x)$ (9.4.1); higher-order coordinates bend the mesh. First-order quadrilaterals already have a non-constant Jacobian ($\hat x_1\hat x_2$ term).
- **Quadrature** (Def 9.2.1): degree $m$ if exact for polynomials of degree $\le m$; Gauss with $q$ points in 1D has degree $2q-1$ ([[gaussian-quadrature-orthogonal-polynomials]]). Non-polynomial data cannot be integrated exactly, which perturbs the discrete system (fn 7).
- **Discontinuous spaces**: mapping matching dofs to different global dofs gives $V_h\subset L^2$ only (Fig. 8.4); a natural conforming choice for $L^2$ unknowns such as Stokes pressure (p68, fn 6).
- **Semidiscrete heat equation** (App. A.1): $M\dot c+Ac=g$ with $M_{ji}=(\phi_i,\phi_j)_{L^2}$ (A.1.5-A.1.8): assembly is the same, a mass matrix appears.
- **Solving the assembled system** (§9.5): sparse LU is feasible up to "a few million" dofs in 2D (perhaps a million in 3D, fn 13); beyond that only matrix-action methods, which need a Riesz-map preconditioner ([[riesz-map-dual-space]], [[sparse-direct-fill-in]]).

## Recognition

- "Is this triple a finite element?": count $\dim\mathcal V$ vs $|\mathcal L|$, then show zero dofs ⇒ zero function, usually by restricting to edges and factoring barycentric coordinates.
- "Is the global space $H^1$ / $H^2$ conforming?": do the dofs on a facet determine the trace (and the normal derivative) on that facet?
- Implementing an FE code or reading one: local tensor, $J^{-T}$, $|\det J|$, quadrature, scatter-add.
- The stiffness matrix on a uniform 1D mesh: it is $h$ times the FD Laplacian.

## Applications

- **Mesh, P1 space, nodal basis** (Def 1.4.1-1.4.2) (sources/C6.4/farrell-notes.pdf#p12, sources/C6.4/farrell-notes.pdf#p13).
- **Ciarlet triple, unisolvence lemma, nodal bases** $1-x,\,x$ on $[0,1]$ (8.1.13) and $1-x_1-x_2,\,x_1,\,x_2$ on the reference triangle (8.1.14) (sources/C6.4/farrell-notes.pdf#p61, sources/C6.4/farrell-notes.pdf#p62, sources/C6.4/farrell-notes.pdf#p63, sources/C6.4/farrell-notes.pdf#p64).
- **Local interpolant, mesh, local-to-global map, conformity** (sources/C6.4/farrell-notes.pdf#p65, sources/C6.4/farrell-notes.pdf#p66, sources/C6.4/farrell-notes.pdf#p68).
- **Assembly algorithms, reference element, quadrature, vector elements, element map** (sources/C6.4/farrell-notes.pdf#p69, sources/C6.4/farrell-notes.pdf#p70, sources/C6.4/farrell-notes.pdf#p71, sources/C6.4/farrell-notes.pdf#p72, sources/C6.4/farrell-notes.pdf#p73, sources/C6.4/farrell-notes.pdf#p74, sources/C6.4/farrell-notes.pdf#p75, sources/C6.4/farrell-notes.pdf#p76).
- **Barycentric coordinates, Hermite not $C^1$, Argyris** (sources/C6.4/farrell-notes.pdf#p79, sources/C6.4/farrell-notes.pdf#p80, sources/C6.4/farrell-notes.pdf#p81, sources/C6.4/farrell-notes.pdf#p82, sources/C6.4/farrell-notes.pdf#p83, sources/C6.4/farrell-notes.pdf#p84).
- **Stiffness and mass matrices in eigenproblems** (A.2.7-A.2.8) (sources/C6.4/farrell-notes.pdf#p130).
- **18.303**: meshes, nodes, tent functions with $u_n$ = nodal values (sources/18.303/Lecture34.pdf#p1); tent-basis Galerkin for $d^2/dx^2$ reproduces the centre-difference matrix on a uniform grid; on nonuniform grids it is still second order pointwise if the resolution varies "continuously" but first order at resolution jumps, while the $L^2$ error stays second order; hence smoothly graded meshes; FE vs FD trade-offs and FEniCS / deal.II / libMesh (sources/18.303/Lecture35.pdf#p1).
- **Worked example** (taught directly): 1D P1 on a uniform mesh. On a cell of length $h$ the local stiffness is $\frac1h\begin{pmatrix}1&-1\\-1&1\end{pmatrix}$ and the local mass is $\frac h6\begin{pmatrix}2&1\\1&2\end{pmatrix}$. Scatter-adding gives $A=\frac1h\mathrm{tridiag}(-1,2,-1)$ and $M=\frac h6\mathrm{tridiag}(1,4,1)$ at interior nodes, so $A$ is $h$ times the FD matrix for $-d^2/dx^2$ ([[finite-difference-operators]], [[discrete-laplacian-spectrum]]). In 2D, P1 on the reference triangle has constant gradients $(-1,-1),(1,0),(0,1)$ and area $\frac12$, so $\hat A_K=\frac12\begin{pmatrix}2&-1&-1\\-1&1&0\\-1&0&1\end{pmatrix}$.

## Facets

- statement
- derivation
- recognition
- applications
- ciarlet-triple
- unisolvence-lemma
- unisolvence-via-transpose
- nodal-dual-basis
- local-interpolant
- local-to-global-map
- conformity-by-shared-dofs
- assembly-scatter-add
- reference-element-pullback
- jacobian-gradient-transform
- affine-element-map
- quadrature-degree
- vector-elements
- barycentric-factorisation
- hermite-not-c1
- argyris-vocab
- isoparametric-coordinate-field
- p1-1d-stiffness-and-mass
- stiffness-is-h-times-fd

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
