---
id: sparse-direct-fill-in
title: Sparse direct solvers: elimination on the matrix graph, and ordering to limit fill-in
areas: [18.335]
prereqs: [lu-cholesky-pivoting, elimination-graph-chordality, kronecker-sum-separable-operators]
confusable: [elimination-graph-chordality]
shares_idea: [elimination-graph-chordality, gaussian-elimination-schur, variable-elimination, chordalization, junction-tree-construction, lu-cholesky-pivoting, discrete-laplacian-spectrum, undirected-graph-separation]
sources: [sources/18.335/course-pages.txt#lec14, sources/18.335/course-pages.txt#lec23, sources/18.335/course-pages.txt#lec24, sources/18.335/lec24.pdf#p1, sources/18.335/lec24.pdf#p2, sources/18.335/exam10.pdf#p1, sources/18.335/exam10sol.pdf#p2, sources/18.335/github-spring19/notes/Nested-Dissection.ipynb#cell16, sources/18.335/github-spring19/notes/Nested-Dissection.ipynb#cell22, sources/18.335/github-spring19/notes/Nested-Dissection.ipynb#cell32, sources/18.335/github-spring19/notes/solver-options.pdf#p1]
---

## Statement

The move: factor a sparse $A$ (Cholesky if SPD, otherwise LU) storing and touching only nonzeros. The cost is decided not by the number of nonzeros of $A$ but by the **fill-in**, the new nonzeros created in the factor, and fill depends only on the *sparsity graph* $G(A)$ and the *elimination order* (for SPD matrices, ignoring accidental cancellation). Symmetric elimination in the order $1,\dots,N$ (lec24.pdf#p1, slide 6):
$$\text{for } j=1,\dots,N:\ \text{add edges between all higher-numbered neighbours of } j\quad(G(A)\to G^+(A)).$$
$G^+(A)$ is the graph of $L+L^T$; the order is a free choice (a symmetric permutation $PAP^T$, still SPD), so **choose it to keep $G^+$ sparse**: nested dissection (find a separator $S$, number it *last*, recurse), minimum degree, or bandwidth-reducing orderings.

For the 2D model problem (Poisson on an $n\times n$ grid, $N=n^2$ unknowns), fill-in is $O(N^{3/2})$ in the natural ordering, $\Theta(N\log N)$ at best for **any** ordering, and $O(N\log N)$ for nested dissection (lec24.pdf#p2, slide 7). On any well-shaped finite-element mesh with $N$ nodes (slide 12):
$$\boxed{\begin{array}{lccc}&\text{1D}&\text{2D}&\text{3D}\\\text{space (fill)}&O(N)&O(N\log N)&O(N^{4/3})\\\text{time (flops)}&O(N)&O(N^{3/2})&O(N^2)\end{array}}$$

Read it as: sparse direct solvers are excellent for 1D and 2D problems and degrade in 3D, where separators are whole 2D surfaces; the structure that makes elimination cheap is the graph's separators, the same quantity that is the treewidth in graphical models.

## Why it works

**1. One elimination step is a Schur complement** ([[gaussian-elimination-schur]]). Eliminating variable $j$ replaces the remaining block by $A_{22}-a_{j2}^{T}a_{j2}/a_{jj}$ (SPD case), whose $(i,k)$ entry changes exactly when $a_{ij}\ne0$ and $a_{jk}\ne0$: i.e. when $i,k$ are both neighbours of $j$. So the new graph is the old graph minus $j$, with its remaining neighbours turned into a clique. That is the rule above, and it is the same operation as eliminating a variable in a graphical model ([[variable-elimination]]): $G^+(A)$ is a **chordal completion** of $G(A)$ ([[elimination-graph-chordality]]), and the order matters because the cliques you create are the fill.

**2. Worked example: ordering decides everything.** A star graph with centre $c$ and three leaves (an "arrowhead" matrix). Eliminate $c$ first: its three neighbours become a triangle, 3 fill edges, and the remaining $3\times3$ block is dense. Eliminate $c$ last: each leaf has only $c$ as a (higher-numbered) neighbour, no new edges, no fill. In general, a vertex of degree $d$ eliminated first costs $\binom d2$ potential fill; this is the idea behind minimum degree. Likewise a tridiagonal matrix (path graph) has no fill in natural order (bidiagonal factor, $\Theta(m)$ work), but the same path eliminated middle-first would fill.

**3. Natural ordering on the grid** (course-pages.txt#lec24). Numbering the grid row by row gives a banded matrix of half-bandwidth $n$; fill stays in the band, so each of the $N$ columns of the factor has $\le n=\sqrt N$ entries, $\Theta(N^{3/2})$ fill, and the work is $N\cdot n^2=N^2$ flops. A random ordering gives about $\Theta(N^2)$ fill (about 10% of the entries nonzero in the demo of lecture 24; the demo is in the lecture summary, not in the notebook's markdown).

**4. Nested dissection, derived.** A *separator* $S$ removes vertices so the graph falls into components (lec24.pdf#p2, slide 8). Number the components first (recursively) and $S$ last ($N-|S|+1,\dots,N$). The matrix is block-arrowhead: the blocks coupling different components are zero, and **zero blocks between components stay zero under elimination** since no elimination step ever adds an edge between two components (a neighbour set only contains a component's own vertices and $S$). Fill is confined to each component and to the final dense block on $S$. For the 2D grid, take $S$ a middle line of $\sqrt N$ vertices; subproblems have size $N/2$, and so on:
- Fill: the dense block on a separator of size $s$ has $s^2$ entries. At level $\ell$ there are $2^\ell$ subproblems each of size $N/2^\ell$ with separator $\sqrt{N/2^\ell}$, so fill $2^\ell\cdot\frac N{2^\ell}=N$ per level, over $\log_2N$ levels: $O(N\log N)$.
- Flops: dense factorisation of an $s\times s$ block is $s^3$, so $2^\ell(N/2^\ell)^{3/2}=N^{3/2}2^{-\ell/2}$ per level, a geometric series dominated by the top: $O(N^{3/2})$.
- 3D: separators are surfaces of size $N^{2/3}$ (and $(N/2^\ell)^{2/3}$ below). Fill: $2^\ell(N/2^\ell)^{4/3}=N^{4/3}2^{-\ell/3}$, geometric: $O(N^{4/3})$. Flops: $2^\ell(N/2^\ell)^2=N^22^{-\ell}$: $O(N^2)$.
- 1D: separators are single points, no growth: $O(N)$.
This is the table above; it matches the George (1973) / Lipton-Rose-Tarjan values (lec24.pdf#p2, slide 12; the derivation here is taught directly, with the interface fill between separators contributing the same order). The $\Omega(N\log N)$ lower bound for any ordering of the 2D grid is quoted on slide 7.

**5. Practical orderings** (slides 7-11). Banded orderings (reverse Cuthill-McKee, Sloan) win for "long, thin" problems. Minimum degree (eliminate the vertex of smallest degree, add fill, repeat; "approximate minimum degree" of Amestoy-Davis-Duff is the champion) can be suboptimal even on the 2D model problem but often wins for medium problems. Nested dissection is approximately optimal given good separators and wins for very large problems ("it all boils down to finding good separators"); the best modern orderings are ND/MD hybrids. MATLAB: `symrcm`, `symamd`, `colamd`.

**6. Numerics.** For SPD $A$ no pivoting is needed, so the ordering is chosen purely for sparsity. For general LU, pivoting for stability and ordering for sparsity conflict (threshold pivoting trades them; vocab). On a mesh matrix the sparsity pattern is the mesh adjacency, so the graph and its separators are geometric.

## Variants and scaling up

- **Factor once, reuse** (**[exam] Fall 2010 P3(b)**, exam10.pdf#p1; solution exam10sol.pdf#p2): shift-and-invert Lanczos needs a solve with $A-\mu I$ every step. If $A$ is sparse-direct-friendly, factor once and reuse (a triangular solve is "only somewhat slower" than a matvec, because the factor is less sparse); otherwise each step costs an inner iterative solve ([[arnoldi-lanczos]]).
- **Storage** (lec24.pdf#p1): compressed column storage uses about $1.5\,\mathrm{nnz}+0.5\,\mathrm{ncols}$ words; element lookup $O(\log)$, inserting a new nonzero is very expensive, and a sparse "vector" is a column. Sparse means enough zeros to exploit (Wilkinson), structured (e.g. Toeplitz) means enough structure to exploit, dense is neither.
- **When to use which** (course-pages.txt#lec14, #lec23; solver-options.pdf#p1): sparse solvers are only worthwhile when the matrix is much bigger than $1000\times1000$ (#lec14); LAPACK for small matrices, sparse direct for intermediate sparse problems, iterative for the largest or matvec-only ones (#lec23). The handout's finer numbers: LAPACK if $m<10^4$; sparse direct if $m<10^7$ and the matrix is sparse from a mesh, "especially 1d or 2d". Sparse direct scales much better for 2D than 3D PDE matrices.
- **As a preconditioner source**: incomplete factorisations keep only a pattern or threshold of the fill ([[preconditioning]]); a sparse direct solve on a coarse grid is the multigrid coarse solve ([[multigrid-two-grid]]).
- **Band and tridiagonal structure**: tridiagonal solves are $\Theta(m)$, and partial pivoting widens the upper band $b_u\to b_u+b_l$ (course-pages.txt#lec14; F25 Lecture8#p7-p8, [[lu-cholesky-pivoting]]). Banded 2D elimination fills the band, about $N^4$ flops for an $N\times N$ grid ($N^7$ in 3D), whereas the 5-point matrix itself has under 5 nonzeros per row ($<5N_xN_y$ in total; sources/18.303/Lecture11.pdf#p1) (18.303's further reading, Strang CSE §3.5, cited at sources/18.303/Lecture11.pdf#p1-p2; the exponents are from the U09 summary of Strang and not read here, [[finite-difference-operators]]).
- **Domain decomposition** (vocab): the separator-last block elimination is a Schur complement on the interface (Saad ch. 14, not read).
- **Dense extrapolation**: a $120000^2$ dense matrix needs $8\times120000^2$ bytes, about 100 GiB, and scaling a 0.03 s $1200\times1200$ Cholesky by $100^3$ gives about 8.3 hours (Nested-Dissection.ipynb#cell16, GitHub branch only).

## Recognition

- A large sparse system from a 1D or 2D mesh, solved for several right-hand sides or many shifted systems: factor once, sparse direct.
- Memory blowing up on a 3D mesh: fill, $N^{4/3}$ and $N^2$ flops; switch to an iterative method plus preconditioner.
- "Fill depends only on the graph and the order", "number the separator last", "treewidth of the grid is $\sqrt N$": the same elimination-order idea as in graphical models.
- Fill-in numbers in a table with $N\log N$, $N^{3/2}$, $N^{4/3}$: nested dissection.

## Applications

- Demo on the discrete Laplacian: 1D tridiagonal gives a bidiagonal factor, $\Theta(m)$; 2D: $\Theta(\sqrt m)$ fill per column, $\Theta(m^{3/2})$ total; random reordering $\Theta(m^2)$; crude analysis of nested-dissection fill leading to the complexity table (sources/18.335/course-pages.txt#lec24; notebook sources/18.335/github-spring19/notes/Nested-Dissection.ipynb#cell22 natural order $\Theta(m^{3/2})$ fill; on a $100\times120$ grid CHOLMOD's default AMD slightly beats a hand-rolled nested dissection and both have about 3x less fill than natural order, #cell32).
- Slides on sparse vs structured vs dense, compressed column storage, graph fill, ordering heuristics, MATLAB calls and the complexity table (sources/18.335/lec24.pdf#p1-p2).
- **[exam] Fall 2010 midterm P3(b)** (sources/18.335/exam10.pdf#p1; official solution sources/18.335/exam10sol.pdf#p2): factor once for shift-invert Lanczos.
- Rules of thumb for solver choice: sources/18.335/course-pages.txt#lec23, #lec14; sources/18.335/github-spring19/notes/solver-options.pdf#p1.
- Cross-course: banded 2D elimination (18.303, [[finite-difference-operators]]); Jacobians of Newton's method are factored sparsely, with symbolic factorisation and preallocation (Kelley, [[newton-krylov-jfnk]]); FE direct solves are feasible up to "a few million" dofs (C6.4 Rem 4.2.6, [[fe-construction-assembly]]).
- Bridge, graphical models (taught directly): minimum degree is the greedy elimination ordering of [[variable-elimination]]; the width of the ordering is the treewidth bound; nested dissection on a grid gives $\sqrt N$ separators, the treewidth of the grid ([[elimination-graph-chordality]], [[junction-tree-construction]]).

Note (errata): the course summary (course-pages.txt#lec24) mentions the random-order fill demo, but the corresponding notebook markdown does not contain it, so the "about 10%" figure is sourced to the summary only.

## Facets

- statement
- derivation
- recognition
- applications
- fill-depends-on-pattern-only
- elimination-graph-fill
- ordering-matters-random-vs-natural
- nlogn-lower-bound
- nested-dissection-separator-last
- nd-complexity-1d-2d-3d
- minimum-degree
- rcm-bandwidth
- nd-md-hybrids
- csc-format
- factor-once-reuse
- solver-size-rules

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
