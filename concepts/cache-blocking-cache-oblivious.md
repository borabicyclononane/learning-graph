---
id: cache-blocking-cache-oblivious
title: Cache complexity: blocking and cache-oblivious algorithms
areas: [18.335]
prereqs: [qr-least-squares, lu-cholesky-pivoting]
confusable: []
shares_idea: [fft-dft, lu-cholesky-pivoting, qr-least-squares]
sources: [sources/18.335/ideal-cache.pdf#p1, sources/18.335/lec11.pdf#p1-p6, sources/18.335/lec12.pdf#p1-p6, sources/18.335/course-pages.txt#lec11, sources/18.335/course-pages.txt#lec12, sources/18.335/pset3.pdf#p1, sources/18.335/pset3sol.pdf#p3-p4, sources/18.335/exam09.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture24.pdf#p5-p6 [F25 only], sources/18.335/lec39.pdf#p30-p33]
---

Builds on: the dense factorizations ([[qr-least-squares]], [[lu-cholesky-pivoting]]), whose flop counts the course had just derived. Level-2 extension: the cost model, the one trick (reuse data while it is in cache) in its two forms, and one worked miss count. The matmul counts are stated in the course and checked by the short arguments below.

## Statement

The move: predict the running time of a dense kernel by counting cache misses $Q(n;Z)$ in the ideal-cache model, not flops, and restructure the loops for temporal locality in one of two ways:
- **blocking (cache-aware):** tile into $b\times b$ blocks with $3b^2\approx Z$ and finish each block's work while it is in cache;
- **cache-oblivious:** recurse divide-and-conquer until the subproblem fits, never mentioning $Z$.

Either way, $n\times n$ matrix multiplication takes $\Theta(n^3/\sqrt Z)$ misses, instead of $\Theta(n^3)$ for the three-loop code.

Ideal-cache model (ideal-cache.pdf p1): a fast cache of $Z$ items in front of a main memory; a hit is free, a miss loads the item and evicts another. Replacement is optimal (evict the item needed furthest in the future); LRU is within a constant factor but harder to analyse; the cache is fully associative (real caches have limited associativity, which effectively shrinks them). Temporal locality: an item is reused soon after its first use. Spatial locality: nearby addresses are used close in time, exploited by cache lines (L items loaded per miss). Cache complexity $Q(n;Z)$ is stated asymptotically ($O,\Omega,\Theta$) in $n$ and $Z$.

$$\boxed{Q_{\text{three loops}}=\Theta(n^3),\qquad Q_{\text{blocked}}=Q_{\text{cache-oblivious}}=\Theta\!\big(n^3/\sqrt Z\big)}$$

Read it as: each $b\times b$ block product does $b^3$ flops on $\approx b^2$ data, so the ratio of flops to memory traffic grows like $b\sim\sqrt Z$. Flops per word moved, not flops, is the resource.

## Why it works

Why it matters (lec11 p2-p6; Fall 2008 hardware, 2.66 GHz Core 2 Duo): for $C=AB$ the same $2mnp$ flops run at rates differing by a factor of about 10 depending on loop order and cache use; "memory ~10 times more important than arithmetic count"; the naive 10-line matmul versus ATLAS at more than 130,000 lines. Performance dips where the matrices exceed L1 or L2.

**Blocked miss count** (lec11 summary, course-pages L11; the arithmetic is taught directly). Choose $b$ with $3b^2\le Z$ so that one block each of $A$, $B$, $C$ fits. A block update $C_{IJ}\mathrel{+}=A_{IK}B_{KJ}$ costs $\Theta(b^2)=\Theta(Z)$ misses (load three blocks) and does $\Theta(b^3)$ flops. There are $(n/b)^3$ block updates, so
$$Q=\Big(\frac nb\Big)^3\Theta(b^2)=\Theta\Big(\frac{n^3}{b}\Big)=\Theta\Big(\frac{n^3}{\sqrt Z}\Big).$$
For the three-loop code with $n^2\gg Z$, the whole of $B$ (or a row of $A$ and a column of $B$) is streamed for every $C_{ij}$ before anything is reused, so there is asymptotically no benefit from the cache (course-pages L11).

**Cache-oblivious miss count** (lec12 p2; recurrence taught directly). Split $C$ into four blocks and recurse: $\mathrm{matmul}(n)=8\,\mathrm{matmul}(n/2)$ plus lower-order work. Once $3n_0^2\le Z$ the subproblem fits, costs $\Theta(n_0^2)$ misses (just load it), and there are $(n/n_0)^3$ such leaves with $n_0\sim\sqrt Z$, so $Q=\Theta(n^3/\sqrt Z)$ again; the algorithm never uses $Z$, so it is simultaneously optimal for every level of a multi-level memory (blocking needs one tile size per level). lec12 p2 calls this "optimal"; the lower-bound proof is not given.

**Practical caveats** (lec12 p3-p6). Recurse only down to a base case of about $16\times16$ (the code stops at $m+n+p\le48$): recursing to $1\times1$ costs a function call per element and no register reuse. The registers (about 100) form a tiny, nearly ideal last-level cache; three nested loops are the wrong use of them for the same reason, so one uses long unrolled loop-free codelets, "often automatically generated (ATLAS)". Choosing the best instruction order for an unrolled block is NP-hard, so the last step is experimental. Absolute speed of the recursive code is still poor until this is done.

## Variants and scaling up

- **Spatial locality and cache lines** (course-pages L12; counts from Fall 2025 L24 p5-p6, **[F25 only]**, seen as scanned handwriting): a dot product reads each entry once (no temporal locality, "level-1 BLAS") but costs $\Theta(n/L)$ misses when the access is consecutive. Matrix addition in the storage order costs $\Theta(n^2/L)$ and against it $\Theta(n^2)$. Row-major (C, NumPy) versus column-major (Fortran, Matlab, Julia) therefore decides which loop order is fast.
- **Back substitution with many right-hand sides** (the worked example below): the same two ideas apply to any triangular or factorization routine built from matmul.
- **BLAS levels and LAPACK** (course-pages L11): LAPACK is built from block operations (BLAS-3) performed by an optimized BLAS, so that factorizations inherit the matmul miss count.
- **FFTW** (lec39 p30-p33): depth-first recursion on the DFT is cache-oblivious, in contrast to breadth-first radix-2 passes over the whole array ([[fft-dft]]).
- **Same move elsewhere** (taught directly): tiling a computation so that each tile's data is loaded once and reused many times, i.e. raising arithmetic intensity, is the idea behind fast GPU kernels, where "cache" is on-chip shared memory.

## Recognition

- A routine with the same flop count as a library one but 10 times slower: look at memory traffic and loop order, not arithmetic.
- An algorithm built from matrix-vector products (BLAS-2) that could be regrouped into matrix-matrix products (BLAS-3) by delaying updates and working with blocks of columns.
- A divide-and-conquer decomposition of a matrix algorithm into four or two halves with one matmul as the combine step: cache-oblivious recursion.
- A question that says "ideal cache of size $Z$" and asks for $\Theta$ miss counts: write a recurrence, stop at the size that fits ($\sim Z$), and sum.

## Applications

- Same flop count, up to 10x difference in speed; ATLAS (sources/18.335/lec11.pdf#p1-p6; the experiments are Fall 2008 hardware).
- Ideal-cache model and terminology (sources/18.335/ideal-cache.pdf#p1).
- Miss counts for matmul: row-column no benefit, blocked and recursive $\Theta(n^3/\sqrt Z)$, base case about $16\times16$ (sources/18.335/course-pages.txt#lec11; sources/18.335/lec12.pdf#p2-p3).
- [pset, official solution] Back substitution $RX=B$ with $R$ upper triangular $m\times m$ and $X,B$ of size $m\times n$ (sources/18.335/pset3.pdf#p1 P3; sources/18.335/pset3sol.pdf#p3-p4):
  - (a) column by column, each column re-reads all of $R$ ($\sim m^2/2$ entries, more than the cache for large $m$), so $Q=\Theta(m^2n)$, independent of $Z$: no benefit from the cache.
  - (b) for $m=n$, split $R=\begin{pmatrix}R_{11}&R_{12}\\0&R_{22}\end{pmatrix}$ into halves. Solve $R_{22}X_{2k}=B_{2k}$ recursively, then $R_{11}X_{1k}=B_{1k}-R_{12}X_{2k}$ recursively, using a cache-optimal matmul $f(m)=\Theta(m^3/\sqrt Z)$ for $R_{12}X_{2k}$. Then $Q(m)=4Q(m/2)+2f(m)+4m^2$ until the problem fits ($\sim\frac32m^2\le Z$). Using $f(m/2)\approx f(m)/8$ the matmul terms sum geometrically to $\le 2\cdot2f(m)$ and the subtractions contribute $4m^2$ per level over $k=\Theta(\log(m^2/Z))$ levels, so $Q=\Theta(m^2)+\Theta(m^3/\sqrt Z)+\Theta(m^2\log)$, i.e. $Q(m;Z)=\Theta(m^3/\sqrt Z)$: the same saving as matmul. A cache-aware version with $b\times b$ blocks, $b=\Theta(\sqrt Z)$, gives $\Theta(m^2n/\sqrt Z)$ and is also accepted.
- [exam, no official solution] Cache complexity of classical Gram-Schmidt on an $m\times n$ matrix (sources/18.335/exam09.pdf#p1 P1). Direct implementation is $\Theta(mn^2)$ misses, independent of $Z$. The intended route (taught directly; no official solution): treat it as block Gram-Schmidt. Orthonormalize the first half of the columns recursively, project the second half against it with two matmuls and one subtraction ($Y=A_2-Q_1(Q_1^*A_2)$), orthonormalize $Y$ recursively, and concatenate. With the matmul cost $\Theta(mn+np+mp+mnp/\sqrt Z)$ given in the problem, the recurrence is $Q(m,n)=2Q(m,n/2)+\Theta(mn^2/\sqrt Z+mn)$, giving $\Theta(mn^2/\sqrt Z+mn\log n)$, which beats $mn^2$ by $\sqrt Z$ when $n\gg\sqrt Z\log n$.
- Dot product and matrix addition counts with cache lines; row- versus column-major (sources/18.335/course-pages.txt#lec12; sources/18.335/github-fall2025/notes/Fall_18.335_Lecture24.pdf#p5-p6 **[F25 only]**).
- Registers as the last cache level; unrolled codelets; LAPACK on BLAS-3 blocks; FFTW's depth-first recursion (sources/18.335/lec12.pdf#p6; sources/18.335/course-pages.txt#lec11; sources/18.335/lec39.pdf#p30-p33).

## Facets

- statement
- derivation
- recognition
- applications
- ideal-cache-model
- optimal-vs-LRU-replacement
- temporal-vs-spatial-locality
- cache-lines
- row-vs-column-major
- blocking-tile-size
- cache-oblivious-recursion
- base-case-size
- registers-as-cache
- blas-levels
- flops-are-not-time

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
