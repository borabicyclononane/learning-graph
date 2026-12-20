---
id: finite-difference-operators
title: Building finite-difference matrices: Taylor accuracy, staggered differences, boundary rows
areas: [18.303]
prereqs: []
confusable: [fd-stability-von-neumann]
shares_idea: [pde-operators-as-linear-algebra, floating-point-backward-stability, staggered-leapfrog-scheme, kronecker-sum-separable-operators]
sources: [sources/18.303/Lecture3.pdf#p1, sources/18.303/Lecture4.pdf#p1, sources/18.303/Lecture10.pdf#p1, sources/18.303/Lecture10.pdf#p2, sources/18.303/Lecture11.pdf#p2, sources/18.303/Lecture12.pdf#p1, sources/18.303/Lecture24.pdf#p1, sources/18.303/difference.pdf#p1, sources/18.303/difference.pdf#p2, sources/18.303/github-fall14/lecture-3.ipynb#cell1-cell2, sources/18.303/github-fall14/lecture-10.ipynb#cell20-cell26, sources/18.303/pset1.pdf#p2, sources/18.303/pset1sol.pdf#p4, sources/18.303/pset1sol.pdf#p5, sources/18.303/pset2.pdf#p1, sources/18.303/pset2.pdf#p2, sources/18.303/pset2sol.pdf#p1, sources/18.303/pset2sol.pdf#p4, sources/18.303/pset2sol.pdf#p5, sources/18.303/pset3.pdf#p3, sources/18.303/pset4.pdf#p1, sources/18.303/pset4.pdf#p2, sources/18.303/github-fall14/pset4-f14.ipynb#cell6-cell17, sources/18.303/midterm.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_3.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_3.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_3.pdf#p5, sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p1, sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p2, sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p3, sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p4, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p6]
---

## Statement

The move: **turn a differential operator into a matrix** in four steps. (1) Choose stencil weights by Taylor-matching, cancelling the leading error terms; (2) compose **staggered** first differences (values at grid points, differences at half-points) so the matrix keeps the operator's symmetry, e.g. $-D^TCD$ for $(cu')'$; (3) put the boundary conditions into the first and last rows, moving known values to the right-hand side; (4) check the order of accuracy with a log-log convergence plot.

Engines (sources/18.303/difference.pdf#p1-p2, sources/18.303/pset2.pdf#p1-p2):
- Forward/backward: $\frac{u(x\pm\Delta x)-u(x)}{\pm\Delta x}=u'\pm\frac{\Delta x}2u''+O(\Delta x^2)$ (first order). Center: $\frac{u(x+\Delta x)-u(x-\Delta x)}{2\Delta x}=u'+\frac{\Delta x^2}6u'''+O(\Delta x^4)$ (second order).
- Total error $\approx C\Delta x^p+\epsilon|u|/\Delta x$ (truncation + roundoff), so the error has a minimum and then rises as $\Delta x\to0$; for center differences the optimum is near $\Delta x\sim\epsilon^{1/3}$ (taught directly; the handout shows the roundoff upturn).
- Variable coefficients:
$$\boxed{(cu')'\big|_m\approx\frac{c_{m+\frac12}\frac{u_{m+1}-u_m}{\Delta x}-c_{m-\frac12}\frac{u_m-u_{m-1}}{\Delta x}}{\Delta x}\iff A=-D^TCD,\ C=\mathrm{diag}(c_{m+\frac12})}$$
with $D$ the $(M+1)\times M$ first-difference matrix, so $A$ is real-symmetric (negative-definite for $c>0$), just like the continuous operator.

Read it as: a stencil is accurate to the order of the first Taylor term it fails to cancel; symmetry of the stencil cancels whole families of terms for free (odd stencils kill even powers). Writing the second derivative as "difference of differences" is the discrete integration by parts, which is what keeps self-adjointness ([[pde-operators-as-linear-algebra]]).

## Why it works

1. **Taylor-match.** Expand each $u(x+j\Delta x)=\sum_k\frac{(j\Delta x)^k}{k!}u^{(k)}$ and choose weights $a_j$ so $\sum_ja_ju(x+j\Delta x)/\Delta x=u'+O(\Delta x^p)$: one linear condition per Taylor order. For the center difference, $u(x+\Delta x)-u(x-\Delta x)$ keeps only odd powers: $2\Delta xu'+\frac{\Delta x^3}3u'''+\dots$, giving the $\frac{\Delta x^2}6u'''$ error.
2. **Fourth order** ([pset] pset 1 P3). Odd parts: $u(x\pm h)$ contribute $\pm(hu'+\frac{h^3}6u'''+\frac{h^5}{120}u^{(5)})$. Then $8[u(x+h)-u(x-h)]-[u(x+2h)-u(x-2h)]=12hu'+(\frac{16}6-\frac{16}6)h^3u'''+\frac{16-64}{120}h^5u^{(5)}$, so $\frac{-u(x+2h)+8u(x+h)-8u(x-h)+u(x-2h)}{12h}=u'-\frac{h^4}{30}u^{(5)}+\dots$ (sources/18.303/pset1sol.pdf#p4-p5).
3. **Error constants predict the plot.** For $\sin$ at $x=1$: forward error $\approx\sin(1)\Delta x/2$, center $\approx\cos(1)\Delta x^2/6$; the notebook overlays the estimate $\Delta x^2\cos(1)/6$ on the measured error (sources/18.303/github-fall14/lecture-3.ipynb#cell1-cell2). Worked numbers (computed here): $\Delta x=0.01$ gives $\approx4.2\times10^{-3}$ forward and $\approx9.0\times10^{-6}$ center.
4. **Roundoff floor** (taught directly). Each $u$ value carries relative error $\sim\epsilon$, and the difference divides by $\Delta x$: roundoff $\sim\epsilon|u|/\Delta x$. Minimizing $\frac{|u'''|}6\Delta x^2+\frac{\epsilon|u|}{\Delta x}$ gives $\Delta x\sim\epsilon^{1/3}\approx10^{-5}$ in double precision, error $\sim\epsilon^{2/3}\approx10^{-11}$ ([[floating-point-backward-stability]]).
5. **Staggering keeps symmetry.** $D$ maps grid values to half-point differences, $C$ multiplies by $c$ **at the half-points**, and $-D^T$ is the backward difference back to grid points: $(-D^Tw)_m=(w_{m+\frac12}-w_{m-\frac12})/\Delta x$. So the boxed stencil is exactly $-D^TCD$, symmetric because $C$ is diagonal; evaluating $c$ at grid points instead (e.g. $c_mu''+c_m'u'$) loses symmetry (sources/18.303/pset2sol.pdf#p1).
6. **Boundary rows.** For $u(0)=a$, $u(L)=b$, the first row reads $(u_2-2u_1+a)/\Delta x^2$; move $a/\Delta x^2$ to the right-hand side. The matrix is the same as for zero BCs; the data become an "external force" in the first and last rows (sources/18.303/Lecture10.pdf#p1). Neumann: cell-centred grid with $-DD^T$ (no-flux end rows) (pset 2 P3).

## Variants and scaling up

- **Truncation order is not convergence**: a consistent stencil converges only if the scheme is also stable (Lax); that is [[fd-stability-von-neumann]] (U10), hence the confusable edge. For BVPs, stability is $\|A^{-1}\|$ bounded ([[discrete-laplacian-spectrum]]; optional depth: LeVeque 2007 §2.8-2.10).
- **Smoothness limits order**: Taylor arguments need derivatives; a kink or a material interface drops the observed order (sources/18.303/difference.pdf#p2; 2023 HW1 P2(c,d): a $C^2$ function caps both stencils at $O(h^2)$).
- **Periodic grids**: difference matrices become circulant; the center difference is skew-symmetric (2023 HW1 P2(c,d)).
- **Irregular domains**: build the box matrix and keep only the rows and columns of points inside $\Omega$ (`A[i,i]`); the staircase boundary is $O(\Delta x)$ off, so eigenvalues converge only at first order (pset 4 P2(a)).
- **Multi-D**: assemble with Kronecker products ([[kronecker-sum-separable-operators]]); 2D $\nabla\cdot c\nabla=-G^TC_gG$ with the gradient's $x$ and $y$ components on two different staggered grids (pset 4 P2(b)).
- **Space-time staggering**: the first-order wave system with $u$ at integer and $v$ at half-integer points in space and time (leapfrog/Yee); the pair $D_v=-D_u^T$ is a discrete grad/div adjoint pair (sources/18.303/Lecture24.pdf#p1; 2014 midterm P4 states the stencil, sources/18.303/midterm.pdf#p1; [[staggered-leapfrog-scheme]]; contributed by U10).
- **Variable-coefficient operators as matrices**: $M_aD_2+M_bD_1+M_c$ with diagonal multiplication matrices (sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p1); bandwidth grows with derivative order (sources/18.303/github-2023/lecture_notes/lecture_3.pdf#p5).

## Recognition

- "Discretize this operator" or "what order is this stencil?": Taylor-expand.
- A coefficient inside the derivative, $(c u')'$ or $\nabla\cdot c\nabla$: stagger, evaluate $c$ at half-points, write $-D^TCD$.
- Error plot that stops improving and turns up at small $\Delta x$: roundoff.
- Observed order lower than the stencil's: suspect nonsmooth data, interfaces, or a misplaced boundary.
- Nonzero Dirichlet data: right-hand side of the boundary rows.

## Applications

- **$\sin$ at $x=1$**: forward/backward error $\approx\sin(1)\Delta x/2$, center $\approx\cos(1)\Delta x^2/6$, until roundoff takes over (sources/18.303/difference.pdf#p1-p2; sources/18.303/github-fall14/lecture-3.ipynb#cell1-cell2; sources/18.303/Lecture3.pdf#p1); Taylor-remainder bound for the forward difference (sources/18.303/github-2023/lecture_notes/lecture_3.pdf#p1-p2).
- [pset] **pset 1 P3** and [pset] **2023 HW1 P2(a,b)**: the fourth-order stencil with error $\approx-u^{(5)}\Delta x^4/30$; antisymmetry kills all even powers; official solutions (sources/18.303/pset1.pdf#p2, sources/18.303/pset1sol.pdf#p4-p5; sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p2-p3).
- [pset] **2023 HW1 P2(c,d)**: periodic difference matrices are skew-symmetric circulants; a non-periodic function fails at the wrap; $(1+\cos2\pi x)^{3/2}$ is only $C^2$, so both stencils converge at $O(h^2)$; official solution (sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p3-p4).
- [pset] **pset 2 P2(a,b)**: $(cu')'$ with $c$ at half-points gives the real-symmetric $A=-D^TCD$; official solution (sources/18.303/pset2.pdf#p1-p2, sources/18.303/pset2sol.pdf#p1).
- [pset] **pset 3 P3(c,d)**: polar/Bessel operator: evaluate $r$ at half-points to keep second order and avoid dividing by zero; compare the ground state with $J_1(k_{11}r)$ (sources/18.303/pset3.pdf#p3; statement only, no official solution).
- **Boundaries**: Dirichlet values to the RHS (sources/18.303/Lecture10.pdf#p1-p2; [pset] **2023 HW2 P2(b)**, official solution, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p6); Neumann by cell-centred $-DD^T$ ([pset] **pset 2 P3(b,d)**, official solution, sources/18.303/pset2sol.pdf#p4-p5); irregular domain by row/column deletion (sources/18.303/github-fall14/lecture-10.ipynb#cell20-cell26; sources/18.303/Lecture12.pdf#p1) with $O(\Delta x)$ staircase error ([pset] **pset 4 P2(a)**, solved only in sources/18.303/github-fall14/pset4-f14.ipynb#cell6-cell15).
- [pset] **pset 4 P2(b)**: 2D $\nabla\cdot c\nabla$ as $-G^TC_gG$, gradient components on staggered grids where $c(r)=r^2+1$ is evaluated (sources/18.303/pset4.pdf#p1-p2; solved only in sources/18.303/github-fall14/pset4-f14.ipynb#cell17).
- **Variable coefficients as diagonal matrices**; differentiation matrices (sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_3.pdf#p5).

Note (errata): the 2014 pset 1 solution's Julia line reads `8*sin(x+dx) - 8*sin(x+dx)` (the second term should be `x-dx`). 2023 HW1 solution 2(a) writes the remainder as $+\frac{h^2}3(u'''(\xi_+)+u'''(\xi_-))$ with bound $2Mh^2/3$ (correct: $-\frac{h^2}{12}(u'''(\xi_+)+u'''(\xi_-))$, bound $Mh^2/6$); 2023 HW1 solution 2(b) expands to $u^{(5)}$ but bounds with $M=\max|u^{(4)}|$. The OCW Lecture 11 summary sends irregular domains to "problem 2 of pset 5" (it is pset 4 P2 in 2014; sources/18.303/Lecture11.pdf#p2).

## Facets

- statement
- derivation
- recognition
- applications
- taylor-matching-weights
- order-of-accuracy
- error-constant-prediction
- odd-stencil-cancels-even-powers
- fourth-order-center-stencil
- roundoff-floor-epsilon-over-dx
- loglog-convergence-check
- staggered-half-point-differences
- minus-DtCD-variable-coefficient
- coefficient-at-half-points
- dirichlet-values-to-rhs
- neumann-cell-centred
- irregular-domain-row-deletion
- staircase-boundary-first-order
- smoothness-limits-order
- periodic-circulant-skew
- truncation-order-vs-convergence
- space-time-staggering

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
