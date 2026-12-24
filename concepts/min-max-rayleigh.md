---
id: min-max-rayleigh
title: Rayleigh quotient and the min-max (variational) principle
areas: [18.303]
prereqs: [pde-operators-as-linear-algebra, eigenfunction-expansion]
confusable: []
shares_idea: [dirichlet-form-poincare, poincare-friedrichs-coercivity, conductance-cheeger, gd-quadratic-stability, arnoldi-lanczos, galerkin-cea-quasioptimality, power-inverse-rayleigh-iteration, conditioning-condition-number, discrete-laplacian-spectrum, eigenvalue-perturbation-hellmann-feynman]
sources: [sources/18.303/minmax.pdf#p1, sources/18.303/minmax.pdf#p2, sources/18.303/minmax.pdf#p3, sources/18.303/Lecture13.pdf#p1, sources/18.303/Lecture36.pdf#p1, sources/18.303/pset2.pdf#p2, sources/18.303/pset2sol.pdf#p2, sources/18.303/pset2sol.pdf#p3, sources/18.303/pset4.pdf#p1, sources/18.303/pset4.pdf#p2, sources/18.303/pset4sol.pdf#p1, sources/18.303/github-fall14/pset4-f14.ipynb#cell19-cell22, sources/18.303/slow_wave.pdf#p5, sources/18.303/slow_wave.pdf#p6, sources/6.7720/lec20.pdf#p3, sources/6.7720/lec20.pdf#p5, sources/18.335/course-pages.txt, sources/18.335/lec16_reading.pdf#p1, sources/18.335/exam08.pdf#p2, sources/18.335/exam08sol.pdf#p2, sources/C6.4/farrell-notes.pdf]
---

## Statement

The move: **replace an eigenproblem by an optimization.** For self-adjoint $\hat A$ the eigenvalues are the extreme values of the Rayleigh quotient, and the higher ones are successive minima under orthogonality (or dimension) constraints. So any test function gives a bound on $\lambda_1$, and the shapes of eigenfunctions can be guessed from "what minimizes energy over weight".

Setting (sources/18.303/minmax.pdf#p1-p2): $\hat A=\hat A^*$ on a (Sobolev) space $V$, complete orthonormal eigenbasis $\hat Au_n=\lambda_nu_n$, $\lambda_1\le\lambda_2\le\cdots$. The Rayleigh quotient is the functional
$$R\{u\}=\frac{\langle u,\hat Au\rangle}{\langle u,u\rangle}\quad(u\ne0),\qquad R\{u\}=\frac{\sum_n|c_n|^2\lambda_n}{\sum_n|c_n|^2},\ c_n=\langle u_n,u\rangle,$$
real because $\hat A=\hat A^*$, with $R\{u_n\}=\lambda_n$. Then $\lambda_{min}\le R\{u\}\le\lambda_{max}$ (when these exist), with equality only at the corresponding eigenfunctions, and
$$\boxed{\lambda_k=\min_{u\ne0,\ u\perp u_1,\dots,u_{k-1}}R\{u\}=\min_{\dim S=k}\ \max_{u\in S\setminus0}R\{u\}}$$
(the first form is the handout's deflation; the second, Courant-Fischer, is taught directly below; optional depth: Horn & Johnson, *Matrix Analysis* 2e §4.2). For $\hat A=-\nabla^2$ with $u|_{\partial\Omega}=0$, integration by parts gives $R\{u\}=\int_\Omega|\nabla u|^2/\int_\Omega|u|^2$, so
$$\boxed{\int_\Omega|\nabla u|^2\ \ge\ \lambda_1\int_\Omega|u|^2\quad\text{for all }u\text{ with }u|_{\partial\Omega}=0,\qquad\text{1D: }\lambda_1=(\pi/L)^2}$$
the Poincaré (Friedrichs) inequality with its **best** constant, attained by $u_1$ (taught directly from the min-max theorem; the explicit Poincaré statement is not in the 18.303 handout).

Read it as: $R$ is a weighted average of eigenvalues with weights $|c_n|^2$. To get the smallest value you must put all weight on $u_1$; once orthogonality to $u_1$ is required, the best you can do is $\lambda_2$; and so on. For $-\nabla^2$, small $R$ means "oscillate as little as possible", so $u_1$ is one bump, $u_2$ has one sign change, placed along the longest direction of $\Omega$.

## Why it works

1. **$R$ is a weighted average** (sources/18.303/minmax.pdf#p2). Expand $u=\sum c_nu_n$: $\langle u,\hat Au\rangle=\sum_{m,n}\bar c_mc_n\lambda_n\langle u_m,u_n\rangle=\sum|c_n|^2\lambda_n$ and $\langle u,u\rangle=\sum|c_n|^2$. So $\lambda_{min}\sum|c_n|^2\le\sum|c_n|^2\lambda_n\le\lambda_{max}\sum|c_n|^2$; equality at the bottom forces all weight on eigenvalues equal to $\lambda_{min}$.
2. **Deflation** (sources/18.303/minmax.pdf#p2). On $u_1^\perp$ we have $c_1=0$, so the $\lambda_1$ term is missing and the minimum of the average is $\lambda_2$, attained at $u_2$. On $\{u_1,u_2\}^\perp$ the minimum is $\lambda_3$, etc. A repeated eigenvalue $\lambda_2=\lambda_3$ means the second minimum is attained on a 2D space; pick $u_2$, and minimizing $\perp u_1,u_2$ gives $u_3$ with the same $\lambda$.
3. **Courant-Fischer (no eigenvectors needed in the statement)** (taught directly). Let $S$ be any $k$-dimensional subspace. The space $W=\overline{\mathrm{span}}\{u_k,u_{k+1},\dots\}$ has codimension $k-1$, so $S\cap W\ne\{0\}$; any $u$ there has only weights on $\lambda_{\ge k}$, so $R\{u\}\ge\lambda_k$, hence $\max_SR\ge\lambda_k$. Equality for $S=\mathrm{span}\{u_1,\dots,u_k\}$, where $R\le\lambda_k$. This form is what makes comparison arguments work, because it does not mention the (unknown) eigenvectors.
4. **Rayleigh quotient of $-\nabla^2$.** $\langle u,-\nabla^2u\rangle=\int|\nabla u|^2-\oint\bar u\nabla u\cdot d\mathbf A$ and the boundary term vanishes for $u|_{\partial\Omega}=0$ (sources/18.303/minmax.pdf#p2). Then step 1 at $k=1$ is the Poincaré inequality.
5. **Weighted operators.** $\hat A=-c\nabla^2$ ($c>0$) is self-adjoint under $\int\bar uv/c$, so $R\{u\}=\int|\nabla u|^2/\int|u|^2/c$ (sources/18.303/minmax.pdf#p3). Two forces compete:
   - the numerator wants $u_1$ to oscillate as little as possible;
   - the denominator wants $u_1$ to concentrate where $c$ is small.

   The smaller $c$ gets in a region, the more $u_1$ concentrates there. $u_2$ must be $\perp u_1$, so it is pushed partly out of that region (it needs a node there).

**Worked example** (computed here): $L$-length Dirichlet string, test function $u=x(L-x)$. $\int_0^L|u'|^2=\int_0^L(L-2x)^2dx=L^3/3$ and $\int_0^Lu^2=L^5/30$, so $R=10/L^2$. Min-max says $\lambda_1\le10/L^2$; the truth is $\pi^2/L^2\approx9.87/L^2$, only 1.3% lower, because the parabola is close to the single bump $\sin(\pi x/L)$. A quadratic error in the eigenvalue from a linear error in the eigenfunction: $R$ is stationary at eigenfunctions.

## Variants and scaling up

- **Consequences of Courant-Fischer** (taught directly): (i) **Rayleigh-Ritz/Galerkin eigenvalues are upper bounds**: restricting $S$ to a subspace $V_h$ can only raise each min-max, $\lambda_k^h\ge\lambda_k$; (ii) **domain monotonicity**: Dirichlet functions on $\Omega'\subset\Omega$ extend by zero, so shrinking the domain raises every Dirichlet eigenvalue; (iii) **coefficient monotonicity**: $c_1\le c_2$ pointwise makes $R_1\le R_2$ for every $u$, so every $\lambda_k$ is ordered; (iv) **interlacing** for a principal submatrix (the 18.335 exam below). Optional depth: Courant-Hilbert vol. 1 ch. 6.
- **Mean-zero Poincaré** (taught directly): Neumann on $[0,L]$ has $\lambda_0=0$ (constants) and $\lambda_1=(\pi/L)^2$; deflating the constant gives $\int|u'|^2\ge(\pi/L)^2\int|u-\bar u|^2$. This is the continuum form of the Markov-chain Poincaré inequality $\mathrm{Var}_\pi(f)\le\mathcal E(f,f)/\gamma$ with $\gamma=\inf\mathcal E/\mathrm{Var}$ ([[dirichlet-form-poincare]]).
- **Rayleigh quotient of the inverse**: $\langle u,\hat A^{-1}u\rangle/\langle u,u\rangle\le1/\lambda_1$ (pset 4 P1(b)).
- **Matrices**: $\|A\|_2^2=\max R$ of $A^*A$; $\kappa$ of an SPD matrix is $\lambda_{max}/\lambda_{min}$ of the Rayleigh quotient ([[conditioning-condition-number]]). The Rayleigh quotient is stationary at eigenvectors, so a vector with $O(\epsilon)$ error gives an $O(\epsilon^2)$ eigenvalue estimate; this powers Rayleigh-quotient iteration ([[power-inverse-rayleigh-iteration]]) and Lanczos/Ritz values ([[arnoldi-lanczos]]).
- **Energy norm and FEM error**: for positive-definite $\hat A$, $\|v\|^2\le\|v\|_A^2/\lambda_1$, which turns an energy-norm Galerkin error bound into an $L^2$ bound (sources/18.303/Lecture36.pdf#p1; [[galerkin-cea-quasioptimality]]).
- **Graphs**: test functions bound the spectral gap, e.g. an indicator $1_S$ gives the easy side of Cheeger ([[conductance-cheeger]]).
- **GD on quadratics**: the step limit is $2/\lambda_{max}$ and the rate is set by $\lambda_{min}/\lambda_{max}$, both extremes of a Rayleigh quotient ([[gd-quadratic-stability]]).

## Recognition

- "Guess what the first few eigenfunctions look like" on an odd domain or with variable coefficients.
- "Show $\lambda_1\le$ something": plug in any admissible test function.
- "Show $\lambda_1\ge$ something" or "bound $\|u\|$ by $\|\nabla u\|$": Poincaré / Courant-Fischer comparison.
- Comparing eigenvalues of two problems (smaller domain, larger coefficient, submatrix, Galerkin subspace): Courant-Fischer monotonicity.
- An eigenvalue estimate from an approximate eigenvector: Rayleigh quotient, quadratic accuracy.

## Applications

- **Proof by eigen-expansion; deflation for $\lambda_2,\lambda_3$; repeated eigenvalues** (sources/18.303/minmax.pdf#p1-p2).
- **Guessing $-\nabla^2$ eigenfunctions**: $u_1$ a single bump, $u_2$ one sign change along the longest direction; on the half-square triangle $\lambda_2$ oscillates along $(-1,1)$, $\lambda_3$ along $(1,1)$, and the 3-peak $(-1,1)$ mode is the 4th, about 30% above the 3rd; in an equilateral triangle $\lambda_2=\lambda_3$ by symmetry (sources/18.303/minmax.pdf#p2-p3).
- **$-c\nabla^2$**: $u_1$ concentrates where $c$ is small, $u_2$ is forced out by orthogonality; L-shaped domain with a small high-$w$ region ($c=1/w$): as $w_0$ grows the denominator wins and $u$ concentrates there (sources/18.303/minmax.pdf#p3, sources/18.303/Lecture13.pdf#p1).
- [pset] **pset 2 P2(d)**: eigenfunctions of $(cu')'$ for $c=e^{3x}$, $e^{20x}$ and a step $c$: same node count as $\sin(n\pi x/L)$, oscillations squeezed where $c$ is small, nearly constant where $c$ is large (because $R=\int c|u'|^2/\int|u|^2$ makes slope cheap where $c$ is small); official solution, with an erratum (sources/18.303/pset2.pdf#p2, sources/18.303/pset2sol.pdf#p2-p3).
- [pset] **pset 4 P2(c)**: $\nabla\cdot c\nabla$ on the unit disk with $c=r^2+1$: the ground state is more concentrated at small $r$ than $J_0(k_{01}r)$, as min-max predicts (sources/18.303/pset4.pdf#p1-p2; solved only in sources/18.303/github-fall14/pset4-f14.ipynb#cell19-cell22; the OCW pset4sol restates P2 without solving it).
- [pset] **pset 4 P1(b)**: $\max_u\iint\bar u(x)G(x,x')u(x')/c\ \big/\int|u|^2/c=1/\lambda_1$, the Rayleigh quotient of the self-adjoint $\hat A^{-1}$; official solution (sources/18.303/pset4.pdf#p1, sources/18.303/pset4sol.pdf#p1).
- **Poincaré constants**: Dirichlet $\int_0^L|u'|^2\ge(\pi/L)^2\int|u|^2$, equality at $\sin(\pi x/L)$; mean-zero Neumann version; test function $x(L-x)$ gives $10/L^2$ (taught directly). Discrete version $\lambda_1(K)\ge4/L^2$ uniformly in $\Delta x$ ([[discrete-laplacian-spectrum]]); C6.4 uses $K=1/\lambda_1$ as the sharp Poincaré constant ([[poincare-friedrichs-coercivity]]).
- **Slow-wave guiding (U10 range)**: a variational proof with trial function $e^{-|x|/L}$ shows a guided mode exists (sources/18.303/slow_wave.pdf#p5-p6; [[waveguide-modes-evanescent]]; contributed by U10).
- **FEM convergence (U10 range)**: relate $\|\tilde u-u\|$ to $\|\tilde u-u\|_A$ through the min-max theorem for positive-definite $\hat A$ (sources/18.303/Lecture36.pdf#p1; contributed by U10).
- **6.7720**: spectral gap $\gamma=\inf\mathcal E(f,f)/\mathrm{Var}(f)$ over non-constant $f$ (Fact 1.7, Courant-Fischer cited) (sources/6.7720/lec20.pdf#p3); the Cheeger upper bound by the test function $1_S$ (sources/6.7720/lec20.pdf#p5) (contributed by U02).
- **18.335**: $\|A\|_2=\sqrt{\lambda_{max}(A^*A)}$ and $\sup\|x\|/\|Ax\|=1/\sqrt{\lambda_{min}(A^*A)}$ from Rayleigh-quotient bounds (sources/18.335/course-pages.txt, lecture 5); stationarity gives quadratic eigenvalue accuracy (sources/18.335/lec16_reading.pdf#p1); [exam] for Hermitian $A=\begin{psmallmatrix}B&b\\b^*&\gamma\end{psmallmatrix}$, $\lambda_{min}(B)\ge\lambda_{min}(A)$ by plugging $(q_1;0)$ into $R$, official solution (sources/18.335/exam08.pdf#p2 P4, sources/18.335/exam08sol.pdf#p2) (contributed by U11).
- **C6.4**: Galerkin eigenvalues of $Ax=\lambda Mx$ are upper bounds by min-max over $V_h$; L-shape $\lambda_1\approx9.644$ (C6.4 notes App. A.2, Fig. A.1, sources/C6.4/farrell-notes.pdf; contributed by U13).

Note (errata): sources/18.303/minmax.pdf#p1 writes "$\lambda_{min}\le R\{u\}\le\lambda_{min}$" (the right side should be $\lambda_{max}$) and says "with the minima achieved at the eigenfunctions" for both the min and the max. The 2014 pset 2 solution says the oscillations are "pushed towards the region of high $c(x)$", but its own figures and $R=\int c|u'|^2/\int|u|^2$ put them where $c$ is small. The handout proves only the deflation form; Courant-Fischer, the monotonicity corollaries, Ritz upper bounds and the explicit Poincaré statements here are taught directly.

## Facets

- statement
- derivation
- recognition
- applications
- rayleigh-quotient-weighted-average
- rayleigh-quotient-real
- bounds-lambda-min-max
- deflation
- courant-fischer
- courant-fischer-proof-dimension-count
- test-function-upper-bound
- stationarity-quadratic-accuracy
- guess-eigenfunction-shapes
- oscillate-along-long-axis
- concentrate-in-low-c
- orthogonality-pushes-u2-out
- poincare-from-lambda1
- mean-zero-poincare-from-lambda2
- rayleigh-of-inverse
- domain-monotonicity
- coefficient-monotonicity
- rayleigh-ritz-upper-bound
- interlacing-submatrix

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-24 (core): Unaided: min R = 1 - lambda_2, constants excluded by mean zero, any test f upper-bounds the gap. Asserted 'max at an eigenvector' without the expansion; not yet challenged
