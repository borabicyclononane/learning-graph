---
id: maximum-principle
title: Maximum principle and positivity (mean value, comparison, M-matrices)
areas: [18.303]
prereqs: [greens-functions-distributions, separation-of-variables, finite-difference-operators]
confusable: []
shares_idea: [optional-stopping, markov-chain-basics, martingale-concentration, fd-stability-von-neumann, stationary-iterations-splitting, discrete-laplacian-spectrum]
sources: [sources/18.303/github-2023/lecture_notes/lecture_8.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_8.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_8.pdf#p3, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p7, sources/18.303/github-2023/midterm/midterm_soln.pdf#p1, sources/18.303/github-2023/midterm/midterm_soln.pdf#p7, sources/18.303/github-2023/supp_material/practice_midterm.pdf#p1, sources/18.303/reciprocity.pdf#p2]
---

## Statement

The move: bound a solution by its boundary data without solving the PDE. At an interior maximum of $u$ every pure second derivative is $\le 0$, so $\Delta u\le 0$ there; if the equation says $\Delta u=f\ge 0$ the maximum cannot sit inside, so it sits on $\partial\Omega$ (and symmetrically $f\le 0$ puts the minimum on $\partial\Omega$). Discretely the same thing reads "each grid value is at most the average of its neighbours", and the inverse of the matrix with $-1,2,-1$ rows has no negative entries.

Setting (2023 Lecture 8 notes): $\Omega\subset\mathbb R^n$ open, $u$ with $\Delta u=f$ in $\Omega$, $u|_{\partial\Omega}=g$.

- **Maximum principle.** If $f\ge0$ on $\Omega$, the maximum of $u$ is attained on $\partial\Omega$.
- **Minimum principle.** If $f\le0$ on $\Omega$, the minimum of $u$ is attained on $\partial\Omega$.
- **Laplace ($f=0$).** Both hold. The notes derive it from the **mean value property**: Poisson's formula (Lecture 7) at the centre of a circle $\Gamma\subset\Omega$ has kernel $G(0,\theta,\theta')=1$, so
$$\boxed{u(x_0)=\frac1{2\pi}\int_0^{2\pi}\tilde g(\theta)\,d\theta}$$
with $\tilde g=u|_\Gamma$: the value at the centre is the average of the values on the circle.
- **General elliptic form.** $Lu=\sum_{i,j}a_{ij}(x)\partial_{x_i}\partial_{x_j}u+\sum_ib_i(x)\partial_{x_i}u=f$ with continuous $a_{ij},b_i$ and $(a_{ij}(x))$ symmetric positive definite for every $x\in\Omega$. "Strong" form: only a constant attains an interior extremum. "Weak" form: the extremum is attained on $\partial\Omega$.

Read it as: a harmonic function is an average of its neighbours, and an average cannot beat the largest thing being averaged; $\Delta u\ge0$ (subharmonic) means "at most the average", which is enough for the maximum.

Builds on: [[separation-of-variables]] (the Poisson kernel of the disk gives the mean value property), [[greens-functions-distributions]] (positivity of $G$ is the maximum principle for $\hat A^{-1}$) and [[finite-difference-operators]] (the five-point and three-point stencils). It is taught as an extension of these: the only new ingredient is "look at the sign of the second derivative at an extremum".

## Why it works

1. **Regular interior maximum.** If $u$ has a maximum at an interior point $x_0$ and the Hessian there is negative definite or at least each pure second derivative is $\le0$, then $\partial_x^2u\le0$ and $\partial_y^2u\le0$ at $x_0$, so $\Delta u(x_0)\le0$. If $f>0$ strictly this contradicts $\Delta u=f$. The notes say "more care" is needed for irregular maxima with both second derivatives $0$ (sources/18.303/github-2023/lecture_notes/lecture_8.pdf#p2).
2. **Removing "irregular" (taught directly).** For $f\ge0$ replace $u$ by $v_\epsilon=u+\epsilon|x|^2$. Then $\Delta v_\epsilon=f+2n\epsilon>0$ strictly, so by step 1 $\max v_\epsilon$ is on $\partial\Omega$; let $\epsilon\to0$ ($\Omega$ bounded).
3. **Mean value from the Poisson kernel.** At the centre of the circle the kernel is identically 1, giving the average formula above. Consequence (the notes state only "maximum and minimum values of the solution are obtained on the boundary"; the rest is taught directly): if a harmonic $u\le M$ attains $M$ at an interior $x_0$, the average of $u$ on every circle around $x_0$ equals $M$, so by continuity $u\equiv M$ on each such circle, hence on the whole disk; spreading this over $\Omega$ gives the strong form (only constants attain an interior extremum), and then the weak form.
4. **Discrete version (taught directly, derived here).** With the 5-point Laplacian on a grid, $\frac1{h^2}\big(U_{j+1,k}+U_{j-1,k}+U_{j,k+1}+U_{j,k-1}-4U_{jk}\big)=F_{jk}\ge0$ means $U_{jk}\le\frac14\sum_{\text{nbrs}}U$. At an interior maximum all four neighbours are $\le U_{jk}$, so equality holds and all four equal $U_{jk}$; repeating along a path of grid points reaches the boundary, so the maximum value is also attained on the boundary. In 1D this is just "$U_{i+1}-2U_i+U_{i-1}\ge0$ means $U$ is convex".
5. **Positivity of the inverse (M-matrices).** $A=-\Delta_h$ is real symmetric positive definite with off-diagonal entries $\le0$ (the $-1,2,-1$ rows); SGJ calls this a Stieltjes matrix and states without proof that such matrices have inverses with nonnegative entries (sources/18.303/reciprocity.pdf#p2, footnotes 2-3). A short argument for the model problem (taught directly): write $A=D(I-N)$ with $D$ the diagonal and $N=I-D^{-1}A\ge0$ entrywise (the Jacobi iteration matrix); if $\rho(N)<1$ then $A^{-1}=\sum_{k\ge0}N^kD^{-1}\ge0$ entrywise. This is the same Neumann series as in [[integral-equations-born-series]] and the Jacobi iteration of [[stationary-iterations-splitting]].
6. **Random-walk view (taught directly).** Discrete harmonic means $U_i=$ average of the neighbours, so $U(X_t)$ is a martingale for the simple random walk; at the exit time $\tau$ from the grid, optional stopping gives $U(x)=\mathbb E_x[g(X_\tau)]\le\max g$. This is the maximum principle again, and the bridge to [[optional-stopping]] and [[markov-chain-basics]]. The continuum statement $u(x)=\mathbb E_x[g(B_\tau)]$ for Brownian motion is the same idea.

**Worked example (1D, the HW2 observation).** $u''=2$ on $(0,1)$, $u(0)=u(1)=1$. Then $u=x^2-x+1$; $f=2>0$ so the maximum is on the boundary ($u=1$ at both ends) while the minimum $u(\tfrac12)=\tfrac34$ is interior, which is allowed: the minimum principle needs $f\le0$. A sign-changing right-hand side gives no such guarantee.

## Variants and scaling up

- **Comparison and uniqueness (taught directly).** If $\Delta u_1=f_1\le f_2=\Delta u_2$ and $u_1\ge u_2$ on $\partial\Omega$, then $u_1\ge u_2$ in $\Omega$: $w=u_1-u_2$ has $\Delta w=f_1-f_2\le0$ and $w\ge0$ on $\partial\Omega$, so the minimum principle gives $w\ge0$. With $f_1=f_2$ and equal boundary data both inequalities apply and $u_1=u_2$: uniqueness of the Dirichlet problem, a second proof beside the energy argument of [[pde-operators-as-linear-algebra]].
- **Lower-order terms.** First-order terms $b\cdot\nabla u$ are allowed (the notes' $L$). A zeroth-order term must have the sign that makes the operator definite ($-\Delta+p$ with $p\ge0$); with the opposite sign it fails: $u=\sin\pi x\sin\pi y$ solves $\Delta u+2\pi^2u=0$ on the unit square with $u=0$ on the boundary but has an interior maximum (taught directly).
- **Neumann and exterior problems.** The extremum principle is used with other boundary data when the explicit solution makes it visible: the 2023 midterm's exterior problem has $u=-\sin\theta/r$ with extremes on $r=1$.
- **Time-dependent (taught directly; U10 contribution).** For the explicit heat scheme $u_j^{n+1}=(1-2\mu)u_j^n+\mu(u_{j+1}^n+u_{j-1}^n)$ the new value is a convex combination of old values iff $\mu\le\frac12$, so $\max|u|$ cannot grow: max-norm stability by the discrete maximum principle ([[fd-stability-von-neumann]] gets the same condition from Fourier modes).
- **Positivity of $G$.** For real positive-definite second-order elliptic operators one can often show $G(x,x')>0$ inside (with $G=0$ on a Dirichlet boundary), with pathological counterexamples; the matrix analogue is the Stieltjes statement above (sources/18.303/reciprocity.pdf#p2).

Note (scope): the maximum principle bounds $u$ pointwise by boundary data (an $L^\infty$ statement). The energy identity of [[pde-operators-as-linear-algebra]] bounds $L^2$ norms; the two are complementary, and neither implies the other.

## Recognition

- "Where is the maximum/minimum of the solution?" without solving, for $\Delta u=f$ with a sign on $f$.
- A grid problem with a 5-point or 3-point stencil and the question "can the numerical solution overshoot?".
- A positivity question about a Green's function or an inverse matrix with $-1,2,-1$ structure.
- A scheme whose update is an average (convex combination) of old values.
- Be wary when $f$ changes sign or when the PDE has a Helmholtz-type $+\lambda u$ term.

## Applications

- Mean value from the Poisson kernel; weak/strong max and min principles; the second-derivative argument at a regular maximum (sources/18.303/github-2023/lecture_notes/lecture_8.pdf#p1-p3) [2023 lecture].
- [pset] **2023 HW2 P2(d)**: FD Poisson with $f=5e^{-10(x^2+y^2)}>0$ and nonhomogeneous Dirichlet data: expect the maximum ($u=1$) on the boundary; an interior local minimum near the centre is allowed (sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p6-p7) [official solution exists].
- [exam] **2023 midterm P1(d)**: which right-hand side forces the maximum onto the boundary for Poisson on the unit square: key (i) $\Delta u=e^{-(x+y)^2}$ and (iii) $\Delta u=\cos^2(\pi xy)$, both $\ge0$; not (ii) $\sin(\pi xy)$, which changes sign (the key is the blue underlining on the rendered page) (sources/18.303/github-2023/midterm/midterm_soln.pdf#p1) [official solution exists].
- [exam] **2023 midterm P3(c)**: exterior Laplace problem, solution $u=-\sin\theta/r$; maximum $1$ at $\theta=3\pi/2$ and minimum $-1$ at $\theta=\pi/2$, both on $r=1$ (sources/18.303/github-2023/midterm/midterm_soln.pdf#p7; the solution itself on #p6) [official solution exists].
- [exam] **2023 practice midterm P2(c)**: $\Delta u=0$ on the unit disk with $\partial_ru(1,\theta)=\cos\theta$; extremes on the unit circle. Solving directly, $u=r\cos\theta+C$, so the maximum $C+1$ is at $\theta=0$ and the minimum $C-1$ at $\theta=\pi$ (sources/18.303/github-2023/supp_material/practice_midterm.pdf#p1) [no solution posted; computed here, taught directly].
- Positivity of $G$ and nonnegative inverses of Stieltjes/M-matrices (sources/18.303/reciprocity.pdf#p2 and footnotes 2-3).
- Bridge: the random-walk representation $u(x)=\mathbb E_x[g(X_\tau)]$ links to [[optional-stopping]] (harmonic function along a random walk) and [[markov-chain-basics]] (hitting distributions). LeVeque 2007 §2.11 uses discrete Green's functions for max-norm stability (optional depth: LeVeque, not opened).

## Facets

- statement
- derivation
- recognition
- applications
- interior-max-second-derivative
- subharmonic-max-on-boundary
- mean-value-property
- weak-vs-strong
- uniqueness-of-dirichlet-problem
- comparison-principle
- discrete-max-principle
- m-matrix-nonnegative-inverse
- random-walk-representation

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
