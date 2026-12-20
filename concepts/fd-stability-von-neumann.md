---
id: fd-stability-von-neumann
title: Consistency + stability = convergence: Lax equivalence, von Neumann analysis, CFL
areas: [18.303]
prereqs: [ode-stability-regions-stiffness, discrete-laplacian-spectrum, finite-difference-operators, method-of-characteristics]
confusable: [ode-stability-regions-stiffness, discrete-laplacian-spectrum, finite-difference-operators]
shares_idea: [gd-quadratic-stability, proximal-point-resolvent, edge-of-stability-central-flows, symmetry-simultaneous-eigenfunctions, fft-dft, maximum-principle, eigenvalue-perturbation-nonnormality, multigrid-two-grid, pinn-error-analysis, pseudo-transient-continuation]
sources: [sources/18.303/Lecture21.pdf#p1, sources/18.303/Lecture21.pdf#p2, sources/18.303/Lecture22.pdf#p1, sources/18.303/Lecture22.pdf#p2, sources/18.303/Lecture24.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p5, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p6, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p7, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p8, sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p5, sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p6, sources/18.303/github-2023/problem_sets/hw4.pdf#p1, sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell8, sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell11, sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell12, sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell16, https://github.com/mitmath/18303/blob/fall16/pset8-f16.pdf#p1, https://github.com/mitmath/18303/blob/spring19/lecture_notes/5_finite_difference_solving.pdf#p2, https://github.com/mitmath/18303/blob/spring19/lecture_notes/5_finite_difference_solving.pdf#p3, https://github.com/mitmath/18303/blob/spring19/lecture_notes/5_finite_difference_solving.pdf#p4, https://github.com/mitmath/18303/blob/spring19/lecture_notes/5_finite_difference_solving.pdf#p5, https://github.com/mitmath/18303/blob/spring19/lecture_notes/7_advection.pdf#p1, https://github.com/mitmath/18303/blob/spring19/lecture_notes/7_advection.pdf#p2, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell48, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2s.ipynb#cell57, sources/sciml/pbdl-book/diffphys.md#introducing-a-specific-advection-scheme, sources/sciml/pbdl-book/diffphys-examples.md#recurrent-evaluation, sources/sciml/aise-slides/AISE25Lect1.pdf#p30, sources/sciml/aise-slides/AISE25Lect1.pdf#p32]
---

## Statement

The move: to decide whether a finite-difference scheme for a linear initial-value problem converges, **check consistency** (Taylor-expand the local truncation error), **prove stability**, and invoke the **Lax equivalence theorem**. To prove stability on an infinite (or periodic) constant-coefficient grid, **insert one Fourier mode** $u^n_m=G^ne^{ikm}$: it is an eigenvector of every translation-invariant stencil, so the scheme reduces to a scalar amplification factor $G(k)$, and stability is $|G(k)|\le1$ for all $k\in[-\pi,\pi]$ (more precisely $\le1+O(\Delta t)$ when the PDE itself may grow). Cross-check with **CFL**: the scheme's numerical domain of dependence must contain the PDE's.

Definitions (sources/18.303/Lecture21.pdf#p1-p2), for $\hat Au=\partial u/\partial t$:
- **Well posed**: $u(x,t)$ finite for every finite $t$ and every initial condition (exponential growth allowed).
- **Consistent**: the discrete equations tend to the PDE as $\Delta x,\Delta t\to0$; if the **local truncation error** goes to zero like $\Delta x^a$ and $\Delta t^b$, the scheme is "$a$-th order in space and $b$-th order in time".
- **Stable**: $u^{t/\Delta t}$ does not blow up as $\Delta t,\Delta x\to0$; **conditionally** if only for some relation between $\Delta t$ and $\Delta x$ (or $A$), **unconditionally** if for all $\Delta t$.
- **Convergent**: $u^{t/\Delta t}\to u(x,t)$ as $\Delta x,\Delta t\to0$.
- **Lax equivalence** (stated without proof in 18.303): for a consistent discretization of a well-posed linear IVP, stable $\iff$ convergent. "If you run it and it doesn't blow up, you know it must be converging."

The von Neumann engine (sources/18.303/Lecture22.pdf#p1):
$$\frac{e^{ik(m+1)}-2e^{ikm}+e^{ik(m-1)}}{\Delta x^2}=-\frac{4\sin^2(k/2)}{\Delta x^2}e^{ikm}\quad\Longrightarrow\quad\boxed{G_{FTCS}(k)=1-4\mu\sin^2\tfrac k2,\qquad|G|\le1\ \forall k\iff\mu=\frac{\Delta t}{\Delta x^2}\le\frac12}$$
with the worst mode $k=\pi$, $u_m=(-1)^m$. In $d$ dimensions the bound shrinks by the factor $d$.

CFL for a stencil reaching one cell: $|c|\Delta t\le\Delta x$ ($|\sigma|\le1$, $\sigma=c\Delta t/\Delta x$); **necessary, not sufficient**.

Read it as: Lax turns "does it converge?" into "does it blow up?"; von Neumann answers "does it blow up?" exactly in the one case where the eigenvectors are known (Fourier modes), so the question becomes "is $|G(k)|\le1$ for every wavenumber the grid can carry?"

## Why it works

1. **Fourier modes are eigenvectors** of any constant-coefficient stencil on $\mathbb Z$, because the stencil commutes with the shift $m\to m+1$ ([[symmetry-simultaneous-eigenfunctions]]). For $D_2$: $e^{ik}-2+e^{-ik}=2\cos k-2=-4\sin^2(k/2)$, so $\lambda(k)=-4\sin^2(k/2)/\Delta x^2$, maximal $|\lambda|=4/\Delta x^2$ at $k=\pi$ ([[discrete-laplacian-spectrum]]).
2. **Plug into the stepper.** FTCS ($u_t=u_{xx}$, forward Euler in time) multiplies the mode by $1+\Delta t\lambda(k)=1-4\mu\sin^2(k/2)$. This is the FE region test of [[ode-stability-regions-stiffness]] with the eigenvalues now known: $-1\le1-4\mu\sin^2(k/2)$ for all $k$ iff $4\mu\le2$. Hence $\Delta t<\Delta x^2/2$ (Lecture22.pdf#p1).
3. **Necessary and sufficient on $\mathbb Z$.** Any polynomially bounded initial condition is a superposition of $e^{ikm}$ (a discrete-"time" Fourier transform, a "reverse Fourier series"), and $k$, $k+2\pi$ give the same grid function (aliasing), so $k\in[-\pi,\pi]$ suffices (Lecture22.pdf#p1; [[fft-dft]] for the finite periodic version).
4. **Dimensions.** In 2D with $\Delta x=\Delta y$, $\lambda=-4[\sin^2(k_x/2)+\sin^2(k_y/2)]/\Delta x^2$, max $8/\Delta x^2$, so $\Delta t\le\Delta x^2/4$: "decreased proportional to the number of dimensions" (Lecture22.pdf#p1). Consequence: refining $\Delta x$ forces refining $\Delta t$ in an explicit scheme.
5. **Consistency by Taylor** (taught directly). For FTCS, $\frac{u(t+\Delta t)-u(t)}{\Delta t}-\frac{u_{m+1}-2u_m+u_{m-1}}{\Delta x^2}-(u_t-u_{xx})=\frac{\Delta t}2u_{tt}-\frac{\Delta x^2}{12}u_{xxxx}+\dots$: first order in time, second in space.
6. **Why stability + consistency gives convergence** (the easy direction of Lax-Richtmyer; optional depth: LeVeque, *FD Methods for ODEs and PDEs* ch. 9, Strang CSE ch. 6; revisited in 18.336). The exact solution satisfies the scheme up to the truncation error, so the error obeys $e^{n+1}=Be^n+\Delta t\,\tau^n$ (S19 writes it out for FTCS: $e^{n+1}_i=e^n_i+\mu(e^n_{i+1}-2e^n_i+e^n_{i-1})+\Delta t\tau^n_i$ [other semester], https://github.com/mitmath/18303/blob/spring19/lecture_notes/5_finite_difference_solving.pdf#p2-p3). Unrolling,
$$e^n=B^ne^0+\Delta t\sum_{j<n}B^{n-1-j}\tau^j\ \Rightarrow\ \|e^n\|\le C_T\big(\|e^0\|+T\max_j\|\tau^j\|\big)$$
whenever the scheme is **power-bounded**, $\|B^j\|\le C_T$ for $j\Delta t\le T$ (this is what "stable" means). So global error $=O(\Delta t^b+\Delta x^a)$, the local order.
7. **CFL** [other semester] (sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p6-p7). For $u_t=cu_x$ the solution is $u(x,t)=g(x+ct)$ ([[method-of-characteristics]]): $u(x_m,t_n)$ depends only on $g$ at $x_m+ct_n$. A stencil using $u_m,u_{m+1}$ makes $u^n_m$ depend only on data in $[x_m,x_m+n\Delta x]$. If $c\,n\Delta t>n\Delta x$, changing $g$ near the true foot changes $u$ but not $u^n_m$, so convergence is impossible; hence $\sigma\le1$ is necessary.

## Variants and scaling up

- **Transport, upwind** [other semester] (2014 has no transport FD): $u_t=cu_x$, FE + forward difference: $G=1-\sigma(1-e^{ik})$, a circle of centre $1-\sigma$ and radius $\sigma$, so stable iff $0<\sigma\le1$; differencing the wrong way is unstable (sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p4-p6). S19: $|G|^2=1-2\sigma(1-\sigma)(1-\cos k)$ (https://github.com/mitmath/18303/blob/spring19/lecture_notes/7_advection.pdf#p1-p2).
- **CFL is not sufficient**: centred FTCS transport satisfies CFL but $|G|^2=1+\sigma^2\sin^2k>1$ (sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p6, citing Olver p. 199).
- **Numerical diffusion** [other semester]: for $\sigma<1$ upwind has $|G(k)|<1$ for $k\ne0$; at $\sigma=1$ the update matrix is unitary and the norm is conserved, like the PDE (that it is then the exact shift $u_m\leftarrow u_{m+1}$ is an observation added here) (lecture_18.pdf#p8; lecture_19.pdf#p1-p2; fd_stability.ipynb#cell8-cell11 at $\sigma=1$). The modified equation $u_t=cu_x+\frac{c\Delta x}2(1-\sigma)u_{xx}$ explains it (optional depth: LeVeque ch. 10; revisited in 18.336).
- **Lax-Wendroff** (derived by Taylor expansion with $u_{tt}=c^2u_{xx}$; computed here for 2023 HW4 P1(b-d), no posted solution): $G=1+i\sigma\sin k-\sigma^2(1-\cos k)$, $|G|^2=1-\sigma^2(1-\sigma^2)(1-\cos k)^2$, so $|\sigma|\le1$; second order, less smearing than upwind.
- **Max-norm route** [other semester]: for $\mu\le\frac12$, FTCS is the convex combination $(1-2\mu)u_m+\mu(u_{m+1}+u_{m-1})$, so $\|u^{n+1}\|_\infty\le\|u^n\|_\infty$: a discrete [[maximum-principle]] (https://github.com/mitmath/18303/blob/spring19/lecture_notes/5_finite_difference_solving.pdf#p3).
- **Implicit symbols** [other semester]: BTCS $G=1/(1+4\mu\sin^2\frac k2)$, CN $G=\frac{2-4\mu\sin^2(k/2)}{2+4\mu\sin^2(k/2)}$, both $\le1$ for all $\mu$ (S19 5_finite_difference_solving.pdf#p4-p5).
- **Boundaries and variable coefficients**: von Neumann is then "at best a necessary condition"; in practice it works well, with $\Delta t$ taken a bit below the bound (Lecture22.pdf#p1). With boundaries the update can be non-normal, and eigenvalues alone can then mislead: the Dirichlet transport Jordan block blows up at $\sigma=1.5$ although its eigenvalues allow $\sigma\le2$, and CFL ($\sigma\le1$) predicts it ([[eigenvalue-perturbation-nonnormality]]; lecture_19.pdf#p2-p5).
- **Wave equations**: leapfrog's von Neumann analysis gives the numerical dispersion relation and CFL $\sigma\le1$ (the only CFL in 2014, Lecture24.pdf#p1): [[staggered-leapfrog-scheme]].
- **Local Fourier (smoothing) analysis** in multigrid is the same computation for a relaxation sweep (taught directly): damped Jacobi on $-D_2$ multiplies mode $k$ by $1-2\omega\sin^2(k/2)$; with $\omega=\frac23$ every $k\in[\pi/2,\pi]$ is damped by at least a factor 3 ([[multigrid-two-grid]]).

## Recognition

- A new explicit scheme and the question "what $\Delta t$?" on a uniform grid: plug in $G^ne^{ikm}$, find the worst $k$ (usually $\pi$ or $0$).
- "Does it converge?": consistency (Taylor) + stability (von Neumann or energy) + Lax.
- Hyperbolic problem with an explicit stencil: check CFL first (cheap necessary condition), then von Neumann.
- Upwind smearing, wiggles, or growth only at the grid scale: look at $|G(k)|$ near $k=\pi$.
- Eigenvalue/von Neumann test passes but runs blow up near a boundary: non-normality; use CFL or energy arguments.

## Applications

- **Heat FTCS**: $\lambda(k)=-4\sin^2(k/2)/\Delta x^2$, $\Delta t<\Delta x^2/2$, necessary and sufficient on $\mathbb Z$; aliasing; 2D halves the bound (sources/18.303/Lecture22.pdf#p1). Worked: $\gamma=0.1$, $\Delta x=0.02$ gives $\Delta t\le\Delta x^2/(2\gamma)=0.002$ (sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p1-p4).
- **Error balancing**: explicit diffusion ties $\Delta t\propto\Delta x^2$, so first-order time and second-order space errors are comparable; implicit BE does not, hence CN (sources/18.303/Lecture21.pdf#p2).
- **Worked transport check** (taught directly): upwind at $\sigma=\frac12$ has $G(\pi)=1-\frac12\cdot2=0$ (the sawtooth is wiped out in one step, pure numerical diffusion); centred FTCS at $\sigma=\frac12$, $k=\pi/2$ has $|G|^2=1.25$ (grows 12% per step in amplitude).
- **2023 HW4 P1(a)** [pset, other semester, no posted solution]: CFL holds for centred FTCS transport, which is still unstable (sources/18.303/github-2023/problem_sets/hw4.pdf#p1).
- **2023 HW4 P1(b-d)** [pset, other semester, no posted solution]: derive Lax-Wendroff, $|G|^2=1-\sigma^2(1-\sigma^2)(1-\cos k)^2$, compare numerical diffusion with upwind (computed here) (sources/18.303/github-2023/problem_sets/hw4.pdf#p1).
- **2016 pset 8 P1(b)** [pset, other semester, no posted solution]: Schrödinger $u_t=iu_{xx}$ with real and imaginary parts staggered in time: per mode $G^2-(2-(\Delta t\,s_k)^2)G+1=0$, $s_k=4\sin^2(k/2)/\Delta x^2$, stable iff $\Delta t\le\Delta x^2/2$ (computed here) (https://github.com/mitmath/18303/blob/fall16/pset8-f16.pdf#p1).
- **Dirichlet transport demo** [other semester]: eigenvalues predict $0<\sigma\le2$; run at $\sigma=2$ blows up; CFL explains (sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell12-cell16; lecture_19.pdf#p4-p5).
- **GD = explicit heat stepping** (U05, U07, U08 contributions): GD on the discrete Dirichlet energy is FTCS, and $\eta<2/\lambda_{max}$ is $\Delta t\le\Delta x^2/2$; proximal point is BTCS with $1/(1+h\lambda)$ (sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p2; [[gd-quadratic-stability]], [[proximal-point-resolvent]]; region view in [[ode-stability-regions-stiffness]]). Edge of stability is GD running past this linear limit and being stabilized nonlinearly ([[edge-of-stability-central-flows]]).
- **Work-precision counting** (sources/sciml/aise-slides/AISE25Lect1.pdf#p30, #p32): explicit heat $v^{n+1}_j=(1-2\lambda)v^n_j+\lambda(v^n_{j-1}+v^n_{j+1})$, $\lambda=\Delta t/\Delta x^2$; the step limit $\Delta t\sim\Delta x^2$ makes the cost $\sim\Delta x^{-(d+2)}\sim\mathcal E^{-(d+2)/2}$ for error $\mathcal E\sim\Delta x^2$, the course's motivation for surrogates (the slide calls the step limit "CFL"); reading consistency + stability = convergence as the template for [[pinn-error-analysis]] is an analogy added here (taught directly).
- **Differentiable physics** (PBDL): a first-order upwind advection step is the worked differentiable operator (sources/sciml/pbdl-book/diffphys.md#introducing-a-specific-advection-scheme); error modes "with eigenvalues larger than one in the Jacobian" grow over rollouts, hence unrolled training (sources/sciml/pbdl-book/diffphys-examples.md#recurrent-evaluation).
- **Pseudo-transient continuation**: Kelley's $\delta_0=.01$ and mesh width $\delta_x=1/64$ "are not independent": the linearly implicit (Rosenbrock) step is limited by the mesh like an explicit scheme (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell48; project "How does $\delta_0$ depend on $\delta_x$?", SIAMFANLCh2s.ipynb#cell57; [[pseudo-transient-continuation]]).

Note (errata): [other semester] F23 lecture_17.pdf#p5 writes $-4\sin^2(\pi k/2)$ for $-4\sin^2(\pi k/n)$; F23 lecture_17.pdf#p1 writes $\partial_xu$ for $\partial_x^2u$ in the stencil line; fd_stability.ipynb's transport cells (#cell8, #cell12) and wave cell (#cell17) say "diffusivity constant γ"; S19 7_advection.pdf#p2 writes the interpolant's $x^2$ coefficient as $(u_3-2u_2-u_1)/2\Delta x^2$ (should be $+u_1$) and labels as $|G|$ what is $|G|^2$; S19 5_finite_difference_solving.pdf#p4 writes $\frac{u(t)+u(t+\Delta t)}{2\Delta t}$ for $\frac{u(t)+u(t+\Delta t)}2$.

## Facets

- statement
- derivation
- recognition
- applications
- well-posed-consistent-stable-convergent-defs
- local-truncation-error
- order-in-space-and-time
- lax-equivalence
- lax-richtmyer-error-recursion
- power-boundedness
- fourier-mode-ansatz
- symbol-of-D2
- worst-mode-sawtooth
- aliasing
- dimension-factor
- refine-dx-refine-dt
- max-norm-convex-combination
- upwind-direction
- cfl-domain-of-dependence
- cfl-necessary-not-sufficient
- ftcs-transport-unstable
- lax-wendroff
- numerical-diffusion
- modified-equation
- necessary-only-with-boundaries
- local-fourier-smoothing-analysis
- work-precision-counting

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
