---
id: discrete-laplacian-spectrum
title: Exact spectrum of the finite-difference Laplacian and what it controls
areas: [18.303]
prereqs: [finite-difference-operators, pde-operators-as-linear-algebra, eigenfunction-expansion, kronecker-sum-separable-operators]
confusable: [fd-stability-von-neumann, spectral-bias]
shares_idea: [dirichlet-form-poincare, poincare-friedrichs-coercivity, stationary-iterations-splitting, conjugate-gradient, multigrid-two-grid, gd-quadratic-stability, fft-dft, min-max-rayleigh, proximal-point-resolvent, ode-stability-regions-stiffness, pinn-operator-preconditioning, conditioning-condition-number]
sources: [sources/18.303/Lecture3.pdf#p1, sources/18.303/Lecture6.pdf#p1, sources/18.303/Lec6.pdf#p4, sources/18.303/Lecture11.pdf#p1, sources/18.303/Lecture12.pdf#p1, sources/18.303/Lecture21.pdf#p2, sources/18.303/Lecture22.pdf#p1, sources/18.303/Lecture22.pdf#p2, sources/18.303/github-fall14/lecture-3.ipynb#cell1-cell14, sources/18.303/github-fall14/lecture-10.ipynb#cell6-cell26, sources/18.303/pset2sol.pdf#p2, sources/18.303/pset2sol.pdf#p4, sources/18.303/pset4.pdf#p1, sources/18.303/pset4.pdf#p2, sources/18.303/pset4sol.pdf#p3, sources/18.303/pset4sol.pdf#p4, sources/18.303/github-fall14/pset4-f14.ipynb#cell6-cell15, sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p5, sources/6.7720/lec17.pdf#p2, sources/6.7720/lec20.pdf#p3, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p2, sources/18.335/lec26.pdf#p3, sources/18.335/lec39.pdf#p5, sources/C6.4/farrell-notes.pdf, https://math.mit.edu/classes/18.086/2006/am35.pdf]
---

## Statement

The move: treat the finite-difference Laplacian as an **exactly diagonalizable matrix**. Its eigenvectors are the continuous eigenfunctions sampled on the grid (sines for Dirichlet, cosines for Neumann, $e^{ikx}$ for periodic, products in 2D), and every eigenvalue has the form $4\sin^2(\theta/2)/\Delta x^2$. From that one formula read off: accuracy of each mode, definiteness, the discrete Poincaré constant, the condition number, the explicit time-step limit, and the convergence rates of Jacobi, gradient descent and CG.

Engine (1D Dirichlet). $K=D^TD=\frac1{\Delta x^2}\mathrm{tridiag}(-1,2,-1)$ of size $N$, $\Delta x=L/(N+1)$; SGJ discretizes $+d^2/dx^2$ as $A=-K$. Then $(u_n)_m=\sin\frac{n\pi m}{N+1}$, $n=1,\dots,N$, and
$$\boxed{\lambda_n(K)=\frac{4}{\Delta x^2}\sin^2\frac{n\pi\Delta x}{2L}=\Big(\frac{n\pi}{L}\Big)^2\Big[1-\frac1{12}\Big(\frac{n\pi\Delta x}{L}\Big)^2+O(\Delta x^4)\Big]}$$
Consequences: $\lambda_1\to\pi^2/L^2$ with $O(\Delta x^2)$ error, and the error grows with $n$; every discrete eigenvalue is **below** the continuous one; $\lambda_N\approx4/\Delta x^2$ (the sawtooth mode $(-1)^m$-like); $\kappa(K)=\cot^2\frac{\pi\Delta x}{2L}\approx\big(\frac{2L}{\pi\Delta x}\big)^2$; and the discrete energy satisfies
$$u^TKu=\|Du\|^2=\sum_m\frac{(u_{m+1}-u_m)^2}{\Delta x^2}\ \ge\ \lambda_1\|u\|^2\ \ge\ \frac4{L^2}\|u\|^2\quad\text{uniformly in }\Delta x.$$

Read it as: the grid sees each Fourier mode through the "symbol" $4\sin^2(\theta/2)/\Delta x^2$ instead of $k^2$. Smooth modes ($\theta\ll1$) are reproduced to second order; the grid cannot oscillate faster than the sawtooth, which caps $\lambda$ at $4/\Delta x^2$. Every iteration or time-stepper whose behaviour depends on $\lambda_{min}$ and $\lambda_{max}$ of the Laplacian is governed by this one formula.

(The closed form is taught directly: SGJ never writes the Dirichlet formula in lectures 1-20; it is confirmed by the spring example, the notebook, and the infinite-grid symbol of sources/18.303/Lecture22.pdf#p1. Optional depth: LeVeque, *Finite Difference Methods for ODEs and PDEs* (2007) §2.10, $\lambda_p=\frac2{h^2}(\cos p\pi h-1)$ for the matrix $-K$; Strang, *CSE* §3.5, https://math.mit.edu/classes/18.086/2006/am35.pdf, not locally verified.)

## Why it works

1. **Sampled sines are eigenvectors** (taught directly). Let $\theta=\frac{n\pi}{N+1}=\frac{n\pi\Delta x}L$ and $u_m=\sin m\theta$. The identity $\sin(m+1)\theta+\sin(m-1)\theta=2\sin m\theta\cos\theta$ gives $(Ku)_m=\frac{-u_{m-1}+2u_m-u_{m+1}}{\Delta x^2}=\frac{2-2\cos\theta}{\Delta x^2}u_m=\frac{4\sin^2(\theta/2)}{\Delta x^2}u_m$.
2. **The boundary rows are automatic.** The first and last rows are the interior formula with $u_0=u_{N+1}=0$, and $\sin0=\sin n\pi=0$. This is why the Dirichlet choice $\theta=n\pi/(N+1)$ works; it gives $N$ distinct eigenvalues ($n=1..N$), so this is the whole spectrum.
3. **Accuracy.** $\sin^2x=x^2-x^4/3+\dots$ with $x=\theta/2$ gives the bracket in the box; the relative error is $-\theta^2/12$: second order, small for smooth modes, $O(1)$ for $n\sim N$ (sources/18.303/github-fall14/lecture-3.ipynb#cell9-cell10 shows the error shrinking $\times\frac14$ per doubling of $N$ and growing with $n$).
4. **Extremes.** $\lambda_1=\frac4{\Delta x^2}\sin^2\frac{\pi\Delta x}{2L}$; $\lambda_N=\frac4{\Delta x^2}\cos^2\frac{\pi\Delta x}{2L}$ (since $\frac{N\pi}{2(N+1)}=\frac\pi2-\frac{\pi\Delta x}{2L}$), so $\kappa=\lambda_N/\lambda_1=\cot^2\frac{\pi\Delta x}{2L}$.
5. **Uniform discrete Poincaré.** $\frac{\pi\Delta x}{2L}\le\frac\pi2$ and $\sin x\ge\frac{2x}\pi$ on $[0,\frac\pi2]$ give $\lambda_1\ge\frac4{\Delta x^2}\big(\frac{\Delta x}{L}\big)^2=\frac4{L^2}$, independent of the grid. Combined with $u^TKu=\|Du\|^2$ ([[pde-operators-as-linear-algebra]]) and min-max ([[min-max-rayleigh]]) this is $\|Du\|^2\ge\frac4{L^2}\|u\|^2$; it is what makes $\|K^{-1}\|_2=1/\lambda_1$ bounded as $\Delta x\to0$ (BVP stability; optional depth: LeVeque 2007 §2.10).
6. **Neumann and periodic** (taught directly). Cell-centred Neumann $DD^T$ (pset 2 P3): reflect across the boundary ($u_0=u_1$), and $v_j=\cos\frac{k\pi(j-\frac12)}N$ satisfy the end rows too (e.g. $v_1-v_2=(2-2\cos\frac{k\pi}N)v_1$), giving $\lambda_k=\frac4{\Delta x^2}\sin^2\frac{k\pi}{2N}$, $k=0..N-1$, with $k=0$ the constant null vector (conserved total heat). Periodic: the matrix is circulant, eigenvectors $e^{2\pi ikj/N}$, $\lambda_k=\frac4{\Delta x^2}\sin^2\frac{\pi k}N$; on an infinite grid the same symbol $-4\sin^2(k/2)/\Delta x^2$ is U10's von Neumann analysis (sources/18.303/Lecture22.pdf#p1).
7. **2D.** $K_{2D}=I_y\otimes K_x+K_y\otimes I_x$, so eigenvectors are products $u^y\otimes u^x$ and eigenvalues add, $\lambda=\lambda^x_i+\lambda^y_j$ ([[kronecker-sum-separable-operators]]).

**Worked example** (computed here): $L=1$, $N=3$ ($\Delta x=\frac14$). $\lambda_n=64\sin^2(n\pi/8)$: $\lambda_1=64(0.1464)=9.37$ vs $\pi^2=9.87$ (5% low); $\lambda_2=32$ vs $4\pi^2=39.5$ (19% low); $\lambda_3=54.6$ vs $9\pi^2=88.8$ (39% low). Eigenvectors $(\sin\frac\pi4,\sin\frac\pi2,\sin\frac{3\pi}4)\propto(1,\sqrt2,1)$, then $(1,0,-1)$, then $(1,-\sqrt2,1)$, the sawtooth. $\kappa=54.6/9.37=5.83=\cot^2(\pi/8)$. The same numbers are the spring chain's frequencies $\omega_n=2\sin(n\pi/8)\sqrt{k/m}=0.765,1.414,1.848\sqrt{k/m}$ (sources/18.303/Lec6.pdf#p4).

## Variants and scaling up

What the formula controls (each taught directly unless a pointer is given):
- **Explicit time-stepping**: forward Euler on $u_t=-Ku$ needs $\Delta t<2/\lambda_N\approx\Delta x^2/2$; SGJ gives only a "crude argument" that $\lambda_{max}\propto1/\Delta x^2$ ("the solution cannot oscillate faster than the grid", sources/18.303/Lecture21.pdf#p2); stiffness ratio $=\kappa\sim\Delta x^{-2}$ ([[ode-stability-regions-stiffness]], [[fd-stability-von-neumann]]).
- **Gradient descent** on $\frac12u^TKu-f^Tu$ is forward Euler on the heat flow: stable iff $\eta<2/\lambda_{max}\approx\Delta x^2/2$, error factor per step $\approx1-\eta\lambda_1$, so $O(\kappa)=O(N^2)$ iterations; the proximal-point/backward-Euler step is stable for every $\eta$ ([[gd-quadratic-stability]], [[proximal-point-resolvent]]; sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p2, contributed by U05/U07).
- **Jacobi**: iteration matrix $I-\frac{\Delta x^2}2K$ has eigenvalues $\cos\frac{n\pi\Delta x}L$, so $\rho=\cos\frac{\pi\Delta x}L\approx1-\frac{\pi^2\Delta x^2}{2L^2}$: $O(N^2)$ sweeps. Plain Jacobi barely damps the sawtooth either ($\cos\theta\approx-1$ for $n\approx N$); **weighted** Jacobi $1-\omega(1-\cos\theta)$ with $\omega=\frac23$ damps all modes with $\theta\ge\pi/2$ by at least a factor $3$ per sweep, which is the multigrid smoother ([[stationary-iterations-splitting]], [[multigrid-two-grid]]).
- **CG**: $O(\sqrt\kappa)=O(N)$ iterations on 1D Poisson ([[conjugate-gradient]], [[conditioning-condition-number]]).
- **Telling apart from spectral bias**: GD on this $K$ kills high frequencies first (they have large $\lambda$), while kernel/NTK regression fits low frequencies first ([[spectral-bias]]); the GOH17 "colorization" example (graph-Laplacian smoothing, https://distill.pub/2017/momentum/) is the Laplacian side (contributed by U08).
- **PINNs**: the symbol of $-d^2/dx^2$ is $k^2$, so a PINN's Gram matrix for Poisson is $\mathrm{diag}(k^4)$: residual-based training squares the condition number ($h^{-4}$ instead of $h^{-2}$) ([[pinn-operator-preconditioning]], contributed by U17).
- **Graph Laplacians / random walks**: $\Delta x^2K$ is the path-graph Laplacian with "killing" at both ends; $I-P$ "is sometimes called the Laplacian" (sources/6.7720/lec20.pdf#p3); eigenvalues of $I-P$ (taught directly): simple walk on the $n$-cycle $1-\cos(2\pi k/n)$, Glauber dynamics on the hypercube $\{\pm1\}^n$ $k/n$; $I-P_G=D^{-1}L_G$; gaps $\sim1/N^2$ ($2\pi^2/n^2$ on the cycle) explain slow mixing on paths and cycles ([[dirichlet-form-poincare]], contributed by U02).
- **FEM**: the uniform 1D P1 stiffness matrix is $\Delta x\times$ the FD Laplacian; the Galerkin eigenproblem is $Ax=\lambda Mx$ (C6.4 notes A.2.6, sources/C6.4/farrell-notes.pdf; contributed by U13).
- **Transforms**: the DFT diagonalizes periodic difference operators; the DST/DCT diagonalize the Dirichlet/Neumann ones (DST-1 = DFT of real odd-symmetric data, sources/18.335/lec39.pdf#p5; [[fft-dft]], contributed by U11).

## Recognition

- Any question about a 1D/2D FD Laplacian's eigenvalues, condition number, step-size limit, or iteration count.
- "Why does the error grow for high modes?" or "why is the top eigenvector a sawtooth?"
- A graph Laplacian on a path, cycle or grid (random walks, smoothing, GNN oversmoothing): same matrix up to scaling.
- A quadratic energy $\sum(u_{m+1}-u_m)^2$ and a request for its smallest/largest curvature.

## Applications

- **Notebook check** ($N=200$, $L=1$): relative eigenvalue error vs $-(n\pi/L)^2$ shrinks $\times\frac14$ when $N$ doubles and grows with $n$ (#cell9-cell10); a large-$|\lambda|$ eigenvector (the notebook plots `X[:,2]`, the second-largest $|\lambda|$) alternates sign point to point, "nothing like a derivative" (#cell13-cell14) (sources/18.303/github-fall14/lecture-3.ipynb#cell5-cell14; sources/18.303/Lecture3.pdf#p1).
- **Spring chain $N=1,2,3$**: $\omega=\sqrt{2k/m}$; $\sqrt{k/m},\sqrt{3k/m}$; $0.765,1.414,1.848\sqrt{k/m}=2\sin(n\pi/8)\sqrt{k/m}$ (sources/18.303/Lec6.pdf#p4, sources/18.303/Lecture6.pdf#p1).
- [pset] **pset 2 P2(c)(ii,iii)**: variable-$c$ matrix $-D^TCD$: eigenvectors orthogonal to $10^{-16}$; the smallest $|\lambda|$ converges at second order (successive error ratios $\approx3.95,3.98$); official solution (sources/18.303/pset2sol.pdf#p2).
- [pset] **pset 2 P3**: Neumann (cell-centred) $-DD^T$: semidefinite, constant null vector = conserved total heat; eigenpairs above (formula taught directly); official solution (sources/18.303/pset2sol.pdf#p4).
- **Periodic and infinite grids**: circulant, Fourier eigenvectors; infinite-grid eigenvalues $-4\sin^2(k/2)/\Delta x^2$ with max at $k=\pi$ (sources/18.303/Lecture22.pdf#p1-p2); 2023: circulant eigenvalues $-2+2\cos(2\pi k/n)$ vs $-(\pi k)^2$ (sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p3-p5; contributed by U10).
- **2D box**: $\lambda=\lambda^x+\lambda^y$; the first modes roughly match the separable sines on the coarse $N_x=10$, $N_y=15$ grid (sources/18.303/Lecture11.pdf#p1, sources/18.303/Lecture12.pdf#p1); the notebook checks $\lambda_1$ against $(\pi/L_x)^2+(\pi/L_y)^2$ on $N_x=50$, $N_y=100$, $L_x=1$, $L_y=2$ (sources/18.303/github-fall14/lecture-10.ipynb#cell12-cell16).
- [pset] **pset 4 P3(d)**: FD Green's function of $-d^2/dx^2-\omega^2$ as $(D^TD-\omega^2I)\backslash d_k$ (sign care: $d^2/dx^2\approx-D^TD$); matches the exact $G$ well, worse at larger $\omega$ (more oscillation per $\Delta x$); at an exact eigenfrequency the exact $G$ blows up but the FD one stays finite, because the discrete eigenvalues are not exactly $(n\pi/L)^2$ (they are below); official solution (sources/18.303/pset4.pdf#p2, sources/18.303/pset4sol.pdf#p3-p4).
- [pset] **pset 4 P2(a)**: disk on a square grid: $\lambda_1$'s error only halves per doubling ($O(\Delta x)$) because the staircase boundary is misplaced by $O(\Delta x)$ (sources/18.303/pset4.pdf#p1; solved only in sources/18.303/github-fall14/pset4-f14.ipynb#cell6-cell15: ratios of successive errors $\approx\frac12$).
- **18.335**: Jacobi eigenvalues $\cos(k\pi h)$, CG count $O(N)$, smooth vs oscillatory modes; the periodic discrete Laplacian in the adjoint example (sources/18.335/lec26.pdf#p3-p5; contributed by U12).
- **Explicit Euler limit** from $\lambda_{max}$ (sources/18.303/Lecture21.pdf#p2) and GD step limit $h<2/\lambda_{max}$ becoming $\Delta t\le\Delta x^2/2$ (contributed by U05, U07).

Note (errata): sources/18.303/Lecture21.pdf#p2 says $\lambda_{max}$ is "proportional to Δx2" (it is $\propto1/\Delta x^2$). The U09 proposal said Jacobi "damps oscillatory modes fastest"; that holds for weighted Jacobi, not plain Jacobi (corrected above). Signs: SGJ's $A=-D^TD$ is negative-definite; the 2023 notes use $D_2=\mathrm{tridiag}(1,-2,1)/h^2$.

## Facets

- statement
- derivation
- recognition
- applications
- discrete-sine-eigenvectors
- sum-to-product-identity
- eigenvalue-4-sin-squared
- eigenvalue-error-grows-with-n
- discrete-below-continuous
- sawtooth-top-mode
- lambda-max-4-over-dx2
- condition-number-cot-squared
- discrete-energy-sum-of-squared-differences
- discrete-poincare-uniform-bound
- neumann-cosine-modes-zero-eigenvalue
- periodic-circulant-fourier
- kronecker-sum-2d-spectrum
- staircase-boundary-first-order
- mass-spring-normal-modes
- jacobi-rate-cos-pi-h
- weighted-jacobi-smoothing
- gd-step-limit-and-iteration-count
- cg-sqrt-kappa-count
- explicit-step-limit-from-lambda-max
- path-graph-laplacian-mixing
- opposite-ordering-vs-spectral-bias

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
