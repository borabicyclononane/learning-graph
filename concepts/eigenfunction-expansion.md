---
id: eigenfunction-expansion
title: Eigenfunction expansion: diagonalize, then treat the operator as a number (Poisson, heat, wave)
areas: [18.303]
prereqs: [pde-operators-as-linear-algebra]
confusable: [separation-of-variables, spectral-bias]
shares_idea: [fft-dft, spectral-bias, gd-quadratic-stability, fourier-neural-operator, galerkin-cea-quasioptimality, trapezoid-aliasing-chebyshev, hermite-gaussian-expansion, spectral-contraction, discrete-laplacian-spectrum, operator-learning-encode-reconstruct]
sources: [sources/18.303/Lecture2.pdf#p1, sources/18.303/Lecture4.pdf#p2, sources/18.303/Lecture5.pdf#p1, sources/18.303/Lecture6.pdf#p1, sources/18.303/Lecture8.pdf#p1, sources/18.303/Lecture10.pdf#p2, sources/18.303/sines.pdf#p1, sources/18.303/sines.pdf#p2, sources/18.303/sines.pdf#p3, sources/18.303/Lec6.pdf#p3, sources/18.303/Lec7.pdf#p5, sources/18.303/Lec7.pdf#p6, sources/18.303/pset1.pdf#p1, sources/18.303/pset1.pdf#p2, sources/18.303/pset1sol.pdf#p2, sources/18.303/pset1sol.pdf#p3, sources/18.303/pset1sol.pdf#p4, sources/18.303/pset3.pdf#p1, sources/18.303/pset3sol.pdf#p2, sources/18.303/pset4.pdf#p1, sources/18.303/pset4sol.pdf#p1, sources/18.303/reciprocity.pdf#p2, sources/18.303/github-fall14/lecture-2.ipynb#cell4-cell20, sources/18.303/github-fall14/lecture-3.ipynb#cell5-cell10, sources/18.303/github-2023/lecture_notes/lecture_5.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_5.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_5.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_5.pdf#p10, sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p5, sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p6, sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p5, sources/18.303/github-2023/lecture_notes/lecture_14.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_14.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_14.pdf#p3, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p1, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p2, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p3, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p4, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p5, sources/18.303/github-2023/problem_sets/hw3_soln.pdf#p2, sources/18.303/github-2023/problem_sets/hw3_soln.pdf#p3, sources/18.303/github-2023/midterm/midterm_soln.pdf#p1, sources/18.303/github-2023/midterm/midterm_soln.pdf#p8, sources/18.303/github-2023/midterm/midterm_soln.pdf#p9, sources/18.303/github-2023/supp_material/practice_midterm.pdf#p1, sources/18.335/lec33_2.pdf#p3]
---

## Statement

The move: once $\hat A$ is self-adjoint (so it has real eigenvalues and an orthonormal eigenbasis, completeness assumed), **expand the data and the unknown in that eigenbasis**. In those coordinates $\hat A$ is diagonal, so it acts on each coefficient as a number: **divide** by $\lambda_n$ (Poisson), **multiply** by $e^{\lambda_nt}$ (diffusion), by $\cos/\sin(\omega_nt)$ with $\omega_n=\sqrt{-\lambda_n}$ (waves). Then read the qualitative behaviour off the spectrum (smoothing, slowest mode, conservation, solvability) and the truncation accuracy off how fast the coefficients decay.

Setting (sources/18.303/Lecture2.pdf#p1, sources/18.303/Lec7.pdf#p5-p6): $\hat Au_n=\lambda_nu_n$, $\langle u_n,u_m\rangle=\delta_{nm}$, and every function of interest is $f=\sum_n\langle u_n,f\rangle u_n$. Then
$$\boxed{\hat A^{-1}f=\sum_n\frac{\langle u_n,f\rangle}{\lambda_n}u_n,\qquad e^{\hat At}f=\sum_ne^{\lambda_nt}\langle u_n,f\rangle u_n,\qquad u_{tt}=\hat Au:\ u=\sum_n\Big[\langle u_n,u_0\rangle\cos\omega_nt+\langle u_n,\dot u_0\rangle\frac{\sin\omega_nt}{\omega_n}\Big]u_n}$$
For $\hat A=d^2/dx^2$ on $[0,L]$ with Dirichlet BCs: $u_n\propto\sin(n\pi x/L)$, $\lambda_n=-(n\pi/L)^2$, and the sine-series coefficients are
$$\boxed{f(x)=\sum_{n\ge1}b_n\sin\frac{n\pi x}{L},\qquad b_m=\frac2L\int_0^Lf(x)\sin\frac{m\pi x}{L}\,dx}$$
If the $u_n$ are orthogonal but not normalized (weighted inner products, pset 4), use $\alpha_n=\langle u_n,f\rangle/\langle u_n,u_n\rangle$.

Read it as: a time-invariant self-adjoint $\hat A$ turns one PDE into infinitely many **independent scalar ODEs**, one per mode. Everything qualitative is a statement about the numbers $\lambda_n$: $\mathrm{Re}\,\lambda_n<0$ decays, $=0$ is conserved, $>0$ grows; large $|\lambda_n|$ (fast spatial oscillation) decays fastest under diffusion; $\lambda_n=0$ is a solvability condition for Poisson.

## Why it works

1. **Coefficients by orthogonality.** Take $\langle u_m,\cdot\rangle$ of $f=\sum c_nu_n$: all terms but $n=m$ vanish, so $c_m=\langle u_m,f\rangle$ (or $\langle u_m,f\rangle/\langle u_m,u_m\rangle$). For sines on $[0,L]$: $\int_0^L\sin\frac{n\pi x}L\sin\frac{m\pi x}L\,dx=\frac12\int_0^L[\cos\frac{(n-m)\pi x}L-\cos\frac{(n+m)\pi x}L]dx=\frac L2\delta_{nm}$, hence the factor $2/L$ (sources/18.303/sines.pdf#p1, on $[0,1]$).
2. **Poisson, without differentiating the series** (taught directly; it is the self-adjointness step of sources/18.303/Lec7.pdf#p5). If $\hat Au=f$, then $\lambda_n\langle u_n,u\rangle=\langle\hat Au_n,u\rangle=\langle u_n,\hat Au\rangle=\langle u_n,f\rangle$. So $c_n=\langle u_n,f\rangle/\lambda_n$, which needs every $\lambda_n\ne0$; with $\lambda_n=0$ the equation is solvable only if $\langle u_n,f\rangle=0$, and then $c_n$ is free (non-uniqueness).
3. **Heat.** If $\partial_tu=\hat Au$ and $\hat A$ does not depend on $t$, then $\frac d{dt}\langle u_n,u\rangle=\langle u_n,\hat Au\rangle=\lambda_n\langle u_n,u\rangle$, a scalar ODE: $c_n(t)=e^{\lambda_nt}c_n(0)$ (sources/18.303/Lecture2.pdf#p1). With $\lambda_n=-(n\pi/L)^2$ the high modes die like $e^{-n^2\pi^2t/L^2}$, so the solution smooths at once and is eventually the lowest nonzero mode ("usually $n=1$").
4. **Wave.** $\ddot c_n=\lambda_nc_n=-\omega_n^2c_n$, so $c_n(t)=c_n(0)\cos\omega_nt+\dot c_n(0)\sin(\omega_nt)/\omega_n$. Negative-definiteness is what makes $\omega_n$ real; a positive $\lambda_n$ would give exponential growth (sources/18.303/Lecture6.pdf#p1, sources/18.303/Lec7.pdf#p6). Nothing is damped, so a kink is kept forever.
5. **Parseval and norms.** Orthonormality gives $\|u\|^2=\sum|c_n|^2$, so $\|e^{\hat At}u_0\|^2=\sum e^{2\mathrm{Re}\lambda_nt}|c_n(0)|^2$: decay iff every $\mathrm{Re}\,\lambda_n<0$, conservation iff every $\mathrm{Re}\,\lambda_n=0$ (sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p1-p3).
6. **Coefficient decay = smoothness.** Integrate $b_m$ by parts: $b_m=\frac2L\Big[-f\frac{L}{m\pi}\cos\frac{m\pi x}L\Big]_0^L+\frac2{m\pi}\int_0^Lf'\cos\frac{m\pi x}L\,dx$. If $f(0)\ne0$ or $f(L)\ne0$ the bracket survives and $b_m\sim1/m$ (e.g. $f=1$). If $f$ vanishes at the ends and $f'$ is piecewise smooth with a jump, one more integration by parts leaves a jump term $\sim1/m^2$ (the triangle). In general each integration by parts gains a factor $1/m$ as long as the boundary terms vanish (periodic $C^n$ $\Rightarrow|\hat f_k|\le\sqrt2M/(\pi k)^n$, analytic $\Rightarrow$ exponential decay) (sources/18.303/sines.pdf#p1-p3, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p1-p4, sources/18.335/lec33_2.pdf#p3).
7. **Completeness is assumed, not proved.** The matrix proof of diagonalizability inducts on dimension and does not carry over; 18.303 assumes the spectral theorem (sources/18.303/Lecture5.pdf#p1). A route to a proof: $\hat A^{-1}$ is typically a compact integral operator, and spectral theorems are proved for those first (sources/18.303/reciprocity.pdf#p2, footnote 1; optional depth: Courant-Hilbert vol. 1). Counterexample to automatic completeness: $d/dx$ on $L^2(\mathbb R)$ has no eigenbasis (sources/18.303/github-2023/lecture_notes/lecture_5.pdf#p10).

**Worked example** (taught directly, computed here): $-u''=1$ on $[0,1]$, $u(0)=u(1)=0$. From sources/18.303/sines.pdf#p1, $1=\sum_{n\text{ odd}}\frac4{n\pi}\sin n\pi x$. The eigenvalues of $-d^2/dx^2$ are $(n\pi)^2$, so divide: $u=\sum_{n\text{ odd}}\frac4{(n\pi)^3}\sin n\pi x$. Check at $x=\frac12$: $\frac4{\pi^3}(1-\frac1{27}+\frac1{125}-\cdots)=\frac4{\pi^3}\cdot\frac{\pi^3}{32}=\frac18$, which is the exact $u=x(1-x)/2$ at $\frac12$. Note the coefficients went from $1/n$ (jumps at the ends) to $1/n^3$: the inverse of an elliptic operator smooths. For heat with the same data, $u(x,t)=\sum_{n\text{ odd}}\frac4{n\pi}e^{-n^2\pi^2t}\sin n\pi x$; at $t=0.1$ the $n=3$ term is $\frac13e^{-0.8\pi^2}\approx1.2\times10^{-4}$ of the $n=1$ term.

## Variants and scaling up

- **Any self-adjoint $\hat A$, any inner product**: weighted inner products ($\int\bar uv/c$, $\int\rho\bar uv$) just change the projection; Sturm-Liouville, Bessel (from [[separation-of-variables]]), Maxwell's $\nabla\times\nabla\times$.
- **Finite-dimensional version**: the spring chain $\ddot u=Au$, normal modes with $\omega_n=\sqrt{-\lambda_n}$ (sources/18.303/Lec6.pdf#p3); the FD matrix's eigenvalues approach $-(n\pi/L)^2$ at second order ([[discrete-laplacian-spectrum]]).
- **Other BCs**: periodic gives the full Fourier series $e^{2\pi inx/L}$ with a zero mode (constants); Neumann gives cosines with a zero mode. The zero mode is both a solvability condition ($\int f=0$) and a conserved quantity (total heat) (sources/18.303/Lecture10.pdf#p2, pset 1 P2).
- **Non-self-adjoint but diagonalizable**: still a mode-by-mode solution, but modes are not orthogonal, Parseval fails, and transient growth is possible; anti-Hermitian (advection, Schrödinger, waves in first-order form) has $\mathrm{Re}\,\lambda=0$ and conserves $\|u\|$.
- **Spectral (Fourier-Galerkin) discretization**: truncate to $n$ modes, $A_{ij}=\langle e_i,Le_j\rangle$; $d^2/dx^2$ is diagonal and multiplication by a smooth $a(x)$ is banded Toeplitz (sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p2-p5). Accuracy follows the coefficient decay. This is a Galerkin method ([[galerkin-cea-quasioptimality]]); on a grid the expansion is computed with the FFT ([[fft-dft]]).
- **Translation-invariant kernels are diagonal in Fourier**: convolution with a kernel multiplies each Fourier coefficient by the kernel's symbol; an FNO layer learns that multiplier mode by mode and truncates to low modes ([[fourier-neural-operator]]; contributed by U17). The KL/PCA basis plays the same role for DeepONet's reconstruction error ([[operator-learning-encode-reconstruct]]; Lanthaler-Mishra-Karniadakis arXiv 2102.09618 Thm 3.6, per U17).
- **Ornstein-Uhlenbeck / Gaussian**: the OU generator is self-adjoint in $L^2(\gamma)$ with Hermite polynomials as eigenfunctions, so OU semigroups are "heat equations" in the Hermite basis ([[hermite-gaussian-expansion]]; contributed by U08).
- **Kernel gradient flow (spectral bias)**: the same $e^{-\lambda_nt}$ mode-by-mode decay, but the ordering is reversed: for heat (and for Jacobi or GD on a discrete Laplacian) the large-$\lambda$ modes are high frequencies and die first; for kernel/NTK regression the large-$\lambda$ modes are low frequencies, so low frequencies are fitted first ([[spectral-bias]]).

## Recognition

- Linear, time-invariant, self-adjoint (or normal) operator with a known eigenbasis: sines, cosines, $e^{ikx}$, Bessel, Hermite.
- "Which mode dominates at late times?", "how fast does it decay?", "is the norm conserved?", "is there a solution / is it unique?": look at the $\lambda_n$.
- "How many terms do I need?" or "why does the series converge slowly?": look at the smoothness of $f$ and whether it matches the BCs (coefficient decay).
- Forcing with a single Fourier mode: the answer is that mode divided by its eigenvalue.
- Second-order-in-time ODE systems $\ddot x+a\dot x=Ax$: expand in eigenvectors of $A$ and solve a characteristic polynomial per mode.

## Applications

- **Sine series of $f=1$ and of the triangle on $[0,1]$**: $b_n=4/n\pi$ ($n$ odd), $\sim1/n$, converges to the midpoint at the jumps (Carleson-Hunt a.e. convergence quoted); triangle $\frac12-|x-\frac12|$: $b_m=4(-1)^{(m-1)/2}/(m\pi)^2$ ($m$ odd), $\sim1/m^2$, faster because only the derivative jumps (sources/18.303/sines.pdf#p1-p3; triangle decay checked in sources/18.303/github-fall14/lecture-2.ipynb#cell4-cell8; the smooth $g=\sin(\sin3\pi x+5\sin\pi x)$ converges exponentially, #cell11-cell12).
- **Poisson, heat and wave from one sine series**: heat smooths the kink almost immediately and is soon only the $n=1$ term; the wave keeps the kink and bounces between two triangles (sources/18.303/Lecture2.pdf#p1; sources/18.303/github-fall14/lecture-2.ipynb#cell14-cell20).
- **Elliptic, parabolic, hyperbolic in one picture**: $u=\sum\langle u_n,f\rangle u_n/\lambda_n$ is smoother than $f$; faster spatial oscillation decays faster; normal modes $\omega_n=\sqrt{-\lambda_n}$ (sources/18.303/Lec7.pdf#p5-p6); spring chain (sources/18.303/Lec6.pdf#p3).
- [pset] **pset 1 P1(c)**: $\ddot x-2\dot x=Ax$, $A$ symmetric with eigenvalues $3,8,15,24$: per mode $\ddot c-2\dot c=\lambda c$, roots $1\pm\sqrt{1+\lambda_n}$, so $c_n=\alpha_ne^{(1+\sqrt{1+\lambda_n})t}+\beta_ne^{(1-\sqrt{1+\lambda_n})t}$; late times are dominated by the $x_4$ term $\propto e^{6t}$; eigenvectors not assumed normalized; official solution (sources/18.303/pset1.pdf#p1, sources/18.303/pset1sol.pdf#p2).
- [pset] **pset 1 P2(a)**: periodic BCs: eigenfunctions $e^{2\pi inx/L}$, not unique (constants), solvable iff $\int_0^Lf=0$; $\sin(\pi x/L)$ is not an eigenfunction although it vanishes at both ends (its periodic extension has a kink, and it is not orthogonal to the constant mode); official solution (sources/18.303/pset1.pdf#p2, sources/18.303/pset1sol.pdf#p3-p4).
- [pset] **pset 4 P1(a)**: $\int Gf=\sum\alpha_nu_n/\lambda_n$ with $\alpha_n=\langle u_n,f\rangle/\langle u_n,u_n\rangle$ in the $1/c$-weighted inner product; official solution (sources/18.303/pset4.pdf#p1, sources/18.303/pset4sol.pdf#p1).
- [pset] **pset 3 P1(e)**: Maxwell in a metal cavity: $\partial_t^2\mathbf E=-\nabla\times\nabla\times\mathbf E$ is self-adjoint, negative semidefinite under $\mathbf E\times n|_{\partial\Omega}=0$, so the modes oscillate with $\omega=\sqrt{-\lambda}$; the $\lambda=0$ nullspace $\mathbf E=\nabla\phi$ is the static fields; official solution (sources/18.303/pset3.pdf#p1, sources/18.303/pset3sol.pdf#p2).
- [pset] **2023 HW2 P1(a,b)**: coefficient decay vs smoothness: $\sin^3(\pi x)$ has 4 modes; $|x|\sim k^{-2}$ (truncation at 250 terms $\approx10^{-3}$), $|\sin\pi x|^3\sim k^{-4}$ ($\approx10^{-8}$); $C^n$ periodic $\Rightarrow|\hat f_k|\le\sqrt2M/(\pi k)^n$ by $n$ integrations by parts; analytic $\Rightarrow$ exponential; non-periodic $\Rightarrow$ slow or no convergence; official solution (sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p1-p4; sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p6).
- [pset] **2023 HW2 P1(c)** and lecture: Fourier-Galerkin matrix $A_{ij}=\langle e_i,Le_j\rangle$; multiplication by $\cos\pi x$ gives two diagonals of $\frac12$, by $\sin^3(\pi x)$ four (sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p2-p5; sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p4-p5).
- **Operator exponential and Parseval (2023)**: $\mathrm{Re}\,\lambda_n<0$ decays, $=0$ conserves $\|u\|$; advection ($\lambda=ik\pi$ type) and the particle in a box oscillate (sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p1-p5); wave equation solved mode by mode with two constants per mode (sources/18.303/github-2023/lecture_notes/lecture_14.pdf#p1-p3; contributed by U10).
- [pset] **2023 HW3 P2(a,b)**: advection-diffusion $\lambda_k=-\alpha\pi^2k^2+i\beta\pi k$, so the equilibrium is the mean of $g$ and advection does not change it; official solution (sources/18.303/github-2023/problem_sets/hw3_soln.pdf#p2-p3).
- [exam] **2023 midterm P1(b,c), P4**: which flows conserve or kill the $L^2$ norm (key only as blue underlining on the rendered page: (b) Schrödinger and transport conserve it; (c), with the intended $t\to\infty$, only damped transport kills it); Neumann heat series $\hat g_0+\sqrt2\sum\hat g_ke^{-\pi^2k^2t}\cos\pi kx$; official solution (sources/18.303/github-2023/midterm/midterm_soln.pdf#p1, #p8-p9). [exam] **2023 practice midterm P4** (sources/18.303/github-2023/supp_material/practice_midterm.pdf#p1; no solution file).
- **Numerical check**: the FD Laplacian's eigenvalues approach $-(n\pi/L)^2$ at second order (sources/18.303/github-fall14/lecture-3.ipynb#cell5-cell10; [[discrete-laplacian-spectrum]]).
- **18.335**: the cosine-series decay argument (integration by parts, odd derivatives at the endpoints, analytic means exponential) behind Chebyshev/trapezoid accuracy (sources/18.335/lec33_2.pdf#p3; [[trapezoid-aliasing-chebyshev]]; contributed by U11).
- **Spectral contraction of Markov chains** is this move in $L^2(\pi)$: expand in eigenvectors of reversible $P$, each mean-zero mode shrinks by $|\lambda_j|$ per step ([[spectral-contraction]]).

Note (errata): sources/18.303/sines.pdf#p1 says to "divide the sin(nπx) functions by 1/2" to make them orthonormal (it means multiply by $\sqrt2$); its Fig. 2 caption says 1 to 32 terms where the text says 1 to 8. F23 lecture_13 p4 writes $\partial_t^2u=i\partial_x^2u$ (should be $\partial_tu$), and p5 gives $\lambda_k=-i(k\pi/2)^2$ as the eigenvalue of $\partial_x^2$ (it is that of $i\partial_x^2$). The 2023 midterm P1(c) says $t\to0$ for $t\to\infty$ (acknowledged in the solution). Conventions: 2014 uses $[0,L]$ in lecture and $[0,1]$ in the sines handout; 2023 uses $e_k=e^{i\pi kx}/\sqrt2$ on $[-1,1)$ (sources/18.303/github-2023/lecture_notes/lecture_5.pdf#p3).

## Facets

- statement
- derivation
- recognition
- applications
- sine-series-coefficients
- coefficients-by-orthogonality
- weighted-coefficients-alpha-n
- move-A-across-not-termwise-differentiation
- diagonalize-then-scalar-ode
- divide-by-lambda-poisson
- exp-lambda-t-heat
- normal-modes-wave
- smoothing-high-modes-decay-first
- slowest-mode-dominates
- solvability-zero-mode
- conservation-zero-eigenvalue
- re-lambda-decides-growth-decay-conservation
- parseval
- coefficient-decay-vs-smoothness
- jump-converges-to-midpoint
- l2-vs-pointwise-convergence
- spectral-galerkin-truncation
- multiplication-operator-toeplitz
- translation-invariant-kernel-diagonal-in-fourier
- completeness-assumption
- heat-vs-spectral-bias-ordering

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
