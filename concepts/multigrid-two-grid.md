---
id: multigrid-two-grid
title: Multigrid: smooth the oscillatory error, correct the smooth error on a coarse grid (two-grid analysis)
areas: [18.335, 18.303]
prereqs: [stationary-iterations-splitting, discrete-laplacian-spectrum, eigenfunction-expansion]
confusable: [spectral-bias, preconditioning]
shares_idea: [fd-stability-von-neumann, spectral-bias, galerkin-cea-quasioptimality, preconditioning, dirichlet-form-poincare, fft-dft, chebyshev-acceleration, newton-krylov-jfnk, solver-in-the-loop-correction, graph-neural-operators]
sources: [sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p10, sources/18.335/course-pages.txt#lec21, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell14, sources/18.303/github-fall14/lecture-3.ipynb#cell11, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2s.ipynb#cell51, sources/sciml/pbdl-book/diffphys.md]
---

## Statement

No course source teaches multigrid (2019 18.335 names it only as a preconditioner, course-pages.txt#lec21; Fall 2025 18.335 mentions it only as the place where Jacobi is used as a smoother, Lecture10#p10). Everything below is **(taught directly)**, derived here and checked numerically; the textbook treatment is **(optional depth: Saad, *Iterative Methods for Sparse Linear Systems*, 2nd ed., ch. 13; Briggs-Henson-McCormick, *A Multigrid Tutorial*)**, neither local.

The move: **split the error by frequency and give each half to the tool that kills it.** A relaxation sweep (damped Jacobi, Gauss-Seidel) kills *oscillatory* error by a constant factor independent of $h$, but is hopeless on *smooth* error ($\rho\approx1-O(h^2)$, [[stationary-iterations-splitting]]). Smooth error is well represented on a grid of spacing $H=2h$, where it costs a quarter (in 1D, half) as much and looks more oscillatory. So: smooth, restrict the residual, solve the coarse error equation (recursively = multigrid), interpolate the correction back, smooth again.

Objects (fine grid $h$, coarse grid $H=2h$): $A_h$ fine operator; smoother $S=I-\omega D^{-1}A_h$; prolongation $P:\mathbb R^{N_H}\to\mathbb R^{N_h}$ (Saad's $I^h_H$); restriction $R$ (Saad's $I^H_h$), with $R=cP^T$ ($c=2^{-d}$ for full weighting); Galerkin coarse operator $A_H=RA_hP$. One two-grid cycle on the error:
$$e\ \mapsto\ E\,e,\qquad E=S^{\nu_2}\,T\,S^{\nu_1},\qquad T=I-P A_H^{-1}RA_h\ \text{(coarse-grid correction)}.$$

$$\boxed{T\text{ is the }A_h\text{-orthogonal projector onto }(\mathrm{Ran}\,P)^{\perp_{A}},\qquad \|S\,T\|_{A}\le\sqrt{1-\alpha/\beta}\ \text{ independent of }h}$$
given the **smoothing property** $\|Se\|_A^2\le\|e\|_A^2-\alpha\|A e\|_{D^{-1}}^2$ and the **approximation property** $\min_{e_H}\|e-Pe_H\|_D^2\le\beta\|e\|_A^2$.

Read it as: the smoother handles everything that has a large residual relative to its energy ($\|Ae\|_{D^{-1}}$ big: rough), the coarse grid handles everything that interpolation can capture (small $\|e-Pe_H\|_D$: smooth), and the two properties say there is no third kind of error. For the 1D model problem with $\omega=\frac23$ the exact answer is $\|STS\|_A=\frac19$ per cycle, for every $h$.

## Why it works

**Model problem.** $A_h=\frac1{h^2}\mathrm{tridiag}(-1,2,-1)$ on $N_h=n-1$ interior points, $h=1/n$, $n$ even; modes $v_k(j)=\sin(jk\pi h)$, $k=1..n-1$, with $A_hv_k=\frac4{h^2}s_kv_k$, where $s_k=\sin^2\frac{k\pi h}2$, $c_k=\cos^2\frac{k\pi h}2$ ([[discrete-laplacian-spectrum]]). Smooth = $k<n/2$, oscillatory = $k>n/2$; the complementary mode of $k$ is $k'=n-k$, and $s_{k'}=c_k$, $c_{k'}=s_k$.

**Step 1: what one smoothing sweep does.** $D=\frac2{h^2}I$, so $S=I-\frac{\omega h^2}2A_h$ has eigenvalues $\mu_k=1-2\omega s_k$. Plain Jacobi ($\omega=1$): $\mu_k=\cos k\pi h$, and the top mode $k=n-1$ has $\mu\approx-1$: Jacobi does *not* smooth. For oscillatory modes $s_k\in[\frac12,1)$, so $\mu_k\in(1-2\omega,1-\omega]$; minimise $\max(|1-2\omega|,|1-\omega|)$: $2\omega-1=1-\omega$, $\boxed{\omega=\tfrac23}$, smoothing factor $\frac13$, independent of $h$. Smooth modes still have $\mu_k\approx1-\frac{\omega\pi^2k^2h^2}2$: untouched.

**Step 2: grid transfers.** Linear interpolation $(Pv)_{2j}=v_j$, $(Pv)_{2j\pm1}$ = average of the two neighbours; full weighting $R=\frac12P^T$, $(Rv)_j=\frac14(v_{2j-1}+2v_{2j}+v_{2j+1})$. Direct computation with $\sin a+\sin b$ identities gives, for $1\le k<n/2$, with coarse mode $v^H_k(j)=\sin(jk\pi H)$:
$$Rv_k=c_k\,v^H_k,\qquad Rv_{n-k}=-s_k\,v^H_k,\qquad Pv^H_k=c_kv_k-s_kv_{n-k}.$$
Read it: restriction **aliases** the oscillatory mode $n-k$ onto the same coarse mode as $k$ (with a small weight $s_k$ when $k$ is smooth), and interpolation of a smooth coarse mode produces mostly $v_k$ plus a little of its alias. Mode $k=n/2$ restricts to 0.

**Step 3: Galerkin coarse operator.** $A_H=RA_hP=\frac1{H^2}\mathrm{tridiag}(-1,2,-1)$: the same stencil on the coarse grid (true for full weighting in 1D; not in 2D). Its eigenvalue on $v^H_k$ is $\frac4{H^2}\sin^2\frac{k\pi H}2=\frac1{h^2}\sin^2k\pi h=\frac4{h^2}s_kc_k$.

**Step 4: $T$ is an $A$-orthogonal projector (any SPD $A$, any full-rank $P$, $R=cP^T$).** $A_H^{-1}RA_hP=I$, so $TP=0$ and $T^2=T$. $A_hT=A_h-A_hP(P^TA_hP)^{-1}P^TA_h$ is symmetric, so $T$ is $A$-self-adjoint, and $P^TA_hT=0$ says $\mathrm{Ran}\,T\perp_A\mathrm{Ran}\,P$. Equivalently, the correction $Pe_H$ with $e_H=A_H^{-1}RA_he$ is the **Galerkin projection** of the error onto $\mathrm{Ran}\,P$ in the energy norm: it minimises $\|e-Pe_H\|_A$ ([[galerkin-cea-quasioptimality]] with constant 1). Note $RA_he=Rr$ up to sign: only the residual is needed.

**Step 5: $T$ on a mode pair.** Using steps 2-3, $RA_hv_k=\frac4{h^2}s_kc_kv^H_k$, so $A_H^{-1}RA_hv_k=v^H_k$ and $Tv_k=v_k-Pv^H_k=s_kv_k+s_kv_{n-k}$. Likewise $RA_hv_{n-k}=-\frac4{h^2}c_ks_kv^H_k$ gives $Tv_{n-k}=v_{n-k}+Pv^H_k=c_kv_k+c_kv_{n-k}$. On the basis $(v_k,v_{n-k})$:
$$T=\begin{pmatrix}s_k&c_k\\s_k&c_k\end{pmatrix}=\begin{pmatrix}1\\1\end{pmatrix}\begin{pmatrix}s_k&c_k\end{pmatrix},\qquad S=\begin{pmatrix}1-2\omega s_k&0\\0&1-2\omega c_k\end{pmatrix}.$$
Rank one and idempotent ($s_k+c_k=1$). A smooth mode ($s_k\approx0$) is almost annihilated by $T$; an oscillatory one is left alone (and copied onto its alias), which is the smoother's job.

**Step 6: the cycle.** With one pre- and one post-sweep, $STS=S\mathbf 1(s_k,c_k)S$ is rank one with eigenvalue $s_k(1-2\omega s_k)^2+c_k(1-2\omega c_k)^2$. At $\omega=\frac23$, writing $c_k=1-s_k$: $\frac19[s(3-4s)^2+(1-s)(4s-1)^2]=\frac19\big[(9s-24s^2+16s^3)+(1-9s+24s^2-16s^3)\big]=\frac19$. Mode $n/2$: $T$ is the identity there and $S$ multiplies by $1-\omega=\frac13$, again $\frac19$. So $\boxed{\|STS\|_A=\rho(STS)=\tfrac19}$ for every $h$ ($STS$ is $A$-self-adjoint, so norm = spectral radius), and $\|TS\|_A=\|ST\|_A=\frac13$. One pre-sweep only: eigenvalue $1-2\omega(s_k^2+c_k^2)\in[-\frac13,\frac13]$.

**Step 7: the general two-grid bound (algebraic, no Fourier).** Let $e\in\mathrm{Ran}\,T$, so $e\perp_A\mathrm{Ran}\,P$. For any $e_H$: $\|e\|_A^2=(Ae,e)=(Ae,e-Pe_H)\le\|Ae\|_{D^{-1}}\|e-Pe_H\|_D$; choose $e_H$ by the approximation property: $\|e\|_A^2\le\|Ae\|_{D^{-1}}\sqrt\beta\|e\|_A$, i.e. $\|Ae\|^2_{D^{-1}}\ge\|e\|_A^2/\beta$. Then by the smoothing property, $\|STe\|_A^2\le\|Te\|_A^2-\alpha\|ATe\|^2_{D^{-1}}\le(1-\frac\alpha\beta)\|Te\|_A^2\le(1-\frac\alpha\beta)\|e\|_A^2$, using $\|T\|_A=1$.

**Step 8: the constants for damped Jacobi.** With $y=D^{-1}Ae$: $\|Se\|_A^2=\|e\|_A^2-2\omega(Ae,D^{-1}Ae)+\omega^2(Ay,y)$ and $(Ay,y)\le\gamma(Dy,y)=\gamma\|Ae\|^2_{D^{-1}}$, $\gamma=\rho(D^{-1}A)$. So $\alpha=\omega(2-\omega\gamma)$: positive iff $\omega<2/\gamma$ (the Jacobi convergence condition $2D-A\succ0$ in disguise). Model problem: $\gamma<2$, so $\alpha\ge\frac23(2-\frac43)=\frac49$ at $\omega=\frac23$; and $\beta=1$: on each odd point the interpolation error is $\frac12[(e_{2j+1}-e_{2j})-(e_{2j+2}-e_{2j+1})]$, whose square is at most half the sum of the two squared differences, and $\|\cdot\|_D^2=\frac2{h^2}\sum$, $\|e\|_A^2=\frac1{h^2}\sum(\text{differences})^2$. Bound: $\|ST\|_A\le\sqrt{5/9}\approx0.745$, $h$-independent but weaker than the exact $\frac13$. At $\omega=1$, $\alpha=2-\gamma\to0$ as $h\to0$: the abstract proof sees the same failure as step 1.

Numerical check (this ingest, not a course file): for $n=16,64,256$, $RA_hP$ equals the coarse stencil, $T^2=T$, $\|STS\|_A=0.111111$, $\|TS\|_A=\rho(TS)=0.333333$, $\beta=1.0$, the abstract bound is 0.740-0.745, and the restriction/prolongation identities of step 2 hold.

## Variants and scaling up

- **V-cycle and W-cycle**: replace the exact coarse solve by $\gamma$ recursive cycles ($\gamma=1$ V, $\gamma=2$ W). Work per V-cycle in $d$ dimensions: $W(1+2^{-d}+2^{-2d}+\dots)\le W/(1-2^{-d})$, i.e. $O(N)$. W-cycle: $O(N)$ for $d\ge2$, $O(N\log N)$ in 1D.
- **Full multigrid (FMG)** / nested iteration: start on the coarsest grid, interpolate each solution up as the next initial guess, one V-cycle per level; reaches discretisation accuracy in $O(N)$ work (statement only; optional depth: Saad ch. 13). Kelley's "grid sequencing" project is the nonlinear version (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2s.ipynb#cell51).
- **Smoothers**: Gauss-Seidel (red-black ordering for parallelism), symmetric GS (keeps the cycle symmetric for use inside CG), Chebyshev smoothers (a polynomial small on the oscillatory part of the spectrum; [[chebyshev-acceleration]]).
- **2D**: modes come in groups of four aliases; full weighting is $2^{-d}P^T$; the Galerkin operator is no longer the 5-point stencil.
- **Local Fourier analysis** (vocab): the step 1/step 5 computation done on the symbol of a constant-coefficient stencil, the same computation as von Neumann stability ([[fd-stability-von-neumann]]).
- **Algebraic multigrid (AMG)** (vocab): build $P$ from the matrix entries (strong connections) when there is no grid; Krylov methods are black-box, geometric multigrid uses the PDE's grid, AMG tries to recover it from $A$.
- **As a preconditioner**: one V-cycle as $M\approx A^{-1}$ for CG (symmetric cycle) or GMRES (2019 course-pages.txt#lec21; [[preconditioning]]). Kelley: multigrid "implementation is difficult and a more typical application is to use a single multigrid iteration (for the high-order term) as a preconditioner", with $O(N)$ cost when used as a solver (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell14; [[newton-krylov-jfnk]]).
- Note the frequency ordering is opposite to kernel gradient descent: for the Laplacian the slow modes are the smooth ones; for GD on a smoothing kernel (spectral bias, GOH17 colorization) the slow modes are the rough ones. Ask "which modes are slow, and why" ([[spectral-bias]]).

## Recognition

- An elliptic discretisation where iteration counts grow with refinement ($O(n^2)$ Jacobi sweeps, $O(\sqrt\kappa)=O(n)$ CG steps): reach for a coarse-grid correction or a multigrid preconditioner.
- "Error looks smooth after a few sweeps and then stalls": the smoother has done its part; the rest needs a coarse grid.
- A Galerkin projection onto a subspace in the energy norm plus a cheap local iteration on the complement: two-grid structure (also domain decomposition, deflation).
- Proving $h$-independence: smoothing property + approximation property, or a Fourier mode-pair computation.
- In ML: U-Nets / coarse-to-fine hierarchies and learned coarse corrections are multigrid-shaped (sources/sciml/pbdl-book/supervised-arch.md; [[solver-in-the-loop-correction]]); message passing as smoothing ([[graph-neural-operators]], a bridge, not a source claim).

## Applications

- Smooth low eigenvectors vs "a highly oscillatory eigenvector with large $|\lambda|$" of the FD Laplacian (sources/18.303/github-fall14/lecture-3.ipynb#cell11-cell14; U9); that damped Jacobi damps the oscillatory ones fastest is step 1 (taught directly).
- Damped-Jacobi smoothing factor $\frac13$ at $\omega=\frac23$ (step 1, taught directly).
- Exact two-grid contraction $\frac19$ for the 1D model problem via mode pairs (steps 2-6, taught directly, numerically checked).
- Abstract two-grid theorem with $\alpha=\omega(2-\omega\gamma)$, $\beta=1$ for 1D linear interpolation (steps 7-8, taught directly; the form of the theorem is Saad's ch. 13 two-grid result, optional depth).
- Jacobi/GS as multigrid smoothers (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p10) [F25 only].
- Multigrid as a preconditioner idea (sources/18.335/course-pages.txt#lec21); one cycle on the high-order term as a Newton-Krylov preconditioner (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell14).
- Differentiable physics "could leverage the $O(n)$ runtime of multigrid solvers" (sources/sciml/pbdl-book/diffphys.md, line 156); coarse solver + learned correction framing ([[solver-in-the-loop-correction]], U18).
- Revisited in 18.336 (spring).

## Facets

- statement
- derivation
- recognition
- applications
- smooth-vs-oscillatory-modes
- weighted-jacobi-omega-two-thirds
- smoothing-factor-h-independent
- interpolation-restriction-transpose
- aliasing-on-coarse-grid
- galerkin-coarse-operator
- coarse-correction-a-orthogonal-projector
- coarse-correction-is-galerkin
- mode-pair-two-by-two
- two-grid-one-ninth
- smoothing-property
- approximation-property
- two-grid-bound
- v-w-cycles
- full-multigrid-O(n)
- multigrid-as-preconditioner
- amg (vocab)
- local-fourier-analysis (vocab)
- opposite-ordering-vs-spectral-bias

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
