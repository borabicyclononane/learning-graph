---
id: ode-stability-regions-stiffness
title: Absolute stability of time-steppers: amplification factor, stability region, stiffness
areas: [18.303]
prereqs: [pde-operators-as-linear-algebra, eigenfunction-expansion]
confusable: [fd-stability-von-neumann, staggered-leapfrog-scheme]
shares_idea: [gd-quadratic-stability, descent-lemma-rate-hierarchy, proximal-point-resolvent, edge-of-stability-central-flows, langevin-discretization, spectral-contraction, conditioning-condition-number, spectral-bias, stationary-iterations-splitting, pseudo-transient-continuation, eigenvalue-perturbation-nonnormality, pdhg-preconditioned-ppm]
sources: [sources/18.303/Lecture21.pdf#p1, sources/18.303/Lecture21.pdf#p2, sources/18.303/Lecture22.pdf#p1, sources/18.303/Lecture22.pdf#p2, sources/18.303/Lecture24.pdf#p1, sources/18.303/midterm.pdf#p1, sources/18.303/midtermsol.pdf#p2, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p2, sources/6.7810/lec21-langevin.pdf#p5, sources/C6.4/farrell-notes.pdf#p130, sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p5, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p6, sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p4, sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell2, sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell7, sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell12, sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell16, https://github.com/mitmath/18303/blob/fall16/conditional-stability.ipynb, https://github.com/mitmath/18303/blob/fall13/pset7-f13.pdf#p1, https://github.com/mitmath/18303/blob/spring19/README.md, https://github.com/mitmath/18303/blob/spring19/lecture_notes/5_finite_difference_solving.pdf#p1, https://github.com/mitmath/18303/blob/spring19/lecture_notes/5_finite_difference_solving.pdf#p2, https://github.com/mitmath/18303/blob/spring19/lecture_notes/9_timestepping_pdes.pdf#p1, https://github.com/mitmath/18303/blob/spring19/lecture_notes/9_timestepping_pdes.pdf#p2, https://github.com/mitmath/18303/blob/spring19/lecture_notes/9_timestepping_pdes.pdf#p3, https://github.com/mitmath/18303/blob/spring19/lecture_notes/9_timestepping_pdes.pdf#p4, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell40]
---

## Statement

The move: to decide whether a time-stepper for $\partial u/\partial t=\hat Au$ blows up, **first discretize in space only** (method of lines) to get the ODE system $\partial\mathbf u/\partial t=A\mathbf u$, then **look at what one time step does to each eigenvector of $A$**. A one-step scheme is $\mathbf u^{n+1}=R(\Delta t A)\mathbf u^n$ for a rational function $R$ (the amplification factor); on the eigenvector with eigenvalue $\lambda$ it multiplies by the scalar $R(z)$, $z=\lambda\Delta t$. Stability means every $\lambda_k\Delta t$ lies in the **stability region** $S=\{z:|R(z)|\le1\}$. Choose the scheme whose region covers where the spectrum lives: the negative real axis for Hermitian $A<0$ (diffusion), the imaginary axis for anti-Hermitian $A$ (waves). SGJ's order: "I prefer considering the dependence of $\Delta t$ on the eigenvalues of $A$ in general first", and only then computing them (von Neumann, [[fd-stability-von-neumann]]) (Lecture22.pdf#p2).

The three schemes of 18.303 (superscript $n$ = time step, Lecture21.pdf#p1-p2):
- **Forward Euler (explicit):** $\mathbf u^{n+1}=(1+A\Delta t)\mathbf u^n$, $R_{FE}(z)=1+z$; region = disk of radius 1 centred at $-1$.
- **Backward Euler (implicit, one linear solve per step):** $\mathbf u^{n+1}=(1-A\Delta t)^{-1}\mathbf u^n$, $R_{BE}(z)=\frac1{1-z}$; region = exterior of the disk of radius 1 centred at $+1$ (contains the whole left half-plane).
- **Crank-Nicolson (implicit, second order):** $\frac{\mathbf u^{n+1}-\mathbf u^n}{\Delta t}=A\frac{\mathbf u^{n+1}+\mathbf u^n}2$, i.e. $\mathbf u^{n+1}=(1-A\Delta t/2)^{-1}(1+A\Delta t/2)\mathbf u^n$, and
$$\boxed{R_{CN}(z)=\frac{1+z/2}{1-z/2},\qquad |R_{CN}(z)|\le1\iff\mathrm{Re}\,z\le0,\qquad |R_{CN}(iy)|=1}$$

Recall-ready consequences:
- Diagonalizable $A=V\Lambda V^{-1}$: $\mathbf u^n=VR(\Delta t\Lambda)^nV^{-1}\mathbf u^0$, so $\|\mathbf u^n\|\le\kappa(V)\max_k|R(\lambda_k\Delta t)|^n\|\mathbf u^0\|$, $\kappa(V)=\|V\|\|V^{-1}\|$ ($=1$ for normal $A$).
- $A=A^*<0$ (heat with Dirichlet BCs): FE is **conditionally stable**, $\Delta t<2/|\lambda|_{max}$; BE and CN are **unconditionally stable** (Lecture21.pdf#p1-p2).
- Anti-Hermitian $A$ (waves): FE is unstable for every $\Delta t$ ($|1+iy|>1$); CN is unconditionally stable and norm-preserving (Lecture24.pdf#p1).
- **Stiffness:** if the spectrum spans $[-\lambda_{max},-\lambda_{min}]$, an explicit scheme needs $\Delta t\lesssim2/\lambda_{max}$ while the slowest mode needs $t\sim1/\lambda_{min}$, so $\gtrsim\lambda_{max}/(2\lambda_{min})=\kappa(A)/2$ steps; for diffusion $\lambda_{max}\propto\Delta x^{-2}$ ("the solution cannot oscillate faster than the grid", Lecture21.pdf#p2).

Read it as: stability of a linear time-stepper is a per-eigenvalue membership test, "is $\lambda\Delta t$ in the region?" Explicit schemes have bounded regions, so the largest $|\lambda|$ caps $\Delta t$; implicit schemes buy an unbounded region with a linear solve per step.

## Why it works

1. **Method of lines** (Lecture21.pdf#p1). Discretizing $\hat A$ in space (e.g. centre differences) gives $\partial\mathbf u/\partial t=A\mathbf u$; for $\hat A=\nabla^2$ with Dirichlet BCs, $A=A^*<0$ inherits the operator's structure ([[pde-operators-as-linear-algebra]]).
2. **Each scheme is a matrix function of $\Delta tA$.** FE: $(\mathbf u^{n+1}-\mathbf u^n)/\Delta t=A\mathbf u^n$. BE: $=A\mathbf u^{n+1}$, so $(1-A\Delta t)\mathbf u^{n+1}=\mathbf u^n$. CN: read $(\mathbf u^{n+1}-\mathbf u^n)/\Delta t$ as a centre difference at $n+\frac12$ and evaluate $A\mathbf u$ there by averaging, so $(1-\frac{\Delta t}2A)\mathbf u^{n+1}=(1+\frac{\Delta t}2A)\mathbf u^n$ (Lecture21.pdf#p2). Polynomials and inverses of $A$ share its eigenvectors, so on $A\mathbf v=\lambda\mathbf v$ each acts as $R(\lambda\Delta t)$.
3. **Diagonalize.** Expand $\mathbf u^0=\sum_kc_k\mathbf v_k$ ([[eigenfunction-expansion]] in discrete form): $\mathbf u^n=\sum_kc_kR(\lambda_k\Delta t)^n\mathbf v_k$. If $A$ is Hermitian the $\mathbf v_k$ are orthonormal and $\|\mathbf u^n\|^2=\sum_k|c_k|^2|R(\lambda_k\Delta t)|^{2n}$: bounded for all $n$ and all data iff every $|R(\lambda_k\Delta t)|\le1$. In general one only gets the $\kappa(V)$ bound above.
4. **The three regions** (derivation filled in; the course states the CN result, the general region proof is optional depth: LeVeque, *FD Methods for ODEs and PDEs* ch. 7; revisited in 18.336). FE: $|1+z|\le1$. BE: $|1/(1-z)|\le1\iff|1-z|\ge1$. CN: $|1+z/2|^2-|1-z/2|^2=2\,\mathrm{Re}\,z$, so $|R_{CN}|\le1\iff\mathrm{Re}\,z\le0$ with equality on $i\mathbb R$.
5. **Real negative spectrum.** FE: $-1\le1+\lambda\Delta t$ gives $\Delta t\le2/|\lambda|$ for every $\lambda$, i.e. $\Delta t\le2/|\lambda|_{max}$. BE: $0<1/(1+|\lambda|\Delta t)<1$ always. CN: $|1-|\lambda|\Delta t/2|<1+|\lambda|\Delta t/2$ always (Lecture21.pdf#p2 states "Showed that it is unconditionally stable if $A$ is negative-definite").
6. **Imaginary spectrum** ($A^*=-A$, eigenvalues $-i\omega$): $|1+iy|=\sqrt{1+y^2}>1$ (FE always unstable), $|1/(1-iy)|<1$ (BE damps waves that should not decay), $|R_{CN}(iy)|=1$ (CN conserves $\|\mathbf u\|$ exactly, the discrete version of [[wave-equation-energy]]).
7. **Order of accuracy** (taught directly). $e^z=1+z+\frac{z^2}2+\frac{z^3}6+\dots$; $R_{FE}=1+z$ and $R_{BE}=1+z+z^2+\dots$ match to $O(z)$ (first order), $R_{CN}=1+z+\frac{z^2}2+\frac{z^3}4+\dots$ matches to $O(z^2)$ (second order in time) (Lecture21.pdf#p2 states the result).
8. **Why $\lambda_{max}\propto\Delta x^{-2}$.** The fastest grid oscillation $(-1)^m$ has $D_2$-eigenvalue $-4/\Delta x^2$ ([[discrete-laplacian-spectrum]]); Lecture21.pdf#p2 gives the crude "cannot oscillate faster than the grid" argument and Lecture22.pdf#p1 the exact one.

## Variants and scaling up

- **Error balancing** (Lecture21.pdf#p2): with explicit diffusion $\Delta t\propto\Delta x^2$, so $O(\Delta t)$ time error and $O(\Delta x^2)$ space error are comparable; implicit BE frees $\Delta t$ from $\Delta x$, so its first-order time error dominates; hence CN.
- **θ-scheme** (taught directly): $R_\theta(z)=\frac{1+(1-\theta)z}{1-\theta z}$ ($\theta=0$ FE, $\frac12$ CN, $1$ BE); unconditionally stable on the negative real axis iff $\theta\ge\frac12$. For the FE heat equation $M\dot c+Ac=g$ (C6.4, sources/C6.4/farrell-notes.pdf#p130, (A.1.5)), $\theta<\frac12$ needs $\Delta t\le h^2(1-\varepsilon)/(6(1-2\theta))$ (optional depth: Süli, *Lecture Notes on FEM* §5.3 (5.25), read by U13; not local; it matches $\Delta t\,\lambda_{max}(M^{-1}A)(1-2\theta)\le2$ with $\lambda_{max}\le12/h^2$ for 1D P1): the parabolic step limit seen through the inverse inequality.
- **Leapfrog for a first-order ODE** has region the segment $[-i,i]$: neutral for waves ([[staggered-leapfrog-scheme]]), useless for diffusion (2013 pset 7 P2(c), below).
- **A- and L-stability** (optional depth: LeVeque, *FD Methods for ODEs and PDEs* ch. 7-8; revisited in 18.336): A-stable = region contains $\mathrm{Re}\,z\le0$ (BE, CN); L-stable = also $R(-\infty)=0$. $R_{CN}(-\infty)=-1$: very stiff modes are not damped but flip sign each step (e.g. $R_{CN}(-100)=-0.961$, $R_{BE}(-100)=0.0099$), so CN can ring on stiff data while BE kills it. RK4's region (a bounded blob reaching about $-2.8$ on the real axis and covering part of $i\mathbb R$) is vocabulary.
- **Non-normal $A$** ([[eigenvalue-perturbation-nonnormality]]): eigenvalues can mislead. Transport with a Dirichlet BC discretized upwind gives a Jordan block (all eigenvalues of $I+\sigma D$ equal $1-\sigma$, one eigenvector), so eigenvalues predict stability for $0<\sigma\le2$, yet $\sigma=1.5$ and $2.0$ blow up; $\kappa(V)=\infty$; pseudospectra are mentioned; CFL explains it ([[fd-stability-von-neumann]]) [other semester] (sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p2-p4).
- **Practice vocabulary** [other semester] (S19 lecture 9, https://github.com/mitmath/18303/blob/spring19/lecture_notes/9_timestepping_pdes.pdf#p1-p4): stiff nonlinear method-of-lines systems use BDF2 with a Newton-GMRES solve per step ([[newton-krylov-jfnk]]), IMEX splits (implicit stiff part, explicit rest), exponential integrators, ADI factorization of 2D CN. Full linear-multistep theory: LeVeque / 18.336.
- **Nonlinear problems**: apply the test to the Jacobian's eigenvalues along the trajectory. Kelley: "stiffness means that either implicit methods must be used ... or ... very small time steps must be taken"; implicit Euler needs a nonlinear solve per step (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell40). Pseudo-transient continuation is BE with growing $\Delta t$ on $\dot u=-F(u)$ ([[pseudo-transient-continuation]]).
- **Learned steppers**: AISE L9 lists autoregressive rollout $u(t_k)\approx NO_{\Delta t}\circ\dots\circ NO_{\Delta t}\bar u$ and its "error accumulation" (sources/sciml/aise-slides/AISE25Lect9.pdf#p6); reading the learned stepper as a time integrator whose amplification on error modes decides whether rollouts stay stable is taught directly.

## Recognition

- "How large can $\Delta t$ be?" for an explicit scheme: find $\lambda_{max}(A)$ and intersect the spectrum with the region.
- Spectrum on (or near) the imaginary axis (waves, transport, Schrödinger, bilinear saddle points): FE is out; use CN, leapfrog or upwinding.
- Eigenvalues spread over many orders of magnitude, or $\Delta t$ forced to scale like $\Delta x^2$: stiff, go implicit.
- An optimization iteration $x\leftarrow x-\eta\nabla f(x)$ or $x\leftarrow(I+\eta\nabla f)^{-1}x$: it is FE / BE on gradient flow, and its step-size limit is this concept.
- A stable-looking eigenvalue test that fails in practice: suspect non-normality ($\kappa(V)$ large).

## Applications

- **Scalar decay** $du/dt=au$, $a<0$: FE $(1+a\Delta t)^n$ needs $\Delta t<2/|a|$; BE always decays (sources/18.303/Lecture21.pdf#p1).
- **Heat with Dirichlet BCs**, $A=A^*<0$: FE conditionally stable, BE unconditionally stable with a linear solve per step (sources/18.303/Lecture21.pdf#p1); CN second order and unconditionally stable (sources/18.303/Lecture21.pdf#p2).
- **CN for waves**: centre-differencing $u$ and $v$ at the same time levels gives CN, unconditionally stable for anti-Hermitian spatial discretizations (sources/18.303/Lecture24.pdf#p1).
- **Worked heat FE numbers** [other semester]: $\lambda_k=1-4\mu\sin^2(\pi k/n)$, $\mu=\gamma\Delta t/\Delta x^2\le\frac12$; $\Delta x=0.02$, $\gamma=0.1$ gives $\Delta t\le0.002$ ($0.004$ blows up, $0.0004$ stable); powers bounded via $\|V\|\|V^{-1}\|$ (sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p1-p4). Demo notebook writes $\sigma=\gamma\Delta t/\Delta x^2$, runs at $\sigma=0.5$ (sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell2-cell5); F16 demo $\Delta t=s\Delta x^2/2$ blows up for $s>1$ in the $(-1)^m$ mode (https://github.com/mitmath/18303/blob/fall16/conditional-stability.ipynb).
- **Heat BE** [other semester]: $\lambda_k=1/(1+4\mu\sin^2(\pi k/n))\in(0,1]$; the sparse solve is "nearly as fast as a forward Euler step" (sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p1-p3; fd_stability.ipynb#cell6-cell7 at $\sigma=2$); the $O(n)$ tridiagonal (Thomas) elimination (https://github.com/mitmath/18303/blob/spring19/lecture_notes/5_finite_difference_solving.pdf#p1-p2).
- **Complex spectra** [other semester]: periodic upwind transport $I+\sigma D_1$ has eigenvalues on the circle centre $1-\sigma$, radius $\sigma$, inside the unit disk iff $0<\sigma\le1$ (sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p5-p6).
- **Midterm P4** [exam, official solution]: averaging the damping $-\sigma w$ over the step "similarly to how we handled the Crank-Nicolson discretization" gives the factor $(1+\frac{\sigma\Delta t}2)^{-1}(1-\frac{\sigma\Delta t}2)$; the solution only notes $1+\sigma\Delta t/2\ne0$. That this is $R_{CN}(-\sigma\Delta t)$, of modulus $<1$ for every $\Delta t$, is an observation added here (sources/18.303/midterm.pdf#p1; sources/18.303/midtermsol.pdf#p2).
- **2013 pset 7 P2(c)** [pset, other semester, no posted solution]: leapfrog $u^{n+1}-u^n=\Delta tAu^{n+0.5}$, $u^{n+0.5}-u^{n-0.5}=\Delta tAu^n$ for the heat equation: per mode the half-step factor $s$ solves $s^2-\lambda\Delta t\,s-1=0$, real roots with product $-1$, so one has $|s|>1$ for every $\Delta t$: unconditionally unstable (computed here) (https://github.com/mitmath/18303/blob/fall13/pset7-f13.pdf#p1).
- **GD on a quadratic = FE on gradient flow** $\dot x=-Hx$: modes $1-\eta h_i$, stable iff $\eta<2/h_{max}$ ([[gd-quadratic-stability]], [[descent-lemma-rate-hierarchy]]); GD on the discrete Dirichlet energy is explicit heat stepping, $\eta<2/\lambda_{max}$ becomes $\Delta t\le\Delta x^2/2$, and $\kappa(-D_h^2)\approx4(N+1)^2/\pi^2$ ($N=99$: $\approx4052$) means $O(N^2)$ GD iterations vs $O(N)$ for accelerated methods / CG (U05 contribution; taught directly).
- **Edge of stability**: GD at large $\eta$ sits on the FE boundary $\eta\lambda_{max}=2$ ([[edge-of-stability-central-flows]]); **spectral bias** is the same per-mode $(1-\eta\lambda_i)^t$ arithmetic ([[spectral-bias]]).
- **Proximal point = BE on gradient flow**: $x_{t+1}=(I+h\nabla f)^{-1}x_t$, amplification $1/(1+h\lambda)$, stable for every $h$; backward Euler "is more stable than forward Euler, although it is more expensive" (sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p2, eqs. (6)-(8); [[proximal-point-resolvent]]).
- **Bilinear saddle points**: gradient descent-ascent is FE on a skew (imaginary-spectrum) field, hence unstable like FE for waves; PPM/PDHG are implicit or staggered (U07 contribution; [[pdhg-preconditioned-ppm]]; taught directly).
- **ULA / Ornstein-Uhlenbeck mean**: contracts by $1-\delta/\sigma^2$, the FE factor, stable iff $|1-\delta/\sigma^2|<1$ (sources/6.7810/lec21-langevin.pdf#p5; [[langevin-discretization]]).
- **Richardson / damped Jacobi** $x\leftarrow x+\omega(b-Ax)$ is FE in pseudo-time with the same $|1-\omega\lambda|<1$ test ([[stationary-iterations-splitting]]).

Note (errata): sources/18.303/Lecture21.pdf#p1 writes the BE solution as $(1+a\Delta t)^{-1-n}u^0$ (should be $(1-a\Delta t)^{-(n+1)}u^0$); Lecture21.pdf#p2 says the biggest $|\lambda|$ is "proportional to Δx2" (should be $\Delta x^{-2}$). [other semester] F23 lecture_18 writes the heat parameter as $\mu$ while fd_stability.ipynb calls it $\sigma$; S19 5_finite_difference_solving.pdf#p1 calls the tridiagonal solver "Wilson's algorithm" under the heading "Thomas Algorithm"; S19 9_timestepping_pdes.pdf#p3 writes IMEX Euler with $g(y_{n+1})$ (the explicit part should be $g(y_n)$) and #p4 writes $-\frac{\Delta t^2}4A_xA_y$ in the ADI product (should be $+$).

## Facets

- statement
- derivation
- recognition
- applications
- method-of-lines
- amplification-factor
- fe-disk-region
- be-exterior-region
- cn-a-stable
- cn-norm-preserving-on-imaginary-axis
- fe-unstable-on-imaginary-axis
- leapfrog-imaginary-segment
- match-region-to-spectrum
- conditional-vs-unconditional
- kappa-V-bound
- explicit-dt-scales-dx2
- implicit-cost-sparse-solve
- cn-midpoint-second-order
- error-balancing
- cn-not-l-stable
- stiffness-ratio-is-kappa
- nonnormal-jordan-caveat
- theta-scheme
- bdf-imex-exponential-adi-vocab
- gd-is-forward-euler
- prox-is-backward-euler

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
