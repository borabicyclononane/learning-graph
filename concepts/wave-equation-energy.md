---
id: wave-equation-energy
title: Wave equations as anti-Hermitian first-order systems: unitary evolution and conserved energy
areas: [18.303]
prereqs: [pde-operators-as-linear-algebra, eigenfunction-expansion]
confusable: [pde-operators-as-linear-algebra]
shares_idea: [method-of-characteristics, staggered-leapfrog-scheme, momentum-heavy-ball, pml-complex-stretching]
sources: [sources/18.303/Lecture22.pdf#p1, sources/18.303/Lecture22.pdf#p2, sources/18.303/Lecture23.pdf#p1, sources/18.303/Lecture24.pdf#p1, sources/18.303/wave_equation.pdf#p1, sources/18.303/wave_equation.pdf#p2, sources/18.303/wave_equation.pdf#p3, sources/18.303/wave_equation.pdf#p4, sources/18.303/wave_equation.pdf#p5, sources/18.303/wave_equation.pdf#p6, sources/18.303/wave_equation.pdf#p7, sources/18.303/wave_equation.pdf#p8, sources/18.303/wave_equation.pdf#p9, sources/18.303/wave_equation.pdf#p10, sources/18.303/wave_equation.pdf#p11, sources/18.303/wave_equation.pdf#p13, sources/18.303/midterm.pdf#p1, sources/18.303/midtermsol.pdf#p1, sources/18.303/pset3.pdf#p1, sources/18.303/pset3sol.pdf#p1, sources/18.303/pset3sol.pdf#p2, sources/18.303/pset4.pdf#p2, sources/18.303/pset4sol.pdf#p2, sources/18.303/pset4sol.pdf#p3, sources/18.303/pml.pdf#p11, sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p5, sources/18.303/github-2023/midterm/midterm_soln.pdf#p1]
---

## Statement

The move: rewrite a second-order wave equation as a **first-order system** $\partial\mathbf w/\partial t=\hat D\mathbf w$ whose generator is **anti-Hermitian** ($\hat D^*=-\hat D$) in a suitably weighted inner product. Then oscillation (imaginary eigenvalues), orthogonal normal modes, unitary time evolution and a conserved energy all follow from one integration by parts; adding loss $-\sigma$ turns conservation into a decay estimate. "The key property of $\hat D$ for a wave equation is that it is anti-Hermitian, as opposed to a parabolic equation (e.g. a diffusion equation) where $\hat D$ is Hermitian and negative semi-definite" (sources/18.303/wave_equation.pdf#p1).

Scalar wave equation (handout notation, sources/18.303/wave_equation.pdf#p7-p8, eq. (10)): $b\nabla\cdot(a\nabla u)=\ddot u$ with $a,b>0$, $c=\sqrt{ab}$. Split as $a\nabla u=\dot{\mathbf v}$, $b\nabla\cdot\mathbf v=\dot u$:
$$\frac{\partial}{\partial t}\begin{pmatrix}u\\\mathbf v\end{pmatrix}=\underbrace{\begin{pmatrix}0&b\nabla\cdot\\a\nabla&0\end{pmatrix}}_{\hat D}\begin{pmatrix}u\\\mathbf v\end{pmatrix},\qquad(\mathbf w,\mathbf w')=\int\big(u^*b^{-1}u'+\mathbf v^*\cdot a^{-1}\mathbf v'\big)\,d^3x,$$
and $\hat D^*=-\hat D$ (Dirichlet or Neumann boundaries, or decay at infinity). Consequences:
$$\boxed{\frac{d}{dt}(\mathbf w,\mathbf w)=(\hat D\mathbf w,\mathbf w)+(\mathbf w,\hat D\mathbf w)=(\mathbf w,(\hat D+\hat D^*)\mathbf w)=0}$$
- $i\hat D$ is Hermitian, so $\hat D\mathbf W=-i\omega\mathbf W$ with $\omega$ real (oscillation $e^{-i\omega t}$, no decay or growth), and modes with different $\omega$ are orthogonal (wave_equation.pdf#p2, eq. (2)).
- $\hat U_t=e^{\hat Dt}$ is unitary, $\hat U_t^\dagger=e^{-\hat Dt}=\hat U_t^{-1}$ (p5).
- Block form $\hat D=\begin{pmatrix}0&\hat D_2\\\hat D_1&0\end{pmatrix}$ gives $-\hat D^2$ block-diagonal Hermitian PSD and the smaller problems $-\hat D_2\hat D_1W_1=\omega^2W_1$, recovered by $W_2=\frac i\omega\hat D_1W_1$ (p5-p6, eqs. (5)-(8)); for the scalar case $-b\nabla\cdot(a\nabla u)=\omega^2u$.

Read it as: Hermitian generator = decay (diffusion); anti-Hermitian generator = rotation in function space (waves). Everything "wave-like" is the anti-Hermitian property.

## Why it works

1. **Equivalence of the split** (Lecture22.pdf#p2): from $\partial_t\mathbf v=a\nabla u$ and $\partial_tu=b\nabla\cdot\mathbf v$, $\ddot u=b\nabla\cdot\dot{\mathbf v}=b\nabla\cdot(a\nabla u)$. The obvious $v=u_t$ gives "a somewhat unsymmetrical system of equations that is hard to analyze"; the symmetric split makes $\hat D$ off-diagonal with $\hat D_1=a\nabla$, $\hat D_2=b\nabla\cdot$.
2. **Anti-Hermitian by one integration by parts.** The weights cancel the coefficients: $(\mathbf w,\hat D\mathbf w')=\int[u^*\nabla\cdot\mathbf v'+\mathbf v^*\cdot\nabla u']$. Integrate each term by parts; the boundary term $\oint u^*\mathbf v'\cdot d\mathbf S$ (or its partner) vanishes for $u=0$ or $\mathbf v\cdot\mathbf n=0$ on the boundary, leaving $-\int[(\nabla u)^*\cdot\mathbf v'+(\nabla\cdot\mathbf v)^*u']=-(\hat D\mathbf w,\mathbf w')$ (wave_equation.pdf#p8; Lecture23.pdf#p1 does it for $a=b=1$ with $\int(uu'+\mathbf v\cdot\mathbf v')$, then with the weights $\int(uu'/b+\mathbf v\cdot\mathbf v'/a)$).
3. **Imaginary eigenvalues.** Either reprise the Hermitian proof: $\lambda(\mathbf w,\mathbf w)=(\mathbf w,\hat D\mathbf w)=-(\hat D\mathbf w,\mathbf w)=-\bar\lambda(\mathbf w,\mathbf w)$, so $\mathrm{Re}\,\lambda=0$; or note $\hat D=i\cdot(-i\hat D)$ with $-i\hat D$ Hermitian, so all Hermitian facts carry over with eigenvalues multiplied by $i$ (Lecture23.pdf#p1).
4. **Energy conservation** is the box: only $\hat D+\hat D^*$ enters $\frac d{dt}\|\mathbf w\|^2$. The proof never uses time-independence of $\hat D$: "shaking" $\hat D$ changes frequencies, not energy. But a time-dependent inner product $(\mathbf w,\mathbf w')=(\mathbf w,\hat P\mathbf w')_0$ (a time-varying medium) adds $(\mathbf w,\partial_t\hat P\,\mathbf w)_0$, which can break conservation (wave_equation.pdf#p4).
5. **Loss** (midterm P3, sources/18.303/midtermsol.pdf#p1): $\hat D_\sigma=\hat D-\sigma I$ under the plain product $\int\mathbf w^*\mathbf w'$ gives $\hat D_\sigma+\hat D_\sigma^*=-2\sigma I$, so $\frac d{dt}\|\mathbf w\|^2=-2\int\sigma|\mathbf w|^2<0$; if $\sigma\ge\sigma_0>0$ then $E(t)\le E(0)e^{-2\sigma_0t}$ (Grönwall). For an eigenpair, $(\mathbf w_n,(\hat D_\sigma+\hat D_\sigma^*)\mathbf w_n)=2\,\mathrm{Re}\,\lambda_n(\mathbf w_n,\mathbf w_n)$, hence $\mathrm{Re}\,\lambda_n=-(\mathbf w_n,\sigma\mathbf w_n)/(\mathbf w_n,\mathbf w_n)<0$ (move $\hat D_\sigma^*$ onto the left factor as an adjoint; $\mathbf w_n$ is not an eigenvector of $\hat D_\sigma^*$).

**Worked example** (taught directly; $a=b=1$ string on $[0,L]$, $u=0$ at the ends). Try $u=\sin(n\pi x/L)e^{-i\omega t}$. Then $-i\omega v=\partial_xu$ gives $v=\frac{in\pi}{\omega L}\cos(n\pi x/L)e^{-i\omega t}$, and $-i\omega u=\partial_xv=-\frac{i(n\pi/L)^2}{\omega}\sin(n\pi x/L)e^{-i\omega t}$ forces $\omega=\pm n\pi/L$: real, as promised, in $\pm$ pairs. Energy $\int(|u|^2+|v|^2)=\frac L2+\frac L2=L$ for all $t$: half "kinetic", half "potential". With constant loss $\sigma$ the same mode has $\lambda=-i\omega-\sigma$, matching $\mathrm{Re}\,\lambda=-(\mathbf w,\sigma\mathbf w)/(\mathbf w,\mathbf w)=-\sigma$.

## Variants and scaling up

- **Physical energies** (Lecture23.pdf#p1): string as springs and masses ($u=h_t$, $b=1/\rho$, $a=\kappa$, which needs $v=\kappa h_x$ (the tension); then $\int(u^2/b+v^2/a)=\int(\rho h_t^2+\kappa h_x^2)$ = kinetic + potential; see errata); pressure waves ($u=P$, $a=1/\rho$, $b=K$ the bulk modulus): $\int(\rho|\mathbf v|^2+P^2/K)$ (handout §6.2, wave_equation.pdf#p13); Maxwell with $(\mathbf w,\mathbf w')=\frac12\int[\mathbf E^*\cdot\varepsilon\mathbf E'+\mathbf H^*\cdot\mu\mathbf H']$, the electromagnetic energy (p8-p9); Schrödinger $\hat D=-\frac i\hbar\hat H$, conserved $\int|\psi|^2$ = probability (p10-p11).
- **One-way wave** $\partial_tu=-c\,\partial_xu$: $\hat D=-c\partial_x$ is anti-Hermitian under $\int u^*u'/c$, no block form (p10, §4).
- **Planewaves and Bloch waves** from translation symmetry (p3-p4, §1.2): [[symmetry-simultaneous-eigenfunctions]].
- **Harmonic sources** $Se^{-i\omega t}$ (p6-p8, §1.5): $(i\hat D-\omega)W=-iS$, a Hermitian operator (reciprocity up to a sign; true reciprocity uses an unconjugated product), and via the block form $(-\hat D_2\hat D_1-\omega^2)W_1=-i\omega S_1+\hat D_2S_2$ (eq. (9)), which for $a=b=1$ is the scalar Helmholtz operator $-(\nabla^2+\omega^2)$.
- **Evolving in $z$ instead of $t$** (§7): see [[waveguide-modes-evanescent]].
- **Mode picture** [other semester] (sources/18.303/github-2023/lecture_notes/lecture_13.pdf#p1-p5): $\|u(t)\|^2=\sum_k|\langle e_k,g\rangle|^2e^{2\mathrm{Re}\lambda_kt}$ by Parseval ([[eigenfunction-expansion]]), so $\mathrm{Re}\,\lambda_k=0$ for all $k$ conserves the norm (transport, particle in a box).
- **Discrete counterparts**: CN keeps $\|\mathbf w\|$ exactly for anti-Hermitian discretizations ($|R_{CN}(iy)|=1$, [[ode-stability-regions-stiffness]]); staggered leapfrog keeps the structure $D_v=-D_u^T$ and a modified energy ([[staggered-leapfrog-scheme]]; sources/18.303/Lecture24.pdf#p1).
- **PML**: the 1D PML equations $u_t=bv_x-\sigma_xu$, $v_t=au_x-\sigma_xv$ are exactly $\hat D_\sigma$ (sources/18.303/pml.pdf#p11; [[pml-complex-stretching]]).
- **Heavy ball** (taught directly): $\ddot x+\gamma\dot x+\nabla f(x)=0$ has $E=\frac12|\dot x|^2+f$ with $\dot E=-\gamma|\dot x|^2$, the same energy-decay argument as midterm P3 ([[momentum-heavy-ball]]).
- **d'Alembert**: on an infinite 1D domain the same equation has shape-preserving solutions $f(x\pm ct)$ ([[method-of-characteristics]]).

## Recognition

- A second-order-in-time equation whose solutions should oscillate: split into a first-order system and look for the inner product that makes $\hat D$ anti-Hermitian.
- "Show some quantity is conserved / decays": compute $\frac d{dt}(\mathbf w,\mathbf w)=(\mathbf w,(\hat D+\hat D^*)\mathbf w)$.
- "Show the eigenvalues have $\mathrm{Re}\,\lambda<0$" for a lossy wave operator: pair the eigen-equation with $\mathbf w_n$ and use $\hat D+\hat D^*$.
- Telling apart from [[pde-operators-as-linear-algebra]]: Hermitian negative definite means decay and real eigenvalues; anti-Hermitian means conservation and imaginary eigenvalues.

## Applications

- **Symmetric split and anti-Hermitian proof** for Dirichlet or Neumann BCs (sources/18.303/Lecture22.pdf#p1-p2; sources/18.303/Lecture23.pdf#p1).
- **Energies**: springs and masses, pressure waves, Maxwell, Schrödinger (sources/18.303/Lecture23.pdf#p1; sources/18.303/wave_equation.pdf#p8-p11, #p13).
- **Handout layer**: harmonic modes and $\pm\omega$ pairs (§1.1, wave_equation.pdf#p2), unitary $e^{\hat Dt}$ (§1.3, p4-p5), block form and $\omega^2$ problems (§1.4, p5-p6), time-varying medium vs time-varying $\hat D$ (p4).
- **Midterm P3** [exam, official solution]: lossy $\hat D_\sigma$: $\|\mathbf w\|^2$ decreasing, exponential decay for $\sigma\ge\sigma_0$, $\mathrm{Re}\,\lambda_n<0$ (sources/18.303/midterm.pdf#p1; sources/18.303/midtermsol.pdf#p1).
- **Pset 3 P1** [pset, official solution]: $(\mathbf u,\nabla\times\mathbf v)=(\nabla\times\mathbf u,\mathbf v)+\oint\bar{\mathbf u}\times\mathbf v\cdot d\mathbf S$; $\nabla\times$ self-adjoint under $\mathbf u\times\mathbf n|_{\partial\Omega}=0$; $\nabla\times\nabla\times$ PSD with nullspace $\nabla\phi$, so $\partial_t^2\mathbf E=-\nabla\times\nabla\times\mathbf E$ in a metal cavity has oscillating normal modes (sources/18.303/pset3.pdf#p1; sources/18.303/pset3sol.pdf#p1-p2).
- **Pset 4 P3(a-b)** [pset, official solution] with handout §1.5: a real harmonic force replaced by a complex one by linearity; the driven string's steady state solves $(-\partial_x^2-\omega^2)v=g$, self-adjoint, positive-definite iff $\omega<\pi/L$, indefinite above, singular at resonances $\omega=n\pi/L$ (sources/18.303/pset4.pdf#p2; sources/18.303/pset4sol.pdf#p2-p3; sources/18.303/wave_equation.pdf#p6-p8). Parts (c-e), the Green's functions, are in [[greens-functions-distributions]].
- **2023 midterm P1(b-c)** [exam, other semester, official key]: which of heat, Schrödinger and damped transport conserve or kill $\|u\|_{L^2}$ (key: Schrödinger and transport conserve; damped transport decays to zero) (sources/18.303/github-2023/midterm/midterm_soln.pdf#p1).
- **Saddle-point iterations**: Arrow-Hurwicz on a bilinear saddle is the leapfrog-type alternating update with a conserved quadratic (see [[staggered-leapfrog-scheme]]).

Note (errata): sources/18.303/Lecture23.pdf#p1 writes the springs-and-masses split as $u=\partial h/\partial t$, $v=\partial h/\partial x$ with $b=1/\rho$, $a=\kappa$ and conserved $\int(\rho u^2+\kappa v^2)$; with $v=h_x$ the split $\partial_tv=a\partial_xu$ forces $a=1$, so either $v=\kappa h_x$ (as above) or $a=1$, $b=\kappa/\rho$ (the conserved physical energy $\int(\rho h_t^2+\kappa h_x^2)$ is right either way). midtermsol.pdf#p1 labels part (b) "(i)"; pset3sol.pdf#p1 heads the curl problem "Problem 2" (it is P1 of pset3.pdf); wave_equation.pdf#p9 concludes "Thus, D̂ is Hermitian" for Maxwell (should be anti-Hermitian); the handout writes the split as $a\nabla u=\dot{\mathbf v}$, $b\nabla\cdot\mathbf v=\dot u$ while the lecture writes $\langle w,w'\rangle=\int(uu'/b+\mathbf v\cdot\mathbf v'/a)$ without conjugates; [other semester] F23 lecture_13.pdf#p4-p5 has typos in the particle-in-a-box example.

## Facets

- statement
- derivation
- recognition
- applications
- symmetric-first-order-split
- weighted-inner-product
- anti-hermitian-by-parts
- imaginary-eigenvalues
- orthogonal-normal-modes
- unitary-evolution
- energy-conservation
- energy-examples
- time-varying-medium-breaks-energy
- damping-energy-decay
- re-lambda-rayleigh-formula
- block-form-omega2-problems
- harmonic-source-helmholtz
- re-lambda-classification

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
