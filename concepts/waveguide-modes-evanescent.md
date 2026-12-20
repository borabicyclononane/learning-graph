---
id: waveguide-modes-evanescent
title: Waveguides: separable modes, reduced eigenproblems, evanescent waves, total internal reflection
areas: [18.303]
prereqs: [separation-of-variables, min-max-rayleigh, dispersion-group-velocity]
confusable: []
shares_idea: [symmetry-simultaneous-eigenfunctions, greens-functions-distributions, pml-complex-stretching, wave-equation-energy]
sources: [sources/18.303/Lecture28.pdf#p1, sources/18.303/Lecture29.pdf#p1, sources/18.303/Lecture30.pdf#p1, sources/18.303/Lecture31.pdf#p1, sources/18.303/waveguide.pdf#p1, sources/18.303/waveguide.pdf#p2, sources/18.303/waveguide.pdf#p3, sources/18.303/waveguide.pdf#p4, sources/18.303/slow_wave.pdf#p2, sources/18.303/slow_wave.pdf#p3, sources/18.303/slow_wave.pdf#p4, sources/18.303/slow_wave.pdf#p5, sources/18.303/slow_wave.pdf#p6, sources/18.303/slow_wave.pdf#p7, sources/18.303/wave_equation.pdf#p15, sources/18.303/wave_equation.pdf#p16, sources/18.303/github-fall14/Waveguide-Modes.ipynb#cell2, sources/18.303/github-fall14/Waveguide-Modes.ipynb#cell17, sources/18.303/github-fall14/waveguide-movies/]
---

## Statement

The move: in a wave system invariant along $z$, **separate** $u=u_k(\mathbf x_\perp)e^{i(kz-\omega t)}$ and solve the **reduced eigenproblem** $\hat A_ku_k=-\omega^2u_k$, $\hat A_k=e^{-ikz}\hat Ae^{ikz}$ (for $\hat A=\nabla^2$; an operator with no $z$-derivatives, still self-adjoint and definite), to get bands $\omega_n(k)$ (sources/18.303/Lecture29.pdf#p1). Below a band's cutoff, $k$ is imaginary (**evanescent**), which is allowed only near whatever breaks the translation symmetry (a source, an end). A waveguide is a system where some $u_k$ are **guided** (square-integrable over the cross-section). Phase matching at an interface gives Snell's law and total internal reflection, and the **min-max theorem proves that slow regions guide**.

Hollow tube of width $L$ with Dirichlet walls (sources/18.303/waveguide.pdf#p1-p2; Lecture28.pdf#p1): $u_k''-k^2u_k=-\omega^2u_k$, so
$$\boxed{u_{k,n}=\sin\frac{n\pi x}L,\qquad\omega_n(k)=\pm\sqrt{(n\pi/L)^2+k^2},\qquad k_n(\omega)=\pm\sqrt{\omega^2-(n\pi/L)^2}}$$
real (propagating) for $|\omega|\ge n\pi/L$, imaginary (evanescent) below that cutoff.

Read it as: translation symmetry turns a $d$-dimensional eigenproblem into a family of $(d-1)$-dimensional ones labelled by $k$; each mode has a low-frequency cutoff, and below it the mode can exist only as an exponentially decaying tail.

Builds on: [[separation-of-variables]] (the $e^{ikz}$ factor), [[min-max-rayleigh]] (the guiding proof is one trial function in the Rayleigh quotient), and [[dispersion-group-velocity]] (bands $\omega_n(k)$, $v_g\to0$ at cutoff). Symmetry is why the separation works ([[symmetry-simultaneous-eigenfunctions]]).

## Why it works

1. **Reduced operator.** $\hat A(e^{ikz}u_k)=-\omega^2e^{ikz}u_k$; multiply by $e^{-ikz}$. For $\hat A=\nabla^2$: $\hat A_k=\nabla_\perp^2-k^2$. $\hat A_k$ is self-adjoint and definite if $\hat A$ is (Lecture29.pdf#p1).
2. **Evanescent modes.** For fixed real $\omega$, solve the band for $k$: $k_n=\pm\sqrt{\omega^2-(n\pi/L)^2}$; below cutoff $k_n=\pm i|k_n|$ and $e^{ik_nz}$ grows or decays. In an infinite uniform guide growing solutions are excluded, so evanescent modes need a broken symmetry (sources/18.303/waveguide.pdf#p2; Lecture28.pdf#p1 by Taylor-expanding the band near cutoff).
3. **Snell and TIR** (Lecture30.pdf#p1). Continuity at the interface $x=0$ for all $y$ and $t$ forces equal $k_y$ and equal $\omega$; with $k_y=(\omega/c)\sin\theta$ this gives equal angles and $\frac1{c_1}\sin\theta_1=\frac1{c_2}\sin\theta_2$. If $c_1<c_2$ and $\theta_1$ is large, no real $\theta_2$ exists: total internal reflection, with an evanescent field in $c_2$. The modes of the $c_2$ region fill the "light cone" $\omega\ge c_2|k|$; guided modes lie below it.
4. **Slow regions guide** (sources/18.303/slow_wave.pdf#p5-p6). Convention there: $\hat A=-c^2\nabla^2$, inner product $\int\bar uv/c^2$, $\hat A_k=c^2(-\partial_x^2+k^2)$, $\hat A_ku_k=\omega^2u_k$. By min-max, $\omega_1^2\le R\{u\}$ for every trial $u$, so it suffices to find $u$ with $R\{u\}<c_0^2k^2$, i.e. $\int(|u'|^2+k^2|u|^2)<c_0^2k^2\int|u|^2/c^2$. Write $1/c^2=1/c_0^2+\Delta(x)$ with $\int\Delta>0$ ("slow on average") and $\int|\Delta|<\infty$; the $k^2|u|^2$ terms cancel, and with $u=e^{-|x|/L}$ ($\int|u'|^2=1/L$) the condition is $\frac1L<c_0^2k^2\int\Delta\,e^{-2|x|/L}dx$. As $L\to\infty$ the left side $\to0$ and the right side $\to c_0^2k^2\int\Delta>0$ (dominated convergence), so some finite $L$ works: a guided mode exists for every $k\ne0$.

**Worked example** (taught directly). Tube, source at $\omega=2.5\pi/L$: $k_1=\sqrt{6.25-1}\,\pi/L=2.29\pi/L$ and $k_2=\sqrt{6.25-4}\,\pi/L=1.5\pi/L$ propagate; $k_3=i\sqrt{9-6.25}\,\pi/L=1.66i\,\pi/L$, so mode 3 decays like $e^{-5.2|z|/L}$ away from the source. Raising $\omega$ past $3\pi/L$ turns it into a third propagating mode ("more and more modes" as the source frequency rises).

## Variants and scaling up

- **$\delta$-source in a tube** (sources/18.303/waveguide.pdf#p2-p4; Lecture29.pdf#p1): solve the Helmholtz problem $(\hat A+\omega^2)u=f$, $f=\delta(x-L/2)\delta(z)$, as $\sum_nc_n\sin\frac{n\pi x}Le^{ik_n|z|}$; continuity of $u$ and a jump in $\partial_zu$ at $z=0$ give $c_n=\frac{\sin(n\pi/2)}{ik_nL}$, so only odd $n$ (modes symmetric about the centre) appear: $u=\sum_{n\text{ odd}}\frac{(-1)^{(n-1)/2}}{ik_nL}\sin\frac{n\pi x}Le^{ik_n|z|}$, a sum of waves propagating away and evanescent waves decaying away. It blows up at each cutoff, but the time-domain solution stays finite because $1/k_n$ is an integrable singularity in $\omega$ ([[greens-functions-distributions]]).
- **Mode beating**: $n=1$ and $n=2$ at the same $\omega$ zig-zag between the walls with period $\pi/\Delta k$ (Lecture28.pdf#p1).
- **Dimension scaling** (slow_wave.pdf#p6-p7): with $u=\psi(x/L)$, the gradient term scales as $1/L^2$ and the gain as $(h/L)^d$. One transverse dimension: weak guiding always; $d=2$ borderline (still true, but the proofs are much harder); $d>2$ needs a strong enough "well". Same as bound states of $-\nabla^2+V$ with $-\Delta$ playing $V$.
- **Evolving in $z$** (sources/18.303/wave_equation.pdf#p15-p16, handout §7): for harmonic fields, $\partial_z\mathbf w=\hat D\mathbf w$ with $\hat D$ anti-Hermitian in the indefinite "flux" product $\int(U^*V_z'+U'V_z^*)$; propagating (real-$\beta$) modes carry flux, evanescent ones have $(W,W)=0$; modes are orthogonal under the unconjugated product $(W^*,W')=0$.
- **Numerics** [demo] (ses31 notebook, sources/18.303/github-fall14/Waveguide-Modes.ipynb#cell2-cell17): FD reduced problem $[-\frac d{dx}c\frac d{dx}+k^2c]u_k=\omega^2u_k$ for $\nabla\cdot c\nabla u=\ddot u$ with a dip $c=1-(1-c_1)e^{-2x^2}$, $c_1=0.5$; guided bands lie below the light line $\omega=k$; the fundamental is guided for every $k>0$ (delocalizing as $k\to0$), higher modes have cutoffs; then a slab as a generalized Hermitian eigenproblem $Ax=\omega^2Bx$, $B=c^{-2}$.
- PML can terminate a waveguide that runs into the boundary ([[pml-complex-stretching]]).

## Recognition

- A medium uniform in one direction: separate $e^{ikz}$ and work with $\hat A_k$.
- "Does this structure trap waves?": find a trial function with Rayleigh quotient below the light cone.
- Source or termination in a guide, or frequency below cutoff: include evanescent modes (imaginary $k$).
- Interfaces between different speeds: match $\omega$ and the tangential $k$ (Snell, TIR).

## Applications

- **Tube modes, cutoffs, hyperbolic bands, mode beating, quantized-conductance analogue, evanescent modes below cutoff** (sources/18.303/Lecture28.pdf#p1; sources/18.303/waveguide.pdf#p1). Movies of metal-wall, vacuum and $c=1$ core in $c=2$ guides [demo, local but not viewed] (sources/18.303/github-fall14/waveguide-movies/).
- **General reduced eigenproblem; "guided" = square-integrable** (sources/18.303/Lecture29.pdf#p1; sources/18.303/slow_wave.pdf#p2-p3).
- **$\delta$-source modal sum** (sources/18.303/waveguide.pdf#p2-p4).
- **Snell, equal angles, TIR, light cone** (sources/18.303/Lecture30.pdf#p1; light cone and guided bands for a slow strip, $c_1=0.5$, $c_0=1$, $h=1$: sources/18.303/slow_wave.pdf#p3-p4, Fig. 1).
- **Variational proof of slow-wave guiding** and dimension scaling (sources/18.303/slow_wave.pdf#p5-p7; sources/18.303/Lecture31.pdf#p1).
- **Flux form, zero-flux evanescent modes** (sources/18.303/wave_equation.pdf#p15-p16).

Note (errata): sign conventions differ: Lecture28/29 and waveguide.pdf use $\hat A=\nabla^2$ with eigenvalue $-\omega^2$, slow_wave.pdf uses $\hat A=-c^2\nabla^2$ with $+\omega^2$. waveguide.pdf#p4 (lower, time-domain formula) writes $(-1)^{(n+1)/2}$; the correct sign is $(-1)^{(n-1)/2}$ as on p4 top and p3. slow_wave.pdf#p2 writes $\langle u,\hat Au\rangle=\int c^2|\nabla u|^2\le0$ (should be $\ge0$, as the next paragraph's $\lambda\ge0$ requires).

## Facets

- statement
- derivation
- recognition
- applications
- separable-modes
- reduced-operator-Ak
- dispersion-bands
- cutoff
- evanescent-imaginary-k
- helmholtz-frequency-domain
- delta-source-modal-sum
- snell-phase-matching
- tir-light-cone
- slow-wave-variational-proof
- dimension-scaling
- flux-form-evanescent-zero-flux

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
