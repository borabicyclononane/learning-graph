---
id: pml-complex-stretching
title: Perfectly matched layers: absorbing layers by complex coordinate stretching
areas: [18.303]
prereqs: [wave-equation-energy, dispersion-group-velocity]
confusable: []
shares_idea: [wave-equation-energy, greens-functions-distributions, waveguide-modes-evanescent]
sources: [sources/18.303/Lecture32.pdf#p1, sources/18.303/pml.pdf#p2, sources/18.303/pml.pdf#p3, sources/18.303/pml.pdf#p4, sources/18.303/pml.pdf#p5, sources/18.303/pml.pdf#p6, sources/18.303/pml.pdf#p7, sources/18.303/pml.pdf#p8, sources/18.303/pml.pdf#p9, sources/18.303/pml.pdf#p10, sources/18.303/pml.pdf#p11, sources/18.303/pml.pdf#p12, sources/18.303/pml.pdf#p13, sources/18.303/pml.pdf#p14, sources/18.303/pml.pdf#p15, sources/18.303/pml.pdf#p16, sources/18.303/midterm.pdf#p1, sources/18.303/pset5.pdf#p2, sources/18.303/pset5sol.pdf#p2, sources/18.303/pset5sol.pdf#p3]
---

## Statement

The move: to simulate waves radiating into infinite space on a finite grid, surround the region of interest with a **layer** in which the outgoing solution is **analytically continued onto a complex contour** $\tilde x=x+if(x)$, $\frac{df}{dx}=\frac{\sigma_x(x)}\omega$. In real coordinates this is the single substitution (sources/18.303/pml.pdf#p8, eq. (7))
$$\boxed{\frac{\partial}{\partial x}\ \to\ \frac1{1+i\frac{\sigma_x(x)}\omega}\frac{\partial}{\partial x}},\qquad e^{ikx}\ \to\ e^{ikx}\,e^{-\frac k\omega\int^x\sigma_x(x')dx'}\quad(8).$$
Outgoing waves decay exponentially where $\sigma_x>0$ and are **unchanged** where $\sigma_x=0$, so the layer is reflectionless before discretization; then truncate with any wall behind it.

Read it as: a radiating solution $W(y,z)e^{i(kx-\omega t)}$ is analytic in $x$, so evaluating it along a deformed contour changes nothing on the part of the contour that stays real, and on the part that leaves the real axis $e^{ik\tilde x}$ decays. The $1/\omega$ makes the decay rate $\propto k/\omega=1/c_x$, the same for all frequencies in a dispersionless medium.

Builds on: [[wave-equation-energy]] (the 1D time-domain PML is exactly the lossy operator $\hat D_\sigma$ of midterm P3-P4, whose energy decays) and [[dispersion-group-velocity]] (the decay rate is $k/\omega$, the inverse phase velocity along $x$, and $k>0$ assumes phase and group velocity agree in sign). The analytic-continuation step is the only new idea.

## Why it works

1. **Three steps** (pml.pdf#p5-p6): (i) in infinite space, analytically continue solutions and equations to a complex $x$ contour; (ii) change variables back to the real part $x$, which turns the stretch into complex "materials"; (iii) truncate inside the layer, where the solution is exponentially small, with any boundary condition.
2. **Same equation on the contour** (p8): the medium is $x$-invariant in the layer, so $x$ enters only through $\partial/\partial x$, and the derivative of an analytic function is the same along any complex direction. Chain rule: $\partial_{\tilde x}=\frac1{1+if'(x)}\partial_x$.
3. **Decay** (p8-p9): $e^{ik\tilde x}=e^{ikx}e^{-kf(x)}$ and $f=\int\sigma_x/\omega$ give (8). For $k>0$ (outgoing in $+x$) it decays; in the $-x$ layer $k<0$ and the same positive $\sigma_x$ decays toward $-\infty$ (§3.4).
4. **Reflectionless**: where $\tilde x=x$ the continued solution is the original one, so nothing reflects from where $\sigma_x$ turns on, even discontinuously (in the continuum).

**Worked example** (taught directly). Vacuum, $c=1$, normal incidence ($k/\omega=1$), constant $\sigma_0$ in a layer of thickness $d$ backed by a hard wall. The wave returning after the round trip has amplitude $e^{-2\sigma_0d}$ for every frequency: $\sigma_0d=3$ gives $e^{-6}\approx0.0025$. At angle $\theta$ from the normal $k_x/\omega=\cos\theta$, so the round trip gives $e^{-6\cos\theta}$: $\approx0.032$ at $55^\circ$, and $\to1$ at glancing incidence (§7.2).

## Variants and scaling up

- **Why a layer** (pml.pdf#p2-p4, §1): hard walls reflect because waves decay only like $r^{-(d-1)/2}$; real coordinate remaps ($\tilde x=\tanh x$) make the solution oscillate infinitely fast near the edge, which acts like a wall; absorbing boundary *conditions* are exact only in 1D or at a few angles. Berenger (1994) used an absorbing *layer*; split-field PML and UPML (anisotropic absorbing materials) are both complex coordinate stretchings, and "coordinate transformation = transformed materials" (§3.5, p10).
- **Time domain** (pml.pdf#p10-p12, §4): in 1D the $1/\omega$ cancels after multiplying by $1+i\sigma_x/\omega$: $u_t=bv_x-\sigma_xu$, $v_t=au_x-\sigma_xv$ (no auxiliary field; with $a=b=1$ this is the lossy $\hat D_\sigma$ of **midterm P3-P4**, sources/18.303/midterm.pdf#p1). In 2D one auxiliary field $\psi$ with $\psi_t=b\sigma_x\partial_yv_y$ and $u_t=b\nabla\cdot\mathbf v-\sigma_xu+\psi$, $\partial_tv_x=a\partial_xu-\sigma_xv_x$: an anisotropic absorber (the auxiliary-differential-equation approach). The wave equation is written as the first-order $(u,\mathbf v)$ system in the first place "in order to use a staggered-grid leapfrog discretization" (pml.pdf#p5; [[staggered-leapfrog-scheme]]); this is not the same as Berenger's split-field PML.
- **Discretization** (§3.3, §7.1, p9, p14): the discrete layer is no longer reflectionless; turn $\sigma_x$ on quadratically or cubically over about half a wavelength (adiabatic theorem), and resolution helps.
- **Evanescent waves** (§6, p13-p14): for $k=i\kappa$, real $\sigma$ only adds oscillation $e^{-\kappa x-i\sigma x/\omega}$ (eq. (9)); a complex $\sigma_x$ with $\mathrm{Im}\,\sigma_x<0$ (a real stretching) speeds their decay, at the cost of faster oscillation of propagating waves: "everything in moderation".
- **Inhomogeneous media** (§5, p13): still reflectionless if the medium is $x$-invariant in the layer (a waveguide entering the PML; radiating solutions are then its modes, [[waveguide-modes-evanescent]]).
- **Failures** (§7.2-§7.3, p15-p16): absorption $\propto\cos\theta$ vanishes at glancing incidence (mitigated since all angles stay below about $55^\circ$ when sources are central and the cell is cubic); media not invariant along $x$ (angled waveguides, photonic crystals); backward-wave modes, where either sign of $\sigma$ makes some mode grow.

## Recognition

- A wave simulation on an open domain (radiation, scattering, waveguide terminations): terminate with PML, not a hard wall or an ABC.
- "Why $\sigma/\omega$ rather than $\sigma$?": frequency-independent attenuation.
- Spurious reflections in a PML run: too abrupt a turn-on, glancing waves, evanescent fields, or a medium that varies along the PML direction.

## Applications

- **Derivation** (continue, change variables, truncate), layers in $\pm x,\pm y,\pm z$ and corners; lecture animations not local (sources/18.303/pml.pdf#p5-p9; sources/18.303/Lecture32.pdf#p1).
- **Why not walls, remaps or ABCs; UPML = materials** (sources/18.303/pml.pdf#p2-p4, #p10).
- **1D and 2D time-domain PML** (sources/18.303/pml.pdf#p10-p12), = midterm P3-P4's $\hat D_\sigma$ in 1D [exam] (sources/18.303/midterm.pdf#p1).
- **Pset 5 P2(a)(ii)** [pset, official solution]: the outgoing (Sommerfeld) condition that PML imitates: with $e^{-i\omega t}$, $e^{i\omega r}/r$ is outgoing and $e^{-i\omega r}/r$ incoming, giving $G=e^{i\omega|\mathbf x-\mathbf x'|}/(4\pi|\mathbf x-\mathbf x'|)$ for $-\nabla^2-\omega^2$ (sources/18.303/pset5.pdf#p2; sources/18.303/pset5sol.pdf#p2-p3; the Green's-function computation is [[greens-functions-distributions]]).

Note (errata): pset5.pdf#p2 calls P2 "the multidimensional version of problem 2 from pset 5" (it is pset 4 P3) and has a stray "(κ > 0)".

## Facets

- statement
- derivation
- recognition
- applications
- absorbing-layer-not-condition
- complex-coordinate-stretching
- stretched-derivative
- reflectionless-continuum
- frequency-independent-decay
- gradual-turn-on
- time-domain-pml-1d
- auxiliary-field-2d
- evanescent-real-stretch
- pml-failure-modes

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
