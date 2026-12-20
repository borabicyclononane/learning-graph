---
id: dispersion-group-velocity
title: Dispersion relations, phase velocity and group velocity
areas: [18.303]
prereqs: [wave-equation-energy, eigenfunction-expansion]
confusable: []
shares_idea: [staggered-leapfrog-scheme, waveguide-modes-evanescent, eigenvalue-perturbation-hellmann-feynman, method-of-characteristics, fft-dft]
sources: [sources/18.303/Lecture24.pdf#p1, sources/18.303/Lecture25.pdf#p1, sources/18.303/Lecture28.pdf#p1, sources/18.303/Lecture33.pdf#p1, sources/18.303/fourier_disp.pdf#p1, sources/18.303/fourier_disp.pdf#p2, sources/18.303/fourier_disp.pdf#p3, sources/18.303/fourier_disp.pdf#p4, sources/18.303/fourier_disp.pdf#p5, sources/18.303/fourier_disp.pdf#p6, sources/18.303/fourier_disp.pdf#p7, sources/18.303/fourier_disp.pdf#p8, sources/18.303/fourier_disp.pdf#p9, sources/18.303/fourier_disp.pdf#p10, sources/18.303/fourier_disp.pdf#p11, sources/18.303/waveguide.pdf#p1, sources/18.303/course-pages.txt]
---

## Statement

The move: plug a planewave $u=e^{i(kx-\omega t)}$ into a constant-coefficient wave equation (continuous, discrete, or the reduced problem of a waveguide) to get the **dispersion relation** $\omega(k)$. A planewave is infinitely extended, so it "can never be said to 'leave' or 'arrive' anywhere"; to ask how fast a signal travels, write a pulse as a Fourier superposition of planewaves and **Taylor-expand $\omega(k)$ about the carrier $k_0$**. The envelope moves at the **group velocity** $v_g=d\omega/dk$, the ripples at the **phase velocity** $v_p=\omega/k$, and a $k$-dependent $v_g$ spreads ("disperses", chirps) the pulse (sources/18.303/fourier_disp.pdf#p1-p2, #p6-p7).

For $u(x,0)=f(x)$ with $\hat f$ concentrated near $k_0$ (sources/18.303/fourier_disp.pdf#p6-p7):
$$u(x,t)=\frac1{\sqrt{2\pi}}\int\hat f(k)e^{i[kx-\omega(k)t]}dk\ \approx\ \boxed{f\big(x-\omega'(k_0)t\big)\,e^{-i[\omega(k_0)-\omega'(k_0)k_0]t}}$$
After a distance $L$ a pulse of duration $T$ spreads in time by about $L\frac{d^2k}{d\omega^2}\frac1T$ (sources/18.303/fourier_disp.pdf#p8).

Read it as: the envelope only sees $\omega$ to first order around $k_0$, so it rides at the slope $d\omega/dk$; curvature of $\omega(k)$ is what spreads it.

Builds on: [[eigenfunction-expansion]] (planewaves are the eigenfunctions of a translation-invariant operator, and any solution is their superposition) and [[wave-equation-energy]] (real $\omega$ for anti-Hermitian $\hat D$); this concept adds only the one-term Taylor expansion of $\omega(k)$ inside the Fourier integral.

## Why it works

1. Each Fourier component $\hat f(k)e^{ikx}$ evolves as $e^{-i\omega(k)t}$ (it is an eigenfunction).
2. Since $\hat f\approx0$ away from $k_0$, replace $\omega(k)$ by $\omega(k_0)+\omega'(k_0)(k-k_0)$. The integral becomes $\frac1{\sqrt{2\pi}}\int\hat f(k)e^{ik[x-\omega'(k_0)t]}dk\cdot e^{-i[\omega(k_0)-\omega'(k_0)k_0]t}$ (expand: $kx-\omega(k_0)t-\omega'(k_0)(k-k_0)t=k[x-\omega'(k_0)t]-[\omega(k_0)-\omega'(k_0)k_0]t$): the first factor is $f$ shifted by $\omega'(k_0)t$, the second a $k$-independent phase.
3. Spreading: a pulse of width $\sigma$ has $\Delta k\sim1/\sigma$, so $\Delta\omega\sim v_g\Delta k=1/T$; after distance $L$ the arrival-time spread is $L\,\Delta(1/v_g)\approx L\frac{d(1/v_g)}{d\omega}\Delta\omega=L\frac{d^2k}{d\omega^2}\frac1T$ (sources/18.303/fourier_disp.pdf#p8).
4. No dispersion without a scale: $c^2u_{xx}=u_{tt}$ is invariant under $x\to sx$, $t\to st$, so the speed cannot depend on wavelength: $\omega=ck$, $v_g=v_p=c$ (sources/18.303/fourier_disp.pdf#p8).

**Worked example** (taught directly). Metal-walled tube of width $L$, band $\omega_1(k)=\sqrt{(\pi/L)^2+k^2}$ with $c=1$ (sources/18.303/waveguide.pdf#p1). Then $v_g=k/\omega$ and $v_p=\omega/k$, so $v_gv_p=1=c^2$. At $k=\pi/L$: $\omega=\sqrt2\pi/L$, $v_g=1/\sqrt2$, $v_p=\sqrt2$. As $k\to0$ (cutoff) $v_g\to0$ and $v_p\to\infty$; as $k\to\infty$ $v_g\to1$ (Lecture28.pdf#p1). The faster-than-$c$ phase velocity carries no signal.

## Variants and scaling up

- **Three sources of dispersion** (sources/18.303/fourier_disp.pdf#p9-p11): (1) **numerical**: $\Delta x$, $\Delta t$ set length and time scales, so "speed depends strongly on $k\Delta x$" ([[staggered-leapfrog-scheme]]: $v_g=c\cos(k\Delta x/2)/\cos(\omega\Delta t/2)\to0$ at $k=\pi/\Delta x$); (2) **material**: $c$ depends on $\omega$ because "matter does not polarize instantly"; with $\hat\chi(\omega)=c^2(\omega)$ the frequency-domain product $\hat\chi\,\partial_x^2\hat u=-\omega^2\hat u$ becomes the time-domain convolution $\chi*u_{xx}=u_{tt}$ (a non-instantaneous response); causality forces $\chi(\tau)=0$ for $\tau<0$, which with complex analysis gives the Kramers-Kronig relations, and complex $\hat\chi$ means loss (vocab); (3) **waveguide / geometric**: the cross-section sets a length scale ([[waveguide-modes-evanescent]]).
- **Examples of $\omega(k)$** (fourier_disp.pdf#p1): $\omega=c|k|$; centre-difference waves $\omega=\pm\frac2{\Delta t}\sin^{-1}(\frac{c\Delta t}{\Delta x}\sin\frac{k\Delta x}2)$; 1D Schrödinger $\omega=\hbar k^2/2m$ (dispersive even in vacuum).
- **Why d'Alembert looked "suspiciously unphysical"**: $f(x\pm ct)$ keeps its shape even for a triangle wave; real $c$ depends on $\omega$ (sources/18.303/Lecture25.pdf#p1; telling-apart point with [[method-of-characteristics]]).
- **Group velocity as energy velocity** (ses33): $d\omega/dk$ evaluated by Hellmann-Feynman equals energy flux over energy density ([[eigenvalue-perturbation-hellmann-feynman]]; sources/18.303/Lecture33.pdf#p1).
- **Fourier machinery** (fourier_disp.pdf#p3-p5, "first five pages" covered in ses25): Fourier series → DTFT → FT, Parseval, uncertainty (a narrow pulse has a wide spectrum, sinc example); teach only what the packet argument needs ([[fft-dft]] for the discrete side).
- Higher dimensions: $\mathbf v_g=\nabla_{\mathbf k}\omega$ (vocab).

## Recognition

- "How fast does a pulse / signal / energy travel?": $d\omega/dk$, not $\omega/k$.
- A pulse that spreads or chirps: $\omega(k)$ is curved; quantify by $d^2k/d\omega^2$.
- Any linear constant-coefficient evolution (PDE or stencil): plug in $e^{i(kx-\omega t)}$ to get $\omega(k)$; complex $\omega$ means growth or decay (this is von Neumann analysis read differently).
- Equation with no intrinsic length or time scale: no dispersion.

## Applications

- **Dispersion examples and packets** (sources/18.303/fourier_disp.pdf#p1-p5; ses25 "Went over handout, first five pages", sources/18.303/Lecture25.pdf#p1).
- **Group-velocity derivation, GVD, chirped pulse, spreading estimate, scale invariance** (sources/18.303/fourier_disp.pdf#p6-p8; ses26, which has no summary file: sources/18.303/course-pages.txt).
- **Sources of dispersion**: numerical, material (convolution, causality, Kramers-Kronig, loss), waveguide (sources/18.303/fourier_disp.pdf#p9-p11; ses27, no summary file).
- **Waveguide bands** $\omega_n=\sqrt{(n\pi/L)^2+k^2}$: $v_g\to0$, $v_p\to\infty$ at cutoff, $v_g\to c$ as $k\to\infty$ (sources/18.303/waveguide.pdf#p1; sources/18.303/Lecture28.pdf#p1).
- **Leapfrog numerical dispersion**: matches $\omega=c|k|$ for small $k$, large mismatch near $\pi/\Delta x$ (sources/18.303/Lecture24.pdf#p1; [[staggered-leapfrog-scheme]]).

Note (errata): the handout is handwritten (read from page images). sources/18.303/fourier_disp.pdf#p7 writes the $k$-independent phase as $e^{+i[\omega(k_0)-\omega'(k_0)k_0]t}$; with the planewave $e^{i[kx-\omega t]}$ of #p6 it is $e^{-i[\omega(k_0)-\omega'(k_0)k_0]t}$ (corrected above; it does not affect $v_g$).

## Facets

- statement
- derivation
- recognition
- applications
- dispersion-relation
- phase-velocity
- group-velocity
- packet-taylor-expansion
- gvd-chirp
- spreading-estimate
- scale-invariance-no-dispersion
- numerical-dispersion
- material-dispersion-convolution
- causality-kramers-kronig-vocab
- waveguide-dispersion

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
