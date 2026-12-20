---
id: integral-equations-born-series
title: Integral equations from Green's functions: images, boundary sources, Born series
areas: [18.303]
prereqs: [greens-functions-distributions]
confusable: []
shares_idea: [stationary-iterations-splitting, maximum-principle]
sources: [sources/18.303/Lecture17.pdf#p1, sources/18.303/Lecture18.pdf#p1, sources/18.303/Lecture19.pdf#p1, sources/18.303/Lecture19.pdf#p2, sources/18.303/Lecture20.pdf#p1, sources/18.303/inhomog_notes.pdf#p1, sources/18.303/inhomog_notes.pdf#p2, sources/18.303/inhomog_notes.pdf#p3, sources/18.303/inhomog_notes.pdf#p4, sources/18.303/inhomog_notes.pdf#p5, sources/18.303/inhomog_notes.pdf#p6, sources/18.303/pset5sol.pdf#p2]
---

## Statement

The move: write the solution in a complicated medium as the free-space (homogeneous) Green's function acting on the true source plus an integral over unknown induced sources, at the boundary or at the inhomogeneities. The result is an integral equation; if the inhomogeneity is weak, iterate it once (Born approximation).

Setting (SGJ's inhomogeneous-media notes): $-\nabla^2G_0(x,x')=\delta(x-x')$, $G_0=\frac1{4\pi|x-x'|}$ in $\mathbb R^3$, and $u=\int_\Omega G_0(x,x')f(x')\,d^nx'$ solves $-\nabla^2u=f$ in a homogeneous medium (sources/18.303/inhomog_notes.pdf#p1). For a variable coefficient $c(x)>0$:

- $-c\nabla^2u=f$: just $-\nabla^2u=f/c$, so $G(x,x')=G_0(x,x')/c(x')$.
- $-\nabla\cdot(c\nabla u)=f$: expand $\nabla\cdot(c\nabla u)=\nabla c\cdot\nabla u+c\nabla^2u$, giving $-\nabla^2u=\frac fc+\nabla\ln c\cdot\nabla u$ (using $\nabla c/c=\nabla\ln c$), hence the **volume integral equation**
$$u(x)=\int_\Omega G_0(x,x')\Big[\frac{f(x')}{c(x')}+\nabla'\ln c(x')\cdot\nabla'u(x')\Big]d^nx',\tag{2}$$
with $u$ on both sides (a second-kind equation). Write $u_0=\int G_0f/c$ ("incident") and $\hat Bu=\int G_0\,\nabla'\ln c\cdot\nabla'u$ ("scattered"), so $u=u_0+\hat Bu$ and
$$\boxed{u=(1-\hat B)^{-1}u_0=\sum_{k\ge0}\hat B^ku_0\approx u_0+\hat Bu_0}$$
The series is the Born-Dyson series; truncating after one term is the **Born approximation**, valid when $\nabla c$ is small (the notes: $\hat B^k\sim|\nabla c|^k$).

Piecewise-constant $c$ ($c_1$ in a volume $V$, $c_2$ outside, outward normal $\hat n$): $\nabla\ln c=\ln(c_2/c_1)\,\hat n\,\delta(\partial V)$ and (2) becomes the **surface integral equation**
$$u=u_0+\ln(c_2/c_1)\oint_{\partial V}G_0\,\nabla'u\cdot d\vec A'\tag{3}$$
which is not quite right because $\nabla u\cdot\hat n$ jumps across the interface (only $c\nabla u\cdot\hat n$ is continuous). Using $\nabla\ln c\cdot\nabla u=\nabla(-1/c)\cdot c\nabla u$, the corrected equation is
$$u=u_0+\Big(\frac1{c_1}-\frac1{c_2}\Big)\oint_{\partial V}G_0\,[c\nabla'u]\cdot d\vec A'\tag{4}$$
(sources/18.303/inhomog_notes.pdf#p2-p3).

Read it as: homogeneous regions are handled exactly by $G_0$; the inhomogeneity (or boundary) acts as an extra source layer whose strength depends on the unknown $u$; solving for that layer is the whole problem. A small inclusion shows up at a distance as a dipole.

Builds on: [[greens-functions-distributions]] (the free-space $G_0$ and the "$u=\int Gf$" representation, and delta-function sources), and the Neumann series $(1-\hat B)^{-1}=\sum\hat B^k$ of linear algebra (the same series as the Jacobi/stationary iterations of [[stationary-iterations-splitting]]). The new move is to treat the unknown solution itself as a source.

## Why it works

1. **Method of images read as boundary sources.** For $\Omega=\{z>0\}$ with Dirichlet BC, $G(x,x')=\frac1{4\pi}\big(\frac1{|x-x'|}-\frac1{|x-x''|}\big)$, $x''$ the mirror image of $x'$ (sources/18.303/Lecture17.pdf#p1). Now define $u$ on all of $\mathbb R^3$ as this function for $z>0$ and $0$ for $z<0$. Then $-\nabla^2u=\delta(x-x')$ for $z>0$, $0$ for $z<0$, and at $z=0$ the slope discontinuity produces $\delta(z)\sigma(x,y)$, with $\sigma$ the amplitude of the slope jump. So $u$ is the point source plus a surface source $\sigma$ on $\partial\Omega$, which is exactly the charge density on a grounded conductor: it cancels the effect of the point source for $z<0$ (sources/18.303/Lecture18.pdf#p1).
2. **General boundary.** For any $\partial\Omega$ write $u=$ (free-space solution of the point source) $+\int_{\partial\Omega}G_0\,\sigma$, and fix the unknown $\sigma$ by requiring the boundary condition: a surface integral equation of the first kind for $\sigma$. Discretizing the surface gives the boundary element method (BEM).
3. **Trade-offs of BEM (stated in Lecture 18).** Only boundary unknowns, homogeneous regions and infinite space handled analytically with no artificial truncation; but not efficient for continuously varying media or nonlinear/time-dependent problems; the kernel is singular at nearby points; every pair of surface points interacts, so matrices are dense and fast solvers (fast multipole, 1985) are needed; and the singularity handling depends on the specific $G_0$ ($1/|x-x'|$ in 3D vs $\ln|x-x'|$ in 2D).
4. **Born series from (2).** Substituting $u=u_0+\hat Bu$ into itself repeatedly gives $u=u_0+\hat Bu_0+\hat B^2u_0+\cdots$: $\hat Bu_0$ is "scattered once", $\hat B^2u_0$ "scattered twice", each factor a propagation by $G_0$ followed by a source $\nabla\ln c\cdot\nabla$ of the field. Equivalently $(1-\hat B)u=u_0$ and the Taylor series of $(1-\hat B)^{-1}$. In stationary-iteration terms this is the fixed-point iteration $u\leftarrow u_0+\hat Bu$ started at $u_0$; it converges iff $\rho(\hat B)<1$ (taught directly; the notes argue smallness from $|\nabla c|$).
5. **Small inclusion, a worked example.** $-\nabla\cdot(c\nabla u)=\delta(x-x_0)$ in $\mathbb R^3$, $c=c_1$ in a small $V$ centred at $x_1$, $c=c_2$ elsewhere, $c_1\approx c_2$ (so the corrected (4) agrees with (3) and $u\approx u_0$ inside $V$). Then $u_0=\frac1{4\pi c_2|x-x_0|}$ and
$$\hat Bu_0=\ln(c_2/c_1)\oint_{\partial V}G_0\nabla'u_0\cdot d\vec A'=\ln(c_2/c_1)\iiint_V\big[\nabla'G_0\cdot\nabla'u_0+G_0\nabla'^2u_0\big]d^3x',$$
by the divergence theorem and product rule; $\nabla'^2u_0=0$ in $V$ since $x_0\notin V$. For $V$ small and far from $x,x_0$ pull the slowly varying gradients out of the integral: $\hat Bu_0\approx\ln(c_2/c_1)\,\nabla'G_0(x,x')\cdot\nabla'u_0(x')|_{x'=x_1}\,\mathrm{vol}(V)$. With $\nabla'\frac1{|x'-y|}=-\frac{x'-y}{|x'-y|^3}$:
$$\boxed{u(x)\approx\frac1{4\pi c_2|x-x_0|}+\ln\frac{c_2}{c_1}\,\frac{(x_1-x)}{4\pi|x_1-x|^3}\cdot\frac{(x_1-x_0)}{4\pi c_2|x_1-x_0|^3}\,\mathrm{vol}(V)}\tag{5}$$
The scattered term vanishes as $\mathrm{vol}(V)\to0$ and its sign depends on $(x_1-x)\cdot(x_1-x_0)$ (sources/18.303/inhomog_notes.pdf#p4-p5).
6. **Dipoles.** For $-\nabla^2D_p=-p\cdot\nabla\delta(x-x')=p\cdot\nabla'\delta(x-x')$, interchanging $\nabla$ and $\nabla'$ gives $D_p(x,x')=p\cdot\nabla'G_0(x,x')=p\cdot\frac{x-x'}{4\pi|x-x'|^3}$, which decays like $1/|x-x'|^2$ whereas $G_0$ decays like $1/|x-x'|$. The derivative of a delta function is the limit $\frac{\delta(x-x'-\epsilon p)-\delta(x-x'+\epsilon p)}{2\epsilon}$ of two opposite point sources (an electric dipole). So (5) says a small inhomogeneity acts as an effective dipole at $x_1$ (sources/18.303/inhomog_notes.pdf#p6). Check against (5): matching the second term of (5) to $D_p(x,x_1)$ gives $p=-\ln(c_2/c_1)\,\mathrm{vol}(V)\,\frac{x_1-x_0}{4\pi c_2|x_1-x_0|^3}$.

## Variants and scaling up

- **First kind vs second kind.** The boundary equation for $\sigma$ in step 2 is first kind (unknown only inside the integral); the volume equation (2) is second kind ($u$ inside and outside the integral) (sources/18.303/inhomog_notes.pdf#p2, footnote 1; Lecture 18).
- **Large contrast breaks the naive SIE.** SGJ's footnote warns that the volume-current form (3) and Born approximations built on it fail when $c_1$ and $c_2$ differ a lot (the corrected flux form (4) is the safe one; see his Appl. Phys. B 81 paper cited there).
- **Distributional identities for the jump terms.** For $f$ equal to $f_1$ in $V$ and $f_2$ outside, $\nabla f=\delta(\partial V)[f_2-f_1]\hat n+$ (ordinary $\nabla f_1$ in $V$, $\nabla f_2$ outside), and $\nabla^2f=(\hat n\cdot\nabla)\delta(\partial V)[f_2-f_1]+\delta(\partial V)[\hat n\cdot\nabla f_2-\hat n\cdot\nabla f_1]+$ (ordinary $\nabla^2f_1$, $\nabla^2f_2$): a dipole layer plus a surface delta weighted by the normal-derivative jump (sources/18.303/pset5sol.pdf#p2; sign corrected, see errata). 1D check: $f=0$ for $x<0$, $f=x$ for $x>0$ has $f''=\delta$, and $\hat n\cdot\nabla f_2-\hat n\cdot\nabla f_1=1$.
- **Other media (taught directly).** The same split $u=u_0+\hat Bu$ works for $-\nabla^2u+cu=f$ with $\hat Bu=-\int G_0\,cu$ (volume source $-cu$), and for Helmholtz problems with the outgoing Green's function ($e^{i\omega r}/4\pi r$); this is where the scattering terminology comes from (the notes say the terms "incident" and "scattered" originate in wave problems and are only an analogy in the static case).
- **Relation to the maximum principle.** For small $\hat B$ the series converges like the Jacobi/Neumann series that shows M-matrix inverses are nonnegative ([[maximum-principle]]).

## Recognition

- A Green's function or solution is wanted for a domain with obstacles, interfaces or a piecewise-constant medium and the free-space $G_0$ is known.
- "Weak inhomogeneity, first-order effect": Born approximation, an effective dipole or point scatterer.
- Only boundary data matter and the interior is homogeneous: boundary integral equations.
- A solution that equals a free-space solution plus a correction that depends on the solution itself: iterate (Neumann series).

## Applications

- Image solution re-read as a surface charge layer; first-kind SIE; BEM trade-offs (sources/18.303/Lecture18.pdf#p1).
- $-c\nabla^2u=f$ has $G=G_0/c(x')$; VIE (2); SIE (3), corrected to (4) using the continuous $c\nabla u\cdot\hat n$ (sources/18.303/inhomog_notes.pdf#p1-p3; Lecture 19, sources/18.303/Lecture19.pdf#p1-p2).
- Born-Dyson series as multiple scattering; small-volume inclusion eq. (5); dipole source $D_p=p\cdot\nabla'G_0$ (sources/18.303/inhomog_notes.pdf#p4-p6; sources/18.303/Lecture20.pdf#p1).
- [pset] **pset 5 P1(b)(ii)**: $\nabla^2$ of a function discontinuous across $\partial V$ is a dipole layer plus a surface delta (sources/18.303/pset5sol.pdf#p2) [official solution exists].
- Physical reading: electrostatics, where $-\nabla^2V=\rho/\varepsilon_0$ and a point charge $q$ gives $V=q/4\pi\varepsilon_0|x-x'|$ (sources/18.303/Lecture17.pdf#p1); a positive charge induces a dipole moment pointing away from it in a small piece of matter with $c_2<c_1$ (sources/18.303/inhomog_notes.pdf#p6).

Note (errata): the notes' formula for the effective dipole $p=-\ln(c_2/c_1)\frac{(x_1-x_0)}{4\pi|x_1-x_0|^3}\mathrm{vol}(V)$ (sources/18.303/inhomog_notes.pdf#p6) omits the factor $1/c_2$ that appears in eq. (5) (from $u_0=\frac1{4\pi c_2|x-x_0|}$); step 6 above carries it (checked by matching (5)). The notes' eq. (4) is the corrected form of (3), which they point out themselves. sources/18.303/pset5sol.pdf#p2 (P1(b)(ii)) writes the surface-delta term as $\delta(\partial V)[n\cdot\nabla f_1-n\cdot\nabla f_2]$; its own boundary term $-\oint\phi(\nabla f_1-\nabla f_2)\cdot n$ gives $[n\cdot\nabla f_2-n\cdot\nabla f_1]$ (corrected above).

## Facets

- statement
- derivation
- recognition
- applications
- induced-boundary-sources
- first-vs-second-kind
- volume-integral-equation
- surface-integral-equation-flux-form
- born-series-neumann-series
- single-scattering
- dipole-source
- bem-tradeoffs

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
