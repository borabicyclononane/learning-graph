---
id: staggered-leapfrog-scheme
title: Staggered grids and leapfrog time-stepping for wave systems
areas: [18.303]
prereqs: [wave-equation-energy, fd-stability-von-neumann, finite-difference-operators]
confusable: [ode-stability-regions-stiffness]
shares_idea: [wave-equation-energy, momentum-heavy-ball, kronecker-sum-separable-operators, pdhg-preconditioned-ppm, dispersion-group-velocity]
sources: [sources/18.303/Lecture24.pdf#p1, sources/18.303/fourier_disp.pdf#p1, sources/18.303/fourier_disp.pdf#p9, sources/18.303/midterm.pdf#p1, sources/18.303/midtermsol.pdf#p2, sources/18.303/pml.pdf#p5, sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p6, sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p7, sources/18.303/github-2023/problem_sets/hw4.pdf#p1, sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell17, sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell19, https://github.com/mitmath/18303/blob/fall16/wave-animation.ipynb, https://github.com/mitmath/18303/blob/fall16/pset8-f16.pdf#p1, https://github.com/mitmath/18303/blob/fall13/pset7-f13.pdf#p1]
---

## Statement

The move: to time-step the first-order wave system $\partial_tu=c\,\partial_xv$, $\partial_tv=c\,\partial_xu$ explicitly with every derivative a **centred** (second-order) difference, put $u$ and $v$ on **staggered grids in space and time**: $u^n_m\approx u(m\Delta x,n\Delta t)$, $v^{n-0.5}_{m+0.5}\approx v((m+\frac12)\Delta x,(n-\frac12)\Delta t)$ (Lecture24.pdf#p1). Then update $v$ from $u$, then $u$ from $v$ ("leap-frog"):
$$\frac{v^{n+0.5}_{m+0.5}-v^{n-0.5}_{m+0.5}}{\Delta t}=c\frac{u^n_{m+1}-u^n_m}{\Delta x},\qquad\frac{u^{n+1}_m-u^n_m}{\Delta t}=c\frac{v^{n+0.5}_{m+0.5}-v^{n+0.5}_{m-0.5}}{\Delta x}.$$
Eliminating $v$ gives the three-level scheme $u^{n+1}_m-2u^n_m+u^{n-1}_m=\sigma^2(u^n_{m+1}-2u^n_m+u^n_{m-1})$, $\sigma=c\Delta t/\Delta x$. A planewave $e^{i(km\Delta x-\omega n\Delta t)}$ gives the numerical dispersion relation
$$\boxed{\sin\frac{\omega\Delta t}2=\pm\,\sigma\sin\frac{k\Delta x}2,\qquad\omega\ \text{real for all }k\iff\sigma=\frac{c\Delta t}{\Delta x}\le1}$$
(handout form $\omega=\pm\frac2{\Delta t}\sin^{-1}(\frac{c\Delta t}{\Delta x}\sin\frac{k\Delta x}2)$, sources/18.303/fourier_disp.pdf#p1). It matches $\omega=\pm c|k|$ for small $k$, with "a large mismatch as $k$ approaches $\pi/\Delta x$" (Lecture24.pdf#p1).

Read it as: staggering makes the discrete $\partial_x$ acting on $v$ minus the transpose of the one acting on $u$, so the semi-discrete operator stays anti-Hermitian (no artificial damping), and the explicit leapfrog in time is neutrally stable exactly up to the CFL limit. Its price is numerical dispersion, not dissipation.

## Why it works

1. **Why stagger in space.** A centred difference of $v$ at $x_m$ needs $v$ at $x_{m\pm1/2}$; a centred difference of $u$ at $x_{m+1/2}$ needs $u$ at $x_m,x_{m+1}$. Putting both fields on one grid would force the wide stencil $(v_{m+1}-v_{m-1})/2\Delta x$, which cannot see the sawtooth $(-1)^m$ (Lecture24.pdf#p1: "u and v should be discretized on different grids").
2. **Discrete anti-symmetry** (taught directly). Write the space differences as matrices: $(D_uv)_m=(v_{m+0.5}-v_{m-0.5})/\Delta x$, $(D_vu)_{m+0.5}=(u_{m+1}-u_m)/\Delta x$. Then $D_u=-D_v^T$ (discrete divergence and gradient are negative adjoints), so $\begin{pmatrix}0&cD_u\\cD_v&0\end{pmatrix}$ is anti-symmetric: the semi-discrete system is anti-Hermitian like $\hat D$ in [[wave-equation-energy]].
3. **Two options in time** (Lecture24.pdf#p1). Same time levels + centre differencing = Crank-Nicolson: implicit, unconditionally stable for anti-Hermitian spatial operators ($|R_{CN}(iy)|=1$, [[ode-stability-regions-stiffness]]). Staggered time levels = leapfrog: explicit, conditionally stable.
4. **Three-level form.** Subtract the $u$-update at $n$ and $n-1$ and insert the $v$-updates: $\frac{u^{n+1}-2u^n+u^{n-1}}{\Delta t}=c\frac{(v^{n+0.5}-v^{n-0.5})_{m+0.5}-(v^{n+0.5}-v^{n-0.5})_{m-0.5}}{\Delta x}=c^2\Delta t\frac{u^n_{m+1}-2u^n_m+u^n_{m-1}}{\Delta x^2}$: centre differences of $\partial_t^2u=c^2\partial_x^2u$.
5. **Von Neumann** (derivation filled in; optional depth: Strang, *Computational Science and Engineering* §6.4, cited by SGJ; revisited in 18.336). Put $u^n_m=G^ne^{ikm\Delta x}$: the $D_2$ symbol is $-4\sin^2(k\Delta x/2)/\Delta x^2$ ([[fd-stability-von-neumann]]), so $G^2-(2-z^2)G+1=0$ with $z=2\sigma\sin(k\Delta x/2)$. The roots' product is 1. If $z^2\le4$ the roots are complex conjugates of modulus 1 (neutral); if $z^2>4$ they are real with product 1, so one has $|G|>1$. Since $\max_k z^2=4\sigma^2$, stability $\iff\sigma\le1$. Writing $G=e^{-i\omega\Delta t}$: $G+G^{-1}=2\cos\omega\Delta t=2-z^2$, i.e. $\sin^2(\omega\Delta t/2)=\sigma^2\sin^2(k\Delta x/2)$, the box.
6. **Edge cases.** $\sigma=1$: $\omega=\pm ck$ exactly in 1D (no numerical dispersion), but $z=2$ at $k=\pi/\Delta x$ is a double root $G=-1$ (linear growth $n(-1)^n$ for exactly that mode). Small $k$: $\sin^{-1}(\sigma\sin\frac{k\Delta x}2)\approx\sigma\frac{k\Delta x}2$, so $\omega\approx ck$.
7. **Group velocity of the scheme** (taught directly). Differentiate the box: $\frac{\Delta t}2\cos\frac{\omega\Delta t}2\,d\omega=\sigma\frac{\Delta x}2\cos\frac{k\Delta x}2\,dk$, so $v_g=c\cos(k\Delta x/2)/\cos(\omega\Delta t/2)$, which is $0$ at $k=\pi/\Delta x$ for $\sigma<1$: the shortest waves do not move ([[dispersion-group-velocity]]).

**Worked example** (taught directly). $\sigma=\frac12$, $k\Delta x=\pi/2$ (4 points per wavelength): $\sin(\omega\Delta t/2)=\frac12\sin\frac\pi4=0.3536$, $\omega\Delta t/2=0.3614$, so $v_p=\omega/k=0.920c$ and $v_g=c\cos(\pi/4)/\cos(0.3614)=0.756c$. At $k\Delta x=\pi$: $\omega\Delta t=\pi/3$, $v_g=0$. A pulse made of such modes lags and spreads (low frequencies outrun high ones).

## Variants and scaling up

- **2D Yee placement** (2016 pset 8 P2 [pset, other semester, no posted solution]): $u$ at integer points, $v_x$ at half-integer $x$, $v_y$ at half-integer $y$; recombines into the 5-point leapfrog; $\sin^2\frac{\omega\Delta t}2=(c\Delta t)^2\big[\frac{\sin^2(k_x\Delta x/2)}{\Delta x^2}+\frac{\sin^2(k_y\Delta y/2)}{\Delta y^2}\big]$, so $\omega$ real iff $c\Delta t\le(\Delta x^{-2}+\Delta y^{-2})^{-1/2}$, i.e. $\Delta x/\sqrt2$ on a square grid (computed here) (https://github.com/mitmath/18303/blob/fall16/pset8-f16.pdf#p1). In 3D the same construction for Maxwell is the Yee / FDTD scheme (vocab). PML's first-order split is chosen precisely "in order to use a staggered-grid leap-frog discretization" (sources/18.303/pml.pdf#p5).
- **Damping by averaging** (midterm P4): a $-\sigma w$ term is evaluated at the half step by averaging, as in CN; the scheme stays explicit (below).
- **Starting the recursion**: the three-level form needs $u^1$ (or $v^{1/2}$) to second order, e.g. $\mathbf u^1=g+\Delta t\,h+\frac{c^2\Delta t^2}2g''$ [other semester] (sources/18.303/github-2023/lecture_notes/lecture_19.pdf#p6-p7).
- **Boundaries in matrix form** [other semester]: $\mathbf u_{j+1}=(2I+\sigma^2D)\mathbf u_j-\mathbf u_{j-1}$ with clamped ends; 2D box via a Kronecker $D$ ([[kronecker-sum-separable-operators]]) (lecture_19.pdf#p6-p7; sources/18.303/github-2023/problem_sets/hw4.pdf#p1).
- **Discrete energy** (taught directly): with $c=1$ in grid units, $E^n=\|u^n\|^2+\langle v^{n-0.5},v^{n+0.5}\rangle$ is exactly conserved, because $E^{n+1}-E^n=\Delta t\,\langle v^{n+0.5},(D_u^T+D_v)(u^{n+1}+u^n)\rangle=0$; it is a positive energy only under the CFL condition. This is the leapfrog analogue of $\frac d{dt}(\mathbf w,\mathbf w)=0$.
- **Leapfrog on diffusion fails**: for $\partial_tu=Au$ with real negative spectrum the same staggering is unconditionally unstable ([[ode-stability-regions-stiffness]], 2013 pset 7 P2(c)).
- **Momentum and saddle points** (taught directly): per Hessian eigenvalue $\lambda$, heavy ball with $\beta=1$ is $x_{k+1}=(2-\eta\lambda)x_k-x_{k-1}$, the same companion recurrence with $z^2=\eta\lambda$, neutral iff $\eta\lambda\le4$ ([[momentum-heavy-ball]]). Arrow-Hurwicz on $\min_x\max_yy^TAx$, $x_{k+1}=x_k-\eta A^Ty_k$, $y_{k+1}=y_k+\eta Ax_{k+1}$ (new $x$ used: the staggering), has per singular value $s$ the matrix $\begin{pmatrix}1&-\eta s\\\eta s&1-\eta^2s^2\end{pmatrix}$ with determinant 1 and trace $2-\eta^2s^2$: a conserved quadratic, neutral iff $\eta s\le2$, versus dissipative PPM/PDHG ([[pdhg-preconditioned-ppm]]; U07 contribution, confirmed here).

## Recognition

- A first-order hyperbolic system (wave, Maxwell, acoustics) to simulate explicitly: stagger fields in space and time.
- "Which grid should $v$ live on?": wherever its centred difference lands.
- Three-level recurrence $x_{k+1}=ax_k-x_{k-1}$ in any context (leapfrog, heavy ball with $\beta=1$, Chebyshev recurrences): roots' product 1, neutral iff $|a|\le2$.
- A wave simulation whose short waves lag behind or whose pulses develop trailing ripples: numerical dispersion, not instability.

## Applications

- **1D scheme** (2014): staggered grids, the leapfrog process, the CN alternative, von Neumann + CFL giving the dispersion relation (sources/18.303/Lecture24.pdf#p1).
- **Handout**: the centre-difference dispersion relation and its plot (sources/18.303/fourier_disp.pdf#p1); numerical dispersion: "speed depends strongly on $k\Delta x$", $v_g$ falls as $k\Delta x$ grows (sources/18.303/fourier_disp.pdf#p9).
- **Midterm P4** [exam, official solution]: add damping $-\sigma w$ by averaging $u$ (and $v$) to the half step; solving gives $u^{n+1}_m=(1+\frac{\sigma\Delta t}2)^{-1}[(1-\frac{\sigma\Delta t}2)u^n_m+\frac{\Delta t}{\Delta x}(v^{n+0.5}_{m+0.5}-v^{n+0.5}_{m-0.5})]$ and $v^{n+0.5}_{m+0.5}=(1+\frac{\sigma\Delta t}2)^{-1}[(1-\frac{\sigma\Delta t}2)v^{n-0.5}_{m+0.5}+\frac{\Delta t}{\Delta x}(u^n_{m+1}-u^n_m)]$ (sources/18.303/midterm.pdf#p1; sources/18.303/midtermsol.pdf#p2).
- **F16 demo** [other semester]: periodic `timestep!`, right-moving initial pulse; $c\Delta t/\Delta x=1.006$ blows up in the $(-1)^m$ mode; long runs show low frequencies outrunning high ones (https://github.com/mitmath/18303/blob/fall16/wave-animation.ipynb).
- **2023 HW4 P2** [pset, other semester, no posted solution]: matrix three-level form with clamped BCs, second-order start, 2D box (sources/18.303/github-2023/problem_sets/hw4.pdf#p1); demo at $\sigma=1$ with zero initial velocity and start $\mathbf u^1=(I+\frac12\sigma^2D)\mathbf u^0$ (sources/18.303/github-2023/supp_material/fd_stability.ipynb#cell17-cell19).
- **2013 pset 7 P2(a-b)** [pset, other semester, no posted solution]: leapfrog for $u_t=Au$ needs a second-order $u^{0.5}$ start and combines to $\partial_t^2u\approx A^2u$ (https://github.com/mitmath/18303/blob/fall13/pset7-f13.pdf#p1).
- **2016 pset 8 P2** [pset, other semester]: 2D Yee CFL $c\Delta t\le(\Delta x^{-2}+\Delta y^{-2})^{-1/2}$ (computed here; above).

Note (errata): notation differs between sources: Lecture24 puts $v$ at $(n-0.5)\Delta t$ while the midterm pairs $v^{n+0.5}$ with the $u^n\to u^{n+1}$ update (labels shifted by a half step). [other semester] fd_stability.ipynb comments the leapfrog update "# Forward Euler"; F23 lecture_19.pdf#p7 writes $(t-t_0)^2$ for $(t_1-t_0)^2$.

## Facets

- statement
- derivation
- recognition
- applications
- staggered-in-space
- staggered-in-time
- explicit-alternating-update
- discrete-antisymmetry
- three-level-form
- numerical-dispersion-relation
- cfl-sigma-le-1
- sigma-1-exact-1d
- scheme-group-velocity
- 2d-cfl-over-sqrt2
- yee-grid-vocab
- second-order-startup
- damping-by-averaging
- leapfrog-vs-cn
- discrete-energy
- companion-recurrence-heavy-ball

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
