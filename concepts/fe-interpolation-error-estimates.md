---
id: fe-interpolation-error-estimates
title: Interpolation error, regularity and convergence rates
areas: [C6.4]
prereqs: [galerkin-cea-quasioptimality, fe-construction-assembly, poincare-friedrichs-coercivity]
confusable: [aubin-nitsche-duality, galerkin-cea-quasioptimality]
shares_idea: [krylov-polynomial-argument, eigenfunction-expansion, universal-approximation-rates]
sources: [sources/C6.4/farrell-notes.pdf#p56, sources/C6.4/farrell-notes.pdf#p57, sources/C6.4/farrell-notes.pdf#p85, sources/C6.4/farrell-notes.pdf#p86, sources/C6.4/farrell-notes.pdf#p87, sources/C6.4/farrell-notes.pdf#p88, sources/C6.4/farrell-notes.pdf#p89, sources/C6.4/farrell-notes.pdf#p90, sources/C6.4/farrell-notes.pdf#p91, sources/C6.4/farrell-notes.pdf#p131, sources/18.303/Lecture36.pdf#p1]
---

## Statement

The move: **turn Céa's best-approximation term into a rate.** Bound $\min_{v_h}\|u-v_h\|$ by the interpolation error $\|u-I_hu\|$, which on shape-regular meshes scales like $h^{p+1-m}|u|_{H^{p+1}}$ in $H^m$: map each cell to the reference cell, use that $I_K$ reproduces polynomials, and scale back. **The rate is capped by the regularity of $u$**, and elliptic regularity supplies that regularity on smooth or convex domains; re-entrant corners destroy it.

- **Mesh quantities** (§11.2): $h_K=\mathrm{diam}(K)$ (11.2.1), $h=\max_Kh_K$ (11.2.2), $\rho_K$ = incircle diameter (Def 11.2.3); a mesh sequence is **shape regular** if $\sup_h\max_{K}h_K/\rho_K\le\sigma$ (11.2.3).
- **Thm 11.3.1 ($H^1$ interpolation error, Lagrange degree $p$).** Shape-regular meshes, $u\in H^{p+1}(\Omega)$: $\|u-I_hu\|_{H^1}\le Dh^p|u|_{H^{p+1}}$ (11.3.1).
- **Thm 11.5.1 ($L^2$ interpolation error).** $\|u-I_hu\|_{L^2}\le Dh^{p+1}|u|_{H^{p+1}}$ (11.5.1) (a different $D$).
- **A priori estimate (11.3.2):** with Céa, $\|u-u_h\|_{H^1}\le\frac{DC}\alpha h^p|u|_{H^{p+1}}$.
- **Thm 11.4.1 (example elliptic regularity).** $\Omega$ $C^\infty$-smooth: the Poisson solution is in $H^2$ with $|u|_{H^2}\le c\|f\|_{L^2}$ (11.4.1). Fails with a re-entrant corner (L-shape, cube minus an octant): $u\in H^1\setminus H^2$.

$$\boxed{\|u-u_h\|_{H^1}\ \le\ \frac C\alpha\,\|u-I_hu\|_{H^1}\ \le\ \frac{DC}\alpha\,h^p\,|u|_{H^{p+1}}\quad(11.0.1),(11.3.1),(11.3.2)}$$

Read it as: the error of degree-$p$ interpolation is controlled by the derivatives of order $p+1$, "those not captured in the interpolation" (p87). Each derivative you measure the error in costs one power of $h$.

## Why it works

The notes state (11.3.1) and (11.5.1) without proof (citing Verfürth 1999, Arnold-Awanou-Winther 2014, Brenner-Scott). Both proofs below are taught directly.

**1D, P1, fully** (the element-wise Poincaré argument). On a cell $K=[x_{i-1},x_i]$ of length $h$, let $e=u-I_hu$. Then $e=0$ at both endpoints and $e''=u''$ (since $I_hu$ is linear on $K$).
1. $\int_Ke'=e(x_i)-e(x_{i-1})=0$, so $e'$ is mean-zero on $K$; the Neumann (Wirtinger) Poincaré inequality on an interval of length $h$, first nonzero eigenvalue $(\pi/h)^2$, gives $\|e'\|_{L^2(K)}\le\frac h\pi\|e''\|_{L^2(K)}=\frac h\pi\|u''\|_{L^2(K)}$.
2. $e$ vanishes at both ends, so the Dirichlet Poincaré inequality (first eigenvalue $(\pi/h)^2$) gives $\|e\|_{L^2(K)}\le\frac h\pi\|e'\|_{L^2(K)}\le\left(\frac h\pi\right)^2\|u''\|_{L^2(K)}$.
3. Square and sum over cells: $|u-I_hu|_{H^1}\le\frac h\pi|u|_{H^2}$ and $\|u-I_hu\|_{L^2}\le\frac{h^2}{\pi^2}|u|_{H^2}$. This is (11.3.1) and (11.5.1) for $p=1$, $n=1$, with explicit constants. See [[poincare-friedrichs-coercivity]] for the two Poincaré inequalities.

**General $p$ and $n$: scaling plus Bramble-Hilbert** (sketch).
1. **Reference cell.** On $\hat K$, the error map $\hat v\mapsto\hat v-\hat I\hat v$ is bounded $H^{p+1}(\hat K)\to H^1(\hat K)$ (point values are bounded on $H^{p+1}$ by Sobolev for $p+1>n/2$) and kills $P_p$ because $\hat I$ reproduces polynomials (unisolvence). Bramble-Hilbert: a bounded linear map that annihilates $P_p$ is bounded by the seminorm, $|\hat v-\hat I\hat v|_{H^1(\hat K)}\le\hat C|\hat v|_{H^{p+1}(\hat K)}$. (Reason: subtract the best polynomial; a Poincaré-type inequality bounds $\inf_{q\in P_p}\|\hat v-q\|_{H^{p+1}}$ by $|\hat v|_{H^{p+1}}$.)
2. **Scale.** With $F_K(\hat x)=J_K\hat x+b_K$, the chain rule gives $|v|_{H^m(K)}\le c\,\|J_K^{-1}\|^m|\det J_K|^{1/2}|\hat v|_{H^m(\hat K)}$ and $|\hat v|_{H^m(\hat K)}\le c\,\|J_K\|^m|\det J_K|^{-1/2}|v|_{H^m(K)}$, with $\|J_K\|\le h_K/\hat\rho$ and $\|J_K^{-1}\|\le\hat h/\rho_K$.
3. **Combine.** $|v-I_Kv|_{H^1(K)}\le c\frac{h_K^{p+1}}{\rho_K}|v|_{H^{p+1}(K)}\le c\,\sigma\,h_K^p|v|_{H^{p+1}(K)}$. Shape regularity is exactly what keeps $h_K/\rho_K$ bounded; needle-like cells inflate the constant. Sum over cells.

**Regularity caps the rate.** If $u\in H^s$ only, the best you get is $O(h^{\min(p,s-1)})$ in $H^1$ (p57: "if $u\in H^s(\Omega)$, then our bound is $O(h^{s-1})$"). The estimate needs $u\in H^2$ at least, since Lagrange interpolation evaluates point values.

## Variants and scaling up

- **$h$- vs $p$-refinement** (p87-88): for smooth $u$ ($u\in H^{q+1}$, $q>p$) raise $p$ ("change the exponent in $h^p$ rather than the base"); for $u\in H^2\setminus H^3$, refine $h$. Combined: $hp$-adaptivity.
- **Weaker norm, better rate:** $O(h^{p+1})$ in $L^2$ for the interpolant comes free, but for the Galerkin solution it needs the duality argument ([[aubin-nitsche-duality]]). The general pattern: "the weaker the norm, the better the convergence" (p91).
- **Argyris** (Thm 11.6.1, vocab): $u\in H^6$ gives $h^4$ in $H^2$, $h^5$ in $H^1$, $h^6$ in $L^2$.
- **Re-entrant corners** (taught directly): near a corner of interior angle $\omega>\pi$ the solution behaves like $r^{\pi/\omega}\sin(\pi\theta/\omega)$; for the L-shape $\omega=3\pi/2$, $r^{2/3}$, which is in $H^{1+2/3-\epsilon}$ but not $H^2$, so uniform meshes converge at about $h^{2/3}$ in $H^1$; graded or adaptive meshes recover the rate.
- **Inverse inequality, the flip side** (taught directly): on 1D P1 cells, $|w_h|_{H^1}\le\frac{\sqrt{12}}h\|w_h\|_{L^2}$ (on one cell with end values $a,b$: $|w|^2_{H^1}=(b-a)^2/h$, $\|w\|^2=h(a^2+ab+b^2)/3$, worst at $b=-a$). This is why $\kappa(A)\sim h^{-2}$ and why explicit time steps for diffusion need $\Delta t\sim h^2$.
- **Same logic elsewhere:** bounding a minimum over a space by plugging in one good candidate is the Chebyshev-polynomial argument for Krylov methods ([[krylov-polynomial-argument]]), and spectral truncation rates are set by eigenfunction-coefficient decay, i.e. smoothness ([[eigenfunction-expansion]]). Neural-network approximation rates $N^{-s/d}$ are the analogous smoothness/dimension trade-off ([[universal-approximation-rates]]).

## Recognition

- "At what rate does the FE error converge?": degree $p$, norm $H^m$, regularity $s$: $h^{\min(p+1,s)-m}$ for the interpolant.
- Observed convergence slower than predicted: check regularity (corners, discontinuous coefficients, rough data) before blaming the code.
- Badly shaped cells and a deteriorating error constant: shape regularity, $h_K/\rho_K$.
- A min over an approximation space: bound it by an explicit interpolant.

## Applications

- **Theorem 7.5.1 preview** (IE) and the three-ingredient bound (sources/C6.4/farrell-notes.pdf#p56, sources/C6.4/farrell-notes.pdf#p57).
- **Seminorms, mesh size, shape regularity** (sources/C6.4/farrell-notes.pdf#p85, sources/C6.4/farrell-notes.pdf#p86).
- **Thm 11.3.1, (11.3.2), $h$- vs $p$-refinement** (sources/C6.4/farrell-notes.pdf#p87, sources/C6.4/farrell-notes.pdf#p88).
- **Elliptic regularity and re-entrant corners** (sources/C6.4/farrell-notes.pdf#p88); L-shape first eigenvalue $\lambda_1\approx9.644$ (sources/C6.4/farrell-notes.pdf#p131).
- **Thm 11.5.1, Argyris rates, "weaker norm, better convergence"** (sources/C6.4/farrell-notes.pdf#p89, sources/C6.4/farrell-notes.pdf#p90, sources/C6.4/farrell-notes.pdf#p91).
- **18.303**: the interpolation bound gives only first order for first-order elements, though the error is "typically second-order" (sources/18.303/Lecture36.pdf#p1): the gap the duality argument closes.
- **Worked example** (taught directly): $u=\frac{x(1-x)}2$, P1 on a uniform mesh. On each cell $e=\frac{s(h-s)}2$ ($s$ = distance from the left node), so $|e|^2_{H^1}=\frac{h^2}{12}$ and $\|e\|^2_{L^2}=\frac{h^4}{120}$ in total. The bounds above give $|e|_{H^1}\le\frac h\pi\approx0.318h$ (actual $0.289h$) and $\|e\|\le\frac{h^2}{\pi^2}\approx0.101h^2$ (actual $0.091h^2$): tight up to about 10%.

## Facets

- statement
- derivation
- recognition
- applications
- sobolev-seminorms
- hK-and-rhoK
- shape-regularity
- rate-h-to-the-p
- 1d-element-poincare-proof
- reference-cell-scaling
- bramble-hilbert
- regularity-caps-rate
- elliptic-regularity-h2
- reentrant-corner
- h-vs-p-refinement
- weaker-norm-better-rate
- inverse-inequality

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
