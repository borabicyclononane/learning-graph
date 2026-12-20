---
id: tikhonov-regularization
title: Regularizing an ill-posed problem: spectral filtering (TSVD, Tikhonov) and choosing the parameter
areas: [inverse-problems, 18.335]
prereqs: [svd-low-rank-approximation, conditioning-condition-number]
confusable: [gauss-newton-least-squares, bayesian-inversion-laplace]
shares_idea: [proximal-point-resolvent, svd-low-rank-approximation, proximal-gradient, spectral-bias, value-function-perturbation, eigenfunction-expansion, bayesian-inversion-laplace, conditioning-condition-number, krylov-polynomial-argument, pinn-residual-training, diffusion-posterior-guidance]
sources: [sources/inverse-problems/notes_ch1.pdf#p3-p13, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p5-p18, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p23, sources/inverse-problems/assignment1.pdf#p1-p3, sources/inverse-problems/assignment3.pdf#p1-p4, sources/inverse-problems/assignment4.pdf#p2-p3, sources/inverse-problems/intro-slides.pdf#p11, sources/inverse-problems/intro-slides.pdf#p12-p18, sources/inverse-problems/spectrum_hessian.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture4.pdf#p7-p8, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture5.pdf#p1-p2, sources/18.335/github-fall2025/psets/pset2.pdf#p2, https://www.oden.utexas.edu/media/reports/2012/1218.pdf#sec6]
---

## Statement

The move: when the forward operator **smooths** (its singular values decay to 0, so its inverse is unbounded or wildly ill-conditioned), do not invert it. **Filter the inverse mode by mode**, keeping the modes the data actually determine above the noise. Then pick the filter strength by trading the bias you introduce against the noise you amplify.

Stadler-Ghattas notes ch.1. $d=Kp_{true}+n$; $K$ SPD so $K=U\Lambda U^T$ (for general $K$ read singular values and right/left singular vectors). Naive inversion gives $K^{-1}d=p_{true}+\sum_i\lambda_i^{-1}(u_i^Tn)u_i$ (8), so small $\lambda_i$ amplify noise. Filtered solution (9):
$$p_\alpha=\sum_i\omega_\alpha(\lambda_i^2)\,\lambda_i^{-1}(u_i^Td)\,u_i,\qquad \bar\omega_\alpha=\mathbf 1[\lambda^2\ge\alpha]\ \text{(TSVD, 10)},\qquad \tilde\omega_\alpha=\frac{\lambda^2}{\lambda^2+\alpha}\ \text{(Tikhonov, 12)}.$$
Tikhonov needs no SVD: $p_{TIK}=\arg\min_p\frac12\|Kp-d\|^2+\frac\alpha2\|p\|^2=(K^TK+\alpha I)^{-1}K^Td$ (14-15).

**Error split and convergent parameter choice** (eqs 16-21). $e_\alpha=e^{trunc}_\alpha+e^{noise}_\alpha$ with $e^{trunc}_\alpha=\sum_i(\omega_\alpha(\lambda_i^2)-1)(u_i^Tp_{true})u_i\to0$ as $\alpha\to0$ and $e^{noise}_\alpha=\sum_i\omega_\alpha(\lambda_i^2)\lambda_i^{-1}(u_i^Tn)u_i$. Since $\omega_\alpha(\lambda^2)\lambda^{-1}\le1/\sqrt\alpha$ for both filters (20), $\|e^{noise}_\alpha\|\le\delta/\sqrt\alpha$ with $\delta=\|n\|$, and
$$\boxed{\alpha=\delta^p,\ 0<p<2\ \Longrightarrow\ e_\alpha\to0\ \text{as}\ \delta\to0}$$

**A-posteriori choices** (§2.2). Morozov discrepancy: the largest $\alpha$ with $\|Kp_\alpha-d\|\le\delta$ (22), which needs $\delta$. L-curve: the corner (maximum curvature) of $\log\|Kp_\alpha-d\|$ vs $\log\|p_\alpha\|$, which needs no $\delta$ but has no general convergence proof.

Read it as: the data only carry information about the modes whose singular value beats the noise. Regularization is the decision to give up the rest gracefully (Tikhonov) or abruptly (TSVD).

## Why it works

1. **Ill-posedness** (notes_ch1 p4-6; GW §2, PDF pp. 5-16). Hadamard: existence, uniqueness, stability; stability is the real enemy. Deblurring: $\delta p=\varepsilon\sin(2\pi\omega x)$ gives $\delta d\to0$ as $\omega\to\infty$ (Riemann-Lebesgue), so $\|\delta p\|/\|\delta d\|$ is unbounded. GW: when $F$ is self-adjoint and compact with eigenpairs $(\lambda_j,v_j)$, $m=F^{-1}d=\sum_j\frac{\langle v_j,d\rangle}{\lambda_j}v_j$ exists only if the data's Fourier coefficients decay faster than $\lambda_j$ (the **Picard criterion**), and $\|m-m_{true}\|^2=\sum_j\eta_j^2/\lambda_j^2$ (2.7).
2. **Discretization hides it** (notes_ch1 footnote 3; GW p8-9). Each discrete $K$ is invertible, but its stability constant grows with $N$. The discrete eigenvalues converge to the continuous ones **from above**, so a coarse mesh regularizes, and refinement (or roundoff alone) makes inversion unstable.
3. **Filters** (eqs 9-15). Insert $\omega$ into (8). Tikhonov ↔ minimization: the normal equations of (14) are $(K^TK+\alpha I)p=K^Td$; in the eigenbasis component $i$ is $\frac{\lambda_i}{\lambda_i^2+\alpha}u_i^Td=\tilde\omega_\alpha(\lambda_i^2)\lambda_i^{-1}u_i^Td$.
4. **Amplification bound (20).** TSVD: kept modes have $\lambda\ge\sqrt\alpha$, so $\lambda^{-1}\le1/\sqrt\alpha$ (sharp). Tikhonov: $\frac{\lambda}{\lambda^2+\alpha}$ is maximized at $\lambda=\sqrt\alpha$, giving $\frac1{2\sqrt\alpha}$. So (20) holds with a factor of 2 to spare (good pushback question). Orthonormality gives $\|e^{noise}\|\le\delta/\sqrt\alpha$. Truncation error → 0 because $\omega_\alpha\to1$ pointwise. With $\alpha=\delta^p$: $\delta/\sqrt\alpha=\delta^{1-p/2}\to0$ iff $p<2$, and $\alpha\to0$ iff $p>0$.
5. **Discrepancy principle exists for Tikhonov** (eqs 23-24). $D^2(\alpha)=\sum_i\big(\frac{\lambda_i^2}{\lambda_i^2+\alpha}-1\big)^2(u_i^Td)^2$ is continuous and increasing, with $D(0)=0$ and $D(\infty)=\|d\|$. So $D(\alpha)=\delta$ is solvable when $\delta<\|d\|$. For TSVD, $D$ jumps, so in general only strict inequality holds.
6. **Morozov as a constrained problem** (GW §3.1, p18). $\min\frac12\|m\|^2$ s.t. $\|F(m)-d\|^2=\delta^2$; stationarity $m+2\mu F^*(Fm-d)=0$ is Tikhonov with $\beta^\star=1/(2\mu^\star)$. The regularization parameter is a reciprocal multiplier ([[value-function-perturbation]]: the norm-budget / penalty correspondence of U04).

## Variants and scaling up

- **Severity of ill-posedness by PDE type** (GW §2.1-2.4).
   - Poisson source: $\lambda_j=\frac1k(\frac L{j\pi})^2$, i.e. $j^{-2}$ in 1D and $j^{-2/\omega}$ in $\omega$ dimensions: mildly ill-posed. With $k\pi^2/L^2=1$, noise of $10^{-4}$ in mode 100 gives an $O(1)$ error.
   - Heat initial condition: $\lambda_j=e^{-kT(\pi j/L)^2}$, severely (exponentially) ill-posed. About 4 orders of magnitude lost over the first three modes; roundoff alone corrupts mode 6 ([[eigenfunction-expansion]]: this is the backward heat equation).
   - 1D wave: $\lambda_j=\cos(j\pi cT/L)$, no decay; at $T=2L/c$ the problem is well-posed. Realistic seismic inversion is still ill-posed: point receivers, attenuation, spreading, multiples, band-limited sources.
   - Log-coefficient (GN-linearized): $\sigma_j=(u_L-u_0)/(j\pi)$ with full observations. With $n_d$ points only $n_d$ are nonzero, $\sigma_j=\frac{u_L-u_0}{2n_d\sin(j\pi/2n_d)}$. More observations give diminishing returns.
- **Regularization operators** (notes_ch1 eqs 25-27; GW p17-18). $R(p)=\frac\alpha2\|p\|^2$ (shrink everything), discrete $H^1$ $R_2=\frac\alpha2\sum(p_{i+1}-p_i)^2$ (prefers smooth: in eigenbasis terms it damps mode $j$ by $j^2$), discrete TV $R_1=\alpha\sum|p_{i+1}-p_i|$ (prefers piecewise constant, nondifferentiable). Advantages of the variational form over filters (GW p17): no SVD, nonlinear $F$, general norms and operators, extra constraints (bounds), $L^1$ misfits.
- **TV in function space** (A3 P1). $R^\varepsilon_{TV}=\int k(\nabla u\cdot\nabla u+\varepsilon)^{1/2}$ is differentiable; $\varepsilon=0$ is not, at $\nabla u=0$. The TV Newton step is anisotropic diffusion $-\mathrm{div}(A(u)\nabla\tilde u)$: diffusion along edges, not across, which is why TV preserves edges. Large $\varepsilon$ behaves like Tikhonov; $\varepsilon\to0$ makes the Hessian singular.
- **Iterative regularization** (GW p23; A4 footnote 4). CG on the normal equations resolves large-eigenvalue (smooth, data-informed) modes first, so stopping early (e.g. by Morozov) is a regularizer (Hanke 1995). Early-stopped GD / Landweber has filter $1-(1-\eta\lambda^2)^t$ in place of $\lambda^2/(\lambda^2+\alpha)$ (taught directly; [[spectral-bias]], U08). Krylov view: [[krylov-polynomial-argument]].
- **Bayesian reading.** $\kappa=\sigma^2/\gamma^2$ (noise variance over prior variance) is the Tikhonov parameter of the MAP problem (from paper: Bui-Thanh 2012 §6, via WebFetch). Regularization operator = inverse prior covariance ([[bayesian-inversion-laplace]]).
- **Proximal view.** The $\ell_2$ prox is Tikhonov shrinkage, and the proximal point method on least squares is iterated Tikhonov ([[proximal-point-resolvent]], [[proximal-gradient]], U07).
- **Conditioning fix in NLA** (18.335 Fall 2025 lectures 4-5, U11). $(A^*A+\alpha I)x=A^*b\iff\min\|b-Ax\|^2+\alpha\|x\|^2$. Bias vs rounding gives $\alpha\sim\lambda_1\epsilon_{mach}$ (Fall_18.335_Lecture4.pdf#p7-p8, Lecture5.pdf#p1-p2) ([[conditioning-condition-number]]).

## Recognition

- An inverse problem with a smoothing forward map (blur, diffusion, elliptic solve, integral operator), noisy data, and a naive solve that oscillates wildly: regularize.
- "Choose $\alpha$": noise level known → discrepancy; unknown → L-curve; truth known (synthetic) → error-vs-$\alpha$ curve.
- Error that first decreases then increases with iterations of an iterative solver on noisy data: iterative regularization; stop early.
- Edges in the parameter: TV rather than $H^1$.
- Distinguish from LM: Tikhonov changes the minimizer, LM only the step ([[gauss-newton-least-squares]]).

## Applications

- **Worked example (computed here (taught directly)).** $K=\mathrm{diag}(1,\,0.01)$, $p_{true}=(1,1)$, $n=(0,0.01)$ so $\delta=0.01$, $d=(1,\,0.02)$.
   - Naive inversion: $(1,2)$, error 1 in mode 2 (amplification $1/0.01$).
   - Tikhonov, $\alpha=10^{-4}$: filters $\approx0.9999$ and $10^{-4}/(2\cdot10^{-4})=0.5$, so $p_\alpha\approx(0.9999,\,1.0)$: truncation and noise errors cancel in mode 2.
   - Tikhonov, $\alpha=10^{-2}$: mode-2 filter $\approx0.0099$, $p_2\approx0.02$; truncation error ≈ 0.98.
   - TSVD: either keeps mode 2 (error 1, all noise) or drops it (error 1, all bias).
   - Discrepancy: $D(\alpha)\approx0.02\,\alpha/(10^{-4}+\alpha)=0.01$ gives $\alpha\approx10^{-4}$.
- **[lecture notes] Gaussian deblurring** (notes_ch1.pdf#p5-p9). $k(x)=Ce^{-x^2/(2\gamma^2)}$, $\gamma=0.05$, $C=1/(\gamma\sqrt{2\pi})$, midpoint rule $K_{ij}=hC\exp(-((i-j)h)^2/(2\gamma^2))$, $N=128$. Eigenvalues from 1 down to about $10^{-20}$ (Fig 2); large eigenvalues have smooth eigenvectors, small ones oscillatory (Fig 3). Roundoff alone can make (8) useless.
- **[lecture notes] Parameter choice** (notes_ch1.pdf#p11-p12, Fig 4): L-curve corner; discrepancy intersection; existence proof (23)-(24).
- **[lecture] Occam vs Bayes slide** (intro-slides.pdf#p11). $\min\frac12\|F(m)-d^{obs}\|^2_W+\frac\alpha2\|m-m_{ref}\|^2_R$ side by side with the Bayesian posterior. Tikhonov vs TV deblurring images (intro-slides.pdf#p12-p18, images; captions only). Antarctic L-curve with regularization values $10^{-3}$ to $10$ (spectrum_hessian.pdf#p1).
- **[assignment, no official solution] A1 P1** (assignment1.pdf#p1-p2). Hat kernel $k(x)=c^{-2}\max(0,c-|x|)$, $c=0.2$, 200 points, piecewise $m_{true}$, noise variance 0.1. TSVD and Tikhonov at $\alpha\in\{10^{-4},10^{-3},10^{-2},0.1,1\}$; $\alpha$ by L-curve and by Morozov ($\delta=\|n\|$); plot $\|m_{true}-m_\alpha\|$ vs $\alpha$ and compare the three choices.
- **[assignment, no official solution] A1 P2** (assignment1.pdf#p2-p3). 2D Tikhonov deblurring of an image by CG with $K$ applied through 1D blurs in $x$ and $y$, never formed. (a) memory to store $K$; (b) L-curve $\alpha$; (c) error-minimizing $\alpha$. Footnote 5: as in PDE inverse problems, only the action is available.
- **[assignment, no official solution] A3 P1, P3** (assignment3.pdf#p1-p4). Tikhonov ($F_{TN}$) vs TV ($F^\varepsilon_{TV}$) denoising with homogeneous Neumann BCs. First-order conditions, Newton step, eigen-analysis of the anisotropic $A(u)$, $\varepsilon$ limits; FEniCS implementation (TN by a linear solve, TV by inexact Newton-CG). L-curve and Morozov are awkward for non-quadratic TV (footnote 5).
- **[assignment, no official solution] A4 P2.1(b), P2.3** (assignment4.pdf#p2-p3). $\beta=0$ vs $\beta=5\times10^{-10}$ at 1% noise; TV ($\varepsilon=0.1$) for a discontinuous coefficient.
- **[pset F25] Regularizing Hilbert systems** (sources/18.335/github-fall2025/psets/pset2.pdf#p2, P4c; U11).
- From other units: Tikhonov term in a PINN loss for coefficient identification (AISE L3#s34, U17; [[pinn-residual-training]]); the DPS gradient step is a Tikhonov-like data-fit pull inside diffusion sampling ([[diffusion-posterior-guidance]], U18); Ivanov (norm budget) vs Tikhonov with $\lambda^\star(t)$ = shadow price (6.7220 pset3 P1, U04).

Note (errata): GW use $\beta$ for the regularization parameter and $m$ for the parameter; the notes use $\alpha$ and $p$; Bui-Thanh uses $\kappa$. Notes_ch1 eq (20) is loose by a factor of 2 for Tikhonov (sharp for TSVD). The intro slide's TV formula $\frac\alpha2\int(\nabla m\cdot\nabla m)^{1/2}$ carries a $\frac12$ that A3's $R_{TV}$ does not (a constant, absorbed in $\alpha$).

## Facets

- statement
- derivation
- recognition
- applications
- hadamard-well-posedness
- picard-criterion
- compact-operator-singular-decay
- why-discretization-hides-ill-posedness
- severity-elliptic-parabolic-hyperbolic
- filter-factors
- tsvd-vs-tikhonov
- tikhonov-via-normal-equations-or-cg
- truncation-vs-noise-error
- noise-amplification-1-over-sqrt-alpha
- convergent-parameter-rule
- discrepancy-principle
- discrepancy-existence-tikhonov-not-tsvd
- morozov-multiplier
- l-curve
- regularization-operator-choice-L2-H1-TV
- tv-edge-preservation-anisotropic-diffusion
- tv-epsilon-smoothing
- iterative-regularization-early-stopping
- smooth-vs-oscillatory-eigenvectors
- bayesian-interpretation

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
