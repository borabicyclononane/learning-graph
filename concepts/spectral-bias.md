---
id: spectral-bias
title: Spectral bias: kernel gradient descent fits top eigenfunctions first
areas: [18.S995, sciml]
prereqs: [gd-quadratic-stability, ntk-linearization, eigenfunction-expansion]
confusable: [discrete-laplacian-spectrum, multigrid-two-grid]
shares_idea: [eigenfunction-expansion, hermite-gaussian-expansion, fourier-neural-operator, pinn-operator-preconditioning, pinn-residual-training, tikhonov-regularization, krylov-polynomial-argument, ode-stability-regions-stiffness, kernel-and-query-lower-bounds, momentum-heavy-ball]
sources: [sources/18.S995/optimization.pdf#p4, sources/18.S995/optimization.pdf#p5, sources/18.S995/optimization.pdf#p6, sources/18.S995/optimization.pdf#p7, sources/18.S995/optimization.pdf#p11, sources/18.S995/optimization.pdf#p12, sources/18.S995/feature-learning.pdf#p4, sources/18.S995/feature-learning.pdf#p5, sources/18.S995/feature-learning.pdf#p6, arXiv:1906.00425#sec3, arXiv:1906.00425#sec4, arXiv:2007.14527#sec5, arXiv:2007.14527#sec6, arXiv:2007.14527#sec7, arXiv:2006.10739, https://distill.pub/2017/momentum/]
---

## Statement

The move: to predict what a lazy network (any kernel or quadratic model) has learned after $t$ steps or from $n$ samples, **expand the target and the residual in the eigenbasis of the kernel / Hessian**. Each component decays on its own clock, $r_i(t)=(1-\eta\lambda_i)^tr_i(0)\approx e^{-\eta\lambda_it}r_i(0)$, so **large-eigenvalue components are fitted first** and the ones below $\lambda\approx1/(\eta t)$ are not fitted at all. Then identify the eigenfunctions (Fourier modes on the circle, spherical harmonics, Hermite degree in high dimension) and how fast $\lambda$ falls with frequency or degree: for smooth kernels it falls, so low frequencies come first.

Course form (optimization notes §2.1.3, Def. 1, Thm 3): capacity $\lambda_i=i^{-\alpha_c}$, source $b_i:=\lambda_i(w_i^{(0)}-w_i^\star)^2\propto i^{-\alpha_s}$, normalized $\lambda_1=1$, $\sum b_i=1$; GD with $\eta=1$, $\alpha_c>0$, $\alpha_s>1$, $d\ge2$ (allowing $d=\infty$):
$$\boxed{\mathcal L(w^{(t)})\asymp\begin{cases}t^{-(\alpha_s-1)/\alpha_c},&1\le t\le d^{\alpha_c},\\ d^{1-\alpha_s}\exp(-\Theta(t/d^{\alpha_c})),&t>d^{\alpha_c}.\end{cases}}$$
Read it as: count the modes that have collapsed ($i^\star\asymp t^{1/\alpha_c}$), then sum the loss the rest still carry ($\sum_{i>i^\star}b_i\asymp(i^\star)^{1-\alpha_s}$). The spectrum's decay is the "bias": it fixes the order in which the target is learned and the shape of the loss curve.

## Why it works

1. **Per-mode decay.** Kernel GD on the training set is linear: with MSE, $\dot r=-\frac1nKr$ (or $r\leftarrow(I-\eta K/n)r$), so in $K$'s eigenbasis each residual component decays independently ([[gd-quadratic-stability]], [[ntk-linearization]]). In function space, $K$'s eigenfunctions are the population analogue.
2. **Cutoff (OPT p4, p7).** $(1-\varepsilon)^t$ is $\approx1$ for $t\ll1/\varepsilon$ and $\approx0$ for $t\gg1/\varepsilon$; mode $i$ collapses once $\eta\lambda_it\gg1$, i.e. $i^{-\alpha_c}\gg1/t\iff i\ll t^{1/\alpha_c}$.
3. **Tail sum.** $\mathcal L\approx\frac12\sum_{i\ge i^\star}b_i\asymp\int_{i^\star}^dx^{-\alpha_s}dx=\frac{(i^\star)^{1-\alpha_s}-d^{1-\alpha_s}}{\alpha_s-1}$; for $t\ll d^{\alpha_c}$ the $d$ term is negligible ($\alpha_s>1$), giving $t^{-(\alpha_s-1)/\alpha_c}$.
4. **Finite $d$.** $\kappa=\lambda_1/\lambda_d=d^{\alpha_c}$; once $t\gtrsim d^{\alpha_c}$ even the last mode collapses and the remaining $\Theta(d^{1-\alpha_s})$ decays exponentially.
5. **Versus the worst case.** $(w_i^{(0)}-w_i^\star)^2=b_i/\lambda_i\propto i^{\alpha_c-\alpha_s}$, so a finite $R=\|w^{(0)}-w^\star\|$ as $d\to\infty$ needs $\alpha_s>\alpha_c+1$, i.e. $\gamma=(\alpha_s-1)/\alpha_c>1$: whenever $O(LR^2/t)$ applies, GD is strictly faster than $1/t$; for $1<\alpha_s\le\alpha_c+1$ the loss is finite but $R=\infty$ and the rate is slower than $1/t$.
6. **Identifying eigenfunctions.** Rotation-invariant (dot-product) kernels on the sphere are diagonalized by spherical harmonics (Funk-Hecke); on the circle, a kernel depending only on the angle is a convolution, so Fourier modes; for Gaussian data in high dimension, Hermite degree (the NTK on degree-$k$ harmonics has $\Theta(d^k)$ eigenvalues of size $\Theta(d^{-k})$, already $\lambda_i\propto1/i$; OPT p5) ([[hermite-gaussian-expansion]], [[eigenfunction-expansion]]).

**Worked example (from paper: Basri et al. 2019, arXiv:1906.00425 §3.2, §4.1, eqs. 12-13).** Two-layer ReLU net, first layer trained, readout signs fixed, data uniform on the circle. The kernel is a convolution, so its eigenvectors are $\cos k\phi,\sin k\phi$, with (no bias) $a_0=1/\pi^2$, $a_1=1/4$, $a_k=\frac{2(k^2+1)}{\pi^2(k^2-1)^2}$ for even $k\ge2$, and $0$ for odd $k\ge3$. Compute: $a_2=\frac{10}{9\pi^2}\approx0.113$, $a_4=\frac{34}{225\pi^2}\approx0.0153$, so frequency 4 needs $\approx7.4\times$ as many steps as frequency 2; asymptotically $a_k\approx\frac2{\pi^2k^2}$, so time $\propto k^2$. Odd $k\ge3$ are in the null space (never learned) unless a bias is added (homogeneous coordinate $(x,1)/\sqrt2$), which gives $\frac1{\pi^2k^2}$ for odd $k\ge2$. Measured convergence-time exponents on $S^1$: 2.15 (no bias), 1.94 (bias).

## Variants and scaling up

- **Momentum doubles the exponent** (Thm 4): modes collapse down to $1/T^2$, so $\mathcal L\asymp T^{-2(\alpha_s-1)/\alpha_c}$ up to $T\le d^{\alpha_c/2}$ ([[momentum-heavy-ball]]).
- **High dimension: kernels learn by degree (FL Thm 2, Ghorbani et al., Mei et al.).** $x\sim\mathrm{Unif}(S^{d-1}(\sqrt d))$, inner-product kernel of rank $N$, $n$ samples, $\min\{n,N\}=d^{p+\epsilon}$: $\hat f\to P_{\le p}f^\star$ in $L^2$. Degree-$k$ components sit at eigenvalue $\asymp d^{-k}$, so they need $d^k$ samples or features. Lower-bound side: [[kernel-and-query-lower-bounds]].
- **Higher-dimensional spheres (from paper: Basri §4.2).** On $S^2$ convergence times grow roughly like $k^3$; their estimate that coefficients decay "roughly as $1/k^d$" (ambient dimension $d$) is numerical, not proved.
- **Opposite ordering for differential operators (Goh 2017 "colorization"; taught directly).** GD on $\frac12w^\top L_Gw+\dots$ with a graph Laplacian $L_G$: high-frequency error = large eigenvalue = removed fast; low-frequency error = small eigenvalue = slow. Same mechanism ("large eigenvalue first"), opposite frequency order: smoothing kernels have large eigenvalues at low frequency, Laplacians at high frequency. This is why Jacobi smooths and multigrid needs a coarse grid ([[discrete-laplacian-spectrum]], [[multigrid-two-grid]]).
- **Early stopping as a spectral filter (taught directly).** After $t$ steps from 0, GD on least squares applies $1-(1-\eta\lambda)^t$ to each mode, vs Tikhonov's $\frac\lambda{\lambda+\alpha}$; $t\leftrightarrow1/(\eta\alpha)$ ([[tikhonov-regularization]]).
- **Fourier features (from paper abstract: Tancik et al. 2020, arXiv:2006.10739; body not read).** Mapping inputs through Fourier features makes the effective NTK stationary with a tunable bandwidth, letting MLPs fit high frequencies in low-dimensional domains.

## Recognition

- "Which part of the target does a wide net / kernel / linearized model learn first, or after $n$ samples?": eigen-decompose the kernel, sort by eigenvalue.
- A loss curve that is a power law in $t$: suspect power-law spectrum and source; exponent $(\alpha_s-1)/\alpha_c$, then an exponential tail at $t\approx\kappa$.
- A PINN or MLP that fits the smooth part of a solution and never the oscillatory part: spectral bias; fixes are features (Fourier), preconditioning, loss weights.
- Laplacian-type Hessians (PDE residuals, graph smoothers): flip the frequency ordering.

## Applications

- **Source/capacity Theorem 3 with the two-step heuristic, finite-$d$ cutoff and the $\alpha_c=3,\alpha_s=2$ figure ($t^{-1/3}$ until $t=d^{3}$)**; comparison with the worst-case rate; conventions of Caponnetto-De Vito, Bordelon et al., Li et al. (sources/18.S995/optimization.pdf#p5, sources/18.S995/optimization.pdf#p6, sources/18.S995/optimization.pdf#p7).
- **Momentum under source/capacity, Theorem 4** (sources/18.S995/optimization.pdf#p11, sources/18.S995/optimization.pdf#p12).
- **NTK staircase on a ReLU single-index target**: plateaus at the best degree-1 and degree-2 fits; no drop at $n=d^3$ because ReLU's $c_3=0$ (sources/18.S995/feature-learning.pdf#p4, sources/18.S995/feature-learning.pdf#p5, sources/18.S995/feature-learning.pdf#p6).
- **Circle frequencies, $k^2$ times, bias fixes odd modes** (from paper: arXiv:1906.00425 §3-4, Figs. 6-7).
- **PINNs (from paper: Wang-Yu-Perdikaris, arXiv:2007.14527):** with $K(0)=Q^\top\Lambda Q$, the $i$-th error component decays like $e^{-\lambda_it}$ (§5, eq. 5.3); average rate $c=\mathrm{tr}(K)/n$ (Def. 5.1); $K_{rr}$'s eigenvalues dwarf $K_{uu}$'s, so the residual is fitted long before the boundary data (§5, Fig. 1); adaptive weights $\lambda_b=\mathrm{tr}(K)/\mathrm{tr}(K_{uu})$, $\lambda_r=\mathrm{tr}(K)/\mathrm{tr}(K_{rr})$ (§6, eqs. 6.5-6.6); for $u=\sin(4\pi x)$ on 1D Poisson they compute $\lambda_b\approx100$, $\lambda_r=1$, and the relative $L^2$ error drops from $2.40\times10^{-1}$ to $1.63\times10^{-3}$ (§7.2). Telling-apart (via U17): the residual loss weights each mode by $|\text{symbol}|^2$ of the operator, which pushes the effective spectrum toward high frequencies ([[pinn-operator-preconditioning]], [[pinn-residual-training]]).
- **FNO (bridge, via U17):** keeping $k_{\max}$ Fourier modes is an explicit low-pass in the architecture, unlike training-induced spectral bias ([[fourier-neural-operator]]).
- **Krylov contrast (taught directly):** GD's residual polynomial $(1-\eta\lambda)^t$ is a fixed polynomial; Krylov methods choose the polynomial adaptively to kill the spectrum faster ([[krylov-polynomial-argument]]).
- Quiz/pset coverage: not available.

Note (errata): Basri et al. App. B.4 cites "Thm. 3" for the odd-frequency result, but Thm. 3 in their body is Funk-Hecke (numbering slip). Their "$1/k^d$" uses the ambient dimension ($S^1\subset\mathbb R^2$ gives $1/k^2$).

## Facets

- statement
- derivation
- recognition
- applications
- per-mode-decay
- learned-mode-cutoff
- source-capacity-power-law
- finite-d-exponential-tail
- faster-than-1-over-t-when-R-finite
- funk-hecke-harmonics
- circle-k-squared
- bias-and-odd-frequencies
- degree-p-needs-d-to-the-p
- laplacian-reverses-ordering
- early-stopping-filter
- fourier-features
- pinn-ntk-trace-weights

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
