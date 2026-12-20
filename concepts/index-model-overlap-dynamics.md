---
id: index-model-overlap-dynamics
title: Learning hidden directions: information exponent, staircases and leaps
areas: [18.S995]
prereqs: [hermite-gaussian-expansion, gd-quadratic-stability]
confusable: [kernel-and-query-lower-bounds]
shares_idea: [finite-sample-curvature-argument, mean-field-particle-limit, spectral-bias]
sources: [sources/18.S995/feature-learning.pdf#p3, sources/18.S995/feature-learning.pdf#p8, sources/18.S995/feature-learning.pdf#p9, sources/18.S995/feature-learning.pdf#p10, sources/18.S995/feature-learning.pdf#p11, sources/18.S995/feature-learning.pdf#p12, sources/18.S995/feature-learning.pdf#p13, sources/18.S995/feature-learning.pdf#p14, sources/18.S995/feature-learning.pdf#p15, sources/18.S995/feature-learning.pdf#p16, sources/18.S995/feature-learning.pdf#p17, sources/18.S995/feature-learning.pdf#p18, sources/18.S995/feature-learning.pdf#p19]
---

## Statement

Builds on: the Hermite overlap power series ([[hermite-gaussian-expansion]], Cor. 2) and the "solve the one-dimensional ODE for the slow variable" habit from per-mode GD analysis ([[gd-quadratic-stability]]). New here: the slow variable is the overlap with a hidden direction, and its ODE is a power law, not linear.

The move: for a target $f^\star(x)=\varphi(w^\star\cdot x)$ (single-index) or $\varphi(w_1^\star\cdot x,\dots,w_r^\star\cdot x)$ (multi-index), **reduce training to the overlap** $\rho=w\cdot w^\star$. With $x\sim\mathcal N(0,I_d)$, unit $w$, and a single neuron $\sigma=\varphi=\sum c_kh_k$ (normalized $\sum_{k\ge1}c_k^2=1$):
$$L(\rho)=\sum_{k\ge1}c_k^2(1-\rho^k)\ (4),\qquad -\nabla_wL=(w^\star-\rho w)\sum_{k\ge1}kc_k^2\rho^{k-1}\ (5)\ \text{(spherical gradient)}.$$
Random init has $\rho_0\asymp d^{-1/2}$, where the sum is dominated by its first nonzero term, $k^\star=\min\{k\ge1:c_k\ne0\}$, the **information exponent** (Def. 3). So
$$\boxed{\|\nabla L\|=\Theta\big(d^{-(k^\star-1)/2}\big)\ \text{at init},\qquad n\gtrsim d^{\max(1,k^\star-1)}\ \text{samples for SGD (Thm 4: }T_\star=d,\ d\log d,\ d^{k^\star-1})}$$
For Boolean juntas, the same count with Fourier-Walsh parities gives staircases: coordinates are unlocked in rounds, and the cost is set by the largest number of new coordinates needed at once, the **leap** $\ell$: $n\approx d^{\max(\ell-1,1)}$ (Conjecture 1, Abbe et al.).

Read it as: all the difficulty is leaving the equator. The gradient there is a tiny $\rho^{k^\star-1}$ signal competing with $n^{-1/2}$ sampling noise; once $\rho=\Theta(1)$ everything is easy, and a network reuses the found direction to fit the rest, while a kernel pays $d^k$ per degree.

## Why it works

1. **Loss in $\rho$ (FL p10).** Expand $\frac12\mathbb E(\sigma(w\cdot x)-\sigma(w^\star\cdot x))^2$: the squares give $\sum c_k^2$ each, the cross term gives $\sum c_k^2\rho^k$ by Cor. 2.
2. **Gradient (FL p11).** $\nabla_w\rho=w^\star-\rho w$ on the sphere; chain rule gives (5). For $\rho>0$ it always points toward $w^\star$, but its size is $k^\star c_{k^\star}^2\rho^{k^\star-1}\sim d^{-(k^\star-1)/2}$.
3. **Sudden drops.** Near the equator $\dot\rho\approx c\rho^{k^\star-1}$: $k^\star=2$ is exponential growth $\rho_0e^{ct}$; $k^\star=3$ gives $\rho_0/(1-c\rho_0t)$, blowing up at $t=1/(c\rho_0)$. Long nothing, then a jump.
4. **Samples (FL p11).** Empirical gradient noise $\Theta(n^{-1/2})$ must be below the signal: $n^{-1/2}\lesssim d^{-(k^\star-1)/2}\iff n\gtrsim d^{k^\star-1}$. With sample reuse, the empirical landscape is the population one plus noise; for flat losses the noise creates spurious minima near the equator until $n\gtrsim d^{k^\star-1}$ (tensor-PCA analogy).
5. **Boolean staircase (FL p15-16).** Heuristic 1: the correlation of a neuron with $\chi_S$ is $\approx\sqrt{|S|!}\,c_{|S|}\prod_{i\in S}w_i$, so $C(w)\approx\sum_S\hat f^\star(S)\sqrt{|S|!}c_{|S|}\prod_{i\in S}w_i$. For $f_2=x_1+x_1x_2+x_1x_2x_3+x_1x_2x_3x_4$: $\partial_1C\approx1+\dots=\Theta(1)$, $\partial_2C\approx w_1+\dots\sim d^{-1/2}$, etc. Only $w_1$ moves first; once $w_1=\Theta(1)$, $\partial_2C=\Theta(1)$, and so on: each step is an information-exponent-1 problem, $O(d)$ samples total, versus $d^3$ for the bare parity $x_1x_2x_3x_4$.

**Worked example (taught directly, numbers from the formulas).** $d=10^4$, $\rho_0=10^{-2}$. Information exponent 2: escape time $\approx\log(1/\rho_0)/c\approx4.6/c$, sample cost $\sim d\log d$. Information exponent 3: escape at $t\approx1/(c\rho_0)=100/c$, sample cost $\sim d^2=10^8$. Leaps (FL p17): $x_1+x_1x_2x_3+x_1\cdots x_6$ has leaps $1,2,3$, so $\ell=3$ and $n\approx d^2$; $x_1+x_1x_2x_3x_4+x_1\cdots x_6$ has leaps $1,3,2$, also $\ell=3$; adding $2x_2$ makes the leaps $1,2,2$, so $\ell=2$ and $n\approx d$: adding a term makes the target easier.

## Variants and scaling up

- **Information-theoretic baseline (Thm 1, FL p3).** Any single-index model is learnable from $n=O(d)$ samples by brute force over $\varphi$ and an $\epsilon$-net of $w^\star$ (exponential time). The gap to $d^{k^\star-1}$ is computational.
- **Monotone links: one-point convexity (Thm 3, FL p8).** If $(\sigma(a)-\sigma(b))(a-b)\ge\gamma(a-b)^2$ and $\hat\Sigma=\frac1n\sum x_ix_i^\top$ has $\lambda_{\min}=\lambda>0$, then $\langle-\nabla L(w),w^\star-w\rangle\ge\gamma^2\lambda\|w-w^\star\|^2$ and gradient flow gives $\|w_t-w^\star\|^2\le e^{-2\gamma^2\lambda t}\|w_0-w^\star\|^2$ from any init with $n\ge d$ ([[finite-sample-curvature-argument]]). Monotone links have $k^\star=1$ since $c_1\ge\gamma$.
- **The exponent is not robust (FL p13).** $\varepsilon h_2+h_4$ ($\varepsilon=0.07$) has $k^\star=2$ and escapes far faster than $h_4$. Smoothing the loss, $\tilde L(w)=\mathbb E_zL(w+\lambda z)$, brings SGD to $d^{\max(1,k^\star/2)}$, matching the CSQ bound (FL p22; [[kernel-and-query-lower-bounds]]).
- **Kernels vs networks (FL p13).** Both learn from the lowest degree first; the kernel pays $d^k$ for every degree $k$, the network $d^{\max(1,k-1)}$ for the lowest one and then reuses $w^\star$.
- **Leap complexity (Def. 4, FL p17).** $U=\emptyset$; repeatedly take $\ell_t=\min\{|S\setminus U|:S\in\mathrm{supp}f^\star,S\not\subseteq U\}$ and add all coordinates of terms achieving it; $\mathrm{Leap}=\max_t\ell_t$. Proved for non-standard SGD (layer-wise etc.) and for standard SGD on 2-parity with logistic loss (Glasgow 2024).
- **Gaussian multi-index (FL p18).** Rotation invariance changes leaps: $z_1+z_2+z_1z_2$ has leap 1 on the cube but 2 for Gaussians, since in the learned basis $u=(z_1+z_2)/\sqrt2$, $v=(z_1-z_2)/\sqrt2$ it is $\sqrt2u+\frac{u^2-v^2}2$ and $-v^2/2$ is an exponent-2 problem.
- **Staircases in the wild (FL p18-19).** Biased inputs (rare negations make $E[y\mid x_2]=0.24x_2$), shorter hops in multi-hop lookup, gradually removed chain-of-thought tokens: all build a staircase past a saddle.

## Recognition

- A target that depends on a few unknown directions or coordinates; "how many samples / steps does SGD need?": find the first nonzero Hermite (or Fourier-Walsh) degree, or the leap.
- A training curve with a long plateau then a sudden drop: escape from the equator.
- "Why does adding easier sub-tasks or biased data help?": staircase.

## Applications

- **Single-index models, Thm 1, landscape on the sphere** (sources/18.S995/feature-learning.pdf#p3).
- **Single neuron beats kernels for monotone links, Thm 3** (sources/18.S995/feature-learning.pdf#p8).
- **Four links (Wavy A, Wavy B, cubic, double hump), loss (4), information exponent table, escape dynamics, Thm 4** (sources/18.S995/feature-learning.pdf#p9 to #p12).
- **Non-robustness, kernels vs networks** (sources/18.S995/feature-learning.pdf#p13).
- **Juntas, parities, Heuristics 1-2, staircases, leap examples and figures, Gaussian multi-index, staircases in the wild** (sources/18.S995/feature-learning.pdf#p14 to #p19).
- Quiz/pset coverage: not available.

## Facets

- statement
- derivation
- recognition
- applications
- overlap-reduction
- information-exponent
- escape-from-equator
- signal-vs-noise-sample-count
- one-point-convexity
- exponent-not-robust
- kernel-vs-network-degree-cost
- staircase
- leap-complexity
- gaussian-rotation-changes-leap

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
