---
id: kernel-and-query-lower-bounds
title: Lower bounds by counting effective dimensions (kernels, CSQ, SQ)
areas: [18.S995]
prereqs: [hermite-gaussian-expansion, ntk-linearization, chernoff-mgf-method]
confusable: [index-model-overlap-dynamics]
shares_idea: [spectral-bias, change-of-measure, union-bound-epsilon-net]
sources: [sources/18.S995/feature-learning.pdf#p4, sources/18.S995/feature-learning.pdf#p5, sources/18.S995/feature-learning.pdf#p6, sources/18.S995/feature-learning.pdf#p7, sources/18.S995/feature-learning.pdf#p14, sources/18.S995/feature-learning.pdf#p19, sources/18.S995/feature-learning.pdf#p20, sources/18.S995/feature-learning.pdf#p21, sources/18.S995/feature-learning.pdf#p22, sources/18.S995/feature-learning.pdf#p23]
---

## Statement

Builds on: Hermite / Fourier-Walsh orthogonality and Parseval ([[hermite-gaussian-expansion]]), the fact that kernel predictors live in a label-independent span ([[ntk-linearization]]), and Hoeffding for simulating queries ([[chernoff-mgf-method]]). New here: turning "nearly orthogonal targets" into a counting lower bound via Cauchy-Schwarz.

The move: to show a restricted learner cannot fit a family of targets $f_w$ (random hidden direction $w$), **count dimensions**. If the learner's output is confined to a fixed $N$-dimensional subspace (a kernel with $N$ features or $n$ samples), or it only sees a few noisy correlations (SQ/CSQ), it can capture only a $\sqrt{\dim/D}$ fraction of a family whose members are nearly orthogonal, where $D$ is the family's effective dimension. Lemma 1 (FL p7): with participation ratio $D_{PR}(V)=\frac{(\mathbb E\|V\|^2)^2}{\mathbb E\langle V,V'\rangle^2}=\frac{(\mathrm{tr}\Sigma)^2}{\|\Sigma\|_F^2}$ ($V'$ an independent copy, $\Sigma=\mathbb E VV^\top$), for a fixed subspace $F$
$$\boxed{\mathbb E_w\|P_Ff_w\|^2\le\mathbb E_w\|f_w\|^2\sqrt{\frac{\dim F}{D_{PR}(f_w)}}}$$
Consequences: kernels (rank $N$, $n$ samples) with $\min\{n,N\}\ll d^{p+1}$ learn no better than the best degree-$p$ polynomial, $\mathbb E\|\hat f-f^\star\|^2\ge\|P_{>p}\varphi\|^2\big(1-C_p\sqrt{\min\{n,N\}/d^{p+1}}\big)$; CSQ learners need $qn\gtrsim\binom dk\approx d^k$ for $k$-parities and $n\gtrsim\tilde\Omega(d^{k^\star/2})$ for single-index models with information exponent $k^\star$; SQ learners need $n\gtrsim(d/\log d)^{k^\star_{gen}/2}$ (generative exponent).

Read it as: a learner that cannot adapt its features to the labels must have as many dimensions as the target family has "nearly orthogonal directions"; degree-$k$ parts of a random-direction target have $\asymp d^k$ of them.

## Why it works

1. **Lemma 1.** Normalize $\mathbb E\|f_w\|^2=1$; $\mathbb E\|P_Ff_w\|^2=\mathrm{tr}(P_F\Sigma)\le\|P_F\|_F\|\Sigma\|_F=\sqrt{\dim F}\sqrt{1/D}$ (Cauchy-Schwarz in Hilbert-Schmidt norm).
2. **Kernels live in a fixed subspace (FL p6).** $f(x)=a\cdot\psi(x)$; the gradient is $\sum_i\ell'(\cdot)\psi(x_i)\in S=\mathrm{span}\{\psi(x_i)\}$, so from $a=0$ the predictor stays in $F$ with $\dim F\le\min\{n,N\}$, and $F$ depends on inputs, not labels (random features $N=m$, NTK $N\asymp md$).
3. **High degree is high-dimensional (FL p7).** $\langle P_{>p}f_w,P_{>p}f_v\rangle=\sum_{k>p}c_k^2(w\cdot v)^k\le\|P_{>p}\varphi\|^2|w\cdot v|^{p+1}$ and $\mathbb E(w\cdot v)^{2p+2}=\Theta(d^{-(p+1)})$, so $D_{PR}(P_{>p}f_w)=\Omega_p(d^{p+1})$; drop the low-degree part ($\|\hat f-f_w\|\ge\|P_{>p}\hat f-P_{>p}f_w\|$) and apply Lemma 1.
4. **CSQ parity bound (FL p21).** Adversary answers 0; a query $h$ with $\mathbb E h^2\le1$ can have $|\langle h,\chi_S\rangle|>\tau$ for at most $1/\tau^2=n$ sets (Parseval), so $q$ queries rule out $\le qn$ of $\binom dk$ candidates. Lemma 2 generalizes Parseval to nearly orthogonal targets: if $\Pr_v(|\rho(w,v)|>\varepsilon)\le\delta$ for all $w$ and $\tau^2\ge2\varepsilon$, a query rules out at most a $2\delta/\tau^2$ fraction.
5. **SQ (FL p22-23).** Answer with the null distribution (labels independent of $x$); the error is $\langle h,L_w-1\rangle_{D_0}$ with likelihood ratio $L_w=\frac{dP_w}{dD_0}$ ([[change-of-measure]]), so replace $f_w$ by $L_w-1$, whose Hermite coefficients are $\mathbb E[h_k(z)\mid y]$; the first nonzero one is the generative exponent.

**Worked example (FL p23, plus arithmetic).** Single-index with $\varphi=h_3\propto z^3-3z$: $k^\star=3$, so CSQ needs $n\gtrsim d^{1.5}$ and plain online SGD $d^2$. But the label transform $T(y)=y\mathbf 1\{|y|>2\}$ is monotone in the tails, so correlates with $z$: $k^\star_{gen}=1$, and SQ / polynomial-time learners need only $\approx d$. With $d=10^4$: $10^6$ vs $10^4$ samples. In general every polynomial link has $k^\star_{gen}=1$ unless it is even (then 2).

## Variants and scaling up

- **Boolean version (Thm 5, FL p14).** Juntas on random $r$ coordinates: kernels with $d^p\ll\min\{n,N\}\ll d^{p+1}$ learn exactly $P_{\le p}f^\star$; $D_{PR}(\chi_S)=\binom dk\asymp d^k$.
- **Definitions (FL p20).** SQ (Kearns): query $h:\mathbb R^d\times\mathbb R\to[-1,1]$, answer within tolerance $\tau$; CSQ (Bshouty-Feldman): $h(x,y)=y\,h(x)$; low-degree: output a polynomial of degree $\le(\log d)^{1.01}$ in the samples. $\tau\approx n^{-1/2}$ (Hoeffding simulation). Why CSQ: for $\pm1$ labels CSQ = SQ; square-loss gradients are correlational queries (plus a label-free term).
- **Matching upper bounds.** SGD with batch $\approx d^{k-1}$ learns $k$-parity in $O(\log d)$ steps, so $qn\approx d^k$ (HW2 P1, not committed); smoothed SGD reaches $d^{\max(1,k^\star/2)}$; a poly-time algorithm reaches $d^{\max(1,k^\star_{gen}/2)}$ (Damian et al. 2024).
- **Why restrict the learner (FL p19-20).** With unrestricted architectures, SGD on a poly-size network can emulate any poly-time algorithm (Abbe-Sandon 2020), so a lower bound against all networks would separate P from NP; restricted classes contain almost every known noise-robust algorithm.

## Recognition

- "Can a kernel / random features / NTK learn this?": compute the degree profile of the target and compare $\min\{n,N\}$ with $d^{p+1}$.
- "Is this problem genuinely hard or just hard for SGD?": CSQ for gradient methods with square loss, SQ if labels can be transformed, generative vs information exponent.
- A family of nearly orthogonal targets: participation ratio.

## Applications

- **NTK vs mean-field experiment and Thm 2** (sources/18.S995/feature-learning.pdf#p4, sources/18.S995/feature-learning.pdf#p5).
- **Kernel lower bound: fixed subspace, Def. 2, Lemma 1, degree-$p$ bound** (sources/18.S995/feature-learning.pdf#p6, sources/18.S995/feature-learning.pdf#p7).
- **Juntas, Thm 5** (sources/18.S995/feature-learning.pdf#p14).
- **SQ/CSQ/low-degree, parity bound, Lemma 2, single-index CSQ, SQ and Cor. 3, cubic example** (sources/18.S995/feature-learning.pdf#p19 to #p23).
- Quiz/pset coverage: HW2 P1 (not committed).

## Facets

- statement
- derivation
- recognition
- applications
- participation-ratio
- subspace-capture-lemma
- kernel-predictor-in-fixed-span
- kernel-degree-p-limit
- sq-csq-low-degree-definitions
- parseval-counting-for-parities
- near-orthogonal-family-lemma-2
- likelihood-ratio-for-sq
- generative-exponent
- why-restrict-the-learner

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
