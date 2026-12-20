---
id: data-augmentation-chains
title: Chains from noise plus Bayesian recovery (Glauber, Swendsen-Wang, restricted Gaussian dynamics)
areas: [6.7720]
prereqs: [reversibility-detailed-balance, gibbs-sampling]
confusable: [metropolis-hastings]
shares_idea: [gibbs-sampling, tweedie-denoising, proximal-point-resolvent, langevin-discretization, diffusion-models-pde]
sources: [sources/6.7720/lec18.pdf#p2, sources/6.7720/lec18.pdf#p3, sources/6.7720/lec18.pdf#p4, sources/6.7720/lec18.pdf#p5, sources/6.7720/lec20.pdf#p2, https://arxiv.org/abs/2202.06386]
---

## Statement

The move: to design a reversible chain for $\mu$, pick **any noise channel** $N$ ($X\to Y$) and alternate "**corrupt, then sample the posterior** of $X$ given $Y$". The composite chain is automatically reversible w.r.t. $\mu$ and has nonnegative spectrum. The design choice is $N$: noisy enough that the chain moves far (mixes), structured enough that the posterior is easy to sample.

Setting (lec18 §2). $N\in\mathbb R_{\ge0}^{\Omega\times\Sigma}$ a Markov kernel, $\nu(y)=\sum_x\mu(x)N(x\to y)$, and the Bayes recovery kernel
$$R_\mu(y\to x)=\Pr[x\mid y]=\frac{\mu(x)N(x\to y)}{\nu(y)}.$$
**Lemma 2.1.** For every $\Sigma$ and every $N$, the chain $NR_\mu$ is reversible w.r.t. $\mu$:
$$\boxed{\mu(x)\,(NR_\mu)(x\to x')=\sum_{y\in\Sigma}\frac{\mu(x)N(x\to y)\,\mu(x')N(x'\to y)}{\nu(y)}\quad\text{is symmetric in }x\leftrightarrow x'}$$
Moreover all eigenvalues of $NR_\mu$ lie in $[0,1]$, so $\gamma=\gamma_*$ (lec20 Remark 1).

Read it as: draw $X\sim\mu$, corrupt it to $Y$, then draw a fresh $X'$ from the posterior given $Y$. $X$ and $X'$ are two conditionally independent draws given $Y$, so $(X,X')$ is exchangeable: that is detailed balance. The more information $N$ destroys, the faster the chain mixes (the trivial channel destroys everything and mixes in one step), but the harder the posterior is to sample.

## Why it works

**Reversibility (lec18 p3).** $\mu(x)(NR_\mu)(x\to x')=\mu(x)\sum_yN(x\to y)R_\mu(y\to x')=\sum_y\frac{\mu(x)N(x\to y)\mu(x')N(x'\to y)}{\nu(y)}$, symmetric. This is the same "write the flow as a symmetric expression" proof shape as Glauber and Metropolis ([[reversibility-detailed-balance]]).

**Nonnegative spectrum (taught directly; the lecture states it without proof).** In matrix form $R_\mu=D_\nu^{-1}N^\top D_\mu$, so $NR_\mu=ND_\nu^{-1}N^\top D_\mu$ and
$$D_\mu^{1/2}(NR_\mu)D_\mu^{-1/2}=\underbrace{D_\mu^{1/2}ND_\nu^{-1/2}}_{B}\,\underbrace{D_\nu^{-1/2}N^\top D_\mu^{1/2}}_{B^\top}=BB^\top\succeq0.$$
$NR_\mu$ is similar to a PSD matrix, so its eigenvalues are in $[0,1]$ (at most 1 because it is stochastic). No negative eigenvalues means no near-periodicity: the absolute gap equals the gap, and a Poincare inequality alone controls mixing ([[dirichlet-form-poincare]]). Further (from paper: Liu-Wong-Kong 1994, Biometrika 81:27-40, not read here): $\lambda_2(NR_\mu)$ equals the squared maximal correlation between $X$ and $Y$, the precise sense of "how much information the channel keeps".

## Variants and scaling up

- **Trivial channel** ($|\Sigma|=1$): $R_\mu$ samples $\mu$ directly, $NR_\mu=\mathbf1\mu^\top$, one-step mixing (lec18 p3).
- **Erase coordinates.** Erasing one uniformly random coordinate gives Glauber dynamics; erasing a larger random set gives block dynamics (lec18 p3; [[gibbs-sampling]]).
- **Swendsen-Wang** (lec18 p4): noise = bond percolation on monochromatic edges with $p=1-e^{-2\beta}$; posterior = independent fair coin per cluster.
- **Restricted Gaussian dynamics** (lec18 p5): noise = add $N(0,A)$; posterior $R_\mu(y\to x)\propto\mu(x)\exp(-\frac12(x-y)^\top A^{-1}(x-y))$, easy when $A$ is small (it concentrates near $y$; rejection sampling works).
- **vs Metropolis-Hastings:** MH proposes and may reject; here every step is an exact conditional draw and never rejects, but needs a tractable posterior ([[metropolis-hastings]]).
- **Literature names:** data augmentation (Tanner-Wong 1987), auxiliary-variable methods; the restricted Gaussian oracle chain is the **proximal sampler** (Lee-Shen-Tian 2021, cited in the notes).

**Bridges (taught directly unless marked).**
- *Proximal point.* With $\mu\propto e^{-f}$ and $A=hI$, the posterior density is $\propto\exp(-f(x)-\frac{\|x-y\|^2}{2h})$, the Gibbs measure of the proximal objective of $f$ at $y$. The proximal sampler is the sampling analogue of the proximal-point (implicit Euler) step, which it recovers as the noise vanishes (from paper: Chen-Chewi-Salim-Wibisono, arXiv 2202.06386, abstract read) ([[proximal-point-resolvent]], [[langevin-discretization]]).
- *Diffusion models.* One forward noising step followed by an exact reverse (posterior) step is the skeleton of diffusion-model sampling; learned denoisers approximate $R_\mu$ ([[diffusion-models-pde]], [[tweedie-denoising]]).

## Recognition

- "Design a reversible chain for $\mu$" where some partial or noisy observation makes the conditional of $X$ easy (missing coordinates, a cluster structure, a small Gaussian blur).
- A chain that alternates "sample auxiliary variable given state, then state given auxiliary variable": it is $NR_\mu$, so it is reversible with PSD spectrum, no extra proof needed.
- Low-temperature bottleneck for single-site moves: add auxiliary variables that allow global moves (Swendsen-Wang).
- Sampling analogue of a proximal step or of one denoising step.

## Applications

- **Lemma 2.1 and the trivial channel** (sources/6.7720/lec18.pdf#p2, #p3).
- **Glauber as erase-and-resample, worked:** $\Sigma$ = partial configurations on $n-1$ coordinates, $N(\sigma\to\sigma_{-i})=\frac1n$, recovery $R_\mu(\sigma_{-i}\to\sigma^{i\leftarrow+1})=\frac{\mu(\sigma^{i\leftarrow+1})}{\mu(\sigma^{i\leftarrow+1})+\mu(\sigma^{i\leftarrow-1})}$; composing, $(NR_\mu)(\sigma\to\sigma^{\oplus i})=\frac1n\frac{\mu(\sigma^{\oplus i})}{\mu(\sigma)+\mu(\sigma^{\oplus i})}$, exactly heat-bath Glauber (sources/6.7720/lec18.pdf#p3).
- **Swendsen-Wang, worked** (lec18 p4). Ising $\mu(\sigma)\propto\exp(2\beta|E_\sigma|)$, $E_\sigma$ = monochromatic edges. Deterministic channel $\sigma\mapsto E_\sigma$ fails: if $F=\emptyset$ the posterior is $\mu$ itself. With percolation $N(\sigma\to F)=p^{|F|}(1-p)^{|E_\sigma\setminus F|}$ for $F\subseteq E_\sigma$: $R_\mu(F\to\sigma)\propto e^{2\beta|E_\sigma|}(1-p)^{|E_\sigma|}$ on $\{\sigma:E_\sigma\supseteq F\}$, which is **uniform** when $1-p=e^{-2\beta}$. Algorithm: keep each monochromatic edge w.p. $1-e^{-2\beta}$, find the clusters of $(V,F)$, give each cluster an independent uniform sign (sources/6.7720/lec18.pdf#p4).
- **Swendsen-Wang mixes in polynomial time for every $\beta$** (Guo-Jerrum, Thm 2.2), against exponential Glauber mixing for low-temperature Curie-Weiss ([[conductance-cheeger]]); Peres' conjecture $O(n^{1/4}\log\frac1\epsilon)$; generalizes to Potts and the Fortuin-Kasteleyn random-cluster model (Remark 1) (sources/6.7720/lec18.pdf#p4, #p5; statements only).
- **Restricted Gaussian dynamics** (sources/6.7720/lec18.pdf#p5).
- **$\gamma=\gamma_*$ for noise-plus-posterior chains** (lec20 Remark 1; sources/6.7720/lec20.pdf#p2).

Note (errata / teaching point): lec18 p3 says sampling the posterior is the natural recovery "which minimizes the expected squared loss"; it is the posterior **mean** that minimizes squared loss (the Tweedie / MMSE denoiser, [[tweedie-denoising]]); sampling the posterior is what keeps $\mu$ stationary. Missing citations "[???]" (p2, the hard-spheres scheme of Metropolis et al. 1953) and "[SW??]" (p4, Swendsen-Wang 1987).

## Facets

- statement
- derivation
- recognition
- applications
- channel-and-posterior
- symmetric-flow-proof
- psd-spectrum-BBt
- erase-a-coordinate
- percolation-p-equals-1-minus-e-minus-2beta
- deterministic-channel-fails
- restricted-gaussian-oracle
- tractability-vs-information-tradeoff
- maximal-correlation-gap

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
