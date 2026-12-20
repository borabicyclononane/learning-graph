---
id: langevin-discretization
title: Langevin diffusion and its discretization (ULA, bias, MALA)
areas: [6.7810, sciml]
prereqs: [markov-chain-basics, metropolis-hastings]
confusable: [time-reversal-diffusion, metropolis-hastings]
shares_idea: [time-reversal-diffusion, reversibility-detailed-balance, diffusion-posterior-guidance]
sources: [sources/6.7810/lec21-langevin.pdf#p1, sources/6.7810/lec21-langevin.pdf#p2, sources/6.7810/lec21-langevin.pdf#p3, sources/6.7810/lec21-langevin.pdf#p4, sources/6.7810/lec21-langevin.pdf#p5, sources/6.7810/lec21-langevin.pdf#p9, sources/6.7810/lec21-langevin.pdf#p10, sources/6.7810/lec21-langevin.pdf#p11, sources/6.7810/lec21-langevin.pdf#p12, sources/6.7810/lec21-langevin.pdf#p13]
---

## Statement

The move: to sample a continuous density $p^\star(x)\propto\exp(-f(x))$ known only up to its normalizer, **take a gradient-descent step on $f$ and add Gaussian noise of variance $2\delta$**: the Euler-Maruyama discretization of the Langevin diffusion $dX(t)=-\nabla f(X(t))dt+\sqrt2\,dB(t)$, whose stationary law is exactly $p^\star$. Discretizing introduces an $O(\delta)$ bias; remove it, if needed, by using the step as a Metropolis-Hastings proposal (MALA).

$$\text{ULA:}\quad X^{k+1}=X^k-\delta\nabla f(X^k)+\sqrt{2\delta}\,W^k,\qquad W^k\sim N(0,I_d)\ \text{i.i.d.}\qquad(\text{LD.1.1b})$$
- Markov chain with transition $X'\mid x\sim N(x-\delta\nabla f(x),2\delta I_d)$; under regularity a unique stationary $p^\star_\delta$, $p^\star_\delta(x')=\int(4\pi\delta)^{-d/2}\exp\!\big(-\|x'-(x-\delta\nabla f(x))\|^2/(4\delta)\big)p^\star_\delta(x)dx$.
- $p^\star_\delta\ne p^\star$ for $\delta>0$, $p^\star_\delta\to p^\star$ as $\delta\to0^+$; smaller $\delta$ explores more slowly.
- Only the **Stein score** $\nabla\log p^\star=-\nabla f$ is needed (normalizer-free). Not to be confused with the Fisher score $\nabla_\theta\log p_\theta$ of MLE ([[score-function-identities]]).

**MALA.** Proposal $q(y\mid x)\propto\exp\!\big(-\|y-(x-\delta\nabla f(x))\|^2/(4\delta)\big)$ (LD.1.7a), accept with $A(x,y)=\min\Big\{1,\frac{p^\star(y)q(x\mid y)}{p^\star(x)q(y\mid x)}\Big\}$ (LD.1.7b); then $p^\star$ is exactly stationary.

Read it as: noisy gradient descent with noise tuned to the step so the chain spreads out to $e^{-f}$ instead of collapsing to $\arg\min f$.

## Why it works

**Diffusion picture (Appendix A, beyond scope).** Euler for the ODE $dx=G(x)dt$: $x^{k+1}-x^k=\int_{k\delta}^{(k+1)\delta}G(x(u))du\approx G(x^k)\delta$; with $G=-f'$ this is gradient descent. For ULA, telescope:
$$X^k-X^0=\sum_{j<k}G(X^j)\delta+\sqrt2\sum_{j<k}\sqrt\delta W^j,$$
the first sum $\approx\int_0^{k\delta}G(X(u))du$, the second is $N(0,k\delta)$, i.e. $B(k\delta)$. As $\delta\to0^+$: $dX(t)=-f'(X(t))dt+\sqrt2\,dB(t)$ (LD.1.3), whose density $p^t\to p^\star$. ULA is its discretization, hence $p^\star_\delta\approx p^\star$.

**Gaussian check (Example LD.1), the computation to know.** $f=x^2/(2\sigma^2)$: $X^{k+1}=(1-\frac\delta{\sigma^2})X^k+\sqrt{2\delta}W^k$ (LD.1.2), the discretized Ornstein-Uhlenbeck chain. Means contract by $(1-\delta/\sigma^2)$; variances satisfy $v_{k+1}=(1-\frac\delta{\sigma^2})^2v_k+2\delta$. If $|1-\delta/\sigma^2|<1$, the fixed point is
$$v_\infty=\frac{2\delta}{1-(1-\delta/\sigma^2)^2}=\frac{2\delta}{2\delta/\sigma^2-\delta^2/\sigma^4}=\boxed{\frac{\sigma^2}{1-\frac{\delta}{2\sigma^2}}},$$
so $p^\star_\delta=N\big(0,\sigma^2/(1-\frac\delta{2\sigma^2})\big)$: inflated variance, bias $O(\delta)$. The constant in $\sqrt{2\delta}$ is what makes $v_\infty\to\sigma^2$.

**MALA exactness.** MH with any proposal satisfies detailed balance $p^\star(x)q(y|x)A(x,y)=p^\star(y)q(x|y)A(y,x)$ ([[reversibility-detailed-balance]], [[metropolis-hastings]]). The proposal is **not symmetric** (its mean depends on the start through $\nabla f$), so keep
$$\frac{q(x\mid y)}{q(y\mid x)}=\exp\Big(-\frac{\|x-y+\delta\nabla f(y)\|^2-\|y-x+\delta\nabla f(x)\|^2}{4\delta}\Big).$$
Ratios $p^\star(x)/p^\star(y)=\tilde p(x)/\tilde p(y)$ and $\nabla\log p^\star=\nabla\log\tilde p$, so $Z$ never appears.

## Variants and scaling up

- Three questions for any such sampler (LD.1.3, LD.2): (1) unique stationary $p^\star_\delta$? (2) distance $p^\star_\delta$ vs $p^\star$ (beyond scope)? (3) speed to $p^\star_\delta$: [[synchronous-coupling-ula]].
- Step-size trade-off: ULA trades bias against exploration; MALA trades acceptance rate against exploration.
- ULA = MALA with acceptance forced to 1; random-walk MH = MALA without the gradient term; gradient descent = ULA with $W\equiv0$.
- Unknown score: learn it from samples ([[integration-by-parts-trick]], [[tweedie-denoising]]); the time-inhomogeneous chain $X^{k+1}=X^k+\delta g^k(X^k)+\sqrt{2\delta}W^k$ is the forward noising chain of [[time-reversal-diffusion]].
- Linear-Gaussian recursions $X^{k+1}=aX^k+bW^k$: stationary variance from $v=a^2v+b^2$, i.e. $b^2/(1-a^2)$.

## Recognition

- Density $\propto e^{-f}$ on $\mathbb{R}^d$ with computable gradient and unknown normalizer.
- An update "gradient step + $\sqrt{2\delta}$ Gaussian noise", or an SDE $dX=-\nabla f\,dt+\sqrt2\,dB$.
- "Why is ULA biased / why does the large-step histogram look wrong?" (Figure LD.1); "how do you remove the bias?" → MALA.
- An MH chain whose proposal mean is $x-\delta\nabla f(x)$: remember the asymmetric $q$ ratio.

## Applications

- **Bimodal 1-d target, small vs large step** (Figure LD.1): small $\delta$ accurate but slow, large $\delta$ fast but biased (sources/6.7810/lec21-langevin.pdf#p3, sources/6.7810/lec21-langevin.pdf#p4).
- **Gaussian stationary law (Ex. LD.1)**: variance recursion → fixed point $\sigma^2/(1-\delta/(2\sigma^2))$ (sources/6.7810/lec21-langevin.pdf#p5).
- **MALA removes the bias at the same large step** (Figure LD.2) (sources/6.7810/lec21-langevin.pdf#p10, sources/6.7810/lec21-langevin.pdf#p11).
- **MALA worked case**: $f=x^2/2$, $\delta=1$: $q(y|x)=N(0,2)$ independent of $x$ → acceptance ratio $e^{-(y^2-x^2)/4}$, an independence sampler; ULA at this step has stationary $N(0,2)$ (biased), MALA is exact.
- **ULA as Euler-Maruyama of the Langevin SDE** (sources/6.7810/lec21-langevin.pdf#p12, sources/6.7810/lec21-langevin.pdf#p13).
- **Naive score-based sampler**: run ULA with a score estimated by denoising (sources/6.7810/lec23-diffusion-sampling.pdf#p3).
- **Quality of Langevin output** via empirical $W_2$ (sources/6.7810/rec11.pdf#p1; [[wasserstein-distance]]).
- Quiz coverage: none.

Note (errata): Example LD.1 prints the stationary variance as $\sigma^2/(1-\frac{\delta\sigma^2}{2})$; the algebra above gives $\sigma^2/(1-\frac{\delta}{2\sigma^2})$ (the two agree only at $\sigma=1$).

Note (errata): MALA step 2(b) says "otherwise, return to step (a)". Read as standard MH: on rejection set $X^{k+1}=X^k$ and continue. Re-proposing until acceptance would make the chain move according to $q(y|x)A(x,y)$ normalised, which is generally not $p^\star$-reversible.

Note (errata): p1 writes $p^\star(x)\propto(-f(x))$, missing the $\exp$.

PDE applications: Langevin updates as the sampler behind score-based generative surrogates.

- **PBDL Langevin and annealed Langevin with a noise-conditional score network**: $x_{i+1}\leftarrow x_i+\epsilon\nabla_x\log p(x)+\sqrt{2\epsilon}\,z_i$ converges to samples of $p$ as $K\to\infty$, $\epsilon\to0$; a single noise level $\sigma$ either gives no usable score (too small) or blurs details (too large), so $\sigma$ is annealed downward with a score network conditioned on $\sigma$; trajectories of a regular grid of points are visualised (sources/sciml/pbdl-book/probmodels-score.ipynb#cell13, #cell19, #cell23).
- **SMDP inference as a Langevin-type step**: the Euler-Maruyama update of $dx=[-\tilde{\mathcal P}^{-1}(x)+Cs_\theta(x,t)]dt+g(t)dW$ has an inverse-physics drift in place of a pure score drift (sources/sciml/pbdl-book/probmodels-phys.md#score-matching-with-differentiable-physics; [[diffusion-posterior-guidance]]).

## Facets

- statement
- derivation
- recognition
- applications
- stein-score-vs-fisher-score
- ula-as-noisy-gradient-descent
- noise-scale-sqrt-2-delta
- gaussian-ou-stationary-variance
- discretization-bias-vs-exploration
- euler-maruyama-discretization
- langevin-sde-brownian-motion
- normalizer-free
- mala-asymmetric-proposal-ratio
- mala-reject-means-stay
- annealed-langevin-score-network
- inverse-physics-drift-sampler

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-18 (final exam P2c): sign error. ULA CLIMBS the score: X^{k+1} = X^k + δ ∇log p(X^k) + √(2δ)W = X^k − δ∇f(X^k) + √(2δ)W for p ∝ e^{−f}. Wrote X^k − δ s(X^k) with s = ∇log q. Check: the drift must point toward the mode.
