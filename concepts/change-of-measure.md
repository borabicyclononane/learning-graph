---
id: change-of-measure
title: Change of measure: importance sampling and accept-reject
areas: [6.7810]
prereqs: [empirical-average-estimators]
confusable: [metropolis-hastings]
shares_idea: [metropolis-hastings, sum-product-trees]
sources: [sources/6.7810/lec17-sampling-monte-carlo.pdf#p3, sources/6.7810/lec17-sampling-monte-carlo.pdf#p4, sources/6.7810/lec17-sampling-monte-carlo.pdf#p5, sources/6.7810/lec17-sampling-monte-carlo.pdf#p6, sources/6.7810/lec17-sampling-monte-carlo.pdf#p7, sources/6.7810/lec17-sampling-monte-carlo.pdf#p8, sources/6.7810/lec18-mcmc-algorithms.pdf#p5, sources/6.7810/lec18-mcmc-algorithms.pdf#p6, sources/6.7810/lec18-mcmc-algorithms.pdf#p9]
---

## Statement

The move: you want $\mathbb E_p[f]$ or samples from $p$, but can only sample a convenient **proposal** $q$ (uniform, product, tree). Multiply and divide by $q$ and correct with the **likelihood ratio** $p/q$ (or $\tilde p/q$ when $Z$ is unknown):
- keep every sample with weight $p/q$ → **importance sampling** (gives expectations);
- keep each sample with probability $\tilde p/(Cq)$ → **accept-reject** (gives exact samples).

The core identity (support condition: $q(x)>0$ wherever $p(x)>0$):
$$\boxed{\ \mu^* = \int p(x)f(x)\,dx = \int q(x)\underbrace{\Big[\frac{p(x)}{q(x)}f(x)\Big]}_{=:g(x)}dx = \mathbb E_{X\sim q}[g(X)]\ }\qquad(17.3a)$$

**Importance sampling.** $X_i\sim q$ i.i.d., $\widehat\mu^q_n = \frac1n\sum_i\frac{p(X_i)}{q(X_i)}f(X_i)$ (17.3b): unbiased with
$$\operatorname{var}(\widehat\mu^q_n) = \frac1n\Big[\int\frac{p^2(x)f^2(x)}{q(x)}dx - (\mu^*)^2\Big].\qquad(17.3c)$$

**Accept-reject.** $p = \tilde p/Z_p$, $\tilde p$ computable, $\tilde p(x)/q(x)\le C$ for all $x$ (17.5). (1) $X\sim q$, independent $U\sim\mathrm{Uni}[0,1]$; (2) accept $Y = X$ if $U\le\tilde p(X)/(Cq(X))$; (3) else return to (1); (4) return $Y$. Then $Y\sim p$ exactly, acceptance probability per round $Z_p/C\le1$, number of rounds geometric with mean $C/Z_p$. (lec18 writes $\tilde p\le cq$ (18.4), coin $u\in\{A,R\}$ with $p_{u|x'}(A|x') = \tilde p(x')/(cq(x'))$ (18.5), rate $Z/c$.)

Read it as: sample from the wrong distribution, then fix it by the ratio — reweight (IS) or thin (AR). Darts under the envelope $Cq$, kept if under $\tilde p$, are uniform under $\tilde p$.

Note (errata): the notes print (17.3c) with $p^2(x)f(x)/q(x)$; it should be $p^2(x)f^2(x)/q(x)$, since $\operatorname{var}_q(g) = \mathbb E_q[g^2] - (\mathbb E_qg)^2 = \int q\frac{p^2f^2}{q^2} - (\mu^*)^2$.

## Why it works

- **IS**: (17.3a) is multiply-and-divide by $q$; the support condition makes $p/q$ well-defined. Unbiasedness is linearity; variance is $\frac1n\operatorname{var}_q(g)$ as above.
- **Best proposal**: $q\propto p|f|$ minimizes $\int p^2f^2/q$ (zero variance if $f\ge0$) but needs the answer $\mu^*$ — the "cheating" of Example 17.1. Practical message: put $q$'s mass where $p|f|$ is large.
- **AR correctness**: for any $B$,
$$\mathbb P[Y\in B] = \frac{\mathbb P[X\in B,\ U\le\tilde p(X)/Cq(X)]}{\mathbb P[U\le\tilde p(X)/Cq(X)]}.$$
Conditioning on $X = x$: $\mathbb P[U\le\tilde p(x)/Cq(x)\mid X=x] = \tilde p(x)/(Cq(x))$ — needs (17.5) so this is $\le1$. Averaging over $X\sim q$, $q$ cancels: denominator $\int\tilde p/C = Z_p/C$, numerator $\frac{Z_p}{C}\int_Bp$. Ratio $= \int_Bp$.
- **AR via Bayes** (lec18 App. A): $p_{x'|u}(x|A)\propto p_{u|x'}(A|x)q(x) = \tilde p(x)/c\propto p(x)$; $P(u = A) = \sum_{x'}\tilde p(x')/c = Z/c$.

## Variants and scaling up

- **Self-normalized ("double Monte Carlo") IS** for unknown $Z$, $p = e^F/Z$ (Example 17.2): with uniform proposals on $\mathcal X^d$,
$\widetilde\mu_n = \frac{\frac1n\sum_ie^{F(X_i)}h(X_i)}{\frac1n\sum_ie^{F(X_i)}}$ — numerator and denominator both estimate quantities proportional to $Z$; consistent, biased for finite $n$.
- **Spanning-tree proposal**: $F = \sum_{(j,k)\in E}F_{jk}$, spanning tree $T$, $q = e^{F_T}/Z_q$. Sum-product gives $q$'s node/edge marginals, so $q$ is exactly samplable (ancestral sampling down the tree). Ratio $e^F/q = Z_qe^{F_{G\setminus T}}$, $F_{G\setminus T} = \sum_{(j,k)\in E\setminus E(T)}F_{jk}$, so $Z_q$ cancels in the self-normalized ratio:
$$\widetilde\mu^q_n = \frac{\frac1n\sum_ih(\widetilde X_i)e^{F_{G\setminus T}(\widetilde X_i)}}{\frac1n\sum_ie^{F_{G\setminus T}(\widetilde X_i)}}.$$
The weights only involve the edges $q$ left out (extreme case: a single cycle, one edge).
- **Same tree for AR**: $\tilde p/q = Z_qe^{F_{G\setminus T}(x)}$, so need $e^{F_{G\setminus T}}$ bounded.
- **High dimension**: AR needs a global $C\ge\sup\tilde p/q$, typically $C\gg Z_p$, so acceptance $Z_p/C\ll1$ exactly when $\mathcal X$ is large. Imposing the acceptance step **locally**, between current state and proposed move, makes $Z$ cancel in a ratio and needs no global $C$: that is [[metropolis-hastings]].
- Named extensions: adaptive rejection sampling, envelope accept/reject methods.
- The same likelihood-ratio move reappears inside MH's acceptance ratio $\frac{p(j)Q_{ji}}{p(i)Q_{ij}}$.

## Recognition

- Can sample a simpler $q$ (uniform, product, tree) but not $p$: IS for expectations, AR for exact samples.
- Rare event: plain MC needs $n\propto1/\mu^*$ for relative accuracy; tilt $q$ so the event has probability about $1/2$.
- Unknown $Z$: self-normalize (IS) or use $\tilde p$ with an envelope constant (AR).
- "Expected running time of the sampler": $C/Z_p$ proposals.
- Weights that only involve "what $q$ dropped" (off-tree edges).
- IS vs AR vs MH: IS keeps all samples weighted; AR discards, i.i.d. exact; MH local accept, correlated samples, needs mixing.

## Applications

- IS identity, unbiasedness, variance (17.3a–c) (sources/6.7810/lec17-sampling-monte-carlo.pdf#p3).
- Example 17.1, rare events: $p = \mathrm{Ber}(\mu^*)$, $q = \mathrm{Ber}(1/2)$, $\widehat\mu^q_n = \frac1n\sum2\mu^*\widetilde X_i$, variance $\frac1n4(\mu^*)^2\cdot\frac14 = (\mu^*)^2/n\ll\mu^*(1-\mu^*)/n$; Chebyshev shows plain MC needs $n\sim1/\mu^*$ (sources/6.7810/lec17-sampling-monte-carlo.pdf#p4, #p5).
- Example 17.2: double Monte Carlo with uniform proposals in an MRF (sources/6.7810/lec17-sampling-monte-carlo.pdf#p5).
- Spanning-tree proposal via sum-product, weights $e^{F_{G\setminus T}}$ (sources/6.7810/lec17-sampling-monte-carlo.pdf#p6).
- AR correctness and acceptance rate $Z_p/C$; tree envelope $Z_qe^{F_{G\setminus T}}$ (sources/6.7810/lec17-sampling-monte-carlo.pdf#p6, #p7, #p8).
- Rejection sampling recap, inefficiency in large $\mathcal X$, "impose locally" ⇒ MH (sources/6.7810/lec18-mcmc-algorithms.pdf#p5, #p6).
- Bayes-rule proof, Appendix A (sources/6.7810/lec18-mcmc-algorithms.pdf#p9).

## Facets

- statement
- derivation
- recognition
- applications
- support-condition
- importance-weight-variance-formula
- optimal-proposal-cheating
- rare-event-half-rule
- self-normalised-estimator
- spanning-tree-proposal-weights
- envelope-condition
- acceptance-probability-Z-over-C
- geometric-running-time
- high-dimension-inefficiency
- local-vs-global-acceptance

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
