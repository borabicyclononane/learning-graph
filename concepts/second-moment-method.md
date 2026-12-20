---
id: second-moment-method
title: The second moment method: first moment, Paley-Zygmund, test-function bounds
areas: [6.7720]
prereqs: [coupling-method, martingale-concentration, entropy-kl-mi]
confusable: [chernoff-mgf-method]
shares_idea: [contiguity-planting, janson-inequality, likelihood-as-mutual-information]
sources: [sources/6.7720/lec01.pdf#p3, sources/6.7720/lec02.pdf#p1, sources/6.7720/lec02.pdf#p4, sources/6.7720/lec03.pdf#p3, sources/6.7720/lec03.pdf#p5, sources/6.7720/lec03.pdf#p6, sources/6.7720/lec12.pdf#p2, sources/6.7720/lec12.pdf#p3, sources/6.7720/lec12.pdf#p4, sources/6.7720/lec15.pdf#p1]
---

Target level 2. Builds on: [[coupling-method]] (TV as a sup over test functions), [[martingale-concentration]] (the concentration trick), [[entropy-kl-mi]] (the entropy exponents from Stirling).

## Statement

The move: to show a structure exists (or two laws differ), compute moments of a count $X$ built as a sum of indicators. **First moment** (upper bound): $\Pr[X\ge1]\le\mathbb{E}X$, so $\mathbb{E}X\to0$ means the structure is absent. **Second moment** (lower bound): the count concentrates enough to be positive when $\mathbb{E}[X^2]\le C\,\mathbb{E}[X]^2$.

$$\boxed{\Pr[X>\theta\,\mathbb{E}X]\ \ge\ (1-\theta)^2\,\frac{\mathbb{E}[X]^2}{\mathbb{E}[X^2]},\qquad X\ge0,\ 0\le\theta\le1}\qquad(\text{Paley-Zygmund, lec02 Thm 1.1})$$

Read it as: Chebyshev only gives a useful lower bound when $\mathrm{Var}X\ll\mathbb{E}[X]^2$; Paley-Zygmund stays meaningful whenever $\mathbb{E}[X^2]\le C\mathbb{E}[X]^2$ for any constant $C$, but then the conclusion is only a constant probability.

Inference version (lec03 Lemma 3.2): $d_{TV}(\mu,\nu)\ge\frac14\sup_f\frac{(\mathbb{E}_\mu f-\mathbb{E}_\nu f)^2}{\mathrm{Var}_{(\mu+\nu)/2}f}$ (signal squared over noise), with converse (Lemma 3.3) $d_{TV}^2\le\frac14\sup_f\frac{(\mathbb{E}_\mu f-\mathbb{E}_\nu f)^2}{\mathrm{Var}_\mu f}$. Two laws are distinguishable iff some statistic's mean gap is at least its standard deviation.

## Why it works

Split $\mathbb{E}X=\mathbb{E}[X\mathbf 1_{X\le\theta\mathbb{E}X}]+\mathbb{E}[X\mathbf 1_{X>\theta\mathbb{E}X}]$; the first piece is $\le\theta\mathbb{E}X$, Cauchy-Schwarz bounds the second by $\sqrt{\mathbb{E}[X^2]\Pr[X>\theta\mathbb{E}X]}$; rearrange (lec02 p1). In use, $X=\sum_A I_A$ and $\mathbb{E}[X^2]=\sum_{A,B}\mathbb{E}[I_AI_B]$ is organised by the overlap of $A,B$: disjoint pairs contribute $\mathbb{E}[X]^2$ (independent) and the whole game is showing overlapping pairs are negligible (lec01 p3 triangles: 4 overlap cases, $p^3,p^5,p^6,p^6$ weights).

When the plain second moment fails because rare overlapping configurations blow up $\mathbb{E}[X^2]$ (independent sets in $G(n,d/n)$, lec12 p2-3: $\mathbb{E}[N_k^2]/\mathbb{E}[N_k]^2\ge e^{\Omega(n)}$), **restrict the count** to a sub-family (one vertex per block, Friedman) so the ratio is only $e^{O(n/d^{4/3})}$. That gives only an exponentially small $\Pr\ge e^{-cn/d^{4/3}}$; upgrade it with a **concentration trick**: the restricted optimum $\beta(G)$ is 1-Lipschitz in each block of edges, so [[martingale-concentration]] (Azuma on the block-exposure martingale) makes $\beta$ sharply concentrated; an exponentially-unlikely-to-be-small value contradicts concentration unless $\mathbb{E}\beta$ is already near the threshold (lec12 p4).

## Variants and scaling up

- Chebyshev form: $\Pr[X=0]\le\mathrm{Var}X/\mathbb{E}[X]^2$; first-moment threshold plus second-moment threshold give sharp thresholds (cliques in $G(n,1/2)$ near $2\log_2 n$, lec12 Thm 1.1).
- Estimator-side: TV for hypotheses $\sigma_r=\pm1$ equals the best reconstruction advantage (lec03 Lemma 3.1); $\chi^2$ is the second moment of the likelihood ratio, see [[contiguity-planting]].
- Positive correlation inputs: when overlaps are positively correlated, [[janson-inequality]] controls the *lower* tail directly.

## Recognition

- "Does a structure of size $k$ exist whp?": first moment for no, second moment (overlap sum) for yes.
- "Can any statistic tell hypothesis A from B?": compute mean gap and variance of a natural statistic (majority, count).
- Second moment gives only constant probability: look for a concentration or Lipschitz step to boost to $1-o(1)$.

## Applications

- Triangle count concentrates for constant $p$ (Chebyshev, 4-case overlap sum): sources/6.7720/lec01.pdf#p3.
- Galton-Watson survival: $\Pr[Z_\ell>0]\ge\mathbb{E}[Z_\ell]^2/\mathbb{E}[Z_\ell^2]$ bounded away from 0 when $\mu>1$ (see [[branching-process-exploration]]): sources/6.7720/lec02.pdf#p4.
- Clique number of $G(n,1/2)$ is $(1\pm\epsilon)2\log_2 n$ (Appendix A; Erdos lower bound for Ramsey numbers $m\ge 2^{k/2}$): sources/6.7720/lec12.pdf#p1.
- Independent sets in $G(n,d/n)$: first-moment upper bound $(2\ln d/d)n$ via $H(\eta)/\eta^2<d/2$; restricted second moment plus Azuma for the lower bound: sources/6.7720/lec12.pdf#p2, sources/6.7720/lec12.pdf#p3, sources/6.7720/lec12.pdf#p4.
- Kesten-Stigum reconstruction threshold $d\theta^2>1$ via Lemma 3.2 with $S_n=$ sum of leaves: sources/6.7720/lec03.pdf#p5, sources/6.7720/lec03.pdf#p6. Worked example: $d=3$ gives $\theta>1/\sqrt3$, i.e. $\epsilon<\epsilon_c=\frac12-\frac1{2\sqrt3}\approx0.211$.

Note (errata): lec02 p4 ends the Galton-Watson bound with $1/(1+\sigma^2/\mu^2)$; from the line above it, the clean constant is $1/(1+\sigma^2/(\mu(\mu-1)))$ (positivity is all that is used).

## Facets

- statement
- derivation
- recognition
- applications
- first-moment-markov
- paley-zygmund
- overlap-sum-organisation
- restricted-second-moment
- concentration-boost
- signal-vs-noise-tv-bound
- constant-probability-only

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
