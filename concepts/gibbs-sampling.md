---
id: gibbs-sampling
title: Gibbs sampling
areas: [6.7810]
prereqs: [reversibility-detailed-balance, clique-factorization-mrf, markov-chain-basics]
confusable: [metropolis-hastings, naive-mean-field]
shares_idea: [reversibility-detailed-balance, metropolis-hastings, partition-function-free-surrogates, naive-mean-field]
sources: [sources/6.7810/lec18-mcmc-algorithms.pdf#p3, sources/6.7810/lec18-mcmc-algorithms.pdf#p4, sources/6.7810/lec18-mcmc-algorithms.pdf#p5, sources/6.7810/lec19-mcmc-mixing.pdf#p11, sources/6.7810/lec19-mcmc-mixing.pdf#p12, sources/6.7810/rec09.pdf#p6, sources/6.7810/rec09.pdf#p7, sources/6.7810/rec10.pdf#p5]
---

## Statement

Algorithm (Glauber dynamics; produces approximate samples from an MRF $p(x_V) = \frac1Z\prod_{C\in cl^*(G)}\psi_C(x_C)$, $|V| = N$, without $Z$). Start from any $x^0_V$; for $t = 0,1,\dots$:
1. select $i\in V$ uniformly;
2. set $x^{t+1}_{V\setminus\{i\}} = x^t_{V\setminus\{i\}}$ and sample $x^{t+1}_i\sim p(\cdot\mid x^t_{V\setminus\{i\}})$.

As a transition matrix (18.1a–b):
$$Q_{a_V,b_V} = \begin{cases}p(b_k\mid b_{V\setminus\{k\}})/N & a_V,b_V\text{ differ only in the }k\text{th element}\\0&\text{otherwise,}\end{cases}\qquad p(b_k\mid b_{V\setminus\{k\}}) = \frac{\tilde p(b_V)}{\sum_{b_k}\tilde p(b_V)}.$$
The single-site conditional involves only the cliques containing $k$:
$$\boxed{\ p(x_k\mid x_{V\setminus\{k\}}) = \frac{\prod_{C\in cl^*_k(G)}\psi_C(x_C)}{\sum_{x_k}\prod_{C\in cl^*_k(G)}\psi_C(x_C)}\ }$$
$Q$ is reversible w.r.t. $p$ (Lemma 18.1), and for $p>0$ its graph is connected with self-loops, so $p$ is its unique stationary law. In practice: discard a burn-in, then keep every $T$th sample.

Read it as: resample one coordinate at a time from its exact conditional; that conditional depends only on the Markov blanket (neighbours) and is free of $Z$.

## Why it works

Uses [[clique-factorization-mrf]] (locality), [[reversibility-detailed-balance]] (stationarity), [[markov-chain-basics]] (convergence).

- **Locality, no $Z$** (18.2): split $cl^*(G) = cl^*_k(G)\cup cl^*_{\setminus k}(G)$ (cliques containing $k$ or not). In $p(x_k|x_{V\setminus k}) = \frac{(1/Z)\prod_C\psi_C}{\sum_{x_k}(1/Z)\prod_C\psi_C}$, the $1/Z$ and every factor in $cl^*_{\setminus k}$ (not depending on $x_k$) cancel. On a grid, only the 4 neighbours matter.
- **Detailed balance (Lemma 18.1)**: if $x_V,x'_V$ differ in more than one place both transitions are 0. If they differ exactly at $k$, use $p(x_V) = p(x_k|x_{V\setminus k})p(x_{V\setminus k})$ and $x_{V\setminus k} = x'_{V\setminus k}$:
$$p(x_V)Q_{x_Vx'_V} = \tfrac1N\,p(x_k|x'_{V\setminus k})\,p(x'_{V\setminus k})\,p(x'_k|x'_{V\setminus k}) = \tfrac1N\,p(x_k|x'_{V\setminus k})\,p(x'_V) = p(x'_V)Q_{x'_Vx_V}.$$
The middle expression is symmetric in $x_k\leftrightarrow x'_k$ — that is the whole proof.
- **Ergodicity**: $p>0$ ⇒ every single-site change has positive probability (connected) and staying put has positive probability (aperiodic).
- **Gibbs is MH with acceptance 1**: with $Q$ as MH proposal, $A_{ij} = \min\{1,\frac{p(j)Q_{ji}}{p(i)Q_{ij}}\} = 1$ by detailed balance ([[metropolis-hastings]]).

## Variants and scaling up

- **Block Gibbs**: resample a block jointly from its conditional (homework), e.g. a tree-structured block by sum-product.
- **Systematic scan** (cycle $i = 1,\dots,N$) vs the notes' random scan.
- **Ising, $\pm1$ spins** (rec09 §5): $\Pr(x^{new}_j = 1\mid x_{-j}) = \frac{1+\tanh(A_j(x_{-j}))}{2}$, $\mathbb E[x^{new}_j|x_{-j}] = \tanh(\theta_j + \sum_{k\in N(j)}\theta_{jk}x_k)$. Naive mean field uses the same local field with *means* $m_k$ in place of spins, deterministically ([[naive-mean-field]]).
- **Uniform target on $\{0,1\}^N$**: update is "pick $i$, set $X_i\sim\mathrm{Ber}(1/2)$"; shared-randomness coupling ⇒ coupon collector ⇒ mixes in $O(N\log N)$ ([[coupling-method]]).
- Burn-in length is in theory the mixing time; in practice heuristic.
- The same "single-site conditionals are $Z$-free" fact underlies pseudo-likelihood / nodewise learning ([[partition-function-free-surrogates]]).

## Recognition

- Sparse MRF / factor graph, discrete variables, unknown $Z$, easy single-site (or small-block) conditionals.
- "Write the Gibbs update for this model": keep only the factors containing $x_i$, normalize over $x_i$.
- "Show the Gibbs chain has stationary law $p$": one-site detailed balance, symmetric in $x_k\leftrightarrow x'_k$.
- Gibbs never rejects; MH proposes and may reject. An update that uses neighbour means deterministically is mean field, not Gibbs.

## Applications

- Construction (18.1), conditional from $cl^*_k(G)$ (sources/6.7810/lec18-mcmc-algorithms.pdf#p3, #p4).
- Lemma 18.1 detailed balance (sources/6.7810/lec18-mcmc-algorithms.pdf#p4).
- Implementation, burn-in, thinning, block Gibbs remark (sources/6.7810/lec18-mcmc-algorithms.pdf#p5).
- rec09 §5: Ising Gibbs update $\frac{1+\tanh A_j}{2}$ vs mean-field update (sources/6.7810/rec09.pdf#p6, #p7).
- Example 19.3 / rec10: hypercube Gibbs sampler, coupled chains with shared $Z\sim\mathrm{Ber}(1/2)$, $P(X^t\ne Y^t)\le N(1-\frac1N)^t$ by union bound, $t = \alpha N\log N$ (sources/6.7810/lec19-mcmc-mixing.pdf#p11, #p12, sources/6.7810/rec10.pdf#p5).

## Facets

- statement
- derivation
- recognition
- applications
- markov-blanket-conditional
- partition-function-cancels
- detailed-balance-proof-one-site
- ergodic-when-positive
- gibbs-as-mh-acceptance-one
- burn-in-and-thinning
- block-gibbs
- gibbs-vs-mean-field-ising
- hypercube-gibbs-coupling

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
