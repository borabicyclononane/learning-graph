---
id: local-sampling
title: Local sampling from Gibbs measures via correlation decay
areas: [6.7720]
prereqs: [spatial-mixing-tree-recursion, branching-process-exploration, coupling-method, gibbs-sampling]
confusable: [gibbs-sampling]
shares_idea: [branching-process-exploration, coupling-method, spatial-mixing-tree-recursion]
sources: [sources/6.7720/lec26.pdf#p1, sources/6.7720/lec26.pdf#p2, sources/6.7720/lec26.pdf#p3]
---

Target level 2. Builds on: [[spatial-mixing-tree-recursion]] (strong spatial mixing is the hypothesis), [[coupling-method]] (sequential coupling plus union bound), [[branching-process-exploration]] (the recursion tree is a subcritical GW process), [[gibbs-sampling]] (the target distribution).

## Statement

The move: sample the marginal of a Gibbs measure on a finite $S$ (with boundary pinning $\tau$) in a graph too large to store, by **looking only at a neighbourhood whose size depends on the accuracy, not on the graph**.

Reduction: order $S=\{v_1,\dots,v_\ell\}$ and sample one vertex at a time from $\mu_{v_k}^{\tau,\sigma(v_1..v_{k-1})}$. Under SSM with rate $1-\delta$:

$$\boxed{\text{enumerate }B_L(v),\ L\asymp\tfrac1\delta\log\tfrac1\epsilon;\ \text{pin its sphere arbitrarily};\ \text{brute-force sample }v\ \Rightarrow\ \|\mu^\tau_S-\mathrm{Law}(\sigma)\|_{TV}\le\epsilon|S|}$$

Read it as: SSM says the far boundary can be chosen arbitrarily at cost $(1-\delta)^L\le\epsilon$; the price is brute force over $q^{|B_L(v)|}$ configurations (constant for constant $\epsilon,\Delta$).

## Why it works

Single vertex: $\|\mu^\tau_v-\mu^{\tau,\eta}_v\|_{TV}\lesssim(1-\delta)^L\le\epsilon$ for any sphere pinning $\eta$ and the algorithm samples exactly from $\mu^{\tau,\eta}_v$. General $S$: couple the algorithm's output with a true sample vertex by vertex ([[coupling-method]]); each step fails w.p. $\le\epsilon$ given the previous agree; union bound gives $\epsilon|S|$ (Lemma 0.1).

**Perfect sampling (lazy recursion, hardcore with $\lambda<1/(\Delta-1)$, Anand-Jerrum).** Exact marginal $\Pr[v\leftarrow\text{out}\mid\tau]$ is easy once $v$'s neighbours are pinned, but recursing to learn them never terminates. Fix: $\Pr[v\leftarrow\text{out}\mid\tau]\ge\frac1{1+\lambda}$ always (Lemma 1.1). Draw $U\sim\mathrm{Unif}[0,1]$; if $U\le\frac1{1+\lambda}$ output out immediately (no recursion). Otherwise recursively sample the neighbours, then finish with the exact conditional. The number of recursive calls spawned at a vertex is $0$ w.p. $\frac1{1+\lambda}$ and $\deg v$ w.p. $\frac\lambda{1+\lambda}$, dominated by GW with this offspring law at $\Delta$, mean $\frac{\lambda\Delta}{1+\lambda}<1\iff\lambda<\frac1{\Delta-1}$: subcritical, so expected $O(1)$ calls and termination w.p. 1. Correctness: truncating at depth $h$ (brute force) and sending $h\to\infty$ (sketched).

## Variants and scaling up

- Polynomial (not exponential) dependence on $|S|,1/\epsilon$: belief propagation on the self-avoiding-walk tree (Weitz), needing stronger decay.
- Perfect sampling when $\lambda<1/(\Delta-1)$ is exactly Dobrushin's condition, where Glauber mixes in $O(n\log n)$ ([[path-coupling-dobrushin]]).

## Recognition

- Infinite or enormous graph, only need a few marginals, graph accessed through a neighbourhood oracle.
- Any algorithm whose recursion fan-out is random and bounded by a subcritical branching process.

## Applications

- Constant-time approximate local sampler: sources/6.7720/lec26.pdf#p2.
- Perfect local sampler for hardcore: sources/6.7720/lec26.pdf#p3. Worked example: $\Delta=4$ needs $\lambda<\frac13$; at $\lambda=\frac14$ the offspring mean is $\frac{4\cdot1/4}{5/4}=0.8<1$ (computed here).

## Facets

- statement
- derivation
- recognition
- applications
- reduction-to-single-vertex
- ssm-truncation-radius
- coupling-union-bound-eps-times-S
- lazy-coin-lower-bound
- gw-domination-running-time
- las-vegas-perfect-sampling

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
