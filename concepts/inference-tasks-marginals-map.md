---
id: inference-tasks-marginals-map
title: "Inference tasks: marginals and MAP"
areas: [6.7810]
prereqs: []
confusable: []
shares_idea: [variable-elimination]
sources: [sources/6.7810/lec01-introduction.pdf#p8, sources/6.7810/lec01-introduction.pdf#p10, sources/6.7810/rec06.pdf#p4]
---

## Statement

Given a known model $p_{x,y}$ with hidden $x \in \mathcal{X}^N$ and observation $y$, the two primary inference problems are:

- **Posterior beliefs / marginalization:** compute
  $$p_{x|y}(x|y) = \frac{p_{x,y}(x,y)}{\sum_{x' \in \mathcal{X}^N} p_{x,y}(x',y)},$$
  where the denominator is the **partition function**; computing it is a marginalization. Also single-node marginals $p_{x_i|y}$.
- **Most probable configuration (MPC / MAP):**
  $$\hat{x} \in \arg\max_{x} p_{x|y}(x|y) = \arg\max_x p_{x,y}(x,y),$$
  so MAP never needs the partition function.

Without structure both cost $|\mathcal{X}|^N$: marginalizing out $M$ of $N$ variables costs $|\mathcal{X}|^M$ per value of the remaining $N-M$, total $|\mathcal{X}|^N$; MAP is a search over the whole table.

## Why it works

The cost bound is just table size: an arbitrary joint over $N$ variables needs $|\mathcal{X}|^N - 1$ numbers, so even reading it is exponential. Structure (independence, factorization over a graph) is what makes a succinct representation, and succinct representations are what allow efficient inference. Mutual independence is the extreme: $N(|\mathcal{X}|-1)$ parameters, linear time.

## Variants and scaling up

- Sum-product (marginals) vs max-product (MAP) are the same algorithm skeleton with a different semiring: [[variable-elimination]] with $\sum$ or with $\max$ plus companion argmaxes and traceback (max-product MPC elimination, rec06 §3).
- **MPC ≠ coordinatewise argmax of marginals** (rec06 Ex. 3.1): $p(1,0,0)=p(0,1,0)=3/10$, $p(0,0,1)=2/5$; each $\arg\max p_{x_i}=0$, but $p(0,0,0)=0$ and the MPC is $(0,0,1)$.
- Learning problems form a hierarchy: parameters given structure → structure given variables → alphabets → number of variables (lec01 §1.4.3).
- Partition function also appears in learning (needed for likelihood) — see [[clique-factorization-mrf]], [[exponential-family]].

## Recognition

- "Compute the probability of / the distribution of $x_i$ given ..." → marginalization.
- "Find the most likely assignment / decode" → MAP; drop normalisers.
- Any claim that MAP needs $Z$: false.

## Applications

- Kalman filter (Gaussian state-space marginals), Viterbi (HMM MAP), loopy BP for images and LDPC/Hamming decoding (sources/6.7810/lec01-introduction.pdf#p2).
- MPC vs marginal-argmax counterexample, rec06 Ex. 3.1 (sources/6.7810/rec06.pdf#p4).
- Complexity count $|\mathcal{X}|^2$ for a two-variable marginal, $|\mathcal{X}|^N$ in general (sources/6.7810/lec01-introduction.pdf#p10).

## Facets

- statement
- derivation
- recognition
- applications
- partition-function
- map-ignores-normalizer
- naive-complexity
- representation-size
- learning-hierarchy
- mpc-not-marginal-argmax

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
