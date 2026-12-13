---
id: dag-factorization
title: DAG factorization
areas: [6.7810]
prereqs: [conditional-independence]
confusable: [clique-factorization-mrf]
shares_idea: [directed-minimal-imap]
sources: [sources/6.7810/lec03-directed.pdf#p1, sources/6.7810/lec03-directed.pdf#p7, sources/6.7810/lec03-directed.pdf#p15]
---

## Statement

A directed graphical model (belief network) on a DAG $G$ represents distributions of the form
$$p_{x_1,\dots,x_N}(x_1,\dots,x_N) = \prod_{i=1}^N f_i(x_i, x_{\pi_i}),\qquad \sum_{x_i} f_i(x_i,x_{\pi_i}) = 1,$$
where $\pi_i$ are the parents of $i$. **Claim 3.1:** the unique solution is $f_i(x_i,x_{\pi_i}) = p_{x_i|x_{\pi_i}}(x_i|x_{\pi_i})$.

## Why it works

Take a topological ordering (parents before children). Summing the product over $x_N$ kills $f_N$ only (it is the only factor containing $x_N$), so $p_{x_1..x_{N-1}} = \prod_{i<N}f_i$. Dividing, $f_N = p_{x_N|x_1..x_{N-1}}$; since $f_N$ depends only on $x_{\pi_N}$, this equals $p_{x_N|x_{\pi_N}}$. Remove $x_N$ and induct.

Directed cycles: no consistent assignment of the $f_i$ exists, so only DAGs.

## Variants and scaling up

- **Universality:** the fully connected DAG is the chain rule $p_{x_1}p_{x_2|x_1}\cdots p_{x_N|x_1..x_{N-1}}$, so it represents everything. Removing edges adds independencies.
- **Parameter count:** $\sum_i |\mathcal{X}|^{|\pi_i|+1} \sim |\mathcal{X}|^{\max_i|\pi_i|}$ vs $|\mathcal{X}|^N$.
- **Local Markov via topological order:** with $\nu_i$ = non-parents before $i$ in the order, $x_i \perp\!\!\!\perp x_{\nu_i} \mid x_{\pi_i}$. Different orders give different CIs; d-separation gives them all ([[d-separation]]).
- Terminology: forest (≤1 parent per node), tree (connected forest), polytree (at most one path between any two nodes); trees ⊂ polytrees.

## Recognition

- A product of conditionals of each variable given a few others → draw arrows from conditioning variables.
- Contrast with [[clique-factorization-mrf]]: DAG factors are normalised conditionals and the representation is unique, no $Z$.
- To read CIs quickly: match the factorization against the chain rule.

## Applications

- Example 3.7: $x_5 \perp\!\!\!\perp \{x_1,x_2,x_4\} \mid x_3$ via a topological reorder (sources/6.7810/lec03-directed.pdf#p7).
- HMM / linear dynamical system as directed chains (sources/6.7810/lec01-introduction.pdf#p4).
- Basis of directed minimal I-maps (chain rule + pruning) ([[directed-minimal-imap]]).

## Facets

- statement
- derivation
- recognition
- applications
- factors-are-conditionals
- topological-order
- no-directed-cycles
- universality
- parameter-count
- local-markov-from-order
- forest-tree-polytree

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
