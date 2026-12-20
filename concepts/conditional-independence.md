---
id: conditional-independence
title: Conditional independence
areas: [probability, 6.7810, 6.7720]
prereqs: []
confusable: []
shares_idea: []
sources: [sources/6.7810/lec02-undirected.pdf#p5, sources/6.7810/lec04-model-relationships-expfam.pdf#p7, sources/6.7720/pset5.pdf#p2]
---

## Statement

$x \perp\!\!\!\perp y \mid z$ means $p_{x,y|z}(x,y|z) = p_{x|z}(x|z)\,p_{y|z}(y|z)$ for all values, equivalently $p_{x|y,z} = p_{x|z}$ wherever defined.

Working tools:

- **Factorization criterion.** $u \perp\!\!\!\perp v \mid w$ iff $p_{u,v,w}(u,v,w) \propto \xi_1(u,w)\,\xi_2(v,w)$ for some nonnegative $\xi_1,\xi_2$.
- **Functions.** If $u \perp\!\!\!\perp v \mid w$ then $f(u) \perp\!\!\!\perp g(v) \mid w$; in particular sub-vectors inherit CI (decomposition).
- **Weak union / contraction.** $x \perp\!\!\!\perp (y,z) \mid w \Rightarrow x \perp\!\!\!\perp y \mid (z,w)$; and $x \perp\!\!\!\perp z \mid w$ plus $x \perp\!\!\!\perp y \mid (z,w)$ gives $x \perp\!\!\!\perp (y,z) \mid w$.
- **Intersection (needs $p>0$).** $x \perp\!\!\!\perp y \mid (z,w)$ and $x \perp\!\!\!\perp z \mid (y,w)$ imply $x \perp\!\!\!\perp (y,z) \mid w$.

## Why it works

Factorization criterion: if $p \propto \xi_1(u,w)\xi_2(v,w)$, then conditioning on $w$ leaves a product of a function of $u$ and a function of $v$, which normalises to $p_{u|w}p_{v|w}$.

Intersection: with $p>0$, $p_{x|y,w} = p_{x|y,z,w} = p_{x|z,w}$, so $p_{x|y,w}$ depends on neither $y$ nor $z$. Multiply by $p_{y|w}$ and sum over $y$ to get $p_{x|w} = p_{x|z,w} = p_{x|y,z,w}$ (lec04 eqs. 6–7). Without positivity the conditionals are undefined on zero-probability sets and the argument breaks (e.g. $x=y=z$ deterministically).

## Variants and scaling up

- Marginal independence is the case $z = \emptyset$.
- Intersection is exactly what lets pairwise Markov imply global Markov ([[undirected-minimal-imap]], [[markov-properties-equivalence]]).
- CI is not monotone in the conditioning set: $x \perp\!\!\!\perp z$ does not give $x \perp\!\!\!\perp z \mid y$ (V-structure, [[three-node-structures]]).

## Recognition

- A joint written as a product where $u$ and $v$ never share a factor except through $w$: read off $u \perp\!\!\!\perp v \mid w$.
- Two CI statements with swapped conditioning sets and a positivity assumption: intersection.
- "Strictly positive" in a hypothesis is usually there for intersection.

## Applications

- "If" direction of [[hammersley-clifford]]: clique factorization splits into $\xi(x_{A^+\cup C})\xi(x_{B^+\cup C})$ (sources/6.7810/lec02-undirected.pdf#p5).
- Pairwise ⇒ global Markov induction (sources/6.7810/lec04-model-relationships-expfam.pdf#p7).
- Reading CIs off a DAG factorization by matching the chain rule ([[dag-factorization]]).
- **From 6.7720: influence multiplies along a path** [pset]: on the 1D Ising path, $\Psi(i\to j)=\Pr[\sigma_j=+1\mid\sigma_i=+1]-\Pr[\sigma_j=+1\mid\sigma_i=-1]$ satisfies $\Psi(i\to k)=\Psi(i\to j)\Psi(j\to k)$ for $i<j<k$ (pset5 Ex2(b); sources/6.7720/pset5.pdf#p2; no official solution). Sketch (taught directly): $\sigma_i\perp\!\!\!\perp\sigma_k\mid\sigma_j$, so with $q_b=\Pr[\sigma_k=+1\mid\sigma_j=b]$, $\Pr[\sigma_k=+1\mid\sigma_i=a]=q_-+\Pr[\sigma_j=+1\mid\sigma_i=a](q_+-q_-)$; differencing over $a$ gives the product. With $|\Psi|\le\tanh\beta$ per edge this is exponential decay of correlations (no phase transition in 1D; [[spatial-mixing-tree-recursion]]).

## Facets

- statement
- derivation
- recognition
- applications
- factorization-criterion
- functions-preserve-ci
- intersection-property
- positivity-counterexample

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
