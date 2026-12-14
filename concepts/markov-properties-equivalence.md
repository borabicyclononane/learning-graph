---
id: markov-properties-equivalence
title: Global, local and pairwise Markov properties
areas: [6.7810]
prereqs: [undirected-graph-separation, d-separation, hammersley-clifford]
confusable: []
shares_idea: []
sources: [sources/6.7810/lec04-model-relationships-expfam.pdf#p1]
---

## Statement

Directed (DAG, $nd(i)$ = non-descendants of $i$):

- Factorization: $p = \prod_i p(x_i\mid x_{\pi_i})$.
- Global: $x_A\perp\!\!\!\perp x_B\mid x_C$ whenever $A,B$ d-separated by $C$.
- Local: $x_i\perp\!\!\!\perp x_{nd(i)\setminus\pi_i}\mid x_{\pi_i}$.
- Pairwise: $x_i\perp\!\!\!\perp x_j\mid x_{nd(i)\setminus j}$ for all $j\in nd(i)\setminus\pi_i$.

Undirected ($N(i)$ = neighbours):

- Factorization: $p = \frac1Z\prod_{C\in cl^*(G)}\psi_C(x_C)$.
- Global: $x_A\perp\!\!\!\perp x_B\mid x_C$ whenever $C$ separates $A,B$.
- Local: $x_i\perp\!\!\!\perp x_{V\setminus(N(i)\cup\{i\})}\mid x_{N(i)}$.
- Pairwise: $x_i\perp\!\!\!\perp x_j\mid x_{V\setminus\{i,j\}}$ for all $(i,j)\notin E$.

Relations: Directed: factorization ⇔ global ⇔ local always; pairwise implies the rest only for $p>0$. Undirected: factorization ⇒ global ⇒ local ⇒ pairwise always; all four equivalent when $p>0$ (Hammersley–Clifford).

## Why it works

Forward implications: each property is a sub-list of the previous one's CIs (local is global with $A=\{i\}$, pairwise is local plus decomposition/weak union). Reverse for undirected with $p>0$: pairwise ⇒ global by induction on $|C|$ using the intersection property ([[undirected-minimal-imap]], [[conditional-independence]]); global ⇒ factorization is [[hammersley-clifford]]. Directed local ⇒ factorization: chain rule in topological order, drop non-parent predecessors.

## Variants and scaling up

- Counterexample to undirected pairwise ⇒ global without positivity: $x=y=z$ a single uniform bit, graph with no edges. Every pairwise CI holds (given the third variable the other two are constants), but the empty set separates $x$ and $y$ and $x \not\perp\!\!\!\perp y$.
- The local Markov property is the "Markov blanket" statement for MRFs; for DAGs the blanket is parents, children, children's other parents.

## Recognition

- A question asking which properties imply which, or "is positivity needed here?".
- Proving a graph is an I-map by checking only pairwise CIs → need $p>0$.

## Applications

- Summary table of the four properties for both graph types (sources/6.7810/lec04-model-relationships-expfam.pdf#p1).
- Pairwise ⇒ global induction (sources/6.7810/lec04-model-relationships-expfam.pdf#p7).
- Positivity discussion and HC (sources/6.7810/lec04-model-relationships-expfam.pdf#p2).
- rec02 recap: graphs also imply weaker local and pairwise Markov properties; uniqueness of the undirected minimal I-map under positivity is a consequence of pairwise ⇔ global (sources/6.7810/rec02.pdf#p1).

## Facets

- statement
- derivation
- recognition
- applications
- directed-local-markov
- undirected-local-markov
- pairwise-markov
- implication-chain
- positivity-for-converse
- markov-blanket

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
