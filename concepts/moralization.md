---
id: moralization
title: Moralization
areas: [6.7810]
prereqs: [undirected-minimal-imap, d-separation]
confusable: [chordalization]
shares_idea: []
sources: [sources/6.7810/lec04-model-relationships-expfam.pdf#p8, sources/6.7810/lec03-directed.pdf#p8]
---

## Statement

The **moralization** of a DAG is the undirected graph with an edge for every directed edge plus an edge between every pair of parents $\pi_i$ of each node ("marry the parents").

- **Theorem 4.1:** the moral graph is a minimal undirected I-map for the family of the DAG.
- **Claim 4.2:** a DAG has an undirected P-map iff moralization adds no edges.

## Why it works

**Necessity of every edge:** the factor $p_{x_i|x_{\pi_i}}$ is a non-trivial function of $x_i$ and all parents. Conditioning on everything except $x_i,x_j$ ($j\in\pi_i$), or except two parents $j,k$ (they are d-connected given $i$, a collider in the conditioning set), leaves dependence, so the pairwise test of [[undirected-minimal-imap]] keeps those edges.

**Sufficiency (I-map):** if $a,b$ have an unblocked path given $C$ in the DAG, they have one in the moral graph: paths without observed colliders carry over; an observed head-to-head node $p_{\ell-1}\to p_\ell\leftarrow p_{\ell+1}$ is bypassed by the marriage edge $p_{\ell-1}-p_{\ell+1}$. (Unobserved colliders with observed descendants: route through the descendant chain.)

**Why V-structures have no undirected P-map:** undirected separation is monotone (adding observed nodes only adds CIs), but a V-structure has $x\perp\!\!\!\perp z$ and loses it when $y$ is observed.

## Variants and scaling up

- Equivalent d-separation test: separation in the moral graph of the ancestral set of $A\cup B\cup C$.
- Trees, chains, HMMs: no node has two parents, so moralization adds nothing — both P-maps.
- Moralization loses the marginal independence of co-parents.

## Recognition

- "Convert this Bayes net to an MRF" → marry co-parents, drop directions.
- "Does this DAG have an undirected P-map?" → does any node have two non-adjacent parents?
- Factor graphs / clique trees for DAG inference start from the moral graph.

## Applications

- Example 4.5 as the simplest moralization (V-structure → triangle) (sources/6.7810/lec04-model-relationships-expfam.pdf#p8).
- Proof of Theorem 4.1 (sources/6.7810/lec04-model-relationships-expfam.pdf#p10).
- V-structure monotonicity argument (sources/6.7810/lec03-directed.pdf#p8).
- rec02 recap: converting a directed model to an undirected one is equivalent to moralizing (sources/6.7810/rec02.pdf#p1).

## Facets

- statement
- derivation
- recognition
- applications
- marry-the-parents
- edges-necessary
- bypass-observed-colliders
- v-structure-no-undirected-pmap
- monotonicity-argument

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
