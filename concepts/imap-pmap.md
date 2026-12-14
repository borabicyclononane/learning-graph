---
id: imap-pmap
title: I-maps, P-maps and minimal I-maps
areas: [6.7810]
prereqs: [d-separation, undirected-graph-separation]
confusable: []
shares_idea: []
sources: [sources/6.7810/lec04-model-relationships-expfam.pdf#p2]
---

## Statement

Let $I(G)$ be the CIs a graph asserts, $I(p)$ the CIs $p$ satisfies, $P(G)$ the family of $G$.

- **I-map:** $I(G)\subseteq I(p)$, equivalently $p\in P(G)$.
- **P-map:** $I(G) = I(p)$.
- **Minimal I-map:** an I-map such that removing any single edge makes it not an I-map.
- **Efficiency:** for $p\in P(G_1)\cap P(G_2)$, $G_1$ is more efficient if $P(G_1)\subsetneq P(G_2)$, i.e. $I(G_1)\supsetneq I(G_2)$.

## Why it works

The complete graph asserts nothing, so it is an I-map of everything — I-map alone says "representable", not "efficient". P-map says the graph captures all structure. A P-map of a given type need not exist; a minimal I-map is the local-optimum substitute (global optimum is hard). Minimal ≠ minimum: different minimal I-maps can have different edge counts.

## Variants and scaling up

- Construction: [[directed-minimal-imap]] (order-dependent), [[undirected-minimal-imap]] (unique for $p>0$).
- Converting between graph types = minimal I-map for every distribution the source is a P-map for: [[moralization]], [[chordalization]].
- Which distributions have directed/undirected/both P-maps: chordal graphs ([[chordalization]]).

## Recognition

- "Is $G$ an I-map / P-map for $p$?": list $I(G)$ by separation/d-separation; check each holds in $p$ (I-map) and that $p$ has no extra CIs (P-map).
- Trap: reversing the inclusion (I-map means the graph says less, not more).

## Applications

- Example 4.1: both $x\ y$ (no edge) and $x - y$ are I-maps for independent $x,y$ (sources/6.7810/lec04-model-relationships-expfam.pdf#p2).
- Example 4.2: V-structure is an I-map for $p_xp_yp_z$, a P-map for $p_{z|x,y}p_xp_y$, neither for $p_{z|x,y}p_{x|y}p_y$ (sources/6.7810/lec04-model-relationships-expfam.pdf#p3).
- Example 4.3: 4-cycle MRF is an I-map (and for some choice a P-map) of $f_1f_2f_3f_4$ (sources/6.7810/lec04-model-relationships-expfam.pdf#p3).
- rec01 Ex 2.1: $z=\min(x,y)$, $x,y$ i.i.d. uniform on $\{0,1,2\}$: the v-structure $x\to z\leftarrow y$ is a directed P-map; no undirected graph is a P-map (the triangle is the best I-map and misses $x\perp\!\!\!\perp y$) (sources/6.7810/rec01.pdf#p2).
- rec02 recap facts: a P-map is a minimal I-map; P-maps need not exist (undirected or directed); a distribution can have many minimal I-maps and many P-maps (sources/6.7810/rec02.pdf#p1).

## Facets

- statement
- derivation
- recognition
- applications
- imap-direction-of-inclusion
- complete-graph-always-imap
- pmap-may-not-exist
- minimal-vs-minimum

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
