---
id: undirected-graph-separation
title: Undirected graph separation (MRF Markov property)
areas: [6.7810]
prereqs: [conditional-independence]
confusable: [d-separation]
shares_idea: []
sources: [sources/6.7810/lec02-undirected.pdf#p1]
---

## Statement

An undirected graphical model (Markov random field) $G = (V, E)$ represents the family of distributions satisfying: $x_A \perp\!\!\!\perp x_B \mid x_C$ whenever every path from a node in $A$ to a node in $B$ passes through a node in $C$ ($C$ **separates** $A$ and $B$).

Test: delete the nodes of $C$ and their edges; if $A$ and $B$ lie in different connected components, $x_A \perp\!\!\!\perp x_B \mid x_C$.

## Why it works

It is a definition of the family. The content is that the same family is described by clique factorization (for $p>0$) — [[hammersley-clifford]]. A graph lists every distribution satisfying all the expressed CIs; members may satisfy more.

Special case: no edge $(i,j)$ gives $x_i \perp\!\!\!\perp x_j \mid x_{V\setminus\{i,j\}}$, so $p$ splits into factors with $x_i$ and $x_j$ in different factors — the motivation for cliques.

## Variants and scaling up

- Pairwise and local Markov properties are weaker versions ([[markov-properties-equivalence]]).
- **Monotonicity:** if $C$ separates $A, B$, so does any $C' \supseteq C$. Adding observations never destroys an undirected CI. This is why no MRF captures a V-structure (see [[moralization]]).
- Fully connected graph: no CIs, so universal.

## Recognition

- Undirected edges, question "is $x_A \perp\!\!\!\perp x_B \mid x_C$?": delete $C$, check connectivity. No arrow rules.
- Confusion trap: applying d-separation rules (head-to-head) to an undirected graph, or plain separation to a DAG.

## Applications

- Image models: each pixel independent of the rest given its 4 neighbours (sources/6.7810/lec03-directed.pdf#p9).
- Fig. 1 example of separation test (sources/6.7810/lec02-undirected.pdf#p2).
- Undirected minimal I-map construction uses separation-based CIs ([[undirected-minimal-imap]]).
- rec01 Ex 3.1: conditioning an MRF on $x_3=a$ = delete node 3 and its incident edges; the remaining graph (here edge $x_1$–$x_2$ and isolated $x_4$) represents the conditional (sources/6.7810/rec01.pdf#p4, sources/6.7810/rec01.pdf#p5).

## Facets

- statement
- derivation
- recognition
- applications
- delete-and-check-components
- monotonicity-in-conditioning-set
- universality

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
