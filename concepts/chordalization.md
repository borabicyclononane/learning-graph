---
id: chordalization
title: Chordal graphs and chordalization
areas: [6.7810]
prereqs: [directed-minimal-imap]
confusable: [moralization]
shares_idea: [elimination-graph-chordality, junction-tree-construction]
sources: [sources/6.7810/lec04-model-relationships-expfam.pdf#p10, sources/6.7810/lec03-directed.pdf#p7, sources/6.7810/rec07.pdf#p11, sources/6.7810/lec12-elimination.pdf#p9]
---

## Statement

A **chord** of a cycle is an edge joining two non-consecutive nodes of the cycle. A graph is **chordal** if every cycle of length $\ge4$ has a chord.

Converting an MRF to a DAG (via [[directed-minimal-imap]] on the MRF's CIs) keeps every undirected edge and adds edges until the graph is chordal.

- **Claim 4.1:** an undirected graph has a directed P-map iff it is chordal.
- Chordal graphs are the largest class with both directed and undirected P-maps; this is the class where exact inference is efficient (later).

## Why it works

**4-cycle has no DAG P-map** (lec03 §3.2): a DAG must contain the 4 edges; some node comes last in topological order, say $z$, with parents $x,y$. Then $x\to z\leftarrow y$ is a collider that is unblocked when $z$ is observed, so $x\perp\!\!\!\perp y\mid\{w,z\}$ fails. Adding a chord ($x-y$ or $w-z$) is exactly what Example 4.4 produced.

Orienting the edges and placing the chords is done by running elimination ([[elimination-graph-chordality]]): the reconstituted graph of any elimination ordering is chordal (lec12 P2). Undirected → directed (rec07 §5.2): choose a topological sort, run elimination in the **reverse** order of the sort to chordalize, then orient every edge along the sort (sources/6.7810/rec07.pdf#p11). Chordal graphs are also exactly the graphs with a junction tree ([[junction-tree-construction]]).

## Variants and scaling up

- **Venn diagram:** Markov chains ⊂ trees ⊂ chordal = (perfect directed ∩ perfect undirected); mutually independent variables are the trivial case.
- **Trees:** pick a root, orient edges away from it → directed P-map (no node has two parents, so moralization adds nothing either).
- Markov chains and HMMs: same structure directed and undirected. Don't confuse with state-transition or trellis diagrams.
- **2-D Ising grid:** chordalization adds many edges (not just triangulating squares) — gives up structure, motivating approximate inference.

## Recognition

- "Does this MRF have a DAG P-map?" → look for a chordless cycle of length ≥4.
- "Which direction adds edges?" Moralization (DAG→MRF) marries parents; chordalization (MRF→DAG) adds chords.
- Grids, cycles → not chordal; trees, chains → chordal.

## Applications

- 4-cycle example (sources/6.7810/lec03-directed.pdf#p8, sources/6.7810/lec04-model-relationships-expfam.pdf#p6).
- Ising chordalization figure (sources/6.7810/lec04-model-relationships-expfam.pdf#p11).
- Venn diagram of distribution classes (sources/6.7810/lec04-model-relationships-expfam.pdf#p15).
- Rooting a tree (sources/6.7810/lec04-model-relationships-expfam.pdf#p12).
- rec02 recap: converting an undirected model to a directed one is equivalent to chordalizing (greedy minimal directed I-map on the undirected model's CIs) (sources/6.7810/rec02.pdf#p1).

## Facets

- statement
- derivation
- recognition
- applications
- chord-definition
- four-cycle-no-dag
- chordal-iff-directed-pmap
- venn-diagram
- tree-rooting
- ising-chordalization-cost

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
