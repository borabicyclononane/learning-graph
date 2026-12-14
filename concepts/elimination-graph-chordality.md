---
id: elimination-graph-chordality
title: "Elimination on the graph: fill-in, chordality, treewidth"
areas: [6.7810]
prereqs: [variable-elimination, chordalization]
confusable: [moralization]
shares_idea: [chordalization, junction-tree-construction, leaf-peeling-induction]
sources: [sources/6.7810/lec12-elimination.pdf#p7, sources/6.7810/lec12-elimination.pdf#p8, sources/6.7810/lec12-elimination.pdf#p9, sources/6.7810/lec13-sum-product.pdf#p2, sources/6.7810/lec14-junction-tree.pdf#p5, sources/6.7810/rec07.pdf#p11, sources/6.7810/rec08.pdf#p7, sources/6.7810/quiz1-2025-practice-sols.pdf#p3, sources/6.7810/quiz1-2025-practice-sols.pdf#p7]
---

## Statement

The move: **simulate elimination on the graph alone.** Eliminating node $i$ deletes it and makes its current neighbours $S_i$ a clique (**fill edges**), because the message $m_i(x_{S_i})$ couples them. Doing this along an ordering $I$ tells you (a) the cost of elimination with that ordering and (b) a chordal supergraph of $G$ — without touching any numbers.

The original graph plus all fill edges is the **reconstituted graph** for $I$. It satisfies:
- **P1:** its largest clique has size $\max_i|S_i|+1$;
- **P2:** it is **chordal**.

An ordering is a **perfect elimination order** (PEO) if each node's remaining neighbours already form a clique when it is eliminated (zero fill).
$$\boxed{G\text{ chordal}\iff G\text{ has a PEO},\qquad \text{treewidth}(G)=\min_I\max_i|S_i|}$$
so the best elimination cost is $|\mathcal X|^{\text{treewidth}+1}$ per step.

Read it as: an ordering is a recipe for triangulating the graph; the cost of elimination is the biggest clique your triangulation creates; chordal graphs are exactly the graphs you can eliminate with no fill.

## Why it works

**P1.** When $i$ is eliminated, $\{i\}\cup S_i$ is a clique of the reconstituted graph ($S_i$ was made a clique and $i$ is adjacent to all of it). Conversely, for any clique $K$ of the reconstituted graph let $i$ be its first-eliminated node; the rest of $K$ is still present and adjacent to $i$, so $K\subseteq\{i\}\cup S_i$. Hence max clique $=\max_i|S_i|+1$.

**P2 (PEO ⇒ chordal).** By construction $I$ is a PEO of its own reconstituted graph. Suppose a chordless cycle $(c_1,\dots,c_\ell,c_1)$, $\ell\ge4$, existed. Let $v$ be the first cycle vertex eliminated; its two cycle neighbours are still present, so by the PEO property they are adjacent: a chord (they are non-consecutive since $\ell\ge4$). Contradiction.

**Chordal ⇒ PEO.** A chordal graph has a simplicial vertex (all neighbours adjacent; Lemma 14.2); eliminate it (no fill), the rest is still chordal, repeat. This is [[leaf-peeling-induction]] on simplicial vertices.

**Running example** (Fig. 12.1, edges $12,13,25,34,35,45$):
- $I=(5,4,3,2,1)$: eliminating 5 makes $\{2,3,4\}$ a clique, adding $(2,3),(2,4)$; later steps add nothing. Max clique $\{2,3,4,5\}$, size $4=\max|S_i|+1$: $O(|\mathcal X|^4)$.
- $I=(4,5,3,2,1)$: eliminate 4 (neighbours $\{3,5\}$, adjacent), 5 (neighbours $\{2,3\}$: add $(2,3)$), 3 (neighbours $\{1,2\}$, adjacent). $\max|S_i|=2$: $O(|\mathcal X|^3)$. Treewidth here is 2 (the graph has a 4-cycle $1\!-\!2\!-\!5\!-\!3$, so it is not a tree).

## Variants and scaling up

- **Chordalize = run elimination**, keep the reconstituted graph; the result depends on the ordering (lec12 p9). This is step 1 of the [[junction-tree-algorithm]].
- **Undirected → directed** (rec07 §5.2): choose a topological sort, run elimination in the *reverse* order to chordalize, orient edges along the sort. This is [[chordalization]] done algorithmically.
- **Trees:** leaves first adds no edges (treewidth 1). Bad orders still hurt: in Fig. 13.1 eliminating 2 first gives a table of size $|\mathcal X|^3$; eliminating the centre of a star first makes the other $N-1$ nodes a clique, $|\mathcal X|^{N-1}$.
- **Choosing orders:** finding the optimum is hard; heuristic min-degree first; approximation within $O(\log k)$ (Amir) and $O(\sqrt{\log k})$ (Feige–Hajiaghayi–Lee) for treewidth $k$.
- Junction tree cost is also exponential in treewidth (lec14 p5).
- 2-D grids and long cycles force fill; trees and chains need none.

Note (errata): lec12 p9 defines treewidth as $\min_I\max_i|S_i|$ (max clique of the best reconstituted graph **minus one**); lec14 p5 calls it "the largest maximal clique size for an optimal elimination ordering" (off by one). Exponents in answers: $|\mathcal X|^{\text{max clique}}=|\mathcal X|^{\text{treewidth}+1}$.

## Recognition

- "Which ordering is better / what is the complexity of this ordering?" → simulate fill-in, track $\max|S_i|$ (or read off the largest clique of the reconstituted graph).
- "Show this graph is chordal" → exhibit an ordering that adds no edges.
- "Chordalize / triangulate" (first step of junction tree) → run elimination on the graph.
- "Complexity in $M$ on a grid" → triangulate, size of the largest clique.

## Applications

- Fill-in sequence and reconstituted graph for $(5,4,3,2,1)$, Figs. 12.2–12.3; P1, P2 (sources/6.7810/lec12-elimination.pdf#p7, sources/6.7810/lec12-elimination.pdf#p8).
- PEO ⇔ chordal and treewidth definition (sources/6.7810/lec12-elimination.pdf#p9).
- Bad orderings on a tree $(2,4,5,3,1)$ and a star, Figs. 13.2–13.3 (sources/6.7810/lec13-sum-product.pdf#p2).
- Undirected-to-directed conversion by reverse elimination (sources/6.7810/rec07.pdf#p11).
- Practice quiz P1(d): the order-$p$ chain's minimal I-map (edge iff $|i-j|\le p$) is chordal because ordering $1,\dots,N$ adds no edges (when $i$ is eliminated its remaining neighbours are $\{i+1,\dots,i+p\}$, pairwise within distance $p$, hence already a clique); cycles in it can still be long, e.g. $(3,5,7,9,10,8,6,4)$ for $p=2$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p3).
- Practice quiz P2(a)(iii): triangulating the $3\times3$ grid gives max clique 4 → $M^4$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p7).
- Rec 8 Ex. 3.1(a): chordalize a 10-node graph by elimination, maximal cliques $\{1,3,6\},\{1,2,6\},\{2,4,6\},\{4,5,6,7\},\{6,7,8\},\{6,7,9\},\{7,9,10\}$ (sources/6.7810/rec08.pdf#p7, sources/6.7810/rec08.pdf#p8).

## Facets

- statement
- derivation
- recognition
- applications
- fill-edges-neighbours-become-clique
- reconstituted-graph
- p1-max-clique-size
- p2-chordal
- perfect-elimination-order
- peo-implies-chordal-proof
- chordal-implies-peo
- treewidth-definition
- treewidth-off-by-one
- ordering-comparison-54321-vs-45321
- star-centre-first
- reverse-elimination-to-orient
- chain-order-p-chordal

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
