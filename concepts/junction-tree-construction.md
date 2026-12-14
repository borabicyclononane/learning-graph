---
id: junction-tree-construction
title: "Junction tree construction: clique graph, MWST, running intersection"
areas: [6.7810]
prereqs: [chordalization, elimination-graph-chordality, mwst-exchange-argument, undirected-graph-separation]
confusable: [chow-liu, junction-tree-algorithm]
shares_idea: [mwst-exchange-argument, chow-liu, leaf-peeling-induction, elimination-graph-chordality]
sources: [sources/6.7810/lec14-junction-tree.pdf#p1, sources/6.7810/lec14-junction-tree.pdf#p2, sources/6.7810/lec14-junction-tree.pdf#p4, sources/6.7810/lec14-junction-tree.pdf#p6, sources/6.7810/lec14-junction-tree.pdf#p7, sources/6.7810/lec14-junction-tree.pdf#p8, sources/6.7810/lec14-junction-tree.pdf#p9, sources/6.7810/rec08.pdf#p7, sources/6.7810/rec08.pdf#p8, sources/6.7810/quiz1-2025-practice-sols.pdf#p4]
---

## Statement

The move: to lay a (chordal) graph out as a tree, **make the maximal cliques the nodes, weight each pair by the size of their intersection, and take a maximum-weight spanning tree.** Check the result with the running intersection property, or with the weight identity $w(T)=\sum_C|C|-|V|$.

Definitions. **Clique graph:** nodes $\mathcal C=cl^*(G)$ (maximal cliques); **clique tree:** a clique graph that is a tree. **Junction tree property** (running intersection): for each $v\in V$, the cliques $C_v$ containing $v$ stay connected when all other clique nodes are deleted. **Junction tree** = clique tree with this property. **Separator** of an edge $e=(U,W)$: $S_e=U\cap W$.

**Theorem 14.1.** $G$ has a junction tree $\iff$ $G$ is chordal.

**Theorem 14.2.** For chordal $G$ with weighted clique graph $H$ (weight $|U\cap W|$ when positive), a clique tree is a junction tree iff it is a maximum-weight spanning tree of $H$. Precisely, every clique tree $T$ satisfies
$$\boxed{w(T)=\sum_{e\in F}|S_e|\;\le\;\sum_{C\in\mathcal C}|C|-|V|,\quad\text{with equality iff }T\text{ is a junction tree.}}$$

Read it as: each variable $v$ can sit in at most $|C_v|-1$ separators of any tree on the cliques; a junction tree is one where every variable hits that ceiling, i.e. lives on a connected patch. Only chordal graphs admit one.

## Why it works

**Why running intersection is the right condition** (Fig. 14.1, cliques $134,124,245$). In $134-245-124$, cliques $134$ and $124$ share $x_1$ but the clique between them lacks 1, so no edge potential can force the two copies of $x_1$ to agree. In $134-124-245$: $C_1=\{134,124\}$, $C_2=\{124,245\}$, $C_4$ = all, each connected.

**Theorem 14.2 (double counting).** Per-vertex inequality (14.5): edges $e$ with $v\in S_e$ have both endpoints in $C_v$ and form a subgraph of a tree, i.e. a forest on $|C_v|$ nodes, so $\sum_e\mathbb 1_{v\in S_e}\le|C_v|-1$. **Lemma 14.3:** equality for all $v$ iff JT ((⇐) a connected subtree on $C_v$ has $|C_v|-1$ edges, each with $v$ at both ends; (⇒) a forest with $|C_v|-1$ edges on $|C_v|$ nodes is connected). Sum over $v$ and swap sums:
$$w(T)=\sum_e\sum_v\mathbb 1_{v\in S_e}=\sum_v\sum_e\mathbb 1_{v\in S_e}\le\sum_v(|C_v|-1)=\sum_C|C|-|V|.$$
Since a JT exists (Thm 14.1), the maximum is exactly the bound and the maximizers are exactly the JTs. Finding a maximizer is an MWST problem, solved greedily ([[mwst-exchange-argument]]).

**Theorem 14.1 (chordal ⇒ JT)** by [[leaf-peeling-induction]] on simplicial vertices. Lemma 14.1 (decomposability): chordal, $\ge3$ nodes, not complete ⇒ $V=A\cup S\cup B$ with $S$ a clique separating $A,B$. Proof: nonadjacent $\alpha,\beta$; $S$ a minimal $\alpha$–$\beta$ separator; for $\gamma,\delta\in S$, minimality gives $\gamma$–$\delta$ paths through $A$ and through $B$; glue shortest ones into a cycle of length $\ge4$ whose only possible chord is $\gamma\delta$; chordality forces $\gamma\delta\in E$. Lemma 14.2 gives a simplicial $\alpha$; induct on $G-\alpha$ and attach $C=\{\alpha\}\cup N(\alpha)$ (enlarge the node $C\setminus\alpha$ if present, else hang $C$ off a clique $D\supseteq C\setminus\alpha$).

**Worked check** (Fig. 14.1): weights $134$–$124$: 2, $124$–$245$: 2, $134$–$245$: 1. Bound $9-5=4$. $134-124-245$ has weight 4 (JT); $134-245-124$ has weight 3 (not a JT).

## Variants and scaling up

- Non-chordal input: chordalize first by elimination ([[elimination-graph-chordality]]); maximal cliques of the reconstituted graph are the $\{i\}\cup S_i$ that are maximal.
- Ties are common (rec08 has many weight-2 edges); every MWST is a JT.
- The weighted clique graph is usually loopy; the JT is a spanning tree of it. "Some students confused weighted clique graphs and junction trees" (practice sols).
- Order-$p$ Markov chain: cliques $C_i=\{X_i,\dots,X_{i+p}\}$ (size $p+1$, not $p$), $N-p$ of them; weight $p+1-|i-j|$ for $|i-j|\le p$; consecutive cliques (weight $p$) form the MWST, a line, i.e. a first-order chain on stacked states.
- Chordal ⇒ decomposable (Lemma 14.1); converse direction (JT ⇒ chordal) is stated in lec14 without proof.
- Same MWST machinery as [[chow-liu]] but different weights (separator sizes vs empirical mutual information) and a different purpose (exact inference vs structure learning).

## Recognition

- "Build / draw the junction tree" → list maximal cliques (of the chordalized graph), weight by intersection sizes, Kruskal.
- "Is this clique tree a junction tree?" → check each variable's cliques are connected, or compare $w(T)$ with $\sum|C|-|V|$.
- "Does $G$ have a junction tree?" → is $G$ chordal?
- Proofs about chordal graphs: reach for a clique separator (Lemma 14.1) or a simplicial vertex (Lemma 14.2).

## Applications

- Fig. 14.1: valid and invalid clique trees (sources/6.7810/lec14-junction-tree.pdf#p2).
- Thm 14.1 and 14.2 statements, Kruskal (sources/6.7810/lec14-junction-tree.pdf#p4); proofs: Lemmas 14.1–14.2 and induction (sources/6.7810/lec14-junction-tree.pdf#p6, sources/6.7810/lec14-junction-tree.pdf#p7, sources/6.7810/lec14-junction-tree.pdf#p8), (14.5) + Lemma 14.3 + double counting (sources/6.7810/lec14-junction-tree.pdf#p9).
- Rec 8 Ex. 3.1(b)–(c): 10-node example; cliques $A=136,B=126,C=246,D=4567,E=678,F=679,G=7\,9\,10$; greedy MWST; running intersection checked; weight $22-10=12$ (sources/6.7810/rec08.pdf#p7, sources/6.7810/rec08.pdf#p8).
- Practice quiz P1(e): order-2 chain on 5 nodes, cliques $123,234,345$, separators $|23|=|34|=2$, $|3|=1$; JT $123-234-345$, weight $9-5=4$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p4).
- Practice quiz P1(f): order-$p$ chain JT is a line, weights $p+1-|i-j|$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p4).

Note (errata): practice sols P1(e) prints the clique-graph weights as $3,3,2$ and says "minimal spanning tree"; the separator sizes are $2,2,1$ (consistent with their own (f) formula $p+1-|i-j|$ with $p=2$) and the junction tree is a **maximum**-weight spanning tree.

## Facets

- statement
- derivation
- recognition
- applications
- clique-graph-vs-clique-tree
- jt-property-definition
- why-connectivity-needed
- separator-set
- per-vertex-inequality-14-5
- lemma-14-3-equality-iff-jt
- double-counting-bound
- mwst-iff-junction-tree
- decomposability-lemma
- simplicial-vertex-induction
- order-p-chain-line-jt
- weight-check-sum-c-minus-v

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
