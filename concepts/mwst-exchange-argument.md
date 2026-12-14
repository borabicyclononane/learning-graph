---
id: mwst-exchange-argument
title: Maximum-weight spanning trees and the exchange argument
areas: [6.7810, probability]
prereqs: []
confusable: []
shares_idea: [chow-liu, junction-tree-construction]
sources: [sources/6.7810/lec14-junction-tree.pdf#p4, sources/6.7810/lec14-junction-tree.pdf#p9, sources/6.7810/lec09-structure-learning.pdf#p6, sources/6.7810/rec07.pdf#p8, sources/6.7810/rec08.pdf#p7, sources/6.7810/rec08.pdf#p9, sources/6.7810/quiz1-2025-practice-sols.pdf#p4]
---

## Statement

The move: when the objective is **a sum of edge weights over spanning trees**, recognize it as a maximum-weight spanning tree (MWST) problem and solve it greedily. Greedy is optimal by the **exchange argument**: any optimal tree that disagrees with greedy can be swapped, one edge at a time, toward greedy without losing weight.

**Kruskal:** sort edges by weight, largest first; add each edge unless its endpoints are already connected in the current forest (i.e. it would close a cycle); stop at $N-1$ edges. **Prim:** grow one tree from any node, always adding the heaviest edge leaving it.
$$\boxed{\max_{T\text{ spanning tree}}\ \sum_{e\in T}w_e\ \text{ is attained by Kruskal / Prim}}$$

Read it as: the heaviest edge that doesn't close a cycle is always safe to take.

## Why it works

**Exchange argument** (lec14 only says "Kruskal's algorithm is an instance of a greedy algorithm that is optimal"; this is the standard proof). Let $T$ be the greedy tree and, among optimal trees, let $T^*$ share the most edges with $T$. If $T^*\neq T$, let $e$ be the first edge (in greedy order) of $T\setminus T^*$.
1. $T^*+e$ contains a cycle through $e$. Deleting $e$ from $T$ splits the nodes into two sides; the cycle crosses that cut at $e$ and at some other edge $f\in T^*$, and $f\notin T$ (the only $T$-edge across the cut is $e$).
2. $f$ was processed after $e$: otherwise greedy rejected $f$ because its endpoints were already joined by earlier greedy edges, which are all in $T^*$ (they precede $e$); together with $f$ they form a cycle in $T^*$, impossible. So $w_f\le w_e$.
3. $T^*+e-f$ is a spanning tree with weight $\ge w(T^*)$, hence optimal, and shares one more edge with $T$. Contradiction. So $T$ is optimal.

The same swap shows the **cut property**: the heaviest edge across any cut belongs to some MWST; and the **cycle property**: the lightest edge on any cycle can be dropped.

## Variants and scaling up

- Minimum spanning tree: same with ascending order (or negate weights).
- Ties: many MWSTs, all with the same weight; greedy picks one depending on tie order ("the order in which the greedy algorithm operated is not very interesting", rec08).
- Only the **ordering** of weights matters: any strictly increasing transform of the weights gives the same tree (used in Chow–Liu with $|\hat\rho|$ instead of $\hat I$).
- Cost $O(|E|\log|E|)$ with union-find.
- When the bound on the tree weight is known (JT: $\sum_C|C|-|V|$), you can certify optimality without running greedy.

## Recognition

- "Best tree" under an additive edge score: Chow–Liu (empirical mutual information), junction trees (separator sizes).
- A tree likelihood or score that decomposes as $\sum_{(i,j)\in E}w_{ij}$ plus a structure-independent constant.
- "Is greedy optimal here?" → look for the exchange.

## Applications

- **Junction tree construction**: by Thm 14.2 the JTs of a chordal graph are exactly the MWSTs of the clique graph weighted by $|U\cap W|$; build with Kruskal (sources/6.7810/lec14-junction-tree.pdf#p4, sources/6.7810/lec14-junction-tree.pdf#p9); see [[junction-tree-construction]].
- **Chow–Liu**: tree log-likelihood $=\sum_{(i,j)\in E}\hat I(x_i;x_j)-\sum_i\hat H(x_i)$, so the ML tree is the MWST on $\hat I$ (sources/6.7810/lec09-structure-learning.pdf#p6, sources/6.7810/rec07.pdf#p8); see [[chow-liu]].
- Rec 8 Ex. 3.1(c): greedy MWST on the 10-node clique graph, many ties (sources/6.7810/rec08.pdf#p7, sources/6.7810/rec08.pdf#p9).
- Practice quiz P1(e): MWST of the order-2 chain clique graph (weights $2,2,1$) is the line $123-234-345$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p4).

Note (errata): lec14 p4 Kruskal step 3 says add the next edge "if it doesn't connect two nodes already in the tree"; read literally (both endpoints already touched by the forest) this wrongly rejects edges joining two different components. The correct rule is: skip the edge only if its endpoints are already **connected** (it would close a cycle). Note (errata): practice sols P1(e) says "minimal spanning tree" and prints weights $3,3,2$; it should be the maximum-weight spanning tree with weights $2,2,1$.

## Facets

- statement
- derivation
- recognition
- applications
- kruskal
- prim
- exchange-argument
- cut-property
- only-weight-order-matters
- ties
- kruskal-cycle-rule

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
