---
id: leaf-peeling-induction
title: Leaf / simplicial-vertex peeling induction
areas: [6.7810]
prereqs: [chordalization]
confusable: []
shares_idea: [sum-product-trees, junction-tree-construction, elimination-graph-chordality, tree-reparameterization, variable-elimination]
sources: [sources/6.7810/lec13-sum-product.pdf#p2, sources/6.7810/lec13-sum-product.pdf#p4, sources/6.7810/lec13-sum-product.pdf#p10, sources/6.7810/lec13-sum-product.pdf#p11, sources/6.7810/lec13-sum-product.pdf#p12, sources/6.7810/lec14-junction-tree.pdf#p7, sources/6.7810/lec14-junction-tree.pdf#p8, sources/6.7810/lec12-elimination.pdf#p9, sources/6.7810/quiz1-2025-sols.pdf#p5]
---

## Statement

The move: to prove something about a tree (or a chordal graph), **remove a leaf (or a simplicial vertex), apply induction to what is left, and put the vertex back.** It works because the removed vertex touches the rest of the graph through a single neighbour (leaf) or a single clique (simplicial vertex), so whatever structure you built on the smaller graph extends by a purely local patch.

The two facts that make a peelable vertex exist:
- **Trees:** every tree with $N\ge2$ nodes has a leaf, in fact $\ge2$ leaves; and has $N-1$ edges.
- **Chordal graphs (Lemma 14.2):** every chordal graph with $\ge2$ nodes has two **simplicial** vertices (all neighbours pairwise adjacent), nonadjacent if $G$ is not complete; and deleting a vertex keeps the graph chordal.

Template:
$$\boxed{P(G-v)\ \text{(induction)}\ +\ \text{local patch at } v \text{ through } N(v)\ \Longrightarrow\ P(G)}$$

Read it as: a leaf's whole influence passes through one edge; a simplicial vertex's through one clique. Peel it, solve the smaller problem, glue it back.

Variants of *what* you induct on: number of nodes (peel one vertex), depth of a subtree (peel the root's children's subtrees), diameter (peel **all** leaves at once).

## Why it works

**Leaves exist.** Walk from any node along new edges; with finitely many nodes you get stuck, and where you get stuck has one edge (lec13 p2). If all nodes had degree $\ge2$ there would be $\ge N$ edges, but a tree has $N-1$ (lec13 fn. 3). And $N-1$ edges itself is a leaf peel: remove a leaf, the rest has $N-2$ edges by induction (lec13 fn. 2).

**Simplicial vertices exist (Lemma 14.2).** Strong induction on $|V|$. If $G$ is complete, any vertex works. Otherwise decompose by Lemma 14.1: $V=A\cup S\cup B$, $S$ a clique separating $A$ from $B$. Apply induction to $A\cup S$: if it is complete, any vertex of $A$ is simplicial in $G$ (it has no neighbours in $B$); if not, it has two nonadjacent simplicial vertices, not both in the clique $S$, so one lies in $A$. Same for $B$: two nonadjacent simplicial vertices.

**Why the patch is local.** A leaf $v$ with neighbour $u$ appears only in factors $\phi_v,\psi_{uv}$, so summing it out produces a function of $x_u$ alone; and $v$ lies on no path between other nodes. A simplicial $\alpha$ lies in exactly one maximal clique $C=\{\alpha\}\cup N(\alpha)$, so it lives on one node of any clique tree.

## Variants and scaling up

- **Peel all leaves at once** (induction on diameter): stripping every leaf reduces the diameter by 2 (a longest path runs leaf to leaf; a path of length $d-1$ must start or end at a leaf, else it extends to length $d+1$).
- **Peel along a subtree** (induction on depth): the message out of a subtree is built from messages out of its strictly shallower child subtrees.
- **Elimination as peeling:** eliminating leaves / simplicial vertices first is a zero-fill (perfect) elimination order ([[elimination-graph-chordality]]).
- Same template proves chordal ⇒ PEO, chordal ⇒ junction tree, and the tree factorization in marginals.

## Recognition

- "Prove for every tree / every chordal graph ..." with a statement that is easy for 1–2 nodes.
- A claim about messages, marginals, normalization or a factorization on a tree: induct by summing out or removing a leaf.
- A claim that something "spreads" over a tree in a number of steps (diameter, depth): peel all leaves, compare time-shifted processes.
- Junction-tree or chordal-graph existence statements: peel a simplicial vertex.

## Applications

- Tree has $N-1$ edges and $\ge2$ leaves (sources/6.7810/lec13-sum-product.pdf#p2, sources/6.7810/lec13-sum-product.pdf#p4).
- **Subtree claim for sum-product** (induction on depth): $m^*_{s\to t}(x_t)=\sum_{x_{V_s}}\psi_{st}\prod_{i\in V_s}\phi_i\prod_{(i,j)\in E_s}\psi_{ij}$; base = leaf (empty product), step = child subtrees are disjoint so the product of their sums is the sum over their union; then the marginal splits over the subtrees around $s$ (sources/6.7810/lec13-sum-product.pdf#p11, sources/6.7810/lec13-sum-product.pdf#p12); see [[sum-product-trees]].
- **Parallel sum-product converges in $d$ = diameter iterations** (Thm 13.1): leaf messages are constant from $t=1$; absorb them into $\phi'_w=\phi_w\prod_{v\in N(w)\cap L}m_{v\to w}$; messages on the stripped tree $G'$ equal those on $G$ shifted by one step; $G'$ has diameter $\le d-2$; induction gives interior messages correct by $d-1$, one more step fixes messages into leaves (sources/6.7810/lec13-sum-product.pdf#p10, sources/6.7810/lec13-sum-product.pdf#p11).
- **Chordal ⇒ junction tree** (Thm 14.1): peel simplicial $\alpha$; $G-\alpha$ chordal has JT $T'$; $C=\{\alpha\}\cup N(\alpha)$; if $C\setminus\alpha$ is a node of $T'$ add $\alpha$ to it, else attach $C$ as a leaf to a clique $D\supseteq C\setminus\alpha$; running intersection survives since $\alpha$ is in one clique and the other $v\in C$ are in $D$ (sources/6.7810/lec14-junction-tree.pdf#p8); see [[junction-tree-construction]].
- **Lemma 14.2** itself (simplicial vertices via the clique separator of Lemma 14.1) (sources/6.7810/lec14-junction-tree.pdf#p7, sources/6.7810/lec14-junction-tree.pdf#p8).
- **Chordal ⇒ PEO**: keep eliminating simplicial vertices (complements lec12's PEO ⇒ chordal argument, sources/6.7810/lec12-elimination.pdf#p9).
- **Quiz 1 P2(e)**: tree factorization $p=\prod_ip(x_i)\prod_{(i,j)\in E}\frac{p(x_i,x_j)}{p(x_i)p(x_j)}$: peel leaf $N$ with neighbour $N-1$, $p(x_{1:N})=p(x_{1:N-1})p(x_N|x_{N-1})$ by the tree Markov property, write $p(x_N|x_{N-1})=p(x_N)\frac{p(x_{N-1},x_N)}{p(x_{N-1})p(x_N)}$, induct (sources/6.7810/quiz1-2025-sols.pdf#p5); see [[tree-reparameterization]].
- **Quiz 1 P2(f)**: $\tilde q$ normalizes with the given edge marginals: sum out a leaf, $\sum_{x_N}q(x_N)\frac{q(x_{N-1},x_N)}{q(x_{N-1})q(x_N)}=1$ by local consistency, leaving the same form on $N-1$ nodes (sources/6.7810/quiz1-2025-sols.pdf#p5).

Note (errata): lec13 §13.5 writes "$m'^{(l)}_{s\to t}=m^{(l+1)}_{s\to t}$ for $i\ge0$" (should be $l\ge0$), and states $G'$ has diameter "strictly less than $d-1$", i.e. $\le d-2$, which is what the induction uses.

## Facets

- statement
- derivation
- recognition
- applications
- tree-has-leaf-and-n-minus-1-edges
- simplicial-vertex-lemma
- deleting-vertex-keeps-chordal
- subtree-claim-depth-induction
- leaf-stripping-diameter-induction
- chordal-implies-junction-tree
- chordal-implies-peo
- tree-factorization-leaf-induction
- normalization-by-leaf-summing

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
