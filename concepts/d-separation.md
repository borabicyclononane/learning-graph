---
id: d-separation
title: d-separation
areas: [6.7810]
prereqs: [three-node-structures, dag-factorization]
confusable: [undirected-graph-separation]
shares_idea: [moralization]
sources: [sources/6.7810/lec03-directed.pdf#p9, sources/6.7810/lec03-directed.pdf#p10, sources/6.7810/lec03-directed.pdf#p15]
---

## Statement

A path is a sequence of nodes joined by edges of either direction. A node $p_\ell$ on a path is **head-to-head** if $p_{\ell-1}\to p_\ell\leftarrow p_{\ell+1}$. For disjoint $A,B,C$, a path from $a\in A$ to $b\in B$ is **blocked** by $C$ if some node $c$ on it satisfies:

- **(C1)** $c\in C$ and the arrows at $c$ are not head-to-head; or
- **(C2)** the arrows at $c$ meet head-to-head and neither $c$ nor any descendant of $c$ is in $C$.

$A$ and $B$ are **d-separated** by $C$ if every path between them is blocked.

**Theorem 3.1.** $x_A\perp\!\!\!\perp x_B\mid x_C$ holds for **all** distributions represented by $G$ iff $A,B$ are d-separated by $C$.

**§3.4:** factorization over the DAG ⇔ satisfying every d-separation CI.

## Why it works

**Soundness (d-sep ⇒ CI)**, induction on $N$: remove a sink $\omega$ (last in a topological order); the rest factorizes over $D' = D\setminus\omega$. Cases: $\omega\notin A\cup B\cup C$ (blocking persists in $D'$); $\omega\in A$ (with $P=\pi_\omega\setminus C$, show $x_{A'\cup P}\perp\!\!\!\perp x_B\mid x_C$ and $x_\omega\perp\!\!\!\perp x_B\mid x_{A'\cup C\cup P}$ by local Markov, then combine); $\omega\in C$ ($\omega$ is d-separated from one side given $C'$, else concatenating gives an unblocked path through head-to-head $\omega\in C$).

**Completeness (no d-sep ⇒ some distribution violates CI):** take an unblocked path, trivialise all other edges, copy colliders' observed descendants deterministically, collapse consecutive non-$C$ nodes by setting them equal; what remains is an alternating collider chain $a\to v_2\leftarrow v_3\to\cdots\leftarrow b$, handled by chained XORs.

## Variants and scaling up

- **Bayes ball:** BFS-style algorithm checking reachability with these rules; linear time.
- Undirected analogue is plain separation ([[undirected-graph-separation]]); equivalently test separation in the moral graph of the ancestral set ([[moralization]]).
- Local Markov ($x_i\perp\!\!\!\perp x_{nd(i)\setminus\pi_i}\mid x_{\pi_i}$) is a special case ([[markov-properties-equivalence]]).
- Theorem is about **all** distributions in the family: a particular $p$ may have extra CIs (not a P-map).

## Recognition

- Any CI query on a DAG. Enumerate paths; for each interior node ask: chain/fork → blocked iff observed; collider → blocked iff neither it nor a descendant observed.
- Trap: forgetting descendants of colliders; treating an observed collider as blocking.
- "Does observing more always help independence?" — not in DAGs.

## Applications

- Fig. 4 blocking rules (sources/6.7810/lec03-directed.pdf#p11).
- Why no DAG represents the 4-cycle: the last node is a collider, $x\to z\leftarrow y$ is unblocked once $z$ is observed (sources/6.7810/lec03-directed.pdf#p8).
- Moralization sufficiency proof: bypass observed colliders with marriage edges (sources/6.7810/lec04-model-relationships-expfam.pdf#p10).
- rec01 Ex 4.1: can edges of the given undirected graph be oriented so that $x_1\not\perp\!\!\!\perp x_5\mid x_2,x_4$? No: for observed $x_4$ to be non-blocking it must be a v-node $x_2\to x_4\leftarrow x_5$, but then $x_2$ (observed) is not a v-node on the path and blocks (sources/6.7810/rec01.pdf#p5).

## Facets

- statement
- derivation
- recognition
- applications
- blocking-rules
- collider-descendants
- soundness-induction-on-sink
- completeness-xor-chain
- bayes-ball
- factorization-equivalence

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
