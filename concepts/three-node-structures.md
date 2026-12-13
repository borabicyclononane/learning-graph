---
id: three-node-structures
title: "Three-node structures: chain, fork, V-structure"
areas: [6.7810]
prereqs: [dag-factorization]
confusable: []
shares_idea: []
sources: [sources/6.7810/lec03-directed.pdf#p3]
---

## Statement

On three nodes with two edges:

- **Chain** $x\to y\to z$: $p = p_x\,p_{y|x}\,p_{z|y}$. Gives $x\perp\!\!\!\perp z\mid y$ (Markov chain $x\leftrightarrow y\leftrightarrow z$); $x,z$ generally dependent.
- **Fork / common cause** $x\leftarrow y\to z$: $p = p_y\,p_{x|y}\,p_{z|y}$. Also gives $x\perp\!\!\!\perp z\mid y$ — **the same family as the chain**.
- **V-structure / common effect** $x\to y\leftarrow z$: $p = p_x\,p_z\,p_{y|x,z}$. Gives $x\perp\!\!\!\perp z$ but **not** $x\perp\!\!\!\perp z\mid y$.

Fully connected (3 edges): no CIs. Removing an edge (e.g. age → speed, oil price isolated) adds CIs. A directed 3-cycle is not a valid model.

## Why it works

Match each factorization with the chain rule $p_x p_{y|x} p_{z|x,y}$: in the chain, $p_{z|y} = p_{z|x,y}$, i.e. $x\perp\!\!\!\perp z\mid y$. For the V-structure, sum out $y$: $p_{x,z}=p_xp_z$. Conditioning on $y$ couples $x$ and $z$ through $p_{y|x,z}$.

**XOR example:** $x,z$ independent fair bits, $y = x\oplus z$. Then $x\perp\!\!\!\perp z$, but given $y$, $z = x\oplus y$ is determined by $x$.

## Variants and scaling up

- **Explaining away / Berkson's paradox:** observing an effect couples its causes; then observing one cause makes the other less likely (car won't start; gas vs spark plugs).
- Chain ≡ fork ⇒ causal direction is not identifiable from the CI structure alone (Markov equivalence) — see [[do-operator-intervention]].
- These three are the local rules of [[d-separation]]; a V-structure also unblocks when a **descendant** of the collider is observed.
- No undirected graph expresses a V-structure ([[moralization]]).

## Recognition

- Two causes of one observed effect → expect induced dependence (explaining away).
- "Edge direction does not matter" claims: true for chain vs fork, false once a collider appears.
- Selection on an outcome (only sampling people who won a prize) → Berkson bias.

## Applications

- Cambridge → economist → Nobel (chain), rain → umbrella/puddles (fork), gas/spark plugs → car starts (V) (sources/6.7810/lec03-directed.pdf#p3).
- XOR as the canonical V-structure counterexample, reused in the d-separation completeness proof (sources/6.7810/lec03-directed.pdf#p14).
- Example 4.2 P-map for $p_{z|x,y}p_xp_y$ (sources/6.7810/lec04-model-relationships-expfam.pdf#p3).

## Facets

- statement
- derivation
- recognition
- applications
- chain
- fork-common-cause
- v-structure
- explaining-away
- xor-example
- chain-fork-equivalence

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
