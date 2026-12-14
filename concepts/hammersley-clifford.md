---
id: hammersley-clifford
title: Hammersley-Clifford theorem
areas: [6.7810]
prereqs: [clique-factorization-mrf, undirected-graph-separation, conditional-independence]
confusable: []
shares_idea: []
sources: [sources/6.7810/lec02-undirected.pdf#p4]
---

## Statement

For $G = (V,E)$ and a **strictly positive** $p$ ($p_{x_V}(x_V) > 0$ for all $x_V$): $p$ satisfies all CIs implied by graph separation **iff** it factorizes as $\frac1Z\prod_{C\in cl(G)}\psi_C(x_C)$. The "if" direction (factorization ⇒ separation CIs) holds without positivity.

Read it as: for positive distributions the two families an undirected graph defines (CI family, factorization family) coincide; in general the factorization family is a subset.

## Why it works

**If.** Let $C$ separate $A$ and $B$. Let $A^+$ = nodes reachable from $A$ without passing through $C$, $B^+$ likewise; $V = A^+ \cup C \cup B^+$ is a partition. No clique can touch both $A^+$ and $B^+$ (that edge would be a path avoiding $C$). So $p \propto \xi_{A^+\cup C}\,\xi_{B^+\cup C}$; the factorization criterion gives $x_{A^+} \perp\!\!\!\perp x_{B^+} \mid x_C$, and taking sub-vectors gives $x_A \perp\!\!\!\perp x_B\mid x_C$.

**Only if (binary alphabet, Grimmett's proof).** Identify $x$ with $I(x) = \{i: x_i = 1\}$. Define for $S\subseteq V$
$$H(S) = \sum_{A\subseteq S}(-1)^{|S\setminus A|}\ln P(x_A = 1, x_{V\setminus A} = 0).$$
Möbius inversion ($\sum_{A\subseteq B\subseteq S}(-1)^{|B\setminus A|} = \mathbb{1}_{A=S}$, by the binomial theorem) gives $\ln p_x(x) = \sum_{S\subseteq I(x)} H(S)$. It remains to show $H(S)=0$ when $S$ is not a clique: pick $i,j\in S$ with $(i,j)\notin E$, group the sum into quadruples $B, B\cup i, B\cup j, B\cup\{i,j\}$, giving terms $\ln\frac{\tau_\emptyset\tau_{ij}}{\tau_i\tau_j}$. Pairwise Markov $x_i\perp\!\!\!\perp x_j\mid x_{V\setminus\{i,j\}}$ makes $\frac{\tau_{ij}}{\tau_j+\tau_{ij}} = \frac{\tau_i}{\tau_\emptyset+\tau_i}$, so the ratio is 1. Positivity is needed for the logs.

## Variants and scaling up

- General alphabets: same idea, Möbius inversion over a reference configuration.
- Note the proof only uses the **pairwise** Markov property, so for $p>0$: pairwise ⇒ factorization ⇒ global ([[markov-properties-equivalence]]).
- Fails without positivity: there are distributions satisfying all separation CIs that do not factorize.

## Recognition

- Need to go from a list of CIs (or a graph) to a product form, or justify "an MRF is an I-map for this product": HC.
- Hypothesis "strictly positive" next to an undirected graph.
- Showing a graph is an I-map of a clique-factored distribution only needs the easy direction (Example 4.3).

## Applications

- Justifies that the 4-cycle is an I-map of $f_1(x,w)f_2(w,y)f_3(y,z)f_4(z,x)$ (sources/6.7810/lec04-model-relationships-expfam.pdf#p3).
- Basis of the undirected minimal I-map procedure and of moralization (sources/6.7810/lec04-model-relationships-expfam.pdf#p6).
- Makes MRFs exponential families with clique statistics ([[exponential-family]]).
- rec01 Ex 2.2: uniform distribution on $x\in\{0,1,2\}^4$ with $x_i\ne x_{i+1}$. Chain potentials $\psi_{i,i+1}=k\,\mathbb 1_{x_i\ne x_{i+1}}$ give it, but $p$ is not positive, so HC's "only if" does not apply; the factorization is checked directly (sources/6.7810/rec01.pdf#p3).

## Facets

- statement
- derivation
- recognition
- applications
- if-direction-a-plus-partition
- only-if-mobius-inversion
- binomial-identity
- non-clique-h-vanishes
- positivity-needed

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
