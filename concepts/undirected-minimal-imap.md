---
id: undirected-minimal-imap
title: Undirected minimal I-map construction
areas: [6.7810]
prereqs: [imap-pmap, markov-properties-equivalence]
confusable: [directed-minimal-imap]
shares_idea: [moralization, likelihood-as-mutual-information]
sources: [sources/6.7810/lec04-model-relationships-expfam.pdf#p6, sources/6.7810/lec10-structure-learning-contd.pdf#p1]
---

## Statement

For strictly positive $p$: start from the complete undirected graph; for each of the $N(N-1)/2$ edges $(i,j)$, remove it iff
$$x_i\perp\!\!\!\perp x_j\mid x_{V\setminus\{i,j\}}.$$
The result is a minimal I-map, and it is **unique** (the test does not depend on removal order).

## Why it works

**I-map:** $p$ satisfies the pairwise Markov property for the resulting $G$ by construction. Show pairwise ⇒ global by downward induction on $s=|C|$. Base $s=|V|-2$ is pairwise itself. Step: $C$ of size $s-1$ separates $A,B$; WLOG $|B|\ge2$, pick $i\in B$, $\tilde B = B\setminus i$. Supersets of $C$ still separate, so by induction $x_A\perp\!\!\!\perp x_{\tilde B}\mid x_{C\cup i}$ and $x_A\perp\!\!\!\perp x_i\mid x_{C\cup\tilde B}$. The intersection property (needs $p>0$) gives $x_A\perp\!\!\!\perp x_B\mid x_C$. (If $|A|=|B|=1$, use some $i\notin A\cup B\cup C$.)

**Minimal:** global ⇒ pairwise, and each kept edge fails the pairwise test, so removing it breaks the I-map.

## Variants and scaling up

- Applied to the CIs of a DAG instead of a distribution: gives the moral graph ([[moralization]]).
- Sometimes the result is a P-map; for a V-structure it is the complete triangle (not a P-map).
- Without positivity the procedure can fail to give an I-map (pairwise ⇏ global).
- From data: test each pair with a conditional G-test, $2K\,\hat I(x_i;x_j\mid x_{V\setminus\{i,j\}})$ against a $\chi^2$ quantile ([[likelihood-as-mutual-information]]). Each test conditions on all $N-2$ other variables, so it needs exponentially many samples; this motivates [[nodewise-logistic-regression-ising]] (sources/6.7810/lec10-structure-learning-contd.pdf#p1).

## Recognition

- "Find an undirected graph for $p$": test each pair conditioned on **everything else**.
- Unique vs order-dependent: undirected unique, directed not ([[directed-minimal-imap]]).

## Applications

- Example 4.5: $p_{z|x,y}p_xp_y$ → no edge removable (removing $x-y$ would assert $x\perp\!\!\!\perp y\mid z$, false by explaining away) → complete triangle (sources/6.7810/lec04-model-relationships-expfam.pdf#p8).
- Proof template for pairwise ⇒ global (sources/6.7810/lec04-model-relationships-expfam.pdf#p7).
- rec01 Ex 2.1: $x,y\sim U\{0,1,2\}$ independent, $z=\min(x,y)$. No pair is conditionally independent given the third ($x\not\perp\!\!\!\perp y\mid z$ by explaining away), so no edge can be removed: the minimal UGM is the triangle, which loses the marginal $x\perp\!\!\!\perp y$ (sources/6.7810/rec01.pdf#p2).
- rec02 recap: under strict positivity the undirected minimal I-map is unique (consequence of pairwise ⇔ global Markov) (sources/6.7810/rec02.pdf#p1).

## Facets

- statement
- derivation
- recognition
- applications
- pairwise-test-given-rest
- uniqueness
- pairwise-implies-global-induction
- intersection-step
- example-4-5-v-structure

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
