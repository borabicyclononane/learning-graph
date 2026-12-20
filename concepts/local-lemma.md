---
id: local-lemma
title: Lovasz Local Lemma: beating the union bound with bounded dependence
areas: [6.7720]
prereqs: [union-bound-epsilon-net, conditional-independence]
confusable: [union-bound-epsilon-net]
shares_idea: [real-stable-polynomials-negative-dependence, spatial-mixing-tree-recursion, probabilistic-method-random-construction]
sources: [sources/6.7720/lec04.pdf#p2, sources/6.7720/lec04.pdf#p3, sources/6.7720/lec04.pdf#p4, sources/6.7720/lec16.pdf#p2]
---

Target level 2. Builds on: [[union-bound-epsilon-net]] (what it beats) and [[conditional-independence]] (dependency graph = mutual independence from non-neighbours).

## Statement

The move: to show that with positive probability **none** of many bad events $A_1,\dots,A_m$ occurs, when each event depends on few others, replace the union bound (needs $\sum\Pr[A_i]<1$) by a degree condition.

Dependency graph (Def 2): $A_v$ is mutually independent of $\{A_u:u\notin N[v]\}$.

$$\boxed{\max\deg\le d,\ \ \Pr[A_i]\le\frac1{e(d+1)}\ \forall i\ \Longrightarrow\ \Pr\Big[\bigcap_i\overline{A_i}\Big]>0}\qquad(\text{symmetric LLL, Thm 2.2; in fact }\ge(1-\tfrac1{d+1})^m)$$

Read it as: if each bad event is rarer than $1/(e\cdot\text{number of events it can interact with})$, the whole system can still avoid all of them, however large $m$ is.

## Why it works

Write $\Pr[\bigcap\overline{A_i}]=\prod_i(1-\Pr[A_i\mid\bigcap_{j<i}\overline{A_j}])$ and show every factor is $\ge\frac d{d+1}$-ish, i.e. **conditioning on other events not occurring does not inflate $\Pr[A_i]$**: Lemma 2.3, $\Pr[A_i\mid\bigcap_{j\in J}\overline{A_j}]\le\frac1{d+1}$ for every $J\not\ni i$, by induction on $|J|$. Split $J=J_{dep}\cup J_{indep}$ (neighbours or not). Numerator: $\Pr[A_i\cap\bigcap_{J_{dep}}\overline{A_j}\mid\bigcap_{J_{indep}}\overline{A_j}]\le\Pr[A_i\mid\bigcap_{J_{indep}}]=\Pr[A_i]\le\frac1{e(d+1)}$ by independence. Denominator: peel $J_{dep}=\{j_1..j_t\}$, $t\le d$, with the induction hypothesis: $\ge(1-\frac1{d+1})^t\ge(1-\frac1{d+1})^d\ge\frac1e$. Ratio $\le\frac1{d+1}$.

## Variants and scaling up

- Asymmetric/weighted versions and the $1/(4d)$ version for $d\le2$ exist (Alon-Spencer; footnote lec04 p4). Sharper conditions connect to zeros of the independence polynomial of the dependency graph (Scott-Sokal), the same object as the hardcore partition function in [[spatial-mixing-tree-recursion]].
- Algorithmic LLL: Moser-Tardos resampling finds the assignment in polynomial time whp (cited, not proved).

## Recognition

- Random assignment/colouring where each constraint fails w.p. $p$ and shares variables with $\le d$ others, and $p\,d\gtrsim1/e$, but $mp\gg1$ (union bound hopeless).
- Dependencies come from shared variables (events are functions of disjoint variable sets when non-neighbours).

## Applications

- **k-SAT**: if every variable occurs in $\le 2^k/(4k)$ clauses of a $k$-uniform formula, then each clause meets $\le d=2^k/4$ others and $\Pr[A_i]=2^{-k}\le1/(e(d+1))$, so the formula is satisfiable (Thm 2.1). Worked check at $k=4$: $d=4$, $e\cdot5\approx13.6\le16$ (footnote: $d\le2$ needs the $1/(4d)$ version): sources/6.7720/lec04.pdf#p2, sources/6.7720/lec04.pdf#p3.
- Contrast: a uniformly random assignment satisfies $\ge\frac78m$ clauses of any 3-uniform formula by linearity of expectation (no dependence structure needed): sources/6.7720/lec04.pdf#p2.

## Facets

- statement
- derivation
- recognition
- applications
- dependency-graph-definition
- conditional-probability-bound-lemma
- peeling-denominator-e-factor
- lower-bound-quantitative
- algorithmic-lll
- independence-polynomial-connection

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
