---
id: do-operator-intervention
title: The do-operator and intervention
areas: [6.7810]
prereqs: [dag-factorization]
confusable: []
shares_idea: []
sources: [sources/6.7810/lec01-introduction.pdf#p11]
---

## Statement

$p(y \mid do(x = x))$ is the distribution of $y$ when $x$ is **set** to $x$ by intervention, not observed. It is not determined by the joint $p_{x,y}$; it needs the causal mechanism.

For the causal graph $x \to y$:
$$p(y \mid do(x=x)) = p(y \mid x = x), \qquad p(x \mid do(y = y)) = p(x).$$
Intervening on the cause is conditioning; intervening on the effect leaves the cause at its marginal.

## Why it works

Intervention replaces the mechanism of the intervened variable (its factor $p(x_i|x_{\pi_i})$) by a point mass and leaves every other factor of the [[dag-factorization]] unchanged. For $x \to y$: setting $x$ keeps $p(y|x)$, giving $p(y|x)$. Setting $y$ deletes $p(y|x)$, leaving $p(x)$ untouched, so $x$ keeps its marginal.

Observational data alone cannot distinguish $x \to y$, $y \to x$, or a hidden common cause: all can produce the same joint. (Compare chain vs fork in [[three-node-structures]] — same family, different causal story.)

## Variants and scaling up

- Truncated factorization on a general causal DAG: $p(x_{V\setminus i} \mid do(x_i)) = \prod_{j \ne i} p(x_j | x_{\pi_j})$ evaluated at the set value.
- do-calculus: rules for when interventional quantities are identifiable from observational data (later in course).
- Counterfactuals sit one level above interventions.

## Recognition

- "What happens if we force / set / give / knock out ..." → do, not conditioning.
- A question asking whether the joint distribution suffices to predict an intervention: no, need the mechanism.

## Applications

- Chocolate truffle → happiness example (sources/6.7810/lec01-introduction.pdf#p11).
- Policy evaluation, recommender systems, ads, gene knockouts (sources/6.7810/lec01-introduction.pdf#p12).
- Wright's path diagrams for heredity (sources/6.7810/lec01-introduction.pdf#p6).

## Facets

- statement
- derivation
- recognition
- applications
- do-on-cause-is-conditioning
- do-on-effect-is-marginal
- joint-does-not-determine-causation

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
