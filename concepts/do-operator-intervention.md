---
id: do-operator-intervention
title: "The do-operator: graph surgery and truncated factorization"
areas: [6.7810]
prereqs: [dag-factorization]
confusable: [conditional-independence]
shares_idea: [adjustment-backdoor, instrumental-variables]
sources: [sources/6.7810/lec01-introduction.pdf#p11, sources/6.7810/lec05-causal-inference.pdf#p1, sources/6.7810/lec05-causal-inference.pdf#p2, sources/6.7810/lec05-causal-inference.pdf#p3, sources/6.7810/lec05-causal-inference.pdf#p4, sources/6.7810/lec05-causal-inference.pdf#p5, sources/6.7810/lec05-causal-inference.pdf#p6, sources/6.7810/lec05-causal-inference.pdf#p12]
---

## Statement

The move: to compute what happens when a variable is **set** (intervened on) rather than observed, take the causal DAG's factorization and do graph surgery. Delete the factor $p(x_i|x_{\pi_i})$ of every intervened node (graphically, cut all edges into it), clamp it to the set value, and keep every other mechanism unchanged. Then marginalize the truncated product to get whatever you need.

$p(y\mid do(x=x))$, also written $P^{do(X=x)}_Y$, is the distribution of $y$ when $x$ is set to $x$ by intervention. It is not determined by the joint $p_{x,y}$. It needs the causal mechanism, i.e. which DAG is causal. For the causal graph $x\to y$:
$$p(y\mid do(x=x))=p(y\mid x=x),\qquad p(x\mid do(y=y))=p(x).$$
Intervening on the cause is conditioning. Intervening on the effect leaves the cause at its marginal.

**Causal DAG (lec05 Def. 5.2).** Let $\mathcal P^*=\{P^{do(X_I=x_I)}_{X_V}: I\subseteq V\}$ be all interventional distributions ($I=\emptyset$ is the observational one). $G$ is the causal DAG if for every $I$ and $x'_I$:
1. **Factorization:** $P^{do(X_I=x'_I)}_{X_V}$ factorizes w.r.t. $G$.
2. **Intervention:** $\forall i\in I$, $P^{do(X_I=x'_I)}_{X_i}(x_i)=\mathbb 1_{x_i=x'_i}$.
3. **Invariance:** $\forall i\notin I$, $P^{do(X_I=x'_I)}_{X_i|X_{\pi_i}}(x_i|x_{\pi_i})=P_{X_i|X_{\pi_i}}(x_i|x_{\pi_i})$ whenever $x_{\pi_i}$ is consistent with $x'_I$.

Then every interventional distribution follows from the observational one and $G$ (**truncated factorization**, (7)):
$$\boxed{P^{do(X_I=x'_I)}_{X_V}(x_V)=\mathbb 1_{x_I=x'_I}\prod_{i\notin I}P_{X_i|X_{\pi_i}}(x_i|x_{\pi_i})}$$
This factorizes w.r.t. the **interventional graph** $G^{(I)}=(V,E\setminus\{(i,j):j\in I\})$ (graph surgery; "mutilated graph").

Read it as: an intervention replaces the mechanisms of the intervened nodes by point masses and leaves all other mechanisms alone (independence of cause and mechanism). So the answer is the observational factorization with those factors struck out.

## Why it works

Intervention replaces the mechanism of the intervened variable (its factor $p(x_i|x_{\pi_i})$) by a point mass, and leaves every other factor of the [[dag-factorization]] unchanged. For $x\to y$: setting $x$ keeps $p(y|x)$, so the answer is $p(y|x)$. Setting $y$ deletes $p(y|x)$ and leaves $p(x)$ untouched, so $x$ keeps its marginal.

Formally, chain the three axioms (lec05 (4)–(7)):
$$P^{do}_{X_V}(x_V)\overset{\text{Fact.}}{=}\prod_{i\in I}P^{do}_{X_i|X_{\pi_i}}\prod_{i\notin I}P^{do}_{X_i|X_{\pi_i}}\overset{\text{Inv.}}{=}\prod_{i\in I}P^{do}_{X_i|X_{\pi_i}}\prod_{i\notin I}P_{X_i|X_{\pi_i}}\overset{\text{Interv.}}{=}\prod_{i\in I}\mathbb 1_{x_i=x'_i}\prod_{i\notin I}P_{X_i|X_{\pi_i}}.$$
The last step uses that a deterministic marginal forces a deterministic conditional.

**Corollary 5.1** (mixed conditioning and intervening on parents). If $\pi_i=A\cup B$ with $A\cap B=\emptyset$, then
$$P^{do(X_B=x'_B)}_{X_i|X_A}(x_i|x_A)=P_{X_i|X_{\pi_i}}(x_i|x_A,x'_B).$$
Proof: total probability over $x_B$. The intervention axiom collapses the sum to $x_B=x'_B$, and invariance swaps in the observational conditional.

Observational data alone cannot distinguish $x\to y$, $y\to x$ or a hidden common cause: all can produce the same joint. (Compare chain vs fork in [[three-node-structures]]: same family, different causal story.)

## Variants and scaling up

- **Single intervention:** $p(x_{V\setminus i}\mid do(x_i))=\prod_{j\ne i}p(x_j|x_{\pi_j})$, evaluated at the set value.
- **Structural causal model view:** each node is $X_i=f_i(X_{\pi_i},\varepsilon_i)$ with independent noises, and intervening replaces $f_i$ by a constant. The generic $(U,A,Y)$ setup $U=\varepsilon_1$, $A=f(U,\varepsilon_2)$, $Y=g(A,U,\varepsilon_3)$ satisfies the axioms for $U\to A\to Y$, $U\to Y$ (lec05 exercise, p13).
- **Soft (non-deterministic) interventions** exist but are not used in this class.
- **Identifying $P^{do}$ from observational data:** truncated factorization plus "multiply and divide" gives adjustment formulas ([[adjustment-backdoor]]). With hidden confounders, use instruments ([[instrumental-variables]]). do-calculus generalises these.
- **Counterfactuals** sit one level above interventions.

## Recognition

- "What happens if we force / set / give / knock out ..." → do, not conditioning.
- A question asking whether the joint distribution suffices to predict an intervention: no, you need the mechanism (the causal DAG).
- Two DAGs that are both I-maps of the same joint but give different interventional answers ($S\to D$ vs $D\to S$): only the causal one is right.
- You need $P^{do}$ of a whole vector, or of one variable after setting several → write the truncated product, then marginalize.
- "Draw the graph after intervening on node 3" → delete the edges into node 3.

## Applications

- Chocolate truffle → happiness example (sources/6.7810/lec01-introduction.pdf#p11).
- Policy evaluation, recommender systems, ads, gene knockouts (sources/6.7810/lec01-introduction.pdf#p12).
- Wright's path diagrams for heredity (sources/6.7810/lec01-introduction.pdf#p6).
- **Sick/doctor SCM:** $S=N_S\sim\mathrm{Ber}(\tfrac12)$, $D=SD_1+(1-S)D_0$ with $D_0\sim\mathrm{Ber}(\tfrac15)$ and $D_1\sim\mathrm{Ber}(\tfrac45)$, so $P_{S,D}=.4\mathbb 1_{s=d}+.1\mathbb 1_{s\ne d}$. Under the causal $G_1:S\to D$: $P^{do(S=1)}_{S,D}=\mathbb 1_{s=1}P_{D|S}(d|s)$, giving 0.8 for $D=1$ (the conditional). $P^{do(D=1)}_{S,D}=\mathbb 1_{d=1}P_S(s)$, giving 0.5 (the marginal). $G_2:D\to S$ gives the wrong answers $\mathbb 1_{d=1}P_{S|D}$ and $\mathbb 1_{s=1}P_D$ (sources/6.7810/lec05-causal-inference.pdf#p1, sources/6.7810/lec05-causal-inference.pdf#p2, sources/6.7810/lec05-causal-inference.pdf#p5). Note (errata): lec05 p4–5 writes the $G_2$ factorization as $P_{S,D}=P_DP_{D|S}$. It should be $P_DP_{S|D}$.
- **Interventional graph $G^{(\{3\})}$** (Fig. 1): the edges into node 3 are removed (sources/6.7810/lec05-causal-inference.pdf#p4, sources/6.7810/lec05-causal-inference.pdf#p5).
- **Kidney stones, Model 2:** $P^{do(T=A)}_R(1)=\sum_dP^{do}_{R|D}(1|d)P^{do}_D(d)=\sum_dP_{R|D,T}(1|d,A)P_D(d)$, using invariance for the parentless $D$ and Corollary 5.1 ([[adjustment-backdoor]]) (sources/6.7810/lec05-causal-inference.pdf#p8).
- **$(U,A,Y)$ DAG:** the truncated product $P(u)\mathbb 1(a'=a)P(y|u,a')$ marginalizes to $P^{do(A=a)}(Y=y)=\sum_uP(u)P(y|u,a)$ (17) (sources/6.7810/lec05-causal-inference.pdf#p12, sources/6.7810/lec05-causal-inference.pdf#p13).
- **Parent adjustment proof:** start from the truncated factorization and multiply and divide by $p_{x_i|x_{\pi_i}}$ (sources/6.7810/lec05-causal-inference.pdf#p9).

## Facets

- statement
- derivation
- recognition
- applications
- do-on-cause-is-conditioning
- do-on-effect-is-marginal
- joint-does-not-determine-causation
- causal-dag-three-axioms
- truncated-factorization
- graph-surgery-interventional-graph
- independence-of-cause-and-mechanism
- corollary-mixed-condition-intervene
- scm-structural-equations

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
