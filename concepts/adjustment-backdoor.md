---
id: adjustment-backdoor
title: Adjustment sets and the backdoor criterion
areas: [6.7810]
prereqs: [do-operator-intervention, d-separation, dag-factorization]
confusable: [instrumental-variables, conditional-independence]
shares_idea: [do-operator-intervention, empirical-average-estimators]
sources: [sources/6.7810/lec05-causal-inference.pdf#p6, sources/6.7810/lec05-causal-inference.pdf#p7, sources/6.7810/lec05-causal-inference.pdf#p8, sources/6.7810/lec05-causal-inference.pdf#p9, sources/6.7810/lec05-causal-inference.pdf#p10, sources/6.7810/lec05-causal-inference.pdf#p12, sources/6.7810/lec05-causal-inference.pdf#p13, sources/6.7810/lec05-causal-inference.pdf#p14, sources/6.7810/rec03.pdf#p1, sources/6.7810/rec03.pdf#p2, sources/6.7810/rec03.pdf#p3]
---

## Statement

The move: to turn an interventional query $p^{do(x_i)}_{x_j}$ into observational quantities, pick a set $A$ of observed variables that is a valid adjustment set. The parents always work. Otherwise check the backdoor criterion. Then write
$$\boxed{p^{do(x_i=x_i)}_{x_j}(x_j)=\sum_{x_A}p_{x_j|x_i,x_A}(x_j|x_i,x_A)\,p_{x_A}(x_A)}$$
(Def. 5.3, for $j\notin\pi_i$, $A\subset V\setminus\{x_i,x_j\}$). Estimate each factor from data by plug-in.

- **Parent adjustment (Prop. 5.1):** $A=\pi_i$ is always valid.
- **Backdoor adjustment (Prop. 5.2):** $A$ is valid if (i) $x_A$ contains no descendants of $x_i$, and (ii) $x_A$ blocks every path from $x_i$ to $x_j$ that has an arrow into $x_i$.

Read it as: inside each stratum $x_A$, use the observed outcome rate under treatment $x_i$. But weight the strata by their *population* frequency $p(x_A)$, not by their frequency among the people who happened to get $x_i$ (which would give back $p(x_j|x_i)$). The difference between $\sum_A p(x_A)p(x_j|x_i,x_A)$ and $\sum_A p(x_A|x_i)p(x_j|x_i,x_A)=p(x_j|x_i)$ is exactly confounding.

In the generic $(U,A,Y)$ DAG ($U\to A$, $U\to Y$, $A\to Y$), $U$ is the parent set of $A$:
$$\mathrm{ATE}(a)=\mathbb E_{P^{do(A=a)}}[Y]=\sum_{y,u}y\,P(U=u)P(Y=y|U=u,A=a),\qquad\mathrm{CATE}(a,u)=\sum_y y\,P(Y=y|U=u,A=a).$$

## Why it works

For *any* $A$, total probability in the interventional world gives
$$p^{do}_{x_j}(x_j)=\sum_{x_A}p^{do}_{x_j|x_A}(x_j|x_A)\,p^{do}_{x_A}(x_A).$$
An adjustment set is exactly one that licenses both swaps, $p^{do}_{x_j|x_A}\to p_{x_j|x_i,x_A}$ and $p^{do}_{x_A}\to p_{x_A}$ (rec03). The first fails if $A$ leaves a confounding path open: observing $x_i$ then tells you about root causes of $x_j$. The second fails if $A$ contains something $x_i$ affects (a mediator), and then the effect through that mediator is lost.

**Parent adjustment.** Use the truncated factorization ([[do-operator-intervention]]) and multiply and divide by $p_{x_i|x_{\pi_i}}$:
$$p^{do(x_i=x'_i)}_{x_V}(x_V)=\mathbb 1_{x_i=x'_i}\frac{p_{x_V}(x_V)}{p_{x_i|x_{\pi_i}}(x_i|x_{\pi_i})}=\mathbb 1_{x_i=x'_i}\,p_{x_V|x_{\pi_i}}(x_V|x_{\pi_i},x_i)\,p_{x_{\pi_i}}(x_{\pi_i}).$$
Sum out everything but $x_j$: the indicator sets $x_i=x'_i$, the sum over $x_{\pi_i}$ comes outside, and the inner sum over the rest is $p_{x_j|x_i,x_{\pi_i}}(x_j|x'_i,x_{\pi_i})$.

**Backdoor (sketch; the proof is a pset 2 exercise).** Start from parent adjustment and insert $x_A$:
$$\sum_{x_{\pi_i}}p(x_{\pi_i})p(x_j|x_i,x_{\pi_i})=\sum_{x_{\pi_i},x_A}p(x_{\pi_i})\,p(x_A|x_i,x_{\pi_i})\,p(x_j|x_i,x_{\pi_i},x_A).$$
(i) $A$ contains no descendants of $x_i$, so by the local Markov property $x_A\perp\!\!\!\perp x_i\mid x_{\pi_i}$ and $p(x_A|x_i,x_{\pi_i})=p(x_A|x_{\pi_i})$.
(ii) Any path from a parent to $x_j$, prefixed by the edge into $x_i$, is a path from $x_i$ with an arrow into $x_i$. So it is blocked by $A$ (given $x_i$ as well) at some node other than $x_i$. A path that passes through $x_i$ is either blocked at $x_i$ (non-collider, observed) or contains a backdoor sub-path from $x_i$, which is blocked by $A$. Hence $x_j\perp\!\!\!\perp x_{\pi_i}\mid x_i,x_A$ by [[d-separation]], and $p(x_j|x_i,x_{\pi_i},x_A)=p(x_j|x_i,x_A)$.
Then $\sum_{x_{\pi_i}}p(x_{\pi_i})p(x_A|x_{\pi_i})=p(x_A)$.

**Randomized experiment** ($U\to A$ absent): $A=\emptyset$ is a backdoor set, so $P^{do(A=a)}(Y)=P(Y|A=a)$. The per-arm average converges to $\sum_{u,y}yP(y|u,a)P(u)$ because $P(u,a)=P(u)P(a)$. No knowledge of $U$ is needed.

## Variants and scaling up

- **Stronger invariance statements** (overlapping conditioning and intervention sets; supersets of $\pi_i$ without descendants) are noted in lec05 and not needed.
- **Observational, $U$ fully observed (§5.7):** plug the empirical $P(u)$ and $P(y|u,a)$ into the ATE formula. The CATE estimator averages $y$ over samples with $u_i=u,a_i=a$ ([[empirical-average-estimators]]).
- **Unobserved parents:** use another backdoor set (Model 3: doctor's sympathy $s$ unobserved, use $\{d\}$).
- **Hidden confounders, no observed adjustment set:** learn $P(U,A,Y)$ with latent-variable methods (EM, [[em-minorize-maximize]]), use panel structure (synthetic controls, §5.9), or use an instrument ([[instrumental-variables]]).
- **Mediators and colliders:** conditioning on a descendant of $x_i$ breaks condition (i). Conditioning on a collider can *open* a path, so "adjust for everything" is wrong.

## Recognition

- "Which treatment is better?" from observational data, where some covariate influences both treatment choice and outcome.
- A reversal when you stratify (Simpson's paradox) → there is a confounder, so adjust for it.
- "Should we condition on $Z$?" → check (i) $Z$ is not a descendant of the treatment (not a mediator, not downstream of a collider) and (ii) the backdoor paths are blocked.
- Parents of the treatment unobserved but some other observed set screens off the backdoor paths → backdoor adjustment with that set.
- An expression $\sum_u P(u)P(y|u,a)$ versus $P(y|a)$ → adjusted versus naive.

## Applications

- **Kidney stones (Simpson's paradox):** crude $P(R=1|A)=273/350\approx.78<P(R=1|B)=289/350\approx.83$. Treatment A is better in each stratum: $81/87$ vs $234/270$ (small), $192/263$ vs $55/80$ (large). With $D\to T$, $D\to R$, adjust for $D$, using $P(\ell)=343/700$ and $P(s)=357/700$: $P^{do(T=A)}_R(1)=\frac{192}{263}\frac{343}{700}+\frac{81}{87}\frac{357}{700}\approx.83>P^{do(T=B)}_R(1)=\frac{55}{80}\frac{343}{700}+\frac{234}{270}\frac{357}{700}\approx.78$ (sources/6.7810/lec05-causal-inference.pdf#p6, sources/6.7810/lec05-causal-inference.pdf#p7, sources/6.7810/lec05-causal-inference.pdf#p8).
- **Derivation steps (10)–(12):** marginalize over $D$, then invariance ($D$ has no parents), then Corollary 5.1 (sources/6.7810/lec05-causal-inference.pdf#p8).
- **Smoking → lung cancer → death:** do not adjust for the mediator (sources/6.7810/lec05-causal-inference.pdf#p8, sources/6.7810/rec03.pdf#p2).
- **Model 3** ($d\to s\to t$, $d\to r$, $t\to r$, sympathy $s$ unobserved): the parent set $\{s\}$ is unusable, but $\{d\}$ is a backdoor set. It contains no descendant of $t$ and blocks $t\leftarrow s\leftarrow d\to r$ (sources/6.7810/lec05-causal-inference.pdf#p9, sources/6.7810/lec05-causal-inference.pdf#p10, sources/6.7810/rec03.pdf#p3).
- **$(U,A,Y)$ derivation (17):** $P^{do(A=a)}(Y=y)=\sum_{u,a'}P(u)\mathbb 1(a=a')P(y|u,a')=\sum_uP(u)P(y|u,a)$. ATE and CATE are defined from it (sources/6.7810/lec05-causal-inference.pdf#p12, sources/6.7810/lec05-causal-inference.pdf#p13).
- **Vaccine trial (randomized):** $A=\emptyset$, so the ATE is the per-arm average (sources/6.7810/lec05-causal-inference.pdf#p11, sources/6.7810/lec05-causal-inference.pdf#p13, sources/6.7810/lec05-causal-inference.pdf#p14).
- **rec03 §2:** a walkthrough of why each substitution can fail ($A=\emptyset$ in Model 2 leaves confounding; a mediator in $A$ drops the mediated effect), plus the parent-adjustment proof (sources/6.7810/rec03.pdf#p1, sources/6.7810/rec03.pdf#p2, sources/6.7810/rec03.pdf#p3).

## Facets

- statement
- derivation
- recognition
- applications
- valid-adjustment-set-definition
- two-substitutions-view
- parent-adjustment-proof
- backdoor-criterion
- backdoor-proof-sketch
- simpsons-paradox
- confounder-vs-mediator
- ate-cate-definitions
- randomization-empty-adjustment-set
- adjustment-formula-vs-conditioning

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
