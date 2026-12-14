---
id: instrumental-variables
title: Instrumental variables
areas: [6.7810]
prereqs: [do-operator-intervention]
confusable: [adjustment-backdoor]
shares_idea: [empirical-average-estimators]
sources: [sources/6.7810/lec05-causal-inference.pdf#p11, sources/6.7810/lec05-causal-inference.pdf#p14, sources/6.7810/lec05-causal-inference.pdf#p15, sources/6.7810/lec05-causal-inference.pdf#p16]
---

## Statement

The move: when the confounder $U$ of treatment $A$ and outcome $Y$ is unobserved, so that no adjustment set exists, find a variable $P$ (the instrument) with three properties:
- **relevance:** $P$ moves $A$;
- **independence:** $P$ is independent of the confounders;
- **exclusion:** $P$ affects $Y$ only through $A$.

Then take covariances *with $P$*. Every term involving $U$ or the noises drops out, and the causal coefficient is a ratio of two observable covariances.

Core statement (lec05 (24)–(27)). Linear SEM with $\varepsilon_1,\dots,\varepsilon_4$ independent:
$$U=\varepsilon_1,\quad P=\varepsilon_2,\quad A=\alpha P+\beta U+\varepsilon_3,\quad Y=\varphi A+\psi U+\varepsilon_4,$$
$$\boxed{\alpha=\frac{\mathrm{Cov}[A,P]}{\mathrm{Var}[P]},\qquad\varphi=\frac{\mathrm{Cov}[Y,P]}{\mathrm{Cov}[A,P]}.}$$

Read it as: $P$ is a source of variation in $A$ that $U$ does not touch, and it reaches $Y$ only through $A$. So the part of $Y$ that co-moves with $P$ must have gone through $A$: $\varphi$ = (effect of $P$ on $Y$) / (effect of $P$ on $A$). Here $\varphi=\frac{d}{da}\mathbb E[Y\mid do(A=a)]$ is the causal effect.

## Why it works

$P$ is independent of $U$, $\varepsilon_3$ and $\varepsilon_4$, so the covariance of anything with $P$ keeps only the terms that carry $P$:
$$\mathrm{Cov}[A,P]=\alpha\,\mathrm{Var}[P]+\beta\,\mathrm{Cov}[U,P]+\mathrm{Cov}[\varepsilon_3,P]=\alpha\,\mathrm{Var}[P],$$
$$\mathrm{Cov}[Y,P]=\varphi\,\mathrm{Cov}[A,P]+\psi\,\mathrm{Cov}[U,P]+\mathrm{Cov}[\varepsilon_4,P]=\varphi\alpha\,\mathrm{Var}[P].$$
Divide. Each assumption is used once:
- relevance: $\alpha\ne0$, else you divide by zero;
- independence: $\mathrm{Cov}[U,P]=0$;
- exclusion: there is no $P$ term in the $Y$ equation, else $\mathrm{Cov}[Y,P]$ picks up a direct effect.

Compare the naive regression of $Y$ on $A$:
$$\frac{\mathrm{Cov}[Y,A]}{\mathrm{Var}[A]}=\varphi+\frac{\psi\,\beta\,\mathrm{Var}[U]}{\mathrm{Var}[A]},$$
which is biased by the confounding path $A\leftarrow U\to Y$ unless $\psi\beta=0$.

## Variants and scaling up

- **Estimation is plug-in:** replace $\mathrm{Var}[P]$, $\mathrm{Cov}[A,P]$ and $\mathrm{Cov}[Y,P]$ by empirical versions. The estimate is consistent by the LLN and continuity of the ratio, provided $\alpha\ne0$ ([[empirical-average-estimators]]). A weak instrument (small $\alpha$) makes the ratio noisy.
- **Natural experiments:** the instrument is a policy or supply shock rather than a designed randomization (the meth price shock).
- **Graphically:** $P\to A\to Y$, $U\to A$, $U\to Y$, with no $P$–$U$ edge and no $P\to Y$ edge. $P$ is not an adjustment set ($P$ does not block $A\leftarrow U\to Y$). IV identifies the effect through the linear structure, not through a backdoor argument.
- **The three observational settings of lec05:** $U$ fully observed → adjustment ([[adjustment-backdoor]]); $U$ hidden but an instrument exists → IV; $U$ hidden with panel structure → EM / synthetic controls.

## Recognition

- The confounder is unobserved, so no adjustment set is available, but some variable is randomized or exogenous and affects the outcome only through the treatment.
- Price promotions, lotteries, policy changes, supply shocks: things that "shift" a treatment without touching outcomes directly.
- A linear SEM and a question asking to identify a coefficient from covariances.
- "Why not just regress $Y$ on $A$?" → the confounding bias term $\psi\beta\mathrm{Var}[U]/\mathrm{Var}[A]$.

## Applications

- **E-commerce promotions (Ex 5.3):** a random discount $P$ drives purchase $A$, which drives revenue $Y$. Shopper traits $U$ are unobserved. $\alpha$ is the demand response to the discount (sources/6.7810/lec05-causal-inference.pdf#p11, sources/6.7810/lec05-causal-inference.pdf#p14, sources/6.7810/lec05-causal-inference.pdf#p15).
- **Derivation (25)–(27)** of $\alpha$ and $\varphi$ from covariances (sources/6.7810/lec05-causal-inference.pdf#p15).
- **Meth use and foster care (Cunningham–Finlay):** the 1996 ephedrine restriction raised the meth price $z$ overnight. $z\to m\to f$ with hidden parental traits $d$. Compare six months before and after (sources/6.7810/lec05-causal-inference.pdf#p15, sources/6.7810/lec05-causal-inference.pdf#p16).

## Facets

- statement
- derivation
- recognition
- applications
- covariance-ratio-formula
- relevance-independence-exclusion
- naive-regression-bias
- iv-is-not-adjustment
- plug-in-estimation-weak-instrument
- natural-experiment

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
