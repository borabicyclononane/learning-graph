---
id: likelihood-as-mutual-information
title: Likelihood at the MLE as mutual information (scores, G-test)
areas: [6.7810]
prereqs: [entropy-kl-mi, dag-factorization, kl-decomposition]
confusable: [chow-liu, undirected-minimal-imap]
shares_idea: [chow-liu, kl-decomposition, undirected-minimal-imap]
sources: [sources/6.7810/lec09-structure-learning.pdf#p1, sources/6.7810/lec09-structure-learning.pdf#p2, sources/6.7810/lec09-structure-learning.pdf#p4, sources/6.7810/lec09-structure-learning.pdf#p5, sources/6.7810/lec09-structure-learning.pdf#p6, sources/6.7810/lec10-structure-learning-contd.pdf#p1, sources/6.7810/rec04.pdf#p4, sources/6.7810/rec04.pdf#p5, sources/6.7810/rec04.pdf#p6, sources/6.7810/rec04.pdf#p7, sources/6.7810/quiz1-2025-practice-sols.pdf#p15, sources/6.7810/quiz1-2025-practice-sols.pdf#p16, sources/6.7810/quiz1-2025-practice-sols.pdf#p17]
---

## Statement

The move: to compare structures (graphs) by likelihood, **plug the ML parameters back into the log-likelihood**. For fully parameterized discrete tables the ML parameters are empirical (conditional) distributions, so the maximized log-likelihood collapses to minus an empirical (conditional) entropy, which you rewrite as an empirical mutual information minus a constant. Comparing two structures then means comparing MI terms; the difference between nested models is $K$ times an empirical (conditional) MI. This turns "which graph?" into "which dependencies are strongest?".

Core identity. For a DAG $G$ with uncoupled, fully parameterized CPTs and data $D=\{x^1,\dots,x^K\}$, the (per-sample) score $\hat\ell(G;D)=\frac1K\max_{\theta^G}\ell((G,\theta^G);D)$ is
$$\boxed{\hat\ell(G;D)=\sum_{i=1}^N\hat\ell_i=\sum_{i=1}^N\big[-\hat H(x_i\mid x_{\pi_i})\big]=\sum_{i=1}^N\hat I(x_i;x_{\pi_i})-\underbrace{\sum_{i=1}^N\hat H(x_i)}_{\text{same for every }G}}$$
so an equivalent score is $\sum_i\hat I(x_i;x_{\pi_i})$ (lec09 eq. (13)). For two nested models the likelihood ratio is an MI; for one edge ($G_0$: $x_1\perp\!\!\!\perp x_2$ vs $G_1$: edge) the **G-statistic** is
$$G(D)=-2\log\frac{P_0^*(D)}{P_1^*(D)}=2K\,\hat I(x_1;x_2)\xrightarrow{d}\chi^2\big((|\mathcal X|-1)^2\big)\ \text{ under } x_1\perp\!\!\!\perp x_2\quad\text{(Wilks)}.$$

Read it as: the best a structure can do on the data is measured by how much each node's parents tell you about it, in empirical MI; adding a dependency buys exactly its empirical (conditional) MI per sample.

## Why it works

1. **Separation.** With no parameter coupling, $\ell((G,\theta^G);D)=\sum_i\sum_k\ln p_{x_i|x_{\pi_i}}(x_i^k|x_{\pi_i}^k;\theta_i^G)$ splits into $N$ independent problems, one per CPT (lec09 eq. (11)).
2. **ML of a full table is the empirical conditional.** Maximizing $\sum_{x_i,x_{\pi_i}}\hat p(x_i,x_{\pi_i})\ln\theta_{x_i,x_{\pi_i}}$ subject to $\sum_{x_i}\theta_{x_i,x_{\pi_i}}=1$ gives $\hat\theta=\hat p_{x_i|x_{\pi_i}}$ (Lagrangian, or Gibbs' inequality: this is minimizing a KL from the empirical conditional, see [[kl-decomposition]]).
3. **Plug in.** $\hat\ell_i=\sum\hat p_{x_i,x_{\pi_i}}\ln\hat p_{x_i|x_{\pi_i}}=-\hat H(x_i|x_{\pi_i})$, and $H(u|v)=H(u)-I(u;v)$ (lec09 eq. (6)) gives $\hat I(x_i;x_{\pi_i})-\hat H(x_i)$. The marginal entropies do not depend on the edges.
4. **G-statistic.** Under $G_0$ the ML fit is the product of empirical marginals, under $G_1$ the empirical joint, so
$$-2\log\frac{P_0^*}{P_1^*}=2K\sum_{a,b}\hat p_{x_1,x_2}(a,b)\log\frac{\hat p_{x_1,x_2}(a,b)}{\hat p_{x_1}(a)\hat p_{x_2}(b)}=2K\big[\hat H(x_1)+\hat H(x_2)-\hat H(x_1,x_2)\big]=2K\hat I(x_1;x_2).$$
Degrees of freedom: $(|\mathcal X|^2-1)-2(|\mathcal X|-1)=(|\mathcal X|-1)^2$. Under independence the log ratio stays bounded ($\chi^2$); under dependence it grows like $2K\,I(x_1;x_2)$.

Note (errata): lec09 eq. (2) prints the exponent of $\hat p_{x_2}(b)$ as $K\hat p_{x_1}(b)$; it should be $K\hat p_{x_2}(b)$. Also, written as one product over pairs $(a,b)$ it overcounts; it should be $\prod_a\hat p_{x_1}(a)^{K\hat p_{x_1}(a)}\prod_b\hat p_{x_2}(b)^{K\hat p_{x_2}(b)}$ (sources/6.7810/lec09-structure-learning.pdf#p2).

## Variants and scaling up

- **Conditional G-test** (one undirected edge given everything else): $G_{ij|\setminus\{i,j\}}=2N\sum_x\hat P(x)\log\frac{\hat P(x_i,x_j|x_{\setminus\{i,j\}})}{\hat P(x_i|x_{\setminus\{i,j\}})\hat P(x_j|x_{\setminus\{i,j\}})}=2N\,\hat I(x_i;x_j\mid x_{\setminus\{i,j\}})$, with dof $(|\mathcal X|-1)^2|\mathcal X|^{N-2}$ (binary, 3 nodes: $\chi^2_2$). In entropies: $\hat I(x_1;x_3|x_2)=\hat H(x_1,x_2)+\hat H(x_2,x_3)-\hat H(x_1,x_2,x_3)-\hat H(x_2)$. Running it on every pair is the data version of [[undirected-minimal-imap]].
- **Trees:** each node has at most one parent, so the score is $\sum_{ij\in E(T)}\hat I(x_i;x_j)$, which [[chow-liu]] maximizes.
- **Overfitting:** adding a parent never lowers $\hat I(x_i;x_{\pi_i})$, so likelihood always prefers the denser of two nested graphs (difference $=K\hat I\ge0$). Fixes: a threshold (the $\chi^2$ test) or the **Bayesian score** $\ln p(D|G)=\ln\int p(D|\theta_G,G)p(\theta_G|G)\,d\theta_G$, which integrates instead of maximizing and so penalizes parameters.
- **Search cost:** $2^{N(N-1)/2}$ graphs; for undirected models each score also needs an iterative ML fit with $Z(\theta)$, so exhaustive scoring is doubly exponential (rec04 Ex. 3.1). Pairwise tests cut this to $\binom N2$ tests, but each conditions on $N-2$ variables and needs exponentially many samples (lec10 §10 intro). This motivates [[nodewise-logistic-regression-ising]] and [[exponential-loss-m-estimator]].
- Does **not** apply as is to undirected models with non-decomposable structure: the ML parameters are not empirical tables there (they solve [[moment-matching]]).

## Recognition

- "Which of these DAGs/trees maximizes the likelihood?": write $\sum_i\hat I(x_i;x_{\pi_i})$ (or $-\sum_i\hat H(x_i|x_{\pi_i})$) and cancel what is common.
- "Is there an edge between $x_i$ and $x_j$ / are they independent, given data?": G-test, $2K\hat I$ against a $\chi^2$ quantile.
- A likelihood difference between two nested structures: it is $K\hat I\ge0$; say why that cannot select a model.
- A table of counts and a request for entropies or MIs to decide structure.

## Applications

- **GLRT for one edge:** ML fits are empirical marginals vs empirical joint → $-2\log$ ratio $=2K\hat I$ → Wilks $\chi^2((|\mathcal X|-1)^2)$ (sources/6.7810/lec09-structure-learning.pdf#p2, sources/6.7810/lec09-structure-learning.pdf#p4).
- **DAG likelihood score:** separate over CPTs → empirical conditionals → $-\hat H(x_i|x_{\pi_i})=\hat I-\hat H$ → score $\sum_i\hat I(x_i;x_{\pi_i})$ (sources/6.7810/lec09-structure-learning.pdf#p5, sources/6.7810/lec09-structure-learning.pdf#p6).
- **Tree score** $\sum_{ij\in E(T)}\hat I(x_i;x_j)$, input to Chow-Liu (sources/6.7810/lec09-structure-learning.pdf#p6).
- **rec04 Ex. 3.1** (triangle, 500 samples): $G_{12|3}=1000\,[0.36\cdot0.0208+0.64\cdot0.0031]\approx9.49>5.99=\chi^2_{2,0.05}$ → keep edge; all three edges kept, triangle recovered. Also: exhaustive ML search over the 8 graphs and why denser graphs always score at least as well (sources/6.7810/rec04.pdf#p4, sources/6.7810/rec04.pdf#p5, sources/6.7810/rec04.pdf#p6).
- **rec04 Ex. 3.2** (chain, 100 samples): from the given entropies, $G_{13|2}=200\,[\hat H_{12}+\hat H_{23}-\hat H_{123}-\hat H_2]\approx1.2$, $G_{12|3}\approx5.28$, $G_{23|1}\approx3.3$, all $<5.991$ → empty graph: conditioning leaves sparse cells (sources/6.7810/rec04.pdf#p7, sources/6.7810/rec04.pdf#p8).
- **Practice quiz P4(a,b):** ML parameters are $\hat p_z$ and the empirical conditional $\hat p^s_{x|z}$; plugging in leaves an $s$-independent term plus $N f(\hat p^s_{x,z},\hat p_z)$, a negative conditional entropy, so pick $s$ maximizing it (sources/6.7810/quiz1-2025-practice-sols.pdf#p15).
- **Practice quiz P4(c):** $\ell(G_2;D)-\ell(\tilde G;D)=N\hat I^s(x,z)=10\ln2-6\ln3>0$; since MI $\ge0$, $G_2$ always wins, so likelihood cannot choose between nested graphs (sources/6.7810/quiz1-2025-practice-sols.pdf#p16).
- **Practice quiz P4(d):** Bayesian score with uniform priors: $\ln\frac{\int(1-\alpha_1)\alpha_1^2\int\alpha_2}{\int(1-\beta)\beta^3}=\ln\frac{1/24}{1/20}=\ln\frac56<0$ → sparser $\tilde G$ wins (sources/6.7810/quiz1-2025-practice-sols.pdf#p17).
- **Motivation for M-estimators:** testing $x_i\perp\!\!\!\perp x_j\mid x_{V\setminus\{i,j\}}$ for every pair needs exponentially many samples (sources/6.7810/lec10-structure-learning-contd.pdf#p1).

Note (errata): in practice quiz P4(c) the displayed substitution line shows only the conditional term $N\sum\hat p^s_{x,z}\ln\hat p^s_{x|z}=4(\frac12\ln\frac23+\frac14\ln\frac13)$ and drops the $-N\sum_x\hat p_x\ln\hat p_x=-4(\frac34\ln\frac34+\frac14\ln\frac14)$ term of (3). The stated total $10\ln2-6\ln3\approx0.34$ is correct only with both terms (sources/6.7810/quiz1-2025-practice-sols.pdf#p16).

## Facets

- statement
- derivation
- recognition
- applications
- score-separates-over-cpts
- ml-cpt-is-empirical-conditional
- negative-conditional-entropy-to-mi
- marginal-entropies-constant
- g-statistic-equals-2k-mi
- wilks-dof
- conditional-g-test
- conditioning-sample-inefficiency
- nested-models-differ-by-k-mi
- bayesian-score
- number-of-graphs

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
