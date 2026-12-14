---
id: entropy-kl-mi
title: Entropy, KL divergence and mutual information
areas: [6.7810]
prereqs: []
confusable: [likelihood-as-mutual-information]
shares_idea: [kl-decomposition, chow-liu, empirical-average-estimators]
sources: [sources/6.7810/lec09-structure-learning.pdf#p2, sources/6.7810/lec09-structure-learning.pdf#p3, sources/6.7810/lec09-structure-learning.pdf#p4, sources/6.7810/lec15-variational-mean-field.pdf#p2, sources/6.7810/lec15-variational-mean-field.pdf#p3, sources/6.7810/lec07-maximum-likelihood.pdf#p4, sources/6.7810/rec04.pdf#p6]
---

## Statement

The move: whenever a computation produces an average of a log-probability, such as $\sum p\ln p$, $\sum p\ln\frac{p_{uv}}{p_up_v}$ or $\sum\hat p\ln p_\theta$, rename the pieces as entropy, divergence and mutual information. Then use their identities and signs, which already encode the algebra: $D\ge0$, $I\ge0$ with $I=0$ iff independent, entropy additive over independent parts. Plug $\hat p$ in for $p$ to get the empirical versions.

Definitions (discrete, natural log, $0\log0=0$):
$$H(u)=-\sum_u p_u\ln p_u,\qquad H(u|v)=-\sum_{u,v}p_{u,v}\ln p_{u|v},\qquad D(q\|p)=\sum_x q(x)\ln\frac{q(x)}{p(x)},\qquad I(u;v)\triangleq D(p_{u,v}\|p_up_v).$$
Core identities and signs:
$$\boxed{D(q\|p)\ge0\ (=0\iff q=p),\qquad H(u|v)=H(u)-I(u;v),\qquad I(u;v)=H(u)+H(v)-H(u,v)\ge0}$$
$I$ is symmetric, and $I=0$ iff $u\perp\!\!\!\perp v$. $H(u|v)\ge0$ for discrete alphabets. For independent coordinates, $H(\prod_jq_j)=\sum_jH(q_j)$.

Empirical versions (lec09 §9.2.2): $\hat p_{u,v}(u,v)=\frac1K\sum_k\mathbb 1_{u=u^k}\mathbb 1_{v=v^k}$, its marginals and conditionals, $\hat H(u)=H(\hat p_u)$, and $\hat I(u;v)=\hat H(u)-\hat H(u|v)=\hat H(u)+\hat H(v)-\hat H(u,v)=D(\hat p_{u,v}\|\hat p_u\hat p_v)$.

Read it as: $H$ is uncertainty. $D(q\|p)$ is the price of using $p$ when the truth is $q$, and it is never negative. $I(u;v)$ is how far the joint is from independence, equivalently how much $v$ reduces uncertainty about $u$.

## Why it works

**$D\ge0$ (Gibbs' inequality, lec15).** $g(t)=-\ln t$ is convex. Take $Y=p(X)/q(X)$ with $X\sim q$. Jensen gives $0=-\ln\sum_xq\frac pq=g(\mathbb EY)\le\mathbb Eg(Y)=\sum_xq\ln\frac qp=D(q\|p)$. Equality forces $Y$ to be constant, i.e. $q=p$.

Note (errata): lec15 p3 writes $\mathbb E g(Y)=-D(q\|p)$. It is $+D(q\|p)$. The stated conclusion $D\ge0$ is right.

**$H(u|v)=H(u)-I$ (lec09 (6)).** Write $p_{u|v}=p_u\cdot\frac{p_{u,v}}{p_up_v}$. Then $-\ln p_{u|v}=-\ln p_u-\ln\frac{p_{u,v}}{p_up_v}$. Averaging against $p_{u,v}$ and marginalizing $v$ in the first term gives $H(u)-D(p_{u,v}\|p_up_v)$. Symmetry, nonnegativity and "zero iff independent" of $I$ are inherited from $D$.

**Product entropy.** $\ln\prod_jq_j=\sum_j\ln q_j$, and each term averages over its own marginal.

## Variants and scaling up

- **Conditional MI:** $I(u;v|w)=\sum_wp_w(w)I(u;v|w=w)=H(u,w)+H(v,w)-H(u,v,w)-H(w)$. It is the statistic of the conditional G-test.
- **Binary symmetric $\pm1$ pair** (zero-mean marginals, correlation $\rho$): $P(+,+)=P(-,-)=\frac{1+\rho}4$ and $P(+,-)=P(-,+)=\frac{1-\rho}4$, so $I=\ln2-H_b\big(\frac{1+|\rho|}2\big)$, increasing in $|\rho|$.
- **Tree entropy:** for a tree-structured $q$, $H(q)=\sum_jH(q_j)-\sum_{(j,k)\in E}I(q_{jk})$. Applied to a loopy graph this is the Bethe entropy ([[tree-reparameterization]], [[bethe-sum-product]]).
- **Bernoulli entropy in mean coordinates:** $H(\mu)=-\mu\log\mu-(1-\mu)\log(1-\mu)$ for $\{0,1\}$, or $s(m)$ with $q(\pm1)=\frac{1\pm m}2$ and $s'(m)=-\operatorname{arctanh}m$ ([[naive-mean-field]]).
- Turning objectives into "constant − KL" to read off optimizers is its own move: [[kl-decomposition]]. Maximized log-likelihoods as MI: [[likelihood-as-mutual-information]].

## Recognition

- A sum of the form $\sum\hat p\ln\frac{\hat p_{\text{joint}}}{\hat p\,\hat p}$ → $\hat I$.
- "Is the score with the edge at least the score without?" → difference $=K\hat I\ge0$.
- Several MIs from one table: compute all the entropies $\hat H(\cdot)$ once, then combine (rec04).
- "Show $\ge0$" for anything that looks like $\sum q\ln(q/p)$ → Jensen / Gibbs.
- Entropy of a product or tree distribution in a variational objective → additive formula.

## Applications

- **G-statistic:** $G(\mathcal D)=-2\log\frac{P_0^*}{P_1^*}=2K\sum\hat p_{x_1,x_2}\ln\frac{\hat p_{x_1,x_2}}{\hat p_{x_1}\hat p_{x_2}}=2K\hat I(x_1;x_2)$. It is asymptotically $\chi^2((|\mathcal X|-1)^2)$ under independence (sources/6.7810/lec09-structure-learning.pdf#p2, sources/6.7810/lec09-structure-learning.pdf#p4). Note (errata): lec09 (9) writes $\frac2KG(\mathcal D)=\hat I$. It should be $\frac1{2K}G(\mathcal D)=\hat I$, consistent with (3). Also, in (2) the exponent of $\hat p_{x_2}(b)$ should be $K\hat p_{x_2}(b)$, not $K\hat p_{x_1}(b)$.
- **Chow–Liu edge weights** are $\hat I(x_i;x_j)$. This is also the answer to midterm P1(b), and P1(c) still works under erasures since pairwise empirical joints remain available (sources/6.7810/lec09-structure-learning.pdf#p6, sources/6.7810/quiz1-2025-sols.pdf#p2, sources/6.7810/quiz1-2025-sols.pdf#p3).
- **rec04 conditional G-test:** $G_{12|3}=2\cdot500\,[\hat P(x_3=0)I(X_1;X_2|0)+\hat P(x_3=1)I(X_1;X_2|1)]\approx9.49>5.99$, so edge $(1,2)$ is kept (sources/6.7810/rec04.pdf#p6).
- **rec04 Ex 3.2:** all pairwise and conditional MIs of a 3-node chain from a handful of empirical entropies (sources/6.7810/rec04.pdf#p6, sources/6.7810/rec04.pdf#p7).
- **Midterm P3(b)(i):** for $\pm1$ symmetric pairs, $I=\ln2-H_b\big(\frac{1+|\rho|}2\big)$. With noisy observations $\rho^X_{ij}=p^2\rho^Z_{ij}$, so the MI ordering (and hence Chow–Liu) is preserved (sources/6.7810/quiz1-2025-sols.pdf#p6, sources/6.7810/quiz1-2025-sols.pdf#p7).
- **Practice P4(c):** $\ell(G_2)-\ell(\tilde G)=N\hat I^s(x,z)\ge0$, here $=10\ln2-6\ln3>0$, so the likelihood score cannot reject the bigger graph (sources/6.7810/quiz1-2025-practice-sols.pdf#p16).
- **ML as KL:** $\ell(\theta)=-H(\hat p)-D(\hat p\|p_\theta)$ ([[kl-decomposition]]) (sources/6.7810/lec07-maximum-likelihood.pdf#p4).
- **Product entropy in naive mean field:** $H(q_{\text{prod}})=\sum_jH(q_j)$, at cost $\sum_j|\mathcal X_j|$ instead of exponential (sources/6.7810/lec15-variational-mean-field.pdf#p4).
- **Bethe entropy** $\sum_jH(q_j)-\sum_EI(q_{jk})$ and its non-concavity example (sources/6.7810/lec16-bethe-sum-product.pdf#p2, sources/6.7810/lec16-bethe-sum-product.pdf#p5).

## Facets

- statement
- derivation
- recognition
- applications
- kl-nonnegativity-via-jensen
- conditional-entropy-identity
- mi-as-divergence
- mi-zero-iff-independent
- mi-entropy-combination
- empirical-mi-plug-in
- g-statistic-equals-2k-mi
- conditional-mutual-information
- binary-symmetric-mi-correlation
- product-and-tree-entropy

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
