---
id: nodewise-logistic-regression-ising
title: Nodewise logistic regression for Ising models
areas: [6.7810]
prereqs: [partition-function-free-surrogates, markov-properties-equivalence, exponential-family, moment-matching]
confusable: [exponential-loss-m-estimator, moment-matching]
shares_idea: [partition-function-free-surrogates, exponential-loss-m-estimator, gibbs-sampling, undirected-minimal-imap]
sources: [sources/6.7810/lec08-mle-properties.pdf#p6, sources/6.7810/lec08-mle-properties.pdf#p7, sources/6.7810/rec04.pdf#p1, sources/6.7810/rec04.pdf#p2, sources/6.7810/rec04.pdf#p3, sources/6.7810/rec04.pdf#p4, sources/6.7810/lec10-structure-learning-contd.pdf#p1, sources/6.7810/lec10-structure-learning-contd.pdf#p7, sources/6.7810/lec10-structure-learning-contd.pdf#p12, sources/6.7810/rec05.pdf#p1, sources/6.7810/rec05.pdf#p2]
---

## Statement

**Nodewise logistic regression** (learns the parameters, and with sparsity the edges, of $p(x)\propto\exp(\sum_i\theta_{ii}x_i+\sum_{i<j}\theta_{ij}x_ix_j)$, $x\in\{0,1\}^N$, without $Z(\theta)$):
1. For each node $i$: regress $y=x_i$ on the features $z=x_{V\setminus i}$ (plus an intercept) by logistic regression, i.e. maximize
$$\ell_i(w)=\frac1K\sum_k\Big[x_i^k\big(w_0+\textstyle\sum_{j\ne i}w_jx_j^k\big)-\ln\big(1+e^{w_0+\sum_{j\ne i}w_jx_j^k}\big)\Big],\qquad \frac{\partial\ell_i}{\partial w_j}=\frac1K\sum_kx_j^k\big(x_i^k-\sigma(w^Tz^k)\big).$$
Read off $\hat\theta^{(i)}_{ii}=\hat w_0$, $\hat\theta^{(i)}_{ij}=\hat w_j$.
2. Each $\theta_{ij}$ gets two estimates; **symmetrize** $\hat\theta_{ij}=\frac12(\hat\theta^{(i)}_{ij}+\hat\theta^{(j)}_{ij})$.
3. Known graph: use only $x_{N(i)}$ as features. Unknown graph with max degree $d$ and $|\theta_{ij}|\le B$: constrain each row, e.g. $\{\theta\in[-B,B]^N:\|\theta\|_1\le dB\}$ (convex relaxation of sparsity), and read the neighbourhood off the (thresholded) support.

What it computes: consistent estimates of each row $\theta_{i\cdot}$, because the true conditional is exactly logistic:
$$\ln\frac{p(x_i=1\mid x_{V\setminus i})}{p(x_i=0\mid x_{V\setminus i})}=\theta_{ii}+\sum_{j\ne i}\theta_{ij}x_j\qquad(\theta_{ij}=0\text{ off the graph}).$$
For $\pm1$ spins, $P(X_i=1|\cdot)=\frac{e^{a}}{2\cosh a}=\sigma(2a)$ with $a=\sum_j\theta_{ij}X_j$, so $\hat\theta=\beta/2$.

Read it as: replace one intractable joint likelihood by $N$ small conditional likelihoods, each normalized over two values.

## Why it works

- **No partition function** ([[partition-function-free-surrogates]]): in $p(x_i|x_{V\setminus i})=p(x_i|x_{N(i)})\propto\exp(\theta_{ii}x_i+\sum_{j\in N(i)}\theta_{ij}x_ix_j)$ (local Markov, [[markov-properties-equivalence]]) everything not containing $x_i$, including $Z$, cancels; the ratio of $x_i=1$ to $x_i=0$ is affine.
- **Each regression is a conditional exponential-family MLE** (the conditional of an exponential family is one): concave, gradient = residual × feature, and stationarity $\sum_kx_j^kx_i^k=\sum_kx_j^k\,p(1|z^k;\hat w)$ is conditional [[moment-matching]].
- **Consistency:** the population conditional log-likelihood is $\text{const}-\mathbb E[D(p^*(\cdot|x_{V\setminus i})\|p_w(\cdot|x_{V\setminus i}))]$, maximized at the true row; asymptotics follow from [[estimating-equation-asymptotics]] (with a sandwich variance, generally worse than the joint MLE).
- **Structure:** the support of row $i$ is $N(i)$, so a sparse regression estimates the neighbourhood directly, without conditioning on $N-2$ variables as the pairwise G-tests do.

## Variants and scaling up

- **Pseudo-likelihood:** maximize $\prod_iP(X_i|X_{N(i)};\theta)$ with shared $\theta$ (rec04 eq. (8)); symmetric by construction.
- **Exponential-loss analogue:** replace the logistic loss by $\exp\{-(\vartheta_0+\sum_j\vartheta_jx_j)(x_i-\frac12)\}$, with finite-sample guarantees and edge recovery by thresholding ([[exponential-loss-m-estimator]], [[finite-sample-curvature-argument]]).
- **Cost:** $N$ regressions, each $O(d\,2^d)$ in the rec04 accounting, vs $O(2^N)$ per MLE gradient step. Price: statistical efficiency and asymmetric estimates.
- The same conditional (log-odds = local field) drives single-site [[gibbs-sampling]] updates.

## Recognition

- Ising/binary pairwise MRF, $Z(\theta)$ intractable, "learn the parameters/graph efficiently".
- "Each node given the rest" or an affine log-odds in the neighbours.
- A question converting $\pm1$ to $\{0,1\}$ labels (factor 2), or about two disagreeing estimates of one edge.
- Comparing cost of MLE vs a local method.

## Applications

- **Log-odds and logistic regression:** local Markov → affine log-odds (17) → logistic model → log-likelihood (19), gradient ascent (sources/6.7810/lec08-mle-properties.pdf#p6, sources/6.7810/lec08-mle-properties.pdf#p7).
- **rec04 Ex. 2.1 (4-cycle, $\pm1$):** MLE by gradient ascent needs $\mathbb E_\theta[X_iX_j]$ over 16 states → $\hat\theta\approx0.25$; nodewise: $P(X_1|X_2,X_4)=\frac{\exp(X_1(\theta_{12}X_2+\theta_{41}X_4))}{2\cosh(\cdot)}$ → $\sigma(2\theta_{12}X_2+2\theta_{41}X_4)$ → $\hat\theta^{(i)}=\beta/2\in\{0.24,0.26\}$ → symmetrize → $0.25$ (sources/6.7810/rec04.pdf#p1, sources/6.7810/rec04.pdf#p2, sources/6.7810/rec04.pdf#p3, sources/6.7810/rec04.pdf#p4).
- **Sparse Ising (lec10 Ex. 10.2, rec05 Ex. 1.2):** degree $\le d$ → sparse logistic regression with $N-1$ features over a sparsity set (sources/6.7810/lec10-structure-learning-contd.pdf#p7, sources/6.7810/rec05.pdf#p1, sources/6.7810/rec05.pdf#p2).
- **Edge recovery:** row errors $\le\varepsilon$ and $|\theta_{ij}|>2\varepsilon$ on edges → threshold at $\varepsilon$ (sources/6.7810/lec10-structure-learning-contd.pdf#p12).
- **Why not pairwise CI tests:** they condition on everything else and need exponentially many samples (sources/6.7810/lec10-structure-learning-contd.pdf#p1).

Note (errata): rec04 writes the logistic objective as $\arg\min_\beta\sum[Y\log\sigma+(1-Y)\log(1-\sigma)]$ with update $\beta_j\leftarrow\beta_j-\eta\sum_k(Y^{(k)}-\sigma)X_j^{(k)}$. That sum is the log-likelihood, so it should be $\arg\max$ with $+\eta$ (or minimize its negative); as printed it descends the likelihood (sources/6.7810/rec04.pdf#p3).

Note (errata): lec10 eq. (19) defines the sparsity set as $\{\|\theta\|_1\le\sqrt d\|\theta\|_2\}$, which is not convex (lec10 p12 says so itself). rec05 eq. (4) uses the convex relaxation $\{\theta\in[-B,B]^N:\|\theta\|_1\le dB\}$, and Example 10.3 uses $\|\vartheta\|_1\le(d+1)B$ including the field (sources/6.7810/lec10-structure-learning-contd.pdf#p7, sources/6.7810/rec05.pdf#p2).

## Facets

- statement
- derivation
- recognition
- applications
- conditional-log-odds-affine
- partition-function-cancels
- logistic-gradient-residual-times-feature
- conditional-moment-matching
- pm1-to-01-factor-2
- symmetrize-two-estimates
- sparse-row-constraint
- support-is-neighbourhood
- cost-vs-mle

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
