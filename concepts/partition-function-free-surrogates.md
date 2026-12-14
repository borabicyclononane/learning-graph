---
id: partition-function-free-surrogates
title: Avoiding the partition function: conditionals and score-based surrogates
areas: [6.7810]
prereqs: [exponential-family, markov-properties-equivalence, kl-decomposition]
confusable: [moment-matching, variational-representation-logz]
shares_idea: [nodewise-logistic-regression-ising, exponential-loss-m-estimator, gibbs-sampling, metropolis-hastings, integration-by-parts-trick]
sources: [sources/6.7810/lec08-mle-properties.pdf#p5, sources/6.7810/lec08-mle-properties.pdf#p6, sources/6.7810/lec10-structure-learning-contd.pdf#p2, sources/6.7810/lec10-structure-learning-contd.pdf#p3, sources/6.7810/lec10-structure-learning-contd.pdf#p4, sources/6.7810/lec10-structure-learning-contd.pdf#p5, sources/6.7810/rec04.pdf#p2, sources/6.7810/rec04.pdf#p3, sources/6.7810/lec18-mcmc-algorithms.pdf#p3, sources/6.7810/lec18-mcmc-algorithms.pdf#p4, sources/6.7810/lec18-mcmc-algorithms.pdf#p7, sources/6.7810/lec22-score-matching.pdf#p1, sources/6.7810/lec22-score-matching.pdf#p3]
---

## Statement

The move: when $p_\theta(x)=\tilde p_\theta(x)/Z(\theta)$ and $Z(\theta)$ (or its gradient, the moments $\mathbb E_\theta[f]$) is intractable, **replace the quantity you need by one in which $Z$ cancels**, then check that the replacement still points at the truth (its population optimum is $\theta^*$). $Z$ cancels in exactly three kinds of objects:
- **ratios** $p_\theta(x)/p_\theta(x')$, hence **single-node conditionals**, which are also local by the Markov property;
- **reweightings** that turn the population objective into a KL to a known reference (the exponential loss);
- **$x$-derivatives** of $\log p_\theta$ (the Stein score $\nabla_x\log p_\theta=\nabla_x\log\tilde p_\theta$).

Core identities (exponential family $\tilde p_\theta=e^{\theta^Tf(x)}$):
$$\boxed{p_\theta(x_i\mid x_{V\setminus i})=\frac{e^{\theta^Tf(x)}}{\sum_{x_i'}e^{\theta^Tf(x_i',x_{V\setminus i})}},\qquad \frac{p_\theta(x)}{p_\theta(x')}=e^{\theta^T(f(x)-f(x'))},\qquad \nabla_x\log p_\theta(x)=\nabla_x\big(\theta^Tf(x)\big)}$$
The first sum runs over $|\mathcal X|$ values of one variable instead of $|\mathcal X|^N$ configurations, and only factors touching $x_i$ survive.

Read it as: never normalize globally; work with local or relative quantities, and prove separately that the surrogate is still consistent. The price is usually some statistical efficiency (a sandwich variance above $I^{-1}$).

## Why it works

**Why MLE needs $Z$.** $\nabla_\theta\ell=\mathbb E_{\hat p}[f]-\mathbb E_\theta[f]$: every gradient step is a marginalization, $O(2^N)$ for an Ising model by brute force. As $K\to\infty$, MLE is the map from moments $\mu(\theta^*)$ to $\theta^*$, which no efficient algorithm can compute for general bounded-degree models (Bresler-Gamarnik-Shah). So an efficient estimator must use more of the data than its moments.

**Cancellation.** In $p_\theta(x_i|x_{V\setminus i})=p_\theta(x)/\sum_{x_i'}p_\theta(x_i',x_{V\setminus i})$ the $1/Z$ and every factor not containing $x_i$ appear in numerator and denominator. By the local Markov property only $x_{N(i)}$ remains.

**Identification, case by case.**
- *Conditional likelihood:* $\mathbb E_{p^*}[\log p_\theta(x_i|x_{V\setminus i})]=\text{const}-\mathbb E_{x_{V\setminus i}}\big[D\big(p^*(\cdot|x_{V\setminus i})\,\|\,p_\theta(\cdot|x_{V\setminus i})\big)\big]$, maximized at $\theta^*$ ([[kl-decomposition]]). Summing over $i$ is the pseudo-likelihood.
- *Exponential loss:* $\mathbb E_{p^*}[e^{-\theta^T\tilde f}]$ has the same minimizers as $D(U\|p_{\theta^*-\theta})$ (Lemma 10.1), zero exactly at $\theta=\theta^*$ ([[exponential-loss-m-estimator]]).
- *Score matching:* the Fisher divergence $D_F(p^*\|q)=\frac12\|s_{p^*}-s_q\|^2_{L^2(p^*)}$ is zero iff $q=p^*$; integration by parts removes the unknown $s_{p^*}$ ([[integration-by-parts-trick]]).
- *Sampling:* Gibbs resamples from exact single-site conditionals (detailed balance), MH accepts with a ratio $\frac{\tilde p(j)Q_{ji}}{\tilde p(i)Q_{ij}}$; both are $Z$-free.

## Variants and scaling up

- **Nodewise logistic regression** (binary pairwise model): conditional log-odds are affine in the neighbours ([[nodewise-logistic-regression-ising]]).
- **Exponential loss / interaction screening:** one convex loss with a cheap gradient, $O(KS)$ per step ([[exponential-loss-m-estimator]]).
- **Direct score matching** for continuous $x$: minimize $\frac1n\sum_i(\|s_q(X_i)\|^2+2\nabla\!\cdot s_q(X_i))$; needs second derivatives, which motivates denoising score matching ([[tweedie-denoising]]).
- **Samplers** ([[gibbs-sampling]], [[metropolis-hastings]]): the same cancellation, used for sampling instead of learning.
- Contrast: [[variational-representation-logz]] approximates $\log Z$ rather than avoiding it.

## Recognition

- An MRF/Ising/exponential-family learning question with "the partition function is intractable" or "MLE needs marginals at every step".
- "Each node given the rest" or "pseudo-likelihood" in the question.
- A density known only up to normalization, and you need to learn it (score matching) or sample it (MCMC).
- "Why can't we just do MLE?" Answer: the gradient needs $\mathbb E_\theta[f]$, a marginalization; moments-to-parameters is hard in general.

## Applications

- **MLE gradient is a marginalization:** $\theta^{t+1}_s=\theta^t_s+\alpha^t(\mathbb E_{\hat p}[f_s]-\mathbb E_{\theta^t}[f_s])$ (sources/6.7810/lec08-mle-properties.pdf#p5); for the 4-cycle, $O(2^n)$ per step, $2^{100}\approx10^{30}$ for $n=100$ (sources/6.7810/rec04.pdf#p2).
- **Ising node conditional → logistic:** local Markov → only $\theta_{ii}x_i+\sum_{j\in N(i)}\theta_{ij}x_ix_j$ survives → log-odds $\theta_{ii}+\sum_j\theta_{ij}x_j$ (sources/6.7810/lec08-mle-properties.pdf#p6).
- **rec04 Ex. 2.1:** product of conditionals (8), each normalized over $\{-1,+1\}$ → 4 logistic regressions → $\hat\theta\approx0.25$, cost $O(n)$ vs $O(2^n)$ (sources/6.7810/rec04.pdf#p2, sources/6.7810/rec04.pdf#p3).
- **Hardness of MLE and the exponential loss:** BGS hardness → estimator (7) with centred statistics → Lemma 10.1 → convex, projected gradient (sources/6.7810/lec10-structure-learning-contd.pdf#p2, sources/6.7810/lec10-structure-learning-contd.pdf#p3, sources/6.7810/lec10-structure-learning-contd.pdf#p4, sources/6.7810/lec10-structure-learning-contd.pdf#p5).
- **Gibbs conditional:** split maximal cliques into those containing $k$ and the rest → the rest and $1/Z$ cancel → $p(x_k|x_{V\setminus k})\propto\prod_{C\ni k}\psi_C$ (sources/6.7810/lec18-mcmc-algorithms.pdf#p3, sources/6.7810/lec18-mcmc-algorithms.pdf#p4).
- **MH acceptance ratio:** $Z$ cancels in $p(j)/p(i)$ (sources/6.7810/lec18-mcmc-algorithms.pdf#p7).
- **Score matching:** want $\nabla\log p^*$ from samples to run Langevin; $\nabla_x\log q$ ignores $q$'s normalizer (sources/6.7810/lec22-score-matching.pdf#p1, sources/6.7810/lec22-score-matching.pdf#p3).
- **Worked example (not in the notes):** $q=\mathcal N(\mu,1/\tau)$ in 1D: $s_q=-\tau(x-\mu)$, $s_q'=-\tau$, so $\hat R_n=\frac1n\sum_i(\tau^2(X_i-\mu)^2-2\tau)$ → $\hat\mu=\bar X$, $1/\hat\tau=\frac1n\sum(X_i-\bar X)^2$, the MLE, obtained without the normalizer.

## Facets

- statement
- derivation
- recognition
- applications
- mle-gradient-needs-marginals
- moments-to-parameters-hard
- z-cancels-in-conditionals
- z-cancels-in-ratios
- z-free-stein-score
- surrogate-identification-check
- pseudo-likelihood-consistency-via-kl
- statistical-price-of-surrogates

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
