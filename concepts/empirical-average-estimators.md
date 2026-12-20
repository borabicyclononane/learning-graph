---
id: empirical-average-estimators
title: Empirical-average estimators and their error analysis
areas: [6.7810, sciml]
prereqs: []
confusable: [moment-matching, change-of-measure]
shares_idea: [moment-matching, change-of-measure, adjustment-backdoor, instrumental-variables, entropy-kl-mi, diffusion-models-pde]
sources: [sources/6.7810/lec06-estimating-parameters.pdf#p2, sources/6.7810/lec06-estimating-parameters.pdf#p3, sources/6.7810/lec06-estimating-parameters.pdf#p4, sources/6.7810/lec06-estimating-parameters.pdf#p5, sources/6.7810/lec06-estimating-parameters.pdf#p8, sources/6.7810/lec17-sampling-monte-carlo.pdf#p2, sources/6.7810/lec17-sampling-monte-carlo.pdf#p3, sources/6.7810/lec17-sampling-monte-carlo.pdf#p4, sources/6.7810/lec05-causal-inference.pdf#p14, sources/6.7810/lec05-causal-inference.pdf#p15]
---

## Statement

The move: when the quantity you want is an expectation $\mathbb E[f(x)]$ (or a continuous function of a few expectations: a ratio, a logit, a covariance ratio), replace each expectation by the average over samples and stop there. Then get the error for free from four facts about an i.i.d. average: linearity, variance adds, a tail bound, a limit theorem. This is the plug-in estimator of lec06 when the samples are data. It is the Monte Carlo estimator of lec17 when you generate the samples yourself.

Core statement. With $z=f(x)\in[-B,B]$, $z^k=f(x^k)$ i.i.d., $\sigma^2=\mathrm{var}[z]$:
$$\boxed{\widehat{\mathbb E[f]}=\frac1K\sum_{k=1}^K f(x^k),\qquad \mathbb E\Big[\tfrac1K\textstyle\sum_k z^k\Big]=\mathbb E[z],\qquad \mathbb E\Big[\big(\tfrac1K\textstyle\sum_k z^k-\mathbb E[z]\big)^2\Big]=\frac{\sigma^2}{K}}$$
and further

- **strongly consistent:** $\frac1K\sum_k z^k\to\mathbb E[z]$ w.p. 1 (SLLN);
- **asymptotically normal:** $\sqrt K\big(\frac1K\sum_k z^k-\mathbb E[z]\big)\xrightarrow{d}\mathcal N(0,\sigma^2)$ (CLT);
- **Chebyshev:** $P(|\hat\mu-\mu|\ge\epsilon)\le\sigma^2/(K\epsilon^2)$;
- **Bernstein (lec06 (12)):** $P\big(|\frac1K\sum_k z^k-\mathbb E[z]|\ge t\big)\le 2\exp\!\big(-\frac{Kt^2}{2\sigma^2+2Bt/3}\big)$.

The vocabulary these answer (lec06 §6.1): unbiased $\mathbb E[\hat\theta_K]=\theta^*$; weakly consistent (in probability) or strongly consistent (a.s.); asymptotically normal $\sqrt K(\hat\theta_K-\theta^*)\xrightarrow d\mathcal N(0,\Sigma)$; and the non-asymptotic forms, a probability bound $P(|\hat\theta_K-\theta^*|>\epsilon)\le\phi(K,\epsilon)$ and an MSE bound $\mathbb E[(\hat\theta_K-\theta^*)^2]\le\psi(K)$.

Read it as: once the target is written as an expectation, the estimator is "average it", and every statistical question about the estimator reduces to $\mathrm{var}[f(x)]$ and $K$. The rate is $1/\sqrt K$ whatever the dimension. The two places it can break are a huge $\mathrm{var}[f]$ and not being able to draw the samples.

## Why it works

Each property is one classical theorem applied to the i.i.d. sequence $z^k$.

- Unbiased: linearity of expectation.
- MSE: independence makes variances add, $\mathrm{var}(\frac1K\sum z^k)=\frac1{K^2}\cdot K\sigma^2$. The estimator is unbiased, so MSE = variance.
- Consistency and normality: SLLN and CLT (lec06 Thms 6.1, 6.2).
- Tail: Bernstein (lec06 Thm 6.3) applied to $X_k=z^k-\mathbb E z$, $V=K\sigma^2$, at deviation $Kt$: $\frac{K^2t^2}{2(K\sigma^2+MKt/3)}=\frac{Kt^2}{2\sigma^2+2Mt/3}$.
- Sample size: Chebyshev or Bernstein, solved for $K$ at the target $\epsilon$ and failure probability.

**Functions of averages.** If $\theta=g(\mathbb E[f_1],\dots,\mathbb E[f_m])$ with $g$ continuous, plug the averages into $g$. Consistency transfers by the continuous mapping theorem (lec08 Ex 8.1: logit of $\hat p(1)$). Ratios such as conditional probabilities $\mathbb E[\mathbb 1_{x_i=x,x_{\pi_i}=x'}]/\mathbb E[\mathbb 1_{x_{\pi_i}=x'}]$ are the main case. They are consistent, but in general not exactly unbiased.

**Why randomize at all (lec17).** A deterministic sum over $\mathcal X^d$ has $|\mathcal X|^d$ terms ($2^d$ for binary). A grid rule with accuracy $\delta$ on $[0,1]^d$ needs $\lfloor 1/\delta\rfloor^d$ points. The average has error $\sqrt{\mathrm{var}(f)/n}$ with no explicit $d$. The catch moves into $\mathrm{var}(f)$, which can grow exponentially in $d$ in the worst case, and into the need for a sampler for $p$.

Note (errata): lec06 applies Bernstein with $M=B$. Strictly, $|z^k-\mathbb E z|\le 2B$, so $M=2B$. This only changes the constant ($2Bt/3\to 4Bt/3$).

## Variants and scaling up

- **Data vs simulation.** Plug-in (lec06): the samples are given data and $\theta^*$ is unknown. Monte Carlo (lec17): $p$ is known but the sum is intractable, and you draw $X_i\sim p$ yourself.
- **Weighted averages.** If you can sample $q$ but not $p$, average $\frac{p}{q}f$ under $q$. This is still an empirical average, so the same variance analysis applies with $\mathrm{var}_q(pf/q)$ ([[change-of-measure]]). With unknown $Z$, use a ratio of two averages (self-normalised, "double Monte Carlo").
- **Dependent samples.** MCMC averages along a chain with stationary law $p$. The estimator is the same, but $K$ must also cover mixing ([[markov-chain-basics]], [[coupling-method]]).
- **Soft counts.** EM's M-step for mixtures and HMMs uses averages weighted by posterior responsibilities ([[em-minorize-maximize]]).
- **When averaging the statistics is the MLE.** In an exponential family, ML = plug-in of the sufficient statistics followed by inverting the mean map ([[moment-matching]]). For fully parametrized categorical or DAG CPDs, the counts are the MLE directly.
- **Lower limit.** No unbiased estimator beats $1/(K I(\theta))$ ([[score-function-identities]]). The Bernoulli sample mean attains it.

## Recognition

- The parameter is a mean, a probability, a conditional probability, a covariance, or a simple function of these: write it as $\mathbb E[\cdot]$ (indicator functions for probabilities) and average.
- Fully observed data with a known DAG: count and divide.
- "Is it unbiased / consistent / what is its MSE / how many samples for accuracy $\epsilon$?" → linearity, $\sigma^2/K$, SLLN/CLT, Chebyshev or Bernstein.
- "Relative accuracy" on a small probability → $\mathrm{var}/\mu^2$ blows up like $1/\mu$. Expect $n\propto 1/\mu^*$.
- A causal or IV formula written in observational probabilities or covariances: estimate each piece by an empirical average.

## Applications

- Bernoulli: $p=\mathbb E[x]$, estimate by the sample mean. MSE $p(1-p)/K$ meets the Cramér–Rao bound, since $I(p)=1/(p(1-p))$ (sources/6.7810/lec06-estimating-parameters.pdf#p4, sources/6.7810/lec06-estimating-parameters.pdf#p7, sources/6.7810/lec06-estimating-parameters.pdf#p8).
- DAG CPDs by counting: $p_{x_i|x_{\pi_i}}(x|x')=\mathbb E[f_{x,x'}]/\mathbb E[g_{x'}]$ with indicators $f_{x,x'}=\mathbb 1_{x_i=x,x_{\pi_i}=x'}$ and $g_{x'}=\mathbb 1_{x_{\pi_i}=x'}$, so $\hat p=\#\{x_i=x,x_{\pi_i}=x'\}/\#\{x_{\pi_i}=x'\}$. This equals the MLE (sources/6.7810/lec06-estimating-parameters.pdf#p8, sources/6.7810/rec03.pdf#p1).
- Midterm P1(a), common cause $x_1\to x_2,x_1\to x_3$ from counts $n_{abc}$: $\hat p_{x_1}(a)=\sum_{b,c}n_{abc}/n$ and $\hat p_{x_2|x_1}(b|a)=\sum_c n_{abc}/\sum_{b',c}n_{ab'c}$ (sources/6.7810/quiz1-2025-sols.pdf#p2). Note (errata): the posted solution writes the denominator as $\sum_{b',c}n_{abc}$. The summation variable must be $b'$ inside $n$.
- Midterm P1(c), random erasures: each pairwise empirical joint can still be averaged over the samples where both coordinates survive. So $\hat I(x_i;x_j)$, and hence Chow–Liu, still works (sources/6.7810/quiz1-2025-sols.pdf#p3).
- Bernoulli logit: $\hat\theta=\ln\frac{\hat p(1)}{1-\hat p(1)}$ is consistent by LLN plus continuity of the logit (sources/6.7810/lec08-mle-properties.pdf#p1, sources/6.7810/lec08-mle-properties.pdf#p2).
- MLE consistency proof sketch: $\hat p\to p_{\theta^*}$ uniformly on finite $\mathcal X$ by SLLN, which gives uniform convergence of $\ell_K\to L$ (sources/6.7810/lec08-mle-properties.pdf#p2).
- Gaussian MLE = sample moments: average $x$ and $xx^\top$, then $\hat\Lambda=\frac1N\sum x_nx_n^\top-\hat\mu\hat\mu^\top$ (sources/6.7810/rec03.pdf#p6).
- Monte Carlo: $\hat\mu_n=\frac1n\sum f(X_i)$, unbiased with variance $\mathrm{var}(f)/n$ (17.2), versus the curse of dimension for sums and quadrature (sources/6.7810/lec17-sampling-monte-carlo.pdf#p1, sources/6.7810/lec17-sampling-monte-carlo.pdf#p2).
- Rare events (Ex 17.1): $p=\mathrm{Ber}(\mu^*)$. Chebyshev gives $P(|\hat\mu-\mu^*|\ge\epsilon\mu^*)\le\frac{1-\mu^*}{\epsilon^2}\frac1{n\mu^*}$, so $n\sim 1/\mu^*$. The fix is importance weighting (sources/6.7810/lec17-sampling-monte-carlo.pdf#p4, sources/6.7810/lec17-sampling-monte-carlo.pdf#p5).
- Graphical-model expectation with unknown $Z$: uniform proposals give the ratio estimate $\frac{\sum e^{F(X_i)}h(X_i)}{\sum e^{F(X_i)}}$ (sources/6.7810/lec17-sampling-monte-carlo.pdf#p5).
- Marginal $p_1(\bar x_1)=\mathbb E_p[\mathbb 1\{X_1=\bar x_1\}]$ estimated from MCMC samples (sources/6.7810/lec19-mcmc-mixing.pdf#p2).
- Randomized trial: $\widehat{\mathrm{ATE}}(a)=\frac{\sum_i y_i\mathbb 1(a_i=a)}{\sum_i\mathbb 1(a_i=a)}\to\sum_{u,y}yP(y|u,a)P(u)$, using $P(u,a)=P(u)P(a)$, so no knowledge of $U$ is needed. $\widehat{\mathrm{CATE}}(a,u)$ averages over samples with $u_i=u,a_i=a$ (sources/6.7810/lec05-causal-inference.pdf#p13, sources/6.7810/lec05-causal-inference.pdf#p14).
- Observational ATE: plug the empirical $P(u)$ and $P(y|u,a)$ into the adjustment formula (sources/6.7810/lec05-causal-inference.pdf#p14).
- Instrumental variables: $\hat\varphi=\widehat{\mathrm{Cov}}[Y,P]/\widehat{\mathrm{Cov}}[A,P]$ from empirical covariances (sources/6.7810/lec05-causal-inference.pdf#p15).
- Empirical entropies and MI from $\hat p_{u,v}$, used in the G-test and Chow–Liu (sources/6.7810/lec09-structure-learning.pdf#p4).
- EM for a GMM: the M-step is weighted plug-in, $\pi_m=\frac1K\sum_k\gamma_{km}$ and $\mu_m=\sum_k\gamma_{km}x^k/\sum_k\gamma_{km}$ (sources/6.7810/lec11-latent-variables-em.pdf#p5, sources/6.7810/lec11-latent-variables-em.pdf#p6).

PDE applications: ensemble statistics as ground truth for chaotic flows.

- **Ensemble mean and standard deviation of perturbed runs** as the reference for chaotic PDE solutions: many simulations from perturbed initial data give empirical estimates of the mean and standard deviation of $\mathcal S(\bar u^*+\delta\bar u)$, to which a generative surrogate's sample statistics are compared (from paper: arXiv:2409.18359 SI Eqs. 58-59; sources/sciml/aise-slides/AISE25Lect11.pdf#p15-p16; [[diffusion-models-pde]]).

## Facets

- statement
- derivation
- recognition
- applications
- estimator-property-vocabulary
- unbiasedness-by-linearity
- mse-var-over-k
- slln-clt-consistency-normality
- bernstein-tail-bound
- chebyshev-sample-size
- functions-of-averages-continuous-mapping
- dag-cpd-by-counting
- curse-of-dimension-quadrature
- rare-event-relative-error
- self-normalised-ratio-estimate
- randomized-ate-estimator
- iv-covariance-ratio-plug-in
- ensemble-statistics-pde-ground-truth

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
