---
id: estimating-equation-asymptotics
title: Asymptotics by Taylor-expanding the estimating equation (MLE, M-estimators)
areas: [6.7810]
prereqs: [score-function-identities, empirical-average-estimators, kl-decomposition]
confusable: [finite-sample-curvature-argument, score-function-identities]
shares_idea: [finite-sample-curvature-argument, score-function-identities, exponential-loss-m-estimator]
sources: [sources/6.7810/lec08-mle-properties.pdf#p1, sources/6.7810/lec08-mle-properties.pdf#p2, sources/6.7810/lec08-mle-properties.pdf#p3, sources/6.7810/lec08-mle-properties.pdf#p4, sources/6.7810/lec10-structure-learning-contd.pdf#p6, sources/6.7810/lec10-structure-learning-contd.pdf#p7, sources/6.7810/rec05.pdf#p2, sources/6.7810/rec05.pdf#p3, sources/6.7810/quiz1-2025-sols.pdf#p3]
---

## Statement

The move: an estimator defined as the minimizer of an average loss $Q_K(\theta)=\frac1K\sum_{k}q(z_k;\theta)$ (MLE: $q=-\log p$) satisfies the **estimating equation** $\nabla Q_K(\hat\theta_K)=0$. To get its large-$K$ behaviour, (i) prove consistency (the population loss $Q=\mathbb E\,q$ has $\theta^*$ as its unique minimizer, and $Q_K\to Q$ uniformly), then (ii) Taylor-expand the estimating equation around $\theta^*$ and solve for the error:
$$0=\nabla Q_K(\theta^*)+H_K(\hat\theta_K-\theta^*)\ \Longrightarrow\ \sqrt K(\hat\theta_K-\theta^*)=-H_K^{-1}\,\sqrt K\,\nabla Q_K(\theta^*),$$
with $H_K$ the Hessian at an intermediate point. The gradient at the truth is an average of mean-zero terms (CLT), the Hessian converges (LLN + consistency), and Slutsky finishes:
$$\boxed{\sqrt K(\hat\theta_K-\theta^*)\xrightarrow{d}\mathcal N\big(0,\ B^{-1}AB^{-1}\big),\qquad A=\mathrm{Cov}\big[\nabla q(z;\theta^*)\big],\ \ B=\mathbb E\big[\nabla^2q(z;\theta^*)\big]}$$
For the MLE, $A=B=I(\theta^*)$ (information identity), so the sandwich collapses to $I(\theta^*)^{-1}$, the Cramér-Rao bound.

Read it as: error $\approx$ (curvature)$^{-1}\times$(noise in the gradient at the truth). Consistency is "the truth is the only population minimizer"; normality is "linearize and apply the CLT".

## Why it works

**Consistency** (lec08 sketch; Amemiya Thm 4.1.1 in lec10). Conditions: $\Theta$ compact, $Q_K\to Q$ uniformly in probability, $Q$ continuous, $Q$ uniquely minimized at $\theta^*$. Then $Q(\hat\theta_K)\le Q_K(\hat\theta_K)+o_p(1)\le Q_K(\theta^*)+o_p(1)\le Q(\theta^*)+o_p(1)$; outside any ball around $\theta^*$, compactness and continuity give $Q\ge Q(\theta^*)+\eta$ for some $\eta>0$, so $\hat\theta_K$ must be inside the ball. For the MLE the identification step is $L(\theta)-L(\theta^*)=-D(p_{\theta^*}\|p_\theta)\le0$ with equality only at $\theta^*$ (identifiability), see [[kl-decomposition]]; for finite $\mathcal X$, uniform convergence comes from $\hat p\to p_{\theta^*}$ uniformly (SLLN).

**Normality** (lec08 steps (4)-(8); Amemiya Thm 4.1.3 in lec10):
1. $\theta^*$ interior + consistency ⇒ $\nabla Q_K(\hat\theta_K)=0$ with probability $\to1$.
2. Mean-value expansion of $\nabla Q_K$ around $\theta^*$ gives the displayed equation.
3. $H_K\to B$: LLN for $\nabla^2Q_K$ plus continuity and consistency (Amemiya condition (e)).
4. $\nabla q(z;\theta^*)$ has mean zero because $\theta^*$ minimizes $Q$ in the interior ($\nabla Q(\theta^*)=0$). For the MLE this is "the score has mean zero" ([[score-function-identities]]). CLT: $\sqrt K\nabla Q_K(\theta^*)\to\mathcal N(0,A)$.
5. Slutsky: $-B^{-1}\mathcal N(0,A)=\mathcal N(0,B^{-1}AB^{-1})$.
6. MLE: $A=\mathrm{Var}[\nabla\log p]=I$ and $B=-\mathbb E[\nabla^2\log p]=I$, so the variance is $I^{-1}$.

Note (errata, minor): lec08 eq. (5) uses one intermediate point for the whole Hessian. For vector $\theta$ the mean value theorem holds row by row (a different point per row); the argument is unchanged because every intermediate point converges to $\theta^*$ (sources/6.7810/lec08-mle-properties.pdf#p3).

## Variants and scaling up

- **Which condition fails?** Boundary truth (e.g. Bernoulli logit with $p^*\in\{0,1\}$, $\theta^*=\pm\infty$), parameter-dependent support, non-identifiability (latent variables, label switching: the population minimizer is not unique), singular $B$.
- **Reparameterization / delta method:** same experiment, different parameter, different variance: $\hat p=\hat p(1)$ has $p^*(1-p^*)$, the logit has $\frac1{p^*(1-p^*)}$ (multiply by the squared derivative of the map).
- **Efficiency comparisons:** surrogate losses ([[partition-function-free-surrogates]]) generally have $A\ne B$, so their sandwich is at least $I^{-1}$ (Cramér-Rao); this is the "statistical price" of avoiding $Z(\theta)$.
- **Finite-sample version** of the same "gradient at truth vs curvature" idea, without the limit: [[finite-sample-curvature-argument]].

## Recognition

- "Is the estimator consistent? What is its asymptotic distribution / variance / a confidence interval?" for an argmax/argmin of an average.
- A covariance of the form $B^{-1}AB^{-1}$, or a request to compare asymptotic variances (MLE vs an M-estimator, two parameterizations).
- A question about which regularity condition is violated (boundary, latent variable, support).

## Applications

- **MLE consistency:** SLLN → uniform convergence of $\ell_K$ → KL gap $-D(p_{\theta^*}\|p_\theta)<0$ off $\theta^*$ → argmax in every neighbourhood (sources/6.7810/lec08-mle-properties.pdf#p1, sources/6.7810/lec08-mle-properties.pdf#p2).
- **MLE asymptotic normality:** first-order condition → Taylor → $H_K\to-I$ → score CLT with variance $I$ → $\mathcal N(0,I^{-1})$ (sources/6.7810/lec08-mle-properties.pdf#p2, sources/6.7810/lec08-mle-properties.pdf#p3, sources/6.7810/lec08-mle-properties.pdf#p4).
- **Bernoulli logit (Examples 8.1-8.2):** score $x-p_\theta(1)$ → $I=p^*(1-p^*)$ → $\sqrt K(\hat\theta-\theta^*)\to\mathcal N(0,\frac1{p^*(1-p^*)})$, large near $p^*\in\{0,1\}$; consistency also directly from continuity of the logit (sources/6.7810/lec08-mle-properties.pdf#p1, sources/6.7810/lec08-mle-properties.pdf#p3).
- **Generic M-estimators (Amemiya 4.1.1, 4.1.3):** both theorems stated and applied to the exponential-loss estimator, with Lemma 10.1 supplying "unique minimizer" (sources/6.7810/lec10-structure-learning-contd.pdf#p6, sources/6.7810/lec10-structure-learning-contd.pdf#p7, sources/6.7810/rec05.pdf#p2, sources/6.7810/rec05.pdf#p3).
- **Exponential-loss sandwich (derived here, not in the notes):** $q=e^{-\theta^T\phi}$, $\nabla q=-\phi e^{-\theta^T\phi}$, $\nabla^2q=\phi\phi^Te^{-\theta^T\phi}$; using $\mathbb E_{p_{\theta^*}}[g\,e^{-\theta^{*T}\phi}]=\mathbb E_U[g]/Z_U(\theta^*)$ gives $B=\mathbb E_U[\phi\phi^T]/Z_U(\theta^*)$ and $A=\mathbb E_U[\phi\phi^Te^{-\theta^{*T}\phi}]/Z_U(\theta^*)$. At $\theta^*=0$, $A=B=\mathbb E_U[\phi\phi^T]=I(0)$, so it matches the MLE there; in general $A\ne B$ ([[exponential-loss-m-estimator]]).
- **Non-identifiability blocks step (i):** with the common cause $x_1$ always erased, two different joints give the same $(x_2,x_3)$ law, so no estimator is consistent (sources/6.7810/quiz1-2025-sols.pdf#p3).

## Facets

- statement
- derivation
- recognition
- applications
- consistency-conditions
- identification-via-kl-gap
- uniform-convergence-step
- taylor-expand-estimating-equation
- gradient-at-truth-mean-zero
- gradient-clt
- hessian-lln-slutsky
- sandwich-covariance
- information-identity-collapses-sandwich
- bernoulli-logit-variance
- failure-modes-boundary-identifiability

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
