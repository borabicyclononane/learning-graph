---
id: score-function-identities
title: Score-function and log-partition identities (incl. Cramér-Rao)
areas: [6.7810]
prereqs: [exponential-family]
confusable: [integration-by-parts-trick, tweedie-denoising]
shares_idea: [moment-matching, estimating-equation-asymptotics, finite-sample-curvature-argument, nodewise-logistic-regression-ising]
sources: [sources/6.7810/lec06-estimating-parameters.pdf#p5, sources/6.7810/lec06-estimating-parameters.pdf#p6, sources/6.7810/lec06-estimating-parameters.pdf#p7, sources/6.7810/lec07-maximum-likelihood.pdf#p5, sources/6.7810/lec08-mle-properties.pdf#p1, sources/6.7810/lec08-mle-properties.pdf#p3, sources/6.7810/lec08-mle-properties.pdf#p4, sources/6.7810/lec08-mle-properties.pdf#p5]
---

## Statement

The move: take an identity in $\theta$ that holds for every parameter value, such as $\sum_x p(x;\theta)=1$, $\mathbb E_\theta[\hat\theta]=\theta$ or $Z(\theta)=\sum_x e^{\theta^\top f(x)}$. Differentiate it under the sum, then rewrite $\partial_\theta p=p\,\partial_\theta\ln p$ so the result is an expectation of the **score** $s_\theta(x)=\nabla_\theta\ln p(x;\theta)$. You get "free" moment identities. These identities power the Cramér–Rao bound, moment matching, concavity of exponential-family likelihoods and the CLT step of MLE asymptotics.

The identities:
$$\boxed{\mathbb E_\theta[\nabla_\theta\ln p(x;\theta)]=0,\qquad \nabla_\theta\log Z(\theta)=\mathbb E_\theta[f(x)],\qquad \nabla^2_\theta\log Z(\theta)=\mathrm{Cov}_\theta(f(x))\succeq0}$$
$$\mathrm{var}_\theta[\nabla_\theta\ln p]=-\mathbb E_\theta[\nabla^2_\theta\ln p]=I(\theta)\quad\text{(information identity)},\qquad \mathbb E_\theta\big[\hat\theta(x)\,\partial_\theta\ln p(x;\theta)\big]=1\ \text{ for unbiased }\hat\theta.$$
For an exponential family, $s_\theta(x)=f(x)-\mathbb E_\theta[f]$ and $I(\theta)=\mathrm{Cov}_\theta(f)$.

**Cramér–Rao (lec06 Thm 6.4).** For any unbiased $\hat\theta$ from $K$ i.i.d. samples, $\mathrm{var}[\hat\theta]\ge\frac1{K\,I(\theta^*)}$, with $I(\theta)=\mathbb E[(\partial_\theta\ln p(x;\theta))^2]$.

Read it as: the score is a mean-zero random variable whose variance is the Fisher information, i.e. how sharply the data respond to a change in $\theta$. For exponential families it is "statistic minus its model mean", so derivatives of $\log Z$ are moments of $f$, and the log-likelihood gradient is "data moments minus model moments".

## Why it works

1. **Score has mean zero.** $\sum_x p(x;\theta)=1$ for all $\theta$ ⇒ $\sum_x\partial_\theta p=0$ ⇒ $\sum_x p\,\partial_\theta\ln p=0$.
2. **Unbiasedness gives covariance one.** $\sum_x\hat\theta(x)p(x;\theta)=\theta$ ⇒ $\sum_x\hat\theta\,\partial_\theta p=1$ ⇒ $\mathbb E[\hat\theta\,s_\theta]=1$. Since $\mathbb E[s_\theta]=0$, $\mathrm{Cov}(\hat\theta,s_\theta)=1$.
3. **Cramér–Rao.** Set $U=\hat\theta-\theta$ and $V=s_\theta$. Then $\mathbb E[UV]=1$, $\mathbb E[U^2]=\mathrm{var}[\hat\theta]$ and $\mathbb E[V^2]=I(\theta)$. Cauchy–Schwarz gives $1\le\mathrm{var}[\hat\theta]\,I(\theta)$. With $K$ i.i.d. samples the score is a sum of $K$ independent mean-zero scores, so the information is $K\,I(\theta)$. Equality holds iff $\hat\theta-\theta$ is a ($\theta$-dependent) multiple of the score.
4. **Log-partition derivatives.** $\partial_{\theta_s}\log Z=\frac1Z\sum_x f_s(x)e^{\theta^\top f(x)}=\mathbb E_\theta[f_s]$. Differentiating $\mathbb E_\theta[f_s]=\sum_x f_s\,p_\theta$ again, with $\partial_{\theta_t}p_\theta=p_\theta(f_t-\mathbb E_\theta f_t)$, gives $\mathrm{Cov}_\theta(f_s,f_t)$.
5. **Information identity.** Differentiate $\mathbb E_\theta[s_\theta]=0$ once more: $\sum_x(\nabla s_\theta)p+\sum_x s_\theta s_\theta^\top p=0$, i.e. $-\mathbb E[\nabla^2\ln p]=\mathbb E[ss^\top]=\mathrm{var}(s)$.

The only analytic assumption is that differentiation and summation commute. This is automatic for finite $\mathcal X$, and the "regularity" hypothesis covers it otherwise.

Note (errata/notation): lec06 defines $I(\theta)=\mathbb E[(\partial\ln p)^2]$, while lec08 defines $I(\theta)=-\mathbb E[\nabla^2\ln p]$. Step 5 shows they agree under regularity.

## Variants and scaling up

- **Multivariate Cramér–Rao:** $\mathrm{cov}[\hat\theta]\succeq(K\,I(\theta))^{-1}$.
- **Reparametrization:** $I$ depends on the coordinates. For Bernoulli, $I(p)=\frac1{p(1-p)}$ in the mean parameter and $I(\theta)=p(1-p)$ in log-odds (chain rule: $I_\theta=I_p\,(dp/d\theta)^2$ with $dp/d\theta=p(1-p)$).
- **Conditional exponential families:** for $p(y|z;w)\propto e^{y\,w^\top z}$ (logistic), the score is $z\,(y-p(1|z;w))$. The same "observed minus expected" form holds, and no global $Z$ is needed ([[nodewise-logistic-regression-ising]]).
- **Strict concavity.** $\nabla^2\ell=-\mathrm{Cov}_\theta(f)$ is negative definite iff the family is minimal (no affine relation among the $f_s$). So the MLE is unique when it exists ([[moment-matching]]).
- **Asymptotic efficiency.** The MLE attains Cramér–Rao in the limit, $\sqrt K(\hat\theta-\theta^*)\to\mathcal N(0,I^{-1})$ ([[estimating-equation-asymptotics]]). Biased estimators can beat the bound in MSE.
- **Do not confuse** the parameter score $\nabla_\theta\ln p$ with the Stein score $\nabla_x\ln p$ of lec21–23. The Stein score kills $Z$ because it is a derivative in $x$. Its "mean zero" identity comes from integration by parts in $x$, not from differentiating in $\theta$ ([[integration-by-parts-trick]], [[tweedie-denoising]]).

## Recognition

- "Lower bound on the variance/MSE of any unbiased estimator", or "is this estimator efficient?": Cramér–Rao, so compute $I$.
- "Compute the gradient/Hessian of the log-likelihood" of an $\exp(\theta^\top f)$ model: $\nabla\log Z=\mathbb E_\theta f$ and $\nabla^2\log Z=\mathrm{Cov}_\theta f$.
- "Show the log-likelihood is concave": the Hessian is minus a covariance.
- An asymptotic-variance question about an MLE: the score CLT has covariance $I(\theta^*)$ and the Hessian tends to $-I(\theta^*)$.
- A derivation that says "differentiate the normalization" or "differentiate $\mathbb E_\theta[\hat\theta]=\theta$".

## Applications

- **Cramér–Rao bound:** score mean zero (17), $\mathbb E[\hat\theta s]=1$ (20), Cauchy–Schwarz (23), information additive over $K$ samples, so $\mathrm{var}\ge1/(KI)$ (sources/6.7810/lec06-estimating-parameters.pdf#p5, sources/6.7810/lec06-estimating-parameters.pdf#p6, sources/6.7810/lec06-estimating-parameters.pdf#p7).
- **Bernoulli, mean parameter:** $p(x;p)=p(2x-1)+1-x$, score $\frac{2x-1}{p(2x-1)+1-x}$, $I(p)=\frac1p+\frac1{1-p}=\frac1{p(1-p)}$. So the sample mean (MSE $p(1-p)/K$) is optimal among unbiased estimators (sources/6.7810/lec06-estimating-parameters.pdf#p7, sources/6.7810/lec06-estimating-parameters.pdf#p8).
- **Bernoulli logit:** score $x-p_\theta(1)$, $I(\theta)=p_\theta(1)(1-p_\theta(1))$, so $\sqrt K(\hat\theta-\theta^*)\to\mathcal N\big(0,\frac1{p^*(1-p^*)}\big)$. Log-odds are noisy when $p^*$ is near 0 or 1 (sources/6.7810/lec08-mle-properties.pdf#p3).
- **MLE asymptotic normality, CLT step:** $\sqrt K\nabla\ell_K(\theta^*)=\frac1{\sqrt K}\sum_k s_{\theta^*}(x^k)\to\mathcal N(0,I)$ because the score has mean zero and variance $I$. The Hessian satisfies $H_K\to-I$ by the information identity. Slutsky then gives $\mathcal N(0,I^{-1})$ ([[estimating-equation-asymptotics]]) (sources/6.7810/lec08-mle-properties.pdf#p3, sources/6.7810/lec08-mle-properties.pdf#p4).
- **Moment matching:** $\nabla_\theta\ell=\mathbb E_{\hat p}[f]-\nabla\log Z=\mathbb E_{\hat p}[f]-\mathbb E_\theta[f]$, and concavity follows from $\nabla^2\log Z=\mathrm{Cov}\succeq0$ (sources/6.7810/lec07-maximum-likelihood.pdf#p5, sources/6.7810/lec08-mle-properties.pdf#p5).
- **Gradient ascent for the MLE needs marginals:** each step needs $\mathbb E_{\theta^t}[f_s]$. For the 4-cycle Ising model, $\partial_{\theta_{ij}}\ell=\mathbb E_{\hat p}[X_iX_j]-\mathbb E_\theta[X_iX_j]$ costs $O(2^n)$ by brute force (sources/6.7810/lec08-mle-properties.pdf#p4, sources/6.7810/rec04.pdf#p2).
- **Practice P2(a)(ii)–(iii):** two-statistic model on the $3\times3$ grid. $\nabla\log Z=(\mathbb E_\theta\phi_1,\mathbb E_\theta\phi_2)$, so the zero-gradient conditions are moment matching. The gradient needs node and edge marginals via junction tree, at cost $M^4$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p6, sources/6.7810/quiz1-2025-practice-sols.pdf#p7).
- **Practice P3(a)(ii), Solution 2:** $\partial_\beta\ell=-1000\,\partial_\beta\log Z+440=-1000\,p(1,1)+440$, so $p^*(1,1)=0.44$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p11).
- **Logistic regression gradient:** $\partial_{w_l}\ell=\frac1K\sum_k z^k_l\big(y^k-p_{y|z}(1|z^k;w)\big)$ (sources/6.7810/rec04.pdf#p7).

## Facets

- statement
- derivation
- recognition
- applications
- score-mean-zero
- unbiased-covariance-one
- cramer-rao-cauchy-schwarz
- fisher-information-additivity
- grad-log-partition-is-mean
- hessian-log-partition-is-covariance
- information-identity-hessian-form
- expfam-score-statistic-minus-mean
- reparametrization-of-fisher-information
- bernoulli-fisher-information
- parameter-score-vs-stein-score

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
