---
id: kl-decomposition
title: KL decomposition: read off optimizer and gap
areas: [6.7810]
prereqs: [entropy-kl-mi]
confusable: [lagrangian-derivation]
shares_idea: [variational-representation-logz, naive-mean-field, em-minorize-maximize, exponential-loss-m-estimator, likelihood-as-mutual-information, estimating-equation-asymptotics, moment-matching]
sources: [sources/6.7810/lec07-maximum-likelihood.pdf#p4, sources/6.7810/lec08-mle-properties.pdf#p2, sources/6.7810/lec15-variational-mean-field.pdf#p1, sources/6.7810/lec15-variational-mean-field.pdf#p2, sources/6.7810/rec09.pdf#p1, sources/6.7810/lec11-latent-variables-em.pdf#p3, sources/6.7810/lec10-structure-learning-contd.pdf#p4, sources/6.7810/lec10-structure-learning-contd.pdf#p5, sources/6.7810/lec09-structure-learning.pdf#p3]
---

## Statement

The move: faced with an objective that averages a log-probability, $\mathbb E_q[\ln(\text{something})]$, rewrite it as
$$\text{objective}=(\text{term free of the variable})-D(\cdot\,\|\,\cdot).$$
Then use $D\ge0$, with equality iff the two arguments are equal, to read off three things at once:
- the optimizer: whatever makes the KL zero, or the KL projection if that is out of reach;
- the optimal value: the constant;
- the gap at any other point: exactly the KL.

This one move gives ML = empirical distribution matching, the Gibbs variational principle, the EM E-step, MLE consistency and the identification lemma of the exponential-loss estimator.

The two template identities, for any distribution $q$ and $p(x)=\tilde p(x)/Z$ with $\tilde p=e^{F}$:
$$\boxed{\mathbb E_q[\ln\tilde p(x)]+H(q)=\ln Z-D(q\,\|\,p),\qquad \mathbb E_{\hat p}[\ln p_\theta(x)]=-H(\hat p)-D(\hat p\,\|\,p_\theta).}$$

Read it as: "energy + entropy" never exceeds $\ln Z$, and it falls short by exactly $D(q\|p)$. "Average log-likelihood" never exceeds $-H(\hat p)$, and it falls short by $D(\hat p\|p_\theta)$. Whenever you see one of these shapes, the answer to "what maximizes it and by how much does a given choice lose" is a KL statement.

## Why it works

Both identities are one line. Insert $\ln q-\ln q$ (or $\ln\hat p-\ln\hat p$) and regroup:
$$\mathbb E_q[\ln\tilde p]+H(q)=\mathbb E_q\Big[\ln\frac{\tilde p}{q}\Big]=\mathbb E_q\Big[\ln\frac{p}{q}\Big]+\ln Z=-D(q\|p)+\ln Z,$$
$$\mathbb E_{\hat p}[\ln p_\theta]=\mathbb E_{\hat p}[\ln\hat p]-\mathbb E_{\hat p}\Big[\ln\frac{\hat p}{p_\theta}\Big]=-H(\hat p)-D(\hat p\|p_\theta).$$
Then $D\ge0$ with equality iff the arguments are equal (Gibbs' inequality, by Jensen on $-\ln$, see [[entropy-kl-mi]]) finishes the job. No calculus or multipliers are needed, and the conclusion is global, not just stationarity.

Two bookkeeping rules make the move reliable.
1. **Which slot holds the variable.** ML has the data $\hat p$ fixed in the *first* slot and optimizes the model in the second, $D(\hat p\|p_\theta)$. Variational methods optimize the *first* slot with the target $p$ fixed in the second, $D(q\|p)$. These are not interchangeable.
2. **Restricting the variable gives a projection, not equality.** Over a restricted family, $\arg\max=\arg\min_{\text{family}}D$, and the optimal value is a bound, short of the constant by $\min D$.

## Variants and scaling up

- **Conditional version (EM).** For latent $x$ and observed $y$: $\ell(\theta)=\ln p_y(y;\theta)=\sum_x q(x|y)\ln\frac{p_{x,y}(x,y;\theta)}{q(x|y)}+D\big(q(\cdot|y)\,\|\,p_{x|y}(\cdot|y;\theta)\big)$. The ELBO is the first term, and the gap is a posterior KL.
- **Population version.** $\mathbb E_{\theta^*}[\ln p_\theta]-\mathbb E_{\theta^*}[\ln p_{\theta^*}]=-D(p_{\theta^*}\|p_\theta)$, so the true parameter maximizes the expected log-likelihood. Identifiability makes it the unique maximizer.
- **Max-entropy version.** For $q$ satisfying $\mathbb E_q[f]=\mu=\mathbb E_{\theta}[f]$: $H(q)=\ln Z(\theta)-\theta^\top\mu-D(q\|p_\theta)$. So $p_\theta$ is the maximum-entropy distribution with those moments, the dual face of [[moment-matching]].
- **MI version.** $H(u|v)=H(u)-D(p_{u,v}\|p_up_v)$: MI is itself a KL ([[entropy-kl-mi]]), so likelihood-score differences become $K\hat I\ge0$ ([[likelihood-as-mutual-information]]).
- **Reweighting version (lec10).** For a loss of the form $\mathbb E_{p^*}[e^{-\theta^\top\tilde f}]$, absorb the weight into a tilted distribution and the log-loss becomes $D(U\|p_{\theta^*-\theta})$ + const.
- Alternative route: a [[lagrangian-derivation]] gives the same optimizers (e.g. $q\propto e^F$) but only as stationary points. The KL route proves global optimality and gives the gap.

## Recognition

- An objective $\sum_x(\text{distribution})(x)\ln(\cdot)$ to be maximized over a distribution or a parameter: try to complete it to a KL.
- "Show that ... $\le\ln Z$" or "what is the gap / when is the bound tight": write $-D(q\|p)$.
- "Why does EM's E-step use the posterior": the gap is $D(q\|p_{x|y})$.
- "Why is ML consistent / why is $\theta^*$ the population maximizer": $-D(p_{\theta^*}\|p_\theta)\le0$.
- "Show the MLE matches the empirical distribution" or "fully parametrized ⇒ $\hat\theta=\hat p$": KL is zero when achievable.
- A difference of two maximized log-likelihoods for nested graphs → a KL between the empirical joint and the product, i.e. $\hat I\ge0$.

## Applications

- **ML = empirical distribution matching:** $\ell(\theta)=-H(\hat p)-D(\hat p\|p_\theta)$, so $\hat\theta^{ML}\in\arg\min_\theta D(\hat p\|p_\theta)$. In the fully parametrized case the KL can be zero, so $\hat\theta=\hat p$ (categorical, DAG CPDs) (sources/6.7810/lec07-maximum-likelihood.pdf#p3, sources/6.7810/lec07-maximum-likelihood.pdf#p4, sources/6.7810/rec03.pdf#p1).
- **MLE consistency:** $L(\theta)-L(\theta^*)=-D(p_{\theta^*}\|p_\theta)\le0$, with equality only at $\theta^*$ by identifiability. Combined with uniform convergence $\ell_K\to L$, the empirical maximizer is eventually near $\theta^*$ (sources/6.7810/lec08-mle-properties.pdf#p2).
- **Gibbs variational principle:** $\mathbb E_q[F]+H(q)=\ln Z-D(q\|p)$, so $\ln Z=\max_q\{\mathbb E_qF+H(q)\}$, attained uniquely at $q=p$ ([[variational-representation-logz]]) (sources/6.7810/lec15-variational-mean-field.pdf#p1, sources/6.7810/lec15-variational-mean-field.pdf#p2).
- **Best bound in a family = reverse-KL projection:** $\arg\max_{q\in\tilde{\mathcal Q}}L(q)=\arg\min_{q\in\tilde{\mathcal Q}}D(q\|p)$. This is why maximizing the mean-field bound also gives an approximate distribution ([[naive-mean-field]]) (sources/6.7810/rec09.pdf#p1, sources/6.7810/lec15-variational-mean-field.pdf#p4).
- **EM E-step:** plugging in $q=p_{x|y}(\cdot|y;\hat\theta^{(l)})$ makes the ratio $p_{x,y}/q=p_y(y;\hat\theta^{(l)})$, so the bound equals $\ell(\hat\theta^{(l)})$ (gap $D=0$), hence it is maximal. The monotonicity chain follows ([[em-minorize-maximize]]) (sources/6.7810/lec11-latent-variables-em.pdf#p3, sources/6.7810/rec07.pdf#p9).
- **Exponential-loss identification (Lemma 10.1):** with centred statistics, $p_{\theta^*-\theta}=p_{\theta^*}e^{-\theta^\top f}/L(\theta)$, so $D(U\|p_{\theta^*-\theta})=\text{const}+\ln L(\theta)$. The population loss is minimized where the KL is $0$, i.e. $\theta=\theta^*$ by minimality ([[exponential-loss-m-estimator]]) (sources/6.7810/lec10-structure-learning-contd.pdf#p4, sources/6.7810/lec10-structure-learning-contd.pdf#p5).
- **Conditional entropy and MI:** $H(u|v)=H(u)-D(p_{u,v}\|p_up_v)$ defines $I(u;v)$ and gives $I\ge0$, $=0$ iff independent (sources/6.7810/lec09-structure-learning.pdf#p3).
- **G-statistic / likelihood ratio:** $G=2K\,D(\hat p_{x_1,x_2}\|\hat p_{x_1}\hat p_{x_2})=2K\hat I$ (sources/6.7810/lec09-structure-learning.pdf#p2, sources/6.7810/lec09-structure-learning.pdf#p4).
- **Practice P4(c):** $\ell(G_2)-\ell(\tilde G)=N\hat I^s(x,z)\ge0$, so the likelihood score always prefers the bigger graph (sources/6.7810/quiz1-2025-practice-sols.pdf#p16).
- **Max-entropy face of ML:** midterm P2(d) (the Ising model is the max-entropy distribution with given $\mu_1,\mu_2,\mu_{12}$) and practice P3(a)(ii) Solution 1′ (the leftover degree of freedom is fixed by max entropy: $p^*(0,1)=p^*(1,0)=0.1$) (sources/6.7810/quiz1-2025-sols.pdf#p4, sources/6.7810/quiz1-2025-practice-sols.pdf#p10).

## Facets

- statement
- derivation
- recognition
- applications
- energy-plus-entropy-identity
- loglik-equals-minus-entropy-minus-kl
- kl-zero-iff-equal-reads-optimizer
- which-slot-ml-vs-variational
- restricted-family-kl-projection
- em-gap-posterior-kl
- population-loglik-gap-consistency
- max-entropy-dual
- exp-loss-kl-to-uniform
- likelihood-difference-is-mi

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
