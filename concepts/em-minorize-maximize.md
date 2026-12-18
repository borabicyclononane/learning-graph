---
id: em-minorize-maximize
title: EM as minorize-maximize (incl. Baum-Welch)
areas: [6.7810]
prereqs: [kl-decomposition, entropy-kl-mi, inference-tasks-marginals-map, lagrangian-derivation]
confusable: [variational-representation-logz, forward-backward-chains]
shares_idea: [variational-representation-logz, kl-decomposition, moment-matching, forward-backward-chains, naive-mean-field]
sources: [sources/6.7810/lec11-latent-variables-em.pdf#p1, sources/6.7810/lec11-latent-variables-em.pdf#p2, sources/6.7810/lec11-latent-variables-em.pdf#p3, sources/6.7810/lec11-latent-variables-em.pdf#p4, sources/6.7810/lec11-latent-variables-em.pdf#p5, sources/6.7810/lec11-latent-variables-em.pdf#p6, sources/6.7810/lec11-latent-variables-em.pdf#p7, sources/6.7810/lec11-latent-variables-em.pdf#p8, sources/6.7810/lec11-latent-variables-em.pdf#p9, sources/6.7810/rec06.pdf#p1, sources/6.7810/rec06.pdf#p2, sources/6.7810/rec06.pdf#p3, sources/6.7810/quiz1-2025-sols.pdf#p3, sources/6.7810/quiz1-2025-sols.pdf#p6, sources/6.7810/quiz1-2025-sols.pdf#p8, sources/6.7810/quiz1-2025-sols.pdf#p9, sources/6.7810/quiz1-2025-practice-sols.pdf#p7, sources/6.7810/quiz1-2025-practice-sols.pdf#p8]
---

## Statement

The move: when the objective is a **log of a sum** (here the incomplete-data log-likelihood $\ell(\theta)=\ln\sum_xp_{x,y}(x,y;\theta)$, with $x$ latent), introduce an auxiliary distribution $q(\cdot|y)$ and use Jensen to get a **sum of logs** that lower-bounds it and is tight at the current point. Maximize the bound, re-tighten, repeat. Each step can only increase $\ell$, and each maximization is as easy as complete-data ML.

Core identity. For any $q(\cdot|y)$ not depending on $\theta$,
$$\boxed{\ell(\theta)=\underbrace{\sum_xq(x|y)\ln\frac{p_{x,y}(x,y;\theta)}{q(x|y)}}_{\ell_{q}(\theta)}+D\big(q(\cdot|y)\,\big\|\,p_{x|y}(\cdot|y;\theta)\big)\ \ge\ \ell_q(\theta)}$$
**EM**, from $\hat\theta^{(0)}$:
- E-step: $q^{(l+1)}=\arg\max_q\ell_q(\hat\theta^{(l)})=p_{x|y}(\cdot|y;\hat\theta^{(l)})$ (makes the bound tight);
- M-step: $\hat\theta^{(l+1)}\in\arg\max_\theta\ell_{q^{(l+1)}}(\theta)$,

in one line $\hat\theta^{(l+1)}\in\arg\max_\theta\ \mathbb E_{p_{x|y}(\cdot|y;\hat\theta^{(l)})}\big[\ln p_{x,y}(x,y;\theta)\big]$ (lec11 eq. (9)). The likelihood sequence is nondecreasing and reaches a local maximum (stated without proof); convergence is exponentially fast but can be slow with many latents (fast first iterations; switch to gradient ascent later).

Read it as: guess the missing data softly with the current parameters (the posterior), solve the easy complete-data ML problem with those soft guesses, repeat.

## Why it works

1. **Minorize (Jensen).** $\ell(\theta)=\ln\mathbb E_q\big[\frac{p_{x,y}}{q}\big]\ge\mathbb E_q\big[\ln\frac{p_{x,y}}q\big]$ since $\ln$ is concave. Writing $p_{x,y}=p_{x|y}p_y$ shows the gap is exactly $D(q\|p_{x|y}(\cdot|y;\theta))$ ([[kl-decomposition]]).
2. **E-step = posterior.** With $q=p_{x|y}(\cdot|y;\hat\theta^{(l)})$ the ratio $p_{x,y}/q$ equals $p_y(y;\hat\theta^{(l)})$, so $\ell_q(\hat\theta^{(l)})=\ln p_y(y;\hat\theta^{(l)})=\ell(\hat\theta^{(l)})$: the bound touches $\ell$, hence $q$ is the maximizer.
3. **M-step = complete-data ML on soft data.** $\ell_q(\theta)=\mathbb E_q\ln p_{x,y}(x,y;\theta)-\mathbb E_q\ln q$ and the second term is $\theta$-free; the first is an estimate $\hat\ell^q_c(\theta)$ of the complete-data log-likelihood. If complete-data ML has a closed form ([[lagrangian-derivation]], [[moment-matching]]), so does the M-step.
4. **Monotone.** $\ell(\hat\theta^{(l+1)})\ge\ell_{q^{(l+1)}}(\hat\theta^{(l+1)})\ge\ell_{q^{(l+1)}}(\hat\theta^{(l)})=\ell(\hat\theta^{(l)})$: bound, M-step, tightness.
5. **Linearity trick.** If $\ln p_{x,y}$ is linear in some statistics of $x$ (indicators, $z_iz_j$), the E-step only needs their posterior expectations, i.e. node/edge (clique) marginals of the posterior: an [[inference-tasks-marginals-map]] problem, never the full joint posterior.

## Variants and scaling up

- **Gaussian mixture** ($Z\sim\pi$, $X|Z=m\sim\mathcal N(\mu_m,\sigma_m^2)$): responsibilities $\gamma_{km}=\frac{\pi_m\mathcal N(x^k|\mu_m,\sigma_m^2)}{\sum_{m'}\pi_{m'}\mathcal N(x^k|\mu_{m'},\sigma_{m'}^2)}$; M-step $\pi_m=\frac1K\sum_k\gamma_{km}$, $\mu_m=\frac{\sum_k\gamma_{km}x^k}{\sum_k\gamma_{km}}$, $\sigma_m^2=\frac{\sum_k\gamma_{km}(x^k-\mu_m)^2}{\sum_k\gamma_{km}}$ (weighted plug-in).
- **Baum-Welch (EM for HMMs)**, $\theta=(\pi,A,\eta)$, $\pi_i=p_{x_0}(i)$, $a_{ij}=p_{x_{t+1}|x_t}(j|i)$, $\eta_{ij}=p_{y_t|x_t}(j|i)$. With one-hot $x_t^i$, $\ln p_{x,y}=\sum_ix_0^i\ln\pi_i+\sum_{ij}m_{ij}\ln a_{ij}+\sum_{ij}n_{ij}\ln\eta_{ij}$, $m_{ij}=\sum_{t<T}x_t^ix_{t+1}^j$, $n_{ij}=\sum_tx_t^iy_t^j$; complete-data ML $\hat a_{ij}=m_{ij}/\sum_km_{ik}$, $\hat\eta_{ij}=n_{ij}/\sum_kn_{ik}$. E-step: run forward-backward ([[forward-backward-chains]]) for node marginals $p_{x_t|y}(i|y)$ and edge marginals $p_{x_t,x_{t+1}|y}(i,j|y)$. M-step: the same fractions with **soft counts**,
$$\hat\pi_i=p_{x_0|y}(i|y),\quad\hat a_{ij}=\frac{\sum_{t=0}^{T-1}p_{x_t,x_{t+1}|y}(i,j|y)}{\sum_{t=0}^{T-1}p_{x_t|y}(i|y)},\quad\hat\eta_{ij}=\frac{\sum_{t=0}^Tp_{x_t,y_t|y}(i,j|y)}{\sum_{t=0}^Tp_{x_t|y}(i|y)},$$
the denominators simplifying because exactly one bit of $x_{t+1}$ is 1.
- **Tied parameters** (rec06 two-coin HMM, symmetric switch probability $\gamma$): $\gamma=\frac{\sum_t[\xi_t(1,2)+\xi_t(2,1)]}{\sum_t\sum_{ij}\xi_t(i,j)}$ = expected switches / transitions; $p_i=\frac{\sum_tq_t(i)\mathbb 1\{X_t=H\}}{\sum_tq_t(i)}$.
- **Exponential-family complete data:** E-step = expected sufficient statistics; M-step = moment matching $\mathbb E_\theta[f]=$ those expectations ([[moment-matching]]).
- **Same bound as the variational principle:** $\ln Z=\max_q\{\mathbb E_q[\ln\tilde p]+H(q)\}$ with optimum at the true distribution ([[variational-representation-logz]]); restricting $q$ to a tractable family (as in [[naive-mean-field]]) gives an approximate E-step.
- **Limits:** EM only finds local maxima; parameters tied to a never-observed variable may be non-identifiable; marginalizing latents generally creates higher-order interactions among the observed variables (why latents can simplify structure).

## Recognition

- Some variables never observed (labels, mixture membership, hidden states, erased coordinates) and complete-data ML would be easy (counts, weighted averages, moment matching).
- A $\ln\sum_x$ inside a likelihood.
- "Set up EM": write the complete-data log-likelihood, identify which posterior expectations (node/edge marginals) the E-step needs and how to compute them (forward-backward, sum-product on the posterior graph), then write the M-step as complete-data ML on soft counts.
- "Learn the transition/emission probabilities from emissions only": Baum-Welch.

## Applications

- **Mixture model / spam example:** $p_y=\sum_xp_x(x)p_{y|x}(y|x)$, log and sum don't commute (sources/6.7810/lec11-latent-variables-em.pdf#p1).
- **Derivation:** Jensen bound (3)-(4), M-step (6), E-step = posterior (7), single update (9) (sources/6.7810/lec11-latent-variables-em.pdf#p2, sources/6.7810/lec11-latent-variables-em.pdf#p3, sources/6.7810/lec11-latent-variables-em.pdf#p4).
- **Gaussian mixture (Ex. 11.1):** responsibilities (10) → expected complete log-likelihood (11) splits → $\pi$ by Lagrangian (13), $\mu,\sigma^2$ by weighted least squares (17)-(18) (sources/6.7810/lec11-latent-variables-em.pdf#p4, sources/6.7810/lec11-latent-variables-em.pdf#p5, sources/6.7810/lec11-latent-variables-em.pdf#p6).
- **Baum-Welch:** one-hot linearity (19) → complete-data counts (20) → E-step needs node/edge marginals (21)-(22) → soft-count M-step (23); three insights: inference inside learning, soft counts, only node/edge marginals (sources/6.7810/lec11-latent-variables-em.pdf#p6, sources/6.7810/lec11-latent-variables-em.pdf#p7, sources/6.7810/lec11-latent-variables-em.pdf#p8, sources/6.7810/lec11-latent-variables-em.pdf#p9).
- **rec06 recap:** two reasons for latents (learn the joint, e.g. confounding; latents simplify structure) and the computational reading of the bound (sources/6.7810/rec06.pdf#p1).
- **rec06 Ex. 2.1 (hidden coins):** single-coin MLE $13/20$ vs two-coin HMM; E-step $q_t\propto\alpha_t\beta_t$, $\xi_t(i,j)\propto\alpha_{t-1}(i)a_{ij}p(X_t|p_j)\beta_t(j)$; M-step for $p_i$ and tied $\gamma$ (sources/6.7810/rec06.pdf#p2, sources/6.7810/rec06.pdf#p3).
- **Quiz 1 P3(c) (latent Ising with noisy copies):** complete-data log-likelihood linear in $z_iz_j$ → E-step $\hat s_{ij}=\frac1n\sum_t\mathbb E_{q^{(t)}}[Z_iZ_j]$ → M-step moment matching $\mathbb E_{p_\theta}[Z_iZ_j]=\hat s_{ij}$ (sources/6.7810/quiz1-2025-sols.pdf#p8, sources/6.7810/quiz1-2025-sols.pdf#p9).
- **Practice quiz P2(b) (3×3 grid, middle row observed):** posterior factorizes into top and bottom chains → E-step needs node and edge marginals of each chain → sum-product, cost $M^2$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p7, sources/6.7810/quiz1-2025-practice-sols.pdf#p8).
- **Quiz 1 P3(a):** $p_X(x)=\sum_zp_\theta(z)\prod_jp(x_j|z_j)$ is a mixture; marginalizing $z$ creates higher-order interactions, so $X$ is not a pairwise Ising model in general (sources/6.7810/quiz1-2025-sols.pdf#p6).
- **Quiz 1 P1(d) (identifiability limit):** with $x_1$ always erased, "$x_3=x_1$" and "$x_3\perp\!\!\!\perp x_1$" give the same $(x_2,x_3)$ law, so no method (EM included) can recover the parameters (sources/6.7810/quiz1-2025-sols.pdf#p3).

Note (errata): lec11 Ex. 11.1 says "Consider $M$ samples generated from a Gaussian Mixture with $M$ components"; the sample count is $K$. It also says "separate $D$ into $K$ different collections"; there are $M$ components. And "(16) reduces to" should read "(14) reduces to (16)" (sources/6.7810/lec11-latent-variables-em.pdf#p4, sources/6.7810/lec11-latent-variables-em.pdf#p5, sources/6.7810/lec11-latent-variables-em.pdf#p6).

Note (errata, minor): lec11 eq. (9) indexes $l=1,2,\dots$ but EM starts from $\hat\theta^{(0)}$, so $l=0,1,\dots$. In §11.3 the data are written $y=(y_1,\dots,y_T)$ while the model and (19) include $y_0$ (sources/6.7810/lec11-latent-variables-em.pdf#p4, sources/6.7810/lec11-latent-variables-em.pdf#p6).

## Facets

- statement
- derivation
- recognition
- applications
- log-sum-does-not-commute
- jensen-lower-bound
- gap-is-kl-to-posterior
- e-step-posterior-makes-bound-tight
- m-step-expected-complete-loglik
- monotone-likelihood
- convergence-local-max-slowdown
- gmm-responsibilities
- gmm-m-step-updates
- linearity-needs-only-marginals
- baum-welch-soft-counts
- forward-backward-in-e-step
- tied-parameter-m-step
- expfam-em-moment-matching
- posterior-graph-factorizes
- latents-create-higher-order-interactions
- latent-non-identifiability

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-18 (final exam P1b): initialized EM for an HMM with a **uniform posterior independent of x** — the symmetric fixed point (pset3 P3.3): uniform q ⇒ M-step gives every state identical emissions/transitions ⇒ stuck forever. Fix: random/asymmetric init (or init θ from a heuristic, e.g. k-means on emissions). Stop on log-likelihood change < tol, not "parameters exactly unchanged".
- 2026-12-18: the HMM (Baum-Welch) setting was the least-prepared part of the final: E-step = forward-backward for γ_t(i)=P(z_t=i|x) and ξ_t(i,j)=P(z_t=i,z_{t+1}=j|x); M-step = normalized soft counts (π̂=γ_1, â_ij=Σ_t ξ_t(i,j)/Σ_{t<T} γ_t(i), η̂_ij=Σ_t γ_t(i)1{x_t=j}/Σ_t γ_t(i)) — he got the M-step right.
