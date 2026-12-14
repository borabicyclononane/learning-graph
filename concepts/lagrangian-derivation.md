---
id: lagrangian-derivation
title: Deriving closed forms and algorithms from a Lagrangian
areas: [6.7810]
prereqs: [entropy-kl-mi]
confusable: [kl-decomposition]
shares_idea: [naive-mean-field, bethe-sum-product, moment-matching, variational-representation-logz, exponential-family]
sources: [sources/6.7810/lec07-maximum-likelihood.pdf#p3, sources/6.7810/lec11-latent-variables-em.pdf#p5, sources/6.7810/lec11-latent-variables-em.pdf#p7, sources/6.7810/lec15-variational-mean-field.pdf#p5, sources/6.7810/lec15-variational-mean-field.pdf#p6, sources/6.7810/lec16-bethe-sum-product.pdf#p2, sources/6.7810/lec16-bethe-sum-product.pdf#p3, sources/6.7810/lec16-bethe-sum-product.pdf#p4, sources/6.7810/quiz1-2025-sols.pdf#p4, sources/6.7810/rec09.pdf#p3]
---

## Statement

The move: when you maximize over probability vectors (or over any variables tied by linear equality constraints), proceed in five steps.
1. Attach a multiplier to each equality: normalization, marginalization, moment constraints.
2. Leave nonnegativity out.
3. Set the partial derivative with respect to each coordinate $q(x)$ to zero.
4. Solve. Entropy terms produce a $-\log q(x)$, so the solution is $q(x)\propto\exp(\cdots)$.
5. Fix the multipliers by imposing the constraints. Then check that the solution is strictly positive, so the dropped nonnegativity constraints were inactive.

What you get is a closed form (an MLE, an exponential family) or a fixed-point equation that *is* an algorithm (a mean-field update, a sum-product message).

The basic computation (energy + entropy on the simplex):
$$\frac{\partial}{\partial q(x)}\Big[\sum_x q(x)F(x)-\sum_x q(x)\log q(x)+\lambda\Big(\sum_x q(x)-1\Big)\Big]=F(x)-\log q(x)-1+\lambda=0\ \Longrightarrow\ \boxed{q(x)=\frac{e^{F(x)}}{\sum_y e^{F(y)}}}$$
And without entropy (log-likelihood on the simplex):
$$\frac{\partial}{\partial\theta_l}\Big[\sum_l c_l\ln\theta_l+\lambda\Big(\sum_l\theta_l-1\Big)\Big]=\frac{c_l}{\theta_l}+\lambda=0\ \Longrightarrow\ \theta_l=\frac{c_l}{\sum_{l'}c_{l'}}.$$
(lec07 writes $\ell+\lambda(\sum\theta_l-1)$ and gets $\hat p/\theta_l=\lambda$. The sign convention of the multiplier is immaterial.)

Read it as: a multiplier on a linear constraint shows up as an additive term in the exponent (or a reweighting of the counts). Normalization multipliers become partition functions. Moment-constraint multipliers become natural parameters. Marginalization multipliers become messages.

## Why it works

- **Stationarity is necessary.** At a maximizer in the relative interior of the constraint set, the gradient of the objective is a combination of the gradients of the active equality constraints (the Lagrange condition).
- **Interior is automatic with entropy.** $\partial_q(-q\log q)=-\log q-1\to+\infty$ as $q\to0$, so no maximizer sits on the boundary $q(x)=0$. Dropping $q\ge0$ is therefore safe, and the formula $q\propto e^{(\cdot)}\in(0,1)$ confirms it after the fact (lec15 p6, lec16 p3). For log-likelihoods, $c_l\ln\theta_l\to-\infty$ when $c_l>0$, which does the same job.
- **Sufficiency needs concavity.** If the objective is concave on the constraint set (a categorical log-likelihood, entropy plus a linear term, one coordinate block of mean field), the stationary point is the global maximizer. If it is not (joint mean field, Bethe on loopy graphs), you only get stationary points. The derived update is then a fixed-point iteration that may have many fixed points.
- **Block-wise use.** In coordinate ascent, apply the move to one block $q_j$ with the rest fixed. Each block problem is concave even when the joint problem is not, so each update is an exact block maximizer and the objective increases monotonically.

## Variants and scaling up

- **Several normalizations:** one multiplier per conditional distribution (per row of a transition matrix, per parent configuration). The problem then splits into independent categorical problems.
- **Moment constraints → exponential families:** $\max H(q)$ s.t. $\mathbb E_q[f_s]=\mu_s$ gives $q\propto\exp(\sum_s\theta_sf_s)$, with $\theta_s$ the multipliers (the max-entropy characterization). This is the dual of [[moment-matching]].
- **Marginalization constraints → message passing:** in the Bethe problem, the multiplier $\lambda_{k\mapsto j}(x_j)$ for $\sum_{x_k}q_{jk}=q_j$ becomes the message $M_{k\mapsto j}=e^{\lambda_{k\mapsto j}}$ ([[bethe-sum-product]]).
- **Partial Lagrangian:** keep easy constraints such as $q\ge0$ explicit and dualize only the coupling constraints (lec16).
- **Unconstrained stationarity with matrix calculus:** the same "differentiate and solve" step without multipliers, e.g. the Gaussian MLE in $J=\Lambda^{-1}$ using $\partial_A\ln\det A=A^{-T}$ and $\partial_A x^\top Ax=xx^\top$.
- **Contrast:** the [[kl-decomposition]] proves the $q\propto e^F$ optimum is global and gives the gap. The Lagrangian finds the same point by local calculus, and it still works when no KL completion is available (Bethe, mean field).

## Recognition

- "Maximize ... over distributions $q$" or "subject to $\sum_x q(x)=1$" → multipliers, and expect $q\propto\exp$.
- "Derive the coordinate-ascent / fixed-point update" for a variational objective → Lagrangian on one block.
- "Show sum-product is a Lagrangian method" / "what are the messages?" → multipliers of the marginalization constraints.
- "Show the max-entropy distribution with these moments is an exponential family" → multipliers on the moment constraints.
- ML for categorical parameters, CPTs, HMM transition and emission matrices, mixture weights → one multiplier per normalization, answer = normalized counts.

## Applications

- **Categorical MLE (Ex 7.2):** $\max\sum_l\hat p(a_l)\ln\theta_l$ s.t. $\sum\theta_l=1$, so $\hat p(a_l)/\theta_l=\lambda$, normalization forces $\lambda=1$, and $\hat\theta_l=\hat p(a_l)$ (sources/6.7810/lec07-maximum-likelihood.pdf#p2, sources/6.7810/lec07-maximum-likelihood.pdf#p3).
- **DAG CPDs (Ex 7.3):** one categorical problem per node and parent configuration, so $\hat p_{x_i|x_{\pi_i}}=\hat p(x_i,x_{\pi_i})/\hat p(x_{\pi_i})$ (sources/6.7810/lec07-maximum-likelihood.pdf#p3).
- **HMM complete-data ML:** multipliers for $\sum_i\pi_i=1$, $\sum_ja_{ij}=1$ and $\sum_j\eta_{ij}=1$ give $\hat a_{ij}=m_{ij}/\sum_km_{ik}$ and $\hat\eta_{ij}=n_{ij}/\sum_kn_{ik}$ (sources/6.7810/lec11-latent-variables-em.pdf#p7).
- **GMM M-step mixture weights:** $\max\sum_m(\sum_k\gamma_{km})\log\pi_m$ s.t. $\sum\pi_m=1$, so $\pi_m=\frac1K\sum_k\gamma_{km}$ (sources/6.7810/lec11-latent-variables-em.pdf#p5).
- **Max entropy ⇒ Ising (midterm P2(d)):** $L(q,\lambda)=H(q)+\sum_j\theta_j(\mathbb E_q[X_j]-\mu_j)+\theta_{12}(\mathbb E_q[X_1X_2]-\mu_{12})$. Stationarity gives $q=p_\theta$, so every interior mean vector is realized by a finite $\theta$ (sources/6.7810/quiz1-2025-sols.pdf#p4).
- **Practice P3(a)(ii), Solution 1′:** the leftover degree of freedom is fixed by max entropy, giving $p^*(0,1)=p^*(1,0)=0.1$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p10).
- **Naive mean-field update:** $\partial L/\partial q_j(x)=F_j(x)+\sum_{k\in N(j)}\mathbb E_{q_k}[F_{jk}(x,X_k)]-\log q_j(x)-1+\lambda=0$, so $q_j'\propto\exp(F_j+\sum_k\mathbb E_{q_k}F_{jk})$, and $q_j'\in(0,1)$ confirms optimality ([[naive-mean-field]]) (sources/6.7810/lec15-variational-mean-field.pdf#p5, sources/6.7810/lec15-variational-mean-field.pdf#p6).
- **Ising mean field, $\pm1$ spins (rec09):** with $q_j(\pm1)=\frac{1\pm m_j}2$, $\partial L/\partial m_j=\theta_j+\sum_k\theta_{jk}m_k-\operatorname{arctanh}(m_j)=0$, so $m_j=\tanh(\theta_j+\sum_k\theta_{jk}m_k)$. Here the constraint is built into the parametrization, so no multiplier is needed (sources/6.7810/rec09.pdf#p2, sources/6.7810/rec09.pdf#p3, sources/6.7810/rec09.pdf#p4).
- **Bethe → sum-product (Yedidia–Freeman–Weiss):** partial Lagrangian with $\lambda_j$ (normalization) and $\lambda_{k\mapsto j}(x_j)$ (marginalization). Stationarity in $q_j$ gives $q_j\propto e^{F_j}\prod_kM_{k\mapsto j}$, stationarity in $q_{jk}$ gives (16.7b), and imposing $\sum_{x_k}q_{jk}=q_j$ gives the message update $M_{k\mapsto j}(x_j)\propto\sum_{x_k}e^{F_k+F_{jk}}\prod_{\ell\in N(k)\setminus j}M_{\ell\mapsto k}(x_k)$ ([[bethe-sum-product]]) (sources/6.7810/lec16-bethe-sum-product.pdf#p2, sources/6.7810/lec16-bethe-sum-product.pdf#p3, sources/6.7810/lec16-bethe-sum-product.pdf#p4).
- **Gibbs variational principle by calculus:** stationarity of $\mathbb E_qF+H(q)$ on the simplex gives $q\propto e^F=p$, and the value is $\log Z$ (cross-check with [[kl-decomposition]]) (sources/6.7810/lec15-variational-mean-field.pdf#p1).
- **Gaussian MLE (rec03 Ex 3.1(a)):** $\nabla_J\ell=\frac N2J^{-1}-\frac12\sum_n(x_n-\mu)(x_n-\mu)^\top=0$, so $\hat\Lambda$ is the sample covariance (sources/6.7810/rec03.pdf#p5).

## Facets

- statement
- derivation
- recognition
- applications
- normalization-multiplier-gives-partition-function
- entropy-forces-interior-solution
- stationarity-vs-global-optimality
- categorical-mle-lagrange
- max-entropy-gives-exponential-family
- mean-field-coordinate-update
- bethe-messages-are-exp-multipliers
- partial-lagrangian
- one-multiplier-per-conditional

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
