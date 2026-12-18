---
id: forward-backward-chains
title: Forward-backward on chains (HMM, Gaussian)
areas: [6.7810]
prereqs: [sum-product-trees, dag-factorization]
confusable: [time-reversal-diffusion]
shares_idea: [sum-product-trees, em-minorize-maximize, gaussian-elimination-schur, variable-elimination]
sources: [sources/6.7810/rec08.pdf#p1, sources/6.7810/rec08.pdf#p2, sources/6.7810/rec08.pdf#p3, sources/6.7810/rec08.pdf#p4, sources/6.7810/rec08.pdf#p5, sources/6.7810/rec06.pdf#p3, sources/6.7810/lec11-latent-variables-em.pdf#p8, sources/6.7810/lec11-latent-variables-em.pdf#p9, sources/6.7810/lec13-sum-product.pdf#p1, sources/6.7810/quiz1-2025-practice-sols.pdf#p8]
---

## Statement

An algorithm: [[sum-product-trees]] on a chain, where the two message directions have exact probabilistic meanings.

**Chain with observed endpoint** (rec08). $p(x_{1:N})=p_{x_1}(x_1)\prod_{i=1}^{N-1}p_{x_{i+1}|x_i}(x_{i+1}|x_i)$, $x_N=z$ observed. Rooted at $x_1$: messages $N\to N-1\to\cdots\to1$, then $1\to2\to\cdots\to N$, and
$$m_{i+1\to i}(x_i)=p_{x_N|x_i}(z\mid x_i)\ \ (\text{backward}),\qquad m_{i-1\to i}(x_i)=p_{x_i}(x_i)\ \ (\text{forward}),$$
$$\boxed{p_{x_i|x_N}(x_i\mid z)\propto p_{x_i}(x_i)\;p_{x_N|x_i}(z\mid x_i)}$$

**HMM with evidence at every step** (rec06; hidden $Z_t$, observed $X_t$, transitions $a_{ij}$, emissions $p(X_t|p_j)$):
$$\alpha_t(i)=P(X_1,\dots,X_t,Z_t=i),\qquad\beta_t(i)=P(X_{t+1},\dots,X_T\mid Z_t=i),$$
$$q_t(i)=\frac{\alpha_t(i)\beta_t(i)}{\sum_j\alpha_t(j)\beta_t(j)},\qquad\xi_t(i,j)=P(Z_{t-1}=i,Z_t=j\mid X)\propto\alpha_{t-1}(i)\,a_{ij}\,p(X_t|p_j)\,\beta_t(j).$$
Recursions (sum-product with $\phi_t(z)=p(X_t|z)$): $\alpha_t(j)=p(X_t|p_j)\sum_i\alpha_{t-1}(i)a_{ij}$, $\beta_t(i)=\sum_ja_{ij}p(X_{t+1}|p_j)\beta_{t+1}(j)$, $\beta_T\equiv1$. Cost $O(T|\mathcal X|^2)$.

Read it as: posterior at $i$ = (what the model plus past evidence favours, from the left) × (how well $x_i$ explains the future evidence, from the right).

## Why it works

**Interpretation of the messages** (rec08 (c), (e)). Expand the backward recursion: it integrates $x_{i+1},\dots,x_N$ against $\mathbb 1_{x_N=z}\prod_{k\ge i}p(x_{k+1}|x_k)$, which is $p(z|x_i)$. Expand the forward one: it integrates $x_1,\dots,x_{i-1}$ against $p(x_1)\prod_{k<i}p(x_{k+1}|x_k)$, which is $p(x_i)$. Only the factorization and marginalization are used, **not** Gaussianity. The backward message is a *likelihood* in $x_i$ (need not integrate to 1). The forward message excludes the message from the right, so the endpoint evidence is never sent back to its source. Then (13.6) gives the boxed product.

**HMM version.** $\beta_t$ is literally the backward message $m_{t+1\to t}$. $\alpha_t=\phi_t\cdot m_{t-1\to t}$, i.e. the forward message times the local evidence, so $\alpha_t\beta_t=\phi_t\prod_{\text{nbrs}}m=$ unnormalized marginal, giving $q_t$. $\xi_t$ is the edge-marginal formula: left message into $t-1$ (with its evidence) $\times$ edge potential $a_{ij}$ $\times$ local evidence at $t$ $\times$ right message into $t$.

**Gaussian chain (rec08 Ex. 2.1):** $x_1\sim\mathcal N(\mu_0,\rho_0^2)$, $x_{i+1}=a_ix_i+\epsilon_i$, $\epsilon_i\sim\mathcal N(0,\sigma_i^2)$; $\varphi(a,b,c)$ = $\mathcal N(b,c)$ density at $a$.
- Backward: $m_{i+1\to i}(x_i)=\varphi(z,A_ix_i,S_i)$ with $A_i=a_iA_{i+1}$, $S_i=A_{i+1}^2\sigma_i^2+S_{i+1}$, $A_{N-1}=a_{N-1}$, $S_{N-1}=\sigma^2_{N-1}$ (write $x_N=A_ix_i+$ noise of variance $S_i$).
- Forward: $m_{i-1\to i}(x_i)=\varphi(x_i,\mu_i,V_i)$, $\mu_{i+1}=a_i\mu_i$, $V_{i+1}=a_i^2V_i+\sigma_i^2$, $\mu_1=\mu_0$, $V_1=\rho_0^2$.
- Combine: $p(x_i|z)\propto\exp\{-\frac12[(x_i-\mu_i)^2/V_i+(z-A_ix_i)^2/S_i]\}$, so
$$\hat V_i=\Big(\frac1{V_i}+\frac{A_i^2}{S_i}\Big)^{-1},\qquad\hat\mu_i=\hat V_i\Big(\frac{\mu_i}{V_i}+\frac{A_iz}{S_i}\Big):$$
precisions add, means are precision-weighted ([[gaussian-elimination-schur]]).

## Variants and scaling up

- **EM for HMMs (Baum–Welch):** E-step needs exactly the node and edge posteriors $q_t,\xi_t$; M-step: $p_i^{(k+1)}=\sum_tq_t(i)\mathbb 1\{X_t=H\}/\sum_tq_t(i)$, $\gamma^{(k+1)}=\sum_t[\xi_t(1,2)+\xi_t(2,1)]/\sum_t\sum_{ij}\xi_t(i,j)$ = expected switches / transitions; lec11: $\hat a_{ij}=\sum_tp(x_t=i,x_{t+1}=j|y)/\sum_tp(x_t=i|y)$ ([[em-minorize-maximize]]).
- **Gaussian state-space with observations:** Kalman filter (forward pass) and smoother (both passes).
- **Max instead of sum:** Viterbi (max-product on the chain; [[variable-elimination]] max version).
- **Higher-order chains** become first-order chains on stacked states (the junction tree is a line).
- Numerically, normalize $\alpha_t$ each step (scaling); ratios $q_t$ are unchanged.

## Recognition

- Chain / HMM / Gauss–Markov model and "posterior of $x_i$ given observations", "smoothing", "E-step".
- "Interpret the messages" → forward = prior marginal (or joint with past evidence), backward = likelihood of future evidence; ask whether the interpretation needs Gaussianity (it doesn't).
- Linear-Gaussian chain → messages stay Gaussian; track (mean, variance) forward and $(A_i,S_i)$ backward.
- Name clash: not the forward/backward SDEs of diffusion models ([[time-reversal-diffusion]]).

## Applications

- Gaussian chain with observed endpoint, parts (a)–(f): message order, backward $(A_i,S_i)$, forward $(\mu_i,V_i)$, interpretations, precision-add posterior (sources/6.7810/rec08.pdf#p1, sources/6.7810/rec08.pdf#p3, sources/6.7810/rec08.pdf#p4, sources/6.7810/rec08.pdf#p5).
- Two-coin HMM (rec06 Ex. 2.1): E-step via $\alpha,\beta,q,\xi$, M-step for $p_1,p_2,\gamma$ (sources/6.7810/rec06.pdf#p3).
- HMM EM: E-step needs node and edge posteriors, computed by forward-backward (Baum–Welch) (sources/6.7810/lec11-latent-variables-em.pdf#p8, sources/6.7810/lec11-latent-variables-em.pdf#p9).
- Forward-backward, Viterbi, Kalman as special cases of sum-product (sources/6.7810/lec13-sum-product.pdf#p1).
- Practice quiz P2(b)(ii): hidden rows of the $3\times3$ grid given the observed middle row are chains, $M^2$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p8).

## Facets

- statement
- derivation
- recognition
- applications
- backward-message-is-likelihood
- forward-message-is-marginal
- posterior-product-of-two-sides
- not-specific-to-gaussians
- gaussian-recursions-mu-v
- gaussian-recursions-a-s
- precisions-add
- hmm-alpha-beta-recursions
- alpha-includes-local-evidence
- pairwise-posterior-xi
- baum-welch-e-step

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-18 (final exam P1): base case α_1(i)=π_i η_{i,x_1} (dropped π); β_t(i)=P(x_{t+1:T} | z_t=i) is CONDITIONAL (wrote joint); likelihood P(x)=Σ_i α_T(i)=Σ_i π_i η_{i,x_1} β_1(i) (right); running time is O(T K²) — each of T steps is a K×K matrix-vector sum (wrote O(m+k)). Rule: the square is the alphabet of the SUMMED (hidden) variable; observed x_t are fixed and only looked up, so the emission alphabet never enters the cost. Also: joint index convention a_{z_{t-1} z_t} when a_ij = P(z_{t+1}=j|z_t=i).
