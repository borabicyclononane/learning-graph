---
id: exponential-loss-m-estimator
title: Exponential-loss M-estimator (interaction screening)
areas: [6.7810]
prereqs: [exponential-family, partition-function-free-surrogates, kl-decomposition, entropy-kl-mi]
confusable: [nodewise-logistic-regression-ising, moment-matching]
shares_idea: [partition-function-free-surrogates, nodewise-logistic-regression-ising, kl-decomposition, finite-sample-curvature-argument, estimating-equation-asymptotics]
sources: [sources/6.7810/lec10-structure-learning-contd.pdf#p2, sources/6.7810/lec10-structure-learning-contd.pdf#p3, sources/6.7810/lec10-structure-learning-contd.pdf#p4, sources/6.7810/lec10-structure-learning-contd.pdf#p5, sources/6.7810/lec10-structure-learning-contd.pdf#p6, sources/6.7810/lec10-structure-learning-contd.pdf#p7, sources/6.7810/lec10-structure-learning-contd.pdf#p10, sources/6.7810/lec10-structure-learning-contd.pdf#p11, sources/6.7810/lec10-structure-learning-contd.pdf#p12, sources/6.7810/rec05.pdf#p1, sources/6.7810/rec05.pdf#p2]
---

## Statement

**Exponential-loss M-estimator** for a minimal exponential family $p_\theta(x)=\frac1{Z(\theta)}\exp(\sum_{i=1}^S\theta_if_i(x))$ on a finite space $\mathcal X^{|V|}$:
1. Centre each statistic under the uniform distribution $U$: $\tilde f_i=f_i-\mathbb E_{x\sim U}[f_i(x)]$ (this does not change $p_\theta$).
2. Minimize the convex loss
$$\hat\theta^M\in\arg\min_{\theta\in\Theta}\ \sum_{k=1}^K\exp\Big(-\sum_i\theta_i\tilde f_i(x^k)\Big)$$
over a bounded convex set (optionally with a convex penalty), by projected (sub)gradient descent. Each gradient $-\frac1K\sum_k\tilde f(x^k)e^{-\theta^T\tilde f(x^k)}$ costs $O(KS)$; no marginalization.

Ising, $x\in\{0,1\}^N$ (eq. (10)): $L_K(\theta)=\frac1K\sum_k\exp\big(-\sum_{i<j}\theta_{ij}(x_i^kx_j^k-\frac14)-\sum_i\theta_{ii}(x_i^k-\frac12)\big)$. Nodewise version for row $i$ (eq. (34)): $L^{\rm cond}_{i,K}(\vartheta)=\frac1K\sum_k\exp\{-(\vartheta_0+\sum_{j\ne i}\vartheta_jx_j^k)(x_i^k-\frac12)\}$.

What it computes: a consistent estimate of $\theta^*$, because the population loss $L(\theta)=\mathbb E_{p_{\theta^*}}[e^{-\theta^T\tilde f}]$ satisfies (Lemma 10.1)
$$\boxed{\arg\min_\theta L(\theta)=\arg\min_\theta D\big(U\,\|\,p_{\theta^*-\theta}\big)}\qquad\text{which is }0\text{ exactly at }\theta=\theta^*.$$

Read it as: weighting each sample by $e^{-\theta^T\tilde f}$ undoes the tilt $e^{\theta^{*T}\tilde f}$ exactly when $\theta=\theta^*$, flattening $p_{\theta^*}$ to uniform; no $Z(\theta)$ ever appears.

## Why it works

- **Why not MLE:** as $K\to\infty$ MLE maps moments $\mu(\theta^*)\mapsto\theta^*$, which is computationally hard for general exponential families (Bresler-Gamarnik-Shah, already for bounded-degree hard-core models). An efficient estimator must use more than the moments: here the whole per-sample $e^{-\theta^T\tilde f(x^k)}$ ([[partition-function-free-surrogates]]).
- **Identification (Lemma 10.1), a [[kl-decomposition]].** WLOG $\mathbb E_U[f]=0$. Dividing top and bottom by $Z(\theta^*)$,
$$p_{\theta^*-\theta}(x)=\frac{p_{\theta^*}(x)e^{-\theta^Tf(x)}}{\mathbb E_{y\sim p_{\theta^*}}[e^{-\theta^Tf(y)}]}=\frac{p_{\theta^*}(x)e^{-\theta^Tf(x)}}{L(\theta)},$$
so $D(U\|p_{\theta^*-\theta})=\mathbb E_U[\log\frac U{p_{\theta^*}}]+\log L(\theta)+\theta^T\mathbb E_U[f]=\text{const}+\log L(\theta)$ (centring kills the last term). $\log$ is increasing, so the minimizers agree; $p_0=U$, and minimality makes $\theta=\theta^*$ the only zero.
- **Alternative view (derived here, not in the notes):** with $Z_U(\eta)=\mathbb E_U[e^{\eta^T\tilde f}]$, $L(\theta)=Z_U(\theta^*-\theta)/Z_U(\theta^*)$, and Jensen gives $Z_U(\eta)\ge e^{\eta^T\mathbb E_U\tilde f}=1$ with equality iff $\eta^T\tilde f$ is constant, i.e. $\eta=0$ by minimality.
- **Gradient at the truth has mean zero:** $\mathbb E_{p_{\theta^*}}[\tilde fe^{-\theta^{*T}\tilde f}]=\mathbb E_U[\tilde f]/Z_U(\theta^*)=0$, the key input for [[finite-sample-curvature-argument]].
- **Convexity:** a sum of exponentials of linear functions; Hessian $\frac1K\sum_ke^{-\theta^T\tilde f}\tilde f\tilde f^T\succeq0$, and $\succeq e^{-R}\hat\Sigma$ on a set where $|\theta^T\tilde f|\le R$. Projected gradient reaches an $\epsilon$-approximate solution in $O(\log1/\epsilon)$ iterations if the objective is strictly convex near the optimum.
- **Statistics:** consistency and asymptotic normality via the Amemiya theorems ([[estimating-equation-asymptotics]]); $K=O\big(\frac{F^2e^{4R}S}{\lambda^2\varepsilon^2}\log\frac S\delta\big)$ samples for error $\varepsilon$ (Theorem 10.1, [[finite-sample-curvature-argument]]).

## Variants and scaling up

- **Nodewise (conditional) centring:** for row $i$ centre over $x_i$ with $x_{-i}$ fixed: features $x_i-\frac12$ and $x_j(x_i-\frac12)$. The globally centred $x_ix_j-\frac14=x_j(x_i-\frac12)+\frac{x_j}2-\frac14$ does **not** give a mean-zero gradient in a nodewise loss, because the extra term survives conditional centring. Nodewise also replaces the global bound $R$ by the per-node $(d+1)B/2$.
- **Edge recovery:** row error $\le\varepsilon$ and minimum interaction $>2\varepsilon$ → threshold at $\varepsilon$.
- Same $Z$-avoiding aim as [[nodewise-logistic-regression-ising]] (logistic loss on the same conditional) and score matching.

## Recognition

- Learning an exponential family/Ising model with intractable $Z$, asking for an estimator that is consistent and efficiently computable.
- A loss of the form $\sum_k\exp(-\theta^T\tilde f(x^k))$, or a KL to the uniform distribution.
- "Why centre the statistics?" (so that $\theta^T\mathbb E_U[f]$ vanishes in the KL, and the gradient at the truth has mean zero).
- "Why can't we just do MLE?" (moment-to-parameter map is hard).

## Applications

- **MLE hardness and the estimator (7)-(9):** moments → $\theta^*$ is hard → use the per-sample exponential weight (sources/6.7810/lec10-structure-learning-contd.pdf#p2, sources/6.7810/lec10-structure-learning-contd.pdf#p3).
- **Ising loss (10):** centred features $x_ix_j-\frac14$, $x_i-\frac12$ (sources/6.7810/lec10-structure-learning-contd.pdf#p3, sources/6.7810/lec10-structure-learning-contd.pdf#p4, sources/6.7810/rec05.pdf#p1).
- **Lemma 10.1:** rewrite $p_{\theta^*-\theta}$ via $L(\theta)$ → KL to uniform $=\text{const}+\log L$ (sources/6.7810/lec10-structure-learning-contd.pdf#p4, sources/6.7810/lec10-structure-learning-contd.pdf#p5).
- **Computation (16):** convex objective on a box, projected (sub)gradient, $O(\log1/\epsilon)$ (sources/6.7810/lec10-structure-learning-contd.pdf#p5).
- **Consistency / normality:** Amemiya conditions with Lemma 10.1 as the unique-minimizer condition (sources/6.7810/lec10-structure-learning-contd.pdf#p6, sources/6.7810/lec10-structure-learning-contd.pdf#p7).
- **Theorem 10.1:** mean-zero gradient + Hessian $\succeq e^{-R}\hat\Sigma$ → $\|\hat\theta-\theta^*\|_2\le\frac{4Fe^{2R}}\lambda\sqrt{\frac{2S\log(4S/\delta)}K}$ (sources/6.7810/lec10-structure-learning-contd.pdf#p10, sources/6.7810/lec10-structure-learning-contd.pdf#p11).
- **Example 10.3:** nodewise loss (34), conditional centring, union over nodes, thresholding (sources/6.7810/lec10-structure-learning-contd.pdf#p12).

Note (errata): lec10 eq. (22) and rec05 eq. (6) write the nodewise loss with the globally centred features $(x_i^kx_j^k-\frac14)$. lec10 Example 10.3 itself explains that these do not give a mean-zero gradient in a nodewise loss; use (34), $\exp\{-(\vartheta_0+\sum_j\vartheta_jx_j)(x_i-\frac12)\}$. Example 10.2 also refers to "(21)" for the loss it is about to define (rec05: "(5)") (sources/6.7810/lec10-structure-learning-contd.pdf#p7, sources/6.7810/rec05.pdf#p2).

Note (errata): lec10 eq. (16) optimizes over $[-B,B]^N$; the parameter has $S$ coordinates, so it should be $[-B,B]^S$. The "$\epsilon$-approximate solution" is defined loosely ("no more than $\epsilon$ of the value"); the later analysis uses additive suboptimality $\tau$ (sources/6.7810/lec10-structure-learning-contd.pdf#p5).

## Facets

- statement
- derivation
- recognition
- applications
- mle-maps-moments-to-parameters
- mle-hardness-bresler-gamarnik-shah
- centering-under-uniform
- identification-via-kl-to-uniform
- jensen-view-of-identification
- gradient-at-truth-mean-zero
- loss-is-convex
- projected-gradient-computation
- nodewise-conditional-centering
- threshold-edge-recovery

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
