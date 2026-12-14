---
id: finite-sample-curvature-argument
title: Finite-sample bounds: gradient at truth plus curvature
areas: [6.7810]
prereqs: [empirical-average-estimators, exponential-loss-m-estimator]
confusable: [estimating-equation-asymptotics]
shares_idea: [estimating-equation-asymptotics]
sources: [sources/6.7810/lec10-structure-learning-contd.pdf#p8, sources/6.7810/lec10-structure-learning-contd.pdf#p9, sources/6.7810/lec10-structure-learning-contd.pdf#p10, sources/6.7810/lec10-structure-learning-contd.pdf#p11, sources/6.7810/lec10-structure-learning-contd.pdf#p12, sources/6.7810/rec05.pdf#p4, sources/6.7810/rec05.pdf#p5]
---

## Statement

The move: to show an empirical minimizer $\hat\theta_K$ is within $\varepsilon$ of $\theta^*$ with probability $1-\delta$, **compare the empirical loss at the estimate with the empirical loss at the truth**, lower-bound the difference by a linear term (gradient at the truth) plus a quadratic term (curvature), and solve the resulting quadratic inequality in $u=\|\hat\theta_K-\theta^*\|$. Then you only need two probabilistic facts: the gradient at the truth is small (it has mean zero, so concentration gives $K^{-1/2}$) and the curvature is bounded below uniformly. This gives the parametric rate $K\sim\varepsilon^{-2}$, where the generic covering argument gives $\varepsilon^{-4}$.

Core statement (Lemma 10.2, deterministic). If for every feasible $\Delta=\theta-\theta^*$
$$Q_K(\theta^*+\Delta)-Q_K(\theta^*)\ \ge\ \langle\nabla Q_K(\theta^*),\Delta\rangle+\tfrac\kappa2\|\Delta\|_2^2,$$
and $Q_K(\hat\theta_K)\le Q_K(\theta^*)+\tau$, then
$$\boxed{\|\hat\theta_K-\theta^*\|_2\ \le\ \frac{2\|\nabla Q_K(\theta^*)\|_2}{\kappa}+\sqrt{\frac{2\tau}{\kappa}}}$$
A sufficient condition on compact convex $C$ is $\nabla^2Q_K\succeq\kappa I$ on $C$. No interior or zero-gradient assumption is needed.

Read it as: the loss can only go down by (gradient)$\times u$ when you move distance $u$, but curvature makes it go up by $\frac\kappa2u^2$; the minimizer cannot be farther than where these balance, $u\approx2g/\kappa$.

## Why it works

**Lemma 10.2.** Put $\Delta=\hat\theta_K-\theta^*$, $u=\|\Delta\|$, $g=\|\nabla Q_K(\theta^*)\|$. Then $\tau\ge Q_K(\hat\theta_K)-Q_K(\theta^*)\ge-gu+\frac\kappa2u^2$ (Cauchy-Schwarz), so $\frac\kappa2u^2\le gu+\tau$. The positive root gives $u\le\frac{g+\sqrt{g^2+2\kappa\tau}}\kappa\le\frac{2g}\kappa+\sqrt{\frac{2\tau}\kappa}$ (using $\sqrt{a+b}\le\sqrt a+\sqrt b$). The Hessian condition gives the quadratic lower bound by Taylor's formula with integral remainder along the segment from $\theta^*$ to $\theta$.

**Why the rate improves.** The covering argument (Prop. 10.1) controls $\sup_C|Q_K-Q|\sim K^{-1/2}$ and needs it below the population gap $a\varepsilon^2$, so $K\sim\varepsilon^{-4}$. Here the fluctuation enters multiplied by the error itself ($gu$ with $g\sim K^{-1/2}$), so $u\sim K^{-1/2}$, i.e. $K\sim\varepsilon^{-2}$.

**The two probabilistic inputs** (Theorem 10.1 for the exponential loss, $\phi=\tilde f$, $\|\phi\|_\infty\le F$, $\sup_{C,x}|\theta^T\phi|\le R$, $\Sigma=\mathbb E_{p_{\theta^*}}[\phi\phi^T]\succeq\lambda I$):
1. *Gradient at truth.* $\nabla L_K(\theta^*)=-\frac1K\sum_k\phi(x^k)e^{-\theta^{*T}\phi(x^k)}$ and $\mathbb E_{p_{\theta^*}}[\phi e^{-\theta^{*T}\phi}]=\mathbb E_U[\phi]/Z_U(\theta^*)=0$. Coordinates lie in $[-Fe^R,Fe^R]$; Hoeffding plus a union bound over $S$ coordinates (failure $\delta/2$): $\|\nabla L_K(\theta^*)\|_2\le\sqrt S\|\cdot\|_\infty\le Fe^R\sqrt{2S\log(4S/\delta)/K}$.
2. *Uniform curvature.* $\nabla^2L_K(\theta)=\frac1K\sum_ke^{-\theta^T\phi(x^k)}\phi\phi^T\succeq e^{-R}\hat\Sigma$. Entries of $\phi\phi^T$ lie in $[-F^2,F^2]$; Hoeffding with $t=\lambda/(2S)$ and a union over $S^2$ entries (failure $\delta/2$) needs $K\ge\frac{8S^2F^4}{\lambda^2}\log\frac{4S^2}\delta$ and gives $\|\hat\Sigma-\Sigma\|_{op}\le S\max_{ij}|(\hat\Sigma-\Sigma)_{ij}|\le\lambda/2$, so $\kappa=e^{-R}\lambda/2$.
3. *Combine* (union of the two events, probability $\ge1-\delta$): $\frac{2g}\kappa=\frac{4Fe^{2R}}\lambda\sqrt{\frac{2S\log(4S/\delta)}K}$, which is (31). Setting it $\le\varepsilon$: $K\ge\frac{32F^2e^{4R}S}{\lambda^2\varepsilon^2}\log\frac{4S}\delta$ (32).

## Variants and scaling up

- **Generic covering argument (the foil, Prop. 10.1):** assume $0\le q\le M$, $q$ $L$-Lipschitz in $\theta$, $Q(\theta)-Q(\theta^*)\ge a\|\theta-\theta^*\|^2$. Hoeffding + union over an $r$-net: $\max_v|Q_K-Q|\le t=M\sqrt{\log(2|V|/\delta)/(2K)}$; Lipschitz extends to $\sup_C|Q_K-Q|\le t+2Lr$; then $a u^2\le Q(\hat\theta)-Q(\theta^*)\le2t+4Lr$. Take $r=\frac{a\varepsilon^2}{16L}$ and $t\le\frac{a\varepsilon^2}4$: RHS $\le\frac34a\varepsilon^2$. Needs $K\ge\frac{8M^2}{a^2\varepsilon^4}\big(\log\frac2\delta+\log N(C,\frac{a\varepsilon^2}{16L})\big)$, with $N(C,r)\le(1+2D/r)^S$ by packing.
- **Approximate minimizers:** extra $\sqrt{2\tau/\kappa}=2\sqrt{e^R\tau/\lambda}$; choose optimization accuracy $\tau\sim\varepsilon^2\lambda e^{-R}$ to match statistical accuracy.
- **Sparse rates:** with curvature only along error directions, $\|\nabla Q_K(\theta^*)\|_\infty\le g_\infty$ and $\|\Delta\|_1\le\nu\|\Delta\|_2$, the same proof (Hölder instead of Cauchy-Schwarz) gives $u\le2\nu g_\infty/\kappa$; $\nu\le\sqrt{2s}$ if truth and estimate are both $s$-sparse.
- **From parameters to structure:** if every nonzero interaction exceeds $2\varepsilon$ and the error is $\le\varepsilon$ in every coordinate, thresholding at $\varepsilon$ recovers the edge set exactly.
- Same skeleton as the asymptotic Taylor argument ([[estimating-equation-asymptotics]]) but with explicit constants and no limit.

## Recognition

- "How many samples suffice for error $\le\varepsilon$ with probability $\ge1-\delta$?" for an M-estimator with a smooth convex loss.
- An $\varepsilon^{-4}$ vs $\varepsilon^{-2}$ comparison, or "why does the rate improve?".
- A quadratic inequality $\frac\kappa2u^2\le gu+\tau$ in a proof: solve for the positive root.
- "Recover the graph, not just the parameters": add a minimum signal strength and threshold.

## Applications

- **Prop. 10.1 (covering) and the packing bound:** net + Hoeffding + Lipschitz → $au^2\le2t+4Lr$ → $K\sim\varepsilon^{-4}$ (sources/6.7810/lec10-structure-learning-contd.pdf#p8, sources/6.7810/lec10-structure-learning-contd.pdf#p9, sources/6.7810/rec05.pdf#p4, sources/6.7810/rec05.pdf#p5).
- **Lemma 10.2:** loss comparison + Cauchy-Schwarz → quadratic → root (sources/6.7810/lec10-structure-learning-contd.pdf#p9).
- **Theorem 10.1 (exponential loss):** mean-zero gradient (tilt cancels) + Hoeffding over $S$ coordinates; Hessian $\succeq e^{-R}\hat\Sigma$ + Hoeffding over $S^2$ entries; Lemma 10.2 → (31), (32). The covering constants also hold ($M=e^R$, $L=\sqrt SFe^R$, $a=e^{-R}\lambda/2$), so the gain is from the argument, not the assumptions (sources/6.7810/lec10-structure-learning-contd.pdf#p10, sources/6.7810/lec10-structure-learning-contd.pdf#p11).
- **Approximate minimizer bound** (sources/6.7810/lec10-structure-learning-contd.pdf#p11).
- **Example 10.3 (nodewise Ising):** conditional centring $x_j(x_i-\frac12)$ keeps the gradient mean-zero; $S=N$, $F=\frac12$, $C_i=\{\|\vartheta\|_1\le(d+1)B\}$, $R=(d+1)B/2$; replace $\delta$ by $\delta/N$ for all rows; then sparse rate and thresholding at $\varepsilon$ (sources/6.7810/lec10-structure-learning-contd.pdf#p12).

## Facets

- statement
- derivation
- recognition
- applications
- loss-comparison-quadratic-root
- hessian-implies-quadratic-lower-bound
- gradient-at-truth-mean-zero
- hoeffding-union-over-coordinates
- hessian-lower-bound-via-entrywise-hoeffding
- covering-net-union-bound
- packing-bound
- eps-minus-4-vs-eps-minus-2
- optimization-vs-statistical-accuracy
- sparse-rate-l1-l2-ratio
- threshold-for-edge-recovery

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
