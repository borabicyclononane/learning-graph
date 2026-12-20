---
id: integration-by-parts-trick
title: Integration by parts: Stein identity and score matching
areas: [6.7810, sciml]
prereqs: []
confusable: [score-function-identities, tweedie-denoising]
shares_idea: [tweedie-denoising, partition-function-free-surrogates, score-function-identities]
sources: [sources/6.7810/lec22-score-matching.pdf#p1, sources/6.7810/lec22-score-matching.pdf#p2, sources/6.7810/lec22-score-matching.pdf#p3, sources/6.7810/lec22-score-matching.pdf#p4, sources/6.7810/lec22-score-matching.pdf#p5, sources/6.7810/lec22-score-matching.pdf#p6, sources/6.7810/lec22-score-matching.pdf#p7, sources/6.7810/lec22-score-matching.pdf#p8]
---

## Statement

The move: when an expectation under $p$ contains the score $s_p=\nabla\log p=\nabla p/p$ (often unknown), **integrate by parts against $p$**: since $p\,s_p=\nabla p$, the derivative moves off $p$ onto the test function and the boundary term vanishes. This trades $\mathbb{E}_p[g\cdot s_p]$ for $-\mathbb{E}_p[\nabla\cdot g]$, which only needs samples from $p$.

For a **regular** $p$ ($C^1$, strictly positive) the Stein operator is $\mathcal T_p(g)=g'+g\,s_p$ in $d=1$ (LS.1.3), $\mathcal T_p(g)=\nabla\cdot g+g\cdot s_p$ in $\mathbb{R}^d$. **Proposition LS.2 (Stein identity)**: if $\mathbb{E}_p|g'|,\mathbb{E}_p|g\,s_p|<\infty$ and $g(x)p(x)\to0$ as $|x|\to\infty$,
$$\boxed{\mathbb{E}_{X\sim p}\big[\nabla\cdot g(X)+g(X)\cdot s_p(X)\big]=0}\qquad(\text{LS.1.6, LS.1.7})$$

Read it as: $\mathcal T_p(g)=\nabla\cdot(pg)/p$, so its mean under $p$ is the integral of a divergence, which is zero. Standard normal: $s_p(z)=-z$, so $\mathbb{E}[g'(Z)-Zg(Z)]=0$ (LS.1.5).

## Why it works

$d=1$: $\mathbb{E}_p[g'+gs_p]=\int(g'p+gp')dx=\int\frac{d}{dx}(pg)dx=\lim_{b\to\infty,a\to-\infty}[p(b)g(b)-p(a)g(a)]=0$. In $\mathbb{R}^d$: the same coordinate by coordinate (divergence theorem). The integrability conditions make the split of the integral legal; the decay condition kills the boundary term.

**Under a different law (Lemma LS.1).** Apply $\mathcal T_q$ under $p$ and use the identity for $\mathcal T_p$:
$$\mathbb{E}_p[\mathcal T_qg]=\mathbb{E}_p[\nabla\cdot g]+\mathbb{E}_p[g\cdot s_q]=-\mathbb{E}_p[g\cdot s_p]+\mathbb{E}_p[g\cdot s_q]=\langle g,s_q-s_p\rangle_{L^2(p)}.$$
Only the score mismatch survives.

## Variants and scaling up

- **Gaussian / Stein's lemma**: $N(\mu,\sigma^2)$ has $s_p=-(x-\mu)/\sigma^2$, so $\mathbb{E}[(X-\mu)g(X)]=\sigma^2\mathbb{E}[g'(X)]$. Tweedie's formula is the same Gaussian integration by parts done on the convolution integral ([[tweedie-denoising]]).
- **Stein discrepancy** (optional §1.2.2*): for $\mathcal G$ inside the $p$-Stein class, $S_{\mathcal G}(p\|q):=\sup_{g\in\mathcal G}|\mathbb{E}_p[\mathcal T_qg]|=\sup_{g}|\langle g,s_q-s_p\rangle_{L^2(p)}|$ (LS.1.10). Rich $\mathcal G$ needed for $S_{\mathcal G}=0\Rightarrow p=q$.
- **Stein's method**: proving CLTs by bounding Stein discrepancies (mentioned only).
- Fisher score analogue: $\mathbb{E}_\theta[\nabla_\theta\log p_\theta]=0$ is "derivative of $\int p_\theta=1$", a different identity (differentiate in the parameter, not in $x$); see [[score-function-identities]].
- Same goal (avoid the normalizer) by a different route: pseudo-likelihood / conditionals ([[partition-function-free-surrogates]]).

## Recognition

- An objective or expectation contains $\mathbb{E}_p[\,\cdot\,s_p]$ with $p$ unknown but sampled: integrate by parts.
- Gaussian expectations $\mathbb{E}[Zg(Z)]$ or $\mathbb{E}[(X-\mu)g(X)]$: replace by $\mathbb{E}[g']$.
- "Show $\mathbb{E}_p[\ldots]=0$" where the integrand is $(pg)'/p$.
- A divergence written as a sup over test functions of $\mathbb{E}_p[\mathcal T_qg]$.
- Score-matching objective with $\|s_q\|^2+2\nabla\cdot s_q$ (trace of the Hessian of $\log q$).

## Applications

- **Direct (Hyvärinen) score matching, Proposition LS.1**: Fisher divergence $D_F(p\|q)=\frac12\|s_p-s_q\|^2_{L^2(p)}$ (LS.1.1b); the empirical version (LS.1.1c) needs the unknown $s_{p^\star}$. Expand $2D_F=\|s_q\|^2-2\mathbb{E}[s_q\cdot s_p]+\|s_p\|^2$ → Stein identity with $g=s_q$ turns $-2\mathbb{E}[s_q\cdot s_p]$ into $2\mathbb{E}[\nabla\cdot s_q]$ →
$$D_F(p^\star\|q)=\tfrac12\mathbb{E}_{p^\star}\big[\|s_q\|^2+2\nabla\cdot s_q\big]+C(p^\star)\ (\text{LS.1.2a}),\qquad\widehat R_n(q)=\frac1n\sum_i\big(\|s_q(X_i)\|^2+2\nabla\cdot s_q(X_i)\big)\ (\text{LS.1.2b}).$$
Cost: $d$ second derivatives $\partial^2\log q/\partial x_j^2$ per sample, plus $\theta$-gradients; motivates denoising score matching (sources/6.7810/lec22-score-matching.pdf#p2, sources/6.7810/lec22-score-matching.pdf#p3, sources/6.7810/lec22-score-matching.pdf#p4, sources/6.7810/lec22-score-matching.pdf#p6).
- **Fisher divergence properties**: $D_F\ge0$, $=0$ iff $s_p=s_q$ iff $p\propto q$ iff $p=q$; not symmetric (sources/6.7810/lec22-score-matching.pdf#p2).
- **Score matching on a Gaussian family**: $q=N(\mu,\sigma^2)$, $\tau=1/\sigma^2$: $\widehat R_n=\frac1n\sum(\tau^2(X_i-\mu)^2-2\tau)$ → $\hat\mu=\bar X$, $\hat\sigma^2=\frac1n\sum(X_i-\bar X)^2$, the MLE, without the normalizer.
- **Fisher divergence is a Stein discrepancy**: $\mathcal G=\{p\text{-Stein},\|g\|_{L^2(p)}\le1\}$, Stein class dense → sup of a linear functional over the unit ball is the norm → $D_F=\frac12S^2_{\mathcal G}$ (sources/6.7810/lec22-score-matching.pdf#p7, sources/6.7810/lec22-score-matching.pdf#p8).
- **Sample-quality check with known $s_p$ (Ex. LS.2)**: $\frac1n\sum_i\{g'(X_i)+g(X_i)s_p(X_i)\}$ is unbiased for $\mathbb{E}_q[\mathcal T_pg]$; maximise over $g$ (sources/6.7810/lec22-score-matching.pdf#p6, sources/6.7810/lec22-score-matching.pdf#p7).
- **Gaussian moments**: $g(z)=z^n$ → $\mathbb{E}Z^{n+1}=n\mathbb{E}Z^{n-1}$ → $\mathbb{E}Z^2=1$, $\mathbb{E}Z^4=3$, $\mathbb{E}Z^6=15$.
- Quiz coverage: none.

Note (errata): (LS.1.1a) defines $D_F=\mathbb{E}_p\|\nabla\log p-\nabla\log q\|^2$ without the $\frac12$ that (LS.1.1b) and everything after use; take $D_F=\frac12\|s_p-s_q\|^2_{L^2(p)}$.

Note (errata): the proof of Prop LS.1 (LS.1.8) expands $\|s_p-s_q\|^2$ with $+2\mathbb{E}[s_q\cdot s_p]$; the cross term is $-2\mathbb{E}[s_q\cdot s_p]$. It also writes $-\mathbb{E}[\nabla s_q]$ for $-\mathbb{E}[\nabla\cdot s_q]$.

Note (errata): the proof of Prop LS.2 says "$a\to+\infty$"; it is $a\to-\infty$. In §1.2.2* "$S_{\mathcal G}(p\|q)=0$ since each $g$ is $p$-Stein" should read $S_{\mathcal G}(p\|p)=0$.

PDE applications: the score toy used to build intuition for PDE generative models.

- **PBDL score-matching notebook**: a Gaussian-mixture toy with analytic scores, a learned score network compared with the reference score field, and the observation that the score avoids the normalising constant: only samples are needed, and denoising score matching (perturbing samples by Gaussian noise, Vincent 2011) supplies the targets (sources/sciml/pbdl-book/probmodels-score.ipynb#cell0, #cell5, #cell10; notebook, no official solution).

## Facets

- statement
- derivation
- recognition
- applications
- regular-density
- stein-operator-definition
- boundary-term-vanishes
- gaussian-stein-identity
- multivariate-divergence-form
- fisher-divergence-definition
- cross-term-via-stein-identity
- empirical-score-matching-objective
- second-derivative-cost
- stein-discrepancy-as-score-inner-product
- fisher-as-stein-discrepancy
- gaussian-moment-recursion
- score-toy-gaussian-mixture

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
