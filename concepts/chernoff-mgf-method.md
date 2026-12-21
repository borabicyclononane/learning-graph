---
id: chernoff-mgf-method
title: Chernoff's method: exponentiate, Markov, tensorize, optimize
areas: [6.7720, probability]
prereqs: []
confusable: [subgaussian-subexponential, martingale-concentration]
shares_idea: [score-function-identities, exponential-family, change-of-measure, entropy-kl-mi, empirical-average-estimators, optional-stopping]
sources: [sources/6.7720/lec06.pdf#p1, sources/6.7720/lec06.pdf#p2, sources/6.7720/lec06.pdf#p3, sources/6.7720/lec06.pdf#p4, sources/6.7720/lec06.pdf#p5, sources/6.7720/lec06.pdf#p6, sources/6.7720/pset1.pdf#p1, sources/6.7720/pset2.pdf#p1, sources/6.7720/pset2.pdf#p2, sources/6.7720/pset2.pdf#p3, sources/6.7720/pset3.pdf#p1, sources/6.7720/pset3.pdf#p2, sources/6.7720/lec21.pdf#p6, sources/6.7810/lec10-structure-learning-contd.pdf#p11, sources/6.7810/pset2.pdf#p2, https://alex-damian.github.io/18-s995#homework-0]
---

## Statement

The move: to get an **exponentially small** tail for a sum (or for anything whose moment generating function you can control), apply Markov's inequality not to $X$ but to $e^{sX}$, factor the MGF using independence, bound each factor, then optimize over $s>0$. Chebyshev only sees pairwise independence; the MGF sees joint independence, and that is what buys $e^{-cnt^2}$ instead of $1/(nt^2)$.

The recipe (lec06 p4): (i) Markov on $\exp(s\cdot X)$ for some $s>0$; (ii) invoke a bound on the MGF; (iii) optimize over $s$. In formulas, with the cumulant generating function $\psi_X(s)=\log\mathbb E[\exp(sX)]$,
$$\Pr[X-\mathbb EX\ge t]\le\inf_{s>0}e^{-st}\,\mathbb E\,e^{s(X-\mathbb EX)}=\exp\Big(-\sup_{s>0}\{st-\psi_{X-\mathbb EX}(s)\}\Big),\qquad\psi_{\sum_iX_i}=\sum_i\psi_{X_i}\ \text{(independence)}.$$

**Hoeffding's Lemma 2.3.** If $X\in[a,b]$ a.s., then $\mathbb E[\exp(s(X-\mathbb E X))]\le\exp\big(\frac{s^2}{2}(\frac{b-a}{2})^2\big)$.

**Theorem 2.1 (Chernoff-Hoeffding).** $X_1,\dots,X_n$ independent, $X_i\in[a_i,b_i]$ a.s., $\overline X_n=\frac1n\sum_iX_i$:
$$\boxed{\Pr\big[\overline X_n-\mathbb E\overline X_n\ge t\big]\le\exp\Big(-\frac{2n^2t^2}{\sum_{i=1}^n(b_i-a_i)^2}\Big),\quad t\ge0}$$
and, applied to $-\overline X_n$ and specialised to i.i.d., $\Pr[|\overline X_n-\mathbb E\overline X_n|\ge t]\le2\exp(-\frac{2nt^2}{(b-a)^2})$ (eq. (1)).

Read it as: a bounded variable behaves, in its MGF, like a Gaussian with variance $(\frac{b-a}2)^2$; independent pieces multiply MGFs, so variance proxies add; the optimized Markov bound then gives a Gaussian-shaped tail. The range $(\frac{b-a}{2})^2$ is only a *proxy* for the variance (equal only for the two-point law on $\{a,b\}$; Remark 1, p2), which is the hook for Bernstein ([[subgaussian-subexponential]]).

## Why it works

**Step 1: Markov on the exponential (lec06 p5).** For any $s>0$, $\{\overline X_n-\mathbb E\overline X_n\ge t\}=\{e^{s(\overline X_n-\mathbb E\overline X_n)}\ge e^{st}\}$ since $x\mapsto e^{sx}$ is increasing; Markov gives $\Pr\le e^{-st}\,\mathbb E\,e^{s(\overline X_n-\mathbb E\overline X_n)}$.

**Step 2: tensorize.** $s(\overline X_n-\mathbb E\overline X_n)=\sum_i\frac sn(X_i-\mathbb EX_i)$, and independence turns the expectation of the product into $\prod_i\mathbb E\exp(\frac sn(X_i-\mathbb EX_i))$.

**Step 3: bound each factor** by Lemma 2.3 at parameter $s/n$: the product is at most $\exp\big(\frac{s^2}{2n^2}\sum_i(\frac{b_i-a_i}2)^2\big)$.

**Step 4: optimize.** The exponent $\frac{s^2}{8n^2}\sum_i(b_i-a_i)^2-st$ is a parabola in $s$, minimized at $s^*=\frac{4n^2t}{\sum_i(b_i-a_i)^2}$, with value $-\frac{2n^2t^2}{\sum_i(b_i-a_i)^2}$.

**Proof of Hoeffding's lemma (lec06 p3-4, conceptual version).** Shift so $\mathbb EX=0$; the claim is $\psi_X(s)\le\frac{s^2}{2}(\frac{b-a}{2})^2=:f(s)$.
- *Exponential tilt (Claim 2.4).* Define $Y_s$ by $\Pr[Y_s=z]=\Pr[X=z]e^{sz}/\mathbb E[e^{sX}]$. Differentiating, $\psi_X'(s)=\frac{\mathbb E[Xe^{sX}]}{\mathbb E[e^{sX}]}=\mathbb E[Y_s]$ and $\psi_X''(s)=\frac{\mathbb E[X^2e^{sX}]}{\mathbb E[e^{sX}]}-\big(\frac{\mathbb E[Xe^{sX}]}{\mathbb E[e^{sX}]}\big)^2=\mathrm{Var}(Y_s)\ge0$. So $\psi_X$ is convex.
- *Variance of a bounded variable.* $Y_s$ has the same support as $X$, inside $[a,b]$, so $\mathrm{Var}(Y_s)\le(\frac{b-a}2)^2$ (the variance of a $[a,b]$-valued variable is at most $\mathbb E(Y-\frac{a+b}2)^2\le(\frac{b-a}2)^2$). Hence $(f-\psi_X)''=(\frac{b-a}{2})^2-\mathrm{Var}(Y_s)\ge0$: $f-\psi_X$ is convex.
- *Matching at 0.* $f(0)=\psi_X(0)=0$ and $f'(0)=0=\mathbb E[Y_0]=\mathbb EX=\psi_X'(0)$.
- *Convex comparison (Claim 2.5, proof App. A p5-6).* If $h=f-g$ is convex with $h(x^*)\ge0$, $h'(x^*)=0$, then $x^*$ minimizes $h$ (or: $h$ lies above its tangent at $x^*$), so $h\ge0$ everywhere. Apply at $x^*=0$.

**Why $e^{sX}$ beats $X^k$ only in practice (pset2 Ex1(c,d)).** $k$-th moment Markov gives $\Pr[|X-\mathbb EX|\ge t]\le\mu_k/t^k$. With $Y=|X-\mathbb EX|$, expanding the MGF:
$$\frac{\mathbb E e^{sY}}{e^{st}}=\sum_{k\ge0}\underbrace{\frac{(st)^ke^{-st}}{k!}}_{\text{Poisson}(st)\text{ weights}}\cdot\frac{\mathbb E[Y^k]}{t^k}\ \ge\ \inf_k\frac{\mathbb E[Y^k]}{t^k},$$
a convex combination of the moment bounds, so the best moment bound is always at least as sharp (solution sketch, taught directly; no official solution). The MGF wins anyway because it **tensorizes**: moments of sums are messy, MGFs of independent sums multiply.

## Variants and scaling up

- **Two-sided**: apply to $-X$ and add, paying a factor 2 (eq. (1)).
- **Exact MGFs instead of Hoeffding's lemma.** Bernoulli: $\mathbb E e^{sS_n}=(1+p(e^s-1))^n\le e^{\mu(e^s-1)}$, $\mu=pn$. Optimizing at $s=\ln(t/\mu)$ gives the **Poisson-type tail** $\Pr[S_n>t]\le\exp\big((t-\mu)-t\ln\frac t\mu\big)$ for $t\ge\mu$ (pset3 Ex1(b)). Its exponent is $-D(\mathrm{Poi}(t)\|\mathrm{Poi}(\mu))=-(t\ln\frac t\mu-t+\mu)$: the optimized Chernoff exponent is a KL divergence, and Cramér's matching lower bound tilts the law so the rare event becomes typical (optional depth: Boucheron-Lugosi-Massart ch. 2). This is the [[entropy-kl-mi]] and [[change-of-measure]] bridge.
- **Multiplicative Chernoff** for sums of $\{0,1\}$ variables: $\Pr[|X-\mathbb EX|\ge\delta\mathbb EX]\le2\exp(-\frac{\delta^2}{3}\mathbb EX)$, $0<\delta<1$ (given as a usable fact in pset2 Ex3). Use it when the mean is small: the window scales with $\sqrt{\mathbb EX}$, not $\sqrt n$.
- **Sub-Gaussian / sub-exponential classes** package step 3 once and for all: any variable with $\mathbb E e^{s(X-\mathbb EX)}\le e^{K^2s^2/2}$ (all $s$, or only $|s|\le1/K$) plugs straight in ([[subgaussian-subexponential]]).
- **Martingales**: replace "independence" in step 2 by peeling conditional MGFs one increment at a time (Azuma; [[martingale-concentration]]).
- **The tilt is an exponential family**: $\{Y_s\}$ has log-partition $\psi_X$, and Claim 2.4 is exactly "derivatives of the log-partition are the mean and variance of the sufficient statistic" ([[exponential-family]], [[score-function-identities]]).
- **Anticoncentration (lec06 §3, vocab).** Berry-Esseen: $\sup_t|\Pr[\frac{\sqrt n}{\sigma}(\overline X_n-\mu)\le t]-\Pr[g\le t]|\le C\gamma/\sqrt n$, $\gamma=\mathbb E|X-\mu|^3/\sigma^3$. It cannot give exponential tails (additive $O(1/\sqrt n)$ error) but gives *lower* bounds: $\Pr[|\overline X_n-\mu|\ge\Omega(\sqrt{\mathrm{Var}\,\overline X_n})]\ge\Omega(1)$ (lec06 p5).

## Recognition

- A union bound over exponentially many events (cuts, subsets, spin vectors, net points): you need $e^{-\Omega(n)}$ per event, so Chebyshev is hopeless and Chernoff is the tool.
- Sum of independent bounded (or Bernoulli, Poisson, Gaussian) pieces with a deviation of order $\sqrt n$ or larger.
- "The variance is fine but the bound is too weak": you are using only pairwise independence (Chebyshev is sharp there; pset1 Ex1(d)).
- Sparse sums (mean $d$ constant, $n\to\infty$): Hoeffding's range proxy wastes everything; use the exact Bernoulli MGF / Poisson tail or multiplicative Chernoff.
- A question about the shape of $\psi(s)$ (convexity, derivatives) or about "tilting": exponential tilt.

## Applications

- **Chernoff-Hoeffding**, Theorem 2.1 and eq. (1), proof via Lemma 2.3 and Claims 2.4-2.5 (sources/6.7720/lec06.pdf#p2, #p3, #p4, #p5, #p6).
- **MAXCUT of $G(n,1/2)$ (Thm 2.2).** Fixed cut $(S,\bar S)$: $|S||\bar S|$ independent Ber(1/2) edges, mean $\le n^2/8$, so $\Pr[E(S,\bar S)\ge\frac{n^2}8+t]\le\exp(-\frac{2t^2}{|S||\bar S|})\le e^{-8(t/n)^2}$. At $t=\frac12n^{3/2}$ this is $e^{-2n}$; a union bound over $\le2^n$ cuts gives failure probability $\le2^ne^{-2n}\le2^{-n}$ (sources/6.7720/lec06.pdf#p2, #p3). Worked numbers: $n=100$ gives threshold $1250+500=1750$ against a mean $\le1250$, failure $\le2^{-100}$. See [[union-bound-epsilon-net]].
- **Chebyshev is sharp for pairwise independence** [pset]: $X_i=(-1)^{\langle v_i,x\rangle}$ over the $n=2^m-1$ nonzero $v_i\in\{0,1\}^m$ are pairwise uncorrelated, and $\Pr[S_n\ge n]\ge\frac1{n+1}$ against Chebyshev's $\frac1n$ (pset1 Ex1(d); sources/6.7720/pset1.pdf#p1; no official solution). Motivation in lec06 §1 (sources/6.7720/lec06.pdf#p1).
- **Moments beat the MGF but the MGF tensorizes** [pset]: pset2 Ex1(c,d), Poisson-weights identity above (sources/6.7720/pset2.pdf#p1; no official solution).
- **Median of means** [pset]: with only finite variance, $N=O(\frac{\sigma^2}{\epsilon^2}\log\frac1\delta)$ samples suffice for $\Pr[|\hat\mu-\mu|\ge\epsilon]\le\delta$ (pset2 Ex2(b), hint "take a median"). Solution sketch (taught directly; no official solution): split into $k\asymp\log\frac1\delta$ blocks of size $\asymp\sigma^2/\epsilon^2$ so each block mean fails with probability $\le\frac14$ by Chebyshev; the median fails only if at least $k/2$ blocks fail, which Hoeffding on the $k$ independent failure indicators bounds by $e^{-2k(1/4)^2}=e^{-k/8}$ (sources/6.7720/pset2.pdf#p2). Also a variant for [[empirical-average-estimators]].
- **$G(n,p)$ with $p\ge100\ln n/n$ is an expander** [pset]: multiplicative Chernoff gives degrees in $[d/2,2d]$ and, per set $S$ with $|S|\le n/2$, $E(S,\bar S)\ge d|S|/100$ with probability $\ge1-n^{-c|S|}$, $c>2$; a union over $\binom nk$ sets per size $k$ finishes (pset2 Ex3(a)-(d); sources/6.7720/pset2.pdf#p2, #p3; no official solution). The conductance language is [[conductance-cheeger]].
- **Max degree of $G(n,d/n)$ is $\Theta(\ln n/\ln\ln n)$** [pset]: Poisson-type tail (pset3 Ex1(b)) plus a union bound over $n$ vertices (pset3 Ex1(c)); feeds the sparse-Wigner operator-norm bound $\|M\|_{op}\le\max_i\sum_j|M_{ij}|$ (sources/6.7720/pset3.pdf#p1, #p2; no official solution).
- **18.S995 HW0 Probability part 3** [assignment]: for $\sigma$-sub-Gaussian $X$, Markov on $e^{\lambda X}$ and optimize to get $\Pr[X\ge t]\le e^{-t^2/(2\sigma^2)}$ (https://alex-damian.github.io/18-s995#homework-0, read via web summary; no official solution).
- **6.7810 uses**: Hoeffding is the probabilistic input to the gradient-and-curvature sample-size bound (lec10 §10.6.2: Hoeffding plus a union bound over $S$ coordinates, sources/6.7810/lec10-structure-learning-contd.pdf#p11) and to pset2 P2.2(b) (sources/6.7810/pset2.pdf#p2). See [[finite-sample-curvature-argument]].
- **MGF-ODE in Stein's method for Markov chains**: the proof of lec21 Thm 2.2 bounds $\psi'(s)\le C|s|$, integrates to $\psi(s)\le Cs^2/2$, then applies Markov to $e^{sf}$ (sources/6.7720/lec21.pdf#p6; [[lipschitz-concentration-isoperimetry]]).
- **18.S995 mean-field limit**: Theorem 1's sampling error is Hoeffding plus a union bound over $T+1$ time points (lecture-04 notes p6, https://alex-damian.github.io/18-s995/notes/lecture-04.pdf; per the U08 proposal, not re-read here). Prereq for [[mean-field-particle-limit]].
- **PINN generalisation gap**: Hoeffding plus a covering-number union bound (from De Ryck-Mishra, Acta Numerica survey, arXiv 2402.10926, Thm 6.2; per the U17 proposal, not re-read here). See [[pinn-error-analysis]].

Note (errata): Thm 2.2 (p2) prints the threshold as $(1+\frac1{2\sqrt n})\frac{n^2}8$, but $t=\frac12n^{3/2}$ gives $\frac{n^2}{8}+\frac12n^{3/2}=(1+\frac4{\sqrt n})\frac{n^2}8$. The last display of the Thm 2.1 proof (p5) writes $\Pr[X\ge t]$ for $\Pr[\overline X_n-\mathbb E\overline X_n\ge t]$.

## Facets

- statement
- derivation
- recognition
- applications
- markov-on-exponential
- mgf-tensorizes
- optimize-s
- hoeffding-lemma
- cgf-exponential-tilt
- convex-comparison-lemma
- range-is-only-a-variance-proxy
- two-sided-factor-2
- exponential-tail-beats-union-bound
- chebyshev-uses-only-pairwise
- moments-beat-mgf-but-mgf-tensorizes
- median-of-means-boosting
- multiplicative-chernoff
- poisson-chernoff-kl-rate
- anticoncentration-berry-esseen

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-21 (core, optimize-s): Rebuilt Chebyshev from Markov and tensorized via independence unaided; stuck at s=1 (no free parameter), expected per-edge MGF factor <1, dropped the e^t denominator
- 2026-12-21 (core, optimize-s): Narrowing 1: recovered denominator and exponent Bn^2/4 - Cn^1.5 correctly, saw numerator wins; did not find the free parameter s
- 2026-12-21 (core, optimize-s): Narrowing 2: derived the exponential family e^{sx} via Cauchy unaided; omitted monotone g (s>0); claimed s scales cost and gain equally
- 2026-12-21 (core, optimize-s): Narrowing 3: found quadratic cost, proved cosh x <= e^{x^2} by coefficients unaided; slip at s=1/n (gain is c sqrt n, not cn), guessed s instead of optimizing
- 2026-12-21 (core, optimize-s): Closed max cut: s=1/sqrt n by scaling, c > ln2 + 1/16 (correct). Practice, not a check: same session as hints. Did not minimize over s; ask cold later for the tail's shape in t
