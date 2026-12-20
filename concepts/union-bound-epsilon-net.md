---
id: union-bound-epsilon-net
title: Union bound over a finite class or an epsilon-net (exponent vs log-count)
areas: [6.7720, probability, 18.S995]
prereqs: [chernoff-mgf-method]
confusable: []
shares_idea: [subgaussian-subexponential, finite-sample-curvature-argument, ntk-linearization]
sources: [sources/6.7720/lec06.pdf#p3, sources/6.7720/lec07.pdf#p3, sources/6.7720/lec07.pdf#p5, sources/6.7720/lec07.pdf#p6, sources/6.7720/lec07.pdf#p7, sources/6.7720/pset2.pdf#p3, sources/6.7720/pset3.pdf#p2, sources/6.7810/lec10-structure-learning-contd.pdf#p8, sources/6.7810/lec10-structure-learning-contd.pdf#p9, sources/6.7810/lec10-structure-learning-contd.pdf#p11, sources/6.7810/rec05.pdf#p4, sources/6.7810/rec05.pdf#p5, sources/6.7810/pset2.pdf#p2, sources/6.7810/pset2.pdf#p3, https://alex-damian.github.io/18-s995#homework-0, https://alex-damian.github.io/18-s995/notes/lecture-03.pdf]
---

## Statement

The move: to control a **max or sup over many random quantities** with complicated dependence between them, (1) get an exponentially small tail for each fixed index, (2) if the index set is infinite, replace it by a finite $\delta$-net, paying either a factor $\frac1{1-\delta}$ (self-bounding) or an additive $L\delta$ (Lipschitz), and (3) union bound. It works exactly when **the tail exponent beats the log of the number of events**.

$$\boxed{\Pr\Big[\sup_{\theta}Z_\theta\ge t\Big]\le|\mathcal N_\delta|\cdot\max_{\theta\in\mathcal N_\delta}\Pr\big[Z_\theta\ge(1-\delta)t\big],\qquad|\mathcal N_\delta(S^{n-1})|\le\Big(1+\frac2\delta\Big)^n}$$

The two lemmas for the sphere (lec07 p6):
- **Lemma 3.3 (net approximation).** If $\mathcal N\subseteq S^{n-1}$ is a $\delta$-covering, $0<\delta<1$, then for any matrix $J$: $\max_{\varphi\in\mathcal N}\|J\varphi\|_2\le\|J\|_{op}\le\frac1{1-\delta}\max_{\varphi\in\mathcal N}\|J\varphi\|_2$.
- **Lemma 3.4 (covering number).** $S^{n-1}$ has a $\delta$-covering with at most $(1+\frac2\delta)^n$ points.

Read it as: the union bound is free if each event costs $e^{-cn}$ and there are only $e^{c'n}$ events with $c'<c$. A net makes an infinite set "exponentially finite" (dimension $n$ gives $e^{O(n)}$ points), so any per-point tail of the form $e^{-\Omega(n)}$ with a large enough constant survives. In $d$ dimensions with $N$ points, you need tail exponent $\gtrsim\log N$, i.e. sample sizes $\gtrsim\log N$ or $d\log(1/\delta)$.

## Why it works

**Union bound + net (lec07 Thm 3.2 proof, p6).** By Lemma 3.3, $\{\|J\|_{op}\ge\gamma\hat\sigma\}\subseteq\bigcup_{\varphi\in\mathcal N}\{\|J\varphi\|_2\ge(1-\delta)\gamma\hat\sigma\}$; the union bound turns the probability of the union into a sum of at most $(1+2/\delta)^n$ terms.

**Lemma 3.3: the self-bound, and why it is not circular (lec07 p5-6).** Let $\psi\in S^{n-1}$ attain $\|J\psi\|_2=\|J\|_{op}$ (compactness) and pick $\varphi\in\mathcal N$ with $\|\varphi-\psi\|\le\delta$. Then $\|J\|_{op}\le\|J\varphi\|+\|J(\psi-\varphi)\|\le\max_{\mathcal N}\|J\varphi\|+\delta\|J\|_{op}$; rearrange. The lecture worries that $\varphi\mapsto\|J\varphi\|$ has Lipschitz constant $\|J\|_{op}$, the very thing being bounded: the rearrangement absorbs it, so the unknown appears on both sides and is solved for.

**Lemma 3.4: maximal packing is a covering, then volume (lec07 p7).**
- Take an inclusion-maximal $\delta$-packing $\mathcal N$ (pairwise distances $>\delta$; greedy). If some $\psi$ were at distance $>\delta$ from all of $\mathcal N$, it could be added, contradicting maximality. So $\mathcal N$ is a $\delta$-covering.
- The balls $B(\varphi,\delta/2)$, $\varphi\in\mathcal N$, are disjoint (triangle inequality and $\delta$-separation) and lie in $B(0,1+\delta/2)$. Comparing volumes, $|\mathcal N|(\delta/2)^n\le(1+\delta/2)^n$, i.e. $|\mathcal N|\le(1+2/\delta)^n$.

**Bilinear version (18.S995 HW0, Lemma 1).** For $W\in\mathbb R^{m\times d}$ and $\delta$-nets of both spheres: with $u,v$ the top singular vectors and $\hat u,\hat v$ net points within $\delta$,
$u^\top Wv=\hat u^\top W\hat v+(u-\hat u)^\top Wv+\hat u^\top W(v-\hat v)\le\max_{\text{nets}}\hat u^\top W\hat v+2\delta\|W\|_{op}$, so $\|W\|_{op}\le\frac1{1-2\delta}\max\hat u^\top W\hat v$. At $\delta=\frac14$: factor 2, and nets of size $9^m$, $9^d$ (the proof outline is on the HW page; the algebra here is taught directly).

**Lipschitz extension variant (6.7810 Prop 10.1).** If $\theta\mapsto Q_K(\theta)$ and $Q(\theta)$ are both $L$-Lipschitz, a bound on an $r$-net extends to all of $C$ with an additive $2Lr$: $\sup_C|Q_K-Q|\le t+2Lr$ (sources/6.7810/lec10-structure-learning-contd.pdf#p8).

## Variants and scaling up

- **Finite classes need no net**: cuts ($2^n$), spin vectors ($2^n$), pairs ($N^2$), vertices ($n$), $k$-subsets ($\binom nk\le n^k$).
- **Choose $\delta$ a constant** (e.g. $\frac12$), which makes the net $e^{O(n)}$, then raise the threshold $\gamma$ until the per-point exponent wins (lec07 p6).
- **Weighted counting**: sum over sizes, $\sum_k\binom nk\cdot n^{-ck}$, works when the per-set tail improves with the set size (pset2 Ex3(b)-(c)).
- **Entrywise to operator norm**: union over $n^2$ entries, then $\|A\|_{op}\le\|A\|_F\le n\max_{ik}|A_{ik}|$ (crude but often enough; 18.S995 NTK).
- **Union over sparse supports**: $\binom dk$ supports times a net on each $k$-dimensional piece gives $k\log d$ instead of $d$ in the exponent (6.7810 pset2 P2.2(e)).
- When the union bound is too lossy (correlated events), refine by chaining (lec07 Remark 2, vocab only).

## Recognition

- "With high probability, for all $\theta$ simultaneously" / "uniformly over" / "sup over the sphere" / "operator norm of a random matrix".
- Max over exponentially many objects (cuts, subsets, assignments): check whether the per-object exponent is $\Omega(n)$ with a large enough constant.
- A sample-size bound with a $\log N$, $\log(1/\delta)$, $d\log(1/\epsilon)$ or $\log\binom dk$ term: that term is the log-count of a union bound.
- Infinite parameter set plus Lipschitz (or self-bounding) dependence on the parameter: net it.

## Applications

- **Finite-class unions in 6.7720**: MAXCUT, $2^n$ cuts against $e^{-2n}$ (sources/6.7720/lec06.pdf#p3); SK tail, $2^n$ spins against $e^{-\gamma^2n}$ (sources/6.7720/lec07.pdf#p5); maximal inequality tail $ne^{-t^2/2\hat\sigma^2}$ (sources/6.7720/lec07.pdf#p3); expander, union over $k$-sets with per-set failure $n^{-ck}$, $c>2$ [pset] (pset2 Ex3(b)-(d); sources/6.7720/pset2.pdf#p3); JL over $N^2$ pairs [pset] (pset2 Ex4(b); sources/6.7720/pset2.pdf#p3); max degree over $n$ vertices [pset] (pset3 Ex1(c); sources/6.7720/pset3.pdf#p2). No official solutions.
- **Operator norm of a matrix with independent sub-Gaussian entries (lec07 Thm 3.2):** entries zero-mean with VP $\hat\sigma^2/n$. For fixed $\varphi\in S^{n-1}$ the entries of $J\varphi$ are independent with VP $\hat\sigma^2/n$ (generalized Hoeffding), so Lemma 2.2 gives $\Pr[\|J\varphi\|\ge(1-\delta)\gamma\hat\sigma]\le e^{-C(1-\delta)^2\gamma^2n}$; times $(1+2/\delta)^n$ points, with $\delta=\frac12$ and $\gamma$ large, $\Pr[\|J\|_{op}\ge\gamma\hat\sigma]\le2e^{-C\gamma^2n}$ (sources/6.7720/lec07.pdf#p5, #p6, #p7). Worked count: $\delta=\frac12$ gives $5^n=e^{1.61n}$ net points, so one needs $C\gamma^2/4>1.61$.
- **18.S995 HW0 Probability part 4** [assignment]: $W\in\mathbb R^{m\times d}$ i.i.d. $N(0,1)$; $\hat u^\top W\hat v\sim N(0,1)$ for fixed unit vectors, so union over $9^m\cdot9^d$ pairs plus the factor 2 gives $\|W\|_{op}\le C(\sqrt m+\sqrt d+\sqrt{2\log(1/\delta)})$ w.p. $\ge1-\delta$ (https://alex-damian.github.io/18-s995#homework-0; read via web summary; no official solution). It supplies the $\|W_0\|=O(\sqrt m)$ assumption of 18.S995 lecture 2 Thm 1 (lecture-02 notes p5; from the U08 proposal, not re-read here).
- **6.7810 uniform convergence**: Prop 10.1, an $r$-net of the parameter set plus Hoeffding plus the Lipschitz extension, $\epsilon^{-4}$ sample complexity; covering number by packing, $N(C,r)\le(1+2D/r)^S$ (sources/6.7810/lec10-structure-learning-contd.pdf#p8, #p9; same argument as Prop 3.1 in sources/6.7810/rec05.pdf#p4, #p5). pset2 P2.2(c)-(e) [pset]: a net of size $(3B/\epsilon)^d$ gives a uniform log-likelihood deviation and KL excess $\tilde O(B\sqrt{d/n})$, and a union over sparse supports gives $\tilde O(B\sqrt{k/n})$ (sources/6.7810/pset2.pdf#p2, #p3). The coordinatewise Hoeffding plus union bound over $S$ coordinates is in lec10 §10.6.2 (sources/6.7810/lec10-structure-learning-contd.pdf#p11). These are the covering-net-union-bound and packing-bound facets of [[finite-sample-curvature-argument]].
- **Empirical NTK (18.S995 lecture 3, Thm 2 proof):** union over $n^2$ input pairs of sub-exponential entry deviations, then entrywise to operator norm, $\tilde O(n/\sqrt m)$ (https://alex-damian.github.io/18-s995/notes/lecture-03.pdf#p6; read via web summary; [[ntk-linearization]]).
- Randomized linear algebra (JL, subspace embeddings) uses the same engine; it has no concept in the graph yet.

## Facets

- statement
- derivation
- recognition
- applications
- exponent-vs-log-count
- finite-class-union
- delta-net-definition
- net-approximation-self-bound
- lipschitz-extension-variant
- bilinear-nets-1-over-1-minus-2delta
- maximal-packing-is-covering
- volume-covering-bound
- constant-delta-then-large-threshold
- entrywise-to-operator-norm
- union-over-sparse-supports

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
