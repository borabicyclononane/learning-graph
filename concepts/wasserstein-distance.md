---
id: wasserstein-distance
title: Wasserstein-2 distance as optimal coupling (LP, matching)
areas: [6.7810, sciml]
prereqs: [coupling-method]
confusable: [coupling-method]
shares_idea: [coupling-method, synchronous-coupling-ula, diffusion-models-pde]
sources: [sources/6.7810/lec21-langevin.pdf#p6, sources/6.7810/lec21-langevin.pdf#p7, sources/6.7810/rec11.pdf#p1, sources/6.7810/rec11.pdf#p2, sources/6.7810/rec11.pdf#p3, sources/6.7810/rec11.pdf#p4, sources/6.7810/lec19-mcmc-mixing.pdf#p9]
---

## Statement

The move: when distributions live in $\mathbb{R}^d$ and closeness should respect geometry, **measure distance by the cheapest coupling under squared Euclidean cost**. Upper-bound it by exhibiting any coupling (or transport map); use it to control Lipschitz expectations; compute it for point clouds as a linear program, which for two uniform $n$-point clouds collapses to a min-weight perfect matching.

$$W_2^2(\mu,\nu):=\inf_{\text{couplings }P_{X,Y}}\mathbb{E}\|X-Y\|_2^2\qquad(\text{LD.1.3})$$
Discrete $p=\sum_{i=1}^np_i\delta_{x_i}$, $q=\sum_{j=1}^mq_j\delta_{y_j}$: $\min_{\pi\ge0}\sum_{i,j}C_{ij}\pi_{ij}$ s.t. $\sum_j\pi_{ij}=p_i$, $\sum_i\pi_{ij}=q_j$, $C_{ij}=\|x_i-y_j\|^2$ ($nm$ variables, $n+m$ equalities $A\,\mathrm{vec}(\pi)=b$). Uniform, $m=n$:
$$\boxed{W_2^2(p,q)=\frac1n\min_{\sigma\in S_n}\sum_{i=1}^n\|x_i-y_{\sigma(i)}\|^2}$$
**Lemma LD.1.** For $L$-Lipschitz $g$, $|\mathbb{E}_\mu g(X)-\mathbb{E}_\nu g(Y)|\le L\,W_2(\mu,\nu)$ (LD.1.4).

Read it as: TV is optimal coupling with Hamming cost; $W_2$ is optimal coupling with cost $\|x-y\|^2$, the least mean-square distance mass must move to turn $\mu$ into $\nu$. A shift by $\delta$ costs $\delta^2$, where TV would say 1.

## Why it works

- **Upper bounds are free**: any coupling, in particular $(X,T(X))$ for a map $T$ with $T(X)\sim\nu$ (Monge, Ex. LD.2), gives $W_2^2\le\mathbb{E}\|X-T(X)\|^2$.
- **Lemma LD.1**: for any coupling, $|\mathbb{E}g(X)-\mathbb{E}g(Y)|\le\mathbb{E}|g(X)-g(Y)|\le L\,\mathbb{E}\|X-Y\|\le L\sqrt{\mathbb{E}\|X-Y\|^2}$ (Jensen; Lipschitz; $\mathrm{var}\ge0$); take the inf over couplings.
- **LP**: a coupling of discrete laws is a nonnegative matrix with prescribed row/column sums; the objective is linear in it.
- **Matching**: uniform marginals force $n\pi$ doubly stochastic, i.e. in the Birkhoff polytope, whose vertices are permutation matrices (Birkhoff-von Neumann); a linear objective is minimised at a vertex, so $\pi^*_{ij}=\frac1n\mathbb{1}\{j=\sigma(i)\}$, a deterministic transport of mass $1/n$ from $x_i$ to $y_{\sigma(i)}$. Hungarian algorithm: $O(n^3)$.

## Variants and scaling up

- **Sample-quality check**: $X_i\sim\mu$ (target), $Y_i\sim\nu$ (sampler) i.i.d.; $W_2^2(\widehat\mu_n,\widehat\nu_n)=\frac1n\min_\sigma\sum\|X_i-Y_{\sigma(i)}\|^2$, random, approaching $W_2^2(\mu,\nu)$ as $n\to\infty$ (rate beyond scope).
- TV fails here: empirical measures of continuous laws have disjoint supports, TV $=1$.
- Cost: the general LP at $n=m=10^3$ already has $10^6$ variables; matching is the big saving.
- Contraction of $W_2$ along a chain via a coupling with shared noise: [[synchronous-coupling-ula]].
- Gaussian check: $W_2^2(N(a,\sigma^2),N(b,\sigma^2))\le(a-b)^2$ via $T(x)=x+b-a$ (and it is equal, since $\mathbb{E}\|X-Y\|^2\ge\|\mathbb{E}X-\mathbb{E}Y\|^2$).

## Recognition

- Comparing a sampler's output with reference samples in $\mathbb{R}^d$; continuous vs empirical laws.
- Need error bounds for Lipschitz test functions rather than bounded ones.
- Two equal-size uniform point clouds: assignment problem.
- "Show $W_2\le$ something": write down one coupling or map.

## Applications

- **Defined for the ULA analysis**, with Monge sand-pile view and Lemma LD.1 (sources/6.7810/lec21-langevin.pdf#p6, sources/6.7810/lec21-langevin.pdf#p7).
- **Geometric ULA convergence in $W_2$**: (sources/6.7810/lec21-langevin.pdf#p8; [[synchronous-coupling-ula]]).
- **LP formulation** (sources/6.7810/rec11.pdf#p2).
- **Matching reduction via Birkhoff polytope** (sources/6.7810/rec11.pdf#p3).
- **Empirical $W_2$ as sampler quality** (sources/6.7810/rec11.pdf#p1, sources/6.7810/rec11.pdf#p3, sources/6.7810/rec11.pdf#p4).
- **Origin as Hamming→Euclidean swap** in the coupling form of TV (sources/6.7810/lec19-mcmc-mixing.pdf#p9, sources/6.7810/lec19-mcmc-mixing.pdf#p10).
- Quiz coverage: none.

PDE applications: $W_1$ (not $W_2$) as the metric for generated flow statistics.

- **GenCFD's main metric**: the spatially integrated 1-Wasserstein distance between the generated and the reference conditional marginals at each point, reported alongside mean and standard-deviation errors (sources/sciml/aise-slides/AISE25Lect11.pdf#p19; from paper: arXiv:2409.18359 Fig. 2; the exact SI 6.9 metric formulas were not read). The SI bounds the denoiser error by $C\,L^*\,W_1(\mu^\Delta,\mu)$ for a Lipschitz-constrained network via Kantorovich duality (from paper: SI Prop. 7.12, Lemma 7.19, proofs only partly read; [[diffusion-models-pde]]).
- **Optimal-transport view of flow matching**: for Gaussian endpoints the straight conditional path is the optimal transport map (sources/sciml/pbdl-book/probmodels-flowmatching.ipynb#cell0; [[flow-matching]]).

## Facets

- statement
- derivation
- recognition
- applications
- w2-coupling-definition
- monge-map-upper-bound
- lipschitz-expectation-lemma
- ot-linear-program
- birkhoff-polytope-vertices
- matching-reduction
- empirical-w2-sample-quality
- tv-vs-w2-disjoint-support
- w1-metric-for-pde-statistics

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
