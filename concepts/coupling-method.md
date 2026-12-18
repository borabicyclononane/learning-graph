---
id: coupling-method
title: The coupling method: TV, mixing time, coupling bounds
areas: [6.7810]
prereqs: [markov-chain-basics]
confusable: [spectral-contraction, wasserstein-distance]
shares_idea: [wasserstein-distance, synchronous-coupling-ula]
sources: [sources/6.7810/lec19-mcmc-mixing.pdf#p1, sources/6.7810/lec19-mcmc-mixing.pdf#p2, sources/6.7810/lec19-mcmc-mixing.pdf#p3, sources/6.7810/lec19-mcmc-mixing.pdf#p9, sources/6.7810/lec19-mcmc-mixing.pdf#p10, sources/6.7810/lec19-mcmc-mixing.pdf#p11, sources/6.7810/lec19-mcmc-mixing.pdf#p12, sources/6.7810/lec19-mcmc-mixing.pdf#p13, sources/6.7810/lec19-mcmc-mixing.pdf#p14, sources/6.7810/rec10.pdf#p1, sources/6.7810/rec10.pdf#p2, sources/6.7810/rec10.pdf#p3, sources/6.7810/rec10.pdf#p4, sources/6.7810/rec10.pdf#p5, sources/6.7810/rec10.pdf#p6, sources/6.7810/rec10.pdf#p7]
---

## Statement

The move: to show two laws $\mu,\nu$ are close in total variation, **build both random variables on one probability space so that they are usually equal**; the probability they differ is an upper bound on the TV distance. For Markov chains: start one copy at $x$ and one at stationarity, move them jointly (each marginally a $P$-chain) with shared randomness so they meet and then stay together; $\mathbb{P}(\text{not yet met})$ bounds the distance to $\pi$, hence the mixing time.

The objects. TV (Def. 19.1) $\|\mu-\nu\|_{TV} \triangleq \frac12\sum_x|\mu(x)-\nu(x)| = \sup_A(\mu(A)-\nu(A))$ (A.1) $= \frac12\sup_{\|f\|_\infty\le1}|\mathbb{E}_\mu f-\mathbb{E}_\nu f|$ (19.2), so $|\mathbb{E}_\mu f-\mathbb{E}_\nu f|\le2\|\mu-\nu\|_{TV}\max_x|f(x)|$ (19.1). Mixing time (Def. 19.2): smallest $M_{mix}(\epsilon)$ with $\|\mu^TP^t-\pi^T\|_{TV}\le\epsilon$ for all $\mu$ and all $t\ge M_{mix}(\epsilon)$ (19.3). A coupling of $(\mu,\nu)$ is a joint $p_{X,Y}$ with $p_X=\mu$, $p_Y=\nu$ (Def. 19.3).

$$\boxed{\|\mu-\nu\|_{TV}\le p(X\ne Y)\ \text{ for every coupling, with equality for the best one}}\qquad(19.11,\ \text{Lemma 19.2})$$
$$X^0=x,\ Y^0\sim\pi,\ \text{both evolving by }P:\qquad \|\mu^{(t)}_x-\pi\|_{TV}\le\mathbb{P}(X^t\ne Y^t)\qquad(19.12)$$

Read it as: TV is the cheapest coupling under the Hamming cost $d_H(x,y)=\mathbb{I}[x\ne y]$, $\|\mu-\nu\|_{TV}=\inf_p\mathbb{E}_p d_H(X,Y)$. Any coupling you can write down gives an upper bound; the cleverness is in sharing randomness so the copies coalesce fast.

## Why it works

**Lemma 19.2.** The diagonal mass of a coupling can't exceed either marginal: $p_{X,Y}(x,x)\le\min\{p_X(x),p_Y(x)\}$. So
$$p(X\ne Y)=\sum_x\big(p_X(x)-p_{X,Y}(x,x)\big)\ge\sum_x\big(p_X(x)-\min\{p_X(x),p_Y(x)\}\big)=\sum_x\max\{f(x),0\},\quad f=p_X-p_Y.$$
Since $\sum_xf=0$, with $B=\{f\ge0\}$: $\sum_Bf=-\sum_{B^c}f$, so $\sum_x\max\{f,0\}=\sum_Bf=\frac12\sum_x|f|=\|\mu-\nu\|_{TV}$. Equality iff the diagonal is full, $p_{X,Y}(x,x)=\min\{\mu(x),\nu(x)\}$ (the maximal coupling: put the overlap on the diagonal, spread the rest off it).

**(19.12).** $Y^t\sim\pi$ for all $t$ (stationarity), $X^t\sim\mu^{(t)}_x$; so $(X^t,Y^t)$ is a coupling of $(\mu^{(t)}_x,\pi)$; apply (19.11). By (19.5) a bound from every point start covers every start.

**Supporting TV facts (same "$\sum f=0$" trick).** (A.1): $2\sum_Af=\sum_Af+\sum_{A^c}(-f)\le\sum|f|$, equality at $A=B$. (19.1): $|\sum_xf(x)g(x)|\le\max|g|\sum|f|$, sharp at $g=\mathbb{I}_B-\mathbb{I}_{B^c}$. $\|\mu-\nu\|_{TV}\le\frac12(\|\mu\|_1+\|\nu\|_1)=1$, equality for $\delta_0,\delta_1$. (19.5): write $\mu=\sum_x\mu(x)\delta_x$, triangle inequality in $\ell_1$, so the worst start is a point mass and $M_{mix}$ is about every row of $P^t$. (19.4b) monotonicity: $\|gP\|_1\le\|g\|_1$ for a signed row vector $g$ (or: run the coupling one more step).

## Variants and scaling up

- **Naive coupling** = independent copies; always valid, usually weak. Good couplings share randomness: same uniform (common random numbers), same coordinate, same coin, same Gaussian noise.
- **Coalescence**: once $X^t=Y^t$, move them identically; then $\mathbb{P}(X^t\ne Y^t)$ is nonincreasing and equals $\mathbb{P}(T_{meet}>t)$.
- **Change the cost**: replace $d_H$ by $\|x-y\|_2^2$ and the cheapest coupling defines $W_2^2$ ([[wasserstein-distance]]); in continuous space exact meeting is impossible, so one couples to shrink $\|X-Y\|$ instead ([[synchronous-coupling-ula]]).
- Versus [[spectral-contraction]]: coupling needs no eigenvalues and no reversibility, works on huge state spaces, and gives $N\log N$ on the hypercube directly where the spectral bound pays $\log(1/\sqrt{\pi_{min}})=\frac N2\log2$ extra.

## Recognition

- "Bound the TV distance / mixing time" for a chain with obvious shared randomness (random-scan Gibbs, random walks, coordinate refreshes).
- Each step "fixes" a random coordinate permanently: coupon collector plus union bound.
- Exact TV between two simple laws, or a lower bound on $\mathbb{P}(X\ne Y)$ for every joint law: maximal coupling / bad event $B=\{\mu\ge\nu\}$.
- Need accuracy of a marginal or any bounded expectation from a TV bound: (19.1) with $f=\mathbb{I}[x_1=\bar x_1]$.

## Applications

- **Bernoulli TV and couplings (Ex. 19.2)**: TV $=\frac12|1-p-(1-q)|+\frac12|p-q|=|p-q|$; independent coupling gives $p+q-2pq\ge|p-q|$; common uniform $X=\mathbb{I}[U\le p]$, $Y=\mathbb{I}[U\le q]$ differ iff $U\in[p,q]$, so equality (sources/6.7810/lec19-mcmc-mixing.pdf#p10, sources/6.7810/rec10.pdf#p3, sources/6.7810/rec10.pdf#p4).
- **Hypercube Gibbs mixes in $2N\log N$ (Ex. 19.3)**: couple by same $i$ and same $Z\sim\mathrm{Ber}(1/2)$ → a coordinate agrees forever once chosen → $\mathbb{P}(X^t\ne Y^t)\le N(1-\frac1N)^t$ (union bound) → at $t=\alpha N\log N$, $\le N^{1-\alpha}$; $\alpha=2$ gives $M_{mix}(1/N)\le2N\log N$ (sources/6.7810/lec19-mcmc-mixing.pdf#p11, sources/6.7810/lec19-mcmc-mixing.pdf#p12; worked trajectory $X^0=(0,0,0)$, $Y^0=(1,0,1)$ meeting after coordinates 2 then 3: sources/6.7810/rec10.pdf#p5, sources/6.7810/rec10.pdf#p6). See [[gibbs-sampling]].
- **Coupling inequality proof** (sources/6.7810/lec19-mcmc-mixing.pdf#p12, sources/6.7810/lec19-mcmc-mixing.pdf#p13, sources/6.7810/rec10.pdf#p6, sources/6.7810/rec10.pdf#p7).
- **TV variational form (Lemma A.1)** and worst-case point-mass start (19.5) (sources/6.7810/lec19-mcmc-mixing.pdf#p13, sources/6.7810/lec19-mcmc-mixing.pdf#p14, sources/6.7810/rec10.pdf#p7, sources/6.7810/rec10.pdf#p8).
- **Marginal accuracy from TV**: $f=\mathbb{I}[x_1=\bar x_1]$ in (19.1) gives $|\mu_1[\bar x_1]-\nu_1[\bar x_1]|\le2\epsilon$ (sources/6.7810/lec19-mcmc-mixing.pdf#p2, sources/6.7810/rec10.pdf#p2).
- **Template for ULA**: same two-chain construction with $Y^0$ stationary, under $W_2$ (sources/6.7810/lec21-langevin.pdf#p8, [[synchronous-coupling-ula]]).
- Quiz coverage: none (quiz1-2025 is the midterm, lectures 1-14).

Note (errata): lec19 p2 writes $\|\nu-\nu\|_{TV}$ for $\|\mu-\nu\|_{TV}$ in the "$\le1$" bullet; (19.4a) omits "for all $\mu$" (it should read $\inf\{t:\max_\mu\|\mu^TP^t-\pi^T\|_{TV}\le\epsilon\}$); the proof of Lemma 19.2 writes $\min\{p_X(x),p_Y(y)\}$ for $\min\{p_X(x),p_Y(x)\}$.

## Facets

- statement
- derivation
- recognition
- applications
- tv-three-forms
- bounded-function-bound
- worst-case-point-mass-start
- tv-monotone-in-t
- diagonal-le-min-marginals
- maximal-coupling
- bernoulli-common-uniform
- markov-chain-coupling-Y0-stationary
- coupon-collector-union-bound
- coalescence
- tv-as-inf-hamming-cost

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-18 (final exam P3c(i)): conditioning on the updated index I=i, the other coordinates do not move, so their mismatch is exactly D(t) − 1{x_i≠y_i}; the (1−1/d)D(t) only appears after averaging over I. Wrote "(1−1/d)D(t) given I=d". Final formula right. Also TV = ½Σ|μ−ν| (dropped ½).
