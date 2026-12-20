---
id: coupling-method
title: The coupling method: TV, mixing time, coupling bounds
areas: [6.7810, 6.7720]
prereqs: [markov-chain-basics]
confusable: [spectral-contraction, wasserstein-distance]
shares_idea: [wasserstein-distance, synchronous-coupling-ula, path-coupling-dobrushin, martingale-concentration]
sources: [sources/6.7810/lec19-mcmc-mixing.pdf#p1, sources/6.7810/lec19-mcmc-mixing.pdf#p2, sources/6.7810/lec19-mcmc-mixing.pdf#p3, sources/6.7810/lec19-mcmc-mixing.pdf#p9, sources/6.7810/lec19-mcmc-mixing.pdf#p10, sources/6.7810/lec19-mcmc-mixing.pdf#p11, sources/6.7810/lec19-mcmc-mixing.pdf#p12, sources/6.7810/lec19-mcmc-mixing.pdf#p13, sources/6.7810/lec19-mcmc-mixing.pdf#p14, sources/6.7810/rec10.pdf#p1, sources/6.7810/rec10.pdf#p2, sources/6.7810/rec10.pdf#p3, sources/6.7810/rec10.pdf#p4, sources/6.7810/rec10.pdf#p5, sources/6.7810/rec10.pdf#p6, sources/6.7810/rec10.pdf#p7, sources/6.7720/lec19.pdf#p1, sources/6.7720/lec19.pdf#p2, sources/6.7720/lec19.pdf#p3, sources/6.7720/lec19.pdf#p4, sources/6.7720/lec19.pdf#p8, sources/6.7720/lec20.pdf#p1, sources/6.7720/lec08.pdf#p5, sources/6.7720/lec08.pdf#p6, sources/6.7720/lec08.pdf#p7, sources/6.7720/lec08.pdf#p8, sources/6.7720/lec11.pdf#p4, sources/6.7720/pset5.pdf#p2, sources/6.7720/pset6.pdf#p1, sources/6.7720/pset6.pdf#p2, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p6, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p7]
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

### From 6.7720 (lec08 §4, lec19-20, pset5-6)

- **Markovian coupling (lec19 Def 1):** a kernel $Q((x,y)\to\cdot)$ on $\Omega\times\Omega$ whose marginals are $P(x\to\cdot)$ and $P(y\to\cdot)$; coalescence can always be enforced. Lemma 1.1: $\|\mu_0P^t-\nu_0P^t\|_{TV}\le\Pr[X_t\ne Y_t]$ (sources/6.7720/lec19.pdf#p1, #p2).
- **Fundamental Theorem via Doeblin contraction.** With $Q=P^{t^*}$ and $\epsilon=\min_{x,y}Q(x\to y)>0$: couple independently until the chains meet, together afterwards, from a TV-optimal start. Since $\|Q(x\to\cdot)-Q(y\to\cdot)\|_{TV}\le1-\epsilon$, $\|\mu_0Q-\nu_0Q\|_{TV}\le(1-\epsilon)\|\mu_0-\nu_0\|_{TV}$; write $t=st^*+r$ (sources/6.7720/lec19.pdf#p2, #p3). The Banach-contraction pattern in TV.
- **Data processing for TV (Lemma 2.1)**, $\|\mu P-\nu P\|_{TV}\le\|\mu-\nu\|_{TV}$; tight even for hypercube Glauber started at all $+1$ vs all $-1$ (disjoint supports after one step, for $n\ge3$); extends to KL, $\chi^2$, $f$-divergences (sources/6.7720/lec19.pdf#p3, #p8).
- **$T_{mix}=T_{mix}(1/4)$; rapid vs torpid mixing.** [pset] $T_{mix}(\epsilon)\le L\,T_{mix}(1/4)\log\frac1\epsilon$ (pset5 Ex3; sources/6.7720/pset5.pdf#p2; no official solution; the submultiplicativity argument is LPW §4.5, optional depth: Levin-Peres-Wilmer 2e).
- **Hypercube Glauber, $\pm1$ version:** same coordinate and same new value in both chains; $\|\mu_0P^T-\mu\|_{TV}\le n(1-\frac1n)^T\le\epsilon$ at $T=n\ln(n/\epsilon)$; cutoff at $\frac12n\ln n+cn$, and $\Omega(n\log n)$ is necessary (sources/6.7720/lec19.pdf#p1, #p3, #p4).
- **Limits of coupling:** TV cannot contract per step (cutoff; pset5 Ex4(a)); for the Jerrum-Sinclair matchings chain every Markovian coupling is exponentially slow (Kumar-Ramesh), while conductance proves fast mixing (sources/6.7720/lec20.pdf#p1; [[conductance-cheeger]]). Contract a transportation metric instead ([[path-coupling-dobrushin]]).
- **Binomial-Poisson approximation (lec08 Thm 4.1):** $\|\mathrm{Bin}(n,d/n)-\mathrm{Poi}(d)\|_{TV}\le d^2/n$. Write $\mathrm{Poi}(d)$ as a sum of $n$ independent $\mathrm{Poi}(d/n)$ (Lemma 4.3), couple summand by summand with TV-optimal couplings, union bound: $\le n\|\mathrm{Ber}(d/n)-\mathrm{Poi}(d/n)\|_{TV}=n\cdot\frac dn(1-e^{-d/n})\le\frac{d^2}n$. Le Cam: $\sum_ip_i^2$ for $\mathrm{Ber}(p_i)$ summands (sources/6.7720/lec08.pdf#p5, #p6, #p7).
- **Coupling Lemma via overlap:** $\|\mu-\nu\|_{TV}=1-\sum_x\min\{\mu(x),\nu(x)\}$; TV as a transportation distance, test-function vs coupling forms as LP duality (Remark 3). **TV-optimal coupling, explicit:** diagonal $\xi(x,x)=\min\{\mu(x),\nu(x)\}$, off-diagonal mass only in the $A\times B$ block ($A=\{\mu>\nu\}$, $B=\{\nu>\mu\}$), e.g. $\xi(x,y)=\frac{(\mu(x)-\xi(x,x))(\nu(y)-\xi(y,y))}{1-\sum_z\xi(z,z)}$ (App. A, Remark 5; sources/6.7720/lec08.pdf#p6, #p7, #p8).
- **Coupling inside a martingale argument:** lec11 Cor 3.2 couples the still-unrevealed points identically to bound a Doob increment by the expected effect of one point (sources/6.7720/lec11.pdf#p4; [[martingale-concentration]]).
- [pset] **Monotone coupling** (pset6 Ex1): a monotone Markovian coupling of $P_\mu,P_\nu$ gives stochastic domination of the stationary laws (via a stationary law of the coupled chain); Holley's condition $\nu(A\cup B)\mu(A\cap B)\ge\mu(A)\nu(B)$ gives a monotone coupling of the two Glauber chains; FKG for log-supermodular $\mu$; examples ferromagnetic Ising and bipartite hardcore (sources/6.7720/pset6.pdf#p1, #p2; no official solution).
- **Ghost coupling in 18.S995:** the mean-field limit theorem couples each neuron to a "ghost" driven by the limiting dynamics and closes with a discrete Gronwall recursion $D_{t+1}\le(1+C)D_t+C\varepsilon$ on the average neuron-ghost distance (sources/18.S995/lectures-04-06-mup-mean-field.pdf#p6, #p7).

Note (errata, 6.7720): lec08 p6 says "coupling of $X_i\sim\mathrm{Ber}(d/n)$ with $Y_i\sim\mathrm{Poi}(d)$"; it should be $\mathrm{Poi}(d/n)$.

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
- markovian-coupling-kernel
- doeblin-minorization-contraction
- independent-until-meet
- data-processing-tv
- tmix-quarter-boosting
- rapid-vs-torpid
- cutoff-phenomenon
- markovian-coupling-limits
- monotone-coupling
- binomial-poisson-coupling
- tv-optimal-coupling-formula

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-18 (final exam P3c(i)): conditioning on the updated index I=i, the other coordinates do not move, so their mismatch is exactly D(t) − 1{x_i≠y_i}; the (1−1/d)D(t) only appears after averaging over I. Wrote "(1−1/d)D(t) given I=d". Final formula right. Also TV = ½Σ|μ−ν| (dropped ½).
