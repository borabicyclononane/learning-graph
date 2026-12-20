---
id: branching-process-exploration
title: Branching-process comparison: exploration processes, extinction, stochastic domination
areas: [6.7720]
prereqs: [second-moment-method, coupling-method, chernoff-mgf-method]
confusable: []
shares_idea: [local-sampling, optional-stopping, spatial-mixing-tree-recursion, coupling-method]
sources: [sources/6.7720/lec02.pdf#p2, sources/6.7720/lec02.pdf#p3, sources/6.7720/lec02.pdf#p4, sources/6.7720/lec02.pdf#p5, sources/6.7720/lec02.pdf#p6, sources/6.7720/lec03.pdf#p2, sources/6.7720/lec14.pdf#p1, sources/6.7720/lec14.pdf#p2, sources/6.7720/lec14.pdf#p3, sources/6.7720/lec14.pdf#p4, sources/6.7720/lec14.pdf#p5, sources/6.7720/lec14.pdf#p6, sources/6.7720/lec26.pdf#p3]
---

Target level 2. Builds on: [[coupling-method]] (compare two processes by coupling step by step), [[second-moment-method]] (survival lower bound), [[chernoff-mgf-method]] (binomial tails for the comparison).

## Statement

The move: to understand a local random exploration (a BFS in a sparse random graph, a percolation cluster, a recursive algorithm), **dominate it above and below by a Galton-Watson process** and read off the answer from the offspring mean $\mu$.

Galton-Watson (Def 1, lec02): $Z_0=1$, $Z_{\ell+1}=\sum_{i=1}^{Z_\ell}X_{\ell+1,i}$, $X\sim\xi$ i.i.d.; $\mathbb{E}Z_\ell=\mu^\ell$. With generating function $\psi(s)=\mathbb{E}s^X$, extinction probability is a fixed point of $\psi$:

$$\boxed{\Pr[\text{extinction}]=\text{smallest root of }s=\psi(s);\ =1\text{ if }\mu\le1\ (\sigma^2>0\text{ at }\mu=1),\ <1\text{ iff }\mu>1}$$

Read it as: the phase transition at $\mu=1$ is the base-$\mu$ exponential $\mu^\ell$ summing or not summing.

## Why it works

Self-similarity: the tree below each child is an independent copy, so $\Pr[\text{ext}]=\sum_k\xi(k)\Pr[\text{ext}]^k$ (lec02 p3). $\psi$ is increasing and convex, so it lies above its tangent at 1: if $\mu<1$ the only fixed point is 1 (also $\sum_\ell\mu^\ell<\infty$); if $\mu>1$ there is a second root $p^*<1$ (IVT plus strict convexity), and Paley-Zygmund with Lemma 2.1 gives $\Pr[Z_\ell>0]\ge\frac{\mu^{2\ell}}{\mathbb E Z_\ell^2}=\Big(1+\frac{\sigma^2}{\mu(\mu-1)}(1-\mu^{-\ell})\Big)^{-1}\ge\Big(1+\frac{\sigma^2}{\mu(\mu-1)}\Big)^{-1}$, uniformly in $\ell$, so survival has positive probability.

**Exploration process (lec14 §1.1).** Keep Done, Frontier, Unexplored sets; pick a frontier vertex, reveal its edges to Unexplored (each present w.p. $p_n$), move it to Done. Then $|D_t|=t$, $|F_t|=|F_{t-1}|-1+X_t$, $X_t\sim\mathrm{Bin}(|U_t|,p_n)$, and $T=\min\{t:F_t=\emptyset\}=|C_v|$. The same process on a GW tree has $Y_t\sim\xi$ with no $U$. **Stochastic domination** $X\preceq Y$ iff $\Pr[X\ge t]\le\Pr[Y\ge t]\ \forall t$ (coupleable monotonically); chain the step couplings: while $|U_t|\le n$, $X_t\preceq\mathrm{Bin}(n-1,p_n)$, and while $|U_t|>n-s_n$, $X_t\succeq\mathrm{Bin}(n-s_n,p_n)$. Hence for $s_n=o(\sqrt n)$: $\Pr[Z^{lower}\ge s_n]\le\Pr[|C_v|\ge s_n]\le\Pr[Z^{upper}\ge s_n]$ (Prop 2.2).

## Variants and scaling up

- Percolation on the $d$-ary tree: cluster of the root is GW$(\mathrm{Bin}(d,p))$, so $p_c=1/d$ (union bound over starting vertices for $p<1/d$; Kolmogorov 0-1 above).
- Giant component of $G(n,d/n)$: $d<1$ all components $\le c\log n$; $d>1$ a unique component of size $\ge Cn$ (lec14 Thm 1.1), via the binomial tail bound $\Pr[Y\ge t]\le\exp((t-\mu)-t\ln(t/\mu))$ (Thm 2.3) for the subcritical side and second-moment/escape-velocity plus a uniqueness argument for the supercritical side.
- Broadcast process as percolation: each edge copies the parent w.p. $\theta=1-2\epsilon$, open edges form percolation with $Z_n\sim\mathrm{GW}(\mathrm{Bin}(d,\theta))$; naive threshold $d\theta=1$ is not the reconstruction threshold $d\theta^2=1$ because the signal must beat leaf noise (lec03 p2).
- Algorithmic: the recursive call tree of a lazy sampler is dominated by a GW process; subcritical means expected $O(1)$ work ([[local-sampling]]).

## Recognition

- A BFS/DFS/recursion that spawns an independent-ish random number of sub-tasks at each step.
- A sparse random graph question at $p=d/n$ with threshold at $d=1$.
- "Local structure looks like a tree": dominate, don't approximate.

## Applications

- Percolation threshold $1/d$ on $\widehat T_d$: sources/6.7720/lec02.pdf#p5.
- Giant component and component sizes: sources/6.7720/lec14.pdf#p1, sources/6.7720/lec14.pdf#p3, sources/6.7720/lec14.pdf#p5.
- Local structure of sparse $G(n,d/n)$, Bin$(n,d/n)\approx$Poi$(d)$ (see [[coupling-method]], lec08): sources/6.7720/lec02.pdf#p6.
- Reconstruction on trees as percolation: sources/6.7720/lec03.pdf#p2.
- Expected running time of the perfect local sampler: sources/6.7720/lec26.pdf#p3.
- Worked example: Poisson$(d)$ offspring with $d=2$: $\psi(s)=e^{2(s-1)}$, fixed point $p^*\approx0.203$ (computed here; $\psi(0.203)=e^{-1.594}\approx0.203$), so the giant has relative size about 0.797 (taught directly).

Note (errata): lec02 p4 ends the supercritical chain with $\ge1/(1+\sigma^2/\mu^2)$; the correct uniform bound is $1/(1+\sigma^2/(\mu(\mu-1)))$ (smaller, since $\mu(\mu-1)<\mu^2$). The conclusion (positive survival probability) is unaffected.

## Facets

- statement
- derivation
- recognition
- applications
- gw-mean-variance
- extinction-fixed-point
- critical-cases
- exploration-process
- stochastic-domination-coupling
- binomial-tail-bound
- giant-component

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
