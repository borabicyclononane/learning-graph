---
id: reversibility-detailed-balance
title: Designing chains by detailed balance
areas: [6.7810, 6.7720]
prereqs: [markov-chain-basics]
confusable: []
shares_idea: [metropolis-hastings, gibbs-sampling, spectral-contraction, data-augmentation-chains, dirichlet-form-poincare, pde-operators-as-linear-algebra]
sources: [sources/6.7810/lec18-mcmc-algorithms.pdf#p2, sources/6.7810/lec18-mcmc-algorithms.pdf#p4, sources/6.7810/lec18-mcmc-algorithms.pdf#p7, sources/6.7810/lec18-mcmc-algorithms.pdf#p8, sources/6.7810/lec19-mcmc-mixing.pdf#p4, sources/6.7810/lec19-mcmc-mixing.pdf#p6, sources/6.7810/lec19-mcmc-mixing.pdf#p7, sources/6.7810/lec19-mcmc-mixing.pdf#p8, sources/6.7720/lec17.pdf#p2, sources/6.7720/lec17.pdf#p4, sources/6.7720/lec17.pdf#p5, sources/6.7720/lec17.pdf#p6, sources/6.7720/lec18.pdf#p1, sources/6.7720/lec18.pdf#p2, sources/6.7720/lec18.pdf#p3, sources/6.7720/lec20.pdf#p2, sources/6.7720/lec20.pdf#p8, sources/6.7720/lec21.pdf#p5]
---

## Statement

The move: to make a chain with stationary law $\pi$ (known only up to a constant), **design it to be reversible** and verify stationarity pair by pair instead of solving $\pi^TP = \pi^T$. Detailed balance is local, needs only ratios $\pi_j/\pi_i$ (so $Z$ never enters), and as a bonus makes $P$ self-adjoint in $L^2(\pi)$ for spectral mixing arguments.

The core statement (Definition 18.1): $P$ is reversible w.r.t. $\pi$ if
$$\boxed{\ \pi_iP_{ij} = \pi_jP_{ji}\quad\text{for all }i\ne j\ }$$
and then $\pi$ is stationary:
$$\sum_j\pi_jP_{ji} = \sum_j\pi_iP_{ij} = \pi_i\Big(\sum_jP_{ij}\Big) = \pi_i.$$

Read it as: probability flow $\pi_iP_{ij}$ from $i$ to $j$ equals the flow back, on every edge (Fig. 18.1). Global balance only asks total in-flow = total out-flow at each state; detailed balance asks it edge by edge.

## Why it works

- **Stationarity**: sum detailed balance over $j$ and use row-stochasticity (above).
- **$Z$ cancels**: the condition is $P_{ij}/P_{ji} = \pi_j/\pi_i = \tilde p(j)/\tilde p(i)$ — checkable with an unnormalized $\tilde p$.
- **Only connected pairs matter**: if $P_{ij} = P_{ji} = 0$ both sides vanish; so a proof is "case split on which pairs one move connects, verify those".
- **Symmetrization** (lec19 §19.2.3): with $D = \operatorname{diag}\{\pi(x)\}$, detailed balance is $DP = P^TD$, i.e. $S := D^{1/2}PD^{-1/2}$ is symmetric ($S_{xy} = \sqrt{\pi(x)}P_{xy}/\sqrt{\pi(y)} = S_{yx}$). So $P$ has real eigenvalues and right eigenvectors $v_j = D^{-1/2}u_j$ orthonormal in $\langle a,b\rangle_{L^2(\pi)} = \sum_x\pi(x)a(x)b(x)$ (Lemma 19.1).
- **Density ratio evolves by $P$** (lec19): with $f^{(t)} = \mu^{(t)}/\pi - 1$, $\mu^{(t)}(y) = \sum_x\mu^{(t-1)}(x)P_{xy} = \sum_x\mu^{(t-1)}(x)\frac{\pi(y)P_{yx}}{\pi(x)}$ by detailed balance, so $\frac{\mu^{(t)}(y)}{\pi(y)} = \sum_xP_{yx}\frac{\mu^{(t-1)}(x)}{\pi(x)}$, i.e. $f^{(t)} = Pf^{(t-1)}$ (using $P\mathbf 1 = \mathbf 1$).

## Variants and scaling up

- Sufficient, not necessary: non-reversible chains can also have $\pi$ stationary.
- **Fixing a non-reversible proposal**: given any $Q$, flows $\pi_iQ_{ij}$ and $\pi_jQ_{ji}$ generally differ; scale the larger down to the smaller and send the removed mass to the self-loop — that is Metropolis-Hastings ([[metropolis-hastings]]), and it is the $\ell_1$-closest reversible chain (Thm 18.1).
- **Building in symmetry**: Gibbs makes $\pi(x)Q_{xx'}$ symmetric in the changed coordinate automatically ([[gibbs-sampling]]).
- Continuous analogue: MALA's $p^\star(x)q(y|x)A(x,y) = p^\star(y)q(x|y)A(y,x)$.

## Recognition

- "Show $p$ is the stationary distribution of this sampler": verify $p(x)P_{xx'} = p(x')P_{x'x}$, case split on whether $x,x'$ are connected by one move.
- "Design a chain with stationary law $p$" when only $\tilde p$ is known.
- Spectral arguments needing real eigenvalues / orthonormal eigenbasis: symmetrize with $D^{1/2}$.
- A ratio $\tilde p(j)/\tilde p(i)$ appearing in a transition probability.

## Applications

- Definition, flow picture, detailed ⇒ stationary (sources/6.7810/lec18-mcmc-algorithms.pdf#p2).
- Gibbs, Lemma 18.1: write $p(x_V) = p(x_k|x_{V\setminus k})p(x_{V\setminus k})$, use $x_{V\setminus k} = x'_{V\setminus k}$, expression symmetric in $x_k\leftrightarrow x'_k$ (sources/6.7810/lec18-mcmc-algorithms.pdf#p4).
- MH, Lemma 18.2: WLOG $\tilde p(j)Q_{ji}\ge\tilde p(i)Q_{ij}$ ⇒ $A_{ij} = 1$, $A_{ji} = \frac{\tilde p(i)Q_{ij}}{\tilde p(j)Q_{ji}}$ ⇒ $p(i)P_{ij} = p(i)Q_{ij} = A_{ji}Q_{ji}p(j) = p(j)P_{ji}$ (sources/6.7810/lec18-mcmc-algorithms.pdf#p7).
- MH as "forcing $Q$ to be reversible", $\ell_1$-projection (sources/6.7810/lec18-mcmc-algorithms.pdf#p8).
- Lemma 19.1: real spectrum, $L^2(\pi)$-orthonormal eigenvectors, contraction of mean-zero functions ([[spectral-contraction]], sources/6.7810/lec19-mcmc-mixing.pdf#p4, #p8).
- $f^{(t)} = Pf^{(t-1)}$ in the spectral mixing proof (sources/6.7810/lec19-mcmc-mixing.pdf#p6, #p7).

### From 6.7720 (lec17-18, lec20-21)

Every detailed-balance proof in 6.7720 has one shape: **write the flow $\mu(x)P(x\to y)$ as an expression visibly symmetric in $x\leftrightarrow y$.** Glauber: $\frac1n\frac{\mu(\sigma)\mu(\sigma^{\oplus i})}{\mu(\sigma)+\mu(\sigma^{\oplus i})}$; Metropolis: $\min\{w(x)Q(x\to y),w(y)Q(y\to x)\}$; noise+posterior: $\sum_y\frac{\mu(x)N(x\to y)\mu(x')N(x'\to y)}{\nu(y)}$ ([[data-augmentation-chains]]).

- **Simple random walk** is reversible w.r.t. $\deg$: $\mu_G(u)P_G(u\to v)\propto A_G(u,v)$ (sources/6.7720/lec17.pdf#p4).
- **Reversible = random walk on a weighted undirected graph** with conductances $c(x,y)=\mu(x)P(x\to y)$ (lec17 Ex. 6; sources/6.7720/lec17.pdf#p4). Bridge (taught directly): $\mathrm{Id}-P=D_\mu^{-1}L_c$ with $L_c$ the Laplacian of the conductance graph ([[dirichlet-form-poincare]]).
- **Birth-death chains are all reversible:** $b_kw_k=d_{k+1}w_{k+1}$ gives $\pi_k\propto\prod_{i\le k}b_{i-1}/d_i$ (sources/6.7720/lec17.pdf#p2, #p4).
- **Symmetric $P$ means uniform is stationary** (perfect-matching swap chain; sources/6.7720/lec17.pdf#p4, #p5); Lemma 3.1 proof (sources/6.7720/lec17.pdf#p6).
- **Glauber, Metropolis filter, noise+posterior chains** (sources/6.7720/lec17.pdf#p5, sources/6.7720/lec18.pdf#p1, #p2, #p3).
- **Reversible iff self-adjoint in $\langle\cdot,\cdot\rangle_\mu$ (Fact 1.3):** detailed balance is exactly $\langle\mathbb 1_x,P\mathbb 1_y\rangle_\mu=\langle P\mathbb 1_x,\mathbb 1_y\rangle_\mu$; extend by linearity (lec17 Remark 1; sources/6.7720/lec20.pdf#p2, #p8). Same "symmetrize by a weight" move as $B^{-1}A$ being self-adjoint in $\langle\cdot,\cdot\rangle_B$ ([[pde-operators-as-linear-algebra]]; edge from the U09 proposal).
- **Reversibility makes $(X,X')$, $X\sim\mu$, $X'\sim P(X\to\cdot)$, an exchangeable pair**, the input to Stein's method for concentration (sources/6.7720/lec21.pdf#p5; [[lipschitz-concentration-isoperimetry]]).

Note (6.7720): lec17 p4 writes $\mu_G(u)P_G(u\to v)=A_G(u,v)$, dropping the factor $\frac1{2|E|}$ (harmless).

## Facets

- statement
- derivation
- recognition
- applications
- probability-flow-picture
- detailed-implies-stationary
- partition-function-cancels
- only-connected-pairs-checked
- symmetrisation-D-half
- density-ratio-evolves-by-P
- symmetric-flow-expression
- reversible-is-weighted-graph-walk
- birth-death-product-formula
- symmetric-P-uniform
- self-adjoint-on-indicators
- exchangeable-pair-at-stationarity

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-24 (core): Saw the eigenvectors as cosine modes (right), no weighted inner product / stationary distribution, no detailed balance
- 2026-12-24 (core): Found weights (1,2,1) and recognised the stationary distribution at once. Practice, not a check
- 2026-12-24 (core): Derived detailed balance from self-adjointness by relabelling, and orthogonality of eigenvectors, both unaided; name not recalled ('regularity'); asked for a hint on why SRW on any graph satisfies it
- 2026-12-24 (core): pi ~ deg gives constant flow per edge; stated Kolmogorov's cycle-product criterion on his own but only for SRW, did not apply it to the biased cycle (did not say uniform / not reversible)
