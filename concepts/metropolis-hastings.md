---
id: metropolis-hastings
title: Metropolis-Hastings (incl. MALA)
areas: [6.7810, 6.7720]
prereqs: [reversibility-detailed-balance, change-of-measure, markov-chain-basics]
confusable: [change-of-measure, gibbs-sampling, langevin-discretization, data-augmentation-chains]
shares_idea: [reversibility-detailed-balance, change-of-measure, gibbs-sampling, langevin-discretization, bayesian-inversion-laplace]
sources: [sources/6.7810/lec18-mcmc-algorithms.pdf#p5, sources/6.7810/lec18-mcmc-algorithms.pdf#p6, sources/6.7810/lec18-mcmc-algorithms.pdf#p7, sources/6.7810/lec18-mcmc-algorithms.pdf#p8, sources/6.7810/lec18-mcmc-algorithms.pdf#p9, sources/6.7810/lec21-langevin.pdf#p9, sources/6.7810/lec21-langevin.pdf#p10, sources/6.7810/lec21-langevin.pdf#p11, sources/6.7720/lec18.pdf#p1, sources/6.7720/lec18.pdf#p2]
---

## Statement

Algorithm (turns any reasonable proposal chain into one with stationary law $p_x = \tilde p_x/Z$, using only $\tilde p_x$). Proposal $Q = [Q_{ij}]$ with $Q_{ii}>0$ for all $i$ and $G(Q) = (\mathcal X,E(Q))$ connected, $E(Q) = \{(i,j): Q_{ij}Q_{ji}>0\}$. Define
$$\boxed{\ A_{ij} = \min\Big\{1,\frac{\tilde p_x(j)Q_{ji}}{\tilde p_x(i)Q_{ij}}\Big\} = \min\Big\{1,\frac{p_x(j)Q_{ji}}{p_x(i)Q_{ij}}\Big\}\ },\qquad P_{ij} = \begin{cases}Q_{ij}A_{ij}&j\ne i\\1-\sum_{j\ne i}P_{ij}&j = i.\end{cases}$$
From state $i$: propose $j'\sim Q_{i\cdot}$; flip a coin with $P(H) = A_{ij'}$; on H move to $j'$, on T stay at $i$. $P$ is aperiodic, irreducible, and reversible w.r.t. $p_x$ (Lemma 18.2), so $p_x$ is its stationary distribution.

**MALA** (continuous, $p^\star(x)\propto e^{-f(x)}$): use the ULA step as the proposal,
$$q(y\mid x)\propto\exp\Big(-\frac{\|y-(x-\delta\nabla f(x))\|_2^2}{4\delta}\Big)\quad\text{(LD.1.7a)},\qquad A(X^k,Y) = \min\Big\{1,\frac{p^\star(Y)q(X^k\mid Y)}{p^\star(X^k)q(Y\mid X^k)}\Big\}\quad\text{(LD.1.7b)};$$
accept $X^{k+1} = Y$ with probability $A$, else $X^{k+1} = X^k$.

Read it as: rejection sampling done locally. The ratio $\tilde p(j)/\tilde p(i)$ kills $Z$; the $Q_{ji}/Q_{ij}$ (Hastings) factor corrects an asymmetric proposal.

## Why it works

Uses [[reversibility-detailed-balance]] (design by detailed balance) and the likelihood-ratio idea of [[change-of-measure]] applied locally.

- **Lemma 18.2**: off $E(Q)$ both sides are 0. On $E(Q)$, WLOG $\tilde p(j)Q_{ji}\ge\tilde p(i)Q_{ij}$, so $A_{ij} = 1$, $A_{ji} = \frac{\tilde p(i)Q_{ij}}{\tilde p(j)Q_{ji}}$, and
$$p(i)P_{ij} = p(i)Q_{ij} = \Big(\frac{p(i)Q_{ij}}{p(j)Q_{ji}}\Big)Q_{ji}p(j) = A_{ji}Q_{ji}p(j) = P_{ji}p(j).$$
- **Picture**: flows $p(i)Q_{ij}$ and $p(j)Q_{ji}$ need not match; MH scales the larger down to the smaller; rejected mass goes to the self-loop $P_{ii}$.
- **Ergodicity inherited from $Q$**: self-loops ⇒ aperiodic; $E(Q)$ connected and $A_{ij}>0$ on it (for $p>0$) ⇒ irreducible. States with $p(i) = 0$ are transient and dropped (footnote 3).
- **Theorem 18.1 ($\ell_1$-projection)**: with $\mathcal M^*(p_x)$ the reversible chains with stationary $p_x$, $P = \arg\min_{R\in\mathcal M^*(p_x)}\sum_ip_x(i)\sum_{j\ne i}|Q_{ij} - R_{ij}|$. Idea: reversibility forces one common flow $p(i)R_{ij} = p(j)R_{ji}$ per pair; staying $\ell_1$-close to both $p(i)Q_{ij}$ and $p(j)Q_{ji}$ while not increasing either (rows must stay stochastic) makes the min optimal — that is MH.
- **MALA**: MH with any proposal density satisfies $p^\star(x)q(y|x)A(x,y) = p^\star(y)q(x|y)A(y,x)$, so $p^\star$ (not ULA's biased $p^\star_\delta$) is stationary at every $\delta$. The proposal is asymmetric (mean depends on $\nabla f$ at the start point), so the $q$ ratio must be kept. Needs only $\nabla f = -\nabla\log\tilde p$ and $p^\star(x)/p^\star(y) = \tilde p(x)/\tilde p(y)$.

Note (errata, §18.4.3): with $p(x)\propto\exp(-E(x))$ the notes write $P_{ij} = 2^{-n}\min\{1,\exp(E(j)-E(i))\}$; the correct ratio is $p(j)/p(i) = \exp(E(i)-E(j))$.

Note (errata, MALA): lec21 says "otherwise, return to step (a)" on rejection. Read as standard MH: on rejection set $X^{k+1} = X^k$ (the rejected step still counts as an iteration). Re-proposing until acceptance would change the transition kernel and break detailed balance.

## Variants and scaling up

- **Metropolis** (symmetric $Q$): $A_{ij} = \min\{1,p(j)/p(i)\}$ — always accept uphill.
- **Gibbs** = MH with the single-site conditional proposal; $A\equiv1$ ([[gibbs-sampling]]).
- **Uniform proposal on $\{0,1\}^n$** (§18.4.3): $Q = [2^{-n}]$, $P_{ij} = 2^{-n}\min\{1,p(j)/p(i)\}$. From a high-probability $i$ a uniformly random $j$ is almost never better ⇒ chain rarely moves ⇒ slow mixing. Good proposals are local moves.
- **MALA vs ULA vs RWM** ([[langevin-discretization]]): ULA = MALA with acceptance forced to 1 (biased); random-walk Metropolis = MALA without the gradient term. In MALA the step size trades acceptance rate against exploration, not bias.
- Template: any approximate sampler with a computable transition density + MH correction = exact stationary law.

## Recognition

- Unnormalized target, a natural proposal move, no easy conditionals for Gibbs.
- "Modify this chain so its stationary law is $p$": add the MH accept step.
- Asymmetric proposal (state-dependent mean, e.g. $x - \delta\nabla f(x)$): keep $Q_{ji}/Q_{ij}$.
- "Remove the bias of ULA": MALA.
- MH vs global accept-reject: no envelope constant, $Z$ cancels, but samples are correlated and you need mixing.

## Applications

- Rejection sampling recap and "impose (18.4) locally" motivation (sources/6.7810/lec18-mcmc-algorithms.pdf#p5, #p6).
- Construction, conditions on $Q$, Lemma 18.2 (sources/6.7810/lec18-mcmc-algorithms.pdf#p6, #p7).
- Propose/coin-flip implementation and $\ell_1$-projection Theorem 18.1 (sources/6.7810/lec18-mcmc-algorithms.pdf#p8).
- Uniform proposal on a binary MRF and slow mixing (sources/6.7810/lec18-mcmc-algorithms.pdf#p8, #p9).
- MALA: ULA step as proposal, bias removed at the same large step, Fig. LD.2 (sources/6.7810/lec21-langevin.pdf#p9, #p10).
- MALA needs only $\nabla\log\tilde p$ and ratios of $\tilde p$ (sources/6.7810/lec21-langevin.pdf#p11).
- Worked check: $f = x^2/2$, $\delta = 1$ ⇒ $q(y|x) = N(0,2)$ independent of $x$; ratio $\frac{e^{-y^2/2}e^{-x^2/4}}{e^{-x^2/2}e^{-y^2/4}} = e^{-(y^2-x^2)/4}$ — an independence sampler; ULA at this step would be biased.

### From 6.7720 (lec18 §1): the Metropolis filter

6.7720 puts a "Metropolis filter" on any irreducible proposal $Q$ with target weights $w$ ($\mu\propto w$). **One-line detailed balance with no WLOG case split (Lemma 1.1):** for $x\ne y$,
$$w(x)P(x\to y)=w(x)Q(x\to y)\min\Big\{1,\frac{w(y)Q(y\to x)}{w(x)Q(x\to y)}\Big\}=\min\{w(x)Q(x\to y),\,w(y)Q(y\to x)\},$$
symmetric in $x\leftrightarrow y$ (sources/6.7720/lec18.pdf#p1, #p2).

- **Acceptance rules are not unique:** Glauber is MH with heat-bath (Barker) acceptance $\frac{\mu(\sigma^{\oplus i})}{\mu(\sigma)+\mu(\sigma^{\oplus i})}$ instead of $\min\{1,\frac{\mu(\sigma^{\oplus i})}{\mu(\sigma)}\}$; any $a(x,y)$ making $w(x)Q(x\to y)a(x,y)$ symmetric works (sources/6.7720/lec18.pdf#p2; [[gibbs-sampling]]).
- **Hard-sphere gas** (the original application): move a random particle uniformly within radius $L$; accept iff no overlap and inside the box. Target uniform and proposal symmetric, so "accept iff valid" (sources/6.7720/lec18.pdf#p2).
- **vs noise+posterior chains:** MH proposes and may reject; data-augmentation chains always move by an exact posterior draw ([[data-augmentation-chains]]).
- **Inverse-problem posteriors:** random-walk MH with optimal acceptance $\approx0.234$, linearized and adaptive proposals, as the sampler for Bayesian inversion (optional depth: Bui-Thanh 2012 lecture notes §7.3, not local; content from the U16 proposal, not re-read here; [[bayesian-inversion-laplace]]).

Note (6.7720): the notes require only that $Q$ be irreducible and never address aperiodicity. Reversibility holds for any $Q$ (Lemma 1.1), but the Metropolized chain can be periodic if no proposal is ever rejected and $Q$ has no self-loops (e.g. uniform target, symmetric $Q$ on a bipartite graph); lazify or ensure some rejection. Missing citation "[???]" for the hard-spheres scheme (Metropolis et al. 1953).

## Facets

- statement
- derivation
- recognition
- applications
- acceptance-ratio-Z-cancels
- hastings-correction-asymmetric-Q
- rejected-mass-to-self-loop
- proposal-conditions-self-loops-connected
- l1-projection-theorem
- metropolis-symmetric-special-case
- gibbs-as-special-case
- uniform-proposal-slow-mixing
- mala-ula-step-as-proposal
- mala-asymmetric-proposal-ratio
- reject-means-stay
- min-flow-symmetric-proof
- barker-vs-metropolis-acceptance
- hard-spheres-local-moves

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
