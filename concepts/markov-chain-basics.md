---
id: markov-chain-basics
title: Finite Markov chains: stationarity and ergodicity
areas: [6.7810]
prereqs: []
confusable: []
shares_idea: [reversibility-detailed-balance, spectral-contraction]
sources: [sources/6.7810/lec18-mcmc-algorithms.pdf#p1, sources/6.7810/lec18-mcmc-algorithms.pdf#p2, sources/6.7810/lec18-mcmc-algorithms.pdf#p6, sources/6.7810/lec18-mcmc-algorithms.pdf#p7, sources/6.7810/lec19-mcmc-mixing.pdf#p4, sources/6.7810/lec19-mcmc-mixing.pdf#p5, sources/6.7810/lec19-mcmc-mixing.pdf#p8]
---

## Statement

The move (MCMC): to sample $p$, build a chain whose stationary law is $p$, check it is **ergodic**, and run it long enough; the stationary law is then the limit from any start.

Core facts. A chain on finite $\mathcal X$ ($|\mathcal X| = L$) is a row-stochastic matrix $P = [P_{ij}]$, $P_{ij}$ = probability of $i\to j$. If $\mu$ is the law at time $t$ (row vector), the law at $t+1$ is $\mu^TP$. $\pi$ is **stationary** if
$$\boxed{\ \sum_j\pi_jP_{ji} = \pi_i\quad\Longleftrightarrow\quad\pi^TP = \pi^T\ }$$
If $P$ is **irreducible** (every state reachable from every other) and **aperiodic**, it is **ergodic**: unique stationary $\pi$, and $\mu^TP^t\to\pi^T$ from any start.

Read it as: $\pi$ is the left eigenvector for eigenvalue 1, $\mathbf 1$ the right one ($P\mathbf 1 = \mathbf 1$); ergodicity is what makes "run the chain long enough" a valid sampler. How long is a separate question (mixing).

## Why it works

- **$|\lambda|\le1$** for every eigenvalue: $|\lambda|\,\|v\|_\infty = \|Pv\|_\infty\le\max_x\sum_yP_{xy}|v(y)|\le\|v\|_\infty$.
- **Irreducible + aperiodic** ⇒ (Perron–Frobenius) eigenvalue 1 is simple and all others have $|\lambda_j|<1$; the notes use this without proof. For reversible chains Lemma 19.1 orders the real spectrum $1 = \lambda_1>\lambda_2\ge\dots\ge\lambda_L>-1$.
- **Design-time sufficient conditions**: self-loops $P_{ii}>0$ ⇒ aperiodic; connected transition graph ⇒ irreducible (exactly the conditions imposed on MH's proposal $Q$).
- **Checking stationarity**: easiest via detailed balance ([[reversibility-detailed-balance]]).

## Variants and scaling up

- **Two-state chain** $P = \begin{pmatrix}1-\alpha&\alpha\\\beta&1-\beta\end{pmatrix}$: eigenvalues $1$ and $1-\alpha-\beta$; ergodic iff $\alpha+\beta\in(0,2)$ ($\alpha = \beta = 0$ reducible, $\alpha = \beta = 1$ periodic); $\pi = (\beta,\alpha)/(\alpha+\beta)$ (it is reversible: $\pi_0\alpha = \pi_1\beta$). Convergence rate $|1-\alpha-\beta|^t$.
- **Reversible chains** have real spectrum and an $L^2(\pi)$-orthonormal eigenbasis — the input to the spectral mixing bound ([[spectral-contraction]]).
- **Zero-probability states** ($p(i) = 0$) are transient and dropped; the recurrent states form one class (lec18 footnote 3).
- **Lazy version** $\frac12(I+P)$: same $\pi$, aperiodic, eigenvalues in $[0,1]$.

## Recognition

- Any MCMC question: first check irreducible, aperiodic, correct stationary law.
- Periodicity trap: a chain that deterministically flips (bipartite moves) needs self-loops.
- "Find the stationary distribution": solve $\pi^TP = \pi^T$ (or try detailed balance first).
- Eigenvalue questions: 1 with left eigenvector $\pi$, right eigenvector $\mathbf 1$; others in the unit disc.

## Applications

- MCMC set-up: construct $P$ with $\pi = p_x$ from $\tilde p_x$ only (sources/6.7810/lec18-mcmc-algorithms.pdf#p1, #p2).
- MH proposal conditions ($Q_{ii}>0$, $G(Q)$ connected) ⇒ aperiodic, irreducible; inherited by $P$ (sources/6.7810/lec18-mcmc-algorithms.pdf#p6, #p7).
- Lemma 19.1 spectrum ordering and left/right eigenvectors; Example 19.1 two-state chain (sources/6.7810/lec19-mcmc-mixing.pdf#p4, #p5).
- Eigenvalue bound $|\lambda|\le1$ in the proof of Lemma 19.1 (sources/6.7810/lec19-mcmc-mixing.pdf#p8).

## Facets

- statement
- derivation
- recognition
- applications
- left-vs-right-eigenvector
- irreducible-aperiodic-ergodic
- self-loops-aperiodicity
- eigenvalue-at-most-one
- two-state-chain
- transient-zero-probability-states

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
