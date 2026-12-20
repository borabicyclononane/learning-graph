---
id: markov-chain-basics
title: Finite Markov chains: stationarity and ergodicity
areas: [6.7810, 6.7720]
prereqs: []
confusable: [optional-stopping]
shares_idea: [reversibility-detailed-balance, spectral-contraction, stationary-iterations-splitting, greens-functions-distributions, maximum-principle]
sources: [sources/6.7810/lec18-mcmc-algorithms.pdf#p1, sources/6.7810/lec18-mcmc-algorithms.pdf#p2, sources/6.7810/lec18-mcmc-algorithms.pdf#p6, sources/6.7810/lec18-mcmc-algorithms.pdf#p7, sources/6.7810/lec19-mcmc-mixing.pdf#p4, sources/6.7810/lec19-mcmc-mixing.pdf#p5, sources/6.7810/lec19-mcmc-mixing.pdf#p8, sources/6.7720/lec17.pdf#p1, sources/6.7720/lec17.pdf#p2, sources/6.7720/lec17.pdf#p3, sources/6.7720/lec17.pdf#p4, sources/6.7720/lec17.pdf#p5, sources/6.7720/lec17.pdf#p6, sources/6.7720/lec19.pdf#p2, sources/6.7720/lec19.pdf#p8, sources/6.7720/pset6.pdf#p1, sources/6.7720/lec10.pdf#p5]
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

### From 6.7720 (lec17, lec19 App. A)

6.7720 writes $\Omega$, $\mu$ for the stationary law and $P(x\to y)$, and frames the move as the "MCMC paradigm": design an ergodic $P$ with stationary $\mu$ and efficiently implementable transitions, run it $T$ steps from any start (lec17 p3).

- **Markov property and $\mu_t=\mu_0P^t$**; $P$ as a random walk on a weighted digraph (sources/6.7720/lec17.pdf#p1).
- **Simple random walk on a graph** $P_G=D_G^{-1}A_G$ with $\mu_G(v)=\deg(v)/2|E|$ (check: $\mu_GP_G=\frac1{2|E|}d^\top D^{-1}A=\frac1{2|E|}\mathbf 1^\top A=\mu_G$); irreducible iff $G$ connected; every vertex has period $\le2$ ($P^2(v,v)>0$), so aperiodic iff $G$ is not bipartite (sources/6.7720/lec17.pdf#p2, #p4).
- **Birth-death chains** on $\{0..n\}$ with $(d_k,r_k,b_k)$; stationary law $\pi_k\propto w_k=\prod_{i=1}^k b_{i-1}/d_i$ via [[reversibility-detailed-balance]] (sources/6.7720/lec17.pdf#p2, #p4).
- **A stationary law always exists (Lemma 2.1):** take $v$ with $vP=v$ (exists since $P\mathbf1=\mathbf1$ and $P^\top$ has the same eigenvalues), set $\mu\propto|v|$; $|v(x)|\le\sum_y|v(y)|P(y\to x)$, and strict inequality anywhere would contradict $\sum_x P(y\to x)=1$ after summing over $x$ (sources/6.7720/lec17.pdf#p6).
- **Two barriers and the Fundamental Theorem (Thm 2.2):** disconnected chains have many stationary laws, a deterministic cycle never converges; irreducible gives uniqueness, aperiodic gives convergence. Proof by Doeblin coupling, lec19 §1.1 ([[coupling-method]]) (sources/6.7720/lec17.pdf#p3).
- **Ergodic implies $P^{t^*}>0$ entrywise (Lemma 1.2):** $P^{s+\ell}(x,y)\ge P^s(x,x)P^\ell(x,y)$, and returns at coprime times $j,k$ give returns at all times $>jk-j-k$ (the Frobenius number, the largest non-representable integer), i.e. at all times $\ge(j-1)(k-1)$ (sources/6.7720/lec19.pdf#p2, #p8).
- **Lazification** $\frac{\mathrm{Id}+P}2$ keeps irreducibility and stationary laws (sources/6.7720/lec17.pdf#p3, #p4).
- **Perfect matchings by random swaps:** $P$ symmetric so uniform is stationary, but the chain is reducible on $C_{2n}$ (two disjoint matchings) (sources/6.7720/lec17.pdf#p4, #p5).
- [pset] **A Markovian coupling is itself a chain on $\Omega^2$**, so it has a stationary law by Lemma 2.1; used to get stochastic domination (pset6 Ex1(a); sources/6.7720/pset6.pdf#p1; no official solution).
- **Hitting times: first-step analysis vs martingales.** First-step recurrences (e.g. $\Pr[T_B<\infty]$ with characteristic roots $1$ and $\frac p{1-p}$) need Markov structure; optional stopping does not (lec10 footnote 2, sources/6.7720/lec10.pdf#p5; [[optional-stopping]]). Bridges (taught directly): hitting probabilities are discrete-harmonic and obey a maximum principle ([[maximum-principle]]); expected hitting times are sums of the killed chain's Green's function ([[greens-functions-distributions]]); Jacobi on a graph Laplacian is a lazy-able random walk ([[stationary-iterations-splitting]]).

Note (errata, 6.7720): lec17 eq. (1) conditions on $X_{t-1}=x_t$ (should be $x_{t-1}$); Ex. 4 prints $w_k=\prod_{i=1}^kb_{k-1}/d_k$ (should be $b_{i-1}/d_i$); lec19 p8 calls the threshold $s^*(x)$ "the Frobenius number" and says $\mathrm{LCM}(j,k)=jk$ suffices (true but loose: every integer $\ge(j-1)(k-1)$ works, and the Frobenius number proper is $jk-j-k$, the largest integer that is not representable).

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
- markov-property
- srw-on-graph
- degree-stationary
- bipartite-periodicity
- stationary-exists-abs-trick
- two-barriers
- ergodic-implies-primitive
- perfect-matching-swap-reducible
- mcmc-paradigm

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
