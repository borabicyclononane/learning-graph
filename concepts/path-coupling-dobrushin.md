---
id: path-coupling-dobrushin
title: Path coupling and Dobrushin's condition (Hamming contraction)
areas: [6.7720]
prereqs: [coupling-method, gibbs-sampling, undirected-graph-separation]
confusable: [coupling-method]
shares_idea: [synchronous-coupling-ula, wasserstein-distance, spectral-contraction, stationary-iterations-splitting, lipschitz-concentration-isoperimetry]
sources: [sources/6.7720/lec19.pdf#p3, sources/6.7720/lec19.pdf#p4, sources/6.7720/lec19.pdf#p5, sources/6.7720/lec19.pdf#p6, sources/6.7720/lec19.pdf#p7, sources/6.7720/lec20.pdf#p1, sources/6.7720/lec20.pdf#p5, sources/6.7720/pset5.pdf#p1, sources/6.7720/pset5.pdf#p2, sources/6.7720/pset5.pdf#p3, sources/6.7720/lec21.pdf#p4, sources/6.7720/lec21.pdf#p5, https://darkwing.uoregon.edu/~dlevin/MARKOV/mcmt2e.pdf#ch14]
---

## Statement

The move: to prove $O(n\log n)$ mixing of a local chain, **couple one step only for adjacent states** (configurations differing in one coordinate) so that the expected distance shrinks by a factor $1-\frac\delta n$; **gluing couplings along a shortest path** extends the contraction to every pair. For Glauber dynamics, the adjacent-pair contraction reduces to bounding **Dobrushin influences**: how much pinning site $i$ differently can change the conditional law at site $j$.

**Dobrushin influence (lec19 Def 3).** For $\mu$ on $[q]^n$ and $i\ne j$,
$$R_\mu(i\to j)=\max_{\tau:[n]\setminus\{i,j\}\to[q]}\ \max_{b,c\in[q]}\big\|\mu_j^{\tau,i\leftarrow b}-\mu_j^{\tau,i\leftarrow c}\big\|_{TV},$$
over extendable pinnings ($\mu$ gives positive mass to some completion), with $R_\mu$ the $n\times n$ matrix of these, zero diagonal.

**Theorem 3.1 (Dobrushin's condition).**
$$\boxed{\|R_\mu\|_{\ell_\infty\to\ell_\infty}=\max_{i}\sum_jR_\mu(i\to j)\le1-\delta\ \Longrightarrow\ T_{mix}(\epsilon)\le O\Big(\frac n\delta\log\frac n\epsilon\Big)\ \text{for Glauber dynamics}}$$
The lecture states it and calls the proof beyond scope; pset5 Ex4 is the proof.

**Path coupling (pset5 Ex4(b)-(d)).** If $P$ moves only along edges of a graph $G$ on $\Omega$, and every edge $uv$ has a coupling $\xi_{uv}$ of $P(u\to\cdot),P(v\to\cdot)$ with $\mathbb E_{\xi_{uv}}[\mathrm{dist}_G(x,y)]\le1-\delta$, then every pair $u,v$ has a coupling with $\mathbb E[\mathrm{dist}_G]\le(1-\delta)\mathrm{dist}_G(u,v)$, and $T_{mix}(\epsilon)\le O(\frac1\delta\log\frac{\mathrm{diam}(G)}\epsilon)$.

Read it as: the chain is a contraction in the transportation (Wasserstein-1) metric with cost $\mathrm{dist}_G$, and a contraction only needs checking on neighbouring pairs because the metric is a path metric. TV is the same transportation cost with the discrete metric, and TV cannot contract in one step (the cutoff), which is why one contracts this other metric and converts at the end.

## Why it works

**Gluing (pset5 Ex4(b)).** If $\xi_{12}$ couples $\mu_1,\mu_2$ and $\xi_{23}$ couples $\mu_2,\mu_3$, then $\xi_{13}(x,z)=\sum_y\xi_{12}(x,y)\xi_{23}(y,z)/\mu_2(y)$ couples $\mu_1,\mu_3$: summing over $z$ gives $\sum_y\xi_{12}(x,y)\mu_2(y)/\mu_2(y)=\mu_1(x)$, and symmetrically for $x$. (Sample $Y\sim\mu_2$, then $X$ and $Z$ conditionally independently given $Y$.)

**Path lemma (Ex4(c)).** For $u=u_0,u_1,\dots,u_k=v$ a shortest path, glue the edge couplings $\xi_{u_{l-1}u_l}$ in sequence to get $(X_0,\dots,X_k)$ with each consecutive pair coupled. Triangle inequality: $\mathbb E\,\mathrm{dist}(X_0,X_k)\le\sum_l\mathbb E\,\mathrm{dist}(X_{l-1},X_l)\le k(1-\delta)=(1-\delta)\mathrm{dist}_G(u,v)$.

**Mixing time (Ex4(d)).** Iterate the coupling (Markovian, re-glued at each step from the current pair): $\mathbb E\,\mathrm{dist}(X_t,Y_t)\le(1-\delta)^t\mathrm{diam}(G)$. Since $\mathrm{dist}\ge\mathbb 1[x\ne y]$, $\|\mu_0P^t-\mu\|_{TV}\le\Pr[X_t\ne Y_t]\le\mathbb E\,\mathrm{dist}(X_t,Y_t)\le e^{-\delta t}\mathrm{diam}(G)$, which is $\le\epsilon$ at $t=\frac1\delta\log\frac{\mathrm{diam}}\epsilon$ ([[coupling-method]]).

**Dobrushin implies adjacent contraction (Ex4(e); worked computation, taught directly since no official solution exists; LPW Thm 15.1 does the Ising case).** Let $\sigma,\tau$ differ only at site $i$, so $d_H=1$. Both chains pick the **same** site $j$ uniformly.
- $j=i$ (prob $\frac1n$): both resample site $i$ from the same conditional (all other sites agree), so couple identically; $d_H$ becomes 0.
- $j\ne i$: the two conditionals at $j$ are pinnings that differ only at site $i$, so they are within $R_\mu(i\to j)$ in TV; use a maximal coupling, which disagrees with probability $\le R_\mu(i\to j)$; $d_H$ becomes 2 then, else stays 1.

So $\mathbb E\,d_H'\le\frac1n\cdot0+\frac1n\sum_{j\ne i}(1+R_\mu(i\to j))\le1-\frac1n+\frac{1-\delta}{n}=1-\frac\delta n$. Path coupling with per-step factor $1-\frac\delta n$ and $\mathrm{diam}=n$ gives $T_{mix}(\epsilon)\le\frac n\delta\log\frac n\epsilon$.

**Computing influences: the one-field trick.** For pairwise models, everything outside $\{i,j\}$ enters the conditional of $j$ only through one scalar field; maximize the TV over that field.

## Variants and scaling up

- **Influence sparsity (Lemma 3.2).** If $\mu$ has the global Markov property w.r.t. $G$ and $ij\notin E$, then pinning $[n]\setminus\{i,j\}$ pins $N(j)$, which separates $i$ from $j$, so $R_\mu(i\to j)=0$ ([[undirected-graph-separation]]). $R_\mu$ is a weighted, directed adjacency matrix of $G$.
- **Worst-case pinning:** extremize over the pinning of the other neighbours (hardcore: all other neighbours of $j$ out; colourings: count the available colours).
- **Direct path coupling for colourings** (Bubley-Dyer style, coupling the two chains' colour choices directly) gives $q>2\Delta$, which for integers is the same threshold $q\ge2\Delta+1$ that Dobrushin gives; the coupling route generalises where influences are hard to compute (optional depth: LPW ch. 14, not read here).
- **Same coupling, used for concentration:** the Hamming-contractive coupling yields sub-Gaussian tails for Hamming-Lipschitz functions (lec21 Thm 2.1, $\exp(-\delta t^2/(L^2n))$; [[lipschitz-concentration-isoperimetry]]).
- **Continuous analogue:** synchronous coupling of Langevin contracts $W_2$ under strong convexity ([[synchronous-coupling-ula]], [[wasserstein-distance]]).
- **Linear-algebra analogy (taught directly).** For a Gaussian $x\sim N(A^{-1}b,A^{-1})$, the Glauber conditional of $x_j$ is $N\big((b_j-\sum_{i\ne j}A_{ji}x_i)/A_{jj},\,1/A_{jj}\big)$: moving $x_i$ shifts the conditional mean of $x_j$ by weight $|A_{ji}|/A_{jj}$ (a Wasserstein influence; the TV influence is not bounded for unbounded spins). The Dobrushin-type condition $\max_i\sum_{j\ne i}|A_{ji}|/A_{jj}<1$ is a diagonal-dominance condition (for constant diagonal, exactly strict diagonal dominance), the classical sufficient condition for Jacobi and Gauss-Seidel to converge ([[stationary-iterations-splitting]]).

## Recognition

- "Show Glauber (or any single-site chain) mixes in $O(n\log n)$" for a weakly interacting model (high temperature, small fugacity, many colours).
- A one-step coupling is easy for neighbouring states but messy for far-apart ones: path coupling.
- "TV doesn't contract in one step but the chain mixes fast": contract a transportation metric instead.
- Computing an influence: pin everything else, reduce to one scalar field, maximize.

## Applications

- **The proof of Theorem 3.1** [pset]: pset5 Ex4 (a) TV cannot contract per step for hypercube Glauber ($\delta\le e^{-\Omega(n)}$), (b) gluing, (c) path lemma, (d) $T_{mix}$ in terms of $\mathrm{diam}$, (e) Dobrushin $\Rightarrow O(\frac n\delta\log\frac n\epsilon)$ (sources/6.7720/pset5.pdf#p2, #p3; no official solution). Theorem statement (sources/6.7720/lec19.pdf#p4).
- **Influence sparsity**, Lemma 3.2 (sources/6.7720/lec19.pdf#p4, #p5).
- **High-temperature Curie-Weiss (Cor 3.3), worked.** $\mu(\sigma)\propto\exp(\frac\beta{2n}\langle\sigma,\mathbf1\rangle^2)$. With $\lambda_\tau=\sum_{k\ne i,j}\tau_k$, the conditional of $j$ depends on the pinning only through $x=-\frac{2\beta}n\lambda_\tau$, and $R(i\to j)\le\sup_xf(x)$, $f(x)=\frac1{1+e^{-2z}e^x}-\frac1{1+e^{2z}e^x}$, $z=\beta/n$. $f>0$, $f\to0$ at $\pm\infty$, and $f'(x)=0\iff(e^{4z}-1)(e^{2x}-1)=0\iff x=0$, so the max is $f(0)=\frac{e^{2z}-1}{e^{2z}+1}=\tanh z$. Hence $R(i\to j)\le\tanh(\beta/n)\le\beta/n$, $\|R\|_{\ell_\infty\to\ell_\infty}\le\beta\frac{n-1}n<\beta$, and $\beta<1$ gives $O(n\log n)$ mixing (sources/6.7720/lec19.pdf#p5, #p6). Sharp: $\beta>1$ is torpid ([[conductance-cheeger]]; dynamical phase transition, sources/6.7720/lec20.pdf#p5).
- **Hardcore model (Cor 3.4):** worst case pins every other neighbour of $i$ and of $j$ out; then $\mu_j^{\tau,i\leftarrow in}=\delta_{out}$ and $\mu_j^{\tau,i\leftarrow out}$ is an isolated vertex, in w.p. $\frac\lambda{1+\lambda}$. So $R_\mu=\frac\lambda{1+\lambda}A_G$, $\|R\|=\frac{\lambda\Delta}{1+\lambda}<1\iff\lambda<\frac1{\Delta-1}$ (sources/6.7720/lec19.pdf#p6). The true threshold is $\lambda_c(\Delta)\approx\frac e{\Delta}$ (Remark 3, vocab).
- **Proper colourings (Cor 3.5):** $\mu_j^{\tau,i\leftarrow b}=\mathrm{Unif}(A_b)$ over colours available to $j$; $|A_b|\ge q-\Delta$ and $|A_b\triangle A_c|\le2$ give $R\le\frac{A_G}{q-\Delta}$, $\|R\|\le\frac\Delta{q-\Delta}<1\iff q\ge2\Delta+1$ (Jerrum) (sources/6.7720/lec19.pdf#p6, #p7).
- **1D Ising: no phase transition** [pset]: $\Psi(i\to j)=\Pr[\sigma_j=+1\mid\sigma_i=+1]-\Pr[\sigma_j=+1\mid\sigma_i=-1]$ satisfies $|\Psi|\le\tanh\beta$ for neighbours (same one-field trick), and $\Psi(i\to k)=\Psi(i\to j)\Psi(j\to k)$ for $i<j<k$ because $\sigma_i\perp\sigma_k\mid\sigma_j$ on a path ([[conditional-independence]]), so correlations decay like $(\tanh\beta)^{|i-j|}$. $\Psi$ is a correlation, not a Dobrushin influence (pset5 Ex2; sources/6.7720/pset5.pdf#p2; no official solution).
- **Hardcore marginals by pinning** [pset]: $\frac\lambda{(1+\lambda)^{d+1}}\le\Pr[v\in S]\le\frac\lambda{1+\lambda}$, by conditioning on whether all neighbours are out (pset5 Ex1(d); sources/6.7720/pset5.pdf#p1; no official solution).
- **Why not TV (Theme 1.1):** sources/6.7720/lec20.pdf#p1 and pset5 Ex4(a); the transportation-metric remark (sources/6.7720/pset5.pdf#p3).
- **Reused for concentration** (sources/6.7720/lec21.pdf#p4, #p5).

## Facets

- statement
- derivation
- recognition
- applications
- tv-no-one-step-contraction
- gluing-couplings
- path-lemma-geodesics
- transportation-metric-dominates-tv
- dobrushin-influence-definition
- extendable-pinnings
- influence-sparsity-markov-property
- worst-case-pinning
- one-field-reduction-tanh
- hamming-contraction-1-minus-delta-over-n
- influence-vs-correlation
- dynamical-phase-transition
- diagonal-dominance-analogy

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
