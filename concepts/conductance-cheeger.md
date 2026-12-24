---
id: conductance-cheeger
title: Conductance and Cheeger's inequality (bottlenecks)
areas: [6.7720]
prereqs: [dirichlet-form-poincare, spectral-contraction]
confusable: [dirichlet-form-poincare]
shares_idea: [lipschitz-concentration-isoperimetry, discrete-laplacian-spectrum, min-max-rayleigh]
sources: [sources/6.7720/lec20.pdf#p1, sources/6.7720/lec20.pdf#p3, sources/6.7720/lec20.pdf#p4, sources/6.7720/lec20.pdf#p5, sources/6.7720/lec20.pdf#p6, sources/6.7720/lec20.pdf#p8, sources/6.7720/lec18.pdf#p4, sources/6.7720/lec21.pdf#p1, sources/6.7720/pset2.pdf#p2, sources/6.7720/pset2.pdf#p3, https://darkwing.uoregon.edu/~dlevin/MARKOV/mcmt2e.pdf#s13.2]
---

## Statement

The move: to bound the spectral gap **combinatorially**, look at cuts of the state space. To certify **slow** mixing, exhibit one set $S$ with $\mu(S)\le\frac12$ that the chain rarely leaves. To certify **fast** mixing, show that every such set leaks a lot.

**Conductance (lec20 Def 3).** For $P$ reversible w.r.t. $\mu$ and $S\subseteq\Omega$,
$$\Phi(S)=\frac{Q(S,S^c)}{\mu(S)},\quad Q(S,S^c)=\sum_{x\in S,\,y\notin S}\mu(x)P(x\to y),\qquad\Phi(P)=\inf_{S:\,0<\mu(S)\le1/2}\Phi(S).$$
$\Phi(S)$ is the probability of leaving $S$ in one step when started from $\mu$ restricted to $S$. Also called the isoperimetric constant, bottleneck ratio, or Cheeger constant.

**Theorem 2.1 (Cheeger's inequality).** For every reversible $P$:
$$\boxed{\tfrac12\Phi(P)^2\le\gamma\le2\Phi(P)}$$
The upper bound is saturated by the walk on the hypercube, the lower bound (up to a constant) by the walk on the cycle.

**Slow mixing recipe (lec20 §3).** One bottleneck set gives $\gamma\le2\Phi(S)$; then Lemma 1.6, $T_{mix}(\epsilon)\ge(\frac1{\gamma_*}-1)\log\frac1{2\epsilon}$ with $\gamma_*\le\gamma$, gives $T_{mix}\gtrsim1/\Phi(S)$.

Read it as: the gap is a "smooth" isoperimetric constant (the best ratio of energy to variance over all functions), and conductance is the same ratio restricted to indicator functions. Indicators can only do worse than the best function, which gives $\gamma\le2\Phi$; the converse says a good function can be rounded to a good cut while losing at most a square.

## Why it works

**Upper bound (lec20 p5).** Fact 1.7 with the test function $\mathbb 1_S$, $0<\mu(S)\le\frac12$:
$$\gamma\le\frac{\mathcal E_P(\mathbb 1_S,\mathbb 1_S)}{\mathrm{Var}_\mu(\mathbb 1_S)}=\frac{Q(S,S^c)}{\mu(S)\mu(S^c)}\le\frac{Q(S,S^c)}{\mu(S)\cdot\frac12}=2\Phi(S).$$
In the pair form of $\mathcal E$, $(\mathbb 1_S(x)-\mathbb 1_S(y))^2=1$ exactly when the step crosses the cut, and the $\frac12$ cancels the two crossing directions (which carry equal flow by reversibility). Minimize over $S$.

**Lower bound (statement level for this graph; the lecture defers to LPW; optional depth: Levin-Peres-Wilmer 2e, Thm 13.10 with Lemma 13.13).** Sketch: take the second eigenfunction $\psi_2$, keep its positive part on the side of smaller measure, $f=(\psi_2)_+$, which satisfies $(\mathrm{Id}-P)f\le\gamma f$ there. Write $\mathcal E(f,f)$ and $\|f\|^2$ through the level sets $\{f^2>t\}$ (co-area / sweep cut), each of which is a set of measure $\le\frac12$ and so leaks at rate $\ge\Phi$; Cauchy-Schwarz then gives $\Phi^2\lesssim\gamma$. For simple random walk this is the **sweep cut over the Fiedler vector**, i.e. spectral partitioning.

**Tightness, computed (taught directly; the lecture names the examples).**
- Hypercube, Glauber for uniform $\{\pm1\}^n$ (pick $i$, resample uniformly): $\gamma=\frac1n$ (eigenvalues $1-\frac{|S|}n$). The half-cube $S=\{\sigma_1=+1\}$ has $Q(S,S^c)=\frac12\cdot\frac1{2n}$, $\Phi(S)=\frac1{2n}$, so $2\Phi=\gamma$: upper bound tight.
- Cycle $C_n$, simple random walk: $\gamma=1-\cos\frac{2\pi}n\approx\frac{2\pi^2}{n^2}$. An arc of $n/2$ vertices has two boundary edges, $Q=2\cdot\frac1n\cdot\frac12=\frac1n$, $\Phi=\frac2n$, and $\frac12\Phi^2=\frac2{n^2}$: lower bound tight up to the constant $\pi^2$.

## Variants and scaling up

- **Graph conductance** (pset2 Ex3): $\varphi(S)=\frac{|E(S,\bar S)|}{\min\{\mathrm{Vol}(S),\mathrm{Vol}(\bar S)\}}$, $\mathrm{Vol}(S)=\sum_{v\in S}\deg v$, $\Phi(G)=\min_S\varphi(S)$; $G$ is an expander if $\Phi(G)\ge C$. For simple random walk ($\mu\propto\deg$), $Q(S,S^c)=\frac{|E(S,\bar S)|}{2|E|}$ and $\mu(S)=\frac{\mathrm{Vol}(S)}{2|E|}$, so this is the chain conductance; the $\min$ replaces the restriction $\mu(S)\le\frac12$. Cheeger then gives an SRW gap $\ge C^2/2$ (that link is taught directly).
- **Isoperimetry heuristic for concentration (lec21 p1):** rapid mixing $\Leftrightarrow$ every set of measure $\le\frac12$ leaks at rate $\gtrsim\gamma$; applied to the sublevel sets $A_s=\{f\le s\}$ of a transition-Lipschitz $f$, the mass of $A_s$ must grow geometrically in $s$, which is concentration ([[lipschitz-concentration-isoperimetry]]).
- **Conductance beats coupling sometimes:** for the Jerrum-Sinclair chain on perfect and near-perfect matchings, fast mixing is proved by conductance, while every Markovian coupling needs exponential time (Kumar-Ramesh) (lec20 p1, mention only; [[coupling-method]]).
- **Low-temperature bottlenecks motivate global moves:** Swendsen-Wang flips whole clusters to cross the $\pm$ bottleneck of the Ising model (lec18 p4; [[data-augmentation-chains]]).
- **Dynamical phase transition:** Curie-Weiss Glauber mixes in $O(n\log n)$ for $\beta<1$ (Dobrushin; [[path-coupling-dobrushin]]) and in $e^{\Omega(n)}$ for $\beta>1$ (this concept) (lec20 Remark 2).

## Recognition

- "Show this chain mixes slowly / torpidly": find a set of measure $\le\frac12$ with tiny boundary flow (symmetry-broken phases, two clusters joined by a thin bridge, a cut through low-probability "balanced" states).
- "Show the walk on this graph mixes fast": lower-bound the edge expansion of every set, then Cheeger.
- A free-energy picture with two wells (a function of an order parameter that is bimodal): the barrier between the wells is a bottleneck.
- Expander / edge-expansion / sparsest-cut language.

## Applications

- **Definition and the leaving-probability intuition** (sources/6.7720/lec20.pdf#p4).
- **Cheeger's inequality and the proof of the upper bound** (sources/6.7720/lec20.pdf#p5).
- **Torpid mixing of low-temperature Curie-Weiss (Thm 3.1), worked.** $\mu(\sigma)\propto\exp(\frac\beta{2n}\langle\sigma,\mathbf1\rangle^2)$, $\beta>1$, $n$ even. Cut $A=\{\langle\sigma,\mathbf1\rangle>0\}$ vs $B$. A Glauber step changes the magnetization by $\pm2$, so the only states of $B$ that can step into $A$ are the balanced ones, and $Q(A,B)=Q(B,A)\le\mu(\{\langle\sigma,\mathbf1\rangle=0\})$; by symmetry $\mu(A)=\frac12(1-\mu(\text{balanced}))$. The mass at mean magnetization $m$ is $\binom{n}{\frac{1+m}2n}e^{n\beta m^2/2}=\exp\big(n\,\varphi_\beta(m)\pm O(\log n)\big)$ with $\varphi_\beta(m)=h(m)+\frac\beta2m^2$, $h$ the entropy of a $\pm1$ variable with mean $m$ (Stirling). $\varphi_\beta'(0)=0$ and $\varphi_\beta''(m)=\frac1{m^2-1}+\beta$, so $\varphi''_\beta(0)=\beta-1>0$: $0$ is a local minimum, some $m^*\ne0$ has $\varphi_\beta(m^*)>\varphi_\beta(0)$, and $\mu(\text{balanced})\le\mathrm{poly}(n)e^{-n(\varphi_\beta(m^*)-\varphi_\beta(0))}$. Hence $\Phi(P)\le e^{-Cn}$ and $T_{mix}\ge e^{\Omega(n)}$ (sources/6.7720/lec20.pdf#p5, #p6; Lemma 1.6 on sources/6.7720/lec20.pdf#p3, #p8).
- **Sparse random graphs are expanders** [pset]: for $p\ge100\ln n/n$, multiplicative Chernoff and a union bound give $\Phi(G(n,p))\ge C$ w.h.p. (pset2 Ex3; sources/6.7720/pset2.pdf#p2, #p3; no official solution; the probabilistic engine is [[chernoff-mgf-method]] and [[union-bound-epsilon-net]]).
- **Motivation for Swendsen-Wang** (sources/6.7720/lec18.pdf#p4) and the **coupling-vs-conductance** remark (sources/6.7720/lec20.pdf#p1).

Note (errata): lec20 p4 says "$\Phi(P)>0$ if and only if $P$ is irreversible"; it should read "irreducible". In the Thm 3.1 proof (p5) the set of states of $A$ that can step into $B$ is written as the balanced set $\{\langle\sigma,\mathbf1\rangle=0\}$, which lies in $B$; the bound is right via $Q(A,B)=Q(B,A)$, as above. LPW's direct bottleneck bound on $t_{mix}$ (Thm 7.4) was not read; the lecture's route (Cheeger upper bound plus Lemma 1.6) is the one taught here.

## Facets

- statement
- derivation
- recognition
- applications
- conductance-definition
- edge-flow-Q
- half-measure-restriction
- indicator-test-function
- cheeger-lower-bound-sweep-stretch
- tightness-hypercube-cycle
- bottleneck-to-torpid-mixing
- curie-weiss-free-energy-phi-beta
- stirling-entropy-h
- graph-vs-chain-conductance

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-23 (core): Theta(m^2) right via lumping by symmetry to 4 states and a two-state approximation, unaided; no general lower-bound argument (flow across the cut / conductance not mentioned); bridge degree is m, not m-1
- 2026-12-23 (core): Knew pi_A = 2 pi on A and what had to be shown (P(X_s = bridge) <= pi(bridge)/pi(A)); told the step (apply P^s to pi_A <= pi/pi(A) entrywise), the union bound over time and the conductance statement
- 2026-12-24 (core, derivation): Indicator test function gives gap upper bound, 1/m^2 on the barbell, and indicators do not certify fast mixing: all his. Used Phi for the un-normalised flow Q(S,S^c), so an extra 1/pi(S)
- 2026-12-24 (core): Cycle: half arc, Phi = 1/n, cosine spreads the change so n edges x (1/n)^2, no single limiting edge: all his. Told Cheeger's inequality as the general statement (lower half not proved)
