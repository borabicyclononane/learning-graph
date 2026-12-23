---
id: spectral-contraction
title: Spectral contraction bound on mixing
areas: [6.7810, 6.7720]
prereqs: [markov-chain-basics, reversibility-detailed-balance, coupling-method]
confusable: [coupling-method, synchronous-coupling-ula]
shares_idea: [synchronous-coupling-ula, reversibility-detailed-balance, stationary-iterations-splitting, gd-quadratic-stability, dirichlet-form-poincare, power-inverse-rayleigh-iteration, ode-stability-regions-stiffness, poincare-friedrichs-coercivity, descent-lemma-rate-hierarchy, pde-operators-as-linear-algebra]
sources: [sources/6.7810/lec19-mcmc-mixing.pdf#p3, sources/6.7810/lec19-mcmc-mixing.pdf#p4, sources/6.7810/lec19-mcmc-mixing.pdf#p5, sources/6.7810/lec19-mcmc-mixing.pdf#p6, sources/6.7810/lec19-mcmc-mixing.pdf#p7, sources/6.7810/lec19-mcmc-mixing.pdf#p8, sources/6.7810/lec19-mcmc-mixing.pdf#p9, sources/6.7720/lec20.pdf#p1, sources/6.7720/lec20.pdf#p2, sources/6.7720/lec20.pdf#p3, sources/6.7720/lec20.pdf#p4, sources/6.7720/lec20.pdf#p6, sources/6.7720/lec20.pdf#p7, sources/6.7720/lec20.pdf#p8, sources/6.7720/lec20.pdf#p9, sources/6.7720/pset5.pdf#p2]
---

## Statement

The move: to bound how fast a **reversible** chain forgets its start, **change coordinates to the density ratio** $f^{(t)}=\mu^{(t)}/\pi-1$. In these coordinates one step of the chain is just multiplication by $P$, and $f^{(t)}$ is mean-zero under $\pi$, so in $L^2(\pi)$ it shrinks by at least $\lambda_\star$ per step. Then convert $L^2(\pi)$ back to TV by Cauchy-Schwarz, paying $1/\sqrt{\pi_{min}}$ for the start.

Core statements (ergodic, reversible $P$, $\langle a,b\rangle_{L^2(\pi)}=\sum_x\pi(x)a(x)b(x)$):
- **Lemma 19.1.** (a) real eigenvalues $1=\lambda_1>\lambda_2\ge\dots\ge\lambda_{|\mathcal X|}>-1$; (b) right eigenvectors orthonormal in $L^2(\pi)$; (c) if $\sum_xf(x)\pi(x)=0$ then $\|Pf\|_{L^2(\pi)}\le\lambda_\star\|f\|_{L^2(\pi)}$, $\lambda_\star:=\max_{j\ne1}|\lambda_j|<1$.
- **Proposition 19.1.**
$$\boxed{\max_\mu\|\mu^TP^t-\pi^T\|_{TV}\le\frac{\lambda_\star^t}{2\sqrt{\pi_{min}}}}\ (19.8),\qquad M_{mix}(\epsilon)\le\frac1{1-\lambda_\star}\log\Big(\frac1\epsilon\cdot\frac1{2\min_x\sqrt{\pi(x)}}\Big)\ (19.7).$$

Read it as: the spectral gap $1-\lambda_\star$ is the per-step contraction rate of mean-zero ratio functions; starting far away (small $\pi_{min}$) only costs a log.

## Why it works

1. **Ratio evolves by $P$ (needs detailed balance).** $\mu^{(t)}(y)=\sum_x\pi(x)\{1+f^{(t-1)}(x)\}P_{xy}=\pi(y)+\sum_xf^{(t-1)}(x)\pi(x)P_{xy}$; divide by $\pi(y)$ and use $\pi(x)P_{xy}=\pi(y)P_{yx}$: $f^{(t)}(y)=\sum_xP_{yx}f^{(t-1)}(x)$, i.e. $f^{(t)}=Pf^{(t-1)}$.
2. **Contract.** $\sum_x\pi f^{(t)}=0$, so Lemma 19.1(c) iterated: $\|f^{(t)}\|_{L^2(\pi)}\le\lambda_\star^t\|f^{(0)}\|_{L^2(\pi)}$ (19.10a).
3. **Back to TV.** $2\|\mu^{(t)}-\pi\|_{TV}=\|f^{(t)}\|_{L^1(\pi)}$ (19.9b) $\le\|f^{(t)}\|_{L^2(\pi)}$ (19.9c: Cauchy-Schwarz with $\sqrt{\pi}\cdot\sqrt{\pi}|g|$).
4. **Start.** $\|f^{(0)}\|^2_{L^2(\pi)}=\sum_x\mu^2(x)/\pi(x)-1\le1/\pi_{min}$ (since $\sum\mu^2/\pi\le\max_x(\mu(x)/\pi(x))\le1/\pi_{min}$). This gives (19.8).
5. **To mixing time.** $\lambda_\star^t=(1-(1-\lambda_\star))^t\le e^{-(1-\lambda_\star)t}$; set $e^{-(1-\lambda_\star)t}/(2\sqrt{\pi_{min}})\le\epsilon$.

**Lemma 19.1 (symmetrisation).** $|\lambda|\le1$: take sup norms in $Pv=\lambda v$ and use row-stochasticity. Detailed balance in matrix form $DP=P^TD$, $D=\mathrm{diag}(\pi)$, makes $S=D^{1/2}PD^{-1/2}$ symmetric, so it has real eigenvalues and Euclidean-orthonormal eigenvectors $u_j$; $v_j=D^{-1/2}u_j$ satisfy $Pv_j=\lambda_jv_j$ and $\langle v_j,v_k\rangle_\pi=u_j^Tu_k$. (c): $\langle f,\mathbf1\rangle_\pi=0$ removes the $v_1=\mathbf1$ component, so $f=\sum_{j\ge2}\langle v_j,f\rangle_\pi v_j$ and Parseval gives $\|Pf\|^2=\sum_{j\ge2}\lambda_j^2\langle v_j,f\rangle_\pi^2\le\lambda_\star^2\|f\|^2$. ($\lambda_\star<1$ for ergodic chains is quoted, not proved.)

## Variants and scaling up

- $\lambda_\star$ sees both $\lambda_2$ (bottlenecks, slow drift) and $\lambda_{|\mathcal X|}$ (near-periodicity); a lazy chain $\frac12(I+P)$ kills negative eigenvalues.
- Reversibility is used twice: real spectrum with $L^2(\pi)$-orthonormal basis, and the identity $f^{(t)}=Pf^{(t-1)}$.
- $\log(1/\sqrt{\pi_{min}})$ is typically $O(d)$ for $d$ variables, so whether mixing is polynomial is decided by the gap.
- Continuous-state analogue: per-step contraction of $W_2$ under strong convexity ([[synchronous-coupling-ula]]); the notes call (LD.1.6) "a continuous state space analog" of this bound.
- Alternative route without eigenvalues: [[coupling-method]].

## Recognition

- Small or structured chain where eigenvalues are computable (two-state, product chains, cycles).
- "What governs the convergence rate?" → second-largest eigenvalue modulus $\lambda_\star$.
- An $L^2$ argument is needed for a reversible chain: switch to $f=\mu/\pi-1$ and $\langle\cdot,\cdot\rangle_{L^2(\pi)}$.
- Proving a matrix built from detailed balance is symmetric: $D^{1/2}PD^{-1/2}$.

## Applications

- **Two-state chain (Ex. 19.1)**: $P=\begin{pmatrix}1-\alpha&\alpha\\\beta&1-\beta\end{pmatrix}$ has $\lambda_2=1-\alpha-\beta$ → $\max_\mu\|\mu P^t-\pi\|_{TV}\le|1-(\alpha+\beta)|^t\frac1{2\min\{\sqrt{\pi(0)},\sqrt{\pi(1)}\}}$; fastest at $\alpha+\beta=1$, one-step mixing at $\alpha=\beta=\frac12$; non-ergodic corners $\alpha=\beta=0$ (reducible) and $\alpha=\beta=1$ (periodic) (sources/6.7810/lec19-mcmc-mixing.pdf#p4, sources/6.7810/lec19-mcmc-mixing.pdf#p5).
- **Proposition 19.1 proof**: steps 1-5 above (sources/6.7810/lec19-mcmc-mixing.pdf#p6, sources/6.7810/lec19-mcmc-mixing.pdf#p7).
- **Lemma 19.1 proof** by symmetrisation and Parseval (sources/6.7810/lec19-mcmc-mixing.pdf#p7, sources/6.7810/lec19-mcmc-mixing.pdf#p8, sources/6.7810/lec19-mcmc-mixing.pdf#p9).
- **Why uniform-proposal MH mixes slowly**: small gap from poor proposals (sources/6.7810/lec18-mcmc-algorithms.pdf#p8; [[metropolis-hastings]]).
- Quiz coverage: none (quiz1-2025 is the midterm, lectures 1-14).

Note (errata): Lemma 19.1(b) indexes the eigenvectors $\{v_j\}_{j=1}^M$; $M=|\mathcal X|$. The proof of (a)-(b) writes "$\pi(x)>0$ by the detailed balance condition"; positivity comes from ergodicity.

### From 6.7720 (lec20)

Notation map: 6.7720 writes $\mu$ (stationary), $\lambda_*$, $\gamma=\lambda_1-\lambda_2$ (spectral gap), $\gamma_*=1-\lambda_*$ (absolute gap), eigenfunctions $\psi_i$; 6.7810 writes $\pi$, $\lambda_\star$, $f=\mu/\pi-1$. 6.7720 states the contraction in $\chi^2$: $\chi^2(\nu P\|\mu)\le\lambda_*^2\chi^2(\nu\|\mu)$, with $\chi^2(\nu\|\mu)=\mathrm{Var}_\mu(\frac{d\nu}{d\mu})$ and $\frac{d(\nu P)}{d\mu}=P\frac{d\nu}{d\mu}$ by reversibility; $\|\mu-\nu\|_{TV}^2\le\frac14\chi^2(\nu\|\mu)$ (Lemma 1.2) (sources/6.7720/lec20.pdf#p2, #p4).

- **Theme 1.1:** TV does not contract per step (cutoff), so contract $\chi^2$, KL, $W$ or a transportation metric and convert to TV at the end (sources/6.7720/lec20.pdf#p1; pset5 Ex4, sources/6.7720/pset5.pdf#p2).
- **Thm 1.5:** $T_{mix}(\epsilon)\le\frac1{\gamma_*}(\frac12\log\frac1{\mu_{min}}+\log\frac1{2\epsilon})$, identical to (19.7) once expanded. Proof via the Dirichlet form of $P^2$ ([[dirichlet-form-poincare]]), or via the spectral decomposition (sources/6.7720/lec20.pdf#p2, #p3, #p4, #p7, #p8).
- **Spectral decomposition (Lemma A.1):** $\frac{P^t(x\to y)}{\mu(y)}=\sum_i\lambda_i^t\psi_i(x)\psi_i(y)$, built from $A_\mu=D_\mu^{1/2}PD_\mu^{-1/2}$; $P^t\to\mathbf1\mu^\top$, the rank-one projector onto the top eigenspace, at rate $\lambda_*^t$ (sources/6.7720/lec20.pdf#p3, #p6, #p7).
- **Converse, the eigenfunction test (Lemma 1.6):** for $P\psi=\lambda_*\psi$ (so $\langle\psi,\mathbf1\rangle_\mu=0$), $\lambda_*^t|\psi(x)|=|\sum_y(P^t(x\to y)-\mu(y))\psi(y)|\le2\max|\psi|\cdot\|\delta_xP^t-\mu\|_{TV}$; at the maximizing $x$, $\lambda_*^{T_{mix}(\epsilon)}\le2\epsilon$, hence $T_{mix}(\epsilon)\ge(\frac1{\gamma_*}-1)\log\frac1{2\epsilon}$ (sources/6.7720/lec20.pdf#p3, #p8).
- **Spectrum characterizes ergodicity (Fact 1.4):** irreducible iff $\lambda_2<1$; aperiodic iff $\lambda_{|\Omega|}>-1$ (a bipartite chain has the $\pm1$ sign function as a $-1$ eigenfunction); lazification makes $\gamma=\gamma_*$ (sources/6.7720/lec20.pdf#p2, #p8, #p9).

**Bridges: the spectral view of an iteration (taught directly).**
- *Jacobi on a graph Laplacian is a random walk.* For $L_Gx=b$ with $L_G=D-A$, Jacobi is $x^+=D^{-1}(Ax+b)$, iteration matrix $D^{-1}A=P_G$; damped Jacobi with $\omega=\frac12$ is the lazy walk. The error contracts at rate $\lambda_*$ off the null space. With Dirichlet boundary values the walk is killed at the boundary: Jacobi for 1D Poisson has $\rho=\cos(\pi h)\approx1-\frac{\pi^2h^2}2$, so $O(n^2)$ sweeps, the same $O(n^2)$ as mixing on a path ([[stationary-iterations-splitting]]).
- *GD on a quadratic*, $e^+=(I-\eta H)e$: same picture, rate = spectral radius of the iteration matrix ([[gd-quadratic-stability]]); $(1-\mu/L)^T$ vs $\lambda_\star^t$, both about $\frac1{\text{gap}}\log\frac1\epsilon$ iterations ([[descent-lemma-rate-hierarchy]]; edge from U05).
- *Power iteration:* $\mu P^t\to\pi$ at rate $\lambda_\star$ is power iteration, with the dominant direction known and the mean-zero part decaying ([[power-inverse-rayleigh-iteration]]; edge from U11).
- *Stiffness:* ULA's mean factor $1-\delta/\sigma^2$ is forward-Euler stability, and an orthonormal eigenbasis from reversibility plays the role of normality ([[ode-stability-regions-stiffness]]; edge from U10). Symmetrizing by a weight ($DP=P^\top D$) is the same move as making $B^{-1}A$ self-adjoint in $\langle\cdot,\cdot\rangle_B$ ([[pde-operators-as-linear-algebra]]; edge from U09). A gap above the kernel controlling mean-zero functions is also what Poincare-Friedrichs gives ([[poincare-friedrichs-coercivity]]; edge from U13).

Note (errata, 6.7720): lec20 Thm 1.5 writes $T_{mix}(\epsilon;\delta_x,P)$ with $\chi^2(\mu_0\|\mu)$ on the right; it should be $T_{mix}(\epsilon;\mu_0,P)$. Proof of Lemma 1.6 drops $|\cdot|$ on $(P^t\psi)(x)$ and takes eigenvalue $\lambda_*$ where it could be $-\lambda_*$ (harmless).

## Facets

- statement
- derivation
- recognition
- applications
- ratio-function-evolves-by-P
- l2-contraction-mean-zero
- l1-le-l2-cauchy-schwarz
- initial-chi-square-le-inverse-pimin
- one-minus-a-le-exp
- symmetrised-matrix-S
- two-state-eigenvalue
- lambda-star-includes-negative-eigs
- chi2-formulation
- tv-le-half-sqrt-chi2
- spectral-decomposition-kernel
- rank-one-projector-limit
- eigenfunction-test-lower-bound
- gap-vs-absolute-gap
- spectrum-characterizes-ergodicity
- contract-in-a-nicer-divergence
- jacobi-is-random-walk

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-23 (core): Knew second eigenvalue controls the error and that 1 is the stationary one; no rate lambda_2^t, no value, no n^2. Tried l1 contraction via sign cancellation (correct but local; l1 not halved for TV)
- 2026-12-23 (core): Narrowing 1: saw shapes ordered by number of antinodes (more = smaller eigenvalue), even count, rotation degeneracy, link to PDEs, all unaided; set up the 3-term relation with a on the wrong side; didn't recognise it as a linear recurrence; guessed 1-a = o(1/n)
- 2026-12-23 (core): Transfer matrix, |eigenvalues| = 1, closing condition gives a = cos(2 pi k/n), gap ~ 1/n^2, Theta(n^2) steps: all his once the recurrence was written down. Practice, not a check
