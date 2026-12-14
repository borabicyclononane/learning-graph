---
id: spectral-contraction
title: Spectral contraction bound on mixing
areas: [6.7810]
prereqs: [markov-chain-basics, reversibility-detailed-balance, coupling-method]
confusable: [coupling-method, synchronous-coupling-ula]
shares_idea: [synchronous-coupling-ula, reversibility-detailed-balance]
sources: [sources/6.7810/lec19-mcmc-mixing.pdf#p3, sources/6.7810/lec19-mcmc-mixing.pdf#p4, sources/6.7810/lec19-mcmc-mixing.pdf#p5, sources/6.7810/lec19-mcmc-mixing.pdf#p6, sources/6.7810/lec19-mcmc-mixing.pdf#p7, sources/6.7810/lec19-mcmc-mixing.pdf#p8, sources/6.7810/lec19-mcmc-mixing.pdf#p9]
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

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
