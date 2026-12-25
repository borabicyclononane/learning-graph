---
id: dirichlet-form-poincare
title: Dirichlet form and Poincare inequality (spectral gap as variance vs energy)
areas: [6.7720]
prereqs: [reversibility-detailed-balance, spectral-contraction, min-max-rayleigh]
confusable: [conductance-cheeger]
shares_idea: [discrete-laplacian-spectrum, poincare-friedrichs-coercivity, stationary-iterations-splitting, pde-operators-as-linear-algebra, spectral-contraction, lipschitz-concentration-isoperimetry, descent-lemma-rate-hierarchy, greens-functions-distributions]
sources: [sources/6.7720/lec20.pdf#p1, sources/6.7720/lec20.pdf#p2, sources/6.7720/lec20.pdf#p3, sources/6.7720/lec20.pdf#p4, sources/6.7720/lec20.pdf#p5, sources/6.7720/lec20.pdf#p8, sources/6.7720/lec21.pdf#p1, sources/6.7720/lec21.pdf#p4, sources/6.7720/lec17.pdf#p2, sources/18.303/minmax.pdf#p1, sources/18.303/minmax.pdf#p2, https://darkwing.uoregon.edu/~dlevin/MARKOV/mcmt2e.pdf#s13.2]
---

## Statement

The move: to control how fast a reversible chain forgets its start, or how much a function can vary under $\mu$, **compare the local variance across one transition (the Dirichlet form, an energy) with the global variance**. A Poincare inequality $C\,\mathrm{Var}_\mu f\le\mathcal E_P(f,f)$ for all $f$ is a lower bound on the spectral gap; plugging in one test function gives an upper bound.

Setting (lec20 §1, $P$ reversible w.r.t. $\mu$, $\langle f,g\rangle_\mu=\sum_x\mu(x)f(x)g(x)$, eigenvalues $1=\lambda_1\ge\lambda_2\ge\dots\ge\lambda_{|\Omega|}\ge-1$, $\gamma=\lambda_1-\lambda_2$, $\lambda_*=\max\{\lambda_2,|\lambda_{|\Omega|}|\}$, $\gamma_*=1-\lambda_*$):

- **Dirichlet form (Def 1).** $\mathcal E_P(f,g)=\langle f,(\mathrm{Id}-P)g\rangle_\mu=\frac12\sum_{x,y}\mu(x)P(x\to y)(f(x)-f(y))(g(x)-g(y))$. "The matrix $\mathrm{Id}-P$ is sometimes called the Laplacian."
- **Variance in pair form.** $\mathrm{Var}_\mu(f)=\langle f,f\rangle_\mu-\langle f,1\rangle_\mu^2=\frac12\sum_{x,y}\mu(x)\mu(y)(f(x)-f(y))^2$.
- **Poincare inequality (Def 2)** with constant $C$: $C\cdot\mathrm{Var}_\mu(f)\le\mathcal E_P(f,f)$ for all $f$.
- **Fact 1.7.**
$$\boxed{\gamma=\inf_{f\ne\text{const}}\frac{\mathcal E_P(f,f)}{\mathrm{Var}_\mu(f)}}$$
so $\gamma$ is the best Poincare constant ("the Poincare constant of $P$").
- **$\chi^2$ contraction (proof of Thm 1.5).** $\chi^2(\nu\|\mu)-\chi^2(\nu P\|\mu)=\mathcal E_{P^2}(\frac{d\nu}{d\mu},\frac{d\nu}{d\mu})\ge(1-\lambda_*^2)\chi^2(\nu\|\mu)$, hence $\chi^2(\nu P\|\mu)\le\lambda_*^2\chi^2(\nu\|\mu)$ and (Thm 1.5) $T_{mix}(\epsilon;\mu_0)\le\frac1{\gamma_*}\log\frac{\sqrt{\chi^2(\mu_0\|\mu)}}{2\epsilon}$; worst start ($\chi^2\le\frac1{\mu_{min}}$): $T_{mix}(\epsilon)\le\frac1{\gamma_*}\big(\frac12\log\frac1{\mu_{min}}+\log\frac1{2\epsilon}\big)$.

Read it as: $\mathcal E_P(f,f)$ is the expected squared jump of $f$ along one step from stationarity, $\mathrm{Var}_\mu f$ is the expected squared jump between two *independent* draws. The gap says one step already captures a $\gamma$ fraction of the full variance. In PDE language: $\mathrm{Id}-P$ is a (weighted, random-walk) Laplacian, $\mathcal E$ is its energy, $\mathrm{Var}$ is the $L^2$ norm of the mean-zero part, and $\gamma$ is its smallest nonzero eigenvalue.

## Why it works

**Pair form of $\mathcal E$ (summation by parts with detailed balance; taught directly, the lecture states it).** Expand $\frac12\sum_{x,y}\mu(x)P(x\to y)(f(x)-f(y))^2=\frac12\sum_x\mu(x)f(x)^2\sum_yP(x\to y)+\frac12\sum_y f(y)^2\sum_x\mu(x)P(x\to y)-\sum_{x,y}\mu(x)P(x\to y)f(x)f(y)$. Row sums give $\sum_yP(x\to y)=1$, stationarity gives $\sum_x\mu(x)P(x\to y)=\mu(y)$, so this is $\langle f,f\rangle_\mu-\langle f,Pf\rangle_\mu=\langle f,(\mathrm{Id}-P)f\rangle_\mu$. Detailed balance makes the off-diagonal sum symmetric, which is what lets the bilinear version $\mathcal E_P(f,g)$ be written symmetrically. The variance pair form is the same computation with $P(x\to y)$ replaced by $\mu(y)$ (the one-step "mix completely" chain $\mathbf 1\mu^\top$).

**Fact 1.7 (Courant-Fischer; the lecture cites it).** $P$ is self-adjoint in $\langle\cdot,\cdot\rangle_\mu$ (Fact 1.3: detailed balance is self-adjointness on the indicator basis), so it has an $L^2(\mu)$-orthonormal eigenbasis $\psi_1=\mathbf 1,\psi_2,\dots$ (Lemma A.1). Write $f=\sum_i a_i\psi_i$, $a_i=\langle f,\psi_i\rangle_\mu$. Then $\mathrm{Var}_\mu f=\sum_{i\ge2}a_i^2$ and $\mathcal E_P(f,f)=\sum_{i\ge2}(1-\lambda_i)a_i^2\ge(1-\lambda_2)\sum_{i\ge2}a_i^2$, with equality at $f=\psi_2$. This is the Rayleigh quotient of $\mathrm{Id}-P$ restricted to the orthogonal complement of the constants ([[min-max-rayleigh]]).

**$\chi^2$ contraction (lec20 p4).** Let $h=\frac{d\nu}{d\mu}$. Reversibility gives $\frac{d(\nu P)}{d\mu}=Ph$ (since $\langle\frac{d(\nu P)}{d\mu},g\rangle_\mu=\nu^\top Pg=\langle h,Pg\rangle_\mu=\langle Ph,g\rangle_\mu$). Then $\chi^2(\nu\|\mu)=\mathrm{Var}_\mu h$ and, using $\langle Ph,1\rangle_\mu=\langle h,1\rangle_\mu$,
$$\chi^2(\nu\|\mu)-\chi^2(\nu P\|\mu)=\langle h,h\rangle_\mu-\langle Ph,Ph\rangle_\mu=\langle h,(\mathrm{Id}-P^2)h\rangle_\mu=\mathcal E_{P^2}(h,h).$$
$P^2$ is reversible with eigenvalues $\lambda_i^2$, so its gap is $1-\lambda_*^2$ and Fact 1.7 for $P^2$ gives $\mathcal E_{P^2}(h,h)\ge(1-\lambda_*^2)\mathrm{Var}_\mu h$. Iterate, then pass to TV with $\|\mu-\nu\|_{TV}^2\le\frac14\chi^2(\nu\|\mu)$ (Lemma 1.2, Cauchy-Schwarz), and bound the start by $\sup_{\mu_0}\chi^2(\mu_0\|\mu)=\frac1{\mu_{min}}-1$. This is the 6.7810 argument of [[spectral-contraction]] with $f^{(t)}=\mu^{(t)}/\pi-1$ renamed $h-1$; the two bounds agree.

**Test-function upper bound (lec20 p5).** Any non-constant $f$ gives $\gamma\le\mathcal E_P(f,f)/\mathrm{Var}_\mu f$. With $f=\mathbb 1_S$: $\mathcal E_P(\mathbb 1_S,\mathbb 1_S)=Q(S,S^c)=\sum_{x\in S,y\notin S}\mu(x)P(x\to y)$ and $\mathrm{Var}_\mu\mathbb 1_S=\mu(S)\mu(S^c)$, so $\gamma\le\frac{Q(S,S^c)}{\mu(S)\mu(S^c)}\le2\Phi(S)$ when $\mu(S)\le\frac12$. This is the easy half of Cheeger ([[conductance-cheeger]]).

## Variants and scaling up

- **Gap vs absolute gap.** The Poincare constant is $\gamma=1-\lambda_2$; mixing needs $\gamma_*=1-\lambda_*$, which also sees $\lambda_{|\Omega|}$ (near-periodicity). They coincide when all eigenvalues are $\ge0$: lazy chains $\frac{\mathrm{Id}+P}2$, and every noise-plus-posterior chain (lec20 Remark 1; [[data-augmentation-chains]]).
- **Lipschitz variance bound (lec21 p1).** If $|f(x)-f(y)|\le L$ whenever $P(x\to y)>0$, then $\mathcal E_P(f,f)\le\frac12\sum_{x,y}\mu(x)P(x\to y)L^2=\frac{L^2}2$, so $\mathrm{Var}_\mu f\le\frac{L^2}{2\gamma}$. The first step of "mixing implies concentration" ([[lipschitz-concentration-isoperimetry]]).
- **Efron-Stein from Poincare (taught directly; the lecture states the value $\gamma=1/n$).** Uniform $\mu$ on $\{\pm1\}^n$, Glauber = pick $i$, resample $\sigma_i$ uniformly, so $P(\sigma\to\sigma^{\oplus i})=\frac1{2n}$. Characters $\chi_S(\sigma)=\prod_{i\in S}\sigma_i$ are eigenfunctions with eigenvalue $1-\frac{|S|}n$, so $\gamma=\frac1n$. Then $\mathcal E_P(f,f)=\frac1{4n}\sum_i\mathbb E(f(\sigma)-f(\sigma^{\oplus i}))^2$ and Poincare gives $\mathrm{Var}f\le\frac14\sum_i\mathbb E(f(\sigma)-f(\sigma^{\oplus i}))^2\le\frac{nL^2}4$ for Hamming-$L$-Lipschitz $f$: Efron-Stein, "a variance analog of McDiarmid".
- **Poisson equation and the resolvent (taught directly).** On mean-zero functions $\|(\mathrm{Id}-P)^{-1}\|_{L^2(\mu)}=1/\gamma$, and $g=\sum_{k\ge0}P^kf$ solves $(\mathrm{Id}-P)g=f$ for mean-zero $f$ (converges when $\lambda_*<1$). This $g$ is the function behind the exchangeable-pairs $F(x,x')=g(x)-g(x')$ in lec21 p4 ([[greens-functions-distributions]]).
- **Comparison of Dirichlet forms, canonical paths, log-Sobolev** (KL instead of $\chi^2$): not taught in 6.7720 (lec20 Theme 1.1 names KL only); vocab.

**PDE bridges (taught directly; the course does not make them).**
- *Graph Laplacian.* For simple random walk on $G$, $P_G=D_G^{-1}A_G$ (lec17 p2), so $\mathrm{Id}-P_G=D_G^{-1}L_G$ with $L_G=D_G-A_G$, the random-walk normalization of the graph Laplacian. For a general reversible chain, $\mathrm{Id}-P=D_\mu^{-1}L_c$ with $L_c$ the Laplacian of the conductance graph $c(x,y)=\mu(x)P(x\to y)$.
- *Discrete Laplacian spectrum.* SRW on the $n$-cycle: $\mu$ uniform, $(\mathrm{Id}-P)f(i)=-\frac12(f(i+1)-2f(i)+f(i-1))$, $\mathcal E(f,f)=\frac1{2n}\sum_i(f(i+1)-f(i))^2$ (a discrete $\int|u'|^2$), eigenvalues of $P$ are $\cos(2\pi k/n)$, so $\gamma=1-\cos(2\pi/n)\approx2\pi^2/n^2$: the scaled smallest nonzero eigenvalue of the periodic second difference ([[discrete-laplacian-spectrum]]). Slow mixing on a path or cycle, $\Theta(n^2)$ steps, is the same fact as $O(n^2)$ Jacobi sweeps for the 1D Poisson problem ([[stationary-iterations-splitting]]).
- *Jacobi on a graph Laplacian is a random walk.* For $L_Gx=b$, Jacobi's iteration matrix is $I-D_G^{-1}L_G=D_G^{-1}A_G=P_G$, the simple random walk; damped Jacobi with $\omega=\frac12$ has iteration matrix $\frac12(I+P_G)$, the lazy walk. Off the constants (the kernel of $L_G$), the error contracts by $\lambda_*$ per sweep for plain Jacobi and by $1-\frac\gamma2$ for the damped one, so the spectral gap is the convergence rate ([[stationary-iterations-splitting]]).
- *Continuum Poincare.* $\mathrm{Var}_\mu f\le\frac1\gamma\mathcal E(f,f)$ is the discrete form of the Neumann (Poincare-Wirtinger) inequality $\int_0^L|u-\bar u|^2\le(L/\pi)^2\int_0^L|u'|^2$, constant $\propto\mathrm{diam}^2$; Poincare-Friedrichs $\|u\|^2\le C_P\|\nabla u\|^2$ uses **zero boundary values instead of mean zero** to kill the constants ([[poincare-friedrichs-coercivity]]). Both say "the energy controls the $L^2$ norm off the kernel"; the coercivity that Lax-Milgram needs is the same inequality.
- *Optimization.* The PL inequality $\|\nabla f\|^2\ge2\mu(f-f^*)$ plays the same role for gradient flow: dissipation ($\|\nabla f\|^2$, like $\mathcal E$) controls the distance to equilibrium ($f-f^*$, like $\mathrm{Var}$), giving exponential decay by Gronwall ([[descent-lemma-rate-hierarchy]]; edge from the U05 proposal).

## Recognition

- "Lower bound the spectral gap", "show a Poincare inequality", "bound $\mathrm{Var}_\mu f$ by local differences": write $\mathcal E_P$ in pair form and compare term by term.
- "Upper bound the gap / show slow mixing": plug one test function into $\mathcal E/\mathrm{Var}$ (an indicator of a bottleneck set, or a slowly varying function like the magnetization).
- $\chi^2$ or $L^2(\mu)$ arguments for reversible chains: the decrement is a Dirichlet form of $P^2$.
- Anything stated as "energy vs $L^2$ norm", "smallest nonzero eigenvalue of a Laplacian", "coercivity off the kernel": the same inequality in another course.
- A function that changes by at most $L$ per transition: $\mathrm{Var}\le L^2/(2\gamma)$.

## Applications

- **Definitions, pair formula for Var, Poincare inequality, Fact 1.7** (sources/6.7720/lec20.pdf#p3).
- **Spectral gap implies rapid mixing (Thm 1.5)** via $\chi^2$ contraction and Lemma 1.2 (sources/6.7720/lec20.pdf#p2, #p3, #p4); facts 1.3-1.4 and their proofs (sources/6.7720/lec20.pdf#p2, #p8). Theme 1.1 (contract a nicer divergence than TV, then convert) (sources/6.7720/lec20.pdf#p1).
- **Worked example: two-state chain.** $P=\begin{pmatrix}1-\alpha&\alpha\\\beta&1-\beta\end{pmatrix}$, $\mu=\frac{(\beta,\alpha)}{\alpha+\beta}$, $\Delta=f(0)-f(1)$. Pair forms: $\mathcal E_P(f,f)=\mu(0)\alpha\Delta^2$ (the two ordered pairs give the same flow, and the $\frac12$ cancels the double count) and $\mathrm{Var}_\mu f=\mu(0)\mu(1)\Delta^2$. Ratio $=\alpha/\mu(1)=\alpha+\beta$, independent of $f$, and indeed $\lambda_2=1-\alpha-\beta$, so $\gamma=\alpha+\beta$ (taught directly; same chain as 6.7810 Ex. 19.1).
- **Test-function upper bound** $\gamma\le2\Phi(S)$ (sources/6.7720/lec20.pdf#p5).
- **Variance of Lipschitz functions and Efron-Stein** (sources/6.7720/lec21.pdf#p1).
- **Poincare-type constant for a path (18.303 bridge).** $\Delta x^2K$ (the path-graph Laplacian with killing at both ends) has $\lambda_1=4\sin^2(\frac{\pi}{2(N+1)})\approx\pi^2/N^2$, the slow-mixing rate on a path; the min-max principle is in sources/18.303/minmax.pdf#p1, #p2 (eigenvalue formula from the U09 proposal, taught directly here).
- Fact 1.7 cites Courant-Fischer without proof; the full spectral theory is LPW §13.2, Lemmas 13.6-13.7 and Remark 13.8 (optional depth: Levin-Peres-Wilmer 2e).

Note (errata): lec21 p1 states $\mathrm{Var}_\mu(f)\le L/\gamma$ for transition-Lipschitz $f$; the correct bound is $L^2/(2\gamma)$ (its $\mathrm{Var}_\mu f\le n$ for Hamming-1-Lipschitz $f$ on the hypercube is true but loose: the generic bound gives $n/2$, and the pair-form computation above gives $n/4$).

## Facets

- statement
- derivation
- recognition
- applications
- dirichlet-form-pair-formula
- summation-by-parts-via-detailed-balance
- variance-pair-formula
- poincare-inequality
- gap-as-rayleigh-quotient
- test-function-upper-bound
- chi2-decrement-is-dirichlet-form-of-P2
- gap-vs-absolute-gap
- I-minus-P-is-the-laplacian
- lipschitz-variance-bound
- efron-stein-hypercube
- mean-zero-vs-zero-boundary
- poisson-equation-resolvent
- pl-as-optimization-poincare

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-24 (core, derivation): Derived the pair form unaided (sign and pi(x)^2 typos in the middle line), read it correctly as small change over likely transitions, chose the +-1 test function for the barbell himself
- 2026-12-25 (core): h = 1 at stationarity, linked Var(h) to KL himself; skipped h_{t+1} = P h_t as routine without saying where reversibility enters; did not get the per-step factor for Var(Ph)
- 2026-12-25 (core): Eigenbasis split right; per-step factor stated as 1 - lambda_2 (not lambda_2^2 on the variance); Var(h_0) computed for the indicator, not indicator/pi, so got pi(1-pi) instead of 1/pi - 1; read gamma as the decrement factor
