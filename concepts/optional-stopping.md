---
id: optional-stopping
title: Optional stopping: find a zero-drift function, stop it, solve
areas: [6.7720, probability]
prereqs: [martingale-concentration]
confusable: [markov-chain-basics]
shares_idea: [chernoff-mgf-method, sgd-analysis, pde-operators-as-linear-algebra, greens-functions-distributions, maximum-principle]
sources: [sources/6.7720/lec10.pdf#p1, sources/6.7720/lec10.pdf#p2, sources/6.7720/lec10.pdf#p3, sources/6.7720/lec10.pdf#p4, sources/6.7720/lec10.pdf#p5, sources/6.7720/lec10.pdf#p6, sources/6.7720/lec10.pdf#p7, sources/6.7720/lec10.pdf#p8, sources/6.7720/lec09.pdf#p3, sources/6.7720/pset3.pdf#p3, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p4, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p5]
---

## Statement

The move: to compute or bound a **hitting probability or an expected hitting time**, build a function of the process with zero conditional drift (a martingale), or with a signed drift (super/submartingale); stop it at the hitting time $T$; check one optional-stopping condition (or stop at $T\wedge n$ and let $n\to\infty$); then solve $\mathbb EY_T=\mathbb EY_0$ for the unknown.

A **stopping time** $T\in\mathbb N\cup\{\infty\}$ w.r.t. $\{X_n\}$: each event $\{T=n\}$ is determined by $X_0,\dots,X_n$ ("first loss", "third time you triple your money"; not "last loss") (lec10 Def 1). $T\wedge n$ is again a stopping time (Fact 1.1).

**Theorem 1.2 (Optional Stopping).** $\{Y_n\}$ a martingale and $T$ a stopping time w.r.t. $\{X_n\}$. If one of
1. $\Pr[T\le L]=1$ for a constant $L$;
2. $|Y_{T\wedge n}|\le B$ a.s. for all $n$;
3. $\mathbb ET<\infty$ and $\mathbb E[|Y_n-Y_{n-1}|\mid X_0..X_{n-1}]\le C$ on $\{T\ge n\}$;

holds, then
$$\boxed{\mathbb E[Y_T]=\mathbb E[Y_0]}$$
For supermartingales $\mathbb EY_T\le\mathbb EY_0$, for submartingales $\ge$ (lec10 p6).

Read it as: a fair game stays fair at any time chosen without peeking at the future, as long as you cannot exploit an unbounded wait with unbounded stakes. The counterexample shows why a condition is needed: simple random walk stopped at the first hit of $+1$ has $\mathbb EY_T=1\ne0$ ($T<\infty$ a.s. but $\mathbb ET=\infty$, and $Y_{T\wedge n}$ is unbounded below) (p1).

## Why it works

**Lemma 1.3: the stopped process is a martingale (p2).** Write $Z_n=Y_{T\wedge n}=\sum_{k<n}Y_k\mathbb 1_{T=k}+Y_n\mathbb 1_{T\ge n}$. Every indicator here, and $Y_0..Y_{n-1}$, is determined by $X_0..X_{n-1}$ ($\mathbb 1_{T\ge n}=1-\mathbb 1_{T\le n-1}$); only $Y_n$ is not. So $\mathbb E[Z_n\mid X_{<n}]=\sum_{k<n}Y_k\mathbb 1_{T=k}+Y_{n-1}\mathbb 1_{T\ge n}=\sum_{k<n-1}Y_k\mathbb 1_{T=k}+Y_{n-1}\mathbb 1_{T\ge n-1}=Z_{n-1}$. Hence $\mathbb EY_{T\wedge n}=\mathbb EY_0$ for every $n$.

**Passing to the limit (p2-3).** $Y_{T\wedge n}\to Y_T$ pointwise when $T<\infty$.
- Condition 1: $Y_T=Z_L$ directly.
- Condition 2: bounded convergence.
- Condition 3: dominated convergence with $W=|Y_0|+\sum_{k\ge0}|Y_{k+1}-Y_k|\mathbb 1_{T\ge k+1}$, which dominates $|Y_{T\wedge n}|$ by telescoping and the triangle inequality. Conditioning each term on $X_{\le k}$ (the indicator is known then): $\mathbb EW\le\mathbb E|Y_0|+C\sum_k\Pr[T\ge k+1]=\mathbb E|Y_0|+C\,\mathbb ET<\infty$.

**Getting $\mathbb ET<\infty$ (Remark 1).** Apply the theorem at the bounded time $T\wedge n$ (condition 1), bound $\mathbb E[T\wedge n]$ uniformly in $n$, then monotone convergence gives $\mathbb ET<\infty$.

**Martingales to try** (the creative step):
- $S_n$ (fair walk), or the drift-corrected $S_n-(2p-1)n$ (biased walk);
- $S_n^2-n$ (fair walk, $\pm1$ steps) for expected times;
- $\varphi(S_n)=(\frac{1-p}{p})^{S_n}=e^{\theta S_n}$ with $\theta\ne0$ the nonzero root of $\mathbb Ee^{\theta X}=1$ (zero of the cumulant generating function), for probabilities in a biased walk;
- $Y^2+\alpha Y+\beta t$ with $\alpha,\beta$ chosen to make a submartingale (drift bounds);
- convex (concave) functions of martingales are sub- (super-)martingales (Lemma 3.1, Jensen).

## Variants and scaling up

- **One-sided hitting by a limit in the other barrier**: $\{T_B<\infty\}=\bigcup_A\{T_B<T_{-A}\}$, so $\Pr[T_B<\infty]=\lim_{A\to\infty}\Pr[T_B<T_{-A}]$ (p5).
- **Truncate, then monotone convergence** whenever $T$ is a.s. finite but not bounded (proof of Lemma 2.2, p5; Lemma 3.2, p6).
- **Drift / potential-function bound (Lemma 3.2).** Supermartingale $Y_t\in\{0,\dots,n\}$, $T=\min\{t:Y_t=0\}$, $\mathbb E[(Y_t-Y_{t-1})^2\mid\text{past}]\ge\sigma^2$ for $t<T$: then $\mathbb ET\le n^2/\sigma^2$. Proof: $Z_t=Y_t^2-2nY_t-\sigma^2t$ is a submartingale since $\mathbb E[Z_{t+1}-Z_t\mid\text{past}]=(2Y_t-2n)\mathbb E[\Delta]+\mathbb E[\Delta^2]-\sigma^2\ge0$ (first factor $\le0$, $\mathbb E\Delta\le0$). Stop at $T\wedge t$: $-n^2\le\mathbb EZ_0\le\mathbb EZ_{T\wedge t}\le-\sigma^2\mathbb E[T\wedge t]$, using $s^2-2ns\in[-n^2,0]$ on $\{0..n\}$; monotone convergence.
- **First-step analysis is the Markov alternative**: $\mathbb E\tau_k=1+\frac12(\mathbb E\tau_{k-1}+\mathbb E\tau_{k+1})$ with boundary zeros (p4), or the ratio recurrence with roots $1$ and $\frac p{1-p}$ (footnote 2, p5). It needs Markov structure; optional stopping does not (the 2-SAT distance process is not Markov) ([[markov-chain-basics]]).
- **PDE reading (taught directly).** For the fair walk on $\{-A,\dots,B\}$: the hitting probability $h(k)=\Pr_k[T_B<T_{-A}]=\frac{k+A}{A+B}$ is **discrete-harmonic**, $\frac12(h(k+1)-2h(k)+h(k-1))=0$ with $h(-A)=0$, $h(B)=1$; the expected exit time $u(k)=(k+A)(B-k)$ solves the **discrete Poisson problem** $-\frac12(u(k+1)-2u(k)+u(k-1))=1$ with $u=0$ on the boundary, which is exactly lec10's linear system. Generally $\mathbb E_xT=\sum_yG(x,y)$ for the Green's function $G$ of $I-P$ killed at the boundary ([[greens-functions-distributions]], [[pde-operators-as-linear-algebra]]); the martingale $h(S_n)$ along the walk is why harmonic functions obey the maximum principle ([[maximum-principle]]).

## Recognition

- "Probability the walk hits $B$ before $-A$", "expected time to absorption", "probability of ruin": optional stopping.
- No Markov structure (adversarial choices, history-dependent steps) but a quantity that drifts the right way on average: super/submartingale plus Lemma 3.2.
- Biased steps: look for $e^{\theta S_n}$ with $\theta$ the nonzero root of the CGF.
- An expected time: look for a quadratic martingale ($S_n^2-n$, or $Y^2-2nY-\sigma^2t$).
- A conserved weighted mass (degree-weighted red mass in the voter model): it is the martingale, and the absorption probability is its initial fraction.

## Applications

- **Theorem, proof and counterexample** (sources/6.7720/lec10.pdf#p1, #p2, #p3).
- **Fair gambler's ruin (Lemma 2.1), worked:** $|S_{T\wedge n}|\le\max\{A,B\}$, so condition 2 and $0=\mathbb ES_T=B\Pr[T=T_B]-A\Pr[T=T_{-A}]$ give $\Pr[T_{-A}<T_B]=\frac B{A+B}$. With $S_n^2-n$ (bounded increments, condition 3, $\mathbb ET<\infty$ from the first-step linear system): $\mathbb ET=\mathbb ES_T^2=\frac B{A+B}A^2+\frac A{A+B}B^2=AB$. Numbers: $A=B=10$ gives probability $\frac12$ and $100$ expected steps (sources/6.7720/lec10.pdf#p3, #p4).
- **Biased ruin (Lemma 2.2), $p<\frac12$:** $\varphi(S_n)$ with $0\le\varphi(S_{T\wedge n})\le(\frac{1-p}p)^B$ gives $\Pr[T_{-A}<T_B]=\frac{1-(p/(1-p))^B}{1-(p/(1-p))^{A+B}}$; then $\Pr[T_B<\infty]=(\frac p{1-p})^B$ and $\Pr[T_{-A}<\infty]=1$; $S_n-(2p-1)n$ stopped at $T_{-A}\wedge n$ gives $\mathbb E[T_{-A}\wedge n]\le\frac A{1-2p}$, then $\mathbb ET_{-A}=\frac A{1-2p}$ (sources/6.7720/lec10.pdf#p4, #p5).
- **2-SAT random walk (Thm 3.3):** with $x^*$ a satisfying assignment, $Y_t=d_H(x_t,x^*)$ is a supermartingale (an unsatisfied clause has at least one literal disagreeing with $x^*$, so resampling a random literal of it moves toward $x^*$ at least as often as away) with conditional second moment bounded below; Lemma 3.2 gives $O(n^2)$ expected rounds (sources/6.7720/lec10.pdf#p6, #p7). Moser-Tardos remark (vocab).
- **Voter / contagion model** [pset]: the degree-weighted red mass $R_t$ is a martingale, so $\Pr[\text{all red}]=R_0/2m$; a lower bound on the conditional variance of $R_t$ plus a Lemma 3.2 type argument gives expected duration $\le Cm^2$ (pset3 Ex4; sources/6.7720/pset3.pdf#p3; no official solution).
- **Insurance ruin (Lundberg)** [pset]: $S_n=S_{n-1}+A-\zeta_n$, $\zeta_n\sim N(\mu,\sigma^2)$, $\mu<A$; $X_n=S_0-S_n$ has increments $\zeta_n-A$. $\mathbb E e^{-\theta(\zeta-A)}=e^{\theta(A-\mu)+\theta^2\sigma^2/2}=1$ at $\theta=-\theta^*$, $\theta^*=\frac{2(A-\mu)}{\sigma^2}$, so $Z_n=e^{\theta^*X_n}$ is a martingale; ruin means $X_n\ge S_0$, and stopping at $T\wedge n$ gives $\Pr[\text{ruin}]\le e^{-2(A-\mu)S_0/\sigma^2}$. For $\zeta_n\sim\mathrm{Exp}$ with mean $\mu$, $\theta^*$ solves $e^{-\theta A}/(1-\theta\mu)=1$, a root that exists only below the MGF pole $1/\mu$ (pset3 Ex5; sources/6.7720/pset3.pdf#p3; solution sketch taught directly, no official solution).
- **Markov chains vs martingales** (lec09 Remark 1; sources/6.7720/lec09.pdf#p3).
- **SGD as a drift inequality:** $\mathbb E[\|x_{t+1}-x^*\|^2\mid x_t]\le\|x_t-x^*\|^2-h(f(x_t)-f^*)+h^2\sigma^2$, telescoped in expectation (6.7220 Thm 2.2 proof; sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p4, #p5). Same skeleton as Lemma 3.2: a potential whose conditional drift is controlled ([[sgd-analysis]]).
- Monte Carlo PDE solvers (walk-on-spheres) estimate harmonic functions by stopped random walks (taught directly; no course source).

Note (errata, lec10): p4 "when initialized at $\tau_k$" should read "initialized at $k$". p5 "$\Pr[T_A<\infty]=\lim_{A\to\infty}\Pr[T_{-A}<T_B]=1$" should read $\Pr[T_{-A}<\infty]=\lim_{B\to\infty}\Pr[T_{-A}<T_B]$. p6 Lemma 3.2 proof: "$\max_s(s^2-2ns)\le\mathbb E[Z_0]$" and "equal to $n^2$" should be $\min$ and $-n^2$. p3 the telescoped identity for $|Y_{T\wedge n}|$ is missing absolute values before the triangle inequality. $S_n=\sum_{k=0}^nX_k$ "with $S_0=0$" is inconsistent indexing (harmless).

## Facets

- statement
- derivation
- recognition
- applications
- stopping-time-definition
- last-time-is-not-a-stopping-time
- t-wedge-n
- stopped-martingale
- three-conditions
- bounded-convergence-step
- dominating-W
- truncate-then-monotone-convergence
- find-zero-drift-function
- drift-corrected-linear
- quadratic-for-expected-time
- exponential-martingale-cgf-root
- limit-in-A-for-one-sided-hitting
- super-sub-via-jensen
- optional-stopping-inequalities
- quadratic-potential-hitting-bound
- hamming-distance-potential
- first-step-analysis-alternative
- harmonic-function-dirichlet-problem

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-23 (core): Right picture (rare huge loss balances sure +1), 100/101 right; justification 'stops at a finite time' also holds in the unbounded game, so it doesn't separate them; said exponential loss (it is ~sqrt k with prob ~1/sqrt k)
- 2026-12-23 (core): After pushback: boundedness is what separates the games (his); told how to formalize (difference supported on T>k). Practice, not a check
