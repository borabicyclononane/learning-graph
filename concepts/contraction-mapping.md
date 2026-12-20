---
id: contraction-mapping
title: Banach contraction mapping principle and (damped) Picard iteration
areas: [math-foundations]
prereqs: []
confusable: []
shares_idea: [stationary-iterations-splitting, descent-lemma-rate-hierarchy, gd-quadratic-stability, synchronous-coupling-ula, spectral-contraction, proximal-point-resolvent, anderson-acceleration]
sources: [sources/C6.4/farrell-notes.pdf#p36, sources/C6.4/farrell-notes.pdf#p37, sources/C6.4/farrell-notes.pdf#p76, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell5, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell6, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell7, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell8, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell7, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell14]
---

## Statement

The move: to get existence, uniqueness **and** an algorithm for $u=Tu$ in one stroke, find a complete space (or closed subset) and a norm in which $T$ **contracts**. Then the Picard iterates $u_{k+1}=Tu_k$ converge geometrically to the unique fixed point. If $T$ does not contract, change the problem until it does: damp it, precondition it, or pick a different norm.

- **Farrell Thm 4.2.4 (contraction mapping theorem).** Given a nonempty Banach space $V$ and $T:V\to V$ with $\|Tv_1-Tv_2\|\le M\|v_1-v_2\|$ for all $v_1,v_2$ and a fixed $0\le M<1$ (4.2.14), there is a unique $u\in V$ with $u=Tu$ (4.2.15). $T$ need not be linear (footnote 3).
- **Kelley Thm 4.1.** If $\mathbf G$ is a contraction on $D\subset\mathbb R^N$ with constant $\sigma\in(0,1)$, there is a unique $\mathbf x^*\in D$ with $\mathbf x^*=\mathbf G(\mathbf x^*)$, and Picard iteration from any $\mathbf x_0\in D$ converges q-linearly: $\|\mathbf e_{n+1}\|\le\sigma\|\mathbf e_n\|$. (Implicit hypothesis: $\mathbf G(D)\subset D$ and $D$ closed.)

$$\boxed{\|Tu-Tv\|\le M\|u-v\|,\ M<1\ \Longrightarrow\ \exists!\,u^*=Tu^*,\qquad \|u^*-u_k\|\le\frac{M^k}{1-M}\|u_1-u_0\|}$$

Read it as: each step shrinks every distance by $M$, so the iterates form a geometric (hence Cauchy) sequence; completeness supplies the limit, and contraction leaves no room for a second fixed point. The a priori bound tells you how many steps you need before you take any.

## Why it works

Proof of Thm 4.2.4 (the notes state it without proof; taught directly):

1. **Steps shrink geometrically.** $\|u_{k+1}-u_k\|=\|Tu_k-Tu_{k-1}\|\le M\|u_k-u_{k-1}\|\le\dots\le M^k\|u_1-u_0\|$.
2. **Cauchy.** For $m>k$, by the triangle inequality and a geometric series, $\|u_m-u_k\|\le\sum_{j=k}^{m-1}M^j\|u_1-u_0\|\le\frac{M^k}{1-M}\|u_1-u_0\|\to0$.
3. **Limit exists.** $V$ is complete, so $u_k\to u^*$. (On a subset $D$: $D$ closed and $T(D)\subset D$ keep the limit in $D$.)
4. **It is a fixed point.** A contraction is Lipschitz, hence continuous: $Tu^*=\lim Tu_k=\lim u_{k+1}=u^*$.
5. **Unique.** If $u=Tu$, $w=Tw$, then $\|u-w\|=\|Tu-Tw\|\le M\|u-w\|$ with $M<1$, so $u=w$.
6. **Error bounds.** Let $m\to\infty$ in step 2: a priori bound $\|u^*-u_k\|\le\frac{M^k}{1-M}\|u_1-u_0\|$. A posteriori: $\|u^*-u_k\|\le\frac{M}{1-M}\|u_k-u_{k-1}\|$ (apply the a priori bound restarted at $u_{k-1}$).

**Local version (Kelley Cor 4.3).** If $\mathbf G$ is $C^1$ near a fixed point and $\|\mathbf G'(\mathbf x^*)\|<1$, then $\mathbf G$ is a contraction on a small ball $\{\|\mathbf x-\mathbf x^*\|<\delta\}$ with constant $\|\mathbf G'(\mathbf x^*)\|+O(\delta)$. Reason (taught directly): $\mathbf G(\mathbf x)-\mathbf G(\mathbf y)=\int_0^1\mathbf G'(\mathbf y+t(\mathbf x-\mathbf y))(\mathbf x-\mathbf y)\,dt$ and $\mathbf G'$ is continuous.

**Linear case (Kelley Lemma 4.2, Banach lemma).** $\mathbf x_{n+1}=\mathbf M\mathbf x_n+\mathbf b$ converges for every $\mathbf x_0$ to $(\mathbf I-\mathbf M)^{-1}\mathbf b$ if $\|\mathbf M\|<1$ in some operator norm, and "some norm $<1$" is equivalent to $\rho(\mathbf M)<1$. Kelley's warning: the norm in which $\mathbf G$ contracts need not be the one you measure in; in another norm you still see convergence, but only r-linear, $\|\mathbf e_n\|=O(\sigma^n)$, not q-linear.

## Variants and scaling up

- **Damped Picard** (Kelley §4.1.1): $\mathbf G_\beta(\mathbf x)=(1-\beta)\mathbf x+\beta\mathbf G(\mathbf x)$. In the linear case each eigenvalue moves $\lambda\mapsto1-\beta+\beta\lambda$. If $\sigma(\mathbf M)\subset[-K,\mu]$ with $0<\mu<1<K$, any $0<\beta<2/(K+1)$ gives $\sigma(\mathbf M_\beta)\subset[1-\beta(1+K),\,1-\beta(1-\mu)]\subset(-1,1)$. At $\beta=1/(K+1)$ the rate is only $\le\frac{K+\mu}{K+1}$, slow when $K$ is large. Eigenvalues $\pm2$ cannot be fixed by any $\beta$. Nonlinear analogue: Cor 4.4 with $\|(1-\beta)\mathbf I+\beta\mathbf G'(\mathbf x^*)\|<1$. Damped Picard on a firmly nonexpansive map (a resolvent) is the Krasnoselskii-Mann iteration ([[proximal-point-resolvent]]).
- **Equation to fixed point by an approximate inverse** (Kelley §4.1.2, Cor 4.5): $\mathbf G(\mathbf x)=\mathbf x-\mathbf P\mathbf F(\mathbf x)$ contracts near $\mathbf x^*$ when $\|\mathbf I-\mathbf P\mathbf F'(\mathbf x^*)\|<1$. $\mathbf P=\mathbf F'(\mathbf x_0)^{-1}$ is the chord method; letting $\mathbf P$ depend on $\mathbf x$ gives Newton.
- **Preconditioning a fixed-point map** (Kelley §4.1.3): with $\mathbf P\approx(\mathbf G'(\mathbf x^*)-\mathbf I)^{-1}$, use $\mathbf G_{\mathbf P}(\mathbf x)=\mathbf x-\mathbf P(\mathbf G(\mathbf x)-\mathbf x)$.
- **Lax-Milgram is this move in a Hilbert space** (Farrell (4.2.18)): $Tv=v-\rho(RAv-RF)$ is preconditioned Richardson with the Riesz map $R$ as preconditioner. It contracts for $\rho\in(0,2\alpha/C^2)$, with factor $\sqrt{1-2\rho\alpha+\rho^2C^2}$, best $\sqrt{1-\alpha^2/C^2}$ at $\rho=\alpha/C^2$ (the optimum is derived, not in the notes). See [[weak-formulation-lax-milgram]], [[riesz-map-dual-space]].
- **Rate vs geometry.** GD on an $L$-smooth, $\mu$-strongly convex $f$ is the map $x\mapsto x-h\nabla f(x)$; on a quadratic its factor is $\max_i|1-h\lambda_i|$ ([[gd-quadratic-stability]], [[descent-lemma-rate-hierarchy]]). The per-step $W_2$ contraction of a coupled Langevin pair is the same move in a space of measures ([[synchronous-coupling-ula]]), and $L^2(\pi)$ contraction of mean-zero ratio functions in [[spectral-contraction]] is "find the norm in which the map contracts".
- **Accelerating Picard**: Anderson acceleration mixes past Picard residuals ([[anderson-acceleration]]); Kelley ch. 4 develops it on top of the contraction setting.
- Not to be confused with Newton-Kantorovich: Kantorovich proves existence from data at $x_0$ via Newton's quadratic model, not via a contraction ([[newton-kantorovich]]).

## Recognition

- "Show a solution exists and is unique" for an equation you can rearrange as $u=Tu$ with a Lipschitz $T$ (integral equations, implicit time steps with small $\Delta t$, linearised operators plus a small perturbation).
- An iteration $x\leftarrow G(x)$ whose convergence you must prove: look for the norm in which $G'$ has norm $<1$; for linear maps, compute $\rho$.
- A fixed-point iteration diverges with eigenvalues of $G'$ on the negative real axis: damp it.
- Turning $F(x)=0$ into a fixed-point problem: $G=x-PF$ with $P\approx F'^{-1}$.

## Applications

- **Lax-Milgram (nonsymmetric)**: existence and uniqueness for coercive continuous $a$ via $Tv=v-\rho(RAv-RF)$, $\|Tv_1-Tv_2\|^2\le(1-2\rho\alpha+\rho^2C^2)\|v_1-v_2\|^2$ (sources/C6.4/farrell-notes.pdf#p36, sources/C6.4/farrell-notes.pdf#p37).
- **Richardson iteration** $x_{m+1}=x_m-\alpha(Ax_m-b)$ (9.5.2): a linear Picard iteration that "converges quite slowly (if at all)" (sources/C6.4/farrell-notes.pdf#p76; [[stationary-iterations-splitting]]).
- **Contraction theorem, Banach lemma, local contraction from $\mathbf G'(\mathbf x^*)$, r- vs q-linear** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell5).
- **Damping as spectrum shifting** and Cor 4.4 (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell6).
- **Approximate inverse / chord / Newton as fixed-point maps** (Cor 4.5) (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell7); preconditioning a fixed-point map (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell8).
- **Source iteration in radiative transfer** is Picard iteration on a linear integral equation, each application one transport sweep (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell7).
- **H-equation**: a Perron-eigenvalue argument bounds the spectral radius of $\mathcal G'(H)$ on the lower branch by $1-\sqrt{1-c}<1$ for $0<c<1$, which justifies Picard there; at $c=1$ it is a simple fold (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell14).
- **Worked example** (taught directly): $T(x)=\cos x$ on $[0,1]$ maps $[0,1]$ into $[\cos1,1]\subset[0,1]$ and $|T'|\le\sin1\approx0.841$. From $x_0=1$, $x_1=\cos1\approx0.540$, so $|x^*-x_k|\le\frac{0.841^k}{0.159}\cdot0.460$; $k=40$ gives $\approx3\times10^{-3}$. The fixed point is $x^*\approx0.739$.

## Facets

- statement
- derivation
- recognition
- applications
- cauchy-via-geometric-series
- uniqueness
- a-priori-and-a-posteriori-bounds
- nonlinear-T-allowed
- uniqueness-only-in-D
- local-contraction-from-jacobian
- spectral-radius-vs-norm
- r-linear-vs-q-linear
- damped-picard
- damping-shifts-spectrum
- damping-limits
- equation-to-fixed-point-via-approximate-inverse
- fixed-point-preconditioning
- lax-milgram-as-preconditioned-richardson

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
