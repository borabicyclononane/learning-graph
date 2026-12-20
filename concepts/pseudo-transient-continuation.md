---
id: pseudo-transient-continuation
title: Pseudo-transient continuation (Psi-tc)
areas: [nonlinear-solvers]
prereqs: [inexact-newton-forcing, newton-local-convergence]
confusable: [line-search-globalization, continuation-homotopy, natural-monotonicity-damping]
shares_idea: [proximal-point-resolvent, ode-stability-regions-stiffness, continuation-homotopy]
sources: [sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell24, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell25, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell26, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell27, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell28, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell30, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell33, sources/nonlinear-solvers/kelley-notebooks/Images/Alg1dot2.png, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1s.ipynb#cell41, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1s.ipynb#cell43, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1s.ipynb#cell45, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell20, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell38, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell46, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell48, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell25, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell43, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell45, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell49, sources/nonlinear-solvers/kelley-notebooks/Errata.pdf, sources/nonlinear-solvers/SIAMFANLEquations/src/Tools/PTCTools.jl#PTCUpdate, sources/nonlinear-solvers/SIAMFANLEquations/src/Solvers/ptcsoli.jl]
---

## Statement

The move: **when the root you want is the one the dynamics would pick, follow the dynamics, but only as accurately as you need.** Treat $F(x)=0$ as the steady state of $Vx'=-F(x)$ and take one linearized implicit-Euler step per iteration, with a pseudo-time step $\delta_n$ that starts small (to stay on the trajectory through the transients) and grows as $\|F\|$ falls (so the method turns into Newton at the end). It finds *stable* steady states, where Newton-Armijo may find unstable ones or stall at a local minimum of $\|F\|$.

Kelley §1.7 (with the sign convention corrected, see the errata note):
- **Ψtc iteration**: $x_{n+1}=x_n-(\delta_n^{-1}V+F'(x_n))^{-1}F(x_n)$, i.e. find $s$ with $\|(\delta^{-1}V+F'(x))s+F(x)\|\le\eta\|F(x)\|$ (Algorithm 1.2). $V$ is a nonsingular scaling matrix, usually diagonal ($V=I$ in all of Kelley's examples).
- **SER update** (switched evolution relaxation): $\delta_n=\delta_{n-1}\|F(x_{n-1})\|/\|F(x_n)\|=\delta_0\|F(x_0)\|/\|F(x_n)\|$, optionally passed through $\phi(\xi)=\xi$ for $\xi\le\xi_t$, $\delta_{max}$ otherwise.
- **Assumptions**: the IVP has a steady state $x^*=\lim_{t\to\infty}x(t)$; $F'$ is uniformly Lipschitz near the trajectory; **linear stability**: there is $\beta>0$ with $\|(I+\delta V^{-1}F'(x^*))^{-1}\|\le(1+\beta\delta)^{-1}$ for all $\delta>0$.
- **Theorem 1.6.** Under these assumptions with SER and $\eta_n\le\bar\eta$, if $\delta_0$ and $\bar\eta$ are small enough then $x_n\to x^*$, $\delta_n\to\delta_{max}$, and for $n$ large
$$\boxed{\|e_{n+1}\|=O\Big((\eta_n+\delta_n^{-1})\|e_n\|+\|e_n\|^2\Big)}$$

Read it as: the $\delta_n^{-1}$ term is the price of still being a time stepper; SER sends it to zero as $\|F\|\to0$, so the end game is (inexact) Newton. The theorem picks the target $x^*$ in advance through the dynamics, unlike Newton-Armijo's "some root".

## Why it works

1. **It is one Newton step of implicit Euler** (taught directly). Implicit Euler on $Vx'=-F(x)$: $V(x_{n+1}-x_n)/\delta=-F(x_{n+1})$. Linearize $F(x_{n+1})\approx F(x_n)+F'(x_n)(x_{n+1}-x_n)$: $(\delta^{-1}V+F'(x_n))s=-F(x_n)$. For small fixed $\delta$ this is a Rosenbrock (linearly implicit Euler) method; Ψtc manages $\delta$ for speed to steady state, not time accuracy.
2. **Three phases** (KK98's structure, stated by Kelley). Initial: small $\delta_0$ keeps the iterates near the trajectory $x(t)$, so they cannot jump to another branch. Midrange: $\|F\|$ falls and SER grows $\delta$. Terminal: $\delta_n\to\infty$ and the iteration is Newton.
3. **Local contraction for every $\delta$** (taught directly). Near $x^*$, $F(x_n)=F'(x_n)e_n+O(\|e_n\|^2)$, so
$$e_{n+1}=e_n-(\delta^{-1}V+F')^{-1}F'e_n+O(\|e_n\|^2)=(\delta^{-1}V+F')^{-1}\delta^{-1}Ve_n+O(\|e_n\|^2)=(I+\delta V^{-1}F')^{-1}e_n+O(\|e_n\|^2).$$
The stability assumption bounds the matrix by $(1+\beta\delta)^{-1}<1$ for every $\delta$, so each step contracts whatever $\delta$ SER picks. For large $\delta$, $(I+\delta A)^{-1}=(\delta A)^{-1}(I+(\delta A)^{-1})^{-1}=O(\delta^{-1})$: that is the $\delta_n^{-1}\|e_n\|$ term. Inexact solves add $O(\eta_n\|e_n\|)$ as in [[inexact-newton-forcing]].
4. **A sufficient condition for linear stability** (taught directly). With $A=V^{-1}F'(x^*)$, if $A+A^T\succeq2\beta I$ then $u^T(I+\delta A)u\ge(1+\beta\delta)\|u\|^2$, so $\|(I+\delta A)u\|\ge(1+\beta\delta)\|u\|$ (Cauchy-Schwarz) and $\|(I+\delta A)^{-1}\|\le(1+\beta\delta)^{-1}$. This is the implicit-Euler contraction condition for a dissipative linearization ([[ode-stability-regions-stiffness]]). Linear stability implies stability of the steady state, not conversely.
5. **Why it needs the current Jacobian.** Early steps must follow the dynamics; an old Jacobian (chord) changes the linearized ODE step. Hence no Jacobian reuse, and Ψtc is "not a general-purpose nonlinear solver": more iterations, accurate Jacobian, but the right root.

**Worked example (Kelley's problem; first step computed here).** $f(x)=x^3-\lambda x$, $\lambda=\tfrac12$: steady states $0$ (unstable, $f'(0)=-\lambda<0$) and $\pm\sqrt{1/2}$ (stable). From $x_0=0.1$:
- Newton: $x_+=-2x^3/(\lambda-3x^2)=-0.002/0.47=-0.00426$, heading to the unstable root $0$.
- Ψtc with $\delta_0=0.1$: $f(0.1)=-0.049$, $f'(0.1)=-0.47$, $s=0.049/(10-0.47)=0.00514$, so $x_1=0.10514$, moving *away* from 0. Then $|f(x_1)|=0.05141>|f(x_0)|$: the residual went up, and SER cuts the step, $\delta_1=0.1\cdot0.049/0.05141=0.0953$. Kelley: Ψtc reaches $\sqrt{1/2}$ with many more iterations than Newton (Fig 1.6).

## Variants and scaling up

- **Choosing $\delta_0$** (§1.7.4, §1.10.3, §2.5.3): too small wastes iterations; too large makes Ψtc Newton-like and can reach the unstable or a wrong stable state, with the residual rising on the way. Too small is safer than too large. If the answer is not the steady state you want, reduce $\delta_0$.
- **$\delta_0$ is tied to the mesh** (§2.7.4): the first Rosenbrock steps must stay on the trajectory, and for a diffusion operator the safe step shrinks with $\delta_x$ (project "How does $\delta_0$ depend on $\delta_x$?").
- **Krylov Ψtc** (§3.5): small forcing term early (a large one can jump to another stable branch); right preconditioning only, because left or nonlinear preconditioning changes the ODE and its stability, e.g. $x=Py$ gives $P\,dy/dt=-V^{-1}F(Py)$ (Errata eq. 3.7); a $\delta$-aware preconditioner $(D_2+\delta^{-1}I)^{-1}$ ([[newton-krylov-jfnk]]).
- **Gradient systems** (taught directly; Kelley cites KLQ+08 for Ψtc in optimization). For $F=\nabla f$, $V=I$, the Ψtc step is one Newton step on the proximal subproblem $\min_yf(y)+\|y-x\|^2/(2\delta)$ from $y=x$ (gradient $\nabla f(x)$, Hessian $\nabla^2f+\delta^{-1}I$). $\delta\to0$ is a gradient step of length $\delta$, $\delta\to\infty$ is Newton: Ψtc interpolates GD to Newton along the proximal-point path ([[proximal-point-resolvent]]).
- **Invariance**: Ψtc respects affine similarity $x=By$, $G(y)=B^{-1}F(By)$ (with $V$ transformed accordingly), the natural class for steady states (taught directly; see [[affine-invariant-newton]]).
- **Contrast with continuation**: Ψtc marches pseudo-time to one steady state; [[continuation-homotopy]] tracks a family of solutions in a real parameter. Contrast with damping ([[line-search-globalization]], [[natural-monotonicity-damping]]): those insist on monotone decrease of a merit function, Ψtc allows $\|F\|$ to rise and responds by shrinking $\delta$.
- Deuflhard's adaptive Ψtc (error-controlled pseudo-time steps) is vocabulary here (taught directly).

## Recognition

- A steady state of a time-dependent PDE (flow, combustion, buckling, radiation transport) and Newton finds the wrong, unstable, or nonphysical solution.
- Newton-Armijo stalls at a local minimum of $\|F\|$ where $F'$ is singular.
- "Find $\lim_{t\to\infty}x(t)$ without time-accurate integration".
- A shifted Jacobian $\delta^{-1}V+F'$ in a solver: it is Ψtc (or Levenberg-Marquardt / proximal Newton in optimization language).

## Applications

- **Stable steady states, scaling matrix $V$, linear stability** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell24).
- **Pitchfork $x^3-\lambda x$: Newton converges to the unstable root, explicit Euler to a stable one** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell25).
- **Ψtc iteration, Rosenbrock view, SER, applications (aerodynamics, hydrology, MHD, radiation transport, reacting flow, circuits), residual allowed to increase** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell26, sources/nonlinear-solvers/kelley-notebooks/Images/Alg1dot2.png); code: SER is `dt *= (residm/resnorm)` and the Jacobian is $F'+(1/dt)I$ refactored every step (sources/nonlinear-solvers/SIAMFANLEquations/src/Tools/PTCTools.jl#PTCUpdate).
- **Assumptions and Theorem 1.6** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell27).
- **Ψtc vs Newton on the pitchfork (Fig 1.6), not a general-purpose solver; $\delta_0$ sweep (Fig 1.7)** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell28, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell30).
- **Large $\delta_0$ runs: slow, or converge to the wrong steady state with a rising residual; bifurcation diagram of the pitchfork** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1s.ipynb#cell41, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1s.ipynb#cell43, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1s.ipynb#cell45).
- **No theory picks the solution you want; too large $\delta_0$ can give an unstable solution** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell33, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell20).
- **Buckling beam $u_{xx}+\lambda\sin u=0$, $\lambda=20>\pi^2$** (pitchfork at $\lambda_c=\pi^2$): Ψtc with $\delta_0=0.01$, $\delta_x=1/64$ reaches the positive stable state in 24 steps with a nonmonotone residual, Newton reaches the unstable $u\equiv0$ in 2 (Fig 2.7) (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell38, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell46).
- **$\delta_0$ vs $\delta_x$** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell48) [project, no official solution].
- **Krylov Ψtc: forcing, right preconditioning, $\delta$-aware preconditioner (Fig 3.4), left preconditioning drifts to the negative stable state (Fig 3.5)** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell25, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell43, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell45); benchmark: Krylov Ψtc costs twice the direct solve on the 1-D beam (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell49).
- **Time-stepping view of PDE solvers** (taught directly): backward Euler with growing $\Delta t$ on $\dot u=-F(u)$ is exactly Ψtc, and a BDF step solved by Newton-GMRES is the time-accurate use of the same machinery.

Note (errata): §1.7 (cells 24, 26) prints the ODE as $dx/dt=-VF(x)$ and the implicit Euler step as $x_{n+1}=x_n+\delta_nVF(x_{n+1})$. Consistency with the Ψtc formula and the stability assumption needs $Vx'=-F(x)$ (i.e. $x'=-V^{-1}F(x)$) and $x_{n+1}=x_n-\delta_nV^{-1}F(x_{n+1})$; Errata.pdf makes the matching correction to eq. 3.7 ($P\,dy/dt=-V^{-1}F(Py)$). §1.7.3 says "the nonsingularity assumption on $F(x^*)$"; it means the stability assumption on $F'(x^*)$. Cell 48 calls the Rosenbrock step "explicit"; it is linearly implicit (the point is that it is only one Newton step, hence a stability limit on $\delta_0$). Cell 30 links "Section 1.10" to a nonexistent notebook `SIAMFANLCh1a.ipynb` (it is `SIAMFANLCh1s.ipynb`). The `ptcsoli` docstring says the default $\delta_0$ is $10^{-3}$; the signature sets `delta0 = 1.e-6`.

## Facets

- statement
- derivation
- recognition
- applications
- pseudo-time-embedding
- scaling-matrix-V
- one-newton-step-of-implicit-euler
- rosenbrock-linearly-implicit
- ser-update
- delta-max
- three-phases
- linear-stability-assumption
- symmetric-part-sufficient-condition
- local-contraction-every-delta
- delta-inverse-term-in-rate
- stable-vs-unstable-steady-state
- residual-may-increase
- delta0-too-large
- delta0-vs-mesh
- accurate-jacobian-required
- small-forcing-early
- right-preconditioning-only
- delta-aware-preconditioner
- gradient-flow-prox-view
- gd-to-newton-interpolation

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
