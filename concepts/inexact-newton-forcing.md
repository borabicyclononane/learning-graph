---
id: inexact-newton-forcing
title: Inexact Newton: the forcing term
areas: [nonlinear-solvers]
prereqs: [newton-local-convergence, conditioning-condition-number]
confusable: [approximate-jacobian-newton]
shares_idea: [approximate-jacobian-newton, newton-krylov-jfnk, gmres, adjoint-hessian-action]
sources: [sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell15, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell16, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell22, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1s.ipynb#cell49, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell5, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell23, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell25, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell35, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell37, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell18, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell32, sources/nonlinear-solvers/SIAMFANLEquations/src/Tools/NewtonKrylov_Tools.jl#forcing, sources/nonlinear-solvers/SIAMFANLEquations/src/Solvers/nsoli.jl, sources/C6.4/farrell-notes.pdf#p102, sources/inverse-problems/assignment2.pdf#p2]
---

## Statement

The move: **do not solve the Newton equation exactly.** Stop the linear solve as soon as the linear residual is a fixed fraction $\eta_n$ of the nonlinear residual, and choose the sequence $\eta_n$ (the *forcing term*) to buy exactly the nonlinear rate you need: a fixed $\eta$ costs you quadratic convergence but keeps q-linear convergence; $\eta_n\to0$ restores superlinear convergence; $\eta_n=O(\|F(x_n)\|^p)$ gives q-order $1+p$. Choose $\eta_n$ adaptively (Eisenstat-Walker) so the inner solver never does more work than the outer iteration can use.

Kelley's notation (vectors bold in the source): $F:\Omega\subset R^N\to R^N$, $e=x-x^*$, Euclidean norm, standard assumptions = a root $x^*$ exists, $F'$ Lipschitz near $x^*$ (constant $\gamma$), $F'(x^*)$ nonsingular.

- **Inexact Newton condition** (§1.4): the step $s_n$ satisfies $\|F'(x_n)s_n+F(x_n)\|\le\eta_n\|F(x_n)\|$, and $x_{n+1}=x_n+s_n$.
- **Theorem 1.4.** Under the standard assumptions there are $\delta,\bar\eta$ such that if $\|e_0\|\le\delta$ and $\{\eta_n\}\subset[0,\bar\eta]$, the inexact Newton iteration converges q-linearly to $x^*$. Moreover if $\eta_n\to0$ it is q-superlinear, and if $\eta_n\le K_\eta\|F(x_n)\|^p$ for some $K_\eta>0$ it is q-superlinear with q-order $1+p$.
- **Engine** (taught directly; the error recursion behind Thm 1.4, which Kelley states without proof):
$$\boxed{\|e_{n+1}\|\le K\|e_n\|^2+4\,\kappa(F'(x^*))\,\eta_n\,\|e_n\|}$$
- **Eisenstat-Walker forcing** (§3.4.3, Kelley's condensed form, the default in `nsoli` when `fixedeta=false`):
$$\eta_n^{Res}=\gamma\frac{\|F(x_n)\|^2}{\|F(x_{n-1})\|^2},\qquad \eta_n^{Safe}=\begin{cases}\eta_{max},&n=0\\ \min(\eta_{max},\eta_n^{Res}),&\gamma\eta_{n-1}^2\le0.1\\ \min(\eta_{max},\max(\eta_n^{Res},\gamma\eta_{n-1}^2)),&\gamma\eta_{n-1}^2>0.1\end{cases}$$
$$\eta_n=\min\big(\eta_{max},\max(\eta_n^{Safe},\,0.5\,\tau_t/\|F(x_n)\|)\big),\qquad \tau_t=\tau_a+\tau_r\|F(x_0)\|,\quad\gamma=0.9 .$$

Read it as: the second term of the boxed recursion is the price of the inexact solve. It is linear in $\|e_n\|$ with slope proportional to $\eta_n$, so $\eta_n$ *is* the asymptotic contraction factor (up to the conditioning of $F'(x^*)$). Driving $\eta_n$ to zero at the rate $\|F(x_n)\|\sim\|e_n\|$ makes it quadratic again.

## Why it works

1. **Split the step.** Let $r_n=F'(x_n)s_n+F(x_n)$, so $\|r_n\|\le\eta_n\|F(x_n)\|$ and $s_n=-F'(x_n)^{-1}F(x_n)+F'(x_n)^{-1}r_n$. Then
$$e_{n+1}=e_n+s_n=\underbrace{\big[e_n-F'(x_n)^{-1}F(x_n)\big]}_{\text{exact Newton error}}+\underbrace{F'(x_n)^{-1}r_n}_{\text{inexactness}} .$$
2. **Exact Newton part is quadratic.** $F(x_n)=F(x_n)-F(x^*)=\int_0^1F'(x^*+te_n)e_n\,dt$, so $e_n-F'(x_n)^{-1}F(x_n)=F'(x_n)^{-1}\int_0^1\big(F'(x_n)-F'(x^*+te_n)\big)e_n\,dt$, whose norm is at most $\|F'(x_n)^{-1}\|\,\gamma\|e_n\|^2/2$. Near $x^*$, $\|F'(x_n)^{-1}\|\le2\|F'(x^*)^{-1}\|$ (Banach lemma), so this is $\le K\|e_n\|^2$ with $K=\gamma\|F'(x^*)^{-1}\|$.
3. **Inexact part is linear in $\|e_n\|$.** $\|F'(x_n)^{-1}r_n\|\le\|F'(x_n)^{-1}\|\eta_n\|F(x_n)\|$, and near $x^*$, $\|F(x_n)\|\le2\|F'(x^*)\|\|e_n\|$. Together: $\le2\|F'(x^*)^{-1}\|\cdot2\|F'(x^*)\|\,\eta_n\|e_n\|=4\kappa(F'(x^*))\eta_n\|e_n\|$. This is the boxed recursion.
4. **Read off the three regimes.**
   - Fixed $\eta_n\le\bar\eta$ with $4\kappa\bar\eta<1$, and $\|e_0\|$ small enough that $K\|e_0\|+4\kappa\bar\eta<1$: q-linear.
   - $\eta_n\to0$: $\|e_{n+1}\|/\|e_n\|\le K\|e_n\|+4\kappa\eta_n\to0$, q-superlinear.
   - $\eta_n\le K_\eta\|F(x_n)\|^p\le K_\eta(2\|F'(x^*)\|)^p\|e_n\|^p$: then $\|e_{n+1}\|=O(\|e_n\|^2+\|e_n\|^{1+p})=O(\|e_n\|^{1+p})$ for $0<p\le1$.
5. **Why "any $\bar\eta<1$" is the real theorem.** Step 3 pays $\kappa(F'(x^*))$ because it converts a residual bound into an error bound. If you measure error in the weighted norm $\|F'(x^*)\,\cdot\,\|$, which is equivalent to the residual near $x^*$, the factor $\kappa$ disappears and any $\bar\eta<1$ gives q-linear convergence in that norm (Dembo-Eisenstat-Steihaug 1982; taught directly). Kelley's remark in §1.6.1 that theory only asks for $\eta$ safely bounded away from one is this statement.
6. **Residual and error tell the same story** (§1.5, from Kel95): near $x^*$,
$$\frac{\|e\|}{4\|e_0\|\kappa(F'(x^*))}\le\frac{\|F(x)\|}{\|F(x_0)\|}\le\frac{4\kappa(F'(x^*))\|e\|}{\|e_0\|},$$
so terminating on $\|F(x)\|\le\tau_r\|F(x_0)\|+\tau_a$ is meaningful when $F'(x^*)$ is well conditioned. The same two estimates ($\|F'^{-1}\|\le2\|F'(x^*)^{-1}\|$, $\|F\|\le2\|F'(x^*)\|\|e\|$, and the reverse) prove it.
7. **Why Eisenstat-Walker looks like that** (taught directly). $\eta_n^{Res}=\gamma(\|F_n\|/\|F_{n-1}\|)^2$ makes $\eta_n$ track the square of the observed nonlinear contraction: when the outer iteration is converging fast, the inner one is asked for more; near the root $\|F_n\|/\|F_{n-1}\|\to0$ so $\eta_n\to0$ (superlinear). The safeguard stops $\eta_n$ from collapsing in one step when the previous $\eta_{n-1}$ was large (volatile decreases waste linear iterations far from the root). The floor $0.5\tau_t/\|F(x_n)\|$ stops oversolving on the last step: no point solving the linear system to $10^{-12}$ when the nonlinear iteration will stop at $\tau_t$.

**Worked example (computed here).** Take the linear scalar equation $f(x)=x$ and an inner solver that returns exactly $s=-(1-\eta)f(x)/f'(x)$. Then $f's+f=\eta f$, so the inexact Newton condition holds with equality, and $x_{n+1}=\eta x_n$: q-linear with factor exactly $\eta$. With $\eta_n=|f(x_n)|=|x_n|$ instead, $x_{n+1}=|x_n|x_n$, so $|x_{n+1}|=x_n^2$: quadratic (q-order $1+p$ with $p=1$). And the Eisenstat-Walker safeguard in numbers: if $\|F_n\|/\|F_{n-1}\|=0.1$ and $\eta_{n-1}=0.9$, then $\eta_n^{Res}=0.9\cdot0.01=0.009$ but $\gamma\eta_{n-1}^2=0.729>0.1$, so $\eta_n^{Safe}=\max(0.009,0.729)=0.729$ (then capped by $\eta_{max}$): the forcing term is not allowed to drop by a factor of 100 in one step.

## Variants and scaling up

- **Direct solvers have an implicit $\eta$** (§1.6.1): exact LU gives $\eta=0$; an approximate Jacobian with LU gives $\eta$ proportional to the Jacobian error. That case is analysed by the perturbed-Newton recursion of [[approximate-jacobian-newton]].
- **Chord and secant as inexact Newton** (§1.4): chord steps satisfy the condition with $\eta_n=O(\|e_0\|)$ (q-linear); secant with $\eta_n=O(\|e_{n-1}\|)$ (q-superlinear).
- **Iterative solvers: inner/outer iteration** (§3.1): the inexact Newton condition becomes the inner stopping rule. GMRES started at $s=0$ minimises exactly $\|F'(x)s+F(x)\|$ over the Krylov space, so its free residual estimate is the quantity the test needs ([[gmres]], [[newton-krylov-jfnk]]).
- **Globalization** needs $\bar\eta<1-\alpha$ ($\alpha=10^{-4}$ in the Armijo rule), otherwise the inexact direction need not give sufficient decrease (Thm 1.5; [[line-search-globalization]]).
- **Pseudo-transient continuation** wants a *small* forcing term early, to follow the dynamics; Eisenstat-Walker's large early $\eta$ is a Newton-specific luxury (§3.4.3, §3.5).
- **Optimization twin: Newton-CG / truncated Newton.** Stop CG on the Hessian system when $\|H_kp_k+g_k\|\le\eta_k\|g_k\|$; same three regimes. In PDE-constrained optimization each Hessian-vector product costs an incremental forward and adjoint solve, so the forcing term directly sets the number of PDE solves ([[adjoint-hessian-action]]).
- **q-order estimation** from a residual history: $p\approx\log\|F(x_{n+1})\|/\log\|F(x_n)\|$ (§1.11 project). For $\arctan x=0$ Newton shows order 3, because $f''(0)=0$ kills the quadratic error term.
- Only Eisenstat-Walker's "choice 2" (exponent 2) is in Kelley; their "choice 1" (based on how well the linear model predicted $\|F_{n+1}\|$) is vocabulary.

## Recognition

- An iterative linear solver inside Newton: "how accurately should I solve for the step?" The answer is a forcing term, never a fixed absolute tolerance.
- A rate question: "which $\eta_n$ gives superlinear / quadratic?" Use the boxed recursion.
- Too many linear iterations early in a solve with few nonlinear iterations saved: oversolving. Too many nonlinear iterations late: $\eta$ stuck at a constant.
- A method that "approximately solves the Newton system" in disguise (chord, secant, Newton-CG, a few multigrid cycles per step): compute its effective $\eta_n$.

## Applications

- **Theorem 1.4 and the three regimes**, chord / secant as inexact Newton (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell15).
- **Residual vs error, $4\kappa$ estimate and termination rule** $\|F\|\le\tau_r\|F(x_0)\|+\tau_a$; small-step termination (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell16).
- **Direct solver: implicit $\eta$; iterative solver: inner stopping rule; $\eta$ bounded away from 1** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell22, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell5).
- **Eisenstat-Walker formula with safeguard and final-step floor**, $\gamma=0.9$ (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell23); the same logic in code, `etaRes = gamma*etag^2` compared with 0.1, `etaflim = 0.5*tol/resnorm` (sources/nonlinear-solvers/SIAMFANLEquations/src/Tools/NewtonKrylov_Tools.jl#forcing); package default fixed $\eta=0.1$, "the author's personal favorite" (sources/nonlinear-solvers/SIAMFANLEquations/src/Solvers/nsoli.jl).
- **Experiment: forcing choice barely matters on the well-conditioned H-equation** (Fig 3.1); on convection-diffusion EW with $\eta_{max}=0.1$ saves nonlinear iterations but not Jacobian-vector products (it spends more linear iterations late), and unpreconditioned $\eta=0.5$ struggles early in the line search (Fig 3.2) (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell35, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell37, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell18, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell32).
- **Ψtc needs small forcing early** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell25; [[pseudo-transient-continuation]]).
- **Project: try $\eta=10^{-6}$ vs $\eta=0.9$** in the solver; estimate the q-order from residual histories, incl. atan's order 3 (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell15, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1s.ipynb#cell49) [project, no official solution].
- **Inexact Newton for FEM-discretised PDEs**: the Newton step can only be solved approximately, and adapting the inner tolerance (Eisenstat-Walker 1996) retains superlinear or quadratic convergence (sources/C6.4/farrell-notes.pdf#p102).
- **Inexact Newton-CG for optimization** [assignment]: stop CG when $\|H_kp_k+g_k\|\le\eta_k\|g_k\|$ with $\eta_k=0.5$, $\min(0.5,\sqrt{\|g_k\|})$, $\min(0.5,\|g_k\|)$, and verify the linear / superlinear / quadratic rates on a 4-D quadratic-plus-quartic test problem; no official solution (sources/inverse-problems/assignment2.pdf#p2).

Note (errata): Kelley attributes the forcing formula to "EW94" (Globally convergent inexact Newton methods, SIOPT 1994); the formula is from Eisenstat-Walker, "Choosing the forcing terms in an inexact Newton method", SISC 17 (1996), which is what Farrell cites (farrell-notes p102). The assignment cites the 1994 paper too. §3.4.3's heading cell has the typo "cho0se".

## Facets

- statement
- derivation
- recognition
- applications
- inexact-newton-condition
- step-error-split
- four-kappa-from-residual-to-error
- weighted-norm-any-eta-below-one
- rate-regimes-linear-superlinear-order-1-plus-p
- q-order-definitions
- q-order-estimation-from-history
- residual-error-equivalence-termination
- chord-secant-as-inexact
- direct-solver-implicit-eta
- inner-outer-iteration
- eisenstat-walker-choice-2
- oversolving
- safeguard
- final-step-floor
- newton-cg-optimization-twin

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
