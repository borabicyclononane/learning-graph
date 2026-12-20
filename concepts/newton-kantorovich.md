---
id: newton-kantorovich
title: Newton in function space and the Newton-Kantorovich theorem
areas: [C6.4, nonlinear-solvers]
prereqs: [newton-local-convergence, weak-formulation-lax-milgram]
confusable: [newton-local-convergence, affine-invariant-newton]
shares_idea: [newton-local-convergence, affine-invariant-newton, self-concordance, continuation-homotopy, ntk-linearization]
sources: [sources/C6.4/farrell-notes.pdf#p45, sources/C6.4/farrell-notes.pdf#p46, sources/C6.4/farrell-notes.pdf#p93, sources/C6.4/farrell-notes.pdf#p94, sources/C6.4/farrell-notes.pdf#p95, sources/C6.4/farrell-notes.pdf#p96, sources/C6.4/farrell-notes.pdf#p97, sources/C6.4/farrell-notes.pdf#p98, sources/C6.4/farrell-notes.pdf#p99, sources/C6.4/farrell-notes.pdf#p100, sources/C6.4/farrell-notes.pdf#p101, sources/C6.4/farrell-notes.pdf#p102, sources/C6.4/farrell-notes.pdf#p103, sources/C6.4/farrell-notes.pdf#p104]
---

## Statement

The move: **for a nonlinear variational problem, do Newton in function space and discretise last.** Write the problem as $G(u;v)=0\ \forall v\in V$ ($G$ nonlinear in $u$, linear in $v$), equivalently $H(u)=0$ in $V^*$ with $\langle H(u),v\rangle=G(u;v)$ (12.1.2-3). Linearise by the Frechet derivative, solve the linear variational problem
$$\boxed{G_u(u_k;v,\delta u)=-G(u_k;v)\ \ \forall v\in V,\qquad u_{k+1}=u_k+\delta u}$$
(notation of (12.6.3): $G_u(u;v,w)$ has test slot $v$ and direction slot $w$), and only then discretise this *linear* problem by the usual FEM. Discretising first ($H_h(x)=0$, (12.2.1-3)) leaves open which continuous solution a discrete one approximates, and can produce spurious solutions that even appear to converge (Deuflhard, cited p95). Newton-Kantorovich is Newton on $H:\Omega\subset X\to Y$ between Banach spaces.

**Theorem 12.5.1 (Newton-Kantorovich, p99-100; simplified variant, Thm 5 of Ciarlet-Mardare 2012).** $X,Y$ Banach, $H\in C^1(\Omega,Y)$, $x_0\in\Omega$ with $H'(x_0)$ invertible. Suppose for some $r>0$:
1. $\bar B(x_0,r)\subset\Omega$;
2. $\|H'(x_0)^{-1}H(x_0)\|_X\le r/2$;
3. $\|H'(x_0)^{-1}(H'(\tilde x)-H'(x))\|_{L(X;X)}\le\frac1r\|\tilde x-x\|_X$ for all $\tilde x,x\in B(x_0,r)$ (12.5.1).

Then (1) $H'(x)$ is invertible on $B(x_0,r)$; (2) the Newton iterates $x_{n+1}=x_n-H'(x_n)^{-1}H(x_n)$ (12.5.2) stay in $B(x_0,r)$ and converge to a root $x^*\in\bar B(x_0,r)$; (3) $\|x^*-x_n\|\le r/2^n$ (12.5.3); (4) $x^*$ is the only root in the ball. It does **not assume a root exists**: existence, local uniqueness and convergence are all proved from data at $x_0$. It only claims linear convergence in (3) (Rem 12.5.3; the finer variants give superlinear). All hypotheses are affine-covariant: replacing $H$ by $AH$, $A$ invertible, changes nothing (Rem 12.5.4, Rem 12.4.1).

Read it as: "if the first Newton step is small ($\eta\le r/2$) compared with how fast the normalised derivative can change ($1/r$), then there is a root within one step-length-ish of $x_0$, and Newton finds it." Local theory ([[newton-local-convergence]]) assumes a nondegenerate root and gives a quadratic rate; this is the semilocal counterpart: data at $x_0$ in, root out.

## Why it works

The notes state Thm 12.5.1 without proof (Rem 12.5.2: "outside the scope"). The proof below is **(taught directly)**, via the standard majorant argument, in the affine-covariant form (Deuflhard-Heindl style) which contains Farrell's theorem as the borderline case.

**Quantities.** $\eta=\|H'(x_0)^{-1}H(x_0)\|$ (size of the first Newton step), $\omega$ with $\|H'(x_0)^{-1}(H'(\tilde x)-H'(x))\|\le\omega\|\tilde x-x\|$ (affine-covariant Lipschitz constant), $h_0=\omega\eta$. Classical Kantorovich uses $\beta=\|H'(x_0)^{-1}\|$, $\gamma$ = Lipschitz constant of $H'$ and $h=\beta\gamma\eta\le\frac12$; since $\omega\le\beta\gamma$, $h_0\le h$, so the affine form is the sharper statement and it is the one invariant under $H\mapsto AH$.

**Majorant.** $\psi(t)=\eta-t+\frac\omega2t^2$ has roots $r_*=\frac{1-\sqrt{1-2h_0}}\omega\le r_{**}=\frac{1+\sqrt{1-2h_0}}\omega$ iff $h_0\le\frac12$. Run scalar Newton from $t_0=0$: $t_{n+1}=t_n-\psi(t_n)/\psi'(t_n)$. It increases monotonically to $r_*$ (convex $\psi$, start left of the smaller root).

**Induction** ($\delta_n=x_{n+1}-x_n$, claim $\|\delta_n\|\le t_{n+1}-t_n$ and $x_n\in\bar B(x_0,t_n)$):
1. *Invertibility.* $\|I-H'(x_0)^{-1}H'(x_n)\|\le\omega\|x_n-x_0\|\le\omega t_n<1$ (as $t_n<r_*\le1/\omega$), so by the Neumann series $H'(x_n)^{-1}H'(x_0)$ exists with norm $\le\frac1{1-\omega t_n}$.
2. *Residual after a step.* Because $H(x_n)+H'(x_n)\delta_n=0$, $H(x_{n+1})=\int_0^1[H'(x_n+s\delta_n)-H'(x_n)]\delta_n\,ds$, so $\|H'(x_0)^{-1}H(x_{n+1})\|\le\frac\omega2\|\delta_n\|^2\le\frac\omega2(t_{n+1}-t_n)^2=\psi(t_{n+1})$, the last equality because $\psi$ is exactly quadratic and $t_{n+1}$ is its Newton step.
3. *Next step.* $\|\delta_{n+1}\|\le\|H'(x_{n+1})^{-1}H'(x_0)\|\,\|H'(x_0)^{-1}H(x_{n+1})\|\le\frac{\psi(t_{n+1})}{1-\omega t_{n+1}}=t_{n+2}-t_{n+1}$.

So $(x_n)$ is Cauchy (dominated by the convergent $t_n$), $x_n\to x^*$ with $\|x^*-x_0\|\le r_*$, and $H'(x_0)^{-1}H(x_n)\to0$ gives $H(x^*)=0$. The error obeys $\|x^*-x_n\|\le r_*-t_n$. Uniqueness in $B(x_0,r_{**})$ follows from a comparison argument with the same majorant (sketch only).

**Farrell's theorem is $h_0=\frac12$.** Take $\eta=r/2$ and $\omega=1/r$: $h_0=\frac12$, $r_*=r_{**}=r$, and $\psi(t)=\frac{(t-r)^2}{2r}$ has a *double* root. Scalar Newton on a double root halves the distance each step, $r-t_n=r/2^n$, which is exactly the bound (12.5.3). For $h_0<\frac12$ the majorant has two simple roots, $t_n$ converges quadratically, and so do the iterates; that is the "finer analysis" Rem 12.5.3 refers to. Uniqueness region becomes $B(x_0,r_{**})$, larger than $B(x_0,r_*)$.

**Why Newton on the *weak* residual makes sense.** Each step is a linear variational problem in $V$, to be discretised once; well-posedness of that linear problem is a separate question (§12.7): for Bratu it is $-\int\delta u'v'+\int\lambda e^u\delta u\,v$, coercive plus anticoercive, so Lax-Milgram does not apply and one needs the inf-sup theory of [[inf-sup-babuska-brezzi]].

## Variants and scaling up

- **Affine-covariant form (taught directly; the Deuflhard-Heindl statement).** The hypotheses in terms of $\eta,\omega,h_0=\omega\eta\le\frac12$ (above) are the natural ones because Newton is affine covariant (Rem 12.4.1): Newton on $AH$ gives the same iterates, so convergence criteria must be stated in quantities that are invariant, namely the *error/step* norm, not the residual norm $\|H(x_n)\|$ (choose $A$ cleverly to get any residual you like). This is the theory behind globalisation by damping with affine-covariant step rules ([[affine-invariant-newton]]); the same viewpoint with a local norm is [[self-concordance]], where the Newton decrement plays the role of $\eta$ and no Lipschitz constant in a fixed norm is needed.
- **Facets of the local vs semilocal split.** Local: assume nondegenerate $x^*$, get a quadratic rate (Rem 12.3.4 quotes it, with no proof in the notes). Semilocal: assume only data at $x_0$, get existence plus a rate. Mixing them up is the standard error.
- **Inexact and globalised Newton** (§12.7, p102-103, pointers only): solve the step only to a tolerance, adapted so quadratic or superlinear convergence survives (Eisenstat-Walker, [[inexact-newton-forcing]]); damped Newton $u_{n+1}=u_n+\mu\delta u$ with $\mu\ll1$ far away and $\mu=1$ near the root (12.7.2) ([[line-search-globalization]]); or continuation: solve an easy problem first and follow the bifurcation diagram of $F:V\times\mathbb R$ (12.7.3) ([[continuation-homotopy]]).
- **Newton in $\mathbb R^N$ is the discrete case** (§12.4): $J(x_n)\delta x=-F(x_n)$ needs a factorisation or a Krylov solve ([[newton-krylov-jfnk]]).
- **Neural tangent kernel analogue** (from U08): global convergence proofs have the same shape, a nondegenerate Jacobian on a ball, iterates never leave it, first-exit argument ([[ntk-linearization]]).

## Recognition

- A PDE with a nonlinear term in $u$ (Bratu-Gelfand, Navier-Stokes, carrier equation): write $G(u;v)$, differentiate in $u$, get a linear weak problem per step.
- "Prove a solution exists near this approximation": certify $h_0\le\frac12$ from one Newton step and a Lipschitz bound for the normalised derivative.
- Convergence claims that quote the residual size: remember affine covariance; use step sizes.
- A discretisation whose discrete solutions you cannot pair with continuous ones: Newton first, discretise last.

## Applications

- **Bratu-Gelfand** $u''+\lambda e^u=0$, $u(0)=u(1)=0$ (12.0.1): weak form $G(u;v)=-\int u'v'+\int\lambda e^uv$ (12.6.2), $G_u(u;v,w)=-\int w'v'+\int\lambda e^uwv$ (12.6.3), Newton step $-\int\delta u'v'+\int\lambda e^u\delta u\,v=\int u'v'-\int\lambda e^uv$ (12.6.4), strong form $\delta u''+\lambda e^u\delta u=-u''-\lambda e^u$, $\delta u(0)=\delta u(1)=0$ (12.6.5) (sources/C6.4/farrell-notes.pdf#p93, sources/C6.4/farrell-notes.pdf#p100, sources/C6.4/farrell-notes.pdf#p101). The notes' FEniCS code solves $\lambda=2$ on 500 cells from $u_0=0$ and $u_0=3$ (the printed "315" is "3" plus footnote 15, and the constant $3$ does not satisfy the BCs, so the first update must correct them); the two initial guesses converge to the two distinct solutions (Fig 12.3), which exist for $0<\lambda<\lambda^*$, one at $\lambda^*$, none above. Errata: (12.0.2) prints $\lambda^*=8(\min_{x>0}x/\cosh x)^2\approx3.5138307$, but that minimum is $0$; it should be $\max$ ($8\times0.6627^2\approx3.5138$, checked numerically: the maximum of $x/\cosh x$ is at $x\approx1.1997$).
- **Newton in $\mathbb R$** (§12.3, p96-97): $x^3-2x+2$ from $x_0=0$ gives $x_1=1$, $x_2=0$ (2-cycle, checked); a degenerate root ($f'(x^*)=0$) gives only linear convergence (Rem 12.3.5); whether Newton converges is undecidable in general (Rem 12.3.6, Blum-Cucker-Shub-Smale); Newton fractal of $z^3-1$ (Fig 12.2, p98-99) (sources/C6.4/farrell-notes.pdf#p96, sources/C6.4/farrell-notes.pdf#p97, sources/C6.4/farrell-notes.pdf#p98).
- **Discretise-first pitfalls**: which continuous solution to pair with, spurious discrete solutions (Deuflhard) (sources/C6.4/farrell-notes.pdf#p95).
- **Affine covariance** (Rem 12.4.1, 12.5.4) (sources/C6.4/farrell-notes.pdf#p98, sources/C6.4/farrell-notes.pdf#p100).
- **Further questions** (§12.7): linearised problem well-posedness (needs inf-sup), inexact Newton, a posteriori error estimates, globalisation by line search or continuation (sources/C6.4/farrell-notes.pdf#p102, sources/C6.4/farrell-notes.pdf#p103, sources/C6.4/farrell-notes.pdf#p104).
- **Frechet and Gateaux derivative** of $G$: the residual form of the Euler-Lagrange equation (6.1.6) (sources/C6.4/farrell-notes.pdf#p45, sources/C6.4/farrell-notes.pdf#p46).
- **6.7220 (pset 6, Q2.4)**: existence of a minimiser from a point with small Newton decrement is a semilocal application in the self-concordant setting: from $\lambda(x_0)<1/4$ the iterated bound $\lambda(x_{t+1})\le2\lambda(x_t)^2$ makes Newton Cauchy and its limit a minimiser (bonus Problem 2.4, solution exists; sources/6.7220/pset6-sol.pdf#p7; [[self-concordance]]).
- **Carrier equation** $\varepsilon^2u''+2(1-x^2)u+u^2=1$, $\varepsilon=0.1$, with many solutions: a computational project on finding all of them (taught directly: listed as a C6.4 special-topics project in the ingest proposal; not in the local notes).
- **Deuflhard's form** (taught directly; Deuflhard is not local): Deuflhard writes $\|\Delta x^0\|\le\alpha$ and $h_0=\alpha\omega\le\frac12$, with $r_*$, $r_{**}$ as above; his $\alpha$ is this file's $\eta$ (not the $\beta=\|H'(x_0)^{-1}\|$ of the classical form). Keller uses Newton-Kantorovich to certify continuation steps.

## Facets

- statement
- derivation
- recognition
- applications
- gateaux-frechet-derivative
- residual-form-G-u-v
- linearise-then-discretise
- weak-newton-step
- kantorovich-affine-covariant-hypotheses
- r-over-2-to-the-n
- majorant-proof
- double-root-borderline-h0-half
- existence-from-initial-data
- local-uniqueness
- classical-beta-eta-gamma-h-le-half
- affine-covariant-eta-omega-form
- newton-1d-failures
- affine-covariance
- discretise-first-pitfalls
- multiple-solutions-initial-guess
- globalisation-pointers

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
