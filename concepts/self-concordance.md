---
id: self-concordance
title: Self-concordance: analyse Newton in the function's own local norm
areas: [6.7220, nonlinear-solvers]
prereqs: [newton-local-convergence]
confusable: [affine-invariant-newton]
shares_idea: [affine-invariant-newton, newton-kantorovich, mirror-descent-bregman, convex-function-characterizations]
sources: [sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p1, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p4, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p5, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p6, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p7, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p8, sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p9, sources/6.7220/rec12.pdf#p1, sources/6.7220/rec12.pdf#p2, sources/6.7220/rec12-sol.pdf#p1, sources/6.7220/rec12-sol.pdf#p2, sources/6.7220/rec12-sol.pdf#p3, sources/6.7220/pset6-sol.pdf#p4, sources/6.7220/pset6-sol.pdf#p5, sources/6.7220/pset6-sol.pdf#p6, sources/6.7220/pset6-sol.pdf#p7, sources/6.7220/pset6-sol.pdf#p8, sources/6.7220/lec26-final-review.pdf#p7, sources/6.7220/lec26-final-review.pdf#p8, sources/6.7220/lec26-final-review.pdf#p19, sources/6.7220/lec26-final-review.pdf#p28, sources/6.7220/lec26-final-review.pdf#p29, sources/6.7220/lec26-final-review.pdf#p30]
---

## Statement

The move: when Euclidean constants ($\mu$, $M$) degenerate, **change the ruler** to the function's own local norm $\|h\|_x=\sqrt{h^\top\nabla^2f(x)h}$. In it every strictly convex $f$ is 1-strongly convex automatically, and self-concordance says the Hessian is 2-Lipschitz. Integrate that differential bound along segments to get Hessian stability inside the Dikin ball, then prove Newton's convergence in the Newton decrement with universal constants.

Definitions (L25 Def 5.1, Ex 5.2, §6, Def 6.3; rec12 p1). For $f\in C^3$, $\nabla^2f\succ0$:
- local inner product and norm $\langle u,v\rangle_x=u^\top\nabla^2f(x)v$, $\|h\|_x=\sqrt{h^\top\nabla^2f(x)h}$; dual local norm $\|g\|_{x,*}=\sqrt{g^\top[\nabla^2f(x)]^{-1}g}$;
- Dikin ball $D(x)=\{y:\|y-x\|_x<1\}$;
- self-concordant: $|D^3f(x)[h,h,h]|\le2\|h\|_x^3$ for all $x\in\mathrm{dom}f$, $h$; equivalently, along every line $\varphi(\lambda)=f(x_0+\lambda d)$, $|\varphi'''|\le2(\varphi'')^{3/2}$;
- Newton step $n(x)=-[\nabla^2f(x)]^{-1}\nabla f(x)$, Newton decrement $\lambda(x)=\|\nabla f(x)\|_{x,*}=\|n(x)\|_x$.

Key results (L25 §6.2), for $r=\|y-x\|_x<1$:
- Lemma 6.6: $\frac{\|v\|_x}{1+t\|v\|_x}\le\|v\|_{x+tv}\le\frac{\|v\|_x}{1-t\|v\|_x}$ for $t\|v\|_x<1$;
- Thm 6.7 (Hessian stability): $(1-r)^2\nabla^2f(x)\preceq\nabla^2f(y)\preceq(1-r)^{-2}\nabla^2f(x)$;
- Cor 6.8 (local-norm change): $(1-r)\|h\|_x\le\|h\|_y\le\frac{\|h\|_x}{1-r}$ and the same for $\|g\|_{\cdot,*}$;
- Thm 6.9 (cubic remainder): $|f(y)-q_x(y)|\le\frac{r^3}{3(1-r)}$, $q_x$ the second-order Taylor model.

$$\boxed{\lambda(x_t)<1\ \Rightarrow\ \lambda(x_{t+1})\le\Big(\frac{\lambda(x_t)}{1-\lambda(x_t)}\Big)^2;\qquad \lambda(x_0)\le\tfrac14\ \Rightarrow\ \lambda(x_t)\le\tfrac12\big(2\lambda(x_0)\big)^{2^t}}\qquad(\text{Thm 6.10; pset6 Q2.3})$$

Read it as: the classical proof (see [[newton-local-convergence]]) measured a geometry-adapted method with a geometry-blind ruler. Measured in $\|\cdot\|_x$, $\mu\equiv1$ and $M\le2$ everywhere, so the basin has a universal radius in local units: "the pathology of the traditional analysis ... was entirely an artifact of the wrong choice of ruler" (L25 p6).

## Why it works

**1. Diagnosis (L25 §4-5; rec12 Ex 2.1(c)).** For $f_\eta(x)=\eta x-\log x$: $f''=1/x^2$, $|f'''|=2/x^3$, Euclidean basin $\mu/M=x/2\to0$ at the boundary. In the local norm at $x$ that same radius is $(x/2)\sqrt{f''(x)}=\frac12$: a constant.

**2. Any norm (Lemmas 6.1-6.2).** Strong convexity $f(y)\ge f(x)+\langle\nabla f(x),y-x\rangle+\frac\mu2\|y-x\|^2$ $\iff$ $D^2f(x)[h,h]\ge\mu\|h\|^2$ (Taylor with integral remainder, $\int_0^1(1-s)ds=\frac12$). Lipschitz Hessian $|D^2f(y)[h,h]-D^2f(x)[h,h]|\le M\|h\|^2\|y-x\|$ $\Rightarrow$ $|D^3f(x)[h,h,h]|\le M\|h\|^3$ (put $y=x+tv$, divide by $t$, let $t\to0$, set $v=h$); the converse is quoted without proof. In $\|\cdot\|_x$ the first reads $D^2f[h,h]\ge\mu D^2f[h,h]$, i.e. $\mu=1$; the second is the definition of self-concordance with $M=2$.

**3. Why 2 (Remark 6.4; rec12 Ex 2.1(a)).** $-\log x$ has $|f'''|=2/x^3=2(1/x^2)^{3/2}$: equality at every $x$. Any constant works; 2 makes the basic barrier exactly saturate.

**4. Lemma 6.6 (an ODE for a fixed direction).** $\sigma(t)=\|v\|_{x+tv}$ satisfies $2\sigma\sigma'=D^3f(x+tv)[v,v,v]$, so $|\sigma'|\le\sigma^2$, i.e. $|\frac d{dt}(-1/\sigma)|\le1$. Integrate: $|1/\sigma(t)-1/\sigma(0)|\le t$; invert (the upper bound needs $1/\sigma(0)-t>0$).

**5. Thm 6.7 (Hessian stability).** $v=y-x$, $\phi(t)=\|h\|^2_{x+tv}$; $\phi'=D^3f(x+tv)[h,h,v]\le2\|h\|^2_{x+tv}\|v\|_{x+tv}$ (polarization, Lemma 6.5, quoted) $\le\frac{2r\phi(t)}{1-tr}$ (Lemma 6.6). So $\frac d{dt}\log\phi\le\frac{2r}{1-tr}$, and the same bound holds for $-\frac d{dt}\log\phi$; integrating over $[0,1]$ gives $|\log\phi(1)-\log\phi(0)|\le-2\log(1-r)$, i.e. $\phi(1)/\phi(0)\in[(1-r)^2,(1-r)^{-2}]$ for every $h$. Cor 6.8: square roots; inverting the sandwich reverses it, which gives the dual-norm version.

**6. Thm 6.9 (cubic remainder).** $\varphi(t)=f(x+t(y-x))$, $f(y)-q_x(y)=\int_0^1\frac{(1-t)^2}2\varphi'''(t)dt$, $|\varphi'''(t)|\le2\|y-x\|^3_{x+t(y-x)}\le\frac{2r^3}{(1-tr)^3}$. The integral is $-\log(1-r)-r-\frac{r^2}2=\sum_{n\ge3}\frac{r^n}n\le\frac{r^3}{3(1-r)}$.

**7. Thm 6.10 in three steps (pset6 Q2.3, official solution).** Let $\Delta=n(x_t)$, $H=\nabla^2f(x_t)$, $\lambda=\lambda(x_t)$, so $\nabla f(x_t)=-H\Delta$ and $\|\Delta\|_{x_t}=\lambda$.
- FTC on the Newton segment: $\nabla f(x_{t+1})=\nabla f(x_t)+\int_0^1\nabla^2f(x_t+s\Delta)\Delta\,ds=\int_0^1\big(\nabla^2f(x_t+s\Delta)-H\big)\Delta\,ds$.
- Old local norm: $\|x_t+s\Delta-x_t\|_{x_t}=s\lambda<1$, so by Hessian stability $M_s=\nabla^2f(x_t+s\Delta)-H$ satisfies $-[(1-s\lambda)^{-2}-1]H\preceq M_s\preceq[(1-s\lambda)^{-2}-1]H$, hence $\|M_s\Delta\|_{x_t,*}\le[(1-s\lambda)^{-2}-1]\lambda$. Integrate, using $\int_0^1(1-s\lambda)^{-2}ds=(1-\lambda)^{-1}$: $\|\nabla f(x_{t+1})\|_{x_t,*}\le\frac{\lambda^2}{1-\lambda}$.
- New local norm: $\|x_{t+1}-x_t\|_{x_t}=\lambda<1$, so Cor 6.8 gives $\lambda(x_{t+1})=\|\nabla f(x_{t+1})\|_{x_{t+1},*}\le\frac1{1-\lambda}\cdot\frac{\lambda^2}{1-\lambda}$.

Iterating: if $\lambda\le\frac14$ then $\lambda_+\le\frac{16}9\lambda^2\le2\lambda^2\le\frac18$, so $\mu_t=2\lambda(x_t)$ obeys $\mu_{t+1}\le\mu_t^2$ with $\mu_0\le\frac12$.

**8. The trap the last step avoids (pset6 Q2.2).** The distance version $\|x_{t+1}-x^*\|_{x_t}\le\frac{r^2}{1-r}$ for $r=\|x_t-x^*\|_{x_t}<\frac12$ is true but does not iterate: the left side is in the old point's norm, and converting to $\|\cdot\|_{x_{t+1}}$ costs a factor the inequality does not provide. Working with the decrement and paying $\frac1{1-\lambda}$ once (step 7) is the fix.

## Variants and scaling up

- **Calculus of SC functions.** Sum rule (rec12 Ex 3.1(a): $|(u+v)'''|\le2(u'')^{3/2}+2(v'')^{3/2}\le2(u''+v'')^{3/2}$ from $a^{3/2}+b^{3/2}\le(a+b)^{3/2}$, via $a\sqrt a\le a\sqrt{a+b}$). Invariance under affine reparametrization: for $g(y)=f(Ay+b)$, $D^kg(y)[h,\dots]=D^kf(Ay+b)[Ah,\dots]$, so the SC inequality transfers (taught directly; rec12 uses $x\mapsto1-x$). Restricting to lines is the "restrict to a line" move for convexity ([[convex-function-characterizations]]).
- **Affine invariance of the decrement (taught directly).** With $g(y)=f(Ay+b)$: $\nabla g=A^\top\nabla f$, $\nabla^2g=A^\top\nabla^2fA$, so $\lambda_g(y)^2=\nabla f^\top A(A^\top\nabla^2fA)^{-1}A^\top\nabla f=\lambda_f(x)^2$. Thm 6.10 has no constant that could change under a change of variables; L25 p9 calls $\lambda$ "the affine-invariant quantity".
- **Affine conjugacy: the link to Deuflhard's affine-invariant Newton (taught directly; Deuflhard's book and ZIB reports are not local, the classification is from the U15 proposal).** Deuflhard sorts Newton theories by the transformations they respect: affine covariance ($F\to AF$; error norms), contravariance ($x=By$; residual norms), conjugacy ($g(y)=f(By)$ with $g''=B^\top f''(By)B$; the energy norm $\|f''(x)^{1/2}\cdot\|$, for convex minimization and elliptic PDEs), similarity (steady states). The self-concordant setting is the affine conjugate one: the energy norm is exactly $\|\cdot\|_x$, and the energy-norm Newton correction is $\epsilon_k=\|\Delta x^k\|^2_{x^k}=\lambda(x^k)^2$. Under $x=By$ the local norms correspond, $\|v\|_{y;g}=\|Bv\|_{x;f}$, so a statement written entirely in local norms (self-concordance, Thm 6.10) is conjugacy invariant. The covariant theory avoids the base-point cost of step 8 differently: it keeps one fixed norm and puts $F'(z)^{-1}$ inside the Lipschitz constant $\omega$ ([[affine-invariant-newton]]). Damped steps: the SC damped Newton step $\frac1{1+\lambda(x)}$ vs the affine-conjugate step $\frac2{1+\sqrt{1+2h_k}}$, which maximizes Deuflhard's bound $f(x^k+s\Delta x^k)\le f(x^k)-(s-\frac12s^2-\frac16s^3h_k)\epsilon_k$ (both formulas taught directly; the bound itself is unverified against a local source).
- **Existence from a small decrement (pset6 Q2.4, bonus).** SC and bounded below implies a minimizer exists: a $\delta$-optimal point has $\lambda<\frac14$ (cubic remainder at the point $x+\frac14n(x)/\|n(x)\|_x$), the Newton iterates from it are Cauchy in the fixed norm $\|\cdot\|_{x_0}$ (product of norm-change factors $\prod(1-\lambda(x_s))^{-1}<\infty$), and the limit is critical. A Kantorovich-style semilocal argument ([[newton-kantorovich]]).
- **Barriers.** A $\nu$-self-concordant barrier adds $\|\nabla\phi\|_{x,*}\le\sqrt\nu$ and blow-up at the boundary; that is the engine of [[interior-point-barrier]].
- **Point-dependent dual norms.** "Lipschitz constant of $f$ depends on norm ... a similar phenomenon arises in self-concordance theory" (FR p19): the local / dual local norms are point-dependent versions of mirror descent's primal-dual norm pair ([[mirror-descent-bregman]]).
- **Not covered in the notes.** The damped (global) phase for SC functions, step $\frac1{1+\lambda}$ until $\lambda\le\frac14$ (Boyd-Vandenberghe §9.6 / Nesterov, not read; a stretch facet of [[line-search-globalization]]).

## Recognition

- A Newton basin estimate that depends on coordinates or collapses near a boundary (log barriers, $-\log\det$, entropy).
- "Prove this function is (not) self-concordant" (FR p7): restrict to a line, compute $\varphi''$, $\varphi'''$, compare $|\varphi'''|$ with $2(\varphi'')^{3/2}$; use the sum rule and affine invariance to reduce to $-\log$.
- "Why self-concordance?" (FR p8, p30): Euclidean $\mu/M$ degenerates; in local units it is constant, so the basin does not shrink and one Newton step per update is enough.
- A finite-displacement bound needed from a third-derivative condition: integrate along the segment (Lemma 6.6 / Thm 6.7).
- "Is this quadratic convergence?" for an inequality whose two sides live in different local norms: the base-point trap.

## Applications

- **Diagnosis and the wrong ruler** (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p1, #p4, #p6; sources/6.7220/lec26-final-review.pdf#p28, #p30). [rec] **rec12 Ex 2.1(c)**: Euclidean radius $x_0/2$ is local radius $\frac12$ (sources/6.7220/rec12-sol.pdf#p2; official solution).
- **Local norms, dual local norm (Ex 5.2), Dikin ball** (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p4, #p5; sources/6.7220/rec12-sol.pdf#p1).
- **Lemmas 6.1-6.2 and the specialization to the local norm** (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p5, #p6; sources/6.7220/lec26-final-review.pdf#p29).
- **Def 6.3, 1D form, why 2** (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p6, #p7). [rec] **rec12 Ex 2.1(a)-(b)**: $-\log x$ saturates SC everywhere; $D(x_0)=(0,2x_0)$ (sources/6.7220/rec12-sol.pdf#p2; official solution).
- [rec] **rec12 Ex 3.1(a)-(c)**: sum rule, $x\mapsto1-x$, analytic center $\frac12$ of $-\log x-\log(1-x)$, Dikin half-width $(1/x_0^2+1/(1-x_0)^2)^{-1/2}$ ($0.354$, $0.276$, $0.099$ at $x_0=0.5,0.3,0.1$), every Dikin ball inside $(0,1)$ (sources/6.7220/rec12-sol.pdf#p2, #p3; official solution).
- **Hessian stability, local-norm change, cubic remainder** (sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p7, #p8, #p9).
- [pset] **pset6 Q2.1**: $-\log(1-\|x\|_2^2)$ is SC on the unit ball (sources/6.7220/pset6-sol.pdf#p5; no posted solution). Sketch (taught directly): on a line, $1-\|x+td\|^2=\|d\|^2(t-t_1)(t_2-t)$ with real roots $t_1<0<t_2$, so the restriction is $-\log\|d\|^2-\log(t-t_1)-\log(t_2-t)$: two affinely reparametrized 1D log barriers, then the sum rule.
- [pset] **pset6 Q2.2**: $\|x_{t+1}-x^*\|_{x_t}\le\frac{r^2}{1-r}$ and why it alone is not quadratic convergence (sources/6.7220/pset6-sol.pdf#p5, #p6; official solution). Use as a find-the-flaw question.
- [pset] **pset6 Q2.3** (bonus): Thm 6.10 in three steps (sources/6.7220/pset6-sol.pdf#p6, #p7; official solution; statement sources/6.7220/lec25-self-concordant-function-and-ipm.pdf#p9; rec12 summary sources/6.7220/rec12-sol.pdf#p1, #p2).
- [pset] **pset6 Q2.4** (bonus): SC and bounded below implies a minimizer (sources/6.7220/pset6-sol.pdf#p7, #p8; official solution).
- [exam review] "Prove some functions are self-concordant or not self-concordant"; "Why self-concordance?" (sources/6.7220/lec26-final-review.pdf#p7, #p8, #p28, #p29, #p30); no official solution.
- **Worked example: the reciprocal iteration** (taught directly; computed from L25 §4 and rec12 Ex 2.1). $f_\eta(x)=\eta x-\log x$, $x^*=1/\eta$. Newton: $x_+=x-(\eta-\frac1x)x^2=2x-\eta x^2$, so $1-\eta x_+=(1-\eta x)^2$ exactly. Decrement: $\lambda(x)=|f'|/\sqrt{f''}=|\eta-\frac1x|\,x=|1-\eta x|$, so $\lambda(x_+)=\lambda(x)^2$, better than Thm 6.10's $(\lambda/(1-\lambda))^2$. Newton converges iff $|1-\eta x_0|<1$, i.e. $x_0\in(0,2/\eta)$, which is exactly the Dikin ball $D(x^*)=(0,2x^*)$ (rec12 Ex 2.1(b)) and exactly $\lambda(x_0)<1$. Everything is invariant under $x\to cx$, $\eta\to\eta/c$, while the Euclidean radius $x/2$ is not.

Note (errata): L25 p5 "Section ??" (the IPM section, §7). L25 Lemma 6.5 (polarization) and Lemma 6.2 (ii)⇒(i) are quoted without proof; keep them at statement level. rec12-sol Ex 2.1(c) asks to "reconcile this with parts (b)-(c)" (it means (a)-(b)), and Ex 3.1(a) cites "Exercise 1(a)" for Exercise 2.1(a). pset6 Q2.2 and Q2.3 are numbered "2." and "3." under Problem 2, and the solution refers to "Problem 3".

## Facets

- statement
- derivation
- recognition
- applications
- wrong-ruler-diagnosis
- local-norm
- dual-local-norm
- dikin-ball
- strong-convexity-any-norm
- lipschitz-hessian-any-norm
- one-strongly-convex-in-own-norm
- sc-definition-and-1d-form
- why-constant-2
- log-barrier-saturates
- sum-rule
- affine-invariance-of-sc
- local-norm-ode-lemma
- hessian-stability
- local-norm-change
- cubic-remainder-bound
- newton-decrement
- quadratic-convergence-in-lambda
- old-norm-vs-new-norm-trap
- existence-from-small-decrement
- affine-conjugacy-energy-norm
- reciprocal-iteration-example

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
