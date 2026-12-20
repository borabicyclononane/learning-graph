---
id: proximal-gradient
title: Proximal gradient (forward-backward): gradient step on the smooth part, prox on the rest
areas: [6.7220]
prereqs: [descent-lemma-rate-hierarchy, subdifferential-calculus]
confusable: [proximal-point-resolvent, subgradient-method]
shares_idea: [proximal-point-resolvent, nesterov-acceleration, mirror-descent-bregman, tikhonov-regularization, tangent-normal-cone-optimality, ode-stability-regions-stiffness]
sources: [sources/6.7220/lec21-mirror-descent-ii-and-bregman-proximal-gradient-i.pdf#p5, sources/6.7220/lec21-mirror-descent-ii-and-bregman-proximal-gradient-i.pdf#p6, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p4, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p1, sources/6.7220/rec11.pdf#p2, sources/6.7220/rec11-sol.pdf#p3, sources/6.7220/pset6-sol.pdf#p1, sources/6.7220/pset6-sol.pdf#p2, sources/6.7220/pset6-sol.pdf#p3, sources/6.7220/pset6-sol.pdf#p4, sources/6.7220/lec26-final-review.pdf#p7, sources/6.7220/lec26-final-review.pdf#p23]
---

## Statement

The move: for a composite objective $F=f+r$ with $f$ convex and $L$-smooth and $r$ convex but nonsmooth and cheap to prox, **linearize only $f$ and keep $r$ exact**, plus a proximal term. Completing the square turns the step into a gradient step on $f$ followed by a prox on $r$. Compute $\mathrm{prox}_{hr}$ in closed form by solving $\frac1h(v-x)\in\partial r(x)$ case by case, coordinatewise when $r$ is separable. Accelerate with FISTA.

Composite model (L21 (2)): $\min_xF(x)=f(x)+r(x)$. Step (L21 (3); L22 §2):
$$x_{t+1}=\arg\min_x\Big\{f(x_t)+\langle\nabla f(x_t),x-x_t\rangle+r(x)+\tfrac1{2h}\|x-x_t\|^2\Big\},$$
$$\boxed{x_{t+1}=\mathrm{prox}_{hr}\big(x_t-h\nabla f(x_t)\big)}\qquad(\text{L22 (16)}),\qquad \mathrm{prox}_{hr}(v)=\arg\min_x r(x)+\tfrac1{2h}\|x-v\|^2\ (\text{L21 Def 2.1}).$$

Rate (taught directly; the 6.7220 notes contain no proof, pset6 only quotes "the $O(1/t)$ rate predicted by theory"): with $h=1/L$,
$$F(x_k)-F^*\le\frac{L\|x_0-x^*\|^2}{2k},$$
and FISTA (pset6 (3)-(5)) improves this to $O(1/k^2)$.

Read it as: a forward (explicit) step on the part you can differentiate, a backward (implicit) step on the part you cannot. It is the proximal point step of [[proximal-point-resolvent]] with only the smooth part linearized; with $r=0$ it is gradient descent and with $f=0$ it is PPM on $r$.

## Why it works

**1. Completing the square.** Drop the constant $f(x_t)$ and write $\langle\nabla f(x_t),x-x_t\rangle+\frac1{2h}\|x-x_t\|^2=\frac1{2h}\|x-(x_t-h\nabla f(x_t))\|^2-\frac h2\|\nabla f(x_t)\|^2$. The minimization becomes $\arg\min_x r(x)+\frac1{2h}\|x-v\|^2$ with $v=x_t-h\nabla f(x_t)$: exactly $\mathrm{prox}_{hr}(v)$. The subproblem is strongly convex, so the minimizer is unique (L21 p5).

**2. Fixed points are minimizers.** $x=\mathrm{prox}_{hr}(x-h\nabla f(x))\iff\frac1h\big((x-h\nabla f(x))-x\big)\in\partial r(x)\iff0\in\nabla f(x)+\partial r(x)$, which is optimality for convex $F$.

**3. Closed-form prox by cases (rec11 Ex 2.1(b); pset6 Q1.1-1.3).** For $r=\lambda\|x\|_1$ the objective $\sum_i\lambda|x_i|+\frac1{2h}(x_i-v_i)^2$ splits into scalar problems. For one coordinate solve $\frac1h(v-x)\in\lambda\,\partial|x|$, with $\partial|x|=\{\mathrm{sign}(x)\}$ for $x\ne0$ and $[-1,1]$ at 0:
- $v>h\lambda$: $x=v-h\lambda>0$;
- $v<-h\lambda$: $x=v+h\lambda<0$;
- $|v|\le h\lambda$: $x=0$, since $v/h\in\lambda[-1,1]=\lambda\partial|0|$.

So $\mathrm{prox}_{hr}(v)_i=\mathrm{sign}(v_i)\max\{|v_i|-h\lambda,0\}$: soft-thresholding. Coordinates with $|v_i|\le h\lambda$ are set exactly to zero: "the source of $\ell_1$ sparsity" (rec11-sol p3).

**4. The $O(1/k)$ rate (taught directly; standard, cf. Beck-Teboulle 2009 and Beck 2017 ch. 10, not read here).** Fix $h=1/L$ and write $x^+=\mathrm{prox}_{r/L}(x-\frac1L\nabla f(x))$. The step minimizes $\varphi(u)=f(x)+\langle\nabla f(x),u-x\rangle+r(u)+\frac L2\|u-x\|^2$, which is $L$-strongly convex. Three inequalities, each one line:
- strong convexity at the minimizer: $\varphi(z)\ge\varphi(x^+)+\frac L2\|z-x^+\|^2$ for every $z$;
- descent lemma ($f$ is $L$-smooth): $F(x^+)\le\varphi(x^+)$;
- convexity of $f$: $f(x)+\langle\nabla f(x),z-x\rangle\le f(z)$, so $\varphi(z)\le F(z)+\frac L2\|z-x\|^2$.

Chaining them gives the key inequality
$$F(x^+)\le F(z)+\tfrac L2\|z-x\|^2-\tfrac L2\|z-x^+\|^2\qquad\forall z.$$
With $z=x$: $F(x^+)\le F(x)-\frac L2\|x-x^+\|^2$, so $F(x_t)$ is nonincreasing. With $z=x^*$ and $x=x_{t-1}$, sum over $t=1,\dots,k$; the distance terms telescope: $\sum_{t=1}^k(F(x_t)-F^*)\le\frac L2\|x_0-x^*\|^2$. Monotonicity gives $k(F(x_k)-F^*)\le\frac L2\|x_0-x^*\|^2$.

**5. Lasso constants (pset6 Q1.4-1.5).** $f(x)=\frac12\|Ax-b\|_2^2$ has $\nabla f=A^\top(Ax-b)$ and $\|\nabla f(x)-\nabla f(y)\|=\|A^\top A(x-y)\|\le\|A^\top A\|_2\|x-y\|$, so $L_f=\lambda_{\max}(A^\top A)=\|A\|_2^2$. ISTA: $x_{t+1}=\mathrm{sign}(x_t-hA^\top(Ax_t-b))\max(|x_t-hA^\top(Ax_t-b)|-h\lambda,0)$.

## Variants and scaling up

- **Prox catalog (L21 Ex 2.2-2.5).** $r=\delta_\Omega$: $\mathrm{proj}_\Omega$, so projected gradient descent is the special case (the left branch of L24 Fig 1, analysed by the descent lemma). Group lasso $\lambda\sum_g\|x_g\|_2$: block soft-thresholding $v_g\max(1-h\lambda/\|v_g\|_2,0)$. Nuclear norm $\lambda\|X\|_*$: soft-threshold the singular values, $U\mathrm{diag}(\max(\sigma_i-h\lambda,0))W^\top$. $\frac\lambda2\|x\|^2$: Tikhonov shrinkage $v/(1+h\lambda)$ (rec11 p2; [[tikhonov-regularization]]). "Powerful precisely when $\mathrm{prox}_{hr}$ has a cheap closed-form solution" (L21 p6).
- **Proximal / projected subgradient (L24 Fig 1).** When $f$ is nonsmooth too, use a subgradient $g_t\in\partial f(x_t)$ in place of $\nabla f$: $\mathrm{prox}_{hr}(x_t-hg_t)$, analysed by the distance recursion as for the [[subgradient-method]].
- **FISTA (pset6 Q1.7, eqs (3)-(5)).** $x_{t+1}=\mathrm{prox}_{r/L}(y_t-\frac1L\nabla f(y_t))$, $\alpha_{t+1}=\frac{1+\sqrt{1+4\alpha_t^2}}2$, $y_{t+1}=x_{t+1}+\frac{\alpha_t-1}{\alpha_t+1}(x_{t+1}-x_t)$, $x_0=y_0$, $\alpha_0=1$. Same prox, gradient at the extrapolated point; $O(1/t^2)$ with small non-monotone wiggles. The momentum principle is [[nesterov-acceleration]].
- **Step-size ceiling (taught directly).** The function-value proof above uses $h\le1/L$. Convergence of the iterates holds for $h<2/L$, because the forward map $I-h\nabla f$ is averaged for such $h$ and the composition of averaged maps is averaged (Ryu-Boyd primer §7.1, cited from the U07 proposal, not re-read).
- **Moreau decomposition (taught directly).** $v=\mathrm{prox}_{f}(v)+\mathrm{prox}_{f^*}(v)$; with a step, $v=\mathrm{prox}_{hf}(v)+h\,\mathrm{prox}_{h^{-1}f^*}(v/h)$. It gives the prox of a conjugate from the prox of the function, which is what PDHG needs for $\mathrm{prox}_{hg^*}$ ([[pdhg-preconditioned-ppm]], [[convex-conjugate-duality]]).
- **Bregman proximal gradient (L21 §3).** Replace $\frac1{2h}\|x-x_t\|^2$ by $\frac1hD_\phi(x,x_t)$; the table on L21 p6 lists projected GD, mirror descent and proximal gradient as its special cases ([[mirror-descent-bregman]]).
- **Forward-backward = IMEX (taught directly).** Explicit on the smooth or non-stiff part, implicit on the rest, the same pattern as implicit-explicit time stepping ([[ode-stability-regions-stiffness]]).

## Recognition

- Objective = smooth loss + regularizer or constraint ($\ell_1$, group, nuclear norm, indicator of a simple set).
- "Compute the proximal operator of some function" (FR p7): write $\frac1h(v-x)\in\partial r(x)$ and split into cases.
- Need exact zeros or exact low rank in the iterates: the subgradient method will never produce them; the prox will.
- Separable $r$: the prox is coordinatewise (pset6 Q1.2).
- "Write down the iterates of ... for a particular problem" (FR p7): name $f$, $\nabla f$, $L$, $r$, $\mathrm{prox}_{hr}$.

## Applications

- **Composite model, prox operator, examples** (sources/6.7220/lec21-mirror-descent-ii-and-bregman-proximal-gradient-i.pdf#p5, #p6).
- **Proximal gradient as linearized PPM; forward-backward naming; PPM / prox-gradient / GD table** (sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p4). Fig 1 branches: proximal gradient to projected gradient (descent lemma), proximal subgradient to projected subgradient (distance recursion) (sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p1; sources/6.7220/lec26-final-review.pdf#p23).
- [pset] **pset6 Q1.1-1.3**: $\mathrm{prox}_{\lambda|\cdot|}(x)=[|x|-\lambda]_+\mathrm{sgn}(x)$, why "soft" (continuous shrinkage vs hard truncation); separable $f$ has coordinatewise prox; the $\ell_1$ prox (sources/6.7220/pset6-sol.pdf#p1; official solution).
- [pset] **pset6 Q1.4-1.6**: ISTA for the lasso, $L_f=\lambda_{\max}(A^\top A)$; the subgradient iteration for comparison (sources/6.7220/pset6-sol.pdf#p2; official solution).
- [pset] **pset6 Q1.7(a)-(c)**: Polyak-step subgradient vs ISTA on a $100\times110$ Gaussian lasso, $x_{true}=e_3-e_7$, $\lambda=1$, $x_0=\mathbf 1$, 200 iterations: prox-gradient decreases monotonically at $O(1/t)$ and is exactly sparse within a few steps; subgradient oscillates and keeps small nonzero off-support entries (sources/6.7220/pset6-sol.pdf#p2, #p3; official solution, observations only).
- [pset] **pset6 Q1.7(d)-(e)** (bonus): FISTA, $O(1/t^2)$, small non-monotone oscillations, recovers the support of $x_{true}$ within a few dozen iterations (sources/6.7220/pset6-sol.pdf#p3, #p4; official solution).
- [rec] **rec11 Ex 2.1(b)**: soft-thresholding by the three-case subdifferential analysis (sources/6.7220/rec11-sol.pdf#p3; official solution). Closed-form table incl. $v/(1+h\lambda)$ and $\mathrm{proj}_C$ (sources/6.7220/rec11.pdf#p2).
- [exam review] "Compute the proximal operator of some function", "Write down the iterates of ... proximal point methods ... for a particular problem" (sources/6.7220/lec26-final-review.pdf#p7); no official solution.
- **Worked example** (taught directly). Soft-threshold $v=(3,-0.5,1.2)$ with $h\lambda=1$: $(2,0,0.2)$; the middle coordinate is zeroed exactly. ISTA on the 1D lasso $\frac12(x-3)^2+|x|$ ($L=1$) with the cautious step $h=\frac12$: $x_{t+1}=\mathrm{soft}(x_t-\frac12(x_t-3),\frac12)=\frac12x_t+1$ while positive, so $0\to1\to1.5\to1.75\to\cdots\to2=x^*$ (check: $0\in(x^*-3)+\partial|x^*|$ at $x^*=2$). With $h=1/L=1$ it lands on $2$ in one step, because the smooth part is a 1D quadratic.
- **Algorithm unrolling (pointer only, not in the course)**: LISTA unrolls ISTA into network layers; flagged as a possible later concept in the U07 proposal.

Note (errata): pset6 Q1.7 calls FISTA "an acceleration of the proximal point method"; it accelerates proximal gradient. pset6's momentum $\frac{\alpha_t-1}{\alpha_t+1}$ differs from Beck-Teboulle's $\frac{\alpha_t-1}{\alpha_{t+1}}$ (asymptotically similar; flag when teaching). pset6 Q1.1 sets $\mathrm{sgn}(0)=1$, harmless since the prox is 0 there. pset6 Q1.7(c) asks to "summarize ... the three algorithms" when only two have been run.

## Facets

- statement
- derivation
- recognition
- applications
- composite-model
- linearize-smooth-keep-nonsmooth
- complete-the-square
- forward-backward-step
- prox-by-subdifferential-cases
- soft-thresholding
- separable-prox-coordinatewise
- prox-closed-form-catalog
- projected-gd-special-case
- proximal-subgradient-variant
- fixed-point-iff-optimality
- step-1-over-L
- lasso-L-is-lambda-max
- key-inequality-three-lines
- rate-O-1-over-k
- fista-momentum
- exact-sparsity-vs-subgradient
- moreau-decomposition-prox-of-conjugate

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
