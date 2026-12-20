---
id: mirror-descent-bregman
title: Mirror descent and Bregman proximal methods: match the geometry
areas: [6.7220]
prereqs: [subgradient-method, entropy-kl-mi]
confusable: [proximal-point-resolvent, proximal-gradient, riesz-map-dual-space]
shares_idea: [preconditioning, newton-local-convergence, self-concordance, pdhg-preconditioned-ppm, convex-conjugate-duality, kl-decomposition, lagrangian-derivation, convex-function-characterizations, riesz-map-dual-space, descent-lemma-rate-hierarchy]
sources: [sources/6.7220/lec20-mirror-descent.pdf#p1, sources/6.7220/lec20-mirror-descent.pdf#p2, sources/6.7220/lec20-mirror-descent.pdf#p3, sources/6.7220/lec20-mirror-descent.pdf#p4, sources/6.7220/lec20-mirror-descent.pdf#p5, sources/6.7220/lec20-mirror-descent.pdf#p6, sources/6.7220/lec20-mirror-descent.pdf#p7, sources/6.7220/lec20-mirror-descent.pdf#p8, sources/6.7220/lec21-mirror-descent-ii-and-bregman-proximal-gradient-i.pdf#p1, sources/6.7220/lec21-mirror-descent-ii-and-bregman-proximal-gradient-i.pdf#p2, sources/6.7220/lec21-mirror-descent-ii-and-bregman-proximal-gradient-i.pdf#p3, sources/6.7220/lec21-mirror-descent-ii-and-bregman-proximal-gradient-i.pdf#p6, sources/6.7220/rec10-mirror-descent.pdf#p1, sources/6.7220/rec10-mirror-descent.pdf#p2, sources/6.7220/rec10-sol.pdf#p2, sources/6.7220/rec10-sol.pdf#p3, sources/6.7220/rec10-sol.pdf#p4, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p3, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p4, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p6, sources/6.7220/lec26-final-review.pdf#p7, sources/6.7220/lec26-final-review.pdf#p18, sources/6.7220/lec26-final-review.pdf#p19, sources/6.7220/lec26-final-review.pdf#p20, sources/18.S995/optimization.pdf#p2]
---

## Statement

The move: in the (projected) subgradient step, replace the proximity term $\frac12\|x-x_t\|_2^2$ by a Bregman divergence $D_\phi(x,x_t)$ of a mirror map $\phi$. Choose $\phi$ to be $\mu$-strongly convex in the norm $\|\cdot\|$ in which $f$ is Lipschitz. Run the same telescoping analysis with $D_\phi(x^*,x_t)$ as the potential. The rate is $L_{\|\cdot\|}\sqrt{D_\phi(x^*,x_0)/(\mu T)}$, so choose $\phi$ to make that product small (norm-diameter duality).

Objects (lec20 Defs 2.1, 2.3, 5.1): $\phi$ is $C^1$ and $\phi(y)\ge\phi(x)+\langle\nabla\phi(x),y-x\rangle+\frac\mu2\|y-x\|^2$ on $\Omega$; $D_\phi(x,y)=\phi(x)-\phi(y)-\langle\nabla\phi(y),x-y\rangle\ge\frac\mu2\|x-y\|^2$; $\|g\|_*=\sup_{\|v\|\le1}\langle g,v\rangle$.

Mirror descent (lec20 (8)): $x_{t+1}=\arg\min_{x\in\Omega}\{\langle g_t,x\rangle+\frac1{h_t}D_\phi(x,x_t)\}$, $g_t\in\partial f(x_t)$. Theorem 5.6 (constant $h$, $f$ convex and $L$-Lipschitz w.r.t. $\|\cdot\|$):
$$\boxed{\min_{0\le t<T}f(x_t)-f^*\le\frac{D_\phi(x^*,x_0)}{hT}+\frac{hL^2}{2\mu}},\qquad h=\frac{\sqrt{2\mu D_\phi(x^*,x_0)}}{L\sqrt T}\ \Rightarrow\ O\Big(L\sqrt{\tfrac{D_\phi(x^*,x_0)}{\mu T}}\Big).$$
On the simplex with $\phi=\sum_ix_i\log x_i$ (so $D_\phi=\mathrm{KL}$, $\mu=1$ in $\ell_1$, $x_0=\frac1n\mathbf 1$), the update is exponentiated gradient,
$$x_{t+1,i}=\frac{x_{t,i}e^{-h_tg_{t,i}}}{\sum_jx_{t,j}e^{-h_tg_{t,j}}}\quad(9),\qquad \min_tf(x_t)-f^*=O\Big(L_\infty\sqrt{\tfrac{\log n}T}\Big)\quad\text{(Remark 5.8)}.$$

Read it as: the subgradient lives in the dual space, so measure it in the dual norm, and measure distance in a geometry that fits $\Omega$. Shrinking the diameter by choosing a different norm inflates the Lipschitz constant. Mirror descent lets you pick the pair whose product is smallest.

## Why it works

1. **Three-point identity** (lec20 (1)): $D_\phi(x,y)=D_\phi(x,z)+D_\phi(z,y)+\langle\nabla\phi(z)-\nabla\phi(y),x-z\rangle$. Expand the definitions; the $\phi$ values cancel. For $\phi=\frac12\|\cdot\|^2$ it is $\|x-y\|^2=\|x-z\|^2+\|z-y\|^2+2\langle z-y,x-z\rangle$.
2. **Optimality of the step** (10): for all $z\in\Omega$, $\langle g_t+\frac1h(\nabla\phi(x_{t+1})-\nabla\phi(x_t)),z-x_{t+1}\rangle\ge0$.
3. **Bregman recursion** (11). Use the identity with $(x,z,y)=(x^*,x_{t+1},x_t)$ and (10) at $z=x^*$:
$$D_\phi(x^*,x_t)-D_\phi(x^*,x_{t+1})\ge D_\phi(x_{t+1},x_t)+h\langle g_t,x_{t+1}-x^*\rangle .$$
4. **Back to function values.** Split $\langle g_t,x_{t+1}-x^*\rangle=\langle g_t,x_t-x^*\rangle+\langle g_t,x_{t+1}-x_t\rangle$. Convexity bounds the first piece below by $f(x_t)-f^*$. For the second, use generalised Cauchy-Schwarz (Lemma 5.3) and Young with $\alpha=\mu/h$: $h\langle g_t,x_{t+1}-x_t\rangle\ge-\frac{h^2\|g_t\|_*^2}{2\mu}-\frac\mu2\|x_{t+1}-x_t\|^2$. The last term is absorbed by $D_\phi(x_{t+1},x_t)\ge\frac\mu2\|x_{t+1}-x_t\|^2$. This is why $\alpha=\mu/h$.
5. **Lipschitz = dual-norm bound** (Lemma 5.4). For $g\in\partial f(x)$ and $\|v\|\le1$: $\langle g,tv\rangle\le f(x+tv)-f(x)\le Lt$, so $\|g\|_*\le L$. Conversely $f(y)-f(x)\le\langle g,y-x\rangle\le\|g\|_*\|y-x\|$, so $L_{\|\cdot\|}=\sup\|g\|_*$ (lec20 §6).
6. **Telescope**: $h\sum_{t<T}(f(x_t)-f^*)\le D_\phi(x^*,x_0)-D_\phi(x^*,x_T)+\frac{h^2L^2T}{2\mu}$. Drop the $D_\phi(x^*,x_T)\ge0$ term, divide by $hT$, and use $\min\le$ average.
7. **Exponentiated gradient.** On $\Delta_n$, the Lagrangian for $\sum x_i=1$ gives $g_{t,i}+\frac1h(\log x_i-\log x_{t,i}+1)+\nu=0$, so $x_i\propto x_{t,i}e^{-hg_{t,i}}$ (lec20 p3). The update is $O(n)$, needs no sorting (Euclidean projection onto $\Delta_n$ needs $O(n\log n)$), and stays positive. Slicker route (taught directly; [[kl-decomposition]]): $\min_{x\in\Delta}\langle hg,x\rangle+\mathrm{KL}(x\|x_t)=-\log\sum_ix_{t,i}e^{-hg_i}$, attained at $x\propto x_te^{-hg}$ (the Gibbs variational principle).

## Variants and scaling up

- **Euclidean special case** (Remark 5.7): $\phi=\frac12\|\cdot\|_2^2$, $\mu=1$ recovers projected subgradient (lec20 (5)-(7)), with $O(L_2\|x^*-x_0\|_2/\sqrt T)$ ([[subgradient-method]]).
- **Norm-diameter duality on the simplex** (lec20 §6; lec21 §1.2). Euclidean: $L_2$ times diameter $\sqrt2$, rate $O(L_2\sqrt{2/T})$. Entropy: $L_\infty$ times $\sqrt{\log n}$, with $D_\phi(x^*,\frac1n\mathbf 1)=\sum x_i^*\log x_i^*+\log n\le\log n$. Since $L_\infty\le L_2\le\sqrt nL_\infty$, entropy wins whenever subgradient mass is spread over many coordinates.
  - Experts with losses in $[0,1]^n$: $\sqrt{n/T}$ vs $\sqrt{\log n/T}$ (Ex 6.1).
  - Euclidean wins for $g=(G,0,\dots,0)$: $G\sqrt2$ vs $G\sqrt{\log n}$.
- **Primal-dual (Nemirovski-Yudin) form** (lec20 §7).
  - Four steps: mirror $\theta_t=\nabla\phi(x_t)$, dual step $\theta_{t+1}=\theta_t-hg_t$, inverse mirror $(\nabla\phi)^{-1}$, Bregman projection onto $\Omega$.
  - It equals the prox form, because the prox step's optimality condition is $\nabla\phi(x_{t+1})=\nabla\phi(x_t)-hg_t$, plus a normal-cone term when constrained.
  - The dual variable accumulates $\theta_t=\theta_0-h\sum_{s<t}g_s$.
  - For entropy, $\theta=\log x+1$, so an additive dual step becomes a multiplicative primal update.
  - The prox form needs no invertible $\nabla\phi$, which is one reason it became standard.
  - "The gradient is a covector" (lec20 §7.1) is the same bookkeeping as the Riesz map in function spaces ([[riesz-map-dual-space]]).
- **Conjugate view (taught directly; [[convex-conjugate-duality]]).** $(\nabla\phi)^{-1}=\nabla\phi^*$ by Fenchel-Young, $y\in\partial\phi(x)\iff x\in\partial\phi^*(y)$ (lec10 Thm 3.1 (26), p6). $D_\phi(x,y)$ is the Fenchel-Young gap of the pair $(x,\nabla\phi(y))$, and also the gradient-inequality gap of $\phi$ ([[convex-function-characterizations]]).
- **Quadratic mirror maps = preconditioning** (rec10 Ex 2.2). A symmetric Bregman divergence forces $\phi$ to be quadratic: differentiate the symmetry identity $2(\phi(x)-\phi(y))=(\nabla\phi(x)+\nabla\phi(y))^\top(x-y)$ in $x$, then in $y$, so $\nabla^2\phi$ is constant. Preconditioned GD $x_{t+1}=x_t-hHg_t$ is MD with $\phi=\frac12x^\top H^{-1}x$. AdaGrad, $x_{t+1,i}=x_{t,i}-hg_{t,i}/\sqrt{\delta+\sum_{s\le t}g_{s,i}^2}$, is MD with a quadratic geometry $G_t$ that changes every step ([[preconditioning]]). Newton is preconditioned GD with $P_t=\nabla^2f(x_t)$ ([[newton-local-convergence]]). The self-concordant local norm $\|g\|_{x,*}=\sqrt{g^\top[\nabla^2f(x)]^{-1}g}$ is the same dual-norm machinery with a point-dependent norm; the final review notes that "a similar phenomenon arises in self-concordance theory" (sources/6.7220/lec26-final-review.pdf#p19; [[self-concordance]]).
- **Bregman proximal gradient (at the notes' depth; lec21 §3-4).** For $F=f+r$: $x_{t+1}=\arg\min_x\{\langle\nabla f(x_t),x\rangle+r(x)+\frac1hD_\phi(x,x_t)\}$ (4). It covers four methods:
  - $(\frac12\|\cdot\|^2,\delta_\Omega)$: projected GD;
  - $(\phi,\delta_\Omega)$: MD;
  - $(\frac12\|\cdot\|^2,r)$: proximal gradient ([[proximal-gradient]]);
  - general $(\phi,r)$: BPG.

  The Bregman prox operator is $\mathrm{prox}^{D_\phi}_{hr}(v)=\arg\min_x\{hr(x)+D_\phi(x,v)\}$. Its analysis needs **relative smoothness**, the Bregman analogue of the descent lemma: $f(y)\le f(x)+\langle\nabla f(x),y-x\rangle+L_\phi D_\phi(y,x)$ (Def 4.1 (5)). Example (Remark 4.2): $x\log x-x$ is not Lipschitz-smooth near 0, but it is 1-smooth relative to $x\log x$ because the difference is linear. No convergence theorem is given in the course (there was no "BPG II"); the $O(L_\phi D_\phi(x^*,x_0)/T)$ rate (Bauschke-Bolte-Teboulle 2017; Lu-Freund-Nesterov 2018) is left as optional depth.
- **Bregman proximal point** (lec24 §3 (19)-(22)). $x_{t+1}=\arg\min_x\{f(x)+\frac1hD_\phi(x,x_t)\}$ has optimality $\frac1h(\nabla\phi(x_t)-\nabla\phi(x_{t+1}))\in T(x_{t+1})$. So $x_{t+1}\in(\nabla\phi+hT)^{-1}\nabla\phi(x_t)$, the Bregman resolvent, which the lecture calls "nonlinear preconditioning". $\phi=\frac12x^\top Px$ gives preconditioned PPM ([[pdhg-preconditioned-ppm]]); $\phi=\frac12\|x\|^2$ gives PPM ([[proximal-point-resolvent]]). MD is its linearised (forward) version (taught directly).
- **Stretch (cross-course).** 18.S995's sign-GD Polyak step $\eta=\frac{L(w)-L^\star}{\|g\|_1}$ (justified there by units only, sources/18.S995/optimization.pdf#p2) is the steepest-descent step for $\|\cdot\|_\infty$, where the gradient is measured in the dual norm $\ell_1$ (interpretation taught directly).

## Recognition

- A constraint set with non-Euclidean structure (simplex, spectrahedron, positive orthant) where Euclidean projection is expensive or awkward: MD with a matching mirror map.
- Subgradients that are bounded coordinatewise (in $\ell_\infty$) but large in $\ell_2$ (experts, losses in $[0,1]^n$): entropy.
- "Prove $\phi$ is $\mu$-strongly convex w.r.t. $\|\cdot\|$": Hessian quadratic form, or a Pinsker-type inequality on $D_\phi$.
- A multiplicative update $x\propto x\,e^{-h g}$: this is MD with entropy; analyse it with KL as the potential.
- Diagonal adaptive step sizes, or an $H^{-1}$-preconditioned step: MD with a quadratic $\phi$.
- A function whose Hessian blows up at the boundary but which is "$\phi$ plus linear": relative smoothness.

## Applications

- **KL is the Bregman divergence of negative entropy** [rec, official solution]: for $y\in\mathrm{relint}\Delta_n$, $\nabla_i\phi(y)=\log y_i+1$ and $\sum(x_i-y_i)=0$ (rec10 Ex 2.1(a), sources/6.7220/rec10-sol.pdf#p2; lec20 Ex 2.5).
- **Pinsker $\Rightarrow$ 1-strong convexity in $\ell_1$** [rec, official solution]: $\mathrm{KL}(x\|y)\ge\frac12\|x-y\|_1^2$ via the two-set reduction. With $A=\{x_i\ge y_i\}$, $\|x-y\|_1=2(\alpha-\beta)$; Jensen on $A$ and $A^c$ reduces to the binary case $\alpha\log\frac\alpha\beta+(1-\alpha)\log\frac{1-\alpha}{1-\beta}\ge2(\alpha-\beta)^2$, checked by differentiation (rec10 Ex 2.1(b)-(c), sources/6.7220/rec10-sol.pdf#p2, #p3; lec20 Ex 2.6). This is a new application for [[entropy-kl-mi]]: $\mathrm{KL}\ge2\,\mathrm{TV}^2$.
- **Entropy is 2-strongly convex in $\ell_2$ on the affine hull** [rec, official solution]: for $\sum v_i=0$, $v^\top\nabla^2\phi v=\sum v_i^2/x_i\ge\|v\|_1^2\ge2\|v\|_2^2$. The $\ell_1$ analysis ($L_\infty$, $\mu=1$) beats the $\ell_2$ analysis ($L_2$, $\mu=2$) (rec10 Ex 2.1(d)-(e), sources/6.7220/rec10-sol.pdf#p3).
- **Symmetric Bregman $\Rightarrow$ quadratic; preconditioning and AdaGrad as MD** [rec, official solution] (rec10 Ex 2.2, sources/6.7220/rec10-sol.pdf#p3, #p4).
- **Rate proof** [exam review: "prove mirror descent"] (lec20 Thm 5.6, p4-p5; lec21 Thm 1.2, p1; sources/6.7220/lec26-final-review.pdf#p7, #p18, #p19).
- **Experts and when Euclidean wins** (lec20 Ex 6.1, p6; lec21 Ex 1.8, p2-p3).
- **Primal-dual examples: Euclidean and simplex/KL** [exam review] (lec20 §7.4-7.5, p7; sources/6.7220/lec26-final-review.pdf#p20).
- **Bregman proximal point step** [exam review: "compute the Bregman proximal point step of some problem"] (lec24 p3-p4; sources/6.7220/lec26-final-review.pdf#p7).
- **Dual norms** [rec]: $(\ell_1)^*=\ell_\infty$, $(\ell_2)^*=\ell_2$, $(\ell_p)^*=\ell_q$; Lipschitz iff dual-norm-bounded subgradients (sources/6.7220/rec10-mirror-descent.pdf#p1, #p2; lec21 Ex 1.4-1.5, Lemma 1.7).

Note (errata): lec20 p1 writes "$\Omega\subseteq\mathbb R$" (missing $n$) and "$O(L2D/\sqrt T)$" for $O(L_2D/\sqrt T)$. lec20 Def 2.3 reads "he Bregman divergence". lec20 Def 2.1 asks $\phi$ to be $C^1$ on $\Omega$, but negative entropy is not differentiable on $\partial\Delta_n$; it works because EG iterates stay in the relative interior (Legendre-type mirror maps). rec10 Ex 2.1(e) says "use parts (b) and (c)" but the comparison needs (c) and (d); rec10-sol shifts the labels the same way. rec10 is dated April 10, but it follows rec09 (April 18). lec21 §1 repeats lec20 §5-7 nearly verbatim; cite lec20 first.

## Facets

- statement
- derivation
- recognition
- applications
- mirror-map-strong-convexity-in-norm
- bregman-nonsymmetric
- three-point-identity
- kl-as-bregman
- pinsker-l1-strong-convexity
- entropy-l2-affine-hull
- md-as-bregman-prox-step
- exponentiated-gradient
- dual-norm-cauchy-schwarz
- lipschitz-equals-dual-norm-bound
- md-rate-proof
- young-absorption
- norm-diameter-duality
- simplex-log-n-vs-sqrt2
- experts-gain
- when-euclidean-wins
- primal-dual-four-step
- dual-accumulates-gradients
- prox-dual-equivalence
- symmetric-bregman-is-quadratic
- preconditioning-as-md
- adagrad-changing-geometry
- bregman-proximal-gradient
- special-cases-table
- relative-smoothness
- bregman-proximal-point
- gradient-is-a-covector

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
