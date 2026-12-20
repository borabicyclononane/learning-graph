---
id: convex-conjugate-duality
title: Convex conjugates: biconjugate, Fenchel-Young, Fenchel-Rockafellar, polar and dual cones
areas: [6.7220]
prereqs: [convex-separation-farkas, convexity-calculus]
confusable: [value-function-perturbation]
shares_idea: [variational-representation-logz, exponential-family, moment-matching, sdp-relaxation, proximal-point-resolvent, mirror-descent-bregman, pdhg-preconditioned-ppm, subdifferential-calculus, subgradient-method]
sources: [sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p2, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p3, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p4, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p5, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p6, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p7, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p8, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p5, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p6, sources/6.7220/lec12-midterm-review.pdf#p27, sources/6.7220/lec12-midterm-review.pdf#p28, sources/6.7220/lec12-midterm-review.pdf#p29, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p4, sources/6.7220/lec15-conic-optimization-and-gradient-descent.pdf#p2, sources/6.7220/rec05.pdf#p1, sources/6.7220/rec05.pdf#p2, sources/6.7220/rec05.pdf#p5, sources/6.7220/rec05-sol.pdf#p1, sources/6.7220/rec05-sol.pdf#p2, sources/6.7220/pset3-sol.pdf#p4, sources/6.7220/pset3-sol.pdf#p5, sources/6.7220/pset3-sol.pdf#p6, sources/6.7220/pset3-sol.pdf#p7, sources/6.7220/pset5-sol.pdf#p1, sources/6.7220/pset5-sol.pdf#p2, sources/6.7220/pset5-sol.pdf#p3, sources/6.7220/pset5-sol.pdf#p4, sources/6.7220/pset5-sol.pdf#p5, sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p2, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p4, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p6, sources/6.7220/rec11-sol.pdf#p3]
---

## Statement

The move: **replace a function by its affine minorants.** Compute the conjugate
$$f^*(y)=\sup_x\{y^\top x-f(x)\}$$
(the height at which the supporting hyperplane of $\mathrm{epi}f$ with normal $(y,-1)$ sits), then use: $f^{**}=f$ for proper closed convex $f$ (and $f^{**}=\mathrm{cl}\,\mathrm{conv}f$ in general); the Fenchel-Young equality to turn optimality into conjugate pairs; and Fenchel-Rockafellar to dualize $\min_wF(w)+G(Aw)$. At the level of sets the same encode/decode move is the polar (or dual) cone.

Recall-ready statements (lec09 Def 3.1, 3.4, Prop 3.5, 3.7, Thm 3.8, 3.10, 3.12; lec10 Thm 3.1; pset3 P2):
- **Proper**: never $-\infty$, not identically $+\infty$. **Closed**: $\mathrm{epi}f$ closed (equivalently lower semicontinuous).
- **$f^*$ is closed convex for every $f$** (a supremum of affine functions of $y$).
- **Weak duality** $f^{**}\le f$ for every $f$. **Biconjugate theorem**: $f^{**}=f$ for proper closed convex $f$. **Envelope**: for proper $f$, $f^{**}$ is the largest closed convex minorant, $\mathrm{epi}f^{**}=\mathrm{cl}\,\mathrm{conv}\,\mathrm{epi}f$.
- **Fenchel-Young**:
$$\boxed{f(x)+f^*(y)\ge y^\top x\ \ \forall x,y,\qquad f(x)+f^*(y)=y^\top x\iff y\in\partial f(x)\iff x\in\partial f^*(y)}$$
(the first $\iff$ for proper convex $f$, the second needs $f$ closed).
- **Fenchel-Rockafellar**: the dual of $p^*=\min_w\{F(w)+G(Aw)\}$ is $d^*=\sup_\alpha\{-F^*(-A^\top\alpha)-G^*(\alpha)\}$.
- **Polar and dual cones**: $K^\circ=\{y:\langle y,d\rangle\le0\ \forall d\in K\}$, $K^*=\{y:\langle x,y\rangle\ge0\ \forall x\in K\}=-K^\circ$; bipolar $K^{\circ\circ}=K$ for closed convex cones. (The conjugate of the indicator of a cone is the indicator of its polar, taught directly.)

Read it as: $f^*$ lists every affine test $y^\top x-s\le f(x)$ that $f$ passes; $f^{**}$ is everything that passes all of them. For a closed convex $f$ no impostor passes, so nothing is lost. Fenchel-Young is the subgradient inequality rearranged: equality holds exactly when the test with slope $y$ touches $f$ at $x$.

## Why it works

1. **Two definitions agree** (lec09 (1)-(2), Ex 3.3). Pushing $(y,-1)$ as far as possible over $\mathrm{epi}f$: $\sup_{(x,t)\in\mathrm{epi}f}\{y^\top x-t\}=\sup_x\{y^\top x-f(x)\}$, since for fixed $x$ the best $t$ is $f(x)$. When finite, $\{(x,t):y^\top x-t=f^*(y)\}$ is the supporting hyperplane, i.e. $x\mapsto y^\top x-f^*(y)$ is the tightest affine minorant with slope $y$.
2. **$f^*$ closed convex** (Prop 3.5, Ex 3.6): for each $x$, $y\mapsto y^\top x-f(x)$ is affine; a supremum of affine functions is convex, and its epigraph is an intersection of closed halfspaces ([[convexity-calculus]]).
3. **Decoding gives weak duality** (lec09 (3)-(6)). $g$ passes all tests in $\mathrm{epi}f^*$ iff $y^\top x-s\le g(x)$ for all $(y,s)$ with $f^*(y)\le s$ iff $\sup_y\{y^\top x-f^*(y)\}\le g(x)$ iff $f^{**}\le g$. $f$ passes its own tests, so $f^{**}\le f$ (Prop 3.7).
4. **Strong duality by separation in $\mathbb R^{n+1}$** (Thm 3.8). Suppose $(x_0,t_0)\in\mathrm{epi}f^{**}\setminus\mathrm{epi}f$. Strongly separate it from the nonempty closed convex $\mathrm{epi}f$ ([[convex-separation-farkas]]): $\sup_{(x,t)\in\mathrm{epi}f}\{q^\top x+\alpha t\}<q^\top x_0+\alpha t_0$. Then $\alpha\le0$ (else $t\to\infty$ makes the left side $+\infty$).
   - $\alpha<0$ (non-vertical): rescale to $\alpha=-1$; the left side is $f^*(q)$, so $f^*(q)<q^\top x_0-t_0$. But $f^{**}(x_0)\le t_0$ means $x_0^\top y-f^*(y)\le t_0$ for all $y$, in particular $f^*(q)\ge q^\top x_0-t_0$. Contradiction.
   - $\alpha=0$ (vertical): $c:=\sup_{x\in\mathrm{dom}f}q^\top x<q^\top x_0$. With $M:=\inf_{x\in\mathrm{dom}f}f(x)$, which the notes take $>-\infty$ "since $f$ is proper", $f^*(\lambda q)\le\lambda c-M$ for $\lambda\ge0$, so $f^{**}(x_0)\ge\sup_{\lambda\ge0}\{\lambda(q^\top x_0-c)+M\}=+\infty$. Contradiction.
5. **Fenchel-Young** (lec09 Thm 3.10). Inequality: $f^*(y)\ge y^\top x-f(x)$ by definition. Equality case: $y\in\partial f(x)\iff f(z)\ge f(x)+y^\top(z-x)\ \forall z\iff y^\top x-f(x)\ge y^\top z-f(z)\ \forall z\iff y^\top x-f(x)=f^*(y)$. For closed $f$, apply the same to $f^*$ and use $f^{**}=f$ to get $x\in\partial f^*(y)$ (lec10 Ex 3.2 asks why closedness is needed: without it $f^{**}\ne f$ and the symmetric statement is about $f^{**}$).
6. **Fenchel-Rockafellar** (pset3 P2 Part 2). Split $u=Aw$ and dualize the coupling: $q(\alpha)=\inf_{w,u}\{F(w)+G(u)+\alpha^\top(Aw-u)\}=\inf_w\{F(w)+(A^\top\alpha)^\top w\}+\inf_u\{G(u)-\alpha^\top u\}=-F^*(-A^\top\alpha)-G^*(\alpha)$.
7. **Subgradient basics** (lec09 §3.2, lec10 §3.1). $\partial f(x_0)=\{\lambda:f(x)\ge f(x_0)+\lambda^\top(x-x_0)\ \forall x\}$. It equals $\{\nabla f(x_0)\}$ where $f$ is differentiable, and is nonempty, convex and compact at interior points of $\mathrm{dom}f$ (stated). Only the boundary of the domain misbehaves (e.g. $\partial\delta_{[0,1]}(0)=(-\infty,0]$, lec18 Ex 1.6).

## Variants and scaling up

- **Standard pairs** (from the notes and psets):
  - $e^x\leftrightarrow y\log y-y$ on $y\ge0$ ($0$ at $y=0$, $+\infty$ for $y<0$); $\mathrm{dom}f^*$ is the range of slopes $(0,\infty)$ plus its limit $0$, where the sup is approached but not attained (lec09 Ex 3.9).
  - $-\log x\leftrightarrow-1-\log(-y)$ on $y<0$ (rec05 Ex 0.1(a)).
  - $\frac12\|w\|^2$ is self-conjugate; an unpenalized coordinate $b$ forces its dual variable to be $0$; hinge $\max(0,1-t)\leftrightarrow s$ on $[-1,0]$ (pset3 P2 Part 1).
  - Not in the notes (taught directly; optional depth: Boyd-Vandenberghe §3.3): indicator $\delta_C\leftrightarrow$ support function $\sigma_C(y)=\sup_{x\in C}y^\top x$; a norm $\|\cdot\|\leftrightarrow$ indicator of the dual-norm unit ball (if $\|y\|_*\le1$ then $y^\top x\le\|x\|$, sup $0$ at $x=0$; otherwise some $x$ has $y^\top x>\|x\|$ and scaling it sends the sup to $\infty$); $\frac12x^\top Qx\leftrightarrow\frac12y^\top Q^{-1}y$ for $Q\succ0$ (maximizer $x=Q^{-1}y$); $\delta_K\leftrightarrow\delta_{K^\circ}$ for a cone $K$.
- **Calculus** (pset3 P2): scaling $(\alpha g)^*(s)=\alpha g^*(s/\alpha)$ for $\alpha>0$; separable sums conjugate term by term; $\big(g(\cdot)+c\big)^*=g^*-c$ and shifts become linear terms (taught directly).
- **Nonconvex $f$**: $f^{**}=\mathrm{cl}\,\mathrm{conv}f$, and minimizing a closed $f$ (when a minimizer exists) is the same as minimizing $f^{**}$ (lec09 Ex 3.14).
- **Gradients are inverse maps** (taught directly, from Fenchel-Young): for closed proper convex $f$, $y\in\partial f(x)\iff x\in\partial f^*(y)$, so for smooth strictly convex Legendre-type $f$, $\nabla f^*=(\nabla f)^{-1}$. This is the inverse mirror map of mirror descent ([[mirror-descent-bregman]]) and the natural ↔ mean parameter map of exponential families (below). The notes mention the Legendre transform only as a remark (lec10 Remark 3.3).
- **Fenchel-Young gap** $\Delta_f(x,y)=f(x)+f^*(y)-y^\top x\ge0$: a loss-function framework (lec09 Remark 3.11) and, for the value function, exactly the duality gap ([[value-function-perturbation]]).
- **Saddle form for splitting methods** (lec23 (16)-(20)): since $g=g^{**}$, $\min_xf(x)+g(Ax)=\min_x\max_\lambda\{f(x)+\langle\lambda,Ax\rangle-g^*(\lambda)\}$; PDHG alternates prox steps on $f$ and $g^*$ ([[pdhg-preconditioned-ppm]]). For LP, $g=\delta_{\{b\}}$ gives $g^*(\lambda)=b^\top\lambda$ (lec23 (36)).
- **Moreau envelope and decomposition** (taught directly; optional depth: Parikh-Boyd §2.5): $M_{hf}=f\,\square\,\frac1{2h}\|\cdot\|^2$ (infimal convolution), so $(M_{hf})^*=f^*+\frac h2\|\cdot\|^2$; and $v=\mathrm{prox}_{hf}(v)+h\,\mathrm{prox}_{h^{-1}f^*}(v/h)$ ([[proximal-point-resolvent]]).
- **The value function**: $d^*=\phi^{**}(0)$ is this move applied to $\phi(b)=\inf\{f:g\le b\}$ ([[value-function-perturbation]]). Conic duality uses $K^*$ ([[sdp-relaxation]]).
- **Cross-course (6.7810; derived, not in the 6.7220 notes)**: $\log Z(\theta)=\max_q\{\mathbb E_q[\theta^\top\phi]+H(q)\}$ says the log-partition $A(\theta)$ and the negative entropy (as a function of the mean parameters) are conjugate; $\nabla A$ and $\nabla A^*$ are inverse maps between natural and mean parameters by the Fenchel-Young equality, which is why moment matching is the MLE ([[variational-representation-logz]], [[exponential-family]], [[moment-matching]]).

## Recognition

- A sup of linear functions over a set, a max-type loss, or a function defined by an optimization in another variable: it is (or contains) a conjugate or a support function; compute $f^*$ by maximizing in $x$.
- "Derive the dual of $\min F(w)+G(Aw)$" (SVM, lasso, LP in PDHG form, TV denoising): Fenchel-Rockafellar, with all hidden constraints made explicit from $\mathrm{dom}F^*$, $\mathrm{dom}G^*$.
- An optimality condition to rewrite as a conjugate pair ($y\in\partial f(x)$, or $x=\nabla f^*(y)$): Fenchel-Young equality.
- "Is this nonconvex problem secretly convex?" / "what is its convex relaxation?": the biconjugate (closed convex envelope).
- Subgradients of a support function: $\partial\sigma_S(x)=\arg\max_{y\in S}\langle x,y\rangle$.

## Applications

- **$e^x$ and its conjugate, both ways** (lec09 Ex 3.9, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p5, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p6): $f^*(y)=y\log y-y$, and $f^{**}(x)=\sup_{y\ge0}\{xy-y\log y+y\}$ at $y=e^x$ gives $e^x$. [rec] rec05 Ex 0.1(b) (official solution) adds why $y=0$ is approached, not attained (sources/6.7220/rec05-sol.pdf#p1, sources/6.7220/rec05-sol.pdf#p2).
- **[rec] $-\log x$** (rec05 Ex 0.1(a), official solution): $f^*(y)=-1-\log(-y)$ on $y<0$ (sources/6.7220/rec05-sol.pdf#p1).
- **Nonconvex envelope** (lec09 Ex 3.14): $f=(|x|-1)^2-\frac12$ has $f^{**}$ flat ($=-\frac12$) on $[-1,1]$ and equal to $f$ outside (sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p7, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p8).
- **[pset] pset3 P2 Part 1, conjugate building blocks** (official solution): $\frac12\|w\|^2$ self-conjugate; $f(w,b)=\frac12\|w\|^2$ gives $f^*=\frac12\|v_w\|^2$ if $v_b=0$, else $+\infty$; hinge $h^*(s)=s$ on $[-1,0]$; scaling rule; $C\cdot$hinge $\leftrightarrow s$ on $[-C,0]$; separable sums (sources/6.7220/pset3-sol.pdf#p4, sources/6.7220/pset3-sol.pdf#p5).
- **[pset] pset3 P2 Parts 2-3, SVM dual via Fenchel-Rockafellar** (official solution): with $F(w,b)=\frac12\|w\|^2$, $G(z)=C\sum\max(0,1-z_i)$, $A=\mathrm{diag}(y)[X\ \mathbf 1]$: $\max_\alpha-\frac12\|X^\top\mathrm{diag}(y)\alpha\|^2-\sum_i\alpha_i$ s.t. $y^\top\alpha=0$, $-C\le\alpha_i\le0$; the hidden constraints come from $\mathrm{dom}F^*$ and $\mathrm{dom}G^*$ (sources/6.7220/pset3-sol.pdf#p6, sources/6.7220/pset3-sol.pdf#p7).
- **[pset] pset5 P1, support function** (official solution): $f(x)=\max_{y\in S}\langle x,y\rangle$ over $S=\{y_1^2+y_2^2/3\le1,\ y_1\ge\frac12\}$ is convex and positively homogeneous; $\partial f(x)=\arg\max_{y\in S}\langle x,y\rangle$, with the hard inclusion by separation; explicit cases (a single point on the ellipse arc, a single point on the flat edge, the whole edge when $x_2=0,x_1<0$, all of $S$ at $0$) (sources/6.7220/pset5-sol.pdf#p1, sources/6.7220/pset5-sol.pdf#p2, sources/6.7220/pset5-sol.pdf#p3, sources/6.7220/pset5-sol.pdf#p4, sources/6.7220/pset5-sol.pdf#p5). This is $\sigma_S=\delta_S^*$ and $\partial\sigma_S(x)=\{y\in S:\sigma_S(x)=\langle x,y\rangle\}$ by Fenchel-Young.
- **Polarity as tests; dual cone; PSD cone self-dual** via $v^\top Mv=\langle M,vv^\top\rangle$ (lec09 §2, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p2, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p3; lec14 Def 2.10, Prop 2.11, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p4; lec15, sources/6.7220/lec15-conic-optimization-and-gradient-descent.pdf#p2).
- **Subgradient basics and Fenchel-Young** (lec09 §3.2, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p6, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p7; lec10 §3.1, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p5, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p6); indicator subdifferential (sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p2; [[subgradient-method]], [[subdifferential-calculus]]).
- **Saddle form and PDLP** (lec23 (16)-(20), (36)-(40), sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p4, sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p6); [rec] rec11 Ex 2.1(a) (official solution): $M_{hf}(v)=c^\top v-\frac h2\|c\|^2$ for $f=c^\top x$ and $\nabla M_{hf}=\frac1h(v-\mathrm{prox}_{hf}(v))$ (sources/6.7220/rec11-sol.pdf#p3).
- Review slides on conjugacy and the biconjugate (sources/6.7220/lec12-midterm-review.pdf#p27, sources/6.7220/lec12-midterm-review.pdf#p28, sources/6.7220/lec12-midterm-review.pdf#p29); rec05 recap and exercises (sources/6.7220/rec05.pdf#p1, sources/6.7220/rec05.pdf#p2, sources/6.7220/rec05.pdf#p5).
- Good derive-it prompts from the notes: lec09 Ex 3.3 (two definitions agree), Ex 3.6 ($f^*$ closed convex), Ex 3.13 (biconjugate theorem from Thm 3.12), lec10 Ex 3.2 (why closedness for the second $\iff$).

Note (errata): pset3-sol P2 Part 1(b) writes "If $b\ne0$, driving $v_b$ to $\pm\infty$"; it should read "if $v_b\ne0$, drive $b\to\pm\infty$". lec09 Thm 3.8's vertical case uses $M=\inf_{\mathrm{dom}f}f>-\infty$ "since $f$ is proper"; properness does not give this ($f(x)=x$). The standard fix (optional depth: Rockafellar Thm 12.2 / Bertsekas) uses a non-vertical affine minorant $a^\top x-\beta\le f$ (which exists by the non-vertical case applied to a point below the epigraph) in place of the constant $M$, giving $f^*(a+\lambda q)\le\lambda c+\beta$ and the same blow-up. lec09 Prop 3.5 is titled "Proper Closed Convex $f^*$" but states only closed convex (properness of $f^*$ needs $f$ proper with an affine minorant).

## Facets

- statement
- derivation
- recognition
- applications
- conjugate-as-supporting-hyperplane
- conjugate-closed-convex-always
- proper-closed-definitions
- extended-real-domain
- weak-duality-fstarstar-le-f
- biconjugate-separation-proof
- biconjugate-is-closed-convex-envelope
- fenchel-young-inequality
- fenchel-young-equality-subgradient
- subgradient-basics
- standard-conjugate-pairs
- conjugate-calculus
- fenchel-rockafellar-dual
- support-function-subdifferential
- polar-bipolar-as-tests
- dual-cone-vs-polar-cone
- legendre-transform
- fenchel-young-gap
- saddle-form-via-g-star

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
