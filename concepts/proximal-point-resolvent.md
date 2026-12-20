---
id: proximal-point-resolvent
title: Proximal point = resolvent = backward (implicit) step
areas: [6.7220]
prereqs: [subgradient-method, descent-lemma-rate-hierarchy, subdifferential-calculus]
confusable: [proximal-gradient, subgradient-method, mirror-descent-bregman]
shares_idea: [ode-stability-regions-stiffness, pseudo-transient-continuation, gd-quadratic-stability, discrete-laplacian-spectrum, tikhonov-regularization, tangent-normal-cone-optimality, convex-function-characterizations, convex-conjugate-duality, langevin-discretization, data-augmentation-chains]
sources: [sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p1, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p2, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p3, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p4, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p1, sources/6.7220/rec11.pdf#p1, sources/6.7220/rec11.pdf#p2, sources/6.7220/rec11.pdf#p3, sources/6.7220/rec11-sol.pdf#p3, sources/6.7220/rec11-sol.pdf#p4, sources/6.7220/lec26-final-review.pdf#p7, sources/6.7220/lec26-final-review.pdf#p8, sources/6.7220/lec26-final-review.pdf#p21, sources/6.7220/lec26-final-review.pdf#p22, sources/6.7220/lec26-final-review.pdf#p25, sources/6.7220/lec16-geometric-hierarchy-for-gradient-descent-and-projected-gradient-descent.pdf#p3, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p5, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p6, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p7, sources/18.303/Lecture21.pdf#p1]
---

## Statement

The move: to minimize $f$ (or, more generally, to solve $0\in T(z)$), **replace the explicit step by the implicit one**: take the (sub)gradient at the unknown next point, $x_{t+1}=x_t-h\nabla f(x_{t+1})$. Computing it means inverting $I+h\partial f$, i.e. solving one strongly convex subproblem. Analyse the step in whichever of three equivalent readings is convenient: a look-ahead (sub)gradient step, a resolvent (backward) step that is stable for every $h$, or plain gradient descent on the $\frac1h$-smooth Moreau envelope. Then read practical algorithms (proximal gradient, augmented Lagrangian, ADMM, PDHG) as cheap approximations or reparametrizations of this one step.

Core statements ($f:\mathbb R^n\to\mathbb R\cup\{+\infty\}$ proper, closed, convex; $h>0$):
- **PPM and prox (L22 (2)-(4)).** $x_{t+1}=\arg\min_x f(x)+\frac1{2h}\|x-x_t\|^2=\mathrm{prox}_{hf}(x_t)$, unique because the objective is strongly convex.
- **Look-ahead step (L22 (5)-(6), (9)).** $0\in\partial f(x_{t+1})+\frac1h(x_{t+1}-x_t)$, i.e. $x_{t+1}=x_t-hg_{t+1}$ with $g_{t+1}\in\partial f(x_{t+1})$.
- **Resolvent (L22 (7)-(10); L24 (2)).** $x_t\in(I+h\partial f)(x_{t+1})$, so $\mathrm{prox}_{hf}=(I+h\partial f)^{-1}$, the resolvent of $\partial f$. For a maximal monotone $T$: $z_{t+1}=J_{hT}(z_t)=(I+hT)^{-1}(z_t)\iff\frac{z_t-z_{t+1}}h\in T(z_{t+1})$, and zeros of $T$ are the fixed points $z=J_{hT}(z)$.
- **Moreau envelope (Def 1.2, Thm 1.3).** $M_{hf}(v):=\min_x f(x)+\frac1{2h}\|x-v\|^2$ is finite, convex, $M_{hf}\le f$, $\frac1h$-smooth, and $\nabla M_{hf}(v)=\frac1h(v-\mathrm{prox}_{hf}(v))$ (12).
- **Prop 1.4.** $\arg\min M_{hf}=\arg\min f$ and $\min M_{hf}=\min f$.
- **Thm 1.6.** $M_{hf}(x_T)-f^*\le\frac{2\|x_0-x^*\|^2}{hT}$ (14) and $f(x_{T+1})-f^*\le\frac{2\|x_0-x^*\|^2}{hT}$ (15), with no smoothness assumption on $f$.

$$\boxed{x_{t+1}=\mathrm{prox}_{hf}(x_t)=(I+h\partial f)^{-1}(x_t)=x_t-h\nabla M_{hf}(x_t)}\qquad(\text{L22 (8), (13)})$$

Read it as: one object, three faces. Implicit on $f$ (backward Euler on the gradient flow $\dot x=-\nabla f(x)$), explicit on $M_{hf}$ (gradient descent with step $h$ exactly matched to $M_{hf}$'s smoothness $1/h$, hence stable for every $h$). The price is the oracle: each step is a full regularized minimization, which as $h\to\infty$ is the original problem.

## Why it works

**1. Optimality of the subproblem.** $\phi(x)=f(x)+\frac1{2h}\|x-x_t\|^2$ is $\frac1h$-strongly convex, so it has exactly one minimizer, characterized by $0\in\partial f(x_{t+1})+\frac1h(x_{t+1}-x_t)$ (L22 (9); the sum rule for $\partial$ is fine since the quadratic is finite everywhere). Multiply by $h$ and move $x_t$: $x_t\in x_{t+1}+h\,\partial f(x_{t+1})=(I+h\partial f)(x_{t+1})$ (10). Existence and uniqueness for every $x_t$ is exactly the statement that $(I+h\partial f)^{-1}$ is single-valued and defined everywhere; this answers L22 Exercise 1.1.

**2. Envelope gradient (proof of Thm 1.3; the notes state it without proof, filled in here, taught directly).** Fix $v$, let $p=\mathrm{prox}_{hf}(v)$, so $M_{hf}(v)=f(p)+\frac1{2h}\|p-v\|^2$. For any $w$, using $p$ as a (suboptimal) candidate in the definition of $M_{hf}(w)$:
$$M_{hf}(w)\le f(p)+\tfrac1{2h}\|p-w\|^2=M_{hf}(v)+\big\langle\tfrac1h(v-p),\,w-v\big\rangle+\tfrac1{2h}\|w-v\|^2 .$$
(Expand $\|p-w\|^2=\|p-v\|^2+2\langle v-p,w-v\rangle+\|w-v\|^2$.) So at every $v$ the convex function $M_{hf}$ (a partial minimization of the jointly convex $f(x)+\frac1{2h}\|x-v\|^2$) has a quadratic upper model with slope $s=\frac1h(v-p)$. Any subgradient $g$ of $M_{hf}$ at $v$ then satisfies $\langle g-s,w-v\rangle\le\frac1{2h}\|w-v\|^2$ for all $w$; taking $w=v+\epsilon(g-s)$, $\epsilon\to0^+$, forces $g=s$. So $M_{hf}$ is differentiable with $\nabla M_{hf}(v)=\frac1h(v-\mathrm{prox}_{hf}(v))$, which is (12). The Lipschitz constant $\frac1h$ follows from step 4 ($I-\mathrm{prox}_{hf}$ is firmly nonexpansive, hence 1-Lipschitz). $M_{hf}\le f$: take $x=v$ in the definition.

**3. Same minimizers (Prop 1.4; L22 Exercise 1.5, filled in).** $M_{hf}\le f$ gives $\min M_{hf}\le f^*$. Conversely $M_{hf}(v)=f(p)+\frac1{2h}\|p-v\|^2\ge f(p)\ge f^*$, so $\min M_{hf}=f^*$. If $M_{hf}(v)=f^*$, both inequalities are tight: $f(p)=f^*$ and $p=v$, so $v$ minimizes $f$. If $v$ minimizes $f$, then $M_{hf}(v)\le f(v)=f^*$, so $v$ minimizes $M_{hf}$. In particular the fixed points of $\mathrm{prox}_{hf}$ ($\nabla M_{hf}(v)=0$) are exactly the minimizers of $f$ (rec11 optional exercise: $x^\star=\mathrm{prox}_{hf}(x^\star)\iff0\in\partial f(x^\star)$).

**4. Firm nonexpansiveness (rec11 "key facts"; proof filled in, taught directly).** Let $p=J(u)$, $q=J(v)$ for $J=(I+hT)^{-1}$, $T$ monotone: $u=p+ha$, $v=q+hb$ with $a\in Tp$, $b\in Tq$. Then
$$\langle u-v,p-q\rangle=\|p-q\|^2+h\langle a-b,p-q\rangle\ge\|p-q\|^2 .$$
So $\|J(u)-J(v)\|^2\le\langle u-v,J(u)-J(v)\rangle$; by Cauchy-Schwarz $J$ is 1-Lipschitz whatever $h$ is: this is the unconditional stability. The same computation with the roles swapped shows $I-J$ is firmly nonexpansive too. Monotonicity of $\partial f$ for convex $f$ is the "monotone gradient" characterization of convexity (L03 p5-p7: $\langle\nabla f(x)-\nabla f(y),x-y\rangle\ge0$), the prototype monotone operator.

**5. Rate (Thm 1.6).** $M_{hf}$ is convex and $L$-smooth with $L=\frac1h$, and (13) says PPM is GD on it with step $h=1/L$. Lec16 Thm 2.1 ($f(x_T)-f^*\le\frac{2L\|x_0-x^*\|^2}T$, L16 (11)) applied to $M_{hf}$, with $\min M_{hf}=f^*$ by step 3, gives (14). Then $M_{hf}(x_T)=f(x_{T+1})+\frac1{2h}\|x_{T+1}-x_T\|^2\ge f(x_{T+1})$ gives (15).

**6. Why this does not contradict the $O(1/\sqrt T)$ lower bound (Remark 1.7).** The barrier is for first-order oracles of $f$ (subgradients of $f$). PPM queries a proximal oracle, which returns information about a transformed function; it is strictly stronger. Letting $h\to\infty$ makes the rate arbitrarily fast and the subproblem arbitrarily close to the original problem: PPM is "a conceptual framework rather than a practical algorithm" (L22 p4).

**7. General maximal monotone $T$ (taught directly; the notes only name "maximal monotone", L24 p1).** $T$ is monotone if $\langle u-v,x-y\rangle\ge0$ for $u\in Tx$, $v\in Ty$, maximal if its graph is not properly contained in the graph of another monotone operator. Minty's theorem (stated, not proved): $T$ maximal monotone $\iff$ $J_{hT}$ is defined on all of $\mathbb R^n$. Convergence of PPM whenever a zero $z^*$ exists: firm nonexpansiveness with the fixed point $z^*$ gives $\|z_{t+1}-z^*\|^2\le\|z_t-z^*\|^2-\|z_t-z_{t+1}\|^2$. So the distances decrease (Fejér monotone), $\sum_t\|z_t-z_{t+1}\|^2<\infty$, the residual $\frac1h(z_t-z_{t+1})\in T(z_{t+1})$ tends to 0, a cluster point is a zero by closedness of the graph, and Fejér monotonicity upgrades the cluster point to the limit.

## Variants and scaling up

- **Two rate proofs, two constants.** lec22 bounds the last iterate, $2\|x_0-x^*\|^2/(hT)$, through the envelope; rec11 telescopes firm nonexpansiveness and bounds the average $\bar x_T=\frac1T\sum_{t=1}^Tx_t$: $f(\bar x_T)-f^*\le\frac{\|x_0-x^*\|^2}{2hT}$ (rec11 p2). The sharper constant also holds for the last iterate, since PPM is [[proximal-gradient]] with $f\equiv0$ and that analysis gives $\frac{\|x_0-x^*\|^2}{2hT}$ with monotone decrease (taught directly).
- **Operator form and the family tree.** Applied to $T=\partial f$ (primal), to $-\partial d$ (the dual: augmented Lagrangian, then ADMM as its splitting, [[augmented-lagrangian-admm]]), and to the saddle operator $[\partial_xL;-\partial_yL]$ (primal-dual: the PPM min-max step, then Arrow-Hurwicz as its splitting) (L24 p1 Fig 1; FR p25). "Almost every first-order type method is a variant of PPM that makes PPM practical through approximation or exploiting special structures" (L22 p4).
- **Approximations.** Linearize the smooth part: [[proximal-gradient]] (L22 §2). Split the variables: ADMM, Arrow-Hurwicz. Change the metric $\frac1hI\to P$: preconditioned PPM and [[pdhg-preconditioned-ppm]]. Nonlinear metric: Bregman PPM, $x_{t+1}\in(\nabla\phi+hT)^{-1}\nabla\phi(x_t)$ (L24 (19)-(22); [[mirror-descent-bregman]]).
- **Newton on the prox subproblem (taught directly).** One Newton step on $\min_x f(x)+\frac1{2h}\|x-x_t\|^2$ from $x_t$ is $(\nabla^2f(x_t)+\frac1hI)\Delta=-\nabla f(x_t)$: Levenberg-Marquardt / regularized Newton, and, for $F=\nabla f$, exactly the pseudo-transient continuation step $(\delta^{-1}I+F'(x))s=-F(x)$ with $\delta=h$. It tends to a gradient step of length $h$ as $h\to0$ and to Newton as $h\to\infty$ ([[pseudo-transient-continuation]], [[newton-local-convergence]]).
- **Iterated Tikhonov (taught directly).** PPM on $\frac12\|Ax-b\|^2$: $x_{t+1}=(A^\top A+\frac1hI)^{-1}(A^\top b+\frac1hx_t)$, each step a Tikhonov solve centred at the previous iterate ([[tikhonov-regularization]]).
- **Envelope via conjugacy (taught directly).** $M_{hf}=f\,\square\,\frac1{2h}\|\cdot\|^2$ (infimal convolution), so $(M_{hf})^*=f^*+\frac h2\|\cdot\|^2$, which is $h$-strongly convex; strong convexity of the conjugate is equivalent to $\frac1h$-smoothness of the function. This is the slick route to Thm 1.3 ([[convex-conjugate-duality]]).
- **Stretch: sampling analogues (taught directly).** JKO is PPM for the KL objective in the $W_2$ metric, the backward counterpart of ULA's forward step ([[langevin-discretization]]); MYULA runs ULA on a Moreau envelope for nonsmooth log-concave targets (Durmus-Moulines-Pereyra, SIAM J. Imaging Sci. 2018). The proximal sampler's restricted Gaussian oracle, density $\propto\exp(-f(x)-\|x-y\|^2/2h)$, is the Gibbs measure of the prox objective, with PPM as its zero-noise limit (6.7720 lec18 p5, see [[data-augmentation-chains]]).

## Recognition

- "The gradient at the unknown next point", "implicit", "backward step", "resolvent", "$(I+hT)^{-1}$".
- "Stable for any step size" or "converges for every $h>0$": an implicit step on a monotone operator.
- A nonsmooth convex problem where each regularized subproblem $\min f+\frac1{2h}\|\cdot-v\|^2$ is solvable in closed form or cheaply.
- "Trade one hard problem for a sequence of strongly convex subproblems" (rec11 p1).
- An exam asks to "show this algorithm is the proximal point method in disguise" (FR p7): write its update as $P(z_t-z_{t+1})\in T(z_{t+1})$ for some monotone $T$ and some $P\succ0$.
- A stiff gradient flow, or a heat-type semi-discretization, where explicit steps are capped by the largest eigenvalue: backward Euler is PPM.

## Applications

- **Three readings of one step** (look-ahead step, resolvent, GD on envelope) (sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p1, #p2, #p3; sources/6.7220/lec26-final-review.pdf#p21, #p22).
- **Forward vs backward step**: GD $x_{t+1}=(I-h\nabla f)(x_t)$ is the forward step, PPM the backward step; backward is more stable and more expensive, as for Euler's methods (sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p2). [exam review] "What is the difference between forward and backward algorithms?" (sources/6.7220/lec26-final-review.pdf#p8); no official solution.
- **Thm 1.6 and Remark 1.7**: $O(1/T)$ on any nonsmooth convex $f$, the proximal oracle vs the first-order barrier, $h\to\infty$ (sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p3, #p4).
- [rec] **rec11 Ex 2.1(a)**: $f=c^\top x$ gives $\mathrm{prox}_{hf}(v)=v-hc$ and $M_{hf}(v)=c^\top v-\frac h2\|c\|^2$; check $\nabla M_{hf}=c=\frac1h(v-\mathrm{prox}_{hf}(v))$ (sources/6.7220/rec11-sol.pdf#p3; official solution).
- [rec] **rec11 optional**: $\mathrm{prox}$ of $\frac\lambda2\|x\|^2$ is $v/(1+h\lambda)$; $\mathrm{prox}_{h\iota_C}=\mathrm{proj}_C$ with $M_{h\iota_C}=\frac1{2h}\mathrm{dist}(v,C)^2$, so PPM on $\iota_C$ is iterated projection (sources/6.7220/rec11.pdf#p3; no posted solution). $\mathrm{proj}_C$ is the resolvent of the normal cone $N_C$ ([[tangent-normal-cone-optimality]]).
- [rec] **rec11 optional**: fixed points of $\mathrm{prox}_{hf}$ = minimizers, justifying the stopping rule "run prox until $x_{t+1}=x_t$" (sources/6.7220/rec11-sol.pdf#p4; statement only).
- [rec] **Firm nonexpansiveness and the averaged rate** $\|x_0-x^*\|^2/(2hT)$ (sources/6.7220/rec11.pdf#p2).
- **Operator form and family tree** (sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p1 Fig 1; sources/6.7220/lec26-final-review.pdf#p25). [exam review] "Compute the Moreau envelope of some function", "Show some algorithms are proximal point method in disguise" (sources/6.7220/lec26-final-review.pdf#p7).
- **Worked example: Huber is the envelope of $|\cdot|$** (taught directly). $\mathrm{prox}_{h|\cdot|}(v)=\mathrm{sgn}(v)[|v|-h]_+$. For $|v|\le h$ the prox is 0 and $M_{h|\cdot|}(v)=\frac{v^2}{2h}$; for $|v|>h$ it is $v-h\,\mathrm{sgn}(v)$ and $M=|v|-h+\frac{h^2}{2h}=|v|-\frac h2$. Check (12): for $|v|>h$, $\frac1h(v-\mathrm{prox})=\mathrm{sgn}(v)$, the slope of $|v|-\frac h2$. PPM on $|x|$ from $x_0=3$ with $h=1$: $3\to2\to1\to0\to0$, exact after $\lceil|x_0|/h\rceil$ steps.
- **Bridge to time stepping: heat equation** (taught directly; own computation). $f(u)=\frac12u^\top L_hu$ with $L_h$ the discrete Dirichlet Laplacian; the gradient flow $\dot u=-L_hu$ is the semi-discrete heat equation. GD = forward Euler, stable iff $h<2/\lambda_{\max}(L_h)\approx\Delta x^2/2$ (since $\lambda_{\max}\approx4/\Delta x^2$, [[discrete-laplacian-spectrum]]). PPM = backward Euler, $(I+hL_h)u_{t+1}=u_t$, amplification $1/(1+h\lambda_k)\in(0,1)$ for every $h$: the rec11 factor $v/(1+h\lambda)$ again. Each step is one linear solve (the expensive oracle). Backward Euler as the resolvent $(1-a\Delta t)^{-1}$, unconditionally stable for $a<0$ (sources/18.303/Lecture21.pdf#p1; [[ode-stability-regions-stiffness]]). On a quadratic, GD's factor is $|1-h\lambda|$ and PPM's is $1/(1+h\lambda)$ ([[gd-quadratic-stability]]).
- **Mass matrices (C6.4 bridge, taught directly)**: backward Euler on $M\dot c+Ac=g$ is a proximal step in the $M$-metric, $c_{n+1}=\arg\min_c\frac12c^\top Ac-g^\top c+\frac1{2\Delta t}\|c-c_n\|_M^2$; the obstacle problem's solution operator is a projection onto the convex set $K=\{v\ge\psi\}$ (U13 contribution; see [[kkt-conditions]]).
- **Pseudo-transient continuation** = one Newton step per backward-Euler (prox) step with a growing step (Kelley 2022 §1.7; [[pseudo-transient-continuation]]).

Note (errata): rec11 p1 calls PPM "implicit-Euler descent on the Moreau envelope"; it is explicit GD on the envelope and implicit (backward Euler) on $f$, as rec11 p2 states correctly. rec11 cites lectures as "L17, L21" (syllabus numbering); the notes are lec21-lec22. rec11-sol p2 has "Exercise ??" for Exercise 2.2. FR p22 writes $M_{hf}(x_t)$ for $M_{hf}(x_T)$. lec22 Thm 1.3 is stated without proof and Exercise 1.5 (Prop 1.4) is left to the reader; both are filled in above.

## Facets

- statement
- derivation
- recognition
- applications
- ppm-definition
- look-ahead-gradient-step
- resolvent-I-plus-hT-inverse
- forward-vs-backward-step
- backward-euler-on-gradient-flow
- moreau-envelope-definition
- envelope-gradient-formula
- envelope-smooth-1-over-h
- envelope-preserves-minimizers
- gd-on-envelope-rate
- proximal-oracle-not-first-order
- h-to-infinity-limit
- firm-nonexpansiveness
- fixed-points-are-minimizers
- monotone-and-maximal-monotone
- minty-resolvent-full-domain
- fejer-monotone-convergence
- last-iterate-vs-average-rate
- prox-of-quadratic-amplification-factor
- prox-of-indicator-is-projection
- huber-is-envelope-of-abs
- envelope-conjugate-strongly-convex
- ppm-family-tree
- heat-equation-backward-euler
- iterated-tikhonov
- regularized-newton-linearization

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
