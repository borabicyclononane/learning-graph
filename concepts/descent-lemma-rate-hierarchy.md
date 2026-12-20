---
id: descent-lemma-rate-hierarchy
title: Gradient descent analysis: upper model for progress, lower model for rate
areas: [6.7220]
prereqs: [convex-function-characterizations, existence-coercivity-weierstrass, convex-separation-farkas]
confusable: [gd-quadratic-stability, subgradient-method, synchronous-coupling-ula, conditioning-condition-number]
shares_idea: [gd-quadratic-stability, ode-stability-regions-stiffness, spectral-contraction, synchronous-coupling-ula, dirichlet-form-poincare, proximal-point-resolvent, proximal-gradient, mirror-descent-bregman, stationary-iterations-splitting, ntk-linearization, conditioning-condition-number, line-search-globalization, edge-of-stability-central-flows, weak-formulation-lax-milgram, contraction-mapping]
sources: [sources/6.7220/lec15-conic-optimization-and-gradient-descent.pdf#p2, sources/6.7220/lec15-conic-optimization-and-gradient-descent.pdf#p3, sources/6.7220/lec15-conic-optimization-and-gradient-descent.pdf#p4, sources/6.7220/lec15-conic-optimization-and-gradient-descent.pdf#p5, sources/6.7220/lec15-conic-optimization-and-gradient-descent.pdf#p6, sources/6.7220/lec15-conic-optimization-and-gradient-descent.pdf#p7, sources/6.7220/lec16-geometric-hierarchy-for-gradient-descent-and-projected-gradient-descent.pdf#p1, sources/6.7220/lec16-geometric-hierarchy-for-gradient-descent-and-projected-gradient-descent.pdf#p2, sources/6.7220/lec16-geometric-hierarchy-for-gradient-descent-and-projected-gradient-descent.pdf#p3, sources/6.7220/lec16-geometric-hierarchy-for-gradient-descent-and-projected-gradient-descent.pdf#p4, sources/6.7220/lec16-geometric-hierarchy-for-gradient-descent-and-projected-gradient-descent.pdf#p5, sources/6.7220/lec16-geometric-hierarchy-for-gradient-descent-and-projected-gradient-descent.pdf#p6, sources/6.7220/lec16-geometric-hierarchy-for-gradient-descent-and-projected-gradient-descent.pdf#p7, sources/6.7220/rec07.pdf#p2, sources/6.7220/rec07.pdf#p3, sources/6.7220/rec07-sol.pdf#p4, sources/6.7220/rec07-sol.pdf#p5, sources/6.7220/rec08-nesterov.pdf#p1, sources/6.7220/rec08-nesterov.ipynb#cell3, sources/6.7220/rec08-nesterov.ipynb#cell4, sources/6.7220/rec08-nesterov.ipynb#cell5, sources/6.7220/rec08-nesterov.ipynb#cell27, sources/6.7220/pset4-sol.pdf#p8, sources/6.7220/pset4-sol.pdf#p9, sources/6.7220/pset5-sol.pdf#p1, sources/6.7220/pset5-sol.pdf#p5, sources/6.7220/pset5-sol.pdf#p6, sources/6.7220/pset6-sol.pdf#p2, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p4, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p7, sources/6.7220/rec09-sol.pdf#p3, sources/6.7220/rec09-sol.pdf#p4, sources/6.7220/lec21-mirror-descent-ii-and-bregman-proximal-gradient-i.pdf#p6, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p2, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p3, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p5, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p6, sources/6.7220/lec26-final-review.pdf#p7, sources/6.7220/lec26-final-review.pdf#p12, sources/6.7220/lec26-final-review.pdf#p13, sources/18.S995/optimization.pdf#p3, sources/18.S995/optimization.pdf#p4, sources/18.S995/optimization.pdf#p5, sources/18.S995/optimization.pdf#p7, sources/18.S995/optimization.pdf#p8, sources/inverse-problems/numopt.pdf#p5, sources/inverse-problems/numopt.pdf#p6, sources/inverse-problems/assignment2.pdf#p1, sources/18.335/course-pages.txt#L745, https://arxiv.org/abs/1405.4980]
---

## Statement

The move: to get a rate for gradient descent (or for any method you can compare to it) on a smooth $f$, use two models of $f$ around the current point. (1) The **upper model** from $L$-smoothness says one step with $h=1/L$ removes at least $\frac1{2L}\|\nabla f(x_t)\|^2$. This is progress measured by gradient size. (2) The **lower model** that your function class provides turns gradient size into suboptimality. Nonconvex functions have no useful lower model (only $\phi^-$, a concave bowl). Convex functions have the tangent plane. Strongly convex functions have a tangent quadratic. (3) Combine the two and solve the scalar recurrence: telescope, reciprocal-telescope, or iterate a contraction.

Setting (lec15 Def 2.4, 2.8): $f\in C^{1,1}_L$ means $\|\nabla f(x)-\nabla f(y)\|\le L\|x-y\|$; GD is $x_{t+1}=x_t-h_t\nabla f(x_t)$; $\Delta_t:=f(x_t)-f^*$.

- **Quadratic sandwich** (lec15 Prop 2.6 (13)): $|f(x)-f(y)-\langle\nabla f(y),x-y\rangle|\le\frac L2\|x-y\|^2$, so $\phi^-\le f\le\phi^+$ with $\phi^\pm(x)=f(y)+\langle\nabla f(y),x-y\rangle\pm\frac L2\|x-y\|^2$ (22)-(24).
- **Descent lemma** (lec15 Lemma 2.9 (27)): $f(x_t)-f(x_{t+1})\ge h_t(1-\frac L2h_t)\|\nabla f(x_t)\|^2$, positive for every $h_t\in(0,2/L)$; $h=1/L$ (the minimiser of $\phi^+$) gives
$$\boxed{f(x_{t+1})\le f(x_t)-\frac1{2L}\|\nabla f(x_t)\|^2}\qquad\text{(lec15 (32), lec16 (1))}$$
- **The hierarchy** (lec16 Table 1), all with $h=1/L$:
  - $L$-smooth nonconvex: $\min_{0\le t\le T-1}\|\nabla f(x_t)\|\le\frac1{\sqrt T}\big(\frac Lw(f(x_0)-f^*)\big)^{1/2}$ (lec15 Thm 2.12 (37), $w=\frac12$ at $h=1/L$).
  - $L$-smooth convex: $\boxed{f(x_T)-f^*\le\dfrac{2L\|x_0-x^*\|^2}{T}}$ (lec16 Thm 2.1 (11)).
  - $L$-smooth, $\mu$-strongly convex: $\boxed{f(x_T)-f^*\le(1-\tfrac\mu L)^T(f(x_0)-f^*)}$ (lec16 Thm 3.8 (26)), i.e. about $\kappa\log(\Delta_0/\epsilon)$ steps with $\kappa=L/\mu$ (lec16 writes $\rho=L/\mu$).

Read it as: the upper model decides how much one step can buy; the lower model decides how much there is left to buy. A big gap must force a big gradient, otherwise GD can stall on a plateau. The stronger the lower model, the better that link, and the faster the rate.

Second source: 18.S995's optimization notes restate the descent lemma for $C^2$ functions (Lemma 1, proof by Taylor with an intermediate point and $\nabla^2L\preceq LI$) and the smooth convex and strongly convex GD rates with sharper constants (Thms 1-2, $\frac{L\|w^{(0)}-w^\star\|^2}{2t}$ and, for $\eta=\frac2{L+\mu}$, $(1-\frac2{\kappa+1})^{2t}$) (sources/18.S995/optimization.pdf#p5, #p8).

## Why it works

1. **Sandwich (FTC along the segment).** Set $g(t)=f(x+t(y-x))$, so $g'(t)=\langle\nabla f(x+t(y-x)),y-x\rangle$ and $f(y)-f(x)=\int_0^1g'(t)\,dt$ (15)-(16). Add and subtract $\langle\nabla f(x),y-x\rangle$ inside the integral (17)-(18). Cauchy-Schwarz and the Lipschitz gradient bound the remainder by $\int_0^1Lt\|y-x\|^2dt=\frac L2\|y-x\|^2$ (19)-(21). The other side of Cauchy-Schwarz gives the lower bound. No convexity is used (lec15 p4).
2. **Descent lemma.** Put $y=x_t$, $x=x_{t+1}=x_t-h_t\nabla f(x_t)$ in the upper half: $f(x_{t+1})\le f(x_t)-h_t\|\nabla f\|^2+\frac L2h_t^2\|\nabla f\|^2$ (28)-(30). With $h_t=\frac{2\alpha}L$ the guaranteed decrease is $\frac wL\|\nabla f\|^2$, $w=2\alpha(1-\alpha)\in(0,\frac12]$, maximised at $\alpha=\frac12$, i.e. $h=1/L$ (31)-(32). Geometrically, $\phi^+$ is minimised at $x_t-\frac1L\nabla f(x_t)$, and every point of $[x_t,x_t-\frac2L\nabla f(x_t)]$ has $\phi^+\le\phi^+(x_t)=f(x_t)$ (Remark 2.10).
3. **Nonconvex (no lower model).** Telescope (31) over $t=0..T-1$: $\frac wL\sum_t\|\nabla f(x_t)\|^2\le f(x_0)-f(x_T)\le f(x_0)-f^*$ (33). So $\|\nabla f(x_t)\|\to0$ (Thm 2.11) and $T\min_t\|\nabla f(x_t)\|^2\le\frac Lw(f(x_0)-f^*)$ (36), which is (37). This says nothing about $f(x_t)-f^*$ or about $x_t$ itself.
4. **Convex (tangent-plane lower model), lec16 Steps 1-3.**
   - Step 1, the geometric bridge: the gradient inequality at $x_t$ toward $x^*$ plus Cauchy-Schwarz gives $\Delta_t\le\langle\nabla f(x_t),x_t-x^*\rangle\le\|\nabla f(x_t)\|\,\|x_t-x^*\|\le R\|\nabla f(x_t)\|$, so $\|\nabla f(x_t)\|^2\ge\Delta_t^2/R^2$ (3)-(4).
   - Step 2, the recurrence: the descent lemma becomes $\Delta_{t+1}\le\Delta_t-\frac1{2LR^2}\Delta_t^2$ (6).
   - Step 3, the reciprocal telescope: divide by $\Delta_t\Delta_{t+1}$ and use $\Delta_t/\Delta_{t+1}\ge1$ (monotone descent) to get $\frac1{\Delta_{t+1}}-\frac1{\Delta_t}\ge\frac1{2LR^2}$ (8). Sum, then drop $\frac1{\Delta_0}>0$: $\Delta_T\le\frac{2LR^2}T$ (9)-(10).
5. **Bounded iterates (lec16 Assumption 3, asserted in the notes; proof taught directly from Bubeck Lemma 3.5 / (3.6)).** For convex $L$-smooth $f$, tilt: $\varphi(x)=f(x)-\langle\nabla f(y),x\rangle$ is convex, $L$-smooth and minimised at $y$. Apply the *upper* model to $\varphi$ at $x$: $\varphi(y)\le\varphi(x-\frac1L\nabla\varphi(x))\le\varphi(x)-\frac1{2L}\|\nabla\varphi(x)\|^2$, i.e.
$$f(x)\ge f(y)+\langle\nabla f(y),x-y\rangle+\tfrac1{2L}\|\nabla f(x)-\nabla f(y)\|^2 .$$
Swap $x,y$ and add: **co-coercivity** $\langle\nabla f(x)-\nabla f(y),x-y\rangle\ge\frac1L\|\nabla f(x)-\nabla f(y)\|^2$. With $y=x^*$: $\|x_{t+1}-x^*\|^2=\|x_t-x^*\|^2-\frac2L\langle\nabla f(x_t),x_t-x^*\rangle+\frac1{L^2}\|\nabla f(x_t)\|^2\le\|x_t-x^*\|^2-\frac1{L^2}\|\nabla f(x_t)\|^2$. So $\|x_t-x^*\|\le R$. This is the co-coercivity that lec19 uses for SGD (lec19 p4, rec09-sol p3), stated there without proof.
6. **Strongly convex (tangent-quadratic lower model).** Def 3.1: $f(x)\ge f(y)+\langle\nabla f(y),x-y\rangle+\frac\mu2\|x-y\|^2$.
   - Unique minimiser (Thm 3.2): every level set lies inside an ellipsoid, hence is compact, and Weierstrass gives a minimiser. Strong convexity at a second minimiser gives a strict inequality, a contradiction.
   - Tilt trick (Thm 3.7): $\varphi(x)=f(x)-\langle\nabla f(y),x\rangle$ is still $\mu$-strongly convex (Lemma 3.5, linear terms do not change curvature) and is minimised at $y$. Minimising its quadratic lower model at $x$ over $v$: $\varphi(y)\ge\varphi(x)-\frac1{2\mu}\|\nabla\varphi(x)\|^2$ (19)-(20), i.e. $f(x)\le f(y)+\langle\nabla f(y),x-y\rangle+\frac1{2\mu}\|\nabla f(x)-\nabla f(y)\|^2$ (18). (Step 5 is the same tilt with the upper model in place of the lower one.)
   - PL: take $y=x^*$: $\|\nabla f(x_t)\|^2\ge2\mu\Delta_t$ (21).
   - Combine with the descent lemma: $2\mu\Delta_t\le2L(\Delta_t-\Delta_{t+1})$, so $\Delta_{t+1}\le(1-\frac\mu L)\Delta_t$ (22)-(25).
7. **Iteration count.** $(1-\frac1\kappa)^T\le e^{-T/\kappa}$, so $T\ge\kappa\log\frac{\Delta_0}\epsilon$ suffices (taught directly; the notes stop at (26)).

## Variants and scaling up

- **Any step in $(0,2/L)$.** The guarantee degrades by the factor $w=2\alpha(1-\alpha)$. $2/L$ here is a *sufficient* condition for monotone decrease from worst-case smoothness. On a quadratic, $h<2/\lambda_{max}$ is the exact stability threshold of the linear map $I-hQ$ ([[gd-quadratic-stability]]; 18.S995 makes the same point in Lemma 1, sources/18.S995/optimization.pdf#p3, #p8). Telling-apart: momentum methods have different thresholds ([[edge-of-stability-central-flows]], [[nesterov-acceleration]]).
- **Sharper constants (mention, not core).** $\frac{L\|x_0-x^*\|^2}{2T}$ for smooth convex (S995 Thm 1). $h=\frac2{L+\mu}$ balances the extreme eigenvalues, $1-\eta\mu=-(1-\eta L)$, and gives contraction $1-\frac2{\kappa+1}$ per step and $e^{-4t/(\kappa+1)}$ (S995 §2.1.2, Thm 2, sources/18.S995/optimization.pdf#p5; Bubeck Thm 3.12). lec16's $2LR^2/T$ matches Bubeck Thm 3.3.
- **Worst case is adversarial (18.S995).** On $\frac12w^\top Hw$ with $0\preceq H\preceq LI$ and $\eta=1/L$, the loss is $\frac12\sum_i\lambda_iw_i^2(1-\eta\lambda_i)^{2t}\le\frac{R^2}{4\eta t}\max_z ze^{-z}=\frac{LR^2}{4et}$. The worst eigenvalue is $\lambda=L/(2t)$, which the adversary plants knowing $t$. Typical problems converge faster (sources/18.S995/optimization.pdf#p4, #p1).
- **Projected GD** (lec16 §4). Minimise the same upper model over a closed convex $\Omega$: $\arg\min_{x\in\Omega}\frac12\|x-(x_t-\frac1L\nabla f(x_t))\|^2$, i.e. $x_{t+1}=\mathrm{proj}_\Omega(x_t-\frac1L\nabla f(x_t))$ (29)-(33). Thm 4.1 claims the same $2L\|x_0-x^*\|^2/T$, with the proof omitted in the notes. Bubeck Thm 3.7 proves a rate of the same order with constant $(3\beta\|x_1-x^*\|^2+f(x_1)-f^*)/t$ (optional depth: Bubeck §3.2). The general version is [[proximal-gradient]].
- **Same rate, different proof (distance recursion).** $\|\nabla f\|^2\le2L(f-f^*)$ (the descent lemma at $x-\frac1L\nabla f(x)$) makes the $h^2$ term in $\|x_{t+1}-x^*\|^2$ absorbable: $\|x_{t+1}-x^*\|^2\le\|x_t-x^*\|^2-2h(1-hL)(f(x_t)-f^*)$, so a constant $h=\frac1{2L}$ telescopes to $O(LD^2/T)$ (lec19 §4 Case 1, p7, which says $h\le1/L$; at $h=1/L$ this particular bound gives no decrease, and the co-coercivity split of step 5 is needed instead, taught directly). This is the bridge to [[subgradient-method]] and [[sgd-analysis]].
- **PL without convexity** (lec16 Def 3.10): only $\|\nabla f\|^2\ge2\mu(f-f^*)$ is used in step 6, so any PL function gets the linear rate. Continuous-time version (taught directly): along $\dot x=-\nabla f(x)$, $\frac d{dt}(f-f^*)=-\|\nabla f\|^2\le-2\mu(f-f^*)$, so $f-f^*\le e^{-2\mu t}(f(x_0)-f^*)$. This is a Poincare-type inequality: dissipation controls the distance to equilibrium ([[dirichlet-form-poincare]]). Wide networks satisfy PL with $\mu$ given by the NTK Gram matrix's smallest eigenvalue ([[ntk-linearization]]).
- **GD = forward Euler** on the gradient flow, with amplification factor $1-h\lambda$ per Hessian eigenvalue. $h<2/\lambda_{max}$ is the forward-Euler stability interval, and the proximal point step is backward Euler (lec22 p2 states the analogy; [[ode-stability-regions-stiffness]], [[proximal-point-resolvent]]).
- **Swap the upper model.** Replace $\frac L2\|x-x_t\|^2$ with $\frac12(x-x_t)^\top\nabla^2f(x_t)(x-x_t)$ and you get Newton (lec24 (26)-(27), p5). The GD error map is $x_{t+1}-x^*=(I-hG_t)(x_t-x^*)$ (lec24 Remark 4.3 (36), p6). Replace it with $L_\phi D_\phi(y,x)$ and you get relative smoothness and Bregman methods (lec21 Def 4.1, p6; [[mirror-descent-bregman]]).
- **Reuse on a smoothed function.** The proximal point rate is Thm 2.1 applied to the $\frac1h$-smooth Moreau envelope: $M_{hf}(x_T)-f^*\le\frac{2\|x_0-x^*\|^2}{hT}$ (lec22 Thm 1.6, p3; [[proximal-point-resolvent]]).
- **Exact line search does not beat $\kappa$.** Steepest descent with exact line search on $\frac12(c_1x_1^2+c_2x_2^2)$ shrinks the error by exactly $\frac{\kappa-1}{\kappa+1}$ per step (2/3 for $\kappa=5$). It needs 139, 629, 1383 and 13817 iterations for $\kappa=10,50,100,1000$, and one step when $\kappa=1$ (sources/inverse-problems/numopt.pdf#p5, #p6). The 18.335 course summary calls this the zig-zag, with step count proportional to $\kappa(A)$ (sources/18.335/course-pages.txt#L745). GD has no natural unit step: for $f_2=\beta f_1$ the GD direction scales with $\beta$, but Newton's does not (sources/inverse-problems/assignment2.pdf#p1, P2(a)).
- **Linear analogue.** Richardson iteration is GD with a fixed step on $\frac12x^\top Ax-b^\top x$ ([[stationary-iterations-splitting]]). The Lax-Milgram contraction $(1-2\rho\alpha+\rho^2C^2)^{1/2}$ is the forward-step rate for a strongly monotone Lipschitz operator ([[weak-formulation-lax-milgram]], [[contraction-mapping]]).

## Recognition

- "Prove a rate for GD / a gradient-type method on class X": write the upper model, find the lower model of class X, combine, and solve the recurrence.
- A recurrence $\Delta_{t+1}\le\Delta_t-c\Delta_t^2$: take reciprocals. $\Delta_{t+1}\le(1-c)\Delta_t$: iterate and use $1-c\le e^{-c}$.
- "Bound $f(x)-f^*$ by the gradient": in the convex case use the gradient inequality plus a distance bound; in the strongly convex case use PL via the tilt.
- Need an inequality with $\|\nabla f(x)-\nabla f(y)\|^2$ in it: tilt at $y$ so that $y$ becomes the minimiser, then apply the upper model (co-coercivity) or the lower model (Thm 3.7).
- Hessian bounds $\mu I\preceq\nabla^2f\preceq LI$ given, or a quadratic: read off $L,\mu,\kappa$ (Thm 3.3, Prop 3.11).
- A "converges" claim about GD on a function that is not $L$-smooth: suspect it (pset5 Q3, pset4 Q4).

## Applications

- **Sandwich and descent lemma proofs** [rec, official solution]: Def 1.3-1.4 restated, telescoping to $\min_t\|\nabla f(x_t)\|=O(1/\sqrt T)$ (sources/6.7220/rec07.pdf#p2; lec15 p3-p6).
- **Smoothness calculus** [rec, official solution]: $\alpha f+\beta g$ is $(|\alpha|L_f+|\beta|L_g)$-smooth by the triangle inequality. $\frac12x^\top Qx$ is $\lambda_{max}(Q)$-smooth, and one step is $x_1=(I-\frac1LQ)x_0$ (rec07 Ex 2.2(a)-(b), sources/6.7220/rec07-sol.pdf#p4).
- **Small gradient is not near-optimal** [rec, official solution]: $f=\epsilon\log(1+e^x)$ has $0<f'<\epsilon$, $L=\epsilon/4$ (since $\sigma(1-\sigma)\le\frac14$), $\inf f=0$ is not attained, and GD from $0$ runs to $-\infty$ while $f'(x_t)\to0$ (lec15 Ex 2.13, p7; rec07 Ex 2.2(c), sources/6.7220/rec07-sol.pdf#p4, #p5).
- **Convex $2LR^2/T$** [exam review: "prove gradient descent lemma"]: Steps 1-3 (lec16 p2-p3; sources/6.7220/lec26-final-review.pdf#p7, #p13).
- **Strong-convexity toolkit**: unique minimiser (Thm 3.2), Hessian test (Thm 3.3), Ex 3.4 ($e^x$ is strictly convex but not strongly convex, since $f''=e^x\to0$ as $x\to-\infty$; the answer is taught directly), tilt (Lemma 3.5, Thm 3.7) (lec16 p3-p5).
- **Linear rate and conditioning on quadratics** [rec, notebook]: on $\frac12x^\top\mathrm{diag}(L,\mu)x$ with $h=1/L$, the stiff coordinate ($x_1$, curvature $L$) is solved in one step and the flat one contracts by $1-\mu/L$. Shown for $\kappa=2,10,50$, with the observed decay tracking $(1-\mu/L)^k$ (sources/6.7220/rec08-nesterov.ipynb#cell3, #cell4, #cell5; notebook read as data, not run).
- **Least-squares step size** [pset, official solution]: for $f=\frac12\|Ax-b\|^2$, $L_f=\lambda_{max}(A^\top A)$ and $h=1/L_f$ (pset6 Q1.5, sources/6.7220/pset6-sol.pdf#p2). Here $\kappa_f=\kappa(A)^2$: the iteration count goes with the square of the matrix condition number ([[conditioning-condition-number]]).
- **Why smoothness matters, I** [pset, official solution]: GD with exact line search on the nonsmooth support function $f$ of pset5 ($\sqrt{x_1^2+3x_2^2}$ on $|x_2|\le x_1$, $\frac{x_1+3|x_2|}2$ otherwise) from $(3,1)$ gives $x^{(t)}=(3(\frac12)^t,(-\frac12)^t)$ with $h_t=\sqrt3(\frac12)^t$. Every iterate is a smooth point, and the iterates converge to $(0,0)$, which is not optimal since $f(-1,0)=-\frac12$ (pset5 Q3, sources/6.7220/pset5-sol.pdf#p1, #p5, #p6).
- **Why smoothness matters, II** [pset, official solution]: GD on a differentiable convex $f$ that is only Lipschitz has no descent lemma. It falls back on the distance recursion, $\sum h_t(f(x_t)-f^*)\le\frac12\|x_0-x^*\|^2+\frac{L^2}2\sum h_t^2$, and $h_t=\frac1{L\sqrt{t+1}}$ gives $O(\log T/\sqrt T)$ (pset4 Q4, sources/6.7220/pset4-sol.pdf#p8, #p9; the technique is [[subgradient-method]]).
- **Co-coercivity drives SGD**: the split $2h\langle\nabla f,x_t-x^*\rangle\ge h(f-f^*)+\frac hL\|\nabla f\|^2$ (lec19 p4; rec09-sol p3) and the residual table where $\rho=0$ only for smooth deterministic problems (rec09-sol p4) ([[sgd-analysis]]).
- **GD-vs-AGM step robustness** [rec, notebook]: on $\frac12Lx^2$, GD is stable for $0<\eta<2/L$. Tested at $\eta\in\{1,1.4,1.8,2.1\}/L$ (sources/6.7220/rec08-nesterov.ipynb#cell27; [[nesterov-acceleration]] has the AGM side).
- **Mesh-dependent GD** (cross-course): on a discretised PDE energy, $\kappa$ grows with the mesh, and so does the GD iteration count ([[pinn-operator-preconditioning]] applies the $(1-c/\kappa)^k$ rate to the PINN Gram matrix; [[stationary-iterations-splitting]]).

Note (errata): lec16 Def 3.1 (12) and the definition of $\phi^+_\mu$ write $\langle f(y),x-y\rangle$ for $\langle\nabla f(y),x-y\rangle$. lec16 Lemma 3.5 proof (15)-(16) has the wrong sign on the gradient term (it should read $+\langle\nabla f(y),x-y\rangle$ and $+\langle\nabla f(y)-a,x-y\rangle$; the conclusion (17) is right). Thm 3.3 says "eigenvalues of $\nabla f(x)$" and means $\nabla^2f(x)$. Prop 3.11: $f=x^\top Qx+2b^\top x+c$ has Hessian $2Q$, so it is $2\lambda_{max}(Q)$-smooth and $2\lambda_{min}(Q)$-strongly convex ($\kappa$ unchanged). lec16 §2 says "at iteration $k$" for $t$. Thm 4.1 writes $F^{1,1}_L$, which is never defined. lec15 Ex 2.5 mixes $a,b$ with $\alpha,\beta$. In the rec08 notebook, cell 5 swaps the easy and hard directions (with $h=1/L$ on $\mathrm{diag}(L,\mu)$, the $L$-direction is solved in one step, as cell 3 says). lec19 §4 Case 1 attributes $\|\nabla f\|^2\le2L(f-f^*)$ to Thm 2.2; it comes from the descent lemma at $x-\frac1L\nabla f(x)$.

## Facets

- statement
- derivation
- recognition
- applications
- quadratic-sandwich-ftc
- descent-lemma-step-range
- telescoping-gradient-norm
- small-gradient-not-optimal
- convex-reciprocal-telescoping
- bounded-iterates-cocoercivity
- tilt-trick
- pl-linear-rate
- strong-convexity-hessian-test
- kappa-iteration-count
- projected-gd-upper-model
- gradient-flow-forward-euler
- smoothness-needed-counterexamples
- worst-case-adversarial-eigenvalue
- distance-recursion-alternative-proof

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
