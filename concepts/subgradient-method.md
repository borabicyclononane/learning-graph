---
id: subgradient-method
title: The subgradient method: track distance, not function value
areas: [6.7220]
prereqs: [subdifferential-calculus]
confusable: [descent-lemma-rate-hierarchy, proximal-point-resolvent, proximal-gradient]
shares_idea: [convex-separation-farkas, sgd-analysis, mirror-descent-bregman, mup-width-scaling]
sources: [sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p1, sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p3, sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p4, sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p5, sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p6, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p1, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p2, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p3, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p4, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p6, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p7, sources/6.7220/rec09.pdf#p1, sources/6.7220/rec09.pdf#p2, sources/6.7220/rec09.pdf#p3, sources/6.7220/rec09-sol.pdf#p1, sources/6.7220/rec09-sol.pdf#p2, sources/6.7220/pset4-sol.pdf#p8, sources/6.7220/pset4-sol.pdf#p9, sources/6.7220/pset5-sol.pdf#p5, sources/6.7220/pset5-sol.pdf#p6, sources/6.7220/pset5-sol.pdf#p7, sources/6.7220/pset5-sol.pdf#p8, sources/6.7220/pset6-sol.pdf#p2, sources/6.7220/pset6-sol.pdf#p3, sources/6.7220/pset6-sol.pdf#p4, sources/6.7220/lec20-mirror-descent.pdf#p1, sources/6.7220/lec20-mirror-descent.pdf#p2, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p1, sources/6.7220/lec22-proximal-point-methods-a-unifying-framework.pdf#p2, sources/6.7220/lec26-final-review.pdf#p7, sources/6.7220/lec26-final-review.pdf#p15, sources/6.7220/lec26-final-review.pdf#p16, sources/6.7220/lec26-final-review.pdf#p21, sources/18.S995/optimization.pdf#p2]
---

## Statement

The move: when $f$ is convex but nonsmooth, a step along $-g_t$ ($g_t\in\partial f(x_t)$) need not decrease $f$ for any step size. It does decrease $\|x_t-x^*\|$ for small steps. So do not track $f$; track the squared distance to $x^*$:
- expand $\|x_{t+1}-x^*\|^2$;
- turn the cross term into the optimality gap with the subgradient inequality;
- bound the $h_t^2$ term by the Lipschitz constant;
- telescope, and report the best (or averaged) iterate;
- choose the step sizes by balancing $\|x_0-x^*\|^2$ against $\sum h_t^2$.

Algorithm (lec19 §3, unnormalised form): $x_{t+1}=x_t-h_tg_t$, $g_t\in\partial f(x_t)$. Projected version: $x_{t+1}=\mathrm{proj}_\Omega(x_t-h_tg_t)$ (lec20 p1). Assume $f$ convex and $L$-Lipschitz, so $\|g\|\le L$ for every subgradient (lec19 Assumption 3.1(b)), and let $D=\|x_0-x^*\|$. The engine is
$$\|x_{t+1}-x^*\|^2=\|x_t-x^*\|^2-2h_t\langle g_t,x_t-x^*\rangle+h_t^2\|g_t\|^2,\qquad \langle g_t,x_t-x^*\rangle\ge f(x_t)-f^* .$$
Rate (lec18 Thm 3.2 (21); lec19 Thm 1.2 (8)):
$$\boxed{\min_{0\le t\le T}f(x_t)-f^*\le\frac{D^2+L^2\sum_{t=0}^Th_t^2}{2\sum_{t=0}^Th_t}}\ \ \text{(unnormalised form)},\qquad h_t\equiv\frac{D}{L\sqrt{T+1}}\ \Rightarrow\ \frac{LD}{\sqrt{T+1}} .$$
(lec18's normalised step $x_{t+1}=x_t-h_t\bar g_t$, $\bar g_t=g_t/\|g_t\|$, gives the same bound in the form $L\frac{D^2+\sum h_t^2}{2\sum h_t}$ and $h_t=\frac D{\sqrt{T+1}}$ (20)-(22).)

Read it as: each step either makes real progress on the gap or costs at most $h_t^2L^2$ in distance. The total budget is $D^2$. Equal steps of size $\sim D/(L\sqrt T)$ spend it optimally, and $1/\sqrt T$ is the price of a subdifferential that does not shrink at the optimum. Nemirovski-Yudin says no first-order method can do better on this class.

## Why it works

1. **Why GD's argument fails.** There is no descent lemma, because a subgradient need not be a descent direction. For $f=|x|+2|y|$ at $(1,0)$ with $g=(1,2)\in\partial f$: $f((1,0)-h(1,2))=1+3h$ on $(0,1]$ and $5h-1$ for $h\ge1$. This increases for every $h>0$, so neither a fixed step nor a line search helps (lec18 Ex 2.1 (6)). Also $0\in\partial f(x^*)$ does not make $\|g_t\|\to0$ (lec18 §2.1).
2. **Supporting hyperplane and localisation** (lec18 Thm 3.1, (7)-(8)). By the subgradient inequality, $f(y)\le f(x_t)\Rightarrow\langle g_t,y-x_t\rangle\le0$. So $H_t=\{y:\langle g_t,y-x_t\rangle=0\}$ supports the level set at $x_t$, and $x^*$ lies in the half-space $\langle g_t,x^*-x_t\rangle\le0$. One subgradient is one cut of a cutting-plane method.
3. **Distance decreases (Fejér).** $\|x_{t+1}-x^*\|^2=\|x_t-x^*\|^2-2h_t\langle\bar g_t,x_t-x^*\rangle+h_t^2$ (9). This is strictly smaller whenever $0<h_t<2\langle\bar g_t,x_t-x^*\rangle$, even though $f(x_{t+1})>f(x_t)$ is possible. The quantity $\langle\bar g_t,x_t-x^*\rangle$ is $\mathrm{dist}(x^*,H_t)$.
4. **Lipschitz links distance to value (lec18 geometric proof).** Let $z_t$ be the projection of $x^*$ onto $H_t$. Every point of $H_t$ has $f\ge f(x_t)$ (10), so $f(z_t)\ge f(x_t)\ge f^*$ (11). Lipschitz continuity gives $f(z_t)-f^*\le L\|z_t-x^*\|$ (14). Telescoping (15)-(17) gives $2\sum h_i\|z_i-x^*\|\le D^2+\sum h_i^2$, and so $\min_if(x_i)-f^*\le L\frac{D^2+\sum h_i^2}{2\sum h_i}$ (18)-(20).
5. **Analytic proof (lec19 §3 form; the engine to teach).** Plug the subgradient inequality into the expansion: $2h_t(f(x_t)-f^*)\le\|x_t-x^*\|^2-\|x_{t+1}-x^*\|^2+h_t^2L^2$. Sum over $t$, drop $\|x_{T+1}-x^*\|^2\ge0$, and bound the weighted average below by the minimum (pset4-sol Q4.1, p9; lec19 Thm 3.3 proof, p6). The projected version is identical, because projection onto $\Omega\ni x^*$ is nonexpansive.
6. **Step-size rules.**
   - Square-summable but divergent steps ($\sum h_t=\infty$, $\sum h_t^2<\infty$, e.g. $\frac1{t+1}$) make the bound go to 0, which gives asymptotic convergence (lec19 Thm 1.1).
   - For a fixed horizon $T$, the bound is minimised by equal steps. By Cauchy-Schwarz, $\sum h_t^2\ge(\sum h_t)^2/(T+1)$, so with $s=\sum h_t$ the bound is at least $\frac{D^2+L^2s^2/(T+1)}{2s}$, with equality for equal steps (this step is taught directly; the final review just asserts $h_1=\dots=h_T$). Then $\min_h\frac a{Th}+h$ gives $h=\sqrt{a/T}$ (sources/6.7220/lec26-final-review.pdf#p16).
   - Diminishing $h_t=\frac D{\sqrt{t+1}}$ costs a $\ln(T+1)$ factor (lec18 (23)). $\frac1{t+1}$ steps converge, but at a terrible finite-$T$ rate (lec19 §1.3).

## Variants and scaling up

- **Polyak step size** (used in two psets, never derived in lecture; taught directly). When $f^*$ is known, minimise the right side of the one-step bound $\|x_{t+1}-x^*\|^2\le\|x_t-x^*\|^2-2h_t(f(x_t)-f^*)+h_t^2\|g_t\|^2$ over $h_t$. This gives $h_t=\frac{f(x_t)-f^*}{\|g_t\|^2}$ and a guaranteed decrease of $\frac{(f(x_t)-f^*)^2}{\|g_t\|^2}$ (optional depth: Beck, *First-Order Methods*, §8.2). 18.S995 derives the same step from units, $[\eta]=[L]/[g]^2$, and the sign-GD analogue $\eta=\frac{L(w)-L^\star}{\|g\|_1}$ (sources/18.S995/optimization.pdf#p2; [[mup-width-scaling]] uses the same unit bookkeeping).
- **Sharp minima give geometric decrease (stretch; not explained in the solutions).** If $f-f^*\ge c\,\mathrm{dist}(x,X^*)$, the Polyak step gives $\mathrm{dist}^2_{t+1}\le(1-c^2/L^2)\mathrm{dist}_t^2$. That is the straight line in pset5 Q4(b)'s log plot (taught directly).
- **Iteration complexity: four levels** (lec19 §1.2): (1) a fixed instance; (2) the worst case over $\mathcal F_{L,D}$; (3) the best step rule; (4) the best algorithm with a first-order oracle. The upper bound is $T\ge L^2D^2/\epsilon^2-1$ (11). Nemirovski-Yudin (Thm 1.3, stated without proof): for $T\le n$ queries some $f\in\mathcal F_{L,D}$ has $\min_tf(x_t)-f^*\ge cLD/\sqrt T$. So the level-4 complexity is $\Theta(L^2D^2/\epsilon^2)$, and the subgradient method is optimal. Smooth sibling: the tridiagonal lower bounds in [[nesterov-acceleration]].
- **Projected subgradient as a prox step**: $x_{t+1}=\arg\min_{x\in\Omega}f(x_t)+\langle g_t,x-x_t\rangle+\frac1{2h_t}\|x-x_t\|^2=\mathrm{proj}_\Omega(x_t-h_tg_t)$ (lec20 (5)-(7), p2). Replacing $\frac12\|\cdot\|^2$ by a Bregman divergence gives [[mirror-descent-bregman]].
- **Forward vs backward.** The subgradient step uses $g\in\partial f(x_t)$. The proximal point step takes the subgradient at the unknown $x_{t+1}$, $x_{t+1}\in x_t-h\partial f(x_{t+1})$, and gets $O(1/T)$ with no Lipschitz assumption (lec22 p1-p2; sources/6.7220/lec26-final-review.pdf#p21; [[proximal-point-resolvent]]).
- **Stochastic version**: the same recursion in expectation, with $M^2\ge\mathbb E\|g_t\|^2$ in place of $L^2$ ([[sgd-analysis]]).
- **Recall bundle, "three Polyaks"**: the Polyak step (pset5/6), Polyak heavy ball ([[momentum-heavy-ball]], rec08-sol p3), and Polyak-Łojasiewicz ([[descent-lemma-rate-hierarchy]], lec16 Def 3.10).

## Recognition

- Nonsmooth convex $f$ (max, $\|\cdot\|_1$, hinge, clipping) with only a subgradient oracle: the subgradient method and the distance recursion.
- "Prove a rate" when $f$ is only Lipschitz (no descent lemma): expand $\|x_{t+1}-x^*\|^2$, never $f(x_{t+1})$.
- "Choose the step size" with known horizon $T$: equal steps $\propto1/\sqrt T$. With known $f^*$: Polyak.
- Telling apart from GD: GD's analysis tracks $f$ (descent lemma, $h=1/L$ constant); the subgradient method's tracks distance, has $h_t\to0$, and reports the best iterate.
- Telling apart from prox-gradient: prox-gradient handles $\|\cdot\|_1$ exactly and gets exact zeros and $O(1/t)$; the subgradient method oscillates and never zeroes coordinates (pset6).

## Applications

- **Non-descent example** [rec, official solution]: $f(1-h,-2h)=|1-h|+4h>1$ for all $h>0$. A different subgradient, $g'=(1,0)$, does descend: $f(1-h,0)=1-h$. You cannot tell a priori which subgradient is good (lec18 Ex 2.1, p3; rec09 Ex 2.1(b)(ii)-(iii), sources/6.7220/rec09.pdf#p2, #p3; sources/6.7220/rec09-sol.pdf#p2).
- **Geometric facts** [rec summary]: supporting hyperplane, localisation, Fejér recursion, rate (sources/6.7220/rec09.pdf#p1, #p2).
- **GD-LS stalls on a nonsmooth function** [pset, official solution]: exact line search from $(3,1)$ on the pset5 $f$ has every iterate smooth and converges to the non-optimal $(0,0)$ (pset5 Q3, sources/6.7220/pset5-sol.pdf#p5, #p6).
- **Clipped problem, step rules compared** [pset, official solution as plots]: $\tilde f=\max\{f,-1\}$, $\tilde f^*=-1$, start $(3,1)$, $T=100$. Normalised constant steps with guessed $D\in\{1,10,25\}$ pass $(0,0)$ and reach $-1$; $D=1$ is slowest (near $t=100$), and $D=10,25$ get there within about 15 steps. The Polyak step drives $\min\tilde f-\tilde f^*$ down geometrically, to about $10^{-9}$ by $t=100$ (pset5 Q4, sources/6.7220/pset5-sol.pdf#p7, #p8; values read off the rendered plots).
- **GD on a Lipschitz-only convex $f$** [pset, official solution]: the distance recursion gives (8) and, with $h_t=\frac1{L\sqrt{t+1}}$, $\min_t(f(x_t)-f^*)\le\frac L2\frac{\|x_0-x^*\|^2+\log(T+1)+1}{\sqrt{T+1}}$ (pset4 Q4, sources/6.7220/pset4-sol.pdf#p8, #p9).
- **Lasso: subgradient with Polyak step vs prox-gradient vs FISTA** [pset, official solution]. The surrogate is $F^*=F(x_{true})$. The subgradient method converges more slowly, oscillates, and its iterates are never exactly sparse; prox-gradient decreases monotonically and is exactly sparse after a few steps (pset6 Q1.6, Q1.7(a)-(c), (e), sources/6.7220/pset6-sol.pdf#p2, #p3, #p4).
- **Rate and step rules, iteration complexity** (lec18 p6; lec19 p1-p4; sources/6.7220/lec26-final-review.pdf#p16).
- **Exam review**: "write down the iterates of the projected subgradient method", "determine the step size rules", "prove ... subgradient method", "explain how nonsmooth optimization is different from smooth" (sources/6.7220/lec26-final-review.pdf#p7, #p15).

Note (errata): lec18 (7) writes $\forall y\in\mathcal L_f(x)$ for $\mathcal L_f(x_t)$. lec18 §3.3 writes $x_{t+1}:=x-h_t\bar g_t$ for $x_t$. lec18 Thm 3.2 asks for a square-summable sequence, but (21) holds for any positive steps. lec19 Thm 1.2 says "$L$-smooth" and means $L$-Lipschitz. lec19 p1 sums $\sum_{h=0}^T\frac1{(t+1)^2}$ (index typo). lec19 Thm 1.2 (8) keeps lec18's normalised-step constant $L\frac{D^2+\sum h_t^2}{2\sum h_t}$, which differs from the unnormalised form (where $L^2$ multiplies $\sum h_t^2$). Check which step form is meant before using a constant. lec19 Thm 3.3's proof cites "nonexpansiveness of projection" for an unprojected algorithm (true with equality; the projected version is meant).

## Facets

- statement
- derivation
- recognition
- applications
- non-descent-direction
- nonmonotone-f
- supporting-hyperplane-level-set
- localization-cutting-plane
- fejer-distance-recursion
- hyperplane-distance-geometry
- lipschitz-bridge
- telescope-best-iterate
- square-summable-divergent
- constant-step-D-over-sqrtT
- equal-steps-optimal
- diminishing-step-log-factor
- polyak-step-size
- projected-subgradient
- four-levels-iteration-complexity
- nemirovski-yudin-lower-bound
- gd-line-search-stuck-nonsmooth
- no-exact-sparsity
- normalized-vs-unnormalized-step

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
