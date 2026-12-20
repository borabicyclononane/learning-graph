---
id: nesterov-acceleration
title: Nesterov acceleration via estimating sequences
areas: [6.7220]
prereqs: [descent-lemma-rate-hierarchy]
confusable: [momentum-heavy-ball, conjugate-gradient]
shares_idea: [momentum-heavy-ball, chebyshev-acceleration, conjugate-gradient, krylov-polynomial-argument, proximal-gradient, mirror-descent-bregman, discrete-laplacian-spectrum, edge-of-stability-central-flows]
sources: [sources/6.7220/lec17-nesterov-accelerated-gradient-method.pdf#p1, sources/6.7220/lec17-nesterov-accelerated-gradient-method.pdf#p2, sources/6.7220/lec17-nesterov-accelerated-gradient-method.pdf#p3, sources/6.7220/lec17-nesterov-accelerated-gradient-method.pdf#p4, sources/6.7220/lec17-nesterov-accelerated-gradient-method.pdf#p5, sources/6.7220/lec17-nesterov-accelerated-gradient-method.pdf#p6, sources/6.7220/lec17-nesterov-accelerated-gradient-method.pdf#p7, sources/6.7220/lec17-nesterov-accelerated-gradient-method.pdf#p8, sources/6.7220/rec08-nesterov.pdf#p1, sources/6.7220/rec08-nesterov.pdf#p2, sources/6.7220/rec08-sol.pdf#p1, sources/6.7220/rec08-sol.pdf#p2, sources/6.7220/rec08-sol.pdf#p3, sources/6.7220/rec08-nesterov.ipynb#cell1, sources/6.7220/rec08-nesterov.ipynb#cell7, sources/6.7220/rec08-nesterov.ipynb#cell8, sources/6.7220/rec08-nesterov.ipynb#cell9, sources/6.7220/rec08-nesterov.ipynb#cell10, sources/6.7220/rec08-nesterov.ipynb#cell11, sources/6.7220/rec08-nesterov.ipynb#cell12, sources/6.7220/rec08-nesterov.ipynb#cell13, sources/6.7220/rec08-nesterov.ipynb#cell15, sources/6.7220/rec08-nesterov.ipynb#cell17, sources/6.7220/rec08-nesterov.ipynb#cell18, sources/6.7220/rec08-nesterov.ipynb#cell19, sources/6.7220/rec08-nesterov.ipynb#cell21, sources/6.7220/rec08-nesterov.ipynb#cell22, sources/6.7220/rec08-nesterov.ipynb#cell23, sources/6.7220/rec08-nesterov.ipynb#cell25, sources/6.7220/rec08-nesterov.ipynb#cell27, sources/6.7220/rec08-nesterov.ipynb#cell28, sources/6.7220/pset6-sol.pdf#p2, sources/6.7220/pset6-sol.pdf#p3, sources/6.7220/pset6-sol.pdf#p4, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p5, sources/6.7220/lec26-final-review.pdf#p7, sources/6.7220/lec26-final-review.pdf#p14, sources/18.S995/optimization.pdf#p8, sources/18.S995/optimization.pdf#p12, https://arxiv.org/abs/1405.4980]
---

## Statement

The move: to beat GD with the same oracle (one gradient per step), keep a simple quadratic model $\phi_k$ of $f$ with two properties:
- (i) it lies below a shrinking mix of $f$ and the initial model, $\phi_k\le(1-\lambda_k)f+\lambda_k\phi_0$, which you get by averaging in tangent lower bounds of $f$ taken at query points $y_k$;
- (ii) it lies above a real iterate, $f(x_k)\le\phi_k^*:=\min\phi_k$.

Then $f(x_k)-f^*\le\lambda_k(\phi_0(x^*)-f^*)$. You choose $y_k$, $x_{k+1}$ and the weights $\alpha_k$ to keep (ii) while making $\lambda_k$ shrink as fast as possible. Two choices are forced: $x_{k+1}$ is a GD step from $y_k$, and $y_k$ is a specific convex combination of the model's centre $v_k$ and $x_k$.

Objects (lec17 Def 1.1, Thm 1.2): $\{\phi_k,\lambda_k\}$ is an estimating sequence of $f$ if $f^*\le\phi_k(x)\le(1-\lambda_k)f(x)+\lambda_k\phi_0(x)$ for all $x$ (5). If moreover $f(x_k)\le\phi_k^*$ (10), then
$$f(x_k)-f^*\le\lambda_k(\phi_0(x^*)-f^*)\qquad(11).$$

The algorithm (lec17 Table 1, three-sequence version), with $x_0=v_0$, $\alpha_0\in(0,1)$:
$$y_k=\alpha_kv_k+(1-\alpha_k)x_k,\qquad x_{k+1}=y_k-\tfrac1L\nabla f(y_k),\qquad v_{k+1}=v_k-\tfrac1{\alpha_kL}\nabla f(y_k),\qquad \alpha_{k+1}^2=(1-\alpha_{k+1})\alpha_k^2 .$$
With $\gamma_0=L$ (so $\alpha_0=\frac{\sqrt5-1}2$) and $\phi_0(x)=f(x_0)+\frac L2\|x-x_0\|^2$:
$$\boxed{f(x_k)-f^*\le\frac{4}{(k+\sqrt5)^2}\Big(f(x_0)-f^*+\frac L2\|x_0-x^*\|^2\Big)}\qquad(56)$$

Two-sequence (momentum) form (lec17 Table 2; rec08-sol Ex 2.1): $x_{k+1}=y_k-\frac1L\nabla f(y_k)$, $y_{k+1}=x_{k+1}+\beta_k(x_{k+1}-x_k)$, with $\beta_k=\frac{\alpha_{k+1}(1-\alpha_k)}{\alpha_k}=\frac{t_k-1}{t_{k+1}}\to1$, where $t_k=1/\alpha_k$.

Read it as: GD's guarantee uses one tangent plane at a time. Nesterov keeps a running weighted average of all past tangent planes (folded into one quadratic) and pays for it with one extra vector, $v_k$. The certificate $f(x_k)\le\phi_k^*$ is what turns "the model is getting accurate" into "the iterate is getting good".

## Why it works

1. **The rate from the sandwich (Thm 1.2).** $f(x_k)-f^*\le\phi_k(x)-f^*\le(1-\lambda_k)(f(x)-f^*)+\lambda_k(\phi_0(x)-f^*)$ for all $x$ (12). Put $x=x^*$. Convexity is not needed for this step (Remark 1.3).
2. **Building the upper property (Thm 2.1).** Update by convex averaging with a tangent plane, $\phi_{k+1}=(1-\alpha_k)\phi_k+\alpha_k\ell_{y_k}$, where $\ell_y(x)=f(y)+\langle\nabla f(y),x-y\rangle\le f(x)$ by convexity (15). Induction with $\lambda_{k+1}=(1-\alpha_k)\lambda_k$, $\lambda_0=1$: $\phi_{k+1}\le(1-\alpha_k)[(1-\lambda_k)f+\lambda_k\phi_0]+\alpha_kf=(1-\lambda_{k+1})f+\lambda_{k+1}\phi_0$ (17)-(20). The query points $y_k$ are free here: $\ell_{y}\le f$ wherever you take it. This is why $y_k\ne x_k$ is allowed.
3. **Quadratic + linear = quadratic (Thm 3.1).** If $\phi_k=\phi_k^*+\frac{\gamma_k}2\|x-v_k\|^2$, completing the square (25)-(31) gives
$$\gamma_{k+1}=(1-\alpha_k)\gamma_k,\quad v_{k+1}=v_k-\frac{\alpha_k}{\gamma_{k+1}}\nabla f(y_k),\quad \phi_{k+1}^*=(1-\alpha_k)\phi_k^*+\alpha_kf(y_k)-\frac{\alpha_k^2}{2\gamma_{k+1}}\|\nabla f(y_k)\|^2+\alpha_k\langle\nabla f(y_k),v_k-y_k\rangle .$$
Since $\lambda_0=1$, $\gamma_k=\lambda_k\gamma_0$: the model flattens as fast as the weight on $\phi_0$ dies (Remark 3.2).
4. **Keeping the lower property forces two choices** (33)-(39). Assume $f(x_k)\le\phi_k^*$ and use the gradient inequality $f(x_k)\ge f(y_k)+\langle\nabla f(y_k),x_k-y_k\rangle$:
$$\phi_{k+1}^*\ge f(y_k)-\frac{\alpha_k^2}{2\gamma_{k+1}}\|\nabla f(y_k)\|^2+(1-\alpha_k)\Big\langle\nabla f(y_k),\frac{\alpha_k}{1-\alpha_k}(v_k-y_k)+(x_k-y_k)\Big\rangle .$$
   - Choice 1: set $\frac{\alpha_k^2}{2\gamma_{k+1}}=\frac1{2L}$ and $x_{k+1}=y_k-\frac1L\nabla f(y_k)$. Then the descent lemma gives $f(y_k)-\frac1{2L}\|\nabla f(y_k)\|^2\ge f(x_{k+1})$.
   - Choice 2: kill the cross term, $\frac{\alpha_k}{1-\alpha_k}(v_k-y_k)+(x_k-y_k)=0$, i.e. $y_k=\alpha_kv_k+(1-\alpha_k)x_k$ (39).
   - With these, $v_{k+1}=v_k-\frac1{\alpha_kL}\nabla f(y_k)$: the model centre takes an amplified step, $\frac1{\alpha_kL}>\frac1L$.
5. **Parameter recursion** (40)-(44). $\gamma_{k+1}=(1-\alpha_k)\gamma_k$ and $L\alpha_k^2=\gamma_{k+1}$ give $\alpha_{k+1}^2=(1-\alpha_{k+1})\alpha_k^2$. With $\gamma_0=L$, $\lambda_k=\gamma_k/\gamma_0=\alpha_{k-1}^2$.
6. **Why $1/k^2$** (46)-(55). Divide $\alpha_{k-1}^2=(1-\alpha_{k-1})\alpha_{k-2}^2$ by $\alpha_{k-1}^2\alpha_{k-2}^2$ and set $t_k=1/\alpha_k$: $t_k^2-t_k=t_{k-1}^2$ (49), so $t_k=\frac{1+\sqrt{1+4t_{k-1}^2}}2$ (50). Then $t_k^2-t_k+\frac14\ge t_{k-1}^2$ gives $t_k-\frac12\ge t_{k-1}$, so $t_k\ge t_0+\frac k2$ and $\alpha_k^2\le\frac4{(k+2/\alpha_0)^2}$ (51)-(55). $\gamma_0=L$ forces $\alpha_0^2+\alpha_0-1=0$, so $\alpha_0=\frac{\sqrt5-1}2$ and $2/\alpha_0=\sqrt5+1$. Plugging $\lambda_k=\alpha_{k-1}^2$ and $\phi_0^*=f(x_0)$ into Thm 4.2 gives (56).
7. **Eliminating $v$** (rec08-sol Ex 2.1). From $x_{k+1}=y_k-\frac1L\nabla f(y_k)$, $\frac1L\nabla f(y_k)=y_k-x_{k+1}$. Then $v_{k+1}=v_k-\frac1{\alpha_k}(y_k-x_{k+1})$, and with $v_k=\frac1{\alpha_k}(y_k-x_k)+x_k$ the $y_k$ terms cancel: $v_{k+1}=x_k+\frac{x_{k+1}-x_k}{\alpha_k}$. Substituting into $y_{k+1}=\alpha_{k+1}v_{k+1}+(1-\alpha_{k+1})x_{k+1}$ gives $\beta_k=\frac{\alpha_{k+1}(1-\alpha_k)}{\alpha_k}$.

## Variants and scaling up

- **Momentum form and heavy ball** (rec08-sol Ex 2.2). Eliminate $y$ too: $x_{k+1}=x_k+\beta_{k-1}(x_k-x_{k-1})-\frac1L\nabla f\big(x_k+\beta_{k-1}(x_k-x_{k-1})\big)$. Polyak's heavy ball $x_{k+1}=x_k+\beta(x_k-x_{k-1})-\frac1L\nabla f(x_k)$ differs in two ways. Nesterov takes the gradient at the look-ahead point $y_k$, and his $\beta_k$ increases to 1 instead of staying fixed. These two changes give the guaranteed $O(1/k^2)$ on all smooth convex $f$. Heavy ball is faster on quadratics with known spectrum, but has no such guarantee off them ([[momentum-heavy-ball]]). 18.S995 notes that $\beta_t=1-c/t$ with $c$ large enough generalises Nesterov's $c=3$ (sources/18.S995/optimization.pdf#p12), and that most Muon implementations use Nesterov momentum (#p8).
- **Strongly convex Nesterov (taught beyond the notes).** lec17 Table 3 only *states* $O((1-\sqrt{\mu/L})^k)$. Derivation (taught directly, following Nesterov 2018 §2.2, optional depth), using the same estimating-sequence argument with a stronger lower model. Average in $\ell_{y_k}(x)+\frac\mu2\|x-y_k\|^2\le f(x)$ instead of $\ell_{y_k}$:
  - Thm 2.1 goes through unchanged.
  - The curvature becomes $\gamma_{k+1}=(1-\alpha_k)\gamma_k+\alpha_k\mu$, and the centre becomes $\gamma_{k+1}v_{k+1}=(1-\alpha_k)\gamma_kv_k+\alpha_k\mu y_k-\alpha_k\nabla f(y_k)$.
  - The two forced choices become $L\alpha_k^2=\gamma_{k+1}$ and $y_k=\frac{\alpha_k\gamma_kv_k+\gamma_{k+1}x_k}{\gamma_k+\alpha_k\mu}$. With $\mu=0$ this reduces to (39).
  - Start at $\gamma_0=\mu$. Then $\gamma_k\equiv\mu$, $\alpha_k\equiv\sqrt{\mu/L}=1/\sqrt\kappa$, $\lambda_k=(1-1/\sqrt\kappa)^k$, and
$$f(x_k)-f^*\le\Big(1-\sqrt{\tfrac\mu L}\Big)^k\Big(f(x_0)-f^*+\frac\mu2\|x_0-x^*\|^2\Big).$$
  - Eliminating $v$ as in step 7 gives a constant momentum, $y_{k+1}=x_{k+1}+\frac{\sqrt\kappa-1}{\sqrt\kappa+1}(x_{k+1}-x_k)$. That is exactly the scheme in the rec08 notebook (sources/6.7220/rec08-nesterov.ipynb#cell22) and in Bubeck Thm 3.18, which proves $f(y_t)-f^*\le\frac{\alpha+\beta}2\|x_1-x^*\|^2e^{-(t-1)/\sqrt\kappa}$ (from paper: Bubeck 2015, arXiv 1405.4980).
  - Iteration count: $\sqrt\kappa\log(1/\epsilon)$ instead of GD's $\kappa\log(1/\epsilon)$.
- **Restart (taught directly, two lines from (56)).** If $f$ is $\mu$-strongly convex, then $\frac L2\|x_0-x^*\|^2\le\kappa\Delta_0$, so (56) gives $\Delta_k\le\frac{4(1+\kappa)}{k^2}\Delta_0$. Run the convex method for $k=\lceil\sqrt{8(1+\kappa)}\rceil$ steps, which halves $\Delta$, then restart from the last iterate. After $\log_2(\Delta_0/\epsilon)$ rounds you reach $\epsilon$, for a total of $O(\sqrt\kappa\log\frac1\epsilon)$ steps, with no knowledge of $\mu$ inside a round. Without restart, the convex method applied to a strongly convex problem does not use $\mu$. In the notebook's 1D quadratic example it oscillates and ends slower than GD (sources/6.7220/rec08-nesterov.ipynb#cell9, #cell10).
- **Lower bounds: why acceleration is optimal (facet; statements from Bubeck §3.5, from paper).** lec17 p8 says "no first-order algorithm can be better", and lec19 Remark 2.3 calls $O(LD^2/T^2)$ optimal; neither proves it. Take any method with $x_{s+1}\in x_1+\mathrm{span}\{\nabla f(x_1),\dots,\nabla f(x_s)\}$.
  - Smooth convex: for $t\le\frac{n-1}2$ there is a convex $\beta$-smooth $f$ with $\min_{s\le t}f(x_s)-f^*\ge\frac{3\beta\|x_1-x^*\|^2}{32(t+1)^2}$ (Bubeck Thm 3.14). The hard function is $f(x)=\frac\beta8x^\top A_{2t+1}x-\frac\beta4x^\top e_1$, with $A_k=\mathrm{tridiag}(-1,2,-1)$, the 1D Dirichlet Laplacian ([[discrete-laplacian-spectrum]]).
  - Strongly convex: $f(x_t)-f^*\ge\frac\alpha2\big(\frac{\sqrt\kappa-1}{\sqrt\kappa+1}\big)^{2(t-1)}\|x_1-x^*\|^2$ for a scaled version of the same operator plus $\frac\alpha2\|x\|^2$ on $\ell_2$ (Bubeck Thm 3.15).
  - The span argument (scope of the facet; constants not required): starting from $x_1=0$, $\nabla f$ is tridiagonal times $x$ minus $e_1$, so each gradient reveals one new coordinate and $x_s\in\mathrm{span}(e_1,\dots,e_{s-1})$. Information moves one grid cell per step, and the far half of the chain still carries error. For quadratics the span is a Krylov space, so this is the same min-max polynomial bound as [[krylov-polynomial-argument]] and [[chebyshev-acceleration]].
  - Nonsmooth sibling: Nemirovski-Yudin ([[subgradient-method]]).
- **Acceleration under noise** (lec19 Remark 2.3, p5): in the stochastic setting, accelerated variants improve the condition-number dependence but not the $\sigma^2/T$ term ([[sgd-analysis]]).
- **Composite / FISTA.** Replace the GD step by a prox-gradient step: pset6 Q1.7, $x_{t+1}=\mathrm{prox}_{\frac1{L_f}r}(y_t-\frac1{L_f}\nabla f(y_t))$, $\alpha_{t+1}=\frac{1+\sqrt{1+4\alpha_t^2}}2$ (this is lec17's $t_k$ recursion (50), with $\alpha_0=1$). Content homed in [[proximal-gradient]].
- **Linear coupling reading (taught directly; Allen-Zhu-Orecchia, not in the notes).** The $v$-update is an aggressive dual-averaging (mirror) step of size $\frac1{\alpha_kL}$. The $x$-update is a conservative GD step. $y_k$ couples them ([[mirror-descent-bregman]]).

## Recognition

- "Same oracle as GD, want $1/k^2$ or $\sqrt\kappa$": estimating sequence / momentum with a look-ahead gradient.
- A proof that maintains an invariant "model minimum $\ge$ iterate value" and a contraction factor $\lambda_k$: estimating-sequence argument.
- A recursion $t_k^2-t_k=t_{k-1}^2$ or $\alpha_{k+1}^2=(1-\alpha_{k+1})\alpha_k^2$: Nesterov's sequence. Show $t_k\ge t_0+k/2$ by completing the square.
- Telling apart from heavy ball: where the gradient is evaluated ($y_k$ or $x_k$), and whether the coefficient is fixed or increasing.
- Telling apart from CG: CG chooses its step and momentum adaptively and needs no $L,\mu$, but it is optimal only for quadratics ([[conjugate-gradient]]).
- "Why can't any first-order method do better?": the zero-chain / tridiagonal Laplacian lower bound.

## Applications

- **Full derivation** [exam review: "write the iterates of accelerated gradient"]: Def 1.1, Thm 1.2, Thm 2.1, Thm 3.1, (33)-(44), Tables 1-2, Thm 4.2, (46)-(56) (lec17 p1-p8; sources/6.7220/lec26-final-review.pdf#p7, #p14).
- **Three to two sequences** [rec, official solution]: $\beta_k=\frac{\alpha_{k+1}(1-\alpha_k)}{\alpha_k}$ (rec08 Ex 2.1 = lec17 Ex 4.1, sources/6.7220/rec08-sol.pdf#p2).
- **Nesterov vs heavy ball** [rec, official solution]: three-term recurrence; the look-ahead gradient; increasing $\beta_k\to1$ (rec08 Ex 2.2, sources/6.7220/rec08-sol.pdf#p3).
- **Notebook** [rec; read as data, not run; figures not viewed]:
  - Invariant $f(x_k)\le\phi_k^*$ and the flattening model $\phi_k$ on a 1D quadratic ($\gamma_0=L$, $\alpha_0$ golden) (sources/6.7220/rec08-nesterov.ipynb#cell7, #cell8).
  - Convex AGM oscillates on a 1D quadratic and ends slower than GD (#cell9, #cell10).
  - The three-sequence and two-sequence versions agree to $1.6\times10^{-14}$ (#cell13).
  - Trajectories on $\mathrm{diag}(50,1)$, and with a larger step (#cell15, #cell17).
  - GD vs AGM vs heavy ball on convex $\mathrm{diag}(100,1,0)$, strongly convex $\mathrm{diag}(100,10,1)$, regularised logistic regression and a coupled quartic. Heavy ball is tuned with $\eta=\frac4{(\sqrt L+\sqrt\mu)^2}$, $\beta=(\frac{\sqrt L-\sqrt\mu}{\sqrt L+\sqrt\mu})^2$. Cell 21 says this tuning is faster than AGM on quadratics but loses its advantage, and can diverge, off them (#cell18, #cell19, #cell21, #cell22, #cell23, #cell25).
- **Step-size fragility** [rec, notebook]: on $\frac12Lx^2$ with $\eta\in\{1,1.4,1.8,2.1\}/L$, GD is stable below $2/L$, but AGM "becomes unstable sooner" (sources/6.7220/rec08-nesterov.ipynb#cell27, #cell28). The threshold is derived here (taught directly). On an eigenvalue $\lambda$ with momentum $\beta$, $x_{k+1}=(1-\eta\lambda)[(1+\beta)x_k-\beta x_{k-1}]$. The root $z=-1$ of $z^2-(1-\eta\lambda)(1+\beta)z+(1-\eta\lambda)\beta$ gives the boundary, so the iteration is stable iff $0<\eta\lambda<\frac{2(1+\beta)}{1+2\beta}$. This tends to $\frac43$ as $\beta\to1$, so $\eta=1.4/L$ eventually diverges. Heavy ball's threshold is $\eta\lambda<2(1+\beta)$ (S995, sources/18.S995/optimization.pdf#p9; [[edge-of-stability-central-flows]] has the momentum EoS thresholds).
- **FISTA on the Lasso** [pset, bonus, official solution]: $A\in\mathbb R^{100\times110}$, $x_{true}=e_3-e_7$, $\lambda=1$, 200 iterations from $\mathbf 1$. The accelerated method beats prox-gradient ($O(1/t^2)$ vs $O(1/t)$), has small non-monotone oscillations, and recovers the support (pset6 Q1.7(d)-(e), sources/6.7220/pset6-sol.pdf#p2, #p3, #p4).
- **Why $\sqrt\kappa$ is the right target** (cross-course): on the discrete Laplacian, $\kappa=O(N^2)$, so GD needs $O(N^2)$ iterations, while AGM and CG need $O(N)$ ([[discrete-laplacian-spectrum]], [[conjugate-gradient]]).

Note (errata): lec17 (4), (14), (15) write $\langle f(y),x-y\rangle$ for $\langle\nabla f(y),x-y\rangle$. lec17 p5 writes $v_{k+1}=v_k-\frac{2\alpha_k}{(1-\alpha_k)\gamma_k}\nabla f(y_k)$ with a stray 2 (correct: $\frac{\alpha_k}{(1-\alpha_k)\gamma_k}=\frac{\alpha_k}{\gamma_{k+1}}$, as in (24)). lec17 (48) reads $t_{k-2}^2=t_{k-1}^2-t_k$, which should be $-t_{k-1}$ ((49) is right). Table 2 (and the final-review slide) gives the momentum as $(\frac1{\alpha_k}-1)$; it should be $\alpha_{k+1}(\frac1{\alpha_k}-1)$ (rec08-sol p2, notebook cell 1), and Table 2 omits $y_0=x_0$. Thm 4.2 has $\lambda_k=\prod_{i=0}^{k}(1-\alpha_i)$, which should be $\prod_{i=0}^{k-1}$, and is missing a word ("algorithm with converges"). Remark 3.2 says "curvature $\gamma_k$ of $\phi_{k+1}$", meaning $\phi_k$. pset6 Q1.7 (5) prints the momentum $\frac{\alpha_t-1}{\alpha_t+1}$, while the lecture-consistent (Beck-Teboulle) coefficient is $\frac{\alpha_t-1}{\alpha_{t+1}}$. They are asymptotically similar ($\approx1-c/t$), but do not teach the printed one as canonical. pset6 Q1.7 also calls FISTA "an acceleration of the proximal point method"; it accelerates proximal gradient. Notation: lec17 indexes by $k$ and uses $c=\mu/L$ in Table 3. pset6's $\alpha_t\ge1$ is lec17's $t_k$.

## Facets

- statement
- derivation
- recognition
- applications
- estimate-sequence-rate
- convex-update-rule
- query-point-decoupling
- quadratic-model-closed-form
- invariant-two-choices
- nesterov-sequence-tk
- golden-ratio-alpha0
- three-to-two-sequence-momentum
- nesterov-vs-heavy-ball
- strongly-convex-constant-momentum
- restart-to-linear
- sqrt-kappa-iteration-count
- lower-bound-krylov-span
- non-monotone-step-fragility
- fista-composite

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
