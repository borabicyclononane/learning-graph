---
id: sgd-analysis
title: Stochastic (sub)gradient methods: the distance recursion in expectation
areas: [6.7220]
prereqs: [subgradient-method, descent-lemma-rate-hierarchy]
confusable: [langevin-discretization, sgd-noisy-quadratic]
shares_idea: [sgd-noisy-quadratic, synchronous-coupling-ula, gd-quadratic-stability, momentum-heavy-ball, optional-stopping, martingale-concentration, subgradient-method]
sources: [sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p4, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p5, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p6, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p7, sources/6.7220/rec09.pdf#p1, sources/6.7220/rec09.pdf#p2, sources/6.7220/rec09.pdf#p3, sources/6.7220/rec09-sol.pdf#p1, sources/6.7220/rec09-sol.pdf#p2, sources/6.7220/rec09-sol.pdf#p3, sources/6.7220/rec09-sol.pdf#p4, sources/6.7220/lec26-final-review.pdf#p7, sources/6.7220/lec26-final-review.pdf#p17, https://arxiv.org/abs/2507.11746]
---

## Statement

The move: with an unbiased stochastic oracle, run the subgradient distance recursion in conditional expectation. Unbiasedness turns the cross term into the optimality gap, and $\mathbb E[\|g_t\|^2\mid x_t]$ becomes the coefficient of $h_t^2$. What that coefficient does near $x^*$ decides the regime. Call its limit the residual $\rho$.
- If $\rho=0$, a constant step works and the rate is $O(1/T)$.
- If $\rho>0$ (gradient noise, or a non-singleton subdifferential), the steps must shrink like $1/\sqrt T$ and the rate is $O(1/\sqrt T)$.

Setting (lec19 Assumption 2.1): $f=\mathbb E_\xi f(\cdot;\xi)$ is convex and $L$-smooth; $\mathbb E[g_t\mid x_t]=\nabla f(x_t)$; $\mathbb E[\|g_t-\nabla f(x_t)\|^2\mid x_t]\le\sigma^2$; SGD is $x_{t+1}=x_t-hg_t$; $D=\|x_0-x^*\|$; $\bar x_T=\frac1T\sum_{t<T}x_t$.

$$\mathbb E[\|x_{t+1}-x^*\|^2\mid x_t]\le\|x_t-x^*\|^2-2h_t\,(f(x_t)-f^*)+h_t^2\,\mathbb E[\|g_t\|^2\mid x_t]\qquad\text{(lec19 §4)}$$
$$\boxed{\mathbb E f(\bar x_T)-f^*\le\frac{D^2}{hT}+h\sigma^2\quad(h\le 1/L)}\qquad\text{(lec19 Thm 2.2 (12), (15))}$$
With $h=\frac D{\sigma\sqrt T}$ (valid when it is $\le\frac1L$, i.e. $T\ge(LD/\sigma)^2$; otherwise use $h=1/L$), this gives $\frac{2D\sigma}{\sqrt T}$. For the nonsmooth stochastic case (Assumption 3.1: $\mathbb E[g_t\mid x_t]\in\partial f(x_t)$, $\mathbb E[\|g_t\|^2\mid x_t]\le M^2$): $\mathbb E[\min_{t<T}f(x_t)]-f^*\le\frac{DM}{\sqrt T}$ with $h=\frac D{M\sqrt T}$ (Thm 3.3).

Read it as: optimisation error $D^2/(hT)$ falls with $h$, and noise error $h\sigma^2$ rises with it. Balancing them costs a square root in $T$. Noise and nonsmoothness are the same obstacle seen through the distance recursion: in both, $\mathbb E\|g_t\|^2$ does not vanish at the optimum.

## Why it works

1. **Expand and condition** (lec19 (13)). $\|x_{t+1}-x^*\|^2=\|x_t-x^*\|^2-2h\langle g_t,x_t-x^*\rangle+h^2\|g_t\|^2$. Given $x_t$, only $g_t$ is random. So $\mathbb E[\langle g_t,x_t-x^*\rangle\mid x_t]=\langle\nabla f(x_t),x_t-x^*\rangle$ and $\mathbb E[\|g_t\|^2\mid x_t]\le\|\nabla f(x_t)\|^2+\sigma^2$ (bias-variance; it holds with equality when the variance is exactly $\sigma^2$).
2. **Split the cross term** between convexity and co-coercivity: $2h\langle\nabla f(x_t),x_t-x^*\rangle\ge h(f(x_t)-f^*)+\frac hL\|\nabla f(x_t)\|^2$. Convexity gives $\langle\nabla f(x_t),x_t-x^*\rangle\ge f(x_t)-f^*$. Co-coercivity with $\nabla f(x^*)=0$ gives $\langle\nabla f(x_t),x_t-x^*\rangle\ge\frac1L\|\nabla f(x_t)\|^2$. Co-coercivity is proved in [[descent-lemma-rate-hierarchy]]; lec19 only states it.
3. **Drop the gradient term.** The $\|\nabla f\|^2$ coefficient is $-(\frac hL-h^2)\le0$ when $h\le1/L$. What remains is $\mathbb E[\|x_{t+1}-x^*\|^2\mid x_t]\le\|x_t-x^*\|^2-h(f(x_t)-f^*)+h^2\sigma^2$ (lec19 p4-p5; rec09-sol Ex 1.2(b)(i), p3).
4. **Tower, telescope, Jensen.** Take full expectation (tower property), sum $t=0..T-1$, and drop $\mathbb E\|x_T-x^*\|^2\ge0$: $h\sum_t\mathbb E[f(x_t)-f^*]\le D^2+h^2T\sigma^2$ (14). Convexity gives $f(\bar x_T)\le\frac1T\sum f(x_t)$, which yields (15).
5. **Nonsmooth stochastic (Thm 3.3).** Same expansion. Use $\mathbb E[\langle g_t,x_t-x^*\rangle\mid x_t]\ge f(x_t)-f^*$ (the subgradient inequality applied to the expected subgradient) and $\mathbb E\|g_t\|^2\le M^2$. Telescope: $2\sum h_t\mathbb E[f(x_t)-f^*]\le D^2+M^2\sum h_t^2$. With constant $h=\frac D{M\sqrt T}$ this gives $\frac{D^2}{hT}=\frac{DM}{\sqrt T}$.
6. **The residual picture** (lec19 §4). Let $\rho=\limsup_{x_t\to x^*}\mathbb E\|g_t\|^2$.
   - Smooth deterministic: $\|\nabla f\|^2\le2L(f-f^*)\to0$, so $\rho=0$. The $h^2$ term is absorbed: the recursion becomes $-2h(1-hL)(f(x_t)-f^*)$, so any constant $h<1/L$ (e.g. $h=\frac1{2L}$, giving $-h(f-f^*)$) runs forever, and the rate is $O(LD^2/T)$. At exactly $h=1/L$ this bound degenerates to $0$; there use the co-coercivity split of step 3 with $\sigma=0$ instead (taught directly; lec19 §4 says $h_t\le1/L$).
   - Smooth stochastic: $\rho=\sigma^2$, rate $O(\sigma D/\sqrt T)$.
   - Nonsmooth deterministic: $\rho=\Theta(L^2)$ (e.g. $|x|$ at 0), rate $O(LD/\sqrt T)$.
   - Nonsmooth stochastic: $\rho=\Theta(M^2)$, rate $O(MD/\sqrt T)$.
   - When $\rho>0$, a constant step accumulates $Th^2\rho$, which forces $h\sim1/\sqrt T$. So noise costs SGD a power of $T$, but costs the subgradient method nothing in order: it already paid for nonsmoothness.

## Variants and scaling up

- **Two meanings of "stochastic subgradient"** (lec19 §3.1). (i) Random selection from $\partial f(x_t)$: every draw is a valid subgradient. (ii) A noisy estimator $g_t\in\partial_xF(x_t;\xi_t)$ with $f=\mathbb E F$: draws need not be subgradients of $f$, only their mean is, via $\mathbb E[\partial_xF(x;\xi)]\subseteq\partial f(x)$. The proof uses only $\mathbb E[g_t\mid x_t]\in\partial f(x_t)$, so pathwise inequalities hold only in expectation in case (ii).
- **Diminishing steps** $h_t=\frac D{M\sqrt{t+1}}$ need no horizon and cost a $\log T$ factor (lec19 Remark 3.4).
- **Lower bound and acceleration** (lec19 Remark 2.3). $\Omega(\sigma D/\sqrt T)$ is the best worst-case rate of any stochastic first-order method on smooth convex $f$. Accelerated SGD improves the condition-number dependence but not the $\sigma^2/T$ term ([[nesterov-acceleration]]). With $\sigma=0$, (15) returns GD's $O(1/T)$.
- **High-probability bounds (not in the course; default: no facet).** The noise terms $\langle g_t-\mathbb E[g_t\mid x_t],x_t-x^*\rangle$ are martingale differences, so Azuma/Freedman upgrades the expectation bound ([[martingale-concentration]]). The recursion is a supermartingale-type drift inequality ([[optional-stopping]]).
- **Instance-dependent SGD (18.S995).** Noise floors, schedules, averaging and critical batch size on quadratics live in [[sgd-noisy-quadratic]]. This concept is the worst-case convex-analysis side. Iterate averaging $\bar x_T$ here averages out noise; 18.S995 averages momentum iterates to cancel oscillation ([[momentum-heavy-ball]]).
- **Telling apart from Langevin (stretch, taught directly).** SGD's noise enters as $h\xi$ (variance $h^2\sigma^2$), and it is driven out by $h\to0$, so iterates collapse to $x^*$. ULA injects $\sqrt{2h}\,\xi$ (variance $2h$), so the chain spreads out to $e^{-f}$ instead ([[langevin-discretization]]; the same squared-distance expansion appears in [[synchronous-coupling-ula]]).
- **Extrapolation on top of SGD** (stretch; from paper: Saad's acceleration review §8.1-8.3, arXiv 2507.11746, not checked here): RRE/Anderson-type extrapolation applied to SGD iterates, with an MNIST experiment ([[anderson-acceleration]]).

## Recognition

- Unbiased noisy gradients and a convexity assumption: run the distance recursion in conditional expectation, then use the tower property and Jensen on $\bar x_T$.
- "Why $1/\sqrt T$ and not $1/T$?": read off the $h^2$ coefficient and ask whether it vanishes at $x^*$.
- A rate of the form $\frac{A}{hT}+hB$: balance at $h=\sqrt{A/(BT)}$, check any step-size cap (here $h\le1/L$), and get $2\sqrt{AB/T}$.
- An oracle that returns "wrong directions" that are right on average: interpretation (ii); the proof still works.

## Applications

- **SGD rate via the distance recursion** [rec, official solution]: steps 1-4, and the validity condition $T\ge(LD/\sigma)^2$ (rec09 Ex 2.2(b), sources/6.7220/rec09.pdf#p3; sources/6.7220/rec09-sol.pdf#p3, #p4).
- **The $\pm1$ paradox** [rec, official solution]: $F(x;\xi)=\xi x$ with $\xi$ uniform on $\pm1$ gives $f\equiv0$ and $\partial f=\{0\}$. Every draw $\pm1\notin\partial f$, yet $\mathbb E g_t=0$. Here $M=1>L=0$ (interpretation (ii)); sampling from $\partial f$ would give $M=L=0$ (lec19 Ex 3.2, p6; rec09 Ex 2.2(a), sources/6.7220/rec09.pdf#p3; sources/6.7220/rec09-sol.pdf#p2, #p3).
- **Why noise and nonsmoothness give the same rate** [rec, official solution]: the $\rho$ argument (rec09 Ex 2.2(c); sources/6.7220/rec09-sol.pdf#p4; residual table at sources/6.7220/rec09.pdf#p2 and lec19 p7).
- **Stochastic subgradient rate** (lec19 Thm 3.3, Remark 3.4, p6).
- **Exam review**: "Explain how stochastic gradient is different from deterministic gradient"; "Why is the rate $1/\sqrt T$ vs $1/T$ for deterministic GD?" (sources/6.7220/lec26-final-review.pdf#p7, #p17).

Note (errata): lec19 Thm 3.3's proof cites "nonexpansiveness of projection" for an unprojected algorithm (true with equality; the projected version is meant). lec19 §4 Case 1 attributes $\|\nabla f\|^2\le2L(f-f^*)$ to Thm 2.2, but it comes from the descent lemma at $x-\frac1L\nabla f(x)$; rec09-sol p4 attributes it to co-coercivity, which also does not give it directly. lec19 §4 Case 1 says that with $h_t\le1/L$ the recursion "collapses (roughly)" to $-h(f-f^*)$ using only $\|\nabla f\|^2\le2L(f-f^*)$; that needs $h\le\frac1{2L}$ (at $h=1/L$ the bound gives no decrease), while $h=1/L$ is fine via the co-coercivity split. rec09-sol Ex 1.2(c) writes "balancing $D^2/(hT)$ against $h\rho T$"; it should be $h\rho$ (or $D^2$ against $Th^2\rho$). rec09-sol numbers the exercises 1.1-1.2, while rec09 numbers them 2.1-2.2.

## Facets

- statement
- derivation
- recognition
- applications
- unbiased-oracle-assumptions
- conditional-expectation-recursion
- co-coercivity-split
- drop-gradient-term-h-le-1-over-L
- jensen-averaged-iterate
- optimization-vs-noise-error
- step-validity-condition
- stochastic-subgradient-rate
- two-interpretations
- plus-minus-one-paradox
- residual-coefficient-rho
- smooth-gradient-norm-vanishes
- persistent-subgradient-norm
- acceleration-vs-variance
- stochastic-lower-bound

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
