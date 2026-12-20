---
id: subdifferential-calculus
title: Computing subdifferentials of nonsmooth convex functions
areas: [6.7220]
prereqs: [convex-separation-farkas]
confusable: []
shares_idea: [convex-conjugate-duality, kkt-conditions, proximal-gradient, tangent-normal-cone-optimality]
sources: [sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p1, sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p2, sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p3, sources/6.7220/rec09.pdf#p1, sources/6.7220/rec09.pdf#p2, sources/6.7220/rec09.pdf#p3, sources/6.7220/rec09-sol.pdf#p1, sources/6.7220/rec09-sol.pdf#p2, sources/6.7220/pset5-sol.pdf#p1, sources/6.7220/pset5-sol.pdf#p2, sources/6.7220/pset5-sol.pdf#p3, sources/6.7220/pset5-sol.pdf#p4, sources/6.7220/pset5-sol.pdf#p5, sources/6.7220/pset6-sol.pdf#p1, sources/6.7220/pset6-sol.pdf#p2, sources/6.7220/pset6-sol.pdf#p3, sources/6.7220/rec11-sol.pdf#p3, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p5, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p6, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p5, sources/6.7220/lec26-final-review.pdf#p15]
---

## Statement

The move: to get $\partial f(x_0)$, find every slope of an affine minorant of $f$ that touches it at $x_0$. In practice you do this by rules:
- show $\subseteq$ by testing the subgradient inequality at a few well-chosen points;
- show $\supseteq$ by checking candidates, or by taking convex combinations of known subgradients;
- split separable sums coordinatewise;
- use the active set for a max of affine functions;
- for a support function, use $\partial\sigma_S(x)=\arg\max_{y\in S}\langle x,y\rangle$.

Then read off optimality ($0\in\partial f$) and differentiability ($\partial f$ is a singleton).

Definition (lec18 Def 1.2 (4); first met in lec10 §3.1): for convex $f$, $g\in\partial f(x_0)$ iff
$$f(x)\ge f(x_0)+\langle g,x-x_0\rangle\quad\forall x\in\mathrm{dom}f .$$
Rules (lec18 Ex 1.3-1.6, rec09, pset5 Q2):
$$\boxed{\partial\max_k\{a_k^\top x+b_k\}(x_0)=\mathrm{conv}\{a_k:k\in I(x_0)\},\qquad \partial\sigma_S(x)=\arg\max_{y\in S}\langle x,y\rangle\ \ (S\ \text{closed convex})}$$
plus: $\partial f(x_0)$ is nonempty, convex and compact at $x_0\in\mathrm{int\,dom}f$ (Thm 1.5); at the boundary it can be unbounded, e.g. $\partial\delta_{[0,1]}(0)=(-\infty,0]$, a normal cone (Ex 1.6). For separable sums, $\partial(f_1(x_1)+f_2(x_2))=\partial f_1\times\partial f_2$ (rec09-sol Ex 1.1(b)(i)).

Read it as: a subgradient is a supporting hyperplane of the epigraph. At a kink there is a whole fan of them, and $\partial f$ is that fan. Easy inclusions come from plugging in points. The hard inclusion is always a separation argument: a slope outside the candidate set would be separated from it by a direction along which the subgradient inequality fails.

## Why it works

1. **Test points give "$\subseteq$".** ReLU at 0: $g\in\partial f(0)$ means $\max\{x,0\}\ge gx$ for all $x$. At $x=1$ this gives $g\le1$; at $x=-1$ it gives $g\ge0$. Conversely, every $g\in[0,1]$ works case by case, so $\partial f(0)=[0,1]$ (lec18 Ex 1.3; rec09-sol Ex 1.1(a)).
2. **Convex combinations give "$\supseteq$" for a max of affines.** For $k\in I(x_0)$, $f(x)\ge a_k^\top x+b_k=f(x_0)+a_k^\top(x-x_0)$. Average these inequalities with weights $\alpha_k$ to get the subgradient inequality for $\sum\alpha_ka_k$ (lec18 Ex 1.4; rec09-sol Ex 1.1(c)).
3. **Separation gives the reverse inclusion (filled in; the notes say "can you complete the proof?").** Suppose $g_0\in\partial f(x_0)$ but $g_0\notin C=\mathrm{conv}\{a_k\}_{k\in I(x_0)}$. Strong separation gives $d$ with $\langle g_0,d\rangle>\max_{k\in I(x_0)}\langle a_k,d\rangle$. For small $s>0$ the active set at $x_0+sd$ stays inside $I(x_0)$, so $f(x_0+sd)=f(x_0)+s\max_{k\in I}\langle a_k,d\rangle<f(x_0)+s\langle g_0,d\rangle$. This contradicts the subgradient inequality.
4. **Support function rule** (pset5 Q2(a), the hard direction). Take $y^*\in\partial f(x)$ with $f=\sigma_S$.
   - Use positive homogeneity, $f(\alpha x)=\alpha f(x)$, and $f(0)=0$.
   - $z=0$ in the subgradient inequality gives $\langle y^*,x\rangle\ge f(x)$.
   - $z=2x$ gives $\langle y^*,x\rangle\le f(x)$.
   - So equality holds, and the inequality reduces to $f(z)\ge\langle y^*,z\rangle$ for all $z$.
   - If $y^*\notin S$, strictly separate: some $p$ has $\langle y^*,p\rangle>\max_{y\in S}\langle y,p\rangle=f(p)$, a contradiction. Hence $y^*\in S$ attains the max.
   - The other inclusion: if $y\in S$ attains the max at $x$, then $f(z)\ge\langle y,z\rangle=f(x)+\langle y,z-x\rangle$.
   - This is the Fenchel-Young equality case $y\in\partial f(x)\iff f(x)+f^*(y)=\langle y,x\rangle$ (lec10 Thm 3.1 (26)) with $f=\sigma_S=\delta_S^*$ (the link is taught directly; [[convex-conjugate-duality]]).
5. **Optimality and differentiability.** $0\in\partial f(x^*)$ iff $x^*$ minimises $f$: put $g=0$ in the definition. $f$ is differentiable at $x$ iff $\partial f(x)$ is a singleton $\{\nabla f(x)\}$ (lec10 p6, property 1; the converse is used in pset5 Q3(a)).

## Variants and scaling up

- **Nonzero subgradients at the optimum.** $\partial|x|(0)=[-1,1]$ contains $0$ but also much else, so "drive the subgradient to zero" is not a stopping rule in nonsmooth optimisation (lec18 §2.1). This is the root of the subgradient method's $1/\sqrt T$ ([[subgradient-method]], residual $\rho=\Theta(L^2)$).
- **$\ell_1$ and the Lasso.** $(\partial\|x\|_1)_i=\{\mathrm{sign}(x_i)\}$ if $x_i\ne0$ and $[-1,1]$ if $x_i=0$, so $\partial F(x)=A^\top(Ax-b)+\lambda\partial\|x\|_1$ (pset6 Q1.6, sources/6.7220/pset6-sol.pdf#p2). The sum rule for smooth plus convex is used without proof.
- **Prox closed forms by cases.** Solve $\frac1h(v-x)\in\lambda\partial|x|$ in three cases ($v>h\lambda$, $v<-h\lambda$, $|v|\le h\lambda$) to get soft-thresholding $\mathrm{sign}(v)\max\{|v|-h\lambda,0\}$ (rec11-sol Ex 2.1(b), sources/6.7220/rec11-sol.pdf#p3; pset6 Q1.1, #p1). This is the subdifferential route into [[proximal-gradient]].
- **Normal cones.** $\partial\delta_C(x)=N_C(x)$ (lec18 Ex 1.6), so constrained optimality "$0\in\nabla f+N_C$" is a subdifferential sum ([[tangent-normal-cone-optimality]], [[kkt-conditions]]).
- **Expectations.** $\mathbb E[\partial_xF(x;\xi)]\subseteq\partial f(x)$ for $f=\mathbb E_\xi F(\cdot;\xi)$; this is the unbiasedness used by the stochastic subgradient method (lec19 §3.1, p5; [[sgd-analysis]]).
- **Value functions.** Subgradients of the perturbation function are dual optimal multipliers (lec10 §3.2; [[convex-conjugate-duality]], [[value-function-perturbation]]).

## Recognition

- "Compute $\partial f(x_0)$" for a max, a norm, an indicator, or a function given as a sup of linear maps: test points, active set, separation.
- A function defined piecewise whose pieces look like $\sqrt{x^\top Mx}$ and linear functions: suspect a support function of an intersection, rescale to a disk, and use Cauchy-Schwarz (pset5 Q1).
- "Is $f$ differentiable at $x$?" for convex $f$: is $\partial f(x)$ a singleton?
- Deriving a prox or an optimality condition with $|\cdot|$, $\|\cdot\|_1$ or constraints: write "$0\in$" and split into cases.

## Applications

- **ReLU** [rec, official solution]: both inclusions for $\partial\max\{x,0\}(0)=[0,1]$ (lec18 Ex 1.3, p2; rec09 Ex 2.1(a), sources/6.7220/rec09.pdf#p2, sources/6.7220/rec09-sol.pdf#p1).
- **Separable sum** [rec, official solution]: $f=|x|+2|y|$ has $\partial f(1,0)=\{1\}\times[-2,2]$, by the coordinatewise sum rule and scaling (lec18 Ex 2.1, p3; rec09-sol Ex 1.1(b)(i), sources/6.7220/rec09-sol.pdf#p1, #p2).
- **Max of affines** [rec, optional, official solution for $\supseteq$]: (lec18 Ex 1.4, p2; sources/6.7220/rec09.pdf#p3; sources/6.7220/rec09-sol.pdf#p2).
- **Support function of an ellipse cut by a half-plane** [pset, official solution]: $f=\sqrt{x_1^2+3x_2^2}$ on $|x_2|\le x_1$, $\frac{x_1+3|x_2|}2$ otherwise, equals $\max\{\langle x,y\rangle:y_1^2+\frac13y_2^2\le1,\ y_1\ge\frac12\}$.
  - Rescale $u_2=y_2/\sqrt3$ and use Cauchy-Schwarz to get the unconstrained maximiser $\tilde y=\frac{(x_1,3x_2)}{\sqrt{x_1^2+3x_2^2}}$. It satisfies $y_1\ge\frac12$ iff $x_1\ge|x_2|$. Otherwise $y_1=\frac12$ and $y_2=\pm\frac32$.
  - Convex as a sup of linear maps.
  - Four cases for $\partial f$: $\partial f(0)=S$; a singleton on the smooth cone; $\{(\frac12,\frac32\mathrm{sgn}x_2)\}$ when $|x_2|>x_1$; the flat edge $\{\frac12\}\times[-\frac32,\frac32]$ on $x_2=0,x_1<0$ (pset5 Q1-Q2, sources/6.7220/pset5-sol.pdf#p1, #p2, #p3, #p4, #p5).
- **Singleton $\Rightarrow$ differentiable** [pset, official solution]: shows that every GD-line-search iterate in pset5 Q3 is a smooth point (sources/6.7220/pset5-sol.pdf#p5; continued in [[descent-lemma-rate-hierarchy]]).
- **Lasso subgradient and soft-thresholding** [pset/rec, official solution] (sources/6.7220/pset6-sol.pdf#p1, #p2, #p3; sources/6.7220/rec11-sol.pdf#p3).
- **Exam review**: "What is a subgradient? What is the subdifferential?" (sources/6.7220/lec26-final-review.pdf#p15).

Note (errata): lec18 (4) writes $\lambda^\top(x-x_0)$ for $g^\top(x-x_0)$. Ex 1.3 says "there always exists a point $x<$ such that" with the "0" missing (and the argument shown covers only $g<0$; $g>1$ needs a point $x>0$). Ex 1.4 mixes indices $k$ and $t$ ($a_t$ for $a_k$). pset6 Q1.1 uses $\mathrm{sgn}(0)=1$, which is harmless there.

## Facets

- statement
- derivation
- recognition
- applications
- affine-minorant-definition
- nonempty-compact-at-interior
- boundary-normal-cone
- test-point-inclusion
- convex-combination-inclusion
- separable-sum-rule
- max-rule-active-set
- reverse-inclusion-by-separation
- support-function-argmax
- positive-homogeneity-trick
- singleton-iff-differentiable
- zero-in-subdifferential
- nonzero-subgradients-at-optimum
- l1-subdifferential
- expectation-of-subdifferentials

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
