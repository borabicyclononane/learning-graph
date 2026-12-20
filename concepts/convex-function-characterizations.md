---
id: convex-function-characterizations
title: First- and second-order tests of convexity (restrict to a line)
areas: [6.7220]
prereqs: []
confusable: [convexity-calculus]
shares_idea: [exponential-family, mirror-descent-bregman, proximal-point-resolvent]
sources: [sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p2, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p3, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p4, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p5, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p6, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p7, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p8, sources/6.7220/lec04-geometric-optimality-condition.pdf#p3, sources/6.7220/lec05-constraint-qualifications.pdf#p2, sources/6.7220/lec05-constraint-qualifications.pdf#p8, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p6, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p7, sources/6.7220/rec02-sol.pdf#p2, sources/6.7220/rec02-sol.pdf#p3, sources/6.7220/rec03-sol.pdf#p3, sources/6.7220/pset1.pdf#p5, sources/6.7220/pset1-sol.pdf#p10, sources/6.7220/pset1-sol.pdf#p11, sources/6.7220/pset1-sol.pdf#p12, sources/6.7220/pset3-sol.pdf#p8]
---

## Statement

The move: to test convexity of a differentiable $f$, or to use it, **restrict to a line** $g(\lambda)=f(y+\lambda(x-y))$ and do 1-D calculus. Convexity is then equivalent to each of: every tangent plane is a global underestimator; $\nabla f$ is monotone; $\nabla^2f\succeq0$.

lec03 Thm 3.7. Let $f$ be continuously differentiable on an **open** convex set $\Omega\subseteq\mathbb R^n$. Then $f$ is convex on $\Omega$ iff either of
- Gradient inequality: $f(x)\ge f(y)+\langle\nabla f(y),x-y\rangle$ for all $x,y\in\Omega$;
- Monotone gradient: $\langle\nabla f(x)-\nabla f(y),x-y\rangle\ge0$ for all $x,y\in\Omega$;

and, if $f$ is also twice differentiable, iff $\nabla^2f(x)\succeq0$ for all $x\in\Omega$.
$$\boxed{f(x)\ge f(y)+\langle\nabla f(y),x-y\rangle\iff\langle\nabla f(x)-\nabla f(y),x-y\rangle\ge0\iff\nabla^2f\succeq0}$$

Read it as: in 1-D, convex means the slope $g'$ is nondecreasing, which means $g''\ge0$, which means the function lies above its tangent lines. The multivariate statements are those 1-D facts applied along every line.

## Why it works

The proof chain (lec03 p6-7), with $g(\lambda)=f(y+\lambda(x-y))$, $g'(\lambda)=\langle\nabla f(y+\lambda(x-y)),x-y\rangle$:

1. **Jensen ⇒ gradient inequality.** Jensen gives $\lambda(f(x)-f(y))\ge f(y+\lambda(x-y))-f(y)$ (14). Divide by $\lambda\in(0,1)$ and let $\lambda\to0$: the right side tends to the directional derivative in direction $x-y$, which equals $\langle\nabla f(y),x-y\rangle$ **because $\Omega$ is open**, so $f$ is differentiable at $y$ (17).
2. **Gradient inequality ⇒ Jensen.** Apply it at $z=\lambda x+(1-\lambda)y$ toward $x$ and toward $y$: $f(x)\ge f(z)+(1-\lambda)\langle\nabla f(z),x-y\rangle$ (18), $f(y)\ge f(z)-\lambda\langle\nabla f(z),x-y\rangle$ (19). Then $\lambda\cdot$(18)$+(1-\lambda)\cdot$(19) cancels the gradient terms and gives Jensen.
3. **Gradient inequality ⇒ monotone gradient.** Write it from $y$ to $x$ and from $x$ to $y$ and add (20)-(21).
4. **Monotone gradient ⇒ gradient inequality.** $g'(\lambda)-g'(0)=\frac1\lambda\langle\nabla f(y+\lambda(x-y))-\nabla f(y),\lambda(x-y)\rangle\ge0$ (24), so $g(1)-g(0)=\int_0^1g'(t)\,dt\ge g'(0)$, which is the gradient inequality.
5. **Monotone gradient ⇒ Hessian PSD.** With $g(\alpha)=f(x+\alpha d)$: monotonicity gives $\alpha(g'(\alpha)-g'(0))\ge0$, so $g''(0)=\lim_{\alpha\downarrow0}\frac{g'(\alpha)-g'(0)}\alpha\ge0$, i.e. $d^\top\nabla^2f(x)d\ge0$ for all $d$ (31)-(33). Again $0$ must be interior to the domain of $g$, which is where openness enters.
6. **Hessian PSD ⇒ gradient inequality.** Lagrange remainder: $g(1)=g(0)+g'(0)+\frac12g''(\bar\lambda)$ with $g''(\bar\lambda)=(x-y)^\top\nabla^2f(\cdot)(x-y)\ge0$ (34).

Taylor in two forms is the tool: the Peano form $f(x)=f(x_0)+\langle\nabla f(x_0),x-x_0\rangle+h(x)\|x-x_0\|$, $h\to0$, for first-order arguments, and the Lagrange form for second-order ones (lec03 p4-5).

## Variants and scaling up

- **Strict versions**: $\nabla^2f\succ0$ ⇒ strictly convex (used for $\log\det$ below); the converse fails ($x^4$) (taught directly).
- **Local = global** (lec03 Thm 2.1): for convex problems a local minimizer is global; the proof moves along the segment toward a better point.
- **Stationary ⇒ global min**: if $\nabla f(x^*)=0$ for convex $f$, the gradient inequality at $x^*$ gives $f(x)\ge f(x^*)$ (lec04 Thm 2.1(2)). The constrained version is [[tangent-normal-cone-optimality]] for convex problems.
- **Boundary points.** Differentiability is defined only at interior points (lec03 Def 3.1). The notes give three workarounds: extend the domain, work in the affine hull (entropy on the simplex), or use directional derivatives $f'(x;d)$ (lec03 Def 3.3). Directional derivatives come back for nonsmooth functions ([[subgradient-method]]).
- **PSD tests** (lec03 Prop 3.6): PD iff all eigenvalues $>0$ iff all *leading* principal minors $>0$; PSD iff all eigenvalues $\ge0$ iff all principal minors $\ge0$ (leading ones are not enough for PSD).
- **Bregman divergence** $D_f(x,y)=f(x)-f(y)-\langle\nabla f(y),x-y\rangle\ge0$ is exactly the gap in the gradient inequality ([[mirror-descent-bregman]]). **Monotone gradient** is the prototype monotone operator ([[proximal-point-resolvent]]).
- Strong convexity and $L$-smoothness (quantitative versions of these inequalities) are not in lec03; they belong to [[descent-lemma-rate-hierarchy]].

## Recognition

- A smooth explicit function, "is it convex?": compute $g''$ along a line, or the Hessian, and test PSD.
- A proof that needs "the function lies above its linearization" as one step (CQ proofs, KKT sufficiency, optimality of stationary points): the gradient inequality.
- Two gradient inequalities added together: monotonicity (also the start of most contraction proofs for gradient methods).
- A $C^1$ but not $C^2$ function (Huber): use the nondecreasing-derivative test.

## Applications

- **Logistic loss** $\ell(x)=\log(1+e^{-x})$: $\ell''=e^{-x}/(1+e^{-x})^2\ge0$ [rec] (rec02-sol p2, official solution, sources/6.7220/rec02-sol.pdf#p2).
- **Huber loss** is $C^1$ but not $C^2$; convex because $\ell_\delta'$ is nondecreasing [rec] (sources/6.7220/rec02-sol.pdf#p3).
- **[pset] pset1 P4.1, $f=\log\det\begin{pmatrix}x_1&x_2\\x_2&x_3\end{pmatrix}$** on $\{x_1>0,D=x_1x_3-x_2^2>0\}$ (official solution): $\nabla^2f=M/D^2$, and the leading minors of $-M$ are $x_3^2$, $2x_3^2D$, $2D^3$, all positive, so $f$ is strictly concave (sources/6.7220/pset1-sol.pdf#p10, sources/6.7220/pset1-sol.pdf#p11, sources/6.7220/pset1-sol.pdf#p12).
- **Quadratic-over-linear** $x^2/y$: the Hessian has positive trace and zero determinant, so it is PSD (pset3-sol P3.1, sources/6.7220/pset3-sol.pdf#p8). $\|x-z\|^2$ has Hessian $2I$ [rec] (rec03-sol Ex 3.1(4), sources/6.7220/rec03-sol.pdf#p3).
- **Log-sum-exp** is listed as convex without proof (lec03 §4.2(2), sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p8). Filled in (taught directly): $\nabla^2\log\sum_ie^{x_i}=\mathrm{diag}(p)-pp^\top$ with $p=\mathrm{softmax}(x)$, and $v^\top(\mathrm{diag}(p)-pp^\top)v=\mathrm{Var}_p(v)\ge0$. This is the $\nabla^2\log Z=\mathrm{Cov}$ fact of [[exponential-family]].
- **Inside longer proofs**: Slater ⇒ MFCQ uses $g_i(x_s)\ge g_i(x)+\langle\nabla g_i(x),x_s-x\rangle$ (lec05 Thm 4.14, sources/6.7220/lec05-constraint-qualifications.pdf#p8; [[constraint-qualifications]]); KKT sufficiency uses convexity of $L(\cdot,\lambda^*)$ and $\nabla_xL=0$ (lec06 Thm 4.8, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p7; [[kkt-conditions]]); sufficiency of the geometric condition for convex problems (lec05 Thm 2.3, sources/6.7220/lec05-constraint-qualifications.pdf#p2).

Note (errata): lec03 Thm 3.7 assumes "a continuously differentiable convex function" in its hypothesis and then lists conditions equivalent to convexity; the word "convex" in the hypothesis is redundant.

## Facets

- statement
- derivation
- recognition
- applications
- restrict-to-a-line
- gradient-inequality
- monotone-gradient
- hessian-psd
- jensen-to-gradient-needs-open-domain
- local-is-global
- stationary-implies-global-min
- psd-tests-minors-eigenvalues
- taylor-peano-vs-lagrange
- directional-derivative
- differentiability-only-at-interior-points

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
