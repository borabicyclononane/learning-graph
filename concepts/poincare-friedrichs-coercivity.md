---
id: poincare-friedrichs-coercivity
title: Proving coercivity: Poincare-Friedrichs and friends
areas: [C6.4]
prereqs: [sobolev-weak-derivatives, weak-formulation-lax-milgram]
confusable: [dirichlet-form-poincare]
shares_idea: [dirichlet-form-poincare, discrete-laplacian-spectrum, min-max-rayleigh, greens-functions-distributions, spectral-contraction]
sources: [sources/C6.4/farrell-notes.pdf#p18, sources/C6.4/farrell-notes.pdf#p40, sources/C6.4/farrell-notes.pdf#p41, sources/C6.4/farrell-notes.pdf#p42, sources/C6.4/farrell-notes.pdf#p43, sources/C6.4/farrell-notes.pdf#p44, sources/C6.4/farrell-notes.pdf#p50, sources/C6.4/farrell-notes.pdf#p59, sources/C6.4/farrell-notes.pdf#p60, sources/C6.4/farrell-notes.pdf#p86, sources/C6.4/farrell-notes.pdf#p124, sources/6.7720/lec20.pdf#p3, sources/18.303/Lec7.pdf#p2, sources/18.303/Lecture36.pdf#p1]
---

## Statement

The move: to show a gradient-energy form is coercive in the **full** $H^1$ norm, **control $\|u\|_{L^2}$ by $\|\nabla u\|_{L^2}$ using whatever pins $u$ down**: Dirichlet data on part of the boundary, or zero mean. Write $u$ as the integral of its derivative from where it is pinned, apply Cauchy-Schwarz, integrate. The best constant is $1/\lambda_1$ for the Laplacian with those boundary conditions, so coercivity is a **spectral gap above the kernel**.

- **Thm 5.1.4 (Poincaré-Friedrichs).** $\Omega$ bounded Lipschitz, $\Gamma_D\subset\partial\Omega$ closed with nonzero measure, $V=\{v\in H^1(\Omega):v|_{\Gamma_D}=0\}$. There is $K(\Omega,\Gamma_D)<\infty$ with
$$\int_\Omega u^2\,dx\le K\int_\Omega|\nabla u|^2\,dx\quad\forall u\in V.\ (5.1.25)$$
- **1D (Thm 5.1.1):** on $V=\{v\in H^1(0,1):v(0)=0\}$, $\|v'\|^2\ge\alpha'\|v\|^2$ with $\alpha'=2$ (5.1.13, 5.1.18), hence $a(v,v)=\|v'\|^2\ge\alpha\|v\|^2_{H^1}$ with $\alpha=\frac{\alpha'}{\alpha'+1}=\frac23$. On an interval of length $L$: $\alpha'=2/L^2$, $\alpha=\frac2{L^2+2}$.

$$\boxed{\|u\|^2_{L^2}\le K\|\nabla u\|^2_{L^2}\ \Longrightarrow\ a(u,u)=\|\nabla u\|^2_{L^2}\ \ge\ \tfrac1{1+K}\,\|u\|^2_{H^1},\qquad K_{\rm best}=\frac1{\lambda_1}}$$

Read it as: the only way to have small gradient energy and large $L^2$ mass is to be nearly constant, and the boundary condition (or mean-zero constraint) forbids nonzero constants. Without it the form is not coercive: $v\equiv1$ has $a(v,v)=0$ (p41).

## Why it works

**1D proof (5.1.14-5.1.18), the template.**
1. Write the point value as an energy pairing: $v(t)=\int_0^tv'(x)\,dx=\int_0^1v'(x)w_t'(x)\,dx=a(v,w_t)$ with $w_t(x)=\min(x,t)$ (5.1.15), whose weak derivative is the indicator of $[0,t]$ (5.1.16). So $w_t$ is the $a$-Riesz representer of $v\mapsto v(t)$ ([[riesz-map-dual-space]]), i.e. the Green's function of $-d^2/dx^2$ with $v(0)=0$, $v'(1)=0$ ([[greens-functions-distributions]]).
2. Cauchy-Schwarz: $|v(t)|\le\|v'\|\,\|w_t'\|=\sqrt t\,\|v'\|$ (5.1.17).
3. Integrate in $t$: $\|v\|^2=\int_0^1v(t)^2dt\le\int_0^1t\,dt\,\|v'\|^2=\frac12\|v'\|^2$ (5.1.18).
4. Convert to the full norm: $\|v\|^2_{H^1}=\|v\|^2+\|v'\|^2\le(\frac1{\alpha'}+1)\|v'\|^2$, so $\alpha=\frac{\alpha'}{\alpha'+1}$.

**nD box argument** (the notes quote Thm 5.1.4 from Brenner & Scott Prop 5.3.4 without proof; taught directly for $\Gamma_D=\partial\Omega$). Put $\Omega$ inside a slab $0<x_1<L$ and extend $u\in H^1_0(\Omega)$ by zero (take $u$ smooth with compact support, then use density).
1. $u(x_1,x')=\int_0^{x_1}\partial_1u(s,x')\,ds$, so $|u(x)|^2\le x_1\int_0^L|\partial_1u(s,x')|^2ds$ (Cauchy-Schwarz).
2. Integrate over $x_1\in(0,L)$ and over $x'$: $\int|u|^2\le\frac{L^2}2\int|\partial_1u|^2\le\frac{L^2}2\int|\nabla u|^2$. So $K\le L^2/2$; integrating from the nearer face of the slab improves this to $L^2/8$.
3. For $\Gamma_D$ only part of $\partial\Omega$, the proof is by contradiction plus compactness (Rellich); this is the version the notes cite, and it is stated, not proved here.

**Sharp constant** (taught directly). $K_{\rm best}=\sup_{u\in V}\frac{\int u^2}{\int|\nabla u|^2}=\frac1{\lambda_1}$, the reciprocal of the smallest eigenvalue of $-\nabla^2$ with the same boundary conditions (Rayleigh quotient, [[min-max-rayleigh]]). 1D with $v(0)=0$, $v'(1)=0$: $\lambda_1=\pi^2/4$ ($\sin\frac{\pi x}2$), so the sharp $K=4/\pi^2\approx0.405$ against the notes' $1/2$. Dirichlet at both ends of $(0,L)$: $K=L^2/\pi^2$. Constants scale like $L^2$ because $\nabla$ carries one power of $1/L$.

**Mean-zero (Poincaré-Neumann / Wirtinger).** The notes state that the pure Neumann problem is well-posed on $V=\{v\in H^1:\int_\Omega v=0\}$ (5.2.3) by "a similar Poincaré inequality, the Poincaré-Neumann inequality" (p43). Taught directly: the best constant is $1/\mu_2$, $\mu_2$ the first nonzero Neumann eigenvalue (constants are the $\mu_1=0$ eigenspace, which the mean-zero constraint removes); on $(0,L)$, $\mu_2=(\pi/L)^2$ ($\cos\frac{\pi x}L$).

## Variants and scaling up

- **Completing the square instead of Poincaré** (§5.3): for $-u''+u'+u$ with no Dirichlet data, $a(v,v)=\int v'^2+v'v+v^2=\frac12\int(v'^2+v^2)+\frac12\int(v'+v)^2\ge\frac12\|v\|^2_{H^1}$ (5.3.8-5.3.10). A zeroth-order term does the pinning.
- **Good Helmholtz**: $a$ is the $H^1$ inner product, $\alpha=1$ with no Poincaré needed (6.4.7).
- **Advection-diffusion** (§7.7): $-\varepsilon\nabla^2u+b\cdot\nabla u=f$, $u|_\Gamma=0$, $\mathrm{div}\,b\le0$. Taught directly: $\int(b\cdot\nabla v)v=\frac12\int b\cdot\nabla(v^2)=-\frac12\int(\mathrm{div}\,b)v^2\ge0$ (boundary term vanishes), so $a(v,v)\ge\varepsilon\|\nabla v\|^2\ge\frac\varepsilon{1+K}\|v\|^2_{H^1}$. With a reaction term $c$, the condition is $c-\frac12\mathrm{div}\,b\ge0$. Coercivity scales like $\varepsilon$ while continuity scales like $|b|$: the Péclet blow-up in [[galerkin-cea-quasioptimality]].
- **Stokes** (Rem 14.6.2): Poincaré-Friedrichs makes the $H^1$ seminorm a norm on $H^1_0(\Omega;\mathbb R^n)$, so $a=\int\nabla u:\nabla v$ is coercive with constant 1 in that norm. Same reason $H^1_0$ carries the inner product $\int\nabla u\cdot\nabla v$ (Ex 2.2.5) and $|u|_{H^1}$ is a norm on $H^1_0$ (p86).
- **Elasticity**: coercivity of $\int\lambda\,\mathrm{div}u\,\mathrm{div}v+2\mu\varepsilon(u):\varepsilon(v)$ needs Korn's inequality, again with $|\Gamma_D|>0$ (vocab, p59 fn 7).
- **Element-wise Poincaré** (taught directly): on a cell of size $h$, $u-I_hu$ vanishes at both ends, which gives $\|(u-I_hu)'\|\le\frac h\pi\|u''\|$; this is the engine of [[fe-interpolation-error-estimates]].
- **Discrete version**: the FD/FE Dirichlet Laplacian has smallest eigenvalue $\frac4{h^2}\sin^2\frac{\pi h}2\to\pi^2$ on $(0,1)$, a mesh-uniform discrete Poincaré constant ([[discrete-laplacian-spectrum]]).
- **Markov chains** (6.7720 lec20): $C\,\mathrm{Var}_\mu(f)\le\mathcal E_P(f,f)$ with best $C$ = spectral gap. Same inequality, with the mean-zero (Neumann-type) constraint removing the constant kernel ([[dirichlet-form-poincare]]); the $L^2(\pi)$ contraction of mean-zero functions in [[spectral-contraction]] uses the same gap.

## Recognition

- A Lax-Milgram proof stalls at "$a(v,v)$ controls only $\|\nabla v\|$": reach for Poincaré, with whichever constraint kills constants.
- Pure Neumann or periodic problem: mean-zero space plus Poincaré-Neumann, and a compatibility condition on the data.
- "How does the coercivity constant depend on the domain?": $K\sim L^2$, sharp $K=1/\lambda_1$.
- First-order terms in $a$: integrate $v\,\partial_iv=\frac12\partial_i(v^2)$ by parts, or complete the square.
- Telling apart: Dirichlet trace zero (Friedrichs, $1/\lambda_1^{D}$) vs mean zero (Neumann/Wirtinger, $1/\mu_2$) vs Markov chain variance (gap).

## Applications

- **1D proof, $\alpha=2/3$, $L$-scaling, non-coercivity without BC** (sources/C6.4/farrell-notes.pdf#p40, sources/C6.4/farrell-notes.pdf#p41).
- **Thm 5.1.4 statement** (sources/C6.4/farrell-notes.pdf#p42); **pure Neumann mean-zero space** (sources/C6.4/farrell-notes.pdf#p43); **completing the square** (sources/C6.4/farrell-notes.pdf#p44); **good Helmholtz $\alpha=1$** (sources/C6.4/farrell-notes.pdf#p50).
- **Advection-diffusion constants** $C=\sqrt{\varepsilon^2+\sum_i\|b_i\|^2_{L^\infty}}$ (7.7.5), $\alpha$ (7.7.6), $C/\alpha$ (7.7.7) (sources/C6.4/farrell-notes.pdf#p59, sources/C6.4/farrell-notes.pdf#p60).
- **$H^1_0$ inner product** (sources/C6.4/farrell-notes.pdf#p18); **seminorm is a norm on $H^1_0$** (sources/C6.4/farrell-notes.pdf#p86); **Stokes coercivity** (sources/C6.4/farrell-notes.pdf#p124).
- **Markov-chain Poincaré inequality** $C\cdot\mathrm{Var}_\mu(f)\le\mathcal E_P(f,f)$ (Def 2) (sources/6.7720/lec20.pdf#p3).
- **18.303**: $\langle u,\hat Au\rangle=\int c|u'|^2+p|u|^2>0$ for $u\ne0$ when $c>0$, $p\ge0$ with Dirichlet BCs, the "elliptic" (positive-definite) case (sources/18.303/Lec7.pdf#p2); coercivity is what passes from $\|\cdot\|_A$ to $\|\cdot\|$ in the FEM convergence sketch (sources/18.303/Lecture36.pdf#p1).
- **Worked example** (taught directly): on $(0,1)$ with $v(0)=0$, $v=x$ gives $\|v\|^2/\|v'\|^2=\frac13\le\frac12$; the extremal $v=\sin\frac{\pi x}2$ gives $\frac{1/2}{(\pi^2/4)(1/2)}=\frac4{\pi^2}\approx0.405$, the sharp constant, so the notes' $\frac12$ loses about 20%.

Note (errata, my check): (7.7.6) gives $\alpha=\varepsilon/\sqrt{1+K^2}$. With Thm 5.1.4's $K$ (a bound on $\int u^2/\int|\nabla u|^2$) the derivation above gives $\alpha=\varepsilon/(1+K)$; with Süli's convention $\|u\|\le K\|\nabla u\|$ it gives $\varepsilon/(1+K^2)$. Neither has the square root. The conclusion $C/\alpha\sim\mathrm{Pe}$ for $\varepsilon\ll1$ is unaffected.

## Facets

- statement
- derivation
- recognition
- applications
- 1d-proof-via-wt
- wt-is-green-function
- alpha-equals-alpha-prime-over-alpha-prime-plus-1
- constant-scales-with-L2
- no-bc-no-coercivity
- box-argument-nd
- sharp-constant-first-eigenvalue
- dirichlet-vs-mean-zero-kills-kernel
- poincare-neumann-wirtinger
- completing-square-reaction
- advection-coercivity-div-b
- seminorm-is-norm-on-h10
- korn-vocab
- markov-chain-poincare-analogue

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
