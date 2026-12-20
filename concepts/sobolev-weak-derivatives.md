---
id: sobolev-weak-derivatives
title: Weak derivatives and Sobolev spaces: choosing the space
areas: [C6.4]
prereqs: []
confusable: [greens-functions-distributions]
shares_idea: [integration-by-parts-trick, greens-functions-distributions]
sources: [sources/C6.4/farrell-notes.pdf#p21, sources/C6.4/farrell-notes.pdf#p22, sources/C6.4/farrell-notes.pdf#p23, sources/C6.4/farrell-notes.pdf#p24, sources/C6.4/farrell-notes.pdf#p25, sources/C6.4/farrell-notes.pdf#p26, sources/C6.4/farrell-notes.pdf#p27, sources/C6.4/farrell-notes.pdf#p28, sources/C6.4/farrell-notes.pdf#p29, sources/C6.4/farrell-notes.pdf#p30, sources/C6.4/farrell-notes.pdf#p31, sources/C6.4/farrell-notes.pdf#p42, sources/C6.4/farrell-notes.pdf#p57, sources/C6.4/farrell-notes.pdf#p81, sources/C6.4/farrell-notes.pdf#p85, sources/C6.4/farrell-notes.pdf#p86, sources/18.303/delta_notes.pdf#p4, sources/18.303/delta_notes.pdf#p6, sources/18.303/Lecture4.pdf#p1]
---

## Statement

The move: when a function is not classically differentiable, **define its derivative by duality against smooth test functions** (integration by parts with no boundary terms is the definition). Then **choose the solution space by asking which integrals the weak form needs to be finite**, and use Sobolev embeddings to decide when point values (hence Lagrange interpolation) make sense.

- **Def 3.1.5 / 3.2.3 (weak derivative).** $f\in L^1_{loc}(\Omega)$ has weak derivative $D^\alpha f=g\in L^1_{loc}(\Omega)$ if
$$\boxed{\int_\Omega g\,\phi\,dx=(-1)^{|\alpha|}\int_\Omega f\,\phi^{(\alpha)}\,dx\quad\forall\phi\in C_0^\infty(\Omega)}\ (3.2.4)$$
Weak derivatives are unique up to a set of measure zero (Thm 3.1.6).
- **Sobolev spaces** (Def 3.3.1-3.3.2): $\|f\|_{W^k_p}=\big(\sum_{|\alpha|\le k}\|D^\alpha f\|^p_{L^p}\big)^{1/p}$; $W^k_p$ is Banach (Thm 3.3.3), $H^k=W^k_2$ is Hilbert (Thm 3.3.4). Seminorm $|u|_{W^k_p}$ keeps only $|\alpha|=k$ (11.1.2); $\|u\|^2_{H^1}=\|u\|^2_{L^2}+|u|^2_{H^1}$ (11.1.3).
- **Thm 3.4.2 (Sobolev's inequality).** $\Omega$ Lipschitz, $k\ge n$ if $p=1$ or $k>n/p$ if $p>1$: $\|u\|_{L^\infty}\le C\|u\|_{W^k_p}$ and $u$ has a continuous representative. For $p=2$: $k>n/2$, so $H^1\subset C$ in 1D, $H^1\not\subset C$ but $H^2\subset C$ in 2D and 3D (Ex 3.4.6).
- **$H^1_0(\Omega)=\{u\in H^1(\Omega):u|_\Gamma=0\}$ (3.5.1)** is "the right space" for $-\nabla^2u=f$, $u|_\Gamma=0$.

Read it as: integration replaces pointwise evaluation, so a function only needs as many derivatives as the integrals in the weak form use; the dimension decides whether that is enough to evaluate at a point.

## Why it works

- **Definition = integration by parts.** For $f\in C^1(a,b)$ and $\phi$ vanishing at $a,b$: $\int f'\phi=-\int f\phi'$ (3.1.1). The right side makes sense for any locally integrable $f$, so it becomes the definition. $C_0^\infty$ test functions kill the boundary terms.
- **Gluing (Ex 3.1.8-3.1.9).** For $f=|x|$ on $(-1,1)$, split at 0 and integrate by parts on each piece: $\int_{-1}^1f\phi'=-\int f'\phi+(f\phi)(0^-)-(f\phi)(0^+)$ (3.1.9). The interface terms cancel because $f$ is continuous, so $f'=\mathrm{sign}(x)$ weakly. Any continuous piecewise-differentiable function is weakly differentiable the same way, which is why continuous piecewise polynomials are in $H^1$.
- **Jumps fail (Ex 3.1.10).** For $\mathrm{sign}(x)$ the only candidate is $f'\equiv0$, but the interface terms are $(f\phi)(0^-)-(f\phi)(0^+)=-2\phi(0)\ne0$. So no $L^1_{loc}$ function works. (Taught directly: the distributional derivative exists and is $2\delta_0$, a measure, not a function; this is the line between Farrell's weak derivative and 18.303's distributional derivative.)
- **Why $H^1_0$ for Poisson (§3.5).** (1) $f,v\in L^2$ makes $F(v)=\int fv$ bounded; (2) $u|_\Gamma=0$ is the strongly imposed BC; (3) first weak derivatives are needed to write $\nabla u,\nabla v$; (4) square-integrable derivatives make $a(u,v)=\int\nabla u\cdot\nabla v$ finite by Cauchy-Schwarz.
- **Conformity.** A piecewise smooth function is in $H^1$ iff it is continuous (Ex 3.4.3, citing Braess Thm 5.2); it is in $H^2$ iff it is $C^1$, since all its first derivatives must be in $H^1$ (§10.2). Hence $H^2_0$ problems (biharmonic) need $C^1$ elements.
- **Point values.** Lagrange interpolation evaluates $u$ at nodes, so the interpolation estimate requires $u\in H^2$ at least, which ensures $u\in C$ (p57); in 2D an $H^1$ function need not be continuous (taught directly: $\log\log(1/|x|)$ near 0 has finite Dirichlet energy, since $\int_0^{r_0}\frac{dr}{r\log^2(1/r)}<\infty$, but is unbounded).

## Variants and scaling up

- **Lebesgue spaces** (§2.5) measure allowed blow-up: $x^{-q}\in L^p(0,1)$ iff $q<1/p$ (Ex 2.5.7); elements are a.e.-equivalence classes and cannot be evaluated pointwise (Rem 2.5.4); Hölder (Thm 2.5.8); on bounded $\Omega$, $L^q\subset L^p$ for $p<q$ (Thm 2.5.10); $\log x\in L^p(0,1)$ for all finite $p$ but not $L^\infty$ (Ex 2.5.11).
- **Higher embeddings** (Cor 3.4.7): $k-m>n/p$ gives $C^m$. Non-examinable Thm 3.4.8: $W^k_p\subset L^q$ for $q\le p^*=np/(n-kp)$ when $kp<n$; e.g. $H^1\subset L^6$ in 3D.
- **Vector spaces** $H(\mathrm{div})$, $H(\mathrm{curl})$ (Ex 2.2.6-2.2.7): only the divergence or curl must be square integrable (vocab).
- **Trace space** (vocab): inhomogeneous Dirichlet data must lie in $H^{1/2}(\Gamma_D)$; evaluating an $H^1$ function on the boundary "loses half an order of regularity" (p42, fn 3). Neumann data in $H^{-1/2}=(H^{1/2})^*$ (§6.4).
- **18.303's view**: a "Sobolev space for this $\hat A$" is the subset of the Hilbert space where $\langle u,\hat Au\rangle$ is finite (Lecture 4); the weak form requires $\hat Au=f$ only against test functions, with $u$ in "an appropriate Sobolev space" (delta notes §5). The distributional derivative $f'\{\phi\}=f\{-\phi'\}$ is "sometimes also called a weak derivative" there ([[greens-functions-distributions]]).

## Recognition

- A solution with a kink, corner singularity or discontinuous coefficient: ask in which $H^k$ it lives.
- "Is this finite element space conforming?": continuity across facets for $H^1$, $C^1$ for $H^2$.
- "Does Lagrange interpolation / point evaluation make sense?": Sobolev's inequality with $k>n/2$.
- Choosing $V$ for a weak form: count the derivatives on $u$ and $v$ after integrating by parts, put Dirichlet data in the space.

## Applications

- **$|x|$ has weak derivative $\mathrm{sign}(x)$; $\mathrm{sign}$ has none** (Ex 3.1.8, 3.1.10) (sources/C6.4/farrell-notes.pdf#p26, sources/C6.4/farrell-notes.pdf#p27).
- **$L^p$ intuition, Hölder, inclusions** (sources/C6.4/farrell-notes.pdf#p21, sources/C6.4/farrell-notes.pdf#p22, sources/C6.4/farrell-notes.pdf#p23, sources/C6.4/farrell-notes.pdf#p24).
- **Bump function** $\Psi=\exp(-1/(1-x^2))$ on $|x|<1$ is in $C_0^\infty(-2,2)$ (Ex 3.1.3) (sources/C6.4/farrell-notes.pdf#p25).
- **Sobolev norms, embeddings, examples by dimension** (sources/C6.4/farrell-notes.pdf#p28, sources/C6.4/farrell-notes.pdf#p29, sources/C6.4/farrell-notes.pdf#p30, sources/C6.4/farrell-notes.pdf#p31).
- **Why $H^1_0$ is right for (Q)** (§3.5) (sources/C6.4/farrell-notes.pdf#p31).
- **$H^{1/2}$ trace data for lifting** (sources/C6.4/farrell-notes.pdf#p42); **interpolation needs $u\in H^2$** (sources/C6.4/farrell-notes.pdf#p57).
- **Biharmonic in $H^2_0$ needs $C^1$ elements** (sources/C6.4/farrell-notes.pdf#p81).
- **Seminorms, $|\cdot|_{H^1}$ is a norm on $H^1_0$** (sources/C6.4/farrell-notes.pdf#p85, sources/C6.4/farrell-notes.pdf#p86).
- **Distributional derivative of a step is $\delta$**; jumps give deltas (sources/18.303/delta_notes.pdf#p4); weak form of a PDE (sources/18.303/delta_notes.pdf#p6); Sobolev space as the domain where $\langle u,\hat Au\rangle$ is finite (sources/18.303/Lecture4.pdf#p1).
- **Worked example** (taught directly from Ex 3.1.8): the hat $\phi(x)=\max(0,1-|x|)$ on $(-1,1)$ is continuous and piecewise linear, so $\phi'=1$ on $(-1,0)$, $-1$ on $(0,1)$ weakly, $|\phi|^2_{H^1}=2$, $\|\phi\|^2_{L^2}=2/3$; $\phi\in H^1$ but $\phi'$ has a jump, so $\phi\notin H^2$ ($\phi''=-2\delta_0$ only as a distribution).

Note (errata): the embedding examples (3.4.5)-(3.4.6) and Ex 3.4.4-3.4.5 write $\subset C(\Omega)$ (checked on the rendered p30); with the bound (3.4.3) and a Lipschitz domain the continuous representative extends to $C(\bar\Omega)$, which is what point evaluation at boundary nodes needs.

## Facets

- statement
- derivation
- recognition
- applications
- weak-derivative-definition
- uniqueness-ae
- abs-x-example
- sign-has-no-weak-derivative
- weak-vs-distributional-derivative
- piecewise-c0-in-h1
- piecewise-c1-in-h2
- sobolev-norms-and-seminorms
- h10-and-gradient-inner-product
- embedding-k-gt-n-over-p
- h1-not-in-C-2d
- lp-blowup-x-to-minus-q
- lp-equivalence-classes
- four-reasons-for-h10
- trace-space-vocab

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
