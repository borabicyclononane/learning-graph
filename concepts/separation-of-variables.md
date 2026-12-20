---
id: separation-of-variables
title: Separation of variables: product ansatz for eigenfunctions in symmetric domains
areas: [18.303]
prereqs: [eigenfunction-expansion, pde-operators-as-linear-algebra]
confusable: [eigenfunction-expansion]
shares_idea: [kronecker-sum-separable-operators, symmetry-simultaneous-eigenfunctions, waveguide-modes-evanescent, min-max-rayleigh]
sources: [sources/18.303/Lecture8.pdf#p1, sources/18.303/Lecture9.pdf#p1, sources/18.303/Lecture10.pdf#p1, sources/18.303/separation.pdf#p1, sources/18.303/separation.pdf#p2, sources/18.303/separation.pdf#p3, sources/18.303/separation.pdf#p4, sources/18.303/separation.pdf#p5, sources/18.303/Lec9.pdf#p1, sources/18.303/Lec9.pdf#p2, sources/18.303/Lec9.pdf#p3, sources/18.303/Lec9.pdf#p4, sources/18.303/Lec9.pdf#p5, sources/18.303/github-fall14/lecture-8.ipynb#cell4-cell28, sources/18.303/pset3.pdf#p1, sources/18.303/pset3.pdf#p2, sources/18.303/pset3.pdf#p3, sources/18.303/pset3sol.pdf#p2, sources/18.303/pset3sol.pdf#p3, sources/18.303/pset3sol.pdf#p4, sources/18.303/github-fall14/pset3-f14.ipynb#cell5-cell12, sources/18.303/waveguide.pdf#p1, sources/18.303/Lecture29.pdf#p1, sources/18.303/Lecture38.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_6.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_6.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_6.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_7.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_7.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_7.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_7.pdf#p5, sources/18.303/github-2023/lecture_notes/lecture_7.pdf#p6, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p7, sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p8, sources/18.303/github-2023/problem_sets/hw3_soln.pdf#p1, sources/18.303/github-2023/problem_sets/hw3_soln.pdf#p2, sources/18.303/github-2023/midterm/midterm_soln.pdf#p5, sources/18.303/github-2023/midterm/midterm_soln.pdf#p6, sources/18.303/github-2023/midterm/midterm_soln.pdf#p7, sources/18.303/github-2023/supp_material/practice_midterm.pdf#p1]
---

## Statement

The move: to **find** the eigenfunctions of a multi-dimensional operator, guess a product of one-variable functions, plug it in, divide by $u$, and argue that a sum of terms each depending on a different variable can only be constant. Each variable then gets its own 1D eigenproblem (sines, $e^{im\theta}$, $e^{ikz}$, Bessel), and the multi-D eigenvalue is assembled from the 1D separation constants. It works only when the coefficients, the domain and the BCs respect the product structure: a box, rotation, translation. Once the eigenfunctions are found, the PDE is solved by [[eigenfunction-expansion]] as usual; we never assume the **solution** is a product, only that it is a sum of products (sources/18.303/Lecture8.pdf#p1).

Engines (sources/18.303/separation.pdf#p4-p5, sources/18.303/Lec9.pdf#p1-p5):
- Box: $\nabla^2(XY)=\lambda XY\Rightarrow\frac{X''}X+\frac{Y''}Y=\lambda\Rightarrow X''=\alpha X,\ Y''=\beta Y,\ \alpha+\beta=\lambda$. Dirichlet on $L_x\times L_y$: $\sin\frac{n_x\pi x}{L_x}\sin\frac{n_y\pi y}{L_y}$, $\lambda=-\pi^2[(n_x/L_x)^2+(n_y/L_y)^2]$.
- Disk of radius $R$: $u=\rho(r)\tau(\theta)$ gives $\tau=\cos m\theta,\sin m\theta$ ($m$ an integer, by periodicity) and
$$\boxed{r^2\rho''+r\rho'+(k^2r^2-m^2)\rho=0,\qquad\lambda=-k^2}$$
Bessel's equation in $\xi=kr$. Solutions $J_m$ (finite at $0$) and $Y_m$ (singular). Dirichlet at $R$: $kR=\xi_{m,n}$, the $n$-th root of $J_m$, so $\lambda_{m,n}=-(\xi_{m,n}/R)^2$.
- Non-separable test: $c(x,y)\nabla^2(XY)=\lambda XY\Rightarrow\frac{X''}X+\frac{Y''}Y=\frac{\lambda}{c(x,y)}$, which cannot split unless $c$ is constant.

Read it as: symmetry of $\hat A$ (commuting with translations or rotations) is what makes product eigenfunctions exist; separation is the computational shadow of that symmetry ([[symmetry-simultaneous-eigenfunctions]]). The 1D factors that come out are the eigenfunctions of the symmetry operators ($e^{ikz}$ for translation, $e^{im\theta}$ for rotation).

Builds on: [[eigenfunction-expansion]] (what to do once eigenfunctions are known) and [[pde-operators-as-linear-algebra]] (each 1D factor problem is self-adjoint, which gives the orthogonality relations, e.g. weight $r$ for Bessel).

## Why it works

1. **Divide by $u$.** For $u=X(x)Y(y)$, $\nabla^2u=X''Y+XY''$; dividing by $XY$ gives $X''/X+Y''/Y=\lambda$. Vary $x$ with $y$ fixed: only $X''/X$ can change, but the sum is constant, so $X''/X$ is a constant $\alpha$; likewise $Y''/Y=\beta$ (sources/18.303/Lecture8.pdf#p1).
2. **BCs separate too, on a box.** $u=0$ on $x=0,L_x$ for every $y$ forces $X(0)=X(L_x)=0$, so $X=\sin(n_x\pi x/L_x)$, $\alpha=-(n_x\pi/L_x)^2$, and the same for $Y$.
3. **Orthogonality and completeness factor.** $\langle X_nY_m,X_{n'}Y_{m'}\rangle=\langle X_n,X_{n'}\rangle\langle Y_m,Y_{m'}\rangle$; completeness comes from nested 1D sine series (expand in $x$ for each $y$, then expand each coefficient in $y$) (sources/18.303/separation.pdf#p4-p5).
4. **Polar coordinates.** $\nabla^2u=\rho''\tau+\frac1r\rho'\tau+\frac1{r^2}\rho\tau''=\lambda\rho\tau$; multiply by $r^2/(\rho\tau)$: $\frac{r^2\rho''+r\rho'}{\rho}-\lambda r^2=-\frac{\tau''}\tau$. The left side depends only on $r$, the right only on $\theta$, so both equal a constant $m^2$; $\tau(\theta+2\pi)=\tau(\theta)$ forces integer $m$. With $\lambda=-k^2$ this is the boxed Bessel equation (sources/18.303/Lec9.pdf#p1-p2).
5. **Small $r$.** Try $\rho\sim r^p$: the $k^2r^2$ term is negligible, so $p(p-1)+p-m^2=0$, $p=\pm m$. $J_m\sim r^m$ is finite; $Y_m\sim r^{-m}$ blows up (and $Y_0\sim\log r$ for $m=0$), so a disk containing the origin keeps only $J_m$ (sources/18.303/Lec9.pdf#p5).
6. **Large $r$.** Try $\rho=r^pe^{ikr}$ (the notes use $r^p\cos kr$; same computation): $\rho'=(p/r+ik)\rho$, and $r^2\rho''+r\rho'+k^2r^2\rho=[p^2+ikr(2p+1)]\rho$. The $O(r)$ term must vanish, so $p=-\frac12$: Bessel functions are sinusoids decaying like $1/\sqrt r$, $J_m\approx\sqrt{2/\pi kr}\cos(kr-m\pi/2-\pi/4)$ (the phase is quoted from "fancier analysis", not derived) (sources/18.303/Lec9.pdf#p3). Dirichlet eigenvalues then come from the roots $\xi_{m,n}$ of $J_m$ (also #p3).
7. **Weighted orthogonality.** Orthogonality of the 2D eigenfunctions in $\int\!\!\int\bar uv\,r\,dr\,d\theta$, after the $\theta$ integral, gives $\int_0^RrJ_m(k_{mn}r)J_m(k_{mn'}r)\,dr=0$ for $n\ne n'$: the radial operator is Sturm-Liouville with weight $r$ (sources/18.303/Lecture9.pdf#p1; pset 3 P3).

**Worked example** (computed here): Dirichlet box $L_x=1$, $L_y=2$. $-\lambda/\pi^2=n_x^2+n_y^2/4$: $(1,1)\to1.25$, $(1,2)\to2$, $(1,3)\to3.25$, $(2,1)\to4.25$, then $(1,4)$ and $(2,2)$ tied at $5$. The first three modes all have $n_x=1$ and add half-wavelengths along the long $y$ side; the first $x$-oscillation is only the 4th mode. This is the min-max rule "oscillate along the long axis first" ([[min-max-rayleigh]]) made exact.

## Variants and scaling up

- **Translation invariance** in $z$: eigenfunctions $X(x,y)e^{ikz}$, and the reduced operator $\hat A_k=e^{-ikz}\hat Ae^{ikz}$ acts on the cross-section only (waveguides, sources/18.303/waveguide.pdf#p1, sources/18.303/Lecture29.pdf#p1; [[waveguide-modes-evanescent]]; contributed by U10). Rotation in 3D gives $R(r)Y_{l,m}(\theta,\phi)$ with spherical harmonics (sources/18.303/Lecture8.pdf#p1).
- **"Separation in time"** is the eigenfunction expansion under another name: $u=\sum u_n(x)e^{\lambda_nt}$. A time-dependent $\hat A(t)$ breaks it and leads to coupled-mode equations (sources/18.303/separation.pdf#p1-p3).
- **Interfaces**: piecewise-constant coefficients in a symmetric geometry still separate region by region; match continuity of $u$ and of the flux across the interface, giving a determinant condition for $k$ (pset 3 P2(e)).
- **Laplace's equation** ($\lambda=0$) in a disk: $\rho=r^{\pm|k|}$ (and $1,\log r$ for $k=0$); keep the ones bounded in the region (inside: $r^{|k|}$; outside: $r^{-|k|}$ and constants). Summing the interior series gives the Poisson kernel.
- **Mixed BCs on a box**: Neumann on one pair of sides gives cosines in that variable (2023 HW3 P1).
- **Discrete analogue**: the FD Laplacian on a box is a Kronecker sum, and its eigenvectors are products of 1D eigenvectors ([[kronecker-sum-separable-operators]]).
- **Why symmetry gives separability** is group representation theory; SGJ mentions this and leaves it out (sources/18.303/Lecture38.pdf#p1; [[symmetry-simultaneous-eigenfunctions]]).

## Recognition

- Box, disk, annulus, cylinder, sphere, or an infinitely long uniform direction, with coefficients constant (or depending only on the "radial" variable).
- "Find the eigenvalues/normal modes of a drum, a cavity, a waveguide cross-section."
- After dividing by $u$, check that each term depends on one variable only; if a coefficient mixes variables ($c(x,y)$), stop: not separable, go numerical.
- Bessel functions appear whenever a 2D Laplacian meets circular symmetry; boundedness at $r=0$ or $r\to\infty$ picks which radial solutions survive.

## Applications

- **2D box, Dirichlet**: product sines, eigenvalues add, 2D Fourier sine series; square drum modes (sources/18.303/separation.pdf#p4-p5; sources/18.303/Lecture8.pdf#p1, sources/18.303/Lecture9.pdf#p1). 2023: Poisson on $[-1,1]^2$ with Dirichlet eigenfunctions $\cos/\sin(k\pi x/2)$ (sources/18.303/github-2023/lecture_notes/lecture_6.pdf#p1-p3); [exam] **2023 practice midterm P3** (sources/18.303/github-2023/supp_material/practice_midterm.pdf#p1; no solution file).
- **Disk**: $J_m(kr)\cos/\sin m\theta$; small-$r$ $r^{\pm m}$; large-$r$ $1/\sqrt r$; Dirichlet eigenvalues from Bessel roots; each $m>0$ eigenvalue is doubly degenerate ($\cos$ and $\sin$) (sources/18.303/Lec9.pdf#p1-p5). Notebook: roots of $J_0$ by Newton, $\int_0^1rJ_0(k_{01}r)J_0(k_{02}r)\,dr=0$ checked by quadrature, $J_m'=(J_{m-1}-J_{m+1})/2$ (sources/18.303/github-fall14/lecture-8.ipynb#cell6-cell16).
- [pset] **pset 3 P2(a-d)**: annulus $R_1=1$, $R_2=2$ with Neumann BCs: $u=[\alpha J_m(kr)+\beta Y_m(kr)]\cos m\theta$, nonzero $(\alpha,\beta)$ needs $f_m(k)=J_m'(kR_1)Y_m'(kR_2)-J_m'(kR_2)Y_m'(kR_1)=0$; $f_m$ diverges as $k\to0$ for $m>0$; $m=0$ roots $k\approx3.196578,\ 6.31234951,\ 9.4444649$ plus $k=0$; $\int r u_1u_2\,dr\approx2.2\times10^{-15}$; official solution (sources/18.303/pset3.pdf#p1-p3; sources/18.303/pset3sol.pdf#p2-p3; stored outputs in sources/18.303/github-fall14/pset3-f14.ipynb#cell5-cell12).
- [pset] **pset 3 P2(e)**: $c(r)\nabla^2$ with $c=2$ inside $R_1$: inner solution $J_m(kr/\sqrt2)$, outer $J_m$ and $Y_m$, continuity of $u$ and $u_r$ gives a $3\times3$ determinant; official solution (sources/18.303/pset3sol.pdf#p3-p4).
- [pset] **pset 3 P3(a,b)**: the Bessel operator is Sturm-Liouville with weight $r$ and negative-definite (sources/18.303/pset3.pdf#p3; statement only, no official solution in the OCW download or the GitHub repo).
- **Laplace in a disk (2023)**: $u=\frac1{\sqrt{2\pi}}[A_0+\sum_{k\ge1}(A_ke^{ik\theta}+B_{-k}e^{-ik\theta})r^k]$ after dropping $\log r$ and $r^{-k}$; $g=\cos^2\theta\Rightarrow u=\frac12+\frac{r^2}2\cos2\theta$; summing the series gives the Poisson kernel $\frac1{2\pi}\frac{1-r^2}{1-2r\cos(\theta-\theta')+r^2}$ (sources/18.303/github-2023/lecture_notes/lecture_7.pdf#p1-p6). The mean-value property follows at $r=0$ ([[maximum-principle]]).
- [pset] **2023 HW2 P3**: exterior Dirichlet problem $u(1,\theta)=|\sin\theta|^3$, bounded: $u=\frac{12}\pi\sum_{k\text{ even}}r^{-|k|}e^{ik\theta}/((k^2-9)(k^2-1))$, coefficients from HW2 P1(a); official solution (sources/18.303/github-2023/problem_sets/hw2_soln.pdf#p7-p8).
- [exam] **2023 midterm P3**: exterior Neumann data $\partial_ru(1,\theta)=\sin\theta$ plus decay $\Rightarrow u=-\sin\theta/r$, unique; on $r=1$ max $1$ at $\theta=3\pi/2$, min $-1$ at $\theta=\pi/2$; official solution (sources/18.303/github-2023/midterm/midterm_soln.pdf#p5-p7).
- [pset] **2023 HW3 P1**: square with Neumann on $x=\pm1$, Dirichlet on $y=\pm1$: mixed-BC product eigenfunctions, lift by $u^*=(1-y)/2$, heat series with modified initial data; official solution (sources/18.303/github-2023/problem_sets/hw3_soln.pdf#p1-p2).
- **Waveguides**: $e^{ikz}$ separation and the reduced cross-sectional eigenproblem (sources/18.303/separation.pdf#p1-p3, sources/18.303/waveguide.pdf#p1).

Note (errata): sources/18.303/Lecture9.pdf#p1 says $Y_0\propto\log r$ is the exception "for m=1" (it is $m=0$; the handwritten sources/18.303/Lec9.pdf#p5 has $m=0$). sources/18.303/Lecture8.pdf#p1 writes the box modes as $\sin(n_y\pi x/L_y)$ ($x$ for $y$). The pset 3 statement's Fig. 1 caption calls the annulus problem "problem 3"; the 2014 pset 3 solution labels both problems "Problem 2"; its P2(e) derivative-continuity row omits the chain-rule factor $1/\sqrt2$ on $J_m'(kR_1/\sqrt2)$. 2023 HW3 solution (a) writes $\lambda_{n,m}=(\pi n/2)^2+(\pi m/2)^2$ (minus signs missing). F23 lecture_7 p6 takes the real part of $re^{i\phi}/(1-re^{i\phi})$ as $r\cos\phi/(1-2r\cos\phi+r^2)$ (the numerator should be $r\cos\phi-r^2$; the final Poisson kernel is right). The 2023 midterm solution P3(b) says "for $u(1,\theta)=\sin(\theta)$" where it means $\partial_ru(1,\theta)$. lecture-8.ipynb#cell13 plots with $r=x^2+y^2$ (square root missing). pset3-f14.ipynb#cell0 is headed "18.303 Pset 4, Fall 2013" though it solves 2014 pset 3 P2.

## Facets

- statement
- derivation
- recognition
- applications
- product-ansatz-divide-by-u
- sum-of-separate-functions-is-constant
- box-sine-products
- separable-needs-symmetry
- nonseparable-variable-coefficient
- polar-separation-e-im-theta
- bessel-equation
- bessel-small-r-power-pm-m
- bessel-large-r-asymptotics
- eigenvalues-from-bessel-roots
- weighted-r-orthogonality
- degenerate-cos-sin-pairs
- interface-continuity-conditions
- laplace-disk-r-to-the-k
- poisson-kernel
- exterior-problem-boundedness
- mixed-bc-products
- translation-invariance-e-ikz
- separation-in-time-is-expansion
- coupled-mode-equations

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
