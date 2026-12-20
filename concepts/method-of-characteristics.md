---
id: method-of-characteristics
title: Method of characteristics for first-order linear PDEs (with d'Alembert and the CFL picture)
areas: [18.303]
prereqs: []
confusable: [eigenfunction-expansion]
shares_idea: [wave-equation-energy, fd-stability-von-neumann, time-reversal-diffusion, dispersion-group-velocity, flow-matching, diffusion-models-pde]
sources: [sources/18.303/github-2023/lecture_notes/lecture_1.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_1.pdf#p5, sources/18.303/github-2023/lecture_notes/lecture_2.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_2.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_4.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_15.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_15.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p6, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p7, sources/18.303/Lecture25.pdf#p1, sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p4, sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p5, sources/18.303/github-2023/supp_material/practice_midterm.pdf#p1, sources/18.303/github-2023/midterm/midterm_soln.pdf#p2, sources/18.303/github-2023/midterm/midterm_soln.pdf#p3, sources/18.303/github-2023/midterm/midterm_soln.pdf#p4]
---

## Statement

The move: turn a first-order linear PDE into ODEs along curves. For $a(x,y)\,u_x+b(x,y)\,u_y=c(x,y)$ choose curves $(x(s),y(s))$ with
$$\frac{dx}{ds}=a(x,y),\qquad\frac{dy}{ds}=b(x,y),\qquad\frac{du}{ds}=c(x,y).$$
By the chain rule $\frac{du}{ds}=u_x\frac{dx}{ds}+u_y\frac{dy}{ds}=a\,u_x+b\,u_y$, which the PDE says is $c$. So along a **characteristic curve** the PDE is an ODE; the solution just carries the data along the curves (sources/18.303/github-2023/lecture_notes/lecture_2.pdf#p1-p2).

The transport form used on the problem sets: $u_t+b(x)\,u_x+c\,u=0$, $u(x,0)=g(x)$ gives $dt/ds=1$, $dx/ds=b(x)$, $du/ds=-cu$, hence
$$\boxed{u(x,t)=g\big(x_0(x,t)\big)\,e^{-ct}}$$
where $x_0(x,t)$ is the foot of the characteristic through $(x,t)$ (solve the characteristic $x(t)$ started at $x_0$ for $x_0$).

Uniqueness rule: the solution is determined exactly where each characteristic meets the data curve once; "for a unique solution, specify data at one point on each characteristic curve" (Lecture 2). The nullspace of $\partial_t-\partial_x$ is all functions constant on the characteristics $x+t=\text{const}$, i.e. $g(x+t)$ for any $g$; the initial condition fixes $g$ (sources/18.303/github-2023/lecture_notes/lecture_4.pdf#p4).

Read it as: a first-order linear PDE is a bundle of independent ODEs, one per characteristic; the only global question is whether the characteristics cover the domain exactly once.

Builds on: only the chain rule and ODEs. It is the odd one out in 18.303's operator picture: here the solution is found by following curves rather than diagonalizing [[eigenfunction-expansion]], and it reappears as d'Alembert in [[wave-equation-energy]] and as CFL in [[fd-stability-von-neumann]].

## Why it works

1. **Chain rule along a curve.** For any curve, $\frac{d}{ds}u(x(s),y(s))=u_x\dot x+u_y\dot y$.
2. **Choose the curve to match the PDE.** Pick $\dot x=a$, $\dot y=b$; the right side is $au_x+bu_y=c$ by the PDE. So $u$ obeys $\dot u=c$ along the curve, with no derivatives of $u$ in other directions left.
3. **Example from Lecture 1.** $u_t-u_x=0$: $dx/ds=1$, $dt/ds=-1$ give $x=s+x_0$, $t=-s+t_0$, lines of slope $-1$ in the $(t,x)$ plane; $u$ is constant on them. Taking $t_0=0$ so the data $u(x,0)=g(x)$ is hit: $s=-t$, $x_0=x+t$, so $u(x,t)=g(x+t)$ (sources/18.303/github-2023/lecture_notes/lecture_1.pdf#p4-p5). "Solutions simply carry initial data along the characteristic curves."
4. **Example $u_x-yu_y=0$.** $dx/ds=1$, $dy/ds=-y$, $du/ds=0$: $x=s+x_0$, $y=y_0e^{-s}$, $u$ constant; the curves are $y=y_0e^{-(x-x_0)}$, and one data point per curve is needed (sources/18.303/github-2023/lecture_notes/lecture_2.pdf#p1-p2).
5. **Source and damping.** $du/ds=-cu$ integrates to $u=u_0e^{-cs}$; with $t=s$ this is the factor $e^{-ct}$ in the box.

**Worked example ([pset] 2023 HW1 P3(a,b)).** $b(x)=x^2$. Then $dt/ds=1$ gives $t=s$ and $dx/ds=x^2$ separates to $x(s)=1/(x_0^{-1}-s)$, i.e. $x(t)=x_0/(1-x_0t)$ for $0\le t<1/x_0$. For $x_0>0$ the characteristic runs off to $+\infty$ at the finite time $t=1/x_0$; for $x_0<0$ it tends to the origin. Inverting, $x_0=x/(1+tx)$, so
$$u(x,t)=g\!\Big(\frac{x}{1+tx}\Big)e^{-ct},$$
and with $c=0$ the Gaussian $g=e^{-100(x-0.5)^2}$ is stretched and transported rightwards; with $c=1$ it also decays at rate $1$ along each curve (sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p4-p5). (taught directly, not in the posted solution: the formula is the answer where $1+tx>0$; for $x<-1/t$ the backward characteristic comes out of $x=-\infty$ at a positive time, so the data on $t=0$ does not determine $u$ there, the same phenomenon as the uncovered region of the midterm example below.)

## Variants and scaling up

- **Data curves that miss characteristics (uniqueness).** [exam] **2023 midterm P2**: $u_t+\sqrt x\,u_x=0$, $u(x,0)=1/(1+x^2)$ on $x>0$. $dx/ds=\sqrt x$ gives $2\sqrt x-2\sqrt{x_0}=s$, so $x=(t/2+\sqrt{x_0})^2$: all curves from the data lie above the parabola $x=t^2/4$. For $x>t^2/4$: $x_0=(\sqrt x-t/2)^2$, $u=1/(1+(\sqrt x-t/2)^4)$. For $x\le t^2/4$ no data reaches the point, so the solution is not unique (the characteristics $x=(t-t_0)^2/4$ that leave the $t$-axis at times $t_0$ can carry any values). Two natural choices: keep the same formula, or set $u=1$ there so it is $C^1$ across the parabola. If the domain includes $x=0$ these curves all start at $x_0=0$ where $u(0,0)=1$, forcing $u=1$ there, and the solution is unique (sources/18.303/github-2023/midterm/midterm_soln.pdf#p2-p4).
- **d'Alembert (the wave equation as two transport equations).** $u_{tt}=c^2u_{xx}$ has $u=f(x\pm ct)$ as solutions: $f$ moves left or right at speed $c$ without changing shape (sources/18.303/Lecture25.pdf#p1). In 2023 Lecture 14-15 the Fourier solution is regrouped into $F_1(x+ct)+F_2(x-ct)$, "characteristic coordinates select which characteristic curve we are on". Imposing $u(x,0)=g$, $u_t(x,0)=h$ gives $F_1(x)+F_2(x)=g$, $c(F_1'-F_2')=h$, so
$$\boxed{u(x,t)=\tfrac12\big[g(x+ct)+g(x-ct)\big]+\frac1{2c}\int_{x-ct}^{x+ct}h(x')\,dx'}$$
and $u(x,t)$ depends only on the data in $[x-ct,x+ct]$, the **domain of dependence** (causality) (sources/18.303/github-2023/lecture_notes/lecture_15.pdf#p1-p2).
- **Walls by odd/even extension.** A Dirichlet wall is the odd solution $f(x\pm ct)-f(-x\pm ct)$, giving an inverted reflection; a Neumann wall is the even one, an upright reflection; two Dirichlet walls (a stretched string) give an infinite series of inverted reflections (sources/18.303/Lecture25.pdf#p1). This is the time-domain method of images (compare [[integral-equations-born-series]]).
- **Plane waves.** Choosing $f=e^{ikx}$ gives $e^{i(kx\pm\omega t)}$ with $\omega=\pm ck$ and $\lambda f=c$; the shape-preserving travel is exactly what dispersion destroys ([[dispersion-group-velocity]]) (sources/18.303/Lecture25.pdf#p1).
- **CFL as the numerical domain of dependence.** In the 2023 Lecture 18 argument, the numerical value at $(x_k,t_j)$ depends only on grid values in a cone below it; if the true characteristic through that point starts outside the cone, changing the initial data there changes the true solution but not the numerical one, so the scheme cannot converge. For the transport scheme in the notes this gives $0<c\,\Delta t/\Delta x\le1$, "precisely our earlier restriction" from the von Neumann analysis (sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p6-p7); the von Neumann side lives in [[fd-stability-von-neumann]].
- **Not covered (taught directly).** Nonlinear first-order PDEs (characteristics that depend on $u$ cross: shocks, Burgers) and higher-dimensional transport beyond the notes' two variables.
- **Bridge to continuity equations (taught directly).** $\partial_t\rho+\nabla\cdot(v\rho)=0$ is first-order linear: expand to $\rho_t+v\cdot\nabla\rho=-(\nabla\cdot v)\rho$, so along $\dot x=v$ one has $\frac{d\rho}{dt}=-(\nabla\cdot v)\rho$. This change of variables is what probability-flow ODEs and normalizing flows use ([[time-reversal-diffusion]], [[flow-matching]], [[diffusion-models-pde]]).

## Recognition

- A PDE with a single time (or space) derivative and a single spatial derivative: $u_t+b(x)u_x+cu=f$, transport, advection, "waves moving at speed $b$".
- "Find the solution at $(x,t)$": trace the characteristic back to the data curve.
- Questions about uniqueness or domain of dependence of a first-order or wave equation: draw the characteristics and ask whether each point lies on a curve that meets the data once.
- "Explain why this scheme is unstable although each step looks fine": compare numerical and true domains of dependence.

## Applications

- $u_t-u_x=0\Rightarrow u=g(x+t)$ (sources/18.303/github-2023/lecture_notes/lecture_1.pdf#p4-p5) [2023 lecture]; $u_x-yu_y=0$ (sources/18.303/github-2023/lecture_notes/lecture_2.pdf#p1-p2).
- Nullspace of $\partial_t-\partial_x$: functions constant on characteristics, so initial data are needed for uniqueness; general solution = particular + nullspace (sources/18.303/github-2023/lecture_notes/lecture_4.pdf#p4).
- [pset] **2023 HW1 P3(a,b)**: $b=x^2$: $x(t)=x_0/(1-x_0t)$ blows up at $t=1/x_0$; $u=g(x/(1+tx))e^{-ct}$. Part (c) compares forward Euler with centred and forward space differences numerically (time-stepping is [[fd-stability-von-neumann]]'s) (sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p4-p5) [official solution exists].
- [exam] **2023 practice midterm P1**: $u_t-xu_x+u=0$, $u(x,0)=\cos\pi x$. Characteristics $x=x_0e^{-t}$, $du/ds=-u$, so $u(x,t)=e^{-t}\cos(\pi xe^{t})$ (checks: $u_t-xu_x+u=0$); $\sup_{x>0}|u|=e^{-t}$, which is $e^{-10}$ at $t=10$ and tends to $0$ as $t\to\infty$ (sources/18.303/github-2023/supp_material/practice_midterm.pdf#p1) [no solution posted; computed here, taught directly].
- [exam] **2023 midterm P2**: $u_t+\sqrt x\,u_x=0$, region not reached by data, uniqueness only if $x=0$ is included (sources/18.303/github-2023/midterm/midterm_soln.pdf#p2-p4) [official solution exists].
- d'Alembert, walls by odd/even extension, planewaves, and the numerical domain of dependence (CFL), as under Variants (sources/18.303/Lecture25.pdf#p1; sources/18.303/github-2023/lecture_notes/lecture_15.pdf#p1-p2; sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p6-p7).
- Other 2023 material not read here (taught directly, not cited): odd/even 2-periodic extensions and the Neumann zero mode (2023 Lecture 16).

Note (errata): 2023 Lecture 1 p4 names the curves $x=x(s)$, $y=y(s)$ and then uses $t(s)$ (the second variable is $t$ in that example).

## Facets

- statement
- derivation
- recognition
- applications
- characteristic-ode-system
- chain-rule-along-curve
- transport-of-data
- source-term-along-curve
- finite-time-blowup-of-characteristics
- domain-of-dependence
- data-curve-coverage-uniqueness
- nullspace-constant-on-characteristics
- dalembert-formula
- odd-even-extension-walls
- cfl-numerical-domain-of-dependence
- continuity-equation-bridge

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
