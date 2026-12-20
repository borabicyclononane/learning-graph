---
id: implicit-differentiation
title: Implicit differentiation: differentiate the equation, not the solver (IFT, DEQs, argmin layers)
areas: [sciml, math-foundations, 18.335]
prereqs: []
confusable: []
shares_idea: [adjoint-method, contraction-mapping, anderson-acceleration, continuation-homotopy, constraint-qualifications, kkt-conditions, value-function-perturbation, lagrangian-duality, stationary-iterations-splitting, differentiable-physics-training, newton-local-convergence]
sources: [sources/18.335/lec26.pdf#p2, sources/18.335/lec26.pdf#p3, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p6, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p19, https://implicit-layers-tutorial.org/implicit_functions, https://implicit-layers-tutorial.org/deep_equilibrium_models, https://implicit-layers-tutorial.org/differentiable_optimization]
---

## Statement

The move: when an output $z^\star$ is defined **implicitly** as a root $F(a,z)=0$, a fixed point $z=f(a,z)$, an argmin (through its KKT system), or the state of a PDE, get its derivative from the **linearized equation at the solution**, not by differentiating through the iterations that found it. In reverse mode: one linear solve with the **transposed** state Jacobian for a cotangent, then one ordinary VJP in the parameters.

**Implicit function theorem** (implicit-layers ch2, $\partial_0$ = parameter derivative, $\partial_1$ = state derivative). Let $f:\mathbb R^p\times\mathbb R^n\to\mathbb R^n$ with $f(a_0,z_0)=0$, $f$ continuously differentiable, and $\partial_1f(a_0,z_0)$ nonsingular. Then on a neighbourhood of $a_0$ there is a unique continuous $z^\star$ with $z^\star(a_0)=z_0$, $f(a,z^\star(a))=0$, and $z^\star$ is differentiable with
$$\boxed{\partial z^\star(a)=-\big[\partial_1f(a,z^\star)\big]^{-1}\partial_0f(a,z^\star)}$$
Fixed point $z=f(a,z)$ (apply the IFT to $z-f(a,z)$): $\partial z^\star=[I-\partial_1f]^{-1}\partial_0f$.

**Reverse mode (VJP).** Given an upstream cotangent $w^T$, we want $w^T\partial z^\star$. Solve for $u$:
$$u^T=w^T+u^T\partial_1f(a_0,z_0)\qquad\text{(itself a fixed point)},\qquad\text{then return }u^T\partial_0f(a_0,z_0).$$
For a root $F(a,z)=0$: solve $\partial_zF^Tu=-w$, return $u^T\partial_aF$.

Johnson's form (18.335 lec26 §3, eqs 2-3): $f(x,p)=0\Rightarrow f_xx_p+f_p=0\Rightarrow x_p=-f_x^{-1}f_p$. This is exactly the IFT with $x$ = state, $p$ = parameters. Regrouping $g_xx_p=-[g_xf_x^{-1}]f_p$ is the reverse-mode VJP, i.e. [[adjoint-method]].

Read it as: the solution map's derivative depends only on the equation at the solution, not on the solver. So memory is $O(1)$ in solver steps, any solver works (fixed point, Newton, Anderson), and the backward pass is one more (transposed, linear) solve.

## Why it works

1. **Differentiate the identity.** $f(a,z^\star(a))\equiv0$ near $a_0$. Chain rule: $\partial_0f+\partial_1f\,\partial z^\star=0$. If $\partial_1f$ is invertible, solve for $\partial z^\star$. (The existence and differentiability of $z^\star$ is the content of the IFT. It is proved by Newton / contraction on $z\mapsto z-[\partial_1f(a_0,z_0)]^{-1}f(a,z)$, a contraction near $(a_0,z_0)$ ([[contraction-mapping]]) (optional depth: any analysis text, e.g. Rudin ch. 9).)
2. **Fixed point.** For $g(a,z)=z-f(a,z)$: $\partial_1g=I-\partial_1f$, $\partial_0g=-\partial_0f$, so $\partial z^\star=(I-\partial_1f)^{-1}\partial_0f$. The page's derivation line $\partial z^\star=\partial_0f+\partial_1f\,\partial z^\star$ says the same.
3. **VJP.** $w^T\partial z^\star=\underbrace{w^T(I-\partial_1f)^{-1}}_{u^T}\partial_0f$. $u^T=w^T(I-\partial_1f)^{-1}\iff u^T=w^T+u^T\partial_1f$. That is an affine fixed point. Iterating $u\leftarrow w+\partial_1f^Tu$ converges for every $w$ iff $\rho(\partial_1f)<1$, the same condition that guarantees local convergence of the forward iteration $z\leftarrow f(a,z)$ (implicit-layers ch4) ([[stationary-iterations-splitting]] for the linear-iteration view). Otherwise solve the transposed linear system by Newton-style or Krylov methods.
4. **Cost and accuracy.** Forward: any solver to tolerance. Backward: one linear solve, independent of the number of forward iterations. Unrolling instead stores every iterate and backpropagates through the solver, so memory grows with the iteration count, and its gradient is the derivative of the truncated iteration, not of $z^\star$. Implicit gradients are exact only up to forward and backward solve tolerances. On the tanh example the unrolled forward-iteration gradient differs from the implicit one by up to about $5\times10^{-5}$, unrolled Newton matches implicit Newton to the printed digits, and the implicit gradient computed with the Anderson solver differs from the Newton one by a few $10^{-5}$ (no unrolled Anderson gradient is printed) (ch2, via WebFetch).
5. **Argmin layers** (ch5). Stack the KKT conditions of $\min_z\frac12z^TPz+q^Tz$ s.t. $Gz\le h$, $Az=b$ into $G(z,\lambda,\nu,x)=0$ (stationarity, complementarity $\lambda\circ(Gz-h)=0$, primal equalities). Apply the IFT to this residual: $\partial_x(z^\star,\lambda^\star,\nu^\star)=-(\partial_{z,\lambda,\nu}G)^{-1}\partial_xG$. Backward: solve with $J^T$, where $J=\partial_{z,\lambda,\nu}G$ is kept from the forward pass. The tutorial states no invertibility condition; the standard sufficient condition is LICQ + second-order sufficiency + strict complementarity at $z^\star$ (taught directly) ([[kkt-conditions]]). Without strict complementarity the solution map can have kinks.

## Variants and scaling up

- **Adjoint method = reverse-mode implicit differentiation of a state equation** $r(u,m)=0$ (GW p6 and p19 invoke the IFT to make $u=u(m)$ and reduce to an unconstrained problem). The PDE-specific content (integration by parts, adjoint BCs, backward time, checkpointing, DTO vs OTD) lives in [[adjoint-method]]. Johnson's eigenproblem adjoint (lec26 eqs 4-7) is the IFT on the bordered system $\tilde f=(Ax-\alpha x,\ x^Tx-1)$. $A-\alpha$ alone is singular (null vector $x$), but the bordered Jacobian $\begin{pmatrix}A-\alpha&-x\\2x^T&0\end{pmatrix}$ is not, for simple $\alpha$.
- **Forward mode (JVP)**: one linear solve per input direction, $\partial_1F\,\dot z=-\partial_0F\,\dot a$. Use it when inputs are few and outputs many. Reverse mode: when outputs are few.
- **Deep equilibrium models** (ch4). $z^\star=f(z^\star,x)$, any deep net written as a single-layer DEQ on concatenated activations (ch4 notes it is "not a construction that we actually use" in practice). Forward by Anderson acceleration ($m=5$, ridge $10^{-4}$, damping $\beta$; [[anderson-acceleration]]). Backward $g=(\partial f/\partial z^\star)^Tg+y$, solved by the same Anderson solver inside a backward hook.
- **Continuation**: the tangent of a solution branch $G(u,\lambda)=0$ is $\dot u=-G_u^{-1}G_\lambda$ (Kelley, KEL#sec2.27; [[continuation-homotopy]], U15). Singular $G_u$ at a fold is exactly where the IFT fails and pseudo-arclength reparametrizes.
- **Sensitivity of optimal values**: envelope theorem / multiplier = derivative of the optimal value ([[value-function-perturbation]], [[lagrangian-duality]], U04).
- **Constraint qualifications**: LICQ ⇒ tangent cone = linearized cone for nonlinear equalities is an IFT argument ([[constraint-qualifications]], U03).
- **Differentiable physics**: the backward pass of $p=(\nabla^2)^{-1}b$ is one more solve with the transpose (PBDL "implicit gradient calculations", [[differentiable-physics-training]], U18).
- **Forward-mode tools as vocabulary**: complex-step derivative and dual numbers (sources/18.335/lec6.pdf#p34-p36, U11).
- **Bilevel problems** (e.g. optimal experimental design over a MAP point, GW §4.4) need derivatives through an inner argmin: implicit differentiation of the inner optimality system.

## Recognition

- A layer or model output is "the solution of" something (root, fixed point, argmin, equilibrium, PDE state) and you need gradients: differentiate the defining equation.
- Memory blows up from backpropagating through many solver iterations: switch to the implicit backward pass.
- A Jacobian $dz/da$ appears with many columns: go to reverse mode (transpose solve).
- The forward fixed-point iteration converges ($\rho(\partial_1f)<1$): the backward fixed-point iteration converges too, with the same solver.
- A degenerate case (fold, non-strict complementarity, repeated eigenvalue): the IFT hypothesis fails. Expect non-differentiability or a need for regularization or a bordered system.

## Applications

- **Worked example (computed here (taught directly)).** Babylonian iteration $z\leftarrow f(a,z)=\frac12(z+a/z)$ has fixed point $z^\star=\sqrt a$. $\partial_1f=\frac12(1-a/z^2)=0$ at $z^\star$, $\partial_0f=1/(2z)$. So $\partial z^\star=(1-0)^{-1}\cdot\frac1{2\sqrt a}=\frac{1}{2\sqrt a}=\frac{d}{da}\sqrt a$, without touching the iterations. VJP: $u=w+0\cdot u=w$, gradient $w/(2\sqrt a)$. Root form $F=z^2-a$: $\partial_zF=2z$, $\partial_aF=-1$, $\partial z^\star=1/(2z^\star)$. Same.
- **Tanh fixed-point layer** $z=\tanh(Wz+x)$ (ch2). Forward by naive iteration, Newton or Anderson; backward with `jax.custom_vjp`, which solves for $u$ with the same solver. Implicit and unrolled gradients agree to about $5\times10^{-5}$ (forward iteration) and to all printed digits (Newton).
- **DEQ** (ch4). Anderson forward, Anderson backward via hook. The stability condition is shared by forward and backward.
- **OptNet / cvxpy layers** (ch5). KKT residual, $J^{-T}$ backward, gradcheck against finite differences.
- **Adjoint method** (lec26 eqs 2-3), Johnson's eigenproblem case (eqs 4-7), Hellmann-Feynman (eq 7): see [[adjoint-method]].
- **GW §2**: the state $u(m)$ of $r(u,m)=0$ is continuous in $m$ by the IFT when the state Jacobian has a continuous inverse (GW p6), which is what makes the parameter-to-observable map well defined.

Note (errata; read via WebFetch, not a local file):
- Ch2 writes the fixed-point derivative as $[I-\partial_1f]^{-1}\partial_1f$; the last factor should be $\partial_0f$, as the page's own previous line shows.
- Ch4's damped Anderson update has $z^{k-1+1}$ in the first sum, for $z^{k-i+1}$.
- Ch5's displayed KKT Jacobian writes the complementarity row's $z$-block as $\partial_zg^T\mathrm{diag}(\lambda^\star)$ (wrong shape; it should be $\mathrm{diag}(\lambda^\star)\partial_zg$) and the stationarity row's $\lambda$- and $\nu$-blocks as $\partial_zg$, $\partial_zh$ (should be $\partial_zg^T$, $\partial_zh^T$), with the equality row's $z$-block $\partial_zh^T$ (should be $\partial_zh$). The code avoids both by building the Jacobian with autograd.
- Ch5 writes "$Gx\le h$" for $Gz\le h$.

## Facets

- statement
- derivation
- recognition
- applications
- ift-statement
- ift-hypothesis-nonsingular-jacobian
- fixed-point-derivative
- jvp-vs-vjp
- transposed-linear-solve
- backward-as-fixed-point
- jacobian-stability-condition
- unrolled-vs-implicit-memory
- solver-agnostic-gradient
- solver-tolerance-in-gradient
- kkt-differentiation
- bordered-system-eigenproblem
- deq-as-infinite-weight-tied-net
- continuation-tangent
- adjoint-is-reverse-mode-ift

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
