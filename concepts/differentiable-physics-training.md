---
id: differentiable-physics-training
title: Differentiable physics: backpropagate through a numerical solver to optimise or train through it
areas: [sciml, inverse-problems]
prereqs: [adjoint-method, implicit-differentiation]
confusable: [pinn-residual-training, adjoint-method]
shares_idea: [pinn-residual-training, adjoint-method, implicit-differentiation, conjugate-gradient, fd-stability-von-neumann, newton-krylov-jfnk, multigrid-two-grid]
sources: [sources/sciml/pbdl-book/diffphys.md#differentiable-operators, sources/sciml/pbdl-book/diffphys.md#jacobians, sources/sciml/pbdl-book/diffphys.md#learning-via-dp-operators, sources/sciml/pbdl-book/diffphys.md#introducing-a-specific-advection-scheme, sources/sciml/pbdl-book/diffphys.md#time-evolution, sources/sciml/pbdl-book/diffphys.md#implicit-gradient-calculations, sources/sciml/pbdl-book/diffphys-examples.md#recurrent-evaluation, sources/sciml/pbdl-book/diffphys-examples.md#composition-of-nn-and-solver, sources/sciml/pbdl-book/diffphys-examples.md#in-equation-form, sources/sciml/pbdl-book/diffphys-examples.md#backpropagation-through-solver-steps, sources/sciml/pbdl-book/diffphys-examples.md#alternatives-noise, sources/sciml/pbdl-book/diffphys-code-burgers.ipynb#cell0, sources/sciml/pbdl-book/diffphys-code-burgers.ipynb#cell4, sources/sciml/pbdl-book/diffphys-code-burgers.ipynb#cell9, sources/sciml/pbdl-book/diffphys-code-burgers.ipynb#cell16, sources/sciml/pbdl-book/diffphys-code-burgers.ipynb#cell20, sources/sciml/pbdl-book/diffphys-code-burgers.ipynb#cell26, sources/sciml/pbdl-book/diffphys-dpvspinn.md, sources/sciml/pbdl-book/diffphys-discuss.md, https://github.com/camlab-ethz/AI_Science_Engineering/blob/main/Tutorial%2010%20-%20Coding%20Autodiff.ipynb]
---

## Statement

The move: put the discretised solver itself inside the computational graph and get loss gradients for whatever feeds it (initial state, parameters, a control, or a neural network) by **reverse-mode chaining of transposed-Jacobian-vector products**, one monolithic solver operator at a time. For an implicit sub-step (a pressure Poisson solve, any $Ap=b$), do not unroll the iterative solver: differentiate the solution, which costs one more solve with $A^T$.

PBDL's setting (sources/sciml/pbdl-book/diffphys.md#differentiable-operators). One time step is a composition $\mathbf u(t+\Delta t)=\mathcal P_m\circ\dots\circ\mathcal P_1(\mathbf u(t),\nu)$. Every operator must supply its vector-Jacobian product $\big(\frac{\partial\mathcal P_i}{\partial\mathbf u}\big)^T\mathbf a$; the full Jacobian is never formed, because the chain ends in a scalar loss.

Optimising a constant velocity $\mathbf u$ through $n$ advection steps of a density $d$, with $L=|d(t^e)-d^{\text{target}}|^2$ and $\partial L/\partial d(t^e)=2(d(t^e)-d^{\text{target}})$ (transposes omitted, PBDL's convention):
$$\Delta\mathbf u=\frac{\partial d(t^e)}{\partial\mathbf u}\frac{\partial L}{\partial d(t^e)}+\frac{\partial d(t^e-\Delta t)}{\partial\mathbf u}\frac{\partial d(t^e)}{\partial d(t^e-\Delta t)}\frac{\partial L}{\partial d(t^e)}+\dots+\frac{\partial d(t^0)}{\partial\mathbf u}\cdots\frac{\partial d(t^e)}{\partial d(t^e-\Delta t)}\frac{\partial L}{\partial d(t^e)}$$
(sources/sciml/pbdl-book/diffphys.md#time-evolution). With a network $f(\cdot;\theta)$ interleaved with the solver over $k$ steps, batch index $i$, $x_{i,j}=x_i(t+j\Delta t)$, network output $\tilde x$:
$$\boxed{\frac{\partial L}{\partial\theta}=\sum_i\sum_{m=1}^{k}\frac{\partial L}{\partial x_{i,k}}\Big(\prod_{n=k}^{m+1}\frac{\partial x_{i,n}}{\partial x_{i,n-1}}\Big)\frac{\partial x_{i,m}}{\partial\tilde x_{i,m-1}}\frac{\partial\tilde x_{i,m-1}}{\partial\theta}}\qquad(\text{gradient-time-unroll})$$
(sources/sciml/pbdl-book/diffphys-examples.md#in-equation-form). Implicit step: $p=A^{-1}b\Rightarrow\frac{\partial L}{\partial b}=A^{-T}\frac{\partial L}{\partial p}$; for the symmetric discrete Laplacian $A^{-T}=A^{-1}$, so the backward pass calls the same CG solver on $\partial L/\partial p$ (sources/sciml/pbdl-book/diffphys.md#implicit-gradient-calculations, the "IFT & Time" box).

Read it as: training through a solver is ordinary backprop where some "layers" are solver steps with hand-supplied VJPs. Every term of the boxed sum is "the network's output at step $m-1$, pushed forward through every later solver step to the loss"; reverse mode evaluates all $k$ terms for about the cost of one more rollout.

## Why it works

1. **Chain rule, evaluated right to left.** For $\mathcal P_1\circ\mathcal P_2$, $\partial(\mathcal P_1\circ\mathcal P_2)/\partial\mathbf u=\frac{\partial\mathcal P_1}{\partial\mathcal P_2}\frac{\partial\mathcal P_2}{\partial\mathbf u}$. The loss is scalar, so its gradient is one vector; multiplying that vector by one transposed Jacobian after another is a sequence of VJPs, each as cheap as the forward operator (sources/sciml/pbdl-book/diffphys.md#jacobians).
2. **Monolithic operators.** A DL framework applied op-by-op to a solver stores every intermediate tensor. Breaking the solver into meaningful steps ($\mathbf u(t)\mapsto\mathbf u(t+\Delta t)$, or one pressure solve) stores only states between steps and lets you pick the best numerical method for each step's derivative (e.g. an $O(n)$ multigrid solve). Be greedy: only provide derivatives the loss actually needs, e.g. none for $\nu$ if no network outputs it (sources/sciml/pbdl-book/diffphys.md#learning-via-dp-operators).
3. **Time evolution.** $d(t^e)$ depends on $\mathbf u$ directly through the last step and indirectly through $d(t^e-\Delta t)$, which again depends on $\mathbf u$ directly and through $d(t^e-2\Delta t)$, and so on. Unfolding this recursion gives one term per step, each with one more state-to-state Jacobian on its left; reverse mode shares the common products (sources/sciml/pbdl-book/diffphys.md#time-evolution).
4. **Implicit sub-steps (IFT).** Differentiate $Ap=b$: $A\,dp=db$, so $dp=A^{-1}db$ and $\frac{\partial L}{\partial b}^Tdb=\frac{\partial L}{\partial p}^TA^{-1}db$, i.e. $\frac{\partial L}{\partial b}=A^{-T}\frac{\partial L}{\partial p}$: one adjoint solve. If $A=A(\theta)$ too, $dA\,p+A\,dp=0$ gives $\partial L/\partial A=-\lambda p^T$ with $\lambda=A^{-T}\partial L/\partial p$ (taught directly; this is [[implicit-differentiation]] and, over a whole simulation, the discrete [[adjoint-method]]). Unrolling CG instead would store every iterate, be slow, and differentiate the iteration's rounding behaviour rather than the solution (sources/sciml/pbdl-book/diffphys.md#implicit-gradient-calculations).
5. **A network in the loop (boxed formula).** $L$ depends on $\theta$ through every network call $\tilde x_{i,m-1}$, $m=1..k$. Each call affects $x_{i,m}$ through one solver step ($\partial x_{i,m}/\partial\tilde x_{i,m-1}$), and $x_{i,m}$ reaches $x_{i,k}$ through the product of later step Jacobians. Summing over the "branch-off" points $m$ and the batch gives the boxed sum; backprop evaluates it from $m=k$ downward, reusing the overlapping products (sources/sciml/pbdl-book/diffphys-examples.md#in-equation-form).

## Variants and scaling up

- **Optimisation first, network second.** With no network the same gradients solve a single inverse problem by GD; PBDL's advice is to make that converge before adding an NN (sources/sciml/pbdl-book/diffphys-code-burgers.ipynb#cell26).
- **Composition of NN and solver.** Either the network produces the full state, $x_{j+1}=\mathcal P(f(x_j;\theta))$, or a correction merged by an operator $\circ$, $x_{j+1}=\mathcal P(x_j\circ\tilde x_j)$; an additive correction $\mathcal P(x+\tilde x)$ is the usual default, by the same logic as ResNet skips (sources/sciml/pbdl-book/diffphys-examples.md#composition-of-nn-and-solver).
- **Correction vs prediction.** Correction tasks keep the solver at inference (closure in turbulence, homogenisation in materials, parametrisation in climate); prediction tasks drop it (sources/sciml/pbdl-book/diffphys-examples.md, hint box). The flagship correction method is [[solver-in-the-loop-correction]].
- **Solver as data generator.** Solver before network, no gradient through $\mathcal P$: just on-the-fly data, no DP benefit (sources/sciml/pbdl-book/diffphys-examples.md#switching-the-order).
- **Long chains.** Products of step Jacobians make modes with eigenvalues above one grow exponentially, both in the forward errors and in the backward gradients: exploding/vanishing gradients, the reason for curricula, small initial corrections, and the stability studies in [[solver-in-the-loop-correction]] (sources/sciml/pbdl-book/diffphys-examples.md#recurrent-evaluation).
- **Iterative solvers as "time".** One can also unroll an iterative solver's iterations on purpose so a network can interact with it, e.g. learn a CG initial guess (sources/sciml/pbdl-book/diffphys.md, "IFT & Time" box; [[conjugate-gradient]]).
- **Better updates than the plain gradient** for badly scaled physics: [[scale-invariant-physics-updates]].
- **Discretise-then-optimise vs optimise-then-discretise**: DP is DtO applied to the code; the adjoint literature also derives continuous adjoints and discretises them (via U16: Petra-Stadler §3.1; facet of [[adjoint-method]]).

## Recognition

- A loss defined on the output of a simulation, with the unknown upstream (initial state, parameters, a control, or a network that feeds the simulator).
- "Train a network so that it works when coupled to a solver" (correction, control, closure) rather than to match stored data.
- A pressure / Poisson / linear solve inside the chain: differentiate implicitly, reuse the forward solver on the transposed system.
- Telling apart from [[pinn-residual-training]]: DP puts a *discretised solver* in the loop and differentiates it (hard constraint, chosen discretisation, global updates); a PINN puts the PDE *residual of a network* in the loss (soft constraint, no discretisation control, local updates).
- Telling apart from [[adjoint-method]]: same reverse sweep; DP is the discrete adjoint obtained by differentiating the code, usually with autodiff plus hand-written VJPs for the expensive steps.

## Applications

- **Upwind advection Jacobian (worked example).** $d_i(t+\Delta t)=d_i-\Delta t[u_i^+(d_{i+1}-d_i)+u_i^-(d_i-d_{i-1})]$, $u_i^+=\min(u_i/\Delta x,0)$, $u_i^-=\max(u_i/\Delta x,0)$. For $u_i<0$: $\mathcal P=(1+\frac{u_i\Delta t}{\Delta x})d_i-\frac{u_i\Delta t}{\Delta x}d_{i+1}$, so $\partial\mathcal P/\partial u_i=\frac{\Delta t}{\Delta x}(d_i-d_{i+1})$ and $\partial\mathcal P/\partial d_i=1+\frac{u_i\Delta t}{\Delta x}$ (sources/sciml/pbdl-book/diffphys.md#introducing-a-specific-advection-scheme). Numbers: $\Delta t/\Delta x=0.5$, $u_i=-1$, $d_i=1$, $d_{i+1}=0$: new $d_i=0.5$; $\partial\mathcal P/\partial u_i=0.5$ (less negative velocity means less outflow, so more density stays); $\partial\mathcal P/\partial d_i=0.5$. Note $\partial\mathcal P/\partial d_i=1-|u_i|\Delta t/\Delta x\in[0,1]$ exactly under the CFL condition: the backward pass multiplies by the transpose of the forward scheme matrix, so it is stable when the scheme is ([[fd-stability-von-neumann]]; this remark is taught directly).
- **Burgers initial-state reconstruction** (phiflow, periodic on $[-1,1]$ with $N=128$, so $\Delta x=2/128=1/64$, constraint at $t=0.5$ = step 16 of 32): the gradient of the step-16 $L^2$ loss w.r.t. the initial velocity, GD with `LR=5`; initial error about 0.38; the loss falls by about two orders of magnitude more than the PINN version at comparable runtime, and over the whole sequence the PINN error is more than 3x the DP error; the initial state itself is only weakly determined (many states fit the later constraint) (sources/sciml/pbdl-book/diffphys-code-burgers.ipynb#cell0, #cell4, #cell6, #cell9, #cell16, #cell20, #cell26).
- **Chorin projection** $\mathbf u^n=\mathbf u-\nabla\big((\nabla^2)^{-1}\nabla\cdot\mathbf u\big)$: gradients through the pressure solve by one more CG solve (sources/sciml/pbdl-book/diffphys.md#implicit-gradient-calculations; phiflow `differentiate_pressure` demo).
- **DP vs PINN discussion**: DP reuses numerical methods with controllable accuracy and gives global updates; PINNs struggle to propagate information backward in time and update locally; DP is "hard constraints" (sources/sciml/pbdl-book/diffphys-dpvspinn.md, sources/sciml/pbdl-book/diffphys-discuss.md).
- **Turbulent mixing layer** (List et al. 2022): with a differentiable second-order semi-implicit solver and 10 unrolled steps, DP training matches Reynolds stresses and TKE after 1024 steps better than unrolled supervised training; reaching the same accuracy without the network takes more than 14x longer (sources/sciml/pbdl-book/diffphys-examples.md#backpropagation-through-solver-steps).
- **Noise instead of DP**: perturbing inputs during training stabilises iterative models somewhat, but is undirected and less accurate than training through the solver (sources/sciml/pbdl-book/diffphys-examples.md#alternatives-noise; numbers in [[solver-in-the-loop-correction]]).
- **[tutorial] AISE Tutorial 10 (Coding Autodiff)**: a micrograd-style `Value` class, then a projectile problem solved by differentiating the physics model (tutorial; read by the U18 proposal, not re-checked here; no official solution). Tutorial 11 Task 2 (neural ODE, Lotka-Volterra) is the same move through an ODE solver (same caveat).
- **Neural-ODE memory**: reverse-time reconstruction vs checkpointing (via U16: implicit-layers tutorial ch. 3; not re-checked here).
- **Learned CG initial guess** and **SOL training**: [[solver-in-the-loop-correction]]; **guided posterior sampling** through a simulator: [[diffusion-posterior-guidance]].

Note (errata): PBDL's labels are reversed from the usual convention ($u^+$ is the *negative* part $\min(u/\Delta x,0)$); harmless but confusing. diffphys.md writes $\mathbf u(\mathbf u,t)$ for $\mathbf u(\mathbf x,t)$ and calls $\Delta\mathbf u=\partial L/\partial\mathbf u$ the "update" (the GD step is $-\eta\,\partial L/\partial\mathbf u$). All PBDL chain rules omit transposes (stated in the text); match carefully against the transposed-Jacobian notation of [[adjoint-method]].

## Facets

- statement
- derivation
- recognition
- applications
- vjp-not-jacobian
- monolithic-operators
- greedy-derivatives
- chain-through-time-sum
- gradient-time-unroll-formula
- upwind-jacobian-example
- backward-stable-iff-cfl
- implicit-solve-backward-with-AT
- dont-unroll-iterative-solvers
- optimise-without-nn-first
- nn-solver-composition-additive
- correction-vs-prediction
- exploding-gradients-rollout
- dp-vs-pinn

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
