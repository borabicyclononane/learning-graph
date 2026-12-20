---
id: scale-invariant-physics-updates
title: "Improved gradients for physics: inversion for scale invariance (SIP updates, half-inverse gradients)"
areas: [sciml]
prereqs: [differentiable-physics-training, newton-local-convergence]
confusable: [preconditioning]
shares_idea: [affine-invariant-newton, conditioning-condition-number, gd-quadratic-stability, preconditioning, pinn-operator-preconditioning, svd-low-rank-approximation]
sources: [sources/sciml/pbdl-book/physgrad.md#the-crux-of-the-matter, sources/sciml/pbdl-book/physgrad.md#gradient-descent, sources/sciml/pbdl-book/physgrad.md#quasi-newton-methods, sources/sciml/pbdl-book/physgrad.md#inverse-gradients, sources/sciml/pbdl-book/physgrad.md#inverse-simulators, sources/sciml/pbdl-book/physgrad.md#summary, sources/sciml/pbdl-book/physgrad-nn.md#nn-training, sources/sciml/pbdl-book/physgrad-nn.md#loss-functions, sources/sciml/pbdl-book/physgrad-hig.md#derivation, sources/sciml/pbdl-book/physgrad-hig.md#constructing-the-jacobian, sources/sciml/pbdl-book/physgrad-discuss.md#summary]
---

## Statement

Builds on: [[differentiable-physics-training]] (the chain of transposed-Jacobian products that gives $\partial L/\partial x$ and $\partial L/\partial\theta$) and [[newton-local-convergence]] (why a step that applies an inverse curvature is scale-free). This concept keeps that machinery and changes only the *update*: instead of the gradient step, take an **inverted** step.

The move: when a physics loss has badly scaled directions, the gradient-descent step $\Delta x_{\rm GD}=-\eta\,\partial L/\partial x$ has the wrong units, scales with the sensitivity of the physics (so the stable step is set by the stiffest direction), and stalls near the optimum. Replace it by an inversion-based step. PBDL names three, in decreasing order of how much of $\mathcal P$ they invert:

- **Inverse simulator (SIP, "physics gradient")**: with a local inverse $\mathcal P^{-1}(y;x_0)$ near the current $x_0$ and $y_0=\mathcal P(x_0)$,
$$\Delta x_{\rm PG}=\big(\mathcal P^{-1}(y_0+\Delta y;x_0)-x_0\big),\qquad\mathcal P(x_0+\Delta x_{\rm PG})=y_0+\Delta y\ \text{exactly.}$$
- **Inverse gradient (first-order version)**: $\Delta x_{\rm IG}=\frac{\partial x}{\partial y}\,\Delta y$, the linearisation of the inverse simulator; the step size is chosen as the desired $\Delta y$ instead of a learning rate $\eta$.
- **Half-inverse gradient (HIG)** for training a network $y(\theta)$ through the physics, truncated SVD of the joint Jacobian:
$$\boxed{\Delta\theta_{\rm HIG}=-\eta\Big(\frac{\partial y}{\partial\theta}\Big)^{-1/2}\Big(\frac{\partial L}{\partial y}\Big)^T,\qquad A^{-1/2}=V\Lambda^{-1/2}U^T\ \text{ with singular values below a threshold }\tau\text{ set to }0.}$$

Read it as: GD points the loss uphill in whatever units $x$ happens to have; an inverted step asks "what change of $x$ produces the change of $y$ I want", which is the same for any rescaling of $x$ or of the physics.

## Why it works

Worked toy (sources/sciml/pbdl-book/physgrad.md#the-crux-of-the-matter, computed here). Take $\mathcal P(x_1,x_2)=(x_1,\alpha x_2)$, $L=|\mathcal P|^2=x_1^2+\alpha^2x_2^2$, minimum at $0$. Then $\partial L/\partial x=(2x_1,2\alpha^2x_2)$ and the Hessian is $\mathrm{diag}(2,2\alpha^2)$.

1. **GD.** $x_1\leftarrow(1-2\eta)x_1$, $x_2\leftarrow(1-2\alpha^2\eta)x_2$. Stability in $x_2$ needs $\eta<1/\alpha^2$ ([[gd-quadratic-stability]]), so for $\alpha=10$, $\eta<0.01$ and the $x_1$ factor is at best about $1-0.02=0.98$ per step: progress along the well-scaled direction is held hostage by the stiff one. The condition number of the Hessian is $\alpha^2$ ([[conditioning-condition-number]]). Moreover the loss decrease $-\eta(\partial L/\partial x)^2$ carries the square of the scaling (the lesson of the PBDL $L=\alpha x$ example).
2. **Newton.** $\Delta x=-\eta H^{-1}\partial L/\partial x=-\eta\,x$ in both coordinates: $\alpha$ has dropped out, so the iteration is identical for every $\alpha$ (that is scale invariance: the optimisation path does not change under reparametrising the physics).
3. **Inverse simulator.** $\mathcal P^{-1}(y)=(y_1,y_2/\alpha)$; with $y^*=0$, $\Delta y=\eta(y^*-y)=-\eta y$ gives $\Delta x=\mathcal P^{-1}(y+\Delta y)-x=(-\eta x_1,-\eta x_2)$, the same step. For a nonlinear $\mathcal P$ the inverse simulator additionally includes all higher-order terms (PBDL: $\Delta x_{\rm PG}/\Delta y$ is the average of $\partial x/\partial y$ along the path from $y_0$ to $y_0+\Delta y$, by the fundamental theorem of calculus), and is made *local* (conditioned on $x_0$) so a multi-modal inverse does not average modes.
4. **Why a network needs a trick.** To train $\theta$ with the physics inverted (SIP training, sources/sciml/pbdl-book/physgrad-nn.md#nn-training): evaluate $x=f(y^*;\theta)$, $y=\mathcal P(x)$; take the Newton step of the loss in $y$ (for $L=\tfrac12|y-y^*|^2$, $\Delta y=\eta(y^*-y)$, no Hessian needed); invert the physics to get $\tilde x=x+\Delta x_{\rm PG}$; train $\theta$ by ordinary GD/Adam on the **proxy loss** $\tfrac12|x-\tilde x|^2$ with $\tilde x$ held constant. The proxy is not a supervised loss in $x$: $\tilde x$ depends on the network's own $x$ through $\mathcal P^{-1}(\cdot;x)$, so modes are not averaged. The effective learning rate is $\eta\cdot\eta_{\rm NN}$.
5. **HIG.** Gauss-Newton for $L=\tfrac12\|y-y^*\|^2$ is $-\eta\big((\partial y/\partial\theta)^T\partial y/\partial\theta\big)^{-1}(\partial y/\partial\theta)^T(\partial L/\partial y)^T=-\eta(\partial y/\partial\theta)^{-1}(\partial L/\partial y)^T$ for a full-rank Jacobian (the pseudo-inverse in general), but a full inverse explodes on small singular values. HIG uses the SVD $A=U\Lambda V^T$ of the (batch-stacked) Jacobian and applies $\Lambda^{-1/2}$ rather than $\Lambda^{-1}$, with singular values below $\tau$ set to zero. Zeroing, not clamping at $\tau$, because a clamped small value would produce a large factor $\tau^{-1/2}$ along exactly the unreliable singular vectors. Half-inversion sits between GD (no inversion) and Gauss-Newton (full), analogous to Adam's division by $\sqrt{\mathrm{diag}(J^TJ)}$, but with the full Jacobian instead of its diagonal.

## Variants and scaling up

- **Stacking over the mini-batch**: $\partial y/\partial\theta$ is the vertical concatenation of per-sample Jacobians $\partial y_i/\partial\theta|_{x_i}$, giving an $L^2$-optimal direction for the whole batch rather than an average of per-sample directions; HIG profits from larger batches (sources/sciml/pbdl-book/physgrad-hig.md#constructing-the-jacobian).
- **What each method makes scale-invariant**: SIP only the physics component (needs an inverse simulator); HIG jointly the network and physics (needs an SVD of a large Jacobian, uses only first-order information) (sources/sciml/pbdl-book/physgrad-discuss.md#summary). These are the same ideas as preconditioning the training step ([[preconditioning]]) and, for the Newton picture, the affine invariance of [[affine-invariant-newton]]; [[pinn-operator-preconditioning]] is the analogous fix for PINN training. The truncated SVD is that of [[svd-low-rank-approximation]].
- **Costs**: SIP training iterations take about 3 times as long as Adam in PBDL's synthetic test, with accuracy that survives badly conditioned problems where Adam degrades (sources/sciml/pbdl-book/physgrad-nn.md#sip-training-in-action).

## Recognition

- Slow or stalled training through a solver whose output components differ greatly in sensitivity (units, stiff vs soft modes), or an Adam run that works at one scaling and fails at another.
- An available (even approximate or local) inverse of the physics, or an affordable SVD of the joint Jacobian: reach for SIP or HIG.
- Telling apart: ask which transformations the method is invariant under. GD: orthogonal changes only. Newton and Gauss-Newton: affine in $x$. SIP: nonlinear reparametrisations that $\mathcal P^{-1}$ undoes. HIG: partially (half-inversion regularises the full inversion). This is the PBDL version of the affine-invariance idea.

## Applications

- **The $\alpha$-scaling toy and the comparison of GD, quasi-Newton and inverse gradients on units, sensitivity, convergence near the optimum, composition and Hessian cost** (sources/sciml/pbdl-book/physgrad.md#gradient-descent, #quasi-newton-methods, #inverse-gradients).
- **SIP training on $\mathcal P(x)=(\sin(\hat x_1)/\xi,\hat x_2\xi)$**, $\hat x=R_\phi x$: well-conditioned $\xi=1$ all methods converge; at $\xi=32$ only SIP and Adam succeed; as $\phi$ couples the coordinates Adam deteriorates by more than an order of magnitude because its diagonal normalisation ignores off-diagonal terms (sources/sciml/pbdl-book/physgrad-nn.md#sip-training-in-action).
- **HIG on a 2-D toy** $\hat y=(\sin6x,\cos9x)$ with scaled loss: with $\lambda=0.01$ Adam and Gauss-Newton both stall at loss about 0.2 while GN saturates its neurons through gradient explosion (sources/sciml/pbdl-book/physgrad-hig.md#ill-conditioned; the HIG result itself is shown in a figure).
- Not covered at this level: the SIP/HIG code notebooks and the coupled-oscillator experiment.

## Facets

- statement
- derivation
- recognition
- applications
- scaling-toy-alpha
- units-argument
- inverse-gradient
- local-inverse-simulator
- sip-proxy-loss
- half-inverse-svd
- truncation-vs-clamping

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
