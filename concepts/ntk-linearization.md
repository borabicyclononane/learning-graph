---
id: ntk-linearization
title: Neural tangent kernel: linearize the network, train a kernel
areas: [18.S995, sciml]
prereqs: [subgaussian-subexponential, union-bound-epsilon-net]
confusable: [mean-field-particle-limit, mup-width-scaling, gauss-newton-least-squares]
shares_idea: [spectral-bias, gd-quadratic-stability, descent-lemma-rate-hierarchy, newton-kantorovich, union-bound-epsilon-net, gauss-newton-least-squares, pinn-residual-training, pinn-operator-preconditioning, kernel-and-query-lower-bounds]
sources: [sources/18.S995/lecture-02-standard-param.pdf#p3, sources/18.S995/lecture-02-standard-param.pdf#p4, sources/18.S995/lecture-02-standard-param.pdf#p5, sources/18.S995/lecture-02-standard-param.pdf#p6, sources/18.S995/lecture-02-standard-param.pdf#p7, sources/18.S995/lecture-02-standard-param.pdf#p8, sources/18.S995/lecture-03-ntk.pdf#p1, sources/18.S995/lecture-03-ntk.pdf#p2, sources/18.S995/lecture-03-ntk.pdf#p3, sources/18.S995/lecture-03-ntk.pdf#p4, sources/18.S995/lecture-03-ntk.pdf#p5, sources/18.S995/lecture-03-ntk.pdf#p6, sources/18.S995/lecture-03-ntk.pdf#p7, sources/18.S995/lecture-03-ntk.pdf#p8, sources/18.S995/feature-learning.pdf#p4, arXiv:2007.14527#sec3.1, arXiv:2007.14527#sec4, arXiv:2607.21716#sec3.1]
---

## Statement

The move: in a parameterization where **every parameter moves by a vanishing amount but the output moves by $\Theta(1)$**, replace the network by its first-order Taylor expansion at initialization. Training becomes (S)GD on a linear model with fixed features $\nabla_\theta f_{\theta(0)}(x)$, i.e. kernel (S)GD with the **neural tangent kernel**; the kernel concentrates (law of large numbers over neurons) on a deterministic limit $K^\infty$. To make this rigorous for all time, keep $\theta$ in a ball on which the Jacobian barely changes, and show training never leaves the ball.

Lecture 3 (two-layer network, NTK parameterization, Def. 1: $W_{ij}\sim\mathcal N(0,1/\mathrm{fan\_in})$, LR $\eta_0/\mathrm{fan\_in}$; equivalently $\mathcal N(0,1)$ with forward multiplier $1/\sqrt{\mathrm{fan\_in}}$ and LR $\eta_0$):
$$f_\theta(x)\approx f^{lin}_\theta(x):=f_{\theta(0)}(x)+\langle\nabla_\theta f_{\theta(0)}(x),\theta-\theta(0)\rangle,\qquad \text{Thm 1: }\max_{0\le t\le T}|f_t(x)-f^{lin}_t(x)|\le\frac{C_T}{\sqrt m}\ \text{w.h.p.}$$
One SGD step on $(x,y)$ moves the linear model's prediction at $x'$ by
$$\delta f^{lin}(x')=-\eta_0\,\ell'(f^{lin}(x),y)\,K(x,x'),\qquad K(x,x')=\sum_iK_i,\ K_i=c_i\langle\nabla_{\theta_i}f_{\theta(0)}(x),\nabla_{\theta_i}f_{\theta(0)}(x')\rangle=\langle\psi(x),\psi(x')\rangle,$$
$c_i$ the LR multiplier of parameter group $i$, $\psi(x)=(\sqrt{c_i}\nabla_{\theta_i}f_{\theta(0)}(x))_i$. Global convergence (Thm 2): MSE $L(\theta)=\frac1{2n}\|f_\theta(X)-y\|^2$, gradient flow, inputs of bounded RMS norm, $\sigma',\sigma''$ bounded, $\lambda:=\lambda_{\min}(K^\infty(X,X))>0$:
$$\boxed{m=\tilde\Omega(n^2/\lambda^2)\ \Longrightarrow\ L(\theta(t))\le e^{-\lambda t/n}L_0\quad\text{for all }t\ge0,\ \text{w.h.p.}}$$

Read it as: in NTK scaling each neuron moves $O(1/\sqrt m)$ in a coordinated direction; $m$ tiny aligned moves add up to an $O(1)$ change in $f$ while the gradients (features) stay frozen, so the network *is* a kernel machine, and on the training set $\dot r=-\frac1nK r$ with $r=f(X)-y$.

## Why it works

**Why features freeze (L03 p3-4).** For hidden layer $\ell$, one step changes the preactivations by $\delta h_\ell=-\eta_0\ell'\frac{\|\sigma(h_{\ell-1})\|^2}{m_{\ell-1}}g_\ell$ with $g_\ell=\nabla_{h_\ell}f$ of coordinate size $m_\ell^{-1/2}$, so each activation moves $\tilde O(m_\ell^{-1/2})$; but $\delta f\approx\langle g_\ell,\delta h_\ell\rangle$ with the two vectors aligned, so $m_\ell$ contributions of size $1/m_\ell$ add to $\Theta(1)$. For the gradients themselves ($\partial f/\partial a_j=\sigma(h_j)$, $\nabla_{w_j}f=a_j\sigma'(h_j)x$): $h_j$ barely moves, and $a_j$ moves $O(1/m)$ per step against its initial scale $1/\sqrt m$. So $\nabla_\theta f$ stays near its initial value (smooth $\sigma$).

**Kernel GD (L03 p4).** With frozen gradients, $\delta f^{lin}(x')=\langle\nabla_\theta f^{lin}(x'),\delta\theta\rangle$ and $\delta\theta_i=-\eta_0c_i\ell'\nabla_{\theta_i}f_{\theta(0)}(x)$, giving the formula above.

**Infinite-width kernel (L03 p4-5).** $K^{(0)}(x,x')=\frac1m\sum_j\sigma(w_j\cdot x)\sigma(w_j\cdot x')+\frac{x\cdot x'}d\sum_ja_j^2\sigma'(w_j\cdot x)\sigma'(w_j\cdot x')$; write $a_j^2=(ma_j^2)/m$ with $ma_j^2$ i.i.d. of mean 1, so by the LLN
$$K^\infty(x,x')=\mathbb E_w[\sigma(w\cdot x)\sigma(w\cdot x')]+\frac{x\cdot x'}d\,\mathbb E_w[\sigma'(w\cdot x)\sigma'(w\cdot x')],\quad w\sim\mathcal N(0,I_d/d);$$
for ReLU, with $\theta$ the angle, $K^\infty=\frac{\|x\|_{RMS}\|x'\|_{RMS}}{2\pi}[\sin\theta+(\pi-\theta)\cos\theta]+\frac{x\cdot x'}d\frac{\pi-\theta}{2\pi}$ (arc-cosine kernels, L02 Prop. 1). The first term is $K^{RF}$, which also gives the init law $f_0\mid W\sim\mathcal N(0,K^{RF})$; the dynamics use $K^\infty=K^{RF}+K_1$.

**Theorem 2 proof (L03 p6-8), forward multipliers $f=\frac1{\sqrt m}a^\top\sigma(\frac1{\sqrt d}Wx)$, all entries $\mathcal N(0,1)$, common LR.**
1. *Kernel at init is well conditioned.* Each entry $K(0;x_i,x_k)$ is an average of $m$ i.i.d. sub-exponential neuron terms with mean $K^\infty(x_i,x_k)$: fluctuation $\tilde O(m^{-1/2})$; union bound over $n^2$ pairs; $\|\cdot\|_{op}\le\|\cdot\|_F\le n\max|\cdot|=\tilde O(n/\sqrt m)$. So $m=\tilde\Omega(n^2/\lambda^2)$ gives $\lambda_{\min}(K(0))\ge3\lambda/4$ ([[subgaussian-subexponential]], [[union-bound-epsilon-net]]).
2. *Jacobian stability on a ball* $B_R=\{\|\theta-\theta(0)\|\le R\}$: $\|h-h(0)\|\lesssim R$; $\|\nabla_af-\nabla_af_{\theta(0)}\|\lesssim R/\sqrt m$ ($\sigma'$ bounded); $\nabla_Wf$ splits as $(a-a(0))\odot\sigma'(h)+a(0)\odot(\sigma'(h)-\sigma'(h(0)))$, giving $\tilde O(R/\sqrt m)$ using $\sigma''$ bounded and $\|a(0)\|_\infty=\tilde O(1)$. Summing over $n$ inputs: $\|J_\theta-J(0)\|_F^2\le\tilde O(nR^2/m)$. Choose $R=\tilde\Theta(\sqrt{m\lambda/n})$ so $\|J_\theta-J(0)\|_{op}\le\sqrt{3\lambda/4}-\sqrt{\lambda/2}$, hence $\sigma_{\min}(J_\theta)\ge\sqrt{\lambda/2}$ and $K_\theta=J_\theta J_\theta^\top\succeq\frac\lambda2I$ on $B_R$.
3. *First exit.* Let $\tau$ be the first time $\theta$ hits $\partial B_R$. For $t<\tau$: $\frac{dL}{dt}=-\|\nabla L\|^2=-\frac1{n^2}r^\top Kr\le-\frac\lambda nL$ (using $r^\top Kr\ge\frac\lambda2\|r\|^2=\lambda nL$): a PL inequality with $\mu=\lambda/n$ on the ball, so $L\le e^{-\lambda t/n}L_0$.
4. *Path length.* With arclength $s$, $\frac{dL}{ds}=-\|\nabla L\|\le-\sqrt{\lambda L/n}$, so $\frac{d\sqrt L}{ds}\le-\frac12\sqrt{\lambda/n}$: $\sqrt L$ drops a fixed amount per unit distance, so $\|\theta(t)-\theta(0)\|\le s(t)\le2\sqrt{nL_0/\lambda}$.
5. *Close.* $L_0=\tilde O(1)$, so for a large enough constant in $m=\tilde\Omega(n^2/\lambda^2)$ the path bound is $<R$; continuity rules out a finite $\tau$.

**Worked example (taught directly, from the L03 formula).** ReLU, $n=2$ orthogonal inputs with $\|x\|_{RMS}=1$. Diagonal: $\theta=0$ gives $\frac1{2\pi}\pi+1\cdot\frac\pi{2\pi}=1$. Off-diagonal: $\theta=\pi/2$, $x\cdot x'=0$ gives $\frac1{2\pi}(1+0)=\frac1{2\pi}$. So $K^\infty(X,X)=\begin{pmatrix}1&1/2\pi\\1/2\pi&1\end{pmatrix}$, eigenvalues $1\pm\frac1{2\pi}\approx1.159,\ 0.841$ with eigenvectors $(1,\pm1)/\sqrt2$. Linearized flow $\dot r=-\frac12Kr$: the "same-sign" residual component decays like $e^{-0.58t}$, the "opposite-sign" one like $e^{-0.42t}$, and Thm 2's guarantee is $L\le e^{-0.42t}L_0$ (with $\lambda=0.841$, $n=2$). (Thm 2 itself excludes ReLU; the kernel arithmetic is the point here.)

## Variants and scaling up

- **SP freezes the first layer (L02 Thm 1).** In SP, $\|\nabla_af\|^2=\Theta(m)$ vs $\|\nabla_Wf\|_F^2=\Theta(d)$, so the stable LR is $\eta\asymp1/m$ and the first layer contributes $\Theta(d/m)$: the network converges to the random-features model, $\sup_{\|x\|\le R}|f_{\theta_T}(x)-f_{\tilde\theta_T}(x)|\le C_T/m$ (proof: $\|W_t-W_0\|_F=O(m^{-1})$, induction $\|d_t\|=\|a_t-\tilde a_t\|=O(m^{-3/2})$, assuming $\|W_0\|_2=O(\sqrt m)$). Limit (Cor. 1): $F_0\sim\mathcal N(0,K^{(\infty)})$, $F_{t+1}=F_t-\eta_0\ell'((F_t)_{i_t},y_{i_t})K^{(\infty)}_{:,i_t}$ with $K^{(m)}=\frac1m\langle\phi(x),\phi(x')\rangle\to\mathbb E_w\sigma(w\cdot x)\sigma(w\cdot x')$ (the NNGP kernel). Simulating the limit costs $O(n^2d+nT)$ vs the network's $O(mdT)$.
- **LR multipliers = forward multipliers (L03 Prop. 1):** $\hat W^{(0)}=c^{-1/2}W^{(0)}$, forward pass with $\sqrt c\hat W$, LR $\eta_0$ reproduces LR $c\eta_0$: $W^{(t)}=\sqrt c\hat W^{(t)}$ (induction + chain rule).
- **Deep NTK (L03 Prop. 2, proof = HW1):** $K_1=H_1$, $K_\ell=H_\ell+\dot H_\ell K_{\ell-1}$, $H_1=\langle x,x'\rangle/d$, $H_\ell=\mathbb E\sigma(U)\sigma(V)$, $\dot H_\ell=\mathbb E\sigma'(U)\sigma'(V)$ with $(U,V)$ Gaussian of covariance from $H_{\ell-1}$. Deep SP at LR $\eta_0/m$: same recursion with $K_1=0$.
- **Memorization (L03 Prop. 3, Montanari-Zhong):** inputs uniform on the sphere of radius $\sqrt d$, ReLU, $n=d^{O(1)}$, $m=\tilde\Omega(1+n/d)$: $\lambda_{\min}(K^\infty)\asymp\lambda_{\min}(K^m)=\Theta(1)$, so $md=\tilde\Omega(n)$ parameters suffice: one sample per parameter.
- **Limits of the kernel regime.** NTK features are fixed and independent of the labels, so a degree-$p$ part of the target costs $d^p$ samples: [[kernel-and-query-lower-bounds]]; what is learned first is [[spectral-bias]]. Increasing feature movement is [[mup-width-scaling]]; the two-layer feature-learning limit is [[mean-field-particle-limit]].
- **NTK vs Gauss-Newton (taught directly; via U16).** $K=JJ^\top$ ($n\times n$, function space) and the Gauss-Newton matrix $J^\top J$ ($p\times p$, parameter space) share nonzero eigenvalues, so for MSE the sharpness of the linearized loss is $\lambda_{\max}(K)/n$ and GD on it is stable for $\eta\lambda_{\max}(K)/n<2$ ([[gauss-newton-least-squares]], [[gd-quadratic-stability]]). Meterez et al. 2026 call the linearized loss at a checkpoint the NTK / GN-proximal model and its Hessian the Gauss-Newton matrix (from paper: arXiv:2607.21716 §3.1).

## Recognition

- "What happens to a wide network trained with small per-parameter steps": linearize, compute the kernel, analyze kernel GD.
- A convergence proof for an overparameterized nonlinear least-squares model: well-conditioned Jacobian at init + Jacobian Lipschitz on a ball + PL on the ball + path length bound (same skeleton as Newton-Kantorovich's "iterates never leave the ball", [[newton-kantorovich]]).
- "Do the hidden features change?": compare $\|\delta h\|_{RMS}$ to $m^{-1/2}$.
- A PINN or operator net analyzed by "the residual obeys $\dot r=-Kr$": PINN NTK.

## Applications

- **SP $\to$ random features**: gradient-norm bookkeeping, Thm 1 with proof, kernel/NNGP limit, Cor. 1, cost table, MNIST 3-vs-5 experiments (wider trains slower in SP) (sources/18.S995/lecture-02-standard-param.pdf#p3 to #p8).
- **NTK parameterization, Prop. 1, Def. 1** (sources/18.S995/lecture-03-ntk.pdf#p2, sources/18.S995/lecture-03-ntk.pdf#p3).
- **Linearization Thm 1, kernel formula, two-layer and deep NTK** (sources/18.S995/lecture-03-ntk.pdf#p3 to #p6).
- **Global convergence Thm 2** (core worked proof; sources/18.S995/lecture-03-ntk.pdf#p6, sources/18.S995/lecture-03-ntk.pdf#p7, sources/18.S995/lecture-03-ntk.pdf#p8); Thm 2 excludes ReLU ($\sigma'$ not Lipschitz): count sign-flipping neurons instead (Du et al. 2019), L03 p8.
- **Memorization Prop. 3; NTK factual recall with $\tilde O(n)$ parameters (Nichani et al. 2025)** (sources/18.S995/lecture-03-ntk.pdf#p8).
- **NTK vs mean field on a single-index target**: NTK test loss plateaus until $n\approx d^2$ then $d^4$ (best linear, then best quadratic fit of ReLU) while the mean-field net drops at $n\approx d$ (sources/18.S995/feature-learning.pdf#p4).
- **PINN NTK (from paper: Wang-Yu-Perdikaris, arXiv:2007.14527):** $\frac d{dt}\begin{pmatrix}u(x_b,\theta)\\\mathcal Lu(x_r,\theta)\end{pmatrix}=-\begin{pmatrix}K_{uu}&K_{ur}\\K_{ru}&K_{rr}\end{pmatrix}\begin{pmatrix}u(x_b,\theta)-g(x_b)\\\mathcal Lu(x_r,\theta)-f(x_r)\end{pmatrix}$ (§3.1, Lemma 3.1, eq. 3.8); deterministic limit at init (Thm 4.3) and constancy during training for one hidden layer on 1D Poisson (Thm 4.4); deeper cases conjectured. Consequences in [[spectral-bias]] and [[pinn-residual-training]].
- Quiz/pset coverage: deep NTK recursion is HW1 (not committed); $\|W_0\|_2=O(\sqrt m)$ is HW0 (not committed).

Note (errata): none found. (The draft flagged a possible $\|x\|\|x'\|$ vs $\|x\|_{RMS}\|x'\|_{RMS}$ inconsistency between L02 and L03; both local PDFs use the RMS form.)

## Facets

- statement
- derivation
- recognition
- applications
- linearized-model
- per-step-function-update
- empirical-ntk-feature-map
- lr-as-forward-multiplier
- ntk-parameterization
- why-features-freeze
- sp-freezes-first-layer
- random-features-nngp-kernel
- arc-cosine-kernel
- deep-ntk-recursion
- kernel-concentration-at-init
- jacobian-stability-on-ball
- pl-on-the-ball
- path-length-bound
- first-exit-argument
- memorization-lambda-min
- ntk-JJt-vs-gauss-newton-JtJ
- pinn-block-ntk

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
