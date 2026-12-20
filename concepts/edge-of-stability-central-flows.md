---
id: edge-of-stability-central-flows
title: Edge of stability: self-stabilization and the central flow
areas: [18.S995]
prereqs: [gd-quadratic-stability, momentum-heavy-ball]
confusable: [gd-quadratic-stability, descent-lemma-rate-hierarchy]
shares_idea: [kkt-conditions, tangent-normal-cone-optimality, ode-stability-regions-stiffness, descent-lemma-rate-hierarchy, eigenvalue-perturbation-hellmann-feynman, preconditioning, momentum-heavy-ball, pinn-residual-training, pinn-operator-preconditioning]
sources: [sources/18.S995/optimization.pdf#p1, arXiv:2103.00065#sec2, arXiv:2103.00065#sec3.1, arXiv:2103.00065#sec3.2, arXiv:2103.00065#appB, arXiv:2103.00065#appC, arXiv:2209.15594#sec3, arXiv:2209.15594#sec4.1, arXiv:2209.15594#sec4.2, arXiv:2209.15594#sec5.3, arXiv:2410.24206#sec3.2, arXiv:2410.24206#sec3.3, arXiv:2410.24206#sec4, arXiv:2410.24206#sec5, arXiv:2207.14484#sec2, arXiv:2207.14484#sec4, arXiv:2207.14484#appA]
---

## Statement

Everything here is from papers: the 11/19 lecture "EoS & Central Flows" (and the untitled 11/24, 12/1 lectures) have no posted notes. The course notes only frame it: local quadratic Taylor expansions along the trajectory approximate real training, and central flows formalize this while "additionally account[ing] for how the Hessian evolves" (sources/18.S995/optimization.pdf#p1).

The move (from paper: Damian-Nichani-Lee 2023; Cohen-Damian-Talwalkar-Kolter-Lee 2025): when GD's **sharpness** $S(w)=\lambda_{\max}(\nabla^2L(w))$ reaches the quadratic stability limit $2/\eta$, the quadratic model predicts divergence, but GD does not diverge. **Stop tracking the oscillating iterate and model its time average.** Write $w_t=\bar w_t+x_tu_t$ ($u$ the top Hessian eigenvector, $\mathbb E x_t=0$), expand the gradient to **third** order so the oscillation contributes a sharpness-reducing force $\frac12x^2\nabla S$, and close the system by demanding that $S$ stay at $2/\eta$:
$$\frac{dw}{dt}=-\eta\Big[\nabla L(w)+\tfrac12\sigma^2(t)\nabla S(w)\Big],\qquad \sigma^2=\frac{2\langle\nabla S(w),-\nabla L(w)\rangle}{\|\nabla S(w)\|^2}\quad\text{(CF25 eqs. 11, 13-14)},$$
$$\boxed{\frac{dw}{dt}=-\eta\,\Pi^\perp_{\nabla S(w)}\nabla L(w),\qquad \Pi^\perp_v=I-\frac{vv^\top}{\|v\|^2}}\quad\text{(CF25 eq. 15)}.$$
Read it as: **at the edge of stability GD is gradient flow projected onto the stable region $\{S\le2/\eta\}$**; the oscillation variance $\sigma^2$ is (half of) the Lagrange multiplier of that constraint, nonzero only when the constraint is active.

The local mechanism (self-stabilization, SS23 §4.1, eq. 3): with $\theta^\star$ a reference point, $x=u\cdot(\theta-\theta^\star)$ (the unstable direction), $y=\nabla S\cdot(\theta-\theta^\star)$ (sharpness displacement), $\alpha=-\nabla L\cdot\nabla S$ (progressive-sharpening rate), $\beta=\|\nabla S\|^2$, and $\nabla S=\nabla^3L(u,u)$:
$$x_{t+1}\approx-(1+\eta y_t)x_t,\qquad y_{t+1}\approx y_t+\eta\Big(\alpha-\frac\beta2x_t^2\Big),\qquad \delta^2:=\frac{2\alpha}\beta.$$

## Why it works

**Phenomenon (from paper: Cohen et al. 2021, arXiv:2103.00065).** On a quadratic, GD diverges iff some Hessian eigenvalue exceeds $2/\eta$ (§2 Prop. 1; [[gd-quadratic-stability]]). In real nets trained by full-batch GD: (i) *progressive sharpening*: while $S<2/\eta$ it keeps rising (§3.1); (ii) *edge of stability*: after it first crosses $2/\eta$ GD does not diverge; $S$ hovers at or just above $2/\eta$ and the loss is non-monotone over short times but decreases over long times (§3.2). Cutting $\eta$ from $2/200$ to $2/300$ mid-run makes $S$ rise immediately until GD is back at the new edge (Fig. 6): the $2/\eta$ constraint acts as active.

**Self-stabilization derivation (from paper: SS23 §4.1; steps filled in).** Expand $\nabla L(\theta)\approx\nabla L(\theta^\star)+H(\theta-\theta^\star)+\frac12\nabla^3L[\theta-\theta^\star,\theta-\theta^\star]$ with $\nabla L(\theta^\star)\cdot u=0$.
1. Along $u$: $x_{t+1}=x_t-\eta\,u\cdot\nabla L\approx(1-\eta S(\theta_t))x_t$, and $S(\theta_t)\approx2/\eta+y_t$, so $x_{t+1}\approx-(1+\eta y_t)x_t$: $y>0$ (too sharp) makes $|x|$ grow, $y<0$ makes it shrink.
2. Along $\nabla S$: $y_{t+1}=y_t-\eta\nabla S\cdot\nabla L\approx y_t+\eta\alpha-\eta\nabla S\cdot\frac12\nabla^3L[u,u]x_t^2=y_t+\eta(\alpha-\frac\beta2x_t^2)$: sharpening at rate $\alpha$, pushed down by the cubic term once the oscillation is large.
3. Four stages: progressive sharpening ($y$ rises at rate $\eta\alpha$), blowup ($|x|$ grows once $S>2/\eta$), self-stabilization ($x^2>\delta^2$ pulls $S$ down), return to stability ($S<2/\eta$, $|x|$ shrinks). Continuous model $\dot X=XY$, $\dot Y=\alpha-\frac\beta2X^2$ (a Lotka-Volterra system) conserves $g(X,Y)=h(\frac{\beta X^2}{2\alpha})+\frac{Y^2}\alpha$, $h(z)=z-\log z-1$ (SS23 §4.2, Lemma 3), so it cycles around $X^2=\delta^2$, $Y=0$.
4. Theorem 1 (SS23 §5.3): GD tracks projected GD $\theta^\dagger_{t+1}=\mathrm{proj}_{\mathcal M}(\theta^\dagger_t-\eta\nabla L(\theta^\dagger_t))$ on $\mathcal M=\{S\le2/\eta,\ \nabla L\cdot u=0\}$, with $L(\theta_t)=L(\theta^\dagger_t)+\hat x_t^2/\eta+O(\delta^2/\eta)$ and $\theta_t=\theta^\dagger_t+\hat v_t+O(\delta)$. Assumptions: progressive sharpening $\alpha>0$, an eigengap ($\lambda_2<c/\eta$, $c<2$), third-derivative regularity, small $\varepsilon=\eta\sqrt{\alpha}$.

**Central flow derivation (from paper: CF25 §3.2.1; steps filled in).**
1. Taylor: $\nabla L(\bar w+xu)\approx\nabla L(\bar w)+xS(\bar w)u+\frac12x^2\nabla S(\bar w)$ (the cubic term is $\frac12\nabla^3L[u,u]x^2$, and $\nabla^3L[u,u]=\nabla S$ by first-order eigenvalue perturbation, [[eigenvalue-perturbation-hellmann-feynman]]).
2. Average over the oscillation ($\mathbb Ex=0$, $\mathbb Ex^2=\sigma^2$): $\mathbb E\nabla L\approx\nabla L(\bar w)+\frac12\sigma^2\nabla S(\bar w)$, an **implicit sharpness penalty**. The time-averaged trajectory follows $\dot w=-\eta[\nabla L+\frac12\sigma^2\nabla S]$ (GD flow is written $\dot w=-\eta\nabla L$ so that step $t$ matches time $t$).
3. Close: $\sigma^2$ is whatever keeps $S$ at $2/\eta$: $\frac{dS}{dt}=\nabla S\cdot\dot w=-\eta\big(\nabla S\cdot\nabla L+\frac12\sigma^2\|\nabla S\|^2\big)=0\Rightarrow\sigma^2=\frac{2\langle\nabla S,-\nabla L\rangle}{\|\nabla S\|^2}$.
4. Substitute: $\dot w=-\eta\big(\nabla L-\frac{\langle\nabla S,\nabla L\rangle}{\|\nabla S\|^2}\nabla S\big)=-\eta\Pi^\perp_{\nabla S}\nabla L$.
5. KKT reading (bridge, taught directly): for $\min L$ s.t. $S(w)\le2/\eta$, $\frac12\sigma^2\ge0$ plays the multiplier, with complementarity $\sigma^2(S-2/\eta)=0$; the flow is $-\nabla L$ projected onto the tangent cone of the stable set (CF25 states the tangent-cone equivalence) ([[kkt-conditions]], [[tangent-normal-cone-optimality]]).

**Worked example (taught directly, toy).** Suppose at some $w$ on the edge, $\nabla L=(1,1)$ and $\nabla S=(0,-2)$ (only the second coordinate changes the sharpness; $\alpha=\langle\nabla S,-\nabla L\rangle=2>0$ means plain GD would sharpen). Then $\sigma^2=2\cdot2/4=1$, and $\dot w=-\eta[(1,1)+\frac12(0,-2)]=-\eta(1,0)$; check $\dot S=\nabla S\cdot\dot w=0$. The flow keeps descending along the sharpness-neutral direction and cancels exactly the motion that would raise $S$. The predicted time-averaged loss is $L+\frac12\sigma^2\cdot\frac2\eta=L+1/\eta$. If instead $\langle\nabla S,-\nabla L\rangle\le0$ (GD would not sharpen), the constraint is inactive, $\sigma^2=0$ and the central flow is plain gradient flow.

## Variants and scaling up

- **Momentum thresholds (from paper: EOS21 App. B).** Heavy ball $\frac{2+2\beta}\eta$ (update $v_{t+1}=\beta v_t-\eta\nabla f(x_t)$); Nesterov $\frac1\eta\frac{2+2\beta}{1+2\beta}$; sharpness rises to these and plateaus (Fig. 7). Derivation: [[momentum-heavy-ball]].
- **Adam's adaptive edge of stability (core; from paper: Cohen, Ghorbani, Krishnan et al. 2022, arXiv:2207.14484).** Adam: $m_{t+1}=\beta_1m_t+(1-\beta_1)g_{t+1}$, $\nu_{t+1}=\beta_2\nu_t+(1-\beta_2)g_{t+1}^{\circ2}$, $P_{t+1}=\mathrm{diag}(\nu_{t+1}^{1/2})+\varepsilon I$, $x_{t+1}=x_t-\eta P_{t+1}^{-1}m_{t+1}$ (§2, eq. 1). Freeze $P$ ("frozen Adam") and substitute $z=P^{1/2}x$: this is EMA heavy ball on $\tilde H=P^{-1/2}HP^{-1/2}$, so it is unstable iff the **preconditioned sharpness**
$$\lambda_1(P^{-1}H)=\lambda_1(P^{-1/2}HP^{-1/2})>\frac{2+2\beta_1}{(1-\beta_1)\eta}=\frac{38}\eta\ \ (\beta_1=0.9)$$
(Lemma 2, Prop. 1, App. A.1-A.2). Empirically, in full-batch training $\lambda_1(P_t^{-1}H_t)$ rises to and equilibrates at $\approx38/\eta$ across LRs, $\beta_1,\beta_2$, architectures (Fig. 1, 4, 5), while the raw sharpness $\lambda_1(H_t)$ can keep rising (Fig. 8): instability makes gradients large, $\nu_t$ and $P_t$ grow, the preconditioned sharpness drops, and the cycle repeats (§6). Caveats: the threshold is derived for frozen Adam and applied to real Adam empirically (short horizons only); minibatch Adam sits below the full-batch threshold, more so at small batch; at very small LRs preconditioned sharpness can stay below threshold (App. D); small $\eta$ or small $\beta_2$ gives sharper solutions.
- **RMSProp central flows (from paper: CF25 §4-5).** Scalar RMSProp: effective sharpness $S^{\rm eff}=\eta S(w)/\sqrt\nu$ equilibrates at 2, i.e. the effective step $\eta/\sqrt\nu$ tracks $2/S(w)$, the largest stable step (eq. 28); per-coordinate RMSProp: $S^{\rm eff}=\lambda_1(P_t^{-1}H)$, $P_t=\mathrm{diag}(\sqrt{\nu_t}/\eta)$, also equilibrates at 2 (eq. 31). The central flow then regularizes toward flatter regions, where larger effective steps are allowed ("acceleration via regularization"). Stretch facet; I did not read CF25's exact scalar-RMSProp $\sigma^2$ formula past the first 100k characters, so it is not stated here.
- **Several eigenvalues at $2/\eta$ (from paper: CF25 §3.2.2, eqs. 19-20).** $\dot w=-\eta[\nabla L+\frac12\nabla_w\langle H(w),\Sigma(t)\rangle]$ with $\Sigma\succeq0$ supported on the $2/\eta$ eigenspace and no eigenvalue pushed above $2/\eta$: a semidefinite complementarity problem (App. A). Stretch facet.
- **Predictions (CF25 §3.3).** Time-averaged loss $\mathbb E[L(w_t)]\approx L(w(t))+\frac1\eta\mathrm{tr}\Sigma(t)$ (eqs. 22-23; for one eigenvalue $L+\frac12\sigma^2\cdot\frac2\eta$). Prop. 1: $\frac d{dt}L(w(t))\le0$ (the central-flow loss is a valid potential, unlike the raw GD loss). Prop. 2: $\frac d{dt}L(w(t))\ge-\eta\|\nabla L\|^2$ (no faster than gradient flow).
- **Cross-entropy.** Sharpness typically drops late as accuracy nears 1, because the $p(1-p)$ factor in the Gauss-Newton term shrinks (EOS21 §3.1, App. C); MSE sits a "minuscule amount" above $2/\eta$, CE a small but visible gap.
- **Caveats (CF25 §3.2.4).** Heuristic derivation; less accurate at large $\eta$; higher-order terms can mispredict $\Sigma$ and errors accumulate (more with CE than MSE); large spikes break it; full-batch (deterministic) only. SGD: sharpness does not settle at a fixed value; larger steps and smaller batches give lower sharpness (EOS21 §6, App. G).

## Recognition

- Full-batch GD at a "too large" step that still trains, with oscillating but long-run decreasing loss: edge of stability. Measure $S$ against $2/\eta$ (or $\lambda_1(P^{-1}H)$ against $38/\eta$ for Adam).
- "What does GD actually minimize at large LR": loss plus an implicit sharpness penalty; the projected flow.
- A sudden change in LR followed by a change in curvature: the stability constraint re-equilibrating.
- An optimizer with momentum or a preconditioner: compute its quadratic threshold (root at $-1$ of the preconditioned per-mode recurrence) and expect the relevant sharpness to sit there.

## Applications

- **EOS21 core experiments**: progressive sharpening, hovering at $2/\eta$, LR-cut experiment, CE late drop (arXiv:2103.00065 §3.1-3.2, Fig. 6, App. C).
- **Self-stabilization four stages and the Lotka-Volterra invariant** (arXiv:2209.15594 §4.1-4.2, Lemma 3); **GD tracks constrained PGD**, Theorem 1 (arXiv:2209.15594 §3, §5.3).
- **Central flow, $\sigma^2$ from $dS/dt=0$, projection form, time-averaged loss, Props. 1-2** (arXiv:2410.24206 §3.2-3.3).
- **Adam: preconditioned sharpness at $38/\eta$** (arXiv:2207.14484 §2, §4, App. A). Aryan's final project (Adam edge of stability in PINNs) is built on this threshold; no write-up is committed to sources/, so it is not cited further.
- **PINNs (bridge, via U17, taught directly):** for a PINN that is (nearly) linear in its parameters the loss Hessian is the Gram matrix $A$ of the operator applied to the features, so the sharpness is set by the largest operator symbol (for $-\Delta$ on modes up to $K$, $\propto K^4$); EoS then bounds which LR / preconditioner combinations can train stiff PDE residuals ([[pinn-operator-preconditioning]], [[pinn-residual-training]]).
- **Stability unified (bridge, taught directly):** GD sits on the boundary of forward Euler's stability interval, $\eta\lambda_{\max}=2$; EoS is the nonlinear (cubic) mechanism that keeps it there instead of blowing up ([[ode-stability-regions-stiffness]]).
- **Why the descent lemma is only sufficient**: $2/L$ guarantees monotone decrease; at EoS the loss is non-monotone yet still decreases on average ([[descent-lemma-rate-hierarchy]]).
- Quiz/pset coverage: not available.

Note (errata): notation clashes: SS23's $\beta=\|\nabla S\|^2$ vs momentum $\beta$; CF25 writes gradient flow with an explicit $\eta$ ($\dot w=-\eta\nabla L$). AEOS22's Adam threshold is for the EMA form of momentum; in heavy-ball form it would read $(2+2\beta_1)/\eta$.

## Facets

- statement
- derivation
- recognition
- applications
- sharpness
- progressive-sharpening
- two-over-eta-active-constraint
- lr-cut-reequilibrates
- cubic-taylor-grad-S
- alpha-beta-delta
- four-stages
- lotka-volterra-conserved
- stable-set-pgd
- time-average-decomposition
- sigma2-from-dS-dt-zero
- projected-flow
- multiplier-kkt-reading
- implicit-sharpness-penalty
- time-averaged-loss
- monotone-central-flow-loss
- momentum-and-nesterov-thresholds
- adam-preconditioned-sharpness-38-over-eta
- frozen-adam-reparameterization
- raw-sharpness-keeps-rising-under-adam
- rmsprop-effective-sharpness
- multi-eigenvalue-sdcp
- cross-entropy-late-drop
- central-flow-caveats

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
