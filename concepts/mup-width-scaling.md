---
id: mup-width-scaling
title: Width scaling by update-size bookkeeping (SP, NTK, muP)
areas: [18.S995]
prereqs: [ntk-linearization, gd-quadratic-stability]
confusable: [ntk-linearization, mean-field-particle-limit]
shares_idea: [preconditioning, gd-quadratic-stability, subgradient-method, mean-field-particle-limit]
sources: [sources/18.S995/lecture-02-standard-param.pdf#p1, sources/18.S995/lecture-02-standard-param.pdf#p2, sources/18.S995/lecture-02-standard-param.pdf#p3, sources/18.S995/lecture-02-standard-param.pdf#p4, sources/18.S995/lecture-03-ntk.pdf#p1, sources/18.S995/lecture-03-ntk.pdf#p2, sources/18.S995/lecture-03-ntk.pdf#p3, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p1, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p2, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p3, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p4, sources/18.S995/optimization.pdf#p2, sources/18.S995/optimization.pdf#p3]
---

## Statement

The move: choose per-layer initialization scales and learning rates by **bookkeeping how much one step moves things**, measured in RMS norm $\|h\|_{RMS}=\|h\|_2/\sqrt{\dim h}$ ("size of a typical coordinate"). Two identities do all the work:
$$\delta f_\theta(x)\approx-\eta_0\,\ell'(f_\theta(x),y)\sum_ic_i\|\nabla_{\theta_i}f_\theta(x)\|^2\quad\text{(contribution of each parameter group)},$$
$$\delta f\approx\langle g_\ell,\delta h_\ell\rangle,\quad \delta h_\ell=-\eta_\ell\ell'\|\sigma(h_{\ell-1})\|^2g_\ell\ \Rightarrow\ |\delta f|\approx\|g_\ell\|\|\delta h_\ell\|=m\,\|g_\ell\|_{RMS}\|\delta h_\ell\|_{RMS}$$
($g_\ell=\nabla_{h_\ell}f$, width $m$; $\delta h_\ell$ is parallel to $g_\ell$, so the inner product is as large as possible). Demand that the output and every coordinate of every $h_\ell$ move $\Theta(1)$ per step, and solve for the width exponents. Under NTK $\|g_\ell\|_{RMS}=\Theta(m^{-1/2})$, which forces $\|\delta h_\ell\|_{RMS}=O(m^{-1/2})$: **features are frozen because the output is too sensitive to them.** The fix (μP, Yang-Hu): shrink the readout so $g_\ell$ has $\Theta(1/m)$ coordinates, then raise the hidden LRs.
$$\boxed{\text{μP (SGD, LR multipliers): init }(d^{-1/2},\,m^{-1/2},\,m^{-1})\text{, LRs }(\eta_0\tfrac md,\ \eta_0,\ \tfrac{\eta_0}m)\ \text{for (input, hidden, output)}:\ \text{LR}\propto\frac{\text{fan-out}}{\text{fan-in}}}$$

Read it as: SP, NTK and μP are three answers to one accounting problem. SP gets the readout LR right and freezes the first layer; NTK gives every layer an $O(1)$ effect on $f$ but only through $O(m^{-1/2})$ coordinated feature moves; μP makes every layer's features move $\Theta(1)$, which is what feature learning at infinite width requires.

## Why it works

1. **Init keeps RMS (L02 p2-3).** For fixed $h$ and $W_{ij}\sim\mathcal N(0,s^2)$: $(Wh)_i\sim\mathcal N(0,s^2d_{in}\|h\|_{RMS}^2)$, so $s=d_{in}^{-1/2}$ (fan-in / LeCun) preserves RMS. ReLU halves the squared RMS of a standard Gaussian ($\|\mathrm{ReLU}(h)\|_{RMS}^2\approx\frac12$), so $L$ layers give $2^{-L}$: fix with $\sqrt2\sigma$ or variance $2/d_{in}$ (Kaiming). PyTorch's $\mathrm{Unif}(-d_{in}^{-1/2},d_{in}^{-1/2})$ has variance $\frac1{3d_{in}}$, shrinking RMS by $1/\sqrt3$ per layer.
2. **SP's LR (L02 p3-4).** $\delta f\approx-\eta\ell'\|\nabla_\theta f\|^2$ suggests $\eta\asymp1/\|\nabla_\theta f\|^2$. For $f=a^\top\sigma(Wx)$: $\|\nabla_af\|^2=\sum_j\sigma(w_j\cdot x)^2=\Theta(m)$, $\|\nabla_Wf\|_F^2=\|x\|^2\sum_ja_j^2\sigma'(w_j\cdot x)^2=\Theta(d)$. So $\eta\lesssim1/m$, and then the first layer's share is $\Theta(d/m)\to0$.
3. **Signal propagation (L03 p1-2, Table 1).** Forward $h_\ell$: coordinates $\Theta(1)$; backward $g_\ell$: coordinates $\Theta(m_\ell^{-1/2})$, norm $\Theta(1)$. The "gradient independence" calculation gets this right for the wrong reason; the right reason: perturb $h_\ell$ by $\varepsilon e_j$ (RMS $\varepsilon/\sqrt{m_\ell}$), each layer keeps RMS, so the output moves $O(\varepsilon/\sqrt{m_\ell})$ and $(g_\ell)_j=O(m_\ell^{-1/2})$. Hence $\|\nabla_{W_\ell}f\|_F^2=\|g_\ell\|^2\|\sigma(h_{\ell-1})\|^2=\Theta(m_{\ell-1})$ and each layer wants LR $\Theta(1/m_{\ell-1})$: the NTK parameterization.
4. **Shrink the readout (L04 p1).** Fan-in init pins $W_1,\dots,W_{L-1}$; the backward pass $g_{L-1}=\sigma'(h_{L-1})\odot W_L^\top$, $g_{\ell-1}=\sigma'(h_{\ell-1})\odot W_\ell^\top g_\ell$ is linear in $W_L$ and the forward pass doesn't see $W_L$. So $(W_L)_{1j}\sim\mathcal N(0,1/m^2)$ shrinks every $g_\ell$ by $\sqrt m$ to $\Theta(1/m)$ coordinates without touching any $h_\ell$. Side effect: $f_\theta(x)\sim\mathcal N(0,\Theta(1/m))\to0$ at init.
5. **Re-solve the LRs (L04 p2).** Hidden: $\delta h_\ell=-\eta_{W_\ell}\ell'\underbrace{\|\sigma(h_{\ell-1})\|^2}_{\Theta(m)}\underbrace{g_\ell}_{\Theta(1/m)}$ has $\Theta(1)$ coordinates iff $\eta_{W_\ell}=\eta_0$. Input: $\|x\|^2=\Theta(d)$, so $\eta_{W_1}=\eta_0m/d$. Output: $\|\nabla_{W_L}f\|^2=\Theta(m)$, so $\eta_{W_L}=\eta_0/m$, and $\delta W_L$ has entries $\Theta(1/m)$, the same as $W_L$. Every layer then contributes $\eta_i\|\nabla_{\theta_i}f\|^2=\Theta(1)$ and moves its activations $\Theta(1)$: "maximal update".

**Worked example (taught directly, from the notes' scalings).** Two-layer net, $d=100$, $m=10^4$, one SGD step with $\ell'=\Theta(1)$. Hidden-coordinate move $\|\delta h\|_{RMS}\approx\eta_W\|x\|^2\|g\|_{RMS}$ with $\|x\|^2=d$: NTK has $\eta_W=\eta_0/d$, $\|g\|_{RMS}=m^{-1/2}$, so $\|\delta h\|_{RMS}\approx\eta_0m^{-1/2}=0.01\eta_0$; μP has $\eta_W=\eta_0m/d=100\eta_0$ and $\|g\|_{RMS}=1/m$, so $\|\delta h\|_{RMS}\approx\eta_0$. Output contributions in μP: $\eta_W\|\nabla_Wf\|_F^2=\frac{\eta_0m}d\cdot\|g\|^2\|x\|^2=\frac{\eta_0m}d\cdot\frac1m\cdot d=\eta_0$ and $\eta_a\|\nabla_af\|^2=\frac{\eta_0}m\cdot\Theta(m)=\Theta(\eta_0)$: both $\Theta(1)$, as designed. Width $10\times$ larger: NTK's feature move shrinks by $\sqrt{10}$, μP's stays put.

## Variants and scaling up

- **SP / NTK / μP summary (L04 p3).** Output init $m^{-1/2}$, $m^{-1/2}$, $O(m^{-1})$; LRs ($\eta_0/m$ for all), ($\eta_0/d,\eta_0/m,\eta_0/m$), ($\eta_0m/d,\eta_0,\eta_0/m$); layers that train: all but the first / all / all; features move: no / no / yes; two-layer limit: random features / NTK / mean field ([[ntk-linearization]], [[mean-field-particle-limit]]).
- **General recipe (any architecture, any optimizer).** (1) Shrink the readout so $g_\ell$ has $1/m$ coordinates; (2) per layer, choose the LR so one step moves every coordinate of $h_\ell$ (and $f$) by $\Theta(1)$. Only step (2) depends on the optimizer: SGD gives $\eta_\ell\propto1/\|\nabla_{W_\ell}f\|^2$; sign-GD, Adam, Muon are HW1 Problem 2 (not committed).
- **Bottlenecks (L04 p2-3).** Effective width $\tilde m_j=m_j/\|h_j^{(0)}\|_{RMS}^2$, bottleneck $k_\ell=\min(m_\ell,\min_{j>\ell}\tilde m_j)$; μP satisfies $\eta_\ell\asymp\eta_0k_\ell/m_{\ell-1}$, $\|\delta h_\ell\|_{RMS}\asymp\sqrt{k_\ell/m_\ell}$, so a wide layer before a bottleneck is frozen. NTK re-derived: a scalar output of RMS $\Theta(1)$ has effective width 1; μP's output has RMS $\Theta(m^{-1/2})$, effective width $m$. HW1 Problem 3 (linear nets, not committed).
- **Particles view (L04 p4).** Put $\alpha$ in front of the neuron average, $f=\frac\alpha m\sum_j\phi(x;\theta_j)$: per-neuron maximal stable LR $\eta_0m/\alpha^2$, each particle moves $\Theta(1/\alpha)$; $\alpha=1$ mean field, $\alpha=\sqrt m$ NTK, any $\alpha\to\infty$ lazy (Chizat et al.).
- **Units (optimization notes §1).** $[\eta]=[w]^2/[\mathcal L]$ for GD (inverse curvature; Polyak step $(\mathcal L-\mathcal L^\star)/\|g\|^2$); Adam's direction $m/\sqrt\nu$ is unitless so $[\eta]=[w]=[g]/[H]$ (a distance; sign-GD Polyak step $(\mathcal L-\mathcal L^\star)/\|g\|_1$); Adam's $\varepsilon$ has units $[g]$ (outside the root) or $[g]^2$ (inside), so no universal default, and under μP it should change layer to layer and with width; decoupled weight decay $w\leftarrow(1-\eta\gamma)w-\eta u$ needs $[\gamma]=1/[\eta]$: $[H]$ for SGD, $1/[w]$ for Adam.
- **Per-layer LRs as a preconditioner (taught directly).** Width-dependent per-layer LRs are a block-diagonal preconditioner chosen for width invariance ([[preconditioning]]).

## Recognition

- "How should init / LR / weight decay / $\varepsilon$ scale when I make the model wider (or change $d$, heads, MLP ratio)?": do the RMS bookkeeping of $\delta h_\ell$ and $\delta f$.
- Optimal LR drifting with width, or wider models doing worse in SP: the parameterization, not the model, is the problem.
- "Is this a kernel regime or a feature-learning regime?": compare $\|\delta h\|_{RMS}$ with $m^{-1/2}$; check for a bottleneck downstream.
- Any formula mixing $\eta$, gradients and losses: check units.

## Applications

- **Init rules: fan-in, Kaiming, PyTorch's $1/\sqrt3$ per layer, Flax LeCun** (sources/18.S995/lecture-02-standard-param.pdf#p2, sources/18.S995/lecture-02-standard-param.pdf#p3).
- **SP gradient norms and the $1/m$ stable LR (MNIST heatmap)** (sources/18.S995/lecture-02-standard-param.pdf#p3, sources/18.S995/lecture-02-standard-param.pdf#p4).
- **Table 1 and the per-coordinate gradient argument; NTK Def. 1** (sources/18.S995/lecture-03-ntk.pdf#p1, sources/18.S995/lecture-03-ntk.pdf#p2, sources/18.S995/lecture-03-ntk.pdf#p3).
- **μP derivation, Def. 1, general heuristic, bottleneck warning, SP/NTK/μP table** (sources/18.S995/lectures-04-06-mup-mean-field.pdf#p1, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p2, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p3).
- **Practical notes**: μP predicts how $\eta$ scales with width, not $\eta_0$ (optimal 0.7 at width 1,000 becomes 0.07 at 10,000 for an output-layer $1/m$ rule); $W_L=0$ init is fine (first step gives it $\Theta(1/m)$ entries); track every dimension (a transformer MLP $d\to4d\to d$: $d$ grows too, so $\eta_0m/d$ with $d$ fixed is wrong); cross-entropy's $\nabla_f\ell=p-e_y$ has norm $\Theta(1)$ for any number of classes, while square-loss normalization matters (sources/18.S995/lectures-04-06-mup-mean-field.pdf#p3).
- **Wider is better under μP throughout training (Yang et al. 2022, widths 256 to 32,768) but not in SP** (sources/18.S995/lecture-02-standard-param.pdf#p1, sources/18.S995/lecture-02-standard-param.pdf#p2).
- **Units and Polyak steps** (sources/18.S995/optimization.pdf#p2, sources/18.S995/optimization.pdf#p3); the Polyak step is also 6.7220's subgradient step size with known $f^\star$ ([[subgradient-method]]).
- Quiz/pset coverage: HW1 P2-P3 (not committed).

## Facets

- statement
- derivation
- recognition
- applications
- output-change-sum-of-squared-grads
- delta-f-equals-g-dot-delta-h
- rms-bookkeeping
- fan-in-init
- kaiming-relu
- pytorch-uniform-init
- sp-first-layer-share-d-over-m
- signal-propagation-table
- gradient-independence-right-answer-wrong-reason
- readout-shrink
- lr-fan-out-over-fan-in
- sp-ntk-mup-table
- effective-width-bottleneck
- optimizer-specific-step
- alpha-scaling
- hyperparameter-transfer
- units-dimensional-analysis
- adam-epsilon-and-weight-decay-units

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
