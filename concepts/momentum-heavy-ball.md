---
id: momentum-heavy-ball
title: Heavy-ball momentum on quadratics: the 2x2 companion matrix and sqrt(kappa)
areas: [18.S995]
prereqs: [gd-quadratic-stability]
confusable: [nesterov-acceleration, conjugate-gradient, chebyshev-acceleration]
shares_idea: [nesterov-acceleration, chebyshev-acceleration, conjugate-gradient, krylov-polynomial-argument, sgd-noisy-quadratic, sgd-analysis, staggered-leapfrog-scheme, wave-equation-energy, eigenvalue-perturbation-nonnormality, edge-of-stability-central-flows]
sources: [sources/18.S995/optimization.pdf#p8, sources/18.S995/optimization.pdf#p9, sources/18.S995/optimization.pdf#p10, sources/18.S995/optimization.pdf#p11, sources/18.S995/optimization.pdf#p12, https://distill.pub/2017/momentum/, arXiv:2103.00065#appB, arXiv:1907.04164#sec3.2, arXiv:2609.02728, sources/6.7220/rec08-nesterov.ipynb#cell21, sources/6.7220/rec08-nesterov.ipynb#cell22, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p4]
---

## Statement

The move: analyze momentum on a quadratic **one eigenmode at a time as a $2\times2$ linear recurrence**, and read its behaviour off the **trace and determinant** instead of the quadratic formula. The determinant is always $\beta$, so whenever the two roots are complex their modulus is $\sqrt\beta$, the same for every curvature in that band. Tune $\beta$ so the band covers the spectrum you care about and every mode contracts at $\sqrt\beta\approx1-\sqrt{\eta\lambda_0}$: the square root of what GD gets.

Heavy-ball (Polyak) momentum, $m^{(-1)}=0$, $\beta\in[0,1)$:
$$m^{(t)}=\beta m^{(t-1)}+\nabla\mathcal L(w^{(t)}),\quad w^{(t+1)}=w^{(t)}-\eta m^{(t)}\iff w^{(t+1)}=w^{(t)}-\eta\nabla\mathcal L(w^{(t)})+\beta\big(w^{(t)}-w^{(t-1)}\big)\ (2).$$
On $\mathcal L=\frac12w^\top Hw$ this decouples over eigenvalues $\lambda$ of $H$ into powers of
$$A_\lambda=\begin{pmatrix}1+\beta-\eta\lambda&-\beta\\1&0\end{pmatrix},\qquad \mathrm{tr}A_\lambda=1+\beta-\eta\lambda,\ \det A_\lambda=\beta,\qquad r^2-(1+\beta-\eta\lambda)r+\beta=0.$$
Three regimes by the discriminant: real roots for $0<\eta\lambda<(1-\sqrt\beta)^2$; complex conjugate roots for $(1-\sqrt\beta)^2<\eta\lambda<(1+\sqrt\beta)^2$; real again for $(1+\sqrt\beta)^2<\eta\lambda<2(1+\beta)$, divergent above. In the critical band
$$\boxed{|r_\pm|^2=\det A_\lambda=\beta\ \Rightarrow\ |r_\pm|=\sqrt\beta\ \text{ for every }\lambda\text{ in the band}},\qquad\text{stability: }\eta<\frac{2(1+\beta)}{\lambda_1}.$$
Critical damping: for a target $\lambda_0$, set the band's left edge at $\eta\lambda_0$: $(1-\sqrt\beta)^2=\eta\lambda_0\iff\beta=(1-\sqrt{\eta\lambda_0})^2$; then every mode with $\lambda\ge\lambda_0$ (up to $\eta\lambda\le1$) contracts as $(\sqrt\beta)^t=(1-\sqrt{\eta\lambda_0})^t\le e^{-\sqrt{\eta\lambda_0}\,t}$.

Read it as: with $\eta\approx1/\lambda_1$, after $T$ steps momentum collapses eigenvalues down to $\lambda_1/T^2$ where GD reaches only $\lambda_1/T$. That single fact gives $\sqrt\kappa$ for strongly convex, $1/T^2$ for convex, and a doubled power-law exponent.

## Why it works

1. **Decoupling.** On the quadratic, (2) is $\begin{pmatrix}w^{(t+1)}\\w^{(t)}\end{pmatrix}=\begin{pmatrix}(1+\beta)I-\eta H&-\beta I\\I&0\end{pmatrix}\begin{pmatrix}w^{(t)}\\w^{(t-1)}\end{pmatrix}$; in $H$'s eigenbasis each coordinate pair evolves by $A_\lambda$.
2. **Thresholds from tr/det.** Equal roots: product $\beta$ forces $r=\pm\sqrt\beta$, and matching the trace $1+\beta-\eta\lambda=\pm2\sqrt\beta$ gives $\eta\lambda=(1\mp\sqrt\beta)^2$. Stability boundary: $r=-1$ in the characteristic polynomial gives $1+(1+\beta-\eta\lambda)+\beta=0\iff\eta\lambda=2(1+\beta)$ ($r=1$ only at $\eta\lambda=0$).
3. **Band contraction.** Complex conjugates have equal modulus and their product is $\det=\beta$.
4. **Why not $\beta\to1$.** As $\beta\to1$ the band grows toward $0$ but its rate $\sqrt\beta\approx1-\frac{1-\beta}2\to1$: big modes then just oscillate. Optimal $\beta$ for a target puts it at the band's left edge.
5. **Strongly convex (§2.2.2).** $\eta=1/L$, $\kappa=L/\mu\ge4$, target $\lambda_0=\mu/4$: $\sqrt{\eta\lambda_0}=\frac1{2\sqrt\kappa}$, $\beta=(1-\frac1{2\sqrt\kappa})^2$; every mode has $4\eta\lambda_0\le\eta\lambda_i\le1$, inside the band, so each decays like $(\sqrt\beta)^t\le e^{-t/(2\sqrt\kappa)}$ and $\mathcal L(w^{(t)})\lesssim e^{-t/\sqrt\kappa}\mathcal L(w^{(0)})$: $O(\sqrt\kappa\log(1/\varepsilon))$ steps.
6. **Convex worst case.** Split at $\lambda_0$ with $\beta=(1-\sqrt{\eta\lambda_0})^2$: $\mathcal L(w^{(T)})\lesssim\sum_{\lambda_i<\lambda_0}\lambda_i(w_i^{(0)})^2+\sum_{\lambda_i\ge\lambda_0}\lambda_i(w_i^{(0)})^2(\sqrt\beta)^{2T}\le R^2\max\{\lambda_0,L\beta^T\}$; $\beta^T\le e^{-2\sqrt{\lambda_0/L}T}$, and $\lambda_0=L\log^2T/T^2$ balances, giving $\tilde O(LR^2/T^2)$. Logs go away with a $\beta_t$ schedule or iterate averaging.
7. **Caveat: transient growth.** $A_\lambda$ is not symmetric (not normal), so spectral radius $\sqrt\beta<1$ does not mean $\|A_\lambda^t\|\le(\sqrt\beta)^t$; $\|A_\lambda^t\|$ can grow first, especially near the repeated-root boundary. Hence $\lesssim$ instead of exact constants ([[eigenvalue-perturbation-nonnormality]]).

**Worked example (taught directly).** Spectrum in $[\mu,L]=[1,100]$, $\kappa=100$. Notes' tuning: $\eta=0.01$, $\lambda_0=0.25$, $\sqrt{\eta\lambda_0}=0.05$, $\beta=0.95^2=0.9025$, band $\eta\lambda\in(0.0025,\,3.80)$ contains all of $[0.01,1]$, so every mode contracts by $0.95$ per step: loss down $10^{-6}$ in $\approx\ln10^{6}/(2\cdot0.0513)\approx135$ steps. GD at its best step $2/(L+\mu)$ contracts by $1-2/101\approx0.980$: $\approx\ln10^6/(2\cdot0.0200)\approx345$ steps. Goh's optimal pair does better still: rate $(\sqrt\kappa-1)/(\sqrt\kappa+1)=9/11\approx0.818$.

## Variants and scaling up

- **EMA parameterization** (Adam, Shampoo, Muon): $m^{(t)}=\beta m^{(t-1)}+(1-\beta)\nabla\mathcal L$; equivalent to heavy ball under $(\eta,m)\mapsto(\eta/(1-\beta),(1-\beta)m)$. In a flat direction with constant $g$: heavy ball $m\to g/(1-\beta)$, $\Delta w\to-\eta g/(1-\beta)$; EMA $m\to g$, $\Delta w\to-\eta g$. Thresholds: heavy ball $\eta<\frac{2(1+\beta)}{\lambda_1}$, EMA $\eta<\frac{2(1+\beta)}{(1-\beta)\lambda_1}$ (EMA raises the stable step by $\frac{1+\beta}{1-\beta}$; heavy ball only by $1+\beta<2$, the rest of its speedup is the $1/(1-\beta)$ effective LR). Damian recommends reasoning in EMA form.
- **Optimal constant pair (from Goh 2017, Distill)**: with $\lambda_{\min}\le\dots\le\lambda_{\max}$, $\alpha^\star=\big(\frac2{\sqrt{\lambda_{\min}}+\sqrt{\lambda_{\max}}}\big)^2$, $\beta^\star=\big(\frac{\sqrt{\lambda_{\max}}-\sqrt{\lambda_{\min}}}{\sqrt{\lambda_{\max}}+\sqrt{\lambda_{\min}}}\big)^2$, rate $\frac{\sqrt\kappa-1}{\sqrt\kappa+1}$ vs GD's $\frac{\kappa-1}{\kappa+1}$. Not in the S995 notes (they use $\lambda_0=\mu/4$). Same as 6.7220's quadratic tuning $\eta_{HB}=\frac4{(\sqrt L+\sqrt\mu)^2}$.
- **Source/capacity (Theorem 4).** Momentum collapses modes down to $\asymp1/T^2$, so $i^\star=\tilde\Theta(T^{2/\alpha_c})$ and $\mathcal L(w^{(T)})\asymp T^{-2(\alpha_s-1)/\alpha_c}$ for $T\le d^{\alpha_c/2}$ (exponential after: $\kappa$ reached at $\sqrt\kappa=d^{\alpha_c/2}$). A fixed $\beta$ reverts to GD with step $\eta/(1-\beta)$ once active modes fall below the band (same slope, shifted); a horizon-tuned $\beta(T)\approx1-c/T$ hurts early. The schedule $\beta_t=1-c/t$, $c$ large, tracks the envelope (generalizing Nesterov's $c=3$).
- **Nesterov.** Gradient at the look-ahead point: $v_{t+1}=\beta v_t-\eta\nabla f(x_t+\beta v_t)$, $x_{t+1}=x_t+v_{t+1}$; threshold $\frac1\eta\frac{2+2\beta}{1+2\beta}$ vs heavy ball $\frac{2+2\beta}\eta$ (from paper: Cohen et al. 2021, arXiv:2103.00065 App. B). Most Muon implementations use a Nesterov variant (footnote, §2.2). See [[nesterov-acceleration]].
- **Chebyshev and CG (taught directly).** The Chebyshev semi-iteration is a three-term recurrence of the same form with step-dependent coefficients that converge to the optimal stationary heavy-ball pair; CG is the three-term recurrence whose coefficients adapt to $b$ and the spectrum. All three get $\sqrt\kappa$; the min-max-polynomial explanation lives in [[krylov-polynomial-argument]] and [[chebyshev-acceleration]].
- **Leapfrog (bridge, taught directly).** At $\beta=1$, (2) per mode is $x_{t+1}-2x_t+x_{t-1}=-\eta\lambda x_t$, the leapfrog scheme for $\ddot x=-\lambda x$, neutrally stable iff $\eta\lambda\le4=2(1+\beta)$ ([[staggered-leapfrog-scheme]]); continuous heavy ball $\ddot w+\gamma\dot w+\nabla\mathcal L=0$ is a damped wave/oscillator whose energy decays ([[wave-equation-energy]]).
- **Noise.** In the noisy quadratic, overdamped momentum ($\beta<(1-\sqrt{\alpha h})^2$) behaves like SGD with LR $\alpha/(1-\beta)$ and a steady-state risk amplified by $\approx1/(1-\beta)$, so it helps only at large batch (from paper: Zhang et al. 2019, arXiv:1907.04164 §3.2 Thm 1); Polyak momentum enlarges the critical batch size (from paper: Wang et al. 2026, arXiv:2609.02728, abstract and §6). See [[sgd-noisy-quadratic]].

## Recognition

- A two-step (second-order) linear recurrence in the iterates, or a "velocity" variable: write the per-mode $2\times2$ matrix, use tr and det.
- "Why does momentum help / what $\beta$ should I use for condition number $\kappa$": critical damping at the smallest eigenvalue you need, rate $\sqrt\beta\approx1-1/\sqrt\kappa$.
- Loss curves with persistent oscillation in the top directions under momentum: modes inside the complex band ring inside a $(\sqrt\beta)^t$ envelope.
- Comparing optimizers' maximal stable LRs: root at $-1$.

## Applications

- **Two forms and their thresholds** (heavy ball vs EMA; flat-direction steady state) (sources/18.S995/optimization.pdf#p8, sources/18.S995/optimization.pdf#p9).
- **Companion matrix, three regimes, $|r_\pm|=\sqrt\beta$** (sources/18.S995/optimization.pdf#p9, sources/18.S995/optimization.pdf#p10).
- **Contraction-factor figure and critical damping $\beta=(1-\sqrt{\eta\lambda_0})^2$** (sources/18.S995/optimization.pdf#p10, sources/18.S995/optimization.pdf#p11; https://distill.pub/2017/momentum/).
- **Rates: strongly convex $e^{-t/\sqrt\kappa}$, convex $\tilde O(LR^2/T^2)$, transient-growth caveat** (sources/18.S995/optimization.pdf#p11).
- **Source/capacity, Theorem 4, $\beta_t=1-c/t$** (sources/18.S995/optimization.pdf#p11, sources/18.S995/optimization.pdf#p12).
- **Theory vs practice puzzle**: theory wants $\beta=1-O(1/T)\ (\ge0.999)$, closer to how Adam's $\beta_2$ scales with batch size; practice uses $0.9$-$0.95$ for SGD, Adam and Muon regardless of $T$ or batch; open problem (sources/18.S995/optimization.pdf#p12).
- **6.7220 notebook**: heavy ball with $\eta_{HB}=\frac4{(\sqrt L+\sqrt\mu)^2}$, $\beta_{HB}=(\frac{\sqrt L-\sqrt\mu}{\sqrt L+\sqrt\mu})^2$ beats AGM on $Q=\mathrm{diag}(100,10,1)$, noting $\beta_{HB}<1-\sqrt{\mu/L}$ [rec notebook] (sources/6.7220/rec08-nesterov.ipynb#cell21, sources/6.7220/rec08-nesterov.ipynb#cell22); heavy ball has no global acceleration guarantee off quadratics (notes' "weaker worst-case guarantees beyond quadratics", optimization.pdf#p8).
- **Iterate averaging** removes the logs by averaging out the fast oscillations of the top modes (sources/18.S995/optimization.pdf#p11), the same device as $\bar x_T$ in SGD (sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p4; [[sgd-analysis]]).
- **EoS thresholds**: sharpness under heavy ball / Nesterov / Adam equilibrates at the momentum thresholds ([[edge-of-stability-central-flows]]).
- Quiz/pset coverage: not available.

## Facets

- statement
- derivation
- recognition
- applications
- two-forms-heavy-ball-ema
- companion-matrix
- det-equals-beta
- three-regimes
- root-at-minus-one-threshold
- critical-damping
- sqrt-kappa-rate
- mode-splitting-convex-rate
- transient-growth-non-normal
- beta-t-schedule
- effective-lr-one-over-one-minus-beta
- goh-optimal-pair
- nesterov-threshold
- leapfrog-at-beta-one
- momentum-noise-amplification
- theory-practice-puzzle

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
