---
id: synchronous-coupling-ula
title: Synchronous coupling: ULA contraction in W2
areas: [6.7810]
prereqs: [langevin-discretization, wasserstein-distance, coupling-method]
confusable: [spectral-contraction, coupling-method]
shares_idea: [coupling-method, spectral-contraction, wasserstein-distance]
sources: [sources/6.7810/lec21-langevin.pdf#p6, sources/6.7810/lec21-langevin.pdf#p7, sources/6.7810/lec21-langevin.pdf#p8, sources/6.7810/lec21-langevin.pdf#p9]
---

## Statement

The move: to show a continuous-state chain driven by additive noise converges, **run two copies with the same noise**, one from the start law and one from stationarity (optimally coupled at time 0). The noise cancels in the difference, which then evolves by a deterministic map; show that map is a contraction pathwise, and read off geometric convergence in $W_2$.

Assumptions on $f$ (LD.1.5a-d): $\beta$-smooth and $\alpha$-strongly convex,
$$\frac\alpha2\|x-y\|^2\le f(y)-f(x)-\langle\nabla f(x),y-x\rangle\le\frac\beta2\|x-y\|^2,$$
equivalently $\alpha I\preceq\nabla^2f\preceq\beta I$; consequences $\alpha\|x-y\|^2\le\langle\nabla f(x)-\nabla f(y),x-y\rangle$ and $\|\nabla f(x)-\nabla f(y)\|\le\beta\|x-y\|$.

**Proposition LD.1.** For ULA with step $\delta>0$, $X^0\sim\mu^0_x$, $\mu^k_x=\mathrm{law}(X^k)$:
$$\boxed{W_2^2(\mu^k_x,p^\star_\delta)\le\big(\underbrace{1-2\alpha\delta+\beta^2\delta^2}_{\gamma(\delta)}\big)^kW_2^2(\mu^0_x,p^\star_\delta)}\qquad(\text{LD.1.6})$$
$\gamma(\delta)<1$ iff $\delta\in(0,2\alpha/\beta^2)$; minimised at $\delta^*=\alpha/\beta^2$ with $\gamma(\delta^*)=1-\alpha^2/\beta^2$.

Read it as: the continuous analogue of coupling copies until they meet; here they never meet, but their distance shrinks by $\sqrt{\gamma}$ every step, like gradient descent on a strongly convex function.

## Why it works

1. Draw $(X^0,Y^0)$ from the optimal coupling of $(\mu^0_x,p^\star_\delta)$: $\mathbb{E}\|X^0-Y^0\|^2=W_2^2(\mu^0_x,p^\star_\delta)$.
2. Same noise: $X^{k+1}=X^k-\delta\nabla f(X^k)+\sqrt{2\delta}W^k$, $Y^{k+1}=Y^k-\delta\nabla f(Y^k)+\sqrt{2\delta}W^k$. Stationarity: $Y^k\sim p^\star_\delta$ for all $k$, so $(X^k,Y^k)$ couples $(\mu^k_x,p^\star_\delta)$.
3. $\Delta^k=X^k-Y^k$: $\Delta^{k+1}=\Delta^k-\delta(\nabla f(X^k)-\nabla f(Y^k))$, so
$$\|\Delta^{k+1}\|^2=\|\Delta^k\|^2+\delta^2\underbrace{\|\nabla f(X^k)-\nabla f(Y^k)\|^2}_{\le\beta^2\|\Delta^k\|^2}-2\delta\underbrace{\langle\nabla f(X^k)-\nabla f(Y^k),\Delta^k\rangle}_{\ge\alpha\|\Delta^k\|^2}\le\gamma(\delta)\|\Delta^k\|^2.$$
4. Pathwise, so unroll and take expectations: $\mathbb{E}\|\Delta^k\|^2\le\gamma^k W_2^2(\mu^0_x,p^\star_\delta)$; and $W_2^2(\mu^k_x,p^\star_\delta)\le\mathbb{E}\|\Delta^k\|^2$ since it is a coupling.

**Gaussian check.** $f=x^2/(2\sigma^2)$: $\alpha=\beta=1/\sigma^2$, $\gamma(\delta)=(1-\delta/\sigma^2)^2$, exactly the per-step factor in the ULA variance recursion; $\delta^*=\sigma^2$ gives $\gamma=0$ ($X^1=\sqrt{2\delta}W^0$ forgets $X^0$).

**Optimal step.** $\gamma'(\delta)=-2\alpha+2\beta^2\delta=0$ at $\delta^*=\alpha/\beta^2$; $\gamma(\delta^*)=1-2\alpha^2/\beta^2+\alpha^2/\beta^2=1-\alpha^2/\beta^2\ge0$.

## Variants and scaling up

- Accuracy: $W_2^2\le\epsilon^2$ after $k\gtrsim\log(W_2^2(\mu^0,p^\star_\delta)/\epsilon^2)/\log(1/\gamma)$; at $\delta^*$, $\log(1/\gamma)\approx\alpha^2/\beta^2=\kappa^{-2}$, so about $\kappa^2$ steps per $e$-fold.
- Trade-off made quantitative: $\gamma(\delta)\to1^-$ as $\delta\to0^+$ (slow), while the bias of $p^\star_\delta$ grows with $\delta$; motivates MALA ([[langevin-discretization]]).
- Combine with Lemma LD.1: $W_2\le\epsilon/L$ controls all $L$-Lipschitz expectations to $\epsilon$ ([[wasserstein-distance]]).
- Discrete analogue: TV coupling with shared randomness ([[coupling-method]]); finite-state analogue of the rate: [[spectral-contraction]].
- Template applies to any chain $X^{k+1}=\Phi(X^k)+\text{noise}$ with $\Phi$ a contraction.

## Recognition

- "Bound the mixing time / prove geometric ergodicity" of a continuous-state chain with additive noise.
- Hypotheses $\alpha I\preceq\nabla^2f\preceq\beta I$ (smooth + strongly convex).
- Two copies of a chain with shared randomness, where the noise drops out of the difference.
- "Which step size gives the fastest contraction?" → minimise $\gamma(\delta)$.

## Applications

- **Proposition LD.1 and the optimal step $\alpha/\beta^2$** (sources/6.7810/lec21-langevin.pdf#p8, sources/6.7810/lec21-langevin.pdf#p9).
- **Lipschitz expectation error from $W_2$** (Lemma LD.1) (sources/6.7810/lec21-langevin.pdf#p7).
- **Why small steps mix slowly**: $\gamma(\delta)\to1$ (sources/6.7810/lec21-langevin.pdf#p9).
- **Gaussian sanity check** $\gamma=(1-\delta/\sigma^2)^2$ (against sources/6.7810/lec21-langevin.pdf#p5).
- Quiz coverage: none.

Note (errata): (LD.1.6) writes the right side as $W_2^2(\mu^0_x,\pi)$; $\pi$ means $p^\star_\delta$. The text after it says $\gamma(\delta)\in[0,1)$ for $\delta\in(0,2\alpha/\beta)$; the correct range is $(0,2\alpha/\beta^2)$ (since $\gamma<1\iff\beta^2\delta^2<2\alpha\delta$). The proof attributes the $\beta^2$ bound to (LD.1.5a); for convex $f$, $\beta$-smoothness implies $\nabla f$ is $\beta$-Lipschitz, which is the fact used.

## Facets

- statement
- derivation
- recognition
- applications
- smooth-strongly-convex-sandwich
- start-from-optimal-coupling
- synchronous-coupling-noise-cancels
- pathwise-contraction-expand-square
- gamma-delta-optimal-step
- condition-number-mixing
- gaussian-check-gamma-equals-square

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
