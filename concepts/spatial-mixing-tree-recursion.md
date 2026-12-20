---
id: spatial-mixing-tree-recursion
title: Correlation decay and spatial mixing via tree recursions
areas: [6.7720]
prereqs: [clique-factorization-mrf, contraction-mapping, coupling-method, sum-product-trees]
confusable: [spectral-contraction]
shares_idea: [sum-product-trees, contraction-mapping, local-lemma, path-coupling-dobrushin, bethe-sum-product]
sources: [sources/6.7720/lec16.pdf#p1, sources/6.7720/lec16.pdf#p2, sources/6.7720/lec16.pdf#p3, sources/6.7720/lec16.pdf#p4, sources/6.7720/lec16.pdf#p5, sources/6.7720/lec16.pdf#p6, sources/6.7720/lec16.pdf#p7, sources/6.7720/lec22.pdf#p2]
---

Target level 2. Builds on: [[clique-factorization-mrf]] (Gibbs distributions, pinning), [[contraction-mapping]] (iterating a map to a unique fixed point), [[sum-product-trees]] (marginals on trees are recursions over subtrees).

## Statement

The move: to decide whether a Gibbs measure has a phase transition (influence of far-away boundary on a vertex), **write the marginal at the root of a tree as a recursion over the children's subtrees and study that one-dimensional map**.

Weak spatial mixing (Def 5): $\|\mu^\tau_r-\mu^\sigma_r\|_{TV}\le C(1-\delta)^{\mathrm{dist}(r,\Lambda)}$ for all pinnings $\tau,\sigma$ on $\Lambda$; strong spatial mixing replaces the distance by $\mathrm{dist}(r,\Lambda^{\tau,\sigma})$, the set where they differ. Hardcore model $\mu(I)\propto\lambda^{|I|}$ on the $d$-ary tree: with $p_\ell=\Pr[r\text{ out}]$ on height $\ell$,

$$\boxed{p_\ell=f_{d,\lambda}(p_{\ell-1}),\quad f_{d,\lambda}(p)=\frac1{1+\lambda p^d},\quad \lambda_c(d)=\frac{d^d}{(d-1)^{d+1}}}$$

$f$ has a unique fixed point $\hat p$; for $\lambda\le\lambda_c$ every start converges to it (decay), for $\lambda>\lambda_c$ the even/odd iterates split into two limits $\hat p_{odd}<\hat p<\hat p_{even}$ (no uniqueness).

Read it as: boundary $\tau_\ell\equiv\text{in}$ vs $\sigma_\ell\equiv\text{out}$ give $p_{\ell-2}$ vs $p_{\ell-1}$ at the root; decay of influence is the iteration $f^{\circ\ell}$ contracting to its fixed point.

## Why it works

Pinning $v$ out deletes $v$; pinning it in deletes $N[v]$ (Fact 2.1). Partition function recursion $Z_G(\lambda)=Z_{G-r}+\lambda Z_{G-N[r]}$ (independent sets with/without $r$). Divide by $Z_{G-r}$: $1/p=1+\lambda\,Z_{G-N[r]}/Z_{G-r}$, and by the Markov (separator) property the subtrees are independent so $Z_{G-N[r]}/Z_{G-r}=p_{\ell-1}^d$ (Cor 2.3). Convergence/oscillation is then calculus on $f$ (Kelly; Barvinok): $f$ is decreasing, so $f^{\circ2}$ is monotone and its fixed points decide the limit.

## Variants and scaling up

- Weitz: for $\lambda<\lambda_c(d)$ SSM holds on **every** graph of max degree $d+1$ (self-avoiding-walk tree reduction; cited).
- Computational phase transition (Thm 3.1, informal): $\lambda\le\lambda_c$ polynomial-time sampling (and FPTAS for $Z$ for $\lambda<\lambda_c$); $\lambda>\lambda_c$ no efficient algorithm unless NP=RP. Zeros of the independence polynomial, SSM, dynamics mixing and hardness often all switch at one point.
- Averaged decay: reconstruction on the broadcast tree is $\mathbb{E}_{\tau,\sigma}\|\mu^\tau_r-\mu^\sigma_r\|_{TV}\lesssim e^{-\Omega(\ell)}$ (Ising Gibbs measure).
- Curie-Weiss: energy $\frac\beta2(1-2k/n)^2$ vs entropy $H(k/n)$; $\beta<1$ CLT regime, $\beta>1$ bimodal (lec16 p4, informal).

## Recognition

- "Does the influence of a boundary on the root die out?" on a tree or bounded-degree graph.
- A model where conditioning on a vertex deletes it or its neighbourhood (hardcore, matchings).
- Need a decay hypothesis to justify truncation: see [[local-sampling]].

## Applications

- Hardcore tree recursion and uniqueness threshold: sources/6.7720/lec16.pdf#p5, sources/6.7720/lec16.pdf#p6, sources/6.7720/lec16.pdf#p7.
- Worked example, $d=2$ ($\lambda_c=4$): $\lambda=1$ fixed point $\hat p\approx0.682$ with $|f'(\hat p)|\approx0.635<1$; at $\lambda=4$, $\hat p=\frac12$ and $f'(\hat p)=-\frac{2\cdot4\cdot\frac12}{(1+4\cdot\frac14)^2}=-1$, exactly critical (computed here).
- Spin-system gallery (Ising, Potts, hardcore, monomer-dimer): sources/6.7720/lec16.pdf#p1, sources/6.7720/lec16.pdf#p2; see also [[clique-factorization-mrf]].
- Monomer-dimer has SSM for all $\lambda$ (cited in lec22 p3, tied to [[real-stable-polynomials-negative-dependence]]).

## Facets

- statement
- derivation
- recognition
- applications
- weak-vs-strong-spatial-mixing
- pinning-as-deletion
- z-recursion-root
- tree-marginal-recursion
- uniqueness-threshold
- even-odd-oscillation
- weitz-all-graphs
- computational-transition

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
