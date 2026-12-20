---
id: real-stable-polynomials-negative-dependence
title: Generating polynomials: real-rootedness, real stability, negative dependence
areas: [6.7720]
prereqs: [chernoff-mgf-method, gibbs-sampling]
confusable: [janson-inequality]
shares_idea: [spatial-mixing-tree-recursion, local-lemma, chernoff-mgf-method, janson-inequality]
sources: [sources/6.7720/lec22.pdf#p1, sources/6.7720/lec22.pdf#p2, sources/6.7720/lec22.pdf#p3, sources/6.7720/lec22.pdf#p4, sources/6.7720/lec23.pdf#p1, sources/6.7720/lec23.pdf#p2, sources/6.7720/lec23.pdf#p3, sources/6.7720/lec23.pdf#p4, sources/6.7720/lec23.pdf#p5]
---

Target level 2. Builds on: [[chernoff-mgf-method]] (the generating polynomial is the MGF in disguise) and [[gibbs-sampling]] (Gibbs measures on matchings/trees, conditioning and external fields).

## Statement

The move: encode a distribution as its generating polynomial $g_\mu(z)=\sum_S\mu(S)\prod_{i\in S}z_i$ and read probabilistic structure off the **zeros** of $g$.

$$\boxed{X=\sum_i X_i,\ X_i\sim\mathrm{Ber}(p_i)\text{ independent}\iff p_X(t)=\mathbb{E}t^X\text{ is real-rooted}}\qquad(\text{Lemma 1.1})$$

Multivariate: $g$ is *real stable* if real coefficients and $g(z)\ne0$ whenever all $\mathrm{Im}\,z_i>0$; equivalently $t\mapsto g(x+tv)$ is real-rooted for all $x\in\mathbb{R}^n$, $v\in\mathbb{R}^n_{>0}$ (Lemma 2.3). Real stable $g_\mu$ implies strong negative correlation of $\mu$ and all its conditionals (Prop 2.4).

Read it as: real-rootedness is the "sum of independent coins" certificate; stability is its multivariate version and survives exactly the operations probabilists use to condition and tilt.

## Why it works

(1$\Rightarrow$2) $p_X(t)=\prod_i((1-p_i)+p_it)$, roots $1-1/p_i$. (2$\Rightarrow$1) nonnegative coefficients summing to 1 force roots $-r_i\le0$; set $p_i=1/(1+r_i)$. Consequences: unimodality (Newton's inequalities), tails exponentially small.

Closure under conditioning (lec23 p4): pin $i$ in $\to z_i\partial_{z_i}g$ (Gauss-Lucas); pin out $\to g|_{z_i=0}$; external field $\lambda\to g(\lambda_1z_1,\dots)$; marginal on $B\to g|_{z_i=1,i\notin B}$; independent product $\to g_\mu(x)g_\nu(y)$. So stability is inherited by every conditional distribution, which is what turns a pairwise inequality into the statement "$\Pr[e,f\in T\mid F\subseteq T]\le\Pr[e\mid F]\Pr[f\mid F]$".

**Heilmann-Lieb (lec22 §2.2).** Matching polynomial $M_G(z)=\sum_M z^{n-2|M|}(-1)^{|M|}\prod w_e$ is real-rooted. Recursion $M_G=zM_{G-v}-\sum_{u\sim v}w_{uv}M_{G-u-v}$ (matching saturates $v$ or uses edge $uv$); induct on $|V|$ proving real-rootedness plus **strict interlacing** of $M_{G-v}$ with $M_G$: evaluate at the roots of $M_{G-v}$ where each $M_{G-u-v}$ alternates sign, get a sign change of $M_G$ between consecutive roots (IVT), plus one root beyond each end. Reduce to complete graphs by coefficientwise limits (Hurwitz). Hence monomer-dimer $Z_G$ is real-rooted: no zeros on $\mathbb{R}_{\ge0}$, no phase transition (Lee-Yang viewpoint: transitions are where zeros accumulate).

**Matrix-tree.** $g(z)=\sum_{T}\prod_{e\in T}z_e=\frac1n\det(\frac1n\mathbf 1\mathbf 1^\top+\sum_e z_eb_eb_e^\top)$ (Thm 1.1, eq. (2); the $\frac1n\mathbf1\mathbf1^\top$ term contributes eigenvalue $1$ on $\mathbf1$, and the nonzero Laplacian eigenvalues multiply to $n\cdot\#$trees, hence the prefactor $\frac1n$; check $K_3$: $\frac13\cdot1\cdot3\cdot3=3$) (Cauchy-Binet: only $(n-1)$-subsets that are spanning trees survive, each contributing $\prod z_e$); a determinant of a PSD-weighted sum in the $z_e$ is real stable (taught directly; lec23 derives stability from zero-freeness of this determinant), giving negative correlation of edges of a random spanning tree. Direct check via determinantal form (Burton-Pemantle): $\Pr[F\subseteq T]=\det R_{F,F}$, so $\Pr[e,f]-\Pr[e]\Pr[f]=-R(e,f)^2\le0$.

## Variants and scaling up

- Positive-correlation counterpart: FKG/Harris ([[janson-inequality]]) has a local lattice criterion; negative dependence had no such theory until Borcea-Branden-Liggett via stability.
- Uses (cited): Lipschitz concentration under negative dependence, rapid mixing of local chains (Feder-Mihail), CLT when roots avoid a neighbourhood of 1.
- Zero-freeness of $Z_G(\lambda)$ (independence polynomial) is the same object as the LLL regime in [[local-lemma]] and the uniqueness regime in [[spatial-mixing-tree-recursion]].

## Recognition

- A distribution given by a partition function that is a polynomial (matchings, spanning trees, independent sets).
- "Is this count a sum of independent Bernoullis / unimodal / log-concave?"
- Want negative correlation for all conditionals, not just one inequality.

## Applications

- Poisson binomial $\iff$ real-rooted: sources/6.7720/lec22.pdf#p1.
- Monomer-dimer: dimer count is a sum of independent Bernoullis, unimodal; no phase transition: sources/6.7720/lec22.pdf#p2, sources/6.7720/lec22.pdf#p3.
- Matrix-tree and negative correlation of spanning-tree edges: sources/6.7720/lec23.pdf#p1, sources/6.7720/lec23.pdf#p3, sources/6.7720/lec23.pdf#p5. Worked example: $K_3$ with unit weights, $g=z_1z_2+z_1z_3+z_2z_3$, $\Pr[e\in T]=\frac23$, $\Pr[e,f\in T]=\frac13\le\frac49$ ($R(e,e)=\frac23$, $R(e,f)=-\frac13$; computed here).

## Facets

- statement
- derivation
- recognition
- applications
- generating-polynomial-encoding
- poisson-binomial-iff-real-rooted
- unimodality-newton
- stability-hyperbolicity-equivalence
- stability-closure-operations
- heilmann-lieb-interlacing
- matrix-tree-cauchy-binet
- burton-pemantle-determinantal
- zeros-and-phase-transitions

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
