---
id: variational-representation-logz
title: Variational representation of log Z (inner vs outer approximations)
areas: [6.7810]
prereqs: [entropy-kl-mi, exponential-family]
confusable: [moment-matching]
shares_idea: [kl-decomposition, em-minorize-maximize, lagrangian-derivation]
sources: [sources/6.7810/lec15-variational-mean-field.pdf#p1, sources/6.7810/lec15-variational-mean-field.pdf#p2, sources/6.7810/lec15-variational-mean-field.pdf#p3, sources/6.7810/lec15-variational-mean-field.pdf#p4, sources/6.7810/lec16-bethe-sum-product.pdf#p1, sources/6.7810/lec16-bethe-sum-product.pdf#p5, sources/6.7810/rec09.pdf#p1, sources/6.7810/quiz1-2025-sols.pdf#p4]
---

## Statement

The move: when you need $\log Z$ (or marginals/means) of $p(x;\theta) = \frac{1}{Z(\theta)}\exp\{F(x;\theta)\}$ and cannot sum over $\mathcal X$, rewrite $\log Z$ as an **optimization over distributions** $q$, then make that optimization tractable in one of two ways:
- **inner**: restrict $q$ to a tractable family $\tilde{\mathcal Q}$ (keep the exact entropy) — gives a guaranteed **lower bound** (mean field);
- **outer**: optimize over node/edge marginals with only local constraints and an approximate entropy (Bethe) — exact on trees, no bound in general.

The core identity (Proposition 15.1, "Gibbs / KL variational principle"; discrete $\mathcal X$, $H(q) = -\sum_x q(x)\log q(x)$, $0\log 0 = 0$): for every distribution $q$,
$$\boxed{\ \mathbb E_q[F(X;\theta)] + H(q) = \log Z(\theta) - D\big(q\,\|\,p(\cdot;\theta)\big)\ }$$
hence
$$\log Z(\theta) = \max_q\Big\{\sum_x q(x)F(x;\theta) + H(q)\Big\}\qquad(15.3)$$
with the max attained (only) at $q = p(\cdot;\theta)$. $F$ need not be linear in $\theta$; for an exponential family $F = \theta^Tf(x)$ and $\log Z = \Phi(\theta)$.

Read it as: "energy + entropy" of any trial $q$ lower-bounds $\log Z$, and the shortfall is exactly $D(q\|p)$. So the best $q$ in a family is the reverse-KL projection $\arg\min_{q\in\tilde{\mathcal Q}}D(q\|p)$, and its value is the best bound the family can give.

## Why it works

1. **Expand $-D(q\|p)$** using $\log p(x;\theta) = F(x;\theta) - \log Z(\theta)$:
$$-D(q\|p) = -\sum_x q\log q + \sum_x q\log p(x;\theta) = H(q) + \sum_x q(x)F(x;\theta) - \log Z(\theta).$$
This is the boxed identity; nothing but the definition of $p$ was used (this is the general [[kl-decomposition]] move: write the objective as constant minus a KL, read off optimizer and gap).
2. **$D(q\|p)\ge 0$ by Jensen** (15.5–15.6): $g(t) = -\log t$ is convex; with $Y = p(X)/q(X)$, $X\sim q$, $g(\mathbb E Y) = -\log\sum_x q\frac{p}{q} = -\log 1 = 0 \le \mathbb E g(Y) = D(q\|p)$.
3. So $\max_q\{-D(q\|p)\} = 0$, attained at $q = p$, which rearranges to (15.3).
4. **Restriction ⇒ lower bound** (15.7): for $\tilde{\mathcal Q}\subset\mathcal Q$, $\log Z\ge\max_{q\in\tilde{\mathcal Q}}\{\mathbb E_qF + H(q)\}$ — a max over a smaller set is smaller. Tractable when (a) $H(q)$ (or its gradient) and (b) $\mathbb E_q[F]$ are cheap for $q\in\tilde{\mathcal Q}$.
5. **Why the raw principle is useless computationally**: $q$ is a vector of length $|\mathcal X|$, i.e. $2^N$ for $x\in\{0,1\}^N$ — no better than brute-force summation (§15.3). Usefulness comes only from structure (exact, low-dimensional reformulation on trees) or approximation.
6. **Pairwise MRF form** (16.1): $F = \sum_jF_j + \sum_{(j,k)\in E}F_{jk}$ gives $\log Z = \max_q\{\sum_j\mathbb E_{q_j}[F_j] + \sum_E\mathbb E_{q_{jk}}[F_{jk}] + H(q)\}$. The energy is local (only node/edge marginals); the entropy is not. Every approximation is a way of handling $H(q)$ and the feasible set.

## Variants and scaling up

- **Inner (mean field)**: product family → [[naive-mean-field]]; spanning-tree family → structured mean field. Exact entropy on a restricted set ⇒ valid lower bound; richer family ⇒ better bound.
- **Exact but local (trees)**: on a tree $H(q) = \sum_jH(q_j) - \sum_EI(q_{jk})$ and locally consistent marginals are realizable ([[tree-reparameterization]]), so (16.1) becomes a problem in node/edge marginals; its Lagrangian solution is sum-product ([[bethe-sum-product]]).
- **Outer (Bethe)** on loopy graphs: keep the tree entropy formula and the local constraints anyway. Two errors: $H_{\text{Bethe}}\ne H$ (not concave) and pseudo-marginals ⊋ marginals. No bound guarantee.
- **Direction of KL**: the variational principle uses $D(q\|p)$ (reverse, mode-seeking); maximum likelihood uses $D(\hat p\|p_\theta)$. Do not mix them up with [[moment-matching]].
- **Same identity, latent variables**: EM's lower bound $\ell(\theta)\ge\sum_x q(x|y)\ln\frac{p(x,y;\theta)}{q(x|y)}$ is this identity with $F = \ln p_{x,y}(x,y;\theta)$ and $Z = p_y(y;\theta)$; the gap is $D(q\|p_{x|y})$ ([[em-minorize-maximize]], sources/6.7810/lec11-latent-variables-em.pdf#p2).
- **Dual cousin (max entropy)**: maximizing $H(q)$ subject to moment constraints $\mathbb E_q[f] = \mu$ via a Lagrangian gives $q\propto e^{\theta^Tf}$ — exponential families arise as max-entropy distributions ([[lagrangian-derivation]]).
- Physics name: Gibbs variational principle; holds beyond discrete spaces.

## Recognition

- "Give a lower bound on $\log Z$" / "approximate the marginals or means of an MRF" with no tractable sum.
- "Show $\mathbb E_q F + H(q)\le\log Z$" or "what is the gap": write $-D(q\|p)$ and expand $\log p$.
- An objective "energy + entropy" over distributions; its maximizer will be a Gibbs form $q\propto e^{F}$.
- Asked to compare mean field and Bethe/BP: inner (restricted set, exact entropy, bound) vs outer (relaxed set, approximate entropy, exact on trees).
- Max-entropy subject to moments: same Lagrangian, maximizer is exponential-family.

## Applications

- Proposition 15.1 and its proof: expand $-D(q\|p)$, KL ≥ 0 by Jensen with $g = -\log$ (sources/6.7810/lec15-variational-mean-field.pdf#p1, #p2, #p3).
- Dimension blow-up $2^N$ ⇒ need structure or approximation (sources/6.7810/lec15-variational-mean-field.pdf#p3).
- Mean-field lower bound (15.7)/(15.9): restrict to $q = \prod_jq_j$; entropy additive, energy uses $\mathbb E_{q_jq_k}F_{jk}$ (sources/6.7810/lec15-variational-mean-field.pdf#p4, #p5).
- Structured mean field: tree family, non-tree edges need a "tree + one cycle" computation (sources/6.7810/lec15-variational-mean-field.pdf#p7, #p8).
- Sum-product as a Lagrangian method: (16.1) + tree entropy → (16.4) → messages are $e^{\lambda}$ (sources/6.7810/lec16-bethe-sum-product.pdf#p1, #p2).
- Loopy BP: same problem on a graph with cycles = Bethe variational problem (sources/6.7810/lec16-bethe-sum-product.pdf#p5).
- Recap "best bound in the family = closest in $D(q\|p)$" (sources/6.7810/rec09.pdf#p1).
- Midterm quiz1-2025 P2(d): realize mean parameters by an Ising model via $\max H(q)$ s.t. $\mathbb E_q[X_j] = \mu_j$, $\mathbb E_q[X_1X_2] = \mu_{12}$; Lagrangian stationarity ⇒ $q = p_\theta$ (sources/6.7810/quiz1-2025-sols.pdf#p4).

## Facets

- statement
- derivation
- recognition
- applications
- gap-equals-kl
- kl-nonnegativity-via-jensen
- restriction-gives-lower-bound
- argmax-equals-reverse-kl-projection
- tractability-conditions-entropy-and-energy
- dimension-blowup-2-to-the-n
- energy-local-entropy-not
- inner-vs-outer-approximation
- em-bound-same-identity
- max-entropy-dual

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
