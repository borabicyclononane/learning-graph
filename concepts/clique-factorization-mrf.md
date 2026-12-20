---
id: clique-factorization-mrf
title: Clique factorization of MRFs
areas: [6.7810, 6.7720]
prereqs: [undirected-graph-separation]
confusable: [dag-factorization]
shares_idea: [exponential-family]
sources: [sources/6.7720/lec16.pdf#p1, sources/6.7720/lec16.pdf#p2, sources/6.7720/lec16.pdf#p3, sources/6.7720/lec16.pdf#p4, sources/6.7810/lec02-undirected.pdf#p2, sources/6.7810/lec02-undirected.pdf#p8]
---

## Statement

A **clique** is a fully connected subset of $V$; a **maximal clique** is one not strictly contained in another. $cl(G)$, $cl^*(G)$ denote all and maximal cliques. The factorization family of $G$:
$$p_{x_V}(x_V) = \frac{1}{Z}\prod_{C \in cl(G)} \psi_C(x_C) = \frac{1}{Z}\prod_{C\in cl^*(G)} \psi_C(x_C), \qquad Z = \sum_{x_V}\prod_C \psi_C(x_C),$$
with potentials $\psi_C \ge 0$ (need not sum to 1). $Z$ is the partition function.

## Why it works

Restricting to maximal cliques loses nothing: a potential on a sub-clique can be multiplied into any maximal clique containing it.

Representation is still not unique: for the chain $1-2-3$, $\psi_{12}\psi_{23} = (\psi_{12}\phi(x_2))\cdot(\psi_{23}/\phi(x_2))$ for any $\phi>0$. So potentials are not marginals or conditionals (contrast [[dag-factorization]], where the factors are forced to be conditionals).

Description size: $\sum_{C} |\mathcal{X}|^{|C|} \sim |G|\,|\mathcal{X}|^{\max_C |C|}$ — dominated by the largest clique, though the number of maximal cliques can itself be exponential.

## Variants and scaling up

- **Gibbs / Boltzmann form:** $p = \frac1Z \exp(-\sum_C H_C(x_C))$, Hamiltonian $H(x_V)$; low energy is favoured.
- **Ising model:** spins on a chain or grid with a shared pairwise potential; e.g. $H(+,+)=H(-,-)=-\tfrac32\beta$, $H(+,-)=H(-,+)=-\tfrac15\beta$, $\beta = 1/kT$ favours alignment.
- Log-potentials as natural parameters with clique indicators as statistics: [[exponential-family]].
- Equivalence with separation for $p>0$: [[hammersley-clifford]].

## Recognition

- A product of nonnegative functions over small subsets, with an unknown normaliser → MRF; draw an edge between any two variables sharing a factor.
- "Are the potentials the conditionals?" → no (non-uniqueness), unlike DAG factors.
- Counting parameters → look at maximal clique size.

## Applications

- Pairwise image MRFs / 2-D Ising for superresolution and denoising (sources/6.7810/lec01-introduction.pdf#p4).
- 1-D Ising chain (sources/6.7810/lec02-undirected.pdf#p8).
- Factorization over the 4-cycle $f_1(x,w)f_2(w,y)f_3(y,z)f_4(z,x)$ (sources/6.7810/lec04-model-relationships-expfam.pdf#p3).
- Single-site conditionals only involve cliques containing the node: $p(x_i\mid x_{-i}) \propto \prod_{C\ni i}\psi_C(x_C)$, everything else cancels with the normaliser — this is what makes [[gibbs-sampling]] updates local (sources/6.7810/lec18-mcmc-algorithms.pdf#p4).
- rec01 Ex 2.2: hard constraints via zero-valued potentials, $\psi_{i,i+1}(x_i,x_{i+1})=k\,\mathbb 1_{x_i\ne x_{i+1}}$ on the chain, gives the uniform distribution on valid configurations without counting them (sources/6.7810/rec01.pdf#p3).
- rec01 Ex 3.1: conditioning $\frac1Z\psi_{123}(x_1,x_2,x_3)\psi_{34}(x_3,x_4)$ on $x_3=a$: plug in $a$, absorb into $\tilde\psi_{12}(x_1,x_2)=\psi_{123}(x_1,x_2,a)$, $\tilde\phi_4(x_4)=\psi_{34}(a,x_4)$, $Z'=Z\,p_{x_3}(a)$ (sources/6.7810/rec01.pdf#p4).

### From 6.7720 (lec16):

Pairwise Gibbs distribution on a graph, $\mu(\sigma)=\frac1Z\prod_{uv\in E}B(\sigma(u),\sigma(v))$ with symmetric nonnegative $B\in\mathbb{R}^{q\times q}$ ("spin system"). Examples by choice of $B$: product measure ($B=\mathbf 1\mathbf 1^\top$), Ising ($B=\begin{pmatrix}e^\beta&1\\1&e^\beta\end{pmatrix}$, $\mu\propto\exp(\frac\beta2\sigma^\top A_G\sigma)$, cuts view $\exp(-2\beta|E(S,\bar S)|)$), Potts ($B=(e^\beta-1)I+\mathbf 1\mathbf 1^\top$, proper colourings at $\beta=-\infty$), hardcore ($B=\begin{pmatrix}0&1\\1&1\end{pmatrix}$, $\mu(I)\propto\lambda^{|I|}$, partition function = independence polynomial), monomer-dimer (hardcore on the line graph, matching polynomial). Operations: marginal $\mu_\Lambda$, **pinning** $\mu^\eta$ (condition on $\sigma_\Lambda=\eta$), **external field** $(\lambda\star\mu)(\sigma)\propto\mu(\sigma)\prod_v\lambda_{v,\sigma(v)}$ (pinning is the limit $\lambda_{v,c}\to\infty$). Fact 1.1: if $S$ separates $R$ from $T$ then $\mu^\eta=\mu^\eta_R\otimes\mu^\eta_T$ for every pinning $\eta$ of $S$ (global Markov). Fact 1.2 (informal): pairwise Gibbs measures are exactly the max-entropy (min KL to uniform) solutions under pairwise moment constraints (sources: sources/6.7720/lec16.pdf#p1, #p2, #p3; Fact 1.2 on #p4). Used downstream in [[spatial-mixing-tree-recursion]].

Note (errata, 6.7720): lec16's Ising $B=\begin{pmatrix}e^\beta&1\\1&e^\beta\end{pmatrix}$ gives $\mu\propto e^{\beta\cdot\#\text{agreeing edges}}\propto\exp(\frac\beta4\sigma^\top A_G\sigma)\propto\exp(-\beta|E(S,\bar S)|)$, since $\#\text{agree}=\frac12(|E|+\frac12\sigma^\top A_G\sigma)$. The displayed forms $\exp(\frac\beta2\sigma^\top A_G\sigma)$ and $\exp(-2\beta|E(S,\bar S)|)$ (used in lec17-20) match $B=\begin{pmatrix}e^{2\beta}&1\\1&e^{2\beta}\end{pmatrix}$ (equivalently $B(a,b)=e^{\beta ab}$). Only $\beta$ is rescaled; the ferro/antiferro and $\beta\to\pm\infty$ statements are unaffected.

## Facets

- statement
- derivation
- recognition
- applications
- maximal-cliques-suffice
- potential-non-uniqueness
- partition-function
- parameter-count
- gibbs-form
- ising-model
- pinning-and-external-field
- spin-system-gallery

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
