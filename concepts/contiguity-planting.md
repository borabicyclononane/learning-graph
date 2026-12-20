---
id: contiguity-planting
title: Contiguity and planted models: chi-squared tests and moment comparison
areas: [6.7720]
prereqs: [second-moment-method, coupling-method]
confusable: [coupling-method]
shares_idea: [second-moment-method, change-of-measure, likelihood-as-mutual-information]
sources: [sources/6.7720/lec15.pdf#p1, sources/6.7720/lec15.pdf#p2, sources/6.7720/lec15.pdf#p3, sources/6.7720/lec15.pdf#p5, sources/6.7720/lec15.pdf#p6, sources/6.7720/lec03.pdf#p5]
---

Target level 2. Builds on: [[second-moment-method]] (the $\chi^2$ test is a second moment of the likelihood ratio) and [[coupling-method]] (test-function form of distance between laws).

## Statement

The move: to prove a whp statement about a hard distribution $\mu_n$ (uniform on solutions of a random CSP), prove it for an easy **planted** distribution $\nu_n$ that is *contiguous* to it.

Contiguity (Def 1): $\nu$ is contiguous w.r.t. $\mu$ if $\mu_n(A_n)\to0\Rightarrow\nu_n(A_n)\to0$ for all event sequences. Whp-events transfer.

$$\boxed{\chi^2(\nu_n\|\mu_n)=\mathbb{E}_\mu\Big[\big(\tfrac{d\nu}{d\mu}-1\big)^2\Big]=\mathrm{Var}_\mu\tfrac{d\nu}{d\mu}\le L\ \ \forall n\ \Longrightarrow\ \nu\text{ contiguous w.r.t. }\mu}\qquad(\text{Lemma 1.2})$$

Read it as: if the likelihood ratio has bounded variance under $\mu$, no event can be rare under $\mu$ yet likely under $\nu$.

## Why it works

Variational form $\chi^2(\nu\|\mu)=\sup_f(\mathbb{E}_\mu f-\mathbb{E}_\nu f)^2/\mathrm{Var}_\mu f$ (lec03 Lemma 3.3 route, Cauchy-Schwarz). Take $f=\mathbf 1_{A_n}$: $L\ge(\mu(A)-\nu(A))^2/(\mu(A)(1-\mu(A)))$; if $\mu(A_n)\to0$ the denominator $\to0$, forcing $|\mu(A_n)-\nu(A_n)|\to0$. Easy case (Fact 1.1): $\mu_n(\cdot\mid E_n)$ is contiguous w.r.t. $\mu_n$ whenever $\mu_n(E_n)\ge c>0$, since $\Pr[A\mid E]\le\Pr[A]/\Pr[E]$.

## Variants and scaling up

- **Planting**: to study uniform proper $q$-colourings of $G\sim G(n,d/n)$ (hard to sample), sample colouring $\chi$ uniformly, then each bichromatic pair independently as an edge w.p. $d/n$. The planted law is not the uniform-colouring law (it weights $G$ by its number of colourings), and contiguity (when the colourable-graph count is not exponentially off) lets planted statistics describe the real one; used for shattering of the solution space at $d\approx q\ln q$ (lec15 p2-3).
- **Configuration model** of random $d$-regular multigraphs: simple w.p. $\to\exp(\frac{1-d^2}4)$ (Thm 2.2, so conditioning on simplicity is contiguous by Fact 1.1); cycle counts converge to independent $\mathrm{Poi}(\lambda_k)$, $\lambda_k=(d-1)^k/(2k)$ (Thm 2.3), proved by the **multivariate Brun sieve** (matching joint factorial moments to Poisson ones); locally tree-like (no fixed subgraph with edges $>$ vertices, first moment).
- Quantitative: bounded-by-growing $\chi^2$ transfers events of high enough probability.

## Recognition

- Need to analyse a distribution you cannot sample (uniform over solutions, graphs conditioned on a rare event).
- Statement is "whp" and a planted model is easy.
- Need Poisson limit of counts: factorial moments (first-moment-style computations).

## Applications

- Conditioning on a constant-probability event; $\chi^2$ test: sources/6.7720/lec15.pdf#p1.
- Planted colourings and solution-space geometry (cited: Achlioptas-Coja-Oghlan shattering): sources/6.7720/lec15.pdf#p2.
- Configuration model: simplicity probability, cycle counts, local tree-likeness: sources/6.7720/lec15.pdf#p5, sources/6.7720/lec15.pdf#p6. Worked example: $d=3$ gives $\Pr[\text{simple}]\to e^{-2}\approx0.135$.

## Facets

- statement
- derivation
- recognition
- applications
- contiguity-definition
- conditioning-on-positive-event
- chi-squared-as-variance-of-likelihood-ratio
- planted-model
- configuration-model
- brun-sieve
- shattering

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
