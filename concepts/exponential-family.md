---
id: exponential-family
title: Exponential families
areas: [6.7810]
prereqs: [clique-factorization-mrf]
confusable: []
shares_idea: [clique-factorization-mrf]
sources: [sources/6.7810/lec04-model-relationships-expfam.pdf#p15, sources/6.7810/lec08-mle-properties.pdf#p6]
---

## Statement

Given features (sufficient statistics) $f_i:\mathcal{X}\to\mathbb{R}$, $i=1..S$, the exponential family is
$$p_x(x;\theta) = \frac{1}{Z(\theta)}\exp\Big(\sum_{i=1}^S\theta_i f_i(x)\Big),\qquad Z(\theta) = \int_{\mathcal{X}}\exp\Big(\sum_i\theta_if_i(x)\Big),$$
with natural parameter space $\Theta = \{\theta\in\mathbb{R}^S: Z(\theta)<\infty\}$.

- Every member is strictly positive.
- **Regular:** $\Theta\ne\emptyset$ and open.
- **Minimal:** no $c\ne0$ with $\sum_ic_if_i(x)$ constant; equivalently $\theta_1\ne\theta_2$ give different distributions.

## Why it works

**Discrete MRF as exponential family:** $\frac1Z\prod_C\psi_C(x_C) = \frac1Z\exp\big(\sum_C\sum_{x_C'}\ln\psi_C(x_C')\,\mathbb{1}_{x_C=x_C'}\big)$: statistics are clique-assignment indicators, natural parameters are log-potentials. (Requires $\psi>0$; this indicator family is not minimal since indicators per clique sum to 1.) Graph structure = which statistics are allowed.

**i.i.d. samples:** $\prod_j\frac{1}{Z(\theta)}e^{\theta^\top f(x^j)} = \frac{1}{Z(\theta)^n}\exp\big(\sum_i\theta_i\sum_jf_i(x^j)\big)$: same $\theta$, statistics $\sum_jf_i(x^j)$.

## Variants and scaling up

- Log-partition $\ln Z(\theta)$ is convex; its gradient gives expected statistics (moment matching in learning) — later.
- Gaussian graphical models, Ising models are exponential families.
- Gibbs/Boltzmann form $\frac1Z e^{-H}$ is the same shape with $\theta$ absorbed ([[clique-factorization-mrf]]).
- $\ln Z(\theta)$ has a variational representation, a max over distributions of expected statistics plus entropy ([[variational-representation-logz]]).

## Recognition

- Density written as $\exp(\text{linear in parameters} \cdot \text{functions of }x)$ / normaliser.
- Learning from samples only via summed statistics → exponential family sufficiency.
- Checking minimality: look for linear dependencies among features (e.g. indicators summing to 1).

## Applications

- MRF ↔ exponential family with indicator statistics (sources/6.7810/lec04-model-relationships-expfam.pdf#p16).
- Joint of $n$ i.i.d. samples (sources/6.7810/lec04-model-relationships-expfam.pdf#p16).
- The conditional of one node given the rest is again an exponential family. For Ising it is logistic, with log-odds $\theta_{ii}+\sum_{j\in N(i)}\theta_{ij}x_j$; this is the basis of [[nodewise-logistic-regression-ising]] (sources/6.7810/lec08-mle-properties.pdf#p6).

## Facets

- statement
- derivation
- recognition
- applications
- natural-parameter-space
- regular-family
- minimal-family
- mrf-as-expfam
- iid-sufficient-statistics
- strict-positivity

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
