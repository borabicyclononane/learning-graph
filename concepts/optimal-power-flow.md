---
id: optimal-power-flow
title: Optimal power flow: DCOPF pricing and ACOPF as a QCQP
areas: [6.7220]
prereqs: [lagrangian-duality, value-function-perturbation, sdp-relaxation]
confusable: []
shares_idea: [sdp-relaxation, value-function-perturbation]
sources: [sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p1, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p2, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p3, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p4, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p8]
---

## Statement

Builds on: [[value-function-perturbation]] (multipliers are shadow prices, $\partial$ of the optimal cost) and [[sdp-relaxation]] (lift a nonconvex QCQP and relax the rank). OPF is those two base moves applied to a power network.

The move: model generator dispatch on a network as an optimization problem and know which model you are in.

- **DCOPF** (lec11 (2)): under the DC assumptions (voltage magnitudes $\approx1$ p.u., small angle differences, resistance $\ll$ reactance), line flows are linear in the bus angles, $f_{kj}=(\theta_k-\theta_j)/x_{kj}$ (1). Minimize $\sum_kc_k(P^g_k)$ s.t. nodal balance $P^g_k-d_k=\sum_{j:(k,j)}f_{kj}-\sum_{j:(j,k)}f_{jk}$, line limits $|f_{kj}|\le\bar f_{kj}$, generator limits, $\theta_{ref}=0$. With (piecewise) linear costs this is an LP.
- **Locational marginal prices** (lec11 (3)): the multiplier $\lambda^*_k$ of bus $k$'s balance equation is the marginal cost of serving one more unit of demand at bus $k$:
$$\boxed{\lambda_k^*=\frac{\partial\,(\text{optimal cost})}{\partial d_k}\quad(\text{a subgradient component when not differentiable})}$$
- **ACOPF** (lec11 (4)-(7)): complex voltages $V_k=e_k+if_k$, injections $S_k=P_k+iQ_k=V_k\big(\sum_jY_{kj}V_j\big)^*$, so $P_k,Q_k$ are quadratic in $(e,f)$ (5)-(6). ACOPF is a nonconvex QCQP (NP-hard in general): the nonconvexity is the quadratic **equalities** (7b)-(7c) and the voltage **lower** bound in (7f); the line current limit (7i) is convex.

Read it as: in DCOPF the prices are the dual variables of an LP, so they are exact and the market settles on them; in ACOPF the physics makes the problem a nonconvex QCQP, and the SDP relaxation gives either the exact answer (when it is rank one) or a certified lower bound, with its duals as prices.

## Why it works

- **LMPs as shadow prices.** By the value-function picture, if $\phi(d)$ is the optimal cost as a function of the demand vector, the balance multipliers are (signed) subgradients of $\phi$; with balance written "supply − demand = flow out", raising $d_k$ raises cost, and $\lambda^*_k$ is that marginal cost, a positive price as in (3) (lec11 §1.4; [[value-function-perturbation]]).
- **No congestion ⇒ one price.** If no line limit binds, power moves freely and the cheapest available marginal generator sets the price everywhere (the system marginal cost).
- **Congestion ⇒ price zones.** A binding line limit has a positive multiplier, and the buses on its import side see the more expensive local generation.
- **Settlement** (lec11 §1.5): generator $k$ is paid $\lambda^*_kP^{g,*}_k$, load at $k$ pays $\lambda^*_kd_k$, and a congested line collects $(\lambda^*_j-\lambda^*_k)f^*_{kj}$ (congestion revenue, which funds transmission rights).
- **ACOPF relaxation.** Lifting $(e,f)$ makes every constraint linear in a PSD matrix; dropping the rank gives an SDP, tight on radial (tree) networks under mild conditions (stated in lec11 §4.5.3, no proof) ([[sdp-relaxation]]).

## Variants and scaling up

- DC vs AC (lec11 table, p4): DC ignores reactive power, losses and voltage magnitudes; DC is an LP with exact LMPs; AC is a nonconvex QCQP whose dual prices are valid only when the relaxation is tight.
- SOC relaxations are a cheaper alternative to SDP mentioned in lec11 §2.3.
- Vocabulary for reading power-systems ML papers; raise to level 4 if power-systems work comes up.

## Recognition

- "Electricity prices", "LMP", "congestion", "dispatch": DCOPF LP and its duals.
- "AC power flow", "voltage magnitude", "reactive power", "admittance matrix": nonconvex QCQP; think SDP/SOC relaxation and tightness.

## Applications

- **Worked example (taught directly, not in the notes).** Two buses joined by one line with capacity $\bar f$. Bus 1: generator with cost $10$/MWh, no load. Bus 2: generator with cost $30$/MWh, load $d_2=100$.
  - $\bar f=150$ (no congestion): all $100$ comes from bus 1; an extra unit of demand at either bus is served by generator 1, so $\lambda_1^*=\lambda_2^*=10$; cost $1000$.
  - $\bar f=60$ (congested): bus 1 sends $60$, bus 2 makes $40$; cost $10\cdot60+30\cdot40=1800$. An extra unit at bus 2 must come from generator 2, so $\lambda_2^*=30$; at bus 1 it comes from generator 1, so $\lambda_1^*=10$. Settlement: loads pay $30\cdot100=3000$, generators receive $10\cdot60+30\cdot40=1800$, and the congested line collects $(30-10)\cdot60=1200$; $3000=1800+1200$.
- DCOPF, LMPs and settlement (lec11 §1, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p1, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p2).
- ACOPF formulation and the DC vs AC comparison (lec11 §2, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p2, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p3, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p4).
- SDP relaxation of ACOPF: tight on radial networks; duals as prices or a certified lower bound (lec11 §4.5.3, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p8).
- No recitation, pset or exam problem covers OPF.

Note (errata): lec11 (3) writes $\lambda^*_k\in\partial\phi(d_k)$; read it as "$\lambda^*_k$ is the $k$-th component of a subgradient of the cost $\phi$ at the demand vector $d$". Its sign depends on how the balance equality is written, unlike $-\lambda^*\in\partial\phi(0)$ for constraints $g\le b$.

## Facets

- statement
- derivation
- recognition
- applications
- dc-power-flow-assumptions
- dcopf-lp
- lmp-as-dual
- congestion-price-separation
- market-settlement
- ac-power-flow-equations
- acopf-qcqp-nonconvexity
- sdp-relaxation-radial-tightness

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
