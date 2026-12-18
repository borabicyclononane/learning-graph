# finals: Practice Final 1 + Practice Final 2 (solutions) analysis

Sources: /home/claude/srctxt/final-practice-1-sol.txt, final-practice-2-sol.txt; every page of both PDFs (/mnt/user-data/uploads/a1670ce8-final_practice_1_sol.pdf, cc17bf30-final_practice_2_sol.pdf) rendered and checked against the garbled text (the FP2 P2 graphs exist only as figures). Both files are headed "Problem Set 7 Solutions". Only the solutions are available, so the problem statements below are worked back from them.

Graph for FP2 P2 (from the figure): nodes 1..6, edges 1–2, 2–3, 3–4, 4–5, 5–1, 1–6, 6–4 (a pentagon 1-2-3-4-5 with an extra path 1–6–4).

## 0. Topic weighting

### Problem → module/lecture
- FP1 P1 (ULA for a Bayesian linear-regression posterior; Hessian / strong convexity): **Langevin** (L21), with a little learning (writing down the posterior).
- FP1 P2 (importance sampling for Z; spanning-tree proposal sampled by sum-product): **sampling** (L17, change of measure) about 70%, **exact inference** (L13 sum-product on trees / ancestral sampling) about 30%.
- FP1 P3 (variance-preserving noising X' = √θ X + √(1−θ) W: invariance, W2 contraction by synchronous coupling, Tweedie score): **Langevin/score/diffusion** (L21 W2 coupling, L22–23 Tweedie and diffusion).
- FP2 P1 (W2 under Lipschitz / bi-Lipschitz maps, triangle inequality, Gaussian W2 plug-in estimator, i.e. FID): **Langevin module, W2 part** (L19 end, L21, rec11), with a little learning (plug-in estimator and continuous mapping, L6).
- FP2 P2 (chordless cycles → triangulate → maximal cliques → weighted clique graph → MWST junction tree → check → DAG from a chordal graph): **exact inference** (L12 elimination/chordality, L14 junction tree) about 80%, **representation** (L3–4 chordal graph → directed P-map) about 20%.
- FP2 P3 (hardcore model Metropolis: detailed balance, explicit P, contraction coupling → mixing time): **sampling/MCMC/mixing** (L18 MH, L19 coupling). Path coupling is not in the lecture notes I searched (grep over all lec/rec/pset text: "path coupling" appears only in this file), so it may come from an older offering. The method is still the same as the hypercube coupling.

### Estimated share of the exam by module
Empirical, from these 6 problems weighted equally: Representation ≈ 3%, Learning ≈ 3%, Exact/variational inference ≈ 20% (no variational problem at all), Sampling/MCMC/mixing ≈ 28%, Langevin/score/diffusion/W2 ≈ 46%.

My prediction for the real final, which is cumulative (rec12 lists all four modules) and replaces the midterm: Representation 10%, Learning 15%, Exact/variational 20–25% (expect one JT/elimination-type question; mean field / Bethe possible), Sampling/MCMC/mixing 25%, Langevin/score/diffusion 25–30%. The practice finals put nothing on L1–11, which suggests the front half is lightly tested. Still, rec12 says explicitly that not listing a topic does not mean it is off the exam. The safest reading is that post-midterm content dominates and every problem is a "standard-issue application" template (section 1).

## Per-problem lines

- FP1 P1(a): write the potential V(θ) for posterior ∝ prior e^{−Σψ(θ_j)} × Gaussian likelihood y_i = u_iᵀθ + N(0,σ²); give ∇V and the ULA recursion | V = −log prior − Σ log lik; ∇V = ∇ψ − (1/σ²)Σ(y_i − u_iᵀθ)u_i; θ_{k+1} = θ_k − η∇V + √(2η) z_k | langevin-discretization | ULA on sheet; "posterior potential V = −log π(θ) − Σ_i log p(y_i|u_i,θ)" NOT on sheet
- FP1 P1(b): do you need the covariate density q(u)? | No: we condition on u (posterior), the u_i are fixed constants in ∇V, and ULA needs only ∇log of the target up to a constant | langevin-discretization | "conditioning on data makes the u_i constants; the design density drops out" NOT on sheet (it follows from the setup)
- FP1 P1(c)(i): Hessian of V | ∇²V = ∇²ψ + (1/σ²)Σ u_iu_iᵀ = ∇²ψ + (n/σ²)M̂, where M̂ = (1/n)Σu_iu_iᵀ | synchronous-coupling-ula | NOT on sheet (routine)
- FP1 P1(c)(ii): with ψ'' ≥ −K (non-convex prior) and M̂ ≈ M = E[uuᵀ], when is V strongly convex? | λ_min(∇²V) ≥ (n/σ²)λ_min(M̂) − K > 0 ⇔ n > Kσ²/λ_min(M̂); likelihood curvature grows like n and beats a bounded non-convex prior | synchronous-coupling-ula | "strong convexity = λ_min(Hessian) lower bound; Weyl: λ_min(A+B) ≥ λ_min(A)+λ_min(B)" NOT on sheet
- FP1 P2(a): Ẑ_q = (1/n)Σ e^{F_G(X_k)}/q(X_k) is unbiased for Z | E_q[e^F/q] = Σ_x e^{F(x)} | change-of-measure | IS-for-mean on sheet; "IS for Z: Ẑ = (1/n)Σ p̃(X)/q(X)" NOT on sheet
- FP1 P2(b): variance of Ẑ_q | Var = (1/n)(E_q[(e^F/q)²] − Z²); substitute e^F = Zp ⇒ (Z²/n)(E_q[p²/q²] − 1) = (Z²/n)χ²(p‖q) | change-of-measure | "Var Ẑ = (Z²/n)(E_q[(p/q)²] − 1)"; χ² divergence not defined on sheet (rec12 lists χ² explicitly)
- FP1 P2(c)(i): triangle 1-2-3 with F12+F23+F31; proposal q_T ∝ exp(F12+F23) (path tree): how to get Z_T | tree ⇒ Z_T exact by elimination/sum-product | sum-product-trees, variable-elimination | on sheet
- FP1 P2(c)(ii): how to sample from q_T | ancestral: compute q(x2), sample x2, then x1 ~ q(x1|x2) ∝ e^{F12(x1,x2)}, x3 ~ q(x3|x2) ∝ e^{F23} (leaves, so the conditionals are local) | sum-product-trees | sheet says "sample by sum-product + ancestral sampling"; the root-then-children recipe is NOT spelled out
- FP1 P2(c)(iii): the estimator | w = e^{F_G}/e^{F_T} = e^{F31(x3,x1)}; Ẑ = (Z_T/n)Σ_k exp(F31(x3^k,x1^k)) | change-of-measure | sheet has the self-normalized version (Z_q cancels); "with Z_T known, Ẑ = Z_T · mean of e^{off-tree F}" NOT on sheet
- FP1 P3(a): X^{k+1} = √θ_k X^k + √(1−θ_k) W^k keeps mean 0 and covariance I | induction; independence ⇒ covariances add: θI + (1−θ)I = I | time-reversal-diffusion | NOT on sheet (sheet has only the OU form (1−δ)X + √(2δ)W)
- FP1 P3(b): N(0,I) is invariant | linear combination of independent Gaussians is Gaussian + part (a) | time-reversal-diffusion | NOT on sheet (same as above)
- FP1 P3(c): W2²(p^{k+1}, N(0,I)) ≤ (∏_{j≤k} θ_j) W2²(p^1, N(0,I)) | synchronous coupling: run Y^k ~ p_W with the same W^k; X−Y shrinks by √θ_k exactly; take inf over initial couplings | synchronous-coupling-ula, wasserstein-distance | method on sheet (ULA version); the linear case is NOT
- FP1 P3(d): score of p^{k+1} via Tweedie | unroll: X^{k+1} = a_k X^1 + √(1−a_k²) W', a_k = ∏√θ_j; Tweedie with μ = a_kX^1, σ² = 1−a_k²: ∇log p^{k+1}(x) = (E[a_kX^1|x] − x)/(1−a_k²) = −E[W'|x]/√(1−a_k²) | tweedie-denoising | Tweedie on sheet; "unrolled VP marginal" and "noise-prediction form score = −E[W|X]/σ" NOT on sheet
- FP2 P1(a): Φ β-Lipschitz ⇒ W2(Φ#P_X, Φ#P_X') ≤ β W2(P_X, P_X') | push the optimal X-coupling through Φ; it is a valid Y-coupling, so it upper-bounds the inf | wasserstein-distance | "any coupling gives an upper bound" on sheet; the push-forward lemma is NOT. Erratum: solution writes E‖·‖₂; should be (E‖·‖²)^{1/2}
- FP2 P1(b): ‖Φ(x)−Φ(x')‖ ≥ α‖x−x'‖ ⇒ W2(P_X,P_X') ≤ (1/α)W2(P_Y,P_Y') | push the optimal Y-coupling back (Φ injective) | wasserstein-distance | NOT on sheet (same lemma, inverse direction)
- FP2 P1(c): if W2(P_Y,G) ≤ ε and W2(P_Y',G') ≤ ε then |W2(P_Y,P_Y') − W2(G,G')| ≤ 2ε | triangle inequality twice (W2 is a metric) | wasserstein-distance | "W2 is a metric (triangle inequality)" NOT on sheet
- FP2 P1(d)(i): estimator of W2² from samples (FID) | empirical μ̂, Σ̂ of Φ(X_i), μ̂', Σ̂'; plug into Gaussian closed form ‖μ̂−μ̂'‖² + tr(Σ̂+Σ̂'−2(Σ̂^{1/2}Σ̂'Σ̂^{1/2})^{1/2}) | wasserstein-distance, empirical-average-estimators | **Gaussian W2 closed form NOT on sheet**
- FP2 P1(d)(ii): asymptotic error ≤ 2ε | LLN for μ̂, Σ̂ + continuous mapping ⇒ Ŵ → W2(G,G'); triangle inequality + (c) | empirical-average-estimators | plug-in consistency on sheet
- FP2 P2(a): list the chordless cycles (non-chordal cycles of length ≥ 4) | enumerate cycles: (1,6,4,5), (1,2,3,4,5), (1,2,3,4,6) | chordalization | chordal definition on sheet
- FP2 P2(b): minimal triangulation | (1,4) is forced (the only chord of 1-6-4-5; it also cuts both 5-cycles down to 4-cycle 1-2-3-4), then (1,3) or (2,4); verify chordality with a zero-fill elimination order 3,2,5,6,1,4 | elimination-graph-chordality | "chordal ⇔ PEO" on sheet; "a chord shared by several chordless cycles kills them together; verify by exhibiting a PEO" NOT spelled out
- FP2 P2(c): maximal cliques + weighted clique graph | cliques {2,3,4},{1,2,4},{1,4,6},{1,4,5}; weights = |∩|: 234–124 = 2, 124–146 = 2, 124–145 = 2, 146–145 = 2, 234–146 = 1, 234–145 = 1 | junction-tree-construction | on sheet
- FP2 P2(d): junction tree | MWST using only weight-2 edges (e.g. star centred at {1,2,4}) | junction-tree-construction, mwst-exchange-argument | on sheet
- FP2 P2(e): verify it is a JT | w(T) = 6 = Σ|C| − |V| = 12 − 6 | junction-tree-construction | on sheet (Thm 14.2). Erratum: solution writes (4+4+4+4); it should be 3+3+3+3 = 12
- FP2 P2(f): DAG P-map from the chordal graph | order the cliques with running intersection; in each new clique, new nodes get parents = the separator (plus earlier new nodes of the same clique); orient the first clique by any order | chordalization, junction-tree-construction | sheet has "orient along a PEO-reverse / topological order"; the clique-ordering recipe "parents of new nodes = separator" is NOT on sheet. Erratum: the solution's cliques {1,2,3},{1,3,4},{1,4,5} belong to a different graph (a 5-cycle fanned from node 1), not to this G'. For this G' use e.g. 234 (orient 2→3→4, 2→4) → 124 (new node 1, parents {2,4}) → 146 (new 6, parents {1,4}) → 145 (new 5, parents {1,4}); every parent pair is adjacent, so there are no immoralities
- FP2 P3(a): Metropolis chain on independent sets (hardcore μ(x) ∝ λ^{|x|}): pick i uniform, propose x_i = z ~ Ber(½), accept min(1, λ^{z−x_i}) if result independent; show DB | case split: x' not independent (both sides 0); differ in > 1 coordinate (0 = 0); differ at one coordinate: P_xx'/P_x'x = λ^{±1} = μ(x')/μ(x) for either sign of λ − 1 | metropolis-hastings, reversibility-detailed-balance | DB recipe on sheet; "hardcore model" definition NOT on sheet
- FP2 P3(b): explicit 3×3 P for one edge, states (0,0),(0,1),(1,0) | off-diagonal = (1/n)(½)min(1,λ^{±1}); diagonal = 1 − row sum; two cases λ < 1 / λ ≥ 1 | metropolis-hastings | on sheet (P_ij = Q_ijA_ij)
- FP2 P3(c): if a coupling contracts E[ρ(X',Y')|X,Y] ≤ e^{−α}ρ(X,Y), then T_mix(ε) ≤ (1/α) log(2|V|/ε) | tower property + Markov ⇒ E ρ(X^t,Y^t) ≤ e^{−αt}ρ(X^0,Y^0) ≤ e^{−αt}·diam; P(X ≠ Y) ≤ E ρ since ρ ≥ 1 when X ≠ Y; coupling inequality | coupling-method | coupling inequality on sheet; **"contraction in a metric ⇒ mixing bound" NOT on sheet**; diam = 2|V| (path metric through independent sets: delete, then add). Typo: line (3) should read ρ(X¹,Y¹)
- FP2 P3(d): build the coupling (same i, same z, same U ~ Unif) and find λ for contraction on adjacent pairs (differ only at j, X_j = 1) | cases: i = j (prob 1/n) ⇒ may merge; i ∈ N(j) (≤ k/n) with z = 1 ⇒ Y may add i, so distance becomes 2; else unchanged. λ < 1: E ρ' ≤ 1 − (1 − (k−1)λ)/(2n) < 1 iff **λ < 1/(k−1)**, k = max degree. λ ≥ 1 works only for k = 1 | coupling-method (path coupling) | **path coupling (checking only ρ = 1 pairs suffices for a path metric) NOT on sheet**; shared-randomness idea on sheet (hypercube)

## 1. Recurring problem types (templates)

### T1. "Write ULA for this target and say when it converges"
Template: you are given an unnormalized target (often a Bayesian posterior). Write the sampler, then find the conditions for the W2 rate.
1. V = −log(unnormalized target) = −log prior − Σ log likelihood; drop constants (Z, data density).
2. Compute ∇V, then write X_{k+1} = X_k − η∇V(X_k) + √(2η)Z_k.
3. "What do we need to know?" Only ∇V. Z and the distribution of the covariates are not needed.
4. Compute ∇²V and lower-bound λ_min (sum of the parts' bounds) to get α; upper-bound it to get β.
5. Plug in: γ = 1 − 2αη + β²η² < 1 iff η < 2α/β²; best η = α/β²; the rate is 1 − 1/κ².
Instances: FP1 P1 (also pset6, preconditioned ULA, by grep, not checked in detail).

### T2. Synchronous coupling ⇒ W2 contraction
Template: show W2(law of X^k, target) decays geometrically.
1. Run a second copy Y^k started at the stationary law (so Y^k stays stationary), driven by the same noise.
2. Subtract the updates; the noise cancels.
3. Bound ‖X^{k+1} − Y^{k+1}‖² ≤ c‖X^k − Y^k‖² pathwise (linear update: c = θ_k exactly; ULA: c = γ(δ)).
4. Take expectations and iterate; W2² ≤ E‖X−Y‖² (any coupling is an upper bound).
5. Take the inf over the initial coupling ⇒ factor W2²(p^0, target).
Instances: FP1 P3(c); ULA on the sheet; FP2 P1(a,b) is the same "push a coupling through a map" step.

### T3. W2 algebra
Template: bound W2 between transformed or approximated distributions.
1. Upper bound: take the optimal coupling of the inputs and push it through Φ. Lipschitz ⇒ ≤ β W2.
2. Lower bound: bi-Lipschitz ⇒ push the output coupling back ⇒ W2(X) ≤ (1/α)W2(Y).
3. Approximation error: the triangle inequality twice gives |W2(P,P') − W2(G,G')| ≤ W2(P,G) + W2(P',G').
4. Estimator: Gaussian closed form with empirical mean and covariance; consistency by LLN + continuous mapping.
Instance: FP2 P1.

### T4. Importance sampling for Z (or a mean), with a tractable proposal
1. Ẑ = (1/n)Σ p̃(X_k)/q(X_k); unbiased by one line: Σ_x q·p̃/q = Σ p̃.
2. Variance: second moment minus square, with p̃ = Zp ⇒ (Z²/n)(E_q[(p/q)²] − 1). The variance is small iff q ≈ p.
3. Tractable q: drop edges to get a spanning tree T, q_T = e^{F_T}/Z_T, with Z_T by sum-product.
4. Sample q_T ancestrally: root marginal first, then each child given its parent ∝ e^{F_edge} × (subtree message).
5. Weight = e^{off-tree F}; Ẑ = Z_T × the average weight (or self-normalize if Z_T is not computed).
Instance: FP1 P2.

### T5. Gaussian noising chain / Tweedie
1. Show the moments are preserved by induction (independent terms ⇒ covariances add).
2. Gaussianity ⇒ invariance of N(0,I).
3. Unroll: X^k = a X^0 + √(1−a²)W', a = ∏√θ_j (VP) or the OU analogue.
4. Tweedie with μ = aX^0, σ² = 1−a²: ∇log p(x) = (E[aX^0|x] − x)/σ² = −E[W'|x]/σ.
5. Reverse step / denoiser: E[X^0|x] = (x + σ²∇log p(x))/a.
Instances: FP1 P3(a,b,d); sheet's diffusion section (OU version).

### T6. Triangulate → junction tree pipeline (also → DAG)
1. List the chordless cycles of length ≥ 4.
2. Add the fewest chords. Prefer a chord shared by several cycles, then re-check the 4-cycles it creates. Verify by giving a zero-fill (perfect) elimination order.
3. List the maximal cliques; build the clique graph with weights |C∩C'|.
4. Take an MWST (Kruskal). Check w(T) = Σ|C| − |V| ⇔ junction tree.
5. DAG: walk the cliques in running-intersection order; each new node's parents are the separator plus earlier new nodes of that clique.
Instance: FP2 P2 (the lec12/lec14 pipeline; the midterm "reconstituted graph" question is the same family).

### T7. "Show this MCMC chain targets μ / write P"
1. Write P_xx' = (1/n)·(proposal prob)·min(1, μ(x')Q/(μ(x)Q)) for single-site moves; diagonal = remainder.
2. Detailed balance by case split: infeasible states (0 = 0); not one move apart (0 = 0); one move apart, where the ratio of P equals the ratio of μ for either branch of the min; x = x'.
3. Small instance: enumerate the states, fill the off-diagonals, then the diagonal. Watch for case splits in the parameter (λ < 1 vs ≥ 1).
Instance: FP2 P3(a,b); pset Gibbs/MH problems.

### T8. Coupling ⇒ mixing time
1. Define the coupling with all randomness shared (same site, same proposal, same uniform U).
2. Check that each marginal moves by P.
3. For a path metric ρ, check only adjacent pairs (ρ = 1): case i = j (can merge), i a neighbour of the disagreement (can split to 2), i elsewhere (unchanged). Get E ρ' ≤ 1 − c/n ≤ e^{−c/n}.
4. Iterate: E ρ_t ≤ e^{−αt} diam; P(X_t ≠ Y_t) ≤ E ρ_t; TV ≤ P(X ≠ Y).
5. Solve e^{−αt}diam = ε ⇒ t = (1/α)log(diam/ε). The condition c > 0 gives the parameter range (λ < 1/(k−1)).
Instances: FP2 P3(c,d); hypercube on the sheet (c = 1, diam = N, union bound).

## 2. Key tricks/definitions to know cold
- W2² = inf over couplings E‖X−Y‖²; any coupling ⇒ an upper bound. **On sheet.**
- W2 is a metric (triangle inequality). **Not on sheet.**
- Lipschitz push-forward: W2(Φ#μ, Φ#ν) ≤ Lip(Φ)·W2(μ,ν). **Not on sheet.**
- Gaussian W2: ‖μ1−μ2‖² + tr(Σ1+Σ2−2(Σ1^{1/2}Σ2Σ1^{1/2})^{1/2}); 1-D: (μ1−μ2)² + (σ1−σ2)². **Not on sheet.**
- Synchronous coupling (shared noise) for linear or contractive updates. **On sheet** (ULA).
- ULA for a posterior: V = −log prior − Σ log lik; only ∇V is needed. **Partly on sheet.**
- Strong convexity from the Hessian: λ_min(∇²V) ≥ Σ λ_min(parts); data term (n/σ²)λ_min(M̂). **Not on sheet.**
- IS for Z: Ẑ = mean of p̃/q; Var = (Z²/n)(E_q[(p/q)²] − 1) = (Z²/n)χ²(p‖q). **Not on sheet** (χ² is not defined either; rec12 lists it).
- Tree proposal: weight = exp(off-tree potentials); Z_T by sum-product; ancestral sampling. **On sheet.**
- VP noising: √θ X + √(1−θ) W preserves N(0,I); unrolled a = ∏√θ_j. **Not on sheet.**
- Tweedie, noise form: ∇log p(x) = −E[W|x]/σ. **Not on sheet.**
- Chordless cycle; triangulation; perfect elimination order as a certificate; clique graph; JT ⇔ MWST with w = Σ|C| − |V|. **On sheet.**
- Chordal graph → DAG P-map by clique (RIP) ordering. **Partly on sheet.**
- Hardcore model: μ(x) ∝ λ^{|x|} on independent sets. **Not on sheet.**
- Contraction ⇒ mixing: E ρ_t ≤ e^{−αt}diam, P(X ≠ Y) ≤ E ρ, T_mix ≤ (1/α)log(diam/ε). **Not on sheet.**
- Path coupling: for a path metric, contraction on adjacent pairs suffices. **Not on sheet.**
- Coupling inequality TV ≤ P(X ≠ Y). **On sheet.**

## 3. Sheet additions (≤ 350 words)

### S4 → Wasserstein-2
- W_2 is a metric: |W_2(P,P′) − W_2(G,G′)| ≤ W_2(P,G) + W_2(P′,G′).
- **Push-forward:** Φ β-Lipschitz ⇒ W_2(Φ#μ, Φ#ν) ≤ β W_2(μ,ν) (push the optimal coupling through Φ). ‖Φx−Φx′‖ ≥ α‖x−x′‖ ⇒ W_2(μ,ν) ≤ (1/α) W_2(Φ#μ, Φ#ν).
- **Gaussians:** W_2²(N(μ1,Σ1), N(μ2,Σ2)) = ‖μ1−μ2‖² + tr(Σ1+Σ2−2(Σ1^{1/2}Σ2Σ1^{1/2})^{1/2}); 1-D: (μ1−μ2)² + (σ1−σ2)². FID = plug in empirical μ̂, Σ̂ of features; consistent by LLN + continuous mapping.

### S4 → Langevin / synchronous coupling
- Posterior target: V(θ) = −log π(θ) − ∑_i log p(y_i|u_i,θ); covariates fixed, Z and the design law are not needed. Linear-Gaussian: ∇²V = ∇²ψ + (n/σ²)M̂, M̂ = (1/n)∑u_iu_iᵀ ⇒ α ≥ (n/σ²)λ_min(M̂) − K.
- Linear update X′ = cX + bW: shared noise gives Δ′ = cΔ exactly ⇒ W_2² contracts by c² per step.

### S4 → Diffusion / Tweedie
- **VP forward:** X^{k+1} = √θ_k X^k + √(1−θ_k) W^k keeps N(0,I); X^k = aX^0 + √(1−a²)W′, a = ∏√θ_j; W_2²(p^{k+1}, N(0,I)) ≤ (∏θ_j) W_2²(p^1, N(0,I)).
- **Tweedie, noise form:** V = μ + σW ⇒ ∇log p_V(v) = (E[μ|v] − v)/σ² = −E[W|v]/σ.

### S4 → Importance sampling
- Ẑ = (1/n)∑ p̃(X_i)/q(X_i): unbiased, **Var = (Z²/n)(E_q[(p/q)²] − 1) = (Z²/n)χ²(p‖q)**, χ²(p‖q) = ∑p²/q − 1. Tree q_T with known Z_T: Ẑ = Z_T·mean(e^{F_off-tree}).

### S4 → Coupling / mixing
- **Contraction:** E[ρ(X′,Y′)|X,Y] ≤ e^{−α}ρ(X,Y), ρ integer metric ⇒ P(X^t ≠ Y^t) ≤ E ρ_t ≤ e^{−αt} diam ⇒ T_mix(ε) ≤ (1/α) log(diam/ε).
- **Path coupling:** for a path metric, check only ρ = 1 pairs. Cases: update at the disagreement (merge), at a neighbour (may split to 2), elsewhere (no change).
- Hardcore μ ∝ λ^{|x|} on independent sets, Metropolis single-site flip: contracts if λ < 1/(Δ−1); diam = 2|V|.

### S3 → Junction trees
- Chordal → DAG: order cliques by running intersection; each new node's parents = separator ∪ earlier new nodes of its clique. Certificate of chordality: give a zero-fill elimination order.
