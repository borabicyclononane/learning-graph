# psets456: Problem Sets 4, 5, 6 (no official solutions in the sources; I wrote the solution sketches below and checked the algebra by hand)

Concept ids are the file names in learning-graph/concepts/. "Sheet" means notes S1–S4.

## Per-problem lines

### Pset 4 (junction tree, max-product)
- pset4 P1(a): PEO 1..N; show C_i = {i} ∪ {j∈N(i): j>i} is a clique | PEO means no fill edges, so i's later neighbours are already pairwise adjacent | elimination-graph-chordality | on sheet (PEO def)
- pset4 P1(b): any clique D ⊆ C_{min D}, so maximal cliques are among the C_i | every other element of D is > m and adjacent to m | elimination-graph-chordality | NOT: "with a PEO, every maximal clique is C_i = {i} ∪ later nbrs for some i (≤ N cliques)"
- pset4 P1(c): build the rooted tree for the graph with edges 1-6, 2-5, 2-6, 3-4, 3-5, 4-5, 4-6, 5-6 | C1={1,6}, C2={2,5,6}, C3={3,4,5}, C4={4,5,6}, C5={5,6}, C6={6}; parent π(i) = min(C_i∖i): π1=6, π2=5, π3=4, π4=5, π5=6. Tree: C6–{C1, C5}, C5–{C2, C4}, C4–C3 | junction-tree-construction | NOT (the π(i) construction is pset-only)
- pset4 P1(d): C_i∖{i} ⊆ C_{π(i)} | C_i∖i is a clique whose min is π(i), so apply (b) | junction-tree-construction | NOT
- pset4 P1(e): on a tree path, any ℓ in both endpoints lies in every interior clique | by (d), ℓ ∈ C_i with ℓ ≠ i gives ℓ ∈ C_{π(i)}. Indices increase up the tree, so climbing from any clique that contains ℓ stays inside cliques containing ℓ until it reaches C_ℓ. Both ends climb to C_ℓ, and the tree path between them is this climb | junction-tree-construction, leaf-peeling-induction | NOT
- pset4 P1(f): conclude the running-intersection property | from (e), every clique containing ℓ connects to C_ℓ through cliques containing ℓ | junction-tree-algorithm | on sheet (JT property)
- pset4 P1(g): costs of chordalizing, building T, and running sum-product on T for an Ising model, in terms of N and D | elimination ≈ O(N D²) fill work; building T ≈ O(N D) (one min per i); sum-product over N supernodes with alphabet 2^D: O(N·2^{2D}) naive, O(N·D·2^D) if separator agreement is used | junction-tree-algorithm | partly ("exponential in treewidth" is on the sheet; the supernode cost |X|^{|C|} per clique is not explicit)
- pset4 P2(a): reconstituted graph of an N-cycle eliminated in order N, N−1, …, 2 | eliminating N joins N−1 to 1, eliminating N−1 joins N−2 to 1, …, so the result is a fan: node 1 adjacent to everything | elimination-graph-chordality | on sheet (mechanics)
- pset4 P2(b): JT for the fan; number of nodes | cliques {1,i,i+1} for i = 2..N−1, chained in order; node 1 is in all of them, node i in two consecutive ones ⇒ N−2 nodes | junction-tree-construction | NOT: "cycle → fan triangulation, JT = chain of N−2 triangles, treewidth 2"
- pset4 P2(c): cost O(N^α |X|^β) | α = 1, β = 3 (N−2 cliques, each message over a size-3 clique; a naive supernode pairwise sum would give |X|^6) | junction-tree-algorithm | on sheet (cost ~ |X|^{tw+1})
- pset4 P3(a): max-product converges on a tree | same proof as sum-product: leaf messages are fixed after one step, strip leaves, induct; exact after diameter iterations | sum-product-trees | on sheet (Thm 13.1, "max version")
- pset4 P3(b): p_i^max(x_i) = c · max_{x_{−i}} p | induction: M_{j→i}(x_i) = max over j's subtree of the product of its potentials (max distributes over nonnegative products) | sum-product-trees, variable-elimination | NOT: "max-marginal p_i^max(x_i) ∝ φ_i ∏ M_{j→i} = max_{x_{−i}} p(x)"
- pset4 P3(c): if each p_j^max has a unique argmax x̂_j, then x̂ is the unique mode | any mode x⋆ attains max p_j^max at x⋆_j, so x⋆_j = x̂_j by uniqueness | inference-tasks-marginals-map | NOT
- pset4 P3(d): with ties, per-node argmaxes can fail to be a mode | p(0,0) = p(1,1) = ½: max-marginals are flat; choosing (0,1) gives p = 0 | variable-elimination | partly (the sheet says "ties: any consistent choice"; it doesn't say that independent per-node choices fail)
- pset4 P3(e): a scheme guaranteed to return a mode | traceback: root at r, x̂_r ∈ argmax p_r^max, then top-down x̂_j ∈ argmax_{x_j} φ_j ψ_{ij}(x̂_i, x_j) ∏_{k∈N(j)∖i} M_{k→j}(x_j) (or clamp x̂_r and rerun) | variable-elimination | on sheet (traceback; the tree/message form is not)

### Pset 5 (Bethe, mean field, accept-reject, Gibbs/block Gibbs)
- pset5 P1(a): Gaussian entropy H = ½ ln((2πe)^N |Σ|) | −ln p = ½ ln((2π)^N |Σ|) + ½ zᵀΣ⁻¹z; E[zᵀΣ⁻¹z] = tr(Σ⁻¹Σ) = N | entropy-kl-mi | NOT: Gaussian entropy formula and E[xᵀAx] = tr(AΣ) + μᵀAμ
- pset5 P1(b): closed form of the Bethe free energy for Gaussian Bethe q | F_i = −½J_ii x_i², F_ij = −J_ij x_i x_j ⇒ φ = −½∑J_iiΣ_ii − ∑_E J_ijΣ_ij + ∑_i ½ ln(2πeΣ_ii) + ½∑_E ln(1 − Σ_ij²/(Σ_iiΣ_jj)) (edge term = −I(q_ij) for a bivariate Gaussian) | bethe-sum-product, tree-reparameterization | NOT: Gaussian MI = −½ ln(1−ρ²)
- pset5 P1(c): stationary-point equations | ∂/∂Σ_ij: Σ_ij = −J_ij(Σ_iiΣ_jj − Σ_ij²), a quadratic giving (1 ± √(1+4J_ij²Σ_iiΣ_jj))/(2J_ij). ∂/∂Σ_ii, after substituting the edge equation: J_iiΣ_ii = 1 − ∑_j J_ijΣ_ij | bethe-sum-product, lagrangian-derivation | NOT (derivation only)
- pset5 P1(d): iterative algorithm | alternate fixed-point sweeps of the node and edge equations (take the root with Σ_ij² < Σ_iiΣ_jj); this is Gaussian loopy BP | bethe-sum-product | on sheet (loopy BP = Bethe stationary points)
- pset5 P2(a): iid mean-field q for p ∝ 1 − ∏x_i (uniform on {0,1}^N minus the all-ones state) | D(q‖p) = ∞ unless q(1…1) = μ^N = 0 ⇒ μ = 0: q = point mass at 0, unique, D = ln(2^N − 1) | naive-mean-field, kl-decomposition | NOT: "reverse KL D(q‖p) is finite only if supp q ⊆ supp p (zero-forcing)"
- pset5 P2(b): independent but non-identical q | some μ_k = 0; then E_q ln p is constant on the support, so maximize entropy: other μ_i = ½. D = ln(2 − 2^{1−N}); N minimizers (choice of k), so not unique | naive-mean-field | NOT (same zero-forcing fact)
- pset5 P3(a): smallest C with p̃/q ≤ C, for p̃ a truncated N(0,σ²) and q = N(0,1) | p̃/q = √(2π) exp(x²(1 − 1/σ²)/2) on |x| ≤ B ⇒ C⋆ = √(2π) if σ² ≤ 1, else √(2π)e^{B²(1−1/σ²)/2} | change-of-measure | NOT: "C⋆ = sup_x p̃/q; acceptance = Z_p/C⋆"
- pset5 P3(b): limit B → ∞ | σ ≤ 1: C⋆ = √(2π), acceptance → σ. σ > 1: C⋆ → ∞, acceptance → 0 (the proposal's tails are lighter than the target's) | change-of-measure | NOT: "proposal tails must dominate the target"
- pset5 P3(c): same with a Cauchy proposal | maximize ln(1+t) − t/(2σ²) over t = x²: t⋆ = 2σ² − 1. C⋆ = π if σ² ≤ ½, else 2πσ² e^{1/(2σ²) − 1} (capped by B when B² < t⋆). Finite as B → ∞ ⇒ the heavy-tailed proposal always works | change-of-measure | NOT
- pset5 P4(a): node Gibbs update for the ±1 grid Ising model | P(x_ij = +1 | rest) = e^{θS}/(e^{θS} + e^{−θS}) = σ(2θS), with S the sum of the (≤ 4) neighbour spins | gibbs-sampling | on sheet
- pset5 P4(b): exact sampling from a tree MRF | run the upward pass of sum-product toward a root once; sample the root from its marginal; go down in BFS order, sampling y_c ∝ φ_c ψ_{pc}(y_p, ·) ∏_{children k of c} m_{k→c} (by the Markov property, p(y_c | earlier) = p(y_c | parent)) | sum-product-trees, gibbs-sampling | partly (the sheet only says "sample by sum-product + ancestral sampling")
- pset5 P4(c): block Gibbs with the two comb-shaped blocks | A = top row + columns 1, 3, 5; B = bottom row + columns 2, 4, 6; each comb is a tree. Conditioned on the other block, the cross edges become node potentials φ_i(x_i) = exp(θ x_i ∑_{j∈N(i)∩other} x_j); call the tree sampler; alternate A and B | gibbs-sampling | partly ("Block Gibbs: resample a block" is on the sheet; absorbing the boundary into φ is not)
- pset5 P5 (computational): node vs block Gibbs on a 60×60 grid at θ = 0.45 | expected result: block Gibbs mixes faster per sweep but is slower per sweep; initialization matters near criticality | gibbs-sampling | on sheet
- pset5 P6(a): local consistency of the given pseudo-marginals | every row and column sum of q_ij is (½, ½) = q_i | tree-reparameterization | on sheet
- pset5 P6(b): not globally consistent | q12 and q32 give P(b1 ≠ b2) = P(b2 ≠ b3) = 0.02 ⇒ union bound P(b1 ≠ b3) ≤ 0.04, but q31 says 0.98 | tree-reparameterization | on sheet (the triangle example; the union-bound argument is the generalization)

### Pset 6 (MCMC variance, preconditioned ULA, 1-D W2, score matching)
- pset6 P1(a): Z = (1/n)∑g(X_i) is unbiased when X_1 ~ π | stationarity: every X_i ~ π | markov-chain-basics | on sheet
- pset6 P1(b): var(Z)/‖f‖²_π = (1/n)[1 + 2∑_{k=1}^{n−1}(1 − k/n)ρ_k] | expand the double sum; by stationarity cov depends only on the lag; there are n − k pairs at lag k | empirical-average-estimators, markov-chain-basics | NOT
- pset6 P1(c): a lazy chain does no better than iid | cov(f(X_1), f(X_{1+k})) = ⟨f, P^k f⟩_π; P is self-adjoint in ⟨·,·⟩_π (reversible) with eigenvalues in [0,1] when lazy ⇒ ρ_k ≥ 0 ⇒ var ≥ var(g)/n | spectral-contraction, reversibility-detailed-balance | NOT: "lag-k covariance = ⟨f, P^k f⟩_π"
- pset6 P1(d): |ρ_k| ≤ λ⋆^k | f is mean-zero, so f ⊥ 1 in ⟨·,·⟩_π; expand in the eigenbasis | spectral-contraction | on sheet (‖Pf‖_π ≤ λ⋆‖f‖_π)
- pset6 P1(e): var(Z) ≤ (var g/n)(1+λ⋆)/(1−λ⋆) | geometric series: 1 + 2∑λ⋆^k ≤ 1 + 2λ⋆/(1−λ⋆) | spectral-contraction | NOT (result)
- pset6 P1(f): thinning (keep every k-th sample) | the thinned chain has transition P^k with λ⋆^k ⇒ var(Y) ≤ (var g/n)(1 + λ⋆^k)/(1 − λ⋆^k) | spectral-contraction | NOT
- pset6 P2(a): preconditioned ULA X' = X − δA∇f + √(2δ)V, V ~ N(0, A), is standard ULA for g(y) = f(A^{1/2}y) | set Y = A^{−1/2}X; ∇g(y) = A^{1/2}∇f(A^{1/2}y); A^{−1/2}V ~ N(0, I) | langevin-discretization | NOT
- pset6 P2(b): Hessian of g | ∇²g(y) = A^{1/2}∇²f(A^{1/2}y)A^{1/2}; the rate depends on its extreme eigenvalues (κ_g) | synchronous-coupling-ula | NOT
- pset6 P2(c): ∇²f = diag(1, η) | A = (∇²f)⁻¹ = diag(1, 1/η) ⇒ ∇²g = I, κ = 1, γ(δ⋆) = 0 (Newton-style preconditioning) | synchronous-coupling-ula | NOT
- pset6 P3(a): the independent coupling gives W2² ≤ (μF − μG)² + σF² + σG² | inverse-CDF sampling: F⁻¹(U) ~ F; E(X−Y)² for independent X, Y | wasserstein-distance, coupling-method | NOT (inverse-CDF sampling)
- pset6 P3(b): the independent coupling isn't optimal | at F = G it gives 2σ² > 0 = W2 | wasserstein-distance | on sheet (in spirit)
- pset6 P3(c): the common-U (quantile) coupling is a coupling and gives W2² ≤ E(F⁻¹(U) − G⁻¹(U))² | both marginals are correct; this coupling is optimal in 1-D | wasserstein-distance | NOT: "1-D: W2² = ∫₀¹ (F⁻¹(u) − G⁻¹(u))² du (sorted matching)"
- pset6 P3(d): G Gaussian ⇒ G⁻¹(u) = μG + σGΦ⁻¹(u) | plug in | wasserstein-distance | NOT
- pset6 P3(e): W2²(N(μF,σF²), N(μG,σG²)) = (μF−μG)² + (σF−σG)² | Z = Φ⁻¹(U) ~ N(0,1): E[(Δμ + ΔσZ)²] | wasserstein-distance | NOT (key formula)
- pset6 P4(a): assumptions for the Fisher divergence | p⋆ and q_θ are C¹ with positive density; E‖s⋆‖², E‖s_θ‖² < ∞; boundary terms p⋆·∇φ → 0 so integration by parts holds | integration-by-parts-trick | on sheet (Stein condition)
- pset6 P4(b): exponential-family J(θ) is quadratic | s_θ(x) = ∇_x(θᵀφ(x)) = Dφ(x)ᵀθ (Z disappears) ⇒ M = E_{p⋆}[Dφ Dφᵀ] ⪰ 0, b = E_{p⋆}[Δφ] (Laplacian of each φ_k, from integration by parts) | integration-by-parts-trick, partition-function-free-surrogates | NOT: "exp. family: J(θ) = ½θᵀE[DφDφᵀ]θ + θᵀE[Δφ] + C"
- pset6 P4(c): Gaussian with φ = (x, x²) | ∇φ = (1, 2x), Δφ = (0, 2); M = [[1, 2m], [2m, 4(m²+v)]], b = (0, 2) | integration-by-parts-trick | on sheet (Gaussian SM)
- pset6 P4(d): minimizer, and the link to MLE | θ1 = m/v, θ2 = −1/(2v) ⇒ q = N(m, v) = moment matching = MLE | integration-by-parts-trick, moment-matching | on sheet
- pset6 P5(a) (computational): is p ∝ exp(−x⁴/4 + x²/2) log-concave? | no: f'' = 3x² − 1 < 0 for |x| < 1/√3 (double well, bimodal) | langevin-discretization | on sheet (definition)
- pset6 P5(b–f) (computational): ULA X − δ(X³ − X) + √(2δ)W; W2 between empirical samples via linear_sum_assignment | δ = 0.001: k = 100 means time 0.1, not mixed, so W2 is large and shrinks by k = 4000. δ = 0.1 mixes faster but has O(δ) bias | langevin-discretization, wasserstein-distance | on sheet

## 1. Recurring problem types (templates)

**T1. Build or verify a junction tree from an elimination order.** (4.1, 4.2; also the midterm style)
1. Run elimination and record each S_i; fill edges = cliques of S_i. The reconstituted graph is chordal.
2. Maximal cliques are C_i = {i} ∪ S_i (with a PEO; drop the non-maximal ones).
3. Connect cliques by a max-weight spanning tree on |separators|, or by parent = the clique of min(C_i∖i).
4. Check running intersection node by node.
5. Cost = N·|X|^{max|C|} (exponent = tw + 1).
Standard instance: a cycle eliminated in order gives a fan → chain of N−2 triangles → O(N|X|³).

**T2. Max-product / MAP decoding on a tree.** (4.3)
1. Replace ∑ with max in the messages.
2. Max-marginal p_i^max ∝ φ_i ∏ M_{j→i} = max_{x_{−i}} p.
3. Unique argmaxes ⇒ concatenate them.
4. Ties ⇒ trace back from a root, conditioning each child on its parent's choice.
5. Counterexample template: p uniform on {00, 11}.

**T3. Variational / Bethe objective in closed form, then stationary equations.** (5.1, 5.2; also mean field on the sheet)
1. Write F_i, F_ij from log p.
2. Energy terms = E_q F, which need only q_i, q_ij.
3. Entropy: exact (MF) or Bethe ∑H_i − ∑I_ij. For Gaussians use H = ½ ln((2πe)^N|Σ|) and I = −½ ln(1−ρ²).
4. Differentiate (Lagrangian if on the simplex); substitute one equation into the other.
5. Algorithm = coordinate or fixed-point iteration (= BP / MF updates).
6. If p has zeros: reverse KL forces q to vanish there first, then maximize entropy on what's left.

**T4. Accept-reject constant / proposal design.** (5.3)
1. C⋆ = sup_x p̃(x)/q(x); take logs and optimize over t = x².
2. Case-split on where the max is (interior vs boundary B).
3. Acceptance = Z_p/C⋆; expected rounds = C⋆/Z_p.
4. Take the limit: if the proposal's tails are lighter than the target's, C⋆ → ∞ (use heavy tails such as Cauchy).
5. Related: IS variance (1/n)(∫p²f²/q − μ²); the best q puts mass where p|f| is large.

**T5. Gibbs / block Gibbs design.** (5.4)
1. Conditional = product of the cliques touching the node or block, normalized locally (no Z).
2. For ±1 Ising: σ(2(θ_i + ∑θ_ij x_j)).
3. Block = a tree; fold cross edges into node potentials.
4. Sample the tree exactly: upward sum-product, then top-down ancestral sampling.
5. Correctness: each block update leaves p invariant (it's a Gibbs/MH step with acceptance 1).

**T6. MCMC estimator variance via the spectrum.** (6.1; connects to the spectral bound on the sheet)
1. Stationary start ⇒ unbiased.
2. var = (‖f‖²/n)[1 + 2∑(1−k/n)ρ_k].
3. ρ_k = ⟨f, P^k f⟩_π/‖f‖²_π with f ⊥ 1.
4. |ρ_k| ≤ λ⋆^k ⇒ inflation factor (1+λ⋆)/(1−λ⋆); lazy chain ⇒ ρ_k ≥ 0 ⇒ never beats iid.
5. Thinning ⇒ replace λ⋆ with λ⋆^k.

**T7. Langevin change of variables / conditioning.** (6.2)
1. Substitute x = A^{1/2}y and check that the update is standard ULA in y.
2. ∇g = A^{1/2}∇f, ∇²g = A^{1/2}∇²f A^{1/2}.
3. Rate γ = 1 − 2αδ + β²δ² with α, β = extreme eigenvalues of ∇²g ⇒ ~κ² steps.
4. Best A = (∇²f)⁻¹ ⇒ κ = 1.

**T8. Bound W2 with a coupling; exact 1-D / Gaussian W2.** (6.3)
1. Any coupling gives an upper bound: independent gives Δμ² + σF² + σG²; a shift gives ‖b‖².
2. In 1-D the quantile coupling (same U) is optimal.
3. Gaussian: W2² = Δμ² + Δσ².
4. Empirical samples: sort (1-D) or Hungarian.
5. W2 also bounds |E g| differences for Lipschitz g.

**T9. Score matching for an exponential family.** (6.4)
1. s_θ = Dφᵀθ (Z drops out).
2. Expand ½E‖s⋆ − s_θ‖².
3. Integration by parts on the cross term ⇒ b = E[Δφ].
4. J quadratic ⇒ solve Mθ = −b.
5. Gaussian ⇒ moment matching = MLE.

**T10. Local vs global consistency of pseudo-marginals.** (5.6)
1. Check row and column sums (local).
2. For global, find an implied constraint that fails: union bound on disagreement events, or parity around the cycle.

## 2. Key tricks and definitions to know cold
- PEO ⇒ the maximal cliques are among C_i = {i} ∪ later neighbours; parent = clique of min(C_i∖i) gives a JT in O(N·D). [NOT on sheet]
- Cycle + sequential elimination = fan (node 1 joined to everything); JT = chain of N−2 triangles; cost O(N|X|³). [NOT]
- Max-marginal p_i^max ∝ φ_i∏M_{j→i} = max_{x_{−i}} p; per-node argmax is valid only without ties; otherwise trace back. [partly]
- Gaussian entropy ½ ln((2πe)^N|Σ|); E[xᵀAx] = tr(AΣ) (+ μᵀAμ); Gaussian MI = −½ ln(1−ρ²). [NOT]
- Reverse KL D(q‖p) = ∞ unless q = 0 wherever p = 0 (zero-forcing, mode-seeking). [partly: "mode-seeking" only]
- Accept-reject: C⋆ = sup p̃/q; the proposal needs heavier tails than the target. [partly]
- Exact tree sampling: upward messages + top-down ancestral sampling. [partly]
- Block Gibbs on a comb or tree: boundary spins become node fields. [partly]
- MCMC variance: lag-k autocovariance = ⟨f, P^k f⟩_π; var ≤ (var g/n)(1+λ⋆)/(1−λ⋆); lazy ⇒ ≥ iid. [NOT]
- Preconditioned ULA: ∇²g = A^{1/2}∇²f A^{1/2}; A = H⁻¹ ⇒ κ = 1. [NOT]
- 1-D W2 = quantile coupling; Gaussian W2² = Δμ² + Δσ²; inverse-CDF sampling F⁻¹(U) ~ F. [NOT]
- Exp-family score matching: s_θ = Dφᵀθ, J = ½θᵀE[DφDφᵀ]θ + θᵀE[Δφ] + C. [NOT]
- Ising ±1 Gibbs conditional; triangle pseudo-marginals; Gaussian SM = MLE. [on sheet]

## 3. Sheet additions (plain Unicode, grouped by section)

**S3 – Elimination / Junction trees**
- PEO 1..N ⇒ every maximal clique is some C_i = {i} ∪ {j ∈ N(i): j > i}; JT: parent of C_i = C_{π(i)}, π(i) = min(C_i∖i) (C_i∖i ⊆ C_{π(i)}; ℓ climbs to C_ℓ).
- N-cycle eliminated N, N−1, …, 2 → fan (1 adjacent to all); JT = chain {1,i,i+1}, N−2 nodes; O(N|X|³).
- Max-marginal p_i^max ∝ φ_i ∏M_{j→i} = max_{x_{−i}} p. Unique argmaxes ⇒ x̂ is the unique mode; ties (p(00) = p(11) = ½) ⇒ per-node choice can give p = 0 ⇒ trace back from the root: x̂_j ∈ argmax φ_jψ_{ij}(x̂_i, ·)∏_{k≠i}M_{k→j}.

**S3 – Variational / Bethe**
- Gaussian: H = ½ ln((2πe)^N|Σ|); E[xᵀAx] = tr(AΣ) + μᵀAμ; I(x_i; x_j) = −½ ln(1−ρ²). Gaussian Bethe stationary point: J_iiΣ_ii = 1 − ∑_j J_ijΣ_ij; Σ_ij = −J_ij(Σ_iiΣ_jj − Σ_ij²).
- Reverse KL zero-forcing: D(q‖p) < ∞ ⇒ q = 0 where p = 0 (p ∝ 1 − ∏x_i: MF puts some μ_k = 0 and the rest at ½; not unique).

**S4 – Sampling**
- A-R: C⋆ = sup p̃/q (optimize over t = x²); proposal tails must dominate (N(0,1) proposal for σ > 1: C⋆ → ∞; Cauchy is always finite).
- Tree exact sample: upward sum-product to the root, sample the root, then children ∝ φ_cψ_{pc}(y_p, ·)∏m_{k→c}. Block Gibbs (combs): neighbours in the other block → node field exp(θx_i∑x_j).
- MCMC estimator: var = (‖f‖²_π/n)[1 + 2∑(1−k/n)ρ_k], ρ_k = ⟨f, P^k f⟩_π/‖f‖²_π, |ρ_k| ≤ λ⋆^k ⇒ var ≤ (var g/n)(1+λ⋆)/(1−λ⋆); lazy ⇒ ρ_k ≥ 0 ⇒ ≥ iid; thinning by k: λ⋆ → λ⋆^k.
- Preconditioned ULA (V ~ N(0, A)) = ULA on g(y) = f(A^{1/2}y); ∇²g = A^{1/2}∇²f A^{1/2}; A = (∇²f)⁻¹ ⇒ κ = 1.
- 1-D W2² = ∫₀¹(F⁻¹(u) − G⁻¹(u))² du (same U, sorted matching); independent coupling ≤ Δμ² + σF² + σG²; Gaussians: W2² = Δμ² + Δσ².
- Exp-family score matching: s_θ = Dφᵀθ ⇒ J = ½θᵀE[DφDφᵀ]θ + θᵀE[Δφ] + C (quadratic, Z-free).
