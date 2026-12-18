# psets123: problem inventory (pset1, pset2, pset3), recurring types, tricks, sheet additions

Sources: /home/claude/srctxt2/{06eb9483-pset-1_4,4350a38f-pset-2_6,6ea8316c-pset-3_2}.txt, plus PDF pages read for figures: pset1 p4 (Fig 1.4-1: edges 1-2, 1-3, 2-3, 2-4), p5 (P1.5 graphs), p7–8 (P1.7, P1.8 DAGs); pset2 p8 (backdoor figure); pset3 p7 (only the last P3.5 bullet). These are statements only; solution sketches below are mine (marked "CHECK" where the intended answer is ambiguous).

## Per-problem lines

### pset1
- pset1 P1.1(a)(i): 4-cycle, 8 support configs; show p invariant under (x1,x2,x3,x4)→(x4,x3,x2,x1) | map each support config: 0000↔0000, 1000↔0001, 1100↔0011, 1110↔0111, 1111↔1111, so the support set is closed ⇒ symmetry ⇒ second CI follows from first | hammersley-clifford, conditional-independence | on sheet (trivial)
- pset1 P1.1(a)(ii): show x1⊥x3 | (x2,x4) | for each (x2,x4) one of x1,x3 is deterministic: (0,0)⇒x3=0, (1,0)⇒x1=1, (0,1)⇒x1=0, (1,1)⇒x3=1; a constant is independent of everything | conditional-independence | missing: "a.s.-constant variable ⇒ CI holds trivially"
- pset1 P1.1(b): show no edge factorization φ12φ23φ34φ41 | zero-pattern contradiction: p(0010)=φ12(00)φ23(01)φ34(10)φ41(00)=0, but φ12(00),φ41(00)>0 from p(0000)>0, φ23(01)>0 from p(0011)>0, φ34(10)>0 from p(1110)>0 ⇒ product >0. HC needs p>0 | hammersley-clifford | partly: sheet says HC needs p>0; missing the proof move "every factor of a zero config appears in some positive config ⇒ contradiction"
- pset1 P1.2(a): global ⇒ local? | TRUE: N(α) separates α from V∖α∖N(α) | markov-properties-equivalence | on sheet
- pset1 P1.2(b): local ⇒ pairwise? | TRUE: β∉N(α); weak union moves V∖{α,β}∖N(α) into the conditioning set | markov-properties-equivalence, conditional-independence | on sheet
- pset1 P1.2(c): pairwise ⇒ local? | FALSE without positivity: x=y=z on an edgeless graph (pairwise holds since the third variable determines all; local says x⊥(y,z) unconditionally, fails) | markov-properties-equivalence | on sheet (counterexample listed for global; same one works)
- pset1 P1.3(a): draw dorm DAG | b→f, c→f, f→a, d→a, a→e, g→e | dag-factorization | on sheet
- pset1 P1.3(b): 7×7 unconditional independence table | d-sep with nothing observed: only colliders block. Independent pairs: all pairs among roots {b,c,d,g}, plus f⊥d, f⊥g, a⊥g; everything else (all of e's pairs, b-f, c-f, b-a, c-a, d-a, f-a) dependent | d-separation | on sheet
- pset1 P1.3(c): table conditional on a | a is a collider f→a←d and descendant of collider f ⇒ b,c,f,d become pairwise dependent (b-c opened via descendant a); a blocks chains to e ⇒ e⊥{b,c,d,f}|a; g⊥{b,c,d,f}|a (e unobserved collider); e–g dependent | d-separation, three-node-structures | on sheet
- pset1 P1.4(a)(i): list independent sets of Fig 1.4-1 (edges 12,13,23,24) | ∅,{1},{2},{3},{4},{1,4},{3,4} (7 sets) | — | on sheet (n/a)
- pset1 P1.4(a)(ii): independent-set constraint as MRF | same graph G, hard pairwise potential ψ_ij(I_i,I_j)=1−I_iI_j on every edge | clique-factorization-mrf | missing: "hard constraint ⇒ 0/1 pairwise potential 1−x_ix_j"
- pset1 P1.4(a)(iii): p_I with pairwise+singleton potentials | p_I ∝ ∏_i exp(λv_iI_i) ∏_{(i,j)∈E}(1−I_iI_j) | clique-factorization-mrf, exponential-family | missing (same line)
- pset1 P1.4(b)(i): list matchings | edges a=12,b=13,c=23,d=24: ∅,{12},{13},{23},{24},{13,24} (6) | — | n/a
- pset1 P1.4(b)(ii): matching constraint as MRF | variables on edges; graph = line graph L(G) (edges e~f iff share a vertex); ψ_ef=1−M_eM_f. "≤1 edge per vertex" is pairwise | clique-factorization-mrf | missing: "matching ⇒ MRF on line graph"
- pset1 P1.4(b)(iii): p_M | p_M ∝ ∏_e exp(λw_eM_e) ∏_{e~f}(1−M_eM_f) | clique-factorization-mrf | missing (same)
- pset1 P1.5(a): CI unique to Graph 1 (empty) among 6 graphs; match dataset | A⊥B|C (true only in empty graph: G4 has A⊥B but not given C); test via partial correlation ρ_AB|C=(ρ_AB−ρ_ACρ_BC)/√((1−ρ_AC²)(1−ρ_BC²)), pick smallest | imap-pmap, d-separation | missing: partial-correlation formula / "Gaussian CI ⇔ zero partial correlation ⇔ J_ij=0"(J part on sheet)
- pset1 P1.5(b): CI unique to Graph 2 (A–B, C isolated) among remaining | B⊥C (unconditional): G3,G4,G5 have B–C adjacent, G6 complete. (A⊥C|B fails: G5 also has it) | d-separation | on sheet
- pset1 P1.5(c): match the rest | G3 (A→B←C): A⊥C marginally; G4 (A→C←B): A⊥B marginally; G5 (A–B–C): A⊥C|B; G6: none (leftover) | d-separation, three-node-structures | on sheet
- pset1 P1.5(d): graphs I-equivalent to Graph 1 (empty) | only the empty DAG | imap-pmap | missing: I-equivalence rule (see sheet adds)
- pset1 P1.5(e): same for Graph 5 and Graph 6 | G5: A→B→C, C→B→A, A←B→C (not the collider). G6 (complete): all 6 complete DAGs (one per ordering) | imap-pmap, three-node-structures | missing: I-equivalence rule
- pset1 P1.6(a): zero-field Ising closed under conditioning? | FALSE: conditioning x_j=s turns θ_ijx_ix_j into a field θ_ijs·x_i (e.g. 2 nodes, condition x2=1 ⇒ p(x1)∝e^{θ12x1}) | exponential-family, clique-factorization-mrf | missing: "conditioning absorbs boundary edges into fields"
- pset1 P1.6(b): Ising with field closed under conditioning? | intended TRUE: p(x_V'|rest) ∝ exp(∑_{i∈V'}(θ_i+∑_{j∉V'}θ_ijx_j)x_i + ∑_{E(V')}θ_ijx_ix_j): Ising on the induced subgraph. CHECK: strictly, the new fields can cancel to 0 (θ1=1, θ12=−1, x2=1), so under the literal "some θ_i≠0" definition it can fail; state both | exponential-family | missing (same line)
- pset1 P1.7(a): DAG x→a←y, y→d, y→z, d→z: x⊥y|z? | only path x→a←y; collider a unobserved with no observed descendant ⇒ blocked ⇒ YES | d-separation | on sheet
- pset1 P1.7(b): G1 (4→5←6, 4→3→2→1←9←8←6, 4→7←6), max B with x1⊥x_B|x2 | 2 blocks the chain 3→2→1; 1←9←8←6 open; fork 6 reaches 5 and 7; 4 reached only via colliders 5/7 or through 2 ⇒ B={3,4} | d-separation | on sheet
- pset1 P1.7(c): G2 (1→4←3, 4→2 observed, 5→6←4, 6→7) | 2 is a descendant of collider 4 ⇒ opens 1–3; 1→4→6→7 open; 5 only via collider 6 (no observed descendant) ⇒ B={5} | d-separation | on sheet
- pset1 P1.8(a): DAG A→C←B, B→D, C→E←D, C→F, E→F, F→H←G; (i) B⊥G|A (ii) C⊥D|F (iii) C⊥D|A (iv) H⊥B|C,F | (i) T (collider H unobserved); (ii) F: fork C←B→D open; (iii) F (same fork); (iv) T: every path to H enters via F (observed chain) or G (dead end) | d-separation | on sheet
- pset1 P1.8(b): all DAGs I-equivalent to Fig 1.8-1 | immoralities A→C←B, C→E←D, F→H←G fixed; C→F, E→F forced (reversing creates new immorality or cycle); only B→D reversible ⇒ one other DAG (D→B) | imap-pmap | missing: I-equivalence rule + "edge reversible iff no new immorality/cycle"
- pset1 P1.8(c)(i): same skeleton necessary, not sufficient | necessary: non-adjacent i,j in G2 are d-separated by some set (e.g. parents of the later one) while G1 has a p with the edge dependent for all sets; not sufficient: chain vs collider | imap-pmap, d-separation | missing (I-equivalence)
- pset1 P1.8(c)(ii): I-equivalent ⇔ same skeleton + same immoralities | ⇒: immorality x→z←y: x,y separated by a set excluding z in one graph, every separator must contain z in the other. ⇐: d-separation status depends only on skeleton + colliders (Verma–Pearl) | d-separation, imap-pmap | missing (I-equivalence)

### pset2
- pset2 P2.1(a): causal DAG for S,W,O,D | S→W, O→W, S→D, W→D, O→D | do-operator-intervention | on sheet
- pset2 P2.1(b)(i): smoking raises death prob, average infant | p(D=1|do(S=1))>p(D=1|do(S=0)); S has no parents so = p(D=1|S=1)>p(D=1|S=0) | do-operator-intervention | on sheet
- pset2 P2.1(b)(ii): smoking raises low birth weight | p(W=ℓ|do(S=1))>p(W=ℓ|do(S=0)) (= conditional, S root) | do-operator-intervention | on sheet
- pset2 P2.1(b)(iii): low weight ⇒ higher mortality (observed) | p(D=1|W=ℓ)>p(D=1|W=h) (observational; do(W) would need adjusting for S,O) | adjustment-backdoor | on sheet
- pset2 P2.1(b)(iv): among low-weight infants, smoking lowers mortality | p(D=1|W=ℓ,S=1)<p(D=1|W=ℓ,S=0); explained by collider W opening S–O (a smoker's low-weight baby is less likely to have O) | three-node-structures, adjustment-backdoor | partly: sheet has "adjusting for collider opens path"; missing the birth-weight-paradox example
- pset2 P2.2(a): f_x(θ)=log|X|+log p(x;θ) is bounded by 2B and 2-Lipschitz | |⟨T,θ⟩|≤B (Cauchy–Schwarz) ⇒ log Z∈[log|X|−B, log|X|+B] ⇒ |f|≤2B; ∇f=T(x)−E_θT, norm ≤2, mean value theorem | exponential-family, score-function-identities | on sheet (∇log Z=E f)
- pset2 P2.2(b): fixed θ, deviation ≤2B√(2log(2/δ)/n) w.p. 1−δ | Hoeffding with range 4B, set RHS=δ (log|X| cancels in the centred sum) | finite-sample-curvature-argument | partly: Hoeffding named on sheet; missing exact form 2exp(−2t²/∑(b_i−a_i)²)
- pset2 P2.2(c): uniform over Θ_B, +4ε | union bound over ε-net Ψ (δ/|Ψ| each), then for any θ go to nearest ψ: empirical and population terms each move ≤2ε (Lipschitz; population via E|Y|≥|EY|) | finite-sample-curvature-argument | partly on sheet ("Covering (Prop 10.1)", net size); OK
- pset2 P2.2(d): D(p*‖p_θ̂) ≤ Õ(B√(d/n)) + min D | ERM excess-risk step: D(θ̂)−D(θ*) = E log p_θ* − E log p_θ̂ ≤ (Ê log p_θ*+u) − (Ê log p_θ̂ −u) ≤ 2u since θ̂ maximizes Ê; u from (c) with log|Ψ|=d log(3B/ε), ε=1/√n | kl-decomposition, finite-sample-curvature-argument | missing: "excess risk of ERM ≤ 2·sup_θ|Ê−E|"
- pset2 P2.2(e): k-sparse version, Õ(B√(k/n)) | Θ_{B,k} = union of C(d,k) k-dim balls ⇒ log net ≤ k log d + k log(3B/ε); better: k instead of d; worse: larger approximation term (min over a smaller set), and sparse MLE is nonconvex/combinatorial to compute | finite-sample-curvature-argument | missing: "union of C(d,k) subspaces ⇒ log net ≈ k log(dB/ε)"
- pset2 P2.3(a): MLE of a fully parametrized Markov chain over words | normalized counts: θ̂_1^x=N(x_1=x)/n, θ̂_{j−1,j}^{x,x'}=N(x_{j−1}=x,x_j=x')/N(x_{j−1}=x) | empirical-average-estimators | on sheet (DAG CPD by counting)
- pset2 P2.3(b): p̂(x2=E|x1=E) with no word starting EE | 0 (unseen transition, MLE overfits) | — | on sheet
- pset2 P2.3(c): posterior under Dir(1,…,1) priors | conjugacy: θ_1|D ~ Dir(1+N_1(x)); [θ_{j−1,j}]_x|D ~ Dir(1+N_{j−1,j}(x,x')) over x'; independent across rows | — | missing: Dirichlet–multinomial conjugacy
- pset2 P2.3(d): predictive p(x2=E|x1=E,D) | marginalize θ = posterior mean: (N_12(E,E)+1)/(N_1(E)+26) = 1/(N_1(E)+26) (Laplace smoothing) | — | missing: "posterior predictive = (n_x+α_x)/(n+∑α)"
- pset2 P2.4(a): zero-field Ising on chain 1–2–3: µ12=tanh θ12, µ13=µ12µ23 | sum out leaf x3: ∑_{x3}e^{θ23x2x3}=2cosh θ23 is independent of x2 ⇒ p(x1,x2)∝e^{θ12x1x2} ⇒ tanh. Edge variables y_e=x_ix_j are independent ±1 (bijection (x2,y12,y23)) ⇒ x1x3=y12y23 ⇒ product | exponential-family, leaf-peeling-induction | missing: "tree, no field: µ_ij=∏_{e on path} tanh θ_e"
- pset2 P2.4(b): MLE restricted to tree T matches µ̂_ij on edges | exponential family with statistics x_ix_j, (i,j)∈E ⇒ moment matching | moment-matching | on sheet
- pset2 P2.4(c): ML tree = MWST with weights |µ̂_ij| | Z=2^N∏_E cosh θ_e; per-edge LL contribution g(µ̂)=µ̂·atanh µ̂ − log cosh(atanh µ̂) = ln2 − H_b((1+µ̂)/2) + const, even and increasing in |µ̂| ⇒ only the ordering matters ⇒ Kruskal on |µ̂| | chow-liu, likelihood-as-mutual-information | partly: sheet has the I=ln2−H_b((1+|ρ|)/2) line; OK
- pset2 P2.4(d): same tree as Chow–Liu? | NOT necessarily: Chow–Liu uses empirical MI of the full pairwise empirical marginals (incl. nonzero empirical means), not a function of |µ̂_ij| alone; no contradiction since Chow–Liu projects onto all tree distributions while this family has zero field (a different family) | chow-liu | missing: "restricted family ⇒ different projection ⇒ can pick a different tree"
- pset2 P2.4(e): T̂=T0 ⇒ |µ_ij(θ̂)−µ_ij(θ0)|≤2ε | edges: exact match of µ̂ (≤ε); non-edge: |ab−a'b'|≤|a−a'||b|+|a'||b−b'|≤2ε using |µ|≤1 | — | on sheet (elementary)
- pset2 P2.4(f) (optional): T̂≠T0 ⇒ ≤10ε | a wrong tree can win only if the true weights are within 2ε (data processing |µ13|≤|µ23|, so |µ23|(1−|µ12|)≤2ε); propagate with the product rule | chow-liu | on sheet (data processing listed)
- pset2 P2.5(a): Chow–Liu tree from a 4×4 MI table | ignore diagonal (entropies); sort off-diagonal: 12 (.2845), 14 (.0822), 24 (.0726, cycle ⇒ skip), 23 (.0005) ⇒ edges {1-2, 1-4, 2-3} | chow-liu, mwst-exchange-argument | on sheet
- pset2 P2.5(b): implement Chow–Liu (computational) | empirical MI + Kruskal; more samples ⇒ stabler tree | chow-liu | on sheet
- pset2 P2.6(a): backdoor A ⇒ X_i⊥X_A|X_{π_i} | A has no descendants of i ⇒ A ⊆ non-descendants ⇒ local Markov | d-separation, adjustment-backdoor | on sheet
- pset2 P2.6(b): X_j⊥X_{π_i}|X_i,X_A | a path from π_i to j either passes through i as a non-collider (blocked by observed i) or, prefixed with the edge p→i, gives a backdoor path that A blocks | d-separation | on sheet (backdoor criterion)
- pset2 P2.6(c): A is an adjustment set | start from parent adjustment ∑_π p(x_j|x_i,x_π)p(x_π); insert x_a: =∑_π p(x_π)∑_a p(x_j|x_i,x_π,x_a)p(x_a|x_i,x_π); (b) drops x_π from the first factor, (a) drops x_i from the second ⇒ ∑_a p(x_j|x_i,x_a)p(x_a) | adjustment-backdoor | partly: missing the 3-line proof chain
- pset2 P2.6(d): which subsets of {X4,X5,X6} are backdoor sets (figure: X6→X1,X2,X3,Xj; X1,X2,X3→Xi; X3→X4←Xj; Xi→X5→Xj) | X5 and X4 are descendants of Xi (Xi→X5→Xj→X4) ⇒ excluded; backdoor Xi←X1←X6→Xj open unless X6 given; Xi←X3→X4←Xj already blocked ⇒ only {X6} | adjustment-backdoor | on sheet
- pset2 P2.7(a): canonical (max-clique) factor graph can be exponentially large | complement of a perfect matching on n=2m vertices (cocktail-party graph): a maximal clique picks one vertex from each non-edge pair ⇒ 2^{n/2} maximal cliques, c=√2 | clique-factorization-mrf | missing: "cocktail-party graph has 2^{n/2} max cliques"
- pset2 P2.7(b): poly-time test whether the factor graph is a tree | a chordless cycle ≥4 gives a factor-graph cycle; two max cliques sharing ≥2 vertices give a 4-cycle (v–C–w–C'–v), which happens iff there is an induced K̃4 (diamond). So: tree ⇔ connected, chordal, and no induced diamond; each test is polynomial | elimination-graph-chordality, junction-tree-construction | missing (niche)

### pset3
- pset3 P3.1(a)(i): Gaussian LDS complete-data LL in the form A+B ln σ+Cα+Dα²+(E+Fβ+Gβ²)/(2σ²) | expand squares: A=−(N+1)ln2π−½∑_{i=0}^N x_i², B=−(N+1), C=∑_{i≥1}x_ix_{i−1}, D=−½∑_{i≥1}x_{i−1}², E=−∑y_i², F=2∑y_ix_i, G=−∑x_i² | gaussian-elimination-schur | on sheet (routine)
- pset3 P3.1(a)(ii): full-data MLE | α̂=∑x_ix_{i−1}/∑x_{i−1}² (regression), β̂=∑y_ix_i/∑x_i², σ̂²=(1/(N+1))∑(y_i−β̂x_i)² | empirical-average-estimators | on sheet (calculus)
- pset3 P3.1(b)(i): E-step Q(θ;θ^t) | the LL is linear in x_i, x_i², x_ix_{i−1} ⇒ replace by ⟨x_i⟩, ⟨x_i²⟩, ⟨x_ix_{i−1}⟩ (from Gaussian forward–backward / Kalman smoother) | em-minorize-maximize, forward-backward-chains | on sheet ("linear in statistics ⇒ needs node/edge marginals")
- pset3 P3.1(b)(ii): M-step | same formulas with expected statistics: α=∑⟨x_ix_{i−1}⟩/∑_{i≥1}⟨x_{i−1}²⟩, β=∑y_i⟨x_i⟩/∑⟨x_i²⟩, σ²=(1/(N+1))∑(y_i²−2βy_i⟨x_i⟩+β²⟨x_i²⟩). NOTE ⟨x²⟩≠⟨x⟩² | em-minorize-maximize | missing: "use ⟨x²⟩, not ⟨x⟩², in the M-step"
- pset3 P3.2(a): moral graph over x1,x2,y conditioned on z | z_n has parents y_n, x2 ⇒ marry y_n–x2; then drop observed z ⇒ edges x1–y_n and x2–y_n for all n (K_{2,N}) | moralization, variable-elimination | on sheet
- pset3 P3.2(b): good order, reconstituted graph, O(N^αK^β) | eliminate y_1..y_N first (each has neighbours {x1,x2}: one fill edge x1–x2), then x2. Each y_n step: table over x1 (K) × x2 (N), sum over K ⇒ O(NK²); N of them ⇒ O(N²K²): α=β=2. Bad order: x1 first ⇒ clique on all y ⇒ K^N | variable-elimination, elimination-graph-chordality | partly: missing "with mixed alphabets the cost is the product of alphabet sizes in the clique (x2 has N values)"
- pset3 P3.2(c): context-specific independence: p(z|x1,c)=η(x1,c,z_c)λ(c,z) | for n≠c, p(z_n|y_n,c)=p(z_n|x2=c) does not depend on y_n ⇒ ∑_{y_n}p(y_n|x1)=1 drops out; η=∑_{y_c}p(y_c|x1)p(z_c|y_c,c) (O(K)), λ=∏_{n≠c}p_{z|x2}(z_n|c) (O(N)) | variable-elimination | missing: CSI factoring trick
- pset3 P3.2(d): p(x1,z) and O(N²+NK²) | p(x1,z)=p(x1)∑_c p_{x2}(c)η(x1,c,z_c)λ(c,z); λ for all c: O(N²); η for all (x1,c): O(NK²); sum over c for each x1: O(NK); normalize over x1 | variable-elimination | missing (same)
- pset3 P3.3(a): naive Bayes EM from a uniform init converges in one step | all classes identical ⇒ posterior q(c|x)=1/L ⇒ M-step θ_c=1/L, θ_{x_k|c}=p̂(x_k) (empirical marginal, same for all c); classes still identical ⇒ fixed point | em-minorize-maximize | missing: "symmetric init is an EM fixed point"
- pset3 P3.3(b): 2 classes, data half (0,0) half (1,1), init 1/2+ε ⇒ converges to truth | by symmetry θ_c stays 1/2 and θ_{1|1}=θ_{0|0}=a; E-step q(c=1|11)=a²/(a²+(1−a)²); M-step gives a⁺=a²/(a²+(1−a)²); a⁺>a ⇔ (2a−1)(a−1)<0, true on (1/2,1); monotone, bounded, fixed points 0,1/2,1 ⇒ a→1 | em-minorize-maximize | missing (1-D fixed-point-map analysis; general skill)
- pset3 P3.3(c): why the uniform init is bad | it implies x_1..x_K mutually independent and independent of c (an extra independence not in the model); EM preserves this symmetry, so it stalls at a symmetric stationary point; break symmetry with random init | em-minorize-maximize | missing (same as (a))
- pset3 P3.4(1): multinomial as an exponential family with reference category M | f_i=1{x=i}, i<M; θ_i=log(p_i/p_M); Z=1+∑_{i<M}e^{θ_i}; p_i=e^{θ_i}/Z | exponential-family | missing: "categorical: θ_i=log(p_i/p_M), Z=1+∑e^{θ_i}" (minimal form)
- pset3 P3.4(2): M-estimator formulation | θ̂=argmin −(1/N)∑log p(x_k;θ)=argmax θ^Tµ̂−log Z(θ) | estimating-equation-asymptotics, moment-matching | on sheet
- pset3 P3.4(3a): gradient ascent update | ∇=µ̂−E_θf ⇒ θ_i←θ_i+η(µ̂_i−e^{θ_i}/(1+∑_je^{θ_j})) | moment-matching | on sheet
- pset3 P3.4(3b): fixed points vs MLE | fixed point ⇔ p_i(θ*)=µ̂_i ⇔ θ*_i=log(µ̂_i/µ̂_M) = MLE = plug-in; concave ⇒ converges for small step (Hessian=Cov_θ(f)⪯I); a zero count ⇒ no finite fixed point (θ→−∞) | moment-matching | on sheet
- pset3 P3.5(1): geometric-mixture log-likelihood; why hard; complete-data NLL | ℓ=∑_n log∑_kθ_k(1−p_k)^{x_n−1}p_k (log of sum: no closed form, nonconcave); complete NLL=−∑_n∑_k z_nk[logθ_k+(x_n−1)log(1−p_k)+log p_k] | em-minorize-maximize | on sheet (GMM analog)
- pset3 P3.5(2): E-step responsibilities | q_ik=θ_k(1−p_k)^{x_i−1}p_k/∑_jθ_j(1−p_j)^{x_i−1}p_j; compute with log-sum-exp | em-minorize-maximize | on sheet
- pset3 P3.5(3): M-step | expected CLL ∑_i∑_k q_ik[…]; Lagrange ⇒ θ_k=(1/N)∑_iq_ik; ∂/∂p_k: ∑_iq_ik[1/p_k−(x_i−1)/(1−p_k)]=0 ⇒ p_k=∑_iq_ik/∑_iq_ikx_i (1/weighted mean) | em-minorize-maximize, lagrangian-derivation | missing: "geometric MLE p=1/mean (weighted)"
- pset3 P3.5(4): implement + experiments (computational, incl. p.7 bullet) | 10 samples: poor or unidentifiable; 1000 per component: accurate up to label permutation; p2=0.2 near p1=0.1: slower convergence, components merge or swap, local optima | em-minorize-maximize | n/a

## 1. Recurring problem types (templates)

**T1. "Does property P imply Q?" / "Show p is Markov but does not factor" (positivity counterexamples).** Instances: P1.1, P1.2, P1.6.
1. Try to prove the implication from separation / weak union / intersection.
2. If the proof needs intersection, suspect it fails without p>0; reach for x=y=z (deterministic copies) or a sparse-support distribution.
3. For "does not factor": write the zero config's factor product; show each factor is >0 because it appears in some positive config ⇒ contradiction.
4. For "closed under conditioning": plug in the fixed values and see which terms become fields/constants.

**T2. d-separation queries (tables, maximal B, true/false lists).** Instances: P1.3(b,c), P1.7, P1.8(a), P1.5(a–c), P2.6(a,b).
1. List the paths (ignore direction).
2. Mark each node on the path as chain/fork or collider.
3. Chain/fork: blocks iff observed. Collider: blocks unless it or a descendant is observed.
4. For "maximal B": BFS from the source along open paths; B = everything not reached (minus the conditioning set).
5. For tables: roots are mutually independent; observing a common child or descendant couples its ancestors.

**T3. I-equivalence / P-map enumeration.** Instances: P1.5(d,e), P1.8(b,c).
1. Find the skeleton and the immoralities (x→z←y with x,y non-adjacent).
2. Equivalent DAGs = same skeleton + same immoralities.
3. Enumerate by reversing edges that are not in an immorality, rejecting any reversal that creates a new immorality or a cycle (an edge C→F with C→E→F is forced).
4. Undirected equivalent exists iff there are no immoralities (chain/fork ↔ path; complete ↔ every complete DAG).

**T4. Encode a combinatorial problem as an MRF / Gibbs distribution.** Instances: P1.4, P2.7(a).
1. Variables = choice indicators (on vertices for independent sets, on edges for matchings).
2. Each pairwise conflict gets a hard potential 1−x_ix_j on the conflict graph (G itself, or the line graph).
3. Objective ⇒ singleton potentials exp(λ w_i x_i); λ→∞ concentrates on the argmax.
4. Max cliques of the conflict graph = factors; watch for exponentially many (cocktail-party graph).

**T5. Causal translation and adjustment sets.** Instances: P2.1, P2.6.
1. Draw the DAG from the story (arrows = direct causes).
2. "X causes Y" ⇒ p(y|do(x)) comparison; "observed among/with" ⇒ conditional. A root's do equals its conditional.
3. Backdoor: drop descendants of i; check every path with an arrow into i is blocked; colliders stay closed unless conditioned.
4. Paradoxes (low birth weight): conditioning on a collider/mediator opens a path.

**T6. ML / Bayesian estimation in a fully parametrized DAG.** Instances: P2.3, P3.1(a).
1. LL splits per CPD ⇒ each CPD = normalized counts (Gaussian ⇒ regression formulas).
2. Unseen events get MLE 0.
3. Dirichlet prior ⇒ posterior Dir(α+counts); prediction = posterior mean (counts+α)/(total+∑α).

**T7. Tree structure learning (Chow–Liu and variants).** Instances: P2.4, P2.5.
1. Weight = empirical MI (or any strictly increasing function of it within the family).
2. Kruskal: sort, add unless it makes a cycle, stop at N−1 edges; ignore diagonal entries (entropies).
3. Within a restricted family, compute the per-edge max-LL contribution; if it is monotone in some statistic (|µ̂|), the tree is the MWST on that statistic.
4. Error propagation for non-edges via products (|ab−a'b'| ≤ |a−a'|+|b−b'|).

**T8. EM derivation for a latent-variable model.** Instances: P3.1(b), P3.3, P3.5 (rec/GMM analogs on sheet).
1. Write the complete-data LL; note which statistics of the hidden variable it is linear in.
2. E-step: posterior/responsibilities (Bayes rule; chains ⇒ forward–backward; Gaussian ⇒ Kalman smoother) giving those expected statistics.
3. M-step: complete-data ML with soft counts (Lagrange for mixing weights ⇒ average responsibilities).
4. Dynamics questions: check symmetric fixed points (uniform init), then reduce to a 1-D map a⁺=f(a) and compare f(a) to a.

**T9. Elimination complexity for a structured model.** Instances: P3.2(a,b) (also P2.7(b)).
1. Moralize (marry co-parents of each observed child), then delete the observed nodes.
2. Choose an order: eliminate the many low-degree nodes first and never a hub early.
3. Draw the reconstituted graph = original + fill edges.
4. Cost per step = product of the alphabet sizes of the eliminated node and its current neighbours (heterogeneous alphabets!); sum over steps ⇒ O(N^αK^β).
5. With context-specific independence, factor out the y_n sums that become trivial (sum to 1).

**T10. Exp-family rewrite + moment matching / gradient fixed points.** Instances: P3.4, P2.4(b), P2.2(a).
1. Choose minimal statistics (reference category); θ = log-odds versus the reference.
2. ∇LL = µ̂ − E_θ f; Hessian = −Cov_θ f.
3. Fixed point ⇔ moment match ⇔ MLE; nonexistence when µ̂ is on the boundary.

**T11. Finite-sample uniform-convergence bound.** Instances: P2.2.
1. Bound the range and Lipschitz constant (use ∇log Z = E_θ f).
2. Hoeffding at fixed θ.
3. ε-net + union bound + Lipschitz to go uniform.
4. ERM excess risk ≤ 2·sup deviation; pick ε=1/√n; count the net (k-sparse: C(d,k) balls).

## 2. Key tricks / definitions to know cold

- Deterministic (a.s. constant) variable is independent of everything ⇒ CI trivially. [missing]
- HC needs p>0; zero-pattern contradiction for the 4-cycle. [HC on sheet; proof move missing]
- global ⇒ local ⇒ pairwise always; reverse needs positivity; x=y=z counterexample. [on sheet]
- Collider rule including descendants; maximal-B by reachability. [on sheet]
- I-equivalence: same skeleton + same immoralities (Verma–Pearl). [MISSING]
- Hard constraints as 0/1 potentials 1−x_ix_j; matchings live on the line graph. [missing]
- Conditioning an Ising model turns boundary couplings into fields (no-field family not closed). [missing]
- Gaussian CI ⇔ zero partial correlation ρ_XY|Z=(ρ_XY−ρ_XZρ_YZ)/√((1−ρ_XZ²)(1−ρ_YZ²)). [missing; J_ij=0 on sheet]
- do on a root = conditioning. [implicit on sheet]
- Backdoor proof: parent adjustment + (a) X_i⊥X_A|X_π + (b) X_j⊥X_π|X_i,X_A. [partial]
- ∇log Z = E_θ f ⇒ Lipschitz constant ≤ 2 sup‖f‖. [on sheet]
- ERM excess risk ≤ 2 sup|Ê−E|; Hoeffding 2exp(−2t²/∑(b−a)²). [missing]
- Dirichlet conjugacy + predictive (n+α)/(N+∑α). [MISSING]
- Zero-field Ising tree: µ_e=tanh θ_e, path correlation = product of tanh, Z=2^N∏cosh θ_e. [MISSING]
- Chow–Liu: only the MI ordering matters; a restricted family can choose a different tree. [partly]
- EM: linear in statistics ⇒ expected statistics (⟨x²⟩, not ⟨x⟩²). Symmetric init is a fixed point. [partly]
- Categorical exp family: θ_i=log(p_i/p_M), Z=1+∑e^{θ_i}. [missing]
- Mixed-alphabet elimination cost; context-specific independence. [missing]
- Factor graph of max cliques can have 2^{n/2} factors (cocktail party); it is a tree ⇔ chordal + no induced diamond. [missing, niche]
- Geometric MLE p = 1/mean (weighted by responsibilities in EM). [missing]

## 3. Sheet additions (plain Unicode, ~330 words)

**S1 (representation / causal)**
- **I-equivalence:** DAGs Markov-equivalent ⇔ same skeleton + same immoralities (x→z←y, x,y non-adjacent). Enumerate: reverse edges outside immoralities unless that makes a new immorality or a cycle. Chain/fork class {A→B→C, C→B→A, A←B→C}; collider is alone; complete graph: all N! orders.
- Positivity proofs: a.s.-constant variable ⇒ any CI holds. To show "no factorization": a zero-prob config whose every factor appears in some positive config ⇒ contradiction (4-cycle example).
- Hard constraints: ψ(x_i,x_j)=1−x_ix_j. Independent sets: MRF on G; matchings: MRF on the line graph; weight ⇒ φ_i=e^{λw_ix_i}.
- Conditioning an Ising model: θ_ijx_ix_j with x_j fixed ⇒ field θ_ijx_j on i (zero-field family not closed).
- Gaussian CI test: ρ_XY|Z=(ρ_XY−ρ_XZρ_YZ)/√((1−ρ_XZ²)(1−ρ_YZ²)).
- Collider paradox: among W=low, smoking looks protective (W is a common effect of S and O).

**S2 (learning)**
- **Dirichlet:** prior Dir(α), counts n ⇒ posterior Dir(α+n); predictive p(x|D)=(n_x+α_x)/(N+∑α); α≡1 = Laplace (unseen ⇒ 1/(N+|X|), not 0).
- **Zero-field Ising tree (±1):** y_e=x_ix_j independent, E y_e=tanh θ_e; µ_ij=∏_{e∈path}tanh θ_e; Z=2^N∏_E cosh θ_e; per-edge max LL = ln2−H_b((1+|µ̂|)/2) ⇒ MWST on |µ̂|. Can differ from Chow–Liu (which also fits the means).
- **Uniform bound:** |f|≤b, L-Lipschitz: Hoeffding 2exp(−2t²/∑(b_i−a_i)²) + union over net (3B/ε)^d + 2Lε. ERM: D(θ̂)−min D ≤ 2 sup|Ê−E| ⇒ Õ(B√(d/n)); k-sparse: log net ≈ k log(dB/ε) ⇒ Õ(B√(k/n)).
- Categorical exp family: θ_i=log(p_i/p_M), Z=1+∑_{i<M}e^{θ_i}; GD fixed point = MLE µ̂.
- EM extras: M-step uses ⟨x²⟩ (not ⟨x⟩²). Symmetric/uniform init ⇒ identical classes ⇒ fixed point θ_{x|c}=p̂(x): break symmetry. 2-class 1-D map a⁺=a²/(a²+(1−a)²)→1. Geometric p=∑q/∑qx.

**S3 (elimination)**
- Mixed alphabets: step cost = ∏ alphabet sizes over {i}∪S_i. Observed child: marry its parents, then delete it.
- Context-specific independence: if z_n⊥y_n | x2=c (n≠c), then ∑_{y_n}p(y_n|x1)=1 drops ⇒ p(z|x1,c)=η(x1,c,z_c)λ(c,z), O(N²+NK²).
