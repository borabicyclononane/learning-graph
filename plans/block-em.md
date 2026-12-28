# Plan: BLOCK-EM paper (arXiv 2602.00767v2)

Scope id: `block-em`. Target: level 5, whole paper including appendices. Proposed area: `interpretability` (awaiting Aryan's approval; no concept files or area created yet).

## Proposed concepts (not approved yet) and levels after the 2026-12-27 diagnostic

- sparse-dictionary-features: 3 (his: overlap contaminates projections, regression / lasso analogy; prompted: 131k > 4096; missing: near-orthogonality + sparsity => small interference, encoder with threshold)
- emergent-misalignment-evaluation: not probed (LoRA setup, core vs final evaluation, judges, metrics)
- activation-shift-screening: 3 (his: size of shift is not importance, common-cause story; missing: signed pools, averaging)
- causal-steering-induce-repair: 2 (his: induction on the base model, mediation, joint sets; missing: repair on M_mis, controls, quality budget; conceded causation too early)
- one-sided-latent-penalty: 3 (unaided: ReLU hinge, base anchor, signs, lambda; missing: input-matched baseline, squared vs linear hinge, encoder instead of projection, which tokens)
- rerouting-and-activation-patching: 2 (his: gradient reaches layer 20 and upstream, rerun discovery on the new checkpoint, check hinge violations, small movements may be enough; missing: layers 21-32 get no gradient, downstream bypass, basis drift, patching)

## Route

1 foundations (A.1, B) . 2 finding latents (3.1, A.2-A.4) . 3 blocking loss (3.2, A.5) . 4 evidence (4, C-E) . 5 re-emergence (5, F) . 6 critique

## Covered

- 2026-12-27, superposition toy (2D, 3 concepts): needed the write/read/score setup spelled out, and two narrowing rounds (first put co-occurring concepts at 0 degrees). Then his: z1_hat = 1 + <d1,d2>, so 90 degrees, and opposite placement for exclusive concepts. Come back cold: which pairs may overlap and why (co-occurrence, not similarity of meaning); why sparsity makes collisions rare.

- 2026-12-28, SAE objective and threshold blind spot: got it (penalty 0 although h moves). Unaided: measure pre-ReLU scores on tokens where both models are off; move base h to the sub-threshold value; diagnosed low power himself. Told: pair by prompt instead of z-test/ANOVA. Asked next: higher-power intervention + control (repair direction, joint set, random-direction control).

## Toolkit (claim -> run -> outcomes decided in advance)

- Measure: read activations, no change; correlational. Compare two models as paired differences per prompt.
- Intervene: edit activations, watch behaviour; causal.

## Habits seen

- 2026-12-27: concedes a causal claim before asking which model it was tested on. Says his empirical ML experiment design is inexperienced: for each experiment, practise "claim -> run -> what each outcome would mean".

## Where it stopped

Diagnostic done (5 questions). Part 1 (A.1) did not land first time: asked for the motivation of SAEs, the contamination problem and superposition. Re-teaching from the 3-features-in-2D toy. Come back to: the sub-threshold check question (score -3 -> -0.5: penalty and gradient both zero).

## Requests

- 2026-12-27: his gap in experiment design is not knowing the field's standard building blocks. Name each standard experiment when it appears and keep a running toolkit.
