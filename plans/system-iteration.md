# System iteration log

Running notes on what helps Aryan learn; turned into skill / DESIGN.md edits at session end.

## 2026-12-13 (6.7810 final, session 1)

- Every graph question must come with a drawn graph (Aryan asked after Q1). -> skill rule.
- Granularity yardstick confirmed: a concept is a "contest-handout subsection" (e.g. Hammersley-Clifford: layered proof + applications). -> ingest.md wording.
- Prereqs feel shaky under cramming: full learning should do a prereq sweep first, not only probe prereqs after a miss. -> full-learning.md.
- Diagnostic question wording must be self-contained; Q5 (exp family) was confusing because the given form was already exponential. -> write questions so the task is unambiguous.
- Methods to trial: pretesting, self-explanation prompts, interleaving confusable pairs (moralization vs chordalization), faded worked examples for proofs.
- Check rule-label recall separately from content: Aryan knew d-separation content but not C1/C2 names; a short lesson was partly unnecessary. Before a lesson, ask a cold classification question.
- Pretesting on proof engines works well for him (Mobius identity derived unprompted). Lead proof concepts with 'derive this lemma' before showing the proof.
- Pushback on a correct-looking answer exposed a real gap twice (x-dependent product; wrong conditioning set). Keep doing it.
- Boredom signal (2026-12-13, ~20:09 UTC) after a long proof-repair loop on pairwise=>global. Fix: when he has the idea and only a detail is missing, close it out after one probe instead of 2-3 Socratic rounds; switch to fast mixed recognition rounds when engagement drops.
- Response time as a signal: no message timestamps visible, but the workspace clock works. Stamp `date -u` at the start and end of each turn; latency = next start - previous end. Proposed: lg.py record --seconds, mapping fast pass -> FSRS Easy, slow pass -> Hard; use latency in the challenge band too.
- Refinement (Aryan): the target is a *mix* of short and long questions, not all-short. Too many long ones in a row is also bad (he slows down on hard material). So: tag each question short (~1 min) or long (~5+ min) when asking; aim for roughly 2 short per long, never 3 long in a row; judge latency relative to the question's expected length, not in absolute terms.
- Correction (Aryan): don't alternate short/long mechanically and don't label questions. Privately estimate how long each question *should* take him; a big deviation either way is its own signal (related to but not the same as easy/hard). Log expected vs actual.
- Question design: avoid questions answerable by citing a named theorem (R1 "5-cycle not chordal => no directed P-map" tested recall, not understanding). Ask for the mechanism the theorem packages.
- Aryan prefers the "derive the lemma / build the construction" questions (Mobius identity, minimal I-map test). The earlier boredom came from the repair loop, not from proof questions as such. Don't follow a recall question with a derivation of the same fact right away; once he has shown understanding, move on and test it later from a new angle.
- Aryan wants a short feedback note on the previous block when switching activity type (e.g. proof work -> drill): what went well, what to fix, open to chatting about it. -> add "block debrief" at transitions.
- Rule-fluency drills (one small DAG, 3 conditioning sets) are short and well received; use them to fix "knows the idea, re-derives the rule under load".
- Repair loops: Aryan wants them kept (they test solid ground / fluency). Middle ground adopted: full 2-3 step loop by default, close early only when timing shows a stall on a detail. Don't drill what he already knows; keep interesting new material flowing.

## 2026-12-13 (ingest lec05-23, recitations, midterm quiz)

- Aryan: concepts were too result-focused; wants method-focused concepts (each concept = a move/technique; results become applications). Restructured 49 drafted result-concepts into 42 method/algorithm concepts. -> DESIGN.md Ingest rule added; propose same line in skill references/ingest.md.
- quiz1-2025 is the MIDTERM; the final is cumulative. Don't treat midterm coverage as exam scope.
- Aryan (strong): ALWAYS run a diagnostic before teaching any new section, especially when he already has context from the class. I skipped it after he asked to be "taught properly" and jumped into a lesson; he flagged this as bad. -> full-learning.md: per-section diagnostic is mandatory, not just per-scope; "teach me" never skips it.
- Aryan (2026-12-17): stay Socratic; anything taught must be taught well; never half-cover. Tiers per concept: vocab/basic idea (ok) or level 4 (goal), level 5 only if very useful; dropping entirely is very bad. He is very good at using what he knows. -> skill rule proposed (coverage tiers).
- Aryan (2026-12-17, exam next day): every question should test understanding; skip computational questions unless they build understanding; he deliberately skips routine computation he can do (don't call it a habit/penalize). Once he knows something, it gets only a quick check later. -> propose skill rule.
- 2026-12-18 post-exam: HMM/Baum-Welch (forward-backward + EM) was a full final problem and was only covered as a 2-line pointer. Lesson for exam prep: weight topics by "appears as a worked example in lecture/recitation/pset" (Baum-Welch was in lec11 + rec06 + pset), not only by practice-final frequency; when a topic is a composition of two known engines (EM + sum-product on a chain), still run one full worked instance. Also: drill sign/convention checks (ULA drift direction) and complexity counts with a one-line sanity check.

## 2026-12-18 (post-exam review of the 6.7810 cram)

- What worked: introducing new material Socratically, slowly and term by term (Langevin/Tweedie block -> P2 ~18/20); deriving the engine lemma before seeing the proof.
- What failed: pushback on correct answers and pushing to level 4 (recall, unprompted re-tests). 6 logged passes came within 30 min of an explanation of the same concept; zero recall questions; the Dec 13 "come back to" re-tests never ran (wrong-conditioning-set habit -> P3 slip); no pushback in the cram (ULA sign, P2); no final mixed assessment.
- Change (Aryan: simpler is better; revert to Jane Street's rules instead of adding new ones): full-learning teaching loop and evaluation restored to JS wording. Removed the early-close-on-timing-stall exception (2-3 failed attempts is the cap); short explanations only for genuinely new material, term by term for new math; no hints inside a question (earned by a miss); devil's-advocate pushback at least once per concept before a level-up; a re-test right after an explanation is practice, not a pass; unwarned re-tests every session including cramming; deleted "Pacing across the scope" (coverage tiers handle time pressure); final mixed assessment before an exam even if the scope is unfinished; short lesson is revival-only. Same edits in DESIGN.md.
- Levels redefined (Aryan): a level is set by how much help he needed on the engine. 1 knows the name/rough idea, 2 follows when the engine is given ("followed"), 3 engine his but a step needed help ("nudged"), 4 independent (re-derivation fine) + defends under pushback = usable inside longer problems, 5 = 4 + fluency (moved from 4). Cold question required to reach 5, and to reach 4 from 2/3 (memory of help contaminates same-session passes); unaided-and-defended at first contact can go straight to 4. Plan files note the missing piece at 2-3; strategy map per level step. Prompted by: many 6.7810 "3"s ranged from near-4 (three-node structures, mean field) to really 2 (EM, MLE asymptotics, sum-product, junction tree, IV); EM, a "followed" concept, was the worst exam problem.
- Short-lesson revival check now asked cold (a few questions later or next session), since a pass right after the lesson is practice, not a check.
