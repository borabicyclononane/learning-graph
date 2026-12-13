# System report: first full-learning session (6.7810, 2026-12-13)

## What the system is

There are three parts. The repo (`learning-graph`) holds the concept graph (one markdown file per concept, with edges in frontmatter), `areas.json` (status and exam dates), `state.json` (FSRS cards and logs, written only by the script), `plans/` (full-learning progress) and `sources/`. `tools/lg.py` is the scheduler: it builds queues, records results, enters concepts into review once they are learned, and manages the relearn queue. The skill (`socratic-tutor`) is the protocol that runs on top: modes (review, full learning, short lesson, ingest), how to ask, how to grade. `DESIGN.md` is the spec that both follow.

## What happened this session

Ingest worked well. Four lectures became 16 concepts plus one shared prerequisite (`conditional-independence`, in a new `probability` area). The proposal came first and you approved it, then a background subagent wrote the files while the diagnostic ran, so ingest cost almost nothing in session time. The graph validates and is pushed.

Full learning ran a 5-question diagnostic, a prerequisite sweep on conditional independence, then d-separation, Hammersley-Clifford, I-maps, the undirected minimal I-map and Markov properties, and moralization. Eight concepts moved up, mostly to 3. None reached 4, because 4 needs an unprompted re-test, and those are now listed in the plan file.

## Timing, first data

There are no message timestamps, so I stamped the workspace clock at each question and each answer. The data is small and two breaks got in, but it points one way:
- Recall-type items ran 2-5x over my estimate. Classifying the node types on an unblocked path took about 8 minutes against an expected 2. The d-separation drill took about 2.5 against 1.5. The answers were correct, but you rebuilt the rules from intuition each time.
- Proof and construction questions ran at or under estimate (moralization sufficiency took about 5 minutes against 6).
- The one fast answer was wrong: the first attempt at the marrying-parents question took under 2 minutes and conditioned on the wrong set.

So the bottleneck isn't understanding, it's fluency. That matches what you said about memorized facts you can't trust, and it's what the recall bundles are for.

## What worked

- Pretesting proof engines. Asking you to derive the Möbius identity, or to propose the minimal I-map test, before showing anything got fast, correct answers, and you said these were the most interesting.
- Pushing back on answers that looked correct. It exposed real gaps twice: a product whose set of factors depended on x, and the wrong conditioning set.
- Short lessons only where recall had actually failed (d-separation labels, I-map definitions).
- Diagrams for every graph question.

## What didn't

- Repair loops on a detail once you already had the idea (the pairwise to global set-level step). That's where the boredom came from.
- A question answerable by citing a theorem (5-cycle not chordal), followed straight away by a derivation of the same point.
- Mechanically alternating short and long questions, and labelling them. You corrected both.
- An ambiguous diagnostic question (the exponential family one).

## Changes proposed

### Skill (package attached in chat)

- Every graph question gets a drawing; questions must be self-contained.
- Time every question with a private expected time. Deviations either way are a signal. Balance the load by expected time, not by alternating.
- Recall bundles: 3-4 related term, definition or rule items in one message, framed a little creatively, as a new `recall` kind.
- Debrief at every transition: what went well, what to fix, habits. Habits are kept in the plan file and reflected back.
- Full learning:
  - a prerequisite sweep when cramming;
  - a cold check before any short lesson;
  - pretest proof engines;
  - cap repair loops when only a detail is missing;
  - level 4 needs fluency as well as correctness;
  - pacing across the scope, i.e. move on at 3 and keep a "come back to" list.
- Ingest: the contest-handout yardstick, plus multi-lecture proposals with a subagent writing the files.

### lg.py and DESIGN.md (branch `system-iteration-1`, not merged)

- `ask` stores the expected time; `pause` and `resume` handle breaks; `record` computes the elapsed time.
- Timing maps a fast pass to FSRS Easy and a slow pass to Hard.
- New `recall` kind. Its misses don't reset a card, and slow passes are tagged as fluency.
- `timing` report: per-concept median ratio, flagging concepts as fluent or as being re-derived.
- `record` on concepts that are still in full learning (no card yet) logs instead of erroring, so full learning and review share one log.

## Open questions and next ideas

- Concepts at level 3 have no card, so their unprompted re-tests are scheduled by hand from the "come back to" list. A short-interval re-test queue in `lg.py` for full learning would make this automatic. It isn't built yet; say if you want it.
- Coverage before the exam: lectures 1-4 are at about 56%, and the rest of the course isn't ingested. Next session should ingest the remaining lectures first, then work breadth-first, deepening only where exam weight is high.
- Exam-style material: past finals or psets would give real recognition problems, which are the closest thing to the exam. Worth ingesting as applications if you have them.
- Not yet tried: interleaving the confusable pair moralization vs chordalization, and faded worked examples for proofs.
