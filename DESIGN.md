# Learning graph: design

This is the spec for Aryan's learning and review system. The skill (`socratic-tutor`) and the script (`tools/lg.py`) both follow it. Change this file first, then the code.

## Goal

A long-running system for learning and reviewing across all subjects (classes, UROP, side topics) that needs as little discipline as possible. It is optional to use, so it only works if sessions stay worth doing: never grinding through things already known, never drowning in cold material that no longer matters.

## The concept graph

Each concept is one markdown file in `concepts/`. A concept is at the level of a subsection in an AoPS book: one theorem, algorithm or named trick, together with its derivation, its variants, how to recognise when it applies, and a set of applications. Smaller ideas inside a concept are listed in the file as facets. Facets are not scheduled separately.

There are three edge types, kept in each concept's frontmatter:

- `prereqs`: you need A to understand B. Drives placement, diagnosis and how review results spread.
- `confusable`: easily mixed up (max-product vs sum-product). Used for telling-apart questions.
- `shares_idea`: same trick or idea underneath (message passing on trees and dynamic programming). Used for transfer questions, and it is where cross-course links come from. Special-case relations go here too; there is deliberately no separate "special case of" edge, because it gives credit too freely.

The graph is shared across courses. A concept belongs to one or more areas (`areas:` in frontmatter), and general concepts from Aryan's maths background sit underneath course concepts as prerequisites.

Links are written as `[[concept-id]]`, so the repo opens in Obsidian with graph view and backlinks for free.

## Areas and status

Each area (a course, a project, a subject) has a status in `areas.json`:

- `active`: current classes, UROP, whatever is being crammed. Always first in a session.
- `maintenance`: worth keeping but not urgent. Comes after active material.
- `archived`: not cared about any more. Never scheduled unless asked.

An active area can carry an exam date. After that date it moves to maintenance automatically.

A concept can override its area's status (`status: archived` in frontmatter). If something new is being learned and one of its prerequisites is archived, that prerequisite comes back to maintenance and gets taught or refreshed first.

## Three ways of learning, plus review

- **Full learning.** The Socratic loop from Jane Street's skill, kept close to its original wording: diagnostic, one question at a time with no hints after it, narrowing questions on a miss and a direct explanation only after 2-3 failed attempts, short explanations (a few sentences, term by term when the math is new) only for genuinely new material, devil's-advocate pushback on a correct answer at least once per concept before its level goes up, strict level-ups, re-tests without warning every session (cramming included), and a final mixed assessment. For new material and for cramming. A re-test right after an explanation is practice and is not recorded as a pass. Under time pressure, coverage tiers decide depth (basic idea and vocabulary, or level 4; level 5 only if very useful; never half-covered, never dropped), and before an exam the final mixed assessment runs even if the scope is not finished. A concept counts as known, and enters the review schedule, only after full learning has taken it to level 4 at least once.

  Levels are set by how much help Aryan needed on the concept's engine (the key idea the argument turns on): 0 never heard of it; 1 knows the name and rough idea but cannot follow; 2 can follow and extend it when the engine is given; 3 the engine is his but a step needs a probe, a hint or a minor step given; 4 does it with no help (re-deriving is fine), defends it under pushback, and can use it as a step in a longer problem; 5 is level 4 plus fluency (recall at about the expected time, knows where it comes from and how it is used). A cold question in a later session is required to reach 5, and to reach 4 from a 2 or 3, because memory of the help makes same-session passes unreliable. Plan files record what is missing at levels 2-3 (e.g. "3 (hint: intersection proof)"), and the next move targets that piece instead of restarting: re-derive the given step cold (2 -> 3), a cold question and a find-the-flaw on the helped step plus pushback (3 -> 4), recall bundles, timed recognition and use inside bigger problems (4 -> 5). A failed cold re-test sets the level by the help needed to recover. The "basic idea and vocabulary" coverage tier is level 2.
- **Short lesson.** Aryan's teaching style: background and the problem being solved, the statement, "read it as", one small worked example computed explicitly, a boxed key result, a check question. Used only to bring back a concept that was fully learned before; new material goes to full learning. A short lesson plus a passed cold check (a few questions later or next session, never right after the lesson) counts as relearned.
- **Review.** Quick checks of known concepts. Light, fast, little explanation.
- **Ingest.** Turning source material into concepts (see below).

## Review sessions

### Choosing where to work

At the start of a review session, Claude runs `lg.py status`, reports the weakest active areas (lowest predicted recall, most overdue), and suggests one. Claude suggests rather than asks, because asking biases toward comfortable areas. Aryan can override.

The session then stays in one region of the graph and moves along edges. It does not jump between subjects. The start of a session is the moment the area can change.

### Question kinds

- **Core**: state it, derive the key step, a direct application. A miss means forgetting and updates the schedule.
- **Stretch**: far applications, edge cases, variants. A miss counts for little: it is logged and shapes what to ask next, but does not reset the schedule.
- **Recall**: pure terms, definitions and statements, asked a few related ones at a time. They keep facts fluent so that Aryan, who can rebuild most things from scratch, does not have to. A miss is logged (with a miss note) and does not reset the schedule; a slow pass is logged under the facet "fluency".
- **Recognition**: a problem that is quick once you see which tool applies. Not heavily disguised; it should not take long if the baseline understanding is solid. Recognition can draw on several concepts at once. A miss is logged against the concept's recognition facet and does not reset the schedule; a pass counts as a pass on the concept.

Questions lean toward using and recognising an idea over stating it. Pure memorisation questions are rare.

### Diagnostic before every new section

Before teaching any new section (a lecture, a unit), run a short diagnostic (3-6 questions, no teaching) to find what Aryan already knows, especially when he has met it in class. A request to "teach me" never skips this.

### Challenge band

Target about 80% success across a session. Track streaks:

- After a run of passes (about 4), make it a little harder: more stretch and recognition, further-out concepts in the same region, less-reviewed neighbours.
- After a run of misses (about 2-3), make it noticeably easier: core questions, prerequisites, recently learned material. Easing off is a bigger step than pushing on, so bad stretches recover quickly.

Difficulty goes up by moving outward in the same area, not by switching subjects.

### Misses lead to relearning

- First miss on a core question: one retry from a different angle, now or a few questions later.
- Missed again, or several misses in the same area: offer to relearn. Aryan chooses between a short lesson now (or full learning, if it has gone badly) and "not now", which adds it to the relearn queue.
- On a core miss, prerequisites get one quick probe each, but only those that are not already strong (predicted recall below about 0.85, or not checked in the last week). A prerequisite confirmed recently is not re-tested because something downstream failed.

### Relearn queue

`lg.py relearn` holds concepts waiting to be relearned. When it passes about 10 items, Claude says so, especially before ingesting new material. Options at that point: work through it, or archive items that no longer matter.

## Scheduling

Each concept stores a small FSRS state (stability, difficulty, last review). Predicted recall is computed lazily from these when a queue is built; nothing is recomputed in the background. There are no daily quotas: a session is an ordered queue and can stop at any point. Missed days do not pile up as a backlog; those concepts simply have lower predicted recall and rise in the queue.

How results update the schedule:

- Core pass: FSRS "Good". Core miss: FSRS "Again".
- Recognition pass: FSRS "Good". Recognition or stretch miss: logged only.
- Stretch pass: FSRS "Good" only if the concept was due (predicted recall below target), otherwise logged only. This stops easy wins from inflating intervals.
- Passing a concept gives each of its prerequisites a small stability boost (about 10%, only for prerequisites below 0.95 predicted recall, at most once per prerequisite per day so it cannot compound). Related edges get nothing.

### Response time

Claude privately estimates how long each question should take Aryan, before asking it, and records it with `lg.py ask <id> --expected <seconds>`. The estimate is not shown to him and questions are not labelled short or long. When he answers, `lg.py record` takes the elapsed time from the pending question (or from `--seconds` / `--expected`) and logs seconds, expected and their ratio. Breaks are excluded with `lg.py pause` and `lg.py resume`.

A deviation either way is a signal, related to but not the same as difficulty. On a pass, a ratio of at most 0.5 rates FSRS "Easy" and a ratio of at least 2 rates "Hard"; otherwise "Good". A miss is "Again" as before, whatever the time. A slow pass on something that should be recalled usually means he re-derived it: correct but not fluent. `lg.py timing` lists recent timed answers and the median ratio of each concept's passes, flagging "re-deriving / not fluent" (median at least 2) and "fluent" (at most 0.5). Fluency gaps are fixed with small bundles of recall questions, not with more derivations.

Results for concepts without a card (still in full learning) are logged with their timing but never touch FSRS, so full learning and review share one log.

Queue order inside a session: concepts in the chosen region (the area, plus concepts within two edges), active before maintenance, then by lowest predicted recall. Archived concepts never appear.

## Ingest

Ingest turns sources into proposed concepts. Ingest only proposes; Aryan approves the concepts and edges before they are written, because the shape of the graph is a teaching decision.

- Concepts are method-focused: each concept is a move you make in a problem (a technique, a proof engine, an algorithm), and the results it proves are its applications. Do not make a concept per theorem.
- Lecture PDFs: one lecture at a time. Propose concepts, edges into the existing graph (especially to general maths concepts already known), facets and source pointers (file and page).
- Topic lists with no notes (6.1810 style): use the list as the skeleton, map each topic to textbook sections or code, and build concepts from those.
- Codebases: concepts can point to code locations (file and function). This allows questions like "predict what this does without the lock" or "where does this behaviour happen".
- Textbooks: indexed by chapter, read on demand. Not ingested whole.

Heavy ingest runs in Claude Code, using one subagent per lecture or chapter.

## Storage

One private GitHub repo is the single source of truth.

- `concepts/*.md`: one file per concept (content and edges).
- `state.json`: scheduling state and logs, written only by `lg.py`.
- `areas.json`: areas, status, exam dates.
- `plans/<scope>.md`: progress through a full-learning scope (skill map, levels, misconceptions, where the last session stopped), so a 20-30 hour cram can span many chats.
- `sources/<area>/`: lecture PDFs and notes. Course codebases go in as git submodules. Large textbooks use Git LFS or stay outside the repo with only a chapter index committed.
- `tools/lg.py`: the scheduler.

Claude Code works in a local clone. Chat clones the repo at the start of a session (a shallow clone that skips `sources/` for review) and commits and pushes at the end. Only one session should write at a time.

## Cost

Sessions read `lg.py` output and only the concept files they need. Sources are opened only in learning and ingest. Scheduling arithmetic is done by the script, not by Claude.
