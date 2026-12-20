# Review brief (Opus pass over the written concepts)

You are reviewing concept files in /home/claude/learning-graph/concepts/ for one group of areas. Read first: DESIGN.md, concepts/spectral-contraction.md and concepts/coupling-method.md (the quality bar), plans/ingest-pde/WRITE.md (what writers were told), plans/ingest-pde/DECISIONS.md (incl. the final Correction section), and the "Target levels" + "Level policy" sections at the end of plans/pde-curriculum.md.

For each concept in your group, check:
1. **Math correctness.** Every statement, formula, constant, sign, index and worked example. Re-derive anything nontrivial yourself. This is the main job.
2. **Method focus and structure.** A move, not a theorem; Statement opens with "The move:", has a boxed key result and "Read it as"; Why it works is step by step; Recognition and Applications are real; Facets listed; `## Miss notes` present (never edit existing miss notes).
3. **Depth matches the target** in pde-curriculum.md (level-5 concepts need full derivations and recall-ready statements; level-2 concepts need a "Builds on:" line and prereq edges to their base).
4. **Provenance honesty.** Claims attributed to a course source must be in it: spot-check pointers against the local file (pdftotext -layout -f N -l N), most of all for anything that looks off and for files written in the second (Sonnet) pass. Content not in a local source must carry "(taught directly)", "(from paper: ...)", or "(optional depth: ...)". Mislabels get fixed.
5. **Edges.** prereqs/confusable/shares_idea make sense, point to existing ids, and the plan's cross-course bridges are present where relevant.

Fix clear errors in place (math, labels, broken or wrong edges, missing sections). Keep the source's notation; never delete content that is correct; never touch `## Miss notes` or state.json/areas.json. Only edit files in your group. Do not commit.

Write a short report to plans/ingest-pde/review/<group>.md: per concept one line (ok / fixed: what / needs Aryan: what). Then run `python3 tools/lg.py validate`. Reply with only: number reviewed, number fixed, the "needs Aryan" items (one line each), validation status. Be thorough on math, economical elsewhere.
