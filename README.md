# learning-graph

Aryan's concept graph and review state. Used by the `socratic-tutor` skill in claude.ai and Claude Code. The spec is in `DESIGN.md`.

- `concepts/`: one markdown file per concept, linked with `[[id]]` (opens in Obsidian)
- `areas.json`: courses and subjects, with status (active, maintenance, archived) and exam dates
- `state.json`: scheduling state, written only by `tools/lg.py`
- `plans/`: progress through full-learning scopes
- `sources/`: lecture notes, PDFs, codebases (submodules), textbook indexes

Setup: `pip install -r requirements.txt`, then `python tools/lg.py status`.
# learning-graph
