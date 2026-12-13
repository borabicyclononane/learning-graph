#!/usr/bin/env python3
"""lg.py: scheduler for the learning graph (see DESIGN.md, which is the spec).

Files (repo root = nearest ancestor of cwd holding areas.json or concepts/,
or --repo PATH):
  concepts/*.md   one concept per file, edges in frontmatter (files starting
                  with "_" are ignored)
  areas.json      {"areas": {id: {"status", "exam", "title"}}}
  state.json      {"cards", "log", "relearn", "prereq_checks", "pending"};
                  written only by this script

Global flags (anywhere on the command line):
  --repo PATH     repo root
  --now ISO       pretend the current time is ISO (default: UTC now)

Commands:
  status [--json]                      per-area recall summary + suggested area
  queue --area A [--n 15] [--hops 2] [--json]
                                       ordered review queue for one region
  ask ID --expected SECONDS [--kind K] [--label TEXT]
                                       start timing a question (one pending)
  pause / resume                       stop / restart the clock on the pending
                                       question (breaks)
  record ID --kind core|stretch|recognition|recall --result pass|fail
         [--facet F] [--note TEXT] [--seconds S] [--expected E]
                                       apply a result; timing comes from the
                                       pending question if not given
  timing [--area A] [--n 20]           recent timed answers + per-concept
                                       median time ratio (fluency)
  checked ID                           a prerequisite probe passed
  learned ID [--level 4]               full learning reached level >= 4
  relearn add ID [--reason TEXT] | list | done ID | drop ID
  area set ID --status S [--exam DATE|none] [--title T]
  area list
  prereqs ID [--depth 3] [--json]      prerequisite tree with recall
  archive ID / unarchive ID            concept-level status override
  validate                             check links, ids, areas, cards
  new ID --title T --area A [--area B] create a concept from the template

Requires the `fsrs` package (pip install fsrs).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
import tempfile
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

try:
    from fsrs import Card, Rating, Scheduler
except ImportError:  # pragma: no cover
    print("lg.py needs the fsrs package: run `pip install fsrs`", file=sys.stderr)
    sys.exit(1)

DESIRED_RETENTION = 0.9
WEAK = 0.85            # below this a prereq is "weak" / gets probed
BOOST_BELOW = 0.95     # prereqs below this recall get a stability boost
BOOST = 1.10
CHECK_FRESH_DAYS = 7
RELEARN_WARN = 10
FAST_RATIO = 0.5       # answered in <= half the expected time: FSRS Easy on a pass
SLOW_RATIO = 2.0       # answered in >= twice the expected time: FSRS Hard on a pass
KINDS = ("core", "stretch", "recognition", "recall")
STATUS_RANK = {"active": 0, "maintenance": 1, "archived": 2}
EDGE_KEYS = ("prereqs", "confusable", "shares_idea")

SCHEDULER = Scheduler(desired_retention=DESIRED_RETENTION, learning_steps=(),
                      relearning_steps=(), enable_fuzzing=False)


class LGError(Exception):
    pass


# --------------------------------------------------------------------------
# Frontmatter
# --------------------------------------------------------------------------

def _clean_item(s: str) -> str:
    s = s.strip()
    if len(s) >= 2 and s[0] == s[-1] and s[0] in "'\"":
        s = s[1:-1].strip()
    # "[[concept-id]]" -> concept-id (also tolerates stray brackets)
    s = s.strip("[]").strip()
    if len(s) >= 2 and s[0] == s[-1] and s[0] in "'\"":
        s = s[1:-1].strip()
    return s


def _split_list(inner: str) -> list[str]:
    items, cur, quote = [], "", None
    for ch in inner:
        if quote:
            cur += ch
            if ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
            cur += ch
        elif ch == ",":
            items.append(cur)
            cur = ""
        else:
            cur += ch
    items.append(cur)
    return [c for c in (_clean_item(i) for i in items) if c]


def parse_value(raw: str):
    v = raw.strip()
    if v.startswith("[") and v.endswith("]"):
        return _split_list(v[1:-1])
    if len(v) >= 2 and v[0] == v[-1] and v[0] in "'\"":
        return v[1:-1]
    return v


def split_frontmatter(text: str):
    """Return (frontmatter_lines, body_text, (start, end) line idx) or (None, text, None)."""
    lines = text.splitlines()
    if not lines or lines[0].strip() != "---":
        return None, text, None
    for i in range(1, len(lines)):
        if lines[i].strip() == "---":
            return lines[1:i], "\n".join(lines[i + 1:]), (0, i)
    return None, text, None


def parse_frontmatter(text: str) -> dict:
    fm_lines, _, _ = split_frontmatter(text)
    out: dict = {}
    if fm_lines is None:
        return out
    key = None
    for line in fm_lines:
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        m = re.match(r"^([A-Za-z_][\w-]*)\s*:\s*(.*)$", line)
        if m:
            key, val = m.group(1), m.group(2)
            out[key] = parse_value(val) if val.strip() else []
            continue
        m = re.match(r"^\s*-\s+(.*)$", line)  # block list item under key
        if m and key is not None:
            if not isinstance(out.get(key), list):
                out[key] = []
            item = _clean_item(m.group(1))
            if item:
                out[key].append(item)
    return out


def as_list(v) -> list[str]:
    if v is None or v == "":
        return []
    if isinstance(v, list):
        return v
    return [_clean_item(v)] if _clean_item(v) else []


# --------------------------------------------------------------------------
# Repo, concepts, areas, state
# --------------------------------------------------------------------------

def find_repo(explicit: str | None) -> Path:
    if explicit:
        p = Path(explicit).resolve()
        if not p.is_dir():
            raise LGError(f"--repo {explicit} is not a directory")
        return p
    p = Path.cwd().resolve()
    for d in [p, *p.parents]:
        if (d / "areas.json").exists() or (d / "concepts").is_dir():
            return d
    raise LGError("no repo found (no areas.json or concepts/ above cwd); use --repo")


def atomic_write_json(path: Path, data) -> None:
    text = json.dumps(data, indent=2, sort_keys=True, ensure_ascii=False) + "\n"
    atomic_write_text(path, text)


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            f.write(text)
        if path.exists():  # mkstemp makes 0600 files; keep the old mode or use umask
            mode = path.stat().st_mode & 0o777
        else:
            umask = os.umask(0)
            os.umask(umask)
            mode = 0o666 & ~umask
        os.chmod(tmp, mode)
        os.replace(tmp, path)
    except BaseException:
        if os.path.exists(tmp):
            os.unlink(tmp)
        raise


class Concept:
    def __init__(self, cid, path, fm, body):
        self.id = cid
        self.path = path
        self.fm = fm
        self.body = body
        self.title = fm.get("title") if isinstance(fm.get("title"), str) else cid
        self.areas = as_list(fm.get("areas"))
        self.edges = {k: as_list(fm.get(k)) for k in EDGE_KEYS}
        st = fm.get("status")
        self.status_override = st.strip() if isinstance(st, str) and st.strip() else None


class Repo:
    def __init__(self, root: Path, now: datetime):
        self.root = root
        self.now = now
        self.concepts: dict[str, Concept] = {}
        self.duplicates: list[tuple[str, Path, Path]] = []
        self._load_concepts()
        self.areas = self._load_areas()
        self.state = self._load_state()

    # ---- loading
    def _load_concepts(self):
        cdir = self.root / "concepts"
        if not cdir.is_dir():
            return
        for path in sorted(cdir.glob("*.md")):
            if path.name.startswith("_"):
                continue
            text = path.read_text(encoding="utf-8")
            fm = parse_frontmatter(text)
            _, body, _ = split_frontmatter(text)
            cid = fm.get("id") if isinstance(fm.get("id"), str) and fm.get("id") else path.stem
            if cid in self.concepts:
                self.duplicates.append((cid, self.concepts[cid].path, path))
                continue
            self.concepts[cid] = Concept(cid, path, fm, body)

    def _load_areas(self) -> dict:
        path = self.root / "areas.json"
        data = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
        data.setdefault("areas", {})
        changed = not path.exists()
        today = self.now.date()
        for aid, a in data["areas"].items():
            a.setdefault("status", "maintenance")
            a.setdefault("exam", None)
            a.setdefault("title", aid)
            if a["status"] == "active" and a.get("exam"):
                try:
                    exam = date.fromisoformat(a["exam"])
                except ValueError:
                    continue
                if today > exam:
                    a["status"] = "maintenance"
                    changed = True
                    print(f"notice: exam for {aid} ({exam}) has passed; {aid} moved to maintenance")
        self.areas_path = path
        if changed:
            atomic_write_json(path, data)
        return data

    def _load_state(self) -> dict:
        path = self.root / "state.json"
        data = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
        for k, default in (("cards", {}), ("log", []), ("relearn", []), ("prereq_checks", {}),
                           ("pending", None)):
            data.setdefault(k, default)
        self.state_path = path
        if not path.exists():
            atomic_write_json(path, data)
        return data

    def save_state(self):
        atomic_write_json(self.state_path, self.state)

    def save_areas(self):
        atomic_write_json(self.areas_path, self.areas)

    # ---- lookups
    def concept(self, cid: str) -> Concept:
        if cid not in self.concepts:
            raise LGError(f"unknown concept: {cid}")
        return self.concepts[cid]

    def area_status(self, aid: str) -> str:
        a = self.areas["areas"].get(aid)
        return a["status"] if a else "maintenance"

    def status(self, cid: str) -> str:
        c = self.concepts.get(cid)
        if c is None:
            return "maintenance"
        if c.status_override in STATUS_RANK:
            return c.status_override
        if not c.areas:
            return "maintenance"
        return min((self.area_status(a) for a in c.areas), key=STATUS_RANK.__getitem__)

    def card(self, cid: str) -> Card | None:
        d = self.state["cards"].get(cid)
        return Card.from_dict(d) if d else None

    def put_card(self, cid: str, card: Card):
        self.state["cards"][cid] = card.to_dict()

    def recall(self, cid: str) -> float | None:
        card = self.card(cid)
        if card is None:
            return None
        if card.last_review is None:
            return 0.0
        return SCHEDULER.get_card_retrievability(card, self.now)

    def days_since(self, cid: str) -> float | None:
        card = self.card(cid)
        if card is None or card.last_review is None:
            return None
        return (self.now - card.last_review).total_seconds() / 86400

    def in_relearn(self, cid: str) -> bool:
        return any(e["concept"] == cid for e in self.state["relearn"])

    def neighbours(self, cid: str) -> set[str]:
        """Undirected neighbours over all edge types (existing concepts only)."""
        out = set()
        c = self.concepts.get(cid)
        if c:
            for k in EDGE_KEYS:
                out.update(c.edges[k])
        for other in self.concepts.values():
            if any(cid in other.edges[k] for k in EDGE_KEYS):
                out.add(other.id)
        out.discard(cid)
        return {x for x in out if x in self.concepts}

    def log(self, cid, kind, result, facet=None, note=None, timing=None):
        entry = {"ts": iso(self.now), "concept": cid, "kind": kind,
                 "result": result, "facet": facet, "note": note}
        if timing:
            entry.update(timing)
        self.state["log"].append(entry)

    def review(self, cid: str, rating: Rating) -> Card:
        card = self.card(cid) or Card()
        card, _ = SCHEDULER.review_card(card, rating, self.now)
        self.put_card(cid, card)
        return card

    def boost_prereqs(self, cid: str) -> list[str]:
        # At most one boost per prereq per 24h, so several downstream passes in one
        # sitting do not compound (1.1^k) and inflate a prereq's interval.
        boosted = []
        last = self.state.setdefault("boosts", {})
        for p in self.concepts[cid].edges["prereqs"]:
            r = self.recall(p)
            prev = last.get(p)
            if prev and (self.now - parse_now(prev)).total_seconds() < 86400:
                continue
            if r is not None and r < BOOST_BELOW:
                card = self.card(p)
                card.stability *= BOOST
                self.put_card(p, card)
                last[p] = iso(self.now)
                boosted.append(p)
        return boosted

    def relearn_warn(self):
        n = len(self.state["relearn"])
        if n > RELEARN_WARN:
            print(f"warning: relearn queue has {n} items (> {RELEARN_WARN}); work through it or archive some")


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------

def iso(dt: datetime) -> str:
    return dt.astimezone(timezone.utc).isoformat()


def parse_now(s: str | None) -> datetime:
    if not s:
        return datetime.now(timezone.utc)
    s = s.strip()
    if s.endswith(("Z", "z")):  # fromisoformat accepts "Z" only from 3.11
        s = s[:-1] + "+00:00"
    dt = datetime.fromisoformat(s)
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt.astimezone(timezone.utc)


def fmt_r(r):
    return "-" if r is None else f"{r:.2f}"


def card_line(repo: Repo, cid: str) -> str:
    card = repo.card(cid)
    if card is None:
        return f"{cid}: not learned"
    return (f"{cid}: recall {fmt_r(repo.recall(cid))}, stability {card.stability:.1f}d, "
            f"due {card.due.date().isoformat()}")


def emit_json(obj):
    print(json.dumps(obj, indent=2, sort_keys=True))


# --------------------------------------------------------------------------
# Commands
# --------------------------------------------------------------------------

def area_summary(repo: Repo, aid: str) -> dict:
    members = [c.id for c in repo.concepts.values()
               if aid in c.areas and repo.status(c.id) != "archived"]
    recalls = [repo.recall(c) for c in members if repo.card(c) is not None]
    a = repo.areas["areas"].get(aid, {})
    return {
        "area": aid, "status": a.get("status", "maintenance"), "exam": a.get("exam"),
        "known": len(recalls), "not_learned": len(members) - len(recalls),
        "mean_recall": (sum(recalls) / len(recalls)) if recalls else None,
        "below_0.85": sum(1 for r in recalls if r < WEAK),
    }


def cmd_status(repo: Repo, args):
    rows = [area_summary(repo, aid) for aid, a in repo.areas["areas"].items()
            if a["status"] != "archived"]
    rows.sort(key=lambda r: (STATUS_RANK[r["status"]], r["mean_recall"] is None,
                             r["mean_recall"] or 0.0, r["area"]))
    suggested = None
    for tier in ("active", "maintenance"):
        cands = [r for r in rows if r["status"] == tier and r["mean_recall"] is not None]
        if cands:
            suggested = min(cands, key=lambda r: r["mean_recall"])["area"]
            break
    nrel = len(repo.state["relearn"])
    if args.json:
        emit_json({"areas": rows, "suggested": suggested, "relearn": nrel})
        return 0
    for r in rows:
        print(f"{r['area']}: {r['status']}, exam {r['exam'] or '-'}, known {r['known']}, "
              f"not learned {r['not_learned']}, mean recall {fmt_r(r['mean_recall'])}, "
              f"below 0.85: {r['below_0.85']}")
    print(f"suggested area: {suggested or '-'}")
    print(f"relearn queue: {nrel}")
    repo.relearn_warn()
    return 0


def region(repo: Repo, area: str, hops: int) -> set[str]:
    seeds = {c.id for c in repo.concepts.values() if area in c.areas}
    seen, frontier = set(seeds), set(seeds)
    for _ in range(hops):
        nxt = set()
        for cid in frontier:
            nxt |= repo.neighbours(cid) - seen
        seen |= nxt
        frontier = nxt
    return seen


def cmd_queue(repo: Repo, args):
    if args.area not in repo.areas["areas"] and not any(args.area in c.areas for c in repo.concepts.values()):
        raise LGError(f"unknown area: {args.area}")
    cands = [c for c in region(repo, args.area, args.hops) if repo.status(c) != "archived"]
    known = [c for c in cands if repo.card(c) is not None]
    not_learned = sorted(set(cands) - set(known))
    known.sort(key=lambda c: (STATUS_RANK[repo.status(c)], repo.recall(c), c))
    items = []
    for c in known[: args.n]:
        flags = []
        if repo.in_relearn(c):
            flags.append("relearn")
        if any((r := repo.recall(p)) is not None and r < WEAK
               for p in repo.concepts[c].edges["prereqs"]):
            flags.append("weak-prereq")
        items.append({"id": c, "recall": repo.recall(c), "days_since": repo.days_since(c),
                      "status": repo.status(c), "flags": flags})
    if args.json:
        emit_json({"area": args.area, "queue": items, "not_learned": not_learned})
        return 0
    for it in items:
        ds = "-" if it["days_since"] is None else f"{it['days_since']:.1f}d"
        fl = (" " + " ".join(it["flags"])) if it["flags"] else ""
        print(f"{it['id']}  {it['recall']:.2f}  {ds}  {it['status']}{fl}")
    if len(known) > args.n:
        print(f"(+{len(known) - args.n} more)")
    print(f"not yet learned: {len(not_learned)}")
    return 0


def append_miss_note(path: Path, line: str):
    text = path.read_text(encoding="utf-8")
    lines = text.split("\n")
    h = next((i for i, l in enumerate(lines) if re.match(r"^##\s+Miss notes\s*$", l)), None)
    if h is None:
        while lines and lines[-1].strip() == "":
            lines.pop()
        lines += ["", "## Miss notes", "", line, ""]
    else:
        end = next((i for i in range(h + 1, len(lines)) if lines[i].startswith("## ")), len(lines))
        last = end - 1
        while last > h and lines[last].strip() == "":
            last -= 1
        new = ([""] if last == h else []) + [line]  # blank line after a bare heading
        if end < len(lines) and last + 1 == end:     # next heading directly follows
            new.append("")
        lines[last + 1:last + 1] = new
        if lines[-1] != "":
            lines.append("")
    atomic_write_text(path, "\n".join(lines))


def _pending_seconds(repo: Repo, pend: dict) -> float:
    elapsed = (repo.now - parse_now(pend["asked_at"])).total_seconds()
    paused = float(pend.get("paused_seconds", 0.0))
    if pend.get("paused_at"):
        paused += (repo.now - parse_now(pend["paused_at"])).total_seconds()
    return max(0.0, elapsed - paused)


def _timed_rating(result: str, ratio: float | None) -> Rating:
    if result == "fail":
        return Rating.Again
    if ratio is not None and ratio <= FAST_RATIO:
        return Rating.Easy
    if ratio is not None and ratio >= SLOW_RATIO:
        return Rating.Hard
    return Rating.Good


def cmd_ask(repo: Repo, args):
    c = repo.concept(args.id)
    if args.expected <= 0:
        raise LGError("--expected must be positive (seconds)")
    old = repo.state.get("pending")
    if old:
        print(f"note: replacing unrecorded pending question on {old['concept']}")
    repo.state["pending"] = {"concept": c.id, "kind": args.kind, "expected": float(args.expected),
                             "label": args.label, "asked_at": iso(repo.now),
                             "paused_seconds": 0.0, "paused_at": None}
    repo.save_state()
    print(f"asked {c.id} ({args.kind or 'kind tbd'}), expected {args.expected:g}s")
    return 0


def cmd_pause(repo: Repo, args, on: bool):
    pend = repo.state.get("pending")
    if not pend:
        raise LGError("no pending question")
    if on:
        if pend.get("paused_at"):
            print("already paused")
            return 0
        pend["paused_at"] = iso(repo.now)
        print(f"paused {pend['concept']}")
    else:
        if not pend.get("paused_at"):
            print("not paused")
            return 0
        pend["paused_seconds"] = float(pend.get("paused_seconds", 0.0)) + \
            (repo.now - parse_now(pend["paused_at"])).total_seconds()
        pend["paused_at"] = None
        print(f"resumed {pend['concept']} (paused {pend['paused_seconds']:.0f}s total)")
    repo.save_state()
    return 0


def cmd_record(repo: Repo, args):
    c = repo.concept(args.id)
    kind, result = args.kind, args.result
    facet = args.facet or ("recognition" if kind == "recognition" else None)

    # ---- timing: explicit flags win, else the pending question for this id
    seconds, expected = args.seconds, args.expected
    pend = repo.state.get("pending")
    if pend and pend.get("concept") == c.id:
        if seconds is None:
            seconds = _pending_seconds(repo, pend)
        if expected is None:
            expected = pend.get("expected")
        repo.state["pending"] = None
    timing, ratio = None, None
    if seconds is not None and expected:
        ratio = seconds / float(expected)
        timing = {"seconds": round(float(seconds), 1), "expected": float(expected),
                  "ratio": round(ratio, 2)}
    elif seconds is not None:
        timing = {"seconds": round(float(seconds), 1)}
    if kind == "recall" and result == "pass" and ratio is not None and ratio >= SLOW_RATIO \
            and not args.facet:
        facet = "fluency"
    tstr = f" [{timing['seconds']:.0f}s / {timing['expected']:.0f}s = x{timing['ratio']:.2f}]" \
        if timing and "ratio" in timing else (f" [{timing['seconds']:.0f}s]" if timing else "")

    has_card = repo.card(c.id) is not None
    if not has_card:
        # still in full learning: log result + timing, never touch FSRS
        repo.log(c.id, kind, result, facet, args.note, timing)
        if args.note:
            tag = f"{kind}, {facet}" if facet else kind
            append_miss_note(c.path, f"- {repo.now.date().isoformat()} ({tag}): {args.note}")
        repo.save_state()
        print(f"{kind} {result}: logged (no card yet){tstr}")
        return 0

    before = repo.recall(c.id)
    rating = None
    if kind == "core":
        rating = _timed_rating(result, ratio)
    elif kind in ("recognition", "recall") and result == "pass":
        rating = _timed_rating(result, ratio)
    elif kind == "stretch" and result == "pass" and before < DESIRED_RETENTION:
        rating = _timed_rating(result, ratio)

    repo.log(c.id, kind, result, facet, args.note, timing)
    if rating is not None:
        repo.review(c.id, rating)
        print(f"{kind} {result}: FSRS {rating.name}{tstr}")
    else:
        why = "not due" if kind == "stretch" and result == "pass" else "miss does not reset"
        print(f"{kind} {result}: logged only ({why}){tstr}")
    if facet == "fluency":
        print("slow recall: logged under facet 'fluency' (re-deriving rather than recalling?)")
    if result == "pass" and kind in ("core", "recognition"):
        repo.state["prereq_checks"][c.id] = iso(repo.now)
    if rating is not None and rating != Rating.Again:
        boosted = repo.boost_prereqs(c.id)
        if boosted:
            print("prereqs boosted x1.10: " + ", ".join(boosted))

    if kind == "core" and result == "fail":
        probe, unlearned = [], []
        for p in c.edges["prereqs"]:
            if p not in repo.concepts:
                continue
            r = repo.recall(p)
            if r is None:
                unlearned.append(p)
                continue
            last = repo.state["prereq_checks"].get(p)
            stale = last is None or repo.now - parse_now(last) > timedelta(days=CHECK_FRESH_DAYS)
            if r < WEAK or stale:
                why = "never checked" if last is None else f"checked {last[:10]}" if stale else "weak"
                probe.append(f"{p} ({r:.2f}, {why})")
        print("probe prereqs: " + (", ".join(probe) if probe else "none"))
        if unlearned:
            print("not learned prereqs: " + ", ".join(unlearned))

    if args.note:
        tag = f"{kind}, {facet}" if facet else kind
        append_miss_note(c.path, f"- {repo.now.date().isoformat()} ({tag}): {args.note}")
    repo.save_state()
    print(card_line(repo, c.id))
    return 0


def cmd_timing(repo: Repo, args):
    entries = [e for e in repo.state["log"] if e.get("ratio") is not None or e.get("seconds") is not None]
    if args.area:
        entries = [e for e in entries
                   if e["concept"] in repo.concepts and args.area in repo.concepts[e["concept"]].areas]
    if not entries:
        print("no timed answers yet")
        return 0
    print("recent timed answers:")
    for e in entries[-args.n:]:
        exp = f"{e['expected']:.0f}s" if e.get("expected") else "?"
        rat = f"x{e['ratio']:.2f}" if e.get("ratio") is not None else ""
        print(f"  {e['ts'][:16]}  {e['concept']:<32} {e['kind']:<11} {e['result']:<4} "
              f"{e.get('seconds', 0):>6.0f}s / {exp:>5} {rat}")
    by = {}
    for e in entries:
        if e.get("ratio") is not None and e["result"] == "pass":  # fluency = speed of correct answers
            by.setdefault(e["concept"], []).append(e["ratio"])
    if by:
        print("median time ratio per concept (passes only):")
        for cid, rs in sorted(by.items(), key=lambda kv: -sorted(kv[1])[len(kv[1]) // 2]):
            rs = sorted(rs)
            n = len(rs)
            med = rs[n // 2] if n % 2 else (rs[n // 2 - 1] + rs[n // 2]) / 2
            flag = "  re-deriving / not fluent" if med >= SLOW_RATIO else \
                "  fluent" if med <= FAST_RATIO else ""
            print(f"  {cid:<32} x{med:.2f} (n={n}){flag}")
    return 0


def cmd_checked(repo: Repo, args):
    repo.concept(args.id)
    repo.state["prereq_checks"][args.id] = iso(repo.now)
    repo.log(args.id, "probe", "pass")
    repo.save_state()
    print(f"{args.id}: prereq check recorded {repo.now.date().isoformat()}")
    return 0


def _remove_relearn(repo: Repo, cid: str) -> bool:
    before = len(repo.state["relearn"])
    repo.state["relearn"] = [e for e in repo.state["relearn"] if e["concept"] != cid]
    return len(repo.state["relearn"]) < before


def cmd_learned(repo: Repo, args):
    repo.concept(args.id)
    if args.level < 4:
        raise LGError("a concept enters review only after full learning reaches level 4")
    new = repo.card(args.id) is None
    repo.review(args.id, Rating.Good)
    removed = _remove_relearn(repo, args.id)
    repo.log(args.id, "learned", "pass", note=f"level {args.level}")
    repo.save_state()
    print(("new card: " if new else "reviewed Good: ") + card_line(repo, args.id))
    if removed:
        print(f"removed {args.id} from relearn queue")
    return 0


def cmd_relearn(repo: Repo, args):
    q = repo.state["relearn"]
    if args.action == "list":
        for e in q:
            r = repo.recall(e["concept"])
            print(f"{e['concept']}  {fmt_r(r)}  added {e['added'][:10]}"
                  + (f"  {e['reason']}" if e.get("reason") else ""))
        print(f"relearn queue: {len(q)}")
        repo.relearn_warn()
        return 0
    if not args.id:
        raise LGError(f"relearn {args.action} needs a concept id")
    repo.concept(args.id)
    if args.action == "add":
        if repo.in_relearn(args.id):
            print(f"{args.id} already in relearn queue")
        else:
            q.append({"concept": args.id, "added": iso(repo.now), "reason": args.reason})
            print(f"added {args.id} to relearn queue ({len(q)})")
    elif args.action == "done":
        repo.review(args.id, Rating.Good)
        _remove_relearn(repo, args.id)
        repo.log(args.id, "relearn", "pass", note=args.reason)
        print("relearned: " + card_line(repo, args.id))
    elif args.action == "drop":
        print(f"dropped {args.id}" if _remove_relearn(repo, args.id) else f"{args.id} not in queue")
    repo.save_state()
    repo.relearn_warn()
    return 0


def cmd_area(repo: Repo, args):
    areas = repo.areas["areas"]
    if args.action == "list":
        for aid, a in sorted(areas.items(), key=lambda kv: (STATUS_RANK.get(kv[1]["status"], 9), kv[0])):
            print(f"{aid}: {a['status']}, exam {a.get('exam') or '-'}, {a.get('title') or aid}")
        return 0
    if not args.id:
        raise LGError("area set needs an area id")
    a = areas.setdefault(args.id, {"status": "maintenance", "exam": None, "title": args.id})
    if args.status:
        if args.status not in STATUS_RANK:
            raise LGError("status must be active, maintenance or archived")
        a["status"] = args.status
    if args.exam is not None:
        if args.exam.lower() in ("none", "null", ""):
            a["exam"] = None
        else:
            date.fromisoformat(args.exam)
            a["exam"] = args.exam
    if args.title:
        a["title"] = args.title
    repo.save_areas()
    print(f"{args.id}: {a['status']}, exam {a['exam'] or '-'}, {a['title']}")
    if a["status"] == "active" and a["exam"] and repo.now.date() > date.fromisoformat(a["exam"]):
        print("warning: exam date already passed; this area will be demoted on next load")
    return 0


def cmd_prereqs(repo: Repo, args):
    root = repo.concept(args.id)
    nodes, archived, seen = [], [], {root.id}

    def walk(cid, depth):
        if depth > args.depth:
            return
        for p in repo.concepts[cid].edges["prereqs"] if cid in repo.concepts else []:
            exists = p in repo.concepts
            st = repo.status(p) if exists else "missing"
            nodes.append({"id": p, "depth": depth, "status": st,
                          "recall": repo.recall(p) if exists else None,
                          "learned": repo.card(p) is not None, "repeat": p in seen})
            if st == "archived" and p not in archived:
                archived.append(p)
            if exists and p not in seen:
                seen.add(p)
                walk(p, depth + 1)

    walk(root.id, 1)
    if args.json:
        emit_json({"concept": root.id, "prereqs": nodes, "archived": archived})
        return 0
    print(f"{root.id} ({repo.status(root.id)}, {fmt_r(repo.recall(root.id)) if repo.card(root.id) else 'not learned'})")
    for n in nodes:
        rec = fmt_r(n["recall"]) if n["learned"] else "not learned"
        print(f"{'  ' * n['depth']}{n['id']}  {n['status']}  {rec}{'  (seen above)' if n['repeat'] else ''}")
    if not nodes:
        print("  (no prereqs)")
    for a in archived:
        print(f"archived prereq: {a} -> run `lg.py unarchive {a}` before teaching {root.id}")
    return 0


def set_frontmatter_key(path: Path, key: str, value: str):
    text = path.read_text(encoding="utf-8")
    fm, _, span = split_frontmatter(text)
    lines = text.split("\n")
    if fm is None:
        lines = ["---", f"{key}: {value}", "---"] + lines
    else:
        end = span[1]
        idx = next((i for i in range(1, end) if re.match(rf"^{re.escape(key)}\s*:", lines[i])), None)
        if idx is not None:
            lines[idx] = f"{key}: {value}"
        else:
            after = next((i for i in range(1, end) if re.match(r"^areas\s*:", lines[i])), end - 1)
            lines.insert(after + 1, f"{key}: {value}")
    atomic_write_text(path, "\n".join(lines))


def cmd_archive(repo: Repo, args, status: str):
    c = repo.concept(args.id)
    set_frontmatter_key(c.path, "status", status)
    print(f"{c.id}: status override set to {status} ({c.path.relative_to(repo.root)})")
    return 0


def cmd_validate(repo: Repo, args):
    errors, warnings = [], []
    for cid, a, b in repo.duplicates:
        errors.append(f"duplicate id {cid}: {a.name} and {b.name}")
    for c in repo.concepts.values():
        for k in EDGE_KEYS:
            for t in c.edges[k]:
                if t not in repo.concepts:
                    errors.append(f"broken link: {c.id} {k} -> {t}")
                elif t == c.id:
                    errors.append(f"self link: {c.id} {k}")
        for m in re.finditer(r"\[\[([^\]|#]+)(?:[|#][^\]]*)?\]\]", c.body):
            t = m.group(1).strip()
            if t not in repo.concepts:
                errors.append(f"broken link: {c.id} body -> {t}")
        if not c.areas:
            errors.append(f"no areas: {c.id}")
        for a in c.areas:
            if a not in repo.areas["areas"]:
                errors.append(f"area missing from areas.json: {a} (used by {c.id})")
        if c.status_override and c.status_override not in STATUS_RANK:
            errors.append(f"bad status override in {c.id}: {c.status_override}")
        if c.id != c.path.stem:
            warnings.append(f"id {c.id} differs from filename {c.path.name}")
    for aid, a in repo.areas["areas"].items():
        if a.get("status") not in STATUS_RANK:
            errors.append(f"bad status for area {aid}: {a.get('status')}")
    for cid in repo.state["cards"]:
        if cid not in repo.concepts:
            errors.append(f"card for missing concept: {cid}")
    for e in repo.state["relearn"]:
        if e["concept"] not in repo.concepts:
            warnings.append(f"relearn entry for missing concept: {e['concept']}")
    # prereq cycles
    color: dict[str, int] = {}

    def dfs(u, stack):
        color[u] = 1
        for v in repo.concepts[u].edges["prereqs"]:
            if v not in repo.concepts:
                continue
            if color.get(v) == 1:
                warnings.append("prereq cycle: " + " -> ".join(stack[stack.index(v):] + [v]))
            elif not color.get(v):
                dfs(v, stack + [v])
        color[u] = 2

    for cid in repo.concepts:
        if not color.get(cid):
            dfs(cid, [cid])
    for e in errors:
        print(f"error: {e}")
    for w in warnings:
        print(f"warning: {w}")
    print(f"{len(repo.concepts)} concepts, {len(errors)} errors, {len(warnings)} warnings")
    return 1 if errors else 0


def cmd_new(repo: Repo, args):
    if not re.match(r"^[a-z0-9][a-z0-9-]*$", args.id):
        raise LGError("ids should be lowercase letters, digits and hyphens")
    if args.id in repo.concepts:
        raise LGError(f"concept {args.id} already exists")
    path = repo.root / "concepts" / f"{args.id}.md"
    if path.exists():
        raise LGError(f"{path} already exists")
    tpl = repo.root / "concepts" / "_template.md"
    if not tpl.exists():
        raise LGError("concepts/_template.md not found")
    text = tpl.read_text(encoding="utf-8")
    subs = {"id": args.id, "title": args.title, "areas": "[" + ", ".join(args.area) + "]"}
    _, _, span = split_frontmatter(text)
    lines = text.split("\n")
    for i in range(1, span[1] if span else 0):
        m = re.match(r"^(\w+)\s*:", lines[i])
        if m and m.group(1) in subs:
            lines[i] = f"{m.group(1)}: {subs[m.group(1)]}"
    atomic_write_text(path, "\n".join(lines))
    print(f"created {path.relative_to(repo.root)}")
    for a in args.area:
        if a not in repo.areas["areas"]:
            print(f"warning: area {a} is not in areas.json (run `lg.py area set {a} --status ...`)")
    return 0


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--repo", default=argparse.SUPPRESS, help="repo root")
    common.add_argument("--now", default=argparse.SUPPRESS, help="current time (ISO), for testing")
    p = argparse.ArgumentParser(prog="lg.py", parents=[common],
                                description="Learning graph scheduler (see DESIGN.md)")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("status", parents=[common], help="per-area summary")
    s.add_argument("--json", action="store_true")

    s = sub.add_parser("queue", parents=[common], help="review queue for an area")
    s.add_argument("--area", required=True)
    s.add_argument("--n", type=int, default=15)
    s.add_argument("--hops", type=int, default=2)
    s.add_argument("--json", action="store_true")

    s = sub.add_parser("record", parents=[common], help="record a review result")
    s.add_argument("id")
    s.add_argument("--kind", required=True, choices=list(KINDS))
    s.add_argument("--result", required=True, choices=["pass", "fail"])
    s.add_argument("--facet")
    s.add_argument("--note")
    s.add_argument("--seconds", type=float, help="answer time (default: from pending question)")
    s.add_argument("--expected", type=float, help="expected seconds (default: from pending question)")

    s = sub.add_parser("ask", parents=[common], help="start timing a question")
    s.add_argument("id")
    s.add_argument("--expected", type=float, required=True, help="expected answer time in seconds")
    s.add_argument("--kind", choices=list(KINDS))
    s.add_argument("--label")

    sub.add_parser("pause", parents=[common], help="pause the pending question's clock")
    sub.add_parser("resume", parents=[common], help="resume the pending question's clock")

    s = sub.add_parser("timing", parents=[common], help="recent timed answers and fluency")
    s.add_argument("--area")
    s.add_argument("--n", type=int, default=20)

    s = sub.add_parser("checked", parents=[common], help="a prereq probe passed")
    s.add_argument("id")

    s = sub.add_parser("learned", parents=[common], help="full learning reached level >= 4")
    s.add_argument("id")
    s.add_argument("--level", type=int, default=4)

    s = sub.add_parser("relearn", parents=[common], help="relearn queue")
    s.add_argument("action", choices=["add", "list", "done", "drop"])
    s.add_argument("id", nargs="?")
    s.add_argument("--reason")

    s = sub.add_parser("area", parents=[common], help="areas")
    s.add_argument("action", choices=["set", "list"])
    s.add_argument("id", nargs="?")
    s.add_argument("--status", choices=list(STATUS_RANK))
    s.add_argument("--exam")
    s.add_argument("--title")

    s = sub.add_parser("prereqs", parents=[common], help="prerequisite tree")
    s.add_argument("id")
    s.add_argument("--depth", type=int, default=3)
    s.add_argument("--json", action="store_true")

    for name in ("archive", "unarchive"):
        s = sub.add_parser(name, parents=[common], help=f"{name} a concept (frontmatter override)")
        s.add_argument("id")

    sub.add_parser("validate", parents=[common], help="check the graph")

    s = sub.add_parser("new", parents=[common], help="new concept from template")
    s.add_argument("id")
    s.add_argument("--title", required=True)
    s.add_argument("--area", required=True, action="append")
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        repo = Repo(find_repo(getattr(args, "repo", None)), parse_now(getattr(args, "now", None)))
        handlers = {
            "status": cmd_status, "queue": cmd_queue, "record": cmd_record,
            "checked": cmd_checked, "learned": cmd_learned, "relearn": cmd_relearn,
            "area": cmd_area, "prereqs": cmd_prereqs, "validate": cmd_validate,
            "new": cmd_new, "ask": cmd_ask, "timing": cmd_timing,
            "pause": lambda r, a: cmd_pause(r, a, True),
            "resume": lambda r, a: cmd_pause(r, a, False),
            "archive": lambda r, a: cmd_archive(r, a, "archived"),
            "unarchive": lambda r, a: cmd_archive(r, a, "maintenance"),
        }
        return handlers[args.cmd](repo, args)
    except (LGError, ValueError) as e:
        print(f"error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
