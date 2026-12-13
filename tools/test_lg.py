"""Tests for lg.py. Run: python3 tools/test_lg.py"""

import contextlib
import io
import json
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lg  # noqa: E402

TEMPLATE = (Path(__file__).resolve().parent.parent / "concepts" / "_template.md")

T0 = "2026-12-01T12:00:00+00:00"
T10 = "2026-12-11T12:00:00+00:00"


def concept(cid, areas, prereqs=(), confusable=(), shares=(), status=None, quoted=True):
    def lst(xs):
        return "[" + ", ".join(f'"[[{x}]]"' if quoted else x for x in xs) + "]"
    lines = ["---", f"id: {cid}", f"title: {cid.replace('-', ' ').title()}",
             f"areas: [{', '.join(areas)}]"]
    if status:
        lines.append(f"status: {status}")
    lines += [f"prereqs: {lst(prereqs)}", f"confusable: {lst(confusable)}",
              f"shares_idea: {lst(shares)}", "sources: []", "---", "",
              "## Statement", "", "Something.", "", "## Miss notes", "",
              "<!-- notes -->", ""]
    return "\n".join(lines)


class LGTest(unittest.TestCase):
    def setUp(self):
        self.root = Path(tempfile.mkdtemp())
        c = self.root / "concepts"
        c.mkdir()
        shutil.copy(TEMPLATE, c / "_template.md")
        files = {
            "prob-basics": concept("prob-basics", ["math"]),
            "bayes-rule": concept("bayes-rule", ["math"], prereqs=["prob-basics"]),
            "graph-basics": concept("graph-basics", ["math"], quoted=False),
            "sum-product": concept("sum-product", ["inf"], prereqs=["bayes-rule", "graph-basics"],
                                   confusable=["max-product"], shares=["dynamic-programming"]),
            "max-product": concept("max-product", ["inf"], prereqs=["sum-product"],
                                   confusable=["sum-product"]),
            "dynamic-programming": concept("dynamic-programming", ["old"]),
            "linear-algebra": concept("linear-algebra", ["math"]),
            "far-away": concept("far-away", ["math"], prereqs=["linear-algebra"]),
        }
        for k, v in files.items():
            (c / f"{k}.md").write_text(v)
        (self.root / "areas.json").write_text(json.dumps({"areas": {
            "inf": {"status": "active", "exam": "2026-12-20", "title": "Inference"},
            "math": {"status": "maintenance", "exam": None, "title": "Maths"},
            "old": {"status": "archived", "exam": None, "title": "Old"},
        }}))

    def tearDown(self):
        shutil.rmtree(self.root)

    def run_lg(self, *argv, now=T0, expect=0):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = lg.main(["--repo", str(self.root), "--now", now, *argv])
        self.assertEqual(code, expect, f"argv={argv}\nstdout={out.getvalue()}\nstderr={err.getvalue()}")
        return out.getvalue() + err.getvalue()

    def state(self):
        return json.loads((self.root / "state.json").read_text())

    def repo(self, now=T0):
        with contextlib.redirect_stdout(io.StringIO()):
            return lg.Repo(self.root, lg.parse_now(now))

    def learn(self, *ids, now=T0):
        for i in ids:
            self.run_lg("learned", i, now=now)

    # ---------------------------------------------------------------- parsing
    def test_frontmatter_parsing(self):
        fm = lg.parse_frontmatter(
            "---\nid: x\ntitle: 'A title: with colon'\nareas: [a, \"b\"]\n"
            "prereqs: [\"[[p-one]]\", '[[p-two]]', [[p-three]]]\nconfusable: []\n"
            "shares_idea:\n  - \"[[s1]]\"\n  - s2\n---\nbody [[not-fm]]\n")
        self.assertEqual(fm["id"], "x")
        self.assertEqual(fm["title"], "A title: with colon")
        self.assertEqual(fm["areas"], ["a", "b"])
        self.assertEqual(fm["prereqs"], ["p-one", "p-two", "p-three"])
        self.assertEqual(fm["confusable"], [])
        self.assertEqual(fm["shares_idea"], ["s1", "s2"])
        r = self.repo()
        self.assertEqual(r.concepts["sum-product"].edges["prereqs"], ["bayes-rule", "graph-basics"])
        self.assertNotIn("_template", r.concepts)
        self.assertNotIn("concept-id", r.concepts)

    def test_id_falls_back_to_stem(self):
        (self.root / "concepts" / "no-id.md").write_text("---\ntitle: X\nareas: [math]\n---\n")
        self.assertIn("no-id", self.repo().concepts)

    # ---------------------------------------------------------------- areas
    def test_exam_auto_demotion(self):
        out = self.run_lg("area", "list", now="2026-12-20T23:00:00+00:00")
        self.assertIn("inf: active", out)
        out = self.run_lg("area", "list", now="2026-12-21T09:00:00+00:00")
        self.assertIn("notice: exam for inf", out)
        self.assertIn("inf: maintenance", out)
        data = json.loads((self.root / "areas.json").read_text())
        self.assertEqual(data["areas"]["inf"]["status"], "maintenance")

    def test_effective_status(self):
        r = self.repo()
        self.assertEqual(r.status("sum-product"), "active")
        self.assertEqual(r.status("bayes-rule"), "maintenance")
        self.assertEqual(r.status("dynamic-programming"), "archived")
        (self.root / "concepts" / "multi.md").write_text("---\nareas: [old, inf]\n---\n")
        (self.root / "concepts" / "unk.md").write_text("---\nareas: [nowhere]\n---\n")
        r = self.repo()
        self.assertEqual(r.status("multi"), "active")
        self.assertEqual(r.status("unk"), "maintenance")

    def test_status_ordering_and_suggestion(self):
        self.learn("sum-product", "max-product", "prob-basics", "bayes-rule")
        self.run_lg("area", "set", "proj", "--status", "active", "--title", "Project")
        (self.root / "concepts" / "proj-a.md").write_text(concept("proj-a", ["proj"]))
        self.run_lg("learned", "proj-a", now="2026-12-08T12:00:00+00:00")  # fresher than inf
        out = self.run_lg("status", "--json", now=T10)
        data = json.loads(out)
        order = [a["area"] for a in data["areas"]]
        self.assertEqual(order, ["inf", "proj", "math"])  # active first, low recall first
        self.assertNotIn("old", order)
        inf = data["areas"][0]
        self.assertEqual((inf["known"], inf["not_learned"]), (2, 0))
        self.assertLess(inf["mean_recall"], 0.85)
        self.assertEqual(inf["below_0.85"], 2)
        math = data["areas"][2]
        self.assertEqual((math["known"], math["not_learned"]), (2, 3))
        self.assertEqual(data["suggested"], "inf")
        text = self.run_lg("status", now=T10)
        self.assertIn("suggested area: inf", text)
        self.assertIn("relearn queue: 0", text)

    def test_status_suggests_maintenance_when_no_active(self):
        self.learn("prob-basics")
        self.run_lg("area", "set", "inf", "--status", "maintenance")
        self.assertEqual(json.loads(self.run_lg("status", "--json"))["suggested"], "math")

    # ---------------------------------------------------------------- queue
    def test_queue_membership_and_order(self):
        self.learn("bayes-rule", "graph-basics", "linear-algebra", "dynamic-programming")
        self.learn("sum-product", now="2026-12-05T12:00:00+00:00")
        self.learn("max-product", now="2026-12-09T12:00:00+00:00")
        q = json.loads(self.run_lg("queue", "--area", "inf", "--json", now=T10))
        ids = [i["id"] for i in q["queue"]]
        # active first (by recall), then maintenance; archived dp and far linear-algebra absent
        self.assertEqual(ids[:2], ["sum-product", "max-product"])
        self.assertEqual(set(ids[2:]), {"bayes-rule", "graph-basics"})
        self.assertNotIn("dynamic-programming", ids)
        self.assertNotIn("linear-algebra", ids)
        self.assertEqual(q["not_learned"], ["prob-basics"])  # 2 hops via bayes-rule
        q1 = json.loads(self.run_lg("queue", "--area", "inf", "--hops", "1", "--json", now=T10))
        self.assertEqual(q1["not_learned"], [])
        recalls = [i["recall"] for i in q["queue"]]
        self.assertLessEqual(recalls[0], recalls[1])
        self.assertLessEqual(recalls[2], recalls[3])
        text = self.run_lg("queue", "--area", "inf", now=T10)
        self.assertIn("not yet learned: 1", text)

    def test_queue_flags(self):
        self.learn("bayes-rule", "graph-basics", "sum-product")
        self.learn("max-product", now="2026-12-11T00:00:00+00:00")
        self.run_lg("relearn", "add", "max-product", now=T10)
        q = json.loads(self.run_lg("queue", "--area", "inf", "--json", now=T10))
        flags = {i["id"]: i["flags"] for i in q["queue"]}
        self.assertIn("relearn", flags["max-product"])
        self.assertIn("weak-prereq", flags["max-product"])  # sum-product recall < 0.85
        self.assertIn("weak-prereq", flags["sum-product"])

    # ---------------------------------------------------------------- record
    def test_record_requires_card(self):
        out = self.run_lg("record", "sum-product", "--kind", "core", "--result", "pass", expect=2)
        self.assertIn("no card", out)
        self.run_lg("record", "sum-product", "--kind", "stretch", "--result", "fail")
        self.run_lg("record", "sum-product", "--kind", "recognition", "--result", "fail")
        self.assertEqual(len(self.state()["log"]), 2)
        self.assertNotIn("sum-product", self.state()["cards"])

    def test_record_core_pass_and_fail(self):
        self.learn("sum-product")
        s0 = self.state()["cards"]["sum-product"]["stability"]
        self.run_lg("record", "sum-product", "--kind", "core", "--result", "pass", now=T10)
        c = self.state()["cards"]["sum-product"]
        self.assertGreater(c["stability"], s0)
        self.assertTrue(c["last_review"].startswith("2026-12-11"))
        self.run_lg("record", "sum-product", "--kind", "core", "--result", "fail",
                    now="2026-12-12T12:00:00+00:00")
        c2 = self.state()["cards"]["sum-product"]
        self.assertLess(c2["stability"], c["stability"])
        self.assertEqual(len(self.state()["log"]), 3)  # learned + 2 records

    def test_record_recognition(self):
        self.learn("sum-product")
        before = self.state()["cards"]["sum-product"]
        self.run_lg("record", "sum-product", "--kind", "recognition", "--result", "fail", now=T10)
        self.assertEqual(self.state()["cards"]["sum-product"], before)
        self.assertEqual(self.state()["log"][-1]["facet"], "recognition")
        self.run_lg("record", "sum-product", "--kind", "recognition", "--result", "pass", now=T10)
        self.assertNotEqual(self.state()["cards"]["sum-product"], before)

    def test_record_stretch(self):
        self.learn("sum-product")
        before = self.state()["cards"]["sum-product"]
        out = self.run_lg("record", "sum-product", "--kind", "stretch", "--result", "fail", now=T10)
        self.assertIn("logged only", out)
        self.assertEqual(self.state()["cards"]["sum-product"], before)
        # not due (recall >= 0.9 right after learning): pass is log only
        out = self.run_lg("record", "sum-product", "--kind", "stretch", "--result", "pass",
                          now="2026-12-01T13:00:00+00:00")
        self.assertIn("not due", out)
        self.assertEqual(self.state()["cards"]["sum-product"], before)
        # due 10 days later: pass counts as Good
        out = self.run_lg("record", "sum-product", "--kind", "stretch", "--result", "pass", now=T10)
        self.assertIn("FSRS Good", out)
        self.assertNotEqual(self.state()["cards"]["sum-product"], before)
        self.assertEqual(len(self.state()["log"]), 4)

    def test_prereq_boost_only_below_095(self):
        self.learn("bayes-rule")                                      # old: recall < 0.95 at T10
        self.learn("graph-basics", now="2026-12-11T11:00:00+00:00")   # fresh: recall ~1
        self.learn("sum-product", now="2026-12-09T12:00:00+00:00")
        st = self.state()["cards"]
        b0, g0 = st["bayes-rule"], st["graph-basics"]
        r = self.repo(T10)
        self.assertLess(r.recall("bayes-rule"), 0.95)
        self.assertGreaterEqual(r.recall("graph-basics"), 0.95)
        self.run_lg("record", "sum-product", "--kind", "core", "--result", "pass", now=T10)
        st = self.state()["cards"]
        self.assertAlmostEqual(st["bayes-rule"]["stability"], b0["stability"] * 1.10)
        self.assertEqual(st["bayes-rule"]["last_review"], b0["last_review"])
        self.assertEqual(st["bayes-rule"]["due"], b0["due"])
        self.assertEqual(st["graph-basics"], g0)
        # no boost on a fail
        st_before = self.state()["cards"]["bayes-rule"]
        self.run_lg("record", "sum-product", "--kind", "core", "--result", "fail", now=T10)
        self.assertEqual(self.state()["cards"]["bayes-rule"], st_before)

    def test_core_fail_probe_list_respects_checks(self):
        self.learn("bayes-rule", "graph-basics")
        self.learn("sum-product")
        now = "2026-12-01T18:00:00+00:00"   # prereqs strong (recall > 0.85)
        out = self.run_lg("record", "sum-product", "--kind", "core", "--result", "fail", now=now)
        self.assertIn("probe prereqs: bayes-rule", out)  # never checked
        self.assertIn("graph-basics", out)
        self.run_lg("checked", "bayes-rule", now=now)
        out = self.run_lg("record", "sum-product", "--kind", "core", "--result", "fail", now=now)
        line = [l for l in out.splitlines() if l.startswith("probe prereqs")][0]
        self.assertNotIn("bayes-rule", line)
        self.assertIn("graph-basics", line)
        # 8 days later the check is stale again (and recall dropped)
        out = self.run_lg("record", "sum-product", "--kind", "core", "--result", "fail",
                          now="2026-12-09T19:00:00+00:00")
        line = [l for l in out.splitlines() if l.startswith("probe prereqs")][0]
        self.assertIn("bayes-rule", line)

    def test_core_fail_lists_unlearned_prereqs(self):
        self.learn("sum-product")
        out = self.run_lg("record", "sum-product", "--kind", "core", "--result", "fail")
        self.assertIn("not learned prereqs: bayes-rule, graph-basics", out)

    def test_miss_note_appended(self):
        self.learn("sum-product")
        self.run_lg("record", "sum-product", "--kind", "core", "--result", "fail",
                    "--facet", "derivation", "--note", "forgot the normaliser", now=T10)
        text = (self.root / "concepts" / "sum-product.md").read_text()
        self.assertIn("## Miss notes\n\n<!-- notes -->\n- 2026-12-11 (core, derivation): forgot the normaliser\n", text)
        # heading created when missing
        p = self.root / "concepts" / "bayes-rule.md"
        p.write_text(p.read_text().split("## Miss notes")[0])
        self.learn("bayes-rule")
        self.run_lg("record", "bayes-rule", "--kind", "stretch", "--result", "fail", "--note", "edge case")
        self.assertTrue(p.read_text().rstrip().endswith("## Miss notes\n\n- 2026-12-01 (stretch): edge case"))

    # ---------------------------------------------------------------- learned / relearn
    def test_learned_and_relearn_flow(self):
        self.run_lg("learned", "sum-product", "--level", "3", expect=2)
        self.run_lg("relearn", "add", "sum-product", "--reason", "rusty")
        self.learn("sum-product")
        self.assertEqual(self.state()["relearn"], [])
        self.assertIn("sum-product", self.state()["cards"])
        self.run_lg("relearn", "add", "sum-product", "--reason", "missed twice", now=T10)
        out = self.run_lg("relearn", "list", now=T10)
        self.assertIn("missed twice", out)
        old = self.state()["cards"]["sum-product"]
        self.run_lg("relearn", "done", "sum-product", now=T10)
        self.assertEqual(self.state()["relearn"], [])
        self.assertNotEqual(self.state()["cards"]["sum-product"]["last_review"], old["last_review"])
        self.run_lg("relearn", "add", "max-product")
        self.run_lg("relearn", "drop", "max-product")
        self.assertEqual(self.state()["relearn"], [])
        self.assertNotIn("max-product", self.state()["cards"])

    def test_relearn_warning(self):
        for i in range(11):
            (self.root / "concepts" / f"c{i}.md").write_text(concept(f"c{i}", ["math"]))
            out = self.run_lg("relearn", "add", f"c{i}")
        self.assertIn("warning: relearn queue has 11", out)

    # ---------------------------------------------------------------- prereqs / archive
    def test_prereqs_tree_and_archived(self):
        self.learn("bayes-rule")
        self.run_lg("archive", "prob-basics")
        data = json.loads(self.run_lg("prereqs", "max-product", "--json"))
        ids = [(n["id"], n["depth"]) for n in data["prereqs"]]
        self.assertEqual(ids, [("sum-product", 1), ("bayes-rule", 2), ("prob-basics", 3), ("graph-basics", 2)])
        self.assertEqual(data["archived"], ["prob-basics"])
        text = self.run_lg("prereqs", "max-product", "--depth", "3")
        self.assertIn("unarchive prob-basics", text)
        self.assertIn("not learned", text)
        shallow = json.loads(self.run_lg("prereqs", "max-product", "--depth", "1", "--json"))
        self.assertEqual([n["id"] for n in shallow["prereqs"]], ["sum-product"])

    def test_unarchive_edits_frontmatter(self):
        p = self.root / "concepts" / "dynamic-programming.md"
        self.run_lg("unarchive", "dynamic-programming")
        text = p.read_text()
        self.assertIn("areas: [old]\nstatus: maintenance\n", text)
        self.assertEqual(self.repo().status("dynamic-programming"), "maintenance")
        self.run_lg("archive", "dynamic-programming")
        self.assertEqual(p.read_text().count("status:"), 1)
        self.assertEqual(self.repo().status("dynamic-programming"), "archived")

    # ---------------------------------------------------------------- validate / new
    def test_validate(self):
        self.run_lg("validate")
        p = self.root / "concepts" / "max-product.md"
        p.write_text(p.read_text().replace('prereqs: ["[[sum-product]]"]', 'prereqs: ["[[sum-prodcut]]"]'))
        (self.root / "concepts" / "dup.md").write_text("---\nid: bayes-rule\nareas: [math]\n---\n")
        (self.root / "concepts" / "lonely.md").write_text("---\nid: lonely\nareas: [ghost]\n---\n")
        st = self.state()
        st["cards"]["deleted-concept"] = st["cards"].get("x", {"stability": 1})
        (self.root / "state.json").write_text(json.dumps(st))
        out = self.run_lg("validate", expect=1)
        self.assertIn("broken link: max-product prereqs -> sum-prodcut", out)
        self.assertIn("duplicate id bayes-rule", out)
        self.assertIn("area missing from areas.json: ghost", out)
        self.assertIn("card for missing concept: deleted-concept", out)

    def test_new_concept(self):
        self.run_lg("new", "kalman-filter", "--title", "Kalman filter", "--area", "inf")
        r = self.repo()
        c = r.concepts["kalman-filter"]
        self.assertEqual(c.title, "Kalman filter")
        self.assertEqual(c.areas, ["inf"])
        self.assertIn("## Miss notes", (self.root / "concepts" / "kalman-filter.md").read_text())
        self.run_lg("new", "kalman-filter", "--title", "x", "--area", "inf", expect=2)

    def test_files_created_and_stable(self):
        empty = Path(tempfile.mkdtemp())
        try:
            (empty / "concepts").mkdir()
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(lg.main(["--repo", str(empty), "status"]), 0)
            self.assertTrue((empty / "state.json").exists())
            self.assertTrue((empty / "areas.json").exists())
        finally:
            shutil.rmtree(empty)


if __name__ == "__main__":
    unittest.main(verbosity=2)
