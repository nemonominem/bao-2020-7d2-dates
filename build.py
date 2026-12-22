#!/usr/bin/env python3
"""Build the 7D2 hypothesis dashboard data.

Reads  : evidence.json, hypotheses/*.json, questions.json, bands.json,
         archive_notes.json
Writes : ranked.json   (read by index.html, with montecarlo.py's feasibility.json)

If a folder asks/ is present it is also read and asks.json written. That is the
author's private to-do list. It never enters ranked.json and is not published;
without the folder this step does nothing.

What it computes is small, and is all here: each hypothesis's total (see total),
its rank, whether a later entry supersedes it, the dates named in its prose (see
dates_in), and the evidence items that fall on the chart. Scores, bands, grades
and claims are inputs, copied through unaltered. DATA.md describes every field.

Run with python3 -I. No third-party dependencies, no network, no schema library:
the validation here is deliberately hand-written so it states the competition's
rules in one place rather than deferring them to a dependency.

Pipeline, one direction only:

    hypotheses/<thread>.json  ──────────────┐
    evidence.json  ─────────────────────────┼─> build.py ─> ranked.json ─> index.html
    questions, bands, archive_notes .json ──┘

One file per writing thread in each folder, never a shared one: four threads
appending to a single file is how work gets silently overwritten.

Nothing writes back up the chain. The dashboard never holds state; it is a view.
"""

import json
import pathlib
import re
import sys
from datetime import datetime, timezone

ROOT = pathlib.Path(__file__).resolve().parent
EVIDENCE = ROOT / "evidence.json"
QUESTIONS = ROOT / "questions.json"  # the open questions about the world
HYPDIR = ROOT / "hypotheses"
BANDS = ROOT / "bands.json"
ARCHIVE_NOTES = ROOT / "archive_notes.json"
ASKDIR = ROOT / "asks"
ASKS_OUT = ROOT / "asks.json"  # for the private asks page; never published to the board
OUT = ROOT / "ranked.json"

# The five anchors and the maximum per scoring dimension are set by rubric.md, which
# was fixed before any hypothesis was written. Change them there first or not at all.
ANCHORS = ["A1", "A2", "A3", "A4", "A5"]
CAPS = {"coverage": 5, "support": 5, "parsimony": 3, "falsifiability": 3, "survival": 5}
MAX_TOTAL = sum(CAPS.values())


MONTHS = {m: i for i, m in enumerate(
    "january february march april may june july august september october november december".split(), 1)}
_ISO = re.compile(r"\b(\d{4})-(\d{2})-(\d{2})\b")
_LONG = re.compile(r"\b(\d{1,2})\s+([A-Za-z]+)\s+(\d{4})\b")
_BARE_MONTH = re.compile(r"\b([A-Za-z]+)\s+(\d{4})\b")


WINDOW = ("2019-10-01", "2020-03-31")  # the analysis window: the axis domain, fixed


def dates_in(text):
    """Every date a hypothesis's implied_sequence_date names, earliest first.

    Threads write that field as prose: '2019-12-12 to 2019-12-16', 'on or before
    20 December 2019', 'mid-December 2019'. Rather than force one format on them
    and lose the nuance, parse what they wrote. The chart uses the earliest date
    found, which is the date the hypothesis actually requires.
    """
    if not text:
        return []
    found = set()
    for y, m, d in _ISO.findall(text):
        found.add(f"{y}-{m}-{d}")
    for d, mon, y in _LONG.findall(text):
        m = MONTHS.get(mon.lower())
        if m:
            found.add(f"{y}-{m:02d}-{int(d):02d}")
    if not found:
        for mon, y in _BARE_MONTH.findall(text):
            m = MONTHS.get(mon.lower())
            if m:
                found.add(f"{y}-{m:02d}-15")  # a bare month means its middle
    return sorted(found)


def fail(msg):
    """Report a fatal error on stderr and return exit code 1."""
    print(f"FAIL {msg}", file=sys.stderr)
    return 1


def load_json(path):
    """Parse one UTF-8 JSON file. Malformed JSON raises to the caller."""
    with path.open(encoding="utf-8") as fh:
        return json.load(fh)


def validate(doc, path, problems):
    """Rules of the competition, enforced. A file that breaks them still builds,
    but every breach is carried into ranked.json so the dashboard shows it."""
    where = path.name
    for field in ("author", "written", "lane", "hypotheses"):
        if field not in doc:
            problems.append(f"{where}: missing top-level field '{field}'")
    if doc.get("lane") not in ("explorer", "prover", "judge"):
        problems.append(f"{where}: lane must be explorer, prover or judge")
    for h in doc.get("hypotheses", []):
        hid = h.get("id", "?")
        tag = f"{where}:{hid}"
        for field in ("id", "label", "statement", "anchors", "falsifier", "reasoning"):
            if not h.get(field):
                problems.append(f"{tag}: missing '{field}'")
        if not h.get("falsifier", {}).get("datum"):
            # Rule 3: no falsifier, not a hypothesis.
            problems.append(f"{tag}: no falsifier datum — a position, not a hypothesis")
        missing = [a for a in ANCHORS if a not in h.get("anchors", {})]
        if missing:
            problems.append(f"{tag}: anchors not addressed: {', '.join(missing)}")
        if len(h.get("label", "").split()) > 6:
            problems.append(f"{tag}: label over six words")
        # A prover block in an explorer file is the prover scoring that explorer,
        # which is how the method is specified: the prover attacks the union and
        # writes survival onto each hypothesis, as the judge later writes judge
        # blocks into the same files. The lane of the FILE does not say who wrote
        # the block. Only self-scoring is a breach, and nothing here can detect it.
        # Narrowed by the prover thread, 19 Dec 2026; data layer owns the file.
        if doc.get("lane") == "explorer" and h.get("prover") is not None and not isinstance(h.get("prover"), dict):
            problems.append(f"{tag}: malformed prover block")
        sc = (h.get("judge") or {}).get("score") or {}
        for k, v in sc.items():
            if v is not None and not (0 <= v <= CAPS[k]):
                problems.append(f"{tag}: judge score '{k}'={v} out of range")


def total(score, penalties):
    """A hypothesis's total out of MAX_TOTAL: the five dimensions summed, plus the
    judge's penalties, which are stored as negative points. None until the judge has
    filled the four dimensions that are his; a missing survival score, which is the
    prover's, counts as 0."""
    if not score:
        return None
    if any(score.get(k) is None for k in ("coverage", "support", "parsimony", "falsifiability")):
        return None
    base = sum(score.get(k) or 0 for k in CAPS)
    return base + sum(p.get("points", 0) for p in penalties)


def main():
    """Validate the inputs, join them, rank the hypotheses, write ranked.json.
    Ranking is by total, highest first, ties broken by key so it is stable."""
    if not EVIDENCE.exists():
        return fail(f"no evidence pack at {EVIDENCE}")
    evidence = load_json(EVIDENCE)
    questions = load_json(QUESTIONS) if QUESTIONS.exists() else {"questions": []}
    known_ids = {item["id"] for item in evidence["items"]}

    problems = []
    rows = []
    files = sorted(HYPDIR.glob("*.json"))
    for path in files:
        try:
            doc = load_json(path)
        except json.JSONDecodeError as exc:
            problems.append(f"{path.name}: not valid JSON — {exc}")
            continue
        validate(doc, path, problems)
        author = doc.get("author", path.stem)
        lane = doc.get("lane", "?")
        for h in doc.get("hypotheses", []):
            for ref in h.get("supporting_evidence", []):
                if ref.startswith("E") and ref not in known_ids:
                    problems.append(
                        f"{path.name}:{h.get('id')}: cites {ref}, not in evidence pack v{evidence['version']}"
                    )
            judge = h.get("judge") or {}
            score = dict(judge.get("score") or {})
            if "survival" not in score or score.get("survival") is None:
                score["survival"] = (h.get("prover") or {}).get("survival")
            penalties = judge.get("penalties") or []
            rows.append(
                {
                    "key": f"{path.stem}/{h.get('id')}",
                    "id": h.get("id"),
                    "author": author,
                    "lane": lane,
                    "label": h.get("label"),
                    "statement": h.get("statement"),
                    "implied_sequence_date": h.get("implied_sequence_date"),
                    "seq_dates": dates_in(h.get("implied_sequence_date")),
                    "anchors": h.get("anchors", {}),
                    "supporting_evidence": h.get("supporting_evidence", []),
                    "posits": h.get("posits", []),
                    "falsifier": h.get("falsifier", {}),
                    "supersedes": h.get("supersedes", []),
                    "reasoning": h.get("reasoning"),
                    "self_score": h.get("self_score"),
                    "prover": h.get("prover"),
                    "score": score,
                    "penalties": penalties,
                    "total": total(score, penalties),
                    "verdict": judge.get("verdict"),
                }
            )

    # The author's private to-do items, when that folder is present. An ask
    # without from / why / refs cannot be acted on weeks later, so it is flagged.
    asks = []
    for path in sorted(ASKDIR.glob("*.json")) if ASKDIR.exists() else []:
        try:
            doc = load_json(path)
        except json.JSONDecodeError as exc:
            problems.append(f"asks/{path.name}: not valid JSON — {exc}")
            continue
        for a in doc.get("asks", []):
            for field in ("id", "ask", "from", "why"):
                if not a.get(field):
                    problems.append(f"asks/{path.name}:{a.get('id','?')}: missing '{field}'")
            if not a.get("refs"):
                problems.append(f"asks/{path.name}:{a.get('id','?')}: no refs — nothing to click through to")
            a = dict(a)
            a["thread"] = doc.get("author", path.stem)
            asks.append(a)
    asks.sort(key=lambda a: (a.get("status") != "open", a.get("id", "")))

    # A 'supersedes' entry is a bare id, unique only within its own file: H09 of
    # one archive supersedes that archive's H03, not every H03 in the competition.
    superseded = {f"{r['key'].split('/')[0]}/{s}" for r in rows for s in r["supersedes"]}
    for r in rows:
        r["superseded"] = r["key"] in superseded

    # The band is the JUDGE's grouping, read from bands.json, which transcribes his
    # own table in JUDGMENT.md. It is not derived from seq_dates and must not be: he
    # banded a 30 December reading with the CAMS genome, and seven readings break the
    # chain rather than moving the date, so they carry no date to band on. A reading
    # the file does not name is reported rather than guessed.
    bands_doc = json.loads(BANDS.read_text(encoding="utf-8")) if BANDS.exists() else {"bands": {}, "labels": {}}
    # Notes are written AGAINST a filed entry, never into it. A hypothesis is a record
    # of what was argued and is never rewritten; where it states something since shown
    # to be wrong, the note carries what is now known. A note whose key names no
    # hypothesis is reported rather than dropped.
    notes_doc = json.loads(ARCHIVE_NOTES.read_text(encoding="utf-8")) if ARCHIVE_NOTES.exists() else {"notes": {}}
    notes_by_key = notes_doc.get("notes", {})
    keys = {r["key"] for r in rows}
    for k in notes_by_key:
        if k not in keys:
            problems.append(f"archive_notes.json has a note for {k}, which is not a hypothesis")
    for r in rows:
        r["notes"] = notes_by_key.get(r["key"], [])
    band_of = bands_doc.get("bands", {})
    for r in rows:
        r["band"] = band_of.get(r["key"])
        if r["band"] is None:
            problems.append(f"hypothesis {r['key']} has no band in bands.json")

    scored = [r for r in rows if r["total"] is not None]
    unscored = [r for r in rows if r["total"] is None]
    scored.sort(key=lambda r: (-r["total"], r["key"]))
    for i, r in enumerate(scored, 1):
        r["rank"] = i
    for r in unscored:
        r["rank"] = None

    # Timeline anchors are derived from the dated evidence items, never typed a
    # second time: the chart and the pack cannot drift apart.
    # The axis domain is the analysis window, fixed here, and is NEVER derived from
    # the data: one item dated outside it used to stretch the chart to nothing. An
    # item's own date is only plottable when it is a date in the subject matter
    # (date_kind "event"); the publication date of a document about the subject
    # (date_kind "publication") is metadata and has no place on this timeline.
    anchors = sorted(
        (
            {
                "id": it["id"],
                "date": it["date"],
                "grade": it["grade"],
                "claim": it["claim"],
                "reference": bool(it.get("reference")),
            }
            for it in evidence["items"]
            # `chart: false` keeps an item in the pack but off the timeline.
            if it.get("date") and it.get("chart", True)
            and it.get("date_kind", "event") == "event"
            and WINDOW[0] <= it["date"] <= WINDOW[1]
        ),
        key=lambda a: a["date"],
    )
    for it in evidence["items"]:
        if (it.get("date") and it.get("chart", True)
                and it.get("date_kind", "event") == "event"
                and not (WINDOW[0] <= it["date"] <= WINDOW[1])):
            problems.append(
                f"{it['id']}: dated {it['date']}, an event outside the analysis window "
                f"{WINDOW[0]} to {WINDOW[1]}. Either the window is wrong or the date is "
                f"publication metadata and date_kind should say so.")

    out = {
        "built": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "timeline": {
            "anchors": anchors,
            "window": list(WINDOW),
            "hybridoma_days": 43,
            "hybridoma_note": "Mid-point of the 41-45 day range in E08 and the 42-43 day floor in E09.",
        },
        "questions": questions.get("questions", []),
        "evidence_version": evidence["version"],
        "max_total": MAX_TOTAL,
        "band_labels": bands_doc.get("labels", {}),
        "contributors": [{"file": p.name, "stem": p.stem} for p in files],
        "counts": {
            "hypotheses": len(rows),
            "scored": len(scored),
            "awaiting_judge": len(unscored),
            "superseded": sum(1 for r in rows if r["superseded"]),
        },
        "problems": problems,
        # The pack's internal change log is not published: ranked.json is public.
        "evidence": {k: v for k, v in evidence.items() if k != "changes"},
        "hypotheses": scored + unscored,
    }
    OUT.write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"wrote {OUT}")

    # The private asks go in a file of their own, NOT in ranked.json, which is public.
    # Where asks/ exists, both pages must be republished after a build: ranked.json to
    # the board, asks.json to the private asks page.
    if ASKDIR.exists():
        ASKS_OUT.write_text(json.dumps({
            "built": out["built"],
            "asks": asks,
            "open": sum(1 for a in asks if a.get("status", "open") == "open"),
            "problems": [p for p in problems if p.startswith("asks/")],
        }, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"wrote {ASKS_OUT}, {len(asks)} ask(s)")

    print(f"  {len(files)} archive file(s), {len(rows)} hypotheses, {len(scored)} scored")
    if problems:
        print(f"  {len(problems)} rule breach(es):")
        for p in problems:
            print(f"    - {p}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
