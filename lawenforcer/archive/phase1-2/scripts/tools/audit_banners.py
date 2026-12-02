#!/usr/bin/env python3
"""Find gate documents that the corpus says are dead but that carry no banner.

The gate index reports ~427 documents with no status banner.  Bannering all
of them by hand would be wrong as well as infeasible: the convention is that
live documents need no banner, so most of that number is not a defect.  The
documents that matter are the ones where some *other* document already records
a retraction, supersession or withdrawal that the subject document itself does
not admit.  Those are the ones that mislead a reader who opens them directly.

This script does not judge.  It gathers the evidence already written down --
"g.533/534 ... are RETRACTED", "560 retracted 558 same-session" -- and reports
each unbannered gate document alongside the sentences elsewhere that talk
about it.  Adjudication stays human.

Usage:
    python scripts/tools/audit_banners.py             # ranked candidate list
    python scripts/tools/audit_banners.py --gate 558  # evidence for one gate
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gatelib import V94, doc_paths  # noqa: E402

GATES_JSON = V94 / "canon" / "gates.json"

# This tool writes its own findings into audits/BANNER_AUDIT_QUEUE_*.md, and
# those findings are sentences full of gate numbers next to kill words.  Left
# in the corpus scan they come back as evidence on the next run -- the queue
# accusing every gate it had already listed.  Generated snapshots are never
# evidence about anything.
SELF_GENERATED = ("BANNER_AUDIT_QUEUE", "GATE_INDEX.md", "../record/STATUS_generated.md")


def evidence_sources():
    return [p for p in doc_paths()
            if not any(k in p.name for k in SELF_GENERATED)]


ADJUDICATIONS = V94 / "audits" / "banner_adjudications.json"


def adjudicated() -> dict[int, tuple[str, str]]:
    """Gates already ruled on, so the queue shows only NEW work.

    Every gate cleared as live -- 34 of them, nearly all documents that
    PERFORM a retraction rather than suffer one -- would otherwise reappear
    on every run, and a reader could not tell a fresh finding from one
    already dismissed twice.  The ledger is hand-maintained; deleting an
    entry puts that gate back in the queue.
    """
    if not ADJUDICATIONS.exists():
        return {}
    raw = json.loads(ADJUDICATIONS.read_text(encoding="utf-8"))
    out: dict[int, tuple[str, str]] = {}
    for verdict in ("bannered", "live", "deferred"):
        for k, why in raw.get(verdict, {}).items():
            out[int(k)] = (verdict, why)
    return out

# Words that, said ABOUT a gate, mean that gate is no longer good.
#
# NOT "RETRACT\w*".  This corpus is full of algebraic topology, where a
# "retract" is a map, not a withdrawal -- "the computed Z/3-retract", "via the
# retract + g.565".  Matching the bare noun put gates 555, 565 and 566 on the
# candidate list for doing nothing but existing near a retract.  Only the
# verb and the noun-of-action forms count.
KILL = r"(?:RETRACTED|RETRACTS|RETRACTION\w*|SUPERSED\w*|WITHDRAW\w*|" \
       r"VOIDED|OBSOLETE|REVERSED|OVERTURNED|FALSIFIED|CORRECTED|RESCINDED)"

# How a gate gets referred to: "gate 558", "g.558", "sc.558", "SC558".
# A bare "\b558\b" is NOT accepted.  The first version allowed it and returned
# 152 candidates, nearly all of them tables where the number was a row index,
# a page count or a coefficient.  A status word has to be near an explicit
# gate/script marker to count as evidence about that gate.
def gate_refs(n: int) -> re.Pattern:
    return re.compile(rf"\b(?:gates?|g|sc|scripts?)\.?\s*{n}\b", re.IGNORECASE)


KILL_RE = re.compile(KILL, re.IGNORECASE)
SENT_SPLIT = re.compile(r"(?<=[.;!?])\s+|\n\n+")

GATE = r"(?:gates?|g|sc|scripts?)\.?\s*"


def sentences(text: str) -> list[str]:
    return [s.strip() for s in SENT_SPLIT.split(text) if s.strip()]


ANY_GATE_RE = re.compile(r"\b(?:gates?|g|sc|scripts?)\.?\s*(\d{2,4})\b", re.I)
# Referring to a gate without saying anything about its health.
NEUTRAL_RE = re.compile(
    r"\b(?:consumes?|consuming|follows?|following|see|cf|per|uses?|using|"
    r"builds?\s+on|extends?|inherits?|cites?|companion\s+to|"
    r"as\s+in|reported\s+in|recorded\s+in)\b", re.I)


def attributed(sentence: str, n: int) -> bool:
    """Does a kill word in this sentence actually attach to gate n?

    Sentences in this corpus routinely name several gates at once -- "gate 566
    (the exhibited skeleton ...), gate 565 (the EXHIBITED Z/9 ...)" -- and the
    first version credited every kill word to every gate mentioned.  That is
    what put live frontier gates (591-599, 638-647) on the candidate list.

    Attribute each kill word to the NEAREST gate reference at or before it.
    If another gate sits between gate n and the kill word, the kill is that
    other gate's business, not n's.
    """
    refs = [(m.start(), int(m.group(1))) for m in ANY_GATE_RE.finditer(sentence)]
    if not refs:
        return False
    for km in KILL_RE.finditer(sentence):
        before = [r for r in refs if r[0] <= km.start()]
        nearest = before[-1] if before else min(refs, key=lambda r: r[0])
        if nearest[1] != n:
            continue
        # A neutral verb between the reference and the kill word means the
        # sentence is citing n, not condemning it.
        span = sentence[nearest[0]:km.start()]
        if NEUTRAL_RE.search(span):
            continue
        return True
    return False


def verdict(sentence: str, n: int) -> str | None:
    """Classify what a sentence says about gate n: WHOLE, PARTIAL, or None.

    Direction and scope both matter, and getting either wrong produces a
    banner on a live document -- worse than leaving it unmarked.

    Direction: "superseded BY gate 560" makes 560 the killer.  The first
    version of this script read those sentences as evidence against 560 and
    proposed retracting the very gate that did the retracting.

    Scope: "Gate 550's epsilon-caveat is retracted" withdraws one caveat, not
    the document.  Possessive and part-of constructions are reported as
    PARTIAL so a human decides whether the remainder still stands.
    """
    s = re.sub(r"\s+", " ", sentence)

    # The kill word must actually attach to n, not to a neighbour it is
    # merely mentioned alongside.
    if not attributed(s, n):
        return None

    # n named as the agent of the kill -> says nothing about n's own status.
    if re.search(rf"(?:by|per|under|in|at)\s+{GATE}{n}\b", s, re.I):
        return None
    if re.search(rf"{GATE}{n}\s+(?:{KILL})", s, re.I) and \
       re.search(rf"{GATE}{n}\s+(?:retracts|supersedes|withdraws|corrects|"
                 rf"voids|reverses|overturns)\b", s, re.I):
        return None

    # Possessive or partitive -> a named sub-claim, not the document.
    if re.search(rf"{GATE}{n}(?:'s|’s)\b", s, re.I):
        return "PARTIAL"
    if re.search(rf"(?:part|section|§|exit|clause|caveat|flag|row|step)\s*"
                 rf"\w*\s*of\s+{GATE}{n}\b", s, re.I):
        return "PARTIAL"

    return "WHOLE"


HEAD_LINES = 15
DISCLOSURE = re.compile(
    r"RETRACT|WITHDRAW|SUPERSED|STALE|VOID|OBSOLETE|CORRECT|RESCIND", re.I)


def undisclosed() -> int:
    """Documents that admit a status in their head but in unreadable wording.

    This is the failure mode that produced the 2026-08-17 batch.  Gate 353
    opened with "**RETRACTION NOTICE (2026-07-27, Gate 355).**" and gate 88
    with "**SUPERSESSION NOTE**"; both were properly disclosed to a human and
    completely invisible to build_gate_index.py, whose STATUS_WORDS are
    RETRACTED / VOID / STALE / SUPERSEDED / PARTLY STALE.  Seven documents had
    drifted that way.

    Expect false positives: a document that *performs* a retraction ("Withdraws:
    Gate 372's B6 flag") reads the same at this resolution.  Direction is not
    decidable from the head alone, so this reports and does not judge.
    """
    records = json.loads(GATES_JSON.read_text(encoding="utf-8"))
    ruled = adjudicated()
    cleared_files = set(
        json.loads(ADJUDICATIONS.read_text(encoding="utf-8")).get(
            "live_files", {})) if ADJUDICATIONS.exists() else set()
    unmarked = {r["file"] for r in records
                if r["kind"] == "gate" and r["status"] == "unmarked"
                and r.get("gate") not in ruled
                and r["file"] not in cleared_files}
    rows = []
    for p in doc_paths():
        if p.name not in unmarked:
            continue
        head = p.read_text(encoding="utf-8", errors="replace").split("\n")
        for line in head[:HEAD_LINES]:
            s = line.strip()
            if (s.startswith(("#", ">", "**"))) and DISCLOSURE.search(s):
                rows.append((p.name, re.sub(r"\s+", " ", s)[:120]))
                break
    print(f"{len(rows)} unbannered documents use status language in their "
          f"first {HEAD_LINES} lines.\nSome will be documents that retract "
          f"OTHERS -- read before bannering.\n")
    for name, s in sorted(rows):
        print(f"--- {name}\n    {s}")
    return 0


def main() -> int:
    if "--undisclosed" in sys.argv:
        return undisclosed()
    only = None
    if "--gate" in sys.argv:
        only = int(sys.argv[sys.argv.index("--gate") + 1])

    records = json.loads(GATES_JSON.read_text(encoding="utf-8"))
    gates = [r for r in records if r["kind"] == "gate" and r.get("gate")]
    unmarked = {r["gate"]: r for r in gates if r["status"] == "unmarked"}
    ruled = adjudicated()
    if only:
        unmarked = {k: v for k, v in unmarked.items() if k == only}
    else:
        skipped = sorted(set(unmarked) & set(ruled))
        unmarked = {k: v for k, v in unmarked.items() if k not in ruled}
        if skipped:
            byv: dict[str, int] = {}
            for g in skipped:
                byv[ruled[g][0]] = byv.get(ruled[g][0], 0) + 1
            summary = ", ".join(f"{n} {v}" for v, n in sorted(byv.items()))
            print(f"{len(skipped)} gates suppressed by "
                  f"audits/banner_adjudications.json ({summary}).")
            print("Everything below is UNRULED. Use --gate N to see a ruled "
                  "one anyway." + chr(10))

    # Index every sentence containing a kill word, once.
    kill_sentences: list[tuple[str, str]] = []
    for p in evidence_sources():
        try:
            text = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            continue
        for s in sentences(text):
            if KILL_RE.search(s) and len(s) < 600:
                kill_sentences.append((p.name, s))

    hits: dict[int, list[tuple[str, str, str]]] = {}
    for n, rec in unmarked.items():
        pat = gate_refs(n)
        for fname, s in kill_sentences:
            if fname == rec["file"]:
                continue  # a doc talking about itself is handled by its banner
            if not pat.search(s):
                continue
            v = verdict(s, n)
            if v:
                hits.setdefault(n, []).append((v, fname, s))

    if not hits:
        print("no unbannered gate document is described as dead elsewhere")
        return 0

    whole = {n: e for n, e in hits.items() if any(v == "WHOLE" for v, _, _ in e)}
    partial = {n: e for n, e in hits.items() if n not in whole}

    def show(title: str, group: dict, want: str) -> None:
        ranked = sorted(group.items(), key=lambda kv: (-len(kv[1]), -kv[0]))
        print(f"\n{'=' * 74}\n{title}  ({len(ranked)} documents)\n{'=' * 74}")
        for n, evid in ranked:
            rec = unmarked[n]
            ev = [e for e in evid if e[0] == want] or evid
            print(f"\n--- gate {n}  {rec['file']}")
            print(f"    {rec['title'][:96]}")
            for _, fname, s in ev[:3]:
                flat = re.sub(r"\s+", " ", s)[:200]
                print(f"    [{fname}] {flat}")
            if len(ev) > 3:
                print(f"    ... and {len(ev) - 3} more")

    show("WHOLE-DOCUMENT KILL CLAIMED ELSEWHERE -- banner these first",
         whole, "WHOLE")
    show("PARTIAL: a named sub-claim was withdrawn, document may still stand",
         partial, "PARTIAL")
    print(f"\n{'=' * 74}")
    print(f"{len(whole)} whole-document candidates, {len(partial)} partial.")
    print("Neither list is a verdict. Read the document before bannering it.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

