#!/usr/bin/env python3
"""Generate STATUS.md -- the current state of the corpus, derived not typed.

The file this replaces, START_HERE.md, was hand-maintained.  On 2026-08-17 it
presented gates 584-605 as the frontier while the index already held 632 and
the deposit was at 649: 44 gates of drift, because a human had to remember to
edit it.  Everything here is read from canon/gates.json, the ledgers and the
build artefacts, so the only way for it to go stale is to not run it.

Usage:
    python scripts/tools/build_status.py            # write STATUS.md
    python scripts/tools/build_status.py --check    # non-zero if out of date
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from datetime import date
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gatelib import V94, doc_paths, find_doc  # noqa: E402

OUT = V94 / "../record/STATUS_generated.md"
GATES_JSON = V94 / "canon" / "gates.json"
MONO_TEX = V94 / "paper" / "sm_from_lorentzian_metrics_standalone_clean.tex"
MONO_PDF = V94 / "paper" / "sm_from_lorentzian_metrics_standalone_clean.pdf"

READING_A = V94 / "../papers/reading_A"
ROUTE = V94 / "../../code"
DATE_RE = re.compile(r"(\d{4}-\d\d-\d\d)")

# The canon was last extended on 2026-09-09.  The blurbs say how far each
# document reaches; START_HERE.md carries everything after that.
CANON_DOCS = [
    ("PROGRAMME_STATUS_2026-09-07.md", "whole-construction synthesis of phase II; covers the passes up to 9 Sep 16:02 only -- see START_HERE.md for everything later"),
    ("CONSTRUCTION_CORRECTIONS_2026-09-07.md", "normative correction supplement (dated sections to 8 Sep); supersedes affected closure claims"),
    ("CLASSICAL_REFERENCE_MODEL_2026-09-08.md", "specification of the selected classical model S2"),
    ("FOUNDATION_CONTRACT_v94.md", "normative dependency ledger for phase-I claims"),
    ("PREDICTIONS_LEDGER_v94.md", "predictions and negatives by row; lacks the phase-II negatives"),
    ("LOGICAL_CHAIN_v94.md", "historical whole-chain map; self-declared stale"),
    ("CURRENT_STATE_LEDGER.md", "historical running-state detail; partly stale"),
    ("GATE_INDEX.md", "every gate document and its status banner"),
    ("SCRIPT_NUMBER_LEDGER.md", "prose verdict per script, newest first"),
]


def dated_docs(folder: Path, since: str = "") -> list[tuple[str, Path]]:
    """(date-in-name, path) for the top-level .md files of a folder."""
    out = []
    for p in folder.glob("*.md"):
        m = DATE_RE.search(p.name)
        if m and m.group(1) >= since:
            out.append((m.group(1), p))
    return sorted(out)


def matching_build_record(src: str, pdf: str) -> tuple[Path, dict] | None:
    """The monolith build record whose hashes match the working source and PDF.

    Sorted by name, not mtime, so the answer survives a fresh clone.  A record
    that will not parse is skipped rather than failing the whole report.
    """
    for rec in sorted((V94 / "paper").glob("MONOLITH_*BUILD*.json")):
        try:
            data = json.loads(rec.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if isinstance(data, dict) and data.get("source_sha256") == src \
                and data.get("pdf_sha256") == pdf:
            return rec, data
    return None


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pdf_pages(p: Path) -> int | None:
    """Page count from the PDF page tree.

    Reads /Type /Pages ... /Count N objects and takes the largest, which is
    the root of the tree.  Crude, but it avoids a dependency and the corpus
    only ever produces single-root documents from tectonic.
    """
    if not p.exists():
        return None
    try:
        from pypdf import PdfReader
        return len(PdfReader(str(p)).pages)
    except (ImportError, OSError, ValueError):
        pass
    blob = p.read_bytes()
    counts = [int(m.group(1)) for m in
              re.finditer(rb"/Type\s*/Pages[^>]*?/Count\s+(\d+)", blob, re.S)]
    counts += [int(m.group(1)) for m in
               re.finditer(rb"/Count\s+(\d+)[^>]*?/Type\s*/Pages", blob, re.S)]
    return max(counts) if counts else None


def main() -> int:
    check = "--check" in sys.argv
    if not GATES_JSON.exists():
        print("canon/gates.json missing -- run build_gate_index.py first")
        return 1
    records = json.loads(GATES_JSON.read_text(encoding="utf-8"))
    gates = [r for r in records if r["kind"] == "gate"]
    numbered = sorted((r for r in gates if r.get("gate")),
                      key=lambda r: -r["gate"])

    by_status: dict[str, int] = {}
    for r in gates:
        by_status[r["status"]] = by_status.get(r["status"], 0) + 1

    L: list[str] = []
    add = L.append
    add("# Status")
    add("")
    add(f"*Generated {date.today().isoformat()} by "
        "`scripts/tools/build_status.py`. Do not hand-edit -- regenerate.*")
    add("")
    add("This file reports state. For the story, where things stand and what "
        "to read first, see [START_HERE.md](START_HERE.md); for every paper and "
        "its freshness, [PAPERS.md](PAPERS.md); for conventions, "
        "[README.md](README.md).")
    add("")

    # ---- frontier ------------------------------------------------------
    corrections = V94 / "canon" / "CONSTRUCTION_CORRECTIONS_2026-09-07.md"
    if corrections.exists():
        add("**Construction corrections (7 September 2026).** Read the "
            "[normative supplement](canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md) "
            "before historical gate verdicts: curvature normalization, physical "
            "strong CP, spectral moments and numerical certification have been "
            "corrected. Passing finite diagnostics does not close the physical "
            "or analytical proof obligations.")
        add("")
    if numbered:
        top = numbered[0]
        add("## Frontier")
        add("")
        add(f"**Gate {top['gate']}** -- {top['title']}  ")
        add(f"*{top.get('date') or 'undated'}* &middot; "
            f"`{top['file']}`")
        if top.get("exit"):
            add("")
            add(f"> {top['exit']}")
        add("")
        nxt = top["gate"] + 1
        add(f"Next gate number: **{nxt}**.")
        add("")

    # ---- after the frontier ----------------------------------------------
    add("## After the numbered frontier")
    add("")
    add("No gate has been opened since the frontier above; the research "
        "continued outside the gate series. [START_HERE.md](START_HERE.md) "
        "states where it stands and which documents supersede which.")
    add("")
    add("| phase | dated documents | where | newest |")
    add("|---|---|---|---|")
    phase2 = dated_docs(V94 / "audits", since="2026-09-07")
    if phase2:
        last = phase2[-1][0]
        newest = sorted(p.name for d, p in phase2 if d == last)
        add(f"| II. construction passes | {len(phase2)} `.md`, "
            f"{phase2[0][0]} to {last} | `audits/`; canonical synthesis "
            "`canon/PROGRAMME_STATUS_2026-09-07.md` (to 9 Sep 16:02) | "
            f"{len(newest)} dated {last} |")
    route = dated_docs(ROUTE) if ROUTE.is_dir() else []
    if route:
        last = route[-1][0]
        heads = sorted(p.name for d, p in route
                       if d == last and p.name.startswith(("SUMMARY", "AUDIT")))
        shown = ", ".join(f"`{n}`" for n in heads) or f"{last}"
        add(f"| IV. spectral route (**active**) | {len(route)}, "
            f"{route[0][0]} to {last} | "
            "[`spectral_route_2026-09/`](spectral_route_2026-09/README.md); "
            "its `notes/` also hold the undated phase-III critique of 14 Sep | "
            f"{shown} |")
    add("")

    # ---- artefacts -----------------------------------------------------
    add("## Canonical artefacts")
    add("")
    add("| artefact | where | detail |")
    add("|---|---|---|")
    mono_src = sha256(MONO_TEX) if MONO_TEX.exists() else ""
    mono_pdf = sha256(MONO_PDF) if MONO_PDF.exists() else ""
    match = matching_build_record(mono_src, mono_pdf) if mono_pdf else None
    if MONO_TEX.exists():
        # Page count from the matching build record: pdf_pages() needs pypdf
        # for this file (its page tree is inside object streams), and pypdf is
        # not a pinned dependency.
        pages = (match[1].get("pages") if match else None) or pdf_pages(MONO_PDF)
        add(f"| monolith source | `paper/{MONO_TEX.name}` | "
            f"{MONO_TEX.stat().st_size // 1024} KB |")
        add(f"| monolith PDF | `paper/{MONO_PDF.name}` | "
            f"{pages if pages else '?'} pages, "
            f"sha256 `{mono_pdf[:12]}...` |")
    dep = V94 / "publication" / "monolith" / "metric_bundle_SM_v94.zip"
    if dep.exists():
        add(f"| deposit bundle | `publication/monolith/{dep.name}` | "
            f"{dep.stat().st_size // (1024 * 1024)} MB, "
            f"sha256 `{sha256(dep)[:12]}...` |")
    ra_pdf = READING_A / "main.pdf"
    if ra_pdf.exists():
        built = date.fromtimestamp(ra_pdf.stat().st_mtime).isoformat()
        newer = [p.name for p in READING_A.glob("*.tex")
                 if p.stat().st_mtime > ra_pdf.stat().st_mtime]
        fresh = ("sources newer than the PDF: " + ", ".join(sorted(newer))
                 if newer else "no source is newer than the PDF")
        pages = pdf_pages(ra_pdf)
        add(f"| Reading A (active paper) | "
            f"`spectral_route_2026-09/paper_reading_A/main.pdf` | "
            f"{pages if pages else '?'} pages, built {built}; {fresh} "
            "(file times, so only meaningful in a working copy) |")
    add("")
    add("There is exactly one working copy of the monolith, in `paper/`. "
        "The deposit zip is a frozen snapshot and is not edited in place. "
        "[PAPERS.md](PAPERS.md) registers every other paper, and records "
        "what the Reading A draft does not yet contain.")
    add("")
    if (MONO_TEX.exists() and MONO_PDF.exists()
            and MONO_TEX.stat().st_mtime > MONO_PDF.stat().st_mtime):
        add("**PDF freshness:** the monolith source is newer than the "
            "bundled PDF. Read the source and current correction supplement; "
            "the older PDF does not include all live repairs. Rebuilt "
            "verification artifacts and remaining layout issues are recorded "
            "in the dated repair audit.")
        add("")

    if match:
        rec, data = match
        add("**Working PDF provenance:** source and PDF hashes match the "
            f"build record [`{rec.name}`](paper/{rec.name}) "
            f"({data.get('pages', '?')} pages). The deposited archive remains "
            "a separate frozen snapshot.")
        add("")
    elif MONO_TEX.exists():
        add("**Working PDF provenance:** no `paper/MONOLITH_*BUILD*.json` record "
            "matches the working source and PDF. Record the build before "
            "citing the PDF.")
        add("")

    # ---- canon ---------------------------------------------------------
    add("## The canon (phases I-II, last extended 2026-09-09)")
    add("")
    add("| document | vintage | what it gives you |")
    add("|---|---|---|")
    for name, blurb in CANON_DOCS:
        p = find_doc(name)
        when = (date.fromtimestamp(p.stat().st_mtime).isoformat()
                if p else "MISSING")
        loc = f"`canon/{name}`" if p else f"~~{name}~~"
        add(f"| {loc} | {when} | {blurb} |")
    add("")

    # ---- status roll-up ------------------------------------------------
    add("## Gate status roll-up")
    add("")
    # The index states its own generation date in GATE_INDEX.md's header; an
    # mtime would become the checkout date in a fresh clone.
    idx_md = V94 / "canon" / "GATE_INDEX.md"
    idx_when = ""
    if idx_md.exists():
        head = idx_md.read_text(encoding="utf-8", errors="replace")[:400]
        m = re.search(r"\*Generated (\d{4}-\d\d-\d\d)", head)
        idx_when = m.group(1) if m else ""
    add(f"{len(gates)} gate records; {len(numbered)} carry a gate number. "
        + (f"Read from `canon/gates.json`, generated {idx_when}: it counts "
           if idx_when else "Read from `canon/gates.json`, which counts ")
        + "the phase-I corpus only, and re-running `build_gate_index.py` "
          "rewrites two canon files, so do it deliberately (see README.md).")
    add("")
    add("| status | count |")
    add("|---|---|")
    for k in ("RETRACTED", "VOID", "STALE", "SUPERSEDED", "unmarked"):
        if k in by_status:
            add(f"| {k} | {by_status[k]} |")
    add("")
    unmarked = by_status.get("unmarked", 0)
    if unmarked:
        add(f"> **{unmarked} documents carry no status banner.** That is not a "
            "claim they are live -- it is the gap the index exists to expose. "
            "Do not trust an unbannered document to be current without "
            "checking it against the foundation contract.")
        add("")

    # ---- recent --------------------------------------------------------
    add("## Ten most recent gates")
    add("")
    add("| gate | date | status | title |")
    add("|---|---|---|---|")
    for r in numbered[:10]:
        st = "" if r["status"] == "unmarked" else f"**{r['status']}**"
        add(f"| {r['gate']} | {r.get('date') or ''} | {st} | {r['title']} |")
    add("")

    # ---- corpus shape --------------------------------------------------
    counts: dict[str, int] = {}
    for p in doc_paths():
        rel = p.parent.relative_to(V94).as_posix() or "."
        counts[rel] = counts.get(rel, 0) + 1
    add("## Corpus shape (the phase I-II document directories)")
    add("")
    add("`gatelib.DOC_DIRS` scans these only. The active line of work in "
        "`spectral_route_2026-09/` and the reading lists in `context/` are "
        "deliberately outside it.")
    add("")
    add("| directory | documents |")
    add("|---|---|")
    for k in sorted(counts):
        add(f"| `{k}/` | {counts[k]} |")
    add("")

    # ---- context packs -------------------------------------------------
    from context_pack import packs, resolve  # noqa: E402  (same directory)
    pk = packs()
    if pk:
        unresolved = sum(len(resolve(p)[1]) for p in pk)
        names = ", ".join(f"`{p.stem}`" for p in pk)
        add("## Context packs")
        add("")
        add(f"{len(pk)} reading lists in `context/` ({names}); "
            + ("every entry resolves." if not unresolved
               else f"**{unresolved} entries do not resolve** -- run "
                    "`python scripts/tools/context_pack.py --check`."))
        add("")

    text = "\n".join(L) + "\n"

    if check:
        cur = OUT.read_text(encoding="utf-8") if OUT.exists() else ""
        # The generation date changes daily; compare everything else.
        strip = lambda s: re.sub(r"\*Generated \d{4}-\d\d-\d\d", "", s)
        if strip(cur) != strip(text):
            print("STATUS.md is out of date -- run build_status.py")
            return 1
        print("STATUS.md is current")
        return 0

    # newline="\n" so the bytes do not depend on the platform: .gitattributes
    # pins every file with `* -text`.
    OUT.write_text(text, encoding="utf-8", newline="\n")
    print(f"wrote {OUT.relative_to(V94)}"
          + (f"  (frontier: gate {numbered[0]['gate']})" if numbered else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
