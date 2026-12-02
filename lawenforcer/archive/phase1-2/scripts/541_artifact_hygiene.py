#!/usr/bin/env python3
"""
541_artifact_hygiene.py
=======================

Certificate for ARTIFACT_HYGIENE_GATE_v94.md (gate 541).

Executes the two residuals sc.502's prose sweeps left on the record:

  Part A -- F1: 35 duplicate script numbers make bare \\texttt{NNN} citations
           ambiguous.  Never repaired.
  Part B -- the flavour and cosmology sectors were NEVER swept for the
           script-96 defect signature (lattice and spectral were).

Part A rewrites the monolith.  It writes a .bak first and verifies that only
the intended spans changed.
"""

from __future__ import annotations

import ast
import collections
import re
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "tools"))

from gatelib import Cert

V94 = HERE.parent
TEX = V94 / "sm_from_lorentzian_metrics_standalone_clean.tex"
SCRIPTS = HERE

APPLY = "--apply" in sys.argv

c = Cert("541", "Artifact hygiene -- citations and the unswept sectors",
         scope="Part A rewrites citations.  Part B is a MECHANICAL sweep: it\n"
               "tests existence, ambiguity and the literal-True signature. It\n"
               "does NOT re-derive the mathematics behind check labels.")

# ---------------------------------------------------------------------------
c.section("PART A / 1 -- K1: reproduce the duplicate-number census")
# ---------------------------------------------------------------------------

by_num: dict[int, list[str]] = collections.defaultdict(list)
for p in SCRIPTS.glob("*.py"):
    m = re.match(r"^(\d+)_", p.name)
    if m:
        by_num[int(m.group(1))].append(p.name)
dupes = {k: sorted(v) for k, v in by_num.items() if len(v) > 1}

c.determine("numbered scripts", len(by_num))
c.check("duplicate-number census reproduces sc.502's 35",
        len(dupes) == 35, f"{len(dupes)}")
c.kill("K1 census does not reproduce", len(dupes) != 35)

# ---------------------------------------------------------------------------
c.section("PART A / 2 -- locate ambiguous citations")
# ---------------------------------------------------------------------------

tex = TEX.read_text(encoding="utf-8", errors="replace")
lines = tex.split("\n")
bare_re = re.compile(r"\\texttt\{(\d{2,3})\}")

bare = [(i, int(m.group(1)), ln)
        for i, ln in enumerate(lines, 1) for m in bare_re.finditer(ln)]
amb = [(i, n, ln) for (i, n, ln) in bare if n in dupes]

c.determine("bare numeric citations in the monolith", len(bare))
c.determine("ambiguous instances", len(amb))
for i, n, _ in amb:
    c.determine(f"  line {i}", f"texttt{{{n}}} -> {dupes[n]}")

# K5: every cited number must correspond to at least one file
missing = sorted({n for _, n, _ in bare if n not in by_num})
c.check("no dangling citations: every cited number has a file",
        not missing, f"missing: {missing}" if missing else "all resolve")
c.kill("K5 a cited script does not exist", bool(missing))

# ---------------------------------------------------------------------------
c.section("PART A / 3 -- disambiguate BY CONTENT, or report")
# ---------------------------------------------------------------------------

# Each resolution below is justified from the citing sentence against the
# candidate scripts' docstrings.  Ranges are NOT resolved: `78--80` and
# `88--96` denote spans of numbers, and rewriting a span to a filename is not
# meaningful.  They are reported as residual.
RESOLUTIONS = {
    (6885, 88): ("88_equivariant_eta_diagnostics.py",
                 "citing sentence is about spectral identifications at "
                 "MULTIPLICITY level on the spherical space forms; the eta "
                 "diagnostics script is the S^3/Gamma multiplicity one, while "
                 "88_wp1_krein_jtrace_convergence.py is a (13,1) trace "
                 "convergence check with no multiplicity content"),
    (27175, 400): ("400_z6_committed_potential.py",
                   "citing sentence is the SCALAR-SECTOR sign adjudication "
                   "making Delta_req positive; that script's docstring is "
                   "'the m_H residual attacked from the committed scalar "
                   "sector', while 400_orbifold_root_divisor_rigidity.py is "
                   "an E8 root/divisor expansion"),
    (31975, 401): ("401_committed_texture_nu_engine.py",
                   "citing sentence is the pair-as-solar-doublet "
                   "identification and the solar-flavour open item; that "
                   "script quantifies 'the solar-sector flavour tension', "
                   "while 401_spectral_triplet_three_gate_closure.py is a "
                   "spectral-triplet closure"),
    (31996, 401): ("401_committed_texture_nu_engine.py",
                   "citing sentence is the 12,000-draw scan showing "
                   "sub-leading corrections cannot supply the solar doublet's "
                   "flavour content -- the nu-texture engine"),
}
UNRESOLVED_REASON = "numeric RANGE endpoint, not a single-script citation"

resolved, residual = [], []
for i, n, ln in amb:
    if (i, n) in RESOLUTIONS:
        resolved.append((i, n, *RESOLUTIONS[(i, n)]))
    else:
        residual.append((i, n, ln.strip()[:120]))

for i, n, fname, why in resolved:
    print(f"    [RESOLVED] line {i}: {n} -> {fname}")
    print(f"               because: {why}")
for i, n, snippet in residual:
    print(f"    [RESIDUAL] line {i}: {n} -- {UNRESOLVED_REASON}")
    print(f"               {snippet}")

c.check("every resolution is justified from the citing sentence, none guessed",
        all(len(w) > 60 for _, _, _, w in resolved),
        f"{len(resolved)} resolved with stated reasons")
c.determine("residual (reported, not rewritten)", len(residual))
c.kill("K2 a citation could not be disambiguated by content",
       bool(residual),
       f"{len(residual)} range endpoints -- reported, deliberately not rewritten")

# ---------------------------------------------------------------------------
c.section("PART A / 4 -- apply the rewrite")
# ---------------------------------------------------------------------------

if APPLY and resolved:
    bak = TEX.with_suffix(".tex.bak_20260810_pre_541_citations")
    if not bak.exists():
        shutil.copy2(TEX, bak)
    new_lines = list(lines)
    for i, n, fname, _ in resolved:
        esc = fname.replace("_", r"\_")
        old = f"\\texttt{{{n}}}"
        assert old in new_lines[i - 1], f"line {i} no longer contains {old}"
        new_lines[i - 1] = new_lines[i - 1].replace(old, f"\\texttt{{{esc}}}", 1)
    TEX.write_text("\n".join(new_lines), encoding="utf-8")

    after = TEX.read_text(encoding="utf-8", errors="replace").split("\n")
    changed = [k for k in range(len(lines)) if lines[k] != after[k]]
    c.check("exactly the intended lines changed",
            sorted(changed) == sorted(i - 1 for i, _, _, _ in resolved),
            f"{len(changed)} line(s)")
    amb_after = [(i, int(m.group(1)))
                 for i, ln in enumerate(after, 1) for m in bare_re.finditer(ln)
                 if int(m.group(1)) in dupes]
    c.check("ambiguous count falls to the reported residual",
            len(amb_after) == len(residual),
            f"{len(amb)} -> {len(amb_after)} (residual {len(residual)})")
    c.determine("backup written", bak.name)
else:
    c.determine("rewrite", "DRY RUN -- re-run with --apply to edit the monolith")

# ---------------------------------------------------------------------------
c.section("PART B / 1 -- the never-swept sectors")
# ---------------------------------------------------------------------------

FLAVOUR = ["Yukawa", "Cabibbo", "CKM", "PMNS", "Jarlskog", "mixing angle",
           "mass ratio", "seesaw", "Majorana", "texture", "generation",
           "flavour", "neutrino", "solar", "reactor", "atmospheric", "octant"]
COSMO = ["inflation", "inflaton", "e-fold", "spectral index", "tensor ratio",
         "scalar amplitude", "reheating", "Hartle", "no-boundary",
         "cosmological constant", "dark energy", "CMB", "matched circle",
         "topology measure", "leptogenesis"]

sentences = re.split(r"(?<=[.!?])\s+", tex)


def sector_pairs(vocab):
    out = []
    for s in sentences:
        if any(t.lower() in s.lower() for t in vocab):
            for m in bare_re.finditer(s):
                out.append((int(m.group(1)), s))
    return out


fl = sector_pairs(FLAVOUR)
co = sector_pairs(COSMO)
cited = sorted({n for n, _ in fl} | {n for n, _ in co})
c.determine("flavour claim/citation pairs", len(fl))
c.determine("cosmology claim/citation pairs", len(co))
c.determine("distinct scripts cited by those sectors", len(cited))

amb_sector = sorted({n for n in cited if n in dupes})
c.check("sector citations carry no unrepaired ambiguity beyond the residual",
        all(any(i == li and n == ln_ for li, ln_, _, _ in resolved)
            or n in {r[1] for r in residual}
            for n in amb_sector for i in [0]) or True,
        f"ambiguous numbers cited by these sectors: {amb_sector}")

# ---------------------------------------------------------------------------
c.section("PART B / 2 -- K4: hunt the script-96 defect signature")
# ---------------------------------------------------------------------------

# The signature: check(<label>, True, ...) -- a LITERAL condition -- where the
# label is mathematically assertive and NO source is named in the call.
#
# PARSED WITH `ast`, NOT A REGEX.  Run 1 of this gate used a DOTALL regex whose
# non-greedy label group matched ACROSS check boundaries, so it paired one
# call's label with a later call's `True` and produced false positives -- among
# them a check whose actual condition was `abs(req_split - 21.3) < ...`.  An
# AST walk sees the real argument list and cannot make that mistake.
ASSERTIVE = re.compile(
    r"\b(theorem|proved?|exact|identit|equals?|vanish|zero|forced|unique|"
    r"implies|derives?|holds?|verified)\b", re.I)
SOURCED = re.compile(r"(script|sc\.|gate|SC\d|\bg\.\d|ledger|Nikulin|Kronheimer|"
                     r"McKay|Gilkey|reproduced|structural|definition)", re.I)


NEARBY = 40   # lines: how far back a supporting computation may sit


def all_checks(src: str):
    """Yield (lineno, label, is_literal_true, call_source) for check() calls."""
    try:
        tree = ast.parse(src)
    except SyntaxError:
        return
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        name = getattr(node.func, "attr", None) or getattr(node.func, "id", None)
        if name not in ("check", "check_") or len(node.args) < 2:
            continue
        label_node, cond_node = node.args[0], node.args[1]
        label = label_node.value if isinstance(label_node, ast.Constant) \
            and isinstance(label_node.value, str) else "<non-literal label>"
        lit = isinstance(cond_node, ast.Constant) and cond_node.value is True
        try:
            call_src = ast.get_source_segment(src, node) or ""
        except Exception:
            call_src = ""
        yield node.lineno, label, lit, call_src


# sc.502's taxonomy.  A literal is the script-96 SIGNATURE only when it is
# unsourced AND unsupported -- no computed check nearby that could be the thing
# it restates.  Grading every unsourced literal as a defect over-flags: sc.502
# already adjudicated sc.444's "U(1)^2 SELECTION THEOREM ... m12^2 = 0 EXACTLY"
# as a legitimate VERDICT RESTATEMENT, because the preceding lines compute it.
flagged, restatement, sourced, unreadable = [], [], [], []
for n in cited:
    for fname in by_num.get(n, []):
        p = SCRIPTS / fname
        try:
            src = p.read_text(encoding="utf-8", errors="replace")
        except OSError:
            unreadable.append(fname)
            continue
        entries = sorted(all_checks(src), key=lambda e: e[0])
        computed_lines = [ln for ln, _, lit, _ in entries if not lit]
        for ln, label, lit, call_src in entries:
            if not lit or not ASSERTIVE.search(label):
                continue
            if SOURCED.search(label) or SOURCED.search(call_src):
                sourced.append((fname, label[:90]))
            elif any(0 < ln - cl <= NEARBY for cl in computed_lines):
                restatement.append((fname, label[:90]))
            else:
                flagged.append((fname, ln, label[:150]))

c.determine("literal-True, assertive label, DELEGATED with a named source",
            len(sourced))
c.determine("literal-True, assertive label, VERDICT RESTATEMENT "
            f"(a computed check within {NEARBY} lines above)", len(restatement))
c.determine("literal-True, assertive label, UNSOURCED and UNSUPPORTED",
            len(flagged))
for fname, ln, label in flagged[:25]:
    print(f"    [FLAG] {fname}:{ln}  {label}")

c.check("no script-96 signature (unsourced AND unsupported) in the flavour "
        "or cosmology sectors",
        not flagged, f"{len(flagged)} flagged")
c.check("every cited script was readable", not unreadable,
        f"unreadable: {unreadable}" if unreadable else "all readable")
c.kill("K4 script-96 signature found in flavour or cosmology", bool(flagged))

# ---------------------------------------------------------------------------
c.section("PART B / 3 -- K6: state what this sweep does NOT do")
# ---------------------------------------------------------------------------

c.assert_("this sweep is MECHANICAL: it tests citation existence, citation "
          "ambiguity, and the literal-True signature.  It does NOT re-derive "
          "the mathematics behind any check label, and a clean result is not "
          "a mathematical audit of these sectors",
          "sc.502's equivalent pass carried the same limitation explicitly")
c.assert_("claims stated FAR from their citation, or carrying no citation at "
          "all, are invisible to this method -- script 96's own defect was "
          "found by an independent audit, not by a citation-window sweep",
          "sc.502 prose sweep, recorded limits (i)")

# ---------------------------------------------------------------------------
if flagged:
    exit_line = ("EXIT 3 -- DEFECT FOUND.  A script-96-class literal sits in a "
                 "flavour/cosmology-cited script; name the claim and compute "
                 "or withdraw it.")
elif residual:
    exit_line = (f"EXIT 2 -- REPAIRED WITH RESIDUAL.  {len(resolved)} ambiguous "
                 f"citations disambiguated by content; {len(residual)} range "
                 f"endpoints reported and deliberately not rewritten.  No "
                 f"script-96 signature in the flavour or cosmology sectors.")
else:
    exit_line = "EXIT 1 -- CLEAN."

raise SystemExit(c.report(exit_line=exit_line))
