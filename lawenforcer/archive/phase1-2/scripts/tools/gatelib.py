#!/usr/bin/env python3
"""
gatelib.py  --  shared primitives for gate certificates.

WHY THIS EXISTS
---------------
Four probe defects in two days, every one of the same shape: a hand-rolled
regex looser or subtler than the claim it was testing, while the underlying
CONTENT was fine.

  gate 522  pattern expected `R}` where the source closes inline maths `R\\)`
  gate 535  asserted convergence "from below"; it converges from above
  gate 537  matched `brane-localised` anywhere, including descriptive prose
  index     matched status words in prose, flagging the README as RETRACTED

The primitives here make those specific mistakes hard rather than easy:
LaTeX-tolerant matching, explicit convergence direction, and precision helpers
that force a decision about how tight a match should be.

It also carries the three-way reporting idiom the 522+ arc settled on:

  check()      a COMPUTED condition            -> [PASS] / [FAIL]
  determine()  a recorded value, not graded    -> [DETERMINATION]
  assert_()    delegated/definitional, sourced -> [ASSERT]

Computed and asserted results are tallied SEPARATELY, so an N/N total can never
silently conflate a computation with an assertion -- the defect signature that
let script 96's hardcoded pass survive until an independent audit found it.

Usage
-----
    from gatelib import Cert, tex

    c = Cert("536", "The A2+A2 Nikulin glue check")
    c.check("index is 3", idx == 3, f"{idx}")
    c.determine("isotropic elements", len(iso))
    c.assert_("Kronheimer attaches one ALE space per Gamma", "Kronheimer 1989")
    raise SystemExit(c.report(exit_line="EXIT 2 -- premise (b) confirmed"))
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

V94 = Path(__file__).resolve().parent.parent.parent

# --------------------------------------------------------------------------
# document location
# --------------------------------------------------------------------------
# Until 2026-08-17 every document and the monolith sat loose in the v94 root,
# so the tools could just glob "*.md" and open (V94 / name).  The corpus is
# now foldered (canon/, gates/NNN-NNN/, topics/, workplans/, audits/, paper/)
# and both lookups have to search.  Basenames stayed unique across the move,
# which is what lets a name-only lookup remain well defined.
#
# _archive/ and tmp/ are excluded deliberately: they hold superseded copies
# under the *same* basenames, and letting those shadow the live documents is
# exactly how a stale file gets read as current.
DOC_DIRS = ("canon", "gates", "topics", "workplans", "audits", "ledger")
PAPER_DIRS = ("paper", "")
EXCLUDED = ("_archive", "tmp", "archive", "verification", "output")


def doc_paths() -> list[Path]:
    """Every live markdown document, foldered layout or flat."""
    out = [p for p in V94.glob("*.md") if p.is_file()]
    for d in DOC_DIRS:
        out.extend(p for p in (V94 / d).rglob("*.md") if p.is_file())
    return sorted(out)


def find_doc(name: str) -> Path | None:
    """Resolve a bare basename to its live path, or None."""
    for p in doc_paths():
        if p.name == name:
            return p
    return None


def find_asset(name: str) -> Path:
    """Resolve a non-markdown asset (the monolith .tex, gates.json).

    Raises FileNotFoundError with the searched roots rather than returning a
    path that does not exist, so a mislaid file fails loudly at the call site.
    """
    for d in PAPER_DIRS + ("canon",):
        p = (V94 / d / name) if d else (V94 / name)
        if p.exists():
            return p
    raise FileNotFoundError(
        f"{name!r} not found under {V94} in {PAPER_DIRS + ('canon',)}")


__all__ = ["Cert", "tex", "norm", "converges_to", "monotone",
           "doc_paths", "find_doc", "find_asset", "V94"]


# --------------------------------------------------------------------------
# text helpers
# --------------------------------------------------------------------------

def norm(s: str) -> str:
    """Collapse whitespace.  Guards against the line-wrap false negative that
    made gate 502 report a present ledger key as absent."""
    return re.sub(r"\s+", " ", s)


class tex:
    """LaTeX-aware probes.  Every method states how tight the match is."""

    @staticmethod
    def load(name: str = "sm_from_lorentzian_metrics_standalone_clean.tex") -> str:
        return find_asset(name).read_text(encoding="utf-8", errors="replace")

    @staticmethod
    def label_exists(src: str, label: str) -> bool:
        """Exact: is \\label{label} defined?"""
        return re.search(r"\\label\{" + re.escape(label) + r"\}", src) is not None

    @staticmethod
    def refs(src: str) -> set[str]:
        """Every label referenced by \\ref/\\eqref/\\autoref."""
        return set(re.findall(r"\\(?:ref|eqref|autoref)\{([^}]+)\}", src))

    @staticmethod
    def labels(src: str) -> set[str]:
        return set(re.findall(r"\\label\{([^}]+)\}", src))

    @staticmethod
    def phrase(src: str, text: str) -> bool:
        """Whitespace-tolerant, LaTeX-decoration-tolerant substring test.

        Strips inline-maths delimiters and \\emph{}/\\textbf{} wrappers from
        BOTH sides before comparing, so a probe cannot fail merely because the
        source wrote `R\\)` where the pattern said `R}`.  Use for prose.
        """
        def clean(t: str) -> str:
            t = re.sub(r"\\(?:emph|textbf|textit|texttt|textsf)\{([^}]*)\}", r"\1", t)
            t = re.sub(r"\\[()\[\]]|\$", "", t)
            return norm(t).lower()
        return clean(text) in clean(src)

    @staticmethod
    def in_environment(src: str, label: str, kind: str = "proof") -> str:
        """Body of the `kind` environment following the environment carrying
        `label`.  Returns '' if absent.  Use to separate a theorem's STATEMENT
        from its PROOF -- gate 531 needed exactly this distinction."""
        m = re.search(r"\\label\{" + re.escape(label) + r"\}", src)
        if not m:
            return ""
        start = src.find("\\begin{" + kind + "}", m.end())
        if start == -1 or start - m.end() > 4000:
            return ""
        end = src.find("\\end{" + kind + "}", start)
        return src[start:end] if end != -1 else ""

    @staticmethod
    def cited_scripts(src: str) -> set[int]:
        """Script numbers cited as script~\\texttt{NNN} or scripts/NNN_."""
        out = set()
        for pat in (r"scripts?~?\\texttt\{(\d{2,4})",
                    r"scripts?/(\d{2,4})_",
                    r"script~\\textsf\{(\d{2,4})"):
            out |= {int(x) for x in re.findall(pat, src)}
        return out


# --------------------------------------------------------------------------
# numeric helpers
# --------------------------------------------------------------------------

def monotone(seq) -> str:
    """'increasing' | 'decreasing' | 'neither'.  State the direction rather
    than assuming it -- gate 535 asserted 'from below' for a sequence that
    approaches from above."""
    s = list(seq)
    if all(a < b for a, b in zip(s, s[1:])):
        return "increasing"
    if all(a > b for a, b in zip(s, s[1:])):
        return "decreasing"
    return "neither"


def converges_to(seq, target, tol=1e-4):
    """(ok, direction, final_gap).  Direction is reported, never assumed."""
    s = list(seq)
    if not s:
        return False, "empty", None
    gap = abs(s[-1] - target)
    direction = "from above" if s[0] > target else (
        "from below" if s[0] < target else "at")
    return gap < tol, f"{direction} ({monotone(s)})", gap


# --------------------------------------------------------------------------
# the certificate
# --------------------------------------------------------------------------

class Cert:
    def __init__(self, gate: str, title: str, scope: str = ""):
        self.gate, self.title = gate, title
        self.passed = self.failed = self.asserted = 0
        print("=" * 78)
        print(f"{gate}  {title.upper()}")
        print("=" * 78)
        if scope:
            print(scope)
        print()

    def section(self, name: str) -> None:
        print(f"\n--- {name} " + "-" * max(0, 66 - len(name)))

    def check(self, name: str, cond, detail: str = "") -> bool:
        ok = bool(cond)
        self.passed += ok
        self.failed += (not ok)
        print(f"[{'PASS' if ok else 'FAIL'}] {name}"
              + (f" -- {detail}" if detail else ""))
        return ok

    def determine(self, name: str, value) -> None:
        print(f"    [DETERMINATION] {name}: {value}")

    def assert_(self, name: str, source: str) -> None:
        """Delegated or definitional.  A source is MANDATORY."""
        if not source:
            raise ValueError("assert_ requires a named source")
        self.asserted += 1
        print(f"[ASSERT] {name} -- source: {source}")

    def kill(self, name: str, fired: bool, detail: str = "") -> bool:
        """A pre-registered kill.  BOTH outcomes are legitimate, so this is
        recorded, not graded -- gate 524 initially marked a non-firing kill as
        a certificate FAILURE, which it is not."""
        print(f"    [KILL] {name}: {'FIRED' if fired else 'did NOT fire'}"
              + (f" -- {detail}" if detail else ""))
        return fired

    def report(self, exit_line: str = "") -> int:
        total = self.passed + self.failed
        print("\n" + "=" * 78)
        print(f"COMPUTED: {self.passed}/{total} passed, {self.failed} failed")
        print(f"ASSERTED: {self.asserted} (each with a named source)")
        print("=" * 78)
        if exit_line:
            print(f"\n{exit_line}")
        return 0 if self.failed == 0 else 1


if __name__ == "__main__":
    c = Cert("selftest", "gatelib self-test")
    c.section("text helpers")
    src = tex.load()
    c.check("monolith loads", len(src) > 100000, f"{len(src)} chars")
    c.check("label_exists finds a known label",
            tex.label_exists(src, "thm:LR-exact"))
    c.check("label_exists rejects a bogus label",
            not tex.label_exists(src, "thm:does-not-exist"))
    c.check("phrase() is decoration-tolerant",
            tex.phrase("the \\emph{interface} ledger is", "the interface ledger"))
    c.section("numeric helpers")
    seq = [2.0628, 2.0071, 2.0007, 2.00007]
    ok, direction, gap = converges_to(seq, 2.0)
    c.check("converges_to reports direction correctly",
            ok and "from above" in direction, direction)
    c.check("monotone() detects decreasing", monotone(seq) == "decreasing")
    sys.exit(c.report("self-test complete"))
