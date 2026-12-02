"""DRAFT, NOT APPLIED (16 October 2026): insert Remark rem:sign into the restatement, with its companion edits.

The remark (rem_sign.tex in this folder) says where the sign lambda < -1/4 of Corollary cor:conformalsign comes from
and what it means: it needs the full diffeomorphism group (unimodular and Weyl-transverse gauge planes leave a
(6,3)-type form); it holds in Euclidean signature when the gauge condition is read over complex null covectors; and its
contour reading (the Liu-Marolf-Santos window) holds for Lambda <= 0 only. Sources and the reasons it was not applied
are in EDIT_LIST.md.

Edits at exact anchors of the committed text of 6efa277 (restatement.tex, sha256 f20331aa...):
  S1  rem:lambda, last sentence: the Euclidean base also gets condition (a) over complex covectors; then the new
      remark rem:sign, between rem:lambda and prop:volume;
  S2  rem:lambda, "The chain": the inventory sentence in the fourth version's corrected form;
  S3  Section 1.4: (A1)--(A30) becomes (A1)--(A31);
  S4  Appendix A: row A31 after A30;
  S5  bibliography: GaugeMetric becomes the fourth version; LMS is added after it.
Optional, with --scope:
  S6  rem:lambda, "The observer": the observer's Euclideanisation is named as the ultralocal flip of the trace;
  S7  rem:volume, last paragraph: a pointer to rem:sign.

Every anchor must match exactly once. The script refuses to run twice (it checks for the label rem:sign).

Usage (from this folder):
    python apply_draft.py --target <copy of restatement.tex> [--scope]
The default target is ../../restatement.tex, which this script modifies only with --really (and writes a manifest,
sign_reading_2026-10-16_manifest.json, beside it in checks/). Without --really it refuses to touch the repository file.
"""
import argparse
import hashlib
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
REPO_TEX = (HERE / ".." / ".." / "restatement.tex").resolve()
SNIPPET = HERE / "rem_sign.tex"
EXPECTED_BEFORE = "f20331aa09663ab0"  # prefix of the sha256 of the committed text of 6efa277


def remark_body():
    lines = SNIPPET.read_bytes().decode("utf-8").split("\n")
    body = [ln for ln in lines if not ln.startswith("%")]
    text = "\n".join(body).strip("\n") + "\n"
    assert text.startswith(r"\begin{remark}[Where the sign comes from, and what it means]\label{rem:sign}")
    assert text.endswith("\\end{remark}\n")
    return text


S1_OLD = r"""For a Euclidean base, condition~(a) is empty, while condition~(b) with \(M=g^{-1}\) still gives \(G_{-1/2}\), of inertia
\((9,1)\) and compact type \(\so(9)\).
\end{remark}

\begin{proposition}[The volume element]\label{prop:volume}"""

S1_NEW_HEAD = r"""For a Euclidean base, condition~(a) is empty over real covectors, while condition~(b) with \(M=g^{-1}\), and
condition~(a) read over complex null covectors (Remark~\ref{rem:sign}), still give \(G_{-1/2}\), of inertia \((9,1)\)
and compact type \(\so(9)\).
\end{remark}

"""

S1_NEW_TAIL = r"""
\begin{proposition}[The volume element]\label{prop:volume}"""

S2_OLD = r"""\item Every other known route to \(\lambda\) adds a dynamics and one choice (a gauge, a canonical lift or a choice of
field variables), and agrees at the choice the condition singles out."""

S2_NEW = r"""\item Every other known route to \(\lambda\) that yields a value adds a dynamics and one choice (a gauge, a canonical
lift or a choice of field variables), and agrees at the choice the condition singles out, except the self-dual co-metric
outside four dimensions; the Euclidean contour rule of Remark~\ref{rem:sign} yields only a window."""

S3_OLD = r"""(A1)--(A30) and listed in Appendix~\ref{app:sources}."""
S3_NEW = r"""(A1)--(A31) and listed in Appendix~\ref{app:sources}."""

S4_OLD = r"""A30 & The \(\so(4)\) factor and the diffeomorphism gauge (Remark~\ref{rem:so4}, Section~\ref{sec:structural}): \texttt{spectral\_route\_2026-09/}\allowbreak\texttt{notes/}\allowbreak\texttt{so4\_soldering\_2026-10-12/}, \texttt{so4\_soldering\_checks.py}, 31 checks, with its report and log\\
"""
S4_NEW = S4_OLD + r"""A31 & Where the sign comes from, and what it means (Remark~\ref{rem:sign}): the gauge planes of volume-preserving and Weyl-transverse diffeomorphisms, exact, \texttt{gauge\_metric\_paper/}\allowbreak\texttt{extension\_2026-10-15/}\allowbreak\texttt{gm\_extension\_checks.py}, checks D5 and D5\('\), with its log; the complex form of the condition, the Schur complement over a gauge plane and the conformal Killing modes on \(S^n\): \texttt{gauge\_metric\_paper/}\allowbreak\texttt{ancillary/}, 134 checks\\
"""

S5_OLD = r"""the DeWitt parameter, the conformal sign, the canonical supermetric and the cosmological term}, companion draft, third version, 12 October 2026."""
S5_NEW = r"""the DeWitt parameter, the conformal sign, the canonical supermetric and the cosmological term}, companion draft, fourth version, 15 October 2026.
\bibitem{LMS} X.~Liu, D.~Marolf, J.~E.~Santos, \emph{Stability of saddles and choices of contour in the Euclidean path integral for linearized gravity: dependence on the DeWitt parameter}, JHEP 05 (2024) 087, arXiv:2310.08555."""

S6_OLD = r"""\item \emph{The observer.} At \(\lambda=-1/2\) the observer's Euclideanisation is a polarisation of \((V,G_{-1/2})\), with"""
S6_NEW = r"""\item \emph{The observer.} At \(\lambda=-1/2\) the observer's Euclideanisation (the Wick rotation followed by the flip
of the trace, one contour for every momentum) is a polarisation of \((V,G_{-1/2})\), with"""

S7_OLD = r"""transverse to them. This is a statement about types: the fibre of the metric bundle is the full space of metrics in
every formulation of gravity, unimodular ones included."""
S7_NEW = r"""transverse to them. This is a statement about types: the fibre of the metric bundle is the full space of metrics in
every formulation of gravity, unimodular ones included. What forces the sign of its conformal direction is the full
diffeomorphism group (Remark~\ref{rem:sign})."""


def sha(b):
    return hashlib.sha256(b).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default=str(REPO_TEX))
    ap.add_argument("--scope", action="store_true", help="also apply the optional scope edits S6 and S7")
    ap.add_argument("--really", action="store_true", help="required to modify the repository's restatement.tex")
    args = ap.parse_args()
    target = pathlib.Path(args.target).resolve()
    if target == REPO_TEX and not args.really:
        raise SystemExit("refusing to modify the repository's restatement.tex without --really (this is a draft)")

    raw = target.read_bytes()
    assert b"\r" not in raw, "restatement.tex is expected to be LF"
    text = raw.decode("utf-8")
    if r"\label{rem:sign}" in text:
        raise SystemExit("already revised (the label rem:sign exists); refusing to apply twice")
    before = sha(raw)
    if not before.startswith(EXPECTED_BEFORE):
        print("warning: the target is not the committed text of 6efa277 (sha256 %s...)" % before[:16])

    edits = [
        ("S1 rem:lambda Euclidean sentence; new Remark rem:sign before prop:volume", S1_OLD,
         S1_NEW_HEAD + remark_body() + S1_NEW_TAIL),
        ("S2 rem:lambda, the chain: the inventory in the fourth version's form", S2_OLD, S2_NEW),
        ("S3 Section 1.4: (A1)--(A31)", S3_OLD, S3_NEW),
        ("S4 Appendix A: row A31", S4_OLD, S4_NEW),
        ("S5 bibliography: GaugeMetric fourth version; LMS", S5_OLD, S5_NEW),
    ]
    if args.scope:
        edits += [
            ("S6 rem:lambda, the observer: the observer's Euclideanisation named as the ultralocal trace flip",
             S6_OLD, S6_NEW),
            ("S7 rem:volume, last paragraph: pointer to rem:sign", S7_OLD, S7_NEW),
        ]
    log = []
    for name, old, new in edits:
        c = text.count(old)
        if c != 1:
            raise SystemExit("anchor for %s matches %d times; nothing written" % (name, c))
        text = text.replace(old, new)
        log.append(name)
    out = text.encode("utf-8")
    target.write_bytes(out)
    record = {"target": str(target), "sha256_before": before, "sha256_after": sha(out), "edits": log,
              "snippet_sha256": sha(SNIPPET.read_bytes())}
    for line in log:
        print("applied:", line)
    print("sha256 before %s after %s" % (before[:16], sha(out)[:16]))
    if target == REPO_TEX:
        (HERE.parent / "sign_reading_2026-10-16_manifest.json").write_text(
            json.dumps(record, indent=2), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
