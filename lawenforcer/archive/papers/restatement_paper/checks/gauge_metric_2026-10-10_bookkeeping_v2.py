"""Record the second version of the standalone gauge-metric paper (10 October 2026) in PAPERS.md and two notes.

The second version follows an outside review: it is recast around the gravity-side content (theorem in full generality,
the conformal sign, the volume element) with Pati-Salam reduced to a scoped remark, and has a self-contained ancillary
check script. Exact-anchor edits, each anchor exactly once; line endings preserved (PAPERS.md is CRLF). Nothing is
written unless every anchor matches. Run once, from restatement_paper/checks/ or anywhere.
"""
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
PENDING = []


def edit(path, pairs):
    raw = path.read_bytes()
    crlf = b"\r\n" in raw
    text = raw.decode("utf-8")
    for name, old, new in pairs:
        if crlf:
            old, new = old.replace("\n", "\r\n"), new.replace("\n", "\r\n")
        n = text.count(old)
        if n != 1:
            raise SystemExit(f"{path.name} {name}: anchor occurs {n} times; nothing written")
        text = text.replace(old, new)
    PENDING.append((path, text.encode("utf-8"), f"{path.name}: {len(pairs)} edits ({'CRLF' if crlf else 'LF'})"))


raw = (ROOT / "../record/PAPERS.md").read_bytes().decode("utf-8")
start = raw.index("| GM | **Gauge-metric paper**")
end = raw.index("\n", start)
old_row = raw[start:end].rstrip("\r")
new_row = ("| GM | **Gauge-metric paper**: *Which metric on the space of metrics? Null gauge modes, the conformal sign and "
           "the volume element* (no author line in this version) | **DRAFT** | `gauge_metric_paper/gauge_metric.tex` | 11 "
           "| yes (10 Oct) | 10 Oct: standalone paper; second version the same day after an outside review, recast "
           "around the gravity side. Theorem: among all bilinear forms on Sym²T*, not assumed symmetric or invariant, the "
           "ones vanishing on the gauge planes N_k of null k are the multiples of G_{−1/2} (any indefinite signature; an "
           "open set of null directions suffices); a product ghost symbol Φ(k)M forces the DeWitt form of M (no base "
           "metric). Corollary: null gauge planes force the conformal sign (n negative directions, only n − 1 shifts). "
           "The volume Hessian is G_{−1/2} because the volume, a weight-one density, is affine on null gauge planes. "
           "Pati–Salam only as a scoped remark (type depends on the sign of 1 + 4λ; so(6) contains spatial rotations as "
           "1 ⊕ 5). Premise: graviton field-space metric with null gauge modes, trading λ for the minimal gauge. "
           "Ancillary checks `gauge_metric_paper/ancillary/gauge_metric_checks.py`, 64/64 |")
edit(ROOT / "../record/PAPERS.md", [("GM row", old_row, new_row)])

edit(ROOT / "restatement_paper" / "checks" / "gauge_metric_2026-10-10" / "DRAFT_NOTES.md", [
    ("standalone",
     "The standalone paper `gauge_metric_paper/gauge_metric.tex` carries the same dispositions in its Remark `rem:reading`,\n"
     "Section 7 (\"Why this matters\") and Section 8 (\"Scope and related work\").",
     "The standalone paper `gauge_metric_paper/gauge_metric.tex` carried the same dispositions in its first version. Its\n"
     "second version (10 Oct, after an outside review) is recast around the gravity side and generalises the theorem;\n"
     "see `gauge_metric_paper/README.md`. Two of that review's points also apply here: the volume block calls Gamma\n"
     "\"twice its gradient\" (it is twice the differential), and Theorem `thm:gauge` is stated only for symmetric B and a\n"
     "Lorentzian base."),
])

edit(ROOT / "../../code/studies/lambda_from_geometry_2026-10-10/NOTE.md", [
    ("standalone",
     "- **Standalone paper:** `gauge_metric_paper/gauge_metric.tex`, *Which metric on the space of metrics? A gauge\n"
     "  characterisation of the DeWitt metric and its Pati–Salam type* (11 pp, no author line in this version).",
     "- **Standalone paper:** `gauge_metric_paper/gauge_metric.tex`, *Which metric on the space of metrics? Null gauge\n"
     "  modes, the conformal sign and the volume element* (11 pp, no author line in this version).\n"
     "  - It is the second version, after an outside review, recast around the gravity side.\n"
     "  - The theorem is generalised to arbitrary B, any indefinite signature and an open set of null directions, and (b)\n"
     "    is metric-free.\n"
     "  - New: a conformal-sign corollary and the weight-one mechanism for the volume Hessian.\n"
     "  - Ancillary checks: 64/64."),
])

for path, data, msg in PENDING:
    path.write_bytes(data)
    print(msg)
