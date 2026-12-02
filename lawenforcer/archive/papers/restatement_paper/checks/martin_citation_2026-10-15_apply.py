"""Apply the 15 October 2026 edit to restatement.tex: cite Martin 1992 for the order-parameter rule.

The 14 Oct gauge-bundle survey (../spectral_route_2026-09/notes/gauge_bundle_mechanisms_2026-10-14/NOTE.md and
working/C_uv_k2prime.txt, sec. C2, Martin read in full) found that the restatement's rule for the Higgs sector is prior
art. Proposition prop:spinps-fields and the paragraph after it say that every admissible boson has c = +1, that is, even
SU(4) quadrality, so an elementary (4bar,1,2) cannot break Pati-Salam, and Corollary cor:spinps-strings says that
c = exp(3 pi i (B-L)) survives the breaking. For order parameters this is the criterion of S. P. Martin, "Some simple
criteria for gauged R-parity", Phys. Rev. D 46 (1992) R2769, hep-ph/9207218: R-parity, (-1)^{3(B-L)} on matter,
survives as a gauged Z2 iff every order parameter has even 3(B-L), in Pati-Salam form even SU(4) quadrality (his
eq. 6). What the restatement adds is the origin of the rule (the global form of the fermions) and its scope (every
boson, not only order parameters).

Two edits at exact anchors of the committed text of a73a233:
  M1  one sentence at the end of the paragraph after Proposition prop:spinps-fields;
  M2  the bibliography entry Martin1992, after WanWang.
Every anchor must match exactly once. The script refuses to run twice (it checks for the new bibitem) and writes a
manifest with the SHA-256 of the file before and after and the list of edits.

Run from restatement_paper/checks/:
    python martin_citation_2026-10-15_apply.py
"""
import hashlib
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
TEX = HERE.parent / "restatement.tex"
MANIFEST = HERE / "martin_citation_2026-10-15_manifest.json"

EDITS = [
    ("M1 after prop:spinps-fields: the order-parameter rule is Martin's criterion",
     r"""\cite[Sec.~5.1.3]{WangWenWitten}, where tensorial bosons are required and a
\(\mathbf{16}_H\) is excluded, and with the Pati--Salam form of \cite{WanWang}.""",
     r"""\cite[Sec.~5.1.3]{WangWenWitten}, where tensorial bosons are required and a
\(\mathbf{16}_H\) is excluded, and with the Pati--Salam form of \cite{WanWang}.
For the order parameters the rule is the criterion of \cite{Martin1992} for gauged
\(R\)-parity in Pati--Salam form: every field that breaks Pati--Salam has even
\(\SU(4)\) quadrality, so \(\exp(3\pi i(B-L))\) survives
(Corollary~\ref{cor:spinps-strings}). Here it follows from the global form of the
fermions rather than being imposed, and it applies to every boson."""),

    ("M2 bibliography: Martin1992 after WanWang",
     r"""\bibitem{WanWang} Z.~Wan, J.~Wang, \emph{Beyond Standard Models and grand unifications: anomalies, topological terms, and dynamical constraints via cobordisms}, JHEP 07 (2020) 062, arXiv:1910.14668.""",
     r"""\bibitem{WanWang} Z.~Wan, J.~Wang, \emph{Beyond Standard Models and grand unifications: anomalies, topological terms, and dynamical constraints via cobordisms}, JHEP 07 (2020) 062, arXiv:1910.14668.
\bibitem{Martin1992} S.~P.~Martin, \emph{Some simple criteria for gauged \(R\)-parity}, Phys.\ Rev.\ D 46 (1992) R2769, arXiv:hep-ph/9207218."""),
]


def sha(b):
    return hashlib.sha256(b).hexdigest()


def main():
    raw = TEX.read_bytes()
    assert b"\r" not in raw, "restatement.tex is expected to be LF"
    text = raw.decode("utf-8")
    if r"\bibitem{Martin1992}" in text:
        raise SystemExit("already revised (the bibitem Martin1992 exists); refusing to apply twice")
    before = sha(raw)
    log = []
    for name, old, new in EDITS:
        n = text.count(old)
        if n != 1:
            raise SystemExit(f"{name}: anchor found {n} times, expected 1")
        text = text.replace(old, new)
        log.append({"edit": name, "old_sha": sha(old.encode()), "new_sha": sha(new.encode())})
    out = text.encode("utf-8")
    TEX.write_bytes(out)
    MANIFEST.write_text(json.dumps({"file": "restatement_paper/restatement.tex", "before_sha256": before,
                                    "after_sha256": sha(out), "edits": log}, indent=1), encoding="utf-8")
    print(f"applied {len(log)} edits; before {before[:12]}, after {sha(out)[:12]}")


if __name__ == "__main__":
    main()
