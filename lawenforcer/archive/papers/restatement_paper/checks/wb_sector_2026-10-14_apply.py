"""Apply the 14 October 2026 edit to restatement.tex: the holonomy sector of W_B is no longer undecided.

The restatement recorded the W_B holonomy sector, as a superselection of the six shape directions, as undecided
(Test S, label MARGINAL; "a window opens only at a lower W_R mass, not tested"). Test S-nu (13 Oct;
../spectral_route_2026-09/RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md, frozen e49ee447, refereed, run 1)
tested exactly that window: with the leptogenesis of each heavy spectrum computed at the W_R mass its own spectral link
fixes, it found OVERLAP and P_U SUPERSELECTED. Strict passes at 1.0-2.4e13 GeV (exact fixed points of the link) clear
the pre-registered margin sigma_hi = 2.04 by up to a factor 26, robustly under X-parity P (under P o Z2^L only on one
grid-cell entry). It is kinematics in a declared sector, not a derivation: the input count does not fall.

Seven edits at exact anchors of the committed text of 643f72e (W5 in two parts):
  W1  the sentence after Proposition prop:chargebit;
  W2  the list of outcomes that opens Remark rem:principles;
  W3  the W_B row of that remark's table;
  W4  the Conclusion's sentence on the W_B test;
  W5  check row A25 (adds Test S-nu's protocol and scripts);
  W6  the bibliography entry Completions (adds Test S-nu; dates to 13 October).
Every anchor must match exactly once. The script refuses to run twice (it checks for W3's new text) and writes a
manifest with the SHA-256 of the file before and after and the list of edits.

Run from restatement_paper/checks/:
    python wb_sector_2026-10-14_apply.py
"""
import hashlib
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
TEX = HERE.parent / "restatement.tex"
MANIFEST = HERE / "wb_sector_2026-10-14_manifest.json"

EDITS = [
    ("W1 after prop:chargebit: the W_B sector stabilises the vacuum kinematically, with more inputs",
     r"""(Remark~\ref{rem:elementary}); as a superselection of the six shape directions the
holonomy sector of \(W_B\) was left undecided (Remark~\ref{rem:principles}).""",
     r"""(Remark~\ref{rem:elementary}); as a superselection of the six shape directions its
holonomy sector is a declared alternative (Remark~\ref{rem:principles})."""),

    ("W2 rem:principles: the list of outcomes",
     r"""Assumption~\ref{ass:vacuum} \cite{Notes}. Each proved equivalent to it, circular
(presupposing the embedding of the photon or the Standard Model algebra),
insufficient, undecided, selecting against it, or available only in the identified reading
that Corollary~\ref{cor:separate} excludes.""",
     r"""Assumption~\ref{ass:vacuum} \cite{Notes}. Each proved equivalent to it, circular
(presupposing the embedding of the photon or the Standard Model algebra),
insufficient, selecting against it, a declared alternative, or available only in the identified reading
that Corollary~\ref{cor:separate} excludes."""),

    ("W3 rem:principles table: the W_B row",
     r"""The holonomy sector of \(W_B\) as a superselection & undecided (label MARGINAL): its twisted gap reaches the size of the shape tachyon only for the lightest heavy spectra tested, never with the pre-registered margin; a window opens only at a lower \(W_R\) mass, not tested \cite{Completions}\\""",
     r"""The holonomy sector of \(W_B\) as a superselection & a declared alternative (label OVERLAP): spectra with leptogenesis at their own link \(W_R\) mass (\(1\)--\(2.4\times10^{13}\)~GeV) clear the pre-registered margin up to \(26\)-fold under one \(X\)-parity; the sector holds the vacuum metastably \cite{Completions}\\"""),

    ("W4 Conclusion: the W_B sector",
     r"""supplies the vacuum datum (Remarks~\ref{rem:boundaries} and~\ref{rem:principles});
the test of the holonomy sector of \(W_B\) as a superselection was undecided.""",
     r"""supplies the vacuum datum (Remarks~\ref{rem:boundaries} and~\ref{rem:principles}).
The holonomy sector of \(W_B\), declared, holds it as a metastable choice of sector for
heavy spectra that make the baryon asymmetry at their own link scale. That replaces the
datum by further declared inputs (the sector, its compact space and stabilisation, brane
families and a bulk carrier) rather than deriving it, and the sector's own stability is
not tested."""),

    ("W5 check row A25: Test S-nu",
     r"""A25 & The later completions and Test S (Appendix~\ref{app:completions}, Remark~\ref{rem:principles}):""",
     r"""A25 & The later completions, Test S and Test S-nu (Appendix~\ref{app:completions}, Remark~\ref{rem:principles}):"""),

    ("W5b check row A25: the Test S-nu files",
     r"""\texttt{RESULTS\_2026-09-30\_testS\_superselected\_D5.md} and \texttt{RESULTS\_2026-09-30\_testMSigma\_mpp\_sigma\_closure.md}; frozen and not run:""",
     r"""\texttt{RESULTS\_2026-09-30\_testS\_superselected\_D5.md}, \texttt{RESULTS\_2026-09-30\_testMSigma\_mpp\_sigma\_closure.md} and \texttt{RESULTS\_2026-10-13\_testS-nu\_link\_consistent\_W\_B.md} (scripts \texttt{tsn\_common.py}, \texttt{tsn\_controls.py}, \texttt{tsn\_run.py}); frozen and not run:"""),

    ("W6 bibliography: Completions adds Test S-nu",
     r"""\bibitem{Completions} L.~McCurrach, Tests BAU, BAU-E, BAU-S, BAU-L, S and M-Sigma, and Tests BAU-D and M-J (frozen, not run): frozen protocols and results, research record, 29 September -- 7 October 2026.""",
     r"""\bibitem{Completions} L.~McCurrach, Tests BAU, BAU-E, BAU-S, BAU-L, S, M-Sigma and S-nu, and Tests BAU-D and M-J (frozen, not run): frozen protocols and results, research record, 29 September -- 13 October 2026."""),
]


def sha(b):
    return hashlib.sha256(b).hexdigest()


def main():
    raw = TEX.read_bytes()
    assert b"\r" not in raw, "restatement.tex is expected to be LF"
    text = raw.decode("utf-8")
    if "a declared alternative (label OVERLAP)" in text:
        raise SystemExit("already revised (the W_B row says OVERLAP); refusing to apply twice")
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
