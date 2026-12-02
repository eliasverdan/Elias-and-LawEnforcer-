"""Apply the 7 Oct (later) addition to the restatement: the Kac--Moody paragraph in Section 9.

The paragraph records the K(E10) chirality kill test (spectral_route_2026-09/notes/e_series_2026-10/NOTE.md, committed
380a5d1): no K(E10)-invariant subspace of any representation carries one fibre chirality.

Edits, each applied exactly once at an exact anchor of the committed text (f063dd0):
  E1  the range of numerical checks in Section 1.4: (A1)--(A25) -> (A1)--(A26);
  E2  the new paragraph in Section 9, after the boundary/topology heuristic;
  E3  the closing sentence of Section 9 names the new obstruction among the theorems;
  E4  row A26 of Appendix B;
  E5  the research record of the test, before \\bibitem{Witten1983};
  E6  six literature entries, before \\bibitem{ConnesReality}.
The pre-edit text is taken from git (f063dd0), and the script refuses to run unless the working file equals it.
Writes restatement.tex with LF line endings (write_bytes) and checks/ke10_paragraph_2026-10-07_manifest.json.

Run from restatement_paper/checks/:
    python ke10_paragraph_2026-10-07_apply.py
"""
import hashlib
import json
import pathlib
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
RS = HERE.parent
ROOT = RS.parent
BASE_COMMIT = "f063dd0"


def sha(b):
    return hashlib.sha256(b).hexdigest()


PARAGRAPH = r"""\emph{A hidden symmetry of supergravity is not chiral.} The fibre has a Kac--Moody
echo. At level zero the invariant form of \(E_{11}\), like that of every
very-extended algebra, induces the DeWitt metric \(G_{-1/2}\) on the metrics
\cite{EHTW,EnglertHouart}, and \(E_{10}\) with a \((6,4)\)-twisted involution has
the frame algebra \(\so(6,4)\) at level zero. One may therefore ask whether the
generation is the level-zero shadow of a spinor of the involutory subalgebra
\(K(E_{10})\), whose dynamics would be the cosmological billiard
\cite{DHNbilliards}. It is not \cite{KE10Test}. The fibre chirality is \(i\) times
a spin lift of \(-1\in\SO_0(V,G)\), and \(-1\) acts on \(E_{10}\) as
\((-1)^{\mathrm{level}}\). So in every representation of \(K(E_{10})\) the
level-one generators anticommute with this lift, and no invariant subspace carries
one fibre chirality. Built on \(S\) as in \cite{dBHP,DKN}, the \(\mathbf{32}\) is
irreducible and equals \(\{\gF=+1\}\oplus\{\gF=-1\}\), and the vector-spinor
\(\mathbf{320}\) contains both halves as well (A26). Kleinschmidt and Nicolai
remark that the chirality operator commuting with \(K(AE_3)\) has no analogue for
\(K(E_{10})\) \cite{KN13}. This is the algebraic counterpart of the familiar fact
that eleven-dimensional supergravity, of which \(K(E_{10})\) is a hidden symmetry,
is not chiral."""

ROW_A26 = (r"A26 & \(K(E_{10})\) and the fibre chirality (Section~\ref{sec:structural}): "
           r"\texttt{spectral\_route\_2026-09/}\allowbreak\texttt{notes/}\allowbreak\texttt{e\_series\_2026-10/}"
           r"\allowbreak\texttt{NOTE.md}, with \texttt{ke10\_spinor32.py}, \texttt{ke10\_vector\_spinor320.py} and "
           r"\texttt{ke10\_total\_space.py} and their \texttt{*\_run1\_output.txt} logs beside it\\")

BIB_RECORD = (r"\bibitem{KE10Test} L.~McCurrach, the \(K(E_{10})\) chirality kill test: note, scripts and logs, "
              r"research record, 7 October 2026.")

BIB_LIT = "\n".join([
    r"\bibitem{EHTW} F.~Englert, L.~Houart, A.~Taormina, P.~West, \emph{The symmetry of M-theories}, "
    r"JHEP 09 (2003) 020, arXiv:hep-th/0304206.",
    r"\bibitem{EnglertHouart} F.~Englert, L.~Houart, \emph{\(\mathcal G^{+++}\) invariant formulation of gravity and "
    r"M-theories: exact BPS solutions}, JHEP 01 (2004) 002, arXiv:hep-th/0311255.",
    r"\bibitem{DHNbilliards} T.~Damour, M.~Henneaux, H.~Nicolai, \emph{Cosmological billiards}, Class.\ Quant.\ "
    r"Grav.\ 20 (2003) R145, arXiv:hep-th/0212256.",
    r"\bibitem{dBHP} S.~de~Buyl, M.~Henneaux, L.~Paulot, \emph{Hidden symmetries and Dirac fermions}, Class.\ Quant.\ "
    r"Grav.\ 22 (2005) 3595, arXiv:hep-th/0506009.",
    r"\bibitem{DKN} T.~Damour, A.~Kleinschmidt, H.~Nicolai, \emph{\(K(E_{10})\), supergravity and fermions}, "
    r"JHEP 08 (2006) 046, arXiv:hep-th/0606105.",
    r"\bibitem{KN13} A.~Kleinschmidt, H.~Nicolai, \emph{On higher spin realizations of \(K(E_{10})\)}, "
    r"JHEP 08 (2013) 041, arXiv:1307.0413.",
])

ANCHOR_E2 = "and~\\ref{prop:orbifold-lift}).\n\nWhat survives lies outside these classes"
ANCHOR_E3 = ("The premises of the first class, and\nthe third class in its setting, are theorems. The conclusion of the "
             "first class,\n")
ANCHOR_E4 = "each with its closure record\\\\\n\\bottomrule"

EDITS = [
    ("E1", "(A1)--(A25) and listed in Appendix~\\ref{app:sources}.",
     "(A1)--(A26) and listed in Appendix~\\ref{app:sources}."),
    ("E2", ANCHOR_E2,
     "and~\\ref{prop:orbifold-lift}).\n\n" + PARAGRAPH + "\n\nWhat survives lies outside these classes"),
    ("E3", ANCHOR_E3,
     "The premises of the first class,\nthe third class in its setting and the Kac--Moody obstruction are theorems.\n"
     "The conclusion of the first class,\n"),
    ("E4", ANCHOR_E4, "each with its closure record\\\\\n" + ROW_A26 + "\n\\bottomrule"),
    ("E5", "\\bibitem{Witten1983}", BIB_RECORD + "\n\\bibitem{Witten1983}"),
    ("E6", "\\bibitem{ConnesReality}", BIB_LIT + "\n\\bibitem{ConnesReality}"),
]


def base_text():
    out = subprocess.run(["git", "show", f"{BASE_COMMIT}:restatement_paper/restatement.tex"], cwd=ROOT,
                         capture_output=True, check=True)
    return out.stdout


def apply(text):
    for name, old, new in EDITS:
        n = text.count(old)
        if n != 1:
            raise SystemExit(f"{name}: anchor occurs {n} times, expected exactly once")
        text = text.replace(old, new)
    return text


if __name__ == "__main__":
    base = base_text()
    path = RS / "restatement.tex"
    current = path.read_bytes()
    if current != base:
        raise SystemExit(f"restatement.tex differs from {BASE_COMMIT}: refusing to apply (already applied?)")
    new_text = apply(base.decode("utf-8"))
    new = new_text.encode("utf-8")
    path.write_bytes(new)
    manifest = {
        "addition": "2026-10-07 (later): the Kac--Moody paragraph in Section 9",
        "base_commit": BASE_COMMIT,
        "base_sha256": sha(base),
        "output_sha256": sha(new),
        "edits": [{"name": n, "old": o, "new": w, "old_sha256": sha(o.encode()), "new_sha256": sha(w.encode())}
                  for (n, o, w) in EDITS],
    }
    (HERE / "ke10_paragraph_2026-10-07_manifest.json").write_bytes(json.dumps(manifest, indent=1).encode("utf-8"))
    print(f"applied {len(EDITS)} edits; restatement.tex {len(base)} -> {len(new)} bytes; sha256 {sha(new)}")
