"""Apply the 10 October 2026 addition to the restatement: a gauge characterisation of the DeWitt metric.

Source: spectral_route_2026-09/notes/lambda_from_geometry_2026-10-10/NOTE.md; blocks and checks in
checks/gauge_metric_2026-10-10/ (A28) and checks/volume_principle_2026-10-10/ (A27).

Edits, each applied exactly once at an exact anchor of the committed text (BASE_COMMIT):
  E1  the range of numerical checks in Section 1.4: (A1)--(A26) -> (A1)--(A28);
  E2  the abstract: up to scale the DeWitt metric is the only one with null pure-gauge directions;
  E3  the introduction: the same, with a reference to the theorem;
  E4  Main Theorem A keeps lambda < -1/4 and adds the gauge characterisation of lambda = -1/2;
  E5  Main Theorem A: references to the new theorem and corollary;
  E6  Section 2: Remark rem:lambda is replaced by the gauge block (Definition, Lemma lem:quadric, Theorem thm:gauge in
      its general form, Proposition, Corollaries cor:conformalsign and cor:psgauge, a new Remark rem:lambda) and the
      volume block (Proposition prop:volume, Remark rem:volume);
  E7  Section 3: the observer's polarisation is tau_u T_g with majorant sum h^2;
  E8  Section 9: the four negative directions are what the diffeomorphism symmetry requires;
  E9  Section 9, Kac--Moody paragraph: the level-zero metric is the one fixed by the theorem;
  E10 Conclusion: the premise of "What it selects";
  E11 rows A27 and A28 of Appendix B;
  E12 six literature entries before \\bibitem{GHP}.
The blocks were revised twice on 10 October (after the referee pass, and after the outside review of the standalone
paper gauge_metric_paper/); each revision is applied by re-running this script.
The script starts from the committed text. It runs if restatement.tex equals the committed text, or equals the output
recorded in its own manifest (a re-application after the blocks were revised); otherwise it refuses.
Writes restatement.tex with LF line endings (write_bytes) and checks/gauge_metric_2026-10-10_manifest.json.

Run from restatement_paper/checks/:
    python gauge_metric_2026-10-10_apply.py
"""
import hashlib
import json
import pathlib
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
RS = HERE.parent
ROOT = RS.parent
BASE_COMMIT = "72c3ee9"
BLOCKS = HERE / "gauge_metric_2026-10-10"
MANIFEST = HERE / "gauge_metric_2026-10-10_manifest.json"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def block(name):
    lines = (BLOCKS / name).read_text(encoding="utf-8").split("\n")
    while lines and (lines[0].startswith("%") or lines[0].strip() == ""):
        lines.pop(0)
    while lines and lines[-1].strip() == "":
        lines.pop()
    return "\n".join(lines)


ROW_A27 = (r"A27 & The volume element (Proposition~\ref{prop:volume}): \texttt{restatement\_paper/}\allowbreak"
           r"\texttt{checks/}\allowbreak\texttt{volume\_principle\_2026-10-10/}, 21 checks\\")
ROW_A28 = (r"A28 & Theorem~\ref{thm:gauge}, Proposition~\ref{prop:gaugestructure} and "
           r"Corollary~\ref{cor:conformalsign}, exact where possible: \texttt{restatement\_paper/}\allowbreak"
           r"\texttt{checks/}\allowbreak\texttt{gauge\_metric\_2026-10-10/}, 11 checks; the general form and the shear "
           r"identity: \texttt{gauge\_metric\_paper/}\allowbreak\texttt{ancillary/}, 64 checks\\")
BIB_NEW = "\n".join([
    r"\bibitem{Gupta52} S.~N.~Gupta, \emph{Quantization of Einstein's gravitational field: linear approximation}, "
    r"Proc.\ Phys.\ Soc.\ A 65 (1952) 161.",
    r"\bibitem{NakanishiOjima} N.~Nakanishi, I.~Ojima, \emph{Covariant Operator Formalism of Gauge Theories and "
    r"Quantum Gravity}, World Scientific, Singapore, 1990.",
    r"\bibitem{LL} L.~D.~Landau, E.~M.~Lifshitz, \emph{The Classical Theory of Fields}, 4th ed., Pergamon, Oxford, "
    r"1975.",
    r"\bibitem{GPS2020} B.~L.~Giacchini, T.~de~Paula~Netto, I.~L.~Shapiro, \emph{Vilkovisky unique effective action "
    r"in quantum gravity}, Phys.\ Rev.\ D 102 (2020) 106006, arXiv:2006.04217.",
    r"\bibitem{Vilkovisky84} G.~A.~Vilkovisky, \emph{The unique effective action in quantum field theory}, "
    r"Nucl.\ Phys.\ B 234 (1984) 125.",
    r"\bibitem{MazurMottola} P.~O.~Mazur, E.~Mottola, \emph{The gravitational measure, solution of the conformal "
    r"factor problem and stability of the ground state of quantum gravity}, Nucl.\ Phys.\ B 341 (1990) 187.",
])

OLD_REMARK_START = "\\begin{remark}[The value of \\(\\lambda\\)]\\label{rem:lambda}"

EDITS = [
    ("E1", "(A1)--(A26) and listed in Appendix~\\ref{app:sources}.",
     "(A1)--(A28) and listed in Appendix~\\ref{app:sources}."),
    ("E2", "space, which carries a natural metric of its own, the DeWitt metric, of\n"
           "signature \\((6,4)\\). We show that this signature selects the internal",
     "space, which carries a natural metric of its own, the DeWitt metric, of\n"
     "signature \\((6,4)\\). Up to scale it is the only metric on that space for\n"
     "which the pure-gauge directions of light-like gravitational waves have zero\n"
     "norm. We show that this signature selects the internal"),
    ("E3", "it carries a natural metric of its own: the DeWitt supermetric of the kinetic\n"
           "term of general relativity \\cite{DeWitt}. The question behind this paper is",
     "it carries a natural metric of its own: the DeWitt supermetric of the kinetic\n"
     "term of general relativity \\cite{DeWitt}, which is also, up to scale, the only\n"
     "metric on the fibre that gives zero norm to the pure-gauge directions of\n"
     "light-like waves (Theorem~\\ref{thm:gauge}). The question behind this paper is"),
    ("E4", "For a Lorentzian base and \\(\\lambda<-1/4\\), the sign of the conformal mode in\n"
           "general relativity, the frame algebra of \\((V,G_\\lambda)\\) is \\(\\so(6,4)\\),\n"
           "with maximal compact subalgebra \\(\\su(4)\\oplus\\su(2)\\oplus\\su(2)\\). A gauge",
     "For a Lorentzian base and \\(\\lambda<-1/4\\), the sign of the conformal mode in\n"
     "general relativity, the frame algebra of \\((V,G_\\lambda)\\) is \\(\\so(6,4)\\),\n"
     "with maximal compact subalgebra \\(\\su(4)\\oplus\\su(2)\\oplus\\su(2)\\). Within this\n"
     "range the value \\(\\lambda=-1/2\\) is characterised by a gauge condition: up to\n"
     "scale, \\(G_{-1/2}\\) is the only bilinear form on \\(V\\) that gives the pure-gauge\n"
     "directions of light-like waves zero norm. A gauge"),
    ("E5", "factors. (Propositions~\\ref{prop:compact}--\\ref{prop:hypercharge},\n"
           "Theorem~\\ref{thm:sm}, Proposition~\\ref{prop:parity}.)",
     "factors. (Theorem~\\ref{thm:gauge}, Corollary~\\ref{cor:psgauge},\n"
     "Propositions~\\ref{prop:compact}--\\ref{prop:hypercharge},\n"
     "Theorem~\\ref{thm:sm}, Proposition~\\ref{prop:parity}.)"),
    # E6 is the remark replacement, handled separately (span from OLD_REMARK_START to its \end{remark})
    ("E7", "(Proposition~\\ref{prop:inertia}; at\n"
           "\\(\\lambda=-1/2\\) this is the observer's Euclideanisation\n"
           "\\cite[Prop.~2.1]{ReadingA}).",
     "(Proposition~\\ref{prop:inertia}; at\n"
     "\\(\\lambda=-1/2\\) this is the observer's Euclideanisation\n"
     "\\cite[Prop.~2.1]{ReadingA}, and by Proposition~\\ref{prop:volume}(v) its\n"
     "involution is \\(\\tau_uT_g\\) and its majorant \\(\\sum_{\\mu\\nu}h_{\\mu\\nu}^2\\))."),
    ("E8", "(Proposition~\\ref{prop:compact}). None of the four propagates in general\n"
           "relativity. The shifts are Lagrange multipliers",
     "(Proposition~\\ref{prop:compact}). None of the four propagates in general\n"
     "relativity. By Theorem~\\ref{thm:gauge} and Proposition~\\ref{prop:gaugestructure}\n"
     "their number is also the dimension of the gauge planes: a form that gives the\n"
     "pure-gauge directions of light-like waves zero norm, and the graviton\n"
     "polarisations positive norm, has exactly four negative directions. The shifts are\n"
     "Lagrange multipliers"),
    ("E9", "very-extended algebra, induces the DeWitt metric \\(G_{-1/2}\\) on the metrics\n"
           "\\cite{EHTW,EnglertHouart}, and",
     "very-extended algebra, induces the DeWitt metric \\(G_{-1/2}\\) on the metrics\n"
     "\\cite{EHTW,EnglertHouart}, the metric characterised by Theorem~\\ref{thm:gauge}, and"),
    ("E10", "\\emph{What it selects.} For a Lorentzian base and the gravitational sign\n"
            "\\(\\lambda<-1/4\\), the compact part",
     "\\emph{What it selects.} For a Lorentzian base and the gravitational sign\n"
     "\\(\\lambda<-1/4\\), within which the gauge condition of Theorem~\\ref{thm:gauge}\n"
     "characterises \\(\\lambda=-1/2\\), the compact part"),
    ("E11", "their \\texttt{*\\_run1\\_output.txt} logs beside it\\\\\n\\bottomrule",
     "their \\texttt{*\\_run1\\_output.txt} logs beside it\\\\\n" + ROW_A27 + "\n" + ROW_A28 + "\n\\bottomrule"),
    ("E12", "\\bibitem{GHP}", BIB_NEW + "\n\\bibitem{GHP}"),
]


def base_text():
    out = subprocess.run(["git", "show", f"{BASE_COMMIT}:restatement_paper/restatement.tex"], cwd=ROOT,
                         capture_output=True, check=True)
    return out.stdout


def apply(text):
    log = []
    for name, old, new in EDITS:
        n = text.count(old)
        if n != 1:
            raise SystemExit(f"{name}: anchor occurs {n} times, expected exactly once")
        text = text.replace(old, new)
        log.append((name, old, new))
    # E6: replace the old Remark rem:lambda by the two blocks
    n = text.count(OLD_REMARK_START)
    if n != 1:
        raise SystemExit(f"E6: remark anchor occurs {n} times, expected exactly once")
    i = text.index(OLD_REMARK_START)
    j = text.index("\\end{remark}", i) + len("\\end{remark}")
    old_remark = text[i:j]
    new_blocks = block("sec2_gauge_block.tex") + "\n\n" + block("sec2_volume_block.tex")
    text = text[:i] + new_blocks + text[j:]
    log.append(("E6", old_remark, new_blocks))
    return text, log


if __name__ == "__main__":
    base = base_text()
    path = RS / "restatement.tex"
    current = path.read_bytes()
    previous = None
    if MANIFEST.exists():
        previous = json.loads(MANIFEST.read_text(encoding="utf-8")).get("output_sha256")
    if current != base and sha(current) != previous:
        raise SystemExit(f"restatement.tex differs from {BASE_COMMIT} and from this script's last output: refusing")
    new_text, log = apply(base.decode("utf-8"))
    new = new_text.encode("utf-8")
    path.write_bytes(new)
    manifest = {
        "addition": "2026-10-10: a gauge characterisation of the DeWitt metric (Theorem thm:gauge) and the "
                    "volume element as a second characterisation (Proposition prop:volume)",
        "base_commit": BASE_COMMIT,
        "base_sha256": sha(base),
        "output_sha256": sha(new),
        "blocks": {nm: sha((BLOCKS / nm).read_bytes()) for nm in ("sec2_gauge_block.tex", "sec2_volume_block.tex")},
        "edits": [{"name": n, "old_sha256": sha(o.encode()), "new_sha256": sha(w.encode()), "old": o, "new": w}
                  for (n, o, w) in log],
    }
    MANIFEST.write_bytes(json.dumps(manifest, indent=1).encode("utf-8"))
    print(f"applied {len(log)} edits; restatement.tex {len(base)} -> {len(new)} bytes; sha256 {sha(new)}")
