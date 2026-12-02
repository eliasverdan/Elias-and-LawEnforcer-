"""Assemble the 7 October 2026 revision of the restatement: the cut to the kinematic answer.

The new restatement.tex is built from the pre-edit snapshot before_2026-10-07/restatement.tex (the 29 Sep
revision, 40 pp, committed be43e4e) by a fixed recipe:
  - "keep" segments copy line ranges of the snapshot verbatim, apart from the exact substitutions listed with
    them (each must occur exactly once in its range);
  - "new" segments insert the text blocks in checks/cut_2026-10-07/ ("%%KEEP a-b%%" inside a block is replaced by
    snapshot lines a-b verbatim);
  - bibliography entries that are no longer cited are removed, and three are added.
Every segment is recorded in checks/cut_2026-10-07_manifest.json with the sha256 of its source and of its output,
so that restatement_delivery_2026-10-07.py can verify that kept text is unchanged except as declared.

Run from restatement_paper/checks/:  python cut_2026-10-07_assemble.py
"""
import hashlib
import json
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
RS = HERE.parent
SNAP = RS / "before_2026-10-07" / "restatement.tex"
BLOCKS = HERE / "cut_2026-10-07"
OUT = RS / "restatement.tex"
MANIFEST = HERE / "cut_2026-10-07_manifest.json"
SNAP_SHA = "9e8afb16c9dc2c518f4ea896f5ffc241160a700cbff8825e31a2c7a269608646"

raw = SNAP.read_bytes()
if hashlib.sha256(raw).hexdigest() != SNAP_SHA:
    sys.exit("snapshot hash mismatch")
text = raw.decode("utf-8")
assert "\r" not in text
LINES = text.split("\n")  # LINES[i-1] is line i; the file ends with "\n", so the last element is ""


def sha(s):
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def lines(a, b):
    """Snapshot lines a..b inclusive, each with its newline."""
    return "".join(LINES[i - 1] + "\n" for i in range(a, b + 1))


def expect(a, prefix):
    if not LINES[a - 1].startswith(prefix):
        sys.exit(f"line {a} does not start with {prefix!r}: {LINES[a - 1][:80]!r}")


# Anchors that pin the recipe to the snapshot.
for ln, pre in [
    (69, r"\date{24 September 2026; revised 26, 27 and 28 September 2026}"),
    (74, r"\begin{abstract}"), (102, r"\end{abstract}"), (129, "This paper restates"),
    (134, r"\subsection{Main results}"), (139, r"\begin{mainthm}[Selection of the internal type]"),
    (152, r"\end{mainthm}"), (154, r"\begin{mainthm}[The Standard Model as a pure-spinor stabiliser]"),
    (163, r"\end{mainthm}"), (207, r"\begin{mainthm}[The vacuum datum]"), (218, r"\end{mainthm}"),
    (248, r"\end{mainthm}"), (250, r"\subsection{What is not claimed, and prior work}"),
    (252, "We do not derive"), (266, "The identification of the DeWitt signature"),
    (291, "(A1)--(A23)"), (673, r"\section{What the fibre does not supply}"),
    (800, r"\subsection{Where the gauge fields could come from}"), (1115, r"\end{remark}"),
    (1117, r"\subsection{The global form of the gauge group}"),
    (1280, r"\section{The spectral action and the Majorana vacuum}"), (1284, "For one family,"),
    (1309, r"is \(H=w\,e_\nu e_\nu^T\)"), (1314, "The bosonic action is Euclidean."),
    (1369, r"of \cite{ReadingA}, the fermion theory has tachyonic neutrinos."),
    (1371, r"\begin{lemma}[Homogeneous density]"), (1420, r"\subsection{Schur convexity"),
    (1535, r"\end{proof}"), (1537, r"\begin{remark}[Scope and checks]"), (1564, r"\end{remark}"),
    (1566, r"\subsection{Curved and compact backgrounds}"),
    (1695, r"\begin{proposition}[The charge bit survives holonomies and fluxes]"), (1726, r"\end{proof}"),
    (1750, r"\subsection{What would reverse the shape}"), (1789, r"\subsection{The doublet wall}"),
    (1842, "source of the bottom mass, are therefore inputs"), (1844, r"\section{The vacuum datum}"),
    (2018, r"\begin{assumption}[The Majorana vacuum]"), (2033, r"\cite[Prop.~3.5]{ReadingA}."),
    (2035, r"\begin{remark}[Principles examined]"), (2062, r"\end{remark}"),
    (2064, r"\section{Boundaries and a physical outside phase}"),
    (2320, r"\section{Predictive completions: pre-registered tests}"),
    (2585, r"\section{Conclusion: what the construction is}"),
    (2660, r"\emph{The local question.} "), (2675, "background."), (2677, r"\emph{Open problems.}"),
    (2697, "excluded by the top-quark mass."), (2699, r"\appendix"),
    (2700, r"\section{Sources and numerical checks}"), (2750, r"\begin{thebibliography}{99}"),
    (2813, r"\end{thebibliography}"), (2815, r"\end{document}"),
]:
    expect(ln, pre)

SUBS = {
    "fibre_type": [("(A1)--(A23)", "(A1)--(A25)"),
                   (r"A decomposition \(V=V_+\oplus V_-\) of this kind is a \emph{polarisation}. For" + "\n",
                    r"A decomposition \(V=V_+\oplus V_-\) of this kind is a \emph{polarisation};" + "\n"
                    r"equivalently, a \emph{majorant}, the positive definite form" + "\n"
                    r"\(G_R(v,w)=G(v_+,w_+)-G(v_-,w_-)\) on \(V\). For" + "\n")],
    "parity": [(r"with the observer polarisation of Section~\ref{sec:type}.",
                r"with the observer polarisation above.")],
    "limits_title": [(r"\section{What the fibre does not supply}\label{sec:limits}",
                      r"\section{The gauge bundle: what the fibre fixes and what it does not supply}\label{sec:limits}")],
    "setting": [(r"e_\nu=e_4\otimes e_\uparrow\). The bosonic action is" + "\n",
                 r"e_\nu=e_4\otimes e_\uparrow\)." + "\n")],
    "lorentzian": [("The bosonic action is Euclidean. The Lorentzian fermion theory it goes with\n"
                    "is fixed by the following proposition.",
                    r"The operators \(D_E\) are Euclidean. The Lorentzian fermion theory that goes" + "\n"
                    "with them is fixed by the following proposition.")],
    "globalform": [(r"Finally, in the representation of Section~\ref{sec:dynamics},",
                    r"Finally, in the representation of Section~\ref{sec:finitegeom},"),
                   (r"carrier: the Higgs \(X_R\) of the covariant-carrier test (Section~\ref{sec:testM}),",
                    r"carrier: the Higgs \(X_R\) of the multiple-point completion (Appendix~\ref{app:completions}),")],
    "lock": [(r"\subsection{Schur convexity and the gauge-kinetic lock}" + "\n",
              r"\subsection{Schur convexity and the gauge-kinetic lock}\label{sec:lock}" + "\n")],
    "shape_doublet": [(r"\subsection{What would reverse the shape}" + "\n",
                       r"\subsection{What would reverse the shape}\label{sec:shape}" + "\n"),
                      (r"\subsection{The doublet wall}" + "\n",
                       r"\subsection{The doublet wall}\label{sec:doublet}" + "\n")],
    "datum": [(r"With \(\pi\) as in Section~\ref{sec:dynamics},",
               r"With \(\pi\) as in Section~\ref{sec:finitegeom},")],
    "principles": [("insufficient, selecting against it, or available only in the identified reading",
                    "insufficient, undecided, selecting against it, or available only in the identified reading"),
                   (r"Boundaries and outside phases & do not supply it (Section~\ref{sec:boundaries})\\" + "\n",
                    r"Boundaries and outside phases & do not supply it (Remark~\ref{rem:boundaries})\\" + "\n"
                    r"Holonomies, fluxes and orbifold parities & insufficient: the charge bit survives them"
                    r" (Propositions~\ref{prop:chargebit} and~\ref{prop:orbifold-lift})\\" + "\n"
                    r"The holonomy sector of \(W_B\) as a superselection & undecided (label MARGINAL): its twisted"
                    r" gap reaches the size of the shape tachyon only for the lightest heavy spectra tested, never"
                    r" with the pre-registered margin; a window opens only at a lower \(W_R\) mass, not tested"
                    r" \cite{Completions}\\" + "\n")],
    "sources": [
        (r"concavity threshold of \(\varphi\); doublet coefficients",
         r"concavity threshold of \(\varphi\) (the bidoublet outside of \cite{RSFull}); doublet coefficients"),
        (r"A11 & Lock on curved and compact backgrounds (Theorem~\ref{thm:lockcurved}, Remark~\ref{rem:curvedscan}):",
         r"A11 & Lock on curved and compact backgrounds (Remark~\ref{rem:lockscope}(i); \cite{RSFull}):"),
        (r"A12 & Tests A and C (Section~\ref{sec:tests}):",
         r"A12 & Tests A and C (Appendix~\ref{app:completions}):"),
        (r"A13 & Flat gauge backgrounds (Propositions~\ref{prop:classlock}, \ref{prop:chargebit}"
         r" and~\ref{prop:orbifold-lift}, Remark~\ref{rem:gauge-caveat}):",
         r"A13 & Flat gauge backgrounds (Remark~\ref{rem:lockscope}(ii), Propositions~\ref{prop:chargebit}"
         r" and~\ref{prop:orbifold-lift}; \cite{RSFull}):"),
        (r"A15 & The Hessian at the physical hierarchy (the local question in Section~\ref{sec:conclusion}):",
         r"A15 & The Hessian at the physical hierarchy (Remark~\ref{rem:local}):"),
        (r"A16 & The enlarged tangent group (Section~\ref{sec:conclusion}):",
         r"A16 & The enlarged tangent group (Sections~\ref{sec:structural} and~\ref{sec:conclusion}):"),
        (r"A17 & Kaluza--Klein on \(N\) (Propositions~\ref{prop:kk}, \ref{prop:kkindex} and~\ref{prop:nohiggs},"
         r" Remarks~\ref{rem:kkcouplings} and~\ref{rem:finitehiggs}):",
         r"A17 & Kaluza--Klein on \(N\) and the finite-Higgs completion (Section~\ref{sec:gaugeorigin},"
         r" Appendix~\ref{app:completions}):"),
        (r"A18 & The control identity and the thresholds (Proposition~\ref{prop:control},"
         r" Corollary~\ref{cor:subplanck}):",
         r"A18 & The control identity and the thresholds (Section~\ref{sec:gaugeorigin}):"),
        (r"A19 & The flux vacua (Proposition~\ref{prop:fvs}):",
         r"A19 & The flux vacua (Section~\ref{sec:gaugeorigin}):"),
        (r"A20 & Composite vectors (Proposition~\ref{prop:hls}):",
         r"A20 & Composite vectors (Section~\ref{sec:gaugeorigin}):"),
        (r"A21 & Test M, its robustness and the window (Propositions~\ref{prop:testM} and~\ref{prop:testT4}):",
         r"A21 & Test M, its robustness and the window (Appendix~\ref{app:completions}):"),
        (r"A22 & The covariant carrier (Proposition~\ref{prop:testLD}):",
         r"A22 & The covariant carrier (Appendix~\ref{app:completions}):"),
        (r"\texttt{working/spin\_ps\_check.py}\\" + "\n" + r"\bottomrule",
         r"\texttt{working/spin\_ps\_check.py}\\" + "\n"
         r"A24 & What the declared construction predicts, the three-family Peccei--Quinn residual and strong CP"
         r" (Section~\ref{sec:doublet}, Section~\ref{sec:conclusion} and Appendix~\ref{app:completions}): Test DIP,"
         r" \texttt{spectral\_route\_2026-09/}\allowbreak\texttt{RESULTS\_2026-09-28\_declared\_input\_predictions.md};"
         r" its notes and scripts in \texttt{spectral\_route\_2026-09/}\allowbreak\texttt{notes/}\allowbreak"
         r"\texttt{declared\_predictions\_2026-09-28/}\\" + "\n"
         r"A25 & The later completions and Test S (Appendix~\ref{app:completions}, Remark~\ref{rem:principles}):"
         r" \texttt{spectral\_route\_2026-09/}\allowbreak\texttt{RESULTS\_2026-09-29\_testBAU\_baryogenesis.md},"
         r" \texttt{RESULTS\_2026-09-29\_testBAU-E\_edge\_followup.md},"
         r" \texttt{RESULTS\_2026-09-30\_testBAU-S\_typeII\_sign.md},"
         r" \texttt{RESULTS\_2026-09-30\_testBAU-L\_doublet\_leptogenesis.md},"
         r" \texttt{RESULTS\_2026-09-30\_testS\_superselected\_D5.md} and"
         r" \texttt{RESULTS\_2026-09-30\_testMSigma\_mpp\_sigma\_closure.md}; frozen and not run:"
         r" \texttt{RESULTS\_2026-09-30\_testBAU-D\_delta\_floor.md} and"
         r" \texttt{RESULTS\_2026-10-01\_testMJ\_joint\_option1.md}, each with its closure record\\" + "\n"
         r"\bottomrule"),
    ],
    "bibliography": [
        ("draft, 27 September 2026 (physical-hierarchy revision).",
         "draft, 28 September 2026 (gauge-field-origin revision)."),
        (r"\bibitem{HLS} L.~McCurrach, Test HLS, composite Pati--Salam gauge fields from the observer majorant: frozen"
         r" protocol and results, research record, 28 September 2026." + "\n",
         r"\bibitem{HLS} L.~McCurrach, Test HLS, composite Pati--Salam gauge fields from the observer majorant: frozen"
         r" protocol and results, research record, 28 September 2026." + "\n"
         r"\bibitem{RSFull} L.~McCurrach, \emph{What the space of Lorentzian metrics selects in the Standard Model,"
         r" and what must be declared}, the full draft as revised on 29 September 2026 (40~pp.), research record"
         r" (\texttt{restatement\_paper/}\allowbreak\texttt{before\_2026-10-07/}\allowbreak\texttt{restatement.tex})." + "\n"
         r"\bibitem{DIP} L.~McCurrach, Test DIP, what the declared-input construction predicts: frozen protocol and"
         r" results, research record, 28 September 2026." + "\n"
         r"\bibitem{Completions} L.~McCurrach, Tests BAU, BAU-E, BAU-S, BAU-L, S and M-Sigma, and Tests BAU-D and"
         r" M-J (frozen, not run): frozen protocols and results, research record, 29 September -- 7 October 2026." + "\n"),
    ],
}


def block(name):
    s = (BLOCKS / name).read_text(encoding="utf-8")
    assert "\r" not in s
    return s


def expand(s):
    def rep(m):
        a, b = int(m.group(1)), int(m.group(2))
        return lines(a, b).rstrip("\n")
    return re.sub(r"%%KEEP (\d+)-(\d+)%%", rep, s)


RECIPE = [
    ("keep", 1, 68, None),
    ("new", "date", r"\date{24 September 2026; revised 26--29 September and 7 October 2026}" + "\n"),
    ("keep", 70, 73, None),
    ("new", "abstract.tex", None),
    ("keep", 103, 128, None),
    ("new", "intro_restates.tex", None),
    ("keep", 133, 133, None),
    ("new", "main_results.tex", None),
    ("keep", 249, 251, None),
    ("new", "not_claimed.tex", None),
    ("keep", 265, 504, "fibre_type"),
    ("keep", 757, 780, "parity"),
    ("new", "blank", "\n"),
    ("keep", 505, 672, None),
    ("new", "finitegeom_head.tex", None),
    ("keep", 1284, 1309, "setting"),
    ("keep", 1313, 1369, "lorentzian"),
    ("new", "blank", "\n"),
    ("keep", 673, 756, "limits_title"),
    ("keep", 782, 799, None),
    ("new", "gaugeorigin.tex", None),
    ("keep", 1116, 1279, "globalform"),
    ("new", "dynamics_head.tex", None),
    ("keep", 1371, 1536, "lock"),
    ("new", "lockscope.tex", None),
    ("keep", 1565, 1565, None),
    ("keep", 1750, 1842, "shape_doublet"),
    ("new", "doublet_threefam.tex", None),
    ("keep", 1843, 1843, None),
    ("new", "boundaries.tex", None),
    ("new", "blank", "\n"),
    ("keep", 1844, 2033, "datum"),
    ("new", "rem_local", None),
    ("new", "blank", "\n"),
    ("new", "chargebit_intro.tex", None),
    ("keep", 1695, 1727, None),
    ("keep", 1728, 1748, None),
    ("new", "chargebit_close.tex", None),
    ("keep", 2035, 2062, "principles"),
    ("new", "blank", "\n"),
    ("new", "structural.tex", None),
    ("new", "blank", "\n"),
    ("new", "conclusion.tex", None),
    ("keep", 2698, 2699, None),
    ("new", "app_completions.tex", None),
    ("new", "blank", "\n"),
    ("keep", 2700, 2749, "sources"),
    ("keep", 2750, 2815, "bibliography"),
]


REM_LOCAL_SUB = (r"tachyonic \(\Sigma\) direction;",
                 r"tachyonic direction along the field \(\Sigma\) of \cite{CCvS2013} that separates the lepton"
                 "\n" r"from the quark Dirac masses;")


def rem_local():
    body = lines(2660, 2675)
    prefix = r"\emph{The local question.} "
    assert body.startswith(prefix)
    assert body.count(REM_LOCAL_SUB[0]) == 1
    body = body.replace(REM_LOCAL_SUB[0], REM_LOCAL_SUB[1])
    return "\n" + r"\begin{remark}[The local question]\label{rem:local}" + "\n" + body[len(prefix):] + r"\end{remark}" + "\n"


out_parts, manifest = [], []
for seg in RECIPE:
    if seg[0] == "keep":
        _, a, b, subkey = seg
        src = lines(a, b)
        dst = src
        applied = []
        for old, new in SUBS.get(subkey, []) if subkey else []:
            n = dst.count(old)
            if n != 1:
                sys.exit(f"substitution in {a}-{b} ({subkey}) occurs {n} times: {old[:70]!r}")
            dst = dst.replace(old, new)
            applied.append({"old": old, "new": new})
        out_parts.append(dst)
        manifest.append({"kind": "keep", "lines": [a, b], "source_sha256": sha(src), "output_sha256": sha(dst),
                         "substitutions": applied})
    else:
        _, name, literal = seg
        if name == "rem_local":
            s = rem_local()
            manifest.append({"kind": "moved", "name": "rem:local from lines 2660-2675", "output_sha256": sha(s),
                             "substitutions": [{"old": REM_LOCAL_SUB[0], "new": REM_LOCAL_SUB[1]}]})
        elif literal is not None:
            s = literal
            manifest.append({"kind": "new", "name": name, "output_sha256": sha(s)})
        else:
            s = expand(block(name))
            manifest.append({"kind": "new", "name": name, "output_sha256": sha(s),
                             "keeps": re.findall(r"%%KEEP (\d+-\d+)%%", block(name))})
        out_parts.append(s)

doc = "".join(out_parts)
assert doc.endswith("\\end{document}\n"), doc[-40:]

# prune bibliography entries that are no longer cited
body, bib = doc.split(r"\begin{thebibliography}{99}")
cited = set()
for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", body):
    cited.update(k.strip() for k in m.group(1).split(","))
kept_bib, pruned = [], []
for ln in bib.split("\n"):
    m = re.match(r"\\bibitem\{([^}]*)\}", ln)
    if m and m.group(1) not in cited:
        pruned.append(m.group(1))
        continue
    kept_bib.append(ln)
doc = body + r"\begin{thebibliography}{99}" + "\n".join(kept_bib)
bibkeys = set(re.findall(r"\\bibitem\{([^}]*)\}", doc))
missing = sorted(cited - bibkeys)
if missing:
    sys.exit(f"cited but no bibitem: {missing}")

OUT.write_bytes(doc.encode("utf-8"))
MANIFEST.write_bytes(json.dumps({
    "snapshot": str(SNAP.relative_to(RS)), "snapshot_sha256": SNAP_SHA, "output_sha256": sha(doc),
    "pruned_bibitems": pruned, "segments": manifest}, indent=2).encode("utf-8") + b"\n")
print(f"wrote {OUT.name}: {doc.count(chr(10))} lines (snapshot {len(LINES) - 1}); pruned bibitems: {pruned}")
