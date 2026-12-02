"""Referee test: the proposed BIG edits WITH the referee's required corrections (REFEREE_WU.txt), applied to a copy.
Writes big_ref2.tex here; never touches big.tex. Usage: py -I apply_corrected_ref.py
"""
import re, sys, pathlib
HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[4]
BIG = ROOT / "papers/BIG_complete_construction/big.tex"
MD = HERE.parents[1] / "BIG_EDITS_PROPOSED_2026-11-28.md"
md = MD.read_text(encoding="utf-8")
text = BIG.read_text(encoding="utf-8")

parts = re.split(r"\n(?=### E\d|E5[ab]\. Anchor)", md)
E = {}
for p in parts:
    m = re.match(r"(?:### )?(E\d+[ab]?)", p)
    if not m or m.group(1) == "E5":
        continue
    b = re.findall(r"```(?:latex)?\n(.*?)```", p, re.S)
    if len(b) >= 2:
        E[m.group(1)] = [b[0].rstrip("\n"), b[1].rstrip("\n")]

def sub(s, old, new):
    """replace old by new in s, matching any whitespace run in old against any whitespace run."""
    pat = r"\s+".join(re.escape(t) for t in old.split())
    s2, n = re.subn(pat, lambda m: new, s, count=1)
    if n != 1:
        sys.exit("substitution failed: " + old[:70])
    return s2

# E1
E["E1"][1] = (r"Remark~\ref{sign:loops} enters through the sextet part of E; with the sextet the running was later computed in one" "\n"
              r"reading, on the row \(\Lambda_b=10^{16}\)~GeV, at six further points and at the points of the benchmark below, and" "\n"
              r"D5 stays first there~\cite{Record}. The")
# E2a (re-anchored, two lines)
E["E2a"] = [r"With the measured Higgs mass the history fails at every scale" "\n"
            r"choice, and would need a top quark about \(0.2\)~GeV (\(0.7\sigma\)) lighter than the central value (Checks~IH",
            r"With the measured Higgs mass and two-loop Standard Model running the history fails at every scale" "\n"
            r"choice, and would need a top quark about \(0.2\)~GeV (\(0.7\sigma\)) lighter than the central value; at higher order" "\n"
            r"the edge lies just above the central value (below) (Checks~IH"]
# E2b: move after the Z3 paragraph; text corrections
a2b, r2b = E["E2b"]
body = r2b[len(a2b):].lstrip("\n")
body = sub(body, r"What changes is the scale. At the benchmark's \(\Lambda_b\) the sextet raises",
           r"What changes is the scale. At the first point's \(\Lambda_b=1.5\times10^{15}\)~GeV the sextet raises")
body = sub(body, r"with one on each side. So excluding", r"with one on each side (computed at \(\lambda_N=100\)). So excluding")
body = sub(body, r"and \(124.8\)--\(126.0\)~GeV with the improved matching.",
           r"and \(125.5\)--\(126.3\)~GeV with the improved matching along that direction (\(124.8\)--\(126.0\)~GeV along the tree direction).")
body = sub(body, r"the point works on one connected region", r"the benchmark works on one connected region")
body = sub(body, r"about a quarter of the first region", r"at most about a quarter of the first region")
body = sub(body, r"The benchmark's history gives one relation among measured quantities. During inflation the benchmark enters only through the light doublet's effective curvature coupling, so",
           "The benchmark's declared history also puts a condition on measured quantities. With the measured Higgs mass in\n"
           "place of the matched one, the benchmark enters during inflation only through the light doublet's effective curvature\n"
           "coupling, so")
body = sub(body, r"masses, and the measured Higgs mass,", r"masses~\cite{Marquard2015}, and the measured Higgs mass,")
body = sub(body, r"and an uncertainty of about \(0.36\)~GeV, of which \(0.15\)~GeV is theory and most of the rest comes from \(\alpha_s\); the world average \(M_t=172.57\pm0.29\)~GeV~\cite{PDG2024} lies \(0.06\)~GeV below the edge",
           "and an uncertainty of about \\(0.16\\)~GeV at fixed \\(\\alpha_s\\), \\(0.15\\)~GeV of it theory, or \\(0.36\\)~GeV with the\n"
           "uncertainty of \\(\\alpha_s\\) at its world average. With the inputs of PDG~2024~\\cite{PDG2024}, which the evaluation\n"
           "used, the world average \\(M_t=172.57\\pm0.29\\)~GeV lies \\(0.06\\)~GeV below the edge, and PDG~2026's\n"
           "\\(172.60\\pm0.27\\)~GeV~\\cite{PDG2026} lies \\(0.03\\)~GeV below it before the edge is re-evaluated with PDG~2026's\n"
           "\\(\\alpha_s\\) and \\(M_h\\)")
anch = r"\(\Spin(7,7)\) sentences, holds for any left--right-symmetric Pati--Salam model with these contents and this symmetry."
E["E2b"] = [anch, anch + "\n\n" + body]
# E3
E["E3"][1] = (r"keep it (Checks~VC, IH and~IH-R)~\cite{Record}. The top-quark statement is one of two-loop running: at higher order" "\n"
              r"the edge on the top-quark mass lies just above its central value (Remark~\ref{sign:neutral}). At the point adopted" "\n"
              r"after the colour sextet was included the checks of the light Higgs in inflation give the same verdicts; that D5" "\n"
              r"survives the reheating was not rechecked there.")
# E4
E["E4"][1] = sub(E["E4"][1], r"THM2: PREDICTS as corrected by its referee,", r"THM2: PREDICTS (the frozen label; central value corrected by its referee),")
E["E4"][1] = sub(E["E4"][1], r"\(+9.7\%\) at the benchmark's \(\Lambda_b\),", r"\(+9.7\%\) at \(\Lambda_b=1.5\times10^{15}\)~GeV,")
# E5b
E["E5b"][1] = sub(E["E5b"][1], r"\file{N/u16_start_test_2026-11-26/}, \file{N/curvature_coupling_xi_2026-11-26/}", r"\file{N/curvature_coupling_xi_2026-11-26/}")
E["E5b"][1] = sub(E["E5b"][1], r"each refereed, with its dispositions file, which takes precedence;",
                  r"each refereed, with its dispositions file, which takes precedence; \file{N/u16_start_test_2026-11-26/}, refereed, with \file{REFEREE_U16.txt} (no dispositions file);")
# E6
e6 = E["E6"][1]
e6 = sub(e6, r"blind to the flavour of a family", r"blind to the \(\UU(16)\) of one family's sixteen states")
e6 = sub(e6, r"Across the multiplets the weights lie in the strip mapped there,", r"Across the multiplets the weights lie in the strip mapped there at \(\lambda_N=1\),")
e6 = sub(e6, r"an effective curvature coupling of the light doublet no lower than survival requires, about \(-0.013\) at H\(_b\)'s fixed-order Higgs mass, where the declared history has about \(-0.04\).",
         "an effective curvature coupling of the light doublet no lower than survival requires; at H\\(_b\\) that requirement\n"
         "runs from about \\(-0.05\\) to \\(0\\) over the record's matched Higgs masses (\\(-0.013\\) at \\(125.35\\)~GeV), against\n"
         "about \\(-0.04\\) on the declared history, which is why that history is undecided.")
e6 = sub(e6, r"or a relation among independently measured quantities;", r"or a relation among independently measured quantities that rests on no declared input;")
e6 = sub(e6, r"under the gauged \(\Z_3\) only the \(\UU(8,8)\) square survives, \(p_F=p_S=\lambda_N\), which fails;",
         "under the gauged \\(\\Z_3\\), with the sextets' charges in \\(\\Sym^2\\) of the half-spin module, only the \\(\\UU(8,8)\\)\n"
         "square survives, \\(p_F=p_S=\\lambda_N\\), which fails (with H\\(_b\\)'s convention for the sextet \\(p_F\\) stays free, as\n"
         "in the last row but one);")
e6 = sub(e6, r"the one value in the strip, \(\tfrac14\),", r"the one value in the strip (mapped without the second sextet this structure brings), \(\tfrac14\),")
E["E6"][1] = e6
# E9
E["E9"][1] = ("The light-Higgs benchmark of Remark~\\ref{sign:neutral}, with its declared inflationary history, survives inflation only if\n"
              "\\(M_t\\lesssim172.6\\)~GeV at the central \\(\\alpha_s\\), a bound the world average is compatible with. It is in effect the\n"
              "Standard Model's metastability during inflation at that history's Hubble rate, with the benchmark entering through one\n"
              "effective curvature coupling: a one-sided condition on declared inputs, shared by any model with the same history and\n"
              "coupling, not a consequence of the geometry, and it lowers no count~\\cite{Record}.\n"
              "What a dynamics would have to supply to shorten Table~\\ref{led:tab:inputs} is the subject of Section~\\ref{sec:supply}, and\n"
              "what a start of the gauge loops would have to supply, of Section~\\ref{sup:sub:deeper}.")
# E10 re-anchored
a10 = r"by a new theorem, and Appendix~\ref{app:doors} lists the doors still open."
E["E10"] = [a10, a10 + " For the start of the gauge loops the record states the conditions in\n"
            "detail; the sharpest is a structural reason for the weight of the bidoublet in the boundary quartic, which the\n"
            "benchmark needs between about \\(0.18\\) and \\(0.33\\) of the overall coupling, as mapped with that coupling at one\n"
            "(Section~\\ref{sup:sub:deeper})."]
# E11
E["E11"][1] = ("global form has a falsifier, any \\(R\\)-odd state at any mass, such as a superpartner; it tests a declared input, not the\n"
               "geometry. The light-Higgs benchmark built on the declared vacuum, with its added items and a declared inflationary\n"
               "history, bounds the top-quark mass from above; the bound is in effect the Standard Model's metastability during\n"
               "inflation at that history's Hubble rate, the world average is compatible with it, and it tests the declared history,\n"
               "not the geometry.")
# new bibitem (to be INSPIRE-checked with tools/inspire_bib.py before use)
bib_anchor = text[text.find(r"\bibitem{Buttazzo2013}"):]
bib_anchor = bib_anchor[: bib_anchor.find("\n")]
E["BIB"] = [bib_anchor, bib_anchor + "\n" + r"\bibitem{Marquard2015} P.~Marquard, A.~V.~Smirnov, V.~A.~Smirnov, M.~Steinhauser, \emph{Quark mass relations to four-loop order in perturbative QCD}, Phys.\ Rev.\ Lett.\ 114 (2015) 142002, \arxiv{1502.01030}."]

for k, (a, r) in E.items():
    n = text.count(a)
    if n != 1:
        sys.exit(f"{k}: anchor count {n}")
pos = sorted(((text.find(a), k, a, r) for k, (a, r) in E.items()), reverse=True)
for p0, k, a, r in pos:
    new = (r + "\n\n" + a) if k == "E6" else r
    text = text[:p0] + new + text[p0 + len(a):]
(HERE / "big_ref2.tex").write_text(text, encoding="utf-8")
print("edits:", sorted(E), "lines:", text.count("\n") + 1)
lines0 = BIG.read_text(encoding="utf-8").split("\n"); lines1 = text.split("\n")
print("first differing line:", next(i for i, (x, y) in enumerate(zip(lines0, lines1)) if x != y) + 1)
