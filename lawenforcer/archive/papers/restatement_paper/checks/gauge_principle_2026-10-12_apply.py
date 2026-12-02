"""Apply the 12 October 2026 revision to restatement.tex: the selection rests on the gauge condition.

The selection results of the restatement use only the sign lambda < -1/4. Until now the paper took that sign from
general relativity (the sign of the conformal mode) and characterised the value -1/2 by the gauge condition. This
revision makes the gauge condition the premise: it forces the sign (Corollary cor:conformalsign) and fixes the value
(Theorem thm:gauge). It also brings in, by citation to the companion paper's third version:
  - the kinetic closure, the canonical reduction for every observer, the one-loop measure and the inventory of routes
    (Remark rem:lambda);
  - the field-variable dependence of the volume Hessian (Remark rem:volume), found by Test VH;
  - a remark on the so(4) factor and the diffeomorphism gauge (new Remark rem:so4 after rem:observers);
  - the projection of the lapse-and-shift directions onto V_- (Section 9).
New check rows: A29 (Tests DH and VH) and A30 (the so(4) soldering checks). A28 is updated to the companion's 87
checks. The checks table is split so that it fits the page.

Revised the same day after an independent referee report (must-fix 6-7, should-fix 8-13 of that report): the
sign statements no longer assume a positive overall factor, the measure weight is scoped to the cutoff that produces it,
rem:so4 no longer says the internal gauge "shares" V_- (Corollary cor:separate), and the Section 9 heading names the
gauge structure. Fourteen edits.

Every edit is an exact-anchor replacement that must match exactly once. The script refuses to run on a file that has
already been revised (it checks for the new label rem:so4). It writes a manifest with the SHA-256 of the file before and
after and the list of edits.

Run from restatement_paper/checks/:
    python gauge_principle_2026-10-12_apply.py
"""
import hashlib
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
TEX = HERE.parent / "restatement.tex"
MANIFEST = HERE / "gauge_principle_2026-10-12_manifest.json"

EDITS = [
    ("E1 date", r"""\date{24 September 2026; revised 26--29 September and 7 October 2026}""",
     r"""\date{24 September 2026; revised 26--29 September and 7, 10 and 12 October 2026}"""),

    ("E2 abstract: the condition forces the sign", r"""which the pure-gauge directions of light-like gravitational waves have zero
norm. We show that this signature selects the internal""",
     r"""which the pure-gauge directions of light-like gravitational waves have zero
norm, and that condition alone forces its conformal direction to have the sign
of the shifts, on which the signature rests. We show that this signature selects the internal"""),

    ("E3 Main Theorem A: the gauge condition is the premise", r"""For a Lorentzian base and \(\lambda<-1/4\), the sign of the conformal mode in
general relativity, the frame algebra of \((V,G_\lambda)\) is \(\so(6,4)\),
with maximal compact subalgebra \(\su(4)\oplus\su(2)\oplus\su(2)\). Within this
range the value \(\lambda=-1/2\) is characterised by a gauge condition: up to
scale, \(G_{-1/2}\) is the only bilinear form on \(V\) that gives the pure-gauge
directions of light-like waves zero norm. A gauge""",
     r"""For a Lorentzian base, let the fibre metric give the pure-gauge directions of
light-like waves zero norm and the graviton polarisations positive norm. Up to a
positive factor it is then \(G_{-1/2}\), whose conformal mode has the sign of the
shifts, as in general relativity. For every \(\lambda<-1/4\), and so for
\(G_{-1/2}\), the frame algebra of \((V,G_\lambda)\) is \(\so(6,4)\), with maximal
compact subalgebra \(\su(4)\oplus\su(2)\oplus\su(2)\); the selection results use
only this sign. A gauge"""),

    ("E4 Main Theorem A: references", r"""factors. (Theorem~\ref{thm:gauge}, Corollary~\ref{cor:psgauge},""",
     r"""factors. (Theorem~\ref{thm:gauge}, Corollaries~\ref{cor:conformalsign} and~\ref{cor:psgauge},"""),

    ("E5 conventions: check rows", r"""(A1)--(A28) and listed in Appendix~\ref{app:sources}.""",
     r"""(A1)--(A30) and listed in Appendix~\ref{app:sources}."""),

    ("E6 rem:lambda: the premise", r"""Every selection result below uses only \(\lambda<-1/4\), the sign of the conformal mode in general relativity
\cite{GHP}. Corollary~\ref{cor:conformalsign} shows that the gauge condition forces this sign: a form with null gauge
planes needs four negative directions, and the traceless sector supplies only the three shifts. Within that range,
Theorem~\ref{thm:gauge} characterises the value \(-1/2\).""",
     r"""Every selection result below uses only \(\lambda<-1/4\). We take as premise the gauge condition of
Theorem~\ref{thm:gauge}, and Corollary~\ref{cor:conformalsign} shows that it forces this sign: a form with null gauge
planes needs four directions of the sign of the shifts, and the traceless sector supplies only the three shifts. In
general relativity the same sign is the familiar sign of the conformal mode \cite{GHP}; the premise forces it
independently, as does the KO-six requirement of Section~\ref{sec:finite}. The same condition fixes the value:
Theorem~\ref{thm:gauge} characterises \(-1/2\)."""),

    ("E7 rem:lambda: the chain in the companion paper", r"""indefinite signature; a form of condition (b) that uses no base metric; and the conformal sign of
Corollary~\ref{cor:conformalsign}.""",
     r"""indefinite signature; a form of condition (b) that uses no base metric; and the conformal sign of
Corollary~\ref{cor:conformalsign}.
\item \emph{The chain.} The companion paper \cite{GaugeMetric} follows the condition further.
\begin{itemize}
\item In the linear de~Donder family, the gauge-fixed Fierz--Pauli symbol is \(\langle k,k\rangle\) times a fibre
metric only in the harmonic gauge with the Feynman weight, and that metric is \(G_{-1/2}\).
\item For every observer and in every dimension, the co-metric restricted to the primary constraints
\(\pi^{0\mu}=0\) is the inverse of a supermetric with parameter \(\lambda/(1+\lambda)\). It is the ADM supermetric
exactly at \(\lambda=-1/2\), and it is indefinite, the regime in which gravity attracts \cite{GiuliniKiefer}, exactly
for \(-1<\lambda<-1/n\).
\item At one loop in the minimal gauge, \(\lambda\) enters the measure only through the conformal direction, with
weight \(\log\bigl((1-\tfrac n2)/(1+n\lambda)\bigr)\) for the cutoff used there; at \(-1/2\) the measure reduces to its
normalisation.
\item Every other known route to \(\lambda\) adds a dynamics and one choice (a gauge, a canonical lift or a choice of
field variables), and agrees at the choice the condition singles out.
\end{itemize}
The statements are checked exactly (A28, A29)."""),

    ("E8 rem:volume: in the variables g", r"""action is the weight that makes the volume affine on the null gauge planes: the cosmological term and the gauge
structure select the same metric through one mechanism.""",
     r"""action is the weight that makes the volume affine on the null gauge planes: in the variables \(g_{\mu\nu}\), the
cosmological term and the gauge structure select the same metric through one mechanism.
\item \emph{Field variables.} The second variation is taken where \(\mathrm{vol}\) is not stationary, so it depends on
the field variables. In the inverse metric, the variables of the Dirac operator's symbol, it is a multiple of
\(G_{+1/2}\), of inertia \((7,3)\); in frame variables with a symmetric variation it is a multiple of \(G_{-1}\)
\cite[Prop.~7.4]{GaugeMetric}. The agreement is therefore a statement in the variables \(g_{\mu\nu}\), the ones, among
those compared, in which the volume is affine along the null gauge planes; Theorem~\ref{thm:gauge} uses no field
variables. It is also an off-shell statement: at a de~Sitter solution, curvature terms of the same order enter."""),

    ("E9 new Remark rem:so4 after rem:observers", r"""\cite{GW170817,OostMukohyamaWang}, unless a symmetry enforces \(c_3=-c_1\).
\end{remark}
""",
     r"""\cite{GW170817,OostMukohyamaWang}, unless a symmetry enforces \(c_3=-c_1\).
\end{remark}

\begin{remark}[The \(\so(4)\) factor and the diffeomorphism gauge]\label{rem:so4}
The \(\so(4)\cong\su(2)\oplus\su(2)\) factor has the dimension of the Lorentz algebra, being the compact real form of
its complexification. Its space \(V_-\), spanned by the shifts and the conformal mode
(Proposition~\ref{prop:volume}(v)), is where the diffeomorphism-gauge planes of light-like waves land: for null \(k\)
the \(G_{-1/2}\)-orthogonal projection maps \(N_k\) isomorphically onto \(V_-\). This soldering still supplies no
\(\so(4)\) connection \cite[Rem.~9.1]{GaugeMetric}.
\begin{itemize}
\item There is no nonzero Lorentz-equivariant linear map from covectors to \(V\).
\item The Lorentz algebra, transported to \(V_-\) by that projection, meets \(\so(V_-)\) only in the rotations about
\(k\).
\item \(\so(1,3)\) admits no nonzero real homomorphism into \(\so(4)\), since all its invariant forms are indefinite.
\item Averaging over light-like directions leaves the observer's soldering of lapse and shift, whose \(\so(4)\)-valued
image is the observer's \(\so(3)\) connection together with \(\nabla u\), placed by Weyl's unitary trick, not a Lie
homomorphism. A dynamical observer makes it a field, still not an independent \(\so(4)\) gauge field; the bound of
Remark~\ref{rem:observers} applies if it also orients the Majorana condensate.
\end{itemize}
Reading \(\su(2)\oplus\su(2)\) as the self-dual and anti-self-dual Lorentz algebra needs complexification, and it
conflicts with the Coleman--Mandula theorem, as in Corollary~\ref{cor:separate}. The diffeomorphism-gauge planes and the
\(\so(4)\) factor of the internal type meet in \(V_-\), where that type is read off; no connection passes between them,
and the internal gauge bundle stays separate (Corollary~\ref{cor:separate}). The statements are checked exactly (A30).
\end{remark}
"""),

    ("E10 Section 9: lapse and shift project onto V_-", r"""no propagating component, and both graviton polarisations lie in \(V_+\) (proof of
Corollary~\ref{cor:separate}).""",
     r"""no propagating component, and both graviton polarisations lie in \(V_+\) (proof of
Corollary~\ref{cor:separate}). With \(u^\flat=g(u,\cdot)\), the \(G_{-1/2}\)-orthogonal projection onto
\(V_-\) maps the lapse-and-shift directions \(\{u^\flat\odot\xi\}\) isomorphically onto \(V_-\), since no
nonzero \(u^\flat\odot\xi\) lies in \(V_+\); it does the same for the gauge planes of light-like waves
(Remark~\ref{rem:so4}; A30)."""),

    ("E11 Conclusion: the premise", r"""\emph{What it selects.} For a Lorentzian base and the gravitational sign
\(\lambda<-1/4\), within which the gauge condition of Theorem~\ref{thm:gauge}
characterises \(\lambda=-1/2\), the compact part of the frame algebra of the fibre is of""",
     r"""\emph{What it selects.} For a Lorentzian base and a fibre metric that gives the
pure-gauge directions of light-like waves zero norm and the graviton polarisations
positive norm, which fixes \(\lambda=-1/2\) (Theorem~\ref{thm:gauge}) and forces the
gravitational sign \(\lambda<-1/4\) on which the selection rests, the compact part
of the frame algebra of the fibre is of"""),

    ("E12 check row A28 updated; rows A29-A30 in a continuation table", r"""the general form and the shear identity: \texttt{gauge\_metric\_paper/}\allowbreak\texttt{ancillary/}, 64 checks\\""",
     r"""the general form, the shear identity, the kinetic closure, the canonical reduction, the field variables, the \(\so(4)\) factor and the measure: \texttt{gauge\_metric\_paper/}\allowbreak\texttt{ancillary/}, 87 checks\\
\bottomrule
\end{tabularx}
\end{center}

\begin{center}
\small
\begin{tabularx}{\linewidth}{@{}l>{\raggedright\arraybackslash}X@{}}
\toprule
& Check and location (continued)\\
\midrule
A29 & The canonical reduction and the field-variable dependence of the volume Hessian (Remarks~\ref{rem:lambda} and~\ref{rem:volume}): Tests DH and VH, the frozen protocols with appended results \texttt{spectral\_route\_2026-09/}\allowbreak\texttt{RESULTS\_2026-10-12\_testDH\_dirac\_hkt\_lambda.md} and \texttt{RESULTS\_2026-10-12\_testVH\_volume\_hessian.md}; Scripts \texttt{dh\_check.py} and \texttt{vh\_check.py}, with their logs in \texttt{spectral\_route\_2026-09/}\allowbreak\texttt{results/}\\
A30 & The \(\so(4)\) factor and the diffeomorphism gauge (Remark~\ref{rem:so4}, Section~\ref{sec:structural}): \texttt{spectral\_route\_2026-09/}\allowbreak\texttt{notes/}\allowbreak\texttt{so4\_soldering\_2026-10-12/}, \texttt{so4\_soldering\_checks.py}, 31 checks, with its report and log\\"""),

    ("E13 bibliography: GiuliniKiefer and GaugeMetric", r"""\bibitem{GHP} G.~W.~Gibbons, S.~W.~Hawking, M.~J.~Perry, \emph{Path integrals and the indefiniteness of the gravitational action}, Nucl.\ Phys.\ B 138 (1978) 141.""",
     r"""\bibitem{GHP} G.~W.~Gibbons, S.~W.~Hawking, M.~J.~Perry, \emph{Path integrals and the indefiniteness of the gravitational action}, Nucl.\ Phys.\ B 138 (1978) 141.
\bibitem{GiuliniKiefer} D.~Giulini, C.~Kiefer, \emph{Wheeler--DeWitt metric and the attractivity of gravity}, Phys.\ Lett.\ A 193 (1994) 21, arXiv:gr-qc/9405040.
\bibitem{GaugeMetric} \emph{Which metric on the space of metrics? One gauge principle, and what follows from it: the DeWitt parameter, the conformal sign, the canonical supermetric and the cosmological term}, companion draft, third version, 12 October 2026."""),

    ("E14 Section 9: heading of the sign paragraph", r"""\emph{The sign that selects Pati--Salam is a sign of general relativity.}""",
     r"""\emph{The sign that selects Pati--Salam is the sign of gravity's gauge structure.}"""),
]


def sha(b):
    return hashlib.sha256(b).hexdigest()


def main():
    raw = TEX.read_bytes()
    assert b"\r" not in raw, "restatement.tex is expected to be LF"
    text = raw.decode("utf-8")
    if r"\label{rem:so4}" in text:
        raise SystemExit("already revised (rem:so4 present); refusing to apply twice")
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
