"""Apply the stage-F manuscript correction; preserve exact pre-edit sources/PDFs."""
from pathlib import Path
import shutil,json
ROOT=Path('..');P=ROOT/'../archive/papers/reading_A';B=ROOT/'results'/'canonical_higgs_before'
B.mkdir(exist_ok=True)
files=['main.tex','sec1_intro.tex','sec7_spectral.tex','sec8_status.tex','appA_numerics.tex']
for name in files:
    if (B/name).exists():raise RuntimeError('Pre-edit snapshot already exists; refuse to overwrite')
    shutil.copy2(P/name,B/name)
for src,dst in [(P/'main.pdf',B/'main.pdf'),(ROOT/'finite_geometry_reading_A_draft.pdf',B/'finite_geometry_reading_A_draft.pdf')]:
    if src.exists():shutil.copy2(src,dst)

p=P/'sec7_spectral.tex';t=p.read_text(encoding='utf-8-sig')
start=t.index('For the pure \\(\\mathbf{10}\\)')
end=t.index('\\subsection{Seesaw scale}',start)
t=t[:start]+r'''The historical scripts \\texttt{potential.py} and \\texttt{scan\\_x.py}
freeze the scalar quartics between \\(\\Lambda\\) and \\(m_R\\), apply the
singlet correction using cutoff couplings, and run a single effective
quartic below \\(m_R\\). They do not implement the coupled scalar running
of \\cite{CC2012}. The following historical numbers are exploratory
outputs of that prescription, not a completed spectral Higgs calculation.

For the pure \\(\\mathbf{10}\\) Dirac block (colour-diagonal,
\\(y_\\nu=y_t\\)), the historical prescription gives \\(m_t=186\\) GeV
and a Higgs estimate of roughly \\(177\\)--\\(178\\) GeV without singlet
mixing. At tree level, the \\(\\nu_R\\) Majorana condensate splits the
bidoublet: the up-type doublet receives a positive mass-squared shift
\\(2g_U^2w^2\\), while the down-type receives none. The singlet interaction
halves the up-type boundary quartic from \\(0.279\\) to \\(0.139\\), giving
roughly \\(171\\) GeV in the reduced-running prescription. This identifies
the tree-level ingredient of the canonical remedy; it neither tests its
full RG evolution nor establishes that the remedy is insufficient. The
same interaction does, however, act on the doublet made heavier by that
potential.

Writing \\(x=y_\\nu^2/y_t^2\\), the historical scan uses
\[
y_t(\\Lambda)=g_U\\sqrt{4/(3+x)},\\qquad
\\lambda_{\\rm eff}(\\Lambda)=4g_U^2\\frac{3-x^2}{(3+x)^2}.
\]
Within that prescription, \\(x\\approx2.07\\) accommodates a Higgs estimate
of \\(125.2\\) GeV and gives \\(m_t\\approx176\\) GeV. Its effective cutoff
quartic is negative, approximately \\(-0.056\\). This is not a demonstrated
stable solution. Conversely, a negative formal Schur complement at the
cutoff does not alone make the full two-field quartic unbounded. The
appropriate potential, thresholds and running must be checked together.

\\subsection{A coupled singlet control and its limits}\\label{sec:canonical-higgs}

For canonically normalised real fields, use
\[
V_4=\\tfrac14(\\lambda_hh^4+2\\lambda_{hs}h^2s^2+\\lambda_ss^4),
\\qquad
\\lambda_{\\SM}(M_s)=\\lambda_h(M_s)
-\\frac{\\lambda_{hs}(M_s)^2}{\\lambda_s(M_s)}.
\]
The second relation follows by eliminating the heavy singlet at its
threshold, or from the Schur complement of the stationary-point Hessian
\\cite{Threshold2012}. Running this combination alone from the cutoff is
not equivalent to running the three couplings and matching subsequently.
For positive self-couplings, high-field boundedness requires
\\(\\lambda_{hs}>-\\sqrt{\\lambda_h\\lambda_s}\\); a mixed stationary
vacuum additionally requires a positive mass-matrix determinant. These
are different tests.

As an independent control, the one-loop equations (16)--(20) of
\\cite{CC2012} were implemented literally, including their absence of
particle decoupling and dynamical Majorana-Yukawa terms. Measured SM gauge
couplings were run upward, with \\(g=g_2(\\Lambda)\\) chosen for the spectral
boundary and the gauge mismatch retained. Taking \\(v=246.22\\) GeV and
\\(n=y_\\nu^2/y_t^2\\), the boundary relations are
\[
\\lambda_h=4g^2\\frac{3+n^2}{(3+n)^2},\\quad
\\lambda_{hs}=8g^2\\frac{n}{3+n},\\quad
\\lambda_s=8g^2,\\quad y_t=\\frac{2g}{\\sqrt{3+n}}.
\]
The coupled control reproduces the canonical mass accommodation:
\begin{center}
\begin{tabular}{rrr}
\toprule
\\(\\log(\\Lambda/M_Z)\\) & Fitted \\(n\\) & Higgs mass proxy (GeV)\\\\
\midrule
25 & 1.667676 & 125.5\\\\
30 & 1.934910 & 125.5\\\\
35 & 2.227966 & 125.5\\\\
\bottomrule
\end{tabular}
\end{center}
All three scalar quartics remain positive on the sampled trajectories,
and the low-scale mixed Hessian is positive. This reproduces a literature
control, not Pati--Salam evolution or a pole-mass prediction. In the
middle control, \\(n=1\\) instead gives \\(156.703\\) GeV; the extra running
does not automatically fit the mass without a Yukawa choice.

A second conditional calculation includes the interaction
\\(-fsNN/2+\\mathrm{h.c.}\\) and the corresponding one-loop terms of
\\cite{HabaSinglet}, with \\(f(\\Lambda)=2g\\). Relative to the control,
\begin{align*}
16\\pi^2\\delta\\beta_{y_\\nu}&=\\tfrac12f^2y_\\nu,&
16\\pi^2\\beta_f&=f(4f^2+2y_\\nu^2),\\\\
16\\pi^2\\delta\\beta_{\\lambda_{hs}}&=2f^2\\lambda_{hs}-4f^2y_\\nu^2,&
16\\pi^2\\delta\\beta_{\\lambda_s}&=4f^2\\lambda_s-4f^4.
\end{align*}
At \\(\\log(\\Lambda/M_Z)=30\\), both heavy particles are removed at the
scalar scale \\(M_s\\) with tree matching; their unequal-mass finite
threshold corrections are omitted. With \\(w=M_s/\\sqrt{2\\lambda_s}\\)
and \\(M_N=fw\\), a simultaneous fit of the Higgs proxy \\(125.20\\) GeV
and the leading matching-scale seesaw proxy \\(0.05\\) eV is obtained at
\[
n=1.958875,\\qquad M_s=4.97212\\times10^{14}\\ {\\rm GeV},\\qquad
M_N=2.65720\\times10^{14}\\ {\\rm GeV}.
\]
The leading-QCD top pole proxy is \\(173.537\\) GeV. But the matched Higgs
quartic is \\(-0.0460843\\), and its SM evolution crosses zero already
near \\(1.506\\times10^7\\) GeV. Thus the mass fit does not establish an
absolutely stable vacuum. No tunnelling lifetime is calculated. On this
fitted branch a marginal zero-quartic matching point occurs near
\\(M_s=3.314\\times10^7\\) GeV, where the seesaw proxy is instead
\\(3.342\\times10^5\\) eV. These results expose a tension in the chosen
one-neutrino truncation; they do not exclude all flavour textures or
scalar spectra. Two-loop evolution, finite thresholds, pole matching and
Weinberg-operator running remain absent.

Finally, the geometry cannot yet inherit these SM controls. In the strict
trace potential the portal couples to the heavier doublet, and the
rank-one Majorana configuration has transverse negative directions
(Proposition~\\ref{prop:spectral-saddle}). A valid application requires a
stable vacuum, the actual surviving Higgs direction, all scalar and
fermion thresholds, and the full Pati--Salam quartic/Yukawa running.
The independently chosen potential of Section~\\ref{sec:dynamics} changes
those boundary conditions and takes its Higgs mass as an input. Evidence
and numerical controls are recorded in Appendix~\\ref{app:canonical-higgs}.

''' .replace('\\\\','\\')+t[end:]
# Preserve LaTeX row breaks: the raw block uses four slashes before conversion.
p.write_text(t,encoding='utf-8')

p=P/'sec1_intro.tex';t=p.read_text(encoding='utf-8-sig')
a=t.index('\\item (Section~\\ref{sec:spectral})');b=t.index('\\item (Section~\\ref{sec:quanta})',a)
t=t[:a]+r'''\item (Section~\ref{sec:spectral}) The declared composite scenario
reproduces the gauge-unification boundary calculation of \cite{CCvS2015}.
Historical Higgs estimates used frozen scalar quartics above the matching
scale and do not constitute a coupled spectral mass calculation. A new
SM-plus-singlet control reproduces the canonical Higgs accommodation,
while explicit Majorana running and tree matching expose a
mass--stability tension in the chosen one-neutrino truncation.
The strict trace potential still makes the portal-coupled doublet heavy
and does not stabilise the desired rank-one Majorana vacuum. Neither a
Higgs prediction nor a complete Pati--Salam quantum solution follows.
'''+t[b:];p.write_text(t,encoding='utf-8')

p=P/'sec8_status.tex';t=p.read_text(encoding='utf-8-sig');anchor='\\subsection{Inputs and boundaries of the result}'
t=t.replace(anchor,r'''The coupled Higgs--singlet control of Section~\ref{sec:canonical-higgs}
reproduces the canonical mass accommodation. Its Majorana-coupled
extension fits selected Higgs and neutrino mass proxies but fails the
positive-quartic diagnostic at the joint fit. This supersedes the claim
that the historical \(171\) GeV estimate had already tested the full
canonical remedy. It does not remove the strict spectral vacuum
obstruction or supply the missing Pati--Salam running.

'''+anchor);p.write_text(t,encoding='utf-8')

p=P/'appA_numerics.tex';t=p.read_text(encoding='utf-8-sig')
t+=r'''

\subsection{Canonical Higgs--singlet control (2026-09-21)}\label{app:canonical-higgs}
The frozen protocol and execution/correction log are in
\path{RESULTS_2026-09-21_canonical_higgs.md}. Exact matrix and matching
identities are certified by \path{scripts/canonical_higgs_geometry.py}
with output \path{results/canonical_higgs_geometry_run2_output.txt}; all
\(12\) symbolic residual tests pass. The coupled control and decoupling
diagnostics are in \path{scripts/canonical_higgs_running.py}, output
\path{results/canonical_higgs_running_run4_output.txt}; the maximum
DOP853/RK45 endpoint disagreement is \(5.61\times10^{-13}\), and the
Higgs-proxy difference is \(4.33\times10^{-11}\) GeV.
The source-normalisation conversion and dynamical Majorana extension are
in \path{scripts/canonical_higgs_majorana.py}, output
\path{results/canonical_higgs_majorana_output.txt}; all five exact beta
conversion residuals vanish, and the corresponding solver differences
are below \(7.71\times10^{-13}\) and \(8.88\times10^{-11}\) GeV.
The refined boundary and zero crossing are saved by
\path{scripts/canonical_higgs_followup.py}. JSON and trajectory files
retain the numerical evidence. These errors measure numerical solution
accuracy, not theoretical uncertainty. The local and high-field
quartic diagnostics are explicitly separate, and no full quantum vacuum
or pole spectrum is certified. Historical failed launches and their
source snapshots are retained; the corrections concern package paths,
a symbolic power substitution, failed-trajectory bookkeeping and
conditional reporting of a formal mixing expression.
''';p.write_text(t,encoding='utf-8')

p=P/'main.tex';t=p.read_text(encoding='utf-8-sig')
t=t.replace('18 September 2026 (integrated research draft)','21 September 2026 (canonical Higgs route revision)')
t=t.replace('The declared fundamental-scalar spectral potential has a rank-one saddle.',r'''A coupled Higgs--singlet control reproduces the canonical mass
accommodation; a conditional Majorana-coupled extension exposes a
mass--stability tension. The declared fundamental-scalar spectral
potential has a rank-one saddle.''')
t=t.replace('\\end{thebibliography}',r'''\bibitem{Threshold2012} J.~Elias-Mir\'o, J.~R.~Espinosa, G.~F.~Giudice, H.~M.~Lee, A.~Strumia, \emph{Stabilization of the Electroweak Vacuum by a Scalar Threshold Effect}, JHEP 06 (2012) 031, \href{https://arxiv.org/abs/1203.0237}{arXiv:1203.0237}.
\bibitem{HabaSinglet} N.~Haba, H.~Ishida, N.~Okada, Y.~Yamaguchi, \emph{Multiple-point principle with a scalar singlet extension of the Standard Model}, PTEP 2017 (2017) 013B03, \href{https://arxiv.org/abs/1608.00087}{arXiv:1608.00087}.
\end{thebibliography}''')
p.write_text(t,encoding='utf-8')
print('Updated five manuscript sources; originals and PDFs preserved in results/canonical_higgs_before.',flush=True)
