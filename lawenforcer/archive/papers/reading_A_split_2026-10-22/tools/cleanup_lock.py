"""Cleanup pass for the lock paper, 22 October 2026.

Applied by split.py after the split and after the fg pass (skip with --no-clean). Each edit must match exactly
once. Items: notes/paper_readiness_2026-10-21/working/reading_a_readiness.txt (M2 AI narrative, M3 revision
history and labels, M4 Peccei-Quinn and strong CP, M5 the lock theorem against the restatement's Lemma 7.4,
M6 the lock's extensions, M11 evidence; S2 the Q9 paragraph, S4 strict K2 and the cone, S8 Michel), and
SPLIT.md section 8 (the record's equation (8), the double "of", "re-run for this revision", the naming).
The restatement numbers used here (Sec. 6.2, 7.2, 7.4, Lemma 7.4, Rem. 7.6) are those of its 22 October draft.
"""

PAPER = 'lock'
EDITS = []


def E(name, old, new):
    EDITS.append((name, old, new))


# ---------------------------------------------------------------- sec3b_correlated.tex
# S4: strict K2 excludes the precursor as an elementary field; the cone results assume it.
E('sec3b_correlated.tex', r"""is then a truncation whose stability properties differ, as
Section~\ref{sec:rg} shows.""", r"""is then a truncation whose stability properties differ, as
Section~\ref{sec:rg} shows. If, as in \cite[Sec.~6.2]{Restatement}, the
global form of the gauge group is taken for every field, every boson is
even under the central element that acts as \(-1\) on the fermions. The
precursor \(X\), a boson in \(\mathbf4\otimes\mathbf2_R\), is then excluded as
an elementary field, and the arena, classical and quantum, is the linear
field; the cone results below assume an elementary or protected precursor.""")

# ---------------------------------------------------------------- vacuum.tex
# M4: one-family scope of the Peccei-Quinn and axion statements; strong CP.
E('vacuum.tex', r"""is excluded. The doublet splitting and an explicit Peccei--Quinn breaking,
or another source of \(m_b\), are therefore inputs (A.4).""", r"""is excluded. The doublet splitting and an explicit Peccei--Quinn breaking,
or another source of \(m_b\), are therefore inputs (A.4). These are
one-family statements: with three generic families the Yukawa matrices break
the Peccei--Quinn phase explicitly \cite[Sec.~7.4]{Restatement}, and the
doublet splitting remains an input in every case. Strong CP is not solved:
the parity-allowed complex mixing of the bidoublet with the
\((\mathbf{15},\mathbf2,\mathbf2)\), induced by the Majorana vacuum, gives
\(\bar\theta=O(1)\) with or without the Peccei--Quinn phase, so \(\bar\theta\)
is a declared input \cite{Restatement}.""")
# M3: revision language.
E('vacuum.tex', r"""identification is not new, and two corrections to its earlier statement
here are needed.""", r"""identification is not new, but two qualifications are needed.""")
# S8: Michel's criterion cited.
E('vacuum.tex', r"""Michel's
maximal-isotropy criterion selects against it,""", r"""Maximal
isotropy read as a selection rule (the Michel--Radicati conjecture; what
\cite{MichelRadicati,Michel1980} prove is that every invariant function has
extrema on the strata of maximal little group) selects against it,""")
E('vacuum.tex', r"""the \(\Delta\)-Hessian has now been computed at the physical hierarchy""",
  r"""the \(\Delta\)-Hessian has been computed at the physical hierarchy""")
# S4: the cone needs an elementary or protected precursor.
E('vacuum.tex', r"""linear model's instability was an artefact of the field space. These""",
  r"""linear model's instability does not occur on the cone, which needs an
elementary or protected precursor (Section~\ref{sec:correlated-quantum}). These""")
# The record's equation (8) is not leaned on; the Section is cited instead.
E('vacuum.tex', r"""independent potential \eqref{RC-eq:positive-potential} of~\cite{DynamicsRecord} has exactly this
sign, in its term \(\kappa(t^2-q)\).""", r"""independently chosen effective potential of
\cite[Sec.~\ref{RC-sec:dynamics}]{DynamicsRecord} has exactly this sign.""")
# M5: the lock's form-factor reading holds for admissible cutoffs.
E('vacuum.tex', r"""Section~\ref{sec:lock} shows that, for flat space and constant fields, no
cutoff function whose gauge form factor stays positive below about""", r"""Section~\ref{sec:lock} shows that, for flat space and constant fields, no
admissible cutoff function whose gauge form factor stays positive below about""")
E('vacuum.tex', r"""nonidentity twists on the unchanged representation has been read but not
independently re-run.""", r"""nonidentity twists on the unchanged representation is not re-derived
here.""")
E('vacuum.tex', r"""kinetic verdict is therefore confirmed within the Hermitian slice,""",
  r"""negative kinetic sign therefore holds within the Hermitian slice,""")
E('vacuum.tex', r"""Its vacuum
verdict falls under""", r"""Its vacuum
question falls under""")
E('vacuum.tex', r"""metric at \(\lambda=-1/2\) with signature \((6,4)\) --- a premise here,
not a result --- the only term""", r"""metric at \(\lambda=-1/2\) with signature \((6,4)\) --- a premise here,
not a result, and one that the reading decision of
\cite[Sec.~\ref{FG-sec:reading}]{FiniteGeometry} excludes --- the only term""")
E('vacuum.tex', r"""Let \(f\) be a cutoff function of either sign with convergent moments,
and let
\begin{equation}\label{eq:lock-formfactor}
 \pi_f(q)=4\int_0^1\xi(1-\xi)\,f\bigl(\xi(1-\xi)q\bigr)\,d\xi,
 \qquad q=p^2/\Lambda^2 ,
\end{equation}
be the form factor of the gauge kinetic term that the same action induces
from one Dirac-type sector at Euclidean momentum \(p\). Then
\(\pi_f(0)=\tfrac23f_0\), and for \(f(v)=e^{-v}\) it is the spinor-QED
proper-time kernel. For every nonnegative spectrum \(m'\) with""", r"""Let \(f\) be a cutoff function of either sign with
\(\int_0^\infty(1+u)|f(u)|\,du<\infty\), and let
\begin{equation}\label{eq:lock-formfactor}
 \pi_f(q)=4\int_0^1\xi(1-\xi)\,f\bigl(\xi(1-\xi)q\bigr)\,d\xi,
 \qquad q=p^2/\Lambda^2 .
\end{equation}
Then \(\pi_f(0)=\tfrac23f_0\), and for \(f(v)=e^{-v}\) it is the spinor-QED
proper-time kernel \cite{BV,PeskinSchroeder}. For an admissible cutoff,
\(f(u)=\int e^{-\tau u}\,d\nu(\tau)\) real for \(u\ge0\), with \(\nu\) a finite
complex measure supported in \(\{\operatorname{Re}\tau>0\}\) and
\(\int(\operatorname{Re}\tau)^{-2}\,d|\nu|(\tau)<\infty\)
\cite[Sec.~7.2]{Restatement}, which satisfies the integrability condition
above, \(\pi_f\) is the form factor of the gauge kinetic term that the same
action induces from one Dirac-type sector at Euclidean momentum \(p\)
\cite[Lemma~7.4]{Restatement}. For every nonnegative spectrum \(m'\) with""")
E('vacuum.tex', r"""spectrum is never below a spread spectrum of the same norm. A spectral
action of this class that prefers the rank-one Majorana vacuum at total""", r"""spectrum is never below a spread spectrum of the same norm. A spectral
action with an admissible cutoff that prefers the rank-one Majorana vacuum at total""")
# M6: the extensions recorded in the restatement's Remark 7.6.
E('vacuum.tex', r"""Remark~\ref{rem:lock-sectors}, the heavy up-type doublet. The theorem has
not been extended to curvature and \(a_6\) terms or to non-constant
(Wilson-line) backgrounds; for Lorentzian signature see
Remark~\ref{rem:lorentzian-lock}.
Section~\ref{sec:a6} found the \(a_6\) fibre coupling shape-blind, and
non-constant backgrounds are the one place in this class where a
spectral preference could still arise.""", r"""Remark~\ref{rem:lock-sectors}, the heavy up-type doublet. For completely
monotone cutoffs \cite[Rem.~7.6]{Restatement} records two extensions: the
\(H\)-dependent density stays Schur-convex on every Riemannian
four-manifold, compact or of bounded geometry, whose background gauge field
acts trivially on the right-handed slots; and on every flat Pati--Salam
background with a parallel finite Dirac operator the action is a positively
weighted sum of single traces, one for each isotypic class of the holonomy,
so the lock holds class by class. Across classes it can fail: a holonomy
that puts \(\nu_R\) and \(e_R\) in different classes can make a rank-one
condensate cheaper than the spread near the cutoff scale, although such a
holonomy leaves no Higgs zero mode \cite[Prop.~8.9]{Restatement}. For
Lorentzian signature see Remark~\ref{rem:lorentzian-lock}.
Section~\ref{sec:a6} found the \(a_6\) fibre coupling shape-blind. Non-flat
gauge backgrounds in the broken directions, beyond quadratic order, remain
open.""")
# M3 and the naming (as in fg): protocol labels, "reading A", "repaired".
E('vacuum.tex', r"""random seed, repeated the scan with the same outcome, and its label is
that the lock holds (A.6).""", r"""random seed, repeated the scan with the same outcome (A.6).""")
E('vacuum.tex', r"""Krein square of reading~A's own composition the Majorana arena is sampled""",
  r"""Krein square of the composition \((\Jp,\chim)\) the Majorana arena is sampled""")
E('vacuum.tex', r"""finds tachyonic. The repaired
composition has its finite masses""", r"""finds tachyonic. The
composition \((\Jm,\gF)\) has its finite masses""")
# S2: the Q9 paragraph, with the record's equation replaced by its Section.
E('vacuum.tex', r"""\cite{Li1974,Karimi}, is the one that gives \(\eta>0\), and
\eqref{RC-eq:positive-potential} of~\cite{DynamicsRecord} is a declared instance of it.""",
  r"""\cite{Li1974,Karimi}, is the one that gives \(\eta>0\), and the
independently chosen effective potential of
\cite[Sec.~\ref{RC-sec:dynamics}]{DynamicsRecord} is a declared instance of it.""")
E('vacuum.tex', r"""with \(c_2>c_1>0\). On the minimal
arena, the cone with the colour-universal \((1,2,2)\), its one sign gives""",
  r"""with \(c_2>c_1>0\). On the cone with
the colour-universal \((1,2,2)\), its one sign gives""")
E('vacuum.tex', r"""Standard-Model direction. But it predicts nothing, since \(c_2\) absorbs
the Higgs mass.""", r"""Standard-Model direction. But it predicts nothing, since \(c_2\) absorbs
the Higgs mass. On the linear field at tree level the same sign selects the
whole rank-one orbit with its orientation free; and if
\(\SU(2)_L\times\SU(2)_R\)-invariant tree masses, one for \(H\) and one common
to the bidoublet, are tuned to make the up-type doublet light at the Majorana
vacuum, that doublet's own vacuum, with \(H=0\), is deeper than the
Standard-Model one for every \(c_2>c_1>0\) \cite[Sec.~3.4]{ExchangeCheck}.
The one-loop claim has not been tested on
the linear field, and the cone needs an elementary or protected precursor
(Section~\ref{sec:correlated-quantum}).""")
E('vacuum.tex', r"""compression of \eqref{RC-eq:positive-potential} of~\cite{DynamicsRecord}, not a supplier of it.""",
  r"""compression of that potential, not a supplier of it.""")
E('vacuum.tex', r"""\(\Tr(\chim F)\) of reading A is an instance.""",
  r"""\(\Tr(\chim F)\) with the fibre's own Krein form is an instance.""")
E('vacuum.tex', r"""sign, the orientation term \(\eta\|S\|^2\) of
\eqref{RC-eq:positive-potential} of~\cite{DynamicsRecord}, is needed as well (A.4).""",
  r"""sign, a positive orientation term on the sextet part \(P_6H\), as in the
independently chosen potential of \cite[Sec.~\ref{RC-sec:dynamics}]{DynamicsRecord},
is needed as well (A.4).""")
E('vacuum.tex', r"""The decision is FAIL, as the protocol's stated prior expected.""",
  r"""No outside passes, which is the outcome the protocol expected.""")
E('vacuum.tex', r"""split, which is Assumption~\ref{ass:vacuum} itself. The boundary line is
therefore closed.""", r"""split, which is Assumption~\ref{ass:vacuum} itself. Boundaries
therefore do not select the vacuum.""")

# ---------------------------------------------------------------- appA_numerics.tex
# M11: neutral preamble; M2/M3: no agent or orchestrator narrative, run histories, hashes or labels.
E('appA_numerics.tex', r"""folder of the work plan \texttt{spectral\_route\_2026-09/} (moved out of
\texttt{workplans/} on 22 September 2026).  Tolerances \(10^{-8}\) unless stated; random elements use
fixed seeds recorded in the scripts. Historical certificates retain their recorded environments.""",
  r"""folder of the directory \texttt{spectral\_route\_2026-09/} of the accompanying
archive.  Tolerances \(10^{-8}\) unless stated; random elements use
fixed seeds recorded in the scripts. Each entry was run in its recorded
environment, and failed runs and their corrections are kept with the scripts.""")
E('appA_numerics.tex', r"""The immutable protocol is
\path{RESULTS_2026-09-21_correlated_fluctuations.md}; proofs and complete
scope are in""", r"""Protocol \path{RESULTS_2026-09-21_correlated_fluctuations.md}, frozen
before the computation; proofs and scope are in""")
E('appA_numerics.tex', r"""quantum action or pole fit.
Initial square-versus-rectangular matrix units, symbolic assumptions,
structural eigenvalue comparison and JSON key serialization defects
were corrected and rerun. An expensive polynomial expansion was
interrupted and replaced by a checked invariant Hessian. All initial
logs and relevant sources are retained; no frozen criterion was changed.""", r"""quantum action or pole fit. No frozen criterion was changed.""")
E('appA_numerics.tex', r"""Registered in \path{RESULTS_2026-09-21_vacuum_priorities.md} and
\path{RESULTS_2026-09-21_twisted_extension.md}; the proofs and complete
scope are in""", r"""Protocols \path{RESULTS_2026-09-21_vacuum_priorities.md} and
\path{RESULTS_2026-09-21_twisted_extension.md}; the proofs and scope are
in""")
E('appA_numerics.tex', r"""the registered audit
script certifies all \(54\) of this pass, including the twenty above.""", r"""an audit
script certifies all \(54\) checks, including the twenty above.""")
E('appA_numerics.tex', r"""The vacuum verdicts registered in these two notes are superseded by
A.3: they were tree-level minimisations of the truncation at the
cutoff. The images, trace identities, section and heat-kernel data are
unaffected. The principal-symbol argument excluding nonidentity twists on the
unchanged representation was read rather than re-run.""", r"""These scripts also minimised the truncated potential at tree level; by
Proposition~\ref{prop:no-tree-vacuum} its stationary points lie at the cutoff,
so only the images, trace identities, section and heat-kernel data are used
here (A.3). The principal-symbol argument excluding nonidentity twists on the
unchanged representation was not re-derived.""")
E('appA_numerics.tex', r"""\paragraph{A.3: independent audit, stages A--H (2026-09-22).}\mbox{}\par
Registered in""", r"""\paragraph{A.3: the exact density, the running and the twisted sector (2026-09-22).}\mbox{}\par
An independent audit in eight stages, A--H, with protocols""")
E('appA_numerics.tex', r"""replaced the
registered collocation scheme, which is ill-posed for this equation; the
degree-six variant re-develops that ill-posedness. This deviation is
recorded in the note.""", r"""replaced the
pre-registered collocation scheme, which is ill-posed for this equation; the
degree-six variant shows the same ill-posedness. This deviation from the
protocol is recorded in the note.""")
E('appA_numerics.tex', r"""\path{results/a6_curvature_splitting*}. The first runs of stages B, C, E, G and H
were stopped by script defects and repaired; stage F's first run was
stopped by the ill-posedness of its frozen collocation scheme, and in
stage D it was the separate diagnostic script that failed, not the flow.
All failed logs and sources are retained and no physical quantity changed
under repair. All six reports are
non-canonical, one loop and leading logarithm where they run, with one
Yukawa family in D, E and F, and with the bidoublet sector frozen at its
tree form, apart from its wavefunction factor, in F alone.""", r"""\path{results/a6_curvature_splitting*}. The calculations are one loop and
leading logarithm where they run, with one Yukawa family in D, E and F, and
with the bidoublet sector frozen at its tree form, apart from its
wavefunction factor, in F.""")
E('appA_numerics.tex', r"""\path{ADDENDUM_2026-09-23b_D5.md}. The panel and referee reports are in
the note's \path{working/} directory, and every script named below lies
under it, with its printed output beside it as \path{*_output.txt}.
These are panel calculations with an adversarial referee who re-derived
each load-bearing number with independent code; there was no frozen
protocol. Section~\ref{sec:lock}:""", r"""\path{ADDENDUM_2026-09-23b_D5.md}. Every script named below lies in the
note's \path{working/} directory, with its printed output beside it as
\path{*_output.txt}. Each load-bearing number was re-derived with
independent code; these checks were not pre-registered.
Section~\ref{sec:lock}:""")
E('appA_numerics.tex', r"""The orchestrator's independent spot
check \path{orch_lock_check.py}, re-run for this revision with output""", r"""An independent spot
check, \path{orch_lock_check.py}, with output""")
E('appA_numerics.tex', r"""theorem; literature items read at abstract level are marked in the
stage reports.""", r"""theorem; some literature items behind the candidate principles were read
only at abstract level, as the stage reports mark.""")
E('appA_numerics.tex', r"""The frozen protocol, with its results appended below its marker, is
\path{RESULTS_2026-09-23_two_region_boundary.md}. The protocol was frozen
with sha256 \texttt{cf95e1b1ea80\dots38e49aea2} (in full in that file)
before any computation and was unchanged when the results were
appended. Three agents built independent engines. The first uses an""", r"""Protocol \path{RESULTS_2026-09-23_two_region_boundary.md}, frozen before
any computation; the results are appended to it. Three independent engines
were built. The first uses an""")
E('appA_numerics.tex', r"""\path{results/two_region_report_galerkin.md}, is a draft whose sections
3.3--7 were not finished. The third""", r"""\path{results/two_region_report_galerkin.md}, is incomplete. The third""")
E('appA_numerics.tex', r"""The valid run of the generic-outside check is""", r"""The generic-outside check is""")
E('appA_numerics.tex', r"""for the aligned line in two trials. Run1 of
that check failed because the bag routine needs an invertible \(P\), and
run2 mis-conjugated its aligned candidate; both are kept. Smooth-step""", r"""for the aligned line in two trials. Smooth-step""")
E('appA_numerics.tex', r"""the line-based engines are exact. The Galerkin agent's printed cone
minimisation for \(P_a\) at \(t=1\) omitted the global phase of \(X\);
with the phase included, spread wins at every \(t\), and the decision is
unaffected. The workflow's referee agent and the agents' final return
step were lost to an account usage cut-off, and the orchestrator carried
out the referee step from the reports and logs already on disk.""", r"""the line-based engines are exact. The Galerkin engine's printed cone
minimisation for \(P_a\) at \(t=1\) omitted the global phase of \(X\);
with the phase included, spread wins at every \(t\), and the outcome is
unaffected. The protocol's separate final review was not completed; the
review was made from the engines' reports and logs.""")
E('appA_numerics.tex', r"""Job~2 of the protocol of A.15 of~\cite{FiniteGeometry}. Script
\path{scripts/lsa_job2_lorentzian_lock.py}. Runs~1 (a division at \(t=0\))
and~2 (a stalled nested quadrature) are kept as
\path{results/lsa_job2_run1_output.txt} and
\path{results/lsa_job2_run2_output.txt}; run~3,
\path{results/lsa_job2_run3_output.txt}, is the result, with record
\path{results/lsa_job2.json}.""", r"""The second part of the protocol of A.15 of~\cite{FiniteGeometry}. Script
\path{scripts/lsa_job2_lorentzian_lock.py}, output
\path{results/lsa_job2_run3_output.txt}, record
\path{results/lsa_job2.json}.""")
E('appA_numerics.tex', r"""\item The frozen finite-difference sub-check of \(F''=f\) (\(10^{-6}\)) reaches
only \(1.1\times10^{-4}\), so the formal label of this protocol is
\emph{inconclusive}. The recorded diagnostic""", r"""\item The frozen finite-difference sub-check of \(F''=f\) (tolerance
\(10^{-6}\)) reaches only \(1.1\times10^{-4}\), so this protocol is
inconclusive as frozen. The diagnostic""")
E('appA_numerics.tex', r"""The rerun (2026-09-26) is the frozen protocol
\path{RESULTS_2026-09-26_lorentzian_lock_rerun.md}, scripts
\path{scripts/llr_rerun.py} and \path{scripts/llr_common.py}, log
\path{results/llr_rerun_run1_output.txt}, record
\path{results/llr_rerun.json}. Its label is LOCK HOLDS.
\begin{itemize}
\item Its controls reproduce Job~2's recorded numbers bit for bit.""", r"""A second protocol, \path{RESULTS_2026-09-26_lorentzian_lock_rerun.md},
frozen before its computation (scripts \path{scripts/llr_rerun.py} and
\path{scripts/llr_common.py}, log \path{results/llr_rerun_run1_output.txt},
record \path{results/llr_rerun.json}), repeats the scan.
\begin{itemize}
\item Its controls reproduce the first protocol's recorded numbers bit for bit.""")
E('appA_numerics.tex', r"""\item Every verdict-bearing sample comes from a fresh seed:""",
  r"""\item Every sample that decides the outcome comes from a fresh seed:""")
E('appA_numerics.tex', r"""Frozen protocol \path{RESULTS_2026-09-27_physical_hierarchy_hessian.md};
scripts \path{scripts/phh_run.py} and \path{scripts/phh_common.py}. Run~1
(\path{results/phh_run_run1_output.txt}) stopped the conditional Newton
solve at an iteration cap; run~2 (\path{results/phh_run_run2_output.txt},
record \path{results/phh_run.json}), with a trust-region step, is the
result. Derivatives are exact,""", r"""Protocol \path{RESULTS_2026-09-27_physical_hierarchy_hessian.md}, frozen
before the computation; scripts \path{scripts/phh_run.py} and
\path{scripts/phh_common.py}, with a trust-region Newton step; output
\path{results/phh_run_run2_output.txt}, record \path{results/phh_run.json}.
Derivatives are exact,""")


# ---------------------------------------------------------------- referee fixes (working/REFEREE_lock_2026-10-22.txt)
# M3: Prop 3.3 holds below the cutoff, for positive cutoffs (as RS Prop 7.2).
E('sec3b_correlated.tex', r"""\begin{proposition}[The exact homogeneous action has no nonzero stationary point]""",
  r"""\begin{proposition}[The exact homogeneous action has no nonzero stationary point below the cutoff]""")
E('sec3b_correlated.tex', r"""non-increasing along every ray \(D_F\mapsto tD_F\), and strictly
decreasing whenever \(D_F\ne0\) and \(f>0\) near zero.""", r"""non-increasing along every ray \(D_F\mapsto tD_F\), and strictly
decreasing while some nonzero eigenvalue of \(t^2D_F^2/\Lambda^2\) lies below
the upper end of the support of \(f\).""")
E('sec3b_correlated.tex', r"""The consequence is negative in both directions. No cutoff function""",
  r"""The consequence is negative in both directions. No positive cutoff function""")
# S6 and S7.
E('sec3b_correlated.tex', r"""eighty-field target used later in the independent EFT. Its beta""",
  r"""eighty-field target of the independently chosen effective theory of
\cite[Sec.~\ref{RC-sec:dynamics}]{DynamicsRecord}. Its beta""")
E('sec3b_correlated.tex', r"""\subsection{Quantum diagnostics on the corrected space}""",
  r"""\subsection{Quantum diagnostics on the fluctuation image}""")
# S6: dangling references left by the split.
E('vacuum.tex', r"""In the independent ambient-field treatment, the universal mass term
\(-\mu^2\Tr\Phi^2\) of the spectral action does not""", r"""On the linear field, the eighty independent coordinates of the bidoublet and
of \(H\) \cite[Sec.~\ref{RC-sec:spectral}]{DynamicsRecord}, with \(\Phi\) the
finite Dirac operator they define, the universal mass term
\(-\mu^2\Tr\Phi^2\) of the spectral action does not""")
E('vacuum.tex', r"""These ambient vacuum choices are not all coordinates of the precise""",
  r"""These choices on the linear field are not all coordinates of the precise""")
E('vacuum.tex', r"""which is the premise of the charged-graviton obstruction. The two""",
  r"""which is the premise of the charged-graviton obstruction
\cite[Sec.~\ref{FG-sec:reading}]{FiniteGeometry}. The two""")
E('vacuum.tex', r"""if the companion
paper's rank-one activation hypothesis is required to be technically""", r"""if the rank-one
activation hypothesis of \cite{Finite} is required to be technically""")
E('vacuum.tex', r"""identified reading that Section~\ref{FG-sec:reading} of~\cite{FiniteGeometry} excludes.""",
  r"""identified reading (in which Pati--Salam acts on the metric's own fibre) that
Section~\ref{FG-sec:reading} of~\cite{FiniteGeometry} excludes.""")
# M2: Delta and Sigma defined at first use.
E('vacuum.tex', r"""with a nonnegative Hessian in the
\(\Delta\) directions. That computation""", r"""with a nonnegative Hessian in the
\(\Delta\) directions, those of the precursor \(X\). That computation""")
E('vacuum.tex', r"""the full Hessian there has one tachyonic direction, along \(\Sigma\). At""",
  r"""the full Hessian there has one tachyonic direction, along the field
\(\Sigma\) of \cite{CCvS2013} that separates the lepton from the quark Dirac
masses. At""")
# S12: stability statements are statements about the truncation.
E('vacuum.tex', r"""along the path displayed in that
proof. Only a hard constraint removes the tachyons.""", r"""along the path displayed in that
proof, within the truncation. Only a hard constraint removes the tachyons.""")
E('vacuum.tex', r"""The Standard-Model vacuum is therefore a saddle of the spectral
potential, and Assumption""", r"""The Standard-Model vacuum is therefore a saddle of the truncated
potential, the setting of the claim in \cite{CCvS2013}, and Assumption""")
# S5: the record's q.
E('vacuum.tex', r"""it is why the positive coefficient of
\(q\) in Proposition~\ref{RC-prop:spectral-saddle} of~\cite{DynamicsRecord} favours eight equal
singular values;""", r"""it is why the single-trace quartic
\(\tr[(HH^\dagger)^2]\) of the strict spectral potential, with its positive
coefficient, favours eight equal singular values
\cite[Prop.~\ref{RC-prop:spectral-saddle}]{DynamicsRecord};""")
# S1: the form-factor reading needs admissible cutoffs.
E('vacuum.tex', r"""The question is whether a cutoff that changes
sign could keep""", r"""The question is whether an admissible cutoff that
changes sign could keep""")
E('vacuum.tex', r"""Theorem~\ref{thm:lock} replaces the convexity hypothesis of""",
  r"""For admissible cutoffs, Theorem~\ref{thm:lock} replaces the convexity hypothesis of""")
E('vacuum.tex', r"""trace functionals of this class, a spectral preference""",
  r"""trace functionals with admissible cutoffs, a spectral preference""")
# M5: 34 of the 40 random cutoffs change sign.
E('vacuum.tex', r"""An independent spot check found sixteen of forty
random sign-changing cutoffs preferring rank one against some cone
spread, all sixteen with \(\pi_f<0\) on \((0,4M]\), and no
counterexample.""", r"""An independent spot check at \(M=0.3\) found sixteen of
forty random cutoffs (thirty-four of them sign-changing) preferring rank
one against some cone spread, all sixteen sign-changing and with
\(\pi_f<0\) on \((0,4M]\), and no counterexample.""")
E('appA_numerics.tex', r"""finds sixteen of forty random sign-changing cutoffs preferring rank one
against some cone spread at \(M=0.3\), all sixteen with \(\pi_f<0\) on
\((0,4M]\), and no counterexample.""", r"""finds sixteen of forty random cutoffs (thirty-four of them sign-changing)
preferring rank one against some cone spread at \(M=0.3\), all sixteen
sign-changing and with \(\pi_f<0\) on \((0,4M]\), and no counterexample.""")
# S2: Remark 4.4's cutoff class and the theorem's hypothesis.
E('vacuum.tex', r"""with \(\varphi\) smooth and exponentially decaying. For real finite""",
  r"""with \(\varphi\) smooth, exponentially decaying and vanishing to second order
at \(t=0\), so that the real cutoffs \(g_\theta\) below satisfy the hypothesis
of Theorem~\ref{thm:lock}. For real finite""")
E('vacuum.tex', r"""Lorentzian gauge form factor at Euclidean momenta as \(i\pi_f\). For""",
  r"""Lorentzian gauge form factor at Euclidean momenta as \(i\pi_f\) (the
proper-time argument for \(e^{-\tau u}\), now with imaginary \(\tau\)). For""")
# S11: standard references.
E('vacuum.tex', r"""is Schur-convex (Karamata's inequality).""",
  r"""is Schur-convex (Karamata's inequality, \cite{MarshallOlkin}).""")
E('vacuum.tex', r"""Abel transform \(R(u)""", r"""Abel transform \cite{Gorenflo} \(R(u)""")
E('vacuum.tex', r"""the coefficient \(a_4\) is a single trace over spin times""",
  r"""the coefficient \(a_4\) \cite{Vassilevich} is a single trace over spin times""")
E('vacuum.tex', r"""\(\tfrac1{12}\tr(E\Omega^2)\), every other""",
  r"""\(\tfrac1{12}\tr(E\Omega^2)\) \cite{Vassilevich}, every other""")
E('vacuum.tex', r"""With a chiral-bag boundary condition
compatible with \(J\),""", r"""With a chiral-bag boundary condition
\cite{ChiralBag} compatible with \(J\),""")


# ---------------------------------------------------------------- 30 October 2026: spectral-action audit
# Corrections of notes/spectral_action_audit_2026-10-30/NOTE.md sec. 4 (findings F-2, L-2, U1-f of its sec. 3).
# F-2: the masses are in the units of the trace kinetic term K; the spectral kinetic term is 2 c4 K.
E('sec3b_correlated.tex', r"""An overall positive spectral prefactor can be restored;
the displayed normalization fixes the mass conventions below.""", r"""An overall positive spectral prefactor can be restored;
the displayed normalization fixes the mass conventions below. The spectral
action's own scalar kinetic term is \(2c_4\mathcal K\), so a physical mass
squared is a displayed value divided by \(2c_4\), the same factor in every
scalar sector; vector masses built from the same metric scale by \(2c_4\)
instead, and fermion masses not at all.""")
E('sec3b_correlated.tex', r"""\(145/(64\pi)\) in these units.""", r"""\(145/(64\pi)\) in these units. The scalar and vector masses here are in the
units of \(\mathcal K\) and the fermion masses are physical; with the spectral
kinetic term the three contributions are \(209/4\), \(4\cdot99\) and \(-2\), and the
tachyonic sum is \(145/4\). Only the sign enters below.""")
E('appA_numerics.tex', r"""saddle has masses squared \((-7/2)""", r"""saddle has masses squared, in the units of \(\mathcal K\)
(Section~\ref{sec:correlated-action}), \((-7/2)""")
E('appA_numerics.tex', r"""\(209+99-2=306\).""", r"""\(209+99-2=306\), with scalars and vectors in the units of \(\mathcal K\)
and fermions physical.""")
E('appA_numerics.tex', r"""Values are at \(c_2=2\), \(c_4=1\).""",
  r"""Values are at \(c_2=2\), \(c_4=1\); masses squared are in the units of \(\mathcal K\).""")
# The referee's R5: the proposition's K-unit spectrum is not "canonically normalized".
E('sec3b_correlated.tex', r"""canonically normalized scalar mass-squared spectrum is""",
  r"""scalar mass-squared spectrum, in the units of \(\mathcal K\), is""")
E('vacuum.tex', r"""have mass squared \(-2c_2+4c_4\bigl(m(e_R)^2+m(u_R)^2\bigr)\). It is""",
  r"""have mass squared \(-2c_2+4c_4\bigl(m(e_R)^2+m(u_R)^2\bigr)\) in the units of
\(\mathcal K\) (Section~\ref{sec:correlated-action}); a physical mass squared is
this value divided by \(2c_4\). It is""")
# L-2: Theorem lock is a statement with the bidoublet off.
E('vacuum.tex', r"""The setting is that of the derivation: flat Euclidean space, constant
finite fields, a single Dirac-type sector""", r"""The setting is that of the derivation: flat Euclidean space, constant
finite fields with the bidoublet off (\(\phi=0\)), a single Dirac-type sector""")
# U1-f: Li's coefficients renamed, so that c_2 is only the spectral a_2 coefficient (as in the restatement).
E('vacuum.tex', r"""\(-c_1\Tr D_F^4+c_2(\Tr D_F^2)^2\) with \(c_2>c_1>0\).""",
  r"""\(-\ell_1\Tr D_F^4+\ell_2(\Tr D_F^2)^2\) with \(\ell_2>\ell_1>0\).""")
E('vacuum.tex', r"""But it predicts nothing, since \(c_2\) absorbs""",
  r"""But it predicts nothing, since \(\ell_2\) absorbs""")
E('vacuum.tex', r"""Standard-Model one for every \(c_2>c_1>0\) \cite[Sec.~3.4]{ExchangeCheck}.""",
  r"""Standard-Model one for every \(\ell_2>\ell_1>0\) \cite[Sec.~3.4]{ExchangeCheck}.""")


# ---------------------------------------------------------------- bibliography: (insert after key, bibitem)
BIB = [
    ('Karimi', r'\bibitem{ExchangeCheck} L.~McCurrach, the su(16) exchange on the whole Weyl density: a tree-level '
               r'check of the two signs, research notes, 21 October 2026.'),
    # As in the restatement's submission draft (22 October).
    ('CC2007', r'\bibitem{MarshallOlkin} A.~W.~Marshall, I.~Olkin, B.~C.~Arnold, \emph{Inequalities: theory of '
               r'majorization and its applications}, 2nd ed., Springer, 2011.'),
    ('MarshallOlkin', r'\bibitem{Gorenflo} R.~Gorenflo, S.~Vessella, \emph{Abel integral equations: analysis and '
                      r'applications}, Lecture Notes in Mathematics 1461, Springer, 1991.'),
    ('Gorenflo', r'\bibitem{BV} A.~O.~Barvinsky, G.~A.~Vilkovisky, \emph{Covariant perturbation theory (II). Second '
                 r'order in the curvature. General algorithms}, Nucl.\ Phys.\ B 333 (1990) 471.'),
    ('BV', r'\bibitem{PeskinSchroeder} M.~E.~Peskin, D.~V.~Schroeder, \emph{An introduction to quantum field theory}, '
           r'Addison-Wesley, 1995.'),
    # Verified 22 Oct (tools/lock_bibitems_2.txt, 3 of 3). ChiralBag is cited for the boundary condition itself
    # (strong ellipticity, so the heat-trace expansion holds), not for general boundary coefficients.
    ('CC2007', r'\bibitem{CC1997} A.~H.~Chamseddine, A.~Connes, \emph{The spectral action principle}, Commun.\ Math.\ '
               r'Phys.\ 186 (1997) 731, \href{https://arxiv.org/abs/hep-th/9606001}{arXiv:hep-th/9606001}.'),
    ('PeskinSchroeder', r"\bibitem{Vassilevich} D.~V.~Vassilevich, \emph{Heat kernel expansion: user's manual}, "
                        r'Phys.\ Rep.\ 388 (2003) 279, \href{https://arxiv.org/abs/hep-th/0306138}{arXiv:hep-th/0306138}.'),
    ('Vassilevich', r'\bibitem{ChiralBag} C.~G.~Beneventano, P.~B.~Gilkey, K.~Kirsten, E.~M.~Santangelo, \emph{Strong '
                    r'ellipticity and spectral properties of chiral bag boundary conditions}, J.\ Phys.\ A 36 (2003) '
                    r'11533, \href{https://arxiv.org/abs/hep-th/0306156}{arXiv:hep-th/0306156}.'),
    # Verified 22 Oct (tools/lock_bibitems.txt): Michel 1980 is the general statement, Michel-Radicati 1971 the origin.
    ('Li1974', r'\bibitem{MichelRadicati} L.~Michel, L.~A.~Radicati, \emph{Properties of the breaking of hadronic '
               r'internal symmetry}, Ann.\ Phys.\ (N.Y.) 66 (1971) 758.'),
    ('MichelRadicati', r'\bibitem{Michel1980} L.~Michel, \emph{Symmetry defects and broken symmetry. Configurations '
                       r'Hidden symmetry}, Rev.\ Mod.\ Phys.\ 52 (1980) 617.'),
]
