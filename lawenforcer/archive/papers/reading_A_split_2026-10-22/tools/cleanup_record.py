"""Cleanup pass for the research record, 23 October 2026.

Applied by split.py after the split and after the fg and lock passes (skip with --no-clean). Each edit must match
exactly once. Items: notes/paper_readiness_2026-10-21/working/reading_a_readiness.txt (M3 revision history, labels
and capitalised verdicts, with Sec. 13.4 recast and B.7 deleted; M4 Peccei-Quinn and strong CP; M5 the lock theorem
for admissible cutoffs; M6 the lock's extensions; M10 Gate 538; M11 evidence; S3 the open problems, as pointers in
the scope section; the named results without citations), the companions' cleanup (the names (J+, chi-) and
(J-, gamma_F); the lock's Lorentzian-action sentence) and SPLIT.md section 8 (the record keeps its date, 28
September, and every result, number, limitation and declared deviation).
The restatement numbers used here (Sec. 7.4) are those of its 22 October draft.
"""

PAPER = 'record'
EDITS = []


def E(name, old, new):
    EDITS.append((name, old, new))


# ---------------------------------------------------------------- spectral.tex
# As the lock (referee S10, S11): the Lorentzian action sentence; the names of fg.
E('spectral.tex', r"""\(\Tr f(D^2/\Lambda^2)\) \cite{CC2007}, defined for a Riemannian base.  A
Lorentzian bosonic spectral action is not established \cite{BBB}. In the
repaired Lorentzian composition of Theorem~\ref{FG-thm:repair} of~\cite{FiniteGeometry} the fibre is
finite and enters through the Euclidean masses of \(D_E\), so the only
Lorentzian issue is the base manifold's, the same as in every spectral
model; reading~A's own composition would not qualify
(Theorem~\ref{FG-thm:shells} of~\cite{FiniteGeometry}). We follow the standard""",
  r"""\(\Tr f(D^2/\Lambda^2)\) \cite{CC1997,CC2007}, defined for a Riemannian base.  A
Lorentzian bosonic spectral action is not established in general;
\cite{DangWrochna} define one on Lorentzian scattering spaces. In the
composition \((\Jm,\gF)\) of Theorem~\ref{FG-thm:repair} of~\cite{FiniteGeometry} the fibre is
finite and enters through the Euclidean masses of \(D_E\), so the only
Lorentzian issue is the base manifold's, the same as in every spectral
model; the composition \((\Jp,\chim)\) would not qualify
(Theorem~\ref{FG-thm:shells} of~\cite{FiniteGeometry}). We follow the standard""")
# M3: "historical".
E('spectral.tex', r"""For the historically adopted composite spectrum and canonical kinetic
terms, the one-loop coefficients are""", r"""For the composite spectrum and canonical kinetic
terms used here, the one-loop coefficients are""")
E('spectral.tex', r"""The historical scripts \texttt{potential.py} and \texttt{scan\_x.py}
freeze""", r"""The scripts \texttt{potential.py} and \texttt{scan\_x.py} of A.1
freeze""")
E('spectral.tex', r"""The following historical numbers are exploratory""",
  r"""The following numbers are exploratory""")
E('spectral.tex', r"""the historical prescription gives \(m_t=186\) GeV""",
  r"""this prescription gives \(m_t=186\) GeV""")
E('spectral.tex', r"""Writing \(x=y_\nu^2/y_t^2\), the historical scan uses""",
  r"""Writing \(x=y_\nu^2/y_t^2\), the scan uses""")
E('spectral.tex', r"""The earlier fundamental-\(H\) scenario with""", r"""The fundamental-\(H\) scenario with""")

# Record referee C4: terms a reader of the record cannot resolve.
E('spectral.tex', r"""independent ambient scalar space (bidoublet \(8\) plus \(H\) \(72\), real fields""",
  r"""independent ambient scalar space (the linear field of \cite{SpectralLock}; bidoublet \(8\) plus \(H\) \(72\),
real fields""")
E('spectral.tex', r"""the tree-level ingredient of the canonical remedy; it neither tests its
full RG evolution nor establishes that the remedy is insufficient.""", r"""the tree-level ingredient of the singlet accommodation of \cite{CC2012}; it neither
tests its full RG evolution nor establishes that the accommodation is insufficient.""")
E('spectral.tex', r"""The coupled control reproduces the canonical mass accommodation:""",
  r"""The coupled control reproduces the singlet accommodation of \cite{CC2012}:""")

# ---------------------------------------------------------------- sec7b_quanta.tex
# The names of fg: Reading A's Yukawa block is a block of the menu of (J+, chi-) (fg Prop 4.9(iii)).
E('sec7b_quanta.tex', r"""Euclidean gamma matrices for \(\gamma^\mu\), for the one-family Yukawa block
of reading A, its Majorana line, and a Hermitian Yukawa block of the
Chamseddine--Connes form.""", r"""Euclidean gamma matrices for \(\gamma^\mu\), for a one-family Yukawa block in
the menu of \((\Jp,\chim)\) (Proposition~\ref{FG-prop:wick}(iii) of~\cite{FiniteGeometry}), its
Majorana line, and a Hermitian Yukawa block of the Chamseddine--Connes form.""")
E('sec7b_quanta.tex', r"""order in \([D_F,Z]\) vanishes for the reading-A block, and the Majorana line
drops out entirely.  (iii) The reading-A Yukawa block is a combination of the""",
  r"""order in \([D_F,Z]\) vanishes for the Yukawa block of \((\Jp,\chim)\), and the
Majorana line drops out entirely.  (iii) That Yukawa block is a combination of the""")

# ---------------------------------------------------------------- sec7c_join.tex
# Record referee S3: "everything above" is now fg.
E('sec7c_join.tex', r"""Everything above uses the fibre only
through its tangent Clifford module.""", r"""The finite geometry of \cite{FiniteGeometry} uses the fibre only
through its tangent Clifford module.""")
E('sec7c_join.tex', r"""\(\eta=\chip\) of reading~A's own composition, the form used there by the
Lorentzian Connes--Lott action, it is \(-32\,G(d,d')\). With the fibre
factor \(\eta=1\) of the repaired composition (Theorem~\ref{FG-thm:repair} of~\cite{FiniteGeometry}), it""",
  r"""\(\eta=\chip\) of the composition \((\Jp,\chim)\), the form used there by the
Lorentzian Connes--Lott action, it is \(-32\,G(d,d')\). With the fibre
factor \(\eta=1\) of the composition \((\Jm,\gF)\) (Theorem~\ref{FG-thm:repair} of~\cite{FiniteGeometry}), it""")
E('sec7c_join.tex', r"""kinetic sign on the fibre is the West-coast form \(G\). The matter sign
was the East-coast form \(-G\) in reading~A's own composition; in the
repaired composition it is \(Q_E\).""", r"""kinetic sign on the fibre is the West-coast form \(G\). The matter sign
is the East-coast form \(-G\) in the composition \((\Jp,\chim)\); in the
composition \((\Jm,\gF)\) it is \(Q_E\).""")
E('sec7c_join.tex', r"""In reading A the Higgs is an independent fibre-valued field.""",
  r"""Under the finite-fibre assumption (Assumption~\ref{FG-ass:A} of~\cite{FiniteGeometry})
the Higgs is an independent fibre-valued field.""")
E('sec7c_join.tex', r"""Thus the proposed universal null-energy-condition failure
does not occur.""", r"""Thus the null energy condition does not fail
universally.""")

# ---------------------------------------------------------------- sec9_dynamics.tex
E('sec9_dynamics.tex', r"""The fermionic action is the Grassmann action of the repaired composition
of Section""", r"""The fermionic action is the Grassmann action of the composition \((\Jm,\gF)\)
of Section""")
E('sec9_dynamics.tex', r"""give the unrestricted bilinear of the earlier revisions, which contains
it.""", r"""give the unrestricted Weyl bilinear, which contains
it.""")
# M5: the lock's form-factor reading holds for admissible cutoffs.
E('sec9_dynamics.tex', r"""no spectral action whose gauge form factor stays
positive below about \(2m_R\) supplies it""", r"""no spectral action with an admissible cutoff (a superposition
\(f(u)=\int e^{-\tau u}\,d\nu(\tau)\) of decaying exponentials, the class for which
that theorem identifies its kernel \(\pi_f\) with the gauge form factor) whose gauge
form factor stays positive below about \(2m_R\) supplies it""")
# Record referee S3: "the reconstruction above" is now fg.
E('sec9_dynamics.tex', r"""The reconstruction above fixes representation data""",
  r"""The reconstruction of \cite{FiniteGeometry} fixes representation data""")
# M3: the superseded benchmark.
E('sec9_dynamics.tex', r"""The first numerical benchmark left a charged scalar near \(88.6\) GeV
with an unacceptable top-decay channel. It is superseded by the following
independent mass input.""", r"""Without the mass term below, a numerical benchmark leaves a charged
scalar near \(88.6\) GeV, with an unacceptable top-decay channel
(Appendix~\ref{app:dynamic-evidence}). The following independent mass
input lifts it.""")
E('sec9_dynamics.tex', r"""The original charged-scalar problem is removed at this
benchmark;""", r"""The light charged scalar is removed at this
benchmark;""")

# ---------------------------------------------------------------- sec9b_portal.tex
E('sec9b_portal.tex', r"""The scalar-running omission can now be removed in a specified""",
  r"""The scalar-running omission of Section~\ref{sec:spectral} can be removed in a specified""")
E('sec9b_portal.tex', r"""The first passing point in the frozen
portal scan""", r"""The first passing point in the pre-registered
portal scan""")
E('sec9b_portal.tex', r"""quartic and Yukawa equations are printed in the accompanying record.""",
  r"""quartic and Yukawa equations are printed in the accompanying archive (A.8).""")

# ---------------------------------------------------------------- sec10_flavour.tex
# M3: the superseded rate implementation, stated once as a fact about the screens.
E('sec10_flavour.tex', r"""\section{Parameter construction and corrected flavour tests}""",
  r"""\section{Parameter construction and flavour tests}""")
E('sec10_flavour.tex', r"""The initial large-scale benchmark fails a hierarchy diagnostic:""",
  r"""A large-scale benchmark fails a hierarchy diagnostic:""")
E('sec10_flavour.tex', r"""\subsection{Corrected vector matching and QCD evolution}\label{sec:corrected-matching}

An earlier rate adapter omitted parts of the unequal-mass amplitude and
used an inconsistent neutral-kaon/normalisation convention. Its apparent
meson acceptances are superseded here. Fix""", r"""\subsection{Vector matching and QCD evolution}\label{sec:corrected-matching}

The matching below keeps the whole unequal-mass amplitude and one
neutral-kaon normalisation convention throughout. A rate implementation
that omitted parts of the amplitude and mixed conventions made eleven of
the saved cases appear to pass the meson screens; it is not used. Fix""")
E('sec10_flavour.tex', r"""At \(w=8000\) GeV the corrected matching
implementation has""", r"""At \(w=8000\) GeV the matching
implementation has""")
E('sec10_flavour.tex', r"""The corrected amplitudes were applied to all \(77\) saved cases:""",
  r"""These amplitudes were applied to all \(77\) saved cases:""")
E('sec10_flavour.tex', r"""\emph{None passes all the stated screens.} The eleven former meson
acceptances now exceed the kaon bound by factors""", r"""\emph{None passes all the stated screens.} The eleven cases that the
incomplete implementation passed exceed the kaon bound by factors""")
E('sec10_flavour.tex', r"""chirally enhanced term did not cancel the decay. At identical old inputs,
the corrected identity-rotation adapter is larger by exactly four;
this corrects our implementation, not the source paper.""", r"""chirally enhanced term did not cancel the decay. In the identity-rotation
limit, at identical inputs, the rate is exactly four times that of the
incomplete implementation; the factor corrects that implementation, not
the literature formula it used.""")
E('sec10_flavour.tex', r"""These are fixed-screen rechecks using the saved experimental comparisons,
not a comprehensive 2026 global fit. No new optimisation with the
corrected amplitudes was performed in pass VIII. The earlier joint
search was also incomplete:""", r"""These are fixed-screen checks using the saved experimental comparisons,
not a comprehensive 2026 global fit. No new optimisation with these
amplitudes was performed. The joint
search was also incomplete:""")

# ---------------------------------------------------------------- sec11_quantum.tex
E('sec11_quantum.tex', r"""Those endpoints already fail the corrected flavour screens.""",
  r"""Those endpoints already fail the flavour screens of Section~\ref{sec:flavour}.""")
E('sec11_quantum.tex', r"""sensitivity probe at the old flavour
endpoints""", r"""sensitivity probe at the saved flavour
endpoints""")

# ---------------------------------------------------------------- status.tex
# 8.1: the names of fg, the ultralocal scope (fg M7), and the lock as its referee left it (M3, M5).
E('status.tex', r"""The mathematical core includes the observer Euclideanisation at""",
  r"""The mathematical core, proved in \cite{FiniteGeometry} (the correlated image in
\cite{SpectralLock}), includes the observer's ultralocal Euclideanisation at""")
# Record referee S3: the certificates are fg's, the lock's and A.6.
E('status.tex', r"""The proof of the undensitized fibre
curvature is analytic. These results have exact certificates in addition
to the arguments in the text.""", r"""The proof of the undensitized fibre
curvature (Proposition~\ref{prop:curv}) is analytic. These results have exact
certificates, in App.~A of \cite{FiniteGeometry} and of \cite{SpectralLock} and in
A.6, in addition to their proofs.""")
E('status.tex', r"""image, the corrected
Grassmann fermionic action, and the Lorentzian mass-shell criterion with
the repaired composition it selects""", r"""image, the
Grassmann fermionic action, and the Lorentzian mass-shell criterion with
the composition \((\Jm,\gF)\) it selects""")
E('status.tex', r"""For the newly chosen EFT,""", r"""For the independently chosen EFT,""")
# Record referee C4: the singlet accommodation of Chamseddine and Connes; the observer's majorant.
E('status.tex', r"""reproduces the canonical mass accommodation. Its Majorana-coupled""",
  r"""reproduces the singlet accommodation of \cite{CC2012}. Its Majorana-coupled""")
E('status.tex', r"""whose unit section fixed by the observer's
majorant has isometry group""", r"""whose unit section fixed by the observer's
majorant (the positive form \(Q_E\) of Proposition~\ref{prop:signs};
Section~\ref{FG-sec:reading} of~\cite{FiniteGeometry}) has isometry group""")
E('status.tex', r"""For the original quaternionic/Segre seed,""", r"""For the precise quaternionic/Segre seed,""")
E('status.tex', r"""the exact flat homogeneous action is monotone in \(D_F\), so no cutoff
function supports a finite tree vacuum.""", r"""for a positive cutoff the exact flat homogeneous action is non-increasing
along every ray in \(D_F\), so no positive cutoff function supports a
finite tree vacuum.""")
E('status.tex', r"""the later eighty-field
beta functions do not apply to this curved image.""", r"""the eighty-field
beta functions of Section~\ref{sec:ps-portal} do not apply to this curved image.""")
E('status.tex', r"""Schur-convex in the finite spectrum, so the rank-one condensate is its
fixed-norm maximum (Proposition~\ref{LK-prop:schur} of~\cite{SpectralLock}). For any cutoff, in
flat space with constant fields and one Dirac-type sector, a preference
for that condensate at the Majorana scale""", r"""Schur-convex in the finite spectrum, so a rank-one spectrum is its
fixed-norm maximum (Proposition~\ref{LK-prop:schur} of~\cite{SpectralLock}). For an admissible
cutoff of either sign, in flat space with constant fields and one Dirac-type
sector, a preference for the rank-one condensate at the Majorana scale""")
E('status.tex', r"""positive-quartic diagnostic at the joint fit. This supersedes the claim
that the historical \(171\) GeV estimate had already tested the full
canonical remedy. It does not supply a vacuum for the strict
spectral branch, whose negative result now sits in
Section~\ref{LK-sec:rg} of~\cite{SpectralLock}. The later Section~\ref{sec:ps-portal} proves""",
  r"""positive-quartic diagnostic at the joint fit. The \(171\) GeV estimate of
Section~\ref{sec:spectral} did not test that accommodation in full; this control does.
The control does not supply a vacuum for the strict
spectral branch, whose negative result is in
Section~\ref{LK-sec:rg} of~\cite{SpectralLock}. Section~\ref{sec:ps-portal} proves""")
# 8.2: Reading A's inventory macros written out, with the names of fg and the one-family scope of
# Peccei-Quinn (M4); the record's main.tex then needs no macros (split.py).
E('status.tex', r"""\InputInventory\space
\InputConventions\space""", r"""The geometric inputs are the almost-commutative framework (direct-sum
algebra, fluctuations and unimodularity), the framed observer with
helicity and orientation conventions, and the Chamseddine--Connes form of
\(D_F\). The spectral branch additionally inputs families, Yukawa values,
cutoff moments, a Euclidean spacetime spectral action, and a vacuum
prescription: the Majorana vacuum as a one-bit hard constraint (one
superheavy right-handed state per family, technically natural), the
doublet splitting and, for one family, an explicit Peccei--Quinn breaking.
The effective-action branch instead chooses Einstein and gauge dynamics,
positive scalar kinetic terms, the new potential and its scales, three
families, Yukawa and dimension-six coefficients, and the stated
renormalisation boundaries. The fermionic prescription is the Grassmann
action on the Majorana--Weyl field of the composition \((\Jm,\gF)\); the
unrestricted Weyl Grassmann bilinear contains it. For the precise
quaternionic/Segre seed the correlated fluctuation map derives twenty
scalar coordinates and composite relations. Enlarging them to eighty
independent EFT coordinates is a new input. The shear-map identification
and its frame prescription remain separate hypotheses.""")
E('status.tex', r"""data does not select it, and by Theorem~\ref{LK-thm:lock} of~\cite{SpectralLock} no spectral
action whose gauge form factor stays positive below about \(2m_R\)
prefers it""", r"""data does not select it, and by Theorem~\ref{LK-thm:lock} of~\cite{SpectralLock} no spectral
action with an admissible cutoff whose gauge form factor stays positive
below about \(2m_R\) prefers it""")
E('status.tex', r"""physical choices. The earlier high-scale running and Higgs
accommodations belong to the specified spectral ansatz""", r"""physical choices. The high-scale running and Higgs
accommodations of Section~\ref{sec:spectral} belong to the specified spectral ansatz""")
# Record referee S5 (readiness M13): the "progress" sentence.
E('status.tex', r"""In the effective-action
branch, a new potential selects it dynamically at tree level. This is
progress from representations to an explicit model, with additional
physical choices.""", r"""In the effective-action
branch, a new potential selects it dynamically at tree level, at the price of
further physical choices; that branch takes from the fibre only what every
left--right-symmetric Pati--Salam model has (Section~\ref{sec:record-intro}).""")
E('status.tex', r"""the spectral branch now rests on the""", r"""the spectral branch rests on the""")
# M4: Peccei-Quinn is a one-family statement; strong CP.
E('status.tex', r"""\item an explicit Peccei--Quinn breaking, or another source of \(m_b\);""",
  r"""\item for one family, an explicit Peccei--Quinn breaking, or another
source of \(m_b\); with three generic families the Yukawa matrices break
the Peccei--Quinn phase explicitly \cite[Sec.~7.4]{Restatement};""")
E('status.tex', r"""No input was eliminated by a dynamical mechanism. The finite Krein form,
listed as a second reading decision in the revision of 23 September, is
now fixed by a consistency requirement, real Lorentzian mass shells""",
  r"""Strong CP is not solved: the parity-allowed complex mixing of the
bidoublet with the \((\mathbf{15},\mathbf2,\mathbf2)\), induced by the
Majorana vacuum, gives \(\bar\theta=O(1)\) with or without the
Peccei--Quinn phase, so \(\bar\theta\) is a further declared input
\cite{Restatement}. No input was eliminated by a dynamical mechanism. The
finite Krein form is not a further input: it is fixed by a consistency
requirement, real Lorentzian mass shells""")
# Named results: citations (tools/record_bibitems.txt).
E('status.tex', r"""the Connes--Lott--Elsner action under both Krein conventions;
grand-symmetry and twisted variants;""", r"""the Connes--Lott--Elsner action \cite{Elsner} under both Krein conventions;
grand-symmetry \cite{GrandSymmetry} and twisted \cite{TwistSurvey} variants;""")
E('status.tex', r"""a hard cutoff; the most-attractive channel and thermal history, where
post-inflation breaking overcloses with monopoles; asymptotic safety; the
entropy cutoff, whose""", r"""a hard cutoff; the most-attractive channel \cite{Tumbling} and thermal
history, where post-inflation breaking overcloses with monopoles
\cite{Preskill}; asymptotic safety \cite{HeldKwapiszSartore}; the entropy cutoff \cite[Sec.~4]{EntropySA}, whose""")
E('status.tex', r"""\(K(E_{10})\), which replaces the""", r"""\(K(E_{10})\) \cite{DKN}, which replaces the""")
# Record referee S7: where the numbers of the list come from.
E('status.tex', r"""observers. Every survivor is a declared effective term.""",
  r"""observers. Every survivor is a declared effective term. The computations behind
this list, with their scripts, are summarised in
\path{notes/missing_ingredients_2026-09-22/SYNTHESIS.md} of the accompanying
archive.""")
# M3: capitalised verdicts and labels.
E('status.tex', r"""were closed by frozen
protocols on 27--28 September""", r"""were closed by pre-registered
protocols on 27--28 September""")
E('status.tex', r"""\cite{WittenKK} (A.12, NO CHIRAL MATTER).""", r"""\cite{WittenKK} (A.12).""")
E('status.tex', r"""three-form (A.13, GEOMETRIC
HIGGS OBSTRUCTED). The finite spectral Higgs""", r"""three-form (A.13). The finite spectral Higgs""")
E('status.tex', r"""\(M_t=186.2\) GeV (A.15, DEAD).""", r"""\(M_t=186.2\) GeV (A.15).""")
E('status.tex', r"""data (FAIL), the Einstein product gives \(3/4\) against \(0.86\)
(INCONCLUSIVE), and the data need the free ratio \(a/b=1.327\) (A.11,
WEAKENED; A.14).""", r"""data, the Einstein product gives \(3/4\) against \(0.86\), a deviation
that the pre-registered criterion leaves undecided, and the data need the
free ratio \(a/b=1.327\) (A.11, A.14).""")
E('status.tex', r"""\(10\%\) (A.14, CONTROL SUB-PLANCKIAN). The doublet--triplet ordering of
(ii) is therefore OUTSIDE CONTROL.""", r"""\(10\%\) (A.14). The doublet--triplet ordering of
(ii) is therefore outside the reduction's control.""")
E('status.tex', r"""(A.16, UNSTABLE on all three
spaces).""", r"""(A.16).""")
E('status.tex', r"""pairs (A.18, DEAD).""", r"""pairs (A.18).""")
# M10: Gate 538; the charged-graviton obstruction cited (as the lock, referee S6).
E('status.tex', r"""charged-graviton obstruction remains. The general naturality bound of
Gate~538 is not relied on here: reliance on it was suspended by an
audit of 9 September 2026.""", r"""charged-graviton obstruction remains (Section~\ref{FG-sec:reading} of~\cite{FiniteGeometry}).""")
# 8.3, M3: recast as negative results and limits, without the revision history.
E('status.tex', r"""\subsection{Failures and superseded conclusions}

The revisions of 17--23 September composed reading~A with Lorentzian
spacetime as \(J=J_M\otimes\Jp\gF\), \(\beta=\beta_M\otimes\chip\) and
\(D=D_M\otimes1+\chi_M\otimes D_L\). That composition was accepted on the
strength of its definite particle kinetic metric, and its mass shells were
not computed. They are tachyonic""", r"""\subsection{Negative results and limits}

Composing \((\Jp,\chim)\) with Lorentzian spacetime as
\(J=J_M\otimes\Jp\gF\), \(\beta=\beta_M\otimes\chip\) and
\(D=D_M\otimes1+\chi_M\otimes D_L\) gives a definite particle kinetic
metric, but the mass shells are tachyonic""")
E('status.tex', r"""(Theorem~\ref{FG-thm:shells}(iii) of~\cite{FiniteGeometry}). The composition is superseded by that of
Theorem~\ref{FG-thm:repair} of~\cite{FiniteGeometry}. The Euclidean results are unaffected.""",
  r"""(Theorem~\ref{FG-thm:shells}(iii) of~\cite{FiniteGeometry}). The composition of
Theorem~\ref{FG-thm:repair} of~\cite{FiniteGeometry} is used instead. The Euclidean results are unaffected.""")
E('status.tex', r"""The previous implication that nonlinear composite fields required an
extra imposed restriction is superseded for this precise seed. The
linear-span dimensions remain valid; they were not a physical field count.
The separate enlarged EFT is retained with that distinction explicit.""",
  r"""For the precise quaternionic/Segre seed, nonlinear composite fields need
no extra imposed restriction: the correlated fluctuation map derives them
(Proposition~\ref{LK-prop:correlated-image} of~\cite{SpectralLock}). The
linear-span dimensions are not a physical field count, and the enlarged
EFT of Section~\ref{sec:dynamics} keeps that distinction explicit.""")
E('status.tex', r"""candidate, which sits at the cutoff; read as a vacuum verdict this was an
overstatement, and the surviving content is the shape preference. The
same correction applies to the earlier composite verdicts: the strict
potential was said to select the wrong vacuum, and it selects none. The
negative result that replaces them is quantitative and sits in
Section~\ref{LK-sec:rg} of~\cite{SpectralLock}.""", r"""candidate, which sits at the cutoff; this is not a statement about a
vacuum, and what it shows is the shape preference. Likewise, on the
composite cone the strict potential does not select the wrong vacuum: it
selects none. The quantitative negative result is in
Section~\ref{LK-sec:rg} of~\cite{SpectralLock}.""")
E('status.tex', r"""scalar spectrum still tracks fermion masses and remains a negative
result for that action.""", r"""scalar spectrum tracks fermion masses, a negative
result for that action.""")
E('status.tex', r"""The earlier reading
of the twisted extension as kinetically unhealthy is narrowed to the
Hermitian slice of one admissible action, and the leading-logarithm
inference that the Standard-Model-preserving direction wins below the
cutoff is withdrawn, superseded by the coupled and
renormalisation-group-improved flows.""", r"""The twisted
extension is kinetically unhealthy only on the Hermitian slice of one
candidate bosonic action. A leading-logarithm estimate suggests that the
Standard-Model-preserving direction wins below the cutoff; the coupled
and renormalisation-group-improved flows do not bear this out.""")
E('status.tex', r"""The earlier statement that the order-one condition by itself fixes the
\(\nu_R\) direction, so that this choice is not an input, is corrected in
Section~\ref{LK-sec:vacuum} of~\cite{SpectralLock}: order one alone admits""",
  r"""The order-one condition does not by itself fix the \(\nu_R\) direction
(Section~\ref{LK-sec:vacuum} of~\cite{SpectralLock}): order one alone admits""")
E('status.tex', r"""the choice is a declared input. The earlier
pointer to a multi-trace functional as the missing ingredient is
replaced by the precise requirement, a negative purity-type single-trace
coefficient held up by a dominant double trace; a double trace alone
leaves the shape coefficient unchanged.""", r"""the choice is a declared input. Nor is a
multi-trace functional by itself the missing ingredient: a double trace
alone leaves the shape coefficient unchanged, and what is needed is a
negative purity-type single-trace coefficient held up by a dominant
double trace.""")
E('status.tex', r"""The original light charged scalar is removed by the positive decoupling
deformation, but the high-scale hierarchy failure remains. The
low-scale neutrino texture evades the old proportional-Dirac high-scale
bound, while failing the declared heavy-neutrino hierarchy diagnostic
and lacking the proposed exact full-model family protection. All
\(77\) saved flavour candidates fail the corrected screens; the eleven
earlier apparent meson acceptances are withdrawn.""", r"""The positive decoupling deformation lifts the light charged scalar, but
the high-scale hierarchy failure remains. The low-scale neutrino texture
evades the high-scale bound of a proportional Dirac matrix, while failing
the declared heavy-neutrino hierarchy diagnostic and lacking an exact
full-model family protection (Proposition~\ref{prop:family-obstruction}).
All \(77\) saved flavour candidates fail the screens of
Section~\ref{sec:flavour}, including the eleven that pass the meson screens
only when parts of the unequal-mass amplitude are omitted.""")
E('status.tex', r"""of \(0.96\) GeV inside its bound of \(1.30\) GeV (label PASS-SHARP, A.17),""",
  r"""of \(0.96\) GeV inside its bound of \(1.30\) GeV (A.17),""")
E('status.tex', r"""\(1.67\) GeV against a bound of \(1.38\) GeV (FAIL). On the fitted curve""",
  r"""\(1.67\) GeV against a bound of \(1.38\) GeV, which fails. On the fitted curve""")
E('status.tex', r"""in \(10^{16.12}\)--\(10^{17.77}\) GeV (label TARGET, edge-limited), which
contain neither Planck value;""", r"""in \(10^{16.12}\)--\(10^{17.77}\) GeV, which
contain neither Planck value;""")
E('status.tex', r"""\(-8\) wherever it solves (label BROKEN, A.17). That verdict rests on
declared numerical deviations: the frozen run of the first protocol
reached BROKEN only through a failed guess path, and that of its
addendum was INCONCLUSIVE through failed landings.""", r"""\(-8\) wherever it solves (A.17). That conclusion rests on
declared numerical deviations: the first protocol's run, as frozen,
reached it only through a failed guess path, and that of its addendum
was inconclusive through failed landings.""")
# 8.4: the corrected matching; the lock's extensions (M6); the truncation (lock referee S12).
E('status.tex', r"""\item A simultaneous flavour construction using the corrected coherent
amplitudes,""", r"""\item A simultaneous flavour construction using the coherent
amplitudes of Section~\ref{sec:corrected-matching},""")
E('status.tex', r"""must use the corrected matching from the outset;""", r"""must use that matching from the outset;""")
E('status.tex', r"""is now made. Theorem~\ref{LK-thm:lock}""", r"""is made. Theorem~\ref{LK-thm:lock}""")
# Record referee S4: the scope that the lock gives the same sentence.
E('status.tex', r"""within fermion-induced
trace functionals, the vacuum must be an input""", r"""within fermion-induced
trace functionals with admissible cutoffs, the vacuum must be an input""")
E('status.tex', r"""the extension of
Theorem~\ref{LK-thm:lock} of~\cite{SpectralLock} to non-constant and curved backgrounds, the one
place in its class where a spectral preference could still arise; the""", r"""the extension of
Theorem~\ref{LK-thm:lock} of~\cite{SpectralLock} to non-flat gauge backgrounds in the broken
directions, beyond quadratic order (for completely monotone cutoffs, Section~\ref{LK-sec:lock}
of~\cite{SpectralLock} records the lock on Riemannian backgrounds, compact or of bounded
geometry, whose gauge field acts trivially on the right-handed slots, and class by class on flat
Pati--Salam backgrounds with a parallel finite Dirac operator; across holonomy classes it can
fail near the cutoff scale, for holonomies that leave no Higgs zero mode); the""")
E('status.tex', r"""constrained vacuum is a saddle of the
spectral potential rather than a local minimum""", r"""constrained vacuum is a saddle of the
truncated spectral potential rather than a local minimum""")
E('status.tex', r"""space with constant fields no cutoff function whose gauge form factor""",
  r"""space with constant fields no admissible cutoff function whose gauge form factor""")
E('status.tex', r"""vacuum is accordingly declared, not derived. No result is
promoted to the canonical programme by this manuscript revision.""",
  r"""vacuum is accordingly declared, not derived.""")

# ---------------------------------------------------------------- appA_numerics.tex
# M11: neutral preamble, as fg and the lock; "frozen" defined once.
E('appA_numerics.tex', r"""folder of the work plan \texttt{spectral\_route\_2026-09/} (moved out of
\texttt{workplans/} on 22 September 2026).  Tolerances \(10^{-8}\) unless stated; random elements use
fixed seeds recorded in the scripts. Historical certificates retain their recorded environments; the exact follow-up A.6 uses Python 3.12.14, NumPy 2.5.3 and SymPy 1.14.0.""",
  r"""folder of the directory \texttt{spectral\_route\_2026-09/} of the accompanying
archive.  Tolerances \(10^{-8}\) unless stated; random elements use
fixed seeds recorded in the scripts. The exact certificates of A.6 use
Python 3.12.14, NumPy 2.5.3 and SymPy 1.14.0; the other entries were run in
their recorded environments, and failed runs and their corrections are kept
with the scripts. A frozen protocol states its expected outcomes and
decision rules before the computation, and its results are appended below
them.""")
# The names of fg.
E('appA_numerics.tex', r"""Majorana line: all orders \(\le7.3\times10^{-16}\); reading-A block: vector""",
  r"""Majorana line: all orders \(\le7.3\times10^{-16}\); the Yukawa block of \((\Jp,\chim)\): vector""")
E('appA_numerics.tex', r"""forms: reading A \(=\tfrac16W^\varepsilon(k)\)""",
  r"""forms: the block of \((\Jp,\chim)\) \(=\tfrac16W^\varepsilon(k)\)""")
E('appA_numerics.tex', r"""Reading-A block decomposition:""", r"""Decomposition of the block of \((\Jp,\chim)\):""")
E('appA_numerics.tex', r"""with the fibre factor \(1\) of the
repaired composition, \(+32Q_E\),""", r"""with the fibre factor \(1\) of the
composition \((\Jm,\gF)\), \(+32Q_E\),""")
E('appA_numerics.tex', r"""for the twisted sector the old output rejects \(+32\delta\), while the corrected \(-32G\) identity follows algebraically by anticommuting \(\gF\) and is reported in the note.""",
  r"""for the twisted vectors the script tests \(+32\delta\), which fails, and the \(-32G\) identity follows algebraically by anticommuting \(\gF\), as the note records.""")
# A.6 (Reading A's A.18, whole): as fg's A.13, keeping the record's checks.
E('appA_numerics.tex', r"""The dated follow-up note separates exact proofs from historical floating-point
checks. \texttt{core\_exact\_followup.py}""", r"""These exact checks complement the floating-point entries above.
\texttt{core\_exact\_followup.py}""")
E('appA_numerics.tex', r"""The successful output is \path{core_exact_followup_run2_output.txt};
the first run caught a factor-of-two script error in weak normalization.""",
  r"""The output is \path{core_exact_followup_run2_output.txt}.""")
E('appA_numerics.tex', r"""Full matrices and the successful
\path{core_matter_exact_counterexample_run4_output.txt} are retained.
The earlier stopped runs record symbolic-expression comparison and growth
issues, not a changed prediction. Floating-point""", r"""Full matrices and the output
\path{core_matter_exact_counterexample_run4_output.txt} are retained.
Floating-point""")
# A.7, A.8: run histories.
E('appA_numerics.tex', r"""The frozen protocol and execution/correction log are in""",
  r"""The frozen protocol and execution log are in""")
E('appA_numerics.tex', r"""or pole spectrum is certified. Historical failed launches and their
source snapshots are retained; the corrections concern package paths,
a symbolic power substitution, failed-trajectory bookkeeping and
conditional reporting of a formal mixing expression.""", r"""or pole spectrum is certified.""")
E('appA_numerics.tex', r"""these logs. The beta script's initial parenthesis error and the first
follow-up's secondary integration-failure reporting error are preserved
with corrected reruns. Neither changed a physical equation or criterion.""",
  r"""these logs. No physical equation or criterion was changed in the reruns.""")
# A.9-A.18: hashes, labels and run histories; every number and declared deviation kept.
E('appA_numerics.tex', r"""script \path{scripts/cmk_run.py}. Run~1
(\path{results/cmk_run_run1_output.txt}) drew the derivative of the
soldering form at random in all fourteen rows, which is not the adapted
gauge of \cite{CMunification}; its failed mixed-block and majorant checks
are that gauge. Run~2 (\path{results/cmk_run_run2_output.txt}, record
\path{results/cmk_run.json}) uses the adapted gauge.""", r"""script \path{scripts/cmk_run.py}, output
\path{results/cmk_run_run2_output.txt}, record \path{results/cmk_run.json},
in the adapted gauge of \cite{CMunification}. A first run, which drew the
derivative of the soldering form at random in all fourteen rows, outside
that gauge, failed its mixed-block and majorant checks for that reason.""")
E('appA_numerics.tex', r"""slices belong to the identified reading. The label is LEAD CLOSED.""",
  r"""slices belong to the identified reading (Section~\ref{FG-sec:reading} of~\cite{FiniteGeometry}).
None supplies it.""")
E('appA_numerics.tex', r"""Frozen protocol \path{RESULTS_2026-09-27_null_direction_kk.md} (prefix
\texttt{56160255\ldots a517}); script \path{scripts/ndk_run.py}
(\texttt{3368cb67\ldots 24fd}), log \path{results/ndk_run_run1_output.txt},
record \path{results/ndk_run.json}. One run. Its declared deviation is the
runtime's numpy in place of the pinned one; the Test~M control reproduces
bit for bit. The label is WEAKENED.""", r"""Frozen protocol \path{RESULTS_2026-09-27_null_direction_kk.md}; script
\path{scripts/ndk_run.py}, log \path{results/ndk_run_run1_output.txt},
record \path{results/ndk_run.json}. One run. Its declared deviation is the
runtime's NumPy in place of the pinned one; the Test~M control (A.17)
reproduces bit for bit.""")
# Record referee S9: A.11's outcome in words, with the ratios the right way round (as in Sec. 8.2).
E('appA_numerics.tex', r"""\item Equal radii give \(g_4^2/g_L^2=0.8513\) at the self-consistent scale
against \(3/2\) (deviation \(43\%\), FAIL); the Einstein product gives
\(0.8582\) against \(3/4\) (\(14\%\), INCONCLUSIVE); the free ratio is
\(a/b=1.322\). The labels are the same for the composite content and for
one-loop Pati--Salam running.""", r"""\item Equal radii give \(g_4^2/g_L^2=3/2\), against \(0.8513\) from the data at
the self-consistent scale (deviation \(43\%\), a failure under the protocol);
the Einstein product gives \(3/4\) against \(0.8582\) (\(14\%\), which the
protocol leaves undecided); the free ratio is \(a/b=1.322\). The outcomes are
the same for the composite content and for one-loop Pati--Salam running. Under
the protocol's rules the route is weakened, not closed: it fits the data only
with a free ratio of order one.""")
E('appA_numerics.tex', r"""Frozen protocol \path{RESULTS_2026-09-27_flux_stabilisation.md} (prefix
\texttt{3a6c1f75\ldots 1a50}); script \path{scripts/fsk_run.py}
(\texttt{6ba1f682\ldots c215}), log \path{results/fsk_run_run1_output.txt},
record \path{results/fsk_run.json}. One run, no deviations. The label is
NO CHIRAL MATTER.""", r"""Frozen protocol \path{RESULTS_2026-09-27_flux_stabilisation.md}; script
\path{scripts/fsk_run.py}, log \path{results/fsk_run_run1_output.txt},
record \path{results/fsk_run.json}. One run, no deviations.""")
E('appA_numerics.tex', r"""Frozen protocol \path{RESULTS_2026-09-27_hybrid_kk_finite.md} (prefix
\texttt{89c7f9ee\ldots f8bf}); script \path{scripts/hyb_run.py}, run~1
\texttt{47da6ab0\ldots bba5} and run~2 \texttt{5b028474\ldots 70c5}; logs
\path{results/hyb_run_run1_output.txt} and
\path{results/hyb_run_run2_output.txt}, records
\path{results/hyb_run_run1.json} and \path{results/hyb_run.json}. Run~1
gave HYBRID INCONSISTENT because it tested finite-difference quantities
against the algebraic tolerance \(10^{-10}\) (the failing deviation was
\(1.8\times10^{-10}\)). Run~2 applies the protocol's finite-difference
class \(10^{-7}\), with the same seed and identical numbers. The label is
GEOMETRIC HIGGS OBSTRUCTED.""", r"""Frozen protocol \path{RESULTS_2026-09-27_hybrid_kk_finite.md}; script
\path{scripts/hyb_run.py}, logs \path{results/hyb_run_run1_output.txt} and
\path{results/hyb_run_run2_output.txt}, records \path{results/hyb_run_run1.json}
and \path{results/hyb_run.json}. Its one declared deviation is the tolerance
class: the script as frozen tested three finite-difference quantities against
the algebraic tolerance \(10^{-10}\), and so reported the hybrid inconsistent
(the failing deviation was \(1.8\times10^{-10}\)); the second run applies the
protocol's finite-difference tolerance \(10^{-7}\), with the same seed and
identical numbers.""")
E('appA_numerics.tex', r"""above it, inside the \(\pm3\%\) band (INCONCLUSIVE). The \((10,1,3)\), at
\(1.365\times10^{18}\) GeV, lies above three lighter odd modes of the same
three-form (FAIL).""", r"""above it, inside the \(\pm3\%\) band, so the ordering is undecided. The
\((10,1,3)\), at \(1.365\times10^{18}\) GeV, lies above three lighter odd
modes of the same three-form.""")
E('appA_numerics.tex', r"""Frozen protocol \path{RESULTS_2026-09-27_kk_thresholds.md} (prefix
\texttt{4808b061\ldots 367a}); script \path{scripts/kkt_run.py}
(\texttt{cd353273\ldots ac1d}), log \path{results/kkt_run_run1_output.txt},
record \path{results/kkt_run.json}. One run, no deviations. The labels are
FLUX DOUBLING CONFIRMED, CONTROL SUB-PLANCKIAN and DT OUTSIDE CONTROL.""",
  r"""Frozen protocol \path{RESULTS_2026-09-27_kk_thresholds.md}; script
\path{scripts/kkt_run.py}, log \path{results/kkt_run_run1_output.txt},
record \path{results/kkt_run.json}. One run, no deviations.""")
E('appA_numerics.tex', r"""Frozen protocol \path{RESULTS_2026-09-27_finite_higgs_hybrid.md} (prefix
\texttt{ad42b096\ldots 1185}); script \path{scripts/hfh_run.py}, run~1
\texttt{302ee248\ldots 9b9f} and run~2 \texttt{cbe3ba2b\ldots 0997}; logs
\path{results/hfh_run_run1_output.txt} and
\path{results/hfh_run_run2_output.txt}, records
\path{results/hfh_run_run1.json} and \path{results/hfh_run.json}. Run~1
discarded every root through a missing dense-output flag and reached its
label for a wrong reason; run~2 changes only that call. The label is DEAD
(H-T FAIL, H-N PASS).""", r"""Frozen protocol \path{RESULTS_2026-09-27_finite_higgs_hybrid.md}; script
\path{scripts/hfh_run.py}, log \path{results/hfh_run_run2_output.txt},
record \path{results/hfh_run.json}. A first run discarded every root
through a missing dense-output flag; the second changes only that call.""")
E('appA_numerics.tex', r"""\item The controls reproduce test~A of the spectral Pati--Salam model,
\(n^*=1.978537\) and \(M_t=181.7402\) GeV.""", r"""\item The controls reproduce Test~A of \cite[App.~A]{Restatement}, the
constrained spectral Pati--Salam model: \(n^*=1.978537\) and
\(M_t=181.7402\) GeV.""")
E('appA_numerics.tex', r"""seesaw window passes (H-N PASS), with""", r"""seesaw window passes, with""")
E('appA_numerics.tex', r"""{\sloppy Frozen protocol \path{RESULTS_2026-09-27_flux_vacuum_stability.md} (prefix
\texttt{c00bba4e\ldots 33b5}); script \path{scripts/fvs_run.py}
(\texttt{3479e365\ldots 498a}), with the pinned derivations""",
  r"""{\sloppy Frozen protocol \path{RESULTS_2026-09-27_flux_vacuum_stability.md};
script \path{scripts/fvs_run.py}, with the pinned derivations""")
E('appA_numerics.tex', r"""One run, no deviations. The verdict is (UNSTABLE, UNSTABLE, UNSTABLE) on""",
  r"""One run, no deviations. The flux vacuum is unstable on""")
E('appA_numerics.tex', r"""The tested model is Test~M,
\path{RESULTS_2026-09-25_mpp_parity_top_mass.md} (PASS-SHARP:
\(n^*=1.55834\), \(M_t=173.528\) GeV, deviation \(0.958\) GeV against a bound
of \(1.301\) GeV, with the robustness cap met exactly). Its robustness test""",
  r"""The tested model is Test~M,
\path{RESULTS_2026-09-25_mpp_parity_top_mass.md}: \(n^*=1.55834\),
\(M_t=173.528\) GeV, a deviation of \(0.958\) GeV within the bound of
\(1.301\) GeV, with the robustness cap met exactly. Its robustness test""")
E('appA_numerics.tex', r"""against a bound of \(1.376\) GeV (FAIL, in its run~2 after four declared
implementation fixes; run~1 would have given INCONCLUSIVE); the map""",
  r"""against a bound of \(1.376\) GeV, which fails; this is its second run, after
four declared implementation fixes, and the first would have been
inconclusive. The map""")
E('appA_numerics.tex', r"""(\(10^{16.25}\) on the grid, after a declared fit-rule deviation) and a
minimum \(M_t=172.66\) GeV on the
fitted curve (TARGET, edge-limited). Frozen protocols
\path{RESULTS_2026-09-27_testLD_covariant_majorana.md} (prefix
\texttt{856f5346\ldots 20e9c3}) and its addendum
\path{RESULTS_2026-09-28_testLD_P_joint_continuation.md} (prefix
\texttt{bf415f28\ldots 1edfc6}). Scripts \path{scripts/ld_run.py} (run~4,
\texttt{0c10bc35\ldots af70}), with the archival copies of runs~1--3 in
\path{results/ld_run_scripts/}, and \path{scripts/ldp_run.py} (run~2,
\texttt{e6fa50f8\ldots f92c}), with run~1's copy""",
  r"""(\(10^{16.25}\) on the grid, where a point with no fit sets the lower edge,
after a declared fit-rule deviation) and a minimum \(M_t=172.66\) GeV on the
fitted curve. Test~LD replaces the stand-in by the covariant carrier:
frozen protocol \path{RESULTS_2026-09-27_testLD_covariant_majorana.md}, with
its addendum \path{RESULTS_2026-09-28_testLD_P_joint_continuation.md};
scripts \path{scripts/ld_run.py} (run~4), with the archival copies of
runs~1--3 in \path{results/ld_run_scripts/}, and \path{scripts/ldp_run.py}
(run~2), with run~1's copy""")
E('appA_numerics.tex', r"""\path{results/ldp_run.json}. The verdict is BROKEN, reached through
declared numerical deviations; the model and the decision rules are
unchanged.""", r"""\path{results/ldp_run.json}. Test~LD finds no Higgs-mass fit at any grid
point it decides, an outcome reached through declared numerical
deviations; the model and the decision rules are unchanged.""")
E('appA_numerics.tex', r"""\item The frozen run~1 gave BROKEN on the pole clause, but its guess path""",
  r"""\item The first run, as frozen, found no fit on the pole clause, but its guess path""")
E('appA_numerics.tex', r"""so no \(n\) fits
(FAIL). With the legs off,""", r"""so no \(n\) fits.
With the legs off,""")
E('appA_numerics.tex', r"""Runs~3 and~4 left variant P
INCONCLUSIVE (at most \(34\) of \(76\) points solved), so after its own
deviations Test~LD alone was INCONCLUSIVE.""", r"""Runs~3 and~4 left variant P
undecided (at most \(34\) of \(76\) points solved), so after its own
deviations Test~LD alone was inconclusive.""")
E('appA_numerics.tex', r"""Its frozen run~1 was
INCONCLUSIVE through landing failures; run~2, after one declared landing
deviation, gives:""", r"""Its first run, as frozen, was
inconclusive through landing failures; the second, after one declared
landing deviation, gives:""")
E('appA_numerics.tex', r"""with no genuine bracket (FAIL). The other \(37\)""",
  r"""with no genuine bracket, so no fit. The other \(37\)""")
E('appA_numerics.tex', r"""{\sloppy Frozen protocol \path{RESULTS_2026-09-28_hls_composite_gauge_fields.md}
(prefix \texttt{3c374905\ldots 7f1c}); script \path{scripts/hls_run.py}
(\texttt{c9516f29\ldots 540c}, computed on the committed file, since the
protocol records none), frozen input \path{results/mp_run.json}, log""",
  r"""{\sloppy Frozen protocol \path{RESULTS_2026-09-28_hls_composite_gauge_fields.md};
script \path{scripts/hls_run.py}, frozen input \path{results/mp_run.json}, log""")
E('appA_numerics.tex', r"""One run. One row of part H was evaluated before freezing to confirm an
overflow fix, and is disclosed. The label is DEAD (C-HLS CLOSED, C-IND
EXTENSION-ONLY); the outcome was determined before the run, and the new
numbers""", r"""One run. One row of part H was evaluated before freezing, to confirm an
overflow fix. The outcome, that the composite vectors of the majorant cannot be
the Pati--Salam gauge fields, was determined before the run; the new
numbers""")

# ---------------------------------------------------------------- appB_dynamics.tex
# M11 and M3: neutral preamble; run histories; B.7 deleted.
E('appB_dynamics.tex', r"""This register covers the research following A.14 of~\cite{FiniteGeometry}. Scripts are in
\path{scripts/}; outputs and matrix archives are in \path{results/},
relative to the workplan. Dated notes contain the frozen expected
outcomes, criteria, full inputs and failed attempts. They remain
historical records. The integrated manuscript uses pass VIII for
flavour matching; earlier rate acceptances are superseded.
High-precision residuals measure internal arithmetic consistency,
not experimental accuracy. This revision reuses the recorded calculations
without re-running their scripts.""", r"""This register covers the shear hypothesis of Section~\ref{sec:join} and
Sections~\ref{sec:dynamics}--\ref{sec:quantum}. Scripts are in
\path{scripts/}, and outputs and matrix archives in \path{results/}, of the
directory of the accompanying archive named in Appendix~\ref{app:num}. Dated
notes there contain the frozen expected outcomes, criteria, full inputs and
failed attempts. The Roman numeral in a script's name is the calculation
pass that produced it; the flavour matching is that of pass VIII, and the
kaon rates printed in passes VI and VII use an incomplete amplitude and are
not used. High-precision residuals measure internal arithmetic consistency,
not experimental accuracy. The values below are taken from the recorded
outputs; the scripts were not re-run for this record.""")
E('appB_dynamics.tex', r"""\path{repair_scalar_V.py}, successful output""", r"""\path{repair_scalar_V.py}, output""")
E('appB_dynamics.tex', r"""The failed first script attempt and the earlier \(88.6\)-GeV charged
benchmark of \path{benchmark_tree_IV.py} remain recorded; the latter
is superseded by the added mass parameter.""", r"""The \(88.6\) GeV charged-scalar benchmark without the added mass
parameter is \path{benchmark_tree_IV.py}.""")
E('appB_dynamics.tex', r"""general argument.
The earlier kaon rates in VI and VII are superseded by the next subsection.""", r"""general argument.""")
E('appB_dynamics.tex', r"""\subsection{Corrected matching and all saved cases}""", r"""\subsection{Matching and all saved cases}""")
E('appB_dynamics.tex', r"""\(0.9999999999999998\), old-adapter correction factor
\(4.000000000000002\), and the QCD factors""", r"""\(0.9999999999999998\), the factor \(4.000000000000002\) relative to the
incomplete implementation, and the QCD factors""")
E('appB_dynamics.tex', r"""zero full-screen passes. The eleven old meson acceptances have corrected
kaon/limit range""", r"""zero full-screen passes. The eleven cases that the incomplete
implementation passed have kaon/limit range""")
E('appB_dynamics.tex', r"""are the saved historical screen inputs,""", r"""are the saved screen inputs,""")
E('appB_dynamics.tex', r"""\path{neutral_spectrum_VIII.py}, successful output""", r"""\path{neutral_spectrum_VIII.py}, output""")
E('appB_dynamics.tex', r"""\path{matching_VIII_finite_w_neutral.json}. The first attempt stopped
at an eigenvalue-array shape assertion; its log is preserved.""", r"""\path{matching_VIII_finite_w_neutral.json}.""")
E('appB_dynamics.tex', r"""The same successful script produces""", r"""The same script produces""")
E('appB_dynamics.tex', r"""in its successful
\path{quanta_shear_A_run2_output.txt}.""", r"""in its output
\path{quanta_shear_A_run2_output.txt}.""")
E('appB_dynamics.tex', r"""cosmology simulations.

\subsection{Revision provenance}

The preceding manuscript sources and both PDF copies are preserved in
\path{results/manuscript_IX_before/}. The integration protocol is
\path{RESULTS_2026-09-18_manuscript_IX.md}; the revision map and current
review status are in \path{MANUSCRIPT_UPDATE_2026-09-18.md}.
Earlier manifests refer to the preserved pre-update manuscript. Their
research data, failed runs and frozen predictions were not rewritten.""", r"""cosmology simulations.""")

# ---------------------------------------------------------------- llm.tex
E('llm.tex', r"""drafting and verification of this
paper.""", r"""drafting and verification of this
record.""")
E('llm.tex', r"""The verification scripts listed in Appendix~\ref{app:num} were produced with the same assistance.""",
  r"""The verification scripts listed in Appendices~\ref{app:num} and~\ref{app:dynamic-evidence} were produced
with the same assistance.""")


# ---------------------------------------------------------------- 30 October 2026: spectral-action audit
# Corrections of notes/spectral_action_audit_2026-10-30/NOTE.md sec. 4 (findings P-1, P-4, L-2 of its sec. 3).
# L-2: the lock is a statement with the bidoublet off.
E('status.tex', r"""cutoff of either sign, in flat space with constant fields and one Dirac-type
sector, a preference""", r"""cutoff of either sign, in flat space with constant fields, the bidoublet off
and one Dirac-type sector, a preference""")
# The referee's R3: the record holds three more Reading A passages that state the lock without phi = 0.
E('status.tex', r"""below about \(2m_R\) prefers it in the flat constant-field setting.""",
  r"""below about \(2m_R\) prefers it in the flat constant-field setting with the bidoublet off.""")
E('status.tex', r"""In flat
space with constant fields no admissible cutoff function""", r"""In flat
space with constant fields and the bidoublet off no admissible cutoff function""")
E('sec9_dynamics.tex', r"""supplies it in flat space with constant
fields, so it is an input here.""", r"""supplies it in flat space with constant
fields and the bidoublet off, so it is an input here.""")
# P-1: the engine read y_t at the fixed scale 172.57 GeV; the pole-mass relation needs mu = M_t.
E('status.tex', r"""kinetic terms gives at best \(M_t=186.2\) GeV (A.15).""",
  r"""kinetic terms gives at best \(M_t\approx185.6\) GeV (A.15).""")
E('appA_numerics.tex', r"""\(M_t=181.7402\) GeV.""", r"""\(M_t=181.7402\) GeV, with the couplings read at the fixed scale
\(172.57\) GeV as in the frozen run; read at \(\mu=M_t\), the scale at which
the pole-mass relation is defined, the refit gives \(n^*=1.971\) and
\(M_t=181.33\) GeV.""")
# The referee's R16 (notes/spectral_action_audit_2026-10-30/working/referee_papers.txt): the control reproduces
# the frozen run, not the restatement's corrected digits.
E('appA_numerics.tex', r"""The controls reproduce Test~A of \cite[App.~A]{Restatement}, the""",
  r"""The controls reproduce the frozen Test~A run of \cite[App.~A]{Restatement}, the""")
E('appA_numerics.tex', r"""supplies the whole \(\SU(2)\) kinetic term, is \(186.20\) GeV, a miss of
\(13.6\) GeV against an allowance of \(1.09\) GeV.""", r"""supplies the whole \(\SU(2)\) kinetic term, is \(186.20\) GeV with the same
fixed-scale read-out; read at \(\mu=M_t\) it is about \(185.6\) GeV, a miss of
about \(13.0\) GeV against an allowance of \(1.09\) GeV.""")
# P-4: with the couplings read at mu = M_t the leading-QCD pole proxy reads 1.0-1.8 GeV below the NNLO pole
# mass (1.8-2.0 GeV against the fixed-scale read-out; the referee's R2).
E('spectral.tex', r"""outputs of that prescription, not a completed spectral Higgs calculation.""",
  r"""outputs of that prescription, not a completed spectral Higgs calculation.
Their top masses use a leading-QCD pole proxy, which reads \(1.0\)--\(1.8\) GeV
below the NNLO pole mass.""")
E('spectral.tex', r"""The leading-QCD top pole proxy is \(173.537\) GeV.""",
  r"""The leading-QCD top pole proxy is \(173.537\) GeV, about \(1.8\) GeV below the
NNLO pole mass.""")


# ---------------------------------------------------------------- bibliography: (insert after key, bibitem)
# Verified 23 Oct (tools/record_bibitems.txt, 5 of 5). EntropySA gives h(0) = log 2 at the start of its Sec. 4.
# Tumbling is the standard citation for the most-attractive-channel hypothesis (first formulated by Cornwall); its
# text could not be read, so that statement rests on secondary sources (Peskin 1982, Eichten-Feinberg 1982).
BIB = [
    ('TwistSurvey', r'\bibitem{GrandSymmetry} A.~Devastato, F.~Lizzi, P.~Martinetti, \emph{Grand symmetry, spectral '
                    r'action and the Higgs mass}, JHEP 01 (2014) 042, '
                    r'\href{https://arxiv.org/abs/1304.0415}{arXiv:1304.0415}.'),
    ('CCvSPert', r'\bibitem{EntropySA} A.~H.~Chamseddine, A.~Connes, W.~D.~van Suijlekom, \emph{Entropy and the '
                 r'spectral action}, Commun.\ Math.\ Phys.\ 373 (2020) 457, '
                 r'\href{https://arxiv.org/abs/1809.02944}{arXiv:1809.02944}.'),
    ('Li1974', r'\bibitem{Tumbling} S.~Raby, S.~Dimopoulos, L.~Susskind, \emph{Tumbling gauge theories}, Nucl.\ '
               r'Phys.\ B 169 (1980) 373.'),
    ('Tumbling', r'\bibitem{Preskill} J.~P.~Preskill, \emph{Cosmological production of superheavy magnetic '
                 r'monopoles}, Phys.\ Rev.\ Lett.\ 43 (1979) 1365.'),
    # Record referee S7 (checked 24 Oct on INSPIRE and Crossref; tools/record_bibitems.txt).
    ('Preskill', r'\bibitem{HeldKwapiszSartore} A.~Held, J.~Kwapisz, L.~Sartore, \emph{Grand unification and the '
                 r'Planck scale: an SO(10) example of radiative symmetry breaking}, JHEP 08 (2022) 122, '
                 r'\href{https://arxiv.org/abs/2204.03001}{arXiv:2204.03001}.'),
    ('CMunification', r'\bibitem{DKN} T.~Damour, A.~Kleinschmidt, H.~Nicolai, \emph{\(K(E_{10})\), supergravity and '
                      r'fermions}, JHEP 08 (2006) 046, '
                      r'\href{https://arxiv.org/abs/hep-th/0606105}{arXiv:hep-th/0606105}.'),
]
