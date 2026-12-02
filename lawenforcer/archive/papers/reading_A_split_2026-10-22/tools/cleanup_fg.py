"""Cleanup pass for the finite-geometry paper (fg), 22 October 2026.

Applied by split.py after the mechanical split (skip with --no-clean). Each edit must match the split output
exactly once. Sources of the items: notes/paper_readiness_2026-10-21/working/reading_a_readiness.txt
(M3 revision history, M7 Euclideanisation scope, M8 advocacy, M9 [Kinematic], M10 Gate 538, M11 evidence,
M12 inventory printed once; S1 lambda, S8 uncited named results, S9 prior art and Thm 5.3, S10 "reading A").
"""

PAPER = 'fg'
EDITS = []


def E(name, old, new):
    EDITS.append((name, old, new))


# ---------------------------------------------------------------- sec1_intro.tex
# M9: [Kinematic] dropped; S1: lambda characterised; M7: ultralocal scope; S9: prior art; S10: names; M3, M8.
E('sec1_intro.tex', r"""\cite{DeWitt,Kinematic}.  The negative directions""", r"""\cite{DeWitt}.  The negative directions""")
E('sec1_intro.tex', r"""We fix \(\lambda=-1/2\), the value
of general relativity, and write \(G=G_{-1/2}\).""", r"""We fix \(\lambda=-1/2\), the value
of general relativity, and write \(G=G_{-1/2}\). The value is characterised,
not derived (Remark~\ref{rem:euclid}). Two results use the value: the
observer's Euclideanisation of Section~\ref{sec:euclid}, with what is built on
it (Propositions~\ref{prop:unique}, \ref{prop:wick}(i) and~\ref{prop:framed}),
and the totally null four-plane of a light-like direction in
Section~\ref{sec:unframed}. The Clifford module, the finite spectral triple and
its composition with spacetime use only the inertia \((6,4)\).""")
# Referee S3: the labels sec:object and sec:unframed, which the new sentences point to, are added in split.py's
# PRE list (record referee S8), so that the split without this pass still resolves them.
E('sec1_intro.tex', r"""one generation's worth of slots \cite{Kinematic,Austermann}.""",
  r"""one generation's worth of slots (Proposition~\ref{prop:16}; \cite{Austermann}).""")
E('sec1_intro.tex', r"""every observer, the Euclideanisation of the quadratic gravitational action
(the coordinate Wick rotation followed by the conformal rotation of Gibbons,
Hawking and Perry) is a polarisation, Pati--Salam is its stabiliser, and this
holds only at \(\lambda=-1/2\) within the negative-trace branch;
Proposition~\ref{prop:unique} gives fixed-metric uniqueness on the
rotation-invariant subfamily and an exact proof of local rigidity modulo
scalings, not global uniqueness.  A framed observer also""", r"""every observer, the ultralocal Euclideanisation of the quadratic
gravitational action (the coordinate Wick rotation followed by the conformal
rotation of Gibbons, Hawking and Perry, that is, the flip of the trace, the same
contour at every momentum) is a polarisation, Pati--Salam is its stabiliser,
and this holds only at \(\lambda=-1/2\) within the negative-trace branch;
Proposition~\ref{prop:unique} gives fixed-metric uniqueness on the
rotation-invariant subfamily and an exact proof of local rigidity modulo
scalings, not global uniqueness. These are statements about ultralocal
contours, not about the gauge-covariant contour of the quantised theory.
A framed observer also""")
E('sec1_intro.tex', r"""We work in the almost-commutative framework of noncommutative geometry
\cite{CM,CC2007}: the geometry is the product of the spectral triple of the
four-manifold \(X\) with a \emph{finite} spectral triple
\((\A_F,\Hf,D_F,\gF,J)\), and the gauge fields and Higgs fields are the inner
fluctuations of the Dirac operator.  In the spectral Pati--Salam model of
Chamseddine, Connes and van Suijlekom \cite{CCvS2013,CCvS2015} the finite
data are chosen.""", r"""We work in the almost-commutative framework of noncommutative geometry
\cite{Connes2006,CC2007,CM}: the geometry is the product of the spectral triple of the
four-manifold \(X\) with a \emph{finite} spectral triple
\((\A_F,\Hf,D_F,\gF,J)\) \cite{Krajewski,PaschkeSitarz}, and the gauge fields and Higgs fields are the inner
fluctuations of the Dirac operator.  Chamseddine and Connes singled out the
finite geometry of the Standard Model among the irreducible finite geometries
of KO-dimension six, under a hypothesis of quaternion linearity \cite{CCWhy}.
In the spectral Pati--Salam model of
Chamseddine, Connes and van Suijlekom \cite{CCvS2013,CCvS2015} (see also
\cite{Aydemir}) the finite data are chosen.""")
# Referee S11: the standard NCG definitions the paper uses.
E('sec1_intro.tex', r"""supplies the Clifford data, not the framework or all of its dynamical choices.""",
  r"""supplies the Clifford data, not the framework or all of its dynamical choices.

We recall the standard definitions \cite{ConnesReality,Connes2006,CM}. A real
even finite spectral triple consists of a
finite-dimensional real \(*\)-algebra \(\A_F\) represented on a
finite-dimensional Hilbert space \(\Hf\), a self-adjoint operator \(D_F\), a
grading \(\gF\) that commutes with \(\A_F\) and anticommutes with \(D_F\), and an
antiunitary real structure \(J\) with \(J^2=\varepsilon\),
\(JD_F=\varepsilon'D_FJ\) and \(J\gF=\varepsilon''\gF J\). In even dimension
\(\varepsilon'=1\), and the signs \((\varepsilon,\varepsilon'')=(1,1)\),
\((-1,-1)\), \((-1,1)\), \((1,-1)\) give the KO-dimensions \(0\), \(2\), \(4\),
\(6\) modulo eight. With the right action \(b^o=Jb^*J^{-1}\), the order-zero
condition is \([a,b^o]=0\) and the first-order condition is
\([[D_F,a],b^o]=0\), for all \(a,b\in\A_F\). The inner fluctuations
\(D_F\mapsto D_F+A+JAJ^{-1}\), with \(A=\sum_ia_i[D_F,b_i]\) self-adjoint, give
the gauge and Higgs fields; the gauge Lie algebra is the anti-Hermitian part of
\(\A_F\), restricted by unimodularity to operators traceless on \(\Hf\).""")
E('sec1_intro.tex', r"""\begin{assumption}[Reading A]\label{ass:A}""", r"""\begin{assumption}[Finite fibre]\label{ass:A}""")
# Referee S9(a): "reading" now means the readings of Section 7.
E('sec1_intro.tex', r"""\subsection{The framework and the reading adopted}""",
  r"""\subsection{The framework and the finite-fibre assumption}""")
E('sec1_intro.tex', r"""Section~\ref{sec:lorentzian} shows that the reading of the finite space
is not a matter of taste.""", r"""Section~\ref{sec:lorentzian} shows that the Lorentzian datum of the finite
space is not a matter of taste.""")
E('sec1_intro.tex', r"""are the Euclidean ones, seesaw included. It keeps reading~A's finite
geometry. Reading~A's menu is the one on which the ten fibre directions act
by Clifford multiplication, so that the Higgs bidoublet is represented by
the action of the four negative-norm metric modes, as the programme has
always maintained. Reading~A's finite Wick rotation is kept too, and the
composition uses the operator \(\chip D_L\). Its price is a Krein form that
is invariant under the Lorentz and Pati--Salam groups but not uniform over
the fourteen Clifford generators. Reading~A's own composition, used in the
earlier revisions, gives tachyonic neutrinos and is superseded. Assumption
\ref{ass:A} does not depend on this choice. Its price is that the
fourteen-dimensional Dirac operator on \(Y\) is not the fundamental object;
nothing established in the programme uses it.""", r"""are the Euclidean ones, seesaw included. It keeps the finite geometry of
Section~\ref{sec:triple}, read with the Krein form \(\chim\) as the datum
\((\Jp,\chim)\), whose Dirac menu contains Clifford multiplication by the ten
fibre directions (Proposition~\ref{prop:vectors}). The colour-singlet
bidoublet part of that menu is spanned by Clifford multiplication by the four
directions of \(V_-\) and by their twisted partners
(Proposition~\ref{prop:wick}(iii)): the Higgs bidoublet has the representation
type of \(V_-\), and in the separated reading of Section~\ref{sec:reading}
these are directions of the internal bundle, not metric modes. The finite
Wick rotation is kept too, and the
composition uses the operator \(\chip D_L\). Its price is a Krein form that
is invariant under the Lorentz and Pati--Salam groups but not uniform over
the fourteen Clifford generators. The composition \((\Jp,\chim)\), with the
fibre's own Krein form, gives tachyonic neutrinos (Theorem~\ref{thm:shells}).
Assumption~\ref{ass:A} does not depend on this choice. The price of
Assumption~\ref{ass:A} is that the fourteen-dimensional Dirac operator on
\(Y\) is not the fundamental object; nothing below uses it.""")
E('sec1_intro.tex', r"""reading~A's own composition, whose kinetic metric is definite on
particles, has tachyonic neutrinos.""", r"""the composition \((\Jp,\chim)\) with the fibre's own Krein form, whose
kinetic metric is definite on particles, has tachyonic neutrinos.""")
E('sec1_intro.tex', r"""definite on all states. It keeps reading~A's algebra, first-order
equalizers and fluctuations, and its Grassmann reconstruction keeps every
term. In reading~A's own composition that reconstruction fails under a""", r"""definite on all states. It keeps the finite algebra, first-order
equalizers and fluctuations, and its Grassmann reconstruction keeps every
term. In the composition \((\Jp,\chim)\) that reconstruction fails under a""")

# ---------------------------------------------------------------- sec2_fibre.tex
E('sec2_fibre.tex', r"""conformal mode \cite{Kinematic}.  A \emph{polarisation}""",
  r"""conformal mode (see the proof of Proposition~\ref{prop:euclid}).  A \emph{polarisation}""")
# Referee M1: the last unscoped "physical choice".
E('sec2_fibre.tex', r"""Section~\ref{sec:euclid}
identifies the physical choice.""", r"""Section~\ref{sec:euclid}
shows that, for each observer, the ultralocal Euclideanisation supplies one.""")
E('sec2_fibre.tex', r"""The polarisation has, so far, been an input.  It has a physical name.  Fix""",
  r"""The polarisation has, so far, been an input.  Fix""")
# Referee S8: GHP's prescription is the ultralocal Euclideanisation, not the definition of the path integral.
E('sec2_fibre.tex', r"""Euclidean path integral of the quadratic gravitational action is defined in
two steps \cite{GHP}:""", r"""ultralocal Euclideanisation of the quadratic gravitational action is defined
in two steps \cite{GHP}:""")
E('sec2_fibre.tex', r"""The Cartan datum is therefore not a free point of a twenty-four-dimensional
space: for every observer it is the Euclideanisation that makes the
quadratic gravitational path integral converge, and Pati--Salam is the
symmetry that this Euclideanisation leaves unbroken; different observers
give conjugate polarisations.""", r"""Within ultralocal contours the Cartan datum is therefore not a free point of
a twenty-four-dimensional space: for every observer it is the
Euclideanisation by the flip of the trace, one of the ultralocal contours
that make the quadratic gravitational path integral converge (convergence
alone does not single it out; Proposition~\ref{prop:unique} restricts the
choice), and Pati--Salam is the symmetry that this Euclideanisation leaves
unbroken; different observers give conjugate polarisations.""")
E('sec2_fibre.tex', r"""lies on the weak side.  Two limits of the statement: it holds at quadratic
order and at a point, and it says which group, not which connection, so the
naturality bound on the gauge connection is untouched.  The value
\(\lambda=-1/2\) is thereby singled out twice, by this proposition and by
the embedding of the light cone in the null cone of the fibre (A.7).""", r"""lies on the weak side.  Three limits of the statement: it holds at quadratic
order and at a point; it concerns ultralocal contours, the same contour at
every momentum, not the gauge-covariant contour of the quantised theory; and
it says which group, not which connection.  The value \(\lambda=-1/2\) enters
here and in the embedding of the light cone in the null cone of the fibre
(A.7).  It is characterised, not derived: \(G_{-1/2}\) is, up to scale, the
only bilinear form on \(V\) for which the pure-gauge modes of light-like waves
are null \cite[Thm.~3.2]{GaugeMetric}. That premise takes the fibre metric to
be the graviton's field-space metric in the minimal gauge; for a fixed contour
prescription no gauge-independent on-shell quantity depends on the value,
which enters through the contour, as in Proposition~\ref{prop:euclid}
\cite[Sec.~10]{GaugeMetric}.""")
E('sec2_fibre.tex', r"""In Connes'
table, \(\Jp\) has KO-dimension six""", r"""In Connes'
table \cite{ConnesReality}, \(\Jp\) has KO-dimension six""")
E('sec2_fibre.tex', r"""\((S,\gF,\Jp)\).  The role of \(\Jm\) is explained in""",
  r"""\((S,\gF,\Jp)\) \cite{Connes2006,CC2007}.  The role of \(\Jm\) is explained in""")

# ---------------------------------------------------------------- sec3_triple.tex
E('sec3_triple.tex', r"""the spectral Pati--Salam model \cite{CCvS2013}; the block algebras""",
  r"""the spectral Pati--Salam model \cite{CCvS2013,CCvS2015}; the block algebras""")
E('sec3_triple.tex', r"""M_3(\C)\) with Connes' shared \(\C\): hypercharge emerges""",
  r"""M_3(\C)\) with Connes' shared \(\C\) \cite{CC2007,CCWhy}: hypercharge emerges""")
E('sec3_triple.tex', r"""These are the dimensions of the companion paper \cite{Finite}, now proved by the block equations and independently certified exactly.""",
  r"""These are the dimensions found in \cite{Finite}; here they follow from the block equations and are certified exactly (A.14).""")
E('sec3_triple.tex', r"""\InputInventory\space
\InputConventions\space
See Section~\ref{sec:inputs}; the direct-sum""", r"""The inputs are listed in Section~\ref{sec:inputs}; the direct-sum""")

# ---------------------------------------------------------------- sec4_lorentzian.tex
E('sec4_lorentzian.tex', r"""Bizi, Brouder and Besnard \cite{BBB} attach to a Hilbert space with a""",
  r"""Lorentzian and Krein formulations of almost-commutative geometry have been
developed in several directions: Krein spectral triples \cite{vdD}, the Wick
rotation and fermion doubling \cite{DKL}, twisted spectral triples
\cite{DFLM,MartinettiSingh} and finite pseudo-Riemannian triples
\cite{BochniakSitarz}; see also \cite{Barrett2007,Connes2006}. We use the
space-time dimensions of Bizi, Brouder and Besnard \cite{BBB}, who attach to a
Hilbert space with a""")
E('sec4_lorentzian.tex', r"""chirality and the East-coast one is the colour-block chirality.  The""",
  r"""chirality and the East-coast one is the colour-block chirality; we call
\(\chim\), which makes every generator Krein-self-adjoint, the fibre's own
Krein form.  The""")
E('sec4_lorentzian.tex', r"""shells must be real. The earlier revisions accepted reading~A's own
composition, \((\Jp,\chim)\) with \(D_F=D_L\), on the strength of (b)
without computing them.""", r"""shells must be real. The composition \((\Jp,\chim)\), with the fibre's own
Krein form and \(D_F=D_L\), has a particle kinetic metric that is definite by
(b), and the next theorem computes its shells.""")
E('sec4_lorentzian.tex', r"""\item In reading~A, \((\Jp,\chim)\), the Hermitian part""", r"""\item For \((\Jp,\chim)\), the Hermitian part""")
E('sec4_lorentzian.tex', r"""\item For reading~A's \(J\) and \(\beta\), no Lorentz-invariant""",
  r"""\item For \((J_F,\beta_F)=(\Jp,\chim)\), no Lorentz-invariant""")
E('sec4_lorentzian.tex', r"""In reading~A,
\(D^\dagger=\chim D\chim\)""", r"""For \((\Jp,\chim)\),
\(D^\dagger=\chim D\chim\)""")
E('sec4_lorentzian.tex', r"""A.15 computes the shells of reading~A's composition at six points""",
  r"""A.15 computes the shells of the composition \((\Jp,\chim)\) at six points""")
E('sec4_lorentzian.tex', r"""\begin{theorem}[The repaired composition]\label{thm:repair}
Take reading~A's finite operator \(D_L\), an element of the menu of
\((\Jp,\chim)\), and compose""", r"""\begin{theorem}[The composition with \((\Jm,\gF)\)]\label{thm:repair}
Take a finite operator \(D_L\) in the menu of
\((\Jp,\chim)\), and compose""")
E('sec4_lorentzian.tex', r"""is a bijection of the reading-A menu onto the""", r"""is a bijection of the menu of \((\Jp,\chim)\) onto the""")
E('sec4_lorentzian.tex', r"""\(D_L\) in the reading-A menu.""", r"""\(D_L\) in the menu of \((\Jp,\chim)\).""")
E('sec4_lorentzian.tex', r"""the first-order fluctuation space are those of reading~A:""",
  r"""the first-order fluctuation space are those of Section~\ref{sec:triple}:""")
E('sec4_lorentzian.tex', r"""(a) A reading-A menu element splits""", r"""(a) An element of the menu of \((\Jp,\chim)\) splits""")
E('sec4_lorentzian.tex', r"""\begin{remark}[What the repair is]\label{rem:repair}
The repaired composition is the standard Lorentzian form of an""", r"""\begin{remark}[Relation to the standard Lorentzian form]\label{rem:repair}
The composition of Theorem~\ref{thm:repair} is the standard Lorentzian form of an""")
E('sec4_lorentzian.tex', r"""construction adds two things. It is reading~A composed by the product rule
of \cite{BBB}, with the Clifford real structure \(\Jm\) and the fibre
chirality as fundamental symmetry, so reading~A's finite geometry is
kept. And among the candidate finite data it is forced by the shells. By
\eqref{eq:weyl-form}, the composition of the earlier revisions acts on""", r"""construction adds two things. It is the finite geometry of
Section~\ref{sec:triple} composed by the product rule
of \cite{BBB}, with the Clifford real structure \(\Jm\) and the fibre
chirality as fundamental symmetry, so that finite geometry is
kept. And among the candidate finite data it is forced by the shells. By
\eqref{eq:weyl-form}, the composition \((\Jp,\chim)\) acts on""")
E('sec4_lorentzian.tex', r"""neither gives the full action asserted in the earlier
draft. In the repaired composition, \(s=-1\)""", r"""neither gives the full action. In the composition
\((\Jm,\gF)\), \(s=-1\)""")
E('sec4_lorentzian.tex', r"""A.16 checks the three relations for the repaired
composition.""", r"""A.16 checks the three relations for the composition
\((\Jm,\gF)\).""")
E('sec4_lorentzian.tex', r"""This correction concerns the reconstruction""", r"""This statement concerns the reconstruction""")
E('sec4_lorentzian.tex', r"""construction in \cite{BBB} is incorrect. In the repaired composition we""",
  r"""construction in \cite{BBB} is incorrect. In the composition \((\Jm,\gF)\) we""")
E('sec4_lorentzian.tex', r"""of the unrestricted Weyl Grassmann bilinear, which contains it and was the
prescription of the earlier revisions. No equivalence of quantum theories
is established.""", r"""of the unrestricted Weyl Grassmann bilinear, which contains it. No
equivalence of quantum theories is established.""")
E('sec4_lorentzian.tex', r"""\subsection{The reading adopted}\label{sec:adopted}""", r"""\subsection{The composition adopted}\label{sec:adopted}""")
# Referee S8: chi_- is the lift of the observer polarisation of Prop 2.1 (unscoped "Euclideanisation" removed).
E('sec4_lorentzian.tex', r"""Clifford lift of the observer's Euclideanisation
(Proposition~\ref{prop:wick}), and \(D_L\) is its finite operator;""", r"""Clifford lift of the observer polarisation of Proposition~\ref{prop:euclid}
(Proposition~\ref{prop:wick}), and \(D_L\) is its finite operator;""")
E('sec4_lorentzian.tex', r"""Lorentzian spacetime adopted from this revision on is therefore that of
Theorem~\ref{thm:repair}: \((\Jm,\gF)\) with \(D_F=\chip D_L\). Reading~A's
finite datum \((\Jp,\chim)\) is kept""", r"""Lorentzian spacetime adopted here is therefore that of
Theorem~\ref{thm:repair}: \((\Jm,\gF)\) with \(D_F=\chip D_L\). The
finite datum \((\Jp,\chim)\) is kept""")
E('sec4_lorentzian.tex', r"""\(\beta_F=\chim\), the composition of the
earlier revisions: the KO-six""", r"""\(\beta_F=\chim\), the fibre's own Krein form:
the KO-six""")
E('sec4_lorentzian.tex', r"""is tachyonic (Theorem~\ref{thm:shells}). It is
superseded.""", r"""is tachyonic (Theorem~\ref{thm:shells}).""")
E('sec4_lorentzian.tex', r"""masses; a kinetic metric definite on all states; reading~A's algebra,
equalizers and fluctuations.""", r"""masses; a kinetic metric definite on all states; the algebra,
equalizers and fluctuations of Section~\ref{sec:triple}.""")
E('sec4_lorentzian.tex', r"""Assumption~\ref{ass:A} is unaffected: the geometry is \(X\times F\). The
identification on which the programme rests, that the Higgs bidoublet is
the action of the four negative-norm metric modes on the fermions, holds
for \(D_L\) by Proposition~\ref{prop:vectors}. In the composition,""", r"""Assumption~\ref{ass:A} is unaffected: the geometry is \(X\times F\). For
\(D_L\) the colour-singlet bidoublet part of the menu is spanned by Clifford
multiplication by the four directions of \(V_-\) and by their twisted
partners \(i\Gamma(d)\gF\) (Propositions~\ref{prop:vectors}
and~\ref{prop:wick}(iii)); the Dirac block of Section~\ref{sec:higgs} is of
the twisted form, \(\chim D_{\rm dir}=-i\Gamma(y)\gF\). In the separated
reading of Section~\ref{sec:reading} these are directions of the internal
bundle, not metric modes. In the composition,""")
E('sec4_lorentzian.tex', r"""The distinction the earlier revisions drew against the \((2,2)\) reading on
this ground therefore does not separate it from the adopted composition;""", r"""The action of the fibre vectors therefore does not separate the \((2,2)\)
reading from the adopted composition;""")
E('sec4_lorentzian.tex', r"""The bosonic spectral action of Section~\ref{RC-sec:spectral} of~\cite{DynamicsRecord} is Euclidean and""",
  r"""The bosonic spectral action \cite{CC2007}, used in \cite{SpectralLock,DynamicsRecord}, is Euclidean and""")
E('sec4_lorentzian.tex', r"""bijection from the reading-A menu (Krein-self-adjoint""", r"""bijection from the menu of \((\Jp,\chim)\) (Krein-self-adjoint""")
E('sec4_lorentzian.tex', r"""(iv) The Hermitian partner of the repaired
composition's operator through""", r"""(iv) The Hermitian partner of the operator of the
composition \((\Jm,\gF)\) through""")
E('sec4_lorentzian.tex', r"""and the fundamental symmetry is the Clifford lift of the observer's
Euclideanisation.  In the repaired composition this same""", r"""and the fundamental symmetry is the Clifford lift of the observer
polarisation of Proposition~\ref{prop:euclid}.  In the composition \((\Jm,\gF)\) this same""")

# ---------------------------------------------------------------- sec5_sm.tex
E('sec5_sm.tex', r"""\section{The Standard Model from a compatible complex structure}\label{sec:sm}""",
  r"""\section{Compatible complex structures and the Standard Model stabiliser}\label{sec:sm}""")
E('sec5_sm.tex', r"""This section is independent of the Lorentzian reading; it uses only""",
  r"""This section is independent of Section~\ref{sec:lorentzian}; it uses only""")
E('sec5_sm.tex', r"""(Cartan--Chevalley); the charge of
\(\Lambda^k\) is \(-\tfrac52+k\).
\end{proof}""", r"""(Cartan--Chevalley \cite{Cartan}); the charge of
\(\Lambda^k\) is \(-\tfrac52+k\).
\end{proof}

Theorem~\ref{thm:sm} is the \(\Spin(6,4)\) form, at the Lie-algebra level, of
a known \(\Spin(10)\) fact.
There the stabiliser of a pure spinor line is \(\uu(5)\) and that of the
spinor itself \(\su(5)\) \cite{Cartan}; the Pati--Salam subalgebra stabilises a
splitting \(\R^{10}=\R^6\oplus\R^4\); and the Standard Model group
\(\mathrm S(\UU(3)\times\UU(2))\) is the intersection of \(\SU(5)\) with the
Pati--Salam subgroup \cite[Thm.~9]{BaezHuerta}. What is specific here is the
indefinite form of inertia \((6,4)\) on the metric fibre, the realisation of
the pure spinor (in \(\Spin(10)\) language the \(\SU(5)\)-singlet \(\nu^c\) of
the \(\mathbf{16}\)) as the Segre line of the Chamseddine--Connes Majorana
block, and the coincidence of its vector stabiliser with the anti-Hermitian
unimodular part of the first-order equalizer of Proposition~\ref{prop:eq}.""")
E('sec5_sm.tex', r"""Section~\ref{sec:euclid} identifies the polarisation with an observer's
Euclideanisation.""", r"""Section~\ref{sec:euclid} identifies the polarisation with an observer's
ultralocal Euclideanisation.""")
E('sec5_sm.tex', r"""The earlier formula \(Q+(B-L)/2+C\) conflated these normalisations
and used the opposite colour sign. These assignments""", r"""These assignments""")
E('sec5_sm.tex', r"""weight exactly; the historical A.12 numerical convention is superseded.""",
  r"""weight exactly; the test symbol of A.12 is not a calibrated charge.""")

# ---------------------------------------------------------------- sec6_dirac.tex
E('sec6_dirac.tex', r"""In the adopted reading the admissible finite Dirac operators""",
  r"""In the adopted composition the admissible finite Dirac operators""")
# Referee M2: the 10 has the type of V; the menu of (J_-, gamma_F) contains chi_+ Gamma(v), not Gamma(v).
E('sec6_dirac.tex', r"""The \(\mathbf{10}\) is the vector representation of \(\Spin(6,4)\), the fibre
tangent \(V\) itself, acting by Clifford multiplication
(Proposition~\ref{prop:vectors}): a \(\mathbf{10}\)-type Dirac Yukawa is
\(\Gamma\) of a \(V_-\)-valued family operator, the four negative-norm
directions being the bidoublet, and the \((6,1,1)\subset\mathbf{10}\) is
\(\Gamma\) of the \(V_+\) directions, which must vanish in the vacuum by
colour conservation.""", r"""The \(\mathbf{10}\) is the vector representation of \(\Spin(6,4)\), of the type
of the fibre tangent \(V\); the adopted menu contains \(\chip\Gamma(v)\) for
every \(v\in V\), not \(\Gamma(v)\) (Proposition~\ref{prop:vectors}). A
\(\mathbf{10}\)-type Dirac Yukawa therefore has the type of a \(V_-\)-valued
family operator, the four negative-norm directions carrying the bidoublet,
and the \((6,1,1)\subset\mathbf{10}\) has the type of the \(V_+\) directions,
which must vanish in the vacuum by colour conservation.""")
E('sec6_dirac.tex', r"""of the repaired composition (Theorem~\ref{thm:repair}), with""",
  r"""of the composition \((\Jm,\gF)\) (Theorem~\ref{thm:repair}), with""")
E('sec6_dirac.tex', r"""Since \(J^2=1\) in the repaired composition, the Majorana--Weyl""",
  r"""Since \(J^2=1\) in the composition \((\Jm,\gF)\), the Majorana--Weyl""")
E('sec6_dirac.tex', r"""In the composition of the earlier
revisions the same substitution fails""", r"""In the composition \((\Jp,\chim)\)
the same substitution fails""")
E('sec6_dirac.tex', r"""carries no discrete datum, and the
programme's earlier attempts to derive a family count from index, rank or
operator-algebraic principles all returned negatives \cite{Kinematic}.""", r"""carries no discrete datum.""")

# ---------------------------------------------------------------- reading.tex (Sec 7)
E('reading.tex', r"""Section~\ref{LK-sec:a6} of~\cite{SpectralLock} granted, as a premise, the identification of the
finite Hilbert space with the spinor bundle of the metric fibre. Read as
Pati--Salam acting on the metric's own fibre \(V\), the identified
reading, that premise is excluded, for four independent reasons. The""", r"""The finite geometry of the preceding sections can be read in two ways. In
the \emph{identified} reading the finite Hilbert space is the spinor bundle
of the metric fibre, and Pati--Salam acts on the metric's own fibre \(V\);
the fibre-curvature coupling of \cite[Sec.~\ref{LK-sec:a6}]{SpectralLock}
grants this identification as a premise. In the \emph{separated} reading an
internal Pati--Salam bundle carries the fibre's Clifford data but is not the
metric's fibre. The identified reading is excluded, for four reasons.
The""")
E('reading.tex', r"""charged-graviton obstruction in Coleman--Mandula form.""",
  r"""charged-graviton obstruction in the form of the Coleman--Mandula theorem
\cite{ColemanMandula}.""")
E('reading.tex', r"""physical frame field that orients the condensate would violate the
GW170817 bound \(|c_{13}|\le10^{-15}\) on aether couplings by six to nine
orders of magnitude. And a soldering vacuum either breaks Lorentz
invariance or destroys Pati--Salam.""", r"""physical frame field that orients the condensate is an Einstein--aether
field \cite{JacobsonMattingly}; with a decay constant of the order of the
Majorana scale its coupling exceeds the GW170817 bound
\(|c_{13}|\lesssim10^{-15}\) \cite{GW170817,OostMukohyamaWang} by a factor
between about \(10^6\) and \(10^{10}\), unless \(c_3=-c_1\) is imposed against
the induced \(c_3=0\) and a further coefficient is declared
\cite{Restatement}. And in the identified reading a soldering vacuum either
breaks Lorentz invariance or destroys Pati--Salam: \(\so(6)\oplus\so(4)\) is a
maximal subalgebra of \(\so(6,4)\) and does not contain the Lorentz image, so
a vacuum invariant under both would be invariant under all of \(\so(6,4)\).""")
E('reading.tex', r"""The manuscript therefore adopts the separated reading, in which the
internal Pati--Salam bundle carries the fibre's Clifford data but is not
the metric's fibre. In it the observer""", r"""We therefore adopt the separated reading. In it the observer""")
E('reading.tex', r"""Proposition~\ref{prop:euclid} is a statement about the gravitational
contour.""", r"""Proposition~\ref{prop:euclid} is a statement about the ultralocal
gravitational contour.""")
# Referee S6: names defined only in the record.
E('reading.tex', r""" The names ``gravitational half'' and ``Higgs half'' of
Proposition~\ref{RC-prop:signs} of~\cite{DynamicsRecord} are, as stated there, interpretations.""", r"""""")
E('reading.tex', r"""The kinematic core
becomes a type-matching selection rule""", r"""The kinematic results of
Sections~\ref{sec:fibre}--\ref{sec:sm} then amount to a type-matching selection rule""")
E('reading.tex', r"""The second decision of the 23 September revision, the finite Krein form,
is now fixed. Reading A's \(\eta_F=\chim\) carries""", r"""The second decision is the finite Krein form. The fibre's own Krein form
\(\eta_F=\chim\) carries""")
# The tachyonic composition needs J_+ (referee S9(b), F3).
E('reading.tex', r"""of Section~\ref{sec:wick}. Composed with Lorentzian spacetime, however, it""",
  r"""of Section~\ref{sec:wick}. Composed with Lorentzian spacetime with \(\Jp\), however, it""")
# Referee S5: unsupported claims about the Connes-Lott(-Elsner) action.
E('reading.tex', r"""imaginary mass shell (Theorem~\ref{thm:shells}). That is the fermionic
counterpart of the frozen or ghost Majorana line of the
Connes--Lott--Elsner action.""", r"""imaginary mass shell (Theorem~\ref{thm:shells}).""")
E('reading.tex', r"""healthy. The Connes--Lott potential is then exactly degenerate on the
Pati--Salam first-order field space, with zeros at charge-breaking
configurations, as recorded earlier for \(\eta_F=\gF\). That action is not""",
  r"""healthy. The Connes--Lott--Elsner action \cite{Elsner}, under either Krein
form, is among the routes closed in
\cite[Sec.~\ref{RC-sec:status}]{DynamicsRecord}. That action is not""")

# ---------------------------------------------------------------- appA_numerics.tex
E('appA_numerics.tex', r"""folder of the work plan \texttt{spectral\_route\_2026-09/} (moved out of
\texttt{workplans/} on 22 September 2026).  Tolerances \(10^{-8}\) unless stated; random elements use
fixed seeds recorded in the scripts. Historical certificates retain their recorded environments; the exact follow-up A.13 uses Python 3.12.14, NumPy 2.5.3 and SymPy 1.14.0.""",
  r"""folder of the directory \texttt{spectral\_route\_2026-09/} of the accompanying
archive.  Tolerances \(10^{-8}\) unless stated; random elements use
fixed seeds recorded in the scripts. The exact certificates A.13 and A.14 use
Python 3.12.14, NumPy 2.5.3 and SymPy 1.14.0; the other entries were run in
their recorded environments.""")
E('appA_numerics.tex', r"""\emph{Historical matrix checks; the full-action interpretation is corrected in A.14.}""",
  r"""\emph{Matrix checks; the Grassmann actions are certified in A.14.}""")
E('appA_numerics.tex', r"""The dated follow-up note separates exact proofs from historical floating-point
checks. \texttt{core\_exact\_followup.py}""", r"""These exact checks complement the floating-point entries above.
\texttt{core\_exact\_followup.py}""")
E('appA_numerics.tex', r"""The same script checks metric compatibility and curvature with zero residual
on all \(1000\) basis triples and finds Lorentz span dimension \(6\).
It gives selected spin weights""", r"""It gives selected spin weights""")
E('appA_numerics.tex', r"""Its \(625\)-word Clifford enumeration has \(24\) pseudoscalar words with
no matter factors and none with one through four factors.
The successful output is \path{core_exact_followup_run2_output.txt};
the first run caught a factor-of-two script error in weak normalization.""",
  r"""The output is \path{core_exact_followup_run2_output.txt}.""")
E('appA_numerics.tex', r"""\paragraph{A.14: core proofs and corrections.}""", r"""\paragraph{A.14: core proofs.}""")
E('appA_numerics.tex', r"""confirms these factors. This supersedes the
earlier inference that both actions were complete; historical outputs
are retained. Exact bases, provenance, equalizer kernels, full action
matrices and exterior coefficients are saved with the new results.""", r"""confirms these factors. Exact bases, equalizer kernels, full action
matrices and exterior coefficients are saved with the results.""")
E('appA_numerics.tex', r"""\paragraph{A.15: Lorentzian mass shells of reading A's own composition (2026-09-26).}\mbox{}\par
Job~1 of the frozen protocol
\path{RESULTS_2026-09-26_lorentzian_spectral_action.md} (prefix sha256
\texttt{2dd5b8b027c2\dots a6713c}, in full in that file, unchanged when the
results were appended). Script""", r"""\paragraph{A.15: Lorentzian mass shells of the composition \texorpdfstring{\((\Jp,\chim)\)}{(J+, chi-)} (2026-09-26).}\mbox{}\par
Protocol \path{RESULTS_2026-09-26_lorentzian_spectral_action.md}, frozen
before the computation. Script""")
E('appA_numerics.tex', r"""\paragraph{A.16: the repaired composition (2026-09-26).}\mbox{}\par
Frozen protocol \path{RESULTS_2026-09-26_reading_A_lorentzian_repair.md}
(prefix sha256 \texttt{8af4bec5cfc5\dots b3e73}, unchanged when the results
were appended). Script \path{scripts/rar_repair.py} (start-up
\path{scripts/rar_common.py}), one run, log""", r"""\paragraph{A.16: the composition \texorpdfstring{\((\Jm,\gF)\)}{(J-, gamma\_F)} (2026-09-26).}\mbox{}\par
Protocol \path{RESULTS_2026-09-26_reading_A_lorentzian_repair.md}, frozen
before the computation. Script \path{scripts/rar_repair.py} (start-up
\path{scripts/rar_common.py}), log""")
E('appA_numerics.tex', r"""and Job~1 (A.15) are reproduced.""", r"""and A.15 are reproduced.""")
E('appA_numerics.tex', r"""Theorem~\ref{thm:repair}(f); verdict \emph{unique repair}.
\item \emph{The repaired composition} \((\Jm,\gF)\)""", r"""Theorem~\ref{thm:repair}(f).
\item \emph{The composition} \((\Jm,\gF)\)""")
E('appA_numerics.tex', r"""equal to reading A's;""", r"""equal to those of Section~\ref{sec:triple};""")
E('appA_numerics.tex', r"""
  Verdict: \emph{repair healthy}.""", r"""""")
E('appA_numerics.tex', r"""The mass terms allowed by reading A's \(J\) and \(\beta\) form two""",
  r"""The mass terms allowed by \((\Jp,\chim)\) form two""")
E('appA_numerics.tex', r"""lies outside the repaired menu""", r"""lies outside the \((\Jm,\gF)\) menu""")
E('appA_numerics.tex', r"""\(s_{\rm tot}=+1\) for reading A's own composition and
  \(-1\) for the repaired one.""", r"""\(s_{\rm tot}=+1\) for the composition \((\Jp,\chim)\) and
  \(-1\) for \((\Jm,\gF)\).""")
E('appA_numerics.tex', r"""colour-odd parts of reading A's menu coincide""",
  r"""colour-odd parts of the menu of \((\Jp,\chim)\) coincide""")
E('appA_numerics.tex', r"""\(p\!\!\!/\otimes1-1\otimes D_E\) (repaired) and
  \(p\!\!\!/\otimes1-1\otimes\chip D_E\) (reading A's own composition) hold to""",
  r"""\(p\!\!\!/\otimes1-1\otimes D_E\) for \((\Jm,\gF)\) and
  \(p\!\!\!/\otimes1-1\otimes\chip D_E\) for \((\Jp,\chim)\) hold to""")


# ---------------------------------------------------------------- 30 October 2026: spectral-action audit
# Correction K-2 of notes/spectral_action_audit_2026-10-30/NOTE.md: the Pfaffian of the same J-bilinear
# (Connes 2006; Chamseddine-Connes-Marcolli) already removes the doubling.
E('sec4_lorentzian.tex', r"""It keeps every term and removes the doubling
of the unrestricted Weyl Grassmann bilinear, which contains it.""", r"""It keeps every term and removes the doubling
of the unrestricted Weyl Grassmann bilinear, which contains it, as the
Pfaffian of the same \(J\)-bilinear also does \cite{Connes2006,CC2007}.""")
E('sec6_dirac.tex', r"""there; it removes the doubling of \eqref{eq:lagrangian}, and it is the
adopted prescription.""", r"""there; it removes the doubling of \eqref{eq:lagrangian}, as the Pfaffian
of the same \(J\)-bilinear also does \cite{Connes2006,CC2007}, and it is the
adopted prescription.""")


# ---------------------------------------------------------------- bibliography: (insert after key, bibitem)
# Copied from the restatement's submission draft, or verified on 22 Oct (tools/prior_art_bibitems.txt).
BIB = [
    ('CM', r'\bibitem{ConnesReality} A.~Connes, \emph{Noncommutative geometry and reality}, J.\ Math.\ Phys.\ 36 (1995) 6194.'),
    ('ConnesReality', r'\bibitem{Connes2006} A.~Connes, \emph{Noncommutative geometry and the standard model with neutrino mixing}, JHEP 11 (2006) 081, arXiv:hep-th/0608226.'),
    ('Connes2006', r'\bibitem{CCWhy} A.~H.~Chamseddine, A.~Connes, \emph{Why the Standard Model}, J.\ Geom.\ Phys.\ 58 (2008) 38, arXiv:0706.3688.'),
    ('CCWhy', r'\bibitem{Krajewski} T.~Krajewski, \emph{Classification of finite spectral triples}, J.\ Geom.\ Phys.\ 28 (1998) 1, \href{https://arxiv.org/abs/hep-th/9701081}{arXiv:hep-th/9701081}.'),
    ('Krajewski', r'\bibitem{PaschkeSitarz} M.~Paschke, A.~Sitarz, \emph{Discrete spectral triples and their symmetries}, J.\ Math.\ Phys.\ 39 (1998) 6191, \href{https://arxiv.org/abs/q-alg/9612029}{arXiv:q-alg/9612029}.'),
    ('CCvS2015', r'\bibitem{Aydemir} U.~Aydemir, D.~Minic, C.~Sun, T.~Takeuchi, \emph{Pati--Salam unification from noncommutative geometry and the TeV-scale \(W_R\) boson}, Int.\ J.\ Mod.\ Phys.\ A 31 (2016) 1550223, \href{https://arxiv.org/abs/1509.01606}{arXiv:1509.01606}.'),
    ('Barrett2007', r"\bibitem{DKL} F.~D'Andrea, M.~A.~Kurkov, F.~Lizzi, \emph{Wick rotation and fermion doubling in noncommutative geometry}, Phys.\ Rev.\ D 94 (2016) 025030, \href{https://arxiv.org/abs/1605.03231}{arXiv:1605.03231}."),
    ('DKL', r'\bibitem{DFLM} A.~Devastato, S.~Farnsworth, F.~Lizzi, P.~Martinetti, \emph{Lorentz signature and twisted spectral triples}, JHEP 03 (2018) 089, \href{https://arxiv.org/abs/1710.04965}{arXiv:1710.04965}.'),
    ('DFLM', r'\bibitem{MartinettiSingh} P.~Martinetti, D.~Singh, \emph{Lorentzian fermionic action by twisting Euclidean spectral triples}, J.\ Noncommut.\ Geom.\ 16 (2022) 513, \href{https://arxiv.org/abs/1907.02485}{arXiv:1907.02485}.'),
    ('MartinettiSingh', r'\bibitem{BochniakSitarz} A.~Bochniak, A.~Sitarz, \emph{Finite pseudo-Riemannian spectral triples and the standard model}, Phys.\ Rev.\ D 97 (2018) 115029, \href{https://arxiv.org/abs/1804.09482}{arXiv:1804.09482}.'),
    ('AustermannNoGo', r'\bibitem{ColemanMandula} S.~Coleman, J.~Mandula, \emph{All possible symmetries of the S matrix}, Phys.\ Rev.\ 159 (1967) 1251.'),
    ('ColemanMandula', r'\bibitem{JacobsonMattingly} T.~Jacobson, D.~Mattingly, \emph{Gravity with a dynamical preferred frame}, Phys.\ Rev.\ D 64 (2001) 024028, arXiv:gr-qc/0007031.'),
    ('JacobsonMattingly', r'\bibitem{GW170817} B.~P.~Abbott et al.\ (LIGO Scientific, Virgo, Fermi GBM and INTEGRAL Collaborations), \emph{Gravitational waves and gamma-rays from a binary neutron star merger: GW170817 and GRB 170817A}, Astrophys.\ J.\ Lett.\ 848 (2017) L13, arXiv:1710.05834.'),
    ('GW170817', r'\bibitem{OostMukohyamaWang} J.~Oost, S.~Mukohyama, A.~Wang, \emph{Constraints on Einstein-aether theory after GW170817}, Phys.\ Rev.\ D 97 (2018) 124023, arXiv:1802.04303.'),
    ('Cartan', r'\bibitem{BaezHuerta} J.~C.~Baez, J.~Huerta, \emph{The algebra of grand unified theories}, Bull.\ Amer.\ Math.\ Soc.\ 47 (2010) 483, \href{https://arxiv.org/abs/0904.1556}{arXiv:0904.1556}.'),
    ('Restatement', r'\bibitem{GaugeMetric} L.~McCurrach, \emph{Which metric on the space of metrics? One gauge principle, and what follows from it: the DeWitt parameter, the conformal sign, the canonical supermetric and the cosmological term}, in preparation.'),
]
