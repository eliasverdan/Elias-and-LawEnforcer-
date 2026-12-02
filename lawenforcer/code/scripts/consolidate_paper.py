"""Reproducible editorial consolidation; never modifies old result evidence."""
from pathlib import Path
import json, re
P=Path("../../archive/papers/reading_A")
backup=Path("../results/consolidation_original_sources")
backup.mkdir(exist_ok=True)
changes=[]
def edit(name,fn):
    p=P/name; s=p.read_text(encoding="utf-8-sig")
    b=backup/name
    if not b.exists(): b.write_text(s,encoding="utf-8")
    new=fn(s)
    if new!=s:
        p.write_text(new,encoding="utf-8")
        changes.append(name); print("EDIT",name)
def sub(s,a,b):
    if a not in s: raise ValueError("Missing expected text: "+a[:140])
    return s.replace(a,b)
inventory=r"""The inputs are the almost-commutative framework (including the direct-sum
algebra prescription, fluctuation principle and unimodularity), the framed
observer with the stated helicity and orientation conventions, the
Chamseddine--Connes form of \(D_F\), the number of families, the Yukawa
values, the cutoff moments, two of the three vacuum choices, and the
Euclidean spectral action on spacetime."""
def main(s):
    start=s.index(r"\begin{abstract}"); end=s.index(r"\end{abstract}",start)
    abstract=r"""\begin{abstract}
The tangent fibre \(V=\Sym^2(T^*X)\) of the Lorentzian metric bundle
carries the DeWitt form of inertia \((6,4)\). Within reading A of the
almost-commutative framework, its polarised Clifford data reconstruct the
finite Hilbert space, grading, real structure and block algebras of the
spectral Pati--Salam model. The direct-sum prescription and the
Chamseddine--Connes form of the finite Dirac operator remain assumptions.
At \(\lambda=-1/2\), an observer's coordinate Wick rotation followed by
the Gibbons--Hawking--Perry trace flip gives a polarisation with
Pati--Salam stabiliser. A numerical rank certificate supports local
rigidity modulo scalings; global uniqueness is not proved. A framed
observer, with fixed helicity and orientation conventions, supplies a
compatible complex structure whose pure-spinor vector has the Standard
Model Lie algebra as stabiliser. We classify the finite Lorentzian
readings and identify the symmetric one-family Dirac menu in reading A.
The fibre also supplies the Clifford data of the two-sided volume
identity. Numerical certificates for the specified one-family blocks
support an unchanged volume-form coefficient and exactness when the weak
quantum is constant; the general matter identity is not proved here.
The gravitational and matter quadratic forms have complementary signs
on the fibre, a representation-level observation rather than a count of
propagating gravitons. We distinguish analytic arguments, numerical
certificates and interpretations. The tested tree potentials prefer a
charged Majorana slot throughout the reported scan; this is not a
theorem for every seesaw-compatible matrix.
"""+inventory+r"""
No gauge connection, family count, viable Higgs mass or Lorentzian bosonic
spectral action is derived.
"""
    s=s[:start]+abstract+s[end:]
    s=s.replace(r"\newcommand{\gF}",r"\newcommand{\InputInventory}{"+inventory+"}\n\n"+r"\newcommand{\gF}",1)
    return s
edit("main.tex",main)
def intro(s):
    s=sub(s,r"holds only at \(\lambda=-1/2\); conversely (Proposition~\ref{prop:unique}) no"+ "\n"+r"other Euclideanisation datum gives a polarisation.",r"""holds only at \(\lambda=-1/2\) within the negative-trace branch;
Proposition~\ref{prop:unique} gives fixed-metric uniqueness on the
rotation-invariant subfamily and a numerical certificate of local rigidity,
not global uniqueness.""")
    s=sub(s,"The claim of this paper is that they are determined by the\nfibre of \\(Y\\).","The reconstruction is conditional on the input inventory below; the fibre\nsupplies the Clifford data, not the framework or all of its dynamical choices.")
    s=s.replace("so that the Higgs bidoublet is literally the action","so that the Higgs bidoublet is represented by the action")
    s=s.replace("the datum that selects the Standard Model is\ninternal.","a framed observer with additional helicity conventions is compatible with\nthis obstruction (Proposition~\\ref{prop:framed}).")
    s=sub(s,"lists the numerical certificates (scripts and printed numbers) on which the\nfinite-dimensional statements rest; all are exact-arithmetic identities\nverified to \\(10^{-8}\\) or better on explicit \\(32\\times32\\) and\n\\(128\\times128\\) matrices.","lists the numerical certificates with script names and printed values.\nThese are floating-point checks, with individual tolerances recorded there;\nthey do not turn sampled identities into analytic proofs.")
    s += "\n\\subsection{Complete input inventory}\\label{sec:inputs}\n\\InputInventory\n\nThe third vacuum choice is conditional on restoring the order-one axiom;\nit is not selected dynamically. The gauge connection is supplied through\nthe framework's inner fluctuations. The naturality bound, Gate~538 and the\ncharged-graviton obstruction are not removed.\n"
    return s
edit("sec1_intro.tex",intro)
def fibre(s):
    s=sub(s,"shears \\(h_{ij}\\) \\((i<j)\\) and the three traceless diagonal spatial modes,","shears \\(h_{ij}\\) \\((i<j)\\), two traceless diagonal spatial modes and one\nlapse-like mode,")
    s=sub(s,r"""For \(\lambda\neq-1/2\) the eigenvalues
of \(G_\delta\) on the plane are not \(\pm1\), \(|G_\delta|\neq1\) there, and
\(G_\eta^{-1}|G_\delta|\) does not square to one (Appendix~\ref{app:num},
A.10).""",r"""For \(\lambda<-1/4\), the determinant of
\(R=G_\eta^{-1}|G_\delta|\) on this plane is \(-1\), and direct
two-by-two algebra gives
\[
\tr R=-\frac{6\lambda(1+2\lambda)}{1+4\lambda}.
\]
By Cayley--Hamilton, \(R^2=1\) iff \(\tr R=0\), which in this branch
requires \(\lambda=-1/2\). Appendix~\ref{app:num}, A.10 checks this identity.""")
    s=s.replace("[Uniqueness of the Euclideanisation]","[Restricted uniqueness and numerical local rigidity]")
    s=sub(s,r"\item among the \(\SO(3)_n\)-invariant data",r"\item at fixed \(\delta'=\delta_n\), among the \(\SO(3)_n\)-invariant flips")
    s=sub(s,r"""\item in a neighbourhood of the observer datum, the data for which
\(G_\eta^{-1}Q\) is a multiple of a polarisation form exactly the
three-parameter observer family.""",r"""\item the numerical Jacobian of the defect map at the observer datum
has rank fifteen and kernel dimension five. The expected kernel consists
of three boosts and two scalings. Modulo the scalings, this supports
local rigidity to the observer family; an exact-rank proof is still needed.""")
    s=s.replace(r"\begin{proof}"+ "\n(i) On the plane",r"\noindent\emph{Analytic argument for (i); numerical evidence for (ii).}"+"\n(i) On the plane")
    s=sub(s,"zero set near the datum is therefore the observer family.  Random data away\nfrom the family give \\(\\|R^2-\\mu\\|\\) of order one (A.11).\n\\end{proof}","computed tangent kernel has no additional directions. An exact rank certificate,\ntogether with the known smooth five-dimensional solution family and the\nimplicit-function theorem, would establish the local claim modulo scalings.\nRandom samples away from that family are evidence only (A.11).")
    s=sub(s,r"""Propositions~\ref{prop:euclid} and~\ref{prop:unique} together fix the Cartan
datum up to the choice of observer.  The twenty-one non-observer directions
of the space of polarisations are polarisations that no Wick rotation and no
convergent Euclidean contour produce.""",r"""Proposition~\ref{prop:euclid} identifies the observer family of Cartan
data. Proposition~\ref{prop:unique} supports its local rigidity numerically.
It does not exclude disconnected non-observer solutions globally.""")
    s=s.replace("exactly two Clifford-compatible real structures up to\nsign:","two Clifford-compatible antiunitary classes up to unit complex phase:")
    s=s.replace(r"\begin{proof}"+ "\nExhaustive search over products of gammas",r"\begin{proof}"+"\nFor either fixed Clifford sign, the quotient of two antiunitary intertwiners\ncommutes with the irreducible complex Clifford representation, hence is a\nscalar by Schur's lemma. Unit phases give equivalent representatives.\nExistence and the displayed signs are checked by products of gammas")
    return s
edit("sec2_fibre.tex",fibre)
def triple(s):
    s=s.replace("is the even Clifford algebra of the polarised fibre.  This is the algebra of\n","is the direct sum of the two block-even Clifford algebras, not the full\neven Clifford algebra of the ten-dimensional fibre. This is the algebra of\n")
    s=s.replace("here it is not chosen.","the block algebras are determined, while taking their direct sum is a framework input.")
    s=s.replace(r"\begin{proposition}[Order zero]",r"\begin{proposition}[Order zero for the stated support assignments]")
    s=s.replace(r"With \(J=\Jp\), the order-zero condition",r"Among the three displayed candidate support assignments, with \(J=\Jp\), the order-zero condition")
    start=s.index("Derived from the fibre and the polarisation:")
    s=s[:start]+r"""Conditional on the stated framework, support assignments and Dirac form,
the preceding certificates identify the finite data and Higgs content.
The full input inventory is the same at every stage:
\InputInventory
See Section~\ref{sec:inputs}; the direct-sum prescription is stronger than
almost-commutativity alone, and the order-zero test compares the displayed
assignments rather than classifying all possible representations.
"""
    return s
edit("sec3_triple.tex",triple)
def lor(s):
    s=s.replace("the physical fermion is a\nMajorana--Weyl spinor \\(J\\Psi=\\Psi\\) of the total space and only the\nsesquilinear form remains;","only in the \\((2,2)\\) reading is the physical fermion a\nMajorana--Weyl spinor \\(J\\Psi=\\Psi\\). In \\((2,6)\\), the total \\(J^2=-1\\)\nprecludes a nonzero \\(J\\)-fixed spinor;")
    s=s.replace("the sesquilinear form with \\(\\Psi=(1+J)\\Psi_p\\) gives in every reading\nthe kinetic term and the Dirac masses in", "the particle contribution contains in every reading\nthe kinetic term and the Dirac masses in")
    s=s.replace(r"\item the Lorentz-scalar mass channels",r"""The full particle--antiparticle sum retains these terms only in the
definite readings; the cancellation in Theorem~\ref{thm:physical}(b)
must still be applied.
\item the Lorentz-scalar mass channels""")
    s=s.replace("passage between them involves no choice.","fundamental symmetry supplies the following canonical bijection of menus.\nThis does not by itself identify the independently chosen Yukawa coefficients\nof two operators used in different calculations.")
    s=s.replace("The Euclidean finite Dirac operator is thus", "For a specified Lorentzian operator, its Hermitian partner is")
    s=s.replace("The Wick rotation of the bosonic sector reduces to the\nuse of the Euclidean spectral action on spacetime.","This finite-menu statement supplies no Wick rotation of the interacting\nspacetime bosonic action; that Euclidean action remains an input.")
    return s
edit("sec4_lorentzian.tex",lor)
def sm(s):
    s=s.replace(r"\subsection{No spacetime datum supplies \(J\)}",r"\subsection{Obstructions for unframed spacetime data}")
    s=s.replace("Hence the datum that selects the Standard Model inside Pati--Salam is\ninternal.","These unframed data do not select the Standard Model inside Pati--Salam.\nThe framed construction below adds helicity and orientation conventions.")
    s=s.replace(r"\((\bar{\mathbf4},\mathbf1,"+"\n"+r"\mathbf2)\)",r"\((\mathbf4,\mathbf1,\mathbf2_R)\)")
    s=s.replace("that agrees with \\(T_{3R}\\) on the plane of the\nlongitudinal shift and the conformal mode and is opposite on the transverse\nplane","that is opposite to \\(T_{3R}\\) on the plane of the\nlongitudinal shift and the conformal mode and agrees on the transverse\nplane")
    start=s.index(r"\item With \(T_{3R}"); end=s.index(r"\end{enumerate}",start)
    s=s[:start]+r"""\item The certified matrix dictionary is
\(L_u|_{V_+}=J_u|_{V_+}+C\), with \(C\) commuting with \(J_u\) and
complex-traceless, of complex weights \((1,0,-1)\);
\(L_u|_{V_-}=T_{3L}+T_{3R}\), where \(T_{3R}=J_u|_{V_-}/2\) and
\(T_{3L}\) has the opposite action on the longitudinal--conformal plane
and the same action on the transverse plane. Thus the transverse shifts
have weights \(\pm1\) and the longitudinal shift and conformal mode
span the neutral plane. The previous identification of the entire
rotation with \(Q+\tfrac12(B-L)+C\) is withdrawn: the test generator
\((2/3)J_u|_{V_+}\) was used with inconsistent \(B-L\) and hypercharge
normalisations. Physical hypercharge is defined by
Theorem~\ref{thm:sm}, not by relabelling this test generator.
"""+s[end:]
    s=s.replace("none canonical.","none selected by invariance alone.")
    s=s.replace("no Lorentz-covariant\ndatum supplies the complex structure; a frame does","the unframed stabilisers listed there do not supply the complex structure;\na frame with the stated conventions does")
    return s
edit("sec5_sm.tex",sm)
def dirac(s):
    s=s.replace("This is exactly the\nrenormalisable", "For one family this matches the\nsymmetric")
    s=sub(s,"For the symmetric channels the family matrices are then\nsymmetric (the Dirac blocks carry", "For symmetric spinor channels the corresponding family coefficients are\nsymmetric. A general enlarged menu also permits antisymmetric spinor\nchannels paired with antisymmetric family coefficients; exclusion of these\nrequires a further Yukawa-sector restriction. In the specified\nChamseddine--Connes ansatz, Dirac blocks carry")
    s=s.replace("the Majorana blocks carry symmetric matrices).","the Majorana blocks carry symmetric matrices.")
    s=s.replace("but restricted to the channels\n\\(\\mathbf{10}\\oplus\\mathbf{126}\\) with quark--lepton unification at the\n\\(\\mathbf{10}\\) level and no \\(\\mathbf{120}\\).","with the one-family symmetric channels\n\\(\\mathbf{10}\\oplus\\mathbf{126}\\) and quark--lepton unification at the\n\\(\\mathbf{10}\\) level. Their exclusive use for several families is an ansatz,\nnot a consequence of the one-family menu.")
    s=s.replace("Section~\\ref{sec:higgs}, with", "Section~\\ref{sec:higgs}, interpreted here in the Lorentzian menu via\n\\(D_L=\\chim D_E\\) as in Proposition~\\ref{prop:wick}, with")
    return s
edit("sec6_dirac.tex",dirac)
def spectral(s):
    s=s.replace("Everything in this section is a one-loop, one-family (top and\nneutrino dominance) analysis","The running-coupling results below use a one-loop, top-and-neutrino-dominance\nanalysis; the explicitly labelled alignment scan includes three families.\nAll numbers are conditional calculations")
    s=s.replace(r"gives the up-type doublet a mass \(2g_U^2w^2\)",r"gives the up-type doublet a mass-squared \(2g_U^2w^2\)")
    s=s.replace(r"certified to"+ "\n"+r"\(10^{-14}\) with three families",r"checked with fit residuals up to \(1.1\times10^{-9}\) in the three-family scan")
    s=s.replace("Every Majorana matrix compatible with the observed neutrino masses through\nthe seesaw is dominated by the third family, for which", "The seesaw matrices constructed with the fixed Yukawa choices in this scan\nare dominated by the third family, for which")
    s=s.replace("for twelve such matrices (both orderings", "for twelve such matrices per Yukawa configuration (both orderings")
    s=s.replace("the tree\nminimum is the charged slot in all \\(68\\) cases.","the tree\nminimum is the charged slot in all \\(68\\) cases. This finite scan is not a\nuniversal theorem over seesaw-compatible Yukawa and Majorana matrices.")
    s=s.replace("curvature to \\(10^{-7}\\)",r"curvature with maximum ratio error \(1.156\times10^{-7}\)")
    return s
edit("sec7_spectral.tex",spectral)
def quanta(s):
    s=s.replace("In four dimensions \\(C_+=M_2(\\HH)\\)", "In the represented Clifford algebras in four dimensions \\(C_+=M_2(\\HH)\\)")
    s=s.replace(r"\begin{proposition}[Clifford data]",r"\begin{proposition}[Clifford data; numerical identity certificate]")
    s=s.replace(r"\begin{proposition}[Matter]",r"\begin{proposition}[Matter: numerical certificate for the specified blocks]")
    s=s.replace(r"""contributes instead the axial vector""",r"""contributes at first order the axial vector""")
    s=s.replace(r"""\tfrac1{12}(\partial_\mu Y'\!\cdot\!\partial_\sigma Y')\,\partial^\mu
(d\!\cdot\! y)\), which vanishes where \(y=\pm\hat d\).""",r"""\tfrac1{12}(\partial_\mu Y'\!\cdot\!\partial_\sigma Y')\,\partial^\mu
(d\!\cdot\! y)\). A nonzero third-order axial term is also observed
(A.12); the displayed formula is not its full correction. At the tested
poles both odd-order terms vanish.""")
    s=s.replace(r"\begin{proof}"+ "\nDirect computation",r"\noindent\emph{Numerical evidence.}"+"\nDirect computation")
    s=s.replace(r"\end{proof}","")
    s=s.replace(r"\(4\times10^{-15}\)",r"\(5\times10^{-15}\)")
    s=s.replace("The vector \\(k=", "For a spacetime-independent twisted Yukawa vector \\(d_2\\), the vector \\(k=")
    s=s.replace("form: it is divergence-free", "three-form. Its Hodge-dual current is divergence-free")
    s=s.replace("three-cycle.\n\\end{corollary}",r"""three-cycle.
\end{corollary}
\begin{proof}
Cartan's formula gives \(d\iota_k\Omega=\mathcal L_k\Omega-\iota_kd\Omega=0\),
since a sphere rotation preserves its volume form. The vanishing of
\(H^3(S^4)\) gives a global primitive; pullback commutes with \(d\).
For spacetime-dependent \(d_2\), extra derivatives occur and this conclusion
does not follow without further terms.
\end{proof}""")
    s=s.replace("The volume quantisation therefore survives the Standard Model's mass terms\nin its volume-form part exactly;", "For the specified one-family blocks, the numerical evidence supports an\nunchanged volume-form coefficient;")
    s=s.replace("We note, with the authors, that a quantised volume\nmakes the cosmological constant an integration constant.","The independent-map constrained action in \\cite{CCMprl}, equations\n(11)--(13), yields a cosmological constant as an integration constant.\nThis does not automatically extend to a map built from the metric or its shear.")
    return s
edit("sec7b_quanta.tex",quanta)
def join(s):
    s=s.replace("and vacuum\ncosmology is geodesic motion in it.","while cosmological reductions also contain constraints and, in general,\nspatial-curvature potentials.")
    s=s.replace("have healthy kinetic terms\nand the four negative ones are ghost-like.","have positive coefficients\nand the four negative ones negative coefficients in this gauge-fixed form.\nThese are not physical graviton degrees of freedom: gauge constraints\nmust still be imposed.")
    s=s.replace("assigns each direction to the sector in which it is healthy, colour to the\ngravitational half of the fibre and weak isospin to the Higgs half.","matches the positive blocks of these two quadratic forms. Calling them\nthe gravitational and Higgs halves is an interpretation of these signs.")
    s=s.replace(r"\begin{proof}"+ "\nChristoffel symbols",r"\noindent\emph{Numerical evidence and analytic route.}"+"\nChristoffel symbols")
    s=s.replace("symmetric-space algebra with the tangent space.\n\\end{proof}","symmetric-space algebra with the tangent space. An explicit symmetric-space\ncurvature derivation would replace this numerical certificate.")
    s=s.replace("a shear or the\nlapse-like mode paired with a shift gives a boost","a shear or the\nlapse-like mode paired with a shift gives a boost or zero")
    s=s.replace("is the unit shear direction of the observer.","can be hypothesised to equal the unit shear direction of the observer.\nThe finite geometry supplies its target sphere, not this identification;\na local trivialization is additionally needed to compare shears at different points.")
    start=s.index(r"\begin{remark}"); s=s[:start]+r"""\begin{remark}
In reading A the Higgs is an independent fibre-valued field. Opposite
quadratic signs support this distinction within the adopted actions; they
do not prove a general impossibility theorem for metric-origin scalar
models. The fibre curvature gives a canonical Lorentz-holonomy action,
not a derivation of a gauge connection or an exhaustive classification of
possible couplings. A constraint identifying the colour map with normalized
shear remains a hypothesis and is not inserted into the action here.
\end{remark}
"""
    return s
edit("sec7c_join.tex",join)
def status(s):
    s=s.replace(r"\subsection{Derived}",r"\subsection{Conditional results and certificates}")
    s=s.replace("Given the almost-commutative framework and an observer, whose", "Given the full inventory in Section~\\ref{sec:inputs}, including the framed\nobserver and the chosen Dirac form, the construction yields the following\nanalytic or numerically certified statements. The observer's")
    s=s.replace(r"""\((6,4)\) DeWitt fibre (Propositions~\ref{prop:euclid} and~\ref{prop:unique}): the finite""",r"""\((6,4)\) DeWitt fibre (Proposition~\ref{prop:euclid}); local rigidity has
only the numerical support of Proposition~\ref{prop:unique}. The finite""")
    s=s.replace("as the even Clifford algebra of the\npolarised fibre", "as the prescribed direct sum of its block-even\nClifford algebras")
    s=s.replace("from any\nLorentz-covariant datum at a point","from the unframed spacetime data listed in Proposition~\\ref{prop:obstruction}")
    s=s.replace("the exactness of its volume form with the Standard\nModel's mass terms","numerical exactness of its volume-form coefficient for the tested\none-family mass blocks")
    start=s.index("The framework (the fluctuation principle;"); end=s.index("In reading A the gauge fields",start)
    s=s[:start]+"\\InputInventory\nThe third vacuum choice is imposed through restoration of the order-one axiom,\nnot through a successful dynamical minimization. Proposition~\\ref{prop:wick}\nidentifies the finite menus, not a Lorentzian bosonic spectral action.\n"+s[end:]
    s=s.replace("for every Majorana matrix compatible with the observed neutrino masses","in every case of the stated scan with fixed Yukawa choices")
    start=s.index("The fourteen-dimensional reading"); end=s.index(r"\subsection{Statements",start)
    s=s[:start]+r"""The one-family fourteen-dimensional reading \((2,2)\) has no Majorana
singlet and no direct fibre-vector menu. Extrapolating this obstruction
to several families requires a separate analysis: antisymmetric family
coefficients can change the available total channels. No universal
multi-family no-go theorem is claimed here.

"""+s[end:]
    s=s.replace("Neutrinos are Majorana, so neutrinoless double beta decay exists.","The adopted nonzero Majorana sector permits lepton-number violation;\nno observable neutrinoless-double-beta-decay rate is derived.")
    s=s.replace("The fermion masses and mixings must be fitted by", "Under the additional multi-family symmetric-channel ansatz, fermion\nmasses and mixings are to be fitted by")
    s=s.replace("here derived rather than chosen.","here conditionally reconstructed from the fibre and the stated inputs.")
    s += "\nThe Lorentzian Connes--Lott scalar spectrum remains a negative result:\nin the tested model its scalar masses track the fermion masses\n(\\texttt{cl\\_three\\_families.py}, existing certificate\n\\texttt{cl3\\_output.txt}); no repair is established here.\n"
    return s
edit("sec8_status.tex",status)
# Appendix corrections use the unfiltered printed outputs, not rounded prose in the old notes.
def appendix(s):
    s=s.replace("A.11 Uniqueness of the Euclideanisation","A.11 Numerical local rigidity of the Euclideanisation")
    s=s.replace(r"\(1.6\times10^{-10}\) (five)",r"five near-zero values with maximum \(1.636\times10^{-10}\)")
    s=s.replace(r"\(1.5\times10^{-15}\).  Kontsevich",r"\(\le1.6\times10^{-15}\).  Kontsevich")
    s=s.replace(r"\(\le1.3\times10^{-15}\)",r"\(\le1.34\times10^{-15}\)")
    s=s.replace(r"\(\le7\times10^{-16}\)",r"\(\le7.3\times10^{-16}\)")
    s=s.replace(r"\(\le2\times10^{-15}\)",r"\(\le2.6\times10^{-15}\)")
    s=s.replace(r"\(4\times10^{-15}\) (the",r"\(4.69\times10^{-15}\) for the single-candidate fit (the")
    s=s.replace(r"\(6\times10^{-16}\), the pure",r"\(6.2\times10^{-16}\), the pure")
    s=s.replace(r"\(\le8\times10^{-17}\)",r"vector coefficients \(\le8.0\times10^{-17}\), all Clifford coefficients \(\le3.1\times10^{-16}\)")
    s=s.replace(r"\(8\times10^{-16}\).  Reading-A",r"\(8.03\times10^{-16}\).  Reading-A")
    s=s.replace(r"\(2\times10^{-15}\)."+ "\n"+r"\item[A.13",r"\(2.3\times10^{-15}\)."+ "\n"+r"\item[A.13")
    s=s.replace(r"\gF+0.028\,i\Gamma_9\gF\) (residuals \(2\times10^{-15}\))",r"\gF+0.028\,i\Gamma_9\gF\) (rounded coefficients; full-precision fit residuals \(1.5\times10^{-15}\) and \(2.4\times10^{-15}\), Euclidean image up to \(2.5\times10^{-15}\))")
    s=s.replace(r"\(V=a+b\sin^2\theta\) with fit residual \(\le10^{-14}\)",r"\(V=a+b\sin^2\theta\) with maximum printed fit residual \(1.1\times10^{-9}\) (reversed hierarchy, unified; split \(6.0\times10^{-10}\))")
    s=s.replace("for all four\norderings of the trace", "for the four\norderings in the displayed formula checks")
    s=s.replace("for all twelve;", "for all twelve seesaw cases per configuration;")
    s=s.replace(r"(ratio",r"(ratio")
    s=s.replace(r"eigenvalues"+ "\n"+r"\((\pm1,0,0,\mp1)i\)",r"real-representation eigenvalues"+ "\n"+r"\(i(-1,-1,0,0,1,1)\)")
    s=s.replace(r"\(5\times10^{-14}\)",r"\(5.3\times10^{-14}\)")
    s=s.replace("Dictionary:\n", "Matrix dictionary (the test symbol \\(T_{B-L}=(2/3)J_+\\) here is\nnot a calibrated physical charge):\n")
    s=s.replace(r"charges \((-1,0,0,1)\) on \(V_-\) and \(\pm2/3\) on \(V_+\)",r"test-generator weights \((-1,0,0,1)\) on \(V_-\) and \(\pm2/3\) on \(V_+\)")
    s=s.replace(r"other entries \(10^{-8}\)",r"complementary entries up to \(2.0\times10^{-8}\) relative at \(w=1\); the printed comparison to \(4g_U^2w^2/16\) fails by a factor \(16\), as corrected in the note")
    s=s.replace(r"ratio \(1.0000001\)",r"ratio \(1.0000001156\)")
    s=s.replace(r"\(1.00000003\)",r"\(1.0000000261\)")
    s=s.replace(r"residual \(5\times10^{-9}\)",r"residual \(5.2\times10^{-9}\)")
    s=s.replace(r"and \(4\times10^{-9}\)",r"and \(4.1\times10^{-9}\)")
    s=s.replace("classification shear--shear and shift--shift rotation, shear--shift and\nlapse--shift boost", "classification shear--shear rotation or zero, shift--shift rotation,\nshear--shift boost or zero, lapse--shift boost")
    s=s.replace(r"\(\chip\): \(-32G\) (both exact).",r"\(\chip\): \(-32G\). The untwisted identities print True; for the twisted sector the old output rejects \(+32\delta\), while the corrected \(-32G\) identity follows algebraically by anticommuting \(\gF\) and is reported in the note.")
    return s
edit("appA_numerics.tex",appendix)
Path("../results/consolidation_edits.json").write_text(json.dumps(changes,indent=2))
print("Edited source count",len(changes))

