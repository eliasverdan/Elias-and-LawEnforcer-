"""Apply explicit manuscript revisions; historical calculation records are read-only."""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
P = ROOT / '../archive/papers/reading_A'
def read(name):
    return (ROOT/'results/manuscript_IX_before/paper_reading_A'/name).read_text(encoding='utf-8')
def write(name,s):
    (P/name).write_text(s,encoding='utf-8')
    print('UPDATED',name)
def replace(s,old,new):
    assert old in s, old[:150]
    return s.replace(old,new,1)

s=read('main.tex')
start=s.index(r'\newcommand{\InputInventory}')
end=s.index(r'\newcommand{\gF}',start)
s=s[:start]+r'''\newcommand{\InputInventory}{The geometric inputs are the almost-commutative
framework (direct-sum algebra, fluctuations and unimodularity), the framed
observer with helicity and orientation conventions, and the
Chamseddine--Connes form of \(D_F\). The spectral branch additionally
inputs families, Yukawa values, cutoff moments, two vacuum choices and a
Euclidean spacetime spectral action. The effective-action branch instead
chooses Einstein and gauge dynamics, positive scalar kinetic terms, the
new potential and its scales, three families, Yukawa and dimension-six
coefficients, and the stated renormalisation boundaries.}

\newcommand{\InputConventions}{The fermionic prescription is the unrestricted
Weyl Grassmann bilinear. Composite scalar restrictions, the shear-map
identification and its frame prescription are separate hypotheses; none
follows from the fluctuation dimensions.}

'''+s[end:]
# The original title has two literal TeX line-break backslashes.
a=s.index(r'\title{');b=s.index(r'\author{',a)
s=s[:a]+r'''\title{The finite geometry of the Lorentzian metric bundle:\\
reconstruction, a classical vacuum, and dynamical tests}
'''+s[b:]
s=replace(s,r'\date{September 2026 (draft)}',r'\date{18 September 2026 (integrated research draft)}')
a=s.index(r'\begin{abstract}');b=s.index(r'\end{abstract}',a)+len(r'\end{abstract}')
s=s[:a]+r'''\begin{abstract}
The Lorentzian metric fibre has DeWitt inertia \((6,4)\). Conditional on
reading A of the almost-commutative framework, its polarised Clifford
data reconstruct the finite spectral Pati--Salam representation. An
observer's Wick rotation and trace flip give the relevant polarisation;
an exact rank certificate proves local rigidity modulo scalings. A
framed observer supplies a compatible pure-spinor structure with the
Standard Model Lie algebra as stabiliser. Block and Grassmann-bilinear
proofs establish the stated algebra reduction, fluctuation space and
classical fermionic prescription. The volume-form coefficient is
protected for arbitrary finite matter blocks, but an exact split-Yukawa
counterexample limits the full operator identity.

The declared fundamental-scalar spectral potential has a rank-one saddle.
An independently chosen effective potential instead has a proved global
colour- and charge-preserving vacuum, with \(68\) positive scalar
directions and twelve gauge zeros. A positive deformation lifts the
extra doublet without changing that vacuum. An explicit three-singlet
construction accommodates light neutrino masses at a low breaking scale,
but lacks the proposed exact family protection in the full embedding.
Corrected vector matching rejects all \(77\) saved flavour candidates.
Restricted quantum calculations establish a finite Higgs--\(Z\)
correction, a neutral-pair cancellation, its splitting sensitivity and a
charged-fermion source for the relevant quartic. These are not a complete
pole-mass or quantum-vacuum calculation. A proposed shear-volume action
admits local flat solutions but leaves observer evolution undetermined
and has no regular zero-shear limit.

\InputInventory
\InputConventions
No gauge connection, family count, Higgs mass, viable full parameter
point, Lorentzian bosonic spectral action or cosmology is derived.
\end{abstract}
\clearpage'''+s[b:]
s=replace(s,r'\input{sec8_status}',r'''\input{sec9_dynamics}
\input{sec10_flavour}
\input{sec11_quantum}
\input{sec8_status}''')
s=replace(s,r'\input{appA_numerics}',r'''\input{appA_numerics}
\input{appB_dynamics}''')
s=replace(s,r'Phys.\ Lett.\ B (2026) 140447.',r'Phys.\ Lett.\ B 877 (2026) 140447, \href{https://doi.org/10.1016/j.physletb.2026.140447}{doi:10.1016/j.physletb.2026.140447}.')
bib=r'''\bibitem{Karimi} H.~Karimi Khozani, \emph{Symmetry Breaking and Proton Decay in Spectral Pati--Salam Model}, \href{https://arxiv.org/abs/1905.04533}{arXiv:1905.04533}.
\bibitem{GH} J.~F.~Gunion, H.~E.~Haber, \emph{The CP-conserving two-Higgs-doublet model: the approach to the decoupling limit}, \href{https://arxiv.org/abs/hep-ph/0207010}{arXiv:hep-ph/0207010}.
\bibitem{GL} W.~Grimus, L.~Lavoura, \emph{One-loop corrections to the seesaw mechanism in the multi-Higgs-doublet Standard Model}, \href{https://arxiv.org/abs/hep-ph/0207229}{arXiv:hep-ph/0207229}.
\bibitem{Becirevic} D.~Be\v cirevi\'c, O.~Sumensari, R.~Zukanovich Funchal, \emph{Lepton Flavor Violation in Exclusive \(b\to s\) Decays}, \href{https://arxiv.org/abs/1602.00881}{arXiv:1602.00881}.
\bibitem{Smirnov} A.~D.~Smirnov, \emph{Vector leptoquark mass limits and branching ratios of \(K_L^0,B^0,B_s\to\ell_i^+\ell_j^-\) decays with account of fermion mixing in leptoquark currents}, \href{https://arxiv.org/abs/1801.02895}{arXiv:1801.02895}.
\bibitem{JMS} E.~E.~Jenkins, A.~V.~Manohar, P.~Stoffer, \emph{Low-Energy Effective Field Theory below the Electroweak Scale: Anomalous Dimensions}, \href{https://arxiv.org/abs/1711.05270}{arXiv:1711.05270}.
\bibitem{Iguro} S.~Iguro et al., \emph{TeV-scale vector leptoquark from Pati--Salam unification with vectorlike families}, \href{https://arxiv.org/abs/2103.11889}{arXiv:2103.11889}.
\bibitem{E871} D.~Ambrose et al. (BNL E871), \emph{New Limit on Muon and Electron Lepton Number Violation from \(K_L^0\to\mu^\pm e^\mp\) Decay}, \href{https://arxiv.org/abs/hep-ex/9811038}{arXiv:hep-ex/9811038}.
\bibitem{Mouhot} C.~Mouhot, \emph{The Cauchy--Kovalevskaya Theorem}, lecture notes, Theorem 4.1 and noncharacteristic reduction, \href{https://cmouhot.wordpress.com/wp-content/uploads/1900/10/chapter-22.pdf}{chapter 22}.
\bibitem{Mimetic} A.~H.~Chamseddine, V.~Mukhanov, \emph{Mimetic Dark Matter}, \href{https://arxiv.org/abs/1308.5410}{arXiv:1308.5410}.
'''
s=replace(s,r'\end{thebibliography}',bib+r'\end{thebibliography}')
write('main.tex',s)

s=read('sec1_intro.tex')
s=replace(s,'What is new about the polarisation is','The polarisation statement proved here is')
s=replace(s,'and there is no Majorana mass anywhere.','and its one-family menu has no Majorana mass.')
s=replace(s,'the finite Dirac operators form the\nantisymmetric','the one-family finite Dirac operators form the\nantisymmetric')
s=replace(s,'the derived triple reproduces the boundary conditions of', 'the declared composite scenario reproduces the boundary conditions of')
s=replace(s,'and forces the Majorana scale an order of magnitude above', 'and, within that unprotected mass ansatz, requires a Majorana scale an order of magnitude above')
s=replace(s,r'\end{enumerate}',r'''\item (Section~\ref{sec:quanta}) Clifford degree protects the volume-form
coefficient for arbitrary finite matter blocks. Constant weak quantum
gives full exactness for the tested colour-universal blocks; a split-Yukawa
counterexample prevents extending that assertion generally.
\item (Section~\ref{sec:shear-dynamics}) The shear-map hypothesis has a local
analytic flat branch, but does not define predictive observer evolution
or a regular isotropic limit.
\item (Section~\ref{sec:dynamics}) A new independent scalar potential has
a proved global vacuum and positive physical scalar Hessian. A
nonnegative deformation decouples the extra doublet, and invariant
counting identifies the full polynomial scalar counterterm space.
\item (Sections~\ref{sec:flavour}--\ref{sec:quantum}) A constructive
low-scale neutrino texture is possible, but all saved flavour candidates
fail corrected matching. Restricted quantum corrections and the
family-charge obstruction specify what remains unresolved; no viable
complete quantum model is claimed.
\end{enumerate}''')
s=replace(s,'''The third vacuum choice is conditional on restoring the order-one axiom;
it is not selected dynamically.''','''In the spectral branch, the third vacuum choice is conditional on
restoring the order-one axiom; the declared trace potential does not
select it dynamically. The separate EFT selects its vacuum by a new
potential, as proved in Theorem~\\ref{thm:eft-vacuum}.''')
write('sec1_intro.tex',s)

s=read('sec7_spectral.tex')
s=replace(s,r'\section{Consequences of the spectral action}',r'\section{Conditional spectral-action scenarios}')
s=replace(s,r'''All numbers are conditional calculations of the derived triple, calibrated against
\cite{CCvS2013,CCvS2015}.''',r'''All numbers are conditional calculations under the chosen scalar and
Yukawa ansatz, calibrated against \cite{CCvS2013,CCvS2015}. They are
retained as tests of this spectral branch. The independent potential and
threshold spectrum of Section~\ref{sec:dynamics} define a different
branch; these running results cannot be transferred to it.''')
s=replace(s,"(eight percent high at one loop, inside the model's\nfreedom)","(eight percent high in the stated one-loop approximation)")
s=replace(s,'The one freedom the menu leaves is the','In this restricted top/neutrino ansatz the varied freedom is the')
s=replace(s,r'''The general scenario (fundamental \(H\)), with \(m_R\approx5\times
10^{10}\) GeV, is excluded by neutrino masses.''',r'''The earlier fundamental-\(H\) scenario with \(m_R\approx5\times
10^{10}\) GeV fails this unprotected, unified-Dirac seesaw estimate.
This is not an exclusion of every fundamental-\(H\) flavour texture:
Proposition~\ref{prop:seesaw-fit} constructs a low-scale counterexample
to a universal high-scale inference, without imposing these spectral
boundary conditions.''')
s=replace(s,r'and in \(H\), a rank-sixteen'+'\ncolour-breaking direction', 'and in the full particle/antiparticle Majorana block, a rank-sixteen\ncolour-breaking direction (rank eight for the symmetric matrix \\(H\\))')
s=replace(s,'''The
charge-preserving vacuum is therefore not selected by the spectral action of
the derived triple; it has to be imposed through the order-one axiom, and
the Majorana line joins the structures that need a selection principle
outside the potential.''',r'''For these tested matrices, the declared spectral potential therefore
fails to select the charge-preserving Majorana line. Selecting it through
the order-one axiom is a kinematic prescription, not an energy-minimum
argument. Proposition~\ref{prop:spectral-saddle} gives an additional exact
negative result for the one-family fundamental-\(H\) potential.
Theorem~\ref{thm:eft-vacuum} obtains a stable vacuum only after explicitly
changing the potential.''')
write('sec7_spectral.tex',s)

s=read('appA_numerics.tex')
s=replace(s,'The scripts are\n', 'The scripts\n')
write('appA_numerics.tex',s)

print('INTEGRATION_EDIT_PASS')
