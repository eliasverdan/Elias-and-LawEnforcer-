"""Assemble S8.tex from tools/S8_src.tex and big_paper/big.tex.

%%PREAMBLE%%       -> BIG preamble (lines 1 to the line before \\title), minus the pdf metadata block
%%BIG a-b%%        -> big.tex lines a..b verbatim
%%BIBLIOGRAPHY%%   -> bibitems for every cited key, in order of first citation: from big.tex where present,
                      otherwise from NEW_BIB below (checked against the literature report LITERATURE_WN.txt)
Run: py -3.11 tools/assemble.py   (from the S8 folder)
"""
import re, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
S8 = HERE.parent
BIG = (S8.parent.parent / "papers/BIG_complete_construction/big.tex").read_text(encoding='utf-8').split('\n')
src = (HERE / 'S8_src.tex').read_text(encoding='utf-8')

title_line = next(i for i, l in enumerate(BIG) if l.startswith('\\title{'))
pre = '\n'.join(BIG[:title_line])
pre = re.sub(r'\\hypersetup\{colorlinks.*?pdfauthor=\{L\. McCurrach\}\}', r'\\hypersetup{colorlinks=true,linkcolor=linkblue,citecolor=linkblue,\n  urlcolor=linkblue,bookmarksnumbered=true}', pre, flags=re.S)
src = src.replace('%%PREAMBLE%%', pre)

def big_block(m):
    a, b = int(m.group(1)), int(m.group(2))
    return '\n'.join(BIG[a - 1:b])
src = re.sub(r'%%BIG (\d+)-(\d+)%%', big_block, src)

# references into parts of BIG that S8 does not reproduce (numbers from big.aux, 17 Nov 2026)
REF_FIX = [
 # second referee (17 Nov): self-contained signature statement; conjugacy of the half-spin modules is standard
 ('quaternionic structure~\\cite{LawsonMichelsohn1989}, and the map \\(J_+\\) of Proposition~\\ref{prop:real}, which commutes\nwith every \\(\\Gamma(v)\\) and anticommutes with \\(\\gF\\), exchanges them~\\cite{Record}.',
  'quaternionic structure and are conjugate to each other~\\cite{LawsonMichelsohn1989}; an explicit antilinear\nintertwiner is the map \\(J_+\\) of~\\cite[Prop.~6.5]{Big}.'),
 ('the\nother fixes a vector, and its spinors are vector-like~\\cite{Record}.',
  'the\nother is the sum of the realified \\(\\mathbf3\\), the adjoint of \\(\\su(2)\\) and a trivial line. Since \\(Y\\) commutes\n'
  'with \\(\\su(3)\\oplus\\su(2)\\), it preserves that line and so annihilates it. Then \\(\\mathfrak g_{\\mathrm{SM}}\\) lies in\n'
  'the orthogonal algebra of the complement, of dimension nine, on which a half-spin module of \\(\\so(10,\\C)\\) restricts\n'
  'to the spin module of \\(\\so(9,\\C)\\), which is self-dual. So the net content is zero. In particular a form of\n'
  'signature \\((9,1)\\), \\((8,2)\\), \\((7,3)\\) or \\((5,5)\\), which does not split as \\(6+4\\), carries no net chirality.\n'
  'That the \\(6+4\\) embedding gives exactly one family with the stated \\(Y\\) is computed in~\\cite{Record}.'),
 ('(Proposition~\\ref{prop:real})', '(\\cite[Prop.~6.5]{Big})'),
 ('the gauge fields do not live on the fibre (Section~\\ref{sec:gauge})', 'the gauge fields do not live on the fibre (Section~\\ref{sec:scope})'),
 ('(Test~TT, Appendix~\\ref{app:tests})', '(a pre-registered test in the record~\\cite{Record})'),
 # external reviewer (17 Nov): the character computation of the net-chirality lemma in detail
 ('Only the hypercharge was used, so this holds for\nevery embedding.\n\\end{proof}',
  'Only the hypercharge was used, so this holds for\nevery embedding.\n\\end{proof}\n\n'
  'In detail, the weights of \\(Y\\) on the spin module are \\(\\tfrac12\\sum_j\\varepsilon_jw_j\\) with\n'
  '\\(\\varepsilon_j=\\pm1\\), and \\(S^\\pm\\) take those with an even or an odd number of minus signs, so\n'
  '\\(\\chi_{S^+}-\\chi_{S^-}=\\prod_j\\bigl(e^{iyw_j/2}-e^{-iyw_j/2}\\bigr)\\), which is the left side. On the right,\n'
  '\\(S^-\\cong\\overline{S^+}\\) and \\(R\\cong\\bar R\\), so the contributions of \\(R\\) cancel and\n'
  '\\[\n\\chi_F(y)-\\chi_{\\bar F}(y)=2i\\sum_{\\mu\\in F}\\sin(yY_\\mu)\n'
  '=2i\\sum_{r\\ge0}\\frac{(-1)^r\\,y^{2r+1}}{(2r+1)!}\\,\\tr_FY^{2r+1}.\n\\]\n'
  'With the hypercharges \\(\\tfrac16\\) (six states), \\(-\\tfrac12\\) (two), \\(\\tfrac13\\) (three), \\(-\\tfrac23\\)\n'
  '(three), \\(1\\) and \\(0\\) of Proposition~\\ref{prop:hypercharge},\n'
  '\\begin{align*}\n'
  '\\tr_FY&=1-1+1-2+1=0,\\\\\n'
  '\\tr_FY^3&=\\tfrac1{36}-\\tfrac14+\\tfrac19-\\tfrac89+1=0,\\\\\n'
  '\\tr_FY^5&=\\tfrac1{1296}-\\tfrac1{16}+\\tfrac1{81}-\\tfrac{32}{81}+1=5/9.\n'
  '\\end{align*}\n'
  'So the right side vanishes to order exactly five at \\(y=0\\). The left side is \\(y^m\\prod_jiw_j\\) to leading order\n'
  'if every \\(w_j\\ne0\\), and vanishes identically otherwise. Hence \\(m=5\\). Which of \\(S^\\pm\\) is even depends on the orientation,\n'
  'which the sign in the display covers. The premise used is that a half-spin module carries the net chiral content of\n'
  'one family; the lemma does not derive it.'),
 ('A subalgebra that acts by anti-Hermitian operators for another positive inner product generates',
  'Part~(i) concerns the kinetic energy of the gauge bosons, and part~(ii) unitarity on the fermions. They are separate\n'
  'requirements, and both give \\(\\mathfrak k\\). Part~(ii) is stated for the inner product of one polarisation, but the\n'
  'conclusion does not depend on that choice.\n'
  'A subalgebra that acts by anti-Hermitian operators for another positive inner product generates'),
 ('What surprise remains, \\(n(n+1)/2=10\\) at \\(n=4\\) and the observation of 1974--75, is not\nspecific to the fibre.',
  'What surprise remains, \\(n(n+1)/2=10\\) at \\(n=4\\) and the observation of 1974--75, is not\nspecific to the fibre. We do not use this estimate as evidence; the selection rests on Theorems~\\ref{wn:thm:feynman} and~\\ref{wn:thm:diffeo}.'),
 # referee S8 (17 Nov) fixes inside BIG-verbatim text; the same sentences in big.tex are for the author
 ('As in Section~\\ref{sec:type}, the fermions', 'As in Section~\\ref{sec:type} below, the fermions'),
 ('a polarisation (Definition~\\ref{type:polarisation}) has', 'a polarisation (Definition~\\ref{type:polarisation} below) has'),
 ('and a\n\\((6,4)\\) or \\((4,6)\\) factor with compact part Pati--Salam appears beside the Lorentz group in a larger\npseudo-orthogonal group~\\cite{NestiPercacci2010,Krasnov2018,MaiezzaNesti2022,Pavsic2021}; none of them makes this\ncomparison.',
  'and\nMaraner placed one family in a chiral spinor of a fourteen-dimensional group such as \\(\\SO(7,7)\\), which contains the\nLorentz group beside a \\((6,4)\\) factor with compact part Pati--Salam~\\cite{Maraner2004,KrasnovPercacci2018}; for\nrelated unifications in larger pseudo-orthogonal groups see~\\cite{NestiPercacci2010,Krasnov2018,MaiezzaNesti2022,Pavsic2021}.\nNone of them makes this comparison.'),
 ('\\(G^r_4\\to\\mathrm{GL}(4,\\R)\\) acting trivially: under complete reducibility by~\\cite[13.15]{KMS1993}, and in general\nbecause the Euler element grades the Lie algebra of \\(B_1\\) negatively~\\cite[13.5--13.6]{KMS1993}, so it acts\nnilpotently and, by Engel\'s theorem, its common kernel is a nonzero invariant subspace, hence the whole fibre (\\(B_1\\) is\nconnected; this step may be known, but we have not found it stated).',
  '\\(G^r_4\\to\\mathrm{GL}(4,\\R)\\) acting trivially~\\cite[13.12--13.13]{KMS1993}, a step that goes back to\nTerng~\\cite{Terng1978}. (Directly: the Euler element grades the Lie algebra of \\(B_1\\) negatively, so \\(B_1\\) acts\nnilpotently, and by Engel\'s theorem its common kernel is a nonzero invariant subspace, hence the whole fibre.)'),
 ('Proposition~\\ref{prop:lorentzian}~\\cite{Record}', 'Section~\\ref{fg:sub:finite}~\\cite[Prop.~6.12]{Big}'),
 (' What the geometry does not decide is whether the vacuum is pure. Section~\\ref{sec:datum}\nshows that this is the whole of the vacuum question.', ''),
 ('The Pati--Salam bundle is not part of the fibre (Section~\\ref{sec:gauge})', 'The Pati--Salam bundle is not part of the fibre (Section~\\ref{sec:scope})'),
 ('(Sections~\\ref{sec:type} and~\\ref{sec:finite})', '(Section~\\ref{sec:type} and~\\cite[Sec.~6]{Big})'),
 ('(Section~\\ref{sec:finite}), and \\(J\\pi(u)J^{-1}\\)', '(\\cite[Sec.~6]{Big}), and \\(J\\pi(u)J^{-1}\\)'),
]
# 18 Nov 2026: big.tex now carries two of these sentences itself (its audit items B22b, B22c), so the
# insertions above would repeat them. Remove the repeats.
_para = ('Part~(i) concerns the kinetic energy of the gauge bosons, and part~(ii) unitarity on the fermions. They are separate\n'
         'requirements, and both give \\(\\mathfrak k\\). Part~(ii) is stated for the inner product of one polarisation, but the\n'
         'conclusion does not depend on that choice.\n')
DEDUPE = [
 (_para + _para, _para),
 ('the selection rests on Theorems~\\ref{wn:thm:feynman} and~\\ref{wn:thm:diffeo}. We do not use this estimate as evidence in either direction.',
  'the selection rests on Theorems~\\ref{wn:thm:feynman} and~\\ref{wn:thm:diffeo}.'),
]
for a, b in REF_FIX:
    n = src.count(a)
    if n == 0:
        if b in src:
            continue      # 18 Nov 2026: this correction has since been made in big.tex itself
        print('REF_FIX not found:', a[:70]); sys.exit(1)
    src = src.replace(a, b)
for a, b in DEDUPE:
    if src.count(a) != 1:
        print('DEDUPE not found:', a[:70]); sys.exit(1)
    src = src.replace(a, b)

NEW_BIB = {
 'Big': r"L.~McCurrach, \emph{The space of Lorentzian metrics and the Standard Model: the complete construction, its branchings and what it leaves to be declared}, in preparation; numbers of results refer to the draft of 18 November 2026.",
 'SFour': r"L.~McCurrach, \emph{Real mass shells and the finite Krein structure of the Pati--Salam spectral triple}, in preparation.",
 'SFive': r"L.~McCurrach, \emph{No natural gauge field from a Lorentzian metric}, in preparation.",
 'SEightB': r"L.~McCurrach, \emph{What the space of metrics does not supply: a connection, a physical fermionic operator, the vacuum and the number of families}, companion note to this paper, in preparation; numbers of sections refer to the draft of 20 November 2026.",
 'WeinsteinGU': r"E.~Weinstein, \emph{Geometric Unity: Author's Working Note}, draft released 1 April 2021, \url{https://geometricunity.org}.",
 'ABGV2006': r"E.~\'Alvarez, D.~Blas, J.~Garriga, E.~Verdaguer, \emph{Transverse Fierz--Pauli symmetry}, Nucl.\ Phys.\ B 756 (2006) 148, \arxiv{hep-th/0606019}, \doi{10.1016/j.nuclphysb.2006.08.003}.",
 'KalbRamond1974': r"M.~Kalb, P.~Ramond, \emph{Classical direct interstring action}, Phys.\ Rev.\ D 9 (1974) 2273, \doi{10.1103/PhysRevD.9.2273}.",
 'Witten1982': r"E.~Witten, \emph{An SU(2) anomaly}, Phys.\ Lett.\ B 117 (1982) 324, \doi{10.1016/0370-2693(82)90728-6}.",
 'WangWenWitten2019': r"J.~Wang, X.-G.~Wen, E.~Witten, \emph{A new SU(2) anomaly}, J.\ Math.\ Phys.\ 60 (2019) 052301, \arxiv{1810.00844}, \doi{10.1063/1.5082852}.",
 'WangYou2022': r"J.~Wang, Y.-Z.~You, \emph{Gauge enhanced quantum criticality beyond the standard model}, Phys.\ Rev.\ D 106 (2022) 025013, \arxiv{2106.16248}, \doi{10.1103/PhysRevD.106.025013}.",
 'AppelquistShrock2003': r"T.~Appelquist, R.~Shrock, \emph{Dynamical symmetry breaking of extended gauge symmetries}, Phys.\ Rev.\ Lett.\ 90 (2003) 201801, \arxiv{hep-ph/0301108}, \doi{10.1103/PhysRevLett.90.201801}.",
 'FerreiroMunoz2005': r"R.~Ferreiro P\'erez, J.~Mu\~noz Masqu\'e, \emph{Natural connections on the bundle of Riemannian metrics}, \arxiv{math/0507075}.",
 'CHSW1985': r"P.~Candelas, G.~T.~Horowitz, A.~Strominger, E.~Witten, \emph{Vacuum configurations for superstrings}, Nucl.\ Phys.\ B 258 (1985) 46, \doi{10.1016/0550-3213(85)90602-9}.",
 'GKRS1998': r"B.~Gross, B.~Kostant, P.~Ramond, S.~Sternberg, \emph{The Weyl character formula, the half-spin representations, and equal rank subgroups}, Proc.\ Natl.\ Acad.\ Sci.\ USA 95 (1998) 8441, \arxiv{math/9808133}, \doi{10.1073/pnas.95.15.8441}.",
 'WilczekZee1982': r"F.~Wilczek, A.~Zee, \emph{Families from spinors}, Phys.\ Rev.\ D 25 (1982) 553, \doi{10.1103/PhysRevD.25.553}.",
 'TorresGomezKrasnov2010': r"A.~Torres-Gomez, K.~Krasnov, \emph{Gravity--Yang--Mills--Higgs unification by enlarging the gauge group}, Phys.\ Rev.\ D 81 (2010) 085003, \arxiv{0911.3793}, \doi{10.1103/PhysRevD.81.085003}.",
 'Krasnov2012': r"K.~Krasnov, \emph{Spontaneous symmetry breaking and gravity}, Phys.\ Rev.\ D 85 (2012) 125023, \arxiv{1112.5097}, \doi{10.1103/PhysRevD.85.125023}.",
 'Weinberg1964b': r"S.~Weinberg, \emph{Photons and gravitons in S-matrix theory: derivation of charge conservation and equality of gravitational and inertial mass}, Phys.\ Rev.\ 135 (1964) B1049, \doi{10.1103/PhysRev.135.B1049}.",
 'Deser1970': r"S.~Deser, \emph{Self-interaction and gauge invariance}, Gen.\ Rel.\ Grav.\ 1 (1970) 9, \arxiv{gr-qc/0411023}, \doi{10.1007/BF00759198}.",
 'BoulwareDeser1975': r"D.~G.~Boulware, S.~Deser, \emph{Classical general relativity derived from quantum gravity}, Ann.\ Phys.\ 89 (1975) 193, \doi{10.1016/0003-4916(75)90302-4}.",
 'vanDamVeltman1970': r"H.~van~Dam, M.~Veltman, \emph{Massive and massless Yang--Mills and gravitational fields}, Nucl.\ Phys.\ B 22 (1970) 397.",
 'Zakharov1970': r"V.~I.~Zakharov, \emph{Linearized gravitation theory and the graviton mass}, JETP Lett.\ 12 (1970) 312.",
 'Belinfante1940': r"F.~J.~Belinfante, \emph{On the current and the density of the electric charge, the energy, the linear momentum and the angular momentum of arbitrary fields}, Physica 7 (1940) 449, \doi{10.1016/S0031-8914(40)90091-X}.",
 'Rosenfeld1940': r"L.~Rosenfeld, \emph{Sur le tenseur d'impulsion-\'energie}, M\'em.\ Acad.\ Roy.\ Belg.\ 18 (6) (1940) 1.",
 'AragoneDeser1980': r"C.~Aragone, S.~Deser, \emph{Consistency problems of spin-2--gravity coupling}, Nuovo Cimento B 57 (1980) 33--49, \doi{10.1007/BF02722400}.",
 'DeserHenneaux2007': r"S.~Deser, M.~Henneaux, \emph{A note on spin two fields in curved backgrounds}, Class.\ Quantum Grav.\ 24 (2007) 1683--1686, \arxiv{gr-qc/0611157}, \doi{10.1088/0264-9381/24/6/N01}.",
 'DeserNepomechie1984': r"S.~Deser, R.~I.~Nepomechie, \emph{Gauge invariance versus masslessness in de~Sitter spaces}, Ann.\ Phys.\ 154 (1984) 396--420, \doi{10.1016/0003-4916(84)90156-8}.",
 'Lichnerowicz1961': r"A.~Lichnerowicz, \emph{Propagateurs et commutateurs en relativit\'e g\'en\'erale}, Publ.\ Math.\ IH\'ES 10 (1961) 5--56, \doi{10.1007/BF02684612}.",
 'ChristensenDuff': r"S.~M.~Christensen, M.~J.~Duff, \emph{Quantizing gravity with a cosmological constant}, Nucl.\ Phys.\ B 170 (1980) 480.",
 'BrinkDiVecchiaHowe1977': r"L.~Brink, P.~Di~Vecchia, P.~Howe, \emph{A Lagrangian formulation of the classical and quantum dynamics of spinning particles}, Nucl.\ Phys.\ B 118 (1977) 76--94, \doi{10.1016/0550-3213(77)90364-9}.",
 'BarducciCL1977': r"A.~Barducci, R.~Casalbuoni, L.~Lusanna, \emph{Classical scalar and spinning particles interacting with external Yang--Mills fields}, Nucl.\ Phys.\ B 124 (1977) 93--108, \doi{10.1016/0550-3213(77)90278-4}.",
 'BalachandranSSW1977': r"A.~P.~Balachandran, P.~Salomonson, B.-S.~Skagerstam, J.-O.~Winnberg, \emph{Classical description of a particle interacting with a non-Abelian gauge field}, Phys.\ Rev.\ D 15 (1977) 2308--2317, \doi{10.1103/PhysRevD.15.2308}.",
 'AlvarezGaume1983': r"L.~Alvarez-Gaum\'e, \emph{Supersymmetry and the Atiyah--Singer index theorem}, Commun.\ Math.\ Phys.\ 90 (1983) 161, \doi{10.1007/BF01205500}.",
 'FriedanWindey1984': r"D.~Friedan, P.~Windey, \emph{Supersymmetric derivation of the Atiyah--Singer index and the chiral anomaly}, Nucl.\ Phys.\ B 235 (1984) 395--416, \doi{10.1016/0550-3213(84)90506-6}.",
 'Edwards2015': r"J.~P.~Edwards, \emph{Unified theory in the worldline approach}, Phys.\ Lett.\ B 750 (2015) 312--318, \arxiv{1411.6540}, \doi{10.1016/j.physletb.2015.09.038}.",
 'FidkowskiKitaev2011': r"L.~Fidkowski, A.~Kitaev, \emph{Topological phases of fermions in one dimension}, Phys.\ Rev.\ B 83 (2011) 075103, \arxiv{1008.4138}, \doi{10.1103/PhysRevB.83.075103}.",
 'Siegel1988': r"W.~Siegel, \emph{Introduction to String Field Theory}, World Scientific, Singapore, 1988, \arxiv{hep-th/0107094}.",
 'Witten1988': r"E.~Witten, \emph{Topological quantum field theory}, Commun.\ Math.\ Phys.\ 117 (1988) 353, \doi{10.1007/BF01223371}.",
 'Catterall2023': r"S.~Catterall, \emph{'t~Hooft anomalies for staggered fermions}, Phys.\ Rev.\ D 107 (2023) 014501, \arxiv{2209.03828}, \doi{10.1103/PhysRevD.107.014501}.",
 'BCPT2021': r"N.~Butt, S.~Catterall, A.~Pradhan, G.~C.~Toga, \emph{Anomalies and symmetric mass generation for K\"ahler--Dirac fermions}, Phys.\ Rev.\ D 104 (2021) 094504, \arxiv{2101.01026}, \doi{10.1103/PhysRevD.104.094504}.",
 'BDH1982': r"T.~Banks, Y.~Dothan, D.~Horn, \emph{Geometric fermions}, Phys.\ Lett.\ B 117 (1982) 413, \doi{10.1016/0370-2693(82)90571-8}.",
 'CatterallHubisz2026': r"S.~Catterall, J.~Hubisz, \emph{Lorentzian K\"ahler--Dirac fermions}, \arxiv{2608.19400} (2026).",
 'Terng1978': r"C.-L.~Terng, \emph{Natural vector bundles and natural differential operators}, Amer.\ J.\ Math.\ 100 (1978) 775--828, \doi{10.2307/2373910}.",
 'Maraner2004': r"P.~Maraner, \emph{Elementary particles and spin representations}, Mod.\ Phys.\ Lett.\ A 19 (2004) 357, \arxiv{hep-th/0310240}, \doi{10.1142/S0217732304013258}.",
 'NestiPercacci2008': r"F.~Nesti, R.~Percacci, \emph{Graviweak unification}, J.\ Phys.\ A 41 (2008) 075405, \arxiv{0706.3307}, \doi{10.1088/1751-8113/41/7/075405}.",
 'Weinberg1964': r"S.~Weinberg, \emph{Feynman rules for any spin. II. Massless particles}, Phys.\ Rev.\ 134 (1964) B882, \doi{10.1103/PhysRev.134.B882}.",
 'Strocchi1967': r"F.~Strocchi, \emph{Gauge problem in quantum field theory}, Phys.\ Rev.\ 162 (1967) 1429, \doi{10.1103/PhysRev.162.1429}.",
 'BekaertBoulanger': r"X.~Bekaert, N.~Boulanger, \emph{The unitary representations of the Poincar\'e group in any spacetime dimension}, SciPost Phys.\ Lect.\ Notes 30 (2021), \arxiv{hep-th/0611263}, \doi{10.21468/SciPostPhysLectNotes.30}.",
 'FFFG1996': r"L.~Fatibene, M.~Ferraris, M.~Francaviglia, M.~Godina, \emph{A geometric definition of Lie derivative for spinor fields}, \arxiv{gr-qc/9608003} (1996).",
 'FFFG1998': r"L.~Fatibene, M.~Ferraris, M.~Francaviglia, M.~Godina, \emph{Gauge formalism for general relativity and fermionic matter}, Gen.\ Rel.\ Grav.\ 30 (1998) 1371, \arxiv{gr-qc/9609042}, \doi{10.1023/A:1018852524599}.",
 'VanNieuwenhuizen1973': r"P.~van Nieuwenhuizen, \emph{On ghost-free tensor Lagrangians and linearized gravitation}, Nucl.\ Phys.\ B 60 (1973) 478, \doi{10.1016/0550-3213(73)90194-6}.",
 'Percacci2008': r"R.~Percacci, \emph{Mixing internal and spacetime transformations: some examples and counterexamples}, J.\ Phys.\ A 41 (2008) 335403, \arxiv{0803.0303}, \doi{10.1088/1751-8113/41/33/335403}.",
 'Lisi2007': r"A.~G.~Lisi, \emph{An exceptionally simple theory of everything}, \arxiv{0711.0770} (2007).",
 'DistlerGaribaldi2010': r"J.~Distler, S.~Garibaldi, \emph{There is no ``Theory of Everything'' inside \(E_8\)}, Commun.\ Math.\ Phys.\ 298 (2010) 419, \arxiv{0905.2658}, \doi{10.1007/s00220-010-1006-y}.",
 'Dixon1994': r"G.~M.~Dixon, \emph{Division Algebras: Octonions, Quaternions, Complex Numbers and the Algebraic Design of Physics}, Kluwer, Dordrecht, 1994, \doi{10.1007/978-1-4757-2315-1}.",
 'Furey2016': r"C.~Furey, \emph{Standard model physics from an algebra?}, PhD thesis, University of Waterloo, 2015, \arxiv{1611.09182}.",
 'FureyHughes2022': r"N.~Furey, M.~J.~Hughes, \emph{Division algebraic symmetry breaking}, Phys.\ Lett.\ B 831 (2022) 137186, \arxiv{2210.10126}, \doi{10.1016/j.physletb.2022.137186}.",
 'GordingSchmidtMay2020': r"B.~Gording, A.~Schmidt-May, \emph{The unified standard model}, Adv.\ Appl.\ Clifford Algebras 30 (2020) 55, \arxiv{1909.05641}, \doi{10.1007/s00006-020-01082-8}.",
 'TodorovDuboisViolette2018': r"I.~Todorov, M.~Dubois-Violette, \emph{Deducing the symmetry of the standard model from the automorphism and structure groups of the exceptional Jordan algebra}, Int.\ J.\ Mod.\ Phys.\ A 33 (2018) 1850118, \arxiv{1806.09450}, \doi{10.1142/S0217751X1850118X}.",
}

body = src[src.index('\\begin{document}'):]
keys = []
for grp in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]*)\}', body):
    for k in grp.split(','):
        k = k.strip()
        if k and k not in keys:
            keys.append(k)
bigbib = {}
for l in BIG:
    m = re.match(r'\\bibitem\{([^}]*)\}\s*(.*)', l)
    if m:
        bigbib[m.group(1)] = m.group(2)
items, missing = [], []
for k in keys:
    if k in NEW_BIB:
        items.append(f'\\bibitem{{{k}}} {NEW_BIB[k]}')
    elif k in bigbib:
        items.append(f'\\bibitem{{{k}}} {bigbib[k]}')
    else:
        missing.append(k)
bib = '\\begin{thebibliography}{99}\\small\\raggedright\n' + '\n'.join(items) + '\n\\end{thebibliography}'
src = src.replace('%%BIBLIOGRAPHY%%', bib)
(S8 / 'S8.tex').write_text(src, encoding='utf-8', newline='\n')
print(f'S8.tex written: {len(src.splitlines())} lines, {len(items)} references')
if missing:
    print('MISSING bibitems:', missing); sys.exit(1)
