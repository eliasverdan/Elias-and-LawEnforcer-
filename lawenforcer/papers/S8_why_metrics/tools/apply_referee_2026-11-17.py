"""Apply the 17 Nov referee fixes (REFEREE_S8_2026-11-17.txt) to tools/S8_src.tex. Each replacement must match once."""
import pathlib, sys
P = pathlib.Path(__file__).resolve().parent / 'S8_src.tex'
s = P.read_text(encoding='utf-8')
R = [
# SF8, SF5 abstract
("""Among irreducible natural bundles of the four-manifold, only the bundle of
symmetric two-tensors carries one family's net chirality.""",
 """Among irreducible natural vector bundles of the four-manifold, only the bundles of
symmetric two-tensors, up to density and orientation twists, carry one family's net chirality."""),
("""Positivity of the
physical modes alone admits exactly six ten-dimensional internal spaces. If the gauge directions are those of the
diffeomorphisms, at the section built from the metric, only the space of metrics remains, with""",
 """Positivity of the
physical modes alone admits exactly six ten-dimensional bosonic internal spaces. If the gauge directions are those of
the diffeomorphisms, at the section built from the metric at a flat point, only the space of metrics remains, with"""),
("""What singles out the space of metrics is therefore that diffeomorphisms
are the only gauge redundancy acting on the internal space.""",
 """Under these premises, what singles out the space of metrics is that
diffeomorphisms are the only gauge redundancy acting on the internal space."""),
# SF9
("""who
has since withdrawn several of the paper's claims, among them that no gauge group is
assumed~\\cite{AustermannNotice,AustermannNoGo}.""",
 """who
has since withdrawn several claims of the programme in a correction notice to its Zenodo version, among them that no
gauge group is assumed~\\cite{AustermannNotice,AustermannNoGo}."""),
# SF5 intro
("""If the gauge directions are those of the diffeomorphisms, at the section built from the
metric, only the space of metrics remains (Theorem~\\ref{wn:thm:diffeo}).""",
 """If the gauge directions are those of the diffeomorphisms, at the section built from the
metric at a flat point, only the space of metrics remains (Theorem~\\ref{wn:thm:diffeo})."""),
# SF2 ranges
("""\\emph{What the signature sets} (Sections~\\ref{sec:type}--\\ref{sec:finiteglobal}).""",
 """\\emph{What the signature sets} (Sections~\\ref{sec:type}--\\ref{sec:global})."""),
("""Sections~\\ref{sec:fibre}, \\ref{sec:why}, \\ref{sec:type} and~\\ref{sec:finiteglobal} are taken""",
 """Sections~\\ref{sec:fibre}, \\ref{sec:why}, \\ref{sec:type}, \\ref{sec:finiteglobal} and~\\ref{sec:global} are taken"""),
# SF1 intro
("""and no Yang--Mills connection is built naturally from a Lorentzian
metric~\\cite{SFive}.""",
 """and no Yang--Mills connection with propagating gauge bosons is built from a Lorentzian
metric by a regular or frame-associated natural rule~\\cite[Thm.~15.4]{Big},~\\cite{SFive}."""),
# MF1(b)
("""What is new here is the characterisation: the counting converse, the
comparison with the de~Sitter algebras by parity, the naturality and positivity theorems, and the classification of
Section~\\ref{sec:widen}. A literature search found none of these stated~\\cite{Record}.""",
 """What is new here is the characterisation: the counting converse, the
comparison with the de~Sitter algebras by parity, the selection of the bundle of symmetric two-tensors among natural
vector bundles (whose first step, that irreducible natural vector bundles are of first order, is
in~\\cite{KMS1993,Terng1978}), the positivity theorem, and the classification of Section~\\ref{sec:widen}, whose
ingredients are standard. A literature search found none of these results stated as such~\\cite{Record}."""),
# m15
("""The selection results of Sections~\\ref{sec:why}--\\ref{sec:finiteglobal} use only the sign \\(\\lambda<-1/4\\).""",
 """Apart from Theorem~\\ref{wn:thm:diffeo}, which recovers the value through (P), the selection results of
Sections~\\ref{sec:why}--\\ref{sec:global} use only the sign \\(\\lambda<-1/4\\)."""),
# m5
("""For a nonlinear natural bundle, \\(T\\) is the tangent space of the fibre at the value of a natural section
built from the metric, which the isotropy group fixes.""",
 """For a nonlinear natural bundle that has a natural section built from the metric, \\(T\\) is the tangent
space of the fibre at the value of that section, which the isotropy group fixes."""),
# m1
("""Dimension six would leave \\(P^\\perp/P\\) of dimension \\(-2\\).""",
 """Dimensions six and ten would leave \\(P^\\perp/P\\) of negative dimension."""),
# m2
("""sector of \\((T_0,B)\\) has signature \\((q+2,q)\\) and every other sector is split, of signature \\((q,q)\\).""",
 """sector of \\((T_0,B)\\) has signature \\((q+2,q)\\) and every other sector is split, of signature \\((q',q')\\) with
\\(q'\\) depending on the sector; in sectors of nonzero helicity these numbers are even."""),
# SF3
("""\\(V_1\\oplus6\\cdot\\mathbf1\\) & split, \\((3,3)\\), on the scalars & helicity one in \\(V_1\\)\\\\""",
 """\\(V_1\\oplus6\\cdot\\mathbf1\\) & positive on transverse vectors of \\(V_1\\), split \\((3,3)\\) on the scalars & helicity one in \\(V_1\\)\\\\"""),
# SF5
("""\\emph{Standing hypothesis:} \\(s\\) is the natural section built from the metric, or from its jets, and \\(x\\) is a
flat point.""",
 """\\emph{Standing hypothesis:} \\(s\\) is the natural section built from the metric, or from its jets, and \\(x\\) is a
flat point, meaning that the metric is flat on a neighbourhood of \\(x\\)."""),
# m8
("""the Kosmann lift~\\cite{FFFG1998}""", """the Kosmann lift~\\cite{FFFG1996,FFFG1998}"""),
# m4
("""Since \\(L\\) fixes \\(s\\), the first-order
map \\(\\varphi_0\\) vanishes on \\(\\Lambda^2V_1\\cong\\so(1,3)\\).""",
 """Since \\(L\\) fixes \\(s\\), the map \\(V_1\\otimes V_1\\to T\\)
given by \\(\\varphi_0\\) vanishes on \\(\\Lambda^2V_1\\cong\\so(1,3)\\), so it factors through \\(\\Sym^2V_1\\)."""),
# m3
("""\\(\\Lambda^2\\) and \\(W\\)
could only occur at \\(j=0\\); there \\(V_1\\otimes V_1=Y\\oplus\\Lambda^2\\oplus\\mathbf1\\) contains no \\(W\\), and
\\(\\varphi_0\\) vanishes on \\(\\Lambda^2\\).""",
 """\\(W\\) has
\\(|a-b|=2\\) and is never reached. \\(\\Lambda^2\\) could only occur at \\(j=0\\), where \\(\\varphi_0\\) vanishes on it."""),
# SF4 statement
("""Spatial reflection, if it acts on \\(T\\) by an isometry that maps
\\(P_k\\) to \\(P_{Pk}\\), acts with determinant \\(-1\\).""",
 """If spatial reflection acts on \\(T\\) by a map \\(\\rho(P)\\) with
\\(\\rho(P)\\rho(\\Lambda)\\rho(P)^{-1}=\\rho(P\\Lambda P)\\), which is an isometry of \\(B\\) and maps \\(P_k\\) to
\\(P_{Pk}\\), then \\(\\det\\rho(P)=-1\\)."""),
# SF13
("""There \\(P_k=\\varphi_0(k\\odot V_1)\\), since the \\(j=2\\) image
lies inside it.""",
 """There \\(R_k=\\varphi_0(k\\odot V_1)\\), since the \\(j=2\\) image
lies inside it, and \\(P_k=R_k\\) because \\(P_k\\subset R_k\\) and \\(\\dim P_k=4\\)."""),
# SF4 proof
("""The statement on parity is Proposition~\\ref{why:prop:reflect}(i) transported
by \\(\\varphi_0\\). It was also checked by a numerical search over the parity maps of each surviving
module~\\cite{Record}.""",
 """For parity, \\(\\rho(P)\\) and the transport \\(\\varphi_0\\Sym^2(P)\\varphi_0^{-1}\\) both satisfy the
intertwining relation, so their quotient \\(D\\) commutes with \\(L\\) and acts by scalars \\(\\alpha\\) on \\(Y\\) and
\\(\\beta\\) on \\(\\mathbf1\\). Since both are isometries, \\(\\alpha,\\beta=\\pm1\\). Both map \\(P_k\\) onto \\(P_{Pk}\\), so
\\(D\\) preserves \\(P_{Pk}=\\varphi_0(Pk\\odot V_1)\\). That plane contains vectors with nonzero components in both
summands, and \\(\\alpha\\ne\\beta\\) would put \\(\\varphi_0(g)\\) in it, which is impossible since \\(g\\) has rank four. So
\\(D=\\pm1\\) and \\(\\det\\rho(P)=\\det\\Sym^2(P)=-1\\) (Proposition~\\ref{why:prop:reflect}(i)). A numerical search
over the parity maps agrees~\\cite{Record}."""),
# SF6
("""The orbit map \\(\\varphi_0\\) identifies the internal space with the space of metric
variations; this is a conclusion, where before \\(\\Sym^2T^*X\\) was a premise.""",
 """The orbit map \\(\\varphi_0\\) identifies the internal space with the space of metric
variations. This is a conclusion. In Theorem~\\ref{why:thm:natural} the bundle structure was a premise, and
\\(\\Sym^2T^*X\\) was selected among natural vector bundles; here the identification comes from the orbit map itself."""),
# SF12a
("""The five rivals of Theorem~\\ref{wn:thm:six} all arise from gauge symmetries other than diffeomorphisms, at the level
of symbols~\\cite{Record}.""",
 """The five rivals of Theorem~\\ref{wn:thm:six} are all realised, at the level of symbols, by local symmetries other
than diffeomorphisms~\\cite{Record}."""),
# SF12b
("""The other four admit a compatible parity of determinant \\(-1\\).""",
 """For the sampled forms, the other four admit a compatible parity of determinant \\(-1\\), and
\\(\\Lambda^2\\oplus4\\cdot\\mathbf1\\) only for some forms~\\cite{Record}."""),
# SF7
("""The ingredients are standard: the
little group, Gupta--Bleuler positivity~\\cite{Gupta1952,NakanishiOjima1990} and Clebsch--Gordan bookkeeping.""",
 """The ingredients are standard: the
little group~\\cite{Weinberg1964,BekaertBoulanger}, Gupta--Bleuler positivity and the indefinite metric of covariant
potentials~\\cite{Gupta1952,Strocchi1967,NakanishiOjima1990}, and Clebsch--Gordan bookkeeping."""),
# SF2 section title and global sentence
("""\\section{The vacuum, the finite geometry and the global form}\\label{sec:finiteglobal}""",
 """\\section{The vacuum and the finite geometry}\\label{sec:finiteglobal}"""),
("""spectral Pati--Salam model~\\cite{CCvS2013,CCvS2015}. Its fermions fix the global form of the gauge group. A
polarisation is fixed throughout.""",
 """spectral Pati--Salam model~\\cite{CCvS2013,CCvS2015}. A polarisation is fixed throughout."""),
# m6
("""exist exactly on the branch
\\(\\lambda<-1/4\\)""", """exist exactly when
\\(\\lambda<-1/4\\)"""),
# SF1 scope
("""is flat in the cases that matter, with no gauge waves at linear
order~\\cite{SFive}.""",
 """is flat on spacetimes locally isometric to Minkowski, de~Sitter or
anti-de~Sitter space and, for regular or frame-associated rules, has no gauge waves at linear
order~\\cite[Thm.~15.4]{Big},~\\cite{SFive}."""),
# m10
("""The record's attempts to obtain dynamics from a Kaluza--Klein reduction on the fibre
failed~\\cite{Big}.""",
 """A Kaluza--Klein reduction on the space of null directions of the fibre, which is
\\((S^5\\times S^3)/\\Z_2\\) with only a conformal structure of signature \\((5,3)\\), makes the gauge fields of one sphere
factor ghosts and the spin-two tower tachyonic~\\cite[Sec.~15]{Big}."""),
# m9
("""(Theorem~\\ref{wn:thm:six}). It fails parity""", """(Theorem~\\ref{wn:thm:six} and Remark~\\ref{wn:rem:premise}). It fails parity"""),
# SF10 + m16
("""Here the Lorentz group and the gauge group are placed in one larger
pseudo-orthogonal group, such as \\(\\SO(3,11)\\), chosen so that one real spinor carries a family and its
gravitational partner~\\cite{NestiPercacci2010,Percacci2008,KrasnovPercacci2018}. A \\((6,4)\\) or \\((4,6)\\) factor with
compact part Pati--Salam appears beside the Lorentz group, chosen by its spinor content~\\cite{NestiPercacci2010}.
Related constructions use \\(E_8\\), which yields non-chiral content with a forced mirror family~\\cite{Lisi2007,DistlerGaribaldi2010},
and \\(\\SO(1,13)\\), which doubles the fermions~\\cite{ChamseddineMukhanov2016}.""",
 """Here the Lorentz group and the gauge group are placed in one larger
group~\\cite{NestiPercacci2008,Percacci2008,KrasnovPercacci2018}. In \\(\\SO(3,11)\\), chosen as the only signature with
\\(p+q=14\\) and a real \\(\\mathbf{64}\\), one real spinor carries one chiral \\(\\SO(10)\\) family with its Lorentz spinor
index~\\cite{NestiPercacci2010,KrasnovPercacci2018}. Maraner placed the fermions in one chiral spinor of a
fourteen-dimensional group such as \\(\\SO(7,7)\\), which contains the Lorentz group beside a \\((6,4)\\) factor with
compact part Pati--Salam~\\cite{Maraner2004,KrasnovPercacci2018}. Lisi proposed an \\(E_8\\) connection~\\cite{Lisi2007};
Distler and Garibaldi showed that such embeddings give non-chiral fermions~\\cite{DistlerGaribaldi2010}, so a mirror
family is forced~\\cite{KrasnovPercacci2018}. \\(\\SO(1,13)\\) doubles the fermions~\\cite{ChamseddineMukhanov2016}."""),
("""Here
it is fixed by gravity's field-space metric.""",
 """Here
it is fixed by gravity's field-space metric, under (P) and graviton positivity."""),
# SF11 + m11
("""Here
the algebra and module of the Pati--Salam model are recovered from the fibre's Clifford data
(Section~\\ref{fg:sub:finite}), and""",
 """Here
the algebra of the Pati--Salam model is recovered from the fibre's Clifford data under stated premises, and the module
is fixed by the quark masses (Section~\\ref{fg:sub:finite}), and"""),
("""Its predictions for the top-quark mass are excluded, and it does not select the
vacuum~\\cite{Big}.""",
 """Its relations give top-quark masses of \\(181.3\\) or \\(176.7\\)~GeV, depending on the boundary condition,
both excluded, and it does not select the vacuum~\\cite[Secs.~19--20]{Big}."""),
# MF4
("""Austermann adds anomaly cancellation
and a count of generations from the topology of the base~\\cite{Austermann}. Geometric Unity builds a field theory on
the fourteen-dimensional total space. We found in neither a uniqueness or naturality argument for the fibre, or a
principle that fixes \\(\\lambda\\).""",
 """Austermann's published paper adds
\\(\\sin^2\\theta_W=3/8\\) and three generations from a spin\\(^c\\) index on a K3 base~\\cite{Austermann}, and a companion
paper treats anomaly cancellation~\\cite{AustermannP3}; several claims of the programme have since been
withdrawn~\\cite{AustermannNotice,AustermannNoGo}. Geometric Unity builds a field theory on the fourteen-dimensional
total space. In what we read of them (for Austermann's published paper, its abstract), we found no uniqueness or
naturality argument for the fibre, and no principle that fixes \\(\\lambda\\)."""),
# m12
("""Furey, Dixon and others obtain one family from the structure of an
algebra, such as \\(\\C\\otimes\\HH\\otimes\\mathbb O\\) or a Clifford algebra,""",
 """Furey, Dixon and others obtain one family from the structure of an
algebra, such as \\(\\R\\otimes\\C\\otimes\\HH\\otimes\\mathbb O\\) or a Clifford algebra,"""),
("""Among
these, Furey and Hughes reach \\(\\Spin(10)\\) and Pati--Salam~\\cite{FureyHughes2022}.""",
 """Among
these, Furey and Hughes obtain the chain from \\(\\Spin(10)\\) through Pati--Salam and the left--right group to the
Standard Model with \\(B-L\\), by successive complex structures~\\cite{FureyHughes2022}."""),
# MF2 conclusion
("""The internal space of one generation is a ten-dimensional quadratic space of signature \\((6,4)\\), \\((4,6)\\) or
definite.""",
 """If one generation is a half-spin module of an internal quadratic space, that space is ten-dimensional, of signature
\\((6,4)\\), \\((4,6)\\) or definite."""),
("""Within them,
the space of metrics is the only internal space a Lorentzian spacetime supplies for one generation. The geometry fixes
what a generation is. It does not fix the gauge fields, the vacuum, the couplings or the number of families.""",
 """Within them,
and for a bosonic finite-dimensional internal space at a flat point, the space of metrics is the only internal space a
Lorentzian spacetime supplies for one generation. The characterisation concerns the kinematic type of a generation.
It does not fix the gauge fields, the vacuum, the couplings or the number of families."""),
# m6 appendix
("""the reconstruction of~\\cite{Big}, Sections~6--7;""", """\\cite[Secs.~6--7]{Big};"""),
]
bad = []
for a, b in R:
    n = s.count(a)
    if n != 1:
        bad.append((n, a[:80]))
    else:
        s = s.replace(a, b)
if bad:
    for n, a in bad:
        print('NO UNIQUE MATCH', n, repr(a))
    sys.exit(1)
P.write_text(s, encoding='utf-8', newline='\n')
print('applied', len(R))
