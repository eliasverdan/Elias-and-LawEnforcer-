_REPO = __import__("pathlib").Path(__file__).resolve().parents[3]  # public repository root
import io
p = str(_REPO / "papers/BIG_complete_construction/working/draft_part3.tex")
s = io.open(p, encoding='utf-8').read()
reps = [
(r"""cancellation in its mass squared of about one part in ninety, and about one in four hundred after the correction
(exploratory).""",
 r"""cancellation in its mass squared of about one part in ninety (exploratory), and of about one in four hundred after the
correction of Remark~\ref{br:rem:fierz} (refereed)."""),
(r"""\item a fourteen-matrix model has no supersymmetric version, the four""",
 r"""\item a fourteen-matrix model has no supersymmetric form, since supersymmetric matrix models stop at ten directions, the four"""),
(r"""with \(h=-1\) that can be made massless, \(g_4=g_L\) within reach, and its lightest open-string state at the edge of the
tachyon-free window (PASS-CANDIDATE)""",
 r"""with \(h=-1\) that can be made massless, \(g_4=g_L\) within reach, and moduli on the edge of the window free of
closed-string tachyons (PASS-CANDIDATE)"""),
(r"""(\textsf{MB}). Its content is the comparator that Section~\ref{sec:supply} uses, a generic left--right-symmetric
Pati--Salam model with doublet breaking.""",
 r"""(\textsf{MB}). Everything in it is generic to left--right-symmetric Pati--Salam models broken by doublets."""),
(r"""protects the constraint is exhibited, and the lock results that use the cone assume an elementary or protected
precursor (Section~\ref{sec:sign}).""",
 r"""protects the constraint is exhibited, and the lock results that use the cone assume an elementary or protected
precursor."""),
(r"""strict level sets the combination \(3\alpha_L^{-1}-2\alpha_3^{-1}-\alpha_t^{-1}\) vanishes at tree-level matching, so by the""",
 r"""strict level sets the corresponding combination of the three inverse couplings vanishes at tree-level matching, an
invariant found by the test's referee, so by the"""),
(r"""charge-breaking vacuum of \(\Delta_R\) is \(2g^2(4g_B^2-g^2)\) in units of the vacuum value to the fourth power. It is""",
 r"""charge-breaking directions of the triplets is \(2g^2(4g_B^2-g^2)\), up to a positive normalisation. It is"""),
(r"""unrefereed, is a count that does not fall: three or fewer entries of
Table~\ref{led:tab:inputs} lose their object, and three to five declared items are added.""",
 r"""unrefereed, is a count that does not fall: one to three entries of
Table~\ref{led:tab:inputs} lose their object, and three to five declared items are added."""),
(r"""and finds OVERLAP: spectra that make the asymmetry also hold D5 as the sector's unique minimum, superselected
under one of the two parity declarations,""",
 r"""and finds OVERLAP: spectra that make the asymmetry also give the ratio \(\sigma\) of Section~\ref{rig:sub:sector} the size
at which the sector holds D5, superselected under one of the two parity declarations,"""),
]
for a, b in reps:
    assert s.count(a) == 1, a[:70]
    s = s.replace(a, b)
io.open(p, 'w', encoding='utf-8').write(s)
print('ok')
