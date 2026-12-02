"""Apply the findings of working/referee5_note.txt (25 Nov 2026) to the revised vacuum-selection note.
Run from the note's folder.  Every replacement asserts that its target occurs exactly once."""
p = 'vacuum_selection.tex'
s = open(p, 'rb').read().decode('ascii').replace('\r\n', '\n')


def rep(old, new, count=1):
    global s
    assert s.count(old) == count, (s.count(old), old[:70])
    s = s.replace(old, new)


# 16 abstract
rep("and hosts a Gildener--Weinberg\nvacuum without tachyons; for smaller",
    "and hosts a Gildener--Weinberg\nvacuum with no tachyon in the running quartic; for smaller")
# 20 notation: Dirac coupling
rep("and a Dirac coupling $y$ of $\\Phi$ to the third family.",
    "and a Dirac coupling $y_\\Phi$ of $\\Phi$ to the third family.")
# 19 split display
rep("""\\begin{equation}
\\operatorname{tr}M_V^4\\big|_{\\rm SM}-\\operatorname{tr}M_V(H)^4\\;\\ge\\;4x^2\\Big[\\big(1-t+\\tfrac12t^2\\big)\\big(1-\\operatorname{tr}G^2\\big)
+2\\big(1-\\operatorname{tr}\\rho^2\\big)+\\tfrac t2(6-t)\\,\\Big\\|\\sum_iA_i\\otimes A_i\\Big\\|^2\\Big].
\\end{equation}""",
    """\\begin{equation}
\\begin{split}
\\operatorname{tr}M_V^4\\big|_{\\rm SM}-\\operatorname{tr}M_V(H)^4\\;\\ge\\;4x^2\\Big[&\\big(1-t+\\tfrac12t^2\\big)\\big(1-\\operatorname{tr}G^2\\big)
+2\\big(1-\\operatorname{tr}\\rho^2\\big)\\\\
&+\\tfrac t2(6-t)\\,\\Big\\|\\sum_iA_i\\otimes A_i\\Big\\|^2\\Big].
\\end{split}
\\end{equation}""")
# 22 lemma wording
rep("which follows from\nthe Cauchy--Binet formula. For $y/x",
    "which follows from\nthe Cauchy--Binet formula and a bound on decomposable two-vectors; it is also a corollary of a classical\n"
    "inequality, and only its use here is new. For $y/x")
# 11 CDMZ citation
rep("""In the left--right subgroup, where $g_{B-L}^2=\\tfrac32g_4^2$, the condition
$y<6x$ reads $4g_{B-L}^2>g_R^2$. It is the sign of the gauge term $3g_R^2(g_R^2-4g_{B-L}^2)$ in the published
one-loop beta function of the triplet quartic that separates the two vacua of the minimal left--right
model~\\cite{CDMZ19}.""",
    """In the left--right subgroup, where $g_{B-L}^2=\\tfrac32g_4^2$ for the
generator $(B-L)/2$, the condition $y<6x$ reads $4g_{B-L}^2>g_R^2$. The same combination is in print: the gauge
term of the one-loop beta function of the quartic whose sign separates the two triplet vacua of the minimal
left--right model is $3g_R^2(g_R^2-4g_{B-L}^2)$ (\\cite{CDMZ19}, eq.~(A.10), with $g_{B-L}$ coupling to $(B-L)/2$);
that paper does not read its sign as a choice of vacuum.""")
# 24 and 5: Result, first paragraph
rep("""The 37 are the gauge-invariant
quartics that are neutral under the exact global $U(1)$ of fermion number; there are 43 without that condition, and
the flow from the direction-blind start sources only 13 of them. At 162 further points with all
quartics zero at $\\Lambda$ the flat-first test is empty at tree level; at all 1296 points the minimiser of the
running quartic at $m_R$ is the Standard-Model orbit, where the flow reaches $m_R$. At 52 points, with
$\\Lambda\\ge10^{18}$\\,GeV and $\\lambda_N\\le0.01$, the one-loop running leaves the perturbative regime first; for zero
quartics at the reduced Planck mass it has a pole near $1.5\\times10^{14}$\\,GeV, and the orbit is then the minimiser
at the lowest scale where the flow is still perturbative.""",
    """The 37 are the gauge-invariant
quartics that are neutral under the global $U(1)$ of fermion number, which is exact once the six quartics that
break it are set to zero; there are 43 without that condition, and
the flow from the direction-blind start sources only 13 of them. At 162 further points with all
quartics zero at $\\Lambda$ the flat-first test is empty at tree level; wherever the flow reaches $m_R$, the
minimiser of the running quartic there is the Standard-Model orbit. At 52 of the 1296 points, with
$\\Lambda\\ge10^{18}$\\,GeV and $\\lambda_N\\le0.01$, the one-loop running leaves the perturbative regime first; for zero
quartics at the reduced Planck mass it has a pole near $1.5\\times10^{14}$\\,GeV, above $m_R$, and the orbit is the
minimiser at the scale where the largest quartic reaches $0.3$ (three Majorana patterns checked).""")
# 4
rep("a global multistart with 60 random starts finds nothing lower.",
    "a global multistart with 60 random starts finds no lower value of the running\nquartic on the sphere.")
# 2, 3: depth bullet
rep("""\\item \\emph{First flat is the vacuum only for $\\lambda_N\\ge0.03$.} In the renormalisation-group-improved one-loop
potential the selected direction is the deepest minimum found at the 648 grid points with $\\lambda_N\\ge0.03$: in
every choice of renormalisation scale at $\\lambda_N=0.03$ and $0.1$, and for scale choices up to half the field
value and at fixed order at $\\lambda_N=0.3$ and $1$, where larger choices leave no controlled one-loop potential.""",
    """\\item \\emph{First flat is the deepest minimum found only for $\\lambda_N\\ge0.03$.} In the
renormalisation-group-improved one-loop
potential, without the $(15,2,2)$, the selected direction is the deepest minimum found below $\\Lambda$ at the 648
grid points with $\\lambda_N\\ge0.03$ (on a list of 59 directions at every point; global searches at 8 of them): in
every renormalisation scale tried at $\\lambda_N=0.03$ and $0.1$, and for scale choices up to half the field
value and at fixed order at $\\lambda_N=0.3$ and $1$, where larger choices leave no controlled one-loop potential
and the region between about $0.5\\,\\Lambda$ and $\\Lambda$ is not under one-loop control.""")
# 15 margins
rep("which the selected direction leads by 29\\,\\% of the gauge-driven fall of the\nquartic.",
    "which the selected direction leads by 29\\,\\% of the gauge-driven fall of the\nquartic at small $\\lambda_N$.")
rep("it flips between $g_R^2/g_4^2=5.9$ and $6.3$, as the proposition requires.",
    "it flips between $g_R^2/g_4^2=5.9$ and $6.3$,\nevaluated at the flat scale, as the proposition requires.")
# 9, 10: literature paragraph
rep("goes back to Coleman and Weinberg~\\cite{CW73} and to Gildener and Weinberg~\\cite{GW76}. Taking",
    "goes back to Coleman and Weinberg~\\cite{CW73}; the flat-direction construction used here is that of Gildener and\n"
    "Weinberg~\\cite{GW76}. Taking")
rep("""no renormalisation-group study of the present scalar content and no statement of the proposition above;
\\cite{KK84} was read in abstract only.""",
    """no renormalisation-group study of the present scalar content and no statement of the proposition above;
\\cite{BGZ83,KK84} were read in abstract only. In Coleman--Weinberg $SU(5)$ the stratum the field reaches first,
$SU(4)\\times U(1)$, is not the global minimum~\\cite{BGZ83}. There the tree couplings at the high scale favour the
other stratum, while here the start has no preference, and the comparison of depths is the bullet above.""")
# 12 census
rep("In a census of 134\nirreducible representations with a complex field,",
    "In a census of 134\nirreducible representations of simple groups (three of them repeats), with a complex field,")
rep("""In $SO(10)$ it fails for the $10$, $16$, $45$, $54$, $120$, $144$ and $210$, and holds for the $126$ numerically,
without proof.""",
    """In $SO(10)$, with a complex field, it fails for the $10$, $16$, $45$, $54$, $120$, $144$ and $210$, and holds for
the $126$ numerically, without proof; for the real $45$, $54$, $120$ and $210$ the real part of the highest-weight
vector is not the maximiser either, and the real $10$ is a single orbit.""")
# 6, 7: item 2
rep("""Because the norm coupling runs, $\\Lambda/M_{W_R}$ cannot exceed about 130--200 for any
$\\lambda_N$, so the grid points with $\\Lambda\\ge10^{17}$\\,GeV illustrate the direction only; their breaking scale
is far above $m_R$. At $\\lambda_N=1$ the one-loop potential is marginal: $M_{W_R}$ moves by about 15\\,\\% for a
factor two in the renormalisation scale about the scale that removes the logarithms, and for a scale above $1.4$
times the field value there is no minimum along the selected direction.""",
    """Because the norm coupling runs, $\\Lambda/M_{W_R}$ saturates as $\\lambda_N$ grows: it is 127 at
$\\lambda_N=1$ and at most about 160--200 in the strong-coupling limit. So only the grid corner
$\\Lambda=10^{16}$\\,GeV, $\\lambda_N\\approx0.6$--$1$ has a breaking scale near $m_R$; every other grid point
illustrates the direction only. At $\\lambda_N=1$ the one-loop potential is marginal: $M_{W_R}$ moves by about
15\\,\\% for a factor two in the renormalisation scale about the scale that removes the logarithms; for a scale equal
to the field value it is $1.6$ times larger, and at $1.4$ times the field value or more there is no minimum along
the selected direction (at $\\Lambda=10^{16}$\\,GeV).""")
# 20 K
rep("tree exchange of the flat-direction scalar (scalon), $K^2/(4B)$, outweighs its own quartic.",
    "tree exchange of the flat-direction scalar (scalon), $K^2/(4B)$ with $K$ its coupling to the doublet, outweighs\n"
    "the doublet's own quartic.")
# 14a
rep("plus Peccei--Quinn-breaking couplings at $\\Lambda$ (125.1\\,GeV, with the portals\ntuned to about 2\\,\\%), or,",
    "plus Peccei--Quinn-breaking couplings at $\\Lambda$ (125.1\\,GeV, with the portals\ntuned to about 2\\,\\%, at a declared "
    "$\\Lambda=1.5\\times10^{15}$\\,GeV and $\\lambda_N=1$, not in the strong-coupling\nlimit), or,")
rep("the lower edge of the tests' window of 122.2--128.2\\,GeV.",
    "the lower edge of the window of 122.2--128.2\\,GeV used in those tests.")
# 13, 14b, 14c
rep("""With the partners, and with the direction of those couplings re-derived by the rule of the first fit, one of the
two sign choices gives 124.8--125.0\\,GeV at two points; the record has since taken this as its benchmark. It adds
11--13 declared items to the direction-blind start, and after the tuning a doublet point with the triplet field off
lies deeper than the selected vacuum, with negligible tunnelling into it. In each case the Higgs mass is fitted, not
predicted.""",
    """With the partners, and with the direction of those couplings re-derived by the rule that fixed it in the first fit,
one of the two sign choices gives 124.8--125.0\\,GeV at two points; the project record has since taken this as its
benchmark. It adds 11--13 items to the direction-blind start, seven of them neither tied to another item nor inert.
After the tuning a doublet point with the triplet field off lies deeper than the selected vacuum; tunnelling into
it is negligible on the subspace computed (bounce action at least 1473 against the 511 needed), which off that
subspace is supported, not proved. During inflation the benchmark's light doublet is tachyonic, and whether its
history survives is undecided at the record's precision: it turns on a matched Higgs mass of about 125.6\\,GeV. In
each case the Higgs mass is fitted, not predicted.""")
# 21
rep("accommodated with Peccei--Quinn breaking (item 3), the ordering comes out right.",
    "accommodated with Peccei--Quinn breaking (item 3), the $(15,2,2)$ ordering comes out right.")
# 18 truncation
rep("""The direction is better controlled (the
two-loop check above), but there is no two-loop effective potential and no two-loop Yukawa running.""",
    """The direction is better controlled (the
two-loop check above), but the depth comparison at that order is on a list of directions, the Yukawa couplings run
at one loop, and there is no two-loop effective potential for the scale.""")
# 8, 23: the start
rep("the most dangerous one, a term that favours\ncolour-rank-one directions with a real $SU(2)_R$ part, must stay",
    "the most dangerous term found, one that favours\ncolour-rank-one directions with a real $SU(2)_R$ part, must stay")
rep("""at $\\lambda_N=0.1$ below about 20\\,\\%. The start comes with two further declared
conditions: no scalar mass terms (classical scale invariance) and no colour-sextet scalar.""",
    """at $\\lambda_N=0.1$ below about 20\\,\\%. The worst direction in the space of start
quartics was not searched for, and parity-odd or Peccei--Quinn-charged departures were not tested. The start comes
with two further declared conditions: no scalar mass terms (classical scale invariance, to a few parts in $10^4$)
and no colour-sextet scalar.""")
# 17 summary
rep("and for $\\lambda_N\\ge0.03$ it is the deepest minimum of the\none-loop potential found.",
    "and, without the $(15,2,2)$, for $\\lambda_N\\ge0.03$ it is the deepest minimum of the\none-loop potential found.")
# 1 and 19: data paragraph
i = s.index("\\paragraph{Data.}")
j = s.index("\\begin{thebibliography}")
s = s[:i] + """\\paragraph{Data.} The computations, frozen protocols and independent referee checks are in the project record,
in the folders \\path{spectral_route_2026-09/notes/gauge_loop_so77_2026-11-05/} and
\\path{gl_mechanisms_2026-11-06/}; the file \\path{NOTE.md} of the second, \\S\\S6--7, summarises the light-Higgs and
neutrino tests. The revision of 25 November rests on an independent audit in the folder
\\path{vacuum_selection_audit_2026-11-24/}: the proof of the proposition (\\path{PROOF_trM4_maximum.md}), the depth
comparison over the grid and the census of representations, each with its own referee report; the two-loop
check, of which a referee checked three coefficients and not the tables; and a reimplementation of the running
from scratch and a literature check, which were not refereed. The referees are instances of the same language model
as the authors' tools; this is not peer review.

""" + s[j:]
# 19 bibliography in order of first citation
i = s.index("\\bibitem{CW73}")
j = s.index("\\end{thebibliography}")
items = {}
for b in s[i:j].split("\\bibitem{")[1:]:
    items[b[:b.index('}')]] = "\\bibitem{" + b
order = ['CDMZ19', 'CW73', 'GW76', 'HLS10', 'HKS22', 'BGZ83', 'KK84']
assert sorted(order) == sorted(items)
s = s[:i] + ''.join(items[k] for k in order) + s[j:]
open(p, 'wb').write(s.replace('\n', '\r\n').encode('ascii'))
print('applied')
