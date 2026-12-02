# 18 Nov 2026 (author: "do whatever you think is best"). Answers the journal report's revision items 2 and 3:
# the Feynman form (Theorem B) leads in the abstract, the introduction and the conclusion (blocks E1-E3 of
# spectral_route_2026-09/notes/source_form_2026-11-18/working/REFEREE_SF.txt, the theorem boxes and their letters kept),
# and the tension between (A1)/(N0) and internal symmetry is stated in one place in the introduction and the conclusion.
import io, os, re, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
repo = os.path.abspath(os.path.join(here, '..', '..', '..'))
rep = io.open(os.path.join(repo, "code/studies/source_form_2026-11-18/working/REFEREE_SF.txt"),
              encoding='utf-8').read().replace('\r\n', '\n')
anch = io.open(os.path.join(repo, "code/studies/source_form_2026-11-18/working/referee_sf/anchors.txt"),
               encoding='utf-8').read().replace('\r\n', '\n')
def block(name):
    m = re.search(r'^----- BEGIN LATEX ' + name + r'\n(.*?)\n----- END LATEX ' + name + r'$', rep, re.M | re.S)
    assert m, name
    return m.group(1)
src = os.path.join(here, 'S8_src.tex')
pre = os.path.join(here, 'S8_src_pre_lead_2026-11-18.tex')
if not os.path.exists(pre):
    shutil.copyfile(src, pre)
s = io.open(src, encoding='utf-8', newline='').read()
nl = '\r\n' if '\r\n' in s else '\n'
s = s.replace('\r\n', '\n')
def rep1(a, b):
    global s
    if s.count(a) != 1:
        print('anchor count', s.count(a), ':', a[:80]); sys.exit(1)
    s = s.replace(a, b, 1)

# E1: abstract
old_e1 = r"""them. Our main result is a conditional uniqueness theorem. Let one generation be a half-spin module of the
internal space, and let the gauge directions of that space be null with a positive physical quotient. At a flat
point, and at the level of symbols, if those gauge directions are the ones of the diffeomorphisms acting on the
section built from the metric, then the internal space is the space of metric variations, with \(\lambda=-1/2\) and
signature \((6,4)\). The distinguishing principle is that the pure-gauge directions of the internal space are those
of the diffeomorphisms and of nothing else. It is a premise, and we do not derive it. A second form of the theorem replaces it: if the gauge directions are
those of any free, massless, second-order gauge theory whose gauge symmetry is irreducible, with no field absent
from the action, in a Feynman gauge whose kinetic form is the internal form, then that theory is linearised
gravity. The signature then has known consequences. The compact type is Pati--Salam, a"""
e1 = block('E1').replace("We derive neither premise. The signature then",
                         "We derive neither premise. Both statements concern free fields at a flat point; curved\nbackgrounds and interactions are not treated. The signature then")
assert "curved" in e1
rep1(old_e1, e1)
# E2, E3: conclusion
old_e2 = r"""physical modes leaves six. Parity removes the de~Sitter module. Under the premises of Theorem~\ref{intro:main}, what singles out the space of metrics
is that its gauge directions are those of the diffeomorphisms: then the internal space is the space of metric variations, the
DeWitt parameter is \(-1/2\), the signature is \((6,4)\), the compact type is Pati--Salam, reflection is left--right
parity, and a pure vacuum leaves the Standard Model. The premises are stated, and they are not derived. Within them,"""
rep1(old_e2, block('E2'))
old_e3 = r"""of spacetime. It shows that, among the six internal spaces that pass (A1)--(A4), the space of metric variations is the
one whose gauge directions are those of the diffeomorphisms. It is also the only one whose form \(B\) is the kinetic
form, in a Feynman gauge, of an irreducible second-order free gauge theory with positive physical modes."""
rep1(old_e3, block('E3') + r"""

One tension remains, and it limits what the result means physically. The Lorentz action on the internal space is what
separates the space of metrics from the internal space of ordinary unification. The same action keeps the symmetry
algebra of the fibre from being an internal symmetry, so the gauge bundle is separate from the fibre, and the fermion
bundle shares with the fibre a Clifford module and an isomorphism class and nothing else
(Sections~\ref{intro:sub:not} and~\ref{scope:sub:bridge}). The property that selects the space of metrics is the
property that severs its link to the gauge group.""")

# introduction
rep1(r"""Our answer is the relation between the gauge directions of the internal space and the diffeomorphism group. We do not""",
     r"""Our answer has two forms. In one, the internal form is the kinetic form of a free gauge theory with an irreducible
symmetry, and the metric and the diffeomorphisms follow. In the other, the gauge directions of the internal space are
assumed to be those of the diffeomorphisms. We do not""")
rep1(r"""\subsection{The main result}""", r"""\subsection{The main results}""")
rep1(r"""(Theorem~\ref{wn:thm:six}), so (A5) is the premise that carries the result.""",
     r"""(Theorem~\ref{wn:thm:six}), so (A5) is the premise that carries the result. It is close to the conclusion: it
comes near to saying that the internal degrees of freedom are those of the metric (Remark~\ref{wn:rem:status}).
Theorem~\ref{intro:mainB} below does not name the metric, and we regard it as the stronger statement. Neither theorem
is a corollary of the other: Theorem~\ref{intro:main} assumes no dynamics, and Theorem~\ref{intro:mainB} assumes no
diffeomorphisms.""")
rep1(r"""\subsection{What the paper does not claim, and prior work}""",
     r"""\subsection{What the paper does not claim, and prior work}\label{intro:sub:not}""")
rep1(r"""of families. These are treated, as declared inputs, in the complete account~\cite{Big}.""",
     r"""of families. These are treated, as declared inputs, in the complete account~\cite{Big}.

One tension should be stated in one place. Premise (A1) asks that spacetime act nontrivially on the internal space,
and that is what distinguishes the space of metrics from the internal space of ordinary unification, on which
spacetime does not act. The same action prevents the symmetry algebra of the fibre from serving as an internal
symmetry. No part of \(\so(6,4)\) commutes with the Lorentz image. The Pati--Salam subalgebra is selected by a
polarisation, which needs an observer (Definition~\ref{type:polarisation}). A Pati--Salam group acting on the fibre
would act on the graviton polarisations, so its bundle is taken to be separate from the fibre
(Remark~\ref{wn:rem:status}). After that separation the fermion bundle shares with the fibre its Clifford module and
an isomorphism class, and nothing else (Section~\ref{scope:sub:bridge}). So the property that selects the space of
metrics is the property that severs its physical link to the gauge group. The statement that the internal space is
the space of metrics is a statement about a module and its quadratic form. It does not say that the gauge fields or
the fermions of nature live on that space.""")
io.open(src, 'w', encoding='utf-8', newline='').write(s.replace('\n', nl))
print('ok')
