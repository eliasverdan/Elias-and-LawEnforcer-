# 18 Nov 2026. Adds Remark fib:rem:osp ("An orthosymplectic form of (P)") after Remark fib:rem:clifford in S8_src.tex.
# Text: the remark drafted by the referee of the BRST line
#   spectral_route_2026-09/notes/referee_suggestions_2026-11-18/working/REFEREE_OSP.txt, section 9,
# with <k,k> written m(k,k) as elsewhere in S8, and one closing sentence on the cohomology in the Clifford-Weyl module
# (DISPOSITIONS_BRST.txt item B11, with the proof in its 18 Nov addendum). Adds Siegel1988 to assemble.py and one row
# to the sources table.
import io, os, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
src = os.path.join(here, 'S8_src.tex')
pre = os.path.join(here, 'S8_src_pre_osp_2026-11-18.tex')
if not os.path.exists(pre):
    shutil.copyfile(src, pre)
s = io.open(src, encoding='utf-8', newline='').read()
nl = '\r\n' if '\r\n' in s else '\n'
s = s.replace('\r\n', '\n')
anchor = r"""of this remark have been checked numerically and read by separate referees~\cite{Record}.
\end{remark}
"""
new = r"""
\begin{remark}[An orthosymplectic form of (P)]\label{fib:rem:osp}
Let \(U\) be the superspace with \(n\) commuting and two anticommuting directions and metric
\(g^{-1}\oplus\varepsilon\), with \(\varepsilon\) symplectic, and let \(S\) be the graded-symmetric two-tensors on
\(U\) of vanishing supertrace. Its even part is \(V\), embedded by
\(h\mapsto(h,\tfrac12\tr(g^{-1}h)\,\varepsilon^{-1})\), and its odd part is two copies of the covectors, a ghost and
an antighost; this is Siegel's description of the gauge-fixed graviton~\cite[Sec.~4.1, 4.4]{Siegel1988}. Up to a
factor \(S\) carries one form invariant under the orthosymplectic algebra of \(U\), and on \(V\) it is
\(c\,G_{-1/2}\), for every \(n\ge3\). With \(N\) pairs of anticommuting directions the value is \(-1/(2N)\). The odd
generators contracted with a covector \(k\) are the linearised BRST and anti-BRST operators of the
Feynman--de~Donder gauge. Their anticommutators are multiples of \(m(k,k)\), and invariance of the form then makes
their common image, \(N_k\), null for null \(k\). So (P) holds exactly when the internal form is the restriction of
an orthosymplectic-invariant form on the field with its ghosts. This restates the premise and does not remove it:
the symmetry is that of the gauge-fixed theory in this gauge and in no other gauge of the linear de~Donder family,
and the sign of \(c\) still requires the gravitons to be positive. It also does not replace irreducibility: a
two-form field with its ghosts for ghosts and one scalar gives a second ten-dimensional even part of signature
\((6,4)\). Nor does it give the half-spin module an origin. In the module of the Clifford algebra of
\((V,G_{-1/2})\) tensored with polynomials in four commuting ghost variables \(w_\mu\), the operator
\(\sum_\mu c(k\odot e_\mu)\,w_\mu\) is a Koszul differential tensored with the two-dimensional space of
Remark~\ref{fib:rem:clifford}, and its cohomology is that two-dimensional space, one line in each half-spin module,
whether the \(w_\mu\) act by multiplication or by differentiation. The invariant form was checked exactly for
\(3\le n\le6\) and the cohomology to polynomial degree five~\cite{Record}.
\end{remark}
"""
if 'fib:rem:osp' in s:
    print('already applied'); sys.exit(0)
if s.count(anchor) != 1:
    print('anchor count', s.count(anchor)); sys.exit(1)
s = s.replace(anchor, anchor + new, 1)
row_anchor = r"""Section~\ref{fib:sub:source} & \file{source_form_2026-11-18/} (note, scripts, referee report, dispositions)\\
"""
row = r"""Remark~\ref{fib:rem:osp} & \file{referee_suggestions_2026-11-18/} (note, scripts, two referee reports, the file
\file{DISPOSITIONS_BRST.txt})\\
"""
assert s.count(row_anchor) == 1
s = s.replace(row_anchor, row_anchor + row, 1)
io.open(src, 'w', encoding='utf-8', newline='').write(s.replace('\n', nl))
asm = os.path.join(here, 'assemble.py')
a = io.open(asm, encoding='utf-8', newline='').read()
if "'Siegel1988'" not in a:
    anc = " 'Witten1988':"
    assert a.count(anc) == 1
    line = r""" 'Siegel1988': r"W.~Siegel, \emph{Introduction to String Field Theory}, World Scientific, Singapore, 1988, \arxiv{hep-th/0107094}.",""" + ('\r\n' if '\r\n' in a else '\n')
    io.open(asm, 'w', encoding='utf-8', newline='').write(a.replace(anc, line + anc, 1))
print('applied fib:rem:osp')
