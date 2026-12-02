# 18 Nov 2026. Cites J. W. Barrett, "Commuting Clifford actions", arXiv:2405.08716 (read in full at source, v2, on
# 18 Nov) in S4 (three places) and in big.tex (one sentence in the related-work paragraph, added inside an existing
# line so that no line number of big.tex before the bibliography changes; S8's %%BIG%% ranges are unaffected).
import io, os, shutil, sys
here = os.path.dirname(os.path.abspath(__file__))
root = os.path.abspath(os.path.join(here, '..', '..'))
BIB = r"\bibitem{Barrett2024} J.~W.~Barrett, \emph{Commuting Clifford actions}, \arxiv{2405.08716} (2024)."
def edit(path, pre, pairs):
    if not os.path.exists(pre):
        shutil.copyfile(path, pre)
    s = io.open(path, encoding='utf-8', newline='').read()
    if 'Barrett2024' in s:
        print('already applied:', os.path.basename(path)); return
    nl = '\r\n' if '\r\n' in s else '\n'
    s = s.replace('\r\n', '\n')
    for old, new in pairs:
        if s.count(old) != 1:
            print('anchor count', s.count(old), repr(old[:60])); sys.exit(1)
        s = s.replace(old, new, 1)
    io.open(path, 'w', encoding='utf-8', newline='').write(s.replace('\n', nl))
    print('edited', os.path.basename(path))

# ---- S4
d4 = os.path.join(root, "S4_lorentzian_real_structure")
a1 = r"""\cite{BochniakSitarz} and for Pati--Salam models \cite{BWZ}, twisted spectral triples \cite{DFLM,MartinettiSingh} and the Wick
rotation \cite{DKL}."""
n1 = a1 + r""" In the Euclidean setting Barrett \cite{Barrett2024} builds spectral triples for the Pati--Salam model from
commuting actions of \(\Cl(4,0)\) and \(\Cl(0,6)\) on \(\C^4\otimes\C^8\): the algebra is the sum of the even parts of
the two Clifford algebras, the Dirac operators are the Hermitian odd elements of the first, and the quadratic
monomials in the generators of both give the Dirac spinor representation of the compact \(\Spin(10)\)."""
a2 = r"""Clifford-compatible real structures and \(\chi_\pm\) are the two uniform Krein forms of \cite{BBB2018}."""
n2 = a2 + r"""
That the Pati--Salam finite space is a tensor product of Clifford modules of ranks six and four, with the algebra in
the even parts, is in \cite{Barrett2024}, for commuting actions and the compact \(\Spin(10)\). We use the graded
product, of inertia \((6,4)\), and what we add under (a) is the list of its real structures and Krein forms."""
a3 = r"""transpose sign is \(\kappa_F\). We do not use this."""
n3 = a3 + r""" An action of the compact \(\Spin(10)\) on this module that contains the
Pati--Salam group is constructed from the two Clifford actions in \cite{Barrett2024}; it is related to the generators
\(\Gamma_a\) by factors of \(i\) and a chiral phase."""
a4 = r"""\bibitem{vdD} K.~van den Dungen,"""
n4 = BIB + "\n" + a4
edit(os.path.join(d4, 'S4.tex'), os.path.join(d4, 'S4_pre_barrett2024_2026-11-18.tex'), [(a1, n1), (a2, n2), (a3, n3), (a4, n4)])

# ---- BIG
db = os.path.join(root, 'BIG_complete_construction')
b1 = r"""collaborators~\cite{CC2007,CCvS2013}. Karimi Khozani found"""
m1 = r"""collaborators~\cite{CC2007,CCvS2013}. Barrett builds spectral triples for the Pati--Salam model from commuting actions of two Clifford algebras, of ranks four and six, with an action of the compact \(\Spin(10)\)~\cite{Barrett2024}. Karimi Khozani found"""
big = os.path.join(db, 'big.tex')
n0 = io.open(big, encoding='utf-8', newline='').read().count('\n')
edit(big, os.path.join(db, "../../archive/papers/BIG_complete_construction_superseded/working/big_before_barrett2024_2026-11-18.tex"), [(b1, m1)])
assert io.open(big, encoding='utf-8', newline='').read().count('\n') == n0
p = os.path.join(here, 'refs_verified.tex')
r = io.open(p, encoding='utf-8').read()
if 'Barrett2024' not in r:
    io.open(p, 'a', encoding='utf-8', newline='\n').write(('' if r.endswith('\n') else '\n') + BIB + '\n')
    print('bibitem added to refs_verified.tex')
