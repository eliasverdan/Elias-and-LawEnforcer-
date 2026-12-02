"""Add the conformal / Clifford form of (P) to Section 2.3 of tools/S8_src.tex (17 Nov 2026)."""
import pathlib, shutil
P = pathlib.Path(__file__).resolve().parent / 'S8_src.tex'
shutil.copy(P, P.with_name('S8_src_pre_clifford_2026-11-17.tex'))
s = P.read_text(encoding='utf-8')

OLD = r"""the choice of variables (Remark~\ref{fib:chain}). The first adds support. Neither derives (P).
"""
NEW = OLD + r"""
\begin{remark}[A conformal form of (P)]\label{fib:rem:clifford}
By~\eqref{fib:star}, at \(\lambda=-1/2\) the gauge map \(\xi\mapsto k\odot\xi\) satisfies
\(G_{-1/2}(k\odot\xi,k\odot\zeta)=2\,m(k,k)\,m(\xi,\zeta)\) for every \(k\), null or not: it is conformal from the
covectors, with the form \(m\), into \((V,G_{-1/2})\), with factor \(2\,m(k,k)\). For \(\lambda\ne-1/2\) the last term
of~\eqref{fib:star} is of rank one and not a multiple of \(m\), so within the DeWitt family the gauge maps are
conformal exactly at \(\lambda=-1/2\); (P) is the case of null \(k\), where the factor vanishes. In the Clifford
algebra of \((V,G_{-1/2})\), with \(c(v)^2=G_{-1/2}(v,v)\), this reads
\[
c(k\odot\xi)\,c(k\odot\zeta)+c(k\odot\zeta)\,c(k\odot\xi)=4\,m(k,k)\,m(\xi,\zeta).
\]
For a null \(k\) the four operators \(c(k\odot e_\mu)\) therefore anticommute and square to zero, and the spinor
module is the exterior algebra on the gauge plane \(N_k\) tensored with a two-dimensional space, as for any maximal
choice of anticommuting null directions in a space of signature \((6,4)\) with a positive plane left over. The
spinors annihilated by all four form one line in each half-spin module, of helicity \(\mp1\). We use this only as a
restatement of (P), and in Section~\ref{scope:sub:bridge} as a description of the half-spin module under the
connection that the metric induces. The statements have been checked numerically~\cite{Record} and have not been
refereed.
\end{remark}
"""
assert s.count(OLD) == 1, s.count(OLD)
s = s.replace(OLD, NEW)
P.write_text(s, encoding='utf-8', newline='\n')
print('clifford remark applied')
