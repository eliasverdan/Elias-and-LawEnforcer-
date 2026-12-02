"""Add the Test SD remark (wording of DISPOSITIONS_SD.txt) after Remark scope:rem:minimal in tools/S8_src.tex (17 Nov 2026)."""
import pathlib, shutil
T = pathlib.Path(__file__).resolve().parent
P = T / 'S8_src.tex'
shutil.copy(P, P.with_name('S8_src_pre_sd_2026-11-17.tex'))
shutil.copy(T.parent / 'S8.tex', T.parent / 'S8_pre_sd_2026-11-17.tex')
s = P.read_text(encoding='utf-8')

OLD = r"""computer in exact arithmetic for ranks \(1\) to \(18\) and by an independent reader~\cite{Record}.
\end{remark}
"""
NEW = OLD + r"""
\begin{remark}[Other spacetime dimensions]\label{scope:rem:dimension}
The condition of Remark~\ref{scope:rem:minimal} can be asked in any dimension. For one graviton on
\(\R^{1,D-1}\) the Feynman-gauge form \(\operatorname{tr}(h^2)-\tfrac12(\operatorname{tr}h)^2\) on symmetric tensors
has signature \((D(D-1)/2,\,D)\) for \(D\ge3\), and pure-gauge symbols of null momentum are null for every \(D\). The
half-spin module is a complex representation of \(\Spin(D(D-1)/2)\times\Spin(D)\) if and only if \(D\equiv4\) mod~\(8\).
For those \(D\) it has no perturbative anomaly, gauge, gravitational or mixed, when read as \(D\)-dimensional Weyl
fermions, because an orthogonal algebra of rank \(r\) has no invariant polynomial of odd degree below \(r\). So four
is the first dimension in which the fibre of a single graviton carries complex spinors. In four dimensions the same
holds for either Lorentzian signature and fails for the Euclidean and split ones, whose forms have signatures
\((9,1)\) and \((5,5)\).

This is a consistency remark and does not derive the dimension. \(D=12\) and \(D=20\) satisfy the same condition.
The statement is for the graviton alone: with two added scalars it holds in eight dimensions. It uses the negative
trace mode of the Feynman-gauge form. The theorems of this paper are proved in four dimensions only, and for
\(D\ne4\) no global anomaly was examined. The statement has been checked by computer for \(2\le D\le24\) and by an
independent reader~\cite{Record}.
\end{remark}
"""
assert s.count(OLD) == 1, s.count(OLD)
P.write_text(s.replace(OLD, NEW), encoding='utf-8', newline='\n')
print('SD remark applied')
