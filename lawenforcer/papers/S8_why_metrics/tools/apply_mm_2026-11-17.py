"""Add the Test MM remark (wording of DISPOSITIONS_MM.txt) to Section 8.2 of tools/S8_src.tex, and the reference
Witten1982 to tools/assemble.py (17 Nov 2026)."""
import pathlib, shutil
T = pathlib.Path(__file__).resolve().parent
P = T / 'S8_src.tex'
shutil.copy(P, P.with_name('S8_src_pre_mm_2026-11-17.tex'))
s = P.read_text(encoding='utf-8')

OLD = r"""premise is the subject of Section~\ref{scope:sub:bridge}.
\end{enumerate}
"""
NEW = OLD + r"""
\begin{remark}[The half-spin premise and minimal anomaly-free spinors]\label{scope:rem:minimal}
Premise (A2) uses the observed family. Part of what it selects can be stated without it. For a quadratic space of
signature \((p,q)\) let \(K\) be the image of \(\Spin(p)\times\Spin(q)\) in \(\Spin(p,q)\), and read one half-spin
module (for odd rank, the spinor module) as left-handed Weyl fermions with all of \(K\) gauged. This module is a
complex representation of \(K\), with no invariant bilinear form, and has neither a perturbative anomaly nor the
global \(\SU(2)\) anomaly~\cite{Witten1982}, exactly when \(p\) and \(q\) are even, \(p+q\equiv2\) mod~\(4\) and
\(p+q\ge10\). So the smallest such spaces have rank ten, with signatures \((10,0)\), \((8,2)\), \((6,4)\), \((4,6)\),
\((2,8)\), \((0,10)\). This is the classical fact that \(\so(10)\) is the smallest orthogonal algebra with a complex
anomaly-free spinor~\cite{Georgi1975,FritzschMinkowski1975}, read through its branching to \(\so(p)\oplus\so(q)\).
Of the six, three are sums of the polarisation spaces of gravitons, Maxwell fields and scalars with positive
physical modes: ten scalars, with \(K=\Spin(10)\); two Maxwell fields and two scalars, with
\(K=(\Spin(8)\times\Spin(2))/\Z_2\) and matter \(\mathbf8_s(+\tfrac12)\oplus\mathbf8_c(-\tfrac12)\); and one graviton,
with the Pati--Salam group and \((\mathbf4,\mathbf2,\mathbf1)\oplus(\bar{\mathbf4},\mathbf1,\mathbf2)\). For the
Pati--Salam group in the global form of Section~\ref{sec:global} that module and its conjugate are the only sets of
irreducible representations of total dimension below \(32\) that admit no mass term and have no anomaly; for the
simply connected group there are many smaller ones.

We do not use this in place of (A2), for four reasons. Minimality of the rank is a premise, and it does the work that
the observed family does in (A2): ranks \(14\) and \(18\) also qualify, and at rank \(14\) a graviton with four
scalars gives \(\Spin(10)\times\Spin(4)\) with two families. The statement depends on the notion of chirality: if
only a mass term is excluded, a pseudoreal module is admitted, and further signatures qualify, among them \((7,3)\)
and, at ranks \(11\) and \(12\), a graviton with one or two scalars; rank ten remains the smallest and its three
cases are unchanged. The hypercharge is not obtained, since every combination of \(B-L\) and \(T_{3R}\) is free of
anomalies on the module, so the embedding clause of (A2) remains an input. And the criteria were fixed with the
answer known. Global anomalies other than the one cited were not examined. The statement has been checked by
computer in exact arithmetic for ranks \(1\) to \(18\) and by an independent reader~\cite{Record}.
\end{remark}
"""
assert s.count(OLD) == 1, s.count(OLD)
s = s.replace(OLD, NEW)
P.write_text(s, encoding='utf-8', newline='\n')

A = T / 'assemble.py'
a = A.read_text(encoding='utf-8')
anchor = " 'Witten1988':"
assert a.count(anchor) == 1
a = a.replace(anchor, " 'Witten1982': r\"E.~Witten, \\emph{An SU(2) anomaly}, Phys.\\ Lett.\\ B 117 (1982) 324, \\doi{10.1016/0370-2693(82)90728-6}.\",\n" + anchor)
A.write_text(a, encoding='utf-8', newline='\n')
print('MM remark applied')
