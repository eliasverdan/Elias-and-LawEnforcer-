"""Batch 2 of the restatement submission draft (22 Oct 2026): a RECOMMENDED DEFAULT, not yet decided by the author.

Overlap with the gauge-metric paper (readiness 4.6, S9): the gauge-metric paper is posted first, so the restatement keeps
the statements of Section 2 and cites that paper for the proofs it already carries. To revert, rebuild the draft from
the committed restatement.tex with apply_batch1.py only. Usage: python apply_batch2_overlap.py restatement.tex"""
import sys
from pathlib import Path

tex = Path(sys.argv[1])
s = tex.read_bytes().decode("utf-8")
log = []


def replace_proof_after(anchor, new_proof, tag):
    """Replace the first proof environment that starts at or after `anchor` (which must occur once)."""
    global s
    assert s.count(anchor) == 1, f"{tag}: anchor found {s.count(anchor)} times"
    i = s.index(anchor)
    a = s.index("\\begin{proof}", i)
    b = s.index("\\end{proof}", a) + len("\\end{proof}")
    old_lines = s[a:b].count("\n") + 1
    s = s[:a] + new_proof.strip("\n") + s[b:]
    log.append(f"{tag}: {old_lines} lines -> {new_proof.strip(chr(10)).count(chr(10)) + 1}")


def sub(tag, old, new):
    global s
    assert s.count(old) == 1, f"{tag}: found {s.count(old)} times"
    s = s.replace(old, new)
    log.append(tag)


replace_proof_after(r"\label{lem:quadric}", r"""
\begin{proof}
This is \cite[Lem.~3.1]{GaugeMetric}. For (i), write \(k=(x,y)\in\R^p\times\R^q\) in an orthonormal frame: for unit
\(x\) and \(y\) both \((x,y)\) and \((x,-y)\) are null, and the two conditions force \(Q=\alpha\langle\cdot,\cdot\rangle\).
For (ii), away from the origin the null cone is a real-analytic hypersurface which, for \(n\ge3\), is connected or has
two components exchanged by \(k\mapsto-k\), and \(Q(-k)=Q(k)\).
\end{proof}
""", "lem:quadric proof")

replace_proof_after(r"\begin{proof}[Proof of Theorem~\ref{thm:gauge}]", r"""
\begin{proof}[Proof of Theorem~\ref{thm:gauge}]
This is \cite[Thm.~3.2]{GaugeMetric}, where it is proved in full. In outline: both hypotheses pass to the
antisymmetric part of \(B\), which polarisation in \(k\) and Lemma~\ref{lem:quadric} force to vanish for \(n\ge3\)
(under (b), for every \(n\)). For the symmetric part, Lemma~\ref{lem:quadric} under (a), or the product hypothesis under
(b), gives \(B(k\odot\xi,k\odot\eta)=\mu\,m(k,k)\,m(\xi,\eta)\), with \(m=\langle\cdot,\cdot\rangle\) or \(m=M\), and
polarising in \(k\) determines \(B=\tfrac\mu2G^m_{-1/2}\) on the tensors \(a\odot b\), which span \(V\). For the
converse, a direct computation gives
\[
G^m_\lambda(k\odot\xi,k\odot\eta)=2\,m(k,k)\,m(\xi,\eta)+(2+4\lambda)\,m(k,\xi)\,m(k,\eta).
\]
At \(\lambda=-1/2\) this vanishes for every \(m\)-null \(k\) and has product form for every \(k\). For
\(\lambda\ne-1/2\) neither holds, since the last term is a nonzero form of rank one in \((\xi,\eta)\). All statements
are also checked, exactly where possible (A28).
\end{proof}
""", "thm:gauge proof")

sub("prop:gaugestructure attribution",
    r"""\begin{proof}
(i) and (ii) follow from Theorem~\ref{thm:gauge} and the identity""",
    r"""\begin{proof}
This is \cite[Prop.~4.1]{GaugeMetric}; the argument is short. (i) and (ii) follow from Theorem~\ref{thm:gauge} and the
identity""")

sub("cor:conformalsign attribution",
    r"""\begin{proof}
(i) A totally null subspace meets every definite subspace only in zero, so its dimension is at most the number of
directions of either sign.""",
    r"""\begin{proof}
Parts (i) and (ii) are \cite[Cor.~5.1(i)--(ii)]{GaugeMetric}. (i) A totally null subspace meets every definite subspace
only in zero, so its dimension is at most the number of directions of either sign.""")

replace_proof_after(r"\label{prop:volume}", r"""
\begin{proof}
Parts (i), (iii), (iv) and (v) are \cite[Prop.~7.1(i), (iv), (v) and (vi)]{GaugeMetric}, where they are proved: (i)
from the first two derivatives of \(p\log|\det(g+th)|\), (iii) from \(|\det\Gamma(g)|=|\det g|^{n/2-1}\), (iv) from
\(\tr(g^{-1}T_gh)=(1-\tfrac n2)\tr(g^{-1}h)\), and (v) because the reflection \(\tau_u\) commutes with \(T_g\) and changes
the sign of exactly the components with one index along \(u\). For the eigenspaces in (v): a shift is traceless and odd
under \(\tau_u\), the conformal mode satisfies \(T_gg=-g\) and is even, and a traceless spatial mode or the lapse-like
mode is fixed by both.

(ii) The first derivative gives \(d\,\mathrm{vol}_g(h)=\tfrac12\mathrm{vol}(g)\tr(g^{-1}h)\), while
\(G_{-1/2}(g,h)=(1-\tfrac n2)\tr(g^{-1}h)\), which is \(-\tr(g^{-1}h)\) for \(n=4\); this is
\cite[Prop.~7.1(iii)]{GaugeMetric} at \(n=4\). Since \(G_{-1/2}(g,g)=-4\), the vector \(g\) is not null. Its
stabiliser is therefore \(\so(g^\perp)\), and \(g^\perp=V_0\) has inertia \((6,3)\) by the proof of
Proposition~\ref{prop:inertia}.

All statements are also checked exactly or by rank computation (A27).
\end{proof}
""", "prop:volume proof")

tex.write_bytes(s.encode("utf-8"))
print(len(log), "edits:")
for t in log:
    print("  -", t)
