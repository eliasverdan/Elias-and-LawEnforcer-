"""24 Nov 2026: the referee's fixes to the benchmark edit of tools/apply_benchmark_2026-11-24.py
(working/referee_benchmark_2026-11-24.txt; dispositions in working/DISPOSITIONS_benchmark_2026-11-24.txt).

Replaces the blocks that edit inserted, located by their first and last words (each must occur once), with the
referee's suggested text as adopted, and adds one sentence to Sec. br:sub:pg (item 15):
 F1 Sec. br:sub:glnt: the GL-NT passage (items 2, 4, 10-13, 23).
 F2 Remark sign:neutral: the new text as three paragraphs, with blank lines (items 1-3, 5-6, 8-12, 14, 17-20).
 F3 Table tests:table: the three rows, now RK/BV/RI/LD, AA/IC and VC/IH/IH-R, with daggers (items 1, 3, 5, 7-9, 16, 21).
 F4 Table src:table: Sec. br:sub:glnt and "read with its dated riders" (item 22).
 F5 Sec. br:sub:pg: one sentence after "(Tests~GL-JN3 and~GL-JN4)." (item 15).
Every edit falls after line 1800 of big.tex, so S8's %%BIG ranges (all below 1800) do not move.

Usage: py -3.11 tools/apply_benchmark_fixes_2026-11-24.py [path]. The default is big.tex; then the pre-copy
working/big_before_benchmark_fixes_2026-11-24.tex is written first, and the script refuses if it exists.
"""
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
BIG = os.path.join(ROOT, 'big.tex')
target = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else BIG
s = io.open(target, encoding='utf-8', newline='').read()
assert '\r' not in s, 'CR bytes'


def block(text, first, last):
    """(start, end) of the block from the unique occurrence of `first` to the end of the first `last` after it."""
    assert text.count(first) == 1, ('first', first[:60], text.count(first))
    a = text.index(first)
    b = text.index(last, a) + len(last)
    return a, b


F1_FIRST = r'''window, and on the history surviving inflation;'''
F1_LAST = r'''and~IH-R)~\cite{Record}.'''
F1_NEW = r'''window, and on D5 surviving inflation, which was not computed at the window's points; a pure \(R^2\) scalaron fails.
It removes an exclusion, not an input: the history adds four declared parameters where H2 had one, and the count is
unchanged (\textsf{MB}). The record has since computed the inflation item at the parity-complete benchmark point of
Remark~\ref{sign:neutral}, whose own history (Test~GL-JN4) is of this kind, with its inflaton at threshold. With the
conformal curvature coupling \(\xi=\tfrac16\) that the record gives every scalar, the D5 vev there withstands the
Hubble mass up to a Hubble rate \(H\approx10^{13}\)~GeV; with the inflaton's coupling at threshold the record also
asks for a small-field inflaton, on an argument, not a computation. With an inflaton of the declared classes the
benchmark's light Higgs survives only where its matched Higgs mass is at least about \(125.6\)~GeV, a value the
record's matchings straddle, and with the measured Higgs mass only if the top quark is about \(0.2\)~GeV lighter than
its central value; at central inputs a small-field inflaton whose mass is at least \(4.3\) times the Hubble rate would
keep it (Checks~VC, IH and~IH-R)~\cite{Record}.'''

F2_FIRST = r'''After these tests the record checked the \(124.75\)~GeV point under control~\cite{Record}.'''
F2_LAST = '''None of these checks lowers the count.
'''
F2_NEW = r'''
After these tests the record put the \(124.75\)~GeV point, the benchmark on its parity-complete boundary, through nine
further pre-registered checks, each refereed once~\cite{Record}. Ranked against the five other light-Higgs candidates
of the gauge-loop line, by control, then window, then added items, it is the only one that works under the record's
controls; those controls were written with the candidates' records in view, and its singlet-channel amplitude was not
computed (Ranking~RK). It adds \(11\)--\(13\) items to the shape-neutral start. Two of them were set with the Higgs mass
in view: the direction of its Peccei--Quinn-breaking couplings, which sets the up--down doublet mixing, and the choice
of neutrino fit (Ranking~RK). The partner sign and two small couplings proved inert at the values tested, and the
setting of the rule over the band tested, eight settings that turn the couplings' direction by about \(4\%\); seven
items are then hard, neither tied to another item nor inert (nine if the three portals count separately) (Audit~AA,
Check~IC).

Matched directly to the Standard Model with the two-loop potential, the point stays in the window over
\(0.5\)--\(2\,m_R\) at fixed order, with a thin margin and no vacuum at \(4\,m_R\) (Check~BV). That matching tuned the
light Higgs along the tree light direction, which misses the light doublet of the one-loop potential by
\(0.05\)--\(0.17\)~rad over this range. Along the one-loop direction the record's two-loop running gives
\(124.8\)--\(125.2\)~GeV over \(0.5\)--\(2\,m_R\) for its primary extraction, at least \(2.6\)~GeV inside the window. A
renormalisation-group-improved matching, which runs the couplings with the field at one loop and omits that two-loop
running, gives \(125.3\)--\(126.2\)~GeV over its three scale choices and leaves the window at four times its natural
scale (Checks~LD and~RI).

After the tuning that makes the Higgs light, a doublet point with the D5 field off lies deeper than D5, \(3.8\) times
at \(m_R\), so D5, the lowest of the orbits compared above, is not the deepest point. Tunnelling into it is negligible:
for configurations on the subspace of D5, its mirror and the doublets, with the one-loop potential at fixed couplings,
the bounce action is at least \(1473\), against the \(511\) that survival over the age of the universe needs; off that
subspace this is supported, not proved. After inflation D5 holds with its light Higgs, at one loop, up
to \(T=1.5\times10^{13}\)~GeV, far above the at most \(1.1\times10^{12}\)~GeV that the benchmark's history reaches, so
D5 and its mirror are not re-chosen, provided the field is at D5 when inflation ends. During inflation the light
doublet is tachyonic (Check~VC): with the conformal curvature coupling \(\xi=\tfrac16\) that the record gives every
scalar, and attributes to the spectral action, the response of the D5 vev and a one-loop threshold give it an
effective curvature coupling of about \(-0.04\) to \(-0.06\) at the matching scale. With the one-loop curved-space
potential of the Standard Model, at central inputs and the record's fixed-order two-loop matching, it survives the last
sixty e-folds only for a Hubble rate \(H\le3.15\times10^9\)~GeV, while the benchmark's own history (Test~GL-JN4), with
an inflaton of the declared classes (plateau, quadratic or T-model) at threshold, has \(H\ge6.75\times10^9\)~GeV. What
decides is the Higgs quartic at \(10^{10}\)--\(10^{11}\)~GeV: the history survives where the matched Higgs mass is at
least about \(125.6\)~GeV. The improved matching gives that at two of its three scale choices, by margins of a few
tenths of a GeV that lie inside its own uncertainty. With the measured Higgs mass the history fails at every scale
choice, and would need a top quark about \(0.2\)~GeV (\(0.7\sigma\)) lighter than the central value (Checks~IH
and~IH-R: IH-MARGINAL, IHR-MARGINAL). With such an inflaton and \(\xi=\tfrac16\), whether the benchmark's history
survives inflation is therefore undecided at the record's precision; at central inputs a small-field inflaton whose
mass is at least \(4.3\) times the Hubble rate, which the record already asks for when the inflaton's coupling is at
threshold, or curvature couplings about \(20\%\) from \(\tfrac16\), would keep it. None of these checks lowers the count.

'''

F3_FIRST = r'''RK, BV, RI, LD\newline 22--23~Nov &'''
F3_LAST = r'''\ref{br:sec:thermal}, \ref{sec:sign}\\
'''
F3_NEW = r'''RK, BV, RI, LD\(^\dagger\)\newline 22--23~Nov & Which light-Higgs mechanism works under the record's controls; does the
benchmark stay in the window with direct two-loop matching, with renormalisation-group improvement, and along the
one-loop light direction? & RK: of six candidates, only the parity-complete benchmark of GL-JN4 works under the
record's controls (not a blind test; its singlet-channel amplitude not computed); the candidates reach the window
through a Peccei--Quinn-breaking up--down doublet mixing of about \(0.03\)--\(0.04\) at \(m_R\) (\(0.028\) at the
benchmark), and a stiffer dilaton, the other route, is not shown to work. BV-HOLDS, along the tree light direction:
\(123.2\)--\(125.2\)~GeV over \(0.5\)--\(2\,m_R\) at fixed two-loop order, a thin margin and no vacuum at \(4\,m_R\).
RI-HOLDS: \(124.7\)--\(125.8\)~GeV at two loops over its three scale choices, without the two-loop running; \(113\)~GeV
at four times its natural scale. LD-HOLDS and LD-RI-HOLDS along the one-loop light direction: \(124.8\)--\(125.2\)~GeV
(primary extraction) and \(125.3\)--\(126.2\)~GeV & \ref{sec:sign}\\
AA, IC\(^\dagger\)\newline 23~Nov & Which of the benchmark's added items are hard, and which are inert? & AA: none inert
under the frozen rule; nine hard (eleven with the portals as three numbers). IC: the partner sign and two small
couplings INERT, and the setting of the rule INERT over the tested band, over eleven variants; seven hard items remain
(nine) & \ref{sec:sign}\\
VC, IH, IH-R\(^\dagger\)\newline 23--24~Nov & Is the benchmark's vacuum safe; does its light Higgs survive inflation
with the conformal curvature coupling \(\xi=\tfrac16\) for every scalar? & VC-T-SAFE: a bounce action of at least
\(1473\) against \(511\), on the subspace of D5, its mirror and the doublets, at one loop with fixed couplings (off it
supported, not proved). VC-H-VIOLATED: the light doublet is tachyonic during inflation. IH-MARGINAL: the largest Hubble
rate it survives is \(H_{\max}=3.15\times10^9\)~GeV at central inputs and the fixed-order two-loop matching, against
the \(6.75\times10^9\)~GeV of the benchmark's history; the variations that pass hold \(M_h\) at its measured value.
IHR-MARGINAL: at the renormalisation-group-improved matching \(H_{\max}\) is \(0.51\), \(1.81\) and \(3.26\) times that
rate at its three scale choices; each verdict turns on the matched \(M_h\) against about \(125.6\)~GeV, by margins
inside the matching's own uncertainty, and with the measured \(M_h\) the history fails at every scale choice &
\ref{br:sec:thermal}, \ref{sec:sign}\\
'''

F4A_OLD = r'''Rem.~\ref{sign:neutral} (Tests GL, W5, W5C, W6, GL-W to GL-JN4, B1T; the checks of 22--24~Nov) &'''
F4A_NEW = r'''Rem.~\ref{sign:neutral} (Tests GL, W5, W5C, W6, GL-W to GL-JN4, B1T; the checks of 22--24~Nov); the inflation
item of Sec.~\ref{br:sub:glnt} &'''
F4B_OLD = r'''each with its \file{NOTE.md} and its dispositions file, which takes
precedence.\\'''
F4B_NEW = r'''each with its \file{NOTE.md}, read with its dated riders, and its dispositions file, which
takes precedence.\\'''

F5_OLD = r'''signs the Higgs mass is in the window only by construction (Tests~GL-JN3 and~GL-JN4).'''
F5_NEW = r'''signs the Higgs mass is in the window only by construction (Tests~GL-JN3 and~GL-JN4). For that completion's own
history, Pati--Salam breaking withstands the Hubble mass of inflation, and D5 and its mirror are not re-chosen
afterwards, provided the field is still at D5 when inflation ends, which turns on its light Higgs and, with the
inflaton's coupling at threshold, on a small-field inflaton (Section~\ref{br:sub:glnt},
Remark~\ref{sign:neutral}).'''

if target == BIG:
    pre = os.path.join(ROOT, "../../archive/papers/BIG_complete_construction_superseded/working/big_before_benchmark_fixes_2026-11-24.tex")
    assert not os.path.exists(pre), 'pre-copy exists: restore from it before re-applying'
    io.open(pre, 'w', encoding='utf-8', newline='').write(s)
starts = []
for first, last, new in ((F1_FIRST, F1_LAST, F1_NEW), (F3_FIRST, F3_LAST, F3_NEW)):
    a, b = block(s, first, last)
    starts.append(a)
    s = s[:a] + new + s[b:]
a, b = block(s, F2_FIRST, F2_LAST)
starts.append(a)
assert s[a - 1] == '\n' and s[a - 2] != '\n', 'F2 block not directly after its anchor line'
s = s[:a] + F2_NEW.lstrip('\n') + s[b:]
s = s[:a] + '\n' + s[a:]                     # the blank line before the new paragraphs (item 14)
for old, new in ((F4A_OLD, F4A_NEW), (F4B_OLD, F4B_NEW), (F5_OLD, F5_NEW)):
    assert s.count(old) == 1, ('anchor', old[:60], s.count(old))
    starts.append(s.index(old))
    s = s.replace(old, new)
first_line = min(s[:x].count('\n') + 1 for x in starts)
assert first_line > 1800, 'an edit falls before line 1800 (S8 ranges)'
io.open(target, 'w', encoding='utf-8', newline='').write(s)
print('applied F1-F5 to', target, '; first edit at line', first_line)
