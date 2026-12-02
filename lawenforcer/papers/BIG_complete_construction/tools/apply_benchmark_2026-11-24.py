"""24 Nov 2026: write the light-Higgs benchmark's checks of 22-24 Nov into big.tex.

The checks: Ranking RK, Checks BV, RI, LD, IC, VC, IH and IH-R, and Audit AA (record notes under N/, each with its
dispositions file, which takes precedence). Four edits, each anchored on a string that must occur exactly once:
 E1 Section br:sub:glnt (Test GL-NT): "D5 surviving inflation, which was not computed" is replaced by what Checks VC, IH
    and IH-R computed.
 E2 Remark sign:neutral: one paragraph on the checks, after "with added couplings it rises."
 E3 Table tests:table: three rows after the GL-JN to GL-JN4 row.
 E4 Table src:table: the sources of the checks, in the row of Remark sign:neutral.
All edits fall after line 2780 of big.tex; S8 copies big.tex only up to line 1800 (%%BIG a-b%% ranges), so S8 is not
affected.

Usage: py -3.11 tools/apply_benchmark_2026-11-24.py [path]. The default is big.tex; then the pre-copy
working/big_before_benchmark_2026-11-24.tex is written first, and the script refuses if it exists. Another path is
edited in place (a scratch test copy).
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

E1_OLD = r'''window, and on D5 surviving inflation, which was not computed; a pure \(R^2\) scalaron fails. It removes an exclusion, not an
input: the history adds four declared parameters where H2 had one, and the count is unchanged (\textsf{MB}).'''
E1_NEW = r'''window, and on the history surviving inflation; a pure \(R^2\) scalaron fails. It removes an exclusion, not an
input: the history adds four declared parameters where H2 had one, and the count is unchanged (\textsf{MB}). At the
gauge-loop benchmark of Remark~\ref{sign:neutral}, D5 survives inflation up to \(H\approx10^{13}\)~GeV; but with
\(\xi=\tfrac16\) for every scalar its light Higgs survives an inflaton of the declared classes at threshold only where the
matched Higgs mass is at least about \(125.6\)~GeV, a value the record's matchings straddle (Checks~VC, IH
and~IH-R)~\cite{Record}.'''

E2_ANCHOR = r'''Higgs mass is fitted, not predicted, and the count of declared inputs does not fall; with added couplings it rises.
'''
E2_NEW = E2_ANCHOR + r'''After these tests the record checked the \(124.75\)~GeV point under control~\cite{Record}. Ranked against the record's
other light-Higgs mechanisms by control, window and added items, it is the only one that works (Ranking~RK). It adds
\(11\)--\(13\) items; once the partner sign, the setting of the rule and two small couplings proved inert, seven of them
are hard (nine if the three portals count separately), and two levers are set with the Higgs mass in view (Audit~AA,
Check~IC). Matched directly to the Standard Model with the two-loop potential, it stays in the window over
\(0.5\)--\(2\,m_R\) at fixed order, with a thin margin and no vacuum at \(4\,m_R\) (Check~BV). The tree light direction
misses the light doublet of the one-loop potential by \(0.05\)--\(0.17\)~rad; along the latter the record's two-loop
running gives \(124.8\)--\(125.2\)~GeV over \(0.5\)--\(2\,m_R\), and the RG-improved matching \(125.3\)--\(126.2\)~GeV over
its three scale choices (Checks~LD and~RI). Tunnelling into the deeper doublet vacuum is negligible, with a bounce action
of at least \(1473\) against the \(511\) needed, and after inflation D5 is kept up to \(T=1.5\times10^{13}\)~GeV
(Check~VC). During inflation, with \(\xi=\tfrac16\) for every scalar, the response of the D5 vev makes the light doublet
tachyonic, with an effective curvature coupling of about \(-0.04\) to \(-0.06\) at the matching scale. With the one-loop
curved-space potential of the Standard Model it survives the last sixty e-folds only for \(H\le3.2\times10^9\)~GeV at the
record's fixed-order two-loop matching, while the history of Test~GL-NT, with an inflaton of the declared classes at
threshold, needs at least \(6.7\times10^9\)~GeV. What decides is the Higgs quartic at \(10^{10}\)--\(10^{11}\)~GeV: the
history survives where the matched Higgs mass is at least about \(125.6\)~GeV. The RG-improved matching gives that at two
of its three scale choices, by margins of a few tenths of a GeV that lie inside its own uncertainty; with the measured
Higgs mass the history fails at every scale choice and would need a top quark about \(0.2\)~GeV lighter than the central
value (Checks~IH and~IH-R, both MARGINAL). Whether the benchmark's history survives inflation is therefore undecided at
the record's precision. None of these checks lowers the count.
'''

E3_ANCHOR = r'''one factor fitted to \(M_h\), which the same rules label (re-tuned~2) & \ref{sec:sign}\\
'''
E3_NEW = E3_ANCHOR + r'''RK, BV, RI, LD\newline 22--23~Nov & Which light-Higgs mechanism works under control; does the benchmark stay in the
window with direct two-loop matching, with RG improvement, and along the one-loop light direction? & RK: only the
parity-complete benchmark of GL-JN4 works; its shared lever is \(E\approx0.03\)--\(0.04\), and the dilaton's stiffness is
the other, open one. BV-HOLDS: \(123.2\)--\(125.2\)~GeV over \(0.5\)--\(2\,m_R\) at fixed two-loop order, a thin margin
and no vacuum at \(4\,m_R\). RI-HOLDS: \(124.7\)--\(125.8\)~GeV. LD-HOLDS and LD-RI-HOLDS along the one-loop light
direction: \(124.8\)--\(125.2\) and \(125.3\)--\(126.2\)~GeV & \ref{sec:sign}\\
IC\newline 23~Nov & Which of the benchmark's added items are inert? & The partner sign, the setting of the rule and two
small couplings are inert over eleven variants; seven hard items remain & \ref{sec:sign}\\
VC, IH, IH-R\newline 23--24~Nov & Is the benchmark's vacuum safe; does its light Higgs survive inflation with
\(\xi=\tfrac16\)? & VC-T-SAFE: a bounce action of at least \(1473\) against \(511\). VC-H-VIOLATED: the light doublet is
tachyonic during inflation. IH-MARGINAL: \(H_{\max}=3.15\times10^9\)~GeV at the fixed-order two-loop matching, against
the \(6.75\times10^9\)~GeV needed; the variations that pass hold \(M_h\) at its measured value. IHR-MARGINAL: at the
RG-improved matching \(H_{\max}\) is \(0.51\), \(1.81\) and \(3.26\) times the rate needed at its three scale choices;
each verdict turns on the matched \(M_h\) against about \(125.6\)~GeV, by margins inside the matching's own uncertainty,
and with the measured \(M_h\) each fails & \ref{br:sec:thermal}, \ref{sec:sign}\\
'''

E4A_OLD = r'''Rem.~\ref{sign:neutral} (Tests GL, W5, W5C, W6, GL-W to GL-JN4, B1T) &'''
E4A_NEW = r'''Rem.~\ref{sign:neutral} (Tests GL, W5, W5C, W6, GL-W to GL-JN4, B1T; the checks of 22--24~Nov) &'''
E4B_OLD = r'''\file{N/fermion_number_fix_2026-11-11/REPORT.txt} and \file{N/qg_eft_statement_2026-11-11/REPORT.txt}, each with its
dispositions file.\\
'''
E4B_NEW = r'''\file{N/fermion_number_fix_2026-11-11/REPORT.txt} and \file{N/qg_eft_statement_2026-11-11/REPORT.txt}, each with its
dispositions file. For the checks of 22--24~Nov (RK, AA, BV, RI, LD, IC, VC, IH, IH-R):
\file{N/higgs_mechanism_ranking_2026-11-22/}, \file{N/added_items_audit_aa_2026-11-23/},
\file{N/benchmark_check_bv_2026-11-22/}, \file{N/rg_improved_matching_ri_2026-11-23/},
\file{N/light_direction_ld_2026-11-23/}, \file{N/inertness_checks_ic_2026-11-23/},
\file{N/vacuum_caveats_vc_2026-11-23/}, \file{N/inflation_higgs_ih_2026-11-24/} and
\file{N/inflation_ri_ihr_2026-11-24/}, each with its \file{NOTE.md} and its dispositions file, which takes
precedence.\\
'''

EDITS = [(E1_OLD, E1_NEW), (E2_ANCHOR, E2_NEW), (E3_ANCHOR, E3_NEW), (E4A_OLD, E4A_NEW), (E4B_OLD, E4B_NEW)]
for i, (old, new) in enumerate(EDITS):
    n = s.count(old)
    assert n == 1, f'edit {i}: anchor found {n} times'
if target == BIG:
    pre = os.path.join(ROOT, "../../archive/papers/BIG_complete_construction_superseded/working/big_before_benchmark_2026-11-24.tex")
    assert not os.path.exists(pre), 'pre-copy exists: restore from it before re-applying'
    io.open(pre, 'w', encoding='utf-8', newline='').write(s)
first = min(s.index(old) for old, _ in EDITS)
assert s[:first].count('\n') + 1 > 2780, 'an edit falls before line 2780 (S8 ranges)'
for old, new in EDITS:
    s = s.replace(old, new)
io.open(target, 'w', encoding='utf-8', newline='').write(s)
print('applied', len(EDITS), 'edits to', target, '; first edit at line', s[:first].count('\n') + 1)
