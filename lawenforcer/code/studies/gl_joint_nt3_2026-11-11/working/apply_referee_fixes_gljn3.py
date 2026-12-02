# Appends the corrections after refereeing (11 Nov 2026) to five text files. Main session.
# Run once from anywhere. Refuses to append twice. Binary writes; LF kept; refuses files that hold CR.
import hashlib
import os
import sys

sys.stdout.reconfigure(encoding='utf-8')
HERE = os.path.dirname(os.path.abspath(__file__))
N = os.path.normpath(os.path.join(HERE, '..', '..'))
J3 = os.path.join(N, 'gl_joint_nt3_2026-11-11')
PP = os.path.join(N, 'parity_partner_check_2026-11-11')
TB = os.path.join(N, 'theta_bar_scoping_2026-11-11')

PROTOCOL = """
CORRECTIONS AFTER REFEREEING (2026-11-11, by the main session; nothing above the marker is edited and no stored
  number changes; referee report working/referee_gljn3.txt; working/DISPOSITIONS_GLJN3.txt takes precedence over
  this file and over the report; the text before these corrections is GLJN3_PROTOCOL_before_referee_fixes.txt)
  The referee's verdict on the word: STANDS WITH CHANGES (1 MUST-FIX, 6 SHOULD-FIX, 7 MINOR). The changes are to
  what the word is said to mean.
  [R-M1] "The parity-invariant (completed) boundary" (s.1, s.3.2, s.8 item 4, s.9 and the VERDICT above) is to be
    read as "the completion of the record's parity (Phi -> Phi^dagger) with real couplings and tied signs". PQ is
    exact on the gauge and Yukawa side, so parity is defined only up to a PQ rotation and fixes the partners up to
    one common phase. With real couplings there are two completions: tied signs (this test) and opposite signs.
    At sAF = 1 with the fit re-solved the referee finds 115.65 GeV (tied) and 135.29 GeV (opposite) at K1; 115.89
    and 135.34 at A. The word stands for the completion that s.3.2 names. The list of declared items (s.9) gains
    one: the common phase of the partners, here 0. Post hoc, indicative (the referee's): the same S2b step on the
    opposite-sign completion is accepted at sAF 1.0257 (a 1.3226, 125.97 GeV); no ORDER and no neutrino side.
  [R-S2] "Tuned" (s.8 item 3; VERDICT (5)) is to be read as "fitted to M_h": one number for one observable, d ln
    M_h / d ln sAF = -2.90. N3 holds by construction (S2b's target). The label "(re-tuned 2)" is unchanged.
  [R-S3] "In the window" is a statement in the frozen convention at mu = m_R only. With the scale of B varied the
    row is 123.30-128.40 GeV over 0.5-2 m_R at K1 and leaves the window above 1.93 m_R (K2: 1.72 m_R).
  [R-S4] "A's direction kept" (s.3.2, s.8 item 4) is a choice: GL-HE solved that direction for a boundary without
    partners. Post hoc, indicative (the referee's): at sAF = 1, b84 alone x 1.5186 (partner tied) gives a 0.9732,
    124.98 GeV, tan beta 0.568: GL-JN2's stored K1 again. The accepted point is one member of a family (sAF,
    b84) fitted to M_h, chosen by the order of S2b's rule (sAF first; the b84 stage offers 0.8-1.2 only).
  [R-S6] "D5 first" (s.1 N2, s.8 item 7) is to be read as "the parity pair {D5, mirror} is the lowest orbit
    found". The two ends with both triplets are saddles (3 and 11 negative directions; the referee). The Phi-only
    end at +5.749e-3 is a second local minimum. The referee's 77 starts with another seed confirm the search.
  [R-m1] All pinned code files were saved at 14:54:45-47Z, after the controls of s.7 ran (14:35-14:52Z); the
    control outputs carry the stub's hash only. That the controls ran with the pinned gljn3_eng.py cannot be
    shown from files. The decisive jobs assert the pins; the referee's own code reproduces C2 and C4.
  [R-m2] The sAF interval's edges are interpolated: ESTIMATE (quadratic [0.970217, 0.986591], quartic [0.970213,
    0.986595], linear [0.970139, 0.986513]).
  [R-m3] D3's "unusable at sAF = 1" is the fit range of the exact-spectra variant reaching a level crossing with
    the second doublet (at b about 0.10), not a failure of the matching; the second doublet's whole share of M_h
    at K1 is 0.045 GeV.
  [R-m4] (iv): the referee's read-out is +0.0323136 against +0.0323036 here; quote +0.0323.
  [R-m7] A second root of the fit at K1's sAF was looked for by the referee: none on a/a_K1 in [0.2, 4]
    (NUMERICAL).
"""

REPORT = """
=====================================================================================================================
12. CORRECTIONS AFTER REFEREEING (11 Nov 2026, by the main session)
=====================================================================================================================
Referee report: working/referee_gljn3.txt (1 MUST-FIX, 6 SHOULD-FIX, 7 MINOR; verdict on the word: STANDS WITH
CHANGES; no stored number found wrong). working/DISPOSITIONS_GLJN3.txt takes precedence over this report. The
text before these corrections is working/GLJN3_REPORT_before_referee_fixes.txt. Tags [C-..] above point here.
[C-M1] "The parity-invariant boundary" is one of two. PQ is exact on the gauge and Yukawa side, so left-right
  parity is defined only up to a PQ rotation and fixes the partners up to one common phase. With real couplings
  there are two completions: tied signs (this test, Check PP) and opposite signs. At sAF = 1 with the fit
  re-solved [the referee's, COMPUTER-ASSISTED]:
      K1:  tied a 0.6038, M_h(dK1) 115.65 GeV;  opposite a 1.6845, 135.29 GeV      A:  115.89;  135.34 GeV
  Both leave the window, on opposite sides. The word stands for the completion the frozen rule names: "the
  completion of the record's parity (Phi -> Phi^dagger) with real couplings and tied signs". The list of s.7 gains
  one declared item, the common phase of the partners (here 0; with real couplings the alternative is pi), and
  "[new entries, no new number]" is struck. Post hoc, indicative (the referee's): the S2b step on the
  opposite-sign completion is accepted at sAF 1.0257 (a 1.3226, 125.97 GeV, margin 0.0455, (iv) +0.0373); no
  ORDER search and no neutrino side there. By continuity a CP-violating partner phase should hold the window at
  sAF = 1 with the amplitude alone [ARGUED; not computable with the engine's real light fit].
[C-S2] s.0 item 3 and s.7: for "tuned" read "fitted to M_h" (d ln M_h / d ln sAF = -2.90; one number for one
  observable). N3 is the condition that fixes sAF, not a requirement the point meets.
[C-S3] "In the window" holds in the frozen convention at mu = m_R. With the scale of B varied the row is
  123.30-128.40 GeV over 0.5-2 m_R at K1; it leaves the window above 1.93 m_R (K1) and 1.72 m_R (K2).
[C-S4] s.0 item 6: the accepted point is one member of a family (sAF, b84) fitted to M_h, chosen by the order of
  S2b's rule. Post hoc, indicative (the referee's): on this completion at sAF = 1, b84 alone x 1.5186 (partner
  tied) gives a 0.9732, 124.98 GeV, tan beta 0.568, k 1.14458, second doublet 0.0146: GL-JN2's stored K1 again to
  0.2 % and 0.06 GeV. No ORDER search and no neutrino side there. Neither route lowers the count.
[C-S6] s.0 item 5 and s.2: "D5 first" reads "the parity pair {D5, mirror} is the lowest orbit found" (degenerate
  at tree level and at one loop). The ends with both triplets are saddles (3 and 11 negative directions); the
  Phi-only end at +5.749e-3 is a second local minimum (lowest positive eigenvalue 7.8e-5). The referee's 77 starts
  with another seed give the same lowest pair.
[C-m2] The table columns of s.2 and s.3 are NUMERICAL where the protocol's R1-R5 say so; the sAF interval's edges
  are ESTIMATE (interpolated; stable to 1e-4 across quadratic, quartic and linear forms).
[C-m3] s.5 and s.10: "exact spectra unusable at sAF = 1" is the fit range reaching a level crossing, not a failure
  of the matching. The second doublet's whole share of M_h at K1 is 0.045 GeV.
[C-m6] s.2: the engine's type-II coefficient is 0.935 of the frame's 0.0231913 and 0.978 of the leading log.
[C-m7] s.8: a second root of the fit at K1's sAF was looked for by the referee; none on a/a_K1 in [0.2, 4].
The count, corrected (s.7's last sentence): against GL-JN2's list, one more number fitted to M_h (sAF) and two
declared items listed for the first time: real couplings (which the benchmark always had) and the sign of the
partners (new). Nothing is predicted; the Higgs mass is now an input.
"""

PP_REPORT = """
10. CORRECTIONS AFTER REFEREEING (11 Nov 2026, by the main session)
The core of this check was refereed together with Test GL-JN3: ../gl_joint_nt3_2026-11-11/working/
referee_gljn3.txt; ../gl_joint_nt3_2026-11-11/working/DISPOSITIONS_GLJN3.txt takes precedence over this report.
Verdict on PP-BREAK: STANDS WITH CHANGES. No number of this report was found wrong. The text before these
corrections is working/REPORT_before_referee_fixes.txt.
[C-M1] "The partners" of this report are one of two real choices. PQ is exact on the gauge and Yukawa side, so
  parity is defined only up to a PQ rotation and fixes the partners up to one common phase; with real couplings
  the partners have the tied signs (this check) or all four the opposite sign. The referee's numbers at sAF = 1
  with the fit re-solved: opposite signs give a 1.6845, M_h(dK1) 135.29 GeV at K1 and a 1.6850, 135.34 GeV at A
  (7.1 GeV ABOVE the window), against this check's 115.65 and 115.89 (6.5 below). PP-BREAK does not depend on
  the choice; its direction and size do. Quote the two pairs together. The stored boundary fails every parity of
  the family (6.2e-5 on the unit sphere).
[C-S1] s.5.2 names the wrong coupling. Moving one entry of c(m_R) at a time from its stored to its completed
  value at the stored (a, y, s): c_84 (-9.03e-4 -> -6.00e-4) gives +0.2300 of the +0.2372 top residual, c_86
  +0.0035, c_85 +0.0001, the partners themselves 0. The partners act through the running of c_84 alone. The rest
  of s.5.2 (the fit reads the top coupling from the small Phi component; closing it costs amplitude) is
  confirmed.
[C-S4] Item (c) of s.0 is sharpened: on this completion at sAF = 1, b84 alone x 1.5186 (partner tied) with the fit
  re-solved gives a 0.9732 and 124.98 GeV, GL-JN2's stored K1 again (the referee's, post hoc). So the break is of
  the stored re-tuning; the benchmark family has members in the window with one more number fitted to M_h.
Confirmed by the referee with its own code: the parity map (equal to the engine's to 9e-16, and derived
separately from the Yukawa structures), the four relations, the invariance of the completed boundary before and
after the running, the Newton roots at K1 and A to ten digits.
"""

PP_MAIN = """
AFTER REFEREEING (11 Nov 2026)
Check PP's core was refereed with Test GL-JN3 (../gl_joint_nt3_2026-11-11/working/referee_gljn3.txt); the file
../gl_joint_nt3_2026-11-11/working/DISPOSITIONS_GLJN3.txt takes precedence over this note. PP-BREAK stands with
changes. The text before this section is working/MAIN_CHECK_before_referee_fixes.txt.
- Caution 3 above is corrected. "With a parity-invariant boundary and the same re-tuning, the Higgs mass is 115.7
  to 115.9 GeV" is true of one of two real completions (tied signs). With the partners of the opposite sign,
  equally parity-invariant, it is 135.3 GeV. Both are outside the window; quote them together. The item "the
  parity relations ... read, not verified" is now verified by the referee's own map.
- The mechanism under "Read, not verified" is corrected: the running of c_84 carries the effect (97 %), not c_85.
- "A parity-invariant benchmark needs a rerun, with at least one more re-tuned number": done as Test GL-JN3
  (GLJN3-JOINT (re-tuned 2) on the tied-sign completion; the Higgs mass there is fitted, not predicted).
"""

TB_MAIN = """
NOTE, 11 Nov 2026 (after Check PP and Test GL-JN3, both refereed; ../gl_joint_nt3_2026-11-11/working/
DISPOSITIONS_GLJN3.txt). Text before this note: working/MAIN_CHECK_before_gljn3_note.txt.
- The last item of "Not checked" is answered: adding the parity partners moves the benchmark by far more than
  1e-4 once the third-family fit is closed (the Higgs mass goes to 115.7 or 135.3 GeV for the two real choices of
  the partners). The stored boundary of GL-HE, GL-JN and GL-JN2 breaks parity.
- One more declared CP-odd zero belongs on this scoping's list. Parity fixes the partners of the four PQ-charged
  couplings only up to one common phase, which no rephasing removes. It is a physical CP-odd parameter of the
  scalar potential; the benchmark sets it to 0 (the other CP-even value is pi). The scoping did not list it, and
  nothing here was recomputed with it. On either real completion the potential is parity- and CP-invariant, so
  the scoping's tree-level argument applies there; its estimate of the running contribution is unchanged.
Status unchanged: TB-TENSION at estimate grade, unrefereed.
"""

JOBS = [
    (os.path.join(J3, 'working', 'GLJN3_PROTOCOL.txt'), PROTOCOL, 'CORRECTIONS AFTER REFEREEING (2026-11-11'),
    (os.path.join(J3, 'gljn3', 'GLJN3_REPORT.txt'), REPORT, '12. CORRECTIONS AFTER REFEREEING'),
    (os.path.join(PP, 'REPORT.txt'), PP_REPORT, '10. CORRECTIONS AFTER REFEREEING'),
    (os.path.join(PP, 'MAIN_CHECK.txt'), PP_MAIN, 'AFTER REFEREEING (11 Nov 2026)'),
    (os.path.join(TB, 'MAIN_CHECK.txt'), TB_MAIN, 'NOTE, 11 Nov 2026 (after Check PP'),
]

MARK = b'----- marker: everything above this line is frozen -----'
for path, text, key in JOBS:
    b = open(path, 'rb').read()
    name = os.path.relpath(path, N)
    if b'\r' in b:
        print('REFUSED (CR present):', name)
        continue
    if key.encode() in b:
        print('already applied:', name)
        continue
    add = text.encode('ascii')
    assert all(len(l) <= 118 for l in text.split('\n')), name
    if not b.endswith(b'\n'):
        b += b'\n'
    out = b + add
    open(path, 'wb').write(out)
    print('appended %d bytes to %s (now %d bytes)' % (len(add), name, len(out)))

p = open(os.path.join(J3, 'working', 'GLJN3_PROTOCOL.txt'), 'rb').read()
i = p.index(MARK) + len(MARK)
print('protocol prefix bytes', i, 'sha256', hashlib.sha256(p[:i]).hexdigest())
