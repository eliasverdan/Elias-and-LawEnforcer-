# Apply the referee's corrections to the section "Results of run 2" of the Test M-J results file (12 Nov 2026).
# Additions only, each tagged [REF-FIX ...], all below the frozen marker. No existing line is removed or altered.
# Standard library. Usage: python -I apply_referee_fixes_mj_run2.py   (run once; it refuses a second time)
import difflib
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SR = os.path.dirname(os.path.dirname(HERE))
TARGET = os.path.join(SR, 'RESULTS_2026-10-01_testMJ_joint_option1.md')
BACKUP = os.path.join(HERE, 'RESULTS_before_referee_fixes_run2.md')
DIFF = os.path.join(HERE, 'apply_referee_fixes_mj_run2.diff')
MARKER = '(Results follow below; nothing above this line was edited after the run.)'
PREFIX_SHA = '77c5efda31ad44d8ccc2ba67e56b2f7366536bcdc575444315abbf75473b7d00'
PREFIX_BYTES = 91021

FIXES = []


def fix(anchor, addition):
    FIXES.append((anchor, addition))


# --- the section's header -------------------------------------------------------------------------------------------
fix('''qualifiers Q1-Q7 are the collector's, computed by the frozen rules; the section "What limits the pass" is the main
session's reading and is marked as such.*''', '''

*[REF-FIX m9] Refereed once after the run (`notes/test_mj_2026-10-01/referee_run2.txt`, 12 Nov): THE LABEL STANDS
WITH CHANGES. The dispositions (`notes/test_mj_2026-10-01/DISPOSITIONS_MJ_RUN2.txt`) take precedence over this
section and over the referee's report. The corrections are the lines tagged [REF-FIX ...] and the subsection "After
the referee"; no line written before the referee was removed or altered. The largest change: limit 1 below ("the
parity-breaking reading only") is true of the 0.25-decade grid, not of the model.*''')

# --- the verdict ----------------------------------------------------------------------------------------------------
fix('''  without a census is not excluded (one branch per point). Q1 and Q2 are lower bounds.''', '''
  - [REF-FIX M1] Post hoc they are more than "not excluded": four of them (kappa_H 1 to 15.8) have a consistent fit
    inside W_exp between grid points ("After the referee", item 2). The label and Q1, Q2 do not change.''')
fix('''  the parity-breaking, favourable reading.''', '''
  - [REF-FIX M1] "Under the truncation reading f_L = 0" says where the frozen grid shows the pass. It is not a
    limit of the model: see the line above.''')

# --- the new subsection ---------------------------------------------------------------------------------------------
fix('''  Pati-Salam model with these declared inputs (the closure record above); it removes none of them.''', '''

### After the referee (12 November 2026; [REF-FIX]; post hoc where marked)

*Written by the main session from the referee's report and its stored job records, after checking them
(`notes/test_mj_2026-10-01/main_check_run2/check_referee.py`: ALL CHECKS PASS). "Post hoc" marks numbers computed
off the run's k grid or with another target, outside the frozen rules. None of them changes the label, the
collector's qualifiers or any stored number of the run. The referee's driver ran the frozen engine under the frozen
prefix, pins and inputs with no development switch.*

1. **[S2] Each solution curve begins at a fold.** For kappa_H >= 1 (the cells with 0.128 and 1/3 were not looked
   at), near the low-k end of the curve, M_h(n) at fixed k_tr is a single hump.
   - Where the hump's top is below 125.20 GeV there is no fit. Where it is above there are two roots, a lower-n
     and an upper-n one. The run's curve follows the upper one. The two merge at a fold, the low-k end of the curve.
   - Along the pair M_t runs from far above the window (lower root) to below it (upper root), so the window
     172.57 +- 0.58 GeV is crossed near the fold. The 0.25-decade grid with linear interpolation sees the crossing
     only if it falls next to a grid point.
   - The run's own records already hold the lower root at high k: 25 consistent roots of the record-only scans in
     Z5, Z6, F5 and F6, with n = 0.39-0.69 and M_t = 183-194 GeV. The write-up above did not mention them.
   - A census would not have found the targets of item 2 either: it scans n at the grid points of k only. The
     referee's one census-style point (F5 at 10^16.25 GeV, 116 of 116 scan points solved) finds two consistent
     roots, 176.52 and 169.16 GeV, and no target.

2. **[M1] The parity image f_L = f has targets between the grid points (post hoc).** Four consistent roots inside
   W_exp, each found twice by the referee (a scan in n refined by bracketing and validated by the engine; and the
   frozen fit rule started from an n the referee chose):

   | cell | kappa_H | log10 k_tr | n | M_t (GeV) | root of the pair | lambda_s | phi_d mass^2 / m_R^2 | f/sqrt(4 pi) |
   |---|---|---|---|---|---|---|---|---|
   | F3 | 1 | 15.375 | 0.7528 | 172.511 | lower | +0.0031 | +0.036 | 0.17 |
   | F4 | 3 | 15.625 | 0.9007 | 172.457 | lower | +0.0239 | +0.210 | 0.20 |
   | F5 | 7.9 | 16.085 | 1.0714 | 173.074 | lower | +0.0915 | +0.632 | 0.26 |
   | F6 | 15.8 | 16.57 | 1.3266 | 172.251 | upper | +0.2581 | +1.228 | 0.33 |

   - Each satisfies (a)-(d), satisfies (c) on the light direction as well (the reading RV-c-light), and has the
     doublet ordering inside the declared potential. None of the six f_L = 0 targets has the last two together.
   - **They are narrow, and no width is computed.** Bounds from computed points: F4's window lies inside
     10^15.50-10^15.6875 GeV, F5's inside 10^16.0625-10^16.095, F6's inside 10^16.50-10^16.58; F3's has no
     computed upper bound. The referee estimates 0.005 to 0.04 decades each.
   - F3's root has lambda_s = +0.0031 at the matching scale: on the edge of condition (d).
   - At F3, F4 and F5 the root inside the window is the lower one of the pair; the upper one, which the curve
     follows, lies 1.84, 1.21 and 0.74 GeV below 172.57 GeV at the same k. A census counts either root.
   - Not known: whether these windows survive the reading variants of Q3 or the n-corrected target (item 4 shows
     the comparable windows of Z5 and Z6 move by more than their width); F1 and F2 were not probed.

3. **[S1] Z5 and Z6 off the grid (post hoc).** Both targets are real and do not rest on the interpolation.
   - Z5: consistent roots inside W_exp at 10^16.21 GeV (172.788 GeV) and 10^16.28 GeV (171.998 GeV). The branch
     continues below the grid fit at 10^16.25 to a fold near 10^16.18-16.19 GeV; the window is about
     10^16.19-10^16.28 GeV (edges interpolated), its lower end set by M_t, not by the end of the fits.
   - Z6: a consistent root inside W_exp at 10^16.875 GeV (172.722 GeV); the window is about 10^16.84-10^17.03 GeV.
   - [m5] Z5's consistent fit at 10^17.75 GeV (171.953 GeV) is 0.037 GeV outside W_exp and the fit at 10^18.00
     (172.413 GeV) fails (c): a second window may open in between. Not computed; the phi_d mass^2 is negative
     there.

4. **[S3] The seesaw target at Z5 and Z6 (post hoc; caveat C-T0).** The reading variants ran at B* only. With the
   target taken at the fit's own n (0.0362 eV at Z5, 0.0400 eV at Z6, the referee's interpolation of the
   protocol's recorded T_33(n); one value per cell):
   - the grid fits the two windows rest on are no longer roots (the hump's top falls to 121.95 GeV at Z5
     10^16.25, and M_h stays at or below 120.24 GeV over the scanned n at Z6 10^17.00);
   - a consistent root inside W_exp with the doublet ordering reappears higher: Z5 at 10^16.45 GeV (172.206 GeV),
     Z6 at 10^17.35 GeV (172.605 GeV).
   - So "TARGET at Z5 and Z6" holds as an existence statement at these two target values, while the window moves
     up by about 0.2 and 0.4 decades, more than its width. At B* the map curve (0.0323 eV) and V050 (0.050 eV)
     bracket the effect: both have a target and differ by at most 0.2 GeV inside the window.

5. **[S6] The windows side by side.**

   | cells | f_L | kappa_H | width in decades of k_tr | doublet ordering | (c) on the light direction |
   |---|---|---|---|---|---|
   | Z1-Z4 | 0 | 0.128-3 | 0.62-0.98 (grid) | needs terms outside the declared potential | fails |
   | Z5 | 0 | 7.9 | 0.06 (grid); about 0.09 (post hoc) | inside | fails |
   | Z6 | 0 | 15.8 | 0.155 (grid); about 0.16-0.2 (post hoc) | inside | fails |
   | F3-F6 | f | 1-15.8 | not computed; F4 < 0.19, F5 < 0.033, F6 < 0.08 (post hoc) | inside | holds |
   | F1, F2 | f | 0.128, 1/3 | none on the grid; not probed off it | - | holds on the grid fits |

   Every window with the ordering inside the declared potential lies next to a fold.

6. **What the referee checked and found right.** The label, the path, B* = Z1, the stage-2 list and the absence of
   a census (sec. 1.3, 3.1); all twenty curve records. Five fits recomputed with the frozen engine (Z5 at 10^16.25,
   Z6 and Z1 at 10^17.00, F1 at 10^16.00, L2 at 10^17.00) equal the stored fits in every digit; Z5's root was also
   reached by bracketing from the other side. Q4's formula and numbers. Every number of this section except those
   corrected under m1, m2, m4 and S1.

7. **Integrity.** The five script hashes equal the freeze record; the prefix, pins and inputs verify. The referee
   found no rule, number or file above the marker changed after results.
   - [m8] Run 1's partial logs agree with run 2's at all 165 points printed in both. Run 1 remains no result.
   - Run 2 was not blind to stage 1 (run 1's logs existed when it was launched). Harmless: the code is unchanged
     and deterministic and no choice was made in between.
   - The thread limits are set in code by the pinned module `bau_common.py` at import, not by the shell; no log
     prints them.

8. **Still unchecked.** The engine's physics and the controls (not rerun); the collector's Q7 and RV-c-light code
   by separate code; any fit above 10^17.35 GeV; every edge and width of an off-grid window; F1, F2 and Z1-Z4
   near their low-k ends; the variants of Q3 anywhere but at B*; BAU-L's side of the joint.''')

# --- the limits -----------------------------------------------------------------------------------------------------
fix('''   lie 1.6 to 3.9 GeV below the top mass (table below). Whether a second branch has a target there is not known: no
   census ran.''', '''
   - [REF-FIX M1, m2] Withdrawn as a statement about the model; it is true of the 0.25-decade grid. Off the grid
     the parity image has consistent fits at the top mass at kappa_H 1 to 15.8, in windows of at most a few
     hundredths of a decade next to the fold of each solution curve ("After the referee", item 2). "1.6 to 3.9
     GeV below" is the closest consistent grid fit of each curve; the grid fits span 1.6 to 6.6 GeV below.''')
fix('''     (edge-limited: no fit below 10^16.25 GeV).''', '''
   - [REF-FIX S1, S3, S6] The limit stands and is sharper: every window with the ordering inside the declared
     potential lies next to a fold and is narrow (item 5). "No fit below 10^16.25 GeV" is wrong: there is no fit
     at the next grid point, 10^16.00 GeV, and the branch continues to a fold near 10^16.18-16.19 GeV (item 3).
     Both windows move by more than their width with the n-corrected target (item 4).''')
fix('''   the fit; the pass carries it.''', '''
   - [REF-FIX S4] The range quoted is over all sixteen fits of Z1, five of them inconsistent. On B*'s window the
     dip is -1.5e-4 to -1.8e-4, 0.5-0.6 % of the X_L minimum, and sits 1.3-1.7 e-folds below k_tr. The larger
     number is the other one: the X_L directions' own quartic is -0.026 to -0.035 there, and -0.013 to -0.062 over
     all 85 f_L = 0 fits. All six targets of the map lie in the reading in which the truncated model's X_L
     direction is unbounded below. The targets of item 2 do not: there (c) holds on the light direction.''')
fix('''   1 of 49 (H2) lie at or below L1 -- the two that were tested. A ladder, not a bisection, and at B* only.''', '''
   - [REF-FIX S5] The first sentence is withdrawn. Four passes were tested, at B* = Z1 only. L2 and L3 fail (d)
     alone; they carry the largest (3,3) targets (0.077 and 0.085 eV) and have the smallest f(k_tr) (0.12-0.51
     and 0.07, against 1.14-1.58 on B*'s window). V050 and L1 fail (d) in the same way at their three lowest
     fits, where f(k_tr) is 0.33-0.55. The failure tracks the size of the target through a small f, not the
     admixture as such. The T_M3 reading of the rungs was not run.''')
fix('''   10^16.53 GeV at theta = 0) up by about one decade.''', '''
   - [REF-FIX m3] V050 (the same admixture and kappa_H with the target 0.050 eV) is consistent at the anchor and
     at every fit from 10^16.25 to 10^19.50 GeV. So the loss of (c) at the anchor in the map comes with the low
     target, not with the admixture. The f_L = f windows of item 2 lie lower still, at 10^15.4 to 10^16.6 GeV.''')
fix('''   than one without would have.''', '''
   - [REF-FIX S3] The four variants ran at B* only. They say nothing about Z5 and Z6, the only grid targets with
     the ordering inside the declared potential, nor about the f_L = f windows of item 2.''')

# --- the run --------------------------------------------------------------------------------------------------------
fix('''  twelve curves. This is a recorded deviation: the main run is run 2, not run 1.''', '''
  - [REF-FIX m4] The controls log of run 2 starts at 06:54:17, not 06:53.''')
fix('''- **Controls** (run 2, 11 Nov 06:53-06:58): K1-K14 all pass.''', '''
  - [REF-FIX m4] The controls log starts at 06:54:17 and reports 250 s: 06:54-06:58.''')

# --- the map --------------------------------------------------------------------------------------------------------
fix('''  no fit (the grid's largest consistent M_h is 120.2 GeV at 10^16.00 GeV), and the next fit gives 171.132 GeV.''', '''
  - [REF-FIX S1] "Below it there is no fit" holds for the grid only. Off the grid: "After the referee", item 3.''')
fix('''  172.57 GeV) but fail (c).''', '''
  - [REF-FIX m1] Z6's miss in the table is -0.070 (record -0.07046), not -0.071.''')
fix('''  sqrt(4 pi).''', '''
  - [REF-FIX M1, S2] These are grid statements. Off the grid F3-F6 have consistent roots inside W_exp (item 2),
    and the records hold a second family of consistent roots far above the window (item 1).''')

# --- stage 2 --------------------------------------------------------------------------------------------------------
fix('''- **L3:** no fit on the grid except at 10^19.50 GeV (M_t 172.338 GeV), which fails (d).''', '''
  - [REF-FIX m7] That fit is inside W_exp and fails (d) alone (lambda_s -0.071); it lies above 10^19.09 GeV.''')
fix('''  with a target is L1. Option 1's strict passes at or below it: H1 1 of 9 (s_min itself), H2 1 of 49 (L1 itself).''', '''
  - [REF-FIX S5] Why L2 and L3 fail: limit 4 above, as corrected.''')

# --- the baseline ---------------------------------------------------------------------------------------------------
fix('''  change of status; the consistency flag changes at 10^18.50 to 10^19.25 GeV (M-Sigma's consistent, G0's not).''', '''
  - [REF-FIX m3] Inside W_exp the two differ by 0.002 to 0.015 GeV; 1.215 GeV is the point at 10^19.50 GeV alone.''')

# --- the main session's check ---------------------------------------------------------------------------------------
fix('''- The check recomputes no fit. It tests the collector's bookkeeping, not the engine.''', '''
- [REF-FIX m6] The check has two outputs, `check_run1_output.txt` (before this section was appended) and
  `check_run2_output.txt` (after). They are identical; "run1" and "run2" there are runs of the check, not of the
  test.
- [REF-FIX] After the referee: `check_referee.py` in the same folder (output `check_referee_output.txt`): ALL
  CHECKS PASS. It reads the referee's stored job records against the run's records: the five replays equal the
  stored fits; the four f_L = f roots agree on the referee's two routes, satisfy every condition and carry the
  cell's own kappa_H and target; the bounding points, the Z5 and Z6 roots, the census-style point and the numbers
  behind m1-m7, S4 and S5. It recomputes no fit either.''')

# --- not established ------------------------------------------------------------------------------------------------
fix('''- **Whether the f_L = f cells have a target on another branch** (no census on the PASS path).''', '''
  - [REF-FIX M1] Answered in part, post hoc: F3-F6 have targets, on the same pair of roots near its fold (item 2).
    Still open: F1 and F2; the widths of those windows; whether they survive the variants of Q3 and the
    n-corrected target.''')
fix('''  BAU-L's passes are computed at n = 1, while the fit has n* = 1.31-1.48 along B*'s window.''', '''
  - [REF-FIX S3] At B* the effect is bracketed by the map curve and V050. At Z5 and Z6 it moves the window by
    more than its width (item 4).''')
fix('''- **The result is not refereed.**''', '''
  - [REF-FIX m9] Refereed once after the run, on 12 Nov: the label stands with changes. What is still unchecked:
    "After the referee", item 8.''')

# --- files ----------------------------------------------------------------------------------------------------------
fix('''- Run 1's partial logs (`*_run1_*`) are kept; no number of run 1 is a result.''', '''
- [REF-FIX] The referee: `notes/test_mj_2026-10-01/BRIEF_REFEREE_RUN2.txt` (the brief), `referee_run2.txt` (the
  report) and `referee_run2/` (its code, job records and logs) in the same folder. The dispositions:
  `DISPOSITIONS_MJ_RUN2.txt`. These corrections: `apply_referee_fixes_mj_run2.py`, its diff, and the file as it
  was before them, `RESULTS_before_referee_fixes_run2.md`.''')


def main():
    raw = open(TARGET, 'rb').read()
    if b'\r' in raw:
        sys.exit('CR found in the target')
    text = raw.decode('ascii')
    if '[REF-FIX' in text:
        sys.exit('already applied: [REF-FIX found in the target')
    if text.count(MARKER) != 1:
        sys.exit('marker not found exactly once')
    cut = text.index(MARKER) + len(MARKER)
    head, tail = text[:cut], text[cut:]
    hb = head.encode('ascii')
    if len(hb) != PREFIX_BYTES or hashlib.sha256(hb).hexdigest() != PREFIX_SHA:
        sys.exit('frozen prefix does not verify before the edit')
    for anchor, add in FIXES:
        n = tail.count(anchor)
        if n != 1:
            sys.exit('anchor found %d times (need 1): %r' % (n, anchor[:70]))
        if head.count(anchor) != 0 and anchor.strip() and len(anchor) > 40:
            pass  # the anchor may also occur in the frozen text; only the tail is edited
        for ln in add.split('\n'):
            if len(ln) > 118:
                sys.exit('line over 118 characters: %r' % ln[:60])
        add.encode('ascii')
    new_tail = tail
    for anchor, add in FIXES:
        i = new_tail.index(anchor) + len(anchor)
        if new_tail.count(anchor) != 1:
            sys.exit('anchor no longer unique while applying: %r' % anchor[:70])
        new_tail = new_tail[:i] + add + new_tail[i:]
    new = head + new_tail
    nb = new.encode('ascii')
    if hashlib.sha256(nb[:PREFIX_BYTES]).hexdigest() != PREFIX_SHA:
        sys.exit('frozen prefix would change')
    old_lines = text.split('\n')
    new_lines = new.split('\n')
    diff = list(difflib.unified_diff(old_lines, new_lines, 'RESULTS (before the referee\'s fixes)',
                                     'RESULTS (after)', lineterm='', n=1))
    # Additions only, shown exactly: taking each addition out of the new text again must give the old text.
    back = new_tail
    for anchor, add in FIXES:
        if back.count(anchor + add) != 1:
            sys.exit('addition not found once after its anchor: %r' % anchor[:70])
        back = back.replace(anchor + add, anchor, 1)
    if head + back != text:
        sys.exit('the edit is not additions only')
    # A unified diff may show an empty line as moved (removed and added again) around an insertion. Nothing else
    # may appear as removed.
    removed = [d for d in diff if d.startswith('-') and not d.startswith('---')]
    if any(d != '-' for d in removed):
        bad = [d for d in removed if d != '-'][0]
        sys.exit('the diff shows an existing line removed or altered: %r' % bad[:80])
    added = [d for d in diff if d.startswith('+') and not d.startswith('+++')]
    if len(new_lines) - len(old_lines) != len(added) - len(removed):
        sys.exit('line count mismatch')
    if os.path.exists(BACKUP):
        sys.exit('backup already exists; not overwriting')
    with open(BACKUP, 'wb') as fh:
        fh.write(raw)
    with open(TARGET, 'wb') as fh:
        fh.write(nb)
    with open(DIFF, 'w', encoding='ascii', newline='\n') as fh:
        fh.write('\n'.join(diff) + '\n')
    chk = open(TARGET, 'rb').read()
    ok = hashlib.sha256(chk[:PREFIX_BYTES]).hexdigest() == PREFIX_SHA
    print('fixes applied: %d ; lines added: %d ; existing lines removed or altered: 0'
          % (len(FIXES), len(new_lines) - len(old_lines)))
    print('(the diff shows %d empty line(s) as moved; taking the additions out again gives the old file exactly)'
          % len(removed))
    print('bytes before %d, after %d ; backup sha256 %s' % (len(raw), len(chk), hashlib.sha256(raw).hexdigest()))
    print('frozen prefix after the edit: %s' % ('verifies' if ok else 'DOES NOT VERIFY'))
    print('longest line added: %d' % max(len(a) - 1 for a in added))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
