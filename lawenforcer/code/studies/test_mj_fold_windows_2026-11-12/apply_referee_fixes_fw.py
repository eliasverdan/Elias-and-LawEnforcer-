# Apply the referee's corrections to the RESULTS of CHECK_MJ_FW.txt (12 Nov 2026).
# Additions only, each tagged [REF-FIX ...], all below the frozen marker. No existing line is removed or altered.
# Standard library. Usage: python -I apply_referee_fixes_fw.py   (run once; it refuses a second time)
import difflib
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TARGET = os.path.join(HERE, 'CHECK_MJ_FW.txt')
BACKUP = os.path.join(HERE, 'CHECK_MJ_FW_before_referee_fixes.txt')
DIFF = os.path.join(HERE, 'apply_referee_fixes_fw.diff')
MARKER = '(Results follow below; nothing above this line was edited after the tracing started.)'
PREFIX_SHA = 'e708a16b6e2ebc8ad2cc43a405dab8819acfb04c5f1af16d1909a3c1983d66e5'
PREFIX_BYTES = 10081
FIXES = []


def fix(anchor, addition):
    FIXES.append((anchor, addition))


fix('''RESULTS (12 November 2026; written by the main session; not refereed)
''' + '=' * 118, '''

[REF-FIX] REFEREED ONCE (12 November 2026): THE CHECK'S VERDICT STANDS WITH CHANGES. Report: referee_fw.txt.
The dispositions, DISPOSITIONS_MJ_FW.txt, take precedence over R1-R8 below and over the report. The corrections
are section R0 and the lines tagged [REF-FIX ...]; no line written before the referee was removed or altered.

R0. AFTER THE REFEREE (read this first; [REF-FIX])
--------------------------------------------------
Written by the main session from the referee's report and job records, after checking them (check_referee_fw.py:
ALL CHECKS PASS). Numbers marked "referee" were computed by the referee's own driver around the same frozen engine
(no fallback start; roots in n at fixed k_tr, or in k_tr between two solves with lambda_s > 0).

1. The verdict stands. PARITY-WINDOW-KEPT is what the frozen rules give; the freeze verifies; five samples of F3,
   F4, F5 and F6 recomputed by the referee's route equal this check's to 3e-7 in n and 4e-6 GeV in M_t.

2. [M1] F1 and F2 DO have consistent fits at the top mass with the frozen target. R1, R3, R6 and R7 said the
   opposite and are withdrawn on this point.
   - What went wrong. The driver brackets the root in k_tr assuming that M_h rises with k_tr, with no guard on the
     sign of lambda_s, and hands the engine's generic fallback start to every solve. Near lambda_s = 0 the matching
     lam_light = lam_tree - lam_hs_eff^2/lam_s has a pole. A solve that lands on the solution with lambda_s < 0 has
     a large M_h; the driver then stepped down in k_tr to Lambda and reported a failure. That is what ended the
     frozen T33 traces of F2 (at n = 0.74) and F1 (at n = 0.75), not the edge of the engine's domain.
   - The evidence was in this check's own records: F2's last solved sample lies above the fold with k_tr rising;
     M_h - 125.20 is positive at all 13 evaluations of F2's two failed samples; F1's last sample has lambda_s =
     -0.00057 and M_t below its neighbour's; the collector had recorded that F1's M_t is not monotonic.
   - The windows (referee; post hoc; target 0.0323 eV; edges by interpolation between computed roots):
       cell  kappa_H  log10 k_tr (edge to edge)  width   n              lambda_s            phi_d mass^2 / m_R^2
       F2    1/3      15.256 - 15.398            0.142   0.700 - 0.732  +0.00007..+0.00015  -0.035 to -0.040
       F1    0.128    15.254 - 15.398            0.144   0.700 - 0.731  +0.00003..+0.00006  -0.061 to -0.067
     Every root: M_h = 125.2000, valid, (a)-(d), (c) on the light direction. A second route gives the same root in
     each cell to 7e-7 in n. The windows lie 0.19 to 0.33 decades above Lambda.
   - What these windows are. Formal: (d) holds by 3e-5 to 1.5e-4 in lambda_s, and on this branch lambda_s is not
     free but fixed by the fit of M_h. The doublet ordering is outside the declared potential (phi_d mass^2 < 0),
     as at Z1-Z4. The referee argues that with lambda_s of 1e-4 the radial mode is far lighter than m_R, so the
     tree-level matching at m_R is not to be trusted there (argued, not checked).
   - In mode T33n, R3 stands: the traces of F1, F2 and F3 end 0.002 to 0.019 decades above Lambda with lambda_s
     +0.014, and no other root exists at F2, n = 0.74.
   - Frozen outcome unchanged: F1 and F2 are UNDECIDED in both modes by rule 3.1.

3. [S2] The three low-kappa_H cells belong together. F3's window (D1) lies wholly on the lower-n side of its fold
   with lambda_s +0.0024 to +0.0041, the same branch as F1's and F2's. With the frozen target:
       F1, F2, F3   wide formal windows (0.144, 0.142, 0.105 decades) where lambda_s tends to zero from above;
       F4, F5, F6   a window at the fold (0.037, 0.006, 0.0125 decades) with lambda_s 0.02 to 0.26.
   In mode T33n F1, F2 and F3 have none. This check does not decide whether a fit with lambda_s between 3e-5 and
   4e-3 should count. (At F3 the phi_d mass^2 is positive, +0.033 to +0.036; at F1 and F2 it is negative.)

4. [S1] A T33n width is not a tolerance on k_tr. "About ten times wider" (R1) is withdrawn in that sense.
   - Referee, F5 at the FIXED target 0.036155 eV (the value of T_33(n) at n = 1.19): the root set again has a fold
     inside the M_t window (n = 1.18, log10 k = 16.2653) and the window is 0.0077 decades (1.8 % in k_tr), as
     narrow as with the frozen target (0.0060).
   - So the T33n trace runs along the folds of a family of fixed-target curves. The fold moves by 48 decades of
     k_tr per eV of target; T_33(n) changes by 0.0028 eV across F5's T33n window; the product is its 0.14 decades.
     The length is first order in the slope of the assumed formula: with the target n x T_33 instead, F5 has
     consistent in-window fits from 10^16.43 to beyond 10^16.78 GeV, more than 0.35 decades (lower edge not
     reached).
   - What stands: at any one value of the seesaw target, k_tr must be set as finely as the mode-T33 table of R2
     says (1.4 to 9 %). The T33n range says where that narrow window goes as the target follows n.
   - Computed at F5 only.

5. [S3] "The self-consistent target" (R7) says more than T_33(n) is. Read "the target of the protocol's C-T0
   formula at the fit's own n".
   - Right (referee): t33n.py is K14's construction; the table is correct to 7e-16; the interpolation error is
     4e-6; every T33n sample carries and achieves the table's value at its own n; the n is the engine's n.
   - But the formula is a hybrid. The share n |(m_I)_33| / m3(n) is computed with M_R and m_II fixed and then
     multiplied by 0.050 eV as if m3 were still the pass's; m3(n)/m3(1) is 0.91-0.96 across F4's window, 1.04-1.10
     across F5's, 1.17-1.22 across F6's. With M_R literally fixed the target would be n x T_33, 4 to 18 % away.
   - The n-scaled matrix does not fit the oscillation data the pass fits (dm21^2/dm31^2 off by up to a factor 2.3
     across F4's window). No BAU-L pass stands behind T_33(n) at n other than 1.
   - Existence at F5 does not hang on the choice between the two formulas; position and length do.

6. [S4] The "second Q solution" of R4 is the solution with lambda_s < 0. It is a genuine solution (residual
   4e-14; f(Lambda) 5.5 % lower, the other unknowns equal to 3e-4), reached only through the engine's fallback to
   the generic starting guess: the same jump without the fallback has no solution. It bears on two traces of this
   check, F1's last T33 sample and F2's two failed T33 samples, and on no other. For Test M-J's run the referee
   supports only this: its fit rule uses the same fallback; (d) marks lambda_s < 0 fits inconsistent; the engine's
   own scan refuses a bracket across a change of sign of lambda_s, which this check's driver does not. No M-J grid
   fit was examined for it.

7. Smaller corrections. [S5] No window is a SLIVER by the frozen rule (F5's outer bound is 0.0101); F5's window
   between its M_t edges is 0.0060 decades. [m1] Lambda is 10^15.08 GeV. [m2] Two edge samples are farther than
   0.002 GeV from their edge (F3 D1 upper 0.0073, F4 T33 upper 0.0023). [m4] Edge to edge, lambda_s is F3 +0.0024
   to +0.0041, F4 +0.020 to +0.031, F5 +0.084 to +0.108, F6 +0.197 to +0.264. [m5] F4's T33n width is 0.155.
   [m6] The T33 and T33n windows of a cell are disjoint in k_tr. [m7] The cross-check of R5 had no anchor on F1 or
   F2 and tested neither the sign of lambda_s nor the monotonicity of M_t.

8. The result as it now reads (frozen engine of Test M-J, s_min, f_L = f; post hoc for that test):
       kappa_H         frozen target (0.0323 eV)                      C-T0 formula at the fit's own n
       0.128, 1/3      formal window, 0.144 and 0.142 decades,        none: the trace ends at Lambda
                       lambda_s ~ 1e-4, ordering outside the potential
       1               formal window, 0.105 decades,                  none: the trace ends at Lambda
                       lambda_s 0.002-0.004, ordering inside
       3, 7.9, 15.8    window at the fold, 0.037, 0.006, 0.0125       a fit exists, elsewhere in k_tr; the range
                       decades, lambda_s 0.02-0.26, ordering inside,  (0.155, 0.140, 0.130 decades) is the narrow
                       light direction bounded                        window moving with the target
   No declared input is removed; kappa_H is one of them.

9. Still unchecked: the engine itself; BAU-L's side; the fixed-target width at F4 and F6; any Z5 or Z6 sample by
   another route; whether the formal windows of F1, F2, F3 survive a reading variant; whether any grid fit of
   Test M-J's run sits on the lambda_s < 0 solution; the reading variants of Q3.''')

fix('''- With the target taken at the fit's own n they are about ten times wider, 0.13 to 0.15 decades, and lie elsewhere.''',
    '''
  [REF-FIX S1, m5] Not "wider" as a tolerance: at a fixed target the window stays 0.006-0.008 decades (computed at
  F5 for 0.0323 and 0.0362 eV). The T33n range (0.155, 0.140, 0.130 decades) is that window moving with the
  target; its length is set by the slope of T_33(n). R0, item 4.''')
fix('''  domain ends, with M_t at most 171.2 GeV: no window was found, and none was excluded by the rule.''', '''
  [REF-FIX M1] Wrong for mode T33 and withdrawn: the driver lost these two curves. With the frozen target F1 and
  F2 have formal windows of 0.144 and 0.142 decades (lambda_s ~ 1e-4; ordering outside the declared potential).
  The sentence holds for mode T33n. R0, item 2.''')
fix('''  fit's own n, where its trace ends like those of F1 and F2.''', '''
  [REF-FIX S2] F3's window is of the kind of F1's and F2's (the branch lambda_s -> 0+), not of F4-F6's. R0, item 3.''')
fix('''within 0.002 GeV of M_t = 173.15 and 171.99 GeV; it is not a frozen quantity. Percentages are in k_tr itself.''',
    '''
[REF-FIX m2] Two edge samples are farther: F3 (D1) upper edge 0.0073 GeV, F4 (T33) upper edge 0.0023 GeV. The
effect on a width is below 0.001 decades.''')
fix('''  F5 is a SLIVER by the frozen word for the computed points (inside 0.006); its outer bound is 0.0101, at the limit.''',
    '''
  [REF-FIX S5] Withdrawn: rule 3.2 defines the word by the outer bound, and no window is a SLIVER by it. F5's
  window between its M_t edges is 0.0060 decades.
  [REF-FIX M1] The rows F1 and F2 of this table show the frozen labels. Post hoc both have a formal window with
  this target (R0, item 2).''')
fix('''  +0.106; F6 +0.197 to +0.259.''', '''
  [REF-FIX m4] These ranges are over the computed inside points. Edge to edge: F3 +0.0024 to +0.0041, F4 +0.020
  to +0.031, F5 +0.084 to +0.108, F6 +0.197 to +0.264.''')
fix('''n). This is a description of the traces, not a derivation.''', '''
[REF-FIX S1] What this paragraph leaves out: the fold has not gone away. At each fixed target there is a fold in
the window and the window is narrow; the T33n trace runs along those folds as the target changes with n.''')
fix('''  the root set the run followed, these cells have no fit at the top mass inside the engine's domain.''', '''
[REF-FIX M1, m1, m3] All three bullets above are wrong for mode T33 and are withdrawn there (R0, item 2): k_tr was
rising again at F2's last sample; lambda_s does not cross zero on the root set, it tends to zero from above; and
F1 and F2 do have fits at the top mass. For mode T33n (F1, F2, and F3 in D1) the first and third bullets stand.
Lambda is 10^15.08 GeV, not 10^15.07; "0.8 GeV or more" is 0.79 at F2.''')
fix('''  the referee followed (R5). The other one was not explored.''', '''
  [REF-FIX S4] It is the solution with lambda_s < 0, reached through the engine's fallback start. "Every trace
  reported here lies on the solution the run and the referee followed" is wrong for F1's last T33 sample and for
  F2's two failed T33 samples. The missing guard on the sign of lambda_s is a defect of this check's driver.
  R0, item 6.''')
fix('''  (10^16.40-16.64 and 10^17.39-17.67).''', '''
- [REF-FIX m7] This cross-check could not see a lost branch: it had no known point on F1 or F2 and tested neither
  the sign of lambda_s nor the monotonicity of M_t along a trace. "Before any result was read" is the main
  session's own account; the records cannot show it. Both tests are now in check_referee_fw.py. The referee has
  since recomputed three T33n samples (F4, F5, F6) by another route; they agree.''')
fix('''  gives WINDOW. F1 and F2: no window found, as the 80 % side expected.''', '''
  [REF-FIX m8] Not so. Section 4's reason was that (d) might end the curves first; it does not. Post hoc F1 and F2
  have formal windows with this target (R0, item 2); the frozen run left them UNDECIDED through the driver's
  defect, which the expectations did not foresee.''')
fix('''  k_tr = 10^15.35-15.51 (kappa_H 3), 10^16.21-16.35 (7.9) and 10^17.03-17.16 GeV (15.8).''', '''
  [REF-FIX S1, S3] "Self-consistent target" reads "the target of the protocol's C-T0 formula at the fit's own
  n"; the widths are ranges swept by a narrow window, not tolerances (R0, items 4 and 5).''')
fix('''- No window was found at kappa_H 0.128 and 1/3 with f_L = f.''', '''
  [REF-FIX M1] Withdrawn for the frozen target: both have a formal window there (R0, item 2). It holds for the
  C-T0 formula at the fit's own n.''')
fix('''- This note is not refereed.''', '''
  [REF-FIX] Refereed once on 12 November: the verdict stands with changes. What is still unchecked: R0, item 9.''')
fix('''  check_fw_deviation_output.txt ; jobs_smoke.json, out_smoke.jsonl, log_smoke.txt (before the freeze).''', '''
  [REF-FIX] The referee: BRIEF_REFEREE_FW.txt, referee_fw.txt, referee_fw/ (driver, job records, logs). The
  dispositions: DISPOSITIONS_MJ_FW.txt. The main session's check of the referee: check_referee_fw.py and its
  output. These corrections: apply_referee_fixes_fw.py, its diff, CHECK_MJ_FW_before_referee_fixes.txt.''')


def main():
    raw = open(TARGET, 'rb').read()
    if b'\r' in raw:
        sys.exit('CR found in the target')
    text = raw.decode('ascii')
    if '[REF-FIX' in text:
        sys.exit('already applied')
    if text.count(MARKER) != 1:
        sys.exit('marker not found exactly once')
    cut = text.index(MARKER) + len(MARKER)
    head, tail = text[:cut], text[cut:]
    hb = head.encode('ascii')
    if len(hb) != PREFIX_BYTES or hashlib.sha256(hb).hexdigest() != PREFIX_SHA:
        sys.exit('frozen prefix does not verify before the edit')
    for anchor, add in FIXES:
        if tail.count(anchor) != 1:
            sys.exit('anchor found %d times (need 1): %r' % (tail.count(anchor), anchor[:70]))
        for ln in add.split('\n'):
            if len(ln) > 118:
                sys.exit('line over 118 characters (%d): %r' % (len(ln), ln[:60]))
        add.encode('ascii')
    new_tail = tail
    for anchor, add in FIXES:
        if new_tail.count(anchor) != 1:
            sys.exit('anchor no longer unique while applying: %r' % anchor[:70])
        i = new_tail.index(anchor) + len(anchor)
        new_tail = new_tail[:i] + add + new_tail[i:]
    back = new_tail
    for anchor, add in FIXES:
        if back.count(anchor + add) != 1:
            sys.exit('addition not found once after its anchor: %r' % anchor[:70])
        back = back.replace(anchor + add, anchor, 1)
    if head + back != text:
        sys.exit('the edit is not additions only')
    new = head + new_tail
    nb = new.encode('ascii')
    if hashlib.sha256(nb[:PREFIX_BYTES]).hexdigest() != PREFIX_SHA:
        sys.exit('frozen prefix would change')
    if os.path.exists(BACKUP):
        sys.exit('backup already exists; not overwriting')
    diff = list(difflib.unified_diff(text.split('\n'), new.split('\n'), 'CHECK_MJ_FW.txt (before the referee\'s fixes)',
                                     'CHECK_MJ_FW.txt (after)', lineterm='', n=1))
    with open(BACKUP, 'wb') as fh:
        fh.write(raw)
    with open(TARGET, 'wb') as fh:
        fh.write(nb)
    with open(DIFF, 'w', encoding='ascii', newline='\n') as fh:
        fh.write('\n'.join(diff) + '\n')
    chk = open(TARGET, 'rb').read()
    ok = hashlib.sha256(chk[:PREFIX_BYTES]).hexdigest() == PREFIX_SHA
    print('fixes applied: %d ; lines added: %d ; existing lines removed or altered: 0 (taking the additions out '
          'again gives the old file exactly)' % (len(FIXES), new.count('\n') - text.count('\n')))
    print('bytes before %d, after %d ; frozen prefix after the edit: %s'
          % (len(raw), len(chk), 'verifies' if ok else 'DOES NOT VERIFY'))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
