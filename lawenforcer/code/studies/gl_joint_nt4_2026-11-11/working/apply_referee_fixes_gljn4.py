# Applies the referee dispositions of Test GL-JN4 to the protocol (below its marker only) and to the report.
# Standard library only. Usage: python -I apply_referee_fixes_gljn4.py
# Refuses to run twice (the backups must not exist). Writes backups, a diff, and one closing line to the
# dispositions with the prefix hash after the change.
import difflib
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PROT = os.path.join(HERE, 'GLJN4_PROTOCOL.txt')
REP = os.path.join(HERE, '..', 'gljn4', 'GLJN4_REPORT.txt')
DISP = os.path.join(HERE, 'DISPOSITIONS_GLJN4.txt')
PROT_BAK = os.path.join(HERE, 'GLJN4_PROTOCOL_before_referee_fixes.txt')
REP_BAK = os.path.join(HERE, 'GLJN4_REPORT_before_referee_fixes.txt')
DIFF = os.path.join(HERE, 'apply_referee_fixes_gljn4.diff')

MARKER = b'----- marker: everything above this line is frozen -----'   # the prefix ends with the marker text, no LF
PREFIX_SHA = 'a3897a17fd1d79dacff0bca0acf2a1e6fc44b7931322318d0d06f90f3d22f725'
PREFIX_LEN = 51561
OWN = {'prot': '892ad0098ce80feba485987b15fdc5f4f27490b764e874358a8cbd9dc2ceddaf',
       'rep': 'e3c0205167a2d4c62b8005ab7de7c2f0fd5367e7acd22c71b1b2f4b91b1b03ed'}
BAR = '=' * 117

PROT_ADD = BAR + '''
CORRECTIONS AFTER REFEREEING (main session, 11 Nov 2026; tag [REF-FIX]; nothing above the marker is touched)
''' + BAR + '''
Referee: working/referee_gljn4.txt (independent; own completion, finite differences and Newton; 20:37-22:30Z).
Its verdict on the outcome: STANDS WITH CHANGES; 1 MUST-FIX, 8 SHOULD-FIX, 8 MINOR. Dispositions: working/
DISPOSITIONS_GLJN4.txt, which take precedence over everything below the marker. The word GLJN4-JOINT (re-tuned 1),
the flags and every stored number stand. What changes is what the word is said to mean.
[REF-FIX M1] The Higgs flag holds BY CONSTRUCTION. At this benchmark the light sector is a function of E(m_R):
    with E(m_R) set exactly to the stored (untied) benchmark's on the tied vectors and the fit closed, M_h with
    dK1 is 124.828 GeV against 124.922 (124.881 on the opposite-sign vectors); the rule's points are 124.754 and
    124.917 [NUMERICAL, the referee's, post hoc, K1's iteration-1 couplings]. M_h responds to one ratio of the
    direction, b_84 / b_86 (30 GeV per unit); b_85 = 0 moves it by -0.015 GeV, b_93 = 0 by -0.0001 GeV. The rule
    sets that ratio from E_R6, fitted to a light Higgs in GL-HR and GL-HE. So in the VERDICT paragraph above:
    "GL-JN3's extra fitted number came from holding A's direction" is replaced by "GL-JN3's extra number is not
    needed when the direction is re-derived by the upstream rule, which re-applies the upstream fit of b_84 to
    the new boundary; no fitted number was removed". In R1, "the partner takes away one third" and in the report
    "nothing was fitted to M_h here" and "nearly the same low-energy point" are read with this item.
    What the test establishes: the rule is non-degenerate on the tied vectors, and with the partners present
    everything that E(m_R) does not fix stays in place (ORDER, the Hessian, (iv), the left-triplet level, the
    type-II coefficient, the neutrino row, the closure; each within 0.5 % of GL-JN2's stored K1).
[REF-FIX S1] "(re-tuned 1)" and "(re-tuned 2)" label the same benchmark: control C6 (b), before the freeze, ran
    this chain from A's direction and accepted the b_84 factor 1.5194 at its first trial (a 0.97394, 125.001 GeV),
    which the frozen rules call (re-tuned 2). The rule's point is that point with b_84 / b_86 lower by 0.84 %.
    The word stays (it is right by its frozen definition) and is quoted only with this sentence.
[REF-FIX S2] The outcome was computable before the freeze from GL/NOTE.md s.7.12 (c_84(m_R) -9.0e-4 -> -6.0e-4:
    factor 1.505) and the GL-JN3 referee's two b_84 points: 124.7 GeV [ESTIMATE]; found 124.754. Blind were
    ORDER, the neutrino side, the closure and K2. The priors of 60 and 62 % were low for what was known.
[REF-FIX S3] The "one third" in R1 is read off, not derived, and not exact: tied / untied response of E_00 to
    entry 84 is 0.666702 at point A's numbers and 0.658-0.693 for Lambda_b between 2.25e15 and 5e14 (0.6703 for
    entry 93 even at A). The mechanism: the Delta_R-Delta_L portal quartic (basis entry 5) mixes entries 84 and
    125 in the one-loop running with coefficients 120 and 30; the eigenvectors are e_84 +- 0.5 e_125.
[REF-FIX S4] The setting of the rule is a lever: M_h with dK1 at K1 is 124.04-124.85 GeV over nine settings of
    the tied rule (the window survives in all). The (y, s) at which the declared target is computed moves it by
    -0.7 GeV and moves the stored untied benchmark by the same amount. The setting is a declared item.
[REF-FIX S5] The other sign (R9), post hoc at the tied K1's iteration-1 couplings: 124.917 GeV, the pair
    {D5, mirror} lowest in 59 starts, an admitted neutrino row. Indicative only; no word.
[REF-FIX S6] The ends of ORDER that are not D5 or its mirror: +4.578e-3 (Phi only) is a second local minimum
    (softest direction +1.86e-4); +4.671e-3 a saddle; the both-triplet ends +9.736e-3 and +1.659e-2 saddles (3
    and 11 negative directions). The referee's 96 own starts with another seed: 39 at D5, 26 at the mirror,
    nothing below -1e-9.
[REF-FIX S7] R1-R4, R6 and R8 are NUMERICAL (finite differences of an integrated flow, Newton roots,
    finite-difference curvatures), not COMPUTER-ASSISTED. The rank, the parity control and the hashes keep
    COMPUTER-ASSISTED.
[REF-FIX S8] Control C2. "Controls at the freeze: C1-C8 True" is replaced by: C2 passed on the brief's three
    numbers (a, M_h, k) in both runs; a clause of the builder's own ((iv) to 1e-7 at a re-solved point) failed in
    run 1 and was relaxed before the freeze. Ruling of the main session, as the brief's author: the brief's
    control did not fail, so "failed control: no verdict" is not triggered and the verdict stands.
[REF-FIX minor] (iv) is quoted as +0.0334 (the referee's read-out +0.0334038 against the stored +0.0333859). The
    b_84 interval is [0.9131, 1.1124] with both edges interpolated. The second doublet's whole share of M_h is
    0.038 GeV. M_h without dK1 is not stable under the matching scale; only the number with dK1 is meaningful.
    "The rule did not fail" says that four responses are not degenerate (J' is square; condition 2.43).
[REF-FIX R5] The list of declared numbers is GL-JN2's with re-derived values for the four PQ-charged couplings
    and two declared items beside it: the sign of the partners and the setting of the rule. Not met; nothing is
    predicted.
Record: GL/NOTE.md s.7.13 and dated sentences at s.6.6, s.7.2, s.7.10, s.7.11, s.7.12.
'''

REP_HEAD = '''[REF-FIX, main session, 11 Nov 2026] REFEREED: working/referee_gljn4.txt (STANDS WITH CHANGES; 1 MUST-FIX, 8
SHOULD-FIX, 8 MINOR). Dispositions: working/DISPOSITIONS_GLJN4.txt, which take precedence over this report. The
word and every stored number stand. The body below is the builder's text, unchanged. Read with the closing section
"CORRECTIONS AFTER REFEREEING": s.0 ("No control failed"; item 1; item 6), s.2 ("one third"; the labels), s.3
("nothing was fitted to M_h here"), s.6 ("nearly the same"), s.7 ("All PASS"), s.9 and s.12.

'''

REP_ADD = BAR + '''
CORRECTIONS AFTER REFEREEING (main session, 11 Nov 2026; tag [REF-FIX]; DISPOSITIONS_GLJN4.txt takes precedence)
''' + BAR + '''
[REF-FIX M1; s.0 item 1, s.3, s.6, s.9] The Higgs flag holds by construction. At this benchmark the light sector
  is a function of E(m_R). With E(m_R) set exactly to the stored (untied) benchmark's and the fit closed
  [NUMERICAL, the referee's, post hoc, K1's iteration-1 couplings]:
    boundary                                      M_h with dK1   minus stored   tan beta
    stored (untied, A's direction)                124.922        -              0.565486
    tied, E(m_R) equal exactly                    124.828        -0.094         0.565498
    tied, the rule's direction (this test)        124.754        -0.168         0.564482
    opposite sign, E(m_R) equal exactly           124.881        -0.041         0.565592
    opposite sign, the rule's direction           124.917        -0.005         0.566090
  M_h responds to b_84 / b_86 only (30 GeV per unit): b_85 = 0 moves it by -0.015 GeV and b_93 = 0 by -0.0001
  GeV, so "b_85 moves by 3.4 without harm" (s.12) is not informative. The rule sets b_84 / b_86 from E_R6, which
  was fitted to a light Higgs upstream. Therefore:
  - s.3 "nothing was fitted to M_h here" holds for this test only; the coupling that sets M_h was re-set by the
    rule from the upstream fit.
  - s.0 item 1 and s.9 "GL-JN3's extra fitted number came from holding a direction solved for another boundary"
    is replaced by: the extra number is not needed when the direction is re-derived by the upstream rule, which
    re-applies the upstream fit of b_84. No fitted number was removed.
  - s.6 "different theories that the rule maps to nearly the same low-energy point" is a consequence of the
    common target. At equal E the two completions differ by 0.053 GeV.
  What the test establishes: the rule is non-degenerate on the tied vectors, and with the partners present
  (b_127 = -0.095 at Lambda_b) everything E(m_R) does not fix stays in place: ORDER with exact parity, the
  Hessian (+0.44 % against GL-JN2's stored K1), (iv) (-0.5 %), the left-triplet level (-0.15 %), the type-II
  coefficient (+0.19 %), the induced left vev (+0.35 %), the neutrino row, the closure.
[REF-FIX S1; s.0, s.9] "(re-tuned 1)" and "(re-tuned 2)" label the same benchmark. Control C6 (b) ran this chain
  from A's direction and accepted the b_84 factor 1.5194 at its first trial (a 0.97394, M_h with dK1 125.001
  GeV): (re-tuned 2) by the frozen rules. The rule's point is that point with b_84 / b_86 lower by 0.84 %.
  "Against GL-JN3: one fitted number fewer" is bookkeeping: sAF is back at 1 and the factor on b_84 is taken
  from the upstream fit instead.
[REF-FIX S2; s.0 item 6] Not "not blind in spirit": the Higgs flag was predictable to 0.05 GeV from the record
  (NOTE s.7.12's c_84(m_R) gives the factor 1.505; with the GL-JN3 referee's two points 124.7 GeV [ESTIMATE]).
  Blind were ORDER, the neutrino side, the closure and K2.
[REF-FIX S3; s.2, s.6, s.12] "The partner removes one third of the direct response": 0.666702 at point A's
  Lambda_b and L1 numbers; 0.658-0.693 for Lambda_b between 2.25e15 and 5e14; 0.6837 at pF 0.33; 0.6703 for entry
  93 even at A. Mechanism: the Delta_R-Delta_L portal quartic (basis entry 5, boundary value 2) mixes entries 84
  and 125 in the one-loop running with coefficients 120 and 30, which fixes the eigenvectors e_84 +- 0.5 e_125
  (the tied and the opposite-sign vectors); the eigenvalues are an integral of a running coupling.
[REF-FIX S4; s.0 item 3, s.10] The rule in other settings (the referee's, post hoc): M_h with dK1 at K1 is
  124.04-124.85 GeV over nine settings; the rule is linear to 2e-4 (non-linear version +0.005 GeV); the (y, s)
  at which the target is declared moves M_h by -0.7 GeV, and the stored untied benchmark by the same amount. The
  window survives everywhere. The setting of the rule is a declared item.
[REF-FIX S5; s.6] The other sign, post hoc: at the tied K1's iteration-1 couplings a 0.97229, 124.917 GeV, the
  pair {D5, mirror} lowest in a reduced search of 59 starts, the neutrino row admitted. No word.
[REF-FIX S6; s.3, s.10] The ends that are not D5 or its mirror: a second local minimum 4.58e-3 above D5 (Phi
  only; softest direction +1.86e-4); +4.671e-3 is a saddle; the both-triplet ends are saddles.
[REF-FIX S7; s.2-s.6] The columns labelled COMPUTER-ASSISTED that come from finite differences, Newton roots and
  numerically integrated runs are NUMERICAL.
[REF-FIX S8; s.0, s.7] "No control failed at the freeze" and "All PASS" are replaced by: C2 passed on the
  brief's three numbers in both runs; a clause of the builder's own failed in run 1 and was relaxed before the
  freeze. The main session, as the brief's author, rules that the verdict stands.
[REF-FIX minor] (iv) +0.0334. The b_84 interval [0.9131, 1.1124], both edges interpolated (s.3: no longer
  extrapolated). The second doublet's share of M_h 0.038 GeV. M_h without dK1 is not stable under the matching
  scale. "NOT REFEREED" in the header is superseded.
[REF-FIX R5; s.9] The list is GL-JN2's with re-derived values for the four PQ-charged couplings; declared items
  beside it: the sign of the partners and the setting of the rule. R5 not met; nothing is predicted.
'''


def sha(b):
    return hashlib.sha256(b).hexdigest()


def check_text(name, b):
    assert b'\r' not in b, name + ': carriage return'
    b.decode('ascii')
    for i, ln in enumerate(b.split(b'\n'), 1):
        assert len(ln) <= 118, '%s: line %d has %d characters' % (name, i, len(ln))


def main():
    for p in (PROT_BAK, REP_BAK, DIFF):
        if os.path.exists(p):
            print('refusing: exists', p)
            return 1
    prot = open(PROT, 'rb').read()
    rep = open(REP, 'rb').read()
    assert sha(prot) == OWN['prot'], 'protocol is not the file OWN_SHA256.txt lists'
    assert sha(rep) == OWN['rep'], 'report is not the file OWN_SHA256.txt lists'
    k = prot.index(MARKER) + len(MARKER)
    assert prot.count(MARKER) == 1 and k == PREFIX_LEN and sha(prot[:k]) == PREFIX_SHA
    assert prot.endswith(b'\n') and rep.endswith(b'\n')

    prot_new = prot + PROT_ADD.encode('ascii')
    head_end = rep.index(b'\n\n=====') + 2     # the first section bar; the header block ends with a blank line
    assert rep[head_end:head_end + 5] == b'=====', 'unexpected header shape'
    rep_new = rep[:head_end] + REP_HEAD.encode('ascii') + rep[head_end:] + b'\n' + REP_ADD.encode('ascii')
    check_text('protocol addition', PROT_ADD.encode('ascii'))
    check_text('report head', REP_HEAD.encode('ascii'))
    check_text('report addition', REP_ADD.encode('ascii'))
    assert prot_new[:k] == prot[:k] and sha(prot_new[:k]) == PREFIX_SHA

    open(PROT_BAK, 'wb').write(prot)
    open(REP_BAK, 'wb').write(rep)
    open(PROT, 'wb').write(prot_new)
    open(REP, 'wb').write(rep_new)

    out = []
    for name, a, b in (('working/GLJN4_PROTOCOL.txt', prot, prot_new), ('gljn4/GLJN4_REPORT.txt', rep, rep_new)):
        out.extend(difflib.unified_diff(a.decode('ascii').splitlines(True), b.decode('ascii').splitlines(True),
                                        'before/' + name, 'after/' + name, n=2))
    open(DIFF, 'wb').write(''.join(out).encode('ascii'))

    again = open(PROT, 'rb').read()
    k2 = again.index(MARKER) + len(MARKER)
    line = ('Prefix of GLJN4_PROTOCOL.txt after the corrections (main session, 11 Nov): %s bytes, sha256\n'
            '%s, equal to the witness.\n' % (format(k2, ','), sha(again[:k2])))
    assert k2 == PREFIX_LEN and sha(again[:k2]) == PREFIX_SHA
    open(DISP, 'ab').write(line.encode('ascii'))
    removed = sum(1 for ln in out if ln.startswith('-') and not ln.startswith('---'))
    print('protocol', len(prot), '->', len(prot_new), 'bytes; report', len(rep), '->', len(rep_new), 'bytes')
    print('prefix', k2, sha(again[:k2]))
    print('diff lines removed:', removed)
    print('backups sha:', sha(open(PROT_BAK, 'rb').read()) == OWN['prot'], sha(open(REP_BAK, 'rb').read()) == OWN['rep'])
    return 0


if __name__ == '__main__':
    sys.exit(main())
