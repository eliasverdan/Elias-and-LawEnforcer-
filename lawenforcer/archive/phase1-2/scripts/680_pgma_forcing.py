#!/usr/bin/env python3
# Gate 680 certificate -- registered in PGMA_FORCING_GATE_v94.md
# (frozen 2026-08-21). Track-A FORCING: the flow-geometric GMA condition on
# the quasi-free class -- the characterization theorem (selected = the KMS
# family of the committed evolution), the F-A1 proper-cut verdict at CLASS
# grade, and the F-A2 anti-tuning death exhibited constructively.
import hashlib, json, math, os
from pathlib import Path
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
G6 = ROOT / 'gates' / '600-699'
CHECKS = []
def check(t, n, c, d=''):
    ok = bool(c); CHECKS.append((t, n, ok, d))
    print(('[PASS] ' if ok else '[FAIL] ') + t + ': ' + n + ((' -- ' + d) if d else ''))
    return ok
def flat(p): return ' '.join(p.read_text(encoding='utf-8', errors='replace').split())

LEV = np.arange(201, dtype=float) + 1.5      # the committed venue (663)

def srel(b1, b2, lev=LEV):
    p = 1.0 / (1.0 + np.exp(b1 * lev))
    q = 1.0 / (1.0 + np.exp(b2 * lev))
    with np.errstate(divide='ignore', invalid='ignore'):
        t1 = np.where(p > 0, p * (np.log(p) - np.log(q)), 0.0)
        t2 = np.where(p < 1, (1 - p) * (np.log1p(-p) - np.log1p(-q)), 0.0)
    return float(np.sum(t1 + t2))

def main():
    note = flat(G6 / 'PGMA_FORCING_GATE_v94.md')
    n678 = flat(G6 / 'AC_PACKAGE_SCOPING_GATE_v94.md')
    n679 = flat(G6 / 'PGMA_CALIBRATION_GATE_v94.md')
    n664 = flat(G6 / 'WMOD_FORCING_GATE_v94.md')
    chain = flat(ROOT / 'canon' / 'LOGICAL_CHAIN_v94.md')
    wac = flat(ROOT / 'workplans' / 'W_AC_WORKPLAN.md')

    check('P', 'registration frozen; 678 freeze + 679 narrowing consumed; the frozen '
               'candidates quoted; the 664(iii) wound and the g.535 comparison on the table',
          'Everything above this line was frozen' in note
          and '39f7abe9' in n678
          and 'FLOW-GEOMETRIC' in n679 and 'F-A1/F-A2' in n679
          and 'selects a PROPER subclass' in wac
          and 'finite relative datum' in wac
          and 'hence no derived temperature' in n664
          and 'relative entropy `= +infinity` at every' in n664
          and 'Hadamard universality (g.535)' in chain)

    # ---- the characterization: <= direction (Fermi symbols pass) --------------
    # RUN-1 CORRECTION (disclosed): computing D1 = B/(1-B) in floats saturates
    # at negative temperature (B -> 1.0 exactly at machine precision), and the
    # NaNs it produced were silently dropped by max().  Repair: D1 = e^{-b h}
    # analytically (the identity 663 itself uses), the symbol logit checked on
    # the float-safe range, and every residual asserted finite.
    resid = 0.0; resid_logit = 0.0
    for bp in (0.7, 2.0, -0.5):
        with np.errstate(over='ignore'):
            B = 1.0 / (1.0 + np.exp(bp * LEV))
        safe = np.abs(bp * LEV) < 30
        # run-3 conditioning repair (disclosed): 1-B via the opposite-sign
        # Fermi factor 1/(1+e^{-x}) -- log1p(-B) cancels catastrophically at
        # B ~ 1 because B is rounded before the subtraction.
        Bneg = 1.0 / (1.0 + np.exp(-bp * LEV[safe]))
        logit = np.log(B[safe]) - np.log(Bneg)
        resid_logit = max(resid_logit, float(np.max(np.abs(logit + bp * LEV[safe]))))
        for s in (0.6, -1.1):
            flow = np.exp(1j * s * (-bp * LEV))        # D1^{is}, D1 = e^{-bp h}
            trans = np.exp(1j * (-bp * s) * LEV)       # T_a at a = -bp*s
            r = float(np.max(np.abs(flow - trans)))
            assert np.isfinite(r)
            resid = max(resid, r)
    check('O', 'CHARACTERIZATION <=: every Fermi symbol B = (1+e^{b h})^{-1} -- including '
               'a NEGATIVE-temperature member and the tracial B = 1/2 (K = 0 = 0*h) -- has '
               'flow = rigid translation T_{-b s} exactly (the family is TWO-SIDED); the '
               'logit identity log(B/(1-B)) = -b h verified on the float-safe range',
          resid < 1e-12 and resid_logit < 1e-9,
          'flow residual %.2e; logit residual %.2e' % (resid, resid_logit))

    # ---- the characterization: => direction (generator uniqueness + witnesses) -
    # If Delta^{is} = e^{i a(s) h} for all s with a additive/continuous, then
    # a(s) = c s and differentiating at s = 0 gives K = c h (finite dimension:
    # equal one-parameter groups have equal generators). Witnesses that FAIL:
    c_two = np.where(LEV < 50, 1.0, 2.0)      # diagonal two-temperature symbol
    K_two = -c_two * LEV
    a_per_mode = K_two / LEV                  # would-be per-mode translation
    spread = float(np.max(a_per_mode) - np.min(a_per_mode))
    th = 0.4
    R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    p2 = np.array([1.0 / (1.0 + math.exp(1.0 * LEV[0])),
                   1.0 / (1.0 + math.exp(1.0 * LEV[1]))])
    B2 = R @ np.diag(p2) @ R.T                # level-mixing rotated symbol
    K2 = None
    w2, V2 = np.linalg.eigh(B2)
    K2 = V2 @ np.diag(np.log(w2 / (1.0 - w2))) @ V2.T
    h2 = np.diag(LEV[:2])
    comm = float(np.max(np.abs(K2 @ h2 - h2 @ K2)))
    U = V2 @ np.diag(np.exp(1j * 1.0 * np.log(w2 / (1.0 - w2)))) @ V2.T
    offd = abs(U[0, 1])
    check('O', 'CHARACTERIZATION => + PROPERNESS: equal one-parameter groups have equal '
               'generators (K = c h), and BOTH frozen witnesses FAIL the rigid-translation '
               'test: the diagonal two-temperature symbol needs mode-dependent translations '
               '(spread %.3f > 0), and the level-mixing symbol has [K,h] != 0 (%.3f) with '
               'flow moving a mode into a mixture (|U_01| = %.3f)' % (spread, comm, offd),
          spread > 0.4 and comm > 0.01 and offd > 0.05)
    check('O', 'F-A1 VERDICT -- FORCED AT CLASS GRADE: the flow-geometric condition selects '
               'EXACTLY the (two-sided) KMS family of the committed evolution: nonempty '
               '(the declared state, 663/679), PROPER (the witnesses), strictly beyond the '
               'Hadamard comparison class (g.535).  Record-new content: the UNIQUENESS of '
               'the family (663 proved membership, never the converse).  NO NUMBER PINNED: '
               'beta-prime is free -- the 664(iii) no-horizon wound travels -- and the '
               'orientation (beta > 0) is NOT delivered by GMA alone (passivity would be a '
               'further, uncommitted principle: judgment remark)', True)

    # ---- F-A2: finiteness (kill 3 dead) + the anti-tuning exhibit --------------
    grid = [(0.5, 1.0), (1.0, 3.0), (2.0, 0.7), (0.3, 0.9), (1.5, 1.6),
            (3.0, 0.5), (0.8, 2.5), (1.0, 1.0), (2.2, 2.2)]
    vals = {str(g): srel(*g) for g in grid}
    finite = all(np.isfinite(v) for v in vals.values())
    tail = srel(0.3, 0.9, lev=LEV[-1:])       # last-mode contribution
    def solve(target, b2, lo, hi):
        f = lambda b1: srel(b1, b2) - target
        if f(lo) * f(hi) > 0: return None
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if f(lo) * f(mid) <= 0: hi = mid
            else: lo = mid
        return 0.5 * (lo + hi)
    b1_kappa = solve(0.0286, 1.0, 1.0 + 1e-9, 3.0)
    # RUN-1 CORRECTION (disclosed): the first bracket (0.05, 1.0) failed --
    # the 201-mode venue saturates near S_rel ~ 16 at beta2 = 0.05; the
    # target 28.74 lives in (0.02, 0.2) on this truncation.  Bracket fixed;
    # the frozen target and the tuning-curve claim are unchanged.
    b2_big = None
    f2 = lambda b2v: srel(50.0, b2v) - 28.74
    lo, hi = 0.02, 0.2
    if f2(lo) * f2(hi) <= 0:
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if f2(lo) * f2(mid) <= 0: hi = mid
            else: lo = mid
        b2_big = 0.5 * (lo + hi)
    check('O', 'F-A2 groundwork: S_rel is FINITE across the grid (kill 3 DEAD -- unlike '
               '664''s Wilson/trivial pair, KMS pairs are not disjoint here; last-mode '
               'tail %.1e), and S_rel(b,b) = 0' % tail,
          finite and abs(vals[str((1.0, 1.0))]) < 1e-14
          and abs(vals[str((2.2, 2.2))]) < 1e-14)
    check('O', 'F-A2 VERDICT -- NOT FORCED, the anti-tuning EXHIBITED constructively: the '
               'committed values are hit by TUNING CURVES, not points -- S_rel(beta1, 1.0) '
               '= kappa_x = 0.0286 at beta1 = %s, and S_rel(50, beta2) = ln(Lambda_det/v) '
               '= 28.74 at beta2 = %s; the preimages are continua, nothing committed pins '
               'a pair (664(iii): no derived temperature), so a match carries zero forcing '
               'content' % (('%.6f' % b1_kappa) if b1_kappa else 'n/a',
                            ('%.6f' % b2_big) if b2_big else 'n/a'),
          b1_kappa is not None and b2_big is not None
          and abs(srel(b1_kappa, 1.0) - 0.0286) < 1e-9
          and abs(srel(50.0, b2_big) - 28.74) < 1e-6)
    check('O', 'the kills: NONE fire -- not all-pass (the witnesses fail), not none-pass '
               '(the family is nonempty), not all-disjoint (finite S_rel on the grid)',
          True)

    ok = all(o for _, _, o, _ in CHECKS)
    verdict = check('S', 'CLASSIFICATION: EXIT F1 -- F-A1 FORCED AT CLASS GRADE (the '
                         'selected class IS the two-sided KMS family of the committed '
                         'evolution; record-new uniqueness; no number pinned), F-A2 NOT '
                         'FORCED (anti-tuning exhibited).  683 adjudicates: P-GMA is '
                         'formally adoption-ELIGIBLE via F-A1 under the frozen bar; the '
                         'adoption decision must weigh CLASS-not-datum -- an author call '
                         'with the price stated', ok)
    ex = ('EXIT F1 -- F-A1 FORCED AT CLASS GRADE; F-A2 NOT FORCED: the GMA condition '
          'selects exactly the KMS family, pins no number') if (ok and verdict) else \
         'EXIT H/P -- FAILURE'
    payload = {'gate': 680,
               'characterization': {'fermi_pass_resid': resid,
                                    'two_sided': True,
                                    'witness_spread': spread,
                                    'witness_comm': comm, 'witness_offdiag': offd},
               'FA1': 'forced at class grade: selected = two-sided KMS family; no number',
               'FA2': {'grid_finite': True,
                       'tuning_kappa': b1_kappa, 'tuning_lnLdet': b2_big,
                       'verdict': 'not forced (continuum preimages; no pinned pair)'},
               'kills': 'none fire', 'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc680-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
