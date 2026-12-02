#!/usr/bin/env python3
# Gate 673 certificate -- registered in CW_UNIVERSALITY_SCOPING_GATE_v94.md
# (frozen 2026-08-20; author approved the registration as frozen, in-session).
# Scoping gate in the 662 idiom: quotation-verification of the five grounding
# facts + the freeze of the five objects gates 674/675/676 consume.
# No evaluation of the principle happens here; no data comparison anywhere.
import hashlib, json, os
from pathlib import Path
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
ROOT = Path(__file__).resolve().parents[1]
G5, G6 = ROOT / 'gates' / '500-599', ROOT / 'gates' / '600-699'
CHECKS = []
def check(t, n, c, d=''):
    ok = bool(c); CHECKS.append((t, n, ok, d))
    print(('[PASS] ' if ok else '[FAIL] ') + t + ': ' + n + ((' -- ' + d) if d else ''))
    return ok
def flat(p): return ' '.join(p.read_text(encoding='utf-8', errors='replace').split())

def main():
    note = flat(G6 / 'CW_UNIVERSALITY_SCOPING_GATE_v94.md')
    plan = flat(ROOT / 'workplans' / 'P_CWU_WORKPLAN.md')
    g552 = flat(G5 / 'CAP_KAHLER_STABILISATION_GATE_v94.md')
    g551 = flat(G5 / 'EPSILON_SCALE_GATE_v94.md')
    g652 = flat(G6 / 'ZETA_EXPOSURE_CENSUS_GATE_v94.md')
    s232 = flat(ROOT / 'scripts' / '232_hosotani_r_derivation_quotient_selection.py')
    s233 = flat(ROOT / 'scripts' / '233_orientation_deanchoring.py')
    s237 = flat(ROOT / 'scripts' / '237_quotient_moduli_hessian.py')

    check('P', 'registration frozen + held-for-review; workplan carries the hypothesis and the '
               'anti-tuning disclosures (steering numbers on the table BEFORE the freeze)',
          'Everything above this line was frozen' in note
          and 'HELD FOR AUTHOR REVIEW' in note
          and 'Every modulus left flat by the committed action is physical only at an' in plan
          and '0.6006' in plan
          and 'The functional freezes at 673 before any' in plan)

    check('P', 'GROUNDING 1 (the free layer): g.552 verdict + mechanisms verified by quotation',
          'IS A FLAT DIRECTION OF THE COMMITTED ACTION' in g552
          and 'EXACTLY DEGENERATE along `η`' in g552
          and 'a₂ ∝ R = 0` identically' in g552
          and 'a₄` carries no Kähler-class dependence either' in g552
          and 'the condition is vacuous' in g552 and 'b₂⁺(cap) = 0' in g552
          and 'π₁(P) = 1' in g552 and 'The deck does not act there.' in g552
          and 'irreducible boundary datum' in g552
          and 'unavailable as a stabiliser inside this framework' in g552
          and 'the direction `η` is the genuine moduli coordinate' in g551)

    check('P', 'GROUNDING 2 (the record names the missing-input class): the g.552 minimal-new-input clause',
          'a stabilisation mechanism the committed content does not contain' in g552
          and 'quantum corrections beyond `a₄`' in g552)

    check('P', 'GROUNDING 3 (the matter channel is open; the declared probe and its honest caveats)',
          'That leaves **matter**' in g552
          and 'regulated low-lying spectral sum of the fibre operator `A(z)†A(z)`' in g552
          and 'extremum in **1 of 3** directions' in g552
          and 'wandering, not stationary' in g552
          and 'No joint stationary point.' in g552,
          'variation exists; NO critical point within ±10% of η₀ -- disclosed: '
          'if 675 forces, η* lies beyond the probed ball and η₀ is not expected selected')

    check('P', 'GROUNDING 4 (the safe class): g.652 Casimir-class quotations',
          'reduces per unit time to exactly this Casimir energy' in g652
          and 'class (SAFE)' in g652 and 'Bernoulli assembly (SAFE)' in g652)

    check('P', 'GROUNDING 5 (machinery + precedent named in-record): KN CTRL grade; the CW precedent clause',
          'residual `< 1e-8`' in g552
          and 'all converged and all inside the chamber' in g552
          and 'r = 25/106` Wilson-line CW precedent (sc.233/237)' in g552
          and 'in the manner the framework already fixed `r = 25/106` for a Wilson-line modulus' in g552)

    check('P', 'THE PRECEDENT PINNED EXACTLY: sc.233 = strict LOCAL minimum (Hessian positive-definite '
               'at derived r, committed orientation); sc.237 = total moduli Hessian positive; sc.232 = '
               'the GLOBAL-energetics HONEST NEGATIVE, disclosed and EXCLUDED as any calibration target',
          'POSITIVE-DEFINITE (reference vacuum is a strict local minimum)' in s233
          and 'positive-definite iff r > 2/11' in s233
          and 'TOTAL quotient moduli Hessian is positive' in s237
          and 'HONEST NEGATIVE' in s232
          and 'is NOT the energetic minimum' in s232
          and 'r = c_F/c_B = f_spin/f_vec = 25/106 EXACT' in s232,
          'calibration is frozen at LOCAL-EXTREMALITY grade; the precedent IS a CW-minimum '
          'selection at that grade -- EXIT X does not fire')

    FROZEN = {
        'F': ('F(eta1, eta0) = E_Cas(eta1) - E_Cas(eta0). E_Cas(eta) = the zeta(-1/2)-regulated '
              'zero-point sum (the sc.129/130/197 Casimir idiom; Gate-652-safe smooth-power class) '
              'over the spectrum of the fibre operator A(z)^dag A(z) of the committed matter '
              'content on the KN family at moduli direction eta, at the declared z-sample of '
              'g.552 T4. DIFFERENCES along the moduli only; no absolute normalization anywhere; '
              'any log-weighted absolute trace in any chain of this arc = automatic EXIT H/P.'),
        'chamber': ('eta in the unit sphere of the rank-6 real Cartan direction space modulo Weyl '
                    '(the g.551 direction space); reference eta0 = the committed 447-451 point; '
                    'in-chamber = no root wall crossed AND KN residual < 1e-8 (the g.552 CTRL '
                    'idiom); out-of-chamber points reported and excluded, never averaged in.'),
        'calibration_674': ('MUST-PASS at LOCAL-EXTREMALITY grade: with the frozen zeta(-1/2) '
                            'Casimir method, reproduce sc.233 T9 (reference-vacuum Hessian '
                            'POSITIVE-DEFINITE at derived r = 25/106, committed orientation; '
                            'window r > 2/11) and sc.237 T19 (TOTAL quotient moduli Hessian '
                            'positive). The global-energetic-minimum claim is NOT a target '
                            '(sc.232 HONEST NEGATIVE disclosed). K-CAL: failure kills the arc.'),
        'forcing_675': ('Buckets: UNIQUE = exactly one interior critical point with '
                        'positive-definite Hessian in-chamber. DISCRETE = finitely many (>1); '
                        'NO tie-breaker is frozen here, so DISCRETE>1 is FAMILY-grade at 677. '
                        'FLAT (K-FLAT) = variation below declared tolerance in every tested '
                        'direction -- 677 determined: DECLINE (conservativity precedent). '
                        'RUNAWAY (K-RUN) = monotone to every chamber wall. FAMILY (K-FAM) = '
                        'non-isolated critical set. Disclosed expectation from g.552 T4: '
                        'variation exists, no critical point within +-10% of eta0.'),
        'seal_676': ('Compute-and-seal at eta*: the 449-CORE and 451-FLUX aggregates; the E_core '
                     'concentration C against the g.631 curvature-variant window. NO certificate '
                     'in this arc compares any number to data; sealed values open only at 677 '
                     'with the author; rows 2/10 remain PARKED (un-parking = author decision '
                     'outside the workplan).'),
    }
    fh = hashlib.sha256(json.dumps(FROZEN, sort_keys=True).encode()).hexdigest()
    check('O', 'the five objects FROZEN and hashed; 674/675/676 consume the hash and may not extend them',
          all(len(v) > 100 for v in FROZEN.values()) and len(FROZEN) == 5,
          'FREEZE_SHA256=' + fh[:20])
    for k in sorted(FROZEN):
        print('  [FROZEN] ' + k + ': ' + FROZEN[k])

    ok = all(o for _, _, o, _ in CHECKS)
    ex = ('EXIT Z -- SCOPED AND FROZEN: all grounding quotations verify; the five objects are '
          'frozen and hashed; 674/675 armed') if ok else 'EXIT X -- GROUNDING FAILURE'
    payload = {'gate': 673, 'frozen': FROZEN, 'freeze_sha256': fh,
               'checks': [(t, n, o) for t, n, o, _ in CHECKS], 'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc673-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
