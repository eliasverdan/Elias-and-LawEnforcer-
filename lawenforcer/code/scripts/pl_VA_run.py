"""pl_VA_run.py -- VA (recorded, not decisive): vacuum alignment from Planck-zero quartics, along P's and Q's central
solutions.

Protocol: RESULTS_2026-09-24_planck_scale_tests.md, section 4.
Usage (Codex 3.12 runtime): python pl_VA_run.py > ../results/pl_VA_run_runN_output.txt
Record: ../results/pl_VA_run.json
Needs: ../results/pl_P_run.json and ../results/pl_Q_run.json.

SET-UP.
- Field: X in M_{4x2}(C), with V4 = alpha (tr X^+X)^2 + beta_X tr((X^+X)^2).
- Boundary: alpha = beta_X = 0 at k_tr.
- Running: one loop, down to m_R, along the PS trajectory of each central solution (g4, gR and f from the engine
  trajectory):
    16 pi^2 d alpha/dt  = S_alpha(alpha, beta_X) + B_alpha(g4, gR) - 12 C2 alpha  + [4 f^2 alpha]
    16 pi^2 d beta_X/dt = S_beta(alpha, beta_X)  + B_beta(g4, gR)  - 12 C2 beta_X + [4 f^2 beta_X - 4 f^4]
- S, B and C2 are the scalar loops, gauge boxes and Casimir. pl_common.va_coefficients() computes them from explicit
  generators, and the K-VA control checks them.

MAJORANA FERMION LOOP (the bracketed terms), in the declared ansatz M_{N,k} = f s_k.
- s_k are the singular values of X, normalised so that on the nu_R line s is A.1's radial field.
- Then sum_k M_{N,k}^4 = 4 f^4 tr((X^+X)^2), so the box -4 f^4 enters beta_X only.
- The wave-function term, 4 f^2 per quartic, is A.1's nu_R-line value applied to the whole multiplet, as gauge
  invariance of a genuine Yukawa coupling would require.

READING AT m_R.
- ALIGNED if beta_X < 0 and alpha + beta_X > 0; MISALIGNED otherwise.
- ROBUSTLY MISALIGNED if the gauge-plus-scalar part alone (the bracketed terms dropped) is misaligned.
"""
import sys, math, time, json
import pl_common as C
C.startup(__file__)
import numpy as np

E, I = C.E, C.I
K1 = C.K1
rec = {}
T0 = time.time()


def say(*a):
    print(*a, flush=True)


co, _ = C.va_coefficients()
bxa, bxb, sc, cas = co['box']['alpha'], co['box']['beta'], co['scalar'], co['casimir']
say('coefficients (16pi^2 beta): box_alpha = %.5f g4^4 %+.5f g4^2 gR^2 %+.5f gR^4 ; box_beta = %.5f g4^4 %+.5f g4^2 gR^2 %+.5f gR^4'
    % (bxa['g4_4'], bxa['g4_2gR_2'], bxa['gR_4'], bxb['g4_4'], bxb['g4_2gR_2'], bxb['gR_4']))
say('  scalar: alpha: %.3f a^2 %+.3f a b %+.3f b^2 ; beta: %.3f a^2 %+.3f a b %+.3f b^2 ; C2 = %.4f g4^2 + %.4f gR^2'
    % (sc['alpha']['aa'], sc['alpha']['ab'], sc['alpha']['bb'], sc['beta']['aa'], sc['beta']['ab'], sc['beta']['bb'],
       cas['c4'], cas['cR']))


def rhs(t, y, tr, with_f, with_scalar=True):
    a, b = y
    s = E.ps_state(tr, t)[0]
    G4, GR = s[0] * s[0], s[2] * s[2]
    F = s[5] * s[5] if with_f else 0.0
    C2 = cas['c4'] * G4 + cas['cR'] * GR
    Ba = bxa['g4_4'] * G4 * G4 + bxa['g4_2gR_2'] * G4 * GR + bxa['gR_4'] * GR * GR
    Bb = bxb['g4_4'] * G4 * G4 + bxb['g4_2gR_2'] * G4 * GR + bxb['gR_4'] * GR * GR
    Sa = (sc['alpha']['aa'] * a * a + sc['alpha']['ab'] * a * b + sc['alpha']['bb'] * b * b) if with_scalar else 0.0
    Sb = (sc['beta']['aa'] * a * a + sc['beta']['ab'] * a * b + sc['beta']['bb'] * b * b) if with_scalar else 0.0
    da = K1 * (Sa + Ba - 12.0 * C2 * a + 4.0 * F * a)
    db = K1 * (Sb + Bb - 12.0 * C2 * b + 4.0 * F * b - 4.0 * F * F)
    return [da, db]


def reading(a, b):
    return 'ALIGNED' if (b < 0 and a + b > 0) else 'MISALIGNED'


def run_va(label, pt):
    tr = pt['tr']
    tk, tR = tr.t_start, max(tr.x[0], tr.tm)
    tL = tr.tL
    out = {}
    for (tag, wf, ws) in [('full', True, True), ('gauge_scalar', False, True), ('gauge_only', False, False)]:
        sol = E.integrate(rhs, tk, tR, [0.0, 0.0], args=(tr, wf, ws), dense=True)
        a, b = [float(v) for v in sol.y[:, -1]]
        aL, bL = [float(v) for v in sol.sol(tL)]
        out[tag] = dict(alpha_mR=a, beta_mR=b, alpha_Lambda=aL, beta_Lambda=bL, reading=reading(a, b),
                        bounded_rank_one=a + b > 0, bounded_spread=a + b / 2 > 0)
        say('  %-12s at Lambda: alpha %+.3e beta_X %+.3e | at m_R: alpha %+.4e beta_X %+.4e  alpha+beta_X %+.4e  '
            'alpha+beta_X/2 %+.4e -> %s' % (tag, aL, bL, a, b, a + b, a + b / 2, out[tag]['reading']))
    verdict = 'ROBUSTLY MISALIGNED' if out['gauge_scalar']['reading'] == 'MISALIGNED' else out['full']['reading']
    out['majorana_contribution_beta_mR'] = out['full']['beta_mR'] - out['gauge_scalar']['beta_mR']
    out['engine_lam_s_mR'] = float(pt['y_mR'][8])
    out['verdict'] = verdict
    say('  Majorana contribution to beta_X(m_R): %+.4e ; alpha + beta_X (full) = %+.4e against the reduced engine lam_s(m_R)'
        ' = %+.4e (different scalar-loop content)' % (out['majorana_contribution_beta_mR'],
                                                       out['full']['alpha_mR'] + out['full']['beta_mR'], out['engine_lam_s_mR']))
    say('  VA (%s): %s' % (label, verdict))
    return out


for (lab, fname) in [('P', 'pl_P_run.json'), ('Q', 'pl_Q_run.json')]:
    say('\n================ VA along %s\'s central solution ================' % lab)
    try:
        js = json.loads((C.RESULTS / fname).read_text(encoding='utf-8'))
        cen = js['central']
    except Exception as e:
        say('record %s not readable: %s' % (fname, e)); rec[lab] = dict(error=str(e)); continue
    if not cen.get('ok'):
        say('%s has no central solution; VA not run' % lab); rec[lab] = dict(error='no central solution'); continue
    cfg = C.cfg_pl()
    cfg['Mt_in'] = cen.get('Mt_in', I['Mt']) if lab == 'Q' else I['Mt']
    pt = C.run_point(np.array(cen['u'], float), cfg)
    say('  recomputed central point: M_h = %.6f (record %.6f), M_t = %.6f (record %.6f), m_R = %.5e, k_tr -> m_R over %.2f e-folds'
        % (pt['Mh'], cen['Mh'], pt['Mt'], cen['Mt'], pt['mR'], pt['tr'].t_start - max(pt['tr'].x[0], pt['tr'].tm)))
    rec[lab] = run_va(lab, pt)
    rec[lab]['recomputed'] = dict(Mh=pt['Mh'], Mt=pt['Mt'], Mh_record=cen['Mh'], Mt_record=cen['Mt'])

say('\nSUMMARY VA: P %s ; Q %s ; %.0f s' % (rec.get('P', {}).get('verdict', rec.get('P', {}).get('error')),
                                         rec.get('Q', {}).get('verdict', rec.get('Q', {}).get('error')), time.time() - T0))
C.save_json('pl_VA_run.json', rec)
