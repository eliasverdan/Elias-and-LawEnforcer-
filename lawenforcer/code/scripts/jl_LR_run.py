"""jl_LR_run.py -- test LR of the frozen protocol RESULTS_2026-09-24_adjoint_parity_tests.md: LR.1 (structure) and
LR.2 (spontaneous parity breaking). LR.3 and LR.4 are in jl_fits.py. The pool workers import this module without
running the main block."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import jl_common as J
import math, json, time
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from jl_J_run import work


def say(*a):
    print(*a, flush=True)


if __name__ == '__main__':
    J.startup(__file__)
    t00 = time.time()
    rng = np.random.default_rng(777)
    ctrl = json.loads((J.RESULTS / 'jl_controls.json').read_text(encoding='utf-8'))
    ctrl_ok = all(v['ok'] for v in ctrl['verdicts'].values())
    say('controls (results/jl_controls.json): all pass = %s' % ctrl_ok)
    K6 = ctrl['K-J6']
    L1a, L1b = J.lock_L1()
    L2a, L2b = J.lock_L2(K6['lam_s_mR'])
    LOCKS = {'L1': (L1a, L1b), 'L2': (L2a, L2b)}
    rec = dict(controls_ok=ctrl_ok)

    # ==============================================================================================================
    say('\n==== LR.1 structure ====')
    FO = J.finite_objects()
    Gam, CL = FO['Gam'], FO['CL']
    Pm = Gam[6] @ Gam[7] @ Gam[8]
    Pi = np.linalg.inv(Pm)
    unit = float(np.max(np.abs(Pm @ Pm.conj().T - np.eye(FO['N']))))
    c6 = max(float(np.max(np.abs(Pm @ G - G @ Pm))) for G in FO['so6'])
    def span_res(Gs, M):
        A = np.array([np.concatenate([g.real.ravel(), g.imag.ravel()]) for g in Gs]).T
        v = np.concatenate([M.real.ravel(), M.imag.ravel()])
        c, *_ = np.linalg.lstsq(A, v, rcond=None)
        return float(np.linalg.norm(A @ c - v) / np.linalg.norm(v))
    sw1 = max(span_res(FO['suR'], Pm @ G @ Pi) for G in FO['suL'])
    sw2 = max(span_res(FO['suL'], Pm @ G @ Pi) for G in FO['suR'])
    okA = c6 < 1e-10 and sw1 < 1e-10 and sw2 < 1e-10
    say('  (a) P unitary (%.1e); |[P, spin(6)]| = %.1e; P su(2)_L P^-1 in su(2)_R: %.1e; P su(2)_R P^-1 in su(2)_L: %.1e'
        % (unit, c6, sw1, sw2))
    # relation to the real structure J = C o conj
    C = FO['C']
    rJp = float(np.max(np.abs(Pm @ C - C @ np.conj(Pm))))
    rJm = float(np.max(np.abs(Pm @ C + C @ np.conj(Pm))))
    say('  P J = s J P with s = %s (residuals %.1e for +, %.1e for -)' % ('+1' if rJp < 1e-10 else ('-1' if rJm < 1e-10 else '?'),
                                                                        rJp, rJm))
    resW = {}
    for lab, W in (('W66', FO['W66']), ('WE', FO['WE'])):
        resW[lab] = max(J.span_residual(W, Pm @ w @ Pi) for w in W)
        say('  (b) P maps %s (dim %d) into itself: worst relative residual %.2e' % (lab, len(W), resW[lab]))
    okB = all(v < 1e-10 for v in resW.values())
    D = FO['D_maj']
    PDP = Pm @ D @ Pi
    cL = max(float(np.max(np.abs(D @ G - G @ D))) for G in FO['suL'])
    cR_img = max(float(np.max(np.abs(PDP @ G - G @ PDP))) for G in FO['suR'])
    cR_D = max(float(np.max(np.abs(D @ G - G @ D))) for G in FO['suR'])
    inW = J.span_residual(FO['W66'], PDP)
    nD = float(np.linalg.norm(D))
    dm, dp = float(np.linalg.norm(D - PDP)) / nD, float(np.linalg.norm(D + PDP)) / nD
    okC = cL < 1e-10 and cR_img < 1e-10 and inW < 1e-10 and dm > 1e-3 and dp > 1e-3
    say('  (c) D_maj: |[D, su(2)_L]| = %.1e (su(2)_R: %.2f) ; P D P^-1 in W66: %.1e ; |[P D P^-1, su(2)_R]| = %.1e ; '
        '|D - PDP^-1|/|D| = %.3f, |D + PDP^-1|/|D| = %.3f' % (cL, cR_D, inW, cR_img, dm, dp))
    HOLDS = okA and okB and okC
    say('LR.1: %s' % ('HOLDS' if HOLDS else 'FAILS'))
    rec['LR1'] = dict(unitary=unit, so6=c6, swap=(sw1, sw2), J_relation=(rJp, rJm), menus=resW,
                      Dmaj=dict(comm_L=cL, comm_R=cR_D, img_in_W66=inW, img_comm_R=cR_img, diff=dm, sum=dp),
                      HOLDS=HOLDS)
    J.save_json('jl_LR_run.json', rec)

    # ==============================================================================================================
    say('\n==== LR.2 spontaneous parity breaking ====')
    tasks, keys = [], []
    def add(key, p, nrand, bound):
        keys.append(key)
        tasks.append(('LR', p, 99991 * len(keys) + 5, nrand, bound))
    RHO = [-1.0 + 0.5 * k for k in range(11)]
    CT = {}
    for L, (al, be) in LOCKS.items():
        lam0 = al + be
        cT = 0.5 * (be + 2 * lam0)
        CT[L] = cT
        for rho in RHO:
            for rp in (-1.0, 0.0, 1.0):
                for rpp in (-0.5, 0.0, 0.5):
                    p = J.params(alpha=al, beta=be, mA2=64.0, mT2=64.0, lA1=0.5, lT=0.5, muA=0.0, muT=16 * math.sqrt(cT),
                                 rho=rho * lam0, rhop=rp * lam0, rhopp=rpp * lam0)
                    add(('scan', L, rho, rp, rpp), p, 9, True)
        for kx in (0.0, 0.1, 1.0):
            p = J.params(alpha=al, beta=be, mA2=64.0, mT2=-1.0, lA1=0.5, lT=0.5, muA=0.0, muT=0.5, rho=3 * lam0, kTx=kx)
            add(('light', L, kx), p, 9, True)
    say('  %d tasks' % len(tasks))
    t1 = time.time()
    res = {}
    with ProcessPoolExecutor(max_workers=10) as ex:
        for key, r in zip(keys, ex.map(work, tasks, chunksize=4)):
            res[key] = r
    say('  pool finished in %.0f s' % (time.time() - t1))
    LR2 = {}
    for L, (al, be) in LOCKS.items():
        lam0 = al + be
        cT = CT[L]
        thr = (2 * lam0 - cT) / lam0
        say('  %s (c_T = %.6f, D6 thresholds at c_A = 0: rho/lambda0 > %.4f and (rho + rho\')/lambda0 > %.4f)'
            % (L, cT, thr, thr))
        n_one, agree, n_cmp, table = 0, 0, 0, []
        for rp in (-1.0, 0.0, 1.0):
            for rpp in (-0.5, 0.0, 0.5):
                row = ''
                for rho in RHO:
                    r = res[('scan', L, rho, rp, rpp)]
                    c = r['cls']
                    ch = {'SM': 'S', 'TWO-SIDED': 'T', 'SPREAD': 's', 'ANTI': 'a', 'NONE': 'n', 'UNBOUNDED': 'U',
                          'OTHER-T': 't'}.get(c, 'o')
                    if r.get('amb'):
                        ch = '?'
                    row += ch
                    if c == 'SM' and not r.get('amb'):
                        n_one += 1
                    if c != 'UNBOUNDED':
                        pred = (rho > thr) and (rho + rp > thr)
                        n_cmp += 1
                        agree += (pred == (c == 'SM'))
                    table.append(dict(rho=rho, rhop=rp, rhopp=rpp, cls=c, amb=r.get('amb'), side=None))
                say('    rho\'/l0 = %+.1f rho\'\'/l0 = %+.1f : rho/l0 = -1 ... 4 : %s' % (rp, rpp, row))
        LR2[L] = dict(cT=cT, n_one_sided_SM=n_one, D6_agreement=agree / max(n_cmp, 1), n_compared=n_cmp, table=table)
        say('  %s: one-sided SM points %d ; agreement with D6 (bounded points) %.3f' % (L, n_one, agree / max(n_cmp, 1)))
        for kx in (0.0, 0.1, 1.0):
            r = res[('light', L, kx)]
            say('  %s light-triplet check (m_T^2 = -1, rho = 3 lambda0), kappa_Tx = %.1f: class %s ; tau_L = %s ; tau_R = %s'
                % (L, kx, r['cls'], ('%.3e' % r['tauL']) if 'tauL' in r else '-', ('%.3e' % r['tauR']) if 'tauR' in r else '-'))
            LR2[L]['light_%.1f' % kx] = dict(cls=r['cls'], tauL=r.get('tauL'), tauR=r.get('tauR'))
    ONE = {L: LR2[L]['n_one_sided_SM'] > 0 for L in LOCKS}
    say('LR.2: ' + ', '.join('%s %s' % (L, 'ONE-SIDED' if ONE[L] else 'NOT ONE-SIDED') for L in LOCKS))
    rec.update(LR2=LR2, ONE_SIDED=ONE)
    J.save_json('jl_LR_run.json', rec)
    say('\nSUMMARY LR (LR.1, LR.2): LR.1 %s ; LR.2 L1 %s, L2 %s ; time %.0f s'
        % ('HOLDS' if HOLDS else 'FAILS', ONE['L1'], ONE['L2'], time.time() - t00))
