"""Referee scratch (Test M-Sigma, round 1). GAUGE-ONLY and Sigma-free checks. No M_t, M_h, n* or Q solve with Sigma.

A. Independent re-derivation of one- and two-loop PS gauge coefficients (own implementation of the standard
   Machacek-Vaughn formulas, not pt_engine.ps_gauge_coeffs), compared with the protocol's hand values.
B. Gauge-only running at FIXED x (the map's recorded LRT solutions at several k_tr): g_L(k_tr) with Sigma above
   M_Sigma for M_Sigma in {m_R (plain swap), 10 m_R, 1e15, 2e15, 3e15, 4e15} against LRT, through the production path
   (pl_upper_start through msig_common's wrapper), as control K7 does. For M_Sigma >= Lambda the fixed-x gauge fit is
   exact (the SM couplings at M_t do not depend on the running above Lambda), so the lift of g_L(k_tr) there is the
   member's own. Reported: the fractional lift of g_L(k_tr) and hence of the MPP identity's y_t(k_tr) at fixed n_k
   (y_t(k_tr) = g_L (3/(6 + 2 n_k^2))^(1/4) is linear in g_L). No Yukawa-to-M_t mapping is computed.
"""
import os, sys, math, json, pathlib
os.environ.setdefault('MSIG_DRY', '1')
SCR = pathlib.Path(__file__).resolve().parents[3] / 'scripts'
sys.path.insert(0, str(SCR))
sys.path.insert(0, str(SCR / '_deps'))
import msig_common as S
import numpy as np
from fractions import Fraction as Fr
P, M, E, C, J = S.P, S.M, S.E, S.C, S.J

# ------------------------------------------------------------------------------------------------ A
SU4 = {'1': (1, Fr(0), Fr(0)), '4': (4, Fr(1, 2), Fr(15, 8)), '4b': (4, Fr(1, 2), Fr(15, 8)),
       '6': (6, Fr(1), Fr(5, 2)), '10': (10, Fr(3), Fr(9, 2)), '15': (15, Fr(4), Fr(4))}
SU2 = {'1': (1, Fr(0), Fr(0)), '2': (2, Fr(1, 2), Fr(3, 4)), '3': (3, Fr(2), Fr(2))}
CG = (Fr(4), Fr(2), Fr(2))


def coeffs(ferm, scal):
    """Own implementation: Weyl fermions, complex scalars (mult 1/2 = real)."""
    b = [Fr(-11, 3) * c for c in CG]
    B = [[Fr(0)] * 3 for _ in range(3)]
    for a in range(3):
        B[a][a] = Fr(-34, 3) * CG[a] ** 2
    for kind, lst in (('F', ferm), ('S', scal)):
        for (r4, rL, rR, m) in lst:
            m = Fr(m).limit_denominator(4)
            reps = (SU4[r4], SU2[rL], SU2[rR])
            dim = [r[0] for r in reps]
            for a in range(3):
                others = 1
                for c in range(3):
                    if c != a:
                        others *= dim[c]
                S2a = reps[a][1] * others
                if kind == 'F':
                    b[a] += m * Fr(2, 3) * S2a
                    B[a][a] += m * (2 * reps[a][2] + Fr(10, 3) * CG[a]) * S2a
                else:
                    b[a] += m * Fr(1, 3) * S2a
                    B[a][a] += m * (4 * reps[a][2] + Fr(2, 3) * CG[a]) * S2a
                for c in range(3):
                    if c != a:
                        B[a][c] += m * (2 if kind == 'F' else 4) * reps[c][2] * S2a
    return b, B


F = [('4', '2', '1', 3), ('4b', '1', '2', 3)]
LRT = [('1', '2', '2', 1), ('4', '1', '2', 1), ('4', '2', '1', 1), ('1', '1', '3', Fr(1, 2)), ('1', '3', '1', Fr(1, 2))]
SIG = ('15', '2', '2', 1)
bL, BL = coeffs(F, LRT)
bS, BS = coeffs(F, LRT + [SIG])
print('A. own derivation')
print('   b(LRT)       =', [str(x) for x in bL])
print('   b(LRT+Sigma) =', [str(x) for x in bS])
print('   bab(LRT)     =', [[str(x) for x in r] for r in BL])
print('   Sigma shift  =', [[str(BS[i][j] - BL[i][j]) for j in range(3)] for i in range(3)])
hand_b = [Fr(-10), Fr(-2), Fr(-2)]
hand_B = [[Fr(-117, 2), Fr(15, 2), Fr(15, 2)], [Fr(75, 2), Fr(26), Fr(3)], [Fr(75, 2), Fr(3), Fr(26)]]
hand_dB = [[Fr(896, 3), Fr(48), Fr(48)], [Fr(240), Fr(65), Fr(45)], [Fr(240), Fr(45), Fr(65)]]
okA = (bL == hand_b and BL == hand_B and all(BS[i][j] - BL[i][j] == hand_dB[i][j] for i in range(3) for j in range(3))
       and [bS[i] - bL[i] for i in range(3)] == [Fr(16, 3), Fr(5), Fr(5)])
print('   protocol hand values reproduced exactly:', okA)

# ------------------------------------------------------------------------------------------------ B
cur = json.loads((S.SR / 'results' / 'pbm_curve_LRT.json').read_text(encoding='utf-8'))


def gL_at_ktr(u, k_tr, swap, spec=None):
    x = np.array(u[:3], float)
    cfg = C.cfg_pl(n_target=1.5, k_tr=float(k_tr))
    cfg['pl_yuk_L'] = tuple(float(v) for v in u[3:6])
    import contextlib
    cm = S.member_ctx(spec) if spec is not None else contextlib.nullcontext()
    with J.swap_content(swap), cm:
        with S.threshold_at(x):
            tk, yk, up = C.pl_upper_start(x, 0.0, cfg)
    return float(yk[1]), float(yk[0])


print('\nB. gauge-only g_L(k_tr) at FIXED x (the map\'s LRT solution at each k); lift = g_L/g_L(LRT) - 1')
print('   (for M_Sigma >= Lambda the fixed-x gauge fit is exact; for M_Sigma < Lambda x would be refitted)')
rows = []
pts = [('16.25', cur['points']['16.25']), ('16.50', cur['points']['16.50']), ('17.00', cur['points']['17.00']),
       ('17.50', cur['points']['17.50']), ('anchor', cur['anchor'])]
thr_list = [('m_R (central, plain swap)', None), ('10 m_R', ('rel', 10.0)), ('1e15', ('abs', 1e15)),
            ('2e15', ('abs', 2e15)), ('3e15', ('abs', 3e15)), ('4e15', ('abs', 4e15))]
hdr = '   %-8s %-10s %-10s' % ('log10 k', 'Lambda', 'gL(LRT)') + ''.join('%-14s' % t[0][:13] for t in thr_list)
print(hdr)
for lab, r in pts:
    u = r['snap']['u']
    k = 10.0 ** (r['logk'] if lab != 'anchor' else S.LMPLR)
    g0, _ = gL_at_ktr(u, k, M.SC_LRT)
    line = '   %-8s %-10.3e %-10.6f' % (lab, math.exp(u[0] + u[1]), g0)
    lifts = []
    for tl, thr in thr_list:
        if thr is None:
            g, _ = gL_at_ktr(u, k, M.SC_LRT + [SIG])
        else:
            g, _ = gL_at_ktr(u, k, M.SC_LRT, dict(key='ref', content='LRT', thr=thr, sigma=SIG))
        lifts.append(g / g0 - 1)
        line += '%+-14.4f' % (g / g0 - 1)
    rows.append(dict(point=lab, logk=math.log10(k), Lambda=math.exp(u[0] + u[1]), gL_LRT=g0,
                     lifts=dict(zip([t[0] for t in thr_list], lifts))))
    print(line)
print('\n   ratio of each lift to the central member\'s lift:')
for rw in rows:
    c = rw['lifts'][thr_list[0][0]]
    print('   %-8s ' % rw['point'] + ''.join('%-14.3f' % (rw['lifts'][t[0]] / c) for t in thr_list))
json.dump(dict(A_ok=okA, B=rows), open(pathlib.Path(__file__).with_suffix('.json'), 'w'), indent=1)
