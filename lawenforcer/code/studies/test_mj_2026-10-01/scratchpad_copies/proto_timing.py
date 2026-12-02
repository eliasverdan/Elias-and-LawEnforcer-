"""Scratch prototype (builder, pre-freeze, no Sigma): timing of the 22-coupling running along Test M's LRT trajectory,
and the reproduction of T2's recorded c(m_R) (central f_L = f and recorded f_L = 0)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, os, time, json, math, pathlib, hashlib
SCR = pathlib.Path(str(_REPO / "code/scripts"))
sys.path.insert(0, str(SCR / '_deps'))
sys.path.insert(0, str(SCR))
import msig_common as S
import dt2_quartics as QT
import numpy as np
from scipy.integrate import solve_ivp
P, M, E, C, J = S.P, S.M, S.E, S.C, S.J
RES = SCR.parent / 'results'

z = np.load(RES / 'dt4_beta_tables_fcc2e27f7d6a.npz')
box = {k[4:]: z[k] for k in z.files if k.startswith('box_')}
Sm = {k[2:]: z[k] for k in z.files if k.startswith('S_')}
Ym = {k[2:]: z[k] for k in z.files if k.startswith('Y_')}
Q = z['Q']
print('tables', sorted(box), sorted(Sm), sorted(Ym), Q.shape)


class BT:
    pass


bt = BT(); bt.box, bt.S, bt.Y, bt.Q = box, Sm, Ym, Q
IDX = QT.IDX
Q2 = Q.reshape(22, 484)
B6 = np.array([box[k] for k in ('44', 'LL', 'RR', '4L', '4R', 'LR')]).T   # 22 x 6
S4, SL, SR_ = Sm['4'], Sm['L'], Sm['R']
YP, YXR, YXL = Ym['Phi'], Ym['XR'], Ym['XL']
iP1, iP2, iqR, iqL, ip2R, ip2L = IDX['Phi1'], IDX['Phi2'], IDX['qR'], IDX['qL'], IDX['pi2R'], IDX['pi2L']


def beta_fast(c, g4, gL, gR, yt, yn, f, fL):
    G4, GL, GR = g4 * g4, gL * gL, gR * gR
    T, Nn, F, FL = yt * yt, yn * yn, f * f, fL * fL
    b = B6 @ np.array([G4 * G4, GL * GL, GR * GR, G4 * GL, G4 * GR, GL * GR])
    b = b + Q2 @ np.outer(c, c).ravel()
    b = b - 3.0 * ((G4 * S4 + GL * SL + GR * SR_) @ c)
    b = b + ((3 * T + Nn) * YP + F * YXR + FL * YXL) @ c
    kap = -(6 * T * T + 2 * Nn * Nn)
    b[iP1] += kap
    b[iP2] += -2.0 * kap
    b[iqR] += -4.0 * F * F
    b[iqL] += -4.0 * FL * FL
    b[ip2R] += -8.0 * F * Nn
    b[ip2L] += -8.0 * FL * Nn
    return b


rng = np.random.default_rng(1)
for _ in range(3):
    c = rng.normal(size=22) * 0.1
    a = rng.uniform(0.3, 0.9, size=7)
    x1 = QT.Beta.beta(bt, c, *a)
    x2 = beta_fast(c, *a)
    print('fast vs QT.Beta.beta: %.2e' % (np.max(np.abs(x1 - x2)) / np.max(np.abs(x1))))
t0 = time.time()
for _ in range(2000):
    QT.Beta.beta(bt, c, *a)
t1 = time.time()
for _ in range(2000):
    beta_fast(c, *a)
t2 = time.time()
print('per call: QT %.1f us, fast %.1f us' % ((t1 - t0) / 2000 * 1e6, (t2 - t1) / 2000 * 1e6))

# Test M's central point, as T2's testM_point
MP = json.loads((RES / 'mp_run.json').read_text(encoding='utf-8'))
CEN = MP['central']
NSTAR, MT_REC = CEN['n'], CEN['Mt']
with J.swap_content(M.CONTENTS['LRT']):
    u0, Mt0 = M.content_guess('LRT', log=print)
    state = dict(u=np.array(u0, float), Mt=MT_REC, s=None)
    ts = time.time()
    s = M.q_at(NSTAR, {}, state, (np.array(u0, float), Mt0))
    print('q_at: %.1f s ; M_h %.6f M_t %.6f' % (time.time() - ts, s['point']['Mh'], s['point']['Mt']))
    pt = s['point']; tr = pt['tr']
    cfg = pt['cfg']
    # time one down_run (run_point)
    ts = time.time()
    for _ in range(5):
        r = C.run_point(np.array(s['u'], float), cfg)
    print('run_point: %.3f s each' % ((time.time() - ts) / 5))
    ts = time.time()
    for _ in range(5):
        trx = E.down_run(np.array(s['u'][:3], float), 0.0, dict(cfg, pl_yuk_L=tuple(s['u'][3:])),
                         t_end=math.log(E.INPUTS['MZ']), dense=True)
    print('down_run only: %.3f s each' % ((time.time() - ts) / 5))

seg = tr.segments[0][0]
lo, hi = seg.t[-1], seg.t[0]


def run22(fl, fast=True):
    bf = beta_fast if fast else (lambda c, *a: QT.Beta.beta(bt, c, *a))

    def rhs(t, c):
        y = seg.sol(min(max(t, lo), hi))
        f = y[5]
        return QT.K1 * bf(c, y[0], y[1], y[2], y[3], y[4], f, f if fl == 'f' else 0.0)
    return solve_ivp(rhs, (tr.t_start, tr.tm), np.zeros(22), method='DOP853', rtol=1e-10, atol=1e-13, dense_output=True)


D2 = json.loads((RES / 'dt2_run.json').read_text(encoding='utf-8'))
for fl, key in (('f', 'central'), ('0', 'fL0')):
    for fast in (False, True):
        ts = time.time()
        sol = run22(fl, fast)
        dt = time.time() - ts
        cm = sol.y[:, -1]
        ref = D2[key]['c_mR']
        dev = max(abs(cm[IDX[n]] - ref[n]) for n in QT.NAMES)
        print('f_L=%s fast=%s: %.3f s, nfev %d, max |dc(m_R)| vs T2 record %.2e' % (fl, fast, dt, sol.nfev, dev))
    lam = cm[iP1] - ((cm[IDX['pi1R']] + cm[IDX['pi2R']]) / 2) ** 2 / (cm[IDX['tR']] + cm[IDX['qR']])
    print('   full-running Schur complement %.10f' % lam)
print('g_R(m_R) =', tr.yps_m[2], ' y_t^PS(m_R) =', tr.yps_m[3], ' m_R =', tr.mR)
