"""Prototype of the scale chain (copied from notes/kk_repair_2026-09-27/working/quotient_running.py); ONLY the named
control reproductions are evaluated here (blindness)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

K1 = 1.0 / (16 * math.pi ** 2)
Mt, Mh, als, MW = 172.57, 125.20, 0.1180, 80.3692
yt0 = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
g2_0 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
gY0 = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
g3_0 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
g1_0 = math.sqrt(5 / 3) * gY0
REP = {'SU3': {'1': (1, 0, 0), '3': (3, .5, 4 / 3), '3b': (3, .5, 4 / 3), '6': (6, 2.5, 10 / 3), '8': (8, 3, 3)},
       'SU2': {'1': (1, 0, 0), '2': (2, .5, .75), '3': (3, 2, 2)}}
CG = {'SU3': 3.0, 'SU2': 2.0, 'U1': 0.0}


def coeffs(factors, fermions, scalars):
    n = len(factors)
    b = np.array([-11 / 3 * CG[f] for f in factors])
    B = np.diag([-34 / 3 * CG[f] ** 2 for f in factors])
    for kind, lst in (('F', fermions), ('S', scalars)):
        for reps, mult in lst:
            data = []
            for f, r in zip(factors, reps):
                data.append((1, r * r, r * r) if f == 'U1' else REP[f][r])
            dims = [d[0] for d in data]
            S2 = [data[a][1] * np.prod([dims[c] for c in range(n) if c != a]) for a in range(n)]
            C2 = [d[2] for d in data]
            for a in range(n):
                if kind == 'F':
                    b[a] += mult * 2 / 3 * S2[a]
                    B[a, a] += mult * (2 * C2[a] + 10 / 3 * CG[factors[a]]) * S2[a]
                else:
                    b[a] += mult * 1 / 3 * S2[a]
                    B[a, a] += mult * (4 * C2[a] + 2 / 3 * CG[factors[a]]) * S2[a]
                for c in range(n):
                    if c != a:
                        B[a, c] += mult * (2.0 if kind == 'F' else 4.0) * C2[c] * S2[a]
    return b, B


s35 = math.sqrt(3 / 5)
SMF = ['U1', 'SU2', 'SU3']
SM_FERM = [((s35 / 6, '2', '3'), 3), ((-s35 * 2 / 3, '1', '3b'), 3), ((s35 / 3, '1', '3b'), 3),
           ((-s35 / 2, '2', '1'), 3), ((s35, '1', '1'), 3)]
SM_SCAL = [((s35 / 2, '2', '1'), 1)]
bSM, BSM = coeffs(SMF, SM_FERM, SM_SCAL)
LRF = ['SU3', 'SU2', 'SU2', 'U1']
qt = lambda bl: math.sqrt(3 / 8) * bl
LR_FERM = [(('3', '2', '1', qt(1 / 3)), 3), (('3b', '1', '2', qt(-1 / 3)), 3),
           (('1', '2', '1', qt(-1)), 3), (('1', '1', '2', qt(1)), 3)]
PHI = (('1', '2', '2', 0.0), 1)
CONT = {'LR-chi': [PHI, (('1', '1', '2', qt(-1)), 1), (('1', '2', '1', qt(-1)), 1)],
        'LR-Delta': [PHI, (('1', '1', '3', qt(2)), 1), (('1', '3', '1', qt(2)), 1)]}
CB = {k: coeffs(LRF, LR_FERM, v) for k, v in CONT.items()}
print('LR-chi b', CB['LR-chi'][0], 'LR-Delta b', CB['LR-Delta'][0])
YUK2_SM = np.array([17 / 10, 3 / 2, 2.0])
YUK2_LR = np.array([2.0, 1.5, 1.5, 0.5])


def sm_rhs(t, y, loops=2):
    g = y[:3]; yt = y[3]; G2 = g * g
    dg = g * G2 * (K1 * bSM + (K1 * K1 * (BSM @ G2 - YUK2_SM * yt * yt) if loops == 2 else 0))
    dyt = K1 * yt * (4.5 * yt * yt - 17 / 20 * G2[0] - 9 / 4 * G2[1] - 8 * G2[2])
    return list(dg) + [dyt]


def lr_rhs(t, y, b, B, loops=2):
    g = y[:4]; yt = y[4]; G2 = g * g
    dg = g * G2 * (K1 * b + (K1 * K1 * (B @ G2 - YUK2_LR * yt * yt) if loops == 2 else 0))
    dyt = K1 * yt * (4.5 * yt * yt - 8 * G2[0] - 9 / 4 * G2[1] - 9 / 4 * G2[2] - 1 / 4 * G2[3])
    return list(dg) + [dyt]


OPT = dict(rtol=1e-10, atol=1e-12, method='DOP853')


def run_sm(mu1, loops=2):
    s = solve_ivp(sm_rhs, (math.log(Mt), math.log(mu1)), [g1_0, g2_0, g3_0, yt0], args=(loops,), **OPT)
    return s.y[:, -1]


def to_lr(ysm, off_bt=0.0):
    g1, g2, g3, yt = ysm
    a1i, a2i = 4 * math.pi / g1 ** 2, 4 * math.pi / g2 ** 2
    ati = 2.5 * a1i - 1.5 * a2i + off_bt
    return [g3, g2, g2, math.sqrt(4 * math.pi / ati), yt]


def crossing(mR, cont, loops=2, delta=0.0, off_bt=0.0, mu_max=1e20):
    b, B = CB[cont]
    y0 = to_lr(run_sm(mR, loops), off_bt)
    s = solve_ivp(lr_rhs, (math.log(mR), math.log(mu_max)), y0, args=(b, B, loops), dense_output=True, **OPT)
    f = lambda L: 4 * math.pi / s.sol(L)[0] ** 2 - 4 * math.pi / s.sol(L)[3] ** 2 - delta
    Ls = np.linspace(math.log(mR), math.log(mu_max), 400)
    v = [f(L) for L in Ls]
    for i in range(len(Ls) - 1):
        if v[i] * v[i + 1] <= 0:
            L = brentq(f, Ls[i], Ls[i + 1], xtol=1e-12)
            return math.exp(L), s.sol(L)
    return None, None


for loops in (1, 2):
    f = lambda L: (lambda ysm: 4 * math.pi / ysm[2] ** 2 - (2.5 * 4 * math.pi / ysm[0] ** 2 - 1.5 * 4 * math.pi / ysm[1] ** 2))(run_sm(math.exp(L), loops))
    L = brentq(f, math.log(1e10), math.log(1e17), xtol=1e-10)
    print('SM crossing %d-loop: %.4e ; g2 there %.6f' % (loops, math.exp(L), run_sm(math.exp(L), loops)[1]))
for cont, mR, loops, ref in (('LR-chi', 1.545e9, 2, 5.016e17), ('LR-chi', 2.213e9, 1, 5.038e17),
                             ('LR-Delta', 1.699e6, 2, 5.017e17), ('LR-Delta', 5.412e6, 1, 5.038e17)):
    mu, y = crossing(mR, cont, loops)
    print('%s %d-loop m_R = %.4e -> crossing %.4e (record %.3e) rel %.1e' % (cont, loops, mR, mu, ref, mu / ref - 1))
