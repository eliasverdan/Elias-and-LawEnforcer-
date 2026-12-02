"""g5_scan.py -- Gap 5 (OA sec. 5 item 5): the twisted-sector G_3221 heterotic variant, weights first, then data.
Protocol: ../PROTOCOL.txt (sha256 in ../FREEZE.txt; checked at start). Run from this folder with a Python that has scipy:
    python g5_scan.py > g5_scan_output.txt          controls, then the test
    python g5_scan.py --controls-only               controls only (the pre-freeze run)
Lines marked ENGINE below are lines 10-126 of
notes/obstruction_audit_2026-10-28/working/U_work/two_step_line_2loop.py, copied verbatim. That file copies lines 13-134
of notes/kk_repair_2026-09-27/working/quotient_running.py (27 Sep), the record's two-loop engine. Everything after the
ENGINE block is new (3 Nov 2026).
Variant (c) (OA sec. 2): SU(4) broken by an orbifold twist at the string scale; left-moving currents
SU(3)_k3 x SU(2)_k x SU(2)_k x U(1)_{B-L} at level kt in SU(4) normalisation (h = (3/8)(B-L)^2/kt).
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'
import sys, math, hashlib, pathlib, time
from fractions import Fraction as Fr
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
PROTO = HERE.parent / 'PROTOCOL.txt'
PROTO_SHA = '1cd912947eec8e4e31fc64195819cc91dd0fcfda0b2e25933645050ae9aaaae4'   # FREEZE.txt, amendment A1
CONTROLS_ONLY = '--controls-only' in sys.argv


def _sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


print('protocol sha256 =', _sha(PROTO) if PROTO.exists() else None)
if not CONTROLS_ONLY and (PROTO_SHA is None or _sha(PROTO) != PROTO_SHA):
    print('ABORT: PROTOCOL.txt hash differs from the frozen hash', PROTO_SHA)
    sys.exit(2)
print('script sha256 =', _sha(__file__))

# ================================================================ ENGINE (verbatim, see the docstring)
out = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)

MBAR = 2.435e18
K1 = 1.0 / (16 * math.pi ** 2)
# ---------------------------------------------------------------- SM inputs (engine formulae)
Mt, Mh, als, MW = 172.57, 125.20, 0.1180, 80.3692
yt0 = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
g2_0 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
gY0 = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
g3_0 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
g1_0 = math.sqrt(5 / 3) * gY0
say('SM MS-bar at mu = M_t = %.2f: g1 %.5f g2 %.5f g3 %.5f yt %.5f ; alpha^-1 = %.3f %.3f %.3f'
    % (Mt, g1_0, g2_0, g3_0, yt0, 4 * math.pi / g1_0 ** 2, 4 * math.pi / g2_0 ** 2, 4 * math.pi / g3_0 ** 2))

# ---------------------------------------------------------------- general gauge coefficients
REP = {  # (dim, T, C2) per factor type
    'SU3': {'1': (1, 0, 0), '3': (3, .5, 4 / 3), '3b': (3, .5, 4 / 3), '6': (6, 2.5, 10 / 3), '8': (8, 3, 3)},
    'SU2': {'1': (1, 0, 0), '2': (2, .5, .75), '3': (3, 2, 2)},
}
CG = {'SU3': 3.0, 'SU2': 2.0, 'U1': 0.0}
def coeffs(factors, fermions, scalars):
    """factors: list of types ('SU3','SU2','U1'); fermions/scalars: list of (reps tuple, mult) with U1 entries = charge.
    fermions = left-handed Weyl; scalars = complex (use mult 0.5 for a real multiplet)."""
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

# SM validation
s35 = math.sqrt(3 / 5)
SMF = ['U1', 'SU2', 'SU3']
SM_FERM = [((s35 / 6, '2', '3'), 3), ((-s35 * 2 / 3, '1', '3b'), 3), ((s35 / 3, '1', '3b'), 3),
           ((-s35 / 2, '2', '1'), 3), ((s35, '1', '1'), 3)]
SM_SCAL = [((s35 / 2, '2', '1'), 1)]
bSM, BSM = coeffs(SMF, SM_FERM, SM_SCAL)
BSM_ref = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
say('SM validation: b =', np.round(bSM, 6), ' max|B - ref| =', float(np.max(np.abs(BSM - BSM_ref))))
assert np.allclose(bSM, [41 / 10, -19 / 6, -7]) and np.allclose(BSM, BSM_ref)

# ---------------------------------------------------------------- LR contents (factors SU3, SU2L, SU2R, U1~)
LRF = ['SU3', 'SU2', 'SU2', 'U1']
qt = lambda bl: math.sqrt(3 / 8) * bl      # SU(4)-normalised B-L charge
LR_FERM = [(('3', '2', '1', qt(1 / 3)), 3), (('3b', '1', '2', qt(-1 / 3)), 3),
           (('1', '2', '1', qt(-1)), 3), (('1', '1', '2', qt(1)), 3)]
PHI = (('1', '2', '2', 0.0), 1)
CONTENTS = {
    'LR-Delta (Phi + Delta_R + Delta_L)': [PHI, (('1', '1', '3', qt(2)), 1), (('1', '3', '1', qt(2)), 1)],
    'LR-chiT  (Phi + chi_R + chi_L + T_R + T_L; = Test M LRT projected by W_B)':
        [PHI, (('1', '1', '2', qt(-1)), 1), (('1', '2', '1', qt(-1)), 1), (('1', '1', '3', 0.0), 0.5), (('1', '3', '1', 0.0), 0.5)],
    'LR-chi   (Phi + chi_R + chi_L)': [PHI, (('1', '1', '2', qt(-1)), 1), (('1', '2', '1', qt(-1)), 1)],
    'LR-DeltaR only (Phi + Delta_R; parity-asymmetric)': [PHI, (('1', '1', '3', qt(2)), 1)],
    'LR-Delta + (8,2,2) octet bidoublet (from the Phi/C3 tower, if light)':
        [PHI, (('1', '1', '3', qt(2)), 1), (('1', '3', '1', qt(2)), 1), (('8', '2', '2', 0.0), 1)],
}
for k, v in CONTENTS.items():
    b, B = coeffs(LRF, LR_FERM, v)
    CONTENTS[k] = dict(sc=v, b=b, B=B)
    say('%-70s b = %s' % (k[:70], np.round(b, 4)))

# ---------------------------------------------------------------- RGEs
YUK2_SM = np.array([17 / 10, 3 / 2, 2.0])            # two-loop y_t^2 feedback (U1, SU2, SU3)
YUK2_LR = np.array([2.0, 1.5, 1.5, 0.5])             # top-only estimate (SU3, SU2L, SU2R, U1~); see report
def sm_rhs(t, y, loops=2):
    g = y[:3]; yt = y[3]; G2 = g * g
    dg = g * G2 * (K1 * bSM + (K1 * K1 * (BSM @ G2 - YUK2_SM * yt * yt) if loops == 2 else 0))
    dyt = K1 * yt * (4.5 * yt * yt - 17 / 20 * G2[0] - 9 / 4 * G2[1] - 8 * G2[2])
    return list(dg) + [dyt]
def lr_rhs(t, y, C, loops=2):
    g = y[:4]; yt = y[4]; G2 = g * g
    dg = g * G2 * (K1 * C['b'] + (K1 * K1 * (C['B'] @ G2 - YUK2_LR * yt * yt) if loops == 2 else 0))
    dyt = K1 * yt * (4.5 * yt * yt - 8 * G2[0] - 9 / 4 * G2[1] - 9 / 4 * G2[2] - 1 / 4 * G2[3])
    return list(dg) + [dyt]
OPT = dict(rtol=1e-10, atol=1e-12, method='DOP853')
def run_sm(mu1, loops=2):
    s = solve_ivp(sm_rhs, (math.log(Mt), math.log(mu1)), [g1_0, g2_0, g3_0, yt0], args=(loops,), **OPT)
    return s.y[:, -1]
def to_lr(ysm):
    g1, g2, g3, yt = ysm
    a1i, a2i = 4 * math.pi / g1 ** 2, 4 * math.pi / g2 ** 2
    ati = 2.5 * a1i - 1.5 * a2i          # alpha1^-1 = 3/5 alphaR^-1 + 2/5 alpha~^-1, alphaR = alpha2
    return [g3, g2, g2, math.sqrt(4 * math.pi / ati), yt]
def lr_path(mR, C, mu_max, loops=2):
    y0 = to_lr(run_sm(mR, loops))
    s = solve_ivp(lr_rhs, (math.log(mR), math.log(mu_max)), y0, args=(C, loops), dense_output=True, **OPT)
    return s
def crossing(mR, C, loops=2, delta=0.0, mu_max=1e20):
    """scale where alpha3^-1 - alpha~^-1 = delta (delta = threshold offset at the matching scale)."""
    s = lr_path(mR, C, mu_max, loops)
    f = lambda L: 4 * math.pi / s.sol(L)[0] ** 2 - 4 * math.pi / s.sol(L)[3] ** 2 - delta
    Ls = np.linspace(math.log(mR), math.log(mu_max), 400)
    v = [f(L) for L in Ls]
    for i in range(len(Ls) - 1):
        if v[i] * v[i + 1] <= 0:
            L = brentq(f, Ls[i], Ls[i + 1], xtol=1e-12)
            return math.exp(L), s.sol(L)
    return None, None

# ================================================================ END OF ENGINE; gap-5 code (new, 3 Nov 2026)
C_MIN = CONTENTS['LR-Delta (Phi + Delta_R + Delta_L)']
AI = lambda g: 4 * math.pi / g ** 2
MNU, VEV = 0.05e-9, 246.22          # GeV: heaviest light neutrino for the seesaw estimate; Higgs vev
KAP = 5.27e17                       # GeV: M_s = KAP g_s (Kaplunovsky 1988, weakly coupled heterotic)
TOL_LOG, GS_MAX, MR_MIN = 0.3, 1.5, 1e4   # PROTOCOL sec. 3.3


# ---------------------------------------------------------------- Part A: strict-K2 conditions and weight floors
def cond_K(kt):
    """(K): (-1)^F = c in U(1)_{B-L}; h(J_c) = 3 kt/2 must be 1/2 mod 1."""
    return (Fr(3, 2) * kt) % 1 == Fr(1, 2)


def cond_Q(kt, k):
    """(Q): q = (c, -1_L, -1_R) acts trivially; h(J_c J_L J_R) = 3kt/2 + k/4 + k/4 is an integer."""
    return (Fr(3, 2) * kt + Fr(k, 2)) % 1 == 0


def cond_R(k3, kt):
    """(R): r = (w, exp(-2 pi i (B-L))) acts trivially; h(J_w J_r) = k3/3 + 2kt/3 is an integer."""
    return (Fr(k3, 3) + Fr(2, 3) * kt) % 1 == 0


def floors(k3, k, kt):
    """Primary weights of the states that must be massless (h <= 1). kL = kR = k."""
    hu = lambda bl: 3.0 / 8.0 * bl * bl / float(kt)
    h2 = lambda j: j * (j + 1) / (k + 2)
    h3 = (4.0 / 3.0) / (k3 + 3)
    return {'Delta_R (1,1,3)_2': hu(2) + h2(1), 'Delta_L (1,3,1)_2': hu(2) + h2(1), 'Phi (1,2,2)_0': 2 * h2(0.5),
            'Q_L (3,2,1)_1/3': h3 + h2(0.5) + hu(1 / 3), 'Q_R (3,1,2)_1/3': h3 + h2(0.5) + hu(1 / 3),
            'L_L (1,2,1)_-1': h2(0.5) + hu(-1), 'L_R (1,1,2)_-1': h2(0.5) + hu(-1)}


def c_sugawara(k3, k):
    return 8.0 * k3 / (k3 + 3) + 2 * 3.0 * k / (k + 2) + 1.0


# ---------------------------------------------------------------- Part B: tree-level string matching on the data
A10, A20, A30 = AI(g1_0), AI(g2_0), AI(g3_0)    # alpha^-1 at M_t (engine inputs), U1 GUT-normalised


def one_loop(k3, k, kt):
    """Exact one-loop solution of a3/k3 = aL/k = at/kt (x = ln(mu/Mt), y = ln(mR/Mt)); None if singular."""
    p = 1 / (2 * math.pi)
    # a3(mu) = A30 + 7 p x ; aL(mu) = A20 + (19/6) p y + (7/3) p (x - y)
    # at(mu) = 2.5 (A10 - 4.1 p y) - 1.5 (A20 + (19/6) p y) - 7 p (x - y)
    # eq1: k a3 - k3 aL = 0 ; eq2: k at - kt aL = 0  (linear in x, y)
    a1 = [k * 7 * p - k3 * (7 / 3) * p, -k3 * ((19 / 6) - (7 / 3)) * p]
    c1 = -(k * A30 - k3 * A20)
    a2 = [-k * 7 * p - kt * (7 / 3) * p, k * (-2.5 * 4.1 * p - 1.5 * (19 / 6) * p + 7 * p) - kt * ((19 / 6) - (7 / 3)) * p]
    c2 = -(k * (2.5 * A10 - 1.5 * A20) - kt * A20)
    M = np.array([a1, a2])
    if abs(np.linalg.det(M)) < 1e-14:
        return None
    x, y = np.linalg.solve(M, [c1, c2])
    if not (-50 < x < 50 and -50 < y < 50):      # amendment A1: out of range, discarded by the prefilter
        return None
    mu, mR = Mt * math.exp(x), Mt * math.exp(y)
    aL = A20 + (19 / 6) * p * y + (7 / 3) * p * (x - y)
    return mu, mR, aL


def unify_point(s, mR, k3, k, mu_max=1e21):
    """On an LR path s from mR: the scale above mR where a3/k3 = aL/k (alphas^-1), or None."""
    f = lambda L: AI(s.sol(L)[0]) / k3 - AI(s.sol(L)[1]) / k
    Ls = np.linspace(math.log(mR), math.log(mu_max), 240)
    v = [f(L) for L in Ls]
    for i in range(len(Ls) - 1):
        if v[i] * v[i + 1] <= 0:
            return brentq(f, Ls[i], Ls[i + 1], xtol=1e-12)
    return None


def F2(lmR, k3, k, kt):
    """at/kt - aL/k at the unify point of the LR path starting at mR = e^lmR; (value, mu, a3i, aLi, ati)."""
    mR = math.exp(lmR)
    s = lr_path(mR, C_MIN, 1e21, loops=2)
    L = unify_point(s, mR, k3, k)
    if L is None:
        return None
    y = s.sol(L)
    a3i, aLi, ati = AI(y[0]), AI(y[1]), AI(y[3])
    return ati / kt - aLi / k, math.exp(L), a3i, aLi, ati


def two_loop(k3, k, kt, lo=1e2, hi=1e19, n=36):
    """Two-loop solution(s) of a3/k3 = aL/k = at/kt with mR < mu. Returns a list of dicts."""
    grid = np.linspace(math.log(lo), math.log(hi), n)
    vals = [F2(L, k3, k, kt) for L in grid]
    sols = []
    for i in range(n - 1):
        a, b = vals[i], vals[i + 1]
        if a is None or b is None or a[0] * b[0] > 0:
            continue
        lm = brentq(lambda L: F2(L, k3, k, kt)[0], grid[i], grid[i + 1], xtol=1e-9)
        r = F2(lm, k3, k, kt)
        mR, mu, a3i, aLi, ati = math.exp(lm), r[1], r[2], r[3], r[4]
        if mu <= mR:
            continue
        gs = math.sqrt(4 * math.pi * k / aLi)
        Ms = KAP * gs
        sols.append(dict(mR=mR, mu=mu, a3i=a3i, aLi=aLi, ati=ati, gs=gs, Ms=Ms, mism=math.log10(mu / Ms),
                         ynu=math.sqrt(2 * MNU * mR) / VEV))
    return sols


# ---------------------------------------------------------------- controls
def controls():
    print('CONTROLS')
    ok = True
    # KG-1: the engine's SM validation ran at import (assert passed if we are here)
    print('[PASS] KG-1 engine SM validation (b and B of the SM, asserted at import)')
    # KG-2: the record's two-loop line point
    mu, y = crossing(1.698e6, C_MIN, loops=2)
    a3i, aLi = AI(y[0]), AI(y[1])
    k2 = abs(mu / 5.018e17 - 1) < 2e-3 and abs(a3i - 49.339) < 2e-3 and abs(aLi - 43.847) < 2e-3
    print('[%s] KG-2 OA line point: m_R 1.698e6 -> mu %.4e, 1/a3 = 1/at %.3f, 1/aL %.3f (OA: 5.018e17, 49.339, 43.847)'
          % ('PASS' if k2 else 'FAIL', mu, a3i, aLi))
    ok &= k2
    # KG-3: equal levels reproduce the three-coupling point
    sol = two_loop(3, 3, 3)
    k3c = len(sol) == 1 and abs(sol[0]['mR'] / 3.236e10 - 1) < 5e-3 and abs(sol[0]['mu'] / 2.315e15 - 1) < 5e-3
    print('[%s] KG-3 equal levels (3;3,3; kt 3): m_R %s, mu %s (OA three-coupling point 3.236e10, 2.315e15)'
          % ('PASS' if k3c else 'FAIL', ['%.4e' % s['mR'] for s in sol], ['%.4e' % s['mu'] for s in sol]))
    ok &= k3c
    # KG-4: weight floors against U_report l.43-45 and the (10,1,3) at (3;3,3)
    f333, f555 = floors(3, 3, 3)['Delta_R (1,1,3)_2'], floors(5, 5, 5)['Delta_R (1,1,3)_2']
    h10 = (9 / 2) / (3 + 4) + 2 / 5
    k4 = abs(f333 - 9 / 10) < 1e-12 and abs(f555 - 41 / 70) < 1e-12 and abs(h10 - 73 / 70) < 1e-12
    print('[%s] KG-4 floors: Delta_R %.6f at (3;3,3;3) (9/10), %.6f at (5;5,5;5) (41/70); (10,1,3) at SU(4)_3 x SU(2)_3'
          ' %.6f (73/70)' % ('PASS' if k4 else 'FAIL', f333, f555, h10))
    ok &= k4
    # KG-5: group theory behind (K), (Q), (R)
    T15 = np.diag([1, 1, 1, -3]) / (2 * math.sqrt(6))
    BL = np.diag([1 / 3, 1 / 3, 1 / 3, -1])
    w = np.exp(2j * math.pi / 3)
    c_el = np.diag(np.exp(2j * math.pi * math.sqrt(6) * np.diag(T15)))
    r_el = np.diag([w, w, w, 1]) @ np.diag(np.exp(-2j * math.pi * np.diag(BL)))
    hsu = lambda N, kk, m: Fr(kk * m * (N - m), 2 * N)          # weight of the simple current J^m of SU(N)_k
    hu1 = lambda a2, kk: a2 * kk / 4                             # U(1) flow by exp(2 pi i a T), a2 = a^2
    gt = (np.allclose(c_el, -np.eye(4)) and np.allclose(r_el, np.eye(4)) and np.allclose(BL, 2 * math.sqrt(6) / 3 * T15)
          and all(hsu(2, kk, 1) == Fr(kk, 4) and (hu1(6, Fr(kk)) - hsu(4, kk, 2)) % 1 == 0 for kk in range(1, 30))
          and all(hu1(Fr(24, 9), kt) == Fr(2, 3) * kt for kt in (Fr(1), Fr(5, 3), Fr(7))))
    print('[%s] KG-5 exp(2 pi i sqrt6 T15) = -1 in SU(4); r = (w, e^{-2 pi i (B-L)}) = 1 on the 4; J^m weights;'
          ' U(1) flow weight 3k/2 = SU(4) J^2 weight k/2 mod 1' % ('PASS' if gt else 'FAIL'))
    ok &= gt
    # KG-6: one-loop solver near the two-loop three-coupling point
    o = one_loop(3, 3, 3)
    k6 = o is not None and abs(math.log10(o[0] / 2.315e15)) < 0.5 and abs(math.log10(o[1] / 3.236e10)) < 1.0
    print('[%s] KG-6 one-loop solver at equal levels: mu %.3e, m_R %.3e (two-loop 2.315e15, 3.236e10; prefilter only)'
          % ('PASS' if k6 else 'FAIL', o[0], o[1]))
    ok &= k6
    return ok


# ---------------------------------------------------------------- the test
K3S = range(1, 25)
KS = range(2, 25)                       # k = kL = kR; k = 1 has no integrable triplet
KTS = [Fr(2 * m + 1, 3) for m in range(0, 42)] + [Fr(n) for n in range(1, 28)]   # every kt passing (K) is listed


def readings(k3, k, kt):
    K, Q, R = cond_K(kt), cond_Q(kt, k), cond_R(k3, kt)
    return {'strict': K and Q and R, 'noR': K and Q, 'noQR': K}


def test():
    print()
    print('PART A: (K), (Q), (R) and the weight floors (all states h <= 1), k3 1-24, k 2-24, kt over (2m+1)/3 <= 83/3')
    ktset = sorted({kt for kt in KTS if cond_K(kt)})
    passA = {'strict': [], 'noR': [], 'noQR': []}
    for k3 in K3S:
        for k in KS:
            for kt in ktset:
                fl = floors(k3, k, kt)
                if max(fl.values()) > 1:
                    continue
                for name, okr in readings(k3, k, kt).items():
                    if okr:
                        passA[name].append((k3, k, kt))
    for name in ('strict', 'noR', 'noQR'):
        lst = passA[name]
        print('  reading %-6s: %5d level sets pass Part A; smallest by k3 + 2k + kt: %s' % (name, len(lst),
              ', '.join('(%d;%d,%d; kt %s)' % (a, b, b, c) for a, b, c in sorted(lst, key=lambda t: t[0] + 2 * t[1] + t[2])[:6])))
    # minimal floors table for the strict reading
    print('  strict-reading floors at the smallest sets:')
    for (k3, k, kt) in sorted(passA['strict'], key=lambda t: t[0] + 2 * t[1] + t[2])[:4]:
        fl = floors(k3, k, kt)
        print('    (%d;%d,%d; kt %s): max h %.4f (%s), slack %.4f, Sugawara c %.3f'
              % (k3, k, k, kt, max(fl.values()), max(fl, key=fl.get), 1 - max(fl.values()), c_sugawara(k3, k)))

    print()
    print('PART B: tree-level string matching a3/k3 = aL/k = at/kt on the two-loop data (minimal strict-K2 content)')
    t0 = time.time()
    cand = sorted({t for name in passA for t in passA[name]})
    pre = []
    for (k3, k, kt) in cand:
        o = one_loop(k3, k, kt)
        if o is None:
            continue
        mu, mR, aL = o
        if not (1e2 <= mR < mu <= 1e21):
            continue
        gs = math.sqrt(4 * math.pi * k / aL)
        if abs(math.log10(mu / (KAP * gs))) <= 1.0:
            pre.append((k3, k, kt))
    print('  one-loop prefilter (|log10(mu/M_s)| <= 1.0, 1e2 <= m_R < mu): %d of %d candidate sets' % (len(pre), len(cand)))
    rows = []
    for (k3, k, kt) in pre:
        for s in two_loop(k3, k, kt):
            rd = readings(k3, k, kt)
            fl = floors(k3, k, kt)
            inwin = (abs(s['mism']) <= TOL_LOG and s['gs'] <= GS_MAX and s['mR'] >= MR_MIN)
            rows.append((k3, k, kt, s, rd, max(fl.values()), inwin))
    rows.sort(key=lambda r: (abs(r[3]['mism']), r[3]['gs']))
    print('  two-loop solutions (%.0f s); columns: levels, readings passed, mu, M_s(g_s), log10(mu/M_s), g_s, m_R, y_nu,'
          ' max floor' % (time.time() - t0))
    for k3, k, kt, s, rd, mf, inwin in rows:
        tag = ','.join(n for n in ('strict', 'noR', 'noQR') if rd[n])
        print('    (%2d;%2d,%2d; kt %5s) [%-17s] mu %.3e  M_s %.3e  %+6.3f  g_s %.3f  m_R %.3e  y_nu %.2e  hmax %.3f %s'
              % (k3, k, k, kt, tag, s['mu'], s['Ms'], s['mism'], s['gs'], s['mR'], s['ynu'], mf,
                 '<- WINDOW' if inwin else ''))
    print()
    print('SUMMARY')
    win = {}
    for name in ('strict', 'noR', 'noQR'):
        win[name] = [(r[0], r[1], r[2], r[3]) for r in rows if r[6] and r[4][name]]
        print('  window, reading %-6s (|log10(mu/M_s)| <= %.1f, g_s <= %.1f, m_R >= %.0e): %s' % (
            name, TOL_LOG, GS_MAX, MR_MIN, '; '.join('(%d;%d,%d; kt %s) m_R %.2e g_s %.2f' % (a, b, b, c, d['mR'], d['gs'])
                                                     for a, b, c, d in win[name]) or 'EMPTY'))
    print('VERDICT:', 'GAP5-NARROW' if win['strict'] else 'GAP5-DEAD')


if __name__ == '__main__':
    if not controls():
        print('VERDICT: GAP5-ERROR (a control failed)')
    elif CONTROLS_ONLY:
        print('(controls only; the test was not run)')
    else:
        test()
