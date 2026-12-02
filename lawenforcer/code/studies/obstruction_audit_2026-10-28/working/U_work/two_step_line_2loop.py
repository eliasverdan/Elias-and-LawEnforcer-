"""Two-loop data line m_R(M_C) for the strict-K2 minimal G_3221 content, using the record's own engine.
Lines 13-134 of notes/kk_repair_2026-09-27/working/quotient_running.py (27 Sep) are copied verbatim below (no file
output into the repo); the driver at the end is new. Run with an interpreter that has scipy."""
import sys, math
# (the record's vendored _deps path is omitted: it holds a numpy build for Python 3.12)
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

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

# ---------------------------------------------------------------- driver (new, 28 Oct audit)
C = CONTENTS['LR-Delta (Phi + Delta_R + Delta_L)']
say('\n=== two-loop data line, strict-K2 minimal G_3221 content (no KK relation imposed) ===')
say('%10s %11s %10s %10s %10s %9s' % ('m_R', 'M_C', '1/a3=1/at', '1/aL', 'gL', 'mismatch'))
for e in (6.0, 6.23, 6.5, 7.0, 8.0, 9.0, 10.0, 10.5, 11.0, 12.0, 13.0, 13.5):
    mR = 10 ** e
    mu, y = crossing(mR, C, loops=2)
    if mu is None:
        say('%10.3e   no crossing below 1e20' % mR); continue
    a3i = 4 * math.pi / y[0] ** 2; aLi = 4 * math.pi / y[1] ** 2
    say('%10.3e %11.3e %10.3f %10.3f %10.4f %8.1f%%' % (mR, mu, a3i, aLi, y[1], 100 * (a3i - aLi) / a3i))
# where g3 = gt = gL meet (three-coupling point)
def F3(lmR):
    mu, y = crossing(math.exp(lmR), C, loops=2)
    return 4 * math.pi / y[0] ** 2 - 4 * math.pi / y[1] ** 2
L3 = brentq(F3, math.log(1e8), math.log(4e13), xtol=1e-10)
mu3, y3 = crossing(math.exp(L3), C, loops=2)
say('three-coupling point (2-loop): m_R = %.3e, M_C = %.3e, g = %.4f' % (math.exp(L3), mu3, y3[0]))
