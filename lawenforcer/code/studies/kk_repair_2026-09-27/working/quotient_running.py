"""quotient_running.py -- exploratory (27 Sep 2026, KK repair, lens: free quotients).

Self-consistency of KK on N3 = N/Z3 (Z3 = <W_B>): the isometry group is SU(3) x U(1)_{B-L} x SU(2)_L x SU(2)_R, with
tree relations at mu0 = 1/a:  g3 = g~ (U(1)_{B-L} in SU(4) normalisation, T15 = sqrt(3/8)(B-L)),  gL = gR,
and the flux-vacuum KK relations g4^2 = 6/(Mbar a)^2 (g4 := g3 = g~), gL^2 = 4/(Mbar b)^2 (kkt T1; volume-independent).
Below 1/a: LR running (content variants) down to m_R, then the SM. Unknowns (m_R, 1/a) fixed by alpha3 = alpha~ at 1/a
and the KK relation for g4: a PREDICTION of m_R; then 1/b and a/b from gL.

Gauge running: general two-loop formula (Machacek-Vaughn; the engine's ps_gauge_coeffs form) for any product of
SU(N)/U(1) factors, validated on the SM coefficients; y_t at one loop, its two-loop gauge feedback included.
SM initial data: Buttazzo et al. at mu = M_t (the engine's buttazzo_couplings formulae, re-typed).
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys, math
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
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
def solve(C, cKK=math.sqrt(6.0), loops=2, delta=0.0):
    def F(lmR):
        mu, y = crossing(math.exp(lmR), C, loops, delta)
        if mu is None: return float('nan')
        return y[0] - cKK * mu / MBAR
    grid = np.linspace(math.log(200.0), math.log(1e17), 120)
    vals = [F(L) for L in grid]
    for i in range(len(grid) - 1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] <= 0:
            L = brentq(F, grid[i], grid[i + 1], xtol=1e-10)
            mR = math.exp(L); mu, y = crossing(mR, C, loops, delta)
            return mR, mu, y
    return None

# ---------------------------------------------------------------- control: PS at m_R (SM crossing of alpha3, alpha~)
for loops in (1, 2):
    f = lambda L: (lambda ysm: 4 * math.pi / ysm[2] ** 2 - (2.5 * 4 * math.pi / ysm[0] ** 2 - 1.5 * 4 * math.pi / ysm[1] ** 2))(run_sm(math.exp(L), loops))
    L = brentq(f, math.log(1e10), math.log(1e17), xtol=1e-10)
    say('control: SM crossing alpha3 = alpha~ (PS broken at one scale) at %.3e GeV (%d-loop SM); Test M m_R ~ 4.5e13 (PS 2-loop + thresholds)' % (math.exp(L), loops))

# ---------------------------------------------------------------- the quotient model
say('\n=== quotient model: alpha3 = alpha~ at 1/a, g4(1/a) = c/(Mbar a), gL(1/a) = 2/(Mbar b) ===')
RES = {}
for name, C in CONTENTS.items():
    for cKK, lab in ((math.sqrt(6.0), 'flux (g4^2=6/(Mbar a)^2)'), (math.sqrt(12.0), 'no flux (12/(Mbar a)^2)')):
        for loops in (2, 1):
            r = solve(C, cKK, loops)
            if r is None:
                say('%-44s %-26s %d-loop: NO SOLUTION' % (name[:44], lab, loops)); continue
            mR, mu, y = r
            g3, gL, gR, gt = y[:4]
            cL = 2.0 if cKK == math.sqrt(6.0) else math.sqrt(8.0)
            binv = gL * MBAR / cL
            ab = binv / mu
            rr = g3 ** 2 / gL ** 2
            # 12D Planck mass on N3: M12^10 = Mbar^2 / Vol(N3), Vol(N3) = pi^5 a^5 b^3 / 3
            a, bb = 1 / mu, 1 / binv
            M12 = (MBAR ** 2 * 3 / (math.pi ** 5 * a ** 5 * bb ** 3)) ** 0.1
            RES[(name, lab, loops)] = dict(mR=mR, mu=mu, g3=g3, gL=gL, gR=gR, ab=ab, r=rr, M12a=M12 * a, M12b=M12 * bb, binv=binv)
            say('%-44s %-26s %d-loop: m_R = %.3e  1/a = %.3e  g4 = %.4f  gL = %.4f  gR = %.4f  1/b = %.3e  a/b = %.4f  g3^2/gL^2 = %.4f  M12 a = %.3f  M12 b = %.3f'
                % (name[:44], lab, loops, mR, mu, g3, gL, gR, binv, ab, rr, M12 * a, M12 * bb))

# ---------------------------------------------------------------- threshold sensitivity
say('\n=== sensitivity of m_R to a threshold Delta = alpha3^-1 - alpha~^-1 at 1/a (flux, 2-loop) ===')
for name in list(CONTENTS)[:3]:
    C = CONTENTS[name]
    row = []
    for d in (-3.0, -1.0, 0.0, 1.0, 3.0):
        r = solve(C, math.sqrt(6.0), 2, d)
        row.append('D=%+.0f: %s' % (d, ('%.2e' % r[0]) if r else 'none'))
    say('  %-44s %s' % (name[:44], ' | '.join(row)))

# ---------------------------------------------------------------- what m_R ~ 4.5e13 would require
say('\n=== required (b~ - b3) above m_R for alpha3 = alpha~ at 1/a ~ 5e17 with m_R = 4.5e13 (one-loop estimate) ===')
ysm = run_sm(4.5e13, 2)
a3 = 4 * math.pi / ysm[2] ** 2; at = 2.5 * 4 * math.pi / ysm[0] ** 2 - 1.5 * 4 * math.pi / ysm[1] ** 2
gap = at - a3
Lr = math.log(5e17 / 4.5e13)
say('  at m_R = 4.5e13: alpha~^-1 - alpha3^-1 = %.3f ; needs (b~ - b3) = 2 pi gap / ln(M/m_R) = %.3f (minimal LR: %.3f)'
    % (gap, 2 * math.pi * gap / Lr, CONTENTS[list(CONTENTS)[0]]['b'][3] - CONTENTS[list(CONTENTS)[0]]['b'][0]))

# ---------------------------------------------------------------- seesaw implication
say('\n=== seesaw at the predicted m_R (type I, m_nu3 = 0.05 eV, M_N ~ m_R) ===')
for (name, lab, loops), d in RES.items():
    if loops != 2 or not lab.startswith('flux'): continue
    MN = d['mR']
    ynu = math.sqrt(0.05e-9 * MN) / 174.1
    say('  %-44s m_R = %.2e -> y_nu ~ sqrt(m_nu M_N)/v = %.2e  (y_t(m_R) ~ 0.5-0.6)' % (name[:44], MN, ynu))

open(str(_REPO / "code/studies/kk_repair_2026-09-27/working/quotient_running_output.txt"),
     'w', encoding='utf-8').write('\n'.join(out) + '\n')
