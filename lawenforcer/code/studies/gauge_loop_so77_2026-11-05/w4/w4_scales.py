"""W4 N3: scenario A with the involutive relation kappa_6 = kappa_4 imposed at the sigma-model cutoff instead of at the
boost mass; and the N2d estimate of the parity-odd boost coupling after spontaneous parity breaking (protocol
working/W4_PROTOCOL.txt, frozen 41f50c81...648f).
RG code: copied from w3/w3_scales.py (two-loop product-group PS running from m_R; control M_U = 8.6312e14 GeV).
Above M_b (one loop, sign convention of w3: d(1/alpha)/dlnmu = b/(2 pi), b = 11/3 C - 2/3 Weyl - 1/3 complex - 1/6 real):
  gauge fields and boosts: 11/3 (C2(adj) + T(6,2,2)) = 88/3 for SU(4) and for each SU(2), as for SO(10);
  the 24 eaten Goldstones, real (6,2,2): -1/6 T = -2/3 (SU(4)), -1 (SU(2));
  fermions: -4 for each factor (three families, T = 2 per family);
  W1 scalars (complex (10,1,3), (10,3,1), (1,2,2)): -6 (SU(4)), -7 (SU(2)_L, and SU(2)_R by parity).
f = sqrt2 M_b/g (W3 m1), Lambda_A = 4 pi f (variant: 4 pi f/sqrt 24)."""
import sys, math, json
import numpy as np
from fractions import Fraction as F
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
PI = math.pi; KK = 16 * PI * PI
def coefficients(groups, weyl, cscal):
    def S2(rep, a):
        prod = F(1)
        for b, (d, T, C) in enumerate(rep):
            if b != a: prod *= d
        return rep[a][1] * prod
    b = {}; B = {}
    for a, (na, CG, dG) in enumerate(groups):
        b[na] = F(11, 3) * CG - F(2, 3) * sum(m * S2(r, a) for r, m in weyl) - F(1, 3) * sum(m * S2(r, a) for r, m in cscal)
        B[na] = {}
        for c, (nc, CGc, dGc) in enumerate(groups):
            if c == a:
                val = -F(34, 3) * CG * CG + sum(m * S2(r, a) * (F(10, 3) * CG + 2 * r[a][2]) for r, m in weyl) \
                    + sum(m * S2(r, a) * (F(2, 3) * CG + 4 * r[a][2]) for r, m in cscal)
            else:
                val = sum(m * S2(r, a) * 2 * r[c][2] for r, m in weyl) + sum(m * S2(r, a) * 4 * r[c][2] for r, m in cscal)
            B[na][nc] = val
    return b, B
def rep4(r): return {'1': (1, F(0), F(0)), '4': (4, F(1, 2), F(15, 8)), '10': (10, F(3), F(9, 2))}[r]
def rep2(r): return {'1': (1, F(0), F(0)), '2': (2, F(1, 2), F(3, 4)), '3': (3, F(2), F(2))}[r]
PSg = [('4', F(4), 15), ('L', F(2), 3), ('R', F(2), 3)]
PSweyl = [([rep4('4'), rep2('2'), rep2('1')], 3), ([rep4('4'), rep2('1'), rep2('2')], 3)]
K1sc = [([rep4('10'), rep2('1'), rep2('3')], 1), ([rep4('10'), rep2('3'), rep2('1')], 1), ([rep4('1'), rep2('2'), rep2('2')], 1)]
b, B = coefficients(PSg, PSweyl, K1sc)
bv = np.array([float(b[x]) for x in '4LR']); Bm = np.array([[float(B[x][y]) for y in '4LR'] for x in '4LR'])
MR, G0, YT = 4.518000e13, (0.568090, 0.540755, 0.540755), 0.458480
def rhs(t, y, loops):
    g = y[:3]; yt = y[3]; g2 = g * g
    dg = -bv * g**3 / KK
    if loops == 2: dg = dg + g**3 * (Bm @ g2 - np.array([4.0, 4.0, 4.0]) * yt * yt) / KK**2
    dyt = yt * (4.5 * yt * yt - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / KK
    return np.array([*dg, dyt])
def at(mu, loops=2):
    s = solve_ivp(rhs, (math.log(MR), math.log(mu)), [*G0, YT], args=(loops,), method='DOP853', rtol=1e-11, atol=1e-13)
    return s.y[:3, -1]
def MU(loops=2):
    ev = lambda t, y, loops: y[0] - y[1]; ev.terminal = True
    s = solve_ivp(rhs, (math.log(MR), math.log(1e19)), [*G0, YT], args=(loops,), method='DOP853', rtol=1e-11, atol=1e-13, events=[ev])
    return math.exp(s.t_events[0][0]), s.y_events[0][0][0]
out = {}
MU2, gU = MU(2)
print(f'N3 control: two-loop M_U = {MU2:.4e} GeV (W3 8.6312e14), g_U = {gU:.5f}; PS one-loop b (w3 convention) = {bv}')
out['control'] = (MU2, gU)
b_above = {'W1 scalars': (F(88, 3) - F(2, 3) - 4 - 6, F(88, 3) - 1 - 4 - 7),
           'complete multiplets': (F(88, 3) - F(2, 3) - 4 - 6, F(88, 3) - 1 - 4 - 6)}
Mbar = 2.435e18
def mismatch(lnMb, babove, nda):
    Mb = math.exp(lnMb); g4, gL, gR = at(Mb, 2)
    g = math.sqrt(0.5 * (g4 ** 2 + gL ** 2)); f = math.sqrt(2) * Mb / g
    Lam = 4 * PI * f / (math.sqrt(24) if nda else 1.0)
    L = math.log(Lam / Mb)
    a4 = 4 * PI / g4 ** 2 + float(babove[0]) / (2 * PI) * L
    aL = 4 * PI / gL ** 2 + float(babove[1]) / (2 * PI) * L
    return a4 - aL, (Mb, g, f, Lam, a4, aL)
rows = {}
print('\nN3: involutive relation imposed at the cutoff (one loop above M_b), self-consistent M_b:')
for name, ba in b_above.items():
    for nda in (False, True):
        fn = lambda x: mismatch(x, ba, nda)[0]
        lo, hi = math.log(1e14), math.log(MU2 * 1.0000001)
        if fn(lo) * fn(hi) > 0:
            hi = math.log(5e15)
        root = brentq(fn, lo, hi, xtol=1e-12)
        _, (Mb, g, f, Lam, a4, aL) = mismatch(root, ba, nda)
        shift = Mb / MU2
        tag = f'{name}, matching at {"4 pi f/sqrt24" if nda else "4 pi f"}'
        hier = (f / (Mbar / (4 * PI))) ** 2
        print(f'   {tag:48s}: b_above (4, L) = ({float(ba[0]):.3f}, {float(ba[1]):.3f}); M_b = {Mb:.4e} GeV '
              f'(x{shift:.3f} of M_U); f = {f:.3e}; Lambda = {Lam:.3e}; Mbar/Lambda = {Mbar / Lam:.0f}; '
              f'1/alpha at Lambda = {a4:.3f}; (f/(Mbar/4pi))^2 = {hier:.2e}')
        rows[tag] = dict(M_b=Mb, shift=shift, f=f, Lambda=Lam, gap=Mbar / Lam, ainv=a4, hierarchy=hier)
worst = max(max(r['shift'], 1 / r['shift']) for r in rows.values())
verdict = 'STABLE' if worst < 2 else ('SHIFTED' if worst < 10 else 'UNSTABLE')
print(f'N3 verdict (protocol words): largest shift factor {worst:.3f} -> {verdict}')
out['N3'] = rows; out['N3_verdict'] = verdict
# baseline W3 (matching at M_b) for comparison
f0 = math.sqrt(2) * MU2 / gU
print(f'   baseline (W3 m1): M_b = M_U = {MU2:.4e}, f = {f0:.3e}, 4 pi f = {4 * PI * f0:.3e}, gap {Mbar / (4 * PI * f0):.0f}, '
      f'(f/(Mbar/4pi))^2 = {(f0 / (Mbar / (4 * PI))) ** 2:.2e}')
out['baseline'] = dict(f=f0, Lambda=4 * PI * f0, gap=Mbar / (4 * PI * f0))
# ---------------------------------------------------------------- N2d (ARGUED, NDA): parity-odd boost coupling after breaking
gR = G0[2]; vR = math.sqrt(2) * MR / gR
LamA = 4 * PI * f0
est = {'dim-6 tree, scenario A (v_R/Lambda_A)^2': (vR / LamA) ** 2,
       'dim-6 tree, scenario B (v_R/Mbar)^2': (vR / Mbar) ** 2,
       'one loop, y = 1: (1/16pi^2)(m_R/M_b)^2': (MR / MU2) ** 2 / KK}
rmax = MU2 / 6.5e15
print(f'\nN2d (ARGUED): v_R = sqrt2 m_R/g_R = {vR:.3e} GeV. Induced parity-odd boost coupling relative to a gauge coupling:')
for k, v in est.items():
    tau = 2.4e34 * (rmax / v) ** 4
    print(f'   {k:44s}: r ~ {v:.1e}  (W3 bound r < {rmax:.3f}); tau_p ~ {tau:.1e} yr')
out['N2d'] = {k: v for k, v in est.items()}; out['N2d_rmax'] = rmax
json.dump(out, open('w4_scales_output.json', 'w'), indent=1, default=float)
print('done')
