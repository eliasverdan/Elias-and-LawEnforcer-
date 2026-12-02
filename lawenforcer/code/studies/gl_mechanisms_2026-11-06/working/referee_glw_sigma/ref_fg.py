"""Referee spot checks of W-F (inflation criterion, r, restoration temperature) and W-G (O(n) series, scale variation).
Usage: python ref_fg.py > ref_fg_output.txt"""
import sys, math, json, glob
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.integrate import quad
import ref_lib as R

GLW = R.GLMDIR / 'glw'
z3, z4, z5, z6, z7 = 1.2020569031595943, math.pi ** 4 / 90, 1.0369277551433699, math.pi ** 6 / 945, 1.0083492773819228

# ---------------- (1) O(n) series: GL-W's coefficients (copied from GL-C) against the known n = 1 five-loop beta function
sys.path.append(str(GLW))
import glw_lib as WL                                       # noqa: E402  (read-only)
beta_n1 = [3.0, -17 / 3, 145 / 8 + 12 * z3, -(3499 / 48 + 78 * z3 - 18 * z4 + 120 * z5),
           764621 / 2304 + 7965 / 16 * z3 - 1189 / 8 * z4 + 987 * z5 + 45 * z3 ** 2 - 675 / 2 * z6 + 1323 * z7]
c1 = WL.on_coeffs(1)
print('n = 1: 2 c_k (GL-W/GL-C) vs the known MS-bar phi^4 beta function (dg/dln mu, g = lambda/16pi^2, V = lambda phi^4/4!):')
for k in range(5):
    print(f'   k = {k + 1}: {2 * c1[k]:+.10f} vs {beta_n1[k]:+.10f}  (rel {2 * c1[k] / beta_n1[k] - 1:+.1e})')
# n = 248, W1 normalisation: d lambda_N/dt = sum_k b_k lambda_N^(k+1), g = 6 lambda_N, u = g/16pi^2, du/dln mu = 2 sum c_k u^(k+1)
n = 248
c = WL.on_coeffs(n)
b = [2 * c[k] * 6 ** (k + 1) / R.K16 ** k / 6 for k in range(5)]   # d(lambda)/dt = (1/6) dg/dt, dg/dt = K16 du/dt
print(f'n = 248: b_k (own conversion) {[round(x, 5) for x in b]} vs GL-W s.3.7 (+3.2423, -0.36476, +0.61122, -0.52188, +0.98864)')
print(f'   check b_1 = 2(n+8)/16pi^2 = {2 * (n + 8) / R.K16:.5f}; b_2 = -12(3n+14)/(16pi^2)^2 = {-12 * (3 * n + 14) / R.K16 ** 2:.5f}')
for k in range(2, 6):
    poly = np.array(b[:k][::-1])
    rts = np.roots(poly)
    pos = sorted(r.real for r in rts if abs(r.imag) < 1e-12 and r.real > 0)
    T = None
    if not pos:
        f = lambda x: 1 / sum(b[j] * x ** (j + 2) for j in range(k))
        T = quad(f, 1.0, 50.0, limit=200)[0] + quad(lambda y: f(1 / y) / y ** 2, 1e-12, 1 / 50, limit=200)[0]
    print(f'   truncation {k} loops: UV fixed points {[round(x, 4) for x in pos]}; T(inf -> 1) {T if T is None else round(T, 4)}')
print(f'   one loop T(inf -> 1) = 1/b_1 = {1 / b[0]:.4f}; relative size of terms at lambda_N = 1: '
      f'{[round(b[j] / b[0], 3) for j in range(5)]}')

# ---------------- (2) W-F at the window points: own formulas from GL-W's (Lambda_b, B, v)
recs = {}
for f in glob.glob(str(GLW / 'glw_points_out' / 'fast_worker*.jsonl')):
    for l in open(f, encoding='utf-8'):
        q = json.loads(l); recs[(tuple(q['case']), q['fit'], q['label'])] = q
MPL = 2.435e18; As = 2.1e-9
rr, Hs, ratios, mism = [], [], [], 0.0
for k, q in recs.items():
    Lb, B, v = q['Lb'], q['GW']['B'], q['GW']['v']
    H = math.sqrt(Lb ** 4 / (3 * MPL ** 2))                # V = Lambda_b^4 = 3 H^2 Mbar^2
    r = Lb ** 4 / (1.5 * math.pi ** 2 * As * MPL ** 4)     # V = (3 pi^2/2) A_s r Mbar^4
    ratio = H * H / (math.exp(-0.5) * B * v * v)           # 6 xi H^2 with xi = 1/6
    rr.append(r); Hs.append(H); ratios.append(ratio)
    mism = max(mism, abs(r / q['WF']['r'] - 1), abs(H / q['WF']['H'] - 1), abs(ratio / q['WF']['ratio_global'] - 1))
print(f'W-F: {len(recs)} points; H {min(Hs):.3e}-{max(Hs):.3e} GeV; r {min(rr):.3e}-{max(rr):.3e}; 6 xi H^2/(e^-1/2 B v^2) '
      f'{min(ratios):.3e}-{max(ratios):.3e}; max relative mismatch with GL-W {mism:.1e}')
# global-minimum criterion re-derived: V = B a^4 (ln a^2/v^2 - 1/2) + m a^2 with m = 6 xi H^2 (xi R phi^2/2, R = 12 H^2)
for m_over in (0.5, 0.6065, 0.7):
    Bv = 1.0
    aa = np.linspace(1e-4, 2.0, 200001)
    V = Bv * aa ** 4 * (np.log(aa ** 2) - 0.5) + m_over * aa ** 2
    print(f'   check of the criterion: m/(B v^2) = {m_over}: min V over a > 0 = {V.min():+.3e} (global min at a > 0 iff < 0)')

# ---------------- (3) W-G (1) scale variation at one centre, own method 2
M = R.Model()
case, flab = [0.5681, 'D'], 'F:0.8'
win = [r for r in json.load(open(GLW / 'glw_windows.json'))['rows'] if r['case'] == case and r['fit'] == flab][0]['window']
Lb = win['L_c']; ft = R.fit(flab)
su = M.up(case[0], case[1], ft, 3e16); sd = M.down(su, 1e4, Lb); G = M.gw(su, sd)
res = []
for j in range(-4, 5):
    mu = G['mu'] * 2 ** (j / 4)
    if mu < R.MR * (1 - 1e-12):
        continue
    t = math.log(mu); cc = sd.sol(t); g, fam = M.couplings(su, t)
    A, B = M.AB(cc, g, fam); lam = float(cc @ M.vD5)
    v = math.exp(t - (lam + A) / (2 * B) - 0.25)
    res.append((mu / G['mu'], M.mwr(v, g) / G['MWR']))
ud = max(abs(math.log(x)) for _, x in res)
print(f"W-G (1) at ({case[0]:g}, {case[1]}) {flab} L_c: mu*/m_R {G['mu'] / R.MR:.4f}; method 2 M(mu)/M_WR at mu/mu* = "
      + ', '.join(f'{a:.3f}:{x:.4f}' for a, x in res) + f'; u_d = {ud:.4f} (GL-W 0.1616)')
# W-F traces at the same point (GL-I's c_T)
Vpp = np.tensordot(G['c'], M.H_D5, axes=1)
trS = float(np.trace(Vpp)); trV = float(np.trace(M.C.mass2(M.nD5, {0: G['g']['4'], 1: G['g']['L'], 2: G['g']['R']})))
trF = 0.0
for cp in G['fam']:
    MF = sum(cp[s] * M.S.M.ys[s](M.nD5) for s in M.S.names); trF += float(np.sum(np.abs(MF) ** 2))
cT = (trS + 3 * trV + trF) / 24
Tc = G['v'] * math.sqrt(math.exp(-0.5) * G['B'] / cT)
print(f"W-F traces at the same point: tr V'' {trS:.4f}, tr M_V^2 {trV:.4f}, tr M_F M_F^dag {trF:.4f}; c_T {cT:.5f} (GL-W 1.31292); "
      f"T_c(high-T) {Tc:.4e} GeV (GL-W 9.7532e12)")
print('ALL DONE')
