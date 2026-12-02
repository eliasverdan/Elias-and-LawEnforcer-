"""W5C O3/O4 (protocol working/W5C_PROTOCOL.txt, frozen 7378c04c...7d22; deviation D1): consequences of the class-N
boost threshold c = -5/2 per unit T_real, i.e. Delta b = (-10, -15, -15) (on-shell F^2 coefficient, w5c_vacpol.py).

O3: c_eff = c (the unitary-gauge dimension-6 pole is not physical, D1(ii)); compared with compact 7/2 and with the
    W5 referee's dimension-4 estimate -1/2.
O4a: W4's N3 (involutive relation imposed at the cutoff) redone with b_above = b_PS + Delta b_N; method and two-loop PS
     running below M_b copied from w4/w4_scales.py.
O4b: W1's engine (as w5/w5_window.py) with the step Delta b_N at M_b = 8.6312e14 (W3); Lambda_b up to the soft
     unitarity scale 3.5 f (f = sqrt2 M_b/g_U, W6); all 27 W1 f cases at lambda_N = 300 (W5's strong limit; verdict),
     and lambda_N = 1 (information). Also, for information, where the window's lower edge moves."""
import sys, math, json, hashlib, pathlib, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parent
PROTO = ROOT / 'working' / 'W5C_PROTOCOL.txt'
_b = PROTO.read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
assert hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest() == \
    '7378c04c83371ec1c6696a8e340f6ce922a051c232016f93b99a725112c27d22'
T0 = time.time()
def log(*a): print(f'[{time.time() - T0:7.1f} s]', *a, flush=True)
PI = math.pi; KK = 16 * PI * PI
C_N = -2.5; T_REAL = np.array([4.0, 6.0, 6.0]); DB_N = C_N * T_REAL          # (-10, -15, -15)
DB_COMPACT = 3.5 * T_REAL; DB_DIM4 = -0.5 * T_REAL
OUT = {'c_classN': C_N, 'Delta_b_classN': DB_N.tolist()}
log(f'O3: class-N c = {C_N} per unit T_real -> Delta b = {DB_N.tolist()} (compact {DB_COMPACT.tolist()}, '
    f'dimension-4 estimate {DB_DIM4.tolist()})')

# ---------------------------------------------------------------- O4a: W4's N3 with the class-N step (w4_scales copy)
from fractions import Fraction as F
def rep4(r): return {'1': (1, F(0), F(0)), '4': (4, F(1, 2), F(15, 8)), '10': (10, F(3), F(9, 2))}[r]
def rep2(r): return {'1': (1, F(0), F(0)), '2': (2, F(1, 2), F(3, 4)), '3': (3, F(2), F(2))}[r]
def coefficients(groups, weyl, cscal):
    def S2(rep, a):
        prod = F(1)
        for bb, (dd, T, Cc) in enumerate(rep):
            if bb != a: prod *= dd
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
PSg = [('4', F(4), 15), ('L', F(2), 3), ('R', F(2), 3)]
PSweyl = [([rep4('4'), rep2('2'), rep2('1')], 3), ([rep4('4'), rep2('1'), rep2('2')], 3)]
K1sc = [([rep4('10'), rep2('1'), rep2('3')], 1), ([rep4('10'), rep2('3'), rep2('1')], 1), ([rep4('1'), rep2('2'), rep2('2')], 1)]
bps, Bps = coefficients(PSg, PSweyl, K1sc)
bv = np.array([float(bps[x]) for x in '4LR']); Bm = np.array([[float(Bps[x][y]) for y in '4LR'] for x in '4LR'])
MR, G0, YT = 4.518000e13, (0.568090, 0.540755, 0.540755), 0.458480
def rhs4(t, y, loops):
    g = y[:3]; yt = y[3]; g2 = g * g
    dg = -bv * g**3 / KK
    if loops == 2: dg = dg + g**3 * (Bm @ g2 - np.array([4.0, 4.0, 4.0]) * yt * yt) / KK**2
    dyt = yt * (4.5 * yt * yt - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / KK
    return np.array([*dg, dyt])
def at(mu, loops=2):
    s = solve_ivp(rhs4, (math.log(MR), math.log(mu)), [*G0, YT], args=(loops,), method='DOP853', rtol=1e-11, atol=1e-13)
    return s.y[:3, -1]
def MU2():
    ev = lambda t, y, loops: y[0] - y[1]; ev.terminal = True
    s = solve_ivp(rhs4, (math.log(MR), math.log(1e19)), [*G0, YT], args=(2,), method='DOP853', rtol=1e-11, atol=1e-13, events=[ev])
    return math.exp(s.t_events[0][0]), s.y_events[0][0][0]
MUv, gU = MU2()
log(f'O4a control: two-loop M_U = {MUv:.4e} (W3/W4 8.6312e14), g_U = {gU:.5f}')
def mismatch(lnMb, babove, nda):
    Mb = math.exp(lnMb); g4, gL, gR = at(Mb, 2)
    g = math.sqrt(0.5 * (g4**2 + gL**2)); f = math.sqrt(2) * Mb / g
    Lam = 4 * PI * f / (math.sqrt(24) if nda else 1.0); Lg = math.log(Lam / Mb)
    a4 = 4 * PI / g4**2 + babove[0] / (2 * PI) * Lg; aL = 4 * PI / gL**2 + babove[1] / (2 * PI) * Lg
    return a4 - aL, (Mb, g, f, Lam, a4, aL)
OUT['O4a'] = {}
for name, DB in (('compact (14,21,21) [W4 first run, control]', DB_COMPACT), ('dimension-4 estimate (-2,-3,-3)', DB_DIM4),
                 ('class N (-10,-15,-15)', DB_N)):
    ba = (bv[0] + DB[0], bv[1] + DB[1])
    for nda in (False, True):
        grid = np.linspace(math.log(MR), math.log(5e17), 400)
        vals = [mismatch(x, ba, nda)[0] for x in grid]
        roots = [brentq(lambda x: mismatch(x, ba, nda)[0], grid[i], grid[i + 1], xtol=1e-12)
                 for i in range(len(grid) - 1) if vals[i] * vals[i + 1] < 0]
        tag = f'{name}, cutoff {"4 pi f/sqrt24" if nda else "4 pi f"}'
        if roots:
            sols = [mismatch(r, ba, nda)[1] for r in roots]
            log(f'O4a {tag}: b_above = ({ba[0]:.3f}, {ba[1]:.3f}); self-consistent M_b = '
                + ', '.join(f'{s[0]:.4e} (Lambda {s[3]:.3e})' for s in sols))
            OUT['O4a'][tag] = dict(b_above=ba, solutions=[dict(M_b=s[0], f=s[2], Lambda=s[3]) for s in sols])
        else:
            log(f'O4a {tag}: b_above = ({ba[0]:.3f}, {ba[1]:.3f}); NO self-consistent M_b in [m_R, 5e17] '
                f'(mismatch {min(vals):+.2f} .. {max(vals):+.2f})')
            OUT['O4a'][tag] = dict(b_above=ba, solutions=[], mismatch_range=(min(vals), max(vals)))
json.dump(OUT, open(HERE / 'w5c_effect_output.json', 'w'), indent=1, default=float)

# ---------------------------------------------------------------- O4b: W1's engine with the class-N step
sys.path.insert(0, str(ROOT / 'w1'))
from w1_rg import W1, special_starts
from ps_model import fermion_C2
from betacore import yukawa_beta_matrices
w = W1(); C = w.C; sp_ = special_starts(w); nD5 = sp_['D5_R']
H_D5 = np.array(w.M.B.hess(nD5)); vD5 = w.M.B.val(nD5)
BV = np.array([w.b['4'], w.b['L'], w.b['R']], float)
G0d = {'4': G0[0], 'L': G0[1], 'R': G0[2]}; Y3 = YT; LMAX = 2.435e18
FMAX = [1e-5, 1e-3, 0.03, 0.1, 0.2, 0.3, 0.4, 0.5, 0.5681]
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
CASES = [(fm, p) for fm in FMAX for p in ('S', 'H', 'D')]
BAND = (0.6 * MR, 1.7 * MR)
class Piecewise:
    def __init__(self, segs): self.segs = segs
    def sol(self, t):
        for s in self.segs:
            if s.t[0] - 1e-12 <= t <= s.t[-1] + 1e-12: return s.sol(t)
        raise ValueError(t)
def pack(g, fam): return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(len(fam)) for s in ('f', 'y')])
def unpack(v): return {'4': v[0], 'L': v[1], 'R': v[2]}, [{'f': v[3 + 2 * i], 'y': v[4 + 2 * i]} for i in range((len(v) - 3) // 2)]
def run_up(fam0, Mb, DB):
    def rhs(t, v, above):
        g, fam = unpack(v); gv = np.array([g['4'], g['L'], g['R']])
        dg = -(BV + (DB if above else 0.0)) * gv**3 / KK
        by, res = yukawa_beta_matrices(w.M.Ya, fam, fermion_C2(w.M, g))
        return pack(dict(zip(['4', 'L', 'R'], dg)), [{s: x / KK for s, x in d.items()} for d in by])
    t0, t1, tb = math.log(MR), math.log(LMAX), math.log(Mb)
    s1 = solve_ivp(rhs, (t0, tb), pack(G0d, fam0), args=(False,), method='RK45', rtol=1e-9, atol=1e-12, dense_output=True)
    s2 = solve_ivp(rhs, (tb, t1), s1.y[:, -1], args=(True,), method='RK45', rtol=1e-9, atol=1e-12, dense_output=True)
    w.unpack = unpack
    return Piecewise([s1, s2])
def spectra(c, g, fam):
    ms = np.linalg.eigvalsh(np.tensordot(c, H_D5, axes=1))
    MV = np.linalg.eigvalsh(C.mass2(nD5, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        mf += list(np.linalg.svd(cp['f'] * w.M.ys['f'](nD5) + cp['y'] * w.M.ys['y'](nD5), compute_uv=False)**2)
    return ms, MV, np.array(mf)
def AB(c, g, fam):
    A = Bc = 0.0
    for m2, n, cst in zip(spectra(c, g, fam), (1.0, 3.0, -2.0), (1.5, 5 / 6, 1.5)):
        m2 = m2[np.abs(m2) > 1e-14]; Bc += n * np.sum(m2**2); A += n * np.sum(m2**2 * (np.log(np.abs(m2)) - cst))
    return A / (64 * PI * PI), Bc / (64 * PI * PI)
def gw(su, Lb, lN):
    w.unpack = unpack
    sd = w.run_down(su, lN * w.cN, Lb, MR)
    vals = np.array([sd.y[:, k] @ vD5 for k in range(len(sd.t))]); neg = np.where(vals <= 0)[0]
    if not len(neg):
        return dict(cross=False, lam_mR=float(vals[-1]))
    k = neg[0]; ts = sd.t
    tstar = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ vD5, ts[k], ts[k - 1], xtol=1e-12)
    cs = sd.sol(tstar); g, fam = unpack(su.sol(tstar)); A, Bc = AB(cs, g, fam)
    if Bc <= 0:
        return dict(cross=True, mustar=math.exp(tstar), MWR=None)
    v = math.exp(tstar - A / (2 * Bc) - 0.25)
    return dict(cross=True, mustar=math.exp(tstar), MWR=math.sqrt(C.mass2(v * nD5, {0: g['4'], 1: g['L'], 2: g['R']})[18, 18]))
Mb3 = 8.6312e14; fA = math.sqrt(2) * Mb3 / gU; LU, LUsoft = math.sqrt(2 * PI) * fA, 3.5 * fA
log(f'O4b: M_b = {Mb3:.4e}, f = {fA:.4e}, Lambda_U = {LU:.3e} (2.5 f), soft {LUsoft:.3e} (3.5 f)')
LBS = sorted({1.5e15, 2.0e15, 3.0e15, 4.0e15, LU, 6.5e15, LUsoft})
LBS_INFO = [9.0e15, 1.1e16, 1.3e16, 1.6e16, 2.0e16]
OUT['O4b'] = dict(M_b=Mb3, f=fA, Lambda_U=LU, Lambda_U_soft=LUsoft, rows={})
CASES_CTRL = [(1e-5, 'H'), (0.3, 'H'), (0.5681, 'S'), (0.5681, 'D')]
for DBname, DB, cases in (('class N', DB_N, CASES), ('compact (control: W5 C3)', DB_COMPACT, CASES_CTRL)):
    any_cross_300 = False; any_cross_1 = False
    for case in cases:
        fam0 = [{'f': case[0] * PATS[case[1]][i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]
        su = run_up(fam0, Mb3, DB)
        row = {}
        for Lb in LBS + LBS_INFO:
            r300 = gw(su, Lb, 300.0); r1 = gw(su, Lb, 1.0)
            row[f'{Lb:.4e}'] = dict(l300=r300, l1=r1)
            if Lb <= LUsoft * (1 + 1e-12):
                any_cross_300 |= r300['cross']; any_cross_1 |= r1['cross']
        OUT['O4b']['rows'][f'{DBname}|{case[0]:g}|{case[1]}'] = row
    OUT['O4b'][f'{DBname}: any crossing at Lambda_b <= soft Lambda_U, lambda_N = 300'] = any_cross_300
    OUT['O4b'][f'{DBname}: any crossing at Lambda_b <= soft Lambda_U, lambda_N = 1'] = any_cross_1
    log(f'O4b {DBname}: any D5 crossing above m_R at Lambda_b <= {LUsoft:.3e}: lambda_N = 300 -> {any_cross_300}; '
        f'lambda_N = 1 -> {any_cross_1}')
    for case in ((1e-5, 'H'), (0.3, 'H'), (0.5681, 'S'), (0.5681, 'D')):
        row = OUT['O4b']['rows'][f'{DBname}|{case[0]:g}|{case[1]}']
        s = '; '.join(f"{float(L):.2e}: " + (('%.3f m_R' % (v['l300']['MWR'] / MR)) if v['l300'].get('MWR') else
                      ('no crossing' if not v['l300']['cross'] else 'B<=0')) for L, v in row.items())
        log(f'   {case} lambda_N = 300: {s}')
    json.dump(OUT, open(HERE / 'w5c_effect_output.json', 'w'), indent=1, default=float)
verdict = 'EXCLUSION-ROBUST' if not OUT['O4b']['class N: any crossing at Lambda_b <= soft Lambda_U, lambda_N = 300'] else 'REOPENED'
OUT['verdict_W5W6'] = verdict
na = [k for k, v in OUT['O4a'].items() if k.startswith('class N')]
OUT['verdict_W4N3'] = 'NO-SOLUTION' if all(not OUT['O4a'][k]['solutions'] for k in na) else 'SOLUTION'
log(f"VERDICTS: coefficient POWER-LIKE as frozen (unitary-gauge c6 = 5/12, not physical by D1(ii)); c = -5/2; "
    f"W4 N3 under class N: {OUT['verdict_W4N3']}; W5/W6: {verdict}")
json.dump(OUT, open(HERE / 'w5c_effect_output.json', 'w'), indent=1, default=float)
log('done')
