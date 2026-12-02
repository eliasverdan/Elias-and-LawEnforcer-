"""W5: the scale window (protocol working/W5_PROTOCOL.txt, frozen a16015aa...11be).

Question: started strongly coupled (lambda_N -> infinity, shape-neutral) at scenario A's majorant strong-coupling scale
Lambda_*, with the 24 boosts added above M_b, does W1's radiative (Gildener-Weinberg) Majorana vacuum land in the
seesaw band [0.6, 1.7] m_R?

Engine: W1's, unchanged (w1/w1_rg.py: one-loop PS gauge + Yukawa running, quartics from the fitted beta functional,
shape-neutral boundary lambda_N c_N at Lambda_b, GW scale v = mu* exp(-A/2B - 1/4), M_WR from the vector mass matrix).
New here (protocol P3, P4): a step Delta b = (14, 21, 21) in the one-loop gauge coefficients above M_b (16 pi^2 dg/dt =
-b g^3); nothing else changes (minimal CCWZ). V-2L: two-loop PS gauge terms as w1/v2l.py at all scales, plus Delta b
above M_b. Scale variation: W1's method 2 (w1/gw_check.py). Direction: W1's multistart (w1/k3_scan.flat_first).
Stages write w5_window_output.json after each stage."""
import sys, math, json, hashlib, pathlib, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'w1'))
PROTO = ROOT / 'working' / 'W5_PROTOCOL.txt'
_b = PROTO.read_bytes(); _mk = b'----- marker: everything above this line is frozen -----'
assert hashlib.sha256(_b[:_b.index(_mk) + len(_mk)]).hexdigest() == \
    'a16015aaac6b08af4d3c9ea16405184578670f2b763885fd244e035ea63811be', 'W5 protocol prefix changed'
from w1_rg import W1, orbit_info, is_D5, special_starts
from fastv2 import FastV2, sphere_min_lbfgs
from ps_model import fermion_C2
from betacore import yukawa_beta_matrices
from fractions import Fraction as F

T0 = time.time()
PI = math.pi; KK = 16 * PI * PI
MR = 4.518000e13; G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}; Y3 = 0.458480
BAND = (0.6 * MR, 1.7 * MR)
LMAX = 2.435e18                       # run_up endpoint, as k3_scan
DB = np.array([14.0, 21.0, 21.0])     # P4
S_POINTS = {'S1': (8.6312e14, 2.761e16), 'S2': (8.6312e14, 5.636e15), 'S3': (5.0417e14, 1.614e16),
            'S4': (6.4512e14, 4.214e15)}
S_INFO = {'S5': (7.5457e14, 2.414e16), 'S6': (8.0254e14, 5.241e15)}
FMAX = [1e-5, 1e-3, 0.03, 0.1, 0.2, 0.3, 0.4, 0.5, 0.5681]
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
CASES = [(fm, p) for fm in FMAX for p in ('S', 'H', 'D')]
REP = [(1e-5, 'H'), (0.3, 'H'), (0.5681, 'S'), (0.5681, 'H'), (0.5681, 'D')]
OUT = {'protocol_sha256': 'a16015aaac6b08af4d3c9ea16405184578670f2b763885fd244e035ea63811be'}
def save():
    json.dump(OUT, open(HERE / 'w5_window_output.json', 'w'), indent=1, default=float)
def log(*a):
    print(f'[{time.time() - T0:7.1f} s]', *a, flush=True)

w = W1(); C = w.C; sp = special_starts(w); nD5 = sp['D5_R']
H_D5 = np.array(w.M.B.hess(nD5)); vD5 = w.M.B.val(nD5)
BV = np.array([w.b['4'], w.b['L'], w.b['R']], float)

# two-loop PS gauge matrix for the W1 content (copied from w1/v2l.py)
def rep4(r): return {'1': (1, F(0), F(0)), '4': (4, F(1, 2), F(15, 8)), '10': (10, F(3), F(9, 2))}[r]
def rep2(r): return {'1': (1, F(0), F(0)), '2': (2, F(1, 2), F(3, 4)), '3': (3, F(2), F(2))}[r]
groups = [('4', F(4)), ('L', F(2)), ('R', F(2))]
weyl = [([rep4('4'), rep2('2'), rep2('1')], 3), ([rep4('4'), rep2('1'), rep2('2')], 3)]
csc = [([rep4('10'), rep2('1'), rep2('3')], 1), ([rep4('10'), rep2('3'), rep2('1')], 1), ([rep4('1'), rep2('2'), rep2('2')], 1)]
def S2(rep, a):
    p = F(1)
    for bb, (d, T, Cc) in enumerate(rep):
        if bb != a: p *= d
    return rep[a][1] * p
B2 = np.zeros((3, 3))
for a, (na, CG) in enumerate(groups):
    for c, (nc, CGc) in enumerate(groups):
        if a == c:
            v = -F(34, 3) * CG * CG + sum(m * S2(r, a) * (F(10, 3) * CG + 2 * r[a][2]) for r, m in weyl) \
                + sum(m * S2(r, a) * (F(2, 3) * CG + 4 * r[a][2]) for r, m in csc)
        else:
            v = sum(m * S2(r, a) * 2 * r[c][2] for r, m in weyl) + sum(m * S2(r, a) * 4 * r[c][2] for r, m in csc)
        B2[a, c] = float(v)

class Piecewise:
    """dense solution of the up-run, split at the threshold so the step in b is integrated exactly"""
    def __init__(self, segs):
        self.segs = segs
        self.t = np.concatenate([s.t for s in segs]); self.y = np.concatenate([s.y for s in segs], axis=1)
    def sol(self, t):
        for s in self.segs:
            if s.t[0] - 1e-12 <= t <= s.t[-1] + 1e-12:
                return s.sol(t)
        raise ValueError(f't = {t} outside the up-run')

def pack(g, fam): return np.array([g['4'], g['L'], g['R']] + [fam[i][s] for i in range(len(fam)) for s in ('f', 'y')])
def unpack(v):
    g = {'4': v[0], 'L': v[1], 'R': v[2]}
    fam = [{'f': v[3 + 2 * i], 'y': v[4 + 2 * i]} for i in range((len(v) - 3) // 2)]
    return g, fam

def run_up(fam0, Mb=None, loops=1, Lmax=LMAX):
    def rhs(t, v, above):
        g, fam = unpack(v)
        gv = np.array([g['4'], g['L'], g['R']])
        bb = BV + (DB if above else 0.0)
        dg = -bb * gv**3 / KK
        if loops == 2:
            y2 = sum(cp['y']**2 for cp in fam)
            dg = dg + gv**3 * (B2 @ (gv * gv) - 4.0 * y2) / KK**2
        by, res = yukawa_beta_matrices(w.M.Ya, fam, fermion_C2(w.M, g))
        return pack(dict(zip(['4', 'L', 'R'], dg)), [{s: x / KK for s, x in d.items()} for d in by])
    t0, t1 = math.log(MR), math.log(Lmax)
    y0 = pack(G0, fam0)
    if Mb is None or math.log(Mb) >= t1:
        segs = [solve_ivp(rhs, (t0, t1), y0, args=(False,), method='RK45', rtol=1e-9, atol=1e-12, dense_output=True)]
    else:
        tb = math.log(Mb)
        s1 = solve_ivp(rhs, (t0, tb), y0, args=(False,), method='RK45', rtol=1e-9, atol=1e-12, dense_output=True)
        s2 = solve_ivp(rhs, (tb, t1), s1.y[:, -1], args=(True,), method='RK45', rtol=1e-9, atol=1e-12,
                       dense_output=True)
        segs = [s1, s2]
    w.unpack = unpack
    return Piecewise(segs)

def spectra(c, g, fam):
    Vpp = np.tensordot(c, H_D5, axes=1); ms = np.linalg.eigvalsh(Vpp)
    MV = np.linalg.eigvalsh(C.mass2(nD5, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        MF = cp['f'] * w.M.ys['f'](nD5) + cp['y'] * w.M.ys['y'](nD5)
        mf += list(np.linalg.svd(MF, compute_uv=False)**2)
    return ms, MV, np.array(mf)

def AB(c, g, fam):
    A = Bc = 0.0
    for m2, n, cst in zip(spectra(c, g, fam), (1.0, 3.0, -2.0), (1.5, 5 / 6, 1.5)):
        m2 = m2[np.abs(m2) > 1e-14]
        Bc += n * np.sum(m2**2); A += n * np.sum(m2**2 * (np.log(np.abs(m2)) - cst))
    return A / (64 * PI * PI), Bc / (64 * PI * PI)

def MWR_at(phi, g):
    M2 = C.mass2(phi * nD5, {0: g['4'], 1: g['L'], 2: g['R']})
    return math.sqrt(M2[18, 18])

MUFACS = {'mu*': 1.0, '2mu*': 2.0, 'e mu*': math.e, 'mu* e^-1/2': math.exp(-0.5)}
def gw(su, Lb, lN, want_cs=False):
    """M_WR for every scale choice of MUFACS (W1 method 1 at mu*, method 2 elsewhere)."""
    w.unpack = unpack
    sd = w.run_down(su, lN * w.cN, Lb, MR)
    vals = np.array([sd.y[:, k] @ vD5 for k in range(len(sd.t))])
    neg = np.where(vals <= 0)[0]
    if not len(neg):
        return None
    k = neg[0]; ts = sd.t
    tstar = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ vD5, ts[k], ts[k - 1], xtol=1e-12)
    cs = sd.sol(tstar); g, fam = unpack(su.sol(tstar)); A, Bc = AB(cs, g, fam)
    out = dict(mustar=math.exp(tstar), A=A, B=Bc, g_mustar=[g['4'], g['L'], g['R']])
    if want_cs:
        out['cs'] = cs
    if Bc <= 0:
        out['MWR'] = None
        return out
    M = {}
    for name, fac in MUFACS.items():
        if fac == 1.0:
            v = math.exp(tstar - A / (2 * Bc) - 0.25); M[name] = MWR_at(v, g)
        else:
            tmu = min(max(tstar + math.log(fac), math.log(MR)), math.log(Lb))
            c = sd.sol(tmu); g2, fam2 = unpack(su.sol(tmu)); lam = c @ vD5; A2, B2c = AB(c, g2, fam2)
            phi = math.exp(tmu - (lam + A2) / (2 * B2c) - 0.25); M[name] = MWR_at(phi, g2)
    out['MWR'] = M
    return out

def strong(su, Lb, want_cs=False):
    """P5: lambda_N = 300, accepted if within 2 % of lambda_N = 100, else lambda_N = 1000."""
    r100 = gw(su, Lb, 100.0); r300 = gw(su, Lb, 300.0, want_cs)
    if r100 is None or r300 is None or r100['MWR'] is None or r300['MWR'] is None:
        return dict(lambdaN=300.0, res=r300, conv=None)
    conv = r300['MWR']['mu*'] / r100['MWR']['mu*'] - 1
    if abs(conv) <= 0.02:
        return dict(lambdaN=300.0, res=r300, conv=conv)
    r1000 = gw(su, Lb, 1000.0, want_cs)
    return dict(lambdaN=1000.0, res=r1000, conv=conv, conv_1000=r1000['MWR']['mu*'] / r300['MWR']['mu*'] - 1)

rng = np.random.default_rng(77)
def flat_first(cs):
    fv = FastV2(w, cs)
    Sx = np.array(list(sp.values()) + [rng.normal(size=C.n) for _ in range(16)])
    pol = sphere_min_lbfgs(fv, Sx, gtol=1e-10, ftol=1e-14)
    info = orbit_info(w, pol[0][1])
    return dict(minV=float(pol[0][0]), isD5=bool(is_D5(info)),
                info={k: (float(v) if not isinstance(v, list) else v) for k, v in info.items()
                      if k in ('normR', 'normL', 'normP', 'stab', 'rankR', 'rankL')})

def fam_of(fm, pat):
    mult = PATS[pat]
    return [{'f': fm * mult[i], 'y': (Y3 if i == 2 else 0.0)} for i in range(3)]

def inband(M): return M is not None and BAND[0] <= M <= BAND[1]

# ------------------------------------------------------------------ C0 controls
log('C0a: engine b =', BV.tolist(), '; b + Delta b =', (BV + DB).tolist())
c0a = bool(np.allclose(BV, [14 / 3, -11 / 3, -11 / 3], atol=1e-9) and np.allclose(BV + DB, [56 / 3, 52 / 3, 52 / 3], atol=1e-9))
OUT['C0a'] = dict(b=BV.tolist(), b_above=(BV + DB).tolist(), passed=c0a, two_loop_B=B2.tolist())
K3REF = {(1e-5, 'H'): (6.1832e13, 1.8172e14), (0.3, 'H'): (6.1512e13, 1.8085e14), (0.5681, 'S'): (5.8182e13, 1.7164e14),
         (0.5681, 'H'): (5.8180e13, 1.7164e14), (0.5681, 'D'): (5.1059e13, 1.5195e14)}
c0b = []; c0c = []
for case in REP:
    su0 = run_up(fam_of(*case)); suc = run_up(fam_of(*case), Mb=1e17)
    for j, Lb in enumerate((1.0e16, 3.0e16)):
        m = gw(su0, Lb, 30.0)['MWR']['mu*']; ref = K3REF[case][j]
        mc = gw(suc, Lb, 30.0)['MWR']['mu*']
        c0b.append(dict(case=case, Lb=Lb, MWR=m, ref=ref, rel=m / ref - 1))
        c0c.append(dict(case=case, Lb=Lb, rel=mc / m - 1))
        log(f'C0b {case} Lb {Lb:.0e}: M_WR(30) = {m:.5e} vs k3 {ref:.4e} ({(m / ref - 1) * 100:+.3f} %); '
            f'C0c threshold at 1e17: {(mc / m - 1):+.2e}')
c0b_ok = all(abs(r['rel']) <= 0.005 for r in c0b); c0c_ok = all(abs(r['rel']) <= 1e-6 for r in c0c)
famv = [{'f': 1e-7, 'y': 0.0}, {'f': 1e-6, 'y': 0.0}, {'f': 1e-5, 'y': Y3}]
m1 = gw(run_up(famv, loops=1), 1e16, 1.0)['MWR']['mu*']; m2 = gw(run_up(famv, loops=2), 1e16, 1.0)['MWR']['mu*']
c0d_ok = abs(m1 / 7.9800199959900e13 - 1) <= 0.005 and abs(m2 / 8.4827061746570e13 - 1) <= 0.005
log(f'C0d: V-2L control, M_WR(lambda_N = 1) one loop {m1:.5e} (ref 7.9800e13), two loop {m2:.5e} (ref 8.4827e13)')
OUT['C0'] = dict(C0a=c0a, C0b=c0b, C0b_ok=c0b_ok, C0c=c0c, C0c_ok=c0c_ok, C0d=dict(one_loop=m1, two_loop=m2, ok=c0d_ok))
save()
if not (c0a and c0b_ok and c0c_ok and c0d_ok):
    log('A CONTROL FAILED: stopping (protocol C0).'); sys.exit(1)
log('C0: all controls pass.')

# ------------------------------------------------------------------ C1 + C2 (decisive + error budget)
OUT['C1'] = {}; OUT['C2'] = {}
for pname, (Mb, Lam) in S_POINTS.items():
    for case in CASES:
        key = f'{pname}|{case[0]:g}|{case[1]}'
        su1 = run_up(fam_of(*case), Mb=Mb, loops=1)
        su2 = run_up(fam_of(*case), Mb=Mb, loops=2)
        g_at = {'M_b': [float(x) for x in su1.sol(math.log(Mb))[:3]], 'Lambda': [float(x) for x in su1.sol(math.log(Lam))[:3]]}
        s1 = strong(su1, Lam, want_cs=(case in REP)); s2 = strong(su2, Lam)
        r1, r2 = s1['res'], s2['res']
        rec = dict(point=pname, M_b=Mb, Lambda=Lam, f=case[0], pattern=case[1], lambdaN=s1['lambdaN'], conv=s1['conv'],
                   mustar=r1['mustar'] if r1 else None, MWR=r1['MWR'] if r1 else None, g=g_at,
                   ratio_to_Lambda=(r1['MWR']['mu*'] / Lam) if r1 and r1['MWR'] else None)
        if r1 and 'cs' in r1:
            rec['_cs'] = r1['cs'].tolist()
        OUT['C1'][key] = rec
        OUT['C2'][key] = dict(V2L=r2['MWR'] if r2 else None, lambdaN=s2['lambdaN'], conv=s2['conv'])
    def _m(k):
        r = OUT['C1'][k]['MWR']
        return 'none (no D5 crossing above m_R, or B <= 0)' if r is None else f"{r['mu*']:.4e}"
    nin = sum(inband(None if v['MWR'] is None else v['MWR']['mu*']) for k, v in OUT['C1'].items() if k.startswith(pname + '|'))
    log(f'C1/C2 {pname} (M_b {Mb:.3e}, Lambda {Lam:.3e}) done; (0.5681, D): M_WR = {_m(f"{pname}|0.5681|D")}, '
        f'(1e-5, H): {_m(f"{pname}|1e-05|H")}; baseline cases in band: {nin}/27')
    save()

# direction checks (C1)
OUT['C1_direction'] = {}
for pname in S_POINTS:
    for case in REP:
        key = f'{pname}|{case[0]:g}|{case[1]}'
        csl = OUT['C1'][key].pop('_cs', None)
        if csl is None:                                   # D2: no crossing above m_R, check not applicable
            ff = dict(minV=None, isD5=None, info=None, note='n/a: no D5 crossing above m_R')
        else:
            ff = flat_first(np.array(csl))
        OUT['C1_direction'][key] = ff
        log(f'direction {key}: minV {ff["minV"]}, D5 flat first: {ff["isD5"]}')
    save()

# verdicts
def verdict_for(getM):
    per = {}
    dir_ok = {p: all(OUT['C1_direction'][f'{p}|{c[0]:g}|{c[1]}']['isD5'] is not False for c in REP) for p in S_POINTS}
    for case in CASES:
        hits = [p for p in S_POINTS if dir_ok[p] and inband(getM(f'{p}|{case[0]:g}|{case[1]}'))]
        per[f'{case[0]:g}|{case[1]}'] = dict(points_in_band=hits,
                                            verdict='COVERS' if len(hits) == 4 else ('OVERLAPS' if hits else 'MISSES'))
    order = {'COVERS': 2, 'OVERLAPS': 1, 'MISSES': 0}
    best = max((v['verdict'] for v in per.values()), key=lambda s: order[s])
    counts = {k: sum(v['verdict'] == k for v in per.values()) for k in order}
    return dict(per_case=per, overall=best, counts=counts, direction_ok=dir_ok)
def M1(key, mu='mu*'):
    r = OUT['C1'][key]['MWR']; return None if r is None else r[mu]
def M2(key, mu='mu*'):
    r = OUT['C2'][key]['V2L']; return None if r is None else r[mu]
V = {'baseline': verdict_for(lambda k: M1(k)),
     '(i) V-2L': verdict_for(lambda k: M2(k)),
     '(ii) 2mu*': verdict_for(lambda k: M1(k, '2mu*')),
     '(iii) e mu*': verdict_for(lambda k: M1(k, 'e mu*')),
     '(iv) mu* e^-1/2': verdict_for(lambda k: M1(k, 'mu* e^-1/2')),
     '(v) V-2L + 2mu*': verdict_for(lambda k: M2(k, '2mu*'))}
robust = all(V[x]['overall'] == V['baseline']['overall'] for x in ('(i) V-2L', '(ii) 2mu*', '(v) V-2L + 2mu*'))
meaning = {'COVERS': 'COINCIDENCE-HOLDS' if robust else 'COVERS but FRAGILE', 'OVERLAPS': 'PARTIAL',
           'MISSES': 'COINCIDENCE-FAILS'}[V['baseline']['overall']]
OUT['verdicts'] = V; OUT['robust'] = robust; OUT['meaning'] = meaning
for name, vv in V.items():
    best = [k for k, x in vv['per_case'].items() if x['verdict'] == vv['overall']]
    log(f'VERDICT {name:18s}: overall {vv["overall"]}; counts {vv["counts"]}; direction ok {vv["direction_ok"]}; '
        f'best cases: {best[:6]}{" ..." if len(best) > 6 else ""}')
log(f'ROBUST: {robust}; meaning (protocol words): {meaning}')
save()

# ------------------------------------------------------------------ C3 window map (information)
OUT['C3'] = {'grid': {}, 'lambda_curve': {}}
LBS = [3e15 * 10 ** (k / 8) for k in range(9)]
for mbname, Mb in (('M_b 8.6312e14', 8.6312e14), ('M_b 5.0417e14', 5.0417e14), ('no threshold', None)):
    for case in REP:
        su = run_up(fam_of(*case), Mb=Mb)
        row = []
        for Lb in LBS:
            s = strong(su, Lb); r = s['res']
            row.append(dict(Lb=Lb, MWR=r['MWR']['mu*'] if r and r['MWR'] else None, lambdaN=s['lambdaN']))
        xs = [(math.log(q['Lb']), math.log(q['MWR'])) for q in row if q['MWR']]
        edges = {}
        for nm, tgt in (('lower', BAND[0]), ('upper', BAND[1])):
            lt = math.log(tgt); e = None
            for (x0, y0), (x1, y1) in zip(xs, xs[1:]):
                if (y0 - lt) * (y1 - lt) <= 0 and y1 != y0:
                    e = math.exp(x0 + (lt - y0) * (x1 - x0) / (y1 - y0)); break
            edges[nm] = e
        slope = np.polyfit([x for x, _ in xs], [y for _, y in xs], 1)[0] if len(xs) > 2 else None
        OUT['C3']['grid'][f'{mbname}|{case[0]:g}|{case[1]}'] = dict(row=row, band_Lb_edges=edges, loglog_slope=slope)
        log(f'C3 {mbname} {case}: M_WR^inf(Lb) = ' + ', '.join(f"{q['MWR']:.2e}" if q['MWR'] else 'None' for q in row)
            + f'; band entered at Lb = {edges["lower"]}, left at {edges["upper"]}; slope {slope}')
    save()
case = (0.5681, 'D')
for lbl, (Mb, Lb) in [('no threshold, Lb 1e16', (None, 1e16))] + [(p, v) for p, v in S_POINTS.items()]:
    su = run_up(fam_of(*case), Mb=Mb)
    curve = []
    for lN in (1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0):
        r = gw(su, Lb, lN); curve.append((lN, r['MWR']['mu*'] if r and r['MWR'] else None))
    OUT['C3']['lambda_curve'][lbl] = curve
    log(f'C3 lambda_N curve (0.5681, D), {lbl}: ' + ', '.join(f'{l:g}: {m:.3e}' for l, m in curve if m))
save()

# ------------------------------------------------------------------ C4 (information: S5, S6)
OUT['C4'] = {}
for pname, (Mb, Lam) in S_INFO.items():
    for case in CASES:
        su = run_up(fam_of(*case), Mb=Mb); s = strong(su, Lam); r = s['res']
        OUT['C4'][f'{pname}|{case[0]:g}|{case[1]}'] = dict(MWR=r['MWR'] if r else None, lambdaN=s['lambdaN'])
    hits = [k for k, v in OUT['C4'].items() if k.startswith(pname) and v['MWR'] and inband(v['MWR']['mu*'])]
    log(f'C4 {pname} (content mismatch, information): {len(hits)}/27 cases in band')
save()
log('done')
