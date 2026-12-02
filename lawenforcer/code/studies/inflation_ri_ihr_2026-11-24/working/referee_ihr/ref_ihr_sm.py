"""Referee IH-R: the SM side (PROTOCOL_IHR s.2.3-s.2.4) reproduced by code paths independent of ih_sm_lib, and sized.

Two independent routes, both with the record's two-loop SM beta functions and boundary values (glh_lib.beta_sm and
sm_init, which the protocol fixes):
 R1. Check IH's referee library (working/referee_ih/ref_ih_lib.py, read-only; checked: own LSODA/Radau running with xi
     integrated jointly downwards, own curved-space potential from the protocol's table, extrema located on V itself,
     H_max by brentq on B - 180, H_cl by bisection);
 R2. written here: own DOP853 running, own potential, own golden-section extrema on V, own bisection in ln H.
Inputs: Check LD's ld_ri_k<k>.json block 'F' read directly (x = e^tau, lambda(mu_m)); xi_eff(k) from IH-R's ihr_xi.json
(the SM side given IH-R's Part A).
Then (R1): M_h,req at each k; d ln H_max / d xi and the response of H_max to M_h; H_max on a grid of xi(mu_m) for the
sizing of the xi_eff choices; the k = 1 way-(i) readings re-run.
Usage: py -3.11 ref_ihr_sm.py   Output: stdout; out_ref/ref_ihr_sm.json
"""
import sys
sys.dont_write_bytecode = True
import json   # noqa: E402
import math   # noqa: E402
import pathlib   # noqa: E402
import time   # noqa: E402

sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
CK = W.parent
NOTES = CK.parent
LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'
IHREF = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working' / 'referee_ih'
sys.path.insert(0, str(IHREF))
t00 = time.time()
import numpy as np   # noqa: E402
from scipy.integrate import solve_ivp   # noqa: E402
from scipy.optimize import brentq   # noqa: E402
import ref_ih_lib as RL   # noqa: E402  (Check IH's referee SM library, read-only)

GH = RL.GH
PI = math.pi
MR = GH.MR
H_K1 = 1.3494e10 / 2
OUTF = HERE / 'out_ref' / 'ref_ihr_sm.json'
RES = {}


def log(m):
    print(f'[{time.time() - t00:6.0f} s] {m}', flush=True)


def jload(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def save():
    def cl(v):
        if isinstance(v, dict):
            return {str(k): cl(w) for k, w in v.items()}
        if isinstance(v, (list, tuple)):
            return [cl(w) for w in v]
        if isinstance(v, np.ndarray):
            return cl(v.tolist())
        if isinstance(v, (np.floating, np.integer)):
            return v.item()
        if isinstance(v, float) and (math.isinf(v) or math.isnan(v)):
            return str(v)
        return v
    OUTF.write_text(json.dumps(cl(RES), indent=1), encoding='utf-8')


XI = jload(W / 'out' / 'ihr_xi.json')
SMJ = jload(W / 'out' / 'ihr_sm.json')
KS = ('0.5', '1', '2')
FB = {}
for k in KS:
    F = jload(LDW / 'out' / f'ld_ri_k{k}.json')['F']
    FB[k] = dict(x=math.exp(float(F['tau'])), lam=float(F['lam']), Mh=float(F['Mh']), K2B=F['K'] / (2 * F['B']))


# ---------------------------------------------------------------- R2: own route
class OwnProf:
    def __init__(self, x, xi_x, lam_x, Mt=172.57, als=0.1180):
        self.x = float(x); self.t0 = math.log(Mt); self.t1 = math.log(self.x * MR)

        def top(l):
            s = solve_ivp(GH.beta_sm, (self.t0, self.t1), GH.sm_init(l, Mt=Mt, als=als), method='DOP853', rtol=1e-12,
                          atol=1e-16)
            return [float(v) for v in s.y[:, -1]]
        self.lam_Mt = brentq(lambda l: top(l)[4] - lam_x, 0.09, 0.16, xtol=1e-15, rtol=1e-15)
        c16 = 1.0 / (16 * PI * PI)

        def rhs(t, z):
            g1, g2, g3, yt, lam, xi = z
            return list(GH.beta_sm(t, z[:5])) + [c16 * (xi - 1.0 / 6.0) * (12 * lam + 6 * yt * yt - 4.5 * g2 * g2
                                                                            - 1.5 * 0.6 * g1 * g1)]
        self.sol = solve_ivp(rhs, (self.t1, self.t0), top(self.lam_Mt) + [float(xi_x)], method='DOP853', rtol=1e-12,
                             atol=1e-16, dense_output=True)
        self.Mh = 125.15 + (self.lam_Mt - 0.12604 + 0.00004 * (Mt - 173.34)) / 0.00206


def own_V(h, H, P):
    h = np.atleast_1d(np.asarray(h, float))
    R = 12.0 * H * H
    q = h * h
    mu2 = q + R
    g1, g2, g3, yt, lam, xi = P.sol.sol(0.5 * np.log(mu2))
    w = g2 * g2 / 4; z = (g2 * g2 + 0.6 * g1 * g1) / 4; t = yt * yt / 2; xs = (xi - 1.0 / 6.0) * R
    rows = ((2, w, R / 12, 1.5), (6, w, R / 12, 5 / 6), (-2, w, -R / 6, 1.5), (1, z, R / 12, 1.5), (3, z, R / 12, 5 / 6),
            (-1, z, -R / 6, 1.5), (-12, t, R / 12, 1.5), (1, 3 * lam, xs, 1.5), (3, lam, xs, 1.5))
    tot = np.zeros_like(h)
    for n, a, sh, c in rows:
        for sgn, qq in ((1.0, q), (-1.0, 0.0 * q)):
            M2 = a * qq + sh
            M2 = np.broadcast_to(M2, h.shape)
            ok = np.abs(M2) > 0
            term = np.zeros_like(h)
            term[ok] = M2[ok] ** 2 * (np.log(np.abs(M2[ok]) / mu2[ok]) - c)
            tot = tot + sgn * n * term
    return 0.5 * xi * R * q + 0.25 * lam * q * q + tot / (64 * PI * PI)


def golden(f, a, b, tol=1e-13):
    g = (math.sqrt(5) - 1) / 2
    c = b - g * (b - a); d = a + g * (b - a)
    fc, fd = f(c), f(d)
    while b - a > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a); fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a); fd = f(d)
    return 0.5 * (a + b)


def own_B(H, P, n=12001):
    lg = np.linspace(math.log(1e-2 * H), math.log(0.2 * P.x * MR), n)
    v = own_V(np.exp(lg), H, P)
    d = np.diff(v)
    f1 = lambda u: float(own_V(np.array([math.exp(u)]), H, P)[0])
    if d[0] > 0:
        i0 = 0; vmin = 0.0
    else:
        ii = np.where((d[:-1] < 0) & (d[1:] >= 0))[0]
        if len(ii) == 0:
            return 0.0
        i0 = int(ii[0]) + 1
        vmin = f1(golden(f1, lg[i0 - 1], lg[i0 + 1]))
    jj = np.where((d[i0:-1] > 0) & (d[i0 + 1:] <= 0))[0]
    if len(jj) == 0:
        return math.inf
    j = i0 + int(jj[0]) + 1
    vbar = f1(golden(lambda u: -f1(u), lg[j - 1], lg[j + 1]))
    return 8 * PI * PI * (vbar - vmin) / (3 * H ** 4)


def own_Hmax(P, lo=1e9, hi=1e11, n=41, Bc=180.0):
    Hs = np.exp(np.linspace(math.log(lo), math.log(hi), n))
    Bs = [own_B(H, P) for H in Hs]
    ok = [i for i in range(n) if Bs[i] >= Bc]
    i = max(ok)
    a, b = math.log(Hs[i]), math.log(Hs[i + 1])
    while b - a > 1e-9:
        m = 0.5 * (a + b)
        if own_B(math.exp(m), P) >= Bc:
            a = m
        else:
            b = m
    okc = [i for i in range(n) if Bs[i] > 0]
    c0, c1 = math.log(Hs[max(okc)]), math.log(Hs[max(okc) + 1])
    while c1 - c0 > 1e-9:
        m = 0.5 * (c0 + c1)
        if own_B(math.exp(m), P) > 0:
            c0 = m
        else:
            c1 = m
    return math.exp(0.5 * (a + b)), math.exp(0.5 * (c0 + c1))


# ---------------------------------------------------------------- R1 helpers (Check IH's referee library)
def hmax_R1(P, lo=1e8, hi=3e11, n=41, Bc=180.0):
    Hs = np.exp(np.linspace(math.log(lo), math.log(hi), n))
    Bs = [RL.Bst(H, P)['B'] for H in Hs]
    ok = [i for i in range(n) if Bs[i] >= Bc]
    if not ok:
        return lo
    if max(ok) == n - 1:
        return hi
    i = max(ok)
    f = lambda lh: min(RL.Bst(math.exp(lh), P)['B'], 1e12) - Bc
    return math.exp(brentq(f, math.log(Hs[i]), math.log(Hs[i + 1]), xtol=1e-11))


# ---------------------------------------------------------------- 1. the three points, R1 (full) and R2 (own)
RES['points'] = {}
PR = {}
for k in KS:
    fb = FB[k]
    xi = XI['k'][k]['xi_eff']
    P = RL.Prof(fb['x'], xi, lam_x=fb['lam'])
    PR[k] = P
    sc = RL.Hscan(P)
    st = RL.Bst(H_K1, P)
    LI = P.lambda_I(); LE = RL.lambda_eff(P)
    xi10 = float(P.c(math.log(1e10))[5])
    s = SMJ['k'][k]
    ent = dict(x=fb['x'], lam=fb['lam'], xi_eff=xi, Mh_R1=P.Mh, Mh_F=fb['Mh'], H_max=sc['H_max'], H_cl=sc['H_cl'],
               monotonic=sc['monotonic'], flags=sc['flags'], ratio=sc['H_max'] / H_K1, B_HK1=st['B'], kind_HK1=st['kind'],
               h_min_HK1=st['h_min'], h_bar_HK1=st['h_bar'], Lambda_I=LI, Lambda_eff=LE, xi_1e10=xi10,
               ihr=dict(H_max=s['H_max'], H_cl=s['H_cl'], B_HK1=s['at_H_K1']['B'], Lambda_I=s['Lambda_I'],
                        Lambda_eff=s['Lambda_eff'], xi_1e10=s['xi_1e10']))
    log(f'k = {k} (R1): M_h {P.Mh:.6f} (F {fb["Mh"]:.6f}); H_max {sc["H_max"]:.7e} (IH-R {s["H_max"]:.7e}, rel '
        f'{sc["H_max"] / s["H_max"] - 1:+.1e}); H_cl {sc["H_cl"]:.7e} (IH-R {s["H_cl"]:.7e}, rel '
        f'{sc["H_cl"] / s["H_cl"] - 1:+.1e}); ratio {sc["H_max"] / H_K1:.4f}; monotonic {sc["monotonic"]} {sc["flags"]}')
    log(f'      B(H_K1) {st["B"]:.6g} ({st["kind"]}; IH-R {s["at_H_K1"]["B"]:.6g}); h_min {st["h_min"]}, h_bar {st["h_bar"]}; '
        f'Lambda_I {LI:.6e} (IH-R {s["Lambda_I"]:.6e}); Lambda_eff {LE:.6e} (IH-R {s["Lambda_eff"]:.6e}); xi(1e10) '
        f'{xi10:+.7f} (IH-R {s["xi_1e10"]:+.7f}); H_max / Lambda_I {sc["H_max"] / LI:.4f}')
    Po = OwnProf(fb['x'], xi, fb['lam'])
    ho, hc = own_Hmax(Po)
    ent['own'] = dict(Mh=Po.Mh, lam_Mt=Po.lam_Mt, H_max=ho, H_cl=hc)
    log(f'      own route (R2): M_h {Po.Mh:.6f}; H_max {ho:.7e} (rel to IH-R {ho / s["H_max"] - 1:+.1e}); H_cl {hc:.7e} '
        f'(rel {hc / s["H_cl"] - 1:+.1e})')
    RES['points'][k] = ent
    save()
lab = 'IHR-HOLDS' if all(RES['points'][k]['H_max'] >= H_K1 for k in KS) else (
    'IHR-MARGINAL' if RES['points']['1']['H_max'] >= H_K1 else 'IHR-FAILS')
lab2 = 'IHR-HOLDS' if all(RES['points'][k]['own']['H_max'] >= H_K1 for k in KS) else (
    'IHR-MARGINAL' if RES['points']['1']['own']['H_max'] >= H_K1 else 'IHR-FAILS')
RES['label_R1'] = lab; RES['label_R2'] = lab2
log(f'label from R1: {lab}; from R2: {lab2}')
save()

# ---------------------------------------------------------------- 2. M_h,req at each k (R1), and H_max against M_h
RES['Mh_req'] = {}
for k in ('1', '0.5', '2'):
    fb = FB[k]; xi = XI['k'][k]['xi_eff']
    f = lambda l: math.log(hmax_R1(RL.Prof(fb['x'], xi, lam_x=l)) / H_K1)
    lo, hi = fb['lam'] - 0.002, fb['lam'] + 0.002
    lr = brentq(f, lo, hi, xtol=2e-8)
    Pq = RL.Prof(fb['x'], xi, lam_x=lr)
    dl = 2e-4
    hp = hmax_R1(RL.Prof(fb['x'], xi, lam_x=fb['lam'] + dl)); hm = hmax_R1(RL.Prof(fb['x'], xi, lam_x=fb['lam'] - dl))
    Pp = RL.Prof(fb['x'], xi, lam_x=fb['lam'] + dl); Pm = RL.Prof(fb['x'], xi, lam_x=fb['lam'] - dl)
    dlnH_dMh = (math.log(hp) - math.log(hm)) / (Pp.Mh - Pm.Mh)
    s = SMJ['k'][k]['readings']['Mh_req']
    RES['Mh_req'][k] = dict(lam_req=lr, Mh_req=Pq.Mh, ihr=s, margin=fb['Mh'] - Pq.Mh, dlnH_dMh=dlnH_dMh,
                            dMh_dlam=(Pp.Mh - Pm.Mh) / (2 * dl))
    log(f'k = {k}: M_h,req {Pq.Mh:.4f} GeV (lam_req {lr:+.7f}; IH-R {s["Mh_req"]:.4f}, {s["lam_req"]:+.7f}); margin '
        f'M_h - M_h,req {fb["Mh"] - Pq.Mh:+.4f} GeV; d ln H_max / d M_h {dlnH_dMh:.3f} per GeV (x{math.exp(0.1 * dlnH_dMh):.3f} '
        f'per +0.1 GeV); dM_h/dlambda {(Pp.Mh - Pm.Mh) / (2 * dl):.1f} GeV')
    save()

# ---------------------------------------------------------------- 3. H_max on a grid of xi(mu_m) (R1)
RES['xi_grid'] = {}
for k in KS:
    fb = FB[k]; xi0 = XI['k'][k]['xi_eff']
    rows = []
    for dxi in (-0.02, -0.01, -0.005, 0.0, 0.005, 0.01, 0.02, 0.03):
        h = hmax_R1(RL.Prof(fb['x'], xi0 + dxi, lam_x=fb['lam']))
        rows.append(dict(dxi=dxi, xi=xi0 + dxi, H_max=h, ratio=h / H_K1))
    sl = (math.log(rows[4]['H_max']) - math.log(rows[2]['H_max'])) / 0.01
    RES['xi_grid'][k] = dict(rows=rows, dlnH_dxi=sl)
    log(f'k = {k}: H_max / H_K1 against xi(mu_m): ' + ', '.join(f'{r["xi"]:+.4f}: {r["ratio"]:.3f}' for r in rows)
        + f'; d ln H_max / d xi at xi_eff {sl:.2f}')
    save()

# ---------------------------------------------------------------- 4. k = 1 way-(i) readings re-run (R1)
RES['k1_readings'] = {}
fb = FB['1']; xi = XI['k']['1']['xi_eff']
for nm, kw in (('Mt_lo', dict(Mt=172.28)), ('Mt_hi', dict(Mt=172.86)), ('als_lo', dict(als=0.1171)),
               ('als_hi', dict(als=0.1189))):
    P = RL.Prof(fb['x'], xi, lam_x=fb['lam'], **kw)
    h = hmax_R1(P)
    s = SMJ['k']['1']['readings'][nm]
    RES['k1_readings'][nm] = dict(Mh=P.Mh, H_max=h, ratio=h / H_K1, ihr=s['ratio'])
    log(f'k = 1 {nm}: M_h {P.Mh:.4f} (IH-R {s["Mh"]:.4f}); H_max / H_K1 {h / H_K1:.4f} (IH-R {s["ratio"]:.4f})')
save()
RES['sec'] = round(time.time() - t00, 1)
save()
log('done')
