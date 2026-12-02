"""Referee IH: independent reproduction of the SM side (PROTOCOL_IH s.2.2-s.2.6), of Part D, and sizing runs.

Own code paths. Only GL-W's beta functions and initial conditions are reused (glh_lib.beta_sm, glh_lib.sm_init, MR):
 - running: lambda(M_t) by brentq over an LSODA upward run; then ONE downward Radau run of all six couplings
   (g1, g2, g3, y_t, lambda, xi) from x m_R, whose dense output gives every coupling, xi included;
 - the potential V(h; H) written here from the protocol's table (n, M^2, c), V1(h) - V1(0) at the same mu;
 - stationary points from V itself: discrete extrema of V on a 20001-point log grid, refined by bounded Brent
   minimisation of V (minimum) and of -V (barrier); no derivative root finding;
 - B = 8 pi^2 (V(h_bar) - V(h_min)) / (3 H^4); H_max as the root of B(H) - 3N by brentq in ln H; H_cl by bisection
   on 'a barrier exists'.
Sizing runs (not label inputs): way (i) with M_t / alpha_s varied; M_h and lambda(M_t)-theory variations in way (ii);
the dropped R^2 ln M^2 terms (de Sitter a2 heat-kernel remainders, derived in REFEREE_IH.txt); the leading two-loop
top terms of the flat effective potential (ESTIMATE); the h^3 measure; the flat-space barrier top after inflation; the
record's other matchings; H_max as a function of xi(m_R) and of M_h.

Usage: py -3.11 ref_ih_sm.py > out_ref/ref_ih_sm_output.txt     Output also: out_ref/ref_ih_sm.json
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
IHW = HERE.parent
NOTES = IHW.parents[1]
sys.path.append(str(NOTES / 'gl_mechanisms_2026-11-06' / 'glh'))
t00 = time.time()
import numpy as np   # noqa: E402
from scipy.integrate import solve_ivp   # noqa: E402
from scipy.optimize import brentq, minimize_scalar   # noqa: E402
import glh_lib as GH   # noqa: E402  (read-only: beta_sm, sm_init, MR)

PI = math.pi
C64 = 1.0 / (64 * PI * PI)
C16 = 1.0 / (16 * PI * PI)
C32 = 1.0 / (32 * PI * PI)
MR = GH.MR
M_PHI = 1.3494e10
H_K1 = M_PHI / 2
OUTF = HERE / 'out_ref' / 'ref_ih_sm.json'


def jload(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


XE = jload(IHW / 'out' / 'ih_xi.json')['xi_eff']
SMJ = jload(IHW / 'out' / 'ih_sm.json')
RES = {}


def log(m):
    print(f'[{time.time() - t00:6.0f} s] {m}', flush=True)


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
        if isinstance(v, float) and math.isinf(v):
            return 'inf'
        return v
    OUTF.write_text(json.dumps(cl(RES), indent=1), encoding='utf-8')


def lam_obs(Mh, Mt):
    return 0.12604 - 0.00004 * (Mt - 173.34) + 0.00206 * (Mh - 125.15)


# ---------------------------------------------------------------- running (own)
class Prof:
    def __init__(self, x, xi_x, lam_x=None, lam_Mt=None, Mt=172.57, als=0.1180):
        self.x = float(x); self.Mt = Mt; self.als = als
        self.t0 = math.log(Mt); self.t1 = math.log(self.x * MR)

        def up(l):
            return solve_ivp(GH.beta_sm, (self.t0, self.t1), GH.sm_init(l, Mt=Mt, als=als), method='LSODA',
                             rtol=1e-12, atol=1e-15)
        if lam_Mt is None:
            lam_Mt = brentq(lambda l: up(l).y[4, -1] - lam_x, 0.05, 0.25, xtol=1e-14, rtol=1e-14)
        self.lam_Mt = float(lam_Mt)
        top = [float(v) for v in up(self.lam_Mt).y[:, -1]]
        self.lam_x = top[4]
        self.xi_x = float(xi_x)

        def rhs(t, z):
            g1, g2, g3, yt, lam, xi = z
            b = list(GH.beta_sm(t, z[:5]))
            return b + [C16 * (xi - 1.0 / 6.0) * (12 * lam + 6 * yt * yt - 4.5 * g2 * g2 - 0.9 * g1 * g1)]
        self.dn = solve_ivp(rhs, (self.t1, self.t0), top + [self.xi_x], method='Radau', rtol=1e-11, atol=1e-14,
                            dense_output=True)
        self.Mh = 125.15 + (self.lam_Mt - 0.12604 + 0.00004 * (Mt - 173.34)) / 0.00206

    def c(self, t):
        return self.dn.sol(t)

    def lambda_I(self):
        ts = np.linspace(self.t0 + 1e-9, self.t1 - 1e-9, 4000)
        lam = self.c(ts)[4]
        k = np.where((lam[:-1] > 0) & (lam[1:] <= 0))[0]
        if len(k) == 0:
            return None
        i = k[0]
        return math.exp(brentq(lambda t: float(self.c(t)[4]), ts[i], ts[i + 1], xtol=1e-12))


# ---------------------------------------------------------------- the potential (own)
def V(h, H, P, kmu2=1.0, curved=True, extra=()):
    h = np.atleast_1d(np.asarray(h, float))
    R = 12.0 * H * H
    h2 = h * h
    mu2 = kmu2 * (h2 + R)
    lmu = np.log(mu2)
    g1, g2, g3, yt, lam, xi = P.c(0.5 * lmu)
    gw = g2 * g2; gz = gw + 0.6 * g1 * g1; ty = yt * yt
    if curved:
        sv, sg, sf, ss = R / 12.0, -R / 6.0, R / 12.0, (xi - 1.0 / 6.0) * R
    else:
        sv, sg, sf, ss = 0.0, 0.0, 0.0, xi * R

    def table(q2):
        return [(2, gw * q2 / 4 + sv, 1.5), (6, gw * q2 / 4 + sv, 5.0 / 6.0), (-2, gw * q2 / 4 + sg, 1.5),
                (1, gz * q2 / 4 + sv, 1.5), (3, gz * q2 / 4 + sv, 5.0 / 6.0), (-1, gz * q2 / 4 + sg, 1.5),
                (-12, ty * q2 / 2 + sf, 1.5), (1, 3 * lam * q2 + ss, 1.5), (3, lam * q2 + ss, 1.5)]

    def v1(q2):
        tot = np.zeros_like(h)
        for n, M2, c in table(q2):
            M2 = np.broadcast_to(np.asarray(M2, float), h.shape)
            a = np.abs(M2)
            nz = a > 0
            t = np.zeros_like(h)
            t[nz] = M2[nz] ** 2 * (np.log(a[nz]) - lmu[nz] - c)
            tot = tot + n * t
        return C64 * tot
    out = 0.5 * xi * R * h2 + 0.25 * lam * h2 * h2 + v1(h2) - v1(0.0 * h2)
    if 'a2' in extra:
        # de Sitter a2 remainders beyond the shifted M^4 terms (per real massive vector -33/2160, per Dirac fermion
        # -19/2160 with the fermion sign, per real scalar -1/2160), times R^2 ln(|M^2|/mu^2) / (32 pi^2)
        def a2(q2):
            LW = np.log(np.abs(gw * q2 / 4 + sv)) - lmu
            LZ = np.log(np.abs(gz * q2 / 4 + sv)) - lmu
            LT = np.log(np.abs(ty * q2 / 2 + sf)) - lmu
            LH = np.log(np.abs(3 * lam * q2 + ss)) - lmu
            LG = np.log(np.abs(lam * q2 + ss)) - lmu
            return C32 * R * R / 2160.0 * (-33.0 * (2 * LW + LZ) + 57.0 * LT - (LH + 3 * LG))
        out = out + a2(h2) - a2(0.0 * h2)
    if 'two_top' in extra:
        # leading two-loop top terms of the flat potential (O(g3^2 y_t^4) and O(y_t^6)), ESTIMATE
        mt2 = ty * h2 / 2
        Lt = np.log(mt2) - lmu
        out = out + C16 * C16 * (8 * g3 * g3 * mt2 * mt2 * (3 * Lt * Lt - 8 * Lt + 9)
                                 - 1.5 * ty * mt2 * mt2 * (3 * Lt * Lt - 16 * Lt + 23 + PI * PI / 3))
    return out


# ---------------------------------------------------------------- stationary points from V itself (own)
def extrema(Vf, lo, hi, n=20001):
    lg = np.linspace(math.log(lo), math.log(hi), n)
    v = Vf(np.exp(lg))
    d = np.diff(v)
    out = dict(h_min=None, h_bar=None, V_min=None, V_bar=None, kind=None)
    f1 = lambda q: float(Vf(np.array([math.exp(q)]))[0])
    if d[0] > 0:
        imin = 0; out['h_min'] = 0.0; out['V_min'] = 0.0
    else:
        k = np.where((d[:-1] < 0) & (d[1:] >= 0))[0]
        if len(k) == 0:
            out['kind'] = 'no minimum'
            return out
        imin = k[0] + 1
        r = minimize_scalar(f1, bounds=(lg[imin - 1], lg[imin + 1]), method='bounded', options=dict(xatol=1e-12))
        out['h_min'] = math.exp(r.x); out['V_min'] = float(r.fun)
    k = np.where((d[imin:-1] > 0) & (d[imin + 1:] <= 0))[0]
    if len(k) == 0:
        out['kind'] = 'no barrier'
        return out
    j = imin + k[0] + 1
    r = minimize_scalar(lambda q: -f1(q), bounds=(lg[j - 1], lg[j + 1]), method='bounded', options=dict(xatol=1e-12))
    out['h_bar'] = math.exp(r.x); out['V_bar'] = -float(r.fun); out['kind'] = 'barrier'
    return out


def Bst(H, P, kmu2=1.0, curved=True, extra=(), measure=False):
    st = extrema(lambda h: V(h, H, P, kmu2, curved, extra), 1e-2 * H, 0.2 * P.x * MR)
    if st['kind'] == 'no minimum':
        st['B'] = 0.0
    elif st['kind'] == 'no barrier':
        st['B'] = math.inf
    else:
        st['B'] = 8 * PI * PI * (st['V_bar'] - st['V_min']) / (3 * H ** 4)
        if measure and st['h_min'] > 0:
            st['B'] -= 3 * math.log(st['h_bar'] / st['h_min'])
    return st


def Hscan(P, kmu2=1.0, curved=True, Bc=180.0, extra=(), measure=False, lo=1e8, hi=3e11, n=61):
    Hs = np.exp(np.linspace(math.log(lo), math.log(hi), n))
    Bs = [Bst(H, P, kmu2, curved, extra, measure)['B'] for H in Hs]
    mono = all((Bs[i + 1] <= Bs[i] + 1e-9) or math.isinf(Bs[i]) for i in range(n - 1))
    ok = [i for i in range(n) if Bs[i] >= Bc]
    res = dict(monotonic=mono, flags=[])
    if not ok or max(ok) == n - 1:
        res['flags'].append('H_max outside the scan')
        res['H_max'] = None
    else:
        i = max(ok)
        f = lambda lh: min(Bst(math.exp(lh), P, kmu2, curved, extra, measure)['B'], 1e12) - Bc
        res['H_max'] = math.exp(brentq(f, math.log(Hs[i]), math.log(Hs[i + 1]), xtol=1e-11))
    okc = [i for i in range(n) if Bs[i] > 0]
    if not okc or max(okc) == n - 1:
        res['H_cl'] = None
    else:
        a, b = math.log(Hs[max(okc)]), math.log(Hs[max(okc) + 1])
        while b - a > 1e-9:
            m = 0.5 * (a + b)
            if Bst(math.exp(m), P, kmu2, curved, extra, measure)['B'] > 0:
                a = m
            else:
                b = m
        res['H_cl'] = math.exp(0.5 * (a + b))
    return res


def lambda_eff(P):
    Vf = lambda h: V(h, 0.0, P)
    lg = np.linspace(math.log(1e6), math.log(0.2 * P.x * MR), 8000)
    v = Vf(np.exp(lg))
    k = np.where((v[:-1] >= 0) & (v[1:] < 0))[0]
    if len(k) == 0:
        return None
    i = k[0]
    return math.exp(brentq(lambda q: float(Vf(np.array([math.exp(q)]))[0]), lg[i], lg[i + 1], xtol=1e-12))


def flat_top(P):
    st = extrema(lambda h: V(h, 0.0, P), 1e6, 0.2 * P.x * MR)
    return st['h_bar']


# ---------------------------------------------------------------- profiles of the frozen cases
def prof_case(match='two_x1', way='i', Mt=172.57, als=0.1180, thr=True, xi_override=None, Mh=125.20, dlam=0.0):
    m = XE[match]
    xi = xi_override if xi_override is not None else (m['xi_eff'] if thr else m['xi_tree'])
    if way == 'i':
        return Prof(m['x'], xi, lam_x=m['lam'], Mt=Mt, als=als)
    return Prof(m['x'], xi, lam_Mt=lam_obs(Mh, Mt) + dlam, Mt=Mt, als=als)


CASES = dict(
    central=dict(), V1=dict(way='ii', Mt=172.28), V2=dict(way='ii', Mt=172.86), V3=dict(way='ii', als=0.1171),
    V4=dict(way='ii', als=0.1189), V5=dict(way='ii'), V6=dict(match='one_x1'), V7=dict(match='b_x0.5'),
    V8=dict(match='b_x2'), V9=dict(thr=False), V10=dict(kmu2=0.25), V11=dict(kmu2=4.0), V12=dict(curved=False),
    V13=dict(Bc=150.0), V14=dict(Bc=210.0))

log('controls of the own finder')
st = extrema(lambda h: -0.5 * h ** 2 + 1.25 * h ** 4 - (2.0 / 3.0) * h ** 6, 1e-3, 3.0)
RES['C6_own'] = dict(st=st, dV=st['V_bar'] - st['V_min'])
log(f'  IH-C6 polynomial with the own finder: h_min {st["h_min"]:.12f}, h_bar {st["h_bar"]:.12f}, dV '
    f'{st["V_bar"] - st["V_min"]:.15f} (27/192 = {27 / 192:.15f})')
# D1's statement: the frozen refinement (plain central difference of dV/dln h, step 1e-4, brentq)
Vp = lambda l: -0.5 * math.exp(2 * l) + 1.25 * math.exp(4 * l) - (2.0 / 3.0) * math.exp(6 * l)
Dp = lambda l: (Vp(l + 1e-4) - Vp(l - 1e-4)) / 2e-4
r_min = math.exp(brentq(Dp, math.log(0.45), math.log(0.55), xtol=1e-14))
r_bar = math.exp(brentq(Dp, math.log(0.9), math.log(1.1), xtol=1e-14))
RES['D1_frozen_finder'] = dict(h_min=r_min, h_bar=r_bar)
log(f'  frozen refinement (plain central difference): h_min {r_min:.12f}, h_bar {r_bar:.12f} (D1 says 0.4999999961, '
    f'0.9999999811)')
save()

RES['cases'] = {}
for name, spec in CASES.items():
    sp = dict(match='two_x1', way='i', Mt=172.57, als=0.1180, thr=True, kmu2=1.0, curved=True, Bc=180.0)
    sp.update(spec)
    P = prof_case(sp['match'], sp['way'], sp['Mt'], sp['als'], sp['thr'])
    sc = Hscan(P, sp['kmu2'], sp['curved'], sp['Bc'])
    k1 = Bst(H_K1, P, sp['kmu2'], sp['curved'])
    hm = Bst(sc['H_max'], P, sp['kmu2'], sp['curved']) if sc['H_max'] else None
    ih = SMJ['cases'][name]
    ent = dict(spec=sp, lam_Mt=P.lam_Mt, lam_x=P.lam_x, Mh=P.Mh, xi_x=P.xi_x,
               xi_1e10=float(P.c(math.log(1e10))[5]), Lambda_I=P.lambda_I(), Lambda_eff=lambda_eff(P),
               H_max=sc['H_max'], H_cl=sc['H_cl'], monotonic=sc['monotonic'], flags=sc['flags'], at_H_K1=k1,
               at_H_max=hm, ih=dict(H_max=ih['H_max'], H_cl=ih['H_cl'], Lambda_I=ih['Lambda_I'],
                                    Lambda_eff=ih['Lambda_eff'], xi_1e10=ih['xi_1e10'], lam_Mt=ih['lam_Mt']))
    ent['rel_H_max'] = ent['H_max'] / ih['H_max'] - 1 if ent['H_max'] else None
    ent['rel_H_cl'] = ent['H_cl'] / ih['H_cl'] - 1 if ent['H_cl'] else None
    ent['pass_K1'] = bool(ent['H_max'] is not None and ent['H_max'] >= H_K1)
    RES['cases'][name] = ent
    log(f'{name:8s}: M_h {P.Mh:.4f}, lam(M_t) {P.lam_Mt:.10f} (IH {ih["lam_Mt"]:.10f}), xi(1e10) '
        f'{ent["xi_1e10"]:+.7f} (IH {ih["xi_1e10"]:+.7f}); Lambda_I {ent["Lambda_I"]:.6e} (IH {ih["Lambda_I"]:.6e}); '
        f'Lambda_eff {ent["Lambda_eff"]:.6e} (IH {ih["Lambda_eff"]:.6e}); H_max {ent["H_max"]:.7e} (IH '
        f'{ih["H_max"]:.7e}, rel {ent["rel_H_max"]:+.1e}); H_cl {ent["H_cl"]:.7e} (IH {ih["H_cl"]:.7e}, rel '
        f'{ent["rel_H_cl"]:+.1e}); B(H_K1) {k1["B"]:.5g} ({k1["kind"]}); pass {ent["pass_K1"]}; mono {sc["monotonic"]}')
    if hm:
        log(f'          at H_max: h_min {hm["h_min"]:.6e} ({hm["h_min"] / sc["H_max"]:.3f} H), h_bar {hm["h_bar"]:.6e} '
            f'({hm["h_bar"] / sc["H_max"]:.3f} H), B {hm["B"]:.4f}')
    save()

names = ['central'] + [f'V{i}' for i in range(1, 15)]
passes = {n: RES['cases'][n]['pass_K1'] for n in names}
lab = 'IH-SAFE' if all(passes.values()) else ('IH-VIOLATED' if not any(passes.values()) else 'IH-MARGINAL')
RES['label_own'] = lab
RES['passes_own'] = passes
log(f'label from the own numbers: {lab}; passing: {[n for n in names if passes[n]]}')

# ---------------------------------------------------------------- B(H) near H_max, central
Pc = prof_case()
rows = []
for H in (2.5119e9, 2.8184e9, 3.0e9, 3.1e9, 3.147885e9, 3.2e9, 3.25e9, 3.2689e9, 3.1623e9):
    s = Bst(H, Pc)
    rows.append(dict(H=H, B=s['B'], h_min=s['h_min'], h_bar=s['h_bar'], kind=s['kind']))
    log(f'  central B({H:.6e}) = {s["B"]:.4f} ({s["kind"]}; h_min {s["h_min"]}, h_bar {s["h_bar"]})')
RES['B_near_Hmax'] = rows
save()

# ---------------------------------------------------------------- Part D (own)
xe = XE['two_x1']
lamMt_c = Pc.lam_Mt


def B_K1_xi(xi):
    P = Prof(1.0, xi, lam_Mt=lamMt_c)
    return min(Bst(H_K1, P)['B'], 1e6)


g_lo = B_K1_xi(xe['xi_eff']) - 180
g_hi = B_K1_xi(0.3) - 180
xr = brentq(lambda z: B_K1_xi(z) - 180, xe['xi_eff'], 0.3, xtol=1e-9) if (g_lo < 0 < g_hi) else None
D = dict(H_K1_over_Hmax=H_K1 / RES['cases']['central']['H_max'],
         m_phi_over_Hmax=M_PHI / RES['cases']['central']['H_max'], xi_req=xr,
         xi_d_req=(xr + xe['K2B'] / 6 - xe['delta_thr']) if xr is not None else None,
         xi_D5_req=((1 / 6 + xe['delta_thr'] - xr) / xe['K2B']) if xr is not None else None, ih=SMJ['D'])
log(f'Part D: H_K1/H_max {D["H_K1_over_Hmax"]:.6f}, m_phi/H_max {D["m_phi_over_Hmax"]:.6f}; xi_req {xr} (IH '
    f'{SMJ["D"]["xi_req"]}); xi_d,req {D["xi_d_req"]}, xi_D5,req {D["xi_D5_req"]}')


def Hmax_Mt(Mt):
    P = prof_case(way='ii', Mt=Mt)
    return Hscan(P, lo=1e8, hi=1e11, n=41)['H_max']


mtr = brentq(lambda Mt: math.log(Hmax_Mt(Mt) / H_K1), 172.0, 172.57, xtol=1e-5)
D['Mt_req'] = mtr
log(f'Part D: M_t,req {mtr:.5f} GeV (IH {SMJ["D"]["Mt_req"]:.5f})')
RES['D'] = D
save()

# ---------------------------------------------------------------- sizing runs (not label inputs)
SZ = {}


def run(tag, P, **kw):
    sc = Hscan(P, **kw)
    k1 = Bst(H_K1, P, kw.get('kmu2', 1.0), kw.get('curved', True), kw.get('extra', ()), kw.get('measure', False))
    SZ[tag] = dict(H_max=sc['H_max'], H_cl=sc['H_cl'], Mh=P.Mh, lam_x=P.lam_x, xi_x=P.xi_x, Lambda_I=P.lambda_I(),
                   B_K1=k1['B'], kind_K1=k1['kind'],
                   ratio=(sc['H_max'] / H_K1 if sc['H_max'] else None))
    fe = lambda v, f: 'None' if v is None else format(v, f)
    log(f'  {tag:44s}: M_h {P.Mh:.3f}, xi(x m_R) {P.xi_x:+.5f}, Lambda_I {fe(SZ[tag]["Lambda_I"], ".4e")}; H_max '
        f'{fe(sc["H_max"], ".5e")} (/H_K1 {fe(SZ[tag]["ratio"], ".4f")}), H_cl {fe(sc["H_cl"], ".5e")}; B(H_K1) '
        f'{k1["B"]:.4g} {sc["flags"]}')
    save()


log('sizing: way (i), benchmark lambda(m_R) fixed, M_t / alpha_s varied')
for Mt in (172.28, 172.86):
    run(f'way i, M_t {Mt}', prof_case(Mt=Mt))
for als in (0.1171, 0.1189):
    run(f'way i, alpha_s {als}', prof_case(als=als))
log('sizing: way (ii), M_h +- 0.11 GeV and lambda(M_t) theory +- 0.0003')
for Mh in (125.09, 125.31):
    run(f'way ii, M_h {Mh}', prof_case(way='ii', Mh=Mh))
for dl in (-0.0003, 0.0003):
    run(f'way ii, lambda(M_t) {dl:+.4f}', prof_case(way='ii', dlam=dl))
log('sizing: the potential and the criterion (central inputs)')
run('central + a2 (R^2 ln M^2) remainders', Pc, extra=('a2',))
run('central + two-loop top terms (ESTIMATE)', Pc, extra=('two_top',))
run('central, h^3 measure in B', Pc, measure=True)
log('sizing: H_max against xi(m_R), central SM profile')
for xi in (-0.087, -0.0659, -0.055, -0.0456, -0.0329, -0.02, -0.01, -0.005, -0.0024, 0.0):
    run(f'central profile, xi(m_R) {xi:+.4f}', Prof(1.0, xi, lam_Mt=lamMt_c))
log('sizing: H_max against M_h (way ii, central M_t, alpha_s)')
for Mh in (124.8, 125.0, 125.1, 125.3, 125.5, 125.9):
    run(f'way ii, M_h {Mh}', prof_case(way='ii', Mh=Mh))
log('sizing: the record\'s other matchings (one loop at 0.5 and 2 m_R, two loops (a) at 0.5 and 2 m_R)')
XIX = jload(IHW / 'out' / 'ih_xi.json')['x']
LDB = jload(NOTES / 'light_direction_ld_2026-11-23' / 'working' / 'out' / 'ld_bv_r1.json')
for r in LDB['scales']:
    x = float(r['x'])
    if x not in (0.5, 2.0):
        continue
    for lp in ('one', 'two'):
        o = r[lp]
        xi_t = (1 - o['K_eff'] / (2 * o['B_eff'])) / 6
        dthr = XIX[f'{x:g}']['delta_thr']
        run(f'{lp}-loop matching at x = {x} (xi {xi_t + dthr:+.4f})', Prof(x, xi_t + dthr, lam_x=o['lam']))
log('sizing: after inflation, the flat-space barrier top against h_min')
for nm in ('central', 'V1', 'V4', 'V5'):
    sp = dict(match='two_x1', way='i', Mt=172.57, als=0.1180, thr=True)
    sp.update({k: v for k, v in CASES[nm].items() if k in sp})
    P = prof_case(sp['match'], sp['way'], sp['Mt'], sp['als'], sp['thr'])
    top = flat_top(P)
    hm = RES['cases'][nm]['at_H_max']
    k1 = RES['cases'][nm]['at_H_K1']
    SZ[f'flat top {nm}'] = dict(h_top=top, h_min_at_Hmax=hm['h_min'], h_bar_at_Hmax=hm['h_bar'],
                                h_min_at_HK1=k1.get('h_min'))
    log(f'  {nm}: flat (R = 0) barrier top {top:.4e} GeV; at H_max h_min {hm["h_min"]:.4e}, h_bar {hm["h_bar"]:.4e}; '
        f'at H_K1 h_min {k1.get("h_min")}')
RES['sizing'] = SZ
RES['sec'] = round(time.time() - t00, 1)
save()
log('done')
