"""Scoping SMR (PROTOCOL_SMR.txt): SM running along the light Higgs direction at D5, case A (xi_t = 0, xi_d = 1/6).

Usage:  py -3.11 -B smr.py --selftest [part]   controls only (part in sm, x1, xi; default sm); writes smr_selftest_<part>.json
        py -3.11 -B smr.py                     the scored run: workers xi, x1, x2, sm in parallel; merged log
                                               smr_run1_output.txt, numbers smr_output.json, verdict scored by score()
        py -3.11 -B smr.py --worker NAME       one worker (internal)
Read-only imports: Check IH's ih_common / ih_sm_lib / ih_x, Check LD's ld_x, Check VC's vc_common (and through them the
record's engines). G caches are read from ./cache (copies of HSL's cache files). Writes only into this folder.
No results are written into this file.
"""
import hashlib
import json
import math
import os
import pathlib
import subprocess
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parent
IHW = NOTES / 'inflation_higgs_ih_2026-11-24' / 'working'
IHRW = NOTES / 'inflation_ri_ihr_2026-11-24' / 'working'
LDW = NOTES / 'light_direction_ld_2026-11-23' / 'working'
VCW = NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'
CACHE = HERE / 'cache'
MARK = b'---- END OF FROZEN PREFIX ----'
FROZEN_PREFIX = 'e7b72b657925ebff25cfe7fc96dd0224f91d642dc2f09b16541c5a9346ca0890'   # set at the freeze (sha256 of PROTOCOL_SMR.txt's bytes before the marker)
if FROZEN_PREFIX is not None:
    _b = (HERE / 'PROTOCOL_SMR.txt').read_bytes()
    assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == FROZEN_PREFIX, 'PROTOCOL_SMR prefix changed'

# ------------------------------------------------------------------------------------------------ constants (PROTOCOL s.2)
PI = math.pi
MP = 2.435e18                 # reduced Planck mass, GeV
A_S = 2.1e-9
R_BOUND = 0.036
U_CRIT = 180.0                # B >= 3N, N = 60 (Check IH); Gaussian analogue u = h^2/(2 sigma^2) >= 180
HSTAR = (0.28, 0.35, 0.38, 0.42, 0.46, 0.5, 0.7, 1.0)    # H_* (CMB-scale Hubble rate) in m_R
H_X_EXTRA = (0.2,)
H_END_FRAC = 0.5              # plateau model: H_end = H_* / 2
M_PHI_FAC = 2.0               # plateau model: m_phi = 2 H_* (record: DISPOSITIONS_VC F1)
G_STAR = 106.75               # radiation below m_R
T_SP_MR = 0.335               # D5 branch lost above (Check VC)
T_MAX_LEPTO = 1.1e12          # K1's recorded T_max bound (Check VC)
K1_MPHI, K1_TRH, K1_BR = 1.3494e10, 5.617e8, 2.18e-2
XI_CONF = 1.0 / 6.0
N_MAX_LANGEVIN = 1500.0
N_WALK = 1000
SEED = 20261202
T0 = time.time()


def log(m):
    print(f'[{time.time() - T0:7.1f} s] {m}', flush=True)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def jclean(o):
    import numpy as np
    if isinstance(o, dict):
        return {str(k): jclean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jclean(v) for v in o]
    if isinstance(o, np.ndarray):
        return jclean(o.tolist())
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        o = float(o)
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


def jdump(fn, obj):
    (HERE / fn).write_text(json.dumps(jclean(obj), indent=1), encoding='utf-8', newline='\n')


def r_of(H_GeV):
    return 2 * H_GeV ** 2 / (PI ** 2 * MP ** 2 * A_S)


# ================================================================================================ SM side (no engine)
def sm_setup():
    global np, SL, IC, brentq, solve_ivp, CubicSpline, quad
    sys.path.insert(0, str(IHW))
    import numpy as np
    from scipy.optimize import brentq
    from scipy.integrate import solve_ivp, quad
    from scipy.interpolate import CubicSpline
    import ih_common as IC
    import ih_sm_lib as SL
    return SL.MR


def matchings():
    """the matchings of Q1: RI k = 1/2, 1, 2 (Check LD's F blocks, IH-R's delta_thr), IH's fixed-order two-loop x = 1,
    and the measured M_h = 125.25 GeV (way ii at x = 1, IH's x = 1 threshold)."""
    xe = IC.load(IHW / 'out' / 'ih_xi.json')['xi_eff']['two_x1']
    ihr = IC.load(IHRW / 'out' / 'ihr_xi.json')['k']
    M = {}
    for k, nm in ((1.0, 'RI_k1'), (0.5, 'RI_k0.5'), (2.0, 'RI_k2')):
        F = IC.load(LDW / 'out' / f'ld_ri_k{k:g}.json')['F']
        M[nm] = dict(x=math.exp(float(F['tau'])), lam=float(F['lam']), Mh=float(F['Mh']), way='i',
                     d_vf=float(ihr[f'{k:g}']['delta_thr']), xi_record=float(ihr[f'{k:g}']['xi_eff']))
    M['IH_fixed'] = dict(x=1.0, lam=float(xe['lam']), Mh=float(xe['Mh']), way='i', d_vf=float(xe['delta_thr']),
                         xi_record=float(xe['xi_eff']))
    M['Mh_125.25'] = dict(x=1.0, lam=None, Mh=125.25, way='ii', d_vf=float(xe['delta_thr']), xi_record=None)
    return M


def profile(m, xi):
    if m['way'] == 'i':
        return SL.Profile(m['x'], xi, 'i', lam_x=m['lam'])
    return SL.Profile(m['x'], xi, 'ii', Mh=m['Mh'])


def flat_barrier(prof):
    Vf = lambda h: SL.V(h, 0.0, prof)
    st = SL.stationary(Vf, 1e3, 0.2 * prof.mu1)
    return dict(h_bar=st['h_bar'], V_bar=st['V_bar'], kind=st['kind'],
                V_bar_quarter=(st['V_bar'] ** 0.25 if st['V_bar'] and st['V_bar'] > 0 else None))


# ---- thermal functions (own splines; VC's definitions)
def _jb(y):
    f = lambda u: u * u * math.log1p(-math.exp(-math.sqrt(u * u + y))) if u * u + y > 0 else 0.0
    return quad(f, 0, 60, limit=400, epsabs=1e-13, epsrel=1e-12)[0]


def _jf(y):
    f = lambda u: u * u * math.log1p(math.exp(-math.sqrt(u * u + y)))
    return quad(f, 0, 60, limit=400, epsabs=1e-13, epsrel=1e-12)[0]


_JS = {}


def jsplines():
    if not _JS:
        Y = np.concatenate([np.linspace(0, 1, 201) ** 2, 1 + np.linspace(0, 1, 400)[1:] ** 2 * 899])
        _JS['B'] = CubicSpline(Y, [_jb(y) for y in Y]); _JS['F'] = CubicSpline(Y, [_jf(y) for y in Y])
    return _JS


def JB(y):
    y = np.clip(np.asarray(y, float), 0.0, None)
    return np.where(y < 900, _JS['B'](np.minimum(y, 900)), 0.0)


def JF(y):
    y = np.clip(np.asarray(y, float), 0.0, None)
    return np.where(y < 900, _JS['F'](np.minimum(y, 900)), 0.0)


class PostV:
    """V(h; R, T) along the light doublet below the matching scale: Check IH's curved-space one-loop potential with general
    R (tree (1/2) xi R h^2 + (1/4) lambda h^4 + V1(h^2, R) - V1(0, R)), plus the one-loop thermal potential of W, Z, t,
    h, G (no daisy), mu^2 = h^2 + R + T^2 clamped to [M_t^2, mu_m^2] (the clamp is logged)."""

    def __init__(self, prof):
        self.p = prof; self.clamped = 0

    def c_at(self, mu2):
        t = 0.5 * np.log(mu2)
        tc = np.clip(t, self.p.t0, self.p.t1)
        if np.any(t > self.p.t1 + 1e-9):
            self.clamped += 1
        return self.p.at(tc)

    def __call__(self, h, R, T):
        h = np.asarray(h, float); h2 = h * h
        mu2 = h2 + R + T * T
        c = self.c_at(mu2)
        tree = 0.5 * c['xi'] * R * h2 + 0.25 * c['lam'] * h2 * h2
        v = tree + SL.v1(h2, R, mu2, c, True) - SL.v1(0.0 * h2, R, mu2, c, True)
        if T > 0:
            v = v + self.vt(h2, T, c) - self.vt(0.0 * h2, T, c)
        return v

    def vt(self, h2, T, c):
        T2 = T * T
        mW = c['g2s'] / 4 * h2; mZ = (c['g2s'] + c['gps']) / 4 * h2; mt = c['yt2'] / 2 * h2
        mh = np.maximum(3 * c['lam'] * h2, 0.0); mg = np.maximum(c['lam'] * h2, 0.0)
        return T2 * T2 / (2 * PI * PI) * (6 * JB(mW / T2) + 3 * JB(mZ / T2) + JB(mh / T2) + 3 * JB(mg / T2)
                                           - 12 * JF(mt / T2))

    def dV(self, h, R, T):
        d = 1e-5 * abs(h) + 1e-3
        v = self(np.array([h + d, h - d]), R, T)
        return float((v[0] - v[1]) / (2 * d))


def reheating(H_end, T_RH):
    """matter-dominated reheating from H_end with constant Gamma (T_RH defined by Gamma = H at T_RH): rho_R(N) and T(N)."""
    Gam = math.sqrt(PI ** 2 * G_STAR / 90) * T_RH ** 2 / MP

    def T_of(N):
        rho = 0.4 * (Gam / H_end) * 3 * MP ** 2 * H_end ** 2 * (math.exp(-1.5 * N) - math.exp(-4 * N))
        return (30 * max(rho, 0.0) / (PI ** 2 * G_STAR)) ** 0.25
    Nmax = 0.4 * math.log(8.0 / 3.0)
    return dict(Gamma=Gam, T_of=T_of, N_Tmax=Nmax, T_max=T_of(Nmax))


def trh_for_tmax(H_end, Tmax):
    t1 = reheating(H_end, 1e9)['T_max']
    return 1e9 * (Tmax / t1) ** 2          # T_max ~ T_RH^(1/2)


def run_post(PV, H_end, xi_A, h0, T_RH, fl, osc=None, N_cap=12.0):
    """homogeneous light Higgs after inflation (PROTOCOL s.3.3): returns 'safe', 'fell' or 'undecided' and a trace."""
    nu = math.sqrt(max(9 / 4 - 12 * xi_A, 0.0))
    y = [h0, -(1.5 - nu) * h0]
    rh = reheating(H_end, T_RH)
    T_of = rh['T_of']
    h_fall = 0.6 * PV.p.mu1

    def Rof(N):
        H = H_end * math.exp(-1.5 * N)
        if osc is not None and N <= osc['N_osc']:
            t = (2.0 / (3.0 * H_end)) * (math.exp(1.5 * N) - 1.0)
            return 3 * H * H * (1 + 3 * math.cos(2 * osc['m_phi'] * t)), H
        return 3 * H * H, H

    def rhs(N, z):
        R, H = Rof(N)
        return [z[1], -1.5 * z[1] - PV.dV(z[0], R, T_of(N)) / (H * H)]
    N = 0.0; status = 'undecided'; trace = []; hmax = abs(h0)
    while N < N_cap:
        N1 = N + 0.25
        sol = solve_ivp(rhs, (N, N1), y, method='DOP853', rtol=1e-8, atol=1e-6 * max(abs(y[0]), 1.0), dense_output=True)
        ts = np.linspace(N, N1, 41); hs = sol.sol(ts)[0]
        hmax = max(hmax, float(np.max(np.abs(hs))))
        y = list(sol.y[:, -1]); N = N1
        if hmax > h_fall or not np.all(np.isfinite(hs)):
            status = 'fell'; break
        R, H = Rof(N); T = T_of(N)
        E = 0.5 * (H * y[1]) ** 2 + float(PV(np.array([y[0]]), R, T)[0])
        trace.append((N, H, T, y[0], E))
        if abs(y[0]) < fl['h_bar'] and E < fl['V_bar'] and (osc is None or N > osc['N_osc']):
            status = 'safe'; break
    return dict(status=status, N_end=N, h_end=y[0], hmax=hmax, trace=trace[-3:])


def h_crit(PV, H_end, xi_A, T_RH, fl, osc=None, lo=1e9, iters=12):
    hi = 0.5 * PV.p.mu1
    r_hi = run_post(PV, H_end, xi_A, hi, T_RH, fl, osc)
    if r_hi['status'] == 'safe':
        return dict(h_crit=hi, bound='>= (EFT edge 0.5 mu_m)', runs=1)
    r_lo = run_post(PV, H_end, xi_A, lo, T_RH, fl, osc)
    if r_lo['status'] != 'safe':
        return dict(h_crit=lo, bound='<= 1e9 GeV', lo_status=r_lo['status'], runs=2)
    a, b = math.log(lo), math.log(hi); n = 2
    for _ in range(iters):
        m = 0.5 * (a + b); n += 1
        if run_post(PV, H_end, xi_A, math.exp(m), T_RH, fl, osc)['status'] == 'safe':
            a = m
        else:
            b = m
    return dict(h_crit=math.exp(0.5 * (a + b)), bound='bisection', ln_width=b - a, runs=n)


def floquet(xi, H_end, m_phi, ks=(0.0, 1.0, 2.0, 3.0, 4.0, 6.0), N1=2.5):
    """linear modes with oscillating R = 3H^2 (1 + 3 cos 2 m_phi t) against averaged R = 3 H^2, N in [0, N1]; k in units
    of a_end H_end. Ratio of max |h| over N in [N1 - 0.5, N1]."""
    out = []
    for k in ks:
        res = {}
        for tag in ('avg', 'osc'):
            def rhs(N, z, tag=tag):
                H = H_end * math.exp(-1.5 * N)
                f = 1.0
                if tag == 'osc':
                    t = (2.0 / (3.0 * H_end)) * (math.exp(1.5 * N) - 1.0)
                    f = 1 + 3 * math.cos(2 * m_phi * t)
                return [z[1], -1.5 * z[1] - (k * k * math.exp(N) + 3 * xi * f) * z[0]]
            s = solve_ivp(rhs, (0, N1), [1.0, 0.0], method='DOP853', rtol=1e-9, atol=1e-12, dense_output=True)
            ts = np.linspace(N1 - 0.5, N1, 400)
            res[tag] = float(np.max(np.abs(s.sol(ts)[0])))
        out.append(dict(k=k, amp_avg=res['avg'], amp_osc=res['osc'], ratio=res['osc'] / res['avg']))
    return out


def worker_sm(selftest=False):
    MR = sm_setup()
    jsplines()
    out = dict(MR=MR, controls={})
    # ---- controls C1-C3
    xe = IC.load(IHW / 'out' / 'ih_xi.json')['xi_eff']['two_x1']
    ihsm = IC.load(IHW / 'out' / 'ih_sm.json')['cases']['central']
    p = SL.Profile(1.0, xe['xi_eff'], 'i', lam_x=xe['lam'])
    sc = SL.H_scan(p, 1.0, True, 180)
    c1 = dict(H_max=sc['H_max'], target=ihsm['H_max'], rel=abs(sc['H_max'] / ihsm['H_max'] - 1))
    c1['PASS'] = bool(c1['rel'] <= 1e-6)
    LI, LE = p.lambda_I(), SL.lambda_eff_turnover(p)
    fb = flat_barrier(p)
    c3 = dict(Lambda_I=LI, Lambda_I_rec=ihsm['Lambda_I'], Lambda_eff=LE, Lambda_eff_rec=ihsm['Lambda_eff'],
              h_bar_flat=fb['h_bar'], h_bar_rec=1.32e11)
    c3['PASS'] = bool(abs(LI / ihsm['Lambda_I'] - 1) <= 1e-8 and abs(LE / ihsm['Lambda_eff'] - 1) <= 1e-8
                      and abs(fb['h_bar'] / 1.32e11 - 1) <= 0.02)
    ihr = IC.load(IHRW / 'out' / 'ihr_sm.json')['k']['1']
    ihrx = IC.load(IHRW / 'out' / 'ihr_xi.json')['k']['1']
    F = IC.load(LDW / 'out' / 'ld_ri_k1.json')['F']
    p2 = SL.Profile(math.exp(float(F['tau'])), ihrx['xi_eff'], 'i', lam_x=float(F['lam']))
    s2 = SL.H_scan(p2, 1.0, True, 180)
    c2 = dict(H_max=s2['H_max'], target=ihr['H_max'], rel=abs(s2['H_max'] / ihr['H_max'] - 1),
              h_bar_flat=flat_barrier(p2)['h_bar'], h_bar_rec=5.93e11)
    c2['PASS'] = bool(c2['rel'] <= 1e-6 and abs(c2['h_bar_flat'] / 5.93e11 - 1) <= 0.02)
    out['controls'] = dict(C1=c1, C2=c2, C3=c3)
    log(f'SM controls: C1 H_max {c1["H_max"]:.7e} vs {c1["target"]:.7e} PASS {c1["PASS"]}; C2 RI k=1 H_max '
        f'{c2["H_max"]:.7e} vs {c2["target"]:.7e}, flat top {c2["h_bar_flat"]:.3e} PASS {c2["PASS"]}; C3 Lambda_I '
        f'{LI:.4e} Lambda_eff {LE:.4e} flat top {fb["h_bar"]:.4e} PASS {c3["PASS"]}')
    # thermal control: JB(0) = -pi^4/45, JF(0) = 7 pi^4/360
    c4 = dict(JB0=float(JB(0.0)), JF0=float(JF(0.0)), PASS=bool(abs(JB(0.0) + PI ** 4 / 45) < 1e-8
                                                               and abs(JF(0.0) - 7 * PI ** 4 / 360) < 1e-8))
    out['controls']['C4'] = c4
    log(f'SM control C4 thermal J(0): {c4}')
    if selftest:
        jdump('smr_selftest_sm.json', out)
        return out
    jdump('smr_part_sm.json', out)

    # ---- Q1: flat-space basin per matching
    M = matchings()
    out['matchings'] = M
    Q1 = {}
    for nm, m in M.items():
        pr = profile(m, XI_CONF)
        fb = flat_barrier(pr)
        Q1[nm] = dict(Mh=pr.Mh, lam_x=pr.lam_x, mu_m=pr.mu1, Lambda_I=pr.lambda_I(),
                      Lambda_eff=SL.lambda_eff_turnover(pr), **fb)
        log(f'Q1 {nm}: M_h {pr.Mh:.3f}, mu_m {pr.mu1:.3e}, lambda(mu_m) {pr.lam_x:+.6f}; Lambda_I {Q1[nm]["Lambda_I"]:.3e}, '
            f'Lambda_eff {Q1[nm]["Lambda_eff"]:.3e}; flat barrier h_bar {fb["h_bar"]:.3e} GeV ({fb["h_bar"] / MR:.2e} m_R), '
            f'V_bar^1/4 {fb["V_bar_quarter"]:.3e} GeV')
    out['Q1'] = Q1
    jdump('smr_part_sm.json', out)

    # ---- wait for the xi worker (scalar triplet threshold)
    fx = HERE / 'smr_part_xi.json'; tw = time.time()
    while not fx.exists() and time.time() - tw < 3600:
        time.sleep(15)
    d_s = 0.0; xi_src = 'missing: delta_s = 0'
    if fx.exists():
        X = json.loads(fx.read_text(encoding='utf-8'))
        if X.get('delta_s_caseA') is not None:
            d_s = float(X['delta_s_caseA']); xi_src = 'xi worker (x = 1, IH point)'
    out['delta_s_caseA'] = d_s; out['delta_s_src'] = xi_src
    log(f'scalar triplet threshold delta_s (case A) = {d_s:+.6e} ({xi_src}) after {time.time() - tw:.0f} s wait')

    # ---- Q2 (EFT): xi_eff and H_max per matching
    Q2 = {}
    H_K1 = K1_MPHI / 2
    for nm, m in M.items():
        xiA = XI_CONF + m['d_vf'] + d_s
        pr = profile(m, xiA)
        H_EFT = 0.95 * pr.mu1 * math.sqrt(0.96 / 12)
        scn = SL.H_scan(pr, 1.0, True, U_CRIT, grid=(1e7, H_EFT, 61))
        bE = SL.B_of(H_EFT, pr); bK = SL.B_of(H_K1, pr); b3 = SL.B_of(3e11, pr)
        Q2[nm] = dict(xi_A=xiA, d_vf=m['d_vf'], d_s=d_s, xi_record=m['xi_record'], H_EFT=H_EFT, H_EFT_mR=H_EFT / MR,
                      H_max=scn['H_max'], flags=scn['flags'], monotonic=scn['monotonic'],
                      safe_to_EFT=bool('H_max above grid' in scn['flags']), B_at_HEFT=bE['B'], kind_HEFT=bE['kind'],
                      hbar_HEFT=bE['h_bar'], B_HK1=bK['B'], kind_HK1=bK['kind'], B_3e11=b3['B'],
                      xi_1e10=float(pr.at(math.log(1e10))['xi']))
        log(f'Q2 EFT {nm}: xi_A {xiA:+.5f} (d_vf {m["d_vf"]:+.5f}, d_s {d_s:+.2e}); H_EFT {H_EFT:.3e} GeV '
            f'({H_EFT / MR:.3f} m_R); H_max {scn["H_max"]} flags {scn["flags"]}; B(H_EFT) {bE["B"]:.4g} ({bE["kind"]}); '
            f'K1 reading: B(H_K1) {bK["B"]:.4g} ({bK["kind"]}), B(3e11) {b3["B"]:.4g}')
    out['Q2_EFT'] = Q2
    jdump('smr_part_sm.json', out)

    # ---- Q3: residue, reheating window, post-inflation homogeneous evolution
    Q3 = dict(rows=[], floquet=None, residue=None, osc_reading=None)
    xc = Q2['RI_k1']['xi_A']
    nu = math.sqrt(9 / 4 - 12 * xc)
    Q3['residue'] = dict(nu=nu, decay_rate=1.5 - nu, factor_60=math.exp(-(1.5 - nu) * 60),
                         factor_10=math.exp(-(1.5 - nu) * 10), factor_1=math.exp(-(1.5 - nu) * 1),
                         hsl_residue_GeV=[0.02 * MR, 0.21 * MR])
    log(f'Q3 residue: nu {nu:.4f}, decay a^-{1.5 - nu:.4f}; HSL residue 0.02-0.21 m_R x {Q3["residue"]["factor_60"]:.2e} '
        f'after 60 e-folds; x {Q3["residue"]["factor_1"]:.3f} after 1')
    plan = [(nm, hs) for hs in HSTAR for nm in ('RI_k1',)]
    plan += [(nm, hs) for nm in ('RI_k0.5', 'RI_k2', 'IH_fixed', 'Mh_125.25') for hs in (0.35, 0.42)]
    profs = {}
    for nm, hs in plan:
        m = M[nm]; xiA = Q2[nm]['xi_A']
        if nm not in profs:
            profs[nm] = (profile(m, xiA), Q1[nm])
        pr, fl = profs[nm]
        PV = PostV(pr)
        Hs = hs * MR; He = H_END_FRAC * Hs; mphi = M_PHI_FAC * Hs
        xi_end = float(pr.at(min(0.5 * math.log(12 * He * He), pr.t1))['xi'])
        sig = math.sqrt(3 * He ** 4 / (8 * PI ** 2 * 12 * xi_end * He * He))
        trh_sp = trh_for_tmax(He, T_SP_MR * MR); trh_lep = trh_for_tmax(He, T_MAX_LEPTO)
        trh_hi = min(trh_sp, trh_lep)
        trh_yield = K1_TRH * K1_BR * (mphi / K1_MPHI)
        row = dict(matching=nm, H_star=hs, H_star_GeV=Hs, r=r_of(Hs), H_end=He, m_phi=mphi, xi_end=xi_end,
                   sigma_end=sig, sigma_end_over_H=sig / He, h_19sigma=math.sqrt(2 * U_CRIT) * sig,
                   EFT_edge=0.5 * pr.mu1, TRH_max_sp=trh_sp, TRH_max_lepto=trh_lep, TRH_used=trh_hi,
                   Tmax_used=reheating(He, trh_hi)['T_max'], TRH_min_yield_BR1=trh_yield,
                   Tmax_at_yield=reheating(He, trh_yield)['T_max'], lepto_window=bool(trh_yield <= trh_lep))
        hc = h_crit(PV, He, xi_end, trh_hi, fl)
        row['hc_hi'] = hc; row['u_hi'] = (hc['h_crit'] / sig) ** 2 / 2
        row['pass_higgs'] = bool(row['u_hi'] >= U_CRIT)
        if nm == 'RI_k1':
            hc2 = h_crit(PV, He, xi_end, K1_TRH, fl)
            row['hc_K1TRH'] = hc2; row['u_K1TRH'] = (hc2['h_crit'] / sig) ** 2 / 2
        row['clamped_evals'] = PV.clamped
        Q3['rows'].append(row)
        log(f'Q3 {nm} H_* {hs} m_R ({Hs:.3e} GeV, r {row["r"]:.2e}): H_end {He:.3e}, xi(H_end) {xi_end:+.4f}, sigma_end '
            f'{sig:.3e} ({sig / He:.3f} H_end); h_crit {hc["h_crit"]:.3e} ({hc["bound"]}) -> u {row["u_hi"]:.3g} '
            f'(need {U_CRIT:.0f}): {"PASS" if row["pass_higgs"] else "FAIL"}; T_RH used {trh_hi:.3e} (T_max '
            f'{row["Tmax_used"]:.3e}); T_RH max (T_sp) {trh_sp:.3e}, (1.1e12) {trh_lep:.3e}; T_RH min (yield, BR=1) '
            f'{trh_yield:.3e} -> T_max {row["Tmax_at_yield"]:.3e}: lepto window {row["lepto_window"]}'
            + (f'; at K1 T_RH: h_crit {row["hc_K1TRH"]["h_crit"]:.3e}, u {row["u_K1TRH"]:.3g}' if nm == 'RI_k1' else '')
            + (f'; clamped {PV.clamped}' if PV.clamped else ''))
        jdump('smr_part_sm.json', dict(out, Q3=Q3))
    # oscillating-R readings at the central matching, H_* = 0.38
    pr, fl = profs['RI_k1']
    Hs = 0.38 * MR; He = H_END_FRAC * Hs; mphi = M_PHI_FAC * Hs
    Q3['floquet'] = dict(H_star=0.38, rows=floquet(Q2['RI_k1']['xi_A'], He, mphi))
    log('Q3 Floquet (osc R vs averaged): ' + ', '.join(f'k {r["k"]:g}: {r["ratio"]:.3f}' for r in Q3['floquet']['rows']))
    PV = PostV(pr)
    xi_end = float(pr.at(min(0.5 * math.log(12 * He * He), pr.t1))['xi'])
    sig = math.sqrt(3 * He ** 4 / (8 * PI ** 2 * 12 * xi_end * He * He))
    trh = min(trh_for_tmax(He, T_SP_MR * MR), trh_for_tmax(He, T_MAX_LEPTO))
    hc = h_crit(PV, He, xi_end, trh, fl, osc=dict(N_osc=2.0, m_phi=mphi), iters=8)
    Q3['osc_reading'] = dict(H_star=0.38, hc=hc, u=(hc['h_crit'] / sig) ** 2 / 2, sigma_end=sig)
    log(f'Q3 oscillating-R reading H_* 0.38: h_crit {hc["h_crit"]:.3e} ({hc["bound"]}), u {Q3["osc_reading"]["u"]:.3g}')
    out['Q3'] = Q3
    out['sec'] = round(time.time() - T0, 1)
    jdump('smr_part_sm.json', out)
    log('sm worker done')
    return out


# ================================================================================================ engine side (X)
def engine_setup():
    global np, VC, minimize, brentq
    os.environ['VC_CACHE'] = str(CACHE)
    sys.path.insert(0, str(VCW))
    import numpy as np
    from scipy.optimize import minimize, brentq
    import vc_common as VC

    def hb(self, lg):     # read the copied HSL cache file for this x, ignoring the bitwise key (BLAS threads)
        fs = sorted(CACHE.glob(f'G_x{self.x:g}_*.npy'))
        assert len(fs) == 1, fs
        lg(f'G read from cache/{fs[0].name}')
        return np.load(fs[0])
    VC.Sub._hessian_bilinears = hb
    log(f'vc_common imported (setup {VC.SETUP_SEC} s)')
    return VC


def worker_x(x, selftest=False):
    engine_setup()
    from scipy.interpolate import RectBivariateSpline
    from scipy import ndimage
    DIM = VC.DIM; K64 = VC.K64; MR = VC.MR
    P = VC.Sub(x, log=log)
    tun = P.retune_joint('F')
    VF = lambda y: P.V(y, 'F')
    y_fv = P.y_fv.copy(); V_fv = VF(y_fv); s0 = float(y_fv[0])
    out = dict(x=x, s0=s0, mt2=P.mt2, V_fv=V_fv, MR=MR)
    log(f'x = {x}: s {tun["s"]:.8f}, sL {tun["sL"]:+.1e}, m_t^2 {P.mt2:+.10f}, V_fv {V_fv:+.6f}')
    # controls: tuning, H_on,d, depth
    D = VC.DOUB
    L = math.log(abs(P.mt2) / x ** 2); fp = P.mt2 * (2 * L - 2)
    Hd = np.zeros((DIM - 2, DIM - 2))
    for i in range(DIM - 2):
        for j in range(i, DIM - 2):
            Hd[i, j] = Hd[j, i] = (P.mt2 if i == j else 0.0) + K64 * fp * 2 * float(np.trace(P.G[2 + i, 2 + j][np.ix_(D, D)]))
    m2d0 = float(np.linalg.eigvalsh(Hd)[0])
    H_on = math.sqrt(-m2d0 / 2.0)          # xi_d = 1/6: 12 xi_d H^2 = 2 H^2
    tF = json.loads((VCW / 'out' / f'vc_t_x{x:g}_F.json').read_text(encoding='utf-8'))
    rdp = minimize(lambda y: P.V_and_grad(y, 'F'), np.array(tF['T1']['distinct'][0]['y']), jac=True, method='BFGS',
                   options=dict(gtol=1e-11, maxiter=3000))
    y_dp = rdp.x; depth = VF(y_dp) / V_fv
    tgt = {1.0: dict(s=2.98337552, mt2=-0.2428280880, H_on=0.3468, depth=3.527059),
           2.0: dict(s=3.39901117, mt2=-0.2620701816, H_on=0.3588, depth=None)}[x]
    ctl = dict(s=tun['s'], mt2=P.mt2, m2_d0=m2d0, H_on_d=H_on, depth=depth, target=tgt)
    ctl['PASS'] = bool(abs(tun['s'] - tgt['s']) < 1e-7 and abs(P.mt2 - tgt['mt2']) < 1e-8
                       and abs(H_on - tgt['H_on']) < 5e-4 and (tgt['depth'] is None or abs(depth - tgt['depth']) < 1e-5))
    out['controls'] = ctl
    log(f'X controls x = {x}: m2_d0 {m2d0:+.5f}, H_on,d(1/6) {H_on:.4f} m_R; doublet-point depth {depth:.6f}; PASS {ctl["PASS"]}')
    if selftest:
        jdump(f'smr_selftest_x{x:g}.json', out)
        return out
    jdump(f'smr_part_x{x:g}.json', out)

    yl = P.y_light.copy()
    sgn = 1.0 if float(yl @ (y_dp - y_fv)) >= 0 else -1.0
    yl = sgn * yl
    a_dp = float(yl @ (y_dp - y_fv))
    w = np.full(DIM, XI_CONF); w[0] = w[1] = 0.0        # case A

    def fR(R):
        def f(y):
            v, g = P.V_and_grad(y, 'F')
            return v + 0.5 * R * float(w @ (y * y)), g + R * w * y
        return f

    def classify(y):
        A = float((y[0] ** 2 - y[1] ** 2) / s0 ** 2); d = float(np.linalg.norm(y[2:]))
        if np.linalg.norm(y) <= 0.05 * s0:
            return 'origin'
        if A >= 0.5 and d <= 0.25 * s0:
            return 'D5'
        if A <= -0.5 and d <= 0.25 * s0:
            return 'mirror'
        if d >= 0.5 * s0:
            return 'doublet'
        return 'other'
    Q = np.linalg.qr(np.column_stack([yl, np.eye(DIM)]))[0][:, 1:DIM]
    a_grid = [a for a in (0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0) if a < a_dp] + [a_dp]
    Q2X = {}
    for H in sorted(set(HSTAR) | set(H_X_EXTRA)):
        R = 12 * H * H; f = fR(R); fv = lambda y: f(y)[0]
        hh = 1e-3
        m2l = (fv(y_fv + hh * yl) - 2 * fv(y_fv) + fv(y_fv - hh * yl)) / hh ** 2
        sig = math.sqrt(3 * H ** 4 / (8 * PI ** 2 * m2l)) if m2l > 0 else None
        rows = []; z = np.zeros(DIM - 1)
        for a in a_grid:
            def fz(zz, a=a):
                v, g = f(y_fv + a * yl + Q @ zz); return v, Q.T @ g
            rz = minimize(fz, z, jac=True, method='L-BFGS-B', options=dict(gtol=1e-10, ftol=1e-15, maxiter=3000))
            z = rz.x; yv = y_fv + a * yl + Q @ z
            rows.append(dict(a=a, dV=float(rz.fun - V_fv), d=float(np.linalg.norm(yv[2:])), A=float((yv[0] ** 2 - yv[1] ** 2) / s0 ** 2)))
        bar = max(r['dV'] for r in rows)
        B_val = 8 * PI ** 2 * bar / (3 * H ** 4)
        rdm = minimize(f, y_dp, jac=True, method='L-BFGS-B', options=dict(gtol=1e-10, ftol=1e-15, maxiter=3000))
        dp_cls = classify(rdm.x); dp_dV = float(rdm.fun - V_fv)
        qn = None
        if sig:
            yq = minimize(f, y_fv + math.sqrt(2 * U_CRIT) * sig * yl, jac=True, method='L-BFGS-B',
                          options=dict(gtol=1e-10, ftol=1e-15, maxiter=3000)).x
            qn = classify(yq)
        Q2X[f'{H:g}'] = dict(H=H, H_GeV=H * MR, m2_light=m2l, m2_over_H2=m2l / H ** 2, sigma=sig,
                             valley=rows, barrier_dV=bar, B_valley=B_val, doublet_min_class=dp_cls, doublet_min_dV=dp_dV,
                             B_doublet=8 * PI ** 2 * dp_dV / (3 * H ** 4), quench_19sigma=qn,
                             pass_=bool(B_val >= U_CRIT and (dp_cls != 'doublet' or dp_dV > 0) and qn in ('D5', None)))
        log(f'Q2X x={x} H {H:g} m_R: m2_light/H^2 {m2l / H ** 2:.4f}, sigma {sig:.4f} m_R; valley max dV {bar:+.4e} -> B {B_val:.4g}; '
            f'valley ' + ' '.join(f'{r["a"]:.2g}:{r["dV"]:+.2e}' for r in rows) + f'; doublet start -> {dp_cls} dV {dp_dV:+.4e}; '
            f'quench from D5 + 19 sigma: {qn}')
        jdump(f'smr_part_x{x:g}.json', dict(out, Q2X=Q2X))
    out['Q2X'] = Q2X; out['a_dp'] = a_dp

    # ---- Q4: triplet plane (d = 0), grid, saddle between D5 and mirror, Langevin first passage from the origin
    L2 = 1.4 * s0; n = 71
    g = np.linspace(-L2, L2, n)
    Vg = np.zeros((n, n))
    for i, s in enumerate(g):
        for j, sl in enumerate(g):
            y = np.zeros(DIM); y[0] = s; y[1] = sl; Vg[i, j] = VF(y)
    i0 = int(np.argmin(np.abs(g - s0))); j0 = n // 2

    def connected(c):
        lab, _ = ndimage.label(Vg <= c)
        return lab[i0, j0] != 0 and lab[i0, j0] == lab[j0, i0]
    lo, hi = float(Vg[i0, j0]), float(Vg.max())
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if connected(mid):
            hi = mid
        else:
            lo = mid
    dV_hop = hi - V_fv
    spl = RectBivariateSpline(g, g, Vg, kx=3, ky=3)
    m2_odd_spl = float(0.5 * (spl(0, 0, dx=2)[0, 0] + spl(0, 0, dy=2)[0, 0]))
    Q4 = dict(grid_n=n, grid_L=L2, V_fv_grid=float(spl(s0, 0)[0, 0]), V_fv=V_fv, saddle_V=hi, dV_hop=dV_hop,
              m2_origin_spline=m2_odd_spl, H_on_d=H_on, rows=[])
    log(f'Q4 x={x}: grid V(s0, 0) {Q4["V_fv_grid"]:+.6f} (V_fv {V_fv:+.6f}); D5-mirror saddle V {hi:+.5f} -> dV_hop {dV_hop:.5f} '
        f'm_R^4; spline origin curvature {m2_odd_spl:+.3e}')
    rng = np.random.default_rng(SEED + int(10 * x))
    for H in HSTAR:
        B_hop = 8 * PI ** 2 * dV_hop / (3 * H ** 4)
        dN = 0.02; sig = H / (2 * PI) * math.sqrt(dN)
        Y = np.zeros((N_WALK, 2)); tfp = np.full(N_WALK, np.nan); alive = np.ones(N_WALK, bool); Nn = 0.0
        while Nn < N_MAX_LANGEVIN and alive.any():
            ia = np.where(alive)[0]
            gx = spl.ev(Y[ia, 0], Y[ia, 1], dx=1); gy = spl.ev(Y[ia, 0], Y[ia, 1], dy=1)
            Y[ia, 0] += -gx / (3 * H * H) * dN + sig * rng.standard_normal(ia.size)
            Y[ia, 1] += -gy / (3 * H * H) * dN + sig * rng.standard_normal(ia.size)
            np.clip(Y, -L2, L2, out=Y)
            Nn += dN
            A = (Y[ia, 0] ** 2 - Y[ia, 1] ** 2) / s0 ** 2
            hit = np.abs(A) >= 0.5
            tfp[ia[hit]] = Nn; alive[ia[hit]] = False
        fr = float(np.mean(~np.isnan(tfp)))
        fin = tfp[~np.isnan(tfp)]
        row = dict(H=H, H_GeV=H * MR, r=r_of(H * MR), B_hop=B_hop, frac_reached=fr,
                   N_median=float(np.median(fin)) if fin.size else None,
                   N_mean=float(np.mean(fin)) if fin.size else None,
                   N_p90=float(np.percentile(fin, 90)) if fin.size else None,
                   N_p99=float(np.percentile(fin, 99)) if fin.size else None,
                   frac_D5=float(np.mean(((Y[:, 0] ** 2 - Y[:, 1] ** 2) / s0 ** 2) >= 0.5)),
                   above_onset=bool(H >= H_on), doublet_min=Q2X[f'{H:g}']['doublet_min_class'],
                   doublet_dV=Q2X[f'{H:g}']['doublet_min_dV'])
        row['pass_'] = bool(row['above_onset'] and fr >= 0.9 and B_hop >= U_CRIT and row['r'] < R_BOUND
                            and (row['doublet_min'] != 'doublet' or row['doublet_dV'] > 0))
        Q4['rows'].append(row)
        log(f'Q4 x={x} H {H:g} m_R ({H * MR:.3e} GeV, r {row["r"]:.2e}): B_hop {B_hop:.4g}; reached {fr:.3f} '
            f'(median N {row["N_median"]}, p90 {row["N_p90"]}, p99 {row["N_p99"]}); D5 share {row["frac_D5"]:.2f}; '
            f'above onset {row["above_onset"]}; doublet-phase min {row["doublet_min"]} dV {row["doublet_dV"]:+.3e}; '
            f'PASS {row["pass_"]}')
        jdump(f'smr_part_x{x:g}.json', dict(out, Q4=Q4))
    out['Q4'] = Q4
    out['sec'] = round(time.time() - T0, 1)
    jdump(f'smr_part_x{x:g}.json', out)
    log(f'x{x:g} worker done')
    return out


def worker_xi(selftest=False):
    """case-A curvature coupling of the light doublet at Check IH's x = 1 point (convention H, LD joint, aligned), by Scoping
    XI's linear response: tree per block, vector+fermion threshold, heavy-scalar threshold per block."""
    os.environ['VC_CACHE'] = str(CACHE)
    sys.path.insert(0, str(LDW)); sys.path.insert(1, str(IHW))
    global np
    import numpy as np
    import ih_common as IC_
    import ih_x as IX
    VC_ = IX.VC
    C = VC_.C; DIM = VC_.DIM; K64 = VC_.K64; N = VC_.N
    BL = [nm for nm, _ in C.fields]
    off = {}; o = 0
    for nm, nc in C.fields:
        off[nm] = o; o += 2 * nc
    assert o == N, (o, N)
    MASK = {nm: np.array([off[nm] <= i < off[nm] + 2 * dict(C.fields)[nm] for i in range(N)]) for nm in BL}
    XBLOCK = ['R', 'L'] + [[nm for nm in BL if MASK[nm][i]][0] for i in VC_.DOUB]
    log(f'blocks {BL}; X blocks {XBLOCK}')
    s_j, mt2_j = IC_.ld_joint(1.0)
    sub = IX.IHSub(1.0, s_j, mt2_j, log=log)
    r1, hist = IX.align(sub, log=log)
    kb = IX.k2b(sub, 'H')
    y0 = sub.y_fv.copy()
    out = dict(blocks=BL, XBLOCK=XBLOCK, vacuum=dict(s0=float(y0[0]), mt2=float(sub.mt2), K2B=kb['K2B']), align=hist)
    log(f'aligned: s0 {y0[0]:.10f}, K/2B {kb["K2B"]:.6f}')
    fV = lambda y: sub.V_and_grad(y, 'H')
    Hd = sub.doublet_hessian('H')
    wd, Ud = np.linalg.eigh(Hd)
    U18 = np.zeros(DIM); U18[2:] = Ud[:, 0]

    def mh2_at(y):
        return float(np.linalg.eigvalsh(IX.hess(lambda z: sub.V_and_grad(z, 'H'), y, idx=IX.DBL))[0])
    dm = np.zeros(2)
    for k in range(2):
        e = np.zeros(DIM); e[k] = 1e-3
        dm[k] = (mh2_at(y0 + e) - mh2_at(y0 - e)) / 2e-3
    Hss = IX.hess(fV, y0, idx=[0, 1])
    resp = np.linalg.solve(Hss, dm)

    def xi_of(Wfun, hs=(0.02, 0.01), hk=1e-3):
        w0 = Wfun(y0)
        d2 = [(Wfun(y0 + h * U18) + Wfun(y0 - h * U18) - 2 * w0) / h ** 2 for h in hs]
        d2r = (4 * d2[1] - d2[0]) / 3
        gg = np.zeros(2)
        for k in range(2):
            e = np.zeros(DIM); e[k] = hk
            gg[k] = (Wfun(y0 + e) - Wfun(y0 - e)) / (2 * hk)
        return dict(xi=float(d2r - resp @ gg), vev_part=float(-resp @ gg))
    tree = {}
    for b in BL:
        msk = np.array([1.0 if XBLOCK[a] == b else 0.0 for a in range(DIM)])
        tree[b] = xi_of(lambda y, m=msk: 0.5 * float(m @ (y * y)))['xi'] if msk.sum() else 0.0
    vf = xi_of(lambda y: sub.dVR_and_grad(y, 'H', 1.0)[0])
    ihx = IC_.load(IHW / 'out' / 'ih_xi.json')['x']['1']
    unif = sum(tree.values()) / 6
    ctl = dict(tree=tree, uniform=unif, uniform_rec=ihx['direct_no_thr']['xi_dir'], vf=vf['xi'],
               vf_rec=ihx['delta_thr'], cP_plus_cS=tree.get('P', 0) + tree.get('S', 0))
    ctl['PASS'] = bool(abs(unif - ctl['uniform_rec']) <= 1e-4 and abs(vf['xi'] - ctl['vf_rec']) <= 1e-4
                       and abs(ctl['cP_plus_cS'] - 1) <= 1e-4)
    out['controls'] = ctl
    log(f'xi controls: tree {tree}; uniform 1/6 {unif:+.6f} (IH {ctl["uniform_rec"]:+.6f}); vector+fermion {vf["xi"]:+.6f} '
        f'(IH {ctl["vf_rec"]:+.6f}); c_P + c_S {ctl["cP_plus_cS"]:.6f}; PASS {ctl["PASS"]}')
    if selftest:
        jdump('smr_selftest_xi.json', out)
        return out
    QsT = sub.Qs

    def gfun(b):
        PiQ = QsT.T @ np.diag(MASK[b].astype(float)) @ QsT

        def g(y):
            sp = sub._spectra(y, 'H', True)
            ws, Vs = sp['ws'], sp['Vs']
            wt = np.einsum('an,ab,bn->n', Vs, PiQ, Vs)
            k = np.abs(ws) > 1e-30
            return 2 * K64 * float(np.sum(wt[k] * ws[k] * (np.log(np.abs(ws[k]) / sub.mu2) - 1.0)))
        return g
    tau = {}
    for b in BL:
        tau[b] = xi_of(gfun(b))
        log(f'scalar threshold tau_{b}: {tau[b]["xi"]:+.7f} (vev part {tau[b]["vev_part"]:+.3e})')
    xiA = {'R': 0.0, 'L': 0.0, 'P': XI_CONF, 'S': XI_CONF}
    d_s = sum((xiA[b] - XI_CONF) * tau[b]['xi'] for b in BL)
    tree_A = sum(xiA[b] * tree[b] for b in BL)
    out.update(tau=tau, delta_s_caseA=d_s, tree_caseA=tree_A, xi_caseA_x1=tree_A + vf['xi'] + d_s)
    # direct check of case A's tree (Check IH's procedure with per-block H^2 terms)
    xi_vec = np.array([xiA[XBLOCK[a]] for a in range(DIM)])
    rows = []
    for H in IC_.H_PROBE:
        def f(y, H=H):
            v, g = sub.V_and_grad(y, 'H')
            return v + 6 * H * H * float(xi_vec @ (y * y)), g + 12 * H * H * xi_vec * y
        yy, info = IX.sym_min(f, y0)
        m2, lv = IX.light_level(f, yy)
        rows.append(dict(H=H, xi=m2 / (12 * H * H), ds=float(yy[0] - y0[0])))
    Xm = np.array([[1.0, r['H'] ** 2] for r in rows]); yv = np.array([r['xi'] for r in rows])
    co, *_ = np.linalg.lstsq(Xm, yv, rcond=None)
    out['direct_tree_caseA'] = dict(rows=rows, xi_dir=float(co[0]), linear=tree_A)
    log(f'case A: tree {tree_A:+.7f} (direct {co[0]:+.7f}); vector+fermion {vf["xi"]:+.6f}; scalar triplet threshold '
        f'{d_s:+.3e}; xi_eff(case A, x = 1) {out["xi_caseA_x1"]:+.6f}')
    out['sec'] = round(time.time() - T0, 1)
    jdump('smr_part_xi.json', out)
    log('xi worker done')
    return out


# ================================================================================================ driver and score
WORKERS = ['xi', 'x1', 'x2', 'sm']


def score(W):
    sm, x1, x2 = W.get('sm'), W.get('x1'), W.get('x2')
    res = dict(per_H={}, word=None)
    if not (sm and x1 and 'Q4' in x1 and 'Q3' in sm):
        res['word'] = 'INCOMPLETE'
        return res

    def q2(nm, H, X):
        e = sm['Q2_EFT'][nm]
        ok = e['safe_to_EFT'] or (e['H_max'] is not None and e['H_max'] >= min(H, e['H_EFT_mR']) * sm['MR'])
        for k, v in X['Q2X'].items():
            if e['H_EFT_mR'] <= v['H'] <= H + 1e-9 and not v['pass_']:
                ok = False
        return bool(ok)

    def q3(nm, H):
        rows = [r for r in sm['Q3']['rows'] if r['matching'] == nm and abs(r['H_star'] - H) < 1e-9]
        if not rows:
            return None
        r = rows[0]
        return bool(r['pass_higgs'] and r['Tmax_used'] < T_SP_MR * sm['MR'])

    def q4(H, X):
        rows = [r for r in X['Q4']['rows'] if abs(r['H'] - H) < 1e-9]
        return bool(rows and rows[0]['pass_'])
    central = []
    for H in HSTAR:
        a, b, c = q2('RI_k1', H, x1), q3('RI_k1', H), q4(H, x1)
        res['per_H'][f'{H:g}'] = dict(Q2=a, Q3=b, Q4=c, all=bool(a and b and c))
        if a and b and c:
            central.append(H)
    var = []
    for nm in ('RI_k0.5', 'RI_k2', 'IH_fixed', 'Mh_125.25'):
        for H in (0.35, 0.42):
            for X, xt in ((x1, 'x1'), (x2, 'x2')):
                if X is None or 'Q4' not in X:
                    continue
                a, b, c = q2(nm, H, X), q3(nm, H), q4(H, X)
                res['per_H'][f'{nm}|{H:g}|{xt}'] = dict(Q2=a, Q3=b, Q4=c, all=bool(a and b and c))
                if a and b and c:
                    var.append((nm, H, xt))
    for H in (0.35, 0.42):        # the central matching with the x = 2 X model
        if x2 and 'Q4' in x2:
            a, b, c = q2('RI_k1', H, x2), q3('RI_k1', H), q4(H, x2)
            res['per_H'][f'RI_k1|{H:g}|x2'] = dict(Q2=a, Q3=b, Q4=c, all=bool(a and b and c))
            if a and b and c:
                var.append(('RI_k1', H, 'x2'))
    idx = [HSTAR.index(H) for H in central]
    adjacent = any(j + 1 in idx for j in idx)
    if central and adjacent:
        word = 'SMR-HOLDS'
    elif central or var:
        word = 'SMR-NARROW'
    else:
        word = 'SMR-FAILS'
    first_fail = {}
    for H in HSTAR:
        p = res['per_H'][f'{H:g}']
        first_fail[f'{H:g}'] = next((k for k in ('Q4', 'Q2', 'Q3') if not p[k]), None)
    res.update(word=word, central_pass=central, variant_pass=var, first_fail_central=first_fail)
    return res


def driver():
    procs = []
    env = dict(os.environ)
    for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        env[k] = '2'
    for w in WORKERS:
        fo = open(HERE / f'smr_run1_{w}.log', 'w', encoding='utf-8', newline='\n')
        procs.append((w, fo, subprocess.Popen([sys.executable, '-B', '-u', str(pathlib.Path(__file__)), '--worker', w],
                                               stdout=fo, stderr=subprocess.STDOUT, env=env, cwd=str(HERE))))
        log(f'launched worker {w}')
    for w, fo, p in procs:
        rc = p.wait(); fo.close(); log(f'worker {w} exit {rc}')
    out = dict(script_sha256=sha(__file__), frozen_prefix=FROZEN_PREFIX, workers={})
    lines = []
    for w in WORKERS:
        lines.append(f'================================ worker {w}\n')
        lines.append((HERE / f'smr_run1_{w}.log').read_text(encoding='utf-8'))
        fj = HERE / f'smr_part_{w}.json' if w != 'x1' and w != 'x2' else HERE / f'smr_part_x{w[1:]}.json'
        out['workers'][w] = json.loads(fj.read_text(encoding='utf-8')) if fj.exists() else None
    out['verdict'] = score(out['workers'])
    out['sec'] = round(time.time() - T0, 1)
    (HERE / 'smr_output.json').write_text(json.dumps(jclean(out), indent=1), encoding='utf-8', newline='\n')
    lines.append('================================ verdict\n' + json.dumps(jclean(out['verdict']), indent=1) + '\n')
    (HERE / 'smr_run1_output.txt').write_text(''.join(lines), encoding='utf-8', newline='\n')
    log(f'VERDICT {out["verdict"]["word"]}')


def worker(name):
    log(f'worker {name} start; script sha256 {sha(__file__)}')
    if name == 'sm':
        worker_sm()
    elif name == 'xi':
        worker_xi()
    elif name in ('x1', 'x2'):
        worker_x(float(name[1:]))


if __name__ == '__main__':
    if '--selftest' in sys.argv:
        part = sys.argv[sys.argv.index('--selftest') + 1] if len(sys.argv) > sys.argv.index('--selftest') + 1 else 'sm'
        log(f'selftest {part}; script sha256 {sha(__file__)}')
        if part == 'sm':
            worker_sm(selftest=True)
        elif part == 'xi':
            worker_xi(selftest=True)
        else:
            worker_x(float(part[1:]), selftest=True)
    elif '--worker' in sys.argv:
        worker(sys.argv[sys.argv.index('--worker') + 1])
    else:
        assert FROZEN_PREFIX is not None, 'freeze first'
        driver()
