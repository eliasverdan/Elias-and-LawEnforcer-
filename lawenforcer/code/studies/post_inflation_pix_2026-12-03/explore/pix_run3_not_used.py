"""Scoping PIX (PROTOCOL_PIX.txt): the after-inflation fate of D5 along the light doublet in case A (xi_t = 0, xi_d = 1/6),
with one potential for the light direction valid from the SM-EFT barrier (~1e11-1e12 GeV) to the heavy states (~m_R).

Usage:  py -3.11 -B pix.py --selftest NAME   one worker in selftest mode (controls only; writes pix_selftest_NAME.json)
        py -3.11 -B pix.py                   the scored run: all workers in parallel; merged log pix_run1_output.txt,
                                             numbers pix_output.json, verdict by score()
        py -3.11 -B pix.py --worker NAME     one worker (internal)
Read-only imports: Check IH's ih_common / ih_sm_lib (SM two-loop running, curved one-loop potential), Check VC's vc_common
(the X engine: 18 fields, one loop, couplings at mu = x m_R). G caches are read from HSL's cache folder (read-only).
Writes only into this folder (large tables in ./cache). No results are written into this file.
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
SMRD = NOTES / 'sm_running_smr_2026-12-02'
HCACHE = NOTES / 'history_selection_hsl_2026-12-02' / 'cache'
CACHE = HERE / 'cache'
CACHE.mkdir(exist_ok=True)
MARK = b'---- END OF FROZEN PREFIX ----'
FROZEN_PREFIX = 'eed1e4e8d50b3631882c2a1c797d7e1e6c00a9572e079a1c217157b6287de35b'
RUN3 = True   # DEVIATIONS_PIX.txt V2: run 3 = run 2 with a faster evaluation of the same V_SM formulas
RUN2 = True   # DEVIATIONS_PIX.txt V1: run 2 (pix_run2.py); X, bg, ctl parts and caches reused from run 1  # set at the freeze (sha256 of PROTOCOL_PIX.txt's bytes before the marker)
if FROZEN_PREFIX is not None:
    _b = (HERE / 'PROTOCOL_PIX.txt').read_bytes()
    assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == FROZEN_PREFIX, 'PROTOCOL_PIX prefix changed'
TAG = 'run1' if FROZEN_PREFIX is not None else 'selftest'

# ------------------------------------------------------------------------------------------- constants (PROTOCOL s.3)
PI = math.pi
MP = 2.435e18
A_S = 2.1e-9
K64 = 1.0 / (64 * PI * PI)
HSTAR = (0.3468, 0.38, 0.42, 0.4515)          # H_* in m_R: the SMR/Q4 wall-free window, ends included
MATCH = {'RI_k0.5': (0.5, 0.5), 'RI_k1': (1.0, 1.0), 'RI_k2': (2.0, 2.0)}     # name: (RI k, X model x)
TRH_LIST = (1e8, 5.617e8, 1e9, 1e10, 1e11, 'ceil')
THERM = ('TD', 'TI', 'T0')                    # TD central
R_GRID = (0.0, 0.04, 0.1, 0.2)                # m_R^2
TSP_GRID = (0.0, 0.06, 0.12, 0.2, 0.28)       # m_R
A0, AFAC, AMAX = 0.004, 1.15, 1.5
ALPHA_TH = 0.03
G_STAR = 106.75
T_SP_MR = 0.335
N_CAP = 14.0
T_GUARD = 120.0                               # s of wall time per patch run; beyond it the run counts as 'stuck'
N_REF_TRH = 1e10
K1_MPHI, K1_TRH = 1.3494e10, 5.617e8
XI_CONF = 1.0 / 6.0
LN_KSTAR = math.log(0.05 / (0.674 / 2997.92458))      # ln(k_* / a_0 H_0), k_* = 0.05 / Mpc
T0 = time.time()


def a_grid():
    g = []
    a = A0
    while a < AMAX:
        g.append(a); a *= AFAC
    return g + [AMAX]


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


def jload(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


def part_name(w):
    if w.startswith('D_') or w == 'K1':
        return f'pix_run3_part_{w}.json'
    return f'pix_{"part" if TAG == "run1" else "selftest"}_{w}.json'


def wait_for(names, tmax=6 * 3600):
    t = time.time()
    while True:
        miss = [n for n in names if not (HERE / part_name(n)).exists() or not jload(HERE / part_name(n)).get('done')]
        if not miss:
            return
        if time.time() - t > tmax:
            raise RuntimeError(f'timeout waiting for {miss}')
        time.sleep(10)


# ============================================================================================ X engine (workers X<x><a|b>)
def engine_setup():
    global np, VC, minimize
    os.environ['VC_CACHE'] = str(HCACHE)
    sys.path.insert(0, str(VCW))
    import numpy as np
    from scipy.optimize import minimize
    import vc_common as VC

    def hb(self, lg):
        fs = sorted(HCACHE.glob(f'G_x{self.x:g}_*.npy'))
        assert len(fs) == 1, fs
        lg(f'G read from {fs[0].name} (HSL cache, read-only)')
        return np.load(fs[0])
    VC.Sub._hessian_bilinears = hb
    log(f'vc_common imported (setup {VC.SETUP_SEC} s)')


def worker_x(x, part, selftest=False):
    """PROTOCOL s.2.2: the X valley with the light 4-plet held at a y_light and the other 14 coordinates minimised
    (continuation in a), per (R, T); its end a_sp (a jump of the minimiser out of the D5 basin, bisected); the spectra
    along the R = R_max, T = 0 valley (thermal table); controls."""
    engine_setup()
    DIM = VC.DIM
    P = VC.Sub(x, log=log)
    tun = P.retune_joint('F')
    y0 = P.y_fv.copy(); V0 = P.V(y0, 'F'); yl = P.y_light.copy(); s0 = float(y0[0])
    wd, Ud = np.linalg.eigh(P.doublet_hessian('F'))
    L4 = np.zeros((DIM, 4)); L4[2:, :] = Ud[:, :4]
    Q = np.linalg.qr(np.column_stack([L4, np.eye(DIM)]))[0][:, 4:DIM]
    wA = np.full(DIM, XI_CONF); wA[0] = wA[1] = 0.0          # case A curvature weights
    out = dict(x=x, part=part, s0=s0, sL=float(y0[1]), mt2=P.mt2, V_fv=V0, doublet_levels=wd.tolist(),
               light_in_4plet=float(np.linalg.norm(L4.T @ yl)), A_GRID=a_grid())
    log(f'X x = {x} part {part}: s {s0:.8f}, sL {y0[1]:+.1e}, m_t^2 {P.mt2:+.10f}, V_fv {V0:+.6f}; doublet levels '
        f'{np.round(wd, 5).tolist()}; |y_light in 4-plet| {out["light_in_4plet"]:.12f}')
    tgt = {1.0: dict(s=2.98337552, mt2=-0.2428280880), 2.0: dict(s=3.39901117, mt2=-0.2620701816)}.get(x)
    if tgt:
        out['control_tuning'] = dict(target=tgt, PASS=bool(abs(s0 - tgt['s']) < 1e-7 and abs(P.mt2 - tgt['mt2']) < 1e-8))
        log(f'control (SMR C5 tuning) x = {x}: PASS {out["control_tuning"]["PASS"]}')

    def fRT(R, T):
        def f(y):
            if T > 0:
                v, g = P.VT_and_grad(y, T)
            else:
                v, g = P.V_and_grad(y, 'F')
            return v + 0.5 * R * float(wA @ (y * y)), g + R * wA * y
        return f

    def solve(f, a, z):
        def fz(zz):
            v, g = f(y0 + a * yl + Q @ zz)
            return v, Q.T @ g
        r = minimize(fz, z, jac=True, method='L-BFGS-B', options=dict(gtol=1e-12, ftol=1e-16, maxiter=4000))
        return r.x, float(r.fun), y0 + a * yl + Q @ r.x

    def continuation(R, T, spectra=False, bisect=8):
        f = fRT(R, T)
        z, Vb, yb = solve(f, 0.0, np.zeros(DIM - 4))
        sb = float(yb[0])
        res = dict(R=R, T=T, V_base=Vb, s_base=sb, sL_base=float(yb[1]), rows=[], a_sp=None, spectra=[])
        if sb < 0.5 * s0:
            res['a_sp'] = 0.0; res['note'] = 'no D5 branch at a = 0'
            return res
        prev = (0.0, z, sb)

        def jumped(y, a):
            return bool(float(y[2:] @ y[2:]) - a * a > 0.25 or float(y[0]) < 0.5 * sb or abs(float(y[1])) > 0.25)
        if spectra:
            sp = P._spectra(yb, 'F', False)
            res['spectra'].append(dict(a=0.0, ws=sp['ws'], wv=sp['wv'], wf=[wf for wf, _ in sp['fl']]))
        grid = a_grid() if T == 0 else [g for g in a_grid()[::3]] + [AMAX]
        for a in sorted(set(grid)):
            z1, v, y = solve(f, a, prev[1])
            if jumped(y, a):
                ag, zg, sg = prev; aj = a
                for _ in range(bisect):
                    am = 0.5 * (ag + aj)
                    zm, vm, ym = solve(f, am, zg)
                    if jumped(ym, am):
                        aj = am
                    else:
                        ag, zg, sg = am, zm, float(ym[0])
                res['a_sp'] = 0.5 * (ag + aj); res['a_sp_bracket'] = [ag, aj]
                res['jump_to'] = dict(s=float(y[0]), sL=float(y[1]), d=float(np.linalg.norm(y[2:])), dV=v - Vb)
                break
            row = dict(a=a, dV=v - Vb, d2=float(y[2:] @ y[2:]), s=float(y[0]), sL=float(y[1]))
            res['rows'].append(row)
            if spectra:
                sp = P._spectra(y, 'F', False)
                res['spectra'].append(dict(a=a, ws=sp['ws'], wv=sp['wv'], wf=[wf for wf, _ in sp['fl']]))
            prev = (a, z1, float(y[0]))
        if res['a_sp'] is None:
            res['a_sp'] = AMAX; res['note'] = 'no jump up to AMAX'
        log(f'  x {x} R {R:g} T {T:g}: base s {sb:.5f}, V_base {Vb:+.6f}; valley to a_sp {res["a_sp"]:.5f}'
            + (f' (jump to s {res["jump_to"]["s"]:.3f}, |d| {res["jump_to"]["d"]:.3f}, dV {res["jump_to"]["dV"]:+.4f})'
               if 'jump_to' in res else '') + f'; {len(res["rows"])} rows')
        return res
    if selftest:
        r = continuation(0.0, 0.0, bisect=4)
        out['selftest_R0T0'] = dict(a_sp=r['a_sp'], rows=r['rows'][:12], jump=r.get('jump_to'))
        jdump(part_name(f'X{x:g}{part}'), dict(out, done=True))
        return out
    out['valleys'] = []
    if part == 'a':
        for R in R_GRID:
            out['valleys'].append(continuation(R, 0.0, spectra=(R == R_GRID[-1])))
            jdump(part_name(f'X{x:g}{part}'), out)
        # interpolation control (C3): off-grid valley points against the spline used downstream
        rows0 = out['valleys'][0]['rows']
        chk = []
        f = fRT(0.0, 0.0)
        for i in (2, 8, 14, 20, 26, 32):
            if i + 1 < len(rows0):
                am = math.sqrt(rows0[i]['a'] * rows0[i + 1]['a'])
                zz, v, y = solve(f, am, np.zeros(DIM - 4))
                chk.append(dict(a=am, dV=v - out['valleys'][0]['V_base']))
        out['offgrid_R0'] = chk
        # F2 reading (iii): the triplet blocks' mass sum in the heavy-only projection at D5 (x = 1 only)
        if x == 1.0:
            C = VC.C
            off = {}; o = 0
            for nm, nc in C.fields:
                off[nm] = o; o += 2 * nc
            Ms = P.Ms(y0); Qs = P.Qs
            Mp = Qs.T @ Ms @ Qs
            S = {}
            for b in ('R', 'L'):
                msk = np.zeros(VC.N); msk[off[b]:off[b] + 2 * dict(C.fields)[b]] = 1.0
                S[b] = float(np.trace((Qs.T * msk) @ Qs @ Mp))
            out['F2_iii'] = dict(trM2_R=S['R'], trM2_L=S['L'], dLtau=(2.0 / 3.0) * K64 * (S['R'] + S['L']))
            log(f'F2 (iii): tr_H M^2 over R, L blocks {S["R"]:.5f}, {S["L"]:.5f} -> dL_tau {out["F2_iii"]["dLtau"]:+.5f}')
        Tl = (TSP_GRID[1],)
    else:
        Tl = TSP_GRID[2:]
    for T in Tl:
        for R in R_GRID:
            out['valleys'].append(continuation(R, T))
            jdump(part_name(f'X{x:g}{part}'), out)
    # spectra to arrays in the cache (json stays small)
    for v in out['valleys']:
        if v['spectra']:
            np.savez_compressed(CACHE / f'pix_{TAG}_spectra_x{x:g}.npz', a=np.array([s['a'] for s in v['spectra']]),
                                ws=np.array([s['ws'] for s in v['spectra']]), wv=np.array([s['wv'] for s in v['spectra']]),
                                wf=np.array([np.concatenate(s['wf']) for s in v['spectra']]))
            v['spectra'] = f'cache/pix_{TAG}_spectra_x{x:g}.npz'
    out['done'] = True
    out['sec'] = round(time.time() - T0, 1)
    jdump(part_name(f'X{x:g}{part}'), out)
    log(f'X{x:g}{part} done')
    return out


# ============================================================================================ backgrounds (worker bg)
def sci():
    global np, solve_ivp, brentq, CubicSpline, quad
    import numpy as np
    from scipy.integrate import solve_ivp, quad
    from scipy.optimize import brentq
    from scipy.interpolate import CubicSpline


def model(kind, alpha):
    c = math.sqrt(2 / (3 * alpha))
    if kind == 'E':
        V = lambda p: (1 - np.exp(-c * p)) ** 2
        dV = lambda p: 2 * c * np.exp(-c * p) * (1 - np.exp(-c * p))
        m2 = 2 * c * c            # V'' at 0 in V0 / M_P^2
    else:
        b = 1 / math.sqrt(6 * alpha)
        V = lambda p: np.tanh(b * p) ** 2
        dV = lambda p: 2 * b * np.tanh(b * p) / np.cosh(np.clip(b * p, -300, 300)) ** 2
        m2 = 2 * b * b
    return V, dV, m2


def slowroll(kind, alpha, Nstar):
    V, dV, _ = model(kind, alpha)
    eps = lambda p: 0.5 * (dV(p) / V(p)) ** 2
    pe = brentq(lambda p: eps(p) - 1, 1e-4, 60)
    Nf = lambda p: solve_ivp(lambda q, y: [V(q) / dV(q)], (pe, p), [0], rtol=1e-10).y[0, -1]
    ps = brentq(lambda p: Nf(p) - Nstar, pe + 1e-6, 300)
    r = 16 * eps(ps)
    Hs = PI * MP * math.sqrt(A_S * r / 2)
    return dict(phi_end=pe, phi_star=ps, r=r, H_star=Hs, V0=3 * Hs ** 2 * MP ** 2 / V(ps))


def alpha_for(kind, Hs, Nstar):
    f = lambda la: slowroll(kind, math.exp(la), Nstar)['H_star'] / Hs - 1
    return math.exp(brentq(f, math.log(0.05), math.log(300), xtol=1e-11))


def n_obs(H_star, H_end, T_RH):
    """e-folds before the end at which k = a_0 H_0 left the horizon (Planck 2018 eq. 47 with w = 0 reheating)."""
    V = 3 * MP ** 2 * H_star ** 2
    rho_end = 3 * MP ** 2 * H_end ** 2
    rho_th = PI ** 2 / 30 * G_STAR * T_RH ** 4
    return 67.0 + 0.25 * math.log(V ** 2 / (MP ** 4 * rho_end)) + (1 / 12) * math.log(rho_th / rho_end) - math.log(G_STAR) / 12


def background(kind, alpha, Nstar, N_after=3.0):
    sr = slowroll(kind, alpha, Nstar)
    V, dV, m2 = model(kind, alpha)
    V0 = sr['V0'] / MP ** 4
    Nfun = lambda p: solve_ivp(lambda q, y: [V(q) / dV(q)], (sr['phi_end'], p), [0], rtol=1e-10).y[0, -1]
    p0 = brentq(lambda p: Nfun(p) - (Nstar + 2), sr['phi_end'], 400)

    def rhs(t, y):
        p, pd, lna = y
        H = math.sqrt((0.5 * pd * pd + V0 * V(p)) / 3)
        return [pd, -3 * H * pd - V0 * dV(p), H]
    H0 = math.sqrt(V0 * V(p0) / 3)
    pd0 = -V0 * dV(p0) / (3 * H0)

    def ev_end(t, y):
        p, pd, _ = y
        return 0.5 * pd * pd / ((0.5 * pd * pd + V0 * V(p)) / 3) - 1.0
    ev_end.terminal = True; ev_end.direction = 1
    s1 = solve_ivp(rhs, (0, 1e5 / H0), [p0, pd0, 0.0], method='DOP853', rtol=1e-11, atol=1e-15, events=ev_end)
    ye = s1.y_events[0][0]; te = s1.t_events[0][0]; Ne = ye[2]
    Hend = math.sqrt((0.5 * ye[1] ** 2 + V0 * V(ye[0])) / 3)

    def ev_after(t, y):
        return y[2] - Ne - N_after
    ev_after.terminal = True
    mphi = math.sqrt(V0 * m2)
    s2 = solve_ivp(rhs, (te, te + 1e8 / Hend), ye, method='DOP853', rtol=1e-10, atol=1e-16, events=ev_after,
                   max_step=0.05 / mphi)
    p, pd, lna = s1.y
    H1 = np.sqrt((0.5 * pd * pd + V0 * V(p)) / 3)
    p2, pd2, lna2 = s2.y
    H2 = np.sqrt((0.5 * pd2 * pd2 + V0 * V(p2)) / 3)
    return dict(sr=sr, alpha=alpha, N_inf=lna - Ne, H_inf=H1 * MP, eps_inf=0.5 * pd * pd / H1 ** 2,
                N_post=lna2 - Ne, H_post=H2 * MP, eps_post=0.5 * pd2 * pd2 / H2 ** 2,
                R_post=(4 * V0 * V(p2) - pd2 * pd2) * MP ** 2, H_end=Hend * MP, m_phi=mphi * MP)


def worker_bg(selftest=False):
    sci()
    MR = 4.518e13
    out = dict(rows=[])
    plan = [('E', h) for h in HSTAR] + [('T', h) for h in HSTAR]
    if selftest:
        plan = [('E', 0.42)]
    for kind, hs in plan:
        Hs = hs * MR
        Ns = 52.0; He = 0.45 * Hs
        for it in range(3):
            Ns = n_obs(Hs, He, N_REF_TRH) - LN_KSTAR
            al = alpha_for(kind, Hs, Ns)
            bg = background(kind, al, Ns)
            He = bg['H_end']
        fn = CACHE / f'pix_{TAG}_bg_{kind}_{hs:g}.npz'
        np.savez_compressed(fn, N_inf=bg['N_inf'], H_inf=bg['H_inf'], eps_inf=bg['eps_inf'], N_post=bg['N_post'],
                            H_post=bg['H_post'], eps_post=bg['eps_post'], R_post=bg['R_post'])
        row = dict(kind=kind, H_star=hs, H_star_GeV=Hs, alpha=al, N_star_ref=Ns, r=bg['sr']['r'], H_end=bg['H_end'],
                   H_end_over_Hstar=bg['H_end'] / Hs, m_phi=bg['m_phi'], m_phi_over_Hend=bg['m_phi'] / bg['H_end'],
                   file=fn.name)
        out['rows'].append(row)
        log(f'bg {kind} H_* {hs} m_R: alpha {al:.4f}, N_* {Ns:.2f}, r {bg["sr"]["r"]:.4e}, H_end/H_* {row["H_end_over_Hstar"]:.4f}, '
            f'm_phi/H_end {row["m_phi_over_Hend"]:.3f}')
        jdump(part_name('bg'), out)
    out['done'] = True
    jdump(part_name('bg'), out)
    log('bg done')
    return out


# ============================================================================================ SM side and the unified V
def sm_setup():
    global SL, IC
    sci()
    sys.path.insert(0, str(IHW))
    import ih_common as IC
    import ih_sm_lib as SL
    return SL.MR


def matchings():
    ihr = IC.load(IHRW / 'out' / 'ihr_xi.json')['k']
    dt = IC.load(IHRW / 'referee_ihr' / 'out_ref' / 'ref_ihr_dtau.json')['k']
    d_s = float(jload(SMRD / 'smr_part_xi.json')['delta_s_caseA'])
    M = {}
    for nm, (k, x) in MATCH.items():
        F = IC.load(LDW / 'out' / f'ld_ri_k{k:g}.json')['F']
        e = dt[f'{k:g}']
        b_hh = e['L_tau'] * e['tau_hh']
        b_s = -e['L_tau'] * e['K2B_F'] * e['s_tau_s'] / e['s0'] ** 2
        M[nm] = dict(k=k, x_X=x, x=math.exp(float(F['tau'])), lam=float(F['lam']), Mh=float(F['Mh']),
                     d_vf=float(ihr[f'{k:g}']['delta_thr']), d_s=d_s, F2_i=b_hh + b_s, F2_ii=b_hh,
                     L_tau=e['L_tau'], bracket=e['tau_hh'] - e['K2B_F'] * e['s_tau_s'] / e['s0'] ** 2)
    return M


def xi_of(m, reading='i', dLtau=None):
    base = XI_CONF + m['d_vf'] + m['d_s']
    if reading == 'i':
        return base + m['F2_i']
    if reading == 'ii':
        return base + m['F2_ii']
    if reading == 'iii':
        return base + (m['L_tau'] + dLtau) * m['bracket']
    return base


# ---- thermal functions (as SMR / VC)
_JS = {}


def jsplines():
    if not _JS:
        def _jb(y):
            f = lambda u: u * u * math.log1p(-math.exp(-math.sqrt(u * u + y))) if u * u + y > 0 else 0.0
            return quad(f, 0, 60, limit=400, epsabs=1e-13, epsrel=1e-12)[0]

        def _jf(y):
            f = lambda u: u * u * math.log1p(math.exp(-math.sqrt(u * u + y)))
            return quad(f, 0, 60, limit=400, epsabs=1e-13, epsrel=1e-12)[0]
        Y = np.concatenate([np.linspace(0, 1, 201) ** 2, 1 + np.linspace(0, 1, 400)[1:] ** 2 * 899])
        _JS['B'] = CubicSpline(Y, [_jb(y) for y in Y]); _JS['F'] = CubicSpline(Y, [_jf(y) for y in Y])


def JB(y):
    y = np.clip(np.asarray(y, float), 0.0, None)
    return np.where(y < 900, _JS['B'](np.minimum(y, 900)), 0.0)


def JF(y):
    y = np.clip(np.asarray(y, float), 0.0, None)
    return np.where(y < 900, _JS['F'](np.minimum(y, 900)), 0.0)


_CTAB = {}
_N1 = None


def v1_fast(h2, R, mu2, c):
    """V2: SL.v1 (curved, Check IH's species list) vectorised over the nine species; identical formula."""
    global _N1
    if _N1 is None:
        _N1 = (np.array([2, 6, -2, 1, 3, -1, -12, 1, 3], float)[:, None],
               np.array([1.5, 5 / 6, 1.5, 1.5, 5 / 6, 1.5, 1.5, 1.5, 1.5])[:, None])
    n, cc = _N1
    h2 = np.atleast_1d(np.asarray(h2, float)); mu2 = np.broadcast_to(np.asarray(mu2, float), h2.shape)
    g2s, gps, yt2, lam, xi = (np.broadcast_to(c[k], h2.shape) for k in ('g2s', 'gps', 'yt2', 'lam', 'xi'))
    G = g2s + gps
    tv, tg, tt = 1.0 / 12.0, -1.0 / 6.0, 1.0 / 12.0
    ts = xi - 1.0 / 6.0
    M2 = np.stack([g2s / 4 * h2 + tv * R, g2s / 4 * h2 + tv * R, g2s / 4 * h2 + tg * R, G / 4 * h2 + tv * R,
                   G / 4 * h2 + tv * R, G / 4 * h2 + tg * R, yt2 / 2 * h2 + tt * R, 3 * lam * h2 + ts * R, lam * h2 + ts * R])
    a = np.abs(M2)
    safe = np.where(a > 0, a, 1.0)
    return K64 * np.sum(n * np.where(a > 0, M2 * M2 * (np.log(safe / mu2) - cc), 0.0), axis=0)


class UV:
    """PROTOCOL s.2.3: V_U(h; R, T) = V_SM(h; R, mu^2 = h^2 + R + T^2) + m_R^4 [W(a; R) + DV_T(a; T)], a = |h| / m_R.
    V_SM: Check IH's curved one-loop RG-improved potential (couplings clamped at mu_m as SMR); W = X valley - R a^2 / 12
    - Q_X(a), Q_X = (a^4 / 4)(A_X + B_X ln a^2) its small-a asymptote; DV_T: thermal sum over X's full spectrum along the
    valley (all states, Boltzmann-suppressed automatically). mode 'smr': W = 0 and SMR's SM thermal instead of DV_T
    (control C1). off = True: the large-field offset removed (variant OFF, s.2.3)."""

    def __init__(self, prof, X=None, mode='U', off=False):
        self.p = prof; self.X = X; self.mode = mode; self.off = off; self.MR = SL.MR
        key = id(prof)
        if key not in _CTAB:      # V2: the profile tabulated once (6001 points in t, cubic), same couplings
            ts = np.linspace(prof.t0, prof.t1, 6001)
            c = prof.at(ts)
            _CTAB[key] = CubicSpline(ts, np.column_stack([c['g2s'], c['gps'], c['yt2'], c['lam'], c['xi']]))
        self.ctab = _CTAB[key]

    def c_at(self, mu2):
        t = np.clip(0.5 * np.log(mu2), self.p.t0, self.p.t1)
        v = self.ctab(t)
        return dict(g2s=v[..., 0], gps=v[..., 1], yt2=v[..., 2], lam=v[..., 3], xi=v[..., 4])

    def vsm(self, h, R, T):
        h = np.asarray(h, float); h2 = h * h
        mu2 = h2 + R + T * T
        c = self.c_at(mu2)
        v = 0.5 * c['xi'] * R * h2 + 0.25 * c['lam'] * h2 * h2 + v1_fast(h2, R, mu2, c) - v1_fast(0.0 * h2, R, mu2, c)
        if self.mode == 'smr' and T > 0:
            T2 = T * T
            def vt(hh2):
                mW = c['g2s'] / 4 * hh2; mZ = (c['g2s'] + c['gps']) / 4 * hh2; mt = c['yt2'] / 2 * hh2
                mh = np.maximum(3 * c['lam'] * hh2, 0.0); mg = np.maximum(c['lam'] * hh2, 0.0)
                return T2 * T2 / (2 * PI * PI) * (6 * JB(mW / T2) + 3 * JB(mZ / T2) + JB(mh / T2) + 3 * JB(mg / T2)
                                                   - 12 * JF(mt / T2))
            v = v + vt(h2) - vt(0.0 * h2)
        return v

    def __call__(self, h, R, T):
        v = self.vsm(h, R, T)
        if self.mode == 'smr' or self.X is None:
            return v
        a = np.abs(np.asarray(h, float)) / self.MR
        return v + self.MR ** 4 * (self.X.W(a, R / self.MR ** 2, self.off) + self.X.DVT(a, T / self.MR))

    def dV(self, h, R, T):
        d = 1e-5 * abs(h) + 1e3
        v = self(np.array([h + d, h - d]), R, T)
        return float((v[0] - v[1]) / (2 * d))


class XTab:
    """the X tables of one x, read from the X workers' parts: W(a; R), DV_T(a; T), a_sp(R, T) (PROTOCOL s.2.2-s.2.3)."""

    def __init__(self, x, lam_m, mu_m_mR):
        A = jload(HERE / part_name(f'X{x:g}a')); B = jload(HERE / part_name(f'X{x:g}b'))
        self.x = x; self.A = A
        vals = A['valleys'] + B['valleys']
        v00 = [v for v in vals if v['R'] == 0.0 and v['T'] == 0.0][0]
        rows = v00['rows']
        aa = np.array([r['a'] for r in rows]); lam = 4 * np.array([r['dV'] for r in rows]) / aa ** 4
        sel = (aa >= 0.006) & (aa <= 0.035)
        M = np.column_stack([np.ones(sel.sum()), np.log(aa[sel] ** 2), aa[sel] ** 2])
        co, *_ = np.linalg.lstsq(M, lam[sel], rcond=None)
        self.A_X, self.B_X, self.C_X = map(float, co)
        self.fit_resid = float(np.max(np.abs(M @ co - lam[sel])))
        # large-field offset (variant OFF): lambda_m - (A_X + B_X ln mu_m^2), switched on above the lightest heavy doublet
        self.dlam_inf = lam_m - (self.A_X + self.B_X * math.log(mu_m_mR ** 2))
        hl = [w for w in A['doublet_levels'] if w > 1e-6]
        self.a_h = math.sqrt(min(hl))
        # W(a; R) rows
        self.Rs = []; self.Wsp = []; self.amax = []
        for R in R_GRID:
            v = [vv for vv in vals if vv['R'] == R and vv['T'] == 0.0][0]
            a_ = np.array([r['a'] for r in v['rows']]); dv = np.array([r['dV'] for r in v['rows']])
            W = dv - R * a_ ** 2 / 12 - self.Q(a_)
            self.Rs.append(R); self.Wsp.append(CubicSpline(np.log(a_), W / a_ ** 4)); self.amax.append(a_[-1])
        self.a_first = A['A_GRID'][0]
        # a_sp(R, T)
        self.asp = np.zeros((len(R_GRID), len(TSP_GRID)))
        for i, R in enumerate(R_GRID):
            for j, T in enumerate(TSP_GRID):
                v = [vv for vv in vals if vv['R'] == R and vv['T'] == T][0]
                self.asp[i, j] = v['a_sp']
        # thermal table from the spectra along the R = R_max valley
        S = np.load(HERE / [vv for vv in vals if isinstance(vv.get('spectra'), str)][0]['spectra'])
        sa = S['a']; ws, wv, wf = S['ws'], S['wv'], S['wf']
        assert sa[0] == 0.0     # row 0: the spectra at D5 (a = 0)
        self.Tg = np.geomspace(1e8 / SL.MR, 0.34, 60)
        tab = np.zeros((len(sa), len(self.Tg)))
        for j, T in enumerate(self.Tg):
            T2 = T * T
            F = np.array([np.sum(JB(ws[i] / T2)) + 3 * np.sum(JB(wv[i] / T2)) - 2 * np.sum(JF(wf[i] / T2)) for i in range(len(sa))])
            tab[:, j] = T2 * T2 / (2 * PI * PI) * F
        self.th_a = sa[1:]
        self.th = (tab[1:] - tab[0][None, :]) / (sa[1:, None] ** 2 * self.Tg[None, :] ** 2)
        self.thsp = [CubicSpline(np.log(sa[1:]), self.th[:, j]) for j in range(len(self.Tg))]

    def Q(self, a):
        a = np.asarray(a, float)
        return 0.25 * a ** 4 * (self.A_X + self.B_X * np.log(a * a))

    def W(self, a, R, off=False):
        a = np.asarray(a, float)
        R = min(max(R, 0.0), R_GRID[-1])
        i = int(np.searchsorted(self.Rs, R, side='right') - 1); i = min(i, len(self.Rs) - 2)
        t = (R - self.Rs[i]) / (self.Rs[i + 1] - self.Rs[i])
        out = np.zeros_like(a)
        for w, j in ((1 - t, i), (t, i + 1)):
            aj = np.clip(a, self.a_first, self.amax[j])
            q = self.Wsp[j](np.log(aj))
            q = np.where(a < self.a_first, q * (a / self.a_first) ** 2, q)
            out = out + w * q * a ** 4
        if off:
            out = out - (a * a / (a * a + self.a_h ** 2)) * 0.25 * self.dlam_inf * a ** 4
        return out

    def DVT(self, a, T):
        a = np.asarray(a, float)
        if T <= self.Tg[0]:
            return 0.0 * a
        T = min(T, self.Tg[-1])
        j = int(np.searchsorted(self.Tg, T) - 1)
        t = (math.log(T) - math.log(self.Tg[j])) / (math.log(self.Tg[j + 1]) - math.log(self.Tg[j]))
        al = np.log(np.clip(a, self.th_a[0], self.th_a[-1]))
        q = (1 - t) * self.thsp[j](al) + t * self.thsp[j + 1](al)
        return q * a * a * T * T

    def a_sp(self, R, T):
        R = min(max(R, 0.0), R_GRID[-1]); T = min(max(T, 0.0), TSP_GRID[-1])
        row = np.array([np.interp(T, TSP_GRID, self.asp[i]) for i in range(len(R_GRID))])
        return float(np.interp(R, R_GRID, row))


def flat_barrier(V, mu1):
    st = SL.stationary(lambda h: V(h, 0.0, 0.0), 1e3, 0.2 * mu1)
    return dict(h_bar=st['h_bar'], V_bar=st['V_bar'], kind=st['kind'])


# ============================================================================================ spreads (s.2.4)
def load_bg(kind, hs):
    return dict(np.load(CACHE / f'pix_{TAG}_bg_{kind}_{hs:g}.npz'))


def spread(bg, xi, xs=None):
    """exact Bunch-Davies modes of m^2 = xi R, R = 6 H^2 (2 - eps), through the plateau's last e-folds to its end
    (eps = 1); k in units of a_end H_end. Returns x, P(x) at the end, and h'/h of the smallest x."""
    if xs is None:
        xs = np.geomspace(1e-4, 1.0, 33)
    N = bg['N_inf']; lnH = np.log(bg['H_inf']); ep = bg['eps_inf']
    He = float(np.exp(np.interp(0.0, N, lnH)))
    Hn = lambda n: float(np.exp(np.interp(n, N, lnH)))
    En = lambda n: float(np.interp(n, N, ep))
    P = []; g = None
    for x in xs:
        k = x * He
        def q_of(n):
            return k * math.exp(-n) / Hn(n)
        Ni = brentq(lambda n: q_of(n) - 200.0, N[0] + 0.5, 0.0)
        a = math.exp(Ni); h = 1.0 / (a * math.sqrt(2 * k)); q = q_of(Ni)
        y0 = [h, 0.0, -h, -h * q]          # Re h, Im h, Re h', Im h'  (h' = h (-1 - i q))

        def rhs(n, y):
            e = En(n); qq = q_of(n)
            m = qq * qq + xi * 6 * (2 - e)
            return [y[2], y[3], -(3 - e) * y[2] - m * y[0], -(3 - e) * y[3] - m * y[1]]
        s = solve_ivp(rhs, (Ni, 0.0), y0, method='DOP853', rtol=1e-9, atol=1e-30)
        hr, hi, dr, di = s.y[:, -1]
        P.append(k ** 3 * (hr * hr + hi * hi) / (2 * PI * PI))
        if g is None:
            g = (hr * dr + hi * di) / (hr * hr + hi * hi)
    return dict(x=np.asarray(xs), P=np.asarray(P), g=float(g), H_end=He)


def var_below(sp, xc):
    x, P = sp['x'], sp['P']
    lx = np.log(x)
    tilt = (math.log(P[1]) - math.log(P[0])) / (lx[1] - lx[0])
    tail = P[0] / max(tilt, 1e-3)
    if xc <= x[0]:
        return float(P[0] * (xc / x[0]) ** tilt / max(tilt, 1e-3))
    k = x <= xc
    lxc = math.log(min(xc, x[-1]))
    lg = np.concatenate([lx[k], [lxc]]); Pg = np.concatenate([P[k], [math.exp(np.interp(lxc, lx, np.log(P)))]])
    return float(tail + np.trapz(Pg, lg))


# ============================================================================================ post-inflation (s.2.5)
def thermal_history(H_end, T_RH, m_phi, model):
    """T_eff(N) on a grid: TI = instantaneous (SMR's matter-dominated formula), TD = delayed (thermalised fraction
    f = 1 - exp(-int Gamma_th dN / H), Gamma_th = alpha^2 T (T / m_phi)^1/2, T_eff = f^1/4 T), T0 = none."""
    Ng = np.linspace(0.0, N_CAP + 1, 6001)
    Gam = math.sqrt(PI ** 2 * G_STAR / 90) * T_RH ** 2 / MP
    rho = 0.4 * (Gam / H_end) * 3 * MP ** 2 * H_end ** 2 * (np.exp(-1.5 * Ng) - np.exp(-4 * Ng))
    Ti = (30 * np.maximum(rho, 0.0) / (PI ** 2 * G_STAR)) ** 0.25
    if model == 'T0':
        Te = 0.0 * Ti
    elif model == 'TI':
        Te = Ti
    else:
        H = H_end * np.exp(-1.5 * Ng)
        rate = ALPHA_TH ** 2 * Ti * np.sqrt(Ti / m_phi) / H
        I = np.concatenate([[0.0], np.cumsum(0.5 * (rate[1:] + rate[:-1]) * np.diff(Ng))])
        Te = (1 - np.exp(-I)) ** 0.25 * Ti
    ip = int(np.argmax(Te))
    return dict(N=Ng, T=Te, N_peak=float(Ng[ip]), T_peak=float(Te[ip]), T_inst_max=float(Ti.max()))


def trh_ceiling(H_end):
    """T_RH at which the instantaneous T_max equals T_sp (T_max ~ T_RH^1/2)."""
    t1 = thermal_history(H_end, 1e9, 1e14, 'TI')['T_inst_max']
    return 1e9 * (T_SP_MR * SL.MR / t1) ** 2


def run_post(V, X, H_end, g0, h0, th, fl, osc_bg=None, rule='U', mu1=None):
    """homogeneous patch from the end of inflation: h'' + (3 - eps) h' + V'(h)/H^2 = 0 (averaged background: matter,
    eps = 1.5, R = 3 H^2; osc_bg: the exact oscillating background for N <= 3). Status 'safe' (energy below the flat
    barrier inside it), 'fell' (a > a_sp(R, T_eff), or |h| > 1.5 m_R; rule 'smr': |h| > 0.6 mu_m),
    'stuck' (neither by N_CAP)."""
    MR = SL.MR
    Tn = lambda n: float(np.interp(n, th['N'], th['T']))

    def bgf(n):
        if osc_bg is not None and n <= osc_bg['N_post'][-1]:
            H = float(np.interp(n, osc_bg['N_post'], osc_bg['H_post']))
            return H, float(np.interp(n, osc_bg['N_post'], osc_bg['eps_post'])), float(np.interp(n, osc_bg['N_post'], osc_bg['R_post']))
        if osc_bg is not None:
            n3 = osc_bg['N_post'][-1]; H = osc_bg['H_post'][-1] * math.exp(-1.5 * (n - n3))
        else:
            H = H_end * math.exp(-1.5 * n)
        return H, 1.5, 3 * H * H

    def rhs(n, z):
        H, e, R = bgf(n)
        return [z[1], -(3 - e) * z[1] - V.dV(z[0], R, Tn(n)) / (H * H)]
    y = [h0, g0 * h0]; n = 0.0; status = 'stuck'; N_exit = None; t_start = time.time()
    while n < N_CAP:
        n1 = n + 0.25
        sol = solve_ivp(rhs, (n, n1), y, method='DOP853', rtol=1e-8, atol=1e-6 * max(abs(y[0]), 1.0), dense_output=True)
        ts = np.linspace(n, n1, 41); hs = sol.sol(ts)[0]
        if not np.all(np.isfinite(hs)):
            status = 'fell'; N_exit = n; break
        if rule == 'smr':
            if np.max(np.abs(hs)) > 0.6 * mu1:
                status = 'fell'; N_exit = n; break
        else:
            ex = False
            for tt, hh in zip(ts, hs):
                H, e, R = bgf(tt)
                if abs(hh) / MR > min(X.a_sp(R / MR ** 2, Tn(tt) / MR), AMAX):
                    ex = True; N_exit = float(tt); break
            if ex:
                status = 'fell'; break
        y = list(sol.y[:, -1]); n = n1
        H, e, R = bgf(n)
        E = 0.5 * (H * y[1]) ** 2 + float(V(np.array([y[0]]), R, Tn(n))[0])
        if abs(y[0]) < fl['h_bar'] and E < fl['V_bar'] and (osc_bg is None or n > osc_bg['N_post'][-1]):
            status = 'safe'; break
        if float(np.max(np.abs(hs))) < 0.5 * fl['h_bar'] and (osc_bg is None or n > osc_bg['N_post'][-1]):
            status = 'safe'; break          # V1: a whole chunk inside half the flat barrier (amplitude criterion)
        if time.time() - t_start > T_GUARD:
            status = 'stuck'; break
    return dict(status=status, N=n, N_exit=N_exit, h=y[0])


def h_crit(V, X, H_end, g0, th, fl, osc_bg=None, rule='U', mu1=None, iters=10, lo=1e9):
    MR = SL.MR
    if rule == 'smr':
        hi = 0.5 * mu1
    else:
        hi = 0.999 * min(X.a_sp(3 * (H_end / MR) ** 2, 0.0), AMAX) * MR
    r = run_post(V, X, H_end, g0, hi, th, fl, osc_bg, rule, mu1)
    if r['status'] == 'safe':
        return dict(h_crit=hi, bound='>= start of exit (a_sp at the end)' if rule != 'smr' else '>= EFT edge', runs=1,
                    N_exit=None)
    r_lo = run_post(V, X, H_end, g0, lo, th, fl, osc_bg, rule, mu1)
    if r_lo['status'] != 'safe':
        return dict(h_crit=lo, bound='<= 1e9 GeV', lo_status=r_lo['status'], runs=2, N_exit=r_lo['N_exit'])
    a, b = math.log(lo), math.log(hi); n = 2; Nx = r['N_exit']; st_hi = r['status']
    for _ in range(iters):
        m = 0.5 * (a + b); n += 1
        rr = run_post(V, X, H_end, g0, math.exp(m), th, fl, osc_bg, rule, mu1)
        if rr['status'] == 'safe':
            a = m
        else:
            b = m; Nx = rr['N_exit']; st_hi = rr['status']
    return dict(h_crit=math.exp(0.5 * (a + b)), bound='bisection', ln_width=b - a, runs=n, N_exit=Nx, fail_status=st_hi)


def survival(hc, sp, H_end, N_obs, N_exit, xi_end):
    """u and the margin for the three spread readings (s.2.4): BD (central: all modes x < 1 at the end, patches = Hubble
    patches at the end, e^{3 N_obs}); SH (modes still super-horizon at the exit, x < e^{-N_exit/2}, patches at the exit);
    S0 (the brief's formula 0.143-type, sqrt(3/(8 pi^2 12 xi)) H_end)."""
    out = {}
    s_bd = math.sqrt(var_below(sp, 1.0))
    u = hc ** 2 / (2 * s_bd ** 2)
    out['BD'] = dict(sigma=s_bd, sigma_over_Hend=s_bd / H_end, u=u, need=3 * N_obs, margin=u - math.log1p(u) - 3 * N_obs)
    if N_exit is not None:
        xc = math.exp(-0.5 * N_exit)
        s_sh = math.sqrt(var_below(sp, xc))
        u2 = hc ** 2 / (2 * s_sh ** 2)
        out['SH'] = dict(x_c=xc, sigma=s_sh, u=u2, need=3 * N_obs + 3 * math.log(xc),
                         margin=u2 - math.log1p(u2) - (3 * N_obs + 3 * math.log(xc)))
    s0 = math.sqrt(3 / (8 * PI ** 2 * 12 * xi_end)) * H_end
    u0 = hc ** 2 / (2 * s0 ** 2)
    out['S0'] = dict(sigma=s0, u=u0, margin=u0 - math.log1p(u0) - 3 * N_obs)
    return out


# ============================================================================================ workers ctl, D_<k>_<H>, K1
def worker_ctl(selftest=False):
    """controls C1 (SMR reproduction), C2 (IH-R k = 1), C4 (thermal J(0)); then, with the X tables, Q1 per matching
    (flat/curved/thermal barrier of V_U, departure from V_SM, a_sp table, thermal-mass ratio) and C3."""
    MR = sm_setup(); jsplines()
    M = matchings()
    out = dict(MR=MR, matchings=M, controls={})
    # C4
    c4 = dict(JB0=float(JB(0.0)), JF0=float(JF(0.0)))
    c4['PASS'] = bool(abs(c4['JB0'] + PI ** 4 / 45) < 1e-8 and abs(c4['JF0'] - 7 * PI ** 4 / 360) < 1e-8)
    out['controls']['C4'] = c4
    # C2: IH-R k = 1: B(H_max) = 180 with IH-R's xi, flat barrier 5.93e11, Lambda_I 1.27e11
    ihrx = IC.load(IHRW / 'out' / 'ihr_xi.json')['k']['1']; ihr = IC.load(IHRW / 'out' / 'ihr_sm.json')['k']['1']
    m = M['RI_k1']
    p = SL.Profile(m['x'], ihrx['xi_eff'], 'i', lam_x=m['lam'])
    V = UV(p)
    Hm = ihr['H_max']
    st = SL.stationary(lambda h: V(h, 12 * Hm * Hm, 0.0), IC.H_LO_FAC * Hm, IC.H_HI_FAC * p.mu1)
    B = 8 * PI * PI * st['dV'] / (3 * Hm ** 4) if st['dV'] and not math.isinf(st['dV']) else st['dV']
    fb = flat_barrier(V, p.mu1)
    c2 = dict(H_max_rec=Hm, B_at_Hmax=B, h_bar=fb['h_bar'], Lambda_I=p.lambda_I())
    c2['PASS'] = bool(B is not None and abs(B / 180 - 1) < 0.01 and abs(fb['h_bar'] / 5.93e11 - 1) < 0.02
                      and abs(c2['Lambda_I'] / 1.27e11 - 1) < 0.02)
    out['controls']['C2'] = c2
    log(f'C2 IH-R k = 1: B(H_max {Hm:.6e}) = {B:.4g} (180); flat barrier {fb["h_bar"]:.4e} (5.93e11); Lambda_I '
        f'{c2["Lambda_I"]:.4e} (1.27e11): PASS {c2["PASS"]}; C4 {c4}')
    # C1: SMR's Q3 h_crit at RI_k1 H_* = 0.35, 0.42 (SMR's model: H_end = H_*/2, T_RH as SMR, its sigma formula)
    smr = jload(SMRD / 'smr_part_sm.json')
    c1 = []
    xiA = smr['Q2_EFT']['RI_k1']['xi_A']
    p1 = SL.Profile(m['x'], xiA, 'i', lam_x=m['lam'])
    V1 = UV(p1, mode='smr')
    fl1 = flat_barrier(V1, p1.mu1)
    for hs in ((0.35, 0.42) if not selftest else (0.35,)):
        row = [r for r in smr['Q3']['rows'] if r['matching'] == 'RI_k1' and abs(r['H_star'] - hs) < 1e-9][0]
        He = 0.5 * hs * MR
        nu = math.sqrt(9 / 4 - 12 * row['xi_end'])
        th = thermal_history(He, row['TRH_used'], 2 * hs * MR, 'TI')
        th['N_peak'] = 0.0      # SMR applied its test from N = 0
        hc = h_crit(V1, None, He, -(1.5 - nu), th, fl1, rule='smr', mu1=p1.mu1, iters=12)
        c1.append(dict(H_star=hs, h_crit=hc['h_crit'], h_crit_smr=row['hc_hi']['h_crit'],
                       rel=abs(hc['h_crit'] / row['hc_hi']['h_crit'] - 1)))
        log(f'C1 SMR reproduction RI_k1 H_* {hs}: h_crit {hc["h_crit"]:.4e} vs SMR {row["hc_hi"]["h_crit"]:.4e}')
    out['controls']['C1'] = dict(rows=c1, PASS=bool(all(r['rel'] < 0.02 for r in c1)))
    if selftest:
        jdump(part_name('ctl'), dict(out, done=True))
        return out
    jdump(part_name('ctl'), out)
    # ---- Q1 with the X tables
    wait_for([f'X{x:g}{p_}' for x in (0.5, 1.0, 2.0) for p_ in 'ab'])
    Q1 = {}
    for nm, m in M.items():
        xi = xi_of(m)
        pr = SL.Profile(m['x'], xi, 'i', lam_x=m['lam'])
        X = XTab(m['x_X'], m['lam'], m['x'])
        Vu = UV(pr, X); Vs = UV(pr)
        fu = flat_barrier(Vu, pr.mu1); fs = flat_barrier(Vs, pr.mu1)
        # departure scale: first a where |V_U - V_SM| > 0.1 |V_SM| (flat)
        ag = np.geomspace(1e-3, 1.4, 400)
        vu = Vu(ag * MR, 0.0, 0.0); vs = Vs(ag * MR, 0.0, 0.0)
        dep = next((float(a) for a, u_, s_ in zip(ag, vu, vs) if abs(u_ - s_) > 0.1 * abs(s_)), None)
        prof_rows = [dict(a=float(a), V_U=float(Vu(np.array([a * MR]), 0.0, 0.0)[0] / MR ** 4),
                          V_SM=float(Vs(np.array([a * MR]), 0.0, 0.0)[0] / MR ** 4),
                          dlam=float(4 * (Vu(np.array([a * MR]), 0.0, 0.0)[0] - Vs(np.array([a * MR]), 0.0, 0.0)[0]) / (a * MR) ** 4))
                     for a in (0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5)]
        # C3: interpolation of W at off-grid points (R = 0)
        v00 = [v for v in X.A['valleys'] if v['R'] == 0.0 and v['T'] == 0.0][0]
        c3 = []
        for r in X.A.get('offgrid_R0', []):
            a = r['a']; w_dir = r['dV'] - float(X.Q(a)); w_sp = float(X.W(np.array([a]), 0.0)[0])
            c3.append(dict(a=a, W_direct=w_dir, W_spline=w_sp, err=abs(w_sp - w_dir), scale=abs(r['dV'])))
        c3pass = bool(all(c['err'] <= max(0.01 * c['scale'], 1e-12) for c in c3))
        # thermal-mass coefficient at small a: X (all states) vs SMR's SM states
        T = 1e11; a = 1e-5
        cX = 2 * float(X.DVT(np.array([a]), T / MR)[0]) / (a * a * (T / MR) ** 2)
        Vsm_th = UV(pr, mode='smr')
        cS = 2 * float(Vsm_th(np.array([a * MR]), 0.0, T)[0] - Vs(np.array([a * MR]), 0.0, T)[0]) / ((a * MR) ** 2 * T * T)
        # barrier of V_U at R = 3 H^2 and T for H_end = 0.17 m_R (illustration of the curved/thermal pieces)
        curved = []
        for (R, T_) in ((3 * (0.17 * MR) ** 2, 0.0), (3 * (0.05 * MR) ** 2, 0.0), (0.0, 0.05 * MR), (0.0, 0.15 * MR)):
            st = SL.stationary(lambda h: Vu(h, R, T_), 1e6, 0.99 * min(X.a_sp(R / MR ** 2, T_ / MR), AMAX) * MR)
            curved.append(dict(R_mR2=R / MR ** 2, T_mR=T_ / MR, a_sp=X.a_sp(R / MR ** 2, T_ / MR), kind=st['kind'],
                               h_bar=st['h_bar'], V_bar=st['V_bar']))
        Q1[nm] = dict(xi=xi, mu_m=pr.mu1, Lambda_I=pr.lambda_I(), flat_U=fu, flat_SM=fs, departure_a=dep,
                      A_X=X.A_X, B_X=X.B_X, C_X=X.C_X, fit_resid=X.fit_resid, dlam_inf=X.dlam_inf, a_h=X.a_h,
                      a_sp=X.asp.tolist(), R_GRID=R_GRID, TSP_GRID=TSP_GRID, profile=prof_rows, C3=dict(rows=c3, PASS=c3pass),
                      cT_X=cX, cT_SM=cS, cT_ratio=cX / cS, curved_thermal=curved)
        log(f'Q1 {nm}: xi {xi:+.5f}; flat V_U barrier h_bar {fu["h_bar"]} (V_SM {fs["h_bar"]}); departure a {dep}; '
            f'X fit A {X.A_X:+.5e} B {X.B_X:+.4e} C {X.C_X:+.3e} (resid {X.fit_resid:.1e}); dlam_inf {X.dlam_inf:+.5f}; '
            f'a_sp(R, T) {np.round(X.asp, 4).tolist()}; c_T X/SM {cX:.4f}/{cS:.4f}; C3 {c3pass}')
        for c in curved:
            log(f'    R {c["R_mR2"]:.4f} m_R^2, T {c["T_mR"]:.3f} m_R: a_sp {c["a_sp"]:.4f}; {c["kind"]} h_bar {c["h_bar"]}')
    out['Q1'] = Q1
    out['done'] = True
    out['sec'] = round(time.time() - T0, 1)
    jdump(part_name('ctl'), out)
    log('ctl done')
    return out


def worker_dyn(nm, hs, selftest=False):
    """Q2-Q4 for one matching and H_*: spreads, h_crit over T_RH x thermalisation (E model), and the readings."""
    MR = sm_setup(); jsplines()
    M = matchings(); m = M[nm]
    wait_for(['bg'] + [f'X{m["x_X"]:g}{p_}' for p_ in 'ab'])
    BG = {r['kind'] + f'{r["H_star"]:g}': r for r in jload(HERE / part_name('bg'))['rows']}
    X = XTab(m['x_X'], m['lam'], m['x'])
    xA = jload(HERE / part_name('X1a')) if (HERE / part_name('X1a')).exists() else {}
    out = dict(matching=nm, H_star=hs, rows=[], spreads={})
    kinds = ('E', 'T') if nm == 'RI_k1' else ('E',)
    xis = {'i': xi_of(m)}
    if nm == 'RI_k1':
        xis['ii'] = xi_of(m, 'ii')
        if xA.get('F2_iii'):
            xis['iii'] = xi_of(m, 'iii', xA['F2_iii']['dLtau'])
    out['xi'] = xis
    profs = {r: SL.Profile(m['x'], xv, 'i', lam_x=m['lam']) for r, xv in xis.items()}
    for kind in kinds:
        if f'{kind}{hs:g}' not in BG:
            continue
        b = BG[f'{kind}{hs:g}']; bg = load_bg(kind, hs)
        He = b['H_end']
        for rd, pr in profs.items():
            if (kind == 'T' or selftest) and rd != 'i':
                continue
            xi_end = float(pr.at(min(0.5 * math.log(12 * He * He), pr.t1))['xi'])
            sp = spread(bg, xi_end)
            out['spreads'][f'{kind}|{rd}'] = dict(xi_end=xi_end, x=sp['x'], P=sp['P'], g=sp['g'], H_end=He,
                                                  sigma_BD=math.sqrt(var_below(sp, 1.0)),
                                                  sigma_BD_over_Hend=math.sqrt(var_below(sp, 1.0)) / He,
                                                  sigma_S0_over_Hend=math.sqrt(3 / (8 * PI ** 2 * 12 * xi_end)))
            log(f'{nm} H_* {hs} {kind} xi({rd}) {xi_end:+.5f}: sigma_BD/H_end {out["spreads"][f"{kind}|{rd}"]["sigma_BD_over_Hend"]:.4f} '
                f'(S0 {out["spreads"][f"{kind}|{rd}"]["sigma_S0_over_Hend"]:.4f}); h\'/h {sp["g"]:+.4f}')
            V = UV(pr, X)
            fl = flat_barrier(V, pr.mu1)
            ceil = trh_ceiling(He)
            plan = []
            if rd == 'i':
                trhs = TRH_LIST if not selftest else (1e10,)
                for T_RH in trhs:
                    for tm in (THERM if not selftest else ('TD',)):
                        if tm == 'T0' and T_RH != TRH_LIST[0]:
                            continue
                        plan.append((T_RH, tm, None, False))
                if nm in ('RI_k1', 'RI_k2') and kind == 'E' and not selftest:
                    for tm in ('TD', 'TI'):
                        plan.append((1e10, tm, None, True))           # OFF variant
                        plan.append(('ceil', tm, None, True))
                if nm == 'RI_k1' and kind == 'E' and not selftest:
                    for tm in ('TD', 'TI'):
                        plan.append((1e10, tm, 'osc', False))
            else:
                plan = [(1e10, 'TD', None, False), (1e10, 'TI', None, False)]
            for T_RH, tm, osc, off in plan:
                trh = ceil if T_RH == 'ceil' else T_RH
                if trh > ceil:
                    continue
                th = thermal_history(He, trh, b['m_phi'], tm)
                Vv = UV(pr, X, off=off)
                flv = flat_barrier(Vv, pr.mu1) if off else fl
                t1 = time.time()
                hc = h_crit(Vv, X, He, sp['g'], th, flv, osc_bg=(bg if osc else None))
                No = n_obs(b['H_star_GeV'], He, trh)
                sv = survival(hc['h_crit'], sp, He, No, hc.get('N_exit'), xi_end)
                row = dict(kind=kind, xi_reading=rd, T_RH=trh, T_RH_tag=str(T_RH), therm=tm, osc=bool(osc), off=off,
                           T_peak=th['T_peak'], N_peak=th['N_peak'], T_inst_max=th['T_inst_max'], N_obs=No, hc=hc,
                           h_crit_mR=hc['h_crit'] / MR, surv=sv, survives=bool(sv['BD']['margin'] >= 0), sec=round(time.time() - t1, 1))
                out['rows'].append(row)
                log(f'{nm} H_* {hs} {kind} xi {rd} T_RH {trh:.3e} {tm}{" osc" if osc else ""}{" OFF" if off else ""}: T_peak '
                    f'{th["T_peak"]:.3e} at N {th["N_peak"]:.2f}; h_crit {hc["h_crit"]:.4e} ({hc["h_crit"] / MR:.4f} m_R, {hc["bound"]}, '
                    f'exit N {hc.get("N_exit")}); N_obs {No:.2f}; u_BD {sv["BD"]["u"]:.4g} need {sv["BD"]["need"]:.1f} -> margin '
                    f'{sv["BD"]["margin"]:+.1f} {"SURVIVES" if row["survives"] else "fails"}'
                    + (f'; SH u {sv["SH"]["u"]:.4g} margin {sv["SH"]["margin"]:+.1f}' if 'SH' in sv else '')
                    + f'; S0 u {sv["S0"]["u"]:.4g} ({row["sec"]} s)')
                jdump(part_name(f'D_{nm}_{hs:g}'), out)
    out['done'] = True
    out['sec'] = round(time.time() - T0, 1)
    jdump(part_name(f'D_{nm}_{hs:g}'), out)
    log(f'D_{nm}_{hs:g} done')
    return out


def worker_k1(selftest=False):
    """Q4's low-scale K1 history with xi_t = 0 (DISPOSITIONS_SMR S6): H_* = H_K1 = m_phi / 2, H_end = H_* / 2 (stated
    model), matter-dominated decay to T_RH = 5.617e8 GeV, spread = exact de Sitter Bunch-Davies at H_end (x < 1), the
    three thermalisation models, the three matchings."""
    MR = sm_setup(); jsplines()
    M = matchings()
    wait_for([f'X{x:g}{p_}' for x in (0.5, 1.0, 2.0) for p_ in 'ab'])
    out = dict(rows=[])
    Hs = K1_MPHI / 2; He = 0.5 * Hs
    for nm, m in M.items():
        X = XTab(m['x_X'], m['lam'], m['x'])
        pr = SL.Profile(m['x'], xi_of(m), 'i', lam_x=m['lam'])
        V = UV(pr, X); fl = flat_barrier(V, pr.mu1)
        xi_end = float(pr.at(0.5 * math.log(12 * He * He))['xi'])
        Ng = np.linspace(-20, 0, 400)
        bgK = dict(N_inf=Ng, H_inf=He * np.ones_like(Ng), eps_inf=np.zeros_like(Ng))
        sp = spread(bgK, xi_end)
        for tm in THERM:
            th = thermal_history(He, K1_TRH, K1_MPHI, tm)
            hc = h_crit(V, X, He, sp['g'], th, fl, lo=1e5)
            No = n_obs(Hs, He, K1_TRH)
            sv = survival(hc['h_crit'], sp, He, No, hc.get('N_exit'), xi_end)
            out['rows'].append(dict(matching=nm, therm=tm, xi_end=xi_end, H_end=He, flat=fl, hc=hc, N_obs=No, surv=sv,
                                    survives=bool(sv['BD']['margin'] >= 0)))
            log(f'K1 {nm} {tm}: xi {xi_end:+.4f}; sigma_BD {sv["BD"]["sigma"]:.3e}; h_crit {hc["h_crit"]:.4e} ({hc["bound"]}); '
                f'h_bar {fl["h_bar"]:.3e}; u {sv["BD"]["u"]:.4g} margin {sv["BD"]["margin"]:+.1f}')
            jdump(part_name('K1'), out)
            if selftest:
                break
        if selftest:
            break
    out['done'] = True
    jdump(part_name('K1'), out)
    log('K1 done')
    return out


# ============================================================================================ driver and score
def all_workers():
    w = [f'X{x:g}{p}' for x in (0.5, 1.0, 2.0) for p in 'ab'] + ['bg', 'ctl', 'K1']
    w += [f'D_{nm}_{hs:g}' for nm in MATCH for hs in HSTAR]
    return w


def run2_workers():
    return ['K1'] + [f'D_{nm}_{hs:g}' for nm in MATCH for hs in HSTAR]


def score(W):
    """PROTOCOL s.5. A cell (matching, therm, H_*, T_RH) of the E model, xi reading (i), spread BD, central construction
    (not OFF, averaged R) survives if margin >= 0. PIX-SURVIVES: at RI_k1 with TD some H_* survives at >= 2 T_RH values
    adjacent in TRH_LIST (with T0's single row standing for every T_RH). PIX-CONDITIONAL: not SURVIVES, but some cell of
    the grid (any matching, any thermalisation model, any H_*, any T_RH) survives. PIX-FAILS: no cell survives."""
    cells = {}
    for nm in MATCH:
        for hs in HSTAR:
            D = W.get(f'D_{nm}_{hs:g}')
            if not D:
                continue
            for r in D['rows']:
                if r['kind'] != 'E' or r['xi_reading'] != 'i' or r['osc'] or r['off']:
                    continue
                tags = list(TRH_LIST_STR) if r['therm'] == 'T0' else [r['T_RH_tag']]
                for tg in tags:
                    cells[(nm, r['therm'], hs, tg)] = bool(r['survives'])
    res = dict(n_cells=len(cells), surviving=[list(k) for k, v in cells.items() if v])
    cen = []
    for hs in HSTAR:
        ok = [cells.get(('RI_k1', 'TD', hs, tg), False) for tg in TRH_LIST_STR]
        if any(ok[i] and ok[i + 1] for i in range(len(ok) - 1)):
            cen.append(hs)
    res['central_H_pass'] = cen
    if not cells:
        res['word'] = 'INCOMPLETE'
    elif cen:
        res['word'] = 'PIX-SURVIVES'
    elif res['surviving']:
        res['word'] = 'PIX-CONDITIONAL'
    else:
        res['word'] = 'PIX-FAILS'
    return res


TRH_LIST_STR = tuple(str(t) for t in TRH_LIST)


def driver():
    procs = []
    env = dict(os.environ)
    for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        env[k] = '1'
    for w in run2_workers():
        fo = open(HERE / f'pix_run3_{w}.log', 'w', encoding='utf-8', newline='\n')
        procs.append((w, fo, subprocess.Popen([sys.executable, '-B', '-u', str(pathlib.Path(__file__)), '--worker', w],
                                               stdout=fo, stderr=subprocess.STDOUT, env=env, cwd=str(HERE))))
        log(f'launched worker {w}')
    for w, fo, p in procs:
        rc = p.wait(); fo.close(); log(f'worker {w} exit {rc}')
    out = dict(script_sha256=sha(__file__), frozen_prefix=FROZEN_PREFIX, workers={})
    lines = []
    for w in all_workers():
        lines.append(f'================================ worker {w}\n')
        lines.append((HERE / (f'pix_run3_{w}.log' if w in run2_workers() else f'pix_run1_{w}.log')).read_text(encoding='utf-8'))
        fj = HERE / part_name(w)
        out['workers'][w] = jload(fj) if fj.exists() else None
    out['verdict'] = score(out['workers'])
    out['sec'] = round(time.time() - T0, 1)
    (HERE / 'pix_output.json').write_text(json.dumps(jclean(out), indent=1), encoding='utf-8', newline='\n')
    lines.append('================================ verdict\n' + json.dumps(jclean(out['verdict']), indent=1) + '\n')
    (HERE / 'pix_run3_output.txt').write_text(''.join(lines), encoding='utf-8', newline='\n')
    log(f'VERDICT {out["verdict"]["word"]}')


def worker(name, selftest=False):
    log(f'worker {name} start; script sha256 {sha(__file__)}; tag {TAG}')
    if name.startswith('X'):
        worker_x(float(name[1:-1]), name[-1], selftest)
    elif name == 'bg':
        worker_bg(selftest)
    elif name == 'ctl':
        worker_ctl(selftest)
    elif name == 'K1':
        worker_k1(selftest)
    elif name.startswith('D_'):
        parts = name[2:].rsplit('_', 1)
        worker_dyn(parts[0], float(parts[1]), selftest)


if __name__ == '__main__':
    if '--selftest' in sys.argv:
        worker(sys.argv[sys.argv.index('--selftest') + 1], selftest=True)
    elif '--worker' in sys.argv:
        worker(sys.argv[sys.argv.index('--worker') + 1])
    else:
        assert FROZEN_PREFIX is not None, 'freeze first'
        driver()
