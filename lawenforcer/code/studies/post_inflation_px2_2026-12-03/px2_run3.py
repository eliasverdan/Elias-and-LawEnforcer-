"""Scoping PX2 (PROTOCOL_PX2.txt): completing the after-inflation computation for D5 in case A (xi_t = 0, xi_d = 1/6).

T1 heavy states' curved one-loop R-terms along the X valley (folded into V_U as V_U'), T2 the RG scale for R < 0,
T3 the full pessimistic combination at RI k = 1, T4 the T-model h_crit and the instantaneous-thermalisation edge,
T5 RI k = 1/2 and k = 2 at the H_* PIX did not run.

Usage:  py -3.11 -B px2.py                    the scored run (driver: pool of 6 processes; px2_run1_output.txt,
                                              px2_output.json, verdict by score())
        py -3.11 -B px2.py --task NAME        one task in probe mode (pre-freeze timing; writes into probe/)
Read-only imports: Scoping PIX's pix_run2.py (its V_U, X tables, backgrounds, spreads, patch dynamics, survival) and,
through it, Check IH's SM library, Check VC's X engine (G caches from HSL's folder). Writes only into this folder.
"""
import hashlib
import json
import math
import multiprocessing as mp
import os
import pathlib
import sys
import time

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parent
PIXD = NOTES / 'post_inflation_pix_2026-12-03'
if str(PIXD) not in sys.path:
    sys.path.insert(0, str(PIXD))
import pix_run2 as P   # noqa: E402  (read-only; its import checks PIX's own frozen prefix)

MARK = b'---- END OF FROZEN PREFIX ----'
FROZEN_PREFIX = '9ed253a1a1dacfb8aaba60b07e6d7efec3cd6467fb36cbe2f2970d872ed3985c'      # set at the freeze: sha256 of PROTOCOL_PX2.txt's bytes before the marker
if FROZEN_PREFIX is not None:
    _b = (HERE / 'PROTOCOL_PX2.txt').read_bytes()
    assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == FROZEN_PREFIX, 'PROTOCOL_PX2 prefix changed'
TAG = 'run3' if FROZEN_PREFIX is not None else 'probe'
P.T_GUARD = 240.0 if FROZEN_PREFIX is not None else P.T_GUARD   # V1 (module level: pool children too)
RUN3 = True   # DEVIATIONS_PX2.txt V2: T3/T4 on the averaged background + measured osc correction; run-2 osc rows kept
RUN2 = True   # DEVIATIONS_PX2.txt V1: smooth dW in (R, ln a), guard 240 s, run-1 T1 tables and no-T1 control rows reused
OUTD = HERE if TAG in ('run1', 'run2', 'run3') else HERE / 'probe'
CACHE = HERE / 'cache'
CACHE.mkdir(exist_ok=True)

# ------------------------------------------------------------------------------------------- constants (PROTOCOL s.3)
NPROC = 6
HSTAR = (0.3468, 0.38, 0.42, 0.4515)
TRH3 = (1e10, 3e10, 1e11, 1.5e11, 2e11, 'ceil')
TRH_TI = (5.617e8, 1e9, 1e10)
ALPHA_C, ALPHA_P = 0.03, 0.01
R_T1 = {'T1a': (0.0, 0.04, 0.1, 0.2), 'T1b': (-0.1, -0.04, 0.4)}      # valley R values (m_R^2), T = 0
R_SMALL = (-0.01, 0.01, 0.04, 0.1, 0.2, 0.4, 0.8, 1.6, 2.4)          # small-a coefficient c(R)
A_SMALL = (0.01, 0.02)
ENV_PTS = ((0.1, 0.2), (0.1, 0.5), (0.1, 0.9), (0.4, 0.5))           # (R, a): full re-minimisation (envelope control)
BUDGET = 1.25 * 3600      # s after the driver's start: cells not started by then are reported 'not run (budget)'
WAIT_T1 = 3.0 * 3600
T0 = time.time()
K64 = P.K64


def log(m):
    print(f'[{time.time() - T0:7.1f} s] {m}', flush=True)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def jdump(fn, obj):
    (OUTD / fn).write_text(json.dumps(P.jclean(obj), indent=1), encoding='utf-8', newline='\n')


def jload(p):
    return json.loads(pathlib.Path(p).read_text(encoding='utf-8'))


# ============================================================================================ T1: heavy curved R-terms
def t1_task(part):
    """PROTOCOL s.2.1. On PIX's X engine at x = 1 (convention F, jointly retuned), the 4-plet-held valley y(a; R) at T = 0
    (tree curvature term case A, as PIX), and on it the heavy-only (convention H) curved-minus-flat one-loop potential
    dVR(y; R) = sum_heavy [curved CW - flat CW] with M^2 = m^2 + (xi - 1/6) R (scalars, per-field xi: triplet blocks R, L 0,
    bidoublet P and Sigma S 1/6, via the projected shift matrix), m^2 + R/12 (x3, c 5/6), m^2 + R/12 (x1, c 3/2),
    m^2 - R/6 (x-1, c 3/2) (vectors), m^2 + R/12 (Weyl fermions, x-2, c 3/2) - the record's V1_shifted forms."""
    P.engine_setup()
    VC = P.VC; np = P.np
    from scipy.optimize import minimize
    DIM = VC.DIM
    Sb = VC.Sub(1.0, log=log)
    Sb.retune_joint('F')
    y0 = Sb.y_fv.copy(); yl = Sb.y_light.copy()
    wd, Ud = np.linalg.eigh(Sb.doublet_hessian('F'))
    L4 = np.zeros((DIM, 4)); L4[2:, :] = Ud[:, :4]
    Q = np.linalg.qr(np.column_stack([L4, np.eye(DIM)]))[0][:, 4:DIM]
    wA = np.full(DIM, P.XI_CONF); wA[0] = wA[1] = 0.0
    C = VC.C
    off = {}; o = 0
    for nm, nc in C.fields:
        off[nm] = o; o += 2 * nc
    xi_f = np.full(VC.N, P.XI_CONF)
    for b in ('R', 'L'):
        xi_f[off[b]:off[b] + 2 * dict(C.fields)[b]] = 0.0
    Qs, Qv, Qf = Sb.Qs, Sb.Qv, Sb.Qf
    Dsh = Qs.T @ ((xi_f - P.XI_CONF)[:, None] * Qs)
    mu2 = Sb.mu2

    def cw(m2, c, n):
        m2 = np.asarray(m2, float); m2 = m2[np.abs(m2) > 1e-30]
        return n * K64 * float(np.sum(m2 * m2 * (np.log(np.abs(m2) / mu2) - c)))

    def dcw(m2, c, n):
        m2 = np.asarray(m2, float); out = np.zeros_like(m2); k = np.abs(m2) > 1e-30
        out[k] = n * K64 * m2[k] * (2 * np.log(np.abs(m2[k]) / mu2) - 2 * c + 1)
        return out

    def dVR(y, R, grad=False):
        """heavy-only curved minus flat one-loop part, split (scalar, vector, fermion); optional gradient in y."""
        Ms = Sb.Ms(y); Ms_ = Qs.T @ Ms @ Qs; Ms_ = 0.5 * (Ms_ + Ms_.T)
        U = Sb.Uv(y); Mv_ = Qv.T @ (U.T @ U) @ Qv; Mv_ = 0.5 * (Mv_ + Mv_.T)
        MFs = Sb.MF(y); As = [q.conj().T @ (F @ F.conj().T) @ q for F, q in zip(MFs, Qf)]
        if grad:
            ws0, Vs0 = VC.eigh_robust(Ms_); wsR, VsR = VC.eigh_robust(Ms_ + R * Dsh); wv, Vv = VC.eigh_robust(Mv_)
            fl = [VC.eigh_robust(0.5 * (A + A.conj().T)) for A in As]
        else:
            ws0 = np.linalg.eigvalsh(Ms_); wsR = np.linalg.eigvalsh(Ms_ + R * Dsh); wv = np.linalg.eigvalsh(Mv_)
            fl = [(np.linalg.eigvalsh(0.5 * (A + A.conj().T)), None) for A in As]
        vs = cw(wsR, 1.5, 1) - cw(ws0, 1.5, 1)
        vv = cw(wv + R / 12, 1.5, 1) + cw(wv + R / 12, 5 / 6, 3) + cw(wv - R / 6, 1.5, -1) - cw(wv, 5 / 6, 3)
        vf = sum(cw(wf + R / 12, 1.5, -2) - cw(wf, 1.5, -2) for wf, _ in fl)
        if not grad:
            return vs, vv, vf
        fv = dcw(wv + R / 12, 1.5, 1) + dcw(wv + R / 12, 5 / 6, 3) + dcw(wv - R / 6, 1.5, -1) - dcw(wv, 5 / 6, 3)
        ff = [dcw(wf + R / 12, 1.5, -2) - dcw(wf, 1.5, -2) for wf, _ in fl]
        spA = dict(Vs=VsR, Vv=Vv, U=U, MFs=MFs, fl=fl)
        spB = dict(Vs=Vs0, Vv=Vv, U=U, MFs=MFs, fl=fl)
        g = Sb._grad_from(y, 'H', spA, dcw(wsR, 1.5, 1), fv, ff)
        g = g + Sb._grad_from(y, 'H', spB, -dcw(ws0, 1.5, 1), 0.0 * fv, [0.0 * f for f in ff])
        return vs, vv, vf, g

    def fRT(R, extra=False):
        def f(y):
            v, g = Sb.V_and_grad(y, 'F')
            v = v + 0.5 * R * float(wA @ (y * y)); g = g + R * wA * y
            if extra:
                a_, b_, c_, gg = dVR(y, R, grad=True)
                v = v + a_ + b_ + c_; g = g + gg
            return v, g
        return f

    def solve(f, a, z):
        def fz(zz):
            v, g = f(y0 + a * yl + Q @ zz)
            return v, Q.T @ g
        r = minimize(fz, z, jac=True, method='L-BFGS-B', options=dict(gtol=1e-12, ftol=1e-16, maxiter=4000))
        return r.x, float(r.fun), y0 + a * yl + Q @ r.x

    out = dict(part=part, s0=float(y0[0]), mt2=float(Sb.mt2), doublet_levels=wd.tolist(), valleys=[], small=[], env=[])
    log(f'T1 {part}: s0 {y0[0]:.8f}, m_t^2 {Sb.mt2:+.10f}; heavy dims Qs {Qs.shape[1]}, Qv {Qv.shape[1]}, '
        f'Qf {[q.shape[1] for q in Qf]}; shift-matrix trace {np.trace(Dsh):+.4f}')
    # gradient check of dVR (control C9)
    rng = np.random.default_rng(7)
    yt = y0 + 0.3 * yl + 0.01 * rng.standard_normal(DIM)
    a_, b_, c_, gg = dVR(yt, 0.3, grad=True)
    num = np.zeros(DIM)
    for i in range(DIM):
        e = np.zeros(DIM); e[i] = 1e-5
        num[i] = (sum(dVR(yt + e, 0.3)) - sum(dVR(yt - e, 0.3))) / 2e-5
    out['grad_check'] = dict(max_abs_err=float(np.max(np.abs(num - gg))), max_abs=float(np.max(np.abs(gg))))
    log(f'T1 gradient check: max |num - analytic| {out["grad_check"]["max_abs_err"]:.2e} (max |g| {out["grad_check"]["max_abs"]:.2e})')
    agrid = sorted(set(P.a_grid() + [P.AMAX]))
    rlist, rsmall, envp = R_T1[part], R_SMALL, ENV_PTS
    if TAG == 'probe':           # pre-freeze probe: reduced lists (timing and code test only)
        agrid = sorted(set(P.a_grid()[::6] + [P.AMAX])); rsmall = (-0.01, 0.01, 0.4); envp = ENV_PTS[:1]
    for R in rlist:
        f = fRT(R)
        z, Vb, yb = solve(f, 0.0, np.zeros(DIM - 4))
        b0 = dVR(yb, R)
        rows = []; prev = z
        for a in agrid:
            prev, v, y = solve(f, a, prev)
            vs, vv, vf = dVR(y, R)
            rows.append(dict(a=a, dV=v - Vb, s=float(y[0]), d2=float(y[2:] @ y[2:]), vs=vs - b0[0], vv=vv - b0[1], vf=vf - b0[2]))
        out['valleys'].append(dict(R=R, V_base=Vb, s_base=float(yb[0]), base=list(b0), rows=rows))
        rn = min(rows, key=lambda r: abs(r['a'] - 0.5))
        log(f'T1 {part} valley R {R:g}: {len(rows)} rows; dVR - dVR(0) at a = {rn["a"]:.4f}: {rn["vs"] + rn["vv"] + rn["vf"]:+.4e}')
        jdump(f'px2_{TAG}_part_{part}.json', out)
    if part == 'T1a':
        for R in rsmall:
            f = fRT(R)
            z, Vb, yb = solve(f, 0.0, np.zeros(DIM - 4))
            b0 = dVR(yb, R)
            qs = []
            for a in A_SMALL:
                z1, v, y = solve(f, a, z)
                d = dVR(y, R)
                qs.append([(d[i] - b0[i]) / (0.5 * a * a) for i in range(3)])
            c = [(4 * qs[0][i] - qs[1][i]) / 3 for i in range(3)]
            out['small'].append(dict(R=R, q=qs, c=c, c_tot=sum(c)))
            log(f'T1 small-a R {R:g}: c(R) = {sum(c):+.6e} (s {c[0]:+.3e}, v {c[1]:+.3e}, f {c[2]:+.3e}); c/R {sum(c) / R:+.6f}')
            jdump(f'px2_{TAG}_part_{part}.json', out)
    else:
        for R, a in envp:
            f0 = fRT(R); f1 = fRT(R, extra=True)
            zb0, Vb0, yb0 = solve(f0, 0.0, np.zeros(DIM - 4)); zb1, Vb1, yb1 = solve(f1, 0.0, zb0)
            z0, v0, ya = solve(f0, a, zb0); z1, v1, yb = solve(f1, a, z0)
            first = sum(dVR(ya, R)) - sum(dVR(yb0, R))
            full = (v1 - Vb1) - (v0 - Vb0)
            out['env'].append(dict(R=R, a=a, first_order=first, full=full, rel=abs(full - first) / max(abs(full), 1e-300)))
            log(f'T1 envelope R {R:g} a {a:g}: first-order {first:+.5e}, re-minimised {full:+.5e}')
            jdump(f'px2_{TAG}_part_{part}.json', out)
    out['done'] = True
    jdump(f'px2_{TAG}_part_{part}.json', out)
    log(f'T1 {part} done')
    return out


class T1Tab:
    """dW(a; R) = dVR(a; R) - dVR(0; R) - (R a^2 / 2) delta0 (m_R units), delta0 = the linear-in-R small-a coefficient
    (the threshold already inside xi_eff); and the inflationary shift dxi(R) = (c(R) - R delta0) / R."""

    def __init__(self, A, B):
        np = P.np
        from scipy.interpolate import CubicSpline
        sm = {round(s['R'], 6): s['c_tot'] for s in A['small']}
        self.delta0 = (sm[0.01] - sm[-0.01]) / 0.02
        parts = {}
        for s in A['small']:
            parts[round(s['R'], 6)] = s['c']
        self.delta0_parts = [(parts[0.01][i] - parts[-0.01][i]) / 0.02 for i in range(3)]
        vals = sorted(A['valleys'] + B['valleys'], key=lambda v: v['R'])
        self.Rs = [v['R'] for v in vals]
        self.sp = []; self.amin = []; self.amax = []
        Dm = []
        for v in vals:
            a = np.array([r['a'] for r in v['rows']])
            d = np.array([r['vs'] + r['vv'] + r['vf'] for r in v['rows']]) - 0.5 * v['R'] * a * a * self.delta0
            self.sp.append(CubicSpline(np.log(a), d / (a * a))); self.amin.append(a[0]); self.amax.append(a[-1])
            assert np.allclose(a, np.array([r['a'] for r in vals[0]['rows']]))
            Dm.append(d / (a * a))
        # V1 (run 2): one C2-smooth bicubic spline in (R, ln a) instead of linear-in-R interpolation (whose kinks at the
        # R nodes, crossed every oscillation of R, made the patch integration ~4x slower and hit the wall-time guard)
        from scipy.interpolate import RectBivariateSpline
        self.a_nodes = np.array([r['a'] for r in vals[0]['rows']])
        self.bis = RectBivariateSpline(np.array(self.Rs), np.log(self.a_nodes), np.array(Dm), kx=3, ky=3, s=0)
        pos = sorted((s['R'], (s['c_tot'] - s['R'] * self.delta0) / s['R']) for s in A['small'] if s['R'] > 0.02)
        self.xR = [0.0] + [r for r, _ in pos]; self.xD = [0.0] + [d for _, d in pos]

    def dW(self, a, R):
        np = P.np
        a = np.asarray(a, float)
        R = min(max(R, self.Rs[0]), self.Rs[-1])
        la = np.log(np.clip(a, self.a_nodes[0], self.a_nodes[-1]))
        return self.bis.ev(np.full(la.shape, R), la) * a * a

    def dxi(self, R):
        return float(P.np.interp(R, self.xR, self.xD))


# ============================================================================================ cells (T2-T5)
_G = {}


def init_proc():
    if not _G:
        _G['MR'] = P.sm_setup(); P.jsplines()
        _G['M'] = P.matchings()
        _G['BG'] = {r['kind'] + f'{r["H_star"]:g}': r for r in P.jload(PIXD / 'pix_part_bg.json')['rows']}
        _G['xA'] = P.jload(PIXD / 'pix_part_X1a.json')
        _G['X'] = {}; _G['prof'] = {}; _G['spread'] = {}; _G['fl'] = {}


class UV2(P.UV):
    """V_U' = V_U (PIX) with the RG-scale prescription for R (mu: 'pix' h^2 + R + T^2, 'abs' h^2 + |R| + T^2 (T2
    central), 'pos' h^2 + max(R, 0) + T^2 (T2 variant)), plus m_R^4 dW(a; R) when T1 is on."""

    def __init__(self, prof, X, t1=None, mu='abs'):
        super().__init__(prof, X)
        self.t1 = t1; self.mu = mu

    def vsm(self, h, R, T):
        np = P.np
        h = np.asarray(h, float); h2 = h * h
        Rm = abs(R) if self.mu == 'abs' else (max(R, 0.0) if self.mu == 'pos' else R)
        mu2 = h2 + Rm + T * T
        c = self.c_at(mu2)
        return (0.5 * c['xi'] * R * h2 + 0.25 * c['lam'] * h2 * h2 + P.SL.v1(h2, R, mu2, c, True)
                - P.SL.v1(0.0 * h2, R, mu2, c, True))

    def __call__(self, h, R, T):
        v = P.UV.__call__(self, h, R, T)
        if self.t1 is not None:
            a = P.np.abs(P.np.asarray(h, float)) / self.MR
            v = v + self.MR ** 4 * self.t1.dW(a, R / self.MR ** 2)
        return v


def thermal_history(H_end, T_RH, m_phi, model, alpha):
    """PIX's thermal_history with alpha_th as an argument (identical otherwise)."""
    np = P.np
    Ng = np.linspace(0.0, P.N_CAP + 1, 6001)
    Gam = math.sqrt(P.PI ** 2 * P.G_STAR / 90) * T_RH ** 2 / P.MP
    rho = 0.4 * (Gam / H_end) * 3 * P.MP ** 2 * H_end ** 2 * (np.exp(-1.5 * Ng) - np.exp(-4 * Ng))
    Ti = (30 * np.maximum(rho, 0.0) / (P.PI ** 2 * P.G_STAR)) ** 0.25
    if model == 'T0':
        Te = 0.0 * Ti
    elif model == 'TI':
        Te = Ti
    else:
        H = H_end * np.exp(-1.5 * Ng)
        rate = alpha ** 2 * Ti * np.sqrt(Ti / m_phi) / H
        I = np.concatenate([[0.0], np.cumsum(0.5 * (rate[1:] + rate[:-1]) * np.diff(Ng))])
        Te = (1 - np.exp(-I)) ** 0.25 * Ti
    ip = int(np.argmax(Te))
    return dict(N=Ng, T=Te, N_peak=float(Ng[ip]), T_peak=float(Te[ip]), T_inst_max=float(Ti.max()))


def spread_t1(bg, xi, t1):
    """PIX's spread() with m^2 = (xi + dxi(R)) R (T1's inflationary shift; R = 6 H^2 (2 - eps) in m_R^2 for dxi)."""
    np = P.np; brentq = P.brentq; solve_ivp = P.solve_ivp
    if t1 is None:
        return P.spread(bg, xi)
    MR = _G['MR']
    xs = np.geomspace(1e-4, 1.0, 33)
    N = bg['N_inf']; lnH = np.log(bg['H_inf']); ep = bg['eps_inf']
    He = float(np.exp(np.interp(0.0, N, lnH)))
    Hn = lambda n: float(np.exp(np.interp(n, N, lnH)))
    En = lambda n: float(np.interp(n, N, ep))
    Pw = []; g = None
    for x in xs:
        k = x * He

        def q_of(n):
            return k * math.exp(-n) / Hn(n)
        Ni = brentq(lambda n: q_of(n) - 200.0, N[0] + 0.5, 0.0)
        a = math.exp(Ni); h = 1.0 / (a * math.sqrt(2 * k)); q = q_of(Ni)
        y0 = [h, 0.0, -h, -h * q]

        def rhs(n, y):
            e = En(n); qq = q_of(n)
            Rm = 6 * (Hn(n) / MR) ** 2 * (2 - e)
            m = qq * qq + (xi + t1.dxi(Rm)) * 6 * (2 - e)
            return [y[2], y[3], -(3 - e) * y[2] - m * y[0], -(3 - e) * y[3] - m * y[1]]
        s = solve_ivp(rhs, (Ni, 0.0), y0, method='DOP853', rtol=1e-9, atol=1e-30)
        hr, hi, dr, di = s.y[:, -1]
        Pw.append(k ** 3 * (hr * hr + hi * hi) / (2 * P.PI ** 2))
        if g is None:
            g = (hr * dr + hi * di) / (hr * hr + hi * hi)
    return dict(x=np.asarray(xs), P=np.asarray(Pw), g=float(g), H_end=He)


def get_t1():
    if 'T1' not in _G:
        fa, fb = OUTD / 'px2_run1_part_T1a.json', OUTD / 'px2_run1_part_T1b.json'     # V1: run 1's T1 tables
        t = time.time()
        while True:
            ok = fa.exists() and fb.exists() and jload(fa).get('done') and jload(fb).get('done')
            if ok:
                break
            if time.time() - t > WAIT_T1:
                raise RuntimeError('T1 tables not ready')
            time.sleep(15)
        _G['T1'] = T1Tab(jload(fa), jload(fb))
    return _G['T1']


def run_cell(c):
    """one cell: c = dict(id, grp, nm, hs, kind, rd, alpha, bg ('osc'|'avg'), t1, mu, trh, tm)."""
    if time.time() - c['t_start'] > BUDGET:
        return dict(c, status='not run (budget)')
    init_proc()
    np = P.np; MR = _G['MR']
    t0 = time.time()
    m = _G['M'][c['nm']]
    b = _G['BG'][f'{c["kind"]}{c["hs"]:g}']; bgd = P.load_bg(c['kind'], c['hs']); He = b['H_end']
    if m['x_X'] not in _G['X']:
        _G['X'][m['x_X']] = P.XTab(m['x_X'], m['lam'], m['x'])
    X = _G['X'][m['x_X']]
    pk = (c['nm'], c['rd'])
    if pk not in _G['prof']:
        xi = P.xi_of(m, c['rd'], _G['xA']['F2_iii']['dLtau'])
        _G['prof'][pk] = (xi, P.SL.Profile(m['x'], xi, 'i', lam_x=m['lam']))
    xi, pr = _G['prof'][pk]
    t1 = get_t1() if c['t1'] else None
    xi_end = float(pr.at(min(0.5 * math.log(12 * He * He), pr.t1))['xi'])
    sk = (c['nm'], c['kind'], c['hs'], c['rd'], c['t1'])
    if sk not in _G['spread']:
        _G['spread'][sk] = spread_t1(bgd, xi_end, t1)
    sp = _G['spread'][sk]
    V = UV2(pr, X, t1=t1, mu=c['mu'])
    fk = (c['nm'], c['rd'])
    if fk not in _G['fl']:
        _G['fl'][fk] = P.flat_barrier(V, pr.mu1)
    fl = _G['fl'][fk]
    ceil = P.trh_ceiling(He)
    trh = ceil if c['trh'] == 'ceil' else float(c['trh'])
    if trh > ceil:
        return dict(c, status='above ceiling', T_RH=trh, ceil=ceil)
    th = thermal_history(He, trh, b['m_phi'], c['tm'], c['alpha'])
    hc = P.h_crit(V, X, He, sp['g'], th, fl, osc_bg=(bgd if c['bg'] == 'osc' else None))
    No = P.n_obs(b['H_star_GeV'], He, trh)
    sv = P.survival(hc['h_crit'], sp, He, No, hc.get('N_exit'), xi_end)
    out = dict(c, status='done', xi=xi, xi_end=xi_end, T_RH=trh, ceil=ceil, T_peak=th['T_peak'], N_obs=No, hc=hc,
               h_crit_mR=hc['h_crit'] / MR, sigma_over_Hend=sv['BD']['sigma_over_Hend'], u=sv['BD']['u'],
               need=sv['BD']['need'], margin=sv['BD']['margin'], survives=bool(sv['BD']['margin'] >= 0),
               g0=sp['g'], h_bar=fl['h_bar'], sec=round(time.time() - t0, 1))
    if t1 is not None:
        out['dxi_end'] = t1.dxi(6 * (He / MR) ** 2)
    return out


def control_c1c2():
    """PIX's C1 (SMR reproduction) and C2 (IH-R k = 1), PIX's code (worker_ctl) re-run."""
    init_proc()
    MR = _G['MR']; IC = P.IC; SL = P.SL; M = _G['M']
    ihrx = IC.load(P.IHRW / 'out' / 'ihr_xi.json')['k']['1']; ihr = IC.load(P.IHRW / 'out' / 'ihr_sm.json')['k']['1']
    m = M['RI_k1']
    p = SL.Profile(m['x'], ihrx['xi_eff'], 'i', lam_x=m['lam'])
    V = P.UV(p); Hm = ihr['H_max']
    st = SL.stationary(lambda h: V(h, 12 * Hm * Hm, 0.0), IC.H_LO_FAC * Hm, IC.H_HI_FAC * p.mu1)
    B = 8 * P.PI ** 2 * st['dV'] / (3 * Hm ** 4)
    smr = P.jload(P.SMRD / 'smr_part_sm.json')
    xiA = smr['Q2_EFT']['RI_k1']['xi_A']
    p1 = SL.Profile(m['x'], xiA, 'i', lam_x=m['lam'])
    V1 = P.UV(p1, mode='smr'); fl1 = P.flat_barrier(V1, p1.mu1)
    c1 = []
    for hs in (0.35, 0.42):
        row = [r for r in smr['Q3']['rows'] if r['matching'] == 'RI_k1' and abs(r['H_star'] - hs) < 1e-9][0]
        He = 0.5 * hs * MR
        nu = math.sqrt(9 / 4 - 12 * row['xi_end'])
        th = P.thermal_history(He, row['TRH_used'], 2 * hs * MR, 'TI'); th['N_peak'] = 0.0
        hc = P.h_crit(V1, None, He, -(1.5 - nu), th, fl1, rule='smr', mu1=p1.mu1, iters=12)
        c1.append(dict(H_star=hs, h_crit=hc['h_crit']))
    return dict(grp='CTL12', id='C1C2', status='done', C2_B=B, C1=c1)


# ============================================================================================ plan, driver, score
def plan():
    L = []

    def add(grp, **k):
        d = dict(nm='RI_k1', kind='E', rd='ii', alpha=ALPHA_C, bg='osc', t1=True, mu='abs', tm='TD')
        d.update(k); d['grp'] = grp
        d['id'] = f'{grp}|{d["nm"]}|{d["kind"]}|{d["hs"]:g}|{d["rd"]}|a{d["alpha"]:g}|{d["bg"]}|t1{int(d["t1"])}|{d["mu"]}|{d["tm"]}|{d["trh"]}'
        L.append(d)
    # controls (no T1): referee's repaired osc (reading i, |R|) and F2 (ii) averaged cells
    add('C3', hs=0.42, rd='i', t1=False, trh=1e11)
    add('C3', hs=0.42, rd='i', t1=False, trh=1e10)
    add('C4', hs=0.3468, bg='avg', t1=False, mu='pix', trh=1e11)
    add('C4', hs=0.4515, bg='avg', t1=False, mu='pix', trh=1e11)
    add('C4', hs=0.4515, bg='avg', t1=False, mu='pix', trh='ceil')
    # V2 (run 3): T3 central and full pessimistic on the AVERAGED background (osc only through the measured correction),
    # interleaved by H_*, decisive T_RH first; T1's isolated effect (AVG0 at 1e10; 1e11 = C4); T4 averaged; no T2V
    for hs in HSTAR:
        for trh in ('ceil', 1e11, 3e10, 1.5e11, 2e11, 1e10):
            add('T3C', hs=hs, bg='avg', trh=trh)
            add('T3P', hs=hs, bg='avg', rd='iii', alpha=ALPHA_P, trh=trh)
    for hs in (0.3468, 0.4515):
        add('AVG0', hs=hs, bg='avg', t1=False, trh=1e10)
    for hs in (0.3468, 0.4515):
        for trh in (1e11, 'ceil'):
            add('T4T', hs=hs, kind='T', bg='avg', trh=trh)
    for hs in (0.3468, 0.4515):
        for trh in TRH_TI:
            add('T4I', hs=hs, tm='TI', bg='avg', trh=trh)
    # T5 last (lowest priority)
    for nm, hss in (('RI_k0.5', (0.38, 0.42, 0.4515)), ('RI_k2', (0.3468, 0.38, 0.42))):
        for hs in hss:
            for trh in (1e11, 'ceil'):
                add('T5', nm=nm, hs=hs, bg='avg', t1=False, mu='pix', trh=trh)
    return L


def task(spec):
    if spec['grp'] == 'T1':
        try:
            r = t1_task(spec['part'])
            return dict(grp='T1', id=spec['part'], status='done', grad_check=r['grad_check'])
        except Exception as e:      # noqa: BLE001
            import traceback
            return dict(grp='T1', id=spec['part'], status='error', err=traceback.format_exc())
    if spec['grp'] == 'CTL12':
        return control_c1c2()
    try:
        r = run_cell(spec)
    except Exception:              # noqa: BLE001
        import traceback
        r = dict(spec, status='error', err=traceback.format_exc())
    return r


def fmt(r):
    if r.get('status') != 'done' or 'margin' not in r:
        return f'{r.get("id")}: {r.get("status")}' + (f' {r.get("err", "")[-600:]}' if r.get('status') == 'error' else '')
    return (f'{r["id"]}: xi {r["xi"]:.5f} T_RH {r["T_RH"]:.3e} T_peak {r["T_peak"]:.3e}; h_crit {r["h_crit_mR"]:.4f} m_R '
            f'({r["hc"]["bound"]}, exit N {r["hc"].get("N_exit")}); sigma/H_end {r["sigma_over_Hend"]:.4f}; u {r["u"]:.4g} '
            f'need {r["need"]:.1f} margin {r["margin"]:+.1f} {"SURVIVES" if r["survives"] else "fails"}'
            + (f'; dxi_end {r["dxi_end"]:+.2e}' if 'dxi_end' in r else '') + f' ({r["sec"]} s)')


def edge(rows, grid):
    """lower T_RH edge on a grid: the lowest grid T_RH from which every higher grid cell survives; log-interpolated zero
    of the margin between the last failing and the first surviving cell."""
    d = {str(r['trh']): r for r in rows if r.get('status') == 'done' and 'margin' in r}
    seq = [d.get(str(t)) for t in grid]
    if any(s is None for s in seq):
        seq = [s for s in seq if s is not None]
    if not seq:
        return dict(edge=None, note='no cells')
    ok = [s['survives'] for s in seq]
    if not any(ok):
        return dict(edge=None, note='empty', max_margin=max(s['margin'] for s in seq))
    i = len(ok)
    while i > 0 and ok[i - 1]:
        i -= 1
    if i == len(ok):
        return dict(edge=None, note='top cell fails', window=[s['T_RH'] for s, o in zip(seq, ok) if o])
    if i == 0:
        return dict(edge=f'<= {seq[0]["T_RH"]:.3e}', edge_interp=None, lowest_grid=seq[0]['T_RH'], note='all grid cells survive',
                    window=[seq[0]['T_RH'], seq[-1]['T_RH']])
    lo, hi = seq[i - 1], seq[i]
    x0, x1 = math.log(lo['T_RH']), math.log(hi['T_RH'])
    z = x0 + (x1 - x0) * (0 - lo['margin']) / (hi['margin'] - lo['margin'])
    return dict(edge=f'({lo["T_RH"]:.3e}, {hi["T_RH"]:.3e}]', edge_interp=math.exp(z), lowest_grid=hi['T_RH'],
                window=[hi['T_RH'], seq[-1]['T_RH']], note='holes below' if any(ok[:i]) else '')


def osc_ratio(rows):
    """V2: measured h_crit(osc) / h_crit(averaged) on paired central cells (run 2 osc rows without a guard hit vs run 3's
    T3C averaged rows at the same H_*, T_RH); rho = the smallest ratio (pessimistic)."""
    pairs = []
    for o in rows:
        if o.get('grp') != 'OSC2' or o.get('guard_hit'):
            continue
        a = [r for r in rows if r.get('grp') == 'T3C' and r.get('status') == 'done' and abs(r['hs'] - o['hs']) < 1e-9
             and str(r['trh']) == str(o['trh'])]
        if a:
            pairs.append(dict(hs=o['hs'], trh=str(o['trh']), osc=o['h_crit_mR'], avg=a[0]['h_crit_mR'], ratio=o['h_crit_mR'] / a[0]['h_crit_mR']))
    return dict(pairs=pairs, rho=min(p['ratio'] for p in pairs) if pairs else None)


def corrected(rows, rho):
    out = []
    for r in rows:
        r = dict(r)
        if r.get('grp') in ('T3C', 'T3P') and r.get('status') == 'done' and rho is not None:
            u = r['u'] * rho * rho
            r['u_avg'] = r['u']; r['margin_avg'] = r['margin']; r['u'] = u
            r['margin'] = u - math.log1p(u) - r['need']; r['survives'] = bool(r['margin'] >= 0)
        out.append(r)
    return out


def score(rows):
    """PROTOCOL s.5: per H_* the central (T3C) and full pessimistic (T3P) windows on the T3 grid; PX2-HOLDS iff T3P is
    non-empty (>= 1 surviving grid cell) at every H_*; PX2-NARROWS iff T3C non-empty at every H_* and T3P empty at some;
    PX2-CLOSES iff T3C empty at some H_*. INCOMPLETE if a T3 cell is missing or errored."""
    res = dict(per_H={})
    complete = True
    for hs in HSTAR:
        e = {}
        for g in ('T3C', 'T3P'):
            rr = [r for r in rows if r.get('grp') == g and abs(r.get('hs', -1) - hs) < 1e-9]
            done = [r for r in rr if r.get('status') in ('done', 'above ceiling')]
            if len(done) < len(TRH3):
                complete = False
            e[g] = edge(rr, TRH3)
            e[g]['nonempty'] = any(r.get('survives') for r in rr)
        res['per_H'][f'{hs:g}'] = e
    c_ok = all(res['per_H'][f'{hs:g}']['T3C']['nonempty'] for hs in HSTAR)
    p_ok = all(res['per_H'][f'{hs:g}']['T3P']['nonempty'] for hs in HSTAR)
    if not complete:
        res['word'] = 'INCOMPLETE'
    elif not c_ok:
        res['word'] = 'PX2-CLOSES'
    elif p_ok:
        res['word'] = 'PX2-HOLDS'
    else:
        res['word'] = 'PX2-NARROWS'
    return res


def driver():
    t_start = time.time()
    log(f'PX2 driver; script sha256 {sha(__file__)}; tag {TAG}; pool {NPROC}')
    P.T_GUARD = 240.0          # V1
    rows = [r for r in jload(OUTD / 'px2_run1_rows.json')
            if r.get('status') == 'done' and (r.get('grp') in ('T1', 'CTL12') or (r.get('grp') in ('C3', 'C4') and not r.get('t1')))]
    for r in rows:
        r['from_run'] = 1
    for r in jload(OUTD / 'px2_run2_rows.json'):
        if r.get('status') == 'done' and r.get('from_run') is None and r.get('grp') == 'T3C':
            r['from_run'] = 2; r['grp'] = 'OSC2'; r['id'] = 'OSC2' + r['id'][3:]
            r['guard_hit'] = r['hc'].get('fail_status') == 'stuck'
            rows.append(r)
    have = {r['id'] for r in rows}
    log(f'run 2: reusing {len(rows)} run-1 rows: {sorted(have)}')
    specs = []
    for s in plan():
        if s['id'] in have:
            continue
        s['t_start'] = t_start
        specs.append(s)
    ctx = mp.get_context('spawn')
    with ctx.Pool(NPROC, maxtasksperchild=None) as pool:
        for r in pool.imap_unordered(task, specs, chunksize=1):
            rows.append(r)
            log(fmt(r) if r.get('grp') not in ('T1', 'CTL12') else f'{r["id"]}: {json.dumps(P.jclean({k: v for k, v in r.items() if k != "err"}))}'
                + (r.get('err', '') if r.get('status') == 'error' else ''))
            jdump(f'px2_{TAG}_rows.json', rows)
    out = dict(script_sha256=sha(__file__), frozen_prefix=FROZEN_PREFIX, sec=round(time.time() - t_start, 1), rows=rows)
    try:
        init_proc()
        t1 = get_t1()
        out['T1'] = dict(delta0=t1.delta0, delta0_parts=t1.delta0_parts, Rs=t1.Rs, xR=t1.xR, xD=t1.xD,
                         dW_samples={f'{R:g}': {f'{a:g}': float(t1.dW(P.np.array([a]), R)[0]) for a in (0.1, 0.2, 0.3, 0.5, 0.7, 0.9, 1.2)}
                                     for R in t1.Rs},
                         dxi_eff_valley={f'{R:g}': {f'{a:g}': float(t1.dW(P.np.array([a]), R)[0]) / (0.5 * R * a * a)
                                                    for a in (0.1, 0.3, 0.5, 0.7, 0.9)} for R in t1.Rs if abs(R) > 1e-9})
        A = jload(OUTD / 'px2_run1_part_T1a.json'); B = jload(OUTD / 'px2_run1_part_T1b.json')
        out['T1']['env'] = B['env']; out['T1']['grad_check'] = [A['grad_check'], B['grad_check']]
        out['T1']['small'] = A['small']
        # C5: valley reproduces PIX's X1a rows (R = 0, 0.04, 0.1, 0.2)
        X1a = P.jload(PIXD / 'pix_part_X1a.json')
        errs = []
        for v in A['valleys']:
            pv = [w for w in X1a['valleys'] if w['R'] == v['R'] and w['T'] == 0.0][0]
            pr_ = {round(r['a'], 10): r['dV'] for r in pv['rows']}
            for r in v['rows']:
                k = round(r['a'], 10)
                if k in pr_:
                    errs.append(abs(r['dV'] - pr_[k]) / max(abs(pr_[k]), 1e-12))
        out['T1']['C5_max_rel'] = max(errs) if errs else None
    except Exception:              # noqa: BLE001
        import traceback
        out['T1_error'] = traceback.format_exc()
    orat = osc_ratio(rows)
    out['osc_ratio'] = orat
    out['verdict_averaged'] = score(rows)
    out['verdict'] = score(corrected(rows, orat['rho']))      # V2: the word on the osc-corrected margins
    out['verdict']['rho'] = orat['rho']
    for g, grid in (('T4I', TRH_TI),):
        out[f'edges_{g}'] = {f'{hs:g}': edge([r for r in rows if r.get('grp') == g and abs(r.get('hs', -1) - hs) < 1e-9], grid)
                             for hs in (0.3468, 0.4515)}
    jdump(f'px2_{"output" if TAG == "run3" else "probe_output"}.json', out)
    log('VERDICT ' + out['verdict']['word'])
    log(json.dumps(P.jclean(out['verdict']), indent=1))


if __name__ == '__main__':
    if '--task' in sys.argv:
        nmx = sys.argv[sys.argv.index('--task') + 1]
        if nmx in ('T1a', 'T1b'):
            t1_task(nmx)
        else:
            sel = [s for s in plan() if s['id'] == nmx or s['grp'] == nmx]
            for s in sel:
                s['t_start'] = time.time()
                r = task(s)
                log(fmt(r))
    else:
        assert FROZEN_PREFIX is not None, 'freeze first'
        driver()
