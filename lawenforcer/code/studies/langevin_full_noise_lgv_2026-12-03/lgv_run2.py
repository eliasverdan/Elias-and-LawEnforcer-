"""Scoping LGV, RUN 2 (DEVIATIONS_LGV D2: lgv.py with the budget changes listed there; frozen protocol unchanged).

Scoping LGV (PROTOCOL_LGV.txt): left-right breaking by de Sitter noise with ALL 18 fields of X fluctuating.

Usage:  py -3.11 -B lgv.py --selftest        short controls + timing (x = 1); writes lgv_selftest.json
        py -3.11 -B lgv.py                   the run: launches the workers (at most MAXPAR at a time), merges their logs into
                                             lgv_run1_output.txt and their numbers into lgv_output.json, scores the verdict
        py -3.11 -B lgv.py --worker NAME     one worker (internal)
Read-only imports: Check VC's vc_common (through lgv_engine.py; G read from HSL's cache). The potential is evaluated by
lgv_fast.Fast, a batched re-arrangement of vc_common's V_F (control C0). Writes only into this folder.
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
try:
    sys.stdout.reconfigure(encoding='utf-8')
except Exception:
    pass
HERE = pathlib.Path(__file__).resolve().parent
MARK = b'---- END OF FROZEN PREFIX ----'
FROZEN_PREFIX = '066560016bc44cc98d5b7c691259d8ed3d04b4bb62de3dcd56e6d2758f64a431'   # set at the freeze (sha256 of PROTOCOL_LGV.txt's bytes before the marker)
if FROZEN_PREFIX is not None:
    _b = (HERE / 'PROTOCOL_LGV.txt').read_bytes()
    assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == FROZEN_PREFIX, 'PROTOCOL_LGV prefix changed'

SEED = 20261203
DT = 0.1                  # m_R^-1
N_TOT = 300.0             # e-folds of constant-H plateau after release
N_EQ = 30.0               # E start: e-folds of doublet pre-equilibration with the triplet pair clamped at 0
KH = 40                   # LIGHT rule: steps between local-Hessian refreshes (D2: 20 -> 40)
SIG_CG = 0.1              # LIGHT rule: coarse-graining ratio sigma = k / (a H)
NW = 64                   # walkers per sub-cell (D2: ALL-E 32)
NW_E = 32
N_SETTLE = 60.0           # D2: stop once every walker has arrived and the last arrival is >= 60 e-folds old
XI_T, XI_D = 0.0, 1.0 / 6.0
N_C = 62.0                # Q3: e-folds before the end by which our particle-horizon region must be broken
EPS = 1e-2                # Q3: tolerated probability that our past light cone holds a doublet-point domain or a wall
U_CRIT = 180.0
CELLS = {'x1_0.36': (1.0, 0.36), 'x1_0.38': (1.0, 0.38), 'x1_0.42': (1.0, 0.42),
         'x1_0.4515': (1.0, 0.4515), 'x2_0.40': (2.0, 0.40), 'x2_0.48': (2.0, 0.48)}
CENTRAL = ['x1_0.36', 'x1_0.38', 'x1_0.42', 'x2_0.40', 'x2_0.48']
WORKERS = ['x1_0.36', 'x1_0.38', 'x1_0.42', 'x2_0.40', 'x2_0.48', 'x1_0.4515', 'ctl']
MAXPAR = 7
TARGETS = {1.0: dict(s=2.98337552, mt2=-0.2428280880, H_on=0.3468, depth=3.527059, dV_hop=0.2841),
           2.0: dict(s=3.39901117, mt2=-0.2620701816, H_on=0.3588, depth=None, dV_hop=0.5124)}
T0 = time.time()
PI = math.pi


def log(m):
    print(f'[{time.time() - T0:7.1f} s] {m}', flush=True)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def jclean(o):
    import numpy as _np
    if isinstance(o, dict):
        return {str(k): jclean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jclean(v) for v in o]
    if isinstance(o, _np.ndarray):
        return jclean(o.tolist())
    if isinstance(o, (_np.floating, float)):
        f = float(o)
        return f if math.isfinite(f) else str(f)
    if isinstance(o, (_np.integer,)):
        return int(o)
    if isinstance(o, (_np.bool_,)):
        return bool(o)
    return o


def jdump(fn, obj):
    (HERE / fn).write_text(json.dumps(jclean(obj), indent=1), encoding='utf-8', newline='\n')


# ===================================================================================== driver (no physics imported)
def driver(tag='run2'):
    env = dict(os.environ)
    for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        env[k] = '1'
    queue = list(WORKERS); running = []
    while queue or running:
        while queue and len(running) < MAXPAR:
            w = queue.pop(0)
            fo = open(HERE / f'lgv_{tag}_{w}.log', 'w', encoding='utf-8', newline='\n')
            p = subprocess.Popen([sys.executable, '-B', '-u', str(pathlib.Path(__file__)), '--worker', w],
                                 stdout=fo, stderr=subprocess.STDOUT, env=env, cwd=str(HERE))
            running.append((w, fo, p)); log(f'launched worker {w}')
        time.sleep(10)
        for item in list(running):
            w, fo, p = item
            if p.poll() is not None:
                fo.close(); running.remove(item); log(f'worker {w} exit {p.returncode}')
    out = dict(run=2, driver_sha256=sha(__file__), fast_sha256=sha(HERE / 'lgv_fast.py'), engine_sha256=sha(HERE / 'lgv_engine.py'),
               frozen_prefix=FROZEN_PREFIX, workers={})
    lines = []
    for w in WORKERS:
        lines.append(f'================================ worker {w}\n')
        lines.append((HERE / f'lgv_{tag}_{w}.log').read_text(encoding='utf-8'))
        fj = HERE / f'lgv_run2_part_{w}.json'
        out['workers'][w] = json.loads(fj.read_text(encoding='utf-8')) if fj.exists() else None
    out['verdict'] = score(out['workers'])
    out['sec'] = round(time.time() - T0, 1)
    jdump('lgv_output.json', out)
    lines.append('================================ verdict\n' + json.dumps(jclean(out['verdict']), indent=1) + '\n')
    (HERE / f'lgv_{tag}_output.txt').write_text(''.join(lines), encoding='utf-8', newline='\n')
    log(f'VERDICT {out["verdict"]["word"]}')


def score(W):
    """PROTOCOL_LGV s.6: per (cell, rule) the four conditions on both starts; then the word."""
    cells = {}
    for name in CELLS:
        d = W.get(name)
        if not d or 'sub' not in d:
            cells[name] = dict(missing=True); continue
        st = d.get('statics', {})
        B18 = st.get('B18')
        rr = {}
        for rule in ('ALL', 'LIGHT'):
            conds = []
            for start in (('O', 'E') if rule == 'ALL' else ('O',)):
                s = d['sub'].get(f'{rule}-{start}')
                if s is None:
                    conds.append(dict(start=start, missing=True, ok=False)); continue
                a = s['frac_reached'] >= 0.95
                b = (s['end_classes'].get('doublet', 0) == 0 and
                     (s['end_classes'].get('sym', 0) + s['end_classes'].get('other', 0)) <= 0.05 * s['n'])
                Sx = s['tail'].get('S_ext_at_NTOT_minus_NC')
                c = (Sx is not None and not isinstance(Sx, str) and Sx <= EPS)
                dd = s['n_departed'] <= 1 and (B18 is not None and B18 >= U_CRIT)
                conds.append(dict(start=start, reach=a, no_capture=b, criterion=c, stays=dd, ok=bool(a and b and c and dd)))
            rr[rule] = dict(starts=conds, holds=all(c['ok'] for c in conds),
                            capture_fail=all(not (c.get('reach') and c.get('no_capture') and c.get('criterion')) for c in conds),
                            stay_fail=all(not c.get('stays', False) for c in conds))
        cells[name] = rr
    cen = [cells[c] for c in CENTRAL if not cells[c].get('missing')]
    complete = len(cen) == len(CENTRAL)
    holds_all = complete and all(c[r]['holds'] for c in cen for r in ('ALL', 'LIGHT'))
    any_hold = any(c[r]['holds'] for c in cen for r in ('ALL', 'LIGHT'))
    capture_everywhere = complete and all(c[r]['capture_fail'] for c in cen for r in ('ALL', 'LIGHT'))
    d5_not_hold = complete and all(c['ALL']['stay_fail'] for c in cen)
    if holds_all:
        word = 'LGV-HOLDS'
    elif capture_everywhere or d5_not_hold or not any_hold:
        word = 'LGV-FAILS'
    else:
        word = 'LGV-PARTIAL'
    return dict(word=word, complete=complete, cells=cells)


# ===================================================================================== physics
def physics(x):
    global np, VC, Fast, minimize, E
    import numpy as np
    from scipy.optimize import minimize
    sys.path.insert(0, str(HERE))
    import lgv_engine as E
    from lgv_fast import Fast
    VC = E.VC
    P, tun = E.setup(x)
    F = Fast(P, VC)
    log(f'Fast engine: scalar blocks {F.block_sizes}; dropped |G| max {F.g_dropped_max:.2e} (cut {F.g_cut:.2e})')
    return P, tun, F


class Model:
    def __init__(self, P, F, H):
        self.P = P; self.F = F; self.D = VC.DIM; self.H = H
        self.R = 12.0 * H * H
        self.w = np.full(self.D, XI_D); self.w[0] = self.w[1] = XI_T
        self.y_fv = P.y_fv.copy(); self.y_mir = P.y_mirror.copy(); self.s0 = float(self.y_fv[0])
        self.V_fv = float(F.VG(self.y_fv)[0][0])
        self.kT = 3.0 * H ** 4 / (8 * PI ** 2)

    def VG(self, Y):
        V, g = self.F.VG(Y)
        Y = np.atleast_2d(Y)
        return V + 0.5 * self.R * ((Y * Y) @ self.w), g + self.R * self.w * Y

    def V1(self, y):
        v, g = self.VG(y[None]); return float(v[0]), g[0]

    def hess(self, y, h=1e-4):
        D = self.D
        Yp = y[None] + h * np.eye(D); Ym = y[None] - h * np.eye(D)
        _, gp = self.VG(Yp); _, gm = self.VG(Ym)
        M = (gp - gm) / (2 * h)
        return 0.5 * (M + M.T)

    def classify_raw(self, y):
        A = (y[0] ** 2 - y[1] ** 2) / self.s0 ** 2; d = float(np.linalg.norm(y[2:]))
        if np.linalg.norm(y) <= 0.05 * self.s0:
            return 'sym'
        if A >= 0.5 and d <= 0.25 * self.s0:
            return 'D5'
        if A <= -0.5 and d <= 0.25 * self.s0:
            return 'mirror'
        if d >= 0.5 * self.s0:
            return 'doublet'
        return 'other'

    def quench(self, y, maxiter=3000):
        r = minimize(self.V1, y, jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, gtol=1e-10, ftol=1e-15))
        return r.x, float(r.fun)


def light_weights(m2, H):
    """LIGHT rule: variance weight per local mode, w = min(1, sigma^(3 - 2 nu) 2^(2 nu - 3) Gamma(nu)^2 / Gamma(3/2)^2)
    for m^2 < 9 H^2 / 4 (nu = sqrt(9/4 - m^2/H^2)), 0 above."""
    from scipy.special import gammaln
    r = m2 / (H * H)
    w = np.zeros_like(r)
    ok = r < 2.25
    nu = np.sqrt(np.clip(2.25 - r[ok], 1e-12, None))
    lw = (3 - 2 * nu) * math.log(SIG_CG) + (2 * nu - 3) * math.log(2.0) + 2 * gammaln(nu) - 2 * gammaln(1.5)
    w[ok] = np.minimum(1.0, np.exp(lw))
    return w


# ------------------------------------------------------------------------------------- statics (controls, Q2 saddles)
def string_method(M, phi0, n_iter=3000, step=0.4, tol=1e-9, free=None):
    """simplified string method (E, Ren, Vanden-Eijnden 2007): end points fixed; images descend, then equal-arc reparam."""
    phi = phi0.copy(); K = phi.shape[0]
    for it in range(n_iter):
        V, g = M.VG(phi)
        if free is not None:
            g = g * free
        new = phi.copy(); new[1:-1] -= step * g[1:-1]
        seg = np.linalg.norm(np.diff(new, axis=0), axis=1); s = np.concatenate([[0], np.cumsum(seg)]); s /= s[-1]
        t = np.linspace(0, 1, K)
        new = np.column_stack([np.interp(t, s, new[:, j]) for j in range(new.shape[1])])
        ch = float(np.abs(new - phi).max()); phi = new
        if ch < tol:
            break
    V, g = M.VG(phi)
    return phi, V, it


def climb(M, y, tau, n_iter=4000, step=0.2, free=None):
    for it in range(n_iter):
        v, g = M.V1(y)
        if free is not None:
            g = g * free
        H_ = M.hess(y) if it % 200 == 0 else H_
        if free is not None:
            Hf = H_[np.ix_(free > 0, free > 0)]; wv, U = np.linalg.eigh(Hf); e = np.zeros(M.D); e[free > 0] = U[:, 0]
        else:
            wv, U = np.linalg.eigh(H_); e = U[:, 0]
        if e @ tau < 0:
            e = -e
        tau = e
        y = y - step * (g - 2 * (g @ tau) * tau)
        if np.abs(g).max() < 1e-11:
            break
    v, g = M.V1(y)
    return y, v, float(np.abs(g).max()), it


def statics(P, F, x, H, rng, full=True):
    M = Model(P, F, H); D = M.D; s0 = M.s0
    out = dict(x=x, H=H, s0=s0, V_fv=M.V_fv, mt2=float(P.mt2))
    tg = TARGETS[x]
    H0 = Model(P, F, 0.0).hess(np.zeros(D))
    w0 = np.linalg.eigvalsh(H0[2:, 2:]); m2d0 = float(w0[0]); m2t0 = float(np.linalg.eigvalsh(H0[:2, :2])[0])
    H_on = math.sqrt(-m2d0 / 2.0)
    out['controls'] = dict(s=float(P.y_fv[0]), mt2=float(P.mt2), m2_d0=m2d0, m2_odd0=m2t0, H_on=H_on, target=tg)
    # depth of the doublet point (H = 0), from Check VC's T1 point (read-only)
    tF = json.loads((E.NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working' / 'out' / f'vc_t_x{x:g}_F.json').read_text(encoding='utf-8'))
    M0 = Model(P, F, 0.0)
    ydp, vdp = M0.quench(np.array(tF['T1']['distinct'][0]['y']))
    out['controls']['depth'] = vdp / M0.V_fv; out['controls']['d_dp'] = float(np.linalg.norm(ydp[2:]))
    # planar D5 -> mirror minimum-energy path (d = 0; H-independent since xi_t = 0)
    K = 41; th = np.linspace(0, PI / 2, K)
    r = s0 - (s0 - 1.66) * np.sin(2 * th)
    phi0 = np.zeros((K, D)); phi0[:, 0] = r * np.cos(th); phi0[:, 1] = r * np.sin(th)
    free2 = np.zeros(D); free2[:2] = 1.0
    phi, Vs, it = string_method(M0, phi0, free=free2)
    k = int(np.argmax(Vs))
    tau = phi[k + 1] - phi[k - 1]; tau /= np.linalg.norm(tau)
    ys, vs, gs, itc = climb(M0, phi[k].copy(), tau, free=free2)
    out['planar'] = dict(dV_hop=vs - M0.V_fv, V_saddle=vs, y_saddle=ys[:2], grad=gs, string_iter=it, climb_iter=itc,
                         path_V=Vs - M0.V_fv)
    log(f'statics x={x}: s {P.y_fv[0]:.8f} mt2 {P.mt2:+.10f}; m2_d0 {m2d0:+.5f} m2_odd0 {m2t0:+.4e} H_on {H_on:.5f}; '
        f'depth {out["controls"]["depth"]:.6f} (|d| {out["controls"]["d_dp"]:.3f}); planar saddle dV {vs - M0.V_fv:.5f} at '
        f'({ys[0]:+.4f}, {ys[1]:+.4f}) V {vs:+.5f} |g| {gs:.1e}')
    if not full:
        return out
    # doublet block along the planar path at this H (curvature term included)
    mind = []
    for j in range(K):
        Hh = M.hess(phi[j]); mind.append(float(np.linalg.eigvalsh(Hh[2:, 2:])[0]))
    out['planar']['min_doublet_m2_along_path_at_H'] = min(mind)
    # 18-field string at H, started from the planar path with random doublet components
    phi18 = phi.copy(); prof = np.sin(np.linspace(0, PI, K))
    phi18[:, 2:] += 0.05 * prof[:, None] * rng.normal(size=(K, D - 2))
    p18, V18, it18 = string_method(M, phi18)
    k = int(np.argmax(V18)); tau = p18[k + 1] - p18[k - 1]; tau /= np.linalg.norm(tau)
    ys18, vs18, gs18, itc18 = climb(M, p18[k].copy(), tau)
    dV18 = vs18 - M.V_fv
    Hm = M.hess(M.y_fv); Hs = M.hess(ys18)
    wm = np.linalg.eigvalsh(Hm); ws = np.linalg.eigvalsh(Hs)
    B18 = 8 * PI ** 2 * dV18 / (3 * H ** 4)
    neg = ws[ws < 0]
    lang = None
    if len(neg) == 1 and np.all(wm > 0):
        kap2 = -neg[0]; gam = 3 * H
        lam_p = -gam / 2 + math.sqrt(gam * gam / 4 + kap2)
        lnpref = math.log(lam_p / (2 * PI)) + 0.5 * (np.sum(np.log(wm)) - np.sum(np.log(np.abs(ws))))
        ln_rate_efold = math.log(2.0) + lnpref - math.log(H) - B18          # two saddles from D5 (to (0, +-s0))
        lang = dict(lam_plus=lam_p, ln_prefactor_time=lnpref, ln_rate_per_efold=ln_rate_efold,
                    B_eff=-ln_rate_efold, hops_per_walker_300=300 * math.exp(ln_rate_efold),
                    ln_hops_in_horizon_last60=ln_rate_efold + 180.0 - math.log(3.0))
    out['Q2'] = dict(dV18=dV18, B18=B18, B_planar=8 * PI ** 2 * out['planar']['dV_hop'] / (3 * H ** 4),
                     saddle_d=float(np.linalg.norm(ys18[2:])), saddle_y=ys18, grad=gs18, string_iter=it18,
                     hess_D5=wm, hess_saddle=ws, n_neg=int(len(neg)), langer=lang)
    out['B18'] = B18
    log(f'Q2 x={x} H={H}: 18-field saddle dV {dV18:.5f} (planar {out["planar"]["dV_hop"]:.5f}), |d| at saddle '
        f'{np.linalg.norm(ys18[2:]):.2e}, B18 {B18:.2f}; min doublet m2 along planar path at H {min(mind):+.4f}; '
        f'saddle negative modes {len(neg)}; Langer {lang}')
    # attractor census of V_eff(H)
    starts = [M.y_fv, M.y_mir, np.zeros(D), ydp, -ydp]
    for _ in range(12):
        y = np.zeros(D); y[:2] = rng.uniform(-3.5, 3.5, 2); y[2:] = rng.normal(size=D - 2) * rng.uniform(0, 1.2); starts.append(y)
    for _ in range(8):
        y = np.zeros(D); y[2:] = rng.normal(size=D - 2); y[2:] *= rng.uniform(1.0, 4.5) / np.linalg.norm(y[2:])
        y[:2] = rng.normal(size=2) * 0.3; starts.append(y)
    minima = []
    for y in starts:
        yq, vq = M.quench(y.copy())
        c = M.classify_raw(yq)
        minima.append(dict(cls=c, dV=vq - M.V_fv, A=float((yq[0] ** 2 - yq[1] ** 2) / s0 ** 2), d=float(np.linalg.norm(yq[2:]))))
    distinct = {}
    for mm in minima:
        key = (mm['cls'], round(mm['dV'], 5))
        distinct.setdefault(key, dict(mm, count=0))['count'] += 1
    out['census'] = list(distinct.values())
    log(f'census x={x} H={H}: ' + '; '.join(f'{v["cls"]} dV {v["dV"]:+.5f} |d| {v["d"]:.3f} x{v["count"]}' for v in distinct.values()))
    return out


# ------------------------------------------------------------------------------------- Langevin
def langevin(M, subcells, rng, n_tot=N_TOT, dt=DT, eq=True, label='', stop_when_all_reached=False):
    """BAOAB (B half kick, A half drift, O exact Ornstein-Uhlenbeck for friction 3H and the rule's noise, A, B), DT in
    m_R^-1, N = H t. subcells: list of (name, rule, start, n). rules: ALL (kT on all 18), LIGHT (graded, local modes),
    TRIP (triplet pair only)."""
    D = M.D; H = M.H; s0 = M.s0
    names = []; rules = []; starts = []
    for nm, rule, start, n in subcells:
        names += [nm] * n; rules += [rule] * n; starts += [start] * n
    W = len(names); rules = np.array(rules); starts = np.array(starts); names = np.array(names)
    isL = rules == 'LIGHT'; isT = rules == 'TRIP'
    c = math.exp(-3 * H * dt); amp = math.sqrt((1 - c * c) * M.kT)
    y = np.zeros((W, D)); v = np.zeros((W, D))
    Lmat = np.repeat(np.eye(D)[None], W, axis=0)          # noise factor per walker (ALL: identity)
    Lmat[isT] = 0.0
    Lmat[isT, 0, 0] = 1.0; Lmat[isT, 1, 1] = 1.0
    wlog = {}

    def refresh(idx, yy=None, gg=None, LL=None):
        if idx.size == 0:
            return
        yy = y if yy is None else yy; gg = gbox[0] if gg is None else gg; LL = Lmat if LL is None else LL
        h = 1e-4
        Yp = (yy[idx][:, None, :] + h * np.eye(D)[None]).reshape(-1, D)
        g0 = gg[idx]; _, gp = M.VG(Yp)
        Hs = (gp.reshape(idx.size, D, D) - g0[:, None, :]) / h
        Hs = 0.5 * (Hs + Hs.transpose(0, 2, 1))
        wv, U = np.linalg.eigh(Hs)
        wt = light_weights(wv, H)
        LL[idx] = np.einsum('wik,wk,wjk->wij', U, np.sqrt(wt), U)
        wlog.setdefault('w_mean', []).append(float(wt.mean()))

    gbox = [M.VG(y)[1]]

    def step(mask_clamp=None):
        nonlocal y, v
        g = gbox[0]
        v -= 0.5 * dt * g; y += 0.5 * dt * v
        eta = rng.standard_normal((W, D))
        v = c * v + amp * np.einsum('wij,wj->wi', Lmat, eta)
        y += 0.5 * dt * v
        if mask_clamp is not None:
            y[mask_clamp, :2] = 0.0; v[mask_clamp, :2] = 0.0
        V, g = M.VG(y); gbox[0] = g
        v -= 0.5 * dt * g
        if mask_clamp is not None:
            v[mask_clamp, :2] = 0.0

    # E start: pre-equilibrate the doublets with the triplet pair clamped at 0 (P-symmetric); only E walkers evolve
    isE = starts == 'E'
    if eq and isE.any():
        iE = np.where(isE)[0]; nE = iE.size
        yE = np.zeros((nE, D)); vE = np.zeros((nE, D)); LE = Lmat[iE].copy(); lE = np.where(isL[iE])[0]
        gE = M.VG(yE)[1]
        nsteps = int(round(N_EQ / (H * dt)))
        for k in range(nsteps):
            if k % KH == 0:
                refresh(lE, yE, gE, LE)
            vE -= 0.5 * dt * gE; yE += 0.5 * dt * vE
            vE = c * vE + amp * np.einsum('wij,wj->wi', LE, rng.standard_normal((nE, D)))
            yE += 0.5 * dt * vE
            yE[:, :2] = 0.0; vE[:, :2] = 0.0
            gE = M.VG(yE)[1]
            vE -= 0.5 * dt * gE; vE[:, :2] = 0.0
        y[iE] = yE; v[iE] = vE; gbox[0] = M.VG(y)[1]
        d_eq = np.linalg.norm(yE[:, 2:], axis=1)
        wlog['E_start_d'] = dict(mean=float(d_eq.mean()), max=float(d_eq.max()))
        log(f'{label} E start pre-equilibrated ({nsteps} steps, {N_EQ} e-folds): |d| mean {d_eq.mean():.3f} max {d_eq.max():.3f}')
    # main plateau
    nsteps = int(round(n_tot / (H * dt)))
    reach = np.full(W, np.nan); sign0 = np.zeros(W); sign = np.zeros(W)
    departed = np.zeros(W, bool); n_dep = np.zeros(W, int); N_dep = np.full(W, np.nan); flips = np.zeros(W, int)
    outside = np.zeros(W, bool)
    dmax_pre = np.zeros(W); dmax_post = np.zeros(W); dbl_exc = np.full(W, np.nan); in_dbl_now = np.zeros(W, bool)
    grid = np.arange(10, int(n_tot) + 1, 10); surv = {}; dblfrac = {}
    tstart = time.time(); gi = 0
    for k in range(nsteps):
        if k % KH == 0:
            refresh(np.where(isL)[0])
        step()
        N = (k + 1) * dt * H
        A = (y[:, 0] ** 2 - y[:, 1] ** 2) / s0 ** 2; d = np.linalg.norm(y[:, 2:], axis=1)
        inD = (np.abs(A) >= 0.5) & (d <= 0.25 * s0)
        new = inD & np.isnan(reach)
        reach[new] = N; sign0[new] = np.sign(A[new]); sign[new] = np.sign(A[new])
        got = ~np.isnan(reach)
        pre = ~got
        dmax_pre[pre] = np.maximum(dmax_pre[pre], d[pre])
        dmax_post[got & ~new] = np.maximum(dmax_post[got & ~new], d[got & ~new])
        exc = (d > 0.5 * s0) & np.isnan(dbl_exc)
        dbl_exc[exc] = N
        out_now = got & ((np.abs(A) < 0.25) | (d > 0.5 * s0))
        newdep = out_now & ~outside
        n_dep[newdep] += 1; N_dep[newdep & np.isnan(N_dep)] = N
        departed |= out_now
        outside = np.where(inD, False, outside | out_now)
        fl = got & inD & (np.sign(A) != sign)
        flips[fl] += 1; sign[fl] = np.sign(A[fl])
        if gi < len(grid) and N >= grid[gi] - 1e-9:
            for nm in dict.fromkeys(names):
                sel = names == nm
                surv.setdefault(nm, []).append(float(np.mean(np.isnan(reach[sel]))))
                dblfrac.setdefault(nm, []).append(float(np.mean(d[sel] > 0.5 * s0)))
            if grid[gi] % 50 == 0:
                log(f'{label} N = {grid[gi]}: reached ' + ', '.join(f'{nm} {1 - surv[nm][-1]:.3f}' for nm in surv) +
                    f'; departures {int(n_dep.sum())}; |d|>0.5s0 now {int((d > 0.5 * s0).sum())}; '
                    f'{time.time() - tstart:.0f} s')
            gi += 1
        if stop_when_all_reached and got.all():
            break
        if got.all() and N >= np.nanmax(reach) + N_SETTLE:
            log(f'{label} settled at N = {N:.1f} (all arrived, last arrival {np.nanmax(reach):.1f})')
            break
        if not np.all(np.isfinite(y)):
            log(f'{label} NON-FINITE field at step {k}'); break
    N_end = (k + 1) * dt * H
    # end classes: raw and constant-H quench (V_eff at this H)
    raw = [M.classify_raw(y[i]) for i in range(W)]
    qcls = []
    for i in range(W):
        yq, vq = M.quench(y[i].copy())
        qcls.append(M.classify_raw(yq))
    res = {}
    for nm in dict.fromkeys(names):
        sel = np.where(names == nm)[0]; n = len(sel)
        Nr = reach[sel]; fin = Nr[~np.isnan(Nr)]
        ec = {}
        for i in sel:
            ec[qcls[i]] = ec.get(qcls[i], 0) + 1
        rc = {}
        for i in sel:
            rc[raw[i]] = rc.get(raw[i], 0) + 1
        tail = tail_fit(Nr, N_end)
        res[nm] = dict(n=n, rule=str(rules[sel[0]]), start=str(starts[sel[0]]), N_end=N_end,
                       frac_reached=float(fin.size / n),
                       N_median=float(np.median(fin)) if fin.size else None,
                       N_mean=float(np.mean(fin)) if fin.size else None,
                       N_p90=float(np.percentile(fin, 90)) if fin.size else None,
                       N_p99=float(np.percentile(fin, 99)) if fin.size else None,
                       N_max=float(fin.max()) if fin.size else None,
                       D5_share=float(np.mean(sign0[sel][~np.isnan(Nr)] > 0)) if fin.size else None,
                       n_departed=int(departed[sel].sum()), departures=int(n_dep[sel].sum()),
                       N_first_departure=[float(z) for z in N_dep[sel] if not np.isnan(z)],
                       flips=int(flips[sel].sum()),
                       dmax_pre_median=float(np.median(dmax_pre[sel])), dmax_pre_max=float(dmax_pre[sel].max()),
                       dmax_post_max=float(dmax_post[sel].max()) if fin.size else None,
                       n_doublet_excursion=int(np.sum(~np.isnan(dbl_exc[sel]))),
                       end_classes=ec, raw_end_classes=rc, survival_grid=grid[:len(surv.get(nm, []))].tolist(),
                       survival=surv.get(nm, []), dbl_frac=dblfrac.get(nm, []), tail=tail, passage=[float(z) for z in Nr],
                       y_end=y[sel])
        log(f'{label} {nm}: reached {fin.size}/{n} (median {res[nm]["N_median"]}, p90 {res[nm]["N_p90"]}, p99 '
            f'{res[nm]["N_p99"]}, max {res[nm]["N_max"]}); D5 share {res[nm]["D5_share"]}; departed '
            f'{res[nm]["n_departed"]} (flips {res[nm]["flips"]}); doublet excursions {res[nm]["n_doublet_excursion"]}; '
            f'max |d| before arrival {res[nm]["dmax_pre_max"]:.3f}, after {res[nm]["dmax_post_max"]}; end (quench at H) {ec}; '
            f'raw {rc}; tail {tail}')
    return res, wlog


def tail_fit(Nr, N_end):
    """exponential tail beyond the median, censored at N_end: tau = (sum of (N - N_med) over the tail incl. censored)
    / (uncensored count); S_ext(N) = S(N_med) exp(-(N - N_med)/tau)."""
    n = len(Nr); Ns = np.where(np.isnan(Nr), np.inf, Nr)
    if np.sum(np.isfinite(Ns)) < n / 2:
        return dict(tau=None, S_ext_at_NTOT_minus_NC=None)
    Nmed = float(np.sort(Ns)[(n - 1) // 2])
    tl = Ns[Ns > Nmed]; unc = tl[np.isfinite(tl)]
    tot = float(np.sum(np.minimum(tl, N_end) - Nmed))
    if unc.size == 0:
        return dict(tau=None, S_ext_at_NTOT_minus_NC=None)
    tau = tot / unc.size
    S_med = float(np.mean(Ns > Nmed))
    Sx = S_med * math.exp(-(N_TOT - N_C - Nmed) / tau)
    need = {f'{e:g}': Nmed + tau * math.log(S_med / e) + N_C for e in (1e-2, 1e-3)}
    return dict(N_med=Nmed, tau=tau, tau_err=tau / math.sqrt(unc.size), n_tail=int(unc.size), S_med=S_med,
                S_ext_at_NTOT_minus_NC=Sx, plateau_needed=need,
                S_ext_at_NTOT_minus_NC_tau_plus_1sig=S_med * math.exp(-(N_TOT - N_C - Nmed) / (tau + tau / math.sqrt(unc.size))))


# ------------------------------------------------------------------------------------- workers
def worker(name):
    if name == 'ctl':
        return worker_ctl()
    x, H = CELLS[name]
    P, tun, F = physics(x)
    rng = np.random.default_rng(SEED + int(1000 * H) + int(100 * x))
    out = dict(name=name, x=x, H=H, tuning=dict(s=tun['s'], mt2=P.mt2))
    st = statics(P, F, x, H, rng)
    out['statics'] = st
    jdump(f'lgv_run2_part_{name}.json', out)
    M = Model(P, F, H)
    subs = [('ALL-O', 'ALL', 'O', NW), ('LIGHT-O', 'LIGHT', 'O', NW)]
    if name in CENTRAL:
        subs.append(('ALL-E', 'ALL', 'E', NW_E))
    t1 = time.time()
    res, wl = langevin(M, subs, rng, label=name)
    out['sub'] = res; out['light_w'] = dict(mean_over_refreshes=float(np.mean(wl.get('w_mean', [0]))))
    out['E_start'] = wl.get('E_start_d'); out['sec_langevin'] = round(time.time() - t1, 1)
    out['sec'] = round(time.time() - T0, 1)
    jdump(f'lgv_run2_part_{name}.json', out)
    log(f'{name} done')


def worker_ctl():
    """x = 1: C0 fast vs exact engine; controls; triplet-only noise (SMR's Q4 / HSL's case-A diffusion, statistically);
    DT convergence (DT = 0.05) for ALL-O at H = 0.42 over 150 e-folds."""
    P, tun, F = physics(1.0)
    rng = np.random.default_rng(SEED + 7)
    out = dict(name='ctl')
    Ys = np.vstack([P.y_fv, P.y_mirror, np.zeros(VC.DIM), rng.normal(size=(6, VC.DIM)) * 0.5,
                    P.y_fv + rng.normal(size=(4, VC.DIM)) * 0.3, rng.normal(size=(4, VC.DIM)) * 2])
    Vf, gf = F.VG(Ys); md = 0.0
    for i, y in enumerate(Ys):
        v, g = P.V_and_grad(y, 'F')
        md = max(md, abs(v - Vf[i]) / max(1.0, abs(v)), float(np.abs(g - gf[i]).max()) / max(1.0, float(np.abs(g).max())))
    out['C0_max_rel_diff'] = md
    log(f'C0 fast vs exact engine at {len(Ys)} points: max rel diff {md:.2e}')
    out['statics'] = statics(P, F, 1.0, 0.42, rng, full=False)
    for H in (0.36, 0.42):
        M = Model(P, F, H)
        res, _ = langevin(M, [('TRIP-O', 'TRIP', 'O', NW)], rng, eq=False, label=f'ctl TRIP H={H}', stop_when_all_reached=True)
        out[f'TRIP_{H:g}'] = res['TRIP-O']
        jdump('lgv_run2_part_ctl.json', out)
    M = Model(P, F, 0.42)
    res, _ = langevin(M, [('ALL-O-dt05', 'ALL', 'O', 32)], rng, n_tot=150.0, dt=0.05, eq=False, label='ctl DT=0.05 H=0.42')
    out['DT05_ALL_O_0.42'] = res['ALL-O-dt05']
    out['sec'] = round(time.time() - T0, 1)
    jdump('lgv_run2_part_ctl.json', out)
    log('ctl done')


def selftest():
    """pre-freeze: C0, controls at x = 1, statics at H = 0.42, and a timing probe of the Langevin (16 walkers, 10 e-folds)."""
    P, tun, F = physics(1.0)
    rng = np.random.default_rng(1)
    out = dict(selftest=True)
    Ys = np.vstack([P.y_fv, np.zeros(VC.DIM), rng.normal(size=(4, VC.DIM)) * 0.7])
    Vf, gf = F.VG(Ys); md = 0.0
    for i, y in enumerate(Ys):
        v, g = P.V_and_grad(y, 'F')
        md = max(md, abs(v - Vf[i]) / max(1.0, abs(v)), float(np.abs(g - gf[i]).max()) / max(1.0, float(np.abs(g).max())))
    out['C0'] = md; log(f'C0 {md:.2e}')
    out['statics'] = statics(P, F, 1.0, 0.42, rng, full=True)
    M = Model(P, F, 0.42)
    t1 = time.time()
    res, wl = langevin(M, [('ALL-O', 'ALL', 'O', 8), ('LIGHT-E', 'LIGHT', 'E', 8)], rng, n_tot=10.0, label='selftest')
    out['timing_sec_10efolds_16walkers'] = time.time() - t1
    out['light_w'] = wl
    log(f'timing: {time.time() - t1:.1f} s for 10 e-folds x 16 walkers (incl. E pre-equilibration and quench)')
    jdump('lgv_selftest.json', out)


if __name__ == '__main__':
    if '--worker' in sys.argv:
        worker(sys.argv[sys.argv.index('--worker') + 1])
    elif '--selftest' in sys.argv:
        selftest()
    else:
        driver()
