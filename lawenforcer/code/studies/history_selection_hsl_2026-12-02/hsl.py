"""Scoping HSL (PROTOCOL_HSL.txt): the race between the P-odd triplet and the doublets as H or T falls (K1, Check VC's X).

Usage:  py -3.11 -B hsl.py --selftest        controls C1-C6 only (x = 1); writes hsl_selftest.json
        py -3.11 -B hsl.py                   the run: launches the workers below in parallel, merges their logs into
                                             hsl_run1_output.txt and their numbers into hsl_output.json, scores the verdict
        py -3.11 -B hsl.py --worker NAME     one worker (internal)
Read-only imports: Check VC's vc_common (and through it Check RI's ri_common). VC_CACHE -> ./cache (this folder).
Writes only into this folder. No results are written into this file.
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
VCW = NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'
MARK = b'---- END OF FROZEN PREFIX ----'
FROZEN_PREFIX = '9f197e2d18dfbe42fd1a867a92c2b1d790b807c23a2530df0b27fc4669f991b9'   # set at the freeze (sha256 of PROTOCOL_HSL.txt's bytes before the marker)
if FROZEN_PREFIX is not None:
    _b = (HERE / 'PROTOCOL_HSL.txt').read_bytes()
    assert hashlib.sha256(_b[:_b.index(MARK)]).hexdigest() == FROZEN_PREFIX, 'PROTOCOL_HSL prefix changed'

WORKERS = ['x1a', 'x1b', 'x1c', 'x1t', 'x05', 'x2', 'sp']
SEED = 20261202
DT = 0.1
T0 = time.time()


def log(m):
    print(f'[{time.time() - T0:7.1f} s] {m}', flush=True)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


# ===================================================================================== driver (no physics imported)
def driver():
    procs = []
    env = dict(os.environ)
    for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        env[k] = '2'
    for w in WORKERS:
        fo = open(HERE / f'hsl_run1_{w}.log', 'w', encoding='utf-8', newline='\n')
        procs.append((w, fo, subprocess.Popen([sys.executable, '-B', '-u', str(pathlib.Path(__file__)), '--worker', w],
                                               stdout=fo, stderr=subprocess.STDOUT, env=env, cwd=str(HERE))))
        log(f'launched worker {w}')
    for w, fo, p in procs:
        rc = p.wait(); fo.close(); log(f'worker {w} exit {rc}')
    out = dict(driver_sha256=sha(__file__), frozen_prefix=FROZEN_PREFIX, workers={})
    lines = []
    for w in WORKERS:
        lines.append(f'================================ worker {w}\n')
        lines.append((HERE / f'hsl_run1_{w}.log').read_text(encoding='utf-8'))
        fj = HERE / f'hsl_part_{w}.json'
        out['workers'][w] = json.loads(fj.read_text(encoding='utf-8')) if fj.exists() else None
    out['verdict'] = score(out['workers'])
    out['sec'] = round(time.time() - T0, 1)
    (HERE / 'hsl_output.json').write_text(json.dumps(out, indent=1, default=float), encoding='utf-8', newline='\n')
    lines.append('================================ verdict\n' + json.dumps(out['verdict'], indent=1) + '\n')
    (HERE / 'hsl_run1_output.txt').write_text(''.join(lines), encoding='utf-8', newline='\n')
    log(f'VERDICT {out["verdict"]["word"]}')


def score(W):
    cells = {}
    for w, d in W.items():
        if not d:
            continue
        for key, rows in d.get('Q2', {}).items():
            cells.setdefault(key, []).extend(rows)
    table = {}
    for key, rows in cells.items():
        n = len(rows); sel = sum(1 for r in rows if r['cls'] in ('D5', 'mirror'))
        table[key] = dict(n=n, selected=sel, frac=sel / n if n else None,
                          classes={c: sum(1 for r in rows if r['cls'] == c) for c in sorted({r['cls'] for r in rows})})
    sel_cells = [k for k, v in table.items() if v['frac'] is not None and v['frac'] >= 2 / 3]
    # SELECTS: a cell with xi_t = xi_d (cases D, E) or S3 at x = 1 and at another x
    def univ(k):
        x, case, scen = k.split('|')
        return case in ('D', 'E') or scen == 'S3'
    xs1 = {k.split('|')[0] for k in sel_cells if univ(k)}
    selects = ('x1' in xs1) and len(xs1) >= 2
    narrow = any(v['frac'] is not None and v['frac'] >= 1 / 3 for v in table.values())
    word = 'HSL-SELECTS' if selects else ('HSL-NARROW' if narrow else 'HSL-NONE')
    return dict(word=word, cells=table)


# ===================================================================================== physics
def physics_setup(x, cache=None, check_key=False):
    os.environ['VC_CACHE'] = str(cache or (HERE / 'cache'))
    sys.path.insert(0, str(VCW))
    global np, VC, minimize, minimize_scalar, brentq
    import numpy as np
    from scipy.optimize import minimize, minimize_scalar, brentq
    import vc_common as VC
    log(f'vc_common imported (setup {VC.SETUP_SEC} s)')
    if check_key:      # read-only use of another folder's cache: never build G there
        c, _, _ = VC.RC.couplings(math.log(x))
        h = hashlib.sha256(np.ascontiguousarray(c).tobytes() + VC.E.tobytes()).hexdigest()[:16]
        key = pathlib.Path(os.environ['VC_CACHE']) / f'G_x{x:g}_{h}.npy'
        if not key.exists():
            return None, dict(skipped=f'no cache key {key.name}')
        if '--dry' in sys.argv:
            log(f'dry: cache key {key.name} present; stopping before any computation')
            sys.exit(0)
    else:              # own cache: the key is a bitwise hash of the couplings, which differs with the BLAS thread
        orig = VC.Sub._hessian_bilinears   # count; load this folder's single G file for this x if there is one

        def hb(self, lg):
            fs = sorted((HERE / 'cache').glob(f'G_x{self.x:g}_*.npy'))
            tw = time.time()
            while not fs and time.time() - tw < 2400 and f'x={self.x} Sub built' not in (
                    HERE / 'warm_cache_output.txt').read_text(encoding='utf-8'):
                time.sleep(20)       # warm_cache.py (set-up) is still building this x: wait rather than duplicate it
                fs = sorted((HERE / 'cache').glob(f'G_x{self.x:g}_*.npy'))
            if fs:
                time.sleep(5); lg(f'waited {time.time() - tw:.0f} s for the cache')
            if len(fs) == 1:
                h = hashlib.sha256(np.ascontiguousarray(self.c).tobytes() + VC.E.tobytes()).hexdigest()[:16]
                lg(f'G loaded from cache/{fs[0].name} (this process key {h})')
                return np.load(fs[0])
            return orig(self, lg)
        VC.Sub._hessian_bilinears = hb
    P = VC.Sub(x, log=log)
    tun = P.retune_joint('F')
    log(f'x = {x}: joint re-tuning s {tun["s"]:.8f}, sL {tun["sL"]:+.2e}, m_t^2 {P.mt2:+.10f}, |grad| {tun["grad"]:.1e}')
    return P, tun


class Model:
    def __init__(self, P):
        self.P = P; D = VC.DIM; self.D = D
        self.y_fv = P.y_fv.copy(); self.y_mir = P.y_mirror.copy(); self.s0 = float(self.y_fv[0])
        self.V_fv = P.V(self.y_fv, 'F')
        self.e_odd = np.zeros(D); self.e_odd[0] = 1 / math.sqrt(2); self.e_odd[1] = -1 / math.sqrt(2)
        self.e_even = np.zeros(D); self.e_even[0] = self.e_even[1] = 1 / math.sqrt(2)
        C = VC.C; N = VC.N; E = VC.E
        Pm = np.column_stack([np.real(np.asarray(C.parity(np.eye(N)[:, j]), complex)) for j in range(N)])
        PX = E.T @ Pm @ E
        self.closure = float(np.abs(Pm @ E - E @ PX).max())
        wP, UP = np.linalg.eigh(0.5 * (PX + PX.T))
        self.Bp = UP[:, wP > 0]; self.Bm = UP[:, wP < 0]; self.PX = PX

    def VG(self, y):
        return self.P.V_and_grad(y, 'F')

    def VR(self, xt, xd):
        w = np.full(self.D, float(xd)); w[0] = w[1] = float(xt)
        P = self.P

        def f(y, R):
            v, g = P.V_and_grad(y, 'F')
            return v + 0.5 * R * float(np.sum(w * y * y)), g + R * w * y
        return f

    def hess(self, grad, y, h=1e-4):
        D = self.D; M = np.zeros((D, D))
        for a in range(D):
            e = np.zeros(D); e[a] = h
            M[:, a] = (grad(y + e) - grad(y - e)) / (2 * h)
        return 0.5 * (M + M.T)

    def A(self, y):
        return float((y[0] ** 2 - y[1] ** 2) / self.s0 ** 2)

    def podd(self, y):
        return float(np.linalg.norm(self.Bm.T @ y))

    def classify(self, y):
        r = minimize(self.VG, y, jac=True, method='L-BFGS-B', options=dict(maxiter=600, gtol=1e-10, ftol=1e-15))
        yq = r.x; A = self.A(yq); d = float(np.linalg.norm(yq[2:])); ratio = self.P.V(yq, 'F') / self.V_fv
        s0 = self.s0
        if np.linalg.norm(yq) <= 0.05 * s0:
            c = 'origin'
        elif A >= 0.5 and d <= 0.25 * s0:
            c = 'D5'
        elif A <= -0.5 and d <= 0.25 * s0:
            c = 'mirror'
        elif abs(A) <= 0.1 and d >= 0.5 * s0 and ratio >= 3.3:
            c = 'doublet'
        else:
            c = 'other'
        return dict(cls=c, A=A, d=d, ratio=ratio, podd=self.podd(yq), s=float(yq[0]), sL=float(yq[1]),
                    quench_move=float(np.linalg.norm(yq - y)), A_raw=self.A(y), d_raw=float(np.linalg.norm(y[2:])))


# ------------------------------------------------------------------------------------- Q1
def q1_origin(M):
    g = lambda y: M.VG(y)[1]
    H0 = M.hess(g, np.zeros(M.D))
    m_odd = float(M.e_odd @ H0 @ M.e_odd); m_even = float(M.e_even @ H0 @ M.e_even)
    wd = np.linalg.eigvalsh(H0[2:, 2:]); wall = np.linalg.eigvalsh(H0)
    mix = float(np.abs(H0[:2, 2:]).max())
    out = dict(m2_odd0=m_odd, m2_even0=m_even, m2_trip_offdiag=float(H0[0, 1]), m2_d0=float(wd[0]),
               doublet_eigs=wd.tolist(), all_eigs=wall.tolist(), trip_doublet_mix=mix,
               Podd_subspace_min=float(np.linalg.eigvalsh(M.Bm.T @ H0 @ M.Bm)[0]), cases={})

    def onset(m2, xi):
        if m2 >= 0:
            return 0.0, 'never'
        if xi == 0:
            return math.inf, 'always'
        return math.sqrt(-m2 / (12 * xi)), 'finite'
    XI = {'0': 0.0, '1/12': 1 / 12, '1/6': 1 / 6}
    for kt, xt in XI.items():
        for kd, xd in XI.items():
            ht, tt = onset(m_odd, xt); hd, td = onset(float(wd[0]), xd)
            if tt == 'never' and td == 'never':
                first = 'neither'
            elif ht > hd:
                first = 'P-odd'
            elif hd > ht:
                first = 'doublet'
            else:
                first = 'P-odd' if m_odd < wd[0] else 'doublet'
            out['cases'][f'{kt},{kd}'] = dict(H_on_odd=ht, kind_odd=tt, H_on_d=hd, kind_d=td, first=first,
                                             H_on_odd_GeV=ht * VC.MR if math.isfinite(ht) else None,
                                             H_on_d_GeV=hd * VC.MR if math.isfinite(hd) else None)
    log(f'Q1 origin: m2_odd0 {m_odd:+.4e}, m2_even0 {m_even:+.4e}, m2_d0 {wd[0]:+.4e} (doublet eigs {np.round(wd, 4)}), '
        f'triplet-doublet mix {mix:.1e}, lowest P-odd-subspace eig {out["Podd_subspace_min"]:+.4e}')
    for k, c in out['cases'].items():
        log(f'   (xi_t, xi_d) = ({k}): H_on odd {c["H_on_odd"]} ({c["kind_odd"]}), doublet {c["H_on_d"]} '
            f'({c["kind_d"]}) -> FIRST {c["first"]}')
    return out


def q1_line(M, H_grid):
    rows = []
    for xt in (0.0, 1 / 12, 1 / 6):
        grid = [0.0] if xt == 0.0 else H_grid
        for H in grid:
            f = M.VR(xt, 0.0); R = 12 * H * H

            def g(u):
                y = np.zeros(M.D); y[0] = y[1] = u / math.sqrt(2)
                return f(y, R)[0]
            us = np.linspace(0, 2.2 * M.s0, 121); vs = np.array([g(u) for u in us]); i = int(np.argmin(vs))
            lo, hi = us[max(i - 1, 0)], us[min(i + 1, len(us) - 1)]
            u = float(us[i])
            if hi > lo:
                r = minimize_scalar(g, bounds=(lo, hi), method='bounded', options=dict(xatol=1e-12))
                if r.fun <= vs[i]:
                    u = float(r.x)
            y = np.zeros(M.D); y[0] = y[1] = u / math.sqrt(2)
            Hs = M.hess(lambda z: f(z, R)[1], y)
            m_odd = float(M.e_odd @ Hs @ M.e_odd); m_d = float(np.linalg.eigvalsh(Hs[2:, 2:])[0])
            rows.append(dict(xi_t=xt, H=H, u=u, m2_odd=m_odd, m2_d_noxi=m_d))
            log(f'Q1 line point xi_t {xt:.4f} H {H:.3f}: u {u:.4f}, m2_odd {m_odd:+.4e}, m2_d (xi_d = 0) {m_d:+.4e}')
    races = {}
    for xd, kd in ((0.0, '0'), (1 / 12, '1/12'), (1 / 6, '1/6')):
        for xt, kt in ((0.0, '0'), (1 / 12, '1/12'), (1 / 6, '1/6')):
            res = []
            for H in H_grid:
                if xt == 0.0:
                    r0 = rows[0]; m_odd = r0['m2_odd']; m_d = r0['m2_d_noxi']
                else:
                    r0 = [r for r in rows if r['xi_t'] == xt and r['H'] == H][0]; m_odd = r0['m2_odd']; m_d = r0['m2_d_noxi']
                m_d = m_d + 12 * xd * H * H
                res.append(dict(H=H, m2_odd=m_odd, m2_d=m_d, P_first=bool(m_odd < min(0.0, m_d)),
                                doublet_first=bool(m_d < min(0.0, m_odd))))
            races[f'{kt},{kd}'] = res
            log(f'   line race ({kt},{kd}): P-first at H = {[r["H"] for r in res if r["P_first"]]}; doublet-first at '
                f'{[r["H"] for r in res if r["doublet_first"]]}')
    return dict(rows=rows, races=races)


def q1_thermal(M, T_grid):
    def hT(T):
        g = lambda y: M.P.VT_and_grad(y, T)[1]
        Hm = M.hess(g, np.zeros(M.D))
        return float(M.e_odd @ Hm @ M.e_odd), float(M.e_even @ Hm @ M.e_even), float(np.linalg.eigvalsh(Hm[2:, 2:])[0]), \
            float(np.linalg.eigvalsh(Hm)[0])
    rows = []
    for T in T_grid:
        o, e, d, a = hT(T)
        rows.append(dict(T=T, m2_odd=o, m2_even=e, m2_d=d, min_all=a))
        log(f'Q1 thermal T {T:.3f}: m2_odd {o:+.4e}, m2_even {e:+.4e}, m2_d {d:+.4e}, lowest {a:+.4e}')

    def onset(key, idx):
        neg = [r for r in rows if r[key] < 0]
        if not neg:
            return None, 'never tachyonic on the grid'
        top = max(r['T'] for r in neg)
        above = [r['T'] for r in rows if r['T'] > top]
        if not above:
            return top, 'tachyonic at the grid top'
        hi = min(above)
        Tc = brentq(lambda T: hT(T)[idx], top, hi, xtol=1e-4)
        return Tc, 'bisected'
    To, ko = onset('m2_odd', 0); Td, kd = onset('m2_d', 2); Ta, ka = onset('min_all', 3)
    first = 'doublet' if (To is None or (Td is not None and Td > To)) else 'P-odd'
    log(f'Q1 thermal onsets: P-odd {To} ({ko}); doublet {Td} ({kd}); origin lowest {Ta} ({ka}) -> FIRST {first}')
    return dict(rows=rows, T_on_odd=To, T_on_d=Td, T_on_all=Ta, first=first)


# ------------------------------------------------------------------------------------- Q2
def schedule(scen, H_i=None):
    """returns (H(t, N), R(t, N), noise_on(t, N), done(t, N)) as one function of (t, N) and the starting H."""
    if scen == 'S1':
        Ha, Hb, Nt = 0.7, 0.1, 30.0

        def s(t, N):
            H = Ha + (Hb - Ha) * min(N, Nt) / Nt
            Hdot = (Hb - Ha) / Nt * H
            return H, 6 * (2 * H * H + Hdot), True, N >= Nt
        return s, Ha
    Hinf = 0.5 if scen == 'S2a' else 0.354
    Ninf, tmat = 40.0, 60.0
    t1 = Ninf / Hinf

    def s(t, N):
        if t < t1:
            return Hinf, 12 * Hinf * Hinf, True, False
        H = Hinf / (1 + 1.5 * Hinf * (t - t1))
        return H, 3 * H * H, False, t >= t1 + tmat
    return s, Hinf


def run_traj(M, xt, xd, scen, rng, noise=True, vel=None, track_every=40):
    f = M.VR(xt, xd); sch, Hs = schedule(scen)
    D = M.D; s0 = M.s0
    y = rng.normal(size=D) * Hs / (2 * math.pi)
    v = np.zeros(D) if vel is None else vel.copy()
    t = 0.0; N = 0.0
    H, R, nz, done = sch(t, N)
    V, g = f(y, R)
    first = dict(t_trip=None, t_LR=None, t_dbl=None, t_D5=None, N_trip=None, N_LR=None, N_dbl=None, N_D5=None,
                 H_trip=None, H_LR=None, H_dbl=None, H_D5=None)
    left = False; maxd_after = 0.0; minA_after = 9.0
    track = []; k = 0
    while not done:
        fac = math.exp(-1.5 * H * DT)
        v *= fac; v -= 0.5 * DT * g; y = y + DT * v
        t += DT; N += H * DT
        H, R, nz, done = sch(t, N)
        V, g = f(y, R)
        v -= 0.5 * DT * g; v *= math.exp(-1.5 * H * DT)
        if noise and nz:
            v += 3 * H ** 2.5 / (2 * math.pi) * math.sqrt(DT) * rng.normal(size=D)
        if not np.all(np.isfinite(y)):
            break
        A = M.A(y); d = float(np.linalg.norm(y[2:])); trip = math.hypot(y[0], y[1])
        for key, cond in (('trip', trip > 0.5 * s0), ('LR', abs(A) >= 0.5), ('dbl', d > 0.5 * s0),
                          ('D5', abs(A) >= 0.5 and d <= 0.25 * s0)):
            if first['t_' + key] is None and cond:
                first['t_' + key] = t; first['N_' + key] = N; first['H_' + key] = H
        if first['t_D5'] is not None:
            maxd_after = max(maxd_after, d); minA_after = min(minA_after, abs(A))
            if abs(A) < 0.25 or d > 0.5 * s0:
                left = True
        if k % track_every == 0:
            track.append([round(t, 3), round(N, 3), round(H, 4), round(A, 4), round(d, 4), round(trip, 4),
                          round(M.podd(y), 4)])
        k += 1
    c = M.classify(y)
    return dict(scen=scen, xi_t=xt, xi_d=xd, noise=noise, vel=None if vel is None else float(np.linalg.norm(vel)),
                t_end=t, N_end=N, H_end=H, KE_end=float(0.5 * v @ v), reached_D5=first['t_D5'] is not None,
                stayed=(first['t_D5'] is not None and not left), max_d_after_D5=maxd_after,
                min_absA_after_D5=minA_after if first['t_D5'] is not None else None, **first, **c, track=track)


CASES = dict(A=(0.0, 1 / 6), B=(0.0, 1 / 12), C=(1 / 12, 1 / 6), D=(1 / 6, 1 / 6), E=(0.0, 0.0))


def q2_cells(M, xlabel, plan, out, save):
    Q2 = out.setdefault('Q2', {})
    for (case, scen, k, opt) in plan:
        xt, xd = CASES[case]
        rng = np.random.default_rng(SEED + 1000 * k + 17 * list(CASES).index(case) + {'S1': 1, 'S2a': 2, 'S2b': 3}[scen]
                                    + {'x1': 0, 'x05': 100000, 'x2': 200000}[xlabel] + (7 if opt else 0))
        vel = None; noise = True
        if opt == 'vel':
            u = M.Bm @ rng.normal(size=M.Bm.shape[1]); vel = 0.1 * u / np.linalg.norm(u)
        elif opt == 'nonoise':
            noise = False
        t1 = time.time()
        r = run_traj(M, xt, xd, scen, rng, noise=noise, vel=vel)
        r.update(case=case, seed_k=k, opt=opt, sec=round(time.time() - t1, 1))
        key = f'{xlabel}|{case}|{scen}' + (f'-{opt}' if opt else '')
        Q2.setdefault(key, []).append(r)
        log(f'Q2 {key} #{k}: {r["cls"]:<8} (A {r["A"]:+.3f}, |d| {r["d"]:.3f}, V/Vfv {r["ratio"]:+.4f}); first triplet>0.5s0 '
            f'N {r["N_trip"]} H {r["H_trip"]}; |A|>=0.5 N {r["N_LR"]} H {r["H_LR"]}; |d|>0.5s0 N {r["N_dbl"]} H '
            f'{r["H_dbl"]}; D5-nbhd N {r["N_D5"]} stayed {r["stayed"]}; raw end A {r["A_raw"]:+.3f} |d| {r["d_raw"]:.3f}; '
            f'{r["sec"]} s')
        save()


# ------------------------------------------------------------------------------------- S3 thermal tracking
def s3(M, kind, rng):
    Tg = [0.6, 0.55, 0.5, 0.47, 0.45, 0.43, 0.4, 0.37, 0.35, 0.33, 0.3, 0.25, 0.2, 0.15, 0.1, 0.05]
    y = np.zeros(M.D); rows = []
    for T in Tg:
        if kind == 'small':
            y = y + 0.01 * T * rng.normal(size=M.D)
        else:
            y = y + M.Bm @ (T / (2 * math.pi) * rng.normal(size=M.Bm.shape[1]))
        r = minimize(lambda z: M.P.VT_and_grad(z, T), y, jac=True, method='L-BFGS-B',
                     options=dict(maxiter=300, gtol=1e-9, ftol=1e-14))
        y = r.x
        rows.append(dict(T=T, A=M.A(y), d=float(np.linalg.norm(y[2:])), trip=float(math.hypot(y[0], y[1])), nit=int(r.nit)))
        log(f'S3 {kind} T {T:.3f}: A {rows[-1]["A"]:+.4f}, |d| {rows[-1]["d"]:.4f}, |trip| {rows[-1]["trip"]:.4f} ({r.nit} it)')
    c = M.classify(y)
    return dict(kind=kind, rows=rows, **c)


# ------------------------------------------------------------------------------------- controls
def controls(M, tun):
    res = {}
    ok1 = abs(tun['s'] - 2.98337552) <= 1e-6 and abs(M.P.mt2 + 0.2428280880) <= 1e-8
    res['C1'] = dict(ok=ok1, s=tun['s'], mt2=M.P.mt2); log(f'CONTROL C1 tuning: {"PASS" if ok1 else "FAIL"} {res["C1"]}')
    tF = json.loads((VCW / 'out' / 'vc_t_x1_F.json').read_text(encoding='utf-8'))
    r = minimize(M.VG, np.array(tF['T1']['distinct'][0]['y']), jac=True, method='L-BFGS-B',
                 options=dict(maxiter=600, gtol=1e-11, ftol=1e-15))
    ratio = M.P.V(r.x, 'F') / M.V_fv; ok2 = abs(ratio - 3.5271) <= 5e-4
    res['C2'] = dict(ok=ok2, ratio=ratio); log(f'CONTROL C2 doublet-point depth: {"PASS" if ok2 else "FAIL"} {ratio:.6f}')
    lam = lambda T: float(np.linalg.eigvalsh(M.hess(lambda y: M.P.VT_and_grad(y, T)[1], np.zeros(M.D)))[0])
    To = brentq(lam, 0.40, 0.50, xtol=1e-4); ok3 = abs(To - 0.457) <= 0.005
    res['C3'] = dict(ok=ok3, T_o=To); log(f'CONTROL C3 T_o: {"PASS" if ok3 else "FAIL"} {To:.4f} m_R')
    ln = q1_line(M, [0.1])
    r0 = ln['rows'][0]; hc = math.sqrt(-r0['m2_odd']) if r0['m2_odd'] < 0 else 0.0
    ok4 = abs(hc - 0.4583) <= 0.005 * 0.4583 and abs(r0['u'] - 1.6645) <= 1e-3
    res['C4'] = dict(ok=ok4, H_crit_weak=hc, GeV=hc * VC.MR, u=r0['u'])
    log(f'CONTROL C4 IFT H_crit,weak(x=1, xi_t=0): {"PASS" if ok4 else "FAIL"} {hc:.5f} m_R = {hc * VC.MR:.4e} GeV, u {r0["u"]:.5f}')
    # C5: SYM's 'SO 1e+12 b0'
    nb = M.Bp.shape[1]; no = M.Bm.shape[1]
    rng = np.random.default_rng(SEED + 3); BD = []
    for k in range(4):
        u = rng.normal(size=nb); u /= np.linalg.norm(u); BD.append(M.Bp @ (u * rng.uniform(0, 1) * M.s0))
    NOISE = rng.normal(size=(64, M.D))
    h = 1e12 / VC.MR; sig = h / (2 * math.pi)
    y = BD[0] + M.Bm @ (sig * NOISE[0][:no]); vel = np.zeros(M.D)
    fR = M.VR(1 / 6, 1 / 6); R = 12 * h * h; dt = 0.1
    V, g = fR(y, R); t = 0.0; fac = math.exp(-1.5 * h * dt)
    while h * t < 2.0:
        vel *= fac; vel -= 0.5 * dt * g; y = y + dt * vel
        V, g = fR(y, R); vel -= 0.5 * dt * g; vel *= fac; t += dt
    c = M.classify(y); ok5 = c['cls'] == 'doublet'
    res['C5'] = dict(ok=ok5, **c); log(f'CONTROL C5 SYM SO 1e+12 b0: {"PASS" if ok5 else "FAIL"} class {c["cls"]}, V/Vfv {c["ratio"]:.4f}')
    # C6
    rng = np.random.default_rng(SEED + 6)
    u = rng.normal(size=M.D); y = u / np.linalg.norm(u) * M.s0; v = np.zeros(M.D)
    V, g = M.VG(y); E0 = V; t = 0.0; drift = 0.0
    while t < 20.0:
        v -= 0.5 * DT * g; y = y + DT * v; V, g = M.VG(y); v -= 0.5 * DT * g; t += DT
        drift = max(drift, abs(0.5 * v @ v + V - E0) / max(abs(E0), 1.0))
    u = rng.normal(size=M.D); y = u / np.linalg.norm(u) * 0.7 * M.s0
    fR = M.VR(0.0, 1 / 6); R = 12 * 0.3 ** 2
    gA = fR(y, R)[1]
    gN = np.array([(fR(y + 1e-5 * e, R)[0] - fR(y - 1e-5 * e, R)[0]) / 2e-5 for e in np.eye(M.D)])
    dev = float(np.abs(gA - gN).max() / np.abs(gA).max())
    ok6 = drift <= 1e-3 and dev <= 1e-6
    res['C6'] = dict(ok=ok6, drift=drift, grad_dev=dev, closure=M.closure)
    log(f'CONTROL C6 integrator/gradient: {"PASS" if ok6 else "FAIL"} drift {drift:.1e}, grad rel dev {dev:.1e}, P closure {M.closure:.1e}')
    res['all_pass'] = all(v['ok'] for k, v in res.items() if isinstance(v, dict) and 'ok' in v)
    return res


# ------------------------------------------------------------------------------------- workers
H_GRID = [0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.7]
T_GRID = [0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.6, 0.8, 1.0]


def worker(name):
    if name == 'sp':
        return sp_chain()
    x = {'x1a': 1.0, 'x1b': 1.0, 'x1c': 1.0, 'x1t': 1.0, 'x05': 0.5, 'x2': 2.0}[name]
    xl = {1.0: 'x1', 0.5: 'x05', 2.0: 'x2'}[x]
    fn = HERE / f'hsl_part_{name}.json'
    P, tun = physics_setup(x)
    M = Model(P)
    out = dict(worker=name, x=x, script_sha256=sha(__file__), vc_common_sha256=sha(VC.__file__), tuning=dict(
        s=tun['s'], sL=tun['sL'], mt2=P.mt2, grad=tun['grad']), s0=M.s0, V_fv=M.V_fv, MR=VC.MR)

    def save():
        out['sec'] = round(time.time() - T0, 1)
        fn.write_text(json.dumps(VC.clean(out), indent=1, default=float), encoding='utf-8', newline='\n')
    save()
    if name in ('x1a', 'x05', 'x2'):
        out['Q1_origin'] = q1_origin(M); save()
        out['Q1_line'] = q1_line(M, H_GRID); save()
    if name in ('x1t', 'x05', 'x2'):
        out['Q1_thermal'] = q1_thermal(M, T_GRID); save()
    plan = []
    if name == 'x1a':
        plan = [(c, 'S1', k, None) for k in range(2) for c in 'ABCDE']
    elif name == 'x1b':
        plan = [(c, 'S2a', k, None) for k in range(2) for c in 'ABD'] + [('A', 'S2a', 0, 'nonoise')]
    elif name == 'x1c':
        plan = [(c, 'S2b', k, None) for k in range(2) for c in 'AD'] + [(c, 'S1', 0, 'vel') for c in 'AD']
    elif name in ('x05', 'x2'):
        plan = [(c, s, 0, None) for s in ('S1', 'S2a') for c in 'AD']
    q2_cells(M, xl, plan, out, save)
    if name == 'x1t':
        out.setdefault('Q2', {})
        for kind, k in (('small', 0), ('podd', 1)):
            r = s3(M, kind, np.random.default_rng(SEED + 500 + k))
            r.update(case='thermal', scen='S3')
            out['Q2'].setdefault('x1|T|S3', []).append(r)
            log(f'Q2 x1|T|S3 {kind}: {r["cls"]} (A {r["A"]:+.3f}, |d| {r["d"]:.3f}, V/Vfv {r["ratio"]:+.4f})')
            save()
    VC.EN.restore_setting()
    log('worker done'); save()


SP_POINTS = ['Hb', 'f0300_s1000', 'f0200_s1400', 'f0330_s1250', 'f0250_s1000', 'f0200_s1000', 'f0270_s0900',
             'f0250_s1250', 'f0330_s1000']
SPW = NOTES / 'strip_predictions_sp_2026-11-28' / 'working'


def sp_chain():
    """Q3 (b): the strip points one after another, each in its own process (the stand-in is per process)."""
    env = dict(os.environ)
    for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        env[k] = '1'      # as Test SP's runs (the cache key is a bitwise hash of the couplings)
    res = {}
    for pt in SP_POINTS:
        t1 = time.time()
        p = subprocess.run([sys.executable, '-B', '-u', str(pathlib.Path(__file__)), '--sppoint', pt],
                           capture_output=True, text=True, encoding='utf-8', env=env, cwd=str(HERE))
        print(f'---------------- strip point {pt} (exit {p.returncode}, {time.time() - t1:.0f} s)\n{p.stdout}{p.stderr}',
              flush=True)
        fj = HERE / f'hsl_sp_{pt}.json'
        res[pt] = json.loads(fj.read_text(encoding='utf-8')) if fj.exists() else dict(error=p.returncode)
        (HERE / 'hsl_part_sp.json').write_text(json.dumps(dict(worker='sp', Q3_points=res), indent=1, default=float),
                                              encoding='utf-8', newline='\n')
    log('sp chain done')


def sp_point(pt):
    os.environ['INF_POINT'] = pt
    sys.path.insert(0, str(SPW / 'inflation'))
    import inf_rc   # noqa  (Test SP's stand-in, read-only)
    sys.modules['ri_common'] = inf_rc
    fn = HERE / f'hsl_sp_{pt}.json'
    P, tun = physics_setup(1.0, cache=SPW / 'inflation' / 'cache' / pt, check_key=True)
    assert VC.RC is inf_rc
    if P is None:
        fn.write_text(json.dumps(dict(point=pt, **tun)), encoding='utf-8', newline='\n'); log(f'{pt}: {tun}'); return
    M = Model(P)
    o = q1_origin(M); ln = q1_line(M, [])
    r0 = ln['rows'][0]
    out = dict(point=pt, tuning=dict(s=tun['s'], mt2=P.mt2, grad=tun['grad']), s0=M.s0, V_fv=M.V_fv, Q1_origin=o,
               line_H0=r0, line_P_first_H0=bool(r0['m2_odd'] < min(0.0, r0['m2_d_noxi'])),
               H_on_d={k: math.sqrt(-o['m2_d0'] / (12 * xi)) if o['m2_d0'] < 0 else 0.0
                       for k, xi in (('1/12', 1 / 12), ('1/6', 1 / 6))}, sec=round(time.time() - T0, 1))
    out['H_on_d_GeV'] = {k: v * VC.MR for k, v in out['H_on_d'].items()}
    fn.write_text(json.dumps(VC.clean(out), indent=1, default=float), encoding='utf-8', newline='\n')
    log(f'{pt}: s0 {M.s0:.5f}, m_t^2 {P.mt2:+.6f}; m2_odd0 {o["m2_odd0"]:+.3e}, m2_d0 {o["m2_d0"]:+.4f}; line H=0 u '
        f'{r0["u"]:.4f} m2_odd {r0["m2_odd"]:+.4f} m2_d {r0["m2_d_noxi"]:+.4f} -> P-first {out["line_P_first_H0"]}')


def selftest():
    P, tun = physics_setup(1.0)
    M = Model(P)
    res = controls(M, tun)
    out = dict(script_sha256=sha(__file__), controls=res, sec=round(time.time() - T0, 1))
    (HERE / 'hsl_selftest.json').write_text(json.dumps(VC.clean(out), indent=1, default=float), encoding='utf-8',
                                           newline='\n')
    log(f'SELFTEST: {"ALL PASS" if res["all_pass"] else "FAILURES"}')
    VC.EN.restore_setting()


if __name__ == '__main__':
    if '--selftest' in sys.argv:
        selftest()
    elif '--sppoint' in sys.argv:
        sp_point(sys.argv[sys.argv.index('--sppoint') + 1])
    elif '--worker' in sys.argv:
        worker(sys.argv[sys.argv.index('--worker') + 1])
    else:
        assert FROZEN_PREFIX is not None, 'freeze first'
        driver()
