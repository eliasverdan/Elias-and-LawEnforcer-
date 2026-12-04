"""Scoping SYM (PROTOCOL_SYM.txt): a parity-symmetric start on Check VC's subspace X (K1, one loop, x = 1, conv F).

Usage:  py -3.11 -B sym.py --selftest      (controls C1-C6 only; no registered prediction is evaluated)
        py -3.11 -B sym.py                 (full run: controls, Q1, Q2, Q3; writes sym_output.json)
Read-only import of Check VC's vc_common (which imports Check RI's ri_common). Writes only into this folder.
No results are written into this file (DISPOSITIONS_VC F15 (c)).
"""
import hashlib
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parent
VCW = NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'
sys.path.insert(0, str(VCW))
SELF = '--selftest' in sys.argv
T0 = time.time()

import numpy as np   # noqa: E402
from scipy.optimize import minimize, root, minimize_scalar   # noqa: E402

import vc_common as VC   # noqa: E402  (read-only)

OUT = {}
FN = HERE / ('sym_selftest.json' if SELF else 'sym_output.json')
PASS = []; FAIL = []

# ------------------------------------------------------------------ run constants (set before the freeze)
DT = 0.1                          # second-order step (1/m_R); C6 checks energy conservation at this step
N_MAX = 2.0                       # e-folds per second-order run
K_OD = dict(a=1, ap=1, b=4, c=1)  # overdamped samples per H
K_SO = dict(a=1, ap=1, b=4, c=1)  # second-order samples per H (and per proxy)
TAU_MAX = 3000.0; OD_TOL = 1e-4; OD_GSTOP = 1e-4; OD_MAXEV = 800
H_GEV = [3e9, 1e10, 1e12, 2e13]
SEED = 20261202


def log(m):
    print(f'[{time.time() - T0:7.1f} s] {m}', flush=True)


def save():
    OUT['sec'] = round(time.time() - T0, 1)
    FN.write_text(json.dumps(VC.clean(OUT), indent=1, default=float), encoding='utf-8', newline='\n')


def check(name, ok, info=''):
    (PASS if ok else FAIL).append(name)
    log(f'CONTROL {name}: {"PASS" if ok else "FAIL"} {info}')
    OUT.setdefault('controls', {})[name] = dict(ok=bool(ok), info=info)


OUT['driver_sha256'] = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
OUT['vc_common_sha256'] = VC.file_sha(VC.__file__)
OUT['setup_sec'] = VC.SETUP_SEC
MR = VC.MR; DIM = VC.DIM; N = VC.N; E = VC.E

# ------------------------------------------------------------------ the potential (VC, x = 1, F, joint re-tuning)
P = VC.Sub(1.0, log=log)
tun = P.retune_joint('F')
y_fv = P.y_fv.copy(); y_mir = P.y_mirror.copy()
V_fv = P.V(y_fv, 'F'); s0 = float(y_fv[0])
OUT['tuning'] = dict(s=tun['s'], sL=tun['sL'], mt2=P.mt2, shift=tun['shift'], grad=tun['grad'], V_fv=V_fv, s0=s0)
log(f'joint re-tuning: s {tun["s"]:.8f}, m_t^2 {P.mt2:+.10f}, |grad| {tun["grad"]:.1e}; V_fv {V_fv:+.10e}')


def VF(y):
    return P.V(y, 'F')


def VG(y):
    return P.V_and_grad(y, 'F')


def VGinf(y, h):
    v, g = P.V_and_grad(y, 'F')
    return v + h * h * float(y @ y), g + 2 * h * h * y


def hessX(y, h=0.0, step=1e-4):
    Hm = np.zeros((DIM, DIM))
    for a in range(DIM):
        e = np.zeros(DIM); e[a] = step
        Hm[:, a] = (VGinf(y + e, h)[1] - VGinf(y - e, h)[1]) / (2 * step)
    return 0.5 * (Hm + Hm.T)


def A_of(y):
    return float((y[0] ** 2 - y[1] ** 2) / s0 ** 2)


def dnorm(y):
    return float(np.linalg.norm(y[2:]))


# ------------------------------------------------------------------ parity on X
C = VC.C
if hasattr(C, 'parity'):
    par = C.parity; par_src = f'engine content {type(C).__name__}.parity'
else:
    sys.path.insert(0, str(NOTES / 'benchmark_sextet_bs_2026-11-25' / 'working'))
    import bs_model as bm   # noqa: E402
    Cx = bm.ContentX(tuple(nm for nm, _ in C.fields))
    assert Cx.n == C.n and dict(Cx.off) == dict(C.off) and dict(Cx.nc) == dict(C.nc), 'layout differs'
    par = Cx.parity; par_src = 'bs_model.ContentX.parity (same layout)'
Pm = np.column_stack([np.real(np.asarray(par(np.eye(N)[:, j]), complex)) for j in range(N)])
PX = E.T @ Pm @ E
closure = float(np.abs(Pm @ E - E @ PX).max())
wP, UP = np.linalg.eigh(0.5 * (PX + PX.T))
Bp = UP[:, wP > 0]; Bm = UP[:, wP < 0]
Pip = Bp @ Bp.T; Pim = Bm @ Bm.T


def podd(y):
    return float(np.linalg.norm(Pim @ y))


# ------------------------------------------------------------------ controls
def controls():
    vm = VF(y_mir)
    check('C1a VC-C4 V_F(mirror) = V_F(D5)', abs(vm - V_fv) <= 1e-9 * abs(V_fv), f'dev {abs(vm - V_fv) / abs(V_fv):.2e}')
    check('C1b VC tuning reproduced', abs(tun['s'] - 2.98337552) <= 1e-6 and abs(P.mt2 + 0.2428280880) <= 1e-8,
          f's {tun["s"]:.8f}, m_t^2 {P.mt2:+.10f}')
    tF = json.loads((VCW / 'out' / 'vc_t_x1_F.json').read_text(encoding='utf-8'))
    y_rec = np.array(tF['T1']['distinct'][0]['y'])
    res = minimize(VG, y_rec, jac=True, method='L-BFGS-B', options=dict(maxiter=600, gtol=1e-11, ftol=1e-15))
    y_dp = res.x; g = float(np.abs(VG(y_dp)[1]).max())
    ratio = VF(y_dp) / V_fv
    check('C2 doublet-point depth ratio 3.5271 +- 5e-4', abs(ratio - 3.5271) <= 5e-4 and g <= 1e-6,
          f'ratio {ratio:.6f} (VC 3.527059), |grad| {g:.1e}, moved {np.linalg.norm(y_dp - y_rec):.1e}')
    inv = float(np.abs(PX @ PX - np.eye(DIM)).max()); orth = float(np.abs(PX.T @ PX - np.eye(DIM)).max())
    py = PX @ y_fv
    dmir = min(np.abs(py - y_mir).max(), np.abs(py - np.array([y_mir[0], -y_mir[1]] + list(y_mir[2:]))).max())
    check('C3 X is P-closed, P_X orthogonal involution, P_X D5 = mirror',
          closure <= 1e-10 and inv <= 1e-12 and orth <= 1e-12 and dmir <= 1e-10,
          f'closure {closure:.1e}, |P^2-1| {inv:.1e}, |P^TP-1| {orth:.1e}, |P D5 - mirror| {dmir:.1e} '
          f'(P_X[1,0] = {PX[1, 0]:+.3f}); parity source: {par_src}')
    rng = np.random.default_rng(SEED + 1)
    devP = devE = 0.0
    for _ in range(10):
        u = rng.normal(size=DIM); y = u / np.linalg.norm(u) * rng.uniform(0, 1.5 * s0)
        v = VF(y)
        devP = max(devP, abs(VF(PX @ y) - v) / (1 + abs(v))); devE = max(devE, abs(VF(-y) - v) / (1 + abs(v)))
    check('C4 V_F P-invariant and even on X', devP <= 1e-10 and devE <= 1e-10, f'P dev {devP:.1e}, even dev {devE:.1e}')
    dev = 0.0
    for _ in range(3):
        u = rng.normal(size=DIM); y = u / np.linalg.norm(u) * rng.uniform(0.3, 1.2) * s0
        g = VG(y)[1]
        gn = np.array([(VF(y + 1e-5 * e) - VF(y - 1e-5 * e)) / 2e-5 for e in np.eye(DIM)])
        dev = max(dev, float(np.abs(g - gn).max() / max(np.abs(g).max(), 1e-12)))
    check('C5 analytic gradient vs central differences', dev <= 1e-6, f'rel dev {dev:.1e}')
    # C6 (i) energy conservation at h = 0
    u = rng.normal(size=DIM); y = u / np.linalg.norm(u) * s0; v = np.zeros(DIM)
    Vv, g = VG(y); E0 = Vv; tt = 0.0; drift = 0.0; t1 = time.time(); nst = 0
    while tt < 20.0:
        v -= 0.5 * DT * g; y = y + DT * v; Vv, g = VG(y); v -= 0.5 * DT * g; tt += DT; nst += 1
        drift = max(drift, abs(0.5 * v @ v + Vv - E0) / max(abs(E0), 1.0))
    ms = (time.time() - t1) / nst * 1e3
    check('C6i damped Verlet at h = 0 conserves E (dt = DT)', drift <= 1e-3,
          f'max rel drift {drift:.1e} over t = 20 ({nst} steps, {ms:.1f} ms per gradient)')
    OUT['ms_per_gradient'] = ms
    # C6 (ii) Heun-Euler flow monotone
    u = rng.normal(size=DIM); y0 = u / np.linalg.norm(u) * 0.8 * s0
    r = flow_od(y0, 1e-3, max_evals=200, keep_V=True)
    mono = bool(np.all(np.diff(r['Vtrack']) <= 1e-12))
    check('C6ii overdamped flow decreases V monotonically', mono, f'{len(r["Vtrack"])} accepted steps')
    # Hessian scale (for the choice of DT; reported)
    lmax = []
    for yy in (y_dp, y_fv, y0):
        lmax.append(float(np.linalg.eigvalsh(hessX(yy))[-1]))
    OUT['hess_max'] = lmax
    log(f'largest X-Hessian eigenvalue at doublet point, D5, a random point: {lmax}; omega_max dt = '
        f'{math.sqrt(max(lmax)) * DT:.3f}')
    return y_dp


# ------------------------------------------------------------------ flows
def classify(y, h):
    yq = minimize(lambda z: VGinf(z, h), y, jac=True, method='L-BFGS-B',
                  options=dict(maxiter=600, gtol=1e-10, ftol=1e-15)).x
    A = A_of(yq); d = dnorm(yq); vF = VF(yq)
    if np.linalg.norm(yq) <= 0.05 * s0:
        cl = 'origin'
    elif A >= 0.5 and d <= 0.25 * s0:
        cl = 'D5'
    elif A <= -0.5 and d <= 0.25 * s0:
        cl = 'mirror'
    elif abs(A) <= 0.1 and d >= 0.5 * s0 and abs(vF - V_DP) <= 0.02 * abs(V_DP):
        cl = 'doublet'
    else:
        cl = 'other'
    return dict(cls=cl, A=A, d=d, podd=podd(yq), VF_ratio=vF / V_fv, s=float(yq[0]), sL=float(yq[1]),
                quench_move=float(np.linalg.norm(yq - y)), podd_end_raw=podd(y), A_end_raw=A_of(y))


def flow_od(y0, h, max_evals=OD_MAXEV, keep_V=False):
    """overdamped flow dy/dtau = -grad V_inf, N = 3 h^2 tau; adaptive Heun-Euler."""
    y = y0.copy(); v, g = VGinf(y, h); V0 = v; tau = 0.0; dt = 1e-2; nev = 1
    Nb = None; NLR = None; Vt = [v]; maxpodd = podd(y)
    while tau < TAU_MAX and nev < max_evals:
        k1 = -g
        ve, ge = VGinf(y + dt * k1, h); nev += 1
        err = 0.5 * dt * float(np.linalg.norm(ge + k1))
        if err <= OD_TOL:
            y = y + 0.5 * dt * (k1 - ge); v, g = VGinf(y, h); nev += 1; tau += dt
            if keep_V:
                Vt.append(v)
            po = podd(y); maxpodd = max(maxpodd, po)
            if Nb is None and po > 0.5 * s0:
                Nb = 3 * h * h * tau
            if NLR is None and abs(A_of(y)) > 0.5:
                NLR = 3 * h * h * tau
            if float(np.linalg.norm(g)) < OD_GSTOP and v < V0 - 1e-3:
                break
        dt = dt * min(2.0, max(0.2, 0.9 * math.sqrt(OD_TOL / max(err, 1e-300))))
    return dict(y=y, tau=tau, N_end=3 * h * h * tau, N_break=Nb, N_LR=NLR, evals=nev, gnorm=float(np.linalg.norm(g)),
                max_podd=maxpodd, Vtrack=Vt if keep_V else None)


def flow_so(y0, h, n_max=N_MAX):
    """y'' + 3 h y' + grad V_inf = 0 (t in 1/m_R, N = h t), damped velocity Verlet, zero initial velocity."""
    y = y0.copy(); vel = np.zeros(DIM); v, g = VGinf(y, h); t = 0.0
    fac = math.exp(-1.5 * h * DT); Nb = None; NLR = None; tb = None; tLR = None; maxpodd = podd(y); maxA = abs(A_of(y))
    while h * t < n_max:
        vel *= fac; vel -= 0.5 * DT * g; y = y + DT * vel
        v, g = VGinf(y, h); vel -= 0.5 * DT * g; vel *= fac; t += DT
        po = podd(y); aa = abs(A_of(y)); maxpodd = max(maxpodd, po); maxA = max(maxA, aa)
        if Nb is None and po > 0.5 * s0:
            Nb = h * t; tb = t
        if NLR is None and aa > 0.5:
            NLR = h * t; tLR = t
        if not np.all(np.isfinite(y)):
            break
    return dict(y=y, t=t, N_end=h * t, N_break=Nb, N_LR=NLR, t_break=tb, t_LR=tLR, KE=float(0.5 * vel @ vel),
                max_podd=maxpodd, max_absA=maxA)


# ------------------------------------------------------------------ main
y_dp = controls()
V_DP = VF(y_dp)
save()
if SELF:
    log(f'SELFTEST done: {len(PASS)} PASS, {len(FAIL)} FAIL {FAIL}')
    save()
    sys.exit(0)

# ---------------- Q1
blk = {'s,sL': [0, 1], 'Phi': list(range(2, 10)), 'Sigma': list(range(10, 18))}
q1 = dict(parity_source=par_src, closure=closure, dim_even=int(Bp.shape[1]), dim_odd=int(Bm.shape[1]),
          PX_ssL=PX[:2, :2].tolist(), blocks={})
for nm, ix in blk.items():
    sub = PX[np.ix_(ix, ix)]
    out_blk = float(np.abs(PX[np.ix_([i for i in range(DIM) if i not in ix], ix)]).max())
    tr = float(np.trace(sub))
    q1['blocks'][nm] = dict(even=int(round((len(ix) + tr) / 2)), odd=int(round((len(ix) - tr) / 2)),
                            leaks_out=out_blk)
zp = minimize(lambda z: (lambda vg: (vg[0], Bp.T @ vg[1]))(VG(Bp @ z)), Bp.T @ y_dp, jac=True, method='L-BFGS-B',
              options=dict(maxiter=800, gtol=1e-12, ftol=1e-16)).x
y_dpp = Bp @ zp
q1['points'] = {nm: dict(podd=podd(y), podd_over_s0=podd(y) / s0, VF_ratio=VF(y) / V_fv, A=A_of(y))
                for nm, y in (('D5', y_fv), ('mirror', y_mir), ('origin', np.zeros(DIM)), ('doublet_VC_rep', y_dp),
                              ('doublet_P_even_rep', y_dpp))}
q1['V_dpp_minus_V_dp_rel'] = (VF(y_dpp) - V_DP) / abs(V_DP)
q1['grad_full_at_y_dpp'] = float(np.abs(VG(y_dpp)[1]).max())
OUT['Q1'] = q1
log(f'Q1: dim X+ {q1["dim_even"]}, X- {q1["dim_odd"]}; PX on (s, sL) {np.round(PX[:2, :2], 6).tolist()}; blocks '
    f'{q1["blocks"]}')
for nm, r in q1['points'].items():
    log(f'   {nm:<20} |Pi- y| {r["podd"]:.6f} ({r["podd_over_s0"]:.4f} s0), V/V_fv {r["VF_ratio"]:.6f}, A {r["A"]:+.4f}')
log(f'   V(y_dp+) - V(y_dp) relative {q1["V_dpp_minus_V_dp_rel"]:+.2e}; full |grad| at y_dp+ {q1["grad_full_at_y_dpp"]:.1e}')
save()

# ---------------- Q2
HG = {H: H / MR for H in H_GEV}


def fz(z):
    v, g = VG(Bp @ z)
    return v, Bp.T @ g


def gz(z):
    return Bp.T @ VG(Bp @ z)[1]


rng = np.random.default_rng(SEED)
starts = [('origin', np.zeros(Bp.shape[1])), ('Pi+ y_dp', Bp.T @ y_dp)]
for a in (0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4):
    y = np.zeros(DIM); y[0] = y[1] = a / math.sqrt(2)
    starts.append((f'line_{a:g}', Bp.T @ y))
ll = minimize_scalar(lambda a: VF(np.array([a, a] + [0.0] * 16) / math.sqrt(2)), bounds=(0.05, 1.5 * s0),
                     method='bounded', options=dict(xatol=1e-10))
yl = np.array([ll.x, ll.x] + [0.0] * 16) / math.sqrt(2)
starts.append(('line_min', Bp.T @ yl))
rand = []
for k in range(30):
    u = rng.normal(size=Bp.shape[1]); u /= np.linalg.norm(u)
    rand.append((f'random_{k}', u * rng.uniform(0.2, 1.5) * s0))
starts += rand
stat = [dict(start='origin', how='exact', z=np.zeros(Bp.shape[1]))]
for nm, z0 in starts:
    if nm == 'origin':
        continue
    r = minimize(fz, z0, jac=True, method='L-BFGS-B', options=dict(maxiter=800, gtol=1e-11, ftol=1e-15))
    stat.append(dict(start=nm, how='min', z=r.x))
root_starts = [s for s in starts if s[0].startswith('line') or s[0] == 'Pi+ y_dp'] + rand[:8]
for nm, z0 in root_starts:
    r = root(gz, z0, method='hybr', options=dict(xtol=1e-12))
    stat.append(dict(start=nm, how='root', z=r.x))
pts = []
for st in stat:
    y = Bp @ st['z']; v, g = VG(y); gn = float(np.abs(g).max())
    st.update(y=y, V=v, grad=gn)
    if gn > 1e-6:
        continue
    for q in pts:
        if abs(q['V'] - v) <= 1e-8 * abs(V_fv):
            q['copies'] += 1; q['starts'].append(f'{st["start"]}/{st["how"]}')
            break
    else:
        pts.append(dict(V=v, y=y, copies=1, starts=[f'{st["start"]}/{st["how"]}'], grad=gn))
pts.sort(key=lambda q: q['V'])
q2 = dict(line_min=dict(a=float(ll.x), V=float(ll.fun), dV_from_fv=float(ll.fun - V_fv)), points=[],
          n_attempts=len(stat), n_converged=sum(1 for s in stat if s['grad'] <= 1e-6))
log(f'Q2: line minimum |y| {ll.x:.4f}, V - V_fv {ll.fun - V_fv:+.4e}; {len(pts)} distinct stationary points on X+ '
    f'({q2["n_converged"]}/{len(stat)} attempts converged)')
for q in pts:
    y = q['y']; Hm = hessX(y)
    he = Bp.T @ Hm @ Bp; ho = Bm.T @ Hm @ Bm; mix = float(np.abs(Bp.T @ Hm @ Bm).max())
    we = np.linalg.eigvalsh(he); wo = np.linalg.eigvalsh(ho)
    d = y[2:]; nd = np.linalg.norm(d)
    row = dict(V=q['V'], ratio=q['V'] / V_fv, s=float(y[0]), sL=float(y[1]), d=float(nd),
               w_Phi=float(np.sum(d[:8] ** 2) / max(nd * nd, 1e-300)), podd=podd(y), grad=q['grad'], copies=q['copies'],
               starts=q['starts'][:12], eig_even=we.tolist(), eig_odd=wo.tolist(), block_mix=mix,
               eig_odd_over_H2={f'{H:.0e}': (wo / HG[H] ** 2).tolist() for H in (3e9, 1e10)},
               eig_even_over_H2={f'{H:.0e}': (we / HG[H] ** 2).tolist() for H in (3e9, 1e10)},
               n_neg_even=int((we < -1e-6).sum()), n_neg_odd=int((we < -1e-6).sum() * 0 + (wo < -1e-6).sum()),
               n_zero_odd=int((np.abs(wo) <= 1e-6).sum()), y=y.tolist())
    q2['points'].append(row)
    log(f'   V/V_fv {row["ratio"]:+.6f} (s {row["s"]:+.4f}, sL {row["sL"]:+.4f}, |d| {nd:.4f}, Phi {row["w_Phi"]:.3f}, '
        f'|Pi- y| {row["podd"]:.1e}; x{q["copies"]}): even eig [{we[0]:+.4e} .. {we[-1]:+.4e}] ({row["n_neg_even"]} neg), '
        f'odd eig [{wo[0]:+.4e} .. {wo[-1]:+.4e}] ({row["n_neg_odd"]} neg, {row["n_zero_odd"]} zero); mix {mix:.1e}')
    log(f'      odd eigenvalues: {np.array2string(wo, precision=4)}')
    save()
OUT['Q2'] = q2
save()

# ---------------- Q3
rng = np.random.default_rng(SEED + 3)
nb = Bp.shape[1]; no = Bm.shape[1]
B_DRAWS = []
for k in range(max(K_OD['b'], K_SO['b'])):
    u = rng.normal(size=nb); u /= np.linalg.norm(u)
    B_DRAWS.append(Bp @ (u * rng.uniform(0, 1) * s0))
NOISE = rng.normal(size=(64, DIM))       # unit normals; first nb entries -> X+, last no -> X- (fixed draws)


def initial(kind, k, sig):
    eta = NOISE[k]
    odd = Bm @ (sig * eta[:no])
    if kind == 'a':
        even = np.zeros(DIM)
    elif kind == 'ap':
        even = Bp @ (sig * eta[no:no + nb])
    elif kind == 'b':
        even = B_DRAWS[k]
    else:
        even = y_dpp.copy()
    return even + odd


def summarise(rows):
    out = {}
    for kind in ('a', 'ap', 'b', 'c'):
        rs = [r for r in rows if r['kind'] == kind]
        if not rs:
            continue
        cls = {}
        for r in rs:
            cls[r['cls']] = cls.get(r['cls'], 0) + 1
        out[kind] = dict(n=len(rs), classes=cls, N_break=[r['N_break'] for r in rs], N_LR=[r['N_LR'] for r in rs])
    return out


q3 = dict(K_OD=K_OD, K_SO=K_SO, DT=DT, N_MAX=N_MAX, overdamped={}, second_order={}, proxy={})
for H in H_GEV:
    h = HG[H]; sig = h / (2 * math.pi); rows = []
    for kind in ('a', 'ap', 'b', 'c'):
        for k in range(K_OD[kind]):
            y0 = initial(kind, k, sig)
            r = flow_od(y0, h)
            c = classify(r['y'], h)
            row = dict(kind=kind, k=k, N_break=r['N_break'], N_LR=r['N_LR'], N_end=r['N_end'], tau=r['tau'],
                       evals=r['evals'], gnorm=r['gnorm'], max_podd=r['max_podd'], **c)
            rows.append(row)
            log(f'OD H {H:.0e} {kind}{k}: {c["cls"]:<8} A {c["A"]:+.3f} |d| {c["d"]:.3f} V/Vfv {c["VF_ratio"]:+.4f} '
                f'|Pi-| {c["podd"]:.2e} N_break {r["N_break"]} N_LR {r["N_LR"]} (tau {r["tau"]:.1f}, N {r["N_end"]:.2e}, '
                f'{r["evals"]} ev, |g| {r["gnorm"]:.1e}, quench move {c["quench_move"]:.2e})')
    q3['overdamped'][f'{H:.0e}'] = dict(h=h, sigma=sig, rows=rows, summary=summarise(rows))
    OUT['Q3'] = q3
    save()


def so_block(h, sig, label, store):
    rows = []
    for kind in ('a', 'ap', 'b', 'c'):
        for k in range(K_SO[kind]):
            y0 = initial(kind, k, sig)
            r = flow_so(y0, h)
            c = classify(r['y'], h)
            row = dict(kind=kind, k=k, N_break=r['N_break'], N_LR=r['N_LR'], t_break=r['t_break'], t_LR=r['t_LR'],
                       KE_end=r['KE'], max_podd=r['max_podd'], max_absA=r['max_absA'], **c)
            rows.append(row)
            log(f'SO {label} {kind}{k}: {c["cls"]:<8} A {c["A"]:+.3f} |d| {c["d"]:.3f} V/Vfv {c["VF_ratio"]:+.4f} '
                f'|Pi-| {c["podd"]:.2e} N_break {r["N_break"]} (t {r["t_break"]}) N_LR {r["N_LR"]} (t {r["t_LR"]}); '
                f'max|Pi-| {r["max_podd"]:.3f} max|A| {r["max_absA"]:.3f}; KE_end {r["KE"]:.1e}; quench move '
                f'{c["quench_move"]:.2e}')
    store[label] = dict(h=h, sigma=sig, rows=rows, summary=summarise(rows))
    OUT['Q3'] = q3
    save()


so_block(HG[1e12], HG[1e12] / (2 * math.pi), '1e+12', q3['second_order'])
so_block(HG[2e13], HG[2e13] / (2 * math.pi), '2e+13', q3['second_order'])
for H in (3e9, 1e10):
    so_block(HG[1e12], HG[H] / (2 * math.pi), f'proxy_h(1e12)_sigma({H:.0e})', q3['proxy'])

# ---------------- verdict (PROTOCOL_SYM s.5)
def pool(blocks):
    rs = [r for b in blocks for r in b['rows'] if r['kind'] in ('a', 'ap', 'b')]
    n = len(rs)
    brk = sum(1 for r in rs if r['cls'] in ('D5', 'mirror') and r['N_LR'] is not None and r['N_LR'] <= 3)
    trp = sum(1 for r in rs if r['cls'] == 'doublet')
    return dict(n=n, break_frac=brk / n, trap_frac=trp / n)


od = pool([q3['overdamped']['3e+09'], q3['overdamped']['1e+10']])
so = pool([q3['second_order']['1e+12']] + list(q3['proxy'].values()))
if od['break_frac'] >= 0.8 and so['break_frac'] >= 0.8:
    verdict = 'SYM-BREAKS'
elif od['trap_frac'] >= 0.3 and so['trap_frac'] >= 0.3:
    verdict = 'SYM-TRAPS'
else:
    verdict = 'SYM-MIXED'
q3['verdict'] = dict(overdamped_pool=od, second_order_pool=so, verdict=verdict)
OUT['Q3'] = q3
log(f'VERDICT {verdict}: overdamped pool {od}; second-order pool {so}')
log(f'controls: {len(PASS)} PASS, {len(FAIL)} FAIL {FAIL}')
VC.EN.restore_setting()
save()
log('done')
