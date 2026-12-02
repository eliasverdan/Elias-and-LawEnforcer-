"""Referee LD, Process A: the one-loop light direction and the one-loop quartic by the referee's own code paths.

vc_common is imported read-only for the engine objects only (couplings, B, C, S, the basis E of X, own_matching); its
Sub class, its gradients and its doublet_hessian are NOT used. Independent pieces:
 - Hessian bilinears G: loaded from Check VC's cache (read only, never written) and verified against fresh engine
   B.hess at random points of X (all 171 blocks enter), plus G[0,0] against c.S.H_D5;
 - the heavy scalar projection: own construction (null space of the generators on n; complement by null_space);
 - V1 in H: own Coleman-Weinberg sum from the mass matrices (scalars via G, vectors via C.mass2 directly, fermions);
 - the doublet block: exact tree part s0^2 E_d^T (c.H_D5) E_d + m_t^2, plus Richardson second differences of V1 (no
   gradients);
 - the self-consistent light direction: own loop;
 - formula (b) on X along r1 (own vacuum, tuning and fit, in m_R units) and the tree exchange checks;
 - the signed rotation (tree directions at the six points) and the RG-improved extra term kappa D1h(tau*).
Usage: py -3.11 ref_ld_A.py [stages...]  stages: dir1 dir2 dir05 fb1 fb2 ri sign   (default: all)
Output: out_ref/ref_ld_A.json; stdout to ref_ld_A_output.txt.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
os.environ.setdefault('VC_CACHE', str(_REPO / "scratch/vc_cache"))
import hashlib
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
NOTES = W.parents[1]
VCW = NOTES / 'vacuum_caveats_vc_2026-11-23' / 'working'
BVO = NOTES / 'benchmark_check_bv_2026-11-22' / 'working' / 'out'
RIO = NOTES / 'rg_improved_matching_ri_2026-11-23' / 'working' / 'out'
sys.path.insert(0, str(VCW))
t0 = time.time()
import numpy as np   # noqa: E402
from scipy.linalg import null_space   # noqa: E402
from scipy.optimize import minimize_scalar   # noqa: E402
import vc_common as VC   # noqa: E402  (read-only: engine objects only)

RC = VC.RC; B = VC.B; C = VC.C; S = VC.S; hs = RC.hs; RF = RC.RF
E = VC.E; N = VC.N; DIM = VC.DIM; DOUB = list(VC.DOUB)
CACHE = pathlib.Path(os.environ['VC_CACHE'])
K64 = 1.0 / (64 * math.pi ** 2)
n_u = np.asarray(VC.n_D5, float); nL_u = np.asarray(VC.n_L, float)
Ed = E[:, 2:]
PDN = np.zeros(N); PDN[DOUB] = 1.0
OUTD = HERE / 'out_ref'; OUTD.mkdir(exist_ok=True)
FN = OUTD / 'ref_ld_A.json'
STAGES = sys.argv[1:] or ['dir1', 'fb1', 'dir2', 'fb2', 'dir05', 'ri', 'sign']
res = dict(stages=STAGES, setup_sec=round(time.time() - t0, 1))
Dd = json.loads((W / 'out' / 'ld_dir.json').read_text(encoding='utf-8'))
Bm = {round(r['x'], 6): r for r in json.loads((W / 'out' / 'ld_bv_r1.json').read_text(encoding='utf-8'))['scales']}
BVr = {round(r['x'], 6): r for r in json.loads((BVO / 'bv_run_K1.json').read_text(encoding='utf-8'))['scales']}
RIs = {k: json.loads((RIO / f'ri_run_k{k}.json').read_text(encoding='utf-8')) for k in ('0.5', '1', '2')}


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save():
    FN.write_text(json.dumps(VC.clean(res), indent=1, default=float), encoding='utf-8')


def ang(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    return float(math.acos(min(1.0, abs(float(a @ b)) / (np.linalg.norm(a) * np.linalg.norm(b)))))


log(f'vc_common imported; N {N}, DIM {DIM}, |DOUB| {len(DOUB)}; cache {CACHE}')
Tgen = np.asarray(C.t, float)
log(f'generators {Tgen.shape}; |H.n - n_D5| {float(np.linalg.norm(np.asarray(hs.H.n, float) - n_u)):.2e}')


# ------------------------------------------------------------------ tree directions (own_matching's rdir)
def tree_dir(x):
    tau = math.log(x)
    om = RF.own_matching(VC.R, RC.RUN, t=math.log(VC.MR) + tau, below=RC.BELOW if tau < 0 else None, modes=('proj',),
                         do_dk1=False)
    return np.asarray(om['_rdir'], float), float(om['lam_h'])


# ------------------------------------------------------------------ G: load from the cache, verify against B.hess
def load_G(x, c, rng):
    h = hashlib.sha256(np.ascontiguousarray(c).tobytes() + E.tobytes()).hexdigest()[:16]
    exact = CACHE / f'G_x{float(x):g}_{h}.npy'
    cands = ([exact] if exact.exists() else []) + sorted(
        [p for p in CACHE.glob(f'G_x{float(x):g}_*.npy') if p != exact], key=lambda p: p.stat().st_mtime, reverse=True)
    Hn = np.tensordot(c, np.asarray(S.H_D5), axes=1)
    ys = [rng.normal(size=DIM) for _ in range(2)]
    ys = [3.0 * y / np.linalg.norm(y) for y in ys]
    fresh = [np.tensordot(c, np.array(B.hess(E @ y)), axes=1) for y in ys]
    for p in cands:
        G = np.load(p)
        worst = 0.0
        for y, Mf in zip(ys, fresh):
            Mg = np.tensordot(y, np.tensordot(y, G, axes=(0, 0)), axes=(0, 0))
            worst = max(worst, float(np.abs(Mg - Mf).max() / np.abs(Mf).max()))
        g00 = float(np.abs(G[0, 0] - Hn).max() / np.abs(Hn).max())
        log(f'  G candidate {p.name} (exact key: {p == exact}): random-point check {worst:.2e}; G[0,0] vs c.H_D5 {g00:.2e}')
        if worst < 1e-10 and g00 < 1e-10:
            return G, dict(file=p.name, exact=p == exact, worst=worst, g00=g00)
        del G
    raise RuntimeError(f'no verified G for x = {x}')


# ------------------------------------------------------------------ own heavy subspaces and V on X
def light_span(r):
    Tn = np.einsum('gij,j->gi', Tgen, n_u)                 # T_g n
    al = null_space(Tn.T, rcond=1e-10)                      # unbroken combinations
    Tur = np.einsum('gk,gij,j->ki', al, Tgen, r)            # unbroken generators on r
    L = np.vstack([Tn, n_u[None, :], np.asarray(r, float)[None, :], Tur]).T
    U, sv, _ = np.linalg.svd(L, full_matrices=False)
    UL = U[:, sv > 1e-9 * sv.max()]
    return UL, al.shape[1]


class XPot:
    def __init__(self, x, s0, mt2, G, tau_c=None, mu2=None):
        """fields in m_R units; scalar quartic couplings from G (built at x); gauge and Yukawa couplings at tau_c
        (default ln x); mu^2 (default x^2)."""
        self.x = float(x); self.s0 = float(s0); self.mt2 = float(mt2); self.G = G
        tc = math.log(x) if tau_c is None else tau_c
        c, g, fam = RC.couplings(tc)
        self.g = g; self.fam = fam
        self.gg = {0: g['4'], 1: g['L'], 2: g['R']}
        self.mu2 = self.x ** 2 if mu2 is None else mu2
        self.Ya = [np.array([sum(cpf[k] * S.M.ys[k](E[:, a]) for k in S.names) for a in range(DIM)]) for cpf in fam]
        wv, Uv = np.linalg.eigh(C.mass2(n_u, self.gg)); kv = wv > 1e-8 * wv.max(); self.Qv = Uv[:, kv]
        self.gaps = dict(v=(float(wv[kv].min()), float(np.abs(wv[~kv]).max()) if (~kv).any() else 0.0))
        self.Qf = []
        for i, Ya in enumerate(self.Ya):
            F = Ya[0]                                          # E[:, 0] = n
            wf, Uf = np.linalg.eigh(F @ F.conj().T)
            kf = wf > 1e-8 * max(wf.max(), 1e-300)
            self.Qf.append(Uf[:, kf])
            self.gaps[f'f{i}'] = (float(wf[kf].min()) if kf.any() else None,
                                  float(np.abs(wf[~kf]).max()) if (~kf).any() else 0.0)
        self.nv = self.Qv.shape[1]; self.nf = [q.shape[1] for q in self.Qf]
        self.Hn_dd = Ed.T @ np.tensordot(RC.couplings(math.log(x))[0], np.asarray(S.H_D5), axes=1) @ Ed

    def set_dir(self, r):
        UL, nun = light_span(r)
        self.Qs = null_space(UL.T)
        self.nlight = UL.shape[1]; self.nunbroken = nun

    def Mq(self, y):
        nz = np.flatnonzero(y)
        M = np.zeros((N, N))
        for i in nz:
            for j in nz:
                M += (y[i] * y[j]) * self.G[i, j]
        return M

    def V0(self, y):
        phi = E @ y
        return float(phi @ self.Mq(y) @ phi) / 12.0 + 0.5 * self.mt2 * float(y[2:] @ y[2:])

    def V1(self, y):
        phi = E @ y
        Ms = self.Mq(y); Ms[np.diag_indices(N)] += self.mt2 * PDN
        ms = np.linalg.eigvalsh(self.Qs.T @ Ms @ self.Qs)
        Mv = C.mass2(phi, self.gg)
        mv = np.linalg.eigvalsh(self.Qv.T @ Mv @ self.Qv)
        tot = self.cw(ms, 1.5, 1.0) + self.cw(mv, 5.0 / 6.0, 3.0)
        for Ya, Q in zip(self.Ya, self.Qf):
            MF = np.tensordot(y, Ya, axes=(0, 0))
            A = Q.conj().T @ (MF @ MF.conj().T) @ Q
            tot += self.cw(np.linalg.eigvalsh(0.5 * (A + A.conj().T)), 1.5, -2.0)
        return tot

    def cw(self, m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-30]
        return mult * K64 * float(np.sum(m2 * m2 * (np.log(np.abs(m2) / self.mu2) - cst)))

    def V(self, y):
        return self.V0(y) + self.V1(y)

    def yfv(self):
        y = np.zeros(DIM); y[0] = self.s0
        return y

    def D1(self, h=2e-3):
        """doublet block of V1's Hessian at s0 n: Richardson second differences (steps h and 2h) of V1."""
        y0 = self.yfv(); f0 = self.V1(y0)
        nd = DIM - 2
        Dm = np.zeros((nd, nd))

        def e(a):
            v = np.zeros(DIM); v[2 + a] = 1.0
            return v
        for a in range(nd):
            ea = e(a)
            sd = [(self.V1(y0 + q * ea) - 2 * f0 + self.V1(y0 - q * ea)) / (q * q) for q in (h, 2 * h)]
            Dm[a, a] = (4 * sd[0] - sd[1]) / 3
            for b in range(a + 1, nd):
                eb = e(b)
                sd = []
                for q in (h, 2 * h):
                    pp = self.V1(y0 + q * (ea + eb)); mm = self.V1(y0 - q * (ea + eb))
                    pm = self.V1(y0 + q * (ea - eb)); mp = self.V1(y0 - q * (ea - eb))
                    sd.append((pp + mm - pm - mp) / (4 * q * q))
                Dm[a, b] = Dm[b, a] = (4 * sd[0] - sd[1]) / 3
        return Dm

    def D0(self):
        return self.s0 ** 2 * self.Hn_dd + self.mt2 * np.eye(DIM - 2)


def lowest_mult(D, yt, m=4):
    w, U = np.linalg.eigh(D)
    P = U[:, :m]
    v = P @ (P.T @ yt); wt = float(v @ v)
    return w, U, v / math.sqrt(wt), wt


def own_direction(X, r_tree, tol=1e-8, maxr=6, tag=''):
    yt = (E.T @ r_tree)[2:]; yt = yt / np.linalg.norm(yt)
    cur = r_tree.copy(); rounds = []; first = None; D0 = X.D0()
    for it in range(maxr):
        X.set_dir(cur)
        t1 = time.time()
        D1 = X.D1()
        D = D0 + D1
        w, U, v, wt = lowest_mult(D, yt)
        new = Ed @ v
        if float(new @ r_tree) < 0:
            new = -new
        ch = float(np.linalg.norm(new - cur))
        rounds.append(dict(round=it + 1, levels=w[:8].tolist(), weight=wt, change=ch, nlight=X.nlight, sec=time.time() - t1))
        log(f'  {tag} round {it + 1}: levels {w[0]:+.8e} .. {w[3]:+.8e} | next {w[4]:+.6e}; r weight {wt:.8f}; change {ch:.2e}; '
            f'light span {X.nlight} (unbroken {X.nunbroken}); D1 in {time.time() - t1:.0f} s')
        if first is None:
            first = new.copy()
        cur = new
        if ch < tol:
            break
    X.set_dir(cur)
    D = D0 + X.D1()
    w, U = np.linalg.eigh(D)
    y1 = (E.T @ cur)[2:]
    out = dict(rounds=rounds, r1=cur, levels=w[:16].tolist(), resid=float(np.linalg.norm(D @ y1 - float(y1 @ D @ y1) * y1)),
               rayleigh=float(y1 @ D @ y1), angle_tree=ang(cur, r_tree), angle_first=ang(cur, first), first=first,
               spread=float(w[3] - w[0]), gap=float(w[4] - w[3]), D=D, D1=D - D0)
    return out


# ------------------------------------------------------------------ formula (b) on X along a direction (m_R units)
TS = np.array([0.01, 0.015, 0.02, 0.025, 0.03, 0.035])


def plane_fns(X, r):
    yd = (E.T @ r)[2:]

    def Vp(s, h):
        y = np.zeros(DIM); y[0] = s; y[2:] = h * yd
        return X.V(y)

    def d2h(s, dh):
        f0 = Vp(s, 0.0)
        sd = [(Vp(s, q) - 2 * f0 + Vp(s, -q)) / (q * q) for q in (dh, 2 * dh)]
        return (4 * sd[0] - sd[1]) / 3
    return Vp, d2h


def vac_tune_fb(X, r, s_guess):
    X.set_dir(r)
    Vp, d2h = plane_fns(X, r)
    s0 = s_guess
    hist = []
    for it in range(12):
        rr = minimize_scalar(lambda s: Vp(s, 0.0), bracket=(0.98 * s0, s0, 1.02 * s0), method='brent', tol=1e-12)
        s0 = float(rr.x)
        d2 = d2h(s0, 1e-3 * s0)
        hist.append(dict(it=it, s0=s0, mt2=X.mt2, d2=d2))
        if abs(d2) < 1e-11 * s0 * s0:
            break
        X.mt2 -= d2
    x0 = s0 * s0; dx = 2e-3 * x0
    Vx = lambda q: Vp(math.sqrt(q), 0.0)
    Bf = 0.5 * (Vx(x0 + dx) - 2 * Vx(x0) + Vx(x0 - dx)) / (dx * dx)
    m2 = lambda q: d2h(math.sqrt(q), 1e-3 * s0)
    Kf = 0.5 * (m2(x0 + dx) - m2(x0 - dx)) / (2 * dx)
    ts = TS * s0
    f0 = Vp(s0, 0.0)
    yy = np.array([Vp(s0, t) - f0 for t in ts])
    Xm = np.vstack([ts ** 2, ts ** 4, ts ** 6]).T
    co, *_ = np.linalg.lstsq(Xm, yy, rcond=None)
    return dict(s0=s0, mt2=X.mt2, B=Bf, K=Kf, Lam=float(co[1]), a2=float(co[0]),
                two_field_b=4 * (float(co[1]) - Kf * Kf / (4 * Bf)), hist=hist)


# ------------------------------------------------------------------ tree exchange checks
def exchange_checks(x, c, r1, lam_h, G):
    Z = np.zeros((N, N))
    out = {}
    for lab, lh in (('lam_h_record', lam_h), ('zero', 0.0), ('plus_0.3', 0.3), ('rayleigh', None)):
        lv = float(r1 @ np.tensordot(c, np.asarray(S.H_D5), axes=1) @ r1) if lh is None else lh
        dl, mn, chk = RC.G.tree_multifield_E(hs, c, r1, lv, Z)
        out[lab] = dict(lam_h=lv, dl_mf=float(dl), heavy_min=float(mn))
    y1 = E.T @ r1
    Mx = np.tensordot(y1, G[0], axes=(0, 0))          # sum_b y1_b G[0, b] = polarisation (n, r1)
    J = 2.0 * Mx @ r1
    Hn = np.tensordot(c, np.asarray(S.H_D5), axes=1)
    out['J_norm'] = float(np.linalg.norm(J)); out['J_doublet_norm'] = float(np.linalg.norm(J[DOUB]))
    out['J_n'] = float(J @ n_u); out['J_nL'] = float(J @ nL_u)
    out['H_nL_nL'] = float(nL_u @ Hn @ nL_u); out['H_n_nL'] = float(n_u @ Hn @ nL_u)
    out['|H nL - (nL.H.nL) nL|'] = float(np.linalg.norm(Hn @ nL_u - out['H_nL_nL'] * nL_u))
    out['nL_exchange'] = -0.5 * out['J_nL'] ** 2 / out['H_nL_nL']
    # J outside X after removing n: the part the X valley cannot see
    Jp = J - (J @ n_u) * n_u - (J @ nL_u) * nL_u
    out['J_outside_X_norm'] = float(np.linalg.norm(Jp - Ed @ (Ed.T @ Jp)))
    return out


rng = np.random.default_rng(20261123)
need_tree = {}
pts = {'bv0.5': 0.5, 'bv1': 1.0, 'bv2': 2.0}
for k in ('0.5', '1', '2'):
    pts[f'ri{k}'] = math.exp(RIs[k]['two']['tau_vac'])
trees = {}
if any(s in STAGES for s in ('dir1', 'dir2', 'dir05', 'fb1', 'fb2', 'ri', 'sign')):
    for key, x in pts.items():
        t1 = time.time()
        trees[key] = tree_dir(x)
        log(f'tree direction at {key} (x {x:.6f}): lam_h {trees[key][1]:+.6e}; angle to LD r1 '
            f'{ang(trees[key][0], Dd["bv" if key.startswith("bv") else "ri"][key[2:]]["r1"]):.6f} ({time.time() - t1:.0f} s)')
    res['trees'] = {k: dict(r=v[0], lam_h=v[1]) for k, v in trees.items()}
    save()


def bv_point(xs, stage_dir, stage_fb):
    x = float(xs)
    key = f'{x:g}'
    one = BVr[round(x, 6)]['one']
    s0, mt2 = one['s0'] * x, one['mt2'] * x * x
    c = np.asarray(RC.couplings(math.log(x))[0], float)
    G, gi = load_G(x, c, rng)
    ent = dict(G=gi, s0=s0, mt2=mt2)
    r_tree, lam_h = trees[f'bv{key}']
    r1_ld = np.asarray(Dd['bv'][key]['r1'], float)
    if stage_dir:
        X = XPot(x, s0, mt2, G)
        log(f'BV x = {key}: s0 {s0:.8f} mt2 {mt2:+.8f}; heavy vectors {X.nv}, heavy fermions {X.nf}; (smallest kept, '
            f'largest dropped) {X.gaps}')
        d = own_direction(X, r_tree, tag=f'x={key}')
        first = d['rounds'][0]
        ld = Dd['bv'][key]['direction']
        ent['dir'] = dict(rounds=d['rounds'], levels=d['levels'], resid=d['resid'], rayleigh=d['rayleigh'],
                          angle_tree=d['angle_tree'], angle_first=d['angle_first'], spread=d['spread'], gap=d['gap'],
                          angle_to_LD_r1=ang(d['r1'], r1_ld), angle_first_to_LD_first=None,
                          LD=dict(levels=ld['levels'][:8], first_level=ld['first_round']['level'],
                                  first_weight=ld['first_round']['tree_weight'], angle_tree=ld['angle_tree'],
                                  angle_first=ld['angle_first']), r1=d['r1'])
        log(f'  x={key}: own r1 vs LD r1 {ent["dir"]["angle_to_LD_r1"]:.2e} rad; angle to r_tree {d["angle_tree"]:.6f} (LD '
            f'{ld["angle_tree"]:.6f}); projection on r1 vs on r: {d["angle_first"]:.2e} (LD {ld["angle_first"]:.2e}); first-round '
            f'level {first["levels"][0]:+.7e} (LD {ld["first_round"]["level"]:+.7e}), weight {first["weight"]:.7f} (LD '
            f'{ld["first_round"]["tree_weight"]:.7f}); final levels {d["levels"][0]:+.8e} next {d["levels"][4]:+.6e} (LD '
            f'{ld["levels"][0]:+.8e}, {ld["levels"][4]:+.6e}); resid {d["resid"]:.1e}; spread/gap {d["spread"] / d["gap"]:.1e}')
        # LD's own r1 in the referee's D (projection on LD's r1)
        X.set_dir(r1_ld)
        Dl = X.D0() + X.D1()
        y1 = (E.T @ r1_ld)[2:]
        w, U = np.linalg.eigh(Dl)
        ent['LD_r1_in_own_D'] = dict(rayleigh=float(y1 @ Dl @ y1), lowest=float(w[0]),
                                     resid=float(np.linalg.norm(Dl @ y1 - float(y1 @ Dl @ y1) * y1)),
                                     weight_in_lowest4=float(np.sum((U[:, :4].T @ y1) ** 2)))
        log(f'  LD r1 in the referee D: Rayleigh {ent["LD_r1_in_own_D"]["rayleigh"]:+.8e} vs lowest {w[0]:+.8e}; residual '
            f'{ent["LD_r1_in_own_D"]["resid"]:.1e}; weight in the lowest four {ent["LD_r1_in_own_D"]["weight_in_lowest4"]:.12f}')
        res[f'bv{key}'] = ent
        save()
        del X
    if stage_fb:
        out = {}
        for lab, rv, sg, mg in (('r1', r1_ld, Bm[round(x, 6)]['one_mR_units']['s0'], Bm[round(x, 6)]['one_mR_units']['mt2']),
                                ('rdir', r_tree, s0, mt2)):
            X = XPot(x, s0, mg, G)
            t1 = time.time()
            fb = vac_tune_fb(X, rv, sg)
            out[lab] = fb
            log(f'  formula (b) on X along {lab} at x = {key}: s0 {fb["s0"]:.10f} m_t^2 {fb["mt2"]:+.10f} ({len(fb["hist"])} it); B '
                f'{fb["B"]:.8e} K {fb["K"]:.8e} Lam {fb["Lam"]:.8e} -> two_field_b {fb["two_field_b"]:+.9f}  ({time.time() - t1:.0f} s)')
            del X
        ld1 = Bm[round(x, 6)]['one']; bv1 = BVr[round(x, 6)]['one']
        log(f'  LD plane (r1): s0 {Bm[round(x, 6)]["one_mR_units"]["s0"]:.10f} m_t^2 {Bm[round(x, 6)]["one_mR_units"]["mt2"]:+.10f} '
            f'B {ld1["B_eff"]:.8e} K {ld1["K_eff"]:.8e} Lam {ld1["Lam_eff"]:.8e} two_field_b {ld1["two_field_b"]:+.9f}; BV (rdir): '
            f'B {bv1["B_eff"]:.8e} K {bv1["K_eff"]:.8e} Lam {bv1["Lam_eff"]:.8e} two_field_b {bv1["two_field_b"]:+.9f}')
        ex = exchange_checks(x, c, r1_ld, lam_h, G)
        out['exchange'] = ex
        lam_own = out['r1']['two_field_b'] + ex['lam_h_record']['dl_mf']
        out['lambda_own'] = lam_own
        log(f'  tree exchange along r1: dl_mf {ex["lam_h_record"]["dl_mf"]:+.9e} (lam_h {lam_h:+.4e}); lam_h = 0: '
            f'{ex["zero"]["dl_mf"]:+.9e}; lam_h = 0.3: {ex["plus_0.3"]["dl_mf"]:+.9e}; Rayleigh {ex["rayleigh"]["lam_h"]:+.4e}: '
            f'{ex["rayleigh"]["dl_mf"]:+.9e}; |J| {ex["J_norm"]:.4e}, |J_doublet| {ex["J_doublet_norm"]:.2e}, J.n {ex["J_n"]:+.4e}, '
            f'J.nL {ex["J_nL"]:+.4e}, H(nL,nL) {ex["H_nL_nL"]:+.4e}, H(n,nL) {ex["H_n_nL"]:+.2e}, |H nL - .. nL| '
            f'{ex["|H nL - (nL.H.nL) nL|"]:.2e}; nL exchange {ex["nL_exchange"]:+.4e}; |J outside X| {ex["J_outside_X_norm"]:.2e}')
        log(f'  one-loop lambda along r1 (referee): {lam_own:+.9f} (LD {ld1["lam"]:+.9f}; difference {lam_own - ld1["lam"]:+.2e})')
        res.setdefault(f'bv{key}', dict(G=gi))['fb'] = out
        save()
    del G


if 'dir1' in STAGES or 'fb1' in STAGES:
    bv_point(1.0, 'dir1' in STAGES, 'fb1' in STAGES)
if 'dir2' in STAGES or 'fb2' in STAGES:
    bv_point(2.0, 'dir2' in STAGES, 'fb2' in STAGES)
if 'dir05' in STAGES:
    bv_point(0.5, True, False)

# ------------------------------------------------------------------ Part R: the neglected RG-improved term
if 'ri' in STAGES:
    rio = {}
    xc = math.exp(RIs['1']['two']['tau_vac'])                 # the cached scale nearest tau* (0.8149)
    cc = np.asarray(RC.couplings(math.log(xc))[0], float)
    Gc, gic = load_G(xc, cc, rng)
    for k in ('0.5', '2'):
        two = RIs[k]['two']
        kap = Dd['ri'][k]['kappa']
        ts = kap['tau_star']; xs = math.exp(ts)
        r1 = np.asarray(Dd['ri'][k]['r1'], float)
        # D1h at tau*: couplings g, fam at tau*, mu = x* m_R; the scalar quartic from G at xc (approximation, |tau*-tau_c|
        # = {0.012, 0.041}); and at tau_c exactly, for the sensitivity
        Xs = XPot(xc, two['s0'], two['mt2'], Gc, tau_c=ts, mu2=xs * xs); Xs.set_dir(r1)
        D1s = Xs.D1(); del Xs
        Xc = XPot(xc, two['s0'], two['mt2'], Gc); Xc.set_dir(r1)
        D1c = Xc.D1(); del Xc
        rio[k] = dict(kappa=kap['kappa'], tau_star=ts, x_star=xs, D1s=D1s, D1c=D1c)
        log(f'RI k = {k}: D1h at tau* = {ts:+.4f} (x* {xs:.4f}) done; |D1h(tau*) - D1h(tau_c)| {np.abs(D1s - D1c).max():.2e}')
    del Gc
    for k in ('0.5', '2'):
        two = RIs[k]['two']
        x = math.exp(two['tau_vac'])
        c = np.asarray(RC.couplings(math.log(x))[0], float)
        G, gi = load_G(x, c, rng)
        X = XPot(x, two['s0'], two['mt2'], G)
        r1 = np.asarray(Dd['ri'][k]['r1'], float)
        r_al = trees[f'ri{k}'][0]
        X.set_dir(r1)
        Dv = X.D0() + X.D1()
        del X, G
        yt = (E.T @ r_al)[2:]; yt = yt / np.linalg.norm(yt)
        w0, U0, v0, wt0 = lowest_mult(Dv, yt)
        r1_own = Ed @ v0
        e = rio[k]
        out = dict(G=gi, angle_own_r1_to_LD=ang(r1_own, r1), levels=w0[:8].tolist(), angle_to_aligned=ang(r1_own, r_al))
        for lab, D1h in (('tau_star', e['D1s']), ('tau_c', e['D1c'])):
            Dk = Dv + e['kappa'] * D1h
            w1, U1, v1, wt1 = lowest_mult(Dk, yt)
            rk = Ed @ v1
            if float(rk @ r1_own) < 0:
                rk = -rk
            # the extra rotation, and its component along the LD rotation (r1 - r_al)
            dvec = rk - r1_own
            tdir = r1_own - (r1_own @ r_al) * r_al; tdir /= np.linalg.norm(tdir)
            out[lab] = dict(angle_extra=ang(rk, r1_own), along_LD_rotation=float(dvec @ tdir),
                            angle_to_aligned=ang(rk, r_al), level_shift=float(w1[0] - w0[0]),
                            offdiag_kD1h=float(np.linalg.norm((e['kappa'] * D1h) @ v0 - float(v0 @ (e['kappa'] * D1h) @ v0) * v0)))
        rio[k].update(out)
        ldk = json.loads((W / 'out' / f'ld_ri_k{k}.json').read_text(encoding='utf-8'))
        dM = ldk['F']['Mh'] - ldk['referee_F']['Mh']
        th = Dd['ri'][k]['angle_to_aligned']
        for lab in ('tau_star', 'tau_c'):
            q = out[lab]
            q['dMh_linear_estimate'] = dM * q['along_LD_rotation'] / th
        log(f'RI k = {k}: own r1 vs LD {out["angle_own_r1_to_LD"]:.2e}; angle to aligned {out["angle_to_aligned"]:.6f}; kappa '
            f'{e["kappa"]:+.4f}: extra rotation {out["tau_star"]["angle_extra"]:.4e} rad (along the LD rotation '
            f'{out["tau_star"]["along_LD_rotation"]:+.4e}; with D1h at tau_c {out["tau_c"]["angle_extra"]:.4e}, '
            f'{out["tau_c"]["along_LD_rotation"]:+.4e}); |offdiag of kappa D1h| {out["tau_star"]["offdiag_kD1h"]:.3e}; level '
            f'shift {out["tau_star"]["level_shift"]:+.3e}; linear M_h estimate {out["tau_star"]["dMh_linear_estimate"]:+.3f} GeV '
            f'(LD shift {dM:+.3f} GeV for {th:.4f} rad)')
        for kk in ('D1s', 'D1c'):
            rio[k].pop(kk, None)
    res['ri'] = rio
    save()

# ------------------------------------------------------------------ signed rotation and the running tree direction
if 'sign' in STAGES:
    keys = ['ri0.5', 'bv0.5', 'ri1', 'bv1', 'ri2', 'bv2']
    xs = {k: pts[k] for k in keys}
    r = {k: trees[k][0] for k in keys}
    r1 = {k: np.asarray(Dd['bv' if k.startswith('bv') else 'ri'][k[2:]]['r1'], float) for k in keys}
    u = {}
    for k in keys:
        d = r1[k] - (r1[k] @ r[k]) * r[k]
        u[k] = d / np.linalg.norm(d)
    lines = []
    lines.append('point     x       ln x    angle(r1,r)  angle(r,r_bv1)  angle(r1,r1_bv1)')
    for k in keys:
        lines.append(f'{k:7s} {xs[k]:.4f} {math.log(xs[k]):+.4f}   {ang(r1[k], r[k]):.5f}      {ang(r[k], r["bv1"]):.5f}        '
                     f'{ang(r1[k], r1["bv1"]):.5f}')
    lines.append('u_i . u_j (unit rotation directions r1 - r, orthogonalised to r):')
    for a in keys:
        lines.append(f'  {a:7s} ' + ' '.join(f'{float(u[a] @ u[b]):+.3f}' for b in keys))
    # running tangent from the tree directions, and the decomposition of each rotation
    tg = r['bv2'] - r['bv0.5']; tg = tg / np.linalg.norm(tg)
    lines.append('rotation r1 - r along the tree running direction t = (r(2) - r(0.5))/|.| and perpendicular to it:')
    sig = {}
    for k in keys:
        d = r1[k] - r[k]
        par = float(d @ tg); perp = float(np.linalg.norm(d - par * tg))
        sig[k] = dict(par=par, perp=perp)
        lines.append(f'  {k:7s} ln x {math.log(xs[k]):+.4f}: along t {par:+.5f}, perpendicular {perp:.5f}')
    # linear fit of the signed component against ln x
    lx = np.array([math.log(xs[k]) for k in keys]); pv = np.array([sig[k]['par'] for k in keys])
    co = np.polyfit(lx, pv, 1)
    lines.append(f'  fit along t: {co[0]:+.5f} ln x {co[1]:+.5f}; zero at x = {math.exp(-co[1] / co[0]):.3f}; residuals '
                 + ' '.join(f'{v:+.4f}' for v in pv - np.polyval(co, lx)))
    for ln_ in lines:
        log(ln_)
    res['sign'] = dict(lines=lines, decomposition=sig, fit=co.tolist())
    save()

res['sec'] = round(time.time() - t0, 1)
save()
VC.EN.restore_setting()
log('done')
