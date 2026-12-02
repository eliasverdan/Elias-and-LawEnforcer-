"""Referee LD, Process C: two of the stated limits, sized with the referee's own code (vc_common imported read-only for
the engine objects; G for x = 4 is built here in memory and not written anywhere).
 C1  The r1 found at the one-loop vacuum is used for the two-loop extraction: the one-loop light direction at the
     two-loop (a) vacuum and tuning of out/ld_bv_r1.json (x = 0.5, 1, 2), against the r1 used.
 C2  x = 4 is not redone: the tree direction at 4 m_R, the one-loop light direction r1(4) at Check BV's one-loop vacuum
     and tuning there (bv_run_K1.json x = 4), and Check BV's one-loop matching at x = 4 along r1(4) (CB's PlanePotential,
     BV's one_loop, dl_mf along r1(4)); control: the same along own_matching's rdir reproduces BV's 127.30 GeV.
Usage: py -3.11 ref_ld_C.py [C1] [C2]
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
sys.path.insert(0, str(VCW))
t0 = time.time()
import numpy as np   # noqa: E402
from scipy.linalg import null_space   # noqa: E402
import vc_common as VC   # noqa: E402  (read-only)

RC = VC.RC; B = VC.B; C = VC.C; S = VC.S; hs = RC.hs; RF = RC.RF; BL = RC.BL; CBL = RC.CBL
E = VC.E; N = VC.N; DIM = VC.DIM; DOUB = list(VC.DOUB)
CACHE = pathlib.Path(os.environ['VC_CACHE'])
K64 = 1.0 / (64 * math.pi ** 2)
n_u = np.asarray(VC.n_D5, float)
Ed = E[:, 2:]
PDN = np.zeros(N); PDN[DOUB] = 1.0
Tgen = np.asarray(C.t, float)
OUTD = HERE / 'out_ref'; OUTD.mkdir(exist_ok=True)
STAGES = sys.argv[1:] or ['C1', 'C2']
FN = OUTD / ('ref_ld_C_' + '_'.join(STAGES) + '.json')
res = dict(stages=STAGES)
Dd = json.loads((W / 'out' / 'ld_dir.json').read_text(encoding='utf-8'))
Bm = {round(r['x'], 6): r for r in json.loads((W / 'out' / 'ld_bv_r1.json').read_text(encoding='utf-8'))['scales']}
BVr = {round(r['x'], 6): r for r in json.loads((BVO / 'bv_run_K1.json').read_text(encoding='utf-8'))['scales']}


def log(m):
    print(f'[{time.time() - t0:6.0f} s] {m}', flush=True)


def save():
    FN.write_text(json.dumps(VC.clean(res), indent=1, default=float), encoding='utf-8')


def chord(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    a = a / np.linalg.norm(a); b = b / np.linalg.norm(b)
    if a @ b < 0:
        b = -b
    return 2 * math.asin(min(1.0, float(np.linalg.norm(a - b)) / 2))


def tree_dir(x):
    tau = math.log(x)
    om = RF.own_matching(VC.R, RC.RUN, t=math.log(VC.MR) + tau, below=RC.BELOW if tau < 0 else None, modes=('proj',),
                         do_dk1=False)
    return np.asarray(om['_rdir'], float), om


def load_G(x, c):
    h = hashlib.sha256(np.ascontiguousarray(c).tobytes() + E.tobytes()).hexdigest()[:16]
    p = CACHE / f'G_x{float(x):g}_{h}.npy'
    if not p.exists():
        raise RuntimeError(f'no exact cache key for x = {x}')
    return np.load(p), p.name


def build_G(c):
    """G_ab = c . B.hess by polarisation on X's basis (memory only)."""
    G = np.zeros((DIM, DIM, N, N))
    dg = []
    for a in range(DIM):
        dg.append(np.tensordot(c, np.array(B.hess(E[:, a])), axes=1)); G[a, a] = dg[a]
    for a in range(DIM):
        for b in range(a + 1, DIM):
            g = 0.5 * (np.tensordot(c, np.array(B.hess(E[:, a] + E[:, b])), axes=1) - dg[a] - dg[b])
            G[a, b] = g; G[b, a] = g
        log(f'    build_G row {a}')
    return 0.5 * (G + G.transpose(0, 1, 3, 2))


def light_span(r):
    Tn = np.einsum('gij,j->gi', Tgen, n_u)
    al = null_space(Tn.T, rcond=1e-10)
    Tur = np.einsum('gk,gij,j->ki', al, Tgen, r)
    L = np.vstack([Tn, n_u[None, :], np.asarray(r, float)[None, :], Tur]).T
    U, sv, _ = np.linalg.svd(L, full_matrices=False)
    return U[:, sv > 1e-9 * sv.max()]


class XPot:
    def __init__(self, x, s0, mt2, G):
        self.x = float(x); self.s0 = float(s0); self.mt2 = float(mt2); self.G = G
        c, g, fam = RC.couplings(math.log(x))
        self.c = np.asarray(c, float); self.gg = {0: g['4'], 1: g['L'], 2: g['R']}; self.mu2 = self.x ** 2
        self.Ya = [np.array([sum(cpf[k] * S.M.ys[k](E[:, a]) for k in S.names) for a in range(DIM)]) for cpf in fam]
        wv, Uv = np.linalg.eigh(C.mass2(n_u, self.gg)); self.Qv = Uv[:, wv > 1e-8 * wv.max()]
        self.Qf = []
        for Ya in self.Ya:
            wf, Uf = np.linalg.eigh(Ya[0] @ Ya[0].conj().T)
            self.Qf.append(Uf[:, wf > 1e-8 * max(wf.max(), 1e-300)])
        self.Hn_dd = Ed.T @ np.tensordot(self.c, np.asarray(S.H_D5), axes=1) @ Ed

    def set_dir(self, r):
        self.Qs = null_space(light_span(r).T)

    def Mq(self, y):
        nz = np.flatnonzero(y)
        M = np.zeros((N, N))
        for i in nz:
            for j in nz:
                M += (y[i] * y[j]) * self.G[i, j]
        return M

    def cw(self, m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-30]
        return mult * K64 * float(np.sum(m2 * m2 * (np.log(np.abs(m2) / self.mu2) - cst)))

    def V1(self, y):
        phi = E @ y
        Ms = self.Mq(y); Ms[np.diag_indices(N)] += self.mt2 * PDN
        tot = self.cw(np.linalg.eigvalsh(self.Qs.T @ Ms @ self.Qs), 1.5, 1.0)
        tot += self.cw(np.linalg.eigvalsh(self.Qv.T @ C.mass2(phi, self.gg) @ self.Qv), 5.0 / 6.0, 3.0)
        for Ya, Q in zip(self.Ya, self.Qf):
            MF = np.tensordot(y, Ya, axes=(0, 0))
            A = Q.conj().T @ (MF @ MF.conj().T) @ Q
            tot += self.cw(np.linalg.eigvalsh(0.5 * (A + A.conj().T)), 1.5, -2.0)
        return tot

    def D1(self, h=2e-3):
        y0 = np.zeros(DIM); y0[0] = self.s0; f0 = self.V1(y0); nd = DIM - 2
        Dm = np.zeros((nd, nd))
        for a in range(nd):
            ea = np.zeros(DIM); ea[2 + a] = 1.0
            sd = [(self.V1(y0 + q * ea) - 2 * f0 + self.V1(y0 - q * ea)) / (q * q) for q in (h, 2 * h)]
            Dm[a, a] = (4 * sd[0] - sd[1]) / 3
            for b in range(a + 1, nd):
                eb = np.zeros(DIM); eb[2 + b] = 1.0
                sd = []
                for q in (h, 2 * h):
                    sd.append((self.V1(y0 + q * (ea + eb)) + self.V1(y0 - q * (ea + eb)) - self.V1(y0 + q * (ea - eb))
                               - self.V1(y0 - q * (ea - eb))) / (4 * q * q))
                Dm[a, b] = Dm[b, a] = (4 * sd[0] - sd[1]) / 3
        return Dm

    def D(self):
        return self.s0 ** 2 * self.Hn_dd + self.mt2 * np.eye(DIM - 2) + self.D1()


def direction(X, r_tree, start, rounds=3):
    yt = (E.T @ r_tree)[2:]; yt = yt / np.linalg.norm(yt)
    cur = np.asarray(start, float).copy(); hist = []
    for it in range(rounds):
        X.set_dir(cur)
        D = X.D()
        w, U = np.linalg.eigh(D)
        P = U[:, :4]; v = P @ (P.T @ yt); wt = float(v @ v); v /= math.sqrt(wt)
        new = Ed @ v
        if new @ r_tree < 0:
            new = -new
        ch = chord(new, cur); hist.append(dict(levels=w[:8].tolist(), weight=wt, change=ch)); cur = new
        log(f'    round {it + 1}: lowest {w[0]:+.6e} (x4 spread {w[3] - w[0]:.1e}), next {w[4]:+.5e}; r weight {wt:.6f}; change {ch:.2e}')
        if ch < 1e-8:
            break
    return cur, hist


if 'C1' in STAGES:
    out = {}
    for x in (1.0, 2.0, 0.5):
        key = f'{x:g}'
        r_tree, _ = tree_dir(x)
        c = np.asarray(RC.couplings(math.log(x))[0], float)
        G, gname = load_G(x, c)
        tw = Bm[round(x, 6)]['two']
        s2, m2 = tw['s0'] * x, tw['mt2'] * x * x
        r1 = np.asarray(Dd['bv'][key]['r1'], float)
        log(f'C1 x = {key}: two-loop (a) vacuum s0 {s2:.6f} m_R (one loop {Bm[round(x, 6)]["one_mR_units"]["s0"]:.6f}), m_t^2 '
            f'{m2:+.6f} (one loop {Bm[round(x, 6)]["one_mR_units"]["mt2"]:+.6f}); G {gname}')
        X = XPot(x, s2, m2, G)
        r1b, hist = direction(X, r_tree, r1, rounds=2)
        out[key] = dict(s0_two=s2, mt2_two=m2, angle_to_r1=chord(r1b, r1), angle_to_tree=chord(r1b, r_tree),
                        angle_r1_tree=chord(r1, r_tree), hist=hist, r1_two=r1b)
        log(f'  C1 x = {key}: one-loop direction at the two-loop vacuum is {out[key]["angle_to_r1"]:.3e} rad from the r1 used '
            f'(its angle to r_tree {out[key]["angle_to_tree"]:.5f}, r1 {out[key]["angle_r1_tree"]:.5f})')
        del X, G
        res['C1'] = out
        save()

if 'C2' in STAGES:
    x = 4.0
    r4, om = tree_dir(x)
    r1_2 = np.asarray(Dd['bv']['2']['r1'], float)
    one = BVr[4.0]['one']
    s0, mt2 = one['s0'] * x, one['mt2'] * x * x
    rt2, _ = tree_dir(2.0)
    log(f'C2: r(4) vs r(2) {chord(r4, rt2):.4f} rad; r(4) vs r1(2) {chord(r4, r1_2):.4f} rad; BV x = 4 one loop: s0 {s0:.6f} '
        f'm_R, m_t^2 {mt2:+.6f}, lambda {one["lam"]:+.6f}, M_h {one["Mh"]:.4f}')
    res['C2'] = dict(r4_vs_r2=chord(r4, rt2), r4_vs_r1_2=chord(r4, r1_2), bv=dict(s0=s0, mt2=mt2, lam=one['lam'], Mh=one['Mh']))
    save()
    c = np.asarray(RC.couplings(math.log(x))[0], float)
    t1 = time.time()
    G = build_G(c)
    log(f'  G at x = 4 built in memory ({time.time() - t1:.0f} s); check G[0,0] vs c.H_D5 '
        f'{float(np.abs(G[0, 0] - np.tensordot(c, np.asarray(S.H_D5), axes=1)).max()):.1e}')
    X = XPot(x, s0, mt2, G)
    r14, hist = direction(X, r4, r4, rounds=4)
    del X, G
    res['C2'].update(r1_4=r14, angle_r1_4_tree=chord(r14, r4), angle_r1_4_r1_2=chord(r14, r1_2), hist=hist)
    log(f'  r1(4): {chord(r14, r4):.4f} rad from r(4); {chord(r14, r1_2):.4f} rad from r1(2)')
    save()
    mu = om['mu']; g = om['_g']; fam = om['_fam']; cc = np.asarray(om['_c'], float)
    ab = RF.own_AB(RC.R, cc, g, fam)
    vext = math.exp(-(ab['lam'] + ab['A']) / (2 * ab['B']) - 0.25)
    Z = np.zeros((N, N))
    for lab, rv in (('rdir', r4), ('r1', r14)):
        dl = float(RC.G.tree_multifield_E(hs, cc, rv, om['lam_h'], Z)[0])
        P = CBL.PlanePotential(RC.cp, cc, g, fam, rv, np.zeros((2, 2), complex), 0.0, two_loop=False)
        P.state = 0
        BL._CACHE.clear()
        o = BL.one_loop(P, vext, mu, dl, RF.mh_of)
        res['C2'][f'one_{lab}'] = dict(lam=o['lam'], Mh=o['Mh'], s0=o['s0'], mt2=o['mt2'], B=o['B_eff'], K=o['K_eff'],
                                       Lam=o['Lam_eff'], dl_mf=dl, two_field_b=o['two_field_b'])
        log(f'  x = 4 one loop along {lab}: s0 {o["s0"]:.6f} B {o["B_eff"]:.6f} K {o["K_eff"]:.6f} Lam {o["Lam_eff"]:.6f} dl_mf '
            f'{dl:+.3e} -> lambda {o["lam"]:+.6f}, M_h {o["Mh"]:.4f}')
        save()
VC.EN.restore_setting()
log('done')
