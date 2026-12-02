"""Main-session check of the GL-EB referee's MUST-FIX 1 and 2 (working/referee_gleb.txt), with GL-EB's own code
(gleb/gleb_lib.py and its vendor copy, imported read-only, no bytecode written). For the one-loop cubic it also uses
GL-T's refereed Plane, Wplane, b_coefs and cubic_1loop (glt/glt_lib.py), copied verbatim below (glt_lib itself cannot be
imported beside gleb_lib: both load glh_lib, from different files). Not part of GL-EB's frozen pipeline; nothing in
gleb/ or glt/ is written. Output: check_gleb_mustfix_output.txt (stdout).
1 (MUST-FIX 1) at P1's five E-2 records (H* among them) and P2's H record: GL-EB's matching (full_record's steps)
  reproduced; GL-T's Wplane in GW mode (mu2 = 0; E inside c, so E1 = 0) against GL-EB's dl_1loop; dK1 = w2'(1)/(2 v^4)
  by central differences in a; lambda(m_R) and M_h with -(2 K dK1 + dK1^2)/B added.
2 (MUST-FIX 2) at H*: lam_col from GL-HS's iv_at (the Hermitian sector blocks) against the lowest eigenvalue of the
  full real Hessian of V_4(c_e) on the real span of the six coloured sectors; Delta_iv tree and CW for that state (the
  CW part by iv_at's own second difference of V1_full)."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, pathlib, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
GLMF = HERE.parent.parent
sys.path.insert(0, str(GLMF / 'gleb'))
import numpy as np
import gleb_lib as EB
G, L, gr = EB.G, EB.L, EB.gr
K64 = 1 / (64 * math.pi * math.pi)
t00 = time.time()
print(f'GL-EB protocol prefix sha256 {EB.proto_hash()} (witness check: {EB.assert_frozen() == EB.proto_hash()})', flush=True)


# ------------------------------------------------------------------------ GL-T's Plane, Wplane, b_coefs, cubic_1loop (verbatim)
def gdict(g):
    return {0: g['4'], 1: g['L'], 2: g['R']}


class Plane:
    def __init__(self, hs, c, r):
        S = hs.S; B = S.M.B
        self.n = S.nD5; self.r = np.asarray(r, float)
        self.Hn = np.tensordot(c, S.H_D5, axes=1)
        self.Hr = np.tensordot(c, np.array(B.hess(self.r)), axes=1)
        Hs = np.tensordot(c, np.array(B.hess(self.n + self.r)), axes=1)
        self.Hnr = 0.5 * (Hs - self.Hn - self.Hr)

    def hess(self, a, b):
        return a * a * self.Hn + b * b * self.Hr + 2 * a * b * self.Hnr


class Wplane:
    def __init__(self, hs, plane, g, fam, v, mu2, lam_h, E, mu, r):
        S = hs.S; C = hs.C; H = hs.H; n = S.nD5
        self.hs, self.plane, self.v, self.mu = hs, plane, float(v), float(mu)
        self.gg = gdict(g); self.fam = fam; self.r = np.asarray(r, float); self.n = n
        self.E1 = hs.E_hess(E)
        PD = np.zeros(C.n); PD[H.DOUB] = 1.0
        self.shift = -2.0 * mu2 * (1.0 - PD) - lam_h * v * v * PD
        self.Q = H.heavy_basis(self.Ms(1.0, 0.0) / (v * v), self.r)
        MV0 = C.mass2(v * n, self.gg); wv, Vv = np.linalg.eigh(MV0); self.Qv = Vv[:, wv > 1e-8 * v * v]
        self.Qf = []
        for cp in fam:
            MF = sum(cp[k] * S.M.ys[k](v * n) for k in S.names); A = MF @ MF.conj().T
            w, U = np.linalg.eigh(A); self.Qf.append(U[:, w > 1e-8 * v * v])
        self.heavy_min = float(np.linalg.eigvalsh(self.Q.T @ self.Ms(1.0, 0.0) @ self.Q).min() / (v * v))

    def Ms(self, a, b):
        v = self.v
        M = v * v * (self.plane.hess(a, b) + a * a * self.E1)
        M[np.diag_indices_from(M)] += self.shift
        return M

    def __call__(self, a, b):
        S = self.hs.S; C = self.hs.C; v = self.v; mu = self.mu
        phi = v * (a * self.n + b * self.r)
        ms = np.linalg.eigvalsh(self.Q.T @ self.Ms(a, b) @ self.Q)
        mv = np.linalg.eigvalsh(self.Qv.T @ C.mass2(phi, self.gg) @ self.Qv)
        mf = []
        for cp, Qk in zip(self.fam, self.Qf):
            MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); A = MF @ MF.conj().T
            mf += list(np.linalg.eigvalsh(Qk.conj().T @ A @ Qk))

        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-30]
            return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu ** 2) - cst))
        return K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(np.array(mf), 1.5, -2))


TS = (0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04)


def b_coefs(Wf, a, ts=TS):
    vals = {t: Wf(a, t) for t in ts}

    def fit(tt):
        X = np.array([[1, t ** 2, t ** 4, t ** 6] for t in tt]); yv = np.array([vals[t] for t in tt])
        co, *_ = np.linalg.lstsq(X, yv, rcond=None)
        return co
    c1 = fit(ts); c2 = fit(ts[:-1])
    return float(c1[1]), float(c1[2]), float(abs(c1[2] - c2[2]))


def cubic_1loop(Wf, v, d=(0.01, 0.02)):
    D = []
    for da in d:
        wp, _, _ = b_coefs(Wf, 1 + da); wm, _, _ = b_coefs(Wf, 1 - da)
        D.append((wp - wm) / (2 * da))
    DR = (4 * D[0] - D[1]) / 3
    return float(DR / (2 * v ** 4)), float(abs(D[0] - DR) / (2 * v ** 4))


# ------------------------------------------------------------------------ GL-EB's records
def load(path, kinds=('grid', 'H')):
    out = []
    for line in open(path, encoding='utf-8'):
        r = json.loads(line)
        if r.get('kind') in kinds and r.get('rec', {}).get('match', {}).get('Mh') is not None:
            out.append(r)
    return out


CT = EB.Controlled()
R = CT.R; hs = R.hs; H = R.H; S = R.S
CP = {(p[0], p[1]): p for p in EB.corner_points()}
P1 = load(GLMF / 'gleb' / 'out' / 'E2_P1.jsonl')
P2H = [r for r in load(GLMF / 'gleb' / 'out' / 'E2_P2.jsonl') if r['kind'] == 'H']
todo = P1 + P2H
print(f'records: {len(P1)} at P1 (E-2 grid and H), {len(P2H)} H record at P2', flush=True)
STEPS = [(4e-3, 8e-3), (1e-3, 2e-3), (5e-4, 1e-3)]
HSTAR = None
for rr in todo:
    rec = rr['rec']; name = rr['name']; lab = rr['label']
    _, _, st, Lb0, sig = CP[(name, lab)]
    Lb = rr['Lb']; assert abs(Lb / Lb0 - 1) < 1e-12
    b = np.zeros(EB.KTOT - EB.NN)
    for k, j in enumerate(CT.SUB):
        b[j - EB.NN] = rec['a'] * rr['bhat'][k]
    c0 = CT.c0(EB.LN, b)
    t0 = time.time()
    r = CT.evaluate(st, Lb, c0, rec['y'], rec['s'], want_gw=True)
    lf = EB.light_fit(r['Mu'], r['Md'], r['E'], sig, st.yt, st.yb, st.ytau)
    c_m = np.asarray(r['c_m']); gw = r['gw']; Bgw = gw['B']; v = gw['v']
    h = lf['h'].astype(complex); rdir = H.real_dir(h)
    (lD, Kp, Lh), pres = H.plane(c_m, rdir)
    two = 4 * (Lh - Kp * Kp / (4 * Bgw))
    Z = np.zeros((S.C.n, S.C.n))
    dl_mf, _, _ = G.tree_multifield_E(hs, c_m, rdir, lf['lam_h'], Z)
    g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
    V1, hmin = G.V1_heavy_E(hs, c_m, g_m, fam_m, v, rdir, lf['lam_h'], st.mend, np.zeros((2, 2)))
    a4, sp = L.GLH.quartic_coef(V1, v)
    lam = two + dl_mf + 4 * a4
    Mh, _ = G.Mh_of_at(lam, st.mend)
    m = rec['match']
    print(f"\n1. {name} {lab} target tan b {rr['tb_target']:.5f} ({rr['kind']}): |E| {lf['Enorm']:.5f} (record {rec['Enorm']:.5f}); "
          f"K {Kp:.6f}, Lam_h {Lh:.6f}, B {Bgw:.7f}; lambda(m_R) {lam:+.7f} (record {m['lam_mR']:+.7f}); M_h {Mh:.4f} "
          f"(record {m['Mh']:.4f}) [{time.time() - t0:.0f} s]", flush=True)
    pl = Plane(hs, c_m, rdir)
    Wf = Wplane(hs, pl, g_m, fam_m, v, 0.0, lf['lam_h'], np.zeros((2, 2)), st.mend, rdir)
    w2, w4, sp2 = b_coefs(Wf, 1.0)
    print(f'   Wplane (GW mode) 4 w4/v^4 {4 * w4 / v ** 4:+.9f} against GL-EB dl_1loop {4 * a4:+.9f}; heavy_min '
          f'{Wf.heavy_min:.5f}; w2/v^4 {w2 / v ** 4:+.7e}', flush=True)
    res = {}
    for d in STEPS:
        dK1, dsp = cubic_1loop(Wf, v, d=d)
        dlc = -(2 * Kp * dK1 + dK1 * dK1) / Bgw
        Mc, lMc = G.Mh_of_at(lam + dlc, st.mend)
        stb = G.stability_at(lMc, st.mend) if Mc is not None else None
        res[d] = (dK1, dlc, Mc, stb)
        print(f'   steps {str(d):14s} dK1 {dK1:+.8f} ({dK1 / Kp:+.4f} K; spread {dsp:.1e})  dl_cubic {dlc:+.6f}  '
              f'lambda {lam + dlc:+.6f}  M_h {Mc}  long-lived {None if stb is None else (stb["stable"] or stb["long_lived"])}',
              flush=True)
    if rr['kind'] == 'H' and name == '0.4D_mR':
        HSTAR = dict(rr=rr, r=r, lf=lf, st=st, sig=sig, Lb=Lb, c0=c0)

# ------------------------------------------------------------------------ 2. (iv) at H*
print('\n2. MUST-FIX 2 at H*: the coloured sectors of V_4(c_e) at mu*', flush=True)
r = HSTAR['r']; gw = r['gw']; ce = np.asarray(gw['c_e']); rec = HSTAR['rr']['rec']
_, _, Ee, _ = EB.VE.M4_parts(R, ce)
iv = G.iv_at(hs, ce, gw['g'], gw['fam'], gw, Ee)
print(f"   GL-HS iv_at (Hermitian blocks): lam_col {iv['lam_col']:.6f} ({iv['col_sector']}), lam_light {iv['lam_light']:.6f}, "
      f"tree {iv['Delta_iv_tree']:+.6f}, CW {iv['Delta_iv_CW']:+.6f} (record tree {rec['iv']['Delta_iv_tree']:+.6f}, CW "
      f"{rec['iv']['Delta_iv_CW']:+.6f})", flush=True)
Hreal = np.tensordot(ce, S.H_D5, axes=1)
bl = H.blocks(ce)
M4 = np.block([[bl['Mu'], Ee], [Ee.conj().T, bl['Md']]])
w4, U4 = np.linalg.eigh(M4)
rl = H.real_dir(U4[:, 0])
print(f'   normalisation: real_dir(h).Hreal.real_dir(h) {float(rl @ Hreal @ rl):.6f} against lam_light {w4[0]:.6f}; '
      f'|real_dir(h)| {np.linalg.norm(rl):.6f}', flush=True)
vecs = []
for nm in ('LQ1_a0', 'LQ1_a1', 'LQ2_a0', 'LQ2_a1', 'oct_a0', 'oct_a1'):
    Q = S.sec[nm]
    Mh, _ = H.Mh(ce)
    wh, Uh = np.linalg.eigh(Q.conj().T @ Mh @ Q)
    ucol = Q @ Uh[:, 0]; zr = H.zdir(ucol)
    for k in range(Q.shape[1]):
        vecs.append(H.zdir(Q[:, k])); vecs.append(H.zdir(1j * Q[:, k]))
    Qs = []
    for k in range(Q.shape[1]):
        Qs.append(H.zdir(Q[:, k])); Qs.append(H.zdir(1j * Q[:, k]))
    Us, sv, _ = np.linalg.svd(np.array(Qs).T, full_matrices=False)
    Qr = Us[:, sv > 1e-10 * sv.max()]
    wr = np.linalg.eigvalsh(Qr.T @ Hreal @ Qr)
    print(f'   {nm:7s}: Hermitian lowest {wh[0]:.6f} (zdir curvature {float(zr @ Hreal @ zr) / float(zr @ zr):.6f}); '
          f'real-span dim {Qr.shape[1]}, lowest {wr[0]:.6f}, next {wr[1]:.6f}', flush=True)
Us, sv, _ = np.linalg.svd(np.array(vecs).T, full_matrices=False)
Qr = Us[:, sv > 1e-10 * sv.max()]
wr, Ur = np.linalg.eigh(Qr.T @ Hreal @ Qr)
emin = Qr @ Ur[:, 0]
lam_col_full = float(wr[0])
vr = gw['v'] / gw['mu_e']; phi0 = vr * H.n; hh = 0.02 * vr
fun = lambda p: G.V1_full(hs, p, ce, gw['g'], gw['fam'], 1.0)
dcol = G.d2(fun, phi0, emin, hh) / vr ** 2
tree_full = lam_col_full - iv['lam_light']
cw_full = (lam_col_full + dcol) - (iv['lam_light'] + iv['dlight'])
print(f'   all coloured sectors, real span dim {Qr.shape[1]}: lowest {lam_col_full:.6f} (Hermitian {iv["lam_col"]:.6f}, '
      f'difference {lam_col_full - iv["lam_col"]:+.6f}); dcol {dcol:+.6f} (iv_at dcol {iv["dcol"]:+.6f})', flush=True)
print(f'   Delta_iv tree {tree_full:+.6f} (Hermitian {iv["Delta_iv_tree"]:+.6f}); CW {cw_full:+.6f} (Hermitian '
      f'{iv["Delta_iv_CW"]:+.6f}); referee: tree -0.00156, CW +0.00306', flush=True)
print(f'\nDone in {time.time() - t00:.0f} s.')
