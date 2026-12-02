"""Main-session check (8 Nov 2026): the one-loop dilaton-h^2 cubic dK1 (missing from GL-HS's GW matching formula;
GL-EB referee MUST-FIX 1, confirmed in check_gleb_mustfix.py) at the other session's Higgs points near the window:
GL-HE's A point (GL-HR's L1 idx 134, lambda_N = 1, (0.4, D), Lambda_b 1.5e15 GeV; 126.21 GeV) and GL-SQ's seven
C1-C3 perfect-square points (119.2-132.7 GeV; the A point among them). Also, at the A point, the coloured holomorphic
block of (iv) (GL-EB referee MUST-FIX 2).
Uses the other session's own code read-only (glsq/glsq_lib.py, which imports glhe/glhe_lib.py; no bytecode written;
no file of theirs is written) and GL-T's refereed Plane, Wplane, b_coefs and cubic_1loop (glt/glt_lib.py), copied
verbatim, in the GW mode (mu2 = 0, E inside c). Output: check_dk1_other_session_output.txt (stdout)."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, pathlib, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
GLMF = HERE.parent.parent
sys.path.insert(0, str(GLMF / 'glsq'))
import numpy as np
import glsq_lib as SQ
E = SQ.E; G = E.G; L = E.L
K64 = 1 / (64 * math.pi * math.pi)
t00 = time.time()
print(f'GL-SQ prefix {SQ.proto_hash()[:16]} (witness {SQ.assert_frozen() == SQ.proto_hash()}); GL-HE prefix '
      f'{E.proto_hash()[:16]} (witness {E.assert_frozen() == E.proto_hash()})', flush=True)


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
    def __init__(self, hs, plane, g, fam, v, mu2, lam_h, Em, mu, r):
        S = hs.S; C = hs.C; H = hs.H; n = S.nD5
        self.hs, self.plane, self.v, self.mu = hs, plane, float(v), float(mu)
        self.gg = gdict(g); self.fam = fam; self.r = np.asarray(r, float); self.n = n
        self.E1 = hs.E_hess(Em)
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


# ------------------------------------------------------------------------ the points
pts = []
for f in ('run_w0.jsonl', 'run_w1.jsonl'):
    for line in open(GLMF / 'glsq' / 'out' / f, encoding='utf-8'):
        r = json.loads(line)
        if r.get('C123'):
            pts.append(r)
print(f'GL-SQ C1-C3 points: {len(pts)} (GL-HE A = idx 134 among them)', flush=True)
R = E.make_HR('191'); hs = R.hs; H = R.H; S = R.S
STEPS = [(2e-3, 4e-3), (1e-3, 2e-3)]
rows = []
for k, rr in enumerate(pts):
    pt = rr['pt']
    st = SQ.set_setting(pt['fm'], pt['pat'])
    cc = SQ.c0(R, pt, SQ.bvec(rr['b84'], pt['t86']))
    t0 = time.time()
    r = E.evaluate(R, cc, rr['y'], rr['s'], want_gw=True)
    lf = E.light_fit(r['Mu'], r['Md'], r['E'], pt['sig'])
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
    tag = (f"pF {pt['pF']:.4f} q {pt['q']:.4f} lN {pt['LN']:g} t86 {pt['t86']:g} sig {pt['sig']:+d}")
    print(f"\n{k + 1}. {tag}: |E| {lf['Enorm']:.5f}; K {Kp:.6f}, Lam_h {Lh:.6f}, B {Bgw:.7f}, M_WR/m_R "
          f"{gw['MWR'] / E.MR:.4f}; lambda(m_R) {lam:+.7f} (record {rr['lam']:+.7f}); M_h {Mh:.4f} (record {rr['Mh']:.4f}) "
          f"[{time.time() - t0:.0f} s]", flush=True)
    pl = Plane(hs, c_m, rdir)
    Wf = Wplane(hs, pl, g_m, fam_m, v, 0.0, lf['lam_h'], np.zeros((2, 2)), st.mend, rdir)
    w2, w4, sp2 = b_coefs(Wf, 1.0)
    print(f'   Wplane (GW mode) 4 w4/v^4 {4 * w4 / v ** 4:+.9f} against dl_1loop {4 * a4:+.9f}; heavy_min {Wf.heavy_min:.5f}',
          flush=True)
    for d in STEPS:
        dK1, dsp = cubic_1loop(Wf, v, d=d)
        dlc = -(2 * Kp * dK1 + dK1 * dK1) / Bgw
        Mc, lMc = G.Mh_of_at(lam + dlc, st.mend)
        stb = G.stability_at(lMc, st.mend) if Mc is not None else None
        ll = None if stb is None else bool(stb['stable'] or stb['long_lived'])
        print(f'   steps {str(d):14s} dK1 {dK1:+.8f} ({dK1 / Kp:+.4f} K; spread {dsp:.1e})  dl_cubic {dlc:+.6f}  '
              f'lambda {lam + dlc:+.6f}  M_h {Mc}  long-lived {ll}', flush=True)
    rows.append(dict(tag=tag, Mh=rr['Mh'], Mh_dK1=Mc, dK1_over_K=dK1 / Kp, dl_cubic=dlc, Enorm=lf['Enorm'],
                     window=bool(Mc is not None and 122.2 <= Mc <= 128.2 and ll)))
    if abs(pt['pF'] - 0.3) < 1e-12 and abs(pt['q'] - 3.0) < 1e-12 and pt['t86'] == 1.0 and pt['sig'] == 1 and pt['LN'] == 1.0:
        HA = dict(r=r, lf=lf)

print('\nSummary (M_h record -> with dK1; in the window and long-lived):')
for x in rows:
    print(f"   {x['tag']:48s} {x['Mh']:8.3f} -> {x['Mh_dK1']}  (dK1/K {x['dK1_over_K']:+.3f}; dl_cubic {x['dl_cubic']:+.5f}; "
          f"|E| {x['Enorm']:.4f})  window {x['window']}")

# ------------------------------------------------------------------------ (iv) at the A point: the coloured holomorphic block
print('\n(iv) at GL-HE A: the coloured sectors of V_4(c_e) at mu*', flush=True)
r = HA['r']; gw = r['gw']; ce = np.asarray(gw['c_e'])
_, _, Ee, _ = E.M4_parts(R, ce)
iv = G.iv_at(hs, ce, gw['g'], gw['fam'], gw, Ee)
Hreal = np.tensordot(ce, S.H_D5, axes=1)
vecs = []
for nm in ('LQ1_a0', 'LQ1_a1', 'LQ2_a0', 'LQ2_a1', 'oct_a0', 'oct_a1'):
    Q = S.sec[nm]
    for kk in range(Q.shape[1]):
        vecs.append(H.zdir(Q[:, kk])); vecs.append(H.zdir(1j * Q[:, kk]))
Us, sv, _ = np.linalg.svd(np.array(vecs).T, full_matrices=False)
Qr = Us[:, sv > 1e-10 * sv.max()]
wr, Ur = np.linalg.eigh(Qr.T @ Hreal @ Qr)
emin = Qr @ Ur[:, 0]
vr = gw['v'] / gw['mu_e']; phi0 = vr * H.n; hh = 0.02 * vr
fun = lambda p: G.V1_full(hs, p, ce, gw['g'], gw['fam'], 1.0)
dcol = G.d2(fun, phi0, emin, hh) / vr ** 2
print(f"   iv_at (Hermitian): lam_col {iv['lam_col']:.6f}, tree {iv['Delta_iv_tree']:+.6f}, CW {iv['Delta_iv_CW']:+.6f}; "
      f"full real span (dim {Qr.shape[1]}): lowest {wr[0]:.6f} (difference {wr[0] - iv['lam_col']:+.6f}); tree "
      f"{wr[0] - iv['lam_light']:+.6f}, CW {(wr[0] + dcol) - (iv['lam_light'] + iv['dlight']):+.6f}", flush=True)
print(f'\nDone in {time.time() - t00:.0f} s.')
