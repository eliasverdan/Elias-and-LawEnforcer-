"""Referee check 1C (GL-T): the one-loop P1 matching in variants, with the referee's code (rg_lib), at one solution.
Variants (each gives B_rad, w2, dK1, dl_1loop and lambda(m_R), M_h by GL-T's frozen formula and by the strict one-loop
truncation):
  V0  GL-T's physics (GL-T-style ray; GL-H-projected heavy potential; GL-H E model)            [reproduction]
  V1  V0 with B_rad from the consistent ray (tuned doublets, E, radial mode; the 11 light modes excluded)
  V2  V0 with the exact heavy eigenvalues (heavy-light mixing) but without the radial mode
  V3  V2 with the radial mode in the heavy loops
  V4  V3 with V1's ray: the consistent full one-loop matching (GL-H E model)
  V5  V4 with the exact Hessian of GL-H's E term (|Delta_R|^2 times the bilinear)
  V6  V4 with the SU(2)_L-completed E (the charged would-be Goldstones massless; 13 light modes)
  V7  V4 with the tree mu2 inside the CW masses (one-loop mu2 only in the tree part)
Plus: the 2D minimisation of V4's two-field one-loop potential over the radial mode (b^4 coefficient read off directly),
the tree exchange dl_mf (own code), and the one-loop doublet mass matrix from the heavy loops (the light-state
stability at one loop).
Usage: python rg1c_variants.py <tag>  (ex | t4 | w2: see PTS)."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np
from scipy.optimize import minimize_scalar
import rg_lib as R

TAG = sys.argv[1] if len(sys.argv) > 1 else 'ex'
PTS = {'ex': ('0.4D_mR', 7.1387, 1, 0.5, 'SCAN_w1.jsonl'),
       't4': ('1e-05H_mR', 7.0159, -1, 0.5, 'SCAN_w0.jsonl'),
       'w2': ('0.5681S_mR', 5.9283, 1, 0.5, 'SCAN_w1.jsonl'),
       'hi': ('1e-05H_mR', 5.7442, 1, 0.5, 'SCAN_w0.jsonl')}
key, LbmR, sig, tb, src = PTS[TAG]
recs = [json.loads(l) for l in open(R.GLMF / 'glt' / 'out' / src, encoding='utf-8') if l.strip()]
cand = [r for r in recs if r.get('kind') == 'solution' and r.get('key') == key and r.get('sig') == sig and r.get('self_consistent')
        and r.get('model') == 'G' and r.get('tb_grid') == tb and abs(r['Lb'] / R.MR - LbmR) < 2e-3 and 'match' in r]
rec = cand[0]; Lb = rec['Lb']; y = rec['y']; s = rec['s']; mr = rec['match']
print(f'{TAG}: {key} Lb {Lb:.6e} ({Lb / R.MR:.4f} m_R) sig {sig:+d} G tb {tb} y {y:.7f} s {s:.7f}; record lam {mr["lam"]:.7f} '
      f'Mh {mr["Mh"]:.4f} B_rad {mr["B_rad"]:.7f} dK1 {mr["dK1"]:.7f} dl_1loop {mr["dl_1loop"]:.7f} a0 {rec["a0"]:.4f} window {rec.get("window")}',
      flush=True)
t0 = time.time()
Mo = R.Model()
P = R.P1Point(Mo, key, Lb, y, s, sig)
HS_ = R.HeavySplit(P)
print(f'built ({time.time() - t0:.0f} s); light modes {HS_.nlight}; K {P.K:.7f} Lh {P.Lh:.7f} lD {P.lD:.7f}', flush=True)
BS = (0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04)
# run 2: every variant also with the true derivative (steps 0.0005, 0.001 in a; b window [0.002, 0.016]), because the
# GL-T steps (0.01, 0.02) cross the log singularity of the tuned light-ish doublets at a ~ 0.992-0.995 (rg1d_fits.py)
BS_SMALL = tuple(np.linspace(0.002, 0.016, 8))
TRUE = dict(da=(0.0005, 0.001), bs=BS_SMALL)
GLTSTEP = dict(da=(0.01, 0.02), bs=BS)


def wfit(PP, HH, a, m, mode, Emode=None, radial=True, bs=BS):
    return R.polyfit_even(lambda b: R.W_heavy(PP, HH, a, b, m, mode=mode, Emode=Emode, radial=radial), bs)


def pieces(PP, HH, m, mode, Emode=None, radial=True, da=(0.01, 0.02), bs=BS):
    co1, res1 = wfit(PP, HH, 1.0, m, mode, Emode, radial, bs)
    D = []
    for d in da:
        cp, _ = wfit(PP, HH, 1 + d, m, mode, Emode, radial, bs); cm, _ = wfit(PP, HH, 1 - d, m, mode, Emode, radial, bs)
        D.append((cp[2] - cm[2]) / (2 * d))
    dw2 = (4 * D[0] - D[1]) / 3
    return dict(w2=co1[2], w4=co1[4], fitres=res1, dK1=dw2 / 2, dK1_spread=abs(D[0] - dw2) / 2, dl_1loop=4 * co1[4])


def dl_mf_own(PP, HH, m):
    """tree exchange of the heavy scalars other than the radial mode: -1/2 J.M0^-1.J on the heavy subspace without n,
    J_i = V_4'''(n)[r, r, i] = 2 (H(n, r) r)_i, M0 the tuned P1 Hessian at (1, 0) (GL-H E model)."""
    J = 2 * PP.Hnr @ PP.rdir
    M0 = PP.hess_tree(1.0, 0.0, m)
    Q = HH.Qglh                                 # complement of Goldstones, n, r and zero modes
    Mh = Q.T @ M0 @ Q; Jh = Q.T @ J
    return float(-0.5 * Jh @ np.linalg.solve(Mh, Jh)), float(np.linalg.eigvalsh(Mh).min()), float(PP.M.n @ J)


def assemble(PP, B, dK1, dl1, dlmf):
    K, Lh, lD = PP.K, PP.Lh, PP.lD
    frozen = 4 * (Lh - K * K / (4 * B)) + dl1 - (2 * K * dK1 + dK1 * dK1) / B + dlmf
    strict = 4 * Lh - K * K / lD + K * K * (B - lD) / lD ** 2 - 2 * K * dK1 / lD + dl1 + dlmf
    return frozen, strict


def mh(l):
    v = R.Mh_of(l)[0]
    return None if v is None else round(v, 3)


results = {}
dlmf, mfmin, Jn = dl_mf_own(P, HS_, 2 * P.lD)
print(f'dl_mf (own) {dlmf:.3e} (record {mr["dl_mf"]:.3e}); lowest heavy mass^2/v^2 there {mfmin:.6f}; J.n {Jn:.6f} (= 4 Kp = {4 * P.Kp:.6f})', flush=True)

# rays
t0 = time.time()
ray_glt = R.solve_mu2(P, HS_, selfcons=True, ray_style='glt')
ray_full = R.solve_mu2(P, HS_, selfcons=True, mode='full')
ray_full_tr = R.solve_mu2(P, HS_, selfcons=False, mode='full')
print(f'rays ({time.time() - t0:.0f} s): GL-T style m {ray_glt["m"]:.8f} B_rad {ray_glt["B_rad"]:.8f}; consistent (tuned doublets, E, radial, '
      f'light excluded) m {ray_full["m"]:.8f} B_rad {ray_full["B_rad"]:.8f}; consistent with tree mu2 in the CW: m {ray_full_tr["m"]:.8f} '
      f'B_rad {ray_full_tr["B_rad"]:.8f}', flush=True)
# split of B_rad by sector for the consistent ray: scalars / vectors / fermions
def Wparts(a, m, mode='full'):
    return R.W_heavy(P, HS_, a, 0.0, m, mode=mode, parts=True)[1]
hh = 2e-3
for lab, rr in (('consistent', ray_full),):
    m = rr['m']
    pp = {k: [] for k in ('S', 'V', 'F')}
    vals = {a: Wparts(a, m) for a in (1 - 2 * hh, 1 - hh, 1.0, 1 + hh, 1 + 2 * hh)}
    for k in ('S', 'V', 'F'):
        f = lambda a: vals[a][k]
        d2a = (f(1 + hh) - 2 * f(1.0) + f(1 - hh)) / hh ** 2; d2b = (f(1 + 2 * hh) - 2 * f(1.0) + f(1 - 2 * hh)) / (2 * hh) ** 2
        d1a = (f(1 + hh) - f(1 - hh)) / (2 * hh); d1b = (f(1 + 2 * hh) - f(1 - 2 * hh)) / (4 * hh)
        d2 = (4 * d2a - d2b) / 3; d1 = (4 * d1a - d1b) / 3
        pp[k] = dict(d1=d1, d2=d2, B_part=d2 / 8)
    print(f'  {lab} ray, CW parts of V\'\'/8 (B_rad - lD - tree mass part): ' + ', '.join(f'{k} {pp[k]["B_part"]:+.6f}' for k in pp), flush=True)
    results['ray_parts'] = pp

variants = {}
def run_variant(name, PP, HH, ray, mode, Emode=None, radial=True, m_cw=None, steps=TRUE):
    t0 = time.time()
    m = ray['m'] if m_cw is None else m_cw
    pc = pieces(PP, HH, m, mode, Emode, radial, **steps)
    fz, stc = assemble(PP, ray['B_rad'], pc['dK1'], pc['dl_1loop'], dlmf)
    variants[name] = dict(B_rad=ray['B_rad'], m=ray['m'], m_cw=m, **pc, lam_frozen=fz, Mh_frozen=mh(fz), lam_strict=stc, Mh_strict=mh(stc))
    v = variants[name]
    print(f'  {name}: B_rad {v["B_rad"]:.6f} w2 {v["w2"]:+.6f} dK1 {v["dK1"]:+.6f} (dK1/K {v["dK1"] / PP.K:+.4f}) dl_1loop {v["dl_1loop"]:+.6f} '
          f'| frozen lam {fz:+.6f} Mh {v["Mh_frozen"]} | strict lam {stc:+.6f} Mh {v["Mh_strict"]} ({time.time() - t0:.0f} s)', flush=True)


print('variants (V0s: GL-T steps; all others: the true derivative):', flush=True)
run_variant('V0s GL-T, GL-T steps', P, HS_, ray_glt, 'proj', 'glh', steps=GLTSTEP)
run_variant('V0 GL-T', P, HS_, ray_glt, 'proj', 'glh')
run_variant('V1 V0 + consistent ray', P, HS_, ray_full, 'proj', 'glh', m_cw=ray_glt['m'])
run_variant('V2 exact eigenvalues, no radial', P, HS_, ray_glt, 'full', 'glh', radial=False)
run_variant('V3 exact eigenvalues + radial', P, HS_, ray_glt, 'full', 'glh', radial=True)
run_variant('V4 consistent full one loop', P, HS_, ray_full, 'full', 'glh', radial=True)
run_variant('V5 V4 + exact E Hessian', P, HS_, ray_full, 'full', 'full', radial=True)
run_variant('V7 V4 + tree mu2 in CW', P, HS_, ray_full_tr, 'full', 'glh', radial=True, m_cw=2 * P.lD)
# V6: the SU(2)_L-completed E
P6 = R.P1Point(Mo, key, Lb, y, s, sig, su2=True)
HS6 = R.HeavySplit(P6)
ray6 = R.solve_mu2(P6, HS6, selfcons=True, mode='full')
print(f'  (V6 setup: light modes {HS6.nlight}; K {P6.K:.7f}; ray m {ray6["m"]:.8f} B_rad {ray6["B_rad"]:.8f})', flush=True)
run_variant('V6 V4 + SU(2)_L-completed E', P6, HS6, ray6, 'full', 'glh', radial=True)
results['variants'] = variants

# ---------------- 2D minimisation of V4's potential ----------------
t0 = time.time()
m4 = ray_full['m']


def V2(a, b):
    return -m4 * a * a + P.lD * a ** 4 + P.K * (a * a - 1) * b * b + P.Lh * b ** 4 + R.W_heavy(P, HS_, a, b, m4, mode='full')


vals = []
for b in (0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04):
    mres = minimize_scalar(lambda a: V2(a, b), bracket=(0.995, 1.0, 1.005), tol=1e-10)
    vals.append((b, mres.fun, mres.x))
f0 = minimize_scalar(lambda a: V2(a, 0.0), bracket=(0.995, 1.0, 1.005), tol=1e-10)
X = np.array([[b ** 2, b ** 4, b ** 6, b ** 8] for b, _, _ in vals]); yv = np.array([f - f0.fun for _, f, _ in vals])
co, *_ = np.linalg.lstsq(X, yv, rcond=None)
v4 = variants['V4 consistent full one loop']
pred = P.Lh + v4['w4'] - (P.K + v4['dK1']) ** 2 / (4 * v4['B_rad'])
lam2d = 4 * co[1] + dlmf
print(f'2D minimisation (V4 potential): a_min(0) - 1 = {f0.x - 1:.2e}; b^4 coefficient {co[1]:.7f} vs formula {pred:.7f} '
      f'(rel {co[1] / pred - 1:.2e}); lambda {lam2d:.6f} Mh {mh(lam2d)} ({time.time() - t0:.0f} s)', flush=True)
results['twoD'] = dict(b4=co[1], formula=pred, lam=lam2d, Mh=mh(lam2d), amin0=f0.x)

# ---------------- one-loop doublet mass matrix from the heavy loops ----------------
t0 = time.time()
D = Mo.DOUB; nD = len(D)
Wf = lambda phi_shift: R.W_heavy(P, HS_, 1.0, 0.0, m4, mode='full') if phi_shift is None else None


def W_at(x):
    """heavy CW at phi = v (n + sum_i x_i e_{D_i}) (exact eigenvalues; light modes dropped by overlap)."""
    Hs = P.hess_tree(1.0, 0.0, m4).copy()
    # move along doublet coordinates: add the V_4'' and E-term changes by the exact Hessian at the displaced point
    phi = Mo.n.copy(); phi[D] += x
    H = Mo.Hq(P.c, phi)
    Rn = float(phi @ (Mo.PR * phi))
    Hs = H + Rn * P.E1
    Hs = Hs.copy(); Hs[np.diag_indices_from(Hs)] += -2 * m4 + (2 * m4 - P.lam_h) * Mo.PD
    w, V = np.linalg.eigh(Hs)
    ovl = np.sum((HS_.zero.T @ V) ** 2, axis=0); idx = np.argsort(-ovl); heavy = idx[HS_.nlight:]
    lnfac = math.log(P.v ** 2 / P.mu ** 2)
    MV = Mo.C.mass2(phi, P.gg); mv, _, _ = R.HeavySplit.pick_heavy(MV, HS_.Qv)
    S = Mo.S; mf = []
    for cp, Q in zip(P.fam, HS_.Qf):
        if Q.shape[1] == 0:
            continue
        MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); A = MF @ MF.conj().T
        x_, _, _ = R.HeavySplit.pick_heavy(A, Q); mf += list(x_)
    return R.K64 * (R.fCW(w[heavy], lnfac, 1.5) + 3 * R.fCW(mv, lnfac, 5 / 6) - 2 * R.fCW(np.array(mf), lnfac, 1.5))
# the neutral real-x subspace of the doublets: (up Phi, up Sigma, down Phi, down Sigma) x-components
xi = Mo.S.xi
NEU = [xi[0], xi[60], xi[3], xi[63]]
pos = [D.index(i) for i in NEU]
hstep = 1e-3
W0 = W_at(np.zeros(nD))
Hm = np.zeros((4, 4))
for i in range(4):
    for j in range(i, 4):
        def f(si, sj):
            x = np.zeros(nD); x[pos[i]] += si * hstep; x[pos[j]] += sj * hstep; return W_at(x)
        if i == j:
            Hm[i, i] = (f(1, 0) - 2 * W0 + f(-1, 0)) / hstep ** 2 if False else (W_at(np.eye(nD)[pos[i]] * hstep) - 2 * W0 + W_at(-np.eye(nD)[pos[i]] * hstep)) / hstep ** 2
        else:
            Hm[i, j] = Hm[j, i] = (f(1, 1) - f(1, -1) - f(-1, 1) + f(-1, -1)) / (4 * hstep ** 2)
# tree neutral mass matrix (x-components) after the tuning, from the exact Hessian
Ht = P.hess_tree(1.0, 0.0, m4)
Mt = Ht[np.ix_(NEU, NEU)]
w_t, U_t = np.linalg.eigh(Mt)
w_1, U_1 = np.linalg.eigh(Mt + Hm)
hvec = P.rdir[NEU] / np.linalg.norm(P.rdir[NEU])
ov = float((U_1[:, 0] @ hvec) ** 2)
print(f'one-loop neutral doublet mass matrix (heavy loops, v^2 units; real x-parts) ({time.time() - t0:.0f} s):', flush=True)
print(f'  tree (tuned) eigenvalues {np.round(w_t, 6).tolist()}; one-loop shift matrix eigenvalues {np.round(np.linalg.eigvalsh(Hm), 6).tolist()}')
print(f'  diag of the shift {np.round(np.diag(Hm), 6).tolist()}; r.shift.r {hvec @ Hm @ hvec:.6f} (2 w2 = {2 * v4["w2"]:.6f})')
print(f'  tree + one-loop eigenvalues {np.round(w_1, 6).tolist()}; re-tuned (lowest -> 0): {np.round(w_1 - w_1[0], 6).tolist()}; '
      f'overlap of the new lowest state with h: {ov:.6f}')
results['doublet_1loop'] = dict(shift=Hm.tolist(), tree=w_t.tolist(), one_loop=w_1.tolist(), overlap=ov)
json.dump(R.G.clean(dict(tag=TAG, key=key, Lb=Lb, y=y, s=s, sig=sig, record=dict(lam=mr['lam'], Mh=mr['Mh']), dl_mf=dlmf,
                         rays=dict(glt=ray_glt, full=ray_full, full_tree=ray_full_tr, su2=ray6), **results)),
          open(HERE / f'rg1c_{TAG}.json', 'w'), indent=1)
print('done', flush=True)
