"""Referee checks for Scoping MD (read-only on everything outside working/referee_md/).

Engine-based checks at K1 (GL-JN4's K1 set up by md_common, read-only import):
 R1  the PQ labels of the 191 invariants against the engine's own PQ rotation (rf3_lib.pq_matrix, W1 charges) at
     theta = pi/2 (|PQ| = 2 invariants flip sign, the others do not); n_D5 invariant under that rotation (D1).
 R2  model P structurally: the zero-charged blocks at several (y, s); M_d's off-diagonal against its gap; fitP's
     outputs and the t, b, tau equations evaluated directly at fitP's output.
 R3  the single tied vectors u84, u85, u86, u93 and the attractor: their E(m_R) images and every root of the top
     equation in the light-sector algebra (blocks held, zero-charged and K1's charged), with y, s, tan b, u, d.
 R4  the D2 formula d_Phi/d_Sigma = (E00/E01)(lam - w_Sd)/(lam - w_Pd) against the light state at K1.
 R5  MD-C5 on all 28 columns of J28 (twice the step), and J28 recomputed against the stored one.

EXPECTED (written before the run): R1 passes; R2: M_d off-diagonal stays << its gap at every (y, s), model P's s
stays >> 3.5; R3: no single direction has a root with 0 < y < 3.5, |s| < 3.5 near K1's (y, s), or only roots with
y far from 0.53; R4 matches to ~1e-3 relative; R5 passes on every column.
Usage: py -3.11 ref_md_engine.py   Output: ref_md_engine_output.txt (stdout), ref_md_engine.json (this folder).
"""
import json
import math
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
WORK = HERE.parent
sys.path.insert(0, str(WORK))
import md_common as M   # noqa: E402  (read-only import; it writes nothing at import)

t0 = time.time()
res = {}


def log(m):
    print(m, flush=True)


log(f'setup {M.SETUP_SEC} s')
k = M.k1()
p, y0, s0, sig = k['p'], k['y'], k['s'], k['sig']
XD, YD = M.RL.branch(sig)
YT, YB, YTAU, KQ, KL = M.HE.YT, M.HE.YB, M.HE.YTAU, M.HE.KQ, M.HE.KL
log(f'K1: y {y0:.10f} s {s0:.10f} a {k["a"]:.10f}; XD {XD:+.8e} YD {YD:+.8e} YT {YT} YB {YB} YTAU {YTAU}')

# ------------------------------------------------------------------ R1
F3 = M.E4.F3
Cc = M.C; B = M.S.M.B
z = np.load(M.TBW / 's1_Pm_Cm.npz')
pqs = z['pqs']
U = F3.pq_matrix(Cc, math.pi / 2)
rng = np.random.default_rng(777)
pts = rng.normal(size=(30, Cc.n)); pts /= np.linalg.norm(pts, axis=1, keepdims=True)
I0 = np.array([B.val(x) for x in pts]); IU = np.array([B.val(U @ x) for x in pts])
D = np.where(np.abs(pqs) == 2, -1.0, 1.0)
r1 = float(np.abs(IU - I0 * D[None, :]).max() / np.abs(I0).max())
U4 = F3.pq_matrix(Cc, math.pi / 4)   # charge 2 -> rotation by pi/2 (Re -> -Im...): only the |PQ| = 0 and 4 parts are
IU4 = np.array([B.val(U4 @ x) for x in pts])   # sign-definite; check |PQ| = 0 invariants unchanged, |PQ| = 4 flip
D4 = np.where(pqs == 0, 1.0, np.nan); D4[np.abs(pqs) == 4] = -1.0
m0 = np.isfinite(D4)
r1b = float(np.abs(IU4[:, m0] - I0[:, m0] * D4[None, m0]).max() / np.abs(I0).max())
nD5 = np.asarray(M.S.nD5, float)
dD5 = float(np.abs(U @ nD5 - nD5).max())
res['R1'] = dict(label_check_pi2=r1, label_check_pi4_pq0_pq4=r1b, nD5_rotation_dev=dD5,
                 counts={str(q): int((np.abs(pqs) == q).sum()) for q in (0, 2, 4)})
log(f'R1: I(U_pi/2 phi) = D I(phi) (D = -1 on |PQ| = 2): {r1:.1e}; at pi/4 on PQ 0 (+1) and |PQ| 4 (-1): {r1b:.1e}; '
    f'|U n_D5 - n_D5| {dD5:.1e}; counts {res["R1"]["counts"]}  ({time.time() - t0:.0f} s)')

# ------------------------------------------------------------------ R2
rows = []
for (yy, ss) in ((y0, s0), (y0, 0.06), (y0, 0.3), (y0, 1.0), (1.0, s0), (0.3, s0), (2.0, 0.05)):
    bl = M.blocks(p, yy, ss)
    if bl is None:
        rows.append(dict(y=yy, s=ss, adm=False)); log(f'R2: (y {yy}, s {ss}) not admissible'); continue
    Mu, Md = bl['Mu'], bl['Md']
    wu, Uu = np.linalg.eigh(Mu); wd, Ud = np.linalg.eigh(Md)
    fp = M.RL.fitP(Mu, Md, yy, sig)
    row = dict(y=yy, s=ss, adm=True, Mu=Mu.tolist(), Md=Md.tolist(), wu=wu.tolist(), wd=wd.tolist(),
               Md_off_over_gap=float(abs(Md[0, 1]) / (wd[1] - wd[0])), Mu_off_over_gap=float(abs(Mu[0, 1]) / (wu[1] - wu[0])),
               d0_sigma=float(abs(Ud[1, 0])), u0_sigma=float(abs(Uu[1, 0])))
    if fp is not None:
        w_, u0 = M.RL.eigs(Mu)
        tb = float(fp['tanb']); cb = 1 / math.sqrt(1 + tb * tb); sb = tb * cb
        d = np.asarray(fp['d'], float)
        yt = cb * (fp['y'] * u0[0] + KQ * fp['s'] * u0[1])
        yb = sb * (fp['y'] * d[0] + KQ * fp['s'] * d[1]); yta = sb * (fp['y'] * d[0] + KL * fp['s'] * d[1])
        row.update(fitP=dict(y=float(fp['y']), s=float(fp['s']), tb=tb), eq_res=dict(t=float(abs(yt) - YT),
                   b=float(abs(yb) - YB), tau=float(abs(yta) - YTAU)))
    rows.append(row)
    log(f'R2: (y {yy:.4f}, s {ss:.4f}): M_d off/gap {row["Md_off_over_gap"]:.2e}, M_u off/gap {row["Mu_off_over_gap"]:.2e}; '
        f'wd {np.round(wd, 5).tolist()} wu {np.round(wu, 5).tolist()}; fitP '
        f'{None if fp is None else (round(float(fp["y"]), 5), float(fp["s"]), round(float(fp["tanb"]), 5))}; '
        f'eq residuals {row.get("eq_res")}')
res['R2'] = rows

# ------------------------------------------------------------------ R3
bl0 = M.blocks(p, y0, s0)
Mu0, Md0 = bl0['Mu'], bl0['Md']
blK = M.blocks(p, y0, s0, k['a'] * k['b_dir'])
MuK, MdK, EK = blK['Mu'], blK['Md'], blK['E']
AG = np.geomspace(1e-5, 1.0, 500)


def all_roots(Mu, Md, Eh):
    out = []
    for sg in (1.0, -1.0):
        f = np.array([M.HE.light_fit(Mu, Md, sg * a * Eh, sig)['RG'] for a in AG])
        for i in range(len(AG) - 1):
            if np.isfinite(f[i]) and np.isfinite(f[i + 1]) and f[i] * f[i + 1] < 0:
                ar = brentq(lambda a: M.HE.light_fit(Mu, Md, sg * a * Eh, sig)['RG'], AG[i], AG[i + 1], xtol=1e-15)
                q = M.HE.light_fit(Mu, Md, sg * ar * Eh, sig)
                ok = bool(abs(q['RG']) < 1e-8)
                out.append(dict(sign=sg, a=float(ar), root=ok, y=float(q['y']), s=float(q['s']), tb=float(q['tb']),
                                u=[float(x) for x in q['u']], d=[float(x) for x in q['d']], lam=float(q['lam_h']),
                                gap=float(q['gap']), valid=bool(ok and 0 < q['y'] < 3.5 and abs(q['s']) < 3.5)))
    return out


dirs = {}
cols = [M.E4.u_vec(j) for j in M.SUB]
J4, E0 = M.response(p, y0, s0, cols)
for j, nm in enumerate(('u84', 'u85', 'u86', 'u93')):
    dirs[nm] = J4[:, j] / np.linalg.norm(J4[:, j])
sp = np.load(M.OUT / 'md_space.npz')
dirs['attractor'] = np.asarray(sp['Uj'][:, 0], float)
dirs['K1'] = M.vecE(EK) / np.linalg.norm(M.vecE(EK))
res['R3'] = {}
for nm, e in dirs.items():
    Eh = e.reshape(2, 2)
    r0 = all_roots(Mu0, Md0, Eh); rK = all_roots(MuK, MdK, Eh)
    res['R3'][nm] = dict(E_dir=e.tolist(), E00_over_E01=float(e[0] / e[1]), roots_zero_blocks=r0, roots_K1_blocks=rK)
    log(f'R3 {nm}: E direction {np.round(e, 6).tolist()} (E00/E01 {e[0] / e[1]:+.5f})')
    for tag, rr in (('zero-charged blocks', r0), ("K1's blocks", rK)):
        if not rr:
            log(f'    {tag}: no sign change of RG on a in [1e-5, 1]')
        for q in rr:
            log(f'    {tag}: sign {q["sign"]:+.0f} a {q["a"]:.6e} root {q["root"]} valid {q["valid"]}: y {q["y"]:.6g} '
                f's {q["s"]:.6g} tan b {q["tb"]:.5g} u {np.round(q["u"], 4).tolist()} d {np.round(q["d"], 4).tolist()} '
                f'lam {q["lam"]:.5f}')
log(f'({time.time() - t0:.0f} s)')

# ------------------------------------------------------------------ R4
lf = M.HE.light_fit(MuK, MdK, EK, sig)
u, d = np.asarray(lf['u']), np.asarray(lf['d']); lam = lf['lam_h']
wdK = np.linalg.eigvalsh(MdK); wd0 = np.linalg.eigvalsh(Md0)
Ev = M.vecE(EK)
f_eig = (Ev[0] / Ev[1]) * (lam - wdK[1]) / (lam - wdK[0])
f_zero = (Ev[0] / Ev[1]) * (lam - wd0[1]) / (lam - wd0[0])
x = np.linalg.solve(lam * np.eye(2) - MdK, EK.T @ u)
res['R4'] = dict(d_ratio=float(d[0] / d[1]), formula_K1_blocks=float(f_eig), formula_zero_blocks=float(f_zero),
                 factor_K1=float((lam - wdK[1]) / (lam - wdK[0])), factor_zero=float((lam - wd0[1]) / (lam - wd0[0])),
                 exact_ratio=float(x[0] / x[1]), lam=float(lam), tb_dPhi=float(lf['tb'] * d[0]), YD_over_YT=float(YD / YT),
                 y_from_cb=float(YT * math.sqrt(1 + lf['tb'] ** 2)), y=float(lf['y']))
log(f'R4: d_Phi/d_Sigma {d[0] / d[1]:+.6f}; formula with K1 blocks {f_eig:+.6f} (factor {res["R4"]["factor_K1"]:.4f}); '
    f'with zero-charged blocks {f_zero:+.6f} (factor {res["R4"]["factor_zero"]:.4f}); exact (lam - M_d)^-1 E^T u '
    f'{x[0] / x[1]:+.6f}; tan b d_Phi {lf["tb"] * d[0]:.6f} vs YD/YT {YD / YT:.6f}; YT/cos b {res["R4"]["y_from_cb"]:.6f} '
    f'vs y {lf["y"]:.6f}')

# ------------------------------------------------------------------ R5
W = sp['W']; J28s = sp['J28']
colsW = [W[M.NN:, j] for j in range(W.shape[1])]
J28, _ = M.response(p, y0, s0, colsW)
rep = float(np.abs(J28 - J28s).max() / np.abs(J28s).max())
lins = [M.linearity(p, y0, s0, colsW[j], J28[:, j]) for j in range(len(colsW))]
sv = np.linalg.svd(J28, compute_uv=False)
res['R5'] = dict(reproduce=rep, lin_max=float(max(lins)), lin=[float(v) for v in lins], sing=sv.tolist())
log(f'R5: J28 recomputed vs stored {rep:.1e}; linearity (twice the step) worst over 28 columns {max(lins):.2e}; '
    f'singular values {np.round(sv, 2).tolist()}  ({time.time() - t0:.0f} s)')

M.EN.restore_setting()
(HERE / 'ref_md_engine.json').write_text(json.dumps(M.clean(res), indent=1), encoding='utf-8')
log(f'done ({time.time() - t0:.0f} s)')
