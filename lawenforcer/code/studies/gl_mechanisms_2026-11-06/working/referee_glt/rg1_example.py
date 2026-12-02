"""Referee check 1 (GL-T): the one-loop P1 matching at the report's s.6 example and one more window solution, with the
referee's own code (rg_lib). Stage A: reproduce the record's inputs and GL-T's pieces with independent code (light
state, E, the GL-T-style ray, the GL-H-style projected heavy potential). Stage B: the variants (full eigenvalues with
heavy-light mixing, the radial mode, tuned doublets, exact E Hessian, SU(2)_L-completed E, tree mu2 in the CW), the 2D
minimisation, and the strict one-loop truncation.
Usage: python rg1_example.py <tag>   (tag: ex = (0.4, D) 7.14 m_R branch +; t4 = (1e-5, H) 7.02 m_R branch -)"""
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
PTS = {'ex': ('0.4D_mR', 322528425916166.1, 1, 0.5125940081257933, 0.00668022688554732, 'SCAN_w1.jsonl'),
       't4': ('1e-05H_mR', None, -1, 0.512596, 0.031146, 'SCAN_w0.jsonl')}
key, Lb, sig, y, s, src = PTS[TAG]
GLT = R.GLMF / 'glt' / 'out'
recs = [json.loads(l) for l in open(GLT / src, encoding='utf-8') if l.strip()]
cand = [r for r in recs if r.get('kind') == 'solution' and r.get('key') == key and r.get('sig') == sig and r.get('self_consistent')
        and abs(r['y'] - y) < 1e-5 and abs(r['s'] - s) < 1e-5 and (Lb is None or abs(r['Lb'] / Lb - 1) < 1e-9)]
if Lb is None:
    cand = [r for r in cand if abs(r['Lb'] / R.MR - 7.016) < 0.01]
rec = cand[0]; Lb = rec['Lb']; y = rec['y']; s = rec['s']
m_rec = rec['match']
print(f'point {TAG}: {key} Lb {Lb:.6e} ({Lb / R.MR:.3f} m_R) sig {sig:+d} model {rec["model"]} tb {rec["tb_grid"]} y {y:.7f} s {s:.7f}')
print(f'  record: lam_h {rec["lam_h"]:.10f} |E| {rec["Enorm"]:.6e} S1 margin {rec["S1_margin"]:.4e} lamD5 {rec["lam_D5"]:.8f} a0 {rec["a0"]:.5f}')
print(f'  record match: Lam_h {m_rec["Lam_h"]:.8f} K {m_rec["K"]:.8f} B_rad {m_rec["B_rad"]:.8f} dl_1loop {m_rec["dl_1loop"]:.7f} '
      f'dK1 {m_rec["dK1"]:.7f} dl_cubic {m_rec["dl_cubic"]:.7f} dl_mf {m_rec["dl_mf"]:.3e} lam {m_rec["lam"]:.7f} Mh {m_rec["Mh"]:.4f}')
print(f'  record vac: mu2/v^2 {rec["vac"]["mu2"] / rec["v"] ** 2:.8f} (tree {rec["vac"]["mu2_tree"] / rec["v"] ** 2:.8f}) m_rad^2/v^2 {rec["vac"]["m_rad2_over_v2"]:.6f}')
t0 = time.time()
Mo = R.Model()
print(f'model built ({time.time() - t0:.0f} s)', flush=True)
t0 = time.time()
P = R.P1Point(Mo, key, Lb, y, s, sig)
print(f'point built ({time.time() - t0:.0f} s)', flush=True)
L = P.L
out = dict(tag=TAG, key=key, Lb=Lb, sig=sig, y=y, s=s)
print('A. inputs (referee code)')
print(f'  lam_h {P.lam_h:.10f} (record {rec["lam_h"]:.10f}); |E| {L["Enorm"]:.6e}; M4 eig {np.round(L["w4"], 8).tolist()} '
      f'(record {np.round(rec["M4_eig"], 8).tolist()}); resid {L["resid"]:.1e}; lowest {L["lowest"]}; gap {L["gap"]:.4e}; '
      f'GL-HS margin {L["S1_margin_GLHS"]:.4e}')
print(f'  R_G {L["RG"]:.2e}, y_b err {L["yb_err"]:.2e}, y_tau err {L["ytau_err"]:.2e}, tan b {L["tb"]:.12f}')
print(f'  lD {P.lD:.8f} Kp {P.Kp:.8f} K {P.K:.8f} (lam_h/2 {P.lam_h / 2:.8f}) Lh {P.Lh:.8f}; v {P.v:.6e} GeV (record {rec["v"]:.6e})')
# bilinear expansion check against a direct Hessian at one off-plane point
a_, b_ = 1.013, 0.037
Hd = Mo.Hq(P.c, a_ * Mo.n + b_ * P.rdir)
Hb = a_ * a_ * P.Hn + b_ * b_ * P.Hr + 2 * a_ * b_ * P.Hnr
print(f'  bilinear Hessian expansion vs direct W1 hess: {np.abs(Hd - Hb).max():.2e}')
# SU(2)_L / gauge invariance of E1 under the unbroken generators
t = Mo.C.t
unb = np.einsum('ka,aij->kij', Mo.unbroken, t)
comm = max(float(np.abs(T_ @ P.E1 - P.E1 @ T_).max()) for T_ in unb)
E1s = R.E1_matrix(Mo, P.E, su2=True)
comm2 = max(float(np.abs(T_ @ E1s - E1s @ T_).max()) for T_ in unb)
print(f'  [E1, t_unbroken] max: GL-H E1 {comm:.3e}; SU(2)_L-completed E1 {comm2:.3e}; |E1| {np.abs(P.E1).max():.3e}')
# per unbroken generator
per = [float(np.abs(T_ @ P.E1 - P.E1 @ T_).max()) for T_ in unb]
print(f'  per unbroken generator (GL-H E1): {np.round(per, 6).tolist()}')
out['E1_comm'] = comm; out['E1s_comm'] = comm2
# zero modes at (1,0) with tree mu2
HS_ = R.HeavySplit(P)
w0 = HS_.w0
print(f'  zero modes at (1,0), tree mu2: {HS_.nlight}; next |eigs| {np.round(np.sort(np.abs(w0))[HS_.nlight:HS_.nlight + 8], 6).tolist()}')
print(f'  heavy vectors {HS_.nVh}; heavy fermions {HS_.nFh}; GL-H projection keeps {HS_.Qglh.shape[1]} scalars')
# doublet spectrum at (1,0) after the tuning (neutral and charged)
Hd0 = P.hess_tree(1.0, 0.0, 2 * P.lD)
Dsub = np.array(Mo.DOUB)
wD = np.linalg.eigvalsh(Hd0[np.ix_(Dsub, Dsub)])
print(f'  doublet block (16 real) after tuning: {np.round(wD, 6).tolist()}')
out['doublet_spectrum'] = wD.tolist()
json.dump(out, open(HERE / f'rg1_{TAG}_partA.json', 'w'), indent=1)

# ---------------- GL-T-style pieces, independently coded ----------------
print('B. GL-T-style pieces (independent code)')
t0 = time.time()
vac_glt = R.solve_mu2(P, HS_, selfcons=True, ray_style='glt')
print(f'  ray (GL-T physics): mu2/v^2 {vac_glt["m"]:.8f} (record {rec["vac"]["mu2"] / rec["v"] ** 2:.8f}); B_rad {vac_glt["B_rad"]:.8f} '
      f'(record {m_rec["B_rad"]:.8f}) ({time.time() - t0:.0f} s)', flush=True)
m1 = vac_glt['m']
BS = (0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04)


def wfit(a, m, mode, Emode=None):
    co, res = R.polyfit_even(lambda b: R.W_heavy(P, HS_, a, b, m, mode=mode, Emode=Emode), BS)
    return co, res


def pieces(m, mode, Emode=None, da=(0.01, 0.02)):
    co1, res1 = wfit(1.0, m, mode, Emode)
    D = []
    for d in da:
        cp, _ = wfit(1 + d, m, mode, Emode); cm, _ = wfit(1 - d, m, mode, Emode)
        D.append((cp[2] - cm[2]) / (2 * d))
    dw2 = (4 * D[0] - D[1]) / 3
    return dict(w2=co1[2], w4=co1[4], w6=co1[6], fitres=res1, dK1=dw2 / 2, dK1_spread=abs(D[0] - dw2) / 2, dl_1loop=4 * co1[4])


t0 = time.time()
pg = pieces(m1, 'proj', 'glh')
print(f'  projected heavy potential (GL-H/GL-T physics): w2 {pg["w2"]:.8f} (record w2/v^4 {m_rec["w2_over_v4"]:.8f}); '
      f'dl_1loop {pg["dl_1loop"]:.8f} (record {m_rec["dl_1loop"]:.8f}); dK1 {pg["dK1"]:.8f} (record {m_rec["dK1"]:.8f}); '
      f'spread {pg["dK1_spread"]:.1e}; fit res {pg["fitres"]:.1e} ({time.time() - t0:.0f} s)', flush=True)


def assemble(K, Lh, lD, B, dK1, dl1, dlmf=0.0):
    frozen = 4 * (Lh - K * K / (4 * B)) + dl1 - (2 * K * dK1 + dK1 * dK1) / B + dlmf
    strict = 4 * Lh - K * K / lD + K * K * (B - lD) / lD ** 2 - 2 * K * dK1 / lD + dl1 + dlmf
    tree_cubic = 4 * (Lh - K * K / (4 * B)) + dl1 + dlmf
    return frozen, strict, tree_cubic


fz, stc, tcub = assemble(P.K, P.Lh, P.lD, vac_glt['B_rad'], pg['dK1'], pg['dl_1loop'], m_rec['dl_mf'])
Mh_f = R.Mh_of(fz)[0]; Mh_s = R.Mh_of(stc)[0]; Mh_t = R.Mh_of(tcub)[0]
print(f'  assembled (GL-T formula, referee pieces): lam {fz:.7f} (record {m_rec["lam"]:.7f}) Mh {Mh_f}; strict one loop {stc:.7f} Mh {Mh_s}; '
      f'tree cubic {tcub:.7f} Mh {Mh_t}', flush=True)
res = dict(glt_style=dict(m=m1, B_rad=vac_glt['B_rad'], **pg, lam_frozen=fz, lam_strict=stc, lam_treecubic=tcub,
                          Mh_frozen=Mh_f, Mh_strict=Mh_s, Mh_treecubic=Mh_t))
json.dump(res, open(HERE / f'rg1_{TAG}_partB.json', 'w'), indent=1)
print('done B', flush=True)
