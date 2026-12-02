"""Referee BV, engine check 1 (read-only; writes only referee_bv/out_x1.json and its stdout file).
At K1:
 (1) m_R: are the ten tachyonic directions of the tree D5 Hessian (m_t^2 = 0) the radial mode n and the D5 Goldstones
     T_a n?  Their weight in span{T n, n} and in the plane potential's light subspace UL (set_vacuum).
 (2) x = 1, matching mode: heavy scalar (Qs) tree masses at the one- and two-loop vacua and at the largest Lam-fit h,
     with the tuned m_t^2 (any heavy tachyon would be clipped in V2 and abs-logged in V1).
 (3) heavy fermions at the vacuum (Qf): their masses against the heavy vectors' (D3 treats every fermion as massless in
     the matching-mode V2).
 (4) x = 1: V0, V1, V2 at the stored two-loop vacuum; formula (b) with and without V2 at that point (V2's own share of
     B, K, Lam); reproduction of the stored two-loop lambda; stationarity and tuning residuals there.
 (5) x = 4: heavy scalar tree masses along the two-loop scan s/s1 in [0.30, 1.40] with the one-loop m_t^2.
Usage: py -3.11 ref_bv_x1.py > ref_bv_x1_output.txt"""
import json
import math
import os
import pathlib
import sys
import time

sys.dont_write_bytecode = True
for k in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ.setdefault(k, '4')
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import numpy as np   # noqa: E402
import bv_common as Bc   # noqa: E402
import bv_lib as BL   # noqa: E402

t0 = time.time()
RF = Bc.RF; hs = Bc.hs; S = Bc.S; C = Bc.C
run1 = json.loads((W / 'out' / 'bv_run_K1.json').read_text(encoding='utf-8'))
rows = {round(r['x'], 6): r for r in run1['scales']}
res = {}
pt = Bc.point(1)
sc = Bc.at_scale(pt, 1.0)
c = sc['c']; mu = sc['mu']
n = np.array(S.nD5, float); n /= np.linalg.norm(n)
print(f'setup {Bc.SETUP_SEC} s; point and matching at x = 1 ({time.time() - t0:.0f} s)', flush=True)

# (1) Goldstone identification
M = np.tensordot(c, np.array(S.H_D5), axes=1)
w, U = np.linalg.eigh(0.5 * (M + M.T))
neg = np.where(w < -1e-12 * np.abs(w).max())[0]
Tn = Bc.cp.C.t @ n                                      # (generators, n), as PlanePotential.set_vacuum
Ug, sg, _ = np.linalg.svd(Tn.T, full_matrices=False)
rank = int((sg > 1e-9 * sg.max()).sum())
G = Ug[:, :rank]
GN = np.linalg.qr(np.concatenate([G, n[:, None]], axis=1))[0]
rows1 = []
for i in neg:
    e = U[:, i]
    rows1.append(dict(m2=float(w[i]), in_Tn=float(np.linalg.norm(G.T @ e) ** 2), on_n=float((e @ n) ** 2),
                      in_Tn_or_n=float(np.linalg.norm(GN.T @ e) ** 2)))
a0 = float(c @ S.M.B.val(n))
print(f'(1) m_R: a0 {a0:+.6e}; broken generators (rank of T n) {rank}; negative eigenvalues {len(neg)}', flush=True)
for r_ in rows1:
    print(f'    m2 {r_["m2"]:+.6e} (/a0 {r_["m2"] / a0:.4f}): weight in span(T n) {r_["in_Tn"]:.12f}, on n {r_["on_n"]:.12f}, '
          f'in span(T n, n) {r_["in_Tn_or_n"]:.12f}', flush=True)
res['goldstones'] = dict(a0=a0, rank=rank, rows=rows1)

# plane potential at x = 1 (two loops on)
P = Bc.CBL.PlanePotential(Bc.cp, c, sc['g'], sc['fam'], sc['rdir'], np.zeros((2, 2), complex), 0.0, two_loop=True)
P.state = 0
r1 = rows[1.0]; s1 = r1['one']['s0']; mt1 = r1['one']['mt2']; s2 = r1['two']['s0']; mt2_two = r1['two']['mt2']
BL.set_vacuum(P, s1)
print(f'plane potential built ({time.time() - t0:.0f} s); UL dimension {P.UL.shape[1]}, Qs {P.Qs.shape[1]}, Qv {P.Qv.shape[1]}, '
      f'ULv {P.ULv.shape[1]}, Qf ' + str([q.shape[1] for q in P.Qf]), flush=True)
inUL = [float(np.linalg.norm(P.UL.T @ U[:, i]) ** 2) for i in neg]
print(f'    weight of the {len(neg)} tachyonic m_R directions in UL: min {min(inUL):.12f}, max {max(inUL):.12f}', flush=True)
res['tachyons_in_UL'] = inUL


# (2) heavy scalar masses in the matching mode
def heavy_min(s, h, mt):
    P.mt2 = mt
    Ms = P.Ms(s, h)
    wh = np.linalg.eigvalsh(P.Qs.T @ Ms @ P.Qs)
    wf = np.linalg.eigvalsh(Ms)
    return float(wh.min()), float(wf.min()), float(wh.max())


chk = []
for lab, s_, mt in (('one-loop vacuum', s1, mt1), ('two-loop vacuum', s2, mt2_two)):
    for hf in (0.0, 0.035):
        hm, fm, hx = heavy_min(s_, hf * s_, mt)
        chk.append(dict(where=lab, h_over_s=hf, heavy_min=hm, full_min=fm, heavy_max=hx))
        print(f'(2) x = 1, {lab} s {s_:.6f}, h = {hf} s, m_t^2 {mt:+.6f}: heavy (Qs) min m^2 {hm:+.4e} (max {hx:.3e}); '
              f'full min {fm:+.4e}', flush=True)
res['heavy_tachyon_x1'] = chk

# (3) heavy fermions vs heavy vectors at the two-loop vacuum
mv = np.linalg.eigvalsh(P.Qv.T @ P.Mv(s2, 0.0) @ P.Qv)
fer = []
for fi, (Fn, Q) in enumerate(zip(P.Fn, P.Qf)):
    if Q.shape[1]:
        MF = s2 * Fn
        mf = np.linalg.eigvalsh(Q.conj().T @ (MF @ MF.conj().T) @ Q)
        fer.append(dict(family=fi, m2=[float(x) for x in mf]))
        print(f'(3) family {fi}: heavy fermion m^2 (units mu^2) ' + ', '.join(f'{x:.4e}' for x in mf), flush=True)
print(f'    heavy vector m^2: min {mv.min():.4e}, max {mv.max():.4e}; heavy scalar m^2 range at the vacuum '
      f'{heavy_min(s2, 0.0, mt2_two)[0]:.4e} - {heavy_min(s2, 0.0, mt2_two)[2]:.4e}', flush=True)
res['heavy_fermions'] = fer; res['heavy_vectors_m2'] = [float(mv.min()), float(mv.max())]

# (4) V0, V1, V2 at the two-loop vacuum; formula (b) with and without V2; reproduction
P.mt2 = mt2_two; P.state += 1; BL._CACHE.clear()
v0 = P.V0(s2, 0.0); v1 = P.V1(s2, 0.0); t1 = time.time(); v2g = P.V2g(s2, 0.0); tv = time.time() - t1
print(f'(4) x = 1 two-loop vacuum s {s2:.8f}, m_t^2 {mt2_two:+.8f}: V0 {v0:+.6e}  V1 {v1:+.6e}  V2g {v2g:+.6e} '
      f'(stored per-state V2 {r1["two"]["V2_at_vacuum"]:+.6e})  V2/V1 {v2g / v1:+.4e}  ({tv:.1f} s per V2g)', flush=True)
fb2 = BL.formula_b(P, s2, True)
lam2 = fb2['two_field_b'] + sc['dl_mf']
fb1 = BL.formula_b(P, s2, False)
lam1_at2 = fb1['two_field_b'] + sc['dl_mf']
eps = 1e-4
dVds = (BL.Vc(P, s2 * (1 + eps), 0.0, True) - BL.Vc(P, s2 * (1 - eps), 0.0, True)) / (2 * eps * s2)
d2 = BL.d2h(P, s2, 1e-3 * s2, True)
print(f'    formula (b), V2 on:  B {fb2["B_eff"]:.8f} K {fb2["K_eff"]:.8f} Lam {fb2["Lam_eff"]:.8f} -> lambda {lam2:+.9f} '
      f'(stored {r1["two"]["lam"]:+.9f}, diff {lam2 - r1["two"]["lam"]:+.1e})', flush=True)
print(f'    formula (b), V2 off at the same point and m_t^2: B {fb1["B_eff"]:.8f} K {fb1["K_eff"]:.8f} Lam {fb1["Lam_eff"]:.8f} '
      f'-> lambda {lam1_at2:+.9f}; V2 share: dB {fb2["B_eff"] - fb1["B_eff"]:+.3e} ({100 * (fb2["B_eff"] / fb1["B_eff"] - 1):+.2f} %), '
      f'dK {fb2["K_eff"] - fb1["K_eff"]:+.3e}, dLam {fb2["Lam_eff"] - fb1["Lam_eff"]:+.3e}, dlambda {lam2 - lam1_at2:+.5f}', flush=True)
print(f'    stationarity dV/ds at the vacuum {dVds:+.3e} (V/s there {BL.Vc(P, s2, 0.0, True) / s2:+.3e}); tuning d2V/dh2 {d2:+.2e} '
      f'(tolerance 1e-10 s0^2 = {1e-10 * s2 * s2:.1e})', flush=True)
res['x1'] = dict(V0=v0, V1=v1, V2g=v2g, V2_over_V1=v2g / v1, fb_two=fb2, lam_two=lam2, fb_V2off=fb1, lam_V2off=lam1_at2,
                 dVds=dVds, d2h=d2, stored_lam=r1['two']['lam'])
(HERE / 'out_x1.json').write_text(json.dumps(Bc.clean(res), indent=1), encoding='utf-8')
BL._CACHE.clear()

# (5) x = 4: heavy masses along the scan with the one-loop m_t^2
r4 = rows[4.0]; s14 = r4['one']['s0']; mt14 = r4['one']['mt2']
sc4 = Bc.at_scale(pt, 4.0)
P4 = Bc.CBL.PlanePotential(Bc.cp, sc4['c'], sc4['g'], sc4['fam'], sc4['rdir'], np.zeros((2, 2), complex), mt14, two_loop=False)
P4.state = 0
BL.set_vacuum(P4, s14)
scan = []
for f in BL.SCAN:
    s_ = f * s14
    Ms = P4.Ms(s_, 0.0)
    wh = np.linalg.eigvalsh(P4.Qs.T @ Ms @ P4.Qs)
    nneg = int((wh < 0).sum())
    scan.append(dict(s_over=float(f), heavy_min=float(wh.min()), n_heavy_neg=nneg, V01=float(P4.V0(s_, 0.0) + P4.V1(s_, 0.0))))
print(f'(5) x = 4: one-loop s1 {s14:.6f}, m_t^2 {mt14:+.6f}; heavy tree masses along the scan ({time.time() - t0:.0f} s):', flush=True)
for e in scan:
    print(f'    s/s1 {e["s_over"]:.2f}: heavy min m^2 {e["heavy_min"]:+.4e} ({e["n_heavy_neg"]} negative); V0 + V1 {e["V01"]:+.4e}',
          flush=True)
res['x4_scan'] = scan
Bc.EN.restore_setting()
(HERE / 'out_x1.json').write_text(json.dumps(Bc.clean(res), indent=1), encoding='utf-8')
print(f'done ({time.time() - t0:.0f} s)', flush=True)
