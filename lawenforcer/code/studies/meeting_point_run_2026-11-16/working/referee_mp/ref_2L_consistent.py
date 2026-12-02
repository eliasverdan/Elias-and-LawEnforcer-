"""Referee check 4 (Test MP): the two-loop start, run consistently.
The frozen protocol starts the scalar run at mu_meet(2L) but runs it along the ONE-loop gauge trajectory su, on which
g_4 != g_L at that scale. Here, for three combos:
  (a) hybrid  = glw_lib point on su  at mu_meet(2L)   (what the run did; reproduced),
  (b) consistent = glw_lib point on s2 (the engine's two-loop gauge up-run, run_up_2L) at mu_meet(2L) of s2,
  (c) for one combo also s2 at mu_meet(1L), to separate the start-scale shift from the trajectory change.
and my own multistart (as in ref_points.py, fewer starts) at the consistent point of the most marginal combo.
The quartics stay one loop throughout (no two-loop quartic functional exists in the record).
glw_lib imported read-only. Usage: py -3.11 -u ref_2L_consistent.py > ref_2L_consistent_output.txt"""
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[k] = '2'
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
NOTES = HERE.parents[2]
sys.path.insert(0, str(NOTES / 'gl_mechanisms_2026-11-06' / 'glw'))
import numpy as np
from scipy.optimize import brentq, minimize
import glw_lib as L
GR = L.GR
MR = 4.518e13
T0 = time.time()


def stamp():
    return f'[{time.time() - T0:.0f} s]'


W = L.GLW('sigma'); S = W.S; C = W.C
G2 = L.Gauge2L(W)
rows = [json.loads(l) for l in open(HERE.parent / 'mp_points.jsonl', encoding='utf-8')]
rec = {(tuple(r['case']), r['fit'], r['which']): r for r in rows}


def root_on(sol, n=4000):
    f = lambda t: sol.sol(t)[0] - sol.sol(t)[1]
    ts = np.linspace(math.log(MR), math.log(3e16), n); v = np.array([f(t) for t in ts])
    k = np.where(np.sign(v[:-1]) * np.sign(v[1:]) < 0)[0][0]
    return math.exp(brentq(f, ts[k], ts[k + 1], xtol=1e-14, rtol=1e-15))


COMBOS = [((0.5681, 'D'), 'F:0.8'), ((1e-5, 'H'), "F':0.5"), ((0.5681, 'S'), 'F:0.5')]
keep = {}
for (fm, pat), flab in COMBOS:
    fit = L.fit_by_label(flab)
    su, info = W.up(fm, pat, fit, 3e16)
    s2 = L.run_up_2L(W, G2, fm, pat, fit, 3e16)
    m1 = root_on(su); m2 = root_on(s2)
    g2at = s2.sol(math.log(m2)); g1at = su.sol(math.log(m2))
    print(f'{stamp()} ({fm}, {pat}) {flab}: mu_meet 1L {m1:.6e}, 2L {m2:.6e} (run {rec[((fm, pat), flab, "meet_2L")]["Lb"]:.6e}); '
          f'at mu2: g4/gL-1 on s2 {g2at[0] / g2at[1] - 1:+.1e}, on su {g1at[0] / g1at[1] - 1:+.3e}', flush=True)
    hy = W.point(su, m2, 1e4)
    co = W.point(s2, m2, 1e4)
    lam_h = float(hy['c'] @ S.vD5) if not hy['crossing'] else 0.0
    lam_c = float(co['c'] @ S.vD5) if not co['crossing'] else 0.0
    print(f'   (a) hybrid (su at mu2):     crossing {hy["crossing"]}, M_WR/m_R {hy["MWR"] / MR:.6f} '
          f'(run {rec[((fm, pat), flab, "meet_2L")]["MWR_over_mR"]:.6f}), lambda_D5(m_R) {lam_h:.6e}, B {hy["B"]:.5e}', flush=True)
    print(f'   (b) consistent (s2 at mu2): crossing {co["crossing"]}, M_WR/m_R {co["MWR"] / MR:.6f}, lambda_D5(m_R) {lam_c:.6e}, '
          f'B {co["B"]:.5e}; ratio (b)/(a) {co["MWR"] / hy["MWR"]:.5f}; ratio (b)/1L-start '
          f'{co["MWR"] / MR / rec[((fm, pat), flab, "meet_1L")]["MWR_over_mR"]:.5f}', flush=True)
    keep[((fm, pat), flab)] = co
    if flab == 'F:0.8':
        c3 = W.point(s2, m1, 1e4)
        o1 = rec[((fm, pat), flab, 'meet_1L')]['MWR_over_mR']
        print(f'   (c) s2 at mu1:              crossing {c3["crossing"]}, M_WR/m_R {c3["MWR"] / MR:.6f}; ratio to su at mu1 '
              f'{c3["MWR"] / MR / o1:.5f} (GL-W W-G(3) at fixed Lambda_b in W1\'s convention: 1.0586-1.0658)', flush=True)

# ------------------------------------------------------------------ multistart at the consistent point of (0.5681, D) F:0.8
cm = keep[((0.5681, 'D'), 'F:0.8')]['c']
fv = GR.FastVS(S, cm)
N = C.n
oR, oL, oP, oS = C.off['R'], C.off['L'], C.off['P'], C.off['S']
BLK = {'R': slice(oR, oR + 60), 'L': slice(oL, oL + 60), 'P': slice(oP, oP + 8), 'S': slice(oS, oS + 120)}
E8 = np.eye(8)
e = lambda i, a: E8[2 * i + a]
oo = np.outer
nz = lambda x: x / np.linalg.norm(x)
HR = lambda m: C.assemble({'R': np.asarray(m, complex).reshape(4, 2, 4, 2)})
HLf = lambda m: C.assemble({'L': np.asarray(m, complex).reshape(4, 2, 4, 2)})
PHI = lambda m: C.assemble({'P': np.asarray(m, complex)})
T15 = np.diag([1.0, 1.0, 1.0, -3.0]) / (2 * math.sqrt(6))
EP = [np.zeros((2, 2), complex) for _ in range(4)]
for k in range(4):
    EP[k].reshape(-1)[k] = 1.0
SIG = lambda X, E: C.assemble({'S': np.einsum('ij,ab->ijab', np.asarray(X, complex), np.asarray(E, complex))})
Xoct = np.zeros((4, 4)); Xoct[0, 1] = Xoct[1, 0] = 0.5
XLQ1 = np.zeros((4, 4)); XLQ1[0, 3] = 1.0
D5R = nz(HR(oo(e(3, 0), e(3, 0)))); D5L = nz(HLf(oo(e(3, 0), e(3, 0))))
r2R = nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(2, 0), e(2, 0))))
PU = nz(PHI([[1, 0], [0, 0]])); S15 = nz(SIG(T15, EP[0]))
rs = np.random.default_rng(31415)
start = {'D5_R': D5R, 'D5_L': D5L, 'r2_colour_same_iso': r2R,
         'r2_lepton_both_iso': nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(3, 1), e(3, 1)))),
         'r2_mixed_diag': nz(HR(oo(e(3, 0), e(3, 0)) + oo(e(2, 1), e(2, 1)))),
         'r2_offdiag_mixed': nz(HR(oo(e(3, 0), e(2, 1)) + oo(e(2, 1), e(3, 0)))),
         'r1_nonsimple': nz(HR(oo((e(3, 0) + e(2, 1)) / math.sqrt(2), (e(3, 0) + e(2, 1)) / math.sqrt(2)))),
         'r3_colour': nz(HR(sum(oo(e(i, 0), e(i, 0)) for i in (1, 2, 3)))),
         'r4_colour': nz(HR(sum(oo(e(i, 0), e(i, 0)) for i in range(4)))), 'S8_R': nz(HR(np.eye(8))),
         'D5_R+D5_L': nz(D5R + D5L), 'Phi_up': PU, 'Phi_dn': nz(PHI([[0, 0], [0, 1]])), 'Phi_diag': nz(PHI(np.eye(2))),
         'Sig15_k0': S15, 'Sig15_diag': nz(SIG(T15, EP[0] + EP[3])), 'Sig_oct': nz(SIG(Xoct, EP[0])),
         'Sig_LQ1': nz(SIG(XLQ1, EP[0])), 'D5_R+0.3Phi_up': nz(D5R + 0.3 * PU), 'D5_R+0.3Sig15': nz(D5R + 0.3 * S15)}
for sub in [('R',), ('P', 'S'), ('R', 'L'), ('R', 'P', 'S')]:
    for j in range(4):
        x = np.zeros(N)
        for f in sub:
            x[BLK[f]] = rs.normal(size=BLK[f].stop - BLK[f].start)
        start[f'rand_{"".join(sub)}_{j}'] = nz(x)
for j in range(40):
    start[f'rand_all_{j}'] = nz(rs.normal(size=N))


def Rg(x):
    r2 = float(x @ x)
    V, G = fv.val_grad(x[None, :]); V = float(V[0]); G = G[0]
    return V / r2 ** 2, G / r2 ** 2 - 4 * V * x / r2 ** 3


def sphere_min(x0):
    res = minimize(Rg, x0 / np.linalg.norm(x0), jac=True, method='L-BFGS-B',
                   options=dict(maxiter=30000, maxcor=30, gtol=1e-12, ftol=1e-15))
    x = res.x / np.linalg.norm(res.x)
    return float(fv.val_grad(x[None, :])[0][0]), x


def label(x):
    nR, nL, nP, nS = (float(np.linalg.norm(x[BLK[f]])) for f in ('R', 'L', 'P', 'S'))
    big, small = max(nR, nL), min(nR, nL)
    H = C.tensor(x, 'R' if nR >= nL else 'L').reshape(8, 8)
    U, s, _ = np.linalg.svd(H)
    rk = int((s > 1e-3 * max(s.max(), 1e-300)).sum()) if big > 1e-6 else 0
    simple = bool(rk == 1 and np.linalg.svd(U[:, 0].reshape(4, 2), compute_uv=False)[1] < 1e-3)
    zS = C.z(x, 'S'); col = [4 * A + k for A in range(15) for k in range(4) if A != 14]
    ncol = float(math.sqrt(2) * np.linalg.norm(zS[col]))
    stab = int((np.linalg.svd(C.t @ x, compute_uv=False) < 1e-6).sum())
    if big > 1e-3 and rk == 1 and simple and small < 1e-5 * big and ncol < 1e-5 * big:
        return 'D5' if (nP < 1e-5 * big and nS < 1e-5 * big and stab == 12) else 'D5+doublets'
    return '+'.join([f for f, nf in (('R', nR), ('L', nL), ('P', nP), ('S', nS)) if nf > 1e-3]) + f'/rank{rk}/stab{stab}'


VD5 = float(fv.val_grad(S.nD5[None, :])[0][0])
out = []
for nm, x0 in start.items():
    V, x = sphere_min(x0)
    out.append((V, label(x), nm))
out.sort()
print(f'{stamp()} consistent 2L point (0.5681, D) F:0.8: V_4(D5) = {VD5:.9f}; {len(out)} starts; lowest {out[0][0]:.9f} '
      f'({out[0][1]}, start {out[0][2]})', flush=True)
seen = []
for V, lb, nm in out:
    if (round(V, 7), lb) in seen:
        continue
    seen.append((round(V, 7), lb))
    print(f'   {V:.7f}  {lb:24s}  margin {(V - VD5) / VD5:+8.2%}  (start {nm})', flush=True)
print(f'{stamp()} done', flush=True)
