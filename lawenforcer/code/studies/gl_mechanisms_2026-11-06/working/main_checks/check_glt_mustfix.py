"""Main-session check of the GL-T referee's MUST-FIX 1 and 2, with SHOULD-FIX 1 and 6 (working/referee_glt.txt), using
GL-T's own code (glt/glt_lib.py, imported read-only, no bytecode written) and GL-T's records. Not part of GL-T's frozen
pipeline; nothing in glt/ is written. Output: check_glt_mustfix_output.txt (stdout).
A (MUST-FIX 1): at every window solution in GL-T's records, the tree-cubic exchange K^2/(4 B_rad) against Lam_h, and the
  one-loop cubic's factor (1 + dK1/K)^2; the same at the highest Lambda_b with self-consistent ORDER solutions.
B (MUST-FIX 2, SHOULD-FIX 1): at the report's s.6 example ((0.4, D), Lambda_b 3.2253e14 GeV, branch +, model G, tan b 0.5):
  B0 GL-T's matching replicated from glt_lib (the steps of P1Chain.run), against the record;
  B1 dK1 from smaller steps (GL-T's cubic_1loop with d = (1e-3, 2e-3), (5e-4, 1e-3), (2.5e-4, 5e-4));
  B2 B_rad and mu2 from a ray that carries the plane potential's spectrum: GL-T's Wplane.Ms at b = 0, i.e.
     v^2 a^2 (H(n) + E1) + shift with the doublets tuned to -lam_h v^2 and -2 mu2 elsewhere; the 9 Goldstones and the
     two light zero modes (h and its CP-odd partner) out; the radial mode in; vectors and fermions as GL-T's Ray.
     Derivatives by central differences in rho (Richardson), validated on GL-T's own Ray against its analytic B_rad.
     Then the matching with them (GL-T's tree_multifield_P1, Wplane, b_coefs, cubic_1loop at the new mu2).
C (SHOULD-FIX 6): GL-S's flat_first multistart (GL-T's ORDER (b) code, nrand 6) at the own composition of the (1e-5, H)
  5.744 m_R, branch -, tan b 0.02 window solution, against V_4(D5) there."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, pathlib, time
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
GLT = HERE.parent.parent / 'glt'
sys.path.insert(0, str(GLT))
import numpy as np
from scipy.optimize import brentq
import glt_lib as T
G, gr = T.G, T.gr
K64 = T.K64
B1 = (1.0, 1.0)
t00 = time.time()
print(f'GL-T protocol prefix sha256 {T.proto_hash()} (witness check: {T.assert_frozen() == T.proto_hash()})', flush=True)

recs = T.load_records(sorted((GLT / 'out').glob('SCAN_w*.jsonl')) + sorted((GLT / 'out').glob('REFINE_w*.jsonl')))
sols = [r for r in recs if r.get('kind') == 'solution']
win = [r for r in sols if r.get('window')]

# ------------------------------------------------------------------------------------------------ A
print(f'\nA. MUST-FIX 1: the tree-cubic exchange at the {len(win)} window solutions', flush=True)
ex_minus = []; exs = []; lhs = []; fac = []; tcs = []
for r in sorted(win, key=lambda r: (r['key'], -r['Lb'], r['sig'], r['tb_grid'])):
    m = r['match']; K = m['K']; Br = m['B_rad']; Lh = m['Lam_h']; dK1 = m['dK1']
    ex = K * K / (4 * Br); f = (1 + dK1 / K) ** 2
    ex_minus.append(ex - Lh); exs.append(ex); lhs.append(Lh); fac.append(f); tcs.append(m['Mh_treecubic'])
    print(f"  {r['key']:11s} {r['Lb_over_mR']:6.3f} m_R sig {r['sig']:+d} tb {r['tb_grid']:5.2f}  Mh {m['Mh']:7.2f}  "
          f"Lam_h {Lh:.4f}  K {K:.4f}  B_rad {Br:.4f}  K^2/(4B) {ex:.4f}  (1+dK1/K)^2 {f:.3f}  Mh_treecubic {m['Mh_treecubic']}")
print(f'  K^2/(4 B_rad): {min(exs):.4f}-{max(exs):.4f}; Lam_h {min(lhs):.4f}-{max(lhs):.4f}; '
      f'K^2/(4 B_rad) - Lam_h: {min(ex_minus):+.4f} to {max(ex_minus):+.4f}; exceeds Lam_h at '
      f'{sum(x > 0 for x in ex_minus)}/{len(ex_minus)}')
print(f'  (1 + dK1/K)^2 = {min(fac):.3f}-{max(fac):.3f}, i.e. the one-loop cubic cuts the exchange by '
      f'{100 * (1 - max(fac)):.0f}-{100 * (1 - min(fac)):.0f} %; tree-cubic M_h: '
      f'{sorted(x for x in tcs if x is not None)[:1]}..{sorted(x for x in tcs if x is not None)[-1:]}, None at {sum(x is None for x in tcs)}')
print('  At the highest Lambda_b of each case with self-consistent ORDER solutions (lambda_D5 > 0, P1 vacuum):')
for key in sorted({r['key'] for r in sols}):
    so = [r for r in sols if r['key'] == key and T.sc_order(r) and r.get('match')]
    if not so:
        continue
    Lt = max(r['Lb'] for r in so)
    top = [r for r in so if r['Lb'] == Lt]
    e = [r['match']['K'] ** 2 / (4 * r['match']['B_rad']) for r in top]
    print(f"    {key:11s} {top[0]['Lb_over_mR']:6.2f} m_R: {len(top)} solutions; K {min(r['match']['K'] for r in top):.4f}-"
          f"{max(r['match']['K'] for r in top):.4f}, B_rad {min(r['match']['B_rad'] for r in top):.4f}-"
          f"{max(r['match']['B_rad'] for r in top):.4f}, K^2/(4B) {min(e):.4f}-{max(e):.4f}, Lam_h "
          f"{min(r['match']['Lam_h'] for r in top):.4f}-{max(r['match']['Lam_h'] for r in top):.4f}, lambda(m_R) "
          f"{min(r['match']['lam'] for r in top):+.4f} to {max(r['match']['lam'] for r in top):+.4f}")

# ------------------------------------------------------------------------------------------------ B
ex = [r for r in win if r['key'] == '0.4D_mR' and abs(r['Lb_over_mR'] - 7.139) < 0.01 and r['sig'] == 1
      and r['tb_grid'] == 0.5][0]
print(f"\nB. MUST-FIX 2 at the example: {ex['key']} Lb {ex['Lb']:.6e} ({ex['Lb_over_mR']:.4f} m_R) sig {ex['sig']} "
      f"{ex['model']} tb {ex['tb_grid']} y {ex['y']:.9f} s {ex['s']:.9f}", flush=True)
st = G.Setting(0.4, 'D', label='m_R')
hs = G.HS(); ev = G.Evaluator(hs); S = hs.S; H = hs.H
CH = T.P1Chain(hs, ev, lN=1e4, cfg=B1)
Lb, y, s, sig = ex['Lb'], ex['y'], ex['s'], ex['sig']
r = ev.at(st, Lb, B1, y, s, want_gw=False, lN=1e4)
c, beta, d, LS, u0 = CH.light(st, r, sig, y, s)
c_m = r['c_m']; lamD5 = float(c_m @ S.vD5)
g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
h = LS['h']; rdir = H.real_dir(h); E = LS['M4'][:2, 2:]; lam_h = LS['lam']
v = T.v_of_MWR(hs, g_m, T.MR)
ray = T.Ray(hs, c_m, g_m, fam_m, st.mend, QG=CH.QG)
vac = ray.vacuum(v)
(lD, Kp, Lh), pres = H.plane(c_m, rdir)
hbd = float(np.real(h.conj() @ np.block([[r['bl']['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), r['bl']['Md']]]) @ h))
K = Kp + (lam_h - hbd) / 2
pl = T.Plane(hs, c_m, rdir)
Eh = hs.E_hess(E)
print(f'  inputs: lam_D5 {lamD5:.8f} (record {ex["lam_D5"]:.8f}), lam_h {lam_h:.10f} (record {ex["lam_h"]:.10f}), K {K:.8f} '
      f'(record {ex["match"]["K"]:.8f}), Lam_h {Lh:.8f} (record {ex["match"]["Lam_h"]:.8f}), v/M_WR {v / T.MR:.6f}', flush=True)


def pieces(mu2, Br, steps_list):
    dl_mf, _, _ = T.tree_multifield_P1(hs, pl, c_m, rdir, lam_h, Eh, mu2 / v ** 2)
    Wf = T.Wplane(hs, pl, g_m, fam_m, v, mu2, lam_h, E, st.mend, rdir)
    w2, w4, sp = T.b_coefs(Wf, 1.0)
    dl1 = 4 * w4 / v ** 4
    out = []
    for steps in steps_list:
        dK1, dK1sp = T.cubic_1loop(Wf, v, d=steps)
        two = 4 * (Lh - K * K / (4 * Br))
        dlc = -(2 * K * dK1 + dK1 * dK1) / Br
        lam = two + dl_mf + dl1 + dlc
        Mh, lMt = G.Mh_of_at(lam, st.mend)
        out.append(dict(steps=steps, mu2_over_v2=mu2 / v ** 2, B_rad=Br, two=two, dl_mf=dl_mf, dl_1loop=dl1, dK1=dK1,
                        dK1_over_K=dK1 / K, dK1_spread=dK1sp, dl_cubic=dlc, lam=lam, Mh=Mh))
    return out


def show(tag, o):
    print(f"  {tag:44s} steps {str(o['steps']):16s} mu2/v^2 {o['mu2_over_v2']:.8f}  B_rad {o['B_rad']:.6f}  two {o['two']:+.5f}  "
          f"dl_mf {o['dl_mf']:+.2e}  dl_1loop {o['dl_1loop']:+.6f}  dK1 {o['dK1']:+.7f} ({o['dK1_over_K']:+.4f} K)  dl_cubic "
          f"{o['dl_cubic']:+.5f}  lambda {o['lam']:+.6f}  M_h {o['Mh']}", flush=True)


STEPS = [(0.01, 0.02), (1e-3, 2e-3), (5e-4, 1e-3), (2.5e-4, 5e-4)]
res0 = pieces(vac['mu2'], vac['B_rad'], STEPS)
print(f"  B0 record: B_rad {ex['match']['B_rad']:.8f}, dK1 {ex['match']['dK1']:+.7f}, lambda {ex['match']['lam']:+.6f}, "
      f"M_h {ex['match']['Mh']:.4f}")
for o in res0:
    show('B0/B1 GL-T ray (untuned doublets, h in)', o)

# ---- B2: the ray with the plane potential's spectrum
n = hs.C.n
PD = np.zeros(n); PD[H.DOUB] = 1.0
M1 = pl.Hn + Eh                                    # Wplane.Ms(a, 0) = v^2 a^2 (H(n) + E1) + diag(shift)
QG = CH.QG
U, _, _ = np.linalg.svd(np.eye(n) - QG @ QG.T)
Qc = U[:, :n - QG.shape[1]]                         # complement of the 9 Goldstones
Mvac = v * v * M1 + np.diag(-2 * vac['mu2'] * (1 - PD) - lam_h * v * v * PD)
w, Vc = np.linalg.eigh(Qc.T @ Mvac @ Qc)
zero = np.abs(w) < 1e-9 * v * v
Z = Qc @ Vc[:, zero]
print(f'  light zero modes of the tuned tree matrix at v (Goldstones excluded): {int(zero.sum())}; their doublet weight '
      f'{[round(float(np.sum(Z[H.DOUB, k] ** 2)), 12) for k in range(Z.shape[1])]}; overlap with r '
      f'{float(np.sum((Z.T @ rdir) ** 2)):.12f}; next |mass^2|/v^2 {np.sort(np.abs(w[~zero]))[:4] / (v * v)}')
U2, _, _ = np.linalg.svd(np.eye(n) - QG @ QG.T - Z @ Z.T)
Q = U2[:, :n - QG.shape[1] - Z.shape[1]]
C1 = Q.T @ M1 @ Q; D1 = Q.T @ np.diag(PD) @ Q
print(f'  ||[Q^T M1 Q, Q^T PD Q]|| = {np.linalg.norm(C1 @ D1 - D1 @ C1):.2e} (0: the shifts are constant on invariant blocks)')
mu = st.mend


def part(m2, cst, mult):
    m2 = m2[np.abs(m2) > 1e-30]
    return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu ** 2) - cst))


def V_cons(rho, mu2):
    M = rho * rho * M1 + np.diag(-2 * mu2 * (1 - PD) - lam_h * v * v * PD)
    ms = np.linalg.eigvalsh(Q.T @ M @ Q)
    return -mu2 * rho * rho + lamD5 * rho ** 4 + K64 * (part(ms, 1.5, 1) + part(rho * rho * ray.m_V, 5 / 6, 3)
                                                       + part(rho * rho * ray.m_F, 1.5, -2))


def d1(Vf, rho, mu2, dl=1e-4):
    hh = dl * v
    return (Vf(rho + hh, mu2) - Vf(rho - hh, mu2)) / (2 * hh)


def d2(Vf, rho, mu2, dls=(5e-4, 2.5e-4)):
    D = []
    for dl in dls:
        hh = dl * v
        D.append((Vf(rho + hh, mu2) - 2 * Vf(rho, mu2) + Vf(rho - hh, mu2)) / hh ** 2)
    return (4 * D[1] - D[0]) / 3, D


# control: the finite-difference method on GL-T's own Ray against its analytic B_rad
Bfd, Dl = d2(lambda rr, mm: ray.V(rr, mm), v, vac['mu2'])
print(f"  control: GL-T Ray, finite-difference B_rad {Bfd / (8 * v * v):.8f} (steps {[x / (8 * v * v) for x in Dl]}) "
      f"against its analytic {vac['B_rad']:.8f}; dV(v)/v^3 {d1(lambda rr, mm: ray.V(rr, mm), v, vac['mu2']) / v ** 3:+.2e}")
m0 = 2 * lamD5 * v * v
f = lambda mm: d1(V_cons, v, mm)
a_, b_ = 0.5 * m0, 1.5 * m0
mu2c = brentq(f, a_, b_, xtol=1e-13 * m0, rtol=1e-13, maxiter=200)
B2fd, D2l = d2(V_cons, v, mu2c)
Brc = B2fd / (8 * v * v)
B2fd_g, _ = d2(V_cons, v, vac['mu2'])
print(f"  B2 consistent ray: mu2/v^2 {mu2c / (v * v):.8f} (GL-T {vac['mu2'] / (v * v):.8f}; tree {2 * lamD5:.8f}), B_rad "
      f"{Brc:.8f} (steps {[x / (8 * v * v) for x in D2l]}; GL-T {vac['B_rad']:.8f}); at GL-T's mu2 {B2fd_g / (8 * v * v):.8f}",
      flush=True)
for dl in (2e-4, 1e-3):
    Bx, _ = d2(V_cons, v, mu2c, dls=(2 * dl, dl))
    print(f'    B_rad stability: Richardson with steps ({2 * dl}, {dl}) v -> {Bx / (8 * v * v):.8f}')
res2 = pieces(mu2c, Brc, [(0.01, 0.02), (5e-4, 1e-3)])
for o in res2:
    show('B2 consistent ray + plane at its mu2', o)
res2b = pieces(vac['mu2'], B2fd_g / (8 * v * v), [(0.01, 0.02), (5e-4, 1e-3)])
for o in res2b:
    show('B2b consistent-ray B_rad at GL-T mu2', o)
fm = lambda x: 'None' if x is None else f'{x:.3f}'
print(f"  Summary at the example: record M_h {fm(ex['match']['Mh'])}; small steps {fm(res0[2]['Mh'])}; consistent ray "
      f"{fm(res2[1]['Mh'])} GeV (referee V1 121.99, V4 122.28).", flush=True)

# ------------------------------------------------------------------------------------------------ C
oc = [r for r in win if r['key'] == '1e-05H_mR' and abs(r['Lb_over_mR'] - 5.744) < 0.01 and r['sig'] == -1
      and r['tb_grid'] == 0.02][0]
print(f"\nC. SHOULD-FIX 6: ORDER (b) at the own composition of {oc['key']} {oc['Lb_over_mR']:.4f} m_R sig {oc['sig']} "
      f"tb {oc['tb_grid']} y {oc['y']:.8f} s {oc['s']:.8f} (M_h {oc['match']['Mh']:.2f}); the record's multistart ran at "
      f"{oc['ORDER']['multistart']['from_sol']}", flush=True)
stH = G.Setting(1e-05, 'H', label='m_R')
rH = ev.at(stH, oc['Lb'], B1, oc['y'], oc['s'], want_gw=False, lN=1e4)
cH = rH['c_m']; lH = float(cH @ S.vD5)
t1 = time.time()
ff, fv = gr.flat_first(S, cH, nrand=6); del fv
print(f"  V_4(D5) {lH:.6f} (record lam_D5 {oc['lam_D5']:.6f}); multistart minV {ff['minV']:.6f}, isD5 {ff['isD5']}; "
      f"ORDER (b) by GL-T's rule: {bool(ff['isD5'] and ff['minV'] >= lH - 1e-9)}; margin (minV - V_4(D5))/V_4(D5) "
      f"{(ff['minV'] - lH) / lH:+.4%} ({time.time() - t1:.0f} s)", flush=True)
info = ff.get('info')
if info is not None:
    try:
        print('  multistart info:', str(info)[:600])
    except Exception:
        pass
rec_ms = oc['ORDER']['multistart']
print(f"  the record's multistart (other composition): minV {rec_ms['minV']:.6f}, isD5 {rec_ms['isD5']}, lamD5_at "
      f"{rec_ms['lamD5_at']:.6f}")
print(f'\nDone in {time.time() - t00:.0f} s.')
