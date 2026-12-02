"""Referee check 2 (Test MP): the meeting scales, with my own meeting-point finder.
- One-loop b and two-loop B_ab derived here from the representation content (Machacek-Vaughn, product group; Weyl
  fermions kappa = 1/2, complex scalars counted as two real), compared with the engine's.
- One loop: closed form, and my own root finder on the engine's up-run su (all 12 combos).
- Two loops (gauge): my own integrator (DOP853) with my own B_ab; Yukawas at one loop with the engine's beta_gy and
  the engine's per-structure two-loop Yukawa coefficients Y4u; also pure gauge (no Yukawa terms).
- The hybrid at the two-loop start: g_4/g_L on the one-loop trajectory su at mu_meet(2L).
- The ratio of each mu_meet to GL-W's Lambda_b^sc for the same combo (GL-W's glw_thr_out/worker*.json, read only).
glw_lib is imported read-only (no bytecode written). Usage: py -3.11 -u ref_meet.py > ref_meet_output.txt"""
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
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import glw_lib as L

K16 = 16 * math.pi ** 2
MR = 4.518e13
G0 = (0.568090, 0.540755, 0.540755)          # W1's matching values (record), (g4, gL, gR)

# ------------------------------------------------------------------ representation data (my own)
SU4 = {'1': (1, 0.0, 0.0), '4': (4, 0.5, 15 / 8), '10': (10, 3.0, 4.5), '15': (15, 4.0, 4.0)}   # (dim, T, C2)
SU2 = {'1': (1, 0.0, 0.0), '2': (2, 0.5, 0.75), '3': (3, 2.0, 2.0)}
CG = (4.0, 2.0, 2.0)
# (kind, (r4, rL, rR), multiplicity); 'S' complex scalar, 'F' Weyl fermion
CONTENT = [('S', ('10', '1', '3'), 1), ('S', ('10', '3', '1'), 1), ('S', ('1', '2', '2'), 1), ('S', ('15', '2', '2'), 1),
           ('F', ('4', '2', '1'), 3), ('F', ('4', '1', '2'), 3)]


def rep_data(r):
    d = (SU4[r[0]][0], SU2[r[1]][0], SU2[r[2]][0])
    T = (SU4[r[0]][1], SU2[r[1]][1], SU2[r[2]][1])
    C = (SU4[r[0]][2], SU2[r[1]][2], SU2[r[2]][2])
    S2 = [T[a] * np.prod([d[b] for b in range(3) if b != a]) for a in range(3)]
    return d, T, C, S2


def my_b_B():
    S2F = np.zeros(3); S2S = np.zeros(3); CasF = np.zeros((3, 3)); CasS = np.zeros((3, 3))
    for kind, r, m in CONTENT:
        d, T, C, S2 = rep_data(r)
        for a in range(3):
            if kind == 'F':
                S2F[a] += m * S2[a]
                for b in range(3):
                    CasF[a, b] += m * S2[a] * C[b]
            else:
                S2S[a] += 2 * m * S2[a]                           # complex scalar = two real
                for b in range(3):
                    CasS[a, b] += 2 * m * S2[a] * C[b]
    kap = 0.5
    b = np.array([11 / 3 * CG[a] - 4 / 3 * kap * S2F[a] - 1 / 6 * S2S[a] for a in range(3)])
    B = np.zeros((3, 3))
    for a in range(3):
        B[a, a] += -34 / 3 * CG[a] ** 2 + kap * 20 / 3 * CG[a] * S2F[a] + 1 / 3 * CG[a] * S2S[a]
        for c in range(3):
            B[a, c] += 4 * kap * CasF[a, c] + 2 * CasS[a, c]
    return b, B


b_my, B_my = my_b_B()
W = L.GLW('sigma'); S = W.S
G2 = L.Gauge2L(W)
b_eng = np.array([S.b['4'], S.b['L'], S.b['R']])
print('one-loop b (mine)   ', np.round(b_my, 6), ' engine', np.round(b_eng, 6), ' max diff', float(np.abs(b_my - b_eng).max()))
print('two-loop B (mine)\n', np.round(B_my, 4))
print('two-loop B (engine Gauge2L.Bm)\n', np.round(np.asarray(G2.Bm), 4))
print('max |B_mine - B_engine| =', float(np.abs(B_my - np.asarray(G2.Bm)).max()))
print('engine Y4u per structure (per unit coupling^2, per factor):', {s: np.round(v, 6).tolist() for s, v in G2.Y4u.items()})
print('structure names:', S.names)

# ------------------------------------------------------------------ one loop, closed form
t1 = (1 / G0[0] ** 2 - 1 / G0[1] ** 2) * K16 / (2 * (b_my[1] - b_my[0]))
mu1_cf = MR * math.exp(t1)
g2U = 1 / (1 / G0[0] ** 2 + 2 * b_my[0] * t1 / K16)
print(f'\none-loop closed form: t* = {t1:.9f} e-folds, mu_meet = {mu1_cf:.7e} GeV = {mu1_cf / MR:.4f} m_R, '
      f'1/alpha_U = {4 * math.pi / g2U:.4f}')


def root_on(fun, t_lo, t_hi, n=4000):
    ts = np.linspace(t_lo, t_hi, n)
    v = np.array([fun(t) for t in ts])
    k = np.where(np.sign(v[:-1]) * np.sign(v[1:]) < 0)[0]
    if not len(k):
        return None
    k = k[0]
    return brentq(fun, ts[k], ts[k + 1], xtol=1e-14, rtol=1e-15)


def pack(g, fam):
    return np.array(list(g) + [fam[i][s] for i in range(3) for s in S.names])


def unpack(v):
    g = {'4': v[0], 'L': v[1], 'R': v[2]}
    fam = [{s: v[3 + len(S.names) * i + j] for j, s in enumerate(S.names)} for i in range(3)]
    return g, fam


def my_up_2L(fam0, Ltop=3e16, with_yuk=True, two_loop=True):
    def rhs(t, v):
        g, fam = unpack(v)
        gv = v[:3]
        _, dfam, _ = S.beta_gy(g, fam)
        y4 = sum(G2.Y4u[s] * sum(cp[s] ** 2 for cp in fam) for s in S.names) if with_yuk else 0.0
        dg = -b_my * gv ** 3 / K16
        if two_loop:
            dg = dg + gv ** 3 * (B_my @ (gv * gv) - y4) / K16 ** 2
        return np.concatenate([dg, [dfam[i][s] for i in range(3) for s in S.names]])
    return solve_ivp(rhs, (math.log(MR), math.log(Ltop)), pack(G0, fam0), method='DOP853', rtol=1e-11, atol=1e-13,
                     dense_output=True)


rows = [json.loads(l) for l in open(HERE.parent / 'mp_points.jsonl', encoding='utf-8')]
rec = {(tuple(r['case']), r['fit'], r['which']): r for r in rows}

# GL-W's Lambda_b^sc per combo (read only)
sc = {}
for p in sorted((NOTES / 'gl_mechanisms_2026-11-06' / 'glw' / 'glw_thr_out').glob('worker*.json')):
    d = json.load(open(p, encoding='utf-8'))
    for cb in d['combos']:
        if cb.get('sc') and cb['sc'].get('Lb'):
            sc[(tuple(cb['case']), cb['fit'])] = cb['sc']['Lb']
print(f'\nGL-W Lambda_b^sc found for {len(sc)} combos')

R3 = [(0.5681, 'D'), (0.5681, 'S'), (1e-5, 'H')]
FITS = ['F:0.5', 'F:0.7', 'F:0.8', "F':0.5"]
# run 1 (stopped: ~2.5 min per combo on the loaded machine) checked (0.5681, D) F:0.5 and F:0.7 in full; run 2 checks
# two further combos in full and gives the ratios to Lambda_b^sc for all 12 combos (one loop: the closed form, which is
# combo-independent; two loops: the run's mu_meet, spot-checked here to ~1e-7)
CHECK = [((1e-5, 'H'), "F':0.5"), ((0.5681, 'S'), 'F:0.8')]
print('\nper combo: mu_meet(1L) on su [mine | run], mu_meet(2L) [mine, DOP853 + my B | run], pure-gauge 2L, '
      'g4/gL-1 on su at mu2, ratios to Lambda_b^sc')
out = []
t0 = time.time()
for (fm, pat), flab in CHECK:
    if True:
        fit = L.fit_by_label(flab)
        su, info = W.up(fm, pat, fit, 3e16)
        m1 = math.exp(root_on(lambda t: su.sol(t)[0] - su.sol(t)[1], math.log(MR), math.log(3e16)))
        fam0 = L.fam_for(fm, pat, fit)
        s2 = my_up_2L(fam0)
        m2 = math.exp(root_on(lambda t: s2.sol(t)[0] - s2.sol(t)[1], math.log(MR), math.log(3e16)))
        s2g = my_up_2L(fam0, with_yuk=False)
        m2g = math.exp(root_on(lambda t: s2g.sol(t)[0] - s2g.sol(t)[1], math.log(MR), math.log(3e16)))
        r1 = rec[((fm, pat), flab, 'meet_1L')]['Lb']; r2 = rec[((fm, pat), flab, 'meet_2L')]['Lb']
        g_at = su.sol(math.log(m2))
        mis = g_at[0] / g_at[1] - 1
        gU1 = su.sol(math.log(m1))[0]; gU2 = s2.sol(math.log(m2))[0]
        Lsc = sc.get(((fm, pat), flab))
        o = dict(case=(fm, pat), fit=flab, m1=m1, m1_run=r1, m2=m2, m2_run=r2, m2_pure=m2g, mis=mis,
                 aU1=4 * math.pi / gU1 ** 2, aU2=4 * math.pi / gU2 ** 2, Lsc=Lsc)
        out.append(o)
        print(f"({fm}, {pat}) {flab:7s}: 1L {m1:.7e} | {r1:.7e} (rel {m1 / r1 - 1:+.1e}); "
              f"2L {m2:.7e} | {r2:.7e} (rel {m2 / r2 - 1:+.1e}); pure-gauge 2L {m2g:.7e}; "
              f"1/alpha_U {o['aU1']:.3f} / {o['aU2']:.3f}; g4/gL-1 on su at mu2 {mis:+.3e}; "
              f"Lb_sc {Lsc:.4e}: mu1/Lb_sc {m1 / Lsc:.4f}, mu2/Lb_sc {m2 / Lsc:.4f}", flush=True)
print(f'({time.time() - t0:.0f} s)')
print('\nall 12 combos: the run\'s mu_meet against the closed form (1L) and against GL-W\'s Lambda_b^sc of the same combo')
r1 = []; r2 = []
for (fm, pat) in R3:
    for flab in FITS:
        a = rec[((fm, pat), flab, 'meet_1L')]['Lb']; b = rec[((fm, pat), flab, 'meet_2L')]['Lb']
        Lsc = sc[((fm, pat), flab)]
        r1.append(a / Lsc); r2.append(b / Lsc)
        print(f'  ({fm}, {pat}) {flab:7s}: run 1L {a:.7e} (closed form rel {a / mu1_cf - 1:+.1e}), run 2L {b:.7e} '
              f'(2L/1L {b / a:.5f}); Lb_sc {Lsc:.5e}; mu1/Lb_sc {a / Lsc:.4f}, mu2/Lb_sc {b / Lsc:.4f}')
print(f'per-combo mu1/Lb_sc: {min(r1):.4f}-{max(r1):.4f}; mu2/Lb_sc: {min(r2):.4f}-{max(r2):.4f}')
print(f'cross-combo extremes as NOTE.md uses them: mu1/{max(sc.values()):.4e} = {mu1_cf / max(sc.values()):.4f}, '
      f'mu1/{min(sc.values()):.4e} = {mu1_cf / min(sc.values()):.4f}')
